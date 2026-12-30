// annotation_writer.cpp — the annotated-BAM pass: read pair by read pair, judged as the scan judged it, each record
// written once with its fragment's tags.
#include "scan/annotation_writer.h"

#include <algorithm>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <new>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "constants.h"
#include "scan/labels.h"
#include "scan/template_hits.h"

namespace nb = nanobind;

namespace rigel {

BamAnnotationWriter::BamAnnotationWriter(const FragmentResolver& resolver, const std::string& sj_tag_spec,
                                         bool skip_duplicates, bool include_multimap, int32_t max_fragment_length)
    : resolver_(&resolver),
      sj_tag_mode_(parse_sj_tag_spec(sj_tag_spec)),
      skip_duplicates_(skip_duplicates),
      include_multimap_(include_multimap),
      policy_(max_fragment_length, sj_tag_mode_ == SJTagMode::AUTO) {}

namespace {

/// A fragment class code as the ZC tag names it.
const char* frag_class_label(int code) {
    switch (code) {
        case FRAG_UNAMBIG:           return "unambig";
        case FRAG_AMBIG_SAME_STRAND: return "ambig_same_strand";
        case FRAG_AMBIG_OPP_STRAND:  return "ambig_opp_strand";
        case FRAG_MULTIMAPPER:       return "multimapper";
        default:                     return "unknown";
    }
}

// Rigel owns the twelve Z tags in stamp_record. A tag may occur more
// than once and an aligner's value may have the wrong type (e.g. ZS:i).
// A BAM that an earlier run annotated holds that run's. So each record
// loses them as it is read, also one that is then left out.
void clear_annotation(bam1_t* record) {
    constexpr std::string_view suffixes = "TGRIJFWCHNSL";
    uint8_t* field = bam_aux_first(record);
    while (field) {
        const char* tag = bam_aux_tag(field);
        const bool owned = tag[0] == 'Z' && suffixes.find(tag[1]) != std::string_view::npos;
        field = owned ? bam_aux_remove(record, field) : bam_aux_next(record, field);
    }
    if (errno != ENOENT) throw std::runtime_error("Invalid BAM auxiliary fields during annotation");
}

void check_tag(const char* tag, int status) {
    if (status < 0) throw std::runtime_error(std::string("Failed to write the ") + tag + " tag");
}
void set_tag_int(bam1_t* r, const char* tag, int64_t v) {
    check_tag(tag, bam_aux_update_int(r, tag, v));
}
void set_tag_float(bam1_t* r, const char* tag, float v) {
    check_tag(tag, bam_aux_update_float(r, tag, v));
}
void set_tag_str(bam1_t* r, const char* tag, const char* v) {
    check_tag(tag, bam_aux_update_str(r, tag, static_cast<int>(strlen(v) + 1), v));
}

std::optional<int64_t> read_hi_tag(const bam1_t* r) {
    const uint8_t* aux = bam_aux_get(r, "HI");
    if (!aux) return std::nullopt;
    switch (*aux) {
        case 'c': case 'C': case 's': case 'S': case 'i': case 'I': return bam_aux2i(aux);
        default: return std::nullopt;
    }
}

bool points_to(const bam1_t* a, const bam1_t* b) {
    return a->core.mtid >= 0 && a->core.mpos >= 0 && a->core.mtid == b->core.tid && a->core.mpos == b->core.pos;
}

/// How strongly two physical BAM records belong to one mate pair, by reciprocal mate coordinates and HI tag.
int pair_match_score(const bam1_t* a, const bam1_t* b) {
    const bool ab = points_to(a, b);
    const bool ba = points_to(b, a);
    const bool recip = ab && ba;
    const bool one_way = ab || ba;
    const auto hi_a = read_hi_tag(a);
    const auto hi_b = read_hi_tag(b);
    const bool hi_match = hi_a && hi_b && (*hi_a == *hi_b);
    const bool hi_conflict = hi_a && hi_b && (*hi_a != *hi_b);
    if (recip && hi_match) return 5;
    if (recip && !hi_conflict) return 4;
    if (hi_match) return 3;
    if (one_way && !hi_conflict) return 2;
    if (!hi_conflict) return 1;
    return 0;
}

/// The tags every record of one fragment carries: its winning transcript and gene (ZT, ZG, ZR by name; ZI, ZJ by
/// index, -1 unassigned), its outcome flags (ZF), posterior (ZW), class (ZC), candidates (ZN) and locus (ZL, -1 none);
/// and the usable hit it is placed at, which its ZH marks: its number among them as the scan buffered them, -1 for none.
/// The default is the intergenic one: gDNA, ZW 1, at the first hit.
struct FragmentTags {
    const char* transcript = ".";
    const char* gene = ".";
    const char* gene_name = ".";
    int32_t transcript_index = -1;
    int32_t gene_index = -1;
    int32_t flags = AF_GDNA_INTERGENIC;
    float posterior = 1.0f;
    const char* frag_class = ".";
    int32_t n_candidates = 0;
    int32_t locus = -1;
    int32_t hit = 0;
};

/// Compact lookup table mapping ``frag_id`` to its annotation row index (last row wins on duplicate ids).
///
/// Normal scans emit dense non-negative fragment ids, which take a flat array (4 bytes/slot up to INT32_MAX rows,
/// 8 bytes/slot above) with O(1) lookup and a single allocation. Negative or sparse ids fall back to a sorted
/// ``(frag_id, row)`` vector (16 bytes/entry, O(log N) lookup).
class FragIdIndex {
public:
    enum class Mode : uint8_t { Empty, Dense32, Dense64, Sparse };

    FragIdIndex() = default;

    FragIdIndex(const int64_t* frag_ids, int64_t n,
                int64_t max_dense32_rows = std::numeric_limits<int32_t>::max()) {
        if (n <= 0) return;

        bool all_nonneg = true;
        int64_t max_fid = 0;
        for (int64_t i = 0; i < n; ++i) {
            const int64_t fid = frag_ids[i];
            if (fid < 0) {
                all_nonneg = false;
                break;
            }
            if (fid > max_fid) max_fid = fid;
        }

        // Break-even vs. sparse: dense32 uses 4 B/slot, so 4 * n slots matches the 16 B/entry sorted (id, row) vector.
        constexpr uint64_t kDenseFactor = 4;
        // 4 KiB slack keeps small tables with moderate gaps on the O(1) dense path.
        constexpr uint64_t kDenseSlack = 1024;
        const uint64_t un = static_cast<uint64_t>(n);
        const uint64_t dense_limit =
            (un <= (std::numeric_limits<uint64_t>::max() - kDenseSlack) / kDenseFactor)
                ? (kDenseFactor * un + kDenseSlack)
                : std::numeric_limits<uint64_t>::max();

        const bool use_dense = all_nonneg && max_fid < std::numeric_limits<int64_t>::max() &&
                               static_cast<uint64_t>(max_fid) <= dense_limit &&
                               static_cast<uint64_t>(max_fid) < std::numeric_limits<size_t>::max();
        if (use_dense) {
            const size_t table_size = static_cast<size_t>(max_fid) + 1;
            if (n <= max_dense32_rows && n <= static_cast<int64_t>(std::numeric_limits<int32_t>::max())) {
                mode_ = Mode::Dense32;
                dense32_.assign(table_size, int32_t{-1});
                for (int64_t i = 0; i < n; ++i)
                    dense32_[static_cast<size_t>(frag_ids[i])] = static_cast<int32_t>(i);
            } else {
                mode_ = Mode::Dense64;
                dense64_.assign(table_size, int64_t{-1});
                for (int64_t i = 0; i < n; ++i) dense64_[static_cast<size_t>(frag_ids[i])] = i;
            }
            return;
        }

        mode_ = Mode::Sparse;
        sparse_.reserve(static_cast<size_t>(n));
        for (int64_t i = 0; i < n; ++i) sparse_.emplace_back(frag_ids[i], i);
        std::sort(sparse_.begin(), sparse_.end());
        size_t out = 0;
        for (size_t i = 0; i < sparse_.size(); ++i) {
            if (out > 0 && sparse_[out - 1].first == sparse_[i].first) {
                sparse_[out - 1].second = sparse_[i].second;
            } else {
                sparse_[out++] = sparse_[i];
            }
        }
        sparse_.resize(out);
    }

    int64_t find(int64_t frag_id) const noexcept {
        switch (mode_) {
            case Mode::Dense32:
                if (frag_id < 0 || static_cast<uint64_t>(frag_id) >= dense32_.size()) return -1;
                return static_cast<int64_t>(dense32_[static_cast<size_t>(frag_id)]);
            case Mode::Dense64:
                if (frag_id < 0 || static_cast<uint64_t>(frag_id) >= dense64_.size()) return -1;
                return dense64_[static_cast<size_t>(frag_id)];
            case Mode::Sparse: {
                const auto it = std::lower_bound(
                    sparse_.begin(), sparse_.end(), frag_id,
                    [](const std::pair<int64_t, int64_t>& entry, int64_t key) { return entry.first < key; });
                if (it != sparse_.end() && it->first == frag_id) return it->second;
                return -1;
            }
            case Mode::Empty:
                return -1;
        }
        return -1;
    }

    const char* mode_name() const noexcept {
        switch (mode_) {
            case Mode::Empty:   return "empty";
            case Mode::Dense32: return "dense32";
            case Mode::Dense64: return "dense64";
            case Mode::Sparse:  return "sparse";
        }
        return "empty";
    }

private:
    Mode mode_ = Mode::Empty;
    std::vector<int32_t> dense32_;
    std::vector<int64_t> dense64_;
    std::vector<std::pair<int64_t, int64_t>> sparse_;
};

/// One write() call: the files, the read-pair walk, the current read pair's records, and what the pass has counted.
class AnnotationPass {
public:
    AnnotationPass(const std::string& bam_path, const std::string& output_path,
                   const BamAnnotationWriter::Annotations& annotations, const std::vector<std::string>& t_ids,
                   const std::vector<std::string>& g_ids, const std::vector<std::string>& g_names,
                   const FragmentResolver& resolver, ResolverPolicy policy, SJTagMode sj_tag_mode,
                   bool skip_duplicates, bool include_multimap, bool parallel_compression,
                   const std::string& program_version, const std::string& program_description);

    nb::dict run();

private:
    void emit(bam1_t* record);
    void close_pair();
    void stamp_template();
    void stamp_unplaced(int32_t flags, const char* frag_class);
    void stamp_placed(const TemplateJudgment& judgment);
    FragmentTags tags_of(int64_t frag_id) const;
    void stamp_record(size_t index, const FragmentTags& tags, int32_t placed_here, const char* splice_label);

    const std::string& bam_path_;
    const std::string& output_path_;
    const BamAnnotationWriter::Annotations& ann_;
    const std::vector<std::string>& t_ids_;
    const std::vector<std::string>& g_ids_;
    const std::vector<std::string>& g_names_;
    const FragmentResolver& resolver_;
    const bool skip_duplicates_;
    const bool include_multimap_;

    HtsFile in_;
    BamHeader hdr_;
    HtsFile out_;
    RecordParser parser_;

    // Preserve physical order, including filtered records between mates.
    // eligible_ borrows the owned BAMs corresponding to records_ only.
    std::vector<BamRecord> pending_;
    std::vector<bam1_t*> eligible_;
    std::vector<ParsedAlignment> records_;
    // All its records' flags together, and what its eligible ones held
    uint16_t pair_flags_ = 0;
    RecordCounts pair_records_;
    size_t name_hash_ = 0;
    int64_t frag_id_ = 0;

    ResolverScratch scratch_;
    FragIdIndex row_of_;  // frag_id -> annotation row
    JudgeScratch judge_;
    PairLedger ledger_;
    RecordCounts record_counts_;
    int64_t n_nm_conflicting_ = 0;
    int64_t n_unique_unspliced_mismatches_ = 0;
    int64_t n_unique_unspliced_bases_ = 0;
    int64_t n_records_read_ = 0;
    int64_t n_records_written_ = 0;
};

HtsFile open_input(const std::string& path) {
    HtsFile fp(hts_open(path.c_str(), "rb"));
    if (!fp) throw std::runtime_error("Failed to open BAM: " + path);
    return fp;
}

BamHeader read_header(htsFile* fp, const std::string& path) {
    BamHeader hdr(sam_hdr_read(fp));
    if (!hdr) throw std::runtime_error("Failed to read header: " + path);
    return hdr;
}

BamHeader add_rigel_pg(BamHeader hdr, const std::string& version, const std::string& description) {
    int rc = 0;
    if (!version.empty() && !description.empty()) {
        rc = sam_hdr_add_pg(hdr.get(), "rigel", "VN", version.c_str(), "DS", description.c_str(), nullptr);
    } else if (!version.empty()) {
        rc = sam_hdr_add_pg(hdr.get(), "rigel", "VN", version.c_str(), nullptr);
    } else if (!description.empty()) {
        rc = sam_hdr_add_pg(hdr.get(), "rigel", "DS", description.c_str(), nullptr);
    } else {
        rc = sam_hdr_add_pg(hdr.get(), "rigel", nullptr);
    }
    if (rc < 0) throw std::runtime_error("Failed to add @PG header line");
    return hdr;
}

HtsFile open_output(const std::string& path, const bam_hdr_t* hdr, bool parallel_compression) {
    HtsFile out(hts_open(path.c_str(), "wb"));
    if (!out) throw std::runtime_error("Failed to open output: " + path);
    // One BGZF worker is enough to overlap compression with the
    // ordered walk. Check the final flush at close before publication.
    if (parallel_compression && hts_set_threads(out.get(), 1) != 0)
        throw std::runtime_error("Failed to configure BAM compression: " + path);
    if (sam_hdr_write(out.get(), hdr) < 0) throw std::runtime_error("Failed to write header: " + path);
    return out;
}

AnnotationPass::AnnotationPass(const std::string& bam_path, const std::string& output_path,
                               const BamAnnotationWriter::Annotations& annotations,
                               const std::vector<std::string>& t_ids, const std::vector<std::string>& g_ids,
                               const std::vector<std::string>& g_names, const FragmentResolver& resolver,
                               ResolverPolicy policy, SJTagMode sj_tag_mode, bool skip_duplicates,
                               bool include_multimap, bool parallel_compression, const std::string& program_version,
                               const std::string& program_description)
    : bam_path_(bam_path),
      output_path_(output_path),
      ann_(annotations),
      t_ids_(t_ids),
      g_ids_(g_ids),
      g_names_(g_names),
      resolver_(resolver),
      skip_duplicates_(skip_duplicates),
      include_multimap_(include_multimap),
      in_(open_input(bam_path)),
      hdr_(add_rigel_pg(read_header(in_.get(), bam_path), program_version, program_description)),
      out_(open_output(output_path, hdr_.get(), parallel_compression)),
      parser_(hdr_.get(), resolver, sj_tag_mode),
      scratch_(resolver.n_transcripts(), policy),
      row_of_(ann_.frag_ids.data(), ann_.size) {}

nb::dict AnnotationPass::run() {
    BamRecord b = new_bam_record();
    ReadPairRuns runs;
    int read_ret = 0;
    while ((read_ret = sam_read1(in_.get(), hdr_.get(), b.get())) >= 0) {
        ++n_records_read_;
        clear_annotation(b.get());
        const bool pair_open = runs.open();
        if (runs.opens(b.get())) {
            if (pair_open) close_pair();
            ledger_.n_read_pairs++;
        }
        pair_flags_ |= b->core.flag;
        const bool filtered = (b->core.flag & BAM_FUNMAP) || leaves_pair_out(pair_flags_, skip_duplicates_);
        if (filtered) {
            ++ledger_.filtered;
            // A prefix (including an entirely filtered run) needs no buffering.
            if (pending_.empty()) {
                emit(b.get());
                continue;
            }
        }
        BamRecord copy(bam_dup1(b.get()));
        if (!copy) throw std::bad_alloc();
        pending_.push_back(std::move(copy));
        if (filtered) continue;

        require_paired_record(b.get());
        if (records_.empty()) name_hash_ = runs.name_hash();
        eligible_.push_back(pending_.back().get());
        // The scan's own parser, so the annotated BAM sees the evidence the scan saw
        records_.emplace_back();
        parser_.parse(b.get(), &pair_records_, records_.back());
    }
    if (read_ret < -1) throw read_error(bam_path_, read_ret, n_records_read_);
    if (runs.open()) close_pair();
    if (hts_close(out_.release()) < 0) throw std::runtime_error("Failed to close output: " + output_path_);

    nb::dict summary;
    ledger_.export_to(summary);
    summary["n_nm_tag_missing"] = record_counts_.nm_tag.missing;
    summary["n_nm_tag_invalid"] = record_counts_.nm_tag.invalid;
    summary["n_nm_conflicting"] = n_nm_conflicting_;
    summary["n_unique_unspliced_mismatches"] = n_unique_unspliced_mismatches_;
    summary["n_unique_unspliced_bases"] = n_unique_unspliced_bases_;
    summary["n_records_written"] = n_records_written_;
    return summary;
}

/// Close the read pair just read: one with an eligible record is written as a template, given the next frag_id as the
/// scan gives it; one without, or one its flags leave out, is excluded and written without tags.
void AnnotationPass::close_pair() {
    if (ledger_.leaves_out(std::exchange(pair_flags_, 0), skip_duplicates_, records_.size()))
        records_.clear();
    else
        record_counts_.merge_from(pair_records_);
    pair_records_ = {};
    if (records_.empty()) {
        ledger_.n_excluded++;
    } else {
        stamp_template();
        ++frag_id_;
    }
    for (const auto& record : pending_) emit(record.get());
    records_.clear();
    eligible_.clear();
    pending_.clear();
}

/// The scan's judgment, replayed: a withheld template is written unresolved, its class the outcome's label; one the
/// multimap option excludes is written as dropped; a placed one with its annotation.
void AnnotationPass::stamp_template() {
    const TemplateRecords records{records_.data(), records_.size()};
    const TemplateJudgment judgment = judge_template(records, frag_id_, name_hash_, include_multimap_, resolver_,
                                                     scratch_, judge_, ledger_);
    n_nm_conflicting_ += judgment.hits.n_nm_conflicting;
    if (judgment.placed()) stamp_placed(judgment);
    else if (judgment.outcome == PAIR_EXCLUDED_BY_OPTION) stamp_unplaced(AF_MULTIMAPPER_DROP, ".");
    else stamp_unplaced(AF_UNRESOLVED, withheld_label(judgment.outcome));
}

void AnnotationPass::stamp_unplaced(int32_t flags, const char* frag_class) {
    FragmentTags tags;
    tags.flags = flags;
    tags.posterior = 0.0f;
    tags.frag_class = frag_class;
    for (size_t i = 0; i < records_.size(); ++i) stamp_record(i, tags, 0, "unknown");
}

/// A placed read pair. Two records carry ZH 1, one of each mate: of the records that write the two alignments of the hit
/// the pair is placed at, the two the aligner paired (`pair_match_score`), so the BAM's ZH 1 records hold each read pair
/// once; a pair that no pool holds has none. Every other used record carries ZH 0 and the splice type of its own
/// placement: the usable hit in which a record of the other mate matches it best, of equal matches one with neither of
/// the two. Unused records are stamped ``unused_alignment``. Each input record is emitted once, in input order.
void AnnotationPass::stamp_placed(const TemplateJudgment& judgment) {
    const std::vector<Hit>& hits = judgment.hits.hits;
    const std::vector<char>& used = judge_.used;
    const FragmentTags tags = tags_of(frag_id_);

    // The hits in the order the scan buffered them: those with a transcript candidate, then the intergenic ones
    std::vector<const char*> splice_label;
    std::vector<size_t> buffered, intergenic;
    for (const Hit& hit : hits) {
        AssembledFragment frag;
        ResolvedFragment resolved;
        resolve_hit(hit, resolver_, scratch_, frag, resolved);
        if (hits.size() == 1 && frag.introns.empty()) {
            n_unique_unspliced_mismatches_ += frag.nm;
            n_unique_unspliced_bases_ += frag.aligned_with_nm;
        }
        (resolved.t_inds.empty() ? intergenic : buffered).push_back(splice_label.size());
        splice_label.push_back(splice_type_label(resolved.splice_type));
    }
    buffered.insert(buffered.end(), intergenic.begin(), intergenic.end());

    // The used records that write each location: its representative first, then its aliases in input order
    std::vector<std::vector<size_t>> writers(records_.size());
    for (size_t i = 0; i < records_.size(); ++i) {
        if (!used[i]) continue;
        const int32_t alias = judgment.hits.alias_of[i];
        if (alias < 0) writers[i].insert(writers[i].begin(), i);
        else writers[static_cast<size_t>(alias)].push_back(i);
    }
    const auto each_record_pair = [&](size_t h, const auto& visit) {
        for (size_t x1 : writers[static_cast<size_t>(hits[h].r1 - records_.data())])
            for (size_t x2 : writers[static_cast<size_t>(hits[h].r2 - records_.data())])
                visit(x1, x2, pair_match_score(eligible_[x1], eligible_[x2]));
    };

    std::vector<char> placed_here(records_.size(), 0);
    std::vector<const char*> label(records_.size(), nullptr);
    // A BAM that changed since the scan may lack the hit: the pass's counts then differ from the scan's and refuse it
    if (tags.hit >= 0 && static_cast<size_t>(tags.hit) < buffered.size()) {
        const size_t h = buffered[static_cast<size_t>(tags.hit)];
        std::pair<size_t, size_t> placed{0, 0};
        int best_score = -1;
        each_record_pair(h, [&](size_t x1, size_t x2, int score) {
            if (score <= best_score) return;
            best_score = score;
            placed = {x1, x2};
        });
        for (size_t x : {placed.first, placed.second}) {
            placed_here[x] = 1;
            label[x] = splice_label[h];
        }
    }
    std::vector<std::pair<int, bool>> best(records_.size(), {-1, false});  // the match, and whether apart from the two
    for (size_t h = 0; h < hits.size(); ++h) {
        each_record_pair(h, [&](size_t x1, size_t x2, int score) {
            const std::pair<int, bool> rank{score, !placed_here[x1] && !placed_here[x2]};
            for (size_t x : {x1, x2}) {
                if (placed_here[x] || rank <= best[x]) continue;
                best[x] = rank;
                label[x] = splice_label[h];
            }
        });
    }

    FragmentTags unused_tags = tags;
    unused_tags.frag_class = "unused_alignment";
    for (size_t i = 0; i < records_.size(); ++i) {
        if (used[i]) stamp_record(i, tags, placed_here[i], label[i]);
        else stamp_record(i, unused_tags, 0, "unknown");
    }
}

FragmentTags AnnotationPass::tags_of(int64_t frag_id) const {
    FragmentTags tags;
    const int64_t row = row_of_.find(frag_id);
    if (row < 0) return tags;
    tags.transcript_index = ann_.best_tid.data()[row];
    tags.gene_index = ann_.best_gid.data()[row];
    tags.flags = ann_.tx_flags.data()[row];
    tags.posterior = ann_.posterior.data()[row];
    tags.frag_class = frag_class_label(ann_.frag_class.data()[row]);
    tags.n_candidates = ann_.n_candidates.data()[row];
    tags.locus = ann_.locus_id.data()[row];
    tags.hit = ann_.hit.data()[row];
    const auto in = [](int32_t i, const std::vector<std::string>& names) {
        return i >= 0 && i < static_cast<int32_t>(names.size());
    };
    if (in(tags.transcript_index, t_ids_)) tags.transcript = t_ids_[tags.transcript_index].c_str();
    if (in(tags.gene_index, g_ids_)) tags.gene = g_ids_[tags.gene_index].c_str();
    if (in(tags.gene_index, g_names_)) tags.gene_name = g_names_[tags.gene_index].c_str();
    return tags;
}

/// Stamp the record at ``index`` (the fragment's tags, then its own ZH and ZS).
void AnnotationPass::stamp_record(size_t index, const FragmentTags& tags, int32_t placed_here,
                                  const char* splice_label) {
    bam1_t* r = eligible_[index];
    set_tag_str(r, "ZT", tags.transcript);
    set_tag_str(r, "ZG", tags.gene);
    set_tag_str(r, "ZR", tags.gene_name);
    set_tag_int(r, "ZI", tags.transcript_index);
    set_tag_int(r, "ZJ", tags.gene_index);
    set_tag_int(r, "ZF", tags.flags);
    set_tag_float(r, "ZW", tags.posterior);
    set_tag_str(r, "ZC", tags.frag_class);
    set_tag_int(r, "ZH", placed_here);
    set_tag_int(r, "ZN", tags.n_candidates);
    set_tag_str(r, "ZS", splice_label);
    set_tag_int(r, "ZL", tags.locus);
}

void AnnotationPass::emit(bam1_t* record) {
    if (sam_write1(out_.get(), hdr_.get(), record) < 0) throw std::runtime_error("Failed to write BAM record");
    ++n_records_written_;
}

}  // namespace

nb::dict BamAnnotationWriter::write(const std::string& bam_path, const std::string& output_path,
                                    const Annotations& annotations, const std::vector<std::string>& t_ids,
                                    const std::vector<std::string>& g_ids,
                                    const std::vector<std::string>& g_names, bool parallel_compression,
                                    const std::string& program_version,
                                    const std::string& program_description) const {
    AnnotationPass pass(bam_path, output_path, annotations, t_ids, g_ids, g_names, *resolver_, policy_,
                        sj_tag_mode_, skip_duplicates_, include_multimap_, parallel_compression, program_version,
                        program_description);
    return pass.run();
}

/// Test seam for ``rigel._bam_impl.testing``: build a ``FragIdIndex`` over ``frag_ids`` and look up ``queries``.
std::pair<std::string, std::vector<int64_t>> frag_id_index_lookup(const int64_t* frag_ids, int64_t n_frag_ids,
                                                                  const int64_t* queries, int64_t n_queries,
                                                                  int64_t max_dense32_rows) {
    if (n_frag_ids < 0 || n_queries < 0 || max_dense32_rows < 0)
        throw std::invalid_argument("frag_id_index_lookup: counts and max_dense32_rows must be non-negative");
    const FragIdIndex index(frag_ids, n_frag_ids, max_dense32_rows);
    std::vector<int64_t> rows(static_cast<size_t>(n_queries));
    for (int64_t i = 0; i < n_queries; ++i) rows[static_cast<size_t>(i)] = index.find(queries[i]);
    return {std::string(index.mode_name()), std::move(rows)};
}

}  // namespace rigel
