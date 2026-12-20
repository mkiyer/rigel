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
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "constants.h"
#include "scan/labels.h"
#include "scan/template_hits.h"

namespace nb = nanobind;

namespace rigel {

BamAnnotationWriter::BamAnnotationWriter(const FragmentResolver& resolver, const std::string& sj_tag_spec,
                                         bool skip_duplicates, bool include_multimap, int32_t max_fragment_length,
                                         int32_t intron_overhang_tolerance)
    : resolver_(&resolver),
      sj_tag_mode_(parse_sj_tag_spec(sj_tag_spec)),
      skip_duplicates_(skip_duplicates),
      include_multimap_(include_multimap),
      policy_(max_fragment_length, intron_overhang_tolerance, sj_tag_mode_ == SJTagMode::AUTO) {}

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
// Walk the old fields once before adding any new ones.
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

/// Lexicographic matching weight over observed physical-pair evidence, conflict avoidance, cardinality and winner
/// preference. Forms an ordered abelian group so exact Kuhn-Munkres operates without magic bases or overflow.
struct MatchWeight {
    int64_t physical = 0;      // 1 when score >= 2 (observed physical pair)
    int64_t quality = 0;       // score when score >= 2, else 0
    int64_t non_conflict = 0;  // 1 when score == 1 (unbacked but non-conflicting HI)
    int64_t edges = 0;         // 1 for any valid usable-hit edge
    int64_t primary = 0;       // 1 for a winning hit

    bool operator==(const MatchWeight& o) const {
        return std::tie(physical, quality, non_conflict, edges, primary) ==
               std::tie(o.physical, o.quality, o.non_conflict, o.edges, o.primary);
    }
    bool operator<(const MatchWeight& o) const {
        return std::tie(physical, quality, non_conflict, edges, primary) <
               std::tie(o.physical, o.quality, o.non_conflict, o.edges, o.primary);
    }
    MatchWeight operator+(const MatchWeight& o) const {
        return {physical + o.physical, quality + o.quality, non_conflict + o.non_conflict, edges + o.edges,
                primary + o.primary};
    }
    MatchWeight operator-(const MatchWeight& o) const {
        return {physical - o.physical, quality - o.quality, non_conflict - o.non_conflict, edges - o.edges,
                primary - o.primary};
    }
    MatchWeight operator-() const { return {-physical, -quality, -non_conflict, -edges, -primary}; }
};

MatchWeight edge_weight(int score, bool primary) {
    return {score >= 2 ? 1 : 0, score >= 2 ? score : 0, score == 1 ? 1 : 0, 1, primary ? 1 : 0};
}

/// Assign every row to a distinct column, with rows <= columns. Compute costs on demand.
/// The worst case takes O(rows^2 * columns) time and O(rows + columns) auxiliary storage.
template <class Cost>
std::vector<size_t> hungarian_min_cost(size_t rows, size_t columns, const Cost& cost) {
    constexpr MatchWeight kInf{std::numeric_limits<int64_t>::max() / 4, 0, 0, 0, 0};
    std::vector<MatchWeight> u(rows + 1), v(columns + 1), minv(columns + 1);
    std::vector<size_t> p(columns + 1, 0), way(columns + 1, 0);
    std::vector<char> used(columns + 1);
    for (size_t i = 1; i <= rows; ++i) {
        p[0] = i;
        size_t j0 = 0;
        std::fill(minv.begin(), minv.end(), kInf);
        std::fill(used.begin(), used.end(), 0);
        do {
            used[j0] = 1;
            const size_t i0 = p[j0];
            MatchWeight delta = kInf;
            size_t j1 = 0;
            for (size_t j = 1; j <= columns; ++j) {
                if (used[j]) continue;
                const MatchWeight cur = cost(i0 - 1, j - 1) - u[i0] - v[j];
                if (cur < minv[j]) {
                    minv[j] = cur;
                    way[j] = j0;
                }
                // At equal cost a free column completes this augmentation immediately.
                if (minv[j] < delta || (minv[j] == delta && p[j] == 0 && p[j1] != 0)) {
                    delta = minv[j];
                    j1 = j;
                }
            }
            for (size_t j = 0; j <= columns; ++j) {
                if (used[j]) {
                    u[p[j]] = u[p[j]] + delta;
                    v[j] = v[j] - delta;
                } else {
                    minv[j] = minv[j] - delta;
                }
            }
            j0 = j1;
        } while (p[j0] != 0);
        do {
            const size_t j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
        } while (j0 != 0);
    }
    std::vector<size_t> col_of_row(rows);
    for (size_t j = 1; j <= columns; ++j)
        if (p[j] != 0) col_of_row[p[j] - 1] = j - 1;
    return col_of_row;
}

/// The tags every record of one fragment carries: its winning transcript and gene (ZT, ZG, ZR by name; ZI, ZJ by
/// index, -1 unassigned), its outcome flags (ZF), posterior (ZW), class (ZC), candidates (ZN) and locus (ZL, -1 none).
/// The default is the intergenic one: gDNA, ZW 1.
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
                   bool skip_duplicates, bool include_multimap, bool parallel_compression);

    nb::dict run();

private:
    void emit(bam1_t* record);
    void close_pair();
    void stamp_template();
    void stamp_unplaced(int32_t flags, const char* frag_class);
    void stamp_placed(const TemplateJudgment& judgment);
    FragmentTags tags_of(int64_t frag_id, bool& annotated) const;
    void stamp_record(size_t index, const FragmentTags& tags, int32_t primary, const char* splice_label);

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
                               bool include_multimap, bool parallel_compression)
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
      hdr_(read_header(in_.get(), bam_path)),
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
        const bool pair_open = runs.open();
        if (runs.opens(b.get())) {
            if (pair_open) close_pair();
            ledger_.n_read_pairs++;
        }
        const bool filtered = is_filtered(b->core.flag, skip_duplicates_);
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
        parser_.parse(b.get(), &record_counts_, records_.back());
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
/// scan gives it; one without is excluded.
void AnnotationPass::close_pair() {
    if (records_.empty()) {
        ledger_.n_excluded++;
        return;
    }
    stamp_template();
    ++frag_id_;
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

/// A placed read pair: every usable hit is resolved up front, then physical R1 and R2 records are paired by global
/// maximum-weight bipartite matching over observed mate evidence (reciprocal/one-way mate coordinates and HI tags),
/// conflict avoidance, cardinality and winner preference. Any remaining unmatched used record (a genuinely shared
/// single-mate record's extra partner, a one-mate hit or a leftover alias) takes its best-matching usable hit's stamp
/// and upgrades a genuinely shared partner when the winning hit would otherwise have no record on that mate side.
/// Unused records are stamped ``unused_alignment``. Each input record is emitted once, in input order.
void AnnotationPass::stamp_placed(const TemplateJudgment& judgment) {
    const std::vector<int32_t>& verdicts = judge_.verdicts;
    const std::vector<char>& used = judge_.used;
    const auto first_usable =
        static_cast<int>(std::find(verdicts.begin(), verdicts.end(), HIT_USABLE) - verdicts.begin());
    bool annotated = false;
    const FragmentTags tags = tags_of(frag_id_, annotated);

    struct UsableHitInfo {
        const Hit* hit;
        bool primary;
        const char* splice_label;
    };
    std::vector<UsableHitInfo> usable_hits;
    usable_hits.reserve(static_cast<size_t>(judgment.n_usable));
    for (int h = 0; h < static_cast<int>(judgment.hits.hits.size()); ++h) {
        if (verdicts[h] != HIT_USABLE) continue;
        const Hit& hit = judgment.hits.hits[h];
        AssembledFragment frag;
        ResolvedFragment resolved;
        resolve_hit(hit, resolver_, scratch_, frag, resolved);
        if (judgment.n_usable == 1 && frag.introns.empty()) {
            n_unique_unspliced_mismatches_ += frag.nm;
            n_unique_unspliced_bases_ += frag.aligned_with_nm;
        }
        bool primary = judgment.n_usable == 1;
        if (!primary && annotated && tags.transcript_index >= 0)
            primary = std::find(resolved.t_inds.begin(), resolved.t_inds.end(), tags.transcript_index) !=
                      resolved.t_inds.end();
        else if (!primary && !annotated)
            primary = h == first_usable;
        usable_hits.push_back({&hit, primary, splice_type_label(resolved.splice_type)});
    }

    // Per location representative: the representative first, followed by its used aliases in input order.
    std::vector<std::vector<size_t>> pool(records_.size());
    std::vector<size_t> rep_of(records_.size(), 0);
    std::vector<size_t> r1_recs;
    std::vector<size_t> r2_recs;
    for (size_t i = 0; i < records_.size(); ++i) {
        if (!used[i]) continue;
        const int32_t alias = judgment.hits.alias_of[i];
        const size_t rep = alias < 0 ? i : static_cast<size_t>(alias);
        rep_of[i] = rep;
        if (alias < 0) pool[i].insert(pool[i].begin(), i);
        else pool[rep].push_back(i);
        if (records_[i].is_read1()) r1_recs.push_back(i);
        else r2_recs.push_back(i);
    }

    struct RecordStamp {
        bool assigned = false;
        int32_t primary = 0;
        const char* splice_label = "unknown";
    };
    std::vector<RecordStamp> stamps(records_.size());

    // Step 1: exact maximum-weight bipartite matching between used physical R1 and R2 records.
    if (usable_hits.size() == 1) {
        const UsableHitInfo& info = usable_hits.front();
        const RecordStamp stamp{true, info.primary ? 1 : 0, info.splice_label};
        for (size_t i = 0; i < records_.size(); ++i)
            if (used[i]) stamps[i] = stamp;
    } else if (!r1_recs.empty() && !r2_recs.empty()) {
        std::unordered_map<uint64_t, size_t> hit_for_reps;
        hit_for_reps.reserve(usable_hits.size());
        const auto rep_key = [](size_t r1, size_t r2) {
            return (static_cast<uint64_t>(r1) << 32) | static_cast<uint64_t>(r2);
        };
        for (size_t h = 0; h < usable_hits.size(); ++h) {
            const Hit* hit = usable_hits[h].hit;
            if (!hit->r1 || !hit->r2) continue;
            const size_t rep1 = static_cast<size_t>(hit->r1 - records_.data());
            const size_t rep2 = static_cast<size_t>(hit->r2 - records_.data());
            hit_for_reps.emplace(rep_key(rep1, rep2), h);
        }

        const bool rows_are_r1 = r1_recs.size() <= r2_recs.size();
        const auto& rows = rows_are_r1 ? r1_recs : r2_recs;
        const auto& columns = rows_are_r1 ? r2_recs : r1_recs;
        const auto hit_for_records = [&](size_t row, size_t column) -> const UsableHitInfo* {
            const size_t row_rep = rep_of[row];
            const size_t col_rep = rep_of[column];
            const uint64_t key = rows_are_r1 ? rep_key(row_rep, col_rep) : rep_key(col_rep, row_rep);
            const auto it = hit_for_reps.find(key);
            return it == hit_for_reps.end() ? nullptr : &usable_hits[it->second];
        };
        const auto cost = [&](size_t i, size_t j) {
            const size_t row = rows[i], column = columns[j];
            const UsableHitInfo* info = hit_for_records(row, column);
            if (!info) return MatchWeight{};
            return -edge_weight(pair_match_score(eligible_[row], eligible_[column]), info->primary);
        };
        const auto match = hungarian_min_cost(rows.size(), columns.size(), cost);
        for (size_t i = 0; i < rows.size(); ++i) {
            const size_t row = rows[i], column = columns[match[i]];
            const UsableHitInfo* info = hit_for_records(row, column);
            if (!info) continue;
            const RecordStamp stamp{true, info->primary ? 1 : 0, info->splice_label};
            stamps[row] = stamp;
            stamps[column] = stamp;
        }
    }

    // Step 2: stamp any remaining unmatched used records (genuinely shared single-mate partners, one-mate hits, or
    // leftover aliases). Process winning matches before non-winning ones, and upgrade a genuinely shared partner only
    // when that mate side has no winning record yet.
    struct UnmatchedChoice {
        size_t rec_idx;
        const UsableHitInfo* info;
        size_t other_rep;
        bool has_mate;
    };
    std::vector<UnmatchedChoice> unmatched;
    for (size_t i = 0; i < records_.size(); ++i) {
        if (!used[i] || stamps[i].assigned) continue;
        const size_t rep = rep_of[i];
        const UsableHitInfo* best_info = nullptr;
        size_t best_other_rep = 0;
        bool best_has_mate = false;
        int best_score = -1;
        int best_primary = -1;
        for (const UsableHitInfo& info : usable_hits) {
            const bool is_r1 = info.hit->r1 && static_cast<size_t>(info.hit->r1 - records_.data()) == rep;
            const bool is_r2 = info.hit->r2 && static_cast<size_t>(info.hit->r2 - records_.data()) == rep;
            if (!is_r1 && !is_r2) continue;
            const ParsedAlignment* mate = is_r1 ? info.hit->r2 : info.hit->r1;
            int score = 0;
            size_t other_rep = 0;
            if (mate) {
                other_rep = static_cast<size_t>(mate - records_.data());
                score = -1;
                for (size_t other : pool[other_rep])
                    score = std::max(score, pair_match_score(eligible_[i], eligible_[other]));
            }
            const int pri = info.primary ? 1 : 0;
            if (!best_info || score > best_score || (score == best_score && pri > best_primary)) {
                best_info = &info;
                best_other_rep = other_rep;
                best_has_mate = mate != nullptr;
                best_score = score;
                best_primary = pri;
            }
        }
        if (best_info) unmatched.push_back({i, best_info, best_other_rep, best_has_mate});
    }

    const auto apply_unmatched = [&](const UnmatchedChoice& c) {
        const RecordStamp stamp{true, c.info->primary ? 1 : 0, c.info->splice_label};
        stamps[c.rec_idx] = stamp;
        if (!c.info->primary || !c.has_mate) return;
        const bool target_is_r1 = records_[c.other_rep].is_read1();
        for (size_t i = 0; i < records_.size(); ++i)
            if (records_[i].is_read1() == target_is_r1 && stamps[i].assigned && stamps[i].primary == 1) return;
        size_t best_x = 0;
        int best_score = -1;
        bool found = false;
        for (size_t x : pool[c.other_rep]) {
            if (!stamps[x].assigned) continue;
            const int s = pair_match_score(eligible_[c.rec_idx], eligible_[x]);
            if (s > best_score) {
                best_score = s;
                best_x = x;
                found = true;
            }
        }
        if (found) stamps[best_x] = stamp;
    };

    for (const UnmatchedChoice& c : unmatched)
        if (c.info->primary) apply_unmatched(c);
    for (const UnmatchedChoice& c : unmatched)
        if (!c.info->primary) apply_unmatched(c);

    // Step 3: if a usable hit resolved to the winning transcript yet no record received ZH=1 (e.g. when the winning
    // transcript is reachable only by a cross pair whose R1 and R2 were each paired with higher-scoring physical
    // non-winning partners), stamp the winning hit's best physical record pair with ZH=1 and its ZS.
    const bool any_primary_hit = std::any_of(usable_hits.begin(), usable_hits.end(),
                                             [](const UsableHitInfo& info) { return info.primary; });
    const bool any_primary_stamp = std::any_of(stamps.begin(), stamps.end(),
                                               [](const RecordStamp& s) { return s.assigned && s.primary == 1; });
    if (any_primary_hit && !any_primary_stamp) {
        const UsableHitInfo* best_win = nullptr;
        size_t best_r1 = 0, best_r2 = 0;
        bool best_has_r1 = false, best_has_r2 = false;
        int best_score = -1;
        for (const UsableHitInfo& info : usable_hits) {
            if (!info.primary) continue;
            const bool has_r1 = info.hit->r1 != nullptr;
            const bool has_r2 = info.hit->r2 != nullptr;
            if (has_r1 && has_r2) {
                const size_t rep1 = static_cast<size_t>(info.hit->r1 - records_.data());
                const size_t rep2 = static_cast<size_t>(info.hit->r2 - records_.data());
                for (size_t x1 : pool[rep1]) {
                    for (size_t x2 : pool[rep2]) {
                        const int sc = pair_match_score(eligible_[x1], eligible_[x2]);
                        if (!best_win || sc > best_score) {
                            best_win = &info;
                            best_r1 = x1;
                            best_r2 = x2;
                            best_has_r1 = true;
                            best_has_r2 = true;
                            best_score = sc;
                        }
                    }
                }
            } else if (has_r1 || has_r2) {
                const size_t rep = static_cast<size_t>((has_r1 ? info.hit->r1 : info.hit->r2) - records_.data());
                if (!pool[rep].empty() && (!best_win || 0 > best_score)) {
                    best_win = &info;
                    best_r1 = has_r1 ? pool[rep].front() : 0;
                    best_r2 = has_r2 ? pool[rep].front() : 0;
                    best_has_r1 = has_r1;
                    best_has_r2 = has_r2;
                    best_score = 0;
                }
            }
        }
        if (best_win) {
            const RecordStamp win_stamp{true, 1, best_win->splice_label};
            if (best_has_r1) stamps[best_r1] = win_stamp;
            if (best_has_r2) stamps[best_r2] = win_stamp;
        }
    }

    FragmentTags unused_tags = tags;
    unused_tags.frag_class = "unused_alignment";
    for (size_t i = 0; i < records_.size(); ++i) {
        if (stamps[i].assigned)
            stamp_record(i, tags, stamps[i].primary, stamps[i].splice_label);
        else
            stamp_record(i, unused_tags, 0, "unknown");
    }
}

FragmentTags AnnotationPass::tags_of(int64_t frag_id, bool& annotated) const {
    FragmentTags tags;
    const int64_t row = row_of_.find(frag_id);
    annotated = row >= 0;
    if (!annotated) return tags;
    tags.transcript_index = ann_.best_tid.data()[row];
    tags.gene_index = ann_.best_gid.data()[row];
    tags.flags = ann_.tx_flags.data()[row];
    tags.posterior = ann_.posterior.data()[row];
    tags.frag_class = frag_class_label(ann_.frag_class.data()[row]);
    tags.n_candidates = ann_.n_candidates.data()[row];
    tags.locus = ann_.locus_id.data()[row];
    const auto in = [](int32_t i, const std::vector<std::string>& names) {
        return i >= 0 && i < static_cast<int32_t>(names.size());
    };
    if (in(tags.transcript_index, t_ids_)) tags.transcript = t_ids_[tags.transcript_index].c_str();
    if (in(tags.gene_index, g_ids_)) tags.gene = g_ids_[tags.gene_index].c_str();
    if (in(tags.gene_index, g_names_)) tags.gene_name = g_names_[tags.gene_index].c_str();
    return tags;
}

/// Stamp the record at ``index`` (the fragment's tags, then the hit's ZH and ZS).
void AnnotationPass::stamp_record(size_t index, const FragmentTags& tags, int32_t primary, const char* splice_label) {
    bam1_t* r = eligible_[index];
    clear_annotation(r);
    set_tag_str(r, "ZT", tags.transcript);
    set_tag_str(r, "ZG", tags.gene);
    set_tag_str(r, "ZR", tags.gene_name);
    set_tag_int(r, "ZI", tags.transcript_index);
    set_tag_int(r, "ZJ", tags.gene_index);
    set_tag_int(r, "ZF", tags.flags);
    set_tag_float(r, "ZW", tags.posterior);
    set_tag_str(r, "ZC", tags.frag_class);
    set_tag_int(r, "ZH", primary);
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
                                    const std::vector<std::string>& g_names, bool parallel_compression) const {
    AnnotationPass pass(bam_path, output_path, annotations, t_ids, g_ids, g_names, *resolver_, policy_,
                        sj_tag_mode_, skip_duplicates_, include_multimap_, parallel_compression);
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
