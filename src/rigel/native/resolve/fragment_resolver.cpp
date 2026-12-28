// fragment_resolver.cpp — FragmentResolver's index, its pair rule, its resolution and its gap-hypothesis enumeration.
#include "resolve/fragment_resolver.h"

#include <algorithm>
#include <cstdlib>
#include <limits>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>

#include "constants.h"
#include "path_length.h"
#include "resolve/sorted_sets.h"

namespace rigel {

// ================================================================
// The index
// ================================================================

void FragmentResolver::set_ref_names(const std::vector<std::string>& ref_names) {
    ref_to_id_.clear();
    id_to_ref_.clear();
    ref_to_id_.reserve(ref_names.size());
    id_to_ref_.reserve(ref_names.size());
    for (const auto& name : ref_names)
        if (ref_to_id_.emplace(name, static_cast<int32_t>(id_to_ref_.size())).second) id_to_ref_.push_back(name);
}

int32_t FragmentResolver::installed_ref_id(const std::string& ref, const char* builder) const {
    const auto it = ref_to_id_.find(ref);
    if (it == ref_to_id_.end())
        throw std::invalid_argument(std::string(builder) + ": reference '" + ref +
                                    "' is not one set_ref_names installed");
    return it->second;
}

namespace {

void validate_csr(const char* builder, size_t n_rows, IndexColumn<int32_t> offsets, size_t data_size) {
    if (offsets.size() != n_rows + 1)
        throw std::invalid_argument(std::string(builder) + ": offsets length (" + std::to_string(offsets.size()) +
                                    ") must be n + 1 (" + std::to_string(n_rows + 1) + ")");
    if (offsets[0] != 0)
        throw std::invalid_argument(std::string(builder) + ": offsets must start at 0, got " +
                                    std::to_string(offsets[0]));
    for (size_t i = 0; i < n_rows; ++i) {
        if (offsets[i + 1] < offsets[i])
            throw std::invalid_argument(std::string(builder) + ": offsets are not non-decreasing at index " +
                                        std::to_string(i));
    }
    if (static_cast<size_t>(offsets.back()) > data_size)
        throw std::invalid_argument(std::string(builder) + ": final offset (" + std::to_string(offsets.back()) +
                                    ") exceeds data length (" + std::to_string(data_size) + ")");
}

}  // namespace

void FragmentResolver::build_overlap_index(const std::vector<std::string>& refs, IndexColumn<int32_t> starts,
                                           IndexColumn<int32_t> ends, IndexColumn<int32_t> iv_types,
                                           IndexColumn<int32_t> tset_data,
                                           IndexColumn<int32_t> tset_offsets) {
    const size_t n = refs.size();
    if (starts.size() != n || ends.size() != n || iv_types.size() != n)
        throw std::invalid_argument("build_overlap_index: refs, starts, ends and iv_types must have equal length");
    if (n > static_cast<size_t>(std::numeric_limits<int32_t>::max()))
        throw std::invalid_argument("build_overlap_index: too many intervals");
    validate_csr("build_overlap_index", n, tset_offsets, tset_data.size());
    for (size_t i = 0; i < n; ++i) {
        installed_ref_id(refs[i], "build_overlap_index");
        if (starts[i] < 0)
            throw std::invalid_argument("build_overlap_index: negative interval start at index " + std::to_string(i));
        if (starts[i] > ends[i])
            throw std::invalid_argument("build_overlap_index: interval start exceeds end at index " +
                                        std::to_string(i));
    }
    for (int32_t t : tset_data) {
        if (t < 0)
            throw std::invalid_argument("build_overlap_index: negative transcript index " + std::to_string(t));
        if (metadata_set_ && t >= n_transcripts_)
            throw std::invalid_argument("build_overlap_index: transcript index " + std::to_string(t) +
                                        " >= n_transcripts (" + std::to_string(n_transcripts_) + ")");
    }

    std::vector<int8_t> new_iv_type(n);
    for (size_t i = 0; i < n; ++i) new_iv_type[i] = static_cast<int8_t>(iv_types[i]);
    std::vector<int32_t> new_t_set_data = tset_data.copy();
    std::vector<int32_t> new_t_set_offsets = tset_offsets.copy();

    std::unique_ptr<cgranges_t, decltype(&cr_destroy)> new_cr(cr_init(), &cr_destroy);
    if (!new_cr) throw std::bad_alloc();
    for (size_t i = 0; i < n; ++i)
        cr_add(new_cr.get(), refs[i].c_str(), starts[i], ends[i], static_cast<int32_t>(i));
    cr_index(new_cr.get());

    if (cr_) cr_destroy(cr_);
    cr_ = new_cr.release();
    iv_type_.swap(new_iv_type);
    t_set_data_.swap(new_t_set_data);
    t_set_offsets_.swap(new_t_set_offsets);
}

void FragmentResolver::build_sj_map(const std::vector<std::string>& refs, IndexColumn<int32_t> starts,
                                    IndexColumn<int32_t> ends, IndexColumn<int32_t> strands,
                                    IndexColumn<int32_t> tset_data, IndexColumn<int32_t> tset_offsets,
                                    IndexColumn<int32_t> microhomology_left,
                                    IndexColumn<int32_t> microhomology_right,
                                    IndexColumn<uint32_t> agreement_left,
                                    IndexColumn<uint32_t> agreement_right) {
    const size_t n = refs.size();
    if (starts.size() != n || ends.size() != n || strands.size() != n || microhomology_left.size() != n ||
        microhomology_right.size() != n || agreement_left.size() != n || agreement_right.size() != n)
        throw std::invalid_argument(
            "build_sj_map: refs, starts, ends, strands and both microhomologies and agreements must have equal "
            "length");
    validate_csr("build_sj_map", n, tset_offsets, tset_data.size());
    std::vector<int32_t> ref_ids(n);
    for (size_t i = 0; i < n; ++i) {
        ref_ids[i] = installed_ref_id(refs[i], "build_sj_map");
        if (starts[i] < 0)
            throw std::invalid_argument("build_sj_map: negative junction start at index " + std::to_string(i));
        if (starts[i] > ends[i])
            throw std::invalid_argument("build_sj_map: junction start exceeds end at index " + std::to_string(i));
        if (microhomology_left[i] < 0 || microhomology_right[i] < 0)
            throw std::invalid_argument("build_sj_map: negative microhomology at index " + std::to_string(i));
    }
    for (int32_t t : tset_data) {
        if (t < 0) throw std::invalid_argument("build_sj_map: negative transcript index " + std::to_string(t));
        if (metadata_set_ && t >= n_transcripts_)
            throw std::invalid_argument("build_sj_map: transcript index " + std::to_string(t) +
                                        " >= n_transcripts (" + std::to_string(n_transcripts_) + ")");
    }

    std::unordered_map<SJKey, SJEntry, SJKeyHash> new_sj_map;
    new_sj_map.reserve(n);
    std::vector<int32_t> new_sj_map_data = tset_data.copy();
    for (size_t i = 0; i < n; ++i) {
        const SJKey key{ref_ids[i], starts[i], ends[i], strands[i]};
        new_sj_map[key] = {tset_offsets[i],
                           tset_offsets[i + 1] - tset_offsets[i],
                           microhomology_left[i],
                           microhomology_right[i],
                           agreement_left[i],
                           agreement_right[i]};
    }
    sj_map_.swap(new_sj_map);
    sj_map_data_.swap(new_sj_map_data);
}

void FragmentResolver::build_exon_index(IndexColumn<int32_t> offsets, IndexColumn<int32_t> starts,
                                        IndexColumn<int32_t> ends) {
    if (starts.size() != ends.size())
        throw std::invalid_argument("build_exon_index: starts and ends must have equal length");
    if (offsets.empty()) {
        if (!starts.empty())
            throw std::invalid_argument("build_exon_index: offsets cannot be empty when exons are present");
        exon_offsets_.clear();
        exon_starts_.clear();
        exon_ends_.clear();
        return;
    }
    validate_csr("build_exon_index", offsets.size() - 1, offsets, starts.size());
    for (size_t i = 0; i < starts.size(); ++i) {
        if (starts[i] < 0)
            throw std::invalid_argument("build_exon_index: negative exon start at index " + std::to_string(i));
        if (starts[i] > ends[i])
            throw std::invalid_argument("build_exon_index: exon start exceeds end at index " + std::to_string(i));
    }
    std::vector<int32_t> new_offsets = offsets.copy();
    std::vector<int32_t> new_starts = starts.copy();
    std::vector<int32_t> new_ends = ends.copy();
    exon_offsets_.swap(new_offsets);
    exon_starts_.swap(new_starts);
    exon_ends_.swap(new_ends);
}

void FragmentResolver::set_metadata(int32_t n_transcripts) {
    if (n_transcripts < 0) {
        throw std::invalid_argument("set_metadata: n_transcripts must be non-negative, got " +
                                    std::to_string(n_transcripts));
    }
    for (int32_t t : t_set_data_) {
        if (t >= n_transcripts) {
            throw std::invalid_argument("set_metadata: n_transcripts (" + std::to_string(n_transcripts) +
                                        ") is smaller than overlap index transcript " + std::to_string(t));
        }
    }
    for (int32_t t : sj_map_data_) {
        if (t >= n_transcripts) {
            throw std::invalid_argument("set_metadata: n_transcripts (" + std::to_string(n_transcripts) +
                                        ") is smaller than sj_map transcript " + std::to_string(t));
        }
    }
    for (int32_t p : nascent_parent_) {
        if (p >= n_transcripts) {
            throw std::invalid_argument("set_metadata: n_transcripts (" + std::to_string(n_transcripts) +
                                        ") is smaller than nascent parent transcript " + std::to_string(p));
        }
    }
    n_transcripts_ = n_transcripts;
    metadata_set_ = true;
}

void FragmentResolver::set_nascent_parent_index(IndexColumn<int32_t> nascent_parent) {
    for (int32_t p : nascent_parent) {
        if (p < -1) {
            throw std::invalid_argument("set_nascent_parent_index: invalid parent index " + std::to_string(p));
        }
        if (metadata_set_ && p >= n_transcripts_) {
            throw std::invalid_argument("set_nascent_parent_index: parent index " + std::to_string(p) +
                                        " >= n_transcripts (" + std::to_string(n_transcripts_) + ")");
        }
    }
    nascent_parent_ = nascent_parent.copy();
}

int32_t FragmentResolver::ref_id(const char* name) const {
    const auto it = ref_to_id_.find(name);
    return it == ref_to_id_.end() ? -1 : it->second;
}

int32_t FragmentResolver::transcript_strand(int32_t t) const {
    return (t >= 0 && t < static_cast<int32_t>(t_strand_arr_.size())) ? t_strand_arr_[t] : STRAND_NONE;
}

// ================================================================
// A transcript's introns
// ================================================================

FragmentResolver::TranscriptIntrons FragmentResolver::introns_of(int32_t t) const {
    if (!in_exon_index(t)) return {nullptr, nullptr, 0, nullptr, nullptr};
    const int32_t begin = exon_offsets_[t];
    const int32_t n = exon_offsets_[t + 1] - begin - 1;
    if (n <= 0) return {nullptr, nullptr, 0, nullptr, nullptr};
    return {exon_ends_.data() + begin, exon_starts_.data() + begin + 1, n, exon_starts_.data() + begin,
            exon_ends_.data() + begin};
}

// A block entering the intron from exon 1 reads the intron's start (the right side) as the next exon's start, one
// entering from exon 2 its end (the left) as the previous exon's end; a block spanning the intron, or inside it,
// enters it from no exon of t. Entering, it reaches at most the intron's length in. A microhomology counts inside its
// intron only (a block reaching the far exon has read the whole intron); the run is the genome's own, as stored.
FragmentResolver::IntronEntry FragmentResolver::intron_entry(int32_t t, int32_t ref_id, const TranscriptIntrons& in,
                                                             int32_t i, int32_t bs, int32_t be) const {
    const int32_t s = in.starts[i], e = in.ends[i];
    const bool from_exon_1 = bs < s && be > s && be <= e;
    const bool from_exon_2 = bs >= s && bs < e && be > e;
    if (!from_exon_1 && !from_exon_2) return {};
    IntronEntry x;
    x.depth = from_exon_1 ? be - s : e - bs;
    x.across = from_exon_1 ? in.exon_after(i) : in.exon_before(i);
    if (const SJEntry* j = junction(ref_id, s, e, transcript_strand(t))) {
        x.run = from_exon_1 ? j->run_right : j->run_left;
        x.microhomology = std::min(x.run, std::max(0, e - s - 1));
        x.agreement = from_exon_1 ? j->agreement_right : j->agreement_left;
    }
    return x;
}

// The agreement's bits are the genome's own comparisons and its first ones are the run, so within it no bit is clear;
// a base past both is counted as not shared. Only the exonic bases are compared: past the exon across, the
// transcript's next base lies beyond another splice, or nowhere.
int32_t FragmentResolver::IntronEntry::mismatches() const {
    constexpr int32_t held = std::numeric_limits<uint32_t>::digits;
    const int32_t n = exonic();
    int32_t wrong = 0;
    for (int32_t i = 0; i < std::min(n, held); ++i) wrong += !((agreement >> i) & 1u);
    return wrong + std::max(0, n - std::max(held, run));
}

// The candidate set needs this test because `merge_sets` falls back to a union, which can hold a contradicted
// transcript; the pair rule and the gap enumeration use it too. Abutting is fine (an intron may start where
// a block ends), and K is the slack the gap match uses: an aligner routinely runs a read a base or two past a splice
// site. Past K, bases within the junction's microhomology are the exon's own.
bool FragmentResolver::transcript_contradicts_blocks(int32_t t, int32_t ref_id,
                                                     const std::vector<std::pair<int32_t, int32_t>>& blocks,
                                                     int32_t K, bool microhomology) const {
    const TranscriptIntrons in = introns_of(t);
    for (const auto& [start, end] : blocks) {
        // The first intron that could end inside this block, then on while one still starts before its end.
        int32_t i = static_cast<int32_t>(std::upper_bound(in.ends, in.ends + in.n, start) - in.ends);
        for (; i < in.n && in.starts[i] < end; ++i)
            if (std::min(in.ends[i], end) - std::max(in.starts[i], start) > K &&
                (!microhomology || !intron_entry(t, ref_id, in, i, start, end).within_microhomology()))
                return true;
    }
    return false;
}

// A mate gap can span two annotated introns, and two transcripts differing only in the second must stay apart, so
// every intron in the gap is kept, in order. The block before the gap may run into an intron's start, and the block
// after it start before its end, by K bases; or, when that block reaches from the exon, by the microhomology on that
// side, as far as the exon across reaches (past it the transcript's molecule would have ended or spliced again). A
// block inside the intron borrows none.
void FragmentResolver::collect_transcript_introns_in_gap(int32_t t, const GapBlock& gap,
                                                         const std::vector<std::pair<int32_t, int32_t>>& blocks,
                                                         int32_t K, int32_t strand, std::vector<IntronBlock>& out,
                                                         bool microhomology) const {
    const TranscriptIntrons in = introns_of(t);
    if (in.n == 0 || gap.end <= gap.start) return;
    const auto microhomology_of = [&](int32_t i) {
        if (!microhomology) return std::pair<int32_t, int32_t>{0, 0};
        const auto [left, right] =
            this->microhomology(gap.ref_id, in.starts[i], in.ends[i], transcript_strand(t));
        return std::pair<int32_t, int32_t>{std::min(left, in.exon_before(i)), std::min(right, in.exon_after(i))};
    };
    const auto from_exon_1 = [&](int32_t s) {  // a block ending at the gap that starts before the intron
        for (const auto& [bs, be] : blocks)
            if (be == gap.start && bs < s) return true;
        return false;
    };
    const auto into_exon_2 = [&](int32_t e) {  // a block starting at the gap that ends past the intron
        for (const auto& [bs, be] : blocks)
            if (bs == gap.end && be > e) return true;
        return false;
    };
    int32_t i = static_cast<int32_t>(std::upper_bound(in.ends, in.ends + in.n, gap.start) - in.ends);
    for (; i < in.n; ++i) {
        if (in.starts[i] >= gap.end) break;  // no overlap with the gap
        const int64_t before = static_cast<int64_t>(gap.start) - in.starts[i];
        const int64_t after = static_cast<int64_t>(in.ends[i]) - gap.end;
        // protrudes past the slack, as every later one
        if (after > K && (after > microhomology_of(i).first || !into_exon_2(in.ends[i]))) break;
        if (before > K && (before > microhomology_of(i).second || !from_exon_1(in.starts[i]))) continue;
        if (in.ends[i] > in.starts[i]) out.push_back({gap.ref_id, in.starts[i], in.ends[i], strand});
    }
}

// Overlap, not containment: a mate that runs past an annotated end still overlaps, and the EM prices its extra bases as
// overhang.
bool FragmentResolver::overlaps_both(int32_t t, int32_t f_lo, int32_t f_hi, int32_t r_lo, int32_t r_hi) const {
    if (!in_exon_index(t)) return false;
    const int32_t first = exon_offsets_[t], last = exon_offsets_[t + 1] - 1;
    if (last < first) return false;
    const int32_t t_lo = exon_starts_[first], t_hi = exon_ends_[last];
    return t_lo < f_hi && t_hi > f_lo && t_lo < r_hi && t_hi > r_lo;
}

void FragmentResolver::retain_overlapping_both(std::vector<int32_t>& ts, int32_t f_lo, int32_t f_hi, int32_t r_lo,
                                               int32_t r_hi) const {
    ts.erase(std::remove_if(ts.begin(), ts.end(),
                            [&](int32_t t) { return !overlaps_both(t, f_lo, f_hi, r_lo, r_hi); }),
             ts.end());
}

// The synthetic nascent spans are not in the overlap index, and have no introns to offer.
void FragmentResolver::transcripts_overlapping(int32_t ref_id, int32_t start, int32_t end, ResolverScratch& scratch,
                                               std::vector<int32_t>& out) const {
    out.clear();
    if (!cr_ || ref_id < 0 || ref_id >= static_cast<int32_t>(id_to_ref_.size())) return;
    const int64_t n = cr_overlap(cr_, id_to_ref_[ref_id].c_str(), start, end, &scratch.buf.ptr, &scratch.buf.cap);
    for (int64_t k = 0; k < n; ++k) {
        const int32_t label = cr_label(cr_, scratch.buf.ptr[k]);
        if (iv_type_[label] != ITYPE_TRANSCRIPT) continue;
        for (int32_t i = t_set_offsets_[label]; i < t_set_offsets_[label + 1]; ++i) out.push_back(t_set_data_[i]);
    }
    sort_unique(out);
}

int32_t FragmentResolver::max_overlapping_transcript_end(int32_t ref_id, int32_t start, int32_t end,
                                                         ResolverScratch& scratch) const {
    if (!cr_) return std::numeric_limits<int32_t>::max();
    int32_t max_end = std::numeric_limits<int32_t>::min();
    if (ref_id < 0 || ref_id >= static_cast<int32_t>(id_to_ref_.size())) return max_end;
    const int64_t n = cr_overlap(cr_, id_to_ref_[ref_id].c_str(), start, end, &scratch.buf.ptr, &scratch.buf.cap);
    for (int64_t k = 0; k < n; ++k) {
        const int32_t label = cr_label(cr_, scratch.buf.ptr[k]);
        if (iv_type_[label] != ITYPE_TRANSCRIPT) continue;
        for (int32_t i = t_set_offsets_[label]; i < t_set_offsets_[label + 1]; ++i) {
            const int32_t t = t_set_data_[i];
            if (!in_exon_index(t)) continue;
            const int32_t last = exon_offsets_[t + 1] - 1;
            if (last >= exon_offsets_[t]) max_end = std::max(max_end, exon_ends_[last]);
        }
    }
    return max_end;
}

// ================================================================
// The annotated junctions
// ================================================================

const FragmentResolver::SJEntry* FragmentResolver::sj_entry(int32_t ref_id, int32_t start, int32_t end,
                                                            int32_t strand) const {
    const auto it = sj_map_.find(SJKey{ref_id, start, end, strand});
    return it == sj_map_.end() ? nullptr : &it->second;
}

void FragmentResolver::sj_lookup_into(int32_t ref_id, int32_t start, int32_t end, int32_t strand,
                                      std::vector<int32_t>& out) const {
    out.clear();
    const auto append = [&](const SJEntry* x) {
        if (x) out.insert(out.end(), sj_map_data_.begin() + x->offset, sj_map_data_.begin() + x->offset + x->count);
    };
    if (const SJEntry* x = sj_entry(ref_id, start, end, strand)) {
        append(x);
    } else if (strand != STRAND_POS && strand != STRAND_NEG) {
        // No definite strand: the junction on either strand
        append(sj_entry(ref_id, start, end, STRAND_POS));
        append(sj_entry(ref_id, start, end, STRAND_NEG));
    }
    sort_unique(out);
}

const FragmentResolver::SJEntry* FragmentResolver::junction(int32_t ref_id, int32_t start, int32_t end,
                                                            int32_t strand) const {
    const SJEntry* x = sj_entry(ref_id, start, end, strand);
    if (!x && strand != STRAND_POS && strand != STRAND_NEG) {
        x = sj_entry(ref_id, start, end, STRAND_POS);
        if (!x) x = sj_entry(ref_id, start, end, STRAND_NEG);
    }
    return x;
}

// A microhomology counts inside its intron only: a block reaching the far exon has read the whole intron.
std::pair<int32_t, int32_t> FragmentResolver::microhomology(int32_t ref_id, int32_t start, int32_t end,
                                                            int32_t strand) const {
    const SJEntry* x = junction(ref_id, start, end, strand);
    if (!x) return {0, 0};
    const int32_t inside = std::max(0, end - start - 1);
    return {std::min(x->run_left, inside), std::min(x->run_right, inside)};
}

/// The transcripts that hold every junction in ``junctions`` (a hit's, sorted and unique, at least one), each matched
/// as `sj_lookup_into` matches it, into ``holders``: `HIT_USABLE` when there are any. Otherwise the reason there are
/// none, the first that applies: `HIT_CONTRADICTORY` when no one molecule can carry the junctions as observed (two
/// overlap without being equal, or their motifs name both strands), `HIT_NOVEL_JUNCTION` when one is held by no
/// transcript, and `HIT_UNSUPPORTED` when each is held by some transcript and none holds them all.
int32_t FragmentResolver::junction_holders(const std::vector<IntronBlock>& junctions, ResolverScratch& scratch,
                                           std::vector<int32_t>& holders) const {
    holders.clear();
    int32_t motifs = STRAND_NONE;
    for (size_t j = 0; j < junctions.size(); ++j) {
        const IntronBlock& x = junctions[j];
        motifs |= x.strand;
        if (j == 0) continue;
        // Sorted, so two that overlap unequal leave such a pair adjacent.
        const IntronBlock& w = junctions[j - 1];
        if (x.ref_id == w.ref_id && x.start < w.end && (x.start != w.start || x.end != w.end))
            return HIT_CONTRADICTORY;
    }
    if (motifs == STRAND_AMBIGUOUS) return HIT_CONTRADICTORY;
    for (size_t j = 0; j < junctions.size(); ++j) {
        const IntronBlock& x = junctions[j];
        sj_lookup_into(x.ref_id, x.start, x.end, x.strand, scratch.pair_tmp);
        if (scratch.pair_tmp.empty()) {
            holders.clear();
            return HIT_NOVEL_JUNCTION;
        }
        if (j == 0) {
            holders.swap(scratch.pair_tmp);
        } else {
            holders.erase(std::set_intersection(holders.begin(), holders.end(), scratch.pair_tmp.begin(),
                                                scratch.pair_tmp.end(), holders.begin()),
                          holders.end());
        }
    }
    return holders.empty() ? HIT_UNSUPPORTED : HIT_USABLE;
}

int32_t FragmentResolver::pair_holders(const std::vector<IntronBlock>& junctions, int32_t f_lo, int32_t f_hi,
                                       int32_t r_lo, int32_t r_hi, ResolverScratch& scratch,
                                       std::vector<int32_t>& holders) const {
    const int32_t why = junction_holders(junctions, scratch, holders);
    if (why != HIT_USABLE) return why;
    retain_overlapping_both(holders, f_lo, f_hi, r_lo, r_hi);
    return holders.empty() ? HIT_UNSUPPORTED : HIT_USABLE;
}

// ================================================================
// The pair rule
// ================================================================

namespace {

/// The length of [lo, hi) less the union of the ``skips`` inside it.
int64_t length_less_skips(int64_t lo, int64_t hi, const std::vector<std::pair<int32_t, int32_t>>& skips) {
    int64_t removed = 0;
    int64_t run_s = 0, run_e = 0;
    bool open = false;
    for (const auto& [raw_s, raw_e] : skips) {
        const int64_t s = std::max<int64_t>(raw_s, lo);
        const int64_t e = std::min<int64_t>(raw_e, hi);
        if (e <= s) continue;
        if (open && s <= run_e) {
            run_e = std::max(run_e, e);
        } else {
            if (open) removed += run_e - run_s;
            run_s = s;
            run_e = e;
            open = true;
        }
    }
    if (open) removed += run_e - run_s;
    return hi - lo - removed;
}

/// The stretches of [lo, hi) on ``ref_id`` that no interval of ``covered`` (sorted) covers.
void uncovered_stretches(int32_t ref_id, int64_t lo, int64_t hi,
                         const std::vector<std::pair<int32_t, int32_t>>& covered, std::vector<GapBlock>& out) {
    out.clear();
    constexpr int64_t kMinCoord = std::numeric_limits<int32_t>::min();
    constexpr int64_t kMaxCoord = std::numeric_limits<int32_t>::max();
    const int64_t clamped_lo = std::clamp(lo, kMinCoord, kMaxCoord);
    const int64_t clamped_hi = std::clamp(hi, kMinCoord, kMaxCoord);
    int64_t cur = clamped_lo;
    for (const auto& [s, e] : covered) {
        if (cur >= clamped_hi) break;
        if (s > cur) {
            out.push_back({ref_id, static_cast<int32_t>(cur), static_cast<int32_t>(std::min<int64_t>(s, clamped_hi))});
        }
        cur = std::max<int64_t>(cur, e);
    }
    if (cur < clamped_hi) out.push_back({ref_id, static_cast<int32_t>(cur), static_cast<int32_t>(clamped_hi)});
}

/// The length of [lo, hi) less the union of ``skips`` and ``cut`` clipped to [lo, hi), matching `path_length`.
int64_t length_less_introns(int64_t lo, int64_t hi, const std::vector<std::pair<int32_t, int32_t>>& skips,
                            const std::vector<IntronBlock>& cut,
                            std::vector<std::pair<int64_t, int64_t>>& intervals) {
    intervals.clear();
    intervals.reserve(skips.size() + cut.size());
    for (const auto& [s, e] : skips) intervals.emplace_back(s, e);
    for (const auto& x : cut) intervals.emplace_back(x.start, x.end);
    std::sort(intervals.begin(), intervals.end());
    int64_t removed = 0;
    int64_t run_s = 0, run_e = 0;
    bool open = false;
    for (const auto& [raw_s, raw_e] : intervals) {
        const int64_t s = std::max<int64_t>(raw_s, lo);
        const int64_t e = std::min<int64_t>(raw_e, hi);
        if (e <= s) continue;
        if (open && s <= run_e) {
            run_e = std::max(run_e, e);
        } else {
            if (open) removed += run_e - run_s;
            run_s = s;
            run_e = e;
            open = true;
        }
    }
    if (open) removed += run_e - run_s;
    return hi - lo - removed;
}

}  // namespace

MoleculeAsWritten molecule_as_written(int64_t a, int64_t f_end, int64_t r_start, int64_t b,
                                      const std::vector<std::pair<int32_t, int32_t>>& skips) {
    if (a >= b) return {};
    const int64_t lo = std::min(a, r_start);
    const int64_t hi = std::max(b, f_end);
    return {lo, hi, length_less_skips(lo, hi, skips)};
}

int32_t FragmentResolver::validate_pair(int32_t ref_id, const PairMate& f, const PairMate& r,
                                        const std::vector<IntronBlock>& junctions, ResolverScratch& scratch,
                                        const std::vector<IntronBlock>* without) const {
    const int32_t K = scratch.policy.intron_overhang_tolerance;
    const int64_t max_len = scratch.policy.max_fragment_length;
    const auto in_range = [max_len](int64_t length) { return length >= 1 && length <= max_len; };

    auto& skips = scratch.pair_skips;  // each mate's holes between consecutive blocks, the two merged
    skips.clear();
    for (const PairMate* m : {&f, &r})
        for (size_t i = 1; i < m->blocks->size(); ++i)
            skips.push_back({(*m->blocks)[i - 1].second, (*m->blocks)[i].first});
    std::sort(skips.begin(), skips.end());
    skips.erase(std::unique(skips.begin(), skips.end()), skips.end());
    const int64_t a = static_cast<int64_t>(f.blocks->front().first) - f.clip_lead;
    const int64_t b = static_cast<int64_t>(r.blocks->back().second) + r.clip_trail;
    const MoleculeAsWritten molecule =
        molecule_as_written(a, f.blocks->back().second, r.blocks->front().first, b, skips);
    if (molecule.length < 0) return HIT_OUTWARD;
    if (in_range(molecule.length)) return HIT_USABLE;
    const int64_t lo = molecule.lo, hi = molecule.hi;

    // The supporting transcripts: those over the forward mate that also overlap the reverse one, holding every observed
    // junction when there is one; with `without`, none that holds every one of those junctions, and then by K alone.
    auto& aside = scratch.pair_aside;
    aside.clear();
    if (without) junction_holders(*without, scratch, aside);
    const bool microhomology = without == nullptr;
    const int32_t f_lo = f.blocks->front().first, f_hi = f.blocks->back().second;
    const int32_t r_lo = r.blocks->front().first, r_hi = r.blocks->back().second;
    auto& cands = scratch.pair_candidates;
    if (junctions.empty()) {
        transcripts_overlapping(ref_id, f_lo, f_hi, scratch, cands);
        retain_overlapping_both(cands, f_lo, f_hi, r_lo, r_hi);
    } else if (pair_holders(junctions, f_lo, f_hi, r_lo, r_hi, scratch, cands) != HIT_USABLE) {
        return HIT_LENGTH;
    }

    auto& aligned = scratch.pair_aligned;  // both mates' aligned blocks
    aligned.assign(f.blocks->begin(), f.blocks->end());
    aligned.insert(aligned.end(), r.blocks->begin(), r.blocks->end());
    std::sort(aligned.begin(), aligned.end());
    auto& covered = scratch.pair_covered;  // aligned or skipped
    covered.assign(aligned.begin(), aligned.end());
    covered.insert(covered.end(), skips.begin(), skips.end());
    std::sort(covered.begin(), covered.end());
    auto& stretches = scratch.pair_stretches;  // what neither mate aligned or skipped
    uncovered_stretches(ref_id, lo, hi, covered, stretches);

    for (int32_t t : cands) {
        if (!in_exon_index(t) || transcript_contradicts_blocks(t, ref_id, aligned, K, microhomology)) continue;
        if (std::binary_search(aside.begin(), aside.end(), t)) continue;
        auto& cut = scratch.pair_cut;
        cut.clear();
        for (const GapBlock& g : stretches)
            collect_transcript_introns_in_gap(t, g, aligned, K, STRAND_NONE, cut, microhomology);
        if (in_range(length_less_introns(lo, hi, skips, cut, scratch.path_introns))) return HIT_USABLE;
    }
    return HIT_LENGTH;
}

// ================================================================
// Resolution
// ================================================================

void FragmentResolver::resolve(const std::vector<ExonBlock>& exons, const std::vector<IntronBlock>& introns,
                               ResolvedFragment& out, ResolverScratch& scratch) const {
    if (exons.empty()) throw std::invalid_argument("resolve: a fragment needs at least one aligned block");
    scratch.reset_per_fragment();
    // the molecule's extent, the mate gap included: where it starts, and the genome it spans
    const std::pair<int32_t, int32_t> extent = fragment_extent(exons);
    out.genomic_start = extent.first;
    out.genomic_footprint = extent.second - extent.first;

    query_blocks(exons, out, scratch);
    add_nascent_spans(exons, scratch);
    read_junctions(introns, out, scratch);
    choose_candidates(!introns.empty(), out, scratch);
    candidate_exon_bp(exons, out, scratch);
    out.ambig_strand = candidates_on_both_strands(out.t_inds) ? 1 : 0;

    // Every fragment, whatever its splice type: a spliced fragment can also carry an intron in its mate gap. This only
    // enumerates; whether the fragment deposits or waits for the second pass is decided where the outcome is reported.
    enumerate_gap_hypotheses(exons, extent, introns, out.splice_type == SPLICE_SPLICED_ANNOT, out, scratch);
    // SPLICE_SPLICED_IMPLICIT promotes unspliced fragments only. `splice_type` is the scanner's census of what it saw
    // and feeds scoring, the buffer, strand training and `rigel report`, so relabelling an observed SPLICED_ANNOT
    // fragment would move mass between reported categories. Deferral is a separate axis.
    if (out.splice_type == SPLICE_UNSPLICED && out.n_gap_hypotheses() > 1) out.splice_type = SPLICE_SPLICED_IMPLICIT;
}

/// Each block's exon-interval and transcript-interval transcripts, sorted and unique, and every transcript's aligned
/// bases on its exons; the fragment's aligned strand and length.
void FragmentResolver::query_blocks(const std::vector<ExonBlock>& exons, ResolvedFragment& out,
                                    ResolverScratch& scratch) const {
    scratch.exon_t_sets.resize(exons.size());
    scratch.transcript_t_sets.resize(exons.size());
    out.align_strand = STRAND_NONE;
    out.read_length = 0;
    for (size_t bi = 0; bi < exons.size(); bi++) {
        const ExonBlock& eb = exons[bi];
        out.align_strand |= eb.strand;
        out.read_length += eb.end - eb.start;
        if (!cr_ || eb.ref_id < 0 || eb.ref_id >= static_cast<int32_t>(id_to_ref_.size())) continue;

        auto& block_exon_t = scratch.exon_t_sets[bi];
        auto& block_transcript_t = scratch.transcript_t_sets[bi];
        const int64_t n = cr_overlap(cr_, id_to_ref_[eb.ref_id].c_str(), eb.start, eb.end, &scratch.buf.ptr,
                                     &scratch.buf.cap);
        for (int64_t k = 0; k < n; k++) {
            const int64_t idx = scratch.buf.ptr[k];
            const int32_t label = cr_label(cr_, idx);
            const int32_t* ts = t_set_data_.data() + t_set_offsets_[label];
            const int32_t* ts_end = t_set_data_.data() + t_set_offsets_[label + 1];
            if (iv_type_[label] == ITYPE_EXON) {
                const int32_t bp =
                    std::max(std::min(eb.end, cr_end(cr_, idx)) - std::max(eb.start, cr_start(cr_, idx)), 0);
                for (const int32_t* t = ts; t < ts_end; ++t) {
                    block_exon_t.push_back(*t);
                    if (bp > 0) scratch.add_exon_bp(*t, bp);
                }
            } else if (iv_type_[label] == ITYPE_TRANSCRIPT) {
                block_transcript_t.insert(block_transcript_t.end(), ts, ts_end);
            }
        }
        sort_unique(block_exon_t);
        sort_unique(block_transcript_t);
    }
}

/// The synthetic nascent spans of every annotated transcript the blocks overlap: each span the fragment has bases in
/// joins every block's exon set (so the merge's intersection surfaces it across blocks), with those bases as exonic.
void FragmentResolver::add_nascent_spans(const std::vector<ExonBlock>& exons, ResolverScratch& scratch) const {
    if (nascent_parent_.empty()) return;
    const auto add_parent = [&](int32_t t) {
        if (t < 0 || t >= static_cast<int32_t>(nascent_parent_.size())) return;
        if (nascent_parent_[t] >= 0) scratch.nascent_t.push_back(nascent_parent_[t]);
    };
    for (const auto& s : scratch.exon_t_sets)
        for (int32_t t : s) add_parent(t);
    for (const auto& s : scratch.transcript_t_sets)
        for (int32_t t : s) add_parent(t);
    sort_unique(scratch.nascent_t);

    for (int32_t span : scratch.nascent_t) {
        if (!in_exon_index(span)) continue;
        const int32_t first = exon_offsets_[span];
        if (first >= exon_offsets_[span + 1]) continue;
        // A synthetic span has one exon by construction.
        const int32_t ns = exon_starts_[first];
        const int32_t ne = exon_ends_[first];
        int32_t bp = 0;
        for (const auto& eb : exons) {
            const int32_t lo = std::max(eb.start, ns), hi = std::min(eb.end, ne);
            if (hi > lo) bp += hi - lo;
        }
        if (bp <= 0) continue;
        scratch.add_exon_bp(span, bp);
        for (auto& block_set : scratch.exon_t_sets) {
            const auto it = std::lower_bound(block_set.begin(), block_set.end(), span);
            if (it == block_set.end() || *it != span) block_set.insert(it, span);
        }
    }
}

/// The observed junctions' holders, the fragment's motif strand and its strand-table key. The scan's hit verdict
/// guarantees one annotated transcript holds every junction, so a spliced fragment without holders is a broken
/// precondition, refused.
void FragmentResolver::read_junctions(const std::vector<IntronBlock>& introns, ResolvedFragment& out,
                                      ResolverScratch& scratch) const {
    scratch.sj_holders.clear();
    out.sj_strand = STRAND_NONE;
    out.sj_key_ref = out.sj_key_start = out.sj_key_end = -1;
    if (introns.empty()) return;
    if (junction_holders(introns, scratch, scratch.sj_holders) != HIT_USABLE)
        throw std::invalid_argument(
            "resolve: a spliced fragment needs one annotated transcript holding every junction it observes (the "
            "scan's hit verdict withholds any other)");
    for (const auto& x : introns) out.sj_strand |= x.strand;
    if (out.sj_strand == STRAND_NONE && scratch.policy.infer_junction_strand) {
        // Use all transcripts holding the entire observed path, before candidate filtering. A first hit
        // alone can be misleading when both strands share a splice site. Never use the read's alignment
        // orientation to predict the strand we compare it against when estimating the protocol.
        const auto& holders = scratch.sj_holders;
        const int32_t strand = transcript_strand(holders.front());
        if ((strand == STRAND_POS || strand == STRAND_NEG) &&
            std::all_of(holders.begin() + 1, holders.end(), [&](int32_t t) { return transcript_strand(t) == strand; }))
            out.sj_strand = strand;
    }
    const IntronBlock& first = out.sj_strand == STRAND_NEG ? introns.back() : introns.front();
    out.sj_key_ref = first.ref_id;
    out.sj_key_start = first.start;
    out.sj_key_end = first.end;
}

/// The candidates and the splice type. A spliced fragment's candidates are the junctions' holders its blocks overlap,
/// or the holders themselves; an unspliced one's the merged exon sets united with the merged transcript sets. With no
/// overlap at all the fragment is intergenic: no candidate, and it still flows through the buffer, so calibration can
/// count it.
void FragmentResolver::choose_candidates(bool spliced, ResolvedFragment& out, ResolverScratch& scratch) const {
    if (spliced) {
        const std::vector<int32_t> by_blocks = merge_sets(scratch.exon_t_sets);
        std::vector<int32_t> isect =
            by_blocks.empty() ? std::vector<int32_t>{} : sorted_intersection(by_blocks, scratch.sj_holders);
        out.t_inds = isect.empty() ? scratch.sj_holders : std::move(isect);
        out.splice_type = SPLICE_SPLICED_ANNOT;
    } else {
        out.t_inds = sorted_union(merge_sets(scratch.exon_t_sets), merge_sets(scratch.transcript_t_sets));
        out.splice_type = SPLICE_UNSPLICED;
    }
}

/// Each candidate's aligned bases on its exons: its tally when a block overlaps it, with the bases any block enters its
/// introns with from its exons (`intron_entry`), which are its exons' across, as far as each reaches; the whole read
/// when it overlaps nothing the blocks did; and 0 when the blocks overlap nothing at all. Beside it, its junction
/// mismatches: the entered exonic bases the exon across does not share.
void FragmentResolver::candidate_exon_bp(const std::vector<ExonBlock>& exons, ResolvedFragment& out,
                                         ResolverScratch& scratch) const {
    auto& all_overlap_t = scratch.all_overlap_t;
    for (const auto& s : scratch.exon_t_sets) all_overlap_t.insert(all_overlap_t.end(), s.begin(), s.end());
    for (const auto& s : scratch.transcript_t_sets) all_overlap_t.insert(all_overlap_t.end(), s.begin(), s.end());
    sort_unique(all_overlap_t);

    // (exonic bases entered, mismatches among them) over every block and every intron of t it enters
    const auto entered = [&](int32_t t) {
        const TranscriptIntrons in = introns_of(t);
        std::pair<int32_t, int32_t> sum{0, 0};
        for (const ExonBlock& b : exons) {
            int32_t i = static_cast<int32_t>(std::upper_bound(in.ends, in.ends + in.n, b.start) - in.ends);
            for (; i < in.n && in.starts[i] < b.end; ++i) {
                const IntronEntry x = intron_entry(t, b.ref_id, in, i, b.start, b.end);
                sum.first += x.exonic();
                sum.second += x.mismatches();
            }
        }
        return sum;
    };
    const bool any_overlap = !all_overlap_t.empty() && out.read_length > 0;
    out.exon_bp.clear();
    out.junction_mismatches.clear();
    out.exon_bp.reserve(out.t_inds.size());
    out.junction_mismatches.reserve(out.t_inds.size());
    for (int32_t t : out.t_inds) {
        int32_t bp = 0, mismatches = 0;
        if (!any_overlap) {
            bp = 0;
        } else if (std::binary_search(all_overlap_t.begin(), all_overlap_t.end(), t)) {
            bp = scratch.exon_bp_of(t);
            if (bp < out.read_length) {  // a base off t's exons, which may be one it enters an intron with
                const auto [bases, wrong] = entered(t);
                bp += bases;
                mismatches = wrong;
            }
        } else {
            bp = out.read_length;
        }
        out.exon_bp.push_back(bp);
        out.junction_mismatches.push_back(mismatches);
    }
}

bool FragmentResolver::candidates_on_both_strands(const std::vector<int32_t>& candidates) const {
    bool seen = false;
    int32_t first = 0;
    for (int32_t t : candidates) {
        if (t < 0 || t >= static_cast<int32_t>(t_strand_arr_.size())) continue;
        if (!seen) {
            first = t_strand_arr_[t];
            seen = true;
        } else if (t_strand_arr_[t] != first) {
            return true;
        }
    }
    return false;
}

// ================================================================
// The gap hypotheses
// ================================================================

namespace {

/// Record ``path`` as a hypothesis, or fold its strand into the identical one already there.
void add_hypothesis(ResolvedFragment& out, const std::vector<IntronBlock>& path, int32_t strand) {
    for (int32_t h = 0; h < out.n_gap_hypotheses(); ++h) {
        const int32_t lo = out.gap_intron_offsets[h], hi = out.gap_intron_offsets[h + 1];
        if (hi - lo != static_cast<int32_t>(path.size())) continue;
        bool same = true;
        for (int32_t i = 0; i < hi - lo && same; ++i)
            same = out.gap_introns[lo + i].start == path[i].start && out.gap_introns[lo + i].end == path[i].end;
        if (!same) continue;
        // One path, but its supporters may disagree about the strand. The hypothesis carries one `sj_strand`, and
        // keeping the first supporter's would depend on GTF order, so disagreement makes it STRAND_AMBIGUOUS
        // (contradictory evidence, as for the fragment-level `sj_strand`), which `deposit` does not credit; once
        // ambiguous it stays so. A junction annotated on both strands is biologically impossible and the index warns
        // about it.
        if (out.gap_sj_strand[h] != strand) out.gap_sj_strand[h] = STRAND_AMBIGUOUS;
        return;
    }
    out.gap_introns.insert(out.gap_introns.end(), path.begin(), path.end());
    out.gap_intron_offsets.push_back(static_cast<int32_t>(out.gap_introns.size()));
    out.gap_sj_strand.push_back(strand);
}

/// The empty path: cut nothing. Idempotent, because two routes can both call for it.
void emit_unspliced_hypothesis(ResolvedFragment& out) {
    for (int32_t h = 0; h < out.n_gap_hypotheses(); ++h)
        if (out.gap_intron_offsets[h] == out.gap_intron_offsets[h + 1]) return;
    out.gap_intron_offsets.push_back(static_cast<int32_t>(out.gap_introns.size()));
    out.gap_sj_strand.push_back(STRAND_NONE);
}

}  // namespace

/// The holes between consecutive blocks on one reference, less every one an observed junction explains exactly. The
/// walk also yields each observed CIGAR-N intron (`50M200N50M` is two blocks), and searching it again would let a nearby
/// intron within ±K match it and shorten L. Those holes are dropped by exact (start, end) equality, never by
/// overlap, which would also drop a genuine gap intron abutting an observed one.
void FragmentResolver::unsequenced_gaps(const std::vector<ExonBlock>& exons,
                                        const std::vector<IntronBlock>& observed_introns,
                                        ResolverScratch& scratch) const {
    auto& gaps = scratch.implicit_gaps;
    gaps.clear();
    if (exons.size() < 2 || exon_offsets_.empty()) return;
    const std::vector<ExonBlock>* ordered = &exons;
    if (!std::is_sorted(exons.begin(), exons.end(), exon_block_less)) {
        scratch.implicit_blocks.assign(exons.begin(), exons.end());
        std::sort(scratch.implicit_blocks.begin(), scratch.implicit_blocks.end(), exon_block_less);
        ordered = &scratch.implicit_blocks;
    }
    int32_t cur_ref = (*ordered)[0].ref_id;
    int32_t cur_end = (*ordered)[0].end;
    for (size_t k = 1; k < ordered->size(); ++k) {
        const ExonBlock& block = (*ordered)[k];
        if (block.ref_id != cur_ref) {
            cur_ref = block.ref_id;
            cur_end = block.end;
        } else if (block.start > cur_end) {
            gaps.push_back({cur_ref, cur_end, block.start});
            cur_end = block.end;
        } else {
            cur_end = std::max(cur_end, block.end);
        }
    }
    const auto observed = [&observed_introns](const GapBlock& gap) {
        for (const auto& x : observed_introns)
            if (x.ref_id == gap.ref_id && x.start == gap.start && x.end == gap.end) return true;
        return false;
    };
    gaps.erase(std::remove_if(gaps.begin(), gaps.end(), observed), gaps.end());
}

/// Every explanation of this fragment's unsequenced gaps, identical paths grouped into one hypothesis; the accumulator
/// arbitrates between them, this only enumerates. A hypothesis is a path through the annotation: a gap may hold several
/// introns and whole exons no read touched. Each compatible candidate implies one path, its own introns inside the
/// gaps, and paths are compared whole across every gap, so no hypothesis mixes one transcript's intron in one gap with
/// another's in the next.
///
/// Each candidate's length comes from the same path: ``out.frag_lengths[i]`` is `path_length` of the fragment's extent
/// less the observed junctions and candidate i's gap introns (-1 when the path has no base), the length the
/// accumulator deposits. A candidate the reads contradict (`transcript_contradicts_blocks`) joins no hypothesis but
/// keeps a length: its molecule with the covered intron retained, which the EM scores beside the covered bases' price
/// (their junction mismatches where a block runs into the intron from an exon, else their overhang). Gap introns are
/// cut by the slack K, or by a microhomology from the exon, so a block run deeper into an intron than both leaves the
/// intron in this length even where its bases are priced as the exon across's.
void FragmentResolver::enumerate_gap_hypotheses(const std::vector<ExonBlock>& exons,
                                                const std::pair<int32_t, int32_t> extent,
                                                const std::vector<IntronBlock>& observed_introns,
                                                bool certified_rna, ResolvedFragment& out,
                                                ResolverScratch& scratch) const {
    out.gap_introns.clear();
    out.gap_sj_strand.clear();
    out.gap_intron_offsets.assign(1, 0);

    const auto length_of = [&](const std::vector<IntronBlock>& path) -> int32_t {
        const int64_t L = path_length(observed_introns.data(), observed_introns.size(), path.data(), path.size(),
                                      extent.first, extent.second, scratch.path_introns, scratch.path_segments);
        return L > 0 ? static_cast<int32_t>(L) : -1;
    };

    unsequenced_gaps(exons, observed_introns, scratch);
    const auto& gaps = scratch.implicit_gaps;
    const std::vector<int32_t>& candidates = out.t_inds;
    auto& path = scratch.hypothesis_path;
    path.clear();
    // No unsequenced gap: one hypothesis, the unspliced one, and one length on every candidate, the extent less the
    // observed junctions.
    if (gaps.empty()) {
        out.frag_lengths.assign(candidates.size(), length_of(path));
        emit_unspliced_hypothesis(out);
        return;
    }

    const int32_t K = scratch.policy.intron_overhang_tolerance;
    auto& blocks = scratch.held_blocks;  // as `transcript_contradicts_blocks` reads them
    blocks.clear();
    for (const auto& e : exons) blocks.push_back({e.start, e.end});

    bool any_candidate_implies_nothing = false;
    out.frag_lengths.assign(candidates.size(), -1);
    for (size_t i = 0; i < candidates.size(); ++i) {
        const int32_t t = candidates[i];
        const int32_t strand = transcript_strand(t);
        path.clear();
        for (const GapBlock& gap : gaps) collect_transcript_introns_in_gap(t, gap, blocks, K, strand, path);
        out.frag_lengths[i] = length_of(path);
        if (transcript_contradicts_blocks(t, exons.front().ref_id, blocks, K)) continue;
        if (path.empty()) {
            any_candidate_implies_nothing = true;
            continue;
        }
        add_hypothesis(out, path, strand);
    }

    // The unspliced hypothesis: present when some compatible transcript implies nothing in the gaps (a retained-intron
    // isoform), when no other hypothesis survives, and always when no annotated junction was sequenced, since then the
    // molecule may be gDNA or RNA that has not spliced there.
    if (any_candidate_implies_nothing || !certified_rna || out.n_gap_hypotheses() == 0) emit_unspliced_hypothesis(out);
}

}  // namespace rigel
