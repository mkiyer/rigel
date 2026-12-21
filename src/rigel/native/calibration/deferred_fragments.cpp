// deferred_fragments.cpp — the held-fragment bank: appending, rebuilding, comparing and canonically ordering records.
#include "calibration/deferred_fragments.h"
#include "thread_pool.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace rigel::accumulator {

void DeferredFragments::append_placement(const OfferedFragment& fragment, std::int32_t ref_id,
                                         std::int64_t clipped_start, std::int64_t clipped_end) {
    ref.push_back(ref_id);
    start.push_back(clipped_start);
    end.push_back(clipped_end);
    align_strand.push_back(fragment.align_strand);
    sj_strand.push_back(fragment.sj_strand);
    for (std::size_t i = 0; i < fragment.n_observed_introns; ++i) {
        observed_introns.push_back(fragment.observed_introns[i].start);
        observed_introns.push_back(fragment.observed_introns[i].end);
    }
    observed_intron_offsets.push_back(static_cast<std::int64_t>(observed_introns.size() / 2));
    for (std::size_t h = 0; h < fragment.n_hypotheses; ++h) {
        const GapHypothesis& hypothesis = fragment.hypotheses[h];
        hypothesis_sj_strand.push_back(hypothesis.sj_strand);
        for (std::size_t i = 0; i < hypothesis.n_introns; ++i) {
            hypothesis_introns.push_back(hypothesis.introns[i].start);
            hypothesis_introns.push_back(hypothesis.introns[i].end);
        }
        hypothesis_intron_offsets.push_back(static_cast<std::int64_t>(hypothesis_introns.size() / 2));
    }
    hypothesis_offsets.push_back(static_cast<std::int64_t>(hypothesis_sj_strand.size()));
    nm.push_back(fragment.nm);
    clip.push_back(fragment.clip);
}

void DeferredFragments::copy_placement(const DeferredFragments& from, std::size_t i) {
    ref.push_back(from.ref[i]);
    start.push_back(from.start[i]);
    end.push_back(from.end[i]);
    align_strand.push_back(from.align_strand[i]);
    sj_strand.push_back(from.sj_strand[i]);
    for (std::size_t p = static_cast<std::size_t>(from.observed_intron_offsets[i]);
         p < static_cast<std::size_t>(from.observed_intron_offsets[i + 1]); ++p) {
        observed_introns.push_back(from.observed_introns[2 * p]);
        observed_introns.push_back(from.observed_introns[2 * p + 1]);
    }
    observed_intron_offsets.push_back(static_cast<std::int64_t>(observed_introns.size() / 2));
    for (std::size_t g = static_cast<std::size_t>(from.hypothesis_offsets[i]);
         g < static_cast<std::size_t>(from.hypothesis_offsets[i + 1]); ++g) {
        hypothesis_sj_strand.push_back(from.hypothesis_sj_strand[g]);
        for (std::size_t p = static_cast<std::size_t>(from.hypothesis_intron_offsets[g]);
             p < static_cast<std::size_t>(from.hypothesis_intron_offsets[g + 1]); ++p) {
            hypothesis_introns.push_back(from.hypothesis_introns[2 * p]);
            hypothesis_introns.push_back(from.hypothesis_introns[2 * p + 1]);
        }
        hypothesis_intron_offsets.push_back(static_cast<std::int64_t>(hypothesis_introns.size() / 2));
    }
    hypothesis_offsets.push_back(static_cast<std::int64_t>(hypothesis_sj_strand.size()));
    nm.push_back(from.nm[i]);
    clip.push_back(from.clip[i]);
}

const OfferedFragment& DeferredFragments::offered_of(std::size_t p, std::size_t h0, std::size_t h1,
                                                     OfferedStorage& storage) const {
    const HeldView<std::int32_t> bank{
        start.data(), end.data(), align_strand.data(), sj_strand.data(),
        observed_intron_offsets.data(), observed_introns.data(), hypothesis_sj_strand.data(),
        hypothesis_intron_offsets.data(), hypothesis_introns.data(), nm.data(), clip.data()};
    const std::size_t g = static_cast<std::size_t>(hypothesis_offsets[p]);
    return rebuild_offered(bank, p, g + h0, g + h1, storage);
}

namespace {

/// Python's sequence comparison (a prefix sorts first), returning -1, 0 or 1. A flat run of (start, end) pairs
/// compares as Python's tuple of pairs, so one helper serves the observed and the implied intron runs.
int lex_compare(const std::int32_t* a, std::size_t na, const std::int32_t* b, std::size_t nb) noexcept {
    const std::size_t common = std::min(na, nb);
    for (std::size_t i = 0; i < common; ++i)
        if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
    if (na == nb) return 0;
    return na < nb ? -1 : 1;
}

int scalar_compare(std::int64_t a, std::int64_t b) noexcept {
    if (a == b) return 0;
    return a < b ? -1 : 1;
}

/// Run ``i`` of a flat (start, end) array under its pair offsets: its first value and its value count.
std::pair<const std::int32_t*, std::size_t> intron_run(const std::vector<std::int64_t>& offsets,
                                                       const std::vector<std::int32_t>& introns, std::size_t i) {
    const std::size_t lo = static_cast<std::size_t>(offsets[i]);
    const std::size_t hi = static_cast<std::size_t>(offsets[i + 1]);
    return {lo == hi ? nullptr : introns.data() + 2 * lo, 2 * (hi - lo)};
}

}  // namespace

int DeferredFragments::compare_placements(std::size_t a, std::size_t b) const noexcept {
    return compare_placements(*this, a, *this, b);
}

int DeferredFragments::compare_placements(const DeferredFragments& A, std::size_t a, const DeferredFragments& B,
                                          std::size_t b) noexcept {
    if (A.ref[a] != B.ref[b]) return scalar_compare(A.ref[a], B.ref[b]);
    if (A.start[a] != B.start[b]) return scalar_compare(A.start[a], B.start[b]);
    if (A.end[a] != B.end[b]) return scalar_compare(A.end[a], B.end[b]);
    if (A.align_strand[a] != B.align_strand[b]) return scalar_compare(A.align_strand[a], B.align_strand[b]);
    if (A.sj_strand[a] != B.sj_strand[b]) return scalar_compare(A.sj_strand[a], B.sj_strand[b]);
    const auto [a_obs, a_n_obs] = intron_run(A.observed_intron_offsets, A.observed_introns, a);
    const auto [b_obs, b_n_obs] = intron_run(B.observed_intron_offsets, B.observed_introns, b);
    const int c_obs = lex_compare(a_obs, a_n_obs, b_obs, b_n_obs);
    if (c_obs != 0) return c_obs;

    const std::size_t a_h0 = static_cast<std::size_t>(A.hypothesis_offsets[a]);
    const std::size_t b_h0 = static_cast<std::size_t>(B.hypothesis_offsets[b]);
    const std::size_t common = std::min(A.n_hypotheses(a), B.n_hypotheses(b));
    for (std::size_t k = 0; k < common; ++k) {
        const std::size_t ga = a_h0 + k, gb = b_h0 + k;
        const auto [a_in, a_n_in] = intron_run(A.hypothesis_intron_offsets, A.hypothesis_introns, ga);
        const auto [b_in, b_n_in] = intron_run(B.hypothesis_intron_offsets, B.hypothesis_introns, gb);
        int c = lex_compare(a_in, a_n_in, b_in, b_n_in);
        if (c != 0) return c;
        c = scalar_compare(A.hypothesis_sj_strand[ga], B.hypothesis_sj_strand[gb]);
        if (c != 0) return c;
    }
    return scalar_compare(static_cast<std::int64_t>(A.n_hypotheses(a)), static_cast<std::int64_t>(B.n_hypotheses(b)));
}

bool DeferredFragments::record_less(const DeferredFragments& A, std::size_t ra, const DeferredFragments& B,
                                    std::size_t rb) noexcept {
    // The specification's key: the sequence of the placements' `compare_placements` keys, a prefix sorting first.
    const std::size_t a0 = static_cast<std::size_t>(A.placement_offsets[ra]);
    const std::size_t a1 = static_cast<std::size_t>(A.placement_offsets[ra + 1]);
    const std::size_t b0 = static_cast<std::size_t>(B.placement_offsets[rb]);
    const std::size_t b1 = static_cast<std::size_t>(B.placement_offsets[rb + 1]);
    const std::size_t common = std::min(a1 - a0, b1 - b0);
    for (std::size_t k = 0; k < common; ++k) {
        const int c = compare_placements(A, a0 + k, B, b0 + k);
        if (c != 0) return c < 0;
    }
    if (a1 - a0 != b1 - b0) return (a1 - a0) < (b1 - b0);
    // (nm, clip) breaks only a content tie, so it never reorders records the content orders (the draw's stream
    // follows that order); it makes the order total, and a set's offer keeps the fewest-mismatch copy.
    for (std::size_t k = 0; k < common; ++k) {
        if (A.nm[a0 + k] != B.nm[b0 + k]) return A.nm[a0 + k] < B.nm[b0 + k];
        if (A.clip[a0 + k] != B.clip[b0 + k]) return A.clip[a0 + k] < B.clip[b0 + k];
    }
    return false;
}

void DeferredFragments::copy_record(const DeferredFragments& from, std::size_t r) {
    for (std::size_t p = static_cast<std::size_t>(from.placement_offsets[r]);
         p < static_cast<std::size_t>(from.placement_offsets[r + 1]); ++p)
        copy_placement(from, p);
    close_record();
}

void DeferredFragments::shrink_to_fit() {
    each_value([](auto& v) { v.shrink_to_fit(); }, *this);
    for (std::vector<std::int64_t>* v : offset_arrays(*this)) v->shrink_to_fit();
}

void DeferredFragments::clear() {
    each_value([](auto& v) { v.clear(); }, *this);
    for (std::vector<std::int64_t>* v : offset_arrays(*this)) {
        v->clear();
        v->push_back(0);
    }
}

void DeferredFragments::merge_from(const DeferredFragments& other) {
    if (&other == this) {
        throw std::invalid_argument("deferred fragments: cannot merge a bank into itself");
    }
    // CSR concatenation: offsets append shifted by this bank's extent, skipping `other`'s leading 0.
    const auto into_offsets = offset_arrays(*this);
    const auto from_offsets = offset_arrays(other);
    for (std::size_t k = 0; k < into_offsets.size(); ++k) {
        std::vector<std::int64_t>& into = *into_offsets[k];
        const std::vector<std::int64_t>& from = *from_offsets[k];
        const std::int64_t base = into.back();
        for (std::size_t i = 1; i < from.size(); ++i) into.push_back(base + from[i]);
    }
    each_value([](auto& into, const auto& from) { into.insert(into.end(), from.begin(), from.end()); },
               *this, other);
}

void DeferredFragments::canonicalise() {
    const std::size_t n = n_records();
    if (n < 2) return;

    const auto less = [this](std::size_t a, std::size_t b) { return record_less(*this, a, *this, b); };

    std::vector<std::size_t> order(n);
    for (std::size_t i = 0; i < n; ++i) order[i] = i;
    // Not stable, and need not be: records that tie on the whole key are byte-identical.
    std::sort(order.begin(), order.end(), less);

    bool identity = true;
    for (std::size_t i = 0; i < n && identity; ++i) identity = (order[i] == i);
    if (identity) return;  // already canonical: a repeat export copies nothing

    DeferredFragments out;
    each_value([](auto& into, const auto& from) { into.reserve(from.size()); }, out, *this);
    const auto out_offsets = offset_arrays(out);
    const auto in_offsets = offset_arrays(*this);
    for (std::size_t k = 0; k < out_offsets.size(); ++k) out_offsets[k]->reserve(in_offsets[k]->size());
    for (const std::size_t r : order) out.copy_record(*this, r);
    *this = std::move(out);
}

// ============================================================================
// the bank the scan hands over
// ============================================================================

DeferredBank::DeferredBank(std::vector<DeferredFragments> parts, int n_threads) {
    std::size_t n = 0;
    std::vector<std::size_t> part_offsets;
    part_offsets.reserve(parts.size() + 1);
    part_offsets.push_back(0);
    for (DeferredFragments& part : parts) {
        const std::size_t nr = part.n_records();
        if (nr == 0) continue;
        // Skip part.shrink_to_fit(): each part is immutable from here on and shrinking allocates a full 2x copy.
        n += nr;
        n_placements_ += part.n_placements();
        n_hypotheses_ += part.hypothesis_sj_strand.size();
        for (std::size_t r = 0; r < nr; ++r)
            n_multi_placement_ += (part.placement_offsets[r + 1] - part.placement_offsets[r] > 1);
        parts_.push_back(std::move(part));
        part_offsets.push_back(n);
    }
    if (parts_.size() >= (std::size_t{1} << (64 - kRecordBits)))
        throw std::length_error("deferred bank: too many parts to address");
    for (std::size_t p = 0; p < parts_.size(); ++p) {
        if (parts_[p].n_records() >= (std::size_t{1} << kRecordBits))
            throw std::length_error("deferred bank: a part holds too many records to address");
    }
    if (n == 0) return;

    constexpr std::uint64_t kRecordMask = (std::uint64_t{1} << kRecordBits) - 1;

    // Flat contiguous sort key for the first placement's leading coordinates (ref, start, end).
    // Over 99% of comparisons resolve in L1/L2 cache without touching the CSR parts, falling back
    // to DeferredFragments::record_less strictly on ties or empty records.
    struct SortKey {
        std::int32_t ref;
        std::int32_t is_empty;
        std::int64_t start;
        std::int64_t end;
        std::uint64_t pr;
    };

    const auto key_less = [this](const SortKey& a, const SortKey& b) noexcept {
        if (a.is_empty != b.is_empty) return a.is_empty > b.is_empty;
        if (a.is_empty) return false;
        if (a.ref != b.ref) return a.ref < b.ref;
        if (a.start != b.start) return a.start < b.start;
        if (a.end != b.end) return a.end < b.end;
        return DeferredFragments::record_less(parts_[a.pr >> kRecordBits], a.pr & kRecordMask,
                                              parts_[b.pr >> kRecordBits], b.pr & kRecordMask);
    };

    auto fill_range = [&](SortKey* dst, std::size_t lo, std::size_t hi) {
        if (lo >= hi) return;
        std::size_t p = static_cast<std::size_t>(
            std::upper_bound(part_offsets.begin(), part_offsets.end(), lo) - part_offsets.begin() - 1);
        std::size_t pos = lo;
        while (pos < hi) {
            const DeferredFragments& part = parts_[p];
            const std::size_t p_base = part_offsets[p];
            const std::size_t r_end = std::min(hi, part_offsets[p + 1]) - p_base;
            const std::uint64_t p_hi = static_cast<std::uint64_t>(p) << kRecordBits;
            const std::int64_t* po = part.placement_offsets.data();
            const std::int32_t* refs = part.ref.data();
            const std::int64_t* starts = part.start.data();
            const std::int64_t* ends = part.end.data();
            for (std::size_t r = pos - p_base; r < r_end; ++r) {
                const std::int64_t a0 = po[r];
                const std::int64_t a1 = po[r + 1];
                if (a0 == a1) {
                    dst[pos++] = {0, 1, 0, 0, p_hi | r};
                } else {
                    const std::size_t idx = static_cast<std::size_t>(a0);
                    dst[pos++] = {refs[idx], 0, starts[idx], ends[idx], p_hi | r};
                }
            }
            ++p;
        }
    };

    const int budget = rigel::thread_budget(n_threads);
    const int threads = (n >= 65536 && budget > 1) ? std::min<int>(budget, 16) : 1;

    std::unique_ptr<SortKey[]> keys(new SortKey[n]);
    if (threads <= 1) {
        fill_range(keys.get(), 0, n);
        std::sort(keys.get(), keys.get() + n, key_less);
        order_.resize(n);
        for (std::size_t i = 0; i < n; ++i) order_[i] = keys[i].pr;
        return;
    }

    rigel::ThreadPool pool(threads);
    const std::size_t T = static_cast<std::size_t>(threads);
    std::vector<std::size_t> chunk_lo(T + 1);
    for (std::size_t t = 0; t <= T; ++t) chunk_lo[t] = (n * t) / T;

    // Phase 1 & 2: materialize flat keys and sort each worker's contiguous chunk in parallel.
    pool.run_parallel([&](int tid) {
        const std::size_t t = static_cast<std::size_t>(tid);
        const std::size_t lo = chunk_lo[t], hi = chunk_lo[t + 1];
        fill_range(keys.get(), lo, hi);
        std::sort(keys.get() + lo, keys.get() + hi, key_less);
    });

    // Phase 3: pick balanced splitters across the T sorted chunks and binary-search exact cuts.
    constexpr std::size_t kSamplesPerChunk = 64;
    std::vector<SortKey> samples;
    samples.reserve(T * kSamplesPerChunk);
    for (std::size_t c = 0; c < T; ++c) {
        const std::size_t lo = chunk_lo[c], hi = chunk_lo[c + 1], len = hi - lo;
        if (len == 0) continue;
        for (std::size_t s = 0; s < kSamplesPerChunk; ++s) {
            samples.push_back(keys[lo + (s * len) / kSamplesPerChunk]);
        }
    }
    std::sort(samples.begin(), samples.end(), key_less);
    std::vector<SortKey> splitters;
    splitters.reserve(T - 1);
    for (std::size_t s = 1; s < T; ++s) {
        splitters.push_back(samples[(s * samples.size()) / T]);
    }

    // cuts[c * (T + 1) + b] is the cut index inside sorted chunk c for output bucket b.
    std::vector<std::size_t> cuts(T * (T + 1));
    for (std::size_t c = 0; c < T; ++c) {
        cuts[c * (T + 1) + 0] = chunk_lo[c];
        cuts[c * (T + 1) + T] = chunk_lo[c + 1];
        for (std::size_t s = 0; s + 1 < T; ++s) {
            const SortKey* it =
                std::lower_bound(keys.get() + chunk_lo[c], keys.get() + chunk_lo[c + 1], splitters[s], key_less);
            cuts[c * (T + 1) + s + 1] = static_cast<std::size_t>(it - keys.get());
        }
    }

    std::vector<std::size_t> out_lo(T + 1, 0);
    for (std::size_t b = 0; b < T; ++b) {
        std::size_t cnt = 0;
        for (std::size_t c = 0; c < T; ++c) cnt += cuts[c * (T + 1) + b + 1] - cuts[c * (T + 1) + b];
        out_lo[b + 1] = out_lo[b] + cnt;
    }

    // Phase 4: parallel T-way merge directly into order_ (zero second SortKey buffer).
    order_.resize(n);
    std::uint64_t* order_dst = order_.data();
    pool.run_parallel([&](int tid) {
        const std::size_t b = static_cast<std::size_t>(tid);
        std::size_t cur[16], end[16];
        std::size_t active[16];
        std::size_t n_active = 0;
        for (std::size_t c = 0; c < T; ++c) {
            cur[c] = cuts[c * (T + 1) + b];
            end[c] = cuts[c * (T + 1) + b + 1];
            if (cur[c] < end[c]) active[n_active++] = c;
        }
        std::size_t out_pos = out_lo[b];
        while (n_active > 1) {
            std::size_t best_slot = 0;
            std::size_t best_c = active[0];
            const SortKey* best_key = &keys[cur[best_c]];
            for (std::size_t i = 1; i < n_active; ++i) {
                const std::size_t c = active[i];
                const SortKey* cand = &keys[cur[c]];
                if (key_less(*cand, *best_key)) {
                    best_slot = i;
                    best_c = c;
                    best_key = cand;
                }
            }
            order_dst[out_pos++] = best_key->pr;
            if (++cur[best_c] == end[best_c]) {
                active[best_slot] = active[--n_active];
            }
        }
        if (n_active == 1) {
            const std::size_t c = active[0];
            for (std::size_t idx = cur[c]; idx < end[c]; ++idx) order_dst[out_pos++] = keys[idx].pr;
        }
    });
}

DeferredFragments DeferredBank::slice(std::size_t r0, std::size_t r1) const {
    if (r0 > r1 || r1 > order_.size())
        throw std::out_of_range("deferred bank: slice [" + std::to_string(r0) + ", " + std::to_string(r1) +
                                ") of " + std::to_string(order_.size()) + " records");
    constexpr std::uint64_t kRecordMask = (std::uint64_t{1} << kRecordBits) - 1;
    DeferredFragments out;
    const std::size_t n_rec = r1 - r0;
    if (n_rec == 0) return out;
    // Exact pre-sizing eliminates ~15 vector reallocations per slice during second-pass drain.
    std::size_t n_pl = 0, n_obs = 0, n_hyp = 0, n_hint = 0;
    for (std::size_t i = r0; i < r1; ++i) {
        const DeferredFragments& part = parts_[order_[i] >> kRecordBits];
        const std::size_t r = order_[i] & kRecordMask;
        const std::size_t p0 = static_cast<std::size_t>(part.placement_offsets[r]);
        const std::size_t p1 = static_cast<std::size_t>(part.placement_offsets[r + 1]);
        n_pl += p1 - p0;
        n_obs += static_cast<std::size_t>(part.observed_intron_offsets[p1] - part.observed_intron_offsets[p0]);
        const std::size_t h0 = static_cast<std::size_t>(part.hypothesis_offsets[p0]);
        const std::size_t h1 = static_cast<std::size_t>(part.hypothesis_offsets[p1]);
        n_hyp += h1 - h0;
        n_hint += static_cast<std::size_t>(part.hypothesis_intron_offsets[h1] - part.hypothesis_intron_offsets[h0]);
    }
    out.placement_offsets.reserve(n_rec + 1);
    out.ref.reserve(n_pl);
    out.start.reserve(n_pl);
    out.end.reserve(n_pl);
    out.align_strand.reserve(n_pl);
    out.sj_strand.reserve(n_pl);
    out.observed_intron_offsets.reserve(n_pl + 1);
    out.observed_introns.reserve(2 * n_obs);
    out.hypothesis_offsets.reserve(n_pl + 1);
    out.hypothesis_sj_strand.reserve(n_hyp);
    out.hypothesis_intron_offsets.reserve(n_hyp + 1);
    out.hypothesis_introns.reserve(2 * n_hint);
    out.nm.reserve(n_pl);
    out.clip.reserve(n_pl);
    for (std::size_t i = r0; i < r1; ++i) out.copy_record(parts_[order_[i] >> kRecordBits], order_[i] & kRecordMask);
    return out;
}

}  // namespace rigel::accumulator
