// em_locus.h — one locus's EM sub-problem: its components and its units' candidates.
//
// A locus has n_t transcript components (annotated transcripts and synthetic spans) in [0, n_t), one gDNA component
// at n_t, and, where some unit has a place outside every locus, the intergenic term at n_t + 1. The sub-problem is
// read from the locus's partition (the per-locus arrays `rigel.locus_partition` scatters) with every candidate
// remapped to its local component.
#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <thread>
#include <utility>
#include <vector>

#include "constants.h"
#include "packed_columns.h"
#include "thread_pool.h"

namespace rigel {

// Hybrid barrier for fusing phases inside one ThreadPool::run_parallel call.
// Spins briefly for low latency on balanced barriers, then sleeps on a condition variable
// so long stragglers never trigger sched_yield() kernel storms or starve turbo headroom.
class FastBarrier {
public:
    explicit FastBarrier(int n) : n_(n) {}

    void arrive_and_wait() noexcept {
        if (n_ <= 1) return;
        const uint64_t my_epoch = epoch_.load(std::memory_order_relaxed);
        if (arrived_.fetch_add(1, std::memory_order_acq_rel) + 1 == n_) {
            arrived_.store(0, std::memory_order_relaxed);
            {
                std::lock_guard<std::mutex> lk(mtx_);
                epoch_.store(my_epoch + 1, std::memory_order_release);
            }
            cv_.notify_all();
            return;
        }
        for (int spins = 0; spins < 512; ++spins) {
            if (epoch_.load(std::memory_order_acquire) != my_epoch) return;
#if defined(__x86_64__) || defined(__i386__)
            __builtin_ia32_pause();
#elif defined(__aarch64__)
            asm volatile("yield" ::: "memory");
#endif
        }
        std::unique_lock<std::mutex> lk(mtx_);
        cv_.wait(lk, [&] { return epoch_.load(std::memory_order_acquire) != my_epoch; });
    }

private:
    int n_;
    std::atomic<int> arrived_{0};
    std::atomic<uint64_t> epoch_{0};
    std::mutex mtx_;
    std::condition_variable cv_;
};

// The intergenic term: a fixed rate no locus parameter carries. A multimapper's place with no transcript candidate is
// in no locus, so its gDNA comes at the library's intergenic rate `λ` (fragments per start, in the unit the capture
// efficiencies are read in), beside the locus's components, whose absolute rates are `M θ_c / L̃_c`. `M` is the
// locus's own data count, re-estimated with θ: the maximiser of `Σ_u log(Σ_c M θ_c q_uc / L̃_c + λ b_u) + Σ_d log(M θ_d)
// − M` under the grouped prior on θ gives `M = Σ_u Σ_{c in locus} r_uc + N_det`. In the locus's frame the term is one
// more component, last, of weight `log λ − log M`; it takes no share of the prior and none of θ's normalisation, and
// its slot of the EM's state holds `M` so SQUAREM accelerates the two together: `M / N` under MAP, where the state is
// a share, and `M` under VBEM, where it is a count. A locus with no intergenic place has no such component.
struct IntergenicTerm {
    int    idx = -1;        // its component index, the last one; -1: the locus has none
    double log_rate = NEG_INF;
    double n_all = 0.0;     // the locus's fragments: its units with a candidate and its deterministic ones
};

// The intergenic column's weight, from the locus's data count `M`.
inline double intergenic_log_weight(const IntergenicTerm& ig, double data_count) {
    return ig.log_rate - std::log(std::max(data_count, EM_LOG_EPSILON));
}

// MAP and the final assignment use the same weights. Only a live
// component can emit. A zero share stays exactly zero even if the other
// candidates have extremely small likelihoods.
inline void map_log_weights(const double* theta, const double* log_eff_len, int n_components,
                            const IntergenicTerm& ig, double data_count, double* out) {
    const int n_locus = ig.idx >= 0 ? ig.idx : n_components;
    for (int c = 0; c < n_locus; ++c)
        out[c] = theta[c] > 0.0 ? std::log(theta[c]) - log_eff_len[c] : NEG_INF;
    if (ig.idx >= 0) out[ig.idx] = intergenic_log_weight(ig, data_count);
}

// A non-owning view. The owning partition pins either representation.
// Coverage is cleared after the canonical sort and warm-start vote.
template <typename Packed>
struct ColumnView {
    const float* dense = nullptr;
    const Packed* packed = nullptr;

    float operator[](size_t i) const noexcept {
        if (packed) return (*packed)[i];
        return dense ? dense[i] : 0.0f;
    }

    typename Packed::Reader reader(size_t start) const noexcept {
        return {packed, dense, start};
    }
};

// One locus's partition: its candidate CSR and per-unit arrays, and its transcripts.
// Optionally indexes a read-only global CSR zero-copy via `unit_indices_32` / `unit_indices_64`.
struct PartitionView {
    const int64_t* offsets;
    const int32_t* t_indices;
    ColumnView<PackedLikelihoods> log_liks;
    ColumnView<PackedCoverage> coverage_wts;
    const uint8_t* count_cols;
    const uint8_t* gdna_excluded;
    const float*   gdna_log_liks;
    const float*   intergenic_log_liks;  // per unit; -inf where a unit has no intergenic place
    const int32_t* unit_indices_32 = nullptr;
    const int64_t* unit_indices_64 = nullptr;
    int64_t n_units;
    int64_t n_candidates;
    int64_t n_global_units = 0;
    int64_t n_global_candidates = 0;
    const int32_t* transcript_indices;   // the locus's transcripts (`Locus.transcript_indices`)
    int n_transcripts;

    inline int64_t map_unit(int64_t u) const noexcept {
        if (unit_indices_32) return static_cast<int64_t>(unit_indices_32[u]);
        if (unit_indices_64) return unit_indices_64[u];
        return u;
    }
};

struct LocalCandidate {
    int32_t local_comp;
    float   log_lik;
    float   cov_wt;
    uint8_t count_col;
};

// One locus's sub-problem, reused across the loci a thread solves: its components, and its units' candidates read off
// the partition a unit at a time (`LocusRows`), never copied whole. A locus can hold most of a deep library's units
// (multimapping fragments, read across the genes' nascent spans, can fuse thousands of genes into one), and a whole
// copy of its candidates in double precision was the EM's largest allocation.
struct LocusSubProblem {
    int n_t;           // number of transcripts in locus
    int n_components;  // n_t + 1, or n_t + 2 with the intergenic term
    int gdna_idx;      // = n_t     (single gDNA component)
    int ig_idx = -1;   // = n_t + 1 when a unit has an intergenic place (the intergenic term), else -1
    int64_t n_local_units;
    int64_t n_units_with_candidates = 0;  // the units with any candidate, gDNA and intergenic included
    bool has_gdna_candidate = false;

    // Per-component
    std::vector<double>   unambig_totals;   // [n_components]
    std::vector<double>   log_eff_len;      // [n_components] log L̃ per component
    // [n_components] the RNA prior's allocation weight, remapped from the per-transcript lane; empty when the
    // caller supplies none, and the prior then follows the evidence.
    std::vector<double>   component_rna_prior_weight;

    std::vector<int32_t>  local_to_global_t; // [n_t]
};

// Which of unit ui's two locus-wide terms are among its candidates: the gDNA component when the unit is unspliced with
// a finite gDNA term, and the intergenic term when the locus has one (`ig_idx`) and the unit's place is finite. The one
// rule `unit_candidates` and the sub-problem's census of its units both read.
struct UnitTerms {
    bool gdna;
    bool intergenic;
};

inline UnitTerms unit_terms(const LocusSubProblem& sub, const PartitionView& pv, int64_t ui) {
    const int64_t gu = pv.map_unit(ui);
    return {pv.gdna_excluded[gu] == 0 && std::isfinite(static_cast<double>(pv.gdna_log_liks[gu])),
            sub.ig_idx >= 0 && std::isfinite(static_cast<double>(pv.intergenic_log_liks[gu]))};
}

// Unit ui's candidates in buf, as local components: its transcripts that belong to the locus, then the gDNA component
// (n_t) and the intergenic term (n_t + 1) as `unit_terms` admits them. They are in component order, as the
// equivalence-class builder requires: the partition holds a unit's transcripts and the locus's in ascending order
// (`read_partitions` refuses any other), so their local components ascend, and the two terms are numbered after them.
// The scorer supplies log h_G(ell_f) and the non-length terms for gDNA; the EM applies the locus's -log L̃_gDNA.
// Returns how many there are.
inline int unit_candidates(const LocusSubProblem& sub, const PartitionView& pv, int64_t ui,
                           const std::vector<int32_t>& local_map, std::vector<LocalCandidate>& buf) {
    const int64_t gu = pv.map_unit(ui);
    const int64_t p_start = pv.offsets[gu], p_end = pv.offsets[gu + 1];
    const UnitTerms terms = unit_terms(sub, pv, ui);
    buf.resize(static_cast<size_t>(p_end - p_start) + (terms.gdna ? 1u : 0u) + (terms.intergenic ? 1u : 0u));
    auto likelihood = pv.log_liks.reader(static_cast<size_t>(p_start));
    auto coverage = pv.coverage_wts.reader(static_cast<size_t>(p_start));
    int k = 0;
    for (int64_t j = p_start; j < p_end; ++j)  // every candidate is one of the locus's transcripts (read_partitions)
        buf[static_cast<size_t>(k++)] = {local_map[static_cast<size_t>(pv.t_indices[j])],
                                         likelihood.next(), coverage.next(), pv.count_cols[j]};
    if (terms.gdna) buf[static_cast<size_t>(k++)] = {sub.gdna_idx, pv.gdna_log_liks[gu], 1.0f, 0};
    if (terms.intergenic)
        buf[static_cast<size_t>(k++)] = {sub.ig_idx, pv.intergenic_log_liks[gu], 1.0f, 0};
    return k;
}

// Parallel merge sort for large buckets under a strict total order `cmp`.
template <typename T, typename Comp>
inline void parallel_sort_vec(std::vector<T>& arr, const Comp& cmp, ThreadPool* pool) {
    const size_t n = arr.size();
    if (!pool || pool->n_threads() <= 1 || n < 65536) {
        std::sort(arr.begin(), arr.end(), cmp);
        return;
    }
    const int n_threads = pool->n_threads();
    const size_t P = static_cast<size_t>(n_threads);
    std::vector<size_t> cuts(P + 1, 0);
    for (size_t t = 0; t <= P; ++t) cuts[t] = (n / P) * t + std::min(t, n % P);
    pool->run_parallel([&](int tid) {
        const size_t t = static_cast<size_t>(tid);
        std::sort(arr.begin() + static_cast<ptrdiff_t>(cuts[t]),
                  arr.begin() + static_cast<ptrdiff_t>(cuts[t + 1]), cmp);
    });

    auto co_rank = [&](const T* A, size_t nA, const T* B, size_t nB, size_t k) -> size_t {
        size_t lo = k > nB ? k - nB : 0;
        size_t hi = std::min(k, nA);
        while (lo < hi) {
            const size_t mid = lo + (hi - lo) / 2;
            const size_t j = k - mid;
            if (j == 0 || cmp(B[j - 1], A[mid])) hi = mid;
            else lo = mid + 1;
        }
        return lo;
    };

    std::vector<T> buf(n);
    T* src = arr.data();
    T* dst = buf.data();
    for (size_t step = 1; step < P; step *= 2) {
        // Count how many active merge pairs exist in this round so all threads collaborate on them.
        struct Pair { size_t a0, a1, b1; };
        std::vector<Pair> pairs;
        for (size_t p = 0; p < P; p += 2 * step) {
            const size_t mid = std::min(p + step, P);
            const size_t end = std::min(p + 2 * step, P);
            if (mid < end) {
                pairs.push_back({cuts[p], cuts[mid], cuts[end]});
            } else {
                const size_t lo = cuts[p], hi = cuts[end];
                if (hi > lo) std::memcpy(dst + lo, src + lo, (hi - lo) * sizeof(T));
            }
        }
        for (const Pair& pr : pairs) {
            const T* A = src + pr.a0;
            const size_t nA = pr.a1 - pr.a0;
            const T* B = src + pr.a1;
            const size_t nB = pr.b1 - pr.a1;
            const size_t total = nA + nB;
            T* out = dst + pr.a0;
            pool->run_parallel([&](int tid) {
                const size_t t = static_cast<size_t>(tid);
                const size_t k0 = (total / P) * t + std::min(t, total % P);
                const size_t k1 = (total / P) * (t + 1) + std::min(t + 1, total % P);
                if (k0 == k1) return;
                const size_t i0 = co_rank(A, nA, B, nB, k0);
                const size_t j0 = k0 - i0;
                const size_t i1 = co_rank(A, nA, B, nB, k1);
                const size_t j1 = k1 - i1;
                std::merge(A + i0, A + i1, B + j0, B + j1, out + k0, cmp);
            });
        }
        std::swap(src, dst);
    }
    if (src != arr.data()) arr.swap(buf);
}

// One int32 per unit. Group by candidate set, then by likelihood, then by
// warm-start and assignment inputs. Equal keys are interchangeable for counts.
// Keep their original relative order for the per-record assignment stream.
// When `bucket_ranges` is non-null and parallel bucketing runs, it receives the
// contiguous `(start, count)` ranges of independent `(width, first_t)` buckets
// covering `[0, n_units)` in exact canonical order (no equivalence class crosses
// a bucket boundary).
inline std::vector<int32_t> canonical_units(const LocusSubProblem& sub, const PartitionView& pv,
                                              ThreadPool* pool,
                                              std::vector<std::pair<size_t, size_t>>* bucket_ranges = nullptr) {
    const size_t n_units = static_cast<size_t>(pv.n_units);
    if (bucket_ranges) bucket_ranges->clear();
    if (n_units == 0) return {};

    const auto less = [&](int32_t a, int32_t b) {
        const int64_t ga = pv.map_unit(a), gb = pv.map_unit(b);
        const int64_t x = pv.offsets[ga], y = pv.offsets[gb];
        const int64_t n = pv.offsets[ga + 1] - x, m = pv.offsets[gb + 1] - y;
        if (n != m) return n < m;
        // Equal candidate sets are common. Use a bulk equality test,
        // but order different sets by integer value, never by byte order.
        if (n && !std::equal(pv.t_indices + x, pv.t_indices + x + n, pv.t_indices + y))
            return std::lexicographical_compare(pv.t_indices + x, pv.t_indices + x + n,
                                                pv.t_indices + y, pv.t_indices + y + n);
        const UnitTerms ta = unit_terms(sub, pv, a), tb = unit_terms(sub, pv, b);
        if (ta.gdna != tb.gdna) return ta.gdna < tb.gdna;
        if (ta.intergenic != tb.intergenic) return ta.intergenic < tb.intergenic;
        if (const auto* scores = pv.log_liks.packed) {
            const int cmp = scores->compare_runs(static_cast<size_t>(x), static_cast<size_t>(y),
                                                 static_cast<size_t>(n));
            if (cmp) return cmp < 0;
        } else {
            for (int64_t j = 0; j < n; ++j) {
                const auto l = score_bits(pv.log_liks[static_cast<size_t>(x + j)]),
                           r = score_bits(pv.log_liks[static_cast<size_t>(y + j)]);
                if (l != r) return l < r;
            }
        }
        if (ta.gdna) {
            const auto l = score_bits(pv.gdna_log_liks[ga]), r = score_bits(pv.gdna_log_liks[gb]);
            if (l != r) return l < r;
        }
        if (ta.intergenic) {
            const auto l = score_bits(pv.intergenic_log_liks[ga]), r = score_bits(pv.intergenic_log_liks[gb]);
            if (l != r) return l < r;
        }
        // On two coverage plateaus the only remaining key is the
        // unsigned byte label at each position, then the row number.
        const auto* weights = pv.coverage_wts.packed;
        if (n && weights && weights->all_ones(static_cast<size_t>(x), static_cast<size_t>(n)) &&
            weights->all_ones(static_cast<size_t>(y), static_cast<size_t>(n))) {
            const int cmp = std::memcmp(pv.count_cols + x, pv.count_cols + y, static_cast<size_t>(n));
            if (cmp) return cmp < 0;
        } else if (n) {
            auto ca = pv.coverage_wts.reader(static_cast<size_t>(x));
            auto cb = pv.coverage_wts.reader(static_cast<size_t>(y));
            for (int64_t j = 0; j < n; ++j) {
                const auto l = score_bits(ca.next()), r = score_bits(cb.next());
                if (l != r) return l < r;
                if (pv.count_cols[x + j] != pv.count_cols[y + j])
                    return pv.count_cols[x + j] < pv.count_cols[y + j];
            }
        }
        return a < b;
    };

    if (!pool || n_units < 32768) {
        std::vector<int32_t> order(n_units);
        std::iota(order.begin(), order.end(), 0);
        if (!std::is_sorted(order.begin(), order.end(), less)) std::sort(order.begin(), order.end(), less);
        return order;
    }

    // Monotone `(width, first_t)` bucketing into L1-friendly bins (`<= 8073` bins, fits in uint16_t).
    // Equal `(width, first_t)` always map to the same bin, so equivalence classes never cross bins.
    constexpr int64_t MAX_FINE_WIDTH = 63;
    const size_t slices = n_units < 524288 ? 16 : 128;
    const size_t overflow_base = 1 + static_cast<size_t>(MAX_FINE_WIDTH) * slices;
    const size_t bins = overflow_base + 8;
    const int64_t range = pv.n_transcripts ? int64_t{1} + pv.transcript_indices[pv.n_transcripts - 1] : 1;
    const auto bucket = [&](size_t unit) -> uint16_t {
        const int64_t gu = pv.map_unit(static_cast<int64_t>(unit));
        const int64_t start = pv.offsets[gu];
        const int64_t width = pv.offsets[gu + 1] - start;
        if (width == 0) return 0;
        if (width <= MAX_FINE_WIDTH) {
            const size_t sl = static_cast<size_t>((static_cast<int64_t>(pv.t_indices[start]) *
                                                   static_cast<int64_t>(slices)) / range);
            return static_cast<uint16_t>(1 + static_cast<size_t>(width - 1) * slices + sl);
        }
        if (width < 96)   return static_cast<uint16_t>(overflow_base + 0);
        if (width < 128)  return static_cast<uint16_t>(overflow_base + 1);
        if (width < 192)  return static_cast<uint16_t>(overflow_base + 2);
        if (width < 256)  return static_cast<uint16_t>(overflow_base + 3);
        if (width < 384)  return static_cast<uint16_t>(overflow_base + 4);
        if (width < 512)  return static_cast<uint16_t>(overflow_base + 5);
        if (width < 1024) return static_cast<uint16_t>(overflow_base + 6);
        return static_cast<uint16_t>(overflow_base + 7);
    };

    const int n_threads = pool->n_threads();
    const size_t P = static_cast<size_t>(n_threads);
    std::vector<size_t> t_cuts(P + 1, 0);
    for (size_t t = 0; t <= P; ++t) t_cuts[t] = (n_units / P) * t + std::min(t, n_units % P);

    std::unique_ptr<uint16_t[]> bin_of(new uint16_t[n_units]);
    std::vector<std::vector<uint32_t>> t_counts(P, std::vector<uint32_t>(bins, 0));
    pool->run_parallel([&](int tid) {
        const size_t t = static_cast<size_t>(tid);
        uint32_t* cnt = t_counts[t].data();
        uint16_t* bo = bin_of.get();
        const size_t lo = t_cuts[t], hi = t_cuts[t + 1];
        for (size_t i = lo; i < hi; ++i) {
            const uint16_t b = bucket(i);
            bo[i] = b;
            ++cnt[b];
        }
    });

    std::vector<size_t> bin_start(bins + 1, 0);
    std::vector<std::vector<size_t>> t_pos(P, std::vector<size_t>(bins, 0));
    size_t acc = 0;
    for (size_t b = 0; b < bins; ++b) {
        bin_start[b] = acc;
        for (size_t t = 0; t < P; ++t) {
            t_pos[t][b] = acc;
            acc += t_counts[t][b];
        }
    }
    bin_start[bins] = acc;
    t_counts.clear();

    std::vector<int32_t> order(n_units);
    pool->run_parallel([&](int tid) {
        const size_t t = static_cast<size_t>(tid);
        size_t* pos = t_pos[t].data();
        const uint16_t* bo = bin_of.get();
        int32_t* out = order.data();
        const size_t lo = t_cuts[t], hi = t_cuts[t + 1];
        for (size_t i = lo; i < hi; ++i) out[pos[bo[i]]++] = static_cast<int32_t>(i);
    });
    bin_of.reset();
    t_pos.clear();

    struct Width0Rec {
        uint8_t terms;
        uint32_t gdna_ll;
        uint32_t ig_ll;
        int32_t unit;
    };
    const auto cmp_w0 = [](const Width0Rec& a, const Width0Rec& b) noexcept {
        if (a.terms != b.terms) return a.terms < b.terms;
        if (a.gdna_ll != b.gdna_ll) return a.gdna_ll < b.gdna_ll;
        if (a.ig_ll != b.ig_ll) return a.ig_ll < b.ig_ll;
        return a.unit < b.unit;
    };

    struct Width1Rec {
        int32_t t0;
        uint32_t ll0;
        uint32_t gdna_ll;
        uint32_t ig_ll;
        uint32_t cov0;
        int32_t unit;
        uint8_t terms;
        uint8_t col0;
    };
    const auto cmp_w1 = [](const Width1Rec& a, const Width1Rec& b) noexcept {
        if (a.t0 != b.t0) return a.t0 < b.t0;
        if (a.terms != b.terms) return a.terms < b.terms;
        if (a.ll0 != b.ll0) return a.ll0 < b.ll0;
        if (a.gdna_ll != b.gdna_ll) return a.gdna_ll < b.gdna_ll;
        if (a.ig_ll != b.ig_ll) return a.ig_ll < b.ig_ll;
        if (a.cov0 != b.cov0) return a.cov0 < b.cov0;
        if (a.col0 != b.col0) return a.col0 < b.col0;
        return a.unit < b.unit;
    };

    struct UnitRec {
        int64_t start;
        size_t  ll_run_idx;
        int32_t unit;
        int32_t width;
        int32_t t0;
        int32_t t1;
        uint32_t ll0;
        uint8_t flags;  // bit 1: gdna, bit 0: intergenic, bit 2: cov_all_ones
    };
    const auto* ll_packed = pv.log_liks.packed;
    const float* ll_dense = pv.log_liks.dense;
    const auto* cw_packed = pv.coverage_wts.packed;

    const auto cmp_rec = [&](const UnitRec& a, const UnitRec& b) {
        if (a.width != b.width) return a.width < b.width;
        if (a.t0 != b.t0) return a.t0 < b.t0;
        if (a.t1 != b.t1) return a.t1 < b.t1;
        if (a.width > 2) {
            const int32_t* ta = pv.t_indices + a.start + 2;
            const int32_t* tb = pv.t_indices + b.start + 2;
            const int64_t rem = a.width - 2;
            if (!std::equal(ta, ta + rem, tb))
                return std::lexicographical_compare(ta, ta + rem, tb, tb + rem);
        }
        const uint8_t ta = a.flags & 3, tb = b.flags & 3;
        if (ta != tb) return ta < tb;
        if (a.ll0 != b.ll0) return a.ll0 < b.ll0;
        if (ll_packed) {
            const int cmp = ll_packed->compare_runs_tail(static_cast<size_t>(a.start), a.ll_run_idx,
                                                         static_cast<size_t>(b.start), b.ll_run_idx,
                                                         static_cast<size_t>(a.width));
            if (cmp) return cmp < 0;
        } else {
            for (int64_t j = 1; j < a.width; ++j) {
                const auto l = score_bits(ll_dense[a.start + j]), r = score_bits(ll_dense[b.start + j]);
                if (l != r) return l < r;
            }
        }
        if (ta & 2) {
            const auto l = score_bits(pv.gdna_log_liks[pv.map_unit(a.unit)]),
                       r = score_bits(pv.gdna_log_liks[pv.map_unit(b.unit)]);
            if (l != r) return l < r;
        }
        if (ta & 1) {
            const auto l = score_bits(pv.intergenic_log_liks[pv.map_unit(a.unit)]),
                       r = score_bits(pv.intergenic_log_liks[pv.map_unit(b.unit)]);
            if (l != r) return l < r;
        }
        if ((a.flags & 4) && (b.flags & 4)) {
            const int cmp = std::memcmp(pv.count_cols + a.start, pv.count_cols + b.start,
                                        static_cast<size_t>(a.width));
            if (cmp) return cmp < 0;
        } else {
            auto ca = pv.coverage_wts.reader(static_cast<size_t>(a.start));
            auto cb = pv.coverage_wts.reader(static_cast<size_t>(b.start));
            for (int64_t j = 0; j < a.width; ++j) {
                const auto l = score_bits(ca.next()), r = score_bits(cb.next());
                if (l != r) return l < r;
                if (pv.count_cols[a.start + j] != pv.count_cols[b.start + j])
                    return pv.count_cols[a.start + j] < pv.count_cols[b.start + j];
            }
        }
        return a.unit < b.unit;
    };

    auto fill_w0 = [&](int32_t u) noexcept -> Width0Rec {
        const int64_t gu = pv.map_unit(u);
        const UnitTerms tm = unit_terms(sub, pv, u);
        return {static_cast<uint8_t>((tm.gdna ? 2u : 0u) | (tm.intergenic ? 1u : 0u)),
                tm.gdna ? score_bits(pv.gdna_log_liks[gu]) : 0u,
                tm.intergenic ? score_bits(pv.intergenic_log_liks[gu]) : 0u, u};
    };
    auto fill_w1 = [&](int32_t u) noexcept -> Width1Rec {
        const int64_t gu = pv.map_unit(u);
        const int64_t x = pv.offsets[gu];
        const UnitTerms tm = unit_terms(sub, pv, u);
        const float ll = ll_packed ? (*ll_packed)[static_cast<size_t>(x)] : (ll_dense ? ll_dense[x] : 0.0f);
        const float cw = pv.coverage_wts[static_cast<size_t>(x)];
        return {pv.t_indices[x],
                score_bits(ll),
                tm.gdna ? score_bits(pv.gdna_log_liks[gu]) : 0u,
                tm.intergenic ? score_bits(pv.intergenic_log_liks[gu]) : 0u,
                score_bits(cw),
                u,
                static_cast<uint8_t>((tm.gdna ? 2u : 0u) | (tm.intergenic ? 1u : 0u)),
                pv.count_cols[x]};
    };
    auto fill_rec = [&](int32_t u) noexcept -> UnitRec {
        const int64_t gu = pv.map_unit(u);
        const int64_t x = pv.offsets[gu];
        const int32_t w = static_cast<int32_t>(pv.offsets[gu + 1] - x);
        const UnitTerms tm = unit_terms(sub, pv, u);
        size_t run_idx = 0;
        uint32_t ll0 = 0;
        if (ll_packed) {
            run_idx = ll_packed->run_index(static_cast<size_t>(x));
            ll0 = score_bits(ll_packed->value_at(run_idx));
        } else if (ll_dense) {
            ll0 = score_bits(ll_dense[x]);
        }
        const uint8_t ones = (cw_packed && cw_packed->all_ones(static_cast<size_t>(x), static_cast<size_t>(w)))
                                 ? 4u
                                 : 0u;
        return {x, run_idx, u, w, pv.t_indices[x], pv.t_indices[x + 1], ll0,
                static_cast<uint8_t>((tm.gdna ? 2u : 0u) | (tm.intergenic ? 1u : 0u) | ones)};
    };

    auto sort_bin_range = [&](size_t b, size_t start, size_t count, ThreadPool* bin_pool) {
        int32_t* dst = order.data() + start;
        if (b == 0) {
            std::vector<Width0Rec> recs(count);
            if (bin_pool) {
                bin_pool->run_parallel([&](int tid) {
                    const size_t t = static_cast<size_t>(tid);
                    const size_t lo = (count / P) * t + std::min(t, count % P);
                    const size_t hi = (count / P) * (t + 1) + std::min(t + 1, count % P);
                    for (size_t i = lo; i < hi; ++i) recs[i] = fill_w0(dst[i]);
                });
                parallel_sort_vec(recs, cmp_w0, bin_pool);
                bin_pool->run_parallel([&](int tid) {
                    const size_t t = static_cast<size_t>(tid);
                    const size_t lo = (count / P) * t + std::min(t, count % P);
                    const size_t hi = (count / P) * (t + 1) + std::min(t + 1, count % P);
                    for (size_t i = lo; i < hi; ++i) dst[i] = recs[i].unit;
                });
            } else {
                for (size_t i = 0; i < count; ++i) recs[i] = fill_w0(dst[i]);
                std::sort(recs.begin(), recs.end(), cmp_w0);
                for (size_t i = 0; i < count; ++i) dst[i] = recs[i].unit;
            }
            return;
        }
        if (b <= slices) {
            std::vector<Width1Rec> recs(count);
            if (bin_pool) {
                bin_pool->run_parallel([&](int tid) {
                    const size_t t = static_cast<size_t>(tid);
                    const size_t lo = (count / P) * t + std::min(t, count % P);
                    const size_t hi = (count / P) * (t + 1) + std::min(t + 1, count % P);
                    for (size_t i = lo; i < hi; ++i) recs[i] = fill_w1(dst[i]);
                });
                parallel_sort_vec(recs, cmp_w1, bin_pool);
                bin_pool->run_parallel([&](int tid) {
                    const size_t t = static_cast<size_t>(tid);
                    const size_t lo = (count / P) * t + std::min(t, count % P);
                    const size_t hi = (count / P) * (t + 1) + std::min(t + 1, count % P);
                    for (size_t i = lo; i < hi; ++i) dst[i] = recs[i].unit;
                });
            } else {
                for (size_t i = 0; i < count; ++i) recs[i] = fill_w1(dst[i]);
                std::sort(recs.begin(), recs.end(), cmp_w1);
                for (size_t i = 0; i < count; ++i) dst[i] = recs[i].unit;
            }
            return;
        }
        std::vector<UnitRec> recs(count);
        if (bin_pool) {
            bin_pool->run_parallel([&](int tid) {
                const size_t t = static_cast<size_t>(tid);
                const size_t lo = (count / P) * t + std::min(t, count % P);
                const size_t hi = (count / P) * (t + 1) + std::min(t + 1, count % P);
                for (size_t i = lo; i < hi; ++i) recs[i] = fill_rec(dst[i]);
            });
            parallel_sort_vec(recs, cmp_rec, bin_pool);
            bin_pool->run_parallel([&](int tid) {
                const size_t t = static_cast<size_t>(tid);
                const size_t lo = (count / P) * t + std::min(t, count % P);
                const size_t hi = (count / P) * (t + 1) + std::min(t + 1, count % P);
                for (size_t i = lo; i < hi; ++i) dst[i] = recs[i].unit;
            });
        } else {
            for (size_t i = 0; i < count; ++i) recs[i] = fill_rec(dst[i]);
            std::sort(recs.begin(), recs.end(), cmp_rec);
            for (size_t i = 0; i < count; ++i) dst[i] = recs[i].unit;
        }
    };

    struct BinTask { size_t count, start, bin; };
    std::vector<BinTask> normal_runs, huge_runs;
    constexpr size_t HUGE_BUCKET = 131072;
    for (size_t b = 0; b < bins; ++b) {
        const size_t lo = bin_start[b], hi = bin_start[b + 1];
        const size_t count = hi - lo;
        if (count == 0) continue;
        if (bucket_ranges) bucket_ranges->emplace_back(lo, count);
        if (count > HUGE_BUCKET) huge_runs.push_back({count, lo, b});
        else if (count > 1) normal_runs.push_back({count, lo, b});
    }

    // Sort huge buckets in parallel across all threads so no single mega-family stalls the tail.
    for (const BinTask& bt : huge_runs) sort_bin_range(bt.bin, bt.start, bt.count, pool);

    // Sort remaining buckets heaviest-first dynamically across workers.
    if (!normal_runs.empty()) {
        std::sort(normal_runs.begin(), normal_runs.end(),
                  [](const BinTask& a, const BinTask& b) { return a.count > b.count; });
        std::atomic<size_t> cursor{0};
        pool->run_parallel([&](int) {
            for (;;) {
                const size_t task = cursor.fetch_add(1, std::memory_order_relaxed);
                if (task >= normal_runs.size()) return;
                const BinTask& bt = normal_runs[task];
                sort_bin_range(bt.bin, bt.start, bt.count, nullptr);
            }
        });
    }
    return order;
}

// A locus's units' candidates read off its partition a unit at a time, as `unit_candidates` gives them. The caller's
// `local_map` holds the locus's transcripts while this lives and is -1 everywhere again when it goes.
class LocusRows {
public:
    LocusRows(const LocusSubProblem& sub, const PartitionView& pv, std::vector<int32_t>& local_map,
              ThreadPool* pool = nullptr)
        : sub_(sub), pv_(pv), local_map_(local_map), order_(canonical_units(sub, pv, pool, &buckets_)) {
        for (int i = 0; i < pv.n_transcripts; ++i) local_map_[static_cast<size_t>(pv.transcript_indices[i])] = i;
    }
    ~LocusRows() {
        for (int i = 0; i < pv_.n_transcripts; ++i) local_map_[static_cast<size_t>(pv_.transcript_indices[i])] = -1;
    }
    LocusRows(const LocusRows&) = delete;
    LocusRows& operator=(const LocusRows&) = delete;

    int64_t n_units() const noexcept { return pv_.n_units; }
    int64_t source(int64_t ui) const noexcept { return order_[static_cast<size_t>(ui)]; }
    const LocusSubProblem& sub() const noexcept { return sub_; }
    const PartitionView& partition() const noexcept { return pv_; }
    const std::vector<int32_t>& local_map() const noexcept { return local_map_; }
    const std::vector<std::pair<size_t, size_t>>& buckets() const noexcept { return buckets_; }
    /// How many candidates unit `ui` has, as `operator()` would give them.
    int count(int64_t ui) const {
        const UnitTerms t = terms(ui);
        return n_transcripts(ui) + (t.gdna ? 1 : 0) + (t.intergenic ? 1 : 0);
    }
    /// Unit `ui`'s candidates into `buf`, in component order; returns how many.
    int operator()(int64_t ui, std::vector<LocalCandidate>& buf) const {
        return unit_candidates(sub_, pv_, source(ui), local_map_, buf);
    }
    /// Unit `ui`'s candidate at position j, of `operator()`'s order, as a local component: read off the partition,
    /// with `n_transcripts` the unit's transcripts and `terms` its `unit_terms`.
    int32_t component(int64_t ui, int j, int n_transcripts, UnitTerms terms) const {
        if (j < n_transcripts)
            return local_map_[static_cast<size_t>(pv_.t_indices[pv_.offsets[pv_.map_unit(source(ui))] + j])];
        return j == n_transcripts && terms.gdna ? sub_.gdna_idx : sub_.ig_idx;
    }
    int n_transcripts(int64_t ui) const {
        const int64_t gi = pv_.map_unit(source(ui));
        return static_cast<int>(pv_.offsets[gi + 1] - pv_.offsets[gi]);
    }
    UnitTerms terms(int64_t ui) const { return unit_terms(sub_, pv_, source(ui)); }

private:
    const LocusSubProblem& sub_;
    const PartitionView& pv_;
    std::vector<int32_t>& local_map_;
    std::vector<std::pair<size_t, size_t>> buckets_;
    std::vector<int32_t> order_;
};

// The per-component arrays: each transcript's global index, unambiguous total, RNA prior weight (empty when the caller
// supplies none; the gDNA component is no recipient and keeps 0) and log effective length. A component's yield enters
// unfloored: a yield of 0 is a component with no start position, which cannot emit, so +inf here is -inf in every
// E-step weight, and a row no component can emit is skipped.
inline void fill_components(LocusSubProblem& sub, const PartitionView& pv, double gdna_eff_len,
                            const double* all_unambig_row_sums, const double* all_t_eff_lens,
                            const double* all_t_rna_prior_weight) {
    const int n_t = sub.n_t, nc = sub.n_components;
    const int32_t* t_arr = pv.transcript_indices;
    const double inf = std::numeric_limits<double>::infinity();
    sub.local_to_global_t.assign(t_arr, t_arr + n_t);
    sub.unambig_totals.assign(static_cast<size_t>(nc), 0.0);
    sub.log_eff_len.assign(static_cast<size_t>(nc), 0.0);
    sub.component_rna_prior_weight.clear();
    if (all_t_rna_prior_weight != nullptr) sub.component_rna_prior_weight.assign(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < n_t; ++i) {
        const size_t t_idx = static_cast<size_t>(t_arr[i]);
        sub.unambig_totals[static_cast<size_t>(i)] = all_unambig_row_sums[t_idx];
        if (all_t_rna_prior_weight != nullptr)
            sub.component_rna_prior_weight[static_cast<size_t>(i)] = all_t_rna_prior_weight[t_idx];
        const double eff_len = all_t_eff_lens[t_idx];
        sub.log_eff_len[static_cast<size_t>(i)] = eff_len > 0.0 ? std::log(eff_len) : inf;
    }
    // gDNA: the locus's capture-contracted effective length (uncontracted off capture), as for the RNA ones.
    sub.log_eff_len[static_cast<size_t>(sub.gdna_idx)] = gdna_eff_len > 0.0 ? std::log(gdna_eff_len) : inf;
}

// Extract one locus's sub-problem from its partition: its components and what its candidates say of it as a whole.
// `all_t_eff_lens` is the EM's capture-contracted effective length per transcript (computed in Python) and
// `gdna_eff_len` the locus's gDNA counterpart. When `allow_intergenic` is false (e.g. intergenic rate 0), no
// intergenic component is created even if units carry finite intergenic log-likelihoods. The candidates themselves
// stay on the partition (`LocusRows`).
inline void extract_locus_sub_problem(LocusSubProblem& sub, const PartitionView& pv, double gdna_eff_len,
                                      const double* all_unambig_row_sums, const double* all_t_eff_lens,
                                      const double* all_t_rna_prior_weight, bool allow_intergenic = true,
                                      ThreadPool* pool = nullptr) {
    const int n_t = pv.n_transcripts;
    bool any_intergenic = false;
    bool has_gdna = false;
    int64_t n_with_cands = 0;

    if (pool && pool->n_threads() > 1 && pv.n_units >= 65536) {
        const int n_threads = pool->n_threads();
        const size_t P = static_cast<size_t>(n_threads);
        std::vector<uint8_t> t_ig(P, 0), t_gdna(P, 0);
        std::vector<int64_t> t_cnt(P, 0);
        pool->run_parallel([&](int tid) {
            const size_t t = static_cast<size_t>(tid);
            const int64_t lo = (pv.n_units / n_threads) * tid +
                               std::min<int64_t>(tid, pv.n_units % n_threads);
            const int64_t hi = (pv.n_units / n_threads) * (tid + 1) +
                               std::min<int64_t>(tid + 1, pv.n_units % n_threads);
            bool lig = false, lgdna = false;
            int64_t lcnt = 0;
            for (int64_t ui = lo; ui < hi; ++ui) {
                const int64_t gu = pv.map_unit(ui);
                const bool g = pv.gdna_excluded[gu] == 0 &&
                               std::isfinite(static_cast<double>(pv.gdna_log_liks[gu]));
                const bool ig = allow_intergenic &&
                                std::isfinite(static_cast<double>(pv.intergenic_log_liks[gu]));
                lig = lig || ig;
                lgdna = lgdna || g;
                if (pv.offsets[gu + 1] > pv.offsets[gu] || g || ig) ++lcnt;
            }
            t_ig[t] = lig ? 1 : 0;
            t_gdna[t] = lgdna ? 1 : 0;
            t_cnt[t] = lcnt;
        });
        for (size_t t = 0; t < P; ++t) {
            any_intergenic = any_intergenic || (t_ig[t] != 0);
            has_gdna = has_gdna || (t_gdna[t] != 0);
            n_with_cands += t_cnt[t];
        }
    } else {
        for (int64_t ui = 0; ui < pv.n_units; ++ui) {
            const int64_t gu = pv.map_unit(ui);
            const bool g = pv.gdna_excluded[gu] == 0 &&
                           std::isfinite(static_cast<double>(pv.gdna_log_liks[gu]));
            const bool ig = allow_intergenic &&
                            std::isfinite(static_cast<double>(pv.intergenic_log_liks[gu]));
            any_intergenic = any_intergenic || ig;
            has_gdna = has_gdna || g;
            if (pv.offsets[gu + 1] > pv.offsets[gu] || g || ig) ++n_with_cands;
        }
    }

    sub.n_t = n_t;
    sub.n_local_units = pv.n_units;
    sub.gdna_idx = n_t;
    sub.ig_idx = any_intergenic ? n_t + 1 : -1;
    sub.n_components = n_t + (any_intergenic ? 2 : 1);
    sub.has_gdna_candidate = has_gdna;
    sub.n_units_with_candidates = n_with_cands;
    fill_components(sub, pv, gdna_eff_len, all_unambig_row_sums, all_t_eff_lens, all_t_rna_prior_weight);
}

// The locus's intergenic term, when a unit has an intergenic place: its component, the library's log rate, and N.
inline IntergenicTerm intergenic_term(const LocusSubProblem& sub, double log_rate) {
    IntergenicTerm ig;
    if (sub.ig_idx < 0) return ig;
    ig.idx = sub.ig_idx;
    ig.log_rate = log_rate;
    double n_all = static_cast<double>(sub.n_units_with_candidates);
    for (int c = 0; c < sub.n_components; ++c) n_all += sub.unambig_totals[static_cast<size_t>(c)];
    ig.n_all = n_all;
    return ig;
}

}  // namespace rigel
