// em_estep.h — the locus EM's equivalence classes and its E-step over them.
//
// The units sharing one candidate component set form an equivalence class, held as dense (n, k) matrices. Units whose
// log-likelihood rows are identical have identical posteriors at every step, so a class holds each distinct row once,
// with the number of units it stands for: every unit and every candidate stays in the likelihood, and the E-step's
// arithmetic shrinks to the distinct rows. A row is held as the scorer's floats, which every step widens exactly. The
// E-step turns the components' log-weights into every row's posterior and adds the weighted posteriors' column sums
// into the components' totals, in an order that is the same at every thread count. A mega-locus runs every step on
// all its threads; the lane kernel computes a row two or four columns at a time, each lane with the scalar code's
// operations in their order, so neither the thread count nor the lane width moves a bit.
#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

#include "constants.h"
#include "em_locus.h"
#include "fast_exp.h"
#include "thread_pool.h"

namespace rigel {

struct EmEquivClass {
    std::vector<int32_t> comp_idx;   // k component indices
    std::vector<float>   ll_flat;    // n*k log-likelihoods (row-major), each distinct row once, as the scorer's floats
    std::vector<double>  row_units;  // n: the units each row stands for
    int64_t n = 0;  // number of distinct rows in this class
    int k = 0;      // number of components per unit
};

// Consecutive units in LocusRows share a candidate set and, within it,
// identical log-likelihoods are adjacent. Only the last row can match.
// Fold coverage directly into the warm counts, before discarding duplicates.
// When `pool` is supplied and `rows.buckets()` holds independent canonical
// buckets, build ECs per bucket in parallel and reduce `warm_counts` per
// component in exact canonical EC order (100% bit-identical across thread counts).
namespace detail {

struct WarmOp {
    int32_t comp;
    int32_t count;  // >= 1: add `val` `count` times in exact serial order
    double val;
};

// A product rounded to a double before it is added to anything. Where the compiler fuses a product into a sum (AArch64,
// a native x86 build), a vote added at once would otherwise keep digits that one waiting in a WarmOp has lost, and the
// answer would depend on the thread count.
inline double rounded(double product) noexcept {
    volatile double stored = product;
    return stored;
}

inline bool same_unit_comp_set(const LocusRows& rows, int64_t u1, int64_t u2) noexcept {
    const PartitionView& pv = rows.partition();
    const LocusSubProblem& sub = rows.sub();
    const int64_t i1 = rows.source(u1), i2 = rows.source(u2);
    const int64_t g1 = pv.map_unit(i1), g2 = pv.map_unit(i2);
    const int64_t s1 = pv.offsets[g1], n1 = pv.offsets[g1 + 1] - s1;
    const int64_t s2 = pv.offsets[g2], n2 = pv.offsets[g2 + 1] - s2;
    if (n1 != n2) return false;
    const UnitTerms t1 = unit_terms(sub, pv, i1), t2 = unit_terms(sub, pv, i2);
    if (t1.gdna != t2.gdna || t1.intergenic != t2.intergenic) return false;
    return n1 == 0 || std::equal(pv.t_indices + s1, pv.t_indices + s1 + n1, pv.t_indices + s2);
}

inline void build_ec_slice(const LocusRows& rows, int64_t lo, int64_t hi, int ig_idx,
                           std::vector<EmEquivClass>& result,
                           std::vector<std::vector<WarmOp>>* stripe_warms,
                           size_t block_size, size_t n_stripes,
                           std::vector<double>* direct_warm) {
    const PartitionView& pv = rows.partition();
    const LocusSubProblem& sub = rows.sub();
    const int32_t* lmap = rows.local_map().data();

    std::vector<int32_t> key;
    std::vector<float> ll;
    std::vector<float> cov;

    // Coalesce consecutive uniform-coverage units within the current EC before emitting
    // one WarmOp per component into its owner stripe (bit-identical serial addition order).
    int32_t pending_unif = 0;
    double pending_scale = 0.0;
    int pending_k_non_ig = 0;
    const auto flush_uniform = [&]() {
        if (pending_unif <= 0 || !stripe_warms || result.empty()) return;
        const int32_t* prev_cidx = result.back().comp_idx.data();
        for (int j = 0; j < pending_k_non_ig; ++j) {
            const int32_t c = prev_cidx[j];
            const size_t owner = std::min<size_t>(n_stripes - 1, static_cast<size_t>(c) / block_size);
            (*stripe_warms)[owner].push_back({c, pending_unif, pending_scale});
        }
        pending_unif = 0;
    };

    for (int64_t u = lo; u < hi; ++u) {
        const int64_t ui = rows.source(u);
        const int64_t gu = pv.map_unit(ui);
        const int64_t p_start = pv.offsets[gu], p_end = pv.offsets[gu + 1];
        const int n_tx = static_cast<int>(p_end - p_start);
        const UnitTerms terms = unit_terms(sub, pv, ui);
        const int k = n_tx + (terms.gdna ? 1 : 0) + (terms.intergenic ? 1 : 0);
        if (k == 0) continue;

        bool same_ec = !result.empty() && result.back().k == k;
        if (same_ec) {
            const int32_t* prev = result.back().comp_idx.data();
            for (int j = 0; j < n_tx; ++j) {
                if (lmap[static_cast<size_t>(pv.t_indices[p_start + j])] != prev[j]) {
                    same_ec = false;
                    break;
                }
            }
            if (same_ec) {
                int pos = n_tx;
                if (terms.gdna && prev[pos++] != sub.gdna_idx) same_ec = false;
                if (same_ec && terms.intergenic && prev[pos] != sub.ig_idx) same_ec = false;
            }
        }
        if (!same_ec) {
            flush_uniform();
            key.resize(static_cast<size_t>(k));
            int pos = 0;
            for (int j = 0; j < n_tx; ++j)
                key[static_cast<size_t>(pos++)] = lmap[static_cast<size_t>(pv.t_indices[p_start + j])];
            if (terms.gdna) key[static_cast<size_t>(pos++)] = sub.gdna_idx;
            if (terms.intergenic) key[static_cast<size_t>(pos++)] = sub.ig_idx;
            result.emplace_back();
            result.back().comp_idx = key;
            result.back().k = k;
        }

        auto& ec = result.back();
        ll.resize(static_cast<size_t>(k));
        {
            auto likelihood = pv.log_liks->reader(static_cast<size_t>(p_start));
            int pos = 0;
            for (int j = 0; j < n_tx; ++j) ll[static_cast<size_t>(pos++)] = likelihood.next();
            if (terms.gdna) ll[static_cast<size_t>(pos++)] = pv.gdna_log_liks[gu];
            if (terms.intergenic) ll[static_cast<size_t>(pos++)] = pv.intergenic_log_liks[gu];
        }
        if (ec.n > 0 && std::memcmp(ec.ll_flat.data() + ec.ll_flat.size() - ll.size(), ll.data(),
                                    sizeof(float) * ll.size()) == 0) {
            ec.row_units.back() += 1.0;
        } else {
            ec.ll_flat.insert(ec.ll_flat.end(), ll.begin(), ll.end());
            ec.row_units.push_back(1.0);
            ++ec.n;
        }

        // Fold coverage weights into warm_counts (or per-component stripe WarmOps).
        const int32_t* cidx = ec.comp_idx.data();
        const int k_non_ig = (k > 0 && cidx[k - 1] == ig_idx) ? k - 1 : k;
        if (k_non_ig == 0) continue;

        const bool cov_ones = (n_tx == 0) ||
                              pv.coverage_wts->all_ones(static_cast<size_t>(p_start), static_cast<size_t>(n_tx));
        if (cov_ones) {
            const double scale = 1.0 / static_cast<double>(k_non_ig);
            if (direct_warm) {
                double* w = direct_warm->data();
                for (int j = 0; j < k_non_ig; ++j) w[static_cast<size_t>(cidx[j])] += scale;
            } else {
                if (pending_unif == std::numeric_limits<int32_t>::max()) flush_uniform();
                pending_scale = scale;
                pending_k_non_ig = k_non_ig;
                ++pending_unif;
            }
        } else {
            cov.resize(static_cast<size_t>(k_non_ig));
            auto coverage = pv.coverage_wts->reader(static_cast<size_t>(p_start));
            double total = 0.0;
            const int n_read = std::min(n_tx, k_non_ig);
            for (int j = 0; j < n_read; ++j) {
                const float c = coverage.next();
                cov[static_cast<size_t>(j)] = c;
                total += c;
            }
            for (int j = n_read; j < k_non_ig; ++j) {
                cov[static_cast<size_t>(j)] = 1.0f;
                total += 1.0f;
            }
            if (total > 0.0) {
                const double scale = 1.0 / total;
                if (direct_warm) {
                    double* w = direct_warm->data();
                    for (int j = 0; j < k_non_ig; ++j)
                        w[static_cast<size_t>(cidx[j])] += rounded(cov[static_cast<size_t>(j)] * scale);
                } else {
                    flush_uniform();
                    for (int j = 0; j < k_non_ig; ++j) {
                        const int32_t c = cidx[j];
                        const size_t owner = std::min<size_t>(n_stripes - 1, static_cast<size_t>(c) / block_size);
                        (*stripe_warms)[owner].push_back({c, 1, static_cast<double>(cov[static_cast<size_t>(j)]) * scale});
                    }
                }
            }
        }
    }
    flush_uniform();
}

}  // namespace detail

inline std::vector<EmEquivClass> build_equiv_classes(const LocusRows& rows, int ig_idx,
                                                     std::vector<double>& warm_counts,
                                                     ThreadPool* pool = nullptr) {
    const auto& buckets = rows.buckets();
    if (!pool || pool->n_threads() <= 1 || buckets.empty()) {
        std::vector<EmEquivClass> result;
        detail::build_ec_slice(rows, 0, rows.n_units(), ig_idx, result, nullptr, 1, 1, &warm_counts);
        return result;
    }

    // Build EC-aligned slices covering [0, n_units) in exact canonical order, coalescing tiny
    // buckets and splitting large ones at EC boundaries so every wave stays bounded in RAM.
    const int n_threads = pool->n_threads();
    const size_t P = static_cast<size_t>(n_threads);
    struct Slice { int64_t lo, hi; };
    std::vector<Slice> slices;
    int64_t cur_lo = -1, cur_hi = -1;
    auto flush_cur = [&]() {
        if (cur_lo >= 0) {
            slices.push_back({cur_lo, cur_hi});
            cur_lo = cur_hi = -1;
        }
    };
    for (const auto& [start, count] : buckets) {
        const int64_t b_lo = static_cast<int64_t>(start);
        const int64_t b_hi = b_lo + static_cast<int64_t>(count);
        if (static_cast<int64_t>(count) <= ROWS_PER_TASK) {
            if (cur_lo < 0) {
                cur_lo = b_lo;
                cur_hi = b_hi;
            } else if (cur_hi == b_lo && (b_hi - cur_lo) <= ROWS_PER_TASK) {
                cur_hi = b_hi;
            } else {
                flush_cur();
                cur_lo = b_lo;
                cur_hi = b_hi;
            }
            continue;
        }
        flush_cur();
        int64_t pos = b_lo;
        while (pos < b_hi) {
            int64_t next = std::min(b_hi, pos + ROWS_PER_TASK);
            while (next < b_hi && detail::same_unit_comp_set(rows, next - 1, next)) ++next;
            slices.push_back({pos, next});
            pos = next;
        }
    }
    flush_cur();

    // Consecutive slices go in waves of two a thread. A wave's warm votes are added to `warm_counts` in canonical
    // slice order, each thread its own stripe of the components, and the next wave reuses their buffers: what waits in
    // memory is a wave's votes, however deep the locus.
    const size_t n_slices = slices.size();
    const size_t W = std::min<size_t>(n_slices, 2 * P);
    const size_t n_comp = warm_counts.size();
    const size_t block_size = std::max<size_t>(1, (n_comp + P - 1) / P);

    std::vector<std::vector<EmEquivClass>> wave_ecs(W);
    std::vector<std::vector<std::vector<detail::WarmOp>>> wave_warms(
        W, std::vector<std::vector<detail::WarmOp>>(P));
    FastBarrier barrier(n_threads);
    std::vector<EmEquivClass> result;

    for (size_t base = 0; base < n_slices; base += W) {
        const size_t m = std::min(W, n_slices - base);
        std::atomic<size_t> cursor{0};
        run_two_phases(*pool, barrier, [&](int) {
            for (;;) {
                const size_t s = cursor.fetch_add(1, std::memory_order_relaxed);
                if (s >= m) break;
                detail::build_ec_slice(rows, slices[base + s].lo, slices[base + s].hi, ig_idx,
                                       wave_ecs[s], &wave_warms[s], block_size, P, nullptr);
            }
        }, [&](int tid) {
            const size_t t = static_cast<size_t>(tid);
            if (n_comp > 0) {
                double* w_out = warm_counts.data();
                for (size_t s = 0; s < m; ++s) {
                    auto& ops = wave_warms[s][t];
                    for (const detail::WarmOp& op : ops) {
                        double acc = w_out[static_cast<size_t>(op.comp)];
                        if (op.count == 1) {
                            acc += op.val;
                        } else {
                            const double d = op.val;
                            for (int32_t r = 0; r < op.count; ++r) acc += d;
                        }
                        w_out[static_cast<size_t>(op.comp)] = acc;
                    }
                    ops.clear();
                }
            }
        });
        for (size_t s = 0; s < m; ++s) {
            for (auto& ec : wave_ecs[s]) result.push_back(std::move(ec));
            wave_ecs[s].clear();
        }
    }

    return result;
}

// row[j] ← exp(row[j] − max_val) for j < k, and their sum. A whole NEON block below fast_exp's cutoff is written as
// zeros without evaluating it.
inline double exp_shifted_sum(double* row, int k, double max_val) {
    double row_sum = 0.0;
    int j = 0;
#if RIGEL_HAS_NEON
    {
        float64x2_t sum_v = vdupq_n_f64(0.0);
        const float64x2_t max_v = vdupq_n_f64(max_val);
        const float64x2_t cutoff_v = vdupq_n_f64(rigel::detail::EXP_CUTOFF);
        const float64x2_t zero_v = vdupq_n_f64(0.0);
        const int neon_end = k - 1;
        for (; j < neon_end; j += 2) {
            float64x2_t v = vld1q_f64(row + j);
            v = vsubq_f64(v, max_v);
            uint64x2_t mask = vcltq_f64(v, cutoff_v);
            if (vgetq_lane_u64(mask, 0) & vgetq_lane_u64(mask, 1)) {
                vst1q_f64(row + j, zero_v);
                continue;
            }
            v = rigel::fast_exp_neon(v);
            vst1q_f64(row + j, v);
            sum_v = vaddq_f64(sum_v, v);
        }
        row_sum = vgetq_lane_f64(sum_v, 0) + vgetq_lane_f64(sum_v, 1);
    }
#endif
    for (; j < k; ++j) {
        double e = rigel::fast_exp_scalar(row[j] - max_val);
        row[j] = e;
        row_sum += e;
    }
    return row_sum;
}

#if !RIGEL_HAS_NEON
// The row's arithmetic W lanes at a time. Each lane does fast_exp_scalar's and the Kahan step's operations in their
// order, and the row's maximum is exact in any order, so a lane's bits are the scalar code's at either width; only the
// row's sum is added one column at a time, as exp_shifted_sum adds it. The portable build enables no FMA at either
// width (AVX2's target does not imply it), so the module's contraction flag fuses nothing; a native build on an FMA
// processor may fuse, and its lanes then need not hold the scalar code's bits. Two lanes are the portable build's
// SSE2; four are AVX2's, chosen at run time.
namespace estep_lanes {
template <int W> struct Lanes;
template <> struct Lanes<2> {
    typedef double   d __attribute__((vector_size(16)));
    typedef int64_t  l __attribute__((vector_size(16)));
    typedef uint64_t u __attribute__((vector_size(16)));
    typedef float    f __attribute__((vector_size(8)));
};
template <> struct Lanes<4> {
    typedef double   d __attribute__((vector_size(32)));
    typedef int64_t  l __attribute__((vector_size(32)));
    typedef uint64_t u __attribute__((vector_size(32)));
    typedef float    f __attribute__((vector_size(16)));
};

#define RIGEL_LANES_INLINE inline __attribute__((always_inline))

template <int W>
struct Ops {
    using d = typename Lanes<W>::d;
    using l = typename Lanes<W>::l;
    using u = typename Lanes<W>::u;
    using f = typename Lanes<W>::f;
    static RIGEL_LANES_INLINE d load(const double* p) { d v; std::memcpy(&v, p, sizeof v); return v; }
    static RIGEL_LANES_INLINE d load(const float* p) {
        f v;
        std::memcpy(&v, p, sizeof v);
        return __builtin_convertvector(v, d);
    }
    static RIGEL_LANES_INLINE void store(double* p, d v) { std::memcpy(p, &v, sizeof v); }
    static RIGEL_LANES_INLINE d splat(double x) { return d{} + x; }
    static RIGEL_LANES_INLINE bool all(l mask) {
        bool every = true;
        for (int lane = 0; lane < W; ++lane) every = every && mask[lane] != 0;
        return every;
    }

    // fast_exp_scalar on W lanes: out-of-range and NaN lanes are computed at 0.0 and restored as 0 / +inf / NaN
    static RIGEL_LANES_INLINE d fast_exp(d x) {
        const d cutoff = splat(detail::EXP_CUTOFF);
        const d max_x = splat(detail::EXP_MAX);
        const l under = x < cutoff;
        const l over = x > max_x;
        const l in_range = (x >= cutoff) & (x <= max_x);
        const d xc = in_range ? x : splat(0.0);
        const d t = xc * splat(detail::EXP_LOG2E);
        const d bias = splat(detail::EXP_ROUND_BIAS);
        const d n_biased = t + bias;
        const d n = n_biased - bias;
        d r = xc - n * splat(detail::EXP_LN2_HI);
        r = r - n * splat(detail::EXP_LN2_LO);
        d p = splat(detail::C11);
        p = p * r + splat(detail::C10);
        p = p * r + splat(detail::C9);
        p = p * r + splat(detail::C8);
        p = p * r + splat(detail::C7);
        p = p * r + splat(detail::C6);
        p = p * r + splat(detail::C5);
        p = p * r + splat(detail::C4);
        p = p * r + splat(detail::C3);
        p = p * r + splat(detail::C2);
        p = p * r + splat(1.0);
        p = p * r + splat(1.0);
        // 2^n: n_biased = n + 1.5·2^52 holds n in its low bits; unsigned shift avoids signed-left-shift UB
        const u scale = (u)n_biased << 52;
        d res = (d)((u)p + scale);
        res = in_range ? res : x;
        res = over ? splat(std::numeric_limits<double>::infinity()) : res;
        return under ? splat(0.0) : res;
    }
};
}  // namespace estep_lanes
#endif

// One thread's E-step scratch, sized to the widest class: a group of rows, the class's weights, and its columns'
// Kahan sums.
struct EStepScratch {
    std::vector<double> row, weight, sum, carry;
    explicit EStepScratch(int k_max = 0)
        : row(static_cast<size_t>(k_max) * static_cast<size_t>(ESTEP_ROW_GROUP)),
          weight(static_cast<size_t>(k_max)),
          sum(weight.size()), carry(weight.size()) {}
};

// For every row of one equivalence class: the posteriors from log_weights, normalised by log-sum-exp, times the units
// the row stands for, with the k column sums Kahan-summed (O(eps) error rather than O(n·eps)) in row order into
// col_sums. Thread-safe: the class is read-only, and the scratch and col_sums are the caller's own. A row no component
// can emit (every weight -inf) is outside the model and skipped. W lanes at a time: W = 1 is the scalar code (NEON's
// own on AArch64); the lane kernel takes ESTEP_ROW_GROUP rows at a time, each row's sum still added in column order
// and the rows' Kahan steps in row order.
template <int W>
#if !RIGEL_HAS_NEON
inline __attribute__((always_inline))
#else
inline
#endif
void em_step_rows(const EmEquivClass& ec, const double* log_weights, double* col_sums, EStepScratch& scratch,
                  double* out_lse = nullptr, double* out_emitted = nullptr) {
    static_assert(W == 1 || !RIGEL_HAS_NEON, "NEON builds run the E-step's NEON code, at W = 1");
    const int k = ec.k;
    if (out_lse) *out_lse = 0.0;
    if (out_emitted) *out_emitted = 0.0;
    if (k <= 0) return;
    if (ec.n <= 0) {
        std::fill(col_sums, col_sums + k, 0.0);
        return;
    }
    const size_t stride = static_cast<size_t>(k);
    const float* ll = ec.ll_flat.data();
    const int32_t* cidx = ec.comp_idx.data();
    double* w = scratch.weight.data();
    const bool track_lse = out_lse != nullptr;
    double lse_sum = 0.0, lse_carry = 0.0, emitted_sum = 0.0;
    const auto add_lse = [&](double units, double mx, double rsum) {
        if (!track_lse) return;
        const double ly = units * (mx + std::log(rsum)) - lse_carry;
        const double lt = lse_sum + ly;
        lse_carry = (lt - lse_sum) - ly;
        lse_sum = lt;
        emitted_sum += units;
    };
#if !RIGEL_HAS_NEON
    if constexpr (W > 1) {
        if (ec.n == 1) {
            for (int j = 0; j < k; ++j) w[j] = log_weights[cidx[j]];
            using V = estep_lanes::Ops<W>;
            const int kw = k - k % W;
            double* row = scratch.row.data();
            double mx = NEG_INF;
            int j = 0;
            if (kw > 0) {
                typename V::d m = V::splat(NEG_INF);
                for (; j < kw; j += W) {
                    const typename V::d v = V::load(ll + j) + V::load(w + j);
                    V::store(row + j, v);
                    m = v > m ? v : m;
                }
                for (int lane = 0; lane < W; ++lane) mx = std::max(mx, m[lane]);
            }
            for (; j < k; ++j) {
                const double val = static_cast<double>(ll[j]) + w[j];
                row[j] = val;
                if (val > mx) mx = val;
            }
            if (!std::isfinite(mx)) {
                std::fill(col_sums, col_sums + k, 0.0);
                return;
            }
            for (j = 0; j < kw; j += W) {
                const typename V::d x = V::load(row + j) - V::splat(mx);
                if (V::all(x < V::splat(detail::EXP_CUTOFF))) V::store(row + j, V::splat(0.0));
                else V::store(row + j, V::fast_exp(x));
            }
            for (; j < k; ++j) row[j] = fast_exp_scalar(row[j] - mx);
            double rsum = 0.0;
            for (j = 0; j < k; ++j) rsum += row[j];
            if (rsum > 0.0 && std::isfinite(rsum)) {
                const double units = ec.row_units[0];
                add_lse(units, mx, rsum);
                const double scale = units / rsum;
                j = 0;
                for (; j < kw; j += W) V::store(col_sums + j, V::load(row + j) * V::splat(scale));
                for (; j < k; ++j) col_sums[j] = row[j] * scale;
            } else {
                std::fill(col_sums, col_sums + k, 0.0);
            }
            if (out_lse) *out_lse = lse_sum;
            if (out_emitted) *out_emitted = emitted_sum;
            return;
        }
    }
#endif
    double* sum = scratch.sum.data();
    double* carry = scratch.carry.data();
    for (int j = 0; j < k; ++j) {
        w[j] = log_weights[cidx[j]];
        sum[j] = 0.0;
        carry[j] = 0.0;
    }
    // row i's Kahan step into every column
    const auto kahan = [&](const double* row, double scale) {
        int j = 0;
#if !RIGEL_HAS_NEON
        if constexpr (W > 1) {
            using V = estep_lanes::Ops<W>;
            const int k_vec = k - (k % W);
            for (; j < k_vec; j += W) {
                const typename V::d s = V::load(sum + j);
                const typename V::d y = V::load(row + j) * V::splat(scale) - V::load(carry + j);
                const typename V::d t = s + y;
                V::store(carry + j, (t - s) - y);
                V::store(sum + j, t);
            }
        }
#endif
        for (; j < k; ++j) {
            const double y = row[j] * scale - carry[j];
            const double t = sum[j] + y;
            carry[j] = (t - sum[j]) - y;
            sum[j] = t;
        }
    };
    if constexpr (W == 1) {
        double* row = scratch.row.data();
        for (int64_t i = 0; i < ec.n; ++i, ll += stride) {
            double max_val = NEG_INF;
            for (int j = 0; j < k; ++j) {
                const double val = static_cast<double>(ll[j]) + w[j];
                row[j] = val;
                if (val > max_val) max_val = val;
            }
            if (!std::isfinite(max_val)) continue;
            const double row_sum = exp_shifted_sum(row, k, max_val);
            if (row_sum > 0.0 && std::isfinite(row_sum)) {
                const double units = ec.row_units[static_cast<size_t>(i)];
                add_lse(units, max_val, row_sum);
                kahan(row, units / row_sum);
            }
        }
    } else {
#if !RIGEL_HAS_NEON
        using V = estep_lanes::Ops<W>;
        constexpr int R = ESTEP_ROW_GROUP;
        const int kw = k - k % W;
        double* rows[R];
        for (int r = 0; r < R; ++r) rows[r] = scratch.row.data() + static_cast<size_t>(r) * stride;
        for (int64_t i0 = 0; i0 < ec.n; i0 += R) {
            const int nr = static_cast<int>(std::min<int64_t>(R, ec.n - i0));
            double max_val[R];
            for (int r = 0; r < nr; ++r) {
                const float* lr = ll + static_cast<size_t>(i0 + r) * stride;
                double* row = rows[r];
                double mx = NEG_INF;
                int j = 0;
                if (kw > 0) {
                    typename V::d m = V::splat(NEG_INF);
                    for (; j < kw; j += W) {
                        const typename V::d v = V::load(lr + j) + V::load(w + j);
                        V::store(row + j, v);
                        m = v > m ? v : m;
                    }
                    for (int lane = 0; lane < W; ++lane) mx = std::max(mx, m[lane]);
                }
                for (; j < k; ++j) {
                    const double val = static_cast<double>(lr[j]) + w[j];
                    row[j] = val;
                    if (val > mx) mx = val;
                }
                max_val[r] = mx;
                if (!std::isfinite(mx)) continue;
                // the exponentials W at a time; a block wholly below the cutoff is zeros, as fast_exp gives it
                for (j = 0; j < kw; j += W) {
                    const typename V::d x = V::load(row + j) - V::splat(mx);
                    if (V::all(x < V::splat(detail::EXP_CUTOFF))) V::store(row + j, V::splat(0.0));
                    else V::store(row + j, V::fast_exp(x));
                }
                for (; j < k; ++j) row[j] = fast_exp_scalar(row[j] - mx);
            }
            // the group's sums side by side, each in column order as exp_shifted_sum adds it
            double row_sum[R] = {};
            if (nr == R) {
                for (int j = 0; j < k; ++j)
                    for (int r = 0; r < R; ++r) row_sum[r] += rows[r][j];
            } else {
                for (int r = 0; r < nr; ++r) {
                    if (!std::isfinite(max_val[r])) continue;
                    double s = 0.0;
                    const double* rp = rows[r];
                    for (int j = 0; j < k; ++j) s += rp[j];
                    row_sum[r] = s;
                }
            }
            for (int r = 0; r < nr; ++r) {
                if (!std::isfinite(max_val[r])) continue;
                if (row_sum[r] > 0.0 && std::isfinite(row_sum[r])) {
                    const double units = ec.row_units[static_cast<size_t>(i0 + r)];
                    add_lse(units, max_val[r], row_sum[r]);
                    kahan(rows[r], units / row_sum[r]);
                }
            }
        }
#endif
    }
    for (int j = 0; j < k; ++j) col_sums[j] = sum[j];
    if (out_lse) *out_lse = lse_sum;
    if (out_emitted) *out_emitted = emitted_sum;
}

#if !RIGEL_HAS_NEON && defined(__x86_64__) && !defined(__AVX2__)
// AVX2's four lanes where the processor has them (a portable build is compiled for SSE2's two): the same arithmetic,
// so the same bits.
__attribute__((target("avx2"))) inline void em_step_rows_avx2(const EmEquivClass& ec, const double* log_weights,
                                                              double* col_sums, EStepScratch& scratch,
                                                              double* out_lse = nullptr, double* out_emitted = nullptr) {
    em_step_rows<4>(ec, log_weights, col_sums, scratch, out_lse, out_emitted);
}
inline bool estep_has_avx2() {
    static const bool has = __builtin_cpu_supports("avx2");
    return has;
}
#endif

// One class's column sums at the widest lanes the processor has.
inline void em_step_kernel(const EmEquivClass& ec, const double* log_weights, double* col_sums,
                           EStepScratch& scratch, double* out_lse = nullptr, double* out_emitted = nullptr) {
#if RIGEL_HAS_NEON
    em_step_rows<1>(ec, log_weights, col_sums, scratch, out_lse, out_emitted);
#elif defined(__AVX2__)
    em_step_rows<4>(ec, log_weights, col_sums, scratch, out_lse, out_emitted);
#elif defined(__x86_64__)
    if (estep_has_avx2()) em_step_rows_avx2(ec, log_weights, col_sums, scratch, out_lse, out_emitted);
    else em_step_rows<2>(ec, log_weights, col_sums, scratch, out_lse, out_emitted);
#else
    em_step_rows<2>(ec, log_weights, col_sums, scratch, out_lse, out_emitted);
#endif
}

// The E-step: per-class column sums, added in class order. Each equivalence class writes its column sums to its own
// slot, and the slots are added into em_totals in class order, so the totals are bit-identical for any thread count.
// A class is never split across threads, since a split would re-associate its row sums. Threaded, the classes are dealt
// to the threads, then each thread adds a range of components' slots, each component's in class order. Built once per
// locus, reused by every step, and built again when the dead components' columns go (`drop_dead`).
class EStep {
public:
    // pool: the locus's threads, or nullptr to run on the caller's thread alone.
    EStep(std::vector<EmEquivClass>& ec_data, ThreadPool* pool)
        : ec_data_(ec_data), pool_(pool), barrier_(pool ? pool->n_threads() : 1)
    {
        index_classes();
    }

    // Takes the columns of the components marked in `dead` out of every class. Such a component's weight is -inf at
    // this step and every later one, so its column holds a posterior of exactly 0 in every row: the rows' sums, their
    // log-sum-exps and the other columns' sums stay what they were, and later steps no longer compute it. A class left
    // without a component is one that nothing can emit, and it holds no row.
    void drop_dead(const std::vector<uint8_t>& dead) {
        std::atomic<bool> dropped{false};
        const auto keep_live = [&](size_t i) {
            EmEquivClass& ec = ec_data_[i];
            const size_t k = static_cast<size_t>(ec.k);
            const auto is_dead = [&](int32_t c) { return dead[static_cast<size_t>(c)] != 0; };
            if (std::none_of(ec.comp_idx.begin(), ec.comp_idx.end(), is_dead)) return;
            dropped.store(true, std::memory_order_relaxed);
            std::vector<size_t> live;
            for (size_t j = 0; j < k; ++j)
                if (!is_dead(ec.comp_idx[j])) live.push_back(j);
            const size_t rows = live.empty() ? 0 : static_cast<size_t>(ec.n);
            float* to = ec.ll_flat.data();
            for (size_t r = 0; r < rows; ++r) {
                const float* row = ec.ll_flat.data() + r * k;  // never behind `to`
                for (size_t j : live) *to++ = row[j];
            }
            ec.ll_flat.resize(rows * live.size());
            ec.row_units.resize(rows);
            for (size_t j = 0; j < live.size(); ++j) ec.comp_idx[j] = ec.comp_idx[live[j]];
            ec.comp_idx.resize(live.size());
            ec.n = static_cast<int64_t>(rows);
            ec.k = static_cast<int>(live.size());
        };
        if (pool_) {
            pool_->run_parallel([&](int tid) {
                const size_t t = static_cast<size_t>(tid);
                for (size_t c = thread_start_[t]; c < thread_start_[t + 1]; ++c) keep_live(thread_classes_[c]);
            });
        } else {
            for (size_t i = 0; i < ec_data_.size(); ++i) keep_live(i);
        }
        if (dropped.load(std::memory_order_relaxed)) index_classes();
    }

    // Adds the posteriors' column sums into em_totals [n_components], zeroed by the caller.
    // When compute_lse is true, also returns the exact canonical-order log-sum-exp total across all
    // equivalence classes (and writes emitted unit count to out_emitted if non-null), bit-identical
    // across thread counts.
    double run(const double* log_weights, double* em_totals, bool compute_lse = false,
               double* out_emitted = nullptr) {
        const size_t n_ec = ec_data_.size();
        auto run_class = [&](size_t i, int tid) {
            em_step_kernel(ec_data_[i], log_weights, sums_.data() + slot_[i], scratch_[static_cast<size_t>(tid)],
                           compute_lse ? &class_lse_[i] : nullptr,
                           compute_lse ? &class_emitted_[i] : nullptr);
        };
        auto add_class = [&](size_t i) {
            const int32_t* cidx = ec_data_[i].comp_idx.data();
            const double* s = sums_.data() + slot_[i];
            for (int j = 0; j < ec_data_[i].k; ++j) em_totals[cidx[j]] += s[j];
        };
        if (pool_) {
            // Single ThreadPool launch: Phase 1 computes per-class column sums, FastBarrier
            // synchronizes workers without OS futex wakeups, Phase 2 reduces per-component totals
            // in exact ascending class order (100% bit-identical to serial add_class).
            pool_->run_parallel([&](int tid) {
                const size_t t = static_cast<size_t>(tid);
                for (size_t c = thread_start_[t]; c < thread_start_[t + 1]; ++c)
                    run_class(thread_classes_[c], tid);
                barrier_.arrive_and_wait();
                for (int c = comp_start_[t]; c < comp_start_[t + 1]; ++c) {
                    const size_t c_idx = static_cast<size_t>(c);
                    double total = em_totals[c];
                    for (int64_t i = comp_offsets_[c_idx]; i < comp_offsets_[c_idx + 1]; ++i)
                        total += sums_[static_cast<size_t>(comp_slots_[static_cast<size_t>(i)])];
                    em_totals[c] = total;
                }
            });
        } else {
            // The same additions in the same order, each class's while its slot is still in cache.
            for (size_t i = 0; i < n_ec; ++i) {
                run_class(i, 0);
                add_class(i);
            }
        }
        if (!compute_lse) {
            if (out_emitted) *out_emitted = 0.0;
            return 0.0;
        }
        double total_lse = 0.0, lse_carry = 0.0, total_emitted = 0.0;
        for (size_t i = 0; i < n_ec; ++i) {
            const double ly = class_lse_[i] - lse_carry;
            const double lt = total_lse + ly;
            lse_carry = (lt - total_lse) - ly;
            total_lse = lt;
            total_emitted += class_emitted_[i];
        }
        if (out_emitted) *out_emitted = total_emitted;
        return total_lse;
    }

private:
    // Each class's slots, the scratch for the widest and, threaded, which thread takes what.
    void index_classes() {
        const size_t n_ec = ec_data_.size();
        slot_.assign(n_ec + 1, 0);
        for (size_t i = 0; i < n_ec; ++i) slot_[i + 1] = slot_[i] + static_cast<size_t>(ec_data_[i].k);
        sums_.resize(slot_[n_ec]);
        class_lse_.assign(n_ec, 0.0);
        class_emitted_.assign(n_ec, 0.0);
        int k_max = 0;
        for (const auto& ec : ec_data_) k_max = std::max(k_max, ec.k);
        scratch_.assign(static_cast<size_t>(pool_ ? pool_->n_threads() : 1), EStepScratch(k_max));
        if (pool_) {
            deal_classes();
            index_components();
        }
    }

    // The classes dealt heaviest first, each to the thread with the least work so far.
    void deal_classes() {
        const size_t n_ec = ec_data_.size();
        auto work = [&](size_t i) { return ec_data_[i].n * static_cast<int64_t>(ec_data_[i].k); };
        std::vector<size_t> order(n_ec);
        std::iota(order.begin(), order.end(), static_cast<size_t>(0));
        std::sort(order.begin(), order.end(),
                  [&](size_t a, size_t b) { return work(a) != work(b) ? work(a) > work(b) : a < b; });
        const int n_threads = pool_->n_threads();
        std::vector<int64_t> load(static_cast<size_t>(n_threads), 0);
        std::vector<std::vector<size_t>> dealt(static_cast<size_t>(n_threads));
        for (size_t i : order) {
            const size_t t = static_cast<size_t>(std::min_element(load.begin(), load.end()) - load.begin());
            dealt[t].push_back(i);
            load[t] += work(i);
        }
        thread_start_.assign(static_cast<size_t>(n_threads) + 1, 0);
        thread_classes_.clear();
        for (size_t t = 0; t < static_cast<size_t>(n_threads); ++t) {
            thread_start_[t + 1] = thread_start_[t] + dealt[t].size();
            thread_classes_.insert(thread_classes_.end(), dealt[t].begin(), dealt[t].end());
        }
    }

    // Each component's slots in sums_, in class order (CSR), and each thread's range of components, about an equal
    // share of the slots.
    void index_components() {
        int n_comp = 0;
        for (const auto& ec : ec_data_)
            for (int32_t c : ec.comp_idx) n_comp = std::max(n_comp, c + 1);
        comp_offsets_.assign(static_cast<size_t>(n_comp) + 1, 0);
        for (const auto& ec : ec_data_)
            for (int32_t c : ec.comp_idx) ++comp_offsets_[static_cast<size_t>(c) + 1];
        for (int c = 0; c < n_comp; ++c)
            comp_offsets_[static_cast<size_t>(c) + 1] += comp_offsets_[static_cast<size_t>(c)];
        comp_slots_.resize(static_cast<size_t>(comp_offsets_[static_cast<size_t>(n_comp)]));
        std::vector<int64_t> at(comp_offsets_.begin(), comp_offsets_.end() - 1);
        for (size_t i = 0; i < ec_data_.size(); ++i)
            for (int j = 0; j < ec_data_[i].k; ++j)
                comp_slots_[static_cast<size_t>(
                    at[static_cast<size_t>(ec_data_[i].comp_idx[static_cast<size_t>(j)])]++)] =
                    static_cast<int64_t>(slot_[i]) + static_cast<int64_t>(j);
        const int n_threads = pool_->n_threads();
        const int64_t total = comp_offsets_[static_cast<size_t>(n_comp)];
        comp_start_.assign(static_cast<size_t>(n_threads) + 1, n_comp);
        comp_start_[0] = 0;
        for (int t = 1; t < n_threads; ++t) {
            const int64_t share = (total / n_threads) * t + (total % n_threads) * static_cast<int64_t>(t) / n_threads;
            comp_start_[static_cast<size_t>(t)] = static_cast<int>(
                std::lower_bound(comp_offsets_.begin(), comp_offsets_.end(), share) - comp_offsets_.begin());
        }
    }

    std::vector<EmEquivClass>& ec_data_;
    ThreadPool* pool_;
    FastBarrier barrier_;
    // threaded only: each component's slots (CSR), and thread t's components [comp_start_[t], comp_start_[t + 1])
    std::vector<int64_t> comp_offsets_, comp_slots_;
    std::vector<int> comp_start_;
    std::vector<size_t> slot_;   // [n_ec + 1]: class i's k sums are sums_[slot_[i], slot_[i + 1])
    std::vector<double> sums_;
    std::vector<double> class_lse_, class_emitted_;
    std::vector<EStepScratch> scratch_;   // one per thread
    // threaded only: thread t runs thread_classes_[thread_start_[t], thread_start_[t + 1])
    std::vector<size_t> thread_start_;
    std::vector<size_t> thread_classes_;
};

// Σ_units logsumexp_c(log_weights[c] + log_lik_{u,c}): the EM objective's data term, which ranks two converged
// solutions by likelihood.
inline double marginal_data_loglik(const std::vector<EmEquivClass>& ec_data, const double* log_weights) {
    double total = 0.0;
    for (const auto& ec : ec_data) {
        const int k = ec.k;
        if (k <= 0 || ec.n <= 0) continue;
        const size_t stride = static_cast<size_t>(k);
        const float* ll = ec.ll_flat.data();
        const int32_t* cidx = ec.comp_idx.data();
        for (int64_t i = 0; i < ec.n; ++i) {
            const float* row_ll = ll + static_cast<size_t>(i) * stride;
            double mx = static_cast<double>(row_ll[0]) + log_weights[cidx[0]];
            for (int j = 1; j < k; ++j) {
                double v = static_cast<double>(row_ll[j]) + log_weights[cidx[j]];
                if (v > mx) mx = v;
            }
            if (!std::isfinite(mx)) continue;  // no component can emit it
            double s = 0.0;
            for (int j = 0; j < k; ++j)
                s += std::exp((static_cast<double>(row_ll[j]) + log_weights[cidx[j]]) - mx);
            if (s > 0.0 && std::isfinite(s)) total += ec.row_units[static_cast<size_t>(i)] * (mx + std::log(s));
        }
    }
    return total;
}

}  // namespace rigel
