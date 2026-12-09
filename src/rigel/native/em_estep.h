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
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <unordered_map>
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
    std::vector<double>  wt_flat;    // n*k coverage shares: each unit's coverage weights normalised over its
                                     // candidates (the intergenic slot excluded), summed over the units a row holds
    std::vector<double>  row_units;  // n: the units each row stands for
    int64_t n;  // number of distinct rows in this class
    int k;      // number of components per unit
};

// The 64-bit FNV-1a hash (Fowler–Noll–Vo): it starts at the offset basis and folds in one word per step.
constexpr uint64_t FNV1A_OFFSET_BASIS = 14695981039346656037ULL;
constexpr uint64_t FNV1A_PRIME = 1099511628211ULL;
inline uint64_t fnv1a_step(uint64_t h, uint64_t word) noexcept { return (h ^ word) * FNV1A_PRIME; }

// FNV-1a hash of a candidate component set.
struct VecHash {
    size_t operator()(const std::vector<int32_t>& v) const noexcept {
        uint64_t h = FNV1A_OFFSET_BASIS;
        for (int32_t val : v) h = fnv1a_step(h, static_cast<uint32_t>(val));
        return static_cast<size_t>(h);
    }
};

// FNV-1a hash of a row of floats, by their bit patterns.
inline uint64_t row_hash(const float* row, int k) {
    uint64_t h = FNV1A_OFFSET_BASIS;
    for (int j = 0; j < k; ++j) {
        uint32_t bits;
        std::memcpy(&bits, row + j, sizeof bits);
        h = fnv1a_step(h, bits);
    }
    return h;
}

// The units of a locus grouped by their (sorted) candidate set, in comp_idx order; within a class, units whose
// log-likelihood rows are bit-identical share one row, in first-seen order, with their count in row_units and their
// coverage shares summed. ig_idx is the intergenic component (-1 for none), which takes no coverage share. `rows` reads
// a unit's candidates off the partition (`LocusRows`), so the locus's candidates are never copied whole: only the
// classes' distinct rows are held.
template <class Rows>
inline std::vector<EmEquivClass> build_equiv_classes(const Rows& rows, int ig_idx) {
    const int64_t n_units = rows.n_units();
    if (n_units == 0) return {};

    std::vector<LocalCandidate> buf;
    std::unordered_map<std::vector<int32_t>, std::vector<int32_t>, VecHash> class_map;
    class_map.reserve(static_cast<size_t>(n_units));
    for (int64_t u = 0; u < n_units; ++u) {
        const int k = rows(u, buf);
        if (k == 0) continue;
        std::vector<int32_t> key(static_cast<size_t>(k));
        for (int j = 0; j < k; ++j) key[static_cast<size_t>(j)] = buf[static_cast<size_t>(j)].local_comp;
        class_map[std::move(key)].push_back(static_cast<int32_t>(u));
    }

    std::vector<EmEquivClass> result;
    result.reserve(class_map.size());
    std::unordered_map<uint64_t, std::vector<int32_t>> rows_by_hash;
    std::vector<double> share;
    std::vector<float> ll_row;
    for (auto& [key, unit_list] : class_map) {
        const int k = static_cast<int>(key.size());
        const size_t stride = static_cast<size_t>(k);
        EmEquivClass ec;
        ec.comp_idx = key;
        ec.k = k;
        ec.ll_flat.reserve(unit_list.size() * stride);
        ec.wt_flat.reserve(unit_list.size() * stride);
        rows_by_hash.clear();
        share.assign(stride, 0.0);
        ll_row.resize(stride);
        int64_t n = 0;
        for (int32_t u : unit_list) {
            rows(static_cast<int64_t>(u), buf);
            for (int j = 0; j < k; ++j)
                ll_row[static_cast<size_t>(j)] = static_cast<float>(buf[static_cast<size_t>(j)].log_lik);
            const float* ll = ll_row.data();
            // the unit's coverage weights normalised over its candidates, the intergenic slot excluded
            double row_sum = 0.0;
            for (int j = 0; j < k; ++j)
                if (key[static_cast<size_t>(j)] != ig_idx) row_sum += buf[static_cast<size_t>(j)].cov_wt;
            const double inv_row_sum = 1.0 / (row_sum == 0.0 ? 1.0 : row_sum);
            for (int j = 0; j < k; ++j)
                share[static_cast<size_t>(j)] =
                    key[static_cast<size_t>(j)] == ig_idx ? 0.0 : buf[static_cast<size_t>(j)].cov_wt * inv_row_sum;

            auto& bucket = rows_by_hash[row_hash(ll, k)];
            int64_t row = -1;
            for (int32_t r : bucket) {
                if (std::memcmp(ec.ll_flat.data() + static_cast<size_t>(r) * stride, ll,
                                sizeof(float) * stride) == 0) {
                    row = r;
                    break;
                }
            }
            if (row < 0) {
                row = n++;
                bucket.push_back(static_cast<int32_t>(row));
                ec.ll_flat.insert(ec.ll_flat.end(), ll, ll + k);
                ec.wt_flat.insert(ec.wt_flat.end(), share.begin(), share.end());
                ec.row_units.push_back(1.0);
            } else {
                double* wt = ec.wt_flat.data() + static_cast<size_t>(row) * stride;
                for (int j = 0; j < k; ++j) wt[j] += share[static_cast<size_t>(j)];
                ec.row_units[static_cast<size_t>(row)] += 1.0;
            }
        }
        ec.n = n;
        result.push_back(std::move(ec));
    }

    // Sort the classes by comp_idx. `unordered_map` iterates in no fixed order, and the E-step's column sums
    // depend on addition order in floating point, so an unstable order gives ULP differences that SQUAREM
    // amplifies. Rows within a class need no sort: `build_multi_loci` orders each locus's units by `frag_id`
    // (BAM order), so `unit_list`, and the first-seen order of the distinct rows, is already canonical.
    std::sort(result.begin(), result.end(),
              [](const EmEquivClass& a, const EmEquivClass& b) { return a.comp_idx < b.comp_idx; });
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
void em_step_rows(const EmEquivClass& ec, const double* log_weights, double* col_sums, EStepScratch& scratch) {
    static_assert(W == 1 || !RIGEL_HAS_NEON, "NEON builds run the E-step's NEON code, at W = 1");
    const int k = ec.k;
    if (k <= 0) return;
    if (ec.n <= 0) {
        std::fill(col_sums, col_sums + k, 0.0);
        return;
    }
    const size_t stride = static_cast<size_t>(k);
    const float* ll = ec.ll_flat.data();
    const int32_t* cidx = ec.comp_idx.data();
    double* w = scratch.weight.data();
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
            if (row_sum > 0.0 && std::isfinite(row_sum))
                kahan(row, ec.row_units[static_cast<size_t>(i)] / row_sum);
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
            // the group's sums side by side, each in column order as exp_shifted_sum adds it (a group short of R rows
            // sums its first row again in the unused places)
            const double* in[R];
            for (int r = 0; r < R; ++r) in[r] = rows[r < nr ? r : 0];
            double row_sum[R] = {};
            for (int j = 0; j < k; ++j)
                for (int r = 0; r < R; ++r) row_sum[r] += in[r][j];
            for (int r = 0; r < nr; ++r) {
                if (!std::isfinite(max_val[r])) continue;
                if (row_sum[r] > 0.0 && std::isfinite(row_sum[r]))
                    kahan(rows[r], ec.row_units[static_cast<size_t>(i0 + r)] / row_sum[r]);
            }
        }
#endif
    }
    for (int j = 0; j < k; ++j) col_sums[j] = sum[j];
}

#if !RIGEL_HAS_NEON && defined(__x86_64__) && !defined(__AVX2__)
// AVX2's four lanes where the processor has them (a portable build is compiled for SSE2's two): the same arithmetic,
// so the same bits.
__attribute__((target("avx2"))) inline void em_step_rows_avx2(const EmEquivClass& ec, const double* log_weights,
                                                              double* col_sums, EStepScratch& scratch) {
    em_step_rows<4>(ec, log_weights, col_sums, scratch);
}
inline bool estep_has_avx2() {
    static const bool has = __builtin_cpu_supports("avx2");
    return has;
}
#endif

// One class's column sums at the widest lanes the processor has.
inline void em_step_kernel(const EmEquivClass& ec, const double* log_weights, double* col_sums,
                           EStepScratch& scratch) {
#if RIGEL_HAS_NEON
    em_step_rows<1>(ec, log_weights, col_sums, scratch);
#elif defined(__AVX2__)
    em_step_rows<4>(ec, log_weights, col_sums, scratch);
#elif defined(__x86_64__)
    if (estep_has_avx2()) em_step_rows_avx2(ec, log_weights, col_sums, scratch);
    else em_step_rows<2>(ec, log_weights, col_sums, scratch);
#else
    em_step_rows<2>(ec, log_weights, col_sums, scratch);
#endif
}

// The E-step: per-class column sums, added in class order. Each equivalence class writes its column sums to its own
// slot, and the slots are added into em_totals in class order, so the totals are bit-identical for any thread count.
// A class is never split across threads, since a split would re-associate its row sums. Threaded, the classes are dealt
// to the threads, then each thread adds a range of components' slots, each component's in class order. Built once per
// locus and reused by every step.
class EStep {
public:
    // pool: the locus's threads, or nullptr to run on the caller's thread alone.
    EStep(const std::vector<EmEquivClass>& ec_data, ThreadPool* pool)
        : ec_data_(ec_data), pool_(pool), slot_(ec_data.size() + 1, 0)
    {
        const size_t n_ec = ec_data.size();
        for (size_t i = 0; i < n_ec; ++i) slot_[i + 1] = slot_[i] + static_cast<size_t>(ec_data[i].k);
        sums_.resize(slot_[n_ec]);
        int k_max = 0;
        for (const auto& ec : ec_data) k_max = std::max(k_max, ec.k);
        scratch_.assign(static_cast<size_t>(pool_ ? pool_->n_threads() : 1), EStepScratch(k_max));
        if (pool_) {
            deal_classes();
            index_components();
        }
    }

    // Adds the posteriors' column sums into em_totals [n_components], zeroed by the caller.
    void run(const double* log_weights, double* em_totals) {
        const size_t n_ec = ec_data_.size();
        auto run_class = [&](size_t i, int tid) {
            em_step_kernel(ec_data_[i], log_weights, sums_.data() + slot_[i], scratch_[static_cast<size_t>(tid)]);
        };
        auto add_class = [&](size_t i) {
            const int32_t* cidx = ec_data_[i].comp_idx.data();
            const double* s = sums_.data() + slot_[i];
            for (int j = 0; j < ec_data_[i].k; ++j) em_totals[cidx[j]] += s[j];
        };
        if (pool_) {
            pool_->run_parallel([&](int tid) {
                const size_t t = static_cast<size_t>(tid);
                for (size_t c = thread_start_[t]; c < thread_start_[t + 1]; ++c)
                    run_class(thread_classes_[c], tid);
            });
            // each component's slots in class order, its total formed as add_class forms it, a range of components to
            // a thread
            pool_->run_parallel([&](int tid) {
                const size_t t = static_cast<size_t>(tid);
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
    }

private:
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

    const std::vector<EmEquivClass>& ec_data_;
    ThreadPool* pool_;
    // threaded only: each component's slots (CSR), and thread t's components [comp_start_[t], comp_start_[t + 1])
    std::vector<int64_t> comp_offsets_, comp_slots_;
    std::vector<int> comp_start_;
    std::vector<size_t> slot_;   // [n_ec + 1]: class i's k sums are sums_[slot_[i], slot_[i + 1])
    std::vector<double> sums_;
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
