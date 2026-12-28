// em_estep.h — the locus EM's equivalence classes and its E-step over them.
//
// The units sharing one candidate component set form an equivalence class, held as dense (n, k) matrices. Units whose
// log-likelihood rows are identical have identical posteriors at every step, so a class holds each distinct row once,
// with the number of units it stands for: every unit and every candidate stays in the likelihood, and the E-step's
// arithmetic shrinks to the distinct rows. A row is held as the scorer's floats, which every step widens exactly. The
// E-step turns the components' log-weights into every row's posterior and adds the weighted posteriors' column sums
// into the components' totals, in an order that is the same at every thread count. A mega-locus runs every step on
// all its threads, and a row is computed two or four columns at a time (`lanes.h`). Neither moves a bit.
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
#include "em_sum.h"
#include "fast_exp.h"
#include "lanes.h"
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
                        w[static_cast<size_t>(cidx[j])] += static_cast<double>(cov[static_cast<size_t>(j)]) * scale;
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

    // Consecutive slices go in waves of two a thread. A wave's warm-start counts are added to `warm_counts` in
    // canonical slice order, each thread its own stripe of the components, and the next wave reuses their buffers: what
    // waits in memory is a wave's counts, however deep the locus.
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

// One thread's E-step scratch, sized to the widest class: a group of rows, the class's weights, and its columns'
// Kahan sums.
struct EStepScratch {
    std::vector<double> row, weight, sum, carry;
    explicit EStepScratch(int k_max = 0)
        : row(static_cast<size_t>(k_max) * static_cast<size_t>(ESTEP_ROW_GROUP)),
          weight(static_cast<size_t>(k_max)),
          sum(weight.size()), carry(weight.size()) {}
};

// row[j] ← exp(ll[j] + w[j] − max) for j < k, W columns at a time and those left over one by one, where max is the
// largest of the k sums. Returns max. Where it is not finite no component can emit the row, and the row is left
// unexponentiated.
template <int W>
RIGEL_IN_LANES double exp_shifted_row(const float* ll, const double* w, int k, double* row) {
    int j = 0;
    Lanes<W> largest = Lanes<W>{} + NEG_INF;
    for (; j + W <= k; j += W) {
        const Lanes<W> v = load<W>(ll + j) + load<W>(w + j);
        store(row + j, v);
        largest = v > largest ? v : largest;
    }
    double max = NEG_INF;
    for (int lane = 0; lane < W; ++lane) max = std::max(max, largest[lane]);
    for (; j < k; ++j) {
        row[j] = static_cast<double>(ll[j]) + w[j];
        max = std::max(max, row[j]);
    }
    if (!std::isfinite(max)) return max;
    for (j = 0; j + W <= k; j += W) store(row + j, fast_exp(load<W>(row + j) - max));
    for (; j < k; ++j) row[j] = fast_exp(row[j] - max);
    return max;
}

// sum[j] += row[j]·scale for j < k, each column with its own correction (`compensated_add`).
template <int W>
RIGEL_IN_LANES void add_scaled_row(const double* row, double scale, int k, double* sum, double* carry) {
    int j = 0;
    for (; j + W <= k; j += W) {
        Lanes<W> s = load<W>(sum + j), c = load<W>(carry + j);
        compensated_add(s, c, load<W>(row + j) * scale);
        store(sum + j, s);
        store(carry + j, c);
    }
    for (; j < k; ++j) compensated_add(sum[j], carry[j], row[j] * scale);
}

// For every row of one equivalence class: the posteriors from log_weights, normalised by log-sum-exp, times the units
// the row stands for, with the k column sums Kahan-summed (O(eps) error rather than O(n·eps)) in row order into
// col_sums. Thread-safe: the class is read-only, and the scratch and col_sums are the caller's own. A row no component
// can emit (every weight -inf) is outside the model and skipped.
//
// W columns are computed side by side, but a row's sum adds them one at a time, in one order at every W. A sum taken lane
// by lane would depend on which lane a column falls in, and so change when `EStep::drop_dead` takes out columns of zeros.
// ESTEP_ROW_GROUP rows are added side by side instead.
template <int W>
RIGEL_IN_LANES void em_step_rows(const EmEquivClass& ec, const double* log_weights, double* col_sums,
                                 EStepScratch& scratch, double* out_lse, double* out_emitted) {
    constexpr int R = ESTEP_ROW_GROUP;
    const int k = ec.k;
    const size_t stride = static_cast<size_t>(k);
    const float* ll = ec.ll_flat.data();
    double* w = scratch.weight.data();
    double* sum = scratch.sum.data();
    double* carry = scratch.carry.data();
    for (int j = 0; j < k; ++j) {
        w[j] = log_weights[ec.comp_idx[static_cast<size_t>(j)]];
        sum[j] = 0.0;
        carry[j] = 0.0;
    }
    double* rows[R];
    for (int r = 0; r < R; ++r) rows[r] = scratch.row.data() + static_cast<size_t>(r) * stride;
    CompensatedSum lse;
    double emitted = 0.0;
    for (int64_t first = 0; first < ec.n; first += R) {
        const int held = static_cast<int>(std::min<int64_t>(R, ec.n - first));
        double max[R], total[R] = {};
        for (int r = 0; r < held; ++r)
            max[r] = exp_shifted_row<W>(ll + static_cast<size_t>(first + r) * stride, w, k, rows[r]);
        if (held == R) {
            for (int j = 0; j < k; ++j)
                for (int r = 0; r < R; ++r) total[r] += rows[r][j];
        } else {
            for (int r = 0; r < held; ++r)
                for (int j = 0; j < k; ++j) total[r] += rows[r][j];
        }
        for (int r = 0; r < held; ++r) {
            if (!std::isfinite(max[r]) || !(total[r] > 0.0) || !std::isfinite(total[r])) continue;
            const double units = ec.row_units[static_cast<size_t>(first + r)];
            if (out_lse) {
                lse.add(units * (max[r] + std::log(total[r])));
                emitted += units;
            }
            add_scaled_row<W>(rows[r], units / total[r], k, sum, carry);
        }
    }
    std::copy_n(sum, k, col_sums);
    if (out_lse) *out_lse = lse.value;
    if (out_emitted) *out_emitted = emitted;
}

// The columns the E-step computes side by side on this processor: AVX2's four where it has them, else two.
inline int estep_lanes() {
#if defined(__x86_64__)
    if (__builtin_cpu_supports("avx2")) return 4;
#endif
    return LANES;
}

#if defined(__x86_64__)
// The rest of a portable build is compiled for SSE2 alone.
__attribute__((target("avx2"))) inline void em_step_rows_avx2(const EmEquivClass& ec, const double* log_weights,
                                                              double* col_sums, EStepScratch& scratch, double* out_lse,
                                                              double* out_emitted) {
    em_step_rows<4>(ec, log_weights, col_sums, scratch, out_lse, out_emitted);
}
#endif

// One class's column sums (`em_step_rows`), `lanes` columns at a time.
inline void em_step_class(int lanes, const EmEquivClass& ec, const double* log_weights, double* col_sums,
                          EStepScratch& scratch, double* out_lse = nullptr, double* out_emitted = nullptr) {
#if defined(__x86_64__)
    if (lanes == 4) return em_step_rows_avx2(ec, log_weights, col_sums, scratch, out_lse, out_emitted);
#endif
    em_step_rows<LANES>(ec, log_weights, col_sums, scratch, out_lse, out_emitted);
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
            em_step_class(lanes_, ec_data_[i], log_weights, sums_.data() + slot_[i], scratch_[static_cast<size_t>(tid)],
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
    const int lanes_ = estep_lanes();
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
