// em_squarem.h — the locus EM under SQUAREM: MAP-EM or VBEM with the grouped calibration prior.
//
// The two variants share every step but three: MAP's state is the normalised share theta and VBEM's the Dirichlet
// alpha, so they differ in the E-step's weights (log theta against digamma(alpha)), the floor a component keeps (0
// against VBEM_SQUAREM_PRIOR_FLOOR) and the normalisation (MAP renormalises its state after every step).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "constants.h"
#include "em_estep.h"
#include "em_locus.h"
#include "em_prior.h"
#include "thread_pool.h"

#if defined(__APPLE__)
extern "C" double lgamma_r(double, int*);
#endif

namespace rigel {

inline double em_log_gamma(double x) {
    int sign;
    return ::lgamma_r(x, &sign);
}

// digamma by its asymptotic series, after shifting x up to DIGAMMA_SERIES_FROM where the series is accurate.
inline double digamma(double x) {
    if (!(x > 0.0)) return std::numeric_limits<double>::quiet_NaN();  // the shift below never ends at x <= 0
    double result = 0.0;
    while (x < DIGAMMA_SERIES_FROM) {
        result -= 1.0 / x;
        x += 1.0;
    }
    // ψ(x) ≈ ln(x) - 1/(2x) - Σ B_{2k}/(2k·x^{2k})
    double inv_x = 1.0 / x;
    double inv_x2 = inv_x * inv_x;
    result += std::log(x) - 0.5 * inv_x
        - inv_x2 * (1.0/12.0
        - inv_x2 * (1.0/120.0
        - inv_x2 * (1.0/252.0
        - inv_x2 * (1.0/240.0
        - inv_x2 * (1.0/132.0
        - inv_x2 * (691.0/32760.0
        - inv_x2 * (1.0/12.0)))))));
    return result;
}

inline double squarem_extrapolated_entry(double s0, double r, double v, double step, double step2) {
    return s0 + 2.0 * step * r + step2 * v;
}

// SQUAREM step length: backtracked, never clamped. SQUAREM jumps to `state0 + 2·step·r + step²·v`, which can carry a
// shrinking locus component to or below the floor (where it never returns), overflow to infinity, or carry the
// intergenic data count outside [0, ig_upper]. Clamping there would let the accelerator, not the EM, decide which
// components live. So the step halves its excess over 1 (the plain double step `state2`) until `step²` and every
// extrapolated entry are finite, every locus component `state2` keeps strictly above the floor stays strictly above it
// (also after MAP renormalisation when `normalise` is true), the locus mass is positive and finite with a finite
// reciprocal, and any intergenic slot lies in [0, ig_upper] (allowing a legitimate 0). A locus component `state2`
// itself takes to or below the floor stays there. Only the live entries enter the normalisation.
// `backtracks` counts the halvings.
inline double backtracked_squarem_step(
    double step,
    const std::vector<double>& state0,
    const std::vector<double>& r_vec,
    const std::vector<double>& v_vec,
    const std::vector<double>& state2,
    double floor,
    int& backtracks,
    int ig_idx = -1,
    double ig_upper = 0.0,
    bool normalise = false)
{
    const size_t nc = state0.size();
    while (step > 1.0) {
        const double step2 = step * step;
        bool feasible = std::isfinite(step) && std::isfinite(step2);
        double locus_sum = 0.0;
        double min_live = std::numeric_limits<double>::infinity();
        bool has_locus = false;
        bool has_live = false;
        for (size_t i = 0; feasible && i < nc; ++i) {
            const double e = squarem_extrapolated_entry(state0[i], r_vec[i], v_vec[i], step, step2);
            if (!std::isfinite(e)) {
                feasible = false;
                break;
            }
            if (ig_idx >= 0 && i == static_cast<size_t>(ig_idx)) {
                if (!(e >= 0.0 && e <= ig_upper)) {
                    feasible = false;
                    break;
                }
                continue;
            }
            has_locus = true;
            if (state2[i] > floor) {
                if (!(e > floor)) {
                    feasible = false;
                    break;
                }
                has_live = true;
                min_live = std::min(min_live, e);
            }
            locus_sum += state2[i] > floor ? e : floor;
        }
        if (feasible && has_locus) {
            if (!(std::isfinite(locus_sum) && locus_sum > 0.0)) {
                feasible = false;
            } else {
                const double inv = 1.0 / locus_sum;
                if (!std::isfinite(inv) || (normalise && has_live && !(min_live * inv > floor))) {
                    feasible = false;
                }
            }
        }
        if (feasible) return step;
        ++backtracks;
        const double shorter = 1.0 + SQUAREM_BACKTRACK_SHRINK * (step - 1.0);
        step = (shorter < step) ? shorter : 1.0;  // exactly 1 once the excess no longer halves
    }
    return 1.0;
}

// Component-wise safe floor value for a live locus component (state2[i] > floor) whose extrapolated entry
// fell at or below `floor`: strictly above `floor` so SQUAREM never extinguishes a live component into an
// absorbing state, while avoiding global scalar step collapse when a single dying component in a mega-locus
// crosses the floor.
inline double safe_projected_live_entry(double s2, double floor) {
    const double half = 0.5 * s2;
    return (half > floor) ? half : s2;
}

// Choose a feasible SQUAREM step with at most `max_floor_backtracks` global halvings for live-component floor
// hits before switching to component-wise safe floor projection. Global non-projectable violations (non-finite
// entries, overflow, intergenic M outside [0, ig_upper], or unnormalisable locus sum) still backtrack globally.
inline double propose_squarem_step(
    double step,
    const std::vector<double>& state0,
    const std::vector<double>& r_vec,
    const std::vector<double>& v_vec,
    const std::vector<double>& state2,
    double floor,
    int& backtracks,
    int ig_idx = -1,
    double ig_upper = 0.0,
    bool normalise = false,
    int max_floor_backtracks = SQUAREM_MAX_FLOOR_BACKTRACKS)
{
    const size_t nc = state0.size();
    int floor_halvings = 0;
    while (step > 1.0) {
        const double step2 = step * step;
        bool global_ok = std::isfinite(step) && std::isfinite(step2);
        bool any_floor_hit = false;
        bool any_unprojected_live = false;
        double locus_sum = 0.0;
        double min_live = std::numeric_limits<double>::infinity();
        bool has_locus = false;
        bool has_live = false;
        for (size_t i = 0; global_ok && i < nc; ++i) {
            const double e = squarem_extrapolated_entry(state0[i], r_vec[i], v_vec[i], step, step2);
            if (!std::isfinite(e)) {
                global_ok = false;
                break;
            }
            if (ig_idx >= 0 && i == static_cast<size_t>(ig_idx)) {
                if (!(e >= 0.0 && e <= ig_upper)) {
                    global_ok = false;
                    break;
                }
                continue;
            }
            has_locus = true;
            if (state2[i] > floor) {
                double val = e;
                if (!(e > floor)) {
                    any_floor_hit = true;
                    val = safe_projected_live_entry(state2[i], floor);
                } else {
                    any_unprojected_live = true;
                }
                has_live = true;
                min_live = std::min(min_live, val);
                locus_sum += val;
            } else {
                locus_sum += floor;
            }
        }
        if (global_ok && has_live && !any_unprojected_live) {
            global_ok = false;
        }
        if (global_ok && has_locus) {
            if (!(std::isfinite(locus_sum) && locus_sum > 0.0)) {
                global_ok = false;
            } else {
                const double inv = 1.0 / locus_sum;
                if (!std::isfinite(inv) || (normalise && has_live && !(min_live * inv > floor))) {
                    global_ok = false;
                }
            }
        }
        if (global_ok && (!any_floor_hit || floor_halvings >= max_floor_backtracks)) {
            return step;
        }
        if (global_ok && any_floor_hit) {
            ++floor_halvings;
        }
        ++backtracks;
        const double shorter = 1.0 + SQUAREM_BACKTRACK_SHRINK * (step - 1.0);
        step = (shorter < step) ? shorter : 1.0;
    }
    return 1.0;
}

// SQUAREM's step statistics over one run.
struct SquaremStats {
    int iterations = 0;            // SQUAREM iterations completed
    bool converged = false;
    double final_delta = 0.0;
    double incoming_residual = 0.0;   // plain update that produced the accepted state
    double fixed_point_residual = 0.0;  // only computed for a requested profile
    double step_scale_sum = 0.0, step_scale_max = 0.0;
    int step_scale_count = 0;
    int backtracks = 0;            // halvings of an extrapolation step (feasibility or objective safeguard)
    int nonfinite = 0;
    int rejected = 0;              // proposals failing the objective safeguard or producing non-finite entries
    int stabilization_fails = 0;   // non-finite entries of a stabilising step

    double step_scale_mean() const {
        return step_scale_count > 0 ? step_scale_sum / static_cast<double>(step_scale_count) : 0.0;
    }
};

struct EMResult {
    std::vector<double> theta;
    double data_count = 0.0;  // the locus's own data count M at convergence, when it has an intergenic term
    SquaremStats stats;
};

// Normalise non-negative MAP counts in place to a probability share. Handles subnormal totals (`0 < total < 1/DBL_MAX`,
// where `1 / total` overflows to +inf) by direct division, and overflowing finite sums (e.g. `[1e308, 1e308]`) by
// rescaling by the maximum entry first. Leaves arrays containing a non-finite entry untouched so rollback catches them.
inline void normalise_map_counts(double* next, int n) {
    double total = 0.0;
    for (int i = 0; i < n; ++i) total += next[i];
    if (std::isfinite(total)) {
        if (!(total > 0.0)) return;
        const double inv_total = 1.0 / total;
        if (std::isfinite(inv_total)) {
            for (int i = 0; i < n; ++i) next[i] *= inv_total;
        } else {
            for (int i = 0; i < n; ++i) next[i] /= total;
        }
        return;
    }
    double mx = 0.0;
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(next[i])) return;
        mx = std::max(mx, next[i]);
    }
    if (!(mx > 0.0)) return;
    double scaled_total = 0.0;
    for (int i = 0; i < n; ++i) {
        next[i] /= mx;
        scaled_total += next[i];
    }
    if (std::isfinite(scaled_total) && scaled_total > 0.0) {
        const double inv_scaled = 1.0 / scaled_total;
        for (int i = 0; i < n; ++i) next[i] *= inv_scaled;
    }
}

// L1 distance between two states for the convergence test: the normalised locus shares' L1 distance (MAP's state is
// normalised already) plus any intergenic slot's change in M / N. Returns +inf if a VBEM locus sum is non-finite so
// convergence is never falsely declared.
inline double state_change(const std::vector<double>& before, const std::vector<double>& after,
                           int n_locus, int ig_idx, double ig_n_all, bool vbem) {
    double delta = 0.0;
    if (!vbem) {
        const size_t nc = before.size();
        for (size_t i = 0; i < nc; ++i) delta += std::abs(after[i] - before[i]);
        return delta;
    }
    double sum_old = 0.0, sum_new = 0.0;
    for (int i = 0; i < n_locus; ++i) {
        sum_old += before[i];
        sum_new += after[i];
    }
    if (!std::isfinite(sum_old) || !std::isfinite(sum_new)) {
        return std::numeric_limits<double>::infinity();
    }
    if (sum_old > 0.0 && sum_new > 0.0) {
        const double inv_old = 1.0 / sum_old;
        const double inv_new = 1.0 / sum_new;
        if (!std::isfinite(inv_old) || !std::isfinite(inv_new)) {
            for (int i = 0; i < n_locus; ++i) delta += std::abs(after[i] / sum_new - before[i] / sum_old);
        } else {
            for (int i = 0; i < n_locus; ++i) delta += std::abs(after[i] * inv_new - before[i] * inv_old);
        }
    }
    if (ig_idx >= 0 && ig_n_all > 0.0) delta += std::abs(after[ig_idx] - before[ig_idx]) / ig_n_all;
    return delta;
}

// One locus's EM: its E-step, its prior, and the variant. The state's locus components are [0, n_locus); the
// intergenic slot, if any, is the last and holds M (VBEM) or M / N (MAP).
struct LocusEM {
    EStep& estep;
    const double* log_eff_len;
    const double* unambig_totals;
    const AggregatePrior& prior;
    const IntergenicTerm& ig;
    int n_components;
    bool vbem;
    ThreadPool* pool;   // the locus's threads, or nullptr

    int n_locus() const { return ig.idx >= 0 ? ig.idx : n_components; }
    double floor() const { return vbem ? VBEM_SQUAREM_PRIOR_FLOOR : 0.0; }
    double ig_upper() const { return vbem ? ig.n_all : 1.0; }

    // The E-step's weights at a state: VBEM's digamma(alpha_c) − digamma(Σ alpha) − log L̃_c, MAP's log(theta_c)
    // − log L̃_c, and the intergenic term's at the state's data count.
    void log_weights(const double* state, double* out) const {
        const int n = n_locus();
        if (!vbem) {
            map_log_weights(state, log_eff_len, n_components, ig, ig.idx >= 0 ? state[ig.idx] * ig.n_all : 0.0, out);
            return;
        }
        double alpha_sum = 0.0;
        for (int i = 0; i < n; ++i) {
            if (state[i] > VBEM_SQUAREM_PRIOR_FLOOR) alpha_sum += state[i];
        }
        const double dg_sum = digamma(std::max(alpha_sum, EM_LOG_EPSILON));
        // each component's weight is its own, so the pool's threads take contiguous ranges of them
        auto weights = [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i)
                out[i] = state[i] > VBEM_SQUAREM_PRIOR_FLOOR ? digamma(state[i]) - dg_sum - log_eff_len[i] : NEG_INF;
        };
        if (pool == nullptr) {
            weights(0, n);
        } else {
            const int t = pool->n_threads();
            pool->run_parallel([&](int tid) {
                weights(static_cast<int>(static_cast<int64_t>(n) * tid / t),
                        static_cast<int>(static_cast<int64_t>(n) * (tid + 1) / t));
            });
        }
        if (ig.idx >= 0) out[ig.idx] = intergenic_log_weight(ig, state[ig.idx]);
    }

    // Effective within-RNA KL weight `R / (R + P_R)` for the evidence-proportional grouped VBEM prior.
    // Under the Dirichlet aggregation identity Dir(a_g, a_1..a_K) = Beta(a_g, a_R) * Dir(a_1..a_K),
    // the evidence-proportional M-step scales RNA counts by (1 + P_R / R), so weighting the within-RNA
    // Dirichlet KL by R / (R + P_R) aligns the stationary point of the variational objective exactly
    // with the evidence-proportional VBEM fixed point. Held constant across a single SQUAREM comparison.
    double rna_kl_weight(const double* state) const {
        if (!vbem || !(prior.rna_prior_fragments > 0.0)) return 1.0;
        const int n = n_locus();
        if (prior_weight_sum(prior, n) > EM_LOG_EPSILON) return 1.0;
        const double fl = floor();
        double alpha_rna = 0.0;
        for (int i = 0; i < n; ++i) {
            if (i != prior.gdna_index && std::isfinite(state[i]) && state[i] > fl) alpha_rna += state[i];
        }
        if (!(alpha_rna > prior.rna_prior_fragments)) return 0.0;
        return (alpha_rna - prior.rna_prior_fragments) / alpha_rna;
    }

    // Exact variational ELBO (VBEM) or log-posterior (MAP) at `state`, reusing the E-step's canonical-order
    // log-sum-exp (`estep_lse`), emitted unit count (`estep_emitted`), and precomputed log-weights (`lw`).
    // Parallelised over fixed 1024-component blocks reduced in canonical block order so the result is
    // bit-identical across every thread count.
    double objective(const double* state, const double* lw, double estep_lse, double estep_emitted,
                     double rna_kl_wt = 1.0) const {
        if (!std::isfinite(estep_lse)) return NEG_INF;
        const int n = n_locus();
        const double fl = floor();
        double obj = estep_lse;
        double det_total = 0.0;
        if (vbem) {
            double alpha_sum = 0.0;
            double alpha_rna = 0.0;
            for (int i = 0; i < n; ++i) {
                if (!std::isfinite(state[i])) return NEG_INF;
                if (state[i] > fl) {
                    alpha_sum += state[i];
                    if (i != prior.gdna_index) alpha_rna += state[i];
                }
            }
            if (!(alpha_sum > 0.0) || !std::isfinite(alpha_sum)) return NEG_INF;
            const double dg_sum = digamma(alpha_sum);
            static const double dead_kl = -std::log(VBEM_SQUAREM_PRIOR_FLOOR) + 1.0;
            const bool split_grouped = rna_kl_wt < 1.0;
            const double dg_rna = (split_grouped && alpha_rna > fl) ? digamma(alpha_rna) : 0.0;
            const double dg_shift = split_grouped ? (dg_sum - dg_rna) : 0.0;
            const auto dir_term_direct = [&](double a, double dg_parent) -> double {
                if (!(a > fl)) return dead_kl;
                if (a < 1.0e-12) return (-std::log(a) + 1.0) + a * dg_parent;
                return em_log_gamma(a) - a * (digamma(a) - dg_parent);
            };
            const auto dg_diff_sum = [&](int i, double a) -> double {
                if (lw != nullptr && std::isfinite(log_eff_len[i])) return lw[i] + log_eff_len[i];
                return digamma(a) - dg_sum;
            };
            struct ObjBlock {
                double det_total = 0.0;
                double det_sum = 0.0;
                double kl_beta = 0.0;
                double kl_rna = 0.0;
                bool invalid = false;
            };
            constexpr int kBlock = 1024;
            const int n_blocks = (n + kBlock - 1) / kBlock;
            auto eval_block = [&](int b) -> ObjBlock {
                ObjBlock blk;
                const int lo = b * kBlock;
                const int hi = std::min(lo + kBlock, n);
                for (int i = lo; i < hi; ++i) {
                    const double d = unambig_totals[i];
                    blk.det_total += d;
                    const double a = state[i];
                    if (a > fl) {
                        const double dd = dg_diff_sum(i, a);
                        if (d > 0.0) blk.det_sum += d * dd;
                        if (!split_grouped) {
                            const double kt = (a < 1.0e-12) ? ((-std::log(a) + 1.0) + a * dg_sum)
                                                            : (em_log_gamma(a) - a * dd);
                            blk.kl_beta += kt;
                        } else if (i == prior.gdna_index) {
                            const double kt = (a < 1.0e-12) ? ((-std::log(a) + 1.0) + a * dg_sum)
                                                            : (em_log_gamma(a) - a * dd);
                            blk.kl_beta += kt;
                        } else {
                            const double kt = (a < 1.0e-12) ? ((-std::log(a) + 1.0) + a * dg_rna)
                                                            : (em_log_gamma(a) - a * (dd + dg_shift));
                            blk.kl_rna += kt;
                        }
                    } else {
                        if (d > 0.0) {
                            blk.invalid = true;
                            return blk;
                        }
                        if (!split_grouped || i == prior.gdna_index) blk.kl_beta += dead_kl;
                        else blk.kl_rna += dead_kl;
                    }
                }
                return blk;
            };
            double det_sum = 0.0;
            double kl_beta = -em_log_gamma(alpha_sum);
            double kl_rna = 0.0;
            if (split_grouped) {
                if (alpha_rna > fl) {
                    kl_beta += dir_term_direct(alpha_rna, dg_sum);
                    kl_rna = -em_log_gamma(alpha_rna);
                }
            }
            if (pool != nullptr && n_blocks > 2) {
                std::vector<ObjBlock> blocks(static_cast<size_t>(n_blocks));
                const int t = pool->n_threads();
                pool->run_parallel([&](int tid) {
                    const int b_lo = static_cast<int>(static_cast<int64_t>(n_blocks) * tid / t);
                    const int b_hi = static_cast<int>(static_cast<int64_t>(n_blocks) * (tid + 1) / t);
                    for (int b = b_lo; b < b_hi; ++b) blocks[static_cast<size_t>(b)] = eval_block(b);
                });
                for (int b = 0; b < n_blocks; ++b) {
                    const auto& blk = blocks[static_cast<size_t>(b)];
                    if (blk.invalid) return NEG_INF;
                    det_total += blk.det_total;
                    det_sum += blk.det_sum;
                    kl_beta += blk.kl_beta;
                    kl_rna += blk.kl_rna;
                }
            } else {
                for (int b = 0; b < n_blocks; ++b) {
                    const ObjBlock blk = eval_block(b);
                    if (blk.invalid) return NEG_INF;
                    det_total += blk.det_total;
                    det_sum += blk.det_sum;
                    kl_beta += blk.kl_beta;
                    kl_rna += blk.kl_rna;
                }
            }
            const double kl_sum = split_grouped ? (kl_beta + rna_kl_wt * kl_rna) : kl_beta;
            double prior_sum = 0.0;
            const bool has_gdna = prior.has_gdna_candidate && prior.gdna_index >= 0 && prior.gdna_index < n;
            if (has_gdna && prior.gdna_prior_fragments > 0.0) {
                const double ag = state[prior.gdna_index];
                if (!(ag > fl)) return NEG_INF;
                prior_sum += prior.gdna_prior_fragments * dg_diff_sum(prior.gdna_index, ag);
            }
            if (prior.rna_prior_fragments > 0.0) {
                const double rna_w = prior_weight_sum(prior, n);
                if (rna_w > EM_LOG_EPSILON) {
                    const double inv_w = 1.0 / rna_w;
                    for (int i = 0; i < n; ++i) {
                        if (i == prior.gdna_index) continue;
                        const double w = nonnegative_finite(prior.component_rna_prior_weight[i]);
                        if (w > 0.0) {
                            if (!(state[i] > fl)) return NEG_INF;
                            prior_sum += (prior.rna_prior_fragments * (w * inv_w)) * dg_diff_sum(i, state[i]);
                        }
                    }
                } else if (alpha_rna > EM_LOG_EPSILON) {
                    prior_sum += prior.rna_prior_fragments * (digamma(alpha_rna) - dg_sum);
                }
            }
            obj += det_sum + kl_sum + prior_sum;
        } else {
            double theta_rna = 0.0;
            double det_sum = 0.0;
            for (int i = 0; i < n; ++i) {
                if (!std::isfinite(state[i]) || state[i] < 0.0) return NEG_INF;
                const double d = unambig_totals[i];
                det_total += d;
                if (state[i] > 0.0) {
                    if (i != prior.gdna_index) theta_rna += state[i];
                    if (d > 0.0) det_sum += d * std::log(state[i]);
                } else if (d > 0.0) {
                    return NEG_INF;
                }
            }
            double prior_sum = 0.0;
            const bool has_gdna = prior.has_gdna_candidate && prior.gdna_index >= 0 && prior.gdna_index < n;
            if (has_gdna && prior.gdna_prior_fragments > 0.0) {
                const double tg = state[prior.gdna_index];
                if (!(tg > 0.0)) return NEG_INF;
                prior_sum += prior.gdna_prior_fragments * std::log(tg);
            }
            if (prior.rna_prior_fragments > 0.0) {
                const double rna_w = prior_weight_sum(prior, n);
                if (rna_w > EM_LOG_EPSILON) {
                    const double inv_w = 1.0 / rna_w;
                    for (int i = 0; i < n; ++i) {
                        if (i == prior.gdna_index) continue;
                        const double w = nonnegative_finite(prior.component_rna_prior_weight[i]);
                        if (w > 0.0) {
                            if (!(state[i] > 0.0)) return NEG_INF;
                            prior_sum += (prior.rna_prior_fragments * (w * inv_w)) * std::log(state[i]);
                        }
                    }
                } else if (theta_rna > EM_LOG_EPSILON) {
                    prior_sum += prior.rna_prior_fragments * std::log(theta_rna);
                }
            }
            obj += det_sum + prior_sum;
        }
        if (ig.idx >= 0) {
            const double m = vbem ? state[ig.idx] : state[ig.idx] * ig.n_all;
            if (!std::isfinite(m) || m < 0.0) return NEG_INF;
            const double n_obs = estep_emitted + det_total;
            obj += n_obs * std::log(std::max(m, EM_LOG_EPSILON)) - m;
        }
        return std::isfinite(obj) ? obj : NEG_INF;
    }

    // One EM step, state → next: the E-step at the state's weights, then the grouped M-step on the raw counts (the
    // deterministic plus the posterior totals), MAP's renormalised to a share. The intergenic slot takes the locus's
    // data count. When `compute_obj` is true, returns the exact VBEM ELBO / MAP log-posterior evaluated at `state`.
    double step(const double* state, double* em_totals, double* next, bool compute_obj = false,
                double rna_kl_wt = 1.0) const {
        const int n = n_locus();
        // The M-step overwrites the weights only after every E-step worker has finished.
        // Reuse the caller's buffers instead of allocating two vectors at every step.
        log_weights(state, next);
        std::fill(em_totals, em_totals + n_components, 0.0);
        double emitted = 0.0;
        const double lse = estep.run(next, em_totals, compute_obj, compute_obj ? &emitted : nullptr);
        const double obj = compute_obj ? objective(state, next, lse, emitted, rna_kl_wt) : 0.0;
        double data = 0.0;
        for (int i = 0; i < n_components; ++i) em_totals[i] = unambig_totals[i] + em_totals[i];
        for (int i = 0; i < n; ++i) data += em_totals[i];
        apply_grouped_prior_update(em_totals, state, prior, next, n, floor());
        if (vbem) {
            // Encode zero mass at the VBEM floor. Leave NaN for clamp_or_rollback.
            for (int i = 0; i < n; ++i) {
                if (next[i] < VBEM_SQUAREM_PRIOR_FLOOR) next[i] = VBEM_SQUAREM_PRIOR_FLOOR;
            }
        } else {
            normalise_map_counts(next, n);
        }
        if (ig.idx >= 0) {
            if (std::isfinite(data)) {
                const double bounded = std::clamp(data, 0.0, ig.n_all);
                next[ig.idx] = vbem ? bounded : (ig.n_all > 0.0 ? bounded / ig.n_all : 0.0);
            } else {
                next[ig.idx] = data;
            }
        }
        return obj;
    }

    // The starting state from the warm start's counts: VBEM's floored alpha, MAP's normalised share; the intergenic
    // slot starts with every fragment the locus's (M = N).
    std::vector<double> seed(const double* init_counts) const {
        const int n = n_locus();
        std::vector<double> state(static_cast<size_t>(n_components));
        if (vbem) {
            for (int i = 0; i < n_components; ++i) state[i] = std::max(init_counts[i], VBEM_SQUAREM_PRIOR_FLOOR);
            if (ig.idx >= 0) state[ig.idx] = ig.n_all;
            return state;
        }
        for (int i = 0; i < n; ++i) state[i] = nonnegative_finite(init_counts[i]);
        normalise_map_counts(state.data(), n);
        if (ig.idx >= 0) state[ig.idx] = 1.0;
        return state;
    }

    // MAP's extrapolated state, renormalised to a share; an unnormalisable state or one that would extinguish a live
    // component falls back to the plain double step.
    void normalise(std::vector<double>& extrap, const std::vector<double>& state2) const {
        if (vbem) return;
        const int n = n_locus();
        double s = 0.0;
        for (int i = 0; i < n; ++i) s += extrap[i];
        if (std::isfinite(s) && s > 0.0) {
            const double inv = 1.0 / s;
            if (std::isfinite(inv)) {
                bool ok = true;
                for (int i = 0; i < n; ++i) {
                    const double scaled = extrap[i] * inv;
                    if (!std::isfinite(scaled) || (state2[i] > 0.0 && !(scaled > 0.0))) {
                        ok = false;
                        break;
                    }
                }
                if (ok) {
                    for (int i = 0; i < n; ++i) extrap[i] *= inv;
                    return;
                }
            }
        }
        std::copy(state2.begin(), state2.end(), extrap.begin());
    }

    // The change between two states the convergence test reads: the L1 distance of the normalised shares (MAP's
    // state is one already), plus the intergenic slot's change in M / N.
    double change(const std::vector<double>& before, const std::vector<double>& after) const {
        return state_change(before, after, n_locus(), ig.idx, ig.n_all, vbem);
    }

    // theta at the converged state, the intergenic slot zeroed, and the locus's data count M beside it. A VBEM
    // component at the floor is dead (the floor stands in for an alpha of 0), so its share is exactly 0 and excluded
    // from the normalising total, as a MAP component's at its floor is.
    void read_out(const std::vector<double>& state, EMResult& out) const {
        const int n = n_locus();
        out.theta.assign(state.begin(), state.end());
        if (vbem) {
            for (int i = 0; i < n; ++i) {
                out.theta[i] = state[i] > VBEM_SQUAREM_PRIOR_FLOOR ? state[i] : 0.0;
            }
            normalise_map_counts(out.theta.data(), n);
        }
        if (ig.idx >= 0) {
            out.data_count = vbem ? state[ig.idx] : state[ig.idx] * ig.n_all;
            out.theta[ig.idx] = 0.0;
        }
    }
};

// Finalise a candidate state over [0, n_locus) and any intergenic slot past it: if any entry is non-finite, roll the
// entire vector back to `fallback` and return how many entries were non-finite, rather than zeroing individual live
// entries to `floor`. Finite locus entries below `floor` are raised to `floor`; the intergenic slot is left untouched
// so a legitimate M = 0 stays 0.
inline int clamp_or_rollback(std::vector<double>& state, const std::vector<double>& fallback, int n_locus,
                             double floor) {
    int nonfinite = 0;
    for (double x : state) {
        if (!std::isfinite(x)) ++nonfinite;
    }
    if (nonfinite > 0) {
        std::copy(fallback.begin(), fallback.end(), state.begin());
    }
    for (int i = 0; i < n_locus; ++i) {
        if (state[i] < floor) state[i] = floor;
    }
    return nonfinite;
}

// Materialise the extrapolated proposal at `step`, freezing dead components strictly at `em.floor()` and
// applying component-wise safe floor projection (`max(floor, 0.5 * state2[i])`, strictly > floor) to any
// live locus component that would cross the floor.
inline bool build_extrapolated_state(
    const LocusEM& em, double step, const std::vector<double>& state0, const std::vector<double>& r_vec,
    const std::vector<double>& v_vec, const std::vector<double>& state2, std::vector<double>& extrap,
    SquaremStats& stats)
{
    const size_t nc = state0.size();
    const size_t n_loc = static_cast<size_t>(em.n_locus());
    const double fl = em.floor();
    const auto dead = [&](size_t i) { return i < n_loc && state2[i] <= fl; };
    if (!(step > 1.0) || !std::isfinite(step)) {
        std::copy(state2.begin(), state2.end(), extrap.begin());
        return false;
    }
    const double step2 = step * step;
    for (size_t i = 0; i < nc; ++i) {
        if (dead(i)) {
            extrap[i] = fl;
        } else {
            double e = squarem_extrapolated_entry(state0[i], r_vec[i], v_vec[i], step, step2);
            if (i < n_loc && !(e > fl)) {
                e = safe_projected_live_entry(state2[i], fl);
            }
            extrap[i] = e;
        }
    }
    // Any non-finite entry rolls the entire candidate back to the plain double step.
    const int nonfinite = clamp_or_rollback(extrap, state2, em.n_locus(), fl);
    stats.nonfinite += nonfinite;
    if (nonfinite != 0) return false;
    if (em.ig.idx >= 0) {
        const double m = extrap[static_cast<size_t>(em.ig.idx)];
        if (!(m >= 0.0 && m <= em.ig_upper())) {
            std::copy(state2.begin(), state2.end(), extrap.begin());
            for (int i = 0; i < em.n_locus(); ++i)
                if (extrap[static_cast<size_t>(i)] < fl) extrap[static_cast<size_t>(i)] = fl;
            return false;
        }
        if (m == 0.0) extrap[static_cast<size_t>(em.ig.idx)] = 0.0;
    }
    em.normalise(extrap, state2);
    return true;
}

// SQUAREM's extrapolation from the two plain steps state0 → state1 → state2 using Varadhan & Roland's S3 step
// length (`clamp(||r||_2 / ||v||_2, 1, SQUAREM_MAX_STEP)`), dead-support freezing, component-wise safe floor
// projection, and (MAP) renormalisation. Paired with the exact objective monotonicity safeguard in `run_squarem`.
inline bool extrapolate(const LocusEM& em, const std::vector<double>& state0, const std::vector<double>& state1,
                        const std::vector<double>& state2, std::vector<double>& r_vec, std::vector<double>& v_vec,
                        std::vector<double>& extrap, SquaremStats& stats, double* out_step = nullptr,
                        bool record_step = true) {
    const size_t nc = state0.size();
    const auto dead = [&](size_t i) {
        return i < static_cast<size_t>(em.n_locus()) && state2[i] <= em.floor();
    };
    // S3 uses ||r||_2 / ||v||_2. Scale both vectors by one common maximum before squaring
    // so changing count units cannot overflow or underflow the norms.
    double scale = 0.0;
    for (size_t i = 0; i < nc; ++i) {
        if (dead(i)) {
            r_vec[i] = v_vec[i] = 0.0;
            continue;
        }
        r_vec[i] = state1[i] - state0[i];
        v_vec[i] = (state2[i] - state1[i]) - r_vec[i];
        scale = std::max({scale, std::abs(r_vec[i]), std::abs(v_vec[i])});
    }
    if (!(scale > 0.0) || !std::isfinite(scale)) {
        if (!std::isfinite(scale)) ++stats.nonfinite;
        std::copy(state2.begin(), state2.end(), extrap.begin());
        if (out_step) *out_step = 1.0;
        if (record_step) {
            stats.step_scale_sum += 1.0;
            stats.step_scale_max = std::max(stats.step_scale_max, 1.0);
            ++stats.step_scale_count;
        }
        return false;
    }
    double rr = 0.0, vv = 0.0;
    for (size_t i = 0; i < nc; ++i) {
        const double r = r_vec[i] / scale;
        const double v = v_vec[i] / scale;
        rr += r * r;
        vv += v * v;
    }
    // Linear motion (zero measured curvature) supplies no step estimate; keep the plain double step (step = 1.0).
    double step = 1.0;
    if (vv > 0.0 && rr > vv) {
        step = rr >= vv * SQUAREM_MAX_STEP * SQUAREM_MAX_STEP ? SQUAREM_MAX_STEP : std::sqrt(rr / vv);
    }
    step = propose_squarem_step(step, state0, r_vec, v_vec, state2, em.floor(), stats.backtracks,
                                em.ig.idx, em.ig_upper(), !em.vbem);
    const bool jumped = build_extrapolated_state(em, step, state0, r_vec, v_vec, state2, extrap, stats);
    if (!jumped) step = 1.0;
    if (out_step) *out_step = step;
    if (record_step) {
        stats.step_scale_sum += step;
        stats.step_scale_max = std::max(stats.step_scale_max, step);
        ++stats.step_scale_count;
    }
    return jumped;
}

// Initial counts with uncovered-row seeding: when an equivalence-class row has no live starting mass on any candidate
// that can emit it, split the row's units equally across its viable candidates so fragments are conserved even when
// coverage weights and priors are zero, without waking unrelated transcripts.
inline std::vector<double> seed_uncovered_viable_rows(
    const std::vector<EmEquivClass>& ec_data,
    const double* log_eff_len,
    const IntergenicTerm& ig,
    const double* init_counts,
    int           n_components,
    double        floor)
{
    const int n_locus = ig.idx >= 0 ? ig.idx : n_components;
    std::vector<double> seeded(static_cast<size_t>(n_components), 0.0);
    // MAP has no implicit epsilon mass. Give candidates supported by a
    // viable likelihood but missed by coverage a single shared start vote.
    // This is initialization only, never a prior or a per-step pseudocount.
    const bool map = floor == 0.0;
    std::vector<uint8_t> viable(map ? static_cast<size_t>(n_locus) : 0, 0);
    for (int c = 0; c < n_locus; ++c) {
        seeded[c] = nonnegative_finite(init_counts[c]);
    }
    for (const auto& ec : ec_data) {
        const int k = ec.k;
        if (k <= 0 || ec.n <= 0) continue;
        const size_t stride = static_cast<size_t>(k);
        const int32_t* cidx = ec.comp_idx.data();
        const float* ll = ec.ll_flat.data();
        for (int64_t i = 0; i < ec.n; ++i) {
            bool row_has_mass = false;
            int n_viable = 0;
            const float* row_ll = ll + static_cast<size_t>(i) * stride;
            for (int j = 0; j < k; ++j) {
                const int c = cidx[j];
                const bool can_emit = std::isfinite(row_ll[j]) &&
                    (c == ig.idx ? std::isfinite(ig.log_rate) : std::isfinite(log_eff_len[c]));
                if (!can_emit) continue;
                ++n_viable;
                if (map && c != ig.idx) viable[static_cast<size_t>(c)] = 1;
                if (c == ig.idx || above_floor(init_counts[c], floor) > 0.0) {
                    row_has_mass = true;
                }
            }
            if (!row_has_mass && n_viable > 0) {
                const double share = ec.row_units[static_cast<size_t>(i)] / static_cast<double>(n_viable);
                for (int j = 0; j < k; ++j) {
                    const int c = cidx[j];
                    if (c != ig.idx && std::isfinite(row_ll[j]) && std::isfinite(log_eff_len[c])) {
                        seeded[static_cast<size_t>(c)] += share;
                    }
                }
            }
        }
    }
    if (map) {
        int cold = 0;
        for (int c = 0; c < n_locus; ++c)
            if (viable[c] && seeded[c] == 0.0) ++cold;
        if (cold > 0) {
            for (int c = 0; c < n_locus; ++c)
                if (viable[c] && seeded[c] == 0.0) seeded[c] = 1.0 / cold;
        }
    }
    return seeded;
}

// The EM from the warm start's counts to convergence under SQUAREM: two plain steps, the extrapolation, and a
// stabilising step per iteration. Both the outer movement and the last accepted plain step must meet tolerance.
inline EMResult run_squarem(
    const std::vector<EmEquivClass>& ec_data,
    const double* log_eff_len,
    const double* unambig_totals,
    const AggregatePrior& aggregate_prior,
    const double* init_counts,
    int           n_components,
    int           max_iterations,
    double        convergence_delta,
    bool          use_vbem,
    ThreadPool*   pool,
    const IntergenicTerm& ig,
    bool          profile)
{
    EStep estep(ec_data, pool);
    const LocusEM em{estep, log_eff_len, unambig_totals, aggregate_prior, ig, n_components, use_vbem, pool};
    const size_t nc = static_cast<size_t>(n_components);
    const std::vector<double> seeded =
        seed_uncovered_viable_rows(ec_data, log_eff_len, ig, init_counts, n_components, em.floor());
    std::vector<double> state0 = em.seed(seeded.data());
    std::vector<double> state1(nc), state2(nc), extrap(nc), next(nc), probe(nc),
        r_vec(nc), v_vec(nc), em_totals(nc, 0.0);
    bool has_cached_state1 = false;
    EMResult out;
    SquaremStats& stats = out.stats;
    const int max_sq_iters = std::max(max_iterations / SQUAREM_BUDGET_DIVISOR, 1);
    for (int iter = 0; iter < max_sq_iters; ++iter) {
        if (!has_cached_state1) {
            em.step(state0.data(), em_totals.data(), state1.data(), /*compute_obj=*/false);
        }
        has_cached_state1 = false;
        const double kl_wt = em.rna_kl_weight(state1.data());
        const double obj1 = em.step(state1.data(), em_totals.data(), state2.data(), /*compute_obj=*/true, kl_wt);
        double step = 1.0;
        bool jumped = extrapolate(em, state0, state1, state2, r_vec, v_vec, extrap, stats, &step,
                                  /*record_step=*/false);
        double obj_extrap = em.step(extrap.data(), em_totals.data(), next.data(), /*compute_obj=*/jumped, kl_wt);
        int nonfinite = clamp_or_rollback(next, state2, em.n_locus(), em.floor());
        stats.nonfinite += nonfinite;
        stats.stabilization_fails += nonfinite;
        double residual = em.change(extrap, next);
        // Exact objective monotonicity safeguard (Varadhan & Roland SQUAREM):
        // Fast path: if L(extrap) >= L(state1) - tol, EM monotonicity guarantees L(next) >= L(state1) - tol
        // with zero extra E-steps. Curved-ridge path: when L(extrap) dips temporarily before stabilization,
        // evaluate probe = T(next) to check L(next) >= L(state1) - tol directly; on acceptance, reuse probe
        // as the next iteration's state1 so accepted probes still cost zero extra E-steps.
        if (jumped) {
            const double obj_tol = std::isfinite(obj1) ? 1.0e-9 * (1.0 + std::abs(obj1)) : 0.0;
            auto obj_ge = [&](int nf, double obj) {
                if (nf != 0) return false;
                if (!std::isfinite(obj1)) return true;
                return std::isfinite(obj) && obj >= obj1 - obj_tol;
            };
            auto all_finite = [](const std::vector<double>& v) {
                for (double x : v) {
                    if (!std::isfinite(x)) return false;
                }
                return true;
            };
            auto check_candidate = [&]() -> bool {
                if (obj_ge(nonfinite, obj_extrap)) return true;
                if (nonfinite != 0) return false;
                const double obj_next = em.step(next.data(), em_totals.data(), probe.data(),
                                                /*compute_obj=*/true, kl_wt);
                if (all_finite(probe) && obj_ge(0, obj_next)) {
                    has_cached_state1 = true;
                    return true;
                }
                return false;
            };
            bool accepted = check_candidate();
            int elbo_tries = 0;
            while (!accepted && step > 1.0 && elbo_tries < SQUAREM_MAX_ELBO_BACKTRACKS) {
                ++elbo_tries;
                ++stats.backtracks;
                const double shorter = 1.0 + SQUAREM_BACKTRACK_SHRINK * (step - 1.0);
                step = (shorter < step) ? shorter : 1.0;
                if (step <= 1.0) break;
                if (!build_extrapolated_state(em, step, state0, r_vec, v_vec, state2, extrap, stats)) {
                    step = 1.0;
                    break;
                }
                obj_extrap = em.step(extrap.data(), em_totals.data(), next.data(), /*compute_obj=*/true, kl_wt);
                nonfinite = clamp_or_rollback(next, state2, em.n_locus(), em.floor());
                stats.nonfinite += nonfinite;
                stats.stabilization_fails += nonfinite;
                residual = em.change(extrap, next);
                accepted = check_candidate();
            }
            if (!accepted) {
                ++stats.rejected;
                std::swap(next, state2);
                residual = em.change(state1, state2);
                step = 1.0;
                has_cached_state1 = false;
            }
        } else if (nonfinite > 0) {
            ++stats.rejected;
            std::swap(next, state2);
            residual = em.change(state1, state2);
            step = 1.0;
        }
        stats.step_scale_sum += step;
        stats.step_scale_max = std::max(stats.step_scale_max, step);
        ++stats.step_scale_count;
        const double delta = em.change(state0, next);
        std::swap(state0, next);
        if (has_cached_state1) std::swap(state1, probe);
        stats.iterations = iter + 1;
        stats.final_delta = delta;
        stats.incoming_residual = residual;
        stats.converged = delta < convergence_delta && residual < convergence_delta;
        if (stats.converged) break;
    }
    if (profile) {
        // Measure a plain EM update from the returned state. Never advance the solution.
        if (has_cached_state1) {
            stats.fixed_point_residual = em.change(state0, state1);
        } else {
            em.step(state0.data(), em_totals.data(), next.data());
            stats.fixed_point_residual = em.change(state0, next);
        }
    }
    em.read_out(state0, out);
    return out;
}

}  // namespace rigel
