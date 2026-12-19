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

namespace rigel {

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

// The warm start's counts, projected by the grouped prior: each component's deterministic count plus each ambiguous
// unit's coverage-weighted shares. The intergenic slot, which SQUAREM seeds itself, starts at 0 and takes no share.
inline void compute_grouped_warm_start(
    const std::vector<EmEquivClass>& ec_data,
    const double* unambig_totals,
    const AggregatePrior& aggregate_prior,
    double*       warm_counts_out,
    int           n_components_all,
    int           ig_idx)
{
    const int n_components = ig_idx >= 0 ? ig_idx : n_components_all;
    std::fill(warm_counts_out, warm_counts_out + n_components_all, 0.0);
    std::vector<double> warm_raw(static_cast<size_t>(n_components_all), 0.0);
    std::copy(unambig_totals, unambig_totals + n_components, warm_raw.begin());
    // the coverage shares, each unit's weights already normalised within its candidate set (`build_equiv_classes`)
    for (const auto& ec : ec_data) {
        const int k = ec.k;
        if (k <= 0 || ec.n <= 0) continue;
        const size_t stride = static_cast<size_t>(k);
        const int32_t* cidx = ec.comp_idx.data();
        const double* wt = ec.wt_flat.data();
        for (int64_t i = 0; i < ec.n; ++i) {
            const double* row_wt = wt + static_cast<size_t>(i) * stride;
            for (int j = 0; j < k; ++j)
                if (cidx[j] != ig_idx) warm_raw[static_cast<size_t>(cidx[j])] += row_wt[j];
        }
    }
    apply_grouped_prior_update(warm_raw.data(), nullptr, aggregate_prior, warm_counts_out, n_components);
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

// SQUAREM's step statistics over one run.
struct SquaremStats {
    int iterations = 0;            // SQUAREM iterations completed
    bool converged = false;
    double final_delta = 0.0;
    double fixed_point_residual = 0.0;  // only computed for a requested profile
    double step_scale_sum = 0.0, step_scale_max = 0.0;
    int step_scale_count = 0;
    int backtracks = 0;            // halvings of an extrapolation step (backtracked_squarem_step)
    int nonfinite = 0;
    int rejected = 0;              // proposals failing the residual check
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

    // The E-step's weights at a state: VBEM's digamma(alpha_c) − digamma(Σ alpha) − log L̃_c, MAP's log(theta_c + eps)
    // − log L̃_c, and the intergenic term's at the state's data count.
    void log_weights(const double* state, double* out) const {
        const int n = n_locus();
        if (!vbem) {
            map_log_weights(state, log_eff_len, n, ig, ig.idx >= 0 ? state[ig.idx] * ig.n_all : 0.0, out);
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

    // One EM step, state → next: the E-step at the state's weights, then the grouped M-step on the raw counts (the
    // deterministic plus the posterior totals), MAP's renormalised to a share. The intergenic slot takes the locus's
    // data count.
    void step(const double* state, double* em_totals, double* next) const {
        const int n = n_locus();
        // The M-step overwrites the weights only after every E-step worker has finished.
        // Reuse the caller's buffers instead of allocating two vectors at every step.
        log_weights(state, next);
        std::fill(em_totals, em_totals + n_components, 0.0);
        estep.run(next, em_totals);
        double data = 0.0;
        for (int i = 0; i < n_components; ++i) em_totals[i] = unambig_totals[i] + em_totals[i];
        for (int i = 0; i < n; ++i) data += em_totals[i];
        apply_grouped_prior_update(em_totals, state, prior, next, n, floor());
        if (vbem) {
            // Keep dead components on the VBEM floor so SQUAREM sees r = v = 0 on them instead of extrapolating
            // floor * (step - 1)^2 > floor when step > 2; leave NaN untouched so clamp_or_rollback counts it.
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

// SQUAREM's extrapolation from the two plain steps state0 → state1 → state2, floored and (MAP) renormalised.
inline bool extrapolate(const LocusEM& em, const std::vector<double>& state0, const std::vector<double>& state1,
                        const std::vector<double>& state2, std::vector<double>& r_vec, std::vector<double>& v_vec,
                        std::vector<double>& extrap, SquaremStats& stats) {
    const size_t nc = state0.size();
    // The two plain steps determine support. For a component a → floor → floor
    // the unprojected polynomial is floor + (a − floor) · (step − 1)².
    // Freeze it before estimating the step and before normalising the proposal.
    // The intergenic data count is not a mixture component and may cross zero.
    const auto dead = [&](size_t i) {
        return i < static_cast<size_t>(em.n_locus()) && state2[i] <= em.floor();
    };
    // S3 uses ||r||₂ / ||v||₂. Both vectors are in counts for VBEM or
    // shares for MAP (including M or M/N). Scale them by one common maximum
    // before squaring, so changing count units cannot overflow the norms.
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
        return false;
    }
    double rr = 0.0, vv = 0.0;
    for (size_t i = 0; i < nc; ++i) {
        const double r = r_vec[i] / scale;
        const double v = v_vec[i] / scale;
        rr += r * r;
        vv += v * v;
    }
    // Linear motion (no measured curvature) supplies no step estimate.
    // A small v must not turn roundoff into an arbitrarily long jump.
    double step = 1.0;
    if (vv > 0.0 && rr > vv)
        step = rr >= vv * SQUAREM_MAX_STEP * SQUAREM_MAX_STEP ? SQUAREM_MAX_STEP : std::sqrt(rr / vv);
    step = backtracked_squarem_step(step, state0, r_vec, v_vec, state2, em.floor(), stats.backtracks,
                                    em.ig.idx, em.ig_upper(), !em.vbem);
    stats.step_scale_sum += step;
    stats.step_scale_max = std::max(stats.step_scale_max, step);
    ++stats.step_scale_count;
    if (step == 1.0) {
        // At step 1 the jump is the plain double step: copied, because recomputing it rounds on the scale of state0
        // and could carry a small live component below the floor.
        std::copy(state2.begin(), state2.end(), extrap.begin());
    } else {
        const double step2 = step * step;
        for (size_t i = 0; i < nc; ++i) {
            extrap[i] = dead(i) ? em.floor() : squarem_extrapolated_entry(state0[i], r_vec[i], v_vec[i], step, step2);
        }
    }
    // Any non-finite entry rolls the entire candidate back to the plain double step.
    const int nonfinite = clamp_or_rollback(extrap, state2, em.n_locus(), em.floor());
    stats.nonfinite += nonfinite;
    if (nonfinite == 0) {
        if (em.ig.idx >= 0) {
            const double m = extrap[em.ig.idx];
            if (!(m >= 0.0 && m <= em.ig_upper())) {
                std::copy(state2.begin(), state2.end(), extrap.begin());
                for (int i = 0; i < em.n_locus(); ++i)
                    if (extrap[i] < em.floor()) extrap[i] = em.floor();
                return false;
            }
            if (m == 0.0) extrap[em.ig.idx] = 0.0;
        }
        em.normalise(extrap, state2);
    }
    return nonfinite == 0 && step > 1.0;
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
    return seeded;
}

// The EM from the warm start's counts to convergence under SQUAREM: two plain steps, the extrapolation, and a
// stabilising step per iteration, until the state changes by less than convergence_delta.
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
    std::vector<double> state1(nc), state2(nc), extrap(nc), next(nc), r_vec(nc), v_vec(nc), em_totals(nc, 0.0);
    EMResult out;
    SquaremStats& stats = out.stats;
    const int max_sq_iters = std::max(max_iterations / SQUAREM_BUDGET_DIVISOR, 1);
    for (int iter = 0; iter < max_sq_iters; ++iter) {
        em.step(state0.data(), em_totals.data(), state1.data());
        em.step(state1.data(), em_totals.data(), state2.data());
        const bool jumped = extrapolate(em, state0, state1, state2, r_vec, v_vec, extrap, stats);
        em.step(extrap.data(), em_totals.data(), next.data());
        const int nonfinite = clamp_or_rollback(next, state2, em.n_locus(), em.floor());
        stats.nonfinite += nonfinite;
        stats.stabilization_fails += nonfinite;
        // Both residuals are available without a fourth E-step. Compare an
        // accelerated proposal with the last plain EM residual, in shares.
        // A worse proposal spends the same budget but keeps the two plain
        // steps. A small outer displacement alone could be a cycle.
        double residual = em.change(extrap, next);
        if (jumped || nonfinite) {
            const double plain = em.change(state1, state2);
            if (nonfinite || !(residual <= plain)) {
                ++stats.rejected;
                std::swap(next, state2);
                residual = plain;
            }
        }
        const double delta = em.change(state0, next);
        std::swap(state0, next);
        stats.iterations = iter + 1;
        stats.final_delta = delta;
        stats.converged = delta < convergence_delta && residual < convergence_delta;
        if (stats.converged) break;
    }
    if (profile) {
        // Measure a plain EM update from the returned state. Never advance the solution.
        em.step(state0.data(), em_totals.data(), next.data());
        stats.fixed_point_residual = em.change(state0, next);
    }
    em.read_out(state0, out);
    return out;
}

}  // namespace rigel
