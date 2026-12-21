// psi_kernel.h — ψ, the per-slot solve of the calibration sweep, on one slot's own (λ, θ) cube.
//
// Each slot with a live strand and a fragment is solved on its own cube in one pass, independent of every other slot
// and of the thread that takes it, so the read-out is chunk- and thread-exact. Over K λ cells (and, at an AMBIG slot,
// `n_tilt` θ nodes across the tilt continuum plus the two tilt atoms τ = ±1; a single-strand slot has one column, its
// live strand):
//   ψ = the strand term (`transfer_rows.h`) + the Jeffreys arms ½ log f_g + ½ log(1 − f_g)
//     + the fitted gDNA arm (`Arm`, evaluated per cell, never stored as an (n, K) matrix)
//     + an intron's abundance row (the intron abundance model, `solve_kernel.cpp`) + the delivered composition row
//     + the delivered RNA level row + the θ quadrature's log-weights.
// A slot handed the no-RNA atom also holds one cell beyond the lattice, f_g = 1 exactly, at the prior weight it is
// handed (`solve_slot`): the hypothesis that the slot holds no RNA, which the reference's density cannot state.
// The read-out: `f_g` is the median of the θ-marginal on λ (through σ) and the endpoint atom, `Var(log f_g)` its
// moment, `w_+` the RNA-mass-weighted share of the + strand over every column, and the composition their image on
// the admissible strands. `solve_kernel.cpp` calls `solve_slot` for every slot of a block; the gates' bindings
// (`testing/solve.cpp`: `psi_cube`, `posterior_median`, `compose`, `gdna_arm`) run the same code.
//
// Tilt integration when a delivered RNA level row is present uses one unified, exact-knot adaptive 3/7-point
// Gauss-Kronrod (G3-K7) engine in the singularity-cancelling half-domain coordinates x = √(1 + τ) on [−1, 0] and
// x = √(1 − τ) on [0, +1] (where dθ/π = (2/π) dx / √(2 − x²), analytic on [0, 1]). Every profile knot and the
// strand maximum are split by a linear-time two-pointer merge, so each panel is C∞ analytic and componentwise
// monotone. An exact Difference-of-Convex upper bound U_DC(a, b) provably bounds skipped tail mass and guarantees
// that no unresolved peak inside an accepted live panel exceeds its sampled Kronrod nodes by more than PEAK_GAP_NATS;
// quadrature convergence on each smooth panel is controlled by the embedded |K7 − G3| error estimate, and any row
// hitting the split cap without converging is counted on `JointTiltScratch::unconverged_rows`. Both production
// `solve_slot` and testing `psi_cube` execute the exact same `gk7_integrate` engine.
// Gate: tests/calibration/test_vertex_reference.py, tests/calibration/test_psi_tilt.py.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include "constants.h"
#include "transfer_rows.h"

namespace psi_kernel {

using transfer_rows::interp;
using transfer_rows::log_expit;
using transfer_rows::sigmoid;
using transfer_rows::strand_term;
using transfer_rows::strand_term_slope;

// The reference exponent of both arms (Jeffreys' ½), bound for the gates in `_solve_impl.testing`.
constexpr double JEFFREYS_REF = 0.5;
constexpr double PI = 3.14159265358979323846;
constexpr double TWO_OVER_PI = 2.0 / PI;
const double LOG_PI = std::log(PI), LOG_2 = std::log(2.0);
using rigel::NEG_INF;

// The θ quadrature's truncation: outside the window the strand term lies more than T below its peak, a factor below
// double precision at T = −log ε₆₄ with ε₆₄ = 2⁻⁵² (numpy's finfo(float64).eps). The dispatcher derives the node
// count that resolves the peak inside that window from it (simplex_logodds.TILT_NODES), read as `rows.T_NATS`.
const double T_NATS = -std::log(std::numeric_limits<double>::epsilon());
// A θ window narrower than this is widened to it, so its trapezoid step is positive. Chosen, not derived.
constexpr double WINDOW_MIN_SPAN = 1.0e-14;

// Exact-knot adaptive Gauss-Kronrod (G3-K7) quadrature controls (all named with explicit rationale):
// - GK_RTOL: target relative tolerance on the embedded |K7 − G3| error estimate for (Z, M_+, M_-); empirically
//   yields ~1e-12 median on crafted profiles, ~5e-11 median on random fuzz profiles, and < 1e-8 worst-case error
//   in a row's log-mass. Tightening it to 1e-7 moves gdna_frac by at most 1.5e-8 and costs ~20 % more sweep time on
//   a deep library.
// - GK_MAX_SPLITS: per-row adaptive bisection cap; an ultra-steep slope-10^9 cliff needs ~30 splits per side (~60
//   total), leaving >2x headroom while bounding worst-case per-row work. Any row reaching the cap is recorded.
// - PEAK_GAP_NATS: maximum allowed excess U_DC(a, b) − node_max on a live panel before refinement; caps unresolved
//   dynamic range above sampled Kronrod nodes to exp(2) ≈ 7.4x so hidden peaks and endpoint cliffs are bisected.
// - DEAD_ROW_NATS: exact dead-row pruning margin in `solve_slot` (exp(-50) ≈ 1.9e-22 << ε₆₄, negligible even under
//   (log f_g)^2 variance amplification).
// - MOMENT_FLOOR_RATIO: relative floor on minor-strand moments M_± / Z to avoid refining 1e-16 minor-strand noise.
// - UNIFORM_GRID_RTOL: relative spacing tolerance for O(1) uniform u-grid indexing (always verified by neighbor scan).
// - EXP_CACHE_SPAN / EXP_CACHE_SHIFT: safe exponent range (exp(600) ≈ 3.8e260 < DBL_MAX) for cached exp(u - u_mid).
// - KNOT_DEDUP_ULP / MIN_PANEL_ULP: ULP guards for coinciding small/big knots and minimum bisectable panel width
//   (32 * (1 - GK7_X[0]) > 1 ULP so all 7 interior Kronrod nodes stay distinct in float64).
// - HINT_TAU_CLIP: interior probe clamp for row-ordering hints in `solve_slot` (affects visit order only, not values).
constexpr double GK_RTOL = 1.0e-5;
constexpr int GK_MAX_SPLITS = 128;
constexpr double PEAK_GAP_NATS = 2.0;
constexpr double DEAD_ROW_NATS = 50.0;
constexpr double MOMENT_FLOOR_RATIO = 1.0e-12;
constexpr double UNIFORM_GRID_RTOL = 1.0e-12;
constexpr double EXP_CACHE_SPAN = 600.0;
constexpr double EXP_CACHE_SHIFT = 300.0;
constexpr double KNOT_DEDUP_ULP = 8.0;
constexpr double MIN_PANEL_ULP = 32.0;
constexpr double HINT_TAU_CLIP = 0.95;

// Kronrod (1965) 3/7-point Gauss-Kronrod positive half-abscissae and weights on [−1, 1] (symmetric around x_3 = 0).
// The 3 embedded Gauss-Legendre nodes sit at indices 1 and 3 (weights 5/9 and 8/9).
// Exact for polynomials up to degree 11 (K7) and degree 5 (G3) to 5.6e-17.
constexpr double GK7_X[4] = {
    0.960491268708020283423507092629080,
    0.774596669241483377035853079956480,
    0.434243749346802558002071502844628,
    0.000000000000000000000000000000000,
};
constexpr double GK7_WK[4] = {
    0.104656226026467265193823857192073,
    0.268488089868333440728569280666710,
    0.401397414775962222905051818618432,
    0.450916538658474142345110087045571,
};
constexpr double GK7_WG[2] = {
    0.555555555555555555555555555555556,
    0.888888888888888888888888888888889,
};

// a delivered RNA level row (one row of simplex_logodds.CubeRows): the held profile per strand over
// u = log(ρ/ρ_ref) — the one grid `u` every row is on — the slot's total and RNA opportunity, the lanes'
// reference density
struct Delivered {
    const double* pos; const double* neg; const double* u;  // nullptr where a strand's profile is absent
    double total, opportunity, rho_ref;
    int knots;  // log-rate knots, independent of the number of λ nodes used to integrate a slot
};

// The fitted gDNA arm: the landscape's curve `logP` over a natural-log density grid `log_rho`
// (`landscape.DensityLandscape`), read at the density each cell implies, log ρ_c = log f_g + log M − log E (the
// slot's unspliced count on its gDNA opportunity), with numpy's interpolation: constant off the grid's ends, never a
// linear extension of the last slope. It carries no reference, measure term or Jacobian: the curve is a density in
// log-rate, so the change of variable to linear rate cancels exactly, per component.
// ARM_EPS clips the fraction, the mass and the opportunity; it is exported as `rows.ARM_EPS` for `landscape`, whose
// fitted prior this arm evaluates.
constexpr double ARM_EPS = 1.0e-12;

inline double arm_abscissa(double fg) { return std::log(std::clamp(fg, ARM_EPS, 1.0 - ARM_EPS)); }

struct Arm {
    const double* log_rho = nullptr; const double* logP = nullptr; int G = 0;
    const double* mass = nullptr; const double* eff = nullptr;  // the per-slot gDNA support
    bool built() const { return log_rho != nullptr; }
    // the slot's shift of a cell's log-fraction onto the density axis: log M − log E
    static double shift_of(double mass_i, double eff_i) {
        return std::log(std::max(mass_i, ARM_EPS)) - std::log(std::max(eff_i, ARM_EPS));
    }
    double shift(int i) const { return shift_of(mass[i], eff[i]); }
    double at(double log_frac, double shift) const {
        const double x = log_frac + shift;
        double out;
        interp(&x, 1, log_rho, logP, G, logP[0], logP[G - 1], &out);
        return out;
    }
};

// ---- the θ window for one (slot, λ) --------------------------------------------------------------------
// At fixed λ the strand term is the binomial log-likelihood at p = ½ + aτ (a = (1 − f_g)(κ − ½)): concave in τ, its
// maximum at τ̂ = d/a (d = u₊/n − ½) held to the domain. The window is where the term lies within T of that maximum,
// each edge found by safeguarded Newton steps on the term, and the whole domain where the slot has no strand information.
// Where the maximum sits at an end of the domain (|τ̂| ≥ 1) the window is the inward reach r from that end, with
// angular span 2·arcsin(√(r/2)).
struct TiltWindow {
    double span, sn0, cs0;  // the window's angular span and the sine and cosine of its lower edge
    double x_reach;  // √r when |τ̂| ≥ 1 (the half-domain coordinate of the window's inner edge), else −1
    int reach_side;  // +1 if τ̂ ≥ 1 (right half), −1 if τ̂ ≤ −1 (left half), 0 if interior
};

// Distance from the constrained mode to a T_NATS drop, along p = p0 + step*r. With a mode at a
// vertex we must keep r itself, as forming 1 - τ can erase a narrow window. The loss is convex
// and increasing along each ray. Start at the positive root of slope*r + curvature*r²/2 = T_NATS.
// Retain the bracket even on Newton steps, falling back to bisection at a clipped probability
// or if Newton runs out of room. At most 56 halvings suffice for the original width of two.
inline double tilt_reach(double u_pos, double n, double p0, double step, double limit, double threshold) {
    if (strand_term(u_pos, n, p0 + step * limit) >= threshold) return limit;
    constexpr double edge = transfer_rows::STRAND_PROB_EDGE;
    const double peak = std::clamp(p0, edge, 1.0 - edge);
    const double a = step / peak, b = step / (1.0 - peak);
    const double slope = std::max(0.0, (n - u_pos) * b - u_pos * a);
    const double curvature = u_pos * a * a + (n - u_pos) * b * b;
    const double start = (2.0 * T_NATS) / (slope + std::sqrt(slope * slope + 2.0 * T_NATS * curvature));
    double lo = 0.0, hi = limit;
    double r = start > lo && start < hi ? start : 0.5 * limit;
    constexpr int newton_steps = 8;
    const double tol = 4.0 * std::numeric_limits<double>::epsilon() * std::max(T_NATS, std::abs(threshold));
    for (int it = 0; it < newton_steps + 56; ++it) {
        const double p = p0 + step * r;
        const double residual = strand_term(u_pos, n, p) - threshold;
        if (std::abs(residual) <= tol) return r;
        if (residual > 0.0) lo = r; else hi = r;
        if (it < newton_steps && p > edge && p < 1.0 - edge) {
            const double next = r + (residual * p * (1.0 - p)) / (step * (n * p - u_pos));
            if (next > lo && next < hi) {
                r = next;
                continue;
            }
        }
        r = 0.5 * (lo + hi);
        if (r == lo || r == hi) break;
    }
    return hi;
}

inline TiltWindow compute_tilt_window(double u_pos, double n, double fg, double kappa) {
    const double a = (1.0 - fg) * (kappa - 0.5);
    if (!(n > 0.0) || a == 0.0) return TiltWindow{PI, -1.0, 0.0, -1.0, 0};
    const double tau_hat = (u_pos / n - 0.5) / a;
    if (!std::isfinite(tau_hat)) return TiltWindow{PI, -1.0, 0.0, -1.0, 0};
    const double mode = std::clamp(tau_hat, -1.0, 1.0);
    const double p0 = 0.5 + a * mode;
    const double threshold = strand_term(u_pos, n, p0) - T_NATS;
    if (std::abs(mode) == 1.0) {
        const int side = mode > 0.0 ? 1 : -1;
        const double r = tilt_reach(u_pos, n, p0, -side * a, 2.0, threshold);
        if (r == 2.0) return TiltWindow{PI, -1.0, 0.0, std::sqrt(2.0), side};
        const double phi = 2.0 * std::asin(std::sqrt(0.5 * r));
        return side > 0 ? TiltWindow{phi, std::cos(phi), std::sin(phi), std::sqrt(r), side}
                        : TiltWindow{phi, -1.0, 0.0, std::sqrt(r), side};
    }
    const double left = tilt_reach(u_pos, n, p0, -a, 1.0 + mode, threshold);
    const double right = tilt_reach(u_pos, n, p0, a, 1.0 - mode, threshold);
    const double tau_lo = left == 1.0 + mode ? -1.0 : mode - left;
    const double tau_hi = right == 1.0 - mode ? 1.0 : mode + right;
    const double th_lo = std::asin(std::clamp(tau_lo, -1.0, 1.0));
    const double th_hi = std::asin(std::clamp(tau_hi, -1.0, 1.0));
    const double span = std::max(th_hi - th_lo, WINDOW_MIN_SPAN);
    return TiltWindow{span, std::sin(th_lo), std::cos(th_lo), -1.0, 0};
}

// ---- one slot's cube & per-grid precomputations ---------------------------------------------------------

struct SlotInputs {
    double u_pos, u_neg;
    bool ap, an;
    bool has_arm; double arm_shift;  // the fitted gDNA arm at this slot — its log M − log E — or no arm
    const double* row_prior;   // (K,) the delivered composition row, or nullptr
    const Delivered* row;      // the delivered RNA level row, or nullptr
    const double* intron_row = nullptr;  // (K,) an intron's abundance row against the intergenic background, or nullptr
    double intron_at_one = 0.0;  // the same abundance likelihood at the slot's full count, on the row's scale
    // the no-RNA atom: the log prior odds of "gDNA whole" against the lattice's reference mass, or -inf for none
    double atom = rigel::NEG_INF;
    bool use_exon_arm = false;           // true: evaluate g.arm_exon (if built) instead of g.arm
    const double* sj_row = nullptr;      // (K,) overdispersed NB spliced-flux upper bound on mature RNA, or nullptr
    double sj_at_one = 0.0;              // spliced-flux log-likelihood at f_g = 1
};

struct Grid {
    const double* lam = nullptr; int K = 0;
    // σ(λ); the two Jeffreys arms ½ log f_g + ½ log(1 − f_g); log of the clipped σ(λ), the fitted arm's abscissa;
    // log σ(λ); log(½ (1 − σ(λ))) for delivered RNA level offsets
    std::vector<double> fg, jeffreys, log_frac, log_fg, log_half_f_act;
    double kappa = 0.5;
    int n_tilt = 0;
    const Arm* arm = nullptr;       // the fitted gDNA arm (uncaptured/pooled), built or not
    const Arm* arm_exon = nullptr;  // optional stratified captured-exon gDNA arm, or nullptr
    double log_reference_coverage = 0.0;  // the finite lattice's Jeffreys mass in units of the full Beta integral
    Grid() = default;
    explicit Grid(const double* lam_, int K_, double kappa_, int n_tilt_, const Arm* arm_,
                  const Arm* arm_exon_ = nullptr) {
        reset(lam_, K_, kappa_, n_tilt_, arm_, arm_exon_);
    }
    void reset(const double* lam_, int K_, double kappa_, int n_tilt_, const Arm* arm_,
               const Arm* arm_exon_ = nullptr) {
        lam = lam_;
        K = K_;
        kappa = kappa_;
        n_tilt = n_tilt_;
        arm = arm_;
        arm_exon = arm_exon_;
        if (K < 2 || lam == nullptr)
            throw std::invalid_argument("psi: the log-odds lattice needs at least two nodes");
        if (n_tilt < 2)
            throw std::invalid_argument("psi: the tilt needs at least two nodes");
        if (n_tilt > std::numeric_limits<int>::max() - 2)
            throw std::invalid_argument("psi: the tilt columns exceed int capacity");
        if (!std::isfinite(kappa))
            throw std::invalid_argument("psi: kappa must be finite");
        for (int k = 0; k < K; ++k) {
            if (!std::isfinite(lam[k]))
                throw std::invalid_argument("psi: the log-odds lattice must be finite");
            if (k > 0 && !(lam[k] > lam[k - 1] && std::isfinite(lam[k] - lam[k - 1])))
                throw std::invalid_argument("psi: the log-odds lattice must be strictly increasing");
        }
        fg.resize(K);
        jeffreys.resize(K);
        log_frac.resize(K);
        log_fg.resize(K);
        log_half_f_act.resize(K);
        for (int k = 0; k < K; ++k) {
            fg[k] = sigmoid(lam[k]);
            log_fg[k] = log_expit(lam[k]);
            const double log_f_act = log_expit(-lam[k]);
            jeffreys[k] = JEFFREYS_REF * log_fg[k] + JEFFREYS_REF * log_f_act;
            log_frac[k] = arm_abscissa(fg[k]);
            const double f_act = 1.0 - fg[k];
            log_half_f_act[k] = f_act > 0.0 ? std::log(0.5 * f_act) : NEG_INF;
        }
        const double peak = *std::max_element(jeffreys.begin(), jeffreys.end());
        double sum = 0.0;
        for (double r : jeffreys) sum += std::exp(r - peak);
        log_reference_coverage = peak + std::log(sum) + std::log((lam[1] - lam[0]) / PI);
    }
    int columns(bool ambig) const { return ambig ? n_tilt + 2 : 1; }
    const Arm* active_arm(bool use_exon) const {
        return (use_exon && arm_exon != nullptr && arm_exon->built()) ? arm_exon : arm;
    }
};

inline bool is_uniform_grid(const double* u, int K, double& inv_du) {
    const double du = (u[K - 1] - u[0]) / static_cast<double>(K - 1);
    if (!(du > 0.0) || !std::isfinite(du)) return false;
    const double tol = UNIFORM_GRID_RTOL * std::max(1.0, std::fabs(u[0]) + std::fabs(u[K - 1]));
    for (int j = 1; j < K - 1; ++j) {
        if (std::fabs((u[j] - u[0]) - static_cast<double>(j) * du) > tol) return false;
    }
    inv_du = 1.0 / du;
    return std::isfinite(inv_du);
}

inline int find_u_interval(double x, const double* u, int K, bool uniform, double inv_du) {
    if (uniform) {
        const double raw = (x - u[0]) * inv_du;
        const double hi = static_cast<double>(K - 2);
        int j = !(raw >= 0.0) ? 0 : (raw >= hi ? K - 2 : static_cast<int>(raw));
        while (j + 1 < K - 1 && u[j + 1] <= x) ++j;
        while (j > 0 && u[j] > x) --j;
        return j;
    }
    int lo = 0, hi = K;
    while (lo < hi) {
        const int mid = (lo + hi) >> 1;
        if (u[mid] <= x) lo = mid + 1; else hi = mid;
    }
    return std::clamp(lo - 1, 0, K - 2);
}

inline double eval_profile_at(double x, const double* u, const double* prof, const std::vector<double>& slopes,
                              const std::vector<uint8_t>& finite_seg, int K, bool uniform, double inv_du) {
    if (std::isnan(x)) return x;
    if (x <= u[0]) return prof[0];
    if (x >= u[K - 1]) return prof[K - 1];
    const int j = find_u_interval(x, u, K, uniform, inv_du);
    if (x == u[j]) return prof[j];
    if (finite_seg[j]) return prof[j] + slopes[j] * (x - u[j]);
    const double f0 = prof[j], f1 = prof[j + 1];
    if (std::isnan(f0) || std::isnan(f1)) return std::numeric_limits<double>::quiet_NaN();
    return (f0 == NEG_INF || f1 == NEG_INF) ? NEG_INF : std::numeric_limits<double>::infinity();
}

// Batch linear interpolation for delivered profiles, walking forward on ascending queries and handling
// -inf intervals without producing NaN.
inline void interp_profile(const double* x, size_t n, const double* xp, const double* fp, int K, double* out) {
    int j = -1;
    double last = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double xv = x[i];
        if (std::isnan(xv)) { out[i] = xv; continue; }
        if (xv <= xp[0]) { out[i] = fp[0]; continue; }
        if (xv >= xp[K - 1]) { out[i] = fp[K - 1]; continue; }
        if (j >= 0 && xv >= last) {
            while (j + 1 < K && xp[j + 1] <= xv) ++j;
        } else {
            int lo = 0, hi = K;
            while (lo < hi) {
                const int mid = (lo + hi) >> 1;
                if (xp[mid] <= xv) lo = mid + 1; else hi = mid;
            }
            j = lo - 1;
        }
        last = xv;
        if (j >= K - 1 || xv == xp[j]) { out[i] = fp[j]; continue; }
        const double f0 = fp[j], f1 = fp[j + 1];
        if (!std::isfinite(f0) || !std::isfinite(f1)) {
            if (std::isnan(f0) || std::isnan(f1)) out[i] = std::numeric_limits<double>::quiet_NaN();
            else out[i] = (f0 == NEG_INF || f1 == NEG_INF) ? NEG_INF : std::numeric_limits<double>::infinity();
            continue;
        }
        out[i] = f0 + (f1 - f0) / (xp[j + 1] - xp[j]) * (xv - xp[j]);
    }
}

// Fill one λ row's Kt continuous tilt nodes and log-weights from the strand-only window (trapezoid rule).
inline void strand_tilt_row(double u_pos, double n, double fg, double kappa, int Kt, double* tk,
                            double* wk) {
    const TiltWindow w = compute_tilt_window(u_pos, n, fg, kappa);
    const double h = w.span / (Kt - 1);
    const double log_h = h > 0.0 ? std::log(h) : NEG_INF;
    // τ = sin θ at the nodes by the rotation recurrence from (sin, cos) of θ_lo and of h: two transcendentals per
    // (slot, λ) instead of one per node, within a few ulps. Clamped to [−1, 1] because rounding can leave it by an
    // ulp at a domain end, where (1 ∓ τ)/2 has no logarithm.
    double sn = w.sn0, cs = w.cs0;
    const double sh = std::sin(h), ch = std::cos(h);
    for (int t = 0; t < Kt; ++t) {
        tk[t] = std::clamp(sn, -1.0, 1.0);
        wk[t] = log_h > NEG_INF ? ((t == 0 || t == Kt - 1) ? log_h - LOG_2 : log_h) - LOG_PI : NEG_INF;
        const double sn2 = sn * ch + cs * sh;
        cs = cs * ch - sn * sh;
        sn = sn2;
    }
}

// ---- reusable per-thread scratch & exact-knot adaptive Gauss-Kronrod (G3-K7) tilt engine ----------------

struct KnotSeg {
    double a, b;             // knot-free interval [a, b] ⊆ [0, 1]
    double Sa, psa, pba;     // component values (strand, small-side profile, big-side profile) at a+
    double Sb, psb, pbb;     // component values at b-
    double ub;               // exact upper bound max(Sa,Sb) + max(psa,psb) + max(pba,pbb) on [a, b]
    double as, ab, ss, sb;   // delivered profiles on (a, b): as + ss*log(x) and ab + sb*log(2 - x²)
    bool left_half;          // true: τ = x² − 1 (1+τ = x²); false: τ = 1 − x² (1−τ = x²)
};

// Reserve one eighth of the requested tolerance for rounding each logarithmic
// displacement. Beyond this slope a one-ulp argument error alone can spend it.
constexpr double STEEP_SLOPE = GK_RTOL / (8.0 * std::numeric_limits<double>::epsilon());

inline bool steep_profile(const KnotSeg& s) {
    return std::abs(s.ss) > STEEP_SLOPE || std::abs(s.sb) > STEEP_SLOPE;
}

// Anchor each log profile at its higher endpoint, keeping distances da = x-a and
// db = b-x separately. Forming a rounded x first can erase a whole Kronrod offset.
// For the large side, (2-(x+d)^2)/(2-x^2) = 1 - d*(2*x+d)/(2-x^2).
struct ProfileValues {
    double small, big;
};

inline ProfileValues from_endpoints(const KnotSeg& s, double da, double db) {
    ProfileValues p{s.as, s.ab};
    if (s.ss > 0.0) {
        p.small = s.psb + s.ss * std::log1p(-db / s.b);
    } else if (s.ss < 0.0) {
        p.small = s.a > 0.0 ? s.psa + s.ss * std::log1p(da / s.a) : s.as + s.ss * std::log(da);
    }
    if (s.sb != 0.0) {
        const double x = s.sb > 0.0 ? s.a : s.b;
        const double d = s.sb > 0.0 ? da : -db;
        const double ref = s.sb > 0.0 ? s.pba : s.pbb;
        p.big = ref + s.sb * std::log1p(-d * (2.0 * x + d) / (2.0 - x * x));
    }
    return p;
}

inline double kronrod_offset(int i) {
    return i < 3 ? -GK7_X[i] : (i > 3 ? GK7_X[6 - i] : 0.0);
}

struct GKPanel {
    KnotSeg seg;
    double peak;     // max evaluated J on [a, b] (real achieved value, never inflated by a loose ub)
    double kz, ks;   // 7-pt Kronrod mass Z and small-side moment ∫ x² dμ (scaled by exp(-peak))
    double ez, es;   // |K7 - G3| error estimates on (Z, small-side moment)
    bool peak_gap;   // true if seg.ub > peak + PEAK_GAP_NATS (unresolved peak or cliff excess above sampled nodes)
};

struct GKResult {
    bool finite = false;
    bool converged = false;
    int splits_used = 0;
    double peak = rigel::NEG_INF;
    double mass = 0.0;
    double m_pos = 0.0;  // ∫ (1 + τ) exp(J − peak) dθ/π
    double m_neg = 0.0;  // ∫ (1 − τ) exp(J − peak) dθ/π
};

struct JointTiltScratch {
    std::vector<double> slopes_pos, slopes_neg;
    std::vector<uint8_t> finite_pos, finite_neg;
    std::vector<double> prefix_max_pos, prefix_max_neg;
    std::vector<double> e_mid, se_mid;  // cached exp(u[j] - u_mid) and exp(0.5*(u[j] - u_mid)) for O(1) knot maps
    std::vector<KnotSeg> segs;
    std::vector<GKPanel> panels;
    struct Node {
        double tau, joint, weight;
    };
    std::vector<Node> nodes;
    bool hard_support = false;
    bool uniform_u = false;
    bool has_exp_cache = false;
    double inv_du = 0.0, u_mid = 0.0;
    const double* cached_u_ptr = nullptr;
    int cached_u_K = 0;
    double cached_u0 = 0.0, cached_u1 = 0.0, cached_u_end = 0.0;
    int64_t unconverged_rows = 0;  // count of live λ rows that stopped without reaching GK_RTOL
    int max_splits_used = 0;
};

struct Scratch {
    std::vector<double> psi, f_pos, f_neg, tau, log_w, post_lam, cdf;
    std::vector<double> row_base, row_ub, row_hint;
    std::vector<int> row_ord;
    struct LiveRow {
        int k;
        double peak, r_z, r_mp, r_mn;
    };
    std::vector<LiveRow> live_rows;
    JointTiltScratch tilt;
    // Reusable buffers for refine_slab to avoid per-slot heap allocations.
    Grid refine_grid;
    std::vector<double> refine_lam, refine_next_lam, refine_prior, refine_intron, refine_sj;
    double atom_logodds = rigel::NEG_INF;  // the last solve's log posterior odds of the atom against the lattice
};

// A slot's λ rows' tilt integrals kept from an earlier solve of the same inputs (`tilt_cache.h`): per row, whether it is
// kept, and if so `gk7_integrate`'s result. `solve_slot` reads a kept row back and keeps each row it integrates.
struct RowStore {
    double* val = nullptr;       // (K, 4): peak, mass, m_pos, m_neg
    uint8_t* state = nullptr;    // (K,): KEPT | FINITE | CONVERGED
    uint8_t* splits = nullptr;   // (K,): the bisections the row took
    int64_t* tally = nullptr;    // rows read back, this sweep, this worker
    int64_t* fresh = nullptr;    // rows integrated and kept, this sweep, this worker
    static constexpr uint8_t KEPT = 1, FINITE = 2, CONVERGED = 4;
};

inline double delivered_log_scale(const Delivered& row) {
    if (!(row.total > 0.0 && row.opportunity > 0.0 && row.rho_ref > 0.0)) return NEG_INF;
    return (std::log(row.total) - std::log(row.opportunity)) - std::log(row.rho_ref);
}

// Precompute per-slot profile slopes, hard-support flags, prefix maxima (for exact dead-row pruning), and
// cached grid exponentials once per slot.
inline bool prep_delivered_slot(const Delivered& row, JointTiltScratch& W) {
    const int K = row.knots;
    W.hard_support = false;
    if (W.cached_u_ptr != row.u || W.cached_u_K != K || W.cached_u0 != row.u[0] || W.cached_u1 != row.u[1] ||
        W.cached_u_end != row.u[K - 1]) {
        W.cached_u_ptr = row.u;
        W.cached_u_K = K;
        W.cached_u0 = row.u[0];
        W.cached_u1 = row.u[1];
        W.cached_u_end = row.u[K - 1];
        W.uniform_u = is_uniform_grid(row.u, K, W.inv_du);
        W.u_mid = 0.5 * (row.u[0] + row.u[K - 1]);
        W.has_exp_cache = (row.u[K - 1] - row.u[0]) < EXP_CACHE_SPAN;
        if (W.has_exp_cache) {
            W.e_mid.resize(K);
            W.se_mid.resize(K);
            for (int j = 0; j < K; ++j) {
                const double d = row.u[j] - W.u_mid;
                W.e_mid[j] = std::exp(d);
                W.se_mid[j] = std::exp(0.5 * d);
            }
        }
    }
    bool any_feature = false;
    auto prep_profile = [&](const double* prof, std::vector<double>& slopes, std::vector<uint8_t>& finite_seg,
                            std::vector<double>& prefix_max) {
        prefix_max.clear();
        if (prof == nullptr) return;
        slopes.assign(K - 1, 0.0);
        finite_seg.assign(K - 1, 0);
        prefix_max.resize(K);
        double run_max = prof[0];
        prefix_max[0] = run_max;
        for (int j = 0; j < K - 1; ++j) {
            if (prof[j + 1] > run_max) run_max = prof[j + 1];
            prefix_max[j + 1] = run_max;
            if (std::isfinite(prof[j]) && std::isfinite(prof[j + 1])) {
                finite_seg[j] = 1;
                slopes[j] = (prof[j + 1] - prof[j]) / (row.u[j + 1] - row.u[j]);
                if (slopes[j] != 0.0) any_feature = true;
            } else {
                any_feature = true;
                W.hard_support = true;
            }
        }
    };
    prep_profile(row.pos, W.slopes_pos, W.finite_pos, W.prefix_max_pos);
    prep_profile(row.neg, W.slopes_neg, W.finite_neg, W.prefix_max_neg);
    return any_feature;
}

// Exact Difference-of-Convex (DC) upper bound on J(τ) = C(τ) + V(τ) over a knot-free interval [xa, xb] ⊆ [0, 1]:
// C(τ) = S(τ) + max(m_+,0)·log(1+τ) + max(m_-,0)·log(1−τ) is concave (bounded by its endpoint tangents),
// V(τ) = min(m_+,0)·log(1+τ) + min(m_-,0)·log(1−τ) is convex (bounded by its chord). Exact O(h²)-tight bound.
inline double dc_upper_bound(bool left_half, double xa, double xb, double Sa, double psa, double pba, double Sb,
                             double psb, double pbb, double ss, double sb, bool has_strand, double u_pos,
                             double n, double a) {
    const double comp_ub = std::max(Sa, Sb) + std::max(psa, psb) + std::max(pba, pbb);
    if (xa <= 0.0 && ss != 0.0) return comp_ub;
    const double Ja = Sa + psa + pba, Jb = Sb + psb + pbb;
    const double J_end = std::max(Ja, Jb);
    const double xa2 = xa * xa, xb2 = xb * xb;
    // Convert [xa, xb] to ascending [tau_lo, tau_hi]: on left_half τ = x²−1 ascends; on right_half τ = 1−x² descends.
    const double t_lo = left_half ? (xa2 - 1.0) : (1.0 - xb2);
    const double t_hi = left_half ? (xb2 - 1.0) : (1.0 - xa2);
    const double dt = t_hi - t_lo;
    if (!(dt > 0.0)) return J_end;
    const double J_lo = left_half ? Ja : Jb;
    const double J_hi = left_half ? Jb : Ja;
    // Slopes m_+ (coeff of log(1+τ)) and m_- (coeff of log(1−τ)).
    const double mp = left_half ? (0.5 * ss) : sb;
    const double mm = left_half ? sb : (0.5 * ss);
    // Secant slope of convex part V(τ) = min(mp,0)·log(1+τ) + min(mm,0)·log(1−τ).
    double V_lo = 0.0, V_hi = 0.0;
    if (mp < 0.0) {
        V_lo += left_half ? psa : pbb;
        V_hi += left_half ? psb : pba;
    }
    if (mm < 0.0) {
        V_lo += left_half ? pba : psb;
        V_hi += left_half ? pbb : psa;
    }
    const double s_V = (V_hi - V_lo) / dt;
    // Endpoint derivatives of concave part C(τ) = S(τ) + max(mp,0)·log(1+τ) + max(mm,0)·log(1−τ).
    double C_lo = has_strand ? strand_term_slope(u_pos, n, a, t_lo) : 0.0;
    double C_hi = has_strand ? strand_term_slope(u_pos, n, a, t_hi) : 0.0;
    const double one_p_lo = left_half ? xa2 : (2.0 - xb2);
    const double one_p_hi = left_half ? xb2 : (2.0 - xa2);
    const double one_m_lo = left_half ? (2.0 - xa2) : xb2;
    const double one_m_hi = left_half ? (2.0 - xb2) : xa2;
    if (mp > 0.0) {
        if (!(one_p_lo > 0.0) || !(one_p_hi > 0.0)) return comp_ub;
        C_lo += mp / one_p_lo;
        C_hi += mp / one_p_hi;
    }
    if (mm > 0.0) {
        if (!(one_m_lo > 0.0) || !(one_m_hi > 0.0)) return comp_ub;
        C_lo -= mm / one_m_lo;
        C_hi -= mm / one_m_hi;
    }
    const double L_lo = C_lo + s_V;
    const double L_hi = C_hi + s_V;
    if (!std::isfinite(L_lo) || !std::isfinite(L_hi)) return comp_ub;
    if (L_lo <= 0.0 || L_hi >= 0.0) return J_end;
    const double d = (J_hi - J_lo - L_hi * dt) / (L_lo - L_hi);
    if (!(d > 0.0 && d < dt)) return J_end;
    return std::min(comp_ub, std::max(J_end, J_lo + L_lo * d));
}

// Evaluate one λ row's joint continuous tilt integral via exact-knot two-pointer merge + adaptive G3-K7 in the
// singularity-cancelling half-domain coordinates x = √(1 ± τ) ∈ [0, 1]. Leaves accepted panels in `W.panels`.
inline GKResult gk7_integrate(const Grid& g, const SlotInputs& s, double n, int k,
                              double log_sr, JointTiltScratch& W, int max_splits = GK_MAX_SPLITS) {
    GKResult res;
    const Delivered& row = *s.row;
    const int K = row.knots;
    const double fg = g.fg[k], f_act = 1.0 - fg;
    const double c_k = g.log_half_f_act[k] + log_sr;
    if (!std::isfinite(c_k)) return res;

    const double a = f_act * (g.kappa - 0.5);
    const double tau_hat_raw = (n > 0.0 && a != 0.0) ? (s.u_pos / n - 0.5) / a : 0.0;
    const bool has_strand = n > 0.0 && a != 0.0 && std::isfinite(tau_hat_raw);
    const double s_const = has_strand ? 0.0 : strand_term(s.u_pos, n, 0.5);
    const bool uniform = W.uniform_u;
    const double inv_du = W.inv_du;
    const double eps = std::numeric_limits<double>::epsilon();

    const bool fast_exp_u = W.has_exp_cache && std::fabs(W.u_mid - c_k) < EXP_CACHE_SHIFT;
    const double scale_e = fast_exp_u ? std::exp(W.u_mid - c_k) : 0.0;
    const double scale_se = fast_exp_u ? std::exp(0.5 * (W.u_mid - c_k)) : 0.0;
    auto x_of_small_knot = [&](int j) -> double {
        if (row.u[j] > c_k) return 2.0;
        if (row.u[j] == c_k) return 1.0;
        const double x = fast_exp_u ? (W.se_mid[j] * scale_se) : std::exp(0.5 * (row.u[j] - c_k));
        return std::clamp(x, 0.0, 1.0);
    };
    auto x_of_big_knot = [&](int j) -> double {
        const double z = row.u[j] - c_k;
        if (z < 0.0) return 2.0;
        if (z == 0.0) return 1.0;
        if (z >= LOG_2) return 0.0;
        const double ez = fast_exp_u ? (W.e_mid[j] * scale_e) : std::exp(z);
        return std::sqrt(std::max(0.0, 2.0 - ez));
    };

    const TiltWindow sw = has_strand ? compute_tilt_window(s.u_pos, n, fg, g.kappa)
                                     : TiltWindow{PI, -1.0, 0.0, -1.0, 0};

    auto eval_strand = [&](bool left_half, double x2) -> double {
        if (!has_strand) return s_const;
        const double tv = left_half ? (x2 - 1.0) : (1.0 - x2);
        return strand_term(s.u_pos, n, 0.5 + a * tv);
    };

    auto dc_ub = [&](bool left_half, double xa, double xb, double Sa, double psa, double pba, double Sb,
                     double psb, double pbb, double ss, double sb) -> double {
        return dc_upper_bound(left_half, xa, xb, Sa, psa, pba, Sb, psb, pbb, ss, sb, has_strand, s.u_pos, n, a);
    };

    // Seed J_lb at up to 3 interior reference points so merge_half skips dead segments immediately.
    double J_lb = NEG_INF;
    auto probe_J = [&](bool left_half, double x) {
        const double x2 = x * x;
        double v = eval_strand(left_half, x2);
        if (!std::isfinite(v)) return;
        const double* sp = left_half ? row.pos : row.neg;
        const double* bp = left_half ? row.neg : row.pos;
        if (sp != nullptr) {
            const auto& sl = left_half ? W.slopes_pos : W.slopes_neg;
            const auto& fn = left_half ? W.finite_pos : W.finite_neg;
            v += x <= 0.0 ? sp[0] : eval_profile_at(2.0 * std::log(x) + c_k, row.u, sp, sl, fn, K, uniform, inv_du);
            if (!std::isfinite(v)) return;
        }
        if (bp != nullptr) {
            const auto& sl = left_half ? W.slopes_neg : W.slopes_pos;
            const auto& fn = left_half ? W.finite_neg : W.finite_pos;
            v += eval_profile_at(std::log(2.0 - x2) + c_k, row.u, bp, sl, fn, K, uniform, inv_du);
        }
        if (std::isfinite(v) && v > J_lb) J_lb = v;
    };
    probe_J(true, 1.0);  // τ = 0
    if (has_strand) {
        const double tc = std::clamp(tau_hat_raw, -1.0, 1.0);
        if (tc < 0.0) probe_J(true, std::sqrt(1.0 + tc));
        else if (tc > 0.0) probe_J(false, std::sqrt(1.0 - tc));
    } else {
        probe_J(true, 0.5);
        probe_J(false, 0.5);
    }

    // Build knot-free, componentwise-monotone segments on one half-domain [0, 1] via a linear-time two-pointer merge.
    W.segs.clear();
    auto merge_half = [&](bool left_half) {
        double x_hat = -1.0;
        if (has_strand) {
            if (left_half && tau_hat_raw > -1.0 && tau_hat_raw < 0.0) x_hat = std::sqrt(1.0 + tau_hat_raw);
            else if (!left_half && tau_hat_raw > 0.0 && tau_hat_raw < 1.0) x_hat = std::sqrt(1.0 - tau_hat_raw);
            else if (sw.reach_side == (left_half ? -1 : 1) && sw.x_reach > 0.0 && sw.x_reach < 1.0) x_hat = sw.x_reach;
        }

        const double* sp = left_half ? row.pos : row.neg;
        const double* bp = left_half ? row.neg : row.pos;
        const auto& sslopes = left_half ? W.slopes_pos : W.slopes_neg;
        const auto& bslopes = left_half ? W.slopes_neg : W.slopes_pos;
        const auto& sfin = left_half ? W.finite_pos : W.finite_neg;
        const auto& bfin = left_half ? W.finite_neg : W.finite_pos;

        // At x = 0: u_s(0) = -inf (< u[0]), so js = -1; u_b(0) = c_k + log 2.
        int js = -1;
        int jb = K - 1;
        double psa = sp != nullptr ? sp[0] : 0.0;
        double pba = 0.0;
        if (bp != nullptr) {
            const double ub0 = LOG_2 + c_k;
            if (ub0 >= row.u[K - 1]) {
                jb = K - 1;
                pba = bp[K - 1];
            } else if (ub0 < row.u[0]) {
                jb = -1;
                pba = bp[0];
            } else {
                jb = find_u_interval(ub0, row.u, K, uniform, inv_du);
                if (ub0 == row.u[jb]) {
                    pba = bp[jb];
                    --jb;
                } else {
                    pba = bfin[jb] ? (bp[jb] + bslopes[jb] * (ub0 - row.u[jb])) : NEG_INF;
                }
            }
        }

        double xa = 0.0;
        double Sa = eval_strand(left_half, 0.0);
        while (xa < 1.0) {
            double xk_s = 2.0;
            int next_js = js;
            if (sp != nullptr && js < K - 1) {
                const int target = js + 1;
                xk_s = x_of_small_knot(target);
                if (xk_s <= xa) {
                    js = target;
                    psa = sp[target];
                    continue;
                }
                next_js = target;
            }
            double xk_b = 2.0;
            int next_jb = jb;
            if (bp != nullptr && jb >= 0) {
                const int target = jb;
                xk_b = x_of_big_knot(target);
                if (xk_b <= xa) {
                    pba = bp[target];
                    jb = target - 1;
                    continue;
                }
                next_jb = target - 1;
            }

            double xb = std::min({1.0, xk_s, xk_b});
            bool hit_hat = false;
            if (x_hat > xa && x_hat < xb) {
                xb = x_hat;
                hit_hat = true;
            }
            const bool adv_s = !hit_hat && xk_s <= xb + KNOT_DEDUP_ULP * eps && xk_s <= 1.0;
            const bool adv_b = !hit_hat && xk_b <= xb + KNOT_DEDUP_ULP * eps && xk_b <= 1.0;

            const double Sb = eval_strand(left_half, xb * xb);
            bool live = std::isfinite(Sa) && std::isfinite(Sb);
            double as = 0.0, ss = 0.0, psb = 0.0;
            if (sp != nullptr) {
                if (js < 0) {
                    as = psb = sp[0];
                    if (!std::isfinite(as)) live = false;
                } else if (js >= K - 1) {
                    as = psb = sp[K - 1];
                    if (!std::isfinite(as)) live = false;
                } else if (!sfin[js]) {
                    live = false;
                    psb = adv_s ? sp[js + 1] : NEG_INF;
                } else {
                    const double sl = sslopes[js];
                    const int anchor = sl > 0.5 * STEEP_SLOPE ? js + 1 : js;
                    as = sp[anchor] + sl * (c_k - row.u[anchor]);
                    ss = 2.0 * sl;
                    psb = adv_s ? sp[js + 1] : (as + ss * std::log(xb));
                    if (!std::isfinite(psa)) psa = (xa > 0.0) ? (as + ss * std::log(xa)) : sp[js];
                }
            }
            double ab = 0.0, sb = 0.0, pbb = 0.0;
            if (bp != nullptr) {
                if (jb >= K - 1) {
                    ab = pbb = bp[K - 1];
                    if (!std::isfinite(ab)) live = false;
                } else if (jb < 0) {
                    ab = pbb = bp[0];
                    if (!std::isfinite(ab)) live = false;
                } else if (!bfin[jb]) {
                    live = false;
                    pbb = adv_b ? bp[jb] : NEG_INF;
                } else {
                    const double sl = bslopes[jb];
                    const int anchor = sl > STEEP_SLOPE ? jb + 1 : jb;
                    ab = bp[anchor] + sl * (c_k - row.u[anchor]);
                    sb = sl;
                    pbb = adv_b ? bp[jb] : (ab + sb * std::log(2.0 - xb * xb));
                    if (!std::isfinite(pba)) pba = ab + sb * std::log(2.0 - xa * xa);
                }
            }

            if (live && xb - xa > 0.0) {
                const double Ja = Sa + psa + pba;
                const double Jb = Sb + psb + pbb;
                if (Ja > J_lb) J_lb = Ja;
                if (Jb > J_lb) J_lb = Jb;
                const double comp_ub = std::max(Sa, Sb) + std::max(psa, psb) + std::max(pba, pbb);
                if (comp_ub >= J_lb - T_NATS) {
                    const double ub = dc_ub(left_half, xa, xb, Sa, psa, pba, Sb, psb, pbb, ss, sb);
                    if (ub >= J_lb - T_NATS)
                        W.segs.push_back(KnotSeg{xa, xb, Sa, psa, pba, Sb, psb, pbb, ub, as, ab, ss, sb, left_half});
                }
            }

            xa = xb;
            Sa = Sb;
            psa = psb;
            pba = pbb;
            if (adv_s) js = next_js;
            if (adv_b) jb = next_jb;
        }
    };
    merge_half(true);
    merge_half(false);
    if (W.segs.empty()) return res;

    // Evaluate one knot-free C∞ panel with the embedded 3/7-point Gauss-Kronrod rule in log-shifted arithmetic.
    auto eval_panel = [&](const KnotSeg& seg) -> GKPanel {
        const double xa = seg.a, xb = seg.b;
        const double mid = 0.5 * (xa + xb), half = 0.5 * (xb - xa);
        const double pre = TWO_OVER_PI * half;
        const double c0 = seg.as + seg.ab;
        const double mid2 = mid * mid, rem_mid = 2.0 - mid2;

        double xs[7], Js[7];
        double node_max;
        if (steep_profile(seg)) {
            node_max = NEG_INF;
            for (int i = 0; i < 7; ++i) {
                const double off = kronrod_offset(i);
                const auto p = from_endpoints(seg, half * (1.0 + off), half * (1.0 - off));
                xs[i] = mid + half * off;
                Js[i] = eval_strand(seg.left_half, xs[i] * xs[i]) + p.small + p.big;
                node_max = std::max(node_max, Js[i]);
            }
        } else {
            xs[3] = mid;
            Js[3] = eval_strand(seg.left_half, mid2) + c0 +
                    (seg.ss != 0.0 ? seg.ss * std::log(mid) : 0.0) +
                    (seg.sb != 0.0 ? seg.sb * std::log(rem_mid) : 0.0);
            node_max = Js[3];
            for (int i = 0; i < 3; ++i) {
                const double dx = half * GK7_X[i];
                const double xm = mid - dx, xp = mid + dx;
                const double x1_2 = xm * xm, x2_2 = xp * xp;
                double J1 = eval_strand(seg.left_half, x1_2) + c0;
                double J2 = eval_strand(seg.left_half, x2_2) + c0;
                if (seg.ss != 0.0) {
                    J1 += seg.ss * std::log(xm);
                    J2 += seg.ss * std::log(xp);
                }
                if (seg.sb != 0.0) {
                    J1 += seg.sb * std::log(2.0 - x1_2);
                    J2 += seg.sb * std::log(2.0 - x2_2);
                }
                xs[i] = xm;
                Js[i] = J1;
                xs[6 - i] = xp;
                Js[6 - i] = J2;
                if (J1 > node_max) node_max = J1;
                if (J2 > node_max) node_max = J2;
            }
        }

        double kz = 0.0, gz = 0.0, ks = 0.0, gs = 0.0;
        {
            const double fz = (pre / std::sqrt(rem_mid)) * rigel::fast_exp_scalar(Js[3] - node_max);
            const double fs = fz * mid2;
            kz += GK7_WK[3] * fz;
            gz += GK7_WG[1] * fz;
            ks += GK7_WK[3] * fs;
            gs += GK7_WG[1] * fs;
        }
        for (int i = 0; i < 3; ++i) {
            const double x1_2 = xs[i] * xs[i], x2_2 = xs[6 - i] * xs[6 - i];
            const double f1 = (pre / std::sqrt(2.0 - x1_2)) * rigel::fast_exp_scalar(Js[i] - node_max);
            const double f2 = (pre / std::sqrt(2.0 - x2_2)) * rigel::fast_exp_scalar(Js[6 - i] - node_max);
            const double fz_pair = f1 + f2;
            const double fs_pair = f1 * x1_2 + f2 * x2_2;
            kz += GK7_WK[i] * fz_pair;
            ks += GK7_WK[i] * fs_pair;
            if (i == 1) {
                gz += GK7_WG[0] * fz_pair;
                gs += GK7_WG[0] * fs_pair;
            }
        }
        // Flag if the exact DC upper bound exceeds the best sampled Kronrod node by more than PEAK_GAP_NATS.
        return GKPanel{seg, node_max, kz, ks, std::fabs(kz - gz), std::fabs(ks - gs), seg.ub > node_max + PEAK_GAP_NATS};
    };

    // First pass: evaluate the highest-ub segment first to tighten J_lb, then every remaining segment whose
    // exact DC upper bound lies within T_NATS (ε₆₄) of J_lb.
    W.panels.clear();
    size_t best_seg = 0;
    for (size_t i = 1; i < W.segs.size(); ++i) {
        if (W.segs[i].ub > W.segs[best_seg].ub) best_seg = i;
    }
    const GKPanel p0 = eval_panel(W.segs[best_seg]);
    double J_ref = p0.peak;
    if (J_ref > J_lb) J_lb = J_ref;
    W.panels.push_back(p0);
    for (size_t i = 0; i < W.segs.size(); ++i) {
        if (i == best_seg) continue;
        const auto& seg = W.segs[i];
        if (seg.ub < J_lb - T_NATS) continue;
        const GKPanel p = eval_panel(seg);
        if (p.peak > J_ref) J_ref = p.peak;
        if (J_ref > J_lb) J_lb = J_ref;
        W.panels.push_back(p);
    }

    // Adaptive refinement: resolve any live panel with ub − node_max > PEAK_GAP_NATS in best-first order of ub,
    // then refine panels with the largest embedded |K7 − G3| error estimate until total error <= GK_RTOL.
    double z_tot = 0.0, mp_tot = 0.0, mn_tot = 0.0;
    bool converged = false;
    int splits_used = 0;
    for (int splits = 0;; ++splits) {
        splits_used = splits;
        z_tot = mp_tot = mn_tot = 0.0;
        double ez_tot = 0.0, ep_tot = 0.0, en_tot = 0.0;
        for (const auto& p : W.panels) {
            if (p.peak < J_ref - T_NATS) continue;
            const double sc = rigel::fast_exp_scalar(p.peak - J_ref);
            const double z_i = p.kz * sc;
            const double s_i = p.ks * sc;
            const double o_i = std::max(0.0, 2.0 * z_i - s_i);
            z_tot += z_i;
            mp_tot += p.seg.left_half ? s_i : o_i;
            mn_tot += p.seg.left_half ? o_i : s_i;
            const double ez_i = p.ez * sc;
            const double es_i = p.es * sc;
            const double eo_i = 2.0 * ez_i + es_i;
            ez_tot += ez_i;
            ep_tot += p.seg.left_half ? es_i : eo_i;
            en_tot += p.seg.left_half ? eo_i : es_i;
        }

        const double z_scale = std::max(z_tot, std::numeric_limits<double>::min());
        const double mp_scale = std::max(mp_tot, MOMENT_FLOOR_RATIO * z_scale);
        const double mn_scale = std::max(mn_tot, MOMENT_FLOOR_RATIO * z_scale);

        // Select worst panel: any live panel with ub − node_max > PEAK_GAP_NATS takes priority in best-first
        // order of seg.ub; otherwise the panel with the largest relative |K7 − G3| error estimate.
        size_t worst = W.panels.size();
        double worst_score = 0.0;
        bool any_peak_gap = false;
        // A peak gap on an unsplittable panel still prevents convergence.
        // When the entire log integral is far from zero, even the spacing of
        // representable log values can exceed the error target (or the gap).
        const double resolution = eps * std::abs(J_ref);
        bool blocked_peak = false;

        const bool need_err = !(z_tot > 0.0 && ez_tot <= GK_RTOL * z_tot && ep_tot <= GK_RTOL * mp_scale &&
                                en_tot <= GK_RTOL * mn_scale);
        for (size_t i = 0; i < W.panels.size(); ++i) {
            const auto& p = W.panels[i];
            const bool live_gap = p.peak_gap && p.seg.ub >= J_lb - T_NATS;
            if (p.seg.b - p.seg.a <= MIN_PANEL_ULP * eps || (live_gap && p.seg.ub - p.peak <= resolution)) {
                blocked_peak |= live_gap;
                continue;
            }
            if (live_gap) {
                const double score = p.seg.ub;
                if (!any_peak_gap || score > worst_score) {
                    any_peak_gap = true;
                    worst_score = score;
                    worst = i;
                }
            } else if (!any_peak_gap && need_err && p.peak >= J_ref - T_NATS) {
                const double sc = rigel::fast_exp_scalar(p.peak - J_ref);
                const double ez_i = p.ez * sc;
                const double es_i = p.es * sc;
                const double eo_i = 2.0 * ez_i + es_i;
                const double ep_i = p.seg.left_half ? es_i : eo_i;
                const double en_i = p.seg.left_half ? eo_i : es_i;
                const double score = std::max({ez_i / z_scale, ep_i / mp_scale, en_i / mn_scale});
                if (score > worst_score) {
                    worst_score = score;
                    worst = i;
                }
            }
        }
        if (!any_peak_gap) {
            if (blocked_peak) break;
            if (!need_err) {
                converged = resolution < GK_RTOL;
                break;
            }
            // Further refinement below the log-value resolution cannot
            // establish the requested tolerance. Return the best estimate.
            if (resolution >= GK_RTOL && ez_tot <= resolution * z_scale &&
                ep_tot <= resolution * mp_scale && en_tot <= resolution * mn_scale) break;
        }
        // If either the split cap or the machine-epsilon panel width floor (worst == W.panels.size()) stops
        // refinement before reaching GK_RTOL, the row returns its best accumulated G3-K7 (peak, mass, m_pos, m_neg)
        // from the refined panels with `converged = false` and increments `W.unconverged_rows` (logged by sweep.py).
        if (splits >= max_splits || worst == W.panels.size()) break;

        // Bisect the worst knot-free panel at its midpoint xm, updating exact DC upper bounds.
        const KnotSeg seg = W.panels[worst].seg;
        const double xm = 0.5 * (seg.a + seg.b);
        const double xm2 = xm * xm;
        const double Sm = eval_strand(seg.left_half, xm2);
        ProfileValues mid_profile;
        if (steep_profile(seg)) {
            mid_profile = from_endpoints(seg, xm - seg.a, seg.b - xm);
        } else {
            mid_profile.small = seg.ss != 0.0 ? (seg.as + seg.ss * std::log(xm)) : seg.as;
            mid_profile.big = seg.sb != 0.0 ? (seg.ab + seg.sb * std::log(2.0 - xm2)) : seg.ab;
        }
        const auto [psm, pbm] = mid_profile;
        const double Jm = Sm + psm + pbm;
        if (Jm > J_lb) J_lb = Jm;
        const KnotSeg sl{seg.a, xm, seg.Sa, seg.psa, seg.pba, Sm, psm, pbm,
                         dc_ub(seg.left_half, seg.a, xm, seg.Sa, seg.psa, seg.pba, Sm, psm, pbm, seg.ss, seg.sb),
                         seg.as, seg.ab, seg.ss, seg.sb, seg.left_half};
        const KnotSeg sr{xm, seg.b, Sm, psm, pbm, seg.Sb, seg.psb, seg.pbb,
                         dc_ub(seg.left_half, xm, seg.b, Sm, psm, pbm, seg.Sb, seg.psb, seg.pbb, seg.ss, seg.sb),
                         seg.as, seg.ab, seg.ss, seg.sb, seg.left_half};
        const GKPanel pl = eval_panel(sl);
        const GKPanel pr = eval_panel(sr);
        if (pl.peak > J_ref) J_ref = pl.peak;
        if (pr.peak > J_ref) J_ref = pr.peak;
        if (J_ref > J_lb) J_lb = J_ref;
        W.panels[worst] = pl;
        W.panels.push_back(pr);
    }

    if (splits_used > W.max_splits_used) W.max_splits_used = splits_used;
    if (std::isfinite(J_ref) && z_tot > 0.0) {
        res.finite = true;
        res.converged = converged;
        res.splits_used = splits_used;
        res.peak = J_ref;
        res.mass = z_tot;
        res.m_pos = mp_tot;
        res.m_neg = mn_tot;
        if (!converged) ++W.unconverged_rows;
    }
    return res;
}

// Fill one λ row's Kt continuous tilt nodes and log-weights for `psi_cube` using the exact same `gk7_integrate`
// engine: sort accepted G3-K7 panels in ascending τ, collect their Kronrod nodes, and emit exact 2-node
// moment-preserving pairs across Kt/2 groups.
inline void joint_tilt_row(const Grid& g, const SlotInputs& s, double n, int k,
                           double log_sr, JointTiltScratch& W, double* tk, double* wk) {
    const int Kt = g.n_tilt;
    const double fg = g.fg[k], f_act = 1.0 - fg;
    const double c_k = g.log_half_f_act[k] + log_sr;
    if (!std::isfinite(c_k)) {
        strand_tilt_row(s.u_pos, n, fg, g.kappa, Kt, tk, wk);
        return;
    }

    const GKResult gk = gk7_integrate(g, s, n, k, log_sr, W);
    if (!gk.finite) {
        strand_tilt_row(s.u_pos, n, fg, g.kappa, Kt, tk, wk);
        if (W.hard_support) std::fill_n(wk, Kt, NEG_INF);
        return;
    }

    const double a = f_act * (g.kappa - 0.5);
    const bool has_strand = n > 0.0 && a != 0.0;
    const double s_const = has_strand ? 0.0 : strand_term(s.u_pos, n, 0.5);

    // Sort accepted panels in ascending τ: left-half panels ascending in x, then right-half panels descending in x.
    std::sort(W.panels.begin(), W.panels.end(), [](const GKPanel& u, const GKPanel& v) {
        if (u.seg.left_half != v.seg.left_half) return u.seg.left_half;
        return u.seg.left_half ? (u.seg.a < v.seg.a) : (u.seg.b > v.seg.b);
    });

    // Collect the 7 Kronrod nodes (ascending in τ) across every live accepted panel.
    W.nodes.clear();
    bool steep = false;
    for (const auto& p : W.panels) {
        if (p.peak < gk.peak - T_NATS) continue;
        const KnotSeg& seg = p.seg;
        const double mid = 0.5 * (seg.a + seg.b), half = 0.5 * (seg.b - seg.a);
        const double pre = TWO_OVER_PI * half;
        for (int idx = 0; idx < 7; ++idx) {
            const int ord = seg.left_half ? idx : (6 - idx);
            const double off = kronrod_offset(ord);
            const double w_k = ord <= 3 ? GK7_WK[ord] : GK7_WK[6 - ord];
            const double x = mid + half * off;
            const double x2 = x * x;
            const double tv = std::clamp(seg.left_half ? (x2 - 1.0) : (1.0 - x2), -1.0, 1.0);
            const double strand = has_strand ? strand_term(s.u_pos, n, 0.5 + a * tv) : s_const;
            double jv;
            if (steep_profile(seg)) {
                steep = true;
                const auto v = from_endpoints(seg, half * (1.0 + off), half * (1.0 - off));
                jv = strand + v.small + v.big;
            } else {
                jv = strand + seg.as + seg.ab;
                if (seg.ss != 0.0) jv += seg.ss * std::log(x);
                if (seg.sb != 0.0) jv += seg.sb * std::log(2.0 - x2);
            }
            if (!std::isfinite(jv)) continue;
            W.nodes.push_back({tv, jv, (pre * w_k) / std::sqrt(2.0 - x2)});
        }
    }
    if (W.nodes.empty()) {
        strand_tilt_row(s.u_pos, n, fg, g.kappa, Kt, tk, wk);
        if (W.hard_support) std::fill_n(wk, Kt, NEG_INF);
        return;
    }

    // The diagnostic cube adds the delivered row again at the stored (rounded)
    // tilt. Subtract that same value when turning exact panel mass into a weight.
    auto stored_joint = [&](const JointTiltScratch::Node& node) {
        if (!steep) return node.joint;
        const auto& row = *s.row;
        double v = has_strand ? strand_term(s.u_pos, n, 0.5 + a * node.tau) : s_const;
        for (int sign : {1, -1}) {
            const double* prof = sign > 0 ? row.pos : row.neg;
            if (!prof) continue;
            const double u = g.log_half_f_act[k] + std::log1p(sign * node.tau) + log_sr;
            const auto& slopes = sign > 0 ? W.slopes_pos : W.slopes_neg;
            const auto& finite = sign > 0 ? W.finite_pos : W.finite_neg;
            v += eval_profile_at(u, row.u, prof, slopes, finite, row.knots, W.uniform_u, W.inv_du);
        }
        return std::isfinite(v) ? v : node.joint;
    };

    const size_t groups = static_cast<size_t>(Kt / 2);
    if (W.nodes.size() < groups) {
        // Replicate nodes across `groups` slots with exact weight division so every psi_cube column is finite.
        const size_t N0 = W.nodes.size();
        std::vector<JointTiltScratch::Node> expanded;
        expanded.reserve(groups);
        for (size_t i = 0; i < N0; ++i) {
            const size_t copies = ((i + 1) * groups) / N0 - (i * groups) / N0;
            JointTiltScratch::Node nd = W.nodes[i];
            nd.weight /= static_cast<double>(copies);
            for (size_t c = 0; c < copies; ++c) expanded.push_back(nd);
        }
        W.nodes.swap(expanded);
    }
    const size_t N = W.nodes.size();
    for (size_t group = 0; group < groups; ++group) {
        const size_t begin = group * N / groups;
        const size_t end = (group + 1) * N / groups;
        const size_t first = 2 * group;
        if (begin >= end) {
            tk[first] = tk[first + 1] = W.nodes.back().tau;
            wk[first] = wk[first + 1] = NEG_INF;
            continue;
        }
        double peak = NEG_INF;
        for (size_t i = begin; i < end; ++i) {
            if (W.nodes[i].joint > peak) peak = W.nodes[i].joint;
        }
        const double origin = W.nodes[begin].tau;
        double total = 0.0, moment = 0.0;
        for (size_t i = begin; i < end; ++i) {
            const double m_i = W.nodes[i].weight * rigel::fast_exp_scalar(W.nodes[i].joint - peak);
            total += m_i;
            moment += m_i * (W.nodes[i].tau - origin);
        }
        if (!(total > 0.0)) {
            tk[first] = tk[first + 1] = origin;
            wk[first] = wk[first + 1] = NEG_INF;
            continue;
        }
        const double mean = std::clamp(origin + moment / total, origin, W.nodes[end - 1].tau);
        const auto hi = std::lower_bound(W.nodes.begin() + begin, W.nodes.begin() + end, mean,
                                         [](const JointTiltScratch::Node& v, double tau) { return v.tau < tau; });
        const auto lo = hi == W.nodes.begin() + begin ? hi : hi - 1;
        const double log_mass = peak + std::log(total);
        if (hi->tau == mean || hi->tau == lo->tau) {
            tk[first] = tk[first + 1] = hi->tau;
            wk[first] = wk[first + 1] = (log_mass - stored_joint(*hi)) - LOG_2;
        } else {
            const double q = (mean - lo->tau) / (hi->tau - lo->tau);
            tk[first] = lo->tau;
            tk[first + 1] = hi->tau;
            wk[first] = (log_mass - stored_joint(*lo)) + std::log1p(-q);
            wk[first + 1] = (log_mass - stored_joint(*hi)) + std::log(q);
        }
    }
    if (Kt % 2) {
        tk[Kt - 1] = tk[Kt - 2];
        wk[Kt - 2] -= LOG_2;
        wk[Kt - 1] = wk[Kt - 2];
    }
}

// The tilt grid of one slot's cube, (K, C): a single-strand slot's one column is its live strand (τ = ±1); an AMBIG
// slot's are, per λ cell, the continuous tilt nodes with their quadrature log-weights − log π, then the two atoms
// τ = ±1 at log-weight 0. `log_w` arrives zeroed.
inline void tilt_grid(const Grid& g, const SlotInputs& s, bool ambig, double n,
                      double* tau, double* log_w, JointTiltScratch& W) {
    const int K = g.K, C = g.columns(ambig);
    if (!ambig) {
        const double t = s.ap && !s.an ? 1.0 : -1.0;
        for (int k = 0; k < K; ++k) tau[k] = t;
        return;
    }
    const int Kt = g.n_tilt;
    const bool has_delivered = s.row != nullptr && (s.row->pos != nullptr || s.row->neg != nullptr);
    auto strand_only = [&]() {
        for (int k = 0; k < K; ++k) {
            double* tk = tau + static_cast<size_t>(k) * C;
            double* wk = log_w + static_cast<size_t>(k) * C;
            strand_tilt_row(s.u_pos, n, g.fg[k], g.kappa, Kt, tk, wk);
            tk[Kt] = 1.0; tk[Kt + 1] = -1.0;
            wk[Kt] = 0.0; wk[Kt + 1] = 0.0;
        }
    };
    if (!has_delivered) {
        strand_only();
        return;
    }
    const Delivered& row = *s.row;
    const double log_sr = delivered_log_scale(row);
    if (!std::isfinite(log_sr) || !prep_delivered_slot(row, W)) {
        strand_only();
        return;
    }
    for (int k = 0; k < K; ++k) {
        double* tk = tau + static_cast<size_t>(k) * C;
        double* wk = log_w + static_cast<size_t>(k) * C;
        joint_tilt_row(g, s, n, k, log_sr, W, tk, wk);
        tk[Kt] = 1.0; tk[Kt + 1] = -1.0;  // the tilt atom: pure +, pure −, at log-weight 0
        wk[Kt] = 0.0; wk[Kt + 1] = 0.0;
    }
}

// The delivered RNA level row's map onto the cube, added to ψ: each held profile read at the density every cell
// implies, f_s·n/a_r relative to ρ_ref, summed over the strands and max-normalised over the whole cube.
inline double add_delivered_row(const Grid& g, const Delivered& row, int C, const double* tau, double* psi) {
    const int K = g.K;
    const size_t cells = static_cast<size_t>(K) * C;
    std::vector<double> rv(cells, 0.0), u(cells), r(cells);
    const double log_sr = delivered_log_scale(row);
    for (int strand = 0; strand < 2; ++strand) {
        const double* prof = strand == 0 ? row.pos : row.neg;
        if (prof == nullptr) continue;
        const double sign = strand == 0 ? 1.0 : -1.0;
        for (int k = 0; k < K; ++k) {
            const double f_act = 1.0 - g.fg[k];
            for (int t = 0; t < C; ++t) {
                const size_t at = static_cast<size_t>(k) * C + t;
                u[at] = std::log(0.5 * f_act) + std::log1p(sign * tau[at]) + log_sr;
            }
        }
        // every cell at once: a row's cells ascend along its tilt nodes, which the interpolation walks
        interp_profile(u.data(), cells, row.u, prof, row.knots, r.data());
        for (size_t at = 0; at < cells; ++at) rv[at] += r[at];
    }
    double rmax = NEG_INF;
    for (size_t at = 0; at < cells; ++at) rmax = std::max(rmax, rv[at]);
    if (std::isfinite(rmax)) {
        for (size_t at = 0; at < cells; ++at) psi[at] += rv[at] - rmax;
        // At zero RNA both log levels are -inf. Interpolation extends each profile by its first value.
        return (row.pos ? row.pos[0] : 0.0) + (row.neg ? row.neg[0] : 0.0) - rmax;
    }
    for (size_t at = 0; at < cells; ++at) psi[at] = NEG_INF;
    return NEG_INF;
}

// ψ over one slot's (K, C) cube, with the tilt and the two strand-fraction grids beside it; C = 1 for a
// single-strand slot, n_tilt + 2 at an AMBIG one. Every buffer is K·C long.
inline double slot_cube(const Grid& g, const SlotInputs& s, bool ambig, double* psi, double* f_pos, double* f_neg,
                        double* tau, Scratch& S) {
    const int K = g.K, C = g.columns(ambig);
    const double n = s.u_pos + s.u_neg;
    S.log_w.assign(static_cast<size_t>(K) * C, 0.0);
    double* log_w = S.log_w.data();
    tilt_grid(g, s, ambig, n, tau, log_w, S.tilt);
    // With no strand information p is identically 1/2, even at intermediate tilts. Evaluate
    // once per slot, avoiding both logarithms and roundoff in the reconstructed p at every cell.
    const bool neutral = g.kappa == 0.5;
    const double constant = neutral ? strand_term(s.u_pos, n, 0.5) : 0.0;
    // ψ before the delivered level row and the weights: strand + the Jeffreys arms + the fitted arm at the cell's
    // density + an intron's abundance row, the spliced-flux row and the delivered composition row
    const Arm* active = s.has_arm ? g.active_arm(s.use_exon_arm) : nullptr;
    for (int k = 0; k < K; ++k) {
        const double fg = g.fg[k], f_act = 1.0 - fg;
        const double delivered = s.row_prior ? s.row_prior[k] : 0.0;
        const double base = g.jeffreys[k] + (active ? active->at(g.log_frac[k], s.arm_shift) : 0.0) +
                            (s.intron_row ? s.intron_row[k] : 0.0) +
                            (s.sj_row ? s.sj_row[k] : 0.0) + delivered;
        for (int t = 0; t < C; ++t) {
            const size_t at = static_cast<size_t>(k) * C + t;
            const double tv = tau[at];
            f_pos[at] = f_act * (1.0 + tv) / 2.0;
            f_neg[at] = f_act * (1.0 - tv) / 2.0;
            if (neutral) {
                psi[at] = constant + base;
            } else {
                const double p = 0.5 * fg + g.kappa * f_pos[at] + (1.0 - g.kappa) * f_neg[at];
                psi[at] = strand_term(s.u_pos, n, p) + base;
            }
        }
    }
    double delivered_at_one = 0.0;
    if (s.row != nullptr && (s.row->pos != nullptr || s.row->neg != nullptr))
        delivered_at_one = add_delivered_row(g, *s.row, C, tau, psi);
    // the weights, and the witness: a held level on a strand certifies that the strand carries RNA, so the atom that
    // puts all the RNA on the other strand is excluded
    int tilt_mass = 1;  // the continuous tilt has unit mass over its full window at f_g = 1
    if (ambig) {
        const int Kt = g.n_tilt;
        for (size_t at = 0; at < static_cast<size_t>(K) * C; ++at) psi[at] += log_w[at];
        const bool exclude_plus = s.row && s.row->neg;
        const bool exclude_minus = s.row && s.row->pos;
        tilt_mass += static_cast<int>(!exclude_plus) + static_cast<int>(!exclude_minus);
        if (exclude_plus || exclude_minus) {
            for (int k = 0; k < K; ++k) {
                if (exclude_plus) psi[static_cast<size_t>(k) * C + Kt] = NEG_INF;
                if (exclude_minus) psi[static_cast<size_t>(k) * C + Kt + 1] = NEG_INF;
            }
        }
    }
    if (s.atom == NEG_INF) return NEG_INF;
    // The endpoint predicts p=1/2 on every strand. The sampled composition message extends by its last
    // value. All analytic factors and the RNA-level profiles have their own endpoint evaluations.
    return strand_term(s.u_pos, n, 0.5) + (active ? active->at(0.0, s.arm_shift) : 0.0)
        + s.intron_at_one + s.sj_at_one + (s.row_prior ? s.row_prior[K - 1] : 0.0) + delivered_at_one + std::log(tilt_mass);
}

// ---- the read-out ---------------------------------------------------------------------------------------

// a quantile of a continuous λ posterior, read on λ's midpoint edges and mapped through σ: the grid mass
// as a histogram, the crossing bin interpolated; a posterior with no mass reads the bin the empty CDF leaves it in
inline double posterior_quantile(const double* post, const double* lam, int K, std::vector<double>& cdf,
                                 double quantile = 0.5) {
    double tot = 0.0;
    for (int k = 0; k < K; ++k) tot += post[k];
    const double scale = tot > 0.0 ? 1.0 / tot : 1.0;
    cdf.resize(K + 1);
    cdf[0] = 0.0;
    double acc = 0.0;
    for (int k = 0; k < K; ++k) {
        acc += post[k] * scale;
        cdf[k + 1] = acc;
    }
    int below = 0;
    for (int k = 0; k <= K; ++k) if (cdf[k] < quantile) ++below;
    const int j = std::clamp(below, 1, K);
    const double lo = cdf[j - 1], hi = cdf[j], span = hi - lo;
    const double t = span > 0.0 ? std::clamp((quantile - lo) / span, 0.0, 1.0) : 0.5;
    auto edge = [&](int e) {  // the histogram edges on the uniform λ lattice, the outer half-bins mirrored
        if (e == 0) return lam[0] - 0.5 * (lam[1] - lam[0]);
        if (e == K) return lam[K - 1] + 0.5 * (lam[K - 1] - lam[K - 2]);
        return 0.5 * (lam[e - 1] + lam[e]);
    };
    const double e0 = edge(j - 1), e1 = edge(j);
    return sigmoid(e0 + t * (e1 - e0));
}

// the composition as the image of ψ's two parameters: the RNA total is 1 − f_g exactly, the share w_+ is
// clamped and restricted to the admissible strands
inline void compose(double f_g, double w_pos, bool ap, bool an, double& f_pos, double& f_neg) {
    const double fr = 1.0 - f_g;
    double w = std::clamp(w_pos, 0.0, 1.0);
    if (!(ap && an)) w = ap ? 1.0 : 0.0;
    f_pos = ap ? fr * w : 0.0;
    f_neg = an ? fr * (1.0 - w) : 0.0;
}

struct Slab {
    double atom_logodds, w_pos;
    bool valid;
};

// Evaluate the ψ cube and leave its normalized θ-marginal on the λ grid in S.post_lam.
inline Slab marginalize(const Grid& g, const SlotInputs& s, Scratch& S, RowStore* kept) {
    const bool ambig = s.ap && s.an;
    const int K = g.K, C = g.columns(ambig);
    const bool has_delivered = s.row != nullptr && (s.row->pos != nullptr || s.row->neg != nullptr);
    double m = NEG_INF, at_one = NEG_INF;
    double z = 0.0, m_pos = 0.0, m_neg = 0.0;
    bool solved_direct = false;

    // Direct G3-K7 solve for AMBIG delivered slots: skips rows whose exact upper bound is > 50 nats below
    // an already-evaluated live row and integrates live rows directly without materializing a (K, C) cube.
    if (ambig && has_delivered) {
        const Delivered& row = *s.row;
        const double log_sr = delivered_log_scale(row);
        if (std::isfinite(log_sr)) {
            const bool any_feature = prep_delivered_slot(row, S.tilt);
            if (any_feature) {
                const double n = s.u_pos + s.u_neg;
                const int U = row.knots;
                const double u_lo = row.u[0], u_hi = row.u[U - 1];
                const double p_obs = n > 0.0 ? s.u_pos / n : 0.5;
                const double kap_m_half = std::fabs(g.kappa - 0.5);
                const double LOG_4 = 2.0 * LOG_2;
                const bool uniform = S.tilt.uniform_u;
                const double inv_du = S.tilt.inv_du;

                S.row_base.resize(K);
                S.row_ub.resize(K);
                S.row_hint.resize(K);
                S.row_ord.resize(K);
                const Arm* active = s.has_arm ? g.active_arm(s.use_exon_arm) : nullptr;
                bool valid_ub = true;
                for (int k = 0; k < K; ++k) {
                    const double fg = g.fg[k], f_act = 1.0 - fg;
                    const double delivered = s.row_prior ? s.row_prior[k] : 0.0;
                    const double base = g.jeffreys[k] + (active ? active->at(g.log_frac[k], s.arm_shift) : 0.0) +
                                        (s.intron_row ? s.intron_row[k] : 0.0) +
                                        (s.sj_row ? s.sj_row[k] : 0.0) + delivered;
                    const double a_k = f_act * (g.kappa - 0.5);
                    const double half_span = f_act * kap_m_half;
                    const double p_best = std::clamp(p_obs, 0.5 - half_span, 0.5 + half_span);
                    const double S_max = strand_term(s.u_pos, n, p_best);
                    auto prefix_ub = [&](const double* prof, const std::vector<double>& pmax, double x) -> double {
                        if (x <= u_lo) return prof[0];
                        if (x >= u_hi) return pmax[U - 1];
                        const int j = find_u_interval(x, row.u, U, uniform, inv_du);
                        return pmax[j + 1];
                    };
                    auto range_ub = [&](const double* prof, const std::vector<double>& sl,
                                        const std::vector<uint8_t>& fn, double ua, double ub_x) -> double {
                        if (ub_x <= u_lo) return prof[0];
                        if (ua >= u_hi) return prof[U - 1];
                        double r = std::max(eval_profile_at(ua, row.u, prof, sl, fn, U, uniform, inv_du),
                                            eval_profile_at(ub_x, row.u, prof, sl, fn, U, uniform, inv_du));
                        const int j0 = ua <= u_lo ? 0 : (find_u_interval(ua, row.u, U, uniform, inv_du) + 1);
                        const int j1 = ub_x >= u_hi ? (U - 1) : find_u_interval(ub_x, row.u, U, uniform, inv_du);
                        for (int j = j0; j <= j1; ++j) if (prof[j] > r) r = prof[j];
                        return r;
                    };
                    const double c_k = g.log_half_f_act[k] + log_sr;
                    const double u_cap = c_k + LOG_2;
                    double del_ub = 0.0;
                    if (!std::isfinite(c_k)) {
                        if (row.pos != nullptr) del_ub += c_k > 0.0 ? S.tilt.prefix_max_pos[U - 1] : row.pos[0];
                        if (row.neg != nullptr) del_ub += c_k > 0.0 ? S.tilt.prefix_max_neg[U - 1] : row.neg[0];
                    } else if (row.pos != nullptr && row.neg != nullptr) {
                        // Since (1 + τ) + (1 − τ) = 2, at least one strand lies in [c_k, c_k + log 2].
                        const double p_lo = prefix_ub(row.pos, S.tilt.prefix_max_pos, c_k);
                        const double n_lo = prefix_ub(row.neg, S.tilt.prefix_max_neg, c_k);
                        const double p_hi = range_ub(row.pos, S.tilt.slopes_pos, S.tilt.finite_pos, c_k, u_cap);
                        const double n_hi = range_ub(row.neg, S.tilt.slopes_neg, S.tilt.finite_neg, c_k, u_cap);
                        del_ub = std::max(p_hi + n_lo, p_lo + n_hi);
                    } else if (row.pos != nullptr) {
                        del_ub = prefix_ub(row.pos, S.tilt.prefix_max_pos, u_cap);
                    } else if (row.neg != nullptr) {
                        del_ub = prefix_ub(row.neg, S.tilt.prefix_max_neg, u_cap);
                    }
                    const double ub = base + S_max + del_ub + LOG_4;
                    if (std::isnan(ub) || ub == std::numeric_limits<double>::infinity()) {
                        valid_ub = false;
                        break;
                    }
                    const double tau_h =
                        (n > 0.0 && a_k != 0.0) ? std::clamp((p_obs - 0.5) / a_k, -HINT_TAU_CLIP, HINT_TAU_CLIP) : 0.0;
                    double hint = base + strand_term(s.u_pos, n, 0.5 + a_k * tau_h);
                    if (std::isfinite(c_k)) {
                        if (row.pos != nullptr)
                            hint += eval_profile_at(c_k + std::log(1.0 + tau_h), row.u, row.pos, S.tilt.slopes_pos,
                                                    S.tilt.finite_pos, U, uniform, inv_du);
                        if (row.neg != nullptr)
                            hint += eval_profile_at(c_k + std::log(1.0 - tau_h), row.u, row.neg, S.tilt.slopes_neg,
                                                    S.tilt.finite_neg, U, uniform, inv_du);
                    }
                    S.row_base[k] = base;
                    S.row_ub[k] = ub;
                    S.row_hint[k] = std::isnan(hint) ? NEG_INF : hint;  // std::sort needs a strict weak order
                    S.row_ord[k] = k;
                }

                if (valid_ub) {
                    std::sort(S.row_ord.begin(), S.row_ord.end(),
                              [&](int a_idx, int b_idx) { return S.row_hint[a_idx] > S.row_hint[b_idx]; });
                    const bool exclude_plus = row.neg != nullptr;
                    const bool exclude_minus = row.pos != nullptr;
                    const int tilt_mass = 1 + static_cast<int>(!exclude_plus) + static_cast<int>(!exclude_minus);

                    S.live_rows.clear();
                    double M_lb = NEG_INF;
                    for (int idx = 0; idx < K; ++idx) {
                        const int k = S.row_ord[idx];
                        if (std::isfinite(M_lb) && S.row_ub[k] < M_lb - DEAD_ROW_NATS) continue;
                        const double fg = g.fg[k], f_act = 1.0 - fg;
                        const double base = S.row_base[k];
                        const double c_k = g.log_half_f_act[k] + log_sr;

                        double r_peak = NEG_INF, r_z = 0.0, r_mp = 0.0, r_mn = 0.0;
                        if (std::isfinite(c_k)) {
                            GKResult gk;
                            if (kept != nullptr && (kept->state[k] & RowStore::KEPT)) {
                                const uint8_t st = kept->state[k];
                                const double* v = kept->val + 4 * static_cast<size_t>(k);
                                gk.finite = st & RowStore::FINITE;
                                gk.converged = st & RowStore::CONVERGED;
                                gk.splits_used = kept->splits[k];
                                gk.peak = v[0];
                                gk.mass = v[1];
                                gk.m_pos = v[2];
                                gk.m_neg = v[3];
                                // the count a fresh integral would make (`gk7_integrate`)
                                if (gk.finite && !gk.converged) ++S.tilt.unconverged_rows;
                                ++*kept->tally;
                            } else {
                                gk = gk7_integrate(g, s, n, k, log_sr, S.tilt);
                                if (kept != nullptr) {
                                    double* v = kept->val + 4 * static_cast<size_t>(k);
                                    v[0] = gk.peak;
                                    v[1] = gk.mass;
                                    v[2] = gk.m_pos;
                                    v[3] = gk.m_neg;
                                    kept->splits[k] = static_cast<uint8_t>(gk.splits_used);
                                    kept->state[k] = RowStore::KEPT | (gk.finite ? RowStore::FINITE : 0) |
                                                     (gk.converged ? RowStore::CONVERGED : 0);
                                    ++*kept->fresh;
                                }
                            }
                            if (gk.finite) {
                                r_peak = gk.peak + base;
                                r_z = gk.mass;
                                r_mp = 0.5 * f_act * gk.m_pos;
                                r_mn = 0.5 * f_act * gk.m_neg;
                            }
                        } else {
                            const int Kt = g.n_tilt;
                            double del_const = 0.0;
                            if (row.pos != nullptr) del_const += c_k > 0.0 ? row.pos[U - 1] : row.pos[0];
                            if (row.neg != nullptr) del_const += c_k > 0.0 ? row.neg[U - 1] : row.neg[0];
                            if (std::isfinite(del_const)) {
                                std::vector<double> tk(Kt), wk(Kt);
                                strand_tilt_row(s.u_pos, n, fg, g.kappa, Kt, tk.data(), wk.data());
                                for (int t = 0; t < Kt; ++t) {
                                    if (wk[t] == NEG_INF) continue;
                                    const double val =
                                        strand_term(s.u_pos, n, 0.5) + base + del_const + wk[t];
                                    if (!std::isfinite(val)) continue;
                                    if (r_z == 0.0) { r_peak = val; r_z = 1.0; }
                                    else if (val > r_peak) {
                                        r_z = r_z * rigel::fast_exp_scalar(r_peak - val) + 1.0;
                                        r_peak = val;
                                    } else {
                                        r_z += rigel::fast_exp_scalar(val - r_peak);
                                    }
                                }
                            }
                        }

                        auto add_atom = [&](double tv, double fp_a, double fn_a) {
                            const double p = 0.5 * fg + g.kappa * fp_a + (1.0 - g.kappa) * fn_a;
                            double del_a = 0.0;
                            if (!std::isfinite(c_k)) {
                                if (row.pos != nullptr) del_a += c_k > 0.0 ? row.pos[U - 1] : row.pos[0];
                                if (row.neg != nullptr) del_a += c_k > 0.0 ? row.neg[U - 1] : row.neg[0];
                            } else {
                                const double u_cap = c_k + LOG_2;
                                if (row.pos != nullptr) {
                                    del_a += tv > 0.0 ? eval_profile_at(u_cap, row.u, row.pos, S.tilt.slopes_pos,
                                                                        S.tilt.finite_pos, U, uniform, inv_du)
                                                      : row.pos[0];
                                }
                                if (row.neg != nullptr) {
                                    del_a += tv < 0.0 ? eval_profile_at(u_cap, row.u, row.neg, S.tilt.slopes_neg,
                                                                        S.tilt.finite_neg, U, uniform, inv_du)
                                                      : row.neg[0];
                                }
                            }
                            const double val = strand_term(s.u_pos, n, p) + base + del_a;
                            if (!std::isfinite(val)) return;
                            if (r_z == 0.0) {
                                r_peak = val; r_z = 1.0; r_mp = fp_a; r_mn = fn_a;
                            } else if (val > r_peak) {
                                const double sc = rigel::fast_exp_scalar(r_peak - val);
                                r_z = r_z * sc + 1.0; r_mp = r_mp * sc + fp_a; r_mn = r_mn * sc + fn_a;
                                r_peak = val;
                            } else {
                                const double w = rigel::fast_exp_scalar(val - r_peak);
                                r_z += w; r_mp += w * fp_a; r_mn += w * fn_a;
                            }
                        };
                        if (!exclude_plus) add_atom(1.0, f_act, 0.0);
                        if (!exclude_minus) add_atom(-1.0, 0.0, f_act);

                        if (std::isfinite(r_peak) && r_z > 0.0) {
                            S.live_rows.push_back({k, r_peak, r_z, r_mp, r_mn});
                            const double lse = r_peak + std::log(r_z);
                            if (lse > M_lb) M_lb = lse;
                        }
                    }

                    if (std::isfinite(M_lb) && !S.live_rows.empty()) {
                        m = NEG_INF;
                        for (const auto& lr : S.live_rows) if (lr.peak > m) m = lr.peak;
                        S.post_lam.assign(K, 0.0);
                        for (const auto& lr : S.live_rows) {
                            const double sc = rigel::fast_exp_scalar(lr.peak - m);
                            const double rk = lr.r_z * sc;
                            S.post_lam[lr.k] = rk;
                            z += rk;
                            m_pos += lr.r_mp * sc;
                            m_neg += lr.r_mn * sc;
                        }
                        if (s.atom > NEG_INF) {
                            const double del_at_one =
                                (row.pos ? row.pos[0] : 0.0) + (row.neg ? row.neg[0] : 0.0);
                            at_one = strand_term(s.u_pos, n, 0.5) +
                                     (active ? active->at(0.0, s.arm_shift) : 0.0) + s.intron_at_one + s.sj_at_one +
                                     (s.row_prior ? s.row_prior[K - 1] : 0.0) + del_at_one +
                                     std::log(static_cast<double>(tilt_mass));
                        }
                        solved_direct = true;
                    }
                }
            }
        }
    }

    if (!solved_direct) {
        const size_t cells = static_cast<size_t>(K) * C;
        S.psi.resize(cells); S.f_pos.resize(cells); S.f_neg.resize(cells); S.tau.resize(cells);
        at_one = slot_cube(g, s, ambig, S.psi.data(), S.f_pos.data(), S.f_neg.data(), S.tau.data(), S);
        // one posterior over the cube (max-shifted), its θ-marginal per λ, the RNA-mass moments
        m = NEG_INF;
        for (size_t at = 0; at < cells; ++at) if (S.psi[at] > m) m = S.psi[at];
        if (!std::isfinite(m)) m = 0.0;
        S.post_lam.assign(K, 0.0);
        for (size_t at = 0; at < cells; ++at) S.psi[at] -= m;
        rigel::fast_exp_inplace(S.psi.data(), cells);  // the cube's weights, in place of ψ
        for (int k = 0; k < K; ++k) {
            double row_sum = 0.0;
            for (int t = 0; t < C; ++t) {
                const size_t at = static_cast<size_t>(k) * C + t;
                const double p = S.psi[at];
                row_sum += p;
                m_pos += p * S.f_pos[at];
                m_neg += p * S.f_neg[at];
            }
            S.post_lam[k] = row_sum;
            z += row_sum;
        }
    }

    // Keep the two supports distinct. Log evidence remains meaningful even for a null many thousands
    // of nats below the best cell. Its log f_g is zero, so only the slab contributes to the moments.
    const double odds = s.atom > NEG_INF && z > 0.0
        ? (at_one - m) + s.atom + g.log_reference_coverage - std::log(z) : NEG_INF;
    const double inv_z = z > 0.0 ? 1.0 / z : 0.0;
    for (int k = 0; k < K; ++k) S.post_lam[k] *= inv_z;
    m_pos *= inv_z; m_neg *= inv_z;
    const double rna = m_pos + m_neg;
    return {odds, rna > 0.0 ? m_pos / rna : 0.5, z > 0.0};
}

// A narrow conditional posterior can fit between two λ nodes. Keep the atom's odds and the
// incoming messages on the original lattice. Re-evaluate only the conditional RNA slab on
// the occupied interval. This leaves the delivered profiles on
// their own log-rate axis and the density landscape on its fitted axis.
struct Readout {
    double fg, variance, w_pos;
};

inline Readout read_slab(const Grid& g, Scratch& S, double w_pos, double atom_logodds) {
    const double slab = sigmoid(-atom_logodds);
    const double fg = atom_logodds > 0.0 ? 1.0 :
        posterior_quantile(S.post_lam.data(), g.lam, g.K, S.cdf, 0.5 / slab);
    double e1 = 0.0, e2 = 0.0;
    for (int k = 0; k < g.K; ++k) {
        const double lf = g.log_fg[k];
        e1 += S.post_lam[k] * lf;
        e2 += S.post_lam[k] * (lf * lf);
    }
    return {fg, std::max(slab * (e2 - slab * e1 * e1), 0.0), w_pos};
}

// Bracket all occupied cells, including other modes, with one guard node on either
// side. Do not crop a peak against a domain edge. Subdivision retains the original
// knots exactly, including sharp corners in a transferred log likelihood.
inline void fill_local_grid(const std::vector<double>& post, const double* lam, double peak_cut,
                            std::vector<double>& grid) {
    grid.clear();
    constexpr double tail_mass = 1e-12;
    if (*std::max_element(post.begin(), post.end()) < peak_cut) return;
    const int K = static_cast<int>(post.size());
    int left = 0, right = K - 1;
    double lt = post[left], rt = post[right];
    while (left + 1 < K && lt + post[left + 1] <= tail_mass) lt += post[++left];
    while (right > 0 && rt + post[right - 1] <= tail_mass) rt += post[--right];
    const int width = right - left;
    if (lt > tail_mass || rt > tail_mass || width < 2 || width > (K - 1) / 2) return;

    // At the default spacing 32 subintervals resolve a 0.2-logit cell to 0.00625.
    // Limit storage even for a wide or multimodal posterior on a custom grid.
    const int parts = std::min(32, 512 / width);
    if (parts < 2) return;
    grid.reserve(static_cast<size_t>(width) * static_cast<size_t>(parts) + 1);
    grid.push_back(lam[left]);
    for (int i = left; i < right; ++i) {
        const double step = (lam[i + 1] - lam[i]) / parts;
        for (int t = 1; t < parts; ++t) {
            const double x = lam[i] + step * t;
            if (!(x > grid.back() && x < lam[i + 1])) {
                grid.clear();
                return;
            }
            grid.push_back(x);
        }
        grid.push_back(lam[i + 1]);
    }
}

inline void refine_slab(const Grid& g, const SlotInputs& s, Scratch& S, Readout& out) {
    // Restrict extra work to peaks with at least 40% of the conditional mass on one
    // node. Subsequent passes aim to bring the largest node below 10% of the mass.
    fill_local_grid(S.post_lam, g.lam, 0.4, S.refine_lam);
    auto resample = [&](const double* row, std::vector<double>& buf) -> const double* {
        if (!row) return nullptr;
        buf.resize(S.refine_lam.size());
        interp_profile(S.refine_lam.data(), S.refine_lam.size(), g.lam, row, g.K, buf.data());
        return buf.data();
    };
    // Bound work even if hard support leaves just one occupied node on every pass.
    for (int pass = 0; pass < 4 && !S.refine_lam.empty(); ++pass) {
        S.refine_grid.reset(
            S.refine_lam.data(), static_cast<int>(S.refine_lam.size()), g.kappa, g.n_tilt, g.arm, g.arm_exon);
        SlotInputs local = s;
        local.row_prior = resample(s.row_prior, S.refine_prior);
        local.intron_row = resample(s.intron_row, S.refine_intron);
        local.sj_row = resample(s.sj_row, S.refine_sj);
        local.atom = NEG_INF;
        const auto refined = marginalize(S.refine_grid, local, S, nullptr);
        if (!refined.valid || S.post_lam.front() > 1e-10 || S.post_lam.back() > 1e-10) return;
        out = read_slab(S.refine_grid, S, refined.w_pos, S.atom_logodds);
        fill_local_grid(S.post_lam, S.refine_grid.lam, 0.1, S.refine_next_lam);
        S.refine_lam.swap(S.refine_next_lam);
    }
}

inline void solve_slot(const Grid& g, const SlotInputs& s, Scratch& S, double& fg_out, double& fp_out, double& fn_out,
                       double& vg_out, RowStore* kept = nullptr) {
    const auto slab = marginalize(g, s, S, kept);
    S.atom_logodds = slab.atom_logodds;
    const double count = s.u_pos + s.u_neg;
    if (!(count > 0.0)) { fg_out = fp_out = fn_out = vg_out = 0.0; return; }
    Readout out = read_slab(g, S, slab.w_pos, slab.atom_logodds);
    if (slab.valid) refine_slab(g, s, S, out);
    fg_out = std::clamp(out.fg, 0.0, 1.0);
    compose(fg_out, out.w_pos, s.ap, s.an, fp_out, fn_out);
    vg_out = out.variance;
}

// ---- the delivered cube rows, unpacked from the table ψ's dispatcher and the block pipeline hand over -------

struct Rows {  // per slot its row, or -1; the rows themselves
    std::vector<int> index;
    std::vector<Delivered> rows;
};

// `d` delivered rows over `m` slots: the slot of each, the two profiles with their presence bits, the one grid, the
// totals, the opportunities, the reference densities — the arrays of simplex_logodds.CubeRows
inline Rows unpack_rows(int m, int K, int d, const int64_t* slot, const double* pos, const bool* has_pos, const double* neg,
                        const bool* has_neg, const double* u, const double* total, const double* opportunity,
                        const double* rho) {
    Rows R;
    R.index.assign(m, -1);
    if (d > 0) {
        if (K < 2 || u == nullptr)
            throw std::invalid_argument("psi: a delivered row's grid needs at least two nodes");
        for (int k = 0; k < K; ++k) {
            if (!std::isfinite(u[k]))
                throw std::invalid_argument("psi: a delivered row's grid must be finite");
            if (k > 0 && !(u[k] > u[k - 1] && std::isfinite(u[k] - u[k - 1])))
                throw std::invalid_argument("psi: a delivered row's grid must be strictly increasing");
        }
    }
    for (int r = 0; r < d; ++r) {
        if (slot[r] < 0 || slot[r] >= static_cast<int64_t>(m))
            throw std::invalid_argument("psi: a delivered row names a slot outside the block");
        const int i = static_cast<int>(slot[r]);
        R.index[i] = r;
        R.rows.push_back(Delivered{has_pos[r] ? pos + static_cast<size_t>(r) * K : nullptr,
                                   has_neg[r] ? neg + static_cast<size_t>(r) * K : nullptr, u, total[r], opportunity[r],
                                   rho[r], K});
    }
    return R;
}

}  // namespace psi_kernel
