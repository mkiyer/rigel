// psi_kernel.h — ψ, the per-slot solve of the calibration sweep, on one slot's own (λ, θ) cube.
//
// Each slot with a live strand and a fragment is solved on its own cube in one pass, independent of every other slot
// and of the thread that takes it, so the read-out is chunk- and thread-exact. Over K λ cells (and, at an AMBIG slot,
// `n_tilt` θ nodes across the tilt continuum plus the two tilt atoms τ = ±1; a single-strand slot has one column, its
// live strand):
//   ψ = the strand term (`transfer_rows.h`) + the Jeffreys arms ½ log f_g + ½ log(1 − f_g)
//     + the fitted gDNA arm (`Arm`, evaluated per cell, never stored as an (n, K) matrix)
//     + an intron's abundance row (`IntronLaw`) + the delivered composition row
//     + the delivered RNA level row + the θ quadrature's log-weights.
// A slot handed the no-RNA atom also holds one cell beyond the lattice, f_g = 1 exactly, at the prior weight it is
// handed (`solve_slot`): the hypothesis that the slot holds no RNA, which the reference's density cannot represent.
// The read-out: `f_g` is the median of the θ-marginal on λ (through σ) and the endpoint atom, `w_+` is the
// RNA-mass-weighted share of the + strand over every column, and the composition their image on the admissible strands.
// How surely `log f_g` is known is read twice, off the posterior's central 95 % and off its middle half (`read_mesh`).
// The marginal is integrated on a mesh that starts at the lattice and follows the mass (`halve_cells`), so a posterior's
// width against a cell does not matter. `solve_kernel.cpp` calls `solve_slot` for every requested slot; the gates'
// bindings (`testing/solve.cpp`: `psi_marginal`, `read_posterior`, `compose`, `gdna_arm`) run the same code. The solve
// lays the whole cube out (`slot_cube`) only where a delivered level gives it nothing to integrate; elsewhere it
// reaches the θ-marginal without it, and the gates hold that marginal to the cube's (`psi_cube`).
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

using rigel::fast_exp;
using transfer_rows::interp;
using transfer_rows::LANES;
using transfer_rows::load;
using transfer_rows::log_expit;
using transfer_rows::sigmoid;
using transfer_rows::sqrt_lanes;
using transfer_rows::store;
using transfer_rows::strand_term;
using transfer_rows::strand_term_slope;
using transfer_rows::StrandLaw;

// The reference exponent of both arms (Jeffreys' ½), bound for the gates in `_solve_impl.testing`.
constexpr double JEFFREYS_REF = 0.5;
constexpr double PI = 3.14159265358979323846;
constexpr double TWO_OVER_PI = 2.0 / PI;
const double LOG_PI = std::log(PI), LOG_2 = std::log(2.0);
const double LOG_TILTS = std::log(3.0);  // an AMBIG slot's three tilts, pure +, pure − and mixed, of unit mass each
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
//   (log f_g)^2 variance amplification). The read-out's mesh reads any node deeper than this below the best at this
//   depth.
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
// The seven nodes in ascending order, and the middle one again.
constexpr double GK7_OFFSET[8] = {-GK7_X[0], -GK7_X[1], -GK7_X[2], 0.0, GK7_X[2], GK7_X[1], GK7_X[0], 0.0};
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
        return side > 0 ? TiltWindow{phi, 1.0 - r, std::sqrt(r * (2.0 - r)), std::sqrt(r), side}
                        : TiltWindow{phi, -1.0, 0.0, std::sqrt(r), side};
    }
    const double left = tilt_reach(u_pos, n, p0, -a, 1.0 + mode, threshold);
    const double right = tilt_reach(u_pos, n, p0, a, 1.0 - mode, threshold);
    const double tau_lo = left == 1.0 + mode ? -1.0 : mode - left;
    const double tau_hi = right == 1.0 - mode ? 1.0 : mode + right;
    const double lo = std::clamp(tau_lo, -1.0, 1.0), hi = std::clamp(tau_hi, -1.0, 1.0);
    const double span = std::max(std::asin(hi) - std::asin(lo), WINDOW_MIN_SPAN);
    return TiltWindow{span, lo, std::sqrt((1.0 - lo) * (1.0 + lo)), -1.0, 0};
}

// ---- one slot's cube & per-grid precomputations ---------------------------------------------------------

// The intron abundance model at one intron. Its gDNA is drawn from the intergenic background's law, `mean` fragments
// expected at its own gDNA opportunity, except with probability `departure`, when it is not at the background and any
// count is as likely. At gDNA share f_g the intron's fragments, gDNA and RNA together, are expected at mean/f_g, so its
// unspliced count carries the likelihood of its TOTAL, log((1 − ε)·NegBinom(count; mean/f_g, size) + ε/(count + 1)).
// The peak is f_g = mean/count. A share far below it is unlikely too: RNA in the amount that it implies would have been
// seen. In the same way an intron that holds nothing is evidence that its RNA is low. The departure caps the tail, so
// the intron's own strand evidence outweighs a background it contradicts.
class IntronLaw {
    transfer_rows::NegBinomial drawn{0.0, 1.0};
    double stays = 0.0, departed = 0.0;  // log(1 − ε) and log(ε/(count + 1))

  public:
    double count = 0.0, mean = 0.0;
    IntronLaw() = default;
    IntronLaw(double count_, double mean_, double size, double departure)
        : drawn(count_, size), stays(std::log1p(-departure)), departed(std::log(departure) - std::log(count_ + 1.0)),
          count(count_), mean(mean_) {}
    double at(double fg) const { return mixed(stays + drawn.at(mean / std::max(fg, ARM_EPS))); }
    // The law at ascending shares. Below the peak the background's reading only falls, so once it adds nothing to the
    // departed one, that is all there is at the rest. A part T_NATS down is a double's spacing at 1; a nat further it is
    // less than half of that, and rounds away.
    void at_nodes(const std::vector<double>& fg, double* out) const {
        size_t k = fg.size();
        while (k-- > 0) {
            const double total = mean / std::max(fg[k], ARM_EPS), kept = stays + drawn.at(total);
            out[k] = mixed(kept);
            if (total > count && departed - kept > T_NATS + 1.0) break;
        }
        if (k < fg.size()) std::fill(out, out + k, departed);
    }

  private:
    double mixed(double kept) const {
        const double hi = std::max(kept, departed);
        if (hi == NEG_INF) return NEG_INF;
        return hi + std::log(1.0 + std::exp(-std::abs(kept - departed)));
    }
};

struct SlotInputs {
    double u_pos, u_neg;
    bool ap, an;
    const Arm* arm; double arm_shift;  // the fitted gDNA arm of the slot's class and the slot's log M − log E, or nullptr
    const double* row_prior;   // (K,) the delivered composition row, or nullptr
    const Delivered* row;      // the delivered RNA level row, or nullptr
    const IntronLaw* intron = nullptr;   // an intron's count against the intergenic background, or nullptr
    const double* intron_row = nullptr;  // (K,) that law at the grid's nodes
    // the no-RNA atom: the log prior odds of "gDNA whole" against the reference over the lattice, or -inf for none
    double atom = rigel::NEG_INF;
    int table = -1;  // the kept tilt table of the slot's own counts (`table_of`), where `u_pos` and `u_neg` are weighed
};

// A cell of the read-out's mesh, `width` wide, its log density `a` at the left end and `b` at the right. Between them
// the density is read as the exponential that joins them. Its mass, and the mean under it of t, running from 0 at the
// left end to 1 at the right.
struct Cell {
    double mass, mean;
};

// `density` is the exponential of the higher end. The mean is worked out where it is wanted, else 0.
inline Cell join(double width, double a, double b, double density, bool wanted) {
    // From the higher end the density falls as exp(−s·t). Below the fifth root of a double's spacing the closed forms
    // lose more to cancellation than their series, cut at s², leave out.
    static const double series_below = std::pow(std::numeric_limits<double>::epsilon(), 0.2);
    const double s = std::abs(b - a);
    const bool series = s < series_below;
    const double mass = series ? 1.0 - s * (0.5 - s / 6.0) : -std::expm1(-s) / s;
    if (!wanted) return Cell{width * density * mass, 0.0};
    const double mean = series ? 0.5 - s / 12.0 : 1.0 / s - 1.0 / std::expm1(s);
    return Cell{width * density * mass, b > a ? 1.0 - mean : mean};
}

struct Grid {
    const double* lam = nullptr; int K = 0;
    // σ(λ); the two Jeffreys arms ½ log f_g + ½ log(1 − f_g); log of the clipped σ(λ), the fitted arm's abscissa;
    // log(½ (1 − σ(λ))) for delivered RNA level offsets
    std::vector<double> fg, jeffreys, log_frac, log_half_f_act;
    // The logs of the + column's chance and of the − column's at each node where all the RNA is of one strand (0: +), and
    // how alike the strands of its fragments are.
    // Every slot is solved at the lattice's nodes first, so they are taken once there, and nowhere else.
    std::vector<double> log_p[2], log_q[2], alike[2];
    StrandLaw law;
    double kappa = 0.5;  // the law's own
    int n_tilt = 0;
    double log_reference = 0.0;     // the log of the Jeffreys reference's integral over the lattice, √(f(1 − f)) dλ
    Grid() = default;
    explicit Grid(const double* lam_, int K_, const StrandLaw& law_, int n_tilt_)
        : law(law_), kappa(law_.kappa), n_tilt(n_tilt_) {
        if (K_ < 2 || lam_ == nullptr)
            throw std::invalid_argument("psi: the log-odds lattice needs at least two nodes");
        if (n_tilt < 2)
            throw std::invalid_argument("psi: the tilt needs at least two nodes");
        if (n_tilt > std::numeric_limits<int>::max() - 2)
            throw std::invalid_argument("psi: the tilt columns exceed int capacity");
        if (!(kappa >= 0.0 && kappa <= 1.0))
            throw std::invalid_argument("psi: kappa must lie in [0, 1]");
        if (!(law.spread >= 0.0 && std::isfinite(law.spread)))
            throw std::invalid_argument("psi: the spread of a slot's split must be finite and not negative");
        if (law.spread * law.spread > kappa * (1.0 - kappa) + 1e-15)
            throw std::invalid_argument("psi: the spread of a slot's split exceeds sqrt(kappa * (1 - kappa))");
        for (int k = 0; k < K_; ++k) {
            if (!std::isfinite(lam_[k]))
                throw std::invalid_argument("psi: the log-odds lattice must be finite");
            if (k > 0 && !(lam_[k] > lam_[k - 1] && std::isfinite(lam_[k] - lam_[k - 1])))
                throw std::invalid_argument("psi: the log-odds lattice must be strictly increasing");
        }
        fill(lam_, K_);
        const double peak = *std::max_element(jeffreys.begin(), jeffreys.end());
        double mass = 0.0;
        for (int k = 0; k + 1 < K; ++k) {
            const double a = jeffreys[k] - peak, b = jeffreys[k + 1] - peak;
            mass += join(lam[k + 1] - lam[k], a, b, std::exp(std::max(a, b)), false).mass;
        }
        log_reference = peak + std::log(mass);
        for (int strand = 0; strand < 2; ++strand) {
            for (int k = 0; k < K; ++k) {
                const double p = transfer_rows::strand_prob(plus_chance(strand, k));
                log_p[strand].push_back(std::log(p));
                log_q[strand].push_back(std::log(1.0 - p));
                alike[strand].push_back(law.alike(p));
            }
        }
    }
    // The lattice `g`'s ψ at other nodes, `nodes`, in place.
    void at(const Grid& g, const std::vector<double>& nodes) {
        law = g.law;
        kappa = g.kappa;
        n_tilt = g.n_tilt;
        fill(nodes.data(), static_cast<int>(nodes.size()));
    }
    int columns(bool ambig) const { return ambig ? n_tilt + 2 : 1; }
    // The strand term at node k where all the RNA is of one strand.
    double one_strand(int strand, int k, double u_pos, double n, const StrandLaw::Seen* seen) const {
        if (seen != nullptr)
            return log_p[strand].empty() ? law.at(*seen, plus_chance(strand, k))
                                         : seen->at(alike[strand][k], log_p[strand][k], log_q[strand][k]);
        if (log_p[strand].empty()) return strand_term(u_pos, n, plus_chance(strand, k));
        return transfer_rows::strand_term_of(u_pos, n, [&] { return log_p[strand][k]; }, [&] { return log_q[strand][k]; });
    }

  private:
    double plus_chance(int strand, int k) const { return 0.5 * fg[k] + (strand == 0 ? kappa : 1.0 - kappa) * (1.0 - fg[k]); }
    void fill(const double* lam_, int K_) {
        lam = lam_;
        K = K_;
        for (auto* v : {&fg, &jeffreys, &log_frac, &log_half_f_act}) v->resize(K);
        for (int k = 0; k < K; ++k) {
            fg[k] = sigmoid(lam[k]);
            const double log_fg = log_expit(lam[k]), log_f_act = log_expit(-lam[k]);
            jeffreys[k] = JEFFREYS_REF * log_fg + JEFFREYS_REF * log_f_act;
            log_frac[k] = arm_abscissa(fg[k]);
            const double f_act = 1.0 - fg[k];
            log_half_f_act[k] = f_act > 0.0 ? std::log(0.5 * f_act) : NEG_INF;
        }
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
    const double half = std::sin(0.5 * h), sh = 2.0 * half * std::sqrt(1.0 - half * half), ch = 1.0 - 2.0 * half * half;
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

struct GKPanel {
    int seg;         // its interval, a row of `JointTiltScratch::segs`
    bool peak_gap;   // true if its ub > peak + PEAK_GAP_NATS (unresolved peak or cliff excess above sampled nodes)
    double peak;     // max evaluated J on [a, b] (real achieved value, never inflated by a loose ub)
    double kz, ks;   // 7-pt Kronrod mass Z and small-side moment ∫ x² dμ (scaled by exp(-peak))
    double ez, es;   // |K7 - G3| error estimates on (Z, small-side moment)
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
    std::vector<GKPanel> fresh, panels;  // the panels just evaluated, and those the integral stands on
    std::vector<double> scale;           // each panel's peak over the highest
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

// One λ node of a slot's posterior: the log of the θ-marginal, and the RNA's mean share on each strand, or an upper
// bound of that log and no share where the node is skipped as negligible; the density there over the mesh's highest,
// negative until `weigh` takes it; and the parts of the log mass that are known between the nodes, the composition row
// and the fitted law, with the log rate the law is read at.
struct Node {
    double lam = 0.0, log_mass = rigel::NEG_INF, f_pos = 0.0, f_neg = 0.0, density = -1.0, row = 0.0, law = 0.0, log_rate = 0.0;
};

// What the two strand counts of a slot open to both strands make of its cube, whatever else it holds: the tilt, the
// strand term and the log of the tilt weight at every column and λ node, (C, K) each, K in whole lanes. Slots of as many
// fragments on either strand share one.
struct TiltTable {
    double u_pos = -1.0, u_neg = -1.0;  // the counts it was made for
    std::vector<double> tau, strand, log_w;
};
// The tables a worker keeps: every slot of up to this many fragments finds its own. In a whole-genome library nine slots
// in ten do, and at K ≈ 240 one is about 150 kB, so a worker keeps 7 MB at most.
constexpr int KEPT_FRAGMENTS = 8;
constexpr int KEPT_TABLES = (KEPT_FRAGMENTS + 1) * (KEPT_FRAGMENTS + 2) / 2;

struct Scratch {
    std::vector<double> psi, f_pos, f_neg, tau, log_w;
    std::vector<double> base, law, log_rate, row_base, row_ub, row_hint;  // the first three: `node_evidence`'s
    std::vector<int> row_ord;
    JointTiltScratch tilt;
    std::vector<double> f_act, best, w, z, pos, neg;  // at each node: the RNA's share, and a tilt's weight and their sums
    TiltTable tables[KEPT_TABLES + 1];      // the last is a deeper slot's own
    const Grid* tables_of = nullptr;        // the lattice they are on
    // The read-out's mesh, its highest log mass, the nodes just evaluated, the λ of those to evaluate next, and their
    // grid and rows.
    std::vector<Node> mesh, fresh, merged;
    double peak = rigel::NEG_INF;
    std::vector<double> lam, cdf, prior, intron;
    Grid grid;
    double atom_logodds = rigel::NEG_INF;  // the last solve's log posterior odds of the atom against the lattice
};

// A slot's λ rows' tilt integrals kept from an earlier solve of the same inputs (`tilt_cache.h`): per row, whether it is
// kept, and if so `gk7_integrate`'s result. `solve_slot` reads a kept row back and keeps each row it integrates.
struct RowStore {
    double* val = nullptr;       // (K, 4): peak, mass, m_pos, m_neg
    uint8_t* state = nullptr;    // (K,): KEPT | FINITE | CONVERGED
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
    const double Ja = Sa + psa + pba, Jb = Sb + psb + pbb;
    const double J_end = std::max(Ja, Jb);
    if (!has_strand && (ss == 0.0 || sb == 0.0)) return J_end;  // one term moves, and one way
    const double comp_ub = std::max(Sa, Sb) + std::max(psa, psb) + std::max(pba, pbb);
    if (xa <= 0.0 && ss != 0.0) return comp_ub;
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

    // read where the strand term peaks at an end of the domain
    const TiltWindow sw = has_strand && std::abs(tau_hat_raw) >= 1.0 ? compute_tilt_window(s.u_pos, n, fg, g.kappa)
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
        int big_at = K;  // the big knot last placed
        double big_x = 2.0;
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
                if (target != big_at) {
                    big_at = target;
                    big_x = x_of_big_knot(target);
                }
                xk_b = big_x;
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
                    const bool steep_s = (anchor != js) || !std::isfinite(as);
                    psb = adv_s ? sp[js + 1]
                                : (steep_s ? (sp[anchor] + sl * ((2.0 * std::log(xb) + c_k) - row.u[anchor]))
                                           : (as + ss * std::log(xb)));
                    if (!std::isfinite(psa))
                        psa = (xa > 0.0)
                                  ? (steep_s ? (sp[anchor] + sl * ((2.0 * std::log(xa) + c_k) - row.u[anchor]))
                                             : (as + ss * std::log(xa)))
                                  : sp[js];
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
                    const bool steep_b = (anchor != jb) || !std::isfinite(ab);
                    pbb = adv_b ? bp[jb]
                                : (steep_b ? (bp[anchor] + sl * ((std::log(2.0 - xb * xb) + c_k) - row.u[anchor]))
                                           : (ab + sb * std::log(2.0 - xb * xb)));
                    if (!std::isfinite(pba))
                        pba = steep_b ? (bp[anchor] + sl * ((std::log(2.0 - xa * xa) + c_k) - row.u[anchor]))
                                      : (ab + sb * std::log(2.0 - xa * xa));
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

    // Evaluate the knot-free C∞ intervals from W.segs[from] on, each a panel of W.fresh, with the embedded 3/7-point
    // Gauss-Kronrod rule in log-shifted arithmetic. The middle node stands twice, for the lanes to come out even.
    auto eval_panels = [&](size_t from) {
        W.fresh.clear();
        for (size_t at = from; at < W.segs.size(); ++at) {
            const KnotSeg& seg = W.segs[at];
            const double mid = 0.5 * (seg.a + seg.b), half = 0.5 * (seg.b - seg.a);
            const double pre = TWO_OVER_PI * half, c0 = seg.as + seg.ab;
            double x[8], x2[8], rem[8], J[8], mass[8], moment[8];
            for (int i = 0; i < 8; ++i) {
                x[i] = mid + half * GK7_OFFSET[i];
                x2[i] = x[i] * x[i];
                rem[i] = 2.0 - x2[i];
            }
            for (int i = 0; i < 7; ++i) J[i] = eval_strand(seg.left_half, x2[i]);
            if (steep_profile(seg)) {
                for (int i = 0; i < 7; ++i) {
                    const auto p = from_endpoints(seg, half * (1.0 + GK7_OFFSET[i]), half * (1.0 - GK7_OFFSET[i]));
                    J[i] = J[i] + p.small + p.big;
                }
            } else {
                for (int i = 0; i < 7; ++i) J[i] += c0;
                if (seg.ss != 0.0) for (int i = 0; i < 7; ++i) J[i] += seg.ss * std::log(x[i]);
                if (seg.sb != 0.0) for (int i = 0; i < 7; ++i) J[i] += seg.sb * std::log(rem[i]);
            }
            J[7] = J[3];
            const double peak = *std::max_element(J, J + 7);
            for (int i = 0; i < 8; i += LANES) {
                const auto f = pre / sqrt_lanes(load(rem + i)) * fast_exp(load(J + i) - peak);
                store(mass + i, f);
                store(moment + i, f * load(x2 + i));
            }
            // the mass and the small side's moment, by Kronrod's seven nodes and by the three of Gauss
            const auto rule = [](const double* f, double& kronrod, double& error) {
                kronrod = GK7_WK[3] * f[3];
                for (int i = 0; i < 3; ++i) kronrod += GK7_WK[i] * (f[i] + f[6 - i]);
                error = std::fabs(kronrod - (GK7_WG[1] * f[3] + GK7_WG[0] * (f[1] + f[5])));
            };
            // Flag if the exact DC upper bound exceeds the best sampled Kronrod node by more than PEAK_GAP_NATS.
            GKPanel p{static_cast<int>(at), seg.ub > peak + PEAK_GAP_NATS, peak, 0.0, 0.0, 0.0, 0.0};
            rule(mass, p.kz, p.ez);
            rule(moment, p.ks, p.es);
            W.fresh.push_back(p);
        }
    };

    // First pass: the highest-ub segment first to tighten J_lb, then every remaining segment whose
    // exact DC upper bound lies within T_NATS (ε₆₄) of J_lb.
    eval_panels(0);
    W.panels.clear();
    double J_ref = NEG_INF;
    auto take = [&](const GKPanel& p) {
        if (p.peak > J_ref) J_ref = p.peak;
        if (J_ref > J_lb) J_lb = J_ref;
        W.panels.push_back(p);
    };
    const GKPanel* best = &W.fresh[0];
    for (const GKPanel& p : W.fresh)
        if (W.segs[p.seg].ub > W.segs[best->seg].ub) best = &p;
    take(*best);
    for (const GKPanel& p : W.fresh)
        if (&p != best && !(W.segs[p.seg].ub < J_lb - T_NATS)) take(p);

    // Adaptive refinement: resolve any live panel with ub − node_max > PEAK_GAP_NATS in best-first order of ub,
    // then refine panels with the largest embedded |K7 − G3| error estimate until total error <= GK_RTOL.
    double z_tot = 0.0, mp_tot = 0.0, mn_tot = 0.0;
    bool converged = false;
    int splits_used = 0;
    for (int splits = 0;; ++splits) {
        splits_used = splits;
        z_tot = mp_tot = mn_tot = 0.0;
        double ez_tot = 0.0, ep_tot = 0.0, en_tot = 0.0;
        double ez_split = 0.0, ep_split = 0.0, en_split = 0.0;
        double ez_unsplit = 0.0, ep_unsplit = 0.0, en_unsplit = 0.0;
        bool gap = false;
        W.scale.resize(W.panels.size());
        for (size_t i = 0; i < W.panels.size(); ++i) W.scale[i] = W.panels[i].peak - J_ref;
        transfer_rows::exp_row(W.scale.data(), W.scale.size());
        for (size_t i = 0; i < W.panels.size(); ++i) {
            const GKPanel& p = W.panels[i];
            gap |= p.peak_gap;
            if (p.peak < J_ref - T_NATS) continue;
            const KnotSeg& seg = W.segs[p.seg];
            const bool left_half = seg.left_half;
            const double sc = W.scale[i];
            const double z_i = p.kz * sc;
            const double s_i = p.ks * sc;
            const double o_i = std::max(0.0, 2.0 * z_i - s_i);
            z_tot += z_i;
            mp_tot += left_half ? s_i : o_i;
            mn_tot += left_half ? o_i : s_i;
            const double ez_i = p.ez * sc;
            const double es_i = p.es * sc;
            const double eo_i = 2.0 * ez_i + es_i;
            const double ep_i = left_half ? es_i : eo_i;
            const double en_i = left_half ? eo_i : es_i;
            ez_tot += ez_i;
            ep_tot += ep_i;
            en_tot += en_i;
            if (seg.b - seg.a > MIN_PANEL_ULP * eps) {
                ez_split += ez_i;
                ep_split += ep_i;
                en_split += en_i;
            } else {
                ez_unsplit += ez_i;
                ep_unsplit += ep_i;
                en_unsplit += en_i;
            }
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
        for (size_t i = 0; (gap || need_err) && i < W.panels.size(); ++i) {
            const GKPanel& p = W.panels[i];
            const KnotSeg& seg = W.segs[p.seg];
            const bool live_gap = p.peak_gap && seg.ub >= J_lb - T_NATS;
            if (seg.b - seg.a <= MIN_PANEL_ULP * eps || (live_gap && seg.ub - p.peak <= resolution)) {
                blocked_peak |= live_gap;
                continue;
            }
            if (live_gap) {
                const double score = seg.ub;
                if (!any_peak_gap || score > worst_score) {
                    any_peak_gap = true;
                    worst_score = score;
                    worst = i;
                }
            } else if (!any_peak_gap && need_err && p.peak >= J_ref - T_NATS) {
                const double ez_i = p.ez * W.scale[i];
                const double es_i = p.es * W.scale[i];
                const double eo_i = 2.0 * ez_i + es_i;
                const double ep_i = seg.left_half ? es_i : eo_i;
                const double en_i = seg.left_half ? eo_i : es_i;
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
            const double eff_tol = std::max(GK_RTOL, resolution);
            const double z_tol = resolution >= GK_RTOL ? resolution * z_scale : GK_RTOL * z_tot;
            const double mp_tol = eff_tol * mp_scale;
            const double mn_tol = eff_tol * mn_scale;
            // Further refinement below the log-value resolution cannot
            // establish the requested tolerance. Return the best estimate.
            if (resolution >= GK_RTOL && ez_tot <= z_tol && ep_tot <= mp_tol && en_tot <= mn_tol) break;
            // If unsplittable width-floor panels already exceed the active tolerance, convergence is
            // unreachable; stop once all remaining splittable panels meet that tolerance rather than
            // bisecting already-converged tail panels down to MIN_PANEL_ULP.
            const bool unsplit_blocked =
                z_tot > 0.0 && (ez_unsplit > z_tol || ep_unsplit > mp_tol || en_unsplit > mn_tol);
            if (unsplit_blocked && ez_split <= z_tol && ep_split <= mp_tol && en_split <= mn_tol) break;
        }
        // If either the split cap or the machine-epsilon panel width floor (worst == W.panels.size()) stops
        // refinement before reaching GK_RTOL, the row returns its best accumulated G3-K7 (peak, mass, m_pos, m_neg)
        // from the refined panels with `converged = false` and increments `W.unconverged_rows` (logged by sweep.py).
        if (splits >= max_splits || worst == W.panels.size()) break;

        // Bisect the worst knot-free panel at its midpoint xm, updating exact DC upper bounds.
        const KnotSeg seg = W.segs[W.panels[worst].seg];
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
        W.segs.push_back(sl);
        W.segs.push_back(sr);
        eval_panels(W.segs.size() - 2);
        W.panels[worst] = W.fresh[0];
        J_ref = std::max(J_ref, W.fresh[0].peak);
        take(W.fresh[1]);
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
    std::sort(W.panels.begin(), W.panels.end(), [&](const GKPanel& p, const GKPanel& q) {
        const KnotSeg &u = W.segs[p.seg], &v = W.segs[q.seg];
        if (u.left_half != v.left_half) return u.left_half;
        return u.left_half ? (u.a < v.a) : (u.b > v.b);
    });

    // Collect the 7 Kronrod nodes (ascending in τ) across every live accepted panel.
    W.nodes.clear();
    bool steep = false;
    for (const auto& p : W.panels) {
        if (p.peak < gk.peak - T_NATS) continue;
        const KnotSeg& seg = W.segs[p.seg];
        const double mid = 0.5 * (seg.a + seg.b), half = 0.5 * (seg.b - seg.a);
        const double pre = TWO_OVER_PI * half;
        for (int idx = 0; idx < 7; ++idx) {
            const int ord = seg.left_half ? idx : (6 - idx);
            const double off = GK7_OFFSET[ord];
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
            const double m_i = W.nodes[i].weight * fast_exp(W.nodes[i].joint - peak);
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
// implies, f_s·n/a_r relative to ρ_ref, summed over the strands.
inline void add_delivered_row(const Grid& g, const Delivered& row, int C, const double* tau, double* psi) {
    const int K = g.K;
    const size_t cells = static_cast<size_t>(K) * C;
    std::vector<double> u(cells), r(cells);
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
        for (size_t at = 0; at < cells; ++at) psi[at] += r[at];
    }
}

// What a slot holds at each λ node whatever its tilt, in S.base: the Jeffreys arms, the fitted arm at the node's density,
// an intron's count against the background and the delivered composition row. The fitted arm's part is in S.law too, and
// the log rate it is read at in S.log_rate.
inline void node_evidence(const Grid& g, const SlotInputs& s, Scratch& S) {
    S.base.resize(g.K);
    S.law.assign(g.K, 0.0);
    S.log_rate.assign(g.K, 0.0);
    if (s.arm) {
        for (int k = 0; k < g.K; ++k) S.log_rate[k] = g.log_frac[k] + s.arm_shift;
        interp(S.log_rate.data(), g.K, s.arm->log_rho, s.arm->logP, s.arm->G, s.arm->logP[0], s.arm->logP[s.arm->G - 1],
               S.law.data());
    }
    for (int k = 0; k < g.K; ++k)
        S.base[k] = g.jeffreys[k] + S.law[k] + (s.intron_row ? s.intron_row[k] : 0.0) + (s.row_prior ? s.row_prior[k] : 0.0);
}

// The log likelihood of no RNA at a slot, gDNA whole: f_g = 1, beyond the lattice. gDNA splits evenly between the
// strands, the fitted arm is read at the slot's whole density and an intron's whole count is the background's. The
// composition row ends with the lattice, so its last value stands. With no RNA both log levels are -inf, where each
// level's profile keeps its first.
inline double no_rna_evidence(const Grid& g, const SlotInputs& s) {
    if (s.atom == NEG_INF) return NEG_INF;
    double v = s.ap != s.an && g.law.scatters() ? g.law.at({s.u_pos, s.u_neg}, 0.5)
                                                : strand_term(s.u_pos, s.u_pos + s.u_neg, 0.5);
    if (s.arm) v += s.arm->at(0.0, s.arm_shift);
    if (s.intron) v += s.intron->at(1.0);
    if (s.row_prior) v += s.row_prior[g.K - 1];
    if (s.row && s.row->pos) v += s.row->pos[0];
    if (s.row && s.row->neg) v += s.row->neg[0];
    return s.ap && s.an ? v + LOG_TILTS : v;
}

// ψ over one slot's (K, C) cube, with the tilt and the two strand-fraction grids beside it; C = 1 for a
// single-strand slot, n_tilt + 2 at an AMBIG one. Every buffer is K·C long.
inline void slot_cube(const Grid& g, const SlotInputs& s, bool ambig, double* psi, double* f_pos, double* f_neg,
                        double* tau, Scratch& S) {
    const int K = g.K, C = g.columns(ambig);
    const double n = s.u_pos + s.u_neg;
    S.log_w.assign(static_cast<size_t>(K) * C, 0.0);
    double* log_w = S.log_w.data();
    tilt_grid(g, s, ambig, n, tau, log_w, S.tilt);
    node_evidence(g, s, S);
    // With no strand information p is identically 1/2, even at intermediate tilts. Evaluate
    // once per slot, avoiding both logarithms and roundoff in the reconstructed p at every cell.
    const bool neutral = g.kappa == 0.5;
    const double constant = neutral ? strand_term(s.u_pos, n, 0.5) : 0.0;
    // ψ before the delivered level row and the weights
    for (int k = 0; k < K; ++k) {
        const double fg = g.fg[k], f_act = 1.0 - fg, base = S.base[k];
        for (int t = 0; t < C; ++t) {
            const size_t at = static_cast<size_t>(k) * C + t;
            const double tv = tau[at];
            f_pos[at] = f_act * (1.0 + tv) / 2.0;
            f_neg[at] = f_act * (1.0 - tv) / 2.0;
            if (neutral) {
                psi[at] = constant + base;
            } else {
                const double p = 0.5 * fg + g.kappa * f_pos[at] + (1.0 - g.kappa) * f_neg[at];
                psi[at] = (!ambig && g.law.scatters() ? g.law.at({s.u_pos, s.u_neg}, p) : strand_term(s.u_pos, n, p)) + base;
            }
        }
    }
    if (s.row != nullptr && (s.row->pos != nullptr || s.row->neg != nullptr)) add_delivered_row(g, *s.row, C, tau, psi);
    if (ambig)
        for (size_t at = 0; at < static_cast<size_t>(K) * C; ++at) psi[at] += log_w[at];
}

// ---- the read-out ---------------------------------------------------------------------------------------

// the composition as the image of ψ's two parameters: the RNA total is 1 − f_g exactly, the share w_+ is
// clamped and restricted to the admissible strands
inline void compose(double f_g, double w_pos, bool ap, bool an, double& f_pos, double& f_neg) {
    const double fr = 1.0 - f_g;
    double w = std::clamp(w_pos, 0.0, 1.0);
    if (!(ap && an)) w = ap ? 1.0 : 0.0;
    f_pos = ap ? fr * w : 0.0;
    f_neg = an ? fr * (1.0 - w) : 0.0;
}

// Which kept tilt table is that of a slot of these counts; KEPT_TABLES, a deeper slot's own, for none.
inline int table_of(double u_pos, double u_neg) {
    const bool kept = u_pos >= 0.0 && u_neg >= 0.0 && u_pos + u_neg <= KEPT_FRAGMENTS &&
                      u_pos == std::floor(u_pos) && u_neg == std::floor(u_neg);
    const int of = kept ? static_cast<int>(u_pos + u_neg) : 0;
    return kept ? of * (of + 1) / 2 + static_cast<int>(u_pos) : KEPT_TABLES;
}

// A slot with its two counts as the strand term takes them (`StrandLaw::cap`, `StrandLaw::weigh`), which alone reads them.
inline SlotInputs as_read(const StrandLaw& law, SlotInputs s) {
    if (s.ap != s.an) {
        law.cap(s.ap, s.u_pos, s.u_neg);
    } else if (law.scatters()) {
        s.table = table_of(s.u_pos, s.u_neg);
        law.weigh(s.u_pos, s.u_neg);
    }
    return s;
}

// The tilt table of a slot's counts on `g`, a kept one where `g` is the lattice and the counts are small. With no
// strand information every slot's is one.
inline const TiltTable& tilt_table(const Grid& g, const SlotInputs& s, Scratch& S) {
    const bool neutral = g.kappa == 0.5, lattice = !g.log_p[0].empty();
    if (lattice && S.tables_of != &g) {
        S.tables_of = &g;
        for (TiltTable& table : S.tables) table.u_pos = -1.0;
    }
    const double n = s.u_pos + s.u_neg, u_pos = neutral ? 0.0 : s.u_pos, u_neg = neutral ? 0.0 : s.u_neg;
    const int of = !lattice ? KEPT_TABLES : neutral ? 0 : s.table >= 0 ? s.table : table_of(u_pos, u_neg);
    TiltTable& table = S.tables[of];
    if (of != KEPT_TABLES && table.u_pos == u_pos && table.u_neg == u_neg) return table;
    const int K = g.K, Kt = g.n_tilt, wide = transfer_rows::whole_lanes(K);
    for (auto* v : {&table.tau, &table.strand, &table.log_w}) v->assign(static_cast<size_t>(wide) * (Kt + 2), 0.0);
    S.tau.resize(Kt + 2);
    S.log_w.resize(Kt + 2);
    for (int k = 0; k < K; ++k) {
        const double fg = g.fg[k], f_act = 1.0 - fg;
        strand_tilt_row(s.u_pos, n, fg, g.kappa, Kt, S.tau.data(), S.log_w.data());
        for (int t = 0; t < Kt + 2; ++t) {  // the last two are the atoms, pure + and pure −
            const size_t at = static_cast<size_t>(t) * wide + k;
            const double tv = t < Kt ? S.tau[t] : (t == Kt ? 1.0 : -1.0);
            table.tau[at] = tv;
            table.log_w[at] = t < Kt ? S.log_w[t] : 0.0;
            table.strand[at] = neutral ? 0.0
                                       : strand_term(s.u_pos, n, 0.5 * fg + g.kappa * (f_act * (1.0 + tv) / 2.0) +
                                                                     (1.0 - g.kappa) * (f_act * (1.0 - tv) / 2.0));
        }
    }
    table.u_pos = u_pos;
    table.u_neg = u_neg;
    return table;
}

// The θ-marginals of a slot that holds no RNA level, from S.base: of one strand, a single column; and of both, the sum
// over the columns, each node's in their order, the nodes side by side.
inline void one_strand_marginal(const Grid& g, const SlotInputs& s, Scratch& S) {
    const int strand = s.ap && !s.an ? 0 : 1;
    const double n = s.u_pos + s.u_neg, constant = strand_term(s.u_pos, n, 0.5);
    const StrandLaw::Seen counts(s.u_pos, s.u_neg), *seen = g.law.scatters() ? &counts : nullptr;
    for (int k = 0; k < g.K; ++k) {
        const double psi = (g.kappa == 0.5 ? constant : g.one_strand(strand, k, s.u_pos, n, seen)) + S.base[k];
        if (!std::isfinite(psi)) continue;
        S.fresh[k].log_mass = psi;
        (strand == 0 ? S.fresh[k].f_pos : S.fresh[k].f_neg) = 1.0 - g.fg[k];
    }
}

inline void two_strand_marginal(const Grid& g, const SlotInputs& s, Scratch& S) {
    const int K = g.K, C = g.n_tilt + 2, wide = transfer_rows::whole_lanes(K);
    const TiltTable& table = tilt_table(g, s, S);
    const bool neutral = g.kappa == 0.5;
    const double constant = neutral ? strand_term(s.u_pos, s.u_pos + s.u_neg, 0.5) : 0.0;
    S.psi.resize(static_cast<size_t>(wide) * C);
    S.best.assign(wide, NEG_INF);
    for (auto* v : {&S.z, &S.pos, &S.neg, &S.f_act, &S.w}) v->assign(wide, 0.0);
    for (int k = 0; k < K; ++k) S.f_act[k] = 1.0 - g.fg[k];
    S.base.resize(wide);
    // with no strand information every tilt between the ends weighs what the first of them does
    const auto weighed = [&](int t) { return neutral && t > 1 && t < C - 3; };
    for (int t = 0; t < C; ++t) {
        const double *strand = table.strand.data() + t * wide, *log_w = table.log_w.data() + t * wide;
        double* psi = S.psi.data() + t * wide;
        for (int k = 0; k < K && !weighed(t); k += LANES) {
            auto v = load(strand + k);
            if (neutral) v += constant;
            v = v + load(S.base.data() + k) + load(log_w + k);
            store(psi + k, v);
            const auto best = load(S.best.data() + k);
            store(S.best.data() + k, v > best ? v : best);
        }
    }
    const auto add = [](double* sum, const auto& v) { store(sum, load(sum) + v); };
    for (int t = 0; t < C; ++t) {
        const double *psi = S.psi.data() + t * wide, *tilt = table.tau.data() + t * wide;
        for (int k = 0; k < K; k += LANES) {
            if (!weighed(t)) store(S.w.data() + k, fast_exp(load(psi + k) - load(S.best.data() + k)));
            const auto w = load(S.w.data() + k), tau = load(tilt + k), f_act = load(S.f_act.data() + k);
            add(S.z.data() + k, w);
            add(S.pos.data() + k, w * (f_act * (1.0 + tau) / 2.0));
            add(S.neg.data() + k, w * (f_act * (1.0 - tau) / 2.0));
        }
    }
    for (int k = 0; k < K; ++k) {
        if (!std::isfinite(S.best[k])) continue;
        S.fresh[k].log_mass = S.best[k] + std::log(S.z[k]);
        S.fresh[k].f_pos = S.pos[k] / S.z[k];
        S.fresh[k].f_neg = S.neg[k] / S.z[k];
    }
}

// Evaluate ψ at the grid's nodes and leave each node's θ-marginal in S.fresh, on one scale whatever the grid. `best` is
// the highest log mass of the nodes the slot already has.
inline void marginalize(const Grid& g, const SlotInputs& s, Scratch& S, RowStore* kept, double best) {
    const bool ambig = s.ap && s.an;
    const int K = g.K, C = g.columns(ambig);
    const bool has_delivered = s.row != nullptr && (s.row->pos != nullptr || s.row->neg != nullptr);
    node_evidence(g, s, S);
    S.fresh.assign(K, Node{});
    for (int k = 0; k < K; ++k) {
        S.fresh[k].lam = g.lam[k];
        S.fresh[k].law = S.law[k];
        S.fresh[k].log_rate = S.log_rate[k];
        if (s.row_prior) S.fresh[k].row = s.row_prior[k];
    }
    if (!has_delivered) return ambig ? two_strand_marginal(g, s, S) : one_strand_marginal(g, s, S);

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

                S.row_ub.resize(K);
                S.row_hint.resize(K);
                S.row_ord.resize(K);
                bool valid_ub = true;
                for (int k = 0; k < K; ++k) {
                    const double fg = g.fg[k], f_act = 1.0 - fg, base = S.base[k];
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
                    S.row_ub[k] = ub;
                    S.row_hint[k] = std::isnan(hint) ? NEG_INF : hint;  // std::sort needs a strict weak order
                    S.row_ord[k] = k;
                }

                if (valid_ub) {
                    std::sort(S.row_ord.begin(), S.row_ord.end(),
                              [&](int a_idx, int b_idx) { return S.row_hint[a_idx] > S.row_hint[b_idx]; });
                    double M_lb = best;
                    for (int idx = 0; idx < K; ++idx) {
                        const int k = S.row_ord[idx];
                        if (std::isfinite(M_lb) && S.row_ub[k] < M_lb - DEAD_ROW_NATS) {
                            S.fresh[k].log_mass = S.row_ub[k];
                            continue;
                        }
                        const double fg = g.fg[k], f_act = 1.0 - fg;
                        const double base = S.base[k];
                        const double c_k = g.log_half_f_act[k] + log_sr;

                        double r_peak = NEG_INF, r_z = 0.0, r_mp = 0.0, r_mn = 0.0;
                        if (std::isfinite(c_k)) {
                            GKResult gk;
                            if (kept != nullptr && (kept->state[k] & RowStore::KEPT)) {
                                const uint8_t st = kept->state[k];
                                const double* v = kept->val + 4 * static_cast<size_t>(k);
                                gk.finite = st & RowStore::FINITE;
                                gk.converged = st & RowStore::CONVERGED;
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
                                        r_z = r_z * fast_exp(r_peak - val) + 1.0;
                                        r_peak = val;
                                    } else {
                                        r_z += fast_exp(val - r_peak);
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
                                const double sc = fast_exp(r_peak - val);
                                r_z = r_z * sc + 1.0; r_mp = r_mp * sc + fp_a; r_mn = r_mn * sc + fn_a;
                                r_peak = val;
                            } else {
                                const double w = fast_exp(val - r_peak);
                                r_z += w; r_mp += w * fp_a; r_mn += w * fn_a;
                            }
                        };
                        add_atom(1.0, f_act, 0.0);
                        add_atom(-1.0, 0.0, f_act);

                        if (std::isfinite(r_peak) && r_z > 0.0) {
                            Node& v = S.fresh[k];
                            v.log_mass = r_peak + std::log(r_z);
                            v.f_pos = r_mp / r_z;
                            v.f_neg = r_mn / r_z;
                            if (v.log_mass > M_lb) M_lb = v.log_mass;
                        }
                    }
                    return;
                }
            }
        }
    }

    const size_t cells = static_cast<size_t>(K) * C;
    S.psi.resize(cells); S.f_pos.resize(cells); S.f_neg.resize(cells); S.tau.resize(cells);
    slot_cube(g, s, ambig, S.psi.data(), S.f_pos.data(), S.f_neg.data(), S.tau.data(), S);
    // the cube's weights in place of ψ, each node's relative to its own best cell, and their θ-marginal
    S.row_base.resize(K);
    for (int k = 0; k < K; ++k) {
        double* row = S.psi.data() + static_cast<size_t>(k) * C;
        S.row_base[k] = *std::max_element(row, row + C);
        if (!std::isfinite(S.row_base[k])) continue;
        for (int t = 0; t < C; ++t) row[t] -= S.row_base[k];
    }
    transfer_rows::exp_row(S.psi.data(), cells);
    for (int k = 0; k < K; ++k) {
        if (!std::isfinite(S.row_base[k])) continue;
        double z = 0.0, pos = 0.0, neg = 0.0;
        for (size_t at = static_cast<size_t>(k) * C; at < static_cast<size_t>(k + 1) * C; ++at) {
            z += S.psi[at];
            pos += S.psi[at] * S.f_pos[at];
            neg += S.psi[at] * S.f_neg[at];
        }
        S.fresh[k].log_mass = S.row_base[k] + std::log(z);
        S.fresh[k].f_pos = pos / z;
        S.fresh[k].f_neg = neg / z;
    }
}

// The λ at which a peak narrower than a cell can stand between two nodes of the lattice, in S.lam: the strand cap, the
// one share at which gDNA and the RNA of a single strand give the observed split; the share at which the background
// alone explains an intron's count; and the edges of the RNA levels. A level is a lower limit, a profile that rises to
// the least RNA of its strand that agrees with it and is flat above. The posterior can end at the least RNA that agrees
// with one level, with both, or with one of them and the observed split. No node is laid within √ε₆₄ of another,
// because the slope over so short a cell, which `halve_cells` uses, is lost in rounding.
inline void narrow_peaks(const Grid& g, const SlotInputs& s, std::vector<double>& lam) {
    static const double apart = std::sqrt(std::numeric_limits<double>::epsilon());
    lam.clear();
    auto stand = [&](double fg) {
        const double l = std::log(fg) - std::log1p(-fg);
        if (!(l > g.lam[0] && l < g.lam[g.K - 1])) return;
        const double* next = std::lower_bound(g.lam, g.lam + g.K, l);
        if (*next - l > apart && l - next[-1] > apart) lam.push_back(l);
    };
    // the share of the + strand's RNA less that of the − strand's, as the observed split has it
    const double split = (s.u_pos / (s.u_pos + s.u_neg) - 0.5) / (g.kappa - 0.5);
    if (g.kappa != 0.5) stand(1.0 - std::abs(split));
    if (s.intron) stand(s.intron->mean / s.intron->count);
    if (s.row) {
        const auto least = [&](const double* level) {
            if (level == nullptr) return 0.0;
            const double u = s.row->u[std::max_element(level, level + s.row->knots) - level];
            return std::exp(u - delivered_log_scale(*s.row));
        };
        const double pos = least(s.row->pos), neg = least(s.row->neg);
        for (double rna : {pos, neg, pos + neg}) stand(1.0 - rna);
        if (g.kappa != 0.5)
            for (double rna : {2.0 * pos - split, 2.0 * neg + split}) stand(1.0 - rna);
    }
    std::sort(lam.begin(), lam.end());
    lam.erase(std::unique(lam.begin(), lam.end(), [](double a, double b) { return b - a <= apart; }), lam.end());
}

// How far a node's log mass lies below the mesh's highest, no farther than counts.
inline double depth(const Node& node, double peak) { return std::max(node.log_mass - peak, -DEAD_ROW_NATS); }

// The mesh's highest log mass, in S.peak, and every node's density over it. A node keeps what it has under one peak.
inline void weigh(Scratch& S) {
    static const double dead = std::exp(-DEAD_ROW_NATS);
    double peak = NEG_INF;
    for (const Node& node : S.mesh) peak = std::max(peak, node.log_mass);
    if (std::isfinite(peak))
        for (Node& node : S.mesh)
            if (peak != S.peak || node.density < 0.0)
                node.density = node.log_mass - peak > -DEAD_ROW_NATS ? std::exp(node.log_mass - peak) : dead;
    S.peak = peak;
}

// The mesh's next nodes, in S.lam: the midpoint of every cell that could misread more than an even share of the mass for
// one node of the lattice, 1/K. Between two nodes the posterior is read as the exponential that joins them. What that
// could misread is the area of a triangle over the cell, whose height is the greatest of three:
//   - how far the density bends: by how much the straight line of a neighbouring cell, carried across this one, misses
//     its other end;
//   - how far the fitted law departs, at a knot of its own, from the straight line between its values at the cell's ends;
//   - how high the density can rise between the two nodes. The law and the composition row are known there. A peak needs
//     the rest of the log mass to be concave, and then it lies below the lines of the two neighbouring cells, carried on.
// So the mesh finds a peak that stands between two nodes and follows it, however narrow it becomes. Those that the
// neighbouring cells cannot show have a node of their own from the start (`narrow_peaks`). Nothing about it is set by hand.
inline void halve_cells(const SlotInputs& s, double share, Scratch& S) {
    const std::vector<Node>& v = S.mesh;
    const size_t n = v.size();
    S.lam.clear();
    if (!std::isfinite(S.peak)) return;
    double mass = 0.0;
    for (size_t i = 0; i + 1 < n; ++i) mass += 0.5 * (v[i + 1].lam - v[i].lam) * (v[i].density + v[i + 1].density);
    const double most = 2.0 * share * mass;  // the width times the height of the largest triangle allowed
    // e^x − 1, and below one nat a bound of it that takes no exponential
    const auto lift = [](double x) { return x < 1.0 ? x * (1.0 + x) : std::expm1(x); };
    struct Line {
        double width, density, rest;  // a cell's width, and the slopes over it of the density and of the rest of the log mass
    };
    const auto line = [&](size_t i) {
        const Node &a = v[i], &b = v[i + 1];
        const double width = b.lam - a.lam, per = 1.0 / width;
        return Line{width, (b.density - a.density) * per, ((b.log_mass - b.row - b.law) - (a.log_mass - a.row - a.law)) * per};
    };
    const int knots = s.arm ? s.arm->G : 0;
    int j = 0;  // the law's next knot
    Line left = line(0), here = left;
    for (size_t i = 0; i + 1 < n; ++i) {
        const Node &a = v[i], &b = v[i + 1];
        const Line right = i + 2 < n ? line(i + 1) : here;
        const double top = std::max(a.density, b.density), mid = 0.5 * (a.lam + b.lam);
        double height = here.width * std::max(std::abs(here.density - left.density), std::abs(right.density - here.density));
        while (j < knots && s.arm->log_rho[j] <= a.log_rate) ++j;
        if (j < knots && s.arm->log_rho[j] < b.log_rate) {
            const double per = (b.law - a.law) / (b.log_rate - a.log_rate);
            double above = 0.0, below = 0.0;
            for (; j < knots && s.arm->log_rho[j] < b.log_rate; ++j) {
                const double off = s.arm->logP[j] - a.law - per * (s.arm->log_rho[j] - a.log_rate);
                above = std::max(above, off);
                below = std::max(below, -off);
            }
            height = std::max({height, top * lift(above), top * std::min(below, 1.0)});
        }
        const double rise = left.rest - here.rest, fall = here.rest - right.rest;
        if (rise > 0.0 && fall > 0.0) {
            // where in the cell the two lines meet, how far above the cell's own line, and the log density there
            const double sum = rise + fall;
            const bool finite_sum = std::isfinite(sum);
            const double t = finite_sum ? (fall / sum)
                                        : (std::isinf(fall) ? (std::isinf(rise) ? 0.5 : 1.0) : 0.0);
            const double over = finite_sum ? (here.width * rise * t)
                                           : (here.width / (1.0 / rise + 1.0 / fall));
            const double crest = a.log_mass + (b.log_mass - a.log_mass) * t + over - S.peak;
            if (crest > -DEAD_ROW_NATS) height = std::max(height, over < 1.0 ? top * lift(over) : std::exp(crest));
        }
        if (here.width * height > most && mid > a.lam && mid < b.lam) S.lam.push_back(mid);
        left = here;
        here = right;
    }
}

// Evaluate ψ at the nodes in S.lam and lay them into the mesh. The delivered composition row is linear between the
// lattice's nodes. Every other term is evaluated where the node is.
inline void lay_nodes(const Grid& g, const SlotInputs& s, Scratch& S) {
    S.grid.at(g, S.lam);
    SlotInputs in = s;
    in.atom = NEG_INF;
    if (s.row_prior) {
        S.prior.resize(S.lam.size());
        interp_profile(S.lam.data(), S.lam.size(), g.lam, s.row_prior, g.K, S.prior.data());
        in.row_prior = S.prior.data();
    }
    if (s.intron) {
        S.intron.resize(S.lam.size());
        for (size_t k = 0; k < S.lam.size(); ++k) S.intron[k] = s.intron->at(S.grid.fg[k]);
        in.intron_row = S.intron.data();
    }
    double best = NEG_INF;
    for (const Node& node : S.mesh) best = std::max(best, node.log_mass);
    marginalize(S.grid, in, S, nullptr, best);
    S.merged.resize(S.mesh.size() + S.fresh.size());
    std::merge(S.mesh.begin(), S.mesh.end(), S.fresh.begin(), S.fresh.end(), S.merged.begin(),
               [](const Node& a, const Node& b) { return a.lam < b.lam; });
    S.mesh.swap(S.merged);
}

// A slot's posterior in S.mesh, laid from the lattice until no cell is to be halved.
inline void lay_mesh(const Grid& g, const SlotInputs& s, Scratch& S, RowStore* kept) {
    marginalize(g, s, S, kept, NEG_INF);
    S.mesh.swap(S.fresh);
    for (narrow_peaks(g, s, S.lam);; ) {
        if (!S.lam.empty()) lay_nodes(g, s, S);
        weigh(S);
        halve_cells(s, 1.0 / g.K, S);
        if (S.lam.empty()) return;
    }
}

// A central part of a law, and where that part of a normal ends, in its standard deviations.
struct CentralPart {
    double share, normal;
};
// Whether a slot has a location, and how much information its count carries, is set by where the posterior's mass lies,
// its middle half. How much a located slot counts for in the landscape is set by the usual 95 %. A share ends at 1, so
// the middle half is narrow wherever chance shifts a slot of RNA toward gDNA, but its posterior then keeps more than
// one part in forty at no gDNA. 90 % does nearly as well. At 80 % a library without gDNA and with hardly any strand
// bias is assigned five times as much gDNA.
inline constexpr CentralPart MIDDLE_HALF{0.5, 0.6744897501960817}, CENTRAL_95{0.95, 1.9599639845400545};

// The posterior on the mesh, and the no-RNA atom beside it, `atom` its log mass (-inf: none): the median, the variance
// and the error of its log, the + strand's share of the RNA, and the log of the mesh's whole integral. The variance is
// that of the normal whose central 95 % is as wide as log f_g's, and the error the standard deviation of the one whose
// middle half is. Neither is a moment: the moments of a posterior of two modes are set by how far apart the two lie,
// however little the lower one holds. The atom's log odds are kept in S.atom_logodds. They stay meaningful for an atom
// many thousands of nats below the best node. The strands' share is read where the slot is open to `both`, else ½.
struct Readout {
    double fg, variance, error, w_pos, log_mass;
};

inline Readout read_mesh(double atom, bool both, Scratch& S) {
    const std::vector<Node>& v = S.mesh;
    const double peak = S.peak;
    S.atom_logodds = NEG_INF;
    // no share is possible: the gDNA end
    if (!std::isfinite(peak)) return Readout{sigmoid(v.back().lam), 0.0, 0.0, 0.5, NEG_INF};
    double mass = 0.0, pos = 0.0, neg = 0.0;
    S.cdf.assign(1, 0.0);
    for (size_t i = 0; i + 1 < v.size(); ++i) {
        const Node &a = v[i], &b = v[i + 1];
        const double from = depth(a, peak), to = depth(b, peak);
        const Cell c = join(b.lam - a.lam, from, to, to > from ? b.density : a.density, both);
        mass += c.mass;
        if (both) {
            pos += c.mass * (a.f_pos + (b.f_pos - a.f_pos) * c.mean);
            neg += c.mass * (a.f_neg + (b.f_neg - a.f_neg) * c.mean);
        }
        S.cdf.push_back(mass);
    }
    const double log_mass = peak + std::log(mass);
    if (atom > NEG_INF) S.atom_logodds = atom - log_mass;
    const double slab = sigmoid(-S.atom_logodds);
    // the log odds of the share that leaves `part` of the whole below it, infinite in the atom
    auto quantile = [&](double part) {
        if (part >= slab) return std::numeric_limits<double>::infinity();
        const double below = part / slab * mass;
        const size_t j = std::clamp<size_t>(std::lower_bound(S.cdf.begin(), S.cdf.end(), below) - S.cdf.begin(), 1,
                                            v.size() - 1) - 1;
        const double within = (below - S.cdf[j]) / (S.cdf[j + 1] - S.cdf[j]);
        const double d = depth(v[j + 1], peak) - depth(v[j], peak);
        const double t = d == 0.0 ? within : std::log1p(within * std::expm1(d)) / d;
        return v[j].lam + std::clamp(t, 0.0, 1.0) * (v[j + 1].lam - v[j].lam);
    };
    // the standard deviation of the normal whose central part is as wide as log f_g's
    auto spread = [&](const CentralPart& c) {
        const double upper = quantile(0.5 + 0.5 * c.share), lower = quantile(0.5 - 0.5 * c.share);
        return 0.5 * (log_expit(upper) - log_expit(lower)) / c.normal;
    };
    const double wide = spread(CENTRAL_95);
    return Readout{sigmoid(quantile(0.5)), wide * wide, spread(MIDDLE_HALF),
                   pos + neg > 0.0 ? pos / (pos + neg) : 0.5, log_mass};
}

// What ψ makes of a slot: the composition of its unspliced fragments, and the variance and the error of log f_g. All are
// 0 at a slot that holds nothing.
struct Solved {
    double f_g = 0.0, f_pos = 0.0, f_neg = 0.0, variance = 0.0, error = 0.0;
};

inline Solved solve_slot(const Grid& g, const SlotInputs& slot, Scratch& S, RowStore* kept = nullptr) {
    S.atom_logodds = NEG_INF;
    Solved out;
    if (!(slot.u_pos + slot.u_neg > 0.0)) return out;
    const SlotInputs s = as_read(g.law, slot);
    lay_mesh(g, s, S, kept);
    const Readout read = read_mesh(no_rna_evidence(g, s) + s.atom + g.log_reference, s.ap && s.an, S);
    out.f_g = std::clamp(read.fg, 0.0, 1.0);
    compose(out.f_g, read.w_pos, s.ap, s.an, out.f_pos, out.f_neg);
    out.variance = read.variance;
    out.error = read.error;
    return out;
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
