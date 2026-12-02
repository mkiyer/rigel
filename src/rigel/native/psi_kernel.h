// psi_kernel.h — ψ, the per-slot solve of the calibration sweep, on one slot's own (λ, θ) cube.
//
// Each slot with a live strand and a fragment is solved on its own cube in one pass, independent of every other slot
// and of the thread that takes it, so the read-out is chunk- and thread-exact. Over K λ cells (and, at an AMBIG slot,
// `n_tilt` θ nodes across the strand term's peak plus the two tilt atoms τ = ±1; a single-strand slot has one column,
// its live strand):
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
// Gate: tests/calibration/test_vertex_reference.py.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <vector>

#include "constants.h"
#include "transfer_rows.h"

namespace psi_kernel {

using transfer_rows::interp;
using transfer_rows::log_expit;
using transfer_rows::sigmoid;
using transfer_rows::strand_term;
using transfer_rows::strand_variance;

// The reference exponent of both arms (Jeffreys' ½), bound for the gates in `_solve_impl.testing`.
constexpr double JEFFREYS_REF = 0.5;
constexpr double PI = 3.14159265358979323846;
const double LOG_PI = std::log(PI), LOG_2 = std::log(2.0);
using rigel::NEG_INF;

// The θ quadrature's truncation: the strand term's mass outside the window is below double precision,
// erfc(√T) < ε₆₄ at T = −log ε₆₄ with ε₆₄ = 2⁻⁵² (numpy's finfo(float64).eps). The dispatcher derives the node
// count that resolves the peak inside that window from it (simplex_logodds.TILT_NODES), read as `rows.T_NATS`.
const double T_NATS = -std::log(std::numeric_limits<double>::epsilon());

// a delivered RNA level row (one row of simplex_logodds.CubeRows): the held profile per strand over
// u = log(ρ/ρ_ref) — the one grid `u` every row is on — the slot's total and RNA opportunity, the lanes'
// reference density
struct Delivered {
    const double* pos; const double* neg; const double* u;  // nullptr where a strand's profile is absent
    double total, opportunity, rho_ref;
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

// ---- Gauss-Legendre rule on [−1, 1] ---------------------------------------------------------------------

// Fill ascending abscissae `x[0..n-1]` and positive weights `w[0..n-1]` (summing to 2) for the n-point
// Gauss-Legendre rule, via Newton-Raphson on P_n(x).
inline void gauss_legendre(int n, double* x, double* w) {
    if (n == 1) {
        x[0] = 0.0;
        w[0] = 2.0;
        return;
    }
    const double tol = std::numeric_limits<double>::epsilon();
    const int half = (n + 1) / 2;
    for (int i = 0; i < half; ++i) {
        double z = (n % 2 == 1 && i == half - 1) ? 0.0 : -std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 1.0;
        for (int iter = 0; iter < std::numeric_limits<double>::digits; ++iter) {
            double p0 = 1.0, p1 = z;
            for (int k = 2; k <= n; ++k) {
                const double pk = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k;
                p0 = p1;
                p1 = pk;
            }
            pp = n * (z * p1 - p0) / (z * z - 1.0);
            const double dz = p1 / pp;
            z -= dz;
            if (std::fabs(dz) <= tol) break;
        }
        const double wt = 2.0 / ((1.0 - z * z) * pp * pp);
        x[i] = z;
        w[i] = wt;
        x[n - 1 - i] = -z;
        w[n - 1 - i] = wt;
    }
}

// ---- the θ window for one (slot, λ) --------------------------------------------------------------------
// At fixed λ the strand term is a Gaussian in τ with centre τ̂ = d/a and width σ_τ = σ_p/|a|
// (a = (1 − f_g)(κ − ½), d = u₊/n − ½); the window is where the term lies within T of its maximum on the
// domain — [τ̂ − ρ, τ̂ + ρ] ∩ [−1, 1] with ρ = √((clip(τ̂) − τ̂)² + 2σ_τ²T) — and the whole domain where the
// slot has no strand information. At the boundaries |τ̂| ≥ 1 the inward reach r = √(c² + Δ) − |c| is formed
// without cancellation as Δ / (hypot(c, √Δ) + |c|), and its angular span directly as 2·arcsin(√(r/2)).
struct TiltWindow {
    double th_lo, th_hi, span, sn0, cs0;
};

inline TiltWindow compute_tilt_window(double u_pos, double n, double var, double fg, double kappa) {
    const double half_pi = 0.5 * PI;
    const bool counted = n > 0.0;
    const double a = (1.0 - fg) * (kappa - 0.5);
    if (!counted || a == 0.0) return TiltWindow{-half_pi, half_pi, PI, -1.0, 0.0};
    const double d = u_pos / n - 0.5;
    const double sig_p = std::sqrt(var) / n;
    const double tau_hat = d / a;
    const double sig_tau = sig_p / std::fabs(a);
    const double delta = 2.0 * (sig_tau * sig_tau) * T_NATS;
    if (!std::isfinite(tau_hat) || !std::isfinite(delta))
        return TiltWindow{-half_pi, half_pi, PI, -1.0, 0.0};
    if (tau_hat >= 1.0) {
        const double c = 1.0 - tau_hat;
        const double denom = std::hypot(c, std::sqrt(delta)) + std::fabs(c);
        const double r = denom > 0.0 ? std::min(2.0, delta / denom) : 0.0;
        const double phi = 2.0 * std::asin(std::sqrt(0.5 * r));
        return TiltWindow{half_pi - phi, half_pi, phi, std::cos(phi), std::sin(phi)};
    }
    if (tau_hat <= -1.0) {
        const double c = -1.0 - tau_hat;
        const double denom = std::hypot(c, std::sqrt(delta)) + c;
        const double r = denom > 0.0 ? std::min(2.0, delta / denom) : 0.0;
        const double phi = 2.0 * std::asin(std::sqrt(0.5 * r));
        return TiltWindow{-half_pi, -half_pi + phi, phi, -1.0, 0.0};
    }
    const double rho = std::sqrt(delta);
    const double tau_lo = std::max(-1.0, tau_hat - rho);
    const double tau_hi = std::min(1.0, tau_hat + rho);
    double th_lo = std::asin(tau_lo);
    double th_hi = std::asin(tau_hi);
    double span = th_hi - th_lo;
    double sn0 = tau_lo;
    double cs0 = std::sqrt(std::max(0.0, (1.0 - tau_lo) * (1.0 + tau_lo)));
    if (span <= 0.0 && rho > 0.0) {
        const double cos_hat = std::sqrt(std::max(0.0, (1.0 - tau_hat) * (1.0 + tau_hat)));
        const double dth = rho / std::max(cos_hat, std::sqrt(0.5 * rho));
        span = std::min(PI, 2.0 * dth);
        th_lo = std::max(-half_pi, std::asin(tau_hat) - 0.5 * span);
        th_hi = std::min(half_pi, th_lo + span);
        span = th_hi - th_lo;
        sn0 = std::sin(th_lo);
        cs0 = std::cos(th_lo);
    }
    return TiltWindow{th_lo, th_hi, span, sn0, cs0};
}

inline void tilt_window(double u_pos, double n, double var, double fg, double kappa, double& th_lo, double& th_hi) {
    const TiltWindow w = compute_tilt_window(u_pos, n, var, fg, kappa);
    th_lo = w.th_lo;
    th_hi = w.th_hi;
}

// ---- one slot's cube ------------------------------------------------------------------------------------

struct SlotInputs {
    double u_pos, u_neg, fg_ref, fpos_ref, fneg_ref;
    bool ap, an;
    bool has_arm; double arm_shift;  // the fitted gDNA arm at this slot — its log M − log E — or no arm
    const double* row_prior;   // (K,) the delivered composition row, or nullptr
    const Delivered* row;      // the delivered RNA level row, or nullptr
    const double* intron_row = nullptr;  // (K,) an intron's abundance row against the intergenic background, or nullptr
    double intron_at_one = 0.0;  // the same abundance likelihood at the slot's full count, on the row's scale
    // the no-RNA atom: the log prior odds of "gDNA whole" against the lattice's reference mass, or -inf for none
    double atom = rigel::NEG_INF;
};

struct Grid {
    const double* lam; int K;
    // σ(λ); the two Jeffreys arms ½ log f_g + ½ log(1 − f_g); log of the clipped σ(λ), the fitted arm's abscissa; log σ(λ)
    std::vector<double> fg, jeffreys, log_frac, log_fg;
    // Precomputed Gauss-Legendre abscissae and log(w / π) for orders 1..n_tilt (order m starts at m*(m-1)/2).
    mutable std::vector<double> gl_x, gl_log_w;
    mutable std::once_flag gl_ready;
    double kappa;
    int n_tilt;
    const Arm* arm;  // the fitted gDNA arm, built or not
    double log_reference_coverage;  // the finite lattice's Jeffreys mass in units of the full Beta integral
    explicit Grid(const double* lam_, int K_, double kappa_, int n_tilt_, const Arm* arm_)
        : lam(lam_), K(K_), kappa(kappa_), n_tilt(n_tilt_), arm(arm_) {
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
        for (int k = 0; k < K; ++k) {
            fg[k] = sigmoid(lam[k]);
            log_fg[k] = log_expit(lam[k]);
            jeffreys[k] = JEFFREYS_REF * log_fg[k] + JEFFREYS_REF * log_expit(-lam[k]);
            log_frac[k] = arm_abscissa(fg[k]);
        }
        const double peak = *std::max_element(jeffreys.begin(), jeffreys.end());
        double sum = 0.0;
        for (double r : jeffreys) sum += std::exp(r - peak);
        log_reference_coverage = peak + std::log(sum) + std::log((lam[1] - lam[0]) / PI);
    }
    void prepare_rules() const {
        std::call_once(gl_ready, [this] {
            const int highest = std::max(n_tilt, 24);
            const size_t nt = static_cast<size_t>(highest);
            const size_t total = nt * (nt + 1) / 2;
            gl_x.resize(total);
            gl_log_w.resize(total);
            for (int m = 1; m <= highest; ++m) {
                const size_t off = gl_offset(m);
                gauss_legendre(m, gl_x.data() + off, gl_log_w.data() + off);
                for (int j = 0; j < m; ++j) gl_log_w[off + j] = std::log(gl_log_w[off + j]) - LOG_PI;
            }
        });
    }
    static size_t gl_offset(int m) {
        const size_t ms = static_cast<size_t>(m);
        return ms * (ms - 1) / 2;
    }
    int columns(bool ambig) const { return ambig ? n_tilt + 2 : 1; }
};

// Scalar linear interpolation on strictly increasing `xp[0..K-1]`, ends held constant. An open interval
// with a -inf endpoint evaluates to -inf without forming inf - inf or inf * 0.
inline double interp_scalar(double x, const double* xp, const double* fp, int K) {
    if (std::isnan(x)) return x;
    if (x <= xp[0]) return fp[0];
    if (x >= xp[K - 1]) return fp[K - 1];
    int lo = 0, hi = K;
    while (lo < hi) {
        const int mid = (lo + hi) >> 1;
        if (xp[mid] <= x) lo = mid + 1; else hi = mid;
    }
    const int j = lo - 1;
    if (j >= K - 1 || x == xp[j]) return fp[j];
    const double f0 = fp[j], f1 = fp[j + 1];
    if (!std::isfinite(f0) || !std::isfinite(f1)) {
        if (std::isnan(f0) || std::isnan(f1)) return std::numeric_limits<double>::quiet_NaN();
        return (f0 == NEG_INF || f1 == NEG_INF) ? NEG_INF : std::numeric_limits<double>::infinity();
    }
    return f0 + (f1 - f0) / (xp[j + 1] - xp[j]) * (x - xp[j]);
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
inline void strand_tilt_row(double u_pos, double n, double var, double fg, double kappa, int Kt, double* tk,
                            double* wk) {
    const TiltWindow w = compute_tilt_window(u_pos, n, var, fg, kappa);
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

struct TiltPanel {
    double a, b, Ja, Jb, Jpeak, Jmin;
};

struct JointTiltScratch {
    std::vector<double> slopes_pos, slopes_neg;
    std::vector<uint8_t> keep_pos, keep_neg, finite_pos, finite_neg;
    std::vector<double> bps, tau_bps, extra, Jvals, lm;
    std::vector<TiltPanel> panels;
    std::vector<int> counts;
    std::vector<double> left_limit, right_limit;
    bool hard_support = false;
    struct Node {
        double tau, joint, log_mass;
    };
    std::vector<Node> nodes;
};

// Append all interior stationary points in (lo, hi) of J(τ) when one strand profile has nonzero slope b:
// in s = 1 + sign·τ ∈ (0, 2) with h = 1 + sign·τ̂, J'(τ) = 0 ⇔ s² − h·s − b·σ_τ² = 0, solved without
// cancellation via hypot / Citardauq and mapped to θ via 2·arcsin(√(s/2)).
inline void add_single_strand_extrema(double h, double b, double sig_tau, double sign, double lo, double hi,
                                      std::vector<double>& extra) {
    const double half_pi = 0.5 * PI;
    auto push_s = [&](double s) {
        if (s > 0.0 && s < 2.0) {
            const double alpha = 2.0 * std::asin(std::sqrt(0.5 * s));
            const double th = sign > 0.0 ? (-half_pi + alpha) : (half_pi - alpha);
            if (th > lo && th < hi) extra.push_back(th);
        }
    };
    const double bs2 = b * (sig_tau * sig_tau);
    if (b > 0.0) {
        const double root = std::hypot(h, 2.0 * std::sqrt(b) * sig_tau);
        const double s_pos = h >= 0.0 ? 0.5 * (h + root) : (2.0 * bs2) / (root - h);
        push_s(s_pos);
    } else if (b < 0.0 && h > 0.0) {
        const double disc = h * h + 4.0 * bs2;
        if (disc >= 0.0) {
            const double root = std::sqrt(disc);
            const double sum = h + root;
            push_s(0.5 * sum);
            if (sum > 0.0) push_s((-2.0 * bs2) / sum);
        }
    }
}

// Fill one λ row's Kt continuous tilt nodes and log-weights for the joint strand + delivered RNA level integrand:
// locate every breakpoint (strand window, mapped profile slope/support changes, and all smooth interior
// stationary points), trim each monotone segment to J(θ) ≥ J_max − T, and distribute the Kt Gauss-Legendre
// nodes across active panels.
inline void joint_tilt_row(const Grid& g, const SlotInputs& s, double n, double var, double half_log_var, int k,
                           double log_sr, JointTiltScratch& W, double* tk, double* wk) {
    const int K = g.K, Kt = g.n_tilt;
    const Delivered& row = *s.row;
    const double fg = g.fg[k], f_act = 1.0 - fg;
    const double c_k = f_act > 0.0 ? std::log(0.5 * f_act) + log_sr : NEG_INF;
    if (!std::isfinite(c_k)) {
        strand_tilt_row(s.u_pos, n, var, fg, g.kappa, Kt, tk, wk);
        return;
    }
    const double half_pi = 0.5 * PI;
    const double eps = std::numeric_limits<double>::epsilon();
    const double a = f_act * (g.kappa - 0.5);
    const double tau_hat_raw = (n > 0.0 && a != 0.0) ? (s.u_pos / n - 0.5) / a : 0.0;
    const double sig_tau_raw = (n > 0.0 && a != 0.0) ? (std::sqrt(var) / n) / std::fabs(a) : 0.0;
    const double sig_tau2 = sig_tau_raw * sig_tau_raw;
    const bool has_strand = n > 0.0 && a != 0.0 && std::isfinite(tau_hat_raw) && std::isfinite(sig_tau_raw) &&
                            std::isfinite(sig_tau2) && sig_tau2 > 0.0;
    const double tau_hat = has_strand ? tau_hat_raw : 0.0;
    const double sig_tau = has_strand ? sig_tau_raw : 0.0;
    const double u_lo = row.u[0], u_hi = row.u[K - 1];
    const double sp_lo = std::exp(u_lo - c_k);
    const double sp_hi = std::exp(u_hi - c_k);

    auto eval_J_tau = [&](double tv) {
        const double p = 0.5 + a * tv;
        double v = strand_term(s.u_pos, n, p, var, half_log_var);
        if (row.pos != nullptr) {
            const double sp = 1.0 + tv;
            if (sp <= sp_lo) v += row.pos[0];
            else if (sp >= sp_hi) v += row.pos[K - 1];
            else v += interp_scalar(std::log(sp) + c_k, row.u, row.pos, K);
        }
        if (row.neg != nullptr) {
            const double sn = 1.0 - tv;
            if (sn <= sp_lo) v += row.neg[0];
            else if (sn >= sp_hi) v += row.neg[K - 1];
            else v += interp_scalar(std::log(sn) + c_k, row.u, row.neg, K);
        }
        return v;
    };
    auto eval_J = [&](double th) { return eval_J_tau(std::clamp(std::sin(th), -1.0, 1.0)); };

    // 1. Collect candidate breakpoints in θ ∈ [−π/2, π/2].
    W.bps.clear();
    W.bps.push_back(-half_pi);
    W.bps.push_back(half_pi);
    if (has_strand) {
        const TiltWindow sw = compute_tilt_window(s.u_pos, n, var, fg, g.kappa);
        W.bps.push_back(sw.th_lo);
        W.bps.push_back(sw.th_hi);
        W.bps.push_back(std::asin(std::clamp(tau_hat, -1.0, 1.0)));
    }
    const double u_cap = c_k + LOG_2;
    auto add_knots = [&](const double* prof, const std::vector<uint8_t>& keep, double sign) {
        if (prof == nullptr) return;
        for (int j = 0; j < K; ++j) {
            if (row.u[j] >= u_cap) break;
            if (!keep[j]) continue;
            const double z = row.u[j] - u_cap;
            const double alpha = 2.0 * std::asin(std::exp(0.5 * z));
            const double th = sign > 0.0 ? (-half_pi + alpha) : (half_pi - alpha);
            if (th > -half_pi && th < half_pi) W.bps.push_back(th);
        }
    };
    add_knots(row.pos, W.keep_pos, 1.0);
    add_knots(row.neg, W.keep_neg, -1.0);

    auto sort_dedup = [&](std::vector<double>& v) {
        std::sort(v.begin(), v.end());
        size_t w = 0;
        const double dedup_tol = 16.0 * eps;
        for (size_t i = 0; i < v.size(); ++i) {
            if (w == 0 || v[i] - v[w - 1] > dedup_tol) v[w++] = v[i];
        }
        if (w > 0 && v.back() > v[w - 1]) v[w - 1] = v.back();
        v.resize(w);
    };
    sort_dedup(W.bps);

    // 2. Insert ALL smooth interior stationary points (both local maxima and local minima) on each segment
    //    (bps[i], bps[i+1]), walking the sorted grid indices forward (pos) and backward (neg).
    W.tau_bps.resize(W.bps.size());
    for (size_t i = 0; i < W.bps.size(); ++i) W.tau_bps[i] = std::clamp(std::sin(W.bps[i]), -1.0, 1.0);
    W.extra.clear();
    int jp = 0, jn = K - 2;
    for (size_t i = 0; i + 1 < W.bps.size(); ++i) {
        const double lo = W.bps[i], hi = W.bps[i + 1];
        const double tlo = W.tau_bps[i], thi = W.tau_bps[i + 1];
        const double mid_tau = 0.5 * (tlo + thi);
        double bp = 0.0, bm = 0.0;
        bool seg_finite = true;
        if (row.pos != nullptr) {
            const double sp = 1.0 + mid_tau;
            if (sp <= sp_lo) seg_finite = seg_finite && std::isfinite(row.pos[0]);
            else if (sp >= sp_hi) seg_finite = seg_finite && std::isfinite(row.pos[K - 1]);
            else {
                const double uv = std::clamp(std::log(sp) + c_k, u_lo, u_hi);
                while (jp + 1 < K - 1 && row.u[jp + 1] <= uv) ++jp;
                if (!W.finite_pos[jp]) seg_finite = false;
                else bp = W.slopes_pos[jp];
            }
        }
        if (row.neg != nullptr && seg_finite) {
            const double sn = 1.0 - mid_tau;
            if (sn <= sp_lo) seg_finite = seg_finite && std::isfinite(row.neg[0]);
            else if (sn >= sp_hi) seg_finite = seg_finite && std::isfinite(row.neg[K - 1]);
            else {
                const double uv = std::clamp(std::log(sn) + c_k, u_lo, u_hi);
                while (jn > 0 && row.u[jn] > uv) --jn;
                if (!W.finite_neg[jn]) seg_finite = false;
                else bm = W.slopes_neg[jn];
            }
        }
        if (!seg_finite || (bp == 0.0 && bm == 0.0)) continue;
        if (!has_strand) {
            if ((bp > 0.0 && bm > 0.0) || (bp < 0.0 && bm < 0.0)) {
                const double t_star = (bp - bm) / (bp + bm);
                if (t_star > tlo && t_star < thi) W.extra.push_back(std::asin(t_star));
            }
        } else if (bm == 0.0) {
            add_single_strand_extrema(1.0 + tau_hat, bp, sig_tau, 1.0, lo, hi, W.extra);
        } else if (bp == 0.0) {
            add_single_strand_extrema(1.0 - tau_hat, bm, sig_tau, -1.0, lo, hi, W.extra);
        } else {
            // Clearing σ_τ²(1 − t²) > 0 in J'(t) = 0 gives the monic cubic
            //   P(t) = t³ − τ̂·t² − c1·t + c0,
            // with c1 = 1 + (bp + bm)·σ_τ² and c0 = τ̂ + (bp − bm)·σ_τ².
            // Split [tlo, thi] at the real roots of P'(t) = 3t² − 2τ̂t − c1 into at most 3 monotone
            // subintervals, and solve every sign change via safeguarded Newton.
            const double c1 = 1.0 + (bp + bm) * sig_tau2;
            const double c0 = tau_hat + (bp - bm) * sig_tau2;
            auto poly = [&](double t) { return ((t - tau_hat) * t - c1) * t + c0; };
            auto dpoly = [&](double t) { return (3.0 * t - 2.0 * tau_hat) * t - c1; };
            double splits[4];
            int n_splits = 0;
            splits[n_splits++] = tlo;
            const double disc4 = tau_hat * tau_hat + 3.0 * c1;
            if (disc4 > 0.0) {
                const double sq = std::sqrt(disc4);
                double r1, r2;
                if (tau_hat != 0.0) {
                    const double q = tau_hat + (tau_hat > 0.0 ? sq : -sq);
                    r1 = q / 3.0;
                    r2 = -c1 / q;
                    if (r1 > r2) std::swap(r1, r2);
                } else {
                    r1 = -sq / 3.0;
                    r2 = sq / 3.0;
                }
                if (r1 > tlo && r1 < thi) splits[n_splits++] = r1;
                if (r2 > tlo && r2 < thi && r2 > splits[n_splits - 1]) splits[n_splits++] = r2;
            }
            splits[n_splits++] = thi;
            for (int s_idx = 0; s_idx + 1 < n_splits; ++s_idx) {
                double ta = splits[s_idx], tb = splits[s_idx + 1];
                const double pa_v = poly(ta), pb_v = poly(tb);
                if (pa_v == 0.0) {
                    if (ta > tlo && ta < thi) W.extra.push_back(std::asin(ta));
                    continue;
                }
                if ((pa_v > 0.0 && pb_v > 0.0) || (pa_v < 0.0 && pb_v < 0.0)) continue;
                if (pb_v == 0.0) continue;  // handled as left endpoint of next subinterval or thi
                const bool pos_left = pa_v > 0.0;
                double t = 0.5 * (ta + tb);
                for (int it = 0; it < std::numeric_limits<double>::digits; ++it) {
                    const double f = poly(t);
                    if (f == 0.0) break;
                    if ((f > 0.0) == pos_left) ta = t; else tb = t;
                    if (tb - ta <= 8.0 * eps * (1.0 + std::fabs(t))) break;
                    const double df = dpoly(t);
                    const double tn = df != 0.0 ? t - f / df : 0.5 * (ta + tb);
                    t = (tn > ta && tn < tb) ? tn : 0.5 * (ta + tb);
                }
                if (t > tlo && t < thi) W.extra.push_back(std::asin(t));
            }
        }
    }
    if (!W.extra.empty()) {
        W.bps.insert(W.bps.end(), W.extra.begin(), W.extra.end());
        sort_dedup(W.bps);
        W.tau_bps.resize(W.bps.size());
        for (size_t i = 0; i < W.bps.size(); ++i) W.tau_bps[i] = std::clamp(std::sin(W.bps[i]), -1.0, 1.0);
    }

    // 3. Evaluate J at breakpoints and trim active segments to J(θ) ≥ J_max − T_NATS.
    double Jmax = NEG_INF;
    if (W.hard_support) {
        // A finite knot adjoining an impossible interval has two different one-sided
        // limits. Select the interpolation segment at an interior point and continue
        // that segment to its two ends. Round-tripping a knot through sin and log
        // can land one ulp on the impossible side.
        auto level_limits = [&](const double* prof, double sign, double mid, double left, double right, double& jl,
                                double& jr) {
            if (!prof) return;
            auto level = [&](double tau) { return c_k + std::log1p(sign * tau); };
            const double x = level(mid);
            if (x <= u_lo || x >= u_hi) {
                const double endpoint = prof[x <= u_lo ? 0 : K - 1];
                jl += endpoint;
                jr += endpoint;
                return;
            }
            const int i = static_cast<int>(std::upper_bound(row.u, row.u + K, x) - row.u) - 1;
            if (!std::isfinite(prof[i]) || !std::isfinite(prof[i + 1])) {
                jl = jr = NEG_INF;
                return;
            }
            const double slope = (prof[i + 1] - prof[i]) / (row.u[i + 1] - row.u[i]);
            jl += slope == 0.0 ? prof[i] : prof[i] + slope * (level(left) - row.u[i]);
            jr += slope == 0.0 ? prof[i] : prof[i] + slope * (level(right) - row.u[i]);
        };
        W.left_limit.resize(W.bps.size() - 1);
        W.right_limit.resize(W.bps.size() - 1);
        for (size_t i = 0; i + 1 < W.bps.size(); ++i) {
            const double left = W.tau_bps[i], right = W.tau_bps[i + 1];
            const double mid = std::sin(0.5 * (W.bps[i] + W.bps[i + 1]));
            double jl = strand_term(s.u_pos, n, 0.5 + a * left, var, half_log_var);
            double jr = strand_term(s.u_pos, n, 0.5 + a * right, var, half_log_var);
            level_limits(row.pos, 1.0, mid, left, right, jl, jr);
            level_limits(row.neg, -1.0, mid, left, right, jl, jr);
            W.left_limit[i] = jl;
            W.right_limit[i] = jr;
            Jmax = std::max({Jmax, jl, jr});
        }
    } else {
        W.Jvals.resize(W.bps.size());
        jp = 0;
        jn = K - 2;
        for (size_t i = 0; i < W.bps.size(); ++i) {
            const double tv = W.tau_bps[i];
            const double p = 0.5 + a * tv;
            double v = strand_term(s.u_pos, n, p, var, half_log_var);
            if (row.pos != nullptr) {
                const double sp = 1.0 + tv;
                if (sp <= sp_lo)
                    v += row.pos[0];
                else if (sp >= sp_hi)
                    v += row.pos[K - 1];
                else {
                    const double uv = std::clamp(std::log(sp) + c_k, u_lo, u_hi);
                    while (jp + 1 < K - 1 && row.u[jp + 1] <= uv) ++jp;
                    if (uv == row.u[jp])
                        v += row.pos[jp];
                    else if (W.finite_pos[jp])
                        v += row.pos[jp] + W.slopes_pos[jp] * (uv - row.u[jp]);
                    else
                        v = NEG_INF;
                }
            }
            if (row.neg != nullptr && std::isfinite(v)) {
                const double sn = 1.0 - tv;
                if (sn <= sp_lo)
                    v += row.neg[0];
                else if (sn >= sp_hi)
                    v += row.neg[K - 1];
                else {
                    const double uv = std::clamp(std::log(sn) + c_k, u_lo, u_hi);
                    while (jn > 0 && row.u[jn] > uv) --jn;
                    if (uv == row.u[jn])
                        v += row.neg[jn];
                    else if (W.finite_neg[jn])
                        v += row.neg[jn] + W.slopes_neg[jn] * (uv - row.u[jn]);
                    else
                        v = NEG_INF;
                }
            }
            W.Jvals[i] = v;
            if (v > Jmax) Jmax = v;
        }
    }
    if (!std::isfinite(Jmax)) {
        strand_tilt_row(s.u_pos, n, var, fg, g.kappa, Kt, tk, wk);
        if (W.hard_support) std::fill_n(wk, Kt, NEG_INF);
        return;
    }
    const double cutoff = Jmax - T_NATS;

    // Trim crossing segments to where J crosses cutoff, stopping early once the bracket is ≤ 5% of the
    // trimmed panel width (and resolving steep cliffs all the way down to float64 precision).
    W.panels.clear();
    for (size_t i = 0; i + 1 < W.bps.size(); ++i) {
        const double a0 = W.bps[i], b0 = W.bps[i + 1];
        const double Ja = W.hard_support ? W.left_limit[i] : W.Jvals[i];
        const double Jb = W.hard_support ? W.right_limit[i] : W.Jvals[i + 1];
        if (!(Ja >= cutoff) && !(Jb >= cutoff)) continue;
        double pa = a0, pb = b0, pJa = Ja, pJb = Jb;
        if (Ja >= cutoff && !(Jb >= cutoff)) {
            double lo = a0, hi = b0;
            for (int it = 0; it < std::numeric_limits<double>::digits; ++it) {
                if (lo > a0 && (hi - lo) <= 0.05 * (lo - a0)) break;
                const double mid = 0.5 * (lo + hi);
                if (mid == lo || mid == hi) break;
                if (eval_J(mid) >= cutoff) lo = mid; else hi = mid;
            }
            pb = hi;
            pJb = eval_J(pb);
            if (!std::isfinite(pJb)) {
                pb = lo;
                pJb = eval_J(pb);
            }
        } else if (!(Ja >= cutoff) && Jb >= cutoff) {
            double lo = a0, hi = b0;
            for (int it = 0; it < std::numeric_limits<double>::digits; ++it) {
                if (hi < b0 && (hi - lo) <= 0.05 * (b0 - hi)) break;
                const double mid = 0.5 * (lo + hi);
                if (mid == lo || mid == hi) break;
                if (eval_J(mid) >= cutoff) hi = mid; else lo = mid;
            }
            pa = lo;
            pJa = eval_J(pa);
            if (!std::isfinite(pJa)) {
                pa = hi;
                pJa = eval_J(pa);
            }
        }
        if (pb > pa && std::isfinite(pJa) && std::isfinite(pJb))
            W.panels.push_back(TiltPanel{pa, pb, pJa, pJb, std::max(pJa, pJb), std::min(pJa, pJb)});
    }
    if (W.panels.empty()) {
        strand_tilt_row(s.u_pos, n, var, fg, g.kappa, Kt, tk, wk);
        return;
    }

    auto panel_log_mass = [&](const TiltPanel& p) {
        const double width = std::max(p.b - p.a, std::numeric_limits<double>::min());
        const double dJ = p.Jpeak - p.Jmin;
        const double base = std::log(width) + (p.Jpeak - Jmax);
        if (dJ <= std::sqrt(eps)) return base;
        return base + std::log(-std::expm1(-dJ) / dJ);
    };

    // 4. Prune panels whose mass is below float64 precision relative to the total active mass.
    auto compute_lm = [&]() {
        W.lm.resize(W.panels.size());
        double lmax = NEG_INF;
        for (size_t i = 0; i < W.panels.size(); ++i) {
            W.lm[i] = panel_log_mass(W.panels[i]);
            if (W.lm[i] > lmax) lmax = W.lm[i];
        }
        if (!std::isfinite(lmax)) return NEG_INF;
        double sum = 0.0;
        for (double v : W.lm) sum += std::exp(v - lmax);
        return lmax + std::log(sum);
    };
    const double lm_tot = compute_lm();
    if (W.panels.size() > 1 && std::isfinite(lm_tot)) {
        size_t w = 0;
        for (size_t i = 0; i < W.panels.size(); ++i) {
            if (W.lm[i] >= lm_tot - T_NATS) W.panels[w++] = W.panels[i];
        }
        if (w > 0) W.panels.resize(w);
    }

    // Integrate every active piece before reducing a complex row to the public
    // Kt-column cube. The solve reads total mass and the first tilt moment at each
    // lambda. Two bracketing quadrature nodes represent both exactly for a group,
    // including groups separated by zero likelihood.
    const size_t groups = static_cast<size_t>(Kt / 2);
    if (W.panels.size() > groups) {
        for (size_t group = 0; group < groups; ++group) {
            const size_t begin = group * W.panels.size() / groups;
            const size_t end = (group + 1) * W.panels.size() / groups;
            W.nodes.clear();
            double peak = NEG_INF;
            for (size_t i = begin; i < end; ++i) {
                const auto& panel = W.panels[i];
                const double mid = 0.5 * (panel.a + panel.b), half = 0.5 * (panel.b - panel.a);
                const double log_half = std::log(half);
                // Flat, short pieces need only a low-order rule. Keep the full
                // rule on steep pieces, including truncated support boundaries.
                const double difficulty = 0.5 * (panel.Jpeak - panel.Jmin) + 8.0 * half;
                const int order = 6 + static_cast<int>(std::ceil(std::min(18.0, difficulty)));
                const size_t offset = Grid::gl_offset(order);
                for (int j = 0; j < order; ++j) {
                    const double tau = std::sin(mid + half * g.gl_x[offset + j]);
                    const double joint = eval_J_tau(tau);
                    if (!std::isfinite(joint)) continue;
                    const double mass = joint + log_half + g.gl_log_w[offset + j];
                    W.nodes.push_back({tau, joint, mass});
                    peak = std::max(peak, mass);
                }
            }
            const size_t first = 2 * group;
            if (W.nodes.empty()) {
                tk[first] = tk[first + 1] = 0.0;
                wk[first] = wk[first + 1] = NEG_INF;
                continue;
            }
            const double origin = W.nodes.front().tau;
            double total = 0.0, moment = 0.0;
            for (const auto& node : W.nodes) {
                const double mass = std::exp(node.log_mass - peak);
                total += mass;
                moment += mass * (node.tau - origin);
            }
            const double mean = std::clamp(origin + moment / total, origin, W.nodes.back().tau);
            const auto hi = std::lower_bound(W.nodes.begin(), W.nodes.end(), mean,
                                             [](const JointTiltScratch::Node& v, double tau) { return v.tau < tau; });
            const auto lo = hi == W.nodes.begin() ? hi : hi - 1;
            const double log_mass = peak + std::log(total);
            if (hi->tau == mean || hi->tau == lo->tau) {
                tk[first] = tk[first + 1] = hi->tau;
                wk[first] = wk[first + 1] = (log_mass - hi->joint) - LOG_2;
            } else {
                const double q = (mean - lo->tau) / (hi->tau - lo->tau);
                tk[first] = lo->tau;
                tk[first + 1] = hi->tau;
                wk[first] = (log_mass - lo->joint) + std::log1p(-q);
                wk[first + 1] = (log_mass - hi->joint) + std::log(q);
            }
        }
        if (Kt % 2) {
            tk[Kt - 1] = tk[Kt - 2];
            wk[Kt - 2] -= LOG_2;
            wk[Kt - 1] = wk[Kt - 2];
        }
        return;
    }

    // 6. Allocate Kt Gauss-Legendre nodes greedily by estimated panel quadrature error.
    const size_t P = W.panels.size();
    compute_lm();
    W.counts.assign(P, 1);
    auto log_err = [&](size_t i, int cnt) {
        const TiltPanel& p = W.panels[i];
        const double d_eff = std::max(p.Jpeak - p.Jmin, p.b - p.a);
        return W.lm[i] - 2.0 * cnt * std::log1p(4.0 * cnt / std::max(d_eff, eps));
    };
    for (int rem = Kt - static_cast<int>(P); rem > 0; --rem) {
        size_t best = 0;
        double best_e = log_err(0, W.counts[0]);
        for (size_t i = 1; i < P; ++i) {
            const double e = log_err(i, W.counts[i]);
            if (e > best_e) { best_e = e; best = i; }
        }
        ++W.counts[best];
    }

    // 7. Emit the Kt composite Gauss-Legendre nodes and log-weights (normalised by 1/π).
    int out = 0;
    for (size_t i = 0; i < P; ++i) {
        const int cnt = W.counts[i];
        const size_t off = Grid::gl_offset(cnt);
        const double* gx = g.gl_x.data() + off;
        const double* glw = g.gl_log_w.data() + off;
        const double half = 0.5 * (W.panels[i].b - W.panels[i].a);
        const double mid = 0.5 * (W.panels[i].a + W.panels[i].b);
        const double log_half = half > 0.0 ? std::log(half) : NEG_INF;
        for (int j = 0; j < cnt; ++j, ++out) {
            const double th = mid + half * gx[j];
            tk[out] = std::clamp(std::sin(th), -1.0, 1.0);
            wk[out] = log_half > NEG_INF ? log_half + glw[j] : NEG_INF;
        }
    }
}

inline double delivered_log_scale(const Delivered& row) {
    if (!(row.total > 0.0 && row.opportunity > 0.0 && row.rho_ref > 0.0)) return NEG_INF;
    return (std::log(row.total) - std::log(row.opportunity)) - std::log(row.rho_ref);
}

// The tilt grid of one slot's cube, (K, C): a single-strand slot's one column is its live strand (τ = ±1); an AMBIG
// slot's are, per λ cell, the windowed θ nodes with their quadrature log-weights − log π (resolving the strand term
// alone when no RNA level row is delivered, or the joint strand + delivered integrand when one is), then the two
// atoms τ = ±1 at log-weight 0. `log_w` arrives zeroed.
inline void tilt_grid(const Grid& g, const SlotInputs& s, bool ambig, double n, double var, double half_log_var,
                      double* tau, double* log_w) {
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
            strand_tilt_row(s.u_pos, n, var, g.fg[k], g.kappa, Kt, tk, wk);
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
    if (!std::isfinite(log_sr)) {
        strand_only();
        return;
    }
    JointTiltScratch W;
    bool any_feature = false;
    auto prep_profile = [&](const double* prof, std::vector<double>& slopes, std::vector<uint8_t>& keep,
                            std::vector<uint8_t>& finite_seg) {
        if (prof == nullptr) return;
        slopes.assign(K - 1, 0.0);
        finite_seg.assign(K - 1, 0);
        keep.assign(K, 0);
        for (int j = 0; j < K - 1; ++j) {
            if (std::isfinite(prof[j]) && std::isfinite(prof[j + 1])) {
                finite_seg[j] = 1;
                slopes[j] = (prof[j + 1] - prof[j]) / (row.u[j + 1] - row.u[j]);
                if (slopes[j] != 0.0) any_feature = true;
            } else {
                any_feature = true;
                W.hard_support = true;
            }
        }
        keep[0] = (slopes[0] != 0.0 || !finite_seg[0]) ? 1 : 0;
        keep[K - 1] = (slopes[K - 2] != 0.0 || !finite_seg[K - 2]) ? 1 : 0;
        for (int j = 1; j < K - 1; ++j) {
            keep[j] = (finite_seg[j] != finite_seg[j - 1] || (finite_seg[j] && slopes[j] != slopes[j - 1])) ? 1 : 0;
        }
    };
    prep_profile(row.pos, W.slopes_pos, W.keep_pos, W.finite_pos);
    prep_profile(row.neg, W.slopes_neg, W.keep_neg, W.finite_neg);
    if (!any_feature) {
        strand_only();
        return;
    }
    g.prepare_rules();
    for (int k = 0; k < K; ++k) {
        double* tk = tau + static_cast<size_t>(k) * C;
        double* wk = log_w + static_cast<size_t>(k) * C;
        joint_tilt_row(g, s, n, var, half_log_var, k, log_sr, W, tk, wk);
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
        interp_profile(u.data(), cells, row.u, prof, K, r.data());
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
                      double* tau, std::vector<double>& scratch) {
    const int K = g.K, C = g.columns(ambig);
    const double n = s.u_pos + s.u_neg;
    const double var = strand_variance(n, s.fg_ref, s.fpos_ref, s.fneg_ref, g.kappa);
    const double half_log_var = 0.5 * std::log(var);
    scratch.assign(static_cast<size_t>(K) * C, 0.0);
    double* log_w = scratch.data();
    tilt_grid(g, s, ambig, n, var, half_log_var, tau, log_w);
    // ψ before the delivered level row and the weights: strand + the Jeffreys arms + the fitted arm at the cell's
    // density + an intron's abundance row and the delivered composition row
    for (int k = 0; k < K; ++k) {
        const double fg = g.fg[k], f_act = 1.0 - fg;
        const double delivered = s.row_prior ? s.row_prior[k] : 0.0;
        const double base = g.jeffreys[k] + (s.has_arm ? g.arm->at(g.log_frac[k], s.arm_shift) : 0.0) +
                            (s.intron_row ? (s.intron_row[k] + delivered) : delivered);
        for (int t = 0; t < C; ++t) {
            const size_t at = static_cast<size_t>(k) * C + t;
            const double tv = tau[at];
            f_pos[at] = f_act * (1.0 + tv) / 2.0;
            f_neg[at] = f_act * (1.0 - tv) / 2.0;
            const double p = 0.5 * fg + g.kappa * f_pos[at] + (1.0 - g.kappa) * f_neg[at];
            psi[at] = strand_term(s.u_pos, n, p, var, half_log_var) + base;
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
    return strand_term(s.u_pos, n, 0.5, var, half_log_var) + (s.has_arm ? g.arm->at(0.0, s.arm_shift) : 0.0)
        + s.intron_at_one + (s.row_prior ? s.row_prior[K - 1] : 0.0) + delivered_at_one + std::log(tilt_mass);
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

struct Scratch {
    std::vector<double> psi, f_pos, f_neg, tau, log_w, post_lam, cdf;
    double atom_logodds = rigel::NEG_INF;  // the last solve's log posterior odds of the atom against the lattice
};

// one slot, solved: the cube, one posterior over it, the read-out
inline void solve_slot(const Grid& g, const SlotInputs& s, Scratch& S, double& fg_out, double& fp_out, double& fn_out,
                       double& vg_out) {
    const bool ambig = s.ap && s.an;
    const int K = g.K, C = g.columns(ambig);
    const size_t cells = static_cast<size_t>(K) * C;
    S.psi.resize(cells); S.f_pos.resize(cells); S.f_neg.resize(cells); S.tau.resize(cells);
    const double at_one = slot_cube(g, s, ambig, S.psi.data(), S.f_pos.data(), S.f_neg.data(), S.tau.data(), S.log_w);
    // one posterior over the cube (max-shifted), its θ-marginal per λ, the RNA-mass moments
    double m = NEG_INF;
    for (size_t at = 0; at < cells; ++at) if (S.psi[at] > m) m = S.psi[at];
    if (!std::isfinite(m)) m = 0.0;
    S.post_lam.assign(K, 0.0);
    for (size_t at = 0; at < cells; ++at) S.psi[at] -= m;
    rigel::fast_exp_inplace(S.psi.data(), cells);  // the cube's weights, in place of ψ
    double z = 0.0, m_pos = 0.0, m_neg = 0.0;
    for (int k = 0; k < K; ++k) {
        double row = 0.0;
        for (int t = 0; t < C; ++t) {
            const size_t at = static_cast<size_t>(k) * C + t;
            const double p = S.psi[at];
            row += p;
            m_pos += p * S.f_pos[at];
            m_neg += p * S.f_neg[at];
        }
        S.post_lam[k] = row;
        z += row;
    }
    // Keep the two supports distinct. Log evidence remains meaningful even for a null many thousands
    // of nats below the best cell. Its log f_g is zero, so only the slab contributes to the moments.
    S.atom_logodds = s.atom > NEG_INF && z > 0.0
        ? (at_one - m) + s.atom + g.log_reference_coverage - std::log(z) : NEG_INF;
    const double slab = sigmoid(-S.atom_logodds);
    const double inv_z = z > 0.0 ? 1.0 / z : 0.0;
    for (int k = 0; k < K; ++k) S.post_lam[k] *= inv_z;
    m_pos *= inv_z; m_neg *= inv_z;
    // the λ read-out on the θ-marginal: the ½-quantile and the log-variance moment
    const double f_g = S.atom_logodds > 0.0 ? 1.0 :
        posterior_quantile(S.post_lam.data(), g.lam, K, S.cdf, 0.5 / slab);
    double e1 = 0.0, e2 = 0.0;
    for (int k = 0; k < K; ++k) {
        const double lf = g.log_fg[k];
        e1 += S.post_lam[k] * lf;
        e2 += S.post_lam[k] * (lf * lf);
    }
    const double var_g = std::max(slab * (e2 - slab * e1 * e1), 0.0);
    // the tilt share, and the composition as the image of the two parameters; a slot with no counts reports 0
    const double rna = m_pos + m_neg;
    const double w_pos = rna > 0.0 ? m_pos / rna : 0.5;
    const bool active = (s.u_pos + s.u_neg) > 0.0;
    if (!active) { fg_out = fp_out = fn_out = vg_out = 0.0; return; }
    fg_out = std::clamp(f_g, 0.0, 1.0);
    compose(fg_out, w_pos, s.ap, s.an, fp_out, fn_out);
    vg_out = var_g;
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
                                   rho[r]});
    }
    return R;
}

}  // namespace psi_kernel
