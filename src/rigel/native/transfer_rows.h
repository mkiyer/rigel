// transfer_rows.h — the row constructors of the composition transfer, shared by the transfer's builders, pass and
// solve (`transfer_kernel.h`) and ψ's kernel (`psi_kernel.h`), and bound for the gates in `_solve_impl.testing`.
// Each function is a pure function of one face's or one node's numbers over the solve grid `lam`
// (`f_g = sigma(lam)`, K points) and writes a max-normalised log-row.
// Gate: tests/calibration/test_transfer_*.py, which recompute with these functions.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <vector>

#if defined(__SSE2__)
#include <emmintrin.h>
#endif

#include "constants.h"
#include "fast_exp.h"
#include "lanes.h"
#include "log_gamma.h"

namespace transfer_rows {

using rigel::log_gamma;

// A row whose spread across the λ lattice (`ptp`) is at most this is flat: it carries no information on the composition,
// so it is neither claimed, transported nor summed. Chosen, not derived.
constexpr double FLAT_ROW_SPREAD = 1.0e-9;
// A fraction is held this far inside (0, 1) before its log or a division by its complement. Chosen, not derived.
constexpr double FRACTION_EDGE = 1.0e-9;
// A strand probability is held this far inside (0, 1) before its log, so a cell at a vertex under a sense fraction
// of 0 or 1 costs a finite amount a fragment. Chosen, not derived.
constexpr double STRAND_PROB_EDGE = 1.0e-15;
// A mass is floored here before its log: above the smallest normal double, so the log is finite (about −690.8).
constexpr double LOG_FLOOR = 1.0e-300;
// NONE, or one of the three composition rules a directed face can carry; bound by name as `testing.RULE_CODES`
constexpr int NONE = 0, FORWARD = 1, TRANSPORT = 2, SPLICE_OUT = 3;

// ---- two lanes --------------------------------------------------------------------------------------

// The solve works on two numbers side by side (`lanes.h`). AVX2's four, chosen at run time, would take 1 to 5 % off a
// calibration's sweeps.
using rigel::exp_row;
using rigel::LANES;
using rigel::load;
using rigel::store;
using Lanes = rigel::Lanes<>;

// The compiler puts no two std::sqrt side by side, for one may have an error to report.
RIGEL_IN_LANES Lanes sqrt_lanes(Lanes x) {
#if defined(__SSE2__)
    return _mm_sqrt_pd(x);
#else
    return Lanes{std::sqrt(x[0]), std::sqrt(x[1])};
#endif
}

// A row's length where whole lanes run over its end.
constexpr int whole_lanes(int K) { return (K + LANES - 1) / LANES * LANES; }

// Sums that go side by side, for one alone waits on each of its additions.
constexpr int SUMS = 4 * LANES;

// out[j] = 0 + a[j]·k[0] + a[j + 1]·k[1] + …, `terms` of them, for j in [0, n), each sum in that order.
inline void convolve(const double* a, const double* k, int terms, int n, double* out) {
    int j = 0;
    for (; j + SUMS <= n; j += SUMS) {
        Lanes sum[4] = {};
        for (int t = 0; t < terms; ++t)
            for (int q = 0; q < 4; ++q) sum[q] += load(a + j + t + q * LANES) * k[t];
        std::memcpy(out + j, sum, sizeof sum);
    }
    for (; j < n; ++j) {
        double sum = 0.0;
        for (int t = 0; t < terms; ++t) sum += a[j + t] * k[t];
        out[j] = sum;
    }
}

// ---- scalar pieces ---------------------------------------------------------------------------------

// log(1 + a / b) = log((a + b) / b) for positive finite a, b, avoiding overflow when a >> b and cancellation when a << b.
inline double log1p_ratio(double a, double b) {
    if (a <= b) return std::log1p(a / b);
    return std::log(a) - std::log(b) + std::log1p(b / a);
}

// lgamma(x + y) - lgamma(x) - y * log(x) for x >= 12 and |y| <= 0.1 * x via the exact Stirling difference.
// Formulated in r = y / x so 2*x + y and x + y never overflow even at x ~ DBL_MAX.
inline double lgamma_diff_shifted(double x, double y) {
    const double r = y / x;
    const double v = r / (2.0 + r);
    const double v2 = v * v;
    double s = 1.0 / 15.0;
    s = s * v2 + 1.0 / 13.0;
    s = s * v2 + 1.0 / 11.0;
    s = s * v2 + 1.0 / 9.0;
    s = s * v2 + 1.0 / 7.0;
    s = s * v2 + 1.0 / 5.0;
    s = s * v2 + 1.0 / 3.0;
    const double main = (y - 1.0) * v + (y + (y - 1.0) * v) * v2 * s;

    const double t = r / (1.0 + r);
    const double q = 1.0 / (1.0 + r);
    const double q2 = q * q;
    const double inv_x = 1.0 / x;
    const double inv_x2 = inv_x * inv_x;
    // B_{2k} / (2k * (2k - 1)) for k = 1..6; at x >= 12 truncation is below 1e-16.
    constexpr double COEFFS[6] = {
        1.0 / 12.0,
        -1.0 / 360.0,
        1.0 / 1260.0,
        -1.0 / 1680.0,
        1.0 / 1188.0,
        -691.0 / 360360.0,
    };
    double a_poly = 1.0;
    double xp = inv_x;
    double bern = 0.0;
    for (double c : COEFFS) {
        bern += c * a_poly * xp;
        a_poly = 1.0 + q + q2 * a_poly;
        xp *= inv_x2;
    }
    return main - t * bern;
}

// x - log(1+x). In a deviance the linear terms cancel at the fitted mean.
inline double log1p_remainder(double x) {
    if (std::fabs(x) >= 0.125) return x - std::log1p(x);
    if (std::fabs(x) < 1e-8) return x * x * (0.5 - x / 3.0);
    double term = x * x;
    double sum = 0.5 * term;
    for (int k = 3; k <= 24; ++k) {
        term *= -x;
        sum += term / k;
    }
    return sum;
}

// The Stirling correction to log Gamma(x+1), used only at x >= 12.
inline double stirling_error(double x) {
    const double t = 1.0 / x, q = t * t;
    return t *
           (1.0 / 12 + q * (-1.0 / 360 + q * (1.0 / 1260 + q * (-1.0 / 1680 + q * (1.0 / 1188 - q * 691.0 / 360360)))));
}

// The nonnegative deviance from the fitted count x to x + d. log_ratio()
// supplies log((x+d)/x) when forming the ratio would round it to zero or overflow.
template <class LogRatio>
double count_deviance(double x, double d, LogRatio&& log_ratio) {
    const double q = d / x;
    if (std::fabs(q) < 0.125) return x * log1p_remainder(q);
    const double log_mean_ratio = q >= -0.5 && std::isfinite(q) ? std::log1p(q) : log_ratio();
    return d - x * log_mean_ratio;
}

// log NegBinom(g; mean mu, size r) at continuous g >= 0, mu >= 0, r in (0, +inf], one g and one r at any mean: a row
// reads it at every node, and only the mean moves. Cancellation-free across the entire domain including the Poisson limit
// r -> +inf and fractional g.
class NegBinomial {
    enum Form { ZERO, POISSON_SADDLE, SADDLE, POISSON, WIDE_SIZE, GAMMAS };
    double g_, size_, log_size_, head_ = 0.0;  // head_: the terms without the mean
    Form form_ = ZERO;

  public:
    NegBinomial(double g, double size) : g_(g), size_(size), log_size_(std::log(size)) {
        if (!(g > 0.0) || std::isinf(g) || !(size > 0.0)) return;  // no term is read
        constexpr double log_two_pi = 1.83787706640934548356;
        if (g >= 12.0 && size >= 12.0) {
            const double log_pois_scale = -0.5 * (log_two_pi + std::log(g)) - stirling_error(g);
            form_ = std::isinf(size) ? POISSON_SADDLE : SADDLE;
            head_ = std::isinf(size) ? log_pois_scale
                                     : log_pois_scale - 0.5 * log1p_ratio(g, size) + stirling_error(g + size) - stirling_error(size);
        } else if (std::isinf(size)) {
            form_ = POISSON;
            head_ = log_gamma(g + 1.0);
        } else if (size >= 12.0 && g <= 0.1 * size) {
            form_ = WIDE_SIZE;
            head_ = lgamma_diff_shifted(size, g) - log_gamma(g + 1.0);
        } else {
            form_ = GAMMAS;
            head_ = g + 1.0 >= 12.0 && std::fabs(size - 1.0) <= 0.1 * (g + 1.0)
                        ? lgamma_diff_shifted(g + 1.0, size - 1.0) + (size - 1.0) * std::log(g + 1.0) - log_gamma(size)
                        : log_gamma(g + size) - log_gamma(size) - log_gamma(g + 1.0);
        }
    }

    double at(double mu) const {
        const double g = g_, size = size_;
        if (std::isnan(g) || std::isnan(mu) || std::isnan(size) || mu < 0.0 || !(size > 0.0))
            return std::numeric_limits<double>::quiet_NaN();
        if (g < 0.0) return rigel::NEG_INF;
        if (mu == 0.0) return g == 0.0 ? 0.0 : rigel::NEG_INF;
        if (std::isinf(g) || std::isinf(mu)) return rigel::NEG_INF;
        if (form_ == POISSON_SADDLE) return head_ - count_deviance(g, mu - g, [&] { return std::log(mu) - std::log(g); });
        if (form_ == SADDLE) {
            // Write the NB mass as a binomial saddlepoint with complementary
            // deviations d and -d. The O(g log g) terms never enter the calculation.
            const double d = size >= mu ? (mu - g) / (1.0 + mu / size) : ((mu - g) * (size / mu)) / (1.0 + size / mu);
            const double dg = count_deviance(g, d, [&] { return log1p_ratio(size, g) - log1p_ratio(size, mu); });
            const double dr = count_deviance(size, -d, [&] { return log1p_ratio(g, size) - log1p_ratio(mu, size); });
            return head_ - dg - dr;
        }
        if (form_ == POISSON) return g * std::log(mu) - mu - head_;
        if (form_ == ZERO && std::isinf(size)) return -mu;
        // size·log(1 + mean/size), whose quotient underflows where the mean is far the smaller, and g·log(1 + size/mean):
        // both read one log1p, of the smaller over the larger
        const bool below = mu <= size;
        const double q = below ? mu / size : size / mu, rest = std::log1p(q);
        const double log_mu = below && form_ == ZERO ? 0.0 : std::log(mu);
        const double held = !below ? size * (log_mu - log_size_ + rest) : q < 1.0e-8 ? mu * (1.0 - 0.5 * q) : size * rest;
        if (form_ == ZERO) return -held;
        if (form_ == WIDE_SIZE) return head_ - held + g * ((below ? log_mu : log_size_) - rest);
        return head_ - held - g * (mu < size ? log_size_ - log_mu + rest : rest);
    }
};

inline double log_negbinom(double g, double mu, double size) { return NegBinomial(g, size).at(mu); }

// trigamma(x) = zeta(2, x): the recurrence up to x >= 12, then the asymptotic series through
// B_14 / x^15, whose truncation there is below 1e-17 relative.
inline double trigamma(double x) {
    if (!(x > 0.0))  // the recurrence below never ends at x <= 0
        return x == 0.0 ? std::numeric_limits<double>::infinity() : std::numeric_limits<double>::quiet_NaN();
    double acc = 0.0;
    while (x < 12.0) {
        acc += 1.0 / (x * x);
        x += 1.0;
    }
    const double x2 = 1.0 / (x * x);
    double s = 1.0 / x + 0.5 * x2;
    double p = x2 / x;  // 1/x^3
    s += p / 6.0;
    p *= x2; s -= p / 30.0;
    p *= x2; s += p / 42.0;
    p *= x2; s -= p / 30.0;
    p *= x2; s += p * 5.0 / 66.0;
    p *= x2; s -= p * 691.0 / 2730.0;
    p *= x2; s += p * 7.0 / 6.0;
    return acc + s;
}

inline double count_logvar(double n) { return trigamma(n + 0.5); }

// step_price(n_s, a_s, n_x, a_x): both counts' counting plus the discrepancy beyond it.
inline double step_price(double n_s, double a_s, double n_x, double a_x) {
    double v = count_logvar(n_s) + count_logvar(n_x);
    if (n_s > 0.0 && n_x > 0.0) {
        const double l = std::log((n_x / a_x) / (n_s / a_s));
        v += std::max(0.0, l * l - (1.0 / n_s + 1.0 / n_x));
    }
    return v;
}

inline double sigmoid(double x) { return 1.0 / (1.0 + std::exp(-x)); }  // scipy.special.expit
// scipy.special.log_expit: log sigma(x), exact in the depleted tail (never forms 1 - sigma)
inline double log_expit(double x) { return x < 0.0 ? x - std::log1p(std::exp(x)) : -std::log1p(std::exp(-x)); }

// The strand term at one cell: the binomial log-likelihood of the + column count u_pos among the slot's n at
// p = ½ f_g + κ f_+ + (1 − κ) f_−. Its coefficient does not depend on the cell and is left out. Concave in p.
inline double strand_prob(double p) { return std::clamp(p, STRAND_PROB_EDGE, 1.0 - STRAND_PROB_EDGE); }
template <class LogP, class LogQ>
double strand_term_of(double u_pos, double n, LogP&& log_p, LogQ&& log_q) {
    if (!(n > 0.0)) return 0.0;
    const double u_neg = n - u_pos;
    double ll = 0.0;
    if (u_pos > 0.0) ll += u_pos * log_p();
    if (u_neg > 0.0) ll += u_neg * log_q();
    return ll;
}
inline double strand_term(double u_pos, double n, double p) {
    const double pc = strand_prob(p);
    return strand_term_of(u_pos, n, [&] { return std::log(pc); }, [&] { return std::log(1.0 - pc); });
}
// Its slope in τ at p = ½ + aτ: a·(u₊/p − u₋/(1 − p)).
inline double strand_term_slope(double u_pos, double n, double a, double tau) {
    const double u_neg = n - u_pos;
    const double pc = std::clamp(0.5 + a * tau, STRAND_PROB_EDGE, 1.0 - STRAND_PROB_EDGE);
    return a * ((u_pos > 0.0 ? u_pos / pc : 0.0) - (u_neg > 0.0 ? u_neg / (1.0 - pc) : 0.0));
}

// ---- the strand term where a place's split scatters -------------------------------------------------

// How the RNA of one strand lies on the genome's plus column: at the rate `kappa` or 1 − kappa, by its strand. The split
// that a slot's composition leads to expect is p = ½ f_g + (1 − f_g)·(that rate), and the split of its own place lies
// `spread` from p, as a standard deviation, whatever the slot holds. So n fragments show a split p as surely as
// n/(1 + (n − 1)·ρ) of a place that did not scatter, ρ = spread²/(p(1 − p)) (`alike`).
//
// Where the slot's RNA is of one strand, each composition is held against the split observed, q, at what the fragments are
// worth where that composition holds: log L = −n/(1 + (n − 1)·ρ)·KL(q ‖ p). It reads a slot as the beta-binomial of the
// same mean and spread does, without its log-gammas. So what the strands of a deep slot show is bounded. At a spread of 0 it
// is the binomial of `strand_term`.
struct StrandLaw {
    double kappa = 0.5, spread = 0.0;

    // At κ = ½ every composition leads to expect one split, and the strands are uninformative whatever the spread.
    bool scatters() const { return spread > 0.0 && kappa != 0.5; }
    // The correlation of two fragments' strands at a slot whose split is expected at p.
    double alike(double p) const { return spread * spread / (p * (1.0 - p)); }

    // A slot's two counts as the term reads them: how many, the share on the plus column, and that share's own log
    // likelihood a fragment.
    struct Seen {
        double n, q, best;
        Seen(double u_pos, double u_neg) : n(u_pos + u_neg), q(n > 0.0 ? u_pos / n : 0.5) {
            best = (q > 0.0 ? q * std::log(q) : 0.0) + (q < 1.0 ? (1.0 - q) * std::log1p(-q) : 0.0);
        }
        // The term where the split is expected at p, from `alike(p)`, log p and log(1 − p).
        double at(double alike, double log_p, double log_q) const {
            const double fit = (q > 0.0 ? q * log_p : 0.0) + (q < 1.0 ? (1.0 - q) * log_q : 0.0);
            return n / (1.0 + std::max(n - 1.0, 0.0) * alike) * (fit - best);
        }
    };
    double at(const Seen& seen, double p) const {
        const double held = strand_prob(p);
        return seen.at(alike(held), std::log(held), std::log1p(-held));
    }

    // RNA that lay more often on the other strand than on its own would be that of the other strand. So at a slot that
    // admits RNA of the + strand alone (`plus`), or of the − strand alone, the fragments on the other column count as long as
    // they leave the mean of the place's own rate, whose law is a Beta of the library's mean and spread, no nearer to them
    // than ½.
    void cap(bool plus, double& u_pos, double& u_neg) const {
        if (!scatters()) return;
        const bool on_plus = plus == (kappa > 0.5);
        double& other = on_plus ? u_neg : u_pos;
        const double size = std::max(0.0, 1.0 / alike(kappa) - 1.0);
        other = std::min(other, (on_plus ? u_pos : u_neg) + std::abs(2.0 * kappa - 1.0) * size);
    }
    // Where both strands' RNA may lie there, the tilt between them is integrated under the binomial, on the counts at what
    // they are worth at the split they show, but no nearer 0 or 1 than RNA of one strand leads to expect.
    void weigh(double& u_pos, double& u_neg) const {
        const double n = u_pos + u_neg;
        if (!scatters() || !(n > 1.0)) return;
        const double edge = std::min(kappa, 1.0 - kappa);
        const double worth = 1.0 / (1.0 + (n - 1.0) * alike(std::clamp(u_pos / n, edge, 1.0 - edge)));
        u_pos *= worth;
        u_neg *= worth;
    }
};

// ---- row pieces (length K) ---------------------------------------------------------------------------

inline double vmax(const double* r, int K) {
    double m = r[0];
    if (std::isnan(m)) return m;
    for (int j = 1; j < K; ++j) {
        if (std::isnan(r[j])) return r[j];
        if (r[j] > m) m = r[j];
    }
    return m;
}
inline double vmin(const double* r, int K) {
    double m = r[0];
    if (std::isnan(m)) return m;
    for (int j = 1; j < K; ++j) {
        if (std::isnan(r[j])) return r[j];
        if (r[j] < m) m = r[j];
    }
    return m;
}
inline double ptp(const double* r, int K) { return vmax(r, K) - vmin(r, K); }

// A row with no shape: its spread is within FLAT_ROW_SPREAD (a spread that is not a number counts as flat). Such a row
// carries no information on the composition.
inline bool is_flat(const double* r, int K) { return !(ptp(r, K) > FLAT_ROW_SPREAD); }

// Copy src into dst shifted so its maximum is 0. An all-(-inf) row (every grid hypothesis impossible) has no finite
// relative preference and maps to the flat 0 row rather than producing NaN from (-inf) - (-inf). NaN propagates.
// Return the input maximum so callers can distinguish a normalized row
// from a fallback for all-impossible or non-finite input.
inline double norm_copy(const double* src, int K, double* dst) {
    if (K <= 0) return rigel::NEG_INF;
    const double m = vmax(src, K);
    if (std::isnan(m)) {
        std::fill(dst, dst + K, m);
        return m;
    }
    if (m == rigel::NEG_INF) {
        std::fill(dst, dst + K, 0.0);
        return m;
    }
    if (!std::isfinite(m)) {
        if (dst != src) std::copy(src, src + K, dst);
        return m;
    }
    for (int j = 0; j < K; ++j) dst[j] = src[j] - m;
    return m;
}

inline void norm_inplace(double* r, int K) { norm_copy(r, K, r); }

// numpy.interp(x, xp, fp, left, right) for increasing (not necessarily strictly) xp of length K.
inline void interp(const double* x, int n, const double* xp, const double* fp, int K, double left,
                   double right, double* out) {
    int j = -1;  // the last query's interval, which the next walks from instead of searching: a row's queries are ordered
    for (int i = 0; i < n; ++i) {
        const double xv = x[i];
        if (std::isnan(xv)) { out[i] = xv; continue; }
        if (xv < xp[0]) { out[i] = left; continue; }
        if (xv > xp[K - 1]) { out[i] = right; continue; }
        if (j >= 0) {
            while (j + 1 < K && xp[j + 1] <= xv) ++j;
            while (xp[j] > xv) --j;
        } else {
            int lo = 0, hi = K;  // upper_bound: the largest j with xp[j] <= xv
            while (lo < hi) {
                const int mid = (lo + hi) >> 1;
                if (xp[mid] <= xv) lo = mid + 1; else hi = mid;
            }
            j = lo - 1;
        }
        if (j >= K - 1 || xv == xp[j]) { out[i] = fp[j]; continue; }
        if (std::isnan(fp[j]) || std::isnan(fp[j + 1])) {
            out[i] = std::numeric_limits<double>::quiet_NaN();
            continue;
        }
        if (fp[j] == fp[j + 1]) { out[i] = fp[j]; continue; }
        if (fp[j] == rigel::NEG_INF || fp[j + 1] == rigel::NEG_INF) { out[i] = rigel::NEG_INF; continue; }
        out[i] = fp[j] + (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]) * (xv - xp[j]);
    }
}

// blur_row: the delta-method counting width — a Gaussian blur of variance v along lam on a
// max-normalised log-row, edge-padded; a non-positive v only re-normalises. The kernel reaches
// BLUR_HALF_WIDTH_SD standard deviations each side: the Gaussian mass beyond them is erfc(4/√2) ≈ 6.3e-5.
constexpr double BLUR_HALF_WIDTH_SD = 4.0;
// Upper bound on blur_radius so 2 * half + 1 and K + 2 * half stay inside signed 32-bit int.
constexpr int BLUR_MAX_RADIUS = (std::numeric_limits<int>::max() - 1) / 4;
// Above this radius, dlam / sqrt(v) <= 4 / 65536 ≈ 6.1e-5, so the continuous-wing Gaussian quadrature matches
// the discrete sum to < 1e-12 while avoiding O(half) allocations.
constexpr int BLUR_DIRECT_MAX_RADIUS = 65536;

// The kernel's half-width in grid steps, at least one and bounded against integer overflow.
inline int blur_radius(double v, double step) {
    if (!(v > 0.0) || !(step > 0.0)) return 1;
    if (std::isfinite(v) && std::isinf(step)) return 1;
    if (!std::isfinite(v)) return BLUR_MAX_RADIUS;
    const double raw = std::ceil(BLUR_HALF_WIDTH_SD * std::sqrt(v) / step);
    if (!std::isfinite(raw) || raw >= static_cast<double>(BLUR_MAX_RADIUS)) return BLUR_MAX_RADIUS;
    return std::max(static_cast<int>(raw), 1);
}

inline void blur_row_asymptotic(const double* norm_in, int K, double dlam, double v, double* out,
                                std::vector<double>& scratch) {
    const double m_in = vmax(norm_in, K);
    if (std::isnan(m_in)) {
        std::fill(out, out + K, m_in);
        return;
    }
    if (std::isinf(v)) {
        std::fill(out, out + K, 0.0);
        return;
    }
    constexpr double HALF_PI = 1.57079632679489661923;
    constexpr double INV_SQRT2 = 0.70710678118654752440;
    const double sigma = std::sqrt(v);
    const double delta = dlam / sigma;
    const double log_wing_scale = 0.5 * std::log(HALF_PI) + std::log(sigma) - std::log(dlam);
    const double half_width = std::ceil(BLUR_HALF_WIDTH_SD / delta);
    const double tail_edge = std::isfinite(half_width) ? (half_width + 0.5) * delta : BLUR_HALF_WIDTH_SD;
    const double erfc_hi = std::erfc(tail_edge * INV_SQRT2);
    scratch.resize(static_cast<size_t>(K) + 2u);
    double* terms = scratch.data();
    for (int j = 0; j < K; ++j) {
        int nt = 0;
        double peak = rigel::NEG_INF;
        const double diff_l = std::erfc((j + 0.5) * delta * INV_SQRT2) - erfc_hi;
        if (diff_l > 0.0 && norm_in[0] != rigel::NEG_INF) {
            const double tl = norm_in[0] + log_wing_scale + std::log(diff_l);
            terms[nt++] = tl;
            if (tl > peak) peak = tl;
        }
        const double diff_r = std::erfc((K - 1 - j + 0.5) * delta * INV_SQRT2) - erfc_hi;
        if (diff_r > 0.0 && norm_in[K - 1] != rigel::NEG_INF) {
            const double tr = norm_in[K - 1] + log_wing_scale + std::log(diff_r);
            terms[nt++] = tr;
            if (tr > peak) peak = tr;
        }
        for (int i = 0; i < K; ++i) {
            if (norm_in[i] == rigel::NEG_INF || std::abs(i - j) > half_width) continue;
            const double z = (i - j) * delta;
            const double ti = norm_in[i] - 0.5 * z * z;
            terms[nt++] = ti;
            if (ti > peak) peak = ti;
        }
        if (nt == 0 || !std::isfinite(peak)) {
            out[j] = rigel::NEG_INF;
            continue;
        }
        double acc = 0.0;
        for (int k = 0; k < nt; ++k) acc += std::exp(terms[k] - peak);
        out[j] = peak + std::log(acc);
    }
    norm_inplace(out, K);
}

// Flux evaluates an extended input but retains only its middle. It still
// normalizes with the peak on the full domain before cropping.
inline void blur_row_at_step(const double* row, int K, double dlam, double v, double* out,
                             std::vector<double>& scratch, int trim = 0) {
    if (K <= 0) return;
    const double m0 = norm_copy(row, K, out);
    if (std::isnan(m0) || m0 == rigel::NEG_INF) return;
    if (v > 0.0 && K > 1 && dlam > 0.0 && std::isfinite(dlam)) {
        const int half = blur_radius(v, dlam);
        if (!std::isfinite(v) || half > BLUR_DIRECT_MAX_RADIUS) {
            std::vector<double> norm_in(out, out + K);
            blur_row_asymptotic(norm_in.data(), K, dlam, v, out, scratch);
            return;
        }
        const int W = 2 * half + 1;
        scratch.resize(2u * static_cast<size_t>(W) + (static_cast<size_t>(K) + 2u * static_cast<size_t>(half)) +
                       2u * static_cast<size_t>(K));
        double* kern = scratch.data();
        double* logkern = kern + W;
        double* edged = logkern + W;
        double* pr = edged + (K + 2 * half);
        double* sum = pr + K;
        for (int t = 0; t < W; ++t) {
            const double x = (t - half) * dlam;
            logkern[t] = kern[t] = -0.5 * x * x / v;
        }
        exp_row(kern, static_cast<size_t>(W));
        double ksum = 0.0;
        for (int t = 0; t < W; ++t) ksum += kern[t];
        for (int t = 0; t < W; ++t) kern[t] /= ksum;
        // the row's probabilities, edge-padded
        std::copy(out, out + K, edged + half);
        exp_row(edged + half, static_cast<size_t>(K));
        std::fill(edged, edged + half, edged[half]);
        std::fill(edged + half + K, edged + K + 2 * half, edged[half + K - 1]);
        convolve(edged, kern, W, K, sum);  // the kernel is symmetric
        for (int j = 0; j < K; ++j) {
            const double s = sum[j];
            if (s >= std::numeric_limits<double>::min()) {
                pr[j] = std::log(s);
            } else if ((j < trim || j >= K - trim) && std::isfinite(m0)) {
                // A normalized finite input has a unit peak. Its central
                // weight alone is at least 1/W, so an underflowing sum in
                // discarded padding cannot set the normalizer.
                pr[j] = rigel::NEG_INF;
            } else {
                // Preserve the same convolution below the normal probability
                // range; a probability floor would erase relative evidence.
                double peak = rigel::NEG_INF;
                for (int t = 0; t < W; ++t) {
                    const int i = std::clamp(j + t - half, 0, K - 1);
                    peak = std::max(peak, out[i] + logkern[t]);
                }
                if (peak == rigel::NEG_INF) {
                    pr[j] = peak;
                    continue;
                }
                double scaled = 0.0;
                for (int t = 0; t < W; ++t) {
                    const int i = std::clamp(j + t - half, 0, K - 1);
                    scaled += std::exp(out[i] + logkern[t] - peak);
                }
                pr[j] = peak + std::log(scaled) - std::log(ksum);
            }
        }
        std::copy(pr, pr + K, out);
    }
    norm_inplace(out, K);
}

inline void blur_row(const double* row, int K, const double* lam, double v, double* out,
                     std::vector<double>& scratch) {
    blur_row_at_step(row, K, K > 1 ? lam[1] - lam[0] : 0.0, v, out, scratch);
}

inline void lower_side(const double* p, int K, double* out) {
    double m = rigel::NEG_INF;
    for (int j = 0; j < K; ++j) {
        if (p[j] > m) m = p[j];
        out[j] = m;
    }
    norm_inplace(out, K);
}

// fold_min: the pointwise minimum of the parts already accumulated in out (the first part copied in, the rest
// folded in here), then max-normalised by the caller — bounds intersect, they do not multiply.
inline void fold_min(const double* p, int K, double* out) {
    for (int j = 0; j < K; ++j) out[j] = std::min(out[j], p[j]);
}

// face_map_lambda(share, n_u, a_g_b, a_r_b, e_g_e, e_r_e, s), `share` the gDNA share σ(λ) at each node
inline void face_map_lambda(const double* share, int K, double n_u, double a_g_b, double a_r_b, double e_g_e,
                            double e_r_e, double s, double* out) {
    for (int j = 0; j < K; ++j) {
        const double g_arm = n_u * share[j] / a_g_b * e_g_e;
        const double r_arm = (n_u * (1.0 - share[j]) / a_r_b + s) * e_r_e;
        out[j] = std::log(std::max(g_arm, LOG_FLOOR)) - std::log(std::max(r_arm, LOG_FLOOR));
    }
}

// The premise of a composition message, that one composition holds on both sides of a face, as a law of how far apart the
// two lie. With the chance PREMISE_HOLDS they are one. Otherwise they differ by a normal displacement whose scale may be
// any from one grid step to the grid's span, every octave alike: at a displacement of m steps, on a grid of n = K − 1,
//
//   ∫_1^n N(m; 0, s²) ds/s / ln n = (Φ(m) − Φ(m/n)) / (m·ln n),    φ(0)·(1 − 1/n) / ln n at m = 0.
//
// A message read under it keeps its peak and rules nothing out: what lies far from the peak costs a few nats, so strong
// evidence at the recipient outweighs a message it contradicts, and weak evidence does not.
struct Premise {
    std::vector<double> step;    // the chance of a displacement of m grid steps to one side; at 0, of none
    std::vector<double> beyond;  // the chance of more than m steps to one side

    explicit Premise(int K) : step(K, 0.0), beyond(K, 0.0) {
        if (K > 0) step[0] = 1.0;
        if (K < 3) return;  // one step is the grid's whole span: no scale to spread over
        const double n = K - 1.0, apart = 1.0 - rigel::PREMISE_HOLDS, by = apart / std::log(n);
        const auto normal_cdf = [](double x) { return 0.5 * std::erfc(-x * std::sqrt(0.5)); };
        const double same = by * (1.0 - 1.0 / n) / std::sqrt(2.0 * std::acos(-1.0));
        beyond[0] = 0.5 * (apart - same);
        for (int m = 1; m < K; ++m) {
            step[m] = by * (normal_cdf(m) - normal_cdf(m / n)) / m;
            beyond[m] = std::max(beyond[m - 1] - step[m], 0.0);
        }
        step[0] = rigel::PREMISE_HOLDS + same;
    }

    // The sent row's probabilities under the law, max-normalised, into out. Beyond the grid the sent row keeps its end
    // values, as in `blur_row`. Each output adds the displacements in order, the lower side of each first, and several go
    // side by side. `padded` is scratch: the probabilities between zeros, which add nothing. `doubted` is how far the
    // premise is open to doubt at all: for the rest the row stands as sent.
    void read(const double* sent, std::vector<double>& padded, double* out, double doubted = 1.0) const {
        const int K = static_cast<int>(step.size());
        padded.assign(static_cast<size_t>(K) + 2 * SUMS, 0.0);
        double* p = padded.data() + SUMS;
        for (int j = 0; j < K; ++j) p[j] = std::exp(sent[j]);
        for (int j = 0; j < K; ++j) out[j] = step[0] * p[j] + p[0] * beyond[j] + p[K - 1] * beyond[K - 1 - j];
        for (int j = 0; j < K; j += SUMS) {
            Lanes sum[4] = {};
            std::memcpy(sum, out + j, sizeof(double) * std::min(SUMS, K - j));
            const int below = std::min(j + SUMS, K), above = K - j;  // the displacements each side holds
            for (int m = 1; m < std::max(below, above); ++m) {
                if (m < below) for (int q = 0; q < 4; ++q) sum[q] += step[m] * load(p + j - m + q * LANES);
                if (m < above) for (int q = 0; q < 4; ++q) sum[q] += step[m] * load(p + j + m + q * LANES);
            }
            std::memcpy(out + j, sum, sizeof(double) * std::min(SUMS, K - j));
        }
        if (doubted < 1.0)
            for (int j = 0; j < K; ++j) out[j] = doubted * out[j] + (1.0 - doubted) * p[j];
        for (int j = 0; j < K; ++j) out[j] = std::log(out[j]);
        norm_inplace(out, K);
    }
};

// One thread's room for the rows it makes on the grid `lam`, and what every row reads of the grid itself: the gDNA share
// at each node, its log and the log of the rest.
struct Scratch {
    std::vector<double> share, log_share, log_rest;
    std::vector<double> a, b, c, d, e, g, h, blur;
    std::vector<double> splice_vals;  // (n_nodes, K) interpolated log-values for per-cell log-sum-exp
    std::vector<double> extended_axis, extended_source, extended_blur;
    std::vector<double> level_count;  // a level row's expected count at each grid point
    Premise premise;
    Scratch(const double* lam, int K)
        : share(K), log_share(K), log_rest(K), a(K), b(K), c(K), d(K), e(K), g(K), h(K), level_count(K), premise(K) {
        for (int j = 0; j < K; ++j) {
            share[j] = sigmoid(lam[j]);
            log_share[j] = log_expit(lam[j]);
            log_rest[j] = log_expit(-lam[j]);
        }
    }
};

// transport_row: the row read through the inverse of `map` (the face map's image of each node) and blurred by both
// counts' log variance.
inline void transport_row(const double* row, const double* lam, int K, const double* map, double n_u,
                          double n_s, Scratch& S, double* out) {
    norm_copy(row, K, S.a.data());
    interp(lam, K, map, lam, K, lam[0], lam[K - 1], S.b.data());  // lam_u_of_x
    interp(S.b.data(), K, lam, S.a.data(), K, S.a[0], S.a[K - 1], S.c.data());
    blur_row(S.c.data(), K, lam, trigamma(n_u + 0.5) + trigamma(n_s + 0.5), out, S.blur);
}

// The reverse face uses the same component opportunities and central RNA rate as the forward map.
// Each receiving cell marginalises over the quadrature nodes in log space independently so deep tails
// are never erased by a linear probability floor.
inline void splice_out_row(const double* row_e, const double* lam, int K, double n_u, double n_s,
                           double a_g_b, double a_g_e, double a_r_b, double a_r_e, double splice_rate,
                           const double* nodes, int n_nodes, Scratch& S,
                           double* out) {
    if (K <= 0) return;
    const double m = vmax(row_e, K);
    if (std::isnan(m)) {
        std::fill(out, out + K, m);
        return;
    }
    if (!(n_u > 0.0 && a_g_b > 0.0 && a_g_e > 0.0 && a_r_b > 0.0 && a_r_e > 0.0) || n_nodes <= 0 || is_flat(row_e, K) ||
        !std::isfinite(m)) {
        std::fill(out, out + K, 0.0);
        return;
    }
    for (int j = 0; j < K; ++j) S.a[j] = row_e[j] - m;
    const double sd = std::sqrt(trigamma(n_s + 0.5) + trigamma(n_u + 0.5));
    // The forward face map read in reverse, with each component's own opportunity and the route-summed
    // certified rate; only that rate varies across the marginal nodes.
    double* g_log = S.g.data();
    double* r_unspl = S.h.data();
    for (int j = 0; j < K; ++j) {
        g_log[j] = std::log(std::max(n_u * S.share[j] / a_g_b * a_g_e, LOG_FLOOR));
        r_unspl[j] = n_u * (1.0 - S.share[j]) / a_r_b;
    }
    const size_t total = static_cast<size_t>(n_nodes) * static_cast<size_t>(K);
    if (S.splice_vals.size() < total) S.splice_vals.resize(total);
    std::fill_n(S.d.data(), K, rigel::NEG_INF);
    for (int t = 0; t < n_nodes; ++t) {
        const double s = splice_rate * std::exp(nodes[t] * sd);
        for (int j = 0; j < K; ++j) S.b[j] = g_log[j] - std::log(std::max((r_unspl[j] + s) * a_r_e, LOG_FLOOR));
        double* row_t = S.splice_vals.data() + static_cast<size_t>(t) * K;
        interp(S.b.data(), K, lam, S.a.data(), K, S.a[0], S.a[K - 1], row_t);
        for (int j = 0; j < K; ++j) {
            if (std::isnan(row_t[j]) || std::isnan(S.d[j])) {
                S.d[j] = std::numeric_limits<double>::quiet_NaN();
            } else if (row_t[j] > S.d[j]) {
                S.d[j] = row_t[j];
            }
        }
    }
    std::fill_n(out, K, 0.0);
    for (int t = 0; t < n_nodes; ++t) {
        const double* row_t = S.splice_vals.data() + static_cast<size_t>(t) * K;
        for (int j = 0; j < K; ++j) {
            const double dj = S.d[j];
            if (std::isfinite(dj)) out[j] += row_t[j] == dj ? 1.0 : std::exp(row_t[j] - dj);
        }
    }
    const double log_n = std::log(static_cast<double>(n_nodes));
    for (int j = 0; j < K; ++j) {
        const double dj = S.d[j];
        if (std::isnan(dj)) out[j] = dj;
        else if (std::isfinite(dj)) out[j] = dj + std::log(out[j]) - log_n;
        else out[j] = rigel::NEG_INF;
    }
    norm_inplace(out, K);
    if (!std::isnan(vmax(out, K)) && is_flat(out, K)) std::fill(out, out + K, 0.0);
}

// ---- the builders' rows: the maps and levels a node's own numbers make -----------------------------

// Poisson log likelihood relative to its mode, at log(expected / observed).
inline double poisson_log_relative(double n, double t) {
    if (std::fabs(t) < 0.125) return -n * log1p_remainder(std::expm1(t));
    if (t <= 32.0) return n * (t - std::expm1(t));
    if (std::isinf(t)) return rigel::NEG_INF;
    // exp(t) alone can overflow even when n*exp(t) is representable.
    const double log_loss = std::log(n) + t + std::log1p(-(1.0 + t) * std::exp(-t));
    return -std::exp(log_loss);
}

// poisson_level(u, n, a, rho_ref): a structurally pure gDNA count as a level profile.
// Evaluates log_c = log(rho_ref) + log(a) + u[j] so overflowing expected counts map cleanly to -inf rather than NaN,
// while propagating NaN and negative counts.
inline void poisson_level(const double* u, int K, double n, double a, double rho_ref, double* out) {
    if (K <= 0) return;
    if (std::isnan(n) || std::isnan(a) || std::isnan(rho_ref) || n < 0.0) {
        std::fill(out, out + K, std::numeric_limits<double>::quiet_NaN());
        return;
    }
    if (!(rho_ref > 0.0) || !(a > 0.0)) {
        std::fill(out, out + K, 0.0);
        return;
    }
    const double log_scale = std::log(rho_ref) + std::log(a), log_n = std::log(n);
    for (int j = 0; j < K; ++j) {
        if (std::isnan(u[j])) {
            out[j] = u[j];
            continue;
        }
        const double log_c = log_scale + u[j];
        out[j] = n == 0.0 ? -std::exp(log_c) : poisson_log_relative(n, log_c - log_n);
    }
    norm_inplace(out, K);
}

// the Poisson tail every level's own total adds above itself: n log(c/n) - (c - n) where c >= n.
// Handles zero counts and overflowing expected counts without NaN, while propagating NaN and negative counts.
inline double total_tail(double c, double n) {
    if (std::isnan(c) || std::isnan(n) || n < 0.0) return std::numeric_limits<double>::quiet_NaN();
    if (c < n) return 0.0;
    if (std::isinf(c)) return rigel::NEG_INF;
    if (n == 0.0) return -c;
    return -count_deviance(n, c - n, [&] { return std::log(c) - std::log(n); });
}

// level_of_profile(row, lam, u, n, a, rho_ref, rna): a composition profile read as a level — the gDNA level, or with
// `rna` a single-strand profile's RNA level, whose share of the total is the complement of gDNA's.
inline void level_of_profile(const double* row, const double* lam, const double* u, int K, double n, double a,
                             double rho_ref, bool rna, Scratch& S, double* out) {
    norm_copy(row, K, S.a.data());
    const bool pos_scale = rho_ref > 0.0 && a > 0.0;
    const double log_scale = pos_scale ? std::log(rho_ref) + std::log(a) : rigel::NEG_INF;
    double held = -1.0;  // the fraction last logged: at either edge every node holds the same
    for (int j = 0; j < K; ++j) {
        const double c = pos_scale ? std::exp(log_scale + u[j]) : 0.0;
        S.level_count[j] = c;
        const double ratio = n > 0.0 ? c / n : (c > 0.0 ? std::numeric_limits<double>::infinity() : 0.0);
        const double f = std::clamp(ratio, FRACTION_EDGE, 1.0 - FRACTION_EDGE);
        S.b[j] = f == held ? S.b[j - 1] : (rna ? std::log((1.0 - f) / f) : std::log(f / (1.0 - f)));
        held = f;
    }
    interp(S.b.data(), K, lam, S.a.data(), K, S.a[0], S.a[K - 1], out);
    for (int j = 0; j < K; ++j) out[j] += total_tail(S.level_count[j], n);
    norm_inplace(out, K);
}

// row_of_level(profile, u, n, a, rho_ref, rna): a held level read as this node's composition row through its own
// total, a pure coordinate change — u(lam) = log(sigma(lam) n / (a rho_ref)) for gDNA's, and with `rna` a single-strand
// node's RNA level at u_s(lam) = log((1 − sigma(lam)) n / (a_r rho_ref)), where a lower-only level (non-decreasing in
// u) is non-increasing in lam: "at least this much RNA" is "at most this much gDNA".
inline void row_of_level(const double* p, const double* u, int K, double n, double a, double rho_ref, bool rna,
                         Scratch& S, double* out) {
    const double shift = std::log(n) - std::log(a) - std::log(rho_ref);
    const std::vector<double>& log_part = rna ? S.log_rest : S.log_share;
    for (int j = 0; j < K; ++j) S.a[j] = log_part[j] + shift;
    interp(S.a.data(), K, u, p, K, p[0], p[K - 1], out);
    norm_inplace(out, K);
}

// Integrate a smooth, peak-scaled part of a flux convolution. Endpoint
// samples also resolve a likelihood concentrated at either edge of the panel.
template <class F>
double flux_integral(const F& f, double a, double b, double fa, double fm, double fb, double whole, double tol,
                     int depth) {
    const double m = a + 0.5 * (b - a);
    const double fl = f(a + 0.5 * (m - a)), fr = f(m + 0.5 * (b - m));
    const double left = (m - a) * (fa + 4.0 * fl + fm) / 6.0;
    const double right = (b - m) * (fm + 4.0 * fr + fb) / 6.0;
    const double err = left + right - whole;
    if (depth == 0 || std::fabs(err) <= 15.0 * tol || m == a || m == b) return left + right + err / 15.0;
    return flux_integral(f, a, m, fa, fl, fm, left, tol / 2, depth - 1) +
           flux_integral(f, m, b, fm, fr, fb, right, tol / 2, depth - 1);
}

// Sum the same Gaussian-weighted Poisson likelihood as the direct grid rule.
// A Gaussian cut at four standard deviations changes log mass by at most eight
// nats inside its footprint. Trim each monotone Poisson tail relative to the
// best *lattice* point, retaining its neighbouring grid points. Sum short
// sides directly. On well-sampled sides, Euler–Maclaurin converts the discrete
// sum to a smooth integral with the endpoint and first derivative corrections.
inline double broad_flux_at(double center, double count, double step, double sigma) {
    const double raw_half = std::ceil(BLUR_HALF_WIDTH_SD * sigma / step);
    const double extent = std::isfinite(raw_half) ? raw_half * step : BLUR_HALF_WIDTH_SD * sigma;
    const double left = center - extent, right = center + extent;
    const double mode = std::clamp(0.0, left, right);
    auto source = [count](double x) { return poisson_log_relative(count, x); };
    double anchor = std::clamp(mode + std::remainder(center - mode, step), left, right);
    const double adjacent = std::clamp(anchor + (anchor > mode ? -step : step), left, right);
    if (source(adjacent) > source(anchor)) anchor = adjacent;
    const double peak = source(anchor);
    if (!std::isfinite(peak)) return rigel::NEG_INF;
    const auto weight = [&](double x) {
        const double z = (x - center) / sigma;
        return std::exp((source(x) - peak) - 0.5 * z * z);
    };
    const auto derivative = [&](double x) {
        const double w = weight(x);
        return w == 0.0 ? 0.0 : w * (-count * std::expm1(x) - ((x - center) / sigma) / sigma);
    };
    auto end_of_tail = [&](double edge, double sign) {
        if (source(edge) >= peak - 60.0) return edge;
        double near = mode, far = mode;
        double distance = std::max(step, std::min(1.0, 1.0 / std::sqrt(count)));
        do {
            near = far;
            far = distance >= std::fabs(edge - mode) ? edge : mode + sign * distance;
            distance *= 2.0;
        } while (far != edge && source(far) > peak - 60.0);
        for (int i = 0; i < 48; ++i) {
            const double mid = near + 0.5 * (far - near);
            if (source(mid) > peak - 60.0)
                near = mid;
            else
                far = mid;
        }
        double x = far + std::remainder(anchor - far, step);
        if (sign * (x - far) < 0.0) x += sign * step;
        return std::clamp(x, left, right);
    };
    auto sum_side = [&](double a, double b) {
        if (!(b > a)) return 0.0;
        const double bins = (b - a) / step;
        const double fa = weight(a), fb = weight(b);
        if (bins <= 256.0) {
            const int n = static_cast<int>(std::round(bins));
            double sum = 0.5 * (fa + fb);
            for (int t = 1; t < n; ++t) sum += weight(a + t * step);
            return step * sum;
        }
        const double m = a + 0.5 * (b - a), fm = weight(m);
        const double whole = (b - a) * (fa + 4.0 * fm + fb) / 6.0;
        const double integral = flux_integral(weight, a, b, fa, fm, fb, whole, 1e-12 * (b - a), 23);
        return integral + step * (step * (derivative(b) - derivative(a))) / 12.0;
    };
    const double a = std::min(anchor, end_of_tail(left, -1.0));
    const double b = std::max(anchor, end_of_tail(right, 1.0));
    const double sum = sum_side(a, anchor) + sum_side(anchor, b) + 0.5 * step * (weight(a) + weight(b));
    return peak + std::log(sum);
}

// flux_level(u, count, rate, rho_ref, v): the certified flux as a lower-sided RNA level; false = no claim.
inline bool flux_level(const double* u, int K, double count, double rate, double rho_ref, double v, Scratch& S,
                       double* out) {
    if (!(count > 0.0 && rate > 0.0)) return false;
    if (K <= 0) return true;
    if (v > 0.0 && K > 1) {
        const double step = u[1] - u[0];
        if (!(step > 0.0) || !std::isfinite(step)) {
            poisson_level(u, K, count, count / rate, rho_ref, S.a.data());
            lower_side(S.a.data(), K, out);
            return true;
        }
        const int half = blur_radius(v, step);
        if (!std::isfinite(v)) {
            std::fill(out, out + K, 0.0);
            return true;
        }
        // The padded direct convolution also evaluates all padding outputs.
        // Beyond a modest footprint, compute only the K requested cells.
        if (half > 256) {
            if (!(rho_ref > 0.0)) {
                std::fill(out, out + K, 0.0);
                return true;
            }
            const double u_hat = std::log(rate) - std::log(rho_ref);
            for (int j = 0; j < K; ++j) S.b[j] = broad_flux_at(u[j] - u_hat, count, step, std::sqrt(v));
            lower_side(S.b.data(), K, out);
            return true;
        }
        // Evaluate the known likelihood across the Gaussian footprint instead
        // of repeating its endpoint values outside the retained table.
        const unsigned M = static_cast<unsigned>(K) + 2u * static_cast<unsigned>(half);
        if (M < static_cast<unsigned>(K) || M > static_cast<unsigned>(std::numeric_limits<int>::max()))
            throw std::length_error("flux level grid is too large");
        S.extended_axis.resize(M);
        S.extended_source.resize(M);
        S.extended_blur.resize(M);
        for (int j = 0; j < static_cast<int>(M); ++j) S.extended_axis[j] = u[0] + (j - half) * step;
        poisson_level(S.extended_axis.data(), static_cast<int>(M), count, count / rate, rho_ref,
                      S.extended_source.data());
        blur_row_at_step(S.extended_source.data(), static_cast<int>(M), step, v, S.extended_blur.data(), S.blur, half);
        std::copy(S.extended_blur.begin() + half, S.extended_blur.begin() + half + K, S.b.begin());
        lower_side(S.b.data(), K, out);
    } else {
        poisson_level(u, K, count, count / rate, rho_ref, S.a.data());
        lower_side(S.a.data(), K, out);
    }
    return true;
}

}  // namespace transfer_rows
