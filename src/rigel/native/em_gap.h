// em_gap.h — upper bounds on the maximum Poisson log posterior.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace rigel::map_fit {

inline constexpr double MAX_GAP = 1e-4;  // nats over the entire locus
// Solve to a tighter bound before resolving interchangeable labels.
inline constexpr double FIT_GAP = MAX_GAP * 0.1;
inline constexpr double INF = std::numeric_limits<double>::infinity();

// Allow for rounding in the score, mass and one-dimensional bound.
// At very large counts a double can no longer resolve the requested
// tolerance. Report that limitation instead of a zero gap.
inline double roundoff(double total) {
    return 64 * std::numeric_limits<double>::epsilon() * total;
}

// Let T=N+P, L=sum of the positive log terms and x the proposed rates,
// M=sum(x). Its full objective is L(x)-M-P log M. All competing optima
// have mass m between the number of observations with no background
// option and N. Jensen's inequality bounds L(y)-L(x) by
// T log[(c+B m)/T], where c=T-x.grad(L), B=max_i grad(L)_i.
// The remaining one-dimensional function has at most one interior
// maximum, at the larger root of m²-(N-c/B)m+Pc/B=0. Without background
// M=N and the ordinary simplex tangent bound suffices. No joint
// concavity in rates and mixing proportions is assumed.
inline double gap_bound(double n, double prior, double anchored, double mass, double c, double b) {
    if (!(mass > 0.0) || !(b > 0.0) || !std::isfinite(b) || !std::isfinite(c)) return INF;
    const double total = n + prior;
    if (!std::isfinite(total) || !std::isfinite(mass)) return INF;
    const auto bound = [&](double m) {
        if (m == 0.0 && prior > 0.0) return INF;
        const double delta = std::fma(b, m, c - total);
        const double ratio = delta > -0.5 * total ? std::log1p(delta / total)
                                                 : std::log(std::fma(b, m, c)) - std::log(total);
        double upper = total * ratio + (mass - m);
        if (prior > 0) upper -= prior * (m > mass * 0.5 ? std::log1p((m - mass) / mass)
                                                           : std::log(m) - std::log(mass));
        return std::isfinite(upper) ? upper : INF;
    };
    double best = std::max(0.0, bound(n));
    if (anchored < n) {
        best = std::max(best, bound(anchored));
        const double offset = c / b;
        const double center = 0.5 * (n - offset);
        const double disc = center * center - prior * offset;
        if (center > 0.0 && disc >= 0.0) {
            const double root = center + std::sqrt(disc);
            if (root > anchored && root < n) best = std::max(best, bound(root));
        }
    }
    return best;
}

// When most rows allow intergenic background, the preceding bound
// may be loose or even infinite near m=0. Apply Jensen to the data
// alone. At a fixed gDNA share t, its linear numerator uses at most
// v=(1-t)*max_RNA(gradient) + t*gradient_DNA per unit mass. Maximize
// over m analytically. The remaining one-dimensional bound retains
// the grouped prior exactly, including at the zero-mass limit.
struct PoolBound {
    double n, anchored, mass, background;
    double slope_rna, slope_dna;
    double prior_rna, prior_dna;

    double data(double share) const {
        const double v = slope_rna * (1.0 - share) + slope_dna * share;
        const double m = v > 0.0 ? std::max(anchored, n - background / v) : anchored;
        const double change = std::fma(m, v, background - n) / n;
        const double ratio = change > -0.5 ? std::log1p(change) : std::log(std::fma(m, v, background)) - std::log(n);
        return n * ratio + (mass - m);
    }

    double prior(double share) const {
        double value = 0;
        if (prior_dna > 0) value += prior_dna * std::log(share);
        if (prior_rna > 0) value += prior_rna * std::log1p(-share);
        return value;
    }

    double peak() const {
        const double p = prior_dna + prior_rna;
        return p > 0 ? prior_dna / p : 0.0;
    }

    // On each interval the data bound is monotone, and the prior
    // attains its maximum at the projected prior share. Subdivide
    // only where their sum cannot yet certify the requested accuracy.
    double verify(double current_prior) const {
        if (!std::isfinite(slope_rna) || !std::isfinite(slope_dna) ||
            !std::isfinite(background) || !std::isfinite(current_prior)) return INF;
        double gap = 0;
        std::vector<std::pair<double, double>> stack{{0, 1}};
        for (int evaluations = 0; !stack.empty(); ++evaluations) {
            if (evaluations >= 32768) return INF;
            const auto [lo, hi] = stack.back();
            stack.pop_back();
            const double t = std::clamp(peak(), lo, hi);
            const double best_data = data(slope_dna > slope_rna ? hi : lo);
            const double upper = best_data + (prior(t) - current_prior);
            if (!std::isfinite(upper)) return INF;
            if (upper <= FIT_GAP) {
                gap = std::max(gap, upper);
                continue;
            }
            const double mid = (lo + hi) * 0.5;
            const double lower = data(mid) + (prior(mid) - current_prior);
            if (mid == lo || mid == hi || !(lower <= FIT_GAP)) return INF;
            stack.emplace_back(lo, mid);
            stack.emplace_back(mid, hi);
        }
        return gap;
    }
};

// Maximise the tangent of the data terms plus the exact grouped prior.
// At mass m the better pool has slope advantage a >= 0. If u is the
// fraction in the other pool, the stationary condition is
//   a m u² - (a m + P)u + p_other = 0.
// The smaller root also covers the one-sided optima for zero weights.
// Evaluate it in rationalised form to avoid cancellation.
struct Tangent {
    double slope_rna, slope_dna;
    double prior_rna, prior_dna;

    double maximum(double m) const {
        const bool dna = slope_dna > slope_rna;
        const double high = dna ? slope_dna : slope_rna;
        const double low = dna ? slope_rna : slope_dna;
        const double p = dna ? prior_dna : prior_rna;
        const double q = dna ? prior_rna : prior_dna;
        const double advantage = m * (high - low);
        const double disc = std::hypot(advantage - q + p, 2 * std::sqrt(p) * std::sqrt(q));
        // With no log penalty in the better pool the solution can
        // be exactly one. Handle it directly rather than forming a
        // ratio of two independently rounded copies of 2q.
        double u = 0;
        if (q > 0) {
            u = p > 0 ? 2 * q / (advantage + p + q + disc)
                      : (advantage > q ? q / advantage : 1);
        }
        if (!(u >= 0 && u <= 1) || !std::isfinite(advantage)) return INF;
        double upper = m * ((high - 1) * (1 - u) + (low - 1) * u);
        if (q > 0) upper += q * std::log(u);
        if (p > 0) upper += p * std::log1p(-u);
        return std::isfinite(upper) ? upper : INF;
    }
};

inline constexpr int DUAL_STEPS = 52;

// For fixed priors p_i, maximize m sum (s_i - 1)t_i + sum p_i log t_i
// over shares t on the simplex. Write h = max s_i and d_i = m (h - s_i).
// For every positive multiplier u the simplex constraint gives the upper
// bound m (h - 1) + u + sum p_i (log(p_i / (u + d_i)) - 1).
// Its derivative is 1 - sum p_i/(u + d_i). The minimizer can be zero
// if a best component has no penalty. Even an inexact u gives a bound.
template<class Slope>
double component_maximum(double mass, double high, double total,
                         const std::vector<double>& weights, Slope slope) {
    if (!std::isfinite(high) || !(total > 0)) return INF;
    const auto price = [&](std::size_t i, double u) { return u + mass * (high - slope(i)); };
    double lo = 0, hi = total;
    for (int step = 0; step < DUAL_STEPS; ++step) {
        const double mid = (lo + hi) * 0.5;
        double sum = 0;
        for (std::size_t i = 0; i < weights.size(); ++i)
            if (weights[i] > 0) sum += weights[i] / price(i, mid);
        if (sum > 1.0) lo = mid;
        else hi = mid;
    }
    double upper = mass * (high - 1) + hi;
    for (std::size_t i = 0; i < weights.size(); ++i) {
        const double p = weights[i];
        if (p > 0) upper += p * (std::log(p / price(i, hi)) - 1);
    }
    return std::isfinite(upper) ? upper : INF;
}

}  // namespace rigel::map_fit
