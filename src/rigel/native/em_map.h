// em_map.h — Poisson MAP on the likelihood rows shared with the EM.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

#include "em_gap.h"
#include "em_newton.h"
#include "em_squarem.h"

namespace rigel::map_fit {

enum class Stop : uint8_t { certified, iteration_limit, stationary, stalled, log_space_fallback };

inline const char* name(Stop reason) {
    switch (reason) {
        case Stop::certified: return "certified";
        case Stop::iteration_limit: return "iteration_limit";
        case Stop::stationary: return "stationary";
        case Stop::stalled: return "stalled";
        case Stop::log_space_fallback: return "log_space_fallback";
    }
    throw std::logic_error("invalid MAP stop reason");
}

struct Stats {
    int iterations = 0, backtracks = 0;
    double gap = INF;
    double objective = -INF;
    double tie_loss = 0;
    int tied = 0;
    Stop stop = Stop::iteration_limit;
};

struct Fit {
    Vector rate;
    Stats stats;
    std::vector<std::pair<int, int>> aliases;  // global transcript and representative
    bool valid = false;
    bool infeasible = false;

    static Fit impossible() {
        Fit fit;
        fit.infeasible = true;
        return fit;
    }
};

class Problem {
    friend class LocalPrices;
    // Initial updates for wide systems. Revisit weak rates once more
    // when the search starts regrouping the most mobile coordinates.
    static constexpr int WARM_STEPS = 9;
    static constexpr int REGROUP_AT = 16;
    ThreadPool* const pool_;
    const int n_;       // RNA components followed by gDNA
    const int dna_;
    const LocusSubProblem& sub_;
    std::vector<Matrix> matrices_;
    Vector direct_;     // deterministic counts plus any component-specific priors
    std::vector<bool> live_;
    double observations_ = 0, anchored_ = 0, prior_ = 0, rna_ = 0;
    double constant_ = 0, gdna_ = 0;
    Vector component_prior_;  // empty for a grouped RNA prior
    bool valid_ = true;
    Curvature curvature_;
    Vector caps_;

    // Scale each row once so every positive coefficient is at most one.
    // The background is a fixed rate, represented by one extra x entry
    // equal to one. It never receives a prior or a Newton update.
    void prepare(const std::vector<EmEquivClass>& rows, const double* log_length, const IntergenicTerm& ig) {
        Sum offset;
        matrices_.reserve(rows.size());
        for (const auto& ec : rows) {
            const int k = ec.k;
            matrices_.emplace_back(ec, ig.idx);
            const int width = matrices_.back().width;
            double* row = matrices_.back().q.data();
            const float* ll = ec.ll_flat.data();
            for (double count : ec.row_units) {
                double top = -INF;
                for (int j = 0; j < k; ++j) {
                    const int c = ec.comp_idx[j];
                    row[j] = ll[j] + (c == ig.idx ? ig.log_rate : -log_length[c]);
                    top = std::max(top, row[j]);
                }
                if (!std::isfinite(top)) {
                    valid_ = false;
                    return;
                }
                if (width == k || row[width] == -INF) anchored_ += count;
                for (int j = 0; j < k; ++j) {
                    const double log_q = row[j] - top;
                    if (std::isnan(log_q)) {
                        valid_ = false;
                        return;
                    }
                    if (j < width && log_q != -INF) live_[ec.comp_idx[j]] = true;
                    // Match the E-step exponential's underflow threshold.
                    // Both the support and the bound retain these terms.
                    if (log_q < detail::EXP_CUTOFF) {
                        matrices_.back().truncated |= log_q != -INF;
                        row[j] = 0;
                    } else {
                        row[j] = std::exp(log_q);
                    }
                }
                offset.add(count * top);
                observations_ += count;
                row += k;
                ll += k;
            }
        }
        constant_ = offset.value;
    }

    void add_prior(const AggregatePrior& prior) {
        const bool has_rna = std::any_of(live_.begin(), live_.begin() + dna_, [](bool v) { return v; });
        if (!has_rna) return;  // a gDNA share of one has log prior zero
        if (live_[dna_] && prior.has_gdna_candidate) {
            prior_ = nonnegative_finite(prior.gdna_prior_fragments);
            gdna_ = prior_;
            direct_[dna_] += gdna_;
        }
        const double rna = nonnegative_finite(prior.rna_prior_fragments);
        const double* weights = prior.component_rna_prior_weight;
        const double sum = weights ? rna_sum(weights, dna_, n_) : 0.0;
        if (!live_[dna_] && !(sum > EM_LOG_EPSILON)) return;
        prior_ += rna;
        if (sum > EM_LOG_EPSILON) {
            if (!(rna > 0)) return;
            component_prior_.resize(n_);
            component_prior_[dna_] = gdna_;
            for (int i = 0; i < dna_; ++i) {
                const double share = rna * (nonnegative_finite(weights[i]) / sum);
                if (share > 0 && !live_[i]) valid_ = false;
                direct_[i] += share;
                component_prior_[i] = share;
            }
        } else {
            rna_ = rna;
        }
    }

    bool has_component_prior() const { return !component_prior_.empty(); }

    // The gradient of the positive log terms at any optimum, times
    // the component rate, equals its assigned count plus its share of
    // the prior. The common price 1 + P/M is at least 1 + P/N.
    //
    // Each assigned count is bounded by the component's incident count.
    // A pooled RNA prior is split in proportion to assigned RNA, whose
    // total is at least the count of rows with no non-RNA option. With
    // no such rows a single transcript may take the entire RNA prior.
    // Restrictions can only remove explainers, so these bounds continue
    // to apply to every feasible refit on the same rows and priors.
    const Vector& rate_caps() {
        if (!caps_.empty()) return caps_;
        caps_ = direct_;  // includes any fixed component-specific priors
        double forced = rate_sum(direct_, dna_);
        for (const auto& m : matrices_) {
            const auto& ec = m.ec;
            const double count = std::accumulate(ec.row_units.begin(), ec.row_units.end(), 0.0);
            if (ec.comp_idx.back() < dna_) forced += count;
            for (int j = 0; j < m.width; ++j) caps_[ec.comp_idx[j]] += count;
        }
        const double price = 1 + prior_ / observations_;
        for (int i = 0; i < n_; ++i) {
            if (i < dna_ && rna_ > 0) {
                const double share = forced > caps_[i] ? caps_[i] / forced : 1.0;
                caps_[i] += rna_ * share;
            }
            caps_[i] = std::min(observations_, caps_[i] / price);
        }
        return caps_;
    }

    // All workers return per-class sums. The serial reduction is over
    // classes in canonical order, including when the thread count is one.
    bool data_terms(const Vector& x, std::vector<Sum>& sums, Sum& value, double& c, bool remember) {
        Sum background, tail;
        std::fill(sums.begin(), sums.end(), Sum{});
        for_matrices(matrices_, pool_, [&](Matrix& m) { m.evaluate(x, remember); });
        for (const auto& m : matrices_) {
            if (!std::isfinite(m.value.value)) return false;
            value.add(m.value.value);
            background.add(m.background.value);
            tail.add(m.tail.value);
            for (int j = 0; j < m.width; ++j) sums[m.ec.comp_idx[j]].add(m.slope[j].value);
        }

        // Row scaling and the exponential cutoff omit at most (N+1)
        // exp(-708) < (N+1) 1e-300 per row at any competing optimum.
        // Include this much divided by the retained row likelihood in
        // the upper bound. The retained objective is a lower bound.
        c = background.value + (observations_ + 1.0) * tail.value;
        return std::isfinite(value.value);
    }

    // Deterministic observations contribute log rates even when the
    // sparse row matrix contains only background-eligible fragments.
    bool add_counts(const Vector& x, const Vector& counts, std::vector<Sum>& slopes, Sum& value) const {
        for (int i = 0; i < n_; ++i) {
            if (!(counts[i] > 0)) continue;
            if (!(x[i] > 0)) return false;
            value.add(counts[i] * std::log(x[i]));
            slopes[i].add(counts[i] / x[i]);
        }
        return true;
    }

    double log_share_prior(const Vector& x, double mass) const {
        if (!has_component_prior()) {
            const double share = x[dna_] / mass;
            return (gdna_ > 0 ? gdna_ * std::log(share) : 0) +
                   (rna_ > 0 ? rna_ * std::log1p(-share) : 0);
        }
        Sum prior;
        for (int i = 0; i < n_; ++i) {
            const double p = component_prior_[i];
            if (p > 0) prior.add(p * std::log(x[i] / mass));
        }
        return prior.value;
    }

    // Tighten a supporting plane on a fixed-mass simplex. Exchange
    // mass between the largest and smallest feasible slopes, taking a
    // scalar Newton step in this direction. This can add or remove an
    // RNA component in one step. It is only a choice of the next probe,
    // so its objective need not improve for the certificate to hold.
    bool exchange(Vector& y, const std::vector<Sum>& slopes, const std::vector<bool>& allowed) const {
        const double rna = rate_sum(y, dna_);
        const double dna = y[dna_];
        if ((rna_ > 0 && !(rna > 0)) || (gdna_ > 0 && !(dna > 0))) return false;
        double high = -INF, low = INF;
        int to = -1, from = -1;
        for (int i = 0; i < n_; ++i) {
            if (!allowed[i]) continue;
            const double p = has_component_prior() ? component_prior_[i] : (i == dna_ ? gdna_ : 0);
            if (p > 0 && !(y[i] > 0)) return false;
            const double prior = p > 0 ? p / y[i] : 0;
            const double g = slopes[i].value + prior + (i < dna_ && rna_ > 0 ? rna_ / rna : 0);
            if (g > high) {
                to = i;
                high = g;
            }
            if (y[i] > 0 && g < low) {
                from = i;
                low = g;
            }
        }
        if (!(high > low) || from < 0 || to < 0) return false;
        double limit = y[from], curvature = 0;
        for (int i : {from, to}) {
            const double count = direct_[i];
            if (count > 0) curvature += (count / y[i]) / y[i];
        }
        if (direct_[from] > 0) limit *= 0.95;
        if (rna_ > 0 && (from == dna_ || to == dna_)) {
            curvature += (rna_ / rna) / rna;
            if (to == dna_) limit = std::min(limit, 0.95 * rna);
        }
        // Preserve the incumbent's cached inverse likelihoods. We
        // only need the rows containing either component.
        for (const auto& m : matrices_) {
            const auto& ids = m.ec.comp_idx;
            const int k = m.ec.k;
            const int a = static_cast<int>(std::find(ids.begin(), ids.end(), to) - ids.begin());
            const int b = static_cast<int>(std::find(ids.begin(), ids.end(), from) - ids.begin());
            if (a == k && b == k) continue;
            const double* row = m.q.data();
            for (double w : m.ec.row_units) {
                double z = 0;
                for (int j = 0; j < k; ++j) z += row[j] * y[ids[j]];
                const double delta = ((a == k ? 0 : row[a]) - (b == k ? 0 : row[b])) / z;
                curvature += w * delta * delta;
                if (delta < 0) limit = std::min(limit, -0.8 / delta);
                row += k;
            }
        }
        const double move = curvature > 0 ? std::min(limit, (high - low) / curvature) : limit;
        if (!(move > 0)) return false;
        y[from] -= move;
        y[to] += move;
        return true;
    }

    // With intergenic competition, even a stationary solution can
    // have a loose Jensen bound. The tangent of the data log terms is
    // an upper bound at every competing x. After maximising over shares
    // it is convex in mass (a supremum of affine functions), so only
    // the endpoints of an interval need to be checked. A probe that
    // beats the incumbent can also seed another Newton solve. Failure
    // to cover every interval gives no certificate. The incumbent
    // omits the same row constants as y.
    double mass_gap(const Vector& x, double incumbent, const std::vector<bool>& allowed,
                    Vector& restart) {
        if (anchored_ >= observations_ || !std::isfinite(incumbent)) return INF;
        const double mass = rate_sum(x, n_);
        const int k = static_cast<int>(std::count(allowed.begin(), allowed.end(), true));
        if (!k) return INF;
        Vector y(n_ + 1, 1.0);
        std::vector<Sum> slopes(n_);
        std::vector<std::pair<double, double>> stack{{anchored_, observations_}};
        double gap = 0;
        // Bound both subdivisions and total work. A steep one-sided
        // share prior can require thousands of cheap probes on a tiny
        // matrix. The same number of passes on a fused locus is excessive.
        // An explicit prior can require dual solves at both endpoints
        // and the midpoint, each scanning the prior once per step.
        size_t coefficients = n_ + 3 * DUAL_STEPS * component_prior_.size();
        for (const auto& m : matrices_) coefficients += m.q.size();
        const double peak = has_component_prior() ? log_share_prior(component_prior_, prior_) : 0;
        int remaining = static_cast<int>(std::min<size_t>(8192, (1U << 24) / coefficients));
        while (!stack.empty()) {
            const auto [lo, hi] = stack.back();
            stack.pop_back();
            const double mid = (lo + hi) * 0.5;
            if (mid == lo || mid == hi) return INF;
            // Permit new competitors at other masses, preserving the
            // current shares at the incumbent mass.
            const double mix = mass > 0 ? std::abs(mid - mass) / (observations_ + mass) : 1;
            for (int i = 0; i < n_; ++i) {
                const double share = mass > 0 ? x[i] / mass : 0;
                y[i] = allowed[i] ? mid * ((1 - mix) * share + mix / k) : 0;
            }

            bool covered = false;
            for (int it = 0; it < 64; ++it) {
                if (--remaining < 0) return INF;
                Sum data;
                double c;
                if (!data_terms(y, slopes, data, c, false)) return INF;
                if (!add_counts(y, sub_.unambig_totals, slopes, data)) return INF;
                double best = 0;
                for (int i = 0; i < dna_; ++i)
                    if (allowed[i]) best = std::max(best, slopes[i].value);
                const double gain = (data.value - incumbent) - mid + log_share_prior(y, mid);
                // A feasible improvement larger than the verification
                // target can never be covered by subdivision. Reuse
                // that probe before refining the interval any further.
                if (gain > FIT_GAP) {
                    restart = std::move(y);
                    return INF;
                }
                const double dna = slopes[dna_].value;
                const double high = std::max(best, dna);
                if (has_component_prior()) {
                    // With little information about shares, bounding the
                    // data and prior separately can cover the entire domain.
                    const double extra = gap_bound(observations_, 0, anchored_, mid, c, high);
                    const double global = (data.value - incumbent) - mid + peak + extra;
                    if (std::isfinite(global) && global <= FIT_GAP) return std::max(0.0, global);
                }
                const auto maximum = [&](double m) {
                    if (!has_component_prior()) return Tangent{best, dna, rna_, gdna_}.maximum(m);
                    return component_maximum(m, high, prior_, component_prior_,
                                             [&](std::size_t i) { return slopes[i].value; });
                };
                const double upper = data.value - incumbent + (c - observations_) +
                                     std::max(maximum(lo), maximum(hi));
                if (!std::isfinite(upper)) return INF;
                if (upper <= FIT_GAP) {
                    gap = std::max(gap, upper);
                    covered = true;
                    break;
                }

                // If the feasible value at mid plus the difference
                // between the endpoint and midpoint bounds already
                // exceeds tolerance, try narrower intervals first.
                const double at_mid = data.value - incumbent + (c - observations_) + maximum(mid);
                if (upper - at_mid + gain > FIT_GAP || !exchange(y, slopes, allowed)) break;
            }
            if (!covered) {
                stack.emplace_back(lo, mid);
                stack.emplace_back(mid, hi);
            }
        }
        return gap;
    }

    // At zero mass every observation is intergenic. The optimal
    // shares in the limiting model maximize the prior independently.
    // Accept this boundary only with a bound over all positive masses.
    // Otherwise keep any strictly better probe as the initial iterate.
    bool try_boundary(Fit& fit, const std::vector<bool>& allowed) {
        if (anchored_ > 0) return false;
        std::vector<Sum> slopes(n_);
        Sum value, tail;
        for (const auto& m : matrices_) {
            const double* row = m.q.data();
            for (double w : m.ec.row_units) {
                const double b = row[m.width];
                if (!(b > 0)) return false;
                value.add(w * std::log(b));
                for (int j = 0; j < m.width; ++j)
                    slopes[m.ec.comp_idx[j]].add(w * (row[j] / b));
                if (m.truncated) tail.add(w * (1e-300 / b));
                row += m.ec.k;
            }
        }
        double best = 0;
        for (int i = 0; i < n_; ++i) {
            if (!std::isfinite(slopes[i].value)) return false;
            if (i < dna_ && allowed[i]) best = std::max(best, slopes[i].value);
        }
        const double c = observations_ + (observations_ + 1.0) * tail.value;
        double gap = INF, prior, slope;
        if (!has_component_prior()) {
            const PoolBound bound{observations_, 0, 0, c, best, slopes[dna_].value, rna_, gdna_};
            const double t = bound.peak();
            prior = bound.prior(t);
            slope = (1 - t) * best + t * slopes[dna_].value;
            gap = bound.verify(prior);
        } else {
            prior = log_share_prior(component_prior_, prior_);
            Sum mean;
            for (int i = 0; i < n_; ++i) mean.add((component_prior_[i] / prior_) * slopes[i].value);
            slope = mean.value;
            // If no component can improve the data at zero, maximizing
            // the share prior alone solves the entire problem.
            if (std::max(best, slopes[dna_].value) <= 1) gap = c - observations_;
        }
        if (!std::isfinite(gap) && slope <= 1)
            gap = mass_gap(Vector(n_, 0), value.value + prior, allowed, fit.rate);
        gap += roundoff(observations_ + prior_);
        const double objective = constant_ + value.value + prior;
        if (!(gap <= MAX_GAP) || !std::isfinite(objective)) return false;
        fit.rate.assign(n_, 0.0);
        fit.stats.gap = gap;
        fit.stats.objective = objective;
        fit.stats.stop = Stop::certified;
        fit.valid = true;
        return true;
    }

    // A strong share prior can slow the Newton step along the scale
    // direction even though its value is independent of the mass.
    // When it outweighs the anchors, profile mass at fixed shares.
    // An anchored observation contributes 1/m to the score. A row
    // with likelihood b + m t contributes 1/(b/t + m).
    void profile_mass(Vector& x) const {
        if (anchored_ == observations_ || (anchored_ > 0 && prior_ <= anchored_)) return;
        const double mass = rate_sum(x, n_);
        double forced = rate_sum(sub_.unambig_totals, n_);
        std::vector<std::pair<double, double>> terms;
        for (const auto& m : matrices_) {
            const double* row = m.q.data();
            for (double w : m.ec.row_units) {
                if (m.width == m.ec.k || row[m.width] == 0) {
                    forced += w;
                } else {
                    double z = 0;
                    for (int j = 0; j < m.width; ++j) z += row[j] * x[m.ec.comp_idx[j]];
                    if (z > 0) terms.emplace_back(w, mass * (row[m.width] / z));
                }
                row += m.ec.k;
            }
        }
        double lo = forced, hi = observations_;
        for (int pass = 0; pass < 52; ++pass) {
            const double mid = (lo + hi) * 0.5;
            double slope = forced / mid;
            for (auto [w, ratio] : terms) slope += w / (mid + ratio);
            if (slope > 1.0) lo = mid;
            else hi = mid;
        }
        if (lo > 0)
            for (int i = 0; i < n_; ++i) x[i] *= hi / mass;
    }

    // Evaluate the full log objective and its gradient at the current
    // rates, preserving the row likelihoods for subsequent proposals.
    bool evaluate(const Vector& x, const std::vector<bool>& allowed, Vector& gradient,
                  Stats& stats, Vector& restart) {
        const double rna = rate_sum(x, dna_);
        const double mass = rna + x[dna_];
        if (!(mass > 0) || (rna_ > 0 && !(rna > 0))) return false;
        std::vector<Sum> sums(n_);
        Sum value;
        value.add(-mass - prior_ * std::log(mass));
        double c;
        if (!data_terms(x, sums, value, c, true)) return false;

        // Keep the data slopes intact for PoolBound. Subtracting a
        // large prior slope after summation can erase a small data
        // slope when a pool is close to the boundary.
        double best_rna = 0;
        const double dna = sums[dna_].value;
        const double cost = 1.0 + prior_ / mass;
        const double pooled = rna_ > 0 ? rna_ / rna : 0;
        if (rna_ > 0) value.add(rna_ * std::log(rna));
        if (!add_counts(x, direct_, sums, value)) return false;
        double best = 0;
        for (int i = 0; i < n_; ++i) {
            if (i < dna_) {
                if (allowed[i]) best_rna = std::max(best_rna, sums[i].value);
                if (pooled > 0) sums[i].add(pooled);
            }
            if (!std::isfinite(sums[i].value)) return false;
            if (allowed[i]) best = std::max(best, sums[i].value);
            gradient[i] = sums[i].value - cost;
        }
        stats.objective = value.value + constant_;
        stats.gap = gap_bound(observations_, prior_, anchored_, mass, c, best);
        if (n_ > BLOCK_WIDTH && stats.gap > FIT_GAP) {
            // In a large locus one rare transcript can dominate the
            // maximum slope. For any competing optimum y of mass m,
            // s.y <= cost*m + sum_i cap_i * (s_i - cost)_+.
            // Apply the same global bound to this second affine majorant.
            const auto& cap = rate_caps();
            Sum excess;
            for (int i = 0; i < n_; ++i)
                if (allowed[i] && gradient[i] > 0) excess.add(gradient[i] * cap[i]);
            const double upper = gap_bound(observations_, prior_, anchored_, mass, c + excess.value, cost);
            stats.gap = std::min(stats.gap, upper);
        }
        if (stats.gap > MAX_GAP && !has_component_prior() && anchored_ < observations_) {
            const PoolBound bound{observations_, anchored_, mass, c, best_rna, std::max(dna, 0.0), rna_, gdna_};
            stats.gap = std::min(stats.gap, bound.verify(bound.prior(x[dna_] / mass)));
        }
        if (stats.gap > MAX_GAP && stats.iterations > 0 && anchored_ < observations_) {
            double residual = 0;
            for (int i = 0; i < n_; ++i) {
                if (!allowed[i]) continue;
                residual = std::max(residual, x[i] > 0 ? std::abs(gradient[i]) : gradient[i]);
            }
            if (residual < 1e-10 * cost) {
                stats.stop = Stop::stationary;
                stats.gap = std::min(stats.gap, mass_gap(x, value.value, allowed, restart));
            }
        }
        stats.gap += roundoff(observations_ + prior_);
        return std::isfinite(stats.objective);
    }

    // Compute a difference, avoiding cancellation of two large log
    // likelihoods when only a few almost-identical transcripts move.
    double improvement(const Vector& x, const Vector& step, double fraction) {
        const double rna = rate_sum(x, dna_);
        const double dr = rate_sum(step, dna_);
        const double dm = fraction * (dr + step[dna_]);
        Sum gain;
        if (!(rna + x[dna_] + dm > 0.0)) return -INF;
        gain.add(-dm - prior_ * std::log1p(dm / (rna + x[dna_])));
        if (rna_ > 0) {
            if (!(rna + fraction * dr > 0)) return -INF;
            gain.add(rna_ * std::log1p(fraction * dr / rna));
        }
        for (int c = 0; c < n_; ++c) {
            if (direct_[c] <= 0) continue;
            if (!(x[c] + fraction * step[c] > 0)) return -INF;
            gain.add(direct_[c] * std::log1p(fraction * step[c] / x[c]));
        }
        for_matrices(matrices_, pool_, [&](Matrix& m) { m.change(step, fraction); });
        for (const auto& m : matrices_) {
            if (!std::isfinite(m.value.value)) return -INF;
            gain.add(m.value.value);
        }
        return gain.value;
    }

    // Try dropping weak counts with a strictly negative derivative.
    // Protect major contributors on any row losing over 10%. If every
    // remaining withdrawal costs at most 10% / width, the total cost on
    // that row is at most 10%. Require a gain in the full objective.
    bool project(Vector& x, const Vector& gradient, Vector& step) {
        bool any = false;
        for (int i = 0; i < n_; ++i) {
            step[i] = gradient[i] < -0.01 && direct_[i] == 0 ? -x[i] : 0;
            any |= step[i] < 0;
        }
        if (!any) return false;
        for (const auto& m : matrices_) {
            auto* ids = m.ec.comp_idx.data();
            const auto* row = m.q.data();
            for (double inv : m.inv) {
                double delta = 0;
                for (int j = 0; j < m.width; ++j) delta += row[j] * step[ids[j]];
                if (delta * inv < -0.10) {
                    for (int j = 0; j < m.width; ++j)
                        if (row[j] * step[ids[j]] * inv < -0.10 / m.width) step[ids[j]] = 0;
                }
                row += m.ec.k;
            }
        }
        if (!(improvement(x, step, 1) > 0.0)) return false;
        for (int i = 0; i < n_; ++i) x[i] += step[i];
        return true;
    }

    // A fused locus can contain many largely independent subproblems.
    // One row about to lose its last explainer would otherwise halve
    // the step for every subproblem. Reduce only withdrawals from that
    // row. All coefficients are nonnegative, so this can only increase
    // the likelihood of rows already protected. The full line search
    // below still has to accept the resulting direction.
    void limit_withdrawals(Vector& step) const {
        constexpr double limit = 0.7;
        for (const auto& m : matrices_) {
            const auto* ids = m.ec.comp_idx.data();
            const double* row = m.q.data();
            for (double inv : m.inv) {
                double delta = 0;
                for (int j = 0; j < m.width; ++j) delta += row[j] * step[ids[j]];
                const double loss = -delta * inv;
                if (loss > limit) {
                    const double scale = limit / loss;
                    for (int j = 0; j < m.width; ++j)
                        if (step[ids[j]] < 0 && row[j] > 0) step[ids[j]] *= scale;
                }
                row += m.ec.k;
            }
        }
    }

    bool advance(Vector& x, const Vector& gradient, const std::vector<bool>& allowed,
                 Vector& step, Stats& stats) {
        std::vector<bool> free(n_);
        for (int c = 0; c < n_; ++c)
            free[c] = allowed[c] && (x[c] > 0 || gradient[c] > 0);
        Vector motion;
        if (n_ > BLOCK_WIDTH && stats.iterations >= REGROUP_AT) {
            motion.resize(n_);
            for (int c = 0; c < n_; ++c)
                motion[c] = std::abs(step[c]) + std::max(1.0, x[c]) * std::abs(gradient[c]);
        }
        curvature_.reset(free, motion);
        const double rna = rate_sum(x, dna_);
        const double total = rna + x[dna_];
        const double radial = prior_ / total / total;
        if (rna_ > 0) curvature_.pooled_rna(rna_ / rna / rna, dna_);
        for (int c = 0; c < n_; ++c)
            if (direct_[c] > 0 && free[c]) curvature_.diagonal(c, direct_[c] / x[c] / x[c]);
        for (const auto& m : matrices_) curvature_.add_rows(m.ec, m.width, m.q, m.inv, free);
        // A positive log count bars this coordinate from the boundary.
        Vector lower(n_);
        for (int c = 0; c < n_; ++c) lower[c] = direct_[c] > 0 ? -0.9 * x[c] : -x[c];
        // Retry singular or poorly scaled systems with more regularization.
        // The penalty shapes the step only. It never enters the objective.
        for (double damping : {1e-10, 1e-6, 1e-2, 1.0, 100.0}) {
            if (!curvature_.direction(x, gradient, free, lower, damping, radial, step)) continue;
            if (n_ > BLOCK_WIDTH) limit_withdrawals(step);
            const double slope = std::inner_product(gradient.begin(), gradient.end(), step.begin(), 0.0);
            if (!(slope > 0.0) || !std::isfinite(slope)) continue;
            for (double f = 1.0; f >= 0x1p-20; f *= 0.5) {
                const double gain = improvement(x, step, f);
                if (std::isfinite(gain) && gain >= 1e-4 * f * slope) {
                    for (int i = 0; i < n_; ++i) x[i] = std::max(0.0, x[i] + f * step[i]);
                    // With no intergenic competition the optimal Poisson
                    // mass is known exactly. Profiling it can only help.
                    if (anchored_ == observations_) {
                        const double mass = rate_sum(x, n_);
                        for (int i = 0; i < n_; ++i) x[i] *= observations_ / mass;
                    }
                    return true;
                }
                ++stats.backtracks;
            }
        }
        return false;
    }

    // Sum the squared change in row likelihood relative to the whole
    // mixture, including rows in which only one of the two appears.
    struct Column {
        size_t matrix;
        int j;
    };
    using Occurrences = std::vector<Column>;

    bool interchangeable(const Occurrences& a, const Occurrences& b, double count, double tilt) const {
        if (count * tilt > MAX_GAP) return false;
        Sum distance;
        size_t u = 0, v = 0;
        while (u < a.size() || v < b.size()) {
            const size_t left = u < a.size() ? a[u].matrix : matrices_.size();
            const size_t right = v < b.size() ? b[v].matrix : matrices_.size();
            const auto& m = matrices_[std::min(left, right)];
            const int i = left <= right ? a[u++].j : -1;
            const int j = right <= left ? b[v++].j : -1;
            const double* row = m.q.data();
            for (size_t r = 0; r < m.inv.size(); ++r) {
                const double delta = ((i < 0 ? 0 : row[i]) - (j < 0 ? 0 : row[j])) * m.inv[r] * count;
                distance.add(m.ec.row_units[r] * delta * delta);
                if (distance.value > 2 * MAX_GAP) return false;
                row += m.ec.k;
            }
        }
        // For |d| <= r < 1, d - log(1+d) <= d²/(2(1-r)).
        // Each row has weight at least one. The norm therefore bounds
        // every relative change under a full transfer in either direction.
        const double radius = std::sqrt(distance.value);
        return radius < 1 && count * tilt + distance.value / (2 * (1 - radius)) <= MAX_GAP;
    }

    // Avoid putting thousands of fragments on one of two essentially
    // indistinguishable labels on the strength of rounding a float32
    // score. Only equal-yield annotated components with no direct counts
    // qualify. Check the actual joint loss against the locus certificate.
    void resolve_ties(Fit& fit, const Vector& gradient, const LocusSubProblem& sub,
                      const uint8_t* synthetic, const std::vector<bool>& allowed) {
        if (dna_ < 2) return;
        auto& x = fit.rate;
        const auto& id = sub.local_to_global_t;
        const auto& length = sub.log_eff_len;
        std::vector<Occurrences> columns(dna_);
        for (size_t u = 0; u < matrices_.size(); ++u) {
            const auto& m = matrices_[u];
            for (int j = 0; j < m.width; ++j) {
                const int i = m.ec.comp_idx[j];
                if (i < dna_ && allowed[i] && direct_[i] == 0 && (!synthetic || !synthetic[id[i]]))
                    columns[i].push_back({u, j});
            }
        }

        UnionFind sets(dna_);
        bool found = false;
        for (int i = 0; i < dna_; ++i) {
            if (!(x[i] > 0) || columns[i].empty()) continue;
            // Candidate pairs must share the most informative row of
            // at least one expressed member. This avoids a dense scan.
            const Matrix* anchor = nullptr;
            double best = 0;
            for (auto [u, j] : columns[i]) {
                const auto& m = matrices_[u];
                for (size_t r = 0; r < m.inv.size(); ++r) {
                    const double slope = m.q[r * m.ec.k + j] * m.inv[r];
                    if (slope > best) {
                        best = slope;
                        anchor = &m;
                    }
                }
            }
            if (!anchor) continue;
            for (int k : anchor->ec.comp_idx) {
                if (k >= dna_ || i == k || columns[k].empty() || length[i] != length[k]) continue;
                if (sets.find(i) == sets.find(k)) continue;
                const double tilt = std::abs(gradient[i] - gradient[k]);
                if (interchangeable(columns[i], columns[k], std::max(1.0, x[i] + x[k]), tilt)) {
                    sets.unite(i, k);
                    found = true;
                }
            }
        }
        if (!found) return;

        Vector total(dna_, 0), step(x.size(), 0);
        std::vector<int> size(dna_, 0), first(dna_, -1);
        for (int i = 0; i < dna_; ++i) {
            const int root = sets.find(i);
            if (!size[root]++) first[root] = id[i];
            total[root] += x[i];
        }
        for (int i = 0; i < dna_; ++i) {
            const int root = sets.find(i);
            if (size[root] > 1) step[i] = total[root] / size[root] - x[i];
        }
        const double gain = improvement(x, step, 1);
        if (!std::isfinite(gain) || fit.stats.gap - gain > MAX_GAP) return;
        for (int i = 0; i < dna_; ++i) {
            const int root = sets.find(i);
            if (size[root] <= 1) continue;
            x[i] = total[root] / size[root];
            fit.aliases.emplace_back(id[i], first[root]);
            ++fit.stats.tied;
        }
        fit.stats.gap = std::max(0.0, fit.stats.gap - gain);
        fit.stats.objective += gain;
        fit.stats.tie_loss = -gain;
    }

public:
    Problem(const std::vector<EmEquivClass>& rows, const LocusSubProblem& sub,
            const AggregatePrior& prior, const IntergenicTerm& ig, ThreadPool* pool = nullptr)
        : pool_(pool), n_(sub.gdna_idx + 1), dna_(sub.gdna_idx), sub_(sub),
          direct_(sub.unambig_totals.begin(), sub.unambig_totals.begin() + n_),
          live_(n_, false), curvature_(rows, n_) {
        for (int i = 0; i < n_; ++i) {
            live_[i] = direct_[i] > 0;
            observations_ += direct_[i];
        }
        anchored_ = observations_;
        prepare(rows, sub.log_eff_len.data(), ig);
        add_prior(prior);
        if (valid_) curvature_.prefer_neighbors(matrices_, dna_);
    }

    const std::vector<bool>& support() const { return live_; }
    bool required(int i) const { return direct_[i] > 0; }

    // The same data, scaling and prior apply to every restricted fit.
    // A direct observation or a positive component-specific prior makes
    // its component compulsory. A grouped prior requires at least one
    // member of its pool. Excluding labels never redistributes the prior.
    Fit refit(const Vector& warm, int budget, const uint8_t* synthetic,
              const std::vector<int>& excluded, double reject_below) {
        auto allowed = live_;
        for (int i : excluded) {
            if (required(i)) return Fit::impossible();
            allowed[i] = false;
        }
        if (rna_ > 0 && std::none_of(allowed.begin(), allowed.begin() + dna_, [](bool v) { return v; }))
            return Fit::impossible();

        Fit fit = optimize(warm, budget, synthetic, allowed, reject_below);
        if (fit.valid) return fit;

        // Distinguish a missing explainer from numerical failure. A
        // finite score below the exp cutoff is still an explainer.
        for (const auto& m : matrices_) {
            const auto& ec = m.ec;
            for (size_t row = 0; row < m.inv.size(); ++row) {
                bool covered = false;
                for (int j = 0; j < ec.k; ++j) {
                    if (j < m.width && !allowed[ec.comp_idx[j]]) continue;
                    if (std::isfinite(ec.ll_flat[row * ec.k + j])) {
                        covered = true;
                        break;
                    }
                }
                if (!covered) return Fit::impossible();
            }
        }
        return fit;
    }

    Fit solve(const Vector& warm, int budget, const uint8_t* synthetic) {
        return optimize(warm, budget, synthetic, live_, -INF);
    }

private:
    Fit optimize(const Vector& warm, int budget, const uint8_t* synthetic,
                 const std::vector<bool>& allowed, double reject_below) {
        Fit fit;
        if (!valid_ || observations_ <= 0.0) return fit;
        if (try_boundary(fit, allowed)) return fit;
        Vector& x = fit.rate;
        // A positive-mass probe that beats the zero-mass mode is a
        // feasible start outside its basin. Otherwise use the usual
        // interior vote with one constant intergenic coordinate.
        if (x.empty()) {
            x.resize(n_ + 1, 1.0);
            for (int i = 0; i < n_; ++i)
                x[i] = allowed[i] ? (warm[i] > 0.0 ? warm[i] : 1.0) : 0.0;
            const double mass = rate_sum(x, n_);
            if (!(mass > 0.0) || !std::isfinite(mass)) return fit;
            for (int i = 0; i < n_; ++i) x[i] *= observations_ / mass;
        }
        Vector gradient(n_), step(x.size(), 0.0), restart;
        auto& stats = fit.stats;
        for (;;) {
            profile_mass(x);
            if (!evaluate(x, allowed, gradient, stats, restart)) return fit;
            // Reserve most of the objective budget for a symmetric
            // representation of numerical ties, when present.
            if (stats.gap <= FIT_GAP) break;
            // For pricing, an upper bound below the required value
            // already proves that the restricted fit is too expensive.
            if (stats.objective + stats.gap < reject_below) break;
            if (stats.iterations >= budget) break;
            if (stats.stop == Stop::stationary) {
                if (restart.empty()) break;
                x.swap(restart);
                restart.clear();
                stats.stop = Stop::iteration_limit;
                ++stats.iterations;
                continue;
            }
            if (n_ > BLOCK_WIDTH && stats.iterations < WARM_STEPS) {
                // A few cheap EM updates move the interior start closer
                // to the active face before fitting the Newton model.
                const double mass = rate_sum(x, n_);
                const double cost = 1.0 + prior_ / mass;
                double assigned = 0;
                for (int i = 0; i < n_; ++i) {
                    x[i] *= std::max(gradient[i] + cost, 0.0);
                    assigned += x[i];
                }
                if (!(assigned > prior_)) return fit;
                const double scale = (assigned - prior_) / assigned;
                for (int i = 0; i < n_; ++i) x[i] *= scale;
                ++stats.iterations;
                continue;
            }
            if (n_ > BLOCK_WIDTH && (stats.iterations == WARM_STEPS || stats.iterations == REGROUP_AT) &&
                project(x, gradient, step)) {
                ++stats.iterations;
                continue;
            }
            if (!advance(x, gradient, allowed, step, stats)) {
                stats.stop = Stop::stalled;
                break;
            }
            ++stats.iterations;
        }
        if (stats.gap <= MAX_GAP) {
            stats.stop = Stop::certified;
            resolve_ties(fit, gradient, sub_, synthetic, allowed);
        }
        x.resize(static_cast<size_t>(n_));
        fit.valid = true;
        return fit;
    }
};

inline EMResult read_out(Fit&& fit, const std::vector<EmEquivClass>& rows,
                         const LocusSubProblem& sub, const AggregatePrior& prior,
                         const IntergenicTerm& ig, bool profile) {
    EMResult out;
    auto& x = fit.rate;
    out.data_count = std::accumulate(x.begin(), x.end(), 0.0);
    if (out.data_count > 0) normalise_map_counts(x.data(), static_cast<int>(x.size()));
    out.theta = std::move(x);
    out.theta.resize(static_cast<size_t>(sub.n_components), 0.0);
    if (profile && out.data_count > 0) {
        EStep estep(rows, nullptr);
        const LocusEM em{estep, sub.log_eff_len.data(), sub.unambig_totals.data(), prior,
                         ig, sub.n_components, false, nullptr};
        auto state = out.theta;
        if (ig.idx >= 0) state[ig.idx] = out.data_count / ig.n_all;
        Vector next(state.size()), totals(state.size());
        em.step(state.data(), totals.data(), next.data());
        out.stats.fixed_point_residual = em.change(state, next);
    }
    out.stats.converged = fit.stats.stop == Stop::certified;
    return out;
}

}  // namespace rigel::map_fit
