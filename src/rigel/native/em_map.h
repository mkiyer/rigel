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

struct Sum {
    double value = 0, error = 0;
    void add(double term) {
        const double y = term - error;
        const double next = value + y;
        error = (next - value) - y;
        value = next;
    }
};

struct Fit {
    Vector rate;
    Stats stats;
    bool valid = false;
};

class Problem {
    struct Matrix {
        const EmEquivClass& ec;
        int width;      // excluding the last, fixed intergenic column
        Vector q;       // exp(log-likelihood - log yield - row maximum)
        Vector inv;     // inverse row likelihood at the current rates
    };
    const int n_;       // RNA components followed by gDNA
    const int dna_;
    const LocusSubProblem& sub_;
    std::vector<Matrix> matrices_;
    Vector direct_;     // deterministic counts plus any component-specific priors
    std::vector<bool> live_;
    double observations_ = 0, anchored_ = 0, prior_ = 0, rna_ = 0;
    double constant_ = 0, gdna_ = 0;
    bool weighted_ = false;
    bool valid_ = true;
    bool has_tail_ = false;
    Curvature curvature_;

    // Scale each row once so every positive coefficient is at most one.
    // The background is a fixed rate, represented by one extra x entry
    // equal to one. It never receives a prior or a Newton update.
    void prepare(const std::vector<EmEquivClass>& rows, const double* log_length, const IntergenicTerm& ig) {
        Sum offset;
        matrices_.reserve(rows.size());
        for (const auto& ec : rows) {
            const int k = ec.k;
            const int width = k - (ec.comp_idx.back() == ig.idx);
            matrices_.push_back({ec, width, Vector(ec.ll_flat.size()), Vector(ec.row_units.size())});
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
                        has_tail_ |= log_q != -INF;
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
            weighted_ = rna > 0;
            for (int i = 0; i < dna_; ++i) {
                const double share = rna * (nonnegative_finite(weights[i]) / sum);
                if (share > 0 && !live_[i]) valid_ = false;
                direct_[i] += share;
            }
        } else {
            rna_ = rna;
        }
    }

    // At zero mass every observation is intergenic. The optimal
    // shares in the limiting model maximize the prior independently.
    // Accept this boundary only with a bound over all positive masses.
    bool all_background(Fit& fit) const {
        if (anchored_ > 0 || weighted_) return false;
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
                if (has_tail_) tail.add(w * (1e-300 / b));
                row += m.ec.k;
            }
        }
        double best = 0;
        for (int i = 0; i < n_; ++i) {
            if (!std::isfinite(slopes[i].value)) return false;
            if (i < dna_ && live_[i]) best = std::max(best, slopes[i].value);
        }
        const double c = observations_ + (observations_ + 1.0) * tail.value;
        const PoolBound bound{observations_, 0, 0, c, best, slopes[dna_].value, rna_, gdna_};
        const double prior = bound.prior(bound.peak());
        const double gap = bound.verify(prior);
        const double objective = constant_ + value.value + prior;
        if (!(gap <= MAX_GAP) || !std::isfinite(objective)) return false;
        fit.rate.assign(n_, 0.0);
        fit.stats.gap = gap;
        fit.stats.objective = objective;
        fit.stats.stop = Stop::certified;
        fit.valid = true;
        return true;
    }

    // With no anchored observations the conditional maximizer of the
    // Poisson mass can be very small. Profile the scale at fixed shares.
    // For likelihood b + m t, its score contribution is 1/(b/t + m).
    void profile_mass(Vector& x) const {
        if (anchored_ != 0.0) return;
        const double mass = std::accumulate(x.begin(), x.begin() + n_, 0.0);
        std::vector<std::pair<double, double>> terms;
        for (const auto& m : matrices_) {
            const double* row = m.q.data();
            for (double w : m.ec.row_units) {
                double z = 0;
                for (int j = 0; j < m.width; ++j) z += row[j] * x[m.ec.comp_idx[j]];
                if (z > 0) terms.emplace_back(w, mass * (row[m.width] / z));
                row += m.ec.k;
            }
        }
        double lo = 0, hi = observations_;
        for (int pass = 0; pass < 52; ++pass) {
            const double mid = (lo + hi) * 0.5;
            double slope = 0;
            for (auto [w, ratio] : terms) slope += w / (mid + ratio);
            if (slope > 1.0) lo = mid;
            else hi = mid;
        }
        if (lo > 0)
            for (int i = 0; i < n_; ++i) x[i] *= hi / mass;
    }

    // Log terms, gradient, and a positive curvature model. The tangent
    // of -P log M is a lower bound, so we leave its positive curvature
    // out of the model. The line search always evaluates the full objective.
    bool evaluate(const Vector& x, const std::vector<bool>& allowed, Vector& gradient,
                  Stats& stats) {
        const double rna = std::accumulate(x.begin(), x.begin() + dna_, 0.0);
        const double mass = rna + x[dna_];
        if (!(mass > 0) || (rna_ > 0 && !(rna > 0))) return false;
        std::vector<Sum> sums(n_);
        Sum value, background, tail;
        value.add(-mass - prior_ * std::log(mass));
        if (rna_ > 0) {
            value.add(rna_ * std::log(rna));
            const double g = rna_ / rna;
            for (int c = 0; c < dna_; ++c) sums[c].add(g);
        }
        for (int c = 0; c < n_; ++c) {
            if (!(direct_[c] > 0)) continue;
            if (!(x[c] > 0)) return false;
            value.add(direct_[c] * std::log(x[c]));
            const double g = direct_[c] / x[c];
            sums[c].add(g);
        }
        for (auto& m : matrices_) {
            const int* ids = m.ec.comp_idx.data();
            const int k = m.ec.k;
            double* inverse = m.inv.data();
            const double* row = m.q.data();
            for (double w : m.ec.row_units) {
                double z = 0;
                for (int j = 0; j < k; ++j) z += row[j] * x[ids[j]];
                if (!(z > 0) || !std::isfinite(z)) return false;
                value.add(w * std::log(z));
                const double inv = 1.0 / z;
                *inverse++ = inv;
                if (has_tail_) tail.add(w * (1e-300 * inv));
                if (m.width < k) background.add(w * (row[m.width] * inv));
                for (int j = 0; j < m.width; ++j) {
                    const int c = ids[j];
                    const double slope = row[j] * inv;
                    sums[c].add(w * slope);
                }
                row += k;
            }
        }
        const double cost = 1.0 + prior_ / mass;
        double best = 0;
        for (int i = 0; i < n_; ++i) {
            if (!std::isfinite(sums[i].value)) return false;
            if (allowed[i]) best = std::max(best, sums[i].value);
            gradient[i] = sums[i].value - cost;
        }
        stats.objective = value.value + constant_;
        // At any competing optimum the dropped positive terms in each
        // row sum to at most (N+1) exp(-708) < (N+1) 1e-300. Include
        // that much in the numerator of the Jensen bound, divided by
        // the retained likelihood at x. Its objective is a lower bound.
        const double c = background.value + (observations_ + 1.0) * tail.value;
        stats.gap = gap_bound(observations_, prior_, anchored_, mass, c, best);
        if (stats.gap > MAX_GAP && !weighted_ && anchored_ < observations_) {
            double best_rna = 0;
            for (int i = 0; i < dna_; ++i)
                if (allowed[i]) best_rna = std::max(best_rna, sums[i].value - (rna_ > 0 ? rna_ / rna : 0));
            const double dna = sums[dna_].value - (gdna_ > 0 ? gdna_ / x[dna_] : 0);
            const PoolBound bound{observations_, anchored_, mass, c, best_rna, std::max(dna, 0.0), rna_, gdna_};
            stats.gap = std::min(stats.gap, bound.verify(bound.prior(x[dna_] / mass)));
        }
        return std::isfinite(stats.objective);
    }

    // Compute a difference, avoiding cancellation of two large log
    // likelihoods when only a few almost-identical transcripts move.
    double improvement(const Vector& x, const Vector& step, double fraction) const {
        const double rna = std::accumulate(x.begin(), x.begin() + dna_, 0.0);
        const double dr = std::accumulate(step.begin(), step.begin() + dna_, 0.0);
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
        for (const auto& m : matrices_) {
            const int* ids = m.ec.comp_idx.data();
            const int k = m.ec.k;
            const double* row = m.q.data();
            for (double w : m.ec.row_units) {
                double z = 0, delta = 0;
                for (int j = 0; j < k; ++j) {
                    z += row[j] * x[ids[j]];
                    delta += row[j] * step[ids[j]];
                }
                const double change = fraction * delta / z;
                if (!(change > -1.0)) return -INF;
                gain.add(w * std::log1p(change));
                row += k;
            }
        }
        return gain.value;
    }

    // Try dropping weak counts with a strictly negative directional
    // derivative. Protect an entire row whenever dropping its candidates
    // could change its likelihood substantially. A change is accepted
    // only if the unmodified objective improves.
    bool project(Vector& x, const Vector& gradient, Vector& step) const {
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
                        if (row[j] > 0) step[ids[j]] = 0;
                }
                row += m.ec.k;
            }
        }
        if (!(improvement(x, step, 1) > 0.0)) return false;
        for (int i = 0; i < n_; ++i) x[i] += step[i];
        return true;
    }

    bool advance(Vector& x, const Vector& gradient, const std::vector<bool>& allowed,
                 Vector& step, Stats& stats) {
        std::vector<bool> free(n_);
        for (int c = 0; c < n_; ++c)
            free[c] = allowed[c] && (x[c] > 0 || gradient[c] > 0);
        curvature_.reset(free, step, stats.iterations);
        if (rna_ > 0) {
            const double rna = std::accumulate(x.begin(), x.begin() + dna_, 0.0);
            curvature_.pooled_rna(rna_ / rna / rna, dna_);
        }
        for (int c = 0; c < n_; ++c)
            if (direct_[c] > 0 && free[c]) curvature_.diagonal(c, direct_[c] / x[c] / x[c]);
        for (const auto& m : matrices_) curvature_.add_rows(m.ec, m.width, m.q, m.inv, free);
        // A positive log count bars this coordinate from the boundary.
        Vector lower(n_);
        for (int c = 0; c < n_; ++c) lower[c] = direct_[c] > 0 ? -0.9 * x[c] : -x[c];
        // Retry singular or poorly scaled systems with more regularization.
        // The penalty shapes the step only. It never enters the objective.
        for (double damping : {1e-10, 1e-6, 1e-2, 1.0, 100.0}) {
            if (!curvature_.direction(x, gradient, free, lower, damping, step)) continue;
            const double slope = std::inner_product(gradient.begin(), gradient.end(), step.begin(), 0.0);
            if (!(slope > 0.0) || !std::isfinite(slope)) continue;
            for (double f = 1.0; f >= 0x1p-20; f *= 0.5) {
                const double gain = improvement(x, step, f);
                if (std::isfinite(gain) && gain >= 1e-4 * f * slope) {
                    for (int i = 0; i < n_; ++i) x[i] = std::max(0.0, x[i] + f * step[i]);
                    // With no intergenic competition the optimal Poisson
                    // mass is known exactly. Profiling it can only help.
                    if (anchored_ == observations_) {
                        const double mass = std::accumulate(x.begin(), x.begin() + n_, 0.0);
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
                      const uint8_t* synthetic, int32_t* group) const {
        if (dna_ < 2) return;
        auto& x = fit.rate;
        const auto& id = sub.local_to_global_t;
        const auto& length = sub.log_eff_len;
        std::vector<Occurrences> columns(dna_);
        for (size_t u = 0; u < matrices_.size(); ++u) {
            const auto& m = matrices_[u];
            for (int j = 0; j < m.width; ++j) {
                const int i = m.ec.comp_idx[j];
                if (i < dna_ && live_[i] && direct_[i] == 0 && (!synthetic || !synthetic[id[i]]))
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
            if (group) group[id[i]] = first[root];
            ++fit.stats.tied;
        }
        fit.stats.gap = std::max(0.0, fit.stats.gap - gain);
        fit.stats.objective += gain;
        fit.stats.tie_loss = -gain;
    }

public:
    Problem(const std::vector<EmEquivClass>& rows, const LocusSubProblem& sub,
            const AggregatePrior& prior, const IntergenicTerm& ig)
        : n_(sub.gdna_idx + 1), dna_(sub.gdna_idx), sub_(sub),
          direct_(sub.unambig_totals.begin(), sub.unambig_totals.begin() + n_),
          live_(n_, false), curvature_(rows, n_) {
        for (int i = 0; i < n_; ++i) {
            live_[i] = direct_[i] > 0;
            observations_ += direct_[i];
        }
        anchored_ = observations_;
        prepare(rows, sub.log_eff_len.data(), ig);
        add_prior(prior);
    }

    Fit solve(const Vector& warm, int budget, const uint8_t* synthetic = nullptr, int32_t* group = nullptr) {
        Fit fit;
        if (!valid_ || observations_ <= 0.0) return fit;
        if (all_background(fit)) return fit;
        Vector& x = fit.rate;
        // Include one constant coordinate for the intergenic term. A
        // supported component missed by the warm start begins inside the
        // feasible set. The initial vote is discarded after initialization.
        x.resize(n_ + 1, 1.0);
        for (int i = 0; i < n_; ++i)
            x[i] = live_[i] ? (warm[i] > 0.0 ? warm[i] : 1.0) : 0.0;
        const double mass = std::accumulate(x.begin(), x.begin() + n_, 0.0);
        if (!(mass > 0.0) || !std::isfinite(mass)) return fit;
        for (int i = 0; i < n_; ++i) x[i] *= observations_ / mass;
        Vector gradient(n_), step(x.size(), 0.0);
        auto& stats = fit.stats;
        for (;;) {
            profile_mass(x);
            if (!evaluate(x, live_, gradient, stats)) return fit;
            // Reserve most of the objective budget for a symmetric
            // representation of numerical ties, when present.
            if (stats.gap <= MAX_GAP && (stats.gap <= MAX_GAP * 0.1 || stats.iterations >= budget)) {
                stats.stop = Stop::certified;
                break;
            }
            if (stats.iterations >= budget) break;
            if (!std::isfinite(stats.gap) && stats.iterations > 0) {
                // No global claim if a completely unanchored locus
                // can support a competing solution at M=0.
                const double k = 1.0 + prior_ / std::accumulate(x.begin(), x.begin() + n_, 0.0);
                double residual = 0;
                for (int c = 0; c < n_; ++c)
                    if (live_[c]) residual = std::max(residual, x[c] > 0 ? std::abs(gradient[c]) : gradient[c]);
                if (residual < 1e-10 * k) {
                    stats.stop = Stop::stationary;
                    break;
                }
            }
            if (n_ > BLOCK_WIDTH && stats.iterations < 5) {
                // A few cheap EM updates move the interior start closer
                // to the active face before fitting the Newton model.
                const double mass = std::accumulate(x.begin(), x.begin() + n_, 0.0);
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
            if (n_ > BLOCK_WIDTH && (stats.iterations == 5 || stats.iterations == 10) &&
                project(x, gradient, step)) {
                ++stats.iterations;
                continue;
            }
            if (!advance(x, gradient, live_, step, stats)) {
                stats.stop = Stop::stalled;
                break;
            }
            ++stats.iterations;
        }
        if (stats.gap <= MAX_GAP) {
            stats.stop = Stop::certified;
            resolve_ties(fit, gradient, sub_, synthetic, group);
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
