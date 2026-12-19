// em_local.h — certify a restriction without repeating the full solve.
#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <numeric>
#include <optional>
#include <vector>

#include "em_map.h"

namespace rigel::map_fit {

struct LocalPrice {
    double loss = 0;         // full objective minus a feasible restricted objective
    double gap = INF;        // global upper bound on the restricted objective gap
    int absorber = -1;
    bool infeasible = false;
};

class LocalPrices {
    Problem& problem_;
    const int dna_;
    Vector base_, cap_, slope_;
    double mass_ = 0, rna_ = 0, fixed_ = 0, u_ = 0;
    std::vector<std::vector<size_t>> incidence_;
    Vector excess_;  // contributions of untouched components to the slope bound

public:
    LocalPrices(Problem& problem, const Fit& fit)
        : problem_(problem), dna_(problem.dna_), base_(fit.rate) {}

    bool prepare() {
        const double n = problem_.observations_;
        if (problem_.weighted_ || problem_.anchored_ < 0.5 * n) return false;
        rna_ = std::accumulate(base_.begin(), base_.begin() + dna_, 0.0);
        if (!(rna_ > 0)) return false;
        mass_ = rna_ + base_[dna_];
        base_.push_back(1);  // the fixed background
        std::vector<Sum> terms(problem_.n_);
        Sum value;
        if (!problem_.data_terms(base_, terms, value, fixed_, true)) return false;
        slope_.resize(problem_.n_);
        cap_ = problem_.direct_;
        incidence_.resize(dna_);
        double forced = std::accumulate(cap_.begin(), cap_.begin() + dna_, 0.0);
        for (int i = 0; i < dna_; ++i) {
            slope_[i] = terms[i].value;
            if (cap_[i] > 0) slope_[i] += cap_[i] / base_[i];
        }
        slope_[dna_] = terms[dna_].value;

        for (size_t j = 0; j < problem_.matrices_.size(); ++j) {
            const auto& ec = problem_.matrices_[j].ec;
            const double count = std::accumulate(ec.row_units.begin(), ec.row_units.end(), 0.0);
            bool mandatory = true;
            for (int i : ec.comp_idx) {
                if (i < dna_) {
                    incidence_[i].push_back(j);
                    cap_[i] += count;
                } else {
                    mandatory = false;
                }
            }
            if (mandatory) forced += count;
        }
        // At any optimum x_i = r_i (1 + P_R/r_R) / (1 + P/M),
        // where r denotes assigned data counts. r_i cannot exceed its
        // incident count, r_R >= forced and M <= N.
        if (forced > 0) {
            const double factor = (1 + problem_.rna_ / forced) / (1 + problem_.prior_ / n);
            for (double& c : cap_) c = std::min(n, factor * c);
        } else {
            std::fill(cap_.begin(), cap_.end(), n);
        }
        u_ = (1 + problem_.prior_ / mass_) - problem_.rna_ / rna_;
        // Take the common RNA slope implied by the two pool totals.
        // Charging positive residuals by their own caps avoids magnifying
        // a small numerical tie adjustment by the entire library size.
        excess_.resize(dna_);
        Sum excess;
        for (int i = 0; i < dna_; ++i) {
            excess_[i] = cap_[i] * std::max(0.0, slope_[i] - u_);
            excess.add(excess_[i]);
        }
        fixed_ += excess.value;
        return u_ >= 0 && std::isfinite(fixed_) && std::isfinite(u_) && std::isfinite(slope_[dna_]);
    }

private:
    // Jensen on the data terms alone, including deterministic RNA.
    // At a competing optimum each RNA component is bounded by cap_i.
    // With u the unchanged RNA slope, v the gDNA slope, let
    // c = fixed background + sum_i cap_i (s_i - u)_+.
    // For a candidate with total m and DNA share t, the data gain,
    // including the Poisson cost, is then bounded by
    // N log((c + m b)/N) - m + M,  b = (1-t)u + tv.
    // Profiling m>=H gives max(H, N-c/b). The profiled bound is
    // concave in b for H>=N/2: its interior second derivative is
    // (2c-Nb)/b^3, and the boundary branch is a log of an affine
    // function. Tangent-bound at the trial share and maximize that
    // affine function plus the unmodified grouped prior.
    double upper(double mass, double c, double v) const {
        const double n = problem_.observations_;
        const double h = problem_.anchored_;
        if (!(mass > 0) || h < 0.5 * n || !(c >= 0 && v >= 0)) return INF;
        const double share = base_[dna_] / mass;
        const double b = (1 - share) * u_ + share * v;
        if (!(b > 0 && std::isfinite(b))) return INF;
        const double m = std::max(h, n - c / b);
        const double slope = n * m / (c + m * b);
        const double ratio = std::fma(m, b, c - n) / n;
        const double per_pool = Tangent{u_, v, problem_.rna_, problem_.gdna_}.maximum(slope);
        double bound = n * std::log1p(ratio) + (mass - m) + (per_pool - slope * (b - 1));
        if (problem_.rna_ > 0) bound -= problem_.rna_ * std::log1p(-share);
        if (problem_.gdna_ > 0) bound -= problem_.gdna_ * std::log(share);
        if (!std::isfinite(bound)) return INF;
        const double pad = 4 * roundoff(n + problem_.prior_);
        return bound < -pad ? INF : std::max(0.0, bound) + pad;
    }

    struct Trial {
        Vector y, gradient, step, lower;
        std::vector<Sum> change;
        std::vector<bool> allowed, used;
        std::vector<int> slot;
        std::vector<int> touched;
        std::vector<size_t> rows;
        Block block;
        size_t size = 0;

        explicit Trial(const LocalPrices& model)
            : y(model.base_), gradient(y.size()), step(y.size()), lower(y.size()), change(y.size()),
              allowed(model.problem_.live_), used(model.problem_.matrices_.size()), slot(y.size(), -2) {}

        // Reset only touched components and rows. A genome-sized vector
        // is allocated once per worker, never per tested transcript.
        void reset(const LocalPrices& model) {
            for (int i : touched) {
                y[i] = model.base_[i];
                step[i] = 0;
                allowed[i] = model.problem_.live_[i];
                slot[i] = -2;
            }
            for (size_t j : rows) used[j] = false;
            touched.clear();
            block.index.clear();
            rows.clear();
            size = 0;
        }
    };

    void include(Trial& t, int col) const {
        for (size_t j : incidence_[col]) {
            if (t.used[j]) continue;
            t.used[j] = true;
            t.rows.push_back(j);
            const auto& m = problem_.matrices_[j];
            t.size += m.q.size();
            for (int i : m.ec.comp_idx) {
                if (i < dna_ && t.slot[i] == -2) {
                    t.touched.push_back(i);
                    t.slot[i] = -1;
                }
            }
        }
        if (t.allowed[col] && t.slot[col] < 0) {
            t.slot[col] = t.block.size();
            t.block.index.push_back(col);
        }
    }

    // Reevaluate the affected rows. For every RNA component, including
    // those outside the subproblem, update the *full* slope by difference.
    // Only the objective at a feasible point and a bound on every possible
    // competing fit can decide a price. The local optimizer is a proposal.
    LocalPrice evaluate(Trial& t, int& enter) const {
        LocalPrice out;
        enter = -1;
        for (int i : t.touched) t.change[i] = {};
        t.change[dna_] = {};
        Sum delta, offset;
        for (size_t j : t.rows) {
            const Matrix& m = problem_.matrices_[j];
            const auto& ids = m.ec.comp_idx;
            const double* row = m.q.data();
            for (size_t r = 0; r < m.inv.size(); ++r) {
                const double w = m.ec.row_units[r];
                double z = 0;
                for (int k = 0; k < m.ec.k; ++k) z += row[k] * t.y[ids[k]];
                if (!(z > 0)) {
                    double best = 0;
                    bool covered = m.truncated;
                    for (int k = 0; k < m.width; ++k) {
                        if (!t.allowed[ids[k]] || !(row[k] > 0)) continue;
                        covered = true;
                        if (ids[k] < dna_ && row[k] > best) {
                            best = row[k];
                            enter = ids[k];
                        }
                    }
                    out.infeasible = !covered;
                    return out;
                }
                const double inv = 1.0 / z;
                if (!std::isfinite(inv)) return out;
                const double d = w * (inv - m.inv[r]);
                delta.add(w * std::log(z * m.inv[r]));
                if (m.width < m.ec.k) offset.add(d * row[m.width]);
                if (m.truncated) offset.add(d * 1e-300 * (problem_.observations_ + 1));
                for (int k = 0; k < m.width; ++k) t.change[ids[k]].add(d * row[k]);
                row += m.ec.k;
            }
        }

        double largest = 0, violation = 0;
        Sum dr;
        for (int i : t.touched) {
            offset.add(-excess_[i]);
            dr.add(t.y[i] - base_[i]);
            if (!t.allowed[i]) continue;
            const double direct = problem_.direct_[i];
            if (direct && t.y[i] != base_[i]) {
                delta.add(direct * std::log(t.y[i] / base_[i]));
                t.change[i].add(direct * (1 / t.y[i] - 1 / base_[i]));
            }
            const double g = (slope_[i] - u_) + t.change[i].value;
            t.gradient[i] = g;
            if (g > 0) offset.add(cap_[i] * g);
            if (t.y[i] - base_[i] > largest) {
                largest = t.y[i] - base_[i];
                out.absorber = i;
            }
            const double excess = g > 0 ? g * cap_[i] : -g * t.y[i];
            if (t.slot[i] < 0 && excess > std::max(violation, 1e-6) && t.change[i].value != 0) {
                violation = excess;
                enter = i;
            }
        }
        if (-dr.value > largest) out.absorber = -1;  // intergenic mass gained
        const double rna = dr.value > -0.5 * rna_ ? rna_ + dr.value
                          : std::accumulate(t.y.begin(), t.y.begin() + dna_, 0.0);
        const double mass = rna + base_[dna_];
        if (!(mass > 0) || (problem_.rna_ > 0 && !(rna > 0))) return {};
        auto log_ratio = [&](double current, double previous) {
            return current > previous * 0.5 ? std::log1p(dr.value / previous)
                                            : std::log(current) - std::log(previous);
        };
        delta.add(-dr.value - problem_.prior_ * log_ratio(mass, mass_));
        if (problem_.rna_ > 0) delta.add(problem_.rna_ * log_ratio(rna, rna_));
        if (!std::isfinite(delta.value)) return {};
        out.loss = -delta.value;
        out.gap = upper(mass, fixed_ + offset.value, slope_[dna_] + t.change[dna_].value);
        return out;
    }

    // Solve one projected Newton model on the small set of moving
    // columns. Hold the global DNA rate and unaffected RNA rates fixed.
    // The linear penalty u_ preserves the full solution's RNA slopes.
    bool step(Trial& t) const {
        auto& block = t.block;
        const int width = block.size();
        if (!width || width > BLOCK_WIDTH) return false;
        block.h.assign(width * width, 0);
        Vector values(width);
        std::vector<std::pair<int, int>> columns;
        for (size_t j : t.rows) {
            const auto& m = problem_.matrices_[j];
            const auto& ids = m.ec.comp_idx;
            columns.clear();
            for (int k = 0; k < m.width; ++k) {
                if (t.slot[ids[k]] >= 0) columns.emplace_back(k, t.slot[ids[k]]);
            }
            if (columns.empty()) continue;
            const double* row = m.q.data();
            for (double w : m.ec.row_units) {
                double z = 0;
                for (int k = 0; k < m.ec.k; ++k) z += row[k] * t.y[ids[k]];
                const double inv = 1 / z;
                for (auto [k, i] : columns) values[i] = row[k] * inv;
                for (auto [ka, a] : columns) {
                    const double term = w * values[a];
                    for (auto [kb, b] : columns)
                        if (a >= b) block.h[a * width + b] += term * values[b];
                }
                row += m.ec.k;
            }
        }
        for (int a = 0; a < width; ++a) {
            const int i = block.index[a];
            t.lower[i] = -t.y[i];
            if (problem_.direct_[i] > 0)
                block.h[a * width + a] += problem_.direct_[i] / t.y[i] / t.y[i];
        }
        if (!block.direction(t.y, t.gradient, t.allowed, t.lower, 1e-9, t.step)) return false;
        double ratio = 0;
        for (int i : block.index)
            if (problem_.direct_[i] > 0) ratio = std::max(ratio, -t.step[i] / t.y[i]);
        for (size_t j : t.rows) {
            const auto& m = problem_.matrices_[j];
            const auto& ids = m.ec.comp_idx;
            const double* row = m.q.data();
            for (int r = 0; r < m.ec.n; ++r) {
                double z = 0, dz = 0;
                for (int k = 0; k < m.ec.k; ++k) {
                    z += row[k] * t.y[ids[k]];
                    dz += row[k] * t.step[ids[k]];
                }
                ratio = std::max(ratio, -dz / z);
                row += m.ec.k;
            }
        }
        // Preserve at least half of each positive log argument.
        const double scale = ratio > 0.5 ? 0.5 / ratio : 1;
        double change = 0;
        for (int i : block.index) {
            const double dx = scale * t.step[i];
            change = std::max(change, std::abs(dx));
            t.y[i] = std::max(0.0, t.y[i] + dx);
        }
        return change > 1e-12;
    }

    LocalPrice test(Trial& t, const std::vector<int>& drop, double threshold, int iterations) const {
        t.reset(*this);
        for (int i : drop) {
            t.allowed[i] = false;
            t.y[i] = 0;
            include(t, i);
        }
        int enter = -1;
        size_t work = 0;
        LocalPrice out;
        for (int iter = 0; iter <= iterations; ++iter) {
            // Reserve extra iterations for a feasible sub-threshold
            // proposal whose absorber still needs a tighter certificate.
            // An unconstrained budget here scales poorly on fused loci.
            const bool promising = std::isfinite(out.gap) && out.loss < threshold;
            const size_t limit = promising ? (1U << 26) : (1U << 24);
            if ((work += t.size) > limit) break;
            out = evaluate(t, enter);
            if (out.infeasible || out.loss - out.gap > threshold + MAX_GAP || out.gap <= 1e-3) break;
            if (iter == iterations) break;
            if (enter >= 0 && t.block.size() < BLOCK_WIDTH) {
                include(t, enter);
                if (!std::isfinite(out.gap)) {
                    if (t.y[enter] > 0) break;
                    t.y[enter] = 1;
                    continue;
                }
            }
            if (!step(t)) break;
        }
        return out;
    }

    std::optional<Trial> serial_;

public:
    LocalPrice test(const std::vector<int>& drop, double threshold, int iterations) {
        if (!serial_) serial_.emplace(*this);
        return test(*serial_, drop, threshold, iterations);
    }

    std::vector<LocalPrice> singles(const std::vector<int>& seeds, double threshold, int iterations) const {
        std::vector<LocalPrice> results(seeds.size());
        std::atomic<size_t> next{0};
        const auto worker = [&](int) {
            Trial t(*this);
            for (;;) {
                const size_t j = next.fetch_add(1, std::memory_order_relaxed);
                if (j >= seeds.size()) break;
                results[j] = test(t, {seeds[j]}, threshold, iterations);
            }
        };
        if (problem_.pool_ && seeds.size() > 1) problem_.pool_->run_parallel(worker);
        else worker(0);
        return results;
    }
};

}  // namespace rigel::map_fit
