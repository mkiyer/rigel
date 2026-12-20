// em_newton.h — the local, nonnegative quadratic steps of the MAP fit.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <utility>
#include <vector>

#include "em_eliminate.h"
#include "em_matrix.h"
#include "union_find.h"

namespace rigel::map_fit {

// Approximate the curvature of very wide systems, keeping the original
// objective and its full gradient. A step still has to improve the whole
// locus. At width 64 a dense double argument occupies 32 KiB.
inline constexpr int BLOCK_WIDTH = 64;

struct Block {
    std::vector<int> index;  // local to locus
    Vector h;                // negative log-term Hessian, lower triangle

    int size() const { return static_cast<int>(index.size()); }
    double at(int i, int j) const {
        if (i < j) std::swap(i, j);
        return h[static_cast<size_t>(i * size() + j)];
    }

    // Solve LL' d = rhs by Cholesky factorisation in the lower triangle.
    // Nonpositive pivots or overflow ask the caller for more damping.
    static bool solve(Vector& a, Vector& rhs) {
        const int n = static_cast<int>(rhs.size());
        for (int i = 0; i < n; ++i) {
            double* row = a.data() + i * n;
            for (int j = 0; j <= i; ++j) {
                const double* other = a.data() + j * n;
                double s = row[j];
                for (int k = 0; k < j; ++k) s -= row[k] * other[k];
                if (i == j) {
                    if (!(s > 0.0) || !std::isfinite(s)) return false;
                    row[j] = std::sqrt(s);
                } else {
                    row[j] = s / other[j];
                    rhs[i] -= row[j] * rhs[j];
                }
            }
            rhs[i] /= row[i];
        }
        for (int i = n - 1; i >= 0; --i) {
            for (int j = i + 1; j < n; ++j) rhs[i] -= a[j * n + i] * rhs[j];
            rhs[i] /= a[i * n + i];
            if (!std::isfinite(rhs[i])) return false;
        }
        return true;
    }

    // Start by pinning all violations together. Once we have a feasible
    // point and release a bound, the same rule can cycle. Instead walk
    // towards the free minimizer and stop at the first blocking bound.
    // Only that coordinate leaves the free set. The others can change
    // direction after the next solve.
    bool pin_bounds(std::vector<int>& free, const Vector& lower, const Vector& rhs,
                    Vector& point, Vector& step) const {
        const int n = static_cast<int>(free.size());
        if (point.empty()) {
            int kept = 0;
            for (int r = 0; r < n; ++r) {
                const int i = index[free[r]];
                if (rhs[r] < lower[i]) step[i] = lower[i];
                else free[kept++] = free[r];
            }
            free.resize(static_cast<size_t>(kept));
            return kept < n;
        }

        double fraction = 1;
        int hit = -1;
        for (int r = 0; r < n; ++r) {
            const int j = free[r];
            const double limit = lower[index[j]];
            if (rhs[r] >= limit) continue;
            const double f = (point[j] - limit) / (point[j] - rhs[r]);
            if (hit < 0 || f < fraction) {
                fraction = f;
                hit = r;
            }
        }
        if (hit < 0) return false;
        for (int r = 0; r < n; ++r) {
            const int j = free[r];
            // Protect simultaneous hits from rounding below the bound.
            point[j] = std::max(lower[index[j]], (1 - fraction) * point[j] + fraction * rhs[r]);
        }
        const int j = free[hit];
        point[j] = step[index[j]] = lower[index[j]];
        free.erase(free.begin() + hit);
        return true;
    }

    // Minimize the damped model on a face. Add violated bounds and
    // release any that were pinned too early. A bound is optimal only
    // when its one-sided derivative has the right sign in the new fit.
    bool direction(const Vector& x, const Vector& g, const std::vector<bool>& allowed,
                   const Vector& lower, double damping, Vector& step) const {
        std::vector<int> free;
        Vector penalty(size());
        for (int j = 0; j < size(); ++j) {
            const int i = index[j];
            step[i] = 0;
            if (allowed[i] && (x[i] > 0 || g[i] > 0)) free.push_back(j);
            penalty[j] = damping * std::max(at(j, j), 1.0 / std::max(x[i], 1.0));
        }
        if (free.empty()) return true;
        // step holds only the pinned displacements during each solve.
        // point keeps the last feasible displacement of the whole block.
        Vector a, rhs, point;
        for (int pivot = 0; pivot <= 3 * size(); ++pivot) {
            const int n = static_cast<int>(free.size());
            a.resize(static_cast<size_t>(n * n));
            rhs.resize(free.size());
            for (int r = 0; r < n; ++r) {
                const int j = free[r], i = index[j];
                rhs[r] = g[i];
                for (int k = 0; k < size(); ++k)
                    if (step[index[k]] != 0.0) rhs[r] -= at(j, k) * step[index[k]];
                for (int c = 0; c <= r; ++c) a[r * n + c] = at(j, free[c]);
                a[r * n + r] += penalty[j];
            }
            if (!solve(a, rhs)) return false;
            if (pin_bounds(free, lower, rhs, point, step)) continue;
            point.resize(size());
            std::vector<bool> active(size(), true);
            for (int j = 0; j < size(); ++j) point[j] = step[index[j]];
            for (int r = 0; r < n; ++r) {
                active[free[r]] = false;
                point[free[r]] = rhs[r];
            }
            int release = -1;
            double worst = 1e-12;
            for (int j = 0; j < size(); ++j) {
                if (!active[j] || !allowed[index[j]]) continue;
                double slope = g[index[j]] - penalty[j] * point[j];
                for (int k = 0; k < size(); ++k) slope -= at(j, k) * point[k];
                if (slope > worst) {
                    worst = slope;
                    release = j;
                }
            }
            if (release < 0) {
                for (int j = 0; j < size(); ++j) step[index[j]] = point[j];
                return true;
            }
            step[index[release]] = 0.0;
            free.push_back(release);
        }
        return false;
    }
};

// Keep strongly coupled transcripts together. A wide locus uses a
// sequence of small Cholesky solves. Interactions across blocks are
// exchanged in each sweep, including the common gDNA term. The RNA
// prior has a rank-one Hessian, so only its total step is exchanged.
class Curvature {
    struct Link {
        int other;
        double value;
    };
    std::vector<Block> blocks_;
    std::optional<SparseStep> joint_;
    std::vector<std::pair<int, int>> neighbors_;
    std::vector<const EmEquivClass*> ordered_;
    std::vector<int> block_, local_;
    std::vector<std::vector<Link>> links_;
    size_t budget_ = 0;
    double pooled_ = 0;
    std::vector<int> columns_;
    Vector gram_, values_;

    void add(int i, int j, double value) {
        if (joint_) joint_->add(i, j, value);
        if (block_[i] == block_[j]) {
            auto& b = blocks_[block_[i]];
            b.h[local_[i] * b.size() + local_[j]] += value;
        } else if (budget_ && value != 0.0) {
            links_[i].push_back({j, value});
            links_[j].push_back({i, value});
            --budget_;
        }
    }

    // Fold all rows with the same support into one small Gram matrix.
    void accumulate(const EmEquivClass& ec, const Vector& q, const Vector& inv) {
        const int n = static_cast<int>(columns_.size());
        if (n == 0) return;
        gram_.assign(static_cast<size_t>(n * n), 0);
        values_.resize(n);
        const double* row = q.data();
        for (size_t u = 0; u < inv.size(); ++u) {
            for (int j = 0; j < n; ++j) values_[j] = row[columns_[j]] * inv[u];
            for (int j = 0; j < n; ++j) {
                double* dest = gram_.data() + j * n;
                const double factor = values_[j] * ec.row_units[u];
                for (int i = 0; i <= j; ++i) dest[i] += factor * values_[i];
            }
            row += ec.k;
        }
        for (int j = 0; j < n; ++j)
            for (int i = 0; i <= j; ++i)
                add(ec.comp_idx[columns_[j]], ec.comp_idx[columns_[i]], gram_[j * n + i]);
    }

public:
    Curvature(const std::vector<EmEquivClass>& rows, int n)
        : block_(n), local_(n), links_(n) {
        if (n <= BLOCK_WIDTH) return;
        std::vector<std::pair<double, size_t>> order;
        order.reserve(rows.size());
        for (size_t i = 0; i < rows.size(); ++i) {
            const auto& counts = rows[i].row_units;
            order.emplace_back(-std::accumulate(counts.begin(), counts.end(), 0.0), i);
        }
        std::sort(order.begin(), order.end());
        for (const auto& item : order) ordered_.push_back(&rows[item.second]);
    }

    // A wide class can list hundreds of candidates even though each
    // individual row has only two plausible explanations. Give those
    // co-occurrences priority when partitioning the Newton system.
    // Keep just a spanning forest (at most n-1 links), never a dense
    // graph. The full likelihood, gradient and bound still use all terms.
    void prefer_neighbors(const std::vector<Matrix>& matrices, int dna) {
        if (dna <= BLOCK_WIDTH) return;
        UnionFind seen(dna);
        for (const auto& m : matrices) {
            const int k = m.width - (m.width > 0 && m.ec.comp_idx[m.width - 1] == dna);
            if (k <= BLOCK_WIDTH) continue;
            const double* row = m.q.data();
            for (size_t u = 0; u < m.inv.size(); ++u, row += m.ec.k) {
                const double total = std::accumulate(row, row + k, 0.0);
                if (!(total > 0)) continue;
                // At most one block's worth of candidates can each
                // contribute at least 1/BLOCK_WIDTH of the RNA score.
                int first = -1;
                for (int j = 0; j < k; ++j) {
                    if (row[j] * BLOCK_WIDTH < total) continue;
                    const int i = m.ec.comp_idx[j];
                    if (first < 0) {
                        first = i;
                    } else if (seen.find(first) != seen.find(i)) {
                        neighbors_.emplace_back(first, i);
                        seen.unite(first, i);
                    }
                }
            }
        }
    }

    // Repartition after each change in active support, allowing an
    // entire gene to use one block as inactive isoforms fall away.
    void reset(const std::vector<bool>& free, const Vector& motion) {
        blocks_.clear();
        pooled_ = 0;
        budget_ = block_.size() * 256;
        for (auto& v : links_) v.clear();
        const int n = static_cast<int>(block_.size());
        UnionFind sets(n);
        if (std::count(free.begin(), free.end(), true) <= BLOCK_WIDTH) {
            for (int i = 1; i < n; ++i) sets.unite(0, i);
        } else {
            std::vector<int> sizes(n, 1);
            // A nearly flat direction can span many classes. Include
            // the highest remaining rate changes in one common solve.
            // Only this block can grow to 256 entries (512 KiB). The
            // per-block width elsewhere stays at 64 (32 KiB).
            if (!motion.empty()) {
                std::vector<int> moving;
                for (int i = 0; i < n; ++i)
                    if (free[i] && motion[i] > 0) moving.push_back(i);
                const size_t keep = std::min<size_t>(4 * BLOCK_WIDTH, moving.size());
                std::partial_sort(moving.begin(), moving.begin() + keep, moving.end(), [&](int i, int j) {
                    return motion[i] != motion[j] ? motion[i] > motion[j] : i < j;
                });
                for (size_t i = 1; i < keep; ++i) sets.unite(moving.front(), moving[i]);
                if (keep) sizes[sets.find(moving.front())] = static_cast<int>(keep);
            }
            const auto merge = [&](int a, int b) {
                if (a < 0 || sizes[a] + sizes[b] > BLOCK_WIDTH) return b;
                if (a == b) return a;
                const int total = sizes[a] + sizes[b];
                sets.unite(a, b);
                const int root = sets.find(a);
                sizes[root] = total;
                return root;
            };
            for (const auto& [a, b] : neighbors_)
                if (free[a] && free[b]) merge(sets.find(a), sets.find(b));
            for (const auto* ec : ordered_) {
                int a = -1;
                for (int i : ec->comp_idx)
                    if (i < n - 1 && free[i]) a = merge(a, sets.find(i));
            }
        }
        std::vector<int> label(n, -1);
        for (int i = 0; i < n; ++i) {
            if (!free[i]) continue;
            int& id = label[sets.find(i)];
            if (id < 0) {
                id = static_cast<int>(blocks_.size());
                blocks_.emplace_back();
            }
            block_[i] = id;
            local_[i] = blocks_[id].size();
            blocks_[id].index.push_back(i);
        }
        for (auto& b : blocks_) b.h.resize(b.index.size() * b.index.size());
        // Keep the pooled term separate so even a very large prior
        // cannot round a small data contribution out of the graph.
        joint_.reset();
        if (!motion.empty() && blocks_.size() > 1 && SparseStep::eligible(block_.size(), ordered_))
            joint_.emplace(block_.size());
    }
    void diagonal(int i, double value) { add(i, i, value); }
    void pooled_rna(double value, int gdna) {
        pooled_ = value;
        for (auto& b : blocks_) {
            for (int i = 0; i < b.size() && b.index[i] < gdna; ++i)
                for (int j = 0; j <= i; ++j) b.h[i * b.size() + j] += value;
        }
    }
    void add_rows(const EmEquivClass& ec, int width, const Vector& q, const Vector& inv,
                  const std::vector<bool>& free) {
        // A single class can be arbitrarily wide. Preserve each within-
        // block matrix in full even when cross terms would exceed budget.
        columns_.clear();
        for (int j = 0; j < width; ++j) {
            if (free[ec.comp_idx[j]]) columns_.push_back(j);
        }
        if (columns_.size() <= 2 * BLOCK_WIDTH) {
            accumulate(ec, q, inv);
            return;
        }
        std::vector<int> active = columns_;
        std::stable_sort(active.begin(), active.end(), [&](int i, int j) {
            return block_[ec.comp_idx[i]] < block_[ec.comp_idx[j]];
        });
        columns_.clear();
        for (int j : active) {
            if (!columns_.empty() && block_[ec.comp_idx[columns_.back()]] != block_[ec.comp_idx[j]]) {
                accumulate(ec, q, inv);
                columns_.clear();
            }
            columns_.push_back(j);
        }
        accumulate(ec, q, inv);
    }
    bool joint_direction(const Vector& g, const std::vector<bool>& free, const Vector& lower, Vector& step) const {
        return joint_ && joint_->direction(pooled_, g, free, lower, step);
    }

    bool direction(const Vector& x, const Vector& g, const std::vector<bool>& free,
                   const Vector& lower, double damping, double radial, Vector& step) const {
        std::fill(step.begin(), step.end(), 0);
        Vector residual(g), previous(step);
        const int gdna = static_cast<int>(block_.size()) - 1;
        double rna = 0;
        for (int sweep = 0; sweep < 5; ++sweep) {
            // The common price 1 + P/M falls when the total rate
            // increases. Lag this rank-one correction by one sweep
            // to preserve a positive block factorization.
            const double shift = std::isfinite(radial) ? radial * (rna + step[gdna]) : 0;
            previous = step;
            for (const auto& b : blocks_) {
                for (int i : b.index) if (i < gdna) rna -= step[i];
                for (int i : b.index) {
                    double total = i < gdna ? pooled_ * rna : 0;
                    for (const auto& edge : links_[i]) total += edge.value * step[edge.other];
                    residual[i] = (g[i] - total) + shift;
                }
                // Retry an ill-conditioned block before damping
                // all the other blocks in the locus.
                if (!b.direction(x, residual, free, lower, damping, step)) {
                    constexpr double retry = 0.01;
                    if (damping >= retry || !b.direction(x, residual, free, lower, retry, step)) return false;
                }
                for (int i : b.index) if (i < gdna) rna += step[i];
            }
            if (blocks_.size() == 1) break;
            double change = 0;
            for (int i = 0; i <= gdna; ++i) change = std::max(change, std::abs(previous[i] - step[i]));
            if (sweep > 0 && change <= 1e-10) break;
        }
        return true;
    }
};

}  // namespace rigel::map_fit
