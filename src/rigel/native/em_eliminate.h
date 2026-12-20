// em_eliminate.h — joint Newton directions on sparse transcript graphs.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include "em_matrix.h"

namespace rigel::map_fit {

// Sparse elimination of the log-term curvature. A chain of weak links can
// take many block sweeps to transmit information to a distant component.
// Eliminate low-degree variables first to limit the connections that
// must be added between their neighbors. The block solver remains
// available if a dense core would exceed the per-locus work budget.
class SparseStep {
    static constexpr size_t EDGES_PER_RATE = 4;
    static constexpr size_t WORK_PER_RATE = 256;

    struct Row {
        double diagonal = 0;
        double coupling = 0;  // coefficient of the pooled RNA term
        std::map<int, double> edges;
    };
    std::vector<Row> system_;

    // Solve on one face, with previously fixed coordinates set to their
    // lower bound. Store the outgoing edges for back substitution.
    bool solve(double pooled, const Vector& g, const std::vector<bool>& fixed, Vector& step) const {
        auto rows = system_;
        Vector rhs = g;
        // The pooled RNA term adds u u' to H. Solve [H u; u' -1] with
        // the auxiliary variable last. This keeps a single dense column
        // in place of edges between all pairs of RNA rates.
        const double u = std::sqrt(pooled);
        for (size_t i = 0; i + 1 < rows.size(); ++i) rows[i].coupling = u;
        double diagonal = -1, residual = 0;
        std::vector<int> order;
        for (int i = 0; i < static_cast<int>(rows.size()); ++i) {
            if (!fixed[i]) continue;
            residual -= rows[i].coupling * step[i];
            for (auto [j, value] : rows[i].edges) {
                rows[j].edges.erase(i);
                rhs[j] -= value * step[i];
            }
        }

        // Minimum degree, then index. Charge d² for a degree-d pivot,
        // which adds at most d(d-1)/2 edges. Both work and storage for
        // the elimination are bounded, with O(log n) per map operation.
        std::set<std::pair<size_t, int>> ready;
        for (int i = 0; i < static_cast<int>(rows.size()); ++i)
            if (!fixed[i]) ready.emplace(rows[i].edges.size(), i);
        size_t work = rows.size() * WORK_PER_RATE;
        while (!ready.empty()) {
            const auto [degree, i] = *ready.begin();
            if (degree && degree > work / degree) return false;
            work -= degree * degree;
            ready.erase(ready.begin());
            const auto& row = rows[i];
            if (!(row.diagonal > 0) || !std::isfinite(row.diagonal)) return false;
            order.push_back(i);
            const double scale = row.coupling / row.diagonal;
            diagonal -= scale * row.coupling;
            residual -= scale * rhs[i];
            for (const auto& edge : row.edges)
                ready.erase({rows[edge.first].edges.size(), edge.first});
            for (auto [j, coefficient] : row.edges) {
                auto& next = rows[j];
                const double weight = coefficient / row.diagonal;
                next.edges.erase(i);
                rhs[j] -= weight * rhs[i];
                next.diagonal -= weight * coefficient;
                next.coupling -= weight * row.coupling;
                for (auto [k, value] : row.edges) {
                    if (k >= j) break;
                    const double change = weight * value;
                    next.edges[k] -= change;
                    rows[k].edges[j] -= change;
                }
            }
            for (const auto& edge : row.edges)
                ready.emplace(rows[edge.first].edges.size(), edge.first);
        }

        const double correction = residual / diagonal;
        if (!std::isfinite(correction) || !std::isfinite(diagonal)) return false;
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            const int i = *it;
            const auto& row = rows[i];
            for (auto [j, value] : row.edges) rhs[i] -= value * step[j];
            step[i] = (rhs[i] - correction * row.coupling) / row.diagonal;
            if (!std::isfinite(step[i])) return false;
        }
        return true;
    }

public:
    explicit SparseStep(size_t n) : system_(n) {}

    // Reject dense input before allocating any graph. Repeated edges
    // across classes and inactive columns only make this conservative.
    static bool eligible(size_t n, const std::vector<const EmEquivClass*>& rows) {
        size_t available = EDGES_PER_RATE * n;
        for (const auto* ec : rows) {
            const size_t k = ec->comp_idx.size();
            if (k > EDGES_PER_RATE + 1) return false;
            const size_t edges = k * (k - 1) / 2;
            if (edges > available) return false;
            available -= edges;
        }
        return true;
    }

    void add(int i, int j, double value) {
        if (i == j) {
            // Protect near-singular pivots at the scale of the diagonal.
            system_[i].diagonal += value * (1 + 8 * std::numeric_limits<double>::epsilon());
        } else if (value != 0) {
            system_[i].edges[j] += value;
            system_[j].edges[i] += value;
        }
    }

    // Re-solving with violations pinned preserves the other edge sums
    // better than clipping a long alternating direction component by
    // component. This only proposes a step for the full line search.
    bool direction(double pooled, const Vector& g, const std::vector<bool>& free, const Vector& lower,
                   Vector& step) const {
        std::vector<bool> fixed(free.size());
        for (size_t i = 0; i < free.size(); ++i) fixed[i] = !free[i];
        std::fill(step.begin(), step.end(), 0.0);
        for (int pass = 0; pass < 2; ++pass) {
            if (!solve(pooled, g, fixed, step)) return false;
            bool changed = false;
            for (size_t i = 0; i < free.size(); ++i) {
                if (step[i] >= lower[i]) continue;
                step[i] = lower[i];
                fixed[i] = true;
                changed = true;
            }
            if (!changed) break;
        }
        return true;
    }
};

}  // namespace rigel::map_fit
