// em_matrix.h — fixed-order evaluation of scaled Poisson likelihood rows.
#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <vector>

#include "em_estep.h"
#include "em_gap.h"

namespace rigel::map_fit {

using Vector = std::vector<double>;

struct Sum {
    double value = 0, error = 0;
    void add(double term) {
        const double y = term - error;
        const double next = value + y;
        error = (next - value) - y;
        value = next;
    }
};

// Rates on a fused locus range from sub-fragment changes to millions
// of fragments. Their sum enters both the objective and its upper bound.
inline double rate_sum(const Vector& rates, int size) {
    Sum total;
    for (int i = 0; i < size; ++i) total.add(rates[i]);
    return total.value;
}

// A matrix owns all contributions from one equivalence class. One worker
// evaluates it end to end. Only the calling thread merges contributions,
// in class order, regardless of how many workers are available.
struct Matrix {
    const EmEquivClass& ec;
    const int width;         // excluding any final fixed background term
    Vector q;                // exp(log-likelihood - log yield - row maximum)
    Vector inv;              // inverse likelihood at the current rates
    std::vector<Sum> slope;  // derivative of the data terms only
    Sum value, background, tail;
    bool truncated = false;

    Matrix(const EmEquivClass& rows, int ig)
        : ec(rows), width(rows.k - (rows.comp_idx.back() == ig)),
          q(rows.ll_flat.size()), inv(rows.row_units.size()), slope(width) {}

    // x includes a single fixed coordinate, equal to one, for the
    // background. Its contribution is part of the global upper bound.
    void evaluate(const Vector& x, bool remember) {
        const int* ids = ec.comp_idx.data();
        const int k = ec.k;
        const double* row = q.data();
        value = background = tail = {};
        std::fill(slope.begin(), slope.end(), Sum{});
        for (size_t u = 0; u < inv.size(); ++u) {
            double z = 0;
            for (int j = 0; j < k; ++j) z += row[j] * x[ids[j]];
            if (!(z > 0) || !std::isfinite(z) || !std::isfinite(1.0 / z)) {
                value.value = -INF;
                return;
            }
            const double w = ec.row_units[u];
            value.add(w * std::log(z));
            const double recip = 1.0 / z;
            if (remember) inv[u] = recip;
            if (truncated) tail.add(w * (1e-300 * recip));
            if (width < k) background.add(w * (row[width] * recip));
            for (int j = 0; j < width; ++j) slope[j].add(w * (row[j] * recip));
            row += k;
        }
    }

    // Use the inverse likelihood saved by evaluate. The relative change
    // stays informative even when the two absolute log likelihoods round
    // to the same double. The caller combines it with the prior change.
    void change(const Vector& step, double fraction) {
        const int* ids = ec.comp_idx.data();
        const double* row = q.data();
        value = {};
        for (size_t u = 0; u < inv.size(); ++u) {
            double delta = 0;
            for (int j = 0; j < width; ++j) delta += row[j] * step[ids[j]];
            const double ratio = fraction * delta * inv[u];
            // Stay away from the singular face of any row. Even
            // when the total objective improves, rounding a tiny
            // remaining likelihood to zero can make the next step
            // infeasible. A halved step retains at least half the row.
            if (!(ratio > -0.99)) {
                value.value = -INF;
                return;
            }
            value.add(ec.row_units[u] * std::log1p(ratio));
            row += ec.k;
        }
    }
};

// Small loci are already parallel across loci. Only a large locus can
// use the outer pool here. No task waits for a reduction by another task.
template <class Fn>
void for_matrices(std::vector<Matrix>& matrices, ThreadPool* pool, Fn&& fn) {
    if (pool == nullptr || matrices.size() <= 1) {
        for (auto& m : matrices) fn(m);
        return;
    }
    std::atomic<size_t> cursor{0};
    pool->run_parallel([&](int) {
        constexpr size_t chunk = 8;
        for (;;) {
            const size_t begin = cursor.fetch_add(chunk, std::memory_order_relaxed);
            if (begin >= matrices.size()) break;
            const size_t end = std::min(matrices.size(), begin + chunk);
            for (size_t i = begin; i < end; ++i) fn(matrices[i]);
        }
    });
}

}  // namespace rigel::map_fit
