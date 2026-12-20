// em_sum.h — Kahan summation for fixed-order EM reductions.
#pragma once

namespace rigel {

// A correction can live beside an existing output array. Recover the
// rounding error in the next term without keeping a copy of every row.
inline void compensated_add(double& sum, double& error, double term) {
    const double y = term - error;
    const double next = sum + y;
    error = (next - sum) - y;
    sum = next;
}

struct CompensatedSum {
    double value = 0, error = 0;
    void add(double term) { compensated_add(value, error, term); }
};

}  // namespace rigel
