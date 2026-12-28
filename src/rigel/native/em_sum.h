// em_sum.h — Kahan summation for fixed-order EM reductions.
#pragma once

#include "lanes.h"

namespace rigel {

// A correction can live beside an existing output array. Recover the
// rounding error in the next term without keeping a copy of every row.
template <class V>
RIGEL_IN_LANES void compensated_add(V& sum, V& error, V term) {
    const V y = term - error;
    const V next = sum + y;
    error = (next - sum) - y;
    sum = next;
}

struct CompensatedSum {
    double value = 0, error = 0;
    void add(double term) { compensated_add(value, error, term); }
};

}  // namespace rigel
