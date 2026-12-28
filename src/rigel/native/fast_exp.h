// fast_exp.h — exp() for the hot loops that exponentiate a max-shifted log row (the EM's E-step, the calibration sweep's
// cubes and blurs), of one double or of several side by side (`lanes.h`).
//
// Every call site passes a number <= 0 (log-sum-exp normalization subtracts the row's max) or -inf, and needs only
// moderate accuracy (the results are normalized or summed; ~25 ULP is fine). Inputs below EXP_CUTOFF return 0.0
// (std::exp there is below 3.3e-308), and NaN propagates.
//
// Algorithm: Cody-Waite range reduction + degree-11 Horner polynomial
//   x = n*ln2 + r,  |r| <= ln2/2 ≈ 0.347
//   exp(r) evaluated via Horner chain with Taylor coefficients (1/k!), k = 0..11
//   Result times 2^n, whose bits are those of 1.0 with n added to the exponent
// Max truncation error: r^12/12! ≈ 5.7e-15 (~25 ULPs).
//
// References:
//   - Cody & Waite, "Software Manual for the Elementary Functions", 1980
//   - Cephes Mathematical Library (Stephen Moshier), public domain
#pragma once

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iterator>

#include "lanes.h"

namespace rigel {

namespace detail {

// Range reduction: x = n*ln2 + r
// Split ln2 into high + low parts for precision (Cody-Waite)
inline constexpr double EXP_LOG2E  =  1.4426950408889634074;   // 1/ln2
inline constexpr double EXP_LN2_HI =  6.93147180369123816490e-01;
inline constexpr double EXP_LN2_LO =  1.90821492927058500170e-10;

// Early-zero cutoff: inputs below it return 0.0, where std::exp is below exp(-708) ≈ 3.3e-308. A power
// 2^n made from its exponent bits is never subnormal, and exp(x) is subnormal (or zero) below x ≈ -708.4.
inline constexpr double EXP_CUTOFF = -708.0;
// 1.5 * 2^52: a double of this size has no bit left for a fraction, so adding it rounds a number to an integer, ties to
// even, and leaves that integer in the sum's low bits.
inline constexpr double EXP_ROUND_BIAS = 0x1.8p52;

// 1/k! for k = 11 down to 0, in the order Horner's rule takes them.
inline constexpr double EXP_TAYLOR[] = {1.0 / 39916800, 1.0 / 3628800, 1.0 / 362880, 1.0 / 40320, 1.0 / 5040, 1.0 / 720,
                                        1.0 / 120,      1.0 / 24,      1.0 / 6,      1.0 / 2,     1.0,        1.0};

// The bits of a double, or of each of several.
template <class V>
struct BitsOf {
    typedef uint64_t type __attribute__((vector_size(sizeof(V))));
};
template <>
struct BitsOf<double> {
    typedef uint64_t type;
};
template <class To, class From>
RIGEL_IN_LANES To same_bits(From from) {
    To to;
    static_assert(sizeof to == sizeof from);
    std::memcpy(&to, &from, sizeof to);
    return to;
}

}  // namespace detail

template <class V>
RIGEL_IN_LANES V fast_exp(V x) {
    using namespace detail;
    using Bits = typename BitsOf<V>::type;
    const V zero = {};
    const auto below = x < EXP_CUTOFF;  // false for NaN
    const V held = below ? zero : x;
    const V shifted = held * EXP_LOG2E + EXP_ROUND_BIAS;  // holds n in its low bits
    const V n = shifted - EXP_ROUND_BIAS;
    const V r = held - n * EXP_LN2_HI - n * EXP_LN2_LO;
    V p = zero + EXP_TAYLOR[0];
    for (size_t k = 1; k < std::size(EXP_TAYLOR); ++k) p = p * r + EXP_TAYLOR[k];
    const V power = same_bits<V>(same_bits<Bits>(zero + 1.0) + (same_bits<Bits>(shifted) << 52));
    return below ? zero : p * power;
}

// x[i] <- exp(x[i]) for every x[i] <= 0 (or -inf).
inline void exp_row(double* x, size_t n) {
    size_t i = 0;
    for (; i + LANES <= n; i += LANES) store(x + i, fast_exp(load(x + i)));
    for (; i < n; ++i) x[i] = fast_exp(x[i]);
}

}  // namespace rigel
