// fast_exp.h — Vectorized exp() for the hot loops that exponentiate a max-shifted log row (the EM's E-step, the
// calibration sweep's cubes and blurs)
//
// Every call site passes a number <= 0 (log-sum-exp normalization subtracts the row's max) or -inf, and needs only
// moderate accuracy (the results are normalized or summed; ~25 ULP is fine). Every double is handled: inputs below
// EXP_CUTOFF return 0.0 (std::exp there is below 3.3e-308), inputs above EXP_MAX return +inf, and NaN propagates.
// Variants: scalar and NEON (2-wide, on AArch64). The E-step kernel skips a whole vector block when every lane is
// below EXP_CUTOFF.
//
// Algorithm: Cody-Waite range reduction + degree-11 Horner polynomial (FMA)
//   x = n*ln2 + r,  |r| <= ln2/2
//   exp(r) evaluated via Horner chain with Taylor coefficients (1/k!)
//   Result scaled by 2^n via IEEE-754 exponent bit manipulation
//
// Coefficients: Taylor series 1/k! for k=2..11 on |r| < ln2/2 ≈ 0.347.
// Max truncation error: r^12/12! ≈ 5.7e-15 (~25 ULPs).
//
// References:
//   - Cody & Waite, "Software Manual for the Elementary Functions", 1980
//   - Cephes Mathematical Library (Stephen Moshier), public domain

#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>  // memcpy for type-punning
#include <limits>

#if defined(__ARM_NEON) || defined(__ARM_NEON__)
#define RIGEL_HAS_NEON 1
#include <arm_neon.h>
#else
#define RIGEL_HAS_NEON 0
#endif

namespace rigel {

// ================================================================
// Constants
// ================================================================

namespace detail {

// Range reduction: x = n*ln2 + r
// Split ln2 into high + low parts for precision (Cody-Waite)
inline constexpr double EXP_LOG2E  =  1.4426950408889634074;   // 1/ln2
inline constexpr double EXP_LN2_HI =  6.93147180369123816490e-01;
inline constexpr double EXP_LN2_LO =  1.90821492927058500170e-10;

// Early-zero cutoff: inputs below it return 0.0, where std::exp is below exp(-708) ≈ 3.3e-308. The
// exponent-bit scaling cannot produce a subnormal, and exp(x) is subnormal (or zero) below x ≈ -708.4.
inline constexpr double EXP_CUTOFF = -708.0;
// Upper finite guard: for x <= 709.0, n = round_even(x / ln2) <= 1023, so exponent-bit scaling stays strictly
// below the IEEE-754 exponent ceiling (2047) regardless of r's sign; inputs above it return +inf.
inline constexpr double EXP_MAX = 709.0;
// 1.5 * 2^52: IEEE-754 double rounding bias whose ULP is 1.0 across [-2^51, 2^51), yielding ties-to-even rounding
// without a libm call and matching NEON vrndnq_f64.
inline constexpr double EXP_ROUND_BIAS = 0x1.8p52;

// Horner polynomial coefficients: c_k = 1/k! for k = 2..11
inline constexpr double C2  = 0.5;                        // 1/2!
inline constexpr double C3  = 1.6666666666666666e-01;     // 1/3!
inline constexpr double C4  = 4.1666666666666664e-02;     // 1/4!
inline constexpr double C5  = 8.3333333333333332e-03;     // 1/5!
inline constexpr double C6  = 1.3888888888888889e-03;     // 1/6!
inline constexpr double C7  = 1.9841269841269841e-04;     // 1/7!
inline constexpr double C8  = 2.4801587301587302e-05;     // 1/8!
inline constexpr double C9  = 2.7557319223985893e-06;     // 1/9!
inline constexpr double C10 = 2.7557319223985888e-07;     // 1/10!
inline constexpr double C11 = 2.5052108385441720e-08;     // 1/11!

} // namespace detail

// ================================================================
// Scalar fast_exp — works on all architectures
// ================================================================

inline double fast_exp_scalar(double x) {
    if (std::isnan(x)) return x;
    if (x < detail::EXP_CUTOFF) return 0.0;
    if (x > detail::EXP_MAX) return std::numeric_limits<double>::infinity();

#if RIGEL_HAS_NEON
    const double n = std::nearbyint(x * detail::EXP_LOG2E);   // ties-to-even, matching vrndnq_f64
#else
    // Ties-to-even without a libm call on SSE2: adding and subtracting 1.5 * 2^52 rounds |t| <= 1023 to the
    // nearest integer with ties-to-even, matching NEON vrndnq_f64 and the E-step's lane kernel.
    const double t = x * detail::EXP_LOG2E;
    const double n = (t + detail::EXP_ROUND_BIAS) - detail::EXP_ROUND_BIAS;
#endif
    double r = x - n * detail::EXP_LN2_HI - n * detail::EXP_LN2_LO;

    // Horner evaluation of exp(r) = 1 + r*(1 + r*(C2 + ...))
    double p = detail::C11;
    p = p * r + detail::C10;
    p = p * r + detail::C9;
    p = p * r + detail::C8;
    p = p * r + detail::C7;
    p = p * r + detail::C6;
    p = p * r + detail::C5;
    p = p * r + detail::C4;
    p = p * r + detail::C3;
    p = p * r + detail::C2;
    p = p * r + 1.0;
    p = p * r + 1.0;

    // Scale by 2^n via IEEE-754 exponent bit manipulation
    uint64_t bits;
    std::memcpy(&bits, &p, sizeof(bits));
    bits += static_cast<uint64_t>(static_cast<int64_t>(n)) << 52;
    std::memcpy(&p, &bits, sizeof(p));
    return p;
}

// ================================================================
// NEON 2-wide fast_exp (ARM64)
// ================================================================

#if RIGEL_HAS_NEON

inline float64x2_t fast_exp_neon(float64x2_t x) {
    const float64x2_t log2e  = vdupq_n_f64(detail::EXP_LOG2E);
    const float64x2_t ln2_hi = vdupq_n_f64(detail::EXP_LN2_HI);
    const float64x2_t ln2_lo = vdupq_n_f64(detail::EXP_LN2_LO);
    const float64x2_t cutoff = vdupq_n_f64(detail::EXP_CUTOFF);
    const float64x2_t max_x  = vdupq_n_f64(detail::EXP_MAX);
    const float64x2_t pos_inf = vdupq_n_f64(std::numeric_limits<double>::infinity());

    // Constant hoisting for Horner polynomial
    const float64x2_t c10 = vdupq_n_f64(detail::C10);
    const float64x2_t c9  = vdupq_n_f64(detail::C9);
    const float64x2_t c8  = vdupq_n_f64(detail::C8);
    const float64x2_t c7  = vdupq_n_f64(detail::C7);
    const float64x2_t c6  = vdupq_n_f64(detail::C6);
    const float64x2_t c5  = vdupq_n_f64(detail::C5);
    const float64x2_t c4  = vdupq_n_f64(detail::C4);
    const float64x2_t c3  = vdupq_n_f64(detail::C3);
    const float64x2_t c2  = vdupq_n_f64(detail::C2);
    const float64x2_t c1  = vdupq_n_f64(1.0);

    // Domain masks: out-of-range and NaN lanes are evaluated at 0.0 so integer scaling never sees inf/NaN
    const uint64x2_t uf_mask = vcltq_f64(x, cutoff);
    const uint64x2_t of_mask = vcgtq_f64(x, max_x);
    const uint64x2_t in_range = vandq_u64(vcgeq_f64(x, cutoff), vcleq_f64(x, max_x));
    const float64x2_t xc = vbslq_f64(in_range, x, vdupq_n_f64(0.0));

    // Range reduction
    float64x2_t n = vrndnq_f64(vmulq_f64(xc, log2e));
    float64x2_t r = vfmsq_f64(xc, n, ln2_hi);
    r = vfmsq_f64(r, n, ln2_lo);

    // Horner polynomial evaluation (FMA chain)
    float64x2_t p = vdupq_n_f64(detail::C11);
    p = vfmaq_f64(c10, p, r);
    p = vfmaq_f64(c9,  p, r);
    p = vfmaq_f64(c8,  p, r);
    p = vfmaq_f64(c7,  p, r);
    p = vfmaq_f64(c6,  p, r);
    p = vfmaq_f64(c5,  p, r);
    p = vfmaq_f64(c4,  p, r);
    p = vfmaq_f64(c3,  p, r);
    p = vfmaq_f64(c2,  p, r);
    p = vfmaq_f64(c1,  p, r);
    p = vfmaq_f64(c1,  p, r);

    // Scale by 2^n (unsigned shift avoids signed-left-shift UB)
    int64x2_t ni = vcvtnq_s64_f64(n);
    uint64x2_t nu = vreinterpretq_u64_s64(ni);
    nu = vshlq_n_u64(nu, 52);
    int64x2_t p_bits = vreinterpretq_s64_f64(p);
    p_bits = vaddq_s64(p_bits, vreinterpretq_s64_u64(nu));
    p = vreinterpretq_f64_s64(p_bits);

    // Restore NaN lanes (neither in_range, of_mask, nor uf_mask), +inf above EXP_MAX, and 0.0 below EXP_CUTOFF
    p = vbslq_f64(in_range, p, x);
    p = vbslq_f64(of_mask, pos_inf, p);
    p = vreinterpretq_f64_u64(
        vbicq_u64(vreinterpretq_u64_f64(p), uf_mask));

    return p;
}

#endif // RIGEL_HAS_NEON

// x[i] <- exp(x[i]) for every x[i] <= 0 (or -inf): the NEON lanes, then the scalar tail.
inline void fast_exp_inplace(double* x, std::size_t n) {
    std::size_t i = 0;
#if RIGEL_HAS_NEON
    for (; i + 2 <= n; i += 2) vst1q_f64(x + i, fast_exp_neon(vld1q_f64(x + i)));
#endif
    for (; i < n; ++i) x[i] = fast_exp_scalar(x[i]);
}

} // namespace rigel
