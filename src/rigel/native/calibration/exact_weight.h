// exact_weight.h — order-independent sums of nonnegative scanner deposits.
#pragma once

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace rigel::accumulator {

// Length L fits a positive int32. Each nonzero weight is 1/(L-1) or
// slice_length/(k*L), k in {1,2}, so lies in [2^-32,1]. Every binary64
// in this interval is an integer multiple of 2^-84. Two 64-bit limbs
// therefore add the original operands exactly, with 44 integer bits.
class ExactWeight {
    static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
    std::uint64_t hi_ = 0;
    std::uint64_t lo_ = 0;

public:
    void add(double weight) {
        if (weight == 0.0) return;
        if (!(weight >= 0x1p-32 && weight <= 1.0))
            throw std::domain_error("calibration weight outside [2^-32,1]");

        // The scale and subtraction are exact. The fractional part is
        // strictly below one, so both conversions fit even at weight 1.
        const double scaled = weight * 0x1p20;
        const auto hi = static_cast<std::uint64_t>(scaled);
        const auto lo = static_cast<std::uint64_t>((scaled - static_cast<double>(hi)) * 0x1p64);
        const std::uint64_t next = lo_ + lo;
        const std::uint64_t increment = hi + (next < lo_);
        if (hi_ > std::numeric_limits<std::uint64_t>::max() - increment)
            throw std::overflow_error("calibration weight sum exceeds 44 integer bits");
        hi_ += increment;
        lo_ = next;
    }

    double value() const noexcept {
        if (hi_ == 0) return static_cast<double>(lo_) * 0x1p-84;
        // Keep at least 57 significant bits. Fold any discarded nonzero
        // tail into a sticky bit below the rounding bit. Adding two
        // separately rounded doubles here could round a midpoint twice.
        auto high = hi_;
        auto low = lo_;
        int exponent = -20;
        while (high < (std::uint64_t{1} << 56)) {
            high = (high << 8) | (low >> 56);
            low <<= 8;
            exponent -= 8;
        }
        return std::ldexp(static_cast<double>(high | (low != 0)), exponent);
    }
};

}  // namespace rigel::accumulator
