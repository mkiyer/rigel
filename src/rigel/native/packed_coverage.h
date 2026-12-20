// packed_coverage.h — exact, random-access storage for the scorer's coverage column.
#pragma once

#include <algorithm>
#include <bitset>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace rigel {

// On the plateau of a transcript's coverage profile the weight is exactly
// one. For each group of 64 candidates keep a bit for every exception and
// a starting offset into their original float values. A unit can start in
// the middle of a group, and a locus can request its units in any order.
class PackedCoverage {
    struct Group {
        size_t first;
        uint64_t mask;
    };

    std::vector<Group> groups_;
    std::vector<float> values_;
    size_t size_ = 0;

public:
    size_t size() const noexcept { return size_; }
    size_t nbytes() const noexcept {
        return groups_.size() * sizeof(Group) + values_.size() * sizeof(float);
    }

    void append(const std::vector<float>& weights) {
        for (float w : weights) {
            const auto bit = size_ % 64;
            if (bit == 0) groups_.push_back({values_.size(), 0});
            if (w != 1.0f) {
                groups_.back().mask |= uint64_t{1} << bit;
                values_.push_back(w);
            }
            ++size_;
        }
    }

    // The scatter validates the entire interval before copying any row.
    void copy(float* dst, size_t start, size_t n) const noexcept {
        while (n) {
            const Group& group = groups_[start / 64];
            const size_t offset = start % 64;
            const size_t count = std::min(n, 64 - offset);
            const uint64_t mask = group.mask >> offset;
            if (mask == 0) {
                std::fill_n(dst, count, 1.0f);
            } else {
                const uint64_t prefix = (uint64_t{1} << offset) - 1;
                size_t k = group.first + std::bitset<64>(group.mask & prefix).count();
                for (size_t i = 0; i < count; ++i)
                    dst[i] = (mask >> i) & 1 ? values_[k++] : 1.0f;
            }
            start += count;
            dst += count;
            n -= count;
        }
    }
};

}  // namespace rigel
