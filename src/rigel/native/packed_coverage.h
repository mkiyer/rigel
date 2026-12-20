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

    // The number of explicit weights before candidate i. The sentinel
    // supports a slice ending exactly at the end of a full last group.
    size_t rank(size_t i) const noexcept {
        if (i == size_) return values_.size();
        const Group& g = groups_[i / 64];
        const uint64_t prefix = (uint64_t{1} << (i % 64)) - 1;
        return g.first + std::bitset<64>(g.mask & prefix).count();
    }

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

    float operator[](size_t i) const noexcept {
        const auto mask = groups_[i / 64].mask;
        return (mask >> (i % 64)) & 1 ? values_[rank(i)] : 1.0f;
    }

    // Reorder whole rows without expanding their weights. Both a source
    // and a destination word can end inside a row. Copy the mask up to
    // the nearer boundary. The explicit values for a row are contiguous
    // even if its bits span many words.
    template <class Start>
    PackedCoverage gather(const int64_t* offsets, size_t rows, const Start& start) const {
        PackedCoverage out;
        out.size_ = static_cast<size_t>(offsets[rows]);
        out.groups_.resize((out.size_ + 63) / 64);
        for (size_t k = 0; k < rows; ++k) {
            size_t src = start(k), dst = static_cast<size_t>(offsets[k]);
            size_t n = static_cast<size_t>(offsets[k + 1] - offsets[k]);
            while (n) {
                const size_t count = std::min({n, 64 - src % 64, 64 - dst % 64});
                const uint64_t bits = groups_[src / 64].mask >> (src % 64);
                out.groups_[dst / 64].mask |= (bits & (UINT64_MAX >> (64 - count))) << (dst % 64);
                src += count;
                dst += count;
                n -= count;
            }
        }

        // Allocate the exact space once, including when a caller repeats rows.
        size_t total = 0;
        for (Group& g : out.groups_) {
            g.first = total;
            total += std::bitset<64>(g.mask).count();
        }
        out.values_.reserve(total);
        for (size_t k = 0; k < rows; ++k) {
            const size_t src = start(k), n = static_cast<size_t>(offsets[k + 1] - offsets[k]);
            const size_t lo = rank(src), hi = rank(src + n);
            if (hi > lo) out.values_.insert(out.values_.end(), values_.data() + lo, values_.data() + hi);
        }
        return out;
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
                size_t k = rank(start);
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
