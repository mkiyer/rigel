// packed_columns.h — lossless random access to streamed float32 columns.
#pragma once

#include <algorithm>
#include <bitset>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace rigel {

// The scorer and canonical sorter must agree on equality, even for
// signed zero and non-finite bit patterns.
inline uint32_t score_bits(float score) noexcept {
    uint32_t bits;
    static_assert(sizeof(bits) == sizeof(score));
    std::memcpy(&bits, &score, sizeof(bits));
    return bits;
}

enum class Packing { OmitOnes, RunStarts };

// One flag per candidate, plus a base index per 64 flags. Coverage on
// the plateau is exactly one, so record only exceptions. Consecutive
// transcripts often give a fragment the same likelihood, so record
// the first value and every change. Both support arbitrary row order.
template <Packing Mode>
class PackedColumn {
    static constexpr bool runs = Mode == Packing::RunStarts;

    struct Group {
        size_t first;
        uint64_t mask;
    };

    std::vector<Group> groups_;
    std::vector<float> values_;
    size_t size_ = 0;

    // A nonempty slice contained in one word. Align its first flag to bit zero.
    uint64_t flags(size_t start, size_t count) const noexcept {
        return (groups_[start / 64].mask >> (start % 64)) & (UINT64_MAX >> (64 - count));
    }

    // The number of explicit values before candidate i. The sentinel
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

    bool all_finite() const noexcept {
        // Implicit elements repeat a stored value or equal one.
        return std::all_of(values_.begin(), values_.end(), [](float v) { return std::isfinite(v); });
    }

    void append(const std::vector<float>& values) {
        for (float v : values) {
            const auto bit = size_ % 64;
            if (bit == 0) groups_.push_back({values_.size(), 0});
            const bool store = runs ? values_.empty() || score_bits(v) != score_bits(values_.back())
                                    : v != 1.0f;
            if (store) {
                groups_.back().mask |= uint64_t{1} << bit;
                values_.push_back(v);
            }
            ++size_;
        }
    }

    float operator[](size_t i) const noexcept {
        if constexpr (runs) return values_[rank(i + 1) - 1];
        const auto mask = groups_[i / 64].mask;
        return (mask >> (i % 64)) & 1 ? values_[rank(i)] : 1.0f;
    }

    // Scan a row with one prefix count, even when it starts inside a run.
    // The owning partition supplies a dense column instead when unpacked.
    class Reader {
        const PackedColumn* packed_;
        const float* dense_;
        size_t position_;
        size_t explicit_count_;

    public:
        Reader(const PackedColumn* packed, const float* dense, size_t start) noexcept
            : packed_(packed), dense_(dense), position_(start),
              explicit_count_(packed ? packed->rank(start) : 0) {}

        Reader(const PackedColumn* packed, const float* dense, size_t start, size_t explicit_count) noexcept
            : packed_(packed), dense_(dense), position_(start), explicit_count_(explicit_count) {}

        float next() noexcept {
            if (!packed_) return dense_ ? dense_[position_++] : 0.0f;
            const size_t i = position_++;
            const bool stored = (packed_->groups_[i / 64].mask >> (i % 64)) & 1;
            explicit_count_ += stored;
            // The first element of every nonempty run column is explicit.
            return (runs || stored) ? packed_->values_[explicit_count_ - 1] : 1.0f;
        }
    };

    size_t rank_at(size_t i) const noexcept { return rank(i); }

    // Index in values_ covering position i (RunStarts mode only, i < size_).
    size_t run_index(size_t i) const noexcept {
        static_assert(runs);
        return rank(i + 1) - 1;
    }

    float value_at(size_t idx) const noexcept { return values_[idx]; }

    bool all_ones(size_t start, size_t n) const noexcept {
        static_assert(!runs);
        while (n) {
            const size_t count = std::min(n, 64 - start % 64);
            if (flags(start, count)) return false;
            start += count;
            n -= count;
        }
        return true;
    }

    // Compare elements [1..n-1] of two runs whose element 0 already matched,
    // given precomputed run indices `a = run_index(x)` and `b = run_index(y)`.
    int compare_runs_tail(size_t x, size_t a, size_t y, size_t b, size_t n) const noexcept {
        static_assert(runs);
        if (n <= 1) return 0;
        ++x;
        ++y;
        --n;
        while (n) {
            const size_t count = std::min({n, 64 - x % 64, 64 - y % 64});
            const uint64_t left = flags(x, count), right = flags(y, count);
            auto changes = left | right;
            while (changes) {
                const uint64_t bit = changes & -changes;  // earliest change in either row
                a += (left & bit) != 0;
                b += (right & bit) != 0;
                const auto l = score_bits(values_[a]), r = score_bits(values_[b]);
                if (l != r) return l < r ? -1 : 1;
                changes &= changes - 1;
            }
            n -= count;
            x += count;
            y += count;
        }
        return 0;
    }

    // Lexicographic order of the original float bit patterns. After
    // matching the first pair, visit just the positions where either row
    // starts a run. Row boundaries need not coincide with word boundaries.
    int compare_runs(size_t x, size_t y, size_t n) const noexcept {
        static_assert(runs);
        if (!n) return 0;
        const size_t a = rank(x + 1) - 1, b = rank(y + 1) - 1;
        const auto first = score_bits(values_[a]), second = score_bits(values_[b]);
        if (first != second) return first < second ? -1 : 1;
        return compare_runs_tail(x, a, y, b, n);
    }

    // Reorder whole rows without expanding their values. Both a source
    // and a destination word can end inside a row. Copy the mask up to
    // the nearer boundary. The explicit values for a row are contiguous
    // even if its bits span many words.
    template <class Start>
    PackedColumn gather(const int64_t* offsets, size_t rows, const Start& start) const {
        PackedColumn out;
        out.size_ = static_cast<size_t>(offsets[rows]);
        out.groups_.resize((out.size_ + 63) / 64);
        for (size_t k = 0; k < rows; ++k) {
            size_t src = start(k), dst = static_cast<size_t>(offsets[k]);
            size_t n = static_cast<size_t>(offsets[k + 1] - offsets[k]);
            // A slice can start mid-run. Make every nonempty row
            // independent of its new predecessor, even for repeated rows.
            if constexpr (runs) {
                if (n) out.groups_[dst / 64].mask |= uint64_t{1} << (dst % 64);
            }
            while (n) {
                const size_t count = std::min({n, 64 - src % 64, 64 - dst % 64});
                out.groups_[dst / 64].mask |= flags(src, count) << (dst % 64);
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
            if (!n) continue;
            // For a run, include the value that covers the first element.
            const size_t lo = runs ? rank(src + 1) - 1 : rank(src);
            const size_t hi = rank(src + n);
            if (hi > lo) out.values_.insert(out.values_.end(), values_.data() + lo, values_.data() + hi);
        }
        return out;
    }

    // Expand only for callers requesting an ordinary array.
    void copy(float* dst, size_t start, size_t n) const noexcept {
        size_t k = rank(start);
        while (n) {
            const size_t offset = start % 64;
            const size_t count = std::min(n, 64 - offset);
            const uint64_t mask = flags(start, count);
            if (mask == 0) {
                std::fill_n(dst, count, runs ? values_[k - 1] : 1.0f);
            } else {
                for (size_t i = 0; i < count; ++i) {
                    const bool stored = (mask >> i) & 1;
                    k += stored;
                    dst[i] = (runs || stored) ? values_[k - 1] : 1.0f;
                }
            }
            start += count;
            dst += count;
            n -= count;
        }
    }
};

using PackedCoverage = PackedColumn<Packing::OmitOnes>;
using PackedLikelihoods = PackedColumn<Packing::RunStarts>;

}  // namespace rigel
