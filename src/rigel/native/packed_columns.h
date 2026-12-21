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
    template <class Start, class Run>
    PackedColumn gather_parallel(const int64_t* offsets, size_t rows, const Start& start, Run&& run) const {
        PackedColumn out;
        out.size_ = static_cast<size_t>(offsets[rows]);
        const size_t n_groups = (out.size_ + 63) / 64;
        out.groups_.resize(n_groups);
        if (rows == 0 || out.size_ == 0) return out;

        // Phase 1: partition destination 64-bit group words across workers (disjoint writes, zero atomics).
        run(n_groups, [&](size_t g_lo, size_t g_hi) {
            if (g_lo >= g_hi) return;
            const size_t bit_lo = g_lo * 64;
            const size_t bit_hi = std::min(out.size_, g_hi * 64);
            // First row k with offsets[k + 1] > bit_lo.
            const int64_t* it = std::upper_bound(offsets + 1, offsets + rows + 1, static_cast<int64_t>(bit_lo));
            size_t k = static_cast<size_t>(it - (offsets + 1));
            for (; k < rows; ++k) {
                const size_t row_dst0 = static_cast<size_t>(offsets[k]);
                const size_t row_dst1 = static_cast<size_t>(offsets[k + 1]);
                if (row_dst0 >= bit_hi) break;
                if (row_dst0 == row_dst1) continue;
                const size_t row_src0 = start(k);
                const size_t seg_lo = std::max(row_dst0, bit_lo);
                const size_t seg_hi = std::min(row_dst1, bit_hi);
                size_t dst = seg_lo;
                size_t src = row_src0 + (seg_lo - row_dst0);
                size_t n = seg_hi - seg_lo;
                if constexpr (runs) {
                    if (seg_lo == row_dst0) out.groups_[dst / 64].mask |= uint64_t{1} << (dst % 64);
                }
                while (n) {
                    const size_t count = std::min({n, 64 - src % 64, 64 - dst % 64});
                    out.groups_[dst / 64].mask |= flags(src, count) << (dst % 64);
                    src += count;
                    dst += count;
                    n -= count;
                }
            }
        });

        // Prefix sum of explicit bit counts per 64-bit group word.
        size_t total = 0;
        for (Group& g : out.groups_) {
            g.first = total;
            total += std::bitset<64>(g.mask).count();
        }
        out.values_.resize(total);
        if (total == 0) return out;

        // Phase 2: copy explicit values for each row in parallel using exact destination rank(offsets[k]).
        float* val_dst = out.values_.data();
        const float* val_src = values_.data();
        run(rows, [&](size_t r_lo, size_t r_hi) {
            for (size_t k = r_lo; k < r_hi; ++k) {
                const size_t dst0 = static_cast<size_t>(offsets[k]);
                const size_t n = static_cast<size_t>(offsets[k + 1] - offsets[k]);
                if (!n) continue;
                const size_t src = start(k);
                const size_t lo = runs ? rank(src + 1) - 1 : rank(src);
                const size_t hi = rank(src + n);
                if (hi > lo) {
                    const size_t out_pos = out.rank(dst0);
                    std::memcpy(val_dst + out_pos, val_src + lo, (hi - lo) * sizeof(float));
                }
            }
        });
        return out;
    }

    template <class Start>
    PackedColumn gather(const int64_t* offsets, size_t rows, const Start& start) const {
        return gather_parallel(offsets, rows, start, [](size_t n, const auto& fn) { fn(0, n); });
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
