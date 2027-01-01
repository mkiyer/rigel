// unobservable_mask.h — per-reference CSR of sorted, disjoint unobservable [start, end) runs.
// Shared by FragmentResolver (scan/resolution) and NativeFragmentScorer (gDNA extent exclusion).
#pragma once

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace rigel {

class UnobservableMask {
public:
    bool empty() const noexcept { return ends_.empty(); }

    void clear() noexcept {
        offsets_.clear();
        starts_.clear();
        ends_.clear();
    }

    void set(const int32_t* off, size_t n_off, const int32_t* starts, const int32_t* ends, size_t n_runs,
             const char* caller) {
        if (n_off == 0) {
            if (n_runs > 0)
                throw std::invalid_argument(std::string(caller) + ": offsets cannot be empty when runs are present");
            clear();
            return;
        }
        if (off[0] != 0 || static_cast<size_t>(off[n_off - 1]) != n_runs)
            throw std::invalid_argument(std::string(caller) + ": malformed CSR offsets");
        for (size_t r = 0; r + 1 < n_off; ++r) {
            const int32_t lo = off[r], hi = off[r + 1];
            if (hi < lo) throw std::invalid_argument(std::string(caller) + ": offsets are not non-decreasing");
            for (int32_t i = lo; i < hi; ++i) {
                if (starts[i] < 0 || ends[i] <= starts[i])
                    throw std::invalid_argument(std::string(caller) + ": invalid run at index " + std::to_string(i));
                if (i > lo && starts[i] <= ends[i - 1])
                    throw std::invalid_argument(std::string(caller) + ": runs must be strictly ascending and merged");
            }
        }
        offsets_.assign(off, off + n_off);
        starts_.assign(starts, starts + n_runs);
        ends_.assign(ends, ends + n_runs);
    }

    bool intersects(int32_t ref_id, int32_t lo, int64_t hi) const noexcept {
        if (hi <= lo || ref_id < 0 || static_cast<size_t>(ref_id) + 1 >= offsets_.size()) return false;
        const int32_t begin = offsets_[ref_id], end = offsets_[ref_id + 1];
        if (begin >= end) return false;
        const int32_t* e_ptr = ends_.data();
        const int32_t idx = static_cast<int32_t>(std::upper_bound(e_ptr + begin, e_ptr + end, lo) - e_ptr);
        return idx < end && static_cast<int64_t>(starts_[idx]) < hi;
    }

    bool intersects_any(int32_t ref_id, const std::vector<std::pair<int64_t, int64_t>>& segments) const noexcept {
        if (empty()) return false;
        for (const auto& [a, b] : segments)
            if (b > a && intersects(ref_id, static_cast<int32_t>(a), b)) return true;
        return false;
    }

private:
    std::vector<int32_t> offsets_;
    std::vector<int32_t> starts_;
    std::vector<int32_t> ends_;
};

}  // namespace rigel
