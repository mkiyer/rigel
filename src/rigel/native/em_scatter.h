// em_scatter.h — the global candidate CSR scattered into the per-locus partitions (`rigel.locus_partition`).
//
// Each locus is a list of global unit indices. The per-candidate arrays are copied segment by segment into one array
// per locus, the per-unit arrays element by element. A list element must be of the exact dtype: its data is read
// after the cast that checked it.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include "ndarray_util.h"
#include "thread_pool.h"

namespace nb = nanobind;

namespace rigel {

// Dispatch once per locus. Ordinary libraries keep compact rows and an existing
// int32 caller keeps its original representation.
template <class F> nb::object scatter_locus(const nb::list& lists, int li, F&& gather) {
    const nb::object indices = lists[li];
    Array1<int32_t> narrow;
    if (nb::try_cast(indices, narrow, false)) return gather(narrow);
    return gather(nb::cast<Array1<int64_t>>(indices, false));
}

// Per-locus CSR offsets from the global offsets and each locus's unit list: offsets[li][0] = 0 and
// offsets[li][k+1] = offsets[li][k] + (g_offsets[u+1] - g_offsets[u]) for its k-th unit u. One int64 array per locus.
inline nb::list build_partition_offsets(Array1<int64_t> g_offsets, nb::list locus_units, int n_loci) {
    if (n_loci < 0 || static_cast<size_t>(n_loci) > nb::len(locus_units))
        throw std::invalid_argument("build_partition_offsets: n_loci is out of range for locus_units");
    if (g_offsets.shape(0) < 1)
        throw std::invalid_argument("build_partition_offsets: g_offsets must have at least one entry");
    const size_t n_global_units = g_offsets.shape(0) - 1;
    const int64_t* goff = g_offsets.data();
    nb::list out;
    for (int li = 0; li < n_loci; ++li) {
        out.append(scatter_locus(locus_units, li, [&](const auto& units) {
            const auto* u = units.data();
            const size_t n_units = units.shape(0);
            std::vector<int64_t> offsets(n_units + 1);
            offsets[0] = 0;
            for (size_t k = 0; k < n_units; ++k) {
                const int64_t u_raw = u[k];
                if (u_raw < 0 || static_cast<size_t>(u_raw) >= n_global_units)
                    throw std::invalid_argument("build_partition_offsets: unit index out of range");
                const size_t u_idx = static_cast<size_t>(u_raw);
                const int64_t start = goff[u_idx];
                const int64_t end = goff[u_idx + 1];
                if (start < 0 || end < start)
                    throw std::invalid_argument("build_partition_offsets: global offsets are negative or decreasing");
                const int64_t seg_len = end - start;
                if (seg_len > std::numeric_limits<int64_t>::max() - offsets[k])
                    throw std::overflow_error("build_partition_offsets: partition offset overflows int64");
                offsets[k + 1] = offsets[k] + seg_len;
            }
            return vec_to_ndarray(std::move(offsets));
        }));
    }
    return out;
}

// All Python lookups, allocations and owner transfers stay on the caller.
// Workers see only pointers, and each pass joins before the next one starts.
// Reuse the workers between large loci within one column, never across calls.
class ScatterRows {
    static constexpr size_t MIN_ROWS_PER_THREAD = 32768;
    int threads_;
    std::unique_ptr<ThreadPool> pool_;

public:
    explicit ScatterRows(int n_threads) : threads_(thread_budget(n_threads)) {
        if (n_threads < 0) throw std::invalid_argument("scatter: n_threads must be nonnegative");
    }

    template <class F> void run(size_t n, const F& apply) {
        const size_t workers = static_cast<size_t>(threads_);
        if (workers == 1 || n / workers < MIN_ROWS_PER_THREAD) {
            apply(0, n);
            return;
        }
        if (!pool_) pool_ = std::make_unique<ThreadPool>(threads_);
        const auto cut = [=](size_t k) { return k * (n / workers) + std::min(k, n % workers); };
        pool_->run_parallel([&](int tid) {
            const auto k = static_cast<size_t>(tid);
            apply(cut(k), cut(k + 1));
        });
    }
};

// Workers first-touch the output pages they fill. Value-initialising a
// vector here would zero the entire column on the caller before the copy.
// Only publish the buffer after every element has been written successfully.
template <typename T, class Fill> nb::object gathered_column(size_t n, Fill&& fill) {
    static_assert(std::is_arithmetic_v<T>);
    std::unique_ptr<T[]> data(new T[n]);
    T* raw = data.get();
    fill(raw);
    nb::capsule owner(raw, [](void* p) noexcept { delete[] static_cast<T*>(p); });
    data.release();
    return nb::ndarray<nb::numpy, T>(raw, {n}, owner).cast();
}

// A per-candidate global CSR array scattered into per-locus arrays: the segment of the locus's k-th unit u,
// src[g_off[u], g_off[u+1]), is copied to dst + p_off[k]. One array per locus.
template <typename T, typename Gather>
nb::list scatter_column(size_t global_len, Array1<int64_t> g_offsets, nb::list locus_units,
                        nb::list partition_offsets, int n_loci, int n_threads, const Gather& gather) {
    ScatterRows rows(n_threads);
    if (n_loci < 0 || static_cast<size_t>(n_loci) > nb::len(locus_units) ||
        static_cast<size_t>(n_loci) > nb::len(partition_offsets))
        throw std::invalid_argument("scatter_candidates: n_loci is out of range for locus lists");
    if (g_offsets.shape(0) < 1)
        throw std::invalid_argument("scatter_candidates: g_offsets must have at least one entry");
    const size_t n_global_units = g_offsets.shape(0) - 1;
    const int64_t* goff = g_offsets.data();
    nb::list out;
    for (int li = 0; li < n_loci; ++li) {
        out.append(scatter_locus(locus_units, li, [&](const auto& units) {
            const auto p_off_arr = nb::cast<Array1<int64_t>>(partition_offsets[li], false);
            const size_t n_units = units.shape(0);
            if (p_off_arr.shape(0) != n_units + 1)
                throw std::invalid_argument("scatter_candidates: partition_offsets length does not match unit count");
            const int64_t* p_off = p_off_arr.data();
            const auto* u_ptr = units.data();
            // Prove the destination is an exact partition before trusting
            // its final size for allocation or writing concurrent ranges.
            if (p_off[0] != 0)
                throw std::invalid_argument("scatter_candidates: first destination partition offset must be zero");
            rows.run(n_units, [&](size_t first, size_t last) {
                for (size_t k = first; k < last; ++k) {
                    const int64_t u = u_ptr[k];
                    if (u < 0 || static_cast<uint64_t>(u) >= n_global_units)
                        throw std::invalid_argument("scatter_candidates: unit index out of range");
                    const int64_t start = goff[u], end = goff[u + 1];
                    if (start < 0 || end < start || static_cast<uint64_t>(end) > global_len)
                        throw std::invalid_argument("scatter_candidates: global offset range is out of bounds");
                    const int64_t lo = p_off[k], hi = p_off[k + 1];
                    if (lo < 0 || hi < lo || hi - lo != end - start)
                        throw std::invalid_argument(
                            "scatter_candidates: destination partition offsets disagree with row length");
                }
            });
            if (static_cast<uint64_t>(p_off[n_units]) > std::vector<T>().max_size())
                throw std::overflow_error("scatter_candidates: destination partition offsets exceed array capacity");
            const auto start = [&](size_t k) { return static_cast<size_t>(goff[u_ptr[k]]); };
            return gather(p_off, n_units, start, rows);
        }));
    }
    return out;
}

template <typename T, typename Copy>
nb::list scatter_segments(size_t global_len, Array1<int64_t> g_offsets, nb::list locus_units,
                          nb::list partition_offsets, int n_loci, int n_threads, const Copy& copy) {
    return scatter_column<T>(global_len, g_offsets, locus_units, partition_offsets, n_loci, n_threads,
                             [&](const int64_t* offsets, size_t n, const auto& start, ScatterRows& rows) {
        return gathered_column<T>(static_cast<size_t>(offsets[n]), [&](T* dst) {
            rows.run(n, [&](size_t first, size_t last) {
                for (size_t k = first; k < last; ++k) {
                    const size_t count = static_cast<size_t>(offsets[k + 1] - offsets[k]);
                    if (count) copy(dst + offsets[k], start(k), count);
                }
            });
        });
    });
}

template <typename T>
nb::list scatter_candidates(Array1<T> global_arr, Array1<int64_t> g_offsets, nb::list locus_units,
                            nb::list partition_offsets, int n_loci, int n_threads) {
    const T* src = global_arr.data();
    return scatter_segments<T>(global_arr.shape(0), g_offsets, locus_units, partition_offsets, n_loci, n_threads,
                               [src](T* dst, size_t start, size_t n) {
                                   std::memcpy(dst, src + start, n * sizeof(T));
                               });
}

// A per-unit global array gathered into per-locus arrays: dst[k] = src[units[k]]. One array per locus.
template <typename T>
nb::list scatter_units(Array1<T> global_arr, nb::list locus_units, int n_loci, int n_threads) {
    ScatterRows rows(n_threads);
    if (n_loci < 0 || static_cast<size_t>(n_loci) > nb::len(locus_units))
        throw std::invalid_argument("scatter_units: n_loci is out of range for locus_units");
    const size_t global_len = global_arr.shape(0);
    const T* src = global_arr.data();
    nb::list out;
    for (int li = 0; li < n_loci; ++li) {
        out.append(scatter_locus(locus_units, li, [&](const auto& units) {
            const auto* u_ptr = units.data();
            const size_t n_units = units.shape(0);
            return gathered_column<T>(n_units, [&](T* dst) {
                rows.run(n_units, [&](size_t first, size_t last) {
                    for (size_t k = first; k < last; ++k) {
                        const int64_t u = u_ptr[k];
                        if (u < 0 || static_cast<uint64_t>(u) >= global_len)
                            throw std::invalid_argument("scatter_units: unit index out of range");
                        dst[k] = src[u];
                    }
                });
            });
        }));
    }
    return out;
}

}  // namespace rigel
