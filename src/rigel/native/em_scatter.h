// em_scatter.h — the global candidate CSR scattered into the per-locus partitions (`rigel.locus_partition`).
//
// Each locus is a list of global unit indices. The per-candidate arrays are copied segment by segment into one array
// per locus, the per-unit arrays element by element. A list element must be of the exact dtype: its data is read
// after the cast that checked it.
#pragma once

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include "ndarray_util.h"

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

// A per-candidate global CSR array scattered into per-locus arrays: the segment of the locus's k-th unit u,
// src[g_off[u], g_off[u+1]), is copied to dst + p_off[k]. One array per locus.
template <typename T>
nb::list scatter_candidates(Array1<T> global_arr, Array1<int64_t> g_offsets, nb::list locus_units,
                            nb::list partition_offsets, int n_loci) {
    if (n_loci < 0 || static_cast<size_t>(n_loci) > nb::len(locus_units) ||
        static_cast<size_t>(n_loci) > nb::len(partition_offsets))
        throw std::invalid_argument("scatter_candidates: n_loci is out of range for locus lists");
    if (g_offsets.shape(0) < 1)
        throw std::invalid_argument("scatter_candidates: g_offsets must have at least one entry");
    const size_t n_global_units = g_offsets.shape(0) - 1;
    const size_t global_len = global_arr.shape(0);
    const T* src = global_arr.data();
    const int64_t* goff = g_offsets.data();
    nb::list out;
    for (int li = 0; li < n_loci; ++li) {
        out.append(scatter_locus(locus_units, li, [&](const auto& units) {
            const auto p_off_arr = nb::cast<Array1<int64_t>>(partition_offsets[li], false);
            const size_t n_units = units.shape(0);
            if (p_off_arr.shape(0) != n_units + 1)
                throw std::invalid_argument("scatter_candidates: partition_offsets length does not match unit count");
            const int64_t* p_off = p_off_arr.data();
            const int64_t total_cand = p_off[n_units];
            if (total_cand < 0 ||
                static_cast<uint64_t>(total_cand) > static_cast<uint64_t>(std::numeric_limits<size_t>::max()))
                throw std::invalid_argument("scatter_candidates: invalid total candidate count");
            std::vector<T> dst(static_cast<size_t>(total_cand));
            const auto* u_ptr = units.data();
            for (size_t k = 0; k < n_units; ++k) {
                const int64_t u_raw = u_ptr[k];
                if (u_raw < 0 || static_cast<size_t>(u_raw) >= n_global_units)
                    throw std::invalid_argument("scatter_candidates: unit index out of range");
                const size_t u_idx = static_cast<size_t>(u_raw);
                const int64_t src_start = goff[u_idx];
                const int64_t src_end = goff[u_idx + 1];
                if (src_start < 0 || src_end < src_start || static_cast<size_t>(src_end) > global_len)
                    throw std::invalid_argument("scatter_candidates: global offset range is out of bounds");
                const int64_t seg_len = src_end - src_start;
                const int64_t dst_off = p_off[k];
                if (dst_off < 0 || dst_off > total_cand || seg_len > total_cand - dst_off)
                    throw std::invalid_argument("scatter_candidates: destination partition offset is out of bounds");
                if (seg_len > 0)
                    std::memcpy(dst.data() + static_cast<size_t>(dst_off), src + static_cast<size_t>(src_start),
                                static_cast<size_t>(seg_len) * sizeof(T));
            }
            return vec_to_ndarray(std::move(dst));
        }));
    }
    return out;
}

// A per-unit global array gathered into per-locus arrays: dst[k] = src[units[k]]. One array per locus.
template <typename T>
nb::list scatter_units(Array1<T> global_arr, nb::list locus_units, int n_loci) {
    if (n_loci < 0 || static_cast<size_t>(n_loci) > nb::len(locus_units))
        throw std::invalid_argument("scatter_units: n_loci is out of range for locus_units");
    const size_t global_len = global_arr.shape(0);
    const T* src = global_arr.data();
    nb::list out;
    for (int li = 0; li < n_loci; ++li) {
        out.append(scatter_locus(locus_units, li, [&](const auto& units) {
            const auto* u_ptr = units.data();
            std::vector<T> dst(units.shape(0));
            for (size_t k = 0; k < dst.size(); ++k) {
                const int64_t u_raw = u_ptr[k];
                if (u_raw < 0 || static_cast<size_t>(u_raw) >= global_len)
                    throw std::invalid_argument("scatter_units: unit index out of range");
                dst[k] = src[static_cast<size_t>(u_raw)];
            }
            return vec_to_ndarray(std::move(dst));
        }));
    }
    return out;
}

}  // namespace rigel
