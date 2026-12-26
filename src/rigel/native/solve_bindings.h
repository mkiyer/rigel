// solve_bindings.h — the numpy array types and the checks of a lattice and a gDNA arm that `_solve_impl`'s two binding
// TUs share (solve_kernel.cpp and testing/solve.cpp).
#pragma once

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include "psi_kernel.h"

namespace nb = nanobind;

namespace solve_bindings {

namespace P = psi_kernel;

using Vec = nb::ndarray<double, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using Mat = nb::ndarray<double, nb::ndim<2>, nb::c_contig, nb::device::cpu>;
using Cube = nb::ndarray<double, nb::ndim<3>, nb::c_contig, nb::device::cpu>;
using BoolVec = nb::ndarray<bool, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using BoolMat = nb::ndarray<bool, nb::ndim<2>, nb::c_contig, nb::device::cpu>;
using IdxVec = nb::ndarray<int64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using IdxMat = nb::ndarray<int32_t, nb::ndim<2>, nb::c_contig, nb::device::cpu>;
using KindMat = nb::ndarray<int8_t, nb::ndim<2>, nb::c_contig, nb::device::cpu>;
using FlagVec = nb::ndarray<uint16_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;

// C-contiguity alone does not guarantee natural alignment.
template <typename... Args>
auto aligned_data(const nb::ndarray<Args...>& a) {
    using Scalar = typename nb::ndarray<Args...>::Scalar;
    auto* data = a.data();
    if (a.size() && (!data || reinterpret_cast<uintptr_t>(data) % alignof(Scalar)))
        throw std::invalid_argument("unaligned solver array");
    return data;
}

// An array the kernel writes into, or whose data it keeps past the cast: the caller's own array, never a converted
// copy.
template <class A, class H>
A exact(H&& h) {
    return nb::cast<A>(std::forward<H>(h), false);
}

// Validate a 1D log-odds or log-level lattice: at least two nodes, all finite, strictly increasing.
inline void check_grid(const Vec& lam, const char* who) {
    const int64_t K = static_cast<int64_t>(lam.shape(0));
    if (K < 2)
        throw std::invalid_argument(std::string(who) + ": the log-odds lattice needs at least two nodes");
    if (K > std::numeric_limits<int>::max())
        throw std::invalid_argument(std::string(who) + ": the log-odds lattice exceeds int capacity");
    const double* p = aligned_data(lam);
    for (int64_t k = 0; k < K; ++k) {
        if (!std::isfinite(p[k]))
            throw std::invalid_argument(std::string(who) + ": the log-odds lattice must be finite");
        if (k > 0 && !(p[k] > p[k - 1]))
            throw std::invalid_argument(std::string(who) + ": the log-odds lattice must be strictly increasing");
    }
}

// The fitted gDNA arm's curve, (log_rho, logP): two (G,) arrays, G >= 1, the caller's own, since the kernel keeps
// their data. `who` names the call in a refusal.
inline void check_arm_curve(const Vec& log_rho, const double* logP, size_t length, const char* who) {
    if (log_rho.shape(0) < 1 || length != log_rho.shape(0))
        throw std::invalid_argument(std::string(who) + ": the gDNA arm's curve is not two (G,) arrays");
    const size_t G = log_rho.shape(0);
    if (G > static_cast<size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument(std::string(who) + ": the gDNA arm's curve exceeds int capacity");
    const double* xr = aligned_data(log_rho);
    for (size_t i = 0; i < G; ++i) {
        if (!std::isfinite(xr[i]))
            throw std::invalid_argument(std::string(who) + ": the gDNA arm's log_rho must be finite");
        if (std::isnan(logP[i]))
            throw std::invalid_argument(std::string(who) + ": the gDNA arm's logP must not be NaN");
        if (i > 0 && !(xr[i] >= xr[i - 1]))
            throw std::invalid_argument(std::string(who) + ": the gDNA arm's log_rho must be non-decreasing");
    }
}

// A gDNA arm as a call receives it, None or a tuple of `n` arrays, the curve first; its arrays, or none.
inline std::vector<Vec> arm_tuple(nb::object gdna, size_t n, const char* who) {
    if (gdna.is_none()) return {};
    nb::tuple t = nb::cast<nb::tuple>(gdna);
    if (nb::len(t) != n) throw std::invalid_argument(std::string(who) + ": the gDNA arm is not a " +
                                                     std::to_string(n) + "-tuple of arrays");
    std::vector<Vec> arrays;
    for (size_t i = 0; i < n; ++i) arrays.push_back(exact<Vec>(t[i]));
    check_arm_curve(arrays[0], aligned_data(arrays[1]), arrays[1].shape(0), who);
    return arrays;
}

}  // namespace solve_bindings
