// lanes.h — several doubles side by side, in the compiler's own vector type, which it holds in the registers of the
// processor it compiles for: two in one of SSE2's or NEON's, four in one of AVX2's. So the arithmetic is written once.
//
// How many lanes there are moves no bit of a result. Each lane does the scalar code's operations in their order, a sum is
// taken in the same order at every width, and the build fuses no product into a sum (CMakeLists.txt), so a formula gives
// the same bits in a lane, in the numbers left over beside the lanes and in every function it is compiled into.
#pragma once

#include <cstring>

namespace rigel {

// Compiled into each caller, for the processor that the caller is compiled for.
#define RIGEL_IN_LANES inline __attribute__((always_inline))

// Two lanes run on every processor the package is built for.
constexpr int LANES = 2;

template <int W>
struct LaneTypes {
    typedef double Wide __attribute__((vector_size(W * sizeof(double))));
    typedef float Narrow __attribute__((vector_size(W * sizeof(float))));
};
template <int W = LANES>
using Lanes = typename LaneTypes<W>::Wide;

template <int W = LANES>
RIGEL_IN_LANES Lanes<W> load(const double* p) {
    Lanes<W> v;
    std::memcpy(&v, p, sizeof v);
    return v;
}
template <int W = LANES>
RIGEL_IN_LANES Lanes<W> load(const float* p) {
    typename LaneTypes<W>::Narrow v;
    std::memcpy(&v, p, sizeof v);
    return __builtin_convertvector(v, Lanes<W>);
}
template <class V>
RIGEL_IN_LANES void store(double* p, V v) {
    std::memcpy(p, &v, sizeof v);
}

}  // namespace rigel
