// testing/em.cpp — `_em_impl.testing`: the EM's kernels bound for the tests, which production never calls.
//
//   apply_grouped_prior_update   one grouped prior update (`em_prior.h`), for its conservation identity
//   backtracked_squarem_step     SQUAREM step-length backtracking (`em_squarem.h`)
//   clamp_or_rollback            candidate state clamping / full-vector rollback on non-finite (`em_squarem.h`)
//   normalise_map_counts         MAP probability-share normalisation (`em_squarem.h`)
//   state_change                 convergence L1 state change (`em_squarem.h`)
//   fast_exp                     the E-step's exponential (`fast_exp.h`) over an array, its NEON lanes and scalar tail
//   EM_LOG_EPSILON               the EM's log floor
//   VBEM_SQUAREM_PRIOR_FLOOR     VBEM's alpha support floor

#include <cstddef>
#include <stdexcept>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include "constants.h"
#include "em_prior.h"
#include "em_squarem.h"
#include "fast_exp.h"
#include "ndarray_util.h"
#include "testing/bind_testing.h"

namespace nb = nanobind;

namespace {

using f64_1d = rigel::Array1<double>;

nb::object fast_exp(f64_1d inputs) {
    std::vector<double> out(inputs.data(), inputs.data() + inputs.shape(0));
    rigel::fast_exp_inplace(out.data(), out.size());
    return rigel::vec_to_ndarray(std::move(out));
}

}  // namespace

void rigel::bind_testing(nb::module_ m) {
    // One update on raw_counts; an empty carried_state or rna_prior_weight is nullptr, as on the EM's lane. The
    // identity holds per call, not end to end: a different rna_prior changes theta, hence the next E-step's raw counts
    // and the converged gDNA total.
    m.def("apply_grouped_prior_update",
          [](f64_1d raw_counts, f64_1d carried_state, f64_1d rna_prior_weight, double gdna_prior_fragments,
             double rna_prior_fragments, int gdna_index, bool has_gdna_candidate, double carried_floor) {
              const size_t n = raw_counts.shape(0);
              if (carried_state.size() != 0 && carried_state.shape(0) != n)
                  throw std::runtime_error(
                      "apply_grouped_prior_update: carried_state must be empty or the same length as raw_counts");
              if (rna_prior_weight.size() != 0 && rna_prior_weight.shape(0) != n)
                  throw std::runtime_error(
                      "apply_grouped_prior_update: rna_prior_weight must be empty or the same length as raw_counts");
              const rigel::AggregatePrior prior{gdna_prior_fragments, rna_prior_fragments, gdna_index,
                                                has_gdna_candidate,
                                                rna_prior_weight.size() == 0 ? nullptr : rna_prior_weight.data()};
              std::vector<double> out(n);
              rigel::apply_grouped_prior_update(raw_counts.data(),
                                                carried_state.size() == 0 ? nullptr : carried_state.data(), prior,
                                                out.data(), static_cast<int>(n), carried_floor);
              return rigel::vec_to_ndarray(std::move(out));
          },
          nb::arg("raw_counts"), nb::arg("carried_state"), nb::arg("rna_prior_weight"),
          nb::arg("gdna_prior_fragments"), nb::arg("rna_prior_fragments"), nb::arg("gdna_index"),
          nb::arg("has_gdna_candidate"), nb::arg("carried_floor") = 0.0,
          "One grouped prior update; returns out_counts. Empty carried_state / rna_prior_weight mean nullptr.");
    m.def("fast_exp", &fast_exp, nb::arg("inputs"), "fast_exp over an array: the NEON lanes, then the scalar tail.");
    m.def("backtracked_squarem_step",
          [](double step, f64_1d state0, f64_1d r_vec, f64_1d v_vec, f64_1d state2, double floor, int ig_idx,
             double ig_upper, bool normalise) {
              const size_t n = state0.shape(0);
              if (r_vec.shape(0) != n || v_vec.shape(0) != n || state2.shape(0) != n)
                  throw std::invalid_argument("backtracked_squarem_step: all state vectors must share length");
              std::vector<double> s0(state0.data(), state0.data() + n);
              std::vector<double> rv(r_vec.data(), r_vec.data() + n);
              std::vector<double> vv(v_vec.data(), v_vec.data() + n);
              std::vector<double> s2(state2.data(), state2.data() + n);
              int backtracks = 0;
              const double accepted = rigel::backtracked_squarem_step(step, s0, rv, vv, s2, floor, backtracks, ig_idx,
                                                                      ig_upper, normalise);
              return nb::make_tuple(accepted, backtracks);
          },
          nb::arg("step"), nb::arg("state0"), nb::arg("r_vec"), nb::arg("v_vec"), nb::arg("state2"),
          nb::arg("floor") = 0.0, nb::arg("ig_idx") = -1, nb::arg("ig_upper") = 0.0, nb::arg("normalise") = false,
          "Run SQUAREM step-length backtracking; returns (accepted_step, backtracks).");
    m.def("clamp_or_rollback",
          [](f64_1d state, f64_1d fallback, int n_locus, double floor) {
              const size_t n = state.shape(0);
              if (fallback.shape(0) != n)
                  throw std::invalid_argument("clamp_or_rollback: state and fallback must share length");
              if (n_locus < 0 || static_cast<size_t>(n_locus) > n)
                  throw std::invalid_argument("clamp_or_rollback: n_locus must be in [0, len(state)]");
              std::vector<double> out(state.data(), state.data() + n);
              std::vector<double> fb(fallback.data(), fallback.data() + n);
              const int nonfinite = rigel::clamp_or_rollback(out, fb, n_locus, floor);
              return nb::make_tuple(rigel::vec_to_ndarray(std::move(out)), nonfinite);
          },
          nb::arg("state"), nb::arg("fallback"), nb::arg("n_locus"), nb::arg("floor") = 0.0,
          "Finalise a candidate state with full rollback to fallback on any non-finite entry.");
    m.def("normalise_map_counts",
          [](f64_1d counts) {
              std::vector<double> out(counts.data(), counts.data() + counts.shape(0));
              rigel::normalise_map_counts(out.data(), static_cast<int>(out.size()));
              return rigel::vec_to_ndarray(std::move(out));
          },
          nb::arg("counts"),
          "Normalise non-negative MAP counts to a share, handling subnormal and overflowing finite sums.");
    m.def("state_change",
          [](f64_1d before, f64_1d after, int n_locus, int ig_idx, double ig_n_all, bool vbem) {
              const size_t n = before.shape(0);
              if (after.shape(0) != n)
                  throw std::invalid_argument("state_change: before and after must share length");
              if (n_locus < 0 || static_cast<size_t>(n_locus) > n)
                  throw std::invalid_argument("state_change: n_locus must be in [0, len(before)]");
              if (ig_idx >= static_cast<int>(n))
                  throw std::invalid_argument("state_change: ig_idx out of range");
              std::vector<double> b(before.data(), before.data() + n);
              std::vector<double> a(after.data(), after.data() + n);
              return rigel::state_change(b, a, n_locus, ig_idx, ig_n_all, vbem);
          },
          nb::arg("before"), nb::arg("after"), nb::arg("n_locus"), nb::arg("ig_idx") = -1, nb::arg("ig_n_all") = 0.0,
          nb::arg("vbem") = true,
          "Compute L1 state change; returns +inf if a VBEM locus sum is non-finite.");
    m.attr("EM_LOG_EPSILON") = rigel::EM_LOG_EPSILON;
    m.attr("VBEM_SQUAREM_PRIOR_FLOOR") = rigel::VBEM_SQUAREM_PRIOR_FLOOR;
}
