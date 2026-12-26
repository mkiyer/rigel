// testing/em.cpp — `_em_impl.testing`: the EM's kernels bound for the tests, which production never calls.
//
//   apply_grouped_prior_update   one grouped prior update (`em_prior.h`), for its conservation identity
//   em_step                      one plain step from a state and the objective there (`em_squarem.h`)
//   extrapolate                 the production proposal from two plain steps
//   propose_squarem_step         the step SQUAREM jumps by, shortened until it is feasible (`em_squarem.h`)
//   clamp_or_rollback            candidate state clamping / full-vector rollback on non-finite (`em_squarem.h`)
//   normalise_map_counts         MAP probability-share normalisation (`em_squarem.h`)
//   state_change                 convergence L1 state change (`em_squarem.h`)
//   fast_exp                     the E-step's exponential (`fast_exp.h`) over an array, its NEON lanes and scalar tail
//   estep_lane_widths            the E-step lane widths this build runs on this processor (`em_estep.h`)
//   estep_class_sums             one equivalence class's E-step column sums at one of those widths
//   EM_LOG_EPSILON               the EM's log floor
//   VBEM_SQUAREM_PRIOR_FLOOR     VBEM's alpha support floor
//   POSTERIOR_BLOCK_UNITS        the units a mega-locus's assignment computes posteriors for at a time
//   OBJECTIVE_BLOCK              the components of a VBEM objective a thread sums at a time
//   ROWS_PER_TASK                the fewest units a locus shares its threads over

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <new>
#include <stdexcept>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include "constants.h"
#include "em_estep.h"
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

// The lane widths the E-step runs at here: 1, the scalar code (NEON's on AArch64), always; 2 and 4 where the build
// has the lane kernel, 4 only on a processor with AVX2.
std::vector<int> estep_lane_widths() {
    std::vector<int> widths{1};
#if !RIGEL_HAS_NEON
    widths.push_back(2);
#if defined(__AVX2__)
    widths.push_back(4);
#elif defined(__x86_64__)
    if (rigel::estep_has_avx2()) widths.push_back(4);
#endif
#endif
    return widths;
}

nb::object estep_class_sums(nb::ndarray<const float, nb::ndim<2>, nb::c_contig> log_liks,
                            rigel::Array1<int32_t> comp_idx, f64_1d row_units, f64_1d log_weights, int lanes) {
    const std::vector<int> widths = estep_lane_widths();
    if (std::find(widths.begin(), widths.end(), lanes) == widths.end())
        throw std::invalid_argument("estep_class_sums: this build or processor has no E-step at that lane width");
    rigel::EmEquivClass ec;
    const size_t n_sz = log_liks.shape(0);
    const size_t k_sz = log_liks.shape(1);
    if (n_sz > static_cast<size_t>(std::numeric_limits<int64_t>::max()) ||
        k_sz > static_cast<size_t>(std::numeric_limits<int>::max()))
        throw std::overflow_error("estep_class_sums: matrix dimension exceeds index limit");
    ec.n = static_cast<int64_t>(n_sz);
    ec.k = static_cast<int>(k_sz);
    if (comp_idx.shape(0) != k_sz || row_units.shape(0) != n_sz)
        throw std::invalid_argument("estep_class_sums: comp_idx must be k long and row_units n long");
    for (int j = 0; j < ec.k; ++j)
        if (comp_idx.data()[j] < 0 || static_cast<size_t>(comp_idx.data()[j]) >= log_weights.shape(0))
            throw std::invalid_argument("estep_class_sums: a component outside log_weights");
    ec.comp_idx.assign(comp_idx.data(), comp_idx.data() + k_sz);
    ec.ll_flat.assign(log_liks.data(), log_liks.data() + n_sz * k_sz);
    ec.row_units.assign(row_units.data(), row_units.data() + n_sz);
    rigel::EStepScratch scratch(ec.k);
    std::vector<double> sums(k_sz);
    if (lanes == 1) {
        rigel::em_step_rows<1>(ec, log_weights.data(), sums.data(), scratch);
    }
#if !RIGEL_HAS_NEON
    else if (lanes == 2) {
        rigel::em_step_rows<2>(ec, log_weights.data(), sums.data(), scratch);
    } else {
#if defined(__AVX2__)
        rigel::em_step_rows<4>(ec, log_weights.data(), sums.data(), scratch);
#elif defined(__x86_64__)
        rigel::em_step_rows_avx2(ec, log_weights.data(), sums.data(), scratch);
#endif
    }
#endif
    return rigel::vec_to_ndarray(std::move(sums));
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
    m.def("estep_after_drop",
          [](nb::list classes, f64_1d log_weights, rigel::Array1<uint8_t> dead, int n_threads) {
              if (dead.shape(0) != log_weights.shape(0))
                  throw std::invalid_argument("estep_after_drop: one flag and one weight a component");
              std::vector<rigel::EmEquivClass> rows;
              for (nb::handle h : classes) {
                  const nb::tuple t = nb::cast<nb::tuple>(h);
                  const auto ll = nb::cast<nb::ndarray<const float, nb::ndim<2>, nb::c_contig>>(t[0]);
                  const auto members = nb::cast<rigel::Array1<int32_t>>(t[1]);
                  const auto units = nb::cast<f64_1d>(t[2]);
                  if (members.shape(0) != ll.shape(1) || units.shape(0) != ll.shape(0))
                      throw std::invalid_argument("estep_after_drop: one member a column and one weight a row");
                  rigel::EmEquivClass ec;
                  ec.n = static_cast<int64_t>(ll.shape(0));
                  ec.k = static_cast<int>(ll.shape(1));
                  ec.ll_flat.assign(ll.data(), ll.data() + ll.size());
                  ec.comp_idx.assign(members.data(), members.data() + members.size());
                  ec.row_units.assign(units.data(), units.data() + units.size());
                  rows.push_back(std::move(ec));
              }
              const std::unique_ptr<ThreadPool> pool =
                  n_threads > 1 ? std::make_unique<ThreadPool>(n_threads) : nullptr;
              rigel::EStep estep(rows, pool.get());
              estep.drop_dead(std::vector<uint8_t>(dead.data(), dead.data() + dead.size()));
              std::vector<double> totals(log_weights.shape(0), 0.0);
              double emitted = 0.0;
              const double lse = estep.run(log_weights.data(), totals.data(), true, &emitted);
              int64_t held = 0;
              for (const auto& ec : rows) held += ec.n * ec.k;
              return nb::make_tuple(rigel::vec_to_ndarray(std::move(totals)), lse, emitted, held);
          },
          nb::arg("classes"), nb::arg("log_weights"), nb::arg("dead"), nb::arg("n_threads"),
          "(totals, log-sum-exp, emitted units, matrix entries left) of one E-step over the classes, each a tuple of "
          "its log-likelihoods, its members and its rows' units, once the dead components' columns are out.");
    m.def("two_phases", [](int failing_worker, nb::ndarray<int32_t, nb::ndim<1>, nb::c_contig> second) {
        const int n_threads = static_cast<int>(second.shape(0));
        ThreadPool pool(n_threads);
        FastBarrier barrier(n_threads);
        nb::gil_scoped_release release;
        run_two_phases(pool, barrier, [&](int tid) { if (tid == failing_worker) throw std::bad_alloc(); },
                       [&](int tid) { second.data()[tid] = 1; });
    }, nb::arg("failing_worker"), nb::arg("second"),
       "Run both phases on one worker an entry of `second` and mark there those that ran the second; a worker out of "
       "memory in the first must reach the caller.");
    m.def("fast_exp", &fast_exp, nb::arg("inputs"), "fast_exp over an array: the NEON lanes, then the scalar tail.");
    m.def("em_step",
          [](nb::ndarray<const float, nb::ndim<2>, nb::c_contig> log_liks, f64_1d state, f64_1d log_lengths,
             f64_1d unambig, double gdna_prior, double rna_prior, bool vbem, double log_rate, double n_all) {
              const size_t n = state.shape(0);
              const int k = static_cast<int>(n), last = n_all > 0 ? k - 1 : k;
              if (last < 2 || log_liks.shape(1) != n || log_lengths.shape(0) != n || unambig.shape(0) != n)
                  throw std::invalid_argument("em_step: every row and vector must have one entry a component");
              rigel::EmEquivClass ec;
              ec.n = static_cast<int64_t>(log_liks.shape(0));
              ec.k = k;
              for (int i = 0; i < k; ++i) ec.comp_idx.push_back(i);
              ec.ll_flat.assign(log_liks.data(), log_liks.data() + log_liks.size());
              ec.row_units.assign(static_cast<size_t>(ec.n), 1.0);
              std::vector<rigel::EmEquivClass> rows{ec};
              rigel::EStep estep(rows, nullptr);
              const rigel::IntergenicTerm ig{n_all > 0 ? k - 1 : -1, log_rate, n_all};
              const rigel::AggregatePrior prior{gdna_prior, rna_prior, last - 1, true, nullptr};
              const rigel::LocusEM em{estep, log_lengths.data(), unambig.data(), prior, ig, k, vbem, nullptr};
              std::vector<double> totals(n), next(n);
              const double objective =
                  em.step(state.data(), totals.data(), next.data(), true, em.rna_kl_weight(state.data()));
              return nb::make_tuple(objective, rigel::vec_to_ndarray(std::move(next)));
          },
          nb::arg("log_liks"), nb::arg("state"), nb::arg("log_lengths"), nb::arg("unambig"), nb::arg("gdna_prior"),
          nb::arg("rna_prior"), nb::arg("vbem"), nb::arg("log_rate") = 0.0, nb::arg("n_all") = 0.0,
          "(the objective at `state`, the state after one plain step) of units that may each come from any component. "
          "The gDNA component is the locus's last; a positive n_all adds the intergenic term after it.");
    m.def("extrapolate",
          [](f64_1d state0, f64_1d state1, f64_1d state2, bool vbem, double n_all) {
              const size_t n = state0.shape(0);
              if (n > static_cast<size_t>(std::numeric_limits<int>::max()) || n < (n_all > 0 ? 2u : 1u) ||
                  state1.shape(0) != n || state2.shape(0) != n)
                  throw std::invalid_argument("extrapolate: invalid state dimensions");
              const auto copy = [n](f64_1d x) { return std::vector<double>(x.data(), x.data() + n); };
              const rigel::IntergenicTerm ig{n_all > 0 ? static_cast<int>(n) - 1 : -1, 0.0, n_all};
              std::vector<rigel::EmEquivClass> rows;
              rigel::EStep estep(rows, nullptr);
              const rigel::AggregatePrior prior;
              const rigel::LocusEM em{estep, nullptr, nullptr, prior, ig, static_cast<int>(n), vbem, nullptr};
              std::vector<double> r(n), v(n), candidate(n);
              rigel::SquaremStats stats;
              const double step =
                  rigel::extrapolate(em, copy(state0), copy(state1), copy(state2), r, v, candidate, stats);
              return nb::make_tuple(rigel::vec_to_ndarray(std::move(candidate)), step);
          },
          nb::arg("state0"), nb::arg("state1"), nb::arg("state2"), nb::arg("vbem"), nb::arg("n_all") = 0.0,
          "Return the production jump and step length before stabilisation; a positive n_all adds a final M slot.");
    m.def("propose_squarem_step",
          [](double step, f64_1d state0, f64_1d r_vec, f64_1d v_vec, f64_1d state2, double floor, int ig_idx,
             double ig_upper, bool normalise) {
              const size_t n = state0.shape(0);
              if (r_vec.shape(0) != n || v_vec.shape(0) != n || state2.shape(0) != n)
                  throw std::invalid_argument("propose_squarem_step: all state vectors must share length");
              std::vector<double> s0(state0.data(), state0.data() + n);
              std::vector<double> rv(r_vec.data(), r_vec.data() + n);
              std::vector<double> vv(v_vec.data(), v_vec.data() + n);
              std::vector<double> s2(state2.data(), state2.data() + n);
              int backtracks = 0;
              const double accepted = rigel::propose_squarem_step(step, s0, rv, vv, s2, floor, backtracks, ig_idx,
                                                                      ig_upper, normalise);
              return nb::make_tuple(accepted, backtracks);
          },
          nb::arg("step"), nb::arg("state0"), nb::arg("r_vec"), nb::arg("v_vec"), nb::arg("state2"),
          nb::arg("floor") = 0.0, nb::arg("ig_idx") = -1, nb::arg("ig_upper") = 0.0, nb::arg("normalise") = false,
          "Shorten a SQUAREM step until its jump is feasible; returns (step, backtracks).");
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
    m.def("map_log_weights", [](f64_1d shares, f64_1d log_lengths) {
        const auto n = shares.size();
        if (n != log_lengths.size() || n > static_cast<size_t>(std::numeric_limits<int>::max()))
            throw std::invalid_argument("map_log_weights requires two equally sized vectors");
        std::vector<double> weights(n);
        rigel::map_log_weights(shares.data(), log_lengths.data(), static_cast<int>(n), {}, 0.0, weights.data());
        return rigel::vec_to_ndarray(std::move(weights));
    });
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
              if (ig_idx >= 0 && static_cast<size_t>(ig_idx) >= n)
                  throw std::invalid_argument("state_change: ig_idx out of range");
              std::vector<double> b(before.data(), before.data() + n);
              std::vector<double> a(after.data(), after.data() + n);
              return rigel::state_change(b, a, n_locus, ig_idx, ig_n_all, vbem);
          },
          nb::arg("before"), nb::arg("after"), nb::arg("n_locus"), nb::arg("ig_idx") = -1, nb::arg("ig_n_all") = 0.0,
          nb::arg("vbem") = true,
          "Compute L1 state change; returns +inf if a VBEM locus sum is non-finite.");
    m.def(
        "estep_lane_widths",
        [] {
            nb::list widths;
            for (int w : estep_lane_widths()) widths.append(w);
            return nb::tuple(widths);
        },
        "The E-step lane widths this build runs on this processor.");
    m.def("estep_class_sums", &estep_class_sums, nb::arg("log_liks"), nb::arg("comp_idx"), nb::arg("row_units"),
          nb::arg("log_weights"), nb::arg("lanes"),
          "One class's E-step column sums at a lane width: log_liks (n, k) float32, its k components, the units each "
          "row stands for and every component's log-weight.");
    m.attr("EM_LOG_EPSILON") = rigel::EM_LOG_EPSILON;
    m.attr("VBEM_SQUAREM_PRIOR_FLOOR") = rigel::VBEM_SQUAREM_PRIOR_FLOOR;
    m.attr("POSTERIOR_BLOCK_UNITS") = rigel::POSTERIOR_BLOCK_UNITS;
    m.attr("OBJECTIVE_BLOCK") = rigel::OBJECTIVE_BLOCK;
    m.attr("ROWS_PER_TASK") = rigel::ROWS_PER_TASK;
}
