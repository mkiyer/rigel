// em_solver.cpp — the locus EM's native module, `_em_impl`.
//
// One call solves every locus: its sub-problem (`em_locus.h`), its equivalence classes and E-step (`em_estep.h`),
// MAP-EM or VBEM under SQUAREM with the grouped calibration prior (`em_squarem.h`, `em_prior.h`), and the posterior
// assignment (`em_assign.h`). Beside it, the scatter that builds the loci's partitions (`em_scatter.h`) and the
// connected components that find the loci (`connected_components.h`).

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <ratio>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include "connected_components.h"
#include "constants.h"
#include "em_assign.h"
#include "em_estep.h"
#include "em_evidence.h"
#include "em_locus.h"
#include "em_map.h"
#include "em_prior.h"
#include "em_scatter.h"
#include "em_squarem.h"
#include "em_sum.h"
#include "ndarray_util.h"
#include "thread_pool.h"
#include "testing/bind_testing.h"

namespace nb = nanobind;
using namespace rigel;

namespace {

using f64_1d = Array1<double>;
using f64_2d = nb::ndarray<const double, nb::ndim<2>, nb::c_contig>;
using f64_1d_out = nb::ndarray<double, nb::ndim<1>, nb::c_contig>;
using f64_2d_out = nb::ndarray<double, nb::ndim<2>, nb::c_contig>;
using u8_1d = Array1<uint8_t>;

using hrclock = std::chrono::steady_clock;

// One locus's statistics (`emit_locus_stats`); a locus with nothing to solve keeps locus_idx -1 and has no row.
struct LocusProfile {
    int locus_idx = -1;
    int n_transcripts = 0;
    int64_t n_units = 0;
    int n_components = 0;        // n_t + 1, or n_t + 2 with the intergenic term
    int64_t n_equiv_classes = 0;
    int64_t ec_total_elements = 0; // sum of n*k across all ECs: the E-step's entries, each distinct row once
    int max_ec_width = 0;        // max k across ECs
    int64_t max_ec_depth = 0;    // max n (distinct rows) across ECs
    int estep_threads_used = 0, assignment_threads_used = 0;
    bool is_mega_locus = false;
    SquaremStats squarem;
    bool newton = false;
    map_fit::Stats map;
    map_fit::EvidenceStats evidence;
    double map_us = 0.0;
    LocusAssignment assignment;
    double gdna_eff_len = 1.0;
    // The marginal data log-likelihood at the converged theta (which fixed point is the MLE). With an intergenic term
    // it is the conditional one, without the Poisson count terms or the prior: not that objective.
    double final_data_loglik = 0.0;
    // Sub-phase wall times in microseconds
    double extract_us = 0.0, build_ec_us = 0.0, warm_start_us = 0.0, squarem_us = 0.0, assign_us = 0.0, total_us = 0.0;

    void describe_classes(const std::vector<EmEquivClass>& ec_data) {
        n_equiv_classes = static_cast<int64_t>(ec_data.size());
        for (const auto& ec : ec_data) {
            ec_total_elements += ec.n * static_cast<int64_t>(ec.k);
            max_ec_width = std::max(max_ec_width, ec.k);
            max_ec_depth = std::max(max_ec_depth, ec.n);
        }
    }

    nb::dict to_dict() const {
        nb::dict d;
        const bool ran_squarem = !newton || map.stop == map_fit::Stop::log_space_fallback;
        if (newton) {
            d["map_us"] = map_us;
            d["assignment_threads_used"] = assignment_threads_used;
            d["map_threads_used"] = assignment_threads_used;
            d["map_iterations"] = map.iterations;
            d["map_backtracks"] = map.backtracks;
            d["map_objective"] = !ran_squarem && std::isfinite(map.objective) ? nb::cast(map.objective) : nb::none();
            d["map_gap"] = !ran_squarem && std::isfinite(map.gap) ? nb::cast(map.gap) : nb::none();
            d["map_tied_transcripts"] = map.tied;
            d["map_tie_loss"] = map.tie_loss;
            d["map_stop_reason"] = map_fit::name(map.stop);
        }
        if (evidence.status != map_fit::Selection::off) {
            d["sparse_status"] = map_fit::name(evidence.status);
            d["sparse_seeds"] = evidence.seeds;
            d["sparse_refits"] = evidence.refits;
            d["sparse_local_tests"] = evidence.local_tests;
            d["sparse_unresolved"] = evidence.unresolved;
            d["sparse_removed"] = evidence.removed;
            d["sparse_grouped"] = evidence.grouped;
            d["sparse_active_removed"] = evidence.active_removed;
            d["sparse_loss_upper"] = evidence.loss_upper;
            d["sparse_objective"] = std::isfinite(evidence.objective) ? nb::cast(evidence.objective) : nb::none();
            d["sparse_tied_transcripts"] = evidence.tied;
            d["sparse_tie_loss"] = evidence.tie_loss;
            d["sparse_gap"] = std::isfinite(evidence.gap) ? nb::cast(evidence.gap) : nb::none();
        }
        d["locus_idx"] = locus_idx;
        d["n_rna_components"] = n_transcripts;
        d["n_em_fragments"] = n_units;
        d["n_components"] = n_components;
        d["n_equiv_classes"] = n_equiv_classes;
        d["ec_total_elements"] = ec_total_elements;
        d["max_ec_width"] = max_ec_width;
        d["max_ec_depth"] = max_ec_depth;
        d["squarem_iterations"] = squarem.iterations;
        d["squarem_stop_reason"] = !ran_squarem ? "not_run" :
                                    (squarem.converged ? "tolerance" : "iteration_limit");
        d["squarem_final_delta"] = squarem.final_delta;
        d["squarem_incoming_residual"] = ran_squarem ? nb::cast(squarem.incoming_residual) : nb::none();
        d["em_fixed_point_residual"] = squarem.fixed_point_residual;
        d["estep_threads_used"] = estep_threads_used;
        d["is_mega_locus"] = is_mega_locus;
        d["squarem_step_scale_mean"] = squarem.step_scale_mean();
        d["squarem_step_scale_max"] = squarem.step_scale_max;
        d["squarem_rejected_count"] = squarem.rejected;
        d["squarem_backtrack_count"] = squarem.backtracks;
        d["squarem_nonfinite_count"] = squarem.nonfinite;
        d["squarem_grouped_stabilization_fail_count"] = squarem.stabilization_fails;
        d["assignment_stranded"] = assignment.stranded;
        d["assignment_unrepaired"] = assignment.unrepaired;
        d["gdna_em_effective_length"] = gdna_eff_len;
        d["final_data_loglik"] = final_data_loglik;
        d["extract_us"] = extract_us;
        d["build_ec_us"] = build_ec_us;
        d["warm_start_us"] = warm_start_us;
        d["squarem_us"] = squarem_us;
        d["assign_us"] = assign_us;
        d["total_us"] = total_us;
        return d;
    }
};

// One thread's scratch, reused across the loci it solves.
struct LocusScratch {
    LocusSubProblem sub;
    std::vector<int32_t> local_map;   // global transcript -> local component, -1 between loci
    explicit LocusScratch(int n_transcripts) : local_map(static_cast<size_t>(n_transcripts), -1) {}
};

// Keep each ndarray itself alive until the last native read. Retaining
// only the Python partition is insufficient when an attribute supplies
// a temporary array. The native views remain cheap, non-owning spans.
struct PartitionArrays {
    nb::object source;
    Array1<int64_t> offsets;
    Array1<int32_t> t_indices;
    Array1<float> log_liks, coverage;
    nb::object packed_coverage;
    Array1<uint8_t> count_cols, gdna_excluded;
    Array1<float> gdna_log_liks, intergenic_log_liks;
    Array1<int32_t> transcripts;
};

struct PartitionBatch {
    std::vector<PartitionView> views;
    std::vector<PartitionArrays> arrays;
    std::vector<int64_t> named_by;
};

// Check the layout and establish transcript ownership under the GIL.
// Offset, candidate membership and column checks run over these pinned
// arrays on the solver pool, before any result is written.
PartitionBatch read_partitions(nb::list partitions, nb::list locus_transcript_indices, int n_transcripts_total) {
    using i64 = Array1<int64_t>;
    using i32 = Array1<int32_t>;
    using f32 = Array1<float>;
    using u8 = Array1<uint8_t>;
    PartitionBatch inputs;
    auto& views = inputs.views;
    views.resize(nb::len(partitions));
    inputs.arrays.reserve(views.size());
    if (nb::len(locus_transcript_indices) != views.size())
        throw std::invalid_argument("batch_locus_em_partitioned: one transcript list per locus partition");
    // the locus that holds each transcript: loci are disjoint, and a candidate is checked against its own locus's list
    auto& named_by = inputs.named_by;
    named_by.assign(static_cast<size_t>(n_transcripts_total), -1);
    for (size_t i = 0; i < views.size(); ++i) {
        const auto refuse = [i](const std::string& what) {
            throw std::invalid_argument("batch_locus_em_partitioned: locus " + std::to_string(i) + " " + what);
        };
        // by name: the four float arrays are two pairs of one shape and dtype, which a position would not tell apart
        const nb::object partition = partitions[i];
        const auto field = [&](const char* name) {
            // Fetch once. A descriptor may construct its value, and a
            // failing descriptor must retain its original exception.
            nb::object value = nb::none();
            try {
                value = nb::getattr(partition, name);
            } catch (const nb::python_error& error) {
                if (!error.matches(PyExc_AttributeError)) throw;
            }
            if (value.is_none()) refuse(std::string("has no array ") + name);
            return value;
        };
        const auto offsets = nb::cast<i64>(field("offsets"), false);
        const auto t_indices = nb::cast<i32>(field("t_indices"), false);
        const auto log_liks = nb::cast<f32>(field("log_liks"), false);
        const auto weights = field("coverage_weights");
        f32 coverage;
        nb::object packed;
        CoverageView coverage_view;
        if (nb::isinstance<PackedCoverage>(weights)) {
            packed = weights;
            coverage_view.packed = nb::cast<const PackedCoverage*>(packed, false);
        } else {
            coverage = nb::cast<f32>(weights, false);
            coverage_view.dense = coverage.data();
        }
        const size_t n_weights = coverage_view.packed ? coverage_view.packed->size() : coverage.shape(0);
        const auto count_cols = nb::cast<u8>(field("count_cols"), false);
        const auto gdna_excluded = nb::cast<u8>(field("gdna_excluded"), false);
        const auto gdna_log_liks = nb::cast<f32>(field("gdna_log_liks"), false);
        const auto intergenic_log_liks = nb::cast<f32>(field("intergenic_log_liks"), false);
        const auto transcripts = nb::cast<i32>(locus_transcript_indices[i], false);
        if (offsets.shape(0) < 2) refuse("holds no unit");
        const size_t units = offsets.shape(0) - 1;
        if (units > static_cast<size_t>(std::numeric_limits<int32_t>::max()))
            refuse("holds more units than the int32 per-locus index limit");
        const int64_t n_units = static_cast<int64_t>(units);
        const int64_t* off = offsets.data();
        if (off[0] != 0) refuse("has offsets that do not start at 0");
        // Pin the final bound here. Workers check both ends of every
        // range before touching its candidates, even at shard boundaries.
        if (off[n_units] < 0) refuse("has offsets that fall");
        if (static_cast<uint64_t>(off[n_units]) > std::numeric_limits<size_t>::max())
            refuse("has more candidates than fit in size_t");
        const size_t n_candidates = static_cast<size_t>(off[n_units]);
        if (t_indices.shape(0) != n_candidates || log_liks.shape(0) != n_candidates ||
            n_weights != n_candidates || count_cols.shape(0) != n_candidates)
            refuse("has a candidate array whose length is not its offsets' last");
        if (gdna_excluded.shape(0) != units || gdna_log_liks.shape(0) != units || intergenic_log_liks.shape(0) != units)
            refuse("has a unit array whose length is not its unit count");
        for (size_t k = 0; k < transcripts.shape(0); ++k) {
            const int32_t t = transcripts.data()[k];
            if (t < 0 || t >= n_transcripts_total)
                refuse("names transcript " + std::to_string(t) + ", outside the " + std::to_string(n_transcripts_total));
            const int64_t owner = named_by[static_cast<size_t>(t)];
            if (owner == static_cast<int64_t>(i)) refuse("names transcript " + std::to_string(t) + " twice");
            if (owner >= 0)
                refuse("names transcript " + std::to_string(t) + ", which locus " + std::to_string(owner) + " holds");
            named_by[static_cast<size_t>(t)] = static_cast<int64_t>(i);
            if (k > 0 && t < transcripts.data()[k - 1]) refuse("names its transcripts out of ascending order");
        }
        inputs.arrays.push_back({partition, offsets, t_indices, log_liks, coverage, packed, count_cols,
                                 gdna_excluded, gdna_log_liks, intergenic_log_liks, transcripts});
        PartitionView& v = views[i];
        v.offsets = off;
        v.t_indices = t_indices.data();
        v.log_liks = log_liks.data();
        v.coverage_wts = coverage_view;
        v.count_cols = count_cols.data();
        v.gdna_excluded = gdna_excluded.data();
        v.gdna_log_liks = gdna_log_liks.data();
        v.intergenic_log_liks = intergenic_log_liks.data();
        v.n_units = n_units;
        v.n_candidates = off[n_units];
        v.transcript_indices = transcripts.data();
        v.n_transcripts = static_cast<int>(transcripts.shape(0));
    }
    return inputs;
}

// Split even a single fused locus across all workers. Keep the earliest
// failure per worker and report the same first invalid unit as a
// serial walk, independent of scheduling.
void check_candidates(const PartitionBatch& inputs, int n_cols, ThreadPool* pool) {
    const int workers = pool ? pool->n_threads() : 1;
    using Failure = std::pair<size_t, std::string>;
    std::vector<Failure> failures(workers, {inputs.views.size(), {}});
    const auto check = [&](int tid) {
        for (size_t i = 0; i < inputs.views.size(); ++i) {
            const auto& v = inputs.views[i];
            const int64_t lo = v.n_units * tid / workers;
            const int64_t hi = v.n_units * (tid + 1) / workers;
            const auto fail = [&](std::string what) { failures[tid] = {i, std::move(what)}; };
            for (int64_t u = lo; u < hi; ++u) {
                const int64_t begin = v.offsets[u], end = v.offsets[u + 1];
                if (begin < 0 || end < begin || end > v.n_candidates)
                    return fail("has offsets that fall or exceed the candidate array");
                // Reserve two local component slots for gDNA and background.
                if (end - begin > std::numeric_limits<int>::max() - 2)
                    return fail("has a unit with too many candidates");
                for (int64_t j = begin; j < end; ++j) {
                    const int32_t t = v.t_indices[j];
                    if (t < 0 || static_cast<size_t>(t) >= inputs.named_by.size() ||
                        inputs.named_by[t] != static_cast<int64_t>(i))
                        return fail("has candidate transcript " + std::to_string(t) +
                                    ", which is not one of its transcripts");
                    if (j > begin && t <= v.t_indices[j - 1])
                        return fail("has a unit whose candidates are not in ascending transcript order");
                    if (v.count_cols[j] >= n_cols)
                        return fail("has count column " + std::to_string(v.count_cols[j]) + ", past its " +
                                    std::to_string(n_cols) + " columns");
                }
            }
        }
    };
    if (pool) pool->run_parallel(check);
    else check(0);

    const auto first = std::min_element(failures.begin(), failures.end(), [](const Failure& a, const Failure& b) {
        return a.first < b.first;
    });
    if (first->first < inputs.views.size())
        throw std::invalid_argument("batch_locus_em_partitioned: locus " + std::to_string(first->first) +
                                    " " + first->second);
}

// An undefined assignment code is refused: it would index the per-unit draw only ASSIGN_SAMPLE fills.
void check_assignment_mode(int assignment_mode) {
    if (assignment_mode != ASSIGN_FRACTIONAL && assignment_mode != ASSIGN_SAMPLE) {
        throw std::invalid_argument(
            "batch_locus_em_partitioned: assignment_mode must be ASSIGN_FRACTIONAL or ASSIGN_SAMPLE; got " +
            std::to_string(assignment_mode));
    }
}

void check_length(const f64_1d& a, size_t n, const char* what) {
    if (a.shape(0) != n)
        throw std::runtime_error(std::string("batch_locus_em_partitioned: ") + what + " length must equal n_loci");
}

// The loci heaviest first (work = max(candidates, units)), and how many lead the order as mega-loci: those with at
// least a thread's fair share of the work, solved one at a time with the E-step on every thread.
std::vector<int> schedule_loci(const std::vector<PartitionView>& views, int n_threads, int& mega_end) {
    const int n_loci = static_cast<int>(views.size());
    std::vector<int64_t> work(static_cast<size_t>(n_loci));
    int64_t total_work = 0;
    for (int li = 0; li < n_loci; ++li) {
        const size_t idx = static_cast<size_t>(li);
        work[idx] = std::max(views[idx].n_candidates, views[idx].n_units);
        if (work[idx] > std::numeric_limits<int64_t>::max() - total_work) {
            total_work = std::numeric_limits<int64_t>::max();
        } else {
            total_work += work[idx];
        }
    }
    std::vector<int> order(static_cast<size_t>(n_loci));
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        const int64_t wa = work[static_cast<size_t>(a)];
        const int64_t wb = work[static_cast<size_t>(b)];
        return wa != wb ? wa > wb : a < b;
    });
    mega_end = 0;
    if (n_threads <= 1 || total_work <= 0) return order;
    const int64_t fair_share = total_work / n_threads;
    while (mega_end < n_loci && work[static_cast<size_t>(order[static_cast<size_t>(mega_end)])] >= fair_share)
        ++mega_end;
    return order;
}

// The batch: every locus's inputs, the accumulators the assignment adds into, and each locus's totals.
struct BatchEM {
    PartitionBatch& inputs;
    const double* gdna_prior;      // per locus, pseudo-fragments
    const double* rna_prior;
    const double* gdna_eff_len;    // per locus, the gDNA component's capture-contracted effective length
    const double* t_eff_len;       // per transcript
    const double* t_rna_prior_weight;  // per transcript, or nullptr: the RNA prior follows the evidence
    std::vector<double> t_unambig_totals;   // per transcript, over its count columns
    int max_iterations, assignment_mode;
    double convergence_delta;
    bool use_vbem, use_newton, use_sparse;
    uint64_t rng_seed;
    double log_intergenic_rate;
    bool emit_locus_stats;
    AssignmentSinks sinks;
    std::vector<int64_t> unit_offsets;   // each locus's first unit in the per-unit annotation
    std::vector<double> locus_rna, locus_gdna, locus_ig;
    std::vector<LocusProfile> profiles;
    // One byte per locus, independent writes. No timers, extra E-step or
    // Python dictionaries are needed to report the run's stop count.
    std::vector<uint8_t> iteration_limit;
    std::vector<int32_t> map_groups;
    std::vector<map_fit::Stop> map_stops;
    std::vector<int32_t> sparse_groups;
    std::vector<uint8_t> sparse_removed;
    std::vector<map_fit::EvidenceStats> selections;

    // One locus, end to end: extract, classes, warm start, SQUAREM, assignment. `pool` runs the E-step on every
    // thread (a mega-locus), or is nullptr. The candidates stay on the partition, read a unit at a time (`LocusRows`),
    // and the classes are freed before the assignment: a locus holding most of a deep library's units is held as its
    // partition and its distinct rows, never as a second copy of every candidate.
    void solve(int li, LocusScratch& scratch, ThreadPool* pool, bool mega, bool release_warm) {
        auto now = [&] { return emit_locus_stats ? hrclock::now() : hrclock::time_point{}; };
        const auto t0 = now();
        const size_t l_idx = static_cast<size_t>(li);
        PartitionView& pv = inputs.views[l_idx];
        LocusSubProblem& sub = scratch.sub;
        extract_locus_sub_problem(sub, pv, gdna_eff_len[l_idx], t_unambig_totals.data(), t_eff_len,
                                  t_rna_prior_weight, std::isfinite(log_intergenic_rate));
        const LocusRows rows(sub, pv, scratch.local_map, pool);
        const auto t_extract = now();
        const IntergenicTerm ig = intergenic_term(sub, log_intergenic_rate);
        auto warm = sub.unambig_totals;
        std::vector<EmEquivClass> ec_data = build_equiv_classes(rows, ig.idx, warm);
        // Neither the solver nor the assignment uses the initial vote.
        // The largest partition can hold gigabytes of coverage weights.
        // Release it before allocating curvature and posterior buffers.
        pv.coverage_wts = {};
        if (release_warm) {
            nb::gil_scoped_acquire lock;
            inputs.arrays[l_idx].coverage = Array1<float>();
            inputs.arrays[l_idx].packed_coverage.reset();
        }
        const auto t_classes = now();

        const double* weights = sub.component_rna_prior_weight.empty() ? nullptr
                                                                        : sub.component_rna_prior_weight.data();
        AggregatePrior prior{gdna_prior[l_idx], rna_prior[l_idx], sub.gdna_idx, sub.has_gdna_candidate, weights};
        // With no DNA alternative the pooled RNA share is one. Cancel its
        // common MAP factor before adding start votes for viable but cold
        // transcripts. Scaling the other votes first would change their
        // relative sizes. VBEM and informative component weights still use it.
        if (!use_vbem && !prior.has_gdna_candidate && prior_weight_sum(prior, sub.n_components) <= EM_LOG_EPSILON)
            prior.rna_prior_fragments = 0;
        std::vector<double> init_counts(static_cast<size_t>(sub.n_components));
        apply_grouped_prior_update(warm.data(), nullptr, prior, init_counts.data(),
                                   ig.idx >= 0 ? ig.idx : sub.n_components);
        const auto t_warm = now();
        map_fit::Stats map;
        map_fit::EvidenceStats evidence;
        auto t_after_map = t_warm;
        const EMResult em = [&]() {
            if (use_newton) {
                map_fit::Problem problem(ec_data, sub, prior, ig, pool);
                auto fit = problem.solve(init_counts, max_iterations, sinks.t_is_synthetic);
                map = fit.stats;
                if (use_sparse) {
                    size_t work = fit.rate.size();
                    for (const auto& ec : ec_data) work += ec.ll_flat.size();
                    map_fit::Evidence selector(problem, sub, sinks.t_is_synthetic, max_iterations, fit, evidence, work);
                    map_fit::Fit replacement;
                    evidence.status = selector.select(replacement,
                                                       sparse_groups.empty() ? nullptr : sparse_groups.data(),
                                                       sparse_removed.empty() ? nullptr : sparse_removed.data());
                    selections[l_idx] = evidence;
                    if (evidence.status == map_fit::Selection::removed) fit = std::move(replacement);
                }
                if (!map_groups.empty())
                    for (auto [i, alias] : fit.aliases) map_groups[i] = alias;
                if (fit.valid)
                    return map_fit::read_out(std::move(fit), ec_data, sub, prior, ig, emit_locus_stats);
                map.stop = map_fit::Stop::log_space_fallback;
                t_after_map = now();
            }
            return run_squarem(ec_data, sub.log_eff_len.data(), sub.unambig_totals.data(), prior,
                               init_counts.data(), sub.n_components, max_iterations, convergence_delta,
                               use_vbem, pool, ig, emit_locus_stats);
        }();
        const auto t_em = now();
        const bool ran_squarem = !use_newton || map.stop == map_fit::Stop::log_space_fallback;
        if (use_newton) {
            map_stops[l_idx] = map.stop;
            if (!ran_squarem) t_after_map = t_em;
        }
        iteration_limit[l_idx] = ran_squarem ? !em.stats.converged : map.stop == map_fit::Stop::iteration_limit;
        LocusProfile* prof = emit_locus_stats ? &profiles[l_idx] : nullptr;
        if (prof != nullptr) {
            prof->newton = use_newton;
            prof->map = map;
            prof->evidence = evidence;
            // what the profile reads of the classes, before they go
            prof->describe_classes(ec_data);
            std::vector<double> lw(static_cast<size_t>(sub.n_components));
            map_log_weights(em.theta.data(), sub.log_eff_len.data(), sub.n_components, ig, em.data_count,
                                  lw.data());
            prof->final_data_loglik = marginal_data_loglik(ec_data, lw.data());
        }
        std::vector<EmEquivClass>().swap(ec_data);
        const auto t_profiled = now();
        SplitMix64 rng = SplitMix64::stream(rng_seed, static_cast<uint64_t>(li));
        const LocusAssignment assigned = assign_posteriors(sub, rows, em.theta.data(), ig, em.data_count,
                                                           assignment_mode, rng, sinks, unit_offsets[l_idx], pool);
        const auto t_assign = now();
        locus_rna[l_idx] = assigned.rna.value;
        locus_gdna[l_idx] = assigned.gdna.value;
        locus_ig[l_idx] = assigned.intergenic.value;
        if (prof == nullptr) return;

        auto us = [](auto a, auto b) { return std::chrono::duration<double, std::micro>(b - a).count(); };
        prof->locus_idx = li;
        prof->n_transcripts = pv.n_transcripts;
        prof->n_units = pv.n_units;
        prof->n_components = sub.n_components;
        prof->assignment_threads_used = pool != nullptr ? pool->n_threads() : 1;
        prof->estep_threads_used = ran_squarem ? prof->assignment_threads_used : 1;
        prof->is_mega_locus = mega;
        prof->squarem = em.stats;
        prof->assignment = assigned;
        prof->gdna_eff_len = gdna_eff_len[l_idx];
        prof->extract_us = us(t0, t_extract);
        prof->build_ec_us = us(t_extract, t_classes);
        prof->warm_start_us = us(t_classes, t_warm);
        prof->map_us = us(t_warm, t_after_map);
        prof->squarem_us = us(t_after_map, t_em);
        prof->assign_us = us(t_profiled, t_assign);
        prof->total_us = us(t0, t_assign);
    }

    // Every locus: the mega-loci first, one at a time with the E-step on the pool, then the rest pulled one at a time
    // by the pool's threads. One at a time because the order is heaviest first: a chunk would put the heaviest on one
    // worker. Which worker runs a locus changes no number: each locus has its own stream and its own totals.
    void solve_all(int n_threads, bool consume_coverage) {
        int mega_end = 0;
        const std::vector<int> order = schedule_loci(inputs.views, n_threads, mega_end);
        const size_t n_loci = order.size();
        const int n_transcripts = sinks.n_transcripts;
        std::unique_ptr<ThreadPool> pool = n_threads > 1 ? std::make_unique<ThreadPool>(n_threads) : nullptr;
        check_candidates(inputs, sinks.n_cols, pool.get());
        // Release the temporary ownership map before the solver's peak.
        std::vector<int64_t>().swap(inputs.named_by);
        if (consume_coverage) {
            // Only the internal one-shot pipeline transfers ownership.
            // Drop partition references after validation. The pinned handles
            // keep storage live until warm initialization has finished.
            nb::gil_scoped_acquire lock;
            for (auto& a : inputs.arrays) nb::setattr(a.source, "coverage_weights", nb::none());
        }
        {
            LocusScratch scratch(n_transcripts);
            for (int i = 0; i < mega_end; ++i)
                solve(order[static_cast<size_t>(i)], scratch, pool.get(), true, consume_coverage);
        }
        std::atomic<size_t> next{static_cast<size_t>(mega_end)};
        auto worker = [&](int) {
            LocusScratch scratch(n_transcripts);
            for (size_t i; (i = next.fetch_add(1, std::memory_order_relaxed)) < n_loci;)
                // Keep Python reference management on the calling thread.
                // Small concurrent loci release their arrays at batch exit.
                solve(order[i], scratch, nullptr, false, consume_coverage && !pool);
        };
        if (pool) pool->run_parallel(worker);
        else worker(0);
    }
};

// Each transcript's unambiguous total over its count columns.
std::vector<double> unambig_totals(const f64_2d& unambig_counts, int n_transcripts, int n_cols) {
    std::vector<double> sums(static_cast<size_t>(n_transcripts), 0.0);
    const size_t stride = static_cast<size_t>(n_cols);
    const double* data = unambig_counts.data();
    for (int t = 0; t < n_transcripts; ++t) {
        const double* row = data + static_cast<size_t>(t) * stride;
        double s = 0.0;
        for (int c = 0; c < n_cols; ++c) {
            if (!(std::isfinite(row[c]) && row[c] >= 0.0))
                throw std::invalid_argument(
                    "batch_locus_em_partitioned: unambig_counts holds a count that is negative or not finite");
            s += row[c];
        }
        if (!std::isfinite(s))
            throw std::invalid_argument("batch_locus_em_partitioned: unambig_counts row sum is not finite");
        sums[static_cast<size_t>(t)] = s;
    }
    return sums;
}

// Each locus's first unit in the per-unit annotation, and the total.
std::vector<int64_t> first_units(const std::vector<PartitionView>& views, int64_t& total_units) {
    std::vector<int64_t> first(views.size(), 0);
    total_units = 0;
    for (size_t li = 0; li < views.size(); ++li) {
        first[li] = total_units;
        if (views[li].n_units > std::numeric_limits<int64_t>::max() - total_units) {
            throw std::overflow_error("batch_locus_em_partitioned: total unit count overflows int64");
        }
        total_units += views[li].n_units;
    }
    return first;
}

// The per-unit annotation arrays, or None when not requested or empty.
template <typename T>
nb::object annotation(std::vector<T>& v) {
    if (v.empty()) return nb::none();
    return vec_to_ndarray(std::move(v));
}

nb::tuple batch_locus_em_partitioned(
    nb::list partitions,                // per locus, its partition (`LocusPartition`), its arrays read by name
    nb::list locus_transcript_indices,  // per locus, int32 transcript indices
    f64_1d locus_gdna_prior_count,      // per locus, the grouped calibration prior's pseudo-fragments
    f64_1d locus_rna_prior_count,
    f64_1d locus_gdna_eff_lens,         // per locus, the gDNA component's capture-contracted effective length
    f64_2d unambig_counts,              // per transcript and count column
    f64_1d t_eff_lens_arr,              // per transcript, the EM's capture-contracted effective length
    f64_1d t_rna_prior_weight_arr,      // per transcript, or empty: the RNA prior follows the current evidence
    f64_2d_out em_counts_out,           // the accumulators, added into
    f64_1d_out posterior_sq_sum_out,
    f64_1d_out posterior_mass_out,
    int max_iterations,
    double convergence_delta,
    bool use_vbem,
    int assignment_mode,
    uint64_t rng_seed,
    int n_threads,
    bool emit_locus_stats,
    bool emit_assignments,
    double intergenic_rate,             // fragments per start in the efficiencies' unit; 0 reads no intergenic term
    u8_1d t_is_synthetic_arr,          // per transcript, or empty: with it, every unit's class masses are returned
    nb::object run_stats,
    bool use_newton,
    bool emit_class_mass,
    bool use_sparse,
    bool consume_coverage,
    nb::object unit_group)
{
    check_assignment_mode(assignment_mode);
    if (use_sparse && !use_newton)
        throw std::invalid_argument("evidence removal requires the Newton MAP fit");
    if (use_newton && use_vbem)
        throw std::invalid_argument("Newton solves the MAP objective only");
    // The count matrix is the transcript axis and the column axis; every per-transcript array is checked against it
    // here, once, so the EM reads and writes every one unguarded.
    const size_t n_transcripts_sz = unambig_counts.shape(0);
    const size_t n_cols_sz = unambig_counts.shape(1);
    if (n_transcripts_sz > static_cast<size_t>(std::numeric_limits<int32_t>::max() - 2))
        throw std::overflow_error("batch_locus_em_partitioned: n_transcripts_total exceeds int32 component limit");
    if (n_cols_sz > static_cast<size_t>(std::numeric_limits<int>::max()))
        throw std::overflow_error("batch_locus_em_partitioned: n_cols exceeds int limit");
    const int n_transcripts_total = static_cast<int>(n_transcripts_sz);
    const int n_cols = static_cast<int>(n_cols_sz);
    const auto per_transcript = [&](size_t len, const char* name) {
        if (len != n_transcripts_sz)
            throw std::invalid_argument(std::string("batch_locus_em_partitioned: ") + name +
                                        " is not one per transcript");
    };
    per_transcript(t_eff_lens_arr.shape(0), "t_eff_lens");
    per_transcript(posterior_sq_sum_out.shape(0), "posterior_sq_sum_out");
    per_transcript(posterior_mass_out.shape(0), "posterior_mass_out");
    per_transcript(em_counts_out.shape(0), "em_counts_out");
    if (em_counts_out.shape(1) != n_cols_sz)
        throw std::invalid_argument("batch_locus_em_partitioned: em_counts_out's columns are not unambig_counts'");
    PartitionBatch inputs = read_partitions(partitions, locus_transcript_indices, n_transcripts_total);
    const auto& views = inputs.views;
    const size_t n_loci = views.size();
    if (n_loci > static_cast<size_t>(std::numeric_limits<int>::max()))
        throw std::overflow_error("batch_locus_em_partitioned: n_loci exceeds int limit");
    check_length(locus_gdna_eff_lens, n_loci, "locus_gdna_eff_lens");
    check_length(locus_gdna_prior_count, n_loci, "locus_gdna_prior_count");
    check_length(locus_rna_prior_count, n_loci, "locus_rna_prior_count");
    // A prior count is a count of pseudo-fragments: one that is not finite and nonnegative is the caller's error.
    for (const f64_1d* prior : {&locus_gdna_prior_count, &locus_rna_prior_count})
        for (size_t li = 0; li < n_loci; ++li)
            if (!(std::isfinite(prior->data()[li]) && prior->data()[li] >= 0.0))
                throw std::invalid_argument(
                    "batch_locus_em_partitioned: a locus prior count is negative or not finite");
    if (!(std::isfinite(intergenic_rate) && intergenic_rate >= 0.0))
        throw std::invalid_argument("batch_locus_em_partitioned: intergenic_rate must be finite and non-negative");
    auto totals = unambig_totals(unambig_counts, n_transcripts_total, n_cols);
    // Checked against the transcript axis, not the locus one: a wrong-axis array would index out of bounds, so it is
    // refused rather than resized.
    if (t_rna_prior_weight_arr.size() != 0 && t_rna_prior_weight_arr.shape(0) != n_transcripts_sz) {
        throw std::runtime_error(
            "batch_locus_em_partitioned: t_rna_prior_weight must be empty or of length n_transcripts_total");
    }
    if (use_sparse && t_is_synthetic_arr.size() != n_transcripts_sz)
        throw std::invalid_argument("evidence removal requires a synthetic mask for all transcripts");
    if (t_is_synthetic_arr.size() != 0 && t_is_synthetic_arr.shape(0) != n_transcripts_sz) {
        throw std::runtime_error(
            "batch_locus_em_partitioned: t_is_synthetic must be empty or of length n_transcripts_total");
    }

    int64_t total_units = 0;
    std::vector<int64_t> unit_offsets = first_units(views, total_units);
    const bool annotate = emit_assignments && total_units > 0;
    const bool classes = emit_class_mass && t_is_synthetic_arr.size() != 0 && total_units > 0;
    if ((annotate || classes) &&
        static_cast<uint64_t>(total_units) > static_cast<uint64_t>(std::numeric_limits<size_t>::max())) {
        throw std::overflow_error("batch_locus_em_partitioned: total unit count exceeds size_t");
    }
    const size_t total_units_sz = (annotate || classes) ? static_cast<size_t>(total_units) : 0;
    if (classes && total_units_sz > std::numeric_limits<size_t>::max() / static_cast<size_t>(N_EM_CLASSES)) {
        throw std::overflow_error("batch_locus_em_partitioned: class_mass allocation size overflows size_t");
    }
    std::vector<int32_t> winner_tid(annotate ? total_units_sz : 0, EM_WINNER_NONE);
    std::vector<float> winner_post(annotate ? total_units_sz : 0, 0.0f);
    std::vector<int32_t> n_candidates(annotate ? total_units_sz : 0, 0);
    // Every unit's class masses, in the per-unit annotation's row order, when the caller sorts the transcripts.
    std::vector<double> class_mass(classes ? static_cast<size_t>(N_EM_CLASSES) * total_units_sz : 0, 0.0);

    // Take a private, validated copy before releasing the GIL. These
    // bytes index an output column in the original partition order.
    std::vector<uint8_t> groups;
    std::vector<CompensatedSum> group_mass;
    if (!unit_group.is_none()) {
        if (assignment_mode != ASSIGN_FRACTIONAL || !emit_class_mass ||
            t_is_synthetic_arr.size() != n_transcripts_sz || run_stats.is_none())
            throw std::invalid_argument("unit_group requires fractional assignment, emit_class_mass, "
                                        "a synthetic mask and run_stats");
        u8_1d labels;
        if (!nb::try_cast(unit_group, labels, false))
            throw std::invalid_argument("unit_group must be a contiguous 1-D uint8 array");
        if (labels.shape(0) != static_cast<uint64_t>(total_units))
            throw std::invalid_argument("unit_group must have one per unit");
        if (total_units > 0) {
            groups.assign(labels.data(), labels.data() + labels.shape(0));
            if (std::any_of(groups.begin(), groups.end(), [](uint8_t x) { return x > 1; }))
                throw std::invalid_argument("each unit_group label must be 0 or 1");
        }
        group_mass.resize(2 * n_transcripts_sz);
    }

    BatchEM batch{inputs,
                  locus_gdna_prior_count.data(),
                  locus_rna_prior_count.data(),
                  locus_gdna_eff_lens.data(),
                  t_eff_lens_arr.data(),
                  t_rna_prior_weight_arr.size() == 0 ? nullptr : t_rna_prior_weight_arr.data(),
                  std::move(totals),
                  max_iterations,
                  assignment_mode,
                  convergence_delta,
                  use_vbem, use_newton, use_sparse,
                  rng_seed,
                  intergenic_rate > 0.0 ? std::log(intergenic_rate) : NEG_INF,
                  emit_locus_stats,
                  AssignmentSinks{em_counts_out.data(), posterior_sq_sum_out.data(), posterior_mass_out.data(),
                                  n_transcripts_total, n_cols, annotate ? winner_tid.data() : nullptr,
                                  annotate ? winner_post.data() : nullptr, annotate ? n_candidates.data() : nullptr,
                                  classes ? class_mass.data() : nullptr,
                                  t_is_synthetic_arr.size() ? t_is_synthetic_arr.data() : nullptr,
                                  groups.empty() ? nullptr : groups.data(),
                                  groups.empty() ? nullptr : group_mass.data()},
                  std::move(unit_offsets),
                  std::vector<double>(n_loci, 0.0),
                  std::vector<double>(n_loci, 0.0),
                  std::vector<double>(n_loci, 0.0),
                  std::vector<LocusProfile>(emit_locus_stats ? n_loci : 0),
                  std::vector<uint8_t>(n_loci, 0),
                  std::vector<int32_t>(use_newton && !run_stats.is_none() ? n_transcripts_sz : 0, -1),
                  std::vector<map_fit::Stop>(use_newton ? n_loci : 0),
                  std::vector<int32_t>(use_sparse && !run_stats.is_none() ? n_transcripts_sz : 0, -1),
                  std::vector<uint8_t>(use_sparse && !run_stats.is_none() ? n_transcripts_sz : 0, 0),
                  std::vector<map_fit::EvidenceStats>(use_sparse ? n_loci : 0)};
    {
        nb::gil_scoped_release release;
        batch.solve_all(thread_budget(n_threads), consume_coverage);
    }

    if (!run_stats.is_none()) {
        if (!unit_group.is_none()) {
            std::vector<double> sums;
            sums.reserve(group_mass.size());
            for (const auto& total : group_mass) sums.push_back(total.value);
            run_stats["group_mass"] = vec_to_ndarray(std::move(sums), {n_transcripts_sz, 2});
        }
        if (use_newton) {
            run_stats["map_groups"] = vec_to_ndarray(std::move(batch.map_groups));
            nb::dict stops;
            using map_fit::Stop;
            for (Stop reason : {Stop::certified, Stop::iteration_limit, Stop::stalled, Stop::stationary,
                                Stop::log_space_fallback}) {
                stops[map_fit::name(reason)] = std::count(batch.map_stops.begin(), batch.map_stops.end(), reason);
            }
            run_stats["map_stops"] = std::move(stops);
        }
        if (use_sparse) {
            run_stats["sparse_groups"] = vec_to_ndarray(std::move(batch.sparse_groups));
            run_stats["sparse_removed"] = vec_to_ndarray(std::move(batch.sparse_removed));
            nb::dict selections;
            using map_fit::Selection;
            for (auto outcome : {Selection::uncertified, Selection::retained, Selection::removed,
                                 Selection::inconclusive, Selection::over_budget, Selection::work_limit}) {
                selections[map_fit::name(outcome)] = std::count_if(
                    batch.selections.begin(), batch.selections.end(), [=](const auto& s) { return s.status == outcome; });
            }
            run_stats["sparse_loci"] = std::move(selections);
            using Stats = map_fit::EvidenceStats;
            const auto sum = [&](auto member) {
                int64_t n = 0;
                for (const auto& s : batch.selections) n += s.*member;
                return n;
            };
            nb::dict counts;
            counts["seeds"] = sum(&Stats::seeds);
            counts["unresolved"] = sum(&Stats::unresolved);
            counts["grouped"] = sum(&Stats::grouped);
            counts["removed"] = sum(&Stats::removed);
            counts["active_removed"] = sum(&Stats::active_removed);
            run_stats["sparse_transcripts"] = std::move(counts);
        }
        const auto& limited = batch.iteration_limit;
        run_stats["iteration_limit"] = std::count(limited.begin(), limited.end(), 1);
    }
    // Summed in locus order once the solve is done, never as the workers finish: an arrival-order sum re-associates
    // from run to run, so the reported total would not be one number.
    CompensatedSum total_gdna, total_ig;
    for (size_t li = 0; li < n_loci; ++li) {
        total_gdna.add(batch.locus_gdna[li]);
        total_ig.add(batch.locus_ig[li]);
    }
    // In locus order, so two runs write the same rows in the same order.
    nb::list stats;
    for (const LocusProfile& p : batch.profiles)
        if (p.locus_idx >= 0) stats.append(p.to_dict());
    nb::object class_masses = nb::none();
    if (classes) {
        class_masses = vec_to_ndarray(std::move(class_mass),
                                      {total_units_sz, static_cast<size_t>(N_EM_CLASSES)});
    }
    return nb::make_tuple(total_gdna.value, vec_to_ndarray(std::move(batch.locus_rna)),
                          vec_to_ndarray(std::move(batch.locus_gdna)), stats, annotation(winner_tid),
                          annotation(winner_post), annotation(n_candidates), total_ig.value, class_masses);
}

}  // namespace

NB_MODULE(_em_impl, m) {
    m.doc() = "The locus EM: every locus solved in one call, the partition scatter that builds the loci's arrays, and "
              "the connected components that find the loci.";

    m.def("build_partition_offsets", &build_partition_offsets, nb::arg("g_offsets"), nb::arg("locus_units"),
          nb::arg("n_loci"), "Build per-locus CSR offsets from global offsets and locus unit lists.");
    m.def("scatter_candidates_f32", &scatter_candidates<float>, nb::arg("global_arr"), nb::arg("g_offsets"),
          nb::arg("locus_units"), nb::arg("partition_offsets"), nb::arg("n_loci"), nb::arg("n_threads") = 1,
          "Scatter per-candidate float32 array into per-locus arrays.");
    m.def("scatter_candidates_i32", &scatter_candidates<int32_t>, nb::arg("global_arr"), nb::arg("g_offsets"),
          nb::arg("locus_units"), nb::arg("partition_offsets"), nb::arg("n_loci"), nb::arg("n_threads") = 1,
          "Scatter per-candidate int32 array into per-locus arrays.");
    m.def("scatter_candidates_u8", &scatter_candidates<uint8_t>, nb::arg("global_arr"), nb::arg("g_offsets"),
          nb::arg("locus_units"), nb::arg("partition_offsets"), nb::arg("n_loci"), nb::arg("n_threads") = 1,
          "Scatter per-candidate uint8 array into per-locus arrays.");
    m.def("scatter_units_f32", &scatter_units<float>, nb::arg("global_arr"), nb::arg("locus_units"),
          nb::arg("n_loci"), nb::arg("n_threads") = 1, "Scatter per-unit float32 array into per-locus arrays.");
    m.def("scatter_units_u8", &scatter_units<uint8_t>, nb::arg("global_arr"), nb::arg("locus_units"),
          nb::arg("n_loci"), nb::arg("n_threads") = 1, "Scatter per-unit uint8 array into per-locus arrays.");
    m.def("scatter_units_i64", &scatter_units<int64_t>, nb::arg("global_arr"), nb::arg("locus_units"),
          nb::arg("n_loci"), nb::arg("n_threads") = 1, "Scatter per-unit int64 array into per-locus arrays.");

    m.def("batch_locus_em_partitioned", &batch_locus_em_partitioned,
          nb::arg("partitions"),
          nb::arg("locus_transcript_indices"),
          nb::arg("locus_gdna_prior_count"),
          nb::arg("locus_rna_prior_count"),
          nb::arg("locus_gdna_eff_lens"),
          nb::arg("unambig_counts"),
          nb::arg("t_eff_lens"),
          nb::arg("t_rna_prior_weight"),
          nb::arg("em_counts_out").noconvert(),
          nb::arg("posterior_sq_sum_out").noconvert(),
          nb::arg("posterior_mass_out").noconvert(),
          nb::arg("max_iterations"),
          nb::arg("convergence_delta"),
          nb::arg("use_vbem"),
          nb::arg("assignment_mode"),
          nb::arg("rng_seed"),
          nb::arg("n_threads") = 0,
          nb::arg("emit_locus_stats") = false,
          nb::arg("emit_assignments") = false,
          nb::arg("intergenic_rate") = 0.0,
          nb::arg("t_is_synthetic"),
          nb::arg("run_stats").none() = nb::none(),
          nb::arg("use_newton") = false,
          nb::arg("emit_class_mass") = true,
          nb::arg("use_sparse") = false, nb::arg("consume_coverage") = false,
          nb::arg("unit_group").none() = nb::none(),
          "Run locus EM from per-locus partition data.\n\n"
          "Accepts one partition per locus (a LocusPartition), each array read by its name.\n"
          "If supplied, run_stats receives the number of loci that reached the iteration limit.\n"
          "With unit_group, it also receives group_mass, fractional EM counts by transcript and group (0, 1).\n"
          "Returns (total_gdna_em, locus_rna, locus_gdna, locus_stats,\n"
          " out_winner_tid, out_winner_post, out_n_candidates, total_intergenic_em, class_masses).\n"
          "\n"
          "locus_rna is the sum of posteriors assigned to any\n"
          "transcript-like component (annotated transcripts and synthetic spans);\n"
          "splitting into annotated transcripts vs synthetic spans is done by\n"
          "the Python caller.");

    m.def("connected_components", &connected_components, nb::arg("offsets"), nb::arg("t_indices"),
          nb::arg("n_transcripts"),
          "Find connected components of the fragment→transcript overlap graph.\n\n"
          "Uses union-find with path halving and union by rank.\n"
          "All candidates are direct transcript indices.\n"
          "Returns (n_comp, comp_t_offsets, comp_t_flat, comp_u_offsets,\n"
          "comp_u_flat) where the CSR pairs (offsets, flat) give sorted\n"
          "transcript indices and unit indices for each component.");

    // The assignment codes, the one definition rigel.estimator reads; batch_locus_em_partitioned refuses any other.
    m.attr("ASSIGN_FRACTIONAL") = ASSIGN_FRACTIONAL;
    m.attr("ASSIGN_SAMPLE") = ASSIGN_SAMPLE;
    m.attr("EM_WINNER_GDNA") = EM_WINNER_GDNA;
    m.attr("EM_WINNER_INTERGENIC") = EM_WINNER_INTERGENIC;
    nb::list class_names;
    for (int c = 0; c < N_EM_CLASSES; ++c) class_names.append(nb::none());
    class_names[EM_CLASS_ANNOTATED] = "annotated";
    class_names[EM_CLASS_NASCENT] = "nascent";
    class_names[EM_CLASS_GDNA] = "gdna";
    class_names[EM_CLASS_INTERGENIC] = "intergenic";
    m.attr("EM_CLASSES") = nb::tuple(class_names);

    rigel::bind_testing(m.def_submodule("testing", "The EM's kernels bound for the tests."));
}
