// em_locus.h — one locus's EM sub-problem: its components and its units' candidates.
//
// A locus has n_t transcript components (annotated transcripts and synthetic spans) in [0, n_t), one gDNA component
// at n_t, and, where some unit has a place outside every locus, the intergenic term at n_t + 1. The sub-problem is
// read from the locus's partition (the per-locus arrays `rigel.locus_partition` scatters) with every candidate
// remapped to its local component.
#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

#include "constants.h"
#include "packed_columns.h"
#include "thread_pool.h"

namespace rigel {

// The intergenic term: a fixed rate no locus parameter carries. A multimapper's place with no transcript candidate is
// in no locus, so its gDNA comes at the library's intergenic rate `λ` (fragments per start, in the unit the capture
// efficiencies are read in), beside the locus's components, whose absolute rates are `M θ_c / L̃_c`. `M` is the
// locus's own data count, re-estimated with θ: the maximiser of `Σ_u log(Σ_c M θ_c q_uc / L̃_c + λ b_u) + Σ_d log(M θ_d)
// − M` under the grouped prior on θ gives `M = Σ_u Σ_{c in locus} r_uc + N_det`. In the locus's frame the term is one
// more component, last, of weight `log λ − log M`; it takes no share of the prior and none of θ's normalisation, and
// its slot of the EM's state holds `M` so SQUAREM accelerates the two together: `M / N` under MAP, where the state is
// a share, and `M` under VBEM, where it is a count. A locus with no intergenic place has no such component.
struct IntergenicTerm {
    int    idx = -1;        // its component index, the last one; -1: the locus has none
    double log_rate = NEG_INF;
    double n_all = 0.0;     // the locus's fragments: its units with a candidate and its deterministic ones
};

// The intergenic column's weight, from the locus's data count `M`.
inline double intergenic_log_weight(const IntergenicTerm& ig, double data_count) {
    return ig.log_rate - std::log(std::max(data_count, EM_LOG_EPSILON));
}

// MAP and the final assignment use the same weights. Only a live
// component can emit. A zero share stays exactly zero even if the other
// candidates have extremely small likelihoods.
inline void map_log_weights(const double* theta, const double* log_eff_len, int n_components,
                            const IntergenicTerm& ig, double data_count, double* out) {
    const int n_locus = ig.idx >= 0 ? ig.idx : n_components;
    for (int c = 0; c < n_locus; ++c)
        out[c] = theta[c] > 0.0 ? std::log(theta[c]) - log_eff_len[c] : NEG_INF;
    if (ig.idx >= 0) out[ig.idx] = intergenic_log_weight(ig, data_count);
}

// A non-owning view. The owning partition pins either representation.
// Coverage is cleared after the canonical sort and warm-start vote.
template <typename Packed>
struct ColumnView {
    const float* dense = nullptr;
    const Packed* packed = nullptr;

    float operator[](size_t i) const noexcept {
        if (packed) return (*packed)[i];
        return dense ? dense[i] : 0.0f;
    }

    typename Packed::Reader reader(size_t start) const noexcept {
        return {packed, dense, start};
    }
};

// One locus's partition: its candidate CSR and per-unit arrays, and its transcripts.
struct PartitionView {
    const int64_t* offsets;
    const int32_t* t_indices;
    ColumnView<PackedLikelihoods> log_liks;
    ColumnView<PackedCoverage> coverage_wts;
    const uint8_t* count_cols;
    const uint8_t* gdna_excluded;
    const float*   gdna_log_liks;
    const float*   intergenic_log_liks;  // per unit; -inf where a unit has no intergenic place
    int64_t n_units;
    int64_t n_candidates;
    const int32_t* transcript_indices;   // the locus's transcripts (`Locus.transcript_indices`)
    int n_transcripts;
};

struct LocalCandidate {
    int32_t local_comp;
    float   log_lik;
    float   cov_wt;
    uint8_t count_col;
};

// One locus's sub-problem, reused across the loci a thread solves: its components, and its units' candidates read off
// the partition a unit at a time (`LocusRows`), never copied whole. A locus can hold most of a deep library's units
// (multimapping fragments, read across the genes' nascent spans, can fuse thousands of genes into one), and a whole
// copy of its candidates in double precision was the EM's largest allocation.
struct LocusSubProblem {
    int n_t;           // number of transcripts in locus
    int n_components;  // n_t + 1, or n_t + 2 with the intergenic term
    int gdna_idx;      // = n_t     (single gDNA component)
    int ig_idx = -1;   // = n_t + 1 when a unit has an intergenic place (the intergenic term), else -1
    int64_t n_local_units;
    int64_t n_units_with_candidates = 0;  // the units with any candidate, gDNA and intergenic included
    bool has_gdna_candidate = false;

    // Per-component
    std::vector<double>   unambig_totals;   // [n_components]
    std::vector<double>   log_eff_len;      // [n_components] log L̃ per component
    // [n_components] the RNA prior's allocation weight, remapped from the per-transcript lane; empty when the
    // caller supplies none, and the prior then follows the evidence.
    std::vector<double>   component_rna_prior_weight;

    std::vector<int32_t>  local_to_global_t; // [n_t]
};

// Which of unit ui's two locus-wide terms are among its candidates: the gDNA component when the unit is unspliced with
// a finite gDNA term, and the intergenic term when the locus has one (`ig_idx`) and the unit's place is finite. The one
// rule `unit_candidates` and the sub-problem's census of its units both read.
struct UnitTerms {
    bool gdna;
    bool intergenic;
};

inline UnitTerms unit_terms(const LocusSubProblem& sub, const PartitionView& pv, int64_t ui) {
    return {pv.gdna_excluded[ui] == 0 && std::isfinite(static_cast<double>(pv.gdna_log_liks[ui])),
            sub.ig_idx >= 0 && std::isfinite(static_cast<double>(pv.intergenic_log_liks[ui]))};
}

// Unit ui's candidates in buf, as local components: its transcripts that belong to the locus, then the gDNA component
// (n_t) and the intergenic term (n_t + 1) as `unit_terms` admits them. They are in component order, as the
// equivalence-class builder requires: the partition holds a unit's transcripts and the locus's in ascending order
// (`read_partitions` refuses any other), so their local components ascend, and the two terms are numbered after them.
// The scorer supplies log h_G(ell_f) and the non-length terms for gDNA; the EM applies the locus's -log L̃_gDNA.
// Returns how many there are.
inline int unit_candidates(const LocusSubProblem& sub, const PartitionView& pv, int64_t ui,
                           const std::vector<int32_t>& local_map, std::vector<LocalCandidate>& buf) {
    const int64_t p_start = pv.offsets[ui], p_end = pv.offsets[ui + 1];
    const UnitTerms terms = unit_terms(sub, pv, ui);
    buf.resize(static_cast<size_t>(p_end - p_start) + (terms.gdna ? 1u : 0u) + (terms.intergenic ? 1u : 0u));
    auto likelihood = pv.log_liks.reader(static_cast<size_t>(p_start));
    auto coverage = pv.coverage_wts.reader(static_cast<size_t>(p_start));
    int k = 0;
    for (int64_t j = p_start; j < p_end; ++j)  // every candidate is one of the locus's transcripts (read_partitions)
        buf[static_cast<size_t>(k++)] = {local_map[static_cast<size_t>(pv.t_indices[j])],
                                         likelihood.next(), coverage.next(), pv.count_cols[j]};
    if (terms.gdna) buf[static_cast<size_t>(k++)] = {sub.gdna_idx, pv.gdna_log_liks[ui], 1.0f, 0};
    if (terms.intergenic)
        buf[static_cast<size_t>(k++)] = {sub.ig_idx, pv.intergenic_log_liks[ui], 1.0f, 0};
    return k;
}

// One int32 per unit. Group by candidate set, then by likelihood, then by
// warm-start and assignment inputs. Equal keys are interchangeable for counts.
// Keep their original relative order for the per-record assignment stream.
inline std::vector<int32_t> canonical_units(const LocusSubProblem& sub, const PartitionView& pv,
                                              ThreadPool* pool) {
    std::vector<int32_t> order(static_cast<size_t>(pv.n_units));
    std::iota(order.begin(), order.end(), 0);
    const auto less = [&](int32_t a, int32_t b) {
        const int64_t x = pv.offsets[a], y = pv.offsets[b];
        const int64_t n = pv.offsets[a + 1] - x, m = pv.offsets[b + 1] - y;
        if (n != m) return n < m;
        // Equal candidate sets are common. Use a bulk equality test,
        // but order different sets by integer value, never by byte order.
        if (n && !std::equal(pv.t_indices + x, pv.t_indices + x + n, pv.t_indices + y))
            return std::lexicographical_compare(pv.t_indices + x, pv.t_indices + x + n,
                                                pv.t_indices + y, pv.t_indices + y + n);
        const UnitTerms ta = unit_terms(sub, pv, a), tb = unit_terms(sub, pv, b);
        if (ta.gdna != tb.gdna) return ta.gdna < tb.gdna;
        if (ta.intergenic != tb.intergenic) return ta.intergenic < tb.intergenic;
        if (const auto* scores = pv.log_liks.packed) {
            const int cmp = scores->compare_runs(x, y, n);
            if (cmp) return cmp < 0;
        } else {
            for (int64_t j = 0; j < n; ++j) {
                const auto l = score_bits(pv.log_liks[x + j]), r = score_bits(pv.log_liks[y + j]);
                if (l != r) return l < r;
            }
        }
        if (ta.gdna) {
            const auto l = score_bits(pv.gdna_log_liks[a]), r = score_bits(pv.gdna_log_liks[b]);
            if (l != r) return l < r;
        }
        if (ta.intergenic) {
            const auto l = score_bits(pv.intergenic_log_liks[a]), r = score_bits(pv.intergenic_log_liks[b]);
            if (l != r) return l < r;
        }
        // On two coverage plateaus the only remaining key is the
        // unsigned byte label at each position, then the row number.
        const auto* weights = pv.coverage_wts.packed;
        if (n && weights && weights->all_ones(x, n) && weights->all_ones(y, n)) {
            const int cmp = std::memcmp(pv.count_cols + x, pv.count_cols + y, n);
            if (cmp) return cmp < 0;
        } else {
            for (int64_t j = 0; j < n; ++j) {
                const auto l = score_bits(pv.coverage_wts[x + j]), r = score_bits(pv.coverage_wts[y + j]);
                if (l != r) return l < r;
                if (pv.count_cols[x + j] != pv.count_cols[y + j]) return pv.count_cols[x + j] < pv.count_cols[y + j];
            }
        }
        return a < b;
    };
    if (std::is_sorted(order.begin(), order.end(), less)) return order;
    if (!pool || order.size() < 32768) {
        std::sort(order.begin(), order.end(), less);
        return order;
    }

    // A monotone prefix of the exact key makes the buckets independent.
    // This avoids repeated merges over hundreds of millions of scattered
    // candidates. The overflow bucket must contain *all* widths >= 127,
    // since the first transcript breaks ties only at the same width.
    constexpr int64_t widths = 128;
    const size_t slices = order.size() < 524288 ? 16 : 512;
    const size_t bins = widths * slices;
    const int64_t range = pv.n_transcripts ? int64_t{1} + pv.transcript_indices[pv.n_transcripts - 1] : 1;
    const auto bucket = [&](size_t unit) -> size_t {
        const int64_t start = pv.offsets[unit];
        const int64_t width = pv.offsets[unit + 1] - start;
        if (!width) return 0;
        if (width >= widths - 1) return bins - 1;
        return width * slices + pv.t_indices[start] * slices / range;
    };
    std::vector<size_t> ends(bins + 1);
    for (size_t i = 0; i < order.size(); ++i) ++ends[bucket(i) + 1];
    std::partial_sum(ends.begin(), ends.end(), ends.begin());
    for (size_t i = 0; i < order.size(); ++i) order[ends[bucket(i)]++] = static_cast<int32_t>(i);

    // Large families can dominate a library. Start the longest runs
    // first. The final key (input position) makes every sort unambiguous.
    std::vector<std::pair<size_t, size_t>> runs;
    size_t lo = 0;
    for (size_t i = 0; i < bins; ++i) {
        if (ends[i] > lo + 1) runs.emplace_back(ends[i] - lo, lo);
        lo = ends[i];
    }
    std::sort(runs.rbegin(), runs.rend());
    std::atomic<size_t> cursor{0};
    pool->run_parallel([&](int) {
        for (;;) {
            const auto task = cursor.fetch_add(1, std::memory_order_relaxed);
            if (task >= runs.size()) return;
            const auto [count, start] = runs[task];
            std::sort(order.begin() + start, order.begin() + start + count, less);
        }
    });
    return order;
}

// A locus's units' candidates read off its partition a unit at a time, as `unit_candidates` gives them. The caller's
// `local_map` holds the locus's transcripts while this lives and is -1 everywhere again when it goes.
class LocusRows {
public:
    LocusRows(const LocusSubProblem& sub, const PartitionView& pv, std::vector<int32_t>& local_map,
              ThreadPool* pool = nullptr)
        : sub_(sub), pv_(pv), local_map_(local_map), order_(canonical_units(sub, pv, pool)) {
        for (int i = 0; i < pv.n_transcripts; ++i) local_map_[static_cast<size_t>(pv.transcript_indices[i])] = i;
    }
    ~LocusRows() {
        for (int i = 0; i < pv_.n_transcripts; ++i) local_map_[static_cast<size_t>(pv_.transcript_indices[i])] = -1;
    }
    LocusRows(const LocusRows&) = delete;
    LocusRows& operator=(const LocusRows&) = delete;

    int64_t n_units() const noexcept { return pv_.n_units; }
    int64_t source(int64_t ui) const noexcept { return order_[static_cast<size_t>(ui)]; }
    /// How many candidates unit `ui` has, as `operator()` would give them.
    int count(int64_t ui) const {
        const UnitTerms t = terms(ui);
        return n_transcripts(ui) + (t.gdna ? 1 : 0) + (t.intergenic ? 1 : 0);
    }
    /// Unit `ui`'s candidates into `buf`, in component order; returns how many.
    int operator()(int64_t ui, std::vector<LocalCandidate>& buf) const {
        return unit_candidates(sub_, pv_, source(ui), local_map_, buf);
    }
    /// Unit `ui`'s candidate at position j, of `operator()`'s order, as a local component: read off the partition,
    /// with `n_transcripts` the unit's transcripts and `terms` its `unit_terms`.
    int32_t component(int64_t ui, int j, int n_transcripts, UnitTerms terms) const {
        if (j < n_transcripts) return local_map_[static_cast<size_t>(pv_.t_indices[pv_.offsets[source(ui)] + j])];
        return j == n_transcripts && terms.gdna ? sub_.gdna_idx : sub_.ig_idx;
    }
    int n_transcripts(int64_t ui) const {
        const int64_t i = source(ui);
        return static_cast<int>(pv_.offsets[i + 1] - pv_.offsets[i]);
    }
    UnitTerms terms(int64_t ui) const { return unit_terms(sub_, pv_, source(ui)); }

private:
    const LocusSubProblem& sub_;
    const PartitionView& pv_;
    std::vector<int32_t>& local_map_;
    std::vector<int32_t> order_;
};

// The per-component arrays: each transcript's global index, unambiguous total, RNA prior weight (empty when the caller
// supplies none; the gDNA component is no recipient and keeps 0) and log effective length. A component's yield enters
// unfloored: a yield of 0 is a component with no start position, which cannot emit, so +inf here is -inf in every
// E-step weight, and a row no component can emit is skipped.
inline void fill_components(LocusSubProblem& sub, const PartitionView& pv, double gdna_eff_len,
                            const double* all_unambig_row_sums, const double* all_t_eff_lens,
                            const double* all_t_rna_prior_weight) {
    const int n_t = sub.n_t, nc = sub.n_components;
    const int32_t* t_arr = pv.transcript_indices;
    const double inf = std::numeric_limits<double>::infinity();
    sub.local_to_global_t.assign(t_arr, t_arr + n_t);
    sub.unambig_totals.assign(static_cast<size_t>(nc), 0.0);
    sub.log_eff_len.assign(static_cast<size_t>(nc), 0.0);
    sub.component_rna_prior_weight.clear();
    if (all_t_rna_prior_weight != nullptr) sub.component_rna_prior_weight.assign(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < n_t; ++i) {
        const size_t t_idx = static_cast<size_t>(t_arr[i]);
        sub.unambig_totals[static_cast<size_t>(i)] = all_unambig_row_sums[t_idx];
        if (all_t_rna_prior_weight != nullptr)
            sub.component_rna_prior_weight[static_cast<size_t>(i)] = all_t_rna_prior_weight[t_idx];
        const double eff_len = all_t_eff_lens[t_idx];
        sub.log_eff_len[static_cast<size_t>(i)] = eff_len > 0.0 ? std::log(eff_len) : inf;
    }
    // gDNA: the locus's capture-contracted effective length (uncontracted off capture), as for the RNA ones.
    sub.log_eff_len[static_cast<size_t>(sub.gdna_idx)] = gdna_eff_len > 0.0 ? std::log(gdna_eff_len) : inf;
}

// Extract one locus's sub-problem from its partition: its components and what its candidates say of it as a whole.
// `all_t_eff_lens` is the EM's capture-contracted effective length per transcript (computed in Python) and
// `gdna_eff_len` the locus's gDNA counterpart. When `allow_intergenic` is false (e.g. intergenic rate 0), no
// intergenic component is created even if units carry finite intergenic log-likelihoods. The candidates themselves
// stay on the partition (`LocusRows`).
inline void extract_locus_sub_problem(LocusSubProblem& sub, const PartitionView& pv, double gdna_eff_len,
                                      const double* all_unambig_row_sums, const double* all_t_eff_lens,
                                      const double* all_t_rna_prior_weight, bool allow_intergenic = true) {
    const int n_t = pv.n_transcripts;
    bool any_intergenic = false;
    if (allow_intergenic) {
        for (int64_t ui = 0; ui < pv.n_units && !any_intergenic; ++ui)
            any_intergenic = std::isfinite(static_cast<double>(pv.intergenic_log_liks[ui]));
    }
    sub.n_t = n_t;
    sub.n_local_units = pv.n_units;
    sub.gdna_idx = n_t;
    sub.ig_idx = any_intergenic ? n_t + 1 : -1;
    sub.n_components = n_t + (any_intergenic ? 2 : 1);
    // What the candidates say of the locus as a whole, by the rule `unit_candidates` reads each unit with
    // (`unit_terms`): is any unit's gDNA term a candidate, and how many units hold any candidate
    sub.has_gdna_candidate = false;
    sub.n_units_with_candidates = 0;
    for (int64_t ui = 0; ui < pv.n_units; ++ui) {
        const UnitTerms terms = unit_terms(sub, pv, ui);
        sub.has_gdna_candidate = sub.has_gdna_candidate || terms.gdna;
        if (pv.offsets[ui + 1] > pv.offsets[ui] || terms.gdna || terms.intergenic) ++sub.n_units_with_candidates;
    }
    fill_components(sub, pv, gdna_eff_len, all_unambig_row_sums, all_t_eff_lens, all_t_rna_prior_weight);
}

// The locus's intergenic term, when a unit has an intergenic place: its component, the library's log rate, and N.
inline IntergenicTerm intergenic_term(const LocusSubProblem& sub, double log_rate) {
    IntergenicTerm ig;
    if (sub.ig_idx < 0) return ig;
    ig.idx = sub.ig_idx;
    ig.log_rate = log_rate;
    double n_all = static_cast<double>(sub.n_units_with_candidates);
    for (int c = 0; c < sub.n_components; ++c) n_all += sub.unambig_totals[static_cast<size_t>(c)];
    ig.n_all = n_all;
    return ig;
}

}  // namespace rigel
