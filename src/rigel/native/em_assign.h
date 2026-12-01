// em_assign.h — the locus EM's posterior assignment at the converged theta.
//
// FRACTIONAL scatters every unit's posterior as it stands. SAMPLE gives each unit to one component, count first: each
// component's fractional count in the locus (transcripts and gDNA alike) is rounded by largest remainder, then one pass
// draws each unit from its posterior re-weighted per candidate by (count still owed / posterior mass still to come). A
// unit whose candidates are all full keeps its most probable one (stranded) and a repair along augmenting paths puts
// every count back on target, or within one of its fractional count where the exact targets are unreachable. The
// result is feasible, not optimal: no candidate is dropped per fragment, and the repair ignores posteriors.
// Gate: tests/test_estimator.py (TestWholeCounts).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

#include "constants.h"
#include "em_locus.h"

namespace rigel {

// SplitMix64: a small deterministic PRNG, one stream per locus.
struct SplitMix64 {
    static constexpr uint64_t GAMMA = 0x9e3779b97f4a7c15ULL;  // 2^64/φ, the golden-ratio increment
    uint64_t state;

    explicit SplitMix64(uint64_t seed) : state(seed) {}

    // Stream `index` of a run's seed: each locus draws from its own.
    static SplitMix64 stream(uint64_t seed, uint64_t index) { return SplitMix64(seed ^ (index * GAMMA)); }

    uint64_t next() {
        state += GAMMA;
        uint64_t z = state;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    // A uniform double in [0, 1).
    double uniform() { return static_cast<double>(next() >> 11) * 0x1.0p-53; }
};

// One unit's posterior over its k candidates at the components' log-weights, into post[0, k). A unit no component can
// emit keeps all zeros and is assigned nothing, in either mode.
inline void unit_posterior(const LocalCandidate* c, int k, const std::vector<double>& log_weights, double* post) {
    std::fill(post, post + k, 0.0);
    double max_val = NEG_INF;
    for (int j = 0; j < k; ++j) max_val = std::max(max_val, c[j].log_lik + log_weights[c[j].local_comp]);
    if (max_val == NEG_INF) return;
    double sum_exp = 0.0;
    for (int j = 0; j < k; ++j) {
        post[j] = std::exp(c[j].log_lik + log_weights[c[j].local_comp] - max_val);
        sum_exp += post[j];
    }
    if (sum_exp > 0.0 && std::isfinite(sum_exp)) {
        double inv = 1.0 / sum_exp;
        for (int j = 0; j < k; ++j) post[j] *= inv;
    } else {
        std::fill(post, post + k, 0.0);
    }
}

// A locus's units at the converged weights, read a unit at a time: its candidates' components and count columns off
// the partition (`LocusRows`), and its posterior (`unit_posterior`). A posterior reads only its unit's row and the
// weights, so reading a unit again gives the same bits, and no pass holds a posterior per candidate. The views hold
// until the next `load`.
class UnitPosteriors {
public:
    UnitPosteriors(const LocusRows& rows, const std::vector<double>& log_weights)
        : rows_(rows), log_weights_(log_weights) {}

    int n_units() const noexcept { return rows_.n_units(); }

    /// Unit `ui`'s candidates and its posterior over them; returns how many candidates.
    int load(int ui) {
        const int k = rows_(ui, buf_);
        comps_.resize(static_cast<size_t>(k));
        cols_.resize(static_cast<size_t>(k));
        post_.resize(static_cast<size_t>(k));
        for (int j = 0; j < k; ++j) {
            comps_[j] = buf_[j].local_comp;
            cols_[j] = buf_[j].count_col;
        }
        unit_posterior(buf_.data(), k, log_weights_, post_.data());
        return k;
    }
    const int32_t* comps() const noexcept { return comps_.data(); }
    const uint8_t* cols() const noexcept { return cols_.data(); }
    const double* post() const noexcept { return post_.data(); }

private:
    const LocusRows& rows_;
    const std::vector<double>& log_weights_;
    std::vector<LocalCandidate> buf_;
    std::vector<int32_t> comps_;
    std::vector<uint8_t> cols_;
    std::vector<double> post_;
};

// SAMPLE's whole counts and the draw that meets them, over the locus's units read a unit at a time
// (`UnitPosteriors`). `choice[ui]` is the unit's candidate position, -1 for a unit with no posterior.
class WholeCountDraw {
public:
    WholeCountDraw(UnitPosteriors& units, int n_components)
        : units_(units), nc_(n_components), to_come_(nc_, 0.0), quota_(nc_, 0) {}

    // The unit just loaded, its `k` candidates' posterior mass toward each component's fractional count; every unit, in
    // order, before `run`.
    void add_unit(int k) {
        for (int j = 0; j < k; ++j) to_come_[units_.comps()[j]] += units_.post()[j];
        n_candidates_ += k;
    }

    // The counts rounded, the draw, then the repair of any count the stranded units leave off target.
    std::vector<int> run(SplitMix64& rng, int& stranded, int& unrepaired) {
        n_frac_ = to_come_;
        round_counts();
        draw(rng, stranded);
        unrepaired = 0;
        if (stranded > 0) repair(unrepaired);
        return std::move(choice_);
    }

private:
    int64_t count(int c) const { return static_cast<int64_t>(members_[c].size()); }

    // Each component's fractional count, rounded within the locus by largest remainder: the fractional counts sum to
    // the number of units with a posterior, an integer up to rounding.
    void round_counts() {
        double total = 0.0;
        int64_t floors = 0;
        for (int c = 0; c < nc_; ++c) {
            total += to_come_[c];
            quota_[c] = static_cast<int64_t>(std::floor(to_come_[c]));
            floors += quota_[c];
        }
        const int64_t short_by = std::llround(total) - floors;
        if (short_by <= 0) return;
        std::vector<int> order(nc_);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            double ra = to_come_[a] - std::floor(to_come_[a]);
            double rb = to_come_[b] - std::floor(to_come_[b]);
            if (ra != rb) return ra > rb;                                        // the largest remainder first
            if (to_come_[a] != to_come_[b]) return to_come_[a] > to_come_[b];    // a tie to the larger count
            return a < b;
        });
        for (int64_t i = 0; i < short_by && i < nc_; ++i) quota_[order[i]] += 1;
    }

    // Units in order, each from its own posterior re-weighted by (count owed / mass to come). A unit whose candidates
    // all hold their counts keeps its most probable one, for now, and is stranded.
    void draw(SplitMix64& rng, int& stranded) {
        std::vector<int64_t> owed(quota_);
        auto pull = [&](int32_t c) { return static_cast<double>(owed[c]) / std::max(to_come_[c], EM_LOG_EPSILON); };
        const int n_units = units_.n_units();
        stranded = 0;
        choice_.assign(n_units, -1);
        chosen_.assign(n_units, -1);
        for (int ui = 0; ui < n_units; ++ui) {
            const int k = units_.load(ui);
            const int32_t* comp = units_.comps();
            const double* post = units_.post();
            auto drawable_at = [&](int j) { return owed[comp[j]] > 0 && post[j] > 0.0; };
            bool has_posterior = false;
            double drawable = 0.0;
            for (int j = 0; j < k; ++j) {
                if (post[j] > 0.0) has_posterior = true;
                if (drawable_at(j)) drawable += post[j] * pull(comp[j]);
            }
            if (!has_posterior) continue;
            int pick = -1;
            if (drawable > 0.0) {
                double target = rng.uniform() * drawable, acc = 0.0;
                for (int j = 0; j < k; ++j) {
                    if (!drawable_at(j)) continue;
                    acc += post[j] * pull(comp[j]);
                    pick = j;   // the last drawable one, if rounding leaves target >= acc
                    if (target < acc) break;
                }
            } else {
                double best = -1.0;
                for (int j = 0; j < k; ++j) {
                    if (post[j] > best) { best = post[j]; pick = j; }
                }
                ++stranded;
            }
            choice_[ui] = pick;
            chosen_[ui] = comp[pick];
            owed[comp[pick]] -= 1;
            for (int j = 0; j < k; ++j) to_come_[comp[j]] -= post[j];
        }
    }

    // Puts the counts back on their rounded targets along augmenting paths. A path exists whenever the targets are
    // reachable at all; the units no path places are counted in `unrepaired`. Counts within one of every fractional
    // count are always reachable: the posterior is a fractional assignment inside [floor(n_c), ceil(n_c)], so by flow
    // integrality an integral one exists, and the same paths find it: counts above their ceiling shed, then counts
    // below their floor draw; each path fixes one unit of violation and creates none.
    void repair(int& unrepaired) {
        const int n_units = units_.n_units();
        read_support();
        members_.assign(nc_, {});
        slot_.assign(n_units, -1);
        for (int ui = 0; ui < n_units; ++ui) {
            if (choice_[ui] < 0) continue;
            const int c = chosen_[ui];
            slot_[ui] = static_cast<int>(members_[c].size());
            members_[c].push_back(ui);
        }
        seen_.assign(nc_, -1);
        via_unit_.assign(nc_, -1);
        via_pos_.assign(nc_, -1);
        from_comp_.assign(nc_, -1);
        shed_to(quota_);
        for (int c = 0; c < nc_; ++c) unrepaired += static_cast<int>(std::max<int64_t>(count(c) - quota_[c], 0));
        if (unrepaired == 0) return;
        std::vector<int64_t> lo(nc_), hi(nc_);
        for (int c = 0; c < nc_; ++c) {
            lo[c] = static_cast<int64_t>(std::floor(n_frac_[c]));
            hi[c] = static_cast<int64_t>(std::ceil(n_frac_[c]));
        }
        shed_to(hi);
        fill_to(lo);
    }

    // The repair's view of every unit: each candidate's component and whether its posterior is above zero, read off
    // the units once, when the locus needs a repair. Its searches walk this at a component and a bit a candidate, as
    // fast as they walked the posteriors, where reading each unit afresh would recompute its posterior at every visit.
    void read_support() {
        const int n_units = units_.n_units();
        support_offsets_.assign(static_cast<size_t>(n_units) + 1, 0);
        support_comps_.clear();
        support_comps_.reserve(static_cast<size_t>(n_candidates_));
        support_positive_.clear();
        support_positive_.reserve(static_cast<size_t>(n_candidates_));
        for (int ui = 0; ui < n_units; ++ui) {
            const int k = units_.load(ui);
            for (int j = 0; j < k; ++j) {
                support_comps_.push_back(units_.comps()[j]);
                support_positive_.push_back(units_.post()[j] > 0.0);
            }
            support_offsets_[ui + 1] = static_cast<int64_t>(support_comps_.size());
        }
    }

    // Unit ui moves to its candidate at position to_pos, which is component `to` (the search that found the move
    // knows it).
    void move(int ui, int to_pos, int to) {
        const int from = chosen_[ui];
        const int last = members_[from].back();
        members_[from][slot_[ui]] = last;
        slot_[last] = slot_[ui];
        members_[from].pop_back();
        slot_[ui] = static_cast<int>(members_[to].size());
        members_[to].push_back(ui);
        choice_[ui] = to_pos;
        chosen_[ui] = to;
    }

    // While a component holds more than its target, a breadth-first search links it to one below its target through
    // units that can move (each only to another of its own candidates with a posterior above zero), and moving the
    // chain puts one unit back.
    void shed_to(const std::vector<int64_t>& target) {
        for (int c0 = 0; c0 < nc_; ++c0) {
            while (count(c0) > target[c0]) {
                const int found = forward_path(c0, target);
                if (found < 0) break;   // no component under its target is reachable from c0
                for (int y = found; y != c0;) {
                    const int x = from_comp_[y];
                    move(via_unit_[y], via_pos_[y], y);
                    y = x;
                }
            }
        }
    }

    int forward_path(int c0, const std::vector<int64_t>& target) {
        ++search_;
        queue_.assign(1, c0);
        seen_[c0] = search_;
        for (size_t qi = 0; qi < queue_.size(); ++qi) {
            const int x = queue_[qi];
            for (int v : members_[x]) {
                const int64_t s = support_offsets_[v], e = support_offsets_[v + 1];
                for (int64_t i = s; i < e; ++i) {
                    const int y = support_comps_[i];
                    if (!support_positive_[i] || seen_[y] == search_) continue;
                    seen_[y] = search_;
                    from_comp_[y] = x;
                    via_unit_[y] = v;
                    via_pos_[y] = static_cast<int>(i - s);
                    if (count(y) < target[y]) return y;
                    queue_.push_back(y);
                }
            }
        }
        return -1;
    }

    // While a component holds fewer than its floor, a backward search through the units that could move into it finds
    // a component above its floor, and moving the chain brings one unit in.
    void fill_to(const std::vector<int64_t>& lo) {
        std::vector<std::vector<std::pair<int, int>>> into(nc_);   // component -> (unit, candidate position)
        for (int ui = 0; ui < units_.n_units(); ++ui) {
            const int64_t s = support_offsets_[ui];
            for (int64_t i = s; i < support_offsets_[ui + 1]; ++i)
                if (support_positive_[i]) into[support_comps_[i]].emplace_back(ui, static_cast<int>(i - s));
        }
        for (int c0 = 0; c0 < nc_; ++c0) {
            while (count(c0) < lo[c0]) {
                const int found = backward_path(c0, lo, into);
                if (found < 0) break;
                for (int x = found; x != c0;) {
                    const int y = from_comp_[x];
                    move(via_unit_[x], via_pos_[x], y);
                    x = y;
                }
            }
        }
    }

    int backward_path(int c0, const std::vector<int64_t>& lo, const std::vector<std::vector<std::pair<int, int>>>& into) {
        ++search_;
        queue_.assign(1, c0);
        seen_[c0] = search_;
        for (size_t qi = 0; qi < queue_.size(); ++qi) {
            const int y = queue_[qi];
            for (const auto& [v, pos] : into[y]) {
                if (choice_[v] < 0) continue;
                const int x = chosen_[v];
                if (seen_[x] == search_) continue;
                seen_[x] = search_;
                from_comp_[x] = y;        // v moves x -> y
                via_unit_[x] = v;
                via_pos_[x] = pos;
                if (count(x) > lo[x]) return x;
                queue_.push_back(x);
            }
        }
        return -1;
    }

    UnitPosteriors& units_;
    const int nc_;
    std::vector<double> to_come_;   // each component's posterior mass among the units not yet drawn
    std::vector<double> n_frac_;    // the fractional counts themselves
    std::vector<int64_t> quota_;
    std::vector<int> choice_;
    std::vector<int> chosen_;       // the component each unit's choice names, -1 where it has none
    int64_t n_candidates_ = 0;      // the locus's candidates, every unit's
    // the repair's view of the units (`read_support`): CSR over the units of each candidate's component, and whether
    // its posterior is above zero
    std::vector<int64_t> support_offsets_;
    std::vector<int32_t> support_comps_;
    std::vector<bool> support_positive_;
    // the repair's state: each component's units, each unit's place among them, and the searches' marks
    std::vector<std::vector<int>> members_;
    std::vector<int> slot_, seen_, via_unit_, via_pos_, from_comp_, queue_;
    int search_ = 0;
};

// The accumulators every locus's assignment adds into: the per-transcript count matrix (n_transcripts, n_cols), the
// per-transcript posterior sums the confidence metric reads (Σp² and Σp over the units assigned to it), the optional
// per-unit annotation and the optional per-unit class masses (nullptr when not requested), with the per-transcript flag
// that sorts a transcript component into a class.
struct AssignmentSinks {
    double* em_counts;
    double* posterior_sq_sum;
    double* posterior_mass;
    int n_transcripts;
    int n_cols;
    int32_t* winner_tid;
    float*   winner_post;
    int32_t* n_candidates;
    double*  class_mass;          // [unit][N_EM_CLASSES]
    const uint8_t* t_is_synthetic;
};

// A unit's posterior mass by class (`EM_CLASS_*`), from the posterior the assignment keeps (FRACTIONAL) or draws from
// (SAMPLE), into its row: a transcript component is annotated or nascent by its transcript's flag, then the locus's
// gDNA and the intergenic term. Under FRACTIONAL the class columns add up to the pools.
inline void add_class_mass(const LocusSubProblem& sub, const IntergenicTerm& ig, const int32_t* comps,
                           const double* post, int k, const AssignmentSinks& out, int at) {
    double* row = out.class_mass + static_cast<size_t>(N_EM_CLASSES) * static_cast<size_t>(at);
    for (int j = 0; j < k; ++j) {
        const int32_t comp = comps[j];
        int cls = comp == ig.idx ? EM_CLASS_INTERGENIC : EM_CLASS_GDNA;
        if (comp < sub.n_t) {
            cls = out.t_is_synthetic[sub.local_to_global_t[comp]] ? EM_CLASS_NASCENT : EM_CLASS_ANNOTATED;
        }
        row[cls] += post[j];
    }
}

// One locus's assigned mass: its transcript components (annotated transcripts and synthetic spans alike; the caller
// separates the two), its gDNA, and the intergenic term outside the locus; and SAMPLE's units the draw stranded and
// the repair could not place.
struct LocusAssignment {
    double rna = 0.0, gdna = 0.0, intergenic = 0.0;
    int stranded = 0, unrepaired = 0;
};

// A unit's annotation: its candidate count, and its winner (SAMPLE's draw; FRACTIONAL's most probable candidate) as a
// transcript or an EM_WINNER_* code with the winner's posterior.
inline void annotate_unit(const LocusSubProblem& sub, const IntergenicTerm& ig, const double* posteriors,
                          const int32_t* comps, int seg_len, int winner, bool fractional, const AssignmentSinks& out,
                          int at) {
    if (fractional) {
        double best_post = -1.0;
        for (int j = 0; j < seg_len; ++j) {
            if (posteriors[j] > best_post) {
                best_post = posteriors[j];
                winner = j;
            }
        }
    }
    out.n_candidates[at] = seg_len;
    if (winner < 0) {
        out.winner_tid[at] = EM_WINNER_NONE;
        out.winner_post[at] = 0.0f;
        return;
    }
    const int32_t comp = comps[winner];
    out.winner_tid[at] = comp < sub.n_t ? sub.local_to_global_t[comp]
                       : comp == ig.idx ? EM_WINNER_INTERGENIC
                       : EM_WINNER_GDNA;
    out.winner_post[at] = static_cast<float>(posteriors[winner]);
}

// A unit's posterior (FRACTIONAL) or its drawn candidate (SAMPLE) scattered into the accumulators and the locus's
// assigned mass.
inline void scatter_unit(const LocusSubProblem& sub, const IntergenicTerm& ig, const int32_t* comps,
                         const uint8_t* count_cols, const double* posteriors, int seg_len, int winner, bool fractional,
                         const AssignmentSinks& out, LocusAssignment& res) {
    for (int j = 0; j < seg_len; ++j) {
        const double p = fractional ? posteriors[j] : (j == winner ? 1.0 : 0.0);
        if (p == 0.0) continue;
        const int32_t comp = comps[j];
        if (comp < sub.n_t) {
            const int32_t global_t = sub.local_to_global_t[comp];
            const uint8_t col = count_cols[j];
            out.em_counts[global_t * out.n_cols + col] += p;
            res.rna += p;
            out.posterior_sq_sum[global_t] += posteriors[j] * posteriors[j];
            out.posterior_mass[global_t] += posteriors[j];
        } else if (comp == ig.idx) {
            res.intergenic += p;
        } else {
            res.gdna += p;
        }
    }
}

// Assign each unit's posterior at the converged theta and scatter it into the accumulators. The weights are MAP's
// E-step's at theta, whichever EM ran, a dead component's -inf (`converged_log_weights`), with the intergenic term's
// at the locus's converged data count. rng is this locus's stream (SAMPLE only); `unit_offset` is the locus's first
// unit in the per-unit annotation. Both modes read the units off the partition one at a time (`UnitPosteriors`):
// FRACTIONAL scatters each as it is read; SAMPLE reads them three times, for the fractional counts, for the draw and
// for the scatter, and a fourth for a repair (`read_support`), and never holds a posterior per candidate.
inline LocusAssignment assign_posteriors(const LocusSubProblem& sub, const LocusRows& rows, const double* theta,
                                         const IntergenicTerm& ig, double data_count, int assignment_mode,
                                         SplitMix64& rng, const AssignmentSinks& out, int unit_offset) {
    std::vector<double> log_weights(sub.n_components);
    converged_log_weights(theta, sub.log_eff_len.data(), sub.n_components, ig, data_count, log_weights.data());
    const bool fractional = assignment_mode == ASSIGN_FRACTIONAL;
    LocusAssignment res;
    UnitPosteriors units(rows, log_weights);

    if (fractional) {
        for (int ui = 0; ui < sub.n_local_units; ++ui) {
            const int k = units.load(ui);
            if (out.class_mass != nullptr)
                add_class_mass(sub, ig, units.comps(), units.post(), k, out, unit_offset + ui);
            if (k == 0) continue;
            if (out.winner_tid != nullptr)
                annotate_unit(sub, ig, units.post(), units.comps(), k, -1, true, out, unit_offset + ui);
            scatter_unit(sub, ig, units.comps(), units.cols(), units.post(), k, -1, true, out, res);
        }
        return res;
    }

    WholeCountDraw draw(units, sub.n_components);
    for (int ui = 0; ui < sub.n_local_units; ++ui) {
        const int k = units.load(ui);
        if (out.class_mass != nullptr) add_class_mass(sub, ig, units.comps(), units.post(), k, out, unit_offset + ui);
        draw.add_unit(k);
    }
    const std::vector<int> choice = draw.run(rng, res.stranded, res.unrepaired);
    for (int ui = 0; ui < sub.n_local_units; ++ui) {
        const int k = units.load(ui);
        if (k == 0) continue;
        const int winner = choice[ui];   // SAMPLE's candidate position within the unit
        if (out.winner_tid != nullptr)
            annotate_unit(sub, ig, units.post(), units.comps(), k, winner, false, out, unit_offset + ui);
        scatter_unit(sub, ig, units.comps(), units.cols(), units.post(), k, winner, false, out, res);
    }
    return res;
}

}  // namespace rigel
