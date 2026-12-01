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
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

#include "constants.h"
#include "em_locus.h"
#include "thread_pool.h"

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

// A locus's units at the converged weights: each unit's candidates' components and count columns off the partition
// (`LocusRows`), and its posterior (`unit_posterior`). A posterior reads only its unit's row and the weights, so it
// is the same bits wherever it is computed. `for_each` hands every unit to its caller in unit order; with a pool, the
// posteriors of a block of units are computed on every thread first, and the caller reads them in order, so every sum
// the caller forms is formed in the same order as without one. No pass holds a posterior per candidate of the locus.
class UnitPosteriors {
public:
    UnitPosteriors(const LocusRows& rows, const std::vector<double>& log_weights, ThreadPool* pool)
        : rows_(rows), log_weights_(log_weights), pool_(pool) {}

    int n_units() const noexcept { return rows_.n_units(); }
    ThreadPool* pool() const noexcept { return pool_; }

    /// fn(ui, k, comps, cols, post) for every unit in order: its k candidates' components, count columns and posterior.
    template <class Fn>
    void for_each(Fn&& fn) {
        const int n = n_units();
        if (pool_ == nullptr) {
            Unit u;
            for (int ui = 0; ui < n; ++ui) {
                const int k = u.load(rows_, log_weights_, ui);
                fn(ui, k, u.comps.data(), u.cols.data(), u.post.data());
            }
            return;
        }
        const int n_threads = pool_->n_threads();
        threads_.resize(static_cast<size_t>(n_threads));
        for (int first = 0; first < n; first += POSTERIOR_BLOCK_UNITS) {
            const int last = std::min(n, first + POSTERIOR_BLOCK_UNITS);
            offsets_.assign(1, 0);
            for (int ui = first; ui < last; ++ui) offsets_.push_back(offsets_.back() + rows_.count(ui));
            const int64_t total = offsets_.back();
            comps_.resize(static_cast<size_t>(total));
            cols_.resize(static_cast<size_t>(total));
            post_.resize(static_cast<size_t>(total));
            // each thread a run of units holding about its share of the block's candidates
            const int size = last - first;
            const auto start = [&](int t) {
                if (t == n_threads) return size;
                const int64_t share = total * t / n_threads;
                return static_cast<int>(std::lower_bound(offsets_.begin(), offsets_.begin() + size, share) -
                                        offsets_.begin());
            };
            pool_->run_parallel([&](int tid) {
                const int lo = start(tid), hi = start(tid + 1);
                Unit& u = threads_[tid];
                for (int b = lo; b < hi; ++b) {
                    const int k = u.load(rows_, log_weights_, first + b);
                    const int64_t o = offsets_[b];
                    std::copy(u.comps.begin(), u.comps.begin() + k, comps_.begin() + o);
                    std::copy(u.cols.begin(), u.cols.begin() + k, cols_.begin() + o);
                    std::copy(u.post.begin(), u.post.begin() + k, post_.begin() + o);
                }
            });
            for (int b = 0; b < size; ++b) {
                const int64_t o = offsets_[b];
                const int k = static_cast<int>(offsets_[b + 1] - o);
                fn(first + b, k, comps_.data() + o, cols_.data() + o, post_.data() + o);
            }
        }
    }

private:
    // One unit's candidates and posterior, a thread's own
    struct Unit {
        std::vector<LocalCandidate> buf;
        std::vector<int32_t> comps;
        std::vector<uint8_t> cols;
        std::vector<double> post;
        int load(const LocusRows& rows, const std::vector<double>& log_weights, int ui) {
            const int k = rows(ui, buf);
            comps.resize(static_cast<size_t>(k));
            cols.resize(static_cast<size_t>(k));
            post.resize(static_cast<size_t>(k));
            for (int j = 0; j < k; ++j) {
                comps[j] = buf[j].local_comp;
                cols[j] = buf[j].count_col;
            }
            unit_posterior(buf.data(), k, log_weights, post.data());
            return k;
        }
    };

    const LocusRows& rows_;
    const std::vector<double>& log_weights_;
    ThreadPool* pool_;
    std::vector<Unit> threads_;
    std::vector<int64_t> offsets_;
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

    // A unit's `k` candidates' posterior mass toward each component's fractional count; every unit, in order, before
    // `run`.
    void add_unit(int k, const int32_t* comps, const double* post) {
        for (int j = 0; j < k; ++j) to_come_[comps[j]] += post[j];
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
        units_.for_each([&](int ui, int k, const int32_t* comp, const uint8_t*, const double* post) {
            auto drawable_at = [&](int j) { return owed[comp[j]] > 0 && post[j] > 0.0; };
            bool has_posterior = false;
            double drawable = 0.0;
            for (int j = 0; j < k; ++j) {
                if (post[j] > 0.0) has_posterior = true;
                if (drawable_at(j)) drawable += post[j] * pull(comp[j]);
            }
            if (!has_posterior) return;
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
        });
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
        layer_.assign(nc_, -1);
        arc_unit_.assign(nc_, 0);
        arc_pos_.assign(nc_, 0);
        balance(quota_);
        for (int c = 0; c < nc_; ++c) unrepaired += static_cast<int>(std::max<int64_t>(count(c) - quota_[c], 0));
        if (unrepaired == 0) return;
        std::vector<int64_t> lo(nc_), hi(nc_);
        for (int c = 0; c < nc_; ++c) {
            lo[c] = static_cast<int64_t>(std::floor(n_frac_[c]));
            hi[c] = static_cast<int64_t>(std::ceil(n_frac_[c]));
        }
        balance(hi);
        balance(lo);
    }

    // The repair's view of every unit: each candidate's component and whether its posterior is above zero, read off
    // the units once, when the locus needs a repair. Its searches walk this at a component and a bit a candidate, as
    // fast as they walked the posteriors, where reading each unit afresh would recompute its posterior at every visit.
    void read_support() {
        const int n_units = units_.n_units();
        support_offsets_.assign(static_cast<size_t>(n_units) + 1, 0);
        support_.clear();
        support_.reserve(static_cast<size_t>(n_candidates_));
        units_.for_each([&](int ui, int k, const int32_t* comps, const uint8_t*, const double* post) {
            for (int j = 0; j < k; ++j) support_.push_back(post[j] > 0.0 ? comps[j] : ~comps[j]);
            support_offsets_[ui + 1] = static_cast<int64_t>(support_.size());
        });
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

    // Moves units from the components above `target` to the components below it until none below it can be reached
    // from one above: Dinic's method on the graph whose nodes are the components and whose edges are the units, a unit
    // at x with a positive posterior at y an edge x -> y (a unit can move only to another of its own candidates). Each
    // phase layers the components by their distance from those above target (`layer`), then moves units along the
    // shortest paths until the layers hold none (`augment`). A phase reads each candidate a bounded number of times and
    // the phases are few, where a search per moved unit read the reachable locus once for every unit it moved.
    void balance(const std::vector<int64_t>& target) {
        while (layer(target)) {
            std::fill(arc_unit_.begin(), arc_unit_.end(), 0);
            std::fill(arc_pos_.begin(), arc_pos_.end(), 0);
            for (int s = 0; s < nc_; ++s) {
                while (layer_[s] == 0 && count(s) > target[s] && augment(s, target)) {}
            }
        }
    }

    // A breadth-first search from every component above its target at once, layer by layer, until a layer holds a
    // component below its target (`last_`); false when none is reachable. Components it does not reach keep -1. A
    // component's layer is its distance from the sources, whatever order a layer's edges are read in, so a layer's
    // members are read on every thread, each claiming the components it reaches first.
    bool layer(const std::vector<int64_t>& target) {
        std::fill(layer_.begin(), layer_.end(), -1);
        queue_.clear();
        for (int c = 0; c < nc_; ++c) {
            if (count(c) > target[c]) {
                layer_[c] = 0;
                queue_.push_back(c);
            }
        }
        last_ = -1;
        ThreadPool* pool = units_.pool();
        const int n_threads = pool == nullptr ? 1 : pool->n_threads();
        reached_.resize(static_cast<size_t>(n_threads));
        for (int depth = 0; !queue_.empty(); ++depth) {
            // the layer's members, end to end: each thread reads an equal run of them
            member_ends_.assign(1, 0);
            for (int x : queue_) member_ends_.push_back(member_ends_.back() + static_cast<int64_t>(members_[x].size()));
            const int64_t total = member_ends_.back();
            std::atomic<bool> below{false};
            auto read = [&](int tid) {
                std::vector<int>& out = reached_[tid];
                out.clear();
                const int64_t lo = total * tid / n_threads, hi = total * (tid + 1) / n_threads;
                size_t q = static_cast<size_t>(
                    std::upper_bound(member_ends_.begin(), member_ends_.end(), lo) - member_ends_.begin() - 1);
                for (int64_t m = lo; m < hi; ++m) {
                    while (m >= member_ends_[q + 1]) ++q;
                    const int v = members_[queue_[q]][static_cast<size_t>(m - member_ends_[q])];
                    for (int64_t i = support_offsets_[v]; i < support_offsets_[v + 1]; ++i) {
                        const int y = support_[i];
                        if (y < 0 || __atomic_load_n(&layer_[y], __ATOMIC_RELAXED) >= 0) continue;
                        int unclaimed = -1;
                        if (!__atomic_compare_exchange_n(&layer_[y], &unclaimed, depth + 1, false, __ATOMIC_RELAXED,
                                                         __ATOMIC_RELAXED))
                            continue;
                        out.push_back(y);
                        if (count(y) < target[y]) below.store(true, std::memory_order_relaxed);
                    }
                }
            };
            if (pool == nullptr) read(0);
            else pool->run_parallel(read);
            queue_.clear();
            for (const auto& out : reached_) queue_.insert(queue_.end(), out.begin(), out.end());
            if (below.load()) {
                last_ = depth + 1;
                break;   // the last layer is reached, not searched from
            }
        }
        return last_ >= 0;
    }

    // Component x's next edge into the layer after its own, from its arc on (a member and a candidate position), or -1
    // once its members are spent. The arc stays on the edge it returns, so the phase reads each edge once.
    int next_edge(int x) {
        const std::vector<int>& members = members_[x];
        const int next = layer_[x] + 1;
        for (; arc_unit_[x] < static_cast<int>(members.size()); ++arc_unit_[x], arc_pos_[x] = 0) {
            const int64_t s = support_offsets_[members[arc_unit_[x]]];
            const int k = static_cast<int>(support_offsets_[members[arc_unit_[x]] + 1] - s);
            for (; arc_pos_[x] < k; ++arc_pos_[x]) {
                const int y = support_[s + arc_pos_[x]];
                if (y >= 0 && layer_[y] == next) return y;
            }
        }
        return -1;
    }

    // One path from component s down the layers to a component below its target, its units moved; false when s
    // reaches none. A component that leads to none is closed for the phase (layer -1). Each component on the path
    // gives up the unit at its arc, and the member that takes that unit's place is read from the same arc.
    bool augment(int s, const std::vector<int64_t>& target) {
        path_.assign(1, s);
        while (!path_.empty()) {
            const int x = path_.back();
            const int y = next_edge(x);
            if (y < 0) {
                layer_[x] = -1;
                path_.pop_back();
                continue;
            }
            if (layer_[y] < last_) {
                path_.push_back(y);
                continue;
            }
            if (count(y) >= target[y]) {   // in the last layer and already full
                layer_[y] = -1;
                continue;
            }
            path_.push_back(y);
            for (size_t i = path_.size() - 1; i-- > 0;) {
                const int from = path_[i];
                move(members_[from][arc_unit_[from]], arc_pos_[from], path_[i + 1]);
                arc_pos_[from] = 0;
            }
            return true;
        }
        return false;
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
    std::vector<int32_t> support_;   // a candidate's component where its posterior is above zero, ~component where not
    // the repair's state: each component's units and each unit's place among them; a phase's layers (`last_` the
    // layer holding a component below target), each component's arc (a member and a candidate position) and a path
    std::vector<std::vector<int>> members_;
    std::vector<int> slot_, layer_, arc_unit_, arc_pos_, queue_, path_;
    std::vector<int64_t> member_ends_;
    std::vector<std::vector<int>> reached_;   // each thread's components a layer reaches
    int last_ = -1;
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
// unit in the per-unit annotation; `pool` is a mega-locus's threads, or nullptr. Both modes read the units off the
// partition in unit order (`UnitPosteriors`), a mega-locus's posteriors computed a block at a time on its threads:
// FRACTIONAL scatters each as it is read; SAMPLE reads them three times, for the fractional counts, for the draw and
// for the scatter, and a fourth for a repair (`read_support`), and never holds a posterior per candidate.
inline LocusAssignment assign_posteriors(const LocusSubProblem& sub, const LocusRows& rows, const double* theta,
                                         const IntergenicTerm& ig, double data_count, int assignment_mode,
                                         SplitMix64& rng, const AssignmentSinks& out, int unit_offset,
                                         ThreadPool* pool) {
    std::vector<double> log_weights(sub.n_components);
    converged_log_weights(theta, sub.log_eff_len.data(), sub.n_components, ig, data_count, log_weights.data());
    const bool fractional = assignment_mode == ASSIGN_FRACTIONAL;
    LocusAssignment res;
    UnitPosteriors units(rows, log_weights, pool);

    if (fractional) {
        units.for_each([&](int ui, int k, const int32_t* comps, const uint8_t* cols, const double* post) {
            if (out.class_mass != nullptr) add_class_mass(sub, ig, comps, post, k, out, unit_offset + ui);
            if (k == 0) return;
            if (out.winner_tid != nullptr) annotate_unit(sub, ig, post, comps, k, -1, true, out, unit_offset + ui);
            scatter_unit(sub, ig, comps, cols, post, k, -1, true, out, res);
        });
        return res;
    }

    WholeCountDraw draw(units, sub.n_components);
    units.for_each([&](int ui, int k, const int32_t* comps, const uint8_t*, const double* post) {
        if (out.class_mass != nullptr) add_class_mass(sub, ig, comps, post, k, out, unit_offset + ui);
        draw.add_unit(k, comps, post);
    });
    const std::vector<int> choice = draw.run(rng, res.stranded, res.unrepaired);
    units.for_each([&](int ui, int k, const int32_t* comps, const uint8_t* cols, const double* post) {
        if (k == 0) return;
        const int winner = choice[ui];   // SAMPLE's candidate position within the unit
        if (out.winner_tid != nullptr) annotate_unit(sub, ig, post, comps, k, winner, false, out, unit_offset + ui);
        scatter_unit(sub, ig, comps, cols, post, k, winner, false, out, res);
    });
    return res;
}

}  // namespace rigel
