// em_assign.h — the locus EM's posterior assignment at the weights the EM converged to.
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
#include <unordered_map>
#include <utility>
#include <vector>

#include "constants.h"
#include "em_locus.h"
#include "em_sum.h"
#include "thread_pool.h"

namespace rigel {

// SplitMix64: a small deterministic PRNG, one stream per locus.
struct SplitMix64 {
    static constexpr uint64_t GAMMA = 0x9e3779b97f4a7c15ULL;  // 2^64/φ, the golden-ratio increment
    uint64_t state;

    explicit SplitMix64(uint64_t seed) : state(seed) {}

    // Stream `index` of a run's seed: mix the derived state so loci never share shifted streams (even at seed == 0).
    static SplitMix64 stream(uint64_t seed, uint64_t index) {
        return SplitMix64(SplitMix64(seed + index * GAMMA).next());
    }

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
inline void unit_posterior(const int32_t* comps, const float* lls, int k,
                               const std::vector<double>& log_weights, double* post) {
    std::fill(post, post + k, 0.0);
    double max_val = NEG_INF;
    for (int j = 0; j < k; ++j) {
        const double val = static_cast<double>(lls[j]) + log_weights[static_cast<size_t>(comps[j])];
        if (std::isnan(val)) return;
        if (val > max_val) max_val = val;
    }
    if (!std::isfinite(max_val)) return;
    double sum_exp = 0.0;
    for (int j = 0; j < k; ++j) {
        post[j] = std::exp(static_cast<double>(lls[j]) + log_weights[static_cast<size_t>(comps[j])] - max_val);
        sum_exp += post[j];
    }
    if (sum_exp > 0.0 && std::isfinite(sum_exp)) {
        double inv = 1.0 / sum_exp;
        for (int j = 0; j < k; ++j) post[j] *= inv;
    } else {
        std::fill(post, post + k, 0.0);
    }
}

// Per-thread posterior evaluator reusing exact posteriors across consecutive identical
// canonical rows (same components and float bit patterns -> bit-identical posteriors).
struct CachedUnitEval {
    std::vector<int32_t> comps, prev_comps;
    std::vector<float> lls, prev_lls;
    std::vector<uint8_t> cols;
    std::vector<double> post, prev_post;
    int prev_k = -1;
    bool cache_hit = false;

    void reset() noexcept {
        prev_k = -1;
        cache_hit = false;
    }

    int eval(const LocusRows& rows, const std::vector<double>& log_weights, int64_t ui) {
        const PartitionView& pv = rows.partition();
        const LocusSubProblem& sub = rows.sub();
        const int32_t* lmap = rows.local_map().data();
        const int64_t src = rows.source(ui);
        const int64_t gu = pv.map_unit(src);
        const int64_t p_start = pv.offsets[gu], p_end = pv.offsets[gu + 1];
        const int n_tx = static_cast<int>(p_end - p_start);
        const UnitTerms terms = unit_terms(sub, pv, src);
        const int k = n_tx + (terms.gdna ? 1 : 0) + (terms.intergenic ? 1 : 0);
        comps.resize(static_cast<size_t>(k));
        lls.resize(static_cast<size_t>(k));
        cols.resize(static_cast<size_t>(k));
        post.resize(static_cast<size_t>(k));
        if (k == 0) {
            prev_k = 0;
            cache_hit = false;
            return 0;
        }
        auto likelihood = pv.log_liks->reader(static_cast<size_t>(p_start));
        int pos = 0;
        for (int j = 0; j < n_tx; ++j) {
            comps[static_cast<size_t>(pos)] = lmap[static_cast<size_t>(pv.t_indices[p_start + j])];
            lls[static_cast<size_t>(pos)] = likelihood.next();
            cols[static_cast<size_t>(pos)] = pv.count_cols[p_start + j];
            ++pos;
        }
        if (terms.gdna) {
            comps[static_cast<size_t>(pos)] = sub.gdna_idx;
            lls[static_cast<size_t>(pos)] = pv.gdna_log_liks[gu];
            cols[static_cast<size_t>(pos)] = 0;
            ++pos;
        }
        if (terms.intergenic) {
            comps[static_cast<size_t>(pos)] = sub.ig_idx;
            lls[static_cast<size_t>(pos)] = pv.intergenic_log_liks[gu];
            cols[static_cast<size_t>(pos)] = 0;
            ++pos;
        }
        if (k == prev_k &&
            std::memcmp(comps.data(), prev_comps.data(), static_cast<size_t>(k) * sizeof(int32_t)) == 0 &&
            std::memcmp(lls.data(), prev_lls.data(), static_cast<size_t>(k) * sizeof(float)) == 0) {
            std::memcpy(post.data(), prev_post.data(), static_cast<size_t>(k) * sizeof(double));
            cache_hit = true;
            return k;
        }
        cache_hit = false;
        unit_posterior(comps.data(), lls.data(), k, log_weights, post.data());
        prev_k = k;
        prev_comps.assign(comps.begin(), comps.end());
        prev_lls.assign(lls.begin(), lls.end());
        prev_post.assign(post.begin(), post.end());
        return k;
    }
};

// A locus's units at the converged weights: each unit's candidates' components and count columns off the partition
// (`LocusRows`), and its posterior (`unit_posterior`). A posterior reads only its unit's row and the weights, so it
// is the same bits wherever it is computed. `for_each` hands every unit to its caller in unit order; with a pool, the
// posteriors of a block of units are computed on every thread first, and the caller reads them in order, so every sum
// the caller forms is formed in the same order as without one. No pass holds a posterior per candidate of the locus.
class UnitPosteriors {
public:
    UnitPosteriors(const LocusRows& rows, const std::vector<double>& log_weights, ThreadPool* pool)
        : rows_(rows), log_weights_(log_weights), pool_(pool) {}

    int64_t n_units() const noexcept { return rows_.n_units(); }
    ThreadPool* pool() const noexcept { return pool_; }
    const LocusRows& rows() const noexcept { return rows_; }

    /// fn(ui, k, comps, cols, post, lls, cache_hit) for every unit in order.
    template <class Fn>
    void for_each(Fn&& fn) {
        const int64_t n = n_units();
        if (pool_ == nullptr) {
            CachedUnitEval u;
            for (int64_t ui = 0; ui < n; ++ui) {
                const int k = u.eval(rows_, log_weights_, ui);
                fn(ui, k, u.comps.data(), u.cols.data(), u.post.data(), u.lls.data(), u.cache_hit);
            }
            return;
        }
        const int n_threads = pool_->n_threads();
        threads_.resize(static_cast<size_t>(n_threads));
        for (int64_t first = 0; first < n; first += POSTERIOR_BLOCK_UNITS) {
            const int64_t last = std::min<int64_t>(n, first + POSTERIOR_BLOCK_UNITS);
            offsets_.assign(1, 0);
            for (int64_t ui = first; ui < last; ++ui) offsets_.push_back(offsets_.back() + rows_.count(ui));
            const int64_t total = offsets_.back();
            comps_.resize(static_cast<size_t>(total));
            cols_.resize(static_cast<size_t>(total));
            post_.resize(static_cast<size_t>(total));
            lls_.resize(static_cast<size_t>(total));
            // each thread a run of units holding about its share of the block's candidates
            const int size = static_cast<int>(last - first);
            const auto start = [&](int t) {
                if (t == n_threads) return size;
                const int64_t share = (total / n_threads) * t + (total % n_threads) * static_cast<int64_t>(t) / n_threads;
                return static_cast<int>(std::lower_bound(offsets_.begin(), offsets_.begin() + size, share) -
                                        offsets_.begin());
            };
            pool_->run_parallel([&](int tid) {
                const int lo = start(tid), hi = start(tid + 1);
                CachedUnitEval& u = threads_[static_cast<size_t>(tid)];
                u.reset();
                for (int b = lo; b < hi; ++b) {
                    const int k = u.eval(rows_, log_weights_, first + b);
                    const int64_t o = offsets_[static_cast<size_t>(b)];
                    if (k > 0) {
                        std::memcpy(comps_.data() + o, u.comps.data(), static_cast<size_t>(k) * sizeof(int32_t));
                        std::memcpy(cols_.data() + o, u.cols.data(), static_cast<size_t>(k) * sizeof(uint8_t));
                        std::memcpy(post_.data() + o, u.post.data(), static_cast<size_t>(k) * sizeof(double));
                        std::memcpy(lls_.data() + o, u.lls.data(), static_cast<size_t>(k) * sizeof(float));
                    }
                }
            });
            for (int b = 0; b < size; ++b) {
                const int64_t o = offsets_[static_cast<size_t>(b)];
                const int k = static_cast<int>(offsets_[static_cast<size_t>(b) + 1] - o);
                fn(first + b, k, comps_.data() + o, cols_.data() + o, post_.data() + o, lls_.data() + o, false);
            }
        }
    }

private:
    const LocusRows& rows_;
    const std::vector<double>& log_weights_;
    ThreadPool* pool_;
    std::vector<CachedUnitEval> threads_;
    std::vector<int64_t> offsets_;
    std::vector<int32_t> comps_;
    std::vector<uint8_t> cols_;
    std::vector<double> post_;
    std::vector<float> lls_;
};

// SAMPLE's whole counts and the draw that meets them, over the locus's units read a unit at a time
// (`UnitPosteriors`). `choice[ui]` is the unit's candidate position, -1 for a unit with no posterior.
class WholeCountDraw {
public:
    WholeCountDraw(UnitPosteriors& units, int n_components)
        : units_(units), nc_(n_components), to_come_(static_cast<size_t>(nc_), 0.0),
          quota_(static_cast<size_t>(nc_), 0) {}

    // A unit's `k` candidates' posterior mass toward each component's fractional count; every unit, in order, before
    // `run`.
    void add_unit(int k, const int32_t* comps, const double* post) {
        for (int j = 0; j < k; ++j) to_come_[static_cast<size_t>(comps[j])] += post[j];
        n_candidates_ += k;
    }

    // The counts rounded, the draw, then the repair of any count the stranded units leave off target.
    std::vector<int> run(SplitMix64& rng, int64_t& stranded, int64_t& unrepaired) {
        n_frac_ = to_come_;
        round_counts();
        draw(rng, stranded);
        unrepaired = 0;
        if (stranded > 0) repair(unrepaired);
        return std::move(choice_);
    }

private:
    int64_t count(int c) const { return static_cast<int64_t>(members_[static_cast<size_t>(c)].size()); }

    // Each component's fractional count, rounded within the locus by largest remainder: the fractional counts sum to
    // the number of units with a posterior, an integer up to rounding.
    void round_counts() {
        double total = 0.0;
        int64_t floors = 0;
        for (int c = 0; c < nc_; ++c) {
            const size_t idx = static_cast<size_t>(c);
            total += to_come_[idx];
            quota_[idx] = static_cast<int64_t>(std::floor(to_come_[idx]));
            floors += quota_[idx];
        }
        const int64_t short_by = std::llround(total) - floors;
        if (short_by <= 0) return;
        std::vector<int> order(static_cast<size_t>(nc_));
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            double ra = to_come_[static_cast<size_t>(a)] - std::floor(to_come_[static_cast<size_t>(a)]);
            double rb = to_come_[static_cast<size_t>(b)] - std::floor(to_come_[static_cast<size_t>(b)]);
            if (ra != rb) return ra > rb;                                        // the largest remainder first
            if (to_come_[static_cast<size_t>(a)] != to_come_[static_cast<size_t>(b)])
                return to_come_[static_cast<size_t>(a)] > to_come_[static_cast<size_t>(b)];  // a tie to the larger count
            return a < b;
        });
        for (int64_t i = 0; i < short_by && i < nc_; ++i)
            quota_[static_cast<size_t>(order[static_cast<size_t>(i)])] += 1;
    }

    // Units in order, each from its own posterior re-weighted by (count owed / mass to come). A unit whose candidates
    // all hold their counts keeps its most probable one, for now, and is stranded.
    void draw(SplitMix64& rng, int64_t& stranded) {
        std::vector<int64_t> owed(quota_);
        auto pull = [&](int32_t c) {
            const size_t idx = static_cast<size_t>(c);
            return static_cast<double>(owed[idx]) / std::max(to_come_[idx], EM_LOG_EPSILON);
        };
        const int64_t n_units = units_.n_units();
        stranded = 0;
        choice_.assign(static_cast<size_t>(n_units), -1);
        chosen_.assign(static_cast<size_t>(n_units), -1);
        units_.for_each([&](int64_t ui, int k, const int32_t* comp, const uint8_t*, const double* post, const float*, bool) {
            auto drawable_at = [&](int j) { return owed[static_cast<size_t>(comp[j])] > 0 && post[j] > 0.0; };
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
                double best = 0.0;
                for (int j = 0; j < k; ++j) {
                    if (post[j] > best) { best = post[j]; pick = j; }
                }
                ++stranded;
            }
            const size_t u_idx = static_cast<size_t>(ui);
            choice_[u_idx] = pick;
            chosen_[u_idx] = comp[pick];
            owed[static_cast<size_t>(comp[pick])] -= 1;
            for (int j = 0; j < k; ++j) to_come_[static_cast<size_t>(comp[j])] -= post[j];
        });
    }

    // Puts the counts back on their rounded targets along augmenting paths. A path exists whenever the targets are
    // reachable at all; the units no path places are counted in `unrepaired`. Counts within one of every fractional
    // count are always reachable: the posterior is a fractional assignment inside [floor(n_c), ceil(n_c)], so by flow
    // integrality an integral one exists, and the same paths find it: counts above their ceiling shed, then counts
    // below their floor draw; each path fixes one unit of violation and creates none.
    void repair(int64_t& unrepaired) {
        const int64_t n_units = units_.n_units();
        read_support();
        members_.assign(static_cast<size_t>(nc_), {});
        slot_.assign(static_cast<size_t>(n_units), -1);
        for (int64_t ui = 0; ui < n_units; ++ui) {
            const size_t u_idx = static_cast<size_t>(ui);
            if (choice_[u_idx] < 0) continue;
            const size_t c = static_cast<size_t>(chosen_[u_idx]);
            slot_[u_idx] = static_cast<int32_t>(members_[c].size());
            members_[c].push_back(static_cast<int32_t>(ui));
        }
        layer_ = std::vector<std::atomic<int>>(static_cast<size_t>(nc_));
        for (auto& d : layer_) std::atomic_init(&d, -1);  // C++17 default construction leaves the value uninitialized
        arc_unit_.assign(static_cast<size_t>(nc_), 0);
        arc_pos_.assign(static_cast<size_t>(nc_), 0);
        balance(quota_);
        for (int c = 0; c < nc_; ++c) unrepaired += std::max<int64_t>(count(c) - quota_[static_cast<size_t>(c)], 0);
        if (unrepaired == 0) return;
        std::vector<int64_t> lo(static_cast<size_t>(nc_)), hi(static_cast<size_t>(nc_));
        for (int c = 0; c < nc_; ++c) {
            const size_t idx = static_cast<size_t>(c);
            lo[idx] = static_cast<int64_t>(std::floor(n_frac_[idx]));
            hi[idx] = static_cast<int64_t>(std::ceil(n_frac_[idx]));
        }
        balance(hi);
        balance(lo);
    }

    // The repair's view of every unit: whether each candidate's posterior is above zero, a bit a candidate, read off
    // the units once, when the locus needs a repair. A candidate's component is read off the partition (`for_support`),
    // so the searches walk the locus as fast as they walked the posteriors, where reading each unit afresh would
    // recompute its posterior at every visit, and the view holds a bit where a component would take 32.
    void read_support() {
        const int64_t n_units = units_.n_units();
        support_offsets_.assign(static_cast<size_t>(n_units) + 1, 0);
        support_positive_.assign(static_cast<size_t>((n_candidates_ + 63) / 64), 0);
        units_.for_each([&](int64_t ui, int k, const int32_t*, const uint8_t*, const double* post, const float*, bool) {
            const int64_t at = support_offsets_[static_cast<size_t>(ui)];
            for (int j = 0; j < k; ++j) {
                const int64_t i = at + j;
                if (post[j] > 0.0) support_positive_[static_cast<size_t>(i >> 6)] |= uint64_t{1} << (i & 63);
            }
            support_offsets_[static_cast<size_t>(ui) + 1] = at + k;
        });
    }

    // Unit v's candidates in the repair's view: fn(j, y) for each whose posterior is above zero, j its position and y
    // its component, from position `from` on; stops at the first fn that returns true and returns its position, or -1.
    template <class Fn>
    int for_support(int64_t v, int from, Fn&& fn) const {
        const LocusRows& rows = units_.rows();
        const int64_t at = support_offsets_[static_cast<size_t>(v)];
        const int k = static_cast<int>(support_offsets_[static_cast<size_t>(v) + 1] - at);
        const int n_transcripts = rows.n_transcripts(v);
        const UnitTerms terms = k > n_transcripts ? rows.terms(v) : UnitTerms{false, false};
        for (int j = from; j < k; ++j) {
            const int64_t i = at + j;
            if (!((support_positive_[static_cast<size_t>(i >> 6)] >> (i & 63)) & 1)) continue;
            if (fn(j, rows.component(v, j, n_transcripts, terms))) return j;
        }
        return -1;
    }

    // Unit ui moves to its candidate at position to_pos, which is component `to` (the search that found the move
    // knows it).
    void move(int32_t ui, int to_pos, int to) {
        const size_t u_idx = static_cast<size_t>(ui);
        const size_t from = static_cast<size_t>(chosen_[u_idx]);
        const size_t to_idx = static_cast<size_t>(to);
        const int32_t last = members_[from].back();
        members_[from][static_cast<size_t>(slot_[u_idx])] = last;
        slot_[static_cast<size_t>(last)] = slot_[u_idx];
        members_[from].pop_back();
        slot_[u_idx] = static_cast<int32_t>(members_[to_idx].size());
        members_[to_idx].push_back(ui);
        choice_[u_idx] = to_pos;
        chosen_[u_idx] = to;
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
                while (layer_[static_cast<size_t>(s)] == 0 && count(s) > target[static_cast<size_t>(s)] &&
                       augment(s, target)) {}
            }
        }
    }

    // A breadth-first search from every component above its target at once, layer by layer, until a layer holds a
    // component below its target (`last_`); false when none is reachable. Components it does not reach keep -1. A
    // component's layer is its distance from the sources, whatever order a layer's edges are read in, so a layer's
    // members are read on every thread, each claiming the components it reaches first.
    bool layer(const std::vector<int64_t>& target) {
        for (auto& d : layer_) d.store(-1, std::memory_order_relaxed);
        queue_.clear();
        for (int c = 0; c < nc_; ++c) {
            const size_t idx = static_cast<size_t>(c);
            if (count(c) > target[idx]) {
                layer_[idx].store(0, std::memory_order_relaxed);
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
            for (int x : queue_)
                member_ends_.push_back(member_ends_.back() +
                                       static_cast<int64_t>(members_[static_cast<size_t>(x)].size()));
            const int64_t total = member_ends_.back();
            std::atomic<bool> below{false};
            auto read = [&](int tid) {
                std::vector<int>& out = reached_[static_cast<size_t>(tid)];
                out.clear();
                const int64_t lo = (total / n_threads) * tid + (total % n_threads) * static_cast<int64_t>(tid) / n_threads;
                const int64_t hi =
                    (total / n_threads) * (tid + 1) + (total % n_threads) * static_cast<int64_t>(tid + 1) / n_threads;
                if (lo >= hi) return;
                size_t q = static_cast<size_t>(
                    std::upper_bound(member_ends_.begin(), member_ends_.end(), lo) - member_ends_.begin() - 1);
                for (int64_t m = lo; m < hi; ++m) {
                    while (m >= member_ends_[q + 1]) ++q;
                    const int32_t v =
                        members_[static_cast<size_t>(queue_[q])][static_cast<size_t>(m - member_ends_[q])];
                    for_support(v, 0, [&](int, int y) {
                        const size_t y_idx = static_cast<size_t>(y);
                        // Only the claim is shared. The pool barrier publishes each
                        // worker's list before the next breadth-first step.
                        auto& distance = layer_[y_idx];
                        if (distance.load(std::memory_order_relaxed) >= 0) return false;
                        int unclaimed = -1;
                        if (!distance.compare_exchange_strong(unclaimed, depth + 1, std::memory_order_relaxed))
                            return false;
                        out.push_back(y);
                        if (count(y) < target[y_idx]) below.store(true, std::memory_order_relaxed);
                        return false;
                    });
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
        const size_t x_idx = static_cast<size_t>(x);
        const std::vector<int32_t>& members = members_[x_idx];
        const int next = layer_[x_idx] + 1;
        for (; arc_unit_[x_idx] < members.size(); ++arc_unit_[x_idx], arc_pos_[x_idx] = 0) {
            int found = -1;
            const int j = for_support(members[arc_unit_[x_idx]], arc_pos_[x_idx], [&](int, int y) {
                if (layer_[static_cast<size_t>(y)] != next) return false;
                found = y;
                return true;
            });
            if (j >= 0) {
                arc_pos_[x_idx] = j;
                return found;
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
                layer_[static_cast<size_t>(x)].store(-1, std::memory_order_relaxed);
                path_.pop_back();
                continue;
            }
            const size_t y_idx = static_cast<size_t>(y);
            if (layer_[y_idx] < last_) {
                path_.push_back(y);
                continue;
            }
            if (count(y) >= target[y_idx]) {   // in the last layer and already full
                layer_[y_idx].store(-1, std::memory_order_relaxed);
                continue;
            }
            path_.push_back(y);
            for (size_t i = path_.size() - 1; i-- > 0;) {
                const size_t from = static_cast<size_t>(path_[i]);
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
    // the repair's view of the units (`read_support`): each unit's first candidate, and whether each candidate's
    // posterior is above zero
    std::vector<int64_t> support_offsets_;
    std::vector<uint64_t> support_positive_;   // bit i: candidate i's posterior is above zero
    // the repair's state: each component's units and each unit's place among them; a phase's layers (`last_` the
    // layer holding a component below target), each component's arc (a member and a candidate position) and a path
    std::vector<std::vector<int32_t>> members_;
    std::vector<int32_t> slot_;
    std::vector<size_t> arc_unit_;
    std::vector<std::atomic<int>> layer_;
    std::vector<int> arc_pos_, queue_, path_;
    std::vector<int64_t> member_ends_;
    std::vector<std::vector<int>> reached_;   // each thread's components a layer reaches
    int last_ = -1;
};

// Per-locus own-fragment and cross-gene shared-fragment summary.
// Accumulated purely as a read-only observer of posterior assignment; never alters any EM state or count.
struct LocusSharing {
    std::vector<std::pair<int32_t, double>> tx_own;     // (global_t, assigned own mass)
    std::vector<std::pair<int32_t, double>> gene_own;   // (global_g, assigned own mass)
    std::vector<std::pair<uint64_t, double>> shared;    // ((g_a << 32) | g_b, assigned mass of g_a shared with g_b)
};

inline uint64_t pack_gene_pair(int32_t g_a, int32_t g_b) noexcept {
    return (static_cast<uint64_t>(static_cast<uint32_t>(g_a)) << 32) |
           static_cast<uint64_t>(static_cast<uint32_t>(g_b));
}

// Per-locus / per-worker accumulator for own-fragment and cross-gene shared-fragment mass.
// Viability is structural (non-synthetic annotated transcript with finite log-likelihood and finite
// log effective length), never posterior > 0, so a competing gene/isoform collapsed to 0 by VBEM still
// marks shared fragments as shared.
class SharingTracker {
public:
    explicit SharingTracker(int n_t) : tx_own_(static_cast<size_t>(n_t)) {}

    void flush_batch() {
        if (batch_mult_ <= 0 || last_kind_ == 0) {
            batch_mult_ = 0;
            last_kind_ = 0;
            return;
        }
        const double mult = static_cast<double>(batch_mult_);
        if (last_kind_ == 1) {
            const double val = mult * last_mass_;
            if (val > 0.0) {
                tx_own_[static_cast<size_t>(last_local_t_)].add(val);
                gene_own_[last_g_].add(val);
            }
        } else if (last_kind_ == 2) {
            const double val = mult * last_mass_;
            if (val > 0.0) gene_own_[last_g_].add(val);
        } else if (last_kind_ == 3) {
            const size_t d = last_genes_.size();
            for (size_t a = 0; a < d; ++a) {
                const double val = mult * last_genes_[a].second;
                if (val <= 0.0) continue;
                const int32_t ga = last_genes_[a].first;
                for (size_t b = 0; b < d; ++b) {
                    if (b == a) continue;
                    shared_[pack_gene_pair(ga, last_genes_[b].first)].add(val);
                }
            }
        }
        batch_mult_ = 0;
        last_kind_ = 0;
    }

    void record_fractional(const LocusSubProblem& sub, const int32_t* comps, const float* lls,
                           const double* post, int k, bool cache_hit,
                           const int32_t* t_to_g, const uint8_t* t_is_synthetic) {
        if (cache_hit && last_kind_ != 0) {
            ++batch_mult_;
            return;
        }
        flush_batch();
        int n_annot = 0;
        int32_t first_local = -1;
        int32_t first_g = -1;
        double sum_p = 0.0;
        bool multi_gene = false;
        last_genes_.clear();
        for (int j = 0; j < k; ++j) {
            const int32_t comp = comps[j];
            if (comp >= sub.n_t) continue;
            if (!std::isfinite(static_cast<double>(lls[j])) ||
                !std::isfinite(sub.log_eff_len[static_cast<size_t>(comp)]))
                continue;
            const int32_t global_t = sub.local_to_global_t[static_cast<size_t>(comp)];
            if (t_is_synthetic[static_cast<size_t>(global_t)]) continue;
            const int32_t g = t_to_g[static_cast<size_t>(global_t)];
            const double p = post[j];
            if (n_annot == 0) {
                first_local = comp;
                first_g = g;
            } else if (g != first_g) {
                multi_gene = true;
            }
            last_genes_.emplace_back(g, p);
            sum_p += p;
            ++n_annot;
        }
        if (n_annot == 0) {
            last_kind_ = 0;
            return;
        }
        if (n_annot == 1) {
            last_kind_ = 1;
            last_local_t_ = first_local;
            last_g_ = first_g;
            last_mass_ = sum_p;
            batch_mult_ = 1;
            return;
        }
        if (!multi_gene) {
            last_kind_ = 2;
            last_g_ = first_g;
            last_mass_ = sum_p;
            batch_mult_ = 1;
            return;
        }
        std::sort(last_genes_.begin(), last_genes_.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        size_t w = 0;
        for (size_t i = 0; i < last_genes_.size(); ++i) {
            if (w > 0 && last_genes_[w - 1].first == last_genes_[i].first) {
                last_genes_[w - 1].second += last_genes_[i].second;
            } else {
                last_genes_[w++] = last_genes_[i];
            }
        }
        last_genes_.resize(w);
        last_kind_ = 3;
        batch_mult_ = 1;
    }

    void record_sample(const LocusSubProblem& sub, const int32_t* comps, const float* lls,
                       int k, int winner, const int32_t* t_to_g, const uint8_t* t_is_synthetic) {
        if (winner < 0 || winner >= k) return;
        const int32_t win_comp = comps[winner];
        if (win_comp >= sub.n_t) return;
        if (!std::isfinite(static_cast<double>(lls[winner])) ||
            !std::isfinite(sub.log_eff_len[static_cast<size_t>(win_comp)]))
            return;
        const int32_t win_global = sub.local_to_global_t[static_cast<size_t>(win_comp)];
        if (t_is_synthetic[static_cast<size_t>(win_global)]) return;
        const int32_t g_win = t_to_g[static_cast<size_t>(win_global)];

        int n_annot = 0;
        other_genes_.clear();
        for (int j = 0; j < k; ++j) {
            const int32_t comp = comps[j];
            if (comp >= sub.n_t) continue;
            if (!std::isfinite(static_cast<double>(lls[j])) ||
                !std::isfinite(sub.log_eff_len[static_cast<size_t>(comp)]))
                continue;
            const int32_t global_t = sub.local_to_global_t[static_cast<size_t>(comp)];
            if (t_is_synthetic[static_cast<size_t>(global_t)]) continue;
            ++n_annot;
            const int32_t g = t_to_g[static_cast<size_t>(global_t)];
            if (g != g_win) other_genes_.push_back(g);
        }
        if (n_annot <= 1) {
            tx_own_[static_cast<size_t>(win_comp)].add(1.0);
            gene_own_[g_win].add(1.0);
            return;
        }
        if (other_genes_.empty()) {
            gene_own_[g_win].add(1.0);
            return;
        }
        std::sort(other_genes_.begin(), other_genes_.end());
        other_genes_.erase(std::unique(other_genes_.begin(), other_genes_.end()), other_genes_.end());
        for (int32_t h : other_genes_) shared_[pack_gene_pair(g_win, h)].add(1.0);
    }

    void merge_from(SharingTracker& other) {
        other.flush_batch();
        for (size_t i = 0; i < tx_own_.size(); ++i) {
            if (other.tx_own_[i].value > 0.0) tx_own_[i].add(other.tx_own_[i].value);
        }
        for (const auto& kv : other.gene_own_) {
            if (kv.second.value > 0.0) gene_own_[kv.first].add(kv.second.value);
        }
        for (const auto& kv : other.shared_) {
            if (kv.second.value > 0.0) shared_[kv.first].add(kv.second.value);
        }
    }

    LocusSharing finalize(const LocusSubProblem& sub) {
        flush_batch();
        LocusSharing out;
        for (int i = 0; i < sub.n_t; ++i) {
            const double v = tx_own_[static_cast<size_t>(i)].value;
            if (v > 0.0) out.tx_own.emplace_back(sub.local_to_global_t[static_cast<size_t>(i)], v);
        }
        out.gene_own.reserve(gene_own_.size());
        for (const auto& kv : gene_own_) {
            if (kv.second.value > 0.0) out.gene_own.emplace_back(kv.first, kv.second.value);
        }
        std::sort(out.gene_own.begin(), out.gene_own.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        out.shared.reserve(shared_.size());
        for (const auto& kv : shared_) {
            if (kv.second.value > 0.0) out.shared.emplace_back(kv.first, kv.second.value);
        }
        std::sort(out.shared.begin(), out.shared.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        return out;
    }

private:
    std::vector<CompensatedSum> tx_own_;
    std::unordered_map<int32_t, CompensatedSum> gene_own_;
    std::unordered_map<uint64_t, CompensatedSum> shared_;
    std::vector<std::pair<int32_t, double>> last_genes_;
    std::vector<int32_t> other_genes_;
    int last_kind_ = 0;
    int32_t last_local_t_ = -1;
    int32_t last_g_ = -1;
    double last_mass_ = 0.0;
    int64_t batch_mult_ = 0;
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
    // Optional audit in fractional mode. Neither the group nor its sums
    // participate in sorting, fitting or choosing an assignment.
    const uint8_t* unit_group;
    CompensatedSum* group_mass;   // [transcript][2], one writer per transcript
    // Optional transcript -> gene map for own-fragment and shared-read accounting.
    const int32_t* t_to_g = nullptr;
};

// A unit's posterior mass by class (`EM_CLASS_*`), from the posterior the assignment keeps (FRACTIONAL) or draws from
// (SAMPLE), into its row: a transcript component is annotated or nascent by its transcript's flag, then the locus's
// gDNA and the intergenic term. Under FRACTIONAL the class columns add up to the pools.
inline void add_class_mass(const LocusSubProblem& sub, const IntergenicTerm& ig, const int32_t* comps,
                           const double* post, int k, const AssignmentSinks& out, int64_t at) {
    double* row = out.class_mass + static_cast<size_t>(N_EM_CLASSES) * static_cast<size_t>(at);
    for (int j = 0; j < k; ++j) {
        const int32_t comp = comps[j];
        int cls = comp == ig.idx ? EM_CLASS_INTERGENIC : EM_CLASS_GDNA;
        if (comp < sub.n_t) {
            const size_t t = static_cast<size_t>(sub.local_to_global_t[static_cast<size_t>(comp)]);
            cls = out.t_is_synthetic[t] ? EM_CLASS_NASCENT : EM_CLASS_ANNOTATED;
        }
        row[cls] += post[j];
    }
}

// A unit's posterior mass added to its transcripts' sums for its group.
inline void add_group_mass(const LocusSubProblem& sub, const int32_t* comps, const double* post, int k,
                           const AssignmentSinks& out, int64_t at) {
    for (int j = 0; j < k; ++j)
        if (comps[j] < sub.n_t)
            out.group_mass[2 * static_cast<size_t>(sub.local_to_global_t[static_cast<size_t>(comps[j])]) +
                           out.unit_group[at]].add(post[j]);
}

// One locus's assigned mass: its transcript components (annotated transcripts and synthetic spans alike; the caller
// separates the two), its gDNA, and the intergenic term outside the locus; and SAMPLE's units the draw stranded and
// the repair could not place.
struct LocusAssignment {
    CompensatedSum rna, gdna, intergenic;
    int64_t stranded = 0, unrepaired = 0;
    LocusSharing sharing;
};

// A unit's annotation: its candidate count, and its winner (SAMPLE's draw; FRACTIONAL's most probable candidate) as a
// transcript or an EM_WINNER_* code with the winner's posterior.
inline void annotate_unit(const LocusSubProblem& sub, const IntergenicTerm& ig, const double* posteriors,
                          const int32_t* comps, int seg_len, int winner, bool fractional, const AssignmentSinks& out,
                          int64_t at) {
    if (fractional) {
        winner = -1;
        double best_post = 0.0;
        for (int j = 0; j < seg_len; ++j) {
            if (posteriors[j] > best_post) {
                best_post = posteriors[j];
                winner = j;
            }
        }
    }
    const size_t idx = static_cast<size_t>(at);
    out.n_candidates[idx] = seg_len;
    if (winner < 0) {
        out.winner_tid[idx] = EM_WINNER_NONE;
        out.winner_post[idx] = 0.0f;
        return;
    }
    const int32_t comp = comps[winner];
    out.winner_tid[idx] = comp < sub.n_t ? sub.local_to_global_t[static_cast<size_t>(comp)]
                        : comp == ig.idx ? EM_WINNER_INTERGENIC
                        : EM_WINNER_GDNA;
    out.winner_post[idx] = static_cast<float>(posteriors[winner]);
}

// Corrections for the two confidence sums and (in fractional mode)
// the count columns. Index by the locus's compact transcript numbers
// even when the output arrays span the entire reference.
class TranscriptSums {
public:
    const bool fractional;

private:
    const AssignmentSinks& out_;
    const size_t stride_;
    std::vector<double> errors_;

public:
    TranscriptSums(const AssignmentSinks& out, int n, bool is_fractional)
        : fractional(is_fractional), out_(out),
          stride_(2 + (fractional ? static_cast<size_t>(out.n_cols) : 0)),
          errors_(n * stride_, 0.0) {}

    void add(size_t local, size_t global, uint8_t col, double posterior) {
        double* error = errors_.data() + local * stride_;
        compensated_add(out_.posterior_mass[global], error[0], posterior);
        compensated_add(out_.posterior_sq_sum[global], error[1], posterior * posterior);
        double& count = out_.em_counts[global * static_cast<size_t>(out_.n_cols) + col];
        if (fractional) compensated_add(count, error[2 + col], posterior);
        else count += 1.0;
    }
};

// A unit's posterior (FRACTIONAL) or its drawn candidate (SAMPLE) scattered into the accumulators and the locus's
// assigned mass.
inline void scatter_unit(const LocusSubProblem& sub, const IntergenicTerm& ig, const int32_t* comps,
                         const uint8_t* count_cols, const double* posteriors, int seg_len, int winner,
                         TranscriptSums& counts, LocusAssignment& res) {
    for (int j = 0; j < seg_len; ++j) {
        const double p = counts.fractional ? posteriors[j] : (j == winner ? 1.0 : 0.0);
        if (p == 0.0) continue;
        const int32_t comp = comps[j];
        if (comp < sub.n_t) {
            counts.add(comp, sub.local_to_global_t[comp], count_cols[j], posteriors[j]);
            res.rna.add(p);
        } else if (comp == ig.idx) {
            res.intergenic.add(p);
        } else {
            res.gdna.add(p);
        }
    }
}

// Assign each unit's posterior and scatter it into the accumulators. `log_weights` are the EM's own E-step's where it
// converged (`EMResult`), so the counts are its fixed point's. rng is this locus's stream (SAMPLE only); `unit_offset`
// is the locus's first unit in the per-unit annotation; `pool` is a mega-locus's threads, or nullptr. Both modes read
// the units off the partition in unit order (`UnitPosteriors`), a mega-locus's posteriors computed a block at a time on
// its threads: FRACTIONAL scatters each as it is read; SAMPLE reads them three times, for the fractional counts, for
// the draw and for the scatter, and a fourth for a repair (`read_support`), and never holds a posterior per candidate.
inline LocusAssignment assign_posteriors(const LocusSubProblem& sub, const LocusRows& rows,
                                         const std::vector<double>& log_weights, const IntergenicTerm& ig,
                                         int assignment_mode, SplitMix64& rng, const AssignmentSinks& out,
                                         int64_t unit_offset, ThreadPool* pool) {
    const bool fractional = assignment_mode == ASSIGN_FRACTIONAL;
    LocusAssignment res;
    TranscriptSums counts(out, sub.n_t, fractional);
    UnitPosteriors units(rows, log_weights, pool);

    if (fractional) {
        if (pool != nullptr && pool->n_threads() > 1 && rows.n_units() >= ROWS_PER_TASK) {
            // Parallel fractional assignment: Phase 1 evaluates posteriors (reusing consecutive
            // identical rows), writes disjoint per-unit annotations & class_mass, and partitions
            // transcript updates by owner stripe `comp % T` in exact canonical order; Phase 2
            // reduces each stripe and the 3 locus totals in exact canonical (ui, j) order.
            const int n_threads = pool->n_threads();
            const size_t T = static_cast<size_t>(n_threads);
            const int64_t n = rows.n_units();
            struct StripeEntry {
                int32_t local;
                uint8_t col;
                uint8_t grp;
                double post;
            };
            std::vector<CachedUnitEval> evals(T);
            std::vector<std::vector<std::vector<StripeEntry>>> stripes(
                T, std::vector<std::vector<StripeEntry>>(T));
            std::vector<std::vector<double>> rna_vals(T), gdna_vals(T), ig_vals(T);
            FastBarrier barrier(n_threads);
            const bool want_group = out.group_mass != nullptr;
            const bool want_sharing = out.t_to_g != nullptr && out.t_is_synthetic != nullptr;
            std::vector<SharingTracker> sharing_workers;
            if (want_sharing) {
                sharing_workers.reserve(T);
                for (size_t s = 0; s < T; ++s) sharing_workers.emplace_back(sub.n_t);
            }

            for (int64_t first = 0; first < n; first += POSTERIOR_BLOCK_UNITS) {
                const int64_t last = std::min<int64_t>(n, first + POSTERIOR_BLOCK_UNITS);
                const int64_t size = last - first;
                run_two_phases(*pool, barrier, [&](int tid) {
                    const size_t t = static_cast<size_t>(tid);
                    const int64_t lo = first + (size / n_threads) * tid +
                                       std::min<int64_t>(tid, size % n_threads);
                    const int64_t hi = first + (size / n_threads) * (tid + 1) +
                                       std::min<int64_t>(tid + 1, size % n_threads);
                    CachedUnitEval& u = evals[t];
                    u.reset();
                    if (want_sharing) sharing_workers[t].flush_batch();
                    auto& my_stripes = stripes[t];
                    for (size_t s = 0; s < T; ++s) my_stripes[s].clear();
                    auto& my_rna = rna_vals[t];
                    auto& my_gdna = gdna_vals[t];
                    auto& my_ig = ig_vals[t];
                    my_rna.clear();
                    my_gdna.clear();
                    my_ig.clear();

                    for (int64_t ui = lo; ui < hi; ++ui) {
                        const int k = u.eval(rows, log_weights, ui);
                        const int64_t at = unit_offset + rows.source(ui);
                        const int32_t* comps = u.comps.data();
                        const uint8_t* cols = u.cols.data();
                        const double* post = u.post.data();
                        if (out.class_mass != nullptr) add_class_mass(sub, ig, comps, post, k, out, at);
                        if (k == 0) continue;
                        if (out.winner_tid != nullptr)
                            annotate_unit(sub, ig, post, comps, k, -1, true, out, at);
                        if (want_sharing) {
                            sharing_workers[t].record_fractional(
                                sub, comps, u.lls.data(), post, k, u.cache_hit,
                                out.t_to_g, out.t_is_synthetic);
                        }
                        const uint8_t grp = want_group ? out.unit_group[at] : 0;
                        for (int j = 0; j < k; ++j) {
                            const double p = post[j];
                            const int32_t comp = comps[j];
                            if (comp < sub.n_t) {
                                if (p != 0.0 || want_group)
                                    my_stripes[static_cast<size_t>(comp) % T].push_back({comp, cols[j], grp, p});
                                if (p != 0.0) my_rna.push_back(p);
                            } else if (p != 0.0) {
                                if (comp == ig.idx) my_ig.push_back(p);
                                else my_gdna.push_back(p);
                            }
                        }
                    }
                    if (want_sharing) sharing_workers[t].flush_batch();
                }, [&](int tid) {
                    const size_t t = static_cast<size_t>(tid);
                    for (size_t w = 0; w < T; ++w) {
                        for (const StripeEntry& e : stripes[w][t]) {
                            const size_t global = static_cast<size_t>(sub.local_to_global_t[static_cast<size_t>(e.local)]);
                            if (want_group) out.group_mass[2 * global + e.grp].add(e.post);
                            if (e.post != 0.0) counts.add(static_cast<size_t>(e.local), global, e.col, e.post);
                        }
                    }
                    if (tid == 0) {
                        for (size_t w = 0; w < T; ++w)
                            for (double p : rna_vals[w]) res.rna.add(p);
                    }
                    if (tid == (1 % n_threads)) {
                        for (size_t w = 0; w < T; ++w)
                            for (double p : gdna_vals[w]) res.gdna.add(p);
                    }
                    if (tid == (2 % n_threads)) {
                        for (size_t w = 0; w < T; ++w)
                            for (double p : ig_vals[w]) res.intergenic.add(p);
                    }
                });
            }
            if (want_sharing) {
                SharingTracker merged(sub.n_t);
                for (size_t s = 0; s < T; ++s) merged.merge_from(sharing_workers[s]);
                res.sharing = merged.finalize(sub);
            }
            return res;
        }
        const bool want_sharing = out.t_to_g != nullptr && out.t_is_synthetic != nullptr;
        SharingTracker tracker(want_sharing ? sub.n_t : 0);
        units.for_each([&](int64_t ui, int k, const int32_t* comps, const uint8_t* cols,
                           const double* post, const float* lls, bool cache_hit) {
            const int64_t at = unit_offset + rows.source(ui);
            if (out.class_mass != nullptr) add_class_mass(sub, ig, comps, post, k, out, at);
            if (out.group_mass != nullptr) add_group_mass(sub, comps, post, k, out, at);
            if (k == 0) return;
            if (out.winner_tid != nullptr) annotate_unit(sub, ig, post, comps, k, -1, true, out, at);
            if (want_sharing) {
                tracker.record_fractional(sub, comps, lls, post, k, cache_hit, out.t_to_g, out.t_is_synthetic);
            }
            scatter_unit(sub, ig, comps, cols, post, k, -1, counts, res);
        });
        if (want_sharing) res.sharing = tracker.finalize(sub);
        return res;
    }

    WholeCountDraw draw(units, sub.n_components);
    units.for_each([&](int64_t ui, int k, const int32_t* comps, const uint8_t*,
                       const double* post, const float*, bool) {
        if (out.class_mass != nullptr) add_class_mass(sub, ig, comps, post, k, out, unit_offset + rows.source(ui));
        draw.add_unit(k, comps, post);
    });
    const std::vector<int> choice = draw.run(rng, res.stranded, res.unrepaired);
    const bool want_sharing = out.t_to_g != nullptr && out.t_is_synthetic != nullptr;
    SharingTracker tracker(want_sharing ? sub.n_t : 0);
    units.for_each([&](int64_t ui, int k, const int32_t* comps, const uint8_t* cols,
                       const double* post, const float* lls, bool) {
        if (k == 0) return;
        const int winner = choice[static_cast<size_t>(ui)];   // SAMPLE's candidate position within the unit
        if (out.winner_tid != nullptr) annotate_unit(sub, ig, post, comps, k, winner, false, out, unit_offset + rows.source(ui));
        if (want_sharing) {
            tracker.record_sample(sub, comps, lls, k, winner, out.t_to_g, out.t_is_synthetic);
        }
        scatter_unit(sub, ig, comps, cols, post, k, winner, counts, res);
    });
    if (want_sharing) res.sharing = tracker.finalize(sub);
    return res;
}

}  // namespace rigel
