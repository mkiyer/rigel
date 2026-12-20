// em_evidence.h — optional evidence-based restriction of the fitted support.
#pragma once

#include <algorithm>
#include <cmath>
#include <numeric>
#include <optional>
#include <utility>
#include <vector>

#include "em_local.h"
#include "union_find.h"

namespace rigel::map_fit {

enum class Selection { off, uncertified, retained, removed, inconclusive, over_budget, work_limit };

inline const char* name(Selection s) {
    switch (s) {
        case Selection::off: return "off";
        case Selection::uncertified: return "uncertified";
        case Selection::retained: return "retained";
        case Selection::removed: return "removed";
        case Selection::inconclusive: return "inconclusive";
        case Selection::over_budget: return "over_budget";
        case Selection::work_limit: return "work_limit";
    }
    throw std::logic_error("invalid MAP selection status");
}

struct EvidenceStats {
    Selection status = Selection::off;
    int seeds = 0, removed = 0, active_removed = 0, grouped = 0;
    int unresolved = 0;
    int64_t refits = 0, local_tests = 0;
    int tied = 0;
    double objective = -INF, tie_loss = 0;
    double loss_upper = 0;
    double gap = INF;
};

class Evidence {
    static constexpr double PRICE = 1;  // nats per removed annotated transcript
    static constexpr size_t MAX_CHAIN = 40;
    enum class Price { supported, replaceable, unresolved };
    struct Test {
        Price price = Price::supported;
        int absorber = -1;  // intergenic, gDNA or a supported component ends the chain
    };

    Problem& problem_;
    const LocusSubProblem& sub_;
    const uint8_t* synthetic_;
    const int budget_;
    const int dna_;
    const Fit& base_;
    EvidenceStats& stats_;
    size_t remaining_;

    bool annotated(int i) const {
        return i >= 0 && i < dna_ && !synthetic_[sub_.local_to_global_t[i]];
    }

    // A restriction costs F* - F*_restricted. Keep both optimization
    // uncertainties. A loose *lower* bound suffices to protect a label.
    // Only a certified fit can provide an absorber or the final rates.
    Price price(const std::vector<int>& drop, double limit, Fit& trial, double& upper) {
        if (!remaining_) return Price::unresolved;
        --remaining_;
        ++stats_.refits;
        trial = problem_.refit(base_.rate, budget_, synthetic_, drop,
                               base_.stats.objective - limit - MAX_GAP);
        if (trial.infeasible) return Price::supported;
        if (!trial.valid) return Price::unresolved;
        const double diff = base_.stats.objective - trial.stats.objective;
        const double pad = roundoff(1 + std::abs(base_.stats.objective) + std::abs(trial.stats.objective));
        if (diff - trial.stats.gap - pad >= limit) return Price::supported;
        upper = diff + base_.stats.gap + pad;
        if (trial.stats.stop == Stop::certified && upper >= 0 && upper < limit)
            return Price::replaceable;
        return Price::unresolved;
    }

    Test classify(const LocalPrice& result) {
        ++stats_.local_tests;
        if (result.infeasible) return {};
        // The local comparison is relative to the full fit. Reserve a
        // roundoff allowance for the subtraction of log terms.
        const double pad = 4 * roundoff(1 + std::abs(base_.stats.objective));
        if (result.loss - result.gap - pad >= PRICE) return {};
        const double upper = result.loss + base_.stats.gap + pad;
        if (result.gap <= 1e-3 && upper >= 0 && upper < PRICE)
            return {Price::replaceable, result.absorber};
        return {Price::unresolved};
    }

    Test test(const std::vector<int>& drop) {
        Fit trial;
        double upper;
        const Price result = price(drop, PRICE, trial, upper);
        if (result != Price::replaceable) return {result};
        // The fixed background absorbs the change in fitted locus
        // mass. Compare *increases*, not the final component sizes.
        const double before = std::accumulate(base_.rate.begin(), base_.rate.end(), 0.0);
        const double after = std::accumulate(trial.rate.begin(), trial.rate.end(), 0.0);
        double largest = std::max(0.0, before - after);
        int winner = -1;
        for (int i = 0; i <= dna_; ++i) {
            const double gain = trial.rate[i] - base_.rate[i];
            if (gain > largest) {
                winner = i;
                largest = gain;
            }
        }
        return largest > 0 ? Test{result, winner} : Test{Price::unresolved};
    }

public:
    Evidence(Problem& problem, const LocusSubProblem& sub, const uint8_t* synthetic, int iterations,
             const Fit& base, EvidenceStats& stats, size_t work)
        : problem_(problem), sub_(sub), synthetic_(synthetic), budget_(iterations),
          dna_(sub.gdna_idx), base_(base), stats_(stats),
          remaining_((1U << 24) / std::max<size_t>(work, 1)) {}

    // Every decision compares against the same full solution. Never
    // change the support while traversing the candidate list.
    Selection select(Fit& replacement, int32_t* groups, uint8_t* removed) {
        if (!base_.valid || base_.stats.stop != Stop::certified) return Selection::uncertified;
        stats_.gap = base_.stats.gap;
        stats_.objective = base_.stats.objective;
        stats_.tied = base_.stats.tied;
        stats_.tie_loss = base_.stats.tie_loss;
        const auto& ids = sub_.local_to_global_t;
        std::vector<Test> single(dna_);
        std::vector<int> seeds;
        for (int i = 0; i < dna_; ++i) {
            if (!annotated(i) || !problem_.support()[i] || problem_.required(i)) continue;
            // A zero-rate label is free to remove on its own. It can
            // still absorb another member's mass on a joint refit.
            if (base_.rate[i] == 0) {
                single[i].price = Price::replaceable;
                continue;
            }
            seeds.push_back(i);
        }
        stats_.seeds = static_cast<int>(seeds.size());
        if (seeds.empty()) return Selection::retained;
        std::optional<LocalPrices> local;
        if (seeds.size() >= remaining_) {
            local.emplace(problem_, base_);
            if (!local->prepare()) return Selection::work_limit;
            const auto prices = local->singles(seeds, PRICE, budget_);
            for (size_t j = 0; j < seeds.size(); ++j)
                single[seeds[j]] = classify(prices[j]);
            remaining_ = 1;  // reserve a full fit for the joint test
        } else {
            for (int i : seeds) single[i] = test({i});
        }

        const auto span_copy = problem_.span_copies(synthetic_);
        UnionFind sets(dna_);
        std::vector<bool> candidate(dna_), protected_group(dna_), blocked(dna_);
        for (int i : seeds) {
            if (single[i].price == Price::unresolved) ++stats_.unresolved;
            if (single[i].price != Price::replaceable) continue;
            std::vector<int> chain{i};
            Test current = single[i];
            while (current.price == Price::replaceable && annotated(current.absorber)) {
                const int j = current.absorber;
                // A span ends a chain. Its identical annotation must do
                // the same, independent of how the refit divided the gain.
                if (single[j].price == Price::supported || span_copy[j]) break;
                if (single[j].price == Price::unresolved ||
                    std::find(chain.begin(), chain.end(), j) != chain.end()) {
                    current.price = Price::unresolved;
                    break;
                }
                chain.push_back(j);
                if (chain.size() > MAX_CHAIN) break;
                if (!remaining_) return Selection::work_limit;
                current = local ? classify(local->test(chain, PRICE, budget_)) : test(chain);
            }
            if (current.price == Price::unresolved) {
                // Unknown support is never a valid reason for removing a
                // label. Protect this chain, including intersecting labels.
                ++stats_.unresolved;
                for (int j : chain) blocked[j] = true;
            } else if (current.price == Price::supported || chain.size() > MAX_CHAIN) {
                for (int j : chain) {
                    sets.unite(i, j);
                    protected_group[j] = true;
                }
            } else {
                for (int j : chain) candidate[j] = true;
            }
        }
        local.reset();  // the joint fit overwrites the cached inverse likelihoods

        std::vector<int> first(dna_, -1), drop;
        size_t active = 0;
        for (int i = 0; i < dna_; ++i) {
            if (protected_group[i]) {
                int& rep = first[sets.find(i)];
                if (rep < 0) rep = ids[i];
                if (groups) groups[ids[i]] = rep;
                ++stats_.grouped;
            } else if (candidate[i] && !blocked[i]) {
                drop.push_back(i);
                active += base_.rate[i] > 0;
            }
        }
        if (!active) return stats_.unresolved ? Selection::inconclusive : Selection::retained;
        if (!remaining_) return Selection::work_limit;

        // Only expressed components earn a budget. Inactive absorbers
        // are excluded too, without buying their group an extra nat.
        double upper;
        const Price joint = price(drop, PRICE * active, replacement, upper);
        if (joint == Price::supported) return Selection::over_budget;
        if (joint == Price::unresolved) return Selection::inconclusive;
        for (int i : drop)
            if (removed) removed[ids[i]] = 1;
        stats_.removed = static_cast<int>(drop.size());
        stats_.active_removed = static_cast<int>(active);
        stats_.loss_upper = upper;
        stats_.objective = replacement.stats.objective;
        stats_.tied = replacement.stats.tied;
        stats_.tie_loss = replacement.stats.tie_loss;
        stats_.gap = replacement.stats.gap;
        return Selection::removed;
    }
};

}  // namespace rigel::map_fit
