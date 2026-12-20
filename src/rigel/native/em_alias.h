// em_alias.h — initial votes and observational ties among indirect RNA.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

#include "em_matrix.h"
#include "union_find.h"

namespace rigel::map_fit {

// A proposal changes only the allocation within a locus. Its caller
// must charge the joint change against the global objective bound.
struct Split {
    Vector rate;
    std::vector<std::pair<int, int>> aliases;  // global transcript and representative
};

class IndirectRNA {
    struct Column {
        size_t matrix;
        int j;
    };
    using Occurrences = std::vector<Column>;
    const std::vector<Matrix>& matrices_;
    const LocusSubProblem& sub_;
    const int dna_;
    std::vector<Occurrences> columns_;
    std::vector<int> labels_;

    // Compare differences before exponential truncation. Every row
    // of the losing label must be at least as well explained after
    // charging the receiver for its difference in log effective length.
    bool dominates(const Occurrences& better, const Occurrences& other, double log_ratio) const {
        if (better.size() < other.size()) return false;
        auto b = better.begin();
        for (auto [u, j] : other) {
            b = std::lower_bound(b, better.end(), u,
                                 [](Column c, size_t index) { return c.matrix < index; });
            if (b == better.end() || b->matrix != u) return false;
            const auto& ec = matrices_[u].ec;
            for (size_t r = 0; r < ec.ll_flat.size(); r += ec.k) {
                const double score = ec.ll_flat[r + j];
                if (score != -INF && ec.ll_flat[r + b->j] - score < log_ratio) return false;
            }
        }
        return true;
    }

    // Sum the squared change in row likelihood relative to the whole
    // mixture, including rows in which only one of the two appears.
    bool tie_candidate(const Occurrences& a, const Occurrences& b, double count, double tilt) const {
        if (count * tilt > MAX_GAP) return false;
        Sum distance;
        size_t u = 0, v = 0;
        while (u < a.size() || v < b.size()) {
            const size_t left = u < a.size() ? a[u].matrix : matrices_.size();
            const size_t right = v < b.size() ? b[v].matrix : matrices_.size();
            const auto& m = matrices_[std::min(left, right)];
            const int i = left <= right ? a[u++].j : -1;
            const int j = right <= left ? b[v++].j : -1;
            const double* row = m.q.data();
            for (size_t r = 0; r < m.inv.size(); ++r) {
                const double delta = ((i < 0 ? 0 : row[i]) - (j < 0 ? 0 : row[j])) * m.inv[r] * count;
                distance.add(m.ec.row_units[r] * delta * delta);
                if (distance.value > 2 * MAX_GAP) return false;
                row += m.ec.k;
            }
        }
        // For |d| <= r < 1, d - log(1+d) <= d²/(2(1-r)).
        // Each row has weight at least one. The norm therefore bounds
        // every relative change for a transfer of this size or less.
        const double radius = std::sqrt(distance.value);
        return radius < 1 && count * tilt + distance.value / (2 * (1 - radius)) <= MAX_GAP;
    }

public:
    // One entry per class, regardless of its row count or multiplicity.
    // Exclude direct counts and component priors in all cases. Supply
    // the synthetic mask for the annotation-only vote and fitted split.
    IndirectRNA(const std::vector<Matrix>& matrices, const LocusSubProblem& sub,
                const std::vector<bool>& allowed, const Vector& direct, const uint8_t* synthetic)
        : matrices_(matrices), sub_(sub), dna_(sub.gdna_idx) {
        if (dna_ < 2) return;
        columns_.resize(dna_);
        const auto& id = sub.local_to_global_t;
        for (size_t u = 0; u < matrices_.size(); ++u) {
            const auto& m = matrices_[u];
            for (int j = 0; j < m.width; ++j) {
                const int i = m.ec.comp_idx[j];
                if (i < dna_ && allowed[i] && direct[i] == 0 && (!synthetic || !synthetic[id[i]]))
                    columns_[i].push_back({u, j});
            }
        }
        for (int i = 0; i < dna_; ++i)
            if (!columns_[i].empty()) labels_.push_back(i);
    }

    bool has_pair() const { return labels_.size() > 1; }

    // A permanent span can take an annotation's entire rate if both are
    // indirect and have exactly the same column, including row admissions.
    std::vector<bool> span_copies(const uint8_t* synthetic) const {
        std::vector<bool> matched(dna_);
        const auto& id = sub_.local_to_global_t;
        const auto& length = sub_.log_eff_len;
        for (int i : labels_) {
            if (!synthetic[id[i]]) continue;
            // A copy must occur in every class. Search the narrowest one.
            const auto& span = columns_[i];
            const auto narrowest = std::min_element(span.begin(), span.end(), [&](Column a, Column b) {
                return matrices_[a.matrix].width < matrices_[b.matrix].width;
            });
            const auto& m = matrices_[narrowest->matrix];
            for (int j = 0; j < m.width; ++j) {
                const int k = m.ec.comp_idx[j];
                if (k >= dna_ || matched[k] || synthetic[id[k]] || length[k] != length[i]) continue;
                const auto& other = columns_[k];
                // Mutual weak dominance uses the original scores. Equality
                // after exponential underflow alone would be insufficient.
                if (span.size() == other.size() && dominates(span, other, 0) && dominates(other, span, 0))
                    matched[k] = true;
            }
        }
        return matched;
    }

    // Coverage only seeds the full fit. Share the vote among labels
    // that always occur together so a nearly flat objective cannot
    // retain an arbitrary initial split. Keep every likelihood separate.
    void balance_vote(Vector& vote) const {
        if (!has_pair()) return;
        auto labels = labels_;
        auto by_classes = [&](int i, int j) {
            const auto& a = columns_[i];
            const auto& b = columns_[j];
            if (a.size() != b.size()) return a.size() < b.size();
            return std::lexicographical_compare(a.begin(), a.end(), b.begin(), b.end(),
                [](Column x, Column y) { return x.matrix < y.matrix; });
        };
        std::stable_sort(labels.begin(), labels.end(), by_classes);
        for (size_t first = 0, end; first < labels.size(); first = end) {
            end = first + 1;
            while (end < labels.size() && !by_classes(labels[first], labels[end])) ++end;
            if (end == first + 1) continue;
            // Re-averaging identical binary values can move by one ulp.
            const double original = vote[labels[first]];
            bool identical = true;
            Sum total;
            for (size_t j = first; j < end; ++j) {
                const double value = vote[labels[j]];
                identical &= value == original;
                total.add(value);
            }
            if (identical) continue;
            const double mean = total.value / (end - first);
            for (size_t j = first; j < end; ++j) vote[labels[j]] = mean;
        }
    }

    // A small perturbation of the exposure alone must cost at most
    // FIT_GAP, even if it affects every observation. The screen and
    // final joint check still use the original lengths and scores.
    Split propose(const Vector& x, const Vector& gradient, const Vector& caps, double observations) const {
        if (!has_pair()) return {};
        const auto& id = sub_.local_to_global_t;
        const auto& length = sub_.log_eff_len;
        const double length_tolerance = FIT_GAP / observations;

        UnionFind sets(dna_);
        bool found = false;
        std::vector<int> peers, receiver(dna_);
        std::iota(receiver.begin(), receiver.end(), 0);
        for (int i : labels_) {
            if (!(x[i] > 0)) continue;
            // Candidate pairs must share the most informative row of
            // at least one expressed member. This avoids a dense scan.
            const Matrix* anchor = nullptr;
            const double* row = nullptr;
            double best = 0;
            for (auto [u, j] : columns_[i]) {
                const auto& m = matrices_[u];
                for (size_t r = 0; r < m.inv.size(); ++r) {
                    const double slope = m.q[r * m.ec.k + j] * m.inv[r];
                    if (slope > best) {
                        best = slope;
                        anchor = &m;
                        row = m.q.data() + r * m.ec.k;
                    }
                }
            }
            if (!anchor) continue;
            // A chain of small differences need not be a numerical
            // tie. Compare both members to the best slope on this row.
            peers.clear();
            int peak = i;
            for (int j = 0; j < anchor->width; ++j) {
                const int k = anchor->ec.comp_idx[j];
                if (k >= dna_ || columns_[k].empty() || row[j] == 0) continue;
                if (std::abs(length[i] - length[k]) > length_tolerance) continue;
                peers.push_back(k);
                if (gradient[k] > gradient[peak]) peak = k;
            }
            if (peers.size() < 2) continue;

            // Both direct counts are zero and any pooled prior is
            // constant in this direction. Test the best slope only.
            // Any yet better dominator would also occur on this row.
            if (peak != i && dominates(columns_[peak], columns_[i], length[peak] - length[i])) {
                receiver[i] = peak;
                found = true;
            }

            // Use the available evidence, independent of the fitted split.
            // Moving a coordinate to the mean of m rates in [0,U] can
            // change it by at most (1 - 1/m) U.
            const double fraction = 1.0 - 1.0 / peers.size();
            const int source = receiver[i];
            for (int k : peers) {
                if (sets.find(source) == sets.find(k)) continue;
                const double tilt = gradient[peak] - std::min(gradient[source], gradient[k]);
                const double radius = std::max(1.0, fraction * std::max(caps[source], caps[k]));
                if (tie_candidate(columns_[source], columns_[k], radius, tilt)) {
                    sets.unite(source, k);
                    found = true;
                }
            }
        }
        if (!found) return {};

        Vector total(dna_, 0);
        std::vector<int> size(dna_, 0), first(dna_, -1);
        for (int i = 0; i < dna_; ++i) {
            const int root = sets.find(i);
            if (!size[root]++) first[root] = id[i];
            total[sets.find(receiver[i])] += x[i];
        }
        Split split;
        split.rate.resize(dna_);
        for (int i = 0; i < dna_; ++i) {
            const int root = sets.find(i);
            split.rate[i] = total[root] / size[root];
            if (size[root] > 1) split.aliases.emplace_back(id[i], first[root]);
        }
        return split;
    }
};

}  // namespace rigel::map_fit
