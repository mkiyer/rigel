// capture_places.h — how gDNA lies on the target bases around each region and boundary, and how well what surrounds an
// object predicts the object's own gDNA (`capture_efficiency.py`).
//
// A capture probe acts on fragments: a fragment is captured by the target bases it holds, so two objects whose fragments
// can hold the same target base share a capture level, and no others do. The target is the annotated exon bases. For
// every object (a region's contained fragments, a boundary's crossing fragments) and the gDNA length law f:
//
//   cover    t_o(x), the chance that a fragment of o holds the target base x;
//   share    T_o = E[min(target bases held, b)] / b, for a bait that holds at most b bases;
//   around   what the other objects' fragments show on o's target bases, for any value v a fragment-weighted sum:
//            Σ_x t_o(x) Σ_{j≠o} v_j t_j(x) / Σ_x t_o(x), the count a base drawn from o's fragments sees.
//
// All three are exact in f: a cover changes by one tail of f per base, and a share is a sum over one end of the fragment
// with the other end's sum read off a cumulative tail. Work goes by chunks of regions, so no answer depends on threads.
//
// An object expects μ gDNA fragments uncaptured and μ·(1 + c·T) captured, with c the capture level of its place. Around
// it lie K fragments where M0 were expected uncaptured and M0 + c·MT captured. The uncaptured mean itself varies from
// place to place by a relative variance ψ, the background law's. A place is captured with the chance π, at a level c of mean
// X and relative variance V (Gamma). An object shares the capture of what surrounds it with the chance q, and then the part
// ν of V is common to them and the rest, φ = V − ν, its own. Otherwise it is captured, or not, by itself. How alike the
// library's places are says nothing of such an object, so its level is the exponential of mean X, the law that knows a
// mean and no more (a relative variance of 1). With NB(m, v) a count whose mean m varies by the variance v, L = M0 + X·MT
// and g the chances of the surroundings given K:
//
//   P(K)     = (1 − π)·NB(M0, ψM0²) + π·NB(L, ψM0² + ν(X·MT)²)
//   P(k | K) = [q·(1 − g) + (1 − q)(1 − π)]·NB(μ, ψμ²)
//              + q·g·NB(μ(1 + c̄T), ψμ² + (ν̄ + φ)(c̄T·μ)²) + (1 − q)·π·NB(μ(1 + XT), ψμ² + (XT·μ)²)
//
// c̄ is the level that K leads to expect here, the peak of c's posterior in log c, and ν̄ the relative variance that is
// left. Of K's fragments the share s is what capture added, and only those speak of c. Of K's scatter the share κ is
// counting. The rest is the background's own unevenness, which more fragments do not average away:
//
//   (1 − c̄/X) + νκ(K·s − c̄·MT) = 0,   s = c̄MT/(M0 + c̄MT),   κ = L/(L + ψM0²),        ν̄ = ν/(1 + νκK·s²)
//
// With nothing around, K = M0 = MT = 0 and the object is read by itself, captured with the chance π.
//
// A count the solve knows to a log error e weighs as the 1/(1/k + e²) fragments that leave the same error: k and μ
// alike are scaled by 1/(1 + k·e²), and K, M0 and MT by 1/(1 + K·E²), with E the mean error of K's fragments.
//
// `pair_loglik` is Σ weight·(log P(K) + log P(k | K)), every object together with what surrounds it, with its gradient in
// the six numbers: X, V, the part ν/V, q, π, and the bait b inside T and MT, as a share of the longest fragment. V, ν/V, q
// and b are read as they are, not through a log or a log odds, so the slope does not die out towards an end of their
// range. The caller keeps q and π short of 0 and 1: at 0 or 1 itself a way has no chance at all, and the slope can say
// nothing of it.
#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include "em_squarem.h"
#include "log_gamma.h"
#include "thread_pool.h"
#include "transfer_rows.h"
#include "union_find.h"

namespace rigel::places {

// The layout, one row a region in genomic order, one reference after another; a reference's regions tile it.
struct Layout {
    std::vector<int32_t> ref;
    std::vector<int64_t> start, end;
    std::vector<uint8_t> target;
    int64_t n_regions;
    std::vector<int64_t> boundary;  // the boundary on each region's right, -1 at a reference's last
    int64_t n_boundaries = 0;

    Layout(const int32_t* ref_, const int64_t* start_, const int64_t* end_, const bool* target_, int64_t n)
        : ref(ref_, ref_ + n), start(start_, start_ + n), end(end_, end_ + n), target(target_, target_ + n),
          n_regions(n), boundary(static_cast<size_t>(n), -1) {
        for (int64_t r = 0; r < n; ++r) {
            if (end[r] < start[r]) throw std::invalid_argument("capture places: a region ends before it starts");
            if (r + 1 == n || ref[r] != ref[r + 1]) continue;
            if (start[r + 1] != end[r]) throw std::invalid_argument("capture places: a reference's regions must tile it");
            boundary[static_cast<size_t>(r)] = n_boundaries++;
        }
    }
};

// The length law's sums. f runs over lengths 0..W.
struct Lengths {
    int64_t W;
    std::vector<double> F, wF, w2F;  // Σ_{w<=l} f, w·f, w²·f
    std::vector<double> tail;        // S(s) = Σ_{w>=s} f(w), s = 0..W+1
    std::vector<double> tail_sum;    // Σ_{t<=s} S(t), t from 1
    std::vector<double> tail_first;  // Σ_{t<=s} t·S(t)
    std::vector<double> crossing;    // φ(d) = Σ_w f(w)(w-1-d)+ / Σ_w f(w)(w-1): a crossing fragment holds the base at distance d
    double crossings;                // Σ_w f(w)(w-1)

    Lengths(const double* f, int64_t n) {
        W = n - 1;
        while (W > 1 && !(f[W] > 0.0)) --W;
        const size_t m = static_cast<size_t>(W) + 2;
        F.assign(m, 0.0), wF.assign(m, 0.0), w2F.assign(m, 0.0), tail.assign(m, 0.0), tail_sum.assign(m, 0.0);
        tail_first.assign(m, 0.0);
        double total = 0.0;
        for (int64_t w = 1; w <= W; ++w) total += f[w];
        if (!(total > 0.0)) throw std::invalid_argument("capture places: the length law holds no fragment");
        for (int64_t w = 1; w <= W; ++w) {
            const double p = f[w] / total, x = static_cast<double>(w);
            F[w] = F[w - 1] + p, wF[w] = wF[w - 1] + x * p, w2F[w] = w2F[w - 1] + x * x * p;
        }
        F[W + 1] = F[W], wF[W + 1] = wF[W], w2F[W + 1] = w2F[W];
        for (int64_t s = W; s >= 1; --s) tail[s] = tail[s + 1] + f[s] / total;
        for (int64_t s = 1; s <= W + 1; ++s) {
            tail_sum[s] = tail_sum[s - 1] + tail[s];
            tail_first[s] = tail_first[s - 1] + static_cast<double>(s) * tail[s];
        }
        crossing.assign(m, 0.0);
        // φ(d)·crossings = Σ_{s>=d+2} S(s)
        crossings = 0.0;
        for (int64_t s = W; s >= 2; --s) crossings += tail[s], crossing[s - 2] = crossings;
        if (crossings > 0.0)
            for (double& c : crossing) c /= crossings;
    }

    // the chance that a fragment contained in l bases holds the base y from either end, for y = 0..l-1
    void contained(int64_t l, double* out) const {
        const int64_t top = std::min(l, W);
        const double lf = static_cast<double>(l) + 1.0, room = lf * F[top] - wF[top];
        double c = 0.0;
        for (int64_t y = 0; y < (l + 1) / 2; ++y) {
            const int64_t hi = std::min(l - y, W);  // lengths y+1 .. l-y hold one more placement at y than at y-1
            if (hi > y) c += F[hi] - F[y];
            out[y] = out[l - 1 - y] = room > 0.0 ? c / room : 0.0;
        }
    }

    // E[min(w, b)]/b over the fragments contained in l target bases, and its slope in b from above
    void contained_share(int64_t l, double b, double& share, double& slope) const {
        const int64_t top = std::min(l, W), at = std::min(top, static_cast<int64_t>(std::floor(b)));
        const double lf = static_cast<double>(l) + 1.0;
        const double room = lf * F[top] - wF[top];
        if (!(room > 0.0)) { share = slope = 0.0; return; }
        const double below = lf * wF[at] - w2F[at];
        const double above = lf * (F[top] - F[at]) - (wF[top] - wF[at]);
        share = (below / b + above) / room;
        slope = (above / room - share) / b;
    }

    // the chance that a fragment contained in l bases shares a base with one that crosses their end, which holds the
    // base y from it with the chance φ(y); 1 where none is contained
    double touching(int64_t l) const {
        const int64_t top = std::min(l, W);
        const double room = (static_cast<double>(l) + 1.0) * F[top] - wF[top];
        if (!(room > 0.0)) return 1.0;
        double held = 0.0;
        for (int64_t y = 0; y < top; ++y) held += F[std::min(l - y, W)] * crossing[y];
        return std::min(held / room, 1.0);
    }
};

// Runs body(chunk) over n chunks on every thread of the pool.
template <typename Body>
void over_chunks(ThreadPool& pool, int64_t n, Body&& body) {
    std::atomic<int64_t> next{0};
    pool.run_parallel([&](int) {
        for (int64_t c; (c = next.fetch_add(1, std::memory_order_relaxed)) < n;) body(c);
    });
}

constexpr int64_t CHUNK = 1024;  // regions a thread takes at a time: a unit of work, read by no answer

// The objects in runs of at most CHUNK: the regions' runs, then the boundaries', so that what one axis holds moves no
// run of the other. body(run, first object, one past the last).
inline int64_t object_runs(const Layout& L) {
    return (L.n_regions + CHUNK - 1) / CHUNK + (L.n_boundaries + CHUNK - 1) / CHUNK;
}
template <typename Body>
void over_objects(ThreadPool& pool, const Layout& L, Body&& body) {
    const int64_t of_regions = (L.n_regions + CHUNK - 1) / CHUNK, n = L.n_regions + L.n_boundaries;
    over_chunks(pool, object_runs(L), [&](int64_t c) {
        if (c < of_regions) body(c, c * CHUNK, std::min(L.n_regions, (c + 1) * CHUNK));
        else body(c, L.n_regions + (c - of_regions) * CHUNK, std::min(n, L.n_regions + (c - of_regions + 1) * CHUNK));
    });
}

// The target intervals within reach of the cut at region r's right edge, as distances from it: [near, far) each side.
struct Side { std::vector<std::pair<int64_t, int64_t>> at; };

inline void sides(const Layout& L, int64_t r, int64_t reach, Side& left, Side& right) {
    left.at.clear(), right.at.clear();
    const int64_t x = L.end[r];
    auto add = [&](Side& s, int64_t a, int64_t b) {
        if (!s.at.empty() && s.at.back().second == a) s.at.back().second = b; else s.at.emplace_back(a, b);
    };
    for (int64_t i = r; i >= 0 && L.ref[i] == L.ref[r] && x - L.end[i] < reach; --i)
        if (L.target[i] && L.end[i] > L.start[i]) add(left, x - L.end[i], std::min(x - L.start[i], reach));
    for (int64_t i = r + 1; i < L.n_regions && L.ref[i] == L.ref[r] && L.start[i] - x < reach; ++i)
        if (L.target[i] && L.end[i] > L.start[i]) add(right, L.start[i] - x, std::min(L.end[i] - x, reach));
}

// Σ_a min(H(a), b)·S(a+1) over the bases a = 1..W-1 a crossing fragment holds on one side, H(a) of them target, and
// `full`, the part of Σ_a S(a+1) where H(a) > b: all a fragment holds where the cut's other side has no target.
inline double one_side(const Lengths& f, const Side& side, double b, double& full) {
    double held = 0.0, have = 0.0;  // have: H(at)
    int64_t at = 0;
    for (const auto& [p, q] : side.at) {
        held += have * (f.tail_sum[p + 1] - f.tail_sum[at + 1]);
        // H grows by one a base from p to q, as far as the bait holds
        const int64_t past = p + std::min(q - p, static_cast<int64_t>(std::floor(b - have)));
        held += (have - static_cast<double>(p) - 1.0) * (f.tail_sum[past + 1] - f.tail_sum[p + 1]) +
                (f.tail_first[past + 1] - f.tail_first[p + 1]);
        have += static_cast<double>(past - p), at = past;
        if (past < q) {
            full = f.tail_sum[f.W] - f.tail_sum[at + 1];
            return held + b * full;
        }
    }
    full = 0.0;
    return held + have * (f.tail_sum[f.W] - f.tail_sum[at + 1]);
}

// E[min(target bases, b)]/b over the fragments that cross a cut, and its slope in b from above (at a whole b the slope
// below differs, and b = 1, the smallest bait, has only the one above). A crossing fragment holds a >= 1 bases left
// of the cut and r >= 1 right of it, with probability f(a+r)/crossings.
inline void crossing_share(const Lengths& f, const Side& left, const Side& right, double b, double& share, double& slope) {
    double held = 0.0, full = 0.0;  // Σ f·min(bases, b), Σ f·1[bases > b]
    if (left.at.empty() || right.at.empty()) {
        held = one_side(f, left.at.empty() ? right : left, b, full);
    } else {
        // a over the side that fills the bait first: from there on every fragment does
        auto filled = [&](const Side& s) {
            double have = 0.0;
            for (const auto& [p, q] : s.at) {
                if (have + static_cast<double>(q - p) > b) return p + static_cast<int64_t>(b - have);
                have += static_cast<double>(q - p);
            }
            return f.W;
        };
        const bool by_left = filled(left) <= filled(right);
        const Side &near = by_left ? left : right, &far = by_left ? right : left;
        size_t li = 0;
        int64_t held_near = 0;
        for (int64_t a = 1; a < f.W; ++a) {
            while (li < near.at.size() && near.at[li].second < a) ++li;
            if (li < near.at.size() && near.at[li].first < a) ++held_near;
            const double have = static_cast<double>(held_near);
            if (have > b) {
                const double rest = f.tail_sum[f.W] - f.tail_sum[a];
                held += b * rest, full += rest;
                break;
            }
            held += have * f.tail[a + 1];
            double need = b - have;
            for (const auto& [p, q0] : far.at) {
                const int64_t q = std::min(q0, f.W - a);
                if (p >= q) break;
                const int64_t whole = std::min(q - p, static_cast<int64_t>(std::floor(need)));
                held += f.tail_sum[a + p + whole] - f.tail_sum[a + p];
                need -= static_cast<double>(whole);
                if (p + whole < q) {  // the bait fills on the next base, at a part of it
                    held += need * f.tail[a + p + whole + 1], full += f.tail[a + p + whole + 1];
                    break;
                }
            }
        }
    }
    share = held / (b * f.crossings);
    slope = (full / f.crossings - share) / b;
}

// Every object's target share at a bait of b bases and its slope in b; regions first, then boundaries.
inline void target_shares(const Layout& L, const Lengths& f, double b, double* share, double* slope, ThreadPool& pool) {
    over_chunks(pool, (L.n_regions + CHUNK - 1) / CHUNK, [&](int64_t c) {
        Side left, right;
        for (int64_t r = c * CHUNK; r < std::min(L.n_regions, (c + 1) * CHUNK); ++r) {
            share[r] = slope[r] = 0.0;
            if (L.target[r]) f.contained_share(L.end[r] - L.start[r], b, share[r], slope[r]);
            if (L.boundary[r] < 0) continue;
            const int64_t o = L.n_regions + L.boundary[r];
            sides(L, r, f.W - 1, left, right);
            crossing_share(f, left, right, b, share[o], slope[o]);
        }
    });
}

// For each target region, the chance that a fragment it holds shares a base with one that crosses its end: as far the two
// are one place to a probe. 0 off the target.
inline std::vector<double> touching(const Layout& L, const Lengths& f, ThreadPool& pool) {
    std::vector<double> chance(static_cast<size_t>(L.n_regions), 0.0);
    over_chunks(pool, (L.n_regions + CHUNK - 1) / CHUNK, [&](int64_t c) {
        for (int64_t r = c * CHUNK; r < std::min(L.n_regions, (c + 1) * CHUNK); ++r)
            if (L.target[r]) chance[r] = f.touching(L.end[r] - L.start[r]);
    });
    return chance;
}

inline double dot(const double* a, const double* b, int64_t n) {
    double part[4] = {0.0, 0.0, 0.0, 0.0}, sum = 0.0;
    int64_t i = 0;
    for (; i + 4 <= n; i += 4)
        for (int q = 0; q < 4; ++q) part[q] += a[i + q] * b[i + q];
    for (; i < n; ++i) sum += a[i] * b[i];
    return sum + ((part[0] + part[1]) + (part[2] + part[3]));
}

// Every two objects whose fragments can hold the same target base, with Σ_x t_i(x) t_j(x). `around` reads off them, for
// each of `columns` values an object carries (value[o·columns + c], regions first, then boundaries), what the other
// objects' fragments show on the object's own target bases: 0 where no other object's fragment can hold one.
class Overlaps {
public:
    Overlaps(const Layout& L, const Lengths& f, ThreadPool& pool)
        : L_(L), total_(static_cast<size_t>(L.n_regions + L.n_boundaries), 0.0),
          runs_(static_cast<size_t>((L.n_regions + CHUNK - 1) / CHUNK)) {
        over_chunks(pool, static_cast<int64_t>(runs_.size()), [&](int64_t c) { find(f, c); });
    }

    void around(const double* value, int columns, double* out, ThreadPool& pool) const {
        // a run adds each pair to both its objects, its own and those past its end; the runs are added in order
        std::vector<std::vector<double>> sums(runs_.size());
        over_chunks(pool, static_cast<int64_t>(runs_.size()), [&](int64_t c) {
            const Run& run = runs_[static_cast<size_t>(c)];
            std::vector<double>& sum = sums[static_cast<size_t>(c)];
            sum.assign(static_cast<size_t>(run.objects.size()) * columns, 0.0);
            size_t at = 0;
            for (size_t i = 0; i < run.partners.size(); ++i) {
                const double* vi = value + static_cast<int64_t>(run.objects[i]) * columns;
                double* si = sum.data() + i * columns;
                for (const size_t past = at + static_cast<size_t>(run.partners[i]); at < past; ++at) {
                    const size_t j = i + static_cast<size_t>(run.pairs[at].step);
                    const double by = run.pairs[at].by, *vj = value + static_cast<int64_t>(run.objects[j]) * columns;
                    double* sj = sum.data() + j * columns;
                    for (int q = 0; q < columns; ++q) si[q] += by * vj[q], sj[q] += by * vi[q];
                }
            }
        });
        std::fill(out, out + total_.size() * columns, 0.0);
        for (size_t c = 0; c < runs_.size(); ++c)
            for (size_t i = 0; i < runs_[c].objects.size(); ++i)
                for (int q = 0; q < columns; ++q)
                    out[static_cast<int64_t>(runs_[c].objects[i]) * columns + q] += sums[c][i * columns + q];
        for (size_t o = 0; o < total_.size(); ++o)
            if (total_[o] > 0.0)
                for (int q = 0; q < columns; ++q) out[o * columns + q] /= total_[o];
    }

private:
    struct Pair { int32_t step; float by; };  // to a later object of the run, that many on
    // The objects of CHUNK regions in genomic order, a region before the boundary on its right, then those past the end
    // that share a target base with them; how many later partners each of the run's own has, and those.
    struct Run {
        std::vector<int32_t> objects, partners;
        std::vector<Pair> pairs;
    };

    // One run. An object's cover is one stretch of the target bases laid end to end: [first, first + size).
    void find(const Lengths& f, int64_t c) {
        const Layout& L = L_;
        const int64_t reach = f.W - 1, n = L.n_regions, r0 = c * CHUNK, r1 = std::min(n, r0 + CHUNK);
        Run& run = runs_[static_cast<size_t>(c)];
        struct Cover { int64_t first, size; size_t at; };
        std::vector<Cover> covers;
        std::vector<double> store;
        // target bases before region r's start, from the first region the run's fragments can hold
        int64_t t0 = r0;
        while (t0 > 0 && L.ref[t0 - 1] == L.ref[r0] && L.end[r0] - L.end[t0 - 1] < reach) --t0;
        std::vector<int64_t> before(1, 0);
        auto upto = [&](int64_t r) {
            while (static_cast<int64_t>(before.size()) <= r - t0) {
                const int64_t i = t0 + static_cast<int64_t>(before.size()) - 1;
                before.push_back(before.back() + (L.target[i] ? L.end[i] - L.start[i] : 0));
            }
            return before[static_cast<size_t>(r - t0)];
        };
        const double* phi = f.crossing.data();
        auto add = [&](int64_t object, int64_t first, size_t at) {
            run.objects.push_back(static_cast<int32_t>(object));
            covers.push_back({first, static_cast<int64_t>(store.size() - at), at});
        };
        auto add_region = [&](int64_t r) {
            const size_t at = store.size();
            if (L.target[r]) {
                store.resize(at + static_cast<size_t>(L.end[r] - L.start[r]));
                f.contained(L.end[r] - L.start[r], store.data() + at);
            }
            add(r, upto(r), at);
        };
        auto add_boundary = [&](int64_t r) {
            const size_t at = store.size();
            const int64_t x = L.end[r];
            int64_t i = r;  // the first region a fragment crossing here can hold
            while (i > t0 && L.ref[i - 1] == L.ref[r] && x - L.end[i - 1] < reach) --i;
            int64_t first = upto(i + 1);
            bool any = false;
            for (; i <= r; ++i) {
                if (!L.target[i]) continue;
                const int64_t from = std::max(L.start[i], x - reach);
                if (!any) first = upto(i) + (from - L.start[i]), any = true;
                for (int64_t y = from; y < L.end[i]; ++y) store.push_back(phi[x - 1 - y]);
            }
            for (; i < n && L.ref[i] == L.ref[r] && L.start[i] - x < reach; ++i) {
                if (!L.target[i]) continue;
                if (!any) first = upto(i), any = true;
                const int64_t past = std::min(L.end[i], x + reach);
                store.insert(store.end(), phi + (L.start[i] - x), phi + (past - x));
            }
            add(n + L.boundary[r], first, at);
        };
        for (int64_t r = r0; r < r1; ++r) {
            add_region(r);
            if (L.boundary[r] >= 0) add_boundary(r);
        }
        const size_t own = run.objects.size();
        for (int64_t r = r1; r < n && L.ref[r] == L.ref[r1 - 1]; ++r) {
            add_region(r);
            if (L.boundary[r] >= 0) add_boundary(r);
            if (L.end[r] - L.end[r1 - 1] >= 2 * reach) break;
        }
        run.partners.assign(own, 0);
        for (size_t i = 0; i < own; ++i) {
            const Cover& a = covers[i];
            const double* ta = store.data() + a.at;
            double whole = 0.0;
            for (int64_t y = 0; y < a.size; ++y) whole += ta[y];
            total_[static_cast<size_t>(run.objects[i])] = whole;
            if (a.size == 0) continue;
            for (size_t j = i + 1; j < covers.size(); ++j) {
                const Cover& b = covers[j];
                const int64_t lo = std::max(a.first, b.first), hi = std::min(a.first + a.size, b.first + b.size);
                if (lo < hi) {
                    const double both = dot(ta + (lo - a.first), store.data() + b.at + (lo - b.first), hi - lo);
                    run.pairs.push_back({static_cast<int32_t>(j - i), static_cast<float>(both)});
                    ++run.partners[i];
                } else if (run.objects[j] >= n && b.size > 0 && b.first >= a.first + a.size) {
                    break;  // a boundary past the object's reach: so is every object after it
                }
            }
        }
        run.pairs.shrink_to_fit();
    }

    const Layout& L_;
    std::vector<double> total_;  // Σ_x t_o(x)
    std::vector<Run> runs_;
};

// ----------------------------------------------------------------
// A value with its slopes in N numbers: a model written on these gives its gradient with its value.
// ----------------------------------------------------------------
template <int N>
struct Slope {
    double v = 0.0;
    std::array<double, N> d{};
    Slope() = default;
    Slope(double x) : v(x) {}
    static Slope at(double x, int j) {
        Slope s(x);
        s.d[static_cast<size_t>(j)] = 1.0;
        return s;
    }
};
template <int N>
inline Slope<N> chain(double v, const Slope<N>& a, double da) {
    Slope<N> r(v);
    for (int j = 0; j < N; ++j) r.d[j] = da * a.d[j];
    return r;
}
template <int N>
inline Slope<N> chain(double v, const Slope<N>& a, double da, const Slope<N>& b, double db) {
    Slope<N> r(v);
    for (int j = 0; j < N; ++j) r.d[j] = da * a.d[j] + db * b.d[j];
    return r;
}
template <int N> inline Slope<N> operator+(const Slope<N>& a, const Slope<N>& b) { return chain(a.v + b.v, a, 1.0, b, 1.0); }
template <int N> inline Slope<N> operator-(const Slope<N>& a, const Slope<N>& b) { return chain(a.v - b.v, a, 1.0, b, -1.0); }
template <int N> inline Slope<N> operator*(const Slope<N>& a, const Slope<N>& b) { return chain(a.v * b.v, a, b.v, b, a.v); }
template <int N> inline Slope<N> operator/(const Slope<N>& a, const Slope<N>& b) { return chain(a.v / b.v, a, 1.0 / b.v, b, -a.v / (b.v * b.v)); }
template <int N> inline Slope<N> operator+(const Slope<N>& a, double b) { return chain(a.v + b, a, 1.0); }
template <int N> inline Slope<N> operator+(double b, const Slope<N>& a) { return chain(a.v + b, a, 1.0); }
template <int N> inline Slope<N> operator-(const Slope<N>& a, double b) { return chain(a.v - b, a, 1.0); }
template <int N> inline Slope<N> operator-(double b, const Slope<N>& a) { return chain(b - a.v, a, -1.0); }
template <int N> inline Slope<N> operator*(const Slope<N>& a, double b) { return chain(a.v * b, a, b); }
template <int N> inline Slope<N> operator*(double b, const Slope<N>& a) { return chain(a.v * b, a, b); }
template <int N> inline Slope<N> operator/(double b, const Slope<N>& a) { return chain(b / a.v, a, -b / (a.v * a.v)); }
template <int N> inline Slope<N> exp(const Slope<N>& a) { const double e = std::exp(a.v); return chain(e, a, e); }
template <int N> inline Slope<N> log(const Slope<N>& a) { return chain(std::log(a.v), a, 1.0 / a.v); }
template <int N> inline Slope<N> sqrt(const Slope<N>& a) { const double r = std::sqrt(a.v); return chain(r, a, r > 0.0 ? 0.5 / r : 0.0); }
inline double value(double x) { return x; }
template <int N> inline double value(const Slope<N>& x) { return x.v; }

// log Σ_j e^{w_j + x_j} over the ways that have a chance at all, w their log chances.
template <class R, size_t M>
inline R log_mix(const std::array<R, M>& w, const std::array<R, M>& x) {
    using std::exp;
    using std::log;
    double top = NEG_INF;
    for (size_t j = 0; j < M; ++j) top = std::max(top, value(w[j]) + value(x[j]));
    R sum(0.0);
    for (size_t j = 0; j < M; ++j)
        if (value(w[j]) > NEG_INF) sum = sum + exp(w[j] + x[j] - top);
    return log(sum) + top;
}

// d log NB(k; mean m, relative variance v) / dv
inline double nb_slope_variance(double k, double m, double v) {
    // Below, the leading term, wrong by about (k + m)·v of itself; above, the exact form, which subtracts nearly equal
    // terms and loses about ε/v². The two errors meet near ε^(1/3).
    static const double small = std::cbrt(DBL_EPSILON);
    if ((k + m) * v < small) return 0.5 * ((k - m) * (k - m) - k);
    const double s = 1.0 / v, gammas = k > 0.0 ? digamma(s) - digamma(k + s) : 0.0;
    return s * s * (gammas + std::log1p(m * v) + (k - m) / (s + m));
}

// The log mass of a count whose mean itself varies by `extra` about `mean`: a negative binomial, the Poisson at 0.
inline double log_count(double k, double mean, double extra) {
    if (k == 0.0) return extra > 0.0 ? -std::log1p(extra / mean) * mean * mean / extra : -mean;
    return transfer_rows::log_negbinom(k, mean, extra > 0.0 ? mean * mean / extra : INFINITY);
}
template <int N>
inline Slope<N> log_count(double k, const Slope<N>& mean, const Slope<N>& extra) {
    const double m = mean.v, v = extra.v / (m * m), by_v = nb_slope_variance(k, m, v);
    return chain(log_count(k, m, extra.v), mean, (k - m) / (m * (1.0 + v * m)) - 2.0 * v * by_v / m, extra, by_v / (m * m));
}

// ----------------------------------------------------------------
// The places
// ----------------------------------------------------------------
enum Param { LOG_X, SPREAD, SHARED, Q, LOG_PI, BAIT, N_PARAM };

// One library's counts on its layout: the gDNA k and the uncaptured mean μ of every object (regions, then boundaries;
// μ = 0 where it has no opportunity), the weight that counts each fragment once, and what lies around each object.
struct Observed {
    std::vector<double> k, mean, weight, around;  // around: K and M0, two an object
    std::vector<double> known, known_around;      // the part of each count, and of K, that the solve measured
    double scatter;                               // of the background's own level from place to place, ψ
    double elsewhere;                             // the chance that an object that can hold no target base is captured
};

// A count k known to a log error e weighs as the fragments that would leave the same relative error: 1/(1/k + e²) of
// them, a share 1/(1 + k·e²) of what it counts.
inline double measured(double k, double error) { return 1.0 / (1.0 + k * error * error); }

inline Observed observe(const Layout& L, const Overlaps& near, const double* k, const double* mean, const double* error,
                        const double* weight, double scatter, double elsewhere, ThreadPool& pool) {
    const int64_t n = L.n_regions + L.n_boundaries;
    Observed o{{k, k + n}, {mean, mean + n}, {weight, weight + n}, {}, {}, {}, scatter, elsewhere};
    o.around.resize(2 * n), o.known.resize(n), o.known_around.resize(n);
    std::vector<double> value(3 * n), out(3 * n);
    for (int64_t i = 0; i < n; ++i) {
        const double e = k[i] > 0.0 ? error[i] : 0.0;
        value[3 * i] = weight[i] * k[i], value[3 * i + 1] = weight[i] * mean[i], value[3 * i + 2] = weight[i] * k[i] * e;
        o.known[i] = measured(k[i], e);
    }
    near.around(value.data(), 3, out.data(), pool);
    for (int64_t i = 0; i < n; ++i) {
        const double K = out[3 * i], slip = out[3 * i + 2];
        o.around[2 * i] = K, o.around[2 * i + 1] = out[3 * i + 1];
        // the solve carries a level from one object to the next, so the errors around an object add as one
        o.known_around[i] = K > 0.0 ? measured(K, slip / K) : 1.0;
    }
    return o;
}

// The gDNA fragments the solve knows to hold each object's target bases: its own count, and what the other objects put
// there.
inline std::vector<double> known_count(const Observed& o) {
    std::vector<double> n(o.k.size());
    for (size_t i = 0; i < n.size(); ++i) n[i] = o.known[i] * o.k[i] + o.known_around[i] * o.around[2 * i];
    return n;
}

// The model's numbers in the units it reads.
template <class R>
struct Levels {
    R X, nu, phi;
    R q, not_q, pi, not_pi;  // as logs
};
template <class R, class At>
inline Levels<R> levels(const double* t, At&& at) {
    using std::exp;
    using std::log;
    const R V = at(t[SPREAD], SPREAD), part = at(t[SHARED], SHARED), q = at(t[Q], Q), pi = at(t[LOG_PI], LOG_PI);
    return {exp(at(t[LOG_X], LOG_X)), V * part, V * (1.0 - part), log(q), log(1.0 - q), pi, log(1.0 - exp(pi))};
}

// What the surroundings say of one object before its own count is read, and the count's likelihood under it.
template <class R>
struct Expected {
    // the ways the object's gDNA came about: uncaptured, captured as what surrounds it is, captured by itself
    enum Way { NOT, WITH, ALONE, N_WAY };
    R surroundings;                     // log P(K)
    std::array<R, N_WAY> chance, seen;  // each way's log chance given K, and log P(k | it)
    std::array<R, 2> mean, extra;       // the count expected captured, WITH and ALONE, and the variance of that mean

    // around and share: MT and T, what the uncaptured gDNA around and in the object's own fragments fills of a bait
    Expected(const Levels<R>& v, const Observed& o, int64_t i, const R& around, const R& share)
        : surroundings(0.0), chance{v.not_pi, R(NEG_INF), v.pi} {
        using std::sqrt;
        const double part = o.known_around[i], K = part * o.around[2 * i], M0 = part * o.around[2 * i + 1];
        const double k = o.known[i] * o.k[i], mu = o.known[i] * o.mean[i];
        R level = v.X, spread = v.nu;  // of what surrounds the object, given K
        if (M0 > 0.0) {
            const double scatter = o.scatter * M0 * M0;
            const R MT = part * around, add = v.X * MT, L = M0 + add;
            const std::array<R, 2> as{R(log_count(K, M0, scatter)), log_count(K, L, scatter + v.nu * add * add)};
            surroundings = log_mix<R, 2>({v.not_pi, v.pi}, as);
            chance = {v.not_pi + log_mix<R, 2>({v.q, v.not_q}, {as[0] - surroundings, R(0.0)}),
                      v.q + v.pi + as[1] - surroundings, v.not_q + v.pi};
            // the part of the scatter of K that is counting; the rest says as little of the level
            const R counting = v.nu * (L / (L + scatter));
            const R r = 1.0 / v.X + counting * MT, b = (1.0 + counting * K) * MT - r * M0;
            const R root = sqrt(b * b + 4.0 * r * MT * M0);
            level = value(b) > 0.0 ? (b + root) / (2.0 * r * MT) : 2.0 * M0 / (root - b);
            const R s = level * MT / (M0 + level * MT);
            spread = v.nu / (1.0 + counting * K * s * s);
        }
        const double scatter = o.scatter * mu * mu;
        const R with = level * share * mu, alone = v.X * share * mu;
        mean = {mu + with, mu + alone};
        extra = {scatter + (spread + v.phi) * with * with, scatter + alone * alone};
        seen = {R(log_count(k, mu, scatter)), log_count(k, mean[0], extra[0]), log_count(k, mean[1], extra[1])};
    }
};

// Every object's target share at a bait and what its surroundings expect at it, with the slopes in the bait. The bait is a
// share of the longest fragment.
struct AtBait {
    std::vector<double> share, slope, around;  // around: MT and its slope, two an object
    AtBait(const Layout& L, const Lengths& f, const Overlaps& near, const Observed& o, double bait, ThreadPool& pool)
        : share(o.k.size()), slope(o.k.size()), around(2 * o.k.size()) {
        const double longest = static_cast<double>(f.W);
        // no bait is shorter than one base, though W·(1/W) can round to just under it
        target_shares(L, f, std::max(bait * longest, 1.0), share.data(), slope.data(), pool);
        std::vector<double> value(2 * share.size());
        for (size_t i = 0; i < share.size(); ++i) {
            slope[i] *= longest;
            const double m = o.weight[i] * o.mean[i];
            value[2 * i] = m * share[i], value[2 * i + 1] = m * slope[i];
        }
        near.around(value.data(), 2, around.data(), pool);
    }
    // whether the object can hold a target base and has an opportunity to
    bool reads(const Observed& o, int64_t i) const { return share[i] > 0.0 && o.mean[i] > 0.0; }
};

inline double pair_loglik(const Layout& L, const Lengths& f, const Overlaps& near, const Observed& o,
                          const double* theta, double* grad, ThreadPool& pool) {
    using R = Slope<N_PARAM>;
    const Levels<R> v = levels<R>(theta, [](double x, int j) { return R::at(x, j); });
    const AtBait at(L, f, near, o, theta[BAIT], pool);
    std::vector<R> part(static_cast<size_t>(object_runs(L)));  // summed in order
    over_objects(pool, L, [&](int64_t run, int64_t first, int64_t past) {
        R sum;
        auto in_bait = [](double x, double slope) {
            R r(x);
            r.d[BAIT] = slope;
            return r;
        };
        for (int64_t i = first; i < past; ++i) {
            if (!(o.weight[i] > 0.0) || !at.reads(o, i)) continue;
            const Expected<R> e(v, o, i, in_bait(at.around[2 * i], at.around[2 * i + 1]), in_bait(at.share[i], at.slope[i]));
            sum = sum + o.weight[i] * (e.surroundings + log_mix(e.chance, e.seen));
        }
        part[static_cast<size_t>(run)] = sum;
    });
    R sum;
    for (const R& s : part) sum = sum + s;
    std::copy(sum.d.begin(), sum.d.end(), grad);
    return sum.v;
}

// What the surroundings and the object's own count together say: the chance that it is captured as what surrounds it is,
// and that it is captured by itself, each with the Gamma (shape, rate) of its efficiency. Two an object, one row after the
// other. A probe may lie where no target is annotated, so an object that can hold no target base may be captured too, by
// itself: it has nothing around it, how much of a bait its fragments fill is not known (T = 1), and how often the target's
// places are captured says nothing of it. Chances of 0 where no gDNA is expected.
inline void posterior(const Layout& L, const Lengths& f, const Overlaps& near, const Observed& o, const double* theta,
                      double* chance, double* shape, double* rate, ThreadPool& pool) {
    using E = Expected<double>;
    const Levels<double> v = levels<double>(theta, [](double x, int) { return x; });
    Levels<double> off = v;
    off.pi = std::log(o.elsewhere), off.not_pi = std::log1p(-o.elsewhere);
    const AtBait at(L, f, near, o, theta[BAIT], pool);
    const int64_t n = static_cast<int64_t>(o.k.size());
    over_objects(pool, L, [&](int64_t, int64_t first, int64_t past) {
        for (int64_t i = first; i < past; ++i) {
            for (int j = 0; j < 2; ++j) chance[j * n + i] = 0.0, shape[j * n + i] = rate[j * n + i] = 1.0;
            if (!(o.mean[i] > 0.0)) continue;
            const bool on = at.share[i] > 0.0;
            const E e(on ? v : off, o, i, at.around[2 * i], on ? at.share[i] : 1.0);
            const double all = log_mix(e.chance, e.seen);
            for (int j = 0; j < 2; ++j) {
                const double by = e.mean[j] / e.extra[j];
                chance[j * n + i] = std::exp(e.chance[E::WITH + j] + e.seen[E::WITH + j] - all);
                shape[j * n + i] = e.mean[j] * by + o.known[i] * o.k[i];
                rate[j * n + i] = (by + 1.0) * o.known[i] * o.mean[i];
            }
        }
    });
}

// ----------------------------------------------------------------
// Whether the exons' objects are captured, decided together
// ----------------------------------------------------------------

// log Σ e^x of the terms added.
struct LogSum {
    double top = NEG_INF, sum = 0.0;
    void add(double x) {
        if (x > top) sum = sum * std::exp(top - x) + 1.0, top = x;
        else if (x > NEG_INF) sum += std::exp(x - top);
    }
    double value() const { return top + std::log(sum); }
};

// How an object's RNA lies on the two strand columns, any number of it as likely as another: z fragments on the other
// column, which it reaches only by the strand channel's error, and w on its own. That error differs from place to place, a
// Beta of mean κ and standard deviation σ. Under κ < 0 both strands' RNA may lie there, and one split is as likely as
// another.
class RnaColumns {
public:
    RnaColumns(double kappa, double sigma) : any_(kappa < 0.0), beta_(sigma > 0.0) {
        if (any_) return;
        log_kappa_ = std::log(kappa), log_rest_ = std::log1p(-kappa);
        if (!beta_) return;
        const double size = kappa * (1.0 - kappa) / (sigma * sigma) - 1.0;
        a_ = kappa * size, b_ = (1.0 - kappa) * size;
        whole_ = log_gamma(size) - log_gamma(a_) - log_gamma(b_);
    }
    // The log chance of (z, w) among their sum r is of_all(r) + of_each(z, w).
    double of_all(double r) const {
        if (any_) return 0.0;
        return log_gamma(r + 1.0) + (beta_ ? whole_ - log_gamma(r + a_ + b_) : 0.0);
    }
    double of_each(double z, double w) const {
        if (any_) return 0.0;
        const double lie = beta_ ? log_gamma(z + a_) + log_gamma(w + b_) : (z > 0.0 ? z * log_kappa_ : 0.0) + w * log_rest_;
        return lie - log_gamma(z + 1.0) - log_gamma(w + 1.0);
    }

private:
    bool any_, beta_;
    double log_kappa_ = 0.0, log_rest_ = 0.0, a_ = 0.0, b_ = 0.0, whole_ = 0.0;
};

// How far apart a sum over counts asks its terms, `room` counts from the nearest one at which a factor of them begins or
// ends. A factor is about √room wide there, and the trapezoid takes what lies between two terms.
inline double count_step(double room) { return std::max(std::floor(std::sqrt(0.5 * room)), 1.0); }

// log P(own, other | G of the fragments are gDNA, which lies on either column alike, and the rest are RNA).
inline double log_columns(double own, double other, double G, const RnaColumns& rna) {
    const double low = std::max(G - own, 0.0), high = std::min(G, other);  // of the gDNA on the other column
    const double all = log_gamma(G + 1.0) - G * std::log(2.0), rest = rna.of_all(own + other - G);
    LogSum sum;
    auto step = [&](double x, double left) {
        return std::min(count_step(std::min({x, G - x, other - x, own - G + x})), left);
    };
    auto add = [&](double x, double width) {
        const double split = all - log_gamma(x + 1.0) - log_gamma(G - x + 1.0);
        sum.add(split + rest + rna.of_each(other - x, own - G + x) + std::log(width));
        return split;
    };
    // from the even split either way
    const double even = std::min(std::max(std::floor(0.5 * G), low), high);
    const double up = step(even, high - even), down = step(even, even - low);
    add(even, 0.5 * (std::max(up, 1.0) + std::max(down, 1.0)));
    for (const double way : {1.0, -1.0}) {
        double x = even, before = way > 0.0 ? up : down;
        while (before > 0.0) {
            x += way * before;
            const double next = step(x, way > 0.0 ? high - x : x - low);
            // the RNA's part is a chance, so where the split alone is lost beside the sum, so is all beyond it
            if (add(x, 0.5 * (before + std::max(next, 1.0))) < sum.top + std::log(DBL_EPSILON)) break;
            before = next;
        }
    }
    return sum.value();
}

// What an object's strands say of its gDNA: how much likelier its two columns are, in nats, if that has the mean m1,
// varying by x1, than if it has m0 and x0; and how many of its fragments are gDNA in the first case, on average.
struct StrandWord {
    double ratio, gdna;
};
inline StrandWord strand_word(double own, double other, const RnaColumns& rna, double m0, double x0, double m1, double x1) {
    const double n = own + other;
    if (n == 0.0) return {log_count(0.0, m1, x1) - log_count(0.0, m0, x0), 0.0};
    LogSum without, with, gdna;
    double G = 0.0, before = 1.0;
    while (true) {
        const double next = std::min(count_step(std::min({G, n - G, std::abs(G - own), std::abs(G - other)})), n - G);
        const double wide = std::log(0.5 * (before + std::max(next, 1.0))), columns = log_columns(own, other, G, rna);
        const double a = wide + log_count(G, m0, x0), b = wide + log_count(G, m1, x1);
        without.add(columns + a), with.add(columns + b), gdna.add(columns + b + std::log(G));
        // the columns' chance may rise again after a dip, but it is a chance, and a count's law has one peak: where both
        // laws alone are lost beside the largest term so far, so is all beyond
        const double lost = std::log(DBL_EPSILON);
        if (next == 0.0 || (a < without.top + lost && b < with.top + lost)) break;
        G += next, before = next;
    }
    return {with.value() - without.value(), std::exp(gdna.value() - with.value())};
}

// What each object that can hold a target base `says` for its own capture, in nats: the count it is booked with, or its
// strands where they say more for it. The solve holds most exons to be uncaptured, so under much RNA it books little gDNA
// whatever lies there. Such a count is the solve's prior and not evidence against capture, unless the strands bear it out.
// And the Gamma (shape, rate) of its efficiency if it is captured, by itself, with the gDNA that its strands then leave.
inline void own_evidence(const Layout& L, const Lengths& f, const Overlaps& near, const Observed& o, const double* theta,
                         const double* n, const double* other, const double* kappa, double sigma, double* says,
                         double* shape, double* rate, ThreadPool& pool) {
    const Levels<double> v = levels<double>(theta, [](double x, int) { return x; });
    const AtBait at(L, f, near, o, theta[BAIT], pool);
    over_objects(pool, L, [&](int64_t, int64_t first, int64_t past) {
        for (int64_t i = first; i < past; ++i) {
            says[i] = 0.0, shape[i] = rate[i] = 1.0;
            if (!at.reads(o, i)) continue;
            const double mu = o.mean[i], add = v.X * at.share[i] * mu, x0 = o.scatter * mu * mu;
            const double m1 = mu + add, x1 = x0 + (v.nu + v.phi) * add * add, by = m1 / x1;
            const RnaColumns rna(kappa[i], sigma);
            const StrandWord strands = strand_word(n[i] - other[i], other[i], rna, mu, x0, m1, x1);
            says[i] = std::max(log_count(o.k[i], m1, x1) - log_count(o.k[i], mu, x0), strands.ratio);
            shape[i] = m1 * by + strands.gdna, rate[i] = (by + 1.0) * mu;
        }
    });
}

// The chance that each object is captured, given what every one of them says for itself, in nats. A link joins the objects
// `first` and `second`: with the chance `agree` they are captured alike, one draw at `share`, and otherwise each is drawn
// by itself. A link that would close a loop is left out, the later ones first, so all an object hears it hears once, and
// the chances are exact.
inline std::vector<double> chance_together(const double* says, int64_t n, double share, const int64_t* first,
                                           const int64_t* second, const double* agree, int64_t n_links) {
    std::vector<int64_t> kept, begin(n + 1, 0);
    UnionFind sets(static_cast<int32_t>(n));
    for (int64_t l = 0; l < n_links; ++l) {
        const int32_t a = sets.find(static_cast<int32_t>(first[l])), b = sets.find(static_cast<int32_t>(second[l]));
        if (a == b) continue;
        sets.unite(a, b), kept.push_back(l), ++begin[first[l] + 1], ++begin[second[l] + 1];
    }
    for (int64_t i = 0; i < n; ++i) begin[i + 1] += begin[i];
    std::vector<int64_t> at(begin.begin(), begin.end() - 1), joins(2 * kept.size());
    for (const int64_t l : kept) joins[at[first[l]]++] = l, joins[at[second[l]]++] = l;
    // every object after the one it hangs from
    std::vector<int64_t> order, from(n, -1), by(n, -1);
    order.reserve(n);
    for (int64_t root = 0; root < n; ++root) {
        if (from[root] >= 0) continue;
        from[root] = root, order.push_back(root);
        for (size_t next = order.size() - 1; next < order.size(); ++next)
            for (int64_t j = begin[order[next]]; j < begin[order[next] + 1]; ++j) {
                const int64_t l = joins[j], to = first[l] == order[next] ? second[l] : first[l];
                if (from[to] < 0) from[to] = order[next], by[to] = l, order.push_back(to);
            }
    }
    // what a neighbour's log odds, without what it heard from here, say for this end of the link
    auto heard = [&](int64_t l, double odds) {
        // log( agree·P/prior + 1 − agree ), P the chance whose log odds are x
        auto state = [&](double x, double prior) {
            LogSum sum;
            sum.add(std::log1p(-agree[l]));
            sum.add(std::log(agree[l] / prior) - std::max(-x, 0.0) - std::log1p(std::exp(-std::abs(x))));
            return sum.value();
        };
        return state(odds, share) - state(-odds, 1.0 - share);
    };
    std::vector<double> odds(says, says + n), up(n, 0.0);
    for (double& x : odds) x += std::log(share) - std::log1p(-share);
    for (size_t j = order.size(); j-- > 0;)
        if (const int64_t i = order[j]; by[i] >= 0) up[i] = heard(by[i], odds[i]), odds[from[i]] += up[i];
    for (const int64_t i : order)
        if (by[i] >= 0) odds[i] += heard(by[i], odds[from[i]] - up[i]);
    for (double& x : odds) x = 1.0 / (1.0 + std::exp(-x));
    return odds;
}

}  // namespace rigel::places
