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
//            Σ_x t_o(x) Σ_{j≠o} v_j t_j(x) / Σ_x t_o(x), the count at a base drawn from o's fragments.
//
// All three are exact in f: a cover changes by one tail of f per base, and a share is a sum over one end of the fragment
// with the other end's sum read off a cumulative tail. Work goes by chunks of regions, so no result depends on threads.
//
// An object is expected to hold μ gDNA fragments uncaptured and μ·(1 + c·T) captured, with c the capture level of its
// place. Around it lie K fragments where M0 were expected uncaptured and M0 + c·MT captured. The uncaptured mean itself
// varies from place to place by a relative variance ψ, the background law's. A place is captured with the chance π, at
// a level c of mean X and relative variance V (Gamma). An object shares the capture of what surrounds it with the
// chance q, and then the part ν of V is common to them and the rest, φ = V − ν, its own. Otherwise it is captured, or
// not, by itself. How alike the library's places are carries no information on such an object, so its level is the
// exponential of mean X, the law that assumes a mean and no more (a relative variance of 1). With NB(m, v) a count
// whose mean m varies by the variance v, L = M0 + X·MT and g the chances of the surroundings given K:
//
//   P(K)     = (1 − π)·NB(M0, ψM0²) + π·NB(L, ψM0² + ν(X·MT)²)
//   P(k | K) = [q·(1 − g) + (1 − q)(1 − π)]·NB(μ, ψμ²)
//              + q·g·NB(μ(1 + c̄T), ψμ² + (ν̄ + φ)(c̄T·μ)²) + (1 − q)·π·NB(μ(1 + XT), ψμ² + (XT·μ)²)
//
// c̄ is the level that K leads to expect here, the peak of c's posterior in log c, and ν̄ the relative variance that is
// left. Of K's fragments the share s is what capture added, and only those carry information on c. Of K's scatter the
// share κ is counting. The rest is the background's own unevenness, which more fragments do not average away:
//
//   (1 − c̄/X) + νκ(K·s − c̄·MT) = 0,   s = c̄MT/(M0 + c̄MT),   κ = L/(L + ψM0²),        ν̄ = ν/(1 + νκK·s²)
//
// With nothing around, K = M0 = MT = 0 and the object is read by itself, captured with the chance π.
//
// A count known to a log error e weighs as the 1/(1/k + e²) fragments that leave the same error: k and μ alike are
// scaled by 1/(1 + k·e²), and K, M0 and MT by 1/(1 + K·E²), with E the mean error of K's fragments.
//
// `pair_loglik` is Σ weight·(log P(K) + log P(k | K)), every object together with what surrounds it, with its gradient
// in the six numbers: X, V, the part ν/V, q, π, and the bait b inside T and MT, as a share of the longest fragment. V,
// ν/V, q and b are read as they are, not through a log or a log odds, so the slope does not vanish towards an end of
// their range. The caller keeps q and π short of 0 and 1: at 0 or 1 itself a way has no chance at all, and the slope
// carries no information on it.
#pragma once

#include <algorithm>
#include <atomic>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "em_squarem.h"
#include "lanes.h"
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
    std::vector<double> crossing;    // φ(d) = Σ_w f(w)(w-1-d)+ / Σ_w f(w)(w-1): one that crosses holds the base at d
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
        const int64_t top = std::min(l, W);
        const int64_t at = (b >= static_cast<double>(top)) ? top : static_cast<int64_t>(std::floor(b));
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

constexpr int64_t CHUNK = 1024;  // regions a thread takes at a time: a unit of work that no result depends on

// An array left as it comes: the threads that fill it are the first to touch it.
typedef std::unique_ptr<double[]> Array;
inline Array array_of(int64_t n) { return Array(new double[static_cast<size_t>(n)]); }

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
        const double rem = b - have;
        const int64_t step = (rem >= static_cast<double>(q - p)) ? (q - p) : static_cast<int64_t>(std::floor(rem));
        const int64_t past = p + step;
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
    if (!(f.crossings > 0.0)) { share = slope = 0.0; return; }
    double held = 0.0, full = 0.0;  // Σ f·min(bases, b), Σ f·1[bases > b]
    if (left.at.empty() || right.at.empty()) {
        held = one_side(f, left.at.empty() ? right : left, b, full);
    } else {
        // a over the side that fills the bait first: from there on every fragment does
        auto filled = [&](const Side& s) {
            double have = 0.0;
            for (const auto& [p, q] : s.at) {
                if (have + static_cast<double>(q - p) > b) return p + static_cast<int64_t>(std::max(0.0, b - have));
                have += static_cast<double>(q - p);
            }
            return f.W;
        };
        const bool by_left = filled(left) <= filled(right);
        const Side &near = by_left ? left : right, &far = by_left ? right : left;
        const bool covers_all = b >= static_cast<double>(f.W);
        const int64_t whole = covers_all ? f.W : static_cast<int64_t>(std::floor(b));
        const double part = covers_all ? 0.0 : (b - static_cast<double>(whole));
        const double *tail = f.tail.data() + 1, *tail_sum = f.tail_sum.data();
        // the fragments that hold a bases of the near side, `bases` of them target
        const auto holding = [&](int64_t a, int64_t bases) {
            held += static_cast<double>(bases) * tail[a];
            int64_t room = whole - bases;
            for (const auto& [p, end] : far.at) {
                if (const int64_t past = p + room; past < end && a + past < f.W) {  // the bait fills on the next base
                    held += tail_sum[a + past] - tail_sum[a + p];
                    held += part * tail[a + past], full += tail[a + past];
                    return;
                }
                const int64_t q = std::min(end, f.W - a);
                if (p >= q) return;
                held += tail_sum[a + q] - tail_sum[a + p];
                room -= q - p;
            }
        };
        int64_t a = 1, bases = 0;
        for (const auto& [p, q] : near.at) {
            for (; a <= p; ++a) holding(a, bases);
            for (; a <= q && bases < whole; ++a) holding(a, ++bases);
            if (a > q) continue;
            const double rest = tail_sum[f.W] - tail_sum[a];
            held += b * rest, full += rest, a = f.W;
            break;
        }
        for (; a < f.W; ++a) holding(a, bases);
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

// For each target region, the chance that a fragment it holds shares a base with one that crosses its end: as far as
// they do, the two are one place to a probe. 0 off the target.
inline std::vector<double> touching(const Layout& L, const Lengths& f, ThreadPool& pool) {
    std::vector<double> chance(static_cast<size_t>(L.n_regions), 0.0);
    over_chunks(pool, (L.n_regions + CHUNK - 1) / CHUNK, [&](int64_t c) {
        for (int64_t r = c * CHUNK; r < std::min(L.n_regions, (c + 1) * CHUNK); ++r)
            if (L.target[r]) chance[r] = f.touching(L.end[r] - L.start[r]);
    });
    return chance;
}

inline double dot(const double* a, const double* b, int64_t n) {
    // two numbers side by side: a processor works on both in the time of one
    Lanes<> one{}, next{};
    double sum = 0.0;
    int64_t i = 0;
    for (; i + 4 <= n; i += 4) one += load(a + i) * load(b + i), next += load(a + i + 2) * load(b + i + 2);
    for (; i < n; ++i) sum += a[i] * b[i];
    return sum + ((one[0] + one[1]) + (next[0] + next[1]));
}

// Every two objects whose fragments can hold the same target base, with Σ_x t_i(x) t_j(x). `around` reads off them, for
// each of `columns` values an object carries (value[o·columns + c], regions first, then boundaries), what the other
// objects' fragments show on the object's own target bases: 0 where no other object's fragment can hold one.
class Overlaps {
public:
    Overlaps(const Layout& L, const Lengths& f, ThreadPool& pool)
        : L_(L), total_(static_cast<size_t>(L.n_regions + L.n_boundaries), 0.0),
          runs_(static_cast<size_t>((L.n_regions + CHUNK - 1) / CHUNK)) {
        std::atomic<int64_t> next{0};
        pool.run_parallel([&](int) {
            Room room;
            for (int64_t c; (c = next.fetch_add(1, std::memory_order_relaxed)) < static_cast<int64_t>(runs_.size());)
                find(f, c, room);
        });
    }

    void around(const double* value, int columns, double* out, ThreadPool& pool) const {
        // a run adds each pair to both its objects, its own and those past its end
        std::vector<std::vector<double>> past(runs_.size());
        over_chunks(pool, static_cast<int64_t>(runs_.size()), [&](int64_t c) {
            const Run& run = runs_[static_cast<size_t>(c)];
            const size_t own = run.partners.size() * columns;
            std::vector<double> sum(run.objects.size() * columns, 0.0);
            size_t at = 0;
            for (size_t i = 0; i < run.partners.size(); ++i) {
                const double* vi = value + static_cast<int64_t>(run.objects[i]) * columns;
                double* si = sum.data() + i * columns;
                for (const size_t end = at + static_cast<size_t>(run.partners[i]); at < end; ++at) {
                    const size_t j = i + static_cast<size_t>(run.pairs[at].step);
                    const double by = run.pairs[at].by, *vj = value + static_cast<int64_t>(run.objects[j]) * columns;
                    double* sj = sum.data() + j * columns;
                    for (int q = 0; q < columns; ++q) si[q] += by * vj[q], sj[q] += by * vi[q];
                }
                std::copy_n(si, columns, out + static_cast<int64_t>(run.objects[i]) * columns);
            }
            past[static_cast<size_t>(c)].assign(sum.begin() + static_cast<int64_t>(own), sum.end());
        });
        // what lies past a run's end is the next one's own, or past that one's end too: the runs are added in order
        for (size_t c = 0; c + 1 < runs_.size(); ++c) {
            const size_t own = runs_[c].partners.size(), of_next = runs_[c + 1].partners.size();
            for (size_t i = 0; i < runs_[c].objects.size() - own; ++i) {
                double* to = i < of_next ? out + static_cast<int64_t>(runs_[c].objects[own + i]) * columns
                                         : past[c + 1].data() + (i - of_next) * columns;
                for (int q = 0; q < columns; ++q) to[q] += past[c][i * columns + q];
            }
        }
        over_objects(pool, L_, [&](int64_t, int64_t first, int64_t end) {
            for (int64_t o = first; o < end; ++o)
                if (const double all = total_[static_cast<size_t>(o)]; all > 0.0)
                    for (int q = 0; q < columns; ++q) out[o * columns + q] /= all;
        });
    }

private:
    struct Partner { int32_t step; float by; };  // a later object of the run, that many on
    // The objects of CHUNK regions in genomic order, a region before the boundary on its right, then those past the end
    // that share a target base with them; how many later partners each of the run's own has, and those.
    struct Run {
        std::vector<int32_t> objects, partners;
        std::vector<Partner> pairs;
    };
    // An object's cover is one stretch of the target bases laid end to end, [first, first + size), kept from `at` on in
    // the store. A thread keeps its room from one run to the next.
    struct Cover { int64_t first, size; size_t at; };
    struct Room {
        std::vector<Cover> covers;
        std::vector<double> store;
        std::vector<Partner> pairs;
    };

    // One run.
    void find(const Lengths& f, int64_t c, Room& room) {
        const Layout& L = L_;
        const int64_t reach = f.W - 1, n = L.n_regions, r0 = c * CHUNK, r1 = std::min(n, r0 + CHUNK);
        Run& run = runs_[static_cast<size_t>(c)];
        std::vector<Cover>& covers = room.covers;
        std::vector<double>& store = room.store;
        std::vector<Partner>& pairs = room.pairs;
        covers.clear(), store.clear(), pairs.clear();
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
                store.insert(store.end(), std::make_reverse_iterator(phi + (x - from)),
                             std::make_reverse_iterator(phi + (x - L.end[i])));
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
                    pairs.push_back({static_cast<int32_t>(j - i), static_cast<float>(both)});
                    ++run.partners[i];
                } else if (run.objects[j] >= n && b.size > 0 && b.first >= a.first + a.size) {
                    break;  // a boundary past the object's reach: so is every object after it
                }
            }
        }
        run.pairs.assign(pairs.begin(), pairs.end());
    }

    const Layout& L_;
    std::vector<double> total_;  // Σ_x t_o(x)
    std::vector<Run> runs_;
};

// ----------------------------------------------------------------
// The model's arithmetic
// ----------------------------------------------------------------
enum Param { LOG_X, SPREAD, SHARED, Q, LOG_PI, BAIT, N_PARAM };

// A value with its slopes in these numbers: a model written on these gives its gradient with its value.
struct Slope {
    double v, d[N_PARAM];
    Slope() = default;  // the slopes left as they come: what makes one writes them all
    Slope(double x) : v(x), d{} {}
};
inline double value(double x) { return x; }
inline double value(const Slope& x) { return x.v; }
inline Slope chain(double v, const Slope& a, double da) {
    Slope r;
    r.v = v;
    for (int j = 0; j < N_PARAM; ++j) r.d[j] = da * a.d[j];
    return r;
}
inline Slope chain(double v, const Slope& a, double da, const Slope& b, double db) {
    Slope r;
    r.v = v;
    for (int j = 0; j < N_PARAM; ++j) r.d[j] = da * a.d[j] + db * b.d[j];
    return r;
}
inline Slope operator+(const Slope& a, const Slope& b) { return chain(a.v + b.v, a, 1.0, b, 1.0); }
inline Slope operator-(const Slope& a, const Slope& b) { return chain(a.v - b.v, a, 1.0, b, -1.0); }
inline Slope operator*(const Slope& a, const Slope& b) { return chain(a.v * b.v, a, b.v, b, a.v); }
inline Slope operator/(const Slope& a, const Slope& b) { return chain(a.v / b.v, a, 1.0 / b.v, b, -a.v / (b.v * b.v)); }
inline Slope operator+(double b, const Slope& a) { return chain(a.v + b, a, 1.0); }
inline Slope operator-(double b, const Slope& a) { return chain(b - a.v, a, -1.0); }
inline Slope operator*(double b, const Slope& a) { return chain(a.v * b, a, b); }
inline Slope operator/(double b, const Slope& a) { return chain(b / a.v, a, -b / (a.v * a.v)); }
inline Slope exp(const Slope& a) { const double e = std::exp(a.v); return chain(e, a, e); }
inline Slope log(const Slope& a) { return chain(std::log(a.v), a, 1.0 / a.v); }
inline Slope sqrt(const Slope& a) { const double r = std::sqrt(a.v); return chain(r, a, r > 0.0 ? 0.5 / r : 0.0); }
// x, which the number p alone moves, with this slope, for a model with slopes and for one without
template <class R> R moved(double x, Param p, double slope);
template <> inline double moved(double x, Param, double) { return x; }
template <> inline Slope moved(double x, Param p, double slope) { Slope r(x); r.d[p] = slope; return r; }

// e^(x − top): 1 for the likeliest way itself, 0 for one that has no chance.
inline double over_top(double x, double top) { return x == top ? 1.0 : x > NEG_INF ? std::exp(x - top) : 0.0; }
inline Slope over_top(const Slope& x, double top) { const double e = over_top(x.v, top); return chain(e, x, e); }
// log Σ e^x over the ways that have a chance at all.
template <class... X>
inline auto log_mix(const X&... x) {
    using std::log;
    const double top = std::max({value(x)...});
    return top + log((... + over_top(x, top)));
}

// log Σ e^x of the terms added.
struct LogSum {
    double top = NEG_INF, sum = 0.0;  // the sum over e^top, at least 1 once there is a term
    void add(double x) {
        if (x > top) sum = sum * std::exp(top - x) + 1.0, top = x;
        else if (x > top + std::log(0.25 * DBL_EPSILON)) sum += std::exp(x - top);  // a smaller one rounds away
    }
    double value() const { return top + std::log(sum); }
};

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
    if (!(mean > 0.0)) return k == 0.0 ? 0.0 : NEG_INF;
    if (k == 0.0) return extra > 0.0 ? -std::log1p(extra / mean) * mean * mean / extra : -mean;
    return transfer_rows::log_negbinom(k, mean, extra > 0.0 ? mean * mean / extra : INFINITY);
}
inline Slope log_count(double k, const Slope& mean, const Slope& extra) {
    const double m = mean.v;
    if (!(m > 0.0)) return Slope(k == 0.0 ? 0.0 : NEG_INF);
    const double v = extra.v / (m * m), by_v = nb_slope_variance(k, m, v);
    return chain(log_count(k, m, extra.v), mean, (k - m) / (m * (1.0 + v * m)) - 2.0 * v * by_v / m, extra, by_v / (m * m));
}

// The log mass of a count as the solve assigned it, of which `known` is the part that it measured. The solve assigns
// gDNA to an object as a share of its fragments, and no object holds a part of a fragment: a count of 0.4 is one
// fragment four times in ten and none otherwise. So a count between two whole numbers is either, as often as its mean
// requires.
template <class R>
inline R log_assigned(double k, double known, const R& mean, const R& extra) {
    const double low = std::floor(k), over = k - low;
    const R fewer = log_count(known * low, mean, extra);
    if (over == 0.0) return fewer;
    return log_mix(std::log1p(-over) + fewer, std::log(over) + log_count(known * (low + 1.0), mean, extra));
}

// ----------------------------------------------------------------
// The places
// ----------------------------------------------------------------

// One library's counts on its layout: the gDNA k and the uncaptured mean μ of each of the n objects (regions, then
// boundaries; μ = 0 where it has no opportunity), the weight that counts each fragment once, and what lies around each
// object. `in_full` is how far each count is taken in full, as the solve assigned it, whatever its error: at 0 its error
// counts whole, at 1 not at all, and between them that part of the error's square which is left.
struct Observed {
    int64_t n;
    Array k, mean, weight, around;  // around: K and M0, two an object
    Array known, known_around;      // the part of each count, and of K, that the solve measured
    double scatter;                 // of the background's own level from place to place, ψ
    double elsewhere;               // the chance that an object that can hold no target base is captured

    double own(int64_t i, double in_full) const { return taken(known[i], in_full); }
    double part(int64_t i, double in_full) const { return taken(known_around[i], in_full); }
    // m = 1/(1 + k·e²) of a count is measured, and 1/(1 + (1 − in_full)·k·e²) taken. An error past every scale leaves m = 0.
    static double taken(double m, double in_full) {
        if (in_full == 0.0) return m;
        return in_full == 1.0 ? 1.0 : m / (m + (1.0 - in_full) * (1.0 - m));
    }
};

// log P(K) and log P(k) of every object if it is uncaptured, two an object: no number of the model moves them.
inline Array uncaptured(const Layout& L, const Observed& o, double in_full, ThreadPool& pool) {
    Array bare = array_of(2 * o.n);
    over_objects(pool, L, [&](int64_t, int64_t first, int64_t past) {
        for (int64_t i = first; i < past; ++i) {
            const double part = o.part(i, in_full), K = part * o.around[2 * i], M0 = part * o.around[2 * i + 1];
            const double known = o.own(i, in_full), mu = known * o.mean[i];
            bare[2 * i] = M0 > 0.0 ? log_count(K, M0, o.scatter * M0 * M0) : 0.0;
            bare[2 * i + 1] = o.mean[i] > 0.0 ? log_assigned(o.k[i], known, mu, o.scatter * mu * mu) : 0.0;
        }
    });
    return bare;
}

// A count k known to a log error e weighs as the fragments that would leave the same relative error: 1/(1/k + e²) of
// them, a share 1/(1 + k·e²) of what it counts.
inline double measured(double k, double error) { return 1.0 / (1.0 + k * error * error); }

inline Observed observe(const Layout& L, const Overlaps& near, const double* k, const double* mean, const double* error,
                        const double* weight, double scatter, double elsewhere, ThreadPool& pool) {
    const int64_t n = L.n_regions + L.n_boundaries;
    Observed o{n, array_of(n), array_of(n), array_of(n), array_of(2 * n), array_of(n), array_of(n), scatter, elsewhere};
    const Array value = array_of(3 * n), out = array_of(3 * n);
    over_objects(pool, L, [&](int64_t, int64_t first, int64_t past) {
        for (int64_t i = first; i < past; ++i) {
            o.k[i] = k[i], o.mean[i] = mean[i], o.weight[i] = weight[i];
            const double e = k[i] > 0.0 ? error[i] : 0.0;
            value[3 * i] = weight[i] * k[i], value[3 * i + 1] = weight[i] * mean[i], value[3 * i + 2] = weight[i] * k[i] * e;
            o.known[i] = measured(k[i], e);
        }
    });
    near.around(value.get(), 3, out.get(), pool);
    over_objects(pool, L, [&](int64_t, int64_t first, int64_t past) {
        for (int64_t i = first; i < past; ++i) {
            const double K = out[3 * i], slip = out[3 * i + 2];
            o.around[2 * i] = K, o.around[2 * i + 1] = out[3 * i + 1];
            // the solve carries a level from one object to the next, so the errors around an object add as one
            o.known_around[i] = K > 0.0 ? measured(K, slip / K) : 1.0;
        }
    });
    return o;
}

// The gDNA fragments that are known to hold each object's target bases: its own count, and what the other objects put
// there.
inline std::vector<double> known_count(const Observed& o) {
    std::vector<double> n(static_cast<size_t>(o.n));
    for (int64_t i = 0; i < o.n; ++i) n[i] = o.known[i] * o.k[i] + o.known_around[i] * o.around[2 * i];
    return n;
}

// Every object's target share at a bait and what is expected of its surroundings at it, with the slopes in the bait.
// The bait is a share of the longest fragment.
struct AtBait {
    double bait = std::numeric_limits<double>::quiet_NaN();  // at none yet, and no bait equals it
    Array share, slope, around;                              // around: MT and its slope, two an object

    explicit AtBait(int64_t n) : share(array_of(n)), slope(array_of(n)), around(array_of(2 * n)) {}

    void move(const Layout& L, const Lengths& f, const Overlaps& near, const Observed& o, double to, ThreadPool& pool) {
        if (to == bait) return;
        bait = std::numeric_limits<double>::quiet_NaN();  // until all is there
        const double longest = static_cast<double>(f.W);
        // no bait is shorter than one base, though W·(1/W) can round to just under it
        target_shares(L, f, std::max(to * longest, 1.0), share.get(), slope.get(), pool);
        const Array value = array_of(2 * o.n);
        over_objects(pool, L, [&](int64_t, int64_t first, int64_t past) {
            for (int64_t i = first; i < past; ++i) {
                slope[i] *= longest;
                const double m = o.weight[i] * o.mean[i];
                value[2 * i] = m * share[i], value[2 * i + 1] = m * slope[i];
            }
        });
        near.around(value.get(), 2, around.get(), pool);
        bait = to;
    }
    // whether the object can hold a target base and has an opportunity to
    bool reads(const Observed& o, int64_t i) const { return share[i] > 0.0 && o.mean[i] > 0.0; }
};

// The model's numbers in the units it reads.
template <class R>
struct Levels {
    R X, per_X, nu, phi;     // per_X: 1/X
    R q, not_q, pi, not_pi;  // as logs
};
template <class R>
inline Levels<R> levels(const double* theta) {
    using std::exp;
    using std::log;
    const auto number = [&](Param p) { return moved<R>(theta[p], p, 1.0); };
    // where there is no chance its slope is no number, and nothing is to be made of it
    const auto chance = [](const R& x) { return value(x) > NEG_INF ? x : R(NEG_INF); };
    const R X = exp(number(LOG_X)), V = number(SPREAD), part = number(SHARED), q = number(Q), pi = number(LOG_PI);
    return {X, 1.0 / X, V * part, V * (1.0 - part), chance(log(q)), chance(log(1.0 - q)), pi, chance(log(1.0 - exp(pi)))};
}

// What the surroundings predict of an object before its own count is read.
template <class R>
struct Expected {
    R surroundings;                                    // log P(K)
    // the ways the object's gDNA came about, uncaptured, captured as what surrounds it is and captured by itself: each
    // one's log chance given K, and with log P(k | it) once `update` has added its own count
    R bare, with, alone;
    R mean_with, extra_with, mean_alone, extra_alone;  // the count expected captured, and the variance of that mean

    // `part` and `known`: how much of K, and of the object's own count, the solve measured; around and share: MT and T,
    // what the uncaptured gDNA around and in the object's own fragments fills of a bait
    Expected(const Levels<R>& v, const Observed& o, const Array& uncaptured, int64_t i, double part, double known,
             const R& around, const R& share)
        : surroundings(0.0), bare(v.not_pi), with(NEG_INF), alone(v.pi) {
        using std::sqrt;
        const double K = part * o.around[2 * i], M0 = part * o.around[2 * i + 1], mu = known * o.mean[i];
        R level = v.X, spread = v.nu;  // of what surrounds the object, given K
        if (M0 > 0.0) {
            const double extra = o.scatter * M0 * M0, log_around = uncaptured[2 * i];
            const R MT = part * around, add = v.X * MT, L = M0 + add;
            const R captured = log_count(K, L, extra + v.nu * add * add);
            surroundings = log_mix(log_around + v.not_pi, v.pi + captured);
            bare = v.not_pi + log_mix(v.q + (log_around - surroundings), v.not_q);
            with = v.q + v.pi + captured - surroundings, alone = v.not_q + v.pi;
            // K counts at the share of its scatter that is counting: more fragments do not average the rest away
            const R counting = v.nu * (L / (extra + L));
            const R r = v.per_X + counting * MT, b = (1.0 + K * counting) * MT - M0 * r;
            const R root = sqrt(b * b + M0 * (4.0 * r * MT));
            level = value(b) > 0.0 ? (b + root) / (2.0 * r * MT) : 2.0 * M0 / (root - b);
            if (K > 0.0) {  // without a fragment there is no information on the spread
                const R s = level * MT / (M0 + level * MT);
                spread = v.nu / (1.0 + K * counting * s * s);
            }
        }
        const double extra = o.scatter * mu * mu;
        const R more = mu * (level * share), itself = mu * (v.X * share);
        mean_with = mu + more, extra_with = extra + (spread + v.phi) * more * more;
        mean_alone = mu + itself, extra_alone = extra + itself * itself;
    }

    void update(double k, double known, double if_uncaptured) {
        bare = if_uncaptured + bare;
        with = with + log_assigned(k, known, mean_with, extra_with), alone = alone + log_assigned(k, known, mean_alone, extra_alone);
    }
};

// Σ weight·(log P(K) + log P(k | K)), every object together with what surrounds it.
template <class R>
inline R pair_loglik(const Layout& L, const Observed& o, const Array& bare, const AtBait& at, const double* theta,
                     double in_full, ThreadPool& pool) {
    const Levels<R> v = levels<R>(theta);
    std::vector<R> part(static_cast<size_t>(object_runs(L)), R(0.0));  // summed in order
    over_objects(pool, L, [&](int64_t run, int64_t first, int64_t past) {
        R sum(0.0);
        for (int64_t i = first; i < past; ++i) {
            if (!(o.weight[i] > 0.0) || !at.reads(o, i)) continue;
            const double known = o.own(i, in_full);
            Expected<R> e(v, o, bare, i, o.part(i, in_full), known, moved<R>(at.around[2 * i], BAIT, at.around[2 * i + 1]),
                          moved<R>(at.share[i], BAIT, at.slope[i]));
            e.update(o.k[i], known, bare[2 * i + 1]);
            sum = sum + o.weight[i] * (e.surroundings + log_mix(e.bare, e.with, e.alone));
        }
        part[static_cast<size_t>(run)] = sum;
    });
    R sum(0.0);
    for (const R& s : part) sum = sum + s;
    return sum;
}

// The posterior of every object, given what surrounds it and its own count: the chance that it is captured as what
// surrounds it is, and that it is captured by itself, each with the Gamma (shape, rate) of its efficiency. Two an
// object, one row after the other. A probe may lie where no target is annotated, so an object that can hold no target
// base may be captured too, by itself: it has nothing around it, how much of a bait its fragments fill is not known
// (T = 1), and how often the target's places are captured carries no information on it. Chances of 0 where no gDNA is
// expected. Without a shape the chances alone are given.
inline void posterior(const Layout& L, const Observed& o, const Array& bare, const AtBait& at,
                      const double* theta, double in_full, double* chance, double* shape, double* rate, ThreadPool& pool) {
    const Levels<double> v = levels<double>(theta);
    Levels<double> off = v;
    off.pi = std::log(o.elsewhere), off.not_pi = std::log1p(-o.elsewhere);
    const int64_t n = o.n;
    over_objects(pool, L, [&](int64_t, int64_t first, int64_t past) {
        for (int64_t i = first; i < past; ++i) {
            chance[i] = chance[n + i] = 0.0;
            if (shape != nullptr) shape[i] = shape[n + i] = rate[i] = rate[n + i] = 1.0;
            if (!(o.mean[i] > 0.0)) continue;
            const bool on = at.share[i] > 0.0;
            const double known = o.own(i, in_full);
            Expected<double> e(on ? v : off, o, bare, i, o.part(i, in_full), known, at.around[2 * i], on ? at.share[i] : 1.0);
            e.update(o.k[i], known, bare[2 * i + 1]);
            const double all = log_mix(e.bare, e.with, e.alone);
            chance[i] = std::exp(e.with - all), chance[n + i] = std::exp(e.alone - all);
            if (shape == nullptr || !(known > 0.0)) continue;
            if (e.extra_with > 0.0) {
                const double by_with = e.mean_with / e.extra_with;
                shape[i] = e.mean_with * by_with + known * o.k[i];
                rate[i] = (by_with + 1.0) * known * o.mean[i];
            } else {
                shape[i] = e.mean_with / (known * o.mean[i]);
                rate[i] = 1.0;
            }
            if (e.extra_alone > 0.0) {
                const double by_alone = e.mean_alone / e.extra_alone;
                shape[n + i] = e.mean_alone * by_alone + known * o.k[i];
                rate[n + i] = (by_alone + 1.0) * known * o.mean[i];
            } else {
                shape[n + i] = e.mean_alone / (known * o.mean[i]);
                rate[n + i] = 1.0;
            }
        }
    });
}

// ----------------------------------------------------------------
// Whether the exons' objects are captured, inferred jointly
// ----------------------------------------------------------------

// How far apart the terms of a sum over counts are taken, `room` counts from the nearest one at which a factor of them
// begins or ends. A factor is about √room wide there, and the trapezoid takes what lies between two terms.
inline int64_t count_step(int64_t room) {
    return room < 8 ? 1 : static_cast<int64_t>(std::sqrt(0.5 * static_cast<double>(room)));
}
// How wide the term between two steps is, in halves.
inline int64_t halves(int64_t before, int64_t next) { return std::max<int64_t>(before, 1) + std::max<int64_t>(next, 1); }

// log Γ(i + a + b) of the whole numbers i up to `most`, looked up as far as there is room: few objects hold more
// fragments.
class LogGammas {
public:
    LogGammas(double a, double b, int64_t most) : a_(a), b_(b), at_(static_cast<size_t>(std::min(most + 1, ROOM))) {
        for (size_t i = 0; i < at_.size(); ++i) at_[i] = log_gamma(static_cast<double>(i) + a_ + b_);
    }
    double operator()(int64_t i) const {
        const size_t at = static_cast<size_t>(i);
        return at < at_.size() ? at_[at] : log_gamma(static_cast<double>(i) + a_ + b_);
    }

private:
    static constexpr int64_t ROOM = 1 << 16;  // half a megabyte
    double a_, b_;
    std::vector<double> at_;
};
// What every sum over an object's fragments looks up, none of which holds more than `most`: log i!, and log(i/2) of the
// halves that a term is wide.
struct Logs {
    LogGammas factorial;
    std::vector<double> half;
    explicit Logs(int64_t most) : factorial(1.0, 0.0, most), half(static_cast<size_t>(2 * count_step(most) + 1)) {
        for (size_t i = 0; i < half.size(); ++i) half[i] = std::log(0.5 * static_cast<double>(i));
    }
};

// How an object's RNA lies on the two strand columns, any number of it as likely as another: z fragments on the other
// column, which it reaches only by the strand channel's error, and w on its own. That error differs from place to
// place, a Beta of mean κ and standard deviation σ. Under κ < 0 both strands' RNA may lie there, and one split is as
// likely as another.
class RnaColumns {
public:
    RnaColumns(double kappa, double sigma, int64_t most, const Logs& logs)
        : logs(logs), both_strands(kappa < 0.0), beta_(!both_strands && sigma > 0.0),
          size_(beta_ ? kappa * (1.0 - kappa) / (sigma * sigma) - 1.0 : 1.0), a_(kappa * size_), b_((1.0 - kappa) * size_),
          other_(a_, 0.0, beta_ ? most : -1), own_(b_, 0.0, beta_ ? most : -1), all_(a_, b_, beta_ ? most : -1) {
        if (beta_) whole_ = log_gamma(size_) - log_gamma(a_) - log_gamma(b_);
        else if (!both_strands) log_kappa_ = std::log(kappa), log_rest_ = std::log1p(-kappa);
    }
    // The log chance of (z, w) of one strand's RNA among their sum r is of_all(r) + of_each(z, w).
    double of_all(int64_t r) const { return logs.factorial(r) + (beta_ ? whole_ - all_(r) : 0.0); }
    double of_each(int64_t z, int64_t w) const {
        const double lie = beta_ ? other_(z) + own_(w)
                                 : (z > 0 ? static_cast<double>(z) * log_kappa_ : 0.0) + static_cast<double>(w) * log_rest_;
        return lie - logs.factorial(z) - logs.factorial(w);
    }

    const Logs& logs;
    const bool both_strands;

private:
    bool beta_;
    double size_, a_, b_, log_kappa_ = 0.0, log_rest_ = 0.0, whole_ = 0.0;
    LogGammas other_, own_, all_;
};

// log P(own, other | G of the fragments are gDNA, which lies on either column alike, and the rest are RNA), where that
// is RNA of one strand and where it is RNA of both. The two sums share their terms' places, and each stops by itself.
struct Columns { LogSum one, both; };
inline Columns log_columns(int64_t own, int64_t other, int64_t G, const RnaColumns& rna, bool need_one, bool need_both) {
    const Logs& logs = rna.logs;
    const int64_t low = std::max<int64_t>(G - own, 0), high = std::min(G, other);  // of the gDNA on the other column
    const double all = logs.factorial(G) - static_cast<double>(G) * std::log(2.0);
    const double rest = need_one ? rna.of_all(own + other - G) : 0.0;
    Columns sum;
    const auto step = [&](int64_t x, int64_t left) {
        return std::min(count_step(std::min(std::min(x, G - x), std::min(other - x, own - G + x))), left);
    };
    const auto add = [&](int64_t x, int64_t wide, bool& one, bool& both) {
        const double split = all - logs.factorial(x) - logs.factorial(G - x), width = logs.half[static_cast<size_t>(wide)];
        if (one) sum.one.add(split + rest + rna.of_each(other - x, own - G + x) + width);
        if (both) sum.both.add(split + width);
        // the RNA's part is a chance, so where the split alone is lost beside a sum, so is all beyond it
        const double lost = std::log(DBL_EPSILON);
        one = one && !(split < sum.one.top + lost), both = both && !(split < sum.both.top + lost);
    };
    // from the even split either way
    const int64_t even = std::min(std::max(G / 2, low), high);
    const int64_t up = step(even, high - even), down = step(even, even - low);
    bool one = need_one, both = need_both;
    add(even, halves(up, down), one, both);
    for (const int64_t way : {1, -1}) {
        int64_t x = even, before = way > 0 ? up : down;
        for (one = need_one, both = need_both; before > 0 && (one || both);) {
            x += way * before;
            const int64_t next = step(x, way > 0 ? high - x : x - low);
            add(x, halves(before, next), one, both);
            before = next;
        }
    }
    return sum;
}

// A law of an object's gDNA count: its mean, and the variance of that mean from place to place.
struct CountLaw {
    double mean, extra;
};
// The evidence of an object's strands if its gDNA follows a law: the log chance of its two columns, how many of its
// fragments are gDNA, on average, and the standard error of that number's log.
struct StrandEvidence {
    double columns, gdna, error;
};
typedef std::array<StrandEvidence, 2> StrandEvidencePair;

// The strands of a library's objects: the fragments `n` of each, those of them on the `other` column, and the strand
// error `kappa`, whose own value at one place has the standard deviation `sigma`. Unannotated RNA of the other strand
// may lie on a `share` of the objects whose strands distinguish gDNA from RNA (kappa >= 0): there any split of the RNA
// is as likely as another. Only objects that can hold a target base are read.
class Strands {
public:
    Strands(const Observed& o, const AtBait& at, const double* n, const double* other, const double* kappa, double sigma,
            double share)
        : n_(n), other_(other), kappa_(kappa), share_(share), most_(most(o, at, n)), logs_(most_) {
        for (int64_t i = 0; i < o.n; ++i)
            if (at.reads(o, i)) rna_.try_emplace(kappa[i], kappa[i], sigma, most_, logs_);
    }

    // The evidence of object i's strands, if its gDNA follows the one law and if it follows the other.
    StrandEvidencePair evidence(int64_t i, const std::array<CountLaw, 2>& laws) const {
        const RnaColumns& rna = rna_.at(kappa_[i]);
        const int64_t n = static_cast<int64_t>(n_[i]), other = static_cast<int64_t>(other_[i]), own = n - other;
        if (n == 0) return {{{log_count(0.0, laws[0].mean, laws[0].extra), 0.0, 0.0},
                             {log_count(0.0, laws[1].mean, laws[1].extra), 0.0, 0.0}}};
        const double one = std::log1p(-share_), two = std::log(share_), lost = std::log(DBL_EPSILON);
        std::array<LogSum, 2> chance, gdna, square;
        int64_t G = 0, before = 1;
        for (bool over = false; !over;) {
            const int64_t room = std::min(std::min(G, n - G), std::min(std::abs(G - own), std::abs(G - other)));
            const int64_t next = std::min(count_step(room), n - G);
            const Columns seen = log_columns(own, other, G, rna, !rna.both_strands, rna.both_strands || share_ > 0.0);
            double columns = rna.both_strands ? seen.both.value() : seen.one.value();
            if (!rna.both_strands && share_ > 0.0) {
                LogSum either;
                either.add(one + columns), either.add(two + (seen.both.value() - std::log(static_cast<double>(n - G) + 1.0)));
                columns = either.value();
            }
            const double g = static_cast<double>(G), width = logs_.half[static_cast<size_t>(halves(before, next))];
            // the columns' chance may rise again after a dip, but it is a chance, and a count's law has one peak: where
            // both laws alone are lost beside the largest term so far, so is all beyond
            over = true;
            for (size_t l = 0; l < 2; ++l) {
                const double alone = width + log_count(g, laws[l].mean, laws[l].extra), term = columns + alone;
                chance[l].add(term), gdna[l].add(term + std::log(g)), square[l].add(term + 2.0 * std::log(g));
                over = over && alone < chance[l].top + lost;
            }
            over = over || next == 0;
            G += next, before = next;
        }
        StrandEvidencePair evidence;
        const double max_spread = std::log(std::numeric_limits<double>::max()) - 1.0;
        for (size_t l = 0; l < 2; ++l) {
            const double all = chance[l].value();
            if (!(gdna[l].sum > 0.0) || !std::isfinite(all)) {
                evidence[l] = {all, 0.0, 0.0};
                continue;
            }
            const double mean = gdna[l].value() - all;
            const double expected = std::exp(mean);
            if (!(expected > 0.0) || !std::isfinite(expected)) {
                evidence[l] = {all, 0.0, 0.0};
                continue;
            }
            const double spread = square[l].value() - all - 2.0 * mean;
            const double error = (std::isfinite(spread) && spread > 0.0)
                                     ? std::sqrt(std::expm1(std::min(spread, max_spread)))
                                     : 0.0;
            evidence[l] = {all, expected, error};
        }
        return evidence;
    }

private:
    static int64_t most(const Observed& o, const AtBait& at, const double* n) {
        double held = 0.0;
        for (int64_t i = 0; i < o.n; ++i)
            if (at.reads(o, i)) held = std::max(held, n[i]);
        return static_cast<int64_t>(held);
    }

    const double *n_, *other_, *kappa_;
    double share_;
    int64_t most_;  // the fragments of the deepest object read
    Logs logs_;
    std::map<double, RnaColumns> rna_;  // by the strand error
};

// The evidence of each object that can hold a target base for its own capture, in nats (`log_odds`: how much likelier
// its fragments are if it is captured than if it is not), by the count assigned to it or by its strands, whichever
// supports capture more. The solve presumes most exons to be uncaptured, so under much RNA it assigns little gDNA
// whatever lies there. Such a count reflects the solve's prior and is not evidence against capture, unless the strands
// support it. The evidence of the strands by themselves (`by_strands`) comes beside it, for the solve also assigns RNA
// to gDNA, and with it the gDNA that they leave the object if it is captured, and the standard error of its log.
inline void own_evidence(const Layout& L, const Observed& o, const AtBait& at, const double* theta, const Strands& strands,
                         double* log_odds, double* by_strands, double* gdna, double* error, ThreadPool& pool) {
    const Levels<double> v = levels<double>(theta);
    over_objects(pool, L, [&](int64_t, int64_t first, int64_t past) {
        for (int64_t i = first; i < past; ++i) {
            log_odds[i] = by_strands[i] = gdna[i] = error[i] = 0.0;
            if (!at.reads(o, i)) continue;
            const double mu = o.mean[i], add = v.X * at.share[i] * mu, extra = o.scatter * mu * mu;
            const CountLaw bare{mu, extra}, captured{mu + add, extra + (v.nu + v.phi) * add * add};
            const auto [without, with] = strands.evidence(i, {bare, captured});
            by_strands[i] = with.columns - without.columns, gdna[i] = with.gdna, error[i] = with.error;
            const double by_count = log_assigned(o.k[i], 1.0, captured.mean, captured.extra) - log_assigned(o.k[i], 1.0, mu, extra);
            log_odds[i] = std::max(by_count, by_strands[i]);
        }
    });
}

// What `posterior` gives for each object that can hold a target base, with its strands in place of the count assigned
// to it and given that it is captured: the chances of the two ways, and the Gamma (shape, rate) of its efficiency in
// either.
inline void posterior_by_strands(const Layout& L, const Observed& o, const Array& bare, const AtBait& at, const double* theta,
                                 const Strands& strands, double* chance, double* shape, double* rate, ThreadPool& pool) {
    const Levels<double> v = levels<double>(theta);
    const int64_t n = o.n;
    over_objects(pool, L, [&](int64_t, int64_t first, int64_t past) {
        for (int64_t i = first; i < past; ++i) {
            chance[i] = 0.0, chance[n + i] = shape[i] = shape[n + i] = rate[i] = rate[n + i] = 1.0;
            if (!at.reads(o, i)) continue;
            // its strands are all that is known of its own gDNA, so its mean counts in full
            const Expected<double> e(v, o, bare, i, o.part(i, 0.0), 1.0, at.around[2 * i], at.share[i]);
            const std::array<CountLaw, 2> laws{{{e.mean_with, e.extra_with}, {e.mean_alone, e.extra_alone}}};
            const StrandEvidencePair evidence = strands.evidence(i, laws);
            const double odds = e.with + evidence[0].columns - e.alone - evidence[1].columns;
            chance[i] = 1.0 / (1.0 + std::exp(-odds)), chance[n + i] = 1.0 / (1.0 + std::exp(odds));
            for (int64_t way = 0; way < 2; ++way) {
                const auto [mean, extra] = laws[static_cast<size_t>(way)];
                if (extra > 0.0) {
                    shape[way * n + i] = mean * (mean / extra) + evidence[static_cast<size_t>(way)].gdna;
                    rate[way * n + i] = (mean / extra + 1.0) * o.mean[i];
                } else {
                    shape[way * n + i] = mean / o.mean[i];
                    rate[way * n + i] = 1.0;
                }
            }
        }
    });
}

// Σ term(i) over n numbers i from `first` on, as numpy sums: by halves, down to 128 terms in eight sums side by side, so
// that little is lost in rounding.
template <class Term>
double sum_by_halves(const Term& term, int64_t first, int64_t n) {
    if (n > 128) {
        const int64_t half = n / 16 * 8;
        return sum_by_halves(term, first, half) + sum_by_halves(term, first + half, n - half);
    }
    double side[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int64_t i = first;
    for (; i + 8 <= first + n; i += 8)
        for (int q = 0; q < 8; ++q) side[q] += term(i + q);
    double sum = ((side[0] + side[1]) + (side[2] + side[3])) + ((side[4] + side[5]) + (side[6] + side[7]));
    for (; i < first + n; ++i) sum += term(i);
    return sum;
}
// The same on every thread of the pool, each with a part of the halves: the same bits.
template <class Term>
double sum_by_halves(ThreadPool& pool, const Term& term, int64_t n) {
    constexpr int LEVELS = 7;                                                   // 128 parts: a unit of work
    if (n < (int64_t{1} << LEVELS) * CHUNK) return sum_by_halves(term, 0, n);  // too few to share
    std::vector<double> part(size_t{1} << LEVELS);
    over_chunks(pool, static_cast<int64_t>(part.size()), [&](int64_t p) {
        int64_t first = 0, m = n;
        for (int level = LEVELS; level-- > 0;) {
            const int64_t half = m / 16 * 8;
            if ((p >> level & 1) != 0) first += half, m -= half;
            else m = half;
        }
        part[static_cast<size_t>(p)] = sum_by_halves(term, first, m);
    });
    for (size_t left = part.size(); left > 1; left /= 2)
        for (size_t p = 0; p < left / 2; ++p) part[p] = part[2 * p] + part[2 * p + 1];
    return part[0];
}

// The likeliest share of a set of objects that follow the second of two laws, under which each is likelier than under
// the first by `log_odds` nats. Each counts as far as its `weight`, and besides them one object certain to follow each
// law (Laplace's rule). The likelihood's slope falls from +∞ to −∞ as the share grows from 0 to 1, and bisection ends
// at the two floats beside its root.
inline double likeliest_share(const double* log_odds, const double* weight, int64_t n, ThreadPool& pool) {
    std::vector<double> less(static_cast<size_t>(n));  // the less likely law's likelihood, over the other's
    over_chunks(pool, (n + CHUNK - 1) / CHUNK, [&](int64_t c) {
        for (int64_t i = c * CHUNK; i < std::min(n, (c + 1) * CHUNK); ++i) less[i] = std::exp(-std::abs(log_odds[i]));
    });
    const auto slope = [&](double share) {
        const double rest = 1.0 - share;
        return sum_by_halves(pool, [&](int64_t i) {
            if (i >= n) return i == n ? 1.0 / share : -1.0 / rest;  // the two that are certain
            const double e = less[static_cast<size_t>(i)];
            if (e == 1.0) return 0.0;
            return weight[i] * (log_odds[i] > 0.0 ? (1.0 - e) / (rest * e + share) : (e - 1.0) / (rest + share * e));
        }, n + 2);
    };
    double low = 0.0, high = 1.0, mid;
    while (mid = 0.5 * (low + high), low < mid && mid < high) (slope(mid) > 0.0 ? low : high) = mid;
    return mid;
}

// The chance that each object is captured, inferred jointly from the evidence of every one's own fragments (`log_odds`,
// in nats). A link joins the objects `first` and `second`: with the chance `agree` they are captured alike, one draw at
// `share`, and otherwise each is drawn by itself. A link that would close a loop is left out, the later ones first, so
// the evidence of one object reaches another once, and the chances are exact.
inline std::vector<double> chance_together(const double* log_odds, int64_t n, double share, const int64_t* first,
                                           const int64_t* second, const double* agree, int64_t n_links, ThreadPool& pool) {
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
    // one tree after another and every object after the one it hangs from; whole trees, about CHUNK objects, are a
    // thread's unit of work
    std::vector<int64_t> order, from(n, -1), by(n, -1), trees(1, 0);
    order.reserve(n);
    for (int64_t root = 0; root < n; ++root) {
        if (from[root] >= 0) continue;
        if (static_cast<int64_t>(order.size()) >= trees.back() + CHUNK) trees.push_back(order.size());
        from[root] = root, order.push_back(root);
        for (size_t next = order.size() - 1; next < order.size(); ++next)
            for (int64_t j = begin[order[next]]; j < begin[order[next] + 1]; ++j) {
                const int64_t l = joins[j], to = first[l] == order[next] ? second[l] : first[l];
                if (from[to] < 0) from[to] = order[next], by[to] = l, order.push_back(to);
            }
    }
    trees.push_back(order.size());
    // the message along link l, in nats: the evidence at this end from the neighbour's log odds, which leave out the
    // message from here
    auto message = [&](int64_t l, double odds) {
        const double apart = std::log1p(-agree[l]), less = std::log1p(std::exp(-std::abs(odds)));
        // log( agree·P/prior + 1 − agree ), P the chance whose log odds are x
        auto state = [&](double x, double prior) {
            LogSum sum;
            sum.add(apart);
            sum.add(std::log(agree[l] / prior) - std::max(-x, 0.0) - less);
            return sum.value();
        };
        return state(odds, share) - state(-odds, 1.0 - share);
    };
    std::vector<double> odds(log_odds, log_odds + n), up(n, 0.0);
    for (double& x : odds) x += std::log(share) - std::log1p(-share);  // and the prior odds
    over_chunks(pool, static_cast<int64_t>(trees.size()) - 1, [&](int64_t c) {
        const int64_t first_in = trees[c], past = trees[c + 1];
        for (int64_t j = past; j-- > first_in;)
            if (const int64_t i = order[j]; by[i] >= 0) up[i] = message(by[i], odds[i]), odds[from[i]] += up[i];
        for (int64_t j = first_in; j < past; ++j)
            if (const int64_t i = order[j]; by[i] >= 0) odds[i] += message(by[i], odds[from[i]] - up[i]);
        for (int64_t j = first_in; j < past; ++j) odds[order[j]] = 1.0 / (1.0 + std::exp(-odds[order[j]]));
    });
    return odds;
}

}  // namespace rigel::places
