// capture_law.cpp — the capture reader's two-regime law over its training rows (`capture_efficiency`): the
// background's negative binomial at each row and its weighted profile likelihood, each row's log likelihood under the
// captured mixture and its posterior over the levels, the captured regime's share, and the levels' captured mass.
//
// A row is one (count k, opportunity S) pair, and `lgk1` is its log Γ(k + 1), which the caller forms once per set of
// rows. Every row is its own, so the rows split into fixed chunks and each thread takes a contiguous range of them;
// every sum over rows adds the chunks' partial sums in chunk order, so each result is the same bits on any number of
// threads.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/pair.h>

#include "ndarray_util.h"
#include "thread_pool.h"
#include "transfer_rows.h"

namespace nb = nanobind;

namespace {

using Vec = rigel::Array1<double>;
using OutMat = nb::ndarray<double, nb::ndim<2>, nb::c_contig, nb::device::cpu>;
using InMat = nb::ndarray<const double, nb::ndim<2>, nb::c_contig, nb::device::cpu>;

// Rows per chunk: a chunk's partial sum is formed in row order and the chunks' in chunk order, whatever the threads.
constexpr size_t kChunkRows = 1024;
// The least work a thread is started for, in row-level cells (a row of the captured table is one cell per level): a
// thread costs about ten microseconds to start and join, a cell a few nanoseconds. A resource choice.
constexpr size_t kMinCellsPerThread = 4096;

constexpr double kTiny = std::numeric_limits<double>::min();
// Past this size a difference of two log-gammas has lost every digit (1 / √ε); the Stirling difference keeps them.
const double kLogGammaSizeLimit = 1.0 / std::sqrt(std::numeric_limits<double>::epsilon());

size_t n_chunks(size_t n) { return (n + kChunkRows - 1) / kChunkRows; }

// A pool for `rows` rows of `cells` cells each, on at most n_threads threads (0: every core).
int pool_size(int n_threads, size_t rows, size_t cells) {
    const size_t by_work = std::max<size_t>(rows * cells / kMinCellsPerThread, 1);
    const size_t budget = static_cast<size_t>(rigel::thread_budget(n_threads));
    return static_cast<int>(std::min({budget, by_work, std::max<size_t>(n_chunks(rows), 1)}));
}

// fn(chunk, first row, end row) for every chunk of n rows, each thread taking a contiguous range of chunks.
template <typename Fn>
void over_chunks(rigel::ThreadPool& pool, size_t n, Fn&& fn) {
    const size_t chunks = n_chunks(n), threads = static_cast<size_t>(pool.n_threads());
    pool.run_parallel([&](int t) {
        const size_t tt = static_cast<size_t>(t);
        for (size_t c = chunks * tt / threads, end = chunks * (tt + 1) / threads; c < end; ++c)
            fn(c, c * kChunkRows, std::min(n, (c + 1) * kChunkRows));
    });
}

void check_rows(size_t n, const Vec& v, const char* who, const char* name) {
    if (v.shape(0) != n) throw std::invalid_argument(std::string(who) + ": " + name + " is not aligned with the rows");
}

// log Γ(k + size) − log Γ(size) − log Γ(k + 1) at k > 0, from lgk1 = log Γ(k + 1) and lg_size = log Γ(size); past
// kLogGammaSizeLimit by the Stirling difference, inside its domain k <= 0.1 · size.
inline double negbin_coeff(double k, double size, double lgk1, double lg_size, double log_size) {
    if (size <= kLogGammaSizeLimit || k > 0.1 * size) return std::lgamma(k + size) - lg_size - lgk1;
    return transfer_rows::lgamma_diff_shifted(size, k) + k * log_size - lgk1;
}

// The scalars of a negative binomial of one size: its log Γ, its log, and the Poisson at an infinite size.
struct Size {
    double size, lg, log;
    bool poisson;
    explicit Size(double s)
        : size(s), lg(std::isfinite(s) ? std::lgamma(s) : 0.0), log(std::isfinite(s) ? std::log(s) : 0.0),
          poisson(!std::isfinite(s)) {}
};

// log P(X = k) for X ~ NegBinom(mean lam, size) at real k >= 0, lam already floored; the Poisson at an infinite size.
inline double log_negbin(double k, double lgk1, double lam, const Size& s) {
    if (s.poisson) return (k > 0.0 ? k * std::log(lam) : 0.0) - lam - lgk1;
    const double shrink = std::log1p(lam / s.size);
    double out = (k > 0.0 ? negbin_coeff(k, s.size, lgk1, s.lg, s.log) : 0.0) - s.size * shrink;
    if (k > 0.0) out += k * (std::log(lam) - s.log - shrink);
    return out;
}

void check_size(double size, const char* who) {
    if (!(size > 0.0)) throw std::invalid_argument(std::string(who) + ": size must be positive (inf: the Poisson)");
}

// Each row's log NegBinom(k; rate · S, size), its mean floored at rate_floor.
nb::object negbin_rows(Vec k, Vec S, Vec lgk1, double rate, double size, double rate_floor, int n_threads) {
    const char* who = "negbin_rows";
    const size_t n = k.shape(0);
    check_rows(n, S, who, "S");
    check_rows(n, lgk1, who, "lgk1");
    check_size(size, who);
    const double *pk = k.data(), *pS = S.data(), *pl = lgk1.data();
    std::vector<double> out(n);
    {
        nb::gil_scoped_release release;
        const Size s(size);
        rigel::ThreadPool pool(pool_size(n_threads, n, 1));
        over_chunks(pool, n, [&](size_t, size_t first, size_t end) {
            for (size_t i = first; i < end; ++i)
                out[i] = log_negbin(pk[i], pl[i], std::max(rate * pS[i], rate_floor), s);
        });
    }
    return rigel::vec_to_ndarray(std::move(out));
}

// The background's weighted log-likelihood Σ w log NegBinom(k; rate · S, 1 / phi) at the rate that maximises it at
// that dispersion, and that rate: (ll, rate). At phi <= 0 the rate is the pooled wk / wS and the law the Poisson.
// Otherwise the rate is the root of the score in its log, from the pooled rate. The score falls as the rate rises, so
// the root is bracketed by the score's sign: until both sides are known a Newton step is held to a reach that doubles
// from one unit, and after that a step that would leave the bracket bisects it. It stops after newton_steps steps or
// once a step is below newton_tol.
std::pair<double, double> negbin_profile(Vec k, Vec S, Vec w, Vec lgk1, double wk, double wS, double phi,
                                         double rate_floor, int newton_steps, double newton_tol, int n_threads) {
    const char* who = "negbin_profile";
    const size_t n = k.shape(0);
    check_rows(n, S, who, "S");
    check_rows(n, w, who, "w");
    check_rows(n, lgk1, who, "lgk1");
    const double *pk = k.data(), *pS = S.data(), *pw = w.data(), *pl = lgk1.data();
    nb::gil_scoped_release release;
    const size_t chunks = n_chunks(n);
    rigel::ThreadPool pool(pool_size(n_threads, n, 1));
    // the counted rows' and the empty rows' parts of a sum, kept apart as the score adds them
    struct Pair {
        double counted = 0.0, empty = 0.0;
    };
    std::vector<Pair> part_a(chunks), part_b(chunks);
    const double pooled = wk / wS;
    if (phi <= 0.0) {
        const double r = pooled;
        over_chunks(pool, n, [&](size_t c, size_t first, size_t end) {
            Pair ll;
            for (size_t i = first; i < end; ++i) {
                const double lam = std::max(r * pS[i], rate_floor);
                if (pk[i] > 0.0) ll.counted += pw[i] * (pk[i] * std::log(lam) - lam - pl[i]);
                else ll.empty += pw[i] * lam;
            }
            part_a[c] = ll;
        });
        Pair ll;
        for (const Pair& p : part_a) ll.counted += p.counted, ll.empty += p.empty;
        return {0.0 - ll.empty + ll.counted, r};
    }
    const double s = 1.0 / phi;
    double log_rate = std::log(std::max(pooled, kTiny));
    const double kInf = std::numeric_limits<double>::infinity();
    double below = -kInf, above = kInf, reach = 1.0;  // the bracket on the root, and the reach before it closes
    for (int step = 0; step < newton_steps; ++step) {
        const double r = std::exp(log_rate);
        over_chunks(pool, n, [&](size_t c, size_t first, size_t end) {
            Pair g1, g2;  // Σ term and Σ term / (s + mean), the counted rows' and the empty rows'
            for (size_t i = first; i < end; ++i) {
                const double mean = pS[i] * r, inv = 1.0 / (s + mean);
                if (pk[i] > 0.0) {
                    const double term = pw[i] * (pk[i] + s) * (mean * inv);
                    g1.counted += term, g2.counted += term * inv;
                } else {
                    const double term = pw[i] * (s * mean * inv);
                    g1.empty += term, g2.empty += term * inv;
                }
            }
            part_a[c] = g1, part_b[c] = g2;
        });
        Pair t1, t2;
        for (size_t c = 0; c < chunks; ++c) {
            t1.counted += part_a[c].counted, t1.empty += part_a[c].empty;
            t2.counted += part_b[c].counted, t2.empty += part_b[c].empty;
        }
        const double g1 = wk - t1.counted - t1.empty, g2 = 0.0 - s * t2.counted - s * t2.empty;
        if (!(std::isfinite(g1) && std::isfinite(g2) && g2 < 0.0)) break;
        if (g1 > 0.0) below = log_rate;
        else above = log_rate;
        double next = log_rate - g1 / g2;
        if (std::isfinite(below) && std::isfinite(above)) {
            if (!(next > below && next < above)) next = 0.5 * (below + above);
        } else {
            next = log_rate - std::max(-reach, std::min(reach, g1 / g2));
            reach *= 2.0;
        }
        const double move = next - log_rate;
        log_rate = next;
        if (std::abs(move) <= newton_tol) break;
    }
    const double r = std::exp(log_rate);
    const Size sz(s);
    over_chunks(pool, n, [&](size_t c, size_t first, size_t end) {
        Pair ll;
        for (size_t i = first; i < end; ++i) {
            const double lam = std::max(r * pS[i], rate_floor);
            if (pk[i] > 0.0) ll.counted += pw[i] * log_negbin(pk[i], pl[i], lam, sz);
            else ll.empty += pw[i] * (-s * std::log1p(lam / s));
        }
        part_a[c] = ll;
    });
    Pair ll;
    for (const Pair& p : part_a) ll.counted += p.counted, ll.empty += p.empty;
    return {0.0 + ll.empty + ll.counted, r};
}

// Each row's log likelihood at each captured level, NegBinom(mean S · rate_j, shape) (the Gamma kernel of that shape
// about the level), plus the level's log weight; its log-sum-exp is the row's log b (returned) and the normalised
// exponentials its posterior over the levels (written into post).
nb::object captured_rows(Vec k, Vec S, Vec lgk1, Vec rates, double shape, Vec log_mix, double rate_floor, OutMat post,
                         int n_threads) {
    const char* who = "captured_rows";
    const size_t n = k.shape(0), m = rates.shape(0);
    check_rows(n, S, who, "S");
    check_rows(n, lgk1, who, "lgk1");
    if (m < 1 || log_mix.shape(0) != m) throw std::invalid_argument("captured_rows: one log weight per level, one at least");
    if (post.shape(0) != n || post.shape(1) != m) throw std::invalid_argument("captured_rows: post must be (rows, levels)");
    if (!(std::isfinite(shape) && shape > 0.0)) throw std::invalid_argument("captured_rows: shape must be positive");
    if (!(rate_floor > 0.0)) throw std::invalid_argument("captured_rows: rate_floor must be positive");
    const double *pk = k.data(), *pS = S.data(), *pl = lgk1.data(), *pr = rates.data(), *pm = log_mix.data();
    for (size_t j = 0; j < m; ++j)
        if (!(std::isfinite(pr[j]) && pr[j] > 0.0)) throw std::invalid_argument("captured_rows: rates must be positive");
    for (size_t i = 0; i < n; ++i)
        if (!(std::isfinite(pS[i]) && pS[i] > 0.0)) throw std::invalid_argument("captured_rows: S must be positive");
    std::vector<double> log_b(n);
    {
        nb::gil_scoped_release release;
        double* out = post.data();
        const Size sz(shape);
        const double inv_shape = 1.0 / shape, log_floor = std::log(rate_floor);
        std::vector<double> log_rates(m);
        for (size_t j = 0; j < m; ++j) log_rates[j] = std::log(pr[j]);
        rigel::ThreadPool pool(pool_size(n_threads, n, m));
        over_chunks(pool, n, [&](size_t, size_t first, size_t end) {
            for (size_t i = first; i < end; ++i) {
                double* row = out + i * m;
                const double s = pS[i], ki = pk[i], log_s = std::log(s);
                const double ci = ki > 0.0 ? negbin_coeff(ki, shape, pl[i], sz.lg, sz.log) : 0.0;
                double top = -std::numeric_limits<double>::infinity();
                for (size_t j = 0; j < m; ++j) {
                    double lam = s * pr[j], log_lam = log_s + log_rates[j];
                    if (!(lam >= rate_floor)) lam = rate_floor, log_lam = log_floor;
                    const double shrink = std::log1p(lam * inv_shape);
                    double cell = ci - shape * shrink;
                    if (ki > 0.0) cell += ki * (log_lam - sz.log - shrink);
                    cell += pm[j];
                    row[j] = cell;
                    top = std::max(top, cell);
                }
                double total = 0.0;
                for (size_t j = 0; j < m; ++j) total += (row[j] = std::exp(row[j] - top));
                total = std::max(total, kTiny);
                for (size_t j = 0; j < m; ++j) row[j] /= total;
                log_b[i] = top + std::log(total);
            }
        });
    }
    return rigel::vec_to_ndarray(std::move(log_b));
}

// d log L / d share at one row, from d = log b − log a and e^{-|d|}: stable at either extreme of d.
inline double share_score(bool above, double ed, double share) {
    return above ? (1.0 - ed) / ((1.0 - share) * ed + share) : (ed - 1.0) / ((1.0 - share) + share * ed);
}

// The likelihood's score in the share and its curvature: Σ w s and −Σ w s², s each row's share_score.
struct Score {
    double score = 0.0, curvature = 0.0;
};

// The share in [0, 1] that maximises Σ w log((1 − share) + share e^d) over the rows, d = log b − log a: 0 when the
// likelihood falls from the smallest positive share, 1 when it still rises at 1, and otherwise the root of its score,
// which falls in the share, closed to adjacent doubles. Each iterate is a Newton step on the score, or the bracket's
// midpoint where that step leaves the bracket or shrinks it too slowly; once the steps stall, the iterate moves one
// double toward the root.
double captured_share(Vec log_a, Vec log_b, Vec w, int n_threads) {
    const size_t n = log_a.shape(0);
    check_rows(n, log_b, "captured_share", "log_b");
    check_rows(n, w, "captured_share", "w");
    const double *pa = log_a.data(), *pb = log_b.data(), *pw = w.data();
    nb::gil_scoped_release release;
    std::vector<double> ed(n);
    std::vector<uint8_t> above(n);
    std::vector<Score> partial(n_chunks(n));
    rigel::ThreadPool pool(pool_size(n_threads, n, 1));
    over_chunks(pool, n, [&](size_t, size_t first, size_t end) {
        for (size_t i = first; i < end; ++i) {
            const double d = pb[i] - pa[i];
            ed[i] = std::exp(-std::abs(d));
            above[i] = d > 0.0;
        }
    });
    const auto at = [&](double share) {
        over_chunks(pool, n, [&](size_t c, size_t first, size_t end) {
            Score sum;
            for (size_t i = first; i < end; ++i) {
                const double s = share_score(above[i] != 0, ed[i], share);
                sum.score += pw[i] * s;
                sum.curvature -= pw[i] * s * s;
            }
            partial[c] = sum;
        });
        Score sum;
        for (const Score& p : partial) sum.score += p.score, sum.curvature += p.curvature;
        return sum;
    };
    if (!(at(kTiny).score > 0.0)) return 0.0;
    const double high = at(1.0).score;
    if (std::isfinite(high) && high >= 0.0) return 1.0;
    double lo = kTiny, hi = 1.0, x = 0.5 * (lo + hi), step = hi - lo, last = step;
    for (;;) {
        const Score f = at(x);
        (f.score > 0.0 ? lo : hi) = x;
        const double mid = 0.5 * (lo + hi);
        if (!(lo < mid && mid < hi)) break;
        const double newton = x - f.score / f.curvature;
        const bool use_newton = newton > lo && newton < hi && 2.0 * std::abs(newton - x) <= std::abs(last);
        last = step;
        double next = use_newton ? newton : mid;
        if (next == x) next = std::nextafter(x, f.score > 0.0 ? hi : lo);
        step = next - x;
        x = next;
    }
    return 0.5 * (lo + hi);
}

// log(e^x + e^y), exact where x == y (infinities included), NaN in NaN out.
inline double log_add_exp(double x, double y) {
    if (x == y) return x + 0.69314718055994530942;
    const double d = x - y;
    if (d > 0.0) return x + std::log1p(std::exp(-d));
    if (d <= 0.0) return y + std::log1p(std::exp(d));
    return d;
}

// The E-step at the share: each row's density (1 − share) a + share b, the log-likelihood Σ w log of it, and the row's
// weight split by its captured responsibility γ = share b / ((1 − share) a + share b) into w γ and w (1 − γ).
// Returns (loglik, w_captured, w_background).
nb::tuple responsibilities(Vec log_a, Vec log_b, Vec w, double share, int n_threads) {
    const size_t n = log_a.shape(0);
    check_rows(n, log_b, "responsibilities", "log_b");
    check_rows(n, w, "responsibilities", "w");
    if (!(share > 0.0 && share <= 1.0)) throw std::invalid_argument("responsibilities: share must be in (0, 1]");
    const double *pa = log_a.data(), *pb = log_b.data(), *pw = w.data();
    std::vector<double> captured(n), background(n);
    double loglik = 0.0;
    {
        nb::gil_scoped_release release;
        const bool whole = share >= 1.0;
        const double log_share = std::log(share), log_rest = std::log1p(-share);
        std::vector<double> partial(n_chunks(n));
        rigel::ThreadPool pool(pool_size(n_threads, n, 1));
        over_chunks(pool, n, [&](size_t c, size_t first, size_t end) {
            double sum = 0.0;
            for (size_t i = first; i < end; ++i) {
                const double log_num = log_share + pb[i];
                const double log_den = whole ? pb[i] : log_add_exp(log_rest + pa[i], log_num);
                const double gamma = whole ? 1.0 : std::exp(std::min(log_num - log_den, 0.0));
                sum += pw[i] * log_den;
                captured[i] = pw[i] * gamma;
                background[i] = pw[i] * (1.0 - gamma);
            }
            partial[c] = sum;
        });
        for (double p : partial) loglik += p;
    }
    return nb::make_tuple(loglik, rigel::vec_to_ndarray(std::move(captured)),
                          rigel::vec_to_ndarray(std::move(background)));
}

// Σ_rows weight · post: each level's mass at the rows' weights.
nb::object level_mass(InMat post, Vec weight, int n_threads) {
    const size_t n = post.shape(0), m = post.shape(1);
    check_rows(n, weight, "level_mass", "weight");
    const double *pp = post.data(), *pw = weight.data();
    std::vector<double> mass(m, 0.0);
    {
        nb::gil_scoped_release release;
        const size_t chunks = n_chunks(n);
        std::vector<double> partial(chunks * m, 0.0);
        rigel::ThreadPool pool(pool_size(n_threads, n, m));
        over_chunks(pool, n, [&](size_t c, size_t first, size_t end) {
            double* acc = partial.data() + c * m;
            for (size_t i = first; i < end; ++i) {
                const double wi = pw[i];
                const double* row = pp + i * m;
                for (size_t j = 0; j < m; ++j) acc[j] += wi * row[j];
            }
        });
        for (size_t c = 0; c < chunks; ++c)
            for (size_t j = 0; j < m; ++j) mass[j] += partial[c * m + j];
    }
    return rigel::vec_to_ndarray(std::move(mass));
}

}  // namespace

void bind_capture_law(nb::module_& m) {
    m.def("negbin_rows", &negbin_rows, nb::arg("k"), nb::arg("S"), nb::arg("lgk1"), nb::arg("rate"), nb::arg("size"),
          nb::arg("rate_floor"), nb::arg("n_threads") = 1,
          "Each row's log NegBinom(k; rate · S, size) (inf: the Poisson), its mean floored at rate_floor, on n_threads "
          "threads (0: every core).");
    m.def("negbin_profile", &negbin_profile, nb::arg("k"), nb::arg("S"), nb::arg("w"), nb::arg("lgk1"), nb::arg("wk"),
          nb::arg("wS"), nb::arg("phi"), nb::arg("rate_floor"), nb::arg("newton_steps"), nb::arg("newton_tol"),
          nb::arg("n_threads") = 1,
          "(ll, rate): the rows' weighted negative-binomial log-likelihood at dispersion phi and the rate that "
          "maximises it there (phi <= 0: the Poisson at the pooled rate wk / wS).");
    m.def("captured_rows", &captured_rows, nb::arg("k"), nb::arg("S"), nb::arg("lgk1"), nb::arg("rates"),
          nb::arg("shape"), nb::arg("log_mix"), nb::arg("rate_floor"), nb::arg("post").noconvert(),
          nb::arg("n_threads") = 1,
          "Each row's log likelihood under the captured mixture (returned) and its posterior over the levels (written "
          "into post).");
    m.def("captured_share", &captured_share, nb::arg("log_a"), nb::arg("log_b"), nb::arg("w"), nb::arg("n_threads") = 1,
          "The captured regime's maximum-likelihood share from each row's log a (background) and log b (captured) at "
          "weights w.");
    m.def("responsibilities", &responsibilities, nb::arg("log_a"), nb::arg("log_b"), nb::arg("w"), nb::arg("share"),
          nb::arg("n_threads") = 1,
          "(loglik, w_captured, w_background): the two regimes' log-likelihood at the share, and each row's weight "
          "split by its captured responsibility.");
    m.def("level_mass", &level_mass, nb::arg("post"), nb::arg("weight"), nb::arg("n_threads") = 1,
          "Σ over rows of weight · post: each level's mass.");
}
