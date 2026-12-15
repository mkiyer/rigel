// capture_law.cpp — the capture reader's two-regime 2-NB law over its training rows (`capture_efficiency`): each row's
// negative-binomial log-likelihood (continuous or exact Jensen fractional-count interpolation), the weighted profile
// likelihood in rate at fixed dispersion, the captured regime's maximum-likelihood share, and the E-step's
// responsibilities.
//
// Every row is its own, so the rows split into fixed chunks and each thread takes a contiguous range of them; every
// sum over rows adds the chunks' partial sums in chunk order, so each result is the same bits on any number of threads.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>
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

// Rows per chunk: a chunk's partial sum is formed in row order and the chunks' in chunk order, whatever the threads.
constexpr size_t kChunkRows = 1024;
// The least work a thread is started for, in row evaluations: a thread costs about ten microseconds to start and join,
// a row a few nanoseconds. A resource choice.
constexpr size_t kMinCellsPerThread = 4096;

constexpr double kTiny = std::numeric_limits<double>::min();
const double kMaxExpArg = std::log(std::numeric_limits<double>::max());

size_t n_chunks(size_t n) { return (n + kChunkRows - 1) / kChunkRows; }

// A pool for `rows` rows of `cells` cells each, on at most n_threads threads (0: every core).
int pool_size(int n_threads, size_t rows, size_t cells) {
    const size_t by_work = std::max<size_t>(rows * cells / kMinCellsPerThread, 1);
    const size_t budget = static_cast<size_t>(rigel::thread_budget(n_threads));
    return static_cast<int>(std::min({budget, by_work, std::max<size_t>(n_chunks(rows), 1)}));
}

// fn(chunk, first row, end row) for every chunk of n rows, each thread taking a contiguous range of chunks.
// When pool is null, runs directly on the calling thread with no synchronisation overhead.
template <typename Fn>
void over_chunks(rigel::ThreadPool* pool, size_t n, Fn&& fn) {
    const size_t chunks = n_chunks(n);
    if (chunks == 0) return;
    if (pool == nullptr) {
        for (size_t c = 0; c < chunks; ++c)
            fn(c, c * kChunkRows, std::min(n, (c + 1) * kChunkRows));
        return;
    }
    const size_t threads = static_cast<size_t>(pool->n_threads());
    pool->run_parallel([&](int t) {
        const size_t tt = static_cast<size_t>(t);
        for (size_t c = chunks * tt / threads, end = chunks * (tt + 1) / threads; c < end; ++c)
            fn(c, c * kChunkRows, std::min(n, (c + 1) * kChunkRows));
    });
}

// A per-fit reusable worker pool for the capture law's row kernels.
//
// Workers are started lazily on the first parallel-sized call and joined deterministically by close() / context exit
// (or destruction), so single-threaded and small inputs spawn no threads and no worker outlives a fit.
class CaptureLawPool {
public:
    explicit CaptureLawPool(int n_threads = 1) : budget_(validate_threads(n_threads)) {}

    ~CaptureLawPool() { close(); }

    CaptureLawPool(const CaptureLawPool&) = delete;
    CaptureLawPool& operator=(const CaptureLawPool&) = delete;

    void close() noexcept {
        std::lock_guard<std::mutex> lk(call_mtx_);
        closed_.store(true, std::memory_order_release);
        pool_.reset();
    }

    int n_threads() const noexcept { return budget_; }
    bool closed() const noexcept { return closed_.load(std::memory_order_acquire); }

    template <typename Body>
    void with_pool(size_t n, Body&& body) {
        std::lock_guard<std::mutex> lk(call_mtx_);
        if (closed_.load(std::memory_order_relaxed)) {
            throw std::invalid_argument("CaptureLawPool: pool is closed");
        }
        const int want = pool_size(budget_, n, 1);
        if (want <= 1) {
            body(nullptr);
            return;
        }
        if (!pool_ || pool_->n_threads() < want) {
            pool_.reset();
            pool_ = std::make_unique<rigel::ThreadPool>(want);
        }
        body(pool_.get());
    }

private:
    static int validate_threads(int n_threads) {
        if (n_threads < 0) {
            throw std::invalid_argument(
                "CaptureLawPool: n_threads must be >= 0 (0: every core), got " + std::to_string(n_threads));
        }
        return rigel::thread_budget(n_threads);
    }

    int budget_;
    std::mutex call_mtx_;
    std::atomic<bool> closed_{false};
    std::unique_ptr<rigel::ThreadPool> pool_;
};

template <typename Body>
void with_runner(CaptureLawPool* pool, int n_threads, size_t n, Body&& body) {
    if (pool != nullptr) {
        pool->with_pool(n, std::forward<Body>(body));
        return;
    }
    const int want = pool_size(n_threads, n, 1);
    if (want <= 1) {
        body(nullptr);
    } else {
        rigel::ThreadPool local(want);
        body(&local);
    }
}

void check_rows(size_t n, const Vec& v, const char* who, const char* name) {
    if (v.shape(0) != n) throw std::invalid_argument(std::string(who) + ": " + name + " is not aligned with the rows");
}

void check_size(double size, const char* who) {
    if (!(size > 0.0)) throw std::invalid_argument(std::string(who) + ": size must be positive (inf: the Poisson)");
}

void check_rate_floor(double rate_floor, const char* who) {
    if (!(rate_floor > 0.0)) throw std::invalid_argument(std::string(who) + ": rate_floor must be positive");
}

// Exact Jensen expected log NegBinom(J; mu, size) for J = floor(k) + Bern(k - floor(k)), built on
// transfer_rows::log_negbinom (single lgamma/saddlepoint call, overflow- and cancellation-free across IEEE-754).
inline double log_negbinom_interp(double k, double mu, double size) {
    if (!std::isfinite(k) || k < 0.0 || !std::isfinite(mu) || mu <= 0.0 || !(size > 0.0)) {
        return transfer_rows::log_negbinom(k, mu, size);
    }
    const double kf = std::floor(k);
    const double f = k - kf;
    const double lo = transfer_rows::log_negbinom(kf, mu, size);
    if (!(f > 0.0) || !std::isfinite(lo)) return lo;
    double step;
    if (!std::isfinite(size)) {
        step = std::log(mu) - std::log(kf + 1.0);
    } else if (kf == 0.0) {
        step = (mu <= size) ? (std::log(mu) - std::log1p(mu / size))
                            : (std::log(size) - std::log1p(size / mu));
    } else if (kf <= size) {
        const double t_mu = (mu <= size) ? (std::log(mu) - std::log1p(mu / size))
                                         : (std::log(size) - std::log1p(size / mu));
        step = t_mu + std::log1p(kf / size) - std::log(kf + 1.0);
    } else {
        step = -transfer_rows::log1p_ratio(size, mu) + std::log1p(size / kf) - std::log1p(1.0 / kf);
    }
    return lo + f * step;
}

// Each row's log NegBinom(k; rate · S, size), its mean floored at rate_floor; with interp_k=true, the exact Jensen
// expectation between floor(k) and floor(k) + 1.
nb::object negbin_rows(Vec k, Vec S, double rate, double size, double rate_floor, bool interp_k, int n_threads,
                       CaptureLawPool* pool) {
    const char* who = "negbin_rows";
    const size_t n = k.shape(0);
    check_rows(n, S, who, "S");
    check_size(size, who);
    check_rate_floor(rate_floor, who);
    const double *pk = k.data(), *pS = S.data();
    std::vector<double> out(n);
    {
        nb::gil_scoped_release release;
        with_runner(pool, n_threads, n, [&](rigel::ThreadPool* tp) {
            over_chunks(tp, n, [&](size_t, size_t first, size_t end) {
                for (size_t i = first; i < end; ++i) {
                    const double lam = std::max(rate * pS[i], rate_floor);
                    out[i] = interp_k ? log_negbinom_interp(pk[i], lam, size)
                                      : transfer_rows::log_negbinom(pk[i], lam, size);
                }
            });
        });
    }
    return rigel::vec_to_ndarray(std::move(out));
}

// The weighted negative-binomial log-likelihood Σ w log NegBinom(k; rate · S, 1 / phi) at the rate that maximises it
// at dispersion phi, and that rate: (ll, rate). At phi <= 0 or subnormal phi where 1 / phi overflows to +inf, the law
// is the Poisson at the pooled rate wk / wS (floored at rate_floor). Otherwise the rate is the root of the exact score
// in log rate (identical for continuous and Jensen-interpolated counts since the mean terms are linear in k), bracketed
// by the score's sign and evaluated via overflow-free min/max ratios.
std::pair<double, double> negbin_profile(Vec k, Vec S, Vec w, double wk, double wS, double phi, double rate_floor,
                                         int newton_steps, double newton_tol, bool interp_k, int n_threads,
                                         CaptureLawPool* pool) {
    const char* who = "negbin_profile";
    const size_t n = k.shape(0);
    check_rows(n, S, who, "S");
    check_rows(n, w, who, "w");
    check_rate_floor(rate_floor, who);
    const double *pk = k.data(), *pS = S.data(), *pw = w.data();
    nb::gil_scoped_release release;
    const size_t chunks = n_chunks(n);
    std::pair<double, double> result{0.0, kTiny};
    with_runner(pool, n_threads, n, [&](rigel::ThreadPool* tp) {
        // the counted rows' and the empty rows' parts of a sum, kept apart as the score adds them
        struct Pair {
            double counted = 0.0, empty = 0.0;
        };
        std::vector<Pair> part_a(chunks), part_b(chunks);
        const double kInf = std::numeric_limits<double>::infinity();
        const double pooled = (wS > 0.0) ? (wk / wS) : kTiny;
        const double s = (phi > 0.0) ? (1.0 / phi) : kInf;
        if (!std::isfinite(s)) {
            const double r = std::max(pooled, kTiny);
            over_chunks(tp, n, [&](size_t c, size_t first, size_t end) {
                Pair ll;
                for (size_t i = first; i < end; ++i) {
                    if (!(pw[i] > 0.0)) continue;
                    const double lam = std::max(r * pS[i], rate_floor);
                    const double lp = interp_k ? log_negbinom_interp(pk[i], lam, kInf)
                                               : transfer_rows::log_negbinom(pk[i], lam, kInf);
                    if (pk[i] > 0.0) ll.counted += pw[i] * lp;
                    else ll.empty += pw[i] * lp;
                }
                part_a[c] = ll;
            });
            Pair ll;
            for (const Pair& p : part_a) ll.counted += p.counted, ll.empty += p.empty;
            result = {ll.empty + ll.counted, r};
            return;
        }
        double log_rate = std::log(std::max(pooled, kTiny));
        double below = -kInf, above = kInf, reach = 1.0;  // the bracket on the root, and the reach before it closes
        for (int step = 0; step < newton_steps; ++step) {
            const double r = std::exp(log_rate);
            if (!std::isfinite(r) || !(r > 0.0)) {
                if (log_rate > 0.0) {
                    above = log_rate;
                    log_rate = std::isfinite(below) ? 0.5 * (below + above) : (log_rate - reach);
                } else {
                    below = log_rate;
                    log_rate = std::isfinite(above) ? 0.5 * (below + above) : (log_rate + reach);
                }
                if (std::isfinite(below) && std::isfinite(above) && (above - below) <= newton_tol) break;
                continue;
            }
            over_chunks(tp, n, [&](size_t c, size_t first, size_t end) {
                Pair g1, g2;  // Σ w*(k*(1-p) - s*p) and Σ w*(k*(1-p)*p + s*p*(1-p)), counted and empty rows apart
                for (size_t i = first; i < end; ++i) {
                    if (!(pw[i] > 0.0)) continue;
                    const double mean = pS[i] * r;
                    double p, one_minus_p, mu_omp;
                    if (!std::isfinite(mean)) {
                        p = 1.0;
                        one_minus_p = 0.0;
                        mu_omp = s;
                    } else if (mean <= s) {
                        const double u = mean / s;
                        one_minus_p = 1.0 / (1.0 + u);
                        p = u * one_minus_p;
                        mu_omp = mean * one_minus_p;
                    } else {
                        const double v = s / mean;
                        p = 1.0 / (1.0 + v);
                        one_minus_p = v * p;
                        mu_omp = s * p;
                    }
                    if (pk[i] > 0.0) {
                        const double k_omp = (one_minus_p > 0.0 || !std::isfinite(mean))
                                                 ? (pk[i] * one_minus_p)
                                                 : ((pk[i] / mean) * mu_omp);
                        g1.counted += pw[i] * (k_omp - mu_omp);
                        g2.counted += pw[i] * (k_omp * p + mu_omp * one_minus_p);
                    } else {
                        g1.empty += pw[i] * mu_omp;
                        g2.empty += pw[i] * (mu_omp * one_minus_p);
                    }
                }
                part_a[c] = g1;
                part_b[c] = g2;
            });
            Pair t1, t2;
            for (size_t c = 0; c < chunks; ++c) {
                t1.counted += part_a[c].counted, t1.empty += part_a[c].empty;
                t2.counted += part_b[c].counted, t2.empty += part_b[c].empty;
            }
            const double g1 = t1.counted - t1.empty;
            const double g2 = 0.0 - t2.counted - t2.empty;
            if (!std::isfinite(g1) || g1 == 0.0) break;
            if (g1 > 0.0) below = log_rate;
            else above = log_rate;
            const bool have_newton = std::isfinite(g2) && g2 < 0.0;
            double next;
            if (std::isfinite(below) && std::isfinite(above)) {
                if ((above - below) <= newton_tol) {
                    log_rate = 0.5 * (below + above);
                    break;
                }
                next = have_newton ? (log_rate - g1 / g2) : 0.5 * (below + above);
                if (!(next > below && next < above)) next = 0.5 * (below + above);
            } else {
                const double delta = have_newton ? std::max(-reach, std::min(reach, g1 / g2))
                                                 : (g1 > 0.0 ? -reach : reach);
                next = log_rate - delta;
                reach *= 2.0;
            }
            const double move = next - log_rate;
            log_rate = next;
            if (std::abs(move) <= newton_tol) break;
        }
        const double r = std::max(std::exp(std::min(log_rate, kMaxExpArg)), kTiny);
        over_chunks(tp, n, [&](size_t c, size_t first, size_t end) {
            Pair ll;
            for (size_t i = first; i < end; ++i) {
                if (!(pw[i] > 0.0)) continue;
                const double lam = std::max(r * pS[i], rate_floor);
                const double lp = interp_k ? log_negbinom_interp(pk[i], lam, s)
                                           : transfer_rows::log_negbinom(pk[i], lam, s);
                if (pk[i] > 0.0) ll.counted += pw[i] * lp;
                else ll.empty += pw[i] * lp;
            }
            part_a[c] = ll;
        });
        Pair ll;
        for (const Pair& p : part_a) ll.counted += p.counted, ll.empty += p.empty;
        result = {ll.empty + ll.counted, r};
    });
    return result;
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
double captured_share(Vec log_a, Vec log_b, Vec w, int n_threads, CaptureLawPool* pool) {
    const size_t n = log_a.shape(0);
    check_rows(n, log_b, "captured_share", "log_b");
    check_rows(n, w, "captured_share", "w");
    const double *pa = log_a.data(), *pb = log_b.data(), *pw = w.data();
    nb::gil_scoped_release release;
    double result = 0.0;
    with_runner(pool, n_threads, n, [&](rigel::ThreadPool* tp) {
        std::vector<double> ed(n);
        std::vector<uint8_t> above(n);
        std::vector<Score> partial(n_chunks(n));
        over_chunks(tp, n, [&](size_t, size_t first, size_t end) {
            for (size_t i = first; i < end; ++i) {
                if (pa[i] == pb[i]) {
                    ed[i] = 1.0;
                    above[i] = 0;
                } else {
                    const double d = pb[i] - pa[i];
                    ed[i] = std::exp(-std::abs(d));
                    above[i] = d > 0.0;
                }
            }
        });
        const auto at = [&](double share) {
            over_chunks(tp, n, [&](size_t c, size_t first, size_t end) {
                Score sum;
                for (size_t i = first; i < end; ++i) {
                    if (!(pw[i] > 0.0)) continue;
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
        if (!(at(kTiny).score > 0.0)) {
            result = 0.0;
            return;
        }
        const double high = at(1.0).score;
        if (std::isfinite(high) && high >= 0.0) {
            result = 1.0;
            return;
        }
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
        result = 0.5 * (lo + hi);
    });
    return result;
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
// weight split by its captured and background responsibilities γ_cap = share b / ((1 − share) a + share b) and
// γ_bg = (1 − share) a / ((1 − share) a + share b), each computed directly in log space so neither tail cancels.
// Returns (loglik, w_captured, w_background).
nb::tuple responsibilities(Vec log_a, Vec log_b, Vec w, double share, int n_threads, CaptureLawPool* pool) {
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
        with_runner(pool, n_threads, n, [&](rigel::ThreadPool* tp) {
            over_chunks(tp, n, [&](size_t c, size_t first, size_t end) {
                double sum = 0.0;
                for (size_t i = first; i < end; ++i) {
                    if (whole) {
                        if (pw[i] > 0.0) sum += pw[i] * pb[i];
                        captured[i] = pw[i];
                        background[i] = 0.0;
                        continue;
                    }
                    const double log_cap = log_share + pb[i];
                    const double log_bg = log_rest + pa[i];
                    const double log_den = log_add_exp(log_bg, log_cap);
                    double p_cap, p_bg;
                    if (std::isfinite(log_den)) {
                        p_cap = std::exp(std::min(log_cap - log_den, 0.0));
                        p_bg = std::exp(std::min(log_bg - log_den, 0.0));
                    } else {
                        p_cap = share;
                        p_bg = 1.0 - share;
                    }
                    if (pw[i] > 0.0) sum += pw[i] * log_den;
                    captured[i] = pw[i] * p_cap;
                    background[i] = pw[i] * p_bg;
                }
                partial[c] = sum;
            });
        });
        for (double p : partial) loglik += p;
    }
    return nb::make_tuple(loglik, rigel::vec_to_ndarray(std::move(captured)),
                          rigel::vec_to_ndarray(std::move(background)));
}

}  // namespace

void bind_capture_law(nb::module_& m) {
    nb::class_<CaptureLawPool>(
        m, "CaptureLawPool",
        "Reusable worker pool for the capture law's row kernels; use as a context manager so workers join on exit.")
        .def(nb::init<int>(), nb::arg("n_threads") = 1,
             "Create a reusable pool with thread budget n_threads (0: every core; 1: run inline with no workers).")
        .def("close", &CaptureLawPool::close, nb::call_guard<nb::gil_scoped_release>(),
             "Join any worker threads and mark the pool closed; idempotent.")
        .def(
            "__enter__",
            [](nb::handle self) -> nb::object {
                if (nb::cast<CaptureLawPool*>(self)->closed()) {
                    throw std::invalid_argument("CaptureLawPool: cannot enter a closed pool");
                }
                return nb::borrow(self);
            },
            "Enter the context manager, returning this pool.")
        .def(
            "__exit__",
            [](CaptureLawPool& self, nb::object, nb::object, nb::object) {
                nb::gil_scoped_release release;
                self.close();
            },
            nb::arg("exc_type").none(), nb::arg("exc_val").none(), nb::arg("exc_tb").none(),
            "Exit the context manager, joining all worker threads.")
        .def_prop_ro("n_threads", &CaptureLawPool::n_threads, "The pool's thread budget (caller included).")
        .def_prop_ro("closed", &CaptureLawPool::closed, "Whether close() has been called.")
        .def(
            "negbin_rows",
            [](CaptureLawPool& self, Vec k, Vec S, double rate, double size, double rate_floor, bool interp_k) {
                return negbin_rows(k, S, rate, size, rate_floor, interp_k, 1, &self);
            },
            nb::arg("k"), nb::arg("S"), nb::arg("rate"), nb::arg("size"), nb::arg("rate_floor"), nb::arg("interp_k"),
            "Run negbin_rows on this pool.")
        .def(
            "negbin_profile",
            [](CaptureLawPool& self, Vec k, Vec S, Vec w, double wk, double wS, double phi, double rate_floor,
               int newton_steps, double newton_tol, bool interp_k) {
                return negbin_profile(k, S, w, wk, wS, phi, rate_floor, newton_steps, newton_tol, interp_k, 1, &self);
            },
            nb::arg("k"), nb::arg("S"), nb::arg("w"), nb::arg("wk"), nb::arg("wS"), nb::arg("phi"),
            nb::arg("rate_floor"), nb::arg("newton_steps"), nb::arg("newton_tol"), nb::arg("interp_k"),
            "Run negbin_profile on this pool.")
        .def(
            "captured_share",
            [](CaptureLawPool& self, Vec log_a, Vec log_b, Vec w) {
                return captured_share(log_a, log_b, w, 1, &self);
            },
            nb::arg("log_a"), nb::arg("log_b"), nb::arg("w"), "Run captured_share on this pool.")
        .def(
            "responsibilities",
            [](CaptureLawPool& self, Vec log_a, Vec log_b, Vec w, double share) {
                return responsibilities(log_a, log_b, w, share, 1, &self);
            },
            nb::arg("log_a"), nb::arg("log_b"), nb::arg("w"), nb::arg("share"),
            "Run responsibilities on this pool.");

    m.def("negbin_rows", &negbin_rows, nb::arg("k"), nb::arg("S"), nb::arg("rate"), nb::arg("size"),
          nb::arg("rate_floor"), nb::arg("interp_k"), nb::arg("n_threads") = 1, nb::arg("pool").none() = nb::none(),
          "Each row's log NegBinom(k; rate · S, size) (inf: the Poisson), its mean floored at rate_floor, optionally "
          "Jensen-interpolated between floor(k) and floor(k) + 1 when interp_k is true, on n_threads threads (0: every "
          "core) or an existing CaptureLawPool.");
    m.def("negbin_profile", &negbin_profile, nb::arg("k"), nb::arg("S"), nb::arg("w"), nb::arg("wk"), nb::arg("wS"),
          nb::arg("phi"), nb::arg("rate_floor"), nb::arg("newton_steps"), nb::arg("newton_tol"),
          nb::arg("interp_k"), nb::arg("n_threads") = 1, nb::arg("pool").none() = nb::none(),
          "(ll, rate): the rows' weighted negative-binomial log-likelihood at dispersion phi and the rate that "
          "maximises it there (phi <= 0 or subnormal: the Poisson at the pooled rate wk / wS).");
    m.def("captured_share", &captured_share, nb::arg("log_a"), nb::arg("log_b"), nb::arg("w"), nb::arg("n_threads") = 1,
          nb::arg("pool").none() = nb::none(),
          "The captured regime's maximum-likelihood share from each row's log a (background) and log b (captured) at "
          "weights w.");
    m.def("responsibilities", &responsibilities, nb::arg("log_a"), nb::arg("log_b"), nb::arg("w"), nb::arg("share"),
          nb::arg("n_threads") = 1, nb::arg("pool").none() = nb::none(),
          "(loglik, w_captured, w_background): the two regimes' log-likelihood at the share, and each row's weight "
          "split by its captured responsibility.");
}
