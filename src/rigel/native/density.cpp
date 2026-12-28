// density.cpp — the loops over the objects in calibration's density fits: the landscape's kernels and their widths
// (`calibration/landscape.py`), and the likelihood of the gDNA background's law on a pool of counts
// (`calibration/gdna_density.py`).
//
// No result depends on the threads: an object's numbers are its own, and every sum over objects is taken in one order.
// The operations are numpy's, one at a time and in the order its code would take them (the build fuses none), and a row
// is summed as `ndarray.sum` sums it. The background's law, and the capture reader that comes after the landscape, stop
// at a tolerance, and where they stop moves by a million times the last bit of what they are handed. So it is kept.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/optional.h>

#include "constants.h"
#include "ndarray_util.h"
#include "thread_pool.h"

namespace nb = nanobind;

namespace {

using Vec = rigel::Array1<double>;
using Index = rigel::Array1<int64_t>;

// Objects a thread takes at a time where each costs a few logarithms, and where each is a kernel, a logarithm or an
// exponential at every node: units of work, on which no result depends. A tenth of a millisecond, several times what
// waking a thread costs.
constexpr int64_t OBJECTS_PER_TASK = 1024;
constexpr int64_t KERNELS_PER_TASK = 32;

// No more threads than tasks.
int threads_for(int n_threads, int64_t tasks) {
    if (n_threads < 0) throw std::invalid_argument("n_threads must be >= 0 (0: every core)");
    return static_cast<int>(std::clamp<int64_t>(tasks, 1, rigel::thread_budget(n_threads)));
}

int64_t tasks_of(int64_t n, int64_t each) { return (n + each - 1) / each; }

template <typename Array>
int64_t size_of(const Array& a) { return static_cast<int64_t>(a.shape(0)); }

// Runs body(i) for n objects, `each` at a time, on every thread of the pool.
template <typename Body>
void over_objects(rigel::ThreadPool& pool, int64_t n, int64_t each, Body&& body) {
    std::atomic<int64_t> next{0};
    pool.run_parallel([&](int) {
        for (int64_t from; (from = next.fetch_add(each, std::memory_order_relaxed)) < n;)
            for (int64_t i = from; i < std::min(n, from + each); ++i) body(i);
    });
}

// The sum of a row as numpy takes it: eight running sums over up to 128 numbers, and a longer row in halves.
double pairwise_sum(const double* a, int64_t n) {
    if (n > 128) {
        const int64_t half = n / 2 - n / 2 % 8;
        return pairwise_sum(a, half) + pairwise_sum(a + half, n - half);
    }
    double sum = 0.0;
    int64_t i = 0;
    if (n >= 8) {
        double part[8];
        std::copy(a, a + 8, part);
        for (i = 8; i + 8 <= n; i += 8)
            for (int q = 0; q < 8; ++q) part[q] += a[i + q];
        sum = ((part[0] + part[1]) + (part[2] + part[3])) + ((part[4] + part[5]) + (part[6] + part[7]));
    }
    for (; i < n; ++i) sum += a[i];
    return sum;
}

// ── The landscape ────────────────────────────────────────────────────────────────────────────────────────────────

// The grid a landscape is fitted on.
struct Grid {
    const double *rate, *prior;  // at each node: the rate, ascending, and the previous fit, or none
    bool every;                  // whether that places every kernel, or only one of less than a fragment
    int64_t nodes;
    double floor;  // the least expected count logged, and the least mass a kernel is divided by
};

// A region's kernel over the grid, and the nodes [from, to) that hold any of its mass.
struct Kernel {
    const double* at = nullptr;
    int64_t from = 0, to = 0;
};

// Builds in p the kernel P(count | rate · eff) of a region at every node, at unit mass. A region of less than one
// fragment has no location: with a previous fit, its kernel is placed where that puts the population, as their product
// at unit mass.
Kernel build_kernel(const Grid& grid, double count, double eff, double log_factorial, double* p) {
    // e to a power below this is 0 in a double
    static const double vanishes = std::log(std::numeric_limits<double>::denorm_min()) - 1.0;
    double peak = rigel::NEG_INF;
    Kernel out{p};
    for (; out.to < grid.nodes; ++out.to) {
        const double mean = grid.rate[out.to] * eff;
        const double seen = count > 0.0 ? count * std::log(std::max(mean, grid.floor)) : 0.0;
        const double log_chance = seen - mean - log_factorial;
        peak = std::max(peak, log_chance);
        // it rises to its peak and falls from there, and here it has fallen to 0
        if (log_chance - peak < vanishes) break;
        p[out.to] = log_chance;
    }
    std::fill(p + out.to, p + grid.nodes, 0.0);
    for (int64_t k = 0; k < out.to; ++k) {
        const double below = p[k] - peak;
        p[k] = below < vanishes ? 0.0 : std::exp(below);
    }
    while (out.from < out.to && p[out.from] == 0.0) ++out.from;
    const auto to_unit_mass = [&] {
        const double mass = std::max(pairwise_sum(p, grid.nodes), grid.floor);
        for (int64_t k = out.from; k < out.to; ++k) p[k] /= mass;
    };
    to_unit_mass();
    if (grid.prior && (grid.every || count < 1.0)) {
        for (int64_t k = out.from; k < out.to; ++k) p[k] *= grid.prior[k];
        to_unit_mass();
    }
    return out;
}

// The weighted sum of each group's kernels, (n_groups, nodes), a tile of `rows` regions a thread at a time: the threads
// build the tile's kernels between them, then each adds all of them over its own part of the grid. So every region joins
// its group's sum in turn, and neither the tile nor the threads change a bit. An empty region's kernel turns on its
// opportunity alone, and most regions are empty and of a length others share, so one is built first for each of the
// opportunities in `empty`, which those that hold it read: two kilobytes each, thirty megabytes on a whole genome.
nb::object kernel_sums(Vec count, Vec eff, Vec log_factorial, Vec weight, Index group, int64_t n_groups, Vec empty,
                       Vec rate, std::optional<Vec> prior, bool every, double floor, int64_t rows, int n_threads) {
    const int64_t n = size_of(count), nodes = size_of(rate), n_empty = size_of(empty);
    if (size_of(eff) != n || size_of(log_factorial) != n || size_of(weight) != n || size_of(group) != n)
        throw std::invalid_argument("kernel_sums: one entry a region in every array");
    if (prior && size_of(*prior) != nodes)
        throw std::invalid_argument("kernel_sums: the previous fit and the rates lie on one grid");
    if (n_groups < 1 || rows < 1 || nodes < 1)
        throw std::invalid_argument("kernel_sums: needs a group, a node and a row a tile");
    const double *counts = count.data(), *effs = eff.data(), *factorials = log_factorial.data(), *weights = weight.data();
    const double* rooms = empty.data();
    const int64_t* groups = group.data();
    for (int64_t i = 0; i < n; ++i)
        if (groups[i] < 0 || groups[i] >= n_groups) throw std::invalid_argument("kernel_sums: a region is in no group");
    const Grid grid{rate.data(), prior ? prior->data() : nullptr, every, nodes, floor};
    std::vector<double> sums(static_cast<size_t>(n_groups * nodes), 0.0);
    {
        nb::gil_scoped_release release;
        rows = std::min(rows, std::max<int64_t>(n, 1));
        rigel::ThreadPool pool(threads_for(n_threads, tasks_of(n, rows)));
        const int64_t threads = pool.n_threads(), tile = std::min(n, rows * threads);
        // left as they come: the threads that fill them touch them first
        const std::unique_ptr<double[]> shared(new double[static_cast<size_t>(n_empty * nodes)]);
        const std::unique_ptr<double[]> own(new double[static_cast<size_t>(tile * nodes)]);
        std::vector<Kernel> of_empty(static_cast<size_t>(n_empty)), of_tile(static_cast<size_t>(tile));
        over_objects(pool, n_empty, KERNELS_PER_TASK, [&](int64_t e) {
            of_empty[e] = build_kernel(grid, 0.0, rooms[e], 0.0, &shared[e * nodes]);
        });
        const auto kernel_of = [&](int64_t i, double* p) {
            const double* room = counts[i] == 0.0 ? std::lower_bound(rooms, rooms + n_empty, effs[i]) : rooms + n_empty;
            if (room != rooms + n_empty && *room == effs[i]) return of_empty[room - rooms];
            return build_kernel(grid, counts[i], effs[i], factorials[i], p);
        };
        for (int64_t first = 0; first < n; first += tile) {
            const int64_t held = std::min(tile, n - first);
            over_objects(pool, held, KERNELS_PER_TASK,
                         [&](int64_t q) { of_tile[q] = kernel_of(first + q, &own[q * nodes]); });
            pool.run_parallel([&](int t) {
                const int64_t from = nodes * t / threads, to = nodes * (t + 1) / threads, width = to - from;
                // summed apart: the parts of two threads meet inside a cache line
                std::vector<double> sum(static_cast<size_t>(n_groups * width));
                for (int64_t g = 0; g < n_groups; ++g) std::copy_n(sums.data() + g * nodes + from, width, sum.data() + g * width);
                for (int64_t q = 0; q < held; ++q) {
                    const Kernel& kernel = of_tile[q];
                    const double weight = weights[first + q];
                    double* into = sum.data() + groups[first + q] * width;
                    for (int64_t k = std::max(from, kernel.from); k < std::min(to, kernel.to); ++k)
                        into[k - from] += weight * kernel.at[k];
                }
                for (int64_t g = 0; g < n_groups; ++g) std::copy_n(sum.data() + g * width, width, sums.data() + g * nodes + from);
            });
        }
    }
    return rigel::vec_to_ndarray(std::move(sums), {static_cast<size_t>(n_groups), static_cast<size_t>(nodes)});
}

// The distance from x, one of the n sorted numbers, to its k-th nearest neighbour among them. The k + 1 nearest, x
// itself among them, are a run [j, j + k] that holds x, so the distance is the least of max(x − sorted[j],
// sorted[j + k] − x) over those runs. The first falls as j grows and the second rises, so the least lies where they
// cross.
double neighbour_distance(const double* sorted, int64_t n, int64_t k, double x) {
    const int64_t at = std::min<int64_t>(std::lower_bound(sorted, sorted + n, x) - sorted, n - 1);
    const int64_t first = std::max<int64_t>(at - k, 0);
    int64_t lo = first, hi = std::min(at, n - 1 - k);
    while (lo < hi) {
        const int64_t mid = lo + (hi - lo) / 2;
        if (sorted[mid] + sorted[mid + k] - 2.0 * x >= 0.0) hi = mid;
        else lo = mid + 1;
    }
    const auto reach = [&](int64_t j) { return std::max(x - sorted[j], sorted[j + k] - x); };
    return std::min(reach(lo), reach(std::max(lo - 1, first)));
}

nb::object neighbour_distances(Vec sorted, Vec of, int64_t k, int n_threads) {
    const int64_t n = size_of(sorted), m = size_of(of);
    if (k < 1 || k >= n) throw std::invalid_argument("neighbour_distances: 1 <= k < the numbers sorted");
    std::vector<double> distance(static_cast<size_t>(m));
    {
        nb::gil_scoped_release release;
        rigel::ThreadPool pool(threads_for(n_threads, tasks_of(m, OBJECTS_PER_TASK)));
        const double *all = sorted.data(), *x = of.data();
        over_objects(pool, m, OBJECTS_PER_TASK, [&](int64_t i) { distance[i] = neighbour_distance(all, n, k, x[i]); });
    }
    return rigel::vec_to_ndarray(std::move(distance));
}

// ── The background's law ─────────────────────────────────────────────────────────────────────────────────────────

// log(e^a + e^b)
double log_add(double a, double b) {
    const double apart = a - b;
    return apart > 0.0 ? a + std::log1p(std::exp(-apart)) : b + std::log1p(std::exp(apart));
}

// A pool of objects read as gDNA, on threads of its own. An object holds gDNA alone, its count a draw from
// NegBinom(rate · E, 1/spread), or RNA too, and then any count at the log chance `any_count`.
class BackgroundPool {
public:
    BackgroundPool(Vec count, Vec exposure, Vec any_count, double floor, int n_threads)
        : count_(count), exposure_(exposure), any_count_(any_count), floor_(floor), n_(size_of(count)),
          pool_(threads_for(n_threads, tasks_of(n_, OBJECTS_PER_TASK))), either_(count.shape(0)), alone_(count.shape(0)),
          by_rate_(count.shape(0)), by_odds_(count.shape(0)) {
        if (size_of(exposure) != n_ || size_of(any_count) != n_)
            throw std::invalid_argument("BackgroundPool: one entry an object in every array");
    }

    // (log likelihood, slope in the log rate, slope in the log odds of RNA) of the whole pool. `coefficient` is the part
    // of each count's log chance that holds no rate, `share` the share of objects with RNA and `log_alone` and `log_rna`
    // the logs of the rest and of it.
    nb::object loglik(Vec coefficient, double rate, double spread, double share, double log_alone, double log_rna) {
        if (size_of(coefficient) != n_)
            throw std::invalid_argument("BackgroundPool: one coefficient an object");
        double value, by_rate, by_odds;
        {
            nb::gil_scoped_release release;
            const double size = 1.0 / spread, log_size = std::log(size);
            const double *n = count_.data(), *e = exposure_.data(), *any = any_count_.data(), *c = coefficient.data();
            over_objects(pool_, n_, OBJECTS_PER_TASK, [&](int64_t i) {
                // a climb may step to a rate below every float's, where the floor decides what the counts are worth
                const double count = n[i], mean = rate * e[i], floored = std::max(mean, floor_);
                const double shrink = std::log1p(floored / size);
                double gdna = c[i] - size * shrink;
                if (count != 0.0) gdna += count * (std::log(floored) - log_size - shrink);
                gdna = log_alone + gdna;
                either_[i] = log_add(gdna, log_rna + any[i]);
                alone_[i] = std::exp(gdna - either_[i]);
                by_rate_[i] = alone_[i] * (count - mean) / (1.0 + spread * mean);
                by_odds_[i] = 1.0 - alone_[i] - share;
            });
            value = pairwise_sum(either_.data(), n_);
            by_rate = pairwise_sum(by_rate_.data(), n_);
            by_odds = pairwise_sum(by_odds_.data(), n_);
        }
        return nb::make_tuple(value, by_rate, by_odds);
    }

    nb::object alone() const { return rigel::vec_to_ndarray(std::vector<double>(alone_)); }

private:
    Vec count_, exposure_, any_count_;
    double floor_;
    int64_t n_;
    rigel::ThreadPool pool_;
    std::vector<double> either_, alone_, by_rate_, by_odds_;  // each object's terms at the law last evaluated
};

}  // namespace

NB_MODULE(_density_impl, m) {
    m.doc() = "Calibration's density fits, object by object: the landscape's kernels and their widths, and the "
              "likelihood of the gDNA background's law on a pool of counts. Bit-identical at every thread count.";
    m.def("kernel_sums", &kernel_sums, nb::arg("count"), nb::arg("eff"), nb::arg("log_factorial"), nb::arg("weight"),
          nb::arg("group"), nb::arg("n_groups"), nb::arg("empty"), nb::arg("rate"), nb::arg("prior").none(),
          nb::arg("every"), nb::arg("floor"), nb::arg("rows"), nb::arg("n_threads") = 1,
          "The weighted sum of each group's kernels, (n_groups, nodes). A region's kernel is P(count | rate·eff) at the "
          "grid's rates, ascending, at unit mass; with `prior`, the previous fit at each node, one of less than a "
          "fragment is placed by it, or `every` one. `log_factorial` is each count's. The kernels of the empty regions "
          "whose opportunity is in `empty`, ascending, are built once each. `floor` is the least expected count logged "
          "and the least mass divided by, and `rows` the kernels a thread holds before they are added.");
    m.def("neighbour_distances", &neighbour_distances, nb::arg("sorted"), nb::arg("of"), nb::arg("k"),
          nb::arg("n_threads") = 1,
          "The distance from each of `of`, all of them among `sorted`, to its k-th nearest neighbour there.");
    nb::class_<BackgroundPool>(m, "BackgroundPool",
                               "A pool of objects read as gDNA: each holds gDNA alone, its count a draw from "
                               "NegBinom(rate·E, 1/spread), or RNA too, and then any count at the log chance `any_count`. "
                               "`floor` is the least mean logged.")
        .def(nb::init<Vec, Vec, Vec, double, int>(), nb::arg("count"), nb::arg("exposure"), nb::arg("any_count"),
             nb::arg("floor"), nb::arg("n_threads") = 1)
        .def("loglik", &BackgroundPool::loglik, nb::arg("coefficient"), nb::arg("rate"), nb::arg("spread"),
             nb::arg("share"), nb::arg("log_alone"), nb::arg("log_rna"),
             "(log likelihood, slope in the log rate, slope in the log odds of RNA) where `share` of the objects hold "
             "RNA. `coefficient` is the part of each count's log chance that holds no rate.")
        .def("alone", &BackgroundPool::alone, "Each object's chance of holding gDNA alone, at the law last evaluated.");
}
