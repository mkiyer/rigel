// capture_places.cpp — the binding of capture_places.h: `CapturePlaces`, one library's regions, target and gDNA length
// law, and the evidence on it from the gDNA around every object.

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "capture_places.h"
#include "lanes.h"
#include "ndarray_util.h"

namespace nb = nanobind;
namespace places = rigel::places;

namespace {

using Vec = rigel::Array1<double>;

// An array that the threads have filled, for Python to own.
nb::object owned(places::Array x, std::initializer_list<size_t> shape) {
    nb::capsule owner(x.get(), [](void* p) noexcept { delete[] static_cast<double*>(p); });
    double* at = x.release();
    return nb::ndarray<nb::numpy, double>(at, shape, owner).cast();
}

// no more threads than chunks of rows
int threads_for(int n_threads, int64_t rows) {
    if (n_threads < 0) throw std::invalid_argument("capture places: n_threads must be >= 0 (0: every core)");
    const int64_t chunks = std::max<int64_t>((rows + places::CHUNK - 1) / places::CHUNK, 1);
    return static_cast<int>(std::min<int64_t>(chunks, rigel::thread_budget(n_threads)));
}

class CapturePlaces {
public:
    CapturePlaces(rigel::Array1<int32_t> ref, rigel::Array1<int64_t> start, rigel::Array1<int64_t> end,
                  rigel::Array1<bool> target, Vec fl_pmf, int n_threads)
        : layout(checked(ref, start, end, target)), lengths(fl_pmf.data(), static_cast<int64_t>(fl_pmf.shape(0))),
          pool(threads_for(n_threads, layout.n_regions)) {}

    size_t n_objects() const { return static_cast<size_t>(layout.n_regions + layout.n_boundaries); }

    nb::object target_share(double bait) {
        if (!(bait >= 1.0) || !std::isfinite(bait)) throw std::invalid_argument("target_share: a bait holds at least 1 base");
        const size_t n = n_objects();
        places::Array share = places::array_of(n), slope = places::array_of(n);
        {
            nb::gil_scoped_release release;
            places::target_shares(layout, lengths, bait, share.get(), slope.get(), pool);
        }
        return nb::make_tuple(owned(std::move(share), {n}), owned(std::move(slope), {n}));
    }

    // found once, at the first read of them
    const places::Overlaps& overlaps() {
        if (!overlaps_) overlaps_.emplace(layout, lengths, pool);
        return *overlaps_;
    }

    places::Layout layout;
    places::Lengths lengths;
    rigel::ThreadPool pool;

    nb::object touching() {
        std::vector<double> chance;
        {
            nb::gil_scoped_release release;
            chance = places::touching(layout, lengths, pool);
        }
        return rigel::vec_to_ndarray(std::move(chance));
    }

private:
    std::optional<places::Overlaps> overlaps_;

    static places::Layout checked(const rigel::Array1<int32_t>& ref, const rigel::Array1<int64_t>& start,
                                  const rigel::Array1<int64_t>& end, const rigel::Array1<bool>& target) {
        const size_t n = ref.shape(0);
        if (start.shape(0) != n || end.shape(0) != n || target.shape(0) != n)
            throw std::invalid_argument("CapturePlaces: ref_id, start, end and target must have one entry a region");
        return places::Layout(ref.data(), start.data(), end.data(), target.data(), static_cast<int64_t>(n));
    }
};

// One library's counts on a `CapturePlaces`, which must outlive it.
class PlaceEvidence {
public:
    PlaceEvidence(CapturePlaces& at, Vec k, Vec mean, Vec error, Vec weight, double scatter, double elsewhere)
        : at_(at), at_bait_(at.n_objects()) {
        for (const Vec* v : {&k, &mean, &error, &weight}) {
            if (v->shape(0) != at.n_objects())
                throw std::invalid_argument("PlaceEvidence: every array must have one entry an object");
            for (size_t i = 0; i < v->shape(0); ++i)
                if (!((*v)(i) >= 0.0 && std::isfinite((*v)(i))))
                    throw std::invalid_argument("PlaceEvidence: every entry must be finite and >= 0");
        }
        if (!(scatter >= 0.0 && std::isfinite(scatter)))
            throw std::invalid_argument("PlaceEvidence: the scatter of the background must be finite and >= 0");
        if (!(elsewhere >= 0.0 && elsewhere < 1.0))
            throw std::invalid_argument("PlaceEvidence: the chance of capture off the target must lie in [0, 1)");
        nb::gil_scoped_release release;
        seen_ = places::observe(at.layout, at.overlaps(), k.data(), mean.data(), error.data(), weight.data(),
                                scatter, elsewhere, at.pool);
    }

    nb::object known_count() const { return rigel::vec_to_ndarray(places::known_count(seen_)); }

    nb::object loglik(Vec theta, double in_full) {
        const places::Slope sum = pair_loglik<places::Slope>(theta, in_full);
        return nb::make_tuple(sum.v, rigel::vec_to_ndarray(std::vector<double>(std::begin(sum.d), std::end(sum.d))));
    }

    double value(Vec theta, double in_full) { return pair_loglik<double>(theta, in_full); }

    nb::object posterior(Vec theta) {
        check(theta);
        const size_t n = at_.n_objects();
        places::Array chance = places::array_of(2 * n), shape = places::array_of(2 * n), rate = places::array_of(2 * n);
        {
            nb::gil_scoped_release release;
            places::posterior(at_.layout, seen_, uncaptured(0.0), at_bait(theta), theta.data(), 0.0, chance.get(),
                              shape.get(), rate.get(), at_.pool);
        }
        return nb::make_tuple(owned(std::move(chance), {2, n}), owned(std::move(shape), {2, n}),
                              owned(std::move(rate), {2, n}));
    }

    nb::object assigned_chance(Vec theta) {
        check(theta);
        const size_t n = at_.n_objects();
        places::Array chance = places::array_of(2 * n);
        {
            nb::gil_scoped_release release;
            places::posterior(at_.layout, seen_, uncaptured(1.0), at_bait(theta), theta.data(), 1.0, chance.get(), nullptr,
                              nullptr, at_.pool);
        }
        return owned(std::move(chance), {2, n});
    }

    nb::object own_evidence(Vec theta, Vec total, Vec other, Vec kappa, double sigma, double share) {
        check(theta), check_strands(total, other, kappa, sigma, share);
        const size_t n = at_.n_objects();
        places::Array log_odds = places::array_of(n), by_strands = places::array_of(n), gdna = places::array_of(n),
                      error = places::array_of(n);
        {
            nb::gil_scoped_release release;
            const places::AtBait& at = at_bait(theta);
            const places::Strands strands(seen_, at, total.data(), other.data(), kappa.data(), sigma, share);
            places::own_evidence(at_.layout, seen_, at, theta.data(), strands, log_odds.get(), by_strands.get(),
                                 gdna.get(), error.get(), at_.pool);
        }
        return nb::make_tuple(owned(std::move(log_odds), {n}), owned(std::move(by_strands), {n}),
                              owned(std::move(gdna), {n}), owned(std::move(error), {n}));
    }

    nb::object posterior_by_strands(Vec theta, Vec total, Vec other, Vec kappa, double sigma, double share) {
        check(theta), check_strands(total, other, kappa, sigma, share);
        const size_t n = at_.n_objects();
        places::Array chance = places::array_of(2 * n), shape = places::array_of(2 * n), rate = places::array_of(2 * n);
        {
            nb::gil_scoped_release release;
            const places::AtBait& at = at_bait(theta);
            const places::Strands strands(seen_, at, total.data(), other.data(), kappa.data(), sigma, share);
            places::posterior_by_strands(at_.layout, seen_, uncaptured(0.0), at, theta.data(), strands, chance.get(),
                                         shape.get(), rate.get(), at_.pool);
        }
        return nb::make_tuple(owned(std::move(chance), {2, n}), owned(std::move(shape), {2, n}),
                              owned(std::move(rate), {2, n}));
    }

private:
    static void check(const Vec& theta) {
        if (theta.shape(0) != places::N_PARAM) throw std::invalid_argument("PlaceEvidence: six parameters");
        for (size_t i = 0; i < theta.shape(0); ++i)
            if (!std::isfinite(theta(i))) throw std::invalid_argument("PlaceEvidence: every parameter must be finite");
    }
    void check_strands(const Vec& total, const Vec& other, const Vec& kappa, double sigma, double share) const {
        if (!(share >= 0.0 && share < 1.0)) throw std::invalid_argument("strands: a share of the objects lies in [0, 1)");
        for (const Vec* v : {&total, &other, &kappa})
            if (v->shape(0) != at_.n_objects())
                throw std::invalid_argument("strands: every array must have one entry an object");
        for (size_t i = 0; i < total.shape(0); ++i) {
            if (!(total(i) >= other(i) && other(i) >= 0.0 && std::isfinite(total(i)) && kappa(i) <= 0.5))
                throw std::invalid_argument("strands: needs 0 <= other <= total and a strand error of one half at most");
            if (std::floor(total(i)) != total(i) || std::floor(other(i)) != other(i))
                throw std::invalid_argument("strands: a number of fragments is whole");
            if (!(sigma == 0.0 || (sigma > 0.0 && (kappa(i) < 0.0 || sigma * sigma < kappa(i) * (1.0 - kappa(i))))))
                throw std::invalid_argument("strands: no share of that mean scatters so far");
        }
    }

    template <class R>
    R pair_loglik(const Vec& theta, double in_full) {
        check(theta);
        if (!(in_full >= 0.0 && in_full <= 1.0)) throw std::invalid_argument("PlaceEvidence: in_full lies in [0, 1]");
        nb::gil_scoped_release release;
        return places::pair_loglik<R>(at_.layout, seen_, uncaptured(in_full), at_bait(theta), theta.data(), in_full, at_.pool);
    }

    // What no number of the model moves is computed once, when it is first needed, and what the bait alone moves is
    // kept until it does: most of a fit's steps hold it where it is.
    const places::Array& uncaptured(double in_full) {
        places::Array& bare = uncaptured_[in_full];
        if (bare == nullptr) bare = places::uncaptured(at_.layout, seen_, in_full, at_.pool);
        return bare;
    }
    const places::AtBait& at_bait(const Vec& theta) {
        at_bait_.move(at_.layout, at_.lengths, at_.overlaps(), seen_, theta(places::BAIT), at_.pool);
        return at_bait_;
    }

    CapturePlaces& at_;
    places::Observed seen_;
    std::map<double, places::Array> uncaptured_;  // by how far the counts are taken in full
    places::AtBait at_bait_;
};

double likeliest_share(Vec log_odds, Vec weight, int n_threads) {
    const int64_t n = static_cast<int64_t>(log_odds.shape(0));
    if (weight.shape(0) != log_odds.shape(0)) throw std::invalid_argument("likeliest_share: one weight an object");
    nb::gil_scoped_release release;
    rigel::ThreadPool pool(threads_for(n_threads, n));
    return places::likeliest_share(log_odds.data(), weight.data(), n, pool);
}

using Index = rigel::Array1<int64_t>;

nb::object chance_together(Vec log_odds, double share, Index first, Index second, Vec agree, int n_threads) {
    const int64_t n = static_cast<int64_t>(log_odds.shape(0)), links = static_cast<int64_t>(first.shape(0));
    if (static_cast<int64_t>(second.shape(0)) != links || static_cast<int64_t>(agree.shape(0)) != links)
        throw std::invalid_argument("chance_together: first, second and agree must have one entry a link");
    if (!(share > 0.0 && share < 1.0)) throw std::invalid_argument("chance_together: the share must lie inside (0, 1)");
    if (n > INT32_MAX) throw std::invalid_argument("chance_together: too many objects");
    for (int64_t i = 0; i < n; ++i)
        if (!std::isfinite(log_odds(i))) throw std::invalid_argument("chance_together: the evidence must be finite");
    for (int64_t l = 0; l < links; ++l)
        if (!(first(l) >= 0 && first(l) < n && second(l) >= 0 && second(l) < n && agree(l) >= 0.0 && agree(l) <= 1.0))
            throw std::invalid_argument("chance_together: a link must join two objects at a chance in [0, 1]");
    std::vector<double> chance;
    {
        nb::gil_scoped_release release;
        rigel::ThreadPool pool(threads_for(n_threads, n));
        chance = places::chance_together(log_odds.data(), n, share, first.data(), second.data(), agree.data(), links,
                                         pool);
    }
    return rigel::vec_to_ndarray(std::move(chance));
}

// The log of a product of ratios Γ(x + k)/Γ(x), by Stirling's series, which leaves out less than 1e-9 from x = 8 on. A
// smaller x is taken eight steps up. Written in k/x, so that it is as exact where x is huge.
struct Rising {
    double sum = 0.0, above = 1.0, below = 1.0;
    void add(double x, double k) {
        if (x < 8.0) {
            for (int i = 0; i < 8; ++i) {
                above *= x + k + i;
                below *= x + i;
            }
            x += 8.0;
        }
        const auto rest = [](double v) { return (1.0 / 12.0 - (1.0 / 360.0 - 1.0 / (1260.0 * v * v)) / (v * v)) / v; };
        sum += k * std::log(x) + (x + k - 0.5) * std::log1p(k / x) - k + rest(x + k) - rest(x);
    }
    double log() const { return above == below ? sum : sum - std::log(above / below); }
};

nb::object split_log_likelihood(Vec first, Vec second, Vec low, Vec high, Vec ratio, double size,
                                rigel::Array1<int64_t> of, size_t n_sets, Vec weight) {
    const size_t n = first.shape(0);
    for (const Vec* v : {&second, &low, &high, &ratio, &weight})
        if (v->shape(0) != n) throw std::invalid_argument("split_log_likelihood: every array must have one entry a pair");
    if (of.shape(0) != n) throw std::invalid_argument("split_log_likelihood: every pair belongs to a set");
    if (!(size > 0.0 && std::isfinite(size))) throw std::invalid_argument("split_log_likelihood: size must be positive");
    for (size_t i = 0; i < n; ++i) {
        if (of(i) < 0 || static_cast<size_t>(of(i)) >= n_sets)
            throw std::invalid_argument("split_log_likelihood: a pair's set lies past the last");
        if (!(first(i) >= 0.0 && std::isfinite(first(i)) && second(i) >= 0.0 && std::isfinite(second(i))))
            throw std::invalid_argument("split_log_likelihood: counts must be finite and non-negative");
        if (std::isnan(low(i)) || std::isnan(high(i)) || low(i) > high(i))
            throw std::invalid_argument("split_log_likelihood: low must not exceed high");
    }
    places::Array sum(new double[n_sets]());
    {
        nb::gil_scoped_release release;
        // past the root of what a double holds a ratio is taken for that, so that its odds times the size are a number
        const double most = 0.5 * std::log(std::numeric_limits<double>::max());
        for (size_t i = 0; i < n; ++i) {
            if (!(first(i) + second(i) > 0.0)) continue;
            Rising whole;
            whole.add(size, first(i) + second(i));
            const auto split = [&](double log_ratio) {
                const double odds = std::exp(std::clamp(log_ratio, -most, most));
                Rising parts;
                parts.add(size * (odds / (1.0 + odds)), first(i));
                parts.add(size / (1.0 + odds), second(i));
                return parts.log() - whole.log();
            };
            const double beyond = (low(i) == high(i))
                                      ? std::abs(ratio(i))
                                      : std::max(std::abs(ratio(i)) - (high(i) - low(i)), 0.0);
            const double seen = std::clamp(std::log(first(i) / second(i)), low(i), high(i));
            double value;
            if (beyond == 0.0 && (low(i) == high(i) || !std::isfinite(low(i)) || !std::isfinite(high(i)))) {
                value = split(seen);
            } else {
                const double near = ratio(i) > 0.0 ? high(i) : low(i);
                value = split(near + std::copysign(beyond, ratio(i)));
                if (seen != near) value += split(seen) - split(near);
            }
            sum[of(i)] += weight(i) * value;
        }
    }
    return owned(std::move(sum), {n_sets});
}

// Sets of which each is as it was `read`, or `alike` where that was an error, or of some `other` kind: the likelihoods of
// the three, over the largest of them.
struct ThreeKinds {
    std::vector<double> read, alike, other;
    double most = 0.0;  // the logs of the largest, summed

    ThreeKinds(const Vec& log_read, const Vec& log_alike, const Vec& log_other) {
        for (size_t i = 0; i < log_read.shape(0); ++i) {
            const double top = std::max({log_read(i), log_alike(i), log_other(i)});
            if (std::isfinite(top)) {
                add(std::exp(log_read(i) - top), std::exp(log_alike(i) - top), std::exp(log_other(i) - top));
            } else {
                add(1.0, 1.0, 1.0);
            }
            most += top;
        }
        while (read.size() % rigel::LANES != 0) add(1.0, 1.0, 1.0);  // a set that shows nothing
    }

    // The log likelihood where a share `wrong` of the readings are errors and a share of the sets, the likeliest, is of the
    // other kind. The sum is concave in that share, so its slope falls, and Newton's steps are kept between the shares that
    // are known to be too low and too high. `share` is where they start and where they end.
    double log_likelihood(double wrong, double& share) const {
        for (double low = -1.0, high = 2.0;;) {
            const auto [slope, bend] = slope_at(wrong, share);
            if (bend == 0.0) break;  // sets that show nothing leave the sum flat
            const double step = slope / bend;
            if (step * step * bend < 1e-10) break;  // near its peak the sum is a parabola, and half of this is left
            (slope > 0.0 ? low : high) = share;
            const double next = std::clamp(share + step, 0.0, 1.0);
            share = low < next && next < high ? next : 0.5 * (std::max(low, 0.0) + std::min(high, 1.0));
            if (!(low < share && share < high)) break;  // two neighbouring doubles, or an end of the range
        }
        double sum = most, product = 1.0;
        for (size_t i = 0; i < read.size(); ++i) {
            const double v = read[i] + wrong * (alike[i] - read[i]);
            // at the likeliest share no factor is so small that it could underflow the product
            if ((product *= v + share * (other[i] - v)) < 1e-150) sum += std::log(product), product = 1.0;
        }
        return sum + std::log(product);
    }

  private:
    void add(double r, double a, double o) { read.push_back(r), alike.push_back(a), other.push_back(o); }

    // The slope of that log likelihood in the share of the other kind, and what it falls by.
    std::pair<double, double> slope_at(double wrong, double share) const {
        rigel::Lanes<> slope{}, bend{};
        for (size_t i = 0; i < read.size(); i += rigel::LANES) {
            const auto r = rigel::load(&read[i]), v = r + wrong * (rigel::load(&alike[i]) - r);
            const auto more = rigel::load(&other[i]) - v, part = more / (v + share * more);
            slope += part, bend += part * part;
        }
        return {slope[0] + slope[1], bend[0] + bend[1]};
    }
};

nb::tuple mixed_log_likelihood(Vec read, Vec alike, Vec other, Vec node, Vec weight, double depth) {
    const size_t k = node.shape(0);
    if (alike.shape(0) != read.shape(0) || other.shape(0) != read.shape(0))
        throw std::invalid_argument("mixed_log_likelihood: each set has three likelihoods");
    if (k < 4 || weight.shape(0) != k) throw std::invalid_argument("mixed_log_likelihood: four nodes or more, each with a weight");
    if (!(std::isfinite(depth) && depth > 0.0))
        throw std::invalid_argument("mixed_log_likelihood: depth must be finite and positive");
    for (size_t j = 0; j < k; ++j)
        if (!(node(j) >= 0.0 && node(j) <= 1.0 && std::isfinite(weight(j)) && weight(j) >= 0.0))
            throw std::invalid_argument("mixed_log_likelihood: nodes must lie in [0, 1] with finite non-negative weights");
    double whole = 0.0, right = 0.0;
    {
        nb::gil_scoped_release release;
        const ThreeKinds sets(read, alike, other);
        std::vector<double> logs(k);
        double low = 0.0, high = 1.0, share = 1.0 / static_cast<double>(sets.read.size() + 1);
        const auto wrong = [&](size_t j) { return low + (high - low) * node(j); };
        for (;;) {
            for (size_t j = 0; j < k; ++j) logs[j] = sets.log_likelihood(wrong(j), share) + std::log(2.0 * (1.0 - wrong(j)));
            const double top = *std::max_element(logs.begin(), logs.end());
            if (!std::isfinite(top)) {
                whole = top;
                right = 0.5;
                break;
            }
            size_t first = 0, last = k - 1;
            while (first < k && logs[first] < top - depth) ++first;
            while (last > first && logs[last] < top - depth) --last;
            const double from = first > 1 ? wrong(first - 1) : low;
            const double to = last + 2 < k ? wrong(last + 1) : high;
            if ((first <= 1 && last + 2 >= k) || !(from > low || to < high)) {
                for (size_t j = 0; j < k; ++j) {
                    const double held = weight(j) * std::exp(logs[j] - top);
                    whole += held, right += held * (1.0 - wrong(j));
                }
                right = whole > 0.0 ? right / whole : 0.5;
                whole = top + std::log(whole * (high - low));
                break;
            }
            low = from, high = to;
        }
    }
    return nb::make_tuple(whole, right);
}

}  // namespace

void bind_capture_places(nb::module_& m) {
    nb::class_<CapturePlaces>(m, "CapturePlaces",
                              "How one library's gDNA fragments lie on the target bases around its regions and "
                              "boundaries. Every array is regions first, then boundaries.")
        .def(nb::init<rigel::Array1<int32_t>, rigel::Array1<int64_t>, rigel::Array1<int64_t>, rigel::Array1<bool>, Vec,
                      int>(),
             nb::arg("ref_id"), nb::arg("start"), nb::arg("end"), nb::arg("target"), nb::arg("fl_pmf"),
             nb::arg("n_threads") = 1)
        .def_prop_ro("n_threads", [](const CapturePlaces& self) { return self.pool.n_threads(); },
                     "The threads it works on: no more than there are chunks of regions.")
        .def_prop_ro("longest_fragment", [](const CapturePlaces& self) { return self.lengths.W; },
                     "The longest fragment the length law gives any chance.")
        .def("target_share", &CapturePlaces::target_share, nb::arg("bait"),
             "(share, slope): each object's E[min(target bases in its fragment, bait)] / bait and the slope in bait.")
        .def("touching", &CapturePlaces::touching,
             "Each target region's chance that a fragment it holds whole shares a base with one that crosses its end, 1 "
             "where it can hold none; 0 off the target.");
    nb::class_<PlaceEvidence>(m, "PlaceEvidence", "One library's gDNA counts read against what surrounds each object.")
        .def(nb::init<CapturePlaces&, Vec, Vec, Vec, Vec, double, double>(), nb::keep_alive<1, 2>(),
             nb::arg("places"), nb::arg("count"), nb::arg("mean"), nb::arg("error"), nb::arg("weight"), nb::arg("scatter"),
             nb::arg("elsewhere"))
        .def("known_count", &PlaceEvidence::known_count,
             "The gDNA fragments that are known to hold each object's target bases: its own, and those around it.")
        .def("loglik", &PlaceEvidence::loglik, nb::arg("theta"), nb::arg("in_full") = 0.0,
             "(value, gradient) of how well the surroundings predict every object's count, at theta = (log X, V, the "
             "shared part of V, q, log pi, the bait as a share of the longest fragment). in_full: how far, from 0 to 1, "
             "each count is taken in full, as the solve assigned it, whatever its error.")
        .def("value", &PlaceEvidence::value, nb::arg("theta"), nb::arg("in_full") = 0.0, "The value of loglik alone.")
        .def("posterior", &PlaceEvidence::posterior, nb::arg("theta"),
             "(chance, shape, rate), two rows an array: of each object being captured as what surrounds it is, and by "
             "itself, with the Gamma of its efficiency.")
        .def("assigned_chance", &PlaceEvidence::assigned_chance, nb::arg("theta"),
             "The chances of posterior with each count taken in full, whatever its error.")
        .def("own_evidence", &PlaceEvidence::own_evidence, nb::arg("theta"), nb::arg("total"), nb::arg("other"),
             nb::arg("kappa"), nb::arg("sigma"), nb::arg("share"),
             "(log_odds, by_strands, gdna, error): the evidence of each object's own fragments for its capture at theta, "
             "in nats (how much likelier they are if it is captured than if it is not), that of its assigned count or of "
             "its strands, whichever supports capture more, and that of its strands by themselves; the gDNA that its "
             "strands leave it if it is captured, and the standard error of its log. total: its unspliced fragments; "
             "other: those on the column its RNA reaches only by the strand error, whose mean is kappa and whose "
             "standard deviation from place to place is sigma, or on the lesser column where kappa < 0, for RNA of both "
             "strands; share: how many of the other objects hold unannotated RNA of the other strand. 0 where no gDNA is "
             "expected or no target base can be held.")
        .def("posterior_by_strands", &PlaceEvidence::posterior_by_strands, nb::arg("theta"), nb::arg("total"),
             nb::arg("other"), nb::arg("kappa"), nb::arg("sigma"), nb::arg("share"),
             "(chance, shape, rate) as posterior gives them, of an object that is captured, by its strands in place of "
             "the count assigned to it. The arguments are those of own_evidence.");
    m.def("likeliest_share", &likeliest_share, nb::arg("log_odds"), nb::arg("weight"), nb::arg("n_threads") = 1,
          "The likeliest share of a set of objects that follow the second of two laws, under which each is likelier than "
          "under the first by log_odds (nats). Each counts as far as its weight, with one object certain to follow each "
          "law besides.");
    m.def("chance_together", &chance_together, nb::arg("log_odds"), nb::arg("share"), nb::arg("first"), nb::arg("second"),
          nb::arg("agree"), nb::arg("n_threads") = 1,
          "The chance that each object is captured, inferred jointly from the evidence of every one's own fragments "
          "(log_odds, in nats) and the links between them: two linked objects are captured alike with the chance agree, "
          "1 being certainty, else each at the share by itself. Exact on the forest of the links that close no loop, "
          "taken in the order given.");
    m.def("split_log_likelihood", &split_log_likelihood, nb::arg("first"), nb::arg("second"), nb::arg("low"),
          nb::arg("high"), nb::arg("ratio"), nb::arg("size"), nb::arg("of"), nb::arg("n_sets"), nb::arg("weight"),
          "The log likelihood of how the fragments of many pairs of places split into first and second, summed over the "
          "pairs of each set, which `of` names, each times its weight: beta-binomial, the two shapes size together. The "
          "log of their ratio is `ratio` beyond one that is known to lie from low to high alone. Where that is a range, "
          "a pair has its likelihood at a ratio of 0 and the best one of the range, and what the ratio adds is read "
          "between the end of the range that lies nearest to it and the nearest one of the range moved by it. Without the "
          "binomial coefficients, which do not depend on it.");
    m.def("mixed_log_likelihood", &mixed_log_likelihood, nb::arg("read"), nb::arg("alike"), nb::arg("other"),
          nb::arg("node"), nb::arg("weight"), nb::arg("depth"),
          "(log likelihood, mean) of sets that are each as `read`, or `alike` where that was an error, or of "
          "some `other` kind, given the log likelihoods of the three. The share m of the errors is integrated out with the "
          "density 2(1 - m), and the share of the other kind is the likeliest at every m. The mean is that of 1 - m. "
          "`node` and `weight` are a rule on [0, 1], laid over the part of the range where the integrand is within `depth` "
          "nats of its largest value.");
}
