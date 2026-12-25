// capture_places.cpp — the binding of capture_places.h: `CapturePlaces`, one library's regions, target and gDNA length
// law, and what the gDNA around every object says of it.

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "capture_places.h"
#include "ndarray_util.h"

namespace nb = nanobind;
namespace places = rigel::places;

namespace {

using Vec = rigel::Array1<double>;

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
        std::vector<double> share(n_objects()), slope(n_objects());
        {
            nb::gil_scoped_release release;
            places::target_shares(layout, lengths, bait, share.data(), slope.data(), pool);
        }
        return nb::make_tuple(rigel::vec_to_ndarray(std::move(share)), rigel::vec_to_ndarray(std::move(slope)));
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
    PlaceEvidence(CapturePlaces& at, Vec k, Vec mean, Vec error, Vec weight, double scatter, double elsewhere) : at_(at) {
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

    nb::object loglik(Vec theta) {
        check(theta);
        std::vector<double> grad(places::N_PARAM);
        double value;
        {
            nb::gil_scoped_release release;
            value = places::pair_loglik(at_.layout, at_.lengths, at_.overlaps(), seen_, theta.data(), grad.data(),
                                        at_.pool);
        }
        return nb::make_tuple(value, rigel::vec_to_ndarray(std::move(grad)));
    }

    nb::object posterior(Vec theta) {
        check(theta);
        const size_t n = seen_.k.size();
        std::vector<double> chance(2 * n), shape(2 * n), rate(2 * n);
        {
            nb::gil_scoped_release release;
            places::posterior(at_.layout, at_.lengths, at_.overlaps(), seen_, theta.data(), chance.data(), shape.data(),
                              rate.data(), at_.pool);
        }
        return nb::make_tuple(rigel::vec_to_ndarray(std::move(chance), {2, n}),
                              rigel::vec_to_ndarray(std::move(shape), {2, n}),
                              rigel::vec_to_ndarray(std::move(rate), {2, n}));
    }

    nb::object own_evidence(Vec theta, Vec total, Vec other, Vec kappa, double sigma) {
        check(theta);
        const size_t n = seen_.k.size();
        for (const Vec* v : {&total, &other, &kappa})
            if (v->shape(0) != n) throw std::invalid_argument("own_evidence: every array must have one entry an object");
        for (size_t i = 0; i < n; ++i) {
            if (!(total(i) >= other(i) && other(i) >= 0.0 && std::isfinite(total(i)) && kappa(i) < 0.5))
                throw std::invalid_argument("own_evidence: needs 0 <= other <= total and a strand error under one half");
            if (std::floor(total(i)) != total(i) || std::floor(other(i)) != other(i))
                throw std::invalid_argument("own_evidence: a number of fragments is whole");
            if (!(sigma == 0.0 || (sigma > 0.0 && (kappa(i) < 0.0 || sigma * sigma < kappa(i) * (1.0 - kappa(i))))))
                throw std::invalid_argument("own_evidence: no share of that mean scatters so far");
        }
        std::vector<double> says(n), shape(n), rate(n);
        {
            nb::gil_scoped_release release;
            places::own_evidence(at_.layout, at_.lengths, at_.overlaps(), seen_, theta.data(), total.data(), other.data(),
                                 kappa.data(), sigma, says.data(), shape.data(), rate.data(), at_.pool);
        }
        return nb::make_tuple(rigel::vec_to_ndarray(std::move(says)), rigel::vec_to_ndarray(std::move(shape)),
                              rigel::vec_to_ndarray(std::move(rate)));
    }

private:
    static void check(const Vec& theta) {
        if (theta.shape(0) != places::N_PARAM) throw std::invalid_argument("PlaceEvidence: six parameters");
        for (size_t i = 0; i < theta.shape(0); ++i)
            if (!std::isfinite(theta(i))) throw std::invalid_argument("PlaceEvidence: every parameter must be finite");
    }

    CapturePlaces& at_;
    places::Observed seen_;
};

using Index = rigel::Array1<int64_t>;

nb::object chance_together(Vec says, double share, Index first, Index second, Vec agree) {
    const int64_t n = static_cast<int64_t>(says.shape(0)), links = static_cast<int64_t>(first.shape(0));
    if (static_cast<int64_t>(second.shape(0)) != links || static_cast<int64_t>(agree.shape(0)) != links)
        throw std::invalid_argument("chance_together: first, second and agree must have one entry a link");
    if (!(share > 0.0 && share < 1.0)) throw std::invalid_argument("chance_together: the share must lie inside (0, 1)");
    if (n > INT32_MAX) throw std::invalid_argument("chance_together: too many objects");
    for (int64_t i = 0; i < n; ++i)
        if (!std::isfinite(says(i))) throw std::invalid_argument("chance_together: the evidence must be finite");
    for (int64_t l = 0; l < links; ++l)
        if (!(first(l) >= 0 && first(l) < n && second(l) >= 0 && second(l) < n && agree(l) >= 0.0 && agree(l) <= 1.0))
            throw std::invalid_argument("chance_together: a link must join two objects at a chance in [0, 1]");
    std::vector<double> chance;
    {
        nb::gil_scoped_release release;
        chance = places::chance_together(says.data(), n, share, first.data(), second.data(), agree.data(), links);
    }
    return rigel::vec_to_ndarray(std::move(chance));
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
             "The gDNA fragments the solve knows to hold each object's target bases: its own, and those around it.")
        .def("loglik", &PlaceEvidence::loglik, nb::arg("theta"),
             "(value, gradient) of how well the surroundings predict every object's count, at theta = (log X, V, the "
             "shared part of V, q, log pi, the bait as a share of the longest fragment).")
        .def("posterior", &PlaceEvidence::posterior, nb::arg("theta"),
             "(chance, shape, rate), two rows an array: of each object being captured as what surrounds it is, and by "
             "itself, with the Gamma of its efficiency.")
        .def("own_evidence", &PlaceEvidence::own_evidence, nb::arg("theta"), nb::arg("total"), nb::arg("other"),
             nb::arg("kappa"), nb::arg("sigma"),
             "(says, shape, rate): what each object's own fragments say for its capture at theta, in nats, its booked "
             "count or its strands where they say more; and the Gamma of its efficiency if it is captured, with the gDNA "
             "its strands then leave. total: its unspliced fragments; other: those on the column its RNA reaches only by "
             "the strand error, whose mean is kappa and whose standard deviation from place to place is sigma, or on the "
             "lesser column where kappa < 0, for RNA of both strands. (0, 1, 1) where no gDNA is expected or no target "
             "base can be held.");
    m.def("chance_together", &chance_together, nb::arg("says"), nb::arg("share"), nb::arg("first"), nb::arg("second"),
          nb::arg("agree"),
          "The chance that each object is captured, given what every one says for itself (nats) and the links between "
          "them: two linked objects are captured alike with the chance agree, 1 being for sure, else each at the share by "
          "itself. Exact on the forest of the links that close no loop, taken in the order given.");
}
