// testing/bam.cpp — rigel._bam_impl.testing: the read-outs the parity gates take from an accumulator and the
// accumulator set the multimapper offer is held to, and the scan's splice labels.
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>

#include "calibration/exact_weight.h"
#include "scan/accumulator_python.h"
#include "scan/annotation_writer.h"
#include "scan/labels.h"
#include "testing/bind_testing.h"

namespace nb = nanobind;

namespace rigel {
namespace {

using accumulator::Accumulator;
using accumulator::AccumulatorSet;
using accumulator::DeferredBank;
using accumulator::DeferredFragments;

/// The production Accumulator with what only the gates read: its counters, its census, its held bank in canonical
/// order, its region lookup, and the per-worker merge.
struct InspectedAccumulator : Accumulator {
    using Accumulator::Accumulator;
};

void bind_inspected_accumulator(nb::module_& m) {
    nb::class_<InspectedAccumulator, Accumulator>(m, "Accumulator")
        .def("__init__",
             [](InspectedAccumulator* self, Array1<int64_t> region_bounds, Array1<uint8_t> region_types,
                int max_length, int32_t ref) {
                 new (self) InspectedAccumulator(
                     std::vector<int64_t>(region_bounds.data(), region_bounds.data() + region_bounds.shape(0)),
                     std::vector<uint8_t>(region_types.data(), region_types.data() + region_types.shape(0)),
                     max_length, ref);
             },
             nb::arg("region_bounds"), nb::arg("region_types"), nb::arg("max_length"), nb::arg("ref"))
        .def_prop_ro("qc", [](const InspectedAccumulator& a) { return qc_dict(a.counters()); })
        // Keyed by the specification's `GapResolution` values, so the gate compares dicts directly.
        .def_prop_ro("gap_resolution", [](const InspectedAccumulator& a) { return gap_census_dict(a.gap_census()); })
        // Copied, not viewed, because `canonicalise` may replace the vectors on the next call and a view would dangle.
        .def_prop_ro("deferred", [](InspectedAccumulator& a) { return deferred_dict(a.deferred_canonical()); })
        .def("region_of_pos", [](const InspectedAccumulator& a, int64_t pos) { return a.region_of_pos(pos); },
             nb::arg("pos"))
        // The parallel scan's per-worker merge, so the determinism contract can be tested directly: shard one corpus K
        // ways, merge, and compare with the unsharded run.
        .def("merge_from",
             [](InspectedAccumulator& a, const InspectedAccumulator& other) { a.merge_from(other); },
             nb::arg("other"));
}

/// The accumulator set, built from the flat partition as the scanner builds its own: `at(ref)` hands out each
/// reference's accumulator, and `deferred` / `qc` / `gap_resolution` are the union the payload exports.
void bind_accumulator_set(nb::module_& m) {
    nb::class_<AccumulatorSet>(m, "AccumulatorSet")
        .def("__init__",
             [](AccumulatorSet* self, Array1<int64_t> region_bounds, Array1<int64_t> ref_region_bound_offsets,
                Array1<uint8_t> region_types, int max_length) {
                 if (ref_region_bound_offsets.shape(0) == 0) {
                     throw std::invalid_argument(
                         "AccumulatorSet: ref_region_bound_offsets must have at least one element");
                 }
                 new (self) AccumulatorSet(region_bounds.data(), region_bounds.shape(0),
                                           ref_region_bound_offsets.data(), ref_region_bound_offsets.shape(0) - 1,
                                           region_types.data(), region_types.shape(0), max_length);
             },
             nb::arg("region_bounds"), nb::arg("ref_region_bound_offsets"), nb::arg("region_types"),
             nb::arg("max_length"))
        .def("set_sj",
             [](AccumulatorSet& s, Array1<int64_t> offsets, Array1<int64_t> boundary_right,
                Array1<int8_t> sj_strand, Array1<int64_t> ref_region_bound_offsets) {
                 if (boundary_right.shape(0) != sj_strand.shape(0)) {
                     throw std::invalid_argument(
                         "AccumulatorSet.set_sj: boundary_right and sj_strand must have equal length");
                 }
                 if (ref_region_bound_offsets.shape(0) != static_cast<size_t>(s.n_refs()) + 1) {
                     throw std::invalid_argument(
                         "AccumulatorSet.set_sj: ref_region_bound_offsets must have length n_refs + 1");
                 }
                 s.set_sj(offsets.data(), offsets.shape(0), boundary_right.data(), sj_strand.data(),
                          sj_strand.shape(0), ref_region_bound_offsets.data());
             },
             nb::arg("offsets"), nb::arg("boundary_right"), nb::arg("sj_strand"), nb::arg("ref_region_bound_offsets"))
        .def_prop_ro("n_refs", &AccumulatorSet::n_refs)
        .def("at", [](AccumulatorSet& s, int32_t ref) -> Accumulator& { return s.at(ref); }, nb::arg("ref"),
             nb::rv_policy::reference_internal)
        // One fragment with every placement it aligned to; each placement reads attributes off whatever it is handed
        // (`ref`, `start`, `end`, `align_strand`, `sj_strand`, `observed_introns`, `hypotheses`, `nm`, `clip`), so the
        // gate passes the specification's own `Placement` objects. Returns the QC key the offer incremented.
        .def("offer",
             [](AccumulatorSet& s, nb::iterable placements) {
                 static thread_local accumulator::OfferScratch offer_scratch;
                 // One pass over `placements`, as over each placement's hypotheses, so a one-shot iterable offers the
                 // same fragment as a list. The `Placement`s are taken after the loop, once `marshalled` has stopped
                 // growing; a move keeps each storage's fragment valid.
                 std::vector<accumulator::OfferedStorage> marshalled;
                 std::vector<int32_t> refs;
                 for (nb::handle p : placements) {
                     marshal_fragment(marshalled.emplace_back(), nb::cast<int64_t>(nb::getattr(p, "start")),
                                      nb::cast<int64_t>(nb::getattr(p, "end")),
                                      nb::cast<nb::iterable>(nb::getattr(p, "observed_introns")),
                                      nb::cast<int32_t>(nb::getattr(p, "align_strand")),
                                      nb::cast<int32_t>(nb::getattr(p, "sj_strand")), nb::getattr(p, "hypotheses"),
                                      nb::cast<int32_t>(nb::getattr(p, "nm")), nb::cast<int32_t>(nb::getattr(p, "clip")));
                     refs.push_back(nb::cast<int32_t>(nb::getattr(p, "ref")));
                 }
                 std::vector<accumulator::Placement> pls;
                 pls.reserve(marshalled.size());
                 for (size_t i = 0; i < marshalled.size(); ++i) pls.push_back({refs[i], marshalled[i].offered()});
                 return std::string(accumulator::outcome_key(s.offer(pls.data(), pls.size(), offer_scratch)));
             },
             nb::arg("placements"))
        .def_prop_ro("deferred", [](AccumulatorSet& s) { return deferred_dict(s.total_deferred()); })
        .def_prop_ro("qc", [](const AccumulatorSet& s) { return qc_dict(s.total_counters()); })
        .def_prop_ro("gap_resolution", [](const AccumulatorSet& s) { return gap_census_dict(s.total_gap_census()); });
}

/// A bank of `n_parts` parts of one record each, as the scan hands over one part per worker per reference, ordered on
/// `n_threads` threads. Each holds a fragment held on its gap, one placement read as contiguous or as spliced over one
/// implied intron. The record that comes `r`-th in the canonical order starts at `100 * (r / copies + 1)` with
/// `r % copies` mismatches, so `copies` records at one placement differ in those alone, and part `i` holds the one
/// `i * step % n_parts` from the end: with a step of 1 the canonical order reverses the parts.
DeferredBank deferred_bank_of_parts(int64_t n_parts, int n_threads, int64_t copies, int64_t step) {
    if (n_parts < 0) {
        throw std::invalid_argument("deferred_bank_of_parts: n_parts must be non-negative");
    }
    if (copies < 1 || step < 1) throw std::invalid_argument("deferred_bank_of_parts: copies and step must be positive");
    if (n_parts > (INT32_MAX - 60) / 100)
        throw std::overflow_error("deferred_bank_of_parts: implied intron exceeds int32");
    std::vector<DeferredFragments> parts(static_cast<size_t>(n_parts));
    for (int64_t i = 0; i < n_parts; ++i) {
        DeferredFragments& part = parts[static_cast<size_t>(i)];
        const int64_t r = n_parts - 1 - i * step % n_parts;
        const int32_t start = static_cast<int32_t>(100 * (r / copies + 1));
        part.ref.push_back(0);
        part.start.push_back(start);
        part.end.push_back(int64_t{start} + 90);
        part.align_strand.push_back(0);
        part.sj_strand.push_back(0);
        part.observed_intron_offsets.push_back(0);
        part.hypothesis_offsets.push_back(2);
        part.hypothesis_sj_strand.insert(part.hypothesis_sj_strand.end(), {0, 0});
        part.hypothesis_intron_offsets.insert(part.hypothesis_intron_offsets.end(), {0, 1});
        part.hypothesis_introns.insert(part.hypothesis_introns.end(), {start + 30, start + 60});
        part.nm.push_back(static_cast<uint16_t>(r % copies));
        part.clip.push_back(0);
        part.close_record();
    }
    return DeferredBank(std::move(parts), n_threads);
}

}  // namespace

void bind_testing(nb::module_ m) {
    m.def("sum_scan_weights", [](nb::iterable weights) {
        accumulator::ExactWeight sum;
        for (nb::handle w : weights) sum.add(nb::cast<double>(w));
        return sum.value();
    });
    bind_inspected_accumulator(m);
    bind_accumulator_set(m);
    m.def("deferred_bank_of_parts", &deferred_bank_of_parts, nb::arg("n_parts"), nb::arg("n_threads") = 1,
          nb::arg("copies") = 1, nb::arg("step") = 1);
    // The label a `SpliceType` code takes in the census keys and the ZS tag
    m.def("splice_type_label", [](int32_t code) { return std::string(splice_type_label(code)); }, nb::arg("code"));
    // FragIdIndex lookup seam: returns (mode_name, row_indices) for testing dense32/dense64/sparse paths.
    m.def(
        "frag_id_index_lookup",
        [](Array1<int64_t> frag_ids, Array1<int64_t> queries, int64_t max_dense32_rows) {
            auto [mode, rows] = frag_id_index_lookup(frag_ids.data(), static_cast<int64_t>(frag_ids.shape(0)),
                                                     queries.data(), static_cast<int64_t>(queries.shape(0)),
                                                     max_dense32_rows);
            return nb::make_tuple(std::move(mode), vec_to_ndarray(std::move(rows)));
        },
        nb::arg("frag_ids"), nb::arg("queries"),
        nb::arg("max_dense32_rows") = static_cast<int64_t>(std::numeric_limits<int32_t>::max()));
}

}  // namespace rigel
