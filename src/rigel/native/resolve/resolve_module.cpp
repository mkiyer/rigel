// resolve_module.cpp — the rigel._resolve_impl module: the FragmentResolver the index builds and the scan reads.
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "constants.h"
#include "ndarray_util.h"
#include "resolve/fragment_resolver.h"
#include "testing/bind_testing.h"

namespace nb = nanobind;
using rigel::FragmentResolver;

namespace {

using Signed = rigel::Array1<int32_t>;
using Unsigned = rigel::Array1<uint32_t>;

template <class T>
rigel::IndexColumn<T> view(const rigel::Array1<T>& column) {
    if (column.size() && reinterpret_cast<uintptr_t>(column.data()) % alignof(T))
        throw std::invalid_argument("unaligned resolver column");
    return {column.data(), column.size()};
}

void build_overlap_index(FragmentResolver& resolver, const std::vector<std::string>& refs, const Signed& starts,
                         const Signed& ends, const Signed& iv_types, const Signed& data, const Signed& offsets) {
    resolver.build_overlap_index(refs, view(starts), view(ends), view(iv_types), view(data), view(offsets));
}

void build_sj_map(FragmentResolver& resolver, const std::vector<std::string>& refs, const Signed& starts,
                  const Signed& ends, const Signed& strands, const Signed& data, const Signed& offsets,
                  const Signed& left, const Signed& right, const Unsigned& agree_left, const Unsigned& agree_right) {
    resolver.build_sj_map(refs, view(starts), view(ends), view(strands), view(data), view(offsets), view(left),
                          view(right), view(agree_left), view(agree_right));
}

void build_exon_index(FragmentResolver& resolver, const Signed& offsets, const Signed& starts, const Signed& ends) {
    resolver.build_exon_index(view(offsets), view(starts), view(ends));
}

void set_unobservable_runs(FragmentResolver& resolver, const Signed& offsets, const Signed& starts, const Signed& ends) {
    resolver.set_unobservable_runs(view(offsets), view(starts), view(ends));
}

}  // namespace

NB_MODULE(_resolve_impl, m) {
    m.doc() = "C++ fragment resolution kernel for rigel (nanobind).";

    nb::class_<FragmentResolver>(m, "FragmentResolver")
        .def(nb::init<>(), "Create an empty resolve context.")
        .def("set_ref_names", &FragmentResolver::set_ref_names, nb::arg("ref_names"),
             "Install the ref-name -> ID space in canonical index.ref_names order.\n\n"
             "Call it first, so the resolver's ref ids match index.ref_name_to_id\n"
             "(the space used by t_df, region_df and the calibration accumulator\n"
             "partition). The builders refuse a reference it did not install.")
        .def("build_overlap_index", &build_overlap_index, nb::arg("refs"), nb::arg("starts").noconvert(),
             nb::arg("ends").noconvert(), nb::arg("iv_types").noconvert(), nb::arg("tset_data").noconvert(),
             nb::arg("tset_offsets").noconvert(),
             "Build the main overlap interval index from collapsed data.\n\n"
             "Raises ValueError for an interval on a reference set_ref_names did not install.")
        .def("build_sj_map", &build_sj_map, nb::arg("refs"), nb::arg("starts").noconvert(),
             nb::arg("ends").noconvert(),
             nb::arg("strands").noconvert(), nb::arg("tset_data").noconvert(),
             nb::arg("tset_offsets").noconvert(), nb::arg("microhomology_left").noconvert(),
             nb::arg("microhomology_right").noconvert(), nb::arg("agreement_left").noconvert(),
             nb::arg("agreement_right").noconvert(),
             "Build the splice-junction exact-match lookup map, with each junction's microhomology and agreement.\n\n"
             "Raises ValueError for a junction on a reference set_ref_names did not install.")
        .def("set_metadata", &FragmentResolver::set_metadata, nb::arg("n_transcripts"),
             "Set the transcript count, which sizes each scan worker's scratch.")
        .def("set_transcript_strands",
             [](FragmentResolver& r, const Signed& v) { r.set_transcript_strands(view(v)); },
             nb::arg("t_strand").noconvert(),
             "Set per-transcript strand array (direct lookup, no gene indirection).")
        .def("set_nascent_parent_index",
             [](FragmentResolver& r, const Signed& v) { r.set_nascent_parent_index(view(v)); },
             nb::arg("nascent_parent").noconvert(),
             "Set each transcript's synthetic nascent span (int32; -1 = none).\n"
             "Nascent-span candidates are derived from annotated-transcript hits\n"
             "during resolution; synthetics are not in cgranges.")
        .def("build_exon_index", &build_exon_index, nb::arg("offsets").noconvert(), nb::arg("starts").noconvert(),
             nb::arg("ends").noconvert(),
             "Build the per-transcript exon CSR: each candidate's introns, for its path and its length.")
        .def("set_unobservable_runs", &set_unobservable_runs, nb::arg("offsets").noconvert(),
             nb::arg("starts").noconvert(), nb::arg("ends").noconvert(),
             "Install the per-reference unobservable mask runs (CSR, sorted disjoint [start, end) per ref_id).")
        .def("intersects_unobservable", &FragmentResolver::intersects_unobservable, nb::arg("ref_id"), nb::arg("lo"),
             nb::arg("hi"), "Return True if [lo, hi) on ref_id intersects any installed unobservable run.");

    m.attr("MIN_INTRON") = rigel::MIN_INTRON;
    rigel::bind_testing(m.def_submodule("testing", "The resolver's test seams; production never imports them."));
}
