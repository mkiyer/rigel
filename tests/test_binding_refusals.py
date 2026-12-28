"""Inputs the native bindings refuse once, at the boundary, so the loops behind them read unguarded: the scorer's
count matrix (a deterministic count of the wrong shape was skipped silently) and the annotation writer's arrays (their
length was a separate argument, never checked against them)."""

from __future__ import annotations

import numpy as np
import pytest

from rigel.native import (
    BamAnnotationWriter,
    FragmentResolver,
    NativeFragmentScorer,
    StreamingScorer,
)

from _resolution_reference import ListResolver


def _scorer(n_transcripts: int = 2, **prices) -> NativeFragmentScorer:
    one = np.ones(n_transcripts, np.int32)
    prices = {
        "overhang_log_penalty": 0.0,
        "mismatch_log_penalty": 0.0,
        "clip_log_penalty": 0.0,
        **prices,
    }
    return NativeFragmentScorer(
        log_p_sense=0.0,
        log_p_antisense=0.0,
        r1_antisense=False,
        **prices,
        fl_log_prob=None,
        gdna_fl_log_prob=None,
        t_strand_arr=np.ones(n_transcripts, np.int8),
        t_length_arr=100 * one,
        exon_offsets=np.arange(n_transcripts + 1, dtype=np.int32),
        exon_starts=np.zeros(n_transcripts, np.int32),
        exon_ends=100 * one,
        exon_cumsum=np.zeros(n_transcripts, np.int32),
        t_is_synthetic_arr=np.zeros(n_transcripts, np.uint8),
        t_ref_arr=np.zeros(n_transcripts, np.int32),
        pruning_max_ll_delta=10.0,
    )


def test_the_scorer_takes_a_count_matrix_of_one_row_per_transcript_and_six_columns():
    StreamingScorer(_scorer(), np.zeros((2, 6)))


@pytest.mark.parametrize(
    "name", ["overhang_log_penalty", "mismatch_log_penalty", "clip_log_penalty"]
)
@pytest.mark.parametrize("value", [np.nan, 0.5], ids=["nan", "positive"])
def test_the_scorer_refuses_a_price_that_is_no_log_ratio_of_probabilities(name, value):
    """Each price is the log of a probability against a likelier one: at most 0, -inf a gate, never NaN."""
    with pytest.raises(ValueError, match=name):
        _scorer(**{name: value})


@pytest.mark.parametrize("name", ["overhang_log_penalty", "mismatch_log_penalty"])
def test_the_scorer_takes_minus_infinity_as_a_gate(name):
    _scorer(**{name: -np.inf})


@pytest.mark.parametrize("shape", [(2, 5), (3, 6), (1, 6)])
def test_the_scorer_refuses_a_count_matrix_of_another_shape(shape):
    with pytest.raises(ValueError, match="unambig_counts is not"):
        StreamingScorer(_scorer(), np.zeros(shape))


def test_the_writer_refuses_annotation_arrays_of_unequal_length(tmp_path):
    writer = BamAnnotationWriter(FragmentResolver(), "auto", True, True, 1000, 0)
    n = 3
    arrays = [
        np.zeros(n, np.int64),
        np.zeros(n, np.int32),
        np.zeros(n, np.int32),
        np.zeros(n, np.uint8),
        np.zeros(n - 1, np.float32),
        np.zeros(n, np.int8),
        np.zeros(n, np.int32),
        np.zeros(n, np.int32),
        np.zeros(n, np.int32),
    ]
    with pytest.raises(ValueError, match="not one length"):
        writer.write(str(tmp_path / "in.bam"), str(tmp_path / "out.bam"), *arrays, [], [], [])


def test_resolver_pre_build_query_blocks_does_not_crash():
    """Resolving a fragment on a FragmentResolver before build_overlap_index must not dereference a null tree."""
    from types import SimpleNamespace
    from rigel._resolve_impl.testing import resolve_fragment

    resolver = ListResolver()
    resolver.set_ref_names(["chr1"])
    resolver.set_metadata(0)
    frag = SimpleNamespace(exons=[("chr1", 100, 150, 1)], introns=[])
    res = resolve_fragment(resolver, frag, 1000, 0)
    assert res is not None
    assert res.t_inds == frozenset()
    assert res.read_length == 50


def test_resolver_builders_refuse_malformed_csr_and_rebuild_cleanly():
    """build_overlap_index, build_sj_map and build_exon_index validate lengths and CSR invariants, and
    rebuilding build_overlap_index or build_sj_map replaces prior state cleanly."""
    from types import SimpleNamespace
    from rigel._resolve_impl.testing import resolve_fragment

    r = ListResolver()
    r.set_ref_names(["chr1"])

    # build_overlap_index refusals
    with pytest.raises(ValueError):
        r.build_overlap_index(["chr1"], [0, 10], [20], [0], [0], [0, 1])
    with pytest.raises(ValueError):
        r.build_overlap_index(["chr1"], [0], [20], [0], [0], [0])  # offsets len != n + 1
    with pytest.raises(ValueError):
        r.build_overlap_index(["chr1"], [0], [20], [0], [0], [1, 1])  # non-zero start offset
    with pytest.raises(ValueError):
        r.build_overlap_index(
            ["chr1", "chr1"], [0, 10], [20, 30], [0, 0], [0, 1], [0, 2, 1]
        )  # decreasing
    with pytest.raises(ValueError):
        r.build_overlap_index(["chr1"], [0], [20], [0], [0], [0, 2])  # offset past data
    with pytest.raises(ValueError):
        r.build_overlap_index(["chr1"], [-1], [20], [0], [0], [0, 1])  # negative start
    with pytest.raises(ValueError):
        r.build_overlap_index(["chr1"], [20], [10], [0], [0], [0, 1])  # start > end
    with pytest.raises(ValueError):
        r.build_overlap_index(["chr1"], [0], [20], [0], [-1], [0, 1])  # negative t_idx

    # build_sj_map refusals
    with pytest.raises(ValueError):
        r.build_sj_map(["chr1"], [10, 20], [30], [1], [0], [0, 1], [0], [0], [0], [0])
    with pytest.raises(ValueError):
        r.build_sj_map(["chr1"], [10], [30], [1], [0], [0], [0], [0], [0], [0])
    with pytest.raises(ValueError):
        r.build_sj_map(
            ["chr1", "chr1"],
            [10, 20],
            [30, 40],
            [1, 1],
            [0, 1],
            [0, 2, 1],
            [0, 0],
            [0, 0],
            [0, 0],
            [0, 0],
        )
    with pytest.raises(ValueError):
        r.build_sj_map(["chr1"], [10], [30], [1], [0], [0, 5], [0], [0], [0], [0])
    with pytest.raises(ValueError):
        r.build_sj_map(["chr1"], [-1], [10], [1], [0], [0, 1], [0], [0], [0], [0])  # negative start
    with pytest.raises(ValueError):
        r.build_sj_map(["chr1"], [30], [10], [1], [0], [0, 1], [0], [0], [0], [0])
    with pytest.raises(ValueError):
        r.build_sj_map(
            ["chr1"], [10], [30], [1], [-1], [0, 1], [0], [0], [0], [0]
        )  # negative t_idx
    with pytest.raises(ValueError):
        r.build_sj_map(
            ["chr1"], [10], [30], [1], [0], [0, 1], [0, 0], [0], [0], [0]
        )  # a microhomology per junction
    with pytest.raises(ValueError):
        r.build_sj_map(
            ["chr1"], [10], [30], [1], [0], [0, 1], [0], [0, 0], [0], [0]
        )  # on either side
    with pytest.raises(ValueError):
        r.build_sj_map(
            ["chr1"], [10], [30], [1], [0], [0, 1], [-1], [0], [0], [0]
        )  # negative microhomology
    with pytest.raises(ValueError):
        r.build_sj_map(
            ["chr1"], [10], [30], [1], [0], [0, 1], [0], [-1], [0], [0]
        )  # on either side
    with pytest.raises(ValueError):
        r.build_sj_map(
            ["chr1"], [10], [30], [1], [0], [0, 1], [0], [0], [0, 0], [0]
        )  # an agreement per junction
    with pytest.raises(ValueError):
        r.build_sj_map(["chr1"], [10], [30], [1], [0], [0, 1], [0], [0], [0], [])  # on either side
    with pytest.raises(TypeError):
        r.build_sj_map(
            ["chr1"], [10], [30], [1], [0], [0, 1], [0], [0], np.array([-1]), [0]
        )  # a uint32's bits
    with pytest.raises(TypeError):
        r.build_sj_map(
            ["chr1"], [10], [30], [1], [0], [0, 1], [0], [0], [0], np.array([1 << 32])
        )  # no more

    # build_exon_index refusals
    with pytest.raises(ValueError):
        r.build_exon_index([0, 1], [10, 20], [30])
    with pytest.raises(ValueError):
        r.build_exon_index([], [10], [30])
    with pytest.raises(ValueError):
        r.build_exon_index([1, 1], [10], [30])
    with pytest.raises(ValueError):
        r.build_exon_index([0, 2, 1], [10, 20], [30, 40])
    with pytest.raises(ValueError):
        r.build_exon_index([0, 3], [10], [30])
    with pytest.raises(ValueError):
        r.build_exon_index([0, 1], [-1], [10])  # negative start
    with pytest.raises(ValueError):
        r.build_exon_index([0, 1], [30], [10])

    # Rebuilding build_overlap_index and build_sj_map clears old state
    r.set_metadata(2)
    r.build_overlap_index(["chr1"], [0], [100], [0], [0], [0, 1])
    r.build_overlap_index(["chr1"], [200], [300], [0], [1], [0, 1])
    frag_old = SimpleNamespace(exons=[("chr1", 10, 50, 1)], introns=[])
    assert resolve_fragment(r, frag_old, 1000, 0).t_inds == frozenset()
    frag_new = SimpleNamespace(exons=[("chr1", 210, 250, 1)], introns=[])
    assert resolve_fragment(r, frag_new, 1000, 0).t_inds == frozenset({1})

    r.build_sj_map(["chr1"], [50], [150], [1], [0], [0, 1], [0], [0], [0], [0])
    r.build_sj_map(["chr1"], [250], [350], [1], [1], [0, 1], [0], [0], [0], [0])
    frag_old_sj = SimpleNamespace(
        exons=[("chr1", 10, 50, 1), ("chr1", 150, 190, 1)],
        introns=[("chr1", 50, 150, 1)],
    )
    with pytest.raises(ValueError, match="annotated transcript"):
        resolve_fragment(r, frag_old_sj, 1000, 0)


def test_add_nascent_spans_guards_missing_exon_index():
    """If nascent_parent references a span outside the exon index, resolve skips it safely."""
    from types import SimpleNamespace
    from rigel._resolve_impl.testing import resolve_fragment

    r = ListResolver()
    r.set_ref_names(["chr1"])
    r.set_metadata(3)
    r.build_overlap_index(["chr1"], [0], [100], [0], [0], [0, 1])
    r.build_exon_index([0, 1], [0], [100])  # only transcript 0 is in exon index; span 2 is absent
    r.set_nascent_parent_index([2, -1, -1])

    frag = SimpleNamespace(exons=[("chr1", 10, 50, 1)], introns=[])
    res = resolve_fragment(r, frag, 1000, 0)
    assert res.t_inds == frozenset({0})


def test_accumulator_empty_banks_expose_zero_length_views():
    """Accessing Accumulator bank properties on empty regions, boundaries, or SJs (e.g. a 0-SJ contig like chrM)
    must return zero-length read-only views without dereferencing a null bank pointer."""
    from rigel._bam_impl import Accumulator

    # Case 1: 1 region, 0 interior boundaries, 0 SJs (e.g. single-contig / chrM with no splice junctions)
    acc_no_sj = Accumulator(
        np.array([0, 1000], dtype=np.int64),
        np.array([0], dtype=np.uint8),
        500,
        0,
    )
    acc_no_sj.set_sj(
        np.array([0, 0, 0], dtype=np.int32),
        np.empty(0, dtype=np.int32),
        np.empty(0, dtype=np.int8),
    )
    assert acc_no_sj.region_contained_count.shape == (1, 2)
    assert acc_no_sj.region_start_count.shape == (1, 2)
    assert acc_no_sj.boundary_unspliced_count.shape == (0, 2)
    assert acc_no_sj.boundary_spliced_count.shape == (0, 2)
    assert acc_no_sj.boundary_unspliced_inv_length_sum.shape == (0,)
    assert acc_no_sj.boundary_unspliced_mass.shape == (0,)
    assert acc_no_sj.boundary_spliced_mass.shape == (0,)
    assert acc_no_sj.sj_count.shape == (0, 2)
    assert acc_no_sj.sj_inv_length_sum.shape == (0,)
    assert acc_no_sj.sj_mass.shape == (0, 2)
    assert acc_no_sj.sj_count.dtype == np.uint32
    assert acc_no_sj.sj_mass.dtype == np.float64

    # Case 2: 0 regions, 0 boundaries, 0 SJs
    acc_empty = Accumulator(
        np.empty(0, dtype=np.int64),
        np.empty(0, dtype=np.uint8),
        500,
        0,
    )
    assert acc_empty.region_contained_count.shape == (0, 2)
    assert acc_empty.region_start_count.shape == (0, 2)
    assert acc_empty.boundary_unspliced_count.shape == (0, 2)
    assert acc_empty.sj_count.shape == (0, 2)
    assert acc_empty.sj_inv_length_sum.shape == (0,)
    assert acc_empty.sj_mass.shape == (0, 2)
