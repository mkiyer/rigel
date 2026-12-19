"""The EM's input is checked once, at its bindings: a locus partition or a candidate CSR the EM could not read is
refused there (``batch_locus_em_partitioned``, ``connected_components``), so the EM's loops read every candidate
without a guard. Each refusal here was a silent skip or an out-of-range read before. A unit's candidates and a locus's
transcripts must be in ascending order, as the scorer and the loci emit them: the EM reads a unit's candidates in
component order straight off the partition."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from _em_harness import em_partition

from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator
from rigel.native import connected_components


def _locus(candidates: list[list[int]]) -> list[np.ndarray]:
    """A partition whose units hold these candidates, each an even log-likelihood and the first count column."""
    offsets = np.cumsum([0] + [len(c) for c in candidates]).astype(np.int64)
    t_idx = np.concatenate([np.asarray(c, np.int32) for c in candidates] or [np.zeros(0, np.int32)])
    n, units = len(t_idx), len(candidates)
    return [
        offsets,
        t_idx,
        np.zeros(n, np.float32),
        np.ones(n, np.float32),
        np.zeros(n, np.uint8),
        np.zeros(units, np.uint8),
        np.full(units, -1.0, np.float32),
        np.full(units, -np.inf, np.float32),
    ]


def _run(part: list[np.ndarray], transcripts: list[int]):
    est = AbundanceEstimator(4, em_config=EMConfig(n_threads=1, seed=7))
    return est.run_batch_locus_em_partitioned(
        [em_partition(*part)],
        [np.asarray(transcripts, np.int32)],
        np.array([5.0]),
        rna_prior_count=np.array([3.0]),
        intergenic_rate=20.0,
    )


def _with(index: int, value: np.ndarray) -> list[np.ndarray]:
    part = _locus([[0, 1]] * 3)
    part[index] = value
    return part


def test_a_partition_the_em_can_read_runs():
    _run(_locus([[0, 1]] * 3), [0, 1])


@pytest.mark.parametrize(
    "part, transcripts, said",
    [
        (
            _with(1, np.array([0, 1, 0, 3, 0, 1], np.int32)),
            [0, 1],
            "transcript 3, which is not one of its",
        ),
        (_with(4, np.full(6, 200, np.uint8)), [0, 1], "count column 200"),
        (_locus([]), [0, 1], "holds no unit"),
        (_locus([[0, 1]] * 3), [0, 9], "transcript 9, outside the 4"),
        (_with(2, np.zeros(5, np.float32)), [0, 1], "candidate array whose length"),
        (_with(6, np.zeros(2, np.float32)), [0, 1], "unit array whose length"),
        (_with(0, np.array([0, 2, 1, 6], np.int64)), [0, 1], "offsets that fall"),
        (
            _locus([[0, 1], [1, 0], [0, 1]]),
            [0, 1],
            "candidates are not in ascending transcript order",
        ),
        (
            _locus([[0, 1], [1, 1], [0, 1]]),
            [0, 1],
            "candidates are not in ascending transcript order",
        ),
        (_locus([[0, 1]] * 3), [1, 0], "names its transcripts out of ascending order"),
    ],
)
def test_a_partition_the_em_cannot_read_is_refused(part, transcripts, said):
    with pytest.raises(ValueError, match=said):
        _run(part, transcripts)


def test_a_candidate_csr_naming_a_transcript_past_the_index_is_refused():
    with pytest.raises(ValueError, match="candidate transcript 7 is outside the 4"):
        connected_components(np.array([0, 2], np.int64), np.array([0, 7], np.int32), np.int32(4))


def _run_loci(parts: list, transcripts: list, gdna_prior: list[float], rna_prior: list[float]):
    est = AbundanceEstimator(4, em_config=EMConfig(n_threads=1, seed=7))
    return est.run_batch_locus_em_partitioned(
        [em_partition(*p) for p in parts],
        [np.asarray(t, np.int32) for t in transcripts],
        np.asarray(gdna_prior),
        rna_prior_count=np.asarray(rna_prior),
        intergenic_rate=20.0,
    )


def test_a_transcript_two_loci_hold_is_refused():
    """Loci are disjoint: two naming one transcript would add into its output row from two workers at once."""
    part = _locus([[0, 1]] * 3)
    with pytest.raises(ValueError, match="names transcript 0, which locus 0 holds"):
        _run_loci([part, part], [[0, 1], [0, 1]], [5.0, 5.0], [3.0, 3.0])


def test_a_locus_naming_a_transcript_twice_is_refused():
    with pytest.raises(ValueError, match="names transcript 0 twice"):
        _run(_locus([[0, 1]] * 3), [0, 0, 1])


@pytest.mark.parametrize("gdna, rna", [(-1.0, 3.0), (5.0, float("nan")), (float("inf"), 3.0)])
def test_a_locus_prior_count_that_is_not_a_count_is_refused(gdna, rna):
    """A prior count is a count of pseudo-fragments; one that is negative or not finite was read as 0 before."""
    with pytest.raises(ValueError, match="prior count is negative or not finite"):
        _run_loci([_locus([[0, 1]] * 3)], [[0, 1]], [gdna], [rna])


@pytest.mark.parametrize("bad", [-1.0, float("nan"), float("inf")])
def test_an_unambiguous_count_that_is_not_a_count_is_refused(bad):
    """The unambiguous counts enter every locus's EM as data; one that is negative or not finite was carried into it."""
    est = AbundanceEstimator(4, em_config=EMConfig(n_threads=1, seed=7))
    est.unambig_counts[1, 0] = bad
    with pytest.raises(
        ValueError, match="unambig_counts holds a count that is negative or not finite"
    ):
        est.run_batch_locus_em_partitioned(
            [em_partition(*_locus([[0, 1]] * 3))],
            [np.array([0, 1], np.int32)],
            np.array([5.0]),
            rna_prior_count=np.array([3.0]),
            intergenic_rate=20.0,
        )


def _named(part: list[np.ndarray], **drop_or_rename) -> SimpleNamespace:
    """``part`` as a named partition, with each ``old=new`` renaming a field (``new=None`` drops it)."""
    fields = dict(vars(em_partition(*part)))
    for old, new in drop_or_rename.items():
        value = fields.pop(old)
        if new is not None:
            fields[new] = value
    return SimpleNamespace(**fields)


def test_the_em_reads_each_array_by_its_name_not_its_position():
    """Four float arrays cross the boundary, two per candidate and two per unit, and the same-typed ones are
    interchangeable by shape and dtype: read by position, a reordering passes every check and swaps their meanings.
    Read by name, the order a partition lists its fields in is not read at all, and the field names are the contract."""
    part = _locus([[0, 1]] * 3)
    part[3] = np.array(
        [1.0, 30.0, 1.0, 30.0, 1.0, 30.0], np.float32
    )  # coverage weights unlike the log-likelihoods
    part[7] = np.full(3, -2.0, np.float32)  # an intergenic reading unlike the gDNA one
    reference = _run_named(_named(part))
    shuffled = SimpleNamespace(**dict(reversed(list(vars(_named(part)).items()))))
    for got, want in zip(_run_named(shuffled), reference):
        np.testing.assert_array_equal(got, want)


@pytest.mark.parametrize(
    "rename, said",
    [
        ({"gdna_excluded": None}, "has no array gdna_excluded"),
        ({"gdna_excluded": "is_spliced"}, "has no array gdna_excluded"),
        ({"intergenic_log_liks": None}, "has no array intergenic_log_liks"),
    ],
)
def test_a_partition_missing_a_named_array_is_refused(rename, said):
    with pytest.raises(ValueError, match=said):
        _run_named(_named(_locus([[0, 1]] * 3), **rename))


def test_a_positional_partition_is_refused():
    """A tuple carries no names, so nothing in it says which array is which."""
    with pytest.raises(ValueError, match="has no array offsets"):
        _run_named(tuple(_locus([[0, 1]] * 3)))


def _run_named(partition):
    est = AbundanceEstimator(4, em_config=EMConfig(n_threads=1, seed=7))
    total, rna, gdna = est.run_batch_locus_em_partitioned(
        [partition],
        [np.asarray([0, 1], np.int32)],
        np.array([5.0]),
        rna_prior_count=np.array([3.0]),
        intergenic_rate=20.0,
    )
    return (
        np.asarray(total),
        rna,
        gdna,
        est.em_counts.copy(),
        np.asarray(est.gdna_intergenic_em_count),
    )


def test_temporaries_returned_by_array_attributes_live_through_the_native_call():
    # A property is allowed to produce a fresh array on each read. Check
    # liveness while reading a later partition, before native access.
    import weakref

    held = []

    class FreshArrays:
        def __init__(self, candidates):
            self.data = vars(_named(_locus([candidates] * 5)))

        def __getattr__(self, name):
            if name not in self.data:
                raise AttributeError(name)
            assert all(ref() is not None for ref in held)
            arr = self.data[name].copy()
            held.append(weakref.ref(arr))
            return arr

    parts = [FreshArrays([0, 1]), FreshArrays([2, 3])]
    est = AbundanceEstimator(4, em_config=EMConfig(n_threads=2))
    total, rna, _ = est.run_batch_locus_em_partitioned(
        parts,
        [np.array(ids, dtype=np.int32) for ids in ([0, 1], [2, 3])],
        np.full(2, 5.0),
    )
    assert total + rna.sum() == pytest.approx(10)
    assert len(held) == 16
    assert all(ref() is None for ref in held)


@pytest.mark.parametrize("threads", [1, 2, 5])
@pytest.mark.parametrize(
    "position, offset",
    [(15, -1), (15, np.iinfo(np.int64).min), (16, np.iinfo(np.int64).max), (30, 63), (31, -1)],
)
def test_workers_refuse_out_of_bounds_offsets_before_indexing(threads, position, offset):
    # An interior offset can belong to two different workers. Neither
    # may use it until it is checked against the pinned array length.
    part = _named(_locus([[0, 1]] * 31))
    part.offsets[position] = offset
    est = AbundanceEstimator(4, em_config=EMConfig(n_threads=threads))
    with pytest.raises(ValueError, match="locus 0 has offsets that fall"):
        est.run_batch_locus_em_partitioned(
            [part],
            [np.array([0, 1], np.int32)],
            np.array([5.0]),
            consume_coverage=True,
        )
    assert part.coverage_weights is not None
    assert not est.em_counts.any()


def test_unambiguous_totals_must_remain_finite():
    est = AbundanceEstimator(4, em_config=EMConfig(n_threads=1))
    est.unambig_counts[0, :2] = np.finfo(float).max
    with pytest.raises(ValueError, match="unambig_counts row sum is not finite"):
        est.run_batch_locus_em_partitioned(
            [_named(_locus([[0, 1]]))], [np.array([0, 1], np.int32)], np.array([5.0])
        )


@pytest.mark.parametrize("threads", [1, 2, 5])
def test_parallel_validation_reports_the_same_first_failure_before_consuming(threads):
    part = _named(_locus([[0, 1]] * 31))
    part.count_cols[1] = 42
    part.t_indices[-1] = 2
    est = AbundanceEstimator(4, em_config=EMConfig(n_threads=threads))
    with pytest.raises(ValueError, match="locus 0 has count column 42"):
        est.run_batch_locus_em_partitioned(
            [part],
            [np.array([0, 1], np.int32)],
            np.array([5.0]),
            consume_coverage=True,
        )
    assert part.coverage_weights is not None
    assert not est.em_counts.any()


@pytest.mark.parametrize("threads", [1, 3])
@pytest.mark.parametrize("assignment", ["fractional", "sample"])
def test_one_shot_coverage_release_preserves_counts_and_per_unit_annotations(threads, assignment):
    import weakref

    part = _named(_locus([[0, 1], [1], [0]] * 23))
    weights = weakref.ref(part.coverage_weights)
    part.coverage_weights[::3] = 0.125

    def solve(consume):
        cfg = EMConfig(n_threads=threads, mode="map-newton", assignment_mode=assignment, seed=7)
        est = AbundanceEstimator(4, em_config=cfg)
        values = est.run_batch_locus_em_partitioned(
            [part],
            [np.array([0, 1], np.int32)],
            np.array([5.0]),
            emit_assignments=True,
            emit_class_mass=True,
            consume_coverage=consume,
        )
        return est.em_counts, *values

    expected = solve(False)
    assert weights() is part.coverage_weights
    actual = solve(True)
    assert part.coverage_weights is None
    assert weights() is None
    for observed, reference in zip(actual, expected, strict=True):
        np.testing.assert_array_equal(observed, reference)


def test_a_failing_array_property_preserves_its_exception():
    class Broken:
        @property
        def offsets(self):
            raise RuntimeError("failed to load offsets")

    with pytest.raises(RuntimeError, match="failed to load offsets"):
        _run_named(Broken())
