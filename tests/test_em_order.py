"""Changing the template order must preserve the solve and the association of results with input records."""

import numpy as np
import pytest

from _em_harness import em_partition

from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator


def _run(order, mode, assignment, threads):
    # Equal likelihoods with distinct coverage and count columns still need separate assignments.
    candidates = ((0, 2), (1, 3), (0, 1, 2), (2,), (), (0, 2), (0, 2))
    rng = np.random.default_rng(7831)
    n = len(order)
    coverage = np.exp2(rng.integers(-60, 1, (n, 3))).astype(np.float32)
    # Distinguish otherwise exchangeable units so sampled winners can also
    # be compared per record. Multipliers in [0.5,1) preserve the exponent.
    identity = 1 - (np.arange(n, dtype=np.float32) + 1) / (2 * n)
    coverage[:, 0] *= identity
    rows = [candidates[i % len(candidates)] for i in order]
    ids = np.concatenate([np.asarray(row, np.int32) for row in rows])
    offsets = np.cumsum([0, *map(len, rows)], dtype=np.int64)
    scores = rng.integers(-5, 1, (n, 3)).astype(np.float32)
    scores[::7] = -0.0
    scores[5::7] = 0.0
    cols = rng.integers(0, 4, (n, 3), dtype=np.uint8)
    gdna = rng.integers(-4, 0, n).astype(np.float32)
    gdna[4::7] = -identity[4::7]  # these rows have no transcripts
    ig = np.where(np.arange(n) % 5, -np.inf, -1.5).astype(np.float32)
    excluded = np.array([i % 11 == 0 and bool(r) for i, r in zip(order, rows)], np.uint8)

    def flatten(values):
        return np.concatenate([values[i, : len(r)] for i, r in zip(order, rows)])

    partition = em_partition(
        offsets,
        ids,
        flatten(scores),
        flatten(coverage),
        flatten(cols),
        excluded,
        gdna[order],
        ig[order],
    )
    est = AbundanceEstimator(
        4,
        is_synthetic=np.array([False, True, False, True]),
        em_config=EMConfig(
            mode=mode, assignment_mode=assignment, n_threads=threads, iterations=300, seed=7
        ),
    )
    out = est.run_batch_locus_em_partitioned(
        [partition],
        [np.arange(4, dtype=np.int32)],
        np.array([12.0]),
        rna_prior_count=np.array([6.0]),
        intergenic_rate=2.0,
        emit_locus_stats=True,
        emit_assignments=True,
        emit_class_mass=True,
    )
    stats = {
        k: v
        for k, v in est.locus_stats[0].items()
        if not k.endswith("_us")
        and k
        not in (
            "estep_threads_used",
            "assignment_threads_used",
            "map_threads_used",
            "is_mega_locus",
        )
    }
    inverse = np.argsort(order)
    return (
        stats,
        est.em_counts,
        est.gdna_intergenic_em_count,
        *out[:3],
        *(v[inverse] for v in out[3:]),
    )


@pytest.mark.parametrize("mode", ["map", "vbem", "map-newton", "map-sparse"])
@pytest.mark.parametrize("assignment", ["fractional", "sample"])
def test_permuting_units_preserves_counts_and_puts_annotations_back(mode, assignment):
    ref = _run(np.arange(1024), mode, assignment, 1)
    rng = np.random.default_rng(914)
    for order in (np.arange(1024)[::-1], rng.permutation(1024)):
        got = _run(order, mode, assignment, 4)
        assert ref[0] == got[0]
        for a, b in zip(ref[1:], got[1:], strict=True):
            np.testing.assert_array_equal(a, b)


def test_merging_uneven_runs_reproduces_serial_order():
    # Force three independently sorted runs, including an odd tail.
    n = 50_003
    ref = _run(np.arange(n), "map-newton", "sample", 1)
    order = np.random.default_rng(7421).permutation(n)
    got = _run(order, "map-newton", "sample", 3)
    assert ref[0] == got[0]
    for a, b in zip(ref[1:], got[1:], strict=True):
        np.testing.assert_array_equal(a, b)
