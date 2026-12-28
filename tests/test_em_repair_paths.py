"""The sampled repair walks its paths through every kind of component and never onto a zero posterior.

The repair's view holds a bit a candidate, set where the posterior is above zero, and reads each candidate's
component off the partition: a transcript through the locus's map, then the gDNA component and the intergenic term
after a unit's transcripts. A component read wrong assigns a moved fragment to one component and counts it at another,
so the whole counts leave the rounded fractional counts; a bit read wrong moves a fragment onto a candidate it cannot
have come from. A mosaic of transcripts, gDNA and the intergenic term, a fifth of its candidates impossible and its
widest units first, makes the draw strand fragments for the repair to move.
"""

from __future__ import annotations

import numpy as np
import pytest
from _em_harness import em_partition

from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator

N_T = 8
#: Each transcript's unambiguous fragments, uneven so the fractional counts are.
UNAMBIG = (400.0, 3.0, 60.0, 0.0, 9.0, 150.0, 1.0, 20.0)


def _mosaic(seed: int = 3, n_units: int = 3000):
    """Units over random sets of up to five transcripts, a fifth of their candidates at -inf (each unit keeps one
    finite), half with a gDNA candidate and a third with an intergenic place, the widest first."""
    rng = np.random.default_rng(seed)
    units = []
    for _ in range(n_units):
        k = int(rng.integers(1, 6))
        ts = sorted(rng.choice(N_T, size=k, replace=False).tolist())
        ll = rng.normal(0.0, 1.0, size=k).round(1)
        ll[rng.random(k) < 0.2] = -np.inf
        if not np.isfinite(ll).any():
            ll[0] = 0.0
        gdna = float(rng.normal(-0.5, 1.0)) if rng.random() < 0.5 else -np.inf
        intergenic = float(rng.normal(-0.5, 1.0)) if rng.random() < 0.3 else -np.inf
        units.append((ts, ll, gdna, intergenic))
    units.sort(key=lambda u: -len(u[0]))
    n = sum(len(u[0]) for u in units)
    return em_partition(
        np.cumsum([0] + [len(u[0]) for u in units]).astype(np.int64),
        np.concatenate([np.asarray(u[0], np.int32) for u in units]),
        np.concatenate([np.asarray(u[1], np.float32) for u in units]),
        np.ones(n, np.float32),
        np.zeros(n, np.uint8),
        np.zeros(len(units), np.uint8),
        np.asarray([u[2] for u in units], np.float32),
        np.asarray([u[3] for u in units], np.float32),
    )


def _solve(mode: str, seed: int, threads: int):
    """Each component's count (the transcripts, the locus's gDNA, the intergenic term), the locus's stats, and every
    unit's winner and its posterior."""
    rc = AbundanceEstimator(
        N_T, em_config=EMConfig(seed=seed, assignment_mode=mode, n_threads=threads, iterations=200)
    )
    rc.unambig_counts[:, 0] = UNAMBIG
    out = rc.run_batch_locus_em_partitioned(
        [_mosaic()],
        [np.arange(N_T, dtype=np.int32)],
        np.array([5.0]),
        rna_prior_count=np.array([3.0]),
        intergenic_rate=0.5,
        emit_locus_stats=True,
        emit_assignments=True,
    )
    counts = np.append(rc.em_counts.sum(axis=1), [out[0], rc.gdna_intergenic_em_count])
    return counts, rc.locus_stats[0], np.asarray(out[3]), np.asarray(out[4])


def _rounded(values: np.ndarray) -> np.ndarray:
    """Floors, then the units still owed to the largest remainders (a tie to the larger value, then the lower index)."""
    out = np.floor(values)
    short = int(np.rint(values.sum() - out.sum()))
    for i in sorted(range(len(values)), key=lambda i: (-(values[i] - out[i]), -values[i], i))[
        :short
    ]:
        out[i] += 1
    return out


@pytest.mark.parametrize("threads", (1, 4))
def test_the_repair_moves_fragments_through_gdna_and_the_intergenic_term_onto_their_counts(threads):
    fractional, _, _, _ = _solve("fractional", 0, threads)
    want = _rounded(fractional)
    assert want[-2] > 0 and want[-1] > 0, (
        "gDNA and the intergenic term must hold counts, or no path runs through them"
    )
    stranded = 0
    for seed in range(8):
        counts, stats, winner, posterior = _solve("sample", seed, threads)
        stranded += stats["assignment_stranded"]
        assert stats["assignment_unrepaired"] == 0, f"seed {seed}: the targets are reachable"
        assert np.array_equal(counts, want), (
            f"seed {seed}: whole counts {counts} are not the rounding {want}"
        )
        assigned = winner != -1
        assert np.all(posterior[assigned] > 0), (
            f"seed {seed}: {np.count_nonzero(posterior[assigned] <= 0)} fragments moved onto a zero posterior"
        )
    assert stranded > 0, "the draw stranded nothing, so the repair was never exercised"
