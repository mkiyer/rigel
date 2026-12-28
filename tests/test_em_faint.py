"""An isoform that holds next to nothing of its locus is weakly expressed, and not a dead component."""

from __future__ import annotations

import numpy as np
import pytest
from _em_harness import em_partition

from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator


@pytest.mark.parametrize("threads", [1, 3])
def test_a_lone_fragment_among_millions_keeps_its_isoform(threads):
    """Two isoforms share a million and a half fragments, and a third has one of its own: less of the locus than the fit's
    tolerance. The two take many steps to part, and the third holds its fragment to the end."""
    n = 1_500_000
    config = EMConfig(mode="map", assignment_mode="fractional", n_threads=threads)
    estimator = AbundanceEstimator(3, em_config=config)
    offsets = np.append(np.arange(n + 1, dtype=np.int64) * 2, 2 * n + 1)
    better = np.zeros((n, 2), np.float32)  # most of the fragments are uninformative
    better[: n // 5, 1] = better[n // 5 : n // 4, 0] = -0.3
    locus = em_partition(
        offsets,
        np.append(np.tile(np.array([0, 1], np.int32), n), np.int32(2)),
        np.append(better.ravel(), np.float32(0.0)),
        np.ones(2 * n + 1, np.float32),
        np.zeros(2 * n + 1, np.uint8),
        np.ones(n + 1, np.uint8),
        np.full(n + 1, -np.inf, np.float32),
        np.full(n + 1, -np.inf, np.float32),
    )
    assert 1.0 / n < config.convergence_delta
    estimator.run_batch_locus_em_partitioned(
        [locus], [np.arange(3, dtype=np.int32)], np.zeros(1), emit_locus_stats=True
    )
    fit = estimator.locus_stats[0]
    assert fit["estep_threads_used"] == threads and fit["squarem_iterations"] > 2, fit
    counts = estimator.em_counts.sum(axis=1)
    assert counts[2] == pytest.approx(1.0, rel=1e-9)
    assert counts.sum() == pytest.approx(n + 1.0, rel=1e-12)
