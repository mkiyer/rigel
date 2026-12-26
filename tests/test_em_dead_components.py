"""An isoform that has died costs the fit nothing more, and taking it out changes no number.

A component whose state falls to the floor has a weight of -inf from then on. `EStep::drop_dead` takes its column out of
the classes, so the steps that follow compute the live ones alone. Each test holds what is left to what the whole
matrix gives."""

from __future__ import annotations

import numpy as np
import pytest
from rigel._em_impl.testing import estep_after_drop


def _classes(seed, n_components=60, n_classes=40):
    """Equivalence classes over components that share rows, with -inf holes, and log-weights of which half are dead."""
    rng = np.random.default_rng(seed)
    classes = []
    for _ in range(n_classes):
        k = int(rng.integers(1, 12))
        n = int(rng.integers(1, 9))
        log_liks = rng.normal(-5.0, 3.0, size=(n, k)).astype(np.float32)
        log_liks[rng.random((n, k)) < 0.1] = -np.inf
        members = np.sort(rng.choice(n_components, size=k, replace=False)).astype(np.int32)
        classes.append((log_liks, members, rng.integers(1, 40, size=n).astype(np.float64)))
    log_weights = rng.normal(-3.0, 2.0, size=n_components)
    dead = np.zeros(n_components, dtype=np.uint8)
    dead[rng.choice(n_components, size=n_components // 2, replace=False)] = 1
    log_weights[dead > 0] = -np.inf
    return classes, log_weights, dead


@pytest.mark.parametrize("threads", [1, 2, 5])
@pytest.mark.parametrize("seed", range(6))
def test_dropping_the_dead_moves_no_bit(seed, threads):
    """The components' totals, the classes' log-sum-exp and the units they emit are the same to the bit, and nothing of
    a dead component is computed any more."""
    classes, log_weights, dead = _classes(seed)
    whole = estep_after_drop(classes, log_weights, np.zeros_like(dead), threads)
    live = estep_after_drop(classes, log_weights, dead, threads)
    np.testing.assert_array_equal(live[0].view(np.int64), whole[0].view(np.int64))
    assert live[1] == whole[1] and live[2] == whole[2]
    held = sum(ll.size for ll, _, _ in classes)
    left = sum(ll.shape[0] * int((dead[members] == 0).sum()) for ll, members, _ in classes)
    assert whole[3] == held and live[3] == left < held


def test_a_class_nothing_can_emit_holds_no_row():
    """Every member of the class is dead, so its fragments are outside the model, as they were before."""
    log_liks = np.zeros((3, 2), dtype=np.float32)
    classes = [(log_liks, np.array([0, 1], np.int32), np.ones(3))]
    totals, lse, emitted, held = estep_after_drop(
        classes, np.array([-np.inf, -np.inf]), np.array([1, 1], np.uint8), 1
    )
    np.testing.assert_array_equal(totals, 0.0)
    assert lse == 0.0 and emitted == 0.0 and held == 0
