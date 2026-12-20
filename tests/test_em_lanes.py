"""Every architecture checks the E-step against weighted posteriors. On x86 all widths agree bitwise.

An x86 build computes a class's rows two columns at a time (SSE2) or four (AVX2, where the processor has it). Each lane
runs fast_exp's and the Kahan step's operations in the scalar code's order with no contraction, a row's maximum is
exact in any order, and a row's sum is still added one column at a time, so the width moves no bit. A lane sum, a fused
multiply-add or another rounding would move the column sums by ulps, and SQUAREM turns those into whole isoforms.
"""

from __future__ import annotations

import platform

import numpy as np
import pytest
from scipy.special import softmax
from rigel._em_impl.testing import estep_class_sums, estep_lane_widths

WIDTHS = estep_lane_widths()

#: Widths at which a class's columns leave a tail of every length the lane kernel and its row groups can leave.
SHAPES = [(n, k) for k in (1, 2, 3, 4, 5, 7, 8, 9, 13, 31, 64, 129) for n in (1, 2, 3, 4, 5, 9)]


def _class(n, k, seed):
    """A class of n rows over k of 200 components: log-likelihoods with -inf holes, a dead component's -1e300 weight
    and one far enough down that whole lane blocks fall below fast_exp's cutoff, and a row no component can emit."""
    rng = np.random.default_rng(seed)
    log_liks = rng.normal(-5.0, 3.0, size=(n, k)).astype(np.float32)
    log_liks[rng.random((n, k)) < 0.1] = -np.inf
    if n > 2:
        log_liks[1] = -np.inf
    comp_idx = np.sort(rng.choice(200, size=k, replace=False)).astype(np.int32)
    log_weights = rng.normal(-3.0, 2.0, size=200)
    log_weights[rng.choice(200, size=40, replace=False)] = -1e300
    log_weights[rng.choice(200, size=20, replace=False)] -= 900.0
    row_units = rng.integers(1, 40, size=n).astype(np.float64)
    return log_liks, comp_idx, row_units, log_weights


def test_an_x86_build_has_the_lane_kernel():
    if platform.machine().lower() in ("x86_64", "amd64"):
        assert 2 in WIDTHS, (
            "an x86 build must run the E-step two lanes at a time, or this gate holds nothing"
        )


@pytest.mark.parametrize("shape", SHAPES)
def test_native_estep_matches_weighted_posteriors(shape):
    """Width one includes NEON on arm64. Check it independently even with no wider kernel."""
    for seed in range(3):
        ll, comp_idx, row_units, log_weights = _class(*shape, seed=seed)
        scores = ll.astype(np.float64) + log_weights[comp_idx]
        supported = np.isfinite(scores).any(axis=1)
        posterior = softmax(scores[supported], axis=1)
        expected = (row_units[supported, None] * posterior).sum(axis=0)

        actual = estep_class_sums(ll, comp_idx, row_units, log_weights, 1)
        # Allow for fast_exp's polynomial and the order of the row sum. Keep exact zeros.
        np.testing.assert_allclose(actual, expected, rtol=5e-14, atol=0, equal_nan=False)
        assert actual.sum() == pytest.approx(row_units[supported].sum(), rel=5e-14, abs=0)


@pytest.mark.parametrize("width", [w for w in WIDTHS if w > 1])
@pytest.mark.parametrize("shape", SHAPES)
def test_every_lane_width_gives_the_scalar_bits(shape, width):
    for seed in range(3):
        ll, comp_idx, row_units, log_weights = _class(*shape, seed=seed)
        scalar = estep_class_sums(ll, comp_idx, row_units, log_weights, 1)
        lanes = estep_class_sums(ll, comp_idx, row_units, log_weights, width)
        assert np.isfinite(scalar).all()
        assert np.array_equal(lanes.view(np.int64), scalar.view(np.int64)), (
            f"{width} lanes moved a column sum by {np.abs(lanes - scalar).max()!r} at shape {shape}, seed {seed}"
        )


def test_a_width_the_build_lacks_is_refused():
    ll, comp_idx, row_units, log_weights = _class(2, 3, seed=0)
    with pytest.raises(ValueError, match="lane width"):
        estep_class_sums(ll, comp_idx, row_units, log_weights, 3)
