"""The E-step gives the same bits at every lane width and on every architecture: those of plain arithmetic.

A class's columns are computed two at a time (SSE2, NEON) or four (AVX2, where the processor has it). Each lane runs the
scalar code's operations in their order, none of them fused into another, a row's maximum is exact in any order, and a
row's sum is still added one column at a time. So every width is held to one reference, computed here in Python's doubles,
which round each operation once. A lane sum, a fused multiply-add or another rounding would move the column sums by ulps,
and SQUAREM turns those into whole isoforms.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from numpy._core._multiarray_umath import __cpu_features__
from scipy.special import softmax
from rigel._em_impl.testing import estep_class_sums, estep_lane_widths
from test_fast_exp import plain_exp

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


def _plain_sums(log_liks, comp_idx, row_units, log_weights):
    """The kernel's sums by their definition, over the rows that a component can emit: each row's posteriors, normalised
    by their sum in column order, and its log-sum-exp, both times the row's units and with Kahan's correction; and the
    units."""
    weights = log_weights[comp_idx].tolist()
    total, carry, emitted = [0.0] * (len(weights) + 1), [0.0] * (len(weights) + 1), 0.0
    for row, units in zip(log_liks.tolist(), row_units.tolist()):
        scores = [score + weight for score, weight in zip(row, weights)]
        top = max(scores)
        if top == -math.inf:
            continue
        likelihood = [plain_exp(score - top) for score in scores]
        row_sum = 0.0
        for x in likelihood:  # not sum(), which carries a correction of its own
            row_sum += x
        scale = units / row_sum
        terms = [x * scale for x in likelihood] + [units * (top + math.log(row_sum))]
        for j, term in enumerate(terms):
            y = term - carry[j]
            t = total[j] + y
            carry[j] = (t - total[j]) - y
            total[j] = t
        emitted += units
    return np.array(total[:-1]), total[-1], emitted


def test_the_e_step_takes_four_columns_at_once_where_the_processor_has_avx2():
    """By numpy's own reading of the processor. At two columns the numbers would be the same and every step slower."""
    assert WIDTHS == ((2, 4) if __cpu_features__.get("AVX2") else (2,))


@pytest.mark.parametrize("shape", SHAPES)
def test_native_estep_matches_weighted_posteriors(shape):
    for seed in range(3):
        ll, comp_idx, row_units, log_weights = _class(*shape, seed=seed)
        scores = ll.astype(np.float64) + log_weights[comp_idx]
        supported = np.isfinite(scores).any(axis=1)
        posterior = softmax(scores[supported], axis=1)
        expected = (row_units[supported, None] * posterior).sum(axis=0)

        actual, _, _ = estep_class_sums(ll, comp_idx, row_units, log_weights, WIDTHS[0])
        # Allow for fast_exp's polynomial and the order of the row sum. Keep exact zeros.
        np.testing.assert_allclose(actual, expected, rtol=5e-14, atol=0, equal_nan=False)
        assert actual.sum() == pytest.approx(row_units[supported].sum(), rel=5e-14, abs=0)


@pytest.mark.parametrize("width", WIDTHS)
@pytest.mark.parametrize("shape", SHAPES)
def test_every_lane_width_gives_the_bits_of_plain_arithmetic(shape, width):
    for seed in range(3):
        data = _class(*shape, seed=seed)
        (plain, *plain_rest), (lanes, *rest) = _plain_sums(*data), estep_class_sums(*data, width)
        assert np.isfinite(plain).all()
        assert np.array_equal(lanes.view(np.int64), plain.view(np.int64)), (
            f"{width} lanes moved a column sum by {np.abs(lanes - plain).max()!r} at shape {shape}, seed {seed}"
        )
        assert rest == plain_rest, "the class's log-sum-exp or the units it emits"


def test_a_width_the_build_lacks_is_refused():
    ll, comp_idx, row_units, log_weights = _class(2, 3, seed=0)
    with pytest.raises(ValueError, match="lane width"):
        estep_class_sums(ll, comp_idx, row_units, log_weights, 3)
