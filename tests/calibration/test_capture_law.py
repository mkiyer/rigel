"""The capture law's native row kernels (`native/capture_law.cpp`) against the formulas they compute.

Each kernel is recomputed here directly in NumPy and SciPy from its definition in `capture_efficiency` (the background's
negative binomial and its profile likelihood, the captured mixture's table and posterior, the captured share, the
E-step's responsibilities and the levels' mass), and each must give the same bits on any number of threads: every sum
adds fixed chunks in chunk order.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.special import betaln, gammaln, logsumexp

from rigel.native import (
    captured_rows,
    captured_share,
    level_mass,
    negbin_profile,
    negbin_rows,
    responsibilities,
)

FLOOR = 1e-300
#: rows enough that every kernel runs on several chunks and threads
N_ROWS = 20_000


def _rows(n: int = N_ROWS, seed: int = 0):
    """Attenuated counts (real, a tenth of them zero) on positive opportunities, and positive weights."""
    rng = np.random.default_rng(seed)
    S = rng.lognormal(0.0, 1.0, n)
    k = rng.poisson(3.0 * S * rng.lognormal(0.0, 1.0, n)) * rng.uniform(0.3, 1.0, n)
    k[rng.random(n) < 0.1] = 0.0
    return k, S, rng.uniform(0.1, 1.0, n), gammaln(k + 1.0)


def _log_negbin(k, lam, size):
    """log NegBinom(k; lam, size) at real k, the Poisson at size inf: the definition, in SciPy."""
    lam = np.maximum(lam, FLOOR)
    if not math.isfinite(size):
        return np.where(k > 0.0, k * np.log(lam), 0.0) - lam - gammaln(k + 1.0)
    pos = k > 0.0
    coeff = np.zeros_like(k)
    if size <= 1.0 / math.sqrt(np.finfo(np.float64).eps):
        coeff[pos] = gammaln(k[pos] + size) - math.lgamma(size) - gammaln(k[pos] + 1.0)
    else:
        coeff[pos] = -np.log(k[pos]) - betaln(k[pos], size)
    shrink = np.log1p(lam / size)
    return coeff - size * shrink + np.where(pos, k * (np.log(lam) - math.log(size) - shrink), 0.0)


@pytest.mark.parametrize("size", [math.inf, 0.7, 3.0, 400.0, 1e9])
def test_negbin_rows_is_the_negative_binomial(size):
    k, S, _, lgk1 = _rows()
    got = negbin_rows(k, S, lgk1, 0.8, size, FLOOR, 4)
    np.testing.assert_allclose(got, _log_negbin(k, 0.8 * S, size), rtol=1e-12, atol=1e-9)


@pytest.mark.parametrize("phi", [0.0, 1e-9, 0.05, 0.9, 30.0])
def test_negbin_profile_is_the_likelihood_at_its_best_rate(phi):
    k, S, w, lgk1 = _rows()
    wk, wS = float(w @ k), float(w @ S)
    ll, rate = negbin_profile(k, S, w, lgk1, wk, wS, phi, FLOOR, 15, 1e-10, 4)
    size = math.inf if phi <= 0.0 else 1.0 / phi
    assert ll == pytest.approx(float(w @ _log_negbin(k, rate * S, size)), rel=1e-12)
    if phi <= 0.0:
        assert rate == wk / wS
        return
    # the rate maximises the likelihood at this dispersion: it beats a rate a part in a million either side
    for factor in (1.0 - 1e-6, 1.0 + 1e-6):
        assert ll >= float(w @ _log_negbin(k, factor * rate * S, size))


def _table(k, S, rates, shape, mix):
    """Each row's log likelihood at each level, plus the level's log weight: the definition, in SciPy."""
    lam = S[:, None] * rates[None, :]
    columns = [_log_negbin(k, lam[:, j], shape) for j in range(rates.size)]
    return np.stack(columns, axis=1) + np.log(mix)


def test_captured_rows_is_the_mixture_and_its_posterior():
    k, S, _, lgk1 = _rows()
    rng = np.random.default_rng(1)
    rates, mix = 0.3 * np.exp(np.linspace(0.2, 4.0, 16)), rng.dirichlet(np.ones(16))
    post = np.empty((k.size, rates.size))
    log_b = captured_rows(k, S, lgk1, rates, 60.0, np.log(mix), FLOOR, post, 4)
    table = _table(k, S, rates, 60.0, mix)
    want = logsumexp(table, axis=1)
    np.testing.assert_allclose(log_b, want, rtol=1e-12, atol=1e-9)
    np.testing.assert_allclose(post, np.exp(table - want[:, None]), rtol=1e-9, atol=1e-13)
    np.testing.assert_allclose(post.sum(axis=1), 1.0, rtol=1e-13)


def _score(d, w, share):
    return float(w @ (np.expm1(d) / ((1.0 - share) + share * np.exp(d))))


def test_captured_share_is_the_root_of_its_score():
    rng = np.random.default_rng(2)
    log_a = rng.normal(-5.0, 2.0, N_ROWS)
    log_b = log_a + rng.normal(-0.5, 2.0, N_ROWS)
    w = rng.uniform(0.1, 1.0, N_ROWS)
    share = captured_share(log_a, log_b, w, 4)
    assert 0.0 < share < 1.0
    # the root, to the doubles beside it: the score falls through zero there
    d = log_b - log_a
    assert _score(d, w, share * (1.0 - 1e-12)) > 0.0 > _score(d, w, share * (1.0 + 1e-12))


def test_captured_share_is_zero_or_one_at_its_ends():
    rng = np.random.default_rng(3)
    log_a = rng.normal(-5.0, 1.0, 5000)
    w = np.ones(5000)
    assert captured_share(log_a, log_a - 1.0, w, 2) == 0.0  # no row favours the captured law
    assert captured_share(log_a, log_a + 1.0, w, 2) == 1.0  # every row does
    assert captured_share(log_a, log_a, w, 2) == 0.0  # no row tells them apart


@pytest.mark.parametrize("share", [0.37, 1.0])
def test_responsibilities_split_each_weight_by_its_captured_posterior(share):
    rng = np.random.default_rng(4)
    log_a, log_b = rng.normal(-5.0, 2.0, N_ROWS), rng.normal(-5.0, 2.0, N_ROWS)
    w = rng.uniform(0.1, 1.0, N_ROWS)
    loglik, w_captured, w_background = responsibilities(log_a, log_b, w, share, 4)
    log_den = (
        np.logaddexp(math.log1p(-share) + log_a, math.log(share) + log_b) if share < 1.0 else log_b
    )
    gamma = np.exp(math.log(share) + log_b - log_den)
    assert loglik == pytest.approx(float(w @ log_den), rel=1e-13)
    np.testing.assert_allclose(w_captured, w * gamma, rtol=1e-13)
    np.testing.assert_allclose(w_background, w * (1.0 - gamma), rtol=1e-10, atol=1e-15)


def test_level_mass_is_the_weighted_column_sum():
    rng = np.random.default_rng(5)
    post, w = rng.random((N_ROWS, 7)), rng.random(N_ROWS)
    np.testing.assert_allclose(level_mass(post, w, 4), w @ post, rtol=1e-13)


def test_every_kernel_gives_the_same_bits_on_any_number_of_threads():
    k, S, w, lgk1 = _rows()
    rates, log_mix = 0.3 * np.exp(np.linspace(0.2, 4.0, 16)), np.full(16, -math.log(16.0))
    wk, wS = float(w @ k), float(w @ S)

    def run(t: int):
        post = np.empty((k.size, rates.size))
        log_b = captured_rows(k, S, lgk1, rates, 60.0, log_mix, FLOOR, post, t)
        log_a = negbin_rows(k, S, lgk1, 0.8, 2.5, FLOOR, t)
        share = captured_share(log_a, log_b, w, t)
        loglik, w_captured, w_background = responsibilities(log_a, log_b, w, share, t)
        return (
            log_b,
            post,
            log_a,
            np.array(negbin_profile(k, S, w, lgk1, wk, wS, 0.3, FLOOR, 15, 1e-10, t)),
            np.array([share, loglik]),
            w_captured,
            w_background,
            level_mass(post, w_captured, t),
        )

    one = run(1)
    for t in (3, 8):
        for a, b in zip(one, run(t)):
            assert np.array_equal(a, b)


def test_the_kernels_refuse_misaligned_or_impossible_rows():
    k, S, w, lgk1 = _rows(100)
    post = np.empty((100, 4))
    rates, log_mix = np.ones(4), np.zeros(4)
    with pytest.raises(ValueError, match="aligned"):
        negbin_rows(k, S[:-1], lgk1, 1.0, 2.0, FLOOR)
    with pytest.raises(ValueError, match="size"):
        negbin_rows(k, S, lgk1, 1.0, 0.0, FLOOR)
    with pytest.raises(ValueError, match="post"):
        captured_rows(k, S, lgk1, rates, 5.0, log_mix, FLOOR, np.empty((100, 3)))
    with pytest.raises(ValueError, match="S must be positive"):
        captured_rows(k, np.zeros(100), lgk1, rates, 5.0, log_mix, FLOOR, post)
    with pytest.raises(ValueError, match="share"):
        responsibilities(w, w, w, 0.0)
    with pytest.raises(ValueError, match="aligned"):
        level_mass(post, w[:-1])
