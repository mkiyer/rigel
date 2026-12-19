"""The capture law's native row kernels (`native/capture_law.cpp`) against the formulas they compute.

Each kernel is recomputed here directly in NumPy and SciPy from its definition in `capture_efficiency` (the negative
binomial at continuous or Jensen-interpolated fractional counts, its profile likelihood in rate, the captured regime's
share, and the E-step's responsibilities), and each must give the same bits on any number of threads: every sum adds
fixed chunks in chunk order.
"""

from __future__ import annotations

import ctypes
import math

import numpy as np
import pytest
from scipy.special import betaln, gammaln

from rigel.native import (
    CaptureLawPool,
    captured_share,
    negbin_profile,
    negbin_rows,
    responsibilities,
)

FLOOR = 1e-300
#: rows enough that every kernel runs on several chunks and threads
N_ROWS = 20_000


def _rows(n: int = N_ROWS, seed: int = 0):
    """Fractional counts (real, including (0, 1) and zeros) on positive opportunities, and positive weights."""
    rng = np.random.default_rng(seed)
    S = rng.lognormal(0.0, 1.0, n)
    k = rng.poisson(3.0 * S * rng.lognormal(0.0, 1.0, n)) * rng.uniform(0.3, 1.0, n)
    k[rng.random(n) < 0.1] = 0.0
    return k, S, rng.uniform(0.1, 1.0, n)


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


def _log_negbin_interp(k, lam, size):
    """Exact Jensen expected log NegBinom between floor(k) and floor(k) + 1."""
    kf = np.floor(k)
    frac = k - kf
    lo = _log_negbin(kf, lam, size)
    sub = frac > 0.0
    if np.any(sub):
        hi = _log_negbin(kf[sub] + 1.0, lam[sub], size)
        lo = lo.copy()
        lo[sub] = (1.0 - frac[sub]) * lo[sub] + frac[sub] * hi
    return lo


@pytest.mark.parametrize("interp_k", [False, True])
@pytest.mark.parametrize("size", [math.inf, 0.7, 3.0, 400.0, 1e9])
def test_negbin_rows_is_the_negative_binomial(size, interp_k):
    k, S, _ = _rows()
    got = negbin_rows(k, S, 0.8, size, FLOOR, interp_k, 4)
    want = _log_negbin_interp(k, 0.8 * S, size) if interp_k else _log_negbin(k, 0.8 * S, size)
    np.testing.assert_allclose(got, want, rtol=1e-12, atol=1e-9)


@pytest.mark.parametrize("interp_k", [False, True])
@pytest.mark.parametrize("phi", [0.0, 1e-9, 0.05, 0.9, 30.0])
def test_negbin_profile_is_the_likelihood_at_its_best_rate(phi, interp_k):
    k, S, w = _rows()
    wk, wS = float(w @ k), float(w @ S)
    ll, rate = negbin_profile(k, S, w, wk, wS, phi, FLOOR, 15, 1e-10, interp_k, 4)
    size = math.inf if phi <= 0.0 else 1.0 / phi
    eval_fn = _log_negbin_interp if interp_k else _log_negbin
    assert ll == pytest.approx(float(w @ eval_fn(k, rate * S, size)), rel=1e-12)
    if phi <= 0.0:
        assert rate == wk / wS
        return
    # the rate maximises the likelihood at this dispersion: it beats a rate a part in a million either side
    for factor in (1.0 - 1e-6, 1.0 + 1e-6):
        assert ll >= float(w @ eval_fn(k, factor * rate * S, size))


@pytest.mark.parametrize("interp_k", [False, True])
def test_negbin_profile_handles_subnormal_phi_as_exact_poisson(interp_k):
    """Subnormal phi where 1 / phi overflows to +inf routes to the exact Poisson branch bit-for-bit."""
    k, S, w = _rows(2000, seed=7)
    wk, wS = float(w @ k), float(w @ S)
    ref_ll, ref_rate = negbin_profile(k, S, w, wk, wS, 0.0, FLOOR, 64, 1e-10, interp_k, 4)
    for phi in (-1.0, 5e-324, 1e-320, 1e-310):
        ll, rate = negbin_profile(k, S, w, wk, wS, phi, FLOOR, 64, 1e-10, interp_k, 4)
        assert ll == ref_ll and rate == ref_rate


def test_kernels_stay_finite_at_extreme_scales_and_infinities():
    """Overflow-free evaluation across IEEE-754 extremes: exact integer endpoints, no NaN on valid inputs,
    no NaN in negbin_profile at extreme (S, phi), and safe -inf/-inf handling in share/responsibilities."""
    k = np.array([0.0, 0.25, 1.0, 12.0, 12.5, 1e8 + 0.3, float(2**53), 1e150, 1e300])
    S = np.array([1e-300, 1e-100, 1.0, 1e4, 1e12, 1e50, 1e150, 1e200, 1e300])
    is_int = (k - np.floor(k)) == 0.0
    for size in (1e-300, 1e-12, 1.0, 1e12, 1e300, math.inf):
        raw = negbin_rows(k, S, 1.0, size, FLOOR, False, 2)
        itp = negbin_rows(k, S, 1.0, size, FLOOR, True, 2)
        assert np.all(np.isfinite(raw)) and np.all(np.isfinite(itp))
        assert np.all(raw <= 1e-11) and np.all(itp <= 1e-11)
        np.testing.assert_array_equal(raw[is_int], itp[is_int])

    # Extreme negbin_profile scales (would overflow s*mean or 1/(s+mean)^2 without min/max ratio guard)
    kp = np.array([0.0, 1e150, 2.5])
    Sp = np.array([1e150, 1e-50, 1.0])
    wp = np.array([1.0, 1.0, 1.0])
    for phi in (1e-300, 1e-150, 1.0, 1e150, 1e300):
        ll, rate = negbin_profile(
            kp, Sp, wp, float(wp @ kp), float(wp @ Sp), phi, FLOOR, 64, 1e-10, True, 2
        )
        assert not math.isnan(ll) and math.isfinite(rate) and rate > 0.0

    # -inf vs -inf rows produce zero NaN in captured_share and responsibilities
    la = np.array([-math.inf, -10.0, -5.0])
    lb = np.array([-math.inf, -2.0, -8.0])
    w = np.ones(3)
    sh = captured_share(la, lb, w, 2)
    assert math.isfinite(sh) and 0.0 <= sh <= 1.0
    _, wc, wb = responsibilities(la, lb, w, 0.4, 2)
    assert not np.any(np.isnan(wc)) and not np.any(np.isnan(wb))
    assert wc[0] == pytest.approx(0.4) and wb[0] == pytest.approx(0.6)


def test_negbin_profile_avoids_catastrophic_cancellation_at_large_phi():
    """Score k*(1-p) - s*p stays accurate when s = 1/phi is tiny (phi up to 1e300) or one spike dominates wk."""
    # 1. Ordinary data at phi in {exp(12), 1e16, 1e300}: as s -> 0+, MLE converges to r* = sum(w*k/S) / sum(w)
    rng = np.random.default_rng(101)
    n = 500
    k = rng.uniform(0.0, 100.0, n)
    k[rng.random(n) < 0.3] = 0.0
    S = rng.lognormal(0.0, 2.0, n)
    w = rng.uniform(0.1, 1.0, n)
    wk, wS = float(w @ k), float(w @ S)
    r_lim = float(np.dot(w, k / S) / w.sum())
    for phi in (math.exp(12.0), 1.0e16, 1.0e300):
        ll, r = negbin_profile(k, S, w, wk, wS, phi, FLOOR, 64, 1e-10, True, 2)
        assert math.isfinite(ll) and math.isfinite(r) and r > 0.0
        if phi >= 1.0e16:
            assert r == pytest.approx(r_lim, rel=1e-6)

    # 2. 5,000 Poisson(1) rows + 1 extreme spike (k = 1e16, S = 10) at production phi_max = exp(12)
    n_bg = 5_000
    k_sp = np.r_[rng.poisson(1.0, n_bg).astype(np.float64), 1.0e16]
    S_sp = np.r_[np.ones(n_bg), 10.0]
    w_sp = np.ones(n_bg + 1)
    phi_max = math.exp(12.0)
    ll_sp, r_sp = negbin_profile(
        k_sp, S_sp, w_sp, float(w_sp @ k_sp), float(w_sp @ S_sp), phi_max, FLOOR, 64, 1e-10, True, 2
    )
    assert math.isfinite(ll_sp)
    # Exact score check at r_sp: sum(s*(k - r*S)/(s + r*S)) == 0
    s_max = 1.0 / phi_max
    mu = r_sp * S_sp
    exact_score = float(np.sum(w_sp * s_max * (k_sp - mu) / (s_max + mu)))
    assert abs(exact_score) < 1e-4 and r_sp == pytest.approx(1.9996e11, rel=1e-3)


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


@pytest.mark.parametrize("n_threads", [1, 4])
def test_responsibilities_preserves_direct_extreme_tails(n_threads):
    """Both ``w_captured`` and ``w_background`` are computed directly in log space so neither tail cancels to 0."""
    # Background tail at log_a = -40, log_b = 0, share = 0.5 -> 1 / (1 + exp(40))
    ll, wc, wb = responsibilities(
        np.array([-40.0]), np.array([0.0]), np.array([1.0]), 0.5, n_threads
    )
    want_40 = 1.0 / (1.0 + math.exp(40.0))
    assert ll == pytest.approx(-math.log(2.0), rel=1e-13)
    assert wc[0] == pytest.approx(1.0, rel=1e-13)
    assert wb[0] == pytest.approx(want_40, rel=1e-13, abs=0.0)

    # Symmetric captured tail at log_a = 0, log_b = -40, share = 0.5
    _, wc_s, wb_s = responsibilities(
        np.array([0.0]), np.array([-40.0]), np.array([1.0]), 0.5, n_threads
    )
    assert wc_s[0] == pytest.approx(want_40, rel=1e-13, abs=0.0)
    assert wb_s[0] == pytest.approx(1.0, rel=1e-13)

    # Deep asymmetric tails at +/-500 (well beyond float64 1 - gamma cancellation threshold ~37)
    _, wc_d, wb_d = responsibilities(
        np.array([-500.0, 0.0]),
        np.array([0.0, -500.0]),
        np.array([2.5, 2.5]),
        0.3,
        n_threads,
    )
    assert wc_d[0] == pytest.approx(2.5, rel=1e-13)
    assert wb_d[0] == pytest.approx(2.5 * (0.7 / 0.3) * math.exp(-500.0), rel=1e-13, abs=0.0)
    assert wc_d[1] == pytest.approx(2.5 * (0.3 / 0.7) * math.exp(-500.0), rel=1e-13, abs=0.0)
    assert wb_d[1] == pytest.approx(2.5, rel=1e-13)

    # share == 1.0 stays finite even if log_a is +inf (never evaluates -inf + inf)
    ll1, wc1, wb1 = responsibilities(
        np.array([math.inf]), np.array([-5.0]), np.array([3.0]), 1.0, n_threads
    )
    assert ll1 == pytest.approx(-15.0, rel=1e-13)
    assert wc1[0] == 3.0 and wb1[0] == 0.0


def test_every_kernel_gives_the_same_bits_on_any_number_of_threads():
    k, S, w = _rows()
    wk, wS = float(w @ k), float(w @ S)

    def run(t: int):
        log_a_raw = negbin_rows(k, S, 0.8, 2.5, FLOOR, False, t)
        log_a = negbin_rows(k, S, 0.8, 2.5, FLOOR, True, t)
        log_b = negbin_rows(k, S, 12.0, 0.8, FLOOR, True, t)
        share = captured_share(log_a, log_b, w, t)
        loglik, w_captured, w_background = responsibilities(log_a, log_b, w, share, t)
        return (
            log_a_raw,
            log_a,
            log_b,
            np.array(negbin_profile(k, S, w, wk, wS, 0.3, FLOOR, 15, 1e-10, False, t)),
            np.array(negbin_profile(k, S, w, wk, wS, 0.3, FLOOR, 15, 1e-10, True, t)),
            np.array([share, loglik]),
            w_captured,
            w_background,
        )

    one = run(1)
    for t in (3, 8):
        for a, b in zip(one, run(t)):
            assert np.array_equal(a, b)


def test_the_kernels_refuse_misaligned_or_impossible_rows():
    k, S, w = _rows(100)
    # interp_k is required on both negbin_rows and negbin_profile so every caller states its likelihood explicitly
    with pytest.raises(TypeError):
        negbin_rows(k, S, 1.0, 2.0, FLOOR)
    with pytest.raises(TypeError):
        negbin_profile(k, S, w, 1.0, 1.0, 0.5, FLOOR, 15, 1e-10)
    with pytest.raises(ValueError, match="aligned"):
        negbin_rows(k, S[:-1], 1.0, 2.0, FLOOR, False)
    with pytest.raises(ValueError, match="size"):
        negbin_rows(k, S, 1.0, 0.0, FLOOR, False)
    with pytest.raises(ValueError, match="rate_floor"):
        negbin_rows(k, S, 1.0, 2.0, 0.0, False)
    with pytest.raises(ValueError, match="aligned"):
        negbin_profile(k, S[:-1], w, 1.0, 1.0, 0.5, FLOOR, 15, 1e-10, True)
    with pytest.raises(ValueError, match="aligned"):
        negbin_profile(k, S, w[:-1], 1.0, 1.0, 0.5, FLOOR, 15, 1e-10, True)
    with pytest.raises(ValueError, match="rate_floor"):
        negbin_profile(k, S, w, 1.0, 1.0, 0.5, 0.0, 15, 1e-10, True)
    with pytest.raises(ValueError, match="share"):
        responsibilities(w, w, w, 0.0)
    with pytest.raises(TypeError):
        negbin_rows(k, S, 1.0, 2.0, FLOOR, False, 1, pool="not_a_pool")


def test_capture_law_pool_is_bit_identical_reusable_thread_safe_and_closes_cleanly():
    """A reusable CaptureLawPool produces exact same bits as single-threaded kernels across all thread counts
    (via both pool methods and the ``pool=`` keyword), serializes concurrent Python callers safely, handles empty
    inputs without spawning workers, and refuses reuse or re-entry after closing."""
    import concurrent.futures

    k, S, w = _rows()
    wk, wS = float(w @ k), float(w @ S)
    ref_la = negbin_rows(k, S, 0.8, 2.5, FLOOR, True, 1)
    ref_lb = negbin_rows(k, S, 12.0, 0.8, FLOOR, True, 1)
    ref_prof = negbin_profile(k, S, w, wk, wS, 0.3, FLOOR, 15, 1e-10, True, 1)
    ref_share = captured_share(ref_la, ref_lb, w, 1)
    ref_resp = responsibilities(ref_la, ref_lb, w, ref_share, 1)

    with pytest.raises(ValueError, match="n_threads"):
        CaptureLawPool(-1)

    for nt in (0, 1, 2, 3, 4, 8):
        with CaptureLawPool(nt) as pool:
            assert not pool.closed and pool.n_threads >= 1
            if nt > 0:
                assert pool.n_threads == nt
            # Small inline pass before lazy worker creation, then full parallel pass via methods and pool= kwarg
            assert np.array_equal(
                pool.negbin_rows(k[:10], S[:10], 0.8, 2.5, FLOOR, True), ref_la[:10]
            )
            assert np.array_equal(pool.negbin_rows(k, S, 0.8, 2.5, FLOOR, True), ref_la)
            assert pool.negbin_profile(k, S, w, wk, wS, 0.3, FLOOR, 15, 1e-10, True) == ref_prof
            assert pool.captured_share(ref_la, ref_lb, w) == ref_share
            r_m = pool.responsibilities(ref_la, ref_lb, w, ref_share)
            assert (
                r_m[0] == ref_resp[0]
                and np.array_equal(r_m[1], ref_resp[1])
                and np.array_equal(r_m[2], ref_resp[2])
            )
            assert np.array_equal(negbin_rows(k, S, 0.8, 2.5, FLOOR, True, 1, pool=pool), ref_la)
            assert (
                negbin_profile(k, S, w, wk, wS, 0.3, FLOOR, 15, 1e-10, True, 1, pool=pool)
                == ref_prof
            )
            assert captured_share(ref_la, ref_lb, w, 1, pool=pool) == ref_share
            r_k = responsibilities(ref_la, ref_lb, w, ref_share, 1, pool=pool)
            assert (
                r_k[0] == ref_resp[0]
                and np.array_equal(r_k[1], ref_resp[1])
                and np.array_equal(r_k[2], ref_resp[2])
            )
        assert pool.closed
        pool.close()  # idempotent
        with pytest.raises(ValueError, match="closed"):
            pool.__enter__()
        with pytest.raises(ValueError, match="closed"):
            pool.negbin_rows(k[:5], S[:5], 0.8, 2.5, FLOOR, True)
        with pytest.raises(ValueError, match="closed"):
            negbin_rows(k[:5], S[:5], 0.8, 2.5, FLOOR, True, 1, pool=pool)
        with pytest.raises(ValueError, match="closed"):
            pool.negbin_profile(k[:5], S[:5], w[:5], 1.0, 1.0, 0.3, FLOOR, 15, 1e-10, True)
        with pytest.raises(ValueError, match="closed"):
            pool.captured_share(ref_la[:5], ref_lb[:5], w[:5])
        with pytest.raises(ValueError, match="closed"):
            pool.responsibilities(ref_la[:5], ref_lb[:5], w[:5], 0.5)

    # Concurrent Python threads sharing one pool serialize cleanly and stay bit-exact
    with CaptureLawPool(4) as shared:

        def _work(_: int) -> bool:
            la = shared.negbin_rows(k, S, 0.8, 2.5, FLOOR, True)
            pr = shared.negbin_profile(k, S, w, wk, wS, 0.3, FLOOR, 15, 1e-10, True)
            return bool(np.array_equal(la, ref_la) and pr == ref_prof)

        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            assert all(ex.map(_work, range(12)))

    # Empty 0-row inputs work cleanly without starting workers
    with CaptureLawPool(4) as empty_pool:
        e = np.zeros(0, dtype=np.float64)
        assert empty_pool.negbin_rows(e, e, 1.0, 2.0, FLOOR, True).size == 0
        assert empty_pool.captured_share(e, e, e) == 0.0
        ll, wc, wb = empty_pool.responsibilities(e, e, e, 0.5)
        assert ll == 0.0 and wc.size == 0 and wb.size == 0


def test_capture_rows_leave_signgam_untouched():
    """The native workers must not use process-global storage for the sign of Gamma."""
    try:
        sign = ctypes.c_int.in_dll(ctypes.CDLL(None), "signgam")
    except ValueError:
        pytest.skip("The process does not export signgam")
    k, support, _ = _rows()
    saved = sign.value
    try:
        sign.value = -1
        negbin_rows(k, support, 0.8, 2.5, FLOOR, False, 4)
        observed = sign.value
    finally:
        sign.value = saved
    assert observed == -1
