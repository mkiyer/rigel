"""Numerical primitives in ``rigel.calibration.numeric``: agreement between log-domain truncated Beta integration
and the test's own linear ``beta_span`` on moderate counts, plus edge-case and deep-tail stability."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import betainc, betaincc, betaln

from rigel.calibration.numeric import beta_interval_moments, integrate_near, integrate_smooth


def beta_span(a, b, x1, x2):
    """The oracle: ``I_x2(a, b) − I_x1(a, b)``, the mass ``Beta(a, b)`` puts on ``[x1, x2]``, never negative. The upper
    tail goes through the complements, which keep their digits where both are near 1."""
    lower = betainc(a, b, x2) - betainc(a, b, x1)
    upper = betaincc(a, b, x1) - betaincc(a, b, x2)
    return np.maximum(np.where(betainc(a, b, x1) > 0.5, upper, lower), 0.0)


def log_span(a, b, x1, x2):
    return beta_interval_moments(a, b, x1, x2)[0]


def test_the_log_mass_matches_beta_span_across_moderate_counts():
    """On moderate counts (n = 1..1000), where the linear ``beta_span`` stays well above underflow, the log mass is its
    log across both tails, interior peaks and asymmetric intervals. The quadrature packs its nodes towards the end named
    first, so each order is held to the oracle and not to the other."""
    rng = np.random.default_rng(123)
    n = np.concatenate([np.arange(1, 30), np.array([50, 100, 250, 500, 1000])]).astype(float)
    # all zero, all n, balanced and random splits
    u = np.concatenate([np.zeros(n.size), n, np.floor(0.5 * n), rng.integers(0, n.astype(int) + 1)])
    a, b = u + 1.0, np.tile(n, 4) - u + 1.0
    checked = 0
    for x1, x2 in (
        (0.5, 0.99),
        (0.01, 0.5),
        (0.5, 0.95),
        (0.05, 0.5),
        (0.2, 0.8),
        (0, 0.5),
        (0.5, 1),
    ):
        mass = beta_span(a, b, x1, x2)
        safe = mass > 1e-100
        checked += int(safe.sum())
        for ends in ((x1, x2), (x2, x1)):
            got = log_span(a, b, *ends)
            assert np.all(np.isfinite(got)) and np.all(got <= 0.0)
            np.testing.assert_allclose(got[safe], np.log(mass[safe]), rtol=1e-8, atol=1e-8)
    assert checked > 500


def test_the_log_mass_at_its_edges():
    """A whole interval, a uniform density, a deep tail known in closed form, and nothing at all."""
    assert log_span([5.0], [3.0], 0.0, 1.0)[0] == pytest.approx(0.0, abs=1e-12)
    assert log_span([1.0], [1.0], 0.5, 0.95)[0] == pytest.approx(np.log(0.45), rel=1e-14)
    n = 1_000_000.0  # Beta(n + 1, 1) on [0.5, 0.99]
    exact = (n + 1.0) * np.log(0.99)
    assert log_span([n + 1.0], [1.0], 0.5, 0.99)[0] == pytest.approx(exact, rel=1e-12)
    assert all(x.shape == (0,) for x in beta_interval_moments([], [], 0.5, 0.95))


def test_beta_interval_moments_matches_direct_quadrature():
    """``beta_interval_moments`` returns consistent log mass, mean f, E[log f], and nonnegative Var(log f) matching
    high-precision quadrature, including when the constrained mode sits at f = 0 or very close to f = 0."""
    cases = [
        (1.0, 1.0, 0.99, 0.5),
        (41.0, 1.0, 0.99, 0.5),
        (39.0, 3.0, 0.99, 0.5),
        (74_250.0, 752.0, 0.99, 0.5),  # interior mode very close to q
        (74_501.0, 501.0, 0.99, 0.5),  # constrained mode at endpoint q
        (501.0, 74_501.0, 0.01, 0.5),  # reflected endpoint q
    ]
    for a_val, b_val, zero_end, one_end in cases:
        log_mass, mean_f, mean_lf, var_lf = beta_interval_moments(
            np.array([a_val]), np.array([b_val]), zero_end, one_end
        )
        span = one_end - zero_end
        x1, x2 = min(zero_end, one_end), max(zero_end, one_end)
        m = (a_val - 1.0) / (a_val + b_val - 2.0) if (a_val + b_val > 2.0) else 0.5 * (x1 + x2)
        p_star = float(np.clip(m, x1, x2))
        f_star = (p_star - zero_end) / span
        phi_star = (
            ((a_val - 1.0) * np.log(p_star) if a_val > 1.0 else 0.0)
            + ((b_val - 1.0) * np.log1p(-p_star) if b_val > 1.0 else 0.0)
            - float(betaln(a_val, b_val))
        )

        def w_fn(f, a=a_val, b=b_val, z=zero_end, s=span, ps=phi_star):
            p = z + s * f
            lp = (
                ((a - 1.0) * np.log(p) if a > 1.0 else 0.0)
                + ((b - 1.0) * np.log1p(-p) if b > 1.0 else 0.0)
                - float(betaln(a, b))
            )
            return float(np.exp(lp - ps))

        pts = sorted(
            {x for x in (f_star, f_star * 0.1, f_star * 10.0, 1e-4, 1e-2) if 0.0 < x < 1.0}
        )
        z_ref, _ = quad(w_fn, 0.0, 1.0, points=pts, epsabs=0, epsrel=1e-12, limit=400)
        mf_ref, _ = quad(
            lambda f: f * w_fn(f), 0.0, 1.0, points=pts, epsabs=0, epsrel=1e-12, limit=400
        )
        mlf_ref, _ = quad(
            lambda f: np.log(f) * w_fn(f), 0.0, 1.0, points=pts, epsabs=0, epsrel=1e-12, limit=400
        )
        m2_ref, _ = quad(
            lambda f: (np.log(f) ** 2) * w_fn(f),
            0.0,
            1.0,
            points=pts,
            epsabs=0,
            epsrel=1e-12,
            limit=400,
        )
        ls_ref = phi_star + np.log(z_ref) + np.log(abs(span))
        mf_ref /= z_ref
        mlf_ref /= z_ref
        var_ref = m2_ref / z_ref - mlf_ref**2

        assert log_mass[0] == pytest.approx(ls_ref, rel=1e-10, abs=1e-9)
        assert mean_f[0] == pytest.approx(mf_ref, rel=1e-9, abs=1e-12)
        assert mean_lf[0] == pytest.approx(mlf_ref, rel=1e-8, abs=1e-9)
        assert var_lf[0] >= 0.0
        assert var_lf[0] == pytest.approx(var_ref, rel=1e-6, abs=1e-7)


def test_beta_interval_extremes_and_validation():
    """Extreme endpoints (κ = 1), n = 10^9, p* within 1e-12 of an endpoint, ultra-narrow intervals, float64
    roundtrip hit_zero, block equivalence, and input validation."""
    # κ = 1.0 (zero_end = 1.0 and zero_end = 0.0)
    for zero_end, a_val, b_val in (
        (1.0, 1001.0, 1.0),
        (0.0, 1.0, 1001.0),
        (1.0, 991.0, 11.0),
        (0.0, 11.0, 991.0),
    ):
        ls, mf, mlf, vlf = beta_interval_moments([a_val], [b_val], zero_end, 0.5)
        assert np.isfinite(ls[0]) and ls[0] <= 0.0
        assert 0.0 <= mf[0] <= 1.0 and np.isfinite(mlf[0]) and np.isfinite(vlf[0]) and vlf[0] >= 0.0
    # Exact analytic at zero_end=1.0, a=1001, b=1: span = 1 - 0.5^1001 ≈ 1, E[f] = 1 / (0.5 * 1002)
    ls, mf, _, vlf = beta_interval_moments([1001.0], [1.0], 1.0, 0.5)
    assert ls[0] == pytest.approx(0.0, abs=1e-12)
    assert mf[0] == pytest.approx(1.0 / (0.5 * 1002.0), rel=1e-12)
    assert vlf[0] == pytest.approx(np.pi**2 / 6.0, rel=1e-2)

    # Extreme depth n = 10^9
    n = 1e9
    q = 0.99
    exact_ls_hi = (n + 1.0) * np.log(q)
    ls_m, mf_m, mlf_m, vlf_m = beta_interval_moments([n + 1.0], [1.0], q, 0.5)
    assert ls_m[0] == pytest.approx(exact_ls_hi, rel=1e-12)
    assert mf_m[0] == pytest.approx(q / ((q - 0.5) * (n + 2.0)), rel=1e-10)
    assert np.isfinite(mlf_m[0]) and vlf_m[0] == pytest.approx(np.pi**2 / 6.0, rel=1e-5)

    # p* within 1e-12 of an endpoint (both slightly inside and slightly outside)
    for offset in (-1e-12, 1e-12):
        p_target = 0.99 + offset
        a_near = p_target * 1e12 + 1.0
        b_near = (1.0 - p_target) * 1e12 + 1.0
        ls_n, mf_n, mlf_n, vlf_n = beta_interval_moments([a_near], [b_near], 0.99, 0.5)
        assert np.isfinite(ls_n[0]) and 0.0 <= mf_n[0] <= 1.0
        assert np.isfinite(mlf_n[0]) and np.isfinite(vlf_n[0]) and vlf_n[0] >= 0.0

    # Ultra-narrow interval x2 - x1 ≈ 1e-12 (beta_span loses its digits there)
    x_hi = 0.5 + 1e-12
    actual_width = x_hi - 0.5
    a_u, b_u = 101.0, 1.0
    exact_narrow = np.log(a_u) + (a_u - 1.0) * np.log(0.5) + np.log(actual_width)
    ls_w, mf_w, mlf_w, vlf_w = beta_interval_moments([a_u], [b_u], x_hi, 0.5)
    assert ls_w[0] == pytest.approx(exact_narrow, rel=1e-9, abs=1e-9)
    assert mf_w[0] == pytest.approx(0.5, rel=1e-6)
    assert np.isfinite(mlf_w[0]) and vlf_w[0] == pytest.approx(1.0, rel=1e-6)

    # Float64 roundtrip hit_zero case: 0.5 + (0.01 - 0.5) != 0.01 in IEEE 754, yet f_lo must hit 0 cleanly
    assert 0.5 + (0.01 - 0.5) != 0.01
    ls_h, mf_h, mlf_h, vlf_h = beta_interval_moments([2.0], [2.0], 0.01, 0.5)
    exact_span_h = 0.5 - (3.0 * 0.01**2 - 2.0 * 0.01**3)
    assert ls_h[0] == pytest.approx(np.log(exact_span_h), rel=1e-12)
    assert np.isfinite(mf_h[0]) and np.isfinite(mlf_h[0]) and vlf_h[0] > 0.0

    # Block-chunking equivalence: N = 5000 (> beta_quadrature_block = 4096) matches exact single-row calls
    rng = np.random.default_rng(9)
    n_blk = 5000
    a_blk = rng.integers(1, 5000, size=n_blk).astype(float)
    b_blk = rng.integers(1, 5000, size=n_blk).astype(float)
    ls_m_blk, mf_blk, mlf_blk, vlf_blk = beta_interval_moments(a_blk, b_blk, 0.99, 0.5)
    for idx in (0, 4095, 4096, 4999):
        s0, f0, l0, v0 = beta_interval_moments([a_blk[idx]], [b_blk[idx]], 0.99, 0.5)
        assert (
            ls_m_blk[idx] == s0[0]
            and mf_blk[idx] == f0[0]
            and mlf_blk[idx] == l0[0]
            and vlf_blk[idx] == v0[0]
        )

    # Validation errors in beta_interval_moments
    with pytest.raises(ValueError, match="a >= 1"):
        beta_interval_moments([0.5], [2.0], 0.99, 0.5)
    with pytest.raises(ValueError, match="a >= 1"):
        beta_interval_moments([2.0], [0.5], 0.99, 0.5)
    with pytest.raises(ValueError, match="a >= 1"):
        beta_interval_moments([np.nan], [2.0], 0.99, 0.5)
    with pytest.raises(ValueError, match="distinct"):
        beta_interval_moments([2.0], [2.0], 0.5, 0.5)
    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        beta_interval_moments([2.0], [2.0], 1.1, 0.5)
    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        beta_interval_moments([2.0], [2.0], -0.1, 0.5)
    with pytest.raises(ValueError, match="shape"):
        beta_interval_moments([2.0, 3.0], [2.0], 0.99, 0.5)


@pytest.mark.parametrize("width", [0.02, 0.2])
@pytest.mark.parametrize(
    "window",
    [
        (0.4, 0.6),
        (0.2, 0.5),
        (0.5, 0.9),
        (0.2, 0.45),
        (0.55, 0.9),
        (0.0, 0.1),
        (0.9, 1.0),
        (0.0, 1.0),
    ],
)
def test_the_integral_near_a_window_is_the_whole_one_wherever_the_window_lies(window, width):
    """A likelihood that peaks at one half: a window that holds it, one that cuts it off at either end, one that lies
    beside it and one far wider than it give the same integral and the same mean."""

    def log_likelihood(at):
        return -0.5 * ((at - 0.5) / width) ** 2

    whole, at, held, (low, high) = integrate_near(log_likelihood, *window)
    assert low < at[0] and at[-1] < high
    area = quad(lambda x: np.exp(log_likelihood(x)), 0.0, 1.0, points=[0.5], epsabs=1e-13)[0]
    assert whole == pytest.approx(np.log(area), abs=1e-3)
    assert held @ at == pytest.approx(0.5, abs=1e-3)


@pytest.mark.parametrize(
    "log_likelihood, peaks",
    [
        (lambda at: -3e6 * ((at - 0.004) * (at - 0.6)) ** 2 + at, [0.004, 0.6]),
        (lambda at: -3e6 * ((at - 0.31) * (at - 0.35)) ** 2, [0.31, 0.35]),
        (lambda at: 1e4 * (2.0 * at - 1.0) ** 2 + at, [0.0, 1.0]),
        (lambda at: -1e5 * at, [0.0]),
        (lambda at: -5e5 * (at - 0.77) ** 2, [0.77]),
        (lambda at: at, [0.5]),
    ],
)
def test_the_integral_of_a_smooth_likelihood_misses_no_peak(log_likelihood, peaks):
    """Two peaks inside of the range, one of which few nodes would meet, two that lie close together, one at either end, one
    at an end, one inside, each narrower than a hundredth of the range, and none at all: the mean and the mean square are
    those of an integral that is told where the peaks are."""
    held, (at, square) = integrate_smooth(lambda at: (log_likelihood(at), at, at**2))
    top = max(log_likelihood(peak) for peak in peaks)
    cuts = np.clip(np.add.outer(peaks, np.geomspace(1e-6, 1.0, 25)), 0.0, 1.0)
    cuts = np.unique(
        [0.0, 1.0, *cuts.ravel(), *np.clip(2.0 * np.array(peaks)[:, None] - cuts, 0.0, 1.0).ravel()]
    )

    def whole(power):
        return sum(
            quad(lambda x: x**power * np.exp(log_likelihood(x) - top), low, high, epsabs=1e-14)[0]
            for low, high in zip(cuts, cuts[1:])
        )

    assert held.sum() == pytest.approx(1.0, abs=1e-12)
    assert held @ at == pytest.approx(whole(1) / whole(0), abs=1e-6)
    assert held @ square == pytest.approx(whole(2) / whole(0), abs=1e-6)
