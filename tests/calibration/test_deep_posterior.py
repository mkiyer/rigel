"""Resolve a deep slot between lattice points. The oracle integrates directly on log odds."""

import numpy as np
import pytest
from _psi_reference import cube_rows_of, psi_solve
from scipy.integrate import cumulative_trapezoid
from scipy.special import expit, logit

KAPPA = 0.99
LAM = np.linspace(-10.0, 10.0, 101)


def _integrate(plus, minus, center, *, extra=None):
    """Binomial times the Jeffreys reference, at up to 10,000 quadrature intervals per logit."""
    lam = np.linspace(center - 2, center + 2, 40_001)
    fg = expit(lam)
    p = 0.5 * fg + KAPPA * (1 - fg)
    logw = plus * np.log(p) + minus * np.log1p(-p) + 0.5 * np.log(fg * (1 - fg))
    if extra is not None:
        logw += extra(lam, fg)
    w = np.exp(logw - logw.max())
    cdf = cumulative_trapezoid(w, lam, initial=0.0)
    median = expit(np.interp(0.5 * cdf[-1], cdf, lam))
    mean = np.average(np.log(fg), weights=w)
    return median, np.average((np.log(fg) - mean) ** 2, weights=w)


@pytest.mark.parametrize("n", [1_000, 9_999, 10_000, 100_000, 9_500_000])
def test_depth_and_phase_between_coarse_nodes(n):
    # Include the published f_g=.52 case, exact nodes, halfway cases and both flanks.
    truth = np.r_[0.52, expit(np.arange(-1.2, 1.21, 0.075))]
    plus = n * (0.5 * truth + KAPPA * (1 - truth))
    minus = n - plus
    expected = np.array(
        [_integrate(p, m, logit(f)) for f, p, m in zip(truth, plus, minus, strict=True)]
    )
    allow = np.ones_like(plus, dtype=bool)
    kwargs = dict(kappa=KAPPA, n_grid=len(LAM), L=10.0)
    fit = psi_solve(plus, minus, allow, ~allow, **kwargs)
    np.testing.assert_allclose(fit.gdna_frac * n, expected[:, 0] * n, atol=3.0, rtol=0.0)
    np.testing.assert_allclose(fit.gdna_frac_var, expected[:, 1], rtol=0.002, atol=0.0)
    assert np.all(fit.gdna_frac_var > 0.0)
    mirror = psi_solve(minus, plus, ~allow, allow, n_threads=4, **kwargs)
    np.testing.assert_allclose(fit.gdna_frac, mirror.gdna_frac, atol=1e-10, rtol=0.0)
    threaded = psi_solve(plus, minus, allow, ~allow, n_threads=4, **kwargs)
    np.testing.assert_array_equal(fit.gdna_frac, threaded.gdna_frac)
    np.testing.assert_array_equal(fit.gdna_frac_var, threaded.gdna_frac_var)


def test_deep_readout_preserves_likelihood_and_message_coordinates():
    n = 100_000
    plus = n * (0.5 * 0.52 + KAPPA * 0.48)
    # Density prior, composition message, and RNA level profile have distinct coordinates.
    axis = np.linspace(-4.0, 4.0, 41)
    curve = -8.0 * (axis + 0.8) ** 2
    message = -9.0 * abs(LAM + 0.8)
    profile = -2.0 * (LAM + 1.2) ** 2
    rows = cube_rows_of({0: (profile, None, n, n / 2, 0.5)}, LAM)

    def extra(lam, fg):
        return (
            np.interp(np.log(1.5 * fg), axis, curve)
            + np.interp(lam, LAM, message)
            + np.interp(np.log(4 * (1 - fg)), LAM, profile)
        )

    fg, var = _integrate(plus, n - plus, 0.0, extra=extra)
    out = psi_solve(
        [plus],
        [n - plus],
        [True],
        [False],
        kappa=KAPPA,
        n_grid=len(LAM),
        L=10.0,
        gdna_prior=(axis, curve),
        gdna_support=([n], [n / 1.5]),
        row_logprior=message[None, :],
        cube_rows=rows,
    )
    assert out.gdna_frac[0] * n == pytest.approx(fg * n, abs=1.0)
    assert out.gdna_frac_var[0] == pytest.approx(var, rel=0.002)


def test_two_strand_readout_uses_original_rna_rate_axis():
    """A sharp composition row and two delivered RNA profiles enter through different axes."""

    def solve(lam):
        # Explicitly retain the original piecewise-linear functions on both grids.
        message = np.interp(lam, LAM, -22.0 * np.abs(LAM))
        pos = np.interp(lam, LAM, -3.0 * (LAM - 0.5) ** 2)
        neg = np.interp(lam, LAM, -6.0 * (LAM + 1.0) ** 2)
        return psi_solve(
            [12_000.0],
            [8_000.0],
            [True],
            [True],
            kappa=KAPPA,
            n_grid=len(lam),
            L=10.0,
            row_logprior=message[None, :],
            cube_rows=cube_rows_of({0: (pos, neg, 20_000, 5_000, 1.0)}, lam),
        )

    coarse = solve(LAM)
    dense = solve(np.linspace(-10.0, 10.0, 2001))
    assert coarse.gdna_frac_var[0] > 0.0
    assert coarse.gdna_frac_var[0] == pytest.approx(dense.gdna_frac_var[0], rel=0.02)
    for field in ("gdna_frac", "rna_pos_frac", "rna_neg_frac"):
        assert getattr(coarse, field)[0] == pytest.approx(getattr(dense, field)[0], abs=2e-4)


def test_separated_modes_keep_both_contributions():
    """Two distant peaks cannot be refined safely by cropping around the taller one."""
    row = np.full_like(LAM, -np.inf)
    row[[10, 90]] = [0.0, -0.1]
    fit = psi_solve(
        [5000],
        [5000],
        [True],
        [False],
        kappa=0.5,
        n_grid=len(LAM),
        L=10.0,
        row_logprior=row[None, :],
    )
    # The Jeffreys reference is symmetric, so the odds are fixed by the row itself.
    weight = expit(0.1)
    expected = weight * (1 - weight) * (LAM[90] ** 2)
    assert fit.gdna_frac_var[0] == pytest.approx(expected, rel=1e-10)
