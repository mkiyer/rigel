"""Calibration's numerical and validation guards: each test fails on the code before its fix."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

from rigel._solve_impl import POLICY_SILENT, solve_blocks
from rigel._solve_impl.testing import row_precision, trigamma
from rigel.calibration.capture_efficiency import effective_counts, fit_capture_reading
from rigel.calibration.effective_length import (
    UNBOUNDED_REACH,
    contained_eff_length,
    crossing_eff_length,
)
from rigel.calibration.gdna_density import BackgroundLaw, background_law, log_negbinom
from rigel.calibration.intron_departure import (
    _background_quantiles,
    _log_truncated_quantiles,
    departure_evidence,
    fit_departure_prior,
)
from rigel.calibration.numeric import beta_interval_moments, log_beta_span
from rigel.calibration.shared_length_law import capture_mixture
from rigel.calibration.signature import BIT_EXON_POS


# ---------------------------------------------------------------------------
# 1. intron_departure: the truncated background's underflow and the mode's clamp
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("size", [np.inf, 1e6, 1e3])
def test_background_quantiles_stay_in_range_when_the_truncated_mass_underflows(size):
    """At mu = 2000 and count = 10, P(X <= 10) underflows: SciPy's quantile function returns -1 there."""
    mu = np.array([2000.0, 5000.0, 2.0])
    count = np.array([10.0, 10.0, 5.0])
    q = _background_quantiles(mu, size, count, 16)
    assert np.all(np.isfinite(q)) and np.all(q >= 0.0) and np.all(q <= count[:, None])
    # deep in the left tail the truncated law piles up at the count itself
    assert q[0].mean() >= 8.0 and q[1].mean() >= 8.0


def test_log_quantiles_agree_with_scipy_above_the_switch():
    """Above the switch both readings give the same quantiles, so moving it moves nothing."""
    u = (np.arange(64) + 0.5) / 64
    for mu, size, count in ((600.0, np.inf, 100), (900.0, 50.0, 40), (30.0, 5.0, 12)):
        q = _background_quantiles(np.array([mu]), size, np.array([float(count)]), 64)[0]
        np.testing.assert_array_equal(q, _log_truncated_quantiles(mu, size, count, u))


def test_intron_departure_pure_gdna_in_deep_left_tail_is_not_infinite_departure():
    """A 50/50 pure-gDNA intron at mu = 2000, count = 10 must have finite log_a and not read as +inf departure."""
    law = BackgroundLaw(
        log_rate=float(np.log(2.0)),
        size=np.inf,
        n_objects=100,
        total_exposure=100_000.0,
        departure=0.05,
        pooled_rate=2.0,
        kept=100.0,
    )
    log_a, log_b = departure_evidence(
        sense=np.array([5.0]),
        antisense=np.array([5.0]),
        exposure=np.array([1000.0]),  # mu = 2000 >> count = 10 -> cdf(10) == 0.0
        law=law,
        kappa=0.99,
    )
    assert np.isfinite(log_a[0]) and np.isfinite(log_b[0])
    # At f = 1 (pure gDNA), 5/10 antisense is right at the binomial mode p = 0.5, so background beats uniform f
    assert log_a[0] > log_b[0]


def test_departure_mode_never_rounds_to_one():
    """A prior mode one ulp-scale step below 1 puts the root where the bisection's midpoint rounds to 1.0."""
    law = BackgroundLaw(
        log_rate=float(np.log(0.001)),
        size=np.inf,
        n_objects=100,
        total_exposure=1e6,
        departure=0.05,
        pooled_rate=0.001,
        kept=100.0,
    )
    fit = fit_departure_prior(
        sense=np.full(50, 50.0),
        antisense=np.full(50, 50.0),
        exposure=np.full(50, 1.0),
        law=law,
        kappa=0.999,
        prior_mode=1.0 - 2.0**-50,
    )
    assert 0.0 < fit.departure < 1.0


# ---------------------------------------------------------------------------
# 2. solve_blocks: aliasing and the lanes' rates
# ---------------------------------------------------------------------------


def _minimal_solve_blocks_args(n: int = 4, K: int = 9):
    z_bool = np.zeros(n, dtype=bool)
    z_i64 = np.full(n, -1, dtype=np.int64)
    z_u16 = np.zeros(n, dtype=np.uint16)
    z_f64 = np.zeros(n, dtype=np.float64)
    z_mat = np.zeros((n, 2), dtype=np.float64)
    lam = np.linspace(-4.0, 4.0, K)
    blocks = np.array([[0, n, n]], dtype=np.int64)
    return dict(
        is_boundary=z_bool.copy(),
        is_exon=z_bool.copy(),
        free_pos=np.ones(n, dtype=bool),
        free_neg=z_bool.copy(),
        exon_pos=z_bool.copy(),
        exon_neg=z_bool.copy(),
        terminal=z_bool.copy(),
        left=z_i64.copy(),
        right=z_i64.copy(),
        flags=z_u16.copy(),
        cnt=z_mat.copy(),
        spliced=z_mat.copy(),
        sj_count=z_mat.copy(),
        sj_count_lo=z_mat.copy(),
        sj_count_hi=z_mat.copy(),
        route_rate_lo=z_mat.copy(),
        route_rate_hi=z_mat.copy(),
        eff_gdna=np.ones(n, dtype=np.float64),
        eff_rna=np.ones(n, dtype=np.float64),
        belief_fpos=np.full(n, 0.5, dtype=np.float64),
        belief_fneg=z_f64.copy(),
        belief_fg=np.full(n, 0.5, dtype=np.float64),
        blocks=blocks,
        kappa=0.95,
        disc=0.9,
        lam=lam,
        n_tilt=8,
        policy=POLICY_SILENT,
        rho_gdna=0.01,
        rho_rna=0.01,
        split_live=True,
        gdna=None,
        background=None,
        out_fpos=np.zeros(n, dtype=np.float64),
        out_fneg=np.zeros(n, dtype=np.float64),
        out_fg=np.zeros(n, dtype=np.float64),
        out_var=np.zeros(n, dtype=np.float64),
        out_has_composition=np.zeros(n, dtype=bool),
        atom=None,
        out_atom=None,
        diagnostics=None,
        n_threads=1,
    )


@pytest.mark.parametrize(
    ("rho_gdna", "rho_rna"),
    [(np.inf, 0.01), (0.01, np.inf), (np.nan, 0.01), (-1.0, 0.01), (0.01, -0.5)],
)
def test_solve_blocks_refuses_nonfinite_or_negative_rho(rho_gdna, rho_rna):
    args = _minimal_solve_blocks_args()
    args["rho_gdna"] = rho_gdna
    args["rho_rna"] = rho_rna
    with pytest.raises(ValueError, match="rho_gdna and rho_rna"):
        solve_blocks(**args)


def test_solve_blocks_refuses_aliased_belief_and_output_arrays():
    args = _minimal_solve_blocks_args()
    args["out_fg"] = args["belief_fg"]
    with pytest.raises(ValueError, match="overlaps"):
        solve_blocks(**args)

    args2 = _minimal_solve_blocks_args()
    atom_buf = np.full(4, -np.inf, dtype=np.float64)
    args2["atom"] = atom_buf
    args2["out_atom"] = atom_buf
    with pytest.raises(ValueError, match="overlaps"):
        solve_blocks(**args2)


# ---------------------------------------------------------------------------
# 3. trigamma and the intron row's precision
# ---------------------------------------------------------------------------


def test_trigamma_returns_instead_of_looping_at_nonpositive_x():
    assert np.isnan(trigamma(-1e20))
    assert np.isnan(trigamma(-1.5))
    assert np.isnan(trigamma(np.nan))
    assert np.isposinf(trigamma(0.0))
    assert trigamma(np.inf) == 0.0
    assert trigamma(1.0) == pytest.approx(np.pi**2 / 6.0, rel=1e-12)


def test_row_precision_of_a_narrow_row_near_the_lattice_edge():
    """On the production lattice a row 0.026 wide at 9.38: the one-pass variance cancelled to 2.7 % off."""
    lam = np.linspace(-10.0, 10.0, 101)
    row = -0.5 * ((lam - 9.3825) / 0.0263) ** 2
    w = [math.exp(r - row.max()) for r in row]
    z = math.fsum(w)
    mean = math.fsum(wk * x for wk, x in zip(w, lam, strict=True)) / z
    var = math.fsum(wk * (x - mean) ** 2 for wk, x in zip(w, lam, strict=True)) / z
    assert row_precision(row, lam) == pytest.approx(1.0 / var, rel=1e-12)


# ---------------------------------------------------------------------------
# 4. Python numerical primitives, effective lengths and capture
# ---------------------------------------------------------------------------


def test_beta_helpers_refuse_infinite_shapes_and_nan_bounds_but_take_infinite_bounds():
    with pytest.raises(ValueError, match="finite a >= 1"):
        log_beta_span(np.inf, 2.0, 0.1, 0.9)
    with pytest.raises(ValueError, match="not NaN"):
        log_beta_span(2.0, 2.0, np.nan, 0.9)
    with pytest.raises(ValueError, match="finite a >= 1"):
        beta_interval_moments([np.inf], [2.0], 0.1, 0.9)
    # an infinite bound is the edge of the support
    assert log_beta_span(2.0, 2.0, -np.inf, 0.5) == log_beta_span(2.0, 2.0, 0.0, 0.5)
    assert log_beta_span(2.0, 2.0, 0.5, np.inf) == log_beta_span(2.0, 2.0, 0.5, 1.0)


def test_log_negbinom_matches_gammaln_definition_at_large_n():
    from scipy.special import gammaln

    n = np.array([0.0, 1.0, 10.0, 1e6])
    lam = np.array([5.0, 5.0, 10.0, 1e6])
    size = 25.0
    got = log_negbinom(n, lam, size)
    ref = (
        gammaln(n + size)
        - gammaln(size)
        - gammaln(n + 1.0)
        + size * (np.log(size) - np.log(size + lam))
        + n * (np.log(lam) - np.log(size + lam))
    )
    np.testing.assert_allclose(got, ref, rtol=1e-12, atol=1e-12)


def test_background_law_filters_zero_exposure_objects():
    rng = np.random.default_rng(7)
    e = rng.uniform(500.0, 2000.0, size=200)
    n = rng.poisson(0.02 * e).astype(float)
    law_clean = background_law(n, e, 0.05)
    law_with_zeros = background_law(
        np.concatenate([n, np.array([0.0, 10.0, 100.0])]),
        np.concatenate([e, np.array([0.0, 0.0, 0.0])]),
        0.05,
    )
    assert law_with_zeros.n_objects == law_clean.n_objects
    assert law_with_zeros.log_rate == pytest.approx(law_clean.log_rate, rel=1e-12)
    assert law_with_zeros.size == pytest.approx(law_clean.size, rel=1e-12)


def test_effective_length_handles_inf_reaches_without_nan_or_warning():
    pmf = np.zeros(101, dtype=np.float64)
    pmf[50] = 1.0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ce = contained_eff_length(np.array([10.0, 100.0, np.inf]), pmf)
        xe = crossing_eff_length(
            pmf, np.array([10.0, np.inf, np.inf]), np.array([np.inf, 20.0, np.inf])
        )
    assert np.isposinf(ce[2])
    expected_xe = crossing_eff_length(
        pmf,
        np.array([10.0, UNBOUNDED_REACH, UNBOUNDED_REACH]),
        np.array([UNBOUNDED_REACH, 20.0, UNBOUNDED_REACH]),
    )
    np.testing.assert_allclose(xe, expected_xe, rtol=0.0, atol=0.0)


def test_capture_mixture_at_kappa_one_with_mass_at_zero_and_rejects_gt_one():
    g = np.array([0.1, 0.4, 0.5], dtype=np.float64)
    r = np.array([0.05, 0.25, 0.7], dtype=np.float64)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        tilted, c = capture_mixture(g, r, kappa=1.0)
    assert np.all(np.isfinite(tilted)) and 0.0 <= c < 1.0
    with pytest.raises(ValueError, match="kappa"):
        capture_mixture(g, r, kappa=1.5)


def test_capture_reader_sanitizes_negative_and_nonfinite_inputs():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        k_eff, s_eff = effective_counts(
            np.array([-1.0, np.nan, np.inf, 2.0]),
            np.array([10.0, 10.0, 10.0, -5.0]),
            np.array([1.0, 1.0, 1.0, 1.0]),
            np.array([0.0, 0.0, 0.0, 0.0]),
        )
    np.testing.assert_array_equal(k_eff, 0.0)
    np.testing.assert_array_equal(s_eff, 0.0)

    sig = np.full(6, BIT_EXON_POS, dtype=np.uint8)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        reading = fit_capture_reading(
            sig,
            np.array([-1.0, np.nan, np.inf, 10.0, 10.0, 100.0]),
            np.array([100.0, 100.0, 100.0, -10.0, 100.0, 100.0]),
            np.array([1.0, -2.0, np.nan, 10.0, 10.0, 100.0]),
            np.array([0.0, np.nan, np.inf, 0.0, 0.0, 0.0]),
            np.array([-1.0, np.nan]),
            np.array([10.0, np.inf]),
            np.array([1.0, -1.0]),
            np.array([0.0, np.inf]),
            # three regions on one reference hold the two boundaries; the rest stand alone
            ref_id=np.array([0, 0, 0, 1, 2, 3], dtype=np.int32),
            boundary_conserved_share=np.array([10.0, 10.0]),
        )
    assert np.all(np.isfinite(reading.efficiency_region)) and np.all(reading.efficiency_region > 0)
    assert np.all(np.isfinite(reading.efficiency_boundary)) and np.all(
        reading.efficiency_boundary > 0
    )
    assert 0.0 <= reading.weight <= 1.0
    assert math.isfinite(reading.saturation) and reading.saturation >= 1.0
