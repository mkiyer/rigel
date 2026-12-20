"""Safety, numerical accuracy, boundary-validation, and thread-determinism gates for `_solve_impl`."""

from __future__ import annotations

import math
from decimal import Decimal, getcontext

import numpy as np
import pytest
from _synthetic import make_chain_parts
from rigel._solve_impl import POLICY_SILENT, psi_solve, solve_blocks
from rigel._solve_impl import testing as R
from scipy.special import expit, logsumexp, ndtri, polygamma

from rigel.calibration import gdna_density
from rigel.calibration import splice_graph as SG
from rigel.calibration import sweep as SW
from rigel.calibration.diagnostics import SweepDiagnostics
from rigel.calibration.messages.transfer import TransferPolicy
from rigel.calibration.region_geometry import init_beliefs
from rigel.calibration.signature import (
    BIT_EXON_NEG,
    BIT_EXON_POS,
    BIT_INTRON_NEG,
    BIT_INTRON_POS,
)
from rigel.calibration.strand_balance import StrandBalance

# ══════════════════════════════════════════════════════════════════════════════════════════════════
# Splice-out log-space marginalisation (deep-tail preservation)
# ══════════════════════════════════════════════════════════════════════════════════════════════════


def _splice_out_reference(sender, grid, n_u, n_s, a_g_b, a_g_e, a_r_b, a_r_e, splice_rate, nodes):
    sd = np.sqrt(polygamma(1, n_s + 0.5) + polygamma(1, n_u + 0.5))
    frac = expit(grid)
    g_log = np.log(np.maximum(n_u * frac / a_g_b * a_g_e, 1e-300))
    r_unspl = n_u * (1.0 - frac) / a_r_b
    vals = []
    for node in nodes:
        s = splice_rate * np.exp(node * sd)
        loc = g_log - np.log(np.maximum((r_unspl + s) * a_r_e, 1e-300))
        vals.append(np.interp(loc, grid, sender - np.max(sender)))
    out = logsumexp(vals, axis=0) - np.log(len(nodes))
    out -= np.max(out)
    return out


def test_splice_out_row_preserves_deep_tail_variation():
    """A steep sender row whose quadrature values all sit far below -690.78 nats must preserve full
    relative log-likelihood variation (matching per-cell logsumexp to machine precision)."""
    grid = np.linspace(-8.0, 8.0, 65)
    sender = 100.0 * (grid - 8.0)
    nodes = ndtri((np.arange(9) + 0.5) / 9.0)
    native = R.splice_out_row(sender, grid, 1000.0, 1000.0, 1.0, 1.0, 1.0, 1.0, 10000.0, nodes)
    ref = _splice_out_reference(sender, grid, 1000.0, 1000.0, 1.0, 1.0, 1.0, 1.0, 10000.0, nodes)
    assert np.ptp(native) == pytest.approx(574.7055375229866, rel=1e-12)
    np.testing.assert_allclose(native, ref, atol=1e-11, rtol=1e-12)


@pytest.mark.parametrize("slope", [50.0, 200.0, 500.0])
def test_splice_out_row_is_shift_invariant_in_extreme_tails(slope):
    grid = np.linspace(-8.0, 8.0, 65)
    base = slope * (grid - 8.0)
    nodes = ndtri((np.arange(9) + 0.5) / 9.0)
    ref = _splice_out_reference(base, grid, 500.0, 500.0, 1.0, 1.0, 1.0, 1.0, 20000.0, nodes)
    for shift in (-1e5, 0.0, 1e5):
        got = R.splice_out_row(base + shift, grid, 500.0, 500.0, 1.0, 1.0, 1.0, 1.0, 20000.0, nodes)
        np.testing.assert_allclose(got, ref, atol=1e-10, rtol=1e-12)


def test_splice_out_row_handles_partial_and_all_neginf_and_empty_nodes():
    grid = np.linspace(-6.0, 6.0, 49)
    nodes = ndtri((np.arange(9) + 0.5) / 9.0)

    # All -inf sender -> flat zeros, no NaN
    all_neg = np.full_like(grid, -np.inf)
    got_all = R.splice_out_row(all_neg, grid, 100.0, 100.0, 1.0, 1.0, 1.0, 1.0, 50.0, nodes)
    assert np.all(np.isfinite(got_all))
    np.testing.assert_array_equal(got_all, np.zeros_like(grid))

    # Partial -inf sender (impossible on the low half, sloped on the high half)
    partial = np.where(grid < 0.0, -np.inf, -20.0 * (grid - 3.0) ** 2)
    got_partial = R.splice_out_row(partial, grid, 100.0, 100.0, 1.0, 1.0, 1.0, 1.0, 50.0, nodes)
    assert not np.any(np.isnan(got_partial))
    assert np.max(got_partial) == pytest.approx(0.0, abs=1e-12)
    assert np.any(np.isneginf(got_partial)) or np.ptp(got_partial) > 1.0

    # Empty nodes -> flat zeros
    got_empty = R.splice_out_row(
        -(grid**2), grid, 100.0, 100.0, 1.0, 1.0, 1.0, 1.0, 50.0, np.empty(0, np.float64)
    )
    np.testing.assert_array_equal(got_empty, np.zeros_like(grid))

    # Interior NaN in sender or quadrature nodes must propagate NaN (never silently flatten to 0.0)
    with_nan = -(grid**2)
    with_nan[len(grid) // 2] = np.nan
    got_nan_sender = R.splice_out_row(with_nan, grid, 100.0, 100.0, 1.0, 1.0, 1.0, 1.0, 50.0, nodes)
    assert np.all(np.isnan(got_nan_sender))

    nan_nodes = nodes.copy()
    nan_nodes[4] = np.nan
    got_nan_nodes = R.splice_out_row(
        -(grid**2), grid, 100.0, 100.0, 1.0, 1.0, 1.0, 1.0, 50.0, nan_nodes
    )
    assert np.all(np.isnan(got_nan_nodes))


# ══════════════════════════════════════════════════════════════════════════════════════════════════
# Native log_negbinom stability across sizes up to the Poisson limit
# ══════════════════════════════════════════════════════════════════════════════════════════════════


def _decimal_log_negbinom_int(g_int: int, mu_f: float, r_f: float) -> float:
    getcontext().prec = 60
    mu = Decimal(str(mu_f))
    r = Decimal(str(r_f))
    g = Decimal(g_int)
    delta = sum((Decimal(1) + Decimal(k) / r).ln() for k in range(g_int))
    lg_g1 = sum(Decimal(k).ln() for k in range(1, g_int + 1))
    val = (
        delta
        - lg_g1
        + (g * mu.ln() if g_int > 0 else Decimal(0))
        - (r + g) * (Decimal(1) + mu / r).ln()
    )
    return float(val)


def test_log_negbinom_converges_cleanly_to_poisson_at_large_size():
    """At g=2, mu=1, log_negbinom must approach the Poisson limit -1.693147180559945 smoothly
    without catastrophic cancellation even at r = 1e16 and r = +inf."""
    poisson = 2.0 * math.log(1.0) - 1.0 - math.lgamma(3.0)
    for r in (1e6, 1e8, 1e9, 1e10, 1e12, 1e16, 1e30, math.inf):
        val = R.log_negbinom(2.0, 1.0, r)
        assert math.isfinite(val)
        if math.isfinite(r):
            ref = _decimal_log_negbinom_int(2, 1.0, r)
            assert val == pytest.approx(ref, rel=1e-13, abs=1e-13)
            if r <= 1e12:
                # Leading correction to Poisson for g=2, mu=1 is ((g-mu)^2 - g)/(2r) = -0.5/r
                assert (val - poisson) == pytest.approx(-0.5 / r, rel=1e-3)
        else:
            assert val == pytest.approx(poisson, rel=1e-15, abs=1e-15)
    assert R.log_negbinom(2.0, 1.0, 1e16) == pytest.approx(poisson, abs=1e-13)


def test_log_negbinom_matches_decimal_and_python_reference_across_domain():
    """Check integer and fractional g across small, moderate, crossover, huge, and infinite size."""
    # Integer g against 60-digit Decimal across the whole size spectrum
    for g in (0, 1, 2, 10, 100):
        for mu in (1e-4, 0.5, 1.0, 15.0, 100.0):
            for r in (1e-3, 0.5, 1.0, 11.9, 12.0, 12.1, 100.0, 1e6, 1e9, 1e12, 1e16, 1e30):
                got = R.log_negbinom(float(g), mu, r)
                ref = _decimal_log_negbinom_int(g, mu, r)
                assert got == pytest.approx(ref, rel=1e-12, abs=1e-12), (g, mu, r, got, ref)

    # Fractional g against Python gdna_density.log_negbinom (where betaln is accurate) and Poisson limit
    for g in (0.0, 0.25, 0.5, 2.3, 10.7, 50.5):
        for mu in (0.1, 1.0, 10.0):
            for r in (1e-3, 0.5, 1.0, 11.9, 12.0, 12.1, 100.0, 1e4):
                got = R.log_negbinom(g, mu, r)
                py = float(gdna_density.log_negbinom(g, mu, r))
                assert got == pytest.approx(py, rel=1e-11, abs=1e-11), (g, mu, r, got, py)
            pois = (g * math.log(mu) if g > 0.0 else 0.0) - mu - math.lgamma(g + 1.0)
            for r in (1e16, 1e30, math.inf):
                got = R.log_negbinom(g, mu, r)
                assert got == pytest.approx(pois, rel=1e-11, abs=1e-11), (g, mu, r, got, pois)


def test_log_negbinom_boundary_and_extreme_values():
    poisson_2_1 = 2.0 * math.log(1.0) - 1.0 - math.lgamma(3.0)
    assert R.log_negbinom(0.0, 0.0, 10.0) == 0.0
    assert R.log_negbinom(0.0, 0.0, math.inf) == 0.0
    assert math.isinf(R.log_negbinom(1.5, 0.0, 10.0)) and R.log_negbinom(1.5, 0.0, 10.0) < 0.0
    assert (
        math.isinf(R.log_negbinom(1.0, 0.0, math.inf)) and R.log_negbinom(1.0, 0.0, math.inf) < 0.0
    )
    assert math.isinf(R.log_negbinom(-1.0, 1.0, 10.0)) and R.log_negbinom(-1.0, 1.0, 10.0) < 0.0
    assert R.log_negbinom(0.0, 5.0, math.inf) == pytest.approx(-5.0, abs=1e-15)
    # Near DBL_MAX size must not overflow 2*x + y to +inf / NaN
    assert R.log_negbinom(2.0, 1.0, 1e308) == pytest.approx(poisson_2_1, abs=1e-13)
    assert R.log_negbinom(0.0, 1e-20, 1e308) == pytest.approx(-1e-20, rel=1e-13)
    # Infinite g or mu must return -inf, not NaN
    assert np.isneginf(R.log_negbinom(math.inf, 1.0, 10.0))
    assert np.isneginf(R.log_negbinom(math.inf, 1.0, math.inf))
    assert np.isneginf(R.log_negbinom(2.0, math.inf, math.inf))
    assert np.isneginf(R.log_negbinom(2.0, math.inf, 10.0))
    assert np.isneginf(R.log_negbinom(0.0, math.inf, 10.0))
    # Invalid distribution parameters (mu < 0 or size <= 0) must return NaN even when mu == 0 or g == 0
    assert math.isnan(R.log_negbinom(0.0, -1.0, 10.0))
    assert math.isnan(R.log_negbinom(2.0, -1.0, 10.0))
    assert math.isnan(R.log_negbinom(0.0, 0.0, 0.0))
    assert math.isnan(R.log_negbinom(0.0, 0.0, -5.0))
    assert math.isnan(R.log_negbinom(2.0, 1.0, 0.0))
    assert math.isnan(R.log_negbinom(2.0, 1.0, -1.0))
    # Huge mu / r ratio must not overflow to NaN
    extreme = R.log_negbinom(2.0, 1e200, 1e-100)
    assert math.isfinite(extreme) and extreme < 0.0


def test_intron_abundance_solve_blocks_stable_at_huge_background_size():
    """solve_blocks with background size = 1e16 must agree with the Poisson limit instead of
    producing spurious positive log-likelihoods from lgamma cancellation."""
    sigs = [0, 0, BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS, 0, 0]
    parts = make_chain_parts(
        sigs,
        region_size_bp=2000.0,
        region_pos=np.array([10.0, 10.0, 100.0, 50.0, 100.0, 10.0, 10.0]),
        region_neg=np.array([10.0, 10.0, 100.0, 50.0, 100.0, 10.0, 10.0]),
    )
    belief = init_beliefs(
        parts.geometry, parts.statics, rna_sense_frac=0.5, n_grid=65, logodds_window=8.0
    )
    law_1e8 = gdna_density.BackgroundLaw(
        log_rate=math.log(20.0 / 1800.0),
        size=1e8,
        departure=0.05,
        pooled_rate=20.0 / 1800.0,
        n_objects=4,
        kept=4.0,
        total_exposure=7200.0,
    )
    law_1e16 = gdna_density.BackgroundLaw(
        log_rate=law_1e8.log_rate,
        size=1e16,
        departure=0.05,
        pooled_rate=law_1e8.pooled_rate,
        n_objects=4,
        kept=4.0,
        total_exposure=7200.0,
    )
    from rigel.calibration.messages.silent import SilentPolicy

    out_1e8 = SW.solve_chain(
        parts.chain,
        parts.statics,
        parts.geometry,
        belief,
        parts.region_arrays,
        strand=StrandBalance(0.5, 1000, False),
        n_grid=65,
        logodds_window=8.0,
        background=law_1e8,
        policy=SilentPolicy(),
    )
    out_1e16 = SW.solve_chain(
        parts.chain,
        parts.statics,
        parts.geometry,
        belief,
        parts.region_arrays,
        strand=StrandBalance(0.5, 1000, False),
        n_grid=65,
        logodds_window=8.0,
        background=law_1e16,
        policy=SilentPolicy(),
    )
    assert np.all(np.isfinite(out_1e16.f_g))
    np.testing.assert_allclose(out_1e16.f_g, out_1e8.f_g, atol=1e-6)


# ══════════════════════════════════════════════════════════════════════════════════════════════════
# Overflow-safe Poisson / tail / all-impossible rows, bounded blur, terminus floor
# ══════════════════════════════════════════════════════════════════════════════════════════════════


def test_poisson_level_and_total_tail_avoid_nan_on_overflow_and_zero():
    # Overflowing upper cells with finite lower cells
    u = np.array([0.0, 5.0, 720.0, 900.0])
    row = R.poisson_level(u, 10.0, 1.0, 1.0)
    assert not np.any(np.isnan(row))
    assert np.isfinite(row[0]) and np.isfinite(row[1])
    assert np.isneginf(row[2]) and np.isneginf(row[3])
    assert np.max(row) == 0.0

    # Zero count with overflowing cells
    row0 = R.poisson_level(u, 0.0, 1.0, 1.0)
    assert not np.any(np.isnan(row0))
    assert row0[0] == 0.0 and np.isneginf(row0[2]) and np.isneginf(row0[3])

    # All-overflowing cells -> all-impossible row normalizes to flat 0.0, never NaN
    u_all_big = np.array([800.0, 850.0, 900.0])
    row_imp = R.poisson_level(u_all_big, 5.0, 1.0, 1.0)
    np.testing.assert_array_equal(row_imp, np.zeros_like(u_all_big))

    # Huge rho_ref * a whose product overflows float64, compensated by negative u
    u_shift = np.linspace(-925.0, -915.0, 11)
    row_big_prod = R.poisson_level(u_shift, 10.0, 1e200, 1e200)
    assert np.all(np.isfinite(row_big_prod))
    assert np.max(row_big_prod) == 0.0 and np.ptp(row_big_prod) > 1.0

    # total_tail edge cases (including NaN and negative n propagation)
    assert np.isneginf(R.total_tail(math.inf, 5.0))
    assert np.isneginf(R.total_tail(math.inf, 0.0))
    assert R.total_tail(10.0, 0.0) == -10.0
    assert R.total_tail(0.0, 0.0) == 0.0
    assert R.total_tail(2.0, 5.0) == 0.0
    assert math.isnan(R.total_tail(math.nan, 5.0))
    assert math.isnan(R.total_tail(5.0, math.nan))
    assert math.isnan(R.total_tail(5.0, -1.0))
    big_ratio = R.total_tail(1e300, 1e-200)
    assert math.isfinite(big_ratio) and big_ratio < 0.0

    # poisson_level must propagate NaN and negative n (never silently turn into -c or -inf)
    assert np.all(np.isnan(R.poisson_level(u, math.nan, 1.0, 1.0)))
    assert np.all(np.isnan(R.poisson_level(u, -1.0, 1.0, 1.0)))
    assert np.all(np.isnan(R.poisson_level(np.array([0.0, math.nan, 2.0]), 5.0, 1.0, 1.0)))

    # level_of_profile with overflowing u and n=0 must not produce NaN
    lam = np.linspace(-6.0, 6.0, 25)
    prof = -0.5 * lam**2
    u_ext = np.linspace(-2.0, 800.0, 25)
    lvl = R.level_of_profile(prof, lam, u_ext, 10.0, 1.0, 1.0)
    assert not np.any(np.isnan(lvl))
    assert np.max(lvl) == 0.0
    lvl0 = R.level_of_profile(prof, lam, u_ext, 0.0, 1.0, 1.0)
    assert not np.any(np.isnan(lvl0))


def test_all_impossible_rows_normalize_cleanly_without_nan():
    grid = np.linspace(-4.0, 4.0, 17)
    imp = np.full_like(grid, -np.inf)
    np.testing.assert_array_equal(R.blur_row(imp, grid, 1.0), np.zeros_like(grid))
    np.testing.assert_array_equal(R.lower_side(imp), np.zeros_like(grid))
    # Interior NaN must propagate consistently across both direct and asymptotic blur paths
    nan_row = -(grid**2)
    nan_row[len(grid) // 2] = np.nan
    assert np.all(np.isnan(R.blur_row(nan_row, grid, 1.0)))
    assert np.all(np.isnan(R.blur_row(nan_row, grid, 1e30)))
    assert np.all(np.isnan(R.blur_row(nan_row, grid, math.inf)))


def test_blur_radius_and_broad_kernels_are_bounded_and_continuous():
    """blur_radius must never overflow int32, and huge-variance blur_row / flux_level must
    evaluate smoothly and approach the flat limit without huge allocations."""
    int32_max = (1 << 31) - 1
    for v, step in (
        (1e30, 0.1),
        (math.inf, 0.1),
        (1.0, 1e-30),
        (0.0, 0.1),
        (-1.0, 0.1),
        (math.nan, 0.1),
        (1.0, 0.0),
    ):
        r = R.blur_radius(v, step)
        assert isinstance(r, int)
        assert r >= 1
        assert 2 * r + 1 <= int32_max
    assert R.blur_radius(1.0, math.inf) == 1

    grid = np.linspace(-10.0, 10.0, 101)
    step = float(grid[1] - grid[0])
    row = -50.0 * (grid - 2.0) ** 2

    # Continuity across the direct/asymptotic crossover (half = 65536 vs 65537; v changes by ~3.05e-5)
    v_lo = (65536 * step / 4.0) ** 2
    v_hi = (65537 * step / 4.0) ** 2
    b_lo = R.blur_row(row, grid, v_lo)
    b_hi = R.blur_row(row, grid, v_hi)
    np.testing.assert_allclose(b_lo, b_hi, atol=1e-9, rtol=1e-4)

    # Extreme variances stay finite and converge to the flat limit
    b_huge = R.blur_row(row, grid, 1e30)
    assert np.all(np.isfinite(b_huge))
    assert np.ptp(b_huge) < 1e-9

    b_max = R.blur_row(row, grid, 1e300)
    assert np.all(np.isfinite(b_max))
    assert np.ptp(b_max) < 1e-12

    b_inf = R.blur_row(row, grid, math.inf)
    np.testing.assert_array_equal(b_inf, np.zeros_like(grid))

    # flux_level at huge and infinite variance
    fl_huge = R.flux_level(grid, 10.0, 1.0, 1.0, 1e30)
    assert fl_huge is not None and np.all(np.isfinite(fl_huge))
    assert np.all(np.diff(fl_huge) >= -1e-15)
    assert np.ptp(fl_huge) < 1e-12

    fl_inf = R.flux_level(grid, 10.0, 1.0, 1.0, math.inf)
    assert fl_inf is not None
    np.testing.assert_array_equal(fl_inf, np.zeros_like(grid))


def test_terminus_rules_clamps_tiny_f_pred_without_inf_or_nan():
    """At a terminus boundary where the inside exon is vastly denser than the boundary,
    f_b / r_mode can underflow below FRACTION_EDGE (or to 0); terminus_rules must keep v_level finite."""
    lam = np.linspace(-8.0, 8.0, 65)
    # 3 slots: outside exon (0), TSS+ boundary (1), inside exon (2)
    # Both b=1 and i=2 have valid interior strand modes (p between 0.5 and kappa=0.99).
    tables = R.transfer_prepare(
        lam=lam,
        is_boundary=np.array([False, True, False]),
        is_exon=np.array([True, False, True]),
        free_pos=np.array([True, True, True]),
        free_neg=np.array([False, False, False]),
        exon_pos=np.array([True, False, True]),
        exon_neg=np.array([False, False, False]),
        terminal=np.array([False, False, False]),
        left=np.array([-1, 0, 1], np.int64),
        right=np.array([1, 2, -1], np.int64),
        flags=np.array([0, SG.FLAG_TSS_POS, 0], np.uint16),
        # Inside exon has 1e200x higher density than boundary -> f_b / r_mode underflows to 0
        cnt=np.array([[75.0, 25.0], [75.0, 25.0], [7.5e200, 2.5e200]], np.float64),
        spliced=np.zeros((3, 2), np.float64),
        sj_count=np.zeros((3, 2), np.float64),
        sj_count_lo=np.zeros((3, 2), np.float64),
        sj_count_hi=np.zeros((3, 2), np.float64),
        route_rate_lo=np.zeros((3, 2), np.float64),
        route_rate_hi=np.zeros((3, 2), np.float64),
        eff_gdna=np.array([100.0, 100.0, 1e-150], np.float64),
        eff_rna=np.array([100.0, 100.0, 100.0], np.float64),
        has_own_composition=np.array([True, True, True]),
        kappa=0.99,
        rho_gdna=1.0,
        rho_rna=1.0,
        split_live=True,
    )
    faces = tables["faces"]
    assert faces["kind"][2, 0] == R.RULE_CODES["level"]
    v_level = float(faces["var"][2, 0])
    assert math.isfinite(v_level) and v_level > 0.0
    bound_idx = int(faces["row2"][2, 0])
    assert bound_idx >= 0
    bound_row = faces["rows"][bound_idx]
    assert np.all(np.isfinite(bound_row))
    # Log-space evaluation preserves the exact non-flat bound shape instead of overflowing to 0.0
    log_scale = math.log(1e201) - math.log(1e-150)
    log_d = math.log(1.0)
    x_ref = (
        np.maximum(
            np.where(lam < 0.0, lam - np.log1p(np.exp(lam)), -np.log1p(np.exp(-lam))) + log_scale,
            math.log(1e-300),
        )
        - log_d
    )
    expected_bound = -0.5 * np.maximum(x_ref, 0.0) ** 2 / v_level
    expected_bound -= expected_bound.max()
    assert np.ptp(bound_row) > R.FLAT_ROW_SPREAD
    np.testing.assert_allclose(bound_row, expected_bound, atol=1e-12, rtol=1e-12)
    map_idx = int(faces["row"][2, 0])
    assert map_idx >= 0
    assert np.all(np.isfinite(faces["rows"][map_idx]))


# ══════════════════════════════════════════════════════════════════════════════════════════════════
# Binding boundary validation (refusals before GIL release)
# ══════════════════════════════════════════════════════════════════════════════════════════════════


def _valid_solve_blocks_kwargs(n: int = 5, K: int = 11):
    z1 = np.zeros(n, np.float64)
    z2 = np.zeros((n, 2), np.float64)
    b_false = np.zeros(n, bool)
    b_true = np.ones(n, bool)
    left = np.arange(-1, n - 1, dtype=np.int64)
    right = np.append(np.arange(1, n, dtype=np.int64), -1)
    return {
        "is_boundary": b_false.copy(),
        "is_exon": b_true.copy(),
        "free_pos": b_true.copy(),
        "free_neg": b_false.copy(),
        "exon_pos": b_true.copy(),
        "exon_neg": b_false.copy(),
        "terminal": b_false.copy(),
        "left": left,
        "right": right,
        "flags": np.zeros(n, np.uint16),
        "cnt": np.full((n, 2), 5.0, np.float64),
        "spliced": z2.copy(),
        "sj_count": z2.copy(),
        "sj_count_lo": z2.copy(),
        "sj_count_hi": z2.copy(),
        "route_rate_lo": z2.copy(),
        "route_rate_hi": z2.copy(),
        "eff_gdna": np.full(n, 100.0, np.float64),
        "eff_rna": np.full(n, 100.0, np.float64),
        "belief_fpos": np.full(n, 0.5, np.float64),
        "belief_fneg": z1.copy(),
        "belief_fg": np.full(n, 0.5, np.float64),
        "blocks": np.array([[0, n, n]], np.int64),
        "kappa": 0.95,
        "disc": 0.8,
        "lam": np.linspace(-5.0, 5.0, K),
        "n_tilt": 5,
        "policy": POLICY_SILENT,
        "rho_gdna": 0.0,
        "rho_rna": 0.0,
        "split_live": False,
        "gdna": None,
        "background": None,
        "out_fpos": np.full(n, 0.5, np.float64),
        "out_fneg": z1.copy(),
        "out_fg": np.full(n, 0.5, np.float64),
        "out_var": z1.copy(),
        "out_has_composition": b_false.copy(),
        "atom": None,
        "out_atom": None,
        "diagnostics": None,
        "n_threads": 1,
    }


def test_solve_blocks_refuses_invalid_shapes_grids_neighbors_and_blocks():
    # Baseline succeeds
    solve_blocks(**_valid_solve_blocks_kwargs())

    # Mismatched 1D array lengths
    for key, bad in (
        ("eff_gdna", np.ones(4, np.float64)),
        ("is_exon", np.ones(6, bool)),
        ("out_fg", np.ones(4, np.float64)),
        ("out_has_composition", np.zeros(4, bool)),
    ):
        kw = _valid_solve_blocks_kwargs()
        kw[key] = bad
        with pytest.raises(ValueError):
            solve_blocks(**kw)

    # Mismatched (n, 2) array shapes
    for key in ("spliced", "sj_count", "route_rate_hi"):
        kw = _valid_solve_blocks_kwargs()
        kw[key] = np.zeros((4, 2), np.float64)
        with pytest.raises(ValueError):
            solve_blocks(**kw)
        kw = _valid_solve_blocks_kwargs()
        kw[key] = np.zeros((5, 3), np.float64)
        with pytest.raises(ValueError):
            solve_blocks(**kw)

    # OOB and self-loop neighbour slot IDs
    for side, bad_val in (
        ("left", -2),
        ("left", 5),
        ("left", 2),
        ("right", -2),
        ("right", 5),
        ("right", 2),
    ):
        kw = _valid_solve_blocks_kwargs()
        kw[side][2] = bad_val
        with pytest.raises(ValueError, match="neighbour"):
            solve_blocks(**kw)

    # Invalid lam grids: too short, non-increasing, duplicate, NaN, inf
    for bad_lam in (
        np.array([0.0]),
        np.array([1.0, 0.0, -1.0]),
        np.array([-1.0, 0.0, 0.0, 1.0]),
        np.array([-1.0, np.nan, 1.0]),
        np.array([-1.0, 0.0, np.inf]),
    ):
        kw = _valid_solve_blocks_kwargs()
        kw["lam"] = bad_lam
        with pytest.raises(ValueError, match="lattice"):
            solve_blocks(**kw)

    # Invalid block bounds and overlapping write ownership
    for bad_blocks in (
        np.array([[0, 5]], np.int64),  # wrong width
        np.array([[-1, 3, 3]], np.int64),
        np.array([[3, 2, 4]], np.int64),
        np.array([[0, 4, 3]], np.int64),
        np.array([[0, 5, 6]], np.int64),
        np.array([[0, 3, 3], [2, 5, 5]], np.int64),  # overlapping
        np.array([[2, 5, 5], [0, 3, 3]], np.int64),  # overlapping out-of-order
    ):
        kw = _valid_solve_blocks_kwargs()
        kw["blocks"] = bad_blocks
        with pytest.raises(ValueError):
            solve_blocks(**kw)

    # Invalid diagnostics buffer shapes
    kw = _valid_solve_blocks_kwargs()
    kw["diagnostics"] = {
        "fg_loc": np.zeros(4),
        "tau_lam": np.zeros(5),
        "lam_rows": np.zeros((5, 11)),
    }
    with pytest.raises(ValueError):
        solve_blocks(**kw)

    kw = _valid_solve_blocks_kwargs()
    kw["diagnostics"] = {
        "fg_loc": np.zeros(5),
        "tau_lam": np.zeros(5),
        "lam_rows": np.zeros((5, 10)),
    }
    with pytest.raises(ValueError):
        solve_blocks(**kw)

    # Non-finite background log_rate
    kw = _valid_solve_blocks_kwargs()
    kw["background"] = (math.nan, 10.0, 0.05)
    with pytest.raises(ValueError, match="log_rate"):
        solve_blocks(**kw)


def _valid_psi_solve_kwargs(m: int = 4, K: int = 11):
    lam = np.linspace(-5.0, 5.0, K)
    return {
        "slots": np.arange(m, dtype=np.int64),
        "u_pos": np.full(m, 5.0),
        "u_neg": np.full(m, 5.0),
        "allow_pos": np.ones(m, bool),
        "allow_neg": np.zeros(m, bool),
        "kappa": 0.95,
        "lam": lam,
        "gdna": None,
        "row_logprior": None,
        "cube_slot": np.zeros(0, np.int64),
        "cube_pos": np.zeros((0, K), np.float64),
        "cube_has_pos": np.zeros(0, bool),
        "cube_neg": np.zeros((0, K), np.float64),
        "cube_has_neg": np.zeros(0, bool),
        "cube_u": lam,
        "cube_total": np.zeros(0, np.float64),
        "cube_opportunity": np.zeros(0, np.float64),
        "cube_rho": np.zeros(0, np.float64),
        "n_tilt": 5,
        "out_fg": np.zeros(m),
        "out_fpos": np.zeros(m),
        "out_fneg": np.zeros(m),
        "out_var": np.zeros(m),
        "n_threads": 1,
    }


@pytest.mark.parametrize(
    "solve,valid",
    [(psi_solve, _valid_psi_solve_kwargs), (solve_blocks, _valid_solve_blocks_kwargs)],
)
@pytest.mark.parametrize("scale", [1.0, 1e-14])
def test_solver_spacing_rejects_unequal_logodds_cells(solve, valid, scale):
    kw = valid()
    grid = kw["lam"].copy() * scale
    grid[1] += 0.25 * scale
    assert np.all(np.diff(grid) > 0)
    kw["lam"] = grid
    with pytest.raises(ValueError, match="evenly spaced"):
        solve(**kw)


def test_solver_spacing_allows_irregular_delivered_profile():
    """Only the integration grid must have constant spacing. The level profile supports arbitrary knots."""
    kw = _valid_psi_solve_kwargs(K=101)
    u = np.linspace(-1.0, 1.0, 101)
    kw.update(
        cube_slot=np.array([0], np.int64),
        cube_pos=np.zeros((1, 101)),
        cube_neg=np.zeros((1, 101)),
        cube_has_pos=np.array([True]),
        cube_has_neg=np.array([False]),
        cube_u=4.0 * (u + u**3),
        cube_total=np.array([10.0]),
        cube_opportunity=np.array([40.0]),
        cube_rho=np.array([0.2]),
    )
    psi_solve(**kw)
    assert np.all(np.isfinite(kw["out_fg"]))


@pytest.mark.parametrize(
    "solve,valid",
    [(psi_solve, _valid_psi_solve_kwargs), (solve_blocks, _valid_solve_blocks_kwargs)],
)
@pytest.mark.parametrize("offset", [0, 1, -1])
def test_solver_outputs_must_be_disjoint_before_any_write(solve, valid, offset):
    kw = valid()
    n = kw["out_fg"].size
    storage = np.full(n + 2, -1.0)
    kw["out_fg"] = storage[1 : n + 1]
    kw["out_var"] = storage[1 + offset : 1 + offset + n]
    with pytest.raises(ValueError, match="overlaps"):
        solve(**kw)
    assert (storage == -1).all()


@pytest.mark.parametrize(
    "solve,valid",
    [(psi_solve, _valid_psi_solve_kwargs), (solve_blocks, _valid_solve_blocks_kwargs)],
)
def test_solver_accepts_adjacent_outputs_and_shared_inputs(solve, valid):
    kw = valid()
    n = kw["out_fg"].size
    storage = np.full(2 * n, np.nan)
    kw["out_fg"], kw["out_var"] = storage[:n], storage[n:]
    if solve is psi_solve:
        kw["u_neg"] = kw["u_pos"]
    else:
        kw["eff_rna"] = kw["eff_gdna"]
    solve(**kw)
    assert np.isfinite(storage).all()


@pytest.mark.parametrize(
    "field", ["cnt", "flags", "out_has_composition", "lam_rows", "tau_lam", "gdna"]
)
def test_sweep_refuses_overlapping_buffers_across_shapes_and_types(field):
    kw = _valid_solve_blocks_kwargs()
    n, k = kw["out_fg"].size, kw["lam"].size
    kw["diagnostics"] = {
        "fg_loc": np.zeros(n),
        "tau_lam": np.zeros(n),
        "lam_rows": np.zeros((n, k)),
    }
    if field == "flags":
        kw[field] = kw["out_fg"].view(np.uint16)[-n:]
    elif field == "out_has_composition":
        kw[field] = kw["out_fg"].view(bool)[-n:]
    elif field == "gdna":
        kw[field] = (np.arange(n, dtype=float), kw["out_fg"])
    else:
        source = kw.get(field, kw["diagnostics"].get(field))
        kw["out_fg"] = source.ravel()[-n:]
    with pytest.raises(ValueError, match="overlaps"):
        solve_blocks(**kw)


@pytest.mark.parametrize("field", ["u_pos", "row_logprior", "gdna", "slots"])
def test_psi_refuses_writes_to_input_storage(field):
    kw = _valid_psi_solve_kwargs()
    n = kw["out_fg"].size
    if field == "row_logprior":
        kw[field] = np.zeros((n, kw["lam"].size))
        kw["out_fg"] = kw[field][-1, -n:]
    elif field == "gdna":
        kw[field] = (np.arange(n, dtype=float), np.zeros(n), np.ones(n), kw["out_fg"])
    else:
        kw["out_fg"] = kw[field].view(np.float64)
    with pytest.raises(ValueError, match="overlaps"):
        psi_solve(**kw)


@pytest.mark.parametrize(
    "solve,valid",
    [(psi_solve, _valid_psi_solve_kwargs), (solve_blocks, _valid_solve_blocks_kwargs)],
)
@pytest.mark.parametrize("field", ["lam", "out_fpos"])
def test_solver_rejects_unaligned_contiguous_arrays(solve, valid, field):
    kw = valid()
    x = kw[field]
    a = np.ndarray(x.shape, dtype=x.dtype, buffer=bytearray(x.nbytes + 1), offset=1)
    a[:] = x
    assert a.flags.c_contiguous and not a.flags.aligned
    kw[field] = a
    with pytest.raises(ValueError, match="unaligned"):
        solve(**kw)


def test_psi_solve_refuses_invalid_slots_shapes_and_grids():
    psi_solve(**_valid_psi_solve_kwargs())

    # OOB and duplicate slot IDs (including 64-bit value whose low 32 bits are 0)
    for bad_slots in (
        np.array([-1], np.int64),
        np.array([4], np.int64),
        np.array([1 << 32], np.int64),
        np.array([1, 1], np.int64),
    ):
        kw = _valid_psi_solve_kwargs()
        kw["slots"] = bad_slots
        with pytest.raises(ValueError, match="slot"):
            psi_solve(**kw)

    # Mismatched input/output/prior lengths
    for key, bad in (
        ("u_neg", np.ones(3)),
        ("allow_pos", np.ones(5, bool)),
        ("out_fg", np.zeros(3)),
        ("row_logprior", np.zeros((3, 11))),
    ):
        kw = _valid_psi_solve_kwargs()
        kw[key] = bad
        with pytest.raises(ValueError):
            psi_solve(**kw)

    # Non-increasing or NaN lam
    for bad_lam in (np.array([1.0, 0.0]), np.array([-1.0, np.nan, 1.0])):
        kw = _valid_psi_solve_kwargs()
        kw["lam"] = bad_lam
        with pytest.raises(ValueError, match="lattice"):
            psi_solve(**kw)

    # Delivered cube row mismatches and OOB cube_slot (including 1 << 32)
    kw = _valid_psi_solve_kwargs()
    kw["cube_slot"] = np.array([1 << 32], np.int64)
    kw["cube_pos"] = np.zeros((1, 11))
    kw["cube_has_pos"] = np.ones(1, bool)
    kw["cube_neg"] = np.zeros((1, 11))
    kw["cube_has_neg"] = np.zeros(1, bool)
    kw["cube_total"] = np.ones(1)
    kw["cube_opportunity"] = np.ones(1)
    kw["cube_rho"] = np.ones(1)
    with pytest.raises(ValueError, match="slot"):
        psi_solve(**kw)

    kw = _valid_psi_solve_kwargs()
    kw["cube_slot"] = np.array([0], np.int64)
    kw["cube_pos"] = np.zeros((1, 11))
    kw["cube_has_pos"] = np.ones(1, bool)
    kw["cube_neg"] = np.zeros((2, 11))  # mismatched row count
    kw["cube_has_neg"] = np.zeros(1, bool)
    kw["cube_total"] = np.ones(1)
    kw["cube_opportunity"] = np.ones(1)
    kw["cube_rho"] = np.ones(1)
    with pytest.raises(ValueError, match="cube"):
        psi_solve(**kw)


# ══════════════════════════════════════════════════════════════════════════════════════════════════
# Thread-deterministic ReceivedStore & CubeStore diagnostics
# ══════════════════════════════════════════════════════════════════════════════════════════════════


def _assert_nested_equal(a, b, path=""):
    assert type(a) is type(b), f"{path}: type mismatch {type(a)} vs {type(b)}"
    if isinstance(a, dict):
        assert set(a.keys()) == set(b.keys()), f"{path}: key mismatch"
        for k in a:
            _assert_nested_equal(a[k], b[k], f"{path}.{k}")
    elif isinstance(a, np.ndarray):
        assert a.dtype == b.dtype and a.shape == b.shape, f"{path}: shape/dtype mismatch"
        assert np.array_equal(a, b, equal_nan=True), f"{path}: array values differ"
    else:
        assert a == b, f"{path}: {a!r} != {b!r}"


def test_received_and_cube_diagnostics_are_bit_identical_across_thread_counts():
    """Reused per-thread arenas must never leak prior-block floats into unmasked slots of
    ReceivedStore or CubeStore diagnostics across n_threads in (1, 2, 4)."""
    # Many loci separated by intergenic terminals, with mixed single-strand, AMBIG, and empty slots
    # so consecutive blocks on the same worker thread have different active/absent masks.
    unit_a = [0, BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS]
    unit_b = [0, BIT_EXON_POS | BIT_EXON_NEG, BIT_INTRON_POS | BIT_INTRON_NEG, BIT_EXON_NEG]
    unit_c = [0, BIT_EXON_NEG, BIT_INTRON_NEG, BIT_EXON_NEG]
    sigs = (unit_a + unit_b + unit_c) * 4 + [0]
    n_reg = len(sigs)
    rng = np.random.default_rng(42)
    pos = rng.uniform(5.0, 200.0, size=n_reg)
    neg = rng.uniform(5.0, 200.0, size=n_reg)
    # Zero some regions so lanes have absent slots on alternating blocks
    pos[1::6] = 0.0
    neg[1::6] = 0.0
    parts = make_chain_parts(
        sigs,
        region_size_bp=1500.0,
        region_pos=pos,
        region_neg=neg,
        boundary_pos=np.full(n_reg - 1, 25.0),
        boundary_neg=np.full(n_reg - 1, 5.0),
    )
    belief = init_beliefs(
        parts.geometry, parts.statics, rna_sense_frac=0.95, n_grid=33, logodds_window=6.0
    )
    policy = TransferPolicy(kappa=0.95)

    def run(n_threads: int):
        cap = SweepDiagnostics()
        out = SW.solve_chain(
            parts.chain,
            parts.statics,
            parts.geometry,
            belief,
            parts.region_arrays,
            strand=StrandBalance(0.95, 10_000, False),
            n_grid=33,
            logodds_window=6.0,
            policy=policy,
            block_slots=1,
            n_threads=n_threads,
            diagnostics=cap,
        )
        return out, cap

    ref_out, ref_cap = run(1)
    assert ref_cap.from_left is not None and ref_cap.from_right is not None

    # Absent entries in ReceivedStore must be canonical (zeroed / False / NaN), never stale data
    for side in (ref_cap.from_left, ref_cap.from_right):
        absent_comp = ~side["has_composition"]
        assert absent_comp.any()
        assert np.all(side["composition"][absent_comp] == 0.0)
        for lane_name in ("level_gdna", "level_rna_pos", "level_rna_neg"):
            ln = side[lane_name]
            absent = ~ln["present"]
            if absent.any():
                assert np.all(ln["profile"][absent] == 0.0)
                assert np.all(ln["count"][absent] == 0.0)
                assert np.all(ln["opportunity"][absent] == 0.0)
                assert not np.any(ln["has_witness"][absent])
                assert np.all(np.isnan(ln["rna_count"][absent]))
                assert np.all(np.isnan(ln["rna_count_var"][absent]))

    for n_threads in (2, 4, 2, 4):
        got_out, got_cap = run(n_threads)
        for field in ("f_g", "f_pos", "f_neg", "var_gdna", "has_composition"):
            assert np.array_equal(getattr(got_out, field), getattr(ref_out, field))
        for key in ("f_g", "fg_loc", "tau_lam", "lam_rows"):
            _assert_nested_equal(getattr(got_cap, key), getattr(ref_cap, key), key)
        _assert_nested_equal(got_cap.from_left, ref_cap.from_left, f"t{n_threads}.from_left")
        _assert_nested_equal(got_cap.from_right, ref_cap.from_right, f"t{n_threads}.from_right")
        if ref_cap.cube_rows is not None:
            assert got_cap.cube_rows is not None
            for f in (
                "slot",
                "profile_pos",
                "has_pos",
                "profile_neg",
                "has_neg",
                "total",
                "opportunity",
                "rho_ref",
            ):
                _assert_nested_equal(
                    getattr(got_cap.cube_rows, f),
                    getattr(ref_cap.cube_rows, f),
                    f"t{n_threads}.cube.{f}",
                )


@pytest.mark.parametrize(
    ("g", "mu", "size", "expected"),
    [
        (1e9, 1e9, 1e9, -11.627145042082851),
        (1_000_000_000_100.5, 1_000_001_000_000.0, 1e12, -15.330972184087388),
        (1e16, 1e16, 1e19, -19.34011902732358),
        (1e16, 1e16, math.inf, -19.339619277157038),
    ],
)
def test_negbinom_preserves_deep_mode(g, mu, size, expected):
    # Reference values from the log-gamma mass at 105 decimal digits.
    assert R.log_negbinom(g, mu, size) == pytest.approx(expected, abs=2e-12, rel=0)


@pytest.mark.parametrize("count", [1e8, 1e9, 1e12, 1e16])
def test_one_sided_tail_preserves_deviance_at_the_mean(count):
    n = Decimal(int(count))
    c = Decimal(int(count)) + (2 if count >= 1e16 else 1)
    expected = float(n * (c / n).ln() - (c - n))
    assert R.total_tail(float(c), count) == pytest.approx(expected, rel=2e-10, abs=0.0)


def test_broad_flux_preserves_one_read_likelihood_under_grid_refinement():
    from scipy.integrate import quad

    def convolved(u):
        def density(z):
            return math.exp(u + z - math.exp(u + z) - 0.5 * z * z)

        return math.log(quad(density, -4.0, 4.0, epsabs=1e-16, epsrel=1e-12)[0])

    expect = convolved(-10.0) - convolved(-9.0)
    for bins, tol in ((10, 3e-6), (20_000, 1e-8)):
        grid = np.linspace(-10.0, -9.0, bins + 1)
        row = R.flux_level(grid, 1.0, 1.0, 1.0, 1.0)
        assert row[0] - row[-1] == pytest.approx(expect, abs=tol, rel=0)


def test_broad_flux_preserves_a_peak_narrower_than_a_grid_cell():
    # The source is narrower than the sampling lattice. Retain its actual
    # neighbouring lattice points when integrating a broad Gaussian.
    grid = np.linspace(-4.0, -3.0, 11)
    step = grid[1] - grid[0]
    sigma = 7.0
    count, rate = 1e4, math.exp(2.04)
    t = np.arange(-math.ceil(4 * sigma / step), math.ceil(4 * sigma / step) + 1)
    x = grid[:, None] + step * t[None, :] - math.log(rate)
    logged = logsumexp(count * (x - np.expm1(x)) - 0.5 * (t * step / sigma) ** 2, axis=1)
    expected = np.maximum.accumulate(logged) - logged.max()
    np.testing.assert_allclose(R.flux_level(grid, count, rate, 1.0, sigma**2), expected, atol=1e-10)


def test_completed_parallel_sweep_leaves_no_workers_for_a_fork():
    """An idle static pool would strand a future child at its first barrier.

    Warm the solver, fork once, and repeat *the same* thread count. Isolate
    both the parent and child so a regression has a finite timeout.
    """
    import inspect
    import os
    import subprocess
    import sys

    if not sys.platform.startswith("linux"):
        pytest.skip("uses Linux task counts to verify the parent is single-threaded")
    source = inspect.getsource(_valid_psi_solve_kwargs)
    program = (
        """
import os
import time
import numpy as np
from rigel._solve_impl import psi_solve
"""
        + source
        + """
args = _valid_psi_solve_kwargs()
args["n_threads"] = 3
psi_solve(**args)
expected = args["out_fg"].copy()
assert np.isfinite(expected).all()
for _ in range(100):
    if len(os.listdir("/proc/self/task")) == 1:
        break
    time.sleep(0.01)
else:
    raise AssertionError("background workers survived a completed sweep")
child = os.fork()
if child == 0:
    args["out_fg"][:] = np.nan
    psi_solve(**args)
    os._exit(int(not np.array_equal(args["out_fg"],expected)))
assert os.waitstatus_to_exitcode(os.waitpid(child,0)[1]) == 0
"""
    )
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    subprocess.run([sys.executable, "-c", program], check=True, env=env, timeout=20)
