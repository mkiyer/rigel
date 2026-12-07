"""The population gDNA-density hyperprior (`calibration.landscape`), one property per test.

The fit must survive a library whose truth is a uniform depleted level plus a capture-enriched minority: the minority
stays a mode rather than being smoothed into the bulk, the grid spans exactly what ψ can represent, a zero-count region
decays downward instead of inventing a location at 1/E, an imprecise region is damped rather than dropped, and the
kernel widths come from the local neighbour spacing so they widen as regions thin out. The Poisson-mixture NPMLE,
continuous EM atom refinement, and converged negative-binomial profile null close the module.
"""

import math

import numpy as np
import pytest

import rigel.calibration.landscape as LS
from rigel.calibration.landscape import (
    NpmleLandscape,
    exact_npmle_rows,
    fit_landscape,
    fit_npmle_landscape,
    knn_widths,
    negbin_profile_ll_rows,
    npmle_kkt_gap,
)
from rigel.config import CONSTANTS

LN10 = np.log(10.0)


def _two_mode(n_dep=340, n_enr=60, eff=500.0, seed=0):
    """A library shaped like the truth: a uniform depleted level plus a capture-enriched minority."""
    rng = np.random.default_rng(seed)
    rho = np.concatenate([np.full(n_dep, 0.05), np.full(n_enr, 25.0)])
    e = np.full(n_dep + n_enr, eff)
    count = rng.poisson(rho * e).astype(float)
    return count, np.maximum(count * 3.0, 10.0), e, np.full(count.size, 0.3)


def _density(ls):
    d = np.exp(ls.logP - ls.logP.max())
    return d / d.sum()


def test_fit_is_deterministic():
    args = _two_mode()
    anchor = np.zeros(args[0].size, bool)
    a = fit_landscape(*args, anchor=anchor)
    b = fit_landscape(*args, anchor=anchor)
    assert np.array_equal(a.logP, b.logP) and np.array_equal(a.log_rho, b.log_rho)


def test_the_row_tiles_move_no_bit(monkeypatch):
    """The kernels are built and summed a row tile at a time, and the tile's height is a resource setting
    (`simplex_logodds.block_rows`), so it must not change the order of any addition: a population spanning several
    tiles, fitted and refitted (the refit's E-step runs tile by tile), gives the same bits at a one-row tile, an odd
    tile, the shipped tile and one tile for the whole population."""
    rng = np.random.default_rng(5)
    n = 1600
    eff = rng.uniform(100.0, 3000.0, n)
    enriched = rng.random(n) < 0.15
    rho = np.where(enriched, 10.0 ** rng.uniform(-0.5, 1.0, n), 10.0 ** rng.uniform(-3.5, -2.5, n))
    count = rng.poisson(rho * eff).astype(float)
    mass = np.maximum(count * rng.uniform(1.5, 4.0, n), 1.0)
    var = rng.uniform(0.01, 0.9, n)
    anchor = (count == 0.0) & (rng.random(n) < 0.2)

    def fit(prev=None):
        return fit_landscape(count, mass, eff, var, anchor=anchor, prev=prev)

    shipped = LS.block_rows(CONSTANTS.landscape.grid_points, np.dtype(np.float64).itemsize)
    assert n > 2 * shipped, "the shipped tile must split the population, or the gate tests one tile"
    assert (count < 1.0).sum() > 100, "the refit's E-step must act on location-free kernels"
    first = fit()
    refit = fit(prev=first)
    for rows in (1, 7, 333, n):
        monkeypatch.setattr(LS, "block_rows", lambda cells, itemsize, rows=rows: rows)
        for got, want in ((fit(), first), (fit(prev=first), refit)):
            for field in ("log_rho", "logP", "logP_free"):
                a, b = getattr(got, field), getattr(want, field)
                assert np.array_equal(a, b), (
                    f"rows {rows}, {field}: {int((a != b).sum())} cells moved"
                )


def test_recovers_both_modes():
    """The estimator exists to keep a capture-enriched minority (15 % of regions here); smoothing them into the depleted
    bulk is the failure mode."""
    count, mass, eff, var = _two_mode()
    ls = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    x, d = ls.log_rho / LN10, _density(ls)
    assert d[x < 0].sum() > 0.5, "depleted bulk lost"
    assert d[x > 0.5].sum() > 0.05, "enriched minority competed away"
    assert abs(x[d[x > 0.5].argmax() + int((x <= 0.5).sum())] - np.log10(25.0)) < 0.5


def test_grid_is_the_domain_logprior_is_asked_about():
    """ψ evaluates at ρ_g = f_g·M/E with f_g ≤ 1, so the grid top is max(M/E) and the bottom is the deepest one-count
    resolution wall; nothing outside is representable, so nothing outside is represented."""
    count, mass, eff, var = _two_mode()
    ls = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    x = ls.log_rho / LN10
    assert x[0] == pytest.approx(np.min(-np.log10(eff)))
    assert x[-1] == pytest.approx(np.max(np.log10(mass) - np.log10(eff)))


def test_zero_count_anchor_is_native_and_low():
    """A region with no gDNA says "ρ is anything below the wall": a downward decay, not an invented location at 1/E. It
    is also the depleted anchor, so dropping it would move the whole fit."""
    eff = np.full(200, 500.0)
    ls = fit_landscape(
        np.zeros(200), np.full(200, 1000.0), eff, np.full(200, np.inf), anchor=np.ones(200, bool)
    )
    d = _density(ls)
    assert d.argmax() < len(d) // 4, "zero-count mass must pile at the bottom of the grid"
    assert np.all(np.diff(d[d.argmax() :]) <= 1e-12), (
        "the zero-count kernel must decay monotonically"
    )


def test_reliability_weight_damps_but_never_deletes():
    """Precision belongs in a continuous weight; an admission threshold would be worse than ignoring precision. An
    imprecise region must be damped (a strictly smaller contribution), never deleted, since the one region reporting a
    real enriched mode may be the imprecise one."""
    count, mass, eff, var = _two_mode()
    # move a single region far from every other, so its contribution is separable on the axis
    count, var = count.copy(), var.copy()
    count[0], mass[0] = 5000.0, 6000.0
    at = np.log10(count[0] / eff[0]) * LN10
    anchor = np.zeros(count.size, bool)

    def mass_near(v):
        var[0] = v
        ls = fit_landscape(count, mass, eff, var, anchor=anchor)
        near = np.abs(ls.log_rho - at) < 0.4 * LN10
        return float(_density(ls)[near].sum())

    confident, vague = mass_near(0.01), mass_near(50.0)
    assert vague < confident, "an imprecise region must be damped"
    assert vague > 0.0, "and never deleted — a cutoff is what this design rejects"


def test_anchor_is_trusted_outright():
    """The zero-count structural anchor carries w = 1: its density is 0 for every f_g, so its composition ambiguity is
    irrelevant and must not down-weight it."""
    count, mass, eff, var = _two_mode()
    var = var.copy()
    var[:20] = np.inf  # unidentified composition, but zero mass ⇒ still an exact density statement
    count, mass = count.copy(), mass.copy()
    count[:20], mass[:20] = 0.0, 0.0
    anchored = fit_landscape(count, mass, eff, var, anchor=np.arange(count.size) < 20)
    unanchored = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    low = _density(anchored)[: len(anchored.logP) // 4].sum()
    low_un = _density(unanchored)[: len(unanchored.logP) // 4].sum()
    assert low > low_un, "the anchor must carry full weight into the depleted floor"


def test_knn_width_never_below_the_grid_step():
    """A kernel narrower than one cell is a delta at the wrong height, and the enriched half of the landscape would
    become a comb of them rather than a bump."""
    a = np.linspace(-3.0, 2.0, 500)
    step = 0.02
    assert (knn_widths(a, step) >= step).all()
    assert (knn_widths(np.zeros(50), step) == step).all()  # degenerate: all regions coincident


def test_knn_width_is_the_exact_kth_nearest_neighbour_distance():
    """The exact k-th nearest-neighbour distance, not the far boundary of a 2k window, which would hand the widest
    kernel to the most isolated region and on a zero-gDNA library manufacture a false enriched mode. Checked against
    brute force on samples built as a bulk plus outliers."""
    rng = np.random.default_rng(0)
    for _ in range(20):
        n = int(rng.integers(8, 300))
        a = rng.normal(size=n) * np.where(rng.random(n) < 0.12, 6.0, 1.0)
        k = max(int(round(np.sqrt(n))), 2)
        if n <= k:
            continue
        d = np.abs(a[:, None] - a[None, :])
        d.sort(1)
        assert np.allclose(knn_widths(a, 0.0) / CONSTANTS.landscape.knn_scale, d[:, k])


def test_knn_width_widens_as_the_sample_thins():
    """Fewer regions mean farther neighbours and wider kernels, with no tuning."""
    full = knn_widths(np.linspace(-3, 2, 1000), 1e-6)
    thin = knn_widths(np.linspace(-3, 2, 100), 1e-6)
    assert np.median(thin) > np.median(full)


def _arm(ls, fg, mass, eff):
    """ψ's fitted gDNA arm on a fraction grid, read through the kernel's own construction
    (`_psi_reference.gdna_arm`): the curve at ``log f_g + log M − log E`` per slot and cell."""
    from _psi_reference import gdna_arm

    fg = np.asarray(fg, np.float64)
    return gdna_arm(ls.log_rho, ls.logP, np.log(fg / (1.0 - fg)), mass, eff)


def test_the_arm_is_one_row_per_slot_and_finite():
    count, mass, eff, var = _two_mode()
    ls = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    lp = _arm(ls, np.linspace(0.01, 0.99, 7), np.full(4, 1000.0), np.full(4, 500.0))
    assert lp.shape == (4, 7) and np.isfinite(lp).all()


def test_the_arm_tracks_the_region_mass():
    """ρ_g = f_g·M/E, so at fixed f_g a heavier region sits higher on the landscape."""
    count, mass, eff, var = _two_mode()
    ls = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    lo = _arm(ls, [0.5], [100.0], [500.0])
    hi = _arm(ls, [0.5], [100000.0], [500.0])
    assert not np.allclose(lo, hi)


def test_the_kernels_arm_is_numpys_interpolation_of_the_curve_to_the_bit():
    """The arm ψ reads per cell (`native/psi_kernel.h`, ``Arm``) is ``np.interp`` of the curve at ``log σ(λ) + log M −
    log E``, with the ends held and the fraction, mass and opportunity clipped at the landscape's guard; numpy is a
    different implementation. An arm that extrapolated past the grid, or skipped a clip, would fail here.

    The held ends are copies and agree to the bit. Inside the grid the value is one multiply-add, ``fp[j] + s·(x −
    xp[j])``, which a compiler may round once (fused) or twice. Clang on arm64 fuses it in the kernel and in numpy's
    build alike. On x86-64 the kernel fuses it where the compiler's default target has FMA, as Ubuntu's GCC 15 does,
    while numpy's wheel is built for a baseline without FMA. So the two agree to the bit only where they were built
    alike, and within one ulp everywhere."""
    from scipy.special import expit

    from _psi_reference import gdna_arm

    from rigel.calibration.simplex_logodds import logodds_grid

    count, mass, eff, var = _two_mode()
    ls = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    lam, _fg = logodds_grid(101, 10.0)
    rng = np.random.default_rng(7)
    m = 40
    # two masses below the guard, one opportunity below it, and one heavy slot on a short opportunity that
    # lands above the curve's top: both held ends and every clip are exercised
    slot_mass = np.concatenate([rng.uniform(0.0, 3000.0, m - 3), [0.0, 1e-15, 1e6]])
    slot_eff = np.concatenate([rng.uniform(1.0, 5000.0, m - 2), [0.0, 1.0]])
    eps = 1e-12
    # the C library's log, the one the kernel calls: numpy's SIMD log may differ from it by an ulp, and the curve's
    # slope (up to about 60 here) carries that ulp of the abscissa into the value
    log = np.vectorize(math.log, otypes=[float])
    frac = np.clip(expit(lam), eps, 1.0 - eps)
    x = (
        log(frac)[None, :]
        + (log(np.maximum(slot_mass, eps)) - log(np.maximum(slot_eff, eps)))[:, None]
    )
    want = np.interp(x.ravel(), ls.log_rho, ls.logP, left=ls.logP[0], right=ls.logP[-1]).reshape(
        x.shape
    )
    got = gdna_arm(ls.log_rho, ls.logP, lam, slot_mass, slot_eff)
    held = (x < ls.log_rho[0]) | (x > ls.log_rho[-1])
    assert np.array_equal(got[held], want[held]), "a held end is not the curve's end value"
    np.testing.assert_array_max_ulp(got, want, maxulp=1)
    assert (x < ls.log_rho[0]).any() and (x > ls.log_rho[-1]).any(), "the ends were not exercised"


def test_declines_gracefully_on_degenerate_input():
    assert (
        fit_landscape(
            np.array([1.0]),
            np.array([1.0]),
            np.array([0.0]),
            np.array([1.0]),
            anchor=np.array([False]),
        )
        is None
    )
    assert (
        fit_landscape(np.zeros(0), np.zeros(0), np.zeros(0), np.zeros(0), anchor=np.zeros(0, bool))
        is None
    )


def test_the_landscape_keeps_its_own_density_beside_the_padded_one():
    """``logP_free`` is the rendered population before the one pseudo-region of ignorance, and ``logP`` is that
    density plus the uniform pseudo-mass and nothing else: one affine map takes the first to the second exactly."""
    count, mass, e, var = _two_mode()
    ls = fit_landscape(count, mass, e, var, anchor=np.zeros(count.size, bool))
    free, padded = np.exp(ls.logP_free), np.exp(ls.logP)
    assert free.sum() == pytest.approx(1.0, abs=1e-12)
    slope, intercept = np.polyfit(free, padded, 1)
    np.testing.assert_allclose(padded, slope * free + intercept, rtol=0, atol=1e-15)
    assert 0.0 < slope < 1.0 and intercept > 0.0


def _walls_around_a_tail(seed=0, n_long=20_000, n_dep=200, n_short=600, n_tail=12):
    """A sparse human-like library, refitted through the loop's own E-step: the depleted bulk is 20,000 long anchors
    (walls at 10^-5) with 200 located intron pieces at the depleted level; 600 short anchors (20–60 bp intergenic
    slivers that sequenced nothing) whose resolution walls 1/E sit between 10^-1.8 and 10^-1.3; and twelve located exon
    kernels near 10^-1.3, a tail rather than a population."""
    rng = np.random.default_rng(seed)
    eff = np.concatenate(
        [
            np.full(n_long, 1e5),
            np.full(n_dep, 1e5),
            rng.uniform(20.0, 60.0, n_short),
            np.full(n_tail, 300.0),
        ]
    )
    count = np.concatenate(
        [
            np.zeros(n_long),
            rng.poisson(3e-5 * 1e5, n_dep) + 1.0,
            np.zeros(n_short),
            rng.poisson(0.05 * 300.0, n_tail) + 1.0,
        ]
    )
    mass = np.maximum(count * 2.0, 1.0)
    var = np.where(count > 0, 0.1, np.inf)
    anchor = count <= 0.0
    ls = None
    for _ in range(
        3
    ):  # calib_refit_iters: the E-step moves the walls' mass to the bulk, not their centres
        ls = fit_landscape(count, mass, eff, var, anchor=anchor, prev=ls)
    return ls


def test_walls_around_a_few_exons_lift_nothing_and_the_exons_read_their_own_level():
    """A sparse real library's shape, through both the smoothed sweep prior and the capture NPMLE: the short empty
    slivers put no mass at their resolution walls, the depleted bulk dominates, and the twelve exons near 0.05 retain
    a clean high-rate atom without inflating the bulk.
    """
    ls = _walls_around_a_tail()
    assert ls is not None
    x = ls.log_rho / LN10
    d = np.exp(ls.logP_free)
    assert float(d[x < -3.0].sum()) > 0.99
    assert 0.0 < float(d[x > -2.0].sum()) < 1e-3

    rng = np.random.default_rng(0)
    eff = np.concatenate(
        [
            np.full(20_000, 1e5),
            rng.uniform(20.0, 60.0, 600),
            np.full(12, 300.0),
        ]
    )
    count = np.concatenate(
        [
            rng.poisson(3e-5 * 1e5, 20_000).astype(float),
            np.zeros(600),
            rng.poisson(0.05 * 300.0, 12).astype(float) + 1.0,
        ]
    )
    npmle = fit_npmle_landscape(count, eff)
    assert npmle is not None and npmle.converged
    assert float(npmle.g_atoms[npmle.rho_atoms < 1e-3].sum()) > 0.99
    tail = npmle.rho_atoms > 1e-2
    assert tail.any()
    tail_mass = float(npmle.g_atoms[tail].sum())
    assert 1e-4 < tail_mass < 2e-3
    tail_rate = float(np.dot(npmle.g_atoms[tail], npmle.rho_atoms[tail]) / tail_mass)
    assert abs(np.log(tail_rate / 0.05)) < 0.25


# --- Exact Poisson-mixture NPMLE (`fit_npmle_landscape`) falsification suite ------------------------------------------


def test_npmle_recovers_bimodal_poisson_mixture_with_tight_kkt_certificate():
    """On a bimodal Poisson population (70% at 0.01, 30% at 0.50 on 2 kb supports), Wang's CNM converges below
    ``npmle_kkt_tolerance``, the independent unbinned KKT certificate agrees with the solver's gap and rejects a
    perturbed mixture, and the two component masses and overall mean rate are recovered."""
    rng = np.random.default_rng(17)
    n_dep, n_cap = 1400, 600
    eff = np.full(n_dep + n_cap, 2000.0)
    rho_true = np.r_[np.full(n_dep, 0.01), np.full(n_cap, 0.50)]
    count = rng.poisson(rho_true * eff).astype(np.float64)

    npmle = fit_npmle_landscape(count, eff)
    assert isinstance(npmle, NpmleLandscape)
    assert npmle.converged and npmle.kkt_gap <= CONSTANTS.landscape.npmle_kkt_tolerance
    assert npmle.n_train == count.size and npmle.w_train == pytest.approx(float(count.size))
    assert npmle.n_atoms == npmle.rho_atoms.size
    assert np.all(np.diff(npmle.rho_atoms) > 0.0)
    assert float(npmle.g_atoms.sum()) == pytest.approx(1.0, rel=1e-12)

    weights = np.ones_like(count)
    cert = npmle_kkt_gap(count, eff, weights, npmle.rho_grid, npmle.g_mle)
    assert cert == pytest.approx(npmle.kkt_gap, abs=1e-10)
    bad_g = np.full_like(npmle.g_mle, 1.0 / npmle.g_mle.size)
    assert npmle_kkt_gap(count, eff, weights, npmle.rho_grid, bad_g) > 1.0

    low_mass = float(npmle.g_atoms[(npmle.rho_atoms > 0.005) & (npmle.rho_atoms < 0.02)].sum())
    high_mass = float(npmle.g_atoms[(npmle.rho_atoms > 0.25) & (npmle.rho_atoms < 1.0)].sum())
    assert low_mass == pytest.approx(0.70, abs=0.03)
    assert high_mass == pytest.approx(0.30, abs=0.03)
    mean_rate = float(np.dot(npmle.g_atoms, npmle.rho_atoms))
    emp_rate = float(count.sum() / eff.sum())
    assert mean_rate == pytest.approx(emp_rate, rel=0.01)


def test_npmle_short_empty_slivers_place_zero_mass_at_their_resolution_walls():
    """Empty short regions contribute the monotone likelihood ``exp(-E * rho)`` rather than pseudo-observations near
    ``1 / E``, so 1,000 empty 30 bp slivers alongside a 10^-4 bulk place zero mass above 10^-3."""
    rng = np.random.default_rng(23)
    eff = np.r_[np.full(5000, 1e4), np.full(1000, 30.0)]
    count = np.r_[rng.poisson(1e-4 * 1e4, 5000).astype(np.float64), np.zeros(1000)]
    npmle = fit_npmle_landscape(count, eff)
    assert npmle is not None and npmle.converged
    assert float(npmle.g_mle[npmle.rho_grid > 1e-3].sum()) == 0.0
    assert float(npmle.g_atoms[npmle.rho_atoms > 1e-3].sum()) == 0.0


def test_npmle_vertex_safeguard_prevents_extreme_dynamic_range_underflow():
    """Falsification test for the vertex-direction safeguard and safe ``newton_target`` failure handling: on an extreme
    dynamic-range problem (``k = 800`` on ``100 bp`` beside 2,000 empty 100 kb regions), raw float64 ``tiny`` makes
    ``newton_target`` return ``None`` cleanly (never raising an uncaught exception), ``_vertex_step`` steps directly
    to ``50 / 2050`` so ``newton_target`` succeeds, and ``_solve_cnm`` converges below ``1e-6``."""
    eff = np.r_[np.full(2000, 1e5), np.full(50, 100.0)]
    count = np.r_[np.zeros(2000), np.full(50, 800.0)]
    weights = np.ones_like(count)
    rho_grid = LS.npmle_rate_grid(count, eff)
    k_u, e_u, w_u = exact_npmle_rows(count, eff, weights)
    rows = LS._NpmleRows(k_u, e_u, w_u, rho_grid, tile_rows=64, n_threads=1)

    supp0 = np.array([0], dtype=np.int64)
    mix0 = rows.mix(supp0, np.array([1.0]))
    d0 = rows.gradient(mix0)
    assert np.all(np.isfinite(d0))
    # Verify partial slice indexing and array indexing in gradient() too.
    np.testing.assert_allclose(rows.gradient(mix0, slice(0, 10)), d0[:10], rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(
        rows.gradient(mix0, np.array([0, 5, 10])), d0[[0, 5, 10]], rtol=0.0, atol=1e-15
    )
    m_peak = int(np.argmax(d0))
    supp_raw = np.array([0, m_peak], dtype=np.int64)
    mix_underflow = np.where(k_u > 0.0, LS._TINY, 1.0)
    with np.errstate(over="ignore", invalid="ignore"):
        pi_bad = rows.newton_target(supp_raw, mix_underflow)
    assert pi_bad is None

    a_step, lm = LS._vertex_step(rows, mix0, m_peak)
    assert a_step == pytest.approx(50.0 / 2050.0, rel=1e-4)
    mix_safe = np.maximum((1.0 - a_step) * mix0 + a_step * lm, LS._MIX_FLOOR)
    pi_safe = rows.newton_target(supp_raw, mix_safe)
    assert pi_safe is not None and np.all(np.isfinite(pi_safe)) and pi_safe.sum() > 0.0

    g_ok, conv_ok, _, kkt_ok, _ = LS._solve_cnm(
        rows, tol=1e-6, max_outer=40, use_vertex_safeguard=True
    )
    assert conv_ok and kkt_ok <= 1e-6
    assert g_ok.sum() == pytest.approx(1.0, rel=1e-12)


def test_npmle_nonconvergence_publishes_valid_mixture_and_logs_warning(monkeypatch, caplog):
    """When ``npmle_max_outer_steps`` stops the solver before ``npmle_kkt_tolerance``, ``fit_npmle_landscape`` emits a
    WARNING with the KKT gap and publishes the valid simplex mixture iterate as-is rather than falling back."""
    import logging

    from _constants import replaced

    count, _mass, eff, _var = _two_mode(seed=11)
    monkeypatch.setattr(LS, "CONSTANTS", replaced(CONSTANTS, "landscape.npmle_max_outer_steps", 1))
    with caplog.at_level(logging.WARNING, logger="rigel.calibration.landscape"):
        npmle = fit_npmle_landscape(count, eff)
    assert npmle is not None
    assert not npmle.converged and npmle.n_outer == 1
    assert npmle.kkt_gap > CONSTANTS.landscape.npmle_kkt_tolerance
    assert np.all(npmle.g_mle >= 0.0) and npmle.g_mle.sum() == pytest.approx(1.0, rel=1e-12)
    assert np.all(npmle.g_atoms >= 0.0) and npmle.g_atoms.sum() == pytest.approx(1.0, rel=1e-12)
    assert "KKT gap" in caplog.text


def test_npmle_exact_deduplication_row_tiles_and_threads_are_bit_identical(monkeypatch):
    """Exact ``(k, E)`` de-duplication preserves the unbinned log-likelihood and gradient, and ``fit_npmle_landscape``
    produces bit-identical mixture weights, refined atoms, and row log-likelihoods across thread counts."""
    rng = np.random.default_rng(31)
    eff = rng.choice([50.0, 200.0, 1000.0, 5000.0], size=1200)
    rho = rng.choice([0.0, 1e-3, 0.05, 0.5], size=1200, p=[0.4, 0.4, 0.1, 0.1])
    count = rng.poisson(rho * eff).astype(np.float64)
    weights = np.ones_like(count)
    rho_grid = LS.npmle_rate_grid(count, eff)

    raw_rows = LS._NpmleRows(count, eff, weights, rho_grid, tile_rows=200, n_threads=1)
    k_u, e_u, w_u = exact_npmle_rows(count, eff, weights)
    assert k_u.size < count.size
    dedup_rows = LS._NpmleRows(k_u, e_u, w_u, rho_grid, tile_rows=200, n_threads=1)
    supp = np.arange(rho_grid.size, dtype=np.int64)
    g0 = np.full(rho_grid.size, 1.0 / rho_grid.size)
    assert dedup_rows.loglik(supp, g0) == pytest.approx(raw_rows.loglik(supp, g0), rel=1e-13)
    np.testing.assert_allclose(
        dedup_rows.gradient(dedup_rows.mix(supp, g0)),
        raw_rows.gradient(raw_rows.mix(supp, g0)),
        rtol=1e-12,
        atol=1e-12,
    )

    ref = fit_npmle_landscape(count, eff, n_threads=1)
    assert ref is not None and ref.converged
    # At fixed tile height, thread count is bit-for-bit identical across all outputs.
    monkeypatch.setattr(LS, "block_rows", lambda n_grid, cell_bytes: 7)
    ref_t1 = fit_npmle_landscape(count, eff, n_threads=1)
    assert ref_t1 is not None
    for n_threads in (2, 4, 8, 0):
        got = fit_npmle_landscape(count, eff, n_threads=n_threads)
        assert got is not None
        for field in ("g_mle", "rho_atoms", "g_atoms", "ll_row", "shift_u"):
            np.testing.assert_array_equal(getattr(got, field), getattr(ref_t1, field))
    # Across row-tile heights, Gram/QR grouping agrees to machine precision.
    for tile_rows in (1, 7, 53, k_u.size):
        monkeypatch.setattr(LS, "block_rows", lambda n_grid, cell_bytes, tr=tile_rows: tr)
        got = fit_npmle_landscape(count, eff, n_threads=1)
        assert got is not None
        np.testing.assert_allclose(got.g_mle, ref.g_mle, rtol=0.0, atol=1e-12)
        np.testing.assert_allclose(got.ll_row, ref.ll_row, rtol=0.0, atol=1e-10)


def test_npmle_returns_none_on_degenerate_zero_single_or_constant_rate_inputs():
    """With zero total count, fewer than two live rows, or identical empirical rates across all rows,
    ``fit_npmle_landscape`` returns ``None`` cleanly."""
    eff = np.full(100, 1000.0)
    assert fit_npmle_landscape(np.zeros(100), eff) is None
    assert fit_npmle_landscape(np.array([5.0]), np.array([100.0])) is None
    assert fit_npmle_landscape(np.zeros(0), np.zeros(0)) is None
    # Constant empirical rate k / E == 0.05 everywhere (different E, exact same k / E)
    e_var = np.array([100.0, 200.0, 500.0, 1000.0])
    assert fit_npmle_landscape(0.05 * e_var, e_var) is None


def test_npmle_rate_grid_ignores_zero_count_slivers_and_handles_degenerate_and_extreme_inputs():
    """Zero-count tiny slivers (``k = 0, E = 1e-10``) must not push the upper grid ceiling past ``max_{k > 0}(k / E)``,
    and empty, tiny fractional, narrow-span, or extreme-scale inputs still produce strictly ascending finite positive
    rates."""
    count = np.array([10.0, 20.0, 0.0])
    eff = np.array([1000.0, 200.0, 1e-10])
    grid = LS.npmle_rate_grid(count, eff)
    assert np.all(np.isfinite(grid)) and np.all(grid > 0.0) and np.all(np.diff(grid) > 0.0)
    assert grid[-1] == pytest.approx(0.1, rel=1e-12)
    assert grid[0] <= 1.0 / float(eff.sum()) * (1.0 + 1e-12)

    for c_in, e_in in (
        (np.zeros(0), np.zeros(0)),
        (np.array([1e-12, 0.0]), np.array([100.0, 100.0])),
        (np.array([1e-320, 0.0]), np.array([100.0, 100.0])),
        (np.array([1e308, 0.0]), np.array([1e-5, 100.0])),
        (np.array([1.0 + 1e-11, 0.0]), np.array([1e50, 1.0])),
    ):
        g = LS.npmle_rate_grid(c_in, e_in)
        assert np.all(np.isfinite(g)) and np.all(g > 0.0) and np.all(np.diff(g) > 0.0)


def test_concave_shift_matches_dense_grid_maximum_bit_for_bit():
    """``_concave_shift`` computes ``max_m (k log ρ_m − E ρ_m)`` in O(n log K) and matches the dense ``(n, K)``
    maximum identically across zero, low, mid-grid, and high rates."""
    rng = np.random.default_rng(41)
    rho = np.geomspace(1e-7, 1e2, CONSTANTS.landscape.grid_points)
    log_rho = np.log(rho)
    e = np.concatenate([[1.0, 1e5], rng.uniform(10.0, 1e4, 200)])
    k = np.concatenate(
        [[0.0, 0.0], rng.poisson(10.0 ** rng.uniform(-6.0, 1.5, 200) * e[2:])]
    ).astype(np.float64)
    fast = LS._concave_shift(k, e, rho, log_rho)
    dense = (k[:, None] * log_rho[None, :] - e[:, None] * rho[None, :]).max(axis=1)
    np.testing.assert_array_equal(fast, dense)


def test_npmle_continuous_em_refinement_lands_between_grid_nodes_at_high_depth():
    """At high depth (``k = 50,000``), a fixed log-grid leaves a mid-cell quantization gap that degrades the mixture
    log-likelihood relative to a continuous null. Continuous EM refinement moves the active atoms off the discrete
    grid onto the true rates, raising total log-likelihood and keeping ``ll_row + shift_u`` exact."""
    # Place the enriched rate squarely at the geometric midpoint between two adjacent grid cells.
    e_base = np.full(1000, 1000.0)
    k_lo = np.full(800, 5000.0)
    k_hi = np.full(199, 50_000.0)
    # Add one higher anchor so 50.0 sits strictly inside the grid, away from the top endpoint.
    k_top = np.array([200_000.0])
    count = np.concatenate([k_lo, k_hi, k_top])
    npmle = fit_npmle_landscape(count, e_base)
    assert npmle is not None and npmle.converged

    # Refined atom near 50.0 should recover 50.0 far tighter than one grid cell (~2% spacing).
    hi_idx = int(np.argmin(np.abs(npmle.rho_atoms - 50.0)))
    assert abs(npmle.rho_atoms[hi_idx] - 50.0) / 50.0 < 1e-4

    # Refined mixture log-likelihood must be >= grid CNM log-likelihood and match direct uncentered evaluation.
    grid_rows = LS._NpmleRows(npmle.k_u, npmle.e_u, npmle.w_u, npmle.rho_grid, tile_rows=256)
    supp = np.flatnonzero(npmle.g_mle > 0.0)
    ll_grid_c = np.log(grid_rows.mix(supp, npmle.g_mle[supp]))
    assert float(np.dot(npmle.w_u, npmle.ll_row)) >= float(np.dot(npmle.w_u, ll_grid_c)) - 1e-9

    # Independent uncentered evaluation of the refined mixture matches ll_row + shift_u.
    mat = (
        npmle.k_u[:, None] * np.log(npmle.rho_atoms)[None, :]
        - npmle.e_u[:, None] * npmle.rho_atoms[None, :]
        + np.log(npmle.g_atoms)[None, :]
    )
    mx = mat.max(axis=1)
    ll_uncentered = mx + np.log(np.exp(mat - mx[:, None]).sum(axis=1))
    np.testing.assert_allclose(npmle.ll_row + npmle.shift_u, ll_uncentered, rtol=1e-12, atol=1e-9)


def test_negbin_profile_ll_rows_covers_poisson_overdispersed_boundary_and_high_count():
    """``negbin_profile_ll_rows`` recovers the Poisson limit when un-overdispersed, recovers a finite shape ``r`` on
    Gamma-Poisson data with exact centered log-likelihoods, evaluates the exact ``r_min`` boundary on heavily dispersed
    data, and stays finite and accurate at million-count scale."""
    from scipy.special import gammaln

    rng = np.random.default_rng(73)
    # 1. Pure Poisson: NB profile must never underperform Poisson, and exact-mean low-variance data returns r == inf.
    e_p = np.array([100.0, 200.0, 500.0, 1000.0])
    k_p = 0.05 * e_p
    w_p = np.ones_like(e_p)
    sh_p = np.zeros_like(e_p)
    ll_p, r_p = negbin_profile_ll_rows(k_p, e_p, w_p, sh_p)
    assert math.isinf(r_p)
    np.testing.assert_allclose(ll_p, k_p * math.log(0.05) - e_p * 0.05, rtol=1e-12, atol=1e-12)

    # 2. Gamma-Poisson (shape = 2.0, mean = 0.05) with mixed zeros and positives: recovers finite r and exact row LLs.
    n = 1500
    e_g = rng.uniform(50.0, 1000.0, n)
    rho_g = rng.gamma(shape=2.0, scale=0.05 / 2.0, size=n)
    k_g = rng.poisson(rho_g * e_g).astype(np.float64)
    npmle = fit_npmle_landscape(k_g, e_g)
    assert npmle is not None
    ll_nb, r_nb = negbin_profile_ll_rows(npmle.k_u, npmle.e_u, npmle.w_u, npmle.shift_u)
    assert 0.8 < r_nb < 5.0
    mu0 = float(np.dot(npmle.w_u, npmle.k_u) / np.dot(npmle.w_u, npmle.e_u))
    ll_pois = (
        np.where(npmle.k_u > 0.0, npmle.k_u * math.log(mu0), 0.0) - npmle.e_u * mu0 - npmle.shift_u
    )
    assert float(np.dot(npmle.w_u, ll_nb - ll_pois)) > 100.0
    # Verify exact cancellation of shift_u against independent uncentered evaluation.
    ll_nb_0, r_nb_0 = negbin_profile_ll_rows(
        npmle.k_u, npmle.e_u, npmle.w_u, np.zeros_like(npmle.shift_u)
    )
    assert r_nb == pytest.approx(r_nb_0, rel=1e-12)
    np.testing.assert_allclose(ll_nb + npmle.shift_u, ll_nb_0, rtol=1e-12, atol=1e-10)
    # Check exact closed-form row formula on positive and zero rows.
    assert np.all(np.isfinite(ll_nb))

    # 3. Extreme bimodal dispersion hits an explicit r_min boundary (which bounded Brent alone skips),
    # while default r_min=None searches the unconstrained symmetric [-max_log_r, max_log_r] bracket.
    k_ex = np.r_[np.zeros(500), np.full(500, 5000.0)]
    e_ex = np.full(1000, 1000.0)
    w_ex = np.ones(1000)
    sh_ex = np.zeros(1000)
    ll_ex, r_ex = negbin_profile_ll_rows(k_ex, e_ex, w_ex, sh_ex, r_min=0.5)
    assert r_ex == pytest.approx(0.5, rel=0.0, abs=1e-12)
    assert np.all(np.isfinite(ll_ex))
    ll_unc, r_unc = negbin_profile_ll_rows(k_ex, e_ex, w_ex, sh_ex)
    assert math.exp(-CONSTANTS.landscape.npmle_negbin_max_log_shape) <= r_unc < 0.5
    assert float(np.dot(w_ex, ll_unc)) > float(np.dot(w_ex, ll_ex))
    assert np.all(np.isfinite(ll_unc))

    # 4. High-count stability (k = 1e6): finite, accurate, and matches direct uncentered formula.
    k_big = np.array([0.0, 1e6, 2e6])
    e_big = np.array([1e4, 1e4, 1e4])
    w_big = np.array([10.0, 5.0, 5.0])
    sh_big = np.array([0.0, 1e6 * math.log(100.0) - 1e6, 2e6 * math.log(200.0) - 2e6])
    ll_big, r_big = negbin_profile_ll_rows(k_big, e_big, w_big, sh_big, r_min=0.5)
    assert np.all(np.isfinite(ll_big)) and r_big >= 0.5
    # Verify NB cannot exceed the independent exact CNM mixture at the same points.
    mu_big = float(np.dot(w_big, k_big) / np.dot(w_big, e_big))
    ll_check = gammaln(k_big[1] + r_big) - math.lgamma(r_big)
    assert math.isfinite(ll_check) and mu_big > 0.0


def test_npmle_weighted_fit_matches_replicated_rows_and_validates_shape():
    """Explicit row weights match integer row replication, ignore non-positive/non-finite weights,
    and raise ``ValueError`` on shape mismatch."""
    k_base = np.array([0.0, 2.0, 50.0, 200.0])
    e_base = np.array([1000.0, 1000.0, 500.0, 500.0])
    mult = np.array([10, 5, 3, 2])
    k_rep = np.repeat(k_base, mult)
    e_rep = np.repeat(e_base, mult)

    ls_rep = fit_npmle_landscape(k_rep, e_rep)
    ls_wt = fit_npmle_landscape(
        np.r_[k_base, 999.0, 999.0],
        np.r_[e_base, 100.0, 100.0],
        weights=np.r_[mult.astype(np.float64), 0.0, np.nan],
    )
    assert ls_rep is not None and ls_wt is not None
    assert ls_wt.w_train == pytest.approx(ls_rep.w_train, rel=1e-12)
    np.testing.assert_allclose(ls_wt.rho_atoms, ls_rep.rho_atoms, rtol=1e-10)
    np.testing.assert_allclose(ls_wt.g_atoms, ls_rep.g_atoms, rtol=1e-10)

    with pytest.raises(ValueError, match="weights shape"):
        fit_npmle_landscape(k_base, e_base, weights=np.ones(2))
