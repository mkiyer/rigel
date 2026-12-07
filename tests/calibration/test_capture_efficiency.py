"""``capture_efficiency``: Poisson-mixture capture reader in canonical uncaptured-baseline units.

Tests pin the reader's first-principles guarantees:
- Strict genic-only training preserving exact bit-identical intergenic independence, with Fisher source-uncertainty
  attenuation in training (``attenuate=True``) and unattenuated finite-variance readout (``attenuate=False``).
- Exact Bayes geometric readout published directly in uncaptured-baseline units (baseline == 1.0) with one-pseudo-region
  uniform hull regularization (eliminating inter-atom gap snapping), intronic exposure-weighted median baseline (with
  below-anchor intronless fallback), exposure-balanced joint region+boundary readout prior, and exact neutral ``1.0``
  on unsupported regions and boundaries regardless of ``log_bg_delta``.
- Within-locus symmetric-mirror conditional-Binomial exon-vs-intron evidence gate (with intronless NB Vuong-BIC
  fallback) × shifted-geometric-mean Erlang-2 visibility ``w_vis``: exact ``0.0`` on paired-locus CNV, lognormal,
  packed genomes, exonic RNA leakage, and Gamma WGS dispersion while detecting expressed targeted panels, mild capture,
  and high-depth gradients.
- Strict invariances: exact intergenic independence, exact held-out boundary invariance, density-unit scale invariance,
  grid-resolution stability, tile-height and thread-count bit-identity, NaN/Inf/degenerate safety, and
  ``np.errstate(all="raise")`` cleanliness.
- ``calibrate`` wiring: ``calib_refit_iters=0`` skip, intergenic-free active capture, and diagnostics/logging.
"""

from __future__ import annotations

import logging
import math
import warnings

import numpy as np
import pytest
from _synthetic import spike_pmf

import rigel.calibration.capture_efficiency as CE
import rigel.calibration.landscape as LS
from rigel.calibration.capture_efficiency import (
    CaptureReading,
    effective_counts,
    fit_capture_reading,
)
from rigel.calibration.effective_length import UNBOUNDED_REACH
from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_POS
from rigel.config import CONSTANTS


def _fit_simple(
    k_r,
    S_r,
    *,
    sig=None,
    obs_r=None,
    var_r=None,
    k_b=(),
    S_b=(),
    obs_b=None,
    var_b=None,
    ref_id=None,
    n_threads: int = 1,
) -> tuple[CaptureReading, LS.NpmleLandscape | None]:
    k_r = np.asarray(k_r, dtype=np.float64)
    S_r = np.asarray(S_r, dtype=np.float64)
    k_b = np.asarray(k_b, dtype=np.float64)
    S_b = np.asarray(S_b, dtype=np.float64)
    if sig is None:
        sig = np.full(k_r.shape[0], BIT_EXON_POS, dtype=np.uint8)
    if obs_r is None:
        obs_r = np.maximum(np.nan_to_num(k_r, nan=0.0, posinf=0.0, neginf=0.0), 0.0)
    if var_r is None:
        var_r = np.zeros_like(k_r)
    if obs_b is None:
        obs_b = np.maximum(np.nan_to_num(k_b, nan=0.0, posinf=0.0, neginf=0.0), 0.0)
    if var_b is None:
        var_b = np.zeros_like(k_b)
    return fit_capture_reading(
        sig, k_r, S_r, obs_r, var_r, k_b, S_b, obs_b, var_b, ref_id=ref_id, n_threads=n_threads
    )


def _dense_log_delta(
    rho_a: np.ndarray, p_a: np.ndarray, log_anchor: float, k: np.ndarray, S: np.ndarray
) -> np.ndarray:
    """Closed-form untiled matrix specification of ``E[log ρ | k, S] - log_anchor``."""
    log_r = np.log(rho_a)
    log_p = np.log(p_a)
    prior_delta = float(np.dot(p_a, log_r)) - float(log_anchor)
    ll = np.where(S[:, None] > 0.0, k[:, None] * log_r[None, :] - rho_a[None, :] * S[:, None], 0.0)
    a = log_p[None, :] + ll
    a -= a.max(axis=1, keepdims=True)
    w = np.exp(a)
    mean_log = (w @ log_r) / np.maximum(w.sum(axis=1), np.finfo(np.float64).tiny)
    return np.where(S > 0.0, mean_log - log_anchor, prior_delta)


# --- effective_counts: Fisher attenuation (training) & finite-variance readout ------------------------------


def test_effective_counts_training_and_readout():
    """Training mode (``attenuate=True``) applies exact Fisher scaling while preserving ``k/S`` and keeping zero-count
    anchors untouched; readout mode (``attenuate=False``) keeps raw counts for all finite ``var_g`` (including high
    unstranded exon variance) and zeros only non-finite ``var_g`` without warnings."""
    k = np.array([0.0, 10.0, 500.0, 20.0, np.nan, -3.0])
    S = np.array([1000.0, 1000.0, 1000.0, 1000.0, 1000.0, 1000.0])
    obs = np.array([0.0, 100.0, 1000.0, 50.0, 10.0, 10.0])
    vg = np.array([np.inf, 2.0, 55.0, np.inf, 0.0, 0.0])

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        kt, St = effective_counts(k, S, obs, vg, attenuate=True)
        kr, Sr = effective_counts(k, S, obs, vg, attenuate=False)

    # Training mode: exact Fisher scaling
    assert kt[0] == 0.0 and St[0] == 1000.0  # obs==0 anchor keeps full exposure even with var_g=inf
    assert kt[1] == pytest.approx(10.0 / (1.0 + 10.0 * 2.0))
    assert kt[1] / St[1] == pytest.approx(10.0 / 1000.0)
    assert kt[2] == pytest.approx(500.0 / (1.0 + 500.0 * 55.0))
    assert kt[3] == 0.0 and St[3] == 0.0  # obs>0 & var_g=inf -> zeroed
    assert kt[4] == 0.0 and St[4] == 0.0 and kt[5] == 0.0 and St[5] == 0.0

    # Readout mode: raw counts preserved for all finite var_g (even var_g=55); only non-finite var_g zeroed
    assert kr[0] == 0.0 and Sr[0] == 1000.0
    assert kr[1] == 10.0 and Sr[1] == 1000.0
    assert kr[2] == 500.0 and Sr[2] == 1000.0
    assert kr[3] == 0.0 and Sr[3] == 0.0
    assert kr[4] == 0.0 and Sr[4] == 0.0 and kr[5] == 0.0 and Sr[5] == 0.0


def test_invalid_sources_and_vanishing_exposures_are_unresolved():
    """Invalid variance, invalid/inconsistent obs, and sub-floor exposures (before or after attenuation)
    map cleanly to ``(0, 0)`` under ``np.errstate(all='raise')``, and unresolved regions and boundaries read
    the exact same prior neutral level without leaking top-of-prior enrichment."""
    opp = CONSTANTS.calibration.opportunity_floor
    k = np.ones(10)
    S = np.full_like(k, 1000.0)
    S[-2] = 0.5 * opp  # sub-floor on input (cleared in both training and readout)
    S[-1] = 2.0 * opp  # vanishes below floor after Fisher attenuation (v=100)
    obs = np.array([1, 1, 1, 1, np.nan, np.inf, -1, 0, 1, 1], dtype=np.float64)
    v = np.array([np.inf, -np.inf, np.nan, -1, 0, 0, 0, 0, 0, 100], dtype=np.float64)

    with np.errstate(all="raise"):
        kt, St = effective_counts(k, S, obs, v, attenuate=True)
        kr, Sr = effective_counts(k, S, obs, v, attenuate=False)
    np.testing.assert_array_equal(kt, 0.0)
    np.testing.assert_array_equal(St, 0.0)
    np.testing.assert_array_equal(kr[:-1], 0.0)
    np.testing.assert_array_equal(Sr[:-1], 0.0)
    assert kr[-1] == 1.0 and Sr[-1] == 2.0 * opp

    # End-to-end: sub-floor region (k=5, S=1e-12), negative-var region, inconsistent (obs=0, k=5) region,
    # and sub-floor/missing/non-finite boundaries must all read the exact same neutral prior contrast as S==0.
    k_r = np.r_[np.repeat([10.0, 500.0], 100), 0.0, 5.0, 5.0, 5.0]
    S_r = np.r_[np.full(200, 1000.0), 0.0, 1e-12, 1000.0, 1000.0]
    obs_r = np.r_[k_r[:200], 0.0, 5.0, 5.0, 0.0]
    var_r = np.r_[np.zeros(200), 0.0, 0.0, -1.0, 0.0]
    k_b = np.array([5000.0, 0.0, 5.0, 5.0])
    S_b = np.array([100.0, 0.0, 100.0, 1e-12])
    var_b = np.array([0.0, 0.0, np.inf, 0.0])

    r, _ = _fit_simple(k_r, S_r, obs_r=obs_r, var_r=var_r, k_b=k_b, S_b=S_b, var_b=var_b)
    assert not np.any(r.resolved_region[-4:])
    np.testing.assert_array_equal(r.efficiency_region[-4:], 1.0)
    assert r.efficiency_boundary[0] > r.efficiency_region[100]
    np.testing.assert_array_equal(r.efficiency_boundary[1:], 1.0)


def test_repeating_a_panel_preserves_local_readout_and_visibility():
    """Replicating a panel 2× or 8× (including high-variance unstranded targets) leaves ``w_vis``,
    uncertain-vs-certain local contrast, ``eff_r``, ``eff_b``, and ``saturation`` invariant."""
    k = np.repeat([10.0, 1000.0, 1000.0], [200, 90, 90])
    S = np.full_like(k, 1000.0)
    obs = k.copy()
    obs[-90:] *= 50.0
    v = np.zeros_like(k)
    v[-90:] = 12.0
    k_b = np.array([10.0, 500.0, 500.0])
    S_b = np.array([500.0, 500.0, 500.0])
    obs_b = np.array([10.0, 500.0, 25_000.0])
    v_b = np.array([0.0, 0.0, 12.0])

    base, _ = _fit_simple(k, S, obs_r=obs, var_r=v, k_b=k_b, S_b=S_b, obs_b=obs_b, var_b=v_b)
    assert base.evidence_weight > 0.999 and base.visibility_weight > 0.99
    assert base.efficiency_region[-1] == base.efficiency_region[200]
    assert base.efficiency_boundary[-1] == base.efficiency_boundary[1]

    for mult in (2, 8):
        rep, _ = _fit_simple(
            np.tile(k, mult),
            np.tile(S, mult),
            obs_r=np.tile(obs, mult),
            var_r=np.tile(v, mult),
            k_b=np.tile(k_b, mult),
            S_b=np.tile(S_b, mult),
            obs_b=np.tile(obs_b, mult),
            var_b=np.tile(v_b, mult),
        )
        assert rep.visibility_weight == pytest.approx(base.visibility_weight, rel=1e-12)
        assert rep.evidence_weight > 0.999
        assert rep.efficiency_region[k.size - 1] == rep.efficiency_region[200]
        assert rep.efficiency_boundary[k_b.size - 1] == rep.efficiency_boundary[1]
        np.testing.assert_allclose(
            rep.efficiency_region[: k.size], base.efficiency_region, rtol=1e-2
        )
        np.testing.assert_allclose(
            rep.efficiency_boundary[: k_b.size], base.efficiency_boundary, rtol=1e-2
        )
        assert rep.saturation == pytest.approx(base.saturation, rel=1e-2)


# --- Core model readout, interior floor, and exposure-balanced boundary prior -------------------------------


def test_bimodal_capture_readout_saturation_and_unsupported_resolution():
    """On a 100× bimodal exome-capture library, uncaptured introns sit at ~1.0, captured exons and ``saturation`` sit
    near ~100×, unsupported/unidentifiable slots are marked unresolved with identical prior contrast, and a well-measured
    unprobed zero-count exon sits near 1.0."""
    rng = np.random.default_rng(11)
    n_in, n_ex = 800, 200
    S_bg = rng.uniform(500.0, 2000.0, n_in)
    S_cap = rng.uniform(500.0, 2000.0, n_ex)
    k_bg = rng.poisson(1e-3 * S_bg).astype(np.float64)
    k_cap = rng.poisson(1e-1 * S_cap).astype(np.float64)

    # Append 3 probe regions: S=0 unsupported, var_g=inf unidentifiable, and well-measured k=0 unprobed exon (1 kb)
    k_r = np.r_[k_bg, k_cap, 0.0, 50.0, 0.0]
    S_r = np.r_[S_bg, S_cap, 0.0, 1000.0, 1000.0]
    obs_r = np.r_[k_bg, k_cap * 5.0, 0.0, 100.0, 0.0]
    var_r = np.r_[np.zeros(n_in + n_ex), 0.0, np.inf, 0.0]
    sig = np.r_[
        np.full(n_in, BIT_INTRON_POS, dtype=np.uint8),
        np.full(n_ex + 3, BIT_EXON_POS, dtype=np.uint8),
    ]

    r, ls = _fit_simple(k_r, S_r, sig=sig, obs_r=obs_r, var_r=var_r)
    assert ls is not None and ls.converged
    assert r.weight > 0.90
    assert 60.0 < r.saturation < 160.0

    c = r.efficiency_region
    med_in = float(np.median(c[:n_in]))
    med_ex = float(np.median(c[n_in : n_in + n_ex]))
    assert med_in == pytest.approx(1.0, rel=0.25)
    assert 70.0 < med_ex / med_in < 140.0

    # S=0 and var_g=inf are marked unresolved and share the exact prior contrast; k=0 on S=1000 sits near 1.0
    assert not r.resolved_region[-3] and not r.resolved_region[-2]
    assert c[-3] == c[-2]
    assert r.resolved_region[-1] and abs(np.log(c[-1] / med_in)) < np.log(2.0)


def test_interior_uniform_floor_prevents_inter_atom_gap_snapping():
    """A high-depth region sitting in the gap between bimodal 1× and 250× atoms (true 75×) reads ~75× thanks to
    the unified one-pseudo-region grid floor rather than snapping onto the nearest sparse CNM atom."""
    k_r = np.r_[np.full(200, 10.0), np.full(200, 2500.0), 750.0]
    S_r = np.full(401, 1000.0)
    r, _ = _fit_simple(k_r, S_r)
    c = r.efficiency_region
    assert 65.0 < c[-1] / c[0] < 85.0
    assert 220.0 < c[200] / c[0] < 270.0


def test_exposure_balanced_boundary_prior_tracks_boundaries_with_zero_region_leakage():
    """The joint exposure-balanced boundary readout prior tracks both junction-enriched boundaries (above region max)
    and intermediate exon-intron boundaries (below exon peak) while leaving every region efficiency and library scalar
    bit-identical, and unresolved boundaries match unresolved regions."""
    k_r = np.r_[np.full(100, 10.0), np.full(100, 500.0), 0.0]
    S_r = np.r_[np.full(200, 1000.0), 0.0]
    r0, _ = _fit_simple(k_r, S_r, k_b=[0.0, 0.0], S_b=[100.0, 0.0])

    # Junction-enriched boundaries (500× low rate, 10× above training max) + one unresolved boundary
    k_hot = np.r_[np.full(20, 500.0), 0.0]
    S_hot = np.r_[np.full(20, 100.0), 0.0]
    r1, _ = _fit_simple(k_r, S_r, k_b=k_hot, S_b=S_hot)

    np.testing.assert_array_equal(r0.efficiency_region, r1.efficiency_region)
    assert r0.saturation == r1.saturation and r0.weight == r1.weight and r0.anchor == r1.anchor
    assert r1.efficiency_boundary[0] / r1.efficiency_region[0] > 200.0
    assert r1.efficiency_boundary[-1] == r1.efficiency_region[-1]

    # Intermediate exon-intron boundaries at 50% of exon rate (25× vs 50× exons) do not snap to 50×
    k_mid = np.r_[np.full(40, 25.0), np.full(40, 1.0)]
    S_mid = np.full(80, 100.0)
    r2, _ = _fit_simple(k_r, S_r, k_b=k_mid, S_b=S_mid)
    np.testing.assert_array_equal(r0.efficiency_region, r2.efficiency_region)
    mid_ratio = float(r2.efficiency_boundary[0] / r2.efficiency_region[0])
    assert 18.0 < mid_ratio < 32.0


def test_unsupported_continuity_as_S_approaches_zero():
    """Unsupported exposures (``S <= opportunity_floor``) read exact canonical neutral ``1.0`` regardless of
    ``log_bg_delta``, while resolved exposures just above ``opportunity_floor`` vary continuously."""
    opp = CONSTANTS.calibration.opportunity_floor
    k_r = np.r_[np.full(100, 10.0), np.full(100, 1000.0), 0.0, 0.0, 0.0, 0.0]
    S_r = np.r_[np.full(200, 1000.0), 0.0, 1e-12, 2.0 * opp, 4.0 * opp]
    r, _ = _fit_simple(k_r, S_r)
    assert not r.resolved_region[-4] and not r.resolved_region[-3]
    assert r.resolved_region[-2] and r.resolved_region[-1]
    assert r.efficiency_region[-4] == 1.0 and r.efficiency_region[-3] == 1.0
    assert abs(r.efficiency_region[-1] - r.efficiency_region[-2]) < 1e-6


# --- Anti-Overfitting & Sensitivity Gates -------------------------------------------------------------------


def test_uncaptured_homogeneous_gamma_and_lognormal_wgs_are_suppressed():
    """Homogeneous Poisson, ``Gamma(0.5)``, heavy-tailed ``Gamma(0.25)``, and human-scale
    ``Lognormal(σ=0.5, N=5000)`` unimodal dispersion all yield exact flat ``weight == 0.0``."""
    rng = np.random.default_rng(71)

    # 1. Homogeneous Poisson
    S = rng.uniform(500.0, 5000.0, 1000)
    k = rng.poisson(0.01 * S).astype(np.float64)
    r_hom, _ = _fit_simple(k, S)
    assert r_hom.weight == 0.0

    # 2. Gamma(0.5) and heavy-tailed Gamma(0.25) WGS
    for shape in (0.5, 0.25):
        S2 = rng.uniform(500.0, 5000.0, 2000)
        k2 = rng.poisson(S2 * rng.gamma(shape, 0.02 / shape, 2000)).astype(np.float64)
        r_gam, _ = _fit_simple(k2, S2)
        assert r_gam.weight == 0.0, f"Gamma({shape}) leaked weight={r_gam.weight}"

    # 3. Unimodal Lognormal(σ=0.5) GC-bias WGS at N=5000
    S3 = rng.uniform(200.0, 2000.0, 5000)
    k3 = rng.poisson(S3 * 0.05 * np.exp(rng.normal(0.0, 0.5, 5000))).astype(np.float64)
    r_ln, _ = _fit_simple(k3, S3)
    assert r_ln.weight == 0.0
    np.testing.assert_array_equal(r_ln.efficiency_region, 1.0)


def test_high_depth_monotonicity_without_grid_vs_nb_collapse():
    """Continuous EM atom refinement guarantees monotonic 10× recovery from ``k_hi = 2,000`` to ``100,000``
    even on a wide dynamic-range grid where a fixed mesh would lose to the continuous NB null."""
    ratios = []
    for k_hi in (2_000.0, 10_000.0, 50_000.0, 100_000.0):
        k_r = np.r_[np.full(50, k_hi / 10.0), np.full(50, k_hi)]
        S_r = np.full(100, 1000.0)
        r, _ = _fit_simple(k_r, S_r)
        assert r.weight > 0.95
        ratios.append(float(r.efficiency_region[50] / r.efficiency_region[0]))
    assert all(9.9 < x < 10.1 for x in ratios), ratios
    assert abs(ratios[-1] - 10.0) <= abs(ratios[0] - 10.0) + 1e-6


@pytest.mark.parametrize("cap_frac", [0.80, 0.95, 0.99])
def test_captured_majority_preserves_contrast_and_baseline(cap_frac: float):
    """Even when 80–99 % of regions are captured at 100×, contrast stays ~100× and the uncaptured minority stays
    anchored near canonical 1.0 rather than drifting into the captured mode."""
    n = 1000
    n_hi = int(round(n * cap_frac))
    n_lo = n - n_hi
    k_r = np.r_[np.full(n_lo, 10.0), np.full(n_hi, 1000.0)]
    S_r = np.full(n, 1000.0)
    r, _ = _fit_simple(k_r, S_r)
    c = r.efficiency_region
    assert r.weight > 0.98
    assert 95.0 < c[-1] / c[0] < 102.0
    assert c[0] == pytest.approx(1.0, rel=0.10)


def test_sparse_panel_vs_zero_gdna_aligner_spikes_and_rare_outliers():
    """Sparse clinical panels (0.5 % and 0.05 % plasma targets) fire strongly, while zero-gDNA aligner spikes
    collapse via ``w_vis`` and 1–5 rare 1000× mapper outlier spikes in 50k flat regions yield exact ``s_ev == 0``."""
    n = 4000
    is_hot = np.zeros(n, dtype=bool)
    is_hot[:20] = True
    S_r = np.full(n, 1000.0)
    k_r = np.where(is_hot, 20.0, 0.02)

    # Sparse clinical capture panel: RNA concentrates on the 0.5 % captured targets
    rna_panel = np.where(is_hot, 20_000.0, 20.0)
    r_panel, _ = _fit_simple(k_r, S_r, obs_r=k_r + rna_panel)
    assert r_panel.evidence_weight > 0.95
    assert r_panel.visibility_weight > 0.80
    assert r_panel.weight > 0.75
    assert r_panel.efficiency_region[0] / r_panel.efficiency_region[-1] > 100.0

    # Zero-gDNA aligner spikes: uniform RNA sits on k=0 exons -> visibility collapses weight
    k_art = np.where(is_hot, 20.0, 0.0)
    rna_unif = np.full(n, 500.0)
    r_art, _ = _fit_simple(k_art, S_r, obs_r=k_art + rna_unif)
    assert r_art.visibility_weight < 0.01
    assert r_art.weight < 0.01
    assert r_art.saturation < 1.2

    # Rare 1000× spikes (1, 2, 5 of 50k) are suppressed by Satterthwaite n_eff; 25-exon (0.05 %) plasma panel fires
    rng = np.random.default_rng(7)
    S_50k = np.full(50_000, 1000.0)
    for n_spikes in (1, 2, 5):
        lam = np.full(50_000, 1.0)
        lam[:n_spikes] = 1000.0
        r_sp, _ = _fit_simple(rng.poisson(lam).astype(np.float64), S_50k)
        assert r_sp.evidence_weight == 0.0 and r_sp.weight == 0.0
    lam_pl = np.full(50_000, 1.0)
    lam_pl[:25] = 100.0
    r_pl, _ = _fit_simple(rng.poisson(lam_pl).astype(np.float64), S_50k)
    assert r_pl.evidence_weight > 0.99


def test_trace_gdna_poisson_lottery_damped_by_local_visibility():
    """At trace 0.1 % gDNA where ~87 % of truly captured exons draw ``k=0``, ``w_vis`` prevents 600:1
    within-exome Poisson-lottery contrast inflation."""
    rng = np.random.default_rng(19)
    n = 4000
    is_cap = np.zeros(n, dtype=bool)
    is_cap[:600] = True
    S_r = np.full(n, 1000.0)
    k_r = rng.poisson(np.where(is_cap, 0.14, 0.0002)).astype(np.float64)
    rna = np.where(is_cap, 500.0, 1.0)
    r, _ = _fit_simple(k_r, S_r, obs_r=k_r + rna)
    assert r.visibility_weight < 0.20
    assert r.weight < 0.20
    assert r.saturation < 5.0


def test_finite_high_var_exon_survives_readout_while_nonfinite_is_unresolved():
    """Finite deconvolution variance is attenuated in training only, never cut off at readout:
    unstranded captured exons legitimately carry high finite variance (e.g. ``var_g = 55``) and must
    retain their capture contrast at readout (suppressing them collapses real unstranded capture and
    degrades stranded low-depth capture while buying nothing on stranded >=5% libraries). Only
    unidentifiable non-finite/negative variance (``var_g = inf``) or sub-floor support is marked
    unresolved and published at exact canonical neutral ``1.0``."""
    k_r = np.r_[np.full(200, 10.0), np.full(100, 1000.0), 500.0, 500.0]
    S_r = np.full(302, 1000.0)
    obs_r = k_r * 2.0
    var_r = np.r_[np.zeros(300), 55.0, np.inf]
    r, _ = _fit_simple(k_r, S_r, obs_r=obs_r, var_r=var_r)
    c = r.efficiency_region
    assert c[200] / c[0] > 70.0
    assert r.resolved_region[-2] and c[-2] / c[0] > 30.0
    assert not r.resolved_region[-1] and c[-1] == 1.0


def test_multi_tier_and_continuous_graded_capture_track_true_levels():
    """Three discrete probe tiers (1× / 10× / 200×) and a continuous log-uniform gradient (5×..100×) over an
    uncaptured background are both recovered faithfully without forcing bimodality."""
    k_3 = np.r_[np.full(200, 5.0), np.full(100, 50.0), np.full(100, 1000.0)]
    S_3 = np.full(400, 1000.0)
    r3, _ = _fit_simple(k_3, S_3)
    c3 = r3.efficiency_region
    assert 8.5 < c3[200] / c3[0] < 11.5
    assert 170.0 < c3[300] / c3[0] < 220.0

    rng = np.random.default_rng(29)
    n_bg, n_grad = 600, 600
    true_mult = np.r_[np.ones(n_bg), np.exp(rng.uniform(math.log(5.0), math.log(100.0), n_grad))]
    S_c = np.full(n_bg + n_grad, 2000.0)
    k_c = rng.poisson(0.01 * true_mult * S_c).astype(np.float64)
    rc, _ = _fit_simple(k_c, S_c)
    assert rc.weight > 0.95
    corr = float(np.corrcoef(np.log(true_mult[n_bg:]), np.log(rc.efficiency_region[n_bg:]))[0, 1])
    assert corr > 0.96


# --- Strict Invariances & Numerical Safety ------------------------------------------------------------------


def test_exact_intergenic_independence():
    """Intergenic counts (0, 1, 2, 61, or 1000× RNA) change genic efficiencies, anchor, and saturation by 0 bits."""
    k_gen = np.r_[np.full(60, 10.0), np.full(60, 1000.0)]
    S_gen = np.full(120, 1000.0)
    sig_gen = np.full(120, BIT_EXON_POS, dtype=np.uint8)
    base, _ = _fit_simple(k_gen, S_gen, sig=sig_gen)

    for n_ig, obs_ig in ((0.0, 0.0), (1.0, 1.0), (2.0, 2.0), (61.0, 61.0), (50.0, 1e6)):
        k = np.r_[k_gen, n_ig]
        S = np.r_[S_gen, 1500.0]
        obs = np.r_[k_gen, obs_ig]
        sig = np.r_[sig_gen, np.uint8(0)]
        r, _ = _fit_simple(k, S, sig=sig, obs_r=obs)
        np.testing.assert_array_equal(r.efficiency_region[:120], base.efficiency_region)
        assert r.anchor == base.anchor
        assert r.saturation == base.saturation
        assert r.weight == base.weight


def test_within_locus_gate_rejects_cnv_lognormal_packed_and_rna_leak_off():
    """Paired-locus capture-OFF fields (CNV 2:4, Lognormal σ=1, packed zero-intergenic genome, and high-var
    exonic RNA leakage) all yield exact ``weight == 0.0`` across multiple references."""
    rng = np.random.default_rng(73)
    n_genes = 2000
    pat = np.array(
        [0, BIT_INTRON_POS, BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS, BIT_INTRON_POS],
        dtype=np.uint8,
    )
    sig = np.tile(pat, n_genes)
    gene_of = np.repeat(np.arange(n_genes, dtype=np.int64), 6)
    ref_id = (gene_of >= n_genes // 2).astype(np.int32)
    is_ex = sig == BIT_EXON_POS
    S = np.exp(rng.normal(math.log(300.0), 1.0, sig.size))
    zeros = np.zeros_like(S)

    for field in (
        rng.choice([1.0, 2.0], size=n_genes, p=[0.7, 0.3])[gene_of],
        np.exp(rng.normal(-0.5, 1.0, n_genes))[gene_of],
    ):
        k = rng.poisson((5.0 / 300.0) * field * S).astype(np.float64)
        r, _ = _fit_simple(k, S, sig=sig, obs_r=k, var_r=zeros, ref_id=ref_id)
        assert r.evidence_weight == 0.0 and r.weight == 0.0
        np.testing.assert_array_equal(r.efficiency_region, 1.0)

    # Packed genome (zero intergenic regions between genes on one reference) under CNV 2:4 OFF
    pat_pk = np.array(
        [BIT_INTRON_POS, BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS, BIT_INTRON_POS],
        dtype=np.uint8,
    )
    sig_pk = np.tile(pat_pk, n_genes)
    g_pk = np.repeat(np.arange(n_genes, dtype=np.int64), 5)
    S_pk = np.exp(rng.normal(math.log(300.0), 1.0, sig_pk.size))
    cn_pk = rng.choice([1.0, 2.0], size=n_genes, p=[0.7, 0.3])[g_pk]
    k_pk = rng.poisson((5.0 / 300.0) * cn_pk * S_pk).astype(np.float64)
    r_pk, _ = _fit_simple(k_pk, S_pk, sig=sig_pk, obs_r=k_pk, var_r=np.zeros_like(S_pk))
    assert r_pk.evidence_weight == 0.0 and r_pk.weight == 0.0

    # Zero-gDNA high-var exonic RNA leakage
    rna_expr = np.where(is_ex, np.exp(rng.normal(math.log(200.0), 2.0, S.size)), 0.0)
    obs_lk = rng.poisson(rna_expr).astype(np.float64)
    k_lk = np.where(is_ex, rng.poisson(0.005 * rna_expr).astype(np.float64), 0.0)
    vg_lk = np.where(is_ex & (obs_lk > 0.0), 12.0, 0.0)
    r_lk, _ = _fit_simple(k_lk, S, sig=sig, obs_r=obs_lk, var_r=vg_lk, ref_id=ref_id)
    assert r_lk.evidence_weight == 0.0 and r_lk.weight == 0.0


def test_within_locus_gate_detects_expressed_targeted_panel_and_anchors_introns():
    """Expressed stranded targeted panels (100× on 2% and 20× on 5% of genes, ``rna = 10× gDNA``, ``var_g = 0.1``)
    fire cleanly, introns anchor near ``1.0`` via the intronic median baseline, unsupported regions and boundaries
    read exact ``1.0`` even when ``log_bg_delta < 0``, and ``np.errstate(all='raise')`` emits zero errors."""
    rng = np.random.default_rng(79)
    n_genes = 4000
    pat = np.array(
        [0, BIT_INTRON_POS, BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS, BIT_INTRON_POS],
        dtype=np.uint8,
    )
    sig = np.tile(pat, n_genes)
    gene_of = np.repeat(np.arange(n_genes, dtype=np.int64), 6)
    ref_id = (gene_of >= n_genes // 2).astype(np.int32)
    is_ex = sig == BIT_EXON_POS
    is_in = sig == BIT_INTRON_POS
    S = np.exp(rng.normal(math.log(300.0), 1.0, sig.size))
    S[0] = 0.0  # unsupported region
    k_b = np.array([500.0, 0.0, 50.0, 5.0], dtype=np.float64)
    S_b = np.array([100.0, 0.0, 100.0, 1e-12], dtype=np.float64)
    vg_b = np.array([0.0, 0.0, np.inf, 0.0], dtype=np.float64)

    for fold, frac in ((100.0, 0.02), (20.0, 0.05)):
        probed = is_ex & (rng.random(n_genes) < frac)[gene_of]
        gm = np.where(probed, fold, 1.0)
        k = rng.poisson((1.0 / 300.0) * gm * S).astype(np.float64)
        k[0] = 0.0
        rna = np.where(is_ex, rng.poisson(10.0 * gm * (S / 300.0)), 0.0).astype(np.float64)
        vg = np.where(is_ex & (rna > 0.0), 0.1, 0.0)
        with np.errstate(all="raise"):
            r, _ = _fit_simple(
                k,
                S,
                sig=sig,
                obs_r=k + rna,
                var_r=vg,
                k_b=k_b,
                S_b=S_b,
                obs_b=k_b,
                var_b=vg_b,
                ref_id=ref_id,
            )
        assert r.evidence_weight > 0.99
        assert r.weight > 0.95
        assert not r.resolved_region[0] and r.efficiency_region[0] == 1.0
        np.testing.assert_array_equal(r.efficiency_boundary[1:], 1.0)
        assert float(np.median(r.efficiency_region[is_in])) == pytest.approx(1.0, rel=0.10)
        assert 0.6 * fold < r.saturation < 1.4 * fold


def test_kgeom_visibility_stands_down_at_trace_gdna_and_activates_at_multi_fragment_depth():
    """Shifted-geometric-mean Erlang-2 visibility holds trace ``0.1%`` gDNA below ``0.05`` while reaching
    ``> 0.95`` once captured exons hold ``~10`` gDNA fragments."""
    rng = np.random.default_rng(83)
    n_genes = 1000
    pat = np.array(
        [0, BIT_INTRON_POS, BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS, BIT_INTRON_POS],
        dtype=np.uint8,
    )
    sig = np.tile(pat, n_genes)
    gene_of = np.repeat(np.arange(n_genes, dtype=np.int64), 6)
    is_ex = sig == BIT_EXON_POS
    probed = is_ex & (rng.random(n_genes) < 0.20)[gene_of]
    S = np.full(sig.size, 300.0)
    rna = np.where(probed, 500.0, np.where(is_ex, 5.0, 0.0))

    k_trace = rng.poisson(np.where(probed, 0.25, 0.002)).astype(np.float64)
    r_trace, _ = _fit_simple(k_trace, S, sig=sig, obs_r=k_trace + rna, var_r=np.zeros_like(S))
    assert r_trace.visibility_weight < 0.05
    assert r_trace.weight < 0.05

    k_deep = rng.poisson(np.where(probed, 15.0, 0.15)).astype(np.float64)
    r_deep, _ = _fit_simple(k_deep, S, sig=sig, obs_r=k_deep + rna, var_r=np.zeros_like(S))
    assert r_deep.visibility_weight > 0.95
    assert r_deep.weight > 0.95


def _make_large_capture_genome(
    n_genes: int = 20_000,
    fold: float = 100.0,
    frac: float = 0.1,
    k_ex: float = 3.0,
    seed: int = 7,
):
    """Exact synthetic paired-locus capture draw (8 exons, 7 introns, 20 kb intergenic spacer per locus)."""
    rng = np.random.default_rng(seed)
    kinds, lens, locus = [], [], []
    for g in range(n_genes):
        for e in range(8):
            kinds.append(2)
            lens.append(float(np.exp(rng.normal(np.log(150.0), 0.6))))
            locus.append(g)
            if e < 7:
                kinds.append(1)
                lens.append(float(np.exp(rng.normal(np.log(3000.0), 1.2))))
                locus.append(g)
        kinds.append(0)
        lens.append(20000.0)
        locus.append(-1)
    kinds = np.array(kinds, dtype=np.uint8)
    lens = np.maximum(np.array(lens), 50.0)
    locus = np.array(locus)

    n = kinds.size
    rho0 = k_ex / 150.0
    probed_loci = rng.random(n_genes) < frac
    probed_ex = (kinds == 2) & (locus >= 0) & probed_loci[np.maximum(locus, 0)]
    mult = np.where(probed_ex, fold, 1.0)
    lam = rho0 * lens * mult
    k_true = rng.poisson(lam).astype(np.float64)
    rna_obs = rng.poisson(np.zeros(n)).astype(np.float64)
    sig = np.where(kinds == 2, BIT_EXON_POS, np.where(kinds == 1, BIT_INTRON_POS, 0)).astype(
        np.uint8
    )
    return sig, k_true, lens, k_true + rna_obs, np.zeros(n, dtype=np.float64), kinds, mult


def test_sparse_mixture_profile_does_not_drop_large_genome_capture():
    """On a human-scale 20,000-gene capture library (100× on 10% of genes, 3 gDNA frags/exon, seed 7),
    the sparse-mixture profile solver must not drop capture to weight 0 and must recover the captured
    exon gDNA share within 0.01 of truth."""
    sig, k_true, lens, obs, vg, kinds, mult = _make_large_capture_genome(
        n_genes=20_000, fold=100.0, frac=0.1, k_ex=3.0, seed=7
    )
    ref_id = np.zeros(sig.size, dtype=np.int32)
    z = np.zeros(0, dtype=np.float64)
    r, _ = fit_capture_reading(sig, k_true, lens, obs, vg, z, z, z, z, ref_id=ref_id, n_threads=4)
    ex_mass = k_true * (kinds == 2)
    eff = np.asarray(r.efficiency_region, dtype=np.float64)
    called = float(
        np.sum(ex_mass * (1.0 - 1.0 / np.maximum(eff, 1e-12)).clip(0)) / max(ex_mass.sum(), 1.0)
    )
    truth = float(np.sum(ex_mass * (1.0 - 1.0 / mult).clip(0)) / max(ex_mass.sum(), 1.0))
    assert r.weight > 0.99, (
        f"dropped capture: weight={r.weight}, s_ev={r.evidence_weight}, "
        f"called={called:.4f} vs truth={truth:.4f}"
    )
    assert abs(called - truth) < 0.01, f"called={called:.4f} vs truth={truth:.4f}"


def test_sparse_mixture_profile_grid_recovers_narrow_sparse_panel():
    """On a 20,000-gene narrow sparse capture library (20× on 2% of genes, 8 gDNA frags/exon, seed 7),
    the uniform contrast grid is required: atoms plus bounded refinement alone drop capture to weight 0,
    while scanning the uniform grid recovers the captured exon gDNA share within 0.01 of truth."""
    sig, k_true, lens, obs, vg, kinds, mult = _make_large_capture_genome(
        n_genes=20_000, fold=20.0, frac=0.02, k_ex=8.0, seed=7
    )
    ref_id = np.zeros(sig.size, dtype=np.int32)
    z = np.zeros(0, dtype=np.float64)
    r, _ = fit_capture_reading(sig, k_true, lens, obs, vg, z, z, z, z, ref_id=ref_id, n_threads=4)
    ex_mass = k_true * (kinds == 2)
    eff = np.asarray(r.efficiency_region, dtype=np.float64)
    called = float(
        np.sum(ex_mass * (1.0 - 1.0 / np.maximum(eff, 1e-12)).clip(0)) / max(ex_mass.sum(), 1.0)
    )
    truth = float(np.sum(ex_mass * (1.0 - 1.0 / mult).clip(0)) / max(ex_mass.sum(), 1.0))
    assert r.weight > 0.99, (
        f"dropped capture: weight={r.weight}, s_ev={r.evidence_weight}, "
        f"called={called:.4f} vs truth={truth:.4f}"
    )
    assert abs(called - truth) < 0.01, f"called={called:.4f} vs truth={truth:.4f}"


def test_fit_onesided_mix_attains_profile_global_maximum():
    """``_fit_onesided_mix`` must attain the 1-D profile global maximum on both sparse (2-param) and dense
    (1-param) conditional-Binomial instances, even when ``theta_cands`` omits the true interior contrast."""
    c_land = CONSTANTS.landscape
    n_grid = int(c_land.capture_profile_grid_points)
    newton_tol = float(c_land.npmle_negbin_newton_tol)
    em_tol = float(c_land.npmle_kkt_tolerance)

    def _locus_totals(n_genes: int, fold: float, frac: float, seed: int):
        _sig, k_true, lens, _obs, _vg, kinds, _mult = _make_large_capture_genome(
            n_genes=n_genes, fold=fold, frac=frac, k_ex=3.0, seed=seed
        )
        # 16 regions per locus (8 exons, 7 introns, 1 intergenic spacer).
        gid = np.repeat(np.arange(n_genes, dtype=np.int64), 16)
        ex = kinds == 2
        in_ = kinds == 1
        ke = np.bincount(gid[ex], weights=k_true[ex], minlength=n_genes)
        se = np.bincount(gid[ex], weights=lens[ex], minlength=n_genes)
        ki = np.bincount(gid[in_], weights=k_true[in_], minlength=n_genes)
        si = np.bincount(gid[in_], weights=lens[in_], minlength=n_genes)
        ok = (se > 0.0) & (si > 0.0) & ((ke + ki) > 0.0)
        return ke[ok], se[ok], ki[ok], si[ok]

    def _ref_profile_max(ke, se, ki, si, theta_max: float, ref_grid: np.ndarray) -> float:
        kt = ke + ki
        log_sr = np.log(se) - np.log(si)
        sp0 = np.logaddexp(0.0, log_sr)
        log_n = math.log(max(float(ke.size), 2.0))
        best = 0.0
        for th in ref_grid:
            lr = ke * th - kt * (np.logaddexp(0.0, log_sr + th) - sp0)
            best = max(best, float(lr.sum()) - 0.5 * log_n)
            pi_s, ll_s = CE._solve_pi_concave(lr, newton_tol)
            if pi_s > 0.0:
                pen = 0.5 * log_n if pi_s >= 1.0 else log_n
                best = max(best, ll_s - pen)
        return best

    # Sparse (π = 0.1, fold = 100×): adversarial theta_cands omits interior optimum ~log(100) = 4.605.
    ke, se, ki, si = _locus_totals(n_genes=2_000, fold=100.0, frac=0.1, seed=7)
    theta_max = 10.0
    adv_cands = np.array([0.05, theta_max], dtype=np.float64)
    dll_s, net_s = CE._fit_onesided_mix(
        ke, se, ki, si, adv_cands, theta_max, n_grid, newton_tol, em_tol
    )
    ref_grid_s = np.unique(np.r_[np.linspace(0.0, theta_max, 513)[1:], math.log(100.0)])
    ref_s = _ref_profile_max(ke, se, ki, si, theta_max, ref_grid_s)
    assert net_s > 0.0
    assert net_s >= ref_s - 1e-6, f"sparse solver suboptimal: {net_s:.6f} vs ref {ref_s:.6f}"
    assert abs(float(dll_s.sum()) - (net_s + math.log(ke.size))) < 1e-6

    # Coarse grid with wide theta_max (22.0): bounded Brent must still converge to the exact optimum
    # without overshooting to theta=0 (where undamped alternating Newton collapses to pi=0).
    _, net_coarse = CE._fit_onesided_mix(
        ke, se, ki, si, np.array([15.0, 22.0], dtype=np.float64), 22.0, 3, newton_tol, em_tol
    )
    assert net_coarse >= ref_s - 1e-6, (
        f"coarse-grid refinement suboptimal: {net_coarse:.6f} vs ref {ref_s:.6f}"
    )

    # Dense (π = 1.0, fold = 20×): verifies exact 1-param concave brentq optimum.
    ke_d, se_d, ki_d, si_d = _locus_totals(n_genes=500, fold=20.0, frac=1.0, seed=11)
    dll_d, net_d = CE._fit_onesided_mix(
        ke_d, se_d, ki_d, si_d, adv_cands, theta_max, n_grid, newton_tol, em_tol
    )
    ref_grid_d = np.unique(np.r_[np.linspace(0.0, theta_max, 513)[1:], math.log(20.0)])
    ref_d = _ref_profile_max(ke_d, se_d, ki_d, si_d, theta_max, ref_grid_d)
    assert net_d > 0.0
    assert net_d >= ref_d - 1e-6, f"dense solver suboptimal: {net_d:.6f} vs ref {ref_d:.6f}"
    assert abs(float(dll_d.sum()) - (net_d + 0.5 * math.log(ke_d.size))) < 1e-6


def test_density_unit_scale_invariance():
    """Rescaling all supports ``S -> S / c`` scales ``anchor`` by ``c`` and leaves every dimensionless output
    unchanged."""
    rng = np.random.default_rng(9)
    S = np.r_[rng.uniform(200.0, 2000.0, 200), rng.uniform(200.0, 2000.0, 100)]
    k = np.r_[rng.poisson(0.005 * S[:200]), rng.poisson(0.5 * S[200:])].astype(np.float64)
    c = 37.0
    a, _ = _fit_simple(k, S, k_b=k[:30], S_b=S[:30])
    b, _ = _fit_simple(k, S / c, k_b=k[:30], S_b=S[:30] / c)
    np.testing.assert_allclose(b.efficiency_region, a.efficiency_region, rtol=1e-7)
    np.testing.assert_allclose(b.efficiency_boundary, a.efficiency_boundary, rtol=1e-7)
    assert b.saturation == pytest.approx(a.saturation, rel=1e-7)
    assert b.weight == pytest.approx(a.weight, rel=1e-7)
    assert b.anchor == pytest.approx(c * a.anchor, rel=1e-7)


def test_grid_quantization_sensitivity_260_vs_520(monkeypatch):
    """Doubling ``CONSTANTS.landscape.grid_points`` from 260 to 520 moves efficiencies by well under 1 %."""
    from _constants import replaced

    rng = np.random.default_rng(42)
    S = np.r_[
        rng.uniform(200.0, 10_000.0, 800),
        rng.uniform(150.0, 2_000.0, 200),
        rng.uniform(150.0, 1_500.0, 200),
    ]
    rates = np.r_[np.full(800, 1e-3), np.full(200, 0.03), np.full(200, 0.4)]
    k = rng.poisson(rates * S).astype(np.float64)

    r_260, _ = _fit_simple(k, S)
    monkeypatch.setattr(LS, "CONSTANTS", replaced(CONSTANTS, "landscape.grid_points", 520))
    r_520, _ = _fit_simple(k, S)

    rel_diff = np.abs(r_520.efficiency_region - r_260.efficiency_region) / r_260.efficiency_region
    assert float(np.quantile(rel_diff, 0.99)) < 0.01
    assert float(np.max(rel_diff)) < 0.03


def test_tile_height_and_thread_count_bit_identity_against_dense_reference(monkeypatch):
    """``_eval_bayes_log_delta`` matches the untiled dense specification and is bit-identical across tile heights
    and thread counts."""
    rng = np.random.default_rng(12)
    rho_a = np.geomspace(1e-5, 2.0, 260)
    p_a = np.full(260, 1e-4, dtype=np.float64)
    p_a[60] += 0.75
    p_a[200] += 0.25
    p_a /= p_a.sum()
    log_a = float(np.dot(p_a, np.log(rho_a)))

    # Mix S==0, repeated dominant S_max at k==0, varied S at k==0, and positive k rows
    n = 1200
    S = rng.uniform(1.0, 1e4, n)
    S[:50] = 0.0
    S[50:400] = 1e4  # dominant max S for k==0 peel
    k = np.floor(np.exp(rng.uniform(np.log(1e-5), np.log(2.0), n)) * S)
    k[50:600] = 0.0

    ref = _dense_log_delta(rho_a, p_a, log_a, k, S)
    base = CE._eval_bayes_log_delta(rho_a, p_a, log_a, k, S, n_threads=1)
    np.testing.assert_allclose(base, ref, rtol=1e-12, atol=1e-12)

    for rows in (1, 7, 333, n):
        monkeypatch.setattr(CE, "block_rows", lambda n_grid, cell_bytes, rows=rows: rows)
        got = CE._eval_bayes_log_delta(rho_a, p_a, log_a, k, S, n_threads=1)
        assert np.array_equal(got, base), f"tile height {rows} changed bits"

    monkeypatch.setattr(CE, "block_rows", lambda n_grid, cell_bytes: 17)
    for nt in (1, 2, 4, 0):
        got = CE._eval_bayes_log_delta(rho_a, p_a, log_a, k, S, n_threads=nt)
        assert np.array_equal(got, base), f"n_threads={nt} changed bits"

    # End-to-end thread bit-identity of fit_capture_reading
    S_e2e = np.r_[rng.uniform(200.0, 2000.0, 300), rng.uniform(200.0, 2000.0, 150)]
    k_e2e = np.r_[rng.poisson(0.005 * S_e2e[:300]), rng.poisson(0.5 * S_e2e[300:])].astype(
        np.float64
    )
    r1, _ = _fit_simple(k_e2e, S_e2e, k_b=k_e2e[:40], S_b=S_e2e[:40], n_threads=1)
    r4, _ = _fit_simple(k_e2e, S_e2e, k_b=k_e2e[:40], S_b=S_e2e[:40], n_threads=4)
    np.testing.assert_array_equal(r1.efficiency_region, r4.efficiency_region)
    np.testing.assert_array_equal(r1.efficiency_boundary, r4.efficiency_boundary)
    assert r1.saturation == r4.saturation and r1.weight == r4.weight and r1.anchor == r4.anchor


def test_sanitization_degenerate_inputs_and_shape_validation():
    """Non-finite/negative values, all-equal rates, empty arrays, and zero gDNA return finite flat readings;
    shape/ndim mismatches raise ``ValueError``."""
    r_bad, ls_bad = _fit_simple(
        [np.nan, -5.0, np.inf, 10.0, 10.0, 10.0],
        [100.0, 100.0, 100.0, 100.0, 100.0, 0.0],
        k_b=[np.nan, -1.0],
        S_b=[10.0, np.inf],
    )
    assert ls_bad is None
    assert r_bad.weight == 0.0 and r_bad.saturation == 1.0
    np.testing.assert_array_equal(r_bad.efficiency_region, 1.0)
    np.testing.assert_array_equal(r_bad.efficiency_boundary, 1.0)

    r_empty, ls_empty = _fit_simple([], [], sig=np.zeros(0, dtype=np.uint8))
    assert ls_empty is None and r_empty.weight == 0.0 and r_empty.efficiency_region.size == 0

    r_zero, ls_zero = _fit_simple(np.zeros(50), np.full(50, 1000.0))
    assert ls_zero is None and r_zero.weight == 0.0 and r_zero.saturation == 1.0

    with pytest.raises(ValueError, match="fit_capture_reading"):
        fit_capture_reading(
            np.zeros(3, dtype=np.uint8),
            np.zeros(2),
            np.ones(3),
            np.zeros(3),
            np.zeros(3),
            np.zeros(0),
            np.zeros(0),
            np.zeros(0),
            np.zeros(0),
        )


# --- calibrate wiring: refit=0 skip, intergenic-free active capture, diagnostics & logging ------------------


def test_calibrate_publishes_exactly_one_and_no_bulk_without_a_landscape(caplog):
    """A solve with ``calib_refit_iters=0`` fits no landscape, so the result publishes ``gdna_bulk_density=None``,
    flat capture fields (weight=0, saturation=1, efficiencies=1), a logged reason, and conserved boundary lengths."""
    from _synthetic import make_strand_models, make_synthetic_payload, make_synthetic_sj

    from rigel.calibration import calibrate
    from rigel.calibration.effective_length import conserved_cut_shares
    from rigel.calibration.region_arrays import boundary_region_indices
    from rigel.config import CalibrationConfig

    payload, ra = make_synthetic_payload()
    pmf = np.zeros(251)
    pmf[150:251] = 1.0 / 101.0
    with caplog.at_level(logging.INFO, logger="rigel.calibration.calibrate"):
        res = calibrate(
            payload=payload,
            region_arrays=ra,
            strand_model=make_strand_models(0.95, 40),
            gdna_fl_pmf=pmf,
            rna_fl_pmf=spike_pmf(),
            config=CalibrationConfig(calib_refit_iters=0),
            sj=make_synthetic_sj(),
            boundary_flags=np.zeros(int(payload.n_boundaries), np.uint16),
        )
    assert res.gdna_bulk_density is None
    assert res.gdna_capture_weight == 0.0
    assert res.gdna_capture_saturation == 1.0
    np.testing.assert_array_equal(res.gdna_capture_efficiency_region, 1.0)
    np.testing.assert_array_equal(res.gdna_capture_efficiency_boundary, 1.0)
    assert "no gDNA landscape fitted" in caplog.text

    lo, hi = boundary_region_indices(np.asarray(ra.ref_id))
    length = np.asarray(ra.end, dtype=np.float64) - np.asarray(ra.start, dtype=np.float64)
    left, right = conserved_cut_shares(
        pmf, length[lo], length[hi], UNBOUNDED_REACH, UNBOUNDED_REACH
    )
    assert lo.size > 0
    np.testing.assert_array_equal(res.gdna_boundary_conserved_len, left + right)
    assert np.all(res.gdna_boundary_conserved_len < res.gdna_boundary_eff_len - 1.0)


def test_calibrate_publishes_active_capture_on_intergenic_free_reference(caplog):
    """A reference with zero intergenic regions publishes ``gdna_bulk_density=None`` while still fitting and
    publishing active capture enrichment in uncaptured-baseline units and populating
    ``CalibrationDiagnostics.capture_reading``."""
    import pandas as pd
    from _synthetic import make_strand_models

    from rigel.calibration import calibrate
    from rigel.calibration.diagnostics import CalibrationDiagnostics
    from rigel.calibration.region_arrays import RegionArrays
    from rigel.calibration.splice_graph import SpliceJunctionGeometry
    from rigel.config import CalibrationConfig
    from rigel.scan_payload import (
        N_FRAGMENT_POOLS,
        AccumulatorPayload,
        DeferredFragments,
        GapCensus,
        ScanQC,
    )

    n_reg = 40
    n_bnd = n_reg - 1
    reg_len = 2000
    sigs = np.array(
        [BIT_INTRON_POS if i % 2 == 0 else BIT_EXON_POS for i in range(n_reg)], dtype=np.uint8
    )
    g_cnt = np.where(sigs == BIT_EXON_POS, 200.0, 2.0)
    rna_cnt = np.where(sigs == BIT_EXON_POS, 400.0, 0.0)
    c_pos = np.round(0.5 * g_cnt + 0.99 * rna_cnt).astype(np.uint32)
    c_neg = np.round(0.5 * g_cnt + 0.01 * rna_cnt).astype(np.uint32)
    contained = np.column_stack([c_pos, c_neg])

    bounds = np.arange(0, (n_reg + 1) * reg_len, reg_len, dtype=np.int64)
    payload = AccumulatorPayload(
        region_bounds=bounds,
        ref_region_bound_offsets=np.array([0, n_reg + 1], dtype=np.int64),
        ref_region_offsets=np.array([0, n_reg], dtype=np.int64),
        ref_boundary_offsets=np.array([0, n_bnd], dtype=np.int64),
        ref_sj_offsets=np.array([0, 0], dtype=np.int64),
        region_contained_count=contained,
        region_start_count=contained.copy(),
        boundary_unspliced_count=np.zeros((n_bnd, 2), dtype=np.uint32),
        boundary_unspliced_inv_length_sum=np.zeros(n_bnd, dtype=np.float64),
        boundary_unspliced_mass=np.zeros(n_bnd, dtype=np.float64),
        boundary_spliced_count=np.zeros((n_bnd, 2), dtype=np.uint32),
        boundary_spliced_mass=np.zeros(n_bnd, dtype=np.float64),
        sj_count=np.zeros((0, 2), dtype=np.uint32),
        sj_inv_length_sum=np.zeros(0, dtype=np.float64),
        sj_mass=np.zeros((0, 2), dtype=np.float64),
        pool_lengths=np.zeros((N_FRAGMENT_POOLS, 201), dtype=np.int64),
        deposited_lengths=np.zeros(201, dtype=np.uint32),
        deferred=DeferredFragments.empty(),
        gap_resolution=GapCensus.zeros(),
        qc=ScanQC(
            deposited=int(contained.sum()),
            dropped_too_long=0,
            dropped_empty=0,
            dropped_strand_undefined=0,
            deferred_undetermined_gap=0,
            deferred_multiple_placements=0,
        ),
        max_length=200,
        n_refs=1,
        mismatches=0,
        aligned_bases=0,
    )
    region_df = pd.DataFrame(
        {
            "region_id": np.arange(n_reg, dtype=np.int64),
            "ref_name": pd.array(["chr1"] * n_reg, dtype="string"),
            "start": bounds[:-1],
            "end": bounds[1:],
            "length": np.full(n_reg, reg_len, dtype=np.int64),
            "signature": sigs,
        }
    )
    ra = RegionArrays.from_frame(region_df, {"chr1": 0})
    empty_sj = SpliceJunctionGeometry(
        src_region=np.zeros(0, dtype=np.int64),
        dst_region=np.zeros(0, dtype=np.int64),
        strand=np.zeros(0, dtype=np.int8),
        reach_lo=np.zeros(0, dtype=np.float64),
        reach_hi=np.zeros(0, dtype=np.float64),
    )
    pmf = np.zeros(251)
    pmf[150:251] = 1.0 / 101.0
    diag = CalibrationDiagnostics()
    with caplog.at_level(logging.INFO, logger="rigel.calibration.calibrate"):
        res = calibrate(
            payload=payload,
            region_arrays=ra,
            strand_model=make_strand_models(0.99, 200),
            gdna_fl_pmf=pmf,
            rna_fl_pmf=spike_pmf(),
            config=CalibrationConfig(calib_refit_iters=2),
            sj=empty_sj,
            boundary_flags=np.zeros(n_bnd, np.uint16),
            diagnostics=diag,
        )
    assert res.gdna_bulk_density is None
    assert res.gdna_capture_weight > 0.8
    assert res.gdna_capture_saturation > 20.0
    assert diag.capture_reading is not None and diag.capture_npmle is not None
    assert diag.capture_reading.weight == res.gdna_capture_weight
    assert "no intergenic bulk" in caplog.text
