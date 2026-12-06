"""``capture_efficiency``: intergenic-free geometric-anchor Poisson-mixture capture reader.

Tests pin the reader's first-principles guarantees:
- Fisher source-uncertainty attenuation (training) and excess-variance readout guard (``v > capture_readout_var_threshold``).
- Exact Bayes geometric readout in canonical ``A_geom = exp(E[log ρ])`` coordinates with one-pseudo-region uniform
  grid regularization (eliminating inter-atom gap snapping) and boundary-only upper-tail extension.
- 2-factor shrinkage weight ``w = s_ev · w_vis``: suppresses homogeneous / Gamma / Lognormal WGS dispersion,
  zero-gDNA aligner spikes, and trace-gDNA Poisson lotteries while preserving sparse panels, captured majorities,
  multi-tier / continuous gradients, and high-depth monotonicity.
- Strict invariances: exact intergenic independence, exact held-out boundary invariance, density-unit scale invariance,
  grid-resolution stability, tile-height and thread-count bit-identity, and NaN/Inf/degenerate input safety.
- ``calibrate`` wiring: ``calib_refit_iters=0`` skip, intergenic-free active capture, and diagnostics/logging.
"""

from __future__ import annotations

import logging
import math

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
        sig, k_r, S_r, obs_r, var_r, k_b, S_b, obs_b, var_b, n_threads=n_threads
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


# --- effective_counts: Fisher attenuation & readout excess-variance guard -----------------------------------


def test_effective_counts_training_and_readout_guard():
    """Fisher attenuation preserves empirical rate ``k/S``, keeps zero-count anchors untouched, zeros ``var_g=inf``,
    and the readout threshold leaves normal exons (``var_g <= 9``) bit-identical while neutralising ``var_g=55``."""
    k = np.array([0.0, 10.0, 500.0, 20.0, np.nan, -3.0])
    S = np.array([1000.0, 1000.0, 1000.0, 1000.0, 1000.0, 1000.0])
    obs = np.array([0.0, 100.0, 1000.0, 50.0, 10.0, 10.0])
    vg = np.array([np.inf, 2.0, 55.0, np.inf, 0.0, 0.0])

    # Training mode (var_threshold=0): exact Fisher scaling
    kt, St = effective_counts(k, S, obs, vg, var_threshold=0.0)
    assert kt[0] == 0.0 and St[0] == 1000.0  # obs==0 anchor keeps full exposure even with var_g=inf
    assert kt[1] == pytest.approx(10.0 / (1.0 + 10.0 * 2.0))
    assert kt[1] / St[1] == pytest.approx(10.0 / 1000.0)
    assert kt[3] == 0.0 and St[3] == 0.0  # obs>0 & var_g=inf -> zeroed
    assert kt[4] == 0.0 and St[4] == 0.0 and kt[5] == 0.0 and St[5] == 0.0

    # Readout guard (var_threshold=9.0): normal var_g=2 untouched; var_g=55 heavily attenuated
    thresh = CONSTANTS.landscape.capture_readout_var_threshold
    kr, Sr = effective_counts(k, S, obs, vg, var_threshold=thresh)
    assert kr[0] == 0.0 and Sr[0] == 1000.0
    assert kr[1] == 10.0 and Sr[1] == 1000.0
    assert kr[2] == pytest.approx(500.0 / (1.0 + 500.0 * (55.0 - thresh)))
    assert kr[2] < 0.05 and Sr[2] < 0.1
    assert kr[3] == 0.0 and Sr[3] == 0.0


# --- Core model readout, interior floor, and boundary-only upper tail ---------------------------------------


def test_bimodal_capture_readout_baseline_saturation_and_unsupported_neutrality():
    """On a 100× bimodal exome-capture library, captured and uncaptured regions recover ~100× contrast,
    ``saturation / baseline`` tracks ~100×, unsupported/unidentifiable slots read exact 1.0, and a well-measured
    unprobed zero-count exon sits near the uncaptured baseline."""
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
    assert r.baseline < 1.0 < r.saturation
    assert 60.0 < r.saturation / r.baseline < 160.0

    c = r.efficiency_region
    med_in = float(np.median(c[:n_in]))
    med_ex = float(np.median(c[n_in : n_in + n_ex]))
    assert 70.0 < med_ex / med_in < 140.0
    assert r.baseline == pytest.approx(med_in, rel=0.25)

    # S=0 and var_g=inf read exact 1.0 and are marked unresolved; k=0 on S=1000 sits near baseline
    assert c[-3] == 1.0 and not r.resolved_region[-3]
    assert c[-2] == 1.0 and not r.resolved_region[-2]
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


def test_boundary_upper_tail_extension_tracks_hot_boundary_with_zero_exon_leakage():
    """A boundary whose empirical rate exceeds every training region extends the boundary-only prior cleanly while
    leaving every region efficiency bit-identical."""
    k_r = np.r_[np.full(100, 10.0), np.full(100, 500.0)]
    S_r = np.full(200, 1000.0)
    r0, _ = _fit_simple(k_r, S_r, k_b=[0.0], S_b=[100.0])
    r1, _ = _fit_simple(
        k_r, S_r, k_b=[500.0], S_b=[100.0]
    )  # 500× low rate (10× above training max!)

    np.testing.assert_array_equal(r0.efficiency_region, r1.efficiency_region)
    assert r0.baseline == r1.baseline and r0.saturation == r1.saturation
    assert r1.efficiency_boundary[0] / r1.efficiency_region[0] > 200.0


def test_unsupported_continuity_as_S_approaches_zero():
    """As ``S -> 0+``, region efficiency approaches the exact ``S == 0`` value (1.0) continuously."""
    k_r = np.r_[np.full(100, 10.0), np.full(100, 1000.0), 0.0, 0.0]
    S_r = np.r_[np.full(200, 1000.0), 0.0, 1e-12]
    r, _ = _fit_simple(k_r, S_r)
    assert r.efficiency_region[-2] == 1.0
    assert abs(r.efficiency_region[-1] - r.efficiency_region[-2]) < 1e-8


# --- 3-Spectrum & Anti-Overfitting Gates --------------------------------------------------------------------


def test_uncaptured_homogeneous_gamma_and_lognormal_wgs_are_suppressed():
    """Homogeneous Poisson, ``Gamma(1.6)`` / ``Gamma(0.5)`` WGS, and human-scale ``Lognormal(σ=0.5, N=5000)``
    unimodal dispersion are all damped near flat ``1.0`` by the Huberized NB null."""
    rng = np.random.default_rng(71)

    # 1. Homogeneous Poisson + empty contig
    n = 1000
    S = rng.uniform(500.0, 5000.0, n)
    k = rng.poisson(0.01 * S).astype(np.float64)
    r_hom, _ = _fit_simple(k, S)
    assert r_hom.weight < 0.02

    # 2. Heavy-tailed Gamma(0.5) WGS
    S2 = rng.uniform(500.0, 5000.0, 2000)
    k2 = rng.poisson(S2 * rng.gamma(0.5, 0.02 / 0.5, 2000)).astype(np.float64)
    r_gam, _ = _fit_simple(k2, S2)
    assert r_gam.weight < 0.05

    # 3. Unimodal Lognormal(σ=0.5) GC-bias WGS at N=5000
    S3 = rng.uniform(200.0, 2000.0, 5000)
    k3 = rng.poisson(S3 * 0.05 * np.exp(rng.normal(0.0, 0.5, 5000))).astype(np.float64)
    r_ln, _ = _fit_simple(k3, S3)
    assert r_ln.weight < 0.08
    assert float(np.quantile(r_ln.efficiency_region, 0.95)) < 1.15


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
    assert all(9.0 < x < 10.2 for x in ratios), ratios
    assert ratios[-1] >= ratios[0] - 1e-6


@pytest.mark.parametrize("cap_frac", [0.80, 0.95, 0.99])
def test_captured_majority_preserves_contrast_and_baseline(cap_frac: float):
    """Even when 80–99 % of genic regions are captured at 100×, contrast stays ~100× and ``baseline`` tracks
    the uncaptured minority rather than drifting into the captured mode."""
    n = 1000
    n_hi = int(round(n * cap_frac))
    n_lo = n - n_hi
    k_r = np.r_[np.full(n_lo, 10.0), np.full(n_hi, 1000.0)]
    S_r = np.full(n, 1000.0)
    r, _ = _fit_simple(k_r, S_r)
    c = r.efficiency_region
    assert r.weight > 0.98
    assert 95.0 < c[-1] / c[0] < 102.0
    assert r.baseline / c[0] == pytest.approx(1.0, rel=0.05)


def test_sparse_panel_vs_zero_gdna_aligner_spikes():
    """Two libraries with identical gDNA ``(k, S)`` — a 0.5 % targeted panel whose RNA is also captured 1000×
    versus a 0 %-gDNA library with 0.5 % aligner spikes on uniform RNA — are cleanly separated by ``w_vis``."""
    n = 4000
    is_hot = np.zeros(n, dtype=bool)
    is_hot[:20] = True
    S_r = np.full(n, 1000.0)
    k_r = np.where(is_hot, 20.0, 0.02)

    # Sparse clinical capture panel: RNA concentrates on the 0.5 % captured targets
    rna_panel = np.where(is_hot, 20_000.0, 20.0)
    r_panel, _ = _fit_simple(k_r, S_r, obs_r=k_r + rna_panel)
    assert r_panel.evidence_weight > 0.90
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


def test_finite_high_var_gdna_spike_is_neutralised_at_readout():
    """A finite unidentifiable lattice spike (``var_g = 55``, ``k = 500``) is attenuated back near 1.0 while
    genuine captured exons retain full contrast."""
    k_r = np.r_[np.full(200, 10.0), np.full(100, 1000.0), 500.0]
    S_r = np.full(301, 1000.0)
    obs_r = k_r * 2.0
    var_r = np.r_[np.zeros(300), 55.0]
    r, _ = _fit_simple(k_r, S_r, obs_r=obs_r, var_r=var_r)
    c = r.efficiency_region
    assert c[200] / c[0] > 70.0
    assert 0.8 < c[-1] < 1.3


def test_multi_tier_and_continuous_graded_capture_track_true_levels():
    """Three discrete probe tiers (1× / 10× / 200×) and a continuous log-uniform gradient (1×..100×) are both
    recovered faithfully without forcing bimodality."""
    k_3 = np.r_[np.full(200, 5.0), np.full(100, 50.0), np.full(100, 1000.0)]
    S_3 = np.full(400, 1000.0)
    r3, _ = _fit_simple(k_3, S_3)
    c3 = r3.efficiency_region
    assert 8.5 < c3[200] / c3[0] < 11.5
    assert 170.0 < c3[300] / c3[0] < 220.0

    rng = np.random.default_rng(29)
    true_mult = np.exp(rng.uniform(0.0, math.log(100.0), 600))
    S_c = np.full(600, 2000.0)
    k_c = rng.poisson(0.01 * true_mult * S_c).astype(np.float64)
    rc, _ = _fit_simple(k_c, S_c)
    corr = float(np.corrcoef(np.log(true_mult), np.log(rc.efficiency_region))[0, 1])
    assert corr > 0.96


# --- Strict Invariances & Numerical Safety ------------------------------------------------------------------


def test_exact_intergenic_independence():
    """Intergenic counts (0, 1, 2, 61, or 1000× RNA) change genic efficiencies, baseline, and saturation by 0 bits."""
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
        assert r.baseline == base.baseline
        assert r.saturation == base.saturation
        assert r.weight == base.weight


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
    assert b.baseline == pytest.approx(a.baseline, rel=1e-7)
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
    assert r1.baseline == r4.baseline and r1.saturation == r4.saturation and r1.weight == r4.weight


def test_sanitization_degenerate_inputs_and_shape_validation():
    """Non-finite/negative values, all-equal rates, empty arrays, and zero gDNA return finite flat readings;
    shape/ndim mismatches raise ``ValueError``."""
    # NaN / Inf / negative + all equal valid rates
    r_bad, ls_bad = _fit_simple(
        [np.nan, -5.0, np.inf, 10.0, 10.0, 10.0],
        [100.0, 100.0, 100.0, 100.0, 100.0, 0.0],
        k_b=[np.nan, -1.0],
        S_b=[10.0, np.inf],
    )
    assert ls_bad is None
    assert r_bad.weight == 0.0 and r_bad.baseline == 1.0 and r_bad.saturation == 1.0
    np.testing.assert_array_equal(r_bad.efficiency_region, 1.0)
    np.testing.assert_array_equal(r_bad.efficiency_boundary, 1.0)

    # Empty library
    r_empty, ls_empty = _fit_simple([], [], sig=np.zeros(0, dtype=np.uint8))
    assert ls_empty is None and r_empty.weight == 0.0 and r_empty.efficiency_region.size == 0

    # Zero gDNA
    r_zero, ls_zero = _fit_simple(np.zeros(50), np.full(50, 1000.0))
    assert ls_zero is None and r_zero.weight == 0.0 and r_zero.baseline == 1.0

    # Misshapen inputs raise ValueError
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
    flat capture fields (weight=0, baseline=1, saturation=1, efficiencies=1), a logged reason, and conserved
    boundary lengths."""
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
    assert res.gdna_capture_baseline == 1.0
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
    publishing active genic capture enrichment and populating ``CalibrationDiagnostics.capture_reading``."""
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
    # Introns at low gDNA (2 fragments / 2 kb), exons captured ~100× (200 gDNA fragments / 2 kb) + RNA
    g_cnt = np.where(sigs == BIT_EXON_POS, 200.0, 2.0)
    rna_cnt = np.where(sigs == BIT_EXON_POS, 400.0, 0.0)
    # Stranded ss=0.99: sense on strand 0, antisense on strand 1; gDNA split 50/50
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
    assert res.gdna_capture_saturation / res.gdna_capture_baseline > 20.0
    assert diag.capture_reading is not None and diag.capture_npmle is not None
    assert diag.capture_reading.weight == res.gdna_capture_weight
    assert "no intergenic bulk" in caplog.text
