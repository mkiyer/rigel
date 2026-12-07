"""Per-object capture efficiency via a Poisson-mixture NPMLE in canonical uncaptured-baseline units.

gDNA is one physical template before capture, so an object's deconvolved gDNA density after capture measures its
relative capture efficiency directly. Efficiencies and saturation are published in canonical uncaptured-baseline units
(where uncaptured background sits at ``1.0`` and captured targets sit at their fold enrichment):

- **Strict genic-only region training population**: only live genic regions (exons and introns) train the population
  prior and library evidence, preserving exact intergenic independence. Deconvolved counts ``(k, S)`` are attenuated
  for deconvolution source uncertainty ``var_g = Var(log f_g)`` via Fisher total-variance scaling
  ``r = 1 / (1 + max(k, 1) · var_g)`` whenever ``obs > 0`` (zero-count anchors with ``obs == 0`` keep ``r = 1``;
  unidentifiable ``var_g = inf`` slots map to ``(0, 0)``).
- **Population prior**: the continuously refined Poisson-mixture NPMLE (``landscape.fit_npmle_landscape``) mixed with
  one pseudo-region of uniform mass (``ε = 1 / (W_train + 1)``) across the NPMLE support hull
  ``[rho_atoms[0], rho_atoms[-1]]`` so intermediate capture levels never snap across sparse inter-atom gaps while
  readout stays bounded inside the fitted support.
- **Library-level shrinkage weight** ``w = s_ev · w_vis`` in ``[0, 1]``:
  - ``s_ev`` tests whether exons exceed their own locus's introns beyond symmetric copy-number or dispersion variation.
    Contiguous genic runs per reference form paired loci (splitting packed single-run references at ``EXON -> INTRON``
    transitions). Conditioning on each locus total eliminates arbitrary locus copy number algebraically. Each region
    is evaluated at its exact null expected count ``μ_0 = S_rd · ρ_g`` (eliminating size-biased attenuation and
    copy-number selection bias), weighted by Wiener-SD RNA purity ``μ_0 / (μ_0 + rna · sqrt(var_g / (located_var +
    var_g)))``, and scaled by the exact locus-level quasi-Binomial dispersion ``φ_g`` preserving ``p_0 = S_e / (S_e +
    S_i)``. A 1-sided dense vs sparse conditional-Binomial BIC fit is contrasted against its exact exon/intron mirror
    (cancelling symmetric sub-gene variation), bounded per locus via ``u_g = tanh((Δℓ_g^+ − Δℓ_g^−) / 2)``, and scored
    with a Satterthwaite Student-t BIC log Bayes factor mapped by ``s_ev = 1 - exp(-max(log_bf, 0))``. When fewer than
    two paired loci exist (intronless references), ``s_ev`` falls back cleanly to the Satterthwaite Student-t Vuong-BIC
    test against the unconstrained Gamma-Poisson null.
  - ``w_vis`` is the exact Erlang-2 non-singleton replication probability ``1 - (1 + k_geom) exp(-k_geom)`` evaluated
    at the genic unspliced-mass-weighted shifted geometric mean gDNA count
    ``k_geom = exp(E_m[log(1 + k_rd)]) - 1``, standing down smoothly at trace gDNA where per-exon Poisson lotteries
    dominate while reaching ``1.0`` once captured exons accumulate multi-fragment support.
- **Readout**: regions read from the strictly region-only prior (preserving exact held-out boundary invariance for all
  region efficiencies and library scalars); boundaries read from an exposure-balanced joint region-plus-boundary NPMLE
  anchored to the same region geometric mean ``A_geom``. Readout uses raw finite-variance counts above
  ``opportunity_floor``. Unsupported regions (``~resolved_region``) and unsupported boundaries
  (``S_rd_b <= opportunity_floor``) publish exact canonical neutral ``1.0`` regardless of the baseline shift.
- **Uncaptured-baseline coordinates**: ``log_bg_delta`` is the exposure-weighted median posterior log-contrast over
  live introns (falling back to the exposure-weighted arithmetic mean below ``A_geom`` on intronless references).
  Supported efficiencies publish as ``exp(w · (d - log_bg_delta))`` and saturation as
  ``max(1, exp(w · max(log_sat_delta - log_bg_delta, 0)))``.

Layer 5. Gate: ``tests/calibration/test_capture_efficiency.py``.
"""

from __future__ import annotations

import math
import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import expit

from ..config import CONSTANTS
from .landscape import NpmleLandscape, fit_npmle_landscape, negbin_profile_ll_rows
from .signature import RegionType, coarse_type_array
from .simplex_logodds import block_rows

__all__ = ["CaptureReading", "effective_counts", "fit_capture_reading"]

_TINY = float(np.finfo(np.float64).tiny)
_GRID_STEP_SLACK = math.sqrt(float(np.finfo(np.float64).eps))


@dataclass(frozen=True, slots=True)
class CaptureReading:
    """The capture reader's output for one library in canonical uncaptured-baseline units (baseline == 1.0)."""

    #: float64[n_regions] — each region's relative capture efficiency from its contained count.
    efficiency_region: np.ndarray
    #: float64[n_boundaries] — each boundary's relative capture efficiency from its crossing count.
    efficiency_boundary: np.ndarray
    #: bool[n_regions] — regions whose readout support exceeds ``opportunity_floor``.
    resolved_region: np.ndarray
    #: Excess-DNA-weighted captured saturation enrichment in uncaptured-baseline units (``>= 1.0``; ``1.0`` when flat).
    saturation: float
    #: Combined library shrinkage weight ``evidence_weight * visibility_weight`` in ``[0, 1]``.
    weight: float
    #: Effective uncaptured baseline rate ``A_geom · exp(w · log_bg_delta)`` in fragments/bp (``0.0`` when flat).
    anchor: float
    #: Library-level capture evidence weight ``s_ev`` in ``[0, 1]``.
    evidence_weight: float
    #: Genic unspliced-mass-weighted non-singleton gDNA visibility ``w_vis`` in ``[0, 1]``.
    visibility_weight: float
    #: BIC-adjusted net log-likelihood evidence (within-locus exon-vs-intron asymmetry, or NB fallback).
    robust_llr: float
    #: Effective informative training region count ``N_info = Σ w_u (1 - exp(-e_u · A_pool))`` (``>= 0``).
    effective_info_regions: float


def effective_counts(
    count: np.ndarray,
    eff: np.ndarray,
    obs: np.ndarray,
    var_gdna: np.ndarray,
    *,
    attenuate: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Return supported ``(count, eff)`` pairs, optionally attenuated by deconvolution variance ``var_gdna``.

    A genuinely empty observation (``obs == 0`` and ``count == 0``) with exposure above ``opportunity_floor``
    measures zero regardless of ``var_gdna``. A positive observation (``obs > 0``, finite) requires finite
    non-negative ``var_gdna``. Any invalid, inconsistent, non-finite, negative, or sub-floor entry (before or
    after attenuation) maps to ``(0, 0)``:

    - ``attenuate=True`` (training): scales both ``count`` and ``eff`` by ``r = 1 / (1 + max(count, 1) * var_gdna)``,
      preserving the empirical rate ``count / eff`` wherever ``eff * r > opportunity_floor``.
    - ``attenuate=False`` (readout): keeps raw ``(count, eff)`` for all valid finite-variance slots above
      ``opportunity_floor``.
    """
    opp_floor = float(CONSTANTS.calibration.opportunity_floor)
    k = np.asarray(count, dtype=np.float64)
    S = np.asarray(eff, dtype=np.float64)
    m = np.asarray(obs, dtype=np.float64)
    vg = np.asarray(var_gdna, dtype=np.float64)
    empty = (m == 0.0) & (k == 0.0)
    identified = (m > 0.0) & np.isfinite(m) & np.isfinite(vg) & (vg >= 0.0)
    ok = np.isfinite(k) & (k >= 0.0) & np.isfinite(S) & (S > opp_floor)
    live = ok & (empty | identified)
    k_safe = np.where(live, k, 0.0)
    S_safe = np.where(live, S, 0.0)
    if not attenuate:
        return k_safe, S_safe
    v = np.where(live & identified, vg, 0.0)
    with np.errstate(over="ignore", under="ignore"):
        r = 1.0 / (1.0 + np.maximum(k_safe, 1.0) * v)
        S_scaled = S_safe * r
        k_scaled = k_safe * r
    supported = S_scaled > opp_floor
    return np.where(supported, k_scaled, 0.0), np.where(supported, S_scaled, 0.0)


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    """Exact weighted lower-median over finite entries with strictly positive weight."""
    m = np.isfinite(values) & np.isfinite(weights) & (weights > 0.0)
    if not np.any(m):
        return 0.0
    v = values[m]
    w = weights[m]
    order = np.argsort(v, kind="mergesort")
    v = v[order]
    w = w[order]
    cw = np.cumsum(w)
    idx = int(np.searchsorted(cw, 0.5 * cw[-1], side="left"))
    return float(v[min(idx, v.size - 1)])


def _mix_uniform_floor(
    rho_atoms: np.ndarray,
    p_atoms: np.ndarray,
    rho_grid: np.ndarray,
    w_train: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Mix one pseudo-region of uniform mass across the NPMLE support hull ``[rho_atoms[0], rho_atoms[-1]]``."""
    lo, hi = float(rho_atoms[0]), float(rho_atoms[-1])
    hull_grid = rho_grid[(rho_grid >= lo) & (rho_grid <= hi)]
    if hull_grid.size < 2:
        hull_grid = rho_atoms
    eps = 1.0 / (max(float(w_train), 1.0) + 1.0)
    rho_all = np.concatenate([rho_atoms, hull_grid])
    p_all = np.concatenate(
        [
            (1.0 - eps) * p_atoms,
            np.full(hull_grid.size, eps / float(hull_grid.size), dtype=np.float64),
        ]
    )
    order = np.argsort(rho_all, kind="mergesort")
    rho_sorted = rho_all[order]
    p_sorted = p_all[order]
    if rho_sorted.size > 1:
        change = np.empty(rho_sorted.size, dtype=bool)
        change[0] = True
        change[1:] = rho_sorted[1:] != rho_sorted[:-1]
        if not np.all(change):
            idx = np.flatnonzero(change)
            rho_sorted = rho_sorted[idx]
            p_sorted = np.add.reduceat(p_sorted, idx)
    p_sorted = p_sorted / float(p_sorted.sum())
    return rho_sorted, p_sorted


def _pair_genic_loci(
    ref_id: np.ndarray, coarse: np.ndarray, exon_val: int, intron_val: int
) -> np.ndarray:
    """Group contiguous genic runs on each reference into loci; for a packed single-run reference with
    no intergenic gaps, split at ``EXON -> INTRON`` transitions into alternating local units."""
    genic = (coarse == exon_val) | (coarse == intron_val)
    n = coarse.size
    if n == 0:
        return np.zeros(0, dtype=np.int64)
    starts = np.zeros(n, dtype=bool)
    starts[0] = genic[0]
    if n > 1:
        starts[1:] = genic[1:] & (~genic[:-1] | (ref_id[1:] != ref_id[:-1]))
    gid = np.where(genic, np.cumsum(starts, dtype=np.int64) - 1, -1)
    n_loci = int(gid.max()) + 1 if gid.max() >= 0 else 0
    if n_loci >= 2:
        return gid
    is_ex = coarse == exon_val
    is_in = coarse == intron_val
    p_starts = np.zeros(n, dtype=bool)
    p_starts[0] = genic[0]
    if n > 1:
        p_starts[1:] = genic[1:] & (
            ~genic[:-1] | (ref_id[1:] != ref_id[:-1]) | (is_in[1:] & is_ex[:-1])
        )
    return np.where(genic, np.cumsum(p_starts, dtype=np.int64) - 1, -1)


def _solve_pi_concave(lr: np.ndarray, tol: float) -> tuple[float, float]:
    """Exact global maximizer of concave ``f(π) = Σ log((1 - π) + π exp(lr_g))`` on ``[0, 1]``."""
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        if not np.any(lr > 0.0):
            return 0.0, 0.0
        fp0 = float(np.sum(np.expm1(lr)))
        if math.isfinite(fp0) and fp0 <= 0.0:
            return 0.0, 0.0
        fp1 = float(np.sum(-np.expm1(-lr)))
        if math.isfinite(fp1) and fp1 >= 0.0:
            return 1.0, float(lr.sum())

        def grad_t(t: float) -> float:
            return float(np.mean(expit(t + lr))) - float(expit(t))

        lo = -1.0
        while grad_t(lo) <= 0.0 and lo > -1e4:
            lo *= 2.0
        if grad_t(lo) <= 0.0:
            return 0.0, 0.0
        hi = 1.0
        while grad_t(hi) >= 0.0 and hi < 1e4:
            hi *= 2.0
        if grad_t(hi) >= 0.0:
            return 1.0, float(lr.sum())
        t_star = float(brentq(grad_t, lo, hi, xtol=tol, rtol=tol))
        pi_star = float(expit(t_star))
        log_1mp = -float(np.logaddexp(0.0, t_star))
        log_p = -float(np.logaddexp(0.0, -t_star))
        return pi_star, float(np.sum(np.logaddexp(log_1mp, log_p + lr)))


def _fit_onesided_mix(
    ke: np.ndarray,
    se: np.ndarray,
    ki: np.ndarray,
    si: np.ndarray,
    theta_cands: np.ndarray,
    theta_max: float,
    n_grid: int,
    newton_tol: float,
    em_tol: float,
) -> tuple[np.ndarray, float]:
    """One-sided conditional-Binomial BIC fit comparing dense (1-param) vs sparse mixture (2-param)."""
    n_p = ke.size
    kt = ke + ki
    log_sr = np.log(se) - np.log(si)
    with np.errstate(over="ignore", under="ignore"):
        sp0 = np.logaddexp(0.0, log_sr)
    log_n = math.log(max(float(n_p), 2.0))

    best_dll_g = np.zeros(n_p, dtype=np.float64)
    best_net = 0.0

    # 1-parameter dense model (π = 1, BIC = ½ log G): exact root of strictly decreasing g(θ) = Σ(ke - kt·expit(log_sr+θ))
    with np.errstate(over="ignore", under="ignore"):

        def _grad_dense(t: float) -> float:
            return float(np.sum(ke - kt * expit(log_sr + t)))

        g0 = _grad_dense(0.0)
        if math.isfinite(g0) and g0 > 0.0:
            g_hi = _grad_dense(theta_max)
            if math.isfinite(g_hi):
                th_d = (
                    theta_max
                    if g_hi >= 0.0
                    else float(
                        brentq(_grad_dense, 0.0, theta_max, xtol=newton_tol, rtol=newton_tol)
                    )
                )
                if th_d > 0.0:
                    dll_d = ke * th_d - kt * (np.logaddexp(0.0, log_sr + th_d) - sp0)
                    net_d = float(dll_d.sum()) - 0.5 * log_n
                    if net_d > best_net:
                        best_net, best_dll_g = net_d, dll_d

    # 2-parameter sparse mixture: 1-D profile likelihood ℓ(θ) = max_{π ∈ [0, 1]} Σ log((1-π) + π exp(lr_g(θ)))
    def _profile(th: float) -> tuple[float, float, np.ndarray]:
        lr = ke * th - kt * (np.logaddexp(0.0, log_sr + th) - sp0)
        pi_s, ll_s = _solve_pi_concave(lr, newton_tol)
        return pi_s, ll_s, lr

    grid = np.linspace(0.0, theta_max, n_grid + 1, dtype=np.float64)[1:]
    cands = np.unique(
        np.concatenate([theta_cands[(theta_cands > 0.0) & (theta_cands <= theta_max)], grid])
    )
    with np.errstate(over="ignore", under="ignore"):
        best_idx = -1
        best_ll = 0.0
        best_state: tuple[float, float, float, np.ndarray] | None = None
        for i, th in enumerate(cands):
            th_f = float(th)
            pi_s, ll_s, lr = _profile(th_f)
            if ll_s > best_ll:
                best_ll = ll_s
                best_idx = i
                best_state = (th_f, pi_s, ll_s, lr)

        if best_state is not None:
            # Exact sorted-neighbor bracket around the discrete profile argmax, then bounded Brent refinement.
            lo_b = 0.0 if best_idx == 0 else float(cands[best_idx - 1])
            hi_b = theta_max if best_idx + 1 >= cands.size else float(cands[best_idx + 1])
            if hi_b - lo_b > em_tol:
                res = minimize_scalar(
                    lambda t: -_profile(float(t))[1],
                    bounds=(lo_b, hi_b),
                    method="bounded",
                    options={"xatol": em_tol},
                )
                th_r = float(res.x)
                if 0.0 < th_r <= theta_max:
                    pi_r, ll_r, lr_r = _profile(th_r)
                    if ll_r > best_ll:
                        best_state = (th_r, pi_r, ll_r, lr_r)

            th_c, pi_c, _ll_c, lr_c = best_state
            if pi_c > 0.0 and th_c > 0.0:
                if pi_c >= 1.0:
                    dll_m = lr_c
                    pen = 0.5 * log_n
                else:
                    dll_m = np.logaddexp(math.log1p(-pi_c), math.log(pi_c) + lr_c)
                    pen = log_n
                net_m = float(dll_m.sum()) - pen
                if net_m > best_net:
                    best_net, best_dll_g = net_m, dll_m

    return best_dll_g, best_net


def _within_locus_exon_intron_evidence(
    ref_id: np.ndarray,
    coarse: np.ndarray,
    k_r: np.ndarray,
    k_rd_r: np.ndarray,
    S_rd_r: np.ndarray,
    obs_r: np.ndarray,
    vg_r: np.ndarray,
    rho_atoms: np.ndarray,
    *,
    exon_val: int,
    intron_val: int,
    opp_floor: float,
    located_var: float,
    n_grid: int,
    newton_tol: float,
    em_tol: float,
) -> tuple[float, float, int]:
    """Within-locus symmetric-mirror conditional-Binomial evidence that exons exceed their own introns.

    Returns ``(s_ev, net_asym, n_paired)`` where ``n_paired`` is the number of paired exon/intron loci.
    """
    vg_clean = np.where(
        (obs_r == 0.0) & (k_r == 0.0),
        0.0,
        np.where(np.isfinite(vg_r) & (vg_r >= 0.0), vg_r, np.inf),
    )
    rna_r = np.maximum(
        np.where(np.isfinite(obs_r), obs_r, 0.0) - np.where(np.isfinite(k_r), k_r, 0.0),
        0.0,
    )
    live = (S_rd_r > opp_floor) & np.isfinite(vg_clean)
    is_ex = live & (coarse == exon_val)
    is_in = live & (coarse == intron_val)
    gid = _pair_genic_loci(ref_id, coarse, exon_val, intron_val)
    n_loci = int(gid.max()) + 1 if gid.size and gid.max() >= 0 else 0
    if n_loci == 0 or not np.any(is_ex) or not np.any(is_in):
        return 0.0, 0.0, 0

    gen_live = is_ex | is_in
    Kg_raw = np.bincount(gid[gen_live], weights=k_rd_r[gen_live], minlength=n_loci)
    Sg_raw = np.bincount(gid[gen_live], weights=S_rd_r[gen_live], minlength=n_loci)
    rho_g = np.divide(
        Kg_raw, Sg_raw, out=np.zeros(n_loci, dtype=np.float64), where=Sg_raw > opp_floor
    )

    mu0 = np.zeros_like(S_rd_r)
    mu0[gen_live] = S_rd_r[gen_live] * rho_g[gid[gen_live]]

    vg_gl = np.where(gen_live, vg_clean, 0.0)
    wiener_sd = np.sqrt(vg_gl / (located_var + vg_gl))
    rna_eff = rna_r * wiener_sd
    w_pur = np.where(rna_eff > 0.0, mu0 / np.maximum(mu0 + rna_eff, _TINY), 1.0)

    kp = k_rd_r * w_pur
    Sp = S_rd_r * w_pur
    live_p = gen_live & (Sp > opp_floor)
    ex_p = live_p & (coarse == exon_val)
    in_p = live_p & (coarse == intron_val)
    if not np.any(ex_p) or not np.any(in_p):
        return 0.0, 0.0, 0

    ke_r = np.bincount(gid[ex_p], weights=kp[ex_p], minlength=n_loci)
    se_r = np.bincount(gid[ex_p], weights=Sp[ex_p], minlength=n_loci)
    ki_r = np.bincount(gid[in_p], weights=kp[in_p], minlength=n_loci)
    si_r = np.bincount(gid[in_p], weights=Sp[in_p], minlength=n_loci)

    # Exact locus-level quasi-Binomial dispersion matching Var_H0(X_g) while preserving p0 = se / (se + si).
    VE = np.bincount(
        gid[ex_p], weights=((w_pur[ex_p] * mu0[ex_p]) ** 2) * vg_clean[ex_p], minlength=n_loci
    )
    VI = np.bincount(
        gid[in_p], weights=((w_pur[in_p] * mu0[in_p]) ** 2) * vg_clean[in_p], minlength=n_loci
    )

    paired0 = (se_r > opp_floor) & (si_r > opp_floor) & ((ke_r + ki_r) > 0.0)
    kt0 = ke_r + ki_r
    st0 = se_r + si_r
    p00 = np.divide(se_r, st0, out=np.zeros(n_loci, dtype=np.float64), where=paired0)
    q00 = 1.0 - p00
    v_bin = kt0 * p00 * q00
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        phi = np.where(
            paired0 & (v_bin > _TINY), 1.0 + (q00 * q00 * VE + p00 * p00 * VI) / v_bin, 1.0
        )
    phi_ok = np.isfinite(phi) & (phi >= 1.0)
    ke_all = np.where(phi_ok, ke_r / np.where(phi_ok, phi, 1.0), 0.0)
    ki_all = np.where(phi_ok, ki_r / np.where(phi_ok, phi, 1.0), 0.0)

    paired = paired0 & phi_ok & ((ke_all + ki_all) > 0.0)
    n_p = int(paired.sum())
    if n_p < 2:
        return 0.0, 0.0, n_p

    ke, se, ki, si = ke_all[paired], se_r[paired], ki_all[paired], si_r[paired]
    r0 = max(float(rho_atoms[0]), _TINY)
    theta_max = float(math.log(max(float(rho_atoms[-1]) / r0, 1.0)))
    if not (math.isfinite(theta_max) and theta_max > em_tol):
        return 0.0, 0.0, n_p
    theta_cands = np.unique(
        np.clip(np.r_[np.log(rho_atoms[1:] / r0), 0.5 * theta_max], em_tol, theta_max)
    )

    dll_pos, net_pos = _fit_onesided_mix(
        ke, se, ki, si, theta_cands, theta_max, n_grid, newton_tol, em_tol
    )
    if not (math.isfinite(net_pos) and net_pos > 0.0):
        return 0.0, 0.0, n_p

    dll_neg, net_neg = _fit_onesided_mix(
        ki, si, ke, se, theta_cands, theta_max, n_grid, newton_tol, em_tol
    )
    net_asym = net_pos - net_neg
    if not (math.isfinite(net_asym) and net_asym > 0.0):
        return 0.0, 0.0, n_p

    with np.errstate(under="ignore"):
        u_g = np.tanh(0.5 * (dll_pos - dll_neg))
    sum_u = float(u_g.sum())
    if not (math.isfinite(sum_u) and sum_u > 0.0):
        return 0.0, float(net_asym), n_p

    u2 = u_g * u_g
    sum_u2 = float(u2.sum())
    sum_u4 = float(np.dot(u2, u2))
    neff_u = (sum_u2 * sum_u2) / max(sum_u4, _TINY) if sum_u2 > 0.0 else 0.0
    z_u = sum_u / math.sqrt(max(sum_u2, _TINY))
    log_n = math.log(max(float(n_p), 2.0))
    lam_u = 0.5 * neff_u * math.log1p((z_u * z_u) / max(neff_u, _TINY))
    log_bf = min(net_asym, lam_u - 0.5 * log_n)
    if not (math.isfinite(log_bf) and log_bf > 0.0):
        return 0.0, float(net_asym), n_p

    return float(-math.expm1(-log_bf)), float(net_asym), n_p


def _satterthwaite_vuong_bic_evidence(
    npmle: NpmleLandscape,
    n_info: float,
) -> tuple[float, float]:
    """Satterthwaite Student-t Vuong-BIC fallback against the unconstrained Gamma-Poisson null
    (used when fewer than two paired exon/intron loci exist).

    Returns ``(s_ev, dll_net)`` where ``s_ev = 1 - exp(-max(log_bf, 0))`` (exact ``0.0`` when ``BF <= 1``) and
    ``dll_net = max(0, Δℓ - bic)``.
    """
    rho_a = np.asarray(npmle.rho_atoms, dtype=np.float64)
    p_a = np.asarray(npmle.g_atoms, dtype=np.float64)
    p_sum = float(p_a.sum()) if p_a.size else 0.0
    if rho_a.size <= 1 or not (math.isfinite(p_sum) and p_sum > 0.0):
        return 0.0, 0.0
    p_a = p_a / p_sum

    with np.errstate(under="ignore"):
        ll_nb, _best_r = negbin_profile_ll_rows(npmle.k_u, npmle.e_u, npmle.w_u, npmle.shift_u)
    dll_u = npmle.ll_row - ll_nb
    w_u = npmle.w_u
    w_tot = float(npmle.w_train)
    dll_tot = float(np.dot(w_u, dll_u))

    # Effective component count: Shannon perplexity after merging twin atoms within one log-grid step.
    log_r = np.log(rho_a)
    log_grid = np.log(np.asarray(npmle.rho_grid, dtype=np.float64))
    dstep = float(np.median(np.diff(log_grid))) if log_grid.size > 1 else 0.0
    step_tol = dstep * (1.0 + _GRID_STEP_SLACK)
    p_cls = [float(p_a[0])]
    last_lr = float(log_r[0])
    for lr, pr in zip(log_r[1:], p_a[1:]):
        if float(lr) - last_lr <= step_tol:
            p_cls[-1] += float(pr)
        else:
            p_cls.append(float(pr))
            last_lr = float(lr)
    pa = np.asarray(p_cls, dtype=np.float64)
    pa = pa[pa > 0.0]
    m_ent = math.exp(-float(np.dot(pa, np.log(pa))))
    df = max(2.0 * m_ent - 3.0, 1.0)

    log_n = math.log(max(float(n_info), 2.0))
    bic = 0.5 * df * log_n
    dll_net = dll_tot - bic
    if not (math.isfinite(dll_net) and dll_net > 0.0):
        return 0.0, 0.0

    c = dll_u - (dll_tot / w_tot)
    sum_c2 = float(np.dot(w_u, c * c))
    if not (math.isfinite(sum_c2) and sum_c2 > 0.0):
        return 1.0, float(dll_net)

    z = dll_net / math.sqrt(sum_c2)
    sum_c4 = float(np.dot(w_u, (c * c) * (c * c)))
    n_eff = (sum_c2 * sum_c2) / max(sum_c4, _TINY)
    lam_t = 0.5 * n_eff * math.log1p((z * z) / max(n_eff, _TINY))
    log_bf = lam_t - 0.5 * log_n
    if not (math.isfinite(log_bf) and log_bf > 0.0):
        return 0.0, float(dll_net)
    return float(-math.expm1(-log_bf)), float(dll_net)


def _eval_bayes_log_delta(
    rho_a: np.ndarray,
    p_a: np.ndarray,
    log_anchor: float,
    k: np.ndarray,
    S: np.ndarray,
    *,
    n_threads: int = 1,
) -> np.ndarray:
    """Exact posterior log-contrast ``E[log ρ | k, S] - log_anchor`` evaluated in bit-identical row tiles.

    Objects with ``S == 0`` return the exact prior log-contrast ``E_p[log ρ] - log_anchor`` (exact ``0.0`` when
    ``log_anchor = E_p[log ρ]``). Zero-count objects with ``S > 0`` peel off the dominant exposure ``S == max(S)`` in
    O(1) scalar evaluation and deduplicate remaining exposures via ``np.unique``. Every reduction sums strictly along
    each object's own row, so tile height and thread count change no bit.
    """
    n = int(k.shape[0])
    log_r = np.log(rho_a)
    log_g = np.log(p_a)
    prior_delta = float(np.dot(p_a, log_r)) - float(log_anchor)
    out = np.full(n, prior_delta, dtype=np.float64)
    if n == 0 or rho_a.size <= 1:
        return out

    rows_per_tile = block_rows(rho_a.size, CONSTANTS.resources.capture_tile_cell_bytes)
    n_t = int(n_threads) if int(n_threads) > 0 else (os.cpu_count() or 1)

    def _run_tiles(n_rows: int, tile_fn) -> None:
        starts = range(0, n_rows, rows_per_tile)
        workers = min(n_t, len(starts))
        if workers <= 1:
            for r0 in starts:
                tile_fn(r0)
        else:
            chunk = max(1, len(starts) // (workers * 4))
            with ThreadPoolExecutor(max_workers=workers) as pool:
                list(pool.map(tile_fn, starts, chunksize=chunk))

    def _eval_zero(sp: np.ndarray) -> np.ndarray:
        res = np.empty(sp.size, dtype=np.float64)

        def _tile(r0: int) -> None:
            sl = slice(r0, min(r0 + rows_per_tile, sp.size))
            with np.errstate(under="ignore"):
                a = sp[sl, None] * (-rho_a[None, :])
                a += log_g[None, :]
                a -= a.max(axis=1, keepdims=True)
                np.exp(a, out=a)
                den = np.maximum(a.sum(axis=1), _TINY)
                a *= log_r[None, :]
                res[sl] = a.sum(axis=1) / den - log_anchor

        _run_tiles(sp.size, _tile)
        return res

    def _eval_pos(kp: np.ndarray, sp: np.ndarray) -> np.ndarray:
        res = np.empty(kp.size, dtype=np.float64)

        def _tile(r0: int) -> None:
            sl = slice(r0, min(r0 + rows_per_tile, kp.size))
            with np.errstate(under="ignore"):
                a = kp[sl, None] * log_r[None, :]
                a += log_g[None, :]
                a -= sp[sl, None] * rho_a[None, :]
                a -= a.max(axis=1, keepdims=True)
                np.exp(a, out=a)
                den = np.maximum(a.sum(axis=1), _TINY)
                a *= log_r[None, :]
                res[sl] = a.sum(axis=1) / den - log_anchor

        _run_tiles(kp.size, _tile)
        return res

    zero = (k == 0.0) & (S > 0.0)
    if np.any(zero):
        s_max = float(S[zero].max())
        at_max = zero & (S == s_max)
        with np.errstate(under="ignore"):
            a0 = s_max * (-rho_a) + log_g
            a0 -= a0.max()
            w0 = np.exp(a0)
            out[at_max] = float((w0 * log_r).sum() / max(float(w0.sum()), _TINY)) - log_anchor
        rem = zero & ~at_max
        if np.any(rem):
            s_rem = S[rem]
            if s_rem.size == 1:
                out[rem] = _eval_zero(s_rem)
            else:
                uS, inv = np.unique(s_rem, return_inverse=True)
                out[rem] = _eval_zero(uS)[inv]

    pos = (k > 0.0) & (S > 0.0)
    if np.any(pos):
        out[pos] = _eval_pos(k[pos], S[pos])
    return out


def _validate_axis(arr, name: str, expected: int, *, dtype) -> np.ndarray:
    a = np.asarray(arr, dtype=dtype)
    if a.ndim != 1 or a.shape[0] != expected:
        raise ValueError(
            f"fit_capture_reading: {name} must be 1-D of length {expected}; got shape {a.shape}."
        )
    return a


def fit_capture_reading(
    signature: np.ndarray,
    count_region: np.ndarray,
    eff_region: np.ndarray,
    obs_region: np.ndarray,
    var_gdna_region: np.ndarray,
    count_boundary: np.ndarray,
    eff_boundary: np.ndarray,
    obs_boundary: np.ndarray,
    var_gdna_boundary: np.ndarray,
    *,
    ref_id: np.ndarray | None = None,
    n_threads: int = 1,
) -> tuple[CaptureReading, NpmleLandscape | None]:
    """Fit the capture NPMLE and read per-region and per-boundary efficiencies in uncaptured-baseline units."""
    sig = np.asarray(signature, dtype=np.uint8)
    if sig.ndim != 1:
        raise ValueError(f"fit_capture_reading: signature must be 1-D; got shape {sig.shape}.")
    n_r = int(sig.shape[0])
    k_r = _validate_axis(count_region, "count_region", n_r, dtype=np.float64)
    S_r = _validate_axis(eff_region, "eff_region", n_r, dtype=np.float64)
    obs_r = _validate_axis(obs_region, "obs_region", n_r, dtype=np.float64)
    vg_r = _validate_axis(var_gdna_region, "var_gdna_region", n_r, dtype=np.float64)
    rid = (
        np.zeros(n_r, dtype=np.int32)
        if ref_id is None
        else _validate_axis(ref_id, "ref_id", n_r, dtype=np.int32)
    )

    k_b = np.asarray(count_boundary, dtype=np.float64)
    if k_b.ndim != 1:
        raise ValueError(f"fit_capture_reading: count_boundary must be 1-D; got shape {k_b.shape}.")
    n_b = int(k_b.shape[0])
    S_b = _validate_axis(eff_boundary, "eff_boundary", n_b, dtype=np.float64)
    obs_b = _validate_axis(obs_boundary, "obs_boundary", n_b, dtype=np.float64)
    vg_b = _validate_axis(var_gdna_boundary, "var_gdna_boundary", n_b, dtype=np.float64)

    c_land = CONSTANTS.landscape
    opp_floor = float(CONSTANTS.calibration.opportunity_floor)

    k_rd_r, S_rd_r = effective_counts(k_r, S_r, obs_r, vg_r, attenuate=False)
    k_rd_b, S_rd_b = effective_counts(k_b, S_b, obs_b, vg_b, attenuate=False)
    resolved_r = S_rd_r > opp_floor
    resolved_b = S_rd_b > opp_floor

    def _flat(
        *,
        s_ev: float = 0.0,
        w_vis: float = 0.0,
        dll_net: float = 0.0,
        n_info: float = 0.0,
    ) -> CaptureReading:
        return CaptureReading(
            efficiency_region=np.ones(n_r, dtype=np.float64),
            efficiency_boundary=np.ones(n_b, dtype=np.float64),
            resolved_region=resolved_r,
            saturation=1.0,
            weight=0.0,
            anchor=0.0,
            evidence_weight=float(s_ev),
            visibility_weight=float(w_vis),
            robust_llr=float(dll_net),
            effective_info_regions=float(n_info),
        )

    coarse = coarse_type_array(sig)
    ex_val = int(RegionType.EXON)
    in_val = int(RegionType.INTRON)
    is_ex = coarse == ex_val
    is_in = coarse == in_val
    genic = is_ex | is_in

    r_ok = np.isfinite(k_r) & np.isfinite(S_r) & (k_r >= 0.0) & (S_r > opp_floor)
    k_r_eff, S_r_eff = effective_counts(k_r, S_r, obs_r, vg_r, attenuate=True)
    # Strict genic-only training preserves exact intergenic independence.
    live_r = genic & r_ok & (S_r_eff > opp_floor)
    if int(live_r.sum()) < 2:
        return _flat(), None

    k_live = k_r_eff[live_r]
    S_live = S_r_eff[live_r]
    K_tot = float(k_live.sum())
    E_tot = float(S_live.sum())
    if K_tot <= 0.0 or E_tot <= 0.0:
        return _flat(), None

    rates_live = k_live / S_live
    r_max = float(rates_live.max())
    if r_max - float(rates_live.min()) <= float(c_land.npmle_degenerate_rel_tol) * max(r_max, 1.0):
        return _flat(), None

    with np.errstate(under="ignore"):
        npmle = fit_npmle_landscape(k_live, S_live, n_threads=n_threads)
    if npmle is None:
        return _flat(), None

    rho_a = np.asarray(npmle.rho_atoms, dtype=np.float64)
    p_a = np.asarray(npmle.g_atoms, dtype=np.float64)
    p_sum = float(p_a.sum()) if p_a.size else 0.0
    if rho_a.size <= 1 or not (math.isfinite(p_sum) and p_sum > 0.0):
        return _flat(), npmle
    p_a = p_a / p_sum

    # Factor 1: Within-locus exon-vs-intron capture evidence (intronless fallback to NB Vuong-BIC).
    a_pool = K_tot / E_tot
    with np.errstate(under="ignore"):
        n_info = float(np.dot(npmle.w_u, -np.expm1(-npmle.e_u * a_pool)))
    s_ev, dll_net, n_paired = _within_locus_exon_intron_evidence(
        rid,
        coarse,
        k_r,
        k_rd_r,
        S_rd_r,
        obs_r,
        vg_r,
        rho_a,
        exon_val=ex_val,
        intron_val=in_val,
        opp_floor=opp_floor,
        located_var=float(c_land.located_var),
        n_grid=int(c_land.capture_profile_grid_points),
        newton_tol=float(c_land.npmle_negbin_newton_tol),
        em_tol=float(c_land.npmle_kkt_tolerance),
    )
    if n_paired < 2:
        s_ev, dll_net = _satterthwaite_vuong_bic_evidence(npmle, n_info)

    # Factor 2: Shifted-geometric-mean non-singleton visibility P(Pois(k_geom) >= 2) over genic mass.
    m_r = np.where(genic & r_ok & np.isfinite(obs_r), np.maximum(obs_r, 0.0), 0.0)
    m_tot = float(m_r.sum())
    if m_tot > 0.0:
        with np.errstate(under="ignore"):
            k_geom = math.expm1(float(np.dot(m_r, np.log1p(k_rd_r)) / m_tot))
            w_vis = max(0.0, float(-math.expm1(-k_geom) - k_geom * math.exp(-k_geom)))
    else:
        w_vis = 0.0

    s_lib = s_ev * w_vis
    if not (math.isfinite(s_lib) and s_lib > 0.0):
        return _flat(s_ev=s_ev, w_vis=w_vis, dll_net=dll_net, n_info=n_info), npmle

    # One-pseudo-region uniform floor across the NPMLE support hull + region A_geom anchor.
    rho_read, p_read = _mix_uniform_floor(
        rho_a, p_a, np.asarray(npmle.rho_grid, dtype=np.float64), npmle.w_train
    )
    log_a = float(np.dot(p_read, np.log(rho_read)))

    d_tr = _eval_bayes_log_delta(rho_read, p_read, log_a, npmle.k_u, npmle.e_u, n_threads=n_threads)
    d_r = _eval_bayes_log_delta(rho_read, p_read, log_a, k_rd_r, S_rd_r, n_threads=n_threads)

    # Exposure-balanced joint region-plus-boundary readout prior (anchored to region log_a).
    b_ok = np.isfinite(k_b) & np.isfinite(S_b) & (k_b >= 0.0) & (S_b > opp_floor)
    k_b_eff, S_b_eff = effective_counts(k_b, S_b, obs_b, vg_b, attenuate=True)
    live_b = b_ok & (S_b_eff > opp_floor)
    n_live_r = int(k_live.size)
    n_live_b = int(live_b.sum())
    rho_b, p_b = rho_read, p_read
    if n_live_b >= 1:
        k_bl = k_b_eff[live_b]
        S_bl = S_b_eff[live_b]
        E_b = float(S_bl.sum())
        if E_b > 0.0 and float(k_bl.sum()) > 0.0:
            w_b_each = min(1.0, (E_b / E_tot) * (float(n_live_r) / float(n_live_b)))
            with np.errstate(under="ignore"):
                npmle_rb = fit_npmle_landscape(
                    np.concatenate([k_live, k_bl]),
                    np.concatenate([S_live, S_bl]),
                    weights=np.concatenate(
                        [
                            np.ones(n_live_r, dtype=np.float64),
                            np.full(n_live_b, w_b_each, dtype=np.float64),
                        ]
                    ),
                    n_threads=n_threads,
                )
            if npmle_rb is not None:
                ra_rb = np.asarray(npmle_rb.rho_atoms, dtype=np.float64)
                pa_rb = np.asarray(npmle_rb.g_atoms, dtype=np.float64)
                pa_sum = float(pa_rb.sum()) if pa_rb.size else 0.0
                if ra_rb.size >= 1 and math.isfinite(pa_sum) and pa_sum > 0.0:
                    rho_b, p_b = _mix_uniform_floor(
                        ra_rb,
                        pa_rb / pa_sum,
                        np.asarray(npmle_rb.rho_grid, dtype=np.float64),
                        npmle_rb.w_train,
                    )

    d_b = _eval_bayes_log_delta(rho_b, p_b, log_a, k_rd_b, S_rd_b, n_threads=n_threads)

    # Excess-DNA-weighted captured saturation contrast above A_pool.
    rho_hat_tr = np.exp(log_a + d_tr)
    exc_pool = npmle.w_u * npmle.e_u * np.maximum(rho_hat_tr - a_pool, 0.0)
    exp_exc = float(exc_pool.sum())
    log_sat_delta = max(float(np.dot(exc_pool, d_tr) / exp_exc), 0.0) if exp_exc > 0.0 else 0.0

    # Intronic exposure-weighted median baseline (intronless fallback: below-anchor arithmetic mean).
    in_live = is_in & live_r
    if np.any(in_live):
        log_bg_delta = _weighted_median(d_r[in_live], S_r_eff[in_live])
    else:
        below = d_tr <= 0.0
        w_lo = npmle.w_u[below] * npmle.e_u[below]
        w_lo_sum = float(w_lo.sum())
        if w_lo_sum > 0.0:
            mean_ratio = float(np.dot(w_lo, np.exp(d_tr[below])) / w_lo_sum)
            log_bg_delta = min(math.log(max(mean_ratio, _TINY)), 0.0)
        else:
            log_bg_delta = 0.0

    # Publish directly in canonical uncaptured-baseline units; unsupported footprints read exact neutral 1.0.
    d_r_safe = np.where(resolved_r, d_r, log_bg_delta)
    d_b_safe = np.where(resolved_b, d_b, log_bg_delta)
    with np.errstate(under="ignore"):
        eff_r = np.where(resolved_r, np.exp(s_lib * (d_r_safe - log_bg_delta)), 1.0)
        eff_b = np.where(resolved_b, np.exp(s_lib * (d_b_safe - log_bg_delta)), 1.0)
    sat = max(1.0, float(math.exp(s_lib * max(log_sat_delta - log_bg_delta, 0.0))))
    anchor = float(math.exp(log_a + s_lib * log_bg_delta))
    if not (
        math.isfinite(sat)
        and math.isfinite(anchor)
        and np.all(np.isfinite(eff_r))
        and np.all(np.isfinite(eff_b))
    ):
        raise ValueError("fit_capture_reading: rate dynamic range overflows float64.")

    return (
        CaptureReading(
            efficiency_region=eff_r,
            efficiency_boundary=eff_b,
            resolved_region=resolved_r,
            saturation=float(sat),
            weight=float(s_lib),
            anchor=float(anchor),
            evidence_weight=float(s_ev),
            visibility_weight=float(w_vis),
            robust_llr=float(dll_net),
            effective_info_regions=float(n_info),
        ),
        npmle,
    )
