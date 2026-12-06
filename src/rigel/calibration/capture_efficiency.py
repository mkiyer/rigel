"""Per-object capture efficiency via an intergenic-free geometric-anchor Poisson-mixture NPMLE.

gDNA is one physical template before capture, so an object's deconvolved gDNA density after capture measures its
relative capture efficiency directly. Because any scalar common to every efficiency cancels in downstream effective
lengths and placement log-weights, efficiencies are expressed in the canonical geometric-mean coordinate
``A_geom = exp(E_G[log ρ])`` of the fitted genic density prior, completely decoupled from intergenic regions:

- **Training population**: live genic regions (exons and introns) whose deconvolved counts ``(k, S)`` are attenuated
  for deconvolution source uncertainty ``var_g = Var(log f_g)`` via Fisher total-variance scaling
  ``r = 1 / (1 + max(k, 1) · var_g)`` whenever ``obs > 0`` (exact zero-count anchors with ``obs == 0`` keep ``r = 1``;
  unidentifiable ``var_g = inf`` slots map to ``(0, 0)``).
- **Population prior**: the continuously refined Poisson-mixture NPMLE (``landscape.fit_npmle_landscape``) mixed with
  one pseudo-region of uniform ignorance (``ε = 1 / (W_train + 1)``) across the full training log-rate grid so
  intermediate capture levels never snap across sparse inter-atom gaps.
- **Library-level shrinkage weight** ``w = s_ev · w_vis`` in ``[0, 1]``:
  - ``s_ev`` compares the NPMLE against the profiled unimodal Negative Binomial null (``r >= npmle_negbin_min_shape``)
    via a Huber-bounded per-region excess log-likelihood ``ψ_c(Δℓ_u)`` against a scale linear in the effective number
    of informative training regions ``N_info = Σ w_u (1 - exp(-e_u · A_pool))``. This suppresses both unimodal coverage
    dispersion and rare mapper outlier spikes without restricting target fraction or panel sparsity.
  - ``w_vis`` is the unspliced-mass-weighted fraction of genic regions that exhibit observable gDNA of their own,
    ``Σ m_r (1 - exp(-k_rd_r)) / Σ m_r``, protecting zero-gDNA and trace-gDNA libraries against Poisson-lottery
    contrast inflation while preserving exact held-out boundary invariance.
- **Readout**: ``exp(w · (E[log ρ | k_rd, S_rd] - log A_geom))`` per object in row tiles, using raw counts guarded
  against extreme deconvolution variance above ``capture_readout_var_threshold`` so ``S_rd == 0`` reads exact ``1``.
  Boundaries whose empirical density exceeds the training grid receive a boundary-only one-pseudo-region upper tail
  so region efficiencies are strictly invariant to boundary counts.
- **Scale summaries**: ``saturation`` is the excess-DNA-weighted geometric mean above ``A_pool = K_gen / E_gen`` in
  canonical coordinates (``>= 1``), and ``baseline`` is the exposure-weighted geometric mean of posterior rates at or
  below ``A_geom`` (in ``(0, 1]``), giving downstream consumers the explicit uncaptured floor.

Layer 5. Gate: ``tests/calibration/test_capture_efficiency.py``.
"""

from __future__ import annotations

import math
import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np

from ..config import CONSTANTS
from .landscape import NpmleLandscape, fit_npmle_landscape, negbin_profile_ll_rows
from .signature import RegionType, coarse_type_array
from .simplex_logodds import block_rows

__all__ = ["CaptureReading", "effective_counts", "fit_capture_reading"]

_TINY = float(np.finfo(np.float64).tiny)


@dataclass(frozen=True, slots=True)
class CaptureReading:
    """The capture reader's output for one library in canonical ``A_geom`` coordinates."""

    #: float64[n_regions] — each region's relative capture efficiency from its contained count.
    efficiency_region: np.ndarray
    #: float64[n_boundaries] — each boundary's relative capture efficiency from its crossing count.
    efficiency_boundary: np.ndarray
    #: bool[n_regions] — regions whose guarded readout support exceeds ``opportunity_floor``.
    resolved_region: np.ndarray
    #: Explicit uncaptured baseline level in canonical coordinates (in ``(0, 1]``; ``1.0`` when flat).
    baseline: float
    #: Excess-DNA-weighted captured saturation level in canonical coordinates (``>= 1.0``; ``1.0`` when flat).
    saturation: float
    #: Combined library shrinkage weight ``evidence_weight * visibility_weight`` in ``[0, 1]``.
    weight: float
    #: Canonical geometric-mean rate ``A_geom = exp(E[log ρ])`` in fragments/bp (``0.0`` when flat).
    anchor: float
    #: Library-level Huberized NB evidence weight ``s_ev`` in ``[0, 1]``.
    evidence_weight: float
    #: Genic unspliced-mass-weighted local gDNA visibility ``w_vis`` in ``[0, 1]``.
    visibility_weight: float
    #: Huber-bounded excess log-likelihood ``dll_rob`` over the Negative Binomial null (``>= 0``).
    robust_llr: float
    #: Effective informative training region count ``N_info = Σ w_u (1 - exp(-e_u · A_pool))`` (``>= 0``).
    effective_info_regions: float


def effective_counts(
    count: np.ndarray,
    eff: np.ndarray,
    obs: np.ndarray,
    var_gdna: np.ndarray,
    *,
    var_threshold: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Attenuate ``(count, eff)`` by deconvolution variance ``var_gdna = Var(log f_g)`` above ``var_threshold``.

    Where ``obs > 0`` and ``var_gdna > var_threshold``, both ``count`` and ``eff`` are scaled by
    ``r = 1 / (1 + max(count, 1) * (var_gdna - var_threshold))``, preserving the empirical rate ``count / eff``
    while down-weighting uncertain bookings and zeroing unidentifiable ``var_gdna = inf`` slots. Exact zero-count
    observations (``obs == 0``) keep ``r = 1``; non-finite or negative ``count`` / ``eff`` entries map to ``(0, 0)``.
    """
    k = np.asarray(count, dtype=np.float64)
    S = np.asarray(eff, dtype=np.float64)
    m = np.asarray(obs, dtype=np.float64)
    vg = np.asarray(var_gdna, dtype=np.float64)
    ok = np.isfinite(k) & np.isfinite(S) & (k >= 0.0) & (S > 0.0)
    v = np.maximum(np.nan_to_num(vg, nan=np.inf, posinf=np.inf), 0.0)
    thresh = float(var_threshold)
    v_ex = np.maximum(v - thresh, 0.0) if thresh > 0.0 else v
    # Treat non-finite obs conservatively as observed so it cannot bypass an infinite var_gdna guard.
    has_obs = ok & ((m > 0.0) | ~np.isfinite(m))
    k_safe = np.where(ok, k, 0.0)
    S_safe = np.where(ok, S, 0.0)
    denom = np.where(has_obs, 1.0 + np.maximum(k_safe, 1.0) * v_ex, 1.0)
    r = np.where(ok & np.isfinite(denom), 1.0 / denom, 0.0)
    return k_safe * r, S_safe * r


def _mix_uniform_floor(
    rho_atoms: np.ndarray,
    p_atoms: np.ndarray,
    rho_grid: np.ndarray,
    w_train: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Mix one pseudo-region of uniform mass across ``rho_grid`` into refined atoms ``(rho_atoms, p_atoms)``."""
    eps = 1.0 / (max(float(w_train), 1.0) + 1.0)
    rho_all = np.concatenate([rho_atoms, rho_grid])
    p_all = np.concatenate(
        [
            (1.0 - eps) * p_atoms,
            np.full(rho_grid.size, eps / float(rho_grid.size), dtype=np.float64),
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


def _extend_boundary_prior(
    rho_a: np.ndarray,
    p_a: np.ndarray,
    k_b: np.ndarray,
    S_b: np.ndarray,
    w_train: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Extend the readout prior for boundaries only when empirical crossing rates exceed ``rho_a[-1]``."""
    c_land = CONSTANTS.landscape
    opp_floor = float(CONSTANTS.calibration.opportunity_floor)
    live = (S_b > opp_floor) & (k_b > 0.0)
    if not np.any(live):
        return rho_a, p_a
    rho_max = float(rho_a[-1])
    b_max = float(np.max(k_b[live] / S_b[live]))
    if not math.isfinite(b_max) or b_max <= rho_max * float(c_land.capture_boundary_tail_ratio):
        return rho_a, p_a
    n_ext = int(c_land.capture_boundary_tail_points)
    ext_rho = np.geomspace(rho_max, b_max, n_ext + 1)[1:]
    eps = 1.0 / (max(float(w_train), 1.0) + 1.0)
    p_ext = np.concatenate(
        [(1.0 - eps) * p_a, np.full(n_ext, eps / float(n_ext), dtype=np.float64)]
    )
    p_ext = p_ext / float(p_ext.sum())
    return np.concatenate([rho_a, ext_rho]), p_ext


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
    n_threads: int = 1,
) -> tuple[CaptureReading, NpmleLandscape | None]:
    """Fit the genic capture NPMLE and read per-region and per-boundary efficiencies in ``A_geom`` coordinates."""
    sig = np.asarray(signature, dtype=np.uint8)
    if sig.ndim != 1:
        raise ValueError(f"fit_capture_reading: signature must be 1-D; got shape {sig.shape}.")
    n_r = int(sig.shape[0])
    k_r = _validate_axis(count_region, "count_region", n_r, dtype=np.float64)
    S_r = _validate_axis(eff_region, "eff_region", n_r, dtype=np.float64)
    obs_r = _validate_axis(obs_region, "obs_region", n_r, dtype=np.float64)
    vg_r = _validate_axis(var_gdna_region, "var_gdna_region", n_r, dtype=np.float64)

    k_b_in = np.asarray(count_boundary, dtype=np.float64)
    if k_b_in.ndim != 1:
        raise ValueError(
            f"fit_capture_reading: count_boundary must be 1-D; got shape {k_b_in.shape}."
        )
    n_b = int(k_b_in.shape[0])
    k_b = k_b_in
    S_b = _validate_axis(eff_boundary, "eff_boundary", n_b, dtype=np.float64)
    obs_b = _validate_axis(obs_boundary, "obs_boundary", n_b, dtype=np.float64)
    vg_b = _validate_axis(var_gdna_boundary, "var_gdna_boundary", n_b, dtype=np.float64)

    c_land = CONSTANTS.landscape
    opp_floor = float(CONSTANTS.calibration.opportunity_floor)
    var_thresh = float(c_land.capture_readout_var_threshold)

    k_rd_r, S_rd_r = effective_counts(k_r, S_r, obs_r, vg_r, var_threshold=var_thresh)
    k_rd_b, S_rd_b = effective_counts(k_b, S_b, obs_b, vg_b, var_threshold=var_thresh)
    resolved_r = S_rd_r > opp_floor

    def _flat(
        *,
        s_ev: float = 0.0,
        w_vis: float = 0.0,
        dll_rob: float = 0.0,
        n_info: float = 0.0,
    ) -> CaptureReading:
        return CaptureReading(
            efficiency_region=np.ones(n_r, dtype=np.float64),
            efficiency_boundary=np.ones(n_b, dtype=np.float64),
            resolved_region=resolved_r,
            baseline=1.0,
            saturation=1.0,
            weight=0.0,
            anchor=0.0,
            evidence_weight=float(s_ev),
            visibility_weight=float(w_vis),
            robust_llr=float(dll_rob),
            effective_info_regions=float(n_info),
        )

    coarse = coarse_type_array(sig)
    genic = (coarse == int(RegionType.EXON)) | (coarse == int(RegionType.INTRON))
    r_ok = np.isfinite(k_r) & np.isfinite(S_r) & (k_r >= 0.0) & (S_r > opp_floor)
    k_r_eff, S_r_eff = effective_counts(k_r, S_r, obs_r, vg_r, var_threshold=0.0)
    g_live = genic & r_ok & (S_r_eff > opp_floor)
    if int(g_live.sum()) < 2:
        return _flat(), None

    k_live = k_r_eff[g_live]
    S_live = S_r_eff[g_live]
    K_gen = float(k_live.sum())
    E_gen = float(S_live.sum())
    if K_gen <= 0.0 or E_gen <= 0.0:
        return _flat(), None

    rates_live = k_live / S_live
    r_max = float(rates_live.max())
    if r_max - float(rates_live.min()) <= float(c_land.npmle_degenerate_rel_tol) * max(r_max, 1.0):
        return _flat(), None

    npmle = fit_npmle_landscape(k_live, S_live, n_threads=n_threads)
    if npmle is None:
        return _flat(), None

    rho_a = np.asarray(npmle.rho_atoms, dtype=np.float64)
    p_a = np.asarray(npmle.g_atoms, dtype=np.float64)
    p_sum = float(p_a.sum()) if p_a.size else 0.0
    if rho_a.size <= 1 or not (math.isfinite(p_sum) and p_sum > 0.0):
        return _flat(), npmle
    p_a = p_a / p_sum

    # Factor 1: Library-level Huberized excess log-likelihood over the unimodal Negative Binomial null.
    ll_nb_u, _best_r = negbin_profile_ll_rows(
        npmle.k_u,
        npmle.e_u,
        npmle.w_u,
        npmle.shift_u,
        r_min=float(c_land.npmle_negbin_min_shape),
    )
    dll_u = npmle.ll_row - ll_nb_u
    a_pool = K_gen / E_gen
    n_info = float(np.dot(npmle.w_u, -np.expm1(-npmle.e_u * a_pool)))
    c_cap = float(c_land.capture_llr_huber_cap)
    psi = np.where(dll_u > 0.0, (c_cap * dll_u) / (c_cap + np.maximum(dll_u, 0.0)), dll_u)
    dll_rob = max(0.0, float(np.dot(npmle.w_u, psi)))
    scale = float(c_land.capture_llr_scale_base) + float(c_land.capture_llr_scale_per_info) * n_info
    s_ev = (dll_rob * dll_rob) / (dll_rob * dll_rob + scale * scale) if dll_rob > 0.0 else 0.0

    # Factor 2: Local unspliced-mass-weighted gDNA visibility over genic regions (boundary-invariant).
    m_r = np.where(genic & r_ok & np.isfinite(obs_r), np.maximum(obs_r, 0.0), 0.0)
    m_tot = float(m_r.sum())
    w_vis = float(np.dot(m_r, -np.expm1(-k_rd_r)) / m_tot) if m_tot > 0.0 else 0.0

    s_lib = s_ev * w_vis
    if not (math.isfinite(s_lib) and s_lib > 0.0):
        return _flat(s_ev=s_ev, w_vis=w_vis, dll_rob=dll_rob, n_info=n_info), npmle

    # Unified one-pseudo-region uniform floor across the training log-rate grid + canonical A_geom anchor.
    rho_read, p_read = _mix_uniform_floor(
        rho_a, p_a, np.asarray(npmle.rho_grid, dtype=np.float64), npmle.w_train
    )
    log_a = float(np.dot(p_read, np.log(rho_read)))
    a_geom = float(math.exp(log_a))

    d_tr = _eval_bayes_log_delta(rho_read, p_read, log_a, npmle.k_u, npmle.e_u, n_threads=n_threads)
    d_r = _eval_bayes_log_delta(rho_read, p_read, log_a, k_rd_r, S_rd_r, n_threads=n_threads)
    rho_b, p_b = _extend_boundary_prior(rho_read, p_read, k_rd_b, S_rd_b, npmle.w_train)
    d_b = _eval_bayes_log_delta(rho_b, p_b, log_a, k_rd_b, S_rd_b, n_threads=n_threads)

    rho_hat_tr = np.exp(log_a + d_tr)
    exc_pool = npmle.w_u * npmle.e_u * np.maximum(rho_hat_tr - a_pool, 0.0)
    exp_exc = float(exc_pool.sum())
    if exp_exc > 0.0:
        log_sat_delta = max(float(np.dot(exc_pool, d_tr) / exp_exc), 0.0)
        sat = max(1.0, float(math.exp(s_lib * log_sat_delta)))
    else:
        sat = 1.0

    below = d_tr <= 0.0
    w_lo = npmle.w_u[below] * npmle.e_u[below]
    w_lo_sum = float(w_lo.sum())
    if w_lo_sum > 0.0:
        log_bg_delta = min(float(np.dot(w_lo, d_tr[below]) / w_lo_sum), 0.0)
        u_base = min(1.0, max(_TINY, float(math.exp(s_lib * log_bg_delta))))
    else:
        u_base = 1.0

    eff_r = np.exp(s_lib * d_r)
    eff_b = np.exp(s_lib * d_b)
    if not (
        math.isfinite(sat)
        and math.isfinite(u_base)
        and np.all(np.isfinite(eff_r))
        and np.all(np.isfinite(eff_b))
    ):
        raise ValueError("fit_capture_reading: rate dynamic range overflows float64.")

    return (
        CaptureReading(
            efficiency_region=eff_r,
            efficiency_boundary=eff_b,
            resolved_region=resolved_r,
            baseline=float(u_base),
            saturation=float(sat),
            weight=float(s_lib),
            anchor=float(a_geom),
            evidence_weight=float(s_ev),
            visibility_weight=float(w_vis),
            robust_llr=float(dll_rob),
            effective_info_regions=float(n_info),
        ),
        npmle,
    )
