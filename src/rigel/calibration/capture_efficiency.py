"""Per-object capture efficiency from each object's own gDNA, in uncaptured-baseline units.

gDNA is one physical template before capture, so an object's gDNA density after capture, over the density of the
uncaptured background, is its capture efficiency. An object is a region (its contained fragments) or a boundary (its
crossing fragments). The reader is three steps:

1. **The law and the library test.** The library's genic objects are fitted by monotone ECM to a two-component Negative
   Binomial mixture under Jensen-interpolated fractional-count likelihood: a unimodal background
   (``0 <= phi_bg <= 1``) and a captured regime (``rho_c > exp(sigma) * rho_bg``, ``phi_bg <= phi_c <= phi_max``).
   Capture is accepted only when the library test passes against a free-dispersion single-NB rival ``H0``: 3-df
   Schwarz BIC ``dLL > 1.5 * log(W)`` and dual linear-weight self-normalized Vuong
   ``min(Z_vuong, Z_elev) > sqrt(3 * log(W))``, where the Vuong statistic over elevated objects ``Z_elev`` restricts
   positive share evidence to elevated objects (``k > exp(sigma) * rho_bg * S``). Otherwise every efficiency is
   exactly 1.
2. **The object's reading.** An elevated object moves toward its captured arithmetic posterior mean
   ``(a_c + k) / (a_c / fold + rho * S)`` by its evidence weight
   ``moved = share * (b / a - 1)_+ / (1 + share * (b / a - 1)_+)`` against the composite background ceiling (evaluated
   under the continuous negative-binomial density), giving a strictly monotone reading
   ``c_o = 1 + moved * (c_cap - 1)_+``. Any object inside the background's own spread reads exactly 1.
3. **The library weight and the saturated level.** On resolved exons carrying RNA ``n_r = max(obs_r - k_r, 0)``, let
   ``a_r = n_r * (1 - 1 / c_r)_+``, ``A = sum(a_r)``, ``T = sum(n_r)``, and ``D = sum(a_r * clip(k_r - 1, 0, 1))``.
   The library weight is ``w = D / max(A, T - A)`` (identically ``(D / A) * min(1, odds(A / T))``), and the raw
   saturated level is the ``a_r``-weighted median of ``c_r`` (50% breakdown point). Every departure and saturation is
   raised to the power ``w``.

Layer 5. Gate: ``tests/calibration/test_capture_efficiency.py``.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from itertools import chain
from operator import neg

import numpy as np

from ..config import CONSTANTS
from ..native import (
    CaptureLawPool,
    captured_share,
    negbin_profile,
    negbin_rows,
    responsibilities,
)
from .gdna_density import poisson_lower_mean
from .numeric import bisect_to_adjacent
from .region_arrays import boundary_region_indices
from .signature import RegionType, coarse_type_array

__all__ = ["CaptureReading", "effective_counts", "fit_capture_reading"]

logger = logging.getLogger(__name__)

_TINY = float(np.finfo(np.float64).tiny)
_EPS = float(np.finfo(np.float64).eps)


@dataclass(frozen=True, slots=True)
class CaptureReading:
    """The capture reader's output for one library in uncaptured-baseline units (the background is 1)."""

    #: float64[n_regions] — each region's capture efficiency, at the library weight.
    efficiency_region: np.ndarray
    #: float64[n_boundaries] — each boundary's capture efficiency, at the library weight.
    efficiency_boundary: np.ndarray
    #: bool[n_regions] — regions whose readout opportunity exceeds ``opportunity_floor``.
    resolved_region: np.ndarray
    #: The regions' saturated level: the captured-RNA-weighted median of ``c_r``, at the library weight
    #: (``>= 1``; 1 when flat).
    saturation: float
    #: The library weight every departure is raised to, ``D / max(A, T - A)``, in ``[0, 1]``.
    #: 0 claims no capture anywhere.
    weight: float
    #: The uncaptured background's gDNA rate in fragments per unit opportunity (0 when nothing was fitted).
    anchor: float
    #: The captured-RNA-weighted share of claimed exons showing at least two gDNA fragments, in ``[0, 1]``.
    visibility_weight: float
    #: The share of exon RNA fragments the untempered reading says capture added, in ``[0, 1]``.
    rna_share: float
    #: The captured regime's share of the training objects, in ``[0, 1]``.
    captured_share: float
    #: The background's negative-binomial size (``inf`` is the Poisson).
    background_size: float
    #: ECM steps the law took, and whether it met its tolerance within its budget.
    n_steps: int
    converged: bool
    #: Why no capture is read; empty when it is.
    reason: str
    #: The captured regime's negative-binomial size (``inf`` is the Poisson, or when flat).
    captured_size: float = math.inf


@dataclass(frozen=True, slots=True)
class _Law:
    """The fitted two-regime 2-NB law."""

    rate: float
    size: float
    share: float
    fold: float
    shape: float
    n_steps: int
    converged: bool
    bg_count: float = math.inf
    captured_rate: float | None = None


def _size_from_phi(phi: float) -> float:
    """Inverse dispersion ``1 / phi``, returning ``inf`` (Poisson) for non-positive or subnormal ``phi``."""
    if not (phi > 0.0):
        return math.inf
    with np.errstate(over="ignore"):
        s = 1.0 / phi
    return s if math.isfinite(s) else math.inf


def effective_counts(
    count: np.ndarray,
    eff: np.ndarray,
    obs: np.ndarray,
    var_gdna: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Return supported ``(count, eff)`` pairs; ``var_gdna`` determines observation validity only.

    A genuinely empty observation (``obs == 0`` and ``count == 0``) with exposure above ``opportunity_floor``
    measures zero regardless of ``var_gdna``. A positive observation (``obs > 0``, finite) requires finite
    non-negative ``var_gdna`` and a count no larger than itself: calibration books a share of what it observed. Any
    invalid, inconsistent, non-finite, negative, or sub-floor entry maps to ``(0, 0)``.
    """
    opp_floor = float(CONSTANTS.calibration.opportunity_floor)
    k = np.asarray(count, dtype=np.float64)
    S = np.asarray(eff, dtype=np.float64)
    m = np.asarray(obs, dtype=np.float64)
    vg = np.asarray(var_gdna, dtype=np.float64)
    empty = (m == 0.0) & (k == 0.0)
    identified = (m > 0.0) & np.isfinite(m) & np.isfinite(vg) & (vg >= 0.0) & (k <= m)
    ok = np.isfinite(k) & (k >= 0.0) & np.isfinite(S) & (S > opp_floor)
    live = ok & (empty | identified)
    return np.where(live, k, 0.0), np.where(live, S, 0.0)


def _validate_axis(arr, name: str, expected: int, *, dtype) -> np.ndarray:
    out = np.asarray(arr, dtype=dtype)
    if out.shape != (expected,):
        raise ValueError(
            f"fit_capture_reading: {name} has shape {out.shape}; expected ({expected},)."
        )
    return out


def _merge_rows(
    count: np.ndarray,
    eff: np.ndarray,
    weight: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Rows with the same ``(count, eff)`` are one row at their summed weight: the likelihood's sufficient statistic.
    Empty rows merge on ``eff`` alone."""
    parts_k, parts_e, parts_w = [], [], []
    for sel, by_count in ((count <= 0.0, False), (count > 0.0, True)):
        if not np.any(sel):
            continue
        k, e, w = count[sel], eff[sel], weight[sel]
        order = np.lexsort((w, e, k)) if by_count else np.lexsort((w, e))
        k, e, w = k[order], e[order], w[order]
        first = np.ones(e.size, dtype=bool)
        first[1:] = e[1:] != e[:-1]
        if by_count:
            first[1:] |= k[1:] != k[:-1]
        idx = np.flatnonzero(first)
        parts_k.append(k[idx] if by_count else np.zeros(idx.size, dtype=np.float64))
        parts_e.append(e[idx])
        parts_w.append(np.add.reduceat(w, idx))
    if not parts_k:
        empty = np.zeros(0, dtype=np.float64)
        return empty, empty, empty
    return np.concatenate(parts_k), np.concatenate(parts_e), np.concatenate(parts_w)


def _log_nb_rows(
    k: np.ndarray,
    S: np.ndarray,
    rate: float,
    phi: float,
    *,
    interp_k: bool,
    n_threads: int = 1,
    pool: CaptureLawPool | None = None,
    out: np.ndarray | None = None,
) -> np.ndarray:
    """Exact log NB(k; rate * S, size=1/phi) via compiled C++ ``negbin_rows``."""
    floor = float(CONSTANTS.calibration.rate_log_floor)
    return negbin_rows(
        k, S, max(rate, floor), _size_from_phi(phi), floor, interp_k, n_threads, pool=pool, out=out
    )


def _weighted_one_sided_rate(k: np.ndarray, S: np.ndarray, w: np.ndarray) -> float:
    """Exact weighted Poisson one-sided rate on canonical merged ``(k, S, w)`` rows.

    Solves ``sum_i w_i * ((rho * S_i - k_i)_+ - D(rho * S_i)) = 0`` by bisection to adjacent floats; invariant to
    row ordering and fractional row subdivision.
    """
    wS = float(np.dot(w, S))
    wk = float(np.dot(w, k))
    if not (wS > 0.0 and wk > 0.0):
        return 0.0
    pooled = wk / wS

    def f(rho: float) -> float:
        lam = rho * S
        return float(np.dot(w, np.maximum(lam - k, 0.0) - poisson_lower_mean(lam)))

    lo, hi = 0.0, float(CONSTANTS.calibration.bracket_headroom) * pooled
    if not (f(lo) <= 0.0 <= f(hi)):
        return pooled
    lo, hi = bisect_to_adjacent(lambda rho: not f(rho) > 0.0, lo, hi)
    return 0.5 * (lo + hi)


def _half_rows(
    order: np.ndarray,
    rates: np.ndarray,
    w: np.ndarray,
    exposure: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Take half the sorted mass, sharing the crossing fraction continuously among near-ties."""
    weights = w[order]
    if not weights.size:
        return order, weights
    mass = weights if exposure is None else weights * exposure[order]
    cumulative = np.cumsum(mass)
    half = 0.5 * float(cumulative[-1])
    if not (half > 0.0):
        return order[:0], weights[:0]
    i = min(int(np.searchsorted(cumulative, half)), weights.size - 1)
    r = rates[order]
    # Use a continuous fractional rank for near-ties at the half-mass boundary.
    # The observation's amount and exposure can differ even when its rate agrees.
    # A hard rank can select either whole row after one floating-point step.
    pivot = float(r[i])
    span = math.sqrt(_EPS)
    radius = pivot * math.expm1(span)
    lo = i
    while lo > 0 and abs(r[lo - 1] - pivot) <= radius:
        lo -= 1
    hi = i + 1
    while hi < r.size and abs(r[hi] - pivot) <= radius:
        hi += 1
    before = float(cumulative[lo - 1]) if lo > 0 else 0.0
    if r[lo] == r[hi - 1]:
        group_mass = float(cumulative[hi - 1]) - before
        frac = float(np.clip((half - before) / group_mass, 0.0, 1.0)) if group_mass > 0.0 else 0.0
        weights[lo:hi] *= frac
    else:
        # Solve sum_i mass_i * clip(t - offset_i, 0, 1) = remaining mass.
        # Outside the tiny transition interval the ordinary sorted half is exact.
        offset = np.log1p((r[lo:hi] - pivot) / pivot) / span
        if r[lo] > r[hi - 1]:
            offset *= -1.0
        block = mass[lo:hi]
        target = half - before

        # Usually every item in the crossing group takes a partial weight.
        t = (target + float(block @ offset)) / float(block.sum())
        if t < offset[-1] or t > 1.0 + offset[0]:

            def below(u: float) -> bool:
                return float(block @ np.clip(u - offset, 0.0, 1.0)) < target

            if below(1.0):
                t = 1.0
            elif below(0.0):
                _, t = bisect_to_adjacent(below, 0.0, 1.0)
            else:
                t = 0.0
        weights[lo:hi] *= np.clip(t - offset, 0.0, 1.0)
    return order[:hi], weights[:hi]


def _fit_nb_2nb(
    k: np.ndarray,
    S: np.ndarray,
    w: np.ndarray,
    *,
    rho_init: float,
    phi_lo: float,
    phi_hi: float,
    n_threads: int = 1,
    pool: CaptureLawPool | None = None,
    phi_init: float | None = None,
    warm_start: bool = False,
    fast_refine: bool = False,
    precomputed: tuple[float, float, np.ndarray] | None = None,
) -> tuple[float, float, float]:
    """Profile MLE of ``(rho, phi)`` for ``k_o ~ NB(rho * S_o, 1 / phi)`` with ``phi in [phi_lo, phi_hi]``."""
    p_start = phi_lo if (phi_lo > 0.0 and math.isfinite(_size_from_phi(phi_lo))) else 0.0
    if float(w.sum()) <= _TINY:
        return rho_init, p_start, -math.inf
    c_cal, c_land = CONSTANTS.calibration, CONSTANTS.landscape
    floor = float(c_cal.rate_log_floor)
    fit_tol = float(c_cal.background_fit_tolerance)
    newton_steps = int(c_land.capture_background_newton_steps)
    newton_tol = float(c_land.capture_background_newton_tol)
    scan_step = float(c_land.capture_background_scan_step)

    wk = float(np.dot(w, k))
    wS = float(np.dot(w, S))
    if not (wS > 0.0):
        return rho_init, p_start, -math.inf
    if not (wk > 0.0):
        ll0 = float(
            np.dot(
                w,
                _log_nb_rows(k, S, floor, p_start, interp_k=True, n_threads=n_threads, pool=pool),
            )
        )
        return floor, p_start, ll0

    pooled = wk / wS
    rate_hint = rho_init if (math.isfinite(rho_init) and rho_init > 0.0) else pooled

    def prof(phi: float) -> tuple[float, float]:
        nonlocal rate_hint
        ll_v, r_v = negbin_profile(
            k,
            S,
            w,
            wk,
            wS,
            phi,
            floor,
            newton_steps,
            newton_tol,
            True,
            n_threads,
            pool=pool,
            rate_init=rate_hint,
        )
        if math.isfinite(r_v) and r_v > 0.0:
            rate_hint = r_v
        return ll_v, r_v

    # Natural Fisher-information scale at phi = 0+ and exact Jensen-adjusted Dean-Lawless MoM probe
    if precomputed is not None:
        max_k, max_S, k_frac_adj = precomputed
        max_mu = pooled * max_S
    else:
        with np.errstate(over="ignore", under="ignore", invalid="ignore"):
            max_S = float(np.max(S))
            max_mu = pooled * max_S
            max_k = float(np.max(k))
        k_frac_adj = None
    if not (math.isfinite(max_mu) and max_mu > 0.0):
        max_mu = 1.0
    if not (math.isfinite(max_k) and max_k >= 0.0):
        max_k = max_mu
    phi_floor = max(floor, _EPS / max(max_mu, max_k, 1.0))

    if phi_hi <= p_start or phi_hi <= phi_floor:
        best_ll, best_rho = prof(p_start)
        return best_rho, p_start, best_ll

    lo_bound = max(p_start, phi_floor)
    sqrt_tol = math.sqrt(fit_tol)

    best_ll = -math.inf
    best_rho = rate_hint
    best_phi = p_start

    def _note(phi_v: float, ll_v: float, rho_v: float) -> None:
        nonlocal best_ll, best_rho, best_phi
        if ll_v > best_ll:
            best_ll, best_rho, best_phi = ll_v, rho_v, phi_v

    def _brent_refine(
        lo_p: float,
        hi_p: float,
        x0_p: float | None = None,
        fx0: float | None = None,
        rx0: float | None = None,
    ) -> None:
        """Brent's 1-D parabolic/golden maximizer in log-dispersion space."""
        if not (hi_p > lo_p):
            return
        a, b = math.log(lo_p), math.log(hi_p)
        cg = 0.3819660112501051  # (3 - sqrt(5)) / 2
        if x0_p is not None and fx0 is not None and rx0 is not None and lo_p < x0_p < hi_p:
            x = math.log(x0_p)
            fx, rx = fx0, rx0
        else:
            x = a + cg * (b - a)
            fx, rx = prof(math.exp(x))
        _note(math.exp(x), fx, rx)
        w_u = v_u = x
        fw = fv = fx
        d = 0.0
        e = 0.0
        for _ in range(32):
            xm = 0.5 * (a + b)
            tol1 = 1.0e-5 * max(abs(x), 1.0)
            tol2 = 2.0 * tol1
            if abs(x - xm) <= tol2 - 0.5 * (b - a):
                break
            use_golden = True
            if abs(e) > tol1:
                r = (x - w_u) * (fx - fv)
                q = (x - v_u) * (fx - fw)
                p = (x - v_u) * q - (x - w_u) * r
                q = 2.0 * (q - r)
                if q > 0.0:
                    p = -p
                else:
                    q = -q
                etemp = e
                e = d
                if abs(p) < abs(0.5 * q * etemp) and p > q * (a - x) and p < q * (b - x):
                    d = p / q
                    u = x + d
                    if (u - a) < tol2 or (b - u) < tol2:
                        d = tol1 if x < xm else -tol1
                    use_golden = False
            if use_golden:
                e = (a - x) if x >= xm else (b - x)
                d = cg * e
            u = x + d if abs(d) >= tol1 else (x + tol1 if d > 0.0 else x - tol1)
            fu, ru = prof(math.exp(u))
            _note(math.exp(u), fu, ru)
            if fu >= fx:
                if u >= x:
                    a = x
                else:
                    b = x
                v_u, fv = w_u, fw
                w_u, fw = x, fx
                x, fx = u, fu
            else:
                if u < x:
                    a = u
                else:
                    b = u
                if fu >= fw or w_u == x:
                    v_u, fv = w_u, fw
                    w_u, fw = u, fu
                elif fu >= fv or v_u == x or v_u == w_u:
                    v_u, fv = u, fu

    def _golden_refine(lo_p: float, hi_p: float) -> None:
        if not (hi_p > lo_p):
            return
        lo, hi = math.log(lo_p), math.log(hi_p)
        width = sqrt_tol * max(hi - lo, 1.0)
        gr = (math.sqrt(5.0) - 1.0) / 2.0
        c = hi - gr * (hi - lo)
        d = lo + gr * (hi - lo)
        fc, rc = prof(math.exp(c))
        fd, rd = prof(math.exp(d))
        while hi - lo > width:
            if fc >= fd:
                hi, d, fd, rd = d, c, fc, rc
                c = hi - gr * (hi - lo)
                fc, rc = prof(math.exp(c))
            else:
                lo, c, fc, rc = c, d, fd, rd
                d = lo + gr * (hi - lo)
                fd, rd = prof(math.exp(d))
        for lp, lv, lr in ((c, fc, rc), (d, fd, rd)):
            _note(math.exp(lp), lv, lr)

    # Fast local warm-start for intermediate ECM steps (exact polish runs with fast_refine=False).
    if fast_refine and warm_start and phi_init is not None and math.isfinite(phi_init):
        # Boundary optimum at phi_hi (common when background dispersion saturates at phi=1.0).
        if phi_init >= phi_hi * math.exp(-sqrt_tol) and phi_hi > lo_bound:
            v_hi = prof(phi_hi)
            _note(phi_hi, v_hi[0], v_hi[1])
            p_in = max(lo_bound, phi_hi * math.exp(-0.5 * sqrt_tol))
            v_in = prof(p_in)
            _note(p_in, v_in[0], v_in[1])
            if v_hi[0] >= v_in[0]:
                p_far = max(lo_bound, phi_hi * math.exp(-0.25 * scan_step))
                if p_far < p_in:
                    v_far = prof(p_far)
                    _note(p_far, v_far[0], v_far[1])
                    if v_in[0] >= v_far[0]:
                        return best_rho, best_phi, best_ll
                else:
                    return best_rho, best_phi, best_ll
        # Interior warm-start: try a narrow 3-point bracket around phi_init before scanning the grid.
        elif lo_bound < phi_init < phi_hi:
            h = 0.15
            p_l = max(lo_bound, phi_init * math.exp(-h))
            p_r = min(phi_hi, phi_init * math.exp(h))
            vc = prof(phi_init)
            _note(phi_init, vc[0], vc[1])
            vl = prof(p_l) if p_l < phi_init else (-math.inf, 0.0)
            if p_l < phi_init:
                _note(p_l, vl[0], vl[1])
            vr = prof(p_r) if p_r > phi_init else (-math.inf, 0.0)
            if p_r > phi_init:
                _note(p_r, vr[0], vr[1])
            if p_l < phi_init < p_r and vc[0] >= vl[0] and vc[0] >= vr[0]:
                _brent_refine(p_l, p_r, x0_p=phi_init, fx0=vc[0], rx0=vc[1])
                return best_rho, best_phi, best_ll
            if p_r == phi_hi and vr[0] >= vc[0] and vc[0] >= vl[0]:
                p_in = max(phi_init, phi_hi * math.exp(-0.5 * sqrt_tol))
                v_in = prof(p_in)
                _note(p_in, v_in[0], v_in[1])
                if vr[0] >= v_in[0]:
                    return best_rho, best_phi, best_ll
                _brent_refine(phi_init, phi_hi, x0_p=p_in, fx0=v_in[0], rx0=v_in[1])
                return best_rho, best_phi, best_ll

    # Evaluate the p_start boundary before the global grid / lattice search.
    ll_start, rho_start = prof(p_start)
    _note(p_start, ll_start, rho_start)

    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        mu = pooled * S
        mu_norm = mu / max_mu
        sum_norm = float(np.dot(w, mu_norm * mu_norm))
        se_scale = (
            1.0 / (max_mu * math.sqrt(sum_norm))
            if (math.isfinite(sum_norm) and sum_norm > _TINY)
            else 1.0
        )
        sum_wmu2 = (max_mu * max_mu) * sum_norm
        phi_mom = 0.0
        if math.isfinite(sum_wmu2) and sum_wmu2 > _TINY:
            if k_frac_adj is None:
                frac = k - np.floor(k)
                mom_num = float(np.dot(w, (k - mu) ** 2 - k + frac * (1.0 - frac)))
            else:
                mom_num = float(np.dot(w, (k - mu) ** 2 + k_frac_adj))
            if math.isfinite(mom_num) and mom_num > 0.0:
                phi_mom = mom_num / sum_wmu2

    if p_start > 0.0:
        g_lo = p_start
    else:
        natural_lo = min(se_scale, 1.0 / max(max_mu, 1.0), phi_hi) * math.exp(-scan_step)
        g_lo = min(max(natural_lo, phi_floor), phi_hi)

    if phi_hi > g_lo:
        u_hi = math.log(phi_hi / g_lo)
        n_cells = max(int(math.ceil(u_hi / scan_step)), 1)
        grid_list = list(g_lo * np.exp(np.linspace(0.0, u_hi, n_cells + 1)))
    else:
        grid_list = [phi_hi]

    if lo_bound < phi_mom < phi_hi:
        grid_list.append(phi_mom)
        if phi_mom < g_lo:
            left_mom = max(lo_bound, phi_mom * math.exp(-scan_step))
            if left_mom < phi_mom:
                grid_list.append(left_mom)

    grid = np.unique(np.asarray(grid_list, dtype=np.float64))

    # Warm-started local bracket snapped directly onto the exact global `grid` lattice:
    # avoids evaluating all 20–40 grid nodes while landing on the exact same bracket as a full scan.
    if warm_start and phi_init is not None and math.isfinite(phi_init) and phi_init > 0.0 and grid.size >= 3:
        center_idx = int(np.searchsorted(grid, phi_init))
        if center_idx >= grid.size:
            center_idx = grid.size - 1
        elif center_idx > 0 and abs(math.log(grid[center_idx - 1]) - math.log(phi_init)) < abs(
            math.log(grid[center_idx]) - math.log(phi_init)
        ):
            center_idx -= 1
        evals: dict[int, tuple[float, float]] = {}

        def _ev(idx: int) -> tuple[float, float]:
            if idx not in evals:
                evals[idx] = prof(float(grid[idx]))
            return evals[idx]

        bi = center_idx
        v_bi = _ev(bi)
        # Walk locally uphill along the exact global grid up to 4 steps until strictly bracketed.
        for _ in range(4):
            v_l = _ev(bi - 1) if bi > 0 else (-math.inf, 0.0)
            v_r = _ev(bi + 1) if bi + 1 < grid.size else (-math.inf, 0.0)
            if v_bi[0] >= v_l[0] and v_bi[0] >= v_r[0]:
                _note(float(grid[bi]), v_bi[0], v_bi[1])
                if bi == 0:
                    p_left = float(grid[0]) * math.exp(-scan_step)
                    if p_left > lo_bound and v_bi[0] > best_ll:
                        break  # let full path step left from grid[0]
                    lo_p = max(lo_bound, p_left)
                else:
                    lo_p = float(grid[bi - 1])
                hi_p = float(grid[min(grid.size - 1, bi + 1)])
                if fast_refine:
                    _brent_refine(
                        lo_p,
                        hi_p,
                        x0_p=float(grid[bi]) if lo_p < float(grid[bi]) < hi_p else None,
                        fx0=v_bi[0],
                        rx0=v_bi[1],
                    )
                else:
                    _golden_refine(lo_p, hi_p)
                return best_rho, best_phi, best_ll
            if v_l[0] > v_r[0]:
                bi, v_bi = bi - 1, v_l
            else:
                bi, v_bi = bi + 1, v_r

    vals = [prof(float(p)) for p in grid]
    bi = int(np.argmax([x[0] for x in vals]))

    # Step left from the grid floor if the optimum sits at the left edge above p_start
    while bi == 0 and vals[0][0] > best_ll:
        p_left = float(grid[0]) * math.exp(-scan_step)
        if p_left <= lo_bound:
            break
        v_left = prof(p_left)
        grid = np.concatenate(([p_left], grid))
        vals.insert(0, v_left)
        if v_left[0] > vals[1][0]:
            bi = 0
        else:
            bi = 1
            break

    _note(float(grid[bi]), vals[bi][0], vals[bi][1])

    if grid.size >= 2:
        if bi > 0:
            lo_p = float(grid[bi - 1])
        else:
            lo_p = max(lo_bound, float(grid[0]) * math.exp(-scan_step))
        hi_p = float(grid[min(grid.size - 1, bi + 1)])
        if fast_refine:
            _brent_refine(
                lo_p,
                hi_p,
                x0_p=float(grid[bi]) if lo_p < float(grid[bi]) < hi_p else None,
                fx0=vals[bi][0],
                rx0=vals[bi][1],
            )
        else:
            _golden_refine(lo_p, hi_p)
    return best_rho, best_phi, best_ll


def _min_captured_rate(rho: float, phi: float) -> float:
    """Lower bound on captured rate ``rho_c`` strictly above the background's own spread ``exp(sigma) * rho``."""
    return math.nextafter(rho * math.exp(math.sqrt(math.log1p(phi))), math.inf)


def _run_ecm(
    k: np.ndarray,
    S: np.ndarray,
    w: np.ndarray,
    rho0: float,
    phi0: float,
    rc0: float,
    pc0: float,
    *,
    n_threads: int,
    pool: CaptureLawPool | None = None,
) -> tuple[_Law, float]:
    """Run monotone 2-NB ECM from one deterministic start and return ``(law, loglik)``."""
    c_cal, c_land = CONSTANTS.calibration, CONSTANTS.landscape
    mass_floor = float(c_cal.mass_floor)
    phi_max = math.exp(float(c_land.capture_background_max_log_dispersion))
    max_steps = int(c_land.capture_fit_max_steps)
    tol = float(c_land.capture_fit_tolerance)
    mid_share_tol = 1.0e-12
    n_rows = k.size

    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        max_k = float(np.max(k)) if n_rows else 0.0
        max_S = float(np.max(S)) if n_rows else 0.0
        frac = k - np.floor(k)
        k_frac_adj = frac * (1.0 - frac) - k
    precomputed = (max_k, max_S, k_frac_adj)

    # Pre-allocate reusable row buffers so ECM avoids repeated multi-MB mmap/munmap page faults.
    la = np.empty(n_rows, dtype=np.float64)
    lb = np.empty(n_rows, dtype=np.float64)
    cla = np.empty(n_rows, dtype=np.float64)
    clb = np.empty(n_rows, dtype=np.float64)
    w_cap = np.empty(n_rows, dtype=np.float64)
    w_bg = np.empty(n_rows, dtype=np.float64)
    cwc = np.empty(n_rows, dtype=np.float64)
    cwb = np.empty(n_rows, dtype=np.float64)

    rho = rho0
    phi = max(min(phi0, 1.0), 0.0)
    rho_c = max(rc0, _min_captured_rate(rho, phi))
    phi_c = max(min(pc0, phi_max), phi)
    prev_ll = -math.inf
    converged = False
    exact_phase = False
    share = 0.0
    step = 0
    # The final accepted E-step already supplies all quantities for the next iteration.
    _log_nb_rows(k, S, rho, phi, interp_k=True, n_threads=n_threads, pool=pool, out=la)
    _log_nb_rows(k, S, rho_c, phi_c, interp_k=True, n_threads=n_threads, pool=pool, out=lb)
    share = float(captured_share(la, lb, w, n_threads, pool=pool, tol=mid_share_tol))
    if share <= 0.0:
        ll = float(np.dot(w, la))
        w_cap.fill(0.0)
        np.copyto(w_bg, w)
    else:
        ll, w_cap, w_bg = responsibilities(
            la, lb, w, share, n_threads, pool=pool, out_cap=w_cap, out_bg=w_bg
        )
    for step in range(1, max_steps + 1):
        if share <= mass_floor:
            if not exact_phase and share > 0.0:
                exact_phase = True
                share = float(captured_share(la, lb, w, n_threads, pool=pool, tol=0.0, share_init=share))
                if share <= mass_floor:
                    converged = True
                    break
                ll, w_cap, w_bg = responsibilities(
                    la, lb, w, share, n_threads, pool=pool, out_cap=w_cap, out_bg=w_bg
                )
            else:
                converged = True
                break
        if step >= 2 and abs(ll - prev_ll) <= tol * max(abs(ll), 1.0):
            if not exact_phase:
                # Verify optimality with exact golden-section & 53-bit captured_share polish.
                exact_phase = True
                if share > 0.0:
                    share = float(
                        captured_share(la, lb, w, n_threads, pool=pool, tol=0.0, share_init=share)
                    )
                    if share <= 0.0:
                        ll = float(np.dot(w, la))
                        w_cap.fill(0.0)
                        np.copyto(w_bg, w)
                    else:
                        ll, w_cap, w_bg = responsibilities(
                            la, lb, w, share, n_threads, pool=pool, out_cap=w_cap, out_bg=w_bg
                        )
            else:
                converged = True
                break
        prev_ll = ll
        use_warm = step >= 2
        use_fast = not exact_phase
        sh_tol = mid_share_tol if use_fast else 0.0

        # M-step background (unimodal: 0 <= phi_bg <= min(1.0, phi_c))
        if float(w_bg.sum()) > _TINY:
            new_rho, new_phi, _ = _fit_nb_2nb(
                k,
                S,
                w_bg,
                rho_init=rho,
                phi_lo=0.0,
                phi_hi=min(1.0, phi_c),
                n_threads=n_threads,
                pool=pool,
                phi_init=phi,
                warm_start=use_warm,
                fast_refine=use_fast,
                precomputed=precomputed,
            )
            if new_rho * math.exp(math.sqrt(math.log1p(new_phi))) < rho_c:
                _log_nb_rows(
                    k, S, new_rho, new_phi, interp_k=True, n_threads=n_threads, pool=pool, out=cla
                )
                csh = float(
                    captured_share(cla, lb, w, n_threads, pool=pool, tol=sh_tol, share_init=share)
                )
                if csh <= 0.0:
                    cll = float(np.dot(w, cla))
                    cwc.fill(0.0)
                    np.copyto(cwb, w)
                else:
                    cll, cwc, cwb = responsibilities(
                        cla, lb, w, csh, n_threads, pool=pool, out_cap=cwc, out_bg=cwb
                    )
                if cll >= ll:
                    rho, phi, share, ll = new_rho, new_phi, csh, cll
                    la, cla = cla, la
                    w_cap, cwc = cwc, w_cap
                    w_bg, cwb = cwb, w_bg
                    if share <= mass_floor:
                        if not exact_phase and share > 0.0:
                            exact_phase = True
                            share = float(
                                captured_share(
                                    la, lb, w, n_threads, pool=pool, tol=0.0, share_init=share
                                )
                            )
                            if share <= mass_floor:
                                converged = True
                                break
                            ll, w_cap, w_bg = responsibilities(
                                la, lb, w, share, n_threads, pool=pool, out_cap=w_cap, out_bg=w_bg
                            )
                        else:
                            converged = True
                            break

        # M-step captured (monotone domain: phi <= phi_c <= phi_max)
        if float(w_cap.sum()) > _TINY:
            new_rc, new_pc, _ = _fit_nb_2nb(
                k,
                S,
                w_cap,
                rho_init=rho_c,
                phi_lo=phi,
                phi_hi=phi_max,
                n_threads=n_threads,
                pool=pool,
                phi_init=phi_c,
                warm_start=use_warm,
                fast_refine=use_fast,
                precomputed=precomputed,
            )
            cand_rc = max(new_rc, _min_captured_rate(rho, phi))
            _log_nb_rows(
                k, S, cand_rc, new_pc, interp_k=True, n_threads=n_threads, pool=pool, out=clb
            )
            csh = float(
                captured_share(la, clb, w, n_threads, pool=pool, tol=sh_tol, share_init=share)
            )
            if csh <= 0.0:
                cll = float(np.dot(w, la))
                cwc.fill(0.0)
                np.copyto(cwb, w)
            else:
                cll, cwc, cwb = responsibilities(
                    la, clb, w, csh, n_threads, pool=pool, out_cap=cwc, out_bg=cwb
                )
            if csh > 0.0 and cll >= ll:
                rho_c, phi_c, ll, share = cand_rc, new_pc, cll, csh
                lb, clb = clb, lb
                w_cap, cwc = cwc, w_cap
                w_bg, cwb = cwb, w_bg

    # Final exact-precision polish on captured_share so the returned share and responsibilities
    # achieve full 53-bit precision identical to unrelaxed bisection.
    if share > 0.0:
        exact_sh = float(captured_share(la, lb, w, n_threads, pool=pool, tol=0.0, share_init=share))
        if exact_sh <= 0.0:
            share, ll = 0.0, float(np.dot(w, la))
            w_cap.fill(0.0)
            np.copyto(w_bg, w)
        else:
            share = exact_sh
            ll, w_cap, w_bg = responsibilities(
                la, lb, w, share, n_threads, pool=pool, out_cap=w_cap, out_bg=w_bg
            )

    phi_cap_eff = max(phi_c, phi)
    bg_count = float(np.dot(w_bg, k))
    with np.errstate(over="ignore", divide="ignore"):
        fold = float(max(rho_c / rho, 1.0)) if rho > 0.0 else math.inf
    law = _Law(
        rho,
        _size_from_phi(phi),
        share,
        fold,
        _size_from_phi(phi_cap_eff),
        step,
        converged,
        bg_count,
        rho_c,
    )
    return law, ll


def _fit_law(
    k: np.ndarray,
    S: np.ndarray,
    w: np.ndarray,
    *,
    n_threads: int = 1,
    pool: CaptureLawPool | None = None,
) -> tuple[_Law | None, float, float]:
    """Fit the two-regime 2-NB law from one continuous tapered start and the free-dispersion 1-NB rival."""
    if pool is None:
        with CaptureLawPool(n_threads) as owned:
            return _fit_law(k, S, w, n_threads=n_threads, pool=owned)
    c_cal, c_land = CONSTANTS.calibration, CONSTANTS.landscape
    half_fragment = float(c_cal.background_rate_shape)
    opp_floor = float(c_cal.opportunity_floor)
    phi_max = math.exp(float(c_land.capture_background_max_log_dispersion))
    max_steps = int(c_land.capture_fit_max_steps)

    total_k = float(w @ k)
    total_S = float(w @ S)
    if total_k < half_fragment or total_S <= opp_floor:
        return None, 0.0, 0.0
    rates = k / S
    order = np.argsort(rates, kind="mergesort")
    pooled = total_k / total_S

    # Background start: lower half of exposure, linearly tapered to zero at the pooled rate so a captured majority
    # occupying the median cannot bias the start and no tied rate group flips discontinuously across the mean.
    low, lw = _half_rows(order, rates, w, S)
    lw *= np.maximum(0.0, 1.0 - rates[low] / pooled)
    low_k = float(lw @ k[low])
    low_S = float(lw @ S[low])
    # Avoid switching discontinuously between two starts at half a fragment.
    rho0 = phi0 = 0.0
    if low_k > 0.0 and low_S > opp_floor:
        rho0, phi0, _ = _fit_nb_2nb(
            k[low],
            S[low],
            lw,
            rho_init=low_k / low_S,
            phi_lo=0.0,
            phi_hi=1.0,
            n_threads=n_threads,
            pool=pool,
        )
    if low_k < half_fragment or not (low_S > opp_floor):
        seed = _weighted_one_sided_rate(k, S, w)
        seed = seed if math.isfinite(seed) and seed > 0.0 else pooled
        alpha = low_k / half_fragment if low_S > opp_floor else 0.0
        rho0 = alpha * rho0 + (1.0 - alpha) * seed
        phi0 *= alpha
    if not (math.isfinite(rho0) and rho0 > 0.0):
        return None, 0.0, 0.0

    r_h0, p_h0, _ = _fit_nb_2nb(
        k,
        S,
        w,
        rho_init=rho0,
        phi_lo=0.0,
        phi_hi=phi_max,
        n_threads=n_threads,
        pool=pool,
    )

    # Captured start: upper half of fractional count support, tapered continuously above one e-fold (math.e * rho0,
    # the 1-nat start heuristic above the background rate) and blended smoothly into all positive rows when thin.
    positive = order[k[order] > 0.0][::-1]
    counted = w * np.minimum(k / half_fragment, 1.0)
    high, hw = _half_rows(positive, rates, counted)
    hw *= np.maximum(0.0, 1.0 - math.e * rho0 / rates[high])
    missing = half_fragment - float(hw.sum())
    if missing > 0.0:
        counted *= missing / float(counted.sum())
        counted[high] += hw
        high, hw = positive, counted[positive]
    else:
        keep = hw > 0.0
        high, hw = high[keep], hw[keep]
    del order, rates, counted, positive, low, lw

    rc_nb, pc_nb, _ = _fit_nb_2nb(
        k[high],
        S[high],
        hw,
        rho_init=rho0,
        phi_lo=phi0,
        phi_hi=phi_max,
        n_threads=n_threads,
        pool=pool,
    )

    law, _ = _run_ecm(k, S, w, rho0, phi0, rc_nb, pc_nb, n_threads=n_threads, pool=pool)
    if not law.converged and law.n_steps == max_steps:
        logger.warning(
            "calibration: the capture law stopped at its %d-step budget before its tolerance",
            max_steps,
        )
    return law, r_h0, p_h0


def _vuong_z(delta: np.ndarray, w: np.ndarray) -> float:
    """Linear-weight self-normalized Vuong statistic ``sum(w * delta) / sqrt(sum(w * delta^2))``."""
    num = float(np.dot(w, delta))
    den2 = float(np.dot(w, delta * delta))
    if den2 <= _TINY:
        return 0.0
    return num / math.sqrt(den2)


def _two_regimes(
    law: _Law,
    r_h0: float,
    phi_h0: float,
    k_rows: np.ndarray,
    S_rows: np.ndarray,
    w_rows: np.ndarray,
    n_threads: int,
    pool: CaptureLawPool | None = None,
) -> bool:
    """Library test: 3-df Schwarz BIC and dual linear-weight Vuong ``min(Z_vuong, Z_elev) > sqrt(3 * log W)``."""
    mass_floor = float(CONSTANTS.calibration.mass_floor)
    W = float(w_rows.sum())
    log_w = math.log(max(W, 2.0))
    bic3 = 1.5 * log_w
    thr3 = math.sqrt(3.0 * log_w)

    phi_bg = (1.0 / law.size) if (math.isfinite(law.size) and law.size > 0.0) else 0.0
    phi_c = max(
        (1.0 / law.shape) if (math.isfinite(law.shape) and law.shape > 0.0) else 0.0,
        phi_bg,
    )

    l0 = _log_nb_rows(k_rows, S_rows, r_h0, phi_h0, interp_k=True, n_threads=n_threads, pool=pool)
    la1 = _log_nb_rows(
        k_rows, S_rows, law.rate, phi_bg, interp_k=True, n_threads=n_threads, pool=pool
    )
    cap_rate = law.captured_rate if law.captured_rate is not None else law.rate * law.fold
    lb1 = _log_nb_rows(
        k_rows, S_rows, cap_rate, phi_c, interp_k=True, n_threads=n_threads, pool=pool
    )

    sh = law.share
    if sh >= 1.0:
        l1 = lb1
    elif sh > mass_floor:
        l1 = np.logaddexp(math.log1p(-sh) + la1, math.log(sh) + lb1)
    else:
        l1 = l0

    delta_0 = l1 - l0
    delta_b = l1 - la1
    spread = math.exp(math.sqrt(math.log1p(phi_bg)))
    elev = k_rows > spread * law.rate * S_rows
    delta_b_elev = np.where(elev, delta_b, np.minimum(delta_b, 0.0))

    dLL = float(np.dot(w_rows, delta_0))
    if not (dLL > bic3):
        return False
    if not _vuong_z(delta_b_elev, w_rows) > thr3:
        return False
    return _vuong_z(delta_0, w_rows) > thr3


def _read(
    law: _Law,
    k: np.ndarray,
    S: np.ndarray,
    allowed: np.ndarray,
    n_threads: int = 1,
    *,
    pool: CaptureLawPool | None = None,
) -> np.ndarray:
    """Strictly monotone evidence-weighted arithmetic object reading under the 2-NB law."""
    opp_floor = float(CONSTANTS.calibration.opportunity_floor)
    floor = float(CONSTANTS.calibration.rate_log_floor)
    out = np.ones(k.size, dtype=np.float64)
    phi_bg = (1.0 / law.size) if (math.isfinite(law.size) and law.size > 0.0) else 0.0
    spread = math.exp(math.sqrt(math.log1p(phi_bg)))
    active = np.flatnonzero(allowed & (S > opp_floor) & np.isfinite(k) & (k > 0.0))
    idx = active[k[active] > spread * law.rate * S[active]]
    if idx.size == 0 or law.share <= 0.0:
        return out
    ka, Sa = k[idx], S[idx]
    mean = law.rate * Sa
    log_a = np.maximum(
        _log_nb_rows(ka, Sa, law.rate, phi_bg, interp_k=False, n_threads=n_threads, pool=pool),
        _log_nb_rows(
            ka, Sa, spread * law.rate, 0.0, interp_k=False, n_threads=n_threads, pool=pool
        ),
    )
    phi_c = max(
        (1.0 / law.shape) if (math.isfinite(law.shape) and law.shape > 0.0) else 0.0,
        phi_bg,
    )
    fold = float(law.fold)
    log_b = _log_nb_rows(
        ka, Sa, law.rate * fold, phi_c, interp_k=False, n_threads=n_threads, pool=pool
    )
    with np.errstate(under="ignore", over="ignore"):
        gain = np.maximum(log_b - log_a, 0.0)
        moved = np.where(
            gain > 0.0,
            law.share
            * -np.expm1(-gain)
            / np.maximum((1.0 - law.share) * np.exp(-gain) + law.share, _TINY),
            0.0,
        )
    a_eff = _size_from_phi(phi_c)
    if not math.isfinite(a_eff):
        c_cap = np.full(ka.size, max(fold, 1.0), dtype=np.float64)
    elif a_eff > 1.0:
        c_cap = (1.0 + phi_c * ka) / np.maximum(1.0 / fold + phi_c * mean, floor)
    else:
        c_cap = (a_eff + ka) / np.maximum(a_eff / fold + mean, floor)
    out[idx] = 1.0 + moved * np.maximum(c_cap - 1.0, 0.0)
    return out


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> float | None:
    """Lower weighted median (50% breakdown point, 0 parameters); ``None`` if no positive weight."""
    m = np.isfinite(values) & np.isfinite(weights) & (weights > 0.0)
    if not np.any(m):
        return None
    v, w = values[m], weights[m]
    order = np.argsort(v)
    w = w[order]
    c = np.cumsum(w, dtype=np.float64)
    half = 0.5 * c[-1]
    idx = int(np.searchsorted(c, half))

    # Bound rounding in both the prefix and half the total. For nonnegative
    # weights, each addition has unit roundoff eps/2. Express the combined
    # bound against the computed total and use it only to detect ambiguity.
    n_eps = w.size * np.finfo(np.float64).eps
    error = c[-1] * n_eps / (1.0 - n_eps)
    if c[idx] - half <= error or (idx > 0 and half - c[idx - 1] <= error):
        # Compare prefix minus suffix in ONE accurate sum. Separately rounded
        # sums can erase a small majority. The first nonnegative balance wins.
        lo = int(np.searchsorted(c, half - error))
        hi = min(w.size - 1, int(np.searchsorted(c, half + error, side="right")))
        while lo < hi:
            mid = (lo + hi) // 2
            balance = math.fsum(chain(w[: mid + 1], map(neg, w[mid + 1 :])))
            if balance >= 0.0:
                hi = mid
            else:
                lo = mid + 1
        idx = lo
    return float(v[order[idx]])


def _library_weights(
    exon: np.ndarray,
    resolved: np.ndarray,
    k: np.ndarray,
    obs: np.ndarray,
    efficiency: np.ndarray,
) -> tuple[float, float, float, np.ndarray]:
    """Library weight ``w = D / max(A, T - A)`` and per-region captured RNA weights ``a_r``."""
    ok = exon & resolved & np.isfinite(k) & (k >= 0.0) & np.isfinite(obs)
    n_r = np.where(ok, np.maximum(obs - k, 0.0), 0.0)
    T = float(n_r.sum())
    if T <= 0.0:
        return 0.0, 0.0, 0.0, np.zeros_like(n_r)
    gain = np.where(efficiency > 1.0, 1.0 - 1.0 / np.maximum(efficiency, 1.0), 0.0)
    a_r = n_r * gain
    A = float(a_r.sum())
    if A <= 0.0:
        return 0.0, 0.0, 0.0, a_r
    k_safe = np.where(ok, k, 0.0)
    D = float((a_r * np.clip(k_safe - 1.0, 0.0, 1.0)).sum())
    vis = float(np.clip(D / A, 0.0, 1.0))
    rna_share = float(np.clip(A / T, 0.0, 1.0))
    w = float(np.clip(D / max(A, T - A), 0.0, 1.0))
    return w, vis, rna_share, a_r


def _genic_intervals(
    genic_r: np.ndarray,
    rid: np.ndarray,
    lo: np.ndarray,
    hi: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Assign each contiguous run of genic regions on the same reference a unique interval id ``[0, n_iv)``,
    mapping non-genic objects to ``-1``."""
    n_r = int(genic_r.size)
    if n_r == 0 or not np.any(genic_r):
        return (
            np.full(n_r, -1, dtype=np.int64),
            np.full(int(lo.size), -1, dtype=np.int64),
            0,
        )
    new_run = genic_r.copy()
    new_run[1:] &= (~genic_r[:-1]) | (rid[1:] != rid[:-1])
    iv_r = np.where(genic_r, np.cumsum(new_run, dtype=np.int64) - 1, -1)
    n_iv = int(iv_r.max()) + 1
    iv_b = np.where(iv_r[lo] >= 0, iv_r[lo], iv_r[hi])
    return iv_r, iv_b, n_iv


def _focal_outlier_candidates(
    law: _Law | None,
    r_h0: float,
    phi_h0: float,
    k_rows: np.ndarray,
    S_rows: np.ndarray,
    w_rows: np.ndarray,
    iv_rows: np.ndarray,
    n_iv: int,
    passed: bool,
    n_threads: int,
    pool: CaptureLawPool | None,
) -> tuple[list[int], np.ndarray]:
    """Identify up to two candidate focal-amplification outlier intervals (< 5% of genic objects)
    that dominate Vuong variance or captured mass, along with per-interval pooled rates."""
    w_iv = np.bincount(iv_rows, weights=w_rows, minlength=n_iv)
    k_iv = np.bincount(iv_rows, weights=w_rows * k_rows, minlength=n_iv)
    S_iv = np.bincount(iv_rows, weights=w_rows * S_rows, minlength=n_iv)
    rate_iv = np.where(S_iv > 0.0, k_iv / np.maximum(S_iv, _TINY), 0.0)
    active = w_iv > 0.0
    if int(active.sum()) < 3:
        return [], rate_iv
    W_tot = float(w_iv.sum())
    if not (W_tot > 0.0):
        return [], rate_iv
    w_share = w_iv / W_tot
    focal = active & (w_share < 0.05)
    if not np.any(focal):
        return [], rate_iv

    cands: list[int] = []
    if law is not None and law.share > float(CONSTANTS.calibration.mass_floor):
        phi_bg = (1.0 / law.size) if (math.isfinite(law.size) and law.size > 0.0) else 0.0
        phi_c = max(
            (1.0 / law.shape) if (math.isfinite(law.shape) and law.shape > 0.0) else 0.0,
            phi_bg,
        )
        cap_rate = law.captured_rate if law.captured_rate is not None else law.rate * law.fold
        l0 = _log_nb_rows(
            k_rows, S_rows, r_h0, phi_h0, interp_k=True, n_threads=n_threads, pool=pool
        )
        la1 = _log_nb_rows(
            k_rows, S_rows, law.rate, phi_bg, interp_k=True, n_threads=n_threads, pool=pool
        )
        lb1 = _log_nb_rows(
            k_rows, S_rows, cap_rate, phi_c, interp_k=True, n_threads=n_threads, pool=pool
        )
        sh = law.share
        if sh >= 1.0:
            l1 = lb1
            gamma_cap = np.ones_like(l1)
        else:
            log_b = math.log(sh) + lb1
            l1 = np.logaddexp(math.log1p(-sh) + la1, log_b)
            with np.errstate(under="ignore", over="ignore"):
                gamma_cap = np.exp(np.clip(log_b - l1, -700.0, 0.0))
        delta_0 = l1 - l0
        v2_iv = np.bincount(iv_rows, weights=w_rows * delta_0 * delta_0, minlength=n_iv)
        v2_tot = float(v2_iv.sum())
        if v2_tot > _TINY:
            v2_share = np.where(focal, v2_iv / v2_tot, -1.0)
            i_v2 = int(np.argmax(v2_share))
            thr_v2 = 0.20 if passed else 0.10
            if v2_share[i_v2] > thr_v2:
                cands.append(i_v2)

        ck_iv = np.bincount(iv_rows, weights=w_rows * gamma_cap * k_rows, minlength=n_iv)
        ck_tot = float(ck_iv.sum())
        if ck_tot > _TINY:
            ck_share = np.where(focal & (rate_iv > 3.0 * law.rate), ck_iv / ck_tot, -1.0)
            i_ck = int(np.argmax(ck_share))
            if (
                ck_share[i_ck] > 0.25
                and ck_share[i_ck] > 5.0 * w_share[i_ck]
                and i_ck not in cands
            ):
                cands.append(i_ck)

    if not passed:
        k_tot = float(k_iv.sum())
        if k_tot > _TINY:
            k_share = np.where(focal, k_iv / k_tot, -1.0)
            i_k = int(np.argmax(k_share))
            if k_share[i_k] > 0.20 and i_k not in cands:
                cands.append(i_k)
        # Also test the highest-rate focal interval (>= 10 gDNA reads) when a compact high-rate amplicon
        # inflates H0 dispersion enough to mask genome-wide capture despite holding < 20% of total gDNA.
        rate_cand = np.where(focal & (k_iv >= 10.0), rate_iv, -1.0)
        i_r = int(np.argmax(rate_cand))
        if rate_cand[i_r] > 0.0 and i_r not in cands:
            cands.append(i_r)
    return cands[:3], rate_iv


def _shrink_within_gene(
    law: _Law,
    c_r: np.ndarray,
    c_b: np.ndarray,
    k_read_r: np.ndarray,
    S_read_r: np.ndarray,
    obs_r: np.ndarray,
    vg_r: np.ndarray,
    resolved: np.ndarray,
    exon_r: np.ndarray,
    iv_r: np.ndarray,
    k_read_b: np.ndarray,
    S_read_b: np.ndarray,
    obs_b: np.ndarray,
    vg_b: np.ndarray,
    resolved_b: np.ndarray,
    lo: np.ndarray,
    hi: np.ndarray,
    iv_b: np.ndarray,
    n_iv: int,
    n_threads: int,
    pool: CaptureLawPool | None,
) -> tuple[np.ndarray, np.ndarray]:
    """Empirical-Bayes within-gene capture efficiency shrinkage (#132) for resolved low-exposure
    (``E[gDNA] < 30``) or deconvolution-unlocated (``obs > 0`` and ``var_gdna > located_var``)
    exons and ``EXON|EXON`` boundaries inside genes with at least one other captured exon.

    Gated by the exact Negative Binomial ``H_cap`` vs ``H_bg`` Bayes factor so true missing-probe
    exons stay uncaptured while short exon slivers (``B4_capchain_ba``) and RNA-masked exons
    (``B4_capsjterm_ab``, ``CACNA1I``) stop collapsing ``L_E + L_S -> L_U``.
    """
    if n_iv <= 0 or law.share <= 0.0 or not (law.rate > 0.0):
        return c_r, c_b

    floor = float(CONSTANTS.calibration.rate_log_floor)
    low_exp_threshold = 30.0
    phi_bg = (1.0 / law.size) if (math.isfinite(law.size) and law.size > 0.0) else 0.0
    spread = math.exp(math.sqrt(math.log1p(phi_bg)))
    phi_c = max(
        (1.0 / law.shape) if (math.isfinite(law.shape) and law.shape > 0.0) else 0.0,
        phi_bg,
    )
    rho_bg = float(law.rate)
    cap_rate = law.captured_rate if law.captured_rate is not None else rho_bg * float(law.fold)
    if not (cap_rate > spread * rho_bg):
        return c_r, c_b

    # Anchor exons already detected as captured by `_read`.
    is_cap_ex = exon_r & resolved & (iv_r >= 0) & (c_r > spread)
    if not np.any(is_cap_ex):
        return c_r, c_b

    n_cap_iv = np.bincount(iv_r[is_cap_ex], minlength=n_iv).astype(np.float64)
    k_cap_iv = np.bincount(iv_r[is_cap_ex], weights=k_read_r[is_cap_ex], minlength=n_iv)
    S_cap_iv = np.bincount(iv_r[is_cap_ex], weights=S_read_r[is_cap_ex], minlength=n_iv)
    obs_cap_iv = np.bincount(iv_r[is_cap_ex], weights=obs_r[is_cap_ex], minlength=n_iv)
    tot_rate_iv = np.where(S_cap_iv > 0.0, obs_cap_iv / np.maximum(S_cap_iv, floor), 0.0)

    a_eff = _size_from_phi(phi_c)
    a_prior = min(a_eff, 50.0) if math.isfinite(a_eff) else 50.0
    rho_G = (a_prior + k_cap_iv) / np.maximum(a_prior / cap_rate + S_cap_iv, floor)
    rho_G = np.maximum(rho_G, spread * rho_bg)
    c_G = np.maximum(rho_G / rho_bg, 1.0)

    # Empirical-Bayes within-gene probe-coverage prior pi_0 estimated from informative exons in captured genes.
    in_cap_gene = exon_r & resolved & (iv_r >= 0) & (n_cap_iv[np.maximum(iv_r, 0)] > 0.0)
    mu_cap_r = np.where(iv_r >= 0, rho_G[np.maximum(iv_r, 0)] * S_read_r, 0.0)
    inf_ex = in_cap_gene & (is_cap_ex | (mu_cap_r >= 3.0))
    n_inf_iv = np.bincount(iv_r[inf_ex], minlength=n_iv).astype(np.float64)
    pi_0 = float(np.clip((n_cap_iv.sum() + 1.0) / (n_inf_iv.sum() + 2.0), 0.1, 0.99))
    prior_conc = 2.0

    def _apply(
        c_out: np.ndarray,
        idx: np.ndarray,
        k_arr: np.ndarray,
        S_arr: np.ndarray,
        iv_arr: np.ndarray,
        pi_arr: np.ndarray,
    ) -> np.ndarray:
        if idx.size == 0:
            return c_out
        out = c_out.copy()
        iv_i = iv_arr[idx]
        k_i = k_arr[idx]
        S_i = S_arr[idx]
        rho_i = rho_G[iv_i]
        c_g_i = c_G[iv_i]

        # Exact Negative Binomial H_cap vs H_bg Bayes factor evaluated at k_i:
        # missing-probe exons (k_i ~ 0 with moderate/large mu_cap) yield log_bf << 0 -> p_cap <= 0.5 -> c = 1.0,
        # while short captured exon slivers (mu_cap small) yield log_bf ~ 0 -> p_cap ~ pi_G -> c ~ c_G.
        ll_cap = _log_nb_rows(
            k_i,
            np.maximum(rho_i * S_i, floor),
            1.0,
            phi_c,
            interp_k=False,
            n_threads=n_threads,
            pool=pool,
        )
        ll_bg = np.maximum(
            _log_nb_rows(
                k_i, S_i, rho_bg, phi_bg, interp_k=False, n_threads=n_threads, pool=pool
            ),
            _log_nb_rows(
                k_i, S_i, spread * rho_bg, 0.0, interp_k=False, n_threads=n_threads, pool=pool
            ),
        )
        log_bf = ll_cap - ll_bg

        logit_prior = np.log(pi_arr) - np.log1p(-pi_arr)
        logits = np.clip(logit_prior + log_bf, -500.0, 500.0)
        p_cap = 1.0 / (1.0 + np.exp(-logits))
        # Bayes decision weight w_cap = max(0, 2*p_cap - 1): exactly 0 whenever H_bg beats H_cap
        # (protecting missing-probe exons from linear 0.1 * 1000x = 100x inflation), and smoothly -> 1 as p_cap -> 1.
        w_cap = np.maximum(0.0, 2.0 * p_cap - 1.0)

        # Hierarchical within-gene exon shrinkage: once an object passes the H_cap vs H_bg Bayes factor,
        # its capture efficiency within gene G shares gene G's probe efficiency much more tightly than
        # genome-wide between-gene dispersion phi_c (a_within >= 100 prevents 2-sigma Poisson noise on
        # low-exposure exons like B4_capsjterm_ab from distorting L_E + L_S vs L_U).
        if not math.isfinite(a_eff):
            c_cap_loc = c_g_i
        else:
            a_within = max(a_eff, 100.0)
            c_cap_loc = (a_within + k_i) / np.maximum(a_within / c_g_i + rho_bg * S_i, floor)
        c_cap_o = np.maximum(c_cap_loc, 1.0)
        out[idx] = 1.0 + w_cap * np.maximum(c_cap_o - 1.0, 0.0)
        return out

    # 1. Exons: leave-one-out counts so only exons with >= 1 OTHER captured exon in the same gene shrink.
    # For empty exons (obs_r == 0), skip shrinkage whenever the gene's captured-exon total-read rate predicts
    # >= 3 total fragments (P(0 | captured) < 5%, e.g. uncaptured exons in sparse/junction panels), while still
    # shrinking ultra-short empty exons (E_tot < 3) so junction-cap pricing stays calibrated.
    n_cap_other = np.where(iv_r >= 0, n_cap_iv[np.maximum(iv_r, 0)] - is_cap_ex.astype(np.float64), 0.0)
    n_inf_other = np.where(iv_r >= 0, n_inf_iv[np.maximum(iv_r, 0)] - inf_ex.astype(np.float64), 0.0)
    e_tot_r = np.where(iv_r >= 0, tot_rate_iv[np.maximum(iv_r, 0)] * S_read_r, 0.0)
    not_empty_miss_r = (obs_r > 0.0) | (e_tot_r < 3.0)
    target_r = (
        exon_r
        & resolved
        & not_empty_miss_r
        & (iv_r >= 0)
        & (n_cap_other >= 1.0)
        & (mu_cap_r < low_exp_threshold)
    )
    idx_r = np.flatnonzero(target_r)
    if idx_r.size > 0:
        pi_r = np.clip(
            (n_cap_other[idx_r] + prior_conc * pi_0) / (n_inf_other[idx_r] + prior_conc),
            0.05,
            0.99,
        )
        c_r = _apply(c_r, idx_r, k_read_r, S_read_r, iv_r, pi_r)

    # 2. Internal EXON|EXON boundaries inside captured genes.
    e_tot_b = np.where(iv_b >= 0, tot_rate_iv[np.maximum(iv_b, 0)] * S_read_b, 0.0)
    not_empty_miss_b = (obs_b > 0.0) | (e_tot_b < 3.0)
    ee_b = exon_r[lo] & exon_r[hi] & resolved_b & not_empty_miss_b & (iv_b >= 0)
    if np.any(ee_b):
        mu_cap_b = np.where(iv_b >= 0, rho_G[np.maximum(iv_b, 0)] * S_read_b, 0.0)
        target_b = ee_b & (n_cap_iv[np.maximum(iv_b, 0)] >= 1.0) & (mu_cap_b < low_exp_threshold)
        idx_b = np.flatnonzero(target_b)
        if idx_b.size > 0:
            iv_bi = iv_b[idx_b]
            pi_b = np.clip(
                (n_cap_iv[iv_bi] + prior_conc * pi_0) / (n_inf_iv[iv_bi] + prior_conc),
                0.05,
                0.99,
            )
            c_b = _apply(c_b, idx_b, k_read_b, S_read_b, iv_b, pi_b)

    return c_r, c_b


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
    ref_id: np.ndarray,
    boundary_conserved_share: np.ndarray,
    n_threads: int = 1,
) -> CaptureReading:
    """Fit the two-regime capture law on the genic objects and return each object's capture efficiency.

    ``ref_id`` places the regions on their references; ``boundary_conserved_share`` is each boundary's conserved
    crossing opportunity, its two sides summed: the weight a boundary trains the law at is that share of its crossing
    opportunity. ``n_threads`` is the law's thread budget (0: every core); it sets no bit.
    """
    sig = np.asarray(signature, dtype=np.uint8)
    if sig.ndim != 1:
        raise ValueError(f"fit_capture_reading: signature must be 1-D; got shape {sig.shape}.")
    n_r = int(sig.shape[0])
    k_r = _validate_axis(count_region, "count_region", n_r, dtype=np.float64)
    S_r = _validate_axis(eff_region, "eff_region", n_r, dtype=np.float64)
    obs_r = _validate_axis(obs_region, "obs_region", n_r, dtype=np.float64)
    vg_r = _validate_axis(var_gdna_region, "var_gdna_region", n_r, dtype=np.float64)
    rid = _validate_axis(ref_id, "ref_id", n_r, dtype=np.int32)
    k_b = np.asarray(count_boundary, dtype=np.float64)
    if k_b.ndim != 1:
        raise ValueError(f"fit_capture_reading: count_boundary must be 1-D; got shape {k_b.shape}.")
    n_b = int(k_b.shape[0])
    S_b = _validate_axis(eff_boundary, "eff_boundary", n_b, dtype=np.float64)
    obs_b = _validate_axis(obs_boundary, "obs_boundary", n_b, dtype=np.float64)
    vg_b = _validate_axis(var_gdna_boundary, "var_gdna_boundary", n_b, dtype=np.float64)
    conserved_share = _validate_axis(
        boundary_conserved_share, "boundary_conserved_share", n_b, dtype=np.float64
    )
    lo, hi = boundary_region_indices(rid)
    if lo.size != n_b:
        raise ValueError(
            f"fit_capture_reading: {n_b} boundaries on a reference layout with {lo.size}."
        )

    c_cal = CONSTANTS.calibration
    opp_floor = float(c_cal.opportunity_floor)
    half_fragment = float(c_cal.background_rate_shape)
    k_read_r, S_read_r = effective_counts(k_r, S_r, obs_r, vg_r)
    k_read_b, S_read_b = effective_counts(k_b, S_b, obs_b, vg_b)
    resolved = S_read_r > opp_floor
    resolved_b = S_read_b > opp_floor

    def flat(
        reason: str,
        law: _Law | None = None,
        vis: float = 0.0,
        rna: float = 0.0,
    ) -> CaptureReading:
        return CaptureReading(
            efficiency_region=np.ones(n_r, dtype=np.float64),
            efficiency_boundary=np.ones(n_b, dtype=np.float64),
            resolved_region=resolved,
            saturation=1.0,
            weight=0.0,
            anchor=0.0 if law is None else float(law.rate),
            visibility_weight=float(vis),
            rna_share=float(rna),
            captured_share=0.0,
            background_size=math.inf if law is None else float(law.size),
            captured_size=math.inf,
            n_steps=0 if law is None else int(law.n_steps),
            converged=True if law is None else bool(law.converged),
            reason=reason,
        )

    coarse = coarse_type_array(sig)
    genic_r = coarse != int(RegionType.INTERGENIC)
    exon_r = coarse == int(RegionType.EXON)
    genic_b = genic_r[lo] | genic_r[hi]

    live_r = genic_r & resolved
    live_b = genic_b & resolved_b
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        conserved = np.where(
            S_b > opp_floor,
            np.clip(conserved_share / np.maximum(S_b, _TINY), 0.0, 1.0),
            0.0,
        )
    k_rows = np.concatenate([k_read_r[live_r], k_read_b[live_b]])
    S_rows = np.concatenate([S_read_r[live_r], S_read_b[live_b]])
    w_rows = np.concatenate([np.ones(int(live_r.sum()), dtype=np.float64), conserved[live_b]])
    iv_r, iv_b, n_iv = _genic_intervals(genic_r, rid, lo, hi)
    iv_rows = np.concatenate([iv_r[live_r], iv_b[live_b]])
    keep = w_rows > 0.0
    k_rows, S_rows, w_rows, iv_rows = k_rows[keep], S_rows[keep], w_rows[keep], iv_rows[keep]
    if (
        k_rows.size < 2
        or float(np.dot(w_rows, k_rows)) < half_fragment
        or float(np.dot(w_rows, S_rows)) <= opp_floor
    ):
        return flat("too little genic gDNA to read")

    # 1. Fit the 2-NB law and evaluate the library test on exact merged rows, reusing one worker pool.
    #    If a single focal-amplification outlier interval (< 5% of genic objects) blocks genome-wide capture
    #    or inflates rho_c (sitting > 4x above the clean captured mode), exclude it and refit (#83/#119).
    k_u, S_u, w_u = _merge_rows(k_rows, S_rows, w_rows)
    with CaptureLawPool(n_threads) as pool:
        law, r_h0, phi_h0 = _fit_law(k_u, S_u, w_u, n_threads=n_threads, pool=pool)
        passed = (
            law is not None
            and law.share > 0.0
            and _two_regimes(law, r_h0, phi_h0, k_u, S_u, w_u, n_threads, pool=pool)
        )
        excluded_ivs: set[int] = set()
        act_k, act_S, act_w, act_iv = k_rows, S_rows, w_rows, iv_rows
        for _ in range(3):
            cands, rate_iv = _focal_outlier_candidates(
                law, r_h0, phi_h0, act_k, act_S, act_w, act_iv, n_iv, passed, n_threads, pool
            )
            if not cands:
                break
            replaced = False
            for bad_iv in cands:
                if bad_iv in excluded_ivs:
                    continue
                m = act_iv != bad_iv
                if (
                    int(m.sum()) < 2
                    or float(np.dot(act_w[m], act_k[m])) < half_fragment
                    or float(np.dot(act_w[m], act_S[m])) <= opp_floor
                ):
                    continue
                k_u2, S_u2, w_u2 = _merge_rows(act_k[m], act_S[m], act_w[m])
                law2, r_h0_2, phi_h0_2 = _fit_law(
                    k_u2, S_u2, w_u2, n_threads=n_threads, pool=pool
                )
                passed2 = (
                    law2 is not None
                    and law2.share > 0.0
                    and _two_regimes(law2, r_h0_2, phi_h0_2, k_u2, S_u2, w_u2, n_threads, pool=pool)
                )
                if not passed2:
                    continue
                assert law2 is not None
                cap_rate2 = (
                    law2.captured_rate if law2.captured_rate is not None else law2.rate * law2.fold
                )
                # When the full fit failed, accepting a clean refit rescues genome-wide capture blocked by a
                # focal amplicon. When the full fit already passed, only drop `bad_iv` if it genuinely sits
                # > 4x above the clean captured mode (protecting sparse panels like `limits_g98_sparse`).
                if (not passed) or (rate_iv[bad_iv] > 4.0 * cap_rate2):
                    logger.info(
                        "calibration: excluded focal outlier genic interval %d (rate %.4g vs captured %.4g) "
                        "when fitting capture law",
                        bad_iv,
                        float(rate_iv[bad_iv]),
                        float(cap_rate2),
                    )
                    excluded_ivs.add(bad_iv)
                    act_k, act_S, act_w, act_iv = act_k[m], act_S[m], act_w[m], act_iv[m]
                    law, r_h0, phi_h0, passed = law2, r_h0_2, phi_h0_2, True
                    replaced = True
                    break
            if not replaced:
                break

        if law is None:
            return flat("no background gDNA rate")
        if law.share <= 0.0:
            return flat("no object departs from the background", law)
        if not passed:
            single = _Law(
                r_h0, _size_from_phi(phi_h0), 0.0, law.fold, law.shape, law.n_steps, law.converged
            )
            return flat("one dispersed background explains the gDNA", single)
        if law.bg_count < half_fragment or not math.isfinite(law.fold):
            no_bg = _Law(
                0.0, math.inf, 0.0, 1.0, math.inf, law.n_steps, law.converged, law.bg_count
            )
            return flat("no measurable uncaptured background gDNA", no_bg)

        # 2. Evidence-weighted arithmetic object reading + within-gene empirical-Bayes shrinkage (#132)
        c_r = _read(law, k_read_r, S_read_r, genic_r, n_threads=n_threads, pool=pool)
        c_b = _read(law, k_read_b, S_read_b, genic_b, n_threads=n_threads, pool=pool)
        c_r, c_b = _shrink_within_gene(
            law,
            c_r,
            c_b,
            k_read_r,
            S_read_r,
            obs_r,
            vg_r,
            resolved,
            exon_r,
            iv_r,
            k_read_b,
            S_read_b,
            obs_b,
            vg_b,
            resolved_b,
            lo,
            hi,
            iv_b,
            n_iv,
            n_threads,
            pool,
        )
    if not (np.any(c_r != 1.0) or np.any(c_b != 1.0)):
        return flat("no object departs from the background", law)

    # 3. Library weight and weighted-median saturated level
    w_raw, vis_raw, rna_raw, a_ex = _library_weights(exon_r, resolved, k_read_r, obs_r, c_r)
    if not (w_raw > 0.0):
        return flat("the gDNA is not measurable where the reads are", law, vis_raw, rna_raw)

    med = _weighted_median(c_r, a_ex)
    assert med is not None
    sat_raw = max(med, 1.0)
    saturation = math.exp(w_raw * math.log(sat_raw))
    eff_r = np.exp(w_raw * np.log(np.maximum(c_r, 1.0)))
    eff_b = np.exp(w_raw * np.log(np.maximum(c_b, 1.0)))
    if not (
        math.isfinite(saturation) and np.all(np.isfinite(eff_r)) and np.all(np.isfinite(eff_b))
    ):
        raise ValueError("fit_capture_reading: rate dynamic range overflows float64.")
    return CaptureReading(
        efficiency_region=eff_r,
        efficiency_boundary=eff_b,
        resolved_region=resolved,
        saturation=float(saturation),
        weight=float(w_raw),
        anchor=float(law.rate),
        visibility_weight=float(vis_raw),
        rna_share=float(rna_raw),
        captured_share=float(law.share),
        background_size=float(law.size),
        captured_size=float(law.shape),
        n_steps=int(law.n_steps),
        converged=bool(law.converged),
        reason="",
    )
