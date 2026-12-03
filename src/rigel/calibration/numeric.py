"""The numerical primitives several calibration layers share, with no calibration dependency (layer 0): bisection to
adjacent floats, and the mass and log-domain moments a beta distribution puts on an interval."""

from __future__ import annotations

import functools
from collections.abc import Callable

import numpy as np
from scipy.special import betainc, betaincc, betaln

from ..config import CONSTANTS

__all__ = ["beta_interval_moments", "beta_span", "bisect_to_adjacent", "log_beta_span"]


def bisect_to_adjacent(
    root_above: Callable[[float], bool], lo: float, hi: float
) -> tuple[float, float]:
    """The bracket ``(lo, hi)`` once bisection has closed it to adjacent floats, ``root_above(mid)`` saying the root
    lies above ``mid``. At adjacent floats the midpoint rounds to one end, so no iteration budget is needed."""
    while True:
        mid = 0.5 * (lo + hi)
        if not lo < mid < hi:
            return lo, hi
        if root_above(mid):
            lo = mid
        else:
            hi = mid


def beta_span(a, b, x1, x2):
    """``I_x2(a, b) − I_x1(a, b)``, the mass ``Beta(a, b)`` puts on ``[x1, x2]``, never negative. The upper tail goes
    through the complements, which keep their digits where both are near 1."""
    lower = betainc(a, b, x2) - betainc(a, b, x1)
    upper = betaincc(a, b, x1) - betaincc(a, b, x2)
    return np.maximum(np.where(betainc(a, b, x1) > 0.5, upper, lower), 0.0)


@functools.lru_cache(maxsize=16)
def _unit_leggauss(n: int, power: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Gauss–Legendre nodes and weights mapped to ``[0, 1]``, alongside the power cluster map ``t^power`` that
    resolves the integrable ``log f`` singularity at ``f → 0``."""
    xi, wi = np.polynomial.legendre.leggauss(n)
    t = 0.5 * (xi + 1.0)
    wt = 0.5 * wi
    k = float(power)
    t_pow = t**k
    wt_pow = wt * k * (t ** (k - 1.0))
    for arr in (t, wt, t_pow, wt_pow):
        arr.setflags(write=False)
    return t, wt, t_pow, wt_pow


def _log1p_minus_x(x: np.ndarray) -> np.ndarray:
    """``log(1 + x) − x`` without cancellation for small ``|x|``."""
    # Machine-epsilon boundary eps^(1/4) ≈ 1.22e-4 where the 6th-order series matches log1p(x) - x to full float64
    # mantissa (|x|^7 / 7 < 6e-29).
    cutoff = float(np.finfo(np.float64).eps) ** 0.25
    small = np.abs(x) < cutoff
    xs = np.where(small, x, 0.0)
    poly = -xs * xs * (0.5 - xs * (1.0 / 3.0 - xs * (0.25 - xs * (0.2 - xs / 6.0))))
    return np.where(small, poly, np.log1p(np.where(small, 0.0, x)) - x)


def _beta_delta_logpdf(
    a: np.ndarray, b: np.ndarray, p_star: np.ndarray, delta: np.ndarray
) -> np.ndarray:
    """``log pdf(p* + delta) − log pdf(p*)`` for ``Beta(a, b)`` with ``a ≥ 1, b ≥ 1``, formulated in offsets from the
    constrained mode ``p*`` so neither the peak nor the linear slope cancels at large counts."""
    am1 = a - 1.0
    bm1 = b - 1.0
    with np.errstate(divide="ignore", invalid="ignore"):
        x_lo = np.where(am1 > 0.0, delta / np.where(am1 > 0.0, p_star, 1.0), 0.0)
        x_hi = np.where(bm1 > 0.0, -delta / np.where(bm1 > 0.0, 1.0 - p_star, 1.0), 0.0)
        t1 = np.where(am1 > 0.0, am1 * _log1p_minus_x(x_lo), 0.0)
        t2 = np.where(bm1 > 0.0, bm1 * _log1p_minus_x(x_hi), 0.0)
        s1 = np.where(am1 > 0.0, am1 / np.where(am1 > 0.0, p_star, 1.0), 0.0)
        s2 = np.where(bm1 > 0.0, bm1 / np.where(bm1 > 0.0, 1.0 - p_star, 1.0), 0.0)
        slope = np.where(
            (am1 > 0.0) & (bm1 > 0.0),
            (am1 * (1.0 - p_star) - bm1 * p_star) / (p_star * (1.0 - p_star)),
            s1 - s2,
        )
    return t1 + t2 + slope * delta


def _beta_logpdf_deriv(a: np.ndarray, b: np.ndarray, p: np.ndarray) -> np.ndarray:
    """First derivative of ``log pdf(p)`` for ``Beta(a, b)`` with ``a ≥ 1, b ≥ 1``."""
    am1 = a - 1.0
    bm1 = b - 1.0
    with np.errstate(divide="ignore", invalid="ignore"):
        s1 = np.where(am1 > 0.0, am1 / np.where(am1 > 0.0, p, 1.0), 0.0)
        s2 = np.where(bm1 > 0.0, bm1 / np.where(bm1 > 0.0, 1.0 - p, 1.0), 0.0)
    return s1 - s2


def _beta_cutoff_delta(
    a: np.ndarray,
    b: np.ndarray,
    p_star: np.ndarray,
    bound: np.ndarray,
    target: float,
    newton_steps: int,
) -> np.ndarray:
    """Offset ``d`` between ``0`` and ``bound − p*`` where ``log pdf(p* + d) − log pdf(p*) ≤ target``, or the exact
    boundary offset ``bound − p*`` when the density stays above ``target`` (or within one local scale) to ``bound``."""
    d_max = bound - p_star
    at_bound = _beta_delta_logpdf(a, b, p_star, d_max)
    need_idx = np.flatnonzero((d_max != 0.0) & (at_bound < target))
    if need_idx.size == 0:
        return d_max

    an, bn = a[need_idx], b[need_idx]
    pn, d_maxn = p_star[need_idx], d_max[need_idx]
    am1, bm1 = an - 1.0, bn - 1.0
    d1 = _beta_logpdf_deriv(an, bn, pn)
    with np.errstate(divide="ignore", invalid="ignore"):
        d2 = -(
            np.where(am1 > 0.0, am1 / np.where(am1 > 0.0, pn, 1.0) ** 2, 0.0)
            + np.where(bm1 > 0.0, bm1 / np.where(bm1 > 0.0, 1.0 - pn, 1.0) ** 2, 0.0)
        )
    sign = np.where(d_maxn > 0.0, 1.0, -1.0)
    abs_d1 = np.maximum(-sign * d1, 0.0)
    abs_d2 = np.maximum(-d2, 0.0)
    drop = -target
    step = 2.0 * drop / (abs_d1 + np.sqrt(abs_d1 * abs_d1 + 2.0 * abs_d2 * drop))
    sub = step < np.abs(d_maxn)
    if not np.any(sub):
        return d_max

    active_idx = need_idx[sub]
    aa, ba, pa = an[sub], bn[sub], pn[sub]
    d_maxa = d_maxn[sub]
    inner = np.zeros_like(d_maxa)
    outer = d_maxa.copy()
    d = sign[sub] * step[sub]
    for _ in range(newton_steps):
        val = _beta_delta_logpdf(aa, ba, pa, d) - target
        inner = np.where(val >= 0.0, d, inner)
        outer = np.where(val < 0.0, d, outer)
        slope = _beta_logpdf_deriv(aa, ba, pa + d)
        with np.errstate(divide="ignore", invalid="ignore"):
            d_new = d - val / slope
        lo_b = np.minimum(inner, outer)
        hi_b = np.maximum(inner, outer)
        in_bracket = np.isfinite(d_new) & (d_new > lo_b) & (d_new < hi_b)
        d = np.where(in_bracket, d_new, 0.5 * (inner + outer))

    out = d_max.copy()
    out[active_idx] = outer
    return out


def _beta_mode_and_window(
    a: np.ndarray, b: np.ndarray, x1: np.ndarray, x2: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Constrained mode ``p*`` on ``[x1, x2]``, ``log pdf(p*)``, and the active-support offsets ``(d_lo, d_hi)``
    where the log-density drops by ``CONSTANTS.calibration.beta_quadrature_tail_cutoff`` for ``Beta(a, b)`` with
    ``a ≥ 1, b ≥ 1``."""
    am1, bm1 = a - 1.0, b - 1.0
    denom = am1 + bm1
    m = np.where(denom > 0.0, am1 / np.where(denom > 0.0, denom, 1.0), 0.5 * (x1 + x2))
    p_star = np.clip(m, x1, x2)
    with np.errstate(divide="ignore", invalid="ignore"):
        phi_star = (
            np.where(am1 > 0.0, am1 * np.log(np.where(am1 > 0.0, p_star, 1.0)), 0.0)
            + np.where(bm1 > 0.0, bm1 * np.log1p(-np.where(bm1 > 0.0, p_star, 0.0)), 0.0)
            - betaln(a, b)
        )
    cal = CONSTANTS.calibration
    tail_cutoff = float(cal.beta_quadrature_tail_cutoff)
    newton_steps = int(cal.beta_cutoff_newton_steps)
    d_lo = _beta_cutoff_delta(a, b, p_star, x1, tail_cutoff, newton_steps)
    d_hi = _beta_cutoff_delta(a, b, p_star, x2, tail_cutoff, newton_steps)
    return p_star, phi_star, d_lo, d_hi


def log_beta_span(a, b, x1, x2, *, nodes: int | None = None) -> np.ndarray:
    """``log(I_x2(a, b) − I_x1(a, b))``, the log mass ``Beta(a, b)`` (``a ≥ 1, b ≥ 1``) puts on ``[x1, x2]``,
    evaluated in the log domain around the constrained mode so deep tails never underflow to ``−∞``."""
    a_arr, b_arr, x1_arr, x2_arr = np.broadcast_arrays(
        np.asarray(a, np.float64),
        np.asarray(b, np.float64),
        np.clip(np.asarray(x1, np.float64), 0.0, 1.0),
        np.clip(np.asarray(x2, np.float64), 0.0, 1.0),
    )
    shape = a_arr.shape
    a_flat = a_arr.ravel()
    b_flat = b_arr.ravel()
    x1_flat = x1_arr.ravel()
    x2_flat = x2_arr.ravel()
    out = np.full(a_flat.shape, -np.inf, dtype=np.float64)
    if a_flat.size == 0:
        return out.reshape(shape)
    if not (
        np.all((a_flat >= 1.0) & (a_flat < np.inf)) and np.all((b_flat >= 1.0) & (b_flat < np.inf))
    ):
        raise ValueError("log_beta_span requires finite a >= 1 and b >= 1")
    if np.isnan(x1_flat).any() or np.isnan(x2_flat).any():
        raise ValueError("log_beta_span requires bounds that are not NaN")

    full = (x1_flat <= 0.0) & (x2_flat >= 1.0)
    out[full] = 0.0
    active_idx = np.flatnonzero((x1_flat < x2_flat) & ~full)
    if active_idx.size == 0:
        return out.reshape(shape)

    cal = CONSTANTS.calibration
    n_total = int(cal.departure_quadrature_nodes if nodes is None else nodes)
    t, wt, _, _ = _unit_leggauss(max(n_total // 2, 1), int(cal.beta_cluster_power))
    block = int(cal.beta_quadrature_block)
    for start in range(0, active_idx.size, block):
        idx = active_idx[start : start + block]
        ac, bc = a_flat[idx], b_flat[idx]
        x1c, x2c = x1_flat[idx], x2_flat[idx]
        p_star, phi_star, d_lo, d_hi = _beta_mode_and_window(ac, bc, x1c, x2c)
        d_all = np.concatenate([d_lo[:, None] * t[None, :], d_hi[:, None] * t[None, :]], axis=1)
        w_all = np.concatenate(
            [(-d_lo)[:, None] * wt[None, :], d_hi[:, None] * wt[None, :]], axis=1
        )
        dp = _beta_delta_logpdf(ac[:, None], bc[:, None], p_star[:, None], d_all)
        integral = np.sum(w_all * np.exp(dp), axis=1)
        out[idx] = np.minimum(phi_star + np.log(integral), 0.0)
    return out.reshape(shape)


def beta_interval_moments(
    a, b, zero_end: float, one_end: float, *, nodes: int | None = None
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Log mass and ``f``-coordinate moments of ``Beta(a, b)`` (``a ≥ 1, b ≥ 1``) truncated between ``zero_end`` and
    ``one_end``, with ``p(f) = zero_end + (one_end − zero_end)·f`` for ``f ∈ [0, 1]``.

    Returns ``(log_span, mean_f, mean_log_f, var_log_f)`` from one mode-anchored log-domain quadrature, clustering
    nodes toward ``f = 0`` so ``log f`` and ``(log f)²`` integrate smoothly without underflow or variance cancellation.
    """
    a_arr = np.asarray(a, np.float64).ravel()
    b_arr = np.asarray(b, np.float64).ravel()
    if a_arr.shape != b_arr.shape:
        raise ValueError(f"a {a_arr.shape} and b {b_arr.shape} must share a shape")
    x1 = min(zero_end, one_end)
    x2 = max(zero_end, one_end)
    if not (0.0 <= x1 <= 1.0 and 0.0 <= x2 <= 1.0):
        raise ValueError(f"endpoints ({zero_end}, {one_end}) must lie in [0, 1]")
    span = one_end - zero_end
    if span == 0.0:
        raise ValueError("zero_end and one_end must be distinct")
    if a_arr.size == 0:
        empty = np.empty(0, dtype=np.float64)
        return empty, empty.copy(), empty.copy(), empty.copy()
    if not (
        np.all((a_arr >= 1.0) & (a_arr < np.inf)) and np.all((b_arr >= 1.0) & (b_arr < np.inf))
    ):
        raise ValueError("beta_interval_moments requires finite a >= 1 and b >= 1")

    cal = CONSTANTS.calibration
    n_total = int(cal.departure_quadrature_nodes if nodes is None else nodes)
    t, wt, t_pow, wt_pow = _unit_leggauss(max(n_total // 2, 1), int(cal.beta_cluster_power))
    cluster_ratio = float(cal.beta_cluster_ratio)
    block = int(cal.beta_quadrature_block)
    log_abs_span = float(np.log(abs(span)))

    n_rows = a_arr.size
    log_span = np.empty(n_rows, dtype=np.float64)
    mean_f = np.empty(n_rows, dtype=np.float64)
    mean_log_f = np.empty(n_rows, dtype=np.float64)
    var_log_f = np.empty(n_rows, dtype=np.float64)

    def _subinterval(fa: np.ndarray, fb: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        length = fb - fa
        cluster = (length > 0.0) & (fa < cluster_ratio * fb)
        f_sub = np.where(
            cluster[:, None],
            fa[:, None] + length[:, None] * t_pow[None, :],
            fa[:, None] + length[:, None] * t[None, :],
        )
        w_sub = np.where(
            cluster[:, None],
            length[:, None] * wt_pow[None, :],
            length[:, None] * wt[None, :],
        )
        return f_sub, w_sub

    for start in range(0, n_rows, block):
        stop = min(start + block, n_rows)
        ab, bb = a_arr[start:stop], b_arr[start:stop]
        x1_blk = np.full_like(ab, x1)
        x2_blk = np.full_like(ab, x2)
        p_star, phi_star, d_lo, d_hi = _beta_mode_and_window(ab, bb, x1_blk, x2_blk)

        # Coordinate f = (p − zero_end) / span in [0, 1]; compare directly against the exact boundary sentinel
        # returned by _beta_cutoff_delta so float64 roundtrip in p_star + (bound - p_star) cannot miss zero_end.
        f_star = np.clip((p_star - zero_end) / span, 0.0, 1.0)
        df1 = d_lo / span
        df2 = d_hi / span
        f_lo = np.clip(f_star + np.minimum(df1, df2), 0.0, 1.0)
        f_hi = np.clip(f_star + np.maximum(df1, df2), 0.0, 1.0)
        hit_zero = (d_lo == x1 - p_star) if zero_end < one_end else (d_hi == x2 - p_star)
        f_lo = np.where(hit_zero, 0.0, f_lo)

        f_left, w_left = _subinterval(f_lo, f_star)
        f_right, w_right = _subinterval(f_star, f_hi)
        f_all = np.concatenate([f_left, f_right], axis=1)
        df_all = np.concatenate([w_left, w_right], axis=1)

        d_all = span * (f_all - f_star[:, None])
        dp = _beta_delta_logpdf(ab[:, None], bb[:, None], p_star[:, None], d_all)
        weight = df_all * np.exp(dp)
        norm = np.sum(weight, axis=1)
        log_span[start:stop] = np.minimum(phi_star + np.log(norm) + log_abs_span, 0.0)
        mean_f[start:stop] = np.clip(np.sum(weight * f_all, axis=1) / norm, 0.0, 1.0)
        with np.errstate(divide="ignore"):
            log_f = np.where(df_all > 0.0, np.log(f_all), 0.0)
        mlf = np.sum(weight * log_f, axis=1) / norm
        mean_log_f[start:stop] = mlf
        var_log_f[start:stop] = np.maximum(
            np.sum(weight * (log_f - mlf[:, None]) ** 2, axis=1) / norm, 0.0
        )

    return log_span, mean_f, mean_log_f, var_log_f
