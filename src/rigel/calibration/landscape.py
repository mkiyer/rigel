"""The landscape: the population hyperprior on one component's density, ``P(log ρ_c)``.

It is fitted from a previous solve's deconvolved mass for one component and fed to that component's ψ arm on the
re-solve. The capture reader (``capture_efficiency``) reads the post-solve Poisson-mixture NPMLE
(:func:`fit_npmle_landscape`) with continuous EM atom refinement and tests it against the converged negative-binomial
null (:func:`negbin_profile_ll_rows`). Layer 5.

The estimator is component-agnostic arithmetic on ``(count, mass, eff)``; which objects train it and what an anchor
means are the caller's. A component's density is typically a sharp mass plus a broad bump decades away (for gDNA, the
depleted level with capture lifting covered regions above it), so the estimator must resolve a spike and a wide bump
on one axis. Two rules follow: above the location floor (``CONSTANTS.landscape.located_var``) precision is a
continuous weight, never an admission threshold (:func:`_reliability`); and resolution is a population quantity, not
a measurement one (:func:`knn_widths`). Its constants are ``CONSTANTS.landscape``.
"""

from __future__ import annotations

from collections import deque
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import logging
import math
import os
import time

import numpy as np
from scipy.optimize import minimize_scalar, nnls
from scipy.special import gammaln, xlogy

from ..config import CONSTANTS
from ..native import transfer_rows as _rows
from .simplex_logodds import block_rows

logger = logging.getLogger(__name__)

#: the arm's clips, shared with the kernel arm that evaluates this prior (``psi_kernel.h``)
_EPS = float(_rows.ARM_EPS)
_LN10 = np.log(10.0)
_TINY = float(np.finfo(np.float64).tiny)
_MIX_FLOOR = math.sqrt(math.sqrt(_TINY))
_FINFO = np.finfo(np.float64)


@dataclass(frozen=True)
class DensityLandscape:
    """A fitted population gDNA-density hyperprior: ``logP`` over a natural-log rate grid, entering ψ as exact Bayes.

    ψ reads the curve at the density each cell of each slot implies, ``log ρ_c = log f_g + log M − log E`` on the
    slot's gDNA support, by linear interpolation with the ends held constant (``native/psi_kernel.h``, ``Arm``).
    ``logP`` is bare: a density in log-rate needs no Jacobian, since its conversion to linear rate cancels ψ's
    ``log σ'(λ)`` change of variable exactly, and ψ's arm adds the reference measure itself. The grid spans the
    data's support (:func:`log_rate_grid`), so the held ends act only at ψ's extreme fractions, where the prior has no
    more information."""

    log_rho: np.ndarray
    logP: np.ndarray
    n_train: int
    #: the population's own rendered density on the same grid, without the pseudo-region of ignorance
    #: (:func:`fit_landscape`); ``-inf`` where no kernel puts mass. ψ reads ``logP``.
    logP_free: np.ndarray

    def required_logodds_window(self, mass, eff) -> float:
        """The λ bracket this prior's own support demands, derived with no constant.

        ψ reads the curve at ``log ρ_i(f) = log f + log M_i − log E_i`` for ``f ∈ [σ(−L), σ(L)]``, so the prior is
        expressible at slot ``i`` only if ψ can place the slot on the landscape's floor ``ρ_floor = exp(log_rho[0])``::

            σ(−L)·M_i/E_i ≤ ρ_floor   ⇔   σ(−L) ≤ f_i := ρ_floor·E_i/M_i   ⇔   L ≥ log((1 − f_i)/f_i)

        The bracket is the maximum over the slots with mass and opportunity; for ``f_i ≪ 1`` it is the landscape's own
        log-dynamic range ``max_i log(M_i/E_i) − log ρ_floor``. A slot with ``f_i ≥ 1`` imposes nothing (``L_i ≤ 0``).

        The caller must take ``max(configured L, this)``: the configured bracket keeps the Beta(½,½) reference proper,
        and this is the fitted prior's additional demand. It is not an accuracy knob: it makes the answer independent
        of ``L``, so widening past it must change nothing.
        """
        m = np.asarray(mass, dtype=np.float64)
        e = np.asarray(eff, dtype=np.float64)
        live = (m > 0.0) & (e > 0.0)
        if not live.any():
            return 0.0
        rho_floor = float(np.exp(self.log_rho[0]))
        # f_i is a fraction, so clip into (0, 1): at f_i ≥ 1 the slot imposes nothing (L_i ≤ 0), and the lower clip
        # is a float guard, not a floor on the answer.
        f = np.clip(rho_floor * e[live] / m[live], _EPS, 1.0 - _EPS)
        return float(max(0.0, np.max(np.log1p(-f) - np.log(f))))


def log_rate_grid(mass: np.ndarray, eff: np.ndarray) -> np.ndarray:
    """The log10 rate axis: exactly the domain ψ's fitted arm can ask the curve about.

    ψ evaluates the prior at ``ρ_g = f_g·M/E`` for ``f_g ∈ (0, 1]``. The top is ``max_i log10(M_i/E_i)``: no region
    can sit above its own total density. The bottom is the resolution wall ``min_i log10(1/E_i)``: a region of
    effective length ``E`` with no gDNA says only ``ρ ≲ 1/E``, and since a zero-count kernel ``e^{−ρE}`` decreases
    monotonically, the floor is where the depleted anchor deposits its mass. Both bounds dominate every kernel centre
    ``log10(max(count, 1)/E)``, since ``count ≤ M``.

    The grid must not be padded by a kernel width: the pad would be set by the widest kernel, so one isolated region
    would stretch the span, coarsen the fixed-count grid and over-smooth the whole landscape.
    """
    lo = float(np.min(-np.log10(np.maximum(eff, _EPS))))
    hi = float(np.max(np.log10(np.maximum(mass, _EPS)) - np.log10(np.maximum(eff, _EPS))))
    if not np.isfinite(lo) or not np.isfinite(hi) or hi - lo < _EPS:
        half = 0.5 * CONSTANTS.landscape.degenerate_span_decades
        lo, hi = lo - half, lo + half
    return np.linspace(lo, hi, CONSTANTS.landscape.grid_points)


def poisson_kernels(count: np.ndarray, eff: np.ndarray, grid: np.ndarray) -> np.ndarray:
    """Per-region ``P(count | ρ·E)`` on the grid, each row normalised to unit mass; ``(n, K)``.

    At ``count = 0`` the kernel is ``e^{−ρE}``, which says "ρ is anywhere below the resolution wall"; a point-estimate
    KDE would invent a location at ``1/E`` instead.
    """
    lam = np.exp(grid * _LN10)[None, :] * eff[:, None]
    ll = count[:, None] * np.log(np.maximum(lam, _EPS)) - lam - gammaln(count[:, None] + 1.0)
    ll -= ll.max(1, keepdims=True)
    pn = np.exp(ll)
    return pn / np.maximum(pn.sum(1, keepdims=True), _EPS)


def knn_widths(centres: np.ndarray, grid_step: float) -> np.ndarray:
    """The population resolution: ``h_i = scale · dist(a_i, k-th nearest neighbour)``, ``k = √n`` and ``scale`` the
    ``CONSTANTS.landscape.knn_scale``.

    The per-region Poisson likelihood is a measurement width, ``1/(√g·ln10)`` decades on the log axis, which shrinks
    as ρ^(−1/2) and falls below one grid step where the enriched mode lives; measurement widths alone render a smooth
    bulk and a comb over the enriched band, reporting one broad mode as many. A population's resolution is how finely
    the sample resolves it, which is the nearest-neighbour spacing, and it self-corrects: fewer regions give farther
    neighbours and wider kernels. The ``grid_step`` floor is forced by the axis: a kernel narrower than one cell is a
    delta at the wrong height.

    The distance must be the true k-th-nearest-neighbour distance. The far edge of a 2k window,
    ``max(a_i − a_{i−k}, a_{i+k} − a_i)``, is systematically larger and hands the widest kernel to the most isolated
    region, smearing one observation across decades.
    """
    n = centres.size
    k = max(int(round(np.sqrt(n))), CONSTANTS.landscape.min_neighbours)
    srt = np.sort(centres)
    if n <= k:
        return np.full(n, max(float(srt[-1] - srt[0]), grid_step))
    pos = np.searchsorted(srt, centres)
    # The k+1 nearest points are a contiguous window [j, j+k] containing `pos`, so the distance is
    #     min over j in [pos−k, pos] of  max(a_pos − a_j, a_{j+k} − a_pos).
    # The first term falls and the second rises with j, so the minimum sits where `a_j + a_{j+k} − 2·a_pos` crosses
    # zero; bisection finds it exactly in O(n log k) rather than O(n·k).
    a = srt[np.minimum(pos, n - 1)]
    lo = np.maximum(pos - k, 0)
    hi = np.minimum(pos, n - 1 - k)
    j0, j1 = lo.copy(), np.maximum(hi, lo)
    while np.any(j0 < j1):
        mid = (j0 + j1) // 2
        rise = srt[mid] + srt[mid + k] - 2.0 * a >= 0.0
        j1 = np.where(rise, mid, j1)
        j0 = np.where(rise, j0, mid + 1)

    def _radius(j):
        j = np.clip(j, lo, np.maximum(hi, lo))
        return np.maximum(a - srt[j], srt[j + k] - a)

    d_k = np.minimum(_radius(j0), _radius(j0 - 1))
    return np.maximum(CONSTANTS.landscape.knn_scale * d_k, grid_step)


def _reliability(count: np.ndarray, var: np.ndarray, anchor: np.ndarray) -> np.ndarray:
    """Per-region weight ``w = ref/(v + ref)``: the irreducible share of the log-rate variance against the
    deconvolution ambiguity ``v = Var(log f_g)``.

    ``ref`` is the region's Poisson counting floor ``1/max(count, 1)`` plus the reference variance
    (``CONSTANTS.landscape.reliability_sd_decades``). A confident region keeps its mass, so a real enriched mode
    survives; a region the deconvolution could not resolve (``v ≫ ref``) collapses toward zero. The zero-count
    structural anchor carries ``w = 1``: its density is 0 for every ``f_g``, so its composition ambiguity is
    irrelevant.

    Above the location floor (``CONSTANTS.landscape.located_var``) precision enters only as this continuous weight,
    never as an admission threshold or a kernel width. At the floor it is admission: a slot whose log-count is
    uncertain by more than one nat² has no location, and the caller does not train on it. On unstranded data the
    weight separates region classes (exons against introns and intergenic) rather than enriched from depleted within
    one, so it is informative but coarse, as coarse as the reference variance sets.
    """
    v = np.maximum(np.nan_to_num(var, nan=np.inf, posinf=np.inf), 0.0)
    reference_var = (CONSTANTS.landscape.reliability_sd_decades * _LN10) ** 2
    ref = 1.0 / np.maximum(count, 1.0) + reference_var
    return np.where(anchor, 1.0, ref / (v + ref))


def estep_kernels(
    kernels: np.ndarray,
    count: np.ndarray,
    grid: np.ndarray,
    prev,
    *,
    p_prev: np.ndarray | None = None,
) -> np.ndarray:
    """The E-step on the kernels that have no location.

    A region trained at less than one fragment is centred at its resolution wall, and its Poisson kernel is flat
    below it; normalised, it spreads its mass uniformly under the wall, which is the flat-prior posterior rather than a
    population statement, and short empty regions would deposit spurious mass at high density. With the previous fit
    at hand, such a kernel is placed where the population is: ``kernel × P_prev(ρ)``, renormalised. A counted kernel
    keeps its own location, so an enriched minority cannot be competed away by the bulk. ``prev`` is ``None`` at the
    first fit, where nothing changes. No constant enters: the one-fragment floor is the estimator's own.
    """
    if prev is None and p_prev is None:
        return kernels
    m = count < 1.0
    if not m.any():
        return kernels
    if p_prev is None:
        p_prev = np.exp(
            np.interp(grid * _LN10, prev.log_rho, prev.logP, left=prev.logP[0], right=prev.logP[-1])
        )
    k = kernels[m] * p_prev[None, :]
    kernels[m] = k / np.maximum(k.sum(1, keepdims=True), _EPS)
    return kernels


def _render(count, eff, grid, prev, weights, widths) -> np.ndarray:
    """Sum the weighted kernels, each widened to the population resolution, into an unnormalised density.

    Convolution is linear, so the kernels are grouped by width (``CONSTANTS.landscape.width_bins`` groups) and each
    group's sum is convolved once. The kernels are built and summed a row tile at a time
    (``simplex_logodds.block_rows``), so the training set never exists as an ``(n, K)`` matrix. Each row joins its
    group's sum in row order whatever the tile height, so the tile height sets the working set and changes no bit.
    """
    n_bins = CONSTANTS.landscape.width_bins
    step = float(grid[1] - grid[0])
    boundaries = np.quantile(widths, np.linspace(0.0, 1.0, n_bins + 1))
    # the bin of each width: the last bin includes its upper boundary, every other bin excludes it
    bin_of = np.clip(np.searchsorted(boundaries, widths, side="right") - 1, 0, n_bins - 1)
    sums = np.zeros((n_bins, grid.size))
    rows = block_rows(grid.size, sums.itemsize)
    p_prev = (
        None
        if prev is None
        else np.exp(
            np.interp(grid * _LN10, prev.log_rho, prev.logP, left=prev.logP[0], right=prev.logP[-1])
        )
    )
    for r0 in range(0, count.size, rows):
        sl = slice(r0, r0 + rows)
        kernels = estep_kernels(
            poisson_kernels(count[sl], eff[sl], grid), count[sl], grid, prev, p_prev=p_prev
        )
        contrib = weights[sl, None] * kernels
        for b in np.unique(bin_of[sl]):
            part = contrib[bin_of[sl] == b]
            # the group's running sum enters as the part's first row and the sum runs down the rows in order, so no
            # tile boundary regroups an addition (adding a tile's own partial sum into the total would)
            part[0] += sums[b]
            sums[b] = part.sum(0)
    out = np.zeros_like(grid)
    for b in range(n_bins):
        m = bin_of == b
        if not m.any():
            continue
        d = sums[b]
        h = float(np.mean(widths[m]))
        if h > step:
            k = np.exp(-0.5 * ((grid[:, None] - grid[None, :]) / h) ** 2)
            d = (k / np.maximum(k.sum(0, keepdims=True), _EPS)) @ d
        out += d
    return out


def fit_landscape(
    count,
    mass,
    eff,
    var,
    *,
    anchor,
    domain: tuple | None = None,
    prev: "DensityLandscape | None" = None,
) -> "DensityLandscape | None":
    """Fit the landscape from a previous solve's per-region deconvolved gDNA; ``None`` if it cannot be fit.

    One entry per training region: ``count`` the deconvolved gDNA mass ``f_g·M``, ``mass`` the total unspliced mass
    ``M`` (which bounds the achievable density and so the grid top), ``eff`` the effective length, ``var`` the
    belief's ``Var(log f_g)``, and ``anchor`` the zero-mass structural regions (:func:`_reliability`). The caller
    selects the substrate, since that needs the chain.

    ``domain`` is the ``(mass, eff)`` of the population the prior will be read at, when it is wider than the training
    population (a slot with no composition does not train). The grid then spans the consumers while the kernels stay
    the training set's; without it, a consumer above the training set's top density would read a flat prior.

    ``prev`` is the previous refit's landscape, or ``None`` at the first fit (:func:`estep_kernels`).

    The estimator is a weighted sum of zero-native per-region kernels at the population resolution, with no EM, no
    competition between components and no iteration: it is deterministic, every region's contribution is traceable,
    and a capture-enriched minority cannot be competed away by the bulk.
    """
    count = np.asarray(count, dtype=np.float64)
    mass = np.asarray(mass, dtype=np.float64)
    eff = np.asarray(eff, dtype=np.float64)
    anchor = np.asarray(anchor, dtype=bool)
    live = np.isfinite(count) & np.isfinite(eff) & np.isfinite(mass) & (eff > _EPS)
    if int(live.sum()) < 2:
        return None
    count, mass, eff, anchor = np.maximum(count[live], 0.0), mass[live], eff[live], anchor[live]
    var = np.asarray(var, dtype=np.float64)[live]

    if domain is None:
        grid = log_rate_grid(mass, eff)
    else:
        d_mass = np.asarray(domain[0], dtype=np.float64)
        d_eff = np.asarray(domain[1], dtype=np.float64)
        d_live = np.isfinite(d_mass) & np.isfinite(d_eff) & (d_eff > _EPS)
        grid = (
            log_rate_grid(d_mass[d_live], d_eff[d_live])
            if d_live.any()
            else log_rate_grid(mass, eff)
        )
    centres = np.clip(np.log10(np.maximum(count, 1.0)) - np.log10(eff), grid[0], grid[-1])
    widths = knn_widths(centres, float(grid[1] - grid[0]))
    weights = _reliability(count, var, anchor)
    density = _render(count, eff, grid, prev, weights, widths)
    total = float(density.sum())
    if not (total > 0.0 and np.isfinite(total)):
        return None

    # one pseudo-region of complete ignorance, spread uniformly: Laplace smoothing where the "one" is one region, so
    # no constant. It bounds how hard the prior can push: a population of `W` weighted regions cannot resolve a cell
    # rarer than ~1/W, so the log-range is bounded by log W and the prior stays weak and correctable.
    free = density / total
    density = (density + total / (grid.size * max(float(weights.sum()), 1.0))) / total
    with np.errstate(divide="ignore"):
        log_free = np.log(free / free.sum())
    return DensityLandscape(
        log_rho=grid * _LN10,
        logP=np.log(density / density.sum()),
        n_train=int(live.sum()),
        logP_free=log_free,
    )


# ── The Poisson-mixture NPMLE for the capture reader ─────────────────────────────────────────────────────


@dataclass(frozen=True, slots=True)
class NpmleLandscape:
    """A Poisson-mixture NPMLE: fixed-grid CNM solution with continuous EM atom refinement."""

    #: float64[K] — positive training log-grid rates (fragments per bp), strictly ascending.
    rho_grid: np.ndarray
    #: float64[M] — continuously refined active support rates, strictly ascending.
    rho_atoms: np.ndarray
    #: float64[M] — continuously refined active support weights on the simplex.
    g_atoms: np.ndarray
    #: float64[K] — unregularised fixed-grid CNM weights on the simplex.
    g_mle: np.ndarray
    #: float64[U] — exact sufficient-statistic deduplicated training counts.
    k_u: np.ndarray
    #: float64[U] — exact deduplicated training effective lengths.
    e_u: np.ndarray
    #: float64[U] — exact deduplicated row weights.
    w_u: np.ndarray
    #: float64[U] — per-row Poisson log-likelihood centering shift ``max_m (k log ρ_m − E ρ_m)`` on ``rho_grid``.
    shift_u: np.ndarray
    #: float64[U] — per-deduplicated-row centered refined-mixture log-likelihood ``ℓ_cnm − shift_u``.
    ll_row: np.ndarray
    #: Total weight of the training rows.
    w_train: float
    #: Count of live training regions (before de-duplication).
    n_train: int
    #: Whether the KKT directional-derivative gap reached ``CONSTANTS.landscape.npmle_kkt_tolerance``.
    converged: bool
    #: Outer active-set iterations executed.
    n_outer: int
    #: Final maximum KKT directional-derivative gap across ``rho_grid``.
    kkt_gap: float
    #: Count of positive refined support atoms (``rho_atoms.size``).
    n_atoms: int
    #: Unregularised grid mass placed on the lowest cell ``rho_grid[0]`` (the ``1 / ΣE`` floor diagnostic).
    floor_mass: float
    #: Wall-clock solve time in seconds.
    seconds: float


def exact_npmle_rows(
    count: np.ndarray, eff: np.ndarray, weight: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact sufficient-statistic de-duplication: empty rows by ``E``, positive rows by exact ``(k, E)``, weights summed."""
    count = np.asarray(count, dtype=np.float64)
    eff = np.asarray(eff, dtype=np.float64)
    weight = np.asarray(weight, dtype=np.float64)
    zero = count <= 0.0
    parts_k, parts_e, parts_w = [], [], []
    if np.any(zero):
        ez = eff[zero]
        wz = weight[zero]
        order = np.argsort(ez, kind="mergesort")
        ez_s = ez[order]
        starts = np.empty(ez_s.size, dtype=bool)
        starts[0] = True
        starts[1:] = ez_s[1:] != ez_s[:-1]
        idx = np.flatnonzero(starts)
        parts_k.append(np.zeros(idx.size, dtype=np.float64))
        parts_e.append(ez_s[idx])
        parts_w.append(np.add.reduceat(wz[order], idx))
    pos = ~zero
    if np.any(pos):
        kp = count[pos]
        ep = eff[pos]
        wp = weight[pos]
        order = np.lexsort((ep, kp))
        kp_s = kp[order]
        ep_s = ep[order]
        starts = np.empty(kp_s.size, dtype=bool)
        starts[0] = True
        starts[1:] = (kp_s[1:] != kp_s[:-1]) | (ep_s[1:] != ep_s[:-1])
        idx = np.flatnonzero(starts)
        parts_k.append(kp_s[idx])
        parts_e.append(ep_s[idx])
        parts_w.append(np.add.reduceat(wp[order], idx))
    if not parts_k:
        empty = np.zeros(0, dtype=np.float64)
        return empty, empty, empty
    k = np.concatenate(parts_k)
    e = np.concatenate(parts_e)
    w = np.concatenate(parts_w)
    keep = w > 0.0
    return k[keep], e[keep], w[keep]


def npmle_rate_grid(
    count: np.ndarray, eff: np.ndarray, *, weights: np.ndarray | None = None
) -> np.ndarray:
    """The training-only natural-rate grid for :func:`fit_npmle_landscape`: bounded above by Lindsay's positive-count
    MLE ceiling ``max_{k > 0} (k / E)`` over the training rows, and floored below at one fragment over the training
    support ``1 / Σ w E`` (or the deepest training opportunity ``1 / E``).

    Zero-count rows have monotone likelihood ``exp(−E·ρ)`` maximised at ``0``, so they never push the upper grid
    bound upward — preventing tiny empty slivers from wasting decades of log-rate resolution."""
    count = np.asarray(count, dtype=np.float64)
    eff = np.asarray(eff, dtype=np.float64)
    e_ok = np.isfinite(eff) & (eff > _EPS)
    if weights is not None:
        w_arr = np.asarray(weights, dtype=np.float64)
        e_ok = e_ok & np.isfinite(w_arr) & (w_arr > 0.0)
        e_sum = float(np.dot(w_arr[e_ok], eff[e_ok])) if np.any(e_ok) else 0.0
    else:
        e_sum = float(eff[e_ok].sum()) if np.any(e_ok) else 0.0
    pos_t = np.isfinite(count) & e_ok & (count > 0.0)
    dom_lo = float(np.min(-np.log10(eff[e_ok]))) if np.any(e_ok) else 0.0
    lib_lo = -math.log10(e_sum) if e_sum > 0.0 else dom_lo
    bot_lo = min(dom_lo, lib_lo)
    top_hi = (
        float(np.max(np.log10(count[pos_t]) - np.log10(eff[pos_t]))) if np.any(pos_t) else bot_lo
    )
    bot_lo = min(bot_lo, top_hi)

    half = 0.5 * CONSTANTS.landscape.degenerate_span_decades
    lo_cap = math.ceil(math.log10(_TINY)) + half
    hi_cap = math.floor(math.log10(float(_FINFO.max))) - half
    if not (math.isfinite(bot_lo) and math.isfinite(top_hi)):
        bot_lo, top_hi = -half, half
    else:
        bot_lo = max(lo_cap, min(hi_cap, bot_lo))
        top_hi = max(lo_cap, min(hi_cap, top_hi))
    n_pts = CONSTANTS.landscape.grid_points
    if top_hi - bot_lo < _EPS:
        mid = max(lo_cap, min(hi_cap, 0.5 * (bot_lo + top_hi)))
        bot_lo, top_hi = mid - half, mid + half
    rho = np.exp(np.linspace(bot_lo, top_hi, n_pts) * _LN10)
    if not (
        np.all(np.isfinite(rho))
        and np.all(rho > 0.0)
        and (rho.size < 2 or np.all(np.diff(rho) > 0.0))
    ):
        mid = max(lo_cap, min(hi_cap, 0.5 * (bot_lo + top_hi)))
        rho = np.exp(np.linspace(mid - half, mid + half, n_pts) * _LN10)
    return rho


def _concave_shift(
    k: np.ndarray, e: np.ndarray, rho: np.ndarray, log_rho: np.ndarray
) -> np.ndarray:
    """Exact ``max_m (k_i log ρ_m − e_i ρ_m)`` in ``O(n log K)`` via unimodality of the Poisson log-likelihood."""
    with np.errstate(over="ignore"):
        rate = k / e
    j_hi = np.clip(np.searchsorted(rho, rate), 0, rho.size - 1)
    j_lo = np.maximum(j_hi - 1, 0)
    return np.maximum(k * log_rho[j_lo] - e * rho[j_lo], k * log_rho[j_hi] - e * rho[j_hi])


class _NpmleRows:
    """Exact de-duplicated rows evaluated against ``rho`` in bounded row tiles, bit-identical across thread counts."""

    def __init__(
        self,
        k: np.ndarray,
        e: np.ndarray,
        w: np.ndarray,
        rho: np.ndarray,
        *,
        tile_rows: int,
        n_threads: int = 1,
        pool: ThreadPoolExecutor | None = None,
    ) -> None:
        self.k = np.ascontiguousarray(k, dtype=np.float64)
        self.e = np.ascontiguousarray(e, dtype=np.float64)
        self.w = np.ascontiguousarray(w, dtype=np.float64)
        self.sqrt_w = np.sqrt(self.w)
        self.rho = np.ascontiguousarray(rho, dtype=np.float64)
        self.log_rho = np.log(self.rho)
        self.w_total = float(self.w.sum())
        self.tile_rows = max(1, int(tile_rows))
        self.slices = [
            slice(r0, min(r0 + self.tile_rows, self.k.size))
            for r0 in range(0, self.k.size, self.tile_rows)
        ]
        self.workers = min(int(n_threads) or os.cpu_count() or 1, max(1, len(self.slices)))
        self._pool = pool
        self.shift = _concave_shift(self.k, self.e, self.rho, self.log_rho)
        # Pre-packed rank-3 factors so full-grid log-likelihood tiles run as one GEMM with one tile allocation.
        self._lhs = np.ascontiguousarray(np.column_stack([self.k, -self.e, -self.shift]))
        self._rhs = np.ascontiguousarray(
            np.vstack([self.log_rho, self.rho, np.ones(self.rho.size, dtype=np.float64)])
        )
        self._col_cache: dict[int, np.ndarray] = {}
        self._vtx_buf1 = np.empty(self.k.size, dtype=np.float64)
        self._vtx_buf2 = np.empty(self.k.size, dtype=np.float64)

    def _for_each(self, fn, slices: list[slice] | None = None) -> None:
        items = self.slices if slices is None else slices
        if self.workers <= 1 or len(items) <= 1:
            for sl in items:
                fn(sl)
        elif self._pool is not None:
            list(self._pool.map(fn, items))
        else:
            with ThreadPoolExecutor(max_workers=self.workers) as pool:
                list(pool.map(fn, items))

    def _batched_map(self, fn, slices: list[slice] | None = None):
        items = self.slices if slices is None else slices
        if self.workers <= 1 or len(items) <= 1:
            for sl in items:
                yield fn(sl)
            return

        limit = self.workers

        def _stream(pool: ThreadPoolExecutor):
            pending: deque = deque()
            it = iter(items)
            for _ in range(min(limit, len(items))):
                pending.append(pool.submit(fn, next(it)))
            while pending:
                fut = pending.popleft()
                nxt = next(it, None)
                if nxt is not None:
                    pending.append(pool.submit(fn, nxt))
                yield fut.result()

        if self._pool is not None:
            yield from _stream(self._pool)
        else:
            with ThreadPoolExecutor(max_workers=self.workers) as pool:
                yield from _stream(pool)

    def column(self, m: int) -> np.ndarray:
        col = self._col_cache.get(m)
        if col is None:
            col = np.exp(self.k * self.log_rho[m] - self.e * self.rho[m] - self.shift)
            self._col_cache[m] = col
        return col

    def prune_cache(self, supp: np.ndarray) -> None:
        keep_set = set(supp.tolist())
        for m in list(self._col_cache):
            if m not in keep_set:
                del self._col_cache[m]

    def mix(self, supp: np.ndarray, g: np.ndarray) -> np.ndarray:
        out = np.zeros(self.k.size, dtype=np.float64)
        for m, gm in zip(supp, g, strict=True):
            if gm != 0.0:
                out += float(gm) * self.column(int(m))
        return np.maximum(out, _MIX_FLOOR)

    def loglik(self, supp: np.ndarray, g: np.ndarray) -> float:
        return float(np.dot(self.w, np.log(self.mix(supp, g)) + self.shift))

    def gradient(self, mix: np.ndarray, cols=slice(None)) -> np.ndarray:
        """``d_m = (1/W) Σ_i w_i L_im / mix_i − 1`` across ``cols``, reduced per tile in canonical slice order."""
        wm = self.w / mix
        if not isinstance(cols, slice):
            idx = np.asarray(cols)
            out = np.empty(idx.size, dtype=np.float64)
            for j, m in enumerate(idx):
                out[j] = float(np.dot(wm, self.column(int(m)))) / self.w_total - 1.0
            return out
        rhs = np.ascontiguousarray(self._rhs[:, cols])
        acc = np.zeros(rhs.shape[1], dtype=np.float64)
        lhs = self._lhs

        def _grad_tile(sl: slice) -> np.ndarray:
            buf = lhs[sl] @ rhs
            np.exp(buf, out=buf)
            return wm[sl] @ buf

        for tile_sum in self._batched_map(_grad_tile):
            acc += tile_sum
        return acc / self.w_total - 1.0

    def _newton_qr_fallback(
        self,
        cols: list[np.ndarray],
        sw_inv: np.ndarray,
        sw2: np.ndarray,
        slices: list[slice],
    ) -> np.ndarray | None:
        m = len(cols)
        if not np.all(np.isfinite(sw_inv)):
            return None

        def _qr_tile(sl: slice) -> np.ndarray:
            a = np.empty((sl.stop - sl.start, m + 1), dtype=np.float64)
            s_sl = sw_inv[sl]
            for j, col in enumerate(cols):
                a[:, j] = col[sl] * s_sl
            a[:, m] = sw2[sl]
            return np.linalg.qr(a, mode="r")

        r_acc: np.ndarray | None = None
        try:
            for r_tile in self._batched_map(_qr_tile, slices):
                r_acc = (
                    r_tile if r_acc is None else np.linalg.qr(np.vstack([r_acc, r_tile]), mode="r")
                )
            if r_acc is None or not np.all(np.isfinite(r_acc)):
                return None
            zeta = CONSTANTS.landscape.npmle_simplex_weight * math.sqrt(self.w_total)
            eq_row = np.full(m + 1, zeta, dtype=np.float64)
            r_acc = np.linalg.qr(np.vstack([r_acc, eq_row]), mode="r")
            if not np.all(np.isfinite(r_acc)):
                return None
            pi, _ = nnls(r_acc[:m, :m], r_acc[:m, m])
        except (RuntimeError, ValueError, np.linalg.LinAlgError):
            return None
        return pi if np.all(np.isfinite(pi)) else None

    def _newton_target_with_grad(
        self, supp: np.ndarray, mix: np.ndarray
    ) -> tuple[np.ndarray | None, np.ndarray]:
        """Restricted Newton target on ``supp`` and active-support gradient ``d_supp`` in one tiled pass.

        Accumulates the Gram matrix ``S'S`` and RHS ``2 S'√w`` via BLAS3 per tile in canonical order and solves
        Lawson & Hanson's simplex-constrained NNLS via Cholesky when well-conditioned, falling back to tall-skinny
        Householder QR otherwise."""
        m = supp.size
        cols = [self.column(int(c)) for c in supp]
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            sw_inv = self.sqrt_w / mix
        if not np.all(np.isfinite(sw_inv)):
            return None, np.zeros(m, dtype=np.float64)
        sw2 = self.sqrt_w + self.sqrt_w
        qr_step = block_rows(m + 1, self.k.itemsize)
        qr_slices = [
            slice(r0, min(r0 + qr_step, self.k.size)) for r0 in range(0, self.k.size, qr_step)
        ]

        def _gram_tile(sl: slice) -> tuple[np.ndarray, np.ndarray]:
            s_sl = sw_inv[sl]
            st = np.empty((m, sl.stop - sl.start), dtype=np.float64)
            for j, col in enumerate(cols):
                np.multiply(col[sl], s_sl, out=st[j])
            return st @ st.T, st @ sw2[sl]

        gram = np.zeros((m, m), dtype=np.float64)
        rhs = np.zeros(m, dtype=np.float64)
        with np.errstate(over="ignore", invalid="ignore"):
            for g_tile, b_tile in self._batched_map(_gram_tile, qr_slices):
                gram += g_tile
                rhs += b_tile
        d_supp = (0.5 * rhs) / self.w_total - 1.0
        if not (np.all(np.isfinite(gram)) and np.all(np.isfinite(rhs))):
            return self._newton_qr_fallback(cols, sw_inv, sw2, qr_slices), d_supp

        zeta2 = (CONSTANTS.landscape.npmle_simplex_weight**2) * self.w_total
        g_eq = gram + zeta2
        b_eq = rhs + zeta2
        chol_tol = math.sqrt(float(_FINFO.eps))
        pi: np.ndarray | None = None
        try:
            chol = np.linalg.cholesky(g_eq)
            diag = np.diag(chol)
            if float(diag.min()) > chol_tol * float(diag.max()):
                y = np.linalg.solve(chol, b_eq)
                if np.all(np.isfinite(y)):
                    pi, _ = nnls(chol.T, y)
        except (RuntimeError, ValueError, np.linalg.LinAlgError):
            pi = None
        if pi is None or not np.all(np.isfinite(pi)):
            pi = self._newton_qr_fallback(cols, sw_inv, sw2, qr_slices)
        return pi, d_supp

    def newton_target(self, supp: np.ndarray, mix: np.ndarray) -> np.ndarray | None:
        """Restricted Newton target on ``supp``: ``min_{π ≥ 0} Σ_i w_i (S_i π − 2)²`` with ``S_im = L_im / mix_i`` and
        Lawson & Hanson's simplex equality row ``ζ 1'π = ζ``."""
        pi, _ = self._newton_target_with_grad(supp, mix)
        return pi


def _local_maxima(d: np.ndarray) -> np.ndarray:
    left = np.r_[-np.inf, d[:-1]]
    right = np.r_[d[1:], -np.inf]
    idx = np.flatnonzero((d > left) & (d >= right) & (d > 0.0))
    if idx.size:
        return idx
    return (
        np.array([int(np.argmax(d))], dtype=np.int64)
        if float(d.max()) > 0.0
        else np.zeros(0, dtype=np.int64)
    )


def _vertex_step(rows: _NpmleRows, mix: np.ndarray, m: int) -> tuple[float, np.ndarray]:
    """Bounded 1-D concave line search ``argmax_{a ∈ [0, 1)} Σ_i w_i log((1 − a) mix_i + a L_im)`` via
    zero-allocation safeguarded Newton-bisection, stopping at ``eps**0.75`` to avoid subnormal bisection."""
    lm = rows.column(m)
    diff = rows._vtx_buf1
    r = rows._vtx_buf2
    np.subtract(lm, mix, out=diff)
    w = rows.w

    def derivs(a: float) -> tuple[float, float]:
        np.multiply(diff, a, out=r)
        np.add(r, mix, out=r)
        np.maximum(r, _MIX_FLOOR, out=r)
        np.divide(diff, r, out=r)
        g1 = float(np.dot(w, r))
        np.square(r, out=r)
        g2 = -float(np.dot(w, r))
        return g1, g2

    g1_0, g2_0 = derivs(0.0)
    if g1_0 <= 0.0:
        return 0.0, lm
    hi = 1.0 - float(_FINFO.eps)
    if derivs(hi)[0] >= 0.0:
        return hi, lm

    lo = 0.0
    tol = float(_FINFO.eps) ** 0.75
    prev_step = hi - lo
    step = prev_step
    a = -g1_0 / g2_0 if g2_0 < 0.0 else 0.5 * hi
    if not (lo < a < hi):
        a = 0.5 * (lo + hi)

    while hi - lo > tol * max(hi, 1.0):
        g1, g2 = derivs(a)
        if g1 > 0.0:
            lo = a
        elif g1 < 0.0:
            hi = a
        else:
            lo = hi = a
            break
        if hi - lo <= tol * max(hi, 1.0):
            break
        use_newton = False
        if g2 < 0.0:
            a_new = a - g1 / g2
            if lo < a_new < hi and abs(2.0 * g1) < abs(prev_step * g2):
                prev_step = step
                step = abs(a_new - a)
                a = a_new
                use_newton = True
        if not use_newton:
            prev_step = step
            a = 0.5 * (lo + hi)
            step = 0.5 * (hi - lo)
            if a == lo or a == hi:
                break
    return lo, lm


def npmle_kkt_gap(
    count: np.ndarray,
    eff: np.ndarray,
    weight: np.ndarray,
    rho_grid: np.ndarray,
    g: np.ndarray,
) -> float:
    """Independent KKT optimality certificate ``max_m (1/W) Σ_i w_i L_im / Σ_{m'} g_{m'} L_{im'} − 1`` evaluated directly
    on the caller's unbinned ``(count, eff, weight)`` rows."""
    count = np.asarray(count, dtype=np.float64)
    eff = np.asarray(eff, dtype=np.float64)
    weight = np.asarray(weight, dtype=np.float64)
    rho = np.asarray(rho_grid, dtype=np.float64)
    log_rho = np.log(rho)
    g = np.asarray(g, dtype=np.float64)
    supp = np.flatnonzero(g > 0.0)
    g_s = g[supp]
    w_tot = float(weight.sum())
    rows = block_rows(rho.size, CONSTANTS.resources.capture_tile_cell_bytes)
    acc = np.zeros(rho.size, dtype=np.float64)
    for r0 in range(0, count.size, rows):
        sl = slice(r0, min(r0 + rows, count.size))
        ll = count[sl, None] * log_rho[None, :] - eff[sl, None] * rho[None, :]
        sh = ll.max(axis=1, keepdims=True)
        l_tile = np.exp(ll - sh)
        mix = np.maximum((l_tile[:, supp] * g_s[None, :]).sum(axis=1), _MIX_FLOOR)
        part = l_tile * (weight[sl] / mix)[:, None]
        part[0] += acc
        acc = part.sum(axis=0)
    return float(acc.max() / w_tot - 1.0)


def _solve_cnm(
    rows: _NpmleRows,
    *,
    tol: float,
    max_outer: int,
    use_vertex_safeguard: bool = True,
) -> tuple[np.ndarray, bool, int, float, float]:
    """Wang's constrained Newton method on ``rows`` from a 1-atom pooled-rate warm start with vertex-direction
    safeguard."""
    t0 = time.perf_counter()
    n = rows.rho.size
    rate_bar = float(np.dot(rows.w, rows.k)) / max(float(np.dot(rows.w, rows.e)), _TINY)
    idx0 = int(np.argmin(np.abs(rows.log_rho - math.log(max(rate_bar, _TINY)))))
    supp = np.array([idx0], dtype=np.int64)
    g = np.array([1.0], dtype=np.float64)
    mix = rows.mix(supp, g)
    ll = float(np.dot(rows.w, np.log(mix) + rows.shift))
    kkt = math.inf
    n_outer = 0
    c_land = CONSTANTS.landscape

    for n_outer in range(1, max_outer + 1):
        d = rows.gradient(mix)
        kkt = float(d.max())
        if kkt <= tol:
            break
        new = _local_maxima(d)
        vertex_moved = False
        if use_vertex_safeguard:
            for m in new[np.argsort(-d[new])]:
                a, lm = _vertex_step(rows, mix, int(m))
                if a <= 0.0:
                    continue
                vertex_moved = True
                g = g * (1.0 - a)
                hit = np.flatnonzero(supp == m)
                if hit.size:
                    g[hit[0]] += a
                else:
                    order = np.argsort(np.r_[supp, m])
                    supp = np.r_[supp, m][order]
                    g = np.r_[g, a][order]
                mix = np.maximum((1.0 - a) * mix + a * lm, _MIX_FLOOR)
        else:
            missing = np.setdiff1d(new, supp)
            if missing.size:
                order = np.argsort(np.r_[supp, missing])
                supp = np.r_[supp, missing][order]
                g = np.r_[g, np.zeros(missing.size, dtype=np.float64)][order]
        if vertex_moved:
            g /= float(g.sum())
            ll = float(np.dot(rows.w, np.log(mix) + rows.shift))
        target, d_supp = rows._newton_target_with_grad(supp, mix)
        fresh_mix = False
        if target is not None and np.all(np.isfinite(target)) and float(target.sum()) > 0.0:
            target = target / float(target.sum())
            direction = target - g
            slope = float(np.dot(d_supp, direction)) * rows.w_total
            if slope > 0.0:
                alpha = 1.0
                while alpha >= c_land.npmle_line_search_floor:
                    g_try = np.maximum(g + alpha * direction, 0.0)
                    s_try = float(g_try.sum())
                    if s_try > 0.0:
                        g_try /= s_try
                        mix_try = rows.mix(supp, g_try)
                        ll_try = float(np.dot(rows.w, np.log(mix_try) + rows.shift))
                        if ll_try >= ll + c_land.npmle_armijo_slope * alpha * slope:
                            g = g_try
                            mix = mix_try
                            ll = ll_try
                            fresh_mix = True
                            break
                    alpha *= c_land.npmle_line_search_shrink
        keep = g > 0.0
        if keep.any() and not keep.all():
            supp, g = supp[keep], g[keep] / float(g[keep].sum())
            rows.prune_cache(supp)
            mix = rows.mix(supp, g)
            ll = float(np.dot(rows.w, np.log(mix) + rows.shift))
        elif vertex_moved and not fresh_mix:
            mix = rows.mix(supp, g)
            ll = float(np.dot(rows.w, np.log(mix) + rows.shift))
    else:
        kkt = float(rows.gradient(mix).max())

    out = np.zeros(n, dtype=np.float64)
    g_sum = float(g.sum())
    out[supp] = g / g_sum if g_sum > 0.0 else g
    converged = bool(kkt <= tol)
    seconds = time.perf_counter() - t0
    return out, converged, n_outer, kkt, seconds


def _refine_atoms_em(
    rows: _NpmleRows,
    rho_a: np.ndarray,
    p_a: np.ndarray,
    n_steps: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Closed-form continuous EM atom refinement on the active CNM support, returning
    ``(rho_atoms, g_atoms, ll_row_centered)`` bit-identically across thread counts."""
    rho_a = np.asarray(rho_a, dtype=np.float64).copy()
    p_a = np.asarray(p_a, dtype=np.float64).copy()
    p_a /= float(p_a.sum())
    rho_lo = float(rows.rho[0])
    rho_hi = float(rows.rho[-1])
    w_tot = rows.w_total
    drop_floor = CONSTANTS.landscape.npmle_degenerate_rel_tol * w_tot
    n = rows.k.size

    def _slices_for(m_cols: int) -> list[slice]:
        step = block_rows(max(m_cols, 1), CONSTANTS.resources.capture_tile_cell_bytes)
        return [slice(r0, min(r0 + step, n)) for r0 in range(0, n, step)]

    for _ in range(int(n_steps)):
        log_r = np.log(rho_a)
        log_p = np.log(p_a)
        m = rho_a.size
        em_slices = _slices_for(m)

        def _em_tile(sl: slice) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
            ks, es, ws = rows.k[sl], rows.e[sl], rows.w[sl]
            a = ks[:, None] * log_r[None, :]
            a += log_p[None, :]
            a -= es[:, None] * rho_a[None, :]
            a -= rows.shift[sl, None]
            a -= a.max(axis=1, keepdims=True)
            np.exp(a, out=a)
            a /= np.maximum(a.sum(axis=1, keepdims=True), _TINY)
            a *= ws[:, None]
            return a.sum(axis=0), ks @ a, es @ a

        sum_w = np.zeros(m, dtype=np.float64)
        sum_wk = np.zeros(m, dtype=np.float64)
        sum_we = np.zeros(m, dtype=np.float64)
        for sw, swk, swe in rows._batched_map(_em_tile, em_slices):
            sum_w += sw
            sum_wk += swk
            sum_we += swe

        keep = (sum_w > drop_floor) & (sum_we > 0.0)
        if not np.any(keep):
            break
        p_new = sum_w[keep] / float(sum_w[keep].sum())
        rho_new = np.clip(sum_wk[keep] / sum_we[keep], rho_lo, rho_hi)
        order = np.argsort(rho_new, kind="mergesort")
        rho_new = rho_new[order]
        p_new = p_new[order]
        # Merge atoms that collapsed onto identical continuous rates so rho_atoms stays strictly ascending.
        if rho_new.size > 1:
            starts = np.empty(rho_new.size, dtype=bool)
            starts[0] = True
            starts[1:] = rho_new[1:] != rho_new[:-1]
            if not np.all(starts):
                idx = np.flatnonzero(starts)
                rho_new = rho_new[idx]
                p_new = np.add.reduceat(p_new, idx)
                p_new /= float(p_new.sum())
        rho_a, p_a = rho_new, p_new

    log_r = np.log(rho_a)
    log_p = np.log(p_a)
    ll_row = np.empty(n, dtype=np.float64)
    ll_slices = _slices_for(rho_a.size)

    def _ll_tile(sl: slice) -> None:
        a = rows.k[sl, None] * log_r[None, :]
        a += log_p[None, :]
        a -= rows.e[sl, None] * rho_a[None, :]
        a -= rows.shift[sl, None]
        mx = a.max(axis=1)
        a -= mx[:, None]
        np.exp(a, out=a)
        ll_row[sl] = mx + np.log(np.maximum(a.sum(axis=1), _TINY))

    rows._for_each(_ll_tile, ll_slices)
    return rho_a, p_a, ll_row


def fit_npmle_landscape(
    count,
    eff,
    *,
    weights=None,
    n_threads: int = 1,
) -> NpmleLandscape | None:
    """Fit the Poisson-mixture NPMLE on a training-only log-rate grid with continuous EM atom refinement; returns
    ``None`` if fewer than two live rows, zero total weighted count, or all empirical rates are equal."""
    count = np.asarray(count, dtype=np.float64)
    eff = np.asarray(eff, dtype=np.float64)
    if weights is None:
        w_in = np.ones(count.shape[0], dtype=np.float64)
    else:
        w_in = np.asarray(weights, dtype=np.float64)
        if w_in.shape != count.shape:
            raise ValueError(
                f"fit_npmle_landscape: weights shape {w_in.shape} does not match count shape {count.shape}."
            )
    live = (
        np.isfinite(count)
        & np.isfinite(eff)
        & np.isfinite(w_in)
        & (count >= 0.0)
        & (eff > _EPS)
        & (w_in > 0.0)
    )
    n_live = int(live.sum())
    if n_live < 2:
        return None
    count = count[live]
    eff = eff[live]
    w_live = w_in[live]
    k_tot = float(np.dot(w_live, count))
    e_tot = float(np.dot(w_live, eff))
    if not (k_tot > 0.0 and e_tot > 0.0):
        return None
    c_land = CONSTANTS.landscape
    with np.errstate(over="ignore"):
        rates = count / eff
    if not np.all(np.isfinite(rates)):
        return None
    r_max = float(rates.max())
    if r_max - float(rates.min()) <= c_land.npmle_degenerate_rel_tol * max(r_max, 1.0):
        return None

    rho_grid = npmle_rate_grid(count, eff, weights=w_live)
    k_u, e_u, w_u = exact_npmle_rows(count, eff, w_live)
    if k_u.size == 0:
        return None
    w_sum = float(w_u.sum())
    # Fused GEMM gradient allocates one tile buffer per worker, so sizing by float32 cells (~1k rows at K=260)
    # keeps working sets cache-resident while avoiding tiny-tile thread dispatch overhead.
    tile_rows = block_rows(rho_grid.size, np.dtype(np.float32).itemsize)
    n_tiles = (k_u.size + tile_rows - 1) // tile_rows
    workers = min(int(n_threads) or os.cpu_count() or 1, max(1, n_tiles))

    def _fit_on(pool: ThreadPoolExecutor | None):
        rows = _NpmleRows(
            k_u, e_u, w_u, rho_grid, tile_rows=tile_rows, n_threads=workers, pool=pool
        )
        g_mle, converged, n_outer, kkt, seconds = _solve_cnm(
            rows,
            tol=c_land.npmle_kkt_tolerance,
            max_outer=c_land.npmle_max_outer_steps,
        )
        active = g_mle > 0.0
        rho_atoms, g_atoms, ll_row = _refine_atoms_em(
            rows, rho_grid[active], g_mle[active], c_land.npmle_em_refine_steps
        )
        return g_mle, rho_atoms, g_atoms, rows.shift, ll_row, converged, n_outer, kkt, seconds

    if workers > 1 and n_tiles > 1:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            g_mle, rho_atoms, g_atoms, shift_u, ll_row, converged, n_outer, kkt, seconds = _fit_on(
                pool
            )
    else:
        g_mle, rho_atoms, g_atoms, shift_u, ll_row, converged, n_outer, kkt, seconds = _fit_on(None)

    if not converged:
        logger.warning(
            "calibration: capture NPMLE stopped at %d outer steps with KKT gap %.3e (target %.3e); publishing the "
            "current mixture iterate",
            n_outer,
            kkt,
            c_land.npmle_kkt_tolerance,
        )
    return NpmleLandscape(
        rho_grid=rho_grid,
        rho_atoms=rho_atoms,
        g_atoms=g_atoms,
        g_mle=g_mle,
        k_u=k_u,
        e_u=e_u,
        w_u=w_u,
        shift_u=shift_u,
        ll_row=ll_row,
        w_train=w_sum,
        n_train=n_live,
        converged=converged,
        n_outer=n_outer,
        kkt_gap=kkt,
        n_atoms=int(rho_atoms.size),
        floor_mass=float(g_mle[0]),
        seconds=seconds,
    )


def negbin_profile_ll_rows(
    k_u: np.ndarray,
    e_u: np.ndarray,
    w_u: np.ndarray,
    shift_u: np.ndarray,
    *,
    r_min: float | None = None,
) -> tuple[np.ndarray, float]:
    """Per-row centered negative-binomial (Gamma-Poisson) profile marginal log-likelihood ``ℓ_nb − shift_u`` and
    fitted shape ``r >= r_min`` (``inf`` when Poisson wins; unconstrained symmetric ``[-max_log_r, max_log_r]``
    bracket when ``r_min is None``).

    Splits zero-count and positive-count rows (skipping ``gammaln`` on zeros), uses the cancellation-free
    ``−r log1p(E μ / r)`` form, solves the concave profile ``log μ`` MLE via damped Newton, and evaluates the exact
    left boundary alongside the bounded Brent search."""
    c_land = CONSTANTS.landscape
    max_log_r = float(c_land.npmle_negbin_max_log_shape)
    if r_min is None:
        lo_log_r = -max_log_r
        r_lo = math.exp(lo_log_r)
    else:
        r_lo = float(r_min)
        lo_log_r = math.log(r_lo)
    k_u = np.asarray(k_u, dtype=np.float64)
    e_u = np.asarray(e_u, dtype=np.float64)
    w_u = np.asarray(w_u, dtype=np.float64)
    shift_u = np.asarray(shift_u, dtype=np.float64)
    if k_u.size == 0:
        return np.zeros(0, dtype=np.float64), math.inf
    k_tot = float(np.dot(w_u, k_u))
    e_tot = float(np.dot(w_u, e_u))
    if not (k_tot > 0.0 and e_tot > 0.0):
        return np.zeros(k_u.size, dtype=np.float64), math.inf

    mu0 = k_tot / e_tot
    ll_pois_c = xlogy(k_u, mu0) - e_u * mu0 - shift_u
    pos = k_u > 0.0
    zero = ~pos
    kp, ep, wp = k_u[pos], e_u[pos], w_u[pos]
    ez, wz = e_u[zero], w_u[zero]
    has_pos = kp.size > 0
    has_zero = ez.size > 0
    log_mu0 = math.log(mu0)
    max_steps = int(c_land.npmle_negbin_newton_steps)
    newton_tol = float(c_land.npmle_negbin_newton_tol)
    step_cap = 0.5 * max_log_r

    def _fit_mu(r: float) -> float:
        log_mu = log_mu0
        kpr = kp + r
        for _ in range(max_steps):
            mu = math.exp(log_mu)
            g1 = k_tot
            g2 = 0.0
            if has_pos:
                em = ep * mu
                inv_d = 1.0 / (r + em)
                wp_kpr_p = wp * kpr * (em * inv_d)
                g1 -= float(wp_kpr_p.sum())
                g2 -= float(r * np.dot(wp_kpr_p, inv_d))
            if has_zero:
                em0 = ez * mu
                inv_d0 = 1.0 / (r + em0)
                wz_r_p0 = wz * (r * em0 * inv_d0)
                g1 -= float(wz_r_p0.sum())
                g2 -= float(r * np.dot(wz_r_p0, inv_d0))
            if g2 >= 0.0 or not math.isfinite(g2):
                break
            step = max(-step_cap, min(step_cap, g1 / g2))
            log_mu -= step
            if abs(step) <= newton_tol:
                break
        return math.exp(log_mu)

    def _row_ll_centered(r: float, mu: float) -> np.ndarray:
        out = np.empty(k_u.size, dtype=np.float64)
        if has_zero:
            out[zero] = -r * np.log1p((ez * mu) / r) - shift_u[zero]
        if has_pos:
            em = ep * mu
            out[pos] = (
                gammaln(kp + r)
                - math.lgamma(r)
                + kp * (math.log(mu) - np.log(r + em))
                - r * np.log1p(em / r)
                - shift_u[pos]
            )
        return out

    def _neg_dll(log_r: float) -> float:
        r = math.exp(log_r)
        mu = _fit_mu(r)
        return -float(np.dot(w_u, _row_ll_centered(r, mu) - ll_pois_c))

    best_dll = 0.0
    best_ll = ll_pois_c
    best_r = math.inf

    # Check exact left boundary r_lo (bounded Brent never evaluates endpoints).
    mu_lo = _fit_mu(r_lo)
    ll_lo = _row_ll_centered(r_lo, mu_lo)
    dll_lo = float(np.dot(w_u, ll_lo - ll_pois_c))
    if dll_lo > best_dll:
        best_dll = dll_lo
        best_ll = ll_lo
        best_r = r_lo

    if max_log_r > lo_log_r:
        res = minimize_scalar(_neg_dll, bounds=(lo_log_r, max_log_r), method="bounded")
        dll_opt = -float(res.fun)
        if dll_opt > best_dll:
            r_opt = math.exp(float(res.x))
            best_ll = _row_ll_centered(r_opt, _fit_mu(r_opt))
            best_r = r_opt
    return best_ll, best_r
