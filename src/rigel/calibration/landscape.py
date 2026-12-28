"""The landscape: the population hyperprior on one component's density, ``P(log ρ_c)``.

It is fitted from a previous solve's deconvolved mass for one component and fed to that component's ψ arm on the
re-solve. Layer 5.

The estimator is component-agnostic arithmetic on ``(count, mass, eff)``; which objects train it and what an anchor
means are the caller's. A component's density is typically a sharp mass plus a broad bump decades away (for gDNA, the
depleted level with capture lifting covered regions above it), so the estimator must resolve a spike and a wide bump
on one axis. Two rules follow: among the objects that have a location (``CONSTANTS.landscape.located_var``) precision
is a continuous weight, never an admission threshold (:func:`_reliability`); and resolution is a population quantity,
not a measurement one (:func:`knn_widths`). Its constants are ``CONSTANTS.landscape``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.special import gammaln

from ..config import CONSTANTS
from ..native import kernel_sums, neighbour_distances
from ..native import transfer_rows as _rows
from .simplex_logodds import block_rows

#: the arm's clips, shared with the kernel arm that evaluates this prior (``psi_kernel.h``)
_EPS = float(_rows.ARM_EPS)
_LN10 = np.log(10.0)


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
    #: what trained it: the objects, each as far as it counts (:func:`fit_landscape`)
    weight: float
    #: the population's own rendered density on the same grid, without the one object of ignorance
    #: (:func:`fit_landscape`); ``-inf`` where no kernel puts mass. ψ reads ``logP``.
    logP_free: np.ndarray
    #: The law that the exons are read by, on the same grid (``calibrate._fit_gdna_hyperprior``); ``None`` where that is
    #: ``logP``, as for everything else.
    exons: np.ndarray | None = None

    def curves(self) -> np.ndarray:
        """``float64[3, G]``: the law off the exons, in them, and where one meets the other: a fragment that crosses there
        lies in both, so either law may be its own, at even odds."""
        exons = self.logP if self.exons is None else self.exons
        return np.stack([self.logP, exons, np.logaddexp(self.logP, exons) - np.log(2.0)])

    def required_logodds_window(self, mass, eff) -> float:
        """The λ bracket this prior's own support demands, derived with no constant.

        ψ reads the curve at ``log ρ_i(f) = log f + log M_i − log E_i`` for ``f ∈ [σ(−L), σ(L)]``, so the prior is
        expressible at slot ``i`` only if ψ can place the slot on the landscape's floor ``ρ_floor = exp(log_rho[0])``::

            σ(−L)·M_i/E_i ≤ ρ_floor   ⇔   σ(−L) ≤ f_i := ρ_floor·E_i/M_i   ⇔   L ≥ log((1 − f_i)/f_i)

        The bracket is the maximum over the slots with mass and opportunity; for ``f_i ≪ 1`` it is the landscape's own
        log-dynamic range ``max_i log(M_i/E_i) − log ρ_floor``. A slot with ``f_i ≥ 1`` imposes nothing (``L_i ≤ 0``).

        The caller must take ``max(configured L, this)``: the configured bracket keeps the Beta(½,½) reference proper,
        and this is the fitted prior's additional demand. It is not an accuracy knob. Widening past it reads nothing
        new from the prior, but it moves the lattice's nodes, and with them how finely each delivered row is held.
        """
        m = np.asarray(mass, dtype=np.float64)
        e = np.asarray(eff, dtype=np.float64)
        live = (m > 0.0) & (e > 0.0)
        if not live.any():
            return 0.0
        rho_floor = float(np.exp(self.log_rho[0]))
        # The least f_i requires the widest bracket. It is a fraction, so clip into (0, 1): at f_i ≥ 1 the slot imposes
        # nothing (L_i ≤ 0), and the lower clip is a float guard, not a floor on the result.
        f = np.clip(np.min(rho_floor * e[live] / m[live]), _EPS, 1.0 - _EPS)
        return float(max(0.0, np.log1p(-f) - np.log(f)))


def log_rate_grid(mass: np.ndarray, eff: np.ndarray) -> np.ndarray:
    """The log10 rate axis: exactly the domain on which ψ's fitted arm can read the curve.

    ψ evaluates the prior at ``ρ_g = f_g·M/E`` for ``f_g ∈ (0, 1]``. The top is ``max_i log10(M_i/E_i)``: no region
    can sit above its own total density. The bottom is the resolution wall ``min_i log10(1/E_i)``: a region of
    effective length ``E`` with no gDNA shows only that ``ρ ≲ 1/E``, and since a zero-count kernel ``e^{−ρE}``
    decreases monotonically, the floor is where the depleted anchor deposits its mass. Both bounds dominate every
    kernel centre ``log10(max(count, 1)/E)``, since ``count ≤ M``.

    The grid must not be padded by a kernel width: the pad would be set by the widest kernel, so one isolated region
    would stretch the span, coarsen the fixed-count grid and over-smooth the whole landscape.
    """
    eff = np.maximum(eff, _EPS)
    density = np.maximum(mass, _EPS)
    density /= eff
    # each end is one region's: the longest one's, and the densest one's, of those that rounding does not distinguish
    dense = density >= density.max() * (1.0 - _EPS)
    lo = float(-np.log10(eff.max()))
    hi = float(np.max(np.log10(np.maximum(mass[dense], _EPS)) - np.log10(eff[dense])))
    if not np.isfinite(lo) or not np.isfinite(hi) or hi - lo < _EPS:
        half = 0.5 * CONSTANTS.landscape.degenerate_span_decades
        lo, hi = lo - half, lo + half
    return np.linspace(lo, hi, CONSTANTS.landscape.grid_points)


def knn_widths(centres: np.ndarray, grid_step: float, n_threads: int = 1) -> np.ndarray:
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
    d_k = neighbour_distances(srt, centres, k, n_threads)
    return np.maximum(CONSTANTS.landscape.knn_scale * d_k, grid_step)


def _reliability(count: np.ndarray, var: np.ndarray, anchor: np.ndarray) -> np.ndarray:
    """Per-region weight ``w = ref/(v + ref)``: the irreducible share of the log-rate variance against the
    deconvolution ambiguity ``v``, the belief's ``var_gdna``.

    ``ref`` is the region's Poisson counting floor ``1/max(count, 1)`` plus the reference variance
    (``CONSTANTS.landscape.reliability_sd_decades``). A confident region keeps its mass, so a real enriched mode
    survives; a region the deconvolution could not resolve (``v ≫ ref``) collapses toward zero. The zero-count
    structural anchor carries ``w = 1``: its density is 0 for every ``f_g``, so its composition ambiguity is
    irrelevant.

    Precision enters only as this continuous weight, never as an admission threshold or a kernel width. Which slots
    train is the caller's: one whose posterior's middle half is wider than one nat² has no location
    (``CONSTANTS.landscape.located_var``). ``v`` is the width of the central 95 %, so a slot that most likely holds
    gDNA and may hold none trains, and counts for little. On unstranded data the weight separates region classes
    (exons against introns and intergenic) rather than enriched from depleted within one, so it is informative but
    coarse, as coarse as the reference variance sets.
    """
    v = np.maximum(np.nan_to_num(var, nan=np.inf, posinf=np.inf), 0.0)
    reference_var = (CONSTANTS.landscape.reliability_sd_decades * _LN10) ** 2
    ref = 1.0 / np.maximum(count, 1.0) + reference_var
    return np.where(anchor, 1.0, ref / (v + ref))


def _render(
    count, eff, grid, prev, weights, widths, every: bool = False, n_threads: int = 1
) -> np.ndarray:
    """Sum the weighted kernels, each widened to the population resolution, into an unnormalised density.

    A region's kernel is ``P(count | ρ·E)`` on the grid at unit mass. At ``count = 0`` it is ``e^{−ρE}``, which means that
    ρ is anywhere below the resolution wall; a point-estimate KDE would invent a location at ``1/E`` instead.

    The E-step places the kernels that have no location. A region trained at less than one fragment is centred at its
    resolution wall, and its kernel is flat below it; at unit mass, it spreads uniformly under the wall, which is the
    flat-prior posterior rather than a population statement, and short empty regions would deposit spurious mass at high
    density. With the previous fit at hand, such a kernel is placed where the population is: ``kernel × P_prev(ρ)``, at
    unit mass again. A counted kernel keeps its own location, so an enriched minority cannot be competed away by the bulk.
    ``prev`` is ``None`` at the first fit, where nothing moves. No constant enters: the one-fragment floor is the
    estimator's own.

    With ``every``, each kernel is placed so. A class whose counts are few or uncertain is fitted this way from another
    class's landscape (:func:`fit_landscape`): it leaves that landscape only where its own objects cannot lie there.

    Convolution is linear, so the kernels are grouped by width (``CONSTANTS.landscape.width_bins`` groups) and each
    group's sum is convolved once. The kernels are built a row tile at a time (``simplex_logodds.block_rows``) on
    ``n_threads`` threads, so the training set never exists as an ``(n, K)`` matrix. Each row joins its group's sum in
    row order whatever the tile height and the threads, so they set the working set and the time and change no bit.
    """
    n_bins = CONSTANTS.landscape.width_bins
    step = float(grid[1] - grid[0])
    boundaries = np.quantile(widths, np.linspace(0.0, 1.0, n_bins + 1))
    # the bin of each width: the last bin includes its upper boundary, every other bin excludes it
    bin_of = np.clip(np.searchsorted(boundaries, widths, side="right") - 1, 0, n_bins - 1)
    log_rho = grid * _LN10
    p_prev = (
        None
        if prev is None
        else np.exp(
            np.interp(log_rho, prev.log_rho, prev.logP, left=prev.logP[0], right=prev.logP[-1])
        )
    )
    # an empty region's kernel turns on its opportunity alone: those that share theirs share one kernel
    room, sharing = np.unique(eff[count == 0.0], return_counts=True)
    sums = kernel_sums(
        count,
        eff,
        gammaln(count + 1.0),
        weights,
        bin_of,
        n_bins,
        room[sharing > 1],
        np.exp(log_rho),
        p_prev,
        every=every,
        floor=_EPS,
        rows=block_rows(grid.size, grid.itemsize),
        n_threads=n_threads,
    )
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
    weight=None,
    domain: tuple | None = None,
    prev: "DensityLandscape | None" = None,
    every: bool = False,
    n_threads: int = 1,
) -> "DensityLandscape | None":
    """Fit the landscape from a previous solve's per-region deconvolved gDNA; ``None`` where nothing gives it a grid.

    One entry per training region: ``count`` the deconvolved gDNA mass ``f_g·M``, ``mass`` the total unspliced mass
    ``M`` (which bounds the achievable density and so the grid top), ``eff`` the effective length, ``var`` the
    belief's ``var_gdna``, and ``anchor`` the zero-mass structural regions (:func:`_reliability`). The caller
    selects the substrate, since that needs the chain, and ``weight`` is how far each of its regions counts beside its
    reliability (each in full by default).

    ``domain`` is the ``(mass, eff)`` of the population the prior will be read at, when it is wider than the training
    population (a slot with no composition does not train). The grid then spans the consumers while the kernels stay
    the training set's; without it, a consumer above the training set's top density would read a flat prior.

    ``prev`` is the previous refit's landscape, or ``None`` at the first fit. With ``every`` it is the law that the objects
    start from: each kernel is placed by it, not only those without a location (:func:`_render`), and it counts for one
    object beside them, so there is a law where none of them shows anything. ``n_threads`` is the thread budget (0: every
    core); the fit is bit-identical at every count.

    The estimator is a weighted sum of zero-native per-region kernels at the population resolution, with no EM, no
    competition between components and no iteration: it is deterministic, every region's contribution is traceable,
    and a capture-enriched minority cannot be competed away by the bulk.
    """
    count = np.asarray(count, dtype=np.float64)
    mass = np.asarray(mass, dtype=np.float64)
    eff = np.asarray(eff, dtype=np.float64)
    anchor = np.asarray(anchor, dtype=bool)
    live = np.isfinite(count) & np.isfinite(eff) & np.isfinite(mass) & (eff > _EPS)
    count, mass, eff, anchor = np.maximum(count[live], 0.0), mass[live], eff[live], anchor[live]
    var = np.asarray(var, dtype=np.float64)[live]
    counted = 1.0 if weight is None else np.asarray(weight, dtype=np.float64)[live]

    d_mass, d_eff = (mass, eff) if domain is None else (np.asarray(x, np.float64) for x in domain)
    d_live = np.isfinite(d_mass) & np.isfinite(d_eff) & (d_eff > _EPS)
    if not d_live.any():
        return None
    grid = log_rate_grid(d_mass[d_live], d_eff[d_live])
    weights = _reliability(count, var, anchor) * counted
    density = np.zeros_like(grid)
    if count.size:
        centres = np.clip(np.log10(np.maximum(count, 1.0)) - np.log10(eff), grid[0], grid[-1])
        widths = knn_widths(centres, float(grid[1] - grid[0]), n_threads)
        density = _render(count, eff, grid, prev, weights, widths, every, n_threads)
    if every:
        before = np.exp(np.interp(grid * _LN10, prev.log_rho, prev.logP))
        density += before / before.sum()

    # one object of complete ignorance, spread uniformly, among all of the domain: Laplace smoothing where the
    # "one" is one object, so no constant. It bounds how strong the prior can be: any density is left the chance of one
    # object among them. It is not one among those that train the law, which may be a few exons of a large library. Where
    # none trains it, any density is as likely as another.
    free = density / max(float(density.sum()), _EPS)
    density = free + 1.0 / (grid.size * int(d_live.sum()))
    with np.errstate(divide="ignore"):
        log_free = np.log(free)
    return DensityLandscape(
        log_rho=grid * _LN10,
        logP=np.log(density / density.sum()),
        weight=float(weights.sum()) + every,
        logP_free=log_free,
    )
