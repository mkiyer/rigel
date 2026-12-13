"""Per-object capture efficiency from each object's own gDNA, in uncaptured-baseline units.

gDNA is one physical template before capture, so an object's gDNA density after capture, over the density of the
uncaptured background, is its capture efficiency. An object is a region (its contained fragments) or a boundary (its
crossing fragments). The reader is four statements:

1. **The law.** The library's objects are two regimes: an uncaptured background, a negative binomial of one rate whose
   Gamma is unimodal (size at least 1), and captured objects, whose levels above the background are a mixture over a
   log grid. Both are fitted by EM to the genic regions and boundaries, each pair attenuated by how well calibration
   identified its gDNA (:func:`effective_counts`) and a boundary counted at its conserved share of its crossing
   opportunity.
2. **The library test.** If one freely dispersed background explains the library as well as the two regimes, by BIC
   with the captured mixture counted at its perplexity, no capture is read: every efficiency is exactly 1.
3. **The object.** An object keeps the uncaptured level with weight ``1 / (1 + share · (b / a − 1)₊)`` and moves toward
   its own captured level with the rest: ``a`` is its count's likelihood under the background, ``b`` under the
   captured mixture and ``share`` the captured regime's share. An object whose count is inside the background's own
   spread reads exactly 1, and so does one with no opportunity.
4. **The library weights.** Every departure is tempered alike, as a power: by the chance that a read-carrying genic
   region shows two gDNA fragments (is gDNA measurable where the reads are?), and by the odds that an RNA fragment in
   an exon is there because of the capture the gDNA claims, held at 1 (does the claim account for the RNA?).

Layer 5. Gate: ``tests/calibration/test_capture_efficiency.py``.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass

import numpy as np
from scipy.special import digamma, gammaln

from ..config import CONSTANTS
from ..native import (
    captured_rows,
    captured_share,
    level_mass,
    negbin_profile,
    negbin_rows,
    responsibilities,
)
from .gdna_density import _golden_max, one_sided_rate
from .region_arrays import boundary_region_indices
from .signature import RegionType, coarse_type_array

__all__ = ["CaptureReading", "effective_counts", "fit_capture_reading"]

logger = logging.getLogger(__name__)

_TINY = float(np.finfo(np.float64).tiny)


@dataclass(frozen=True, slots=True)
class CaptureReading:
    """The capture reader's output for one library in uncaptured-baseline units (the background is 1)."""

    #: float64[n_regions] — each region's capture efficiency, at the library weight.
    efficiency_region: np.ndarray
    #: float64[n_boundaries] — each boundary's capture efficiency, at the library weight.
    efficiency_boundary: np.ndarray
    #: bool[n_regions] — regions whose readout opportunity exceeds ``opportunity_floor``.
    resolved_region: np.ndarray
    #: The regions' saturated level: their log efficiencies averaged by the captured gDNA each stands for, at the
    #: library weight (``>= 1``; 1 when flat).
    saturation: float
    #: The library weight every departure is raised to, ``visibility_weight · min(1, odds(rna_share))``, in ``[0, 1]``.
    #: 0 claims no capture anywhere.
    weight: float
    #: The uncaptured background's gDNA rate in fragments per unit opportunity (0 when nothing was fitted).
    anchor: float
    #: The chance that a read-carrying genic region shows two gDNA fragments, in ``[0, 1]``.
    visibility_weight: float
    #: The share of exon RNA fragments the untempered reading says capture added, in ``[0, 1]``.
    rna_share: float
    #: The captured regime's share of the training objects, in ``[0, 1]``.
    captured_share: float
    #: The background's negative-binomial size (``inf`` is the Poisson).
    background_size: float
    #: EM steps the law took, and whether it met its tolerance within its budget.
    n_steps: int
    converged: bool
    #: Why no capture is read; empty when it is.
    reason: str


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
    non-negative ``var_gdna`` and a count no larger than itself: calibration books a share of what it observed. Any
    invalid, inconsistent, non-finite, negative, or sub-floor entry (before or after attenuation) maps to ``(0, 0)``:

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
    identified = (m > 0.0) & np.isfinite(m) & np.isfinite(vg) & (vg >= 0.0) & (k <= m)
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


def _validate_axis(arr, name: str, expected: int, *, dtype) -> np.ndarray:
    out = np.asarray(arr, dtype=dtype)
    if out.shape != (expected,):
        raise ValueError(
            f"fit_capture_reading: {name} has shape {out.shape}; expected ({expected},)."
        )
    return out


def _merge_rows(
    count: np.ndarray, eff: np.ndarray, weight: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Rows with the same ``(count, eff)`` are one row at their summed weight: the likelihood's sufficient statistic.
    Empty rows merge on ``eff`` alone."""
    parts_k, parts_e, parts_w = [], [], []
    for sel, by_count in ((count <= 0.0, False), (count > 0.0, True)):
        if not np.any(sel):
            continue
        k, e, w = count[sel], eff[sel], weight[sel]
        order = np.lexsort((e, k)) if by_count else np.argsort(e, kind="mergesort")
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


def _log_negbin(
    k: np.ndarray, S: np.ndarray, lgk1: np.ndarray, rate: float, size: float, n_threads: int
):
    """``log P(X = k)`` for ``X ~ NegBinom(mean rate · S, size)`` at each real ``k >= 0``, ``lgk1`` its ``log Γ(k + 1)``;
    ``size = inf`` is the Poisson."""
    return negbin_rows(
        k, S, lgk1, rate, size, float(CONSTANTS.calibration.rate_log_floor), n_threads
    )


def _fit_background(
    k: np.ndarray,
    S: np.ndarray,
    w: np.ndarray,
    lgk1: np.ndarray,
    rate: float,
    size: float,
    *,
    unimodal: bool,
    n_threads: int,
) -> tuple[float, float]:
    """The weighted maximum-likelihood ``(rate, size)`` of one negative binomial ``NegBinom(rate · S, size)``, ``lgk1``
    each count's ``log Γ(k + 1)``.

    The rate is solved on its log at each dispersion ``1 / size`` (``native.negbin_profile``). ``unimodal`` holds the
    size at 1 or more, where the Gamma has no pole at zero: a background free to pile up at zero would absorb the empty
    objects of a sparse library and leave the captured regime everything that holds a fragment. Its dispersion is found
    by a golden-section search on its log up to ``bracket_headroom`` times the larger of its moment estimate and the
    dispersion it starts from, one step of an EM that moves it a little at a time.

    The free background (``unimodal`` false) is the library test's rival, fitted once, and its dispersion is searched
    over the whole allowed range: the profile likelihood is read on a log grid of ``capture_background_scan_step`` and
    refined by golden section about its best cell. The moment estimate is no bound there. One object of large
    opportunity can make it negative while a dispersed background fits far better than the Poisson."""
    wk, wS = float(np.dot(w, k)), float(np.dot(w, S))
    if not (wk > 0.0 and wS > 0.0):
        return rate, size
    c_cal, c_land = CONSTANTS.calibration, CONSTANTS.landscape
    floor = float(c_cal.rate_log_floor)
    newton_steps = int(c_land.capture_background_newton_steps)
    newton_tol = float(c_land.capture_background_newton_tol)

    def loglik(phi: float) -> tuple[float, float]:
        return negbin_profile(
            k, S, w, lgk1, wk, wS, phi, floor, newton_steps, newton_tol, n_threads
        )

    best_ll, best_rate = loglik(0.0)
    best_phi = 0.0
    mean = best_rate * S
    spread = float(np.dot(w, mean * mean))
    if spread <= float(c_cal.mass_floor):
        return best_rate, math.inf
    excess = float(np.dot(w, (k - mean) ** 2 - k))
    phi_moment = excess / spread if excess > 0.0 else 0.0
    phi_now = (1.0 / size) if math.isfinite(size) and size > 0.0 else 0.0
    phi_cap = 1.0 if unimodal else math.exp(float(c_land.capture_background_max_log_dispersion))
    phi_hi = (
        phi_cap
        if not unimodal
        else min(phi_cap, float(c_cal.bracket_headroom) * max(phi_moment, phi_now))
    )
    if phi_hi <= 0.0:
        return best_rate, math.inf
    phi_lo = min(float(c_cal.background_fit_tolerance), 0.5 * phi_hi)
    u_hi = math.log(phi_hi / phi_lo)
    width = math.sqrt(float(c_cal.background_fit_tolerance)) * max(u_hi, 1.0)

    def profile(u: float) -> float:
        return loglik(phi_lo * math.exp(u))[0]

    u_lo = 0.0
    if not unimodal:
        grid = np.linspace(
            0.0, u_hi, max(int(math.ceil(u_hi / float(c_land.capture_background_scan_step))), 2) + 1
        )
        at = int(np.argmax([profile(float(u)) for u in grid]))
        u_lo, u_hi = float(grid[max(at - 1, 0)]), float(grid[min(at + 1, grid.size - 1)])
    u_best = _golden_max(profile, u_lo, u_hi, width)
    for phi in (phi_lo * math.exp(u_best), min(phi_cap, phi_moment), phi_hi):
        if phi > 0.0:
            ll, r = loglik(phi)
            if ll > best_ll:
                best_ll, best_phi, best_rate = ll, phi, r
    return best_rate, ((1.0 / best_phi) if best_phi > 0.0 else math.inf)


@dataclass(frozen=True, slots=True)
class _Law:
    """The fitted two-regime law."""

    rate: float  # the background's gDNA rate
    size: float  # its negative-binomial size
    share: float  # the captured regime's share
    levels: np.ndarray  # float64[M] — captured levels, as folds over the background
    mix: np.ndarray  # float64[M] — their mixture weights
    shape: float  # the Gamma kernel's shape about each level
    n_steps: int
    converged: bool

    def log_captured(
        self, k: np.ndarray, S: np.ndarray, lgk1: np.ndarray, n_threads: int
    ) -> tuple[np.ndarray, np.ndarray]:
        """``(log b, posterior over the levels)`` of each count ``k`` on its opportunity ``S`` (``lgk1`` its
        ``log Γ(k + 1)``) under the captured mixture: at each level ``NegBinom(rate · level · S, shape)``, a Gamma
        kernel of that shape about the level."""
        post = np.empty((k.size, self.levels.size), dtype=np.float64)
        log_b = captured_rows(
            k,
            S,
            lgk1,
            self.rate * self.levels,
            self.shape,
            np.log(np.maximum(self.mix, _TINY)),
            float(CONSTANTS.calibration.rate_log_floor),
            post,
            n_threads,
        )
        return log_b, post


def _levels(
    k: np.ndarray, S: np.ndarray, counted: np.ndarray, rate: float, size: float, n_levels: int
):
    """``(levels, shape)`` — a log grid of captured levels from just above the background's own spread to the largest
    fold any counted object shows, and the Gamma kernel's shape, whose log-scale width is one grid step."""
    sigma = math.sqrt(math.log1p(1.0 / size)) if math.isfinite(size) and size > 0.0 else 0.0
    top = float(np.max(k[counted] / (rate * S[counted]))) if np.any(counted) else 1.0
    top = max(math.e, top)
    low = max(math.log(top) / float(n_levels), sigma, 0.0)
    grid = np.linspace(low, max(low + 1.0, math.log(top)), n_levels)
    step = float(grid[1] - grid[0]) if n_levels > 1 else 1.0
    return np.exp(grid), 1.0 / max(step * step, _TINY)


def _fit_law(
    k: np.ndarray,
    S: np.ndarray,
    w: np.ndarray,
    lgk1: np.ndarray,
    k_all: np.ndarray,
    S_all: np.ndarray,
    n_threads: int,
) -> _Law | None:
    """Fit the two regimes by EM on merged training rows ``(k, S)`` at weights ``w``, ``lgk1`` each count's
    ``log Γ(k + 1)``; ``None`` when no background rate can be read. ``(k_all, S_all)`` are the unmerged rows, for the
    starting rate. ``n_threads`` is the rows' thread budget (0: every core)."""
    c_cal, c_land = CONSTANTS.calibration, CONSTANTS.landscape
    half_fragment = float(c_cal.background_rate_shape)
    opp_floor = float(c_cal.opportunity_floor)
    n_levels, max_steps = int(c_land.capture_level_grid_points), int(c_land.capture_fit_max_steps)
    tolerance = float(c_land.capture_fit_tolerance)

    # Start the background at the rate of the lower half of the exposure, where capture is least; with too little
    # there, at the low side of the density distribution, and failing that at the pooled rate.
    order = np.argsort(k / S, kind="mergesort")
    cum = np.cumsum((w * S)[order])
    lower = np.zeros(k.size, dtype=bool)
    lower[order[cum <= 0.5 * cum[-1]]] = True
    low_k = float(np.dot(w[lower], k[lower])) if np.any(lower) else 0.0
    low_S = float(np.dot(w[lower], S[lower])) if np.any(lower) else 0.0
    one_sided = one_sided_rate(k_all, S_all)
    rate_low_side = (
        one_sided.rate
        if (one_sided.informative and one_sided.rate > 0.0)
        else float(np.dot(w, k)) / float(np.dot(w, S))
    )
    rate = low_k / low_S if (low_k >= half_fragment and low_S > opp_floor) else rate_low_side
    if not (math.isfinite(rate) and rate > 0.0):
        return None
    near = w * np.where(k <= math.e * np.maximum(1.0, rate_low_side * S), 1.0, 0.0)
    if float(np.dot(near, k)) >= half_fragment:
        rate, size = _fit_background(
            k, S, near, lgk1, rate, math.inf, unimodal=True, n_threads=n_threads
        )
    else:
        size = 1.0

    counted = k >= half_fragment
    mix = np.full(n_levels, 1.0 / float(n_levels), dtype=np.float64)
    share, previous, converged = 0.0, -math.inf, False
    step = 0
    for step in range(1, max_steps + 1):
        levels, shape = _levels(k, S, counted, rate, size, n_levels)
        law = _Law(rate, size, share, levels, mix, shape, step, False)
        log_a = _log_negbin(k, S, lgk1, rate, size, n_threads)
        log_b, post = law.log_captured(k, S, lgk1, n_threads)
        share = float(captured_share(log_a, log_b, w, n_threads))
        if share <= 0.0:
            rate, size = _fit_background(
                k, S, w, lgk1, rate, size, unimodal=False, n_threads=n_threads
            )
            return _Law(rate, size, 0.0, levels, mix, shape, step, True)
        loglik, w_captured, w_background = responsibilities(log_a, log_b, w, share, n_threads)
        converged = step >= 2 and abs(loglik - previous) <= tolerance * max(abs(loglik), 1.0)
        if converged or step == max_steps:
            break
        previous = loglik
        total = float(w_captured.sum())
        if total > _TINY:
            mix = np.maximum(level_mass(post, w_captured, n_threads) / total, _TINY)
            mix = mix / float(mix.sum())
        if float(w_background.sum()) > _TINY:
            rate, size = _fit_background(
                k, S, w_background, lgk1, rate, size, unimodal=True, n_threads=n_threads
            )
    if not converged:
        logger.warning(
            "calibration: the capture law stopped at its %d-step budget before its tolerance",
            max_steps,
        )
    return _Law(rate, size, share, levels, mix, shape, step, converged)


def _two_regimes(
    law: _Law, k: np.ndarray, S: np.ndarray, w: np.ndarray, lgk1: np.ndarray, n_threads: int
) -> tuple[bool, float, float]:
    """Does the library need two regimes? ``(yes, rate, size)``, the last two the single background's.

    The rival is one negative binomial of free dispersion. The two regimes must beat it by BIC, the captured mixture
    costing one parameter for its share and one for each level it uses, counted as its perplexity."""
    rate, size = _fit_background(
        k, S, w, lgk1, law.rate, law.size, unimodal=False, n_threads=n_threads
    )
    single = float(np.dot(w, _log_negbin(k, S, lgk1, rate, size, n_threads)))
    log_a = _log_negbin(k, S, lgk1, law.rate, law.size, n_threads)
    log_b, _ = law.log_captured(k, S, lgk1, n_threads)
    both = float(responsibilities(log_a, log_b, w, law.share, n_threads)[0])
    used = law.mix[law.mix > _TINY]
    perplexity = math.exp(-float(np.dot(used, np.log(used))))
    penalty = 0.5 * (1.0 + perplexity) * math.log(max(float(w.sum()), 2.0))
    return both - single > penalty, rate, size


def _read(
    law: _Law, k: np.ndarray, S: np.ndarray, allowed: np.ndarray, n_threads: int
) -> np.ndarray:
    """Each allowed object's efficiency from its count ``k`` on its opportunity ``S``; 1 elsewhere.

    The background's side of the comparison is the better of the fitted negative binomial and a Poisson at the
    object's own level inside the background's spread, so an object the background's own scatter reaches is never
    read as captured."""
    opp_floor = float(CONSTANTS.calibration.opportunity_floor)
    floor = float(CONSTANTS.calibration.rate_log_floor)
    out = np.ones(k.size, dtype=np.float64)
    sigma = (
        math.sqrt(math.log1p(1.0 / law.size)) if math.isfinite(law.size) and law.size > 0.0 else 0.0
    )
    spread = math.exp(sigma)
    active = np.flatnonzero(allowed & (S > opp_floor))
    idx = active[k[active] > spread * law.rate * S[active]]
    if idx.size == 0:
        return out
    ka, Sa = k[idx], S[idx]
    lgk1 = gammaln(ka + 1.0)
    mean = law.rate * Sa
    own = np.maximum(np.clip(ka / np.maximum(mean, _TINY), _TINY, spread) * mean, floor)
    log_a = np.maximum(
        _log_negbin(ka, Sa, lgk1, law.rate, law.size, n_threads), ka * np.log(own) - own - lgk1
    )
    log_b, post = law.log_captured(ka, Sa, lgk1, n_threads)
    with np.errstate(under="ignore", over="ignore"):
        gain = np.maximum(log_b - log_a, 0.0)
        moved = np.where(
            gain > 0.0,
            law.share
            * -np.expm1(-gain)
            / np.maximum((1.0 - law.share) * np.exp(-gain) + law.share, _TINY),
            0.0,
        )
    # the posterior mean log level under each Gamma kernel, never below the background
    log_level = np.maximum(
        digamma(law.shape + ka)[:, None] - np.log(law.shape / law.levels[None, :] + mean[:, None]),
        0.0,
    )
    out[idx] = np.exp(moved * (post * log_level).sum(axis=1))
    return out


def _visibility_weight(genic: np.ndarray, k: np.ndarray, S: np.ndarray, obs: np.ndarray) -> float:
    """``P(Poisson(k̃) >= 2)`` at ``k̃``, the genic regions' typical gDNA count: the shifted geometric mean
    ``exp(E[log(1 + k)]) − 1``, each region weighted by the unspliced fragments it holds."""
    ok = genic & np.isfinite(k) & np.isfinite(S) & (k >= 0.0) & np.isfinite(obs)
    ok &= S > float(CONSTANTS.calibration.opportunity_floor)
    reads = np.where(ok, np.maximum(obs, 0.0), 0.0)
    total = float(reads.sum())
    if total <= 0.0:
        return 0.0
    typical = math.expm1(float(np.dot(reads, np.log1p(np.where(ok, k, 0.0))) / total))
    return max(0.0, float(-math.expm1(-typical) - typical * math.exp(-typical)))


def _rna_share(exon: np.ndarray, k: np.ndarray, obs: np.ndarray, efficiency: np.ndarray) -> float:
    """The share of exon RNA fragments that the reading says capture added, ``Σ n_RNA (1 − 1 / c)₊ / Σ n_RNA``: at an
    efficiency ``c`` the uncaptured library accounts for ``1 / c`` of what is there."""
    rna = np.maximum(np.where(np.isfinite(obs), obs, 0.0) - np.where(np.isfinite(k), k, 0.0), 0.0)
    rna = np.where(exon, rna, 0.0)
    total = float(rna.sum())
    if total <= 0.0:
        return 0.0
    gain = np.where(efficiency > 1.0, 1.0 - 1.0 / np.maximum(efficiency, 1.0), 0.0)
    return float(np.dot(rna, gain) / total)


def _saturated(S: np.ndarray, efficiency: np.ndarray, genic: np.ndarray) -> float | None:
    """The objects' log efficiencies averaged by the captured gDNA each stands for, ``S · (c − 1)``; ``None`` when
    none departs."""
    use = genic & (efficiency > 1.0) & np.isfinite(S) & (S > 0.0)
    if not use.any():
        return None
    # the weight S (c − 1) in logs, against its largest: the product overflows long before the log does
    log_c = np.log(efficiency[use])
    log_weight = np.log(S[use]) + log_c + np.log1p(-1.0 / efficiency[use])
    weight = np.exp(log_weight - float(log_weight.max()))
    return math.exp(float(np.dot(weight, log_c)) / float(weight.sum()))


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
    """Read every region's and boundary's capture efficiency (module docstring).

    ``count`` is calibration's gDNA count on each object, ``eff`` its gDNA opportunity, ``obs`` its unspliced
    fragments and ``var_gdna`` the variance of its log gDNA fraction. ``boundary_conserved_share`` is each boundary's
    conserved crossing opportunity, its two sides summed: the weight a boundary trains the law at is that share of
    its crossing opportunity. ``n_threads`` is the law's thread budget (0: every core); it sets no bit.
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
    opp_floor, half_fragment = float(c_cal.opportunity_floor), float(c_cal.background_rate_shape)
    k_read_r, S_read_r = effective_counts(k_r, S_r, obs_r, vg_r, attenuate=False)
    k_read_b, S_read_b = effective_counts(k_b, S_b, obs_b, vg_b, attenuate=False)
    resolved = S_read_r > opp_floor

    def flat(
        reason: str, law: _Law | None = None, visibility: float = 0.0, rna: float = 0.0
    ) -> CaptureReading:
        return CaptureReading(
            efficiency_region=np.ones(n_r, dtype=np.float64),
            efficiency_boundary=np.ones(n_b, dtype=np.float64),
            resolved_region=resolved,
            saturation=1.0,
            weight=0.0,
            anchor=float(law.rate) if law is not None else 0.0,
            visibility_weight=float(visibility),
            rna_share=float(rna),
            captured_share=0.0,
            background_size=float(law.size) if law is not None else math.inf,
            n_steps=int(law.n_steps) if law is not None else 0,
            converged=bool(law.converged) if law is not None else True,
            reason=reason,
        )

    coarse = coarse_type_array(sig)
    genic_r = coarse != int(RegionType.INTERGENIC)
    exon_r = coarse == int(RegionType.EXON)
    genic_b = genic_r[lo] | genic_r[hi]

    # 1. the law, on the genic objects' attenuated pairs, a boundary at its conserved share of its opportunity
    k_train_r, S_train_r = effective_counts(k_r, S_r, obs_r, vg_r, attenuate=True)
    k_train_b, S_train_b = effective_counts(k_b, S_b, obs_b, vg_b, attenuate=True)
    live_r = genic_r & (S_train_r > opp_floor)
    live_b = genic_b & (S_train_b > opp_floor)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        conserved = np.where(
            S_b > opp_floor,
            np.clip(conserved_share / np.maximum(S_b, _TINY), 0.0, 1.0),
            0.0,
        )
    k_rows = np.concatenate([k_train_r[live_r], k_train_b[live_b]])
    S_rows = np.concatenate([S_train_r[live_r], S_train_b[live_b]])
    w_rows = np.concatenate([np.ones(int(live_r.sum()), dtype=np.float64), conserved[live_b]])
    keep = w_rows > 0.0
    k_rows, S_rows, w_rows = k_rows[keep], S_rows[keep], w_rows[keep]
    if (
        k_rows.size < 2
        or float(np.dot(w_rows, k_rows)) < half_fragment
        or float(np.dot(w_rows, S_rows)) <= opp_floor
    ):
        return flat("too little genic gDNA to read")
    k_u, S_u, w_u = _merge_rows(k_rows, S_rows, w_rows)
    lgk1_u = gammaln(k_u + 1.0)
    law = _fit_law(k_u, S_u, w_u, lgk1_u, k_rows, S_rows, n_threads)
    if law is None:
        return flat("no background gDNA rate")
    if law.share <= 0.0:
        return flat("no object departs from the background", law)

    # 2. the library test
    two, rate_single, size_single = _two_regimes(law, k_u, S_u, w_u, lgk1_u, n_threads)
    if not two:
        single = _Law(
            rate_single,
            size_single,
            0.0,
            law.levels,
            law.mix,
            law.shape,
            law.n_steps,
            law.converged,
        )
        return flat("one dispersed background explains the gDNA", single)

    # 3. each object's own reading
    c_r = _read(law, k_read_r, S_read_r, genic_r, n_threads)
    c_b = _read(law, k_read_b, S_read_b, genic_b, n_threads)
    if not (np.any(c_r != 1.0) or np.any(c_b != 1.0)):
        return flat("no object departs from the background", law)

    # 4. the library weights, on the pairs the readout supports: a rejected object moves neither
    visibility = _visibility_weight(genic_r, k_read_r, S_read_r, obs_r)
    rna = _rna_share(exon_r & resolved, k_read_r, obs_r, c_r)
    weight = visibility * min(1.0, rna / max(1.0 - rna, _TINY))
    if not (weight > 0.0):
        return flat("the gDNA is not measurable where the reads are", law, visibility, rna)

    saturation = _saturated(S_r, c_r, genic_r)
    if saturation is None:
        saturation = _saturated(S_b, c_b, genic_b)
    saturation = max(saturation or 1.0, 1.0) ** weight
    eff_r, eff_b = np.power(c_r, weight), np.power(c_b, weight)
    if not (
        math.isfinite(saturation) and np.all(np.isfinite(eff_r)) and np.all(np.isfinite(eff_b))
    ):
        raise ValueError("fit_capture_reading: rate dynamic range overflows float64.")
    return CaptureReading(
        efficiency_region=eff_r,
        efficiency_boundary=eff_b,
        resolved_region=resolved,
        saturation=float(saturation),
        weight=float(weight),
        anchor=float(law.rate),
        visibility_weight=float(visibility),
        rna_share=float(rna),
        captured_share=float(law.share),
        background_size=float(law.size),
        n_steps=int(law.n_steps),
        converged=bool(law.converged),
        reason="",
    )
