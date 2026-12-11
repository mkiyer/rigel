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
from scipy.special import betaln, digamma, gammaln

from ..config import CONSTANTS
from .gdna_density import _golden_max, one_sided_rate
from .intron_departure import mixture_score
from .numeric import bisect_to_adjacent
from .region_arrays import boundary_region_indices
from .signature import RegionType, coarse_type_array
from .simplex_logodds import block_rows

__all__ = ["CaptureReading", "effective_counts", "fit_capture_reading"]

logger = logging.getLogger(__name__)

_TINY = float(np.finfo(np.float64).tiny)
#: Past this size a difference of two log-gammas has lost every digit; the log-beta form keeps them.
_LOG_GAMMA_SIZE_LIMIT = 1.0 / math.sqrt(float(np.finfo(np.float64).eps))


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


def _captured_share(log_ratio: np.ndarray, weight: np.ndarray) -> float:
    """The share ``π`` that maximises ``Σ weight · log((1 − π) + π exp(log_ratio))`` on ``[0, 1]``."""
    with np.errstate(over="ignore", under="ignore", divide="ignore", invalid="ignore"):
        low = float(np.dot(weight, mixture_score(log_ratio, _TINY)))
        if not (low > 0.0):
            return 0.0
        high = float(np.dot(weight, mixture_score(log_ratio, 1.0)))
        if math.isfinite(high) and high >= 0.0:
            return 1.0
        lo, hi = bisect_to_adjacent(
            lambda share: float(np.dot(weight, mixture_score(log_ratio, share))) > 0.0, _TINY, 1.0
        )
        return 0.5 * (lo + hi)


def _negbin_coeff(k: np.ndarray, size: float) -> np.ndarray:
    """``log Γ(k + size) − log Γ(size) − log Γ(k + 1)``, 0 at ``k = 0``."""
    out = np.zeros(k.shape, dtype=np.float64)
    pos = k > 0.0
    if np.any(pos):
        kp = k[pos]
        if size <= _LOG_GAMMA_SIZE_LIMIT:
            out[pos] = gammaln(kp + size) - math.lgamma(size) - gammaln(kp + 1.0)
        else:
            out[pos] = -np.log(kp) - betaln(kp, size)
    return out


def _log_negbin(k: np.ndarray, lam: np.ndarray, size: float) -> np.ndarray:
    """``log P(X = k)`` for ``X ~ NegBinom(mean lam, size)`` at real ``k >= 0``; ``size = inf`` is the Poisson."""
    lam = np.maximum(lam, CONSTANTS.calibration.rate_log_floor)
    if not math.isfinite(size):
        return np.where(k > 0.0, k * np.log(lam), 0.0) - lam - gammaln(k + 1.0)
    shrink = np.log1p(lam / size)
    out = _negbin_coeff(k, size) - size * shrink
    pos = k > 0.0
    if np.any(pos):
        out[pos] += k[pos] * (np.log(lam[pos]) - math.log(size) - shrink[pos])
    return out


def _log_captured(
    k: np.ndarray,
    S: np.ndarray,
    rate: float,
    levels: np.ndarray,
    shape: float,
    coeff: np.ndarray | None = None,
) -> np.ndarray:
    """``float64[n, M]`` — each count's log likelihood at each captured level: ``NegBinom(rate · level · S, shape)``,
    a Gamma kernel of that shape about the level. Evaluated in row tiles."""
    n, m = k.size, levels.size
    out = np.empty((n, m), dtype=np.float64)
    if coeff is None:
        coeff = _negbin_coeff(k, shape)
    log_shape, inv_shape = math.log(shape), 1.0 / shape
    floor = float(CONSTANTS.calibration.rate_log_floor)
    rates = rate * levels
    step = max(1, block_rows(m, CONSTANTS.resources.capture_tile_cell_bytes))
    for r0 in range(0, n, step):
        sl = slice(r0, min(r0 + step, n))
        lam = np.maximum(S[sl, None] * rates[None, :], floor)
        shrink = np.log1p(lam * inv_shape)
        ks = k[sl]
        pos = ks > 0.0
        tile = coeff[sl, None] - shape * shrink
        if np.any(pos):
            tile[pos] += ks[pos, None] * (np.log(lam[pos]) - log_shape - shrink[pos])
        out[sl] = tile
    return out


def _fit_background(
    k: np.ndarray,
    S: np.ndarray,
    w: np.ndarray,
    rate: float,
    size: float,
    *,
    unimodal: bool,
) -> tuple[float, float]:
    """The weighted maximum-likelihood ``(rate, size)`` of one negative binomial ``NegBinom(rate · S, size)``.

    The rate is solved by Newton on its log at each dispersion ``1 / size``, and the dispersion by a golden-section
    search on its log up to ``bracket_headroom`` times its moment estimate. ``unimodal`` holds the size at 1 or more,
    where the Gamma has no pole at zero: a background free to pile up at zero would absorb the empty objects of a
    sparse library and leave the captured regime everything that holds a fragment."""
    wk, wS = float(np.dot(w, k)), float(np.dot(w, S))
    if not (wk > 0.0 and wS > 0.0):
        return rate, size
    c_cal, c_land = CONSTANTS.calibration, CONSTANTS.landscape
    floor = float(c_cal.rate_log_floor)
    pos = k > 0.0
    kp, Sp, wp = k[pos], S[pos], w[pos]
    Sz, wz = S[~pos], w[~pos]
    log_kp, gammaln_kp1 = np.log(kp), gammaln(kp + 1.0)

    def rate_at(phi: float) -> float:
        if phi <= 0.0:
            return wk / wS
        s = 1.0 / phi
        log_rate = math.log(max(wk / wS, _TINY))
        kps = kp + s
        for _ in range(int(c_land.capture_background_newton_steps)):
            r = math.exp(log_rate)
            g1, g2 = wk, 0.0
            if kp.size:
                mean = Sp * r
                inv = 1.0 / (s + mean)
                term = wp * kps * (mean * inv)
                g1 -= float(term.sum())
                g2 -= float(s * np.dot(term, inv))
            if Sz.size:
                mean = Sz * r
                inv = 1.0 / (s + mean)
                term = wz * (s * mean * inv)
                g1 -= float(term.sum())
                g2 -= float(s * np.dot(term, inv))
            if not (math.isfinite(g1) and math.isfinite(g2) and g2 < 0.0):
                break
            step = max(-1.0, min(1.0, g1 / g2))
            log_rate -= step
            if abs(step) <= float(c_land.capture_background_newton_tol):
                break
        return math.exp(log_rate)

    def loglik(phi: float) -> tuple[float, float]:
        r = rate_at(phi)
        if phi <= 0.0:
            ll = 0.0
            if Sz.size:
                ll -= float(np.dot(wz, np.maximum(r * Sz, floor)))
            if kp.size:
                lam_p = np.maximum(r * Sp, floor)
                ll += float(np.dot(wp, kp * np.log(lam_p) - lam_p - gammaln_kp1))
            return ll, r
        s = 1.0 / phi
        ll = 0.0
        if Sz.size:
            ll += float(np.dot(wz, -s * np.log1p(np.maximum(r * Sz, floor) / s)))
        if kp.size:
            lam_p = np.maximum(r * Sp, floor)
            shrink = np.log1p(lam_p / s)
            coeff = (
                (gammaln(kp + s) - math.lgamma(s) - gammaln_kp1)
                if s <= _LOG_GAMMA_SIZE_LIMIT
                else (-log_kp - betaln(kp, s))
            )
            ll += float(
                np.dot(wp, coeff - s * shrink + kp * (np.log(lam_p) - math.log(s) - shrink))
            )
        return ll, r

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
    phi_hi = min(phi_cap, float(c_cal.bracket_headroom) * max(phi_moment, phi_now))
    if phi_hi <= 0.0:
        return best_rate, math.inf
    phi_lo = min(float(c_cal.background_fit_tolerance), 0.5 * phi_hi)
    u_hi = math.log(phi_hi / phi_lo)
    width = math.sqrt(float(c_cal.background_fit_tolerance)) * max(u_hi, 1.0)
    u_best = _golden_max(lambda u: loglik(phi_lo * math.exp(u))[0], 0.0, u_hi, width)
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

    def log_captured(self, k: np.ndarray, S: np.ndarray, coeff: np.ndarray | None = None):
        """``(log b, posterior over the levels)`` of each count under the captured mixture."""
        log_qb = _log_captured(k, S, self.rate, self.levels, self.shape, coeff)
        log_qb += np.log(np.maximum(self.mix, _TINY))[None, :]
        top = log_qb.max(axis=1)
        with np.errstate(under="ignore"):
            post = np.exp(log_qb - top[:, None])
        total = np.maximum(post.sum(axis=1), _TINY)
        return top + np.log(total), post / total[:, None]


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
    k: np.ndarray, S: np.ndarray, w: np.ndarray, k_all: np.ndarray, S_all: np.ndarray
) -> _Law | None:
    """Fit the two regimes by EM on merged training rows ``(k, S)`` at weights ``w``; ``None`` when no background rate
    can be read. ``(k_all, S_all)`` are the unmerged rows, for the starting rate."""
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
        rate, size = _fit_background(k, S, near, rate, math.inf, unimodal=True)
    else:
        size = 1.0

    counted = k >= half_fragment
    mix = np.full(n_levels, 1.0 / float(n_levels), dtype=np.float64)
    share, previous, converged = 0.0, -math.inf, False
    step = 0
    for step in range(1, max_steps + 1):
        levels, shape = _levels(k, S, counted, rate, size, n_levels)
        law = _Law(rate, size, share, levels, mix, shape, step, False)
        log_a = _log_negbin(k, rate * S, size)
        log_b, post = law.log_captured(k, S, _negbin_coeff(k, shape))
        share = _captured_share(log_b - log_a, w)
        if share <= 0.0:
            rate, size = _fit_background(k, S, w, rate, size, unimodal=False)
            return _Law(rate, size, 0.0, levels, mix, shape, step, True)
        log_num = math.log(share) + log_b
        log_den = np.logaddexp(math.log1p(-share) + log_a, log_num) if share < 1.0 else log_b
        loglik = float(np.dot(w, log_den))
        converged = step >= 2 and abs(loglik - previous) <= tolerance * max(abs(loglik), 1.0)
        if converged or step == max_steps:
            break
        previous = loglik
        with np.errstate(under="ignore"):
            captured = (
                np.exp(np.minimum(log_num - log_den, 0.0)) if share < 1.0 else np.ones_like(log_b)
            )
        w_captured, w_background = w * captured, w * (1.0 - captured)
        total = float(w_captured.sum())
        if total > _TINY:
            mix = np.maximum((w_captured[:, None] * post).sum(axis=0) / total, _TINY)
            mix = mix / float(mix.sum())
        if float(w_background.sum()) > _TINY:
            rate, size = _fit_background(k, S, w_background, rate, size, unimodal=True)
    if not converged:
        logger.warning(
            "calibration: the capture law stopped at its %d-step budget before its tolerance",
            max_steps,
        )
    return _Law(rate, size, share, levels, mix, shape, step, converged)


def _two_regimes(
    law: _Law, k: np.ndarray, S: np.ndarray, w: np.ndarray
) -> tuple[bool, float, float]:
    """Does the library need two regimes? ``(yes, rate, size)``, the last two the single background's.

    The rival is one negative binomial of free dispersion. The two regimes must beat it by BIC, the captured mixture
    costing one parameter for its share and one for each level it uses, counted as its perplexity."""
    rate, size = _fit_background(k, S, w, law.rate, law.size, unimodal=False)
    single = float(np.dot(w, _log_negbin(k, rate * S, size)))
    log_a = _log_negbin(k, law.rate * S, law.size)
    log_b, _ = law.log_captured(k, S, _negbin_coeff(k, law.shape))
    both = float(
        np.dot(
            w,
            np.logaddexp(math.log1p(-law.share) + log_a, math.log(law.share) + log_b)
            if law.share < 1.0
            else log_b,
        )
    )
    used = law.mix[law.mix > _TINY]
    perplexity = math.exp(-float(np.dot(used, np.log(used))))
    penalty = 0.5 * (1.0 + perplexity) * math.log(max(float(w.sum()), 2.0))
    return both - single > penalty, rate, size


def _read(law: _Law, k: np.ndarray, S: np.ndarray, allowed: np.ndarray) -> np.ndarray:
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
    mean = law.rate * Sa
    own = np.maximum(np.clip(ka / np.maximum(mean, _TINY), _TINY, spread) * mean, floor)
    log_a = np.maximum(_log_negbin(ka, mean, law.size), ka * np.log(own) - own - gammaln(ka + 1.0))
    log_b, post = law.log_captured(ka, Sa)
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
    excess = np.where(
        genic & (efficiency > 1.0), np.where(np.isfinite(S), S, 0.0) * (efficiency - 1.0), 0.0
    )
    total = float(excess.sum())
    if total <= 0.0:
        return None
    return math.exp(float(np.dot(excess, np.log(np.maximum(efficiency, 1.0)))) / total)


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
) -> CaptureReading:
    """Read every region's and boundary's capture efficiency (module docstring).

    ``count`` is calibration's gDNA count on each object, ``eff`` its gDNA opportunity, ``obs`` its unspliced
    fragments and ``var_gdna`` the variance of its log gDNA fraction. ``boundary_conserved_share`` is each boundary's
    conserved crossing opportunity, its two sides summed: the weight a boundary trains the law at is that share of
    its crossing opportunity.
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
    law = _fit_law(k_u, S_u, w_u, k_rows, S_rows)
    if law is None:
        return flat("no background gDNA rate")
    if law.share <= 0.0:
        return flat("no object departs from the background", law)

    # 2. the library test
    two, rate_single, size_single = _two_regimes(law, k_u, S_u, w_u)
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
    c_r = _read(law, k_read_r, S_read_r, genic_r)
    c_b = _read(law, k_read_b, S_read_b, genic_b)
    if not (np.any(c_r != 1.0) or np.any(c_b != 1.0)):
        return flat("no object departs from the background", law)

    # 4. the library weights
    visibility = _visibility_weight(genic_r, k_r, S_r, obs_r)
    rna = _rna_share(exon_r, k_r, obs_r, c_r)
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
