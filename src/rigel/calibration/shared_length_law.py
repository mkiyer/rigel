"""The EM's two fragment-length tables: one shared law, unless the data show a difference capture cannot make.

The E-step scores an unspliced fragment's length by the ratio of the two origins' tables, ``f_R(l) / f_G(l)``. Under
hybrid capture a fragment's capture weight belongs to its placement and not to its length. What gDNA's weight exceeds
RNA's by there is a term of its own (:class:`rigel.calibration.capture_eff_length.GdnaPlaceWeights`), so this ratio is of
the two length laws alone, and the rest of capture enters the normalisers. The two measured laws can be
read in different frames, though: gDNA's (``FLModels.gdna_pmf``) between genes, where few probes lie or many, RNA's
(``FLModels.rna_pmf``) from the spliced census, captured wherever RNA is, and a scorer handed the two as they stand
may read that frame difference as chemistry. So RNA's law is both origins' table by default, and gDNA's moves away from
it only as far as the data show a difference capture cannot have made, in two steps. Layer 2, opportunity.

1. **The capture mixture.** gDNA's law with a captured fraction ``c`` size-biased, ``G_c = (1 - c) g + c g l / mu_g``,
   ``c`` the fraction that best explains RNA's census, between none and ``kappa``, RNA's captured fraction from
   calibration's efficiencies (:func:`rigel.calibration.capture_eff_length.rna_captured_fraction`). The
   log-likelihood is concave in ``c`` with slope ``mu_r / mu_g - 1`` at ``c = 0``: capture only lengthens, so where
   RNA's census is no longer than gDNA's law, ``c = 0``. This shapes gDNA's table at full trust.
2. **How far it moves.** ``D²`` is the squared Hellinger distance between the two measured laws, ``N`` what sampling noise
   alone adds to it, and ``B²`` the most capture at ``kappa`` can make. What is left is a true difference, and the table
   moves by its part of the whole: ``w = max(D² − N − B², 0) / D²``. The table lies on the geometric path from RNA's law
   (``w = 0``) to ``G_c`` (``w = 1``), exact at both ends.

``B`` is a bound: if a fragment's capture weight grows at most in proportion to its length (its probe overlap does,
and saturates), the captured census's likelihood ratio to the uncaptured law is dominated in convex order by the
size-biased one, so the size-biased mixture at ``kappa`` is the worst case for every f-divergence, Hellinger's
included. A response that rewards length faster than proportionally lies outside that premise.

``w`` is the weight of a signal under noise, ``S / (S + N)``, the rule by which RNA's own law is smoothed (``fl``). A
switch took its place before: gDNA's own law, whole, as soon as the distance exceeded the noise by anything. Two equal
laws exceed it in every other library, by chance, and a noisy law then scored every unspliced fragment at full strength.
The sampling noise is each law's own estimator's variance (its own-count posterior at its fitted smoothing), read at the
null's common law. A law that no fragment measured is the anchor, a fallback rather than a measurement, so it shows no
difference: one law.

Gate: ``tests/calibration/test_shared_length_law.py``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .numeric import bisect_to_adjacent

__all__ = [
    "LengthDecision",
    "LengthTables",
    "capture_bound",
    "capture_mixture",
    "geometric_path",
    "hellinger_sq",
    "sampling_noise",
    "shared_length_law",
    "size_biased",
    "trust",
]


@dataclass(frozen=True, slots=True)
class LengthDecision:
    """What the shared law decided, and from what.

    ``rna_captured_fraction`` RNA's captured fraction, the module's ``kappa``; ``captured`` the capture mixture's ``c``
    in ``[0, kappa]``; ``contrast`` what sampling noise leaves of the laws' distance ``D``, and ``bound`` ``B``, both
    Hellinger distances; ``noise`` the squared distance that sampling noise alone adds; ``weight`` ``w``, 0 for one law and 1 for gDNA's own law whole.
    """

    rna_captured_fraction: float
    captured: float
    contrast: float
    bound: float
    noise: float
    weight: float


@dataclass(frozen=True, slots=True)
class LengthTables:
    """The EM's two length tables, and the law RNA's normaliser carries capture from.

    ``rna`` is ``FLModels.rna_pmf`` itself; ``gdna`` the scorer's gDNA table; ``gdna_uncaptured`` gDNA's uncaptured law
    (``FLModels.gdna_pmf``), the law calibration's capture efficiencies are read on. The scorer and RNA's normaliser
    read the same three (:func:`rigel.calibration.capture_eff_length.transcript_capture_eff_lengths`).
    """

    rna: np.ndarray
    gdna: np.ndarray
    gdna_uncaptured: np.ndarray
    decision: LengthDecision


def hellinger_sq(a: np.ndarray, b: np.ndarray) -> float:
    """``Σ_l (√a_l − √b_l)²``: the squared Hellinger distance of two normalised laws, at most 2."""
    return float(((np.sqrt(a) - np.sqrt(b)) ** 2).sum())


def size_biased(g: np.ndarray, c: float) -> np.ndarray:
    """``(1 − c) g + c g l / mu_g``, normalised: ``g`` with a fraction ``c`` of its fragments size-biased."""
    L = np.arange(g.size, dtype=np.float64)
    mu = float(g @ L)
    if c <= 0.0 or mu <= 0.0:
        return g.copy()
    out = (1.0 - c) * g + c * g * L / mu
    return out / out.sum()


def capture_mixture(g: np.ndarray, r: np.ndarray, kappa: float) -> tuple[np.ndarray, float]:
    """``(G_c, c)``: gDNA's law brought into RNA's captured frame as far as capture can move it.

    ``c`` maximises ``Σ_l r(l) log(1 + c (l / mu_g − 1))`` over ``[0, kappa]``. The objective is concave (the mixture is
    normalised for every ``c``), so its slope falls through ``c`` and bisection to machine precision finds the root; at
    ``c = 0`` the slope is ``mu_r / mu_g − 1``, so ``c = 0`` and ``G_c`` is ``g`` itself wherever RNA's census is no
    longer than ``g``. ``kappa ≤ 1`` (it is a mean of ``1 − 1/c_region``), so the mixture is never negative.
    """
    L = np.arange(g.size, dtype=np.float64)
    mu = float(g @ L)
    if not np.isfinite(kappa) or kappa > 1.0:
        raise ValueError(f"capture_mixture: kappa must be finite and <= 1.0, got {kappa!r}")
    if kappa <= 0.0 or mu <= 0.0:
        return g.copy(), 0.0
    both = (r > 0.0) & (g > 0.0)
    rise = (g * L / mu - g)[both]
    weight, base = r[both], g[both]

    def slope(c: float) -> float:
        # at c = 1 the mixture is 0 at length 0, and the slope is -inf
        with np.errstate(divide="ignore"):
            return float((weight * rise / (base + c * rise)).sum())

    if slope(0.0) <= 0.0:
        return g.copy(), 0.0
    if slope(kappa) >= 0.0:
        return size_biased(g, kappa), float(kappa)
    lo, _ = bisect_to_adjacent(lambda c: slope(c) > 0.0, 0.0, float(kappa))
    return size_biased(g, lo), lo


def capture_bound(g: np.ndarray, kappa: float) -> float:
    """``B²``: the squared Hellinger distance capture at captured fraction ``kappa`` can put between ``g`` and its
    captured census, the size-biased mixture being the worst case (module docstring). 0 with no capture."""
    if kappa <= 0.0:
        return 0.0
    return hellinger_sq(g, size_biased(g, kappa))


def sampling_noise(g: np.ndarray, r: np.ndarray, var_g: np.ndarray, var_r: np.ndarray) -> float:
    """The squared Hellinger distance two noisy estimates of one law would show: ``Σ_l (Var g_l + Var r_l) / 4 M_l``,
    ``M = (g + r) / 2``, the delta method at the null's common law. The reference is the null's, not each law's own: at
    a length where one law is all but empty, its own delta method would divide its noise by nearly nothing and call
    any gap noise."""
    m = 0.5 * (g + r)
    on = m > 0.0
    return float(((var_g + var_r)[on] / (4.0 * m[on])).sum())


def trust(distance_sq: float, noise: float, bound_sq: float) -> float:
    """``w = max(D² − N − B², 0) / D²``: the part of the squared distance between the two measured laws that neither
    sampling noise nor capture can make. 0 where they make all of it, and never 1 where there is noise."""
    if distance_sq <= 0.0:
        return 0.0
    return max(distance_sq - noise - bound_sq, 0.0) / distance_sq


def geometric_path(r: np.ndarray, G: np.ndarray, w: float) -> np.ndarray:
    """``normalize(r^(1−w) G^w)``: exactly ``r`` at ``w = 0`` and exactly ``G`` at ``w = 1``, no logarithm at either
    end. Between them, a length only one law holds keeps the smallest positive double, so no length either law admits
    becomes impossible; when the two supports are disjoint, falls back to the linear mixture ``(1 − w) r + w G`` so
    both endpoints remain continuous and every supported length stays positive."""
    if w <= 0.0:
        return r.copy()
    if w >= 1.0:
        return G.copy()
    both = (r > 0.0) & (G > 0.0)
    if not np.any(both):
        t = (1.0 - w) * r + w * G
        s = float(t.sum())
        return t / s if s > 0.0 else np.zeros(r.size, dtype=np.float64)
    log_t = np.full(r.size, -np.inf)
    log_t[both] = (1.0 - w) * np.log(r[both]) + w * np.log(G[both])
    t = np.zeros(r.size)
    t[both] = np.exp(log_t[both] - log_t[both].max())
    t[((r > 0.0) | (G > 0.0)) & ~both] = np.finfo(np.float64).tiny
    return t / t.sum()


def shared_length_law(
    rna_pmf: np.ndarray,
    gdna_pmf: np.ndarray,
    rna_var: np.ndarray,
    gdna_var: np.ndarray,
    kappa: float,
    measured: bool,
) -> LengthTables:
    """The EM's two length tables from the two measured laws, their sampling variances and RNA's captured fraction.

    ``rna_pmf`` is the RNA table untouched. gDNA's lies on the geometric path from ``rna_pmf`` itself (``w = 0``) to the
    capture mixture ``G_c`` (``w = 1``), as far as neither sampling noise nor capture can make the laws' distance
    (:func:`trust`). Both laws are normalised already (``FLModels``) and are read as given. ``measured`` False (one of
    them has no fragment of its own) is one law, ``rna_pmf`` for both, with no contrast, mixture or noise read.
    """
    r = np.asarray(rna_pmf, dtype=np.float64)
    g = np.asarray(gdna_pmf, dtype=np.float64)
    if not measured:
        return LengthTables(
            rna=r,
            gdna=r.copy(),
            gdna_uncaptured=g,
            decision=LengthDecision(
                rna_captured_fraction=float(kappa),
                captured=0.0,
                contrast=0.0,
                bound=float(np.sqrt(capture_bound(g, kappa))),
                noise=0.0,
                weight=0.0,
            ),
        )
    tilted, captured = capture_mixture(g, r, kappa)
    noise = sampling_noise(
        g, r, np.asarray(gdna_var, dtype=np.float64), np.asarray(rna_var, dtype=np.float64)
    )
    distance_sq = float(hellinger_sq(g, r))
    contrast_sq = max(distance_sq - noise, 0.0)
    bound_sq = capture_bound(g, kappa)
    weight = trust(distance_sq, noise, bound_sq)
    return LengthTables(
        rna=r,
        gdna=geometric_path(r, tilted, weight),
        gdna_uncaptured=g,
        decision=LengthDecision(
            rna_captured_fraction=float(kappa),
            captured=float(captured),
            contrast=float(np.sqrt(contrast_sq)),
            bound=float(np.sqrt(bound_sq)),
            noise=noise,
            weight=weight,
        ),
    )
