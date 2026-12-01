"""The locks' departure: what a locked object's two strands can share, estimated per library (layer 5).

An object whose annotation admits no RNA strand is locked: an intergenic region, or a boundary beside one. Every
unspliced fragment it holds is gDNA by structure. gDNA is double-stranded, so its fragments land on either genome strand
evenly, while a transcribed molecule lands on the plus column at κ or ``1 − κ`` by its strand. A locked object's two
columns therefore say whether its count can be gDNA: what one column holds beyond the other cannot, and at a perfect
protocol its gDNA is at most twice the smaller column, the part the two strands can share.

A stranded library measures it, in the introns' departure prior's two groups (:mod:`.intron_departure`), with the lock
in the background's place. Given the object's count ``n``, its plus-column count ``u`` reads its gDNA share ``f``
through ``u ~ Binom(n, p(f))``, the strand likelihood the solve itself uses::

    null       f = 1, every fragment gDNA:                       a = Binom(u; n, ½)
    departed   a share 1 − f is transcribed from one strand, f uniform on [0, 1], the strand either one:
               p_s(f) = f/2 + (1 − f)·q_s,   q₊ = κ,  q₋ = 1 − κ
               b_s = ∫₀¹ Binom(u; n, p_s(f)) df,   b = (b₊ + b₋)/2     differences of regularised incomplete betas

    L_j(ε) = (1 − ε)·a_j + ε·b_j

ε is the library's rate of departed locked objects, and ε̂ its maximum-likelihood value on ``[0, 1]``: the log-likelihood
is concave in ε (each term the log of an affine function), so its slope has one root, found by bisection to adjacent
floats, or the maximum is at an end. It has no prior and no setting, because ε = 0 is the lock as it stands.

A locked object is gDNA until its own strands say otherwise. The two groups' posterior, ``(1 − ε̂)·a / L(ε̂)``, would
move an object whose strands say nothing (``b = a``: a single fragment) to ``1 − ε̂`` on the library's rate alone. So
the weight the lock keeps is that posterior over its prior::

    w = min(1, a / L(ε̂)) = 1 / (1 + ε̂·(b/a − 1)₊)

the lock holds an object unless the library's law of locked objects explains its strands better than the lock does.
Where ``b ≤ a`` the object is all gDNA at any ε̂. Where its strands favour the departed reading, ε̂ tempers how far
they are believed: one one-sided object among thousands of balanced ones departs less than the same object where many
do, and at ε̂ = 1 it departs by ``a/b``. Its departed weight, ``1 − w``, is the part of the posterior its own strands
added to the prior, ``(P(departed | u) − ε̂)/(1 − ε̂)``, and never exceeds the posterior.

Its gDNA share is ``φ = w + (1 − w)·f̄``, ``f̄`` the departed posterior mean of ``f``; the rest, ``1 − φ``, is
transcribed, split between the strands by their posterior weights. The two parts of φ are different things. ``w`` is
the part of the object that is still a lock: structurally pure gDNA, a count. ``(1 − w)·f̄`` is the departed reading's
gDNA, an estimate with a width, as any single-strand slot's is. ``Var(log φ)`` is the spread of ``log f`` over the two groups, the
departed one integrated in the log domain over its posterior: a lock whose strands share about one fragment, give or take one, is
wider than the landscape's location floor and does not train it.

Four properties hold by construction. A lock whose own strands do not favour the departed reading is the lock, whatever
the library's rate. At κ = ½ every ``p_s`` is ½, ``b = a``, the likelihood is flat, and every share
is 1: an unstranded library is the lock. Under the null ``E[b/a] = 1``, so an all-gDNA library's slope at ε = 0 has mean
zero and ε̂ is 0 or of sampling size: binomial noise is not read as departure, as the bare shared part
``2·min(u, n − u)`` would read it. And transcription on both strands in equal amounts stays in the shared part: the
strands cannot see it, and it remains gDNA.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.stats import binom

from ..config import CONSTANTS
from .intron_departure import mixture_score
from .numeric import beta_interval_moments, bisect_to_adjacent

__all__ = ["LockFit", "fit_lock_departure"]


@dataclass(frozen=True, slots=True)
class LockFit:
    """The locks' departure for one library, per object, aligned with the fit's inputs.

    ``departure`` is ε̂ and ``n_objects`` the locked objects holding a fragment. ``evidence`` is what the strands say
    for ε̂ over the lock, in nats: 0 where the lock stands. ``share`` is each object's gDNA share φ, ``kept`` the part
    of it that is still a lock, ``w``, ``rna_pos`` and ``rna_neg`` the transcribed remainder by strand (they sum to 1
    with the share), and ``variance`` is ``Var(log φ)``: 0 where the object is all gDNA."""

    departure: float
    n_objects: int
    evidence: float
    share: np.ndarray
    kept: np.ndarray
    rna_pos: np.ndarray
    rna_neg: np.ndarray
    variance: np.ndarray


def _departed(plus, count, q: float):
    """One strand's departed reading, its RNA on the plus column at rate ``q``: the log marginal likelihood
    ``log b_s``, the posterior mean of the gDNA share ``f``, and the mean and variance of ``log f``. With
    ``p = f/2 + (1 − f)·q`` uniform on its range, ``p``'s posterior is a ``Beta(u + 1, n − u + 1)`` truncated to
    ``[min(q, ½), max(q, ½)]``, integrated in the log domain so deep strand counts never underflow."""
    a, b = plus + 1.0, count - plus + 1.0
    nodes = int(CONSTANTS.calibration.departure_quadrature_nodes)
    log_span, mean, log_mean, log_var = beta_interval_moments(a, b, q, 0.5, nodes=nodes)
    log_mass = log_span - np.log(count + 1.0) - np.log(abs(0.5 - q))
    return log_mass, mean, log_mean, log_var


def _slope(d, eps: float, mult=None) -> float:
    """``d/dε Σ log L_j`` from each object's ``d = log b − log a``, the introns' score summed (weighted by pair
    multiplicity ``mult`` when deduplicated); ``±∞`` at an end where a term's likelihood vanishes."""
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        score = mixture_score(d, eps)
        return float((score * mult).sum() if mult is not None else score.sum())


def _departure(d, mult=None) -> float:
    """ε̂: the root of the log-likelihood's slope on ``(0, 1)``, or the end it rises or falls to."""
    if not _slope(d, float(np.finfo(np.float64).tiny), mult) > 0.0:
        return 0.0
    if _slope(d, 1.0, mult) >= 0.0:
        return 1.0
    lo, hi = bisect_to_adjacent(lambda eps: _slope(d, eps, mult) > 0.0, 0.0, 1.0)
    return 0.5 * (lo + hi)


def _gain(d, eps: float, mult=None) -> float:
    """``Σ log(L_j(ε)/a_j)``, the strands' log-likelihood at ε over the lock: ``log((1 − ε) + ε·e^d)`` per object,
    written so that neither sign of ``d`` overflows."""
    e = np.exp(-np.abs(d))
    with np.errstate(divide="ignore"):
        term = np.where(d > 0.0, d + np.log(eps + (1.0 - eps) * e), np.log1p(eps * (e - 1.0)))
    return float((term * mult).sum() if mult is not None else term.sum())


def fit_lock_departure(plus, minus, kappa: float) -> LockFit:
    """The locks' departure for a library's locked objects: their unspliced counts on the two genome-strand columns and
    the library's RNA sense fraction κ, ½ where the strand channel is dead. Returns :class:`LockFit`, every array
    aligned with the inputs; an object holding no fragment keeps the lock."""
    u = np.asarray(plus, np.float64).ravel()
    v = np.asarray(minus, np.float64).ravel()
    if u.shape != v.shape:
        raise ValueError(f"plus {u.shape} and minus {v.shape} must be aligned per locked object")
    if np.any(u != np.floor(u)) or np.any(v != np.floor(v)):
        # a fraction has no binomial probability
        raise ValueError("the strand counts must be whole fragments, as the scan tallies them")
    size = u.shape[0]
    share, kept, variance = np.ones(size), np.ones(size), np.zeros(size)
    rna_pos, rna_neg = np.zeros(size), np.zeros(size)
    held = (u + v) > 0.0
    n_objects = int(held.sum())
    if n_objects == 0 or kappa == 0.5:  # no fragment or no strand: the lock stands
        return LockFit(0.0, n_objects, 0.0, share, kept, rna_pos, rna_neg, variance)
    plus_held, count_held = u[held], (u + v)[held]
    # Deduplicate (plus, count) pairs: genome-scale lock tables repeat shallow counts heavily, so evaluating the
    # quadrature and bisection on unique pairs gives identical per-object values at a small fraction of the work.
    keys = np.empty(n_objects, dtype=[("u", np.float64), ("n", np.float64)])
    keys["u"] = plus_held
    keys["n"] = count_held
    uniq, inv, mult_int = np.unique(keys, return_inverse=True, return_counts=True)
    u_uniq, count = uniq["u"], uniq["n"]
    mult = mult_int.astype(np.float64)

    log_a = binom.logpmf(u_uniq, count, 0.5)
    log_b_pos, f_pos, l1_pos, v_pos = _departed(u_uniq, count, float(kappa))
    log_b_neg, f_neg, l1_neg, v_neg = _departed(u_uniq, count, 1.0 - float(kappa))
    log_total = np.logaddexp(log_b_pos, log_b_neg)
    # A single fragment has p₊(f) + p₋(f) = 1 identically, so b = a = ½; set d = 0 directly so roundoff cannot nudge it.
    d = np.where(count == 1.0, 0.0, log_total - np.log(2.0) - log_a)
    eps = _departure(d, mult)
    if eps == 0.0:
        return LockFit(0.0, n_objects, 0.0, share, kept, rna_pos, rna_neg, variance)
    with np.errstate(over="ignore"):
        # gDNA until proven otherwise: the lock's posterior over its prior, min(1, a/L), so the library's rate tempers
        # a lock its own strands move and never moves one by itself
        w = 1.0 / (1.0 + eps * np.expm1(np.maximum(d, 0.0)))
    finite_tot = np.isfinite(log_total)
    safe_tot = np.where(finite_tot, log_total, 0.0)
    s_pos = np.where(finite_tot, np.exp(log_b_pos - safe_tot), 0.0)
    s_neg = np.where(finite_tot, np.exp(log_b_neg - safe_tot), 0.0)
    mean = s_pos * f_pos + s_neg * f_neg

    def over_strands(pos, neg):
        # a strand's reading the counts rule out carries no weight, whatever its own moments are
        return np.where(s_pos > 0.0, s_pos * pos, 0.0) + np.where(s_neg > 0.0, s_neg * neg, 0.0)

    with np.errstate(invalid="ignore"):
        # log f over the two groups: 0 where the object is all gDNA, the departed posterior's own log f otherwise;
        # decomposed by the law of total variance so tight posteriors never lose digits to cancellation
        first = (1.0 - w) * over_strands(l1_pos, l1_neg)
        within = (1.0 - w) * over_strands(v_pos, v_neg)
        between = (1.0 - w) * over_strands(
            (l1_pos - first) ** 2, (l1_neg - first) ** 2
        ) + w * first * first
        var = np.where(w < 1.0, within + between, 0.0)
        var = np.where(np.isfinite(var), var, np.inf)
    share_u = w + (1.0 - w) * mean
    rna_pos_u = (1.0 - w) * s_pos * (1.0 - f_pos)
    rna_neg_u = (1.0 - w) * s_neg * (1.0 - f_neg)
    share[held] = share_u[inv]
    kept[held] = w[inv]
    rna_pos[held] = rna_pos_u[inv]
    rna_neg[held] = rna_neg_u[inv]
    variance[held] = var[inv]
    return LockFit(
        float(eps),
        n_objects,
        max(_gain(d, eps, mult), 0.0),
        share,
        kept,
        rna_pos,
        rna_neg,
        variance,
    )
