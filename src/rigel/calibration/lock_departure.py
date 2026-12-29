"""The locks' departure: how much of a locked object's count is gDNA, estimated per library (layer 5).

An object whose annotation admits no RNA strand is locked: an intergenic region, or a boundary beside one. Every
unspliced fragment it holds is gDNA by structure. gDNA is double-stranded, so its fragments land on either genome strand
evenly, while a transcribed molecule lands on the plus column at κ or ``1 − κ`` by its strand. A locked object's two
columns therefore show whether its count can be gDNA: what one column holds beyond the other cannot, and at a perfect
protocol its gDNA is at most twice the smaller column, the part the two strands can share.

A library that keeps its strands measures it, in the introns' departure prior's two groups (:mod:`.intron_departure`), with the lock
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

A locked object is gDNA until its own strands show otherwise. The two groups' posterior, ``(1 − ε̂)·a / L(ε̂)``, would
move an object whose strands carry no information (``b = a``: a single fragment) to ``1 − ε̂`` on the library's rate
alone. So the weight the lock keeps is that posterior over its prior::

    w = min(1, a / L(ε̂)) = 1 / (1 + ε̂·(b/a − 1)₊)

the lock holds an object unless the library's law of locked objects explains its strands better than the lock does.
Where ``b ≤ a`` the object is all gDNA at any ε̂. Where its strands favour the departed reading, ε̂ sets how much they
count for: one one-sided object among thousands of balanced ones departs less than the same object where many do, and
at ε̂ = 1 it departs by ``a/b``. Its departed weight, ``1 − w``, is the part of the posterior its own strands
added to the prior, ``(P(departed | u) − ε̂)/(1 − ε̂)``, and never exceeds the posterior.

Its gDNA share is ``φ = w + (1 − w)·f̄``, ``f̄`` the departed posterior mean of ``f``; the rest, ``1 − φ``, is
transcribed, split between the strands by their posterior weights. The two parts of φ are different things. ``w`` is
the part of the object that is still a lock: structurally pure gDNA, a count. ``(1 − w)·f̄`` is the departed reading's
gDNA, an estimate with a width, as any single-strand slot's is. ``Var(log φ)`` is the spread of ``log f`` over the two
groups, the departed one integrated in the log domain over its posterior: a lock whose strands share about one fragment,
give or take one, is wider than the landscape's location floor and does not train it.

Four properties hold by construction. A lock whose own strands do not favour the departed reading is the lock, whatever
the library's rate. At κ = ½ every ``p_s`` is ½, ``b = a``, the likelihood is flat, and every share
is 1: without strands nothing departs by this fit. Under the null ``E[b/a] = 1``, so an all-gDNA library's slope at ε = 0 has mean
zero and ε̂ is 0 or of sampling size: binomial noise is not read as departure, as the bare shared part
``2·min(u, n − u)`` would read it. And transcription on both strands in equal amounts stays in the shared part: the
strands cannot detect it, and it remains gDNA.

One place's split scatters about the one that its composition leads to expect, and so the counts are taken at what they are
worth where it does (:func:`counts_at_worth`): the evidence of a deep object's strands is bounded, and at κ near ½, or a
wide scatter, it fades to none.

What the strands leave of an object's count as gDNA is then held against the count that gDNA can explain
(:func:`fit_lock_by_count`): all of it up to what the library's own background does, and what lies above that at the
chance that such an excess is gDNA, which the strands show as far as they can (:func:`excess_is_gdna`). :func:`both` joins
the two readings.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.special import betaln, expit, logit, xlog1py, xlogy

from ..config import CONSTANTS
from .gdna_density import BackgroundLaw, background_chance
from .intron_departure import mixture_score
from .numeric import beta_interval_moments, bisect_to_adjacent

__all__ = [
    "LockFit",
    "both",
    "counts_at_worth",
    "excess_is_gdna",
    "fit_lock_by_count",
    "fit_lock_departure",
]


@dataclass(frozen=True, slots=True)
class LockFit:
    """The locks' departure for one library, per object, aligned with the fit's inputs.

    ``departure`` is ε̂ and ``n_objects`` the locked objects holding a fragment. ``support`` is what each object's strands
    show for ε̂ over the lock, ``log(L_j(ε̂)/a_j)`` in nats, and ``evidence`` their sum: 0 where the lock stands. Where the
    counts are read, ``departure`` is the mean weight that the objects' locks lose, and both are 0. ``share`` is each
    object's gDNA share φ, ``kept`` the part of it that is still a lock, ``w``, ``rna_pos`` and ``rna_neg`` the
    transcribed remainder by strand (they sum to 1 with the share), and ``variance`` is ``Var(log φ)``: 0 where the
    object is all gDNA."""

    departure: float
    n_objects: int
    evidence: float
    support: np.ndarray
    share: np.ndarray
    kept: np.ndarray
    rna_pos: np.ndarray
    rna_neg: np.ndarray
    variance: np.ndarray


def departed(plus, count, q: float):
    """One strand's departed reading, its RNA on the plus column at rate ``q``: the log marginal likelihood
    ``log b_s``, the posterior mean of the gDNA share ``f``, and the mean and variance of ``log f``. With
    ``p = f/2 + (1 − f)·q`` uniform on its range, ``p``'s posterior is a ``Beta(u + 1, n − u + 1)`` truncated to
    ``[min(q, ½), max(q, ½)]``, integrated in the log domain so deep strand counts never underflow."""
    a, b = plus + 1.0, count - plus + 1.0
    nodes = int(CONSTANTS.calibration.beta_quadrature_nodes)
    log_span, mean, log_mean, log_var = beta_interval_moments(a, b, q, 0.5, nodes=nodes)
    log_mass = log_span - np.log(count + 1.0) - np.log(abs(0.5 - q))
    return log_mass, mean, log_mean, log_var


def departure(d, mult=None) -> float:
    """ε̂: the root of the log-likelihood's slope on ``(0, 1)``, or the end it rises or falls to."""
    score = mixture_score(d)

    def slope(eps: float) -> float:
        """``d/dε Σ log L_j`` from each object's ``d = log b − log a``, the introns' score summed (weighted by pair
        multiplicity ``mult`` when deduplicated); ``±∞`` at an end where a term's likelihood vanishes."""
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            each = score(eps)
            return float((each * mult).sum() if mult is not None else each.sum())

    if not slope(float(np.finfo(np.float64).tiny)) > 0.0:
        return 0.0
    if slope(1.0) >= 0.0:
        return 1.0
    lo, hi = bisect_to_adjacent(lambda eps: slope(eps) > 0.0, 0.0, 1.0)
    return 0.5 * (lo + hi)


def _gain(d, eps: float) -> np.ndarray:
    """``log(L_j(ε)/a_j)``, each object's strands' log-likelihood at ε over the lock: ``log((1 − ε) + ε·e^d)``, written so
    that neither sign of ``d`` overflows."""
    e = np.exp(-np.abs(d))
    with np.errstate(divide="ignore"):
        return np.where(d > 0.0, d + np.log(eps + (1.0 - eps) * e), np.log1p(eps * (e - 1.0)))


def counts_at_worth(plus: np.ndarray, count: np.ndarray, kappa: float, spread: float) -> np.ndarray:
    """How much each fragment's strand counts for in an object of ``count`` fragments, ``plus`` of them on the plus column,
    where one place's split scatters by ``spread`` about the one expected. ``n`` fragments show a split ``p`` with the
    variance ``p(1 − p)/n + σ²·(1 − 1/n)``, as ``n/(1 + σ²·(n − 1)/(p(1 − p)))`` of them would if it did not scatter. ``p``
    is the split they show, but no nearer 0 or 1 than RNA of one strand leads to expect."""
    if not spread > 0.0:
        return np.ones(count.shape)
    edge = min(kappa, 1.0 - kappa)
    p = np.clip(
        np.divide(plus, count, out=np.full(count.shape, 0.5), where=count > 0.0), edge, 1.0 - edge
    )
    return 1.0 / (1.0 + spread * spread * np.maximum(count - 1.0, 0.0) / (p * (1.0 - p)))


def _log_even(plus: np.ndarray, count: np.ndarray) -> np.ndarray:
    """``log Binom(plus; count, ½)``, at counts that need not be whole."""
    return -np.log(count + 1.0) - betaln(plus + 1.0, count - plus + 1.0) - count * np.log(2.0)


def evenly_split(plus, minus, kappa: float, spread: float, departs: float) -> np.ndarray:
    """How much likelier the split of an object's fragments between the strands is if they are gDNA, which lies on both
    evenly, than if they are RNA that the annotation does not hold, in nats. Such RNA lies on one strand, and on both
    evenly as often as anything ``departs``, so the odds are ``1/departs`` to one at most. They are even where the strands
    are uninformative, and the counts are taken at what they are worth (:func:`counts_at_worth`)."""
    u = np.asarray(plus, np.float64)
    count = u + np.asarray(minus, np.float64)
    if kappa == 0.5:
        return np.zeros(count.shape)
    worth = counts_at_worth(u, count, kappa, spread)
    u, count = u * worth, count * worth
    even = _log_even(u, count)
    ways = -np.log(count + 1.0) - betaln(u + 1.0, count - u + 1.0)
    one = [xlogy(u, q) + xlog1py(count - u, -q) for q in (kappa, 1.0 - kappa)]
    rna = ways + np.logaddexp(*one) - np.log(2.0)
    return even - np.logaddexp(np.log1p(-departs) + rna, np.log(departs) + even)


def fit_lock_departure(plus, minus, kappa: float, spread: float = 0.0) -> LockFit:
    """The locks' departure for a library's locked objects: their unspliced counts on the two genome-strand columns, the
    library's RNA sense fraction κ, ½ where its strands are uninformative, and how far one place's split may lie from the one
    expected. Returns :class:`LockFit`, every array aligned with the inputs; an object holding no fragment keeps the
    lock."""
    u = np.asarray(plus, np.float64).ravel()
    v = np.asarray(minus, np.float64).ravel()
    if u.shape != v.shape:
        raise ValueError(f"plus {u.shape} and minus {v.shape} must be aligned per locked object")
    if np.any(u != np.floor(u)) or np.any(v != np.floor(v)):
        # a fraction has no binomial probability
        raise ValueError("the strand counts must be whole fragments, as the scan tallies them")
    size = u.shape[0]
    share, kept, variance = np.ones(size), np.ones(size), np.zeros(size)
    rna_pos, rna_neg, support = np.zeros(size), np.zeros(size), np.zeros(size)
    held = (u + v) > 0.0
    n_objects = int(held.sum())
    if n_objects == 0 or kappa == 0.5:  # no fragment or no strand: the lock stands
        return LockFit(0.0, n_objects, 0.0, support, share, kept, rna_pos, rna_neg, variance)
    plus_held, count_held = u[held], (u + v)[held]
    # Deduplicate (plus, count) pairs: genome-scale lock tables repeat shallow counts heavily, so evaluating the
    # quadrature and bisection on unique pairs gives identical per-object values at a small fraction of the work.
    keys = np.empty(n_objects, dtype=[("u", np.float64), ("n", np.float64)])
    keys["u"] = plus_held
    keys["n"] = count_held
    uniq, inv, mult_int = np.unique(keys, return_inverse=True, return_counts=True)
    u_uniq, count = uniq["u"], uniq["n"]
    mult = mult_int.astype(np.float64)
    single = count == 1.0
    worth = counts_at_worth(u_uniq, count, kappa, spread)
    u_uniq, count = u_uniq * worth, count * worth

    log_a = _log_even(u_uniq, count)
    log_b_pos, f_pos, l1_pos, v_pos = departed(u_uniq, count, float(kappa))
    log_b_neg, f_neg, l1_neg, v_neg = departed(u_uniq, count, 1.0 - float(kappa))
    log_total = np.logaddexp(log_b_pos, log_b_neg)
    # A single fragment has p₊(f) + p₋(f) = 1 identically, so b = a = ½; set d = 0 directly so roundoff cannot nudge it.
    d = np.where(single, 0.0, log_total - np.log(2.0) - log_a)
    eps = departure(d, mult)
    if eps == 0.0:
        return LockFit(0.0, n_objects, 0.0, support, share, kept, rna_pos, rna_neg, variance)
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
    support[held] = _gain(d, eps)[inv]
    evidence = max(float(support.sum()), 0.0)
    return LockFit(
        float(eps), n_objects, evidence, support, share, kept, rna_pos, rna_neg, variance
    )


def excess_is_gdna(
    plus, minus, support, kappa: float, spread: float, mean, above, captured: float, kept: float
) -> tuple[np.ndarray, float]:
    """The chance that what each locked object holds beyond the ``mean`` that the background leads to expect of it is gDNA,
    and how often such an excess is gDNA in this library, π̂.

    Capture raises an object's gDNA, and so does a sequence that the sample holds in more copies. Otherwise the excess is RNA
    that the annotation does not hold, beside the background's gDNA. In the one reading the gDNA is all that the strands can
    share, which is their own fit, at the likelihood ``L`` over the lock (``support``, its log). In the other it is a share
    ``f₀ = mean/n``, and the rest is transcribed from one strand::

        b₀ = (Binom(u; n, p₊(f₀)) + Binom(u; n, p₋(f₀)))/2,      chance = π̂·L / (π̂·L + (1 − π̂)·b₀)

    So an excess that lies on both strands evenly is gDNA the more surely the more fragments it holds. π̂ is where the
    library's own objects put it, each as far as it holds an excess, ``above``. The chance that the library was captured is
    what is expected of it before a strand is read, and counts for as much as one object does::

        π̂ = argmax  Σ_j above_j·log(π·L_j + (1 − π)·b₀_j) + captured·log π + (1 − captured)·log(1 − π)

    The sum is concave in π. Without strands the two readings are alike in every object and π̂ is ``captured``."""
    u, v = np.asarray(plus, np.float64).ravel(), np.asarray(minus, np.float64).ravel()
    n, odds = u + v, np.zeros(u.size)
    if kappa == 0.5:
        return np.full(n.size, float(captured)), float(captured)
    above = np.asarray(above, np.float64).ravel()
    read = above > 0.0
    share = np.asarray(mean, np.float64).ravel()[read] / n[read]
    worth = counts_at_worth(u[read], n[read], kappa, spread)
    # both readings over the lock, under which a fragment lies on either strand at ½
    beside = [
        worth * (u[read] * np.log(2.0 * p) + v[read] * np.log(2.0 * (1.0 - p)))
        for p in (0.5 * share + (1.0 - share) * q for q in (kappa, 1.0 - kappa))
    ]
    odds[read] = np.asarray(support, np.float64).ravel()[read] - np.logaddexp(*beside) + np.log(2.0)
    less, held = np.exp(-np.abs(odds[read])), above[read]

    def rises(often: float) -> bool:
        """Whether the sum's slope, times ``π(1 − π)``, is positive: ``Σ_j above_j·(chance_j − π) + captured − π``."""
        rest = 1.0 - often
        more = np.where(
            odds[read] > 0.0,
            rest * (often / (often + rest * less)),
            -often * (rest / (often * less + rest)),
        )
        return float(held @ ((1.0 - less) * more)) + captured - often > 0.0

    info = np.finfo(np.float64)
    if not rises(float(info.tiny)):
        often = 0.0
    elif rises(1.0 - float(info.epsneg)):
        often = 1.0
    else:
        low, high = bisect_to_adjacent(rises, 0.0, 1.0)
        often = 0.5 * (low + high)
    # that share is all objects' together, and known as far as a strand tells anything
    often = kept * often + (1.0 - kept) * float(captured)
    return expit(logit(often) + odds), often


def fit_lock_by_count(counts, exposure, background: BackgroundLaw, captured) -> LockFit:
    """The locks' departure as the counts show it, against the law of the library's own background
    (:class:`~.gdna_density.BackgroundLaw`). Returns :class:`LockFit`, every array aligned with the inputs.

    An object that holds no more than the background explains is the lock. One that holds more was raised by capture, and
    its count is gDNA, or by RNA that the annotation does not hold: an unannotated gene, or a transcript that runs past
    its annotated end. ``captured`` is the chance that such an excess is gDNA, each object's own (:func:`excess_is_gdna`) or
    one for all. So the lock keeps the weight::

        w = 1 - (1 - P(at the background | n))·(1 - captured)

    and a departed object's gDNA is the background's mean ``μ``. Its share is ``φ = w + (1 − w)·μ/n``, and
    ``Var(log φ)`` the spread of ``log f`` over the two readings, ``f = 1`` and ``f = μ/n``, the second as wide as one draw
    of the background. The rest is transcribed, from either strand alike."""
    n = np.asarray(counts, np.float64).ravel()
    mean = np.exp(background.log_rate) * np.asarray(exposure, np.float64).ravel()
    w = 1.0 - (1.0 - background_chance(n, exposure, background)) * (1.0 - np.asarray(captured))
    left = w < 1.0  # only an object above the background's mean leaves it
    share, variance = np.ones(n.size), np.zeros(n.size)
    log_f = np.log(mean[left]) - np.log(n[left])
    share[left] = w[left] + (1.0 - w[left]) * np.exp(log_f)
    width = 1.0 / mean[left] + 1.0 / background.size
    variance[left] = (1.0 - w[left]) * (w[left] * log_f**2 + width)
    held = n > 0.0
    return LockFit(
        departure=float((1.0 - w[held]).mean()) if held.any() else 0.0,
        n_objects=int(held.sum()),
        evidence=0.0,
        support=np.zeros(n.size),
        share=share,
        kept=w,
        rna_pos=0.5 * (1.0 - share),
        rna_neg=0.5 * (1.0 - share),
        variance=variance,
    )


def both(by_strands: LockFit, by_count: LockFit) -> LockFit:
    """The locks' departure read twice: ``by_strands``, and ``by_count`` of what the strands leave of each object's count as
    gDNA. The shares multiply, and so do the parts that are still a lock; what the second takes is transcribed beside what
    the first does; and the errors of the two shares are each other's strangers, so their logs' variances add."""
    return LockFit(
        departure=1.0 - (1.0 - by_strands.departure) * (1.0 - by_count.departure),
        n_objects=max(by_strands.n_objects, by_count.n_objects),
        evidence=by_strands.evidence,
        support=by_strands.support,
        share=by_strands.share * by_count.share,
        kept=by_strands.kept * by_count.kept,
        rna_pos=by_strands.rna_pos + by_strands.share * by_count.rna_pos,
        rna_neg=by_strands.rna_neg + by_strands.share * by_count.rna_neg,
        variance=by_strands.variance + by_count.variance,
    )
