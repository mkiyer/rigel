"""The introns' departure prior ε, estimated per library from their antisense counts (layer 5).

An intron's gDNA is at the intergenic background (``gdna_density.BackgroundLaw``) with probability ``1 − ε``; with
probability ε it departs (a probe's reach, a copy-number change, a mappability gap), and then its count carries no
information on its gDNA. ε caps how far the background can outweigh an intron's own strand evidence, and it is a
base rate, the library's own: in a capture library many introns beside a probed exon depart, in a plain one few do.

A stranded library measures it. On a single-strand intron gDNA lands on either strand evenly while RNA lands on the
antisense strand at ``1 − κ``, so the antisense count ``A``, given the intron's count ``C``, reads the intron's gDNA
share ``f`` through ``A ~ Binom(C, p(f))``, ``p(f) = f/2 + (1 − f)(1 − κ)``: the strand likelihood the solve itself
uses, with the spread of one place's split about ``p`` in it. Each intron's evidence is::

    L_i(ε) = (1 − ε)·a_i + ε·b_i
    a_i = E[Binom(A_i; C_i, p(f)) | C_i, at the background]     f weighed by NegBinom(C_i; μ_i/f) and the reference
    b_i = E[Binom(A_i; C_i, p(f)) | C_i, departed]              f weighed by the reference alone

The weights are the solve's own: those that an intron's abundance row at ``ε = 0`` or ``1``, and ψ's reference, give
``f`` before its strands are read. The kernel integrates both on the solve's mesh (`native.departure_evidence`).

Both terms are conditioned on ``C``, so the estimate reads the strand alone: an intron's count, however far its RNA
puts it above the background, is no evidence here, and at κ = ½ every ``p(f) = ½``, ``a_i = b_i``, and the likelihood
is flat.

κ is read at the splice junctions, and the RNA of the introns need not lie at quite the same rate. In a library without
strands the junctions may lean to one side by two or three in a hundred and the introns not at all. Each intron then
shows a little too much gDNA, and thousands of them would add that up to a certainty. So the evidence of all of them
counts by the part of its information that a fragment's strand keeps in the library: next to nothing there, and nearly
in full where strands are kept.

``a_i`` is the background's reading of the intron as the abundance row makes it, so ε̂ is the weight of the row's flat
part that the strands support: how often the background misreads an intron, for any reason.

The prior is ``Beta(2, 1/m0)``, ``m0`` the run's ``calibration.intron_departure_prior``. Its mode is ``m0`` and it holds
one departing intron's worth of evidence at that rate, so it means "about m0, within a few-fold". A library with no
informative intron returns ``m0``; one with thousands is decided by its data. ε̂ is the posterior mode: the log
posterior is concave in ε (each term the log of an affine function), so its derivative has one root, found by
bisection to adjacent floats.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..native import departure_evidence
from .gdna_density import BackgroundLaw
from .numeric import bisect_to_adjacent

__all__ = ["DepartureFit", "fit_departure_prior"]


@dataclass(frozen=True, slots=True)
class DepartureFit:
    """The introns' departure prior for one library, with the evidence it rests on.

    ``departure`` is ε̂, the posterior mode of a prior centred on the run setting. ``n_introns`` counts the
    single-strand introns holding a fragment. ``evidence`` is the data's support for ε̂ over the setting, in nats: the
    log-likelihood of the introns' strands at ε̂ less that at the setting. Near 0 the setting explains the strands as
    well, and the estimate is the prior's; at tens of nats the library decides."""

    departure: float
    n_introns: int
    evidence: float


def _log_mix(d, eps):
    """``log L_i(ε)`` less ``log max(a_i, b_i)``, from ``d = log b_i − log a_i``. It is finite at every ``d``, ``±∞``
    included, and the reference cancels in a difference between two ε: the intron's log-likelihood ratio."""
    e = np.exp(-np.abs(d))
    return np.where(d > 0.0, np.log(eps + (1.0 - eps) * e), np.log1p(-eps * (1.0 - e)))


def mixture_score(d):
    """``ε → d/dε log L_i``, from ``d = log b_i − log a_i``, stable at either extreme of ``d``:
    ``(1 − e)/((1 − ε)·e + ε)`` where ``d > 0``, ``e = exp(−|d|)``, and ``(e − 1)/((1 − ε) + ε·e)`` elsewhere. A search
    for its root evaluates it at many ε, so what does not depend on ε is worked out once."""
    e = np.exp(-np.abs(d))
    up = d > 0.0
    gap = np.where(up, 1.0 - e, e - 1.0)
    at_zero, at_one = np.where(up, e, 1.0), np.where(up, 1.0, e)
    return lambda eps: gap / ((1.0 - eps) * at_zero + eps * at_one)


def fit_departure_prior(
    sense,
    antisense,
    exposure,
    law: BackgroundLaw,
    kappa: float,
    prior_mode: float,
    lam,
    n_threads: int = 1,
    spread: float = 0.0,
    information: float = 1.0,
):
    """ε̂ for a library's single-strand introns: their sense and antisense unspliced counts (antisense relative to each
    intron's annotated strand) and gDNA opportunity, the background law, the library's RNA sense fraction κ, the
    prior's mode, the run setting, and the solve's λ lattice; ``spread`` is how far one place's rate may lie from κ, and
    ``information`` what the introns' evidence counts by. Returns :class:`DepartureFit`."""
    m0 = float(prior_mode)
    n0 = 1.0 / m0
    s = np.asarray(sense, np.float64).ravel()
    a = np.asarray(antisense, np.float64).ravel()
    e = np.asarray(exposure, np.float64).ravel()
    if not (s.shape == a.shape == e.shape):
        raise ValueError(
            f"sense {s.shape}, antisense {a.shape} and exposure {e.shape} must be aligned per intron"
        )
    if np.any(s != np.floor(s)) or np.any(a != np.floor(a)):
        # a fraction has no binomial probability, so its intron would read as impossible at the background
        raise ValueError(
            "the sense and antisense counts must be whole fragments, as the scan tallies them"
        )
    live = (s + a) > 0.0
    s, a, e = s[live], a[live], e[live]
    n = int(s.size)
    if (
        n == 0 or kappa == 0.5 or not law.informative
    ):  # no fragment, no strand, or no background: no evidence
        return DepartureFit(m0, n, 0.0)
    d = np.zeros(n)  # log b − log a
    departure_evidence(s, a, e, law.log_rate, law.size, kappa, lam, d, n_threads, spread)

    # the log posterior's derivative, Σ score_i + (α − 1)/ε − (β − 1)/(1 − ε) with α − 1 = 1 and β − 1 = n0 − 1,
    # falls from +∞ to −∞ across (0, 1)
    score = mixture_score(d)

    def slope(eps):
        return information * float(score(eps).sum()) + 1.0 / eps - (n0 - 1.0) / (1.0 - eps)

    lo, hi = bisect_to_adjacent(lambda eps: slope(eps) > 0.0, 0.0, 1.0)
    # the mode stays inside (0, 1): the sweep needs a departure below 1, and a midpoint of adjacent floats can round to it
    eps = float(np.clip(0.5 * (lo + hi), np.nextafter(0.0, 1.0), np.nextafter(1.0, 0.0)))
    # The mode gains at least the likelihood the prior gives up by leaving m0, so the data's gain is not negative; a
    # rounding below 0 is 0.
    evidence = information * float((_log_mix(d, eps) - _log_mix(d, m0)).sum())
    return DepartureFit(eps, n, max(evidence, 0.0))
