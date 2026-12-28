"""The other strand's RNA: whether what an object holds against its own strand can be gDNA (layer 5).

Where the annotation has transcripts on one strand alone, the solve assigns what lies on the other to gDNA, for gDNA
lies on both strands and no annotated RNA lies there. Unannotated RNA lies there as well: a deep library of total RNA
holds some on 11 % of its exon bases. An exon that holds it looks captured, for many times the gDNA of the background
is assigned to it.

The object's own strand distinguishes the two, because gDNA lies on it too. Of its ``n`` unspliced fragments ``a`` lie
on its own strand's column, each with a chance ``p``:

===  =====================================  ===============================================
 G   gDNA alone                             p = ½
 O   gDNA, and RNA of its own               p = f/2 + (1 − f)·κ, ``f`` the gDNA's share
 X   gDNA, and the other strand's RNA       p = f/2 + (1 − f)·(1 − κ), ``f`` flat on [0, 1]
 B   RNA of both strands                    p = t·κ + (1 − t)·(1 − κ), ``t`` flat on [0, 1]
===  =====================================  ===============================================

``X`` is the locks' departed reading (:mod:`.lock_departure`). In ``B``, ``t`` is the object's own RNA over itself and
the other strand's. The other column carries no information on the RNA of this one, so in ``O`` the same share is flat,
the own RNA over itself and the gDNA of one column: ``f = 2(1 − t)/(2 − t)``, of density ``2/(2 − f)²``. A flat ``f``
instead would make RNA of its own twice as much where the other column holds gDNA, and take every object that holds
plenty of it for one with gDNA. For the same reason an object holds RNA of its own or none, as likely as not, whatever
the other column holds::

    N(a) = (G + O)/2          nothing of the other strand's
    A(a) = (X + B)/2          some

The solve assigns gDNA to an object mostly because a fragment lies on the other column, and an object is examined
because gDNA is assigned to it. So each law is taken given that one does, and the evidence of the strands for the other
strand's RNA, in nats, is::

    d = log A(a)/(1 − A(n)) − log N(a)/(1 − N(n)),    a < n

The strands are uninformative, ``d = 0``, on an object that both strands' transcripts reach or none, on one with nothing
on the other column, which is examined for what surrounds it, on a single fragment, and at κ = ½, in a library without
strands.

How many of a set of objects hold the other strand's RNA, ``ε̂``, is the likeliest value for all of them together, as
the locks' departure is, with one object certain to hold it and one certain not to counted besides (Laplace's rule), so
that the chance of a few fragments does not decide for a set with little evidence.

The capture reader (:mod:`.capture_efficiency`) allows for that share in the evidence that it takes from an object's
strands. No count of the solve is changed.

Gate: ``tests/calibration/test_other_strand.py``.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.stats import binom

from ..config import CONSTANTS
from ..native import likeliest_share
from .lock_departure import departed
from .numeric import beta_interval_mean

__all__ = ["other_strand_evidence", "other_strand_share", "strand_columns"]


def _laws(a: np.ndarray, n: np.ndarray, kappa: float, n_threads: int) -> np.ndarray:
    """``log N`` and ``log A`` at ``a`` of ``n`` fragments on the own strand's column, the RNA of its strand there at
    ``kappa``, over ½. A thread takes as many at a time as the quadrature does."""

    def laws(a: np.ndarray, n: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        flat, across = departed(a, n, kappa)[0], departed(a, n, 1.0 - kappa)[0]
        own = flat + np.log(
            beta_interval_mean(lambda f: 2.0 / (2.0 - f) ** 2, a + 1.0, n - a + 1.0, kappa, 0.5)
        )
        both = np.logaddexp(flat, across) - np.log(2.0)
        without, some = np.logaddexp(binom.logpmf(a, n, 0.5), own), np.logaddexp(across, both)
        return without - np.log(2.0), some - np.log(2.0)

    parts = -(-a.size // int(CONSTANTS.calibration.beta_quadrature_block))
    with ThreadPoolExecutor(n_threads) as pool:
        each = pool.map(laws, np.array_split(a, parts), np.array_split(n, parts))
        return np.concatenate(list(each), axis=1)


def strand_columns(plus, minus, free_pos, free_neg, kappa: float) -> tuple[np.ndarray, ...]:
    """``(total, other, error)``: each object's unspliced fragments, those of them on the column that the RNA of its own
    strand reaches only by the strand channel's ``error``, and that error. No column is the other one where the
    annotation admits RNA on both strands or on none, or where the channel is dead: ``other`` is then the lesser column,
    and ``error`` is -1. The arguments are those of :func:`other_strand_evidence`."""
    pos, neg = np.asarray(free_pos, bool), np.asarray(free_neg, bool)
    u, v = np.asarray(plus, np.float64), np.asarray(minus, np.float64)
    one = (pos != neg) & (kappa != 0.5)
    other = np.where(one, np.where(pos == (kappa > 0.5), v, u), np.minimum(u, v))
    return u + v, other, np.where(one, min(kappa, 1.0 - kappa), -1.0)


def other_strand_evidence(
    plus, minus, free_pos, free_neg, kappa: float, n_threads: int = 1
) -> np.ndarray:
    """Each object's ``d``: ``plus`` and ``minus`` are its unspliced fragments on the genome's two columns, whole counts,
    ``free_pos`` and ``free_neg`` the strands its annotation admits RNA on, and ``kappa`` the library's RNA sense
    fraction, ½ where the strand channel is dead. ``n_threads`` sets no bit."""
    pos, neg = np.asarray(free_pos, bool), np.asarray(free_neg, bool)
    u, v = np.asarray(plus, np.float64), np.asarray(minus, np.float64)
    evidence = np.zeros(pos.size)
    # κ is the plus column's share of the plus strand's RNA: under ½ the columns are swapped
    on_plus = pos == (kappa > 0.5)
    own, other = np.where(on_plus, u, v), np.where(on_plus, v, u)
    at = np.flatnonzero((pos != neg) & (other > 0.0) & (own + other > 1.0))
    if at.size == 0 or kappa == 0.5:
        return evidence
    (a, n), back = np.unique(np.stack([own, own + other])[:, at], axis=1, return_inverse=True)
    kappa = max(kappa, 1.0 - kappa)
    whole, back_whole = np.unique(n, return_inverse=True)
    without, some = _laws(a, n, kappa, n_threads)
    without_all, some_all = _laws(whole, whole, kappa, n_threads)[:, back_whole]
    d = (some - np.log(-np.expm1(some_all))) - (without - np.log(-np.expm1(without_all)))
    evidence[at] = d[back.ravel()]
    return evidence


def other_strand_share(evidence, weight, n_threads: int = 1) -> float:
    """``ε̂``, the share of a set of objects that hold the other strand's RNA, each counted as far as its ``weight``."""
    return likeliest_share(evidence, weight, n_threads)
