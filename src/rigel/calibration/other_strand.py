"""The other strand's RNA: whether what an object holds against its own strand can be gDNA (layer 5).

Where the annotation knows transcripts on one strand alone, the solve books what lies on the other as gDNA, for gDNA
lies on both strands and no annotated RNA lies there. RNA that the annotation does not know lies there as well: a deep
library of total RNA holds some on a ninth of its exon bases. An exon that does looks captured, for it holds many times
the gDNA of the background.

The object's own strand tells the two apart, because gDNA lies on it too. Of its ``n`` unspliced fragments ``a`` lie on
its own strand's column, each with a chance ``p``:

===  =====================================  ===============================================
 G   gDNA alone                             p = ½
 O   gDNA, and RNA of its own               p = f/2 + (1 − f)·κ, ``f`` the gDNA's share
 X   gDNA, and the other strand's RNA       p = f/2 + (1 − f)·(1 − κ), ``f`` flat on [0, 1]
 B   RNA of both strands                    p = t·κ + (1 − t)·(1 − κ), ``t`` flat on [0, 1]
===  =====================================  ===============================================

``X`` is the locks' departed reading (:mod:`.lock_departure`). In ``B``, ``t`` is the object's own RNA over itself and
the other strand's. What lies on the other column says nothing of the RNA on this one, so in ``O`` the same share is
flat, the own RNA over itself and the gDNA of one column: ``f = 2(1 − t)/(2 − t)``, of density ``2/(2 − f)²``. A flat
``f`` instead would make RNA of its own twice as much where the other column holds gDNA, and take every object that
holds plenty of it for one with gDNA. For the same reason an object holds RNA of its own or none, as likely as not,
whatever the other column holds::

    N(a) = (G + O)/2          nothing of the other strand's
    A(a) = (X + B)/2          some

The solve books gDNA on an object mostly because a fragment lies on the other column, and an object is looked at because
gDNA is booked on it. So each law is asked given that one does, and what the strands say for the other strand's RNA, in
nats, is::

    d = log A(a)/(1 − A(n)) − log N(a)/(1 − N(n)),    a < n

They say nothing, ``d = 0``, of an object that both strands' transcripts reach or none, of one with nothing on the other
column, which is looked at for what surrounds it, of a single fragment, and at κ = ½, in a library without strands.

How many of a set of objects hold the other strand's RNA, ``ε̂``, is the likeliest value for all of them together, as the
locks' departure is, with one object sure to hold it and one sure not to counted besides (Laplace's rule), so that the
chance of a few fragments does not decide for a set that says little. The odds that what an object shows is gDNA follow,
``(1 − ε̂) / (ε̂·e^d)``, and an object whose strands say nothing takes the set's.

An object's word is taken in full while those odds are even or better, and by the odds below. So where nothing is known,
at a share of one half, nothing is taken off, and no share of the set switches its members off at once.

It answers what the capture reader asks (:mod:`.capture_efficiency`) and moves no count of the solve.

Gate: ``tests/calibration/test_other_strand.py``.
"""

from __future__ import annotations

import numpy as np
from scipy.special import logit
from scipy.stats import binom

from .lock_departure import departed, departure
from .numeric import beta_interval_mean

__all__ = ["other_strand_evidence", "other_strand_share", "strand_columns", "strand_vote"]


def _laws(a: np.ndarray, n: np.ndarray, kappa: float) -> tuple[np.ndarray, np.ndarray]:
    """``log N`` and ``log A`` at ``a`` of ``n`` fragments on the own strand's column, the RNA of its strand there at
    ``kappa``, over ½."""
    flat, across = departed(a, n, kappa)[0], departed(a, n, 1.0 - kappa)[0]
    own = flat + np.log(
        beta_interval_mean(lambda f: 2.0 / (2.0 - f) ** 2, a + 1.0, n - a + 1.0, kappa, 0.5)
    )
    both = np.logaddexp(flat, across) - np.log(2.0)
    without, some = np.logaddexp(binom.logpmf(a, n, 0.5), own), np.logaddexp(across, both)
    return without - np.log(2.0), some - np.log(2.0)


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


def other_strand_evidence(plus, minus, free_pos, free_neg, kappa: float) -> np.ndarray:
    """Each object's ``d``: ``plus`` and ``minus`` are its unspliced fragments on the genome's two columns, whole counts,
    ``free_pos`` and ``free_neg`` the strands its annotation admits RNA on, and ``kappa`` the library's RNA sense
    fraction, ½ where the strand channel is dead."""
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
    (without, some), (without_all, some_all) = _laws(a, n, kappa), _laws(n, n, kappa)
    d = (some - np.log(-np.expm1(some_all))) - (without - np.log(-np.expm1(without_all)))
    evidence[at] = d[back.ravel()]
    return evidence


def other_strand_share(evidence, weight) -> float:
    """``ε̂``, the share of a set of objects that hold the other strand's RNA, each counted as far as its ``weight``."""
    sure = np.array([np.inf, -np.inf])
    return departure(np.append(evidence, sure), np.append(weight, np.ones(2)))


def strand_vote(evidence, share: float) -> np.ndarray:
    """How far each object's word for gDNA is taken, in ``[0, 1]``, in a set of which a ``share`` hold the other strand's
    RNA: the odds that what it shows is gDNA, at most 1."""
    return np.exp(-np.maximum(logit(share) + evidence, 0.0))
