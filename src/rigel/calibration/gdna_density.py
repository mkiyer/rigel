"""The gDNA background rate from per-object counts and their opportunity; layer 2.

:func:`one_sided_rate` estimates the rate on a pool that transcription may have added to. No structural class of objects is pure gDNA, but transcription can only add fragments to
an object, so every observed density ``n_i / E_i`` overestimates the gDNA rate and the clean objects sit on the low side.
The estimator assumes the direction of contamination, which the biology gives, instead of a pure pool, which it does not.

With ``lam_i = rho * E_i`` and pure gDNA ``n_i ~ Poisson(lam_i)``, the negative part of the residual has a closed
form, De Moivre's mean-absolute-deviation identity::

    E[(lam - N)+]  =  1/2 E|N - lam|  =  lam^(floor(lam)+1) * exp(-lam) / floor(lam)!   =:  D(lam)

Contamination only raises ``n_i`` and so only lowers ``(lam_i - n_i)+``. Matching the observed one-sided mass to its
null expectation is one scalar equation, with no trim depth or threshold::

    F(rho)  =  sum_i (rho*E_i - n_i)+  -  sum_i D(rho*E_i)  =  0

Its one bias is one-signed: a heavily contaminated object adds 0 to the first sum but its full ``D(lam_i)`` to the
second, so the root is pushed up, never down.

Over-dispersed gDNA, each object's rate scattering as a Gamma of shape ``s`` about ``rho``, is
``n_i ~ NegBinom(mean lam_i, size s)``, and its lower mean deviation has the same kind of closed form::

    E[(lam - X)+]  =  (lam/s) * (floor(lam) + s) * P(X = floor(lam))

which telescopes as De Moivre's does and is his at ``s = inf``. :func:`one_sided_rate` takes ``s`` (Poisson by default),
and :func:`background_law` fits a pool's whole law, rate and spread, for
the intron abundance model and the capture reader.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import betaln, digamma, expit, gammaincinv, gammaln, log_expit, softmax

from ..config import CONSTANTS
from ..native import BackgroundPool

__all__ = [
    "BackgroundLaw",
    "background_law",
    "log_negbinom",
    "nb_lower_mean",
    "one_sided_rate",
    "poisson_lower_mean",
    "reference_rates",
]


def poisson_lower_mean(lam: np.ndarray) -> np.ndarray:
    """``E[(lam - N)+]`` for ``N ~ Poisson(lam)``, exactly: ``lam^(k+1) e^-lam / k!`` with ``k = floor(lam)``.

    De Moivre's mean-absolute-deviation identity for the Poisson, halved, since ``E[N - lam] = 0`` makes the two
    one-sided means equal.
    """
    lam = np.asarray(lam, dtype=np.float64)
    out = np.zeros(lam.shape, dtype=np.float64)
    pos = lam > 0.0
    if not np.any(pos):
        return out
    lp = lam[pos]
    k = np.floor(lp)
    # in log space: a large `lam` overflows `lam**(k+1)` and `k!` separately while their ratio is O(sqrt(lam))
    out[pos] = np.exp((k + 1.0) * np.log(lp) - lp - log_factorial(k))
    return out


def _log_coefficient(n: np.ndarray, size: float) -> np.ndarray:
    """``log Γ(n + size) − log Γ(size) − log Γ(n + 1)``, the part of a negative binomial's log chance that holds no mean.

    Taken as ``−log n − log B(n, size)`` (0 at ``n = 0``), since the direct difference of two log-gammas loses every
    digit once ``size`` dwarfs ``n``."""
    safe = np.where(n > 0.0, n, 1.0)
    return np.where(n > 0.0, -np.log(safe) - betaln(safe, size), 0.0)


def log_negbinom(n, lam, size) -> np.ndarray:
    """``log P(X = n)`` for ``X ~ NegBinom(mean lam, size)`` at real ``n >= 0``; ``size = inf`` is the Poisson.

    Stable at any size: :func:`_log_coefficient`, and ``log(size/(size + lam))`` as ``−log1p(lam/size)``."""
    n = np.asarray(n, dtype=np.float64)
    lam = np.maximum(np.asarray(lam, dtype=np.float64), CONSTANTS.calibration.rate_log_floor)
    if not np.isfinite(size).all():
        poisson = n * np.log(lam) - lam - gammaln(n + 1.0)
        finite = np.isfinite(size)
        if not finite.any():
            return poisson
        return np.where(finite, log_negbinom(n, lam, np.where(finite, size, 1.0)), poisson)
    shrink = np.log1p(lam / size)
    return _log_coefficient(n, size) - size * shrink + n * (np.log(lam) - np.log(size) - shrink)


def nb_lower_mean(lam: np.ndarray, size: float) -> np.ndarray:
    """``E[(lam - X)+]`` for ``X ~ NegBinom(mean lam, size)``, exactly: ``(lam/size)(m + size) P(X = m)``, ``m =
    floor(lam)``.

    The truncated sum ``sum_{k<=m} (lam - k) p_k`` telescopes: ``(lam - k) p_k = c_k - c_(k-1)`` with ``c_k =
    (lam/size)(k + size) p_k``, from the negative binomial's ratio ``k p_k = (k - 1 + size) (lam/(lam + size))
    p_(k-1)``. At ``size = inf`` it is De Moivre's identity, :func:`poisson_lower_mean`.
    """
    if not np.isfinite(size):
        return poisson_lower_mean(lam)
    lam = np.asarray(lam, dtype=np.float64)
    out = np.zeros(lam.shape, dtype=np.float64)
    pos = lam > 0.0
    if not np.any(pos):
        return out
    lp = lam[pos]
    m = np.floor(lp)
    out[pos] = lp * (1.0 + m / size) * np.exp(log_negbinom(m, lp, size))
    return out


def log_factorial(k: np.ndarray) -> np.ndarray:
    """``gammaln(k + 1)`` for integer-valued ``k``, by table whenever the table is smaller than the data.

    The arguments are the integers up to the largest, usually far fewer than the objects, and the table holds the
    same function at the same points, so its values are identical, not approximated.
    """
    if k.size == 0:
        return gammaln(k + 1.0)
    kmax = float(k.max())
    if not np.isfinite(kmax) or kmax + 2.0 > k.size:
        return gammaln(k + 1.0)
    table = gammaln(np.arange(int(kmax) + 2, dtype=np.float64))
    return table[k.astype(np.int64) + 1]


def one_sided_rate(counts, exposure, size: float = np.inf, weight=None) -> float:
    """The gDNA density from the low side of the per-object density distribution.

    Solves ``F(rho) = sum (rho*E_i - n_i)+ - sum D(rho*E_i) = 0``, ``D`` the lower mean deviation of a pool whose objects
    scatter with negative binomial ``size`` (:func:`nb_lower_mean`; ``inf``, Poisson, by default) and each object counted
    ``weight`` times (once by default). Just above zero ``F`` is negative, for ``D(lam) -> lam`` as ``lam -> 0``. Over
    ``rho`` the first sum rises and the second falls: ``D(lam)/lam`` is ``1 + floor(lam)/size`` times ``P(X = floor(lam))``,
    which decreases between whole ``lam`` and is continuous at each. So there is one root above zero at most, and Brent's
    method finds it.

    Transcription only adds, so the gDNA is no more than the fragments seen, and the root is sought below the pooled
    rate. Where chance puts it above, the pooled rate is returned.
    """
    n = np.asarray(counts, dtype=np.float64).ravel()
    e = np.asarray(exposure, dtype=np.float64).ravel()
    if n.shape != e.shape:
        raise ValueError(f"counts {n.shape} and exposure {e.shape} must be aligned per object")
    w = np.ones(n.size) if weight is None else np.asarray(weight, dtype=np.float64).ravel()
    live = e > 0.0
    n, e, w = n[live], e[live], w[live]
    total_e = float(w @ e)
    pooled = float(w @ n) / total_e if total_e > 0.0 else 0.0

    # what a rate expects turns on the opportunity alone, and most objects share theirs with others of their length
    room, of = np.unique(e, return_inverse=True)

    def excess(rho: float) -> float:
        lam = rho * room
        return float(w @ (np.clip(lam[of] - n, 0.0, None) - nb_lower_mean(lam, size)[of])) / rho

    # 0 without a fragment: a library that holds no gDNA must not be handed a rate
    least = np.finfo(np.float64).tiny
    if not (pooled > least and excess(pooled) > 0.0 > excess(least)):
        return pooled
    return brentq(excess, least, pooled, xtol=least, disp=False)


@dataclass(frozen=True, slots=True)
class BackgroundLaw:
    """The intergenic background's gDNA count law, the reference the intron abundance model reads an intron's count
    against: an object of gDNA opportunity ``E`` draws ``g ~ NegBinom(mean exp(log_rate)·E, size)``, except with
    prior probability ``departure``, when its gDNA is not at the background and any ``g`` in ``[0, C]`` is as likely.

    Fitted by :func:`background_law`. ``rate_shape`` is the shape of the rate's own Gamma posterior, ``sum w·n + ½``, and
    ``inf`` where the rate is taken as known. ``size`` joins the over-dispersion ``phi`` the pool supports and the width of
    that posterior, ``1/size = phi + 1/rate_shape``, so an intron is one more draw from the law rather than a draw at a known
    rate. What averages over the rate itself reads the law :meth:`at_rates`. ``pooled_rate``, the naive ``sum n / sum E``,
    and ``kept``, the regions' summed chance of holding gDNA alone, report how much of the pool transcription reached.

    ``departure`` is the run's ``calibration.intron_departure_prior``. The pool does not measure it: a region leaves
    the law because RNA was added to it, and an intron's gDNA because a probe or a copy-number change moved it. The
    introns read the law at their library's own ``departure`` where their strands measure one."""

    log_rate: float
    size: float
    n_objects: int
    total_exposure: float
    departure: float
    pooled_rate: float
    kept: float
    rate_shape: float = np.inf

    @property
    def informative(self) -> bool:
        """False when the pool has no opportunity to read a rate from; the model is then off."""
        return bool(self.total_exposure > CONSTANTS.calibration.opportunity_floor)

    def at_rates(self, n: int) -> list[BackgroundLaw]:
        """The law at ``n`` known rates, from the lowest to the highest: the medians of ``n`` equally likely parts of the
        rate's posterior. At a known rate only the spread between places is left in ``size``. Where the rate is known, or
        the pool shows none, that is the law itself and no other."""
        if not (self.informative and np.isfinite(self.rate_shape)):
            return [self]
        spread = 1.0 / self.size - 1.0 / self.rate_shape
        size = 1.0 / spread if spread > 0.0 else np.inf
        parts = gammaincinv(self.rate_shape, (np.arange(n) + 0.5) / n) / self.rate_shape
        rates = (self.log_rate + np.log(parts)).tolist()
        return [replace(self, log_rate=rate, size=size, rate_shape=np.inf) for rate in rates]


def background_law(counts, exposure, departure: float, n_threads: int = 1) -> BackgroundLaw:
    """The gDNA law of a pool of objects read as gDNA (the intergenic regions), from their counts and opportunity, with
    the RNA that unannotated transcription added to some of them left out.

    An object holds gDNA alone, and its count is a draw from ``NegBinom(rate·E, 1/phi)``, or RNA too, and then any count
    up to the pool's largest is possible, every order of magnitude alike. The rate, the spread ``phi`` and the share of
    objects with RNA are fitted together, the rate and the share each with half an observation more than the pool holds
    (Jeffreys' priors), every order of magnitude of ``phi`` alike. Two limits come from what gDNA is. Transcription only
    adds, so the likeliest rate is sought up to the pooled one. And gDNA lies everywhere, so ``phi`` is at most 1: a
    wider gamma law of the level is likeliest to be at none.

    The counts may follow more than one law. An object with many fragments can be the scatter of a wide law or the RNA of
    a narrow one, and seen from far above its rate a pool with little gDNA is RNA throughout. Where the objects are few
    such laws can be as likely as each other, and one fragment would tip a choice between them. So none is chosen, and the
    pool's law is the mean of the likely ones (:func:`_mean_law`), wider than any where they lie apart.

    RNA too sparse to be distinguished from scatter still raises the likeliest rate. A law's rate is therefore read once
    more, from the shortfalls, which RNA raises less (:func:`one_sided_rate`), each object counted by its chance of holding
    gDNA alone. This reading may lie above the pooled rate. An aligner loses fragments in repeated sequence, and an object
    that lost them counts for little, as one that RNA reached does. So the rate is that of the objects that keep theirs.

    ``n_threads`` is the thread budget (0: every core); the law is bit-identical at every count.
    """
    n = np.asarray(counts, dtype=np.float64).ravel()
    e = np.asarray(exposure, dtype=np.float64).ravel()
    if n.shape != e.shape:
        raise ValueError(f"counts {n.shape} and exposure {e.shape} must be aligned per object")
    live = e > 0.0  # an object with no exposure carries no information on the rate
    n, e = n[live], e[live]
    c = CONSTANTS.calibration
    total_n, total_e = float(n.sum()), float(e.sum())
    pooled = total_n / total_e if total_e > 0.0 else 0.0
    if not total_e > c.opportunity_floor:
        return BackgroundLaw(-np.inf, np.inf, int(n.size), total_e, departure, pooled, 0.0)
    half = float(c.background_rate_shape)
    rate, phi, alone = half / total_e, 0.0, np.ones(n.size)  # an empty pool's: half a fragment
    if total_n > c.mass_floor:
        rate, phi, alone = _mean_law(n, e, n_threads)
    shape = float(alone @ n) + half
    size = 1.0 / (phi + 1.0 / shape)
    kept = float(alone.sum())
    return BackgroundLaw(
        float(np.log(rate)), size, int(n.size), total_e, departure, pooled, kept, shape
    )


def _mean_law(n: np.ndarray, e: np.ndarray, n_threads: int) -> tuple[float, float, np.ndarray]:
    """``(rate, phi, alone)`` of the likely laws of a pool (:func:`background_law`) together, ``alone`` each object's chance
    of holding gDNA alone.

    ``phi`` is walked an octave at a time, from 1 to where the rate's own uncertainty exceeds it. At each the rate and the
    odds of RNA are climbed to their best from where the climbs of the last octave ended, and from every octave of the
    rate, down to half a fragment in all, that is likelier than its neighbours at even odds. Every peak that a climb
    reaches is a law. As long as one outweighs all the others, the steps beside its ``phi`` are halved: a pool of many
    objects knows its spread to much less than an octave.

    A law counts by its height, as far as it leaves any object at the background: one that finds RNA in all of them has not
    seen the level. Its rate is at least half a fragment in the objects that it leaves there. The pool's rate is the mean
    on the square root, the scale on which a count shows every level equally well and Jeffreys' prior is even. On the
    logarithm a law by which there is next to no gDNA would decide, and on the rate itself one that is as good as
    impossible and has a rate a million times the others'. ``phi`` is the laws' own and the scatter of the logarithms of
    their rates about the mean."""
    c = CONSTANTS.calibration
    half, total = float(c.background_rate_shape), float(n.sum())
    pooled = np.log(total / e.sum())
    every_count = digamma(np.ceil(n.max()) + 2.0) + np.euler_gamma  # 1/(k + 1) up to the largest
    any_count = -np.log(n + 1.0) - np.log(every_count)
    pool = BackgroundPool(n, e, any_count, c.rate_log_floor, n_threads)
    held, of = np.unique(n, return_inverse=True)

    # kept for the spread at hand: a climb evaluates one spread, and many objects hold one count
    @lru_cache(maxsize=1)
    def coefficient(octave):
        return _log_coefficient(held, 2.0**-octave)[of]

    def cost(at, octave):
        """Minus the log posterior at (log rate, log odds of RNA), and its slopes."""
        share, log_rna, log_alone = expit(at[1]), log_expit(at[1]), log_expit(-at[1])
        value, by_rate, by_odds = pool.loglik(
            coefficient(octave), np.exp(at[0]), 2.0**octave, share, log_alone, log_rna
        )
        value += half * (at[0] + log_rna + log_alone)
        by_rate += half
        by_odds += half * (1.0 - 2.0 * share)
        return -value, -np.array([by_rate, by_odds])

    peaks = {}  # by the octave of phi: the ends of the climbs there, those at one peak once

    def climb(octave, starts):
        ends = peaks[octave] = []
        for start in starts:
            end = minimize(
                cost,
                start,
                args=(octave,),
                jac=True,
                method="L-BFGS-B",
                bounds=((None, pooled), (None, None)),
                options=dict(ftol=c.background_fit_tolerance, gtol=0.0),
            )
            if not any(
                np.allclose(end.x, other.x, rtol=0.0, atol=c.background_peak_tolerance)
                for other in ends
            ):
                ends.append(end)

    rates = pooled - np.log(2.0) * np.arange(np.log2(max(total / half, 1.0)) + 1.0)
    starts = [(pooled, 0.0)]
    for octave in -np.arange(np.log2(max(total, 2.0)) + 1.0):
        even = np.pad([cost((r, 0.0), octave)[0] for r in rates], 1, constant_values=np.inf)
        likely = even[1:-1] <= np.minimum(even[:-2], even[2:])
        climb(octave, [*starts, *((r, 0.0) for r in rates[likely])])
        starts = [end.x for end in peaks[octave]]
    while True:
        octaves = np.sort(list(peaks))
        step = np.log(np.gradient(octaves))
        laws = [(k, end) for k, octave in enumerate(octaves) for end in peaks[octave]]
        heights = softmax([step[k] - end.fun for k, end in laws])
        heaviest = int(np.argmax(heights))
        if heights[heaviest] <= 1.0 - heights[heaviest]:
            break
        at = laws[heaviest][0]
        for beside in (at - 1, at + 1):
            if 0 <= beside < octaves.size:
                ends = peaks[octaves[at]] + peaks[octaves[beside]]
                climb(0.5 * (octaves[at] + octaves[beside]), [end.x for end in ends])

    found = []
    for height, (k, end) in zip(heights, laws):
        cost(end.x, octaves[k])  # the pool's chances are those of the law last evaluated
        alone, size = pool.alone(), 2.0 ** -octaves[k]
        weight = height * (1.0 - np.prod(1.0 - alone))
        if weight > np.finfo(np.float64).eps:
            rate = max(one_sided_rate(n, e, size, alone), half / (alone @ e))
            found.append((weight, rate, 1.0 / size, alone))
    weight, rate, phi, alone = (np.array(each) for each in zip(*found))
    weight /= weight.sum()
    mean = (weight @ np.sqrt(rate)) ** 2
    return mean, weight @ (phi + np.log(rate / mean) ** 2), weight @ alone


def background_chance(counts, exposure, law: BackgroundLaw) -> np.ndarray:
    """``float64[n]``: the chance that each object is at the background, and so 1 up to the law's mean.

    The two readings are those the solve gives an intron: a draw from ``NegBinom(rate·E, size)`` with probability
    ``1 − departure``, or any count up to the one seen, ``departure / (n + 1)``."""
    n = np.asarray(counts, dtype=np.float64)
    mean = np.exp(law.log_rate) * np.asarray(exposure, dtype=np.float64)
    at_background = np.log1p(-law.departure) + log_negbinom(n, mean, law.size)
    departed = np.log(law.departure) - np.log(n + 1.0)
    return np.where(n > mean, expit(at_background - departed), 1.0)


def above_background(counts, exposure, law: BackgroundLaw) -> np.ndarray:
    """``bool[n]``: whether each object holds more than the law's mean and is likelier a departure than a draw from it
    (:func:`background_chance`). No threshold beyond even odds."""
    return background_chance(counts, exposure, law) < 0.5


def reference_rates(counts, exposure, ref_id, n_refs: int, size: float) -> np.ndarray:
    """``float64[n_refs]``: the uncaptured gDNA rate on each reference sequence, from its own objects out of capture's
    reach.

    A cell holds thousands of copies of its mitochondrial genome, and a tumour one of a chromosome or four, and only the
    reference's own objects show how many. The rate is their one-sided root at the library's negative binomial ``size``
    (:func:`one_sided_rate`). A reference with no such object could hold any number of copies, and its rate is 0:
    nothing is expected of it."""
    n = np.asarray(counts, dtype=np.float64)
    e = np.asarray(exposure, dtype=np.float64)
    ref = np.asarray(ref_id, dtype=np.int64)
    shape = float(CONSTANTS.calibration.background_rate_shape)
    held, room = np.bincount(ref, n, n_refs), np.bincount(ref, e, n_refs)
    # no fragments: the Jeffreys posterior alone
    rate = np.divide(shape, room, where=room > 0.0, out=np.zeros(n_refs))
    # a draft genome has as many references as genes, so each is handed its own objects and none is looked for
    order = np.argsort(ref, kind="stable")
    ends = np.cumsum(np.bincount(ref, minlength=n_refs))
    for r in np.flatnonzero((held > 0.0) & (room > 0.0)):
        own = order[ends[r - 1] if r else 0 : ends[r]]
        rate[r] = one_sided_rate(n[own], e[own], size)
    return rate
