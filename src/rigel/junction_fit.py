"""rigel.junction_fit — the library's strand rate κ, and how far one place's lies from it, read off its splice junctions.

An annotated junction is RNA, and in a library that keeps its strands RNA lies on one side at one rate, κ. The reads of one
junction are not independent observations of it, for the junction's own rate lies a little off the library's. So κ is a
weighted mean over the junctions, none of which counts for more than one, however deep.

The junctions of a whole gene may lie the other way round, where the annotation has the wrong strand. That tells nothing of
the other genes. As far as the junctions keep to one side, those on the other are taken for turned round. A gene counts there
by its junctions, so one that held half of them would take the side away. And how far one place's rate lies from κ is read off
every junction whichever way round it lies.

Read by :attr:`rigel.strand_model.StrandModel.junction_fit` and by ``summary.json``'s strand block. Gate:
``tests/test_junction_fit.py`` and ``tests/test_strand_model.py``.
"""

from dataclasses import dataclass

import numpy as np
from scipy.special import betaln, expit


@dataclass(frozen=True, slots=True)
class JunctionStrandFit:
    """The junctions' sense fraction κ with its ``error``, the mean and the standard deviation of its posterior, and their
    ``scatter``, the standard deviation of one junction's own sense fraction about κ (0 where there is no junction)."""

    kappa: float
    error: float
    scatter: float = 0.0


def _chance_kept(n_sense: float, n_total: float) -> float:
    """The chance that a library keeps its strands, ``n_sense`` of whose ``n_total`` independent fragments are sense. As likely
    beforehand it keeps none, and the sense fraction is ½; or it keeps them, and the fraction may be anything from 0 to 1. For
    a large ``n_total`` the log odds are about ``½·[z² − ln(2N/π)]``, ``z`` how far the split lies from ½ in standard errors.
    So a sampling fluctuation of an unstranded library is not read as a protocol."""
    odds = n_total * np.log(2.0) + betaln(n_sense + 1.0, n_total - n_sense + 1.0)
    return float(expit(odds))


def _over_both(rate: float, variance: float, kept: float, alike=0.0) -> JunctionStrandFit:
    """The fit over both answers: the ``rate`` with its ``variance`` where strands are ``kept``, and ½ where they are not. The
    reads of one junction are ``alike``, the intra-class correlation."""
    off = abs(rate - 0.5)
    # taken from the larger side, so that κ and 1 − κ add up to 1 to the last bit and either protocol is read alike
    kappa = float(0.5 + kept * off)
    error = np.sqrt(kept * (variance + (1.0 - kept) * off * off))
    scatter = np.sqrt(alike * kappa * (1.0 - kappa))
    return JunctionStrandFit(1.0 - kappa if rate < 0.5 else kappa, float(error), float(scatter))


def one_rate(n_sense: float, n_total: float) -> JunctionStrandFit:
    """The fit of ``n_sense`` sense fragments of ``n_total`` independent ones, whatever their junctions."""
    rate = (n_sense + 1.0) / (n_total + 2.0)
    variance = rate * (1.0 - rate) / (n_total + 3.0)
    return _over_both(rate, variance, _chance_kept(n_sense, n_total))


def fit_junction_strand(n_sense, n_total) -> JunctionStrandFit:
    """κ, its error and the junctions' scatter, from each junction's sense reads and reads.

    **The mean.** A junction counts by ``v = n/(n + d)``, ``d`` a junction's depth on average, and one read more lies on
    either side, each at a junction of its own. The mean's variance is how far the junctions lie apart, and no less than that
    of so many independent reads. Whether strands are kept (:func:`_chance_kept`) is asked of the junctions as if each were one
    read, ``(Σ v)²/Σ v²`` of them. For all the reads of one may be a single observation, which lies on one side in any
    library, and a few junctions could not show it.

    **How alike the reads of a junction are.** Its sense reads are beta-binomial about one rate and alike by ``1/w``, as if it
    held ``w`` independent ones at most. It lies as it does or the other way round, one as likely as the other, so that the
    junctions of a gene on the wrong strand do not look like scatter. Every ``w`` from two reads, the fewest that can differ,
    to all of the library's is as likely beforehand as another, and counts by the likelihood of the splits, each to the power
    ``v``. The rate at each ``w`` is the mean over the reads, by what they are worth there, each junction laid the way round
    that the first mean favours.

    **κ.** The junctions on the other side are turned round, and κ is that second rate; or they are the library's own, and it
    is the first mean. The two are weighed by ``4·(mean − ½)²``, what the sides keep of their information."""
    from .calibration.numeric import integrate_smooth

    sense, depth = np.asarray(n_sense, np.float64), np.asarray(n_total, np.float64)
    if not np.any(depth > 0.0):
        return one_rate(0.0, 0.0)
    table = np.stack([sense, depth])[:, depth > 0.0]
    (k, n), count = np.unique(table, axis=1, return_counts=True)
    junctions, reads, share = count.sum(), count @ n, k / n

    weight, single = n / (n + reads / junctions), junctions / (junctions + reads)
    total, side = count @ weight, (count * weight) @ share
    whole = total + 2.0 * single
    mean = (side + single) / whole
    apart = count @ (weight * (share - mean)) ** 2 + single**2 * (mean**2 + (1.0 - mean) ** 2)
    apart = max(apart / whole**2, mean * (1.0 - mean) / (reads + 3.0))
    alone = total**2 / (count @ weight**2)
    kept = _chance_kept(side / total * alone, alone)

    span = np.log(reads + 1.0)

    def laid(rate, size):
        """The log likelihood of each junction's split, as it lies and the other way round."""
        a, b = rate * size, (1.0 - rate) * size
        return betaln(k + a, n - k + b) - betaln(a, b), betaln(n - k + a, k + b) - betaln(a, b)

    def law(at):
        """At ``w = 1 + (reads + 1)^at``, for all of ``at`` at once: the log likelihood, the rate, its variance and ``1/w``."""
        size = np.exp(at * span)[:, None]
        here, there = laid(mean, size)
        right, told = expit(here - there), count * n / (1.0 + (n - 1.0) / (size + 1.0))
        known, laid_so = told.sum(axis=1), right * share + (1.0 - right) * (1.0 - share)
        rate = ((told * laid_so).sum(axis=1) + 2.0 * mean) / (known + 2.0)
        logs = np.logaddexp(*laid(rate[:, None], size)) @ (count * weight) + at * span
        return logs, rate, rate * (1.0 - rate) / (known + 3.0), 1.0 / (1.0 + size[:, 0])

    # the reads of a junction may as well be nearly alike as nearly independent, so there may be a peak for either
    held, (rate, variance, alike) = integrate_smooth(law)
    turned = 4.0 * (mean - 0.5) ** 2
    both = turned * (held @ rate) + (1.0 - turned) * mean
    variance = turned * (held @ (variance + (rate - both) ** 2))
    variance += (1.0 - turned) * (apart + (mean - both) ** 2)
    return _over_both(both, variance, kept, held @ alike)
