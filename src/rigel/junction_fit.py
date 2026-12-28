"""rigel.junction_fit — the library's strand rate κ, and how far one place's lies from it, read off its splice junctions.

An annotated junction is RNA, and in a library that keeps its strands RNA lies on one side at one rate, κ. Two things keep
the junctions from showing it plainly:

- The reads of one junction are alike. Its own rate lies a little off the library's, and some of its reads are copies of one
  molecule. So however many it holds, for the library they are worth no more than so many independent ones.
- A few junctions are like none of the others: an aligner spliced reads of gDNA there, or the annotation has the wrong
  strand. Their rate may be anything.

How many reads a junction can be worth is not known beforehand, and nor is whether the library keeps strands at all. So the
fit takes every worth, and with each the three ways in which the junctions may lie: on one side, at one half, or each on
either side as chance has it. Each of these counts by how likely the reads are under it, and κ, its error and the scatter are
the means over all (:func:`fit_junction_strand`). None is chosen, so there is no limit at which a library is read in another
way, and no junction decides for it.

Read by :attr:`rigel.strand_model.StrandModel.junction_fit` and by ``summary.json``'s strand block. Gate:
``tests/test_junction_fit.py`` and ``tests/test_strand_model.py``.
"""

from dataclasses import dataclass

import numpy as np
from scipy.special import betaln, expit, softmax

from .config import CONSTANTS


@dataclass(frozen=True, slots=True)
class JunctionStrandFit:
    """The junctions' sense fraction κ with its ``error``, the mean and the standard deviation of its posterior, and their
    ``scatter``, the standard deviation of one junction's own sense fraction about κ (0 where there is no junction)."""

    kappa: float
    error: float
    scatter: float = 0.0


def one_rate(n_sense: float, n_total: float) -> JunctionStrandFit:
    """The fit of ``n_sense`` sense fragments of ``n_total`` independent ones, whatever their junctions: the mean and the
    standard deviation of the sense fraction's posterior over two answers, as likely as each other beforehand. The library
    keeps no strand, and the fraction is ½; or it keeps them, and the fraction may be anything from 0 to 1. For a large
    ``n_total`` the log odds of the second are about ``½·[z² − ln(2N/π)]``, ``z`` how far the split lies from ½ in standard
    errors. So a sampling fluctuation of an unstranded library is not read as a protocol."""
    rate = (n_sense + 1.0) / (n_total + 2.0)
    kept = float(expit(n_total * np.log(2.0) + betaln(n_sense + 1.0, n_total - n_sense + 1.0)))
    off, known = rate - 0.5, rate * (1.0 - rate) / (n_total + 3.0)
    error = np.sqrt(kept * (known + (1.0 - kept) * off * off))
    return JunctionStrandFit(0.5 + kept * off, float(error))


def fit_junction_strand(n_sense, n_total) -> JunctionStrandFit:
    """κ, its error and the junctions' scatter, from each junction's sense reads and reads.

    Suppose that a junction is worth ``w`` reads at most. Its own rate is then Beta about the library's with the intra-class
    correlation ``1/w``: its reads are beta-binomial, and ``n`` of them tell as much of the library's rate as
    ``n / (1 + (n − 1)/w)`` independent ones. Every ``w`` from one read to all of the library's is as likely beforehand as
    another, and at each the junctions may lie in three ways. The library keeps its strands, and they lie on one side, at a
    rate that the reads set. As likely beforehand it keeps none, and they lie at ½. Or it keeps none and each junction lies on
    either side by chance, however well its own reads agree. A junction is then one read to the library, so this is as likely
    beforehand as a worth of one.

    In each of the three a share of the junctions is odd, and the reads of an odd one lie in any split alike. The rate and that
    share are climbed together. The rate is the mean over the reads, by what they are worth and by each junction's chance of
    not being odd. The share takes a Newton step a turn on its likelihood, with one junction more that is not odd. So where the
    reads leave it open, as a table of single reads does, it is the least that they allow. The rate of a library that keeps its
    strands is climbed from the mean over the junctions and from the mean over the reads: many shallow odd junctions mislead
    the first, a deep one the second.

    Every climb then counts by its likelihood, and one with a rate of its own by how closely the reads fix that besides."""
    sense, depth = np.asarray(n_sense, np.float64), np.asarray(n_total, np.float64)
    if not np.any(depth > 0.0):
        return one_rate(0.0, 0.0)
    table = np.stack([sense, depth])[:, depth > 0.0]
    (k, n), count = np.unique(table, axis=1, return_counts=True)
    junctions, reads, constants = count.sum(), count @ n, CONSTANTS.junction_fit
    starts = [
        count @ ((k + 1.0) / (n + 2.0)) / junctions,
        (count @ k + 1.0) / (reads + 2.0),
        0.5,
        count @ ((np.maximum(k, n - k) + 1.0) / (n + 2.0)) / junctions,
    ]
    rate, keeps, own, other = np.repeat(
        [starts, [1, 1, 0, 0], [1, 1, 0, 1], [0, 0, 0, 0.5]], constants.worths, axis=1
    )
    most = np.tile(np.geomspace(1.0, reads + 1.0, constants.worths + 1)[1:], len(starts))
    worth = count * n / (1.0 + (n - 1.0) / most[:, None])
    odd = np.full(rate.shape, 0.5 / (junctions + 1.0))
    any_split = betaln(k + 1.0, n - k + 1.0)

    def likelier():
        """How much likelier each junction's reads are at the row's rate than at an odd junction, on this side and the other."""
        a, b = (rate * (most - 1.0))[:, None], ((1.0 - rate) * (most - 1.0))[:, None]
        none = betaln(a, b) + any_split
        here, there = betaln(k + a, n - k + b) - none, betaln(n - k + a, k + b) - none
        return (1.0 - other)[:, None] * np.exp(here), other[:, None] * np.exp(there)

    for _ in range(constants.turns):
        here, there = likelier()
        like = odd[:, None] + (1.0 - odd[:, None]) * (here + there)
        seen = worth * (1.0 - odd[:, None]) / like
        told = (seen * (here + there)).sum(axis=1)
        sense = (seen * here) @ (k / n) + (seen * there) @ (1.0 - k / n)
        rate = np.where(own, (sense + 1.0) / (told + 2.0), 0.5)
        slope = (1.0 - here - there) / like
        up, bend = slope @ count - 1.0 / (1.0 - odd), slope**2 @ count + 1.0 / (1.0 - odd) ** 2
        odd = np.clip(odd + up / bend, 0.5 * odd, 0.5 * (1.0 + odd))

    here, there = likelier()
    variance = rate * (1.0 - rate) / (told + 3.0)
    weight = (
        np.log(odd[:, None] + (1.0 - odd[:, None]) * (here + there)) @ count
        + np.where(other, 0.0, np.log(most))
        + np.where(own, 0.5 * np.log(2.0 * np.pi * variance), 0.0)
        - np.where(keeps, np.log(2.0), 0.0)
    )
    chance, side = softmax(weight), np.where(keeps, rate, 0.5)
    kappa = chance @ side
    error = chance @ (keeps * variance + (side - kappa) ** 2)
    scatter = chance @ (rate * (1.0 - rate) / most + (rate - side) ** 2)
    return JunctionStrandFit(float(kappa), float(np.sqrt(error)), float(np.sqrt(scatter)))
