"""Per-object capture efficiency, read from the gDNA around every object.

Hybrid capture enriches the fragments that hold a probe's target, RNA and genomic DNA (gDNA) alike. Before capture gDNA
is one physical template, uniform along each reference sequence, so an object's gDNA density after capture, divided by
that of the uncaptured background, is its capture efficiency. An object is a region of the annotation, exonic, intronic
or intergenic (its contained fragments), or a boundary between two regions (its crossing fragments). Its gDNA count
comes from the solve, the step of calibration that splits each object's unspliced fragments into gDNA and RNA.

A probe acts on fragments, not on genes or exons, and Rigel does not know where the probes are. The only thing it may
assume is reach: a fragment is captured by the target bases it holds, so two objects whose fragments can hold the same
target base are captured alike to the extent that they do. The target is the annotated exon bases. An exon of 40 bases
is read with the boundaries and exons one fragment length around it, because the fragments that hold its bases hold
theirs. An exon a kilobase away in the same gene may be probed or not: how often two such exons are captured alike is
estimated from the library, and nothing else is assumed about them.

1. **The background** is the gDNA of the intergenic regions, with the scatter of the law that the solve fits to them
   (:func:`~.gdna_density.background_law`). Every reference sequence is compared with the rate of its own intergenic
   regions, or of its introns where it has none, because it may have any number of copies, as the mitochondrial genome
   has (:func:`~.gdna_density.reference_rates`). A reference with neither, such as a spike-in that is exon from end to
   end, carries no information on its uncaptured gDNA: its efficiency is given as 1, and nothing is estimated from it.
2. **The surroundings** of an object are the gDNA that the other objects' fragments place on its own target bases: ``K``
   fragments where the background expects ``M0``, each counted once, by the chance that it holds one of those bases.
3. **Captured places.** An object's efficiency is ``1 + c·T``. ``c`` is the capture level of its place, that is of the
   target around it. ``T`` is the share of a bait that its fragments can fill,
   ``E[min(target bases held, bait)] / bait``, where the bait is the number of target bases that a fragment must hold to
   be captured in full. Six numbers are estimated from the library by maximum likelihood (:func:`_fit_places`), from the
   counts of its objects, each together with what surrounds it: the captured level, how widely it varies from place to
   place and how much of that an object has in common with what surrounds it, the share of places captured, how often an
   object shares the capture of what surrounds it, and the length of the bait.
4. **The reading** of an object is the posterior median of its efficiency, given what surrounds it and its own count:
   exactly 1 where being captured is the less likely. An object with much gDNA is read mainly from its own count, one
   with little from what surrounds it, and one with neither from the library's six numbers. An object may also be
   captured by itself, as an exon covered in part or an intron that holds a probe may be. How alike the library's
   captured places are carries no information on such an object, so only their mean level is used beside its own count.
   No target base shows how often an intron holds a probe, so the chance that it does is the run setting for an object
   leaving the background, ``calibration.intron_departure_prior``.
5. **Whether an exon is captured is inferred jointly with the exons linked to it.** In a highly expressed exon the RNA
   masks the gDNA. The solve presumes most exons to be uncaptured, so under much RNA it assigns almost no gDNA, whatever
   lies there, and that count reflects its prior and is not evidence. The strands are: gDNA lies on both alike, and RNA
   nearly all on its own. The evidence of each object that can hold a target base for its own capture is therefore that
   of its assigned count or that of its strands, whichever supports capture more. A small count is evidence against
   capture only as far as the strands would have shown a captured place's gDNA. Under much RNA they show little, because
   the share of RNA that aligns to the wrong strand differs from place to place.

   Where an object's own evidence is weak, that of its neighbours along the RNA may decide (:func:`_joint_chance`). The
   region of an exon is linked with the boundary at each of its ends, and the two boundaries that a splice junction
   joins are linked where spliced RNA is seen. A fragment that crosses several boundaries is counted once, at each by
   the share that is that boundary's. A probe captures fragments, so an exon and its end are captured alike as far as
   their fragments share bases: with certainty where the exon is shorter than a fragment, however the annotation cuts
   it. Beyond that, and across a splice, how often linked objects are captured alike is estimated for either kind of
   link: almost always where the probes tile a transcript, almost never across the splices of a gene with one probe.

   The level at which a captured exon is read rests on its strands too, as far as they distinguish gDNA from RNA. What
   they leave rests on the count that the solve assigned, as far as that shows capture by itself: where only its
   neighbours show the exon to be captured, its count does not tell how highly. Each reading is a power by its part.
   The strands are weighed against the level expected from what surrounds the exon, and what surrounds it is first read
   by its own strands, all of it weighed by how well they determine the gDNA there. So highly expressed exons, whose RNA
   masks their gDNA, carry little information on one another, and weakly expressed places carry much: an exon in an
   amplified segment is expected to hold much gDNA, and one whose own strands alone show an excess is not.
6. **The readings are not judged here.** They describe gDNA, each efficiency and the saturated level as read. Whether
   they are capture at all, and how far RNA follows them, the exons and the library's own RNA show
   (``capture_eff_length.fit_capture_response``). Every enrichment is then raised to the chance that they are, for it is
   a factor and is shrunk towards 1 on the scale of its log. A reading is a measurement as far as a strand told the gDNA
   under RNA from the RNA. Where a library keeps none, the gDNA that the solve assigns to an exon is its own guess, and
   RNA that follows a reading taken from it shows little (``calibrate._SweepInputs.capture_weight``).

   The saturated level is the median efficiency of the RNA that capture is seen to have added. RNA is counted in
   fragments, and one gene may hold most of a library's, so the gene with the most counts for no more than the next, and
   none sets the level alone (:func:`_saturated_level`). A gene here is the exons that touch or a junction joins: where
   one highly expressed RNA may lie, not where a probe acts, and no reading is shared across it.
7. **The other strand's RNA** is not gDNA. Unannotated RNA may lie on the strand opposite a gene. The solve assigns it
   to gDNA, and the exons that hold it look captured, with RNA of their own beside it. gDNA lies on both strands and
   this RNA on one (:mod:`.other_strand`). How many of the exons that look captured hold it is fitted, and the evidence
   of every object's strands allows for it: in the level at which the object is read, and in the evidence for its own
   capture and for that of its neighbours.

**What a count is worth.** An object's gDNA count comes with the solve's standard error of its logarithm. A count
``k`` at an error ``e`` weighs as ``1/(1/k + e²)`` fragments, whose counting error alone is as large. How high an object
is captured, as what surrounds it is or by itself, rests on counts weighed so. Whether it is captured at all is decided
on its assigned count in full, the one the EM's prior holds it to, and on the exons by their neighbours too. The six
numbers are fitted to the counts in full as well. They describe a population, and the errors are not spread over it
alike: an object without a fragment is known for certain to hold no gDNA, while one that holds some is known the less
the more RNA lies on it. Weighed by its errors a population of places captured alike would look like one where some are
and some are not. That holds as far as the strands measure the counts. For the rest they are weighed so all the same: there
a count under RNA is no measurement, and with no gDNA at all a thousandth of the RNA, assigned to gDNA, would look like
capture on every exon. So a count takes that part of its error's square in the fit which the strands do not keep of their
information.
An assigned count is a share of an object's fragments, and where it is not a whole number it stands for one of the two
beside it, as often as their mean requires (``log_assigned`` in ``native/capture_places.h``).

Layer 5. Gate: ``tests/calibration/test_capture_efficiency.py``; for the joint inference over linked exons,
``tests/calibration/test_exons_decide_together.py``.
"""

from __future__ import annotations

import functools
import logging
import math
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np
from scipy.optimize import OptimizeResult, minimize
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.special import gammainc, gammaincinv, gammaln, xlogy

from ..config import CONSTANTS
from ..native import CapturePlaces, PlaceEvidence, chance_together, likeliest_share
from .gdna_density import BackgroundLaw, background_law, reference_rates
from .other_strand import (
    other_strand_evidence,
    other_strand_share,
    strand_columns,
)
from .region_arrays import boundary_region_indices, region_right_boundary
from .signature import RegionType, coarse_type_array

__all__ = ["CaptureReading", "effective_counts", "fit_capture_reading"]

logger = logging.getLogger(__name__)

_TINY = float(np.finfo(np.float64).tiny)
_EPS = float(np.finfo(np.float64).eps)

#: A log beyond this is lost in a double beside 1.
_RESOLVED = -math.log(_EPS)

#: Floor below which a tiny positive loss is not rescaled inside ``_climb`` (its reciprocal and its square stay finite).
_SCALE_FLOOR = math.sqrt(_TINY)


@dataclass(frozen=True, slots=True)
class CapturedPlaces:
    """The library's captured places as its gDNA shows them: six numbers, and the steps their fit took."""

    #: The captured level over the background at a full bait, its relative variance from place to place, and the part of
    #: that variance an object has in common with what surrounds it.
    level: float
    spread: float
    common: float
    #: The share of places captured, and how often an object shares the capture of what surrounds it.
    share: float
    agreement: float
    #: The bases a bait holds.
    bait: float
    n_steps: int


@dataclass(frozen=True, slots=True)
class CaptureReading:
    """The capture reader's output for one library in uncaptured-baseline units (the background is 1)."""

    #: float64[n_regions] — each region's capture efficiency.
    efficiency_region: np.ndarray
    #: float64[n_boundaries] — each boundary's capture efficiency, likewise.
    efficiency_boundary: np.ndarray
    #: bool[n_regions] — regions whose readout opportunity exceeds ``opportunity_floor``.
    resolved_region: np.ndarray
    #: The saturated level: the median efficiency of the RNA that capture is seen to have added (``>= 1``; 1 when flat).
    saturation: float
    #: 1 where a capture is read, and 0 where none is: the level and every efficiency are then 1.
    weight: float
    #: The library's uncaptured gDNA rate, in fragments per unit opportunity, and its relative variance (0 and 0 when
    #: nothing was fitted).
    background_rate: float
    background_spread: float
    #: The captured places; ``None`` when nothing was fitted.
    places: CapturedPlaces | None
    #: Why no capture is read; empty when it is.
    reason: str


def effective_counts(
    count: np.ndarray,
    eff: np.ndarray,
    obs: np.ndarray,
    error: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Return supported ``(count, eff)`` pairs; ``error`` determines observation validity only.

    A genuinely empty observation (``obs == 0`` and ``count == 0``) with exposure above ``opportunity_floor``
    measures zero regardless of ``error``. A positive observation (``obs > 0``, finite) requires a finite
    non-negative ``error`` and a count no larger than itself: calibration assigns to gDNA a share of what it observed.
    Any invalid, inconsistent, non-finite, negative, or sub-floor entry maps to ``(0, 0)``.
    """
    opp_floor = float(CONSTANTS.calibration.opportunity_floor)
    k = np.asarray(count, dtype=np.float64)
    S = np.asarray(eff, dtype=np.float64)
    m = np.asarray(obs, dtype=np.float64)
    e = np.asarray(error, dtype=np.float64)
    empty = (m == 0.0) & (k == 0.0)
    identified = (m > 0.0) & np.isfinite(m) & np.isfinite(e) & (e >= 0.0) & (k <= m)
    ok = np.isfinite(k) & (k >= 0.0) & np.isfinite(S) & (S > opp_floor)
    live = ok & (empty | identified)
    return np.where(live, k, 0.0), np.where(live, S, 0.0)


def _climb(loss, x: np.ndarray, bounds: list[tuple[float, float]]) -> OptimizeResult:
    """Where the climbs from ``x`` end. The likelihood's slope jumps where the bait, the last of its numbers, passes a
    whole base, and a climb can stop there far from the top; one long step can also carry it to a lower peak at a long
    bait. So the climbs hold the bait where it is and let it go in turn, each from where the last one ended, until
    letting it go gains nothing."""
    c = CONSTANTS.landscape
    best, steps, free = math.inf, 0, False
    while steps < c.capture_fit_max_steps:
        # L-BFGS-B stops when df <= ftol * max(|f_k|, |f_{k+1}|, 1.0). On sparse libraries where the mean negative
        # log-likelihood f0 sits below 1, that 1.0 floor turns ftol into an absolute tolerance and stalls climbs early.
        # Rescaling by 1/f0 on the first evaluation inside minimize keeps the objective near 1 without evaluating loss
        # before minimize starts (preserving NaN-on-entry semantics) while fit.fun always returns the unscaled loss.
        scale = 1.0
        scaled = False

        def objective(theta: np.ndarray) -> tuple[float, np.ndarray]:
            nonlocal scale, scaled
            val, grad = loss(theta)
            if not scaled:
                scaled = True
                if math.isfinite(val) and _SCALE_FLOOR < val < 1.0:
                    scale = 1.0 / val
            return (val, grad) if scale == 1.0 else (val * scale, np.asarray(grad) * scale)

        fit = minimize(
            objective,
            x,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds if free else [*bounds[:-1], (x[-1], x[-1])],
            options=dict(
                ftol=c.capture_fit_tolerance, gtol=0.0, maxiter=c.capture_fit_max_steps - steps
            ),
        )
        steps += fit.nit
        # the value at the point itself: where its search along a line fails, the routine returns that of another point
        fit.fun, fit.jac = loss(fit.x)
        # written so that a likelihood that is no number ends the climbs too; scaled consistently with L-BFGS-B above
        if free and not best - fit.fun > c.capture_fit_tolerance * max(abs(fit.fun), 1.0 / scale):
            break
        x, best, free = fit.x, fit.fun, not free
    else:
        logger.warning(
            "calibration: the fit of the captured places stopped short, at its limit of %d steps",
            c.capture_fit_max_steps,
        )
    fit.nit = steps
    return fit


def _fit_places(
    places: CapturePlaces,
    evidence: PlaceEvidence,
    k: np.ndarray,
    mean: np.ndarray,
    w: np.ndarray,
    in_full: float,
) -> OptimizeResult | None:
    """The six numbers under which the objects' counts, each together with what surrounds it, are likeliest. Each count
    is weighed by the solve's error, or taken in full as it was assigned as far as ``in_full``, from 0 to 1. ``None``
    where no object that can hold a target base holds more gDNA than the background expects of it.

    The likelihood can have several peaks, for the same excess can be a few places captured much or many captured a
    little. The size of the excess follows from the counts alone. So the fit evaluates levels a factor of two apart,
    from the most any object holds down to where all places but one would be captured, each at the odds of a captured
    place that give it nearly all of the excess where it is high, and climbs from every peak among them. The highest end
    stands. It can still miss a higher one: on 4 of 423 saved simulated libraries it ends more than one unit of log
    likelihood short, 2.5 at the worst, and thousands of units on some samples of a real reference RNA with little gDNA.
    At the start a bait is one base, where any base of the target catches a fragment whole.
    Where exons are longer than a fragment a longer bait at a higher level describes the same efficiencies; where they
    are shorter it does not, and the climbs find it.

    A level's relative variance is at most 1, the widest a Gamma can be without piling up at zero: beyond it "captured"
    would describe the uncaptured. The share of places and the agreement stay one object short of 0 and 1: less than one
    of the library's objects cannot be distinguished from none. Nearer the end the first object that differs is all but
    ruled out, the likelihood falls off steeply, and the climb would stop at the foot of that fall."""
    on = (places.target_share(1.0)[0] > 0.0) & (mean > 0.0)
    k, mean, w = k[on], mean[on], w[on]
    excess = float((w * np.maximum(k - mean, 0.0)).sum())
    if not excess > 0.0:
        return None
    n = max(float(w.sum()), 1.0)
    one = 1.0 / (n + 1.0)
    base = 1.0 / places.longest_fragment
    bounds = [
        (-_RESOLVED, _RESOLVED),
        (_EPS, 1.0),
        (0.0, 1.0),
        (one, 1.0 - one),
        (math.log(one), math.log1p(-one)),
        (base, 1.0),
    ]

    # the climbs evaluate the points that they begin and end at more than once
    @functools.cache
    def at(theta: bytes) -> tuple[float, np.ndarray]:
        return evidence.loglik(np.frombuffer(theta), in_full)

    def loss(theta: np.ndarray) -> tuple[float, np.ndarray]:
        value, gradient = at(np.asarray(theta, np.float64).tobytes())
        return -value / n, -gradient / n

    size, most = excess / float((w * mean).sum()), float((k / mean).max()) - 1.0
    levels = most * 0.5 ** np.arange(math.ceil(math.log2(most * n / size)) + 1)
    line = [[math.log(c), 1.0, 0.5, 0.5, -math.log1p(c / size), base] for c in levels]
    line = np.clip(line, *np.array(bounds).T)
    value = np.r_[-math.inf, [evidence.value(x, in_full) / n for x in line], -math.inf]
    peaks = line[(value[1:-1] > value[:-2]) & (value[1:-1] >= value[2:])]
    ends = [_climb(loss, x, bounds) for x in peaks]
    highest = min(ends, key=lambda fit: fit.fun)
    highest.nit = sum(fit.nit for fit in ends)
    return highest


def _median_efficiency(
    chance: np.ndarray, shape: np.ndarray, rate: np.ndarray, n_threads: int = 1
) -> np.ndarray:
    """The median of an atom at 1 and of Gammas of ``(shape, rate)`` held at these chances, one row each."""
    raised = chance.sum(axis=0)
    efficiency = np.ones(raised.size)

    def median(at: np.ndarray) -> None:
        efficiency[at] = _raised_median(chance[:, at], shape[:, at], rate[:, at])

    with ThreadPoolExecutor(n_threads) as pool:
        list(pool.map(median, np.array_split(np.flatnonzero(raised > 0.5), n_threads)))
    return efficiency


def _raised_median(p: np.ndarray, shape: np.ndarray, rate: np.ndarray) -> np.ndarray:
    """:func:`_median_efficiency` where the Gammas hold more than half."""
    raised = p.sum(axis=0)
    # with the atom, half of all lies below the median; the mixture's lies between the Gammas' own. No object holds less
    # than its uncaptured gDNA: a median below 1, which can be too small for any search to end at, reads 1
    below = raised - 0.5
    ends = np.maximum(gammaincinv(shape, below / raised) / rate, 1.0)
    x, high = ends.min(axis=0), ends.max(axis=0)
    low, scale, moving = x.copy(), gammaln(shape), np.arange(x.size)
    with np.errstate(all="ignore"):
        while moving.size:
            was, k, r = x[moving], shape[:, moving], rate[:, moving]
            over = (p[:, moving] * gammainc(k, r * was)).sum(axis=0) - below[moving]
            lo = low[moving] = np.where(over < 0.0, was, low[moving])
            hi = high[moving] = np.where(over < 0.0, high[moving], was)
            # Newton's step, or half the bracket where that would leave it
            density = p[:, moving] * np.exp(xlogy(k, r * was) - r * was - scale[:, moving])
            step = was - over * was / density.sum(axis=0)
            step = np.where((lo <= step) & (step <= hi), step, 0.5 * (lo + hi))
            x[moving] = step
            moving = moving[np.abs(step - was) > CONSTANTS.landscape.capture_fit_tolerance * step]
    return x


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> float | None:
    """Lower weighted median (50% breakdown point, 0 parameters); ``None`` if no positive weight. Where half of the weight
    ends exactly at a value it is that value, however the sums were rounded."""
    m = np.isfinite(values) & np.isfinite(weights) & (weights > 0.0)
    if not np.any(m):
        return None
    order = np.argsort(values[m])
    held = np.cumsum(weights[m][order])
    half = 0.5 * held[-1] * (1.0 - held.size * _EPS)
    return float(values[m][order[np.searchsorted(held, half)]])


def _genes(exon: np.ndarray, lo: np.ndarray, hi: np.ndarray, junctions) -> np.ndarray:
    """A label for every object, regions then boundaries: the exons that touch or that a junction joins are one gene, and
    a boundary belongs to the exon beside it."""
    n = exon.size
    touch = exon[lo] & exon[hi]
    joined = np.r_[lo[touch], junctions[0]], np.r_[hi[touch], junctions[1]]
    graph = coo_matrix((np.ones(joined[0].size, dtype=bool), joined), shape=(n, n))
    gene = connected_components(graph, directed=False)[1]
    return np.concatenate([gene, np.where(exon[lo], gene[lo], gene[hi])])


def _saturated_level(efficiency: np.ndarray, added: np.ndarray, gene: np.ndarray) -> float | None:
    """The median efficiency of the RNA that capture is seen to have ``added``, where the gene with the most of it
    counts for no more than the gene with the second most; ``None`` where fewer than two genes show any."""
    held = np.bincount(gene, added, minlength=2)
    second, first = np.sort(held)[-2:]
    if not second > 0.0:
        return None
    return _weighted_median(
        efficiency, np.where(gene == held.argmax(), second / first, 1.0) * added
    )


def _agreement(
    log_odds: np.ndarray,
    share: float,
    first: np.ndarray,
    second: np.ndarray,
    touch: np.ndarray | float = 0.0,
    n_threads: int = 1,
) -> float:
    """How often two linked objects are captured alike where their fragments share no base: the likeliest share of such
    links whose ends are one draw at the ``share`` of places captured, and not two, given the evidence of each end's own
    fragments, ``log_odds``. One link certain to be one draw and one certain not to be are counted besides (Laplace's
    rule). At the chance ``touch`` that a link's fragments do share a base its ends are one draw."""
    for_capture, against_capture = math.log(share), math.log1p(-share)
    a, b = log_odds[first], log_odds[second]
    one = np.logaddexp(for_capture + a + b, against_capture)
    two = np.logaddexp(for_capture + a, against_capture) + np.logaddexp(
        for_capture + b, against_capture
    )
    with np.errstate(divide="ignore"):
        otherwise = np.logaddexp(np.log(touch) + one, np.log1p(-np.asarray(touch)) + two)
    return likeliest_share(one - otherwise, np.ones(a.size), n_threads)


def _joint_chance(
    log_odds: np.ndarray,
    share: float,
    exon: np.ndarray,
    lo: np.ndarray,
    hi: np.ndarray,
    junctions: tuple[np.ndarray, np.ndarray],
    spliced: np.ndarray,
    skipped: np.ndarray,
    touching: np.ndarray,
    n_threads: int = 1,
) -> np.ndarray:
    """The chance that each object is captured, inferred jointly from the evidence of every one's own fragments.
    ``log_odds`` is that evidence, in nats: how much likelier an object's fragments are if it is captured than if it is
    not.

    The links follow the RNA: an exon's region with the boundary at each of its ends, and the two ends that a splice
    joins, which ``junctions`` names. An exon and its end are captured alike at the chance, ``touching``, that their
    fragments share a base. Beyond that linked objects are captured alike as often as this library's are
    (:func:`_agreement`), and otherwise each by itself, at the ``share`` of places captured. The links within the exons
    come first and then the splices, the more RNA the earlier, and of those with as much the one that has ``skipped``
    the fewer bases, so that the end from which the genome is read does not decide (it does where both are equal). One
    that would close a loop is left out, so that no evidence comes back to the object it came from."""
    cut = exon.size + np.arange(lo.size)
    ends = np.r_[lo[exon[lo]], cut[exon[hi]]], np.r_[cut[exon[lo]], hi[exon[hi]]]
    crossed = np.lexsort((skipped, -spliced))
    crossed = crossed[: np.count_nonzero(spliced > 0.0)]
    splices = np.asarray(junctions[0])[crossed], np.asarray(junctions[1])[crossed]
    touch = np.r_[touching[lo[exon[lo]]], touching[hi[exon[hi]]]]
    apart = _agreement(log_odds, share, *ends, touch, n_threads)
    across = _agreement(log_odds, share, *splices, 0.0, n_threads)
    logger.info(
        "calibration: an exon and an end that its fragments do not reach are captured alike in %.4f of %d cases, the two "
        "ends of a splice in %.4f of %d",
        apart,
        np.count_nonzero(touch < 1.0),
        across,
        splices[0].size,
    )
    first, second = (np.concatenate(links).astype(np.int64) for links in zip(ends, splices))
    agree = np.r_[touch + (1.0 - touch) * apart, np.full(splices[0].size, across)]
    return chance_together(log_odds, share, first, second, agree, n_threads)


def _axis(values, name: str, expected: int, *, dtype=np.float64) -> np.ndarray:
    out = np.ascontiguousarray(values, dtype=dtype)
    if out.shape != (expected,):
        raise ValueError(
            f"fit_capture_reading: {name} has shape {out.shape}; expected ({expected},)."
        )
    return out


def fit_capture_reading(
    signature: np.ndarray,
    count_region: np.ndarray,
    eff_region: np.ndarray,
    obs_region: np.ndarray,
    error_region: np.ndarray,
    count_boundary: np.ndarray,
    eff_boundary: np.ndarray,
    obs_boundary: np.ndarray,
    error_boundary: np.ndarray,
    *,
    strands: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float],
    ref_id: np.ndarray,
    start: np.ndarray,
    end: np.ndarray,
    gdna_fl_pmf: np.ndarray,
    boundary_conserved_share: np.ndarray,
    rna_region: np.ndarray,
    rna_boundary: np.ndarray,
    rna_junction: np.ndarray,
    junctions: tuple[np.ndarray, np.ndarray],
    background: BackgroundLaw,
    strands_kept: float = 1.0,
    n_threads: int = 1,
) -> CaptureReading:
    """Read every region's and boundary's capture efficiency from the library's own gDNA.

    ``count_*`` is each object's gDNA as calibration assigned it, ``eff_*`` its gDNA opportunity, ``obs_*`` its
    unspliced fragments and ``error_*`` the standard error of its gDNA share's log. ``strands`` is every object's,
    regions then boundaries: its unspliced fragments on the genome's plus and minus columns and whether its annotation
    admits RNA on either strand (:func:`~.other_strand.other_strand_evidence`); then the library's RNA sense fraction
    and how uncertain it is at one place, as a standard deviation: its scatter from place to place with its own error.
    ``strands_kept`` is the part of its information that a fragment's strand keeps
    (:attr:`~.strand_balance.StrandBalance.information`): so far a count is read by its strands, and for the rest as the
    solve assigned it.
    ``ref_id``, ``start`` and ``end`` place the regions, which tile their references, and ``gdna_fl_pmf`` is the gDNA
    fragment length law: together they determine which objects' fragments can hold the same target base.
    ``boundary_conserved_share`` is each boundary's conserved crossing opportunity, its two sides summed: a boundary's
    count weighs at that share of its crossing opportunity, so a fragment that several objects hold is counted as one.
    ``rna_*`` are the library's RNA fragments that fit one place, each once: those a region holds whole, those that
    cross a boundary and those spliced at a junction, which joins the regions ``junctions`` names, its source's and its
    destination's. ``background`` is the uncaptured gDNA's law, as the intergenic regions were fitted; a genome with no
    intergenic sequence to read one from is read on its introns.
    ``n_threads`` is the thread budget (0: every core); the result is bit-identical at every count."""
    sig = np.asarray(signature, dtype=np.uint8)
    if sig.ndim != 1:
        raise ValueError(f"fit_capture_reading: signature must be 1-D; got shape {sig.shape}.")
    n_r = int(sig.shape[0])
    rid = _axis(ref_id, "ref_id", n_r, dtype=np.int32)
    lo, hi = boundary_region_indices(rid)
    of = np.concatenate([rid, rid[lo]])  # each object's reference
    n_b = int(np.asarray(count_boundary).size)
    if lo.size != n_b:
        raise ValueError(
            f"fit_capture_reading: {n_b} boundaries on a reference layout with {lo.size}."
        )
    error = np.concatenate(
        [_axis(error_region, "error_region", n_r), _axis(error_boundary, "error_boundary", n_b)]
    )
    S_b = _axis(eff_boundary, "eff_boundary", n_b)
    # regions first, then boundaries
    k, S = effective_counts(
        np.concatenate(
            [_axis(count_region, "count_region", n_r), _axis(count_boundary, "count_boundary", n_b)]
        ),
        np.concatenate([_axis(eff_region, "eff_region", n_r), S_b]),
        np.concatenate(
            [_axis(obs_region, "obs_region", n_r), _axis(obs_boundary, "obs_boundary", n_b)]
        ),
        error,
    )
    conserved = _axis(boundary_conserved_share, "boundary_conserved_share", n_b)
    rna = np.concatenate(
        [_axis(rna_region, "rna_region", n_r), _axis(rna_boundary, "rna_boundary", n_b)]
    )
    spliced = _axis(rna_junction, "rna_junction", np.asarray(junctions[0]).size)
    *columns, kappa, strand_scatter = strands
    columns = [_axis(x, "strands", n_r + n_b) for x in columns]
    resolved = S > 0.0
    w = (
        np.concatenate([np.ones(n_r), np.clip(conserved / np.maximum(S_b, _TINY), 0.0, 1.0)])
        * resolved
    )
    error = np.where(k > 0.0, error, 0.0)
    coarse = coarse_type_array(sig)
    exon = coarse == int(RegionType.EXON)

    def flat(reason: str, rate=0.0, spread=0.0, captured=None):
        return CaptureReading(
            efficiency_region=np.ones(n_r),
            efficiency_boundary=np.ones(n_b),
            resolved_region=resolved[:n_r],
            saturation=1.0,
            weight=0.0,
            background_rate=rate,
            background_spread=spread,
            places=captured,
            reason=reason,
        )

    if n_r == 0:
        return flat("no region")
    places = CapturePlaces(
        rid,
        _axis(start, "start", n_r, dtype=np.int64),
        _axis(end, "end", n_r, dtype=np.int64),
        exon,
        _axis(gdna_fl_pmf, "gdna_fl_pmf", np.asarray(gdna_fl_pmf).size),
        n_threads,
    )
    threads = places.n_threads
    # what is uncaptured is read off each reference's intergenic regions or, where it has none, its other objects none
    # of whose fragments can hold a target base
    n_refs = int(rid.max()) + 1
    apart = resolved & (np.r_[coarse, np.full(n_b, -1)] == int(RegionType.INTERGENIC))
    off = resolved & (places.target_share(1.0)[0] <= 0.0)
    apart |= off & (np.bincount(of[apart], minlength=n_refs) == 0)[of]
    if not background.informative:
        background = background_law(k[apart], S[apart], background.departure, n_threads)
    if not background.informative:
        return flat("no sequence where no probe reaches")
    rate, spread = math.exp(background.log_rate), 1.0 / background.size
    mean = reference_rates(k[apart], S[apart], of[apart], n_refs, background.size)[of] * S
    unread = np.unique(of[(k > 0.0) & (mean == 0.0)])
    if unread.size:
        logger.info(
            "calibration: %d reference sequences hold gDNA and nothing off the exons to read its uncaptured rate from: "
            "no capture is read on them",
            unread.size,
        )

    total, other, channel_error = strand_columns(*columns, float(kappa))
    evidence = PlaceEvidence(places, k, mean, error, w, spread, background.departure)
    # as far as the strands do not measure it, a count under RNA is no measurement, and only its error shows that
    kept = float(strands_kept) if (channel_error >= 0.0).any() else 0.0
    fit = _fit_places(places, evidence, k, mean, w, kept)
    if fit is None:
        return flat("no target holds more gDNA than the uncaptured background", rate, spread)
    captured = CapturedPlaces(
        level=math.exp(fit.x[0]),
        spread=float(fit.x[1]),
        common=float(fit.x[2]),
        agreement=float(fit.x[3]),
        share=math.exp(fit.x[4]),
        bait=float(fit.x[5]) * places.longest_fragment,
        n_steps=int(fit.nit),
    )
    # how high an object is captured, and in which of the two ways, rests on the counts weighed by their errors
    known, shape, scale = evidence.posterior(fit.x)
    found = known.sum(axis=0)
    exonic = np.concatenate([exon, exon[lo] | exon[hi]]) & (mean > 0.0)
    at = np.flatnonzero(exonic)
    # the share of the RNA on an exon's object that capture is read to have added, and how far gDNA shows there at all:
    # the chance that a count of the mean known there is not zero
    raised = np.zeros(k.size)
    raised[at] = 1.0 - 1.0 / _median_efficiency(known, shape, scale, threads)[at]
    shows = -np.expm1(-evidence.known_count())
    # each object's evidence for its own capture, by its count or its strands and by its strands alone. The strands allow
    # for the other strand's RNA, at the share of the exons that look captured which is fitted to hold it
    others = other_strand_share(
        other_strand_evidence(*columns, float(kappa), threads),
        np.where(exonic, found * shows, 0.0),
        threads,
    )
    given = fit.x, total, other, channel_error, float(strand_scatter), others
    log_odds, _, strand_gdna, strand_gdna_error = evidence.own_evidence(*given)
    # the RNA that is certain, each spliced fragment divided between the two boundaries it is spliced across in proportion
    # to what capture is seen to have added there
    cut = n_r + region_right_boundary(rid)
    source, target = cut[junctions[0]], cut[np.asarray(junctions[1]) - 1]
    seen = raised * shows
    both = seen[source] + seen[target]
    here = np.divide(seen[source], both, out=np.full(both.size, 0.5), where=both > 0.0)
    certain = np.bincount(source, spliced * here, minlength=k.size) + np.bincount(
        target, spliced * (1.0 - here), minlength=k.size
    )
    gene = _genes(exon, lo, hi, junctions)[at]

    # whether an object is captured is decided on the count assigned to it in full, and on the exons by their neighbours
    # too. A fragment that crosses several boundaries is counted once, as in the fit
    by_count = evidence.assigned_chance(fit.x)
    efficiency = _median_efficiency(by_count, shape, scale, threads)
    level = _saturated_level(efficiency[at], (rna + certain)[at] * seen[at], gene)
    skipped = np.asarray(start)[junctions[1]] - np.asarray(end)[junctions[0]]
    links = exon, lo, hi, (source, target), spliced, skipped, places.touching()
    # what lies around an object is then read by its strands as well, as far as they go, each count weighed by the error
    # that they leave
    by_strands = exonic & (channel_error >= 0.0)
    if by_strands.any():
        read = kept * strand_gdna + (1.0 - kept) * k
        # the part of the count that the strands give, and 1 exactly where they give all of it
        part = np.divide(kept * strand_gdna, read, out=np.full(k.size, kept), where=read > 0.0)
        slip = part * strand_gdna_error + (1.0 - part) * error
        k, error = np.where(by_strands, read, k), np.where(by_strands, slip, error)
        evidence = PlaceEvidence(places, k, mean, error, w, spread, background.departure)
    own_way, own_shape, own_rate = evidence.posterior_by_strands(*given)
    del evidence, places  # they hold more room than all that follows needs
    chance = _joint_chance(w * log_odds, captured.share, *links, threads)
    # an exon's object is read by its strands as far as they distinguish gDNA from RNA. The rest is read by its count as
    # far as that shows capture by itself, and by its strands as far as only its neighbours do
    on_count = (by_count.sum(axis=0) * np.where(by_strands, 1.0 - kept, 1.0))[at]
    own = (x[:, at] for x in (own_way * chance, own_shape, own_rate))
    assigned = (x[:, at] for x in (known / np.maximum(found, _TINY) * chance, shape, scale))
    efficiency[at] = (
        _median_efficiency(*own, threads) ** (1.0 - on_count)
        * _median_efficiency(*assigned, threads) ** on_count
    )
    if not (efficiency > 1.0).any():
        return flat("no object is likelier captured than not", rate, spread, captured)
    level = level if level is not None and level > 1.0 else 1.0 + captured.level
    return CaptureReading(
        efficiency_region=efficiency[:n_r],
        efficiency_boundary=efficiency[n_r:],
        resolved_region=resolved[:n_r],
        saturation=level,
        weight=1.0,
        background_rate=rate,
        background_spread=spread,
        places=captured,
        reason="",
    )
