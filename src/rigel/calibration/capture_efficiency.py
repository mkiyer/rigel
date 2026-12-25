"""Per-object capture efficiency, read from the gDNA around every object.

gDNA is one physical template before capture, so an object's gDNA density after capture, over that of the uncaptured
background, is its capture efficiency. An object is a region (its contained fragments) or a boundary (its crossing
fragments).

A probe acts on fragments, not on genes or exons, and Rigel does not know where the probes are. The only thing it may
assume is reach: a fragment is captured by the target bases it holds, so two objects whose fragments can hold the same
target base are captured alike as far as they do. The target is the annotated exon bases. An exon of 40 bases is read
with the boundaries and exons one fragment length around it, because the fragments that hold it hold theirs. An exon a
kilobase away in the same gene may be probed or not: how often two such exons are captured alike is learned from the
library, and nothing else is assumed of them.

1. **The background** is the gDNA of the intergenic regions, scattered as the solve's own law of them says
   (:func:`~.gdna_density.background_law`). Every reference sequence is read against the rate of its own, for it may have
   any number of copies, as the mitochondrial genome has (:func:`~.gdna_density.reference_rates`), or of its introns
   where it has none. One with neither, a spike-in that is exon from end to end, says nothing of its uncaptured gDNA: it
   reads 1 and teaches nothing.
2. **The surroundings** of an object are the gDNA the other objects' fragments put on its own target bases: ``K``
   fragments where the background expects ``M0``, each counted once, by the chance that it holds one of those bases.
3. **The places.** An object's efficiency is ``1 + c·T``: ``c`` the capture level of its place and ``T`` the share of a
   bait its fragments can fill, ``E[min(target bases held, bait)] / bait``. Six numbers are learned from the library, as
   those under which its objects' counts, each together with what surrounds it, are likeliest (:func:`_fit_places`): the
   captured level, how widely it varies from place to place and how much of that an object has in common with what
   surrounds it, the share of places captured, how often an object shares the capture of what surrounds it, and the bases
   a bait holds.
4. **The reading** is the median of what the surroundings and the object's own count leave: exactly 1 where being
   captured is the less likely. An object with much gDNA reads itself, one with little reads its surroundings, and one
   with neither reads the library. Of one captured by itself, as an exon covered in part or an intron that holds a probe
   may be, only the captured places' mean level is known beside its own count: how alike they are says nothing of it. No
   target base shows how often an intron holds a probe, so the chance that it does is the run setting for an object
   leaving the background, ``calibration.intron_departure_prior``.
5. **Exons decide together.** A loud exon hides its gDNA. The solve holds most exons to be uncaptured, so under much RNA
   it books next to none, whatever lies there, and that count is its prior and not evidence. Each object that can hold a
   target base therefore says for its own capture what its booked count says or, where they say more for it, what its
   strands do: a small count speaks against capture only as far as the strands would have shown a captured place's gDNA.
   Under much RNA they show little, for the share of RNA that lies on the wrong strand differs from place to place.
   What an object cannot say its neighbours may (:func:`_decided_together`), along the RNA: the region of an exon is
   linked with the boundary at each of its ends, and an end with the one that a splice joins it to, wherever RNA is seen
   to cross. A fragment that crosses several boundaries is heard once, at each by the share that is that boundary's. A
   probe captures fragments, so an exon and its end are captured alike as far as their fragments share bases: for sure
   where the exon is shorter than a fragment, however it is cut. Beyond that, and across a splice, how often linked
   objects are captured alike is learned for either kind of link: near always where the probes tile a transcript, near
   never across the splices of a gene with one probe. An exon that only its neighbours show to be captured is read by the
   gDNA that its strands leave a captured place, not by the count the solve booked: at the library's level where they say
   nothing, near 1 where they show next to none.
6. **The library's weight.** Capture that raised the exons' gDNA raised their RNA alike, so the readings are borne out
   as far as the RNA lies where they are seen. Every efficiency is raised to the library's weight, the odds of the share
   of the exons' RNA that capture is seen to have added, at most 1. So a reading stands as it is where that share is at
   least a half, and at a weight of 0.67 a reading of 525 is published as 66. Each fragment is judged on the object it
   lies on, as the gDNA is: the region that holds it whole, the boundary it crosses, or the better seen of the two
   boundaries it is spliced across. An object where the solve knows of hardly a gDNA fragment is not seen to be captured,
   whatever it reads, nor is one that only its neighbours show.

   RNA is counted in fragments, and one gene may hold most of a library's. So that none decides for all the others, the
   loudest gene counts for no more than all the others together, among the RNA that capture is seen to have added and
   among the rest (:func:`_heard`), and the share is taken of what is left. What one gene alone shows is not capture. In
   the saturated level the loudest gene counts as the next loudest, so that none sets it alone.
   A gene here is the exons that touch or a junction joins: where one loud RNA may lie, not where a probe acts, and no
   reading is shared across it.
7. **The other strand's RNA** bears out no capture. RNA the annotation does not know may lie on a gene's other strand.
   The solve books it as gDNA, and the exons that hold it look captured, with RNA of their own beside it. gDNA lies on
   both strands and this RNA on one, so an object's own strand tells them apart (:mod:`.other_strand`). How many of the
   exons that look captured hold it is fitted, and an object speaks for the weight by the odds that what it shows is
   gDNA: in full from even odds up, and less in proportion below, so that no share of them switches the reading off.
   What is taken off counts neither way, for an exon that holds this RNA may be captured or not. Its own reading stands:
   what the solve books there lies there, and the EM must place it there. In a library without strands every object
   speaks in full.

An object's gDNA comes with a log error, the solve's own and what the strands' scatter adds
(:meth:`~.strand_balance.StrandBalance.with_scatter`), and a count ``k`` at an error ``e`` weighs as the ``1/(1/k + e²)``
fragments that leave the same one. All that is learned of the places rests on counts weighed so, and so does how high an
object is captured, as what surrounds it is or by itself. Whether it is captured at all is asked of the count it is
booked with, the one the EM's prior holds it to, and on the exons of the neighbours too.

Layer 5. Gate: ``tests/calibration/test_capture_efficiency.py``; for what the exons decide together,
``tests/calibration/test_exons_decide_together.py``.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import OptimizeResult, minimize
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.special import gammainc, gammaincinv, gammaln, xlogy

from ..config import CONSTANTS
from ..native import CapturePlaces, PlaceEvidence, chance_together
from .gdna_density import BackgroundLaw, background_law, reference_rates
from .lock_departure import departure
from .other_strand import (
    other_strand_evidence,
    other_strand_share,
    strand_columns,
    strand_vote,
)
from .region_arrays import boundary_region_indices, region_right_boundary
from .signature import RegionType, coarse_type_array

__all__ = ["CaptureReading", "effective_counts", "fit_capture_reading"]

logger = logging.getLogger(__name__)

_TINY = float(np.finfo(np.float64).tiny)
_EPS = float(np.finfo(np.float64).eps)

#: A log beyond this is lost in a double beside 1.
_RESOLVED = -math.log(_EPS)


@dataclass(frozen=True, slots=True)
class CapturedPlaces:
    """What the library's gDNA says of its captured places: six numbers, and the steps their fit took."""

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

    #: float64[n_regions] — each region's capture efficiency, at the library's weight.
    efficiency_region: np.ndarray
    #: float64[n_boundaries] — each boundary's capture efficiency, at the library's weight.
    efficiency_boundary: np.ndarray
    #: bool[n_regions] — regions whose readout opportunity exceeds ``opportunity_floor``.
    resolved_region: np.ndarray
    #: The saturated level: the median efficiency of the RNA that capture is seen to have added, at the library's weight
    #: (``>= 1``; 1 when flat).
    saturation: float
    #: The power every efficiency is raised to, in ``[0, 1]``; 0 claims no capture anywhere.
    weight: float
    #: The share of the exons' RNA fragments that capture is seen to have added, in ``[0, 1]``, the loudest gene counted
    #: for no more than all the others together.
    rna_share: float
    #: The share of the RNA that capture seems to have added which the strands set aside, in ``[0, 1]``: what shows beside
    #: it is RNA of the other strand and not gDNA (:mod:`.other_strand`).
    set_aside: float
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
    non-negative ``error`` and a count no larger than itself: calibration books a share of what it observed. Any
    invalid, inconsistent, non-finite, negative, or sub-floor entry maps to ``(0, 0)``.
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
        fit = minimize(
            loss,
            x,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds if free else [*bounds[:-1], (x[-1], x[-1])],
            options=dict(
                ftol=c.capture_fit_tolerance, gtol=0.0, maxiter=c.capture_fit_max_steps - steps
            ),
        )
        steps += fit.nit
        # the value at the point itself: where its search along a line fails, the routine states that of another point
        fit.fun = loss(fit.x)[0]
        # written so that a likelihood that is no number ends the climbs too
        if free and not best - fit.fun > c.capture_fit_tolerance * max(fit.fun, 1.0):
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
) -> OptimizeResult | None:
    """The six numbers under which the objects' counts, each together with what surrounds it, are likeliest, each count as
    well as the solve knows it; ``None`` where no object that can hold a target base holds more gDNA than the background
    expects of it.

    The likelihood can have several peaks, for the same excess can be a few places captured much or many captured a
    little. How large it is the counts say by themselves. So the fit looks along levels an octave apart, from the most
    any object holds down to where all places but one would be captured, each at the odds of a captured place that give
    it nearly all of the excess where it is high, and climbs from every peak among them. The highest end stands. It can
    still miss a higher one: on 4 of 423 saved libraries it ends more than one unit of log likelihood short, 2.5 at the
    worst. At the start a bait is one base, where any base of the target catches a fragment whole. Where exons are longer
    than a fragment a longer bait at a higher level describes the same efficiencies; where they are shorter it does not,
    and the climbs find it.

    A level's relative variance is at most 1, the widest a Gamma can be without piling up at zero: beyond it "captured"
    would describe the uncaptured. The share of places and the agreement stay one object short of 0 and 1: less than one
    of the library's objects cannot be told from none. Nearer the end the first object that differs is all but ruled out,
    its likelihood is a cliff, and the climb would stop at the foot of it."""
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

    def loss(theta: np.ndarray) -> tuple[float, np.ndarray]:
        value, gradient = evidence.loglik(theta)
        return -value / n, -gradient / n

    size, most = excess / float((w * mean).sum()), float((k / mean).max()) - 1.0
    levels = most * 0.5 ** np.arange(math.ceil(math.log2(most * n / size)) + 1)
    line = [[math.log(c), 1.0, 0.5, 0.5, -math.log1p(c / size), base] for c in levels]
    line = np.clip(line, *np.array(bounds).T)
    value = np.r_[-math.inf, [-loss(x)[0] for x in line], -math.inf]
    peaks = line[(value[1:-1] > value[:-2]) & (value[1:-1] >= value[2:])]
    ends = [_climb(loss, x, bounds) for x in peaks]
    highest = min(ends, key=lambda fit: fit.fun)
    highest.nit = sum(fit.nit for fit in ends)
    return highest


def _median_efficiency(chance: np.ndarray, shape: np.ndarray, rate: np.ndarray) -> np.ndarray:
    """The median of an atom at 1 and of Gammas of ``(shape, rate)`` held at these chances, one row each."""
    raised = chance.sum(axis=0)
    efficiency = np.ones(raised.size)
    at = np.flatnonzero(raised > 0.5)
    if at.size == 0:
        return efficiency
    p, shape, rate = chance[:, at], shape[:, at], rate[:, at]
    # with the atom, half of all lies below the median; the mixture's lies between the Gammas' own. No object holds less
    # than its uncaptured gDNA: a median below 1, which can be too small for any search to end at, reads 1
    below = raised[at] - 0.5
    ends = np.maximum(gammaincinv(shape, below / raised[at]) / rate, 1.0)
    x, high = ends.min(axis=0), ends.max(axis=0)
    low, scale, moving = x.copy(), gammaln(shape), np.arange(at.size)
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
    efficiency[at] = x
    return efficiency


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> float | None:
    """Lower weighted median (50% breakdown point, 0 parameters); ``None`` if no positive weight."""
    m = np.isfinite(values) & np.isfinite(weights) & (weights > 0.0)
    if not np.any(m):
        return None
    order = np.argsort(values[m])
    held = np.cumsum(weights[m][order])
    return float(values[m][order[np.searchsorted(held, 0.5 * held[-1])]])


def _heard(fragments: np.ndarray, gene: np.ndarray) -> float:
    """The sum of the ``fragments``, the loudest ``gene``'s at no more than all the others' together."""
    held = np.sort(np.bincount(gene, fragments))
    others = float(held[:-1].sum())
    return others + min(float(held[-1]), others)


def _agreement(
    says: np.ndarray,
    share: float,
    first: np.ndarray,
    second: np.ndarray,
    touch: np.ndarray | float = 0.0,
) -> float:
    """How often two linked objects are captured alike where their fragments share no base: the likeliest share of such
    links whose ends are one draw at the ``share`` of places captured, and not two, by what each end ``says`` for itself,
    with one link sure to be and one sure not to be counted besides (Laplace's rule). At the chance ``touch`` that a
    link's fragments do share a base its ends are one draw."""
    yes, no = math.log(share), math.log1p(-share)
    a, b = says[first], says[second]
    one = np.logaddexp(yes + a + b, no)
    two = np.logaddexp(yes + a, no) + np.logaddexp(yes + b, no)
    with np.errstate(divide="ignore"):
        otherwise = np.logaddexp(np.log(touch) + one, np.log1p(-np.asarray(touch)) + two)
    return departure(np.r_[one - otherwise, math.inf, -math.inf], np.ones(a.size + 2))


def _decided_together(
    says: np.ndarray,
    share: float,
    exon: np.ndarray,
    lo: np.ndarray,
    hi: np.ndarray,
    junctions: tuple[np.ndarray, np.ndarray],
    spliced: np.ndarray,
    touching: np.ndarray,
) -> np.ndarray:
    """The chance that each object is captured, given what every one of them ``says`` for itself, in nats.

    The links follow the RNA: an exon's region with the boundary at each of its ends, and the two ends that a splice
    joins, which ``junctions`` names. An exon and its end are captured alike at the chance, ``touching``, that their
    fragments share a base. Beyond that linked objects are as often as this library's are, and else each by itself, at
    the ``share`` of places captured. The links within the exons come first and then the splices, the more RNA the
    earlier. One that would close a loop is left out, so that no word comes back to the object that spoke it."""
    cut = exon.size + np.arange(lo.size)
    ends = np.r_[lo[exon[lo]], cut[exon[hi]]], np.r_[cut[exon[lo]], hi[exon[hi]]]
    crossed = np.argsort(-spliced, kind="stable")[: np.count_nonzero(spliced > 0.0)]
    splices = np.asarray(junctions[0])[crossed], np.asarray(junctions[1])[crossed]
    touch = np.r_[touching[lo[exon[lo]]], touching[hi[exon[hi]]]]
    apart, across = _agreement(says, share, *ends, touch), _agreement(says, share, *splices)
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
    return chance_together(says, share, first, second, agree)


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
    n_threads: int = 1,
) -> CaptureReading:
    """Read every region's and boundary's capture efficiency from the library's own gDNA.

    ``count_*`` is each object's gDNA as calibration booked it, ``eff_*`` its gDNA opportunity, ``obs_*`` its unspliced
    fragments and ``error_*`` the standard error of its gDNA share's log. ``strands`` is every object's, regions then
    boundaries: its unspliced fragments on the genome's plus and minus columns and whether its annotation admits RNA on
    either strand (:func:`~.other_strand.other_strand_evidence`); then the library's RNA sense fraction and the standard
    deviation of one place's own about it. ``ref_id``, ``start`` and ``end`` place the regions, which tile their
    references, and ``gdna_fl_pmf`` is the gDNA fragment length law: together they say which objects' fragments can hold
    the same target base. ``boundary_conserved_share`` is each boundary's conserved crossing opportunity, its two sides
    summed: a boundary's count weighs at that share of its crossing opportunity, so a fragment several objects count is
    one fragment. ``rna_*`` are the library's RNA fragments that fit one place, each once: those a region holds whole,
    those that cross a boundary and those spliced at a junction, which joins the regions ``junctions`` names, its
    source's and its destination's. ``background`` is the uncaptured gDNA's law, as the intergenic regions were fitted;
    a genome with no intergenic sequence to read one from is read on its introns. ``n_threads`` is the thread budget (0:
    every core); it sets no bit.
    """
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
    strands = *(_axis(x, "strands", n_r + n_b) for x in columns), float(kappa)
    resolved = S > 0.0
    w = (
        np.concatenate([np.ones(n_r), np.clip(conserved / np.maximum(S_b, _TINY), 0.0, 1.0)])
        * resolved
    )
    error = np.where(k > 0.0, error, 0.0)
    coarse = coarse_type_array(sig)
    exon = coarse == int(RegionType.EXON)

    def flat(reason: str, rate=0.0, spread=0.0, captured=None, aside=0.0):
        return CaptureReading(
            efficiency_region=np.ones(n_r),
            efficiency_boundary=np.ones(n_b),
            resolved_region=resolved[:n_r],
            saturation=1.0,
            weight=0.0,
            rna_share=0.0,
            set_aside=aside,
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
    # what is uncaptured is read off each reference's intergenic regions or, where it has none, its other objects none
    # of whose fragments can hold a target base
    n_refs = int(rid.max()) + 1
    apart = resolved & (np.r_[coarse, np.full(n_b, -1)] == int(RegionType.INTERGENIC))
    off = resolved & (places.target_share(1.0)[0] <= 0.0)
    apart |= off & (np.bincount(of[apart], minlength=n_refs) == 0)[of]
    if not background.informative:
        background = background_law(k[apart], S[apart], background.departure)
    if not background.informative or not background.pooled_rate > 0.0:
        return flat("no gDNA where no probe reaches")
    rate, spread = math.exp(background.log_rate), 1.0 / background.size
    mean = reference_rates(k[apart], S[apart], of[apart], n_refs, background.size)[of] * S
    unread = np.unique(of[(k > 0.0) & (mean == 0.0)])
    if unread.size:
        logger.info(
            "calibration: %d reference sequences hold gDNA and nothing off the exons to read its uncaptured rate from: "
            "no capture is read on them",
            unread.size,
        )

    evidence = PlaceEvidence(places, k, mean, error, w, spread, background.departure)
    fit = _fit_places(places, evidence, k, mean, w)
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
    # how high an object is captured, and which way, rests on what the solve knows of the counts
    known, shape, scale = evidence.posterior(fit.x)
    exonic = np.concatenate([exon, exon[lo] | exon[hi]]) & (mean > 0.0)
    # the share of the RNA on an object that capture is seen to have added: a reading speaks for the library as far as
    # gDNA shows on the object at all, the chance that a count of the mean known there is not zero
    shows = -np.expm1(-evidence.known_count())
    at = np.flatnonzero(exonic)
    seen = np.zeros(k.size)
    seen[at] = 1.0 - 1.0 / _median_efficiency(known[:, at], shape[:, at], scale[:, at])
    seen *= shows
    # and as far as the strands do not put what shows down to the other strand's RNA
    beside = other_strand_evidence(*strands)
    vote = strand_vote(
        beside, other_strand_share(beside, np.where(exonic, known.sum(axis=0) * shows, 0.0))
    )
    cut = n_r + region_right_boundary(rid)
    source, target = cut[junctions[0]], cut[np.asarray(junctions[1]) - 1]
    better = np.where((seen * vote)[source] >= (seen * vote)[target], source, target)
    rna = (rna + np.bincount(better, spliced, minlength=k.size))[at]
    rna = np.where(np.isfinite(rna), np.maximum(rna, 0.0), 0.0)
    looks, rest = rna * seen[at], rna * (1.0 - seen[at])
    if not looks.any():
        return flat("no RNA lies where the gDNA shows capture", rate, spread, captured)
    added = looks * vote[at]
    aside = 1.0 - float(added.sum() / looks.sum())
    # no gene decides for all the others
    touch = exon[lo] & exon[hi]
    joined = np.r_[lo[touch], junctions[0]], np.r_[hi[touch], junctions[1]]
    graph = coo_matrix((np.ones(joined[0].size, dtype=bool), joined), shape=(n_r, n_r))
    gene = connected_components(graph, directed=False)[1]
    gene = np.concatenate([gene, np.where(exon[lo], gene[lo], gene[hi])])[at]
    shown = _heard(added, gene)
    if not shown > 0.0:
        return flat("one gene alone shows capture", rate, spread, captured, aside)
    rna_share = shown / (shown + _heard(rest, gene))
    weight = min(rna_share / (1.0 - rna_share), 1.0) if rna_share < 1.0 else 1.0
    held = np.bincount(gene, added)
    second, first = np.sort(held)[-2:]
    level_weight = np.where(gene == held.argmax(), second / first, 1.0) * added

    # whether an object is captured is asked of the count it is booked with
    booked = PlaceEvidence(
        places, k, mean, np.zeros_like(k), w, spread, background.departure
    ).posterior(fit.x)[0]
    efficiency = _median_efficiency(booked, shape, scale)
    level = _weighted_median(efficiency[at], level_weight) ** weight

    # on the exons it is asked of the neighbours too. An object whose own count shows capture is read by that count, and
    # one that only the others show by the gDNA its strands leave a captured place
    says, own_shape, own_rate = evidence.own_evidence(
        fit.x, *strand_columns(*strands), float(strand_scatter)
    )
    # a fragment that crosses several boundaries is heard once, as in the fit
    chance = _decided_together(
        w * says, captured.share, exon, lo, hi, (source, target), spliced, places.touching()
    )
    way = known / np.maximum(known.sum(axis=0), _TINY)
    only = at[efficiency[at] == 1.0]
    way[:, only], shape[1, only], scale[1, only] = [[0.0], [1.0]], own_shape[only], own_rate[only]
    efficiency[at] = _median_efficiency(way[:, at] * chance[at], shape[:, at], scale[:, at])
    efficiency = efficiency**weight
    return CaptureReading(
        efficiency_region=efficiency[:n_r],
        efficiency_boundary=efficiency[n_r:],
        resolved_region=resolved[:n_r],
        saturation=level,
        weight=weight,
        rna_share=rna_share,
        set_aside=aside,
        background_rate=rate,
        background_spread=spread,
        places=captured,
        reason="",
    )
