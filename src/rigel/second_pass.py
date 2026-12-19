"""rigel.second_pass — score the side buffer's held fragments, draw one hypothesis each, and drain them.

Pass 1 holds two kinds of fragment whole: one whose unsequenced gap has more than one surviving explanation, and a
multimapper more than one of whose placements admits a surviving (placement, hypothesis) pair. Three functions resolve
them::

    score_held_fragments  ->  choose_hypotheses  ->  drain
      the factors, apart       one draw per fragment   re-deposit the winner alone

The prior is pass 1's own tally: a hypothesis is a path, a path is a set of accumulator objects, and pass 1 counted the
molecules at each. So ``score(p, h) = pi(p, h) x e(p) x f(L_{p,h}) x s(p, h)``, where ``pi(p, h)`` is the pass-1 start
density per base along path ``(p, h)`` (implied junction traffic on a spliced gap path, bare placement abundance floored
at intergenic gDNA bulk on an unspliced path, shared-junction budgets and observed-junction caps enforced within each
placement, and uniform ``1 / |E_p|`` per surviving placement when all survivors read zero), and ``e(p)`` (the hit's
sequence at the EM's prices) applies on multi-placement records. Every input comes from pass 1, so the second pass runs
before calibration, and calibration runs once, on the complete tally. ``L`` comes from ``Accumulator.length_under``,
the C++ the deposit itself uses, so the tool has one definition of fragment length. ``drain`` is pure: it rebuilds the
accumulators from the payload, so a cached scan can be drained at any seed without re-reading the BAM.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from dataclasses import dataclass
from threading import Lock
from typing import TYPE_CHECKING

import numpy as np

from .calibration.effective_length import observable_contained_eff_length
from .calibration.signature import RegionType, coarse_type_array
from .native import PLACE_BOUNDARY, PLACE_REGION, PLACE_SJ
from .native import Accumulator as NativeAccumulator
from .native import HeldBank as NativeHeldBank
from .native import draw_categorical as _draw_categorical
from .scan_payload import (
    ADDITIVE_AXES,
    POOL_RNA_SPLICED,
    AccumulatorPayload,
    DrainQC,
    NativeDeferred,
)
from .scoring import sequence_log_penalties
from .types import Strand

if TYPE_CHECKING:
    from .calibration.region_arrays import RegionArrays


__all__ = [
    "HeldDrain",
    "HeldScores",
    "HypothesisTerms",
    "PlacementPath",
    "choose_hypotheses",
    "combine_factors",
    "drain",
    "drain_held",
    "score_held_fragments",
    "strand_terms",
]


@dataclass(frozen=True, slots=True)
class HypothesisTerms:
    """The factors of each hypothesis's score, kept apart so a change in the score can be traced to one of them.

    Every array is flat and aligned with ``payload.deferred.hypothesis_offsets``: one entry per hypothesis, in the
    bank's canonical order.
    """

    length: np.ndarray  # int64 — L under each hypothesis, from the C++
    density: np.ndarray  # float64 — rho, in fragments per base
    length_likelihood: np.ndarray  # float64 — f(L_h) under the pmf appropriate to the hypothesis
    strand: np.ndarray  # float64 — P(align_strand | hypothesis)
    #: float64 — A_p (:func:`placement_abundance`), carried per hypothesis; 1 on a one-placement record, where it
    #: would be a common factor and is not applied.
    placement_abundance: np.ndarray
    #: float64 — log e(p), the placement's hit sequence at the EM's prices, ``nm · m + clip · c``; 0 on a
    #: one-placement record.
    sequence: np.ndarray


@dataclass(frozen=True, slots=True)
class HeldScores:
    """Normalised scores over each held fragment's hypotheses, plus the terms that produced them."""

    score: np.ndarray  # float64, flat, sums to 1 within each record's run
    terms: HypothesisTerms
    #: Records with more than one candidate tied for the lead (:func:`combine_factors`).
    n_undecided: int


def _distinguishing_boundaries(
    region_bounds: np.ndarray, starts: np.ndarray, ends: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """The local interior-boundary range that separates ∅ from a path splicing ``[start, end)``, endpoints included.

    By the deposit rule (``tests/native/_accumulator_reference.py``) a boundary is crossed iff it lies strictly inside
    a contiguous segment. Only interior region bounds (indices ``1 .. len(region_bounds) - 2``) are boundaries between
    adjacent regions; the two contig endpoints ``0`` and ``len(region_bounds) - 1`` have no traffic slot. Over a
    fragment ``[s, e)``, ∅ crosses every interior boundary in ``(s, e)`` and the spliced path those in ``(s, start)``
    and ``(end, e)``, so the two differ at the interior region bounds ``start <= c <= end``.

    The interior endpoints must stay included: ``start < c < end`` drops the two guaranteed discriminators and returns
    an empty range whenever the intron spans one region, giving the unspliced path a ``rho`` of 0.
    """
    upper = max(int(region_bounds.shape[0]) - 1, 1)
    first = np.clip(np.searchsorted(region_bounds, starts, side="left"), 1, upper)
    last = np.clip(np.searchsorted(region_bounds, ends, side="right"), first, upper)
    return first, last


#: P(alignment orientation | gDNA): double-stranded DNA has no sense direction, so each orientation has probability
#: one half. A biological constant, not a tunable.
P_ORIENTATION_GIVEN_GDNA = 0.5


def _strand_terms(
    align: np.ndarray, implied_strand: np.ndarray, rna_sense_frac: float
) -> tuple[np.ndarray, np.ndarray]:
    """:func:`strand_terms` over arrays, element by element."""
    align = np.asarray(align, dtype=np.int64)
    implied = np.asarray(implied_strand, dtype=np.int64)
    named = (implied == int(Strand.POS)) | (implied == int(Strand.NEG))
    spliced = np.where(
        named,
        np.where(implied == align, rna_sense_frac, 1.0 - rna_sense_frac),
        P_ORIENTATION_GIVEN_GDNA,
    )
    return spliced, np.full(spliced.shape, P_ORIENTATION_GIVEN_GDNA)


def strand_terms(*, align: int, implied_strand: int, rna_sense_frac: float) -> tuple[float, float]:
    """``(spliced, genomic)``: the likelihood of the observed alignment orientation under each hypothesis.

    With ``t`` the strand a candidate implies, ``a`` the aligned strand and ``p = P(a == t | RNA) = rna_sense_frac``
    (≈ 0.01 on a dUTP library, ≈ 0.99 on an R1-sense one)::

        H_spliced   uses a junction, so the molecule is RNA on strand t:   L = p if a == t, else 1 - p
        H_genomic   crosses the gap contiguously; its gDNA component:     L = 0.5 either way

    The genomic hypothesis's unspliced-RNA part would give the same ``p`` / ``1 - p`` as the spliced candidate and
    cancel, so only its gDNA component discriminates. That term must stay orientation-independent: a fitted
    library-wide strand marginal would move it with the spliced term and cancel most of the discrimination. An
    ambiguous or absent implied strand names no orientation to compare against.
    """
    spliced, genomic = _strand_terms(np.array([align]), np.array([implied_strand]), rna_sense_frac)
    return float(spliced[0]), float(genomic[0])


def _whole(deferred):
    """The side buffer as arrays, for the functions that read it whole: a native bank copied out, arrays as they are.
    The pipeline reads it a slice at a time instead (:func:`drain_held`)."""
    return deferred.materialise() if isinstance(deferred, NativeDeferred) else deferred


def _expand(starts: np.ndarray, counts: np.ndarray) -> np.ndarray:
    """The flat indices ``starts[i] + k`` for ``0 ≤ k < counts[i]``, run after run."""
    counts = np.asarray(counts, dtype=np.int64)
    total = int(counts.sum())
    return np.repeat(
        np.asarray(starts, dtype=np.int64) - (np.cumsum(counts) - counts), counts
    ) + np.arange(total, dtype=np.int64)


def _segment_min(values: np.ndarray, offsets: np.ndarray, empty: float) -> np.ndarray:
    """The least of ``values[offsets[i]:offsets[i + 1]]`` per segment, *empty* where the segment is empty: a path's
    bottleneck."""
    out = np.full(offsets.shape[0] - 1, empty, dtype=np.float64)
    filled = offsets[1:] > offsets[:-1]
    if filled.any():
        out[filled] = np.minimum.reduceat(values, offsets[:-1][filled])
    return out


def _log_density(values: np.ndarray) -> np.ndarray:
    """Validate finite, non-negative start densities and return their natural logs."""
    d = np.asarray(values, dtype=np.float64)
    if not bool(np.all(np.isfinite(d) & (d >= 0.0))):
        raise ValueError("density must be finite and non-negative")
    with np.errstate(divide="ignore"):
        return np.log(d)


def _crossing_lower_bound(counts: np.ndarray, spliced_lengths: np.ndarray) -> np.ndarray:
    """Least sum of ``1 / (L - 1)`` possible for ``counts`` deposited spliced fragments.

    A length-1 molecule cannot cross a boundary. Selecting the longest available deposited spliced fragments first
    minimises their reciprocal-length sum, giving a conservative lower bound on the missing per-boundary reciprocal
    moment for certified spliced crossings across a retained mate gap.
    """
    counts = np.asarray(counts, dtype=np.int64)
    spliced_lengths = np.asarray(spliced_lengths, dtype=np.int64)
    lengths = np.flatnonzero(spliced_lengths)[::-1]
    lengths = lengths[lengths >= 2]
    frequency = spliced_lengths[lengths]
    cumulative = np.r_[0, np.cumsum(frequency)]
    if np.any(counts < 0) or np.any(counts > cumulative[-1]):
        raise ValueError("certified crossing count exceeds the deposited spliced length pool")
    moment = np.r_[0.0, np.cumsum(frequency / (lengths - 1))]
    return np.interp(counts, cumulative, moment)


@dataclass(frozen=True, slots=True)
class _SharedJunctions:
    """Unique ``(placement, junction, hypothesis)`` incidences sorted by ``(placement, junction, hypothesis)``,
    enforcing one traffic budget per shared implied junction within a placement."""

    incidences: np.ndarray  # int64[:, 3]
    traffic: np.ndarray  # float64[n_sj]

    @classmethod
    def from_edges(
        cls,
        owner: np.ndarray,
        sj: np.ndarray,
        hyp: np.ndarray,
        traffic: np.ndarray,
    ) -> "_SharedJunctions":
        if owner.size == 0:
            return cls(np.zeros((0, 3), dtype=np.int64), traffic)
        order = np.lexsort((hyp, sj, owner))
        p = owner[order]
        j = sj[order]
        h = hyp[order]
        keep = np.empty(order.size, dtype=bool)
        keep[0] = True
        keep[1:] = (p[1:] != p[:-1]) | (j[1:] != j[:-1]) | (h[1:] != h[:-1])
        return cls(np.column_stack((p[keep], j[keep], h[keep])), traffic)

    def limit(self, log_gap: np.ndarray, alive: np.ndarray) -> np.ndarray:
        """Scale down surviving paths within each placement whenever their combined claim exceeds a shared
        junction's measured traffic, applying the tightest incident constraint once per path."""
        if self.incidences.shape[0] == 0:
            return log_gap
        place, junction, path = self.incidences.T
        edges = np.r_[
            0,
            np.flatnonzero((place[1:] != place[:-1]) | (junction[1:] != junction[:-1])) + 1,
        ]
        total = np.logaddexp.reduceat(np.where(alive[path], log_gap[path], -np.inf), edges)
        log_budget = _log_density(self.traffic[junction[edges]])
        log_ratio = np.zeros(edges.size, dtype=np.float64)
        np.subtract(log_budget, total, out=log_ratio, where=np.isfinite(total))
        correction = np.zeros(log_gap.size, dtype=np.float64)
        np.minimum.at(correction, path, np.repeat(log_ratio, np.diff(np.r_[edges, path.size])))
        return log_gap + correction


def _combine_joint(
    record_offsets: np.ndarray,
    path_offsets: np.ndarray,
    *,
    density: np.ndarray,
    length_likelihood: np.ndarray,
    strand: np.ndarray,
    placement_abundance: np.ndarray,
    sequence: np.ndarray,
    observed_spliced: np.ndarray,
    implies: np.ndarray,
    shared_junctions: _SharedJunctions | None = None,
    measured_abundance: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Combine emission likelihoods and the unified joint whole-path prior over every record at once.

    ``record_offsets`` indexes placements per record; ``path_offsets`` indexes hypotheses per placement. Emissions
    (length, strand, sequence) run first in evidence order so impossible paths are excluded before shared-junction
    budgets, observed-junction caps, and zero-traffic fallbacks are evaluated. Returns ``(scores, undecided)``.
    """
    per_record = np.diff(record_offsets)
    per_place = np.diff(path_offsets)
    r_starts = path_offsets[record_offsets[:-1]]
    h_per_record = np.diff(path_offsets[record_offsets])
    p_starts = path_offsets[:-1]
    n = int(path_offsets[-1])
    if n == 0:
        return np.zeros(0, dtype=np.float64), np.zeros(per_record.shape[0], dtype=bool)
    multi = np.repeat(np.repeat(per_record > 1, per_record), per_place)

    bare = _log_density(placement_abundance)
    gap = _log_density(density)
    with np.errstate(divide="ignore"):
        emissions = (
            np.log(np.asarray(length_likelihood, dtype=np.float64)),
            np.log(np.asarray(strand, dtype=np.float64)),
            np.asarray(sequence, dtype=np.float64),
        )
    alive = np.ones(n, dtype=bool)
    total = np.zeros(n, dtype=np.float64)
    for factor in emissions:
        finite = np.isfinite(factor)
        applies = np.repeat(np.logical_or.reduceat(alive & finite, r_starts), h_per_record)
        total += np.where(applies & finite, factor, 0.0)
        alive &= finite | ~applies

    if shared_junctions is not None:
        gap = shared_junctions.limit(gap, alive)

    has_implied = np.logical_or.reduceat(implies, p_starts)
    capped = multi & np.repeat(observed_spliced & has_implied, per_place)
    prior = np.where(multi & ~implies & ~capped, bare, gap)
    if capped.any():
        # Work in logs so extreme finite densities cannot overflow a sum or underflow a cap ratio.
        log_sum = np.logaddexp.reduceat(np.where(alive, gap, -np.inf), p_starts)
        adjustment = np.zeros(per_place.size, dtype=np.float64)
        np.subtract(bare[p_starts], log_sum, out=adjustment, where=np.isfinite(log_sum))
        prior = np.where(capped, gap + np.repeat(np.minimum(adjustment, 0.0), per_place), prior)

    def supported(log_prior: np.ndarray) -> np.ndarray:
        any_live = np.logical_or.reduceat(alive & np.isfinite(log_prior), r_starts)
        return np.repeat(any_live, h_per_record)

    if measured_abundance is not None:
        genomic = multi & ~np.repeat(observed_spliced, per_place) & ~implies
        measured = ~genomic | np.repeat(measured_abundance, per_place)
        only_floor = ~supported(np.where(measured, prior, -np.inf))
        # An imputed gDNA background alone cannot extinguish a measured downstream splice whose upstream observed
        # junction had zero unique traffic; keep the measured gap beside the genomic floor.
        prior = np.where(only_floor & capped & ~np.isfinite(bare), gap, prior)

    prior = np.where(supported(prior), prior, gap)
    n_live = np.add.reduceat(alive.astype(np.int64), p_starts)
    uniform = -np.repeat(np.log(np.maximum(n_live, 1)), per_place)
    # On a single-placement record a uniform constant cancels; skip it to keep all-zero arithmetic unchanged.
    prior = np.where(supported(prior), prior, np.where(multi, uniform, 0.0))

    total = np.where(alive, total + prior, -np.inf)
    lead = np.maximum.reduceat(total, r_starts)
    weights = np.exp(total - np.repeat(lead, h_per_record))
    scores = weights / np.repeat(np.add.reduceat(weights, r_starts), h_per_record)
    tied = scores == np.repeat(np.maximum.reduceat(scores, r_starts), h_per_record)
    return scores, np.add.reduceat(tied.astype(np.int64), r_starts) > 1


def combine_factors(
    density: np.ndarray,
    length_likelihood: np.ndarray,
    strand: np.ndarray,
    placement_abundance: np.ndarray | None = None,
    sequence: np.ndarray | None = None,
    placement_offsets: np.ndarray | None = None,
    *,
    implies: np.ndarray | None = None,
    observed_spliced: np.ndarray | None = None,
    measured_abundance: np.ndarray | None = None,
) -> tuple[np.ndarray, bool]:
    """Combine one fragment's factors into a normalised posterior over its candidates.

    Returns ``(scores, undecided)``: the scores sum to 1, and ``undecided`` is true when more than one candidate ties
    for the lead::

        score(p, h)  =  pi(p, h)  x  e(p)  x  f(L_{p,h})  x  s(p, h),   normalised over the record

    ``pi(p, h)`` is the unified whole-path start density per base: on a single-placement record (or a multi-placement
    record when ``placement_abundance`` is omitted) it reads ``density`` directly; on a multi-placement record with
    ``placement_abundance``, unspliced paths (``~implies``) read ``placement_abundance``, implied-intron paths
    (``implies``) read ``density``, and placements carrying both an observed annotated junction (``observed_spliced``)
    and implied gap hypotheses cap their surviving gap paths collectively at ``placement_abundance`` without losing
    within-placement ratios. When ``placement_abundance`` is supplied without ``implies``, every path is treated as
    unspliced (``implies = False``) so ``density`` is ignored. When every surviving candidate reads zero traffic, each
    surviving placement receives equal prior weight split uniformly over its surviving paths (``1 / |E_p|``).

    Emissions are applied in order (length pmf, strand fraction, sequence price) before the path prior, each skipped
    when zero for every surviving candidate so a weaker factor never vetoes what a stronger one left standing. The
    product is formed in logs with the maximum subtracted, so it cannot underflow. Single-record test helper over
    :func:`_combine_joint`; unlike :func:`score_held_fragments`, it does not construct or apply multi-path shared
    junction budgets (:class:`_SharedJunctions`).
    """
    n = int(np.asarray(density).shape[0])
    if n == 0:
        return np.zeros(0, dtype=np.float64), False
    if placement_offsets is None:
        p_offsets = np.array([0, n], dtype=np.int64)
    else:
        p_offsets = np.asarray(placement_offsets, dtype=np.int64)
        if (
            p_offsets.ndim != 1
            or p_offsets.shape[0] < 2
            or int(p_offsets[0]) != 0
            or int(p_offsets[-1]) != n
            or bool(np.any(np.diff(p_offsets) <= 0))
        ):
            raise ValueError(
                f"placement_offsets must be strictly increasing from 0 to {n}; got {p_offsets.tolist()}"
            )
    n_placements = int(p_offsets.shape[0]) - 1
    if implies is None:
        implies_arr = np.full(n, placement_abundance is None, dtype=bool)
    else:
        implies_arr = np.asarray(implies, dtype=bool)
        if implies_arr.shape != (n,):
            raise ValueError(f"implies must have shape ({n},); got {implies_arr.shape}")
    if observed_spliced is None:
        obs_arr = np.zeros(n_placements, dtype=bool)
    else:
        obs_arr = np.asarray(observed_spliced, dtype=bool)
        if obs_arr.shape != (n_placements,):
            raise ValueError(
                f"observed_spliced must have shape ({n_placements},); got {obs_arr.shape}"
            )
    if measured_abundance is not None:
        measured_arr: np.ndarray | None = np.asarray(measured_abundance, dtype=bool)
        if measured_arr.shape != (n_placements,):
            raise ValueError(
                f"measured_abundance must have shape ({n_placements},); got {measured_arr.shape}"
            )
    else:
        measured_arr = None
    bare = (
        np.ones(n, dtype=np.float64)
        if placement_abundance is None
        else np.asarray(placement_abundance, dtype=np.float64)
    )
    seq = (
        np.zeros(n, dtype=np.float64)
        if sequence is None
        else np.asarray(sequence, dtype=np.float64)
    )
    scores, undecided = _combine_joint(
        np.array([0, n_placements], dtype=np.int64),
        p_offsets,
        density=density,
        length_likelihood=length_likelihood,
        strand=strand,
        placement_abundance=bare,
        sequence=seq,
        observed_spliced=obs_arr,
        implies=implies_arr,
        measured_abundance=measured_arr,
    )
    return scores, bool(undecided[0])


def _reference_batches(refs: np.ndarray):
    """Group flat indices by reference, retaining the deposit order within each.

    Scan the references once after sorting. A mask per reference would reread
    every placement on every contig, including the rarest decoys.
    """
    order = np.argsort(refs, kind="stable")
    keys = refs[order]
    first = 0
    for stop in np.flatnonzero(keys[1:] != keys[:-1]) + 1:
        yield int(keys[first]), order[first:stop]
        first = int(stop)
    if first < len(keys):
        yield int(keys[first]), order[first:]


def resolve_intron_lookups(
    payload, accumulators, deferred=None
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Answer, one reference at a time, the two questions the scoring loop asks of each hypothesis intron.

    Which annotated junction it is, if any (the kernel's own ``Accumulator.sj_edge_ids``), and the local boundary
    range that separates the genomic path from a path splicing it (:func:`_distinguishing_boundaries`). Batched per
    reference rather than per intron, which on a deep library is millions of numpy calls.

    Returns three arrays over the flat hypothesis-intron axis (``hypothesis_intron_offsets`` indexes it): the
    payload's sj id or -1, and the range's two ends, local to the reference. ``deferred`` is the slice of the bank
    asked about, the whole bank by default.
    """
    d = _whole(payload.deferred) if deferred is None else deferred
    n_intron = int(d.hypothesis_introns.shape[0]) // 2
    sj_of = np.full(n_intron, -1, dtype=np.int64)
    first_of = np.zeros(n_intron, dtype=np.int64)
    last_of = np.zeros(n_intron, dtype=np.int64)
    if n_intron == 0:
        return sj_of, first_of, last_of

    starts = np.ascontiguousarray(d.hypothesis_introns[0::2], dtype=np.int64)
    ends = np.ascontiguousarray(d.hypothesis_introns[1::2], dtype=np.int64)
    # the hypothesis each intron belongs to, and the placement each hypothesis belongs to
    hyp_of = np.repeat(
        np.arange(d.n_hypotheses, dtype=np.int64), np.diff(d.hypothesis_intron_offsets)
    )
    placement_of = np.repeat(
        np.arange(d.n_placements, dtype=np.int64), np.diff(d.hypothesis_offsets)
    )[hyp_of]
    # the motif the lookup filters on: the observed one when the aligner wrote it, else the implied strand
    observed = np.asarray(d.sj_strand, dtype=np.int64)[placement_of]
    implied = np.asarray(d.hypothesis_sj_strand, dtype=np.int64)[hyp_of]
    motif = np.where(observed != int(Strand.NONE), observed, implied).astype(np.int32)

    refs = np.asarray(d.ref, dtype=np.int64)[placement_of]
    bounds = np.asarray(payload.region_bounds, dtype=np.int64)
    for ref, here in _reference_batches(refs):
        lo = int(payload.ref_region_bound_offsets[ref])
        hi = int(payload.ref_region_bound_offsets[ref + 1])
        s_here, e_here = starts[here], ends[here]
        first_of[here], last_of[here] = _distinguishing_boundaries(bounds[lo:hi], s_here, e_here)
        # the accumulator answers in ref-local slots, whose base `_Accumulators` checked against `ref_sj_offsets`
        local = np.asarray(
            accumulators[ref].sj_edge_ids(
                starts=s_here, ends=e_here, sj_strand=np.ascontiguousarray(motif[here])
            ),
            dtype=np.int64,
        )
        base = int(payload.ref_sj_offsets[ref])
        sj_of[here] = np.where(local < 0, -1, local + base)
    return sj_of, first_of, last_of


class _Accumulators:
    """A lazy ``ref -> Accumulator`` map built from the payload's own region-bound axis, junctions installed.

    This lets the second pass score and drain a cached scan without re-reading the BAM. ``region_types`` comes from
    the index: the payload carries the region bounds but not their typing, and the typing assigns a deposit to a
    length pool.

    ``set_sj`` must always be called. Without a junction table every observed intron reads as unannotated, the
    junction banks stay zero, and the tally still looks well-formed.

    :attr:`built` holds the references actually built, which is the drain delta's support, so :func:`_gather_delta`
    iterates it instead of every reference.
    """

    def __init__(self, payload: AccumulatorPayload, region_types: np.ndarray, sj) -> None:
        self._payload = payload
        self._region_types = region_types
        self._sj = sj
        self.built: dict[int, NativeAccumulator] = {}
        self._lock = Lock()

    def __getitem__(self, ref: int) -> NativeAccumulator:
        # Scoring tasks share the immutable lookup tables. Build each
        # reference at most once, even for simultaneous first use.
        with self._lock:
            if ref not in self.built:
                self.built[ref] = self._make(ref)
            return self.built[ref]

    def _make(self, ref: int) -> NativeAccumulator:
        payload, sj = self._payload, self._sj
        region_bound_lo = int(payload.ref_region_bound_offsets[ref])
        region_bound_hi = int(payload.ref_region_bound_offsets[ref + 1])
        region_lo = int(payload.ref_region_offsets[ref])
        n_regions = max(region_bound_hi - region_bound_lo - 1, 0)
        accumulator = NativeAccumulator(
            region_bounds=np.ascontiguousarray(
                payload.region_bounds[region_bound_lo:region_bound_hi], dtype=np.int64
            ),
            region_types=np.ascontiguousarray(
                self._region_types[region_lo : region_lo + n_regions], dtype=np.uint8
            ),
            max_length=payload.max_length,
            ref=ref,
        )
        # The junction CSR sliced to this reference. A junction id is its rank, so the slot base must equal the
        # payload's `ref_sj_offsets[ref]`; a mismatch would write one reference's traffic onto another's slots.
        empty = region_bound_hi <= region_bound_lo
        slot_lo = 0 if empty else int(sj.offsets[region_bound_lo])
        slot_hi = 0 if empty else int(sj.offsets[region_bound_hi])
        if slot_lo != int(payload.ref_sj_offsets[ref]):
            raise ValueError(
                f"reference {ref}'s sj start at slot {slot_lo} in the index but the payload's "
                f"ref_sj_offsets says {int(payload.ref_sj_offsets[ref])}; a sj id IS its rank, so "
                f"the two axes must agree."
            )
        accumulator.set_sj(
            offsets=np.zeros(1, np.int32)
            if empty
            else np.ascontiguousarray(
                sj.offsets[region_bound_lo : region_bound_hi + 1] - slot_lo, dtype=np.int32
            ),
            boundary_right=np.ascontiguousarray(
                sj.boundary_right[slot_lo:slot_hi] - region_bound_lo, dtype=np.int32
            ),
            sj_strand=np.ascontiguousarray(sj.strand[slot_lo:slot_hi], dtype=np.int8),
        )
        return accumulator


@dataclass(frozen=True, slots=True)
class PlacementPath:
    """The accumulator objects a placement's observed path deposits on, as flat ids on the payload's axes, read by
    the deposit's own rule (``Accumulator.placement_masses``): the annotated junctions its observed introns resolve
    to (``sj``), the contiguous boundaries it crosses (``boundaries``), and the one region that contains it
    (``regions``, empty unless the path neither crosses nor splices)."""

    sj: np.ndarray
    boundaries: np.ndarray
    regions: np.ndarray

    @property
    def spliced(self) -> bool:
        """The deposit books the placement spliced: certified RNA under every one of its paths."""
        return bool(self.sj.size)


@dataclass(frozen=True, slots=True)
class _Paths:
    """Every held placement's :class:`PlacementPath` at once: per placement, its junctions' count, their
    ``sj_inv_length_sum`` bottleneck and the strands of the transcripts holding them (OR-ed); its boundaries' count
    and their ``boundary_unspliced_inv_length_sum`` bottleneck; and its containing region (-1 for none)."""

    n_sj: np.ndarray
    sj_traffic: np.ndarray
    sj_strand: np.ndarray
    n_boundaries: np.ndarray
    boundary_traffic: np.ndarray
    region: np.ndarray

    @classmethod
    def from_objects(
        cls,
        payload: AccumulatorPayload,
        offsets: np.ndarray,
        kinds: np.ndarray,
        ids: np.ndarray,
        junction_strands: np.ndarray | None = None,
    ) -> "_Paths":
        """From the placements' objects, CSR over placements by ``offsets``: each object's kind
        (``rigel.native.PLACE_*``) and flat id, the objects of one kind of a placement contiguous. Without
        ``junction_strands`` no strand is read (every ``sj_strand`` 0)."""
        n = offsets.shape[0] - 1
        owner = np.repeat(np.arange(n, dtype=np.int64), np.diff(offsets))

        def of_kind(kind):
            mine = kinds == kind
            count = np.bincount(owner[mine], minlength=n).astype(np.int64)
            return ids[mine], np.r_[0, np.cumsum(count)], count

        sj, sj_offsets, n_sj = of_kind(PLACE_SJ)
        boundaries, boundary_offsets, n_boundaries = of_kind(PLACE_BOUNDARY)
        regions, _region_offsets, n_regions = of_kind(PLACE_REGION)
        if int(n_regions.max(initial=0)) > 1:
            raise ValueError("a placement's path is contained in at most one region")
        sj_strand = np.zeros(n, dtype=np.int64)
        has_sj = n_sj > 0
        if junction_strands is not None and has_sj.any():
            sj_strand[has_sj] = np.bitwise_or.reduceat(
                junction_strands[sj], sj_offsets[:-1][has_sj]
            )
        region = np.full(n, -1, dtype=np.int64)
        region[n_regions > 0] = regions
        return cls(
            n_sj=n_sj,
            sj_traffic=_segment_min(
                np.asarray(payload.sj_inv_length_sum, dtype=np.float64)[sj], sj_offsets, 0.0
            ),
            sj_strand=sj_strand,
            n_boundaries=n_boundaries,
            boundary_traffic=_segment_min(
                np.asarray(payload.boundary_unspliced_inv_length_sum, dtype=np.float64)[boundaries],
                boundary_offsets,
                0.0,
            ),
            region=region,
        )

    @property
    def spliced(self) -> np.ndarray:
        return self.n_sj > 0


def pass_one_bulk(
    payload: AccumulatorPayload, region_types: np.ndarray, region_support: np.ndarray
) -> float:
    """gDNA's bulk density on pass one: unique contained fragments per observable start over the intergenic regions,
    the unit :func:`placement_abundance` reads a contained placement in. 0 when there is no intergenic support."""
    intergenic = region_types == RegionType.INTERGENIC
    support = float(region_support[intergenic].sum())
    if support <= 0.0:
        return 0.0
    counts = np.asarray(payload.region_contained_count, dtype=np.float64)[intergenic]
    return float(counts.sum()) / support


def _abundances(
    payload: AccumulatorPayload, paths: _Paths, region_support: np.ndarray, bulk: float
) -> np.ndarray:
    """:func:`placement_abundance` for every placement of *paths*."""
    region = paths.region
    contained = region >= 0
    traffic = np.zeros(region.shape[0], dtype=np.float64)
    if contained.any():
        count = np.asarray(payload.region_contained_count, dtype=np.float64)[region[contained]].sum(
            axis=1
        )
        opportunity = np.asarray(region_support, dtype=np.float64)[region[contained]]
        with np.errstate(divide="ignore", invalid="ignore"):
            traffic[contained] = np.where(opportunity > 0.0, count / opportunity, 0.0)
    crossing = paths.n_boundaries > 0
    traffic[crossing] = paths.boundary_traffic[crossing]
    # gDNA's floor, where gDNA can be: the larger of the two, the traffic on a tie
    floored = np.where(bulk > traffic, bulk, traffic)
    return np.where(paths.spliced, paths.sj_traffic, floored)


def placement_abundance(
    payload: AccumulatorPayload,
    path: PlacementPath,
    region_support: np.ndarray,
    bulk: float,
) -> float:
    """``A_p``: the pass-one unique traffic at the objects the placement's own path deposits on, held at least at
    gDNA's *bulk* wherever gDNA can be. By the deposit rule the path (:class:`PlacementPath`) deposits on:

    * the annotated junctions it uses: the bottleneck of their ``sj_inv_length_sum``;
    * else the contiguous boundaries it crosses: the bottleneck of their ``boundary_unspliced_inv_length_sum``;
    * else the one region that contains it: its ``region_contained_count`` per observable start. *region_support* is
      each region's contained support over its observable pieces under the unconditional anchor
      (``effective_length.observable_contained_eff_length``), since no fragment is observed on a masked base;
    * else nothing (an unannotated intron swallowed every boundary between two regions), which reads 0.

    Every form is a start density per base, so one bound serves all three.

    gDNA's floor: pass one counts only what it deposited, so a copy whose every fragment multimaps reads no traffic
    however much gDNA it holds. gDNA is one template at a uniform rate and capture only enriches, so a placement not
    booked spliced reads ``max(A_p, bulk)``: a max, because ``A_p`` already holds gDNA's share where pass one saw it.
    """
    kinds = np.concatenate(
        [
            np.full(path.sj.shape[0], PLACE_SJ, dtype=np.int8),
            np.full(path.boundaries.shape[0], PLACE_BOUNDARY, dtype=np.int8),
            np.full(path.regions.shape[0], PLACE_REGION, dtype=np.int8),
        ]
    )
    ids = np.concatenate([path.sj, path.boundaries, path.regions]).astype(np.int64)
    paths = _Paths.from_objects(payload, np.array([0, ids.shape[0]]), kinds, ids)
    return float(_abundances(payload, paths, region_support, bulk)[0])


def _held_bank(deferred) -> NativeHeldBank:
    """The held bank as the accumulator's batch reads take it, over the bank's own arrays."""
    return NativeHeldBank(
        start=deferred.start,
        end=deferred.end,
        align_strand=deferred.align_strand,
        sj_strand=deferred.sj_strand,
        observed_intron_offsets=deferred.observed_intron_offsets,
        observed_introns=deferred.observed_introns,
        hypothesis_offsets=deferred.hypothesis_offsets,
        hypothesis_sj_strand=deferred.hypothesis_sj_strand,
        hypothesis_intron_offsets=deferred.hypothesis_intron_offsets,
        hypothesis_introns=deferred.hypothesis_introns,
    )


@dataclass(frozen=True, slots=True)
class _HeldScorer:
    """What scoring the held fragments reads beyond the fragments themselves: the length laws, the strand fraction,
    the pass-one tallies' derived terms and the per-reference accumulators. Built once per payload; :meth:`score`
    scores one slice of the bank, and every record's score reads only pass one and the record itself, so the bank
    scores the same whole or a slice at a time."""

    payload: AccumulatorPayload
    rna_pmf: np.ndarray
    global_pmf: np.ndarray
    max_size: int
    rna_sense_frac: float
    #: A_p's divisor per region: the unconditional anchor over the region's observable pieces
    region_support: np.ndarray
    bulk: float
    #: the EM's sequence prices at the library's mismatch rate
    mismatch_price: float
    clip_price: float
    junction_strands: np.ndarray
    accumulators: _Accumulators

    @classmethod
    def build(
        cls, payload: AccumulatorPayload, fl_models, rna_sense_frac: float, regions, sj
    ) -> "_HeldScorer":
        n_regions = int(np.asarray(payload.region_contained_count).shape[0])
        if regions.n_regions != n_regions:
            raise ValueError(
                f"score_held_fragments: the frame has {regions.n_regions:,} regions and the payload {n_regions:,} — "
                "they address different partitions. Pass RegionArrays.from_index of the index the scan used."
            )
        region_types = coarse_type_array(regions.signature)
        region_support = observable_contained_eff_length(regions, fl_models.global_pmf)
        mismatch_price, clip_price = sequence_log_penalties(payload.mismatch_rate)
        return cls(
            payload=payload,
            rna_pmf=fl_models.rna_pmf,
            global_pmf=fl_models.global_pmf,
            max_size=int(fl_models.max_size),
            rna_sense_frac=rna_sense_frac,
            region_support=region_support,
            bulk=pass_one_bulk(payload, region_types, region_support),
            mismatch_price=mismatch_price,
            clip_price=clip_price,
            junction_strands=np.asarray(sj.strand, dtype=np.int64),
            accumulators=_Accumulators(payload, region_types, sj),
        )

    def score(self, d) -> HeldScores:
        """Every hypothesis of the bank slice ``d`` scored, combined over each record's whole run, every placement's
        hypotheses at once."""
        terms, observed_spliced, implies, shared_junctions, measured_abundance = self._score_inputs(
            d
        )
        score, undecided = _combine_joint(
            d.placement_offsets,
            d.hypothesis_offsets,
            density=terms.density,
            length_likelihood=terms.length_likelihood,
            strand=terms.strand,
            placement_abundance=terms.placement_abundance,
            sequence=terms.sequence,
            observed_spliced=observed_spliced,
            implies=implies,
            shared_junctions=shared_junctions,
            measured_abundance=measured_abundance,
        )
        return HeldScores(score=score, terms=terms, n_undecided=int(undecided.sum()))

    def reads(self, d) -> tuple[np.ndarray, _Paths]:
        """Every hypothesis's ``L`` (``Accumulator.length_under``) and every placement's :class:`PlacementPath`
        (``Accumulator.placement_masses``), the deposit's own reads, one batch per reference."""
        payload = self.payload
        bank = _held_bank(d)
        length = np.zeros(d.n_hypotheses, dtype=np.int64)
        n_objects = np.zeros(d.n_placements, dtype=np.int64)
        batches = []
        sizes = np.diff(d.hypothesis_offsets)
        for ref, placements in _reference_batches(d.ref):
            lengths, offsets, kinds, ids = self.accumulators[ref].held_reads(placements, bank)
            length[_expand(d.hypothesis_offsets[placements], sizes[placements])] = lengths
            n_objects[placements] = np.diff(offsets)
            kinds = np.asarray(kinds)
            base = np.select(
                [kinds == PLACE_SJ, kinds == PLACE_BOUNDARY],
                [int(payload.ref_sj_offsets[ref]), int(payload.ref_boundary_offsets[ref])],
                int(payload.ref_region_offsets[ref]),
            )
            batches.append((placements, kinds, np.asarray(ids, dtype=np.int64) + base))
        offsets = np.r_[0, np.cumsum(n_objects)]
        kinds = np.empty(int(offsets[-1]), dtype=np.int8)
        ids = np.empty(int(offsets[-1]), dtype=np.int64)
        for placements, batch_kinds, batch_ids in batches:
            at = _expand(offsets[placements], n_objects[placements])
            kinds[at], ids[at] = batch_kinds, batch_ids
        return length, _Paths.from_objects(payload, offsets, kinds, ids, self.junction_strands)

    def _score_inputs(
        self, d
    ) -> tuple[
        HypothesisTerms,
        np.ndarray,
        np.ndarray,
        _SharedJunctions | None,
        np.ndarray | None,
    ]:
        """Compute every hypothesis's terms together with the placement-level splice and shared-junction metadata
        needed by :func:`_combine_joint`, reading the intron lookups once per slice."""
        payload = self.payload
        length, paths = self.reads(d)
        per_placement = np.diff(d.hypothesis_offsets)
        placement = np.repeat(np.arange(d.n_placements, dtype=np.int64), per_placement)
        intron_offsets = np.asarray(d.hypothesis_intron_offsets, dtype=np.int64)
        implies = np.diff(intron_offsets) > 0
        spliced = paths.spliced[placement]
        # the length pmf: RNA's where the path is certified spliced, the unconditional anchor's otherwise
        inside = (length >= 0) & (length <= self.max_size)
        at = np.where(inside, length, 0)
        length_likelihood = np.where(
            inside,
            np.where(implies | spliced, self.rna_pmf[at], self.global_pmf[at]),
            0.0,
        )
        # the strand: the observed motif's, else the junctions' the path uses, else the hypothesis's own
        motif = d.sj_strand[placement]
        observed = motif != int(Strand.NONE)
        reading = np.where(
            observed, motif, np.where(spliced, paths.sj_strand[placement], d.hypothesis_sj_strand)
        )
        spliced_term, genomic_term = _strand_terms(
            d.align_strand[placement], reading, self.rna_sense_frac
        )
        strand = np.where(observed | spliced | implies, spliced_term, genomic_term)
        # the placement's own terms, on a multi-placement record
        per_record = np.diff(d.placement_offsets)
        multi = np.repeat(per_record > 1, per_record)
        has_multi = bool(multi.any())
        nm, clip = d.nm.astype(np.float64), d.clip.astype(np.float64)
        with np.errstate(invalid="ignore"):  # a price of -inf at no edit is never read
            sequence = np.where(d.nm != 0, nm * self.mismatch_price, 0.0) + np.where(
                d.clip != 0, clip * self.clip_price, 0.0
            )
        density, shared_junctions = self._gap_evidence(
            d,
            implies,
            placement,
            intron_offsets,
            multi_placement=multi if has_multi else None,
            observed_spliced=paths.spliced if has_multi else None,
        )
        raw_bare = _abundances(payload, paths, self.region_support, 0.0)
        abundance = np.where(
            paths.spliced, raw_bare, np.where(self.bulk > raw_bare, self.bulk, raw_bare)
        )
        measured_abundance: np.ndarray | None = raw_bare > 0.0 if has_multi else None
        placement_abundance = np.where(multi, abundance, 1.0)[placement]
        terms = HypothesisTerms(
            length=length,
            density=density,
            length_likelihood=length_likelihood,
            strand=strand,
            placement_abundance=placement_abundance,
            sequence=np.where(multi, sequence, 0.0)[placement],
        )
        return terms, paths.spliced, implies, shared_junctions, measured_abundance

    def _gap_evidence(
        self,
        d,
        implies: np.ndarray,
        placement: np.ndarray,
        offsets: np.ndarray,
        *,
        multi_placement: np.ndarray | None = None,
        observed_spliced: np.ndarray | None = None,
    ) -> tuple[np.ndarray, _SharedJunctions | None]:
        """Gap-level pass-1 traffic per hypothesis and shared implied-junction incidences for multi-placement
        records."""
        payload = self.payload
        sj_of, first_of, last_of = resolve_intron_lookups(payload, self.accumulators, d)
        sj_traffic = np.asarray(payload.sj_inv_length_sum, dtype=np.float64)
        annotated = sj_of >= 0
        junction = np.zeros(sj_of.shape[0], dtype=np.float64)
        junction[annotated] = sj_traffic[sj_of[annotated]]
        spliced = _segment_min(junction, offsets, 0.0)

        shared_junctions: _SharedJunctions | None = None
        num_implied: np.ndarray | None = None
        if multi_placement is not None and d.n_hypotheses > 0:
            num_implied = np.add.reduceat(implies.astype(np.int64), d.hypothesis_offsets[:-1])
            hyp = np.repeat(np.arange(d.n_hypotheses, dtype=np.int64), np.diff(offsets))
            owner = placement[hyp]
            could_share = annotated & multi_placement[owner] & (num_implied[owner] > 1)
            if could_share.any():
                shared_junctions = _SharedJunctions.from_edges(
                    owner[could_share], sj_of[could_share], hyp[could_share], sj_traffic
                )

        # ∅: every interior boundary in each implied intron's distinguishing range, over the placement's run
        run = offsets[d.hypothesis_offsets]
        n_boundaries = np.maximum(last_of - first_of, 0)
        boundary = _expand(first_of, n_boundaries)
        intron = np.repeat(np.arange(n_boundaries.shape[0], dtype=np.int64), n_boundaries)
        intron_placement = np.repeat(np.arange(d.n_placements, dtype=np.int64), np.diff(run))
        boundary_owner = intron_placement[intron]
        base = np.asarray(payload.ref_boundary_offsets, dtype=np.int64)[d.ref]
        boundary_ids = base[boundary_owner] + boundary - 1
        crossing = np.asarray(payload.boundary_unspliced_inv_length_sum, dtype=np.float64)[
            boundary_ids
        ].copy()
        if (
            multi_placement is not None
            and observed_spliced is not None
            and num_implied is not None
            and boundary_ids.size > 0
        ):
            per_placement = np.diff(d.hypothesis_offsets)
            retained_place = multi_placement & observed_spliced & (num_implied < per_placement)
            retained = retained_place[boundary_owner]
            if retained.any():
                ids = boundary_ids[retained]
                counts = np.asarray(payload.boundary_spliced_count, dtype=np.int64)[ids].sum(axis=1)
                crossing[retained] += _crossing_lower_bound(
                    counts, payload.pool_lengths[POOL_RNA_SPLICED]
                )
        counts_per_place = np.bincount(boundary_owner, minlength=d.n_placements)
        by_placement = np.r_[0, np.cumsum(counts_per_place)]
        genomic = _segment_min(crossing, by_placement, 0.0)
        return np.where(implies, spliced, genomic[placement]), shared_junctions

    def _density(
        self, d, implies: np.ndarray, placement: np.ndarray, offsets: np.ndarray
    ) -> np.ndarray:
        """``rho``: a spliced path's evidence is its junctions' ``sj_inv_length_sum``, deposited by the same rule as a
        contiguous boundary's, so it is on ∅'s scale; the genomic path's is the unspliced crossing density where the
        others jump. ∅ is scored only over the union of the competing implied introns, the stretch it claims
        contiguous and every spliced path jumps, so it is not penalised for touching more objects than they do; that
        union is the placement's contiguous run of the flat hypothesis-intron axis. Each is the bottleneck of its
        objects, 0 where it has none."""
        return self._gap_evidence(d, implies, placement, offsets)[0]


def score_held_fragments(
    payload: AccumulatorPayload,
    *,
    fl_models,
    rna_sense_frac: float,
    regions: "RegionArrays",
    sj,
) -> HeldScores:
    """Score every held fragment's hypotheses. Pure: reads pass-1 state, writes nothing.

    Parameters
    ----------
    payload
        Pass 1's tally and its side buffer, scored whole (:func:`drain_held` scores it a slice at a time).
    fl_models
        ``pipeline.library_fl_models(payload, index, regions)``. ``rna_pmf`` scores a spliced hypothesis
        (certified RNA); ``global_pmf``, the unconditional anchor, scores the genomic one, whose component is unknown.
    rna_sense_frac
        ``P(align_strand == transcript strand | RNA)``, from ``StrandModels.exonic_spliced``. Near 0 on a dUTP
        library; used as the probability of agreement, never inverted.
    regions, sj
        From the index, since neither is on the payload: ``RegionArrays.from_index`` (the scanner's partition with
        the unobservable mask, giving region types and observable support) and ``build_sj_arrays``.
    """
    scorer = _HeldScorer.build(payload, fl_models, rna_sense_frac, regions, sj)
    return scorer.score(_whole(payload.deferred))


def _draw(score: np.ndarray, runs: np.ndarray, draws: np.ndarray) -> np.ndarray:
    """One pick per record from its run of ``score`` at the uniform ``draws`` in ``[0, 1)``.

    Each record accumulates its own prefix from 0 in canonical order so float64 precision does not degrade with record
    index and sliced draws match whole-bank draws without carrying a running sum across slices. Any draw that meets or
    overshoots the run's total (rounding at the upper endpoint, or an undersummed caller input) lands on the run's last
    strictly positive candidate.
    """
    return _draw_categorical(
        np.ascontiguousarray(score, dtype=np.float64),
        np.ascontiguousarray(runs, dtype=np.int64),
        np.ascontiguousarray(draws, dtype=np.float64),
    )


class _Draw:
    """One multinomial stream over the bank in canonical order, drawn a slice at a time: the generator's uniforms in
    order, one per record, each evaluated on its own record-local ``[0, 1]`` prefix (:func:`_draw`). Called on every
    slice in turn, it picks identically to one call on the whole bank."""

    def __init__(self, rng) -> None:
        self.rng = rng

    def __call__(self, score: np.ndarray, runs: np.ndarray) -> np.ndarray:
        return _draw(score, runs, self.rng.random(runs.shape[0] - 1))


def choose_hypotheses(scores: HeldScores, payload: AccumulatorPayload, *, seed: int) -> np.ndarray:
    """One multinomial draw per held fragment; returns a local hypothesis index per record.

    One hypothesis wins the whole fragment, so counts stay integers. The bank's canonical order is identical at any
    worker count, and one ``rng.random(n)`` stream draws once per record in that order, so the draw is reproducible.

    The draw must never be keyed on the fragment's content: identical fragments would then draw identically, and a
    60/40 posterior over a hundred duplicates would collapse to 100/0.
    """
    d = _whole(payload.deferred)
    n = d.n_fragments
    if n == 0:
        return np.zeros(0, np.int64)
    return _Draw(np.random.default_rng(seed))(scores.score, d.record_hypothesis_offsets)


class _DrainSink:
    """The drain's replay target: fresh per-reference accumulators that held records deposit into, slice after slice
    in canonical order, and the drain's counts. :meth:`drained` adds the delta to pass one's arrays."""

    def __init__(self, payload: AccumulatorPayload, region_types: np.ndarray, sj) -> None:
        self.payload = payload
        self.accumulators = _Accumulators(payload, region_types, sj)
        self.counts = {
            "deposited": 0,
            "dropped_too_long": 0,
            "dropped_empty": 0,
            "dropped_strand_undefined": 0,
        }
        self.offered = 0
        self.offered_multimapper = 0
        self.chose_no_implied_intron = 0

    def deposit(self, d, choices: np.ndarray) -> None:
        """Replay each record of the bank slice ``d`` with its chosen hypothesis."""
        n = d.n_fragments
        choices = np.ascontiguousarray(choices, dtype=np.int64)
        # The choice indexes the record's run of hypotheses over all its placements, so it names a placement and a
        # hypothesis at once; the replay goes onto that placement's reference.
        record_runs = d.record_hypothesis_offsets
        chosen = record_runs[:-1] + choices
        outside = np.flatnonzero((choices < 0) | (chosen >= record_runs[1:]))
        if outside.size:
            i = int(outside[0])
            raise ValueError(f"choice {choices[i]} is outside record {i}'s hypothesis set")
        placement = np.searchsorted(d.hypothesis_offsets, chosen, side="right") - 1
        bank = _held_bank(d)
        ref = d.ref[placement]
        for r, mine in _reference_batches(ref):
            for outcome, k in (
                self.accumulators[r].deposit_held(placement[mine], chosen[mine], bank).items()
            ):
                if outcome == "deferred_undetermined_gap":
                    raise AssertionError(
                        "a hypothesis set of size one deferred, which is unreachable: arbitration defers only "
                        "when two or more hypotheses survive."
                    )
                self.counts[outcome] += k
        self.offered += n
        self.offered_multimapper += int((np.diff(d.placement_offsets) > 1).sum())
        self.chose_no_implied_intron += int(
            (np.diff(d.hypothesis_intron_offsets)[chosen] == 0).sum()
        )

    def drained(self) -> AccumulatorPayload:
        payload = self.payload
        return payload.with_drain(
            _gather_delta(payload, self.accumulators),
            DrainQC(
                offered=self.offered,
                offered_multimapper=self.offered_multimapper,
                **self.counts,
                chose_no_implied_intron=self.chose_no_implied_intron,
                chose_implied_intron=self.offered - self.chose_no_implied_intron,
                census_before=payload.gap_resolution,
            ),
        )


def drain(
    payload: AccumulatorPayload,
    choices: np.ndarray,
    *,
    region_types: np.ndarray,
    sj,
) -> AccumulatorPayload:
    """Replay every held fragment with its chosen hypothesis; return the drained payload.

    ``choices[i]`` is a local hypothesis index for the ``i``-th record in the bank's canonical order, as
    :func:`choose_hypotheses` produces. Each fragment re-enters ``Accumulator.deposit`` with that hypothesis alone, so
    arbitration is degenerate and the ordinary deposit rules apply: there is one tally path.

    Pure: the delta accumulates into fresh per-reference accumulators and is added to pass one's arrays, so both
    tallies exist afterwards. The bank is ordered, so the drain is single-threaded and reproducible: each reference's
    records are replayed in the bank's order.
    """
    n = payload.deferred.n_fragments
    choices = np.ascontiguousarray(choices, dtype=np.int64)
    if choices.shape != (n,):
        raise ValueError(
            f"drain got {choices.shape[0]} choices for {n} held fragments. One choice per held record, "
            f"in the bank's canonical order — a mismatch means the scores and the draw walked different "
            f"queues."
        )
    sink = _DrainSink(payload, region_types, sj)
    sink.deposit(_whole(payload.deferred), choices)
    return sink.drained()


@dataclass(frozen=True, slots=True)
class HeldDrain:
    """:func:`drain_held`'s result: the drained payload, the records whose lead was tied, and every record's choice
    when they were asked for (an oracle's lift), else ``None``."""

    payload: AccumulatorPayload
    n_undecided: int
    choices: np.ndarray | None


# Small slices spend most of their time setting up per-reference batches.
# Larger slices saturate memory bandwidth well before a full node is busy.
_MIN_RECORDS_PER_WORKER = 1 << 15
_MAX_SCORE_WORKERS = 4


def drain_held(
    payload: AccumulatorPayload,
    *,
    fl_models,
    rna_sense_frac: float,
    regions: RegionArrays,
    sj,
    region_types: np.ndarray,
    seed: int,
    records_per_slice: int,
    keep_choices: bool = False,
    n_threads: int = 1,
) -> HeldDrain:
    """Score, draw and drain the side buffer a slice of ``records_per_slice`` records at a time.

    Exactly :func:`drain` of :func:`choose_hypotheses` of :func:`score_held_fragments`, with the bank never read whole:
    a record's score reads only pass one and the record itself; the draw is one ``rng.random`` stream in canonical
    order, continued slice to slice, with each record evaluated on its own local ``[0, 1]`` prefix (:class:`_Draw`);
    and each reference's records deposit in canonical order. The temporaries are then one slice's, however deep the
    library.
    """
    if records_per_slice < 1:
        raise ValueError(f"records_per_slice must be >= 1; got {records_per_slice}")
    if n_threads < 1:
        raise ValueError(f"n_threads must be >= 1; got {n_threads}")
    bank = payload.deferred
    n = bank.n_fragments
    scorer = _HeldScorer.build(payload, fl_models, rna_sense_frac, regions, sj)
    draw = _Draw(np.random.default_rng(seed))
    sink = _DrainSink(payload, region_types, sj)
    n_undecided, kept = 0, []
    # The slice size bounds *all* concurrent tasks together. Only the
    # caller touches the bank, the random stream and the deposit target.
    workers = min(
        n_threads, _MAX_SCORE_WORKERS, max(1, min(n, records_per_slice) // _MIN_RECORDS_PER_WORKER)
    )
    executor = ThreadPoolExecutor(workers - 1) if workers > 1 else nullcontext()

    def replay(d, scores):
        nonlocal n_undecided
        choices = draw(scores.score, d.record_hypothesis_offsets)
        sink.deposit(d, choices)
        n_undecided += scores.n_undecided
        if keep_choices:
            kept.append(choices)

    def window(start, stop, pool):
        # Release this window's futures and their score arrays before
        # materialising any records from the next window.
        if pool is None:
            block = bank.slice(start, stop)
            replay(block, scorer.score(block))
            return
        size = (stop - start + workers - 1) // workers
        first = bank.slice(start, start + size)
        pending = []
        for i in range(start + size, stop, size):
            block = bank.slice(i, min(i + size, stop))
            pending.append((block, pool.submit(scorer.score, block)))
        replay(first, scorer.score(first))
        for block, future in pending:
            replay(block, future.result())

    with executor as pool:
        for start in range(0, n, records_per_slice):
            window(start, min(start + records_per_slice, n), pool)

    if not keep_choices:
        every_choice = None
    elif kept:
        every_choice = np.concatenate(kept)
    else:
        every_choice = np.zeros(0, np.int64)
    return HeldDrain(payload=sink.drained(), n_undecided=n_undecided, choices=every_choice)


def _gather_delta(
    payload: AccumulatorPayload, accumulators: _Accumulators
) -> dict[str, np.ndarray]:
    """The drained accumulators' channels, placed into globally shaped arrays. Only the references the drain touched
    were built; the rest stay zero."""
    axis_offsets = {
        "region": payload.ref_region_offsets,
        "boundary": payload.ref_boundary_offsets,
        "sj": payload.ref_sj_offsets,
    }
    delta = {name: np.zeros_like(getattr(payload, name)) for name, _axis in ADDITIVE_AXES}
    for ref, accumulator in accumulators.built.items():
        for name, axis in ADDITIVE_AXES:
            block = np.asarray(getattr(accumulator, name))
            if axis == "library":
                # The pool histograms and the unconditional anchor are library-wide, so every
                # reference's contribution lands on the same rows.
                delta[name] += block.reshape(delta[name].shape)
            else:
                lo = int(axis_offsets[axis][ref])
                delta[name][lo : lo + block.shape[0]] += block
    return delta
