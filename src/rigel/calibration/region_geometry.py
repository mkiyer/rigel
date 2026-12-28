"""What a chain slot is before any message passing: its geometry, its static masks and its initial belief.

Layer 3, beneath the sweep. Everything here is a pure function of the accumulator substrate, the region geometry, the
sj axis and the fragment-length pmfs, with no sweep state and no global prior. There is no per-face quantity: a
contiguous boundary is 0 bp wide, so it has one set of numbers seen identically from both sides and one crossing
divisor, and the index states each sj's ``(src, dst, strand)``, so the chain's adjacency gives the flank a spliced
deposit belongs to. The accumulator deposits ``+1`` on every object a fragment touched, so a slot's count is both
its density numerator and its Poisson ``n``, and ``Var(log rho) = 1/n`` holds against it. The boundary flags pass
through :class:`RegionStatics` uninterpreted; the transfer builders read them (``native/transfer_kernel.h``).
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from ..types import Strand
from .effective_length import (
    crossing_eff_length,
    observable_contained_eff_length,
    observable_crossing_eff_length,
)
from .region_chain import BOUNDARY, REGION, RegionChain
from .signature import coarse_type_array, rna_active_strands

__all__ = [
    "RegionGeometry",
    "build_region_geometry",
    "region_gdna_geometry",
    "RegionBelief",
    "RegionStatics",
    "build_region_statics",
    "init_beliefs",
    "g1_locked",
    "object_rows",
    "slot_signature",
]


@dataclass(frozen=True, slots=True)
class RegionGeometry:
    """Per-slot static geometry, all arrays of length ``n_slots``: one set of numbers per slot.

    The three populations carry the names of the accumulator's three banks (``boundary_unspliced``,
    ``boundary_spliced``, ``sj_count`` in ``tests/native/_accumulator_reference.py``). Of the molecules that touched
    one boundary::

        unspliced_count   crossed it contiguously, spliced nowhere      a gDNA/RNA mixture
        spliced_count     crossed it contiguously, spliced elsewhere    certified RNA
        sj_count          never crossed it: it jumped from here         certified RNA

    The last two are different molecules: at an sj's end the sj flux is all the RNA that splices there, while the
    spliced crossing is the few molecules that read through; inside an exon there is no sj, so ``sj_count`` is 0.

    The strand axes differ. ``unspliced_count`` and ``spliced_count`` are keyed by genome strand (where the read
    aligned); ``sj_count`` is keyed by transcript strand, derived from each sj's annotated strand.
    """

    n_slots: int

    #: float64[n_slots, 2] — ``boundary_unspliced`` at a BOUNDARY, ``region_contained`` at a REGION, by genome
    #: strand: the gDNA/RNA mixture being deconvolved, the only population that is one.
    unspliced_count: np.ndarray
    #: float64[n_slots] — the gDNA divisor: contained placements at a REGION, crossing placements at a BOUNDARY.
    eff_gdna: np.ndarray
    #: float64[n_slots] — the RNA divisor, the same frames on the RNA length pmf. Both divisors are 0 where there is
    #: no opportunity, never floored: a consumer divides only where the divisor is positive.
    eff_rna: np.ndarray
    #: float64[n_slots, 2] — ``boundary_spliced``, by genome strand: molecules that crossed this boundary
    #: contiguously and spliced elsewhere. Certified RNA, since gDNA cannot splice, so it floors the RNA in this
    #: boundary's population. 0 on every REGION slot, because ``region_contained`` is credited only to a fragment
    #: that used no sj. Its divisor is :attr:`eff_rna`: a contiguous crossing is one whatever the molecule did
    #: elsewhere.
    spliced_count: np.ndarray
    #: float64[n_slots, 2] — ``sj_count`` gathered onto the two boundaries each sj leaves and enters, by transcript
    #: strand: the flux that changes template here.
    sj_count: np.ndarray
    #: float64[n_slots, 2] — the same flux split by which genomic end of its sj this boundary is: ``_lo`` for sj
    #: whose low end is here, ``_hi`` for the high end. The halves belong to different flanks: a molecule that
    #: splices here has its body on one side only, so a face carries ``_lo`` toward the low neighbour and ``_hi``
    #: toward the high one; their sum, ``sj_count``, is the whole flux leaving the boundary. The names must stay
    #: genomic, never donor/acceptor: the index's ``FLAG_DONOR_s`` marks the genomic-low end of an intron on both
    #: strands, which on ``−`` is the transcript's acceptor.
    sj_count_lo: np.ndarray
    sj_count_hi: np.ndarray
    #: float64[n_slots, 2] — the certified rate per face, ``Σ_J flux_J / A_J`` over the face's junctions, by
    #: transcript strand. The junctions at one face are disjoint routes (each molecule crosses one), so their rates
    #: sum. No pseudocount: a zero-flux face reads exactly 0.
    route_rate_lo: np.ndarray
    route_rate_hi: np.ndarray


def build_region_geometry(
    chain: RegionChain,
    substrate,
    region_arrays,
    sj,
    gdna_fl_pmf: np.ndarray,
    rna_fl_pmf: np.ndarray,
) -> RegionGeometry:
    """Assemble the per-slot geometry from the substrate's populations onto the chain.

    The divisors:

    ================  ==========================================================================
    REGION, both      the contained placements over the region's observable pieces
                      (``observable_contained_eff_length``); a region masked whole has none
    BOUNDARY, gDNA    the crossing placements within the bases to the nearest masked base either
                      side, ``mu_g − 1`` where nothing is masked (``observable_crossing_eff_length``);
                      gDNA's template is the chromosome, so it is untapered
    BOUNDARY, RNA     the same observable reaches, ``mu_r − 1`` where nothing is masked. The RNA
                      half of a crossing is bounded by its transcript, so this untapered form
                      overstates RNA's opportunity and leans the split toward gDNA
    sj, RNA           the exonic per-strand reach (``crossing_eff_length``): only a molecule that
                      spliced across a sj uses it
    ================  ==========================================================================
    """
    rows = object_rows(chain)
    unspliced_count, spliced_count = _contiguous_counts(rows, substrate)
    sj_count, sj_count_lo, sj_count_hi, route_rate_lo, route_rate_hi = _sj_factors(
        chain, substrate, sj, rna_fl_pmf
    )
    return RegionGeometry(
        n_slots=int(chain.n_slots),
        unspliced_count=unspliced_count,
        eff_gdna=_slot_divisor(rows, region_arrays, gdna_fl_pmf),
        eff_rna=_slot_divisor(rows, region_arrays, rna_fl_pmf),
        spliced_count=spliced_count,
        sj_count=sj_count,
        sj_count_lo=sj_count_lo,
        sj_count_hi=sj_count_hi,
        route_rate_lo=route_rate_lo,
        route_rate_hi=route_rate_hi,
    )


def at_one_place(geometry: RegionGeometry, chain: RegionChain, substrate) -> RegionGeometry:
    """``geometry`` with those unspliced fragments alone that fit one place. One that fits several was laid where it is by a
    draw, and is no evidence on what lies there."""
    regions, boundaries = substrate.region_contained, substrate.boundary_unspliced
    share = _on_slots(
        object_rows(chain),
        regions.one_place(np.ones(regions.count.shape[0])),
        boundaries.one_place(np.ones(boundaries.count.shape[0])),
    )
    return replace(geometry, unspliced_count=geometry.unspliced_count * share[:, None])


def object_rows(chain: RegionChain) -> np.ndarray:
    """``int64[n_slots]`` — each slot's object, as a row of the region axis with the boundary axis laid after it."""
    is_boundary = np.asarray(chain.kind) == BOUNDARY
    return np.asarray(chain.obj_idx, dtype=np.int64) + int(chain.n_regions_total) * is_boundary


def _on_slots(rows: np.ndarray, regions: np.ndarray, boundaries: np.ndarray) -> np.ndarray:
    """``float64[n_slots, …]`` — every slot's value, from the regions' and the boundaries' (:func:`object_rows`)."""
    return np.concatenate([regions, boundaries]).take(rows, axis=0).astype(np.float64, copy=False)


def _contiguous_counts(rows: np.ndarray, substrate) -> tuple[np.ndarray, np.ndarray]:
    """``(unspliced_count, spliced_count)``, each ``[n_slots, 2]`` by genome strand: the mixture, and the
    certified-RNA floor beside it. A REGION slot's spliced count is 0: a contained fragment used no sj, so it cannot
    be a spliced molecule."""
    contained = np.asarray(substrate.region_contained.count)
    return (
        _on_slots(rows, contained, np.asarray(substrate.boundary_unspliced.count)),
        _on_slots(rows, np.zeros_like(contained), np.asarray(substrate.boundary_spliced.count)),
    )


def _slot_divisor(rows: np.ndarray, region_arrays, pmf: np.ndarray) -> np.ndarray:
    """Per-slot effective length over the observable genome on one length pmf: contained placements at a REGION,
    crossing placements at a BOUNDARY."""
    return _on_slots(
        rows,
        observable_contained_eff_length(region_arrays, pmf),
        observable_crossing_eff_length(region_arrays, pmf),
    )


def _sj_factors(chain: RegionChain, substrate, sj, rna_fl_pmf: np.ndarray):
    """The jumping population as a factor on the boundaries each sj leaves and enters: ``(sj_count, sj_count_lo,
    sj_count_hi, route_rate_lo, route_rate_hi)``, each ``[n_slots, 2]`` by transcript strand.

    A sj's low end is the boundary right of ``src_region`` and its high end the boundary left of ``dst_region``, read
    off the chain's adjacency; the chain's links are genomic and a sj runs ``src < dst``, so this holds on both strands.
    A reference terminal links to ``-1``, so a sj can never attach across references: this raises instead.
    """
    n = int(chain.n_slots)
    is_region = np.asarray(chain.kind) == REGION
    obj = np.asarray(chain.obj_idx, dtype=np.int64)
    slot_of_region = np.zeros(int(chain.n_regions_total), dtype=np.int64)
    slot_of_region[obj[is_region]] = np.flatnonzero(is_region)
    lo_end = np.asarray(chain.right)[slot_of_region[np.asarray(sj.src_region, np.int64)]]
    hi_end = np.asarray(chain.left)[slot_of_region[np.asarray(sj.dst_region, np.int64)]]
    if np.any(lo_end < 0) or np.any(hi_end < 0):
        raise ValueError(
            "an sj attaches to a reference terminal, which has no boundary beside it. "
            "Both of an intron's endpoints are interior interfaces of the same reference by "
            "construction (splice_graph I5), so this is a sj axis addressing a different "
            "partition than the payload was scanned on."
        )
    # the sj's count summed over the genome-strand columns, filed under the sj's transcript strand
    flux = substrate.sj.total_count.astype(np.float64)
    eff = crossing_eff_length(rna_fl_pmf, sj.reach_lo, sj.reach_hi)
    rate = np.divide(flux, eff, out=np.zeros(flux.shape), where=eff > 0.0)
    column = np.where(np.asarray(sj.strand) == np.int8(Strand.POS), 0, 1)

    def at_boundary(boundary, value):
        total = np.bincount(2 * boundary + column, value, minlength=2 * n)
        return total.astype(np.float64, copy=False).reshape(n, 2)  # of no sj, whole-number zeros

    count_lo, count_hi = at_boundary(lo_end, flux), at_boundary(hi_end, flux)
    return (
        count_lo + count_hi,
        count_lo,
        count_hi,
        at_boundary(lo_end, rate),
        at_boundary(hi_end, rate),
    )


def region_gdna_geometry(geometry: RegionGeometry):
    """Per-slot gDNA support ``(unspliced count, eff_gdna)``.

    ``calibrate`` fits the landscape prior on it and derives the λ bracket from it, and the sweep's diagnostics
    publish it as ``mass_global`` over the geometry the sweep reads (a locked slot at the part still a lock, so it
    differs from calibrate's at a departed lock). The kernel (``native/solve_kernel.cpp``) forms the same pair from the
    arrays :func:`sweep.solve_chain` hands it, so the two definitions must stay equal. The divisor is ``eff_gdna``,
    so ``rho_g = f_g·M/E_g`` and ``f_g`` is a count share, not a density share. A total density must never be formed
    as ``mass / eff_gdna``: that divides a total by one component's opportunity.
    """
    count = np.asarray(geometry.unspliced_count, np.float64)
    return count[:, 0] + count[:, 1], np.asarray(geometry.eff_gdna, np.float64)


@dataclass(frozen=True, slots=True)
class RegionBelief:
    """Per-slot solved state on the chain, all arrays of length ``n_slots`` (the region+boundary chain, not the
    region axis).

    The composition ``(f_pos, f_neg, f_g)`` of the slot's unspliced mass, stored as fractions because a boundary
    has two faces but one composition, and how surely ``log f_g`` is known: 0 is locked and certain, ``inf`` is no
    information. No message reads either number.

    ``var_gdna`` is the variance of the normal whose central 95 % is as wide as the posterior's, by which a slot counts in
    the training of the landscape prior (``calibrate._fit_gdna_hyperprior``). It is small only where a slot shows that it
    holds gDNA at all, so a slot whose strands carry little information counts for little, whichever way chance shifts its
    estimate.

    ``error_gdna`` is the standard deviation of the normal whose middle half is as wide as the posterior's. Like the
    median ``f_g`` it is set by where the posterior's mass lies. By it a slot has a location, without which it does not
    train the landscape, and the capture reader takes from it how much information a count carries
    (``capture_efficiency``). By the wider part an object with a well-known handful of gDNA fragments, and a small chance
    of none, would do neither.

    A locked slot that its strands moved is not solved. Both numbers are then the plain variance of its ``log f_g`` over
    the lock and the departure, and its root (``calibrate._lock_belief``).
    """

    f_pos: np.ndarray
    f_neg: np.ndarray
    f_g: np.ndarray
    var_gdna: np.ndarray
    error_gdna: np.ndarray
    #: Whether the slot holds a composition: its own composition channel, structural certainty, or a composition
    #: row from a neighbour. A level, a ceiling or a cube row is only a bound and does not count, because a
    #: bound-only slot settles where the prior puts it, and training the prior on it would train it on its own
    #: output. Published by ``sweep.solve_chain``; ``None`` on the initial belief, before any solve.
    #: Gate: ``tests/calibration/test_landscape_training_population.py``.
    has_composition: np.ndarray | None = None
    #: The same without what rests on strands alone: whether some count is evidence of the slot's composition, its own
    #: against the background or a neighbour's.
    counted: np.ndarray | None = None


# ---------------------------------------------------------------------------
# Initialization — the signature-binary G1/G2/G3 belief on the chain.
# ---------------------------------------------------------------------------


def g1_locked(free_pos, free_neg) -> np.ndarray:
    """The G1 class: a structurally pure-gDNA slot, where neither RNA strand is admissible.

    :func:`init_beliefs` holds these slots at ``{0,0,1}`` with no error. It applies to regions and
    boundaries alike: an intergenic region and an intergenic|exon boundary are both G1. This is the one definition,
    and every instrument imports it. The predicate states that the composition is certain, not that the count is clean: a
    G1 boundary can still sit beside RNA-carrying exons.
    """
    return ~np.asarray(free_pos, bool) & ~np.asarray(free_neg, bool)


@dataclass(frozen=True, slots=True)
class RegionStatics:
    """Per-slot structural masks (length ``n_slots``) that never change during the sweep; no count lives here.

    ``free_pos``/``free_neg`` are the strands on which RNA may be present at all: a region's own transcript bits,
    a boundary's strand continuity. ``boundary_flags`` carries the splice graph's 8 structural bits
    (``TSS_s``/``TES_s``/``DONOR_s``/``ACCEPTOR_s``) at each BOUNDARY slot and 0 on REGION slots. They stay raw bits,
    because each consumer reads a different combination. ``region_type`` is each slot's coarse
    :class:`~rigel.calibration.signature.RegionType` from its signature; a BOUNDARY slot's signature is 0, so it reads
    INTERGENIC, and a reader pairs it with the REGION kind.
    """

    n_slots: int
    free_pos: np.ndarray  # bool — RNA-active (transcript continuity); the RNA-crossing gate
    free_neg: np.ndarray  # bool
    boundary_flags: np.ndarray  # uint16 — graph structural bits; 0 on REGION slots
    region_type: (
        np.ndarray
    )  # uint8 — RegionType from the slot's signature; INTERGENIC at a BOUNDARY slot


def build_region_statics(
    chain: RegionChain,
    region_arrays,
    boundary_flags: np.ndarray,
) -> RegionStatics:
    """Gather the structural masks onto the chain in one slot-keyed pass over the signatures and adjacency.

    A boundary always has a region on both sides, so ``chain.left``/``chain.right`` give its flanks. The mask is a
    continuity gate (``signature.rna_active_strands``): a region admits strand ``s`` where its own signature carries
    ``s``, and a strand-``s`` unspliced crossing can be RNA only where strand ``s`` is present on both flanks, which
    makes a TSS/TES boundary (intergenic|exon) a gDNA sink.

    ``boundary_flags`` is the per-contiguous-boundary ``uint16[E]`` from
    :func:`~rigel.calibration.splice_graph.build_boundary_flags_array`.
    """
    obj = np.asarray(chain.obj_idx, dtype=np.int64)
    is_region = np.asarray(chain.kind) == REGION
    is_boundary = ~is_region
    n = int(chain.n_slots)
    flags = _check_boundary_flags(boundary_flags, int(chain.n_boundaries_total))
    signature = slot_signature(chain, region_arrays.signature)
    pos, neg = rna_active_strands(signature)
    left = np.clip(np.asarray(chain.left), 0, max(n - 1, 0))
    right = np.clip(np.asarray(chain.right), 0, max(n - 1, 0))
    return RegionStatics(
        n_slots=n,
        # No per-slot spliced floor: the message layer owns spliced RNA, and a local floor would count it twice,
        # putting RNA that spliced elsewhere into a boundary's unspliced f_pos.
        free_pos=np.where(is_region, pos, pos[left] & pos[right]),
        free_neg=np.where(is_region, neg, neg[left] & neg[right]),
        boundary_flags=np.where(
            is_boundary, flags[np.clip(obj, 0, max(flags.shape[0] - 1, 0))], 0
        ).astype(np.uint16),
        region_type=coarse_type_array(signature),
    )


def slot_signature(chain: RegionChain, signature: np.ndarray) -> np.ndarray:
    """``[n_slots]``, of ``signature``'s own type — each REGION slot's region signature, and 0 (no transcript feature) at
    a BOUNDARY slot."""
    signature = np.asarray(signature)
    at = np.flatnonzero(np.asarray(chain.kind) == REGION)
    out = np.zeros(int(chain.n_slots), dtype=signature.dtype)
    out[at] = signature.take(np.asarray(chain.obj_idx, dtype=np.int64).take(at))
    return out


def _check_boundary_flags(boundary_flags, n_boundaries: int) -> np.ndarray:
    """Validate the per-contiguous-boundary flags against the chain; a mis-sized array would shift every flag."""
    flags = np.asarray(boundary_flags, dtype=np.uint16)
    if flags.shape != (n_boundaries,):
        raise ValueError(
            f"boundary_flags has shape {flags.shape}; expected ({n_boundaries},), one per contiguous boundary. "
            f"Build it with splice_graph.build_boundary_flags_array(index) against the SAME index the "
            f"payload was scanned on. There are no terminal slots: a reference with k regions owns "
            f"k-1 boundaries, not k+1."
        )
    return flags if flags.size else np.zeros(1, dtype=np.uint16)


def init_beliefs(statics: RegionStatics) -> RegionBelief:
    """What each slot holds before a sweep solves it: all gDNA, ``{0,0,1}``. That is certain, at variance 0, where the
    annotation admits no RNA (:func:`g1_locked`), and nothing is known at any other slot, at variance ``inf``."""
    locked = g1_locked(statics.free_pos, statics.free_neg)
    return RegionBelief(
        f_pos=np.zeros(locked.size),
        f_neg=np.zeros(locked.size),
        f_g=np.ones(locked.size),
        var_gdna=np.where(locked, 0.0, np.inf),
        error_gdna=np.where(locked, 0.0, np.inf),
    )
