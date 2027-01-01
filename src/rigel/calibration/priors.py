"""``assemble_priors``: from a finished ``CalibrationResult`` to the per-locus EM prior inputs (layer 7, assemble).

Calibration gives the locus EM three numbers per locus: ``gdna_count``, its count of the locus's gDNA fragments;
``fragment_count``, its count of every fragment it deposited on the same objects; and the gDNA component's effective
length, gDNA's conserved shares of the locus's objects at their capture efficiencies (``Σ S_r c_r + Σ M_e c_e``). The
EM's two pseudocounts carry the share ``gdna_count / fragment_count`` (``pipeline.em_pseudocounts``): both sides are
calibration's own tally over one projection, so a fragment is in the numerator only if it is in the denominator.
Nothing here re-solves calibration or attributes RNA to transcripts.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from .local_gdna import scaled_gdna_calibration
from .region_arrays import boundary_region_indices, overlapping_region_runs

if TYPE_CHECKING:
    from ..locus import MultiLocus
    from .local_gdna import ReferenceGdnaScales
    from .region_arrays import RegionArrays
    from .result import CalibrationResult


@dataclass(frozen=True, slots=True)
class LocusPriors:
    """Per-locus EM prior inputs (float64[n_loci], indexed by ``multi_locus_id``)."""

    gdna_count: np.ndarray  # calibration's count of the locus's gDNA fragments
    #: calibration's count of every fragment it deposited on the same objects, gDNA and RNA, spliced or not: what
    #: ``gdna_count`` is a share of
    fragment_count: np.ndarray
    #: the length the EM divides gDNA by: capture-contracted, and each object also weighted by gDNA's density scale on its
    #: reference (``local_gdna``)
    gdna_eff_len: np.ndarray
    #: the same without the references' scales, as the loci table reports it: equal where no scale is active
    reported_gdna_eff_len: np.ndarray


def region_locus_shares(
    region_arrays: "RegionArrays",
    multi_loci: "list[MultiLocus]",
    n_loci: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(region_idx, locus_idx, share)``: each region's fractional overlap with each ``MultiLocus`` block, in region
    then locus order.

    The overlaps are normalised across the loci a region touches; a region overlapping no locus (intergenic) emits
    nothing. They are returned as triples so the boundary projection (:func:`boundary_locus_shares`) reuses them
    rather than re-deriving the overlap. Each block overlaps one contiguous run of regions (`overlapping_region_runs`).
    """
    empty = (np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.float64))
    blocks = [
        (int(blk.ref_id), int(blk.start), int(blk.end), int(ml.multi_locus_id))
        for ml in multi_loci
        for blk in ml.loci
        if blk.end > blk.start
    ]
    if n_loci == 0 or not blocks:
        return empty
    ref, b_start, b_end, lid = (np.array(column, dtype=np.int64) for column in zip(*blocks))
    starts = np.asarray(region_arrays.start, dtype=np.int64)
    ends = np.asarray(region_arrays.end, dtype=np.int64)
    first, last = overlapping_region_runs(
        ref, b_start, b_end, starts, ends, np.asarray(region_arrays.ref_offsets, dtype=np.int64)
    )
    width = np.maximum(last - first, 0)
    block = np.repeat(np.arange(ref.shape[0], dtype=np.int64), width)
    region = np.repeat(first, width) + (
        np.arange(int(width.sum()), dtype=np.int64) - np.repeat(np.cumsum(width) - width, width)
    )
    r_len = ends[region] - starts[region]
    overlap = np.minimum(b_end[block], ends[region]) - np.maximum(b_start[block], starts[region])
    kept = (r_len > 0) & (overlap > 0)
    # each (region, locus) pair's overlap fraction, summed over the locus's blocks, then normalised over the region
    keys, pair = np.unique(region[kept] * np.int64(n_loci) + lid[block[kept]], return_inverse=True)
    fraction = np.bincount(pair, weights=overlap[kept] / r_len[kept])
    pair_region, pair_locus = keys // n_loci, keys % n_loci
    total = np.bincount(pair_region, weights=fraction, minlength=region_arrays.n_regions)
    return pair_region, pair_locus, fraction / total[pair_region]


def boundary_locus_shares(
    region_arrays: "RegionArrays",
    region_shares: tuple[np.ndarray, np.ndarray, np.ndarray],
    n_loci: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(edge_idx, locus_idx, share)``: a locus's boundaries are the boundaries that touch its regions.

    A boundary owns the fragments that cross it and a region only those contained in it; nothing is re-attributed
    between them. Every region contributes both of its boundaries, so a locus of ``k`` contiguous regions carries
    ``k + 1``, its two outer ones included, because a fragment crossing an outer boundary overlaps the locus and is one
    of its EM candidates::

        share(e, L) = max( share(lo(e), L), share(hi(e), L) )

    ``max``, not a sum: a boundary belongs to a locus if either flank does, with the stronger membership. A boundary
    must be projected as a boundary rather than folded into a flank region's total, because the region shares divide
    by region length and a 0-bp boundary has no extent. Shares sum above 1 only at a contended boundary (adjacent
    regions in different multi-loci), which carries no mass: a fragment crossing it would be a candidate in both loci,
    and the union-find would have merged them. Its shares are therefore not renormalised.

    ``region_shares`` is :func:`region_locus_shares`'s triples, so the overlap is computed once.
    """
    lo, hi = boundary_region_indices(np.asarray(region_arrays.ref_id))
    return _edge_locus_shares(lo, hi, region_shares, int(region_arrays.n_regions), n_loci)


def _edge_locus_shares(
    lo: np.ndarray,
    hi: np.ndarray,
    region_shares: tuple[np.ndarray, np.ndarray, np.ndarray],
    n_regions: int,
    n_loci: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(edge_idx, locus_idx, share)`` for edges that each join two regions, ``lo[e]`` and ``hi[e]``: the stronger of
    the two regions' shares. One rule for both kinds of edge: a contiguous boundary joins two adjacent regions
    (:func:`boundary_locus_shares`), an sj the two exon regions either side of its intron."""
    r_idx, l_idx, w = region_shares
    lo = np.asarray(lo, dtype=np.int64)
    hi = np.asarray(hi, dtype=np.int64)
    if r_idx.size == 0 or lo.size == 0:
        return (np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.float64))

    # per-region CSR over the (locus, share) pairs, so each edge can gather both of its regions' pairs
    order = np.argsort(r_idx, kind="stable")
    r_sorted, l_sorted, w_sorted = r_idx[order], l_idx[order], w[order]
    region_off = np.searchsorted(r_sorted, np.arange(n_regions + 1)).astype(np.int64)

    parts_e: list[np.ndarray] = []
    parts_p: list[np.ndarray] = []
    for flank in (lo, hi):
        counts = region_off[flank + 1] - region_off[flank]
        if not counts.sum():
            continue
        live = counts > 0
        # expand each edge once per (locus, share) pair its region carries
        parts_e.append(np.repeat(np.flatnonzero(live).astype(np.int64), counts[live]))
        starts = region_off[flank][live]
        c = counts[live]
        ramp = np.arange(int(c.sum()), dtype=np.int64) - np.repeat(np.cumsum(c) - c, c)
        parts_p.append(np.repeat(starts, c) + ramp)
    if not parts_e:
        return (np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.float64))

    edge_ids = np.concatenate(parts_e)
    pair_ids = np.concatenate(parts_p)
    locus_ids = l_sorted[pair_ids]
    shares = w_sorted[pair_ids]

    # reduce duplicates — an edge whose two regions are both in L appears twice — keeping the MAX
    key = edge_ids * np.int64(n_loci) + locus_ids
    uniq, inv = np.unique(key, return_inverse=True)
    out = np.zeros(uniq.size, dtype=np.float64)
    np.maximum.at(out, inv, shares)
    return (uniq // np.int64(n_loci), uniq % np.int64(n_loci), out)


def sum_by_locus(
    idx: np.ndarray, lid: np.ndarray, share: np.ndarray, values: np.ndarray, n_loci: int
) -> np.ndarray:
    """``float64[n_loci]`` — ``Σ share · values[idx]``, the one weighted scatter every axis uses."""
    out = np.zeros(n_loci, dtype=np.float64)
    if idx.size:
        np.add.at(out, lid, share * np.asarray(values, dtype=np.float64)[idx])
    return out


def assemble_priors(
    calibration: "CalibrationResult",
    region_arrays: "RegionArrays",
    multi_loci: "list[MultiLocus]",
    *,
    scales: "ReferenceGdnaScales | None" = None,
) -> LocusPriors:
    """Build the per-locus EM prior inputs from the calibration result.

    A locus collects its regions by genomic overlap (:func:`region_locus_shares`), its boundaries by touching those
    regions (:func:`boundary_locus_shares`), and its sj by the exon regions they join (the same rule)::

        gdna_count = Σ_regions share(r,L)·gdna_mass_region[r] + Σ_boundaries share(e,L)·gdna_mass_boundary[e]·q[e]

        fragment_count = Σ_regions share·mass_region[r] + Σ_boundaries share·mass_boundary[e] + Σ_sj share·mass_sj[j]

        gdna_eff_len = Σ_regions share·S_r·c̃_r  +  Σ_boundaries share·M_e·c̃_e

    ``c̃`` is each object's calibrated capture efficiency (``CalibrationResult.gdna_capture_efficiency_region`` /
    ``_boundary``), ``S_r`` a region's contained support and ``M_e`` gDNA's conserved share at a boundary
    (``gdna_boundary_conserved_len``).

    The count is a conserved fragment count, because the EM reads it as a share of the locus's fragments, each held
    once. A contained fragment deposits on exactly one region, so the region term already is
    one; the crossing term is converted by ``q = boundary_mass_per_crossing``, the accumulator's own ``mass / count``
    at the boundary, which undoes the one-per-crossed-boundary inflation (under a uniform field
    ``q = [min(w−1,a) + min(w−1,b)] / 2(w−1)``). The outer boundaries are included because their straddling fragments
    are EM candidates of the locus, so a first-base count of the locus's fragments differs from this one by exactly
    those straddlers.

    The length counts what the count counts: gDNA's share of the same objects at their own efficiencies. ``M_e``
    splits a crossing start over the boundaries its fragment crosses as the deposit rule splits the fragment
    (``effective_length.conserved_cut_shares``), so the locus holds each start once, as the count holds each fragment
    once; the crossing support ``E_f[w − 1]`` would count a start at every boundary crossed and, over pieces shorter
    than a fragment, read gDNA at a fraction of the field's density. ``M_e`` must stay gDNA's own geometry, never the
    count's pooled ``q``, which is RNA's where RNA holds most of a boundary's crossings, and the length must keep the
    boundary objects whose masses the count keeps.

    With no capture reading (``gdna_capture_weight == 0``), or a flat landscape, every efficiency is exactly 1 and
    ``gdna_eff_len == Σ S_r + Σ M_e`` bit-identically: an unenriched library contracts nothing. Under capture each share
    is weighted by its object's yield relative to the uncaptured baseline (``1.0``), the unit the transcripts' lengths
    share (``capture_eff_length``), so a common factor cancels in the EM. There is no floor and no shrinkage here: each
    efficiency is its object's reading (``capture_efficiency``), 1 where being captured is the less likely.

    ``fragment_count`` is what the gDNA count is a share of: every fragment calibration deposited on the locus's
    objects, each once (``CalibrationResult.region_conserved_mass``, ``boundary_conserved_mass``, ``sj_conserved_mass``),
    over the gDNA count's own shares. The EM's gDNA share is a share of every fragment in the locus, spliced ones
    included (they skip the E-step but enter every M-step), so the spliced banks and the sj axis are in it; left out,
    the prior would lean toward gDNA in proportion to the spliced share. A fragment the second pass drew a placement
    for is on both sides, as every deposit is: read against the EM's count of the locus's unique fragments instead,
    the gDNA count would hold the drawn multimappers and its divisor none, and a locus that multimappers join could be
    handed a share above one. Every term of the gDNA count is a part of a term of the fragment count, summed in the same
    order, so ``gdna_count <= fragment_count`` holds in floating point too.

    ``scales`` are gDNA's density scales on the references (``local_gdna``), which its place weights carry as well. They
    multiply the efficiencies in ``gdna_eff_len`` alone: the counts are not scaled, and ``reported_gdna_eff_len`` leaves
    them out.
    """
    if calibration.n_regions != region_arrays.n_regions:
        raise ValueError(
            f"calibration has {calibration.n_regions} regions but region_arrays has "
            f"{region_arrays.n_regions}; they must address the same partition."
        )
    if calibration.n_boundaries != region_arrays.n_boundaries:
        raise ValueError(
            f"calibration has {calibration.n_boundaries} boundaries but region_arrays has "
            f"{region_arrays.n_boundaries}; they must address the same partition."
        )
    n_loci = len(multi_loci)
    r_idx, r_lid, r_w = region_locus_shares(region_arrays, multi_loci, n_loci)
    e_idx, e_lid, e_w = boundary_locus_shares(region_arrays, (r_idx, r_lid, r_w), n_loci)
    j_idx, j_lid, j_w = _edge_locus_shares(
        calibration.sj_src_region,
        calibration.sj_dst_region,
        (r_idx, r_lid, r_w),
        int(region_arrays.n_regions),
        n_loci,
    )

    def by_region(values):
        return sum_by_locus(r_idx, r_lid, r_w, values, n_loci)

    def by_boundary(values):
        return sum_by_locus(e_idx, e_lid, e_w, values, n_loci)

    # the gDNA count: the region term is already a fragment count; the crossing term is converted by the
    # accumulator's own mass-per-crossing at the boundary
    q = np.asarray(calibration.boundary_mass_per_crossing, dtype=np.float64)
    gdna_boundary = np.asarray(calibration.count_gdna_boundary, dtype=np.float64) * q
    gdna_locus = by_region(calibration.count_gdna_region) + by_boundary(gdna_boundary)

    # every fragment on the same objects: the regions' and boundaries' whole masses by the gDNA count's own shares,
    # and the sj mass at junctions with positive RNA crossing opportunity (zero-opportunity junctions are gated out
    # of the EM and excluded here so priors match EM gating)
    sj_mass = np.asarray(calibration.sj_conserved_mass, dtype=np.float64)
    if calibration.sj_eff_len is not None:
        sj_mass = np.where(np.asarray(calibration.sj_eff_len, dtype=np.float64) > 0.0, sj_mass, 0.0)
    fragment_locus = (
        by_region(calibration.region_conserved_mass)
        + by_boundary(calibration.boundary_conserved_mass)
        + sum_by_locus(j_idx, j_lid, j_w, sj_mass, n_loci)
    )

    # the gDNA effective length: gDNA's conserved shares of the count's own objects at their efficiencies
    region_s = np.asarray(calibration.gdna_region_eff_len, dtype=np.float64)
    boundary_m = np.asarray(calibration.gdna_boundary_conserved_len, dtype=np.float64)

    def length(of: "CalibrationResult") -> np.ndarray:
        c_region = np.asarray(of.gdna_capture_efficiency_region, dtype=np.float64)
        c_boundary = np.asarray(of.gdna_capture_efficiency_boundary, dtype=np.float64)
        return by_region(region_s * c_region) + by_boundary(boundary_m * c_boundary)

    reported = length(calibration)
    scaled = scales is not None and scales.active

    return LocusPriors(
        gdna_count=gdna_locus,
        fragment_count=fragment_locus,
        # in canonical uncaptured-baseline units; no floor, because the EM reads a zero yield as "cannot emit"
        gdna_eff_len=length(scaled_gdna_calibration(calibration, scales)) if scaled else reported,
        reported_gdna_eff_len=reported,
    )


def intergenic_gdna_rate(calibration: "CalibrationResult", region_arrays: "RegionArrays") -> float:
    """``λ``, the gDNA rate at an intergenic place: fragments per start of the gDNA law, in the uncaptured-baseline
    unit every capture efficiency is read in, so it stands beside a locus's gDNA component, whose rate is its count over
    its capture-weighted length.

    Intergenic sequence is uncaptured, so its background rate is ``gdna_bulk_density``: the pooled intergenic rate
    ``(K_ig + ½) / E_ig``. Where that is ``None``, as below half a fragment, the rate is the same quotient taken here:
    the intergenic regions' gDNA count plus ``background_rate_shape``, over their contained support. So it does not jump
    at half a fragment, and it is 0 only without intergenic support.
    """
    if calibration.gdna_bulk_density is not None:
        return float(calibration.gdna_bulk_density)
    from ..config import CONSTANTS
    from .signature import RegionType, coarse_type_array

    intergenic = coarse_type_array(region_arrays.signature) == int(RegionType.INTERGENIC)
    support = float(np.asarray(calibration.gdna_region_eff_len, dtype=np.float64)[intergenic].sum())
    count = float(np.asarray(calibration.count_gdna_region, dtype=np.float64)[intergenic].sum())
    return (count + CONSTANTS.calibration.background_rate_shape) / support if support > 0.0 else 0.0


__all__ = ["LocusPriors", "assemble_priors", "intergenic_gdna_rate"]
