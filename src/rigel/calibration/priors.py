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

from ..types import Strand
from .region_arrays import boundary_region_indices, overlapping_region_runs
from .signature import BIT_EXON_NEG, BIT_EXON_POS

if TYPE_CHECKING:
    from ..locus import MultiLocus
    from .region_arrays import RegionArrays
    from .result import CalibrationResult


@dataclass(frozen=True, slots=True)
class LocusPriors:
    """Per-locus EM prior inputs (float64[n_loci], indexed by ``multi_locus_id``)."""

    gdna_count: np.ndarray  # calibration's count of the locus's gDNA fragments
    #: calibration's count of every fragment it deposited on the same objects, gDNA and RNA, spliced or not: what
    #: ``gdna_count`` is a share of
    fragment_count: np.ndarray
    gdna_eff_len: np.ndarray  # capture-contracted effective length of the gDNA component


def _blocks_region_shares(
    region_arrays: "RegionArrays",
    blocks: list[tuple[int, int, int, int]],
    n_loci: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(region_idx, locus_idx, share)`` from ``(ref_id, start, end, locus_id)`` intervals, normalized per region."""
    empty = (np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.float64))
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
    if not np.any(kept):
        return empty
    # each (region, locus) pair's overlap fraction, summed over the locus's blocks, then normalised over the region
    keys, pair = np.unique(region[kept] * np.int64(n_loci) + lid[block[kept]], return_inverse=True)
    fraction = np.bincount(pair, weights=overlap[kept] / r_len[kept])
    pair_region, pair_locus = keys // n_loci, keys % n_loci
    total = np.bincount(pair_region, weights=fraction, minlength=region_arrays.n_regions)
    return pair_region, pair_locus, fraction / total[pair_region]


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
    blocks = [
        (int(blk.ref_id), int(blk.start), int(blk.end), int(ml.multi_locus_id))
        for ml in multi_loci
        for blk in ml.loci
        if blk.end > blk.start
    ]
    return _blocks_region_shares(region_arrays, blocks, n_loci)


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


def locus_strand_blocks(
    multi_loci: "list[MultiLocus]",
    index,
) -> tuple[list[tuple[int, int, int, int]], list[tuple[int, int, int, int]]]:
    """Per-strand merged genomic blocks ``(blocks_pos, blocks_neg)`` as ``(ref_id, start, end, locus_id)`` tuples.

    Each locus's ``+``-strand transcripts (and strandless/ambiguous ones) form its positive-strand footprint, and its
    ``-``-strand transcripts (and strandless/ambiguous ones) form its negative-strand footprint, so a small nested span
    at one end of a locus does not expose the rest of the locus to opposite-strand RNA from an overlapping locus.
    """
    from ..locus import _TranscriptSpans

    spans = _TranscriptSpans.from_index(index)
    t_strands = np.asarray(index.t_to_strand_arr, dtype=np.uint8)
    blocks_pos: list[tuple[int, int, int, int]] = []
    blocks_neg: list[tuple[int, int, int, int]] = []
    for ml in multi_loci:
        t_idx = ml.transcript_indices
        if t_idx.size == 0:
            continue
        lid = int(ml.multi_locus_id)
        st = t_strands[t_idx]
        pos_t = t_idx[(st == 0) | ((st & int(Strand.POS)) != 0)]
        neg_t = t_idx[(st == 0) | ((st & int(Strand.NEG)) != 0)]
        if pos_t.size:
            p_loci, _ = spans.footprint(pos_t)
            for blk in p_loci:
                if blk.end > blk.start:
                    blocks_pos.append((int(blk.ref_id), int(blk.start), int(blk.end), lid))
        if neg_t.size:
            n_loci_blks, _ = spans.footprint(neg_t)
            for blk in n_loci_blks:
                if blk.end > blk.start:
                    blocks_neg.append((int(blk.ref_id), int(blk.start), int(blk.end), lid))
    return blocks_pos, blocks_neg


def assemble_priors(
    calibration: "CalibrationResult",
    region_arrays: "RegionArrays",
    multi_loci: "list[MultiLocus]",
    *,
    strand_blocks: tuple[
        list[tuple[int, int, int, int]], list[tuple[int, int, int, int]]
    ]
    | None = None,
    sj_strand: np.ndarray | None = None,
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
    share (``capture_eff_length``), so a common factor cancels in the EM. There is no floor and no shrinkage: each
    efficiency is its object's own reading (``capture_efficiency``), and an object its own gDNA does not move reads 1.

    ``fragment_count`` is what the gDNA count is a share of: every fragment calibration deposited on the locus's
    objects, each once (``CalibrationResult.region_conserved_mass``, ``boundary_conserved_mass``, ``sj_conserved_mass``),
    over the gDNA count's own shares. The EM's gDNA share is a share of every fragment in the locus, spliced ones
    included (they skip the E-step but enter every M-step), so the spliced banks and the sj axis are in it; left out,
    the prior would lean toward gDNA in proportion to the spliced share. A fragment the second pass drew a placement
    for is on both sides, as every deposit is: read against the EM's count of the locus's unique fragments instead,
    the gDNA count would hold the drawn multimappers and its divisor none, and a locus that multimappers join could be
    handed a share above one. Every term of the gDNA count is a part of a term of the fragment count, summed in the same
    order, so ``gdna_count <= fragment_count`` holds in floating point too.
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
    # and the sj mass, which only the sj axis holds. When ``strand_blocks`` is supplied, RNA on each strand is routed
    # strictly to loci whose transcripts on that strand overlap the object, preventing expressed nested opposite-strand
    # genes from inflating an overlapping silent locus's RNA share; gDNA stays unstranded.
    if strand_blocks is None:
        fragment_locus = (
            by_region(calibration.region_conserved_mass)
            + by_boundary(calibration.boundary_conserved_mass)
            + sum_by_locus(j_idx, j_lid, j_w, calibration.sj_conserved_mass, n_loci)
        )
    else:
        blocks_pos, blocks_neg = strand_blocks
        n_reg = int(region_arrays.n_regions)

        r_pos = _blocks_region_shares(region_arrays, blocks_pos, n_loci)
        r_neg = _blocks_region_shares(region_arrays, blocks_neg, n_loci)
        e_pos = boundary_locus_shares(region_arrays, r_pos, n_loci)
        e_neg = boundary_locus_shares(region_arrays, r_neg, n_loci)
        j_pos = _edge_locus_shares(
            calibration.sj_src_region, calibration.sj_dst_region, r_pos, n_reg, n_loci
        )
        j_neg = _edge_locus_shares(
            calibration.sj_src_region, calibration.sj_dst_region, r_neg, n_reg, n_loci
        )

        # Region RNA split by solved strand shares (fallback to unstranded when both strand fracs are 0)
        rna_r = np.asarray(calibration.count_rna_region, dtype=np.float64)
        fp_r = np.asarray(calibration.rna_pos_frac_region, dtype=np.float64)
        fn_r = np.asarray(calibration.rna_neg_frac_region, dtype=np.float64)
        fsum_r = fp_r + fn_r
        has_sf_r = fsum_r > 0.0
        w_pos_r = np.divide(fp_r, fsum_r, out=np.zeros_like(fp_r), where=has_sf_r)
        w_neg_r = np.divide(fn_r, fsum_r, out=np.zeros_like(fn_r), where=has_sf_r)
        rna_r_pos = np.where(has_sf_r, rna_r * w_pos_r, 0.0)
        rna_r_neg = np.where(has_sf_r, rna_r * w_neg_r, 0.0)
        rna_r_amb = np.where(has_sf_r, 0.0, rna_r)

        # Boundary unspliced + spliced RNA split by strand shares / flanking exon strand bits
        q_spl = np.asarray(calibration.boundary_spliced_mass_per_crossing, dtype=np.float64)
        spl_b = np.asarray(calibration.count_rna_spliced_boundary, dtype=np.float64)
        unspl_rna_b = (
            np.maximum(np.asarray(calibration.count_rna_boundary, dtype=np.float64) - spl_b, 0.0)
            * q
        )
        spl_mass_b = spl_b * q_spl
        fp_b = np.asarray(calibration.rna_pos_frac_boundary, dtype=np.float64)
        fn_b = np.asarray(calibration.rna_neg_frac_boundary, dtype=np.float64)
        fsum_b = fp_b + fn_b
        has_sf_b = fsum_b > 0.0
        w_pos_b = np.divide(fp_b, fsum_b, out=np.zeros_like(fp_b), where=has_sf_b)
        w_neg_b = np.divide(fn_b, fsum_b, out=np.zeros_like(fn_b), where=has_sf_b)
        rna_b_pos = np.where(has_sf_b, unspl_rna_b * w_pos_b, 0.0)
        rna_b_neg = np.where(has_sf_b, unspl_rna_b * w_neg_b, 0.0)
        rna_b_amb = np.where(has_sf_b, 0.0, unspl_rna_b)

        lo_b, hi_b = boundary_region_indices(np.asarray(region_arrays.ref_id))
        sig = np.asarray(region_arrays.signature)
        ex_pos_b = ((sig[lo_b] & BIT_EXON_POS) != 0) | ((sig[hi_b] & BIT_EXON_POS) != 0)
        ex_neg_b = ((sig[lo_b] & BIT_EXON_NEG) != 0) | ((sig[hi_b] & BIT_EXON_NEG) != 0)
        only_pos_b = ex_pos_b & ~ex_neg_b
        only_neg_b = ex_neg_b & ~ex_pos_b
        both_ex_b = ex_pos_b & ex_neg_b
        rna_b_pos = (
            rna_b_pos
            + np.where(only_pos_b, spl_mass_b, 0.0)
            + np.where(both_ex_b & has_sf_b, spl_mass_b * w_pos_b, 0.0)
        )
        rna_b_neg = (
            rna_b_neg
            + np.where(only_neg_b, spl_mass_b, 0.0)
            + np.where(both_ex_b & has_sf_b, spl_mass_b * w_neg_b, 0.0)
        )
        rna_b_amb = rna_b_amb + np.where(
            (~only_pos_b & ~only_neg_b) & ~(both_ex_b & has_sf_b), spl_mass_b, 0.0
        )

        # SJ conserved mass split by splice-junction genomic strand
        sj_mass = np.asarray(calibration.sj_conserved_mass, dtype=np.float64)
        if sj_strand is not None and sj_mass.size:
            ss = np.asarray(sj_strand, dtype=np.int8)
            sj_pos = np.where(ss == int(Strand.POS), sj_mass, 0.0)
            sj_neg = np.where(ss == int(Strand.NEG), sj_mass, 0.0)
            sj_amb = np.where((ss != int(Strand.POS)) & (ss != int(Strand.NEG)), sj_mass, 0.0)
            rna_sj_locus = (
                sum_by_locus(j_pos[0], j_pos[1], j_pos[2], sj_pos, n_loci)
                + sum_by_locus(j_neg[0], j_neg[1], j_neg[2], sj_neg, n_loci)
                + sum_by_locus(j_idx, j_lid, j_w, sj_amb, n_loci)
            )
        else:
            rna_sj_locus = sum_by_locus(j_idx, j_lid, j_w, sj_mass, n_loci)

        fragment_locus = (
            gdna_locus
            + sum_by_locus(r_pos[0], r_pos[1], r_pos[2], rna_r_pos, n_loci)
            + sum_by_locus(r_neg[0], r_neg[1], r_neg[2], rna_r_neg, n_loci)
            + by_region(rna_r_amb)
            + sum_by_locus(e_pos[0], e_pos[1], e_pos[2], rna_b_pos, n_loci)
            + sum_by_locus(e_neg[0], e_neg[1], e_neg[2], rna_b_neg, n_loci)
            + by_boundary(rna_b_amb)
            + rna_sj_locus
        )

    # the gDNA effective length: gDNA's conserved shares of the count's own objects at their efficiencies
    region_s = np.asarray(calibration.gdna_region_eff_len, dtype=np.float64)
    boundary_m = np.asarray(calibration.gdna_boundary_conserved_len, dtype=np.float64)
    c_region = np.asarray(calibration.gdna_capture_efficiency_region, dtype=np.float64)
    c_boundary = np.asarray(calibration.gdna_capture_efficiency_boundary, dtype=np.float64)
    eff_len = by_region(region_s * c_region) + by_boundary(boundary_m * c_boundary)

    return LocusPriors(
        gdna_count=gdna_locus,
        fragment_count=fragment_locus,
        # in canonical uncaptured-baseline units; no floor, because the EM reads a zero yield as "cannot emit"
        gdna_eff_len=eff_len,
    )


def intergenic_gdna_rate(calibration: "CalibrationResult", region_arrays: "RegionArrays") -> float:
    """``λ``, the gDNA rate at an intergenic place: fragments per start of the gDNA law, in the uncaptured-baseline
    unit every capture efficiency is read in, so it stands beside a locus's gDNA component, whose rate is its count over
    its capture-weighted length.

    Intergenic sequence is uncaptured, so its background rate is ``gdna_bulk_density``: the pooled intergenic rate
    ``(K_ig + ½) / E_ig``. When ``gdna_bulk_density`` is ``None``, falls back to the intergenic regions' gDNA count over
    their contained support.
    """
    if calibration.gdna_bulk_density is not None:
        return float(calibration.gdna_bulk_density)
    from .signature import RegionType, coarse_type_array

    intergenic = coarse_type_array(region_arrays.signature) == int(RegionType.INTERGENIC)
    support = float(np.asarray(calibration.gdna_region_eff_len, dtype=np.float64)[intergenic].sum())
    count = float(np.asarray(calibration.count_gdna_region, dtype=np.float64)[intergenic].sum())
    return count / support if support > 0.0 else 0.0


def apply_local_gdna_density(
    calibration: "CalibrationResult",
    region_arrays: "RegionArrays",
    multi_loci: "list[MultiLocus]",
    em_data,
    index,
    *,
    min_prior_strength: float = 10.0,
    min_tau2: float = 0.05,
) -> None:
    """Fold calibration's empirical-Bayes local block gDNA density ``log(eta_b)`` into ``em_data.gdna_log_liks``
    for heterogeneous multi-block loci (``#78``), conserving each locus's total capture-weighted gDNA effective length.

    For each multi-block locus ``L`` with blocks ``b`` having calibrated gDNA counts ``G_b`` and flat-density
    expectations ``mu_b = (G_L / L_L) * L_b``, the across-block Gamma-Poisson dispersion ``tau2`` is estimated by
    Pearson's method of moments: ``tau2 = (sum((G_b - mu_b)^2 / mu_b) - (B_live - 1)) / G_L``.

    * Uniform-gDNA loci (``tau2 <= min_tau2``), ``0%``-gDNA loci, and single-block loci keep ``eta_b == 1.0``
      identically (zero noise overfitting on flat fields).
    * Heterogeneous multi-block / fused mega loci (``tau2 > min_tau2``, e.g. CNV, capture heterogeneity, or
      ``#78`` multimapper bridges) shrink each block toward ``1.0`` with empirical-Bayes prior precision
      ``alpha_L = max(min_prior_strength, 1 / tau2)`` (clamped to ``[0.1, 10.0]`` and normalized within the locus
      so ``sum_b eta_b L_b == L_locus``), applied to every unspliced EM unit whose candidates lie in block ``b``.
    """
    n_loci = len(multi_loci)
    if n_loci == 0 or em_data.n_units == 0 or em_data.n_candidates == 0:
        return
    if not any(len(ml.loci) >= 2 for ml in multi_loci):
        return

    # Flatten every locus's blocks so region/boundary overlap shares match locus-level projection identically
    all_blocks: list[tuple[int, int, int, int]] = []
    block_locus_list: list[int] = []
    mb_locus_ids: set[int] = set()
    # Map (locus_id) -> list of (ref_id, start, end, block_id) for multi-block transcript lookup
    mb_blocks_by_locus: dict[int, list[tuple[int, int, int, int]]] = {}
    for ml in multi_loci:
        lid = int(ml.multi_locus_id)
        is_mb = len(ml.loci) >= 2
        if is_mb:
            mb_locus_ids.add(lid)
            mb_blocks_by_locus[lid] = []
        for blk in ml.loci:
            if blk.end <= blk.start:
                continue
            bid = len(all_blocks)
            tup = (int(blk.ref_id), int(blk.start), int(blk.end), bid)
            all_blocks.append(tup)
            block_locus_list.append(lid)
            if is_mb:
                mb_blocks_by_locus[lid].append(tup)
    n_blocks = len(all_blocks)
    if n_blocks == 0:
        return

    r_idx, r_bid, r_w = _blocks_region_shares(region_arrays, all_blocks, n_blocks)
    e_idx, e_bid, e_w = boundary_locus_shares(region_arrays, (r_idx, r_bid, r_w), n_blocks)

    q = np.asarray(calibration.boundary_mass_per_crossing, dtype=np.float64)
    gdna_boundary = np.asarray(calibration.count_gdna_boundary, dtype=np.float64) * q
    g_blk = sum_by_locus(r_idx, r_bid, r_w, calibration.count_gdna_region, n_blocks) + sum_by_locus(
        e_idx, e_bid, e_w, gdna_boundary, n_blocks
    )
    region_s = np.asarray(calibration.gdna_region_eff_len, dtype=np.float64)
    boundary_m = np.asarray(calibration.gdna_boundary_conserved_len, dtype=np.float64)
    c_region = np.asarray(calibration.gdna_capture_efficiency_region, dtype=np.float64)
    c_boundary = np.asarray(calibration.gdna_capture_efficiency_boundary, dtype=np.float64)
    l_blk = sum_by_locus(r_idx, r_bid, r_w, region_s * c_region, n_blocks) + sum_by_locus(
        e_idx, e_bid, e_w, boundary_m * c_boundary, n_blocks
    )

    block_locus = np.asarray(block_locus_list, dtype=np.int64)
    g_loc = np.bincount(block_locus, weights=g_blk, minlength=n_loci)
    l_loc = np.bincount(block_locus, weights=l_blk, minlength=n_loci)

    # Empirical-Bayes relative gDNA density per block via Gamma-Poisson method of moments,
    # normalized per locus to conserve L_locus; uniform loci (tau2 <= min_tau2) stay identically 1.0.
    block_log_eta = np.zeros(n_blocks, dtype=np.float64)
    any_nonzero = False
    for lid, b_list in mb_blocks_by_locus.items():
        if len(b_list) < 2:
            continue
        gl = float(g_loc[lid])
        ll = float(l_loc[lid])
        if gl <= 0.0 or ll <= 0.0:
            continue
        bids = np.array([t[3] for t in b_list], dtype=np.int64)
        gb = g_blk[bids]
        lb = l_blk[bids]
        mu = (gl / ll) * lb
        live = mu > 0.0
        n_live = int(np.count_nonzero(live))
        if n_live < 2:
            continue
        chi2 = float(np.sum(((gb[live] - mu[live]) ** 2) / mu[live]))
        tau2 = (chi2 - float(n_live - 1)) / gl
        if tau2 <= min_tau2:
            continue
        alpha_loc = max(min_prior_strength, 1.0 / tau2)
        eta = np.clip((gb + alpha_loc) / (mu + alpha_loc), 0.1, 10.0)
        denom = float(np.dot(eta, lb))
        if denom > 0.0:
            eta = eta * (ll / denom)
            log_eta = np.log(eta)
            if np.any(np.abs(log_eta) > 1e-9):
                block_log_eta[bids] = log_eta
                any_nonzero = True
    if not any_nonzero:
        return

    # Map every transcript in a multi-block locus to its containing block id
    t_block_id = np.full(int(index.num_transcripts), -1, dtype=np.int32)
    ref_cat = index.t_df["ref"].cat
    cat_to_rid = np.array(
        [index.ref_name_to_id.get(str(name), -1) for name in ref_cat.categories.values],
        dtype=np.int64,
    )
    t_rids = cat_to_rid[ref_cat.codes.values]
    t_starts = index.t_df["start"].to_numpy(np.int64)
    for ml in multi_loci:
        lid = int(ml.multi_locus_id)
        if lid not in mb_blocks_by_locus or len(mb_blocks_by_locus[lid]) < 2:
            continue
        # Group this locus's blocks by ref_id for O(log B) lookup
        by_ref: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        tmp_ref: dict[int, list[tuple[int, int, int]]] = {}
        for ref_id, bs, be, bid in mb_blocks_by_locus[lid]:
            tmp_ref.setdefault(ref_id, []).append((bs, be, bid))
        for ref_id, items in tmp_ref.items():
            items.sort()
            by_ref[ref_id] = (
                np.array([x[0] for x in items], dtype=np.int64),
                np.array([x[1] for x in items], dtype=np.int64),
                np.array([x[2] for x in items], dtype=np.int32),
            )
        t_idx = ml.transcript_indices
        tr = t_rids[t_idx]
        ts = t_starts[t_idx]
        for ref_id, (starts_arr, ends_arr, bids_arr) in by_ref.items():
            m = tr == ref_id
            if not np.any(m):
                continue
            pos = np.searchsorted(starts_arr, ts[m], side="right") - 1
            pos = np.clip(pos, 0, len(bids_arr) - 1)
            ok = (ts[m] >= starts_arr[pos]) & (ts[m] < ends_arr[pos])
            if np.any(ok):
                t_block_id[t_idx[m][ok]] = bids_arr[pos[ok]]

    # Chunked single-block check across non-empty EM units so peak transient RSS stays O(chunk)
    # (~20 MiB) instead of materializing a full O(n_candidates) int32 gather (~4+ GiB at 81M depth).
    offsets = em_data.offsets
    t_indices = em_data.t_indices
    gex = em_data.gdna_excluded
    gll = em_data.gdna_log_liks
    n_units = int(len(offsets) - 1)
    chunk_units = 250_000
    for u0 in range(0, n_units, chunk_units):
        u1 = min(u0 + chunk_units, n_units)
        off_c = np.asarray(offsets[u0 : u1 + 1], dtype=np.int64)
        c0 = int(off_c[0])
        c1 = int(off_c[-1])
        if c1 <= c0:
            continue
        nonempty = off_c[:-1] < off_c[1:]
        if not np.any(nonempty):
            continue
        ne_loc = np.flatnonzero(nonempty)
        s_ne = off_c[:-1][ne_loc] - c0
        cand_blocks = t_block_id[t_indices[c0:c1]]
        b_min = np.minimum.reduceat(cand_blocks, s_ne)
        b_max = np.maximum.reduceat(cand_blocks, s_ne)
        u_ne = u0 + ne_loc
        same_mb = (
            (b_min == b_max)
            & (b_min >= 0)
            & (gex[u_ne] == 0)
            & np.isfinite(gll[u_ne])
        )
        if np.any(same_mb):
            u_upd = u_ne[same_mb]
            shift = block_log_eta[b_min[same_mb]]
            gll[u_upd] = (gll[u_upd].astype(np.float64) + shift).astype(np.float32)


__all__ = [
    "LocusPriors",
    "apply_local_gdna_density",
    "assemble_priors",
    "intergenic_gdna_rate",
    "locus_strand_blocks",
]
