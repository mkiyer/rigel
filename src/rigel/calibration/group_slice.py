"""Per-group calibration slicing and merging for multi-genome indexes (layer 7, assemble).

When an index declares several reference groups (``rigel index --ref-groups``), each stands for a genome of its own. Its
gDNA background, landscape, exon test, capture response and junction cap are calibrated on its own references alone, so
a genome the library holds little of, or nothing, cannot bias another's.

A group that holds fragments but too little sequence between genes to read a background from borrows one
(:func:`anchored_groups`): it is calibrated together with the groups that have one, as if it had been put into their
group, and only its own objects are read off that calibration. The others' calibrations are not touched.

A locus can join groups, by fragments that fit both, and has one gDNA rate. :class:`GroupRates` holds what the groups'
rates differ by, for gDNA's term at each place and for the locus's gDNA length alike.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from ..config import CONSTANTS
from ..scan_payload import AccumulatorPayload, DeferredFragments, OnePlaceShares
from .region_arrays import RegionArrays, observable_pieces, region_right_boundary
from .result import CalibrationResult, _BOUNDARY_ARRAYS, _REGION_ARRAYS, _SJ_ARRAYS
from .signature import RegionType, coarse_type_array
from .splice_graph import SpliceJunctionGeometry

if TYPE_CHECKING:
    from ..index import TranscriptIndex


class GroupIndexView:
    """Read-only view of a ``TranscriptIndex`` restricted to a subset of references."""

    def __init__(
        self,
        index: "TranscriptIndex",
        ref_ids: np.ndarray,
    ) -> None:
        self._full = index
        ref_ids = np.asarray(ref_ids, dtype=np.int64)
        self.ref_ids = ref_ids
        self.ref_names = [index.ref_names[int(r)] for r in ref_ids]
        self.ref_name_to_id = {name: i for i, name in enumerate(self.ref_names)}
        self.ref_lengths = {name: index.ref_lengths[name] for name in self.ref_names}

        ref_map = np.full(len(index.ref_names), -1, dtype=np.int64)
        ref_map[ref_ids] = np.arange(ref_ids.size, dtype=np.int64)

        full_t_refs = index.t_df["ref"].astype(str).to_numpy()
        full_t_rid = np.array([index.ref_name_to_id[r] for r in full_t_refs], dtype=np.int64)
        t_indices = np.flatnonzero(ref_map[full_t_rid] >= 0)
        self.t_indices = t_indices

        t_df = index.t_df.iloc[t_indices].copy().reset_index(drop=True)
        t_df["t_index"] = np.arange(len(t_df), dtype=np.int32)
        if len(t_df):
            t_df["g_index"] = pd.factorize(t_df["g_index"], sort=True)[0].astype(np.int32)
            self.num_genes = int(t_df["g_index"].max()) + 1
        else:
            t_df["g_index"] = np.zeros(0, dtype=np.int32)
            self.num_genes = 0
        self.t_df = t_df
        self.num_transcripts = len(t_df)

        unobs = index.unobservable_df
        if unobs is not None and len(unobs):
            keep_u = unobs["ref"].astype(str).isin(self.ref_name_to_id)
            self.unobservable_df = unobs.loc[keep_u].reset_index(drop=True)
        else:
            self.unobservable_df = unobs

        self._exon_csr_cache: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None = None

    def build_exon_csr(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        if self._exon_csr_cache is not None:
            return self._exon_csr_cache
        full_off, full_sta, full_end, full_cum = self._full.build_exon_csr()
        t_idx = self.t_indices
        n_t = int(t_idx.size)
        if n_t == 0:
            empty = np.zeros(0, dtype=np.int32)
            self._exon_csr_cache = (np.zeros(1, dtype=np.int32), empty, empty, empty)
            return self._exon_csr_cache
        counts = (full_off[t_idx + 1] - full_off[t_idx]).astype(np.int64)
        new_off = np.zeros(n_t + 1, dtype=np.int32)
        np.cumsum(counts, out=new_off[1:])
        total = int(new_off[-1])
        if total == 0:
            empty = np.zeros(0, dtype=np.int32)
            self._exon_csr_cache = (new_off, empty, empty, empty)
            return self._exon_csr_cache
        starts_base = np.repeat(full_off[t_idx].astype(np.int64), counts)
        local_idx = np.arange(total, dtype=np.int64) - np.repeat(
            new_off[:-1].astype(np.int64), counts
        )
        take = starts_base + local_idx
        self._exon_csr_cache = (
            new_off,
            np.ascontiguousarray(full_sta[take], dtype=np.int32),
            np.ascontiguousarray(full_end[take], dtype=np.int32),
            np.ascontiguousarray(full_cum[take], dtype=np.int32),
        )
        return self._exon_csr_cache


@dataclass(frozen=True, slots=True)
class GroupSlice:
    """Calibration's inputs on some of the references, and where each object of theirs lies on the full index."""

    ref_ids: np.ndarray
    region_indices: np.ndarray
    boundary_indices: np.ndarray
    sj_indices: np.ndarray
    t_indices: np.ndarray
    payload: AccumulatorPayload
    region_arrays: RegionArrays
    sj: SpliceJunctionGeometry
    boundary_flags: np.ndarray
    index_view: GroupIndexView
    n_deposited: int


def _gather_ref_runs(offsets: np.ndarray, ref_ids: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(flat_indices, new_offsets)`` for concatenating ``[offsets[r], offsets[r+1])`` over ``ref_ids``."""
    offsets = np.asarray(offsets, dtype=np.int64)
    starts = offsets[ref_ids]
    counts = offsets[ref_ids + 1] - starts
    new_off = np.zeros(ref_ids.size + 1, dtype=np.int64)
    np.cumsum(counts, out=new_off[1:])
    total = int(new_off[-1])
    if total == 0:
        return np.zeros(0, dtype=np.int64), new_off
    idx = np.repeat(starts, counts) + (
        np.arange(total, dtype=np.int64) - np.repeat(new_off[:-1], counts)
    )
    return idx, new_off


def _slice_region_arrays(
    region_arrays: RegionArrays, ref_ids: np.ndarray
) -> tuple[RegionArrays, np.ndarray, np.ndarray]:
    """Slice ``RegionArrays`` to ``ref_ids``; returns ``(ra_sub, region_indices, reg_map)``."""
    ref_ids = np.asarray(ref_ids, dtype=np.int64)
    ref_map = np.full(region_arrays.n_refs, -1, dtype=np.int64)
    ref_map[ref_ids] = np.arange(ref_ids.size, dtype=np.int64)

    reg_idx, new_ref_off = _gather_ref_runs(region_arrays.ref_offsets, ref_ids)
    reg_map = np.full(region_arrays.n_regions, -1, dtype=np.int64)
    reg_map[reg_idx] = np.arange(reg_idx.size, dtype=np.int64)

    unobs = region_arrays.unobservable
    if unobs.shape[0] > 0:
        u_local = ref_map[unobs[:, 0]]
        keep_u = u_local >= 0
        unobs_sub = unobs[keep_u].copy()
        unobs_sub[:, 0] = u_local[keep_u]
    else:
        unobs_sub = unobs[:0].copy()

    ra_sub = RegionArrays(
        ref_id=ref_map[region_arrays.ref_id[reg_idx]].astype(np.int32),
        start=region_arrays.start[reg_idx],
        end=region_arrays.end[reg_idx],
        signature=region_arrays.signature[reg_idx],
        region_size_bp=region_arrays.region_size_bp[reg_idx],
        ref_offsets=new_ref_off.astype(np.int32),
        n_refs=int(ref_ids.size),
        unobservable=unobs_sub,
        one_exon=region_arrays.one_exon[reg_idx],
        one_exon_cut=region_arrays.one_exon_cut[reg_idx],
    )
    return ra_sub, reg_idx, reg_map


def slice_group_subset(
    index: "TranscriptIndex",
    region_arrays: RegionArrays,
    ref_ids: np.ndarray,
) -> tuple[GroupIndexView, RegionArrays]:
    """Slice ``index`` and ``region_arrays`` to a non-empty subset of canonical reference ids."""
    ref_ids = np.asarray(ref_ids, dtype=np.int64)
    ra_sub, _, _ = _slice_region_arrays(region_arrays, ref_ids)
    return GroupIndexView(index, ref_ids), ra_sub


def active_group_ref_ids(
    payload: AccumulatorPayload,
    index: "TranscriptIndex",
    region_arrays: RegionArrays,
) -> np.ndarray | None:
    """Canonical ``ref_ids`` of groups holding at least one deposited fragment, or ``None`` when all
    (or zero) groups are active and no subsetting is needed."""
    n_groups = len(index.group_names)
    if n_groups <= 1:
        return None
    starts = np.asarray(payload.region_start_count, dtype=np.int64).sum(axis=1)
    ref_ids_per_region = np.asarray(region_arrays.ref_id, dtype=np.int64)
    group_per_region = index.ref_group_ids[ref_ids_per_region]
    by_group = np.bincount(group_per_region, weights=starts, minlength=n_groups)
    active = np.flatnonzero(by_group > 0)
    if active.size == 0 or active.size == n_groups:
        return None
    return np.flatnonzero(np.isin(index.ref_group_ids, active))


def slice_references(
    payload: AccumulatorPayload,
    index: "TranscriptIndex",
    region_arrays: RegionArrays,
    sj: SpliceJunctionGeometry,
    boundary_flags: np.ndarray,
    ref_ids: np.ndarray,
) -> GroupSlice:
    """Calibration's inputs on the references ``ref_ids``, ascending, as one self-contained :class:`GroupSlice`."""
    boundary_flags = np.asarray(boundary_flags, dtype=np.uint16)
    ra_g, reg_idx, reg_map = _slice_region_arrays(region_arrays, ref_ids)
    bound_idx, ref_bound_off_g = _gather_ref_runs(payload.ref_region_bound_offsets, ref_ids)
    _, ref_reg_off_g = _gather_ref_runs(payload.ref_region_offsets, ref_ids)
    bnd_idx, ref_bnd_off_g = _gather_ref_runs(payload.ref_boundary_offsets, ref_ids)
    sj_idx, ref_sj_off_g = _gather_ref_runs(payload.ref_sj_offsets, ref_ids)

    ig = payload.intergenic_fragments
    if ig.shape[0] > 0:
        local_r = reg_map[ig[:, 0]]
        keep_ig = local_r >= 0
        ig_g = ig[keep_ig].copy()
        ig_g[:, 0] = local_r[keep_ig].astype(np.int32)
    else:
        ig_g = ig[:0].copy()

    one_place_g = None
    if payload.one_place is not None:
        op = payload.one_place
        one_place_g = OnePlaceShares(
            region_contained_count=op.region_contained_count[reg_idx],
            boundary_unspliced_mass=op.boundary_unspliced_mass[bnd_idx],
            boundary_spliced_mass=op.boundary_spliced_mass[bnd_idx],
            sj_mass=op.sj_mass[sj_idx],
        )

    reg_start_g = payload.region_start_count[reg_idx]
    n_deposited_g = int(np.asarray(reg_start_g, dtype=np.int64).sum())

    payload_g = AccumulatorPayload(
        region_bounds=payload.region_bounds[bound_idx],
        ref_region_bound_offsets=ref_bound_off_g,
        ref_region_offsets=ref_reg_off_g,
        ref_boundary_offsets=ref_bnd_off_g,
        ref_sj_offsets=ref_sj_off_g,
        region_contained_count=payload.region_contained_count[reg_idx],
        region_start_count=reg_start_g,
        boundary_unspliced_count=payload.boundary_unspliced_count[bnd_idx],
        boundary_unspliced_inv_length_sum=payload.boundary_unspliced_inv_length_sum[bnd_idx],
        boundary_unspliced_mass=payload.boundary_unspliced_mass[bnd_idx],
        boundary_spliced_count=payload.boundary_spliced_count[bnd_idx],
        boundary_spliced_mass=payload.boundary_spliced_mass[bnd_idx],
        sj_count=payload.sj_count[sj_idx],
        sj_inv_length_sum=payload.sj_inv_length_sum[sj_idx],
        sj_mass=payload.sj_mass[sj_idx],
        pool_lengths=payload.pool_lengths,
        intergenic_fragments=ig_g,
        deposited_lengths=payload.deposited_lengths,
        deferred=DeferredFragments.empty(),
        gap_resolution=payload.gap_resolution,
        qc=dataclasses.replace(
            payload.qc,
            deposited=n_deposited_g,
            deferred_undetermined_gap=0,
            deferred_multiple_placements=0,
        ),
        max_length=payload.max_length,
        n_refs=int(ref_ids.size),
        mismatches=payload.mismatches,
        aligned_bases=payload.aligned_bases,
        graph_hash=None,
        drain=payload.drain,
        one_place=one_place_g,
    )

    sj_g = SpliceJunctionGeometry(
        src_region=reg_map[sj.src_region[sj_idx]],
        dst_region=reg_map[sj.dst_region[sj_idx]],
        strand=sj.strand[sj_idx],
        reach_lo=sj.reach_lo[sj_idx],
        reach_hi=sj.reach_hi[sj_idx],
    )

    idx_view = GroupIndexView(index, ref_ids)
    return GroupSlice(
        ref_ids=ref_ids,
        region_indices=reg_idx,
        boundary_indices=bnd_idx,
        sj_indices=sj_idx,
        t_indices=idx_view.t_indices,
        payload=payload_g,
        region_arrays=ra_g,
        sj=sj_g,
        boundary_flags=boundary_flags[bnd_idx],
        index_view=idx_view,
        n_deposited=n_deposited_g,
    )


def intergenic_evidence(
    calibration: CalibrationResult, region_arrays: RegionArrays, longest_fragment: int
) -> tuple[float, float, float]:
    """``(K, E, E_all)``: the gDNA fragments counted between genes and the starts they had there, over the regions with a
    stretch no shorter than the longest fragment; and the starts over all of them. What lies in a shorter region can all
    be RNA that runs past a gene."""
    eff = np.asarray(calibration.gdna_region_eff_len, dtype=np.float64)
    between = coarse_type_array(region_arrays.signature) == int(RegionType.INTERGENIC)
    longest = np.zeros(eff.size, dtype=np.int64)
    np.maximum.at(longest, *observable_pieces(region_arrays))
    far = between & (longest >= longest_fragment)
    count = np.asarray(calibration.count_gdna_region, dtype=np.float64)
    return float(count[far].sum()), float(eff[far].sum()), float(eff[between].sum())


def anchored_groups(evidence: list[tuple[float, float, float]]) -> np.ndarray:
    """``bool`` for each present group: whether it can read a gDNA background of its own, by every group's
    :func:`intergenic_evidence`.

    A background rate ``(K + ½) / E`` rests on the half fragment alone where no more than that was found or is to be
    expected, and on a short ``E`` the half is a high rate, by which RNA is taken for gDNA. So a group is anchored that
    counts half a fragment of gDNA or more away from its genes: that is its answer, however little the others hold. One
    that counts less is anchored where as much is to be expected at the rate of all the groups together,
    ``E · (ΣK + ½) / ΣE``: that nothing was found is its answer too. The group with the most sequence between genes has
    no better one to borrow from, and always is."""
    shape = CONSTANTS.calibration.background_rate_shape
    k, e, e_all = (np.array(x, dtype=np.float64) for x in zip(*evidence, strict=True))
    expected = e * (k.sum() + shape) / max(e.sum(), CONSTANTS.calibration.opportunity_floor)
    anchored = np.maximum(k, expected) >= shape
    anchored[int(np.argmax(e_all))] = True
    return anchored


def merge_calibration_results(
    slices: list[GroupSlice],
    results: list[CalibrationResult],
    region_arrays: RegionArrays,
    junctions: SpliceJunctionGeometry,
    lead: int,
) -> CalibrationResult:
    """The slices' results on the full index's three object axes. Where several slices hold an object the last counts.
    The library's scalars are those of slice ``lead``, all of them, so that they describe one calibration, except the
    densities, which are read off the merged objects."""
    sizes = (region_arrays.n_regions, region_arrays.n_boundaries, junctions.n_sj)
    merged: dict[str, np.ndarray] = {}
    for names, n, at in zip(
        (
            (*_REGION_ARRAYS, "gdna_capture_resolved_region"),
            _BOUNDARY_ARRAYS,
            (*_SJ_ARRAYS, "sj_eff_len"),
        ),
        sizes,
        ("region_indices", "boundary_indices", "sj_indices"),
        strict=True,
    ):
        for name in names:
            parts = [np.asarray(getattr(r, name)) for r in results]
            # every reference lies in a slice, so every object is written
            merged[name] = np.empty(int(n), dtype=np.result_type(*parts))
            for s, part in zip(slices, parts, strict=True):
                merged[name][getattr(s, at)] = part

    mass = float(merged["count_gdna_region"].sum() + merged["count_gdna_boundary"].sum())
    support = float(merged["gdna_region_eff_len"].sum() + merged["gdna_boundary_eff_len"].sum())
    return dataclasses.replace(
        results[lead],
        **merged,
        sj_src_region=np.asarray(junctions.src_region, dtype=np.int64),
        sj_dst_region=np.asarray(junctions.dst_region, dtype=np.int64),
        gdna_density_global=mass / support if support > 0.0 else 0.0,
        n_regions=int(sizes[0]),
        n_boundaries=int(sizes[1]),
        n_sj=int(sizes[2]),
    )


def merge_place_efficiencies(
    slices: list[GroupSlice],
    per_group: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]],
    region_arrays: RegionArrays,
    junctions: SpliceJunctionGeometry,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Assemble global ``place_efficiencies`` arrays from per-group tuples."""
    n_regions = int(region_arrays.n_regions)
    n_boundaries = int(region_arrays.n_boundaries)
    n_sj = int(junctions.n_sj)

    c_region = np.ones(n_regions, dtype=np.float64)
    c_boundary = np.ones(n_boundaries, dtype=np.float64)
    c_sj = np.ones(n_sj, dtype=np.float64)
    c_sj_crossing = np.ones(n_sj, dtype=np.float64)
    for s, (cr, cb, cs, cx, _, _) in zip(slices, per_group, strict=True):
        c_region[s.region_indices] = cr
        c_boundary[s.boundary_indices] = cb
        c_sj[s.sj_indices] = cs
        c_sj_crossing[s.sj_indices] = cx

    right_of = region_right_boundary(np.asarray(region_arrays.ref_id))
    src = np.asarray(junctions.src_region, dtype=np.int64)
    dst = np.asarray(junctions.dst_region, dtype=np.int64)
    low, high = right_of[src], right_of[dst - 1]
    return c_region, c_boundary, c_sj, c_sj_crossing, low, high


@dataclass(frozen=True, slots=True)
class GroupRates:
    """What the groups' calibrations give the scorer, the priors and the locus EM beside the merged result.

    A locus's gDNA has one rate, in units of the group with the highest background, ``anchor_rate``. ``ref_weight`` is
    each reference's group's rate over it, 0 in a group without gDNA, and multiplies gDNA's likelihood at a place there, a
    place between genes included, and its length there. ``place_efficiencies`` are
    ``capture_eff_length.place_efficiencies``' arrays, each group's under its own junction cap.
    """

    ref_group_ids: np.ndarray
    place_efficiencies: tuple
    anchor_rate: float
    ref_weight: np.ndarray

    @classmethod
    def of(cls, ref_group_ids, place_efficiencies, group_rates) -> "GroupRates":
        rates = np.asarray(group_rates, dtype=np.float64)
        anchor = float(rates.max(initial=0.0))
        # no group has gDNA: none differs from another
        weight = rates / anchor if anchor > 0.0 else np.ones_like(rates)
        group = np.asarray(ref_group_ids, dtype=np.int64)
        return cls(group, place_efficiencies, anchor, weight[group])

    @property
    def log_ref_weight(self) -> np.ndarray:
        """float64[n_refs]: the log of ``ref_weight``, ``-inf`` at 0."""
        out = np.full(self.ref_weight.shape, -np.inf)
        return np.log(self.ref_weight, out=out, where=self.ref_weight > 0.0)


__all__ = [
    "GroupIndexView",
    "GroupRates",
    "GroupSlice",
    "active_group_ref_ids",
    "anchored_groups",
    "intergenic_evidence",
    "merge_calibration_results",
    "merge_place_efficiencies",
    "slice_group_subset",
    "slice_references",
]
