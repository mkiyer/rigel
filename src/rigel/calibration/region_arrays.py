"""Sorted region geometry, the region-to-boundary index mapping, and the observable genome over both (layer 1).

:class:`RegionArrays` is a per-reference CSR view of the region table, sorted by ``(ref_id, start)``, carrying each
region's signature and the index's unobservable mask. :func:`region_right_boundary` and
:func:`boundary_region_indices` map regions to contiguous boundaries. The observable-genome readers cut each region at
the mask (:func:`observable_pieces`) and give each boundary's bases to the nearest masked base
(:func:`boundary_reaches`) and each reference's maximal observable runs (:func:`observable_stretches`); with nothing
masked they are the regions, unbounded reaches and the references themselves.

A contiguous boundary lies between two adjacent regions, so a reference with ``k`` regions owns ``k - 1`` of them and
the boundary axis is derivable from ``ref_id`` alone. That rests on boundary ids being assigned per reference in
genomic order, the order adjacent same-reference pairs appear in the sorted table;
:func:`~rigel.calibration.region_chain.build_region_chain` derives the same numbering from the payload's CSR offsets,
and the two must stay equal.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Mapping

import numpy as np
import pandas as pd

from ..types import Strand

__all__ = [
    "RegionArrays",
    "boundary_reaches",
    "boundary_region_indices",
    "observable_length",
    "observable_pieces",
    "observable_stretches",
    "overlapping_region_runs",
    "region_right_boundary",
]


@dataclass(frozen=True, slots=True)
class RegionArrays:
    """Per-reference-CSR view of the region table.

    Rows are sorted by ``(ref_id, start)``, so each reference's rows are contiguous and ascending; the slice
    ``[ref_offsets[r]:ref_offsets[r + 1]]`` is one reference's regions, which tile it.
    """

    ref_id: np.ndarray  # int32, (R,)
    start: np.ndarray  # int64, (R,)
    end: np.ndarray  # int64, (R,)
    signature: np.ndarray  # uint8, (R,)
    region_size_bp: np.ndarray  # float64, (R,) — end - start
    ref_offsets: np.ndarray  # int32, (n_refs + 1,)
    n_refs: int
    #: int64[M, 3] — the index's unobservable mask in this frame's reference ids, ``(ref_id, start, end)`` runs, merged
    #: and ascending by reference then start (`rigel.observable`); empty for a partition built by hand.
    unobservable: np.ndarray = field(default_factory=lambda: np.zeros((0, 3), dtype=np.int64))
    #: bool[R, 2] — whether an annotated transcript of one exon lies on the region, on the plus and on the minus strand:
    #: RNA that has no junction to splice at. ``None`` for a partition built by hand: none does.
    one_exon: np.ndarray | None = None
    #: bool[R, 2] — whether one of them crosses the cut at the region's upper end.
    one_exon_cut: np.ndarray | None = None
    #: int64[P] each — every region cut at the mask into its observable pieces (:func:`observable_pieces`), cut once
    #: when the frame is built, so every reader of the observable genome reads one cut.
    piece_region: np.ndarray = field(init=False, repr=False, compare=False)
    piece_len: np.ndarray = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        region, length = _cut_at_mask(
            self.start, self.end, self.ref_offsets, self.n_refs, self.unobservable
        )
        for name in ("one_exon", "one_exon_cut"):
            if getattr(self, name) is None:
                object.__setattr__(self, name, np.zeros((self.n_regions, 2), dtype=bool))
        object.__setattr__(self, "piece_region", region)
        object.__setattr__(self, "piece_len", length)

    @property
    def n_regions(self) -> int:
        return int(self.start.shape[0])

    @property
    def n_boundaries(self) -> int:
        return int(np.maximum(np.diff(self.ref_offsets) - 1, 0).sum())

    @classmethod
    def from_index(cls, index) -> "RegionArrays":
        """Build the geometry for the partition the scanner deposits into.

        It reads the same frame as :func:`~rigel.calibration.splice_graph.build_region_partition_arrays` through one
        accessor, so the calibration geometry cannot address a different partition than the payload.
        """
        arrays = cls.from_frame(index.regions_df, index.ref_name_to_id, index.unobservable_df)
        one_exon, one_exon_cut = _one_exon(arrays, index.t_df, index.ref_name_to_id)
        return replace(arrays, one_exon=one_exon, one_exon_cut=one_exon_cut)

    @classmethod
    def from_frame(
        cls,
        region_df: pd.DataFrame,
        ref_name_to_id: Mapping[str, int],
        unobservable: pd.DataFrame | None = None,
    ) -> "RegionArrays":
        """Build from a partition frame directly, for tests that construct a partition by hand.

        *unobservable* is the mask's frame (``ref, start, end``); ``None`` means nothing is masked. Production uses
        :meth:`from_index`."""
        if "signature" not in region_df.columns:
            raise ValueError(
                "RegionArrays.from_frame: region_df is missing the 'signature' "
                "column. Rebuild the index against the current schema."
            )
        n_refs = len(ref_name_to_id)
        ref_id = _ref_ids(region_df, ref_name_to_id)
        order = np.lexsort((region_df["start"].to_numpy(), ref_id))
        ref_id = ref_id[order]
        start = region_df["start"].to_numpy().astype(np.int64, copy=False)[order]
        end = region_df["end"].to_numpy().astype(np.int64, copy=False)[order]
        counts = np.bincount(ref_id, minlength=n_refs).astype(np.int32, copy=False)
        ref_offsets = np.empty(n_refs + 1, dtype=np.int32)
        ref_offsets[0] = 0
        np.cumsum(counts, out=ref_offsets[1:])
        return cls(
            ref_id=ref_id,
            start=start,
            end=end,
            signature=region_df["signature"].to_numpy().astype(np.uint8, copy=False)[order],
            region_size_bp=(end - start).astype(np.float64, copy=False),
            ref_offsets=ref_offsets,
            n_refs=n_refs,
            unobservable=_mask_from_frame(unobservable, ref_name_to_id),
        )


def _one_exon(
    arrays: RegionArrays, transcripts: pd.DataFrame, ref_name_to_id: Mapping[str, int]
) -> tuple[np.ndarray, np.ndarray]:
    """``bool[R, 2]`` twice — by strand, whether an annotated transcript of one exon covers each region, and whether one
    crosses the cut at its upper end: the same transcript on both sides, not one that ends where another begins. The
    partition is cut at every transcript's ends, so a region lies in one whole or not at all."""
    alone = transcripts[transcripts["is_single_exon"] & ~transcripts["is_synthetic"]]
    ref = alone["ref"].map(ref_name_to_id).to_numpy(np.int64)
    # one axis over every reference: a reference's bases lie past those of the ones before it
    size = 1 + int(max(arrays.end.max(initial=0), alone["end"].max() if len(alone) else 0))
    at = arrays.ref_id.astype(np.int64) * size + arrays.start
    first = np.searchsorted(at, ref * size + alone["start"].to_numpy(np.int64))
    last = np.searchsorted(at, ref * size + alone["end"].to_numpy(np.int64))
    strand = alone["strand"].to_numpy()

    def held(stop: np.ndarray) -> np.ndarray:
        out = np.zeros((arrays.n_regions, 2), dtype=bool)
        for column, sign in enumerate((Strand.POS, Strand.NEG)):
            mine = strand == int(sign)
            begun = np.zeros(arrays.n_regions + 1, dtype=np.int64)
            np.add.at(begun, first[mine], 1)
            np.add.at(begun, stop[mine], -1)
            out[:, column] = np.cumsum(begun[:-1]) > 0
        return out

    # the last region of a transcript is covered, and the cut at its end is not crossed
    return held(last), held(last - 1)


def _ref_ids(region_df: pd.DataFrame, ref_name_to_id: Mapping[str, int]) -> np.ndarray:
    """``int32[R]`` — each region row's reference id; a reference the map does not carry is refused."""
    ref_id = region_df["ref_name"].map(ref_name_to_id).to_numpy()
    if np.any(pd.isna(ref_id)):
        unknown = region_df.loc[pd.isna(ref_id), "ref_name"].unique().tolist()
        raise ValueError(
            f"RegionArrays.from_frame: region_df references {sorted(unknown)} "
            f"which are not in ref_name_to_id. Rebuild the index."
        )
    return ref_id.astype(np.int32, copy=False)


def _mask_from_frame(
    unobservable: pd.DataFrame | None, ref_name_to_id: Mapping[str, int]
) -> np.ndarray:
    """``int64[M, 3]`` — the mask's ``(ref_id, start, end)`` runs, ascending by reference then start; empty when nothing
    is masked."""
    if unobservable is None or not len(unobservable):
        return np.zeros((0, 3), dtype=np.int64)
    mask_ref = unobservable["ref"].astype(str).map(ref_name_to_id)
    if mask_ref.isna().any():
        unknown = sorted(unobservable.loc[mask_ref.isna(), "ref"].astype(str).unique())
        raise ValueError(
            f"RegionArrays.from_frame: the unobservable mask names {unknown}, which are not in "
            "ref_name_to_id. Rebuild the index."
        )
    mask = np.stack(
        [
            mask_ref.to_numpy(np.int64),
            unobservable["start"].to_numpy(np.int64),
            unobservable["end"].to_numpy(np.int64),
        ],
        axis=1,
    )
    mask = mask[np.lexsort((mask[:, 1], mask[:, 0]))]
    if np.any(mask[:, 1] < 0) or np.any(mask[:, 1] >= mask[:, 2]):
        raise ValueError(
            "RegionArrays.from_frame: unobservable mask contains empty or negative interval. "
            "Rebuild the index."
        )
    if mask.shape[0] > 1:
        same_ref = mask[1:, 0] == mask[:-1, 0]
        if np.any(same_ref & (mask[1:, 1] < mask[:-1, 2])):
            raise ValueError(
                "RegionArrays.from_frame: unobservable mask contains overlapping runs. "
                "Rebuild the index."
            )
    return mask


# ---------------------------------------------------------------------------
# Region ↔ contiguous-boundary index mapping
# ---------------------------------------------------------------------------


def region_right_boundary(ref_id: np.ndarray) -> np.ndarray:
    """``int64[N]`` — the contiguous boundary right of each region, ``-1`` at a reference's last region.

    Regions ``r`` and ``r + 1`` share a boundary exactly when they are in the same reference, so the
    boundary axis is the run of adjacent same-reference pairs, numbered in region order. A reference
    with one region owns no boundary; an empty reference contributes nothing.

    ``ref_id`` must be grouped, all of a reference's regions contiguous, which :class:`RegionArrays` guarantees by
    sorting on ``(ref_id, start)``. Ungrouped input would make boundaries that straddle references, so it raises.
    """
    ref = np.asarray(ref_id)
    n = int(ref.shape[0])
    out = np.full(n, -1, dtype=np.int64)
    if n < 2:
        return out
    same = ref[:-1] == ref[1:]
    # grouped ⇔ each reference's rows form one run ⇔ the number of runs equals the number of distinct references
    if int((~same).sum()) + 1 != int(np.unique(ref).shape[0]):
        raise ValueError(
            "ref_id is not grouped: each reference's regions must be contiguous. Build the geometry "
            "with RegionArrays.from_index / from_frame, which sorts on (ref_id, start)."
        )
    out[:-1][same] = np.arange(int(same.sum()), dtype=np.int64)
    return out


def boundary_region_indices(ref_id: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """``(lo_region, hi_region)`` — the two regions contiguous boundary ``e`` lies between, each ``int64[E]``.

    The exact inverse of :func:`region_right_boundary`. ``hi_region == lo_region + 1`` always, and
    both are in the same reference by construction — there is no terminal case and no ``-1``.
    """
    right = region_right_boundary(ref_id)
    lo = np.flatnonzero(right >= 0).astype(np.int64)
    return lo, lo + 1


def overlapping_region_runs(
    ref_id: np.ndarray,
    start: np.ndarray,
    end: np.ndarray,
    region_start: np.ndarray,
    region_end: np.ndarray,
    ref_offsets: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """``(lo, hi)`` per interval — the run of partition regions ``[lo, hi)`` that ``[start, end)`` overlaps.

    The regions tile each reference in order, so an interval overlaps one contiguous run of them: the
    first region ending after ``start`` through the last starting before ``end``. ``hi <= lo`` means the
    interval overlaps nothing. An interval whose ``ref_id`` is negative (a reference the partition does
    not carry) returns ``lo = hi = 0``. One ``searchsorted`` per reference present, not per interval.
    """
    ref_id = np.asarray(ref_id, dtype=np.int64)
    start = np.asarray(start, dtype=np.int64)
    end = np.asarray(end, dtype=np.int64)
    region_start = np.asarray(region_start, dtype=np.int64)
    region_end = np.asarray(region_end, dtype=np.int64)
    ref_offsets = np.asarray(ref_offsets, dtype=np.int64)
    lo = np.zeros(ref_id.shape[0], dtype=np.int64)
    hi = np.zeros(ref_id.shape[0], dtype=np.int64)
    for r in np.unique(ref_id[ref_id >= 0]):
        rows = np.flatnonzero(ref_id == r)
        lo0, hi0 = int(ref_offsets[r]), int(ref_offsets[r + 1])
        lo[rows] = lo0 + np.searchsorted(region_end[lo0:hi0], start[rows], side="right")
        hi[rows] = lo0 + np.searchsorted(region_start[lo0:hi0], end[rows], side="left")
    return lo, hi


# ---------------------------------------------------------------------------
# The observable genome over the partition
# ---------------------------------------------------------------------------


def _mask_runs(mask: np.ndarray, ref: int) -> tuple[np.ndarray, np.ndarray]:
    """``(starts, ends)`` — reference *ref*'s masked runs, ascending (merged, so the ends ascend too)."""
    lo, hi = np.searchsorted(mask[:, 0], [ref, ref + 1])
    return mask[lo:hi, 1], mask[lo:hi, 2]


def _cut_at_mask(start, end, ref_offsets, n_refs: int, mask) -> tuple[np.ndarray, np.ndarray]:
    """The cut :func:`observable_pieces` returns, from the frame's own arrays (it runs while the frame is built)."""
    regions, lengths = [], []
    for r in range(n_refs):
        lo, hi = int(ref_offsets[r]), int(ref_offsets[r + 1])
        if hi <= lo:
            continue
        ms, me = _mask_runs(mask, r)
        if ms.size == 0:
            regions.append(np.arange(lo, hi, dtype=np.int64))
            lengths.append(end[lo:hi] - start[lo:hi])
            continue
        bounds = np.concatenate([start[lo:hi], end[hi - 1 : hi]])
        cuts = np.unique(np.concatenate([bounds, ms, me]))
        cuts = cuts[(cuts >= bounds[0]) & (cuts <= bounds[-1])]
        a, b = cuts[:-1], cuts[1:]
        j = np.searchsorted(ms, a, side="right") - 1
        masked = (j >= 0) & (a < me[np.maximum(j, 0)])
        keep = ~masked
        regions.append(lo + np.searchsorted(bounds, a[keep], side="right") - 1)
        lengths.append(b[keep] - a[keep])
    if not regions:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    return (
        np.concatenate(regions).astype(np.int64, copy=False),
        np.concatenate(lengths).astype(np.int64, copy=False),
    )


def observable_pieces(region_arrays: RegionArrays) -> tuple[np.ndarray, np.ndarray]:
    """``(piece_region, piece_len)`` int64 — every region cut at the mask into its observable pieces, in region order.

    A region with no masked base is one piece, itself; one wholly masked has none. A piece is a maximal run of
    observable bases inside one region, so a fragment contained in a region and touching no masked base lies in
    exactly one of its pieces. Cut once, when the frame is built.
    """
    return region_arrays.piece_region, region_arrays.piece_len


def observable_length(region_arrays: RegionArrays) -> np.ndarray:
    """``float64[R]`` — each region's observable bases: its length less its masked bases."""
    piece_region, piece_len = observable_pieces(region_arrays)
    return np.bincount(
        piece_region, weights=piece_len.astype(np.float64), minlength=region_arrays.n_regions
    )


def boundary_reaches(region_arrays: RegionArrays, lo: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """``(reach_lo, reach_hi)`` float64[E] — the bases from each contiguous boundary to the nearest masked base on its
    left and on its right, within its reference: 0 where the base beside the boundary is masked, ``inf`` where no
    masked base lies on that side, so gDNA's template runs on as it does with nothing masked. ``lo`` is each
    boundary's left region, :func:`boundary_region_indices`'s first array."""
    ra = region_arrays
    x = ra.end[lo]
    reach_lo = np.full(lo.shape[0], np.inf)
    reach_hi = np.full(lo.shape[0], np.inf)
    ref = ra.ref_id[lo]
    for r in np.unique(ref):
        ms, me = _mask_runs(ra.unobservable, int(r))
        if ms.size == 0:
            continue
        rows = np.flatnonzero(ref == r)
        xr = x[rows]
        # the last run that starts left of the boundary: the boundary's left base is masked iff it reaches it
        j = np.searchsorted(ms, xr, side="left") - 1
        has = j >= 0
        reach_lo[rows[has]] = xr[has] - np.minimum(me[j[has]], xr[has])
        # the first run that ends right of the boundary: the boundary's right base is masked iff it starts at or
        # before it
        k = np.searchsorted(me, xr, side="right")
        has = k < ms.size
        reach_hi[rows[has]] = np.maximum(ms[k[has]], xr[has]) - xr[has]
    return reach_lo, reach_hi


def observable_stretches(region_arrays: RegionArrays) -> np.ndarray:
    """``int64[S]`` — the lengths of every reference's maximal observable runs: each reference cut at the mask, gDNA's
    templates. With nothing masked, the references' lengths."""
    ra = region_arrays
    out = []
    for r in range(ra.n_refs):
        lo, hi = int(ra.ref_offsets[r]), int(ra.ref_offsets[r + 1])
        if hi <= lo:
            continue
        ref_start, ref_end = int(ra.start[lo]), int(ra.end[hi - 1])
        ms, me = _mask_runs(ra.unobservable, r)
        if ms.size:
            ms = np.clip(ms, ref_start, ref_end)
            me = np.clip(me, ref_start, ref_end)
            keep = me > ms
            ms, me = ms[keep], me[keep]
        # a stretch runs from the reference's start, or a masked run's end, to the next masked run's start, or the
        # reference's end; a masked run at either end leaves an empty one there
        starts = np.concatenate([[ref_start], me])
        ends = np.concatenate([ms, [ref_end]])
        lengths = ends - starts
        out.append(lengths[lengths > 0])
    return np.concatenate(out).astype(np.int64) if out else np.zeros(0, dtype=np.int64)
