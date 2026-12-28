"""How many of an exon's unspliced fragments can be RNA, given the fragments that are spliced beside it (layer 5).

An unspliced fragment of RNA and one of gDNA look alike. But RNA of an exon is spliced to other exons, and gDNA is not. So
an exon is read against the junctions a molecule leaves its exonic block by (:func:`~.rna_presence.exonic_block`), at
either end: if all its unspliced fragments were RNA, how many spliced ones would be expected there (``expected``), and how
many fragments support RNA (``seen``)?

RNA is supported by the fragments spliced there, and by the introns beyond. RNA left unspliced crosses the exon as densely
as the introns beside it, so fragments no denser than the less dense of the two sides' introns need no splice. Where an
intron is too short to hold a fragment, those that cross into it give its density. The RNA of the other strand supports
an exon in the same way where that strand is open to RNA and has no exon: it is unspliced there, and as dense as in the
regions that bound the exonic block, as far as the strand is open in them too.

Of the RNA whose span covers a junction any share may be spliced there, all shares alike beforehand: the solve holds RNA
beyond what is supported to be less likely in proportion, and is indifferent to RNA short of it (``splice_row`` in
``native/solve_kernel.cpp``). This compares an exon with junctions that its RNA need not use: a transcript may begin
inside the last exon, or at a first exon that the annotation lacks. Such RNA leaves no splice either. So a missing splice
is a sign of gDNA only as far as gDNA can be there in that amount, which without capture it cannot, and it counts at that
chance (``calibrate._SweepInputs.capture_weight``). Nothing is concluded where an annotated transcript of one exon lies, for its RNA has no
junction. Where both strands may hold RNA the slot takes the strand whose RNA is the better supported, for all of it may
be of that strand.

An intron is not read so. What lies in it is unspliced there whether it is RNA or gDNA, and a transcript that keeps the
intron leaves no splice across it.

Gate: ``tests/calibration/test_splice_evidence.py``.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..types import Strand
from .effective_length import crossing_eff_length
from .region_chain import REGION
from .region_geometry import region_gdna_geometry
from .rna_presence import exonic_blocks
from .signature import RegionType, coarse_type_array

if TYPE_CHECKING:
    from .region_arrays import RegionArrays
    from .region_chain import RegionChain
    from .region_geometry import RegionGeometry, RegionStatics
    from .splice_graph import SpliceJunctionGeometry

__all__ = ["splice_evidence"]


def _ratio(count, opportunity) -> np.ndarray:
    return np.divide(count, opportunity, out=np.zeros(np.shape(count)), where=opportunity > 0.0)


def _block_ends(block, ends, flux, room, density, n_blocks):
    """The evidence of the junctions at one side of each exonic block: the fragments spliced there, the least room a
    junction there has, and the density of the densest intron it opens on (``-inf`` where no junction does)."""
    at = block[ends]
    spliced = np.bincount(at, flux, minlength=n_blocks)
    least = np.full(n_blocks, np.inf)
    np.minimum.at(least, at, room)
    beyond = np.full(n_blocks, -np.inf)
    np.maximum.at(beyond, at, density)
    return spliced, np.where(np.isfinite(least), least, 0.0), beyond


def _beside(chain, block, opens, count, opportunity) -> np.ndarray:
    """Per exonic block, the unspliced density right beyond it, at the less dense of its ends where the other strand, which
    ``opens`` marks, is open to RNA there too; ``inf`` where it is at neither. A region too short to hold a fragment is
    read at the block's edge."""
    left, right = np.asarray(chain.left, np.int64), np.asarray(chain.right, np.int64)
    first = np.flatnonzero((block >= 0) & (np.r_[-1, block[:-1]] != block))
    last = np.flatnonzero((block >= 0) & (np.r_[block[1:], -1] != block))
    least = np.full(first.size, np.inf)
    for end, step in ((first, left), (last, right)):
        edge = step[end]
        region = np.where(edge >= 0, step[edge], -1)
        there = (region >= 0) & opens[region]
        read = np.where(opportunity[region] > 0.0, region, edge)[there]
        least[there] = np.minimum(least[there], _ratio(count[read], opportunity[read]))
    return least


def splice_evidence(
    chain: RegionChain,
    statics: RegionStatics,
    geometry: RegionGeometry,
    region_arrays: RegionArrays,
    sj: SpliceJunctionGeometry,
    junction_count: np.ndarray,
    rna_fl_pmf: np.ndarray,
    blocks: tuple[np.ndarray, np.ndarray] | None = None,
) -> np.ndarray:
    """``float64[n_slots, 2]``: per slot, the fragments that support RNA there (``seen``) and the spliced ones its
    unspliced fragments lead to expect if all of them are RNA (``expected``); ``(0, 0)`` off the exons, and in those that
    have no junction.

    ``junction_count`` is each junction's spliced fragments and ``rna_fl_pmf`` the RNA fragment length law. A junction's
    room is its crossing opportunity (:func:`~.effective_length.crossing_eff_length`), in the units of the slots' own
    RNA opportunity, so a density of unspliced RNA times the room is the spliced fragments it leads to expect. ``blocks``
    are the strands' :func:`~.rna_presence.exonic_blocks`, where the caller has them."""
    out = np.zeros((int(chain.n_slots), 2))
    if int(sj.n_sj) == 0:
        return out
    is_region = np.asarray(chain.kind) == REGION
    obj = np.asarray(chain.obj_idx, np.int64)
    n_regions = int(chain.n_regions_total)
    slot_of = np.empty(n_regions, np.int64)
    slot_of[obj[is_region]] = np.flatnonzero(is_region)
    count, _ = region_gdna_geometry(geometry)
    opportunity = np.asarray(geometry.eff_rna, np.float64)
    blocks = exonic_blocks(chain, region_arrays.signature) if blocks is None else blocks
    # a slot that holds no fragment leads to expect none
    at = np.flatnonzero((count > 0.0) & ((blocks[0] >= 0) | (blocks[1] >= 0)))
    here = is_region[at]
    # the region a slot is, or the lower of the two a boundary joins
    low = np.where(here, obj[at], obj[np.asarray(chain.left, np.int64)[at]])
    density = _ratio(count[at], opportunity[at])

    source, target = np.asarray(sj.src_region, np.int64), np.asarray(sj.dst_region, np.int64)
    flux = np.asarray(junction_count, np.float64)
    room = np.asarray(crossing_eff_length(rna_fl_pmf, sj.reach_lo, sj.reach_hi), np.float64)
    # the unspliced density over the introns that each junction's own intron holds
    intron = coarse_type_array(region_arrays.signature) == RegionType.INTRON
    held = np.zeros((2, n_regions + 1))
    for total, value in zip(held, (count, opportunity)):
        np.cumsum(np.where(intron, value[slot_of], 0.0), out=total[1:])
    inside = held[:, target] - held[:, source + 1]
    # seen from its source and from its destination
    beyond = [
        np.where(inside[1] > 0.0, _ratio(*inside), _ratio(count[edge], opportunity[edge]))
        for edge in (slot_of[source] + 1, slot_of[target] - 1)
    ]

    # what is expected over what supports RNA, on the strand where it is least
    opens = [np.asarray(free, bool) for free in (statics.free_pos, statics.free_neg)]
    excess = np.full(at.size, np.inf)
    for column, (strand, block) in enumerate(zip((Strand.POS, Strand.NEG), blocks)):
        mine = np.flatnonzero((np.asarray(sj.strand) == np.int8(strand)) & (room > 0.0))
        n_blocks = int(block.max(initial=-1)) + 1
        if not n_blocks:
            continue
        lo, hi, f, r = slot_of[source[mine]], slot_of[target[mine]], flux[mine], room[mine]
        outer = block[lo] != block[hi]
        sides = [
            _block_ends(block, ends[on], f[on], r[on], open_on[mine][on], n_blocks)
            for ends, open_on in zip((lo, hi), beyond)
            for on in (outer & (block[ends] >= 0),)
        ]
        ends_room = sides[0][1] + sides[1][1]
        passing = np.minimum(*(np.where(s[2] >= 0.0, s[2], np.inf) for s in sides))
        # the other strand's RNA, where that strand has no exon
        other = opens[1 - column][at] & (blocks[1 - column][at] < 0)
        beside = np.maximum(passing, _beside(chain, block, opens[1 - column], count, opportunity))
        block = block[at]
        unspliced = np.minimum(np.where(other, beside[block], passing[block]), density)
        seen = sides[0][0][block] + sides[1][0][block] + unspliced * ends_room[block]
        alone = np.where(
            here, region_arrays.one_exon[low, column], region_arrays.one_exon_cut[low, column]
        )
        expected = np.where(alone, 0.0, density * ends_room[block])
        least = np.where(block >= 0, expected / (seen + 1.0), np.inf)
        better = least < excess
        excess[better] = least[better]
        out[at[better], 0] = np.where(expected > 0.0, seen, 0.0)[better]
        out[at[better], 1] = expected[better]
    return out
