"""What a slot's spliced fragments leave room for among its unspliced ones (layer 5).

An unspliced fragment of RNA and one of gDNA look alike. But RNA that lies where a molecule can splice leaves spliced
fragments too, and gDNA leaves none. So a slot is read against the junctions beside it: if all its unspliced fragments
were RNA, how many spliced ones would lie there (``foretold``), and how many fragments bear RNA out (``seen``)?

* **In an exon** the junctions are those a molecule leaves its exonic block by (:func:`~.rna_presence.exonic_block`),
  at either end. RNA is borne out by the fragments spliced there. It is borne out too by the introns beyond them: RNA
  left unspliced crosses the exon as densely as the introns beside it, so fragments no denser than the thinner of the two
  sides' introns need no splice. Where an intron is too short to hold a fragment, those that cross into it say how dense.
* **Off the exons**, in an intron and where one meets an exon, unspliced RNA is what was left of molecules most of which
  were spliced past the slot. It is borne out by the fragments spliced across it.

Of the RNA whose span covers a junction any share may be spliced there, all shares alike beforehand: the solve holds
RNA beyond what is borne out to be less likely in proportion, and says nothing of RNA short of it (``splice_row`` in
``native/solve_kernel.cpp``). An RNA with no junction says nothing either way, so a slot on which an annotated
transcript of one exon lies has no witness. Where both strands may hold RNA the slot takes the strand whose RNA is the
better borne out, for all of it may be of that strand.

Gate: ``tests/calibration/test_splice_witness.py``.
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

__all__ = ["splice_witness"]


def _ratio(count, opportunity) -> np.ndarray:
    return np.divide(count, opportunity, out=np.zeros(np.shape(count)), where=opportunity > 0.0)


def _block_ends(block, ends, flux, room, density, n_blocks):
    """What the junctions at one side of each exonic block say of it: the fragments spliced there, the least room a
    junction there has, and the density of the densest intron it opens on (``-inf`` where no junction does)."""
    at = block[ends]
    spliced = np.bincount(at, flux, minlength=n_blocks)
    least = np.full(n_blocks, np.inf)
    np.minimum.at(least, at, room)
    beyond = np.full(n_blocks, -np.inf)
    np.maximum.at(beyond, at, density)
    return spliced, np.where(np.isfinite(least), least, 0.0), beyond


def splice_witness(
    chain: RegionChain,
    statics: RegionStatics,
    geometry: RegionGeometry,
    region_arrays: RegionArrays,
    sj: SpliceJunctionGeometry,
    junction_count: np.ndarray,
    rna_fl_pmf: np.ndarray,
    blocks: tuple[np.ndarray, np.ndarray] | None = None,
) -> np.ndarray:
    """``float64[n_slots, 2]``: per slot, the fragments that bear RNA out there (``seen``) and the spliced ones its
    unspliced fragments foretell if all of them are RNA (``foretold``); ``(0, 0)`` where no junction can speak.

    ``junction_count`` is each junction's spliced fragments and ``rna_fl_pmf`` the RNA fragment length law. A junction's
    room is its crossing opportunity (:func:`~.effective_length.crossing_eff_length`), in the units of the slots' own
    RNA opportunity, so a density of unspliced RNA times the room is the spliced fragments it foretells. ``blocks`` are the
    strands' :func:`~.rna_presence.exonic_blocks`, where the caller has them."""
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
    free_pos, free_neg = np.asarray(statics.free_pos, bool), np.asarray(statics.free_neg, bool)
    blocks = exonic_blocks(chain, region_arrays.signature) if blocks is None else blocks
    strands = zip((Strand.POS, Strand.NEG), (free_pos, free_neg), blocks)
    # a slot that holds no fragment foretells none, and one that admits no strand holds no RNA
    at = np.flatnonzero((count > 0.0) & (free_pos | free_neg))
    here = is_region[at]
    # the region a slot is, or the lower of the two a boundary joins; and the upper
    low = np.where(here, obj[at], obj[np.asarray(chain.left, np.int64)[at]])
    high = np.where(here, obj[at], obj[np.asarray(chain.right, np.int64)[at]])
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

    # what is foretold over what bears RNA out, on the strand where it is least
    excess = np.full(at.size, np.inf)
    rows = np.zeros((at.size, 2))
    for column, (strand, free, block) in enumerate(strands):
        mine = np.flatnonzero((np.asarray(sj.strand) == np.int8(strand)) & (room > 0.0))
        lo, hi, f, r = source[mine], target[mine], flux[mine], room[mine]

        # off the exons: the junctions whose intron covers the slot, a region from its first to its last base, and one
        # that leaves from a region's upper end covers the boundary there
        def covering(value):
            total = np.zeros(n_regions + 1)
            np.add.at(total, lo + 1, value)
            np.add.at(total, hi, -value)
            return np.cumsum(total)[low] + np.where(
                here, 0.0, np.bincount(lo, value, n_regions)[low]
            )

        seen = covering(f)
        foretold = density * _ratio(covering(r), covering(np.ones(mine.size)))

        n_blocks = int(block.max(initial=-1)) + 1
        if n_blocks:
            outer = block[slot_of[lo]] != block[slot_of[hi]]
            sides = [
                _block_ends(block, slot_of[ends[on]], f[on], r[on], dense[mine][on], n_blocks)
                for ends, dense in zip((lo, hi), beyond)
                for on in (outer & (block[slot_of[ends]] >= 0),)
            ]
            ends_room = sides[0][1] + sides[1][1]
            passing = np.minimum(*(np.where(s[2] >= 0.0, s[2], np.inf) for s in sides))
            borne = (
                sides[0][0] + sides[1][0] + np.where(np.isfinite(passing), passing, 0.0) * ends_room
            )
            block = block[at]
            exonic = block >= 0
            seen = np.where(exonic, borne[block], seen)
            foretold = np.where(exonic, density * ends_room[block], foretold)
            alone = np.asarray(region_arrays.one_exon)[:, column]
            foretold = np.where(exonic & alone[low] & alone[high], 0.0, foretold)

        least = np.where(free[at], foretold / (seen + 1.0), np.inf)
        better = least < excess
        excess[better] = least[better]
        rows[better, 0], rows[better, 1] = seen[better], foretold[better]
    spoken = rows[:, 1] > 0.0
    out[at[spoken]] = rows[spoken]
    return out
