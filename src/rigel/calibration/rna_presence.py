"""The no-RNA hypothesis: how often an object of an annotation class holds RNA, per library (layer 5).

ψ's reference, Beta(½, ½), is a prior on how much of an object's unspliced count is RNA. It has a density, so it
cannot say "none": with nothing against it, an object that holds gDNA alone is read at a median short of 1, by an
amount that does not shrink with depth, and every such object leaks the same way. "Is there RNA here at all" is a
question of its own, asked before "how much", with two answers::

    no RNA    probability 1 − ε_c    every unspliced fragment of the object is gDNA: f_g = 1
    RNA       probability ε_c        the composition is ψ's, under its reference

ε_c is one number per annotation class ``c`` (:func:`presence_class`) per library: the fitted share of its eligible
objects with RNA detectable under the model. The two answers share every term of ψ (the strand term, the fitted gDNA
arm, an intron's abundance row, the delivered rows) and differ only in the prior on the composition, so "no RNA" is
one more cell of ψ's lattice at its
limit ``f_g = 1``, the atom, at the prior weight :func:`atom_log_odds` gives it (``native/psi_kernel.h``'s
``solve_slot``).

**Certification.** A spliced molecule is the proof that an object holds RNA, since gDNA cannot splice
(:func:`certified`). A certified object is never read as RNA-free: it has no atom, and it does not train ε, which is
therefore the rate among the objects nothing vouches for.

**The fit.** A sweep that holds every eligible slot's atom at even prior odds reads back the atom's posterior odds,
which are then the slot's Bayes factor ``B_i`` for "no RNA" against "RNA". Given those, a class's slots have the
likelihood ``Π_i (ε + (1 − ε)·B_i)``, and ε̂ is the mode of its posterior under one pseudo-slot on each side
(:func:`fit_presence`). The final sweep holds each slot's atom at its class's ε̂.

Three properties hold by construction. "No RNA" predicts an even strand split at every κ, so nothing in it reads the
strand protocol: at κ = ½ the two answers' strand terms are equal and the density terms decide alone. The atom's
likelihood carries the gDNA arm at the object's own density, so where the landscape holds little gDNA at that density
the arm weighs against it. And the atom is mass at ``f_g = 1`` and nowhere else, read by the median of the mixture: it
can only move an object toward gDNA, and it moves one to gDNA whole only where "no RNA" holds more than half of the
object's posterior.

Gate: ``tests/calibration/test_rna_presence.py``; in the solve, ``tests/calibration/test_no_rna_hypothesis.py``.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from ..config import CONSTANTS
from .intron_departure import mixture_score
from .numeric import bisect_to_adjacent
from .region_chain import REGION
from .signature import RegionType

if TYPE_CHECKING:
    from .region_chain import RegionChain
    from .region_geometry import RegionGeometry, RegionStatics

__all__ = ["atom_log_odds", "certified", "fit_presence", "presence_class"]


def _exonic_block(chain: RegionChain, statics: RegionStatics) -> np.ndarray:
    """``int64[n_slots]``: the exonic block each slot belongs to, or −1. A block is a run of exon regions joined by
    exon|exon boundaries, with those boundaries: the stretch of the chain a molecule of RNA can lie across without
    splicing or leaving the exons. A reference's first region has no slot to its left, so no block runs from one
    reference into the next."""
    is_region = np.asarray(chain.kind) == REGION
    left = np.asarray(chain.left, np.int64)
    right = np.asarray(chain.right, np.int64)
    member = is_region & (np.asarray(statics.region_type) == RegionType.EXON)
    boundary = np.flatnonzero(~is_region)
    member[boundary] = member[left[boundary]] & member[right[boundary]]
    starts = member & ~((left >= 0) & member[np.maximum(left, 0)])
    return np.where(member, np.cumsum(starts) - 1, -1)


def certified(chain: RegionChain, statics: RegionStatics, geometry: RegionGeometry) -> np.ndarray:
    """``bool[n_slots]``: whether a spliced molecule certifies that the slot holds RNA.

    * A molecule that crossed a boundary contiguously and spliced elsewhere (``spliced_count``) lay on both sides of
      it: it certifies the boundary and both regions the boundary joins.
    * A junction's flux at a boundary did not cross it. Its molecules' bodies lie on one side, in the region the
      junction leaves or enters: the flux of a junction whose low end is here (``sj_count_lo``) certifies the low
      neighbour, and that of one whose high end is here (``sj_count_hi``) the high one.
    * RNA crosses an exon|exon boundary freely, so an exon certified either way certifies its whole exonic block
      (:func:`_exonic_block`): every exon region of it and the boundaries inside it.

    The intron under a junction and the junction's own two boundaries are not certified by it: a spliced molecule
    says nothing of what was left unspliced there.
    """
    is_region = np.asarray(chain.kind) == REGION
    boundary = np.flatnonzero(~is_region)
    low = np.asarray(chain.left, np.int64)[boundary]
    high = np.asarray(chain.right, np.int64)[boundary]

    def held(counts) -> np.ndarray:
        return np.asarray(counts, np.float64).sum(axis=1)[boundary] > 0.0

    crossed = held(geometry.spliced_count)
    out = np.zeros(int(chain.n_slots), dtype=bool)
    out[boundary] = crossed
    # a region is the low neighbour of one boundary and the high neighbour of one, so neither index repeats
    out[low] |= crossed | held(geometry.sj_count_lo)
    out[high] |= crossed | held(geometry.sj_count_hi)
    block = _exonic_block(chain, statics)
    member = block >= 0
    block_certified = np.zeros(out.shape[0], dtype=bool)  # a block's id is below the slot count
    block_certified[block[member & out]] = True
    return out | (member & block_certified[np.maximum(block, 0)])


def presence_class(chain: RegionChain, statics: RegionStatics) -> np.ndarray:
    """``int64[n_slots]``: the class whose objects share one ε. It is the slot's annotation class, a region's type
    (:class:`~.signature.RegionType`) and at a boundary the unordered pair of types it joins, with the slots that
    admit RNA on both strands apart from those that admit one. The value is a key: equal for two slots of one class,
    and nothing else."""
    region_type = np.asarray(statics.region_type, np.int64)
    last = max(int(chain.n_slots) - 1, 0)
    low = region_type[np.clip(np.asarray(chain.left), 0, last)]
    high = region_type[np.clip(np.asarray(chain.right), 0, last)]
    # a pair's key lies above every region type's
    pair = len(RegionType) * (1 + np.minimum(low, high)) + np.maximum(low, high)
    both = np.asarray(statics.free_pos, bool) & np.asarray(statics.free_neg, bool)
    return 2 * np.where(np.asarray(chain.kind) == REGION, region_type, pair) + both


def fit_presence(label, eligible, log_odds) -> np.ndarray:
    """``float64[n_slots]``: each eligible slot's ε̂, its class's share of objects that hold RNA; 1 at every other
    slot, which has no atom.

    ``label`` is :func:`presence_class`. ``log_odds`` is each slot's log Bayes factor for "no RNA" against "RNA",
    ``log B_i``: the atom's log posterior odds from a sweep that held it at even prior odds. ``eligible`` marks the
    slots that train the fit and receive it; the caller's gate is a slot that admits RNA, holds a fragment and is not
    certified. A class's log posterior is::

        Σ_i log(ε + (1 − ε)·B_i) + m·log ε + m·log(1 − ε)

    with ``m`` pseudo-slots on each side (``CONSTANTS.calibration.presence_pseudo_slots``). Every term is the log of
    an affine function of ε, so the sum is concave and its slope falls from +∞ to −∞ across (0, 1): ε̂ is the slope's
    one root, found by bisection to adjacent floats. The pseudo-slots keep ε̂ off both ends, so the atom's odds are
    finite in a class whose every slot agrees.

    Every eligible slot trains the fit. Log odds of either infinity contribute their limiting score. A slot the
    sweep did not solve has no odds (``nan``), and an eligible one is refused.
    """
    label = np.asarray(label)
    log_odds = np.asarray(log_odds, np.float64)
    eligible = np.asarray(eligible, bool)
    if np.isnan(log_odds[eligible]).any():
        raise ValueError(
            f"{int(np.isnan(log_odds[eligible]).sum())} eligible slots have no odds: the sweep did not solve them, "
            "so the gate that called them eligible is not the sweep's"
        )
    pseudo = float(CONSTANTS.calibration.presence_pseudo_slots)
    presence = np.ones(label.shape[0])
    for q in np.unique(label[eligible]):
        at = np.flatnonzero(eligible & (label == q))
        # the mixture's two groups: "no RNA" at weight 1 − ε, "RNA" at ε, a slot's evidence for the second −log B_i
        evidence = -log_odds[at]

        def slope(eps: float) -> float:
            return float(mixture_score(evidence, eps).sum()) + pseudo / eps - pseudo / (1.0 - eps)

        lo, hi = bisect_to_adjacent(lambda eps: slope(eps) > 0.0, 0.0, 1.0)
        presence[at] = 0.5 * (lo + hi)
    return presence


def atom_log_odds(presence, lattice_step: float) -> np.ndarray:
    """Each slot's atom as the kernel takes it: the log prior odds of "no RNA", ``log((1 − ε)/ε)``, plus
    ``log(π/step)``; ``−inf``, no atom, where ε = 1.

    The second term puts the atom on the lattice's scale. Beta(½, ½) has the density ``√(f(1 − f))/π`` over
    ``λ = logit f``, so a lattice cell of width ``step`` holds the reference mass ``(step/π)·√(f(1 − f))``, of which ψ
    writes only ``√(f(1 − f))``. The lattice's cells together hold ε and the atom ``1 − ε``, so against ψ's cells the
    atom weighs ``((1 − ε)/ε)·(π/step)`` on the full domain. The kernel multiplies this weight by the fraction of
    the reference integral represented on its actual finite lattice.
    """
    presence = np.asarray(presence, np.float64)
    if not np.all((presence > 0.0) & (presence <= 1.0)):
        raise ValueError(
            "a class's share of objects that hold RNA lies in (0, 1]: at 0 no object of the class could hold RNA, "
            "which the fit's pseudo-slots never say"
        )
    out = np.full(presence.shape, -np.inf)
    held = presence < 1.0
    out[held] = np.log1p(-presence[held]) - np.log(presence[held]) + np.log(np.pi / lattice_step)
    return out
