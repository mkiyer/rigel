"""The no-RNA hypothesis: how often an object of an annotation class holds RNA, per library (layer 5).

ψ's reference, Beta(½, ½), is a prior on how much of an object's unspliced count is RNA. It has a density, so it
cannot represent "none": with nothing against it, an object that holds gDNA alone is read at a median short of 1, by an
amount that does not shrink with depth, and it is so for every such object. Whether there is RNA at all is a
separate question, decided before how much there is, between two hypotheses::

    no RNA    probability 1 − ε_c    every unspliced fragment of the object is gDNA: f_g = 1
    RNA       probability ε_c        the composition is ψ's, under its reference

ε_c is one number per annotation class ``c`` (:func:`presence_class`) per library: the fitted share of its eligible
objects with RNA detectable under the model. The two hypotheses share every term of ψ (the strand term, the fitted gDNA
arm, an intron's abundance row, the delivered rows) and differ only in the prior on the composition, so "no RNA" is
one more cell of ψ's lattice at its
limit ``f_g = 1``, the atom, at the prior weight :func:`atom_log_odds` gives it (``native/psi_kernel.h``'s
``solve_slot``).

**Certification.** A spliced molecule is the proof that an object holds RNA, since gDNA cannot splice
(:func:`certified`). A certified object is never read as RNA-free: it has no atom, and it does not train ε, which is
therefore the rate among the objects nothing certifies.

**The fit.** A sweep that holds every eligible slot's atom at even prior odds reads back the atom's posterior odds,
which are then the slot's Bayes factor ``B_i`` for "no RNA" against "RNA". Given those, a class's slots have the
likelihood ``Π_i (ε + (1 − ε)·B_i)``, and ε̂ is the mode of its posterior under one pseudo-slot on each side
(:func:`fit_presence`). The final sweep holds each slot's atom at its class's ε̂.

Three properties hold by construction. "No RNA" predicts an even strand split at every κ, so nothing in it reads the
strand protocol: at κ = ½ the two hypotheses' strand terms are equal and the density terms decide alone. The atom's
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
from .region_geometry import slot_signature
from .signature import BIT_EXON_NEG, BIT_EXON_POS, RegionType

if TYPE_CHECKING:
    from .region_chain import RegionChain
    from .region_geometry import RegionGeometry, RegionStatics

__all__ = [
    "atom_log_odds",
    "certified",
    "exonic_block",
    "exonic_blocks",
    "fit_presence",
    "presence_class",
]


def exonic_block(chain: RegionChain, exon: np.ndarray) -> np.ndarray:
    """``int64[n_slots]``: the exonic block of one strand each slot belongs to, or −1. ``exon`` marks the strand's exon
    regions. A block is a run of them joined by exon|exon boundaries, with those boundaries: the stretch of the chain a
    molecule of the strand's RNA can lie across without splicing or leaving the exons. A reference's first region has
    no slot to its left, so no block runs from one reference into the next."""
    is_region = np.asarray(chain.kind) == REGION
    member = is_region & exon
    # slots stand in genome order: a boundary's two regions are the slots beside it
    member[1:-1] |= ~is_region[1:-1] & member[:-2] & member[2:]
    starts = member.copy()
    starts[1:] &= ~member[:-1] | (np.asarray(chain.left)[1:] < 0)
    return np.where(member, np.cumsum(starts) - 1, -1)


def exonic_blocks(chain: RegionChain, signature: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The exonic blocks (:func:`exonic_block`) of the + strand and of the −, from each region's signature."""
    bits = slot_signature(chain, signature)
    return tuple(exonic_block(chain, (bits & bit) != 0) for bit in (BIT_EXON_POS, BIT_EXON_NEG))


def certified(
    chain: RegionChain,
    statics: RegionStatics,
    geometry: RegionGeometry,
    signature: np.ndarray,
    blocks: tuple[np.ndarray, np.ndarray] | None = None,
) -> np.ndarray:
    """``bool[n_slots]``: whether a spliced molecule certifies that the slot holds RNA. ``signature`` is each region's,
    and ``blocks`` the :func:`exonic_blocks` it makes, where the caller has them.

    * A molecule that crossed a boundary contiguously and spliced elsewhere (``spliced_count``) lay on both sides of
      it: it certifies the boundary and both regions the boundary joins.
    * A junction's flux at a boundary did not cross it. Its molecules' bodies lie on one side, in the region the
      junction leaves or enters: the flux of a junction whose low end is here (``sj_count_lo``) certifies the low
      neighbour, and that of one whose high end is here (``sj_count_hi``) the high one.
    * A strand's RNA crosses its own exon|exon boundaries freely, so an exon a molecule of the strand certifies
      certifies the strand's whole exonic block (:func:`exonic_block`): every exon region of it and the boundaries
      inside it, and no exon that only the other strand has. A junction's flux names its strand. A crossing is counted
      by the strand its read aligned to, so it is evidence for each strand that can cross there.

    The intron under a junction and the junction's own two boundaries are not certified by it: a spliced molecule
    carries no information on what was left unspliced there.
    """
    is_boundary = np.asarray(chain.kind) != REGION
    spliced = np.asarray(geometry.spliced_count, np.float64)
    crossed = is_boundary & (spliced[:, 0] + spliced[:, 1] > 0.0)

    def holding(across, leaves, enters) -> np.ndarray:
        # slots stand in genome order: a boundary's low neighbour is the slot before it and its high one the slot after
        out = across.copy()
        out[:-1] |= (across | leaves)[1:]
        out[1:] |= (across | enters)[:-1]
        return out

    out = holding(crossed, crossed, crossed)
    blocks = exonic_blocks(chain, signature) if blocks is None else blocks
    for column, (free, block) in enumerate(zip((statics.free_pos, statics.free_neg), blocks)):
        held = holding(
            crossed & np.asarray(free, bool),
            is_boundary & (np.asarray(geometry.route_rate_lo)[:, column] > 0.0),
            is_boundary & (np.asarray(geometry.route_rate_hi)[:, column] > 0.0),
        )
        out |= held
        member = np.flatnonzero(block >= 0)
        # a block's id is below the slot count
        block_certified = np.zeros(int(chain.n_slots), dtype=bool)
        block_certified[block[member[held[member]]]] = True
        out[member] |= block_certified[block[member]]
    return out


def presence_class(chain: RegionChain, statics: RegionStatics) -> np.ndarray:
    """``uint8[n_slots]``: the class whose objects share one ε. It is the slot's annotation class, a region's type
    (:class:`~.signature.RegionType`) and at a boundary the unordered pair of types it joins, with the slots that
    admit RNA on both strands apart from those that admit one. The value is a key: equal for two slots of one class,
    and nothing else."""
    region_type = np.asarray(statics.region_type, np.uint8)
    low = region_type.take(np.asarray(chain.left), mode="clip")
    high = region_type.take(np.asarray(chain.right), mode="clip")
    # a pair's key lies above every region type's
    pair = len(RegionType) * (1 + np.minimum(low, high)) + np.maximum(low, high)
    both = np.asarray(statics.free_pos, bool) & np.asarray(statics.free_neg, bool)
    return 2 * np.where(np.asarray(chain.kind) == REGION, region_type, pair) + both


def fit_presence(label, eligible, log_odds, offered=None) -> np.ndarray:
    """``float64[n_slots]``: each eligible slot's ε̂, its class's share of objects that hold RNA; 1 at every other
    slot, which has no atom.

    ``offered`` is each slot's chance that the hypothesis applies to it at all; without it that is 1 everywhere. Such a
    slot holds no RNA with the prior probability ``offered·(1 − ε)``. So it enters its class's fit with the Bayes factor
    ``offered·B + 1 − offered``, and its own ε is ``1 − offered·(1 − ε̂)``.

    ``label`` is :func:`presence_class`. ``log_odds`` is each slot's log Bayes factor for "no RNA" against "RNA",
    ``log B_i``: the atom's log posterior odds from a sweep that held it at even prior odds. ``eligible`` marks the
    slots that train the fit and receive it: those that admit RNA, hold a fragment, are not certified and are offered the
    hypothesis at all. A class's log posterior is::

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
    offered = np.ones(label.shape[0]) if offered is None else np.asarray(offered, np.float64)
    part = np.flatnonzero(eligible & (offered < 1.0))
    if part.size:
        with np.errstate(divide="ignore"):
            log_odds = log_odds.copy()
            log_odds[part] = np.logaddexp(
                np.log(offered[part]) + log_odds[part], np.log1p(-offered[part])
            )
    for q in np.unique(label[eligible]):
        at = np.flatnonzero(eligible & (label == q))
        # the mixture's two groups: "no RNA" at weight 1 − ε, "RNA" at ε, a slot's evidence for the second −log B_i
        score = mixture_score(-log_odds[at])

        def slope(eps: float) -> float:
            return float(score(eps).sum()) + pseudo / eps - pseudo / (1.0 - eps)

        lo, hi = bisect_to_adjacent(lambda eps: slope(eps) > 0.0, 0.0, 1.0)
        presence[at] = 0.5 * (lo + hi)
    presence[part] = 1.0 - offered[part] * (1.0 - presence[part])
    return presence


def atom_log_odds(presence) -> np.ndarray:
    """Each slot's atom as the kernel takes it: the log prior odds of "no RNA", ``log((1 − ε)/ε)``; ``−inf``, no atom,
    where ε = 1. The kernel weighs it against the reference's own integral over the lattice it is given."""
    presence = np.asarray(presence, np.float64)
    if not np.all((presence > 0.0) & (presence <= 1.0)):
        raise ValueError(
            "a class's share of objects that hold RNA lies in (0, 1]: at 0 no object of the class could hold RNA, "
            "which the fit's pseudo-slots rule out"
        )
    out = np.full(presence.shape, -np.inf)
    held = presence < 1.0
    out[held] = np.log1p(-presence[held]) - np.log(presence[held])
    return out
