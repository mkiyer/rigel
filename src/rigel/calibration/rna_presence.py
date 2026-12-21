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
from ..native import negbin_rows
from ..types import Strand
from .effective_length import crossing_eff_length
from .intron_departure import mixture_score
from .numeric import bisect_to_adjacent
from .region_chain import REGION
from .signature import RegionType
from .splice_graph import (
    FLAG_JUNCTION,
    FLAG_TERMINUS,
    FLAG_TES_NEG,
    FLAG_TES_POS,
    FLAG_TSS_NEG,
    FLAG_TSS_POS,
)

if TYPE_CHECKING:
    from .gdna_density import BackgroundLaw
    from .region_chain import RegionChain
    from .region_geometry import RegionGeometry, RegionStatics
    from .splice_graph import SpliceJunctionGeometry

__all__ = ["atom_log_odds", "certified", "fit_presence", "presence_class", "sj_flux_table"]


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


def _certified_exonic_block(chain: RegionChain, statics: RegionStatics) -> np.ndarray:
    """``int64[n_slots]``: contiguous exonic runs for transitive RNA certification, stopping at any
    exon|exon boundary carrying a transcript terminus or splice junction flag so an expressed
    isoform on one side never transitively strips the no-RNA hypothesis from a silent sub-region
    or uncrossed exon|exon boundary on the other."""
    is_region = np.asarray(chain.kind) == REGION
    left = np.asarray(chain.left, np.int64)
    right = np.asarray(chain.right, np.int64)
    flags = np.asarray(statics.boundary_flags, np.uint16)
    member = is_region & (np.asarray(statics.region_type) == RegionType.EXON)
    boundary = np.flatnonzero(~is_region)
    barrier = (flags[boundary] & np.uint16(FLAG_TERMINUS | FLAG_JUNCTION)) != 0
    member[boundary] = member[left[boundary]] & member[right[boundary]] & ~barrier
    starts = member & ~((left >= 0) & member[np.maximum(left, 0)])
    return np.where(member, np.cumsum(starts) - 1, -1)


def certified(
    chain: RegionChain,
    statics: RegionStatics,
    geometry: RegionGeometry,
    *,
    sj_flux: np.ndarray | None = None,
    captured_regime: bool = False,
    strand_live: bool = True,
) -> np.ndarray:
    """``bool[n_slots]``: whether a spliced molecule certifies that the slot holds RNA.

    * A molecule that crossed a boundary contiguously and spliced elsewhere (``spliced_count``) lay on both sides of
      it: it certifies the boundary and both regions the boundary joins.
    * A junction's flux at a boundary did not cross it. Its molecules' bodies lie on one side, in the region the
      junction leaves or enters: the flux of a junction whose low end is here (``sj_count_lo``) certifies the low
      neighbour, and that of one whose high end is here (``sj_count_hi``) the high one.
    * Outside a captured gDNA regime (or on strand-resolved single-strand slots), RNA crosses an exon|exon boundary
      freely, so an exon certified either way certifies its whole exonic block (:func:`_exonic_block`).
    * In a verified ``captured_regime`` on slots lacking strand discrimination (unstranded libraries or both-strand
      ambiguous slots), transitive block certification stops at flagged terminus/junction exon|exon boundaries unless
      the block's spliced flux accounts for at least 5% of expected mature flux, and trace local spliced flux
      (``W_J < 0.02 * scale``) keeps the no-RNA atom active so 1–5 stray spliced reads on a pure-gDNA exon cannot
      strip its ``f_g = 1`` hypothesis.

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
    direct = np.zeros(int(chain.n_slots), dtype=bool)
    direct[boundary] = crossed
    # a region is the low neighbour of one boundary and the high neighbour of one, so neither index repeats
    direct[low] |= crossed | held(geometry.sj_count_lo)
    direct[high] |= crossed | held(geometry.sj_count_hi)

    # Full block certification (default for non-captured libraries and strand-resolved single-strand slots).
    block_full = _exonic_block(chain, statics)
    mem_full = block_full >= 0
    bc_full = np.zeros(direct.shape[0], dtype=bool)
    bc_full[block_full[mem_full & direct]] = True
    cert_full = direct | (mem_full & bc_full[np.maximum(block_full, 0)])

    if not captured_regime:
        return cert_full

    # On slots lacking strand discrimination inside a verified captured gDNA regime, gate certification
    # statistically so trace spliced counts (e.g. 1-5 reads on a 10k-read pure-DNA exon) or flagged
    # terminus/junction exon|exon boundaries on silent sub-regions keep the no-RNA atom active.
    fp = np.asarray(statics.free_pos, dtype=bool)
    fn = np.asarray(statics.free_neg, dtype=bool)
    no_strand = np.ones(direct.shape[0], dtype=bool) if not strand_live else (fp & fn)

    block_strict = _certified_exonic_block(chain, statics)
    mem_strict = block_strict >= 0
    bc_strict = np.zeros(direct.shape[0], dtype=bool)
    bc_strict[block_strict[mem_strict & direct]] = True
    cert_strict = direct | (mem_strict & bc_strict[np.maximum(block_strict, 0)])

    if sj_flux is not None:
        w_j = np.asarray(sj_flux[:, 0], dtype=np.float64)
        scale = np.asarray(sj_flux[:, 1], dtype=np.float64)
        n_u = np.asarray(geometry.unspliced_count, dtype=np.float64).sum(axis=1)
        spl_b = np.asarray(geometry.spliced_count, dtype=np.float64).sum(axis=1)
        has_scale = scale > 0.0

        # Exon regions: require substantial spliced flux (>= 5% of expected mature flux and >= 3 spliced reads)
        # to strip the no-RNA atom or certify across terminus/junction exon|exon boundaries.
        strong_ex = is_region & cert_full & has_scale & (w_j >= np.maximum(3.0, 0.05 * scale))
        cert_strict |= strong_ex
        trace_ex = is_region & has_scale & (w_j < np.maximum(3.0, 0.05 * scale))
        cert_strict &= ~trace_ex

        # EXON|EXON and other boundaries: directly observe local spliced crossings `spl_b` at the exact same
        # coordinate and capture efficiency as `n_u`. Never strip the no-RNA atom from a boundary whose local
        # spliced crossings are < 5% of unspliced mass (or < 3 reads).
        is_bnd = ~is_region
        weak_bnd = is_bnd & (spl_b < np.maximum(3.0, 0.05 * n_u))
        cert_strict &= ~weak_bnd

        # G3 both-strand exon regions where scale == 0 (one strand single-exon, opposite strand multi-exon):
        # if local spliced reads + block W_J are < 5% of n_u, keep the no-RNA atom active so a handful of
        # opposite-strand spliced reads cannot strip the atom from a high-depth pure-DNA single-exon gene.
        g3_no_scale = is_region & (fp & fn) & ~has_scale & (w_j < np.maximum(3.0, 0.05 * n_u))
        cert_strict &= ~g3_no_scale

    return np.where(no_strand, cert_strict, cert_full)


def _group_median(keys: np.ndarray, vals: np.ndarray, n_groups: int) -> np.ndarray:
    """Exact per-group median of positive ``vals`` indexed by ``keys in [0, n_groups)``; 0 for empty groups."""
    out = np.zeros(n_groups, dtype=np.float64)
    if keys.size == 0:
        return out
    order = np.lexsort((vals, keys))
    sk = keys[order]
    sv = vals[order]
    first = np.empty(sk.size, dtype=bool)
    first[0] = True
    first[1:] = sk[1:] != sk[:-1]
    starts = np.flatnonzero(first)
    ends = np.empty_like(starts)
    ends[:-1] = starts[1:]
    ends[-1] = sk.size
    cnts = ends - starts
    lo = starts + (cnts - 1) // 2
    hi = starts + cnts // 2
    out[sk[starts]] = 0.5 * (sv[lo] + sv[hi])
    return out


def sj_flux_table(
    chain: RegionChain,
    statics: RegionStatics,
    geometry: RegionGeometry,
    substrate,
    sj: SpliceJunctionGeometry | None,
    rna_fl_pmf: np.ndarray,
    background: BackgroundLaw | None,
    *,
    captured_regime: bool = False,
    strand_live: bool = True,
) -> np.ndarray:
    """``float64[n_slots, 4]``: per-slot spliced-flux upper-bound parameters
    ``[W_J, scale, r_nasc, silent_anchor]`` for exonic blocks with outer splice junctions.

    * ``W_J``: observed total outer-junction spliced count of the slot's exonic block on its admissible strand(s).
    * ``scale``: expected spliced junction count if 100% of the slot's unspliced mass were mature spliced RNA,
      ``(n_u / eff_rna) * A_J(B)``, where ``A_J(B)`` sums the median per-face junction crossing opportunity across
      outer low/high faces (taking the conservative minimum across strands on ambiguous slots).
    * ``r_nasc``: capture-invariant gene-locus nascent-to-gDNA ratio ``rho_nasc(G) / rho_bg``, noise-shrunk by
      each long intron's ``BackgroundLaw`` departure posterior.
    * ``silent_anchor``: 1.0 on single-strand exon regions in a verified ``captured_regime`` with ``W_J == 0``,
      ``scale >= 6``, ``r_nasc < 0.05``, and no same-strand single-exon TSS+TES pair on the block (allowing silent
      captured exons to train the captured-exon ``DensityLandscape`` arm without strand information).
    """
    n_slots = int(chain.n_slots)
    out = np.zeros((n_slots, 4), dtype=np.float64)
    if (not captured_regime) or sj is None or int(sj.n_sj) == 0 or n_slots == 0:
        return out

    is_region = np.asarray(chain.kind) == REGION
    region_type = np.asarray(statics.region_type)
    fp = np.asarray(statics.free_pos, dtype=bool)
    fn = np.asarray(statics.free_neg, dtype=bool)
    left = np.asarray(chain.left, np.int64)
    right = np.asarray(chain.right, np.int64)
    flags = np.asarray(statics.boundary_flags, np.uint16)
    opp_floor = float(CONSTANTS.calibration.opportunity_floor)

    block = _exonic_block(chain, statics)
    in_block = block >= 0
    if not in_block.any():
        return out
    n_blocks = int(block[in_block].max()) + 1

    obj = np.asarray(chain.obj_idx, dtype=np.int64)
    slot_of_region = np.zeros(int(chain.n_regions_total), dtype=np.int64)
    slot_of_region[obj[is_region]] = np.flatnonzero(is_region)

    b_src = block[slot_of_region[np.asarray(sj.src_region, np.int64)]]
    b_dst = block[slot_of_region[np.asarray(sj.dst_region, np.int64)]]
    col = np.where(np.asarray(sj.strand) == np.int8(Strand.POS), 0, 1)
    flux = np.asarray(substrate.sj.total_count, dtype=np.float64)
    a_j = np.asarray(crossing_eff_length(rna_fl_pmf, sj.reach_lo, sj.reach_hi), dtype=np.float64)

    out_lo = (b_src >= 0) & (b_src != b_dst)
    out_hi = (b_dst >= 0) & (b_src != b_dst)

    w_block = np.zeros((n_blocks, 2), dtype=np.float64)
    if out_lo.any():
        np.add.at(w_block, (b_src[out_lo], col[out_lo]), flux[out_lo])
    if out_hi.any():
        np.add.at(w_block, (b_dst[out_hi], col[out_hi]), flux[out_hi])

    ok_lo = out_lo & (a_j > 0.0)
    ok_hi = out_hi & (a_j > 0.0)
    a_lo = _group_median(2 * b_src[ok_lo] + col[ok_lo], a_j[ok_lo], 2 * n_blocks).reshape(
        n_blocks, 2
    )
    a_hi = _group_median(2 * b_dst[ok_hi] + col[ok_hi], a_j[ok_hi], 2 * n_blocks).reshape(
        n_blocks, 2
    )
    a_block = a_lo + a_hi

    # Detect blocks carrying both TSS and TES on the same strand (potentially hosting single-exon isoforms).
    has_tss = np.zeros((n_blocks, 2), dtype=bool)
    has_tes = np.zeros((n_blocks, 2), dtype=bool)
    bnd = np.flatnonzero(~is_region)
    if bnd.size > 0:
        bf = flags[bnd]
        for nbr in (left[bnd], right[bnd]):
            valid = nbr >= 0
            nb_blk = np.where(valid, block[np.maximum(nbr, 0)], -1)
            hit = nb_blk >= 0
            if not hit.any():
                continue
            bk = nb_blk[hit]
            bh = bf[hit]
            has_tss[bk, 0] |= (bh & FLAG_TSS_POS) != 0
            has_tss[bk, 1] |= (bh & FLAG_TSS_NEG) != 0
            has_tes[bk, 0] |= (bh & FLAG_TES_POS) != 0
            has_tes[bk, 1] |= (bh & FLAG_TES_NEG) != 0
    both_term_block = has_tss & has_tes

    # Capture-invariant gene-locus nascent-to-gDNA ratio r_nasc = rho_nasc(G) / rho_bg from uncaptured introns.
    n_u = np.asarray(geometry.unspliced_count, dtype=np.float64).sum(axis=1)
    eff_g = np.asarray(geometry.eff_gdna, dtype=np.float64)
    eff_r = np.asarray(geometry.eff_rna, dtype=np.float64)

    r_nasc_slot = np.zeros(n_slots, dtype=np.float64)
    if (
        background is not None
        and background.informative
        and np.isfinite(background.log_rate)
        and np.isfinite(background.size)
        and background.size > 0.0
    ):
        is_ig = is_region & (region_type == RegionType.INTERGENIC)
        locus_id = np.cumsum(is_ig | (left < 0))
        n_loci = int(locus_id[-1]) + 1
        all_introns = is_region & (region_type == RegionType.INTRON) & (eff_g > opp_floor)
        long_introns = all_introns & (eff_g >= 500.0)
        has_long = np.zeros(n_loci, dtype=bool)
        if long_introns.any():
            has_long[locus_id[long_introns]] = True
        use_introns = long_introns | (all_introns & ~has_long[locus_id])
        if use_introns.any():
            idx = np.flatnonzero(use_introns)
            rho_bg = float(np.exp(background.log_rate))
            size_bg = float(background.size)
            eps_bg = float(background.departure)
            k_i = n_u[idx]
            e_i = eff_g[idx]
            mu_i = rho_bg * e_i
            excess_i = np.zeros_like(k_i)
            above = k_i > mu_i
            if above.any():
                floor = float(CONSTANTS.calibration.rate_log_floor)
                ll0 = negbin_rows(
                    np.ascontiguousarray(k_i[above], np.float64),
                    np.ascontiguousarray(e_i[above], np.float64),
                    max(rho_bg, floor),
                    size_bg,
                    floor,
                    False,
                    1,
                )
                log_stay = np.log1p(-eps_bg) + ll0
                log_dep = np.log(eps_bg) - np.log(k_i[above] + 1.0)
                diff = np.clip(log_stay - log_dep, -500.0, 500.0)
                p_dep = 1.0 / (1.0 + np.exp(diff))
                excess_i[above] = p_dep * (k_i[above] - mu_i[above])
            loc_i = locus_id[idx]
            excess_loc = np.bincount(loc_i, weights=excess_i, minlength=n_loci)
            mu_loc = np.bincount(loc_i, weights=mu_i, minlength=n_loci)
            r_nasc_loc = np.where(mu_loc > 0.0, excess_loc / np.maximum(mu_loc, 1e-300), 0.0)
            r_nasc_slot = r_nasc_loc[locus_id]

    # Only apply sj_flux to slots lacking strand discrimination: all exonic-block slots when unstranded
    # (not strand_live), or both-strand ambiguous (fp & fn) slots on stranded libraries (where single-strand
    # exons already resolve cleanly from binomial strand counts without risking 3'-UTR/low-SJ-ratio bias).
    no_strand = np.ones(n_slots, dtype=bool) if not strand_live else (fp & fn)
    live = in_block & (n_u > 0.0) & (eff_r > opp_floor) & (fp | fn) & no_strand
    if not live.any():
        return out
    li = np.flatnonzero(live)
    bk = block[li]
    pos_only = fp[li] & ~fn[li]
    neg_only = fn[li] & ~fp[li]

    a_slot = np.where(
        pos_only,
        a_block[bk, 0],
        np.where(neg_only, a_block[bk, 1], np.minimum(a_block[bk, 0], a_block[bk, 1])),
    )
    w_slot = np.where(
        pos_only,
        w_block[bk, 0],
        np.where(neg_only, w_block[bk, 1], w_block[bk, 0] + w_block[bk, 1]),
    )
    has_both = np.where(
        pos_only,
        both_term_block[bk, 0],
        np.where(neg_only, both_term_block[bk, 1], True),
    )
    scale = np.where(a_slot > 0.0, (n_u[li] / eff_r[li]) * a_slot, 0.0)
    r_nasc = r_nasc_slot[li]
    anchor = (
        bool(captured_regime)
        & (not strand_live)
        & is_region[li]
        & (pos_only | neg_only)
        & (w_slot == 0.0)
        & (scale >= 2.0)
        & (n_u[li] >= 3.0)
        & (r_nasc < 0.05)
        & ~has_both
    )
    out[li, 0] = w_slot
    out[li, 1] = scale
    out[li, 2] = r_nasc
    out[li, 3] = anchor.astype(np.float64)
    return out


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
