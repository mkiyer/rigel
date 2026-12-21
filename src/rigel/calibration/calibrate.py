"""Calibration's entry point: deconvolve each object's unspliced count into ``(RNA+, RNA−, gDNA)``.

Layer 7. This module owns the order the stages run in and the wiring between them; every number it reports comes from a
module below it. An object's composition has three sources: the binomial strand likelihood of its per-strand counts
(the only intrinsic signal), the messages from its chain neighbours (:mod:`.messages`), and the population gDNA prior
(the density landscape). The solver is the sweep over the
``N E N E … N`` chain (:mod:`.sweep`)::

    substrate (observation banks on three axes)
      -> chain + geometry + statics               the geometry owns every divisor
      -> strand balance: κ
      -> the locks' departure                     what each locked object's two strands can share: its gDNA
      -> the intergenic background's gDNA law     every intron's count is read against it (the intron abundance model)
      -> the introns' departure prior ε           the library's own, read from its single-strand introns' strands
      -> signature-binary init (G1/G2/G3)         a locked object at its strands' share
      -> pass 1: solve_chain with no fitted prior, one forward and one backward pass
      -> refits (calib_refit_iters): fit the gDNA landscape on the belief, reset the belief, solve again
      -> the no-RNA hypothesis: a sweep at even odds reads each uncertified slot's Bayes factor for "gDNA whole",
         each annotation class's share of objects that hold RNA is fitted, and the final sweep solves under it
      -> chain_region_deconv, chain_boundary_deconv: per-object gDNA / RNA mass
      -> gdna_density_global: the library-average gDNA density (QC)
      -> fit_capture_reading: each object's capture efficiency in canonical uncaptured-baseline units under the genic
         objects' two regimes, tempered by the library's gDNA visibility and RNA share (1 everywhere when flat)

Gate: ``tests/calibration/test_calibrate.py``.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

import numpy as np

from .capture_efficiency import CaptureReading, fit_capture_reading
from .diagnostics import CalibrationDiagnostics, SweepDiagnostics, check_diagnostic_size
from .effective_length import observable_cut_shares
from .gdna_density import BackgroundLaw, background_law
from .intron_departure import DepartureFit, fit_departure_prior
from .landscape import DensityLandscape, fit_landscape
from .lock_departure import LockFit, fit_lock_departure
from .messages.silent import SilentPolicy
from .messages.transfer import TransferPolicy
from .region_chain import (
    BOUNDARY,
    REGION,
    RegionChain,
    RegionDeconv,
    build_region_chain,
    on_object_axis,
)
from .region_geometry import (
    RegionBelief,
    RegionGeometry,
    RegionStatics,
    build_region_geometry,
    build_region_statics,
    g1_locked,
    init_beliefs,
    region_gdna_geometry,
)
from .result import CalibrationResult
from .rna_presence import atom_log_odds, certified, fit_presence, presence_class, sj_flux_table
from .signature import RegionType, coarse_type_array
from .simplex_logodds import logodds_grid
from .strand_balance import StrandBalance, fit_strand_balance
from .substrate import CalibrationSubstrate
from .sweep import chain_boundary_deconv, chain_region_deconv, solve_chain
from ..config import CONSTANTS
from ..native import TiltCache, negbin_rows
from ..types import Strand

if TYPE_CHECKING:
    from ..config import CalibrationConfig
    from ..scan_payload import AccumulatorPayload
    from ..strand_model import StrandModels
    from .region_arrays import RegionArrays
    from .splice_graph import SpliceJunctionGeometry

logger = logging.getLogger(__name__)


def _has_captured_gdna_regime(
    chain: RegionChain,
    statics: RegionStatics,
    message_geometry: RegionGeometry,
    background: BackgroundLaw,
) -> bool:
    """Belief-free check for a bimodal captured gDNA regime above the intergenic background.

    Tests structurally pure ``EXON|INTERGENIC`` G1-locked boundaries (using lock-departure-adjusted
    counts in ``message_geometry``) against ``background``: requires an informative background with
    ``size >= 1.0`` and ``kept >= 20`` (ruling out 0% DNA libraries) plus at least 6 ``EXON|INTERGENIC``
    G1 locks (at least 3 distinct genes, ruling out single-gene focal amplifications) exceeding
    ``max(3, 5 * mu_bg)`` by > 4 nats under ``BackgroundLaw``.
    """
    if (
        not background.informative
        or not np.isfinite(background.log_rate)
        or not np.isfinite(background.size)
        or background.size < 1.0
        or background.kept < 20.0
    ):
        return False
    rho_bg = float(np.exp(background.log_rate))
    if not (rho_bg > 0.0):
        return False
    is_bnd = np.asarray(chain.kind) == BOUNDARY
    locked = is_bnd & ~np.asarray(statics.free_pos, dtype=bool) & ~np.asarray(statics.free_neg, dtype=bool)
    if not locked.any():
        return False
    left = np.asarray(chain.left, np.int64)
    right = np.asarray(chain.right, np.int64)
    rtype = np.asarray(statics.region_type)
    eff = np.asarray(message_geometry.eff_gdna, dtype=np.float64)
    opp_floor = float(CONSTANTS.calibration.opportunity_floor)
    b = np.flatnonzero(locked & (eff > opp_floor))
    if b.size < 6:
        return False
    lo = left[b]
    hi = right[b]
    valid = (lo >= 0) & (hi >= 0)
    b = b[valid]
    if b.size < 6:
        return False
    t_lo = rtype[left[b]]
    t_hi = rtype[right[b]]
    exon_ig = ((t_lo == RegionType.EXON) & (t_hi == RegionType.INTERGENIC)) | (
        (t_hi == RegionType.EXON) & (t_lo == RegionType.INTERGENIC)
    )
    b = b[exon_ig]
    if b.size < 6:
        return False
    k = np.asarray(message_geometry.unspliced_count, dtype=np.float64)[b].sum(axis=1)
    e = eff[b]
    mu = rho_bg * e
    cand = k >= np.maximum(3.0, 5.0 * mu)
    if int(cand.sum()) < 6:
        return False
    kc = np.ascontiguousarray(k[cand], np.float64)
    ec = np.ascontiguousarray(e[cand], np.float64)
    floor = float(CONSTANTS.calibration.rate_log_floor)
    ll_bg = negbin_rows(kc, ec, max(rho_bg, floor), float(background.size), floor, False, 1)
    # Saturated NB log-likelihood at mu = k_i via rate = k_i / e_i: evaluate at each k_i with S = 1, rate = k_i.
    # For NB(k; k, r), log NB(k; k, r) - log NB(k; mu, r) = k*log(k/mu) + (k+r)*log((mu+r)/(k+r)).
    r = float(background.size)
    mc = np.maximum(mu[cand], floor)
    d_ll = kc * np.log(kc / mc) + (kc + r) * np.log((mc + r) / (kc + r))
    # Verify ll_bg is finite and d_ll > 4.0 nats on >= 6 EXON|INTERGENIC locks.
    n_elev = int(np.sum(np.isfinite(ll_bg) & (d_ll > 4.0)))
    return n_elev >= 6


def _fit_gdna_hyperprior(
    chain,
    belief,
    statics,
    mass_global,
    eff_global,
    *,
    prev=None,
    captured_regime: bool = False,
    strand_live: bool = True,
    certified_mask: np.ndarray | None = None,
):
    """Select the training substrate from the chain and fit the :class:`DensityLandscape` on the deconvolved gDNA.

    The landscape is ψ's gDNA arm in the next refit; it changes the prior only, never the messages. Returns ``None``
    if there is too little substrate to fit. The estimator in :mod:`.landscape` is component-agnostic, so the
    selection is this function's whole job, decided on four separate axes:

    * circularity: ambiguous (both-strand) regions are excluded. They are the two-root ambiguity the prior exists to
      resolve, so training on them would have the prior predict itself.
    * identifiability: a live intronic or intergenic region with no unspliced mass is included as a zero-count
      anchor. "No gDNA here" is the strongest depletion evidence there is, and it grounds the depleted mode.
    * location: a slot whose solve is wider than ``CONSTANTS.landscape.located_var`` in ``log f_g`` (one fragment's
      ``Var(log c) = 1/c``) has no location and is excluded; above that floor, precision is a continuous weight
      (``landscape._reliability``).
    * geometry: boundaries are excluded. They cross rather than contain and are rarely truly enriched, so their
      two-flank mixture would fill the valley between the two modes.
    """
    isr = np.asarray(chain.kind) == REGION
    fp = np.asarray(statics.free_pos, dtype=bool)
    fn = np.asarray(statics.free_neg, dtype=bool)
    slot_type = statics.region_type
    constants = CONSTANTS.calibration
    expressed = (
        isr & (eff_global > constants.opportunity_floor) & (mass_global > constants.mass_floor)
    )
    # the zero-count structural anchor: an intergenic or intronic region that sequenced no unspliced mass
    anchor = (
        isr
        & (eff_global > constants.opportunity_floor)
        & (mass_global <= constants.mass_floor)
        & (slot_type != RegionType.EXON)
    )
    sel = expressed & ~(fp & fn)
    # The grid must span every slot the prior is read at, regions and boundaries alike (`fit_landscape`'s
    # ``domain``), so the training cut changes which kernels are summed and never the axis. Otherwise a gDNA-free
    # library whose exons are all blind would train on its anchors alone and collapse the grid to the floor.
    domain_sel = np.asarray(eff_global, dtype=np.float64) > constants.opportunity_floor
    # The guard counts the population the annotation admits, not the one left after the composition cut: guarding
    # the cut population would refuse the refit on a gDNA-free library whose only survivors are a few anchors,
    # leaving its ambiguous regions at their prior-free share. `fit_landscape` still refuses fewer than two.
    if int((sel | anchor).sum()) < constants.min_training_regions:
        return None
    # A slot whose only evidence is a bound, or which has none, does not train the prior (`RegionBelief.has_composition`,
    # which the sweep publishes): its value is where the prior put it, so training on it would re-seed the landscape's
    # tail at the density its own total implies. The anchor trains regardless: it is a structural statement, not a
    # solve.
    sel &= np.asarray(belief.has_composition, dtype=bool)
    sel &= np.asarray(belief.var_gdna, dtype=np.float64) <= CONSTANTS.landscape.located_var
    sel |= anchor
    domain = (
        np.asarray(mass_global, dtype=np.float64)[domain_sel],
        np.asarray(eff_global, dtype=np.float64)[domain_sel],
    )
    if captured_regime:
        is_exon_slot = slot_type == RegionType.EXON
        # Only long empty exons (eff >= 200 bp) act as uncaptured-exon anchors for exon_arm;
        # tiny short exon slivers (e.g. 10-50 bp) frequently draw 0 Poisson reads even when captured.
        anchor_ex = (
            isr
            & (eff_global >= 200.0)
            & (mass_global <= constants.mass_floor)
            & is_exon_slot
        )
        sel_bg = sel & ~is_exon_slot
        ex_cand = sel & is_exon_slot
        # On unstranded captured libraries with a substantial silent-exon pool (>= 50 exons and >= 30% of
        # exon training substrate), exclude spliced-certified expressed exons from training exon_arm so
        # expressed exons cannot bias exon_arm, while ensuring a single silent focal-amplification gene on a
        # small panel cannot hijack exon_arm when few silent exons exist.
        if (not strand_live) and (certified_mask is not None):
            ex_uncert = ex_cand & ~np.asarray(certified_mask, dtype=bool)
            n_unc = int(ex_uncert.sum())
            if n_unc >= 50 and n_unc >= 0.30 * int(ex_cand.sum()):
                ex_cand = ex_uncert
        sel_ex = ex_cand | anchor_ex
        if int(sel_bg.sum()) >= 2 and int(ex_cand.sum()) >= 10:
            mass_bg = np.asarray(mass_global, dtype=np.float64)[sel_bg]
            bg_land = fit_landscape(
                np.asarray(belief.f_g, dtype=np.float64)[sel_bg] * mass_bg,
                mass_bg,
                np.asarray(eff_global, dtype=np.float64)[sel_bg],
                np.asarray(belief.var_gdna, dtype=np.float64)[sel_bg],
                anchor=anchor[sel_bg],
                prev=prev,
                domain=domain,
            )
            mass_ex = np.asarray(mass_global, dtype=np.float64)[sel_ex]
            ex_prev = (
                prev.exon_arm
                if (prev is not None and prev.exon_arm is not None)
                else bg_land
            )
            ex_land = fit_landscape(
                np.asarray(belief.f_g, dtype=np.float64)[sel_ex] * mass_ex,
                mass_ex,
                np.asarray(eff_global, dtype=np.float64)[sel_ex],
                np.asarray(belief.var_gdna, dtype=np.float64)[sel_ex],
                anchor=anchor_ex[sel_ex],
                prev=ex_prev,
                domain=domain,
            )
            if bg_land is not None and ex_land is not None:
                return replace(bg_land, exon_arm=ex_land)
    mass = np.asarray(mass_global, dtype=np.float64)[sel]
    return fit_landscape(
        np.asarray(belief.f_g, dtype=np.float64)[sel] * mass,
        mass,
        np.asarray(eff_global, dtype=np.float64)[sel],
        np.asarray(belief.var_gdna, dtype=np.float64)[sel],
        anchor=anchor[sel],
        # the previous refit's landscape: the E-step on the location-free kernels (`landscape.estep_kernels`)
        prev=prev,
        domain=domain,
    )


def lattice_points(window: float, step: float) -> int:
    """The λ lattice's point count for the bracket ``λ ∈ [−L, L]`` at ``step``: ``K = round(2L/step) + 1``.

    The step stays fixed when the landscape widens the bracket (:func:`_sweep`) and the point count follows. The
    bracket and the resolution are separate knobs: widening ``L`` at a fixed count would coarsen the lattice, and a
    result would then move with the bracket instead of saturating, which hides a truncated bracket. Rounding keeps the
    step to within half a point.
    """
    return int(round(2.0 * float(window) / float(step))) + 1


@dataclass(frozen=True, slots=True)
class _SweepInputs:
    """Everything a sweep reads, fixed for the whole calibration: the chain, its statics and geometry, the region
    arrays, the strand model, the policy, the config, the per-slot gDNA support ``(mass_global, eff_global)`` the
    landscape prior is fit and read on, the intergenic background's gDNA law every intron is read against, carrying the
    introns' departure prior, and that prior's fit.

    ``lock`` is the locks' departure on the slot axis (:func:`_lock`), and ``message_geometry`` the geometry the sweep
    reads: ``geometry`` with each locked slot's count at the part of it that is still a lock (:func:`_locked_at`). It
    is ``geometry`` itself where every lock stands."""

    chain: RegionChain
    statics: RegionStatics
    geometry: RegionGeometry
    message_geometry: RegionGeometry
    lock: LockFit
    region_arrays: RegionArrays
    strand: StrandBalance
    policy: SilentPolicy | TransferPolicy
    config: CalibrationConfig
    mass_global: np.ndarray
    eff_global: np.ndarray
    background: BackgroundLaw
    departure: DepartureFit
    captured_regime: bool = False
    sj_flux: np.ndarray | None = None


def _sweep_inputs(
    payload,
    substrate,
    region_arrays,
    sj,
    gdna_fl_pmf,
    rna_fl_pmf,
    boundary_flags,
    strand_model,
    config,
) -> _SweepInputs:
    """The chain and its geometry, statics and strand model. The geometry owns every divisor: ``eff_gdna`` /
    ``eff_rna`` are the contained placements at a region slot and the crossing placements at a boundary slot.

    The strand likelihood is binomial for both components, with no overdispersion term: no population measures one
    cleanly on real data (antisense RNA reaches the gDNA seeds, splice artifacts the junctions), and one set too high
    mutes the channel. A library with no spliced read is unstranded, κ = ½ with a dead channel, never an error."""
    chain = build_region_chain(payload.ref_region_offsets, payload.ref_boundary_offsets)
    geometry = build_region_geometry(chain, substrate, region_arrays, sj, gdna_fl_pmf, rna_fl_pmf)
    statics = build_region_statics(chain, region_arrays, boundary_flags)
    strand = fit_strand_balance(strand_model)
    mass_global, eff_global = region_gdna_geometry(geometry)
    lock = _lock(statics, geometry, strand)
    # The sweep reads a locked slot's count as a structurally pure gDNA count: the edge rule's floor on the exon beside
    # it. Only the part of the count that is still a lock is that. What a departed lock's strands share is an
    # estimate with a width, as any single-strand slot's gDNA is, and no such slot floors its neighbour.
    message_geometry = _locked_at(geometry, lock, lock.kept)
    # The pool is fitted at the run setting: an intergenic region's gDNA departs from the law at its own rate, which
    # no strand measures. The introns' rows then read at the library's own rate where its strands measure one. The law
    # reads an intergenic region's gDNA count, so its share.
    background = _background(
        chain, statics, _locked_at(geometry, lock, lock.share), config.intron_departure_prior
    )
    departure = _departure(
        chain, statics, geometry, strand, background, config.intron_departure_prior
    )
    background_final = replace(background, departure=departure.departure)
    captured_regime = _has_captured_gdna_regime(
        chain, statics, message_geometry, background_final
    )
    if captured_regime:
        logger.info(
            "calibration: EXON|INTERGENIC G1 locks verify a captured gDNA regime above the intergenic background; "
            "stratifying DensityLandscape exon arm"
        )
    sj_flux = sj_flux_table(
        chain,
        statics,
        message_geometry,
        substrate,
        sj,
        rna_fl_pmf,
        background_final,
        captured_regime=captured_regime,
        strand_live=strand.live,
    )
    return _SweepInputs(
        chain=chain,
        statics=statics,
        geometry=geometry,
        message_geometry=message_geometry,
        lock=lock,
        region_arrays=region_arrays,
        strand=strand,
        policy=_policy(config, strand),
        config=config,
        mass_global=mass_global,
        eff_global=eff_global,
        background=background_final,
        departure=departure,
        captured_regime=captured_regime,
        sj_flux=sj_flux,
    )


def _lock(statics, geometry, strand: StrandBalance) -> LockFit:
    """The locks' departure for this library (`lock_departure.fit_lock_departure`), on the slot axis: a slot the
    annotation admits no RNA strand at holds gDNA on both genome strands evenly, so what one strand holds beyond the
    other is not gDNA, and the fit gives each locked slot its gDNA share. A slot that admits a strand is not a lock and
    keeps share 1 here; the solve reads its strands. A dead strand channel (`strand_discriminability`) is read as
    κ = ½, as the solve reads it, so an unstranded library's locks stand."""
    locked = g1_locked(
        np.asarray(statics.free_pos, dtype=bool), np.asarray(statics.free_neg, dtype=bool)
    )
    count = np.asarray(geometry.unspliced_count, np.float64)
    fit = fit_lock_departure(count[locked, 0], count[locked, 1], strand.channel_kappa)

    def on_slots(values, default):
        out = np.full(locked.shape[0], default, dtype=np.float64)
        out[locked] = values
        return out

    logger.info(
        "calibration: the locks' departure %.4g from %d locked objects holding a fragment; their strands prefer it "
        "to the lock by %.1f nats, and share %.1f of their %d fragments as gDNA%s",
        fit.departure,
        fit.n_objects,
        fit.evidence,
        float((fit.share * count[locked].sum(axis=1)).sum()),
        int(count[locked].sum()),
        "" if strand.live else " (the strand channel is dead, so they say nothing)",
    )
    return replace(
        fit,
        share=on_slots(fit.share, 1.0),
        kept=on_slots(fit.kept, 1.0),
        rna_pos=on_slots(fit.rna_pos, 0.0),
        rna_neg=on_slots(fit.rna_neg, 0.0),
        variance=on_slots(fit.variance, 0.0),
    )


def _locked_at(geometry: RegionGeometry, lock: LockFit, factor: np.ndarray) -> RegionGeometry:
    """``geometry`` with each locked slot's unspliced count scaled by ``factor``, which is 1 off the locks. A locked
    slot is not solved, so its count is read only as a gDNA count: by the sweep's message builders and by the
    background's law. ``geometry`` itself where every lock stands."""
    if lock.departure == 0.0:
        return geometry
    count = np.asarray(geometry.unspliced_count, np.float64)
    return replace(geometry, unspliced_count=count * factor[:, None])


def _lock_belief(belief: RegionBelief, lock: LockFit) -> RegionBelief:
    """The initial belief with each locked slot at what its strands share: its gDNA share, the transcribed remainder
    by strand, and the share's ``Var(log f_g)``. A locked slot is never solved, so this is its answer; a lock that
    stands is ``{0, 0, 1}`` at variance 0."""
    if lock.departure == 0.0:
        return belief
    departed = lock.share < 1.0
    return replace(
        belief,
        f_pos=np.where(departed, lock.rna_pos, belief.f_pos),
        f_neg=np.where(departed, lock.rna_neg, belief.f_neg),
        f_g=np.where(departed, lock.share, belief.f_g),
        var_gdna=np.where(departed, lock.variance, belief.var_gdna),
    )


def _background(chain, statics, geometry, departure: float) -> BackgroundLaw:
    """The intergenic regions' gDNA law (`gdna_density.background_law`): their unspliced count over their gDNA
    opportunity. An intergenic region admits no RNA strand, so it is the library's one structurally pure gDNA pool, and
    the intron abundance model reads every intron's count against its law; a region that departs from the law (it
    holds unannotated transcription, or sits in a copy-number change) does not set it. ``departure`` is the run's
    ``calibration.intron_departure_prior``."""
    region_type = statics.region_type
    eff = np.asarray(geometry.eff_gdna, np.float64)
    pool = (np.asarray(chain.kind) == REGION) & (region_type == RegionType.INTERGENIC)
    pool &= eff > CONSTANTS.calibration.opportunity_floor
    counts = np.asarray(geometry.unspliced_count, np.float64).sum(axis=1)
    law = background_law(counts[pool], eff[pool], departure)
    logger.info(
        "calibration: the intergenic background, %.4e fragments/bp (pooled %.4e) over %d regions, %.1f of them at "
        "the background (negative binomial size %.4g); every intron's count is read against it",
        float(np.exp(law.log_rate)),
        law.pooled_rate,
        law.n_objects,
        law.kept,
        law.size,
    )
    return law


def _departure(
    chain,
    statics,
    geometry,
    strand: StrandBalance,
    law: BackgroundLaw,
    setting: float,
) -> DepartureFit:
    """The introns' departure prior for this library (`intron_departure.fit_departure_prior`), its mode the run's
    ``calibration.intron_departure_prior``. A single-strand intron's RNA splits between the genome strands by κ and its
    gDNA evenly, so its count on the strand opposite its annotation, given its count, reads its gDNA against the law.
    An intron that admits both strands has no such reading. A dead strand channel (`strand_discriminability`) is read
    as κ = ½, as the solve reads it, so an unstranded library keeps the setting."""
    region_type = statics.region_type
    fp = np.asarray(statics.free_pos, dtype=bool)
    fn = np.asarray(statics.free_neg, dtype=bool)
    intron = (np.asarray(chain.kind) == REGION) & (region_type == RegionType.INTRON) & (fp ^ fn)
    count = np.asarray(geometry.unspliced_count, np.float64)[intron]  # by genome strand
    plus = fp[intron]
    live = strand.live
    fit = fit_departure_prior(
        np.where(plus, count[:, 0], count[:, 1]),
        np.where(plus, count[:, 1], count[:, 0]),
        np.asarray(geometry.eff_gdna, np.float64)[intron],
        law,
        strand.channel_kappa,
        setting,
    )
    logger.info(
        "calibration: the introns' departure prior %.4g from %d single-strand introns holding a fragment; their "
        "strands prefer it to the run setting %.4g by %.1f nats%s",
        fit.departure,
        fit.n_introns,
        setting,
        fit.evidence,
        "" if live else " (the strand channel is dead, so they say nothing)",
    )
    return fit


def _policy(config, strand: StrandBalance):
    """The message-composition policy the config names (``CalibrationConfig`` refuses any other name, since an arm
    that silently ran a different policy than it names could not be trusted). The transfer policy reads the library's
    κ."""
    if config.message_policy == "silent":
        return SilentPolicy()
    return TransferPolicy(kappa=strand.channel_kappa)


def _init_belief(s: _SweepInputs):
    """The signature-binary G1/G2/G3 belief on the chain, before any sweep, each locked slot at its strands' share
    (:func:`_lock_belief`)."""
    belief = init_beliefs(
        s.geometry,
        s.statics,
        rna_sense_frac=s.strand.channel_kappa,
        n_grid=lattice_points(s.config.sweep_logodds_window, s.config.sweep_logodds_step),
        logodds_window=s.config.sweep_logodds_window,
        n_threads=int(s.config.n_threads),
    )
    return _lock_belief(belief, s.lock)


def _sweep(
    s: _SweepInputs,
    belief,
    prior,
    diagnostics: SweepDiagnostics | None,
    *,
    presence: np.ndarray | None = None,
    atom_out: np.ndarray | None = None,
    tilt_cache=None,
    base_belief=None,
    changed_slots: np.ndarray | None = None,
):
    """One sweep of the chain from ``belief`` under the composition prior ``prior`` (``None``: the prior-free pass).

    The λ bracket is ``max(the configured window, the prior's own demand)``. ψ evaluates the landscape at
    ``log ρ = log f + log M − log E`` and can only offer ``f ∈ [σ(−L), σ(L)]``, so a bracket narrower than the prior's
    support would make the answer depend on ``L``. The demand is derived (`required_logodds_window`), never chosen.
    The step stays fixed, so the point count scales with the bracket (:func:`lattice_points`); the tilt axis θ is a
    share with no bracket and does not scale, which keeps the ambiguous cube linear in the bracket. Each message is
    priced inside the sweep from the two nodes' own counts, so nothing is fitted here.

    ``presence`` is the no-RNA hypothesis at each slot, or ``None`` for a sweep without it: the prior probability that
    the slot holds RNA, 1 where it has no atom. It becomes the atom's weight on this sweep's own lattice
    (`rna_presence.atom_log_odds`), and ``atom_out`` is written with each solved slot's posterior odds of the atom
    (`sweep.solve_chain`)."""
    cfg = s.config
    window = float(cfg.sweep_logodds_window)
    if prior is not None:
        required = prior.required_logodds_window(s.mass_global, s.eff_global)
        if required > window:
            window = required
            logger.debug(
                "calibration: λ bracket %.4f (the landscape's support), %d points at step %g",
                window,
                lattice_points(window, cfg.sweep_logodds_step),
                cfg.sweep_logodds_step,
            )
    n_grid = lattice_points(window, cfg.sweep_logodds_step)
    atom = None
    if presence is not None:
        # the lattice's own step: the configured one, to the rounding of the point count
        lam, _ = logodds_grid(n_grid, window)
        atom = atom_log_odds(presence, float(lam[1] - lam[0]))
    extra = {}
    if base_belief is not None and changed_slots is not None:
        extra["base_belief"] = base_belief
        extra["changed_slots"] = changed_slots
    return solve_chain(
        s.chain,
        s.statics,
        s.message_geometry,
        belief,
        s.region_arrays,
        strand=s.strand,
        n_grid=n_grid,
        logodds_window=window,
        gdna_prior=prior,
        background=s.background,
        policy=s.policy,
        block_slots=cfg.sweep_block_slots,
        n_threads=int(cfg.n_threads),
        diagnostics=diagnostics,
        atom=atom,
        atom_out=atom_out,
        tilt_cache=tilt_cache,
        sj_flux=s.sj_flux,
        **extra,
    )


def _solve_with_no_rna(
    s: _SweepInputs, initial, landscape, diagnostics: SweepDiagnostics | None, tilt_cache
):
    """The final solve, under the no-RNA hypothesis (:mod:`.rna_presence`): an object holds RNA with its annotation
    class's probability ε, and otherwise every unspliced fragment it holds is gDNA.

    A slot is eligible if the sweep solves it (it admits an RNA strand and holds a fragment) and no spliced molecule
    certifies RNA at it. One sweep under ``landscape`` holds every eligible slot's atom at ε = ½, even prior odds, so
    the posterior odds it reads back are each slot's Bayes factor for "no RNA"; its belief is dropped. Each class's ε
    is fitted on those, and the sweep that is the answer holds each eligible slot's atom at its class's ε. Every other
    slot is solved as the refits solved it.

    The atom enters a sweep's final solve only: the messages, the landscape and the locks are the refits', so the
    hypothesis can only move a slot toward gDNA. ``diagnostics`` is filled by the last sweep."""
    count = np.asarray(s.message_geometry.unspliced_count, np.float64).sum(axis=1)
    solved = (np.asarray(s.statics.free_pos, bool) | np.asarray(s.statics.free_neg, bool)) & (
        count > 0.0
    )
    eligible = solved & ~certified(
        s.chain,
        s.statics,
        s.geometry,
        sj_flux=s.sj_flux,
        captured_regime=s.captured_regime,
        strand_live=s.strand.live,
    )
    if not eligible.any():
        return _sweep(s, initial, landscape, diagnostics, tilt_cache=tilt_cache)
    log_odds = np.full(int(s.chain.n_slots), np.nan)
    presence_even = np.where(eligible, 0.5, 1.0)
    belief_even = _sweep(
        s,
        initial,
        landscape,
        None,
        presence=presence_even,
        atom_out=log_odds,
        tilt_cache=tilt_cache,
    )
    presence = fit_presence(presence_class(s.chain, s.statics), eligible, log_odds)
    held = presence[presence < 1.0]
    logger.info(
        "calibration: the no-RNA hypothesis at %d of %d solved slots (a spliced molecule certifies %d); their classes' "
        "fitted shares of eligible objects with detectable RNA run from %.4g to %.4g",
        held.size,
        int(solved.sum()),
        int((solved & ~eligible).sum()),
        float(held.min()) if held.size else 1.0,
        float(held.max()) if held.size else 1.0,
    )
    changed_slots = None
    if diagnostics is None:
        # Sweeps 4 and 5 share identical landscape, background, and message_geometry; only the
        # atom prior shifts by delta_atom = log((1 - eps) / eps) on eligible slots. Anywhere both
        # Sweep 4 and Sweep 5 posterior log-odds stay below -45, sigmoid(-log_odds) == 1.0 to all
        # 53 float64 bits, so Sweep 4's belief is bit-identical to Sweep 5.
        with np.errstate(divide="ignore", invalid="ignore"):
            delta_atom = np.where(eligible & (presence < 1.0), np.log1p(-presence) - np.log(presence), -np.inf)
            log_odds_5 = log_odds + delta_atom
        both_slab_one = (log_odds < -45.0) & (log_odds_5 < -45.0)
        both_atom_one = (log_odds > 750.0) & (log_odds_5 > 750.0)
        changed_slots = eligible & (presence != 0.5) & ~(both_slab_one | both_atom_one)
    return _sweep(
        s,
        initial,
        landscape,
        diagnostics,
        presence=presence,
        tilt_cache=tilt_cache,
        base_belief=belief_even if changed_slots is not None else None,
        changed_slots=changed_slots,
    )


def _solve(s: _SweepInputs, diagnostics: SweepDiagnostics | None):
    """The phases; returns ``(belief, landscape)``.

    Phase 1 solves with no fitted prior: the Beta(½,½) reference, the strand likelihood and the messages.
    Single-strand regions solve from strand; ambiguous regions on unstranded data are grounded only by the messages,
    and their two-root ambiguity is what phase 2 resolves. Phase 2 runs ``calib_refit_iters`` times: fit the
    landscape on the previous solve's deconvolved gDNA (:func:`_fit_gdna_hyperprior`), reset the belief in full so an
    over-confident region cannot resist the prior, and solve again with the landscape as ψ's gDNA arm. Each refit's
    landscape starts the next one's E-step. The local fit that gates a strand claim uses the current
    landscape, so the same grid alone cannot guarantee identical messages across refits. Each sweep recomputes the
    messages and reuses a slot's tilt integrals only when their inputs, including the delivered RNA levels, match
    bit for bit in the calibration's :class:`~rigel.native.TiltCache`. Phase 3 solves once more under the last landscape with the no-RNA
    hypothesis (:func:`_solve_with_no_rna`), and its belief is the answer.

    The landscape is ``None`` if no refit fitted one. The even-odds sweep uses the last fitted landscape directly.
    Each sweep reads the same initial belief and returns new arrays. Only the answer fills ``diagnostics``."""
    initial = _init_belief(s)
    tilt_cache = TiltCache()
    cert_mask = (
        certified(
            s.chain,
            s.statics,
            s.geometry,
            sj_flux=s.sj_flux,
            captured_regime=s.captured_regime,
            strand_live=s.strand.live,
        )
        if (s.captured_regime and not s.strand.live)
        else None
    )
    landscape: DensityLandscape | None = None
    for it in range(int(s.config.calib_refit_iters)):
        belief = _sweep(s, initial, landscape, None, tilt_cache=tilt_cache)
        fitted = _fit_gdna_hyperprior(
            s.chain,
            belief,
            s.statics,
            s.mass_global,
            s.eff_global,
            prev=landscape,
            captured_regime=s.captured_regime,
            strand_live=s.strand.live,
            certified_mask=cert_mask,
        )
        if fitted is None:
            # the belief stands as solved under the previous landscape, so that landscape is the answer's
            break
        landscape = fitted
        logger.debug(
            "calibration: PHASE 2 gDNA-landscape refit %d/%d (%d training regions)",
            it + 1,
            s.config.calib_refit_iters,
            landscape.n_train,
        )
    return _solve_with_no_rna(s, initial, landscape, diagnostics, tilt_cache), landscape


def _result(
    s: _SweepInputs,
    substrate,
    sj,
    belief,
    landscape,
    gdna_fl_pmf: np.ndarray,
) -> tuple[CalibrationResult, CaptureReading | None]:
    """Project the solved chain onto the two payload axes and publish the :class:`CalibrationResult` alongside the
    capture reading (``None`` when no gDNA landscape was fitted)."""
    n_regions, n_boundaries = int(substrate.n_regions), int(substrate.n_boundaries)
    regions = chain_region_deconv(s.chain, belief, substrate)
    boundaries = chain_boundary_deconv(s.chain, belief, substrate)
    region_eff = on_object_axis(s.chain, s.geometry.eff_gdna, REGION, n_regions)
    boundary_eff = on_object_axis(s.chain, s.geometry.eff_gdna, BOUNDARY, n_boundaries)
    cut_shares = observable_cut_shares(s.region_arrays, gdna_fl_pmf)
    cap_fields, reading = _capture_fields(
        s,
        substrate,
        belief,
        landscape,
        regions,
        boundaries,
        region_eff,
        boundary_eff,
        cut_shares,
    )
    return (
        CalibrationResult(
            count_gdna_region=regions.gdna_mass,
            count_rna_region=regions.rna_mass,
            count_gdna_boundary=boundaries.gdna_mass,
            count_rna_boundary=boundaries.rna_mass,
            count_rna_spliced_boundary=substrate.boundary_spliced.total_count.astype(np.float64),
            boundary_mass_per_crossing=substrate.boundary_unspliced.mass_per_crossing,
            count_rna_sj=substrate.sj.total_count.astype(np.float64),
            boundary_spliced_mass_per_crossing=substrate.boundary_spliced.mass_per_crossing,
            sj_mass_per_crossing=substrate.sj.mass_per_crossing,
            sj_src_region=np.asarray(sj.src_region, dtype=np.int64),
            sj_dst_region=np.asarray(sj.dst_region, dtype=np.int64),
            gdna_region_eff_len=region_eff,
            gdna_boundary_eff_len=boundary_eff,
            gdna_boundary_conserved_len=cut_shares,
            # the simplex ψ solved, published per object; the masses above are the same answer with the
            # two RNA strands added together
            gdna_frac_region=regions.gdna_frac,
            rna_pos_frac_region=regions.rna_pos_frac,
            rna_neg_frac_region=regions.rna_neg_frac,
            gdna_frac_boundary=boundaries.gdna_frac,
            rna_pos_frac_boundary=boundaries.rna_pos_frac,
            rna_neg_frac_boundary=boundaries.rna_neg_frac,
            gdna_density_global=_gdna_density_global(regions, boundaries, region_eff, boundary_eff),
            **cap_fields,
            rna_sense_frac=s.strand.channel_kappa,
            n_regions=n_regions,
            n_boundaries=n_boundaries,
            n_sj=int(substrate.n_sj),
        ),
        reading,
    )


def _gdna_density_global(
    regions: RegionDeconv,
    boundaries: RegionDeconv,
    region_eff: np.ndarray,
    boundary_eff: np.ndarray,
) -> float:
    """The library-average gDNA density, a QC scalar: ``Σ gDNA mass / Σ gDNA effective length`` over both axes.

    A ratio of sums, never a mean of ratios: a rate pooled over unequal supports is not the average of the per-object
    rates. ``0.0`` when there is no support anywhere: an empty library has no density, and a floored division would
    report one.
    """
    total_g = float(
        np.asarray(regions.gdna_mass, dtype=np.float64).sum()
        + np.asarray(boundaries.gdna_mass, dtype=np.float64).sum()
    )
    total_l = float(
        np.asarray(region_eff, dtype=np.float64).sum()
        + np.asarray(boundary_eff, dtype=np.float64).sum()
    )
    return total_g / total_l if total_l > 0.0 else 0.0


def _intergenic_bulk_density(
    region_arrays: "RegionArrays",
    regions: RegionDeconv,
    region_eff: np.ndarray,
) -> tuple[float | None, str | None]:
    """The pooled intergenic gDNA density ``B = (K_ig + ½) / E_ig``, or ``(None, reason)`` when the reference carries
    no intergenic gDNA support or fewer than ``CONSTANTS.calibration.background_rate_shape`` booked intergenic gDNA
    fragments."""
    coarse = coarse_type_array(region_arrays.signature)
    eff = np.asarray(region_eff, dtype=np.float64)
    pool = (coarse == int(RegionType.INTERGENIC)) & (eff > CONSTANTS.calibration.opportunity_floor)
    support = float(eff[pool].sum())
    if support <= 0.0:
        return None, "the reference has no intergenic sequence"
    count = float(np.asarray(regions.gdna_mass, dtype=np.float64)[pool].sum())
    if count < CONSTANTS.calibration.background_rate_shape:
        return None, "insufficient intergenic gDNA to anchor the bulk density"
    return (count + CONSTANTS.calibration.background_rate_shape) / support, None


def _capture_fields(
    s: _SweepInputs,
    substrate: CalibrationSubstrate,
    belief: RegionBelief,
    landscape: DensityLandscape | None,
    regions: RegionDeconv,
    boundaries: RegionDeconv,
    region_eff: np.ndarray,
    boundary_eff: np.ndarray,
    cut_shares: np.ndarray,
) -> tuple[dict, CaptureReading | None]:
    """Publish the decoupled physical intergenic bulk density and the capture reading in uncaptured-baseline units.

    When no solve landscape was fitted (e.g. ``calib_refit_iters == 0``), capture correction is skipped and every
    efficiency and saturation are published as exact 1 with ``gdna_bulk_density=None``. Otherwise the intergenic bulk
    density and the capture reading are computed independently, so intergenic-free references publish active capture
    with ``gdna_bulk_density=None``. ``cut_shares`` is each boundary's conserved gDNA share
    (:func:`~.effective_length.observable_cut_shares`).
    """
    n_regions = int(region_eff.shape[0])
    n_boundaries = int(boundary_eff.shape[0])
    if landscape is None:
        return dict(
            gdna_bulk_density=None,
            gdna_capture_weight=0.0,
            gdna_capture_saturation=1.0,
            gdna_capture_efficiency_region=np.ones(n_regions, dtype=np.float64),
            gdna_capture_efficiency_boundary=np.ones(n_boundaries, dtype=np.float64),
            gdna_capture_resolved_region=np.zeros(n_regions, dtype=bool),
        ), None

    bulk, _bulk_reason = _intergenic_bulk_density(s.region_arrays, regions, region_eff)
    var_gdna_region = on_object_axis(s.chain, belief.var_gdna, REGION, n_regions, fill=np.inf)
    var_gdna_boundary = on_object_axis(
        s.chain, belief.var_gdna, BOUNDARY, n_boundaries, fill=np.inf
    )
    obs_region = np.asarray(substrate.region_contained.count, dtype=np.float64).sum(axis=1)
    obs_boundary = np.asarray(substrate.boundary_unspliced.count, dtype=np.float64).sum(axis=1)

    reading = fit_capture_reading(
        s.region_arrays.signature,
        regions.gdna_mass,
        region_eff,
        obs_region,
        var_gdna_region,
        boundaries.gdna_mass,
        boundary_eff,
        obs_boundary,
        var_gdna_boundary,
        ref_id=s.region_arrays.ref_id,
        boundary_conserved_share=cut_shares,
        n_threads=int(s.config.n_threads),
    )
    return dict(
        gdna_bulk_density=bulk,
        gdna_capture_weight=reading.weight,
        gdna_capture_saturation=reading.saturation,
        gdna_capture_efficiency_region=reading.efficiency_region,
        gdna_capture_efficiency_boundary=reading.efficiency_boundary,
        gdna_capture_resolved_region=reading.resolved_region,
    ), reading


def _log_summary(
    result: CalibrationResult,
    strand: StrandBalance,
    substrate,
    sj,
    reading: CaptureReading | None,
) -> None:
    """Log the sizes, the density scalar, the strand model and the capture reading."""
    flux = np.asarray(substrate.sj.count, dtype=np.float64)
    is_pos = np.asarray(sj.strand) == np.int8(Strand.POS)
    spl_sense = float(np.where(is_pos, flux[:, 0], flux[:, 1]).sum())
    spl_total = float(flux.sum())
    sj_sense_frac = spl_sense / spl_total if spl_total > 0.0 else float("nan")
    if result.gdna_capture_weight == 0.0:
        logger.info(
            "calibration: no capture reading (%s) — every capture efficiency is 1, and effective lengths are not "
            "corrected for capture",
            reading.reason if reading is not None else "no gDNA landscape fitted",
        )
    elif reading is not None:
        bulk_str = (
            f"intergenic bulk {result.gdna_bulk_density:.3e} fragments/bp"
            if result.gdna_bulk_density is not None
            else "no intergenic bulk"
        )
        logger.info(
            "calibration: capture enrichment %.4g× at weight %.4f (%s; gDNA visibility %.4f, RNA share %.4f, "
            "captured share %.4f, %d steps)",
            result.gdna_capture_saturation,
            result.gdna_capture_weight,
            bulk_str,
            reading.visibility_weight,
            reading.rna_share,
            reading.captured_share,
            reading.n_steps,
        )
        if not strand.live:
            logger.warning(
                "calibration: capture detected (weight %.4f) on an unstranded library — "
                "unstranded capture is a known limitation; gDNA may be underestimated "
                "and nascent/annotated RNA inflated",
                result.gdna_capture_weight,
            )
    # the pipeline logs the axes and the density; the junctions' own sense fraction is logged here, beside κ
    logger.debug(
        "calibration: sj sense_frac=%.3f (fitted %.3f, channel %.3f)",
        sj_sense_frac,
        strand.rna_sense_frac,
        strand.channel_kappa,
    )


def _check_sj_axis(sj: "SpliceJunctionGeometry", substrate: CalibrationSubstrate) -> None:
    """Refuse an sj axis whose length disagrees with the payload's: one addressing a different graph would place every
    splice on the wrong boundary."""
    if int(sj.n_sj) != int(substrate.n_sj):
        raise ValueError(
            f"the sj axis has {int(sj.n_sj)} splice junctions but the payload has "
            f"{int(substrate.n_sj)}. Build it with "
            "splice_graph.build_sj_geometry_arrays(index) against the SAME index the payload "
            "was scanned on — a sj axis addressing a different graph would place every splice "
            "on the wrong boundary."
        )


def calibrate(
    payload: "AccumulatorPayload",
    region_arrays: "RegionArrays",
    strand_model: "StrandModels",
    gdna_fl_pmf: "np.ndarray",
    rna_fl_pmf: "np.ndarray",
    config: "CalibrationConfig",
    *,
    sj: "SpliceJunctionGeometry",
    boundary_flags: "np.ndarray",
    diagnostics: CalibrationDiagnostics | None = None,
) -> CalibrationResult:
    """Deconvolve the library into gDNA / RNA per object and publish the :class:`CalibrationResult`.

    The stages run in the module docstring's order. ``sj`` is the splice graph's sj axis
    (:func:`~rigel.calibration.splice_graph.build_sj_geometry_arrays`) in the accumulator's sj slot order, and
    ``boundary_flags`` the graph's per-contiguous-boundary structural bits
    (:func:`~rigel.calibration.splice_graph.build_boundary_flags_array`), carried onto the chain as
    ``RegionStatics.boundary_flags``. A zero ``gdna_density_global`` and a zero per-object gDNA mass are valid outputs.

    ``diagnostics``, a record instruments and tests pass, is filled with the solve's intermediates
    (:class:`~.diagnostics.CalibrationDiagnostics`); production passes none.
    """
    if diagnostics is not None:
        check_diagnostic_size(
            region_arrays.n_regions + region_arrays.n_boundaries,
            lattice_points(config.sweep_logodds_window, config.sweep_logodds_step),
        )
    substrate = CalibrationSubstrate.from_payload(payload, region_arrays)
    _check_sj_axis(sj, substrate)
    inputs = _sweep_inputs(
        payload,
        substrate,
        region_arrays,
        sj,
        gdna_fl_pmf,
        rna_fl_pmf,
        boundary_flags,
        strand_model,
        config,
    )
    belief, landscape = _solve(inputs, None if diagnostics is None else diagnostics.sweep)
    result, cap_reading = _result(inputs, substrate, sj, belief, landscape, gdna_fl_pmf)
    if diagnostics is not None:
        diagnostics.chain = inputs.chain
        diagnostics.geometry = inputs.geometry
        diagnostics.statics = inputs.statics
        diagnostics.substrate = substrate
        diagnostics.sj = sj
        diagnostics.region_arrays = region_arrays
        diagnostics.belief = belief
        diagnostics.landscape = landscape
        diagnostics.capture_reading = cap_reading
        diagnostics.rna_sense_frac = inputs.strand.rna_sense_frac
        diagnostics.background = inputs.background
        diagnostics.departure = inputs.departure
        diagnostics.lock = inputs.lock
    _log_summary(result, inputs.strand, substrate, sj, cap_reading)
    return result


__all__ = ["calibrate"]
