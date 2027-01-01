"""Calibration's entry point: deconvolve each object's unspliced count into ``(RNA+, RNA−, gDNA)``.

Layer 7. This module owns the order the stages run in and the wiring between them; every number it reports comes from a
module below it. An object's composition has four sources: the binomial strand likelihood of its per-strand counts, the
fragments spliced beside it, which its RNA would leave and gDNA does not (:mod:`.splice_evidence`), the messages from its
chain neighbours (:mod:`.messages`), and the population gDNA prior (the density landscape). The solver is the sweep over
the ``N E N E … N`` chain (:mod:`.sweep`)::

    substrate (observation banks on three axes)
      -> chain + geometry + statics               the geometry owns every divisor
      -> strand balance                           κ, and how far one place's strands may lie from it
      -> the locks' departure by the strands      what each locked object's two strands can share: its gDNA
      -> the intergenic background's gDNA law     every intron's count is read against it (the intron abundance model)
      -> the chance that the exons are raised, as capture raises them
      -> the locks' departure by their counts     as far as neither the strands nor capture answer for the excess
      -> the introns' departure prior ε           the library's own, read from its single-strand introns' strands
      -> pass 0: solve_chain with no fitted prior, one forward and one backward pass
      -> refits (calib_refit_iters): fit the gDNA landscape on the belief, solve again what the next fit reads
      -> the no-RNA hypothesis: a sweep at even odds reads each uncertified slot's Bayes factor for "gDNA whole",
         each annotation class's share of objects that hold RNA is fitted, and the final sweep solves under it
      -> chain_region_deconv, chain_boundary_deconv: per-object gDNA / RNA mass
      -> gdna_density_global: the library-average gDNA density (QC)
      -> fit_capture_reading: each object's capture efficiency in canonical uncaptured-baseline units, from its own gDNA
         and the gDNA one fragment length around it. Whether it is capture is settled afterwards
         (``capture_eff_length.fit_capture_response``)

Gate: ``tests/calibration/test_calibrate.py``.
"""

from __future__ import annotations

import logging
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from functools import partial
from typing import TYPE_CHECKING

import numpy as np
from scipy.special import expit, logsumexp, xlogy

from .capture_efficiency import CaptureReading, fit_capture_reading
from .diagnostics import CalibrationDiagnostics, SweepDiagnostics, check_diagnostic_size
from .effective_length import crossing_eff_length, observable_cut_shares
from .gdna_density import (
    BackgroundLaw,
    above_background,
    background_chance,
    background_law,
    log_negbinom,
)
from .intron_departure import DepartureFit, fit_departure_prior
from .landscape import DensityLandscape, fit_landscape
from .lock_departure import (
    LockFit,
    both,
    excess_is_gdna,
    fit_lock_by_count,
    fit_lock_departure,
    log_one_strand,
)
from .messages.silent import SilentPolicy
from .messages.transfer import TransferPolicy
from .numeric import integrate_near, unit_leggauss
from .region_chain import (
    BOUNDARY,
    REGION,
    RegionChain,
    build_region_chain,
    on_object_axis,
)
from .region_geometry import (
    RegionBelief,
    RegionGeometry,
    RegionStatics,
    at_one_place,
    build_region_geometry,
    build_region_statics,
    g1_locked,
    init_beliefs,
    object_rows,
    region_gdna_geometry,
)
from .result import CalibrationResult
from .rna_presence import (
    atom_log_odds,
    certified,
    exonic_blocks,
    fit_presence,
    presence_class,
)
from .signature import RegionType, coarse_type_array
from .simplex_logodds import logodds_grid
from .splice_evidence import splice_evidence
from .strand_balance import StrandBalance, fit_strand_balance
from .substrate import CalibrationSubstrate
from .sweep import (
    RegionDeconv,
    chain_boundary_deconv,
    chain_region_deconv,
    prepare_chain,
    solve_chain,
)
from ..config import CONSTANTS
from ..native import TiltCache
from ..types import Strand

if TYPE_CHECKING:
    from ..config import CalibrationConfig
    from ..scan_payload import AccumulatorPayload
    from ..strand_model import StrandModels
    from .region_arrays import RegionArrays
    from .splice_graph import SpliceJunctionGeometry

logger = logging.getLogger(__name__)


def _gene_edges(chain: RegionChain, statics: RegionStatics, eff: np.ndarray) -> np.ndarray:
    """The slots of the boundaries, with room for a fragment, between an exon and an intergenic region."""
    region_type = np.asarray(statics.region_type)
    flanks = np.stack([np.asarray(chain.left, np.int64), np.asarray(chain.right, np.int64)])
    at = np.flatnonzero((np.asarray(chain.kind) == BOUNDARY) & (flanks >= 0).all(axis=0))
    at = at[eff[at] > CONSTANTS.calibration.opportunity_floor]
    kinds = np.sort(region_type[flanks[:, at]], axis=0)
    pair = np.sort([int(RegionType.EXON), int(RegionType.INTERGENIC)])
    return at[(kinds == pair[:, None]).all(axis=0)]


def _exons_raised(
    chain: RegionChain,
    unique: RegionGeometry,
    region_type: np.ndarray,
    length: np.ndarray,
    background: BackgroundLaw,
    strand: StrandBalance,
    n_threads: int = 1,
) -> float:
    """The chance that the library's exons hold captured gDNA.

    A probe pulls down whole fragments. So the gDNA that a probe on an exon catches reaches out of the exon on both of
    its sides, by as much as a fragment is long, and a fragment that lies wholly in the intron beside it cannot have
    touched the probe. An exon is raised if more fragments cross both of its ends than the background and the introns of
    its gene foretell. An end that holds fewer is no evidence. Whatever else may raise an exon fails there. RNA that
    keeps its introns, and gDNA that the sample holds in more copies, fill the introns as they cross the ends, so an
    exon counts as far as what lies on either side of it holds the background alone. That matters most where the RNA was
    amplified before it was cut: one molecule then leaves many fragments. But only an intron with room for a fragment
    can show it. One that has little is empty whatever RNA keeps it, so an end shows no more for a probe than the
    emptiness beyond it shows against what goes on across the end. A transcript that starts, ends or splices where the
    annotation has none raises one end. Beside splices some reads run on into the intron, so an exon counts by the part
    of what crosses its ends that as many as are spliced there do not account for. A fragment that spans a short exon
    crosses both ends, so the two together count for less by the part that does. Exons on whose ends the transcripts do
    not agree are not read.

    gDNA lies on both strands evenly and RNA on one (:func:`.log_one_strand`). Each end is read by itself, so RNA of
    opposite strands at the two does not pass for gDNA. Of the unspliced fragments only those that fit one place count
    (``unique``); a spliced one counts whole at its junctions.

    A gene is one piece of evidence, however many exons it has, and genes with no intergenic region between them are one
    together. It weighs by how much likelier its counts are if a share of its exons is raised, any as likely as another,
    than if none is, so nothing is asked of an exon that a panel leaves out, as most do the outer ones. What raises a
    gene is gDNA, or RNA that the annotation lacks. That may lie on both strands evenly, in as many genes as
    ``CONSTANTS.calibration.rna_on_both_strands`` allows, so the strands of one gene count for one over that at most. And
    captured gDNA stands at one level, RNA at one of its own in each gene, any as likely as another.

    All genes of the annotation count, and all their exons beside an intron, whatever they hold and however short the
    intron is. So no fragment brings one in. The genes without such an exon count as not raised, and a few genes with
    introns do not stand for a genome without. In any library RNA raises some genes. How many is not known, and
    ``CONSTANTS.calibration.raised_by_rna`` is the mean of their share. Where the library was captured, any share of the
    others may be raised beside them, one as likely as another. The chance is that of the second against the first, as
    likely as each other beforehand, over every share and any one level. Before any gene is read as many more count as
    not raised as RNA raises one among. So a library that shows nothing is taken for uncaptured, and so is one of a few
    genes. Where none can be read the chance is that of a library that shows nothing, and the RNA may still show
    capture.

    All of that is the chance at a known rate of the background. Where few fragments lie between the genes the rate is not
    known, and one more of them could decide. So the chance is the mean over the rate's own posterior, at the medians of
    equally likely parts of it (:meth:`.BackgroundLaw.at_rates`). None is left out, for between two rates the chance may
    move and come back: the octaves of the captured level start at the rate. ``n_threads`` is the thread budget (0: every
    core); each thread takes whole rates, so the chance is bit-identical at every count."""
    constants, departs = CONSTANTS.calibration, background.departure
    half = constants.background_rate_shape
    count, gdna = region_gdna_geometry(unique)
    rna = np.asarray(unique.eff_rna, np.float64)
    room = np.minimum(gdna, rna) > constants.opportunity_floor
    # an exon beside an intron without room is read too, and shows nothing for a probe
    gdna, rna = (np.maximum(x, constants.opportunity_floor) for x in (gdna, rna))
    left, right = np.asarray(chain.left), np.asarray(chain.right)
    region = np.asarray(chain.kind) == REGION
    # the genes, or genes that overlap, lie between two intergenic regions or a reference's ends
    gene_of = np.cumsum((region & (region_type == RegionType.INTERGENIC)) | (left < 0))
    exon = np.flatnonzero(region & (region_type == RegionType.EXON) & (left >= 0) & (right >= 0))
    genes = np.unique(gene_of[exon]).size
    end = np.stack([left[exon], right[exon]])
    beyond = np.stack([left[end[0]], right[end[1]]])
    intron = region_type[beyond] == RegionType.INTRON
    read = (room[end] & (region_type[beyond] != RegionType.EXON)).all(axis=0)
    read &= intron.any(axis=0)
    exon, end, beyond, intron = exon[read], end[:, read], beyond[:, read], intron[:, read]
    # the exons lie in the genome's order: where those of each gene begin, and the gene of each
    first = np.flatnonzero(np.diff(gene_of[exon], prepend=-1))
    gene = np.repeat(np.arange(first.size), np.diff(first, append=exon.size))

    # what lies in the introns of a gene, and how much of it an end has room for, by the lengths of whichever origin's
    # fragments lie there
    introns = np.unique(beyond[intron])
    of = np.searchsorted(gene_of[exon[first]], gene_of[introns])
    held, gdna_room, rna_room = (np.bincount(of, x[introns])[gene] for x in (count, gdna, rna))
    n = count[end]
    ratio = np.maximum(gdna[end] / gdna_room, rna[end] / rna_room)
    # an end may depart for a reason of its own, or hold RNA, which lies on one strand but as often as anything departs
    strands = np.moveaxis(np.asarray(unique.unspliced_count)[end], -1, 0)
    one_strand = log_one_strand(*strands, strand.rna_sense_frac, strand.spread)
    departed = np.logaddexp(np.log1p(-departs) + one_strand, np.log(departs))
    departed += np.log(departs) - np.log1p(n)
    # what goes on across an end lies beyond it too, and as densely. By chance nothing does in one case of
    # (1 + beyond_room)^(n + half), and an end shows no more for a probe than that
    beyond_room = np.minimum(gdna[beyond] / gdna[end], rna[beyond] / rna[end])
    at_most = (n + half) * np.log1p(beyond_room)
    # of what crosses an end this part spans the exon and crosses the other too
    crossing = gdna[end].mean(axis=0)
    spanning = np.clip((gdna[exon] + crossing - length[exon]) / crossing, 0.0, 1.0)
    spliced = np.stack([unique.sj_count_hi[end[0]], unique.sj_count_lo[end[1]]]).sum(axis=2)
    shares, weights, *_ = unit_leggauss(constants.integral_nodes, 1)
    most = 0.5 * np.log(np.finfo(np.float64).max)
    evenly, among = constants.rna_on_both_strands, 1.0 / constants.raised_by_rna
    # genes that cannot be read count as not raised, and beforehand as many more as RNA raises one among
    unread = genes - first.size + among

    def over_shares():
        """The log of the integral of a likelihood over all shares, for likelihoods much like each other: each is looked for
        where the last one lay."""
        window = (0.0, 1.0)

        def over(log_likelihood):
            nonlocal window
            whole, *_, window = integrate_near(log_likelihood, *window)
            return whole

        return over

    def chance_at(law: BackgroundLaw) -> float:
        """The chance where the background's rate is known to be the law's."""
        # what an end holds if nothing raises it, or less: what the background gives it, or the introns of the gene together
        rate = np.exp(law.log_rate)
        own = rate * gdna[end]
        foretold = np.maximum(own, (held + half) * ratio)
        size = foretold**2 / (own**2 / law.size + (held + half) * ratio**2)
        # too few fragments are no evidence: where an end holds less than foretold its law is no wider than that of a
        # raised end, whose size is 1
        size = np.where(n < foretold, np.maximum(size, 1.0), size)
        ordinary = np.log1p(-departs) + log_negbinom(n, np.minimum(n, foretold), size)
        alone = np.logaddexp(ordinary, departed)

        # what raised ends hold, by octaves of the level from the background's to the densest end's
        lowest = max(rate, half / max(gdna[end].sum(), half))
        octaves = np.arange(np.log2(max((n / gdna[end]).max(initial=0.0) / lowest, 1.0)) + 1.0)
        means = lowest * 2.0 ** octaves[:, None, None] * gdna[end]
        raised = np.minimum(xlogy(n, means) - (n + 1.0) * np.log1p(means) - alone, at_most)
        # an exon counts as far as what lies on either side is at the background, and by the part of what crosses its ends
        # that as many as are spliced there do not account for
        counts = background_chance(count[beyond], gdna[beyond], law)
        counts = (counts * (n + half) / (n + half + spliced)).prod(axis=0)

        def by_gene(shown):
            """What each gene shows for a share of its exons being raised, any as likely as another, over none."""
            gain = counts * np.expm1(np.minimum((1.0 - 0.5 * spanning) * shown.sum(axis=0), most))
            rows = np.array([np.add.reduceat(np.log1p(share * gain), first) for share in shares])
            return logsumexp(rows, axis=0, b=weights[:, None])

        by_gdna = np.array([by_gene(shown) for shown in raised])
        by_rna = np.array([by_gene(shown + one_strand) for shown in raised])
        # what the strands of one gene can show for gDNA ends here
        by_rna = np.logaddexp(np.log1p(-evenly) + by_rna, np.log(evenly) + by_gdna)
        # captured gDNA has one level, and RNA one of its own in each gene, any as likely as another
        by_rna = logsumexp(by_rna, axis=0) - np.log(octaves.size)

        def library(by_gdna, any_share):
            """How likely the genes' counts are where RNA raises a share of them, whose mean is known, and capture a share
            of the others, over all shares of the one and those of the other that ``any_share`` takes."""
            # what a gene of many raised exons shows beyond what a number holds, it shows for both
            both = np.maximum(np.maximum(by_gdna, by_rna) - most, 0.0)
            # most genes hold little and show the same to one part in ``among``
            gains = np.rint(among * np.expm1(np.stack([by_gdna, by_rna]) - both)) / among
            gains, alike = np.unique(gains, axis=1, return_counts=True)

            def at(some, rest):
                beside = (1.0 - some) * rest
                shown = np.log1p(np.multiply.outer(beside, gains[0]) + some * gains[1]) @ alike
                return shown + unread * np.log1p(-some - beside) + (among - 2.0) * np.log1p(-some)

            return both.sum() + over(
                lambda t: np.array([any_share(partial(at, some)) for some in t])
            )

        over = over_shares()
        captured = logsumexp([library(shown, over_shares()) for shown in by_gdna])
        captured -= np.log(octaves.size)
        uncaptured = library(by_rna, lambda at: at(0.0))
        return float(expit(captured - uncaptured))

    # the rate is known as well as the fragments between the genes show it, and each of its quantiles counts the same
    laws = background.at_rates(constants.integral_nodes - 1)
    with ThreadPoolExecutor(min(len(laws), n_threads) or None) as pool:
        chance = float(np.mean(list(pool.map(chance_at, laws))))
    logger.info(
        "calibration: %d of %d genes have an exon beside an intron that can be read. The chance that capture raised the "
        "exons is %.4g",
        first.size,
        genes,
        chance,
    )
    return chance


def _fit_gdna_hyperprior(
    chain,
    belief,
    statics,
    mass_global,
    eff_global,
    *,
    known,
    captured: float = 1.0,
    prev=None,
    n_threads: int = 1,
):
    """Select the training substrate from the chain and fit the :class:`DensityLandscape` on the deconvolved gDNA.

    The landscape is ψ's gDNA arm in the next refit's solve; no message reads it. Returns ``None`` only where no slot has
    room for a fragment. The estimator in :mod:`.landscape` is component-agnostic, so the selection is this function's
    whole job, decided on three separate axes:

    * identifiability: a region that sequenced no unspliced mass holds no gDNA, whatever its composition, and trains as a
      zero-count anchor. "No gDNA here" is the strongest depletion evidence there is, and it grounds the depleted mode.
    * location: a slot whose posterior's middle half is wider than ``CONSTANTS.landscape.located_var`` in ``log f_g``
      (one fragment's ``Var(log c) = 1/c``) has no location and is excluded. How much one that has a location counts is
      a continuous weight, by the width of its central 95 % (``landscape._reliability``). The two differ where a slot
      most likely holds gDNA and may hold none: it shows where captured gDNA lies, at a small weight.
    * geometry: boundaries are excluded, but for the genes' edges below. They cross rather than contain and are rarely
      truly enriched, so their two-flank mixture would fill the valley between the two modes.

    The exons have a law of their own, since probes are laid on exons: how much gDNA one holds in a captured library is
    another matter than how much an intron does. It starts from the law of everything else and leaves it only where the
    exons' own gDNA cannot lie there (:func:`.landscape._render`).

    ``known`` is how far each slot's gDNA is known otherwise than by the law, in ``[0, 1]`` (:meth:`_SweepInputs.known`):
    a slot trains if it is above 0, and counts as far as it goes.

    ``captured`` is how far the exons may hold gDNA that capture put there (:attr:`_SweepInputs.capture_weight`). For the
    rest they are read by the law of what holds gDNA alone or shows how much it holds: the regions off the exons and the
    genes' outer edges, which in a compact genome are most of it. Each exon with room for a fragment counts for that law as
    far as nobody captured the library, whatever is known of it, and for the exons' own only as far as its gDNA is known
    too. So a few exons that show little do not make a law for all."""
    region = np.asarray(chain.kind) == REGION
    exon = region & (statics.region_type == RegionType.EXON)
    constants = CONSTANTS.calibration
    has_room = eff_global > constants.opportunity_floor
    empty = mass_global <= constants.mass_floor
    located = np.asarray(belief.error_gdna, np.float64) ** 2 <= CONSTANTS.landscape.located_var
    # The grid must span every slot the prior is read at, regions and boundaries alike (`fit_landscape`'s
    # ``domain``), so the training cut changes which kernels are summed and never the axis. Otherwise a gDNA-free
    # library whose exons are all uninformative would train on its anchors alone and collapse the grid to the floor.
    in_domain = np.flatnonzero(has_room)
    if not in_domain.size:
        return None
    domain = (mass_global.take(in_domain), eff_global.take(in_domain))
    # A slot whose only evidence is a bound, or which has none, does not train the prior
    # (`RegionBelief.has_composition`, which the sweep publishes): its value is where the prior put it, so training on
    # it would re-seed the landscape's tail at the density its own total implies. The anchor trains regardless: it is a
    # structural statement, not a solve.
    trains = has_room & (empty | ((known > 0.0) & located))

    def fit(chosen, before, every=False):
        at = np.flatnonzero(chosen)
        mass = mass_global.take(at)
        return fit_landscape(
            np.asarray(belief.f_g, dtype=np.float64).take(at) * mass,
            mass,
            eff_global.take(at),
            np.asarray(belief.var_gdna, dtype=np.float64).take(at),
            anchor=empty.take(at),
            weight=np.where(empty, 1.0, known).take(at),
            prev=before,
            domain=domain,
            every=every,
            n_threads=n_threads,
        )

    # the previous refit's landscape: the E-step on the location-free kernels (`landscape._render`)
    off = region & ~exon
    law = beside = fit(trains & off, prev)
    if captured < 1.0:
        off[_gene_edges(chain, statics, eff_global)] = True
        beside = fit(trains & off, prev)
    exons = beside.logP
    if captured > 0.0:
        start = law if prev is None else replace(prev, logP=prev.exons)
        own = fit(trains & exon, start, every=True)
        theirs, common = captured * own.weight, (1.0 - captured) * np.count_nonzero(exon & has_room)
        # every law is fitted on the grid of one domain
        with np.errstate(divide="ignore"):
            exons = np.logaddexp(np.log(theirs) + own.logP, np.log(common) + exons)
            exons -= np.log(theirs + common)
    return replace(law, exons=exons)


def lattice_points(window: float, step: float) -> int:
    """The λ lattice's point count for the bracket ``λ ∈ [−L, L]`` at ``step``: ``K = round(2L/step) + 1``.

    The step stays fixed when the landscape widens the bracket (:func:`_sweep`) and the point count follows. The
    bracket and the resolution are separate knobs: widening ``L`` at a fixed count would coarsen the lattice, and a
    result would then move with the bracket instead of saturating, which masks a truncated bracket. Rounding keeps the
    step to within half a point.
    """
    return int(round(2.0 * float(window) / float(step))) + 1


@dataclass(frozen=True, slots=True)
class _SweepInputs:
    """Everything a sweep reads, fixed for the whole calibration: the chain, its statics and geometry, the region
    arrays, the strand model, the policy, the config, the per-slot gDNA support ``(mass_global, eff_global)`` the
    landscape prior is fit and read on, the intergenic background's gDNA law every intron is read against, carrying the
    introns' departure prior, and that prior's fit.

    ``lock`` is the locks' departure on the slot axis (:func:`_lock`, :func:`_lock_by_count`), and ``message_geometry`` the
    geometry the sweep reads: ``geometry`` with each locked slot's count at the part of it that is still a lock (:func:`_locked_at`). It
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
    #: per slot, the fragments that support its RNA and the spliced ones expected of it if it is all RNA
    #: (:func:`.splice_evidence.splice_evidence`), whether a spliced fragment certifies RNA there
    #: (:func:`.rna_presence.certified`), and whether it lies in an exon, or between two that meet
    #: (:func:`.rna_presence.exonic_blocks`)
    splices: np.ndarray
    rna_certified: np.ndarray
    exonic: np.ndarray

    #: The chance that the exons are raised, so that capture may have put gDNA there (:func:`_exons_raised`).
    exons_raised: float = 1.0

    @property
    def capture_weight(self) -> float:
        """How far gDNA that capture put on the exons is allowed for in the solve. The strands measure an exon's gDNA as far
        as they keep their information (:attr:`.StrandBalance.information`). For the rest it is allowed for at the chance
        that the exons are raised. It weighs the exons' own gDNA law, the no-RNA hypothesis at an exon from which no
        splice is expected, how far a missing splice and what neighbours tell of an exon's composition count there, and
        how far RNA that follows gDNA's readings of its own capture shows that they are one
        (``capture_eff_length.fit_capture_response``)."""
        kept = self.strand.information
        return kept + (1.0 - kept) * self.exons_raised

    @property
    def one_strand(self) -> np.ndarray:
        """``bool[n_slots]``: the slots whose strands bear on their gDNA: one strand alone may hold RNA there."""
        return np.asarray(self.statics.free_pos) != np.asarray(self.statics.free_neg)

    def known(self, belief) -> np.ndarray:
        """``float64[n_slots]``: how far a slot's gDNA is known otherwise than by the law that ``belief`` was solved under.
        It is known where a count is evidence of its composition, its own or a neighbour's (``belief.counted``), and at an
        exon only if no spliced fragment certifies RNA there; so it is where an exon's fragments predict more splices than
        are seen, though that bounds its RNA and does not measure it. Where strands alone show it, the slot's own or those a
        neighbour's composition rests on, it is known as far as they keep their information. Where RNA is known to be
        there and the strands are uninformative, an exon's gDNA is what the prior left of it."""
        seen, expected = self.splices.T
        exon = np.asarray(self.statics.region_type) == RegionType.EXON
        open_exon = ~exon | ~self.rna_certified
        by_count = open_exon & (belief.counted | (exon & (expected > seen + 1.0)))
        by_strands = (exon & self.one_strand) | (open_exon & belief.has_composition)
        return np.where(by_count, 1.0, np.where(by_strands, self.strand.information, 0.0))

    @property
    def trains(self) -> np.ndarray:
        """``bool[n_slots]``: the slots whose solution the landscape's next fit can read (:func:`_fit_gdna_hyperprior`),
        all that is requested of a refit's sweep: the regions, less the exons whose gDNA nothing can show whatever a
        neighbour sends them (:meth:`known`)."""
        region = np.asarray(self.chain.kind) == REGION
        exon = np.asarray(self.statics.region_type) == RegionType.EXON
        shown = self.one_strand & (self.strand.information > 0.0)
        return region & (~exon | shown | ~self.rna_certified)

    @property
    def intergenic(self) -> BackgroundLaw:
        """The background's law as the intergenic regions were fitted: the introns' departure carries no information on
        theirs."""
        return replace(self.background, departure=self.config.intron_departure_prior)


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

    Every reader of the strands takes one law of them (:class:`.StrandBalance`): the library's rate and how far one
    place's may lie from it. A library with no spliced read is at κ = ½, where the strands are uninformative, never an
    error."""
    chain = build_region_chain(payload.ref_region_offsets, payload.ref_boundary_offsets)
    geometry = build_region_geometry(chain, substrate, region_arrays, sj, gdna_fl_pmf, rna_fl_pmf)
    statics = build_region_statics(chain, region_arrays, boundary_flags)
    strand = fit_strand_balance(strand_model)
    mass_global, eff_global = region_gdna_geometry(geometry)
    lock = _lock(statics, geometry, strand)
    # The pool's fit estimates how many of its own regions RNA reached. The introns' rows are read at the run's departure,
    # or at the library's own where its strands measure one. The law reads an intergenic region's gDNA count, so its
    # share.
    background = _background(
        chain,
        statics,
        _locked_at(geometry, lock, lock.share),
        config.intron_departure_prior,
        int(config.n_threads),
    )
    blocks = exonic_blocks(chain, region_arrays.signature)
    splices = splice_evidence(
        chain,
        statics,
        geometry,
        region_arrays,
        sj,
        np.asarray(substrate.sj.total_count, np.float64),
        rna_fl_pmf,
        blocks,
    )
    rna_certified = certified(chain, statics, geometry, region_arrays.signature, blocks)
    raised = _exons_raised(
        chain,
        at_one_place(geometry, chain, substrate),
        np.asarray(statics.region_type),
        (region_arrays.end - region_arrays.start)[np.asarray(chain.obj_idx)],
        background,
        strand,
        int(config.n_threads),
    )
    logger.info(
        "calibration: a fragment's strand keeps %.4g of its information: RNA lies on the sense strand at %.4f, and one "
        "place's rate %.4f from it",
        strand.information,
        strand.rna_sense_frac,
        strand.spread,
    )
    lock = _lock_by_count(statics, geometry, lock, background, strand, raised)
    departure = _departure(chain, statics, geometry, strand, background, config)
    background_final = replace(background, departure=departure.departure)
    # The sweep reads a locked slot's count as a structurally pure gDNA count, which gives the exon beside it a lower
    # bound on the gDNA it holds. Only the part of the count that is still a lock is that. What a departed lock holds of
    # gDNA is an estimate with a width, as any single-strand slot's is, and no such estimate is sent to a neighbour as a
    # pure count.
    message_geometry = _locked_at(geometry, lock, lock.kept)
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
        splices=splices,
        rna_certified=rna_certified,
        exonic=(blocks[0] >= 0) | (blocks[1] >= 0),
        exons_raised=raised,
    )


def _lock(statics, geometry, strand: StrandBalance) -> LockFit:
    """The locks' departure for this library as its strands show it (`lock_departure.fit_lock_departure`), on the slot
    axis: a slot the annotation admits no RNA strand at holds gDNA on both genome strands evenly, so what one strand
    holds beyond the other is not gDNA, and the fit gives each locked slot its gDNA share. A slot that admits a strand is
    not a lock and keeps share 1 here; the solve reads its strands. Where the strands are uninformative every lock stands until
    its count is read (:func:`_lock_by_count`)."""
    locked = _locked_slots(statics)
    count = np.asarray(geometry.unspliced_count, np.float64)[locked]
    fit = fit_lock_departure(count[:, 0], count[:, 1], strand.rna_sense_frac, strand.spread)
    _log_lock(fit, count, f"their strands support it over the lock by {fit.evidence:.1f} nats")
    return _on_slots(fit, locked)


def _lock_by_count(
    statics,
    geometry,
    lock: LockFit,
    background: BackgroundLaw,
    strand: StrandBalance,
    exons_raised: float,
) -> LockFit:
    """``lock``, the locks' departure by the strands, with what the counts show beside it, on the slot axis: what the
    strands leave of a locked slot's count as gDNA is gDNA as far as the background explains it, or at the chance that an
    excess is (`lock_departure.excess_is_gdna`, `lock_departure.fit_lock_by_count`), which is ``exons_raised`` where the
    strands are uninformative. The strands' reading alone where the library has no background to read."""
    locked = _locked_slots(statics)
    locked &= np.asarray(geometry.eff_gdna, np.float64) > CONSTANTS.calibration.opportunity_floor
    if not background.informative or not np.isfinite(background.log_rate):
        locked[:] = False
    split = np.asarray(geometry.unspliced_count, np.float64)[locked]
    count, room = split.sum(axis=1), np.asarray(geometry.eff_gdna, np.float64)[locked]
    chance, often = excess_is_gdna(
        *split.T,
        lock.support[locked],
        strand.rna_sense_frac,
        strand.spread,
        np.exp(background.log_rate) * room,
        1.0 - background_chance(count, room, background),
        exons_raised,
        strand.information,
    )
    fit = fit_lock_by_count(lock.share[locked] * count, room, background, chance)
    out = both(lock, _on_slots(fit, locked))
    _log_lock(
        replace(out, share=out.share[locked]),
        count[:, None],
        f"read from their counts too, an excess of them being gDNA at {often:.4g}",
    )
    return out


def _locked_slots(statics) -> np.ndarray:
    return g1_locked(
        np.asarray(statics.free_pos, dtype=bool), np.asarray(statics.free_neg, dtype=bool)
    )


def _log_lock(fit: LockFit, count, how: str) -> None:
    logger.info(
        "calibration: the locks' departure %.4g from %d locked objects holding a fragment, %s; %.1f of their %d "
        "fragments are read as gDNA",
        fit.departure,
        fit.n_objects,
        how,
        float((fit.share * count.sum(axis=1)).sum()),
        int(count.sum()),
    )


def _on_slots(fit: LockFit, locked: np.ndarray) -> LockFit:
    """``fit`` on the slot axis: a slot off the locks is all gDNA here."""

    def on_slots(values, default):
        out = np.full(locked.shape[0], default, dtype=np.float64)
        out[locked] = values
        return out

    return replace(
        fit,
        support=on_slots(fit.support, 0.0),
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
    """The initial belief with each locked slot at the share its lock keeps: its gDNA share, the transcribed remainder by strand, and the variance of the share's log. A locked slot is never solved, so this is its solution; a lock that stands is ``{0, 0, 1}`` at variance 0. The variance stands for both of the belief's widths. It is mostly the wider of the two, so the capture reader gives a departed lock less weight than its evidence supports."""
    if lock.departure == 0.0:
        return belief
    departed = lock.share < 1.0
    return replace(
        belief,
        f_pos=np.where(departed, lock.rna_pos, belief.f_pos),
        f_neg=np.where(departed, lock.rna_neg, belief.f_neg),
        f_g=np.where(departed, lock.share, belief.f_g),
        var_gdna=np.where(departed, lock.variance, belief.var_gdna),
        error_gdna=np.where(departed, np.sqrt(lock.variance), belief.error_gdna),
    )


def _background(chain, statics, geometry, departure: float, n_threads: int = 1) -> BackgroundLaw:
    """The intergenic regions' gDNA law (`gdna_density.background_law`): their unspliced count over their gDNA
    opportunity. An intergenic region admits no RNA strand, so it is the library's one structurally pure gDNA pool, and
    the intron abundance model reads every intron's count against its law. The fit separates the regions that
    unannotated transcription reached. ``departure`` is the run's ``calibration.intron_departure_prior``, which the
    introns are read with."""
    region_type = statics.region_type
    eff = np.asarray(geometry.eff_gdna, np.float64)
    pool = (np.asarray(chain.kind) == REGION) & (region_type == RegionType.INTERGENIC)
    pool &= eff > CONSTANTS.calibration.opportunity_floor
    counts, _ = region_gdna_geometry(geometry)
    law = background_law(counts[pool], eff[pool], departure, n_threads)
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
    config,
) -> DepartureFit:
    """The introns' departure prior for this library (`intron_departure.fit_departure_prior`), its mode the run's
    ``calibration.intron_departure_prior``. A single-strand intron's RNA splits between the genome strands by κ and its
    gDNA evenly, so its count on the strand opposite its annotation, given its count, reads its gDNA against the law.
    An intron that admits both strands has no such reading. At κ = ½ the strands are uninformative, so an unstranded library
    keeps the setting."""
    region_type = statics.region_type
    fp = np.asarray(statics.free_pos, dtype=bool)
    fn = np.asarray(statics.free_neg, dtype=bool)
    intron = (np.asarray(chain.kind) == REGION) & (region_type == RegionType.INTRON) & (fp ^ fn)
    count = np.asarray(geometry.unspliced_count, np.float64)[intron]  # by genome strand
    plus = fp[intron]
    setting = float(config.intron_departure_prior)
    window = float(config.sweep_logodds_window)
    lam, _ = logodds_grid(lattice_points(window, config.sweep_logodds_step), window)
    fit = fit_departure_prior(
        np.where(plus, count[:, 0], count[:, 1]),
        np.where(plus, count[:, 1], count[:, 0]),
        np.asarray(geometry.eff_gdna, np.float64)[intron],
        law,
        strand.rna_sense_frac,
        setting,
        lam,
        int(config.n_threads),
        strand.spread,
        strand.information,
    )
    logger.info(
        "calibration: the introns' departure prior %.4g from %d single-strand introns holding a fragment; their "
        "strands support it over the run setting %.4g by %.1f nats%s",
        fit.departure,
        fit.n_introns,
        setting,
        fit.evidence,
        "" if strand.rna_sense_frac != 0.5 else " (the strands are not read)",
    )
    return fit


def _policy(config, strand: StrandBalance):
    """The message-composition policy the config names (``CalibrationConfig`` refuses any other name, since an arm
    that silently ran a different policy than it names could not be trusted). The transfer policy reads the library's
    κ."""
    if config.message_policy == "silent":
        return SilentPolicy()
    return TransferPolicy(kappa=strand.rna_sense_frac)


def _init_belief(s: _SweepInputs):
    """The belief before any sweep: all gDNA, each departed locked slot at the share its lock keeps (:func:`_lock_belief`)."""
    return _lock_belief(init_beliefs(s.statics), s.lock)


def _sweep(
    s: _SweepInputs,
    belief,
    prior,
    diagnostics: SweepDiagnostics | None,
    shared: dict,
    *,
    requested: np.ndarray | None = None,
    presence: np.ndarray | None = None,
    atom_out: np.ndarray | None = None,
):
    """One sweep of the chain under the composition prior ``prior`` (``None``: the prior-free pass), solving the
    ``requested`` slots (``None``: every one). It writes over ``belief``, whose other slots it keeps.

    The λ bracket is ``max(the configured window, the prior's own demand)``. ψ evaluates the landscape at
    ``log ρ = log f + log M − log E`` and can only offer ``f ∈ [σ(−L), σ(L)]``, so a bracket narrower than the prior's
    support would make the result depend on ``L``. The demand is derived (`required_logodds_window`), never chosen.
    The step stays fixed, so the point count scales with the bracket (:func:`lattice_points`); the tilt axis θ is a
    share with no bracket and does not scale, which keeps the ambiguous cube linear in the bracket. Each message is
    priced inside the sweep from the two nodes' own counts, so nothing is fitted here.

    ``shared`` is what the calibration's sweeps use alike (:func:`_solve`).

    ``presence`` is the no-RNA hypothesis at each slot, or ``None`` for a sweep without it: the prior probability that
    the slot holds RNA, 1 where it has no atom. It becomes the atom's prior odds (`rna_presence.atom_log_odds`), and
    ``atom_out`` is written with each solved slot's posterior odds of the atom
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
    atom = None if presence is None else atom_log_odds(presence)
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
        splices=s.splices,
        splice_weight=s.capture_weight,
        policy=s.policy,
        block_slots=cfg.sweep_block_slots,
        n_threads=int(cfg.n_threads),
        diagnostics=diagnostics,
        requested=requested,
        atom=atom,
        atom_out=atom_out,
        overwrite_belief=True,
        **shared,
    )


def _solve_with_no_rna(
    s: _SweepInputs, belief, landscape, diagnostics: SweepDiagnostics | None, shared: dict
):
    """The final solve, under the no-RNA hypothesis (:mod:`.rna_presence`): an object holds RNA with its annotation
    class's probability ε, and otherwise every unspliced fragment it holds is gDNA.

    A slot is eligible if the sweep solves it (it admits an RNA strand and holds a fragment) and no spliced molecule
    certifies RNA at it. Of some exons, and of the boundary where two of them meet, no splice is expected whatever RNA they
    hold: no junction leaves them, or a transcript of one exon covers them. As far as the strands keep no information
    nothing else could certify their RNA, so that nothing does is no evidence against it. What can fill such an exon with
    gDNA is then capture, so the hypothesis is offered there at :attr:`_SweepInputs.capture_weight`. One sweep under ``landscape`` solves the eligible slots with each one's atom
    at ε = ½, even prior odds, so the posterior odds it reads back are the slot's Bayes factor for "no RNA". Each class's ε is fitted on those, and the final sweep solves every slot again, each
    eligible one with its atom at its class's ε and every other as the refits solved it.

    The atom enters ψ alone: the messages, the landscape and the locks are the refits', so the hypothesis can only move
    a slot toward gDNA. ``diagnostics`` is filled by the last sweep."""
    count, _ = region_gdna_geometry(s.message_geometry)
    solved = (np.asarray(s.statics.free_pos, bool) | np.asarray(s.statics.free_neg, bool)) & (
        count > 0.0
    )
    no_splice = s.exonic & (s.splices[:, 1] == 0.0)
    offered = np.where(no_splice, s.capture_weight, 1.0)
    open_to = solved & ~s.rna_certified
    eligible = open_to & (offered > 0.0)
    logger.info(
        "calibration: the no-RNA hypothesis is offered to %d of %d solved slots; a spliced molecule certifies RNA at %d",
        int(eligible.sum()),
        int(solved.sum()),
        int((solved & s.rna_certified).sum()),
    )
    if s.capture_weight < 1.0:
        logger.info(
            "calibration: in %d of them, exons from which no splice is expected, it is offered at %.4g",
            int((open_to & no_splice).sum()),
            s.capture_weight,
        )
    if not eligible.any():
        return _sweep(s, belief, landscape, diagnostics, shared, requested=solved)
    log_odds = np.full(int(s.chain.n_slots), np.nan)
    _sweep(
        s,
        belief,
        landscape,
        None,
        shared,
        requested=eligible,
        presence=np.where(eligible, 0.5, 1.0),
        atom_out=log_odds,
    )
    presence = fit_presence(presence_class(s.chain, s.statics), eligible, log_odds, offered)
    held = presence[presence < 1.0]
    logger.info(
        "calibration: the slots' prior chances of holding RNA under it run from %.4g to %.4g",
        float(held.min()) if held.size else 1.0,
        float(held.max()) if held.size else 1.0,
    )
    return _sweep(
        s,
        belief,
        landscape,
        diagnostics,
        shared,
        requested=solved,
        presence=presence,
    )


def _solve(s: _SweepInputs, diagnostics: SweepDiagnostics | None):
    """The phases; returns ``(belief, landscape)``.

    Phase 1 solves with no fitted prior: the Beta(½,½) reference, the strand likelihood and the messages.
    Single-strand regions solve from strand; ambiguous regions on unstranded data are grounded only by the messages,
    and their two-root ambiguity is what phase 2 resolves. Phase 2 runs ``calib_refit_iters`` times: fit the
    landscape on the previous solve's deconvolved gDNA (:func:`_fit_gdna_hyperprior`), and solve again with the
    landscape as ψ's gDNA arm, whatever the previous solve made of a slot. Each refit's landscape starts the next one's
    E-step, and its sweep solves only the slots the next fit can read (:attr:`_SweepInputs.trains`). The messages read the
    counts and the lattice, never a belief or a landscape, so every sweep on one lattice sends the same ones. Each builds
    again what its slots read of them, and reads a slot's tilt integrals back from the calibration's
    :class:`~rigel.native.TiltCache` where their inputs match bit for bit. Phase 3 solves once more under the last
    landscape with the no-RNA hypothesis (:func:`_solve_with_no_rna`), and its belief is the result.

    A refit does two things: it fits the landscape to other counts, and it takes it one step of EM further
    (:mod:`.landscape`). The counts come to rest at once. The steps do not. They sharpen the landscape, so their number
    is how far it is smoothed (``calib_refit_iters``).

    The landscape is ``None`` if no refit fitted one. The even-odds sweep uses the last fitted landscape directly.
    The sweeps write over one belief, and the last solves every slot that any of them did. Only the last sweep fills
    ``diagnostics``."""
    belief = _init_belief(s)
    shared = dict(
        tilt_cache=TiltCache(),
        prepared=prepare_chain(
            s.chain,
            s.statics,
            s.message_geometry,
            s.region_arrays,
            strand=s.strand,
            policy=s.policy,
            block_slots=s.config.sweep_block_slots,
        ),
    )
    landscape: DensityLandscape | None = None
    trains = s.trains
    for it in range(int(s.config.calib_refit_iters)):
        belief = _sweep(s, belief, landscape, None, shared, requested=trains)
        landscape = _fit_gdna_hyperprior(
            s.chain,
            belief,
            s.statics,
            s.mass_global,
            s.eff_global,
            known=s.known(belief),
            captured=s.capture_weight,
            prev=landscape,
            n_threads=int(s.config.n_threads),
        )
        if landscape is None:
            break
        logger.debug(
            "calibration: PHASE 2 gDNA-landscape refit %d/%d (%.1f regions off the exons train it)",
            it + 1,
            s.config.calib_refit_iters,
            landscape.weight,
        )
    return _solve_with_no_rna(s, belief, landscape, diagnostics, shared), landscape


def _result(
    s: _SweepInputs,
    substrate,
    sj,
    belief,
    landscape,
    gdna_fl_pmf: np.ndarray,
    rna_fl_pmf: np.ndarray,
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
        sj,
        belief,
        landscape,
        regions,
        boundaries,
        region_eff,
        boundary_eff,
        cut_shares,
        gdna_fl_pmf,
    )
    return (
        CalibrationResult(
            count_gdna_region=regions.gdna_mass,
            count_rna_region=regions.rna_mass,
            unannotated_excess_region=_unannotated_excess(s, n_regions),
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
            # the simplex ψ solved, published per object; the masses above are the same solution with the
            # two RNA strands added together
            gdna_frac_region=regions.gdna_frac,
            rna_pos_frac_region=regions.rna_pos_frac,
            rna_neg_frac_region=regions.rna_neg_frac,
            gdna_frac_boundary=boundaries.gdna_frac,
            rna_pos_frac_boundary=boundaries.rna_pos_frac,
            rna_neg_frac_boundary=boundaries.rna_neg_frac,
            gdna_density_global=_gdna_density_global(regions, boundaries, region_eff, boundary_eff),
            **cap_fields,
            rna_sense_frac=s.strand.rna_sense_frac,
            n_regions=n_regions,
            n_boundaries=n_boundaries,
            n_sj=int(substrate.n_sj),
            exons_raised=s.exons_raised,
            readings_trusted=s.capture_weight,
            strand_information=s.strand.information,
            sj_eff_len=crossing_eff_length(rna_fl_pmf, sj.reach_lo, sj.reach_hi),
        ),
        reading,
    )


def _unannotated_excess(s: _SweepInputs, n_regions: int) -> np.ndarray:
    """What each region with no annotated gene holds beyond the background's mean, where the background does not explain
    its count, and 0 elsewhere (``CalibrationResult.unannotated_excess_region``). What its lock keeps of it as gDNA, by
    the strands or as far as the library is captured, is left out (:func:`_lock`, :func:`_lock_by_count`)."""
    count, eff = (
        on_object_axis(s.chain, x, REGION, n_regions) for x in region_gdna_geometry(s.geometry)
    )
    excess = np.zeros(n_regions)
    at = np.flatnonzero(coarse_type_array(s.region_arrays.signature) == RegionType.INTERGENIC)
    at = at[above_background(count[at], eff[at], s.intergenic)]
    excess[at] = count[at] - np.exp(s.background.log_rate) * eff[at]
    # the lock's gDNA has the background's in it
    rna = count * (1.0 - on_object_axis(s.chain, s.lock.share, REGION, n_regions))
    return np.minimum(excess, rna)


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
    no intergenic gDNA support or fewer than ``CONSTANTS.calibration.background_rate_shape`` fragments assigned to
    intergenic gDNA."""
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


def _by_object(chain: RegionChain, values) -> list[np.ndarray]:
    """Each per-slot array of ``values`` as ``float64`` by object, the regions' and then the boundaries'."""
    slot = np.empty(int(chain.n_slots), np.int64)
    slot[object_rows(chain)] = np.arange(slot.size)
    return [np.asarray(x, np.float64).take(slot) for x in values]


def _capture_fields(
    s: _SweepInputs,
    substrate: CalibrationSubstrate,
    sj,
    belief: RegionBelief,
    landscape: DensityLandscape | None,
    regions: RegionDeconv,
    boundaries: RegionDeconv,
    region_eff: np.ndarray,
    boundary_eff: np.ndarray,
    cut_shares: np.ndarray,
    gdna_fl_pmf: np.ndarray,
) -> tuple[dict, CaptureReading | None]:
    """Publish the decoupled physical intergenic bulk density and the capture reading in uncaptured-baseline units.

    Where no solve landscape was fitted (e.g. ``calib_refit_iters == 0``), neither is read: ``gdna_bulk_density`` is
    None and every efficiency and the saturation are exactly 1. The two are computed independently, so a reference
    without intergenic sequence can publish a reading with ``gdna_bulk_density=None``. ``cut_shares`` is each boundary's
    conserved gDNA share (:func:`~.effective_length.observable_cut_shares`).
    """
    n_regions = int(region_eff.shape[0])
    n_boundaries = int(boundary_eff.shape[0])
    bulk = None
    if landscape is not None:
        bulk, _reason = _intergenic_bulk_density(s.region_arrays, regions, region_eff)
    if landscape is None:
        return dict(
            gdna_bulk_density=bulk,
            gdna_capture_weight=0.0,
            gdna_capture_saturation=1.0,
            gdna_capture_efficiency_region=np.ones(n_regions, dtype=np.float64),
            gdna_capture_efficiency_boundary=np.ones(n_boundaries, dtype=np.float64),
            gdna_capture_resolved_region=np.zeros(n_regions, dtype=bool),
        ), None

    error_region = on_object_axis(s.chain, belief.error_gdna, REGION, n_regions, fill=np.inf)
    error_boundary = on_object_axis(s.chain, belief.error_gdna, BOUNDARY, n_boundaries, fill=np.inf)
    strands = _by_object(
        s.chain,
        (*np.asarray(s.geometry.unspliced_count).T, s.statics.free_pos, s.statics.free_neg),
    )
    obs_region = on_object_axis(s.chain, s.mass_global, REGION, n_regions)
    obs_boundary = on_object_axis(s.chain, s.mass_global, BOUNDARY, n_boundaries)

    reading = fit_capture_reading(
        s.region_arrays.signature,
        regions.gdna_mass,
        region_eff,
        obs_region,
        error_region,
        boundaries.gdna_mass,
        boundary_eff,
        obs_boundary,
        error_boundary,
        strands=(*strands, s.strand.rna_sense_frac, s.strand.spread),
        strands_kept=s.strand.information,
        ref_id=s.region_arrays.ref_id,
        start=s.region_arrays.start,
        end=s.region_arrays.end,
        gdna_fl_pmf=gdna_fl_pmf,
        boundary_conserved_share=cut_shares,
        rna_region=substrate.region_contained.one_place(regions.rna_mass),
        rna_boundary=substrate.boundary_unspliced.one_place(
            (1.0 - boundaries.gdna_frac) * substrate.boundary_unspliced.mass
        )
        + substrate.boundary_spliced.one_place(substrate.boundary_spliced.mass),
        rna_junction=substrate.sj.one_place(substrate.sj.mass),
        junctions=(sj.src_region, sj.dst_region),
        background=s.intergenic,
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
            "no gDNA landscape fitted" if reading is None else reading.reason,
        )
    elif reading is not None:
        bulk_str = (
            f"intergenic bulk {result.gdna_bulk_density:.3e} fragments/bp"
            if result.gdna_bulk_density is not None
            else "no intergenic bulk"
        )
        logger.info(
            "calibration: gDNA's capture enrichment is read at %.4g× (%s)",
            result.gdna_capture_saturation,
            bulk_str,
        )
    if reading is not None and reading.places is not None:
        near = reading.places
        logger.info(
            "calibration: captured places: %.4g of them at %.4g×, with a relative variance of %.3g, over an uncaptured "
            "%.3e fragments/bp, whose own is %.3g; a bait holds %.0f bases; an object shares its surroundings' capture "
            "%.4f of the time, and %.4g of the variance with it (%d steps)",
            near.share,
            1.0 + near.level,
            near.spread,
            reading.background_rate,
            reading.background_spread,
            near.bait,
            near.agreement,
            near.common,
            near.n_steps,
        )
    # the pipeline logs the axes and the density; the junctions' own sense fraction is logged here, beside κ
    logger.debug(
        "calibration: sj sense_frac=%.3f (fitted %.3f)", sj_sense_frac, strand.rna_sense_frac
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
    result, cap_reading = _result(inputs, substrate, sj, belief, landscape, gdna_fl_pmf, rna_fl_pmf)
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
