"""rigel.native — the one boundary between the Python package and its C++ extensions.

Every C++ symbol the package uses is imported through this module:

_bam_impl     : BAM scanning, the calibration accumulator, annotation writing (htslib)
_resolve_impl : fragment overlap resolution against the reference index
_scoring_impl : per-fragment likelihood scoring (strand, coverage, splice)
_em_impl      : the locus-level EM, and the connected components that find its loci
_solve_impl   : the calibration solve: the sweep's block pipeline in one call (``solve_blocks``), the cut shares of the
                effective lengths (``side_shares``), what the gDNA around an object shows of its capture
                (``CapturePlaces``, ``PlaceEvidence``), what linked objects show of one another's
                (``chance_together``), how many of a set follow the second of two laws (``likeliest_share``), how the
                fragments of pairs of places split (``split_log_likelihood``) and how likely a mixture of three
                kinds of them is (``mixed_log_likelihood``), and ``rows``: ``read_column``,
                ``ARM_EPS`` and ``T_NATS``, the kernel's values its Python readers share
_density_impl : calibration's density fits, object by object: the landscape's kernels (``kernel_sums``) and their
                widths (``neighbour_distances``), and the evidence of a pool of counts on the gDNA background's
                law (``BackgroundPool``)
_frame_impl   : the transcripts' observable pieces and the cuts between them (``cut_transcripts``), which the
                capture-aware lengths are read on

Every extension but the last two, whose functions the tests call as they stand, carries a ``testing`` submodule, its
seams bound for the tests; production never imports it.
"""

# -- BAM scanning ----------------------------------------------------------
from ._bam_impl import BamScanner
from ._bam_impl import BamAnnotationWriter

# a record the scan cannot read: input that is not paired-end, or a position no BAM can hold (a ValueError)
from ._bam_impl import RecordError

# -- The accumulator: the native class itself, so a caller reads the banks it exports -----------------
from ._bam_impl import Accumulator

# the held bank as the accumulator's batch reads take it
from ._bam_impl import HeldBank

# the scan's side buffer as it hands it over, read a slice at a time in canonical order
from ._bam_impl import DeferredBank

# the kinds of object a placement's mass lands on, which the place weight reads
from ._bam_impl import PLACE_REGION, PLACE_BOUNDARY, PLACE_SJ

# record-local categorical draw for the second pass
from ._bam_impl import draw_categorical

# -- Fragment resolution ----------------------------------------------------
from ._resolve_impl import FragmentResolver

# the shortest gap that is an intron, which the annotation's reader joins exons by
from ._resolve_impl import MIN_INTRON

# -- Scoring ----------------------------------------------------------------
from ._scoring_impl import NativeFragmentScorer
from ._scoring_impl import StreamingScorer
from ._scoring_impl import PackedCoverage
from ._scoring_impl import PackedLikelihoods

# the fragment classes the scorer routes on, which rigel.buffer reads
from ._scoring_impl import FRAG_UNAMBIG
from ._scoring_impl import FRAG_AMBIG_SAME_STRAND
from ._scoring_impl import FRAG_AMBIG_OPP_STRAND
from ._scoring_impl import FRAG_MULTIMAPPER

# -- EM solver --------------------------------------------------------------
from ._em_impl import batch_locus_em_partitioned
from ._em_impl import connected_components

# the EM's assignment codes, which rigel.estimator reads; the EM refuses any other
from ._em_impl import ASSIGN_FRACTIONAL
from ._em_impl import ASSIGN_SAMPLE

# the winner code a unit the intergenic term wins carries, beside -2 for the locus's own gDNA
from ._em_impl import EM_WINNER_GDNA, EM_WINNER_INTERGENIC

# the columns of the EM's per-unit class masses, by name, in order
from ._em_impl import EM_CLASSES

# -- The calibration solve: the sweep's block pipeline --------------------------------------------
from ._solve_impl import solve_blocks
from ._solve_impl import departure_evidence
from ._solve_impl import TiltCache

# one side's conserved cut share per cut (`effective_length._side_share`)
from ._solve_impl import side_shares

# what the gDNA around every object shows of its capture (`capture_efficiency`)
from ._solve_impl import CapturePlaces
from ._solve_impl import PlaceEvidence
from ._solve_impl import chance_together

# how many of a set of objects follow the second of two laws (`capture_efficiency`, `other_strand`)
from ._solve_impl import likeliest_share
from ._solve_impl import split_log_likelihood
from ._solve_impl import mixed_log_likelihood

# the policy codes the block pipeline switches on; it refuses any other
from ._solve_impl import POLICY_SILENT
from ._solve_impl import POLICY_TRANSFER

# `read_column` and `ARM_EPS`, which the transfer policy and the landscape read
from ._solve_impl import rows as transfer_rows

# -- Calibration's density fits -------------------------------------------------------------------
# the landscape's kernels, summed by width, and the widths' neighbour distances (`landscape`)
from ._density_impl import kernel_sums
from ._density_impl import neighbour_distances

# the counts the gDNA background's law is fitted on (`gdna_density.background_law`)
from ._density_impl import BackgroundPool

# -- The transcripts' frame ------------------------------------------------------------------------
# every transcript's observable pieces and cuts (`capture_eff_length.transcript_pieces`)
from ._frame_impl import cut_transcripts

__all__ = [
    # BAM
    "BamScanner",
    "BamAnnotationWriter",
    "RecordError",
    # The accumulator
    "Accumulator",
    "HeldBank",
    "DeferredBank",
    "PLACE_REGION",
    "PLACE_BOUNDARY",
    "PLACE_SJ",
    "draw_categorical",
    # Resolution
    "FragmentResolver",
    "MIN_INTRON",
    # Scoring
    "NativeFragmentScorer",
    "StreamingScorer",
    "PackedCoverage",
    "PackedLikelihoods",
    "FRAG_UNAMBIG",
    "FRAG_AMBIG_SAME_STRAND",
    "FRAG_AMBIG_OPP_STRAND",
    "FRAG_MULTIMAPPER",
    # EM
    "batch_locus_em_partitioned",
    "connected_components",
    "ASSIGN_FRACTIONAL",
    "ASSIGN_SAMPLE",
    "EM_WINNER_GDNA",
    "EM_WINNER_INTERGENIC",
    "EM_CLASSES",
    # The solve
    "solve_blocks",
    "POLICY_SILENT",
    "POLICY_TRANSFER",
    "transfer_rows",
    "departure_evidence",
    "TiltCache",
    "side_shares",
    "CapturePlaces",
    "PlaceEvidence",
    "chance_together",
    "likeliest_share",
    "split_log_likelihood",
    "mixed_log_likelihood",
    # The density fits
    "kernel_sums",
    "neighbour_distances",
    "BackgroundPool",
    # The transcripts' frame
    "cut_transcripts",
]
