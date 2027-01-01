"""The quantification pipeline: one BAM scan, the second pass, calibration, then the per-locus EM.

The native scanner reads the BAM once. ``scan_and_buffer`` resolves every fragment against the index, trains the
strand models, tallies the calibration payload and buffers the resolved fragments (``FragmentBuffer``).
``run_pipeline`` drains the held fragments, fits the fragment-length models on the drained payload and calibrates.
``quant_from_buffer`` scores the buffer, builds the loci, assembles each locus's gDNA prior from the calibration
result (``calibration.priors.assemble_priors``) and runs the native locus EM. This module only orchestrates: the
scorer is ``scoring.py``, the router ``routing.py``, the loci ``locus.py`` and the EM ``em_solver.cpp``.
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass, fields, replace
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from .annotate import (
    AF_GDNA_EM,
    AF_GDNA_INTERGENIC,
    AF_UNRESOLVED,
    winner_flags,
)
from .buffer import FragmentBuffer, FinalizedChunk
from .config import (
    CONSTANTS,
    EMConfig,
    PipelineConfig,
    BamScanConfig,
    FragmentScoringConfig,
)
from .estimator import AbundanceEstimator, TranscriptGeometry
from .frag_length_model import FragmentLengthModel
from .index import TranscriptIndex
from .locus_partition import winning_hits
from .native import EM_WINNER_GDNA, EM_WINNER_INTERGENIC
from .native import BamScanner as _NativeBamScanner
from .native import RecordError
from .rna_controls import RNAOnlyControls
from .routing import FragmentRouter
from .scoring import build_scorer, sequence_is_priced, sequence_log_penalties
from .stats import PipelineStats, alignment_limit
from .strand_model import StrandModels

if TYPE_CHECKING:
    from collections.abc import Callable

    import pandas as pd

    from .annotate import AnnotationTable
    from .calibration import CalibrationResult
    from .calibration.capture_eff_length import CaptureResponse
    from .calibration.fl import FLModels
    from .calibration.group_slice import GroupRates
    from .calibration.local_gdna import ReferenceGdnaScales
    from .calibration.region_arrays import RegionArrays
    from .calibration.shared_length_law import LengthTables
    from .calibration.splice_graph import ScanGraph, SpliceJunctionGeometry
    from .scan_payload import AccumulatorPayload
    from .scored_fragments import ScoredFragments

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Pipeline result
# ---------------------------------------------------------------------------


@dataclass
class PipelineResult:
    """Complete output of the pipeline."""

    stats: PipelineStats
    strand_models: StrandModels
    estimator: AbundanceEstimator
    pipeline_config: PipelineConfig
    calibration: CalibrationResult
    # Library-wide FL distributions actually built + used for calibration (global / RNA / gDNA); the
    # empirical views feed the summary QC report.
    fl_models: FLModels
    # The EM's two length tables and the decision behind them (`calibration.shared_length_law`).
    length_tables: LengthTables
    # The level a junction's capture price is capped at: calibration's saturated level, raised as
    # far as RNA's own spliced fragments support (`calibration.capture_eff_length.fit_junction_cap`).
    junction_cap: float
    # The chance that gDNA's readings are capture, and how RNA was captured, by the RNA that follows them or does not
    # (`calibration.capture_eff_length.fit_capture_response`). `calibration` holds gDNA's to that chance.
    capture_response: CaptureResponse
    # Per-region genome-wide gDNA track (ref/start/end + gDNA mass/density/frac),
    # built from the calibration result; feeds the report's genome track + bedGraph.
    calibration_track: pd.DataFrame
    # Each reference group's own calibration, by name, where the index declares several; `calibration`, `junction_cap`
    # and `capture_response` then hold the scalars of the one in which capture is likeliest.
    by_group: "dict[str, GroupCalibration] | None" = None


@dataclass(frozen=True, slots=True)
class GroupCalibration:
    """One reference group's calibration, as the run reports it."""

    calibration: CalibrationResult
    junction_cap: float
    capture_response: CaptureResponse
    #: the fragments deposited on its references
    fragments: int
    #: gDNA's rate between genes, and the groups it was read from
    background_rate: float
    background_from: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class _Calibrated:
    """What calibration hands the locus EM, for a library read as one or group by group."""

    calibration: CalibrationResult
    rna_calibration: CalibrationResult
    fl_models: FLModels
    response: CaptureResponse
    tables: LengthTables
    junction_cap: float
    geometry: TranscriptGeometry
    groups: "GroupRates | None" = None
    by_group: dict[str, GroupCalibration] | None = None


def _log_sj_tags(stats: PipelineStats, scan: BamScanConfig) -> None:
    """Report tag values on records separately from strand observations on qualified fragments."""
    spliced = stats.n_sj_tag_tagged + stats.n_sj_tag_untagged + stats.n_sj_tag_conflicting

    def share(n: int) -> float:
        return 100.0 * n / spliced if spliced else 0.0

    logger.info(
        "[SCAN] splice-junction strand tag %s: %d spliced records, %d with a strand (%.2f %%), %d without one "
        "(%.2f %%), %d whose XS and ts disagree, their alignments dropped (%.2f %%); %d unreadable tag values",
        scan.sj_tag_spec,
        spliced,
        stats.n_sj_tag_tagged,
        share(stats.n_sj_tag_tagged),
        stats.n_sj_tag_untagged,
        share(stats.n_sj_tag_untagged),
        stats.n_sj_tag_conflicting,
        share(stats.n_sj_tag_conflicting),
        stats.n_sj_tag_invalid,
    )
    if scan.sj_tag_spec not in ("auto", "none") and stats.n_sj_tag_untagged:
        logger.warning(
            "%s of %s spliced records carry no readable strand in %s, which is all that --sj-strand-tag %s reads. They "
            "show no strand, and a named tag does not let the annotation show it instead, as auto does. Leave "
            "--sj-strand-tag at auto unless another tag of these reads is wrong: minimap2 with -j, for one, writes no "
            "ts on most reads that reach a few bases past a junction.",
            f"{stats.n_sj_tag_untagged:,}",
            f"{spliced:,}",
            " or ".join(scan.sj_tag_spec.split(",")),
            " ".join(scan.sj_tag_spec.split(",")),
        )
    if spliced > 0 and stats.n_sj_tag_tagged == 0:
        if stats.n_strand_trained:
            logger.info(
                "[SCAN] No usable splice-junction strand tags. Recovered the junction strand "
                "from the annotation for %d training fragments.",
                stats.n_strand_trained,
            )
            return
        logger.warning(
            "No splice-junction strand tag (XS, or minimap2's ts) is read on this library's spliced reads, so no "
            "junction trains the strand model and the library is quantified as unstranded. If it is stranded, "
            "align with the tag (STAR: --outSAMstrandField intronMotif) or name it with --sj-strand-tag."
        )


def _log_record_tags(stats: PipelineStats) -> None:
    """Log what NM and NH were on the library's records, and warn of an NM that is absent, unreadable or conflicting.

    A record without NM has unknown mismatches: its bases stay out of the library's mismatch rate, and on a
    multimapper's hit it reads as 0 edits, so it can outscore an alignment whose mismatches are known. With no record
    carrying NM the library has no rate, and no sequence is priced. A record without NH is ordinary for an aligner that
    marks its other alignments secondary instead.
    """
    logger.info(
        "[SCAN] record tags: NM absent on %d records, unreadable on %d, conflicting on %d alignments; NH absent on %d "
        "records, unreadable on %d",
        stats.n_nm_tag_missing,
        stats.n_nm_tag_invalid,
        stats.n_nm_conflicting,
        stats.n_nh_tag_missing,
        stats.n_nh_tag_invalid,
    )
    if stats.n_nm_tag_missing or stats.n_nm_tag_invalid:
        logger.warning(
            "%d records carry no NM and %d an NM that is not an integer; their bases are left out of the library's "
            "mismatch rate, and on a multimapper's hit each is read as 0 edits, which can favor it over an alignment "
            "whose mismatches are known. STAR writes NM with --outSAMattributes NH HI AS nM NM.",
            stats.n_nm_tag_missing,
            stats.n_nm_tag_invalid,
        )
    if stats.n_nm_conflicting:
        logger.warning(
            "%d alignments are written in several records that disagree on NM; each is read with the largest.",
            stats.n_nm_conflicting,
        )
    rate = stats.mismatch_rate
    if rate is None and (stats.n_nm_tag_missing or stats.n_nm_tag_invalid):
        logger.warning(
            "no unique unspliced hit's record carries a readable NM, so the library has no rate to price sequence "
            "at: no hit's sequence is priced, and each base of a read's run into an intron that the exon across "
            "does not share is priced as overhang (--overhang-alpha)."
        )
    if rate is not None and not sequence_is_priced(rate):
        logger.warning(
            "the library's NM per aligned read base is %.3g, at or past 3/4, where a mismatch is as likely as a match; "
            "Rigel prices no sequence, and each base of a read's run into an intron that the exon across does not "
            "share is priced as overhang (--overhang-alpha). NM counts deleted bases, so an aligner that writes long "
            "deletions, or an NM that is not the edit distance, can make it so.",
            rate,
        )


def _log_hit_verdicts(stats: PipelineStats) -> None:
    """Log how many pairings of an R1 alignment with an R2 alignment were tried and dropped, and why, and how many
    templates that left with no usable hit."""
    rejected = {
        "one mate only": stats.n_hits_rejected_missing_mate,
        "two references": stats.n_hits_rejected_reference,
        "one strand": stats.n_hits_rejected_strand,
        "facing outward": stats.n_hits_rejected_outward,
        "too long on every path": stats.n_hits_rejected_length,
        "over 65,535 aligned bases, NM edits or clipped bases": stats.n_hits_rejected_oversized,
        "mates that contradict each other": stats.n_hits_rejected_contradictory,
        "a novel junction": stats.n_hits_rejected_novel_junction,
        "junctions no one transcript over both mates holds": stats.n_hits_rejected_unsupported,
        "off the index": stats.n_hits_rejected_off_index,
        "a mate aligned in pieces (chimeric)": stats.n_hits_rejected_chimeric,
        "template span crosses an unobservable run": stats.n_hits_rejected_unobservable,
    }
    if stats.n_nh_above_reported:
        logger.warning(
            "%d templates carry an NH above the records reported for a mate. Either the aligner truncated its "
            "output, and the multiplicity is read from the alignments present (STAR reports every alignment with "
            "--outSAMmultNmax -1), or a read pair's records sit in two places in a BAM that is not collated, and the "
            "pair is counted once in each (collate the BAM with samtools collate)",
            stats.n_nh_above_reported,
        )
    limit = alignment_limit(stats.reported_alignments)
    if limit is not None:
        at_limit = stats.reported_alignments[limit]
        logger.warning(
            "%s read pairs, %.1f %% of those with more than one alignment, have exactly %d reported for a mate, and next "
            "to none have more. That is how an aligner's limit shows (HISAT2 -k; minimap2 -N, which reports one more), or a "
            "repeat of exactly %d copies. At a limit the other places that these pairs fit are missing, and all of a pair "
            "is shared among the places reported. Raise the limit, or read the counts of genes with many copies with care.",
            f"{at_limit:,}",
            100.0 * at_limit / sum(stats.reported_alignments[2:]),
            limit,
            limit,
        )
    if not any(rejected.values()):
        return
    logger.info(
        "[SCAN] %d pairings dropped (%s); templates left with no usable hit, withheld: %d unpaired, %d unannotated "
        "splices, %d off the index, %d chimeric, %d unobservable",
        sum(rejected.values()),
        ", ".join(f"{why} {n}" for why, n in rejected.items() if n),
        stats.n_withheld_unpaired,
        stats.n_withheld_unannotated_splice,
        stats.n_withheld_off_index,
        stats.n_withheld_chimeric,
        stats.n_withheld_unobservable,
    )


def check_scan_accounting(stats: PipelineStats) -> None:
    """Every read pair has one outcome and every record one status, so the scan's counts reconcile by construction; a
    difference is a defect in the scan, and the run stops rather than report counts that do not add up. The counts are
    logged, as a warning where no read pair was placed."""
    withheld = (
        stats.n_withheld_unpaired
        + stats.n_withheld_unannotated_splice
        + stats.n_withheld_off_index
        + stats.n_withheld_chimeric
        + stats.n_withheld_unobservable
    )
    unpaired = (
        stats.n_withheld_unpaired_missing_mate
        + stats.n_withheld_unpaired_reference
        + stats.n_withheld_unpaired_strand
        + stats.n_withheld_unpaired_outward
        + stats.n_withheld_unpaired_length
        + stats.n_withheld_unpaired_oversized
    )
    placed = stats.n_placed_unique + stats.n_placed_multimapping
    pairs = stats.n_excluded + withheld + stats.n_excluded_by_option + placed
    records = (
        stats.filtered + stats.n_records_used + stats.n_records_unused + stats.n_records_unplaced
    )
    broken = [
        what
        for what, holds in (
            (
                f"{stats.n_read_pairs:,} read pairs but {pairs:,} outcomes",
                pairs == stats.n_read_pairs,
            ),
            (f"{stats.total:,} records but {records:,} statuses", records == stats.total),
            (
                f"{stats.n_withheld_unpaired:,} unpaired but {unpaired:,} reasons",
                unpaired == stats.n_withheld_unpaired,
            ),
            (f"{stats.n_fragments:,} fragments but {placed:,} placed", placed == stats.n_fragments),
        )
        if not holds
    ]
    if broken:
        raise RuntimeError(f"The scan's counts do not reconcile: {'; '.join(broken)}.")
    logger.log(
        logging.INFO if placed else logging.WARNING,
        "[SCAN] %s read pairs: %s placed (%s unique, %s multimapping), %s withheld, %s excluded (%s as duplicates, the "
        "others unmapped or QC-failed)%s",
        f"{stats.n_read_pairs:,}",
        f"{placed:,}",
        f"{stats.n_placed_unique:,}",
        f"{stats.n_placed_multimapping:,}",
        f"{withheld:,}",
        f"{stats.n_excluded:,}",
        f"{stats.n_excluded_duplicates:,}",
        f", {stats.n_excluded_by_option:,} excluded by --no-include-multimap"
        if stats.n_excluded_by_option
        else "",
    )


def _apply_scan_stats(stats: PipelineStats, stats_dict: dict) -> None:
    """Copy the C++ scan's counters onto ``stats``, each key onto the field of its name.

    A key with no field is refused, so a counter the scan exports cannot be dropped on the way to ``summary.json``.
    """
    unknown = sorted(set(stats_dict) - {f.name for f in fields(stats)})
    if unknown:
        raise KeyError(f"scan counters with no PipelineStats field: {unknown}")
    for key, value in stats_dict.items():
        setattr(stats, key, value)


def warn_if_calibration_strand_unidentifiable(strand_models: StrandModels) -> None:
    """Warn when the strands tell calibration next to nothing: ½ lies within what one place's rate may differ from the
    library's by (`strand_balance.StrandBalance.information`). It is a message alone, and no result hangs on it. No
    warning is given without a spliced observation, which is warned about where it is counted."""
    from .calibration.strand_balance import fit_strand_balance

    balance = fit_strand_balance(strand_models)
    if balance.fallback_used or balance.information > 0.0:
        return
    logger.warning(
        "[CAL] Calibration reads the library as unstranded (n_spliced_obs=%d, "
        "rna_sense_frac=%.6f, one place's rate %.4f from it): its strands tell next to nothing. If this library was "
        "expected to be stranded, inspect its splice evidence.",
        balance.n_observations,
        balance.rna_sense_frac,
        balance.spread,
    )


class BamInputError(ValueError):
    """A BAM the scan would read wrong, refused before its records are trusted; the message names the remedy."""


def check_annotated_bam_path(bam_path, annotated_bam_path) -> None:
    """Refuse an annotated BAM that is the input BAM, under its own name or another (a hard or symbolic link): the
    annotation pass opens its output after its input, so it would truncate the BAM it is reading, and its check against
    the scan would then delete it."""
    if annotated_bam_path is None:
        return
    target, bam = Path(annotated_bam_path), Path(bam_path)
    if target.exists() and bam.exists() and target.samefile(bam):
        raise BamInputError(
            f"The annotated BAM {annotated_bam_path} is the input BAM {bam_path}: writing it would destroy the "
            "input. Name another path."
        )


def _check_bam_header(bam_path: str, index: TranscriptIndex) -> None:
    """Refuse, from its header alone, a BAM the scan would read wrong.

    A coordinate-sorted BAM puts a pair's mates apart, and the scan groups adjacent records by read name, so every mate
    would be its own fragment. A BAM none of whose references the index holds was aligned elsewhere, and a reference
    it holds at another length is another assembly. References beyond the index (decoys, alternates, spike-ins) are
    allowed and named in a warning: the scan withholds the reads aligned there, counted in no pool.
    """
    import pysam

    try:
        with pysam.AlignmentFile(bam_path, "r", check_sq=False) as f:
            header = f.header.to_dict()
    # pysam refuses a truncated BAM (no BGZF end-of-file marker) with an OSError, and a file that is no SAM or BAM at all
    # with a ValueError
    except (OSError, ValueError) as exc:
        raise BamInputError(f"{bam_path} cannot be read as a BAM: {exc}") from exc
    if header.get("HD", {}).get("SO") == "coordinate":
        raise BamInputError(
            f"{bam_path} is sorted by coordinate (@HD SO:coordinate), so a pair's mates are not adjacent and each "
            "would be read as its own fragment; sort it by read name (samtools sort -n) or collate it "
            "(samtools collate) first."
        )
    bam_refs = {sq["SN"]: int(sq["LN"]) for sq in header.get("SQ", [])}
    shared = [name for name in bam_refs if name in index.ref_lengths]
    some = CONSTANTS.qc.examples
    if bam_refs and not shared:
        raise BamInputError(
            f"None of {bam_path}'s {len(bam_refs):,} references is in the index ({some(bam_refs)}, against "
            f"{some(index.ref_lengths)}): the BAM and the index name their references differently, or were built on "
            "different genomes."
        )
    relengthed = [name for name in shared if bam_refs[name] != int(index.ref_lengths[name])]
    if relengthed:
        raise BamInputError(
            f"{len(relengthed):,} of {bam_path}'s references have another length in the index "
            f"({some(f'{n}: {bam_refs[n]:,} against {int(index.ref_lengths[n]):,}' for n in relengthed)}): "
            "the BAM and the index were built on different assemblies."
        )
    beyond = [name for name in bam_refs if name not in index.ref_lengths]
    if beyond:
        logger.warning(
            "%s of the BAM's %s references are not in the index (%s); an alignment there is dropped, and a read pair with "
            "no other is withheld and counted in no pool (read_pairs.withheld.off_index).",
            f"{len(beyond):,}",
            f"{len(bam_refs):,}",
            some(beyond),
        )


def scan_and_buffer(
    bam_path: str,
    index: TranscriptIndex,
    scan: "BamScanConfig",
    *,
    _graph: ScanGraph | None = None,
) -> tuple[PipelineStats, StrandModels, FragmentBuffer, "AccumulatorPayload"]:
    """One native BAM pass: parse, resolve, train the strand models and buffer the fragments.

    Parameters
    ----------
    bam_path : str
        Path to the name-sorted / collated BAM file.
    index : TranscriptIndex
        The loaded reference index.
    scan : BamScanConfig
        BAM scanning and buffering configuration.

    Returns
    -------
    tuple
        ``(stats, strand_models, buffer, calibration_payload)``. A scan that fails cleans its buffer up, so it leaves
        no spilled chunk behind.

    No fragment-length model comes out of here: every length law is built from the payload by
    :func:`rigel.calibration.fl.build_fl_models`, so length is measured by one rule, the accumulator's ``L``.
    """
    _check_bam_header(bam_path, index)
    buffer = FragmentBuffer(
        max_memory_bytes=scan.buffer_size_bytes,
        spill_dir=None if scan.spill_dir is None else Path(scan.spill_dir),
    )
    try:
        stats, strand_models, payload = _scan(bam_path, index, scan, buffer, _graph)
    except BaseException:
        buffer.cleanup(raise_errors=False)
        raise
    return stats, strand_models, buffer, payload


def _warn_lacking_mates(stats: PipelineStats) -> None:
    """Warn, with the count, of read pairs lacking a mate their own records call mapped. Their mates sit elsewhere in
    the BAM, which then is not grouped by read name (sorted by coordinate, its header not stating so), or were
    removed record by record; each such read pair is read without its mate."""
    if stats.n_read_pairs_lacking_mate:
        logger.warning(
            "%s of %s read pairs lack a mate their records call mapped (FLAG 0x8 unset): the mates are elsewhere in "
            "the BAM or were removed, and each such pair is read without its mate. A BAM sorted by coordinate whose "
            "header does not state so reads this way; sort it by read name (samtools sort -n) or collate it "
            "(samtools collate).",
            f"{stats.n_read_pairs_lacking_mate:,}",
            f"{stats.n_read_pairs:,}",
        )


def _scan(
    bam_path: str,
    index: TranscriptIndex,
    scan: "BamScanConfig",
    buffer: FragmentBuffer,
    graph: ScanGraph | None,
) -> tuple[PipelineStats, StrandModels, "AccumulatorPayload"]:
    """The scan itself, its fragments streamed into *buffer*: the counters, checked to reconcile, the strand models
    and the calibration payload."""
    from .scan_payload import AccumulatorPayload

    logger.info("[START] Native C++ BAM scan → resolve + train + buffer")
    graph = _scan_graph(index, graph)
    scanner = _native_scanner(index, scan, graph)
    n_scan, n_bgzf = scan.resolved_scan_threads()
    if scan.bgzf_threads is not None and n_bgzf != scan.bgzf_threads:
        logger.info(
            "[scan] Capped BGZF decompression threads from %d to %d to fit "
            "within total thread budget %d.",
            scan.bgzf_threads,
            n_bgzf,
            scan.resolved_total_threads(),
        )
    try:
        result = scanner.scan(
            bam_path,
            # each chunk a zero-copy dict from C++
            chunk_callback=lambda raw: buffer.inject_chunk(FinalizedChunk.from_raw(raw)),
            chunk_size=scan.fragments_per_chunk,
            n_workers=n_scan,
            n_decomp_threads=n_bgzf,
            qname_batch_size=scan.read_name_batch_size,
        )
    except RecordError as exc:
        raise BamInputError(f"{bam_path}: {exc}") from exc

    stats = PipelineStats()
    _apply_scan_stats(stats, result["stats"])
    check_scan_accounting(stats)
    _warn_lacking_mates(stats)
    strand_models = _strand_models(result["strand_observations"], stats)
    logger.info(
        f"[DONE] Native scan: {stats.n_fragments:,} fragments → "
        f"{stats.n_same_strand:,} same-strand, "
        f"{stats.n_ambig_strand:,} ambig-strand, "
        f"{stats.n_intergenic:,} intergenic, "
        f"{buffer.total_fragments:,} buffered "
        f"({buffer.memory_bytes / 1024**2:.1f} MB in memory, "
        f"{buffer.n_spilled} chunks spilled), "
        f"{stats.n_multimapper_groups:,} multimapper molecules"
    )
    strand_models.log_summary()
    # The calibration payload, keyed by `graph_hash` (regions and boundaries), because the payload's sj axis is
    # meaningless against a different sj CSR
    return (
        stats,
        strand_models,
        AccumulatorPayload.from_scan_result(result, graph_hash=graph.graph_hash),
    )


def resolver_policy(scan: "BamScanConfig") -> dict:
    """The settings a pass resolves under, the scan's own, given to each native pass rather than set on the index's
    shared resolver: the pair rule's fragment-length limit (no pair whose molecule is longer is one)."""
    return {"max_fragment_length": int(scan.max_frag_length)}


def _scan_graph(index: TranscriptIndex, graph: ScanGraph | None) -> ScanGraph:
    from .calibration.splice_graph import ScanGraph

    if graph is None:
        return ScanGraph(index)
    if graph.index is not index:
        raise ValueError("Scan graph belongs to another index")
    return graph


def _native_scanner(
    index: TranscriptIndex, scan: "BamScanConfig", graph: ScanGraph | None = None
) -> _NativeBamScanner:
    """The native scanner over the index's resolver, the splice graph installed. The index installs what it knows
    (the transcript strands among it); the scan sets what is a setting."""
    scanner = _NativeBamScanner(
        index.resolver,
        scan.sj_tag_spec,
        skip_duplicates=scan.skip_duplicates,
        include_multimap=scan.include_multimap,
        **resolver_policy(scan),
    )
    # The splice graph's region partition, so the scan tallies per-region evidence
    _wire_calibration_regions(scanner, index, scan.max_frag_length, graph)
    return scanner


def _strand_models(strand_observations: dict, stats: PipelineStats) -> StrandModels:
    """The strand models, built once; the spliced 2×2 is the marginal of the per-sj strand table. One strand-qualified
    fragment credits one sj, so the 2×2 is exactly the table's marginal and both halves of the RNA strand
    Beta-Binomial are fitted on one population. The C++ counts the fragments independently of the table, so this is a
    real cross-check. Warns of too few observations, except where no fragment was placed and the scan has reported it."""
    strand_models = StrandModels.from_scan(strand_observations)
    n_credited = strand_models.sj_table.n_observations
    if n_credited != stats.n_strand_trained:
        raise RuntimeError(
            f"SJ strand table credited {n_credited:,} observations but the scanner "
            f"qualified {stats.n_strand_trained:,} fragments; one qualified fragment must "
            "credit exactly one sj."
        )
    if stats.n_fragments:
        strand_models.warn_if_underpowered()
    return strand_models


def library_fl_models(payload, index: TranscriptIndex, regions: "RegionArrays") -> "FLModels":
    """The fragment-length models from one payload, exactly as production builds them.

    All three histograms come from the payload, so there is one definition of length; a fragment enters a pool
    only when exactly one hypothesis survived. RNA's law is read from the fragments spliced across an annotated sj and
    gDNA's from those that lie wholly between genes, each at the chance that its pool holds a fragment of that length
    (`calibration.fl`): over the annotated transcripts, and over the index's observable genome
    (`gdna_opportunity.intergenic_probability`).

    The one home for this call: the second pass scores on pass one's payload and calibration fits on the drained
    one, and an instrument must read the same models. ``regions`` is the index's region frame
    (``RegionArrays.from_index``), which a run builds once.
    """
    from .calibration.fl import build_fl_models
    from .calibration.gdna_opportunity import intergenic_probability
    from .calibration.group_slice import active_group_ref_ids, slice_group_subset
    from .calibration.sj_opportunity import crossing_probability_from_index

    max_length = int(payload.max_length)
    fl_index, fl_regions = index, regions
    if getattr(index, "has_multiple_groups", False):
        active_refs = active_group_ref_ids(payload, index, regions)
        if active_refs is not None:
            fl_index, fl_regions = slice_group_subset(index, regions, active_refs)
    return build_fl_models(
        payload,
        sj_opportunity=crossing_probability_from_index(fl_index, max_length),
        gdna_opportunity=intergenic_probability(fl_regions, max_length),
    )


def length_tables(fl_models: "FLModels") -> "LengthTables":
    """The EM's two length tables, exactly as production decides them: the two measured laws, their sampling variances and
    how well gDNA's stands without any one region between genes and RNA's without any one spliced fragment
    (`calibration.shared_length_law`). The scorer and RNA's normaliser read the result, and so must any instrument that
    stands in for either."""
    from .calibration.shared_length_law import shared_length_law

    return shared_length_law(
        fl_models.rna_pmf,
        fl_models.gdna_pmf,
        fl_models.rna_pmf_var,
        fl_models.gdna_pmf_var,
        support=fl_models.gdna_support * fl_models.rna_support,
    )


def drain_side_buffer(
    payload,
    index: TranscriptIndex,
    strand_models,
    *,
    regions: "RegionArrays",
    seed: int,
    lift: dict | None = None,
    n_threads: int = 1,
    _graph: ScanGraph | None = None,
):
    """The second pass: score the held fragments, draw one hypothesis each, and re-deposit them.

    Pass 1 holds two kinds of fragment whole: one whose unsequenced gap has more than one surviving explanation
    (mostly the long ones, since a longer gap admits more hypotheses), and a multimapping fragment more than one of
    whose placements admits a surviving (placement, hypothesis). Nothing is tallied for them until this runs.

    It runs between the scan and calibration: every input the score needs comes from pass 1 alone, so calibration
    runs once, on the complete tally. The scorer uses pass one's models and calibration the drained tally's. Fit
    once, score once, drain once: the confident set is biased short, so feeding the drained law back into the score
    would favour the shorter, more-spliced path, and the loop could run away.

    ``lift`` is an out-parameter for an origin-split oracle (``lift_choices`` in `scripts/design/_oracle.py`):
    the drain conditions on the whole tally, so the oracle replays the whole's drawn choices inside each partition,
    and needs the choices, the undrained payload and the two index-derived arrays `drain` takes, which exist only
    here. Like ``calibrate(diagnostics=)``, it is inert in production. An empty side buffer leaves ``lift`` untouched.
    ``regions`` is the index's region frame (``RegionArrays.from_index``), which a run builds once.
    """
    from .second_pass import drain_held

    held = payload.deferred.n_fragments
    if held == 0:
        # Not an error, and logged: a library with no annotated intron in any mate gap is a
        # real state. Left undrained, so `payload.drain is None` continues to mean "pass one only".
        logger.info("[SP2] nothing held; the side buffer is empty and the drain is skipped")
        return payload

    start = time.perf_counter()
    graph = _scan_graph(index, _graph)
    _, _, region_types = graph.partition
    sj = graph.junctions
    # Scored, drawn and drained a slice of the bank at a time, the same bits as whole: a deep library's side buffer
    # can run to tens of millions of records, and its whole-bank temporaries were more than twice the bank.
    result = drain_held(
        payload,
        # Pass one's length models, de-tilted as calibration's are: the scorer weighs a candidate length by
        # `f(L)`, and the raw sj-tilted RNA pool would favour the longer hypothesis
        fl_models=library_fl_models(payload, index, regions),
        # `P(align_strand agrees | RNA)`: near 0 on an R1-antisense (dUTP) library, where disagreement is likely
        rna_sense_frac=strand_models.p_r1_sense,
        regions=regions,
        sj=sj,
        region_types=region_types,
        seed=seed,
        records_per_slice=CONSTANTS.resources.held_records_per_slice,
        keep_choices=lift is not None,
        n_threads=n_threads,
        ref_group_ids=(
            index.ref_group_ids if getattr(index, "has_multiple_groups", False) else None
        ),
    )
    drained = result.payload
    if lift is not None:
        # ``undrained`` is the payload as it entered here, not ``drained``: the drained bank is empty by
        # design ("after it nothing is held"), so it cannot supply `lift_choices`' key pool.
        lift.update(undrained=payload, choices=result.choices, region_types=region_types, sj=sj)
    report = drained.drain
    logger.info(
        "[SP2] drained %d held fragments (%d held on their placements) in %.1f s: %d deposited, "
        "%d dropped (%d chose a hypothesis that implies no gap intron, %d one that implies a gap "
        "intron); %d had candidates tied for the lead",
        report.offered,
        report.offered_multimapper,
        time.perf_counter() - start,
        report.deposited,
        report.dropped,
        report.chose_no_implied_intron,
        report.chose_implied_intron,
        result.n_undecided,
    )
    return drained


def _wire_calibration_regions(
    scanner,
    index: TranscriptIndex,
    max_frag_length: int,
    graph: ScanGraph | None = None,
) -> None:
    """Install the index's splice graph into a native BamScanner: the region partition, then the sj.

    :func:`~rigel.calibration.splice_graph.build_region_partition_arrays` flattens the per-reference
    partition into the ``(region_bounds, ref_region_bound_offsets, n_refs, region_types, max_length)`` ABI, and
    :func:`~rigel.calibration.splice_graph.build_sj_arrays` builds the sj CSR keyed by the
    flat region_bound index. Both are derived from ``index.regions_df``/``index.edges_df`` and ordered to match
    ``index.ref_names``, which is the resolver's reference-id space.

    Both calls are required: ``set_regions`` refuses to run twice, and ``scan`` refuses to run without ``set_sj``,
    because a missing sj table would read every intron as unannotated and leave the spliced banks silently empty.
    """
    graph = _scan_graph(index, graph)
    region_bounds, ref_region_bound_offsets, region_types = graph.partition
    n_refs = len(index.ref_names)
    scanner.set_regions(
        np.ascontiguousarray(region_bounds, dtype=np.int64),
        np.ascontiguousarray(ref_region_bound_offsets, dtype=np.int64),
        n_refs,
        np.ascontiguousarray(region_types, dtype=np.uint8),
        int(max_frag_length),
    )
    # ``edge_row`` is not passed: it is a join key back to ``index.edges_df``, not the sj id (the CSR slot is), and
    # indexing a sj bank with it would write past the end of the array
    sj = graph.junctions
    scanner.set_sj(
        np.ascontiguousarray(sj.offsets, dtype=np.int64),
        np.ascontiguousarray(sj.boundary_right, dtype=np.int64),
        np.ascontiguousarray(sj.strand, dtype=np.int8),
    )


# ---------------------------------------------------------------------------
# Quantify from buffer (the locus EM)
# ---------------------------------------------------------------------------


def length_models(tables: "LengthTables") -> tuple[FragmentLengthModel, FragmentLengthModel]:
    """``(rna_fl, gdna_fl)``: the scorer's two length models, on the EM's tables (:func:`length_tables`)."""
    max_size = int(tables.rna.size) - 1
    return (
        FragmentLengthModel.from_pmf(tables.rna, max_size),
        FragmentLengthModel.from_pmf(tables.gdna, max_size),
    )


def transcript_geometry(
    index: TranscriptIndex,
    rna_fl,
    calibration: "CalibrationResult",
    region_arrays: "RegionArrays",
    tables: "LengthTables",
    n_threads: int = 1,
    *,
    junctions: SpliceJunctionGeometry | None = None,
) -> tuple[float, TranscriptGeometry]:
    """``(junction_cap, geometry)``: the cap on a junction's capture price and the transcripts' effective lengths, read
    from one frame of the index's pieces and cuts (``calibration.capture_eff_length.TranscriptFrame``). The frame is
    tens of millions of rows on a whole genome, built and read a block of transcripts at a time, and is dropped on
    return, before a fragment is scored.

    ``calibration`` holds the efficiencies RNA is captured with (``capture_eff_length.captured_as_rna``). The cap is its
    saturated level, raised as far as RNA's spliced fragments support (``fit_junction_cap``). ``effective_lengths_em`` are capture-contracted by the rule the gDNA component's length
    takes too (each transcript's share of every region, boundary and junction its fragments deposit on, at that
    object's capture efficiency, a junction's capped at the cap), so every component competes on one footing under
    capture. ``effective_lengths``, TPM's, stay the full FL-marginal length over the observable starts. Where every
    capture efficiency is exactly 1 (no landscape, or a reading of 1 everywhere) the two are bit-identical, whatever
    the length tables (``calibration/capture_eff_length.py``). The frame's shares run on ``n_threads`` threads.
    """
    if rna_fl.n_observations <= 0:
        raise ValueError(
            "the library carries no RNA fragment-length observation, so no transcript has an "
            "effective length; nothing can be quantified."
        )
    from .calibration.capture_eff_length import (
        TranscriptFrame,
        fit_junction_cap,
        observable_conditional_eff_lengths,
        observable_fl_eff_lengths,
        transcript_capture_eff_lengths,
    )

    frame = TranscriptFrame(
        index,
        region_arrays,
        tables,
        n_threads,
        price_shares=calibration.gdna_capture_weight != 0.0,
    )
    junction_cap = fit_junction_cap(calibration, frame, junctions=junctions)
    em_base = observable_fl_eff_lengths(frame, rna_fl, min_value=0.0)
    effective_lengths = np.maximum(em_base, CONSTANTS.fragment_length.min_effective_length)
    conditional_effective_lengths = observable_conditional_eff_lengths(frame, tables.rna)
    effective_lengths_em = transcript_capture_eff_lengths(calibration, frame, em_base, junction_cap)
    return junction_cap, TranscriptGeometry(
        effective_lengths=effective_lengths,
        effective_lengths_em=effective_lengths_em,
        conditional_effective_lengths=conditional_effective_lengths,
    )


def score_fragments(
    buffer: FragmentBuffer,
    index: TranscriptIndex,
    strand_models: StrandModels,
    rna_fl,
    gdna_fl,
    stats: PipelineStats,
    estimator: AbundanceEstimator,
    scoring: "FragmentScoringConfig",
    log_every: int,
    annotations,
    place_efficiencies,
    gdna_weights,
    *,
    controls: RNAOnlyControls | None = None,
    ref_log_weight=None,
) -> "ScoredFragments":
    """Build the scorer and route the buffer.

    Price each hit at the mismatch rate measured on unique unspliced hits. ``ref_log_weight`` is the log of gDNA's rate on
    each reference over the highest group's, where the index declares several groups.
    """
    mismatch_log_penalty, clip_log_penalty = sequence_log_penalties(stats.mismatch_rate)
    scorer = build_scorer(
        strand_models,
        rna_fl,
        gdna_fl,
        index,
        overhang_log_penalty=scoring.overhang_log_penalty,
        mismatch_log_penalty=mismatch_log_penalty,
        clip_log_penalty=clip_log_penalty,
        pruning_min_posterior=scoring.pruning_min_posterior,
        t_eff_len_em=estimator._t_eff_len_em,
        gdna_ref_log_weight=ref_log_weight,
    )
    router = FragmentRouter(
        scorer,
        estimator,
        stats,
        index,
        annotations=annotations,
        place_efficiencies=place_efficiencies,
        gdna_weights=gdna_weights,
        intergenic_ref_log_weights=ref_log_weight,
    )
    # routing consumes the buffer; the router and the scorer go with this frame
    return router.route(
        buffer,
        log_every,
        n_threads=estimator.em_config.n_threads,
        controls=controls,
    )


def _assign_locus_ids(estimator: AbundanceEstimator, multi_loci: list) -> None:
    """Stamp ``multi_locus_id`` onto every transcript on the estimator — the ``locus_id`` column of the
    output tables and the annotated BAM's ZL tag."""
    for locus in multi_loci:
        for t_idx in locus.transcript_indices:
            estimator.locus_id_per_transcript[int(t_idx)] = locus.multi_locus_id


def populate_em_annotations(
    batch_parts,
    out_winner_tid,
    out_winner_post,
    out_n_candidates,
    annotations,
    index,
):
    """Populate AnnotationTable from EM assignment output and partition metadata."""
    t_to_g = index.t_to_g_arr
    is_synth_arr = index.t_df["is_synthetic"].values.astype(bool)

    # Concatenate per-locus metadata in same order as C++ output
    frag_ids = np.concatenate([p.frag_ids for p in batch_parts])
    frag_class = np.concatenate([p.frag_class for p in batch_parts])
    # True per-fragment locus-subproblem id (so in-locus gDNA winners keep their
    # locus in the ZL tag, instead of collapsing to -1 via the winning transcript).
    locus_ids = np.concatenate(
        [np.full(p.frag_ids.shape[0], p.locus_id, dtype=np.int32) for p in batch_parts]
    )

    n = len(frag_ids)
    best_tid = np.asarray(out_winner_tid, dtype=np.int32)
    posteriors = np.asarray(out_winner_post, dtype=np.float32)
    n_cand = np.asarray(out_n_candidates, dtype=np.int32)

    # Gene index: map valid transcript winners to gene
    valid_t = best_tid >= 0
    best_gid = np.full(n, -1, dtype=np.int32)
    best_gid[valid_t] = t_to_g[best_tid[valid_t]]

    # ZF assignment flags bitfield
    tx_flags = np.full(n, AF_UNRESOLVED, dtype=np.uint8)
    tx_flags[best_tid == EM_WINNER_GDNA] = AF_GDNA_EM
    tx_flags[best_tid == EM_WINNER_INTERGENIC] = AF_GDNA_INTERGENIC
    if valid_t.any():
        winner_tids = best_tid[valid_t]
        tx_flags[valid_t] = winner_flags(is_synth_arr[winner_tids])

    # Clean sentinels: the locus's gDNA and the intergenic term -> -1
    best_tid_clean = best_tid.copy()
    best_tid_clean[(best_tid == EM_WINNER_GDNA) | (best_tid == EM_WINNER_INTERGENIC)] = -1

    annotations.add_batch(
        frag_ids=frag_ids,
        best_tids=best_tid_clean,
        best_gids=best_gid,
        tx_flags=tx_flags,
        posteriors=posteriors,
        frag_classes=frag_class.view(np.int8),
        n_candidates=n_cand,
        locus_ids=locus_ids,
        hits=winning_hits(batch_parts, best_tid),
    )


def em_pseudocounts(
    gdna_count: np.ndarray, fragment_count: np.ndarray, n_gdna_eligible: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """The locus EM's two pseudocounts, ``(gdna_prior_count, rna_prior_count)``, per locus.

    The odds are calibration's gDNA share of the locus. The EM's theta is each component's share of every fragment
    in the locus (the E-step's units and the deterministic spliced fragments, which skip the E-step but enter every
    M-step), and the grouped prior update is exact EM for ``P_g log theta_g + P_R log(1 − theta_g)``, which leaves
    the EM's own estimate in place iff ``P_g : P_R = G : (N − G)``. ``gdna_count`` and ``fragment_count`` are
    calibration's two counts of the locus (``LocusPriors``): its gDNA fragments, and every fragment it deposited on
    the same objects. Both hold a multimapper once, where the second pass drew it, so the share is read over one set
    of fragments and applied to the whole locus; a fragment calibration never saw carries the locus's share, not RNA.

    The strength is one pseudocount per unit that has a gDNA candidate; it is chosen, not derived. A locus with no
    gDNA candidate, or none of whose fragments calibration counted, gets no prior. A gDNA count above the fragment
    count, beyond rounding, is refused: the two are one tally, so it is an accounting error, and clipping it would
    hand the locus a share of one and RNA no pseudocount at all.
    """
    gdna_count = np.asarray(gdna_count, dtype=np.float64)
    fragment_count = np.asarray(fragment_count, dtype=np.float64)
    n_gdna_eligible = np.asarray(n_gdna_eligible, dtype=np.float64)
    if not (np.all(np.isfinite(gdna_count)) and np.all(gdna_count >= 0.0)):
        # calibration's counts are finite and nonnegative; a clamp here would read a broken one as no gDNA
        raise ValueError(
            "a locus's gDNA count must be finite and nonnegative, as calibration's counts are"
        )
    seen = fragment_count > 0
    share = np.divide(gdna_count, fragment_count, out=np.zeros_like(gdna_count), where=seen)
    if np.any(share > 1.0 + CONSTANTS.calibration.fraction_tolerance):
        i = int(np.argmax(share))
        raise ValueError(
            f"a locus's gDNA count ({float(gdna_count[i])!r}) exceeds its count of every fragment "
            f"({float(fragment_count[i])!r}); the two must be read over the same fragments."
        )
    share = np.minimum(share, 1.0)  # within the tolerance above 1, never further
    strength = np.where(seen, n_gdna_eligible, 0.0)
    gdna_prior = strength * share
    return gdna_prior, strength - gdna_prior


def run_locus_em_partitioned(
    estimator: AbundanceEstimator,
    partitions: dict,
    multi_loci: list,
    index: TranscriptIndex,
    gdna_count: np.ndarray,
    fragment_count: np.ndarray,
    gdna_eff_len: np.ndarray,
    *,
    reported_gdna_eff_len: np.ndarray | None = None,
    intergenic_rate: float = 0.0,
    annotations: "AnnotationTable | None" = None,
    emit_locus_stats: bool = False,
) -> None:
    """Run the per-locus batch EM and record lean per-locus results.

    Hands every locus's inputs to the native EM, which reads each array by its name, and runs the whole batch in
    one ``run_batch_locus_em_partitioned`` call (the solver runs its own threads), and appends a per-locus dict to
    ``estimator.locus_results`` for ``get_loci_df``. Calibration enters as its per-locus gDNA count, which
    :func:`em_pseudocounts` reads against its count of every fragment it deposited on the locus. The loci table's
    ``has_gdna`` is structural: some unspliced unit carries a finite gDNA log-likelihood. Its gDNA length is
    ``reported_gdna_eff_len``, which leaves out the references' density scales that ``gdna_eff_len`` may carry.
    """
    if not multi_loci:
        return

    parts = [partitions[loc.multi_locus_id] for loc in multi_loci]
    ids = [loc.multi_locus_id for loc in multi_loci]
    n_gdna_eligible = np.array([p.n_gdna_eligible for p in parts], dtype=np.float64)
    gdna_prior, rna_prior = em_pseudocounts(
        np.asarray(gdna_count, dtype=np.float64)[ids],
        np.asarray(fragment_count, dtype=np.float64)[ids],
        n_gdna_eligible,
    )
    gdna_prior = np.ascontiguousarray(gdna_prior)
    rna_prior = np.ascontiguousarray(rna_prior)

    em_result = estimator.run_batch_locus_em_partitioned(
        parts,
        [loc.transcript_indices for loc in multi_loci],
        gdna_prior,
        rna_prior_count=rna_prior,
        gdna_eff_len=np.ascontiguousarray(gdna_eff_len[ids], dtype=np.float64),
        intergenic_rate=intergenic_rate,
        emit_locus_stats=emit_locus_stats,
        emit_assignments=annotations is not None,
    )
    total_gdna_em, rna_arr, gdna_arr = em_result[0], em_result[1], em_result[2]
    if annotations is not None:
        populate_em_annotations(parts, em_result[3], em_result[4], em_result[5], annotations, index)
    n_em_fragments = [part.n_units for part in parts]
    _record_locus_results(
        estimator,
        multi_loci,
        index,
        rna_arr,
        gdna_arr,
        gdna_prior,
        rna_prior,
        n_em_fragments=n_em_fragments,
        has_gdna=n_gdna_eligible > 0,
        gdna_eff_len=gdna_eff_len if reported_gdna_eff_len is None else reported_gdna_eff_len,
    )

    n_units = sum(n_em_fragments)
    logger.info(
        "[DONE] Per-locus EM: %d loci, %d ambiguous fragments, gDNA EM=%.0f",
        len(multi_loci),
        n_units,
        total_gdna_em,
    )


def _record_locus_results(
    estimator: AbundanceEstimator,
    multi_loci: list,
    index: TranscriptIndex,
    rna_arr: np.ndarray,
    gdna_arr: np.ndarray,
    gdna_prior: np.ndarray,
    rna_prior: np.ndarray,
    *,
    n_em_fragments: list[int],
    has_gdna: np.ndarray,
    gdna_eff_len: np.ndarray,
) -> None:
    """Append each locus's lean result to ``estimator.locus_results``, the rows ``get_loci_df`` builds the loci table
    from; ``n_genes`` counts the annotated genes among the locus's transcripts."""
    t_to_g = index.t_to_g_arr
    is_synth_g = index.g_df["is_synthetic"].to_numpy()
    for i, loc in enumerate(multi_loci):
        lid = loc.multi_locus_id
        gene_set = {
            int(t_to_g[int(t)])
            for t in loc.transcript_indices
            if not is_synth_g[int(t_to_g[int(t)])]
        }
        estimator.locus_results.append(
            {
                "locus_id": lid,
                "locus_span_bp": loc.span_bp,
                "n_genes": len(gene_set),
                "n_em_fragments": int(n_em_fragments[i]),
                "rna_total": float(rna_arr[i]),
                "count_gdna": float(gdna_arr[i]),
                "count_gdna_prior": float(gdna_prior[i]),
                "count_rna_prior": float(rna_prior[i]),
                "has_gdna": bool(has_gdna[i]),
                "gdna_em_effective_length": float(gdna_eff_len[lid]),
            }
        )


def quant_from_buffer(
    buffer: FragmentBuffer,
    index: TranscriptIndex,
    strand_models: StrandModels,
    tables: "LengthTables",
    region_arrays: "RegionArrays",
    stats: PipelineStats,
    calibration: "CalibrationResult",
    rna_calibration: "CalibrationResult",
    junction_cap: float,
    geometry: TranscriptGeometry,
    *,
    em_config: EMConfig,
    scoring: FragmentScoringConfig,
    log_every: int = BamScanConfig.log_every,
    annotations: "AnnotationTable | None" = None,
    emit_locus_stats: bool = False,
    controls: RNAOnlyControls | None = None,
    junctions: SpliceJunctionGeometry | None = None,
    groups: "GroupRates | None" = None,
) -> AbundanceEstimator:
    """Quantify buffered fragments: calibration prior → per-locus EM.

    Scores the buffer with the EM's two length tables (:func:`length_tables`), prices every junction under one cap
    (``junction_cap``, :func:`transcript_geometry`) in a multimapper's place weights as the transcripts' lengths
    (``geometry``) were priced, by the efficiencies RNA is captured with (``rna_calibration``). gDNA's term takes what
    capture gives gDNA at each place over RNA (``GdnaPlaceWeights``). Builds connected-component loci, turns the per-region ``CalibrationResult``
    into each locus's gDNA count, fragment count and gDNA length (``assemble_priors``), partitions
    the global CSR, and runs the per-locus EM, whose pseudocounts read the gDNA count
    against the fragment count (``em_pseudocounts``). ``groups`` is what the reference groups differ by, where the index
    declares several (``calibration.group_slice.GroupRates``). Returns the populated ``AbundanceEstimator``.
    """
    from . import locus_partition as _lp
    from .calibration.capture_eff_length import GdnaPlaceWeights, place_efficiencies
    from .calibration.local_gdna import (
        fit_reference_gdna_scales,
        scaled_gdna_calibration,
        with_group_weights,
    )
    from .calibration.priors import assemble_priors, intergenic_gdna_rate
    from .locus import build_multi_loci

    # The scorer's two tables: one shared law unless the data show a difference capture cannot make. The
    # transcripts' geometry and RNA's normaliser read the same tables; calibration and the priors keep `gdna_pmf`.
    rna_fl, gdna_fl = length_models(tables)

    # gDNA's density on each reference: a locus that joins several has one gDNA rate, so its place weights and its
    # length carry what the references differ by
    ref_scales = fit_reference_gdna_scales(
        calibration, region_arrays, None if groups is None else groups.ref_group_ids
    )
    _log_reference_gdna_scales(ref_scales, index.ref_names)

    estimator = AbundanceEstimator(
        index.num_transcripts,
        em_config=em_config,
        geometry=geometry,
        is_synthetic=index.t_df["is_synthetic"].values,
        t_to_g=index.t_to_g_arr,
        num_genes=index.num_genes,
    )
    estimator.reference_gdna_scales = ref_scales

    em_data = score_fragments(
        buffer,
        index,
        strand_models,
        rna_fl,
        gdna_fl,
        stats,
        estimator,
        scoring,
        log_every,
        annotations,
        # each multimapper's place weighs its candidates by its capture, a junction's at the lengths' own cap
        place_efficiencies(rna_calibration, region_arrays, index, junction_cap, junctions=junctions)
        if groups is None
        else groups.place_efficiencies,
        None
        if (rna_calibration is calibration and not ref_scales.active)
        else GdnaPlaceWeights(
            scaled_gdna_calibration(calibration, ref_scales), rna_calibration, region_arrays, index
        ),
        controls=controls,
        ref_log_weight=None if groups is None else groups.log_ref_weight,
    )

    multi_loci = build_multi_loci(em_data, index)
    _assign_locus_ids(estimator, multi_loci)

    if em_data.n_units == 0 or not multi_loci:
        return estimator

    # Global frag_ids are needed only for build_multi_loci's BAM-order sort unless annotating;
    # free them before the loci take their inputs, so no copy stays live.
    if annotations is None:
        em_data.frag_ids = None

    priors = assemble_priors(
        calibration,
        region_arrays,
        multi_loci,
        # the scorer multiplied the same two into gDNA's term at each place
        scales=ref_scales
        if groups is None
        else with_group_weights(ref_scales, groups.ref_weight, region_arrays),
    )
    if controls is not None:
        controls.exclude_gdna(multi_loci, em_data)
    partitions = _lp.view_and_free(em_data, multi_loci)
    # The loci's inputs hold what they need of unit_indices; drop these references before peak EM memory.
    empty_units = np.empty(0, dtype=np.int32)
    multi_loci = [replace(loc, unit_indices=empty_units) for loc in multi_loci]
    run_locus_em_partitioned(
        estimator,
        partitions,
        multi_loci,
        index,
        priors.gdna_count,
        priors.fragment_count,
        priors.gdna_eff_len,
        reported_gdna_eff_len=priors.reported_gdna_eff_len,
        intergenic_rate=(
            intergenic_gdna_rate(calibration, region_arrays)
            if groups is None
            else groups.anchor_rate
        ),
        annotations=annotations,
        emit_locus_stats=emit_locus_stats,
    )
    del partitions
    return estimator


# ---------------------------------------------------------------------------
# Full pipeline orchestration
# ---------------------------------------------------------------------------


def warn_of_missing_rrna(index: TranscriptIndex) -> None:
    """Warn where the index was built over copies of the ribosomal repeat that have no gene
    (:attr:`~rigel.config.IndexConfig.allow_missing_rrna`) or only some of the genes that matter to a total RNA
    library."""
    from .rrna import counted, shortfall

    record = index.manifest["ribosomal"]
    if missing := record["unmodelled"]:
        logger.warning(
            "The index lacks genes for the RNA of %s of the ribosomal repeat in its genome (%s). If this library holds "
            "ribosomal RNA, much of it is counted below as gDNA and as nascent RNA. 'rigel rrna' adds the genes to the "
            "annotation.",
            counted(len(missing), "copy", "copies"),
            CONSTANTS.qc.examples(missing, sep="; "),
        )
    if message := shortfall(record):
        logger.warning(message)


def run_pipeline(
    bam_path,
    index: TranscriptIndex,
    config: PipelineConfig | None = None,
    *,
    before_annotated_bam: "Callable[[PipelineResult], None] | None" = None,
    before_annotated_bam_replace: "Callable[[Path], bool | None] | None" = None,
) -> PipelineResult:
    """Run the complete quantification pipeline with locus-level EM.

    Reads the BAM once with the native scanner, drains the held fragments, calibrates, then quantifies with the
    per-locus EM. The fragment buffer is cleaned up on every path, a failure included.

    Parameters
    ----------
    bam_path : str or Path
        Path to the name-sorted / collated BAM file.
    index : TranscriptIndex
        The loaded reference index.
    config : PipelineConfig or None
        Complete pipeline configuration.  If ``None``, uses defaults.
    before_annotated_bam : callable or None
        Called with the finished result before the optional annotated-BAM pass, so a caller can persist the
        quantification before a pass that re-reads the whole BAM; the CLI writes its tables here.

    Returns
    -------
    PipelineResult
    """
    from .calibration.region_arrays import RegionArrays
    from .calibration.splice_graph import ScanGraph, build_sj_geometry_arrays

    if config is None:
        config = PipelineConfig()
    bam_path = str(bam_path)
    check_annotated_bam_path(bam_path, config.annotated_bam_path)
    controls = (
        RNAOnlyControls.bind(config.rna_only_manifest, index)
        if config.rna_only_manifest is not None
        else None
    )
    warn_of_missing_rrna(index)
    scan = config.scan
    graph = ScanGraph(index)
    stats, strand_models, buffer, calibration_payload = scan_and_buffer(
        bam_path, index, scan, _graph=graph
    )
    with buffer:
        _log_sj_tags(stats, scan)
        _log_record_tags(stats)
        _log_hit_verdicts(stats)
        # The index's region frame, built once: the drain, the length models and calibration all read it
        region_arrays = RegionArrays.from_index(index)
        # The second pass drains the side buffer before calibration
        calibration_payload = drain_side_buffer(
            calibration_payload,
            index,
            strand_models,
            regions=region_arrays,
            seed=config.second_pass_seed,
            n_threads=scan.resolved_total_threads(),
            _graph=graph,
        )
        # The remaining readers need the regions and reaches at each junction,
        # in the same order. Release the scanner's lookup arrays before the solve.
        junctions = build_sj_geometry_arrays(index, slots=graph.junctions)
        del graph
        calibrated = (_calibrate_groups if index.has_multiple_groups else _calibrate_library)(
            calibration_payload,
            index,
            region_arrays,
            strand_models,
            config.calibration,
            junctions=junctions,
        )
        del calibration_payload
        annotations = None if config.annotated_bam_path is None else _annotation_table(buffer)
        estimator = quant_from_buffer(
            buffer,
            index,
            strand_models,
            calibrated.tables,
            region_arrays,
            stats,
            calibrated.calibration,
            calibrated.rna_calibration,
            calibrated.junction_cap,
            calibrated.geometry,
            em_config=config.em,
            scoring=config.scoring,
            log_every=scan.log_every,
            annotations=annotations,
            emit_locus_stats=config.emit_locus_stats,
            controls=controls,
            junctions=junctions,
            groups=calibrated.groups,
        )

    # The genome-wide gDNA track for the QC report and the bedGraph: the per-region calibration solution
    from .calibration.track import build_gdna_track

    calibration_track = build_gdna_track(calibrated.calibration, region_arrays, index.ref_names)
    del region_arrays
    result = PipelineResult(
        stats=stats,
        strand_models=strand_models,
        estimator=estimator,
        pipeline_config=config,
        calibration=calibrated.calibration,
        fl_models=calibrated.fl_models,
        length_tables=calibrated.tables,
        junction_cap=calibrated.junction_cap,
        capture_response=calibrated.response,
        calibration_track=calibration_track,
        by_group=calibrated.by_group,
    )
    if before_annotated_bam is not None:
        before_annotated_bam(result)

    # The annotated-BAM pass: re-read the BAM and write it with assignment tags (opt-in)
    if annotations is not None:
        from .annotate import write_annotated_bam

        write_annotated_bam(
            bam_path,
            str(config.annotated_bam_path),
            annotations,
            index,
            stats=stats,
            scan=scan,
            locus_id_per_transcript=estimator.locus_id_per_transcript,
            before_replace=before_annotated_bam_replace,
        )
    return result


def _calibrate(
    payload,
    index: TranscriptIndex,
    region_arrays: "RegionArrays",
    strand_models: StrandModels,
    calibration_config,
    *,
    junctions: SpliceJunctionGeometry | None = None,
) -> tuple["CalibrationResult", "FLModels"]:
    """Calibration on the drained tally over the run's region frame: deconvolve every region and boundary into gDNA /
    RNA+ / RNA−. Returns the result and the fragment-length models it read, refit on that tally."""
    from .calibration import calibrate
    from .calibration.splice_graph import build_boundary_flags_array, build_sj_geometry_arrays

    warn_if_calibration_strand_unidentifiable(strand_models)
    confidence = CONSTANTS.qc.strand_ci_confidence
    logger.info(
        "[CAL] Strand trainer: n_spliced_obs=%d  ss_est=%.6f  ε_CI(%g%%)=%.4g",
        strand_models.n_observations,
        strand_models.strand_specificity,
        100.0 * confidence,
        strand_models.strand_specificity_ci_epsilon(),
    )

    # No alignment check here: calibrate() runs it (CalibrationSubstrate.from_payload)
    boundary_flags = build_boundary_flags_array(index)
    # The sj axis, in the accumulator's sj slot order: where each sj attaches, its transcript strand and its exonic
    # reach either side. The calibrator places each sj as a factor on its two endpoint regions, never as a message
    # channel, because every sj closes a loop and the graph is not a tree.
    sj = build_sj_geometry_arrays(index) if junctions is None else junctions

    # The two component length models the calibrator's effective lengths need, refit on the drained tally
    fl_models = library_fl_models(payload, index, region_arrays)
    bins = np.arange(fl_models.gdna_pmf.size, dtype=np.float64)
    logger.info(
        "[CAL] FL models: n_gdna_pool=%.0f gdna_fl_mean=%.1f rna_fl_mean=%.1f global_fl_mean=%.1f",
        fl_models.n_gdna,
        float(np.dot(bins, fl_models.gdna_pmf)),
        float(np.dot(bins, fl_models.rna_pmf)),
        float(np.dot(bins, fl_models.global_pmf)),
    )

    calibration = calibrate(
        payload=payload,
        region_arrays=region_arrays,
        strand_model=strand_models,
        gdna_fl_pmf=fl_models.gdna_pmf,
        rna_fl_pmf=fl_models.rna_pmf,
        config=calibration_config,
        sj=sj,
        boundary_flags=boundary_flags,
    )
    # Fragments, not object incidences: each axis (regions, boundaries, sj) is converted by its own population's
    # mass per crossing before the sum, since raw banks count a fragment once per boundary it crosses and once
    # per sj it uses
    logger.info(
        "calibration: N=%d E=%d J=%d gdna_density_global=%.4g rna_sense_frac=%.3f "
        "gDNA_fragments=%.0f RNA_fragments=%.0f (sj incidences %.0f)",
        calibration.n_regions,
        calibration.n_boundaries,
        calibration.n_sj,
        calibration.gdna_density_global,
        calibration.rna_sense_frac,
        calibration.library_gdna_fragments,
        calibration.library_rna_fragments,
        float(calibration.count_rna_sj.sum()),
    )
    return calibration, fl_models


def _calibrate_library(
    payload,
    index: TranscriptIndex,
    region_arrays: "RegionArrays",
    strand_models: StrandModels,
    calibration_config,
    *,
    junctions: SpliceJunctionGeometry,
) -> _Calibrated:
    """The whole library read as one: calibration, how its RNA was captured, and the transcripts' lengths."""
    from .calibration.capture_eff_length import (
        captured_as_gdna,
        captured_as_rna,
        fit_capture_response,
    )

    calibration, fl_models = _calibrate(
        payload, index, region_arrays, strand_models, calibration_config, junctions=junctions
    )
    # The capture readings are gDNA's own. RNA's spliced fragments show whether they are capture, and how far RNA
    # follows them
    response = fit_capture_response(
        calibration,
        index,
        region_arrays,
        fl_models.rna_pmf,
        calibration_config.n_threads,
        junctions=junctions,
    )
    _log_capture_response(calibration, response)
    calibration = captured_as_gdna(calibration, response)
    rna_calibration = captured_as_rna(calibration, response)
    # The EM's two length tables: one shared law unless the data show a difference capture cannot make
    tables = length_tables(fl_models)
    _log_length_tables(tables)
    # The cap on a junction's capture price (the saturated level, raised as far as RNA's spliced fragments support) and
    # the transcripts' lengths priced under it
    junction_cap, geometry = transcript_geometry(
        index,
        length_models(tables)[0],
        rna_calibration,
        region_arrays,
        tables,
        n_threads=calibration_config.n_threads,
        junctions=junctions,
    )
    _log_junction_cap(rna_calibration.gdna_capture_saturation, junction_cap)
    return _Calibrated(
        calibration, rna_calibration, fl_models, response, tables, junction_cap, geometry
    )


def _calibrate_groups(
    payload,
    index: TranscriptIndex,
    region_arrays: "RegionArrays",
    strand_models: StrandModels,
    calibration_config,
    *,
    junctions: SpliceJunctionGeometry,
) -> _Calibrated:
    """Each reference group of the index calibrated on its own references, and the results merged onto the index's axes.

    The fragment lengths and the strands are the library's and common to all. A group that holds fragments but cannot read
    a gDNA background of its own is calibrated with those that can (``calibration.group_slice.anchored_groups``), with a
    warning. One without a fragment has no gDNA, whatever the others hold.
    """
    from .calibration import calibrate
    from .calibration.capture_eff_length import (
        CaptureResponse,
        captured_as_gdna,
        captured_as_rna,
        fit_capture_response,
        place_efficiencies,
    )
    from .calibration.group_slice import (
        GroupRates,
        anchored_groups,
        intergenic_evidence,
        merge_calibration_results,
        merge_place_efficiencies,
        slice_references,
    )
    from .calibration.priors import intergenic_gdna_rate
    from .calibration.splice_graph import build_boundary_flags_array

    warn_if_calibration_strand_unidentifiable(strand_models)
    boundary_flags = build_boundary_flags_array(index)
    fl_models = library_fl_models(payload, index, region_arrays)
    tables = length_tables(fl_models)
    _log_length_tables(tables)
    group_of_ref = np.asarray(index.ref_group_ids)

    def solved(members: list[int]):
        ref_ids = np.flatnonzero(np.isin(group_of_ref, members))
        s = slice_references(payload, index, region_arrays, junctions, boundary_flags, ref_ids)
        return s, calibrate(
            payload=s.payload,
            region_arrays=s.region_arrays,
            strand_model=strand_models,
            gdna_fl_pmf=fl_models.gdna_pmf,
            rna_fl_pmf=fl_models.rna_pmf,
            config=calibration_config,
            sj=s.sj,
            boundary_flags=s.boundary_flags,
        )

    names = index.group_names
    own = [solved([g]) for g in range(len(names))]
    members = [[g] for g in range(len(names))]
    present = [g for g, (s, _) in enumerate(own) if s.n_deposited > 0]
    if len(present) > 1:
        anchored = anchored_groups(
            [
                intergenic_evidence(own[g][1], own[g][0].region_arrays, fl_models.gdna_pmf.size - 1)
                for g in present
            ]
        )
        lenders = [g for g, has in zip(present, anchored, strict=True) if has]
        for g in (g for g, has in zip(present, anchored, strict=True) if not has):
            members[g] = sorted([g, *lenders])
            own[g] = solved(members[g])
            logger.warning(
                "The reference group %s has too little sequence between genes to read its gDNA background from. It is "
                "calibrated with the group(s) %s, as if it were one of them",
                names[g],
                CONSTANTS.qc.examples([names[x] for x in lenders]),
            )

    rna_fl = length_models(tables)[0]
    results, rna_results, responses, caps, places = [], [], [], [], []
    length = {name: np.zeros(index.num_transcripts) for name in TranscriptGeometry.__annotations__}
    rates = np.zeros(len(names))
    # a borrower's calibration holds its lenders' objects too, which their own then replace
    order = sorted(range(len(names)), key=lambda g: len(members[g]), reverse=True)
    for g in order:
        s, calibration = own[g]
        held = int(
            own[g][0]
            .payload.region_start_count[group_of_ref[s.ref_ids][s.region_arrays.ref_id] == g]
            .sum()
        )
        response = CaptureResponse(chance=0.0)
        if s.index_view.num_transcripts > 0:
            response = fit_capture_response(
                calibration,
                s.index_view,
                s.region_arrays,
                fl_models.rna_pmf,
                calibration_config.n_threads,
                junctions=s.sj,
            )
        logger.info(
            "calibration of the reference group %s: %d fragments, %d regions, gDNA density %.4g",
            names[g],
            held,
            calibration.n_regions,
            calibration.gdna_density_global,
        )
        whose = f"reference group {names[g]}: "
        _log_capture_response(calibration, response, whose)
        calibration = captured_as_gdna(calibration, response)
        rna_calibration = captured_as_rna(calibration, response)
        cap = float(rna_calibration.gdna_capture_saturation)
        if s.index_view.num_transcripts > 0:
            cap, geometry = transcript_geometry(
                s.index_view,
                rna_fl,
                rna_calibration,
                s.region_arrays,
                tables,
                n_threads=calibration_config.n_threads,
                junctions=s.sj,
            )
            for name, values in length.items():
                values[s.t_indices] = getattr(geometry, name)
            _log_junction_cap(rna_calibration.gdna_capture_saturation, cap, whose)
        rates[g] = intergenic_gdna_rate(calibration, s.region_arrays) if held else 0.0
        results.append(calibration)
        rna_results.append(rna_calibration)
        responses.append(response)
        caps.append(cap)
        places.append(
            place_efficiencies(rna_calibration, s.region_arrays, s.index_view, cap, junctions=s.sj)
        )
        members[g] = tuple(names[x] for x in members[g] if x != g or len(members[g]) == 1)
        own[g] = s, held

    slices = [own[g][0] for g in order]
    # the library's capture scalars are one group's, all of them: the one in which capture is likeliest, and of equals
    # the one with the most fragments
    lead = max(range(len(order)), key=lambda i: (results[i].gdna_capture_weight, own[order[i]][1]))
    merged, rna_merged = (
        merge_calibration_results(slices, parts, region_arrays, junctions, lead)
        for parts in (results, rna_results)
    )
    if all(r is c for r, c in zip(rna_results, results, strict=True)):
        rna_merged = merged
    return _Calibrated(
        merged,
        rna_merged,
        fl_models,
        replace(responses[lead], unstranded=any(r.unstranded for r in responses)),
        tables,
        caps[lead],
        TranscriptGeometry(**length),
        GroupRates.of(
            group_of_ref,
            merge_place_efficiencies(slices, places, region_arrays, junctions),
            rates,
        ),
        {
            names[g]: GroupCalibration(
                results[i], caps[i], responses[i], own[g][1], float(rates[g]), members[g]
            )
            for i, g in sorted(enumerate(order), key=lambda x: x[1])
        },
    )


def _log_length_tables(tables: "LengthTables") -> None:
    decision = tables.decision
    bins = np.arange(tables.rna.size, dtype=np.float64)
    logger.info(
        "[FL] length tables: captured=%.4f contrast=%.4f explained=%.4f noise=%.3g weight=%.3f "
        "rna_mean=%.1f gdna_table_mean=%.1f",
        decision.captured,
        decision.contrast,
        decision.explained,
        decision.noise,
        decision.weight,
        float(np.dot(bins, tables.rna)),
        float(np.dot(bins, tables.gdna)),
    )


def _log_reference_gdna_scales(scales: "ReferenceGdnaScales", ref_names: list[str]) -> None:
    """Log how far gDNA's density differs between the references, where it does."""
    if not scales.active:
        return
    top = int(np.argmax(scales.s_ref))
    logger.info(
        "gDNA density by reference: %d references with opportunity differ beyond Poisson noise (dispersion %.4g). "
        "Against the genome at large the scales run from %.4g to %.4g, %.4g at the median; the highest is %s's",
        scales.n_live,
        scales.alpha,
        float(scales.s_ref.min()),
        float(scales.s_ref.max()),
        float(np.median(scales.s_ref)),
        ref_names[top],
    )


def _log_capture_response(
    calibration: "CalibrationResult", response: "CaptureResponse", whose: str = ""
) -> None:
    """Log how far gDNA's correction for capture is applied, what shows the capture, and how RNA was captured. ``whose``
    opens each line with the reference group it is about, when the references are grouped."""
    if calibration.gdna_capture_weight == 0.0:
        return
    logger.info(
        "%scapture: gDNA's enrichment is applied at the power %.4g, by the library's exons (raised at a chance of "
        "%.4g) and the RNA at %d pairs of neighbouring junctions with exactly the same transcripts (%.1f nats, evidence "
        "for capture counting %.3g; unevenness %.3f, drift %.3f a kilobase). gDNA's saturated enrichment is %.4g×",
        whose,
        response.chance,
        calibration.exons_raised,
        response.pairs,
        response.evidence,
        calibration.readings_trusted,
        response.unevenness,
        response.drift,
        calibration.gdna_capture_saturation**response.chance,
    )
    logger.info(
        "%scapture: if there was any, RNA was captured as gDNA was at %.4g of the genes, following %.3f ± %.3f of the "
        "differences among captured places, and otherwise has %.3f of every log efficiency",
        whose,
        response.alike,
        response.followed,
        response.error,
        response.part,
    )
    if response.unstranded:
        logger.warning(
            "%sThis library looks captured, and only %.1f %% of its fragments keep their strand. If it was captured, the split "
            "between gDNA and RNA may be far off in either direction: Rigel does not support captured libraries without "
            "strands. If it was not, a capture correction is applied that it does not need",
            whose,
            100.0 * max(calibration.rna_sense_frac, 1.0 - calibration.rna_sense_frac),
        )


def _log_junction_cap(saturation: float, junction_cap: float, whose: str = "") -> None:
    """Log where the junction cap sits, and whether RNA's spliced fragments raised it. ``whose`` is as above."""
    if junction_cap == saturation:
        logger.info(
            "%sjunction cap: the saturated level, %.4g× the uncaptured baseline "
            "(the spliced counts raise nothing)",
            whose,
            saturation,
        )
    else:
        logger.info(
            "%sjunction cap: %.4g× the uncaptured baseline, raised by RNA's spliced fragments from the saturated level, "
            "%.4g×",
            whose,
            junction_cap,
            saturation,
        )


def _annotation_table(buffer: FragmentBuffer) -> "AnnotationTable":
    """The empty per-fragment table the annotated-BAM pass reads, with room for a row a buffered hit. A fragment takes
    one at most, from routing or from the EM, so its rows always fit."""
    from .annotate import AnnotationTable

    return AnnotationTable.create(capacity=buffer.total_fragments)
