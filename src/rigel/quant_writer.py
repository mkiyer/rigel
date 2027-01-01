"""What ``rigel quant`` writes: its tables, its calibration track and ``summary.json``, by the contract of
:mod:`rigel.outputs`. It takes the run's results and the command as the run resolved it; the CLI owns the arguments
(the command record, ``config.yaml``).
"""

from __future__ import annotations

import contextlib
import json
import logging
import time
from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING

from . import outputs
from .config import CONSTANTS

if TYPE_CHECKING:
    from .sequence_groups import SequenceGroups

#: summary.json's floats (fractions, strand rates, quantiles) are rounded to this many decimals.
SUMMARY_DECIMALS = 6

#: summary.json's fragment counts are rounded to this many decimals: a hundredth of a fragment.
SUMMARY_COUNT_DECIMALS = 2

#: summary.json's lengths in bp (a length law's mean, median and standard deviation) are rounded to this many
#: decimals: a hundredth of a base.
SUMMARY_LENGTH_DECIMALS = 2

#: summary.json's strand posterior variance keeps this many significant digits: it is p(1 − p)/n, of order 1e-8 at a
#: million fragments, where fixed decimals print 0, and at most 0.25, so 8 significant digits are at least 8 decimals.
SUMMARY_VARIANCE_DIGITS = 8

#: ``fragment_lengths.feather``'s pure-pool categories, in ``FragmentPool`` order. Named here, not derived from the
#: enum, because they are an output contract: a rename in the enum must not rename a reported category.
_POOL_REPORT_NAMES = (
    "pool_gdna_intergenic",
    "pool_gdna_intronic",
    "pool_gdna_intron_exon",
    "pool_gdna_intergenic_exon",
    "pool_rna_spliced",
)


def _prior_mode(prior_modes: dict[Path, int] | None, path: Path) -> int | None:
    """Look up a file's snapshotted pre-cleanup mode, if any."""
    if not prior_modes:
        return None
    return prior_modes.get(outputs.destination_path(path))


def write_quant_outputs(
    result,
    index,
    output_dir: Path,
    *,
    tsv: bool,
    command: dict,
    write_config: Callable[[Path], None],
    sequence_groups: SequenceGroups | None = None,
    _locked: bool = False,
) -> dict:
    """Write everything ``rigel quant`` produces (:mod:`rigel.outputs`): the four quantification tables,
    ``locus_stats.feather`` when the run collected it, ``fragment_lengths.feather``, the calibration track,
    ``config.yaml`` (``write_config(path)``), and last ``summary.json``, the completion marker, which records
    ``command`` as the run was invoked. The previous run's marker and products go first under an exclusive lock on
    *output_dir*, so concurrent writers cannot interleave and an interrupted run leaves no directory a reader takes
    for a complete one. ``tsv`` adds each table's TSV mirror."""
    estimator = result.estimator
    lock = contextlib.nullcontext() if _locked else outputs.exclusive_lock(output_dir)
    with lock:
        prior_modes = outputs.begin_run(output_dir)
        for key, val in sorted(result.stats.to_dict().items()):
            if isinstance(val, (int, float)):
                logging.info(f"  {key}: {val:,}")

        tables = _write_tables(
            estimator,
            index,
            output_dir,
            tsv,
            sequence_groups=sequence_groups,
            prior_modes=prior_modes,
        )
        fl_summary, fl_histogram_df = fragment_length_report(result.fl_models)

        # The raw fragment-length histograms, long form: one (category, length, count) row per 1-bp bin
        fragment_lengths_path = outputs.table_path(output_dir, outputs.FRAGMENT_LENGTHS)
        _write_table(fl_histogram_df, fragment_lengths_path, tsv, prior_modes=prior_modes)
        logging.info(f"[DONE] Wrote {fragment_lengths_path} ({len(fl_histogram_df)} rows)")

        _write_calibration_track(result.calibration_track, output_dir, prior_modes=prior_modes)
        config_path = output_dir / outputs.CONFIG
        digest = outputs.publish_config(config_path, write_config, prior_modes)

        summary = _summary(result, index, command, tables, fl_summary)
        _log_unannotated(
            summary["unannotated"],
            captured=summary["calibration"]["gdna_capture_weight"] > 0.5
            and not summary["strand_model"]["strand_live"],
        )
        summary["config_sha256"] = digest
        if sequence_groups is not None:
            summary["sequence_groups"] = sequence_groups.summary(tables["quant"])
        retired = {
            path.name: mode & 0o666
            for path, mode in prior_modes.items()
            if path.name != outputs.SUMMARY and not path.exists()
        }
        if retired:
            summary["retired_modes"] = retired
        if command.get("arguments", {}).get("annotated_bam"):
            summary["annotated_bam_published"] = False
        summary_path = output_dir / outputs.SUMMARY
        publish_summary(summary_path, summary, prior_mode=_prior_mode(prior_modes, summary_path))
        journal = output_dir / outputs.PENDING
        try:
            journal.unlink(missing_ok=True)
        except OSError as exc:
            logging.warning("Run complete, could not remove %s: %s", journal, exc)
        return summary


def publish_summary(summary_path: Path, summary: dict, *, prior_mode: int | None = None) -> None:
    """Publish under the caller's exclusive run lock, including optional annotation confirmation."""

    def _dump(path: Path) -> None:
        with open(path, "w") as f:
            json.dump(summary, f, indent=2, allow_nan=False)

    outputs.publish(summary_path, _dump, prior_mode=prior_mode)
    logging.info(f"[DONE] Summary written to {summary_path}")


def _write_table(
    df,
    path: Path,
    tsv: bool,
    *,
    prior_modes: dict[Path, int] | None = None,
) -> None:
    """One output table: Feather v2 with zstd, and its TSV mirror under ``--tsv``, each published whole."""
    outputs.publish(
        path,
        lambda p: df.to_feather(str(p), compression=outputs.TABLE_COMPRESSION),
        prior_mode=_prior_mode(prior_modes, path),
    )
    if tsv:
        tsv_path = path.with_suffix(".tsv")
        outputs.publish(
            tsv_path,
            lambda p: df.to_csv(str(p), sep="\t", index=False),
            prior_mode=_prior_mode(prior_modes, tsv_path),
        )


def _write_tables(
    estimator,
    index,
    output_dir: Path,
    tsv: bool,
    *,
    sequence_groups: SequenceGroups | None = None,
    prior_modes: dict[Path, int] | None = None,
) -> dict:
    """Write the four quantification tables, and the per-locus EM profile when the run collected one; return the
    tables by name."""
    import pandas as pd

    tables = {
        "quant": estimator.get_counts_df(index),
        "gene_quant": estimator.get_gene_counts_df(index),
        "nascent_quant": estimator.get_nascent_quant_df(index),
        "loci": estimator.get_loci_df(index),
    }
    if sequence_groups is not None:
        sequence_groups.annotate(tables["quant"], tables["gene_quant"])
    paths = [outputs.table_path(output_dir, name) for name in outputs.QUANT_TABLES]
    for name, path in zip(outputs.QUANT_TABLES, paths):
        _write_table(tables[name], path, tsv, prior_modes=prior_modes)
    logging.info(f"[DONE] Wrote {', '.join(str(path) for path in paths)}")

    if estimator.locus_stats:
        locus_stats_path = outputs.table_path(output_dir, outputs.LOCUS_STATS)
        locus_stats_df = pd.DataFrame(estimator.locus_stats)
        _write_table(locus_stats_df, locus_stats_path, tsv, prior_modes=prior_modes)
        logging.info(f"[DONE] Wrote {locus_stats_path} ({len(locus_stats_df)} loci)")
    return tables


def _write_calibration_track(
    track,
    output_dir: Path,
    *,
    prior_modes: dict[Path, int] | None = None,
) -> None:
    """The genome-wide gDNA track, calibration's per-region gDNA level: a Feather (the report's input) and a bedGraph
    (for a genome browser)."""
    from .calibration.track import write_bedgraph

    track_path = outputs.table_path(output_dir, outputs.CALIBRATION_TRACK)
    bedgraph_path = output_dir / outputs.BEDGRAPH
    outputs.publish(
        track_path,
        lambda p: track.to_feather(str(p), compression=outputs.TABLE_COMPRESSION),
        prior_mode=_prior_mode(prior_modes, track_path),
    )
    outputs.publish(
        bedgraph_path,
        lambda p: write_bedgraph(track, p),
        prior_mode=_prior_mode(prior_modes, bedgraph_path),
    )
    logging.info(f"[DONE] Wrote {track_path} + {bedgraph_path.name} ({len(track)} regions)")


def _summary(result, index, command: dict, tables: dict, fl_summary: dict) -> dict:
    """``summary.json``: the run's command and configuration, then what the scan saw, the strand and calibration
    results, the length laws and the quantification's pools."""
    from . import __version__

    stats = result.stats
    return {
        "schema_version": outputs.SUMMARY_SCHEMA_VERSION,
        "rigel_version": __version__,
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "command": command,
        "configuration": result.pipeline_config.to_dict(),
        # the observable genome every opportunity of the run was read over: the index's mask and where it came from
        "observable_genome": observable_genome_summary(index),
        "alignment_stats": _alignment_summary(stats),
        "read_pairs": _read_pair_summary(stats),
        "fragment_stats": _fragment_summary(stats),
        "strand_model": _strand_model_summary(result.strand_models),
        "calibration": {
            **_calibration_summary(
                result.calibration, result.junction_cap, result.capture_response
            ),
            **_by_group_summary(result.by_group),
        },
        "unstranded_capture_warning": bool(result.capture_response.unstranded),
        "iteration_limit_loci": result.estimator.iteration_limit_loci,
        "unannotated": unannotated_summary(result.calibration_track, tables["gene_quant"]["count"]),
        "gdna_em_effective_length": _series_summary(tables["loci"], "gdna_em_effective_length"),
        "gdna_reference_scales": _reference_scales_summary(
            result.estimator.reference_gdna_scales, index.ref_names
        ),
        "fragment_length": fl_summary,
        "length_tables": _length_tables_summary(result.length_tables),
        "quantification": _quantification_summary(
            stats, result.estimator, index, float(tables["quant"]["count"].sum())
        ),
    }


def unannotated_summary(track, gene_count) -> dict:
    """The regions with no annotated gene that hold more fragments than the gDNA background explains: how many, their
    ``excess_fragments`` over it, and the ``largest`` by that excess, each with its place and all its ``fragments``.

    A fragment there has no transcript to belong to. If it is RNA of a gene the annotation lacks, it is counted as gDNA,
    and it biases calibration's estimate of gDNA. ``exceeds_every_gene`` states whether the excess of all these regions,
    over which one missing gene may be spread, is more than any annotated gene holds (``gene_count``)."""
    import numpy as np

    found = track[track["unannotated_excess"] > 0.0]
    largest = found.nlargest(CONSTANTS.qc.report_examples, "unannotated_excess")
    excess = float(found["unannotated_excess"].sum())
    return {
        "regions": len(found),
        "excess_fragments": round(excess, SUMMARY_DECIMALS),
        "exceeds_every_gene": bool(excess > np.max(np.asarray(gene_count), initial=0.0)),
        "largest": [
            {
                "ref": str(x.ref),
                "start": int(x.start),
                "end": int(x.end),
                "fragments": round(float(x.count_gdna + x.count_rna), SUMMARY_DECIMALS),
                "excess_fragments": round(float(x.unannotated_excess), SUMMARY_DECIMALS),
            }
            for x in largest.itertuples()
        ],
    }


def _log_unannotated(found: dict, *, captured: bool = False) -> None:
    """Name the regions without an annotated gene whose excess is largest, as a warning where all such regions together
    hold more excess fragments than the gene with the most fragments holds. In a library without strands that is likelier
    ``captured`` than not nothing distinguishes such RNA from the gDNA that probes pulled down between the genes, so the
    regions are named without a warning."""
    if not found["regions"]:
        return
    places = "; ".join(
        f"{x['ref']}:{x['start'] + 1:,}-{x['end']:,} ({x['excess_fragments']:,.0f})"
        for x in found["largest"]
    )
    more = found["regions"] - len(found["largest"])
    places += f" and {more:,} more" if more else ""
    message = (
        f"Regions without an annotated gene hold {found['excess_fragments']:,.0f} fragments more than the gDNA "
        f"background explains: {places}"
    )
    if captured:
        logging.info(
            "%s. In a captured library that may be gDNA that the probes pulled down", message
        )
    elif found["exceeds_every_gene"]:
        logging.warning(
            "%s. That is more than any annotated gene holds. If it is RNA of genes the annotation lacks, it is counted "
            "here as gDNA and biases the calibration: add the genes to the annotation and rebuild the index.",
            message,
        )
    else:
        logging.info("%s", message)


def observable_genome_summary(index) -> dict:
    """The observable genome the run read (`rigel.observable`): the index's ``rule`` for it, the observable and
    unobservable bases over the genome and ``by_reference``, and the ``store`` the index's mappable shares were
    read from (``None`` without one)."""
    from .index import load_manifest

    manifest = getattr(index, "manifest", None)
    if manifest is None:
        index_dir = getattr(index, "index_dir", None)
        if index_dir is not None:
            manifest = load_manifest(index_dir)
    record = (manifest or {}).get("observable") or {}
    df = index.unobservable_df
    masked = {ref: 0 for ref in index.ref_lengths}
    if df is not None and len(df):
        for ref, n in (df["end"] - df["start"]).groupby(df["ref"].astype(str)).sum().items():
            masked[str(ref)] += int(n)
    by_reference = {
        ref: {"observable_bases": int(n) - masked[ref], "unobservable_bases": masked[ref]}
        for ref, n in index.ref_lengths.items()
    }
    return {
        "rule": record.get("rule"),
        "observable_bases": sum(v["observable_bases"] for v in by_reference.values()),
        "unobservable_bases": sum(v["unobservable_bases"] for v in by_reference.values()),
        "store": (manifest or {}).get("mappability"),
        "by_reference": by_reference,
    }


def _alignment_summary(stats) -> dict:
    """The records: each flag counter counts every record carrying its flag (``proper_pairs`` the primary records
    flagged as a proper pair), and every record has one status."""
    return {
        "total_reads": stats.total,
        "mapped_reads": stats.total - stats.unmapped,
        "unmapped_reads": stats.unmapped,
        "secondary_reads": stats.secondary,
        "supplementary_reads": stats.supplementary,
        "proper_pairs": stats.proper_pair,
        "duplicate_reads": stats.duplicate,
        "qc_fail_reads": stats.qc_fail,
        # One status per record, summing to ``total_reads``: filtered (unmapped, or of a read pair left out whole for a
        # record that is QC-failed or a skipped duplicate),
        # used (a usable alignment's), unused (in a placed read pair, in no usable alignment), or unplaced (in a read
        # pair withheld or excluded by the multimap option)
        "records": {
            "filtered": stats.filtered,
            "used": stats.n_records_used,
            "unused": stats.n_records_unused,
            "unplaced": stats.n_records_unplaced,
        },
        # Each spliced record's junction-strand tag, read on that record: given a strand, given none, or ambiguous
        # because its XS and ts disagree; ``invalid`` counts the tag values that were neither '+' nor '-', each read
        # as absent.
        "sj_strand_tag": {
            "tagged": stats.n_sj_tag_tagged,
            "untagged": stats.n_sj_tag_untagged,
            "conflicting": stats.n_sj_tag_conflicting,
            "invalid": stats.n_sj_tag_invalid,
        },
        # NM and NH on each record: ``missing`` without the tag, ``invalid`` holding it as anything but an integer,
        # each read as absent (NM 0, NH 1); ``conflicting`` counts the alignments whose records disagree on NM, each
        # read with the larger
        "nm_tag": {
            "missing": stats.n_nm_tag_missing,
            "invalid": stats.n_nm_tag_invalid,
            "conflicting": stats.n_nm_conflicting,
        },
        "nh_tag": {"missing": stats.n_nh_tag_missing, "invalid": stats.n_nh_tag_invalid},
    }


def _read_pair_summary(stats) -> dict:
    """One outcome per read pair (a run of records sharing a name), summing to ``total``: excluded (every record
    filtered; ``excluded_duplicates`` of them as copies), withheld with no usable alignment by reason (an unpaired one
    also by the furthest check any of its alignments reached), excluded by the multimap option, or placed, unique or
    multimapping."""
    return {
        "total": stats.n_read_pairs,
        "excluded": stats.n_excluded,
        "excluded_duplicates": stats.n_excluded_duplicates,
        "withheld": {
            "unpaired": stats.n_withheld_unpaired,
            "unannotated_splice": stats.n_withheld_unannotated_splice,
            "off_index": stats.n_withheld_off_index,
            "chimeric": stats.n_withheld_chimeric,
            "unobservable": stats.n_withheld_unobservable,
        },
        "unpaired_by_reason": {
            "missing_mate": stats.n_withheld_unpaired_missing_mate,
            "reference": stats.n_withheld_unpaired_reference,
            "strand": stats.n_withheld_unpaired_strand,
            "outward": stats.n_withheld_unpaired_outward,
            "length": stats.n_withheld_unpaired_length,
            "oversized": stats.n_withheld_unpaired_oversized,
        },
        "excluded_by_option": stats.n_excluded_by_option,
        "placed": {
            "unique": stats.n_placed_unique,
            "multimapping": stats.n_placed_multimapping,
        },
    }


def _fragment_summary(stats) -> dict:
    """The fragments: genic and intergenic, the hits rejected by reason, the splice census and the mismatch rate."""
    rate = stats.mismatch_rate
    return {
        "total": stats.n_fragments,
        "genic": stats.n_fragments - stats.n_intergenic,
        "intergenic": stats.n_intergenic,
        "with_annotated_sj": stats.n_with_annotated_sj,
        # Templates whose NH exceeds the alignments reported for them (a truncated output)
        "nh_above_reported": stats.n_nh_above_reported,
        "hits_rejected": {
            "missing_mate": stats.n_hits_rejected_missing_mate,
            "reference": stats.n_hits_rejected_reference,
            "strand": stats.n_hits_rejected_strand,
            "outward": stats.n_hits_rejected_outward,
            "length": stats.n_hits_rejected_length,
            "oversized": stats.n_hits_rejected_oversized,
            "contradictory": stats.n_hits_rejected_contradictory,
            "novel_junction": stats.n_hits_rejected_novel_junction,
            "unsupported": stats.n_hits_rejected_unsupported,
            "off_index": stats.n_hits_rejected_off_index,
            "chimeric": stats.n_hits_rejected_chimeric,
            "unobservable": stats.n_hits_rejected_unobservable,
        },
        "splice": _splice_summary(stats),
        # The library's mismatch rate, read on its unique unspliced hits (their NM over the read bases they align):
        # the price of a multimapper's hit's mismatches and soft-clipped bases; null with no such hit
        "mismatch_rate": {
            "rate": None if rate is None else round(rate, SUMMARY_DECIMALS),
            "mismatches": stats.n_unique_unspliced_mismatches,
            "bases": stats.n_unique_unspliced_bases,
        },
    }


def _splice_summary(stats) -> dict:
    """The splice-type breakdown: the scanner's per-fragment census, which counts every fragment it offers the
    accumulator (and closes against the accumulator's qc block). It reports the ``spliced_implicit`` class the
    ``with_*_sj`` counters omit."""
    from .splice import SpliceType, census_field

    census = {
        "unspliced": SpliceType.UNSPLICED,
        "spliced_annotated": SpliceType.SPLICED_ANNOT,
        "spliced_implicit": SpliceType.SPLICED_IMPLICIT,
    }
    return {label: int(getattr(stats, census_field(stype))) for label, stype in census.items()}


def _strand_model_summary(sm) -> dict:
    """The strand model: the protocol and its specificity from the spliced reads, the junction table behind it, the
    junction fit (:func:`strand_fit_summary`) and the all-exonic diagnostic."""
    spliced = sm.exonic_spliced
    ci_lo, ci_hi = spliced.wald_interval_95()
    return {
        "strand_specificity": round(sm.strand_specificity, SUMMARY_DECIMALS),
        "p_r1_sense": round(sm.p_r1_sense, SUMMARY_DECIMALS),
        "read1_sense": bool(sm.read1_sense),
        "n_training_fragments": sm.n_observations,
        "posterior_variance": _significant(spliced.posterior_variance(), SUMMARY_VARIANCE_DIGITS),
        "ci_95": [round(ci_lo, SUMMARY_DECIMALS), round(ci_hi, SUMMARY_DECIMALS)],
        # The per-sj strand table this 2×2 is the marginal of, and the population the junction fit reads κ from.
        "sj": sm.sj_table.to_dict(),
        **strand_fit_summary(sm),
        # The all-exonic (RNA + gDNA) diagnostic model, never used for scoring. A positive ``contamination_gap`` means
        # unstranded gDNA pulls the all-exonic estimate toward 0.5 relative to the spliced-only model: a sign of gDNA
        # contamination.
        "diagnostics": {
            "exonic_all_specificity": round(sm.exonic.strand_specificity, SUMMARY_DECIMALS),
            "exonic_all_p_r1_sense": round(sm.exonic.p_r1_sense, SUMMARY_DECIMALS),
            "exonic_all_n_fragments": sm.exonic.n_observations,
            "contamination_gap": round(
                spliced.strand_specificity - sm.exonic.strand_specificity, SUMMARY_DECIMALS
            ),
        },
    }


def _significant(x: float, digits: int) -> float:
    """``x`` rounded to ``digits`` significant digits."""
    return float(f"{x:.{digits}g}")


def strand_fit_summary(strand_models) -> dict:
    """``summary.json``'s view of the junction fit behind κ.

    κ, the spliced reads' sense fraction, is given pooled over every read and as every reader takes it (``genuine``): the
    weighted mean of the junctions, in which one of average depth counts for a half and none for more than one, those on
    the other side counted as turned round as far as the junctions keep to one, and as near ½ as they leave open that the
    library keeps no strands. ``strand_live`` is whether the strands keep any information
    (:attr:`.StrandBalance.information`): ½ lies further from κ than one place's rate may. It decides nothing. The
    ``strand_overdispersion`` is how far one place's split may differ from the one that its composition leads to expect, as
    a standard deviation: what is unknown of κ and the scatter of a junction's own sense fraction about it together, of
    which ``strand_scatter`` is the second. The solve reads a slot's split at what its fragments are then worth, which is
    next to a beta-binomial of that spread."""
    from .calibration.strand_balance import fit_strand_balance

    table = strand_models.sj_table
    n_sense, depth = float(table.n_sense.sum()), float(table.depth.sum())
    balance = fit_strand_balance(strand_models)
    return {
        "kappa": {
            "pooled": round((n_sense + 1.0) / (depth + 2.0), SUMMARY_DECIMALS),
            "genuine": round(balance.rna_sense_frac, SUMMARY_DECIMALS),
        },
        "strand_live": balance.information > 0.0,
        "strand_overdispersion": {"value": balance.spread, "model": "beta-binomial"},
        "strand_scatter": balance.scatter,
    }


def _calibration_summary(cal, junction_cap: float, response) -> dict:
    """Calibration's library scalars, RNA's response to capture and the junction cap fitted from them, never a per-region
    dict."""
    return {
        # full precision: a density is a few fragments per Mb, which a fixed count of decimals rounds to 0
        "gdna_density_global": float(cal.gdna_density_global),
        # physical intergenic gDNA bulk density (None when no intergenic opportunity or <0.5 intergenic gDNA
        # fragments) and gDNA's capture field: the chance that the readings are capture (the weight; 0 = flat 1 everywhere)
        # and its level over the uncaptured background (the enrichment read, raised to the weight)
        "gdna_bulk_density": (
            None if cal.gdna_bulk_density is None else float(cal.gdna_bulk_density)
        ),
        "gdna_capture_weight": float(cal.gdna_capture_weight),
        "gdna_capture_saturation": float(cal.gdna_capture_saturation),
        # the chance that gDNA's readings are capture, to which they are raised, what shows it (the boundaries of
        # the exons by the chance that they are raised, the RNA at the junctions in nats), and how the RNA was captured
        "capture_response": {
            "chance": round(float(response.chance), SUMMARY_DECIMALS),
            "exons_raised": round(float(cal.exons_raised), SUMMARY_DECIMALS),
            "readings_trusted": round(float(cal.readings_trusted), SUMMARY_DECIMALS),
            "junction_evidence": round(float(response.evidence), SUMMARY_DECIMALS),
            "alike": round(float(response.alike), SUMMARY_DECIMALS),
            "followed": round(float(response.followed), SUMMARY_DECIMALS),
            "error": round(float(response.error), SUMMARY_DECIMALS),
            "part": round(float(response.part), SUMMARY_DECIMALS),
            "unevenness": round(float(response.unevenness), SUMMARY_DECIMALS),
            "drift": round(float(response.drift), SUMMARY_DECIMALS),
            "junction_pairs": int(response.pairs),
        },
        # the cap on a junction's capture price in the EM's lengths, in canonical uncaptured-baseline units:
        # starts at RNA's saturated level and rises as far as RNA's own spliced fragments support
        "junction_capture_cap": float(junction_cap),
        "fraction_rna_sense": round(float(cal.rna_sense_frac), SUMMARY_DECIMALS),
        "n_regions": int(cal.n_regions),
        "n_boundaries": int(cal.n_boundaries),
        "n_sj": int(cal.n_sj),
    }


def _by_group_summary(by_group) -> dict:
    """``by_group``: each reference group's own calibration, in the fields of the library's, with the ``fragments`` on its
    references, gDNA's ``background_rate`` between genes and the groups it was read from (``background_from``). No key
    where the index declares one group."""
    if by_group is None:
        return {}
    return {
        "by_group": {
            name: {
                "fragments": group.fragments,
                "background_rate": group.background_rate,
                "background_from": list(group.background_from),
                **_calibration_summary(
                    group.calibration, group.junction_cap, group.capture_response
                ),
            }
            for name, group in by_group.items()
        }
    }


def _reference_scales_summary(scales, ref_names) -> dict:
    """gDNA's density on each reference over that of the genome at large, as the locus EM read it
    (`calibration.local_gdna`): the ``dispersion`` between the references (``None`` where Poisson noise explains it), how
    many ``references`` have opportunity, and ``by_reference`` every scale that is not 1."""
    return {
        "dispersion": float(scales.alpha) if scales.active else None,
        "references": int(scales.n_live),
        "by_reference": {
            str(name): float(scale) for name, scale in zip(ref_names, scales.s_ref) if scale != 1.0
        },
    }


def _series_summary(df, column: str) -> dict[str, float]:
    """A table column's min, median, 95th percentile and max; zeros when the table is empty."""
    if df.empty:
        return {"min": 0.0, "median": 0.0, "p95": 0.0, "max": 0.0}
    values = df[column]
    return {
        "min": round(float(values.min()), SUMMARY_DECIMALS),
        "median": round(float(values.median()), SUMMARY_DECIMALS),
        "p95": round(float(values.quantile(0.95)), SUMMARY_DECIMALS),
        "max": round(float(values.max()), SUMMARY_DECIMALS),
    }


def _length_tables_summary(tables) -> dict:
    """The EM's two length tables and the decision behind them (`calibration.shared_length_law`): ``weight`` 0 is one
    shared law for both origins, 1 gDNA's own law brought into RNA's captured frame, continuous between.
    ``captured`` is the fraction of a capture that would explain RNA's lengths best, ``contrast`` and ``explained`` the
    Hellinger distances the weight compares, ``noise`` the squared distance that chance alone adds; the three means are the two tables' and gDNA's uncaptured law's, in bp."""
    import numpy as np

    d = tables.decision
    L = np.arange(tables.rna.size, dtype=np.float64)
    return {
        "weight": round(float(d.weight), SUMMARY_DECIMALS),
        "captured": round(float(d.captured), SUMMARY_DECIMALS),
        "contrast": round(float(d.contrast), SUMMARY_DECIMALS),
        "explained": round(float(d.explained), SUMMARY_DECIMALS),
        "noise": round(float(d.noise), SUMMARY_DECIMALS),
        "rna_table_mean": round(float(tables.rna @ L), SUMMARY_LENGTH_DECIMALS),
        "gdna_table_mean": round(float(tables.gdna @ L), SUMMARY_LENGTH_DECIMALS),
        "gdna_uncaptured_mean": round(float(tables.gdna_uncaptured @ L), SUMMARY_LENGTH_DECIMALS),
    }


def fragment_length_report(fl_models):
    """Split the fragment-length models into a lean summary + a tidy histogram table.

    Returns ``(summary_by_category, histogram_df)`` where

    * ``summary_by_category`` is ``{category: {n_observations, mean, std, median, mode, max_size, overflow_count,
      overflow_fraction}}`` (:func:`length_summary`) — small, human-readable, destined for ``summary.json`` (no raw
      per-bin arrays).
    * ``histogram_df`` is a long ``(category, length, count)`` DataFrame — the raw 1-bp histograms
      (:func:`length_histogram`), destined for ``fragment_lengths.feather``, which keeps them out of ``summary.json``.

    Every category measures one quantity, the accumulator's ``L``, over a stated population:

    ``global``
        the unconditional anchor: every deposited fragment, no purity condition.
    ``gdna`` / ``rna``
        the two modelled pools, the empirical views of what scoring and calibration actually use.
    the five ``pool_*`` rows
        the five pools unaggregated. ``gdna`` is the de-tilted histogram of ``pool_gdna_intergenic``'s
        fragments, each as far as it is read, and ``rna`` that of ``pool_rna_spliced``; the two ``*_exon`` crossing
        rows are the on-target gDNA, shown on their own so the off-target / on-target comparison is an output.

    There are no per-splice-type histograms: the scanner measures those by other rules than ``L``. The splice
    counts come from the scanner's census instead.
    """
    import pandas as pd

    models = {
        "global": fl_models.global_model(),
        "gdna": fl_models.gdna_model(),
        "rna": fl_models.rna_model(),
        **{
            name: fl_models._empirical(fl_models.pool_counts[i])
            for i, name in enumerate(_POOL_REPORT_NAMES)
        },
    }
    cats: list = []
    lengths: list = []
    counts: list = []
    for name, model in models.items():
        bins, values = length_histogram(model)
        cats += [name] * len(bins)
        lengths += bins.tolist()
        counts += values.tolist()
    histogram_df = pd.DataFrame(
        {
            "category": pd.Series(cats, dtype="category"),
            "length": pd.Series(lengths, dtype="int32"),
            "count": pd.Series(counts, dtype="float64"),
        }
    )
    return {name: length_summary(model) for name, model in models.items()}, histogram_df


def length_summary(model) -> dict:
    """A length law's statistics as ``summary.json`` reports them. ``mean``, ``std`` and ``mode`` describe the
    in-range lengths; the right-censored tail (lengths ``>= max_size``) is ``overflow_count`` and
    ``overflow_fraction``."""
    total = model.total_weight
    overflow = model.overflow_count
    return {
        # the weight that the statistics rest on: a fragment between genes counts by the part of it that is read
        "n_observations": float(round(total, SUMMARY_COUNT_DECIMALS)),
        "mean": float(round(model.mean, SUMMARY_LENGTH_DECIMALS)),
        "std": float(round(model.std, SUMMARY_LENGTH_DECIMALS)),
        "median": float(round(model.median, SUMMARY_LENGTH_DECIMALS)),
        "mode": int(model.mode),
        "max_size": int(model.max_size),
        "overflow_count": float(round(overflow, SUMMARY_COUNT_DECIMALS)),
        "overflow_fraction": float(round(overflow / total, SUMMARY_DECIMALS)) if total > 0 else 0.0,
    }


def length_histogram(model):
    """``(lengths, counts)``: a length law's 1-bp histogram, trimmed to its first and last non-empty bins."""
    import numpy as np

    nonzero = np.flatnonzero(model.counts)
    if nonzero.size == 0:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.float64)
    lo, hi = int(nonzero[0]), int(nonzero[-1]) + 1
    return np.arange(lo, hi), model.counts[lo:hi]


def _quantification_summary(stats, estimator, index, count_annotated: float) -> dict:
    """The quantification: what was counted and assigned, then the pools (:func:`quantification_pools`)."""
    is_synthetic = index.t_df["is_synthetic"].to_numpy(dtype=bool)
    n_nascent = int(is_synthetic.sum())
    return {
        # the annotated transcripts, single-exon included; ``n_nascent`` counts the synthetic spans
        "n_transcripts": int(is_synthetic.size) - n_nascent,
        "n_nascent": n_nascent,
        "n_genes": index.num_annotated_genes,
        "n_loci": len(estimator.locus_results),
        "n_unambig_assigned": stats.deterministic_unambig_units,
        "n_em_assigned": (
            stats.em_routed_unambig_units
            + stats.em_routed_ambig_same_strand_units
            + stats.em_routed_ambig_opp_strand_units
            + stats.em_routed_multimapper_units
        ),
        # dropped by a hard scoring gate (an alpha of 0): every candidate failed it, so no pool holds them
        "n_gated_out": stats.n_gated_out,
        **quantification_pools(
            stats,
            count_annotated,
            float(estimator.synthetic_count),
            float(estimator.gdna_em_count),
            float(estimator.gdna_intergenic_em_count),
        ),
    }


def quantification_pools(
    stats,
    count_annotated: float,
    count_nascent: float,
    count_gdna_em: float,
    count_gdna_intergenic_em: float,
) -> dict:
    """``summary.json``'s pools and their fractions of every fragment counted.

    An intergenic fragment reaches no locus. It is unspliced (a spliced hit the scan keeps has a transcript holding
    its junctions), so gDNA by construction: ``count_gdna`` is the EM's genic gDNA (``count_gdna_em``) plus the
    intergenic fragments; leaving them out would halve the observed contamination of a library with substantial
    gDNA. The annotated-transcript (``fraction_annotated``), synthetic-span (``fraction_nascent``) and gDNA fractions
    sum to one; ``count_gdna_em`` and ``fraction_gdna_em`` are the EM's genic part alone, and ``count_intergenic`` and
    ``fraction_intergenic`` the intergenic part, so ``count_gdna = count_gdna_em + count_intergenic``."""
    # The templates that reach no locus (``PipelineStats.n_intergenic``), and the gDNA the EM put at a multimapper's
    # intergenic place: neither is in a locus.
    intergenic = stats.n_intergenic + count_gdna_intergenic_em
    total_all = count_annotated + count_nascent + count_gdna_em + intergenic
    count_gdna = count_gdna_em + intergenic

    def share(x: float) -> float:
        return round(x / total_all, SUMMARY_DECIMALS) if total_all > 0 else 0.0

    return {
        "count_annotated": round(count_annotated, SUMMARY_COUNT_DECIMALS),
        "count_nascent": round(count_nascent, SUMMARY_COUNT_DECIMALS),
        "count_gdna": round(count_gdna, SUMMARY_COUNT_DECIMALS),
        "count_gdna_em": round(count_gdna_em, SUMMARY_COUNT_DECIMALS),
        "fraction_annotated": share(count_annotated),
        "fraction_nascent": share(count_nascent),
        "fraction_gdna": share(count_gdna),
        "fraction_gdna_em": share(count_gdna_em),
        "count_intergenic": round(intergenic, SUMMARY_COUNT_DECIMALS),
        "fraction_intergenic": share(intergenic),
    }
