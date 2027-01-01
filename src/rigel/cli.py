"""The ``rigel`` command line (the entry point registered in pyproject.toml).

Subcommands:
    rigel index   — Build reference index from FASTA + GTF
    rigel rrna    — Add the ribosomal RNA genes an annotation lacks
    rigel quant   — Single-pass BAM scan and Bayesian transcript abundance estimation
    rigel sim     — Generate synthetic test scenarios
    rigel export  — Convert feather outputs to TSV or Parquet
    rigel report  — Build a self-contained HTML QC report from a quant output directory

``rigel quant``'s tunable options map onto :class:`rigel.config.PipelineConfig` through one table, ``PARAM_SPECS``:
the parser's defaults, the keys a ``--config`` YAML may set, the run's configuration and the ``config.yaml`` a run
writes are all read from it.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import logging
import math
import os
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, get_args

from . import outputs

if TYPE_CHECKING:
    from .config import PipelineConfig
    from .sequence_groups import SequenceGroups


def get_version() -> str:
    from . import __version__

    return f"rigel {__version__}"


# ---------------------------------------------------------------------------
# Subcommand handlers
# ---------------------------------------------------------------------------


def index_command(args: argparse.Namespace) -> int:
    """Run the ``rigel index`` subcommand: the arguments resolved (CLI flags over the ``--config`` YAML over
    :class:`~rigel.config.IndexConfig`'s defaults), checked, then :meth:`TranscriptIndex.build`."""
    from .config import IndexConfig
    from .index import TranscriptIndex

    try:
        resolve_index_args(args)
        for key in ("fasta", "gtf", "output_dir"):
            val = getattr(args, key)
            if val is None or (isinstance(val, str) and not val.strip()):
                raise ValueError(
                    f"--{key.replace('_', '-')} is required (via CLI or --config YAML)"
                )
        if args.alignable_zarr is not None and not str(args.alignable_zarr).strip():
            raise ValueError("--alignable-zarr must be a non-empty path")
        if args.ref_groups is not None and not str(args.ref_groups).strip():
            raise ValueError("--ref-groups must be a non-empty path")
        fasta = Path(args.fasta)
        gtf = Path(args.gtf)
        output_dir = Path(args.output_dir)
        alignable_zarr = Path(args.alignable_zarr) if args.alignable_zarr is not None else None
        ref_groups = Path(args.ref_groups) if args.ref_groups is not None else None
        index_config = IndexConfig(
            feather_compression=args.feather_compression,
            write_tsv=not args.no_tsv,
            gtf_parse_mode=args.gtf_parse_mode,
            collapse_duplicate_transcripts=args.collapse_duplicate_transcripts,
            end_tolerance=args.end_tolerance,
            allow_missing_rrna=args.allow_missing_rrna,
        )
    except (ValueError, TypeError, OSError) as exc:
        sys.exit(f"Error: {exc}")

    if not fasta.is_file():
        sys.exit(f"Error: FASTA file not found: {fasta}")
    if not gtf.is_file():
        sys.exit(f"Error: GTF file not found: {gtf}")
    if ref_groups is not None and not ref_groups.is_file():
        sys.exit(f"Error: reference groups file not found: {ref_groups}")

    if args.no_mappability and alignable_zarr is not None:
        sys.exit("Error: --no-mappability and --alignable-zarr are mutually exclusive.")
    if not args.no_mappability and alignable_zarr is None:
        sys.exit(
            "Error: --alignable-zarr PATH is required (use --no-mappability to opt out "
            "explicitly, e.g. on a synthetic genome)."
        )

    _check_destination(output_dir)
    try:
        TranscriptIndex.build(
            fasta_file=fasta,
            gtf_file=gtf,
            output_dir=output_dir,
            feather_compression=index_config.feather_compression,
            write_tsv=index_config.write_tsv,
            gtf_parse_mode=index_config.gtf_parse_mode,
            collapse_duplicate_transcripts=index_config.collapse_duplicate_transcripts,
            end_tolerance=index_config.end_tolerance,
            allow_missing_rrna=index_config.allow_missing_rrna,
            alignable_zarr_path=alignable_zarr,
            ref_groups_path=ref_groups,
            resolved_config_path=args.config or None,
        )
    # a malformed annotation, an unreadable store, references that disagree
    except (ValueError, OSError) as exc:
        sys.exit(f"Error: {exc}")
    return 0


def rrna_command(args: argparse.Namespace) -> int:
    """Run the ``rigel rrna`` subcommand: :func:`rigel.rrna.annotate` on the arguments given."""
    from .rrna import annotate

    for name in ("fasta", "gtf", "units"):
        path = getattr(args, name)
        if path is not None and not Path(path).is_file():
            sys.exit(f"Error: --{name} is not a file: {path}")
    try:
        annotate(args.fasta, args.gtf, args.output, units=args.units, sense_only=args.sense_only)
    except (ValueError, OSError) as exc:
        sys.exit(f"Error: {exc}")
    return 0


def quant_command(args: argparse.Namespace) -> int:
    """Run the ``rigel quant`` subcommand.

    Resolves the arguments (CLI flags over the ``--config`` YAML over the config defaults), loads the index, runs
    :func:`rigel.pipeline.run_pipeline` — one BAM scan, calibration, then the per-locus EM — and writes the output
    tables, ``summary.json`` and ``config.yaml``; with ``--annotated-bam``, a second pass over the BAM then writes the
    annotated BAM, checked against the scan. Every setting is checked before the index loads, and every refusal is an
    error, not a traceback.
    """
    from .config import RNAOnlyError
    from .index import IndexLoadError, TranscriptIndex
    from .pipeline import BamInputError, run_pipeline

    try:
        resolve_quant_args(args)
        bam_path, index_dir, output_dir = _quant_paths(args)
        reference = None
        if args.sequence_reference is not None:
            if not isinstance(args.sequence_reference, (str, Path)):
                raise TypeError("--sequence-reference must be a FASTA file path")
            reference = Path(args.sequence_reference)
            if not reference.is_file():
                raise ValueError(f"--sequence-reference FASTA not found: {reference}")
        # YAML may deliver a bare string; the CLI always delivers a list
        if isinstance(args.sj_strand_tag, str):
            args.sj_strand_tag = [args.sj_strand_tag]
        pipeline_config = build_pipeline_config(args)
    # a TypeError is a setting of the wrong type, as YAML's string `1e3` for an integer; an OSError a --config this
    # run cannot read
    except (ValueError, TypeError, OSError) as exc:
        sys.exit(f"Error: {exc}")
    written = {"output_dir", "annotated_bam", "tmpdir"}
    own_config = outputs.destination_path(output_dir / outputs.CONFIG)
    if args.config and outputs.destination_path(args.config) == own_config:
        # a rerun from the configuration that the run before it saved here, which this one replaces
        written.add("config_file")
    inputs = outputs.recorded_files(_command_record(args, output_dir), written)
    prior_ann = _validate_quant_io(
        bam_path,
        output_dir,
        inputs,
        annotated=pipeline_config.annotated_bam_path,
        spill_dir=pipeline_config.scan.spill_dir,
    )

    def writer():
        return outputs.exclusive_lock(
            output_dir, annotated=pipeline_config.annotated_bam_path, inputs=inputs
        )

    # Acquire the exclusive output lock and validate retireability BEFORE loading the index or scanning
    # reads so incompatible (e.g. 0.8.2) directories, lock contention, or unreadable recovery journals
    # fail immediately instead of after scan/calibration/EM.
    try:
        with contextlib.ExitStack() as lock_stack:
            ann_path = pipeline_config.annotated_bam_path
            locked = False
            if output_dir.exists():
                lock_path = output_dir / outputs.LOCK
                # Preflight an existing directory without a lock file before creating .rigel.lock so a
                # refused legacy (e.g. 0.8.2) or user directory stays completely untouched.
                if not os.path.lexists(lock_path):
                    outputs.preflight_run(output_dir)
                lock_stack.enter_context(writer())
                locked = True
                outputs.preflight_run(output_dir)
                if ann_path is not None:
                    prior_ann = outputs.verify_annotated_bam_destination(
                        ann_path, output_dir, prior=prior_ann
                    )
            if ann_path is not None and (prior_ann is None or prior_ann.state == "empty"):
                # Lock an existing empty placeholder before loading the index so two concurrent runs
                # targeting the same external destination fail before expensive work.
                lock_stack.enter_context(outputs.annotated_bam_placeholder_lock(ann_path))
                if locked:
                    prior_ann = outputs.verify_annotated_bam_destination(
                        ann_path, output_dir, prior=prior_ann
                    )

            logging.info(f"[START] Loading index from {index_dir}")
            try:
                index = TranscriptIndex.load(index_dir)
            except IndexLoadError as exc:
                sys.exit(f"Error: {exc}")
            logging.info(
                f"[DONE] Loaded index: {index.num_transcripts} transcripts, "
                f"{index.num_annotated_genes} genes"
            )

            groups = None
            if reference is not None:
                from .sequence_groups import SequenceGroups

                logging.info(f"[START] Checking spliced sequences against {reference}")
                try:
                    groups = SequenceGroups.from_reference(index, reference)
                except (ValueError, OSError) as exc:
                    sys.exit(f"Error: --sequence-reference {reference}: {exc}")
                logging.info(f"[DONE] Found {len(groups.repeats)} repeated sequences")

            if not locked:
                # Another writer may have finished and released its lock while we loaded the index: its lock file
                # stays. Only a directory that existed at preflight is a candidate for a deliberate rerun.
                try:
                    output_dir.mkdir(parents=True, exist_ok=True)
                    empty = not any(output_dir.iterdir())
                except OSError as exc:
                    sys.exit(f"Error: {exc}")
                if not empty:
                    sys.exit(
                        f"Error: Output directory {output_dir} appeared while loading the index, and is not empty"
                    )
                lock_stack.enter_context(writer())
                outputs.preflight_run(output_dir)
                if ann_path is not None:
                    prior_ann = outputs.verify_annotated_bam_destination(
                        ann_path, output_dir, prior=prior_ann
                    )

            # The tables are written before the optional annotated-BAM pass, so a failure there loses nothing.
            # The exclusive output-directory lock remains held across cleanup, table publication, and any
            # optional annotation pass so conflicting jobs fail and readers never mix generations.
            summary = None

            def _publish_outputs(result) -> None:
                nonlocal summary, prior_ann
                if ann_path is not None:
                    prior_ann = outputs.verify_annotated_bam_destination(
                        ann_path, output_dir, prior=prior_ann
                    )
                summary = write_quant_outputs(
                    result,
                    index,
                    output_dir,
                    args,
                    sequence_groups=groups,
                    _locked=True,
                )
                # Now that the tables exist, a path the disk takes for one of them shows
                _check_annotated_bam_target(
                    ann_path, bam_path, output_dir, inputs, verify_ownership=False
                )

            def _before_annotated_bam_replace(staged: Path) -> bool:
                assert ann_path is not None and prior_ann is not None
                create_only = outputs.recheck_annotated_bam_destination(
                    ann_path, output_dir, prior_ann
                )
                outputs.record_annotated_bam(ann_path, output_dir, staged, prior_ann)
                return create_only

            run_pipeline(
                bam_path,
                index,
                config=pipeline_config,
                before_annotated_bam=_publish_outputs,
                before_annotated_bam_replace=(
                    _before_annotated_bam_replace if ann_path is not None else None
                ),
            )
            if ann_path is not None and summary is not None:
                from .quant_writer import publish_summary

                # The previous BAM survives a failed second pass. Only attest to this generation
                # after the verified BAM has moved into place, while we still hold the writer lock.
                summary["annotated_bam_published"] = True
                publish_summary(output_dir / outputs.SUMMARY, summary)
    except (
        BamInputError,
        RNAOnlyError,
        outputs.OutputLockError,
        outputs.OutputConflictError,
    ) as exc:
        sys.exit(f"Error: {exc}")
    return 0


def _check_destination(directory: Path, name: str = "Output directory") -> None:
    """Check a directory to write in, or its nearest existing parent, before expensive work, without creating it."""
    if directory.is_symlink() and not directory.exists():
        sys.exit(f"Error: {name} {directory} is a broken symbolic link")
    if directory.exists():
        if not directory.is_dir():
            sys.exit(f"Error: {name} {directory} exists and is not a directory")
        if not os.access(directory, os.W_OK | os.X_OK):
            sys.exit(f"Error: {name} {directory} is not writable")
        return
    # Check the unresolved path first. resolve() alone can turn a dangling
    # ancestor symlink into a creatable path under a different directory.
    ancestor = directory.parent
    while not os.path.lexists(ancestor) and ancestor != ancestor.parent:
        ancestor = ancestor.parent
    if ancestor.is_dir():
        ancestor = ancestor.resolve()
    if not ancestor.is_dir() or not os.access(ancestor, os.W_OK | os.X_OK):
        sys.exit(f"Error: {name} {directory} cannot be created under {ancestor}")


def _quant_paths(args: argparse.Namespace) -> tuple[Path, Path, Path]:
    """The BAM, the index directory and the output directory: each required on the command line or in the
    ``--config`` YAML, and the first two must exist."""
    for attr, flag in (
        ("bam_file", "--bam"),
        ("index_dir", "--index"),
        ("output_dir", "-o/--output-dir"),
    ):
        val = getattr(args, attr)
        if val is None or (isinstance(val, str) and not val.strip()):
            raise ValueError(f"{flag} is required (via CLI or --config YAML)")
    bam_path, index_dir = Path(args.bam_file), Path(args.index_dir)
    if not bam_path.is_file():
        raise ValueError(f"BAM file not found: {bam_path}")
    if not index_dir.is_dir():
        raise ValueError(f"Index directory not found: {index_dir}")
    return bam_path, index_dir, Path(args.output_dir)


def _validate_quant_io(
    bam_path: Path,
    output_dir: Path,
    inputs: list[Path],
    *,
    annotated=None,
    spill_dir: Path | None = None,
) -> outputs.AnnotatedBamOwnership | None:
    """Refuse, before the run, every destination that it could not write to or that would replace one of its *inputs*."""
    _check_destination(output_dir)
    if spill_dir is not None:
        _check_destination(spill_dir, "--tmpdir")
        try:
            outputs.check_reserved_directory(output_dir, spill_dir)
            if annotated is not None and spill_dir.resolve().is_relative_to(
                outputs.destination_path(annotated)
            ):
                sys.exit(
                    f"Error: --tmpdir {spill_dir} would create --annotated-bam {annotated} as a directory"
                )
        except outputs.OutputConflictError as exc:
            sys.exit(f"Error: --tmpdir {spill_dir}: {exc}")

    own = (
        output_dir / outputs.LOCK,
        output_dir / outputs.PENDING,
        output_dir / outputs.ANNOTATED_BAMS,
    )
    try:
        for path in (*own, *outputs.managed_paths(output_dir)):
            outputs.check_inputs(path, inputs)
    except outputs.OutputConflictError as exc:
        sys.exit(f"Error: {exc}")
    return _check_annotated_bam_target(annotated, bam_path, output_dir, inputs)


def _check_annotated_bam_target(
    annotated,
    bam_path: Path,
    output_dir: Path,
    inputs: list[Path],
    *,
    verify_ownership: bool = True,
) -> outputs.AnnotatedBamOwnership | None:
    """Refuse, before the run, an annotated BAM the second pass could not write, a final-component symlink, or one
    that names a file this run reads or writes: one of its *inputs* or a product of the output directory
    (:mod:`rigel.outputs`), by path or through a link."""
    from .pipeline import BamInputError, check_annotated_bam_path

    if annotated is None:
        return None
    try:
        check_annotated_bam_path(bam_path, annotated)
    except BamInputError as exc:
        sys.exit(f"Error: {exc}")
    raw_target = str(annotated)
    target = Path(annotated)
    if target.name.casefold() == outputs.LOCK:
        sys.exit(f"Error: --annotated-bam {annotated} names a reserved run lock")
    if target.name.casefold() == outputs.PENDING:
        sys.exit(f"Error: --annotated-bam {annotated} names a reserved mode journal")
    if target.name.casefold() == outputs.ANNOTATED_BAMS:
        sys.exit(f"Error: --annotated-bam {annotated} names the record of a run's annotated BAMs")
    try:
        outputs.check_foreign_product(output_dir, target)
        outputs.check_inputs(target, inputs)
    except outputs.OutputConflictError as exc:
        sys.exit(f"Error: --annotated-bam {annotated}: {exc}")
    target_dest = outputs.destination_path(target)
    target_resolved = target.resolve()
    out_resolved = output_dir.resolve()
    if (
        raw_target.endswith(os.sep)
        or (os.altsep and raw_target.endswith(os.altsep))
        or target.name in ("", ".", "..")
        or target.is_dir()
        or out_resolved == target_dest
        or out_resolved.is_relative_to(target_dest)
        or out_resolved.is_relative_to(target_resolved)
    ):
        sys.exit(f"Error: --annotated-bam {annotated} is a directory: name a file path")
    for path in outputs.managed_paths(output_dir):
        if outputs.paths_collide(target, path):
            sys.exit(
                f"Error: --annotated-bam {annotated} is {path}, a file this run reads or writes: name another path"
            )
    if target.is_symlink():
        sys.exit(
            f"Error: --annotated-bam {annotated} is a symbolic link: name a concrete file path"
        )
    if target.exists() and not target.is_file():
        sys.exit(f"Error: --annotated-bam {annotated} must be a regular file")
    ownership: outputs.AnnotatedBamOwnership | None = None
    if verify_ownership:
        try:
            ownership = outputs.verify_annotated_bam_destination(target, output_dir)
        except outputs.OutputConflictError as exc:
            sys.exit(f"Error: --annotated-bam {annotated}: {exc}")
    target_dir = target_dest.parent
    if target_dir == out_resolved and not target_dir.exists():
        ancestor = target_dir.parent
        while not ancestor.exists() and ancestor != ancestor.parent:
            ancestor = ancestor.parent
        if not ancestor.is_dir() or not os.access(ancestor, os.W_OK):
            sys.exit(
                f"Error: --annotated-bam {annotated}: {target_dir} is not a directory this run can write to"
            )
        return ownership
    if not target_dir.is_dir() or not os.access(target_dir, os.W_OK):
        sys.exit(
            f"Error: --annotated-bam {annotated}: {target_dir} is not a directory this run can write to"
        )
    return ownership


def build_pipeline_config(args: argparse.Namespace) -> PipelineConfig:
    """The resolved arguments as a ``PipelineConfig``, field by field through ``PARAM_SPECS``."""
    from .config import (
        BamScanConfig,
        CalibrationConfig,
        EMConfig,
        FragmentScoringConfig,
        PipelineConfig,
    )

    sections: dict[str, dict] = {"em": {}, "scan": {}, "scoring": {}, "calibration": {}}
    top: dict = {}
    for spec in PARAM_SPECS:
        value = _cli_to_config(getattr(args, spec.cli_dest), spec.transform)
        section, _, field_name = spec.config_path.rpartition(".")
        (sections[section] if section else top)[field_name] = value
    return PipelineConfig(
        em=EMConfig(**sections["em"]),
        scan=BamScanConfig(**sections["scan"]),
        scoring=FragmentScoringConfig(**sections["scoring"]),
        calibration=CalibrationConfig(**sections["calibration"]),
        **top,
    )


# ---------------------------------------------------------------------------
# rigel quant's outputs: the tables, summary.json and config.yaml
# ---------------------------------------------------------------------------


def write_quant_outputs(
    result,
    index,
    output_dir: Path,
    args: argparse.Namespace,
    *,
    sequence_groups: SequenceGroups | None = None,
    _locked: bool = False,
) -> dict:
    """``rigel quant``'s outputs (:func:`rigel.quant_writer.write_quant_outputs`), with the command and ``config.yaml``
    as this run's arguments resolved them."""
    from . import quant_writer

    published_config = output_dir / outputs.CONFIG
    return quant_writer.write_quant_outputs(
        result,
        index,
        output_dir,
        tsv=args.tsv,
        sequence_groups=sequence_groups,
        command=_command_record(args, output_dir),
        write_config=lambda path: write_config_yaml(path, args, published_path=published_config),
        _locked=_locked,
    )


def _resolved_options(args: argparse.Namespace) -> dict:
    """Serializable option values shared by the command record and configuration replay."""
    quant: dict = {}
    for dest in _OPTION_DESTS:
        val = getattr(args, dest)
        if dest == "rna_only_manifest" and val is not None:
            val = val.to_dict()
        elif dest == "annotated_bam":
            val = str(outputs.destination_path(val)) if val else None
        elif dest == "tmpdir":
            val = str(Path(val).resolve()) if val else None
        elif dest == "sj_strand_tag" and not isinstance(val, str):
            val = list(val) if val else val
        quant[dest] = val
    return quant


def _resolved_paths(args: argparse.Namespace) -> dict[str, str]:
    """The paths a run was given, but for its options', absolute."""
    given = {key: getattr(args, key, None) for key in _CONFIG_FILE_KEYS if key != "tsv"}
    return {key: str(Path(path).resolve()) for key, path in given.items() if path is not None}


def _command_record(args: argparse.Namespace, output_dir: Path) -> dict:
    """The command as ``summary.json`` holds it: its arguments, with every path absolute and every tunable option as the
    run resolved it, and the files from which options were read. No output may replace a file that it names
    (:func:`rigel.outputs.recorded_files`)."""
    paths = {**_resolved_paths(args), "output_dir": str(output_dir.resolve())}
    read = {"config_file": args.config, "rna_only_manifest_file": args.rna_only_input}
    return {
        "subcommand": "quant",
        "arguments": {**paths, **_resolved_options(args)},
        **{key: str(Path(path).resolve()) if path else None for key, path in read.items()},
    }


def write_config_yaml(
    config_yaml_path: Path,
    args: argparse.Namespace,
    *,
    published_path: Path | None = None,
) -> None:
    """Write a config.yaml that reproduces the run.

    The file uses the keys ``--config`` accepts, every path absolute, so a user can rerun it from any directory::

        rigel quant --config results/config.yaml

    For file destinations (``annotated_bam``) only parent directories are resolved so a saved path matches the
    concrete directory entry replaced by atomic publication and never redirects replay through a leaf symlink.
    The rerun comment uses *published_path* when staging through a temporary sibling.
    """
    import yaml

    from . import __version__

    data: dict = _resolved_paths(args)
    quant = _resolved_options(args)
    tags = _cli_to_config(quant["sj_strand_tag"], "sj_tag")
    quant["sj_strand_tag"] = list(tags) if isinstance(tags, tuple) else tags.split(",")
    data["quant"] = quant
    data["tsv"] = bool(args.tsv)

    published = Path(published_path) if published_path is not None else Path(config_yaml_path)
    header = (
        f"{outputs.CONFIG_HEADER}"
        f"# Generated by {__version__} on {time.strftime('%Y-%m-%d %H:%M:%S')}\n"
        f"#\n"
        f"# Rerun with:\n"
        f"#   rigel quant --config {published.name}\n"
        f"# CLI arguments override values in this file.\n"
    )
    with open(config_yaml_path, "w") as f:
        f.write(header)
        yaml.safe_dump(data, f, default_flow_style=False, sort_keys=False, allow_unicode=True)
    logging.info(f"[DONE] Config written to {published}")


# ---------------------------------------------------------------------------
# rigel sim, export and report
# ---------------------------------------------------------------------------

#: The read-model keys a ``rigel sim`` scenario passes to ``ReadSimConfig``.
_SIM_READ_KEYS = ("frag_mean", "frag_std", "frag_min", "frag_max", "read_length", "error_rate")
#: Every top-level key ``sim_command`` reads.
_SIM_KEYS = frozenset(
    {"name", "ref_name", "genome_length", "seed", "n_fragments", "genes", *_SIM_READ_KEYS}
)
#: Every key a gene entry reads, and the ones it must have.
_SIM_GENE_KEYS = frozenset({"gene_id", "strand", "transcripts", "gene_name", "gene_type"})
_SIM_GENE_REQUIRED = frozenset({"gene_id", "strand", "transcripts"})


def _read_sim_scenario(path) -> dict:
    """A ``rigel sim`` scenario, checked before anything is written: every key one this command reads (a misspelled
    one would run on its default), at least one gene, and every gene's and transcript's keys."""
    import yaml

    from .sim.annotation import check_transcript_keys

    with open(path) as f:
        try:
            cfg = yaml.safe_load(f)
        except yaml.YAMLError as exc:
            raise ValueError(f"{path} is not valid YAML: {exc}") from exc
    if not isinstance(cfg, dict):
        raise ValueError(f"{path} must hold a mapping of scenario keys")
    unknown = sorted(set(cfg) - _SIM_KEYS)
    if unknown:
        raise ValueError(f"unknown scenario key(s): {unknown}; known: {sorted(_SIM_KEYS)}")
    genes = cfg.get("genes") or []
    if not isinstance(genes, list) or not genes:
        raise ValueError("a scenario needs at least one gene under `genes:`")
    for gene in genes:
        if not isinstance(gene, dict):
            raise ValueError(f"a gene entry must be a mapping, not {gene!r}")
        unknown = sorted(set(gene) - _SIM_GENE_KEYS)
        missing = sorted(_SIM_GENE_REQUIRED - set(gene))
        if unknown or missing:
            raise ValueError(
                f"gene {gene.get('gene_id')!r}: "
                + (f"unknown key(s) {unknown}" if unknown else f"missing {missing}")
                + f"; a gene takes {sorted(_SIM_GENE_KEYS)}"
            )
        transcripts = gene["transcripts"] or []
        if not isinstance(transcripts, list):
            raise TypeError(
                f"gene {gene.get('gene_id')!r}: `transcripts` must be a list, not {transcripts!r}"
            )
        for tdef in transcripts:
            check_transcript_keys(gene["gene_id"], tdef)
    cfg["genes"] = genes
    return cfg


def sim_command(args: argparse.Namespace) -> int:
    """Run the ``rigel sim`` subcommand; a scenario's YAML value wins over the command-line flag of its name."""
    from .config import CONSTANTS
    from .index import _INDEX_PRODUCTS
    from .sim import ReadSimConfig, Scenario
    from .sim.scenario import validate_sim_name

    try:
        cfg = _read_sim_scenario(args.config)
        output_dir = Path(args.output_dir)
        raw_scenario = Path(args.config)
        scenario = raw_scenario.resolve()
        name = validate_sim_name("name", cfg.get("name", "scenario"))
        ref_name = validate_sim_name("ref_name", cfg.get("ref_name", CONSTANTS.simulator.ref_name))
        # what is written into that folder has one of these endings, names a generated artifact, or lives under index/
        endings = (".fa", ".fai", ".gtf", ".bed", ".gz", ".bam")
        index_dir = output_dir / "index"
        planned_outputs = (
            output_dir / f"{ref_name}.fa",
            output_dir / f"{ref_name}.fa.fai",
            output_dir / "annotations.gtf",
            output_dir / f"{name}_R1.fq.gz",
            output_dir / f"{name}_R2.fq.gz",
            output_dir / f"{name}_annotation.bed",
            output_dir / f"{name}.bam",
        )
        for path in (raw_scenario, scenario):
            entry = outputs.entry_in(output_dir, path)
            if (
                outputs.entry_in(index_dir, path) is not None
                or outputs.paths_collide(path, index_dir)
                or (entry is not None and outputs.paths_collide(entry, index_dir))
            ):
                raise ValueError(
                    f"the scenario {path} lies at or inside {index_dir}, where the simulator builds its index: "
                    "keep it outside that folder"
                )
            if (
                outputs.same_folder(path.parent, output_dir) and path.suffix.lower() in endings
            ) or any(outputs.paths_collide(path, out_file) for out_file in planned_outputs):
                raise ValueError(
                    f"the scenario {path} collides with an output in {output_dir}: "
                    "name it .yaml, or keep it elsewhere"
                )
        _check_destination(output_dir)
        if index_dir.is_symlink():
            raise outputs.OutputConflictError(
                f"Refusing to write simulated index through symbolic link: {index_dir}"
            )
        if index_dir.exists() and not index_dir.is_dir():
            raise outputs.OutputConflictError(
                f"Refusing to replace non-directory index path: {index_dir}"
            )
        planned_index_outputs = tuple(
            index_dir / product for product in (outputs.LOCK, *_INDEX_PRODUCTS)
        )
        for target in (*planned_outputs, *planned_index_outputs):
            outputs.check_export_target(target, allow_overwrite=False)
        output_dir.mkdir(parents=True, exist_ok=True)

        seed = cfg.get("seed", args.seed)
        sim_config = ReadSimConfig(**{k: cfg[k] for k in _SIM_READ_KEYS if k in cfg}, seed=seed)
        sc = Scenario(
            name=name,
            genome_length=cfg.get("genome_length", args.genome_length),
            seed=seed,
            work_dir=output_dir,
            ref_name=ref_name,
        )
        for gene in cfg["genes"]:
            # a gene's optional keys are passed only when given, so the simulator's own defaults stand
            sc.add_gene(
                gene_id=gene["gene_id"],
                strand=gene["strand"],
                transcripts=gene["transcripts"],
                **{key: gene[key] for key in ("gene_name", "gene_type") if key in gene},
            )
        result = sc.build(n_fragments=cfg.get("n_fragments", args.num_reads), sim_config=sim_config)
    except (ValueError, TypeError, OSError) as exc:
        sys.exit(f"Error: {exc}")

    logging.info(f"Scenario artifacts written to {output_dir}")
    logging.info(f"  FASTA: {result.fasta_path}")
    logging.info(f"  GTF:   {result.gtf_path}")
    logging.info(f"  BAM:   {result.bam_path}")
    logging.info(f"  Index: {result.index_dir}")
    return 0


def export_command(args: argparse.Namespace) -> int:
    """Run the ``rigel export`` subcommand — convert a complete run's tables to TSV or Parquet. Only the run's own
    products are converted (:mod:`rigel.outputs`), each published whole under a shared lock on *output_dir* so export
    always reads one consistent generation; the next ``rigel quant`` in the directory removes them with its other
    products, so an export never outlives the run it was made from."""
    import pandas as pd

    output_dir = Path(args.output_dir)
    out_arg = getattr(args, "output", None)
    dest_dir = Path(out_arg) if out_arg is not None else output_dir
    if ".." in dest_dir.parts:
        dest_dir = dest_dir.resolve()
    fmt = args.format
    if not output_dir.is_dir():
        logging.error(
            f"{output_dir} holds no complete run (no {outputs.SUMMARY}): nothing to export"
        )
        return 1
    if dest_dir.is_symlink() and not dest_dir.exists():
        logging.error(f"Export destination is a broken symbolic link: {dest_dir}")
        return 1
    if dest_dir.exists() and not dest_dir.is_dir():
        logging.error(f"Export destination exists and is not a directory: {dest_dir}")
        return 1
    try:
        outputs.check_reserved_directory(output_dir, dest_dir)
        same_dir = outputs.same_folder(dest_dir, output_dir)
        with outputs.shared_lock(output_dir):
            if not outputs.is_complete(output_dir):
                logging.error(
                    f"{output_dir} holds no complete run (no {outputs.SUMMARY}): nothing to export"
                )
                return 1
            summary = json.loads((output_dir / outputs.SUMMARY).read_text(encoding="utf-8"))
            if not isinstance(summary, dict):
                raise ValueError(f"Invalid run summary in {output_dir}")
            modes = outputs.saved_modes(summary)
            inputs = outputs.recorded_files(summary.get("command"), current_output_dir=output_dir)
            ext = ".tsv" if fmt == "tsv" else ".parquet"
            feather_files = []
            for name in outputs.TABLES:
                table = outputs.table_path(output_dir, name)
                if name == outputs.LOCUS_STATS and not table.exists() and not table.is_symlink():
                    continue
                if not outputs.regular_file(table):
                    raise ValueError(f"Missing or non-regular quantification table {table}")
                target = dest_dir / f"{table.stem}{ext}"
                outputs.check_inputs(target, inputs)
                if not same_dir:
                    outputs.check_foreign_product(output_dir, target)
                outputs.check_export_target(target, allow_overwrite=same_dir)
                feather_files.append((table, target))
            if not same_dir:
                dest_dir.mkdir(parents=True, exist_ok=True)
            for fpath, out in feather_files:
                df = pd.read_feather(str(fpath))
                options = (
                    {"prior_mode": modes.get(out.name)}
                    if same_dir
                    else {
                        "before_replace": lambda _: outputs.check_export_target(
                            out, allow_overwrite=False
                        )
                    }
                )
                if fmt == "tsv":
                    outputs.publish(
                        out, lambda p: df.to_csv(str(p), sep="\t", index=False), **options
                    )
                else:
                    outputs.publish(
                        out,
                        lambda p: df.to_parquet(
                            str(p), compression=outputs.TABLE_COMPRESSION, index=False
                        ),
                        **options,
                    )
                logging.info(f"  {fpath.name} -> {out}")
    except (OSError, ValueError) as exc:
        logging.error(f"{exc}")
        return 1

    logging.info(f"[DONE] Exported {len(feather_files)} file(s) to {fmt}")
    return 0


def report_command(args: argparse.Namespace) -> int:
    """Run the ``rigel report`` subcommand — build an HTML QC report from a run."""
    from .report import build_report
    from .report.substrate import SubstrateError

    try:
        out = build_report(args.output_dir, out_path=args.output, title=args.title)
    except SubstrateError as exc:
        logging.error(f"{exc}")
        return 1
    logging.info(f"[DONE] Report written to {out}")
    return 0


# ---------------------------------------------------------------------------
# The quant options ↔ PipelineConfig registry
# ---------------------------------------------------------------------------
#
# A new tunable needs its config field (config.py), its option (the _add_quant_*_options builders) and a ParamSpec
# row below; its default, the config the run reads, summary.json's arguments and config.yaml all follow from the row.


@dataclass(frozen=True)
class ParamSpec:
    """Maps a CLI argparse dest to a config dataclass field."""

    cli_dest: str  # argparse dest, e.g. "em_iterations"
    config_path: str  # dotted config path, e.g. "em.iterations"
    transform: str = (
        "direct"  # "direct" | "invert_bool" | "sj_tag" | "path_or_none" | "gib_to_bytes"
    )


PARAM_SPECS: tuple[ParamSpec, ...] = (
    # -- EMConfig: direct mappings --
    ParamSpec("seed", "em.seed"),
    ParamSpec("em_iterations", "em.iterations"),
    ParamSpec("em_convergence_delta", "em.convergence_delta"),
    ParamSpec("assignment_mode", "em.assignment_mode"),
    ParamSpec("em_mode", "em.mode"),
    # -- BamScanConfig: direct --
    ParamSpec("include_multimap", "scan.include_multimap"),
    ParamSpec("scan_bgzf_threads", "scan.bgzf_threads"),
    ParamSpec("scan_fragments_per_chunk", "scan.fragments_per_chunk"),
    ParamSpec("scan_read_name_batch_size", "scan.read_name_batch_size"),
    # -- BamScanConfig: transformed --
    ParamSpec("keep_duplicates", "scan.skip_duplicates", "invert_bool"),
    ParamSpec("sj_strand_tag", "scan.sj_strand_tag", "sj_tag"),
    ParamSpec("tmpdir", "scan.spill_dir", "path_or_none"),
    # -- FragmentScoringConfig --
    ParamSpec("overhang_alpha", "scoring.overhang_alpha"),
    ParamSpec("pruning_min_posterior", "scoring.pruning_min_posterior"),
    # -- CalibrationConfig: advanced --
    ParamSpec("calib_refit_iters", "calibration.calib_refit_iters"),
    ParamSpec("sweep_block_slots", "calibration.sweep_block_slots"),
    ParamSpec("intron_departure_prior", "calibration.intron_departure_prior"),
    # -- Fan-out: total threads → the EM's, the scan's and calibration's budgets --
    ParamSpec("threads", "em.n_threads"),
    ParamSpec("threads", "scan.total_threads"),
    ParamSpec("threads", "calibration.n_threads"),
    # -- BamScanConfig: buffer sizing --
    ParamSpec("scan_buffer_size", "scan.buffer_size_bytes", "gib_to_bytes"),
    # -- Top-level PipelineConfig --
    ParamSpec("annotated_bam", "annotated_bam_path"),
    ParamSpec("emit_locus_stats", "emit_locus_stats"),
    ParamSpec("rna_only_manifest", "rna_only_manifest"),
)

#: Each tunable option once, in table order: ``threads`` fans out to three config fields but is one option.
_OPTION_DESTS: tuple[str, ...] = tuple(dict.fromkeys(spec.cli_dest for spec in PARAM_SPECS))

#: The keys a ``--config`` YAML may set besides the tunable options, each with the value it takes when neither the
#: command line nor the YAML sets it.
_CONFIG_FILE_KEYS = {
    "bam_file": None,
    "index_dir": None,
    "output_dir": None,
    "tsv": False,
    "sequence_reference": None,
}


def _config_to_cli(val: object, transform: str) -> object:
    """Transform a config-space default to CLI-space."""
    if transform == "direct":
        return val
    if transform == "invert_bool":
        return not val
    if transform == "sj_tag":
        return [val] if isinstance(val, str) else list(val)
    if transform == "path_or_none":
        return str(val) if val else None
    if transform == "gib_to_bytes":
        return val / (1024**3)  # bytes → GiB for CLI display
    raise ValueError(f"Unknown transform: {transform!r}")


def _cli_to_config(val: object, transform: str) -> object:
    """Transform a CLI-space value to config-space. A value a transform would read as another kind is refused, since a
    YAML value reaches here without the parser's types: ``not "false"`` is a valid ``False``, and a GiB count that is
    a string or a bool would multiply."""
    if transform == "direct":
        return val
    if transform == "invert_bool":
        if not isinstance(val, bool):
            raise TypeError(f"a switch must be true or false; got {val!r}")
        return not val
    if transform == "sj_tag":
        if isinstance(val, str):
            if not val:
                raise ValueError(
                    "sj_strand_tag must not be empty; use 'none' to read no splice-junction strand tag."
                )
            return val
        if not isinstance(val, (list, tuple)):
            raise TypeError(f"sj_strand_tag must be a tag name or list of tag names; got {val!r}")
        if not val:
            raise ValueError(
                "sj_strand_tag must not be empty; use 'none' to read no splice-junction strand tag."
            )
        if not all(isinstance(t, str) for t in val):
            raise TypeError(f"sj_strand_tag entries must be strings; got {val!r}")
        if any(not t for t in val):
            raise ValueError(
                "sj_strand_tag must not contain empty entries; use 'none' to read no splice-junction strand tag."
            )
        return val[0] if len(val) == 1 else tuple(val)
    if transform == "path_or_none":
        if val is None or val == "":
            return None
        if not isinstance(val, (str, os.PathLike)):
            raise TypeError(f"a path must be a string; got {val!r}")
        return Path(val)
    if transform == "gib_to_bytes":
        if type(val) not in (int, float) or (isinstance(val, float) and not math.isfinite(val)):
            raise TypeError(f"a size in GiB must be a finite number; got {val!r}")
        if abs(val) >= (sys.maxsize + 1) // 1024**3:
            raise ValueError("a scan buffer size must fit in the platform's byte count")
        size = int(val * 1024**3)  # GiB → bytes
        if val < 0 or (val > 0 and size == 0):
            # 0 is a setting of its own (no spilling); a size that rounds to it would switch spilling off unrequested
            raise ValueError(
                f"a size in GiB must be 0 (no spilling) or at least one byte; got {val!r}"
            )
        return size
    raise ValueError(f"Unknown transform: {transform!r}")


def build_quant_defaults() -> dict:
    """Every tunable option's default, read off ``PipelineConfig()`` through ``PARAM_SPECS``, so the config
    dataclasses are the one source of every default; a fanned-out option takes its first field's."""
    from .config import PipelineConfig

    cfg = PipelineConfig()
    defaults: dict = {}
    for spec in PARAM_SPECS:
        if spec.cli_dest in defaults:
            continue
        val = cfg
        for attr in spec.config_path.split("."):
            val = getattr(val, attr)
        defaults[spec.cli_dest] = _config_to_cli(val, spec.transform)
    return defaults


# ---------------------------------------------------------------------------
# The --config YAML: CLI > YAML > defaults
# ---------------------------------------------------------------------------


def resolve_quant_args(args: argparse.Namespace) -> None:
    """Fill every option in place: an explicit CLI flag wins, then the ``--config`` YAML, then
    :func:`build_quant_defaults`.

    Every overridable argparse default is ``None``, so a non-``None`` value on *args* is one the user gave on the
    command line.
    """
    defaults = build_quant_defaults()
    yaml_config = _read_config_file(args.config, defaults) if args.config else {}
    # Replaying to a new directory must not silently redirect a different sample into
    # the original run's absolute BAM destination, even when it lives outside that run.
    if (
        args.annotated_bam is None
        and yaml_config.get("annotated_bam")
        and args.output_dir
        and yaml_config.get("output_dir")
        and Path(args.output_dir).resolve() != Path(yaml_config["output_dir"]).resolve()
    ):
        raise ValueError(
            "Changing the configured output directory requires an explicit --annotated-bam destination"
        )
    for key, default_val in {**_CONFIG_FILE_KEYS, **defaults}.items():
        if getattr(args, key) is None:
            yaml_val = yaml_config.get(key)
            setattr(args, key, default_val if yaml_val is None else yaml_val)
        if isinstance(default_val, bool) and not isinstance(getattr(args, key), bool):
            raise TypeError(f"{key} must be true or false; got {getattr(args, key)!r}")

    # Embed the declaration itself in config.yaml and summary.json, so that
    # replay cannot silently pick up a changed control list.
    from .config import RNAOnlyManifest

    declaration = args.rna_only_manifest
    if isinstance(declaration, RNAOnlyManifest):
        return
    args.rna_only_input = None
    if isinstance(declaration, str):
        args.rna_only_input = Path(declaration)
        args.rna_only_manifest = RNAOnlyManifest.load(args.rna_only_input)
    elif declaration is not None:
        args.rna_only_manifest = RNAOnlyManifest.from_dict(declaration)


def build_index_defaults() -> dict:
    """Every ``rigel index`` option's default: the paths none, the switches off, the settings
    :class:`~rigel.config.IndexConfig`'s, so the config dataclass is the one source of every default."""
    from .config import IndexConfig

    cfg = IndexConfig()
    return {
        "fasta": None,
        "gtf": None,
        "output_dir": None,
        "alignable_zarr": None,
        "ref_groups": None,
        "no_mappability": False,
        "no_tsv": not cfg.write_tsv,
        "feather_compression": cfg.feather_compression,
        "gtf_parse_mode": cfg.gtf_parse_mode,
        "collapse_duplicate_transcripts": cfg.collapse_duplicate_transcripts,
        "end_tolerance": cfg.end_tolerance,
        "allow_missing_rrna": cfg.allow_missing_rrna,
    }


def resolve_index_args(args: argparse.Namespace) -> None:
    """Fill every ``rigel index`` option in place: an explicit CLI flag wins, then the ``--config`` YAML (its
    ``index:`` block or its top level), then :func:`build_index_defaults`."""
    defaults = build_index_defaults()
    yaml_config = _read_config_file(args.config, defaults, block="index") if args.config else {}
    for key, default_val in defaults.items():
        if getattr(args, key) is None:
            yaml_val = yaml_config.get(key)
            setattr(args, key, default_val if yaml_val is None else yaml_val)
        if isinstance(default_val, bool) and not isinstance(getattr(args, key), bool):
            raise TypeError(f"{key} must be true or false; got {getattr(args, key)!r}")


def _read_config_file(config_path, defaults: dict, block: str = "quant") -> dict:
    """A ``--config`` YAML's keys and values for one command: hyphens read as underscores, its *block*'s keys
    (``quant:`` or ``index:``) under the top-level ones, the other command's block left alone, and a key that is
    neither an option nor, for ``quant``, one of ``_CONFIG_FILE_KEYS`` refused."""
    import yaml

    class ConfigLoader(yaml.SafeLoader):
        def construct_mapping(self, node, deep=False):
            seen = set()
            for key, _ in node.value:
                if isinstance(key, yaml.ScalarNode) and key.tag != "tag:yaml.org,2002:merge":
                    name = key.value.replace("-", "_")
                    if name in seen:
                        raise ValueError(
                            f"{config_path}: duplicate key {name!r} on line {key.start_mark.line + 1}"
                        )
                    seen.add(name)
            return super().construct_mapping(node, deep=deep)

    with open(config_path) as fh:
        text = fh.read()
    try:
        raw = yaml.load(text, Loader=ConfigLoader)
        if raw is None:
            raw = {}
    except yaml.YAMLError as exc:
        raise ValueError(f"{config_path} is not valid YAML: {exc}") from exc
    if not isinstance(raw, dict):
        raise ValueError(
            f"{config_path} must hold a mapping of keys to values, not a {type(raw).__name__}"
        )
    raw_normalized = {str(k).replace("-", "_"): v for k, v in raw.items()}
    own = raw_normalized.pop(block, None)
    raw_normalized.pop("index" if block == "quant" else "quant", None)
    yaml_config: dict = {}
    if own is not None:
        if not isinstance(own, dict):
            raise ValueError(f"{block} config block must be a mapping.")
        yaml_config.update({str(k).replace("-", "_"): v for k, v in own.items()})
    yaml_config.update(raw_normalized)
    valid_keys = set(defaults) | (set(_CONFIG_FILE_KEYS) if block == "quant" else set())
    unknown = set(yaml_config) - valid_keys
    if unknown:
        raise ValueError(_unknown_config_keys(config_path, text, unknown, valid_keys))
    return yaml_config


def _unknown_config_keys(config_path, text: str, unknown: set, valid_keys: set) -> str:
    """The refusal of a ``--config`` file's unknown keys: those keys, the ones this version knows, and, for a
    ``config.yaml`` another rigel wrote (whose removed keys are the usual cause), the version that wrote it."""
    import re

    from . import __version__

    message = (
        f"unknown config key(s) in {config_path}: {sorted(unknown)}. "
        f"rigel {__version__} knows: {', '.join(sorted(valid_keys))}."
    )
    written = re.search(r"^# Generated by (\S+) on ", text, flags=re.MULTILINE)
    if written is not None and written.group(1) != __version__:
        message += (
            f" The file was written by rigel {written.group(1)}, and a config.yaml reruns an analysis exactly"
            " only on the version that wrote it: rerun with that version, or delete the keys this one does not know."
        )
    return message


# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    """Construct the top-level argument parser with all subcommands."""
    parser = argparse.ArgumentParser(
        prog="rigel",
        description="rigel: Bayesian RNA-seq fragment abundance estimation",
    )
    parser.add_argument("--version", action="version", version=get_version())
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Enable verbose (DEBUG-level) logging"
    )
    subparsers = parser.add_subparsers(dest="command", required=True)
    _add_index_parser(subparsers)
    _add_rrna_parser(subparsers)
    _add_quant_parser(subparsers)
    _add_sim_parser(subparsers)
    _add_export_parser(subparsers)
    _add_report_parser(subparsers)
    return parser


def _add_index_parser(subparsers) -> None:
    """``rigel index``'s options. Every overridable default is ``None``, so ``resolve_index_args`` can distinguish a flag
    the user gave from one the YAML or :class:`~rigel.config.IndexConfig` supplies; every default a help string names is
    read from the config, never restated here."""
    from .config import FeatherCompression, GtfParseMode, IndexConfig

    idx = subparsers.add_parser("index", help="Build reference index from FASTA + GTF")
    idx.add_argument(
        "--fasta", help="Genome FASTA file; its .fai index is written beside it if there is none"
    )
    idx.add_argument("--gtf", help="Gene annotation GTF file (GENCODE recommended)")
    idx.add_argument("-o", "--output-dir", help="Output directory for index files")
    idx.add_argument(
        "--ref-groups",
        default=None,
        help=(
            "Optional 2-column TSV (ref<TAB>group) assigning every FASTA reference to a calibration "
            "opportunity group (e.g. human vs mouse in a xenograft or host vs virus). Each group "
            "calibrates its own gDNA background, landscape and capture response independently."
        ),
    )
    idx.add_argument(
        "--config",
        help=(
            "YAML configuration file: the same keys as these options, with underscores, at the top level or in an "
            "'index:' block (a 'quant:' block is left to 'rigel quant', so one file can hold both). CLI flags "
            "override it."
        ),
    )
    idx.add_argument(
        "--feather-compression",
        choices=list(get_args(FeatherCompression)),
        help=f"Compression for Feather files (default: {IndexConfig.feather_compression})",
    )
    idx.add_argument(
        "--no-tsv",
        action="store_true",
        default=None,
        help="Skip writing human-readable TSV mirror files",
    )
    idx.add_argument(
        "--tsv",
        dest="no_tsv",
        action="store_false",
        default=None,
        help="Write human-readable TSV mirror files (overrides no_tsv: true in --config)",
    )
    idx.add_argument(
        "--gtf-parse-mode",
        choices=list(get_args(GtfParseMode)),
        help=(
            "GTF parse mode. 'strict' fails on a malformed record. 'warn-skip' warns and skips "
            "recoverable optional attributes, malformed records or genes spanning both strands "
            f"(default: {IndexConfig.gtf_parse_mode})"
        ),
    )
    idx.add_argument(
        "--collapse-duplicate-transcripts",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "Collapse transcripts sharing identical exon coordinates (same ref, "
            "strand, and every exon start/end) instead of failing. Keeps the "
            "lexicographically-smallest transcript ID per group and drops the rest. "
            "Such transcripts are mathematically unidentifiable in quantification, "
            "so collapsing is loss-free. Default: fail with a report of the "
            "offending groups. Useful for GENCODE, which contains a handful of "
            "byte-identical transcript annotations."
        ),
    )
    idx.add_argument(
        "--end-tolerance",
        type=int,
        help=(
            "Multi-exon transcripts whose start and end sites each lie within this many bp of another's share one "
            "synthetic span, the nascent RNA they model, transitively; a single-exon transcript within it of a span "
            f"is that span, being its own nascent RNA (default: {IndexConfig.end_tolerance})"
        ),
    )
    idx.add_argument(
        "--allow-missing-rrna",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "Build even if the annotation lacks a gene for 18S, 5.8S or 28S at a copy of the ribosomal repeat in the "
            "genome. That RNA is then counted as gDNA and as nascent RNA, so use this only for libraries without "
            "ribosomal RNA. 'rigel rrna' adds the genes. Default: refuse, naming the places."
        ),
    )
    idx.add_argument(
        "--alignable-zarr",
        help=(
            "Alignable output directory containing mappability.zarr, or a packaged .zarr.zip "
            "store built for the same genome and aligner. "
            "The index takes from it how often a read pair from each region is placed "
            "back where it came from, at each read length the store measured. "
            "Required unless --no-mappability is set explicitly."
        ),
    )
    idx.add_argument(
        "--no-mappability",
        action="store_true",
        default=None,
        help=(
            "Explicitly opt out of the alignable store: every read pair outside the "
            "FASTA's gaps, its runs of 100 N or more, is then taken to be placed. Use this "
            "for synthetic genomes or any setting where running "
            "'alignable' is unnecessary. Mutually exclusive with --alignable-zarr."
        ),
    )
    idx.add_argument(
        "--mappability",
        dest="no_mappability",
        action="store_false",
        default=None,
        help="Require --alignable-zarr (overrides no_mappability: true in --config)",
    )
    idx.set_defaults(func=index_command)


def _add_rrna_parser(subparsers) -> None:
    rrna = subparsers.add_parser(
        "rrna",
        help="Add the ribosomal RNA genes an annotation lacks",
        description=(
            "Find every copy of the ribosomal RNA repeat in a genome, and write the annotation with the genes it lacks "
            "there: one for the whole unit with its spacers, one each for 18S, 5.8S and 28S, and one for the opposite "
            "strand, on which the probes of kits that deplete ribosomal RNA lie. The genes it already has stay as they "
            "are. Nothing is downloaded. The new annotation is ready for 'rigel index'."
        ),
    )
    rrna.add_argument(
        "--fasta",
        required=True,
        help="Genome FASTA file, plain or packed with bgzip (not with gzip)",
    )
    rrna.add_argument(
        "--gtf",
        required=True,
        help="Gene annotation GTF file of this genome, plain or gzipped; it must name the sequences as the genome does",
    )
    rrna.add_argument(
        "-o", "--output", required=True, help="The annotation to write (gzipped if it ends in .gz)"
    )
    rrna.add_argument(
        "--units",
        help=(
            "FASTA of the species' own ribosomal unit, for a species other than human and mouse, whose units Rigel "
            "carries: the sense strand, from the start of the precursor (45S, 35S) to its end. The header gives the "
            "positions of the RNAs, counted from 1: '>name 18S=3658-5526 5.8S=6597-6753 28S=7921-12971' (25S and 26S "
            "are read as 28S). Without it the copies are found all the same, but not their ends. In other vertebrates "
            "the spacers at both ends get no gene. In insects, worms, fungi and plants one gene runs from the 18S to the "
            "28S, up to 330 bases short of either end, the 28S's own gene holds a third of it, and 5.8S has none of its "
            "own"
        ),
    )
    rrna.add_argument(
        "--sense-only",
        action="store_true",
        help=(
            "Leave out the gene on the strand opposite each copy. Ribosomal RNA is not transcribed from there. The gene "
            "holds the leftover probe of kits that deplete ribosomal RNA with antisense probes, which in total RNA can "
            "outnumber the ribosomal RNA itself. A library not depleted in this way has none"
        ),
    )
    rrna.set_defaults(func=rrna_command)


def _add_quant_parser(subparsers) -> None:
    """``rigel quant``'s options, by group. Every overridable default is ``None``, so ``resolve_quant_args`` can
    distinguish a flag the user gave from one the YAML or the config supplies; every default a help string names is read
    from the config, never restated here."""
    quant = subparsers.add_parser(
        "quant",
        help="Single-pass BAM scan and Bayesian transcript abundance estimation",
    )
    defaults = build_quant_defaults()
    _add_quant_io_options(quant.add_argument_group("input / output"))
    _add_quant_alignment_options(quant.add_argument_group("alignment options"), defaults)
    _add_quant_model_options(quant.add_argument_group("model parameters"), defaults)
    _add_quant_performance_options(quant.add_argument_group("performance"), defaults)
    _add_quant_advanced_options(quant.add_argument_group("advanced options"), defaults)
    quant.set_defaults(func=quant_command)


def _yes_no(flag: bool) -> str:
    return "yes" if flag else "no"


def _add_quant_io_options(grp) -> None:
    grp.add_argument(
        "--bam",
        dest="bam_file",
        help="Name-sorted or collated paired-end BAM file. STAR, HISAT2 and minimap2 "
        "are supported. A read pair's multiplicity is its usable alignments; "
        "the NH tag is read only to find a truncated output.",
    )
    grp.add_argument(
        "--index",
        dest="index_dir",
        help="Directory containing rigel index files (from 'rigel index').",
    )
    grp.add_argument("-o", "--output-dir", help="Output directory for quantification results.")
    grp.add_argument(
        "--config",
        help="YAML configuration file. Accepts the same keys as CLI "
        "options (with underscores). CLI flags override config file "
        "values. A config.yaml is written to the output directory "
        "after each run for easy reproducibility.",
    )
    grp.add_argument(
        "--sequence-reference",
        metavar="FASTA",
        help="Use the original genome FASTA to report repeated spliced sequences and "
        "gene count ranges across identical copies. Leaves fitted counts unchanged.",
    )
    grp.add_argument(
        "--annotated-bam",
        help="Write an annotated BAM with per-fragment assignment tags "
        "(ZT, ZG, ZR, ZI, ZJ, ZF, ZW, ZC, ZH, ZN, ZS, ZL) to this path. "
        "Requires a second pass over the BAM.",
    )
    grp.add_argument(
        "--tsv",
        action=argparse.BooleanOptionalAction,
        help=f"Also write TSV (.tsv) mirrors of quant tables (default: {_yes_no(_CONFIG_FILE_KEYS['tsv'])}).",
    )


def _add_quant_alignment_options(grp, qd: dict) -> None:
    grp.add_argument(
        "--include-multimap",
        action=argparse.BooleanOptionalAction,
        help="Include read pairs with more than one usable alignment "
        f"(default: {_yes_no(qd['include_multimap'])}). Off, each is excluded, counted in summary.json and "
        "written to the annotated BAM as dropped.",
    )
    grp.add_argument(
        "--keep-duplicates",
        action=argparse.BooleanOptionalAction,
        help=f"Keep reads marked as PCR/optical duplicates (default: {_yes_no(qd['keep_duplicates'])}).",
    )
    grp.add_argument(
        "--sj-strand-tag",
        nargs="+",
        help=f"BAM tag(s) for splice-junction strand (default: {' '.join(qd['sj_strand_tag'])}). "
        "'auto' reads XS and minimap2's ts on every spliced record; an alignment on which the two disagree is "
        "dropped. Only auto uses unanimous annotation for untagged fragments. "
        "Name 'XS' (HISAT2, or STAR with --outSAMstrandField intronMotif) or "
        "'ts' (minimap2) to read only that tag, or list two to check in order (e.g. XS ts); 'none' reads no tag. "
        "Keep auto for minimap2, which leaves many spliced records without ts.",
    )


def _add_quant_model_options(grp, qd: dict) -> None:
    from .config import AssignmentMode, EMMode

    grp.add_argument(
        "--seed",
        type=int,
        help=f"Seed of the sampled assignment's draw (default: {qd['seed']}); another seed is another draw from "
        "the same posterior.",
    )
    grp.add_argument(
        "--rna-only-manifest",
        metavar="JSON",
        help="Experimental. Exclude DNA at isolated external RNA controls after calibration. "
        "Supply a JSON object with the index's fasta_sha256 and a list named contigs. "
        "Only use for controls known to contain no DNA.",
    )
    grp.add_argument(
        "--em-iterations",
        type=int,
        help=f"EM budget, at least 1 (default: {qd['em_iterations']}). The EM runs up to max(1, N // 3) accelerated "
        "(SQUAREM) iterations of two or three EM steps each, more where a proposal is shortened, and stops when it "
        "converges.",
    )
    grp.add_argument(
        "--em-mode",
        choices=list(get_args(EMMode)),
        help=f"EM algorithm variant (default: {qd['em_mode']}). "
        "'vbem' uses Variational Bayes EM with digamma-based soft "
        "updates. 'map' uses MAP-EM: each step adds the calibration's gDNA and RNA "
        "pseudocounts to the components' fragment counts and normalises.",
    )
    grp.add_argument(
        "--assignment-mode",
        choices=list(get_args(AssignmentMode)),
        help=f"Post-EM fragment assignment (default: {qd['assignment_mode']}). 'sample' gives every fragment to one "
        "transcript: each transcript's fractional count is rounded within its locus, then each fragment "
        "is drawn from its own posterior toward the transcripts still short of their count. "
        "'fractional' keeps each fragment's posterior weights.",
    )


def _add_quant_performance_options(grp, qd: dict) -> None:
    from .config import CONSTANTS

    grp.add_argument(
        "--threads",
        type=int,
        help=f"Total thread budget for Rigel (default: {qd['threads']} = all available "
        "cores). During BAM scan, this budget is split between scan "
        "workers and --scan-bgzf-threads; the calibration solve and the locus EM use the same budget "
        "because the stages run serially.",
    )
    grp.add_argument(
        "--scan-bgzf-threads",
        type=int,
        help="BGZF decompression threads reserved from --threads during "
        "BAM scan (default: derived from the budget, one per "
        f"{CONSTANTS.resources.scan_workers_per_bgzf_thread} threads). "
        "Set to 0 to disable htslib threaded decompression.",
    )
    grp.add_argument(
        "--scan-buffer-size",
        type=float,
        help=f"Memory in GiB for buffered fragments (default {qd['scan_buffer_size']:g}). "
        "Incoming chunks that exceed the remaining space spill to disk. "
        "Use 0 to keep all chunks in memory. The scan workers and writer can hold additional chunks.",
    )
    grp.add_argument(
        "--tmpdir",
        help="Directory for temporary buffer spill files when memory "
        "limits are exceeded (default: system temp directory).",
    )
    grp.add_argument(
        "--scan-fragments-per-chunk",
        type=int,
        help="Buffered fragments per scan chunk before the native scanner "
        f"hands data to the Python fragment buffer (default: {qd['scan_fragments_per_chunk']}).",
    )
    grp.add_argument(
        "--scan-read-name-batch-size",
        type=int,
        help="Advanced: read-name groups per native scanner input queue "
        f"item (default: {qd['scan_read_name_batch_size']}). Lower values are useful for queue-boundary "
        "debugging; larger values may reduce queue overhead at the cost "
        "of slightly more in-flight memory.",
    )


def _add_quant_advanced_options(grp, qd: dict) -> None:
    grp.add_argument(
        "--em-convergence-delta",
        type=float,
        help=f"Convergence threshold for EM parameter updates (default: {qd['em_convergence_delta']:g}).",
    )
    grp.add_argument(
        "--calib-refit-iters",
        type=int,
        help=f"Calibration prior-bootstrap iterations (default {qd['calib_refit_iters']}). Each one re-fits the population gDNA "
        "landscape on the current solve, resets the belief, and re-solves. Their number is how far the landscape is "
        "smoothed: the genes hardly change with it, but the gDNA of a library that holds little does. Each costs one "
        "extra full sweep. 0 = the prior-free pass-0 alone, which fits no gDNA landscape and so applies no capture "
        "correction. Advanced calibration knob.",
    )
    grp.add_argument(
        "--sweep-block-slots",
        type=int,
        help="Calibration working set: the chain is solved one locus block at a time, the pieces between "
        f"intergenic regions merged up to this many slots per block (default {qd['sweep_block_slots']}; the whole "
        "chain as one block is set only from Python, CalibrationConfig(sweep_block_slots=None)). "
        "Performance only — the result is the same for every value; it sizes the solver's per-thread "
        "arena, so smaller blocks use less memory per sweep, down to the longest piece, which is never split. "
        "Advanced calibration knob.",
    )
    grp.add_argument(
        "--intron-departure-prior",
        type=float,
        help="The intron abundance model's departure prior, strictly between 0 and 1 "
        f"(default {qd['intron_departure_prior']:g}): the probability that an intron's gDNA is not at the intergenic "
        "background (a probe's reach, a copy-number change, unannotated transcription). It caps the weight of the "
        "background against an intron's own strand evidence. An unstranded library takes this value as it is, and the "
        "results are flat across a wide range around the default. A stranded library measures its introns' own value "
        "from their strands and takes this one only as the centre of its prior, so its introns hardly depend on it. The "
        "capture reader takes it for the chance that an intron or an intergenic region is captured, and that one end of "
        "an exon is raised for a reason of its own, so it moves the chance of capture. Without usable strands a raised "
        "value can suppress the unstranded-capture warning and lets exons hold less gDNA. Advanced calibration knob.",
    )
    grp.add_argument(
        "--overhang-alpha",
        type=float,
        help=f"Per-base overhang penalty alpha in [0,1] (default: {qd['overhang_alpha']:g}), for bases past a "
        "transcript's ends, past the exon across a junction, or in an intron a read spans or lies inside. 0 = hard "
        "gate, 1 = no penalty. A read running into an intron from an exon is priced by the library's own mismatch "
        "rate instead, as far as the exon across reaches. With no rate (no unique unspliced read carries NM, or NM "
        "per base is at or past 3/4), each base the exon across does not share pays this penalty.",
    )
    grp.add_argument(
        "--pruning-min-posterior",
        type=float,
        help="Drop a candidate whose likelihood is below this fraction of the best candidate's at the same "
        "alignment, in [0,1). A multimapper's alignments are pruned each on its own "
        f"(default: {qd['pruning_min_posterior']:g}). A limit on time and memory: lower values keep more "
        "candidates, and 0 keeps all but those of practically zero likelihood.",
    )
    grp.add_argument(
        "--emit-locus-stats",
        action=argparse.BooleanOptionalAction,
        help="Write per-locus EM convergence profiling data to "
        f"locus_stats.feather in the output directory (default: {_yes_no(qd['emit_locus_stats'])}). Includes "
        "iteration counts, timing, and equivalence class statistics "
        "for every locus. Useful for debugging convergence.",
    )


def _add_sim_parser(subparsers) -> None:
    from .config import CONSTANTS

    defaults = CONSTANTS.simulator
    sim = subparsers.add_parser("sim", help="Generate synthetic test scenarios")
    sim.add_argument(
        "--config", required=True, help="YAML configuration file defining the scenario"
    )
    sim.add_argument(
        "-o", "--output-dir", required=True, help="Output directory for scenario artifacts"
    )
    sim.add_argument(
        "--genome-length",
        type=int,
        default=defaults.scenario_genome_length,
        help=f"Genome length in bases (default: {defaults.scenario_genome_length}, overridden by YAML)",
    )
    sim.add_argument(
        "--seed",
        type=int,
        default=defaults.seed,
        help=f"Random seed (default: {defaults.seed}, overridden by YAML)",
    )
    sim.add_argument(
        "--num-reads",
        type=int,
        default=defaults.scenario_fragments,
        help=f"Number of fragments to simulate (default: {defaults.scenario_fragments}, overridden by YAML)",
    )
    sim.set_defaults(func=sim_command)


def _add_export_parser(subparsers) -> None:
    export = subparsers.add_parser("export", help="Convert feather output files to TSV or Parquet")
    export.add_argument(
        "output_dir", help="Directory containing .feather output files from rigel quant"
    )
    export.add_argument(
        "-f",
        "--format",
        default="tsv",
        choices=["tsv", "parquet"],
        help="Output format (default: tsv)",
    )
    export.add_argument(
        "-o",
        "--output",
        default=None,
        help="Destination directory for exported files (default: write inside output_dir)",
    )
    export.set_defaults(func=export_command)


def _add_report_parser(subparsers) -> None:
    report = subparsers.add_parser(
        "report",
        help="Build a self-contained HTML QC report from a rigel quant output directory",
    )
    report.add_argument("output_dir", help="A rigel quant --output-dir (must contain summary.json)")
    report.add_argument(
        "-o", "--output", help="Output HTML path (default: <output_dir>/report.html)"
    )
    report.add_argument("--title", help="Report title (default: 'Rigel QC · <sample>')")
    report.set_defaults(func=report_command)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def main() -> None:
    """CLI entry point registered as ``rigel`` in pyproject.toml."""
    args = build_parser().parse_args()
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
    )
    sys.exit(args.func(args))


if __name__ == "__main__":
    main()
