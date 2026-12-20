"""Audit Rigel's assignments by input library in an E5 RNA/WGS mixture.

Run once per process. The hooks in paired_score are temporarily process-wide.
The source tags identify input libraries. An RNA-library fragment can originate
from nascent RNA or endogenous DNA. No accuracy scores are defined here.
"""

from __future__ import annotations

import argparse
import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

import paired_score as ps
from rigel import cli, outputs
from rigel._locking import directory_lock
from rigel.index import TranscriptIndex

SOURCES = ("dna", "rna")


def source_code(name: str) -> int:
    """The BAM query name lacks the FASTQ header's leading @."""
    tag, _, suffix = name.partition(":")
    if tag not in SOURCES or not suffix:
        raise ValueError("Expected a nonempty rna: or dna: query name")
    return SOURCES.index(tag)


def assignments(run: ps.Run, pairs: ps.ReadPairs) -> tuple[pd.DataFrame, dict]:
    """One row per read pair in BAM order, including unplaced and excluded pairs."""
    if not np.isin(pairs.kind, range(len(SOURCES))).all():
        raise ValueError("Unknown library label")
    arrays, report = ps.mass_record(run, pairs)
    if not report["accepted"]:
        raise ValueError(f"Assignment checks failed: {report['checks']}")
    # The locus is known for EM units only. A fast-path or deterministic
    # assignment gets -1 even when it carries assigned mass.
    locus = np.full(len(pairs.key), -1, np.int64)
    locus[np.flatnonzero(pairs.eligible)[run.em_fid]] = run.em_lid
    frame = pd.DataFrame(
        {
            "key": pairs.key,
            "source": np.take(SOURCES, pairs.kind),
            "status": arrays["status"],
            "locus_id": locus,
            "zf": pairs.zf,
            **{name: arrays["mass"][:, i] for i, name in enumerate(ps.EM_CLASSES)},
        }
    )
    report["sources"] = {
        name: int(np.count_nonzero(pairs.kind == i)) for i, name in enumerate(SOURCES)
    }
    report["statuses"] = list(ps.STATUSES)
    return frame, report


def check_table(quant: Path, name: str, current: pd.DataFrame) -> None:
    """A measurement is admissible only if the rerun reproduces the frozen output."""
    path = outputs.table_path(quant, name)
    frozen = pd.read_feather(path)
    pd.testing.assert_frame_equal(
        frozen, current, check_dtype=False, check_categorical=False, check_exact=True, obj=name
    )


def replay(quant: Path, work: Path) -> tuple[pd.DataFrame, dict]:
    """Replay the saved command with all temporary writes directed to work."""
    config = quant / outputs.CONFIG
    summary = json.loads((quant / outputs.SUMMARY).read_text())
    digest = outputs.config_digest(config)
    if digest != summary.get("config_sha256"):
        raise ValueError("Configuration does not match the finished run")
    annotated = work / "annotated.bam"
    args = cli.build_parser().parse_args(
        [
            "quant",
            "--config",
            str(config),
            "--tmpdir",
            str(work),
            "-o",
            str(work / "run"),
            "--annotated-bam",
            str(annotated),
        ]
    )
    cli.resolve_quant_args(args)
    if isinstance(args.sj_strand_tag, str):
        args.sj_strand_tag = [args.sj_strand_tag]
    cfg = cli.build_pipeline_config(args)
    if cfg.em.assignment_mode != "fractional":
        raise ValueError("A posterior mass audit requires fractional assignment")
    bam, index_dir = Path(args.bam_file), Path(args.index_dir)
    revision = bam.stat()
    provenance = {
        "bam_sha256": ps._sha256(bam),
        "build_sha256": ps._build_sha256(),
        "config_sha256": digest,
        "summary_sha256": ps._sha256(quant / outputs.SUMMARY),
    }
    # Read the manifest and the tables from the same generation of the index.
    with directory_lock(index_dir, exclusive=False, kind="index"):
        index = TranscriptIndex.load(index_dir)
        provenance["index_manifest_sha256"] = ps._sha256(index_dir / "manifest.json")
    result, units, masses, table = ps.capture_run(bam, index, cfg, annotated)
    if not ps._same_bam(bam, revision, provenance["bam_sha256"]):
        raise ValueError("Input BAM changed during the replay")
    est = result.estimator
    tx = est.get_counts_df(index)
    check_table(quant, "quant", tx)
    check_table(quant, "nascent_quant", est.get_nascent_quant_df(index))
    check_table(quant, "gene_quant", est.get_gene_counts_df(index))
    check_table(quant, "loci", est.get_loci_df(index))
    pools = {
        "annotated": float(tx["count"].sum()),
        "nascent": float(est.synthetic_count),
        "gdna": float(est.gdna_em_count),
        "intergenic": float(result.stats.n_intergenic) + float(est.gdna_intergenic_em_count),
    }
    pairs = ps.read_pairs(ps._bam_records(annotated), cfg.scan.skip_duplicates, kind_of=source_code)
    run = ps.captured_run(index, result, units, masses, table, pools)
    frame, report = assignments(run, pairs)
    report["inputs"] = provenance
    return frame, report


def audit(quant: Path, out: Path, scratch: Path) -> None:
    """Publish a new measurement, writing the digest-bearing completion marker last."""
    if out.exists():
        raise FileExistsError(out)
    with outputs.shared_lock(quant), tempfile.TemporaryDirectory(dir=scratch) as work:
        frame, report = replay(quant, Path(work))
    out.mkdir(parents=True)
    path = out / "assignment.feather"
    frame.to_feather(path, compression=outputs.TABLE_COMPRESSION)
    report["assignment_sha256"] = ps._sha256(path)
    (out / "closure.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(frame.groupby("source")[list(ps.EM_CLASSES)].sum().to_string())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--quant", type=Path, required=True, help="Frozen Rigel output with a replayable config"
    )
    parser.add_argument(
        "--output", type=Path, required=True, help="A new directory for the measurement"
    )
    parser.add_argument(
        "--scratch", type=Path, required=True, help="Existing directory for temporary files"
    )
    args = parser.parse_args()
    audit(args.quant, args.output, args.scratch)


if __name__ == "__main__":
    main()
