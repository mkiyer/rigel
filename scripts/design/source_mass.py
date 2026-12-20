"""Audit Rigel's assignments by input library in an E5 RNA/WGS mixture.

Run once per process. The hooks in paired_score are temporarily process-wide.
The source tags identify input libraries. An RNA-library fragment can originate
from nascent RNA or endogenous DNA. No accuracy scores are defined here.
"""

from __future__ import annotations

import argparse
import json
import math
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


def target_counts(
    run: ps.Run,
    pairs: ps.ReadPairs,
    frame: pd.DataFrame,
    em: np.ndarray,
    direct: np.ndarray,
    total: np.ndarray,
) -> np.ndarray:
    """Reconcile the native split with each target and the independent read-pair ledger."""
    from rigel.annotate import AF_ANNOTATED, AF_NASCENT

    nt = len(run.is_synthetic)
    if em.shape != (nt, len(SOURCES)) or not np.isfinite(em).all() or (em < 0).any():
        raise ValueError("Invalid split EM mass")
    # Only deterministic assignments can bypass EM and still have a transcript.
    # An EM unit's winning transcript alone never supplies its fractional counts.
    source = pairs.kind[pairs.eligible]
    in_em = np.zeros(source.size, dtype=bool)
    in_em[run.em_fid] = True
    routed = ~in_em[run.t_fid] & np.isin(run.t_flags, (AF_ANNOTATED, AF_NASCENT))
    routed_counts = np.zeros_like(em)
    np.add.at(routed_counts, (run.t_tid[routed], source[run.t_fid[routed]]), 1)
    if not np.array_equal(routed_counts.sum(axis=1), direct):
        raise ValueError("Split counts disagree with the direct assignments")
    counts = routed_counts + em
    # Compensated EM sums are grouped by source here and by splice/strand
    # column in the estimator. Allow 16 binary64 spacings at the target total.
    if total.shape != (nt,) or not np.isfinite(total).all() or (total < 0).any():
        raise ValueError("Invalid target total")
    if np.any(np.abs(counts.sum(axis=1) - total) > 16 * np.spacing(total)):
        raise ValueError("Split counts disagree with the frozen target totals")

    # In the read ledger each class sums up to one term per candidate.
    # Sum both sides accurately across independent rows.
    height = int(run.em_ncand.max(initial=0)) + 16
    for i, name in enumerate(SOURCES):
        reads = pairs.kind == i
        for mask, pool in [(run.is_synthetic, "nascent"), (~run.is_synthetic, "annotated")]:
            a = math.fsum(counts[mask, i])
            b = math.fsum(frame.loc[reads, pool])
            if not abs(a - b) <= ps.two_order_bound(height, a, b):
                raise ValueError(f"{pool} counts disagree for source {name}")
    return counts


def replay(
    quant: Path, work: Path, by_target: bool = False
) -> tuple[pd.DataFrame, dict, pd.DataFrame | None]:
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
    original = None
    options = {}
    if by_target:
        original = ps.read_pairs(
            ps._bam_records(bam), cfg.scan.skip_duplicates, kind_of=source_code
        )
        options["group_by_fragment"] = original.kind[original.eligible].astype(np.uint8)
    result, units, masses, table = ps.capture_run(bam, index, cfg, annotated, **options)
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
    if original is not None:
        for attr in ("key", "eligible", "kind"):
            if not np.array_equal(getattr(original, attr), getattr(pairs, attr)):
                raise ValueError(f"Input and annotated pair order disagree on {attr}")
        del original, options
    run = ps.captured_run(index, result, units, masses, table, pools)
    frame, report = assignments(run, pairs)
    report["inputs"] = provenance
    targets = None
    if by_target:
        mass = np.zeros((index.num_transcripts, 2)) if units is None else units["group_mass"]
        counts = target_counts(
            run, pairs, frame, mass, est.unambig_counts.sum(axis=1), est.t_counts.sum(axis=1)
        )
        targets = pd.DataFrame(
            {
                "target_id": index.t_df["t_id"].to_numpy(),
                "is_synthetic": run.is_synthetic,
                **{name: counts[:, i] for i, name in enumerate(SOURCES)},
            }
        )
    return frame, report, targets


def audit(quant: Path, out: Path, scratch: Path, *, by_target: bool = False) -> None:
    """Publish a new measurement, writing the digest-bearing completion marker last."""
    if out.exists():
        raise FileExistsError(out)
    with outputs.shared_lock(quant), tempfile.TemporaryDirectory(dir=scratch) as work:
        frame, report, targets = replay(quant, Path(work), by_target)
    out.mkdir(parents=True)
    path = out / "assignment.feather"
    frame.to_feather(path, compression=outputs.TABLE_COMPRESSION)
    report["assignment_sha256"] = ps._sha256(path)
    if targets is not None:
        path = out / "targets.feather"
        targets.to_feather(path, compression=outputs.TABLE_COMPRESSION)
        report["targets_sha256"] = ps._sha256(path)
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
    parser.add_argument(
        "--by-target",
        action="store_true",
        help="Split annotated transcript and nascent span counts by input library (extra BAM pass)",
    )
    args = parser.parse_args()
    audit(args.quant, args.output, args.scratch, by_target=args.by_target)


if __name__ == "__main__":
    main()
