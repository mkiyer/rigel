#!/usr/bin/env python
"""The simulation and benchmarking workflow, one command per stage.

    panel.py status    what exists and what is missing; run this first
    panel.py build     reference + index + capture probes
    panel.py simulate  the conditions
    panel.py cache     the scan cache and the oracle cache
    panel.py align     optional: every condition's reads aligned by STAR or rustar, the ladder's STAR rung
    panel.py score     run rigel end to end, score against per-fragment truth (`--bam NAME`: an aligned input)
    panel.py report    the tables

This script adds no measurement code. Every stage shells out to the instrument that owns it (`simulate_reads.py`,
`build_scan_cache.py`, `calibration_oracle.py --build`, `quant_accuracy.py`), so a baseline and a ceiling cannot
drift apart; its value is sequencing and prerequisites, and any number it prints an instrument printed first.
`cache` builds both the scan cache and the oracle cache holding origin-split truth. Scoring `base` and
`no_capture` uses simulator count tables directly and needs neither cache.

Every path derives from the config: `genome`, `gtf`, `outdir`, and `index`, the index the simulator reads. A
config without `index:` gets the reference directory's sibling by convention, and `--index` overrides either.
Each stage is expensive and resumable; `status` says where a panel stands and names the next stage.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")

import yaml  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
DESIGN = REPO / "scripts" / "design"
SIM = REPO / "scripts" / "sim"

# the configs name their paths under `$RIGEL_RUNS`: unset, it is the data root every instrument defaults to,
# exported before any config is read so every stage's subprocess reads the same one
sys.path.insert(0, str(DESIGN))
from _shared import ORACLE_BAM, RUNS, panel_conditions  # noqa: E402

os.environ.setdefault("RIGEL_RUNS", str(RUNS))

from _sim_config import expand_config_path  # noqa: E402

#: the three origin partitions the oracle cache holds and the per-strand RNA pair the certifier requires.
ORACLE_PARTS = ("gdna", "annotated", "nascent", "rna_pos", "rna_neg")

#: the STAR options the ladder's STAR rung is aligned with: the recommended settings
STAR_PARAMS = SIM / "configs" / "star_recommended.params.txt"


def star_options(params: Path) -> list[str]:
    """A STAR parameter file as command-line options: each line `option values...` is `--option values...`,
    as STAR's `--parametersFiles` reads it (rustar takes no parameter file); comments and blank lines are none."""
    out = []
    for line in Path(params).read_text().splitlines():
        words = line.split()
        if words and not words[0].startswith("#"):
            out += [f"--{words[0]}", *words[1:]]
    return out


class Panel:
    """Every path this workflow touches, derived from one config file."""

    def __init__(self, config: Path, index: Path | None = None):
        self.config = Path(config).resolve()
        if not self.config.is_file():
            raise SystemExit(f"⛔ no such config: {self.config}")
        cfg = yaml.safe_load(self.config.read_text()) or {}
        for key in ("genome", "gtf", "outdir"):
            if key not in cfg:
                raise SystemExit(
                    f"⛔ {self.config.name} has no `{key}:`. This workflow derives every path from the "
                    f"config; a panel that does not say where it lives cannot be driven by it."
                )
        self.cfg = cfg
        # every path expanded as the simulator expands it (`~`, `$RIGEL_RUNS`)
        self.genome = Path(expand_config_path(cfg["genome"], "genome"))
        self.gtf = Path(expand_config_path(cfg["gtf"], "gtf"))
        self.dir = Path(expand_config_path(cfg["outdir"], "outdir"))
        self.reference = self.gtf.parent
        # the index the simulator reads (`index:`), else the reference's sibling by convention
        self.index = Path(
            index or expand_config_path(cfg.get("index"), "index") or self.reference.parent / "rigel_index"
        )
        # the probe panel the capture arm reads, as the config names it: the ladder's designed
        # `capture_panel.tsv` or a substrate's rendered BED. With no capture arm, the ladder's layout.
        named = [c["probes"] for c in (cfg.get("capture") or {}).get("configs", []) if c.get("probes")]
        self.probes = (
            Path(expand_config_path(named[0], "probes")) if named else self.reference / "capture_panel.tsv"
        )
        self.scan_cache = self.dir / "scan_cache"
        self.oracle_cache = self.dir / "oracle_cache"
        self.arms = Path(os.environ.get("RIGEL_ARMS", self.dir / "arms"))

    @property
    def conditions(self) -> list[str]:
        """The conditions on disk: a simulated condition is one with an oracle BAM."""
        return panel_conditions(self.dir) if self.dir.is_dir() else []


def aligned_inputs(p: Panel) -> dict[str, int]:
    """Each aligned input on disk and the conditions `align` finished it for: a BAM counts with its record
    (`<name>.align.json`), which `align` writes last, once the BAM's templates match the simulator's."""
    found: dict[str, int] = {}
    for c in p.conditions:
        for record in sorted((p.dir / c).glob("*.align.json")):
            name = record.name.removesuffix(".align.json")
            if (p.dir / c / f"{name}.bam").is_file():
                found[name] = found.get(name, 0) + 1
    return found


def arm_file(p: Panel, arm: str, bam: str | None) -> Path:
    """An arm's scored rows: one file for the simulator's alignments, and one per aligned input beside it."""
    return p.arms / (f"qa_{p.dir.name}_{arm}.jsonl" if not bam else f"qa_{p.dir.name}_{arm}__{bam}.jsonl")


def run(cmd: list[str], *, what: str) -> None:
    """One stage. A non-zero exit stops the workflow, so a failed stage never looks like a skipped one and a
    partial panel is never scored as complete."""
    print(f"\n\033[1m── {what}\033[0m\n   $ {' '.join(str(c) for c in cmd)}\n", flush=True)
    rc = subprocess.run([str(c) for c in cmd], cwd=str(REPO)).returncode
    if rc != 0:
        raise SystemExit(f"⛔ {what} FAILED (rc={rc}). Nothing after it has run.")


def need(ok: bool, what: str, fix: str) -> None:
    """A prerequisite, named, with the command that satisfies it."""
    if not ok:
        raise SystemExit(f"⛔ missing: {what}\n   fix: {fix}")


# ── the stages ───────────────────────────────────────────────────────────────────────────────────


def cmd_status(p: Panel, args) -> int:
    conds = p.conditions
    n_scan = len(list(p.scan_cache.glob("*/payload.npz"))) if p.scan_cache.is_dir() else 0
    # an oracle condition is complete only when every part is present; counting directories would call a
    # half-written condition done
    n_oracle = 0
    if p.oracle_cache.is_dir():
        n_oracle = sum(
            all((p.oracle_cache / c / part / "payload.npz").is_file() for part in ORACLE_PARTS)
            for c in conds
        )
    arms = sorted(p.arms.glob("*.jsonl")) if p.arms.is_dir() else []

    def mark(ok):
        return "\033[32m✔\033[0m" if ok else "\033[31m✘\033[0m"

    print(f"\n  PANEL  {p.config.name}   ->  {p.dir}")
    print(f"  {'':<4}{'stage':<12} {'state':<34} path")
    print("  " + "-" * 96)
    rows = [
        ("build", p.genome.is_file() and p.gtf.is_file(), "reference", p.reference),
        ("build", p.index.is_dir(), "index", p.index),
        ("build", p.probes.is_file(), "capture probes", p.probes),
        ("simulate", bool(conds), f"{len(conds)} conditions", p.dir),
        (
            "cache",
            n_scan >= len(conds) and n_scan > 0,
            f"scan cache {n_scan}/{len(conds)}",
            p.scan_cache,
        ),
        (
            "cache",
            n_oracle >= len(conds) and n_oracle > 0,
            f"oracle cache {n_oracle}/{len(conds)}",
            p.oracle_cache,
        ),
        ("score", bool(arms), f"{len(arms)} arm file(s)", p.arms),
    ]
    for stage, ok, what, path in rows:
        print(f"  {mark(ok)}  {stage:<12} {what:<34} {path}")
    # an aligned input is optional, so it is shown and never asked for as the next stage
    for name, n in aligned_inputs(p).items():
        print(f"  {mark(n == len(conds))}  {'align':<12} {f'{name} {n}/{len(conds)}':<34} <condition>/{name}.bam")
    if arms:
        print()
        for a in arms:
            print(f"       {a.name:<40} {a.stat().st_size / 1024:>8.0f} KB")
    nxt = next((s for s, ok, _w, _p in rows if not ok), None)
    print(f"\n  ⭐ next: `panel.py {nxt}`\n" if nxt else "\n  ⭐ every stage complete\n")
    return 0


def cmd_build(p: Panel, args) -> int:
    """Reference, index, capture probes. The reference itself is not built from the panel config: it needs
    the source genome and GTF the panel was carved from, which the config does not name."""
    need(
        p.genome.is_file() and p.gtf.is_file(),
        f"the reference ({p.genome}, {p.gtf})",
        f"python {SIM / 'build_suite_reference.py'} --fasta <source.fa> --gtf <source.gtf> "
        f"--refs chr21 chr22 --ercc -o {p.reference}",
    )
    if not p.index.is_dir() or args.force:
        run(
            [
                "rigel",
                "index",
                "--fasta",
                p.genome,
                "--gtf",
                p.gtf,
                "--collapse-duplicate-transcripts",
                "--no-mappability",
                # the panels simulate no ribosomal RNA, so the index need not model it
                "--allow-missing-rrna",
                "--no-tsv",
                "-o",
                p.index,
            ],
            what=f"index -> {p.index}",
        )
    else:
        print(f"   ✔ index exists: {p.index}  (--force to rebuild)")
    if p.probes.suffix == ".bed":
        # a rendered panel (the test chromosome's), drawn to a design by its substrate's renderer: the designer
        # writes a TSV with its BED beside it, so it never owns a `.bed` target, even under --force
        need(
            p.probes.is_file(),
            f"the rendered probe panel ({p.probes})",
            f"python {SIM / 'build_test_reference.py'}",
        )
        print(f"   ✔ probes are rendered, not designed here: {p.probes}")
    elif not p.probes.is_file() or args.force:
        run(
            [
                sys.executable,
                SIM / "design_suite_probes.py",
                "--gtf",
                p.gtf,
                "-o",
                p.probes,
                "--capture-fraction",
                "0.5",
            ],
            what=f"capture probes -> {p.probes}",
        )
    else:
        print(f"   ✔ probes exist: {p.probes}  (--force to rebuild)")
    return 0


def cmd_simulate(p: Panel, args) -> int:
    need(p.index.is_dir(), f"the index ({p.index})", "panel.py build")
    run(
        [
            sys.executable,
            SIM / "simulate_reads.py",
            "--config",
            p.config,
            "--index",
            p.index,
            "-j",
            str(args.jobs),
        ],
        what=f"simulate -> {p.dir}",
    )
    return 0


def cmd_cache(p: Panel, args) -> int:
    """Both caches. The scan cache makes calibration re-runnable without rescanning. The oracle cache is the
    origin-split truth (`gdna` / `annotated` / `nascent` and the two transcript-strand partitions, checked sum-to-full
    against the scan cache) used by oracle arms. `calibration_oracle.py --build`
    builds it and certifies `slot_truth.npz` in the same run."""
    need(bool(p.conditions), f"simulated conditions in {p.dir}", "panel.py simulate")
    conds = args.conditions or p.conditions
    # A forced rebuild must reach both the whole scan and every origin partition.
    run(
        [
            sys.executable,
            DESIGN / "build_scan_cache.py",
            "--index",
            p.index,
            "--suite",
            p.dir,
            *(["--force"] if args.force else []),
            *(["--conditions", *conds] if args.conditions else []),
        ],
        what=f"scan cache -> {p.scan_cache}",
    )
    # The certifier may accept a composition-only table, marking the density field uncertified.
    # A failed build or composition gate must stop the workflow even if an old table still exists.
    cmd = [
        sys.executable,
        str(DESIGN / "calibration_oracle.py"),
        "--suite",
        str(p.dir),
        "--index",
        str(p.index),
        "--build",
        "--allow-composition-only",
        "--jobs",
        str(args.jobs),
        # and the origin-split partitions, keyed the same way: a stale partition still loads, then fails
        # sum-to-full against the fresh scan cache
        *(["--force"] if args.force else []),
        "--condition",
        *conds,
    ]
    run(cmd, what=f"oracle cache + composition certification -> {p.oracle_cache}")
    missing = [c for c in conds if not (p.oracle_cache / c / "slot_truth.npz").is_file()]
    need(not missing, f"certified slot_truth.npz for {', '.join(missing)}", "panel.py cache")
    print(f"\n   slot_truth composition certified: {len(conds)}/{len(conds)}")
    return 0


def cmd_score(p: Panel, args) -> int:
    from quant_accuracy import ARMS, ORACLE_CACHE_ARMS

    unknown = set(args.arms).difference(ARMS)
    if unknown:
        raise SystemExit(f"Unknown scoring arms: {', '.join(sorted(unknown))}")
    if ORACLE_CACHE_ARMS.intersection(args.arms):
        need(p.oracle_cache.is_dir(), f"the oracle cache ({p.oracle_cache})", "panel.py cache")
    need(bool(p.conditions), f"simulated conditions in {p.dir}", "panel.py simulate")
    bam = args.bam
    if bam:
        n = aligned_inputs(p).get(bam, 0)
        need(n == len(p.conditions), f"{bam}.bam in every condition ({n}/{len(p.conditions)})",
             f"panel.py align --name {bam}")
    p.arms.mkdir(parents=True, exist_ok=True)
    for arm in args.arms:
        run(
            [
                sys.executable,
                DESIGN / "quant_accuracy.py",
                "--arm",
                arm,
                "--jobs",
                str(args.jobs),
                "--suite",
                p.dir,
                "--index",
                p.index,
                *(["--oracle-cache", p.oracle_cache] if arm in ORACLE_CACHE_ARMS else []),
                "--out",
                arm_file(p, arm, bam),
                *(["--bam", f"{bam}.bam"] if bam else []),
                # the shipped assignment is a sampled draw, so every arm is read under fractional
                # assignment with the scan pinned, which makes an A/B pair exactly reproducible
                "--set",
                "em.assignment_mode=fractional",
                "--set",
                "scan.total_threads=1",
                *(["--conditions", *args.conditions] if args.conditions else []),
            ],
            what=f"score --arm {arm}" + (f" --bam {bam}" if bam else ""),
        )
    return 0


def rebuild_reads(c: str, d: Path, r1: Path, r2: Path) -> None:
    """A condition's FASTQ pair from the simulator's BAM: `samtools fastq -N` gives back its FASTQs byte for
    byte."""
    oracle = d / ORACLE_BAM
    need(oracle.is_file(), f"{c}'s simulated reads ({r1.name}, {r2.name}) or the simulator's BAM",
         "panel.py simulate")
    need(shutil.which("samtools") is not None, "samtools, to rebuild the reads from the simulator's BAM",
         "conda install -c bioconda samtools")
    run(["samtools", "fastq", "-N", "-0", "/dev/null", "-s", "/dev/null", "-1", r1, "-2", r2, oracle],
        what=f"rebuild {c}'s reads from {oracle.name}")


def bytes_digest(path: Path) -> str:
    """A file's bytes as one short digest: what an alignment record keeps of the reads it aligned."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, lambda: hashlib.blake2b(digest_size=8)).hexdigest()


def count_templates(bam: Path) -> int:
    """The templates an aligned BAM holds: its primary read-1 records."""
    import pysam

    with pysam.AlignmentFile(str(bam), "rb", check_sq=False) as fh:
        return sum(r.is_read1 and not r.is_secondary and not r.is_supplementary for r in fh.fetch(until_eof=True))


def cmd_align(p: Panel, args) -> int:
    """Every condition's simulated reads aligned by STAR or rustar (its Rust port, which reads STAR's index and
    options) into `<condition>/<name>.bam`: the input a real library gives Rigel, beside the simulator's own
    alignments, which place every read where it was drawn. One condition at a time with every thread; the
    alignment is done once and `score --bam <name>` re-reads it after every change to Rigel. The record
    (`<name>.align.json`: the aligner and its version, the index, the parameter file, the reads' digest, the time) is
    written last, once the BAM holds every template the simulator drew, so an interrupted alignment never counts. A
    condition whose record matches this request (aligner, version, index, parameters and reads) is skipped; one aligned
    under any other is refused unless `--force`, never silently kept. A missing FASTQ pair is rebuilt from the
    simulator's BAM (`samtools fastq -N` gives back its FASTQs byte for byte) in a directory of its own, so a mate
    already on disk is never overwritten or deleted, and that directory is removed once aligned."""
    conds = args.conditions or p.conditions
    need(bool(conds), "simulated conditions", "panel.py simulate")
    aligner = Path(args.aligner) if args.aligner else None
    need(aligner is not None and aligner.is_file(), "an aligner (--aligner: a STAR or rustar binary)",
         "panel.py align --aligner <STAR or rustar> --aligner-index <its genome index of the panel's genome>")
    index = Path(args.aligner_index) if args.aligner_index else None
    need(index is not None and (index / "SA").is_file(),
         "the aligner's genome index (--aligner-index, STAR's format, of the panel's genome)",
         f"STAR --runMode genomeGenerate --genomeDir <dir> --genomeFastaFiles {p.genome} --sjdbGTFfile {p.gtf}")
    params = Path(args.params)
    opts = star_options(params)
    version = subprocess.run([str(aligner), "--version"], capture_output=True, text=True).stdout.strip()
    params_md5 = hashlib.md5(params.read_bytes()).hexdigest()
    gunzip = shutil.which("gzcat") or "zcat"  # one word, as rustar takes it; macOS's zcat is not gzip's
    for c in conds:
        d = p.dir / c
        bam, record = d / f"{args.name}.bam", d / f"{args.name}.align.json"
        oracle = d / ORACLE_BAM
        requested = {"aligner": str(aligner), "version": version, "index": str(index), "params_md5": params_md5,
                     "reads": bytes_digest(oracle) if oracle.is_file() else None}
        if record.is_file() and bam.is_file() and not args.force:
            kept = json.loads(record.read_text())
            differ = sorted(k for k, v in requested.items() if kept.get(k) != v)
            if differ:
                raise SystemExit(f"⛔ align {c}: {bam.name} was aligned under another {', '.join(differ)} than "
                                 "this request's — rerun with --force to replace it, or choose another --name")
            print(f"   ✔ {c}: aligned ({record.name})")
            continue
        record.unlink(missing_ok=True)
        prefix = d / args.name
        start = time.time()
        with tempfile.TemporaryDirectory(prefix=".reads_", dir=d) as reads_dir:
            r1, r2 = d / "sim_R1.fq.gz", d / "sim_R2.fq.gz"
            if not (r1.is_file() and r2.is_file()):
                # rebuilt beside, never over, a mate already on disk
                r1, r2 = Path(reads_dir) / r1.name, Path(reads_dir) / r2.name
                rebuild_reads(c, d, r1, r2)
            run([aligner, "--runThreadN", args.threads, "--genomeDir", index, "--readFilesIn", r1, r2,
                 "--readFilesCommand", gunzip, "--outFileNamePrefix", f"{prefix}.", *opts], what=f"align {c}")
        aligned = Path(f"{prefix}.Aligned.out.bam")
        n = count_templates(aligned)
        drawn = sum(json.loads((d / "truth_summary.json").read_text())["origin_counts"].values())
        if n != drawn:
            raise SystemExit(f"⛔ align {c}: {aligned.name} holds {n} templates, the simulator drew {drawn}")
        os.replace(aligned, bam)
        record.write_text(json.dumps({
            **requested, "params": params.name, "options": opts,
            "threads": args.threads, "seconds": round(time.time() - start, 1), "templates": n,
        }, indent=1) + "\n")
        print(f"   ⭐ {c}: {n:,} templates, {time.time() - start:.0f} s -> {bam.name}", flush=True)
    return 0


def cmd_report(p: Panel, args) -> int:
    bam = args.bam
    files = [arm_file(p, a, bam) for a in args.arms]
    missing = [f for f in files if not f.is_file()]
    need(
        not missing,
        f"arm file(s) {[m.name for m in missing]}",
        f"panel.py score --arms {' '.join(args.arms)}" + (f" --bam {bam}" if bam else ""),
    )
    run([sys.executable, DESIGN / "quant_accuracy.py", "--report", *files], what="report")
    return 0


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="stages: status | build | simulate | cache | align | score | report",
    )
    ap.add_argument("stage", choices=("status", "build", "simulate", "cache", "align", "score", "report"))
    ap.add_argument("--config", type=Path, required=True, help="a panel YAML in sim/configs/")
    ap.add_argument("--index", type=Path, default=None, help="override the derived index path")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--conditions", nargs="*", default=None, help="a subset, for a quick loop")
    ap.add_argument(
        "--arms",
        nargs="+",
        default=["base"],
        help="quant_accuracy arms: base, no_capture, noop, oracle, oracle_ruler, oracle_alloc_seed, …",
    )
    ap.add_argument("--force", action="store_true", help="rebuild a stage that already exists")
    ap.add_argument("--aligner", default=None, help="align: a STAR or rustar binary")
    ap.add_argument("--aligner-index", default=None, help="align: its genome index of the panel's genome")
    ap.add_argument("--params", default=STAR_PARAMS, help="align: a STAR parameter file (the MANUAL's settings)")
    ap.add_argument("--name", default="rustar_recommended", help="align: the aligned input's name")
    ap.add_argument("--threads", type=int, default=os.cpu_count(), help="align: the aligner's threads")
    ap.add_argument("--bam", default=None, help="score, report: an aligned input by name (panel.py align)")
    return ap


def main() -> int:
    args = build_parser().parse_args()
    p = Panel(args.config, args.index)
    return {
        "status": cmd_status,
        "build": cmd_build,
        "simulate": cmd_simulate,
        "cache": cmd_cache,
        "align": cmd_align,
        "score": cmd_score,
        "report": cmd_report,
    }[args.stage](p, args)


if __name__ == "__main__":
    raise SystemExit(main())
