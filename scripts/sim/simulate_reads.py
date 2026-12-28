#!/usr/bin/env python3
"""Generate whole-genome simulated reads from an existing FASTA/GTF config."""

from __future__ import annotations

import argparse
import logging
import os
import sys
import time
from pathlib import Path

# the helpers every instrument shares, for this script and the modules it imports: the data root the in-repo configs name
# their paths under (`$RIGEL_RUNS`), and the reader of a table that names transcripts
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "design"))
from _shared import RUNS  # noqa: E402
from _sim_config import parse_yaml_config  # noqa: E402
from _sim_grid import run_simulation  # noqa: E402


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Whole-genome RNA-seq read simulator",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--config", required=True, help="YAML configuration file")
    p.add_argument(
        "-j",
        "--n-workers",
        type=int,
        default=None,
        help="Worker processes for parallel read generation (overrides YAML)",
    )
    p.add_argument("--no-oracle", action="store_true", help="Skip oracle BAM generation")
    p.add_argument("--index", default=None, help="Rigel index directory (overrides YAML)")
    return p


def main() -> int:
    parser = build_arg_parser()
    args = parser.parse_args()

    # unset, `$RIGEL_RUNS` is the data root every instrument defaults to
    os.environ.setdefault("RIGEL_RUNS", str(RUNS))
    cfg = parse_yaml_config(args.config)

    # CLI overrides
    if args.n_workers is not None:
        cfg.simulation.n_workers = args.n_workers
    if args.no_oracle:
        cfg.oracle_bam = False
    if args.index is not None:
        cfg.index = args.index

    level = logging.DEBUG if cfg.verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)-8s %(message)s",
        datefmt="%H:%M:%S",
    )

    if not cfg.genome:
        print("Error: genome FASTA not specified", file=sys.stderr)
        return 1
    if not cfg.gtf:
        print("Error: GTF not specified", file=sys.stderr)
        return 1

    print("Whole-genome RNA-seq simulator", flush=True)
    print(f"  Genome:           {cfg.genome}", flush=True)
    print(f"  GTF:              {cfg.gtf}", flush=True)
    print(f"  Output:           {cfg.outdir}", flush=True)
    if cfg.simulation.n_total_fragments is not None:
        print(f"  Total fragments:  {cfg.simulation.n_total_fragments:,}", flush=True)
    else:
        print(f"  RNA fragments:    {cfg.simulation.n_rna_fragments:,}", flush=True)
    print(f"  Workers:          {cfg.simulation.n_workers}", flush=True)
    print(f"  gDNA rates:       {cfg.gdna.rates}", flush=True)
    print(f"  Strand specs:     {cfg.strand_specificities}", flush=True)
    # the configured nascent RNA mode; whether the nascent sweep runs is decided later, by whether the abundance file
    # carries an `nascent_abundance` column, so the file case prints a conditional line of its own
    if cfg.nascent.mode == "additive_ratio":
        print(f"  nascent RNA ratios:      {cfg.nascent.ratios}", flush=True)
    elif cfg.nascent.mode == "sparse":
        print(
            f"  nascent RNA ranges:      {cfg.nascent.abundance_ranges} (LOG-uniform, absolute)", flush=True
        )
        print(f"  nascent RNA on_fraction: {cfg.nascent.on_fraction} of gene spans", flush=True)
    if cfg.abundance.mode == "file":
        print(
            "  nascent RNA:             the sweep above is SKIPPED if the abundance file supplies "
            "nascent_abundance",
            flush=True,
        )
    print(f"  Oracle BAM:       {cfg.oracle_bam}", flush=True)

    t0 = time.monotonic()
    conditions = run_simulation(cfg)
    elapsed = time.monotonic() - t0

    print(f"\nSimulation complete in {elapsed:.1f}s", flush=True)
    print(f"  {len(conditions)} conditions generated → {cfg.outdir}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())