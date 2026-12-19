"""Scan once, calibrate many times: cache what calibration reads from a BAM scan, one cache per condition.

Re-running calibration should cost seconds, not a re-scan, so this script runs the single-pass scan on each
condition's oracle BAM (or on one BAM) and writes the payload and strand model to a scan-cache directory
(`_scan_cache.py`). Each cache is keyed against its index (`graph_hash`, a reach digest that no other hash covers,
the transcript models and the scan config) and its BAM's identity, and is refused at load if either has moved, so
one condition can be rebuilt without touching the others. An existing cache is skipped only when it still
matches; a stale one is re-scanned. Every cache is read straight back after it is written, so an unloadable
cache fails here. The key includes the native scanner and resolver builds and the indexed FASTA digest.
Use `--force` after changing Python logic that affects fragment selection outside the key. Nothing is calibrated or scored.

Usage::

    python scripts/design/build_scan_cache.py --index IDX --suite SUITE                    # every condition with an oracle BAM
    python scripts/design/build_scan_cache.py --index IDX --suite SUITE --conditions A B   # a subset
    python scripts/design/build_scan_cache.py --index IDX --suite SUITE --force            # rebuild existing caches
    python scripts/design/build_scan_cache.py --index IDX --bam X.bam --out CACHE_DIR      # a single BAM
"""

from __future__ import annotations

import argparse
import os
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")

from rigel.config import BamScanConfig  # noqa: E402
from rigel.index import TranscriptIndex  # noqa: E402
from rigel.pipeline import scan_and_buffer  # noqa: E402
from _scan_cache import (  # noqa: E402
    ScanCacheKeyError,
    bam_identity,
    check_scan_cache,
    read_scan_cache,
    write_scan_cache,
)
from _shared import ORACLE_BAM, panel_conditions  # noqa: E402

#: The settings every cache is scanned under, and the ones the instruments read caches with, so an existing cache
#: is skipped only when it was scanned under them.
SCAN = BamScanConfig()


def cache_one(index: TranscriptIndex, bam: Path, out_dir: Path) -> tuple[float, float, int]:
    """Scan *bam* against *index* and write its cache. Returns (scan seconds, load seconds, bytes)."""
    source = bam_identity(bam)
    start = time.perf_counter()
    _stats, strand_model, _buffer, payload = scan_and_buffer(str(bam), index, SCAN)
    scan_seconds = time.perf_counter() - start

    write_scan_cache(
        out_dir,
        payload=payload,
        strand_model=strand_model,
        index=index,
        bam=str(bam),
        scan_config=SCAN,
        scanned_bam=source,
    )
    # Read it straight back: a cache that cannot be loaded against the index it was just written
    # from is worse than no cache, and the failure should surface here.
    start = time.perf_counter()
    read_scan_cache(out_dir, index, SCAN, bam=bam)
    load_seconds = time.perf_counter() - start

    size = sum(p.stat().st_size for p in out_dir.iterdir() if p.is_file())
    return scan_seconds, load_seconds, size


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--index", type=Path, required=True)
    ap.add_argument("--suite", type=Path, default=None, help="Suite dir; caches every condition in it")
    ap.add_argument("--bam", type=Path, default=None, help="A single BAM instead of a suite")
    ap.add_argument("--out", type=Path, default=None, help="Cache dir (single-BAM mode)")
    ap.add_argument("--conditions", nargs="*", default=None, help="Subset of condition names")
    ap.add_argument("--force", action="store_true", help="Rebuild caches that already exist")
    args = ap.parse_args()

    if (args.suite is None) == (args.bam is None):
        raise SystemExit("give exactly one of --suite or --bam")
    if args.bam is not None and args.out is None:
        raise SystemExit("--bam needs --out")

    start = time.perf_counter()
    index = TranscriptIndex.load(str(args.index))
    print(f"index loaded in {time.perf_counter() - start:.1f} s  ({args.index})")

    if args.bam is not None:
        jobs = [(args.bam.stem, args.bam, args.out)]
    else:
        names = panel_conditions(args.suite, args.conditions)
        jobs = [(name, args.suite / name / ORACLE_BAM, args.suite / "scan_cache" / name)
                for name in names]
        if not jobs:
            raise SystemExit(f"no condition under {args.suite} has a {ORACLE_BAM}")

    print(f"\n{'condition':<48} {'scan':>9} {'load':>9} {'size':>10}")
    total_scan = 0.0
    total_load = 0.0
    for name, bam, out_dir in jobs:
        if not bam.exists():
            print(f"{name:<48} {'MISSING':>9} {'':>9} {'':>10}")
            continue
        if out_dir.exists() and not args.force:
            try:
                check_scan_cache(out_dir, index, bam, SCAN)
            except (ScanCacheKeyError, FileNotFoundError, KeyError) as stale:
                print(f"{name:<48} {'stale':>9}  re-scanning: {stale}")
            else:
                print(f"{name:<48} {'cached':>9} {'':>9} {'skip':>10}")
                continue
        scan_seconds, load_seconds, size = cache_one(index, bam, out_dir)
        total_scan += scan_seconds
        total_load += load_seconds
        print(f"{name:<48} {scan_seconds:>8.1f}s {load_seconds:>8.2f}s {size / 1e6:>8.1f} MB")

    if total_scan > 0:
        print(
            f"\n⭐ scanned once in {total_scan:.1f} s; every later calibration run reloads in "
            f"{total_load:.2f} s — {total_scan / max(total_load, 1e-9):.0f}x"
        )


if __name__ == "__main__":
    main()
