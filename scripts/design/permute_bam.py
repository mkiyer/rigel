"""Stress-test a name-collated BAM by shuffling whole templates within bounded blocks.

The library stays fixed. Supply a BAM
with one contiguous run per unique query name. Alignment order, secondary and
supplementary records, and filtered mates within each template are preserved.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import tempfile
from itertools import groupby, islice
from operator import attrgetter
from pathlib import Path

import pysam


def _digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def permute_bam(source: Path, output: Path, *, seed: int, block_size: int = 32768) -> dict:
    """Write a new BAM and return a receipt giving the intervention and its size."""
    if block_size < 2:
        raise ValueError("Use at least two templates per block")
    if output.exists():
        raise FileExistsError(output)
    rng = random.Random(seed)
    n_records = n_templates = moved = 0
    previous = None
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        path = Path(tmp) / "permuted.bam"
        with pysam.AlignmentFile(source, "rb") as src:
            header = src.header.to_dict()
            hd = header.setdefault("HD", {})
            hd.update(SO="unsorted", GO="query")
            hd.pop("SS", None)
            with pysam.AlignmentFile(path, "wb", header=header) as dst:
                runs = groupby(src, attrgetter("query_name"))
                groups = ((name, list(records)) for name, records in runs)
                while block := list(islice(groups, block_size)):
                    order = list(range(len(block)))
                    rng.shuffle(order)
                    for target, origin in enumerate(order):
                        name, records = block[origin]
                        if not name or name == previous:
                            raise ValueError("Missing query name or adjacent runs would coalesce")
                        previous = name
                        moved += int(origin != target)
                        n_templates += 1
                        n_records += len(records)
                        for record in records:
                            dst.write(record)
        if not moved:
            raise ValueError("No template moved. Try a different seed or larger block")
        receipt = {
            "source": str(source),
            "source_sha256": _digest(source),
            "output": str(output),
            "output_sha256": _digest(path),
            "seed": seed,
            "block_size": block_size,
            "records": n_records,
            "templates": n_templates,
            "moved": moved,
        }
        # Publish only a complete file. A simultaneous writer keeps its own result.
        os.link(path, output)
        return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--block-size", type=int, default=32768)
    args = parser.parse_args()
    print(json.dumps(permute_bam(**vars(args)), sort_keys=True))


if __name__ == "__main__":
    main()
