"""Pair verified measure_command.py reports and summarize sequential processing paths.

Input is a TSV of library, pairs, cpus, trial, method, stage, report, sha256.
Report paths are relative to the manifest. Trial 0 is an optional warm-up.
A shared stage can contribute to multiple methods within a single trial.
Wall time estimates add stage costs. Process and memory peaks take the maximum.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

FIELDS = ("library", "pairs", "cpus", "trial", "method", "stage", "report", "sha256")
KEY = ("library", "pairs", "cpus", "host", "method")
TOTALS = ("wall_s", "cpu_s", "input_blocks", "output_blocks")
PEAKS = ("max_rss_kib", "sampled_peak_tree_rss_bytes", "sampled_peak_threads", "sampled_peak_tree_bytes")


def _cpu_mask(values: list[int]) -> frozenset[int]:
    if not isinstance(values, list) or any(type(i) is not int or i < 0 for i in values):
        raise ValueError("invalid CPU assignment")
    result = frozenset(values)
    if len(result) != len(values):
        raise ValueError("repeated CPU")
    return result


def _metrics(report: dict, count: int) -> tuple[tuple[str, frozenset[int]], dict]:
    command = report["command"]
    if not isinstance(command, list) or not command or not all(isinstance(x, str) for x in command):
        raise ValueError("missing command")
    if type(report["returncode"]) is not int or report["returncode"] != 0:
        raise ValueError("command did not exit successfully")
    if report["affinity_widened"] is not False:
        raise ValueError("command exceeded its CPU allocation")
    cpus = _cpu_mask(report["cpus"])
    if len(cpus) != count or not cpus <= _cpu_mask(report["allocated_cpus"]):
        raise ValueError("inconsistent CPU assignment")
    host = report["host"]
    if not isinstance(host, str) or not host.strip():
        raise ValueError("missing host")

    def counter(field: str) -> int:
        value = report[field]
        if type(value) is not int or value < 0:
            raise ValueError(f"invalid {field}")
        return value

    def seconds(field: str) -> float:
        value = report[field]
        if type(value) not in (int, float) or not math.isfinite(value) or value < 0:
            raise ValueError(f"invalid {field}")
        return value

    wall = seconds("wall_s")
    if counter("samples") < 1 or wall <= 0:
        raise ValueError("empty measurement")
    costs = {
        "wall_s": wall,
        "cpu_s": seconds("user_s") + seconds("system_s"),
        "input_blocks": counter("input_blocks"),
        "output_blocks": counter("output_blocks"),
    }
    for key in PEAKS:
        if key == "sampled_peak_tree_bytes" and report[key] is None:
            costs[key] = None
        else:
            costs[key] = counter(key)
    return (host, cpus), costs


def _combine(stages: dict) -> dict:
    # For a sequential pipeline an unmeasured stage makes that peak unknown.
    result = {k: sum(stage[k] for stage in stages.values()) for k in TOTALS}
    for key in PEAKS:
        values = [stage[key] for stage in stages.values()]
        result[key] = None if None in values else max(values)
    return result


def _read(manifest: Path) -> dict:
    paths = defaultdict(dict)
    machines = {}
    pairs = {}
    used = {}
    with manifest.open(newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t", strict=True)
        if not rows.fieldnames or sorted(rows.fieldnames) != sorted(FIELDS):
            raise ValueError("expected columns " + ", ".join(FIELDS))
        for row in rows:
            try:
                if None in row or not all(x and x.strip() == x for x in row.values()):
                    raise ValueError("ragged row, empty field or surrounding whitespace")
                lib, method, stage = row["library"], row["method"], row["stage"]
                numbers = (row["pairs"], row["cpus"], row["trial"])
                if not all(x.isascii() and x.isdecimal() for x in numbers):
                    raise ValueError("expected decimal integers for pairs, cpus and trial")
                n, cpus, trial = map(int, numbers)
                if min(n, cpus) < 1 or trial < 0:
                    raise ValueError("expected positive pairs and CPUs, nonnegative trial")
                if pairs.setdefault(lib, n) != n:
                    raise ValueError("inconsistent pair count within library")
                raw = (manifest.parent / row["report"]).read_bytes()
                digest = hashlib.sha256(raw).hexdigest()
                if digest != row["sha256"]:
                    raise ValueError("report digest mismatch")
                owner = (lib, cpus, trial, stage)
                if used.setdefault(digest, owner) != owner:
                    raise ValueError("reused measurement across trials, libraries, CPUs or stages")
                machine, costs = _metrics(json.loads(raw), cpus)
                if machines.setdefault((lib, cpus), machine) != machine:
                    raise ValueError("unmatched hosts or CPU sets for the same library and budget")
                path = paths[lib, n, cpus, machine[0], method, trial]
                if stage in path:
                    raise ValueError("repeated stage")
                path[stage] = costs
            except (KeyError, ValueError, TypeError, OverflowError, OSError) as exc:
                raise ValueError(f"{manifest}:{rows.line_num}: {exc}") from exc
    if not paths:
        raise ValueError("no measurements")
    return paths


def trials(manifest: Path, baseline: str | None = None) -> list[dict]:
    """Require a complete paired design before yielding any trial."""
    paths = _read(manifest)
    design = {}
    repeats = defaultdict(set)
    arms = defaultdict(set)
    for (lib, _, cpus, _, method, trial), stages in paths.items():
        if design.setdefault((lib, method), set(stages)) != stages.keys():
            raise ValueError(f"{lib}/{method}: inconsistent stage set")
        repeats[lib, cpus].add(trial)
        arms[lib, cpus, trial].add(method)

    methods = {}
    for (lib, cpus), ids in repeats.items():
        if not (ids - {0}) or max(ids) - min(ids) + 1 != len(ids) or min(ids) > 1:
            raise ValueError(f"{lib}/{cpus}: expected trials 1 through N with optional warm-up 0")
        for trial in ids:
            labels = arms[lib, cpus, trial]
            if methods.setdefault(lib, labels) != labels:
                raise ValueError(f"{lib}/{cpus}/{trial}: missing paired method")
            if baseline is not None and baseline not in labels:
                raise ValueError(f"{lib}: missing baseline {baseline!r}")

    results = {key: _combine(stages) for key, stages in paths.items()}
    output = []
    for key, values in sorted(results.items()):
        lib, n, cpus, host, _, trial = key
        row = dict(zip((*KEY, "trial"), key, strict=True))
        row.update(values)
        row["seconds_per_million_pairs"] = values["wall_s"] * 1e6 / n
        if baseline is not None:
            reference = results[lib, n, cpus, host, baseline, trial]
            row["baseline"] = baseline
            row["speedup"] = reference["wall_s"] / values["wall_s"]
        output.append(row)
    return output


def summarize(records: list[dict]) -> list[dict]:
    """Take medians after combining stages and pairing within trials."""
    groups = defaultdict(list)
    fields = (*KEY, "baseline") if "baseline" in records[0] else KEY
    for row in records:
        if row["trial"]:
            groups[tuple(row[k] for k in fields)].append(row)
    output = []
    for group, rows in groups.items():
        result = dict(zip(fields, group, strict=True), trials=len(rows))
        for key in rows[0]:
            if key in fields or key == "trial":
                continue
            values = [row[key] for row in rows]
            for suffix, fn in (("median", statistics.median), ("min", min), ("max", max)):
                result[f"{key}_{suffix}"] = None if None in values else fn(values)
        output.append(result)
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--baseline", help="Include within-trial ratios of baseline to method wall time")
    parser.add_argument("--trials", action="store_true", help="Emit individual trials, including warm-ups")
    args = parser.parse_args()
    try:
        rows = trials(args.manifest, args.baseline)
    except (csv.Error, OSError, ValueError) as exc:
        parser.error(str(exc))
    if not args.trials:
        rows = summarize(rows)
    out = csv.DictWriter(sys.stdout, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
    out.writeheader()
    out.writerows(rows)


if __name__ == "__main__":
    main()
