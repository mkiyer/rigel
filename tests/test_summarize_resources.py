"""Sequential paths, shared alignments and paired resource summaries."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import subprocess
import sys
from pathlib import Path

import pytest

DRIVER = Path(__file__).resolve().parents[1] / "scripts" / "profiling" / "summarize_resources.py"


def _report(directory, name, wall, **override):
    record = dict(
        host="node",
        command=[name],
        returncode=0,
        cpus=[3, 4],
        allocated_cpus=[1, 3, 4],
        wall_s=wall,
        user_s=0.5 * wall,
        system_s=0.25 * wall,
        max_rss_kib=100 + wall,
        input_blocks=4,
        output_blocks=2,
        affinity_widened=False,
        samples=3,
        sampled_peak_threads=3,
        sampled_peak_tree_bytes=4242,
        sampled_peak_tree_rss_bytes=543210,
    )
    record.update(override)
    raw = json.dumps(record).encode()
    (directory / name).write_bytes(raw)
    return {"report": name, "sha256": hashlib.sha256(raw).hexdigest()}


def _data(directory):
    rows = []
    for trial, (align, ref, new) in enumerate(((100, 200, 600), (10, 2, 2), (1, 3, 1), (2, 18, 2))):
        shared = _report(directory, f"{trial}.align", align)
        for method, wall in (("ref", ref), ("new", new)):
            base = dict(library="A", pairs=500_000, cpus=2, trial=trial, method=method)
            rows.append(dict(**base, stage="align", **shared))
            quant = _report(directory, f"{trial}.{method}", wall)
            rows.append(dict(**base, stage="quant", **quant))
    return rows


def _run(directory, rows, *args):
    path = directory / "plan.tsv"
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return subprocess.run(
        [sys.executable, str(DRIVER), str(path), *args], capture_output=True, text=True, timeout=12
    )


def _parse(result):
    assert result.returncode == 0, result.stderr
    return list(csv.DictReader(io.StringIO(result.stdout), delimiter="\t"))


def test_shared_alignment_is_charged_once_per_path_and_ratios_are_paired(tmp_path):
    rows = _data(tmp_path)
    records = _parse(_run(tmp_path, rows, "--trials", "--baseline", "ref"))
    assert len(records) == 8
    assert [int(q["trial"]) for q in records if q["method"] == "ref"] == [0, 1, 2, 3]
    trial = next(q for q in records if q["trial"] == "1" and q["method"] == "ref")
    assert float(trial["wall_s"]) == 12
    assert float(trial["cpu_s"]) == 9
    assert int(trial["input_blocks"]) == 8
    assert int(trial["max_rss_kib"]) == 110
    assert int(trial["sampled_peak_tree_rss_bytes"]) == 543210

    rows.reverse()
    summaries = _parse(_run(tmp_path, rows, "--baseline", "ref"))
    assert len(summaries) == 2
    new, ref = summaries
    assert new["baseline"] == ref["method"] == "ref"
    assert int(ref["trials"]) == 3
    assert float(ref["wall_s_median"]) == 12
    assert float(ref["wall_s_min"]) == 4
    assert float(ref["wall_s_max"]) == 20
    assert float(ref["seconds_per_million_pairs_median"]) == 24
    assert float(new["wall_s_median"]) == 4
    assert float(new["speedup_median"]) == 2


def test_missing_work_measurement_is_unknown_for_the_whole_path(tmp_path):
    rows = _data(tmp_path)[4:]
    rows[1].update(_report(tmp_path, "unmeasured", 5, sampled_peak_tree_bytes=None))
    new, ref = _parse(_run(tmp_path, rows))
    assert not ref["sampled_peak_tree_bytes_median"]
    assert int(new["sampled_peak_tree_bytes_median"]) == 4242
    assert "speedup_median" not in new
    assert "baseline" not in ref


@pytest.mark.parametrize(
    "changes",
    [
        {"host": "other"},
        {"cpus": [1, 3]},
        {"cpus": [3, 3]},
        {"allocated_cpus": [1, 2]},
        {"allocated_cpus": [1, 3, 4, 4]},
        {"allocated_cpus": [3.0, 4]},
        {"command": []},
        {"output_blocks": 0.5},
        {"sampled_peak_threads": True},
        {"samples": 0.1},
        {"samples": 0},
        {"wall_s": 0},
        {"wall_s": -1},
        {"wall_s": float("nan")},
        {"user_s": float("inf")},
        {"returncode": 1},
        {"affinity_widened": True},
    ],
)
def test_invalid_measurement_never_emits_a_partial_comparison(tmp_path, changes):
    rows = _data(tmp_path)
    rows[-1].update(_report(tmp_path, "bad", 2, **changes))
    result = _run(tmp_path, rows)
    assert result.returncode == 2
    assert not result.stdout
    assert "plan.tsv:" in result.stderr


@pytest.mark.parametrize(
    ("fault", "message"),
    [
        ("digest", "digest mismatch"),
        ("number", "decimal integers"),
        ("library", "pair count"),
        ("duplicate", "repeated stage"),
        ("reuse", "reused measurement"),
        ("stage", "stage set"),
        ("method", "paired method"),
        ("trial", "expected trials"),
        ("baseline", "missing baseline"),
    ],
)
def test_incomplete_or_inconsistent_plan_is_rejected(tmp_path, fault, message):
    rows = _data(tmp_path)
    if fault == "digest":
        (tmp_path / rows[-1]["report"]).write_bytes(b"")
    elif fault == "number":
        rows[-1]["cpus"] = "0_2"
    elif fault == "library":
        rows[-1]["pairs"] += 1
    elif fault == "duplicate":
        rows.append(rows[-1].copy())
    elif fault == "reuse":
        for field in ["report", "sha256"]:
            rows[-1][field] = rows[-5][field]
    elif fault == "stage":
        rows.pop()
    elif fault == "method":
        del rows[-2:]
    elif fault == "trial":
        del rows[8:12]
    result = _run(tmp_path, rows, "--baseline", "absent" if fault == "baseline" else "ref")
    assert result.returncode == 2
    assert not result.stdout
    assert message in result.stderr
