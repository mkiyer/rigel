"""Regression tests for the 0.9.0 review open items (a-g):
(a) ``rigel sim`` rejects path separators in ``name``/``ref_name`` and refuses to overwrite existing files;
(b) ``rigel report`` uses three honest capture labels (``Seen on the exons``, ``Seen in the RNA alone``, ``Not seen``);
(c) ``rigel report`` labels effective-length TPM share as effective length, not RNA length;
(d) ``config.py`` drops the stale 92-step claim measured at the old ``1e-9`` tolerance;
(e) ``.rigel-annotated-bams.json`` binds ownership to ``.rigel.lock``'s inode (refusing ``cp -r`` while allowing ``mv``),
    validates ``size > 0``, and fails eagerly at preflight when corrupted or symlinked;
(f) ``.rigel-annotated-bams.json`` persists ``config_sha256`` so deleting ``summary.json`` alone does not block reruns;
(g) rerunning over an unmodified owned ``--annotated-bam`` hashes the existing BAM once per process, not three times.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from unittest.mock import patch

import pandas as pd
import pytest
from _two_genes import three_pairs, two_gene_index

from rigel import cli, outputs
from rigel.index import TranscriptIndex
from rigel.report.model import build_view_model
from rigel.report.substrate import load_substrate
from rigel.sim import Scenario
from test_inputs_are_kept import SCENARIO
from test_report import _js_function, _response, _with_calibration, _write_substrate


def _run_cli(*argv: str | Path) -> tuple[int, str]:
    args = cli.build_parser().parse_args([str(x) for x in argv])
    try:
        return int(args.func(args) or 0), ""
    except SystemExit as exc:
        code = exc.code
        if isinstance(code, int):
            return code, ""
        return 1, str(code)


# ---------------------------------------------------------------------------
# (a) rigel sim: path traversal & existing-output overwrite protection
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "field, bad_value",
    [
        ("name", "../escape"),
        ("name", "sub/scenario"),
        ("name", "sub\\scenario"),
        ("name", ".."),
        ("name", "."),
        ("name", ""),
        ("ref_name", "../ref"),
        ("ref_name", "dir/chr1"),
        ("ref_name", "dir\\chr1"),
        ("ref_name", ".."),
        ("ref_name", "."),
        ("ref_name", ""),
    ],
)
def test_sim_refuses_path_separators_in_name_and_ref_name(tmp_path, field, bad_value):
    cfg = tmp_path / "scenario.yaml"
    cfg.write_text(f"{field}: {json.dumps(bad_value)}\n" + SCENARIO)
    out = tmp_path / "out"
    code, report = _run_cli("sim", "--config", cfg, "-o", out)
    assert code != 0
    assert field in report
    assert not out.exists()

    kwargs = {"name": "ok", "ref_name": "sim_ref", "work_dir": tmp_path / "direct"}
    kwargs[field] = bad_value
    with pytest.raises(ValueError, match=field):
        Scenario(**kwargs)


@pytest.mark.parametrize(
    "relpath",
    [
        "annotations.gtf",
        "chr1.fa",
        "chr1.fa.fai",
        "scenario_R1.fq.gz",
        "scenario_R2.fq.gz",
        "scenario_annotation.bed",
        "scenario.bam",
        "index/transcripts.feather",
        "index/manifest.json",
    ],
)
def test_sim_refuses_to_overwrite_existing_user_files(tmp_path, relpath):
    cfg = tmp_path / "scenario.yaml"
    cfg.write_text(SCENARIO)
    out = tmp_path / "sim_out"
    existing = out / relpath
    existing.parent.mkdir(parents=True, exist_ok=True)
    existing.write_bytes(b"user data keep me\n")

    code, report = _run_cli("sim", "--config", cfg, "-o", out)
    assert code != 0
    assert existing.name in report
    assert existing.read_bytes() == b"user data keep me\n"
    expected_entries = {existing}
    if existing.parent != out:
        expected_entries.add(existing.parent)
    assert set(out.rglob("*")) == expected_entries


def test_sim_refuses_symlink_outputs_and_symlink_index_dir(tmp_path):
    cfg = tmp_path / "scenario.yaml"
    cfg.write_text(SCENARIO)

    # Symlinked planned file
    out1 = tmp_path / "out1"
    out1.mkdir()
    victim = tmp_path / "victim.gtf"
    victim.write_text("keep\n")
    (out1 / "annotations.gtf").symlink_to(victim)
    code, _ = _run_cli("sim", "--config", cfg, "-o", out1)
    assert code != 0
    assert victim.read_text() == "keep\n"

    # Symlinked index directory
    out2 = tmp_path / "out2"
    out2.mkdir()
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (out2 / "index").symlink_to(elsewhere)
    code, _ = _run_cli("sim", "--config", cfg, "-o", out2)
    assert code != 0
    assert list(elsewhere.iterdir()) == []


# ---------------------------------------------------------------------------
# (b) Three honest capture labels in rigel report
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "weight, exons_raised, chance, expected",
    [
        (1.0, 0.85, 0.42, "Seen on the exons"),
        (1.0, 0.99, 0.99, "Seen on the exons"),
        (1.0, 0.50, 0.38, "Seen on the exons"),
        (1.0, 0.12, 0.80, "Seen in the RNA alone"),
        (1.0, None, 0.67, "Seen in the RNA alone"),
        (1.0, 0.20, 0.49, "Not seen"),
        (1.0, None, 0.49, "Not seen"),
        (0.0, 0.95, 0.95, "Not seen"),
    ],
)
def test_capture_report_uses_three_honest_labels(tmp_path, weight, exons_raised, chance, expected):
    response = (
        {"chance": chance, "alike": 0.5, "part": 0.2}
        if exons_raised is None
        else _response(chance, exons_raised=exons_raised)
    )
    d = _with_calibration(
        _write_substrate(tmp_path / "run"),
        gdna_bulk_density=1.2e-4,
        gdna_capture_weight=weight,
        gdna_capture_saturation=25.0 if weight > 0 else 1.0,
        capture_response=response,
    )
    vm = build_view_model(load_substrate(d))
    assert vm["calibration"]["capture"]["detection"] == expected
    tile = next(v for v in vm["verdicts"] if v["k"] == "Capture")
    assert tile["v"] == expected
    js = _js_function("captureNote")
    assert "Seen on the exons" in js
    assert "Seen in the RNA alone" in js
    assert "Capture seen on the exons" in js
    assert "Capture seen in the RNA alone" in js
    assert "Capture not seen" in js


# ---------------------------------------------------------------------------
# (c) Effective-length TPM KPI label
# ---------------------------------------------------------------------------


def test_effective_length_tpm_kpi_label_names_effective_length(tmp_path):
    d = _write_substrate(tmp_path / "run")
    pd.DataFrame(
        {
            "transcript_id": ["SNORD104", "LONG1"],
            "effective_length": [1.0, 1200.0],
            "count": [50.0, 950.0],
            "tpm": [300_000.0, 700_000.0],
        }
    ).to_feather(d / "quant.feather")
    vm = build_view_model(load_substrate(d))
    labels = {k["l"] for k in vm["quant"]["kpis"]}
    assert "TPM on transcripts with an effective length ≤ 10" in labels
    assert "Short-RNA TPM (≤10 bp)" not in labels
    js = _js_function("quantNote")
    assert "Transcripts with an effective length ≤" in js


# ---------------------------------------------------------------------------
# (d) Drop stale 92-step claim in config.py
# ---------------------------------------------------------------------------


def test_capture_fit_max_steps_comment_has_no_stale_92_step_claim():
    cfg_src = (Path(__file__).resolve().parent.parent / "src" / "rigel" / "config.py").read_text(
        encoding="utf-8"
    )
    assert "no fit took more than 92 steps" not in cfg_src


# ---------------------------------------------------------------------------
# (e), (f), (g) Ownership record inode binding, lasting config_sha256, single hash
# ---------------------------------------------------------------------------


@pytest.fixture
def tiny_quant(tmp_path):
    two_gene_index(tmp_path)
    bam = tmp_path / "reads.bam"
    three_pairs(bam, 0)

    def invoke(
        out: Path, annotated: Path | None = None, *, bam_path: Path = bam
    ) -> tuple[int, str]:
        argv: list[str | Path] = [
            "quant",
            "--index",
            tmp_path / "index",
            "--bam",
            bam_path,
            "--threads",
            "1",
            "-o",
            out,
        ]
        if annotated is not None:
            argv += ["--annotated-bam", annotated]
        return _run_cli(*argv)

    return invoke


def test_copied_run_dir_cannot_overwrite_original_annotated_bam_while_moved_can(
    tmp_path, tiny_quant
):
    tree = tmp_path / "orig"
    tree.mkdir()
    out = tree / "run"
    ann = tree / "annotated.bam"
    assert tiny_quant(out, ann)[0] == 0
    ann_bytes = ann.read_bytes()

    # cp -r creates a new .rigel.lock inode -> copied run must NOT overwrite original external BAM.
    copied_out = tmp_path / "run_copy"
    shutil.copytree(out, copied_out)
    assert (copied_out / outputs.LOCK).lstat().st_ino != (out / outputs.LOCK).lstat().st_ino
    code, report = tiny_quant(copied_out, ann)
    assert code != 0
    assert ann.name in report
    assert ann.read_bytes() == ann_bytes

    # mv preserves .rigel.lock inode -> moved run tree still owns its rebased BAM.
    moved = tmp_path / "moved"
    shutil.move(str(tree), str(moved))
    moved_out, moved_ann = moved / "run", moved / "annotated.bam"
    assert tiny_quant(moved_out, moved_ann)[0] == 0


@pytest.mark.parametrize("kind", ["symlink", "corrupt_json", "zero_size"])
def test_corrupt_or_symlinked_ownership_record_fails_before_index_load(tmp_path, tiny_quant, kind):
    out = tmp_path / "run"
    assert tiny_quant(out)[0] == 0
    journal = out / outputs.ANNOTATED_BAMS
    if kind == "symlink":
        journal.unlink(missing_ok=True)
        other = tmp_path / "other.json"
        other.write_text("{}")
        journal.symlink_to(other)
    elif kind == "corrupt_json":
        journal.write_text("{bad json")
    else:
        journal.write_text(
            json.dumps(
                {
                    "lock_ino": (out / outputs.LOCK).lstat().st_ino,
                    "annotated_bams": [
                        {
                            "path": str(tmp_path / "a.bam"),
                            "output_dir": str(out),
                            "size": 0,
                            "sha256": "0" * 64,
                        }
                    ],
                }
            )
        )
    # Even when --annotated-bam is absent, fail immediately before loading the index.
    absent_ann = tmp_path / "absent.bam"
    with patch.object(TranscriptIndex, "load", side_effect=AssertionError("loaded index")):
        code, report = tiny_quant(out, absent_ann)
    assert code != 0
    assert outputs.ANNOTATED_BAMS in report


def test_workflow_deleting_summary_json_keeps_config_yaml_ownership_on_rerun(tmp_path, tiny_quant):
    out = tmp_path / "run"
    assert tiny_quant(out)[0] == 0

    # Workflow deletes summary.json, leaving Rigel-generated config.yaml -> rerun succeeds.
    (out / outputs.SUMMARY).unlink()
    assert not (out / outputs.PENDING).exists()
    assert tiny_quant(out)[0] == 0

    # Deleting summary.json after a user edits config.yaml -> still refused, edited bytes kept.
    (out / outputs.SUMMARY).unlink()
    cfg_path = out / outputs.CONFIG
    edited = cfg_path.read_text(encoding="utf-8") + "# user edit\n"
    cfg_path.write_text(edited, encoding="utf-8")
    code, report = tiny_quant(out)
    assert code != 0
    assert outputs.CONFIG in report
    assert cfg_path.read_text(encoding="utf-8") == edited

    # Restore clean run, test copy vs move after deleting summary.json.
    cfg_path.unlink()
    assert tiny_quant(out)[0] == 0

    copied = tmp_path / "copied_run"
    shutil.copytree(out, copied)
    (copied / outputs.SUMMARY).unlink()
    code, report = tiny_quant(copied)
    assert code != 0
    assert outputs.CONFIG in report

    moved = tmp_path / "moved_run"
    shutil.move(str(out), str(moved))
    (moved / outputs.SUMMARY).unlink()
    assert tiny_quant(moved)[0] == 0


def test_annotated_bam_rerun_hashes_existing_target_once(tmp_path, tiny_quant, monkeypatch):
    out = tmp_path / "run"
    ann = tmp_path / "annotated.bam"
    assert tiny_quant(out, ann)[0] == 0

    hashed: list[Path] = []
    real_sha = outputs.file_sha256

    def count_sha(path: Path) -> str:
        hashed.append(outputs.destination_path(path))
        return real_sha(path)

    monkeypatch.setattr(outputs, "file_sha256", count_sha)
    assert tiny_quant(out, ann)[0] == 0

    target_dest = outputs.destination_path(ann)
    assert hashed.count(target_dest) == 1, f"expected 1 hash of existing BAM, got {hashed}"
