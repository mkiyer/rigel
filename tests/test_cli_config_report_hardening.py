"""Regression tests for CLI/config validation, output contracts, HTML report escaping/rendering,
and non-capture calibration length-law edge cases."""

from __future__ import annotations

import json
import os
import re
import stat
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd
import pysam
import pytest

from rigel import cli, outputs, quant_writer
from rigel.calibration.fl import own_count_law
from rigel.calibration.shared_length_law import geometric_path, size_biased
from rigel.config import (
    BamScanConfig,
    CalibrationConfig,
    EMConfig,
    IndexConfig,
    PipelineConfig,
)
from rigel.report.build import build_report
from rigel.report.html import _json_for_script, read_asset, render_html
from rigel.report.model import build_view_model
from rigel.report.specs import genome_track_spec
from rigel.report.substrate import load_substrate

# ---------------------------------------------------------------------------
# 1. Config / YAML type-validation bypasses
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "make",
    [
        lambda: PipelineConfig(emit_locus_stats="false"),
        lambda: PipelineConfig(second_pass_seed=True),
        lambda: PipelineConfig(annotated_bam_path=123),
        lambda: EMConfig(seed=True),
        lambda: EMConfig(iterations=True),
        lambda: EMConfig(n_threads=False),
        lambda: EMConfig(convergence_delta="1e-6"),
        lambda: BamScanConfig(total_threads="1"),
        lambda: BamScanConfig(bgzf_threads="1"),
        lambda: BamScanConfig(fragments_per_chunk="100"),
        lambda: BamScanConfig(read_name_batch_size="64"),
        lambda: BamScanConfig(buffer_size_bytes="1024"),
        lambda: BamScanConfig(intron_overhang_tolerance="3"),
        lambda: BamScanConfig(spill_dir=123),
        lambda: BamScanConfig(sj_strand_tag=["XS", 1]),
        lambda: CalibrationConfig(n_threads="2"),
        lambda: CalibrationConfig(calib_refit_iters=1.5),
        lambda: CalibrationConfig(sweep_block_slots="100"),
        lambda: CalibrationConfig(intron_departure_prior="0.5"),
        lambda: CalibrationConfig(sweep_logodds_window="10.0"),
        lambda: CalibrationConfig(sweep_logodds_step="0.2"),
        lambda: IndexConfig(end_tolerance="20"),
        lambda: IndexConfig(end_tolerance=1.5),
        lambda: IndexConfig(write_tsv="false"),
        lambda: IndexConfig(collapse_duplicate_transcripts="false"),
    ],
)
def test_config_rejects_wrong_types_before_comparisons(make):
    with pytest.raises(TypeError):
        make()


@pytest.mark.parametrize(
    "yaml_body",
    [
        'tsv: "false"\n',
        'emit_locus_stats: "false"\n',
        'include_multimap: "false"\n',
        'keep_duplicates: "false"\n',
    ],
)
def test_quant_yaml_rejects_string_booleans(tmp_path, yaml_body):
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(yaml_body)
    args = cli.build_parser().parse_args(["quant", "--config", str(cfg)])
    with pytest.raises(TypeError, match="must be true or false"):
        cli.resolve_quant_args(args)


@pytest.mark.parametrize(
    "yaml_body",
    [
        'no_mappability: "false"\n',
        'no_tsv: "false"\n',
        'collapse_duplicate_transcripts: "false"\n',
    ],
)
def test_index_yaml_rejects_string_booleans_and_exits_cleanly(tmp_path, yaml_body):
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(yaml_body)
    args = cli.build_parser().parse_args(["index", "--config", str(cfg)])
    with pytest.raises(TypeError, match="must be true or false"):
        cli.resolve_index_args(args)

    args2 = cli.build_parser().parse_args(["index", "--config", str(cfg)])
    with pytest.raises(SystemExit) as exited:
        cli.index_command(args2)
    assert str(exited.value.code).startswith("Error: ")


def test_index_command_catches_type_error_from_index_config_but_not_internal_build_bugs(tmp_path):
    from _index_builder import MINI_GTF, write_fasta

    from rigel.index import TranscriptIndex

    fasta = write_fasta(tmp_path / "genome.fa", {"chr1": 2000})
    gtf = tmp_path / "test.gtf"
    gtf.write_text(MINI_GTF)
    cfg = tmp_path / "idx.yaml"
    cfg.write_text(
        f"fasta: {fasta}\ngtf: {gtf}\noutput_dir: {tmp_path / 'idx'}\n"
        "no_mappability: true\nend_tolerance: 1.5\n"
    )
    args = cli.build_parser().parse_args(["index", "--config", str(cfg)])
    with pytest.raises(SystemExit) as exited:
        cli.index_command(args)
    assert str(exited.value.code).startswith("Error: ")
    assert not (tmp_path / "idx").exists()

    # An internal TypeError raised inside TranscriptIndex.build must propagate, not be masked
    ok_args = cli.build_parser().parse_args(
        [
            "index",
            "--fasta",
            str(fasta),
            "--gtf",
            str(gtf),
            "-o",
            str(tmp_path / "idx2"),
            "--no-mappability",
        ]
    )
    with (
        patch.object(TranscriptIndex, "build", side_effect=TypeError("internal build bug")),
        pytest.raises(TypeError, match="internal build bug"),
    ):
        cli.index_command(ok_args)


@pytest.mark.parametrize(
    "body", ["sj_strand_tag: []\n", 'sj_strand_tag: ""\n', 'sj_strand_tag: [""]\n']
)
def test_empty_sj_strand_tag_in_yaml_is_rejected(tmp_path, body):
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(body)
    args = cli.build_parser().parse_args(
        ["quant", "--bam", "x.bam", "--index", "idx", "-o", "out", "--config", str(cfg)]
    )
    cli.resolve_quant_args(args)
    with pytest.raises(ValueError, match="sj_strand_tag"):
        cli.build_pipeline_config(args)


@pytest.mark.parametrize("spec", [[], (), "", [""], ("",)])
def test_bam_scan_config_rejects_empty_list_or_empty_string_sj_tag(spec):
    with pytest.raises(ValueError, match="sj_strand_tag"):
        BamScanConfig(sj_strand_tag=spec)


def test_sim_command_catches_missing_file_and_malformed_yaml(tmp_path):
    out = tmp_path / "sim_out"
    missing_args = cli.build_parser().parse_args(
        ["sim", "--config", str(tmp_path / "does_not_exist.yaml"), "-o", str(out)]
    )
    with pytest.raises(SystemExit) as exited:
        cli.sim_command(missing_args)
    assert str(exited.value.code).startswith("Error: ")
    assert not out.exists()

    bad = tmp_path / "bad.yaml"
    bad.write_text("genes: [unclosed\n")
    bad_args = cli.build_parser().parse_args(["sim", "--config", str(bad), "-o", str(out)])
    with pytest.raises(SystemExit) as exited:
        cli.sim_command(bad_args)
    assert str(exited.value.code).startswith("Error: ")
    assert "not valid YAML" in str(exited.value.code)
    assert not out.exists()


# ---------------------------------------------------------------------------
# 2. CLI & output-contract gaps
# ---------------------------------------------------------------------------


def test_quant_defers_output_dir_creation_until_after_preflight(tmp_path):
    bam = tmp_path / "in.bam"
    bam.write_bytes(b"")
    index = tmp_path / "empty_index"
    index.mkdir()
    out = tmp_path / "deferred_out"

    # Bad config fails before mkdir
    args = cli.build_parser().parse_args(
        ["quant", "--bam", str(bam), "--index", str(index), "-o", str(out), "--seed", "-1"]
    )
    with pytest.raises(SystemExit):
        cli.quant_command(args)
    assert not out.exists()

    # Bad index fails before mkdir
    args = cli.build_parser().parse_args(
        ["quant", "--bam", str(bam), "--index", str(index), "-o", str(out)]
    )
    with pytest.raises(SystemExit) as exited:
        cli.quant_command(args)
    assert str(exited.value.code).startswith("Error: Index at")
    assert not out.exists()


def test_annotated_bam_refuses_existing_directory(tmp_path):
    bam = tmp_path / "in.bam"
    bam.write_bytes(b"")
    index = tmp_path / "idx"
    index.mkdir()
    target_dir = tmp_path / "existing_dir"
    target_dir.mkdir()
    out = tmp_path / "out"

    args = cli.build_parser().parse_args(
        [
            "quant",
            "--bam",
            str(bam),
            "--index",
            str(index),
            "-o",
            str(out),
            "--annotated-bam",
            str(target_dir),
        ]
    )
    with pytest.raises(SystemExit) as exited:
        cli.quant_command(args)
    assert "is a directory" in str(exited.value.code)
    assert not out.exists()

    # Also refuse --annotated-bam pointing at the not-yet-created output_dir itself
    new_out = tmp_path / "new_out"
    same_as_out = cli.build_parser().parse_args(
        [
            "quant",
            "--bam",
            str(bam),
            "--index",
            str(index),
            "-o",
            str(new_out),
            "--annotated-bam",
            str(new_out),
        ]
    )
    with pytest.raises(SystemExit) as exited:
        cli.quant_command(same_as_out)
    assert "is a directory" in str(exited.value.code)
    assert not new_out.exists()


def test_annotated_bam_allowed_inside_not_yet_created_output_dir(tmp_path):
    from _two_genes import three_pairs, two_gene_index

    index = two_gene_index(tmp_path)
    reads = tmp_path / "reads.bam"
    three_pairs(reads, 0)
    out = tmp_path / "brand_new_out"
    ann = out / "annotated.bam"

    args = cli.build_parser().parse_args(
        [
            "quant",
            "--bam",
            str(reads),
            "--index",
            str(index.index_dir),
            "-o",
            str(out),
            "--threads",
            "1",
            "--annotated-bam",
            str(ann),
        ]
    )
    assert cli.quant_command(args) == 0
    assert ann.is_file()
    assert (out / "summary.json").is_file()


def test_report_html_is_managed_and_retired_on_quant_rerun(tmp_path):
    from _two_genes import three_pairs, two_gene_index

    index = two_gene_index(tmp_path)
    reads = tmp_path / "reads.bam"
    out = tmp_path / "results"
    three_pairs(reads, 0)
    argv = [
        "quant",
        "--bam",
        str(reads),
        "--index",
        str(index.index_dir),
        "-o",
        str(out),
        "--threads",
        "1",
    ]
    assert cli.quant_command(cli.build_parser().parse_args(argv)) == 0
    report = build_report(out)
    assert report == out / outputs.REPORT and report.is_file()
    assert out / outputs.REPORT in outputs.managed_paths(out)

    # Rerunning quant removes the stale report.html from the earlier run
    assert cli.quant_command(cli.build_parser().parse_args(argv)) == 0
    assert not report.exists()


def test_outputs_publish_uses_unique_temp_files_and_cleans_up_on_error(tmp_path):
    target = tmp_path / "shared.txt"
    seen_temps: list[Path] = []
    lock = threading.Lock()
    barrier = threading.Barrier(4)

    def worker(i: int) -> None:
        def writer(p: Path) -> None:
            with lock:
                seen_temps.append(p)
            barrier.wait(timeout=5)
            p.write_text(f"payload-{i}")

        outputs.publish(target, writer)

    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(worker, i) for i in range(4)]
        for fut in futures:
            fut.result()

    assert len(set(seen_temps)) == 4
    assert target.read_text().startswith("payload-")
    assert [p.name for p in tmp_path.iterdir()] == ["shared.txt"]

    # Error cleanup leaves no stray temp sibling behind
    def failing(p: Path) -> None:
        p.write_text("partial")
        raise RuntimeError("boom")

    with pytest.raises(RuntimeError, match="boom"):
        outputs.publish(target, failing)
    assert [p.name for p in tmp_path.iterdir()] == ["shared.txt"]

    # Published file respects process umask (not hardcoded 0o600)
    perm_target = tmp_path / "umask_check.txt"
    old_umask = os.umask(0o022)
    try:
        outputs.publish(perm_target, lambda p: p.write_text("readable"))
    finally:
        os.umask(old_umask)
    assert stat.S_IMODE(perm_target.stat().st_mode) == 0o644


def test_observable_genome_summary_handles_manifest_and_none_index_dir(tmp_path):
    # Case 1: in-memory index with manifest=None and index_dir=None
    in_memory = SimpleNamespace(
        index_dir=None,
        unobservable_df=pd.DataFrame({"ref": ["chr1"], "start": [0], "end": [10]}),
        ref_lengths={"chr1": 100},
    )
    obs = quant_writer.observable_genome_summary(in_memory)
    assert obs["rule"] is None
    assert obs["read_length"] is None
    assert obs["store"] is None
    assert obs["observable_bases"] == 90
    assert obs["unobservable_bases"] == 10

    # Case 2: index carries manifest attribute directly (no disk read needed)
    with_manifest = SimpleNamespace(
        index_dir=None,
        manifest={"observable": {"rule": "n_runs", "read_length": None}},
        unobservable_df=None,
        ref_lengths={"chr1": 50},
    )
    obs2 = quant_writer.observable_genome_summary(with_manifest)
    assert obs2["rule"] == "n_runs"
    assert obs2["observable_bases"] == 50

    # Case 3: falls back to reading manifest.json from index_dir when manifest attr absent
    (tmp_path / "manifest.json").write_text(
        json.dumps({"observable": {"rule": "n_runs", "read_length": 100}})
    )
    from_disk = SimpleNamespace(
        index_dir=tmp_path,
        unobservable_df=None,
        ref_lengths={"chr1": 40},
    )
    obs3 = quant_writer.observable_genome_summary(from_disk)
    assert obs3["rule"] == "n_runs"
    assert obs3["read_length"] == 100


def test_write_quant_outputs_refuses_nan_in_summary_json(tmp_path):
    from _two_genes import three_pairs, two_gene_index

    from rigel.pipeline import run_pipeline

    index = two_gene_index(tmp_path)
    reads = tmp_path / "reads.bam"
    three_pairs(reads, 0)
    pr = run_pipeline(reads, index, config=PipelineConfig(em=EMConfig(n_threads=1)))
    out = tmp_path / "out"
    out.mkdir()
    args = cli.build_parser().parse_args(
        ["quant", "--bam", str(reads), "--index", str(index.index_dir), "-o", str(out)]
    )
    cli.resolve_quant_args(args)

    real_summary = quant_writer._summary

    def poisoned(*a, **kw):
        s = real_summary(*a, **kw)
        s["calibration"]["gdna_density_global"] = float("nan")
        return s

    with (
        patch.object(quant_writer, "_summary", side_effect=poisoned),
        pytest.raises(ValueError, match="Out of range float"),
    ):
        cli.write_quant_outputs(pr, index, out, args)
    assert not (out / "summary.json").exists()


# ---------------------------------------------------------------------------
# 3. HTML report escaping & rendering defects
# ---------------------------------------------------------------------------


def test_render_html_escapes_version_and_schema_and_script_json():
    model = {
        "meta": {
            "version": '1.0"><script>alert(1)</script>',
            "schema_version": "11<!--bad-->",
            "sample": "S<!--comment--></script>",
        }
    }
    html = render_html(model, charts={}, title="QC")
    assert "<script>alert(1)</script>" not in html
    assert "1.0&quot;&gt;&lt;script&gt;alert(1)&lt;/script&gt;" in html
    assert "report/11&lt;!--bad--&gt;" in html

    raw_json = _json_for_script({"a": "<!--x--></script>&\u2028\u2029"})
    assert "<!--" not in raw_json
    assert "</script>" not in raw_json
    assert "<" not in raw_json and ">" not in raw_json and "&" not in raw_json
    assert "\u2028" not in raw_json and "\u2029" not in raw_json
    assert json.loads(raw_json) == {"a": "<!--x--></script>&\u2028\u2029"}


def test_report_js_hardening_guards():
    js = read_asset("report.js")
    # Chart error uses textContent, never raw ${e} in innerHTML
    assert "chart error: ${e}</div>" not in js
    assert "err.textContent = `chart error: ${e}`" in js
    # No unescaped ${fmtValue(...)} inside innerHTML templates
    assert "${fmtValue(" not in js
    # Single-slice 100% donut draws a full ring instead of a degenerate 0-length arc
    assert "frac >= 1 - 1e-9" in js
    assert "fullRing" in js
    # Times formatting preserves 1 decimal below 10 (e.g. 1.4x instead of 1x)
    m = re.search(r'case "times":\s*return ([^;]+);', js)
    assert m is not None
    assert "toFixed(1)" in m.group(1)


def test_genome_track_spec_uses_numeric_width_inside_facet():
    import vl_convert as vlc

    def _track(n_refs: int) -> pd.DataFrame:
        refs = [f"chr{i}" for i in range(1, n_refs + 1)]
        return pd.DataFrame(
            {
                "ref": pd.Categorical(refs),
                "start": [0] * n_refs,
                "end": [10_000] * n_refs,
                "count_gdna": [10.0] * n_refs,
                "count_rna": [5.0] * n_refs,
                "gdna_density": [0.001] * n_refs,
                "fraction_gdna": [0.5] * n_refs,
            }
        )

    for n_refs, expected_cols in ((2, 1), (5, 2)):
        spec = genome_track_spec(_track(n_refs))
        assert spec is not None
        assert spec["columns"] == expected_cols
        width = spec["spec"]["width"]
        assert isinstance(width, (int, float)) and width > 200
        compiled = vlc.vegalite_to_vega(spec)
        assert compiled is not None


def test_gene_table_renders_missing_name_and_type_as_empty_string(tmp_path):
    from test_report import _write_substrate

    d = _write_substrate(tmp_path / "run")
    gq = pd.read_feather(d / "gene_quant.feather")
    gq.loc[0, "gene_name"] = None
    gq.loc[1, "gene_name"] = float("nan")
    gq.loc[2, "gene_type"] = None
    gq.to_feather(d / "gene_quant.feather")

    vm = build_view_model(load_substrate(d))
    rows = {r[1]: r for r in vm["genes"]["rows"]}
    assert rows["ENSG00000"][0] == ""
    assert rows["ENSG00001"][0] == ""
    assert rows["ENSG00002"][2] == ""
    for row in vm["genes"]["rows"]:
        assert "nan" not in (row[0], row[2])
        assert "None" not in (row[0], row[2])


# ---------------------------------------------------------------------------
# 4. Non-capture calibration edge cases
# ---------------------------------------------------------------------------


def test_geometric_path_handles_disjoint_and_zero_support():
    r = np.array([0.0, 0.4, 0.6, 0.0, 0.0])
    g = np.array([0.0, 0.0, 0.0, 0.2, 0.8])
    for w in (0.1, 0.5, 0.9):
        mid = geometric_path(r, g, w)
        assert np.all(np.isfinite(mid))
        assert mid.sum() == pytest.approx(1.0)
        assert np.all(mid[(r > 0) | (g > 0)] > 0.0)
        assert np.all(mid[(r == 0) & (g == 0)] == 0.0)
        np.testing.assert_allclose(mid, (1.0 - w) * r + w * g)

    # All-zero inputs stay finite without NaN
    zeros = np.zeros(5)
    out = geometric_path(zeros, zeros, 0.5)
    np.testing.assert_array_equal(out, zeros)

    # size_biased on zero-mean law does not divide by zero
    spike0 = np.array([1.0, 0.0, 0.0])
    np.testing.assert_array_equal(size_biased(spike0, 0.5), spike0)


def test_own_count_law_handles_all_false_live_and_mu_underflow():
    anchor = np.array([0.0, 0.2, 0.5, 0.3, 0.0])
    raw = np.array([0.0, 5.0, 10.0, 5.0, 0.0])

    # All-zero selection -> live is all False -> clean fallback to anchor
    law, var, step = own_count_law(raw, np.zeros_like(anchor), anchor)
    np.testing.assert_array_equal(law, anchor)
    np.testing.assert_array_equal(var, np.zeros_like(anchor))
    assert step == 0.0

    # Counts only where selection is 0 while other bins are live -> clean fallback
    raw_dark = np.array([0.0, 5.0, 0.0, 0.0, 0.0])
    sel_partial = np.array([0.0, 0.0, 1.0, 1.0, 0.0])
    law2, var2, step2 = own_count_law(raw_dark, sel_partial, anchor)
    np.testing.assert_array_equal(law2, anchor)
    np.testing.assert_array_equal(var2, np.zeros_like(anchor))
    assert step2 == 0.0

    # Tiny selection scale (would underflow raw multiplication) matches scale=1
    raw_shifted = np.array([0.0, 200.0, 50.0, 10.0, 0.0])
    law_ref, var_ref, _ = own_count_law(raw_shifted, np.ones_like(anchor), anchor)
    law_tiny, var_tiny, _ = own_count_law(raw_shifted, np.full_like(anchor, 1e-300), anchor)
    np.testing.assert_allclose(law_tiny, law_ref, rtol=1e-6, atol=1e-12)
    np.testing.assert_allclose(var_tiny, var_ref, rtol=1e-5, atol=1e-12)

    # Wide selection dynamic range (> 1e308 span) computes log_exposure without log(0)
    wide_sel = np.array([0.0, 1e-200, 1.0, 1e200, 0.0])
    with np.errstate(divide="raise", invalid="raise"):
        law_wide, var_wide, _ = own_count_law(raw, wide_sel, anchor)
    assert np.all(np.isfinite(law_wide)) and law_wide.sum() == pytest.approx(1.0)
    assert np.all(np.isfinite(var_wide)) and np.all(var_wide >= 0.0)

    # Underflowing count total (mu << 1/step) does not crash cholesky_banded
    raw_tiny = np.array([0.0, 1e-300, 2e-300, 1e-300, 0.0])
    law3, var3, _ = own_count_law(raw_tiny, np.ones_like(anchor), anchor)
    assert np.all(np.isfinite(law3)) and law3.sum() == pytest.approx(1.0)
    assert np.all(np.isfinite(var3)) and np.all(var3 >= 0.0)


# ---------------------------------------------------------------------------
# 5. Zero-fragment BAMs stay green and emit strict JSON
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("with_unmapped_record", [False, True], ids=["header-only", "all-unmapped"])
def test_zero_fragment_bam_exits_cleanly_with_strict_json(tmp_path, with_unmapped_record):
    from _two_genes import two_gene_index

    index = two_gene_index(tmp_path)
    bam = tmp_path / "empty.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "queryname"},
        "SQ": [{"SN": ref, "LN": length} for ref, length in index.ref_lengths.items()],
    }
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out_bam:
        if with_unmapped_record:
            rec = pysam.AlignedSegment(out_bam.header)
            rec.query_name = "u1"
            rec.query_sequence = "A" * 100
            rec.flag = 0x1 | 0x4 | 0x8 | 0x40
            rec.query_qualities = pysam.qualitystring_to_array("I" * 100)
            out_bam.write(rec)

    out = tmp_path / "quant_out"
    args = cli.build_parser().parse_args(
        [
            "quant",
            "--bam",
            str(bam),
            "--index",
            str(index.index_dir),
            "-o",
            str(out),
            "--threads",
            "1",
        ]
    )
    assert cli.quant_command(args) == 0
    summary = json.loads((out / "summary.json").read_text())
    assert summary["fragment_stats"]["total"] == 0
    # Strict JSON round-trip and report build both succeed
    json.dumps(summary, allow_nan=False)
    assert build_report(out).is_file()


def test_annotated_bam_refuses_future_parent_before_creating_outputs(tmp_path):
    from _two_genes import three_pairs, two_gene_index

    index = two_gene_index(tmp_path)
    reads = tmp_path / "reads.bam"
    three_pairs(reads, 0)
    target = tmp_path / "new-parent"
    out = target / "run"
    args = cli.build_parser().parse_args(
        [
            "quant",
            "--bam",
            str(reads),
            "--index",
            str(index.index_dir),
            "-o",
            str(out),
            "--threads",
            "1",
            "--annotated-bam",
            str(target),
        ]
    )
    with pytest.raises(SystemExit, match="is a directory"):
        cli.quant_command(args)
    assert not target.exists()


def test_atomic_replacement_preserves_private_permissions(tmp_path):
    target = tmp_path / "private.html"
    target.write_text("old")
    target.chmod(0o600)
    mask = os.umask(0o022)
    try:

        def write(path):
            assert path.stat().st_mode & 0o077 == 0
            path.write_text("new")

        outputs.publish(target, write)
        assert target.stat().st_mode & 0o777 == 0o600
    finally:
        os.umask(mask)


def test_report_cannot_replace_its_source_summary(tmp_path):
    from _two_genes import three_pairs, two_gene_index

    index = two_gene_index(tmp_path)
    reads = tmp_path / "reads.bam"
    three_pairs(reads, 0)
    out = tmp_path / "out"
    args = cli.build_parser().parse_args(
        [
            "quant",
            "--bam",
            str(reads),
            "--index",
            str(index.index_dir),
            "-o",
            str(out),
            "--threads",
            "1",
        ]
    )
    assert cli.quant_command(args) == 0
    summary = out / "summary.json"
    before = summary.read_bytes()
    dest = tmp_path / "report-destination"
    dest.symlink_to(summary)
    for target in (summary, dest):
        args = cli.build_parser().parse_args(["report", str(out), "-o", str(target)])
        assert cli.report_command(args) == 1
        assert summary.read_bytes() == before
