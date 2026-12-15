"""Regression tests for output identity, config replay, input protection, permission preservation,
output-directory locking under concurrent writers/readers/crashes, and full-precision capture weight."""

from __future__ import annotations

import errno
import json
import os
import signal
import stat
import subprocess
import sys
import textwrap
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Event
from types import SimpleNamespace
from unittest.mock import patch

import pandas as pd
import pytest
import yaml
from _two_genes import three_pairs, two_gene_index

from rigel import cli, outputs, quant_writer
from rigel.report import build as report_build
from rigel.report.build import build_report
from rigel.report.html import read_asset
from rigel.report.model import build_view_model
from rigel.report.substrate import SubstrateError, load_substrate


def _quant(*args) -> int:
    return cli.quant_command(cli.build_parser().parse_args(["quant", *map(str, args)]))


def _gene_counts(out: Path) -> dict[str, float]:
    df = pd.read_feather(out / "gene_quant.feather")
    return dict(zip(df["gene_id"].tolist(), df["count"].astype(float).tolist()))


def _summary_bam_stem(out: Path) -> str:
    summary = json.loads((out / "summary.json").read_text())
    return Path(summary["command"]["arguments"]["bam_file"]).stem


# ---------------------------------------------------------------------------
# Finding A: Output identity, replay, input protection & permission preservation
# ---------------------------------------------------------------------------


def test_symlink_leaf_annotated_bam_is_refused_and_referent_preserved(tmp_path):
    """A final-component symlink for --annotated-bam is refused before index load or cleanup,
    leaving both the symlink and its referent untouched."""
    two_gene_index(tmp_path)
    bam = tmp_path / "a.bam"
    three_pairs(bam, 0)
    out = tmp_path / "out"
    target = tmp_path / "other.bam"
    target.write_bytes(b"other contents")
    link = tmp_path / "link.bam"
    link.symlink_to(target)

    with pytest.raises(SystemExit, match="symbolic link"):
        _quant(
            "--bam",
            bam,
            "--index",
            tmp_path / "index",
            "--threads",
            1,
            "-o",
            out,
            "--annotated-bam",
            link,
        )
    assert link.is_symlink()
    assert target.read_bytes() == b"other contents"
    assert not out.exists()

    # Dangling final-component symlink is refused too.
    dangling = tmp_path / "dangling.bam"
    dangling.symlink_to(tmp_path / "missing.bam")
    with pytest.raises(SystemExit, match="symbolic link"):
        _quant(
            "--bam",
            bam,
            "--index",
            tmp_path / "index",
            "--threads",
            1,
            "-o",
            out,
            "--annotated-bam",
            dangling,
        )
    assert dangling.is_symlink()
    assert not out.exists()


def test_write_config_yaml_resolves_only_parent_for_annotated_bam(tmp_path, monkeypatch):
    """Even called directly, write_config_yaml resolves only parent directories for annotated_bam
    and never redirects replay through a final-component symlink to its referent."""
    real_dir = tmp_path / "real_dir"
    real_dir.mkdir()
    sym_dir = tmp_path / "sym_dir"
    sym_dir.symlink_to(real_dir)

    sentinel = tmp_path / "sentinel.bam"
    sentinel.write_bytes(b"sentinel")
    leaf_link = sym_dir / "link.bam"
    leaf_link.symlink_to(sentinel)

    monkeypatch.chdir(tmp_path)
    args = cli.build_parser().parse_args(
        [
            "quant",
            "--bam",
            "in.bam",
            "--index",
            "idx",
            "-o",
            "out",
            "--annotated-bam",
            "sym_dir/link.bam",
        ]
    )
    cli.resolve_quant_args(args)
    staging = tmp_path / ".config.yaml.deadbeef1234.tmp"
    published = tmp_path / "config.yaml"
    cli.write_config_yaml(staging, args, published_path=published)

    text = staging.read_text()
    data = yaml.safe_load(text)
    assert data["quant"]["annotated_bam"] == str(real_dir.resolve() / "link.bam")
    assert str(sentinel.resolve()) not in text
    rerun_line = next(line for line in text.splitlines() if "--config" in line)
    assert rerun_line.strip() == "#   rigel quant --config config.yaml"
    assert ".tmp" not in rerun_line


def test_outputs_publish_refuses_symlink_leaf(tmp_path):
    """outputs.publish refuses a final-component symlink directly (defense in depth)."""
    sentinel = tmp_path / "sentinel.txt"
    sentinel.write_text("keep")
    link = tmp_path / "link.txt"
    link.symlink_to(sentinel)

    with pytest.raises(OSError) as excinfo:
        outputs.publish(link, lambda p: p.write_text("overwrite"))
    assert excinfo.value.errno == errno.ELOOP
    assert link.is_symlink()
    assert sentinel.read_text() == "keep"


def test_config_yaml_comment_and_symlinked_parent_replay(tmp_path, monkeypatch):
    """config.yaml emits the published filename (never a .tmp staging name), supports symlinked
    parent directories and relative paths for replay from any CWD."""
    two_gene_index(tmp_path)
    bam = tmp_path / "a.bam"
    three_pairs(bam, 0)
    out = tmp_path / "out"
    real_ann_dir = tmp_path / "real_ann"
    real_ann_dir.mkdir()
    sym_ann_dir = tmp_path / "sym_ann"
    sym_ann_dir.symlink_to(real_ann_dir)

    monkeypatch.chdir(tmp_path)
    rc = _quant("--bam", "a.bam", "--index", "index", "--threads", 1, "-o", "out")
    assert rc == 0

    config_path = out / "config.yaml"
    text = config_path.read_text()
    rerun_line = next(line for line in text.splitlines() if "--config" in line)
    assert rerun_line.strip() == "#   rigel quant --config config.yaml"
    assert ".tmp" not in text

    # Verify symlinked parent directory resolves cleanly on config serialization.
    args = cli.build_parser().parse_args(
        [
            "quant",
            "--bam",
            "a.bam",
            "--index",
            "index",
            "-o",
            "out",
            "--annotated-bam",
            "sym_ann/tagged.bam",
        ]
    )
    cli.resolve_quant_args(args)
    cli.write_config_yaml(tmp_path / "check.yaml", args)
    saved = yaml.safe_load((tmp_path / "check.yaml").read_text())
    assert saved["quant"]["annotated_bam"] == str(real_ann_dir.resolve() / "tagged.bam")

    # Replay from a different working directory using out/config.yaml succeeds cleanly.
    other_cwd = tmp_path / "elsewhere"
    other_cwd.mkdir()
    monkeypatch.chdir(other_cwd)
    assert _quant("--config", config_path) == 0
    assert (out / "summary.json").is_file()

    # Replay through a symlinked parent of output_dir also succeeds.
    out_link = tmp_path / "out_link"
    out_link.symlink_to(out)
    assert _quant("--config", out_link / "config.yaml") == 0


def test_cli_quant_rerun_preserves_restrictive_permissions(tmp_path):
    """CLI-level regression for 0600 -> 0644 permission loss after outputs.begin_run unlinks prior files."""
    two_gene_index(tmp_path)
    bam = tmp_path / "a.bam"
    three_pairs(bam, 0)
    out = tmp_path / "out"
    assert (
        _quant("--bam", bam, "--index", tmp_path / "index", "--threads", 1, "-o", out, "--tsv") == 0
    )

    private_paths = [
        out / "summary.json",
        out / "config.yaml",
        out / "quant.feather",
        out / "gene_quant.feather",
        out / "quant.tsv",
        out / "calibration_track.bedgraph",
    ]
    for p in private_paths:
        p.chmod(0o600)
    group_path = out / "loci.feather"
    group_path.chmod(0o640)

    old_umask = os.umask(0o022)
    try:
        assert _quant("--config", out / "config.yaml") == 0
    finally:
        os.umask(old_umask)

    for p in private_paths:
        assert stat.S_IMODE(p.stat().st_mode) == 0o600, f"{p.name} lost 0600 mode"
    assert stat.S_IMODE(group_path.stat().st_mode) == 0o640

    # Stricter umask must never loosen modes either.
    old_umask = os.umask(0o077)
    try:
        assert _quant("--config", out / "config.yaml") == 0
    finally:
        os.umask(old_umask)
    assert stat.S_IMODE(group_path.stat().st_mode) == 0o600


@pytest.mark.parametrize("alias_kind", ["same", "hardlink", "symlink"])
def test_quant_protects_source_config_from_annotated_bam(tmp_path, alias_kind):
    """--config settings.yaml with --annotated-bam pointing at settings.yaml (directly or via link)
    must be refused before cleanup, leaving settings.yaml intact."""
    two_gene_index(tmp_path)
    bam = tmp_path / "a.bam"
    three_pairs(bam, 0)
    out = tmp_path / "out"
    assert _quant("--bam", bam, "--index", tmp_path / "index", "--threads", 1, "-o", out) == 0
    prior_summary = (out / "summary.json").read_bytes()

    settings = tmp_path / "settings.yaml"
    settings.write_bytes((out / "config.yaml").read_bytes())
    original_bytes = settings.read_bytes()

    if alias_kind == "same":
        dest = settings
    elif alias_kind == "hardlink":
        dest = tmp_path / "settings_hard.bam"
        os.link(settings, dest)
    else:
        dest = tmp_path / "settings_sym.bam"
        dest.symlink_to(settings)

    with pytest.raises(SystemExit, match="a file this run reads or writes"):
        _quant("--config", settings, "--annotated-bam", dest)

    assert settings.read_bytes() == original_bytes
    assert not settings.read_bytes().startswith(b"\x1f\x8b")
    assert (out / "summary.json").read_bytes() == prior_summary


def test_quant_protects_index_dir_and_config_collision_with_managed_outputs(tmp_path):
    """Validate all inputs and outputs together before cleanup: -o inside index, --annotated-bam
    inside index, and --config colliding with a non-config managed output are all refused."""
    two_gene_index(tmp_path)
    bam = tmp_path / "a.bam"
    three_pairs(bam, 0)
    idx = tmp_path / "index"
    manifest_before = (idx / "manifest.json").read_bytes()

    # -o pointing at index_dir itself
    with pytest.raises(SystemExit, match="index directory"):
        _quant("--bam", bam, "--index", idx, "--threads", 1, "-o", idx)
    assert (idx / "manifest.json").read_bytes() == manifest_before

    # --annotated-bam pointing to a new path inside index_dir
    out = tmp_path / "out"
    with pytest.raises(SystemExit, match="inside"):
        _quant(
            "--bam",
            bam,
            "--index",
            idx,
            "--threads",
            1,
            "-o",
            out,
            "--annotated-bam",
            idx / "new.bam",
        )
    assert not out.exists()

    # --config colliding with another managed product (not out/config.yaml)
    out.mkdir()
    bad_cfg = out / "report.html"
    bad_cfg.write_text(f"bam_file: {bam}\nindex_dir: {idx}\noutput_dir: {out}\n")
    with pytest.raises(SystemExit, match="collides with --config"):
        _quant("--config", bad_cfg)
    assert bad_cfg.is_file()


def test_report_protects_inputs_annotated_bam_index_config_and_symlinks(tmp_path):
    """rigel report -o must refuse overwriting the input BAM, annotated BAM, source --config,
    index files (including manifest.json), hardlinks/symlinks to them, or leaf symlinks."""
    two_gene_index(tmp_path)
    bam = tmp_path / "input.bam"
    three_pairs(bam, 0)
    out = tmp_path / "out"
    tagged = tmp_path / "tagged.bam"
    settings = tmp_path / "settings.yaml"
    settings.write_text(
        f"bam_file: {bam}\nindex_dir: {tmp_path / 'index'}\noutput_dir: {out}\n"
        f"quant:\n  threads: 1\n  annotated_bam: {tagged}\n"
    )
    assert _quant("--config", settings) == 0
    assert tagged.is_file()

    manifest = tmp_path / "index" / "manifest.json"
    hard_bam = tmp_path / "hard_input.html"
    os.link(bam, hard_bam)
    sym_manifest = tmp_path / "sym_manifest.html"
    sym_manifest.symlink_to(manifest)
    unrelated = tmp_path / "unrelated.txt"
    unrelated.write_bytes(b"unrelated-sentinel")
    sym_unrelated = tmp_path / "sym_unrelated.html"
    sym_unrelated.symlink_to(unrelated)

    protected = [
        (tagged, tagged),
        (bam, bam),
        (manifest, manifest),
        (settings, settings),
        (hard_bam, bam),
        (sym_manifest, manifest),
        (sym_unrelated, unrelated),
        (tmp_path / "index" / "new_report.html", manifest),
    ]
    for dest, sentinel in protected:
        before = sentinel.read_bytes()
        args = cli.build_parser().parse_args(["report", str(out), "-o", str(dest)])
        assert cli.report_command(args) == 1, f"report unexpectedly overwrote {dest}"
        assert sentinel.read_bytes() == before
    assert sym_unrelated.is_symlink()
    assert not (tmp_path / "index" / "new_report.html").exists()

    # Symlinked parent directory with a concrete leaf filename IS allowed.
    real_rep_dir = tmp_path / "real_reports"
    real_rep_dir.mkdir()
    sym_rep_dir = tmp_path / "sym_reports"
    sym_rep_dir.symlink_to(real_rep_dir)
    dest_ok = sym_rep_dir / "qc.html"
    args = cli.build_parser().parse_args(["report", str(out), "-o", str(dest_ok)])
    assert cli.report_command(args) == 0
    assert (real_rep_dir / "qc.html").is_file()


def test_quant_annotated_bam_through_symlinked_parent_replays_cleanly(tmp_path, monkeypatch):
    """A concrete --annotated-bam inside a symlinked parent directory succeeds, records the
    parent-resolved path in config.yaml and summary.json, and replays cleanly from another CWD."""
    two_gene_index(tmp_path)
    bam = tmp_path / "a.bam"
    three_pairs(bam, 0)
    out = tmp_path / "out"
    real_dir = tmp_path / "real_ann"
    real_dir.mkdir()
    sym_dir = tmp_path / "sym_ann"
    sym_dir.symlink_to(real_dir)

    monkeypatch.chdir(tmp_path)
    assert (
        _quant(
            "--bam",
            "a.bam",
            "--index",
            "index",
            "--threads",
            1,
            "-o",
            "out",
            "--annotated-bam",
            "sym_ann/tagged.bam",
        )
        == 0
    )
    expected = str(real_dir.resolve() / "tagged.bam")
    assert (real_dir / "tagged.bam").is_file()
    saved = yaml.safe_load((out / "config.yaml").read_text())
    assert saved["quant"]["annotated_bam"] == expected
    summary = json.loads((out / "summary.json").read_text())
    assert summary["command"]["arguments"]["annotated_bam"] == expected

    other_cwd = tmp_path / "other_cwd"
    other_cwd.mkdir()
    monkeypatch.chdir(other_cwd)
    assert _quant("--config", out / "config.yaml") == 0
    assert (real_dir / "tagged.bam").is_file()


def test_exclusive_lock_spans_external_annotated_bam_pass(tmp_path):
    """The exclusive output-directory lock remains held through the optional annotated-BAM pass,
    so a concurrent writer targeting the same -o and external --annotated-bam cannot mix A's
    annotated BAM with B's tables/summary."""
    import pysam

    from rigel import annotate

    two_gene_index(tmp_path)
    a, b, out = tmp_path / "a.bam", tmp_path / "b.bam", tmp_path / "out"
    three_pairs(a, 0)
    three_pairs(b, 1000)
    tagged = tmp_path / "external_tagged.bam"
    opts = [
        "--index",
        tmp_path / "index",
        "--threads",
        1,
        "-o",
        out,
        "--annotated-bam",
        tagged,
    ]

    a_in_annotate = Event()
    b_entered_begin = Event()
    real_write_ann = annotate.write_annotated_bam
    real_begin_run = outputs.begin_run
    b_blocked_during_annotate: list[bool] = []

    def slow_annotate(*args, **kwargs):
        if not a_in_annotate.is_set():
            a_in_annotate.set()
            b_blocked_during_annotate.append(not b_entered_begin.wait(0.3))
        return real_write_ann(*args, **kwargs)

    def tracked_begin(output_dir):
        if a_in_annotate.is_set():
            b_entered_begin.set()
        return real_begin_run(output_dir)

    def run_b():
        assert a_in_annotate.wait(10)
        return _quant("--bam", b, *opts)

    with (
        patch.object(annotate, "write_annotated_bam", slow_annotate),
        patch.object(outputs, "begin_run", tracked_begin),
        ThreadPoolExecutor(max_workers=1) as pool,
    ):
        fut_b = pool.submit(run_b)
        assert _quant("--bam", a, *opts) == 0
        assert fut_b.result(timeout=20) == 0

    assert b_blocked_during_annotate == [True]
    # Both output_dir and external annotated BAM belong 100% to Sample B (gene B at offset 1000).
    assert _summary_bam_stem(out) == "b"
    assert _gene_counts(out) == {"A": pytest.approx(0.0), "B": pytest.approx(3.0)}
    with pysam.AlignmentFile(str(tagged), "rb") as fh:
        genes = {r.get_tag("ZG") for r in fh.fetch(until_eof=True) if r.has_tag("ZG")}
    assert genes == {"B"}


# ---------------------------------------------------------------------------
# Finding B: Output-directory locking (writer/writer, reader/writer, SIGKILL, external dests)
# ---------------------------------------------------------------------------


def test_persistent_run_lock_survives_cleanup_and_reader_reentry(tmp_path):
    lock = tmp_path / ".rigel.lock"
    # A reader can bootstrap an old complete output directory.
    (tmp_path / outputs.SUMMARY).write_text("{}")
    with outputs.shared_lock(tmp_path), outputs.shared_lock(tmp_path):
        original = lock.lstat()
        assert stat.S_ISREG(original.st_mode) and original.st_size == 0
        with pytest.raises(outputs.OutputLockError, match="locked"):
            with outputs.exclusive_lock(tmp_path):
                pytest.fail("reentrant writer acquired a shared lock")
    with outputs.exclusive_lock(tmp_path):
        outputs.begin_run(tmp_path)
        assert not (tmp_path / outputs.SUMMARY).exists()
    assert os.path.samestat(original, lock.lstat())


def test_run_lock_cannot_alias_an_input(tmp_path):
    lock = tmp_path / ".rigel.lock"
    lock.write_bytes(b"input")
    with pytest.raises(SystemExit, match="collides with input BAM"):
        cli._validate_quant_io(lock, tmp_path / "index", tmp_path)
    assert lock.read_bytes() == b"input"


@pytest.mark.parametrize("external", [True, False])
def test_no_destination_may_replace_a_run_lock(tmp_path, external):
    out = tmp_path / "out"
    out.mkdir()
    lock = (tmp_path if external else out) / ".rigel.lock"
    lock.touch()
    original = lock.lstat()
    with pytest.raises(SystemExit, match="reserved run lock"):
        cli._check_annotated_bam_target(lock, tmp_path / "in.bam", tmp_path / "index", out)
    with pytest.raises(SubstrateError, match="reserved run lock"):
        build_report(out, out_path=lock)
    assert os.path.samestat(original, lock.lstat()) and lock.read_bytes() == b""


@pytest.mark.parametrize("kind", ["hardlink", "symlink", "nonempty", "fifo"])
def test_invalid_run_lock_is_refused(tmp_path, kind):
    lock = tmp_path / ".rigel.lock"
    other = tmp_path / "other"
    other.touch()
    if kind == "hardlink":
        os.link(other, lock)
    elif kind == "symlink":
        lock.symlink_to(other)
    elif kind == "nonempty":
        lock.write_bytes(b"sentinel")
    else:
        os.mkfifo(lock)
    original = lock.lstat()
    with pytest.raises(outputs.OutputLockError, match="run lock|Run lock"):
        with outputs.exclusive_lock(tmp_path):
            pytest.fail("invalid lock accepted")
    assert os.path.samestat(original, lock.lstat())
    if kind == "nonempty":
        assert lock.read_bytes() == b"sentinel"


def test_run_lock_replacement_during_acquisition_is_refused(tmp_path):
    lock = tmp_path / ".rigel.lock"
    real_flock = outputs.fcntl.flock

    def replaced(fd, mode):
        real_flock(fd, mode)
        lock.unlink()
        lock.touch()

    with patch.object(outputs.fcntl, "flock", replaced):
        with pytest.raises(outputs.OutputLockError, match="replaced"):
            with outputs.exclusive_lock(tmp_path):
                pytest.fail("replaced lock accepted")
    with outputs.exclusive_lock(tmp_path):
        assert lock.exists()


def test_same_thread_interleaved_writer_cannot_mix_samples_or_deadlock(tmp_path):
    """Exact schedule from reproduce_outputs.py: calling a second writer inside _write_tables
    on the same thread must fail cleanly via OutputLockError instead of deadlocking or mixing."""
    two_gene_index(tmp_path)
    a, b, out = tmp_path / "a.bam", tmp_path / "b.bam", tmp_path / "out"
    three_pairs(a, 0)
    three_pairs(b, 1000)
    opts = ["--index", tmp_path / "index", "--threads", 1, "-o", out]

    write_original = quant_writer._write_tables
    inner_failed: list[str] = []

    def interleave(*args, **kwargs):
        tables = write_original(*args, **kwargs)
        with patch.object(quant_writer, "_write_tables", write_original):
            with pytest.raises(SystemExit) as excinfo:
                _quant("--bam", b, *opts)
            inner_failed.append(str(excinfo.value.code))
        return tables

    with patch.object(quant_writer, "_write_tables", interleave):
        assert _quant("--bam", a, *opts) == 0

    assert len(inner_failed) == 1
    assert "locked" in inner_failed[0].lower()
    # Outer A finished completely and unmixed: summary names a.bam and counts match A=3, B=0.
    assert _summary_bam_stem(out) == "a"
    counts = _gene_counts(out)
    assert counts["A"] == pytest.approx(3.0)
    assert counts["B"] == pytest.approx(0.0)


def test_concurrent_writers_in_threads_serialize_without_sample_mixing(tmp_path):
    """Two concurrent writers targeting the same output_dir serialize cleanly under the exclusive lock:
    writer B cannot enter begin_run while writer A is between _write_tables and summary.json."""
    two_gene_index(tmp_path)
    a, b, out = tmp_path / "a.bam", tmp_path / "b.bam", tmp_path / "out"
    three_pairs(a, 0)
    three_pairs(b, 1000)
    opts = ["--index", tmp_path / "index", "--threads", 1, "-o", out]

    a_wrote_tables = Event()
    b_entered_begin = Event()
    a_can_finish = Event()
    real_write_tables = quant_writer._write_tables
    real_begin_run = outputs.begin_run
    b_blocked_during_a = []

    def tracked_write_tables(estimator, index, output_dir, tsv, *, prior_modes=None):
        tables = real_write_tables(estimator, index, output_dir, tsv, prior_modes=prior_modes)
        if not a_wrote_tables.is_set():
            a_wrote_tables.set()
            # Give B plenty of time to try to enter begin_run while A holds LOCK_EX.
            b_blocked_during_a.append(not b_entered_begin.wait(0.3))
            a_can_finish.wait(5)
        return tables

    def tracked_begin_run(output_dir):
        if a_wrote_tables.is_set():
            b_entered_begin.set()
        return real_begin_run(output_dir)

    def run_b():
        assert a_wrote_tables.wait(10)
        a_can_finish.set()
        return _quant("--bam", b, *opts)

    with (
        patch.object(quant_writer, "_write_tables", tracked_write_tables),
        patch.object(outputs, "begin_run", tracked_begin_run),
        ThreadPoolExecutor(max_workers=1) as pool,
    ):
        fut_b = pool.submit(run_b)
        assert _quant("--bam", a, *opts) == 0
        assert fut_b.result(timeout=20) == 0

    assert b_blocked_during_a == [True]
    # Final output is 100% generation B (consistent summary + counts + export).
    assert _summary_bam_stem(out) == "b"
    counts = _gene_counts(out)
    assert counts["A"] == pytest.approx(0.0)
    assert counts["B"] == pytest.approx(3.0)
    assert cli.export_command(cli.build_parser().parse_args(["export", str(out), "-f", "tsv"])) == 0


def test_concurrent_reader_keeps_one_generation_during_quant_rerun(tmp_path):
    """A reader (rigel report / load_substrate, including external -o) holds a shared lock across
    reading summary.json and all tables so a concurrent writer cannot mix A's metadata with B's tables."""
    two_gene_index(tmp_path)
    a, b, out = tmp_path / "a.bam", tmp_path / "b.bam", tmp_path / "out"
    three_pairs(a, 0)
    three_pairs(b, 1000)
    opts = ["--index", tmp_path / "index", "--threads", 1, "-o", out]
    assert _quant("--bam", a, *opts) == 0

    reader_loaded = Event()
    writer_ready = Event()
    writer_done = Event()
    real_load = report_build.load_substrate
    real_write_quant = cli.write_quant_outputs

    def slow_load(output_dir):
        sub = real_load(output_dir)
        reader_loaded.set()
        assert writer_ready.wait(10)
        # While reader holds shared_lock, writer B must remain blocked on exclusive_lock.
        writer_done.wait(0.3)
        return sub

    def run_writer_b():
        assert reader_loaded.wait(10)

        def signal_ready(*args, **kwargs):
            return real_write_quant(*args, **kwargs)

        writer_ready.set()
        with patch.object(cli, "write_quant_outputs", signal_ready):
            rc = _quant("--bam", b, *opts)
        writer_done.set()
        return rc

    external_report = tmp_path / "external" / "sample_a.html"
    with (
        patch.object(report_build, "load_substrate", slow_load),
        ThreadPoolExecutor(max_workers=1) as pool,
    ):
        fut_b = pool.submit(run_writer_b)
        built = build_report(out, out_path=external_report)
        assert fut_b.result(timeout=20) == 0

    # The report built concurrently with writer B must be 100% Sample A (title + gene table).
    html = built.read_text(encoding="utf-8")
    assert "<title>Rigel QC · a</title>" in html
    assert '"sample": "a"' in html
    # Embedded gene table has expressed gene A (count 3) and NOT gene B.
    marker = '<script id="rigel-data" type="application/json">'
    start = html.index(marker) + len(marker)
    end = html.index("</script>", start)
    payload = json.loads(html[start:end].replace("<\\/", "</"))
    gene_rows = {row[1]: row[6] for row in payload["model"]["genes"]["rows"]}
    assert gene_rows == {"A": 3.0}

    # After writer B finishes, a fresh substrate read gets 100% Sample B.
    sub_b = load_substrate(out)
    assert sub_b.sample_name == "b"
    gq_b = dict(
        zip(sub_b.gene_quant["gene_id"].tolist(), sub_b.gene_quant["count"].astype(float).tolist())
    )
    assert gq_b["A"] == pytest.approx(0.0)
    assert gq_b["B"] == pytest.approx(3.0)


def test_concurrent_export_holds_shared_lock_across_writer(tmp_path):
    """rigel export holds a shared lock across reading Feathers and publishing derivatives so a
    concurrent writer cannot mix generations or wipe tables mid-export."""
    two_gene_index(tmp_path)
    a, b, out = tmp_path / "a.bam", tmp_path / "b.bam", tmp_path / "out"
    three_pairs(a, 0)
    three_pairs(b, 1000)
    opts = ["--index", tmp_path / "index", "--threads", 1, "-o", out]
    assert _quant("--bam", a, *opts) == 0

    export_started = Event()
    writer_finished = Event()
    real_read_feather = pd.read_feather
    saw_writer_blocked: list[bool] = []

    def slow_read(path, *args, **kwargs):
        df = real_read_feather(path, *args, **kwargs)
        if Path(path).name == "quant.feather" and not export_started.is_set():
            export_started.set()
            saw_writer_blocked.append(not writer_finished.wait(0.3))
        return df

    def run_b():
        assert export_started.wait(10)
        rc = _quant("--bam", b, *opts)
        writer_finished.set()
        return rc

    with (
        patch.object(pd, "read_feather", slow_read),
        ThreadPoolExecutor(max_workers=1) as pool,
    ):
        fut_b = pool.submit(run_b)
        assert (
            cli.export_command(cli.build_parser().parse_args(["export", str(out), "-f", "tsv"]))
            == 0
        )
        assert fut_b.result(timeout=20) == 0

    assert saw_writer_blocked == [True]
    # Writer B ran after export completed and retired A's TSV exports cleanly.
    assert not (out / "gene_quant.tsv").exists()
    assert _summary_bam_stem(out) == "b"
    assert _gene_counts(out) == {"A": pytest.approx(0.0), "B": pytest.approx(3.0)}


def test_killed_writer_releases_lock_and_leaves_no_readable_mixed_generation(tmp_path):
    """A writer killed with SIGKILL mid-publication releases its kernel flock immediately; readers
    see no summary.json and refuse cleanly, and a subsequent writer recovers cleanly."""
    two_gene_index(tmp_path)
    a, b, out = tmp_path / "a.bam", tmp_path / "b.bam", tmp_path / "out"
    three_pairs(a, 0)
    three_pairs(b, 1000)
    opts = ["--index", tmp_path / "index", "--threads", 1, "-o", out]
    assert _quant("--bam", a, *opts) == 0

    marker = tmp_path / "paused.flag"
    script = tmp_path / "killable_writer.py"
    tests_dir = Path(__file__).resolve().parent
    script.write_text(
        textwrap.dedent(
            f"""\
            import sys, time
            from pathlib import Path
            from unittest.mock import patch
            sys.path.insert(0, {str(tests_dir)!r})
            from rigel import cli, quant_writer

            real_write_tables = quant_writer._write_tables
            def pause_after_tables(*args, **kwargs):
                tables = real_write_tables(*args, **kwargs)
                Path({str(marker)!r}).write_text("paused")
                time.sleep(60)
                return tables

            with patch.object(quant_writer, "_write_tables", pause_after_tables):
                args = cli.build_parser().parse_args([
                    "quant", "--bam", {str(b)!r}, "--index", {str(tmp_path / "index")!r},
                    "--threads", "1", "-o", {str(out)!r},
                ])
                cli.quant_command(args)
            """
        )
    )
    proc = subprocess.Popen([sys.executable, str(script)])
    try:
        deadline = time.monotonic() + 20.0
        while not marker.exists():
            assert proc.poll() is None, f"child exited early with {proc.returncode}"
            assert time.monotonic() < deadline, "timed out waiting for child writer to pause"
            time.sleep(0.05)
        proc.send_signal(signal.SIGKILL)
        proc.wait(timeout=5)
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait(timeout=5)

    # Lock was released by the kernel, summary.json was retired before tables, so readers refuse immediately.
    with pytest.raises(SubstrateError, match="no complete run"):
        load_substrate(out)
    assert cli.export_command(cli.build_parser().parse_args(["export", str(out), "-f", "tsv"])) == 1

    # A new writer acquires the lock cleanly and publishes a valid complete generation.
    assert _quant("--bam", b, *opts) == 0
    assert _summary_bam_stem(out) == "b"
    assert _gene_counts(out) == {"A": pytest.approx(0.0), "B": pytest.approx(3.0)}


# ---------------------------------------------------------------------------
# Finding G3: Full float precision for gdna_capture_weight in summary & report
# ---------------------------------------------------------------------------


def test_tiny_positive_capture_weight_preserves_precision_and_active_report_state(tmp_path):
    """A positive gdna_capture_weight such as 3.22334e-7 must not round to 0.0 in summary.json,
    and report model + JS must display it as active rather than inactive or '0.000'."""
    from test_report import _with_calibration, _write_substrate

    weight = 3.22334e-7
    sat = 1.00000110
    cal = SimpleNamespace(
        gdna_density_global=1e-4,
        gdna_bulk_density=2e-5,
        gdna_capture_weight=weight,
        gdna_capture_saturation=sat,
        rna_sense_frac=0.98,
        n_regions=100,
        n_boundaries=50,
        n_sj=10,
    )
    block = quant_writer._calibration_summary(cal, junction_cap=sat)
    assert block["gdna_capture_weight"] == weight
    round_tripped = json.loads(json.dumps(block, allow_nan=False))
    assert round_tripped["gdna_capture_weight"] == weight
    assert round_tripped["gdna_capture_weight"] > 0.0

    d = _with_calibration(
        _write_substrate(tmp_path / "tiny_w"),
        gdna_bulk_density=2e-5,
        gdna_capture_weight=weight,
        gdna_capture_saturation=sat,
    )
    vm = build_view_model(load_substrate(d))
    tile = next(v for v in vm["verdicts"] if v["k"] == "Capture")
    assert tile["fmt"] == "times"
    assert tile["v"] == pytest.approx(sat)
    assert "no capture reading" not in "".join(str(x) for x in tile["n"])

    weight_kpi = next(k for k in vm["calibration"]["enrichment_kpis"] if k["l"] == "Capture weight")
    assert weight_kpi["v"] == weight
    assert weight_kpi["fmt"] == "g4"

    # Front-end captureNote formats c.weight using g4 (never float3, which prints "0.000").
    js = read_asset("report.js")
    assert 'fmtValue(c.weight, "g4")' in js
    assert 'fmtValue(c.weight, "float3")' not in js
