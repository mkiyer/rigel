"""Regression tests for output directory guards, replay protection, and derivative permissions."""

import json
import os
import stat
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
from unittest.mock import patch

import pytest
from _two_genes import three_pairs, two_gene_index

from rigel import cli, outputs
from rigel.index import TranscriptIndex
from rigel.report.build import build_report


def quant(*args):
    return cli.quant_command(cli.build_parser().parse_args(["quant", *map(str, args)]))


@pytest.fixture()
def run(tmp_path):
    two_gene_index(tmp_path)
    bam = tmp_path / "A.bam"
    three_pairs(bam, 0)
    out = tmp_path / "run"
    args = ("--bam", bam, "--index", tmp_path / "index", "--threads", 1, "-o", out)
    return out, args


def test_manual_config_is_protected(run):
    out, args = run
    out.mkdir()
    cfg = out / "config.yaml"
    original = "# My lab notes\nquant:\n  threads: 1\n"
    cfg.write_text(original)
    with pytest.raises(SystemExit, match="config"):
        quant(*args, "--config", cfg)
    assert cfg.read_text() == original


def test_rerun_preserves_previous_generation_if_a_managed_path_is_directory(run):
    out, args = run
    assert quant(*args) == 0
    before = (out / "summary.json").read_bytes()
    bad = out / "locus_stats.parquet"
    bad.mkdir()
    with pytest.raises(SystemExit, match="regular"):
        quant(*args)
    assert (out / "summary.json").is_file() and (out / "summary.json").read_bytes() == before


def test_run_does_not_replace_leaf_symlink(run):
    out, args = run
    out.mkdir()
    target = out / "custom.feather"
    target.write_text("user sentinel")
    link = out / "quant.feather"
    link.symlink_to(target)
    with pytest.raises(SystemExit, match="regular"):
        quant(*args)
    assert link.is_symlink() and target.read_text() == "user sentinel"


def test_derivative_privacy_is_preserved_on_regeneration(run):
    out, args = run
    old = os.umask(0o022)
    try:
        assert quant(*args) == 0

        def derived():
            assert cli.export_command(SimpleNamespace(output_dir=out, format="parquet")) == 0
            with patch("rigel.report.build.render_html", return_value="<html>ok</html>"):
                build_report(out)

        derived()
        products = [out / "report.html", out / "quant.parquet"]
        for name in products:
            name.chmod(0o600)
        assert quant(*args) == 0
        derived()
        assert [oct(stat.S_IMODE(p.stat().st_mode)) for p in products] == ["0o600", "0o600"]
    finally:
        os.umask(old)


def test_export_detects_incomplete_run(run):
    out, args = run
    assert quant(*args) == 0
    (out / "quant.feather").unlink()
    assert cli.export_command(SimpleNamespace(output_dir=out, format="tsv")) != 0
    assert not (out / "gene_quant.tsv").exists()


def test_report_refuses_destination_that_is_a_managed_directory_ancestor(run):
    out, args = run
    assert quant(*args) == 0
    path = out / "locus_stats.parquet" / "report.html"
    from rigel.report.substrate import SubstrateError

    with patch("rigel.report.build.render_html", return_value="<html>ok</html>"):
        with pytest.raises(SubstrateError):
            build_report(out, path)
    assert not path.parent.exists()


def test_stale_symlink_table_is_rejected(run):
    out, args = run
    assert quant(*args) == 0
    table = out / "gene_quant.feather"
    old = out / "old.feather"
    table.rename(old)
    table.symlink_to(old)
    assert cli.export_command(SimpleNamespace(output_dir=out, format="tsv")) != 0
    assert not (out / "quant.tsv").exists()


def test_tmpdir_must_not_require_a_directory_at_a_managed_path(run):
    out, args = run
    with pytest.raises(SystemExit, match="tmpdir"):
        quant(*args, "--tmpdir", out / "loci.tsv" / "work")
    assert not out.exists()


def test_replay_protects_hand_edited_configuration(run):
    out, args = run
    assert quant(*args) == 0
    cfg = out / "config.yaml"
    cfg.write_text(cfg.read_text() + "\n# Hand-edited additional comments\n")
    before = cfg.read_bytes()
    with pytest.raises(SystemExit, match="config"):
        quant("--config", cfg)
    assert cfg.read_bytes() == before


@pytest.mark.parametrize("marker", ["old", "missing", "corrupt"])
def test_config_header_is_not_proof_of_ownership(tmp_path, marker):
    path = tmp_path / outputs.CONFIG
    data = outputs.CONFIG_HEADER + "quant:\n  threads: 1\n# user's edit\n"
    path.write_text(data)
    if marker != "missing":
        (tmp_path / outputs.SUMMARY).write_text(
            "?" if marker == "corrupt" else json.dumps({"schema_version": 11})
        )
    with pytest.raises(outputs.OutputConflictError, match="config.yaml"):
        outputs.begin_run(tmp_path)
    assert path.read_text() == data


def test_private_products_survive_retry(run):
    out, args = run
    old = os.umask(0o022)
    try:
        assert quant(*args) == 0
        paths = [out / name for name in ["quant.feather", "config.yaml", "summary.json"]]
        for path in paths:
            path.chmod(0o600)
        with (
            patch("rigel.quant_writer._write_tables", side_effect=OSError("full")),
            pytest.raises(OSError, match="full"),
        ):
            quant(*args)
        assert not outputs.is_complete(out)
        assert quant(*args) == 0
        assert all(stat.S_IMODE(path.stat().st_mode) == 0o600 for path in paths)
        assert not (out / outputs.PENDING).exists()
    finally:
        os.umask(old)


def test_block_unrelated_recovery_file(tmp_path):
    f = tmp_path / outputs.PENDING
    f.write_text("{}")
    with pytest.raises(outputs.OutputConflictError):
        outputs.begin_run(tmp_path)
    assert f.read_text() == "{}"


@pytest.mark.parametrize("kind", ["schema11_082", "handwritten", "edited"])
def test_legacy_or_unverified_config_fails_before_index_load(run, kind):
    out, args = run
    if kind == "edited":
        assert quant(*args) == 0
        cfg = out / outputs.CONFIG
        cfg.write_text(cfg.read_text() + "# hand edit\n")
    else:
        out.mkdir()
        cfg = out / outputs.CONFIG
        if kind == "schema11_082":
            cfg.write_text(outputs.CONFIG_HEADER + "quant:\n  threads: 1\n")
            (out / outputs.SUMMARY).write_text(json.dumps({"schema_version": 11}))
            (out / "quant.feather").write_bytes(b"legacy")
        else:
            cfg.write_text("# My lab notes\nquant:\n  threads: 1\n")
    entries_before = sorted(p.name for p in out.iterdir())
    cfg_before = cfg.read_bytes()

    with patch.object(TranscriptIndex, "load", wraps=TranscriptIndex.load) as load_spy:
        with pytest.raises(SystemExit, match="config.yaml"):
            quant(*args)
        load_spy.assert_not_called()

    assert cfg.read_bytes() == cfg_before
    # Refused legacy/handwritten directories without a lock must not gain a stray .rigel.lock.
    assert sorted(p.name for p in out.iterdir()) == entries_before


def test_a_directory_that_can_be_written_but_not_listed_takes_a_run_and_a_rerun(run):
    """A drop box, mode 0300: the locks, the publish and the retirement of an earlier run open files by name, and none
    may need to list the directory."""
    out, args = run
    out.mkdir()
    out.chmod(0o300)
    try:
        if os.access(out, os.R_OK):
            pytest.skip("privileged user bypasses 0300 permissions")
        assert quant(*args) == 0
        first = json.loads((out / "summary.json").read_text())
        assert quant(*args) == 0
    finally:
        out.chmod(0o755)
    assert (
        first["schema_version"] == json.loads((out / "summary.json").read_text())["schema_version"]
    )
    assert {"quant.feather", "config.yaml", outputs.LOCK} <= {p.name for p in out.iterdir()}


@pytest.mark.parametrize("held", [None, outputs.LOCK, "quant.feather"])
def test_new_output_appears_during_index_load(run, held):
    """A faster writer can finish and release the lock before this job even finishes loading, and its run must stand. Each
    leaves its lock file at least. An empty directory is a workflow manager's, and holds nothing to lose."""
    out, args = run
    load = TranscriptIndex.load

    def race(path):
        index = load(path)
        out.mkdir()
        if held is not None:
            (out / held).touch()
        return index

    with patch.object(TranscriptIndex, "load", side_effect=race):
        if held is None:
            assert quant(*args) == 0
            assert (out / "summary.json").is_file()
        else:
            with pytest.raises(SystemExit, match="appeared"):
                quant(*args)
            assert [p.name for p in out.iterdir()] == [held]


@pytest.mark.parametrize("kind", ["file", "broken_link", "readonly", "readonly_parent"])
def test_a_spill_directory_that_cannot_be_used_is_refused_before_the_index_loads(
    run, tmp_path, kind
):
    """A deep library spills well into its scan, which is late to learn that the directory cannot be written."""
    _, args = run
    place = tmp_path / "spill"
    if kind == "file":
        place.touch()
    elif kind == "broken_link":
        place.symlink_to(tmp_path / "missing")
    else:
        place.mkdir()
        place.chmod(0o555)
    spill = place / "sub" if kind == "readonly_parent" else place
    try:
        if kind.startswith("readonly") and os.access(place, os.W_OK):
            pytest.skip("privileged user can write through mode 0555")
        with patch.object(TranscriptIndex, "load") as load:
            with pytest.raises(SystemExit, match="--tmpdir"):
                quant(*args, "--tmpdir", spill)
            load.assert_not_called()
    finally:
        if not place.is_symlink():
            place.chmod(0o755)


def test_active_lock_contention_prevents_index_load(run, tmp_path):
    out, args = run
    assert quant(*args) == 0

    # Same-thread exclusive or shared lock fails immediately before TranscriptIndex.load.
    for lock_fn in (outputs.exclusive_lock, outputs.shared_lock):
        with lock_fn(out):
            with patch.object(TranscriptIndex, "load", wraps=TranscriptIndex.load) as load_spy:
                with pytest.raises(SystemExit, match="locked"):
                    quant(*args)
                load_spy.assert_not_called()

    # Unwritable colleague-owned lock file fails immediately before TranscriptIndex.load.
    lock_file = out / outputs.LOCK
    lock_file.chmod(0o444)
    try:
        with patch.object(TranscriptIndex, "load", wraps=TranscriptIndex.load) as load_spy:
            with pytest.raises(SystemExit, match="run lock"):
                quant(*args)
            load_spy.assert_not_called()
    finally:
        lock_file.chmod(0o644)

    # An independent writer holds the kernel lock. Every contender must exit before release.
    acquired = tmp_path / "holder_acquired.flag"
    release = tmp_path / "holder_release.flag"
    holder_code = (
        "import fcntl, os, time\n"
        "from pathlib import Path\n"
        f"fd = os.open({str(lock_file)!r}, os.O_RDWR)\n"
        "fcntl.flock(fd, fcntl.LOCK_EX)\n"
        f"Path({str(acquired)!r}).write_text('held')\n"
        f"while not Path({str(release)!r}).exists():\n"
        "    time.sleep(0.02)\n"
        "os.close(fd)\n"
    )
    proc = subprocess.Popen([sys.executable, "-c", holder_code])
    try:
        deadline = time.monotonic() + 10.0
        while not acquired.exists():
            assert proc.poll() is None
            assert time.monotonic() < deadline
            time.sleep(0.02)

        parser = cli.build_parser()
        report = parser.parse_args(["report", str(out)])
        export = parser.parse_args(["export", str(out), "-f", "tsv"])
        with ThreadPoolExecutor(max_workers=1) as pool:
            try:
                with patch.object(TranscriptIndex, "load") as load_spy:
                    with pytest.raises(SystemExit, match="locked"):
                        pool.submit(quant, *args).result(timeout=5)
                    load_spy.assert_not_called()
                assert pool.submit(cli.report_command, report).result(timeout=5) == 1
                assert pool.submit(cli.export_command, export).result(timeout=5) == 1
                assert proc.poll() is None
                assert not (out / "report.html").exists()
                assert not (out / "quant.tsv").exists()
            finally:
                # Release before joining the thread even if flock unexpectedly blocked.
                release.write_text("go")
    finally:
        release.touch()
        proc.wait(timeout=5)

    assert quant(*args) == 0


@pytest.mark.parametrize("complete", [False, True])
def test_unwritable_rerun_stops_before_index_load(run, complete):
    out, args = run
    if complete:
        assert quant(*args) == 0
    else:
        out.mkdir()
        (out / outputs.LOCK).touch()
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    out.chmod(0o555)
    try:
        if os.access(out, os.W_OK):
            pytest.skip("privileged user can write through mode 0555")
        with patch.object(TranscriptIndex, "load") as load_spy:
            with pytest.raises(SystemExit, match="not writable"):
                quant(*args)
            load_spy.assert_not_called()
        assert {p.name: p.read_bytes() for p in out.iterdir()} == before
    finally:
        out.chmod(0o755)


@pytest.mark.parametrize(
    "kind", ["file", "broken_link", "broken_parent", "file_parent", "readonly", "readonly_parent"]
)
def test_bad_index_destination_refused_before_build(tmp_path, kind):
    fasta, gtf = tmp_path / "test.fa", tmp_path / "test.gtf"
    fasta.touch()
    gtf.touch()
    dest = tmp_path / "destination"
    if kind in ("file", "file_parent"):
        dest.write_text("keep")
    elif kind in ("broken_link", "broken_parent"):
        dest.symlink_to(tmp_path / "missing")
    else:
        dest.mkdir()
        dest.chmod(0o555)
    target = dest / "sub" / "index" if kind.endswith("_parent") else dest
    args = cli.build_parser().parse_args(
        ["index", "--fasta", str(fasta), "--gtf", str(gtf), "--no-mappability", "-o", str(target)]
    )
    try:
        if kind.startswith("readonly") and os.access(dest, os.W_OK):
            pytest.skip("privileged user can write through mode 0555")
        with patch.object(TranscriptIndex, "build") as build:
            with pytest.raises(SystemExit, match="Output (path|directory)"):
                cli.index_command(args)
            build.assert_not_called()
        if dest.is_file():
            assert dest.read_text() == "keep"
        if dest.is_dir():
            assert not list(dest.iterdir())
    finally:
        if dest.is_dir():
            dest.chmod(0o755)


@pytest.mark.parametrize(
    "kind", ["unreadable_000", "group_writable_660", "invalid_json", "foreign_key"]
)
def test_unreadable_or_invalid_pending_journal_exits_cleanly_before_index_load(run, kind):
    out, args = run
    assert quant(*args) == 0
    journal = out / outputs.PENDING
    try:
        if kind == "unreadable_000":
            journal.write_text('{"rigel_pending_modes_v1": {"quant.feather": 384}}')
            journal.chmod(0o000)
        elif kind == "group_writable_660":
            journal.write_text('{"rigel_pending_modes_v1": {"quant.feather": 384}}')
            journal.chmod(0o660)
        elif kind == "invalid_json":
            journal.write_text("{not-json")
            journal.chmod(0o600)
        else:
            journal.write_text('{"rigel_pending_modes_v1": {"foreign.feather": 384}}')
            journal.chmod(0o600)

        with patch.object(TranscriptIndex, "load", wraps=TranscriptIndex.load) as load_spy:
            with pytest.raises(SystemExit) as excinfo:
                quant(*args)
            load_spy.assert_not_called()
        msg = str(excinfo.value.code)
        assert msg.startswith("Error:") and "journal" in msg.lower()

        if kind == "unreadable_000":
            res = subprocess.run(
                [sys.executable, "-m", "rigel.cli", "quant", *map(str, args)],
                capture_output=True,
                text=True,
            )
            assert res.returncode == 1
            assert "Traceback" not in res.stderr
            assert "Error:" in res.stderr and "journal" in res.stderr.lower()
    finally:
        if journal.exists():
            journal.chmod(0o600)


@pytest.mark.parametrize("with_lock", [True, False])
def test_readonly_run_directory_supports_report_and_export(run, tmp_path, with_lock):
    out, args = run
    assert quant(*args) == 0
    lock_file = out / outputs.LOCK
    if not with_lock:
        lock_file.unlink()
    parser = cli.build_parser()
    files = list(out.iterdir())
    try:
        for f in files:
            f.chmod(0o444)
        out.chmod(0o555)

        ext_report = tmp_path / "external" / "qc.html"
        with patch("rigel.report.build.render_html", return_value="<html>ok</html>"):
            assert (
                cli.report_command(parser.parse_args(["report", str(out), "-o", str(ext_report)]))
                == 0
            )
        assert ext_report.is_file() and ext_report.read_text() == "<html>ok</html>"

        ext_tsv = tmp_path / "exports_tsv"
        assert (
            cli.export_command(
                parser.parse_args(["export", str(out), "-f", "tsv", "-o", str(ext_tsv)])
            )
            == 0
        )
        assert (ext_tsv / "quant.tsv").is_file() and (ext_tsv / "gene_quant.tsv").is_file()

        ext_pq = tmp_path / "exports_pq"
        assert (
            cli.export_command(
                parser.parse_args(["export", str(out), "-f", "parquet", "-o", str(ext_pq)])
            )
            == 0
        )
        assert (ext_pq / "quant.parquet").is_file() and (ext_pq / "gene_quant.parquet").is_file()

        assert lock_file.exists() is with_lock

        # Writing inside the read-only run directory fails cleanly with exit code 1 (no traceback).
        with patch("rigel.report.build.render_html", return_value="<html>ok</html>"):
            assert cli.report_command(parser.parse_args(["report", str(out)])) == 1
        assert cli.export_command(parser.parse_args(["export", str(out), "-f", "tsv"])) == 1
    finally:
        out.chmod(0o755)
        for f in files:
            if f.exists():
                f.chmod(0o644)


def test_readonly_run_directory_still_refuses_symlink_lock(run, tmp_path):
    out, args = run
    assert quant(*args) == 0
    lock_file = out / outputs.LOCK
    lock_file.unlink()
    other = tmp_path / "other"
    other.touch()
    lock_file.symlink_to(other)
    parser = cli.build_parser()
    try:
        out.chmod(0o555)
        ext_report = tmp_path / "external" / "qc.html"
        ext_tsv = tmp_path / "exports_tsv"
        assert (
            cli.report_command(parser.parse_args(["report", str(out), "-o", str(ext_report)])) == 1
        )
        assert (
            cli.export_command(
                parser.parse_args(["export", str(out), "-f", "tsv", "-o", str(ext_tsv)])
            )
            == 1
        )
        assert not ext_report.exists() and not ext_tsv.exists()
    finally:
        out.chmod(0o755)
