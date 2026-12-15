"""Exercise output retry and recovery boundaries with the synthetic two-gene fixture."""

import stat
from pathlib import Path
from unittest.mock import patch

import pytest
from _two_genes import three_pairs, two_gene_index
from rigel import cli, outputs, quant_writer


@pytest.fixture
def case(tmp_path):
    two_gene_index(tmp_path)
    bam = tmp_path / "A.bam"
    three_pairs(bam, 0)
    directory = tmp_path / "run"
    args = ("quant", "--bam", bam, "--index", tmp_path / "index", "--threads", 1, "-o", directory)

    def run():
        return cli.quant_command(cli.build_parser().parse_args(list(map(str, args))))

    yield directory, run


def fail_before_unlink(path):
    unlink = Path.unlink

    def trip(p, *args, **kwargs):
        if p == path:
            raise OSError("injected pre-unlink interruption")
        return unlink(p, *args, **kwargs)

    return patch.object(Path, "unlink", trip)


@pytest.mark.parametrize("existing", [False, True])
def test_retry_after_lost_summary_publication(case, existing):
    directory, run = case
    if existing:
        assert run() == 0
    with patch.object(quant_writer, "publish_summary", side_effect=OSError("injected late stop")):
        with pytest.raises(OSError, match="late stop"):
            run()
    assert not outputs.is_complete(directory)
    assert (directory / outputs.CONFIG).is_file()
    assert run() == 0
    assert outputs.is_complete(directory)


def test_retry_after_marker_retirement_before_config_unlink(case):
    directory, run = case
    assert run() == 0
    cfg = directory / outputs.CONFIG
    before = cfg.read_bytes()
    with fail_before_unlink(cfg), pytest.raises(OSError, match="pre-unlink"):
        run()
    assert not outputs.is_complete(directory)
    assert cfg.read_bytes() == before
    assert (directory / outputs.PENDING).is_file()
    assert run() == 0


def test_do_not_retire_edited_pending_config(case):
    directory, run = case
    assert run() == 0
    cfg = directory / outputs.CONFIG
    with patch.object(quant_writer, "publish_summary", side_effect=OSError("late stop")):
        with pytest.raises(OSError):
            run()
    cfg.write_text(cfg.read_text() + "# new user note\n")
    before = cfg.read_bytes()
    with pytest.raises(SystemExit, match="config"):
        run()
    assert cfg.read_bytes() == before


def test_failed_post_commit_cleanup_is_not_a_failed_run(case):
    directory, run = case
    assert run() == 0
    pending = directory / outputs.PENDING
    with fail_before_unlink(pending):
        rc = run()
    assert rc == 0 and outputs.is_complete(directory)
    assert run() == 0


def test_rewrite_pending_is_private(tmp_path):
    with outputs.exclusive_lock(tmp_path):
        table = tmp_path / "quant.feather"
        table.write_bytes(b"x")
        table.chmod(0o600)
        outputs.begin_run(tmp_path)
        pending = tmp_path / outputs.PENDING
        assert stat.S_IMODE(pending.stat().st_mode) == 0o600
        pending.chmod(0o644)
        outputs.begin_run(tmp_path)
        assert stat.S_IMODE(pending.stat().st_mode) == 0o600


def test_malformed_pending_before_cleanup(case):
    directory, run = case
    assert run() == 0
    old = (directory / outputs.SUMMARY).read_bytes()
    (directory / outputs.PENDING).write_text('{"rigel_pending_modes_v1": {"foreign": 384}}')
    with pytest.raises(SystemExit, match="journal"):
        run()
    assert (directory / outputs.SUMMARY).read_bytes() == old


def test_late_edit_is_not_blessed_by_summary(case, monkeypatch):
    directory, run = case
    cfg = directory / outputs.CONFIG
    summarize = quant_writer._summary

    def edit_before_summary(*args, **kwargs):
        cfg.write_text(cfg.read_text() + "# user note during finalization\n")
        return summarize(*args, **kwargs)

    monkeypatch.setattr(quant_writer, "_summary", edit_before_summary)
    assert run() == 0
    before = cfg.read_bytes()
    with pytest.raises(SystemExit, match="config"):
        run()
    assert cfg.read_bytes() == before


def test_bad_marker_takes_precedence_over_pending(case):
    directory, run = case
    journal = directory / outputs.PENDING
    with fail_before_unlink(journal):
        assert run() == 0
    assert journal.exists()
    marker = directory / outputs.SUMMARY
    marker.write_bytes(b"{")
    cfg = directory / outputs.CONFIG
    before = cfg.read_bytes()
    with pytest.raises(SystemExit, match="config"):
        run()
    assert cfg.read_bytes() == before and marker.read_bytes() == b"{"
