"""Regression tests for output directory guards, replay protection, and derivative permissions."""

import json
import os
import stat
from types import SimpleNamespace
from unittest.mock import patch

import pytest
from _two_genes import three_pairs, two_gene_index

from rigel import cli, outputs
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
