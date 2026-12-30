"""Destination guards for config replay, foreign run outputs, spill paths, and builder aliases."""

import os
from pathlib import Path

import pytest
from _two_genes import three_pairs, two_gene_index

from rigel import cli, outputs
from rigel.report.build import build_report
from rigel.report.substrate import SubstrateError


def quant(*args):
    return cli.quant_command(cli.build_parser().parse_args(["quant", *map(str, args)]))


@pytest.fixture
def run(tmp_path):
    two_gene_index(tmp_path)
    bam = tmp_path / "a.bam"
    three_pairs(bam, 0)

    def invoke(directory, *args):
        return quant(
            "--index", tmp_path / "index", "--bam", bam, "--threads", 1, "-o", directory, *args
        )

    return invoke


def test_replay_to_new_sample_preserves_original_annotation(tmp_path, run):
    a, b = tmp_path / "A", tmp_path / "B"
    ann, second = a / "annotated.bam", tmp_path / "b.bam"
    three_pairs(second, 1000)
    assert run(a, "--annotated-bam", ann) == 0
    before = ann.read_bytes()
    with pytest.raises(SystemExit):
        quant("--config", a / "config.yaml", "--bam", second, "-o", b)
    assert ann.read_bytes() == before
    assert (
        quant(
            "--config", a / "config.yaml", "--bam", second, "-o", b, "--annotated-bam", b / ann.name
        )
        == 0
    )
    assert ann.read_bytes() == before
    assert quant("--config", a / "config.yaml") == 0


def test_report_does_not_replace_another_run_config(tmp_path, run):
    a, b = tmp_path / "A", tmp_path / "B"
    assert run(a) == run(b) == 0
    before = (b / "config.yaml").read_bytes()
    with pytest.raises(SubstrateError):
        build_report(a, b / "config.yaml")
    assert (b / "config.yaml").read_bytes() == before


@pytest.mark.parametrize("name", ["summary.json", "Summary.JSON"])
def test_annotation_does_not_replace_another_run_summary(tmp_path, run, name):
    a, b = tmp_path / "A", tmp_path / "B"
    assert run(b) == 0
    before = (b / "summary.json").read_bytes()
    with pytest.raises(SystemExit, match="a product of another run"):
        run(a, "--annotated-bam", b / name)
    assert (b / "summary.json").read_bytes() == before
    assert not a.exists()


@pytest.mark.parametrize("name", ["report.html", "quant.tsv", "summary.json"])
def test_a_run_removes_nothing_where_none_has_been(tmp_path, run, name):
    """Its products have common names."""
    out = tmp_path / "project"
    out.mkdir()
    own = out / name
    own.write_text("mine")
    with pytest.raises(SystemExit, match=f"holds {name}, but"):
        run(out)
    # to look for a report or tables there makes it no run's folder
    for command in ("report", "export"):
        args = cli.build_parser().parse_args([command, str(out)])
        assert args.func(args) == 1
    with pytest.raises(SystemExit, match=f"holds {name}, but"):
        run(out)
    assert own.read_text() == "mine" and list(out.iterdir()) == [own]
    own.unlink()
    assert run(out) == run(out) == 0


def test_no_reserved_directory_side_effects(tmp_path, run):
    a = tmp_path / "A"
    assert run(a) == 0
    reserved = a / "locus_stats.feather"
    build_report(a, reserved / ".." / "new.html")
    assert (a / "new.html").is_file()
    assert not reserved.exists()
    assert run(a) == 0


@pytest.mark.parametrize("subdir", ["", "spill"])
def test_spill_annotation_conflict_fails_before_publication(tmp_path, run, subdir):
    a, ann = tmp_path / "A", tmp_path / "same.bam"
    with pytest.raises(SystemExit):
        run(
            a,
            "--annotated-bam",
            ann,
            "--tmpdir",
            ann / subdir,
            "--scan-buffer-size",
            "1e-8",
            "--scan-fragments-per-chunk",
            1,
        )
    assert not a.exists()
    assert not ann.exists()


def test_no_reserved_directory_side_effects_on_spill(tmp_path, run):
    a = tmp_path / "A"
    reserved = a / "locus_stats.feather"
    assert (
        run(
            a,
            "--tmpdir",
            reserved / ".." / "buffer",
            "--scan-buffer-size",
            "1e-8",
            "--scan-fragments-per-chunk",
            1,
        )
        == 0
    )
    assert not reserved.exists()


def test_a_folder_named_in_other_letters_is_the_same_folder(tmp_path, run, monkeypatch):
    """Some disks, a Mac's among them, take two names for one that differ in capital letters alone. There a report must go
    neither to a file that a run writes, nor into a folder by such a file's name, and no table into the index. The run's own
    folder stays its own: a report may go there, and an export keeps the permissions of the one before."""
    a = tmp_path / "run"
    assert run(a) == 0
    names = {"RuN": "run", "INDEX": "index"}
    for look_up in (os.stat, os.lstat):

        def folded(path, *args, look_up=look_up, **kwargs):
            try:
                return look_up(path, *args, **kwargs)
            except FileNotFoundError:
                parts = Path(path).parts
                return look_up(Path(*(names.get(p, p) for p in parts)), *args, **kwargs)

        monkeypatch.setattr(os, look_up.__name__, folded)
    before = sorted(tmp_path.rglob("*"))
    for name in ("RuN/QUANT.TSV/test.html", "RuN/Quant.tsv", "RuN/.Rigel.lock"):
        with pytest.raises(SubstrateError, match="reserved|product"):
            build_report(a, tmp_path / name)
    with pytest.raises(outputs.OutputConflictError, match="lies in the input"):
        outputs.check_inputs(tmp_path / "INDEX" / "quant.tsv", [tmp_path / "index"])
    outputs.check_foreign_product(a, tmp_path / "RuN" / "report.html")
    monkeypatch.setattr(outputs, "saved_modes", lambda summary: {"quant.tsv": 0o600})
    modes = {}
    monkeypatch.setattr(
        outputs, "publish", lambda path, write, prior_mode: modes.update({path.name: prior_mode})
    )
    args = ["export", str(a), "-o", str(tmp_path / "RuN")]
    assert cli.export_command(cli.build_parser().parse_args(args)) == 0
    assert modes["quant.tsv"] == 0o600
    assert sorted(tmp_path.rglob("*")) == before


def test_an_output_is_found_in_an_input_folder_from_deep_within_it(tmp_path, run, monkeypatch):
    """A relative path does not show the folders above the one it is given in."""
    deep = tmp_path / "index" / "my" / "runs"
    deep.mkdir(parents=True)
    monkeypatch.chdir(deep)
    with pytest.raises(SystemExit, match="lies in the input"):
        run("one")
    assert not any(deep.iterdir())
