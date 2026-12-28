"""Destination guards for config replay, foreign run outputs, spill paths, and builder aliases."""

import pytest
from _two_genes import three_pairs, two_gene_index

from rigel import cli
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
