"""Contract tests for optional annotated-BAM destination checks and publication status."""

import json
import os
import stat
from unittest.mock import patch

import pytest
from _two_genes import three_pairs, two_gene_index

from rigel import cli


def quant(tmp_path, sample, annotated):
    args = [
        "--bam",
        str(sample),
        "--index",
        str(tmp_path / "index"),
        "--threads",
        "1",
        "-o",
        str(tmp_path / "out"),
        "--annotated-bam",
        str(annotated),
    ]
    return cli.quant_command(cli.build_parser().parse_args(["quant", *args]))


def test_annotation_must_not_unlink_fifo(tmp_path):
    two_gene_index(tmp_path)
    sample = tmp_path / "A.bam"
    three_pairs(sample, 0)
    signed = tmp_path / "tagged.bam"
    os.mkfifo(signed)
    with pytest.raises(SystemExit, match="regular"):
        quant(tmp_path, sample, signed)
    assert stat.S_ISFIFO(signed.lstat().st_mode)
    assert not (tmp_path / "out").exists()


def test_annotation_success_is_identifiable(tmp_path):
    two_gene_index(tmp_path)
    a, b = tmp_path / "A.bam", tmp_path / "B.bam"
    three_pairs(a, 0)
    three_pairs(b, 1)
    signed = tmp_path / "tagged.bam"
    assert quant(tmp_path, a, signed) == 0
    before = signed.read_bytes()
    summary = tmp_path / "out" / "summary.json"
    first = json.loads(summary.read_bytes())
    with patch("rigel.annotate._check_against_the_scan", side_effect=RuntimeError("mismatch")):
        with pytest.raises(RuntimeError, match="mismatch"):
            quant(tmp_path, b, signed)
    second = json.loads(summary.read_bytes())
    assert signed.read_bytes() == before
    assert second["command"]["arguments"]["bam_file"] == str(b)
    assert (
        first["command"]["arguments"]["annotated_bam"]
        == second["command"]["arguments"]["annotated_bam"]
        == str(signed)
    )
    assert first.get("annotated_bam_published") is True
    assert second.get("annotated_bam_published") is False
