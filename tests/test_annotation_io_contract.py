"""Contract tests for optional annotated-BAM destination checks and publication status."""

import json
import os
import stat
from unittest.mock import patch

import pysam
import pytest
from _two_genes import three_pairs, two_gene_index

from rigel import cli


def quant(tmp_path, sample, annotated, *flags):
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
        *flags,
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


@pytest.mark.parametrize(
    "flag, bare",
    [("is_duplicate", (0, 1, 2, 3)), ("is_qcfail", (0, 1, 2, 3)), ("is_unmapped", (1, 2))],
)
def test_what_is_left_out_keeps_no_assignment_of_an_earlier_run(tmp_path, flag, bare):
    """A BAM that a run has annotated is annotated again, after some of its reads were marked. A duplicate and a failed read
    take their mate with them, an unmapped one is left out alone. None may keep the first run's assignment, or a count of
    the assigned pairs would still hold it."""
    two_gene_index(tmp_path)
    reads, first, marked, second = (tmp_path / f"{n}.bam" for n in ("reads", "1", "marked", "2"))
    three_pairs(reads, 0)

    def copy(source, target, change):
        with (
            pysam.AlignmentFile(source) as given,
            pysam.AlignmentFile(target, "wb", template=given) as out,
        ):
            for i, read in enumerate(given):
                change(i, read)
                out.write(read)

    # the second mate of the first pair, the first of the second, and none of the third
    plain = tmp_path / "plain.bam"
    copy(reads, plain, lambda i, read: read.set_tag("XX", i))
    assert quant(tmp_path, plain, first) == 0
    copy(first, marked, lambda i, read: setattr(read, flag, i in (1, 2)))
    assert quant(tmp_path, marked, second) == 0

    def tags(path):
        with pysam.AlignmentFile(path) as bam:
            return [{tag for tag, _ in read.get_tags()} for read in bam]

    own = {f"Z{letter}" for letter in "TGRIJFWCHNSL"}
    before = tags(plain)
    assert tags(first) == [held | own for held in before]
    assert tags(second) == [held if i in bare else held | own for i, held in enumerate(before)]
