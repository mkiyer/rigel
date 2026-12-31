"""An annotated BAM that this run directory wrote is replaced by its next run, whatever became of the summary since; and
the pass writes a BAM whose header htslib cannot parse, as the scan reads one."""

from __future__ import annotations

import json
import logging
import signal
import struct
import subprocess
import sys

import pysam
import pytest
from _two_genes import three_pairs, two_gene_index

from rigel import __version__, cli, outputs


@pytest.fixture
def quant(tmp_path):
    """Run ``rigel quant`` in one directory: ``None`` where it finished, its message where it refused."""
    two_gene_index(tmp_path)
    three_pairs(tmp_path / "A.bam", 0)
    three_pairs(tmp_path / "B.bam", 1000)

    def argv(annotated=None, bam="A.bam"):
        given = ["quant", "--bam", bam, "--index", "index", "--threads", "1", "-o", "run"]
        given += ["--annotated-bam", annotated] if annotated else []
        return [a if a.startswith("-") or a in ("quant", "1") else str(tmp_path / a) for a in given]

    def invoke(annotated=None, bam="A.bam"):
        try:
            assert cli.quant_command(cli.build_parser().parse_args(argv(annotated, bam))) == 0
        except SystemExit as exc:
            return str(exc.code)

    invoke.argv = argv
    return invoke


def test_the_annotated_bam_is_replaced_after_a_run_without_one(quant, tmp_path):
    assert quant("own.bam") is None
    assert quant() is None
    before = (tmp_path / "own.bam").read_bytes()
    assert quant("own.bam", bam="B.bam") is None
    assert (tmp_path / "own.bam").read_bytes() != before


def test_the_annotated_bam_is_replaced_after_a_run_with_another(quant):
    assert [quant(name) for name in ("one.bam", "two.bam", "one.bam", "two.bam")] == [None] * 4


@pytest.mark.parametrize("name", ["own.bam", "run/own.bam"])
def test_the_annotated_bam_is_replaced_where_a_workflow_removed_the_declared_outputs(
    quant, tmp_path, name
):
    """Snakemake removes the outputs that a rule declares before it runs the rule again, and those of a rule that
    failed. The manual's rule declares these three."""
    (tmp_path / "run").mkdir()
    assert quant(name) is None
    for declared in ("quant.feather", "summary.json", "config.yaml"):
        (tmp_path / "run" / declared).unlink()
    assert quant(name) is None


def test_a_foreign_bam_is_refused_after_all_of_it(quant, tmp_path):
    """What is remembered of a path is what this directory wrote there, not the path."""
    assert [quant(name) for name in ("own.bam", None, "other.bam")] == [None] * 3
    three_pairs(tmp_path / "own.bam", 1000)
    before = (tmp_path / "own.bam").read_bytes()
    assert "own.bam" in quant("own.bam")
    assert (tmp_path / "own.bam").read_bytes() == before


def test_a_kill_between_the_link_and_the_unlink_leaves_nothing_behind(quant, tmp_path):
    """A BAM where none was is published by a link. A kill before its temporary name goes leaves a second name on a
    whole BAM, which would stay on the disk when the next run replaces the first."""
    program = """
import os, signal, sys
from rigel import cli

link = os.link
def stop(source, target, **options):
    link(source, target, **options)
    if str(target).endswith("own.bam"):
        os.kill(os.getpid(), signal.SIGKILL)

os.link = stop
cli.quant_command(cli.build_parser().parse_args(sys.argv[1:]))
"""
    proc = subprocess.run(
        [sys.executable, "-c", program, *quant.argv("own.bam")],
        capture_output=True,
        text=True,
        timeout=90,
    )
    assert proc.returncode == -signal.SIGKILL, proc.stderr
    assert (tmp_path / "own.bam").lstat().st_nlink == 3
    assert quant("own.bam") is None
    assert (tmp_path / "own.bam").lstat().st_nlink == 1
    assert not [p.name for p in tmp_path.iterdir() if p.name.startswith((".own", ".rigel-stage"))]


def _with_header_line(source, path, line: str) -> None:
    """A copy of the BAM *source* with *line* at the end of its header text, written past htslib, which would refuse it."""
    data = pysam.BGZFile(str(source), "rb").read()
    (length,) = struct.unpack_from("<i", data, 4)
    text = data[8 : 8 + length].rstrip(b"\0") + line.encode() + b"\n"
    with pysam.BGZFile(str(path), "wb") as out:
        out.write(b"BAM\x01" + struct.pack("<i", len(text)) + text + data[8 + length :])


@pytest.mark.parametrize(
    "line",
    ["@PG\tID:star\tCL:STAR --x\tfoo", "@PG\tID:x\tC:foo", "@RG\tSM:no id"],
    ids=["a-field-without-a-tag", "a-tag-of-one-letter", "a-read-group-without-an-id"],
)
def test_a_header_that_htslib_cannot_parse_is_written_as_it_was_read(quant, tmp_path, caplog, line):
    """Such lines are out there, and the scan reads such a BAM. The pass comes after all the work of the run, so it adds
    no line of its own there, and says so."""
    _with_header_line(tmp_path / "A.bam", tmp_path / "odd.bam", line)
    with caplog.at_level(logging.WARNING):
        assert quant("own.bam", bam="odd.bam") is None
    assert "@PG" in caplog.text
    data = pysam.BGZFile(str(tmp_path / "own.bam"), "rb").read()
    (length,) = struct.unpack_from("<i", data, 4)
    text = data[8 : 8 + length].decode()
    assert line in text and "ID:rigel" not in text
    assert json.loads((tmp_path / "run" / outputs.SUMMARY).read_text())["annotated_bam_published"]
    assert quant("own.bam", bam="odd.bam") is None


def test_the_same_run_writes_the_same_annotated_bam(quant, tmp_path):
    """Its header names the program and its version, and nothing that differs from run to run."""
    assert quant("one.bam") is None and quant("two.bam") is None
    assert (tmp_path / "one.bam").read_bytes() == (tmp_path / "two.bam").read_bytes()
    with pysam.AlignmentFile(tmp_path / "one.bam") as bam:
        assert dict(bam.header["PG"][-1]) == {"ID": "rigel", "PN": "rigel", "VN": __version__}
