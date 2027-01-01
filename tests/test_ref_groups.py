"""The groups of an index's references (``rigel index --ref-groups``).

A table puts every reference of the FASTA into one group. It is refused where it does not cover them exactly, and where
a group has no sequence between genes to read a gDNA background from.
"""

from __future__ import annotations

import json
import logging

import pandas as pd
import pytest
from _index_builder import write_fasta

from rigel import cli
from rigel.config import BamScanConfig
from rigel.index import (
    INDEX_FORMAT_VERSION,
    MANIFEST_JSON,
    REF_LENGTHS_FEATHER,
    TranscriptIndex,
)

REFS = {"chrH1": 4000, "chrH2": 4000, "chrV": 3000}


def _gene(ref, start, end, name):
    return (
        f'{ref}\tt\texon\t{start + 1}\t{end}\t.\t+\t.\tgene_id "{name}"; transcript_id "{name}";\n'
    )


#: A host with sequence between genes, and a virus whose genes fill it.
HOST = _gene("chrH1", 500, 1500, "GH")
PACKED = _gene("chrV", 0, 1800, "GV1") + _gene("chrV", 1800, 3000, "GV2")
TWO_GROUPS = "chrH1\thost\nchrH2\thost\nchrV\tvirus\n"


def _build(base, groups: str | None, gtf: str = HOST, unknown=None):
    """The index directory `rigel index` writes, through the command line."""
    base.mkdir(parents=True, exist_ok=True)
    fasta = write_fasta(base / "genome.fa", REFS, unknown)
    (base / "genes.gtf").write_text(gtf)
    command = ["index", "--fasta", str(fasta), "--gtf", str(base / "genes.gtf"), "--no-mappability"]
    command += ["--no-tsv", "-o", str(base / "index")]
    if groups is not None:
        (base / "groups.tsv").write_text(groups)
        command += ["--ref-groups", str(base / "groups.tsv")]
    args = cli.build_parser().parse_args(command)
    assert args.func(args) == 0
    return base / "index"


def test_every_reference_has_its_group_and_the_manifest_names_the_table(tmp_path):
    out = _build(tmp_path, f"# which genome\nref\tgroup\n{TWO_GROUPS}\n")
    manifest = json.loads((out / MANIFEST_JSON).read_text())
    assert manifest["format_version"] == INDEX_FORMAT_VERSION == 16
    source = manifest["sources"]["ref_groups"]
    assert source["path"] == str((tmp_path / "groups.tsv").resolve())
    assert len(source["sha256"]) == 64
    table = pd.read_feather(out / REF_LENGTHS_FEATHER)
    assert table["ref"].tolist() == list(REFS)
    assert table["group"].tolist() == ["host", "host", "virus"]
    index = TranscriptIndex.load(out)
    assert index.ref_groups == {"chrH1": "host", "chrH2": "host", "chrV": "virus"}
    assert index.group_names == ("host", "virus")
    assert index.ref_group_ids.tolist() == [0, 0, 1]
    assert index.has_multiple_groups


def test_without_a_table_all_references_are_one_group(tmp_path):
    out = _build(tmp_path, None)
    assert json.loads((out / MANIFEST_JSON).read_text())["sources"]["ref_groups"] is None
    index = TranscriptIndex.load(out)
    assert set(index.ref_groups.values()) == {"default"}
    assert not index.has_multiple_groups


@pytest.mark.parametrize(
    "table, refusal",
    [
        ("chrH1\thost\nchrH2\thost\n", "missing 1 FASTA reference"),
        (TWO_GROUPS + "chrX\thost\n", "not present in the FASTA"),
        (TWO_GROUPS + "chrH1\tvirus\n", "duplicate reference"),
        ("chrH1\thost\textra\nchrH2\thost\nchrV\tvirus\n", "expected 2 tab-separated"),
        ("chrH1\t\nchrH2\thost\nchrV\tvirus\n", "must be non-empty"),
    ],
    ids=["partial", "unknown", "duplicate", "columns", "empty"],
)
def test_a_table_that_does_not_cover_the_references_exactly_is_refused(table, refusal, tmp_path):
    with pytest.raises(SystemExit, match=refusal):
        _build(tmp_path, table)
    assert not (tmp_path / "index" / MANIFEST_JSON).exists()


@pytest.mark.parametrize("unknown", [None, {"chrV": [(1800, 2000)]}], ids=["packed", "only a gap"])
def test_a_group_with_nothing_between_its_genes_is_refused(unknown, tmp_path):
    """Its gDNA background would rest on nothing. A gap is not sequence, so one between two genes does not help."""
    gtf = HOST + PACKED
    if unknown:
        gtf = HOST + _gene("chrV", 0, 1800, "GV1") + _gene("chrV", 2000, 3000, "GV2")
    with pytest.raises(SystemExit, match="virus have no sequence between genes"):
        _build(tmp_path, TWO_GROUPS, gtf, unknown)
    assert not (tmp_path / "index" / MANIFEST_JSON).exists()
    # one group for both, and the same genome is taken
    _build(tmp_path, TWO_GROUPS.replace("virus", "host"), gtf, unknown)


@pytest.mark.parametrize("short", [1, 0], ids=["a base short", "long enough"])
def test_a_group_with_little_between_its_genes_is_warned_of(short, tmp_path, caplog):
    """The longest stretch between genes is held against the longest fragment a scan keeps."""
    stretch = BamScanConfig.max_frag_length - short
    gtf = HOST + _gene("chrV", 0, 3000 - stretch, "GV")
    with caplog.at_level(logging.WARNING, logger="rigel.index"):
        _build(tmp_path, TWO_GROUPS, gtf)
    assert (f"virus ({stretch:,} bases)" in caplog.text) == bool(short)
