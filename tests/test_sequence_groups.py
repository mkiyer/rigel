"""Identical mature sequences, independent of annotation geometry and solver."""

import json
from hashlib import sha256
from itertools import product

import numpy as np
import pandas as pd
import pytest
import yaml

from _bam_builder import R1_FWD, R2_REV, record, write_bam
from _index_builder import write_fasta_sequences
from rigel import cli
from rigel.index import TRANSCRIPTS_FEATHER, TRANSCRIPTS_TSV, TranscriptIndex
from rigel.sequence_groups import SequenceGroups


@pytest.fixture(scope="module")
def reference(tmp_path_factory):
    base = tmp_path_factory.mktemp("copies")
    # The negative-strand transcript has two exons in ascending genomic
    # order. Only reverse-complementing the *whole* splice gives the copy.
    first = "GAACT" * 110 + "acmry"
    last = "CAT" * 250 + "BDHVN"
    copy = "NBDHV" + "ATG" * 250 + "RYKGT" + "AGTTC" * 110
    genome = {
        "z": first + "A" * 200 + last,
        "a": copy.lower() + "G" * 510,
        "b": copy[:-1] + "T" + "C" * 510,
        "untouched": "N" * 100,
    }
    fasta = write_fasta_sequences(base / "test.fa", genome)
    gtf = base / "test.gtf"
    gtf.write_text(
        "".join(
            f'{ref}\tt\texon\t{lo}\t{hi}\t.\t{strand}\t.\tgene_id "g{ref}"; transcript_id "{tx}";\n'
            for ref, tx, strand, lo, hi in [
                ("a", "NA", "+", 1, len(copy)),
                ("b", "near", "+", 1, len(copy)),
                ("z", "negative", "-", 1, len(first)),
                ("z", "negative", "-", 1 + len(first) + 200, len(genome["z"])),
            ]
        )
    )
    directory = base / "index"
    TranscriptIndex.build(fasta, gtf, directory)
    return directory, fasta, sha256(copy.encode()).hexdigest()


def test_repeats_exclude_spans_and_single_base_differences(reference, tmp_path):
    directory, fasta, key = reference
    index = TranscriptIndex.load(directory)
    relocated = tmp_path / "reference.fa"
    relocated.write_bytes(fasta.read_bytes())
    groups = SequenceGroups.from_reference(index, relocated)
    assert not (tmp_path / "reference.fa.fai").exists()
    assert groups.fasta_sha256 == sha256(fasta.read_bytes()).hexdigest()
    assert set(groups.repeats) == {key}
    assert sorted(groups.repeats[key]) == ["NA", "negative"]
    # Even a stale sidecar must be ignored.
    (tmp_path / "reference.fa.fai").write_text("stale")
    assert SequenceGroups.from_reference(index, relocated) == groups
    assert (tmp_path / "reference.fa.fai").read_text() == "stale"


def test_the_index_holds_the_digest_of_every_annotated_transcript(reference):
    """The transcript table's digests are those read from the FASTA: the copies share one, a single other base makes
    another, and a synthetic span has none."""
    directory, fasta, key = reference
    table = pd.read_feather(directory / TRANSCRIPTS_FEATHER)
    # 32 bytes in the table, and hex in its mirror
    mirror = pd.read_csv(directory / TRANSCRIPTS_TSV, sep="\t", keep_default_na=False)
    table["sequence_sha256"] = [x.hex() if x else "" for x in table["sequence_sha256"]]
    assert mirror["sequence_sha256"].tolist() == table["sequence_sha256"].tolist()
    digest = dict(zip(table["t_id"], table["sequence_sha256"], strict=True))
    assert digest["NA"] == digest["negative"] == key
    near = table.loc[~table["is_synthetic"] & (table["t_id"] == "near"), "sequence_sha256"]
    assert len(near.item()) == 64 and near.item() != key
    assert table["is_synthetic"].any()
    assert set(table.loc[table["is_synthetic"], "sequence_sha256"]) == {""}
    members = table[~table["is_synthetic"]].groupby("sequence_sha256")["t_id"].agg(sorted)
    from_fasta = SequenceGroups.from_reference(TranscriptIndex.load(directory), fasta).repeats
    assert members[members.str.len() > 1].to_dict() == {k: sorted(v) for k, v in from_fasta.items()}


@pytest.mark.parametrize(
    "failure", ["digest", "strand", "length", "reference", "symbols", "changed"]
)
def test_source_integrity(reference, failure, tmp_path, monkeypatch):
    directory, fasta, _ = reference
    index = TranscriptIndex.load(directory)
    if failure == "digest":
        index.manifest["sources"]["fasta"] = None
    if failure == "length":
        index.t_df.loc[index.t_df["t_id"] == "NA", "length"] = 10
    if failure == "strand":
        index.t_df.loc[index.t_df["t_id"] == "NA", "strand"] = 0
    if failure == "reference":
        index.ref_lengths["z"] += 1
    if failure == "symbols":
        bad = tmp_path / "unknown.fa"
        bad.write_text(fasta.read_text().replace("GAACT", "GAA-X"))
        index.manifest["sources"]["fasta"]["sha256"] = sha256(bad.read_bytes()).hexdigest()
        fasta = bad
    if failure == "changed":
        from rigel import sequence_groups

        original = sequence_groups.source_record

        def replace(path):
            result = original(path)
            tmp = tmp_path / "next.fa"
            tmp.write_bytes(path.read_bytes())
            tmp.replace(path)
            return result

        monkeypatch.setattr(sequence_groups, "source_record", replace)
        source = tmp_path / "original.fa"
        source.write_bytes(fasta.read_bytes())
        fasta = source
    with pytest.raises(ValueError, match="SHA-256|length|strand|IUPAC|changed"):
        SequenceGroups.from_reference(index, fasta)


def test_marginal_ranges_match_exhaustive_allocations():
    # Multiple owners for two classes, two copies of X in the same gene,
    # zero-count class and a within-gene repeat. IDs and genes are unsorted.
    copies = {"X": ("a", "b", "c", "d"), "Y": ("e", "f"), "Z": ("g", "h"), "W": ("j", "k")}
    groups = SequenceGroups("source", copies)
    tx = (
        pd.DataFrame(
            {
                "transcript_id": list("abcdefghijk"),
                "gene_id": list("ppqrrpqqpqs"),
                "count": [2.0, 1.5, 0.0, 1.0, 1.0, 3.0, 2.0, 1.0, 0.25, 0.0, 0.0],
            }
        )
        .iloc[::-1]
        .reset_index(drop=True)
    )
    genes = tx.groupby("gene_id", as_index=False, sort=False)["count"].sum()
    original = tx.copy()
    prior = genes.copy()
    groups.annotate(tx, genes)
    pd.testing.assert_frame_equal(tx[original.columns], original)
    pd.testing.assert_frame_equal(genes[prior.columns], prior)
    counts = tx.set_index("transcript_id")
    for members in copies.values():
        rows = counts.loc[list(members)]
        assert (rows["sequence_count"] == rows["count"].sum()).all()
        assert (rows["sequence_n_genes"] == rows["gene_id"].nunique()).all()
    allocations = []
    for assignment in product(*copies.values()):
        values = counts["count"].copy()
        for members, name in zip(copies.values(), assignment, strict=True):
            total = values.loc[list(members)].sum()
            values.loc[list(members)] = 0
            values.loc[name] = total
        allocations.append(values.groupby(counts["gene_id"]).sum().reindex(genes.gene_id))
    np.testing.assert_equal(genes.sequence_min_count.to_numpy(), np.min(allocations, axis=0))
    np.testing.assert_equal(genes.sequence_max_count.to_numpy(), np.max(allocations, axis=0))
    assert counts.at["i", "sequence_id"] == "."
    assert groups.summary(tx) == dict(
        fasta_sha256="source",
        repeated_sequences=4,
        member_transcripts=10,
        cross_gene_sequences=3,
        affected_genes=4,
    )


def test_no_shared_sequences():
    tx = pd.DataFrame(dict(transcript_id=["a", "b"], gene_id=["g", "g"], count=[10, 100]))
    genes = pd.DataFrame(dict(gene_id=["g"], count=[110]))
    groups = SequenceGroups("source", {})
    groups.annotate(tx, genes)
    assert tx.sequence_id.tolist() == [".", "."]
    assert tx.sequence_count.tolist() == tx.sequence_n_genes.tolist() == [0, 0]
    assert genes.sequence_min_count.tolist() == genes.sequence_max_count.tolist() == [110]
    assert groups.summary(tx)["member_transcripts"] == 0


def _quant(*args):
    return cli.quant_command(cli.build_parser().parse_args(["quant", *map(str, args)]))


@pytest.fixture
def inputs(reference, tmp_path):
    directory, _, _ = reference
    records = []
    for i in range(160):
        # Positive mass on one member through a unique splice junction.
        pos = 515
        mate = 825 + i
        records.extend(
            [
                record(f"r{i}", R1_FWD, pos, "40M200N35M", mate, ref=0, nm=0, xs="-"),
                record(f"r{i}", R2_REV, mate, "75M", pos, ref=0, nm=0),
            ]
        )
    bam = write_bam(tmp_path / "in.bam", records, TranscriptIndex.load(directory).ref_lengths)
    return ["--index", directory, "--bam", bam, "--threads", 1]


@pytest.mark.parametrize("mode", ["vbem", "map"])
def test_cli_exact_replay_and_no_fit_change(reference, inputs, tmp_path, mode):
    _, fasta, key = reference
    out = tmp_path / "out"
    baseline = tmp_path / "baseline"
    options = [*inputs, "--em-mode", mode, "--assignment-mode", "fractional"]
    assert _quant(*options, "-o", baseline) == 0
    assert _quant(*options, "-o", out, "--sequence-reference", fasta, "--tsv") == 0
    config = yaml.safe_load((out / "config.yaml").read_text())
    summary = json.loads((out / "summary.json").read_text())
    assert (
        config["sequence_reference"]
        == summary["command"]["arguments"]["sequence_reference"]
        == str(fasta.resolve())
    )
    assert summary["sequence_groups"]["cross_gene_sequences"] == 1
    assert summary["sequence_groups"]["fasta_sha256"] == sha256(fasta.read_bytes()).hexdigest()
    assert "sequence_groups" not in json.loads((baseline / "summary.json").read_text())
    for table in ("quant", "gene_quant", "loci", "nascent_quant"):
        before = pd.read_feather(baseline / f"{table}.feather")
        after = pd.read_feather(out / f"{table}.feather")
        pd.testing.assert_frame_equal(after[before.columns], before, check_exact=True)
    tx = pd.read_feather(out / "quant.feather")
    assert tx.sequence_id.tolist() == [key, ".", key]
    assert tx.sequence_count[0] == tx.sequence_count[2] > 0
    assert tx.sequence_n_genes.tolist() == [2, 0, 2]
    assert (
        pd.read_csv(out / "quant.tsv", sep="\t", keep_default_na=False).sequence_id.tolist()
        == tx.sequence_id.tolist()
    )
    genes = pd.read_feather(out / "gene_quant.feather")
    assert genes.sequence_max_count.tolist() == [tx.sequence_count[0], 0, tx.sequence_count[0]]
    assert genes.sequence_min_count.sum() == 0
    assert _quant("--config", out / "config.yaml") == 0
    pd.testing.assert_frame_equal(pd.read_feather(out / "quant.feather"), tx, check_exact=True)
    assert _quant(*options, "-o", out) == 0
    assert "sequence_id" not in pd.read_feather(out / "quant.feather")
    assert not (out / "quant.tsv").exists()


@pytest.mark.parametrize("error", ["wrong", "missing", "managed", "annotated", "invalid"])
def test_fail_before_scan_or_publication(reference, inputs, tmp_path, error, monkeypatch):
    _, fasta, _ = reference
    out = tmp_path / "out"
    out.mkdir()
    path = tmp_path / "in.fa"
    extra = []
    if error == "wrong":
        path.write_bytes(fasta.read_bytes() + b"\n")
    if error == "managed":
        path = out / "quant.feather"
        path.write_bytes(fasta.read_bytes())
    if error == "annotated":
        path.write_bytes(fasta.read_bytes())
        other = tmp_path / "out.bam"
        other.hardlink_to(path)
        extra = ["--annotated-bam", other]
    if error == "invalid":
        config = tmp_path / "bad.yml"
        config.write_text("sequence_reference: true\n")
        extra = ["--config", config]
    else:
        extra.extend(["--sequence-reference", path])
    before = path.read_bytes() if path.exists() else None
    monkeypatch.setattr("rigel.pipeline.run_pipeline", lambda *a, **kw: pytest.fail("scanned"))
    with pytest.raises(SystemExit, match="--sequence-reference|would replace the input"):
        _quant(*inputs, "-o", out, *extra)
    assert not (out / "summary.json").exists()
    if before is not None:
        assert path.read_bytes() == before
