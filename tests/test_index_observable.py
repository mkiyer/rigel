"""The index records the unobservable genome (`rigel.observable`): the runs of the reference no read pair is observed
at, written as ``unobservable.feather`` and checked at load.

Without an alignable store the mask is the FASTA's gaps, its runs of 100 or more unknown bases (``N`` or ``n``); with one
it is the store's zero set at its longest read-length bin — every base no covering pair was placed back at — so a short
N gap the store's pairs span stays observable and the read length the store measured best is the one the mask reads.
Every gate below holds the index against an enumeration of the same rule, one base at a time.

The store is `_index_builder.StandInStore`, the package's public surface over zero runs given per bin, so these gates
hold the index's windowing, stitching and reference policy, not the store's measure.
"""

from __future__ import annotations

import json
import logging
import sys
import types

import numpy as np
import pandas as pd
import pytest
from _bam_builder import R1_FWD, R2_REV, record, write_bam
from _index_builder import MINI_GTF, StandInStore, build_index, stand_in_store

import rigel.observable as OBS
from rigel.config import CONSTANTS, BamScanConfig, EMConfig, PipelineConfig
from rigel.index import MANIFEST_JSON, UNOBSERVABLE_FEATHER, IndexLoadError, TranscriptIndex
from rigel.observable import unknown_bases
from rigel.pipeline import run_pipeline


def _runs_of(flags) -> list[tuple[int, int]]:
    """The ``[start, end)`` runs of True, one base at a time."""
    flags = list(flags)
    runs, start = [], None
    for i, flag in enumerate(flags):
        if flag and start is None:
            start = i
        if not flag and start is not None:
            runs.append((start, i))
            start = None
    if start is not None:
        runs.append((start, len(flags)))
    return runs


def _sequence(length: int, edits: dict[int, str]) -> str:
    """``ACGT`` repeated to *length*, with each edit written over it at its position."""
    seq = list(("ACGT" * (length // 4 + 1))[:length])
    for pos, text in edits.items():
        seq[pos : pos + len(text)] = list(text)
    return "".join(seq)


#: A genome that exercises the unknown-base rule: a run at a reference's start, a single N, a lower-case run, a mixed
#: case run, an IUPAC code that is not unknown, a run ending at the reference's end, a reference with none, and one
#: that begins with a gap and holds a run too short to be one.
GENOME = {
    "chr1": _sequence(
        2000, {0: "NNN", 100: "N", 500: "nnnn", 700: "NnN", 800: "R", 1990: "N" * 10}
    ),
    "chr2": _sequence(1000, {}),
    "chr3": _sequence(500, {0: "N" * 300, 400: "NNN"}),
}


def _write_genome(base, genome=GENOME):
    import pysam

    fasta = base / "genome.fa"
    with open(fasta, "w") as f:
        for ref, seq in genome.items():
            f.write(f">{ref}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")
    pysam.faidx(str(fasta))
    gtf = base / "test.gtf"
    gtf.write_text(MINI_GTF)
    return fasta, gtf


def _expected(runs_by_ref: dict[str, list[tuple[int, int]]]) -> list[tuple[str, int, int]]:
    return [(ref, s, e) for ref, runs in runs_by_ref.items() for s, e in runs]


def _rows(index) -> list[tuple[str, int, int]]:
    df = index.unobservable_df
    return list(
        zip(df["ref"].astype(str), df["start"].astype(int), df["end"].astype(int), strict=True)
    )


def _manifest(index_dir) -> dict:
    return json.loads((index_dir / MANIFEST_JSON).read_text())


# ── the rule for a base ───────────────────────────────────────────────────────────────────────────


def test_a_base_is_unknown_iff_it_is_an_upper_or_lower_n():
    seq = "ACGTNnRrYyKkMmSsWwBbDdHhVv-.Xx"
    got = unknown_bases(seq)
    assert got.tolist() == [c in "Nn" for c in seq]


# ── without a store ───────────────────────────────────────────────────────────────────────────────


_GAP = CONSTANTS.fragment_length.min_gap_bases


def test_without_a_store_the_index_records_the_fastas_gaps(tmp_path):
    """A run of unknown bases as long as a gap is masked, in either case of the letter and at an end of a reference too.
    One a base shorter is not."""
    edits = {0: "N" * _GAP, 300: "N", 500: "n" * (_GAP - 1), 700: "Nn" * _GAP, 1900: "n" * _GAP}
    genome = {**GENOME, "chr1": _sequence(2000, edits)}
    fasta, gtf = _write_genome(tmp_path, genome)
    out = tmp_path / "idx"
    TranscriptIndex.build(fasta, gtf, out, write_tsv=False)
    runs = {ref: _runs_of(c in "Nn" for c in seq) for ref, seq in genome.items()}
    assert [len(r) for r in runs.values()] == [5, 0, 2]
    expected = _expected({ref: [(s, e) for s, e in r if e - s >= _GAP] for ref, r in runs.items()})
    assert expected == [
        ("chr1", 0, 100),
        ("chr1", 700, 900),
        ("chr1", 1900, 2000),
        ("chr3", 0, 300),
    ]
    assert _rows(TranscriptIndex.load(out)) == expected
    # and again through a second load: the file is the record, not the build's memory
    assert _rows(TranscriptIndex.load(out)) == expected

    observable = _manifest(out)["observable"]
    masked = sum(e - s for _r, s, e in expected)
    bases = {ref: len(seq) for ref, seq in genome.items()}
    assert observable["read_length"] is None
    assert observable["unobservable_bases"] == masked
    assert observable["observable_bases"] == sum(bases.values()) - masked


#: ``gF`` is spliced and 300 bases long, so its fragments of 281 to 290 have few places to start; ``gY`` has 700 bases.
_SHORT_AND_LONG = "".join(
    f'chr1\tt\texon\t{a + 1}\t{b}\t.\t+\t.\tgene_id "{g}"; transcript_id "{g}";\n'
    for g, a, b in (("gF", 1000, 1200), ("gF", 1600, 1700), ("gY", 5000, 5700))
)


def _quantified(base, unknown):
    """The transcripts' table of ten pairs of ``gF`` and a hundred of ``gY``, on a genome that holds N over *unknown*'s
    runs. The reads of ``gF`` lie on [1000, 1109) and from 1190 on: what is between them is never read."""
    index = build_index(base, _SHORT_AND_LONG, {"chr1": 20_000}, {"chr1": unknown})
    reads = []
    for name, pos, step, n, mate, cigar in (
        ("f", 1000, 0, 10, 1190, "10M400N90M"),
        ("y", 5000, 1, 100, 5190, "100M"),
    ):
        for i in range(n):
            reads += [
                record(f"{name}{i}", R1_FWD, pos + i, "100M", mate + step * i, nm=0),
                record(f"{name}{i}", R2_REV, mate + step * i, cigar, pos + i, nm=0),
            ]
    config = PipelineConfig(
        em=EMConfig(assignment_mode="fractional"), scan=BamScanConfig(total_threads=1)
    )
    run = run_pipeline(write_bam(base / "p.bam", reads, {"chr1": 20_000}), index, config=config)
    return run.estimator.get_counts_df(index).set_index("transcript_id")


@pytest.mark.parametrize(
    "unknown",
    [
        [(1180, 1181)],  # between the mates of gF
        [(1115, 1185)],  # nearly all that is between them
        [(1050, 1051)],  # inside their first reads, which an aligner places all the same
        [(5350, 5351)],  # inside gY
        [(1300, 1399), (3000, 3099)],  # in the intron and between the genes, a base short of a gap
    ],
)
def test_a_few_unknown_bases_move_no_length_count_or_tpm(tmp_path, unknown):
    """The mask takes starts from a transcript's length, and the scan drops no fragment for an unknown base. So where
    fragments lie over such bases, a length that leaves those starts out speaks of other fragments than the count: gF
    would keep its ten fragments on a length that allows none of them, and gY would lose nine tenths of its TPM to it."""
    (tmp_path / "known").mkdir()
    (tmp_path / "unknown").mkdir()
    want = _quantified(tmp_path / "known", [])
    assert want.loc["gF", "count"] == pytest.approx(10.0)
    assert want.loc["gF", "effective_length"] > 10.0
    pd.testing.assert_frame_equal(_quantified(tmp_path / "unknown", unknown), want)


# ── with a store ──────────────────────────────────────────────────────────────────────────────────


#: The store's measure of chr1 and chr2. At its longest bin (100) chr1's zero set holds its N runs but not the single N
#: at 100, a short gap the store's pairs span with both mates on known sequence, and a repeat at [400, 650) the shorter
#: bin (50) also reaches past; chr2 has a zero run across [930, 1000). chr3 is not in the store.
STORE_ZERO = {
    "chr1": {
        100: [(0, 3), (400, 650), (500, 504), (700, 703), (1990, 2000)],
        50: [(0, 3), (100, 101), (380, 700), (1990, 2000)],
    },
    "chr2": {100: [(930, 1000)], 50: [(900, 1000)]},
}


def _store(*, lengths=None, status="complete"):
    return StandInStore(
        lengths or {ref: len(GENOME[ref]) for ref in STORE_ZERO},
        bins=(50, 100),
        zero=STORE_ZERO,
        status=status,
    )


def _merged(runs):
    """Runs with overlaps and touches joined, ascending."""
    out = []
    for s, e in sorted(runs):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


@pytest.fixture
def store_build(tmp_path, monkeypatch):
    """Build with a stand-in store."""
    store_dir = tmp_path / "store"
    store_dir.mkdir()
    (store_dir / "zarr.json").write_text(
        "{}"
    )  # the manifest digests the store's path as a real build's does

    def build(store, out):
        stand_in_store(monkeypatch, store)
        fasta, gtf = _write_genome(tmp_path)
        TranscriptIndex.build(fasta, gtf, out, write_tsv=False, alignable_zarr_path=store_dir)
        return TranscriptIndex.load(out)

    return build


def test_index_publication_keeps_products_out_of_the_store_via_symlink(tmp_path, store_build):
    link = tmp_path / "link"
    link.symlink_to(tmp_path / "store", target_is_directory=True)
    with pytest.raises(ValueError, match="inside alignable_zarr"):
        store_build(_store(), link / "index")
    assert not (link / "index").exists()


def test_index_publication_rechecks_nested_store_contents(tmp_path, monkeypatch, store_build):
    """Modifying one chunk leaves the enclosing store's directory timestamps alone."""
    from rigel import index

    chunk = tmp_path / "store" / "chr1" / "c" / "0"
    chunk.parent.mkdir(parents=True)
    chunk.write_bytes(b"original")
    out = tmp_path / "idx"
    store_build(_store(), out)
    before = (out / MANIFEST_JSON).read_bytes()
    build = index._build_manifest

    def edit_chunk(*args, **kwargs):
        result = build(*args, **kwargs)
        chunk.write_bytes(b"modified")
        return result

    monkeypatch.setattr(index, "_build_manifest", edit_chunk)
    with pytest.raises(ValueError, match="alignable_zarr input changed"):
        store_build(_store(), out)
    assert (out / MANIFEST_JSON).read_bytes() == before


def test_nested_zarr_error_names_the_store_directory(tmp_path, monkeypatch):
    """Alignable opens an output directory. A misleading doubled path can hide this distinction."""
    inner = tmp_path / "store" / "mappability.zarr"
    inner.mkdir(parents=True)

    def open_store(path, *, cache_size):
        raise FileNotFoundError(f"{path}/mappability.zarr does not exist")

    monkeypatch.setitem(sys.modules, "alignable", types.SimpleNamespace(open=open_store))
    with pytest.raises(FileNotFoundError, match="--alignable-zarr") as exc:
        OBS.open_alignable_store(inner)
    assert str(inner.parent) in str(exc.value)
    with pytest.raises(FileNotFoundError, match="does not exist"):
        OBS.open_alignable_store(inner.parent)


def test_with_a_store_the_mask_is_its_zero_set_at_its_longest_bin(tmp_path, store_build, caplog):
    store = _store()
    with caplog.at_level(logging.WARNING, logger="rigel.observable"):
        index = store_build(store, tmp_path / "idx")
    expected = _expected(
        {
            "chr1": _merged(STORE_ZERO["chr1"][100]),
            "chr2": STORE_ZERO["chr2"][100],
            # not in the store: its gaps, and no run too short to be one
            "chr3": [(0, 300)],
        }
    )
    assert _rows(index) == expected
    assert ("chr1", 100, 101) not in _rows(index)  # an N gap pairs span is observable to the store
    assert {rl for *_x, rl in store.calls} == {100}  # the longest bin, and no other
    assert "chr3" in caplog.text  # the reference the store lacks is named

    observable = _manifest(tmp_path / "idx")["observable"]
    assert observable["read_length"] == 100
    assert observable["read_length_bins"] == [50, 100]
    assert observable["references_from_fasta"] == ["chr3"]
    masked = sum(e - s for _r, s, e in expected)
    assert observable["unobservable_bases"] == masked


@pytest.mark.parametrize("window", [1, 7, 64, 333, 10_000])
def test_the_window_moves_no_run(window, tmp_path, monkeypatch):
    """Runs cross window edges at every one of these windows (chr1's [400, 650) and [1990, 2000), chr2's [930, 1000));
    the mask read a window at a time is the mask read whole."""
    stand_in_store(monkeypatch, _store())
    fasta, _gtf = _write_genome(tmp_path)
    lengths = {ref: len(seq) for ref, seq in GENOME.items()}
    whole, _ = OBS.mask_from_store("stand-in", lengths, fasta, window=max(lengths.values()))
    got, _ = OBS.mask_from_store("stand-in", lengths, fasta, window=window)
    assert got.equals(whole)


@pytest.mark.parametrize(
    "store_kw, refusal",
    [
        ({"lengths": {"chr1": 1999, "chr2": 1000}}, "another length"),
        ({"lengths": {"1": 2000, "2": 1000}}, "None of the FASTA's"),
        ({"status": "partial"}, "not 'complete'"),
    ],
    ids=["another-assembly", "other-names", "unfinished"],
)
def test_a_store_for_another_genome_or_unfinished_is_refused_before_any_write(
    store_kw, refusal, tmp_path, store_build
):
    out = tmp_path / "idx"
    # an index already there, built from the same sources with no store
    fasta, gtf = _write_genome(tmp_path)
    TranscriptIndex.build(fasta, gtf, out, write_tsv=False)
    before = _rows(TranscriptIndex.load(out))
    with pytest.raises(ValueError, match=refusal):
        store_build(_store(**store_kw), out)
    # refused before the first write: the index it would have replaced still loads, unchanged
    assert _rows(TranscriptIndex.load(out)) == before


def test_a_store_that_cannot_be_read_refuses_the_build_and_keeps_the_index(tmp_path, monkeypatch):
    """The store is read before the first write, so a mistyped path refuses the build and leaves the working index
    in place, rather than failing after its manifest is deleted and leaving one that cannot be loaded. The refusal is
    the index's own, whatever the companion package would make of the path: here it would open anything."""
    fasta, gtf = _write_genome(tmp_path)
    out = tmp_path / "idx"
    TranscriptIndex.build(fasta, gtf, out, write_tsv=False)
    monkeypatch.setitem(
        sys.modules, "alignable", types.SimpleNamespace(open=lambda path, **_: _store())
    )
    with pytest.raises(FileNotFoundError, match="no_such_store"):
        TranscriptIndex.build(fasta, gtf, out, alignable_zarr_path=tmp_path / "no_such_store")
    assert (out / MANIFEST_JSON).exists()
    TranscriptIndex.load(out)


# ── at load ───────────────────────────────────────────────────────────────────────────────────────


@pytest.mark.parametrize(
    "corrupt, message",
    [
        (lambda df: df.iloc[[1, 0, 2, 3, 4, 5]], "ascending and merged"),
        (lambda df: df.assign(end=np.where(df.index == 0, 101, df["end"])), "ascending and merged"),
        (lambda df: df.assign(end=np.where(df.index == 0, 100, df["end"])), "ascending and merged"),
        (
            lambda df: df.assign(end=np.where(df.index == 4, 2001, df["end"])),
            "outside its reference",
        ),
        (lambda df: df.assign(end=np.where(df.index == 0, 0, df["end"])), "empty or outside"),
        (
            lambda df: df.assign(ref=np.where(df.index == 5, "chrX", df["ref"])),
            "references the index lacks",
        ),
        (lambda df: df.rename(columns={"end": "stop"}), "columns"),
    ],
)
def test_the_load_refuses_a_mask_that_is_not_merged_runs_inside_the_references(
    corrupt, message, tmp_path
):
    fasta, gtf = _write_genome(tmp_path)
    out = tmp_path / "idx"
    TranscriptIndex.build(fasta, gtf, out, write_tsv=False)
    every = OBS._frame({ref: OBS.unknown_runs(seq) for ref, seq in GENOME.items()})
    corrupt(every).reset_index(drop=True).to_feather(out / UNOBSERVABLE_FEATHER)
    with pytest.raises(IndexLoadError, match=message):
        TranscriptIndex.load(out)


def test_an_index_without_the_mask_is_refused(tmp_path):
    fasta, gtf = _write_genome(tmp_path)
    out = tmp_path / "idx"
    TranscriptIndex.build(fasta, gtf, out, write_tsv=False)
    (out / UNOBSERVABLE_FEATHER).unlink()
    with pytest.raises(IndexLoadError, match=UNOBSERVABLE_FEATHER):
        TranscriptIndex.load(out)
    # and one of the format before the mask, whatever files it holds
    TranscriptIndex.build(fasta, gtf, out, write_tsv=False)
    manifest = _manifest(out)
    manifest["format_version"] = 10
    (out / MANIFEST_JSON).write_text(json.dumps(manifest))
    with pytest.raises(IndexLoadError, match="format_version=10"):
        TranscriptIndex.load(out)


# ── what a run reports of it ──────────────────────────────────────────────────────────────────────


def _per_reference(index) -> dict[str, dict[str, int]]:
    """The enumeration: each reference's masked bases, one run at a time, against its length."""
    df = index.unobservable_df
    masked = {ref: 0 for ref in index.ref_lengths}
    for ref, s, e in zip(df["ref"].astype(str), df["start"], df["end"], strict=True):
        masked[ref] += int(e - s)
    return {
        ref: {"observable_bases": int(n) - masked[ref], "unobservable_bases": masked[ref]}
        for ref, n in index.ref_lengths.items()
    }


def test_a_run_reports_the_mask_without_a_store(tmp_path):
    """`summary.json`'s observable genome: the index's own record of what the mask is, its bases per reference as an
    enumeration counts them, and no store."""
    from rigel import quant_writer

    fasta, gtf = _write_genome(tmp_path)
    TranscriptIndex.build(fasta, gtf, tmp_path / "idx", write_tsv=False)
    index = TranscriptIndex.load(tmp_path / "idx")
    block = quant_writer.observable_genome_summary(index)
    record = _manifest(tmp_path / "idx")["observable"]
    assert block["rule"] == record["rule"] and block["read_length"] is None
    assert block["store"] is None
    assert block["by_reference"] == _per_reference(index)
    assert (
        block["observable_bases"]
        == record["observable_bases"]
        == sum(v["observable_bases"] for v in block["by_reference"].values())
    )
    assert block["unobservable_bases"] == record["unobservable_bases"]


def test_a_run_reports_the_mask_and_its_store(tmp_path, store_build):
    """With a store, the block names the store the mask was read from: its aligner, the bins and the bin read, the
    fragment model it tiled, and the references it lacks, masked at their gaps."""
    from rigel import quant_writer

    index = store_build(_store(), tmp_path / "idx")
    block = quant_writer.observable_genome_summary(index)
    record = _manifest(tmp_path / "idx")["observable"]
    assert block["rule"] == record["rule"] and block["read_length"] == 100
    assert block["store"] == {
        "aligner": "star",
        "aligner_version": "2.7.11b",
        "read_length_bins": [50, 100],
        "frag_len_mean": 250,
        "frag_len_sd": 50,
        "error_rate": 0.01,
        "references_from_fasta": ["chr3"],
    }
    assert block["by_reference"] == _per_reference(index)
    assert block["unobservable_bases"] == record["unobservable_bases"]
