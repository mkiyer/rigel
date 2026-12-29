"""Regression tests for GTF parsing, transcript/index build hardening, splice-graph validation, and store cleanup."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from _index_builder import MINI_GTF, StandInStore, stand_in_store, write_fasta

from rigel import index as index_module
from rigel import observable as obs_module
from rigel.calibration.splice_graph import build_splice_graph, validate_graph
from rigel.gtf import GTFRecord
from rigel.index import (
    EDGES_TSV,
    INDEX_FORMAT_VERSION,
    INTERVALS_TSV,
    MANIFEST_JSON,
    REF_LENGTHS_TSV,
    REGIONS_TSV,
    SJ_TSV,
    TRANSCRIPT_ALIASES_TSV,
    SJ_FEATHER,
    TRANSCRIPTS_FEATHER,
    TRANSCRIPTS_TSV,
    UNOBSERVABLE_TSV,
    IndexLoadError,
    TranscriptIndex,
    _add_nascent_spans,
    _merged_spans,
    _on_the_fasta,
    create_nascent_spans,
)
from rigel.transcript import Transcript
from rigel.types import Interval, Strand


def _write_gtf(tmp_path: Path, lines: list[str], name: str = "ann.gtf") -> Path:
    path = tmp_path / name
    path.write_text("".join(lines))
    return path


def _mini_sources(base: Path) -> tuple[Path, Path]:
    fasta = write_fasta(base / "genome.fa", {"chr1": 2000})
    gtf = base / "test.gtf"
    gtf.write_text(MINI_GTF)
    return fasta, gtf


# ---------------------------------------------------------------------------
# 1. Empty/whitespace IDs, RefSeq gene fallback, and malformed GTF attributes
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bad_line, expected",
    [
        (
            'chr1\tRefSeq\texon\t300\t400\t.\t+\t.\tgene_id "g2"; transcript_id "";\n',
            "transcript_id",
        ),
        (
            'chr1\tRefSeq\texon\t300\t400\t.\t+\t.\tgene_id "g2"; transcript_id "   ";\n',
            "transcript_id",
        ),
        (
            'chr1\tRefSeq\texon\t300\t400\t.\t+\t.\tgene_id ""; transcript_id "t2";\n',
            "gene_id",
        ),
        (
            'chr1\tRefSeq\texon\t300\t400\t.\t+\t.\tgene_id " \t "; transcript_id "t2";\n',
            "gene_id",
        ),
    ],
    ids=["empty-tid", "blank-tid", "empty-gid", "blank-gid"],
)
def test_empty_or_whitespace_ids_follow_parse_mode(tmp_path: Path, bad_line: str, expected: str):
    gtf = _write_gtf(
        tmp_path,
        [
            'chr1\ttest\texon\t100\t200\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n',
            bad_line,
        ],
    )
    with pytest.raises(ValueError, match=expected):
        Transcript.read_gtf(str(gtf), parse_mode="strict")
    tx = Transcript.read_gtf(str(gtf), parse_mode="warn-skip")
    assert [t.t_id for t in tx] == ["t1"]


def test_refseq_gene_attribute_fallback_for_g_name(tmp_path: Path):
    gtf = _write_gtf(
        tmp_path,
        [
            'chr1\tRefSeq\texon\t100\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene "TP53";\n',
            'chr1\tRefSeq\texon\t300\t400\t.\t+\t.\tgene_id "G2"; transcript_id "T2"; gene_name ""; gene "BRCA1";\n',
            'chr1\tGENCODE\texon\t500\t600\t.\t+\t.\tgene_id "G3"; transcript_id "T3"; gene_name "MYC"; gene "OTHER";\n',
        ],
    )
    by_id = {t.t_id: t for t in Transcript.read_gtf(str(gtf), parse_mode="strict")}
    assert by_id["T1"].g_name == "TP53"
    assert by_id["T2"].g_name == "BRCA1"
    assert by_id["T3"].g_name == "MYC"


@pytest.mark.parametrize(
    "bad_col9",
    [
        'gene_id "g1" transcript_id "t1";',
        'gene_id g1 transcript_id "t1";',
        "gene_id g1 transcript_id t1;",
        "product  ;",
        'gene_id "unterminated;',
        'product "unterminated\\"',
        "ID=gene1;Name=TP53",
        "Name=my gene",
        'gene_id "g1"; trailing_junk',
    ],
    ids=[
        "missing-semicolon-quoted",
        "missing-semicolon-unquoted-to-quoted",
        "missing-semicolon-unquoted",
        "blank-unquoted-value",
        "unterminated-quote",
        "unterminated-escaped-quote",
        "gff3-kv",
        "gff3-kv-with-space",
        "trailing-junk",
    ],
)
def test_malformed_gtf_column9_is_rejected(bad_col9: str):
    line = f"chr1\tsrc\texon\t100\t200\t.\t+\t.\t{bad_col9}\n"
    with pytest.raises(ValueError, match="Malformed GTF attributes"):
        GTFRecord.from_str(line)
    assert list(GTFRecord.parse([line], parse_mode="warn-skip")) == []


def test_valid_gtf_column9_edge_cases_parse_cleanly():
    r_semi_in_quote = GTFRecord.from_str(
        'chr1\tsrc\texon\t100\t200\t.\t+\t.\tgene_id "g1"; note "a; b"; transcript_id "t1";   \n'
    )
    assert r_semi_in_quote.attrs == {"gene_id": "g1", "note": "a; b", "transcript_id": "t1"}

    r_empty = GTFRecord.from_str("chr1\tsrc\tgene\t100\t200\t.\t+\t.\t\n")
    assert r_empty.attrs == {} and r_empty.tags == set()

    r_blank = GTFRecord.from_str("chr1\tsrc\tgene\t100\t200\t.\t+\t.\t   \n")
    assert r_blank.attrs == {} and r_blank.tags == set()

    r_dot = GTFRecord.from_str("chr1\tsrc\tgene\t100\t200\t.\t+\t.\t.\n")
    assert r_dot.attrs == {} and r_dot.tags == set()

    r_dot_ws = GTFRecord.from_str("chr1\tsrc\tgene\t100\t200\t.\t+\t.\t . \n")
    assert r_dot_ws.attrs == {} and r_dot_ws.tags == set()


def test_escaped_quotes_and_backslashes_in_quoted_gtf_values_round_trip():
    line = (
        "chr1\tRefSeq\texon\t100\t200\t.\t+\t.\t"
        'gene_id "g1"; product "5\\"-nucleotidase"; note "ends_with_slash\\\\"; transcript_id "t1";\n'
    )
    rec = GTFRecord.from_str(line)
    assert rec.attrs == {
        "gene_id": "g1",
        "product": '5"-nucleotidase',
        "note": "ends_with_slash\\",
        "transcript_id": "t1",
    }
    round_tripped = GTFRecord.from_str(str(rec))
    assert round_tripped.attrs == rec.attrs


# ---------------------------------------------------------------------------
# 2. Non-positive 1-based start coordinates and CRLF / trailing-tab handling
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("start_col", ["0", "-10"])
def test_non_positive_gtf_start_rejected(start_col: str):
    line = f'chr1\tsrc\texon\t{start_col}\t200\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
    with pytest.raises(ValueError, match="non-positive start"):
        GTFRecord.from_str(line)
    assert list(GTFRecord.parse([line], parse_mode="warn-skip")) == []


def test_gtf_1bp_at_start_of_contig_is_valid():
    r = GTFRecord.from_str('chr1\tsrc\texon\t1\t1\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n')
    assert (r.start, r.end) == (0, 1)


def test_on_the_fasta_rejects_negative_start():
    bad = Transcript(
        ref="chr1",
        strand=Strand.POS,
        exons=[Interval(-1, 100)],
        t_id="t_neg",
        g_id="g1",
    )
    good = Transcript(
        ref="chr1",
        strand=Strand.POS,
        exons=[Interval(0, 100)],
        t_id="t_ok",
        g_id="g1",
    )
    with pytest.raises(ValueError, match="t_neg.*before 0"):
        _on_the_fasta([bad, good], {"chr1": 500}, "strict")
    kept = _on_the_fasta([bad, good], {"chr1": 500}, "warn-skip")
    assert [t.t_id for t in kept] == ["t_ok"]


def test_crlf_and_empty_column9_preserved_in_parse_and_from_str():
    lines = [
        "# comment with crlf\r\n",
        "   \r\n",
        "chr1\tsrc\tgene\t1\t50\t.\t+\t.\t\r\n",
        'chr1\tsrc\texon\t10\t20\t.\t+\t.\tgene_id "g1"; transcript_id "t1"\r\n',
    ]
    records = list(GTFRecord.parse(lines, parse_mode="strict"))
    assert len(records) == 2
    assert records[0].feature == "gene" and records[0].attrs == {}
    assert records[1].attrs == {"gene_id": "g1", "transcript_id": "t1"}

    direct = GTFRecord.from_str("chr1\tsrc\tgene\t1\t50\t.\t+\t.\t\r\n")
    assert direct.attrs == {}


# ---------------------------------------------------------------------------
# 3. Atomic build, pre-validation, stale TSV cleanup, manifest & error wrapping
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("fail_target", ["_add_nascent_spans", "source_record"])
def test_build_failure_before_publish_preserves_existing_index_and_avoids_mkdir(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fail_target: str
):
    fasta, gtf = _mini_sources(tmp_path)

    # First build a valid existing index.
    existing = tmp_path / "existing"
    TranscriptIndex.build(fasta, gtf, existing, write_tsv=False)
    before = {p.name: p.read_bytes() for p in existing.iterdir()}

    def boom(*_args, **_kwargs):
        raise RuntimeError("injected pre-publish failure")

    monkeypatch.setattr(index_module, fail_target, boom)

    # Fresh output_dir must not be created when pre-publish steps fail.
    fresh = tmp_path / "fresh"
    with pytest.raises(RuntimeError, match="injected pre-publish failure"):
        TranscriptIndex.build(fasta, gtf, fresh, write_tsv=False)
    assert not fresh.exists()

    # Existing output_dir must remain completely untouched and loadable.
    with pytest.raises(RuntimeError, match="injected pre-publish failure"):
        TranscriptIndex.build(fasta, gtf, existing, write_tsv=False)
    assert {p.name: p.read_bytes() for p in existing.iterdir()} == before
    assert TranscriptIndex.load(existing).num_transcripts == 5


def test_build_failure_in_validate_graph_preserves_existing_index(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    from rigel.calibration import splice_graph

    fasta, gtf = _mini_sources(tmp_path)
    existing = tmp_path / "existing"
    TranscriptIndex.build(fasta, gtf, existing, write_tsv=False)
    before = {p.name: p.read_bytes() for p in existing.iterdir()}

    def bad_graph(*_args, **_kwargs):
        raise ValueError("injected graph failure")

    with monkeypatch.context() as mp:
        mp.setattr(splice_graph, "validate_graph", bad_graph)

        fresh = tmp_path / "fresh"
        with pytest.raises(ValueError, match="injected graph failure"):
            TranscriptIndex.build(fasta, gtf, fresh, write_tsv=False)
        assert not fresh.exists()

        with pytest.raises(ValueError, match="injected graph failure"):
            TranscriptIndex.build(fasta, gtf, existing, write_tsv=False)
    assert {p.name: p.read_bytes() for p in existing.iterdir()} == before
    assert TranscriptIndex.load(existing).num_transcripts == 5


def test_build_atomic_publish_leaves_no_tmp_siblings_on_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    fasta, gtf = _mini_sources(tmp_path)
    idx_dir = tmp_path / "idx"

    orig_to_feather = pd.DataFrame.to_feather
    calls = 0

    def fail_on_second(self, path, *args, **kwargs):
        nonlocal calls
        calls += 1
        if calls == 2:
            Path(path).write_bytes(b"partial")
            raise OSError("disk full")
        return orig_to_feather(self, path, *args, **kwargs)

    monkeypatch.setattr(pd.DataFrame, "to_feather", fail_on_second)
    with pytest.raises(OSError, match="disk full"):
        TranscriptIndex.build(fasta, gtf, idx_dir, write_tsv=False)
    assert not list(idx_dir.glob("*.tmp"))
    assert not (idx_dir / MANIFEST_JSON).exists()


def test_rebuild_with_write_tsv_false_removes_stale_tsv_mirrors(tmp_path: Path):
    fasta, gtf = _mini_sources(tmp_path)
    idx_dir = tmp_path / "idx"
    all_tsvs = [
        REF_LENGTHS_TSV,
        TRANSCRIPTS_TSV,
        TRANSCRIPT_ALIASES_TSV,
        SJ_TSV,
        INTERVALS_TSV,
        REGIONS_TSV,
        EDGES_TSV,
        UNOBSERVABLE_TSV,
    ]
    TranscriptIndex.build(fasta, gtf, idx_dir, write_tsv=True)
    for name in all_tsvs:
        assert (idx_dir / name).is_file(), f"expected {name} when write_tsv=True"

    TranscriptIndex.build(fasta, gtf, idx_dir, write_tsv=False)
    for name in all_tsvs:
        assert not (idx_dir / name).exists(), f"stale {name} survived write_tsv=False"
    assert TranscriptIndex.load(idx_dir).num_transcripts == 5


def test_load_stores_manifest_and_wraps_type_and_index_errors(tmp_path: Path):
    fasta, gtf = _mini_sources(tmp_path)
    idx_dir = tmp_path / "idx"
    TranscriptIndex.build(fasta, gtf, idx_dir, write_tsv=False)

    idx = TranscriptIndex.load(idx_dir)
    on_disk = json.loads((idx_dir / MANIFEST_JSON).read_text())
    assert idx.manifest == on_disk

    # Corrupt format_version (null, bool, float, list, string) must raise IndexLoadError, the float and the string
    # spelling this build's own version, and so must another version, the one before this build's included.
    version = INDEX_FORMAT_VERSION
    for bad_ver in (
        None,
        True,
        False,
        float(version),
        version + 0.9,
        [],
        str(version),
        "not-an-int",
        version - 1,
    ):
        bad = dict(on_disk, format_version=bad_ver)
        (idx_dir / MANIFEST_JSON).write_text(json.dumps(bad))
        with pytest.raises(IndexLoadError, match="format_version"):
            TranscriptIndex.load(idx_dir)

    # Restore manifest, then verify IndexError during load is wrapped cleanly as IndexLoadError.
    (idx_dir / MANIFEST_JSON).write_text(json.dumps(on_disk))
    monkeypatch_orig = pd.read_feather

    def raise_index_error(*_args, **_kwargs):
        raise IndexError("truncated column")

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(pd, "read_feather", raise_index_error)
        with pytest.raises(IndexLoadError, match="could not be read.*truncated column"):
            TranscriptIndex.load(idx_dir)
    assert pd.read_feather is monkeypatch_orig

    # A junction table of this format without a junction's agreement is refused, not read as none.
    sj_df = pd.read_feather(idx_dir / SJ_FEATHER)
    sj_df.drop(columns=["agreement_left", "agreement_right"]).to_feather(idx_dir / SJ_FEATHER)
    with pytest.raises(IndexLoadError, match="could not be read"):
        TranscriptIndex.load(idx_dir)
    sj_df.to_feather(idx_dir / SJ_FEATHER)

    # Corrupt transcripts.feather with a bad strand type.
    t_df = pd.read_feather(idx_dir / TRANSCRIPTS_FEATHER)
    t_df["strand"] = "bad"
    t_df.to_feather(idx_dir / TRANSCRIPTS_FEATHER)
    with pytest.raises(IndexLoadError, match="could not be read"):
        TranscriptIndex.load(idx_dir)


# ---------------------------------------------------------------------------
# 4. Key collision in _merged_spans
# ---------------------------------------------------------------------------


def _mk_tx(t_index: int, t_id: str, exons: list[tuple[int, int]]) -> Transcript:
    return Transcript(
        ref="chr1",
        strand=Strand.POS,
        exons=[Interval(s, e) for s, e in exons],
        t_id=t_id,
        g_id="G1",
        t_index=t_index,
        g_index=0,
    )


def _colliding_span_transcripts(*, include_carrier_in_b: bool = False) -> list[Transcript]:
    """Two distinct `_entity_labels` entities (tolerance=20) that yield the exact same multi-exon envelope
    `(chr1, +, 100, 1000)`:
      - Entity A: multi-exons (100, 200) and (500, 1000) chained diagonally by single-exons, plus a single-exon
        tail out to start=40, so Entity A's all-member envelope is (40, 1000) — >20 bp away from (100, 1000).
      - Entity B: multi-exon (100, 1000) alone (optionally with a single-exon carrier at (105, 995)).
    """
    txs: list[Transcript] = []
    next_id = 0

    def add(tid: str, exons: list[tuple[int, int]]) -> None:
        nonlocal next_id
        txs.append(_mk_tx(next_id, tid, exons))
        next_id += 1

    # Entity A multi-exons: envelope is (100, 1000)
    add("MA1", [(100, 140), (160, 200)])
    add("MA2", [(500, 700), (800, 1000)])
    # Diagonal single-exon chain linking (100, 200) -> (500, 1000) in <=20 bp steps, staying far from (100, 1000)
    for step in range(1, 40):
        s = 100 + step * 10
        e = 200 + step * 20
        add(f"SA_chain_{step}", [(s, e)])
    # Single-exon tail pulling Entity A's all-member envelope start from 100 down to 40
    for s in (80, 60, 40):
        add(f"SA_tail_{s}", [(s, 200)])

    # Entity B multi-exon: envelope is ALSO (100, 1000)
    add("MB1", [(100, 300), (700, 1000)])
    if include_carrier_in_b:
        add("SB_carrier", [(105, 995)])
    return txs


def test_merged_spans_accumulates_contributors_across_colliding_entities():
    txs = _colliding_span_transcripts(include_carrier_in_b=False)
    t_to_key, contributors, single_exon = _merged_spans(txs, tolerance=20)
    key = ("chr1", int(Strand.POS), 100, 1000)
    assert list(contributors.keys()) == [key]
    assert contributors[key] == 3  # MA1 + MA2 + MB1
    assert single_exon == {}
    multi_ids = {t.t_index for t in txs if len(t.exons) >= 2}
    assert set(t_to_key.keys()) == multi_ids
    assert set(t_to_key.values()) == {key}

    _add_nascent_spans(txs, tolerance=20)
    synthetics = [t for t in txs if t.is_synthetic]
    assert len(synthetics) == 1
    assert synthetics[0].span_n_contributors == 3
    for t in txs:
        if len(t.exons) >= 2:
            assert t.span_t_index == synthetics[0].t_index


def test_merged_spans_preserves_and_merges_carrier_across_colliding_entities():
    # Order 1: Entity A then Entity B (carrier in B). Order 2: reversed (carrier seen first, then A without carrier).
    for reverse in (False, True):
        txs = _colliding_span_transcripts(include_carrier_in_b=True)
        if reverse:
            txs = list(reversed(txs))
            for i, t in enumerate(txs):
                t.t_index = i
        synthetics, t_to_key, carriers = create_nascent_spans(txs, tolerance=20)
        key = ("chr1", int(Strand.POS), 100, 1000)
        assert synthetics == []
        assert list(carriers.keys()) == [key]
        assert carriers[key].t_id == "SB_carrier"
        assert carriers[key].span_n_contributors == 3
        assert len(t_to_key) == 3


# ---------------------------------------------------------------------------
# 5. Splice graph ungrouped regions, unsorted multi-ref _Exons, gene strand,
#    and alignable store resource closing
# ---------------------------------------------------------------------------


def test_validate_graph_rejects_ungrouped_regions_df():
    reflen = {"chr1": 1000, "chr2": 1000}
    txs = [
        Transcript(ref="chr1", strand=Strand.POS, exons=[Interval(100, 300)], t_id="t1"),
        Transcript(ref="chr2", strand=Strand.POS, exons=[Interval(100, 300)], t_id="t2"),
    ]
    regions_df, edges_df = build_splice_graph(txs, reflen)

    # Interleave chr1 and chr2 rows: ["chr1", ..., "chr2", ..., "chr1"] while keeping region_id 0..n-1.
    chr1_rows = regions_df[regions_df["ref_name"] == "chr1"]
    chr2_rows = regions_df[regions_df["ref_name"] == "chr2"]
    ungrouped = pd.concat([chr1_rows.iloc[:1], chr2_rows, chr1_rows.iloc[1:]], ignore_index=True)
    ungrouped["region_id"] = np.arange(len(ungrouped), dtype=np.int64)

    with pytest.raises(ValueError, match="not grouped contiguously"):
        validate_graph(ungrouped, edges_df, reflen)


def test_build_splice_graph_handles_unsorted_multi_ref_transcripts():
    reflen = {"chr1": 2000, "chr2": 2000}
    t1 = Transcript(
        ref="chr1", strand=Strand.POS, exons=[Interval(100, 200), Interval(400, 500)], t_id="t1"
    )
    t2 = Transcript(
        ref="chr2", strand=Strand.NEG, exons=[Interval(300, 400), Interval(700, 800)], t_id="t2"
    )
    t3 = Transcript(
        ref="chr1", strand=Strand.POS, exons=[Interval(900, 1000), Interval(1200, 1300)], t_id="t3"
    )
    sorted_r, sorted_e = build_splice_graph([t1, t3, t2], reflen)
    interleaved_r, interleaved_e = build_splice_graph([t1, t2, t3], reflen)
    assert sorted_r.equals(interleaved_r)
    assert sorted_e.equals(interleaved_e)
    validate_graph(interleaved_r, interleaved_e, reflen, transcripts=[t1, t2, t3])


def test_multi_strand_gene_rejected_at_build_and_load(tmp_path: Path):
    fasta = write_fasta(tmp_path / "genome.fa", {"chr1": 2000})
    gtf = _write_gtf(
        tmp_path,
        [
            'chr1\ttest\texon\t100\t300\t.\t+\t.\tgene_id "G_MIX"; transcript_id "T1";\n',
            'chr1\ttest\texon\t500\t700\t.\t-\t.\tgene_id "G_MIX"; transcript_id "T2";\n',
        ],
    )
    out = tmp_path / "idx_mixed"
    with pytest.raises(ValueError, match="more than one strand.*G_MIX"):
        TranscriptIndex.build(fasta, gtf, out, write_tsv=False)
    assert not out.exists()

    # Also verify TranscriptIndex.load refuses a transcripts.feather corrupted with mixed gene strands.
    good_dir = tmp_path / "good"
    good_dir.mkdir()
    good_fasta, good_gtf = _mini_sources(good_dir)
    good_idx = tmp_path / "good_idx"
    TranscriptIndex.build(good_fasta, good_gtf, good_idx, write_tsv=False)
    t_df = pd.read_feather(good_idx / TRANSCRIPTS_FEATHER)
    # t1 and t2 share g_index == 0; flip t2's strand to NEG.
    t_df.loc[1, "strand"] = int(Strand.NEG)
    t_df.to_feather(good_idx / TRANSCRIPTS_FEATHER)
    with pytest.raises(IndexLoadError, match="more than one strand"):
        TranscriptIndex.load(good_idx)


def test_mask_from_store_closes_store_on_success_and_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    fasta = write_fasta(tmp_path / "genome.fa", {"chr1": 500})

    class ClosableStore(StandInStore):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.closed = False

        def close(self):
            self.closed = True

    ok_store = ClosableStore({"chr1": 500}, bins=(100,), zero={"chr1": {100: [(10, 20)]}})
    stand_in_store(monkeypatch, ok_store)
    obs_module.mask_from_store("fake", {"chr1": 500}, fasta)
    assert ok_store.closed

    bad_store = ClosableStore({"chr1": 500}, bins=(100,), status="partial")
    stand_in_store(monkeypatch, bad_store)
    with pytest.raises(ValueError, match="not 'complete'"):
        obs_module.mask_from_store("fake", {"chr1": 500}, fasta)
    assert bad_store.closed

    # Also verify fallback closing of underlying zarr store (_root.store.close), as in AlignableStore.
    underlying_closed = False

    def _close_underlying():
        nonlocal underlying_closed
        underlying_closed = True

    zarr_like = StandInStore({"chr1": 500}, bins=(100,), zero={"chr1": {100: []}})
    zarr_like._root = SimpleNamespace(store=SimpleNamespace(close=_close_underlying))
    stand_in_store(monkeypatch, zarr_like)
    obs_module.mask_from_store("fake", {"chr1": 500}, fasta)
    assert underlying_closed


def test_mask_from_store_close_error_does_not_mask_active_exception(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
):
    fasta = write_fasta(tmp_path / "genome.fa", {"chr1": 500})

    class FailingCloseStore(StandInStore):
        def close(self):
            raise OSError("close failed")

    # During error unwinding, close failure is logged and the original ValueError propagates.
    bad_store = FailingCloseStore({"chr1": 500}, bins=(100,), status="partial")
    stand_in_store(monkeypatch, bad_store)
    with (
        caplog.at_level("WARNING", logger="rigel.observable"),
        pytest.raises(ValueError, match="not 'complete'"),
    ):
        obs_module.mask_from_store("fake", {"chr1": 500}, fasta)
    assert "Failed to close alignable store" in caplog.text

    # On normal exit, a close failure is not silently swallowed.
    ok_store = FailingCloseStore({"chr1": 500}, bins=(100,), zero={"chr1": {100: []}})
    stand_in_store(monkeypatch, ok_store)
    with pytest.raises(OSError, match="close failed"):
        obs_module.mask_from_store("fake", {"chr1": 500}, fasta)


def test_reader_keeps_one_generation_during_rebuild(tmp_path, monkeypatch):
    from concurrent.futures import ThreadPoolExecutor

    from rigel._locking import LockError

    fasta, old_gtf = _mini_sources(tmp_path)
    new_gtf = tmp_path / "new.gtf"
    new_gtf.write_text(MINI_GTF.replace('transcript_id "t1"', 'transcript_id "replacement"'))
    dest = tmp_path / "index"
    TranscriptIndex.build(fasta, old_gtf, dest)
    checked_manifest = index_module._checked_manifest
    with ThreadPoolExecutor(max_workers=1) as executor, monkeypatch.context() as m:

        def checked(path):
            result = checked_manifest(path)
            # Exercise the exact window between manifest and table reads.
            writer = executor.submit(TranscriptIndex.build, fasta, new_gtf, dest)
            with pytest.raises(LockError, match="locked"):
                writer.result(timeout=10)
            return result

        m.setattr(index_module, "_checked_manifest", checked)
        old_index = TranscriptIndex.load(dest)

    assert old_index.manifest["sources"]["gtf"]["path"] == str(old_gtf.resolve())
    assert "t1" in set(old_index.t_df.t_id)
    # Once the reader is done an explicit retry can replace the generation.
    TranscriptIndex.build(fasta, new_gtf, dest)
    new_index = TranscriptIndex.load(dest)
    assert new_index.manifest["sources"]["gtf"]["path"] == str(new_gtf.resolve())
    assert "replacement" in set(new_index.t_df.t_id)


def test_tenth_gtf_column_is_refused_with_its_line_number():
    line = 'chr1\tsrc\texon\t10\t20\t.\t+\t.\tgene_id "g"; transcript_id "t";\tgene_name "X";\n'
    with pytest.raises(ValueError, match="line 2"):
        list(GTFRecord.parse(["# header", line]))
    assert list(GTFRecord.parse([line], parse_mode="warn-skip")) == []


def test_trailing_gtf_whitespace_preserves_the_ninth_column():
    line = 'chr1\tsrc\texon\t10\t20\t.\t+\t.\tgene_id "g"; transcript_id "t";'
    assert GTFRecord.from_str(line + "\t \t\r\n") == GTFRecord.from_str(line)
    assert GTFRecord.from_str("chr1\tsrc\tgene\t10\t20\t.\t+\t.\t\t\n").attrs == {}
    with pytest.raises(ValueError, match="9 columns"):
        GTFRecord.from_str(line + "\t\tdata\t")


@pytest.mark.parametrize("optional", ["", " ", "partial", "product two words"])
def test_warn_skip_retains_exons_with_a_bad_optional_attribute(tmp_path, caplog, optional):
    lines = [
        'chr1\tsrc\texon\t10\t20\t.\t+\t.\tgene_id "g"; transcript_id "t";\n',
        f'chr1\tsrc\texon\t40\t60\t.\t+\t.\tgene_id "g";{optional}; note "a; b"; transcript_id "t";\n',
    ]
    gtf = _write_gtf(tmp_path, lines)
    with pytest.raises(ValueError, match="line 2.*Malformed GTF attributes"):
        Transcript.read_gtf(gtf)
    rows = list(GTFRecord.parse(lines, parse_mode="warn-skip"))
    assert len(rows) == 2
    assert rows[1].attrs == {"gene_id": "g", "transcript_id": "t", "note": "a; b"}
    assert "line 2" in caplog.text and "attribute" in caplog.text
    (tx,) = Transcript.read_gtf(gtf, parse_mode="warn-skip")
    assert tx.exons == [Interval(9, 20), Interval(39, 60)]


@pytest.mark.parametrize(
    "damaged",
    [
        'note "bad; quote',
        "gene_id",
        "transcript_id bad id",
        "gene_id=g",
        "partial transcript_id t2",
    ],
)
def test_warn_skip_never_recovers_a_damaged_identifier_or_quote(damaged):
    line = f'chr1\tsrc\texon\t10\t20\t.\t+\t.\tgene_id "g"; {damaged}; transcript_id "t";\n'
    assert list(GTFRecord.parse([line], parse_mode="warn-skip")) == []


def test_warn_skip_removes_the_whole_mixed_strand_gene_before_numbering(tmp_path, caplog):
    fasta = write_fasta(tmp_path / "genome.fa", {"chr1": 2000})
    gtf = _write_gtf(
        tmp_path,
        [
            'chr1\ttest\texon\t100\t300\t.\t+\t.\tgene_id "G_MIX"; transcript_id "T1";\n',
            'chr1\ttest\texon\t500\t700\t.\t-\t.\tgene_id "G_MIX"; transcript_id "T2";\n',
            'chr1\ttest\texon\t800\t900\t.\t-\t.\tgene_id "G_OK"; transcript_id "T3";\n',
        ],
    )
    out = tmp_path / "idx"
    TranscriptIndex.build(fasta, gtf, out, gtf_parse_mode="warn-skip", write_tsv=False)
    table = TranscriptIndex.load(out).t_df
    kept = table.loc[~table["is_synthetic"]]
    assert list(kept.t_id) == ["T3"]
    assert list(kept.g_index) == [0] and list(kept.t_index) == [0]
    assert "G_MIX" in caplog.text and "strand" in caplog.text


def test_warning_volume_bounded_per_problem_without_losing_exons(tmp_path, caplog):
    from rigel.config import CONSTANTS

    limit = CONSTANTS.qc.report_examples
    n = limit + 11
    lines = []
    for i in range(n):
        exon = f"chr1\tref\texon\t{i * 6 + 1}\t{i * 6 + 2}\t.\t+\t.\t"
        lines.extend(
            ["bad\n", exon + 'gene_id "g";\n', exon + 'gene_id "g"; transcript_id "t"; partial;\n']
        )
    gtf = _write_gtf(tmp_path, lines)
    for _ in range(2):
        caplog.clear()
        with caplog.at_level("WARNING"):
            ts = Transcript.read_gtf(str(gtf), parse_mode="warn-skip")
        assert len(ts) == 1 and len(ts[0].exons) == n
        assert len(caplog.records) == 3 * (limit + 1)
        for name in ("skipped lines", "skipped exons", "exons with ignored attributes"):
            assert f"{name}: {n} total, 11 additional warnings suppressed" in caplog.text
