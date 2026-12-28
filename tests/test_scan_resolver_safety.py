"""Targeted regression tests for native scan, resolver, and accumulator safety."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pysam
import pytest

from rigel._bam_impl import Accumulator, BamAnnotationWriter, BamScanner, HeldBank
from rigel._bam_impl.testing import (
    AccumulatorSet,
    deferred_bank_of_parts,
)
from rigel._resolve_impl.testing import resolve_fragment
from rigel.native import FragmentResolver, RecordError

from _resolution_reference import ListResolver


def _simple_resolver() -> FragmentResolver:
    r = ListResolver()
    r.set_ref_names(["chr1"])
    r.set_metadata(2)
    r.build_overlap_index(["chr1"], [0], [1000], [0], [0], [0, 1])
    r.build_sj_map(["chr1"], [200], [400], [1], [0], [0, 1], [0], [0], [0], [0])
    r.build_exon_index([0, 2, 3], [0, 400, 0], [200, 1000, 1000])
    r.set_transcript_strands([1, 1])
    r.set_nascent_parent_index([1, -1])
    return r


def _write_bam(path, records_spec: list[dict], ref_len: int = 5000) -> None:
    header = {"HD": {"VN": "1.6", "SO": "queryname"}, "SQ": [{"SN": "chr1", "LN": ref_len}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for spec in records_spec:
            a = pysam.AlignedSegment(out.header)
            a.query_name = spec["qname"]
            a.flag = spec["flag"]
            a.reference_id = 0
            a.reference_start = spec["pos"]
            a.mapping_quality = 60
            a.cigar = spec["cigar"]
            seq_len = sum(length for op, length in spec["cigar"] if op in (0, 1, 4, 7, 8))
            a.query_sequence = "A" * max(seq_len, 1)
            a.query_qualities = pysam.qualitystring_to_array("I" * max(seq_len, 1))
            for k, v in spec.get("tags", []):
                a.set_tag(k, v)
            out.write(a)


def _installed_scanner(resolver: FragmentResolver) -> BamScanner:
    scanner = BamScanner(resolver, "auto", True, True, 1000, 0)
    scanner.set_regions(
        np.array([0, 200, 400, 1000], dtype=np.int64),
        np.array([0, 4], dtype=np.int64),
        1,
        np.array([2, 1, 2], dtype=np.uint8),
        1000,
    )
    scanner.set_sj(
        np.array([0, 0, 1, 1, 1], dtype=np.int64),
        np.array([2], dtype=np.int64),
        np.array([1], dtype=np.int8),
    )
    return scanner


# ---------------------------------------------------------------------------
# 1. Aborted scan skips merge_workers and propagates the root exception
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("stop_at", [1, 37])
def test_aborted_scan_propagates_callback_exception_cleanly(tmp_path, stop_at):
    """When chunk_callback raises, the reader skips merge_workers and the callback error propagates."""
    bam = tmp_path / "reads.bam"
    recs = []
    for i in range(160):
        q = f"r{i:03d}"
        recs.append({"qname": q, "flag": 0x1 | 0x40, "pos": 10, "cigar": [(0, 50)]})
        recs.append({"qname": q, "flag": 0x1 | 0x80 | 0x10, "pos": 100, "cigar": [(0, 50)]})
    _write_bam(bam, recs)

    scanner = _installed_scanner(_simple_resolver())

    class _CallbackSentinel(RuntimeError):
        pass

    received = 0

    def boom(_chunk):
        nonlocal received
        received += 1
        if received == stop_at:
            raise _CallbackSentinel("stop scan immediately")

    with pytest.raises(_CallbackSentinel, match="stop scan immediately"):
        scanner.scan(str(bam), boom, 2, 2, 0, 4)
    assert received == stop_at


def test_batch_boundaries_do_not_change_template_evidence(tmp_path):
    """Switch record shapes across reused slots and compare with one fresh batch."""
    bam = tmp_path / "mixed.bam"
    left = {"flag": 0x41, "pos": 20, "cigar": [(0, 50)]}
    right = {"flag": 0x91, "pos": 110, "cigar": [(0, 50)]}
    spliced = {"pos": 175, "cigar": [(0, 25), (3, 200), (0, 25)]}
    layouts = [
        [left, right],
        [left | spliced | {"tags": [("XS", "+"), ("NM", 3)]}, right | {"pos": 475}],
        [right, left | {"cigar": [(4, 3), (0, 47)], "tags": [("NH", 4)]}],
        [left | {"tags": [("SA", "chr1,10,+,50M,60,1;")]}, right],
        [left],
        [left | {"flag": 0x441}, right | {"flag": 0x491}],
        [left, right, left | {"flag": 0x141, "pos": 35}],
        [left | {"cigar": [(0, 4), (1, 1)] * 10}, right],
        [left, right | {"cigar": [(0, 49), (5, 1)]}],
        [left | {"tags": [("NH", "bad"), ("NM", 7)]}, right],
        [left, right, right | {"flag": 0x891}],
        [right, left],
    ]
    groups = layouts * 23 + [[left, right]]
    # One template exceeds the batch retention limit. Its aliases and its
    # last mate must all reach the worker before that storage is retired.
    groups.insert(37, [left] + [left | {"flag": 0x141}] * 8192 + [right])
    _write_bam(
        bam,
        [rec | {"qname": f"q{i:04}"} for i, group in enumerate(groups) for rec in group],
    )

    def scan(workers, batch):
        scanner = _installed_scanner(_simple_resolver())
        chunks = []
        # A chunk of size one keeps each placed template's hits together.
        result = scanner.scan(str(bam), chunks.append, 1, workers, 0, batch)
        chunks.sort(key=lambda chunk: chunk["frag_id"][0])
        cal = result["calibration"]
        bank = cal["deferred"]
        assert bank.n_records > 0
        cal["deferred"] = bank.slice(0, bank.n_records)
        return result, chunks

    reference = scan(1, len(groups))
    stats = reference[0]["stats"]
    assert stats["n_read_pairs"] == len(groups)
    assert stats["n_excluded"] == 23
    assert sum(
        stats[k] for k in ("filtered", "n_records_used", "n_records_unused", "n_records_unplaced")
    ) == sum(map(len, groups))
    assert stats["n_withheld_chimeric"] == 3 * 23
    assert stats["n_placed_multimapping"] == 23
    for workers, batch in ((1, 1), (4, 7)):
        np.testing.assert_equal(scan(workers, batch), reference)


def test_pair_mismatch_sum_above_int32_does_not_wrap(tmp_path):
    """Neither a negative sum nor a truncated low word can represent this hit."""
    bam = tmp_path / "huge_nm.bam"
    # Two mates each with NM = 2_000_000_000: previously wrapped in int32!
    recs = [
        {
            "qname": "huge",
            "flag": 0x1 | 0x40,
            "pos": 10,
            "cigar": [(0, 50)],
            "tags": [("NM", 2_000_000_000)],
        },
        {
            "qname": "huge",
            "flag": 0x1 | 0x80 | 0x10,
            "pos": 100,
            "cigar": [(0, 50)],
            "tags": [("NM", 2_000_000_000)],
        },
    ]
    _write_bam(bam, recs)

    scanner = _installed_scanner(_simple_resolver())
    result = scanner.scan(str(bam), lambda _chunk: None, 10, 2, 0, 4)
    assert result["stats"]["n_hits_rejected_oversized"] == 1
    assert result["stats"]["n_withheld_unpaired_oversized"] == 1


# ---------------------------------------------------------------------------
# 2. CSR offset validation at Python/C++ boundaries
# ---------------------------------------------------------------------------


def _valid_held_bank_args():
    return dict(
        start=np.array([10], dtype=np.int64),
        end=np.array([100], dtype=np.int64),
        align_strand=np.array([1], dtype=np.int64),
        sj_strand=np.array([0], dtype=np.int64),
        observed_intron_offsets=np.array([0, 1], dtype=np.int64),
        observed_introns=np.array([20, 40], dtype=np.int64),
        hypothesis_offsets=np.array([0, 1], dtype=np.int64),
        hypothesis_sj_strand=np.array([0], dtype=np.int64),
        hypothesis_intron_offsets=np.array([0, 1], dtype=np.int64),
        hypothesis_introns=np.array([50, 70], dtype=np.int64),
    )


@pytest.mark.parametrize(
    "override",
    [
        {"observed_introns": np.array([20, 40, 60], dtype=np.int64)},  # odd length
        {"hypothesis_introns": np.array([50], dtype=np.int64)},  # odd length
        {"observed_intron_offsets": np.array([1, 1], dtype=np.int64)},  # non-zero start
        {"observed_intron_offsets": np.array([0, 2], dtype=np.int64)},  # past target
        {"hypothesis_offsets": np.array([0, 2], dtype=np.int64)},  # past target
        {"hypothesis_intron_offsets": np.array([0, 2], dtype=np.int64)},  # past target
    ],
)
def test_held_bank_refuses_malformed_csr_and_odd_introns(override):
    args = _valid_held_bank_args()
    args.update(override)
    with pytest.raises(ValueError):
        HeldBank(**args)


def test_held_bank_refuses_decreasing_offsets():
    args = dict(
        start=np.array([10, 20], dtype=np.int64),
        end=np.array([100, 120], dtype=np.int64),
        align_strand=np.array([1, 1], dtype=np.int64),
        sj_strand=np.array([0, 0], dtype=np.int64),
        observed_intron_offsets=np.array([0, 1, 0], dtype=np.int64),
        observed_introns=np.array([20, 40], dtype=np.int64),
        hypothesis_offsets=np.array([0, 1, 1], dtype=np.int64),
        hypothesis_sj_strand=np.array([0], dtype=np.int64),
        hypothesis_intron_offsets=np.array([0, 0], dtype=np.int64),
        hypothesis_introns=np.empty(0, dtype=np.int64),
    )
    with pytest.raises(ValueError, match="non-decreasing"):
        HeldBank(**args)


def test_accumulator_set_sj_refuses_malformed_csr():
    acc = Accumulator(
        np.array([0, 100, 200], dtype=np.int64),
        np.array([0, 0], dtype=np.uint8),
        500,
        0,
    )
    # Non-zero start offset
    with pytest.raises(ValueError, match="start at 0"):
        acc.set_sj(
            np.array([1, 1, 1, 1], dtype=np.int32),
            np.array([2], dtype=np.int32),
            np.array([1], dtype=np.int8),
        )
    # Decreasing offset
    with pytest.raises(ValueError, match="non-decreasing"):
        acc.set_sj(
            np.array([0, 1, 0, 1], dtype=np.int32),
            np.array([2], dtype=np.int32),
            np.array([1], dtype=np.int8),
        )
    # Empty offsets with non-empty junctions
    with pytest.raises(ValueError, match="cannot be empty"):
        acc.set_sj(
            np.empty(0, dtype=np.int32),
            np.array([2], dtype=np.int32),
            np.array([1], dtype=np.int8),
        )


def test_accumulator_set_refuses_malformed_offsets_and_testing_seams():
    # Empty ref_region_bound_offsets must not underflow size_t
    with pytest.raises(ValueError):
        AccumulatorSet(
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=np.uint8),
            500,
        )
    # Non-zero starting ref offset
    with pytest.raises(ValueError, match="start at 0"):
        AccumulatorSet(
            np.array([0, 100], dtype=np.int64),
            np.array([1, 2], dtype=np.int64),
            np.array([0], dtype=np.uint8),
            500,
        )
    # Decreasing ref offsets (inverted pointer range)
    with pytest.raises(ValueError, match="non-decreasing"):
        AccumulatorSet(
            np.array([0, 100], dtype=np.int64),
            np.array([0, 2, 1, 2], dtype=np.int64),
            np.array([0], dtype=np.uint8),
            500,
        )
    # set_sj validation on testing seam
    s = AccumulatorSet(
        np.array([0, 100, 200], dtype=np.int64),
        np.array([0, 3], dtype=np.int64),
        np.array([0, 0], dtype=np.uint8),
        500,
    )
    with pytest.raises(ValueError, match="equal length"):
        s.set_sj(
            np.array([0, 0, 1, 1], dtype=np.int64),
            np.array([2, 2], dtype=np.int64),
            np.array([1], dtype=np.int8),
            np.array([0, 3], dtype=np.int64),
        )
    with pytest.raises(ValueError, match="n_refs"):
        s.set_sj(
            np.array([0, 0, 0, 0], dtype=np.int64),
            np.empty(0, dtype=np.int64),
            np.empty(0, dtype=np.int8),
            np.array([0, 2, 3], dtype=np.int64),
        )
    with pytest.raises(ValueError, match="non-decreasing"):
        s.set_sj(
            np.array([0, 1, 0, 1], dtype=np.int64),
            np.array([2], dtype=np.int64),
            np.array([1], dtype=np.int8),
            np.array([0, 3], dtype=np.int64),
        )
    with pytest.raises(ValueError, match="non-negative"):
        deferred_bank_of_parts(-1)
    with pytest.raises(OverflowError, match="intron exceeds int32"):
        deferred_bank_of_parts(np.iinfo(np.int32).max // 100 + 1)


# ---------------------------------------------------------------------------
# 3. FragmentResolver / ResolverScratch bounds checks
# ---------------------------------------------------------------------------


def test_resolver_owns_tables_after_reading_array_columns():
    """Changing the builder inputs cannot change the resolver's stored transcript IDs."""
    r = ListResolver()
    r.set_ref_names(["chr1"])
    indices = np.array([2], dtype=np.int32)
    offsets = np.array([0, 1], dtype=np.int32)
    offsets.flags.writeable = False
    r.build_overlap_index(["chr1"], [0], [100], [0], indices, offsets)
    indices[:] = 0
    with pytest.raises(ValueError, match="overlap index transcript 2"):
        r.set_metadata(2)
    r.set_metadata(3)
    with pytest.raises(ValueError, match="non-decreasing"):
        r.build_exon_index(np.array([0, 1, 0], dtype=np.int32), [1], [10])


def test_resolver_refuses_unaligned_arrays():
    values = np.ndarray(2, dtype=np.int32, buffer=bytearray(9), offset=1)
    assert not values.flags.aligned
    with pytest.raises(ValueError, match="unaligned resolver column"):
        ListResolver().set_nascent_parent_index(values)


def test_resolver_refuses_negative_and_out_of_range_transcript_indices():
    r = ListResolver()
    r.set_ref_names(["chr1"])

    with pytest.raises(ValueError, match="non-negative"):
        r.set_metadata(-1)

    r.set_metadata(2)
    with pytest.raises(ValueError, match="n_transcripts"):
        r.build_overlap_index(["chr1"], [0], [100], [0], [2], [0, 1])
    with pytest.raises(ValueError, match="n_transcripts"):
        r.build_sj_map(["chr1"], [10], [50], [1], [2], [0, 1], [0], [0], [0], [0])
    with pytest.raises(ValueError, match="invalid parent index"):
        r.set_nascent_parent_index([-2, -1])
    with pytest.raises(ValueError, match="n_transcripts"):
        r.set_nascent_parent_index([2, -1])

    # Reverse call order: build_overlap_index before set_metadata(too_small)
    r2 = ListResolver()
    r2.set_ref_names(["chr1"])
    r2.build_overlap_index(["chr1"], [0], [100], [0], [3], [0, 1])
    with pytest.raises(ValueError, match="smaller than overlap index"):
        r2.set_metadata(2)

    # Unset metadata (n_transcripts == 0) must still refuse OOB write in ResolverScratch at resolve time
    frag = SimpleNamespace(exons=[("chr1", 10, 50, 1)], introns=[])
    with pytest.raises(IndexError, match="out of range"):
        resolve_fragment(r2, frag, 1000, 0)


# ---------------------------------------------------------------------------
# 4. Exception safety in BamScanner.set_sj and scan argument validation
# ---------------------------------------------------------------------------


def test_bam_scanner_failed_set_sj_does_not_mark_has_sj(tmp_path):
    """If set_sj throws on invalid CSR, partition_.has_sj must remain false so scan() refuses."""
    bam = tmp_path / "empty.bam"
    _write_bam(bam, [])
    scanner = BamScanner(_simple_resolver(), "auto", True, True, 1000, 0)
    scanner.set_regions(
        np.array([0, 200, 400, 1000], dtype=np.int64),
        np.array([0, 4], dtype=np.int64),
        1,
        np.array([2, 1, 2], dtype=np.uint8),
        1000,
    )
    with pytest.raises(ValueError):
        scanner.set_sj(
            np.array([0, 2, 1, 1, 1], dtype=np.int64),  # decreasing CSR
            np.array([2], dtype=np.int64),
            np.array([1], dtype=np.int8),
        )
    with pytest.raises(RuntimeError, match="set_sj was not"):
        scanner.scan(str(bam), lambda _c: None, 10, 1, 0, 4)


def test_bam_scanner_refuses_negative_decomp_threads_and_huge_chunk_size(tmp_path):
    bam = tmp_path / "empty.bam"
    _write_bam(bam, [])
    scanner = _installed_scanner(_simple_resolver())
    with pytest.raises(ValueError, match="n_decomp_threads"):
        scanner.scan(str(bam), lambda _c: None, 10, 1, -1, 4)
    with pytest.raises(ValueError, match="chunk_size"):
        scanner.scan(str(bam), lambda _c: None, 2**32, 1, 0, 4)


# ---------------------------------------------------------------------------
# 5. Malformed BAM flags, 0N CIGAR skip, and duplicate tag cleanup
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("bad_flag", [0x1, 0x1 | 0x40 | 0x80], ids=["neither-mate", "both-mates"])
def test_scanner_and_writer_refuse_malformed_paired_mate_flags(tmp_path, bad_flag):
    bam = tmp_path / "bad_flags.bam"
    _write_bam(bam, [{"qname": "bad", "flag": bad_flag, "pos": 10, "cigar": [(0, 50)]}])
    r = _simple_resolver()
    scanner = _installed_scanner(r)
    with pytest.raises(RecordError, match="mate flags"):
        scanner.scan(str(bam), lambda _c: None, 10, 1, 0, 4)

    writer = BamAnnotationWriter(r, "auto", True, True, 1000, 0)
    empty_i64 = np.empty(0, dtype=np.int64)
    empty_i32 = np.empty(0, dtype=np.int32)
    empty_u8 = np.empty(0, dtype=np.uint8)
    empty_f32 = np.empty(0, dtype=np.float32)
    empty_i8 = np.empty(0, dtype=np.int8)
    with pytest.raises(RecordError, match="mate flags"):
        writer.write(
            str(bam),
            str(tmp_path / "out.bam"),
            empty_i64,
            empty_i32,
            empty_i32,
            empty_u8,
            empty_f32,
            empty_i8,
            empty_i32,
            empty_i32,
            empty_i32,
            ["t0", "t1"],
            ["g0"],
            ["G0"],
        )


def test_zero_length_cigar_skip_is_ignored_as_unspliced(tmp_path):
    """A degenerate 0N CIGAR operation must not emit a zero-length junction or mark the read spliced."""
    bam = tmp_path / "zero_skip.bam"
    recs = [
        {"qname": "z0", "flag": 0x1 | 0x40, "pos": 10, "cigar": [(0, 25), (3, 0), (0, 25)]},
        {"qname": "z0", "flag": 0x1 | 0x80 | 0x10, "pos": 100, "cigar": [(0, 50)]},
    ]
    _write_bam(bam, recs)
    scanner = _installed_scanner(_simple_resolver())
    result = scanner.scan(str(bam), lambda _c: None, 10, 1, 0, 4)
    assert result["stats"]["n_sj_observed"] == 0
    assert result["stats"]["n_fragments"] == 1
    assert result["stats"]["n_with_annotated_sj"] == 0


def test_annotation_writer_strips_all_duplicate_tags(tmp_path):
    """replace_tag must strip every duplicate occurrence of an existing tag (e.g. two ZS tags)."""
    bam = tmp_path / "dup_tags.bam"
    header = {"HD": {"VN": "1.6", "SO": "queryname"}, "SQ": [{"SN": "chr1", "LN": 5000}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for flag, pos in [(0x1 | 0x40, 10), (0x1 | 0x80 | 0x10, 100)]:
            a = pysam.AlignedSegment(out.header)
            a.query_name = "dup"
            a.flag = flag
            a.reference_id = 0
            a.reference_start = pos
            a.mapping_quality = 60
            a.cigar = [(0, 50)]
            a.query_sequence = "A" * 50
            a.query_qualities = pysam.qualitystring_to_array("I" * 50)
            # Duplicate ZS tags via set_tags (preserves multiple entries with same key)
            a.set_tags([("ZS", 1, "i"), ("ZS", 2, "i")])
            out.write(a)

    out_bam = tmp_path / "annotated.bam"
    writer = BamAnnotationWriter(_simple_resolver(), "auto", True, True, 1000, 0)
    writer.write(
        str(bam),
        str(out_bam),
        np.array([0], dtype=np.int64),
        np.array([0], dtype=np.int32),
        np.array([0], dtype=np.int32),
        np.array([1], dtype=np.uint8),
        np.array([1.0], dtype=np.float32),
        np.array([0], dtype=np.int8),
        np.array([1], dtype=np.int32),
        np.array([0], dtype=np.int32),
        np.array([0], dtype=np.int32),
        ["t0", "t1"],
        ["g0"],
        ["G0"],
    )
    with pysam.AlignmentFile(str(out_bam), "rb") as fin:
        for rec in fin.fetch(until_eof=True):
            zs_tags = [(k, v) for k, v in rec.get_tags() if k == "ZS"]
            assert len(zs_tags) == 1
            assert isinstance(zs_tags[0][1], str)
