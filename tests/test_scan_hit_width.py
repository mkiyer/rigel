"""The scan and annotation must reject only hits too wide for the compact fragment buffer."""

from __future__ import annotations

import pytest
from _bam_builder import R1_FWD, R2_REV, record, write_bam
from _index_builder import build_index

from rigel.config import BamScanConfig
from rigel.pipeline import scan_and_buffer
from rigel.quant_writer import _fragment_summary, _read_pair_summary


REFS = {"chr1": 120_000}


@pytest.fixture(scope="module")
def index(tmp_path_factory):
    gtf = (
        'chr1\ttest\texon\t101\t300\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
        'chr1\ttest\texon\t100301\t100500\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
    )
    return build_index(tmp_path_factory.mktemp("compact"), gtf, REFS)


@pytest.mark.parametrize("n_workers", [1, 4])
def test_rejection_leaves_ordinary_pairs_and_buffer_intact(index, tmp_path, n_workers):
    reads = []
    # Each mate by itself can fit. Their union after merging, including bases spanned by D,
    # is 65,535 for the first, 65,536 for the second. In the last, R1 alone is too wide.
    for name, width, overlap in (("exact", 65535, 50), ("over", 65536, 50), ("long", 70100, 100)):
        right = 1000 + width - 100
        deletion = width - 200 + overlap
        reads.extend(
            [
                record(name, R1_FWD, 1000, f"50M{deletion}D50M", right),
                record(name, R2_REV, right, "100M", 1000),
            ]
        )
    # The intervening N is not aligned sequence.
    reads.extend(
        [
            record("splice", R1_FWD, 250, "50M100000N50M", 100350),
            record("splice", R2_REV, 100350, "100M", 250),
        ]
    )
    for i in range(64):
        reads.extend(
            [
                record(f"tail{i}", R1_FWD, 80000, "50M", 80100),
                record(f"tail{i}", R2_REV, 80100, "50M", 80000),
            ]
        )
    path = write_bam(tmp_path / "width.bam", reads, REFS)
    scan = BamScanConfig(
        total_threads=n_workers,
        bgzf_threads=0,
        read_name_batch_size=1,
        fragments_per_chunk=3,
        max_frag_length=100_000,
    )
    stats, _, buffer, _ = scan_and_buffer(path, index, scan)
    assert stats.n_read_pairs == 68
    assert stats.n_placed_unique == stats.n_fragments == 66
    assert stats.n_records_unplaced == 4 and stats.n_records_used == 132
    assert stats.n_hits_rejected_oversized == stats.n_withheld_unpaired_oversized == 2
    assert _read_pair_summary(stats)["unpaired_by_reason"]["oversized"] == 2
    assert _fragment_summary(stats)["hits_rejected"]["oversized"] == 2
    lengths = [int(n) for chunk in buffer.iter_chunks_consuming() for n in chunk.read_length]
    assert sorted(lengths) == [100] * 64 + [200, 65535]


@pytest.mark.parametrize("field", ["nm", "clip"])
def test_mate_totals_checked_before_narrowing(index, tmp_path, field):
    reads = []
    for name, n in [("fits", 32767), ("over", 32768)]:
        forward, reverse = ("50M", "50M") if field == "nm" else ("50M32768S", f"{n}S50M")
        reads.extend(
            [
                record(name, R1_FWD, 1000, forward, 1100, nm=32768 if field == "nm" else 0),
                record(name, R2_REV, 1100, reverse, 1000, nm=n if field == "nm" else 0),
            ]
        )
    path = write_bam(tmp_path / "sum.bam", reads, REFS)
    stats, _, buffer, _ = scan_and_buffer(path, index, BamScanConfig(total_threads=1))
    assert stats.n_hits_rejected_oversized == stats.n_withheld_unpaired_oversized == 1
    assert stats.n_placed_unique == stats.n_fragments == 1
    assert [int(n) for chunk in buffer.iter_chunks_consuming() for n in getattr(chunk, field)] == [
        65535
    ]


def test_a_long_molecule_fails_the_length_rule_first(index, tmp_path):
    """At the ordinary fragment limit a 70 kb deletion already fails the pair rule."""
    reads = [
        record("long", R1_FWD, 1000, "50M70000D50M", 71000),
        record("long", R2_REV, 71000, "100M", 1000),
    ]
    path = write_bam(tmp_path / "length.bam", reads, REFS)
    stats, _, _, _ = scan_and_buffer(path, index, BamScanConfig(total_threads=1))
    assert stats.n_hits_rejected_length == stats.n_withheld_unpaired_length == 1
    assert stats.n_hits_rejected_oversized == stats.n_withheld_unpaired_oversized == 0


def test_a_wide_pair_counts_each_aligned_base_once(index, tmp_path):
    """Compare the retained lengths to a direct set union over mate blocks on the same strand."""
    reads = []
    expected = []
    for i, delta in enumerate([-100, -3, -1, 0, 1, 3]):
        for j, offset in enumerate([0, 1, 2, 3, 77, 100, 140]):
            # The second mate can overlap, abut, or leave an unsequenced gap.
            end = 1000 + 65535 + delta
            mate = end - 100 + offset
            name = f"r{i}_{j}"
            reads.extend(
                [
                    record(name, R1_FWD, 1000, f"50M{end - 1100}D50M", mate),
                    record(name, R2_REV, mate, "100M", 1000),
                ]
            )
            length = len(set(range(1000, end)) | set(range(mate, mate + 100)))
            if length <= 65535:
                expected.append(length)
    assert 0 < len(expected) < len(reads) // 2
    path = write_bam(tmp_path / "merge.bam", reads, REFS)
    stats, _, buffer, _ = scan_and_buffer(
        path, index, BamScanConfig(total_threads=2, max_frag_length=100_000)
    )
    assert stats.n_placed_unique == len(expected)
    assert stats.n_hits_rejected_oversized == len(reads) // 2 - len(expected)
    retained = [int(n) for chunk in buffer.iter_chunks_consuming() for n in chunk.read_length]
    assert sorted(retained) == sorted(expected)
