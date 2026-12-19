"""The order stress test changes exactly the order of complete template groups."""

import hashlib
from itertools import groupby
from operator import attrgetter

import pysam
import pytest
from permute_bam import permute_bam


def _input(path, n):
    header = {
        "HD": {"VN": "1.6", "SO": "queryname", "SS": "queryname:natural"},
        "SQ": [{"SN": "chr1", "LN": 10000}],
    }
    with pysam.AlignmentFile(path, "wb", header=header) as writer:
        for i in range(n):
            for flag in (99, 147, 99 | 256, 147 | 256, 99 | 2048):
                record = pysam.AlignedSegment()
                record.query_name = f"pair{i}"
                record.query_sequence = "ACG"
                record.flag = flag
                record.reference_id = 0
                record.reference_start = i * 5
                record.mapping_quality = 31
                record.cigarstring = "3M"
                record.set_tag("NH", 2)
                writer.write(record)


def _runs(path):
    with pysam.AlignmentFile(path, "rb") as bam:
        return [
            (name, [record.to_string() for record in records])
            for name, records in groupby(bam, attrgetter("query_name"))
        ]


def test_every_alignment_and_template_survives(tmp_path):
    src = tmp_path / "input.bam"
    out = tmp_path / "mixed.bam"
    _input(src, 51)
    original = _runs(src)
    info = permute_bam(src, out, seed=538, block_size=11)
    mixed = _runs(out)
    assert info["records"] == 5 * 51 and info["templates"] == 51
    assert info["moved"] == sum(a != b for a, b in zip(original, mixed, strict=True)) > 0
    assert info["source_sha256"] == hashlib.sha256(src.read_bytes()).hexdigest()
    assert info["output_sha256"] == hashlib.sha256(out.read_bytes()).hexdigest()
    for start in range(0, len(mixed), 11):
        assert sorted(mixed[start : start + 11]) == sorted(original[start : start + 11])
    with pysam.AlignmentFile(out, "rb") as bam:
        hd = bam.header.to_dict()["HD"]
    assert hd["GO"] == "query" and hd["SO"] == "unsorted" and "SS" not in hd
    other = tmp_path / "again.bam"
    permute_bam(src, other, seed=538, block_size=11)
    assert mixed == _runs(other)
    with pytest.raises(FileExistsError):
        permute_bam(src, out, seed=539)
    assert mixed == _runs(out)


def test_no_unperturbed_file_is_published(tmp_path):
    source = tmp_path / "one.bam"
    output = tmp_path / "incorrect.bam"
    _input(source, 1)
    with pytest.raises(ValueError, match="No template moved"):
        permute_bam(source, output, seed=3)
    assert not output.exists()


@pytest.mark.parametrize("shuffle", ["records", "both"])
def test_can_reorder_hits_independently_of_template_groups(tmp_path, shuffle):
    src = tmp_path / "input.bam"
    _input(src, 51)
    original = _runs(src)
    template_path = tmp_path / "templates.bam"
    permute_bam(src, template_path, seed=538, block_size=11)
    new = tmp_path / "new.bam"
    info = permute_bam(src, new, seed=538, block_size=11, shuffle=shuffle)
    result = _runs(new)
    template_order = original if shuffle == "records" else _runs(template_path)
    assert [r[0] for r in result] == [r[0] for r in template_order]
    assert info["moved"] == sum(a[0] != b[0] for a, b in zip(result, original, strict=True))
    baseline = dict(original)
    assert len(result) == len(baseline)
    assert all(sorted(group) == sorted(baseline[name]) for name, group in result)
    assert info["shuffle"] == shuffle
    assert (
        info["records_moved_within_template"]
        == sum(a != b for name, group in result for a, b in zip(group, baseline[name], strict=True))
        > 0
    )

    # Reordering templates must not consume the within-template random stream.
    other = tmp_path / "records.bam"
    permute_bam(src, other, seed=538, shuffle="records")
    assert dict(result) == dict(_runs(other))


def test_single_template_requires_a_real_intervention(tmp_path):
    src = tmp_path / "input.bam"
    _input(src, 1)
    output = tmp_path / "new.bam"
    with pytest.raises(ValueError, match="shuffle"):
        permute_bam(src, output, seed=3, shuffle="typo")
    with pytest.raises(ValueError, match="No template moved"):
        permute_bam(src, output, seed=3, shuffle="both")
    assert not output.exists()
    info = permute_bam(src, output, seed=3, shuffle="records")
    assert info["moved"] == 0 and info["records_moved_within_template"] > 0


def test_reordering_cannot_move_a_single_record(tmp_path):
    src = tmp_path / "single.bam"
    with pysam.AlignmentFile(src, "wb", header={"SQ": [{"SN": "chr1", "LN": 100}]}) as stream:
        record = pysam.AlignedSegment()
        record.query_name = "only"
        record.flag = 4
        stream.write(record)
    output = tmp_path / "new.bam"
    with pytest.raises(ValueError, match="No record moved"):
        permute_bam(src, output, seed=7, shuffle="records")
    assert not output.exists()
