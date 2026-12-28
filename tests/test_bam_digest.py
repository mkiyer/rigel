"""Regression tests for Finding G:
1. Pass-2 annotated-BAM identity verification across valid zero, missing, and malformed NM/NH tags
   (both template_digest and mismatch denominator / tag parse counts in SAME_AS_THE_SCAN).
2. Duplicate-alignment NM conflict checking comparing only observed NM tags (has_nm == true).
"""

from __future__ import annotations

import pytest
from _bam_builder import R1_FWD, R2_REV, SECONDARY, record, write_bam
from _two_genes import two_gene_index

from rigel.config import BamScanConfig, CalibrationConfig, EMConfig, PipelineConfig
from rigel.pipeline import run_pipeline, scan_and_buffer


def _make_unspliced_bam(path, *, nm_kind: str = "zero", nh_kind: str = "one") -> None:
    """Write a three-pair unspliced BAM at gene A with specified NM and NH tag representations."""
    records = []
    for i in range(3):
        for flag, pos, mpos in ((R1_FWD, 110, 210), (R2_REV, 210, 110)):
            nm_arg = 0 if nm_kind == "zero" else None
            nh_arg = 1 if nh_kind == "one" else None
            rec = record(str(i), flag, pos, "75M", mpos, nm=nm_arg, nh=nh_arg)
            if nm_kind == "bad_str":
                rec.set_tag("NM", "bad", "Z")
            elif nm_kind == "bad_neg":
                rec.set_tag("NM", -1, "i")
            if nh_kind == "bad_str":
                rec.set_tag("NH", "bad", "Z")
            records.append(rec)
    write_bam(path, records, {"chr1": 2500})


def _pipeline_cfg(annotated_bam):
    return PipelineConfig(
        scan=BamScanConfig(total_threads=1),
        em=EMConfig(n_threads=1),
        calibration=CalibrationConfig(n_threads=1),
        annotated_bam_path=annotated_bam,
    )


@pytest.mark.parametrize("nm_kind", ["zero", "missing", "bad_str", "bad_neg"])
def test_unchanged_bam_control_passes_annotation_check(tmp_path, nm_kind):
    """Control: keeping the input BAM unchanged succeeds for valid zero, missing, and malformed NM."""
    index = two_gene_index(tmp_path)
    bam = tmp_path / "reads.bam"
    tagged = tmp_path / "annotated.bam"
    _make_unspliced_bam(bam, nm_kind=nm_kind)

    result = run_pipeline(bam, index, config=_pipeline_cfg(tagged))
    assert tagged.is_file()
    if nm_kind == "zero":
        assert result.stats.n_unique_unspliced_bases == 450
        assert result.stats.mismatch_rate == 1 / 452
    else:
        assert result.stats.n_unique_unspliced_bases == 0
        assert result.stats.mismatch_rate is None


@pytest.mark.parametrize(
    "first_nm, second_nm",
    [
        ("zero", "missing"),
        ("missing", "zero"),
        ("zero", "bad_str"),
        ("bad_str", "zero"),
        ("zero", "bad_neg"),
        ("missing", "bad_str"),
        ("bad_str", "missing"),
    ],
)
def test_annotation_refuses_nm_tag_transition_between_passes(tmp_path, first_nm, second_nm):
    """Swapping the BAM between pass 1 and pass 2 across any transition among valid NM:i:0,
    missing NM, and malformed NM must fail identity verification and preserve any prior output BAM."""
    index = two_gene_index(tmp_path)
    first = tmp_path / "active.bam"
    second = tmp_path / "replacement.bam"
    tagged = tmp_path / "annotated.bam"
    tagged.write_bytes(b"prior-good-bam")

    _make_unspliced_bam(first, nm_kind=first_nm)
    _make_unspliced_bam(second, nm_kind=second_nm)

    with pytest.raises(RuntimeError, match="did not see what the scan saw") as excinfo:
        run_pipeline(
            first,
            index,
            config=_pipeline_cfg(tagged),
            before_annotated_bam=lambda _res: second.replace(first),
        )
    msg = str(excinfo.value)
    assert "template_digest" in msg
    if "zero" in (first_nm, second_nm):
        assert "n_unique_unspliced_bases" in msg
    # Existing annotated BAM is preserved intact on failed second pass.
    assert tagged.read_bytes() == b"prior-good-bam"


@pytest.mark.parametrize(
    "first_nh, second_nh",
    [
        ("one", "missing"),
        ("missing", "one"),
        ("one", "bad_str"),
        ("missing", "bad_str"),
    ],
)
def test_annotation_refuses_nh_tag_transition_between_passes(tmp_path, first_nh, second_nh):
    """Transitions among valid NH:i:1, missing NH, and malformed NH must change the pass-2 digest."""
    index = two_gene_index(tmp_path)
    first = tmp_path / "active.bam"
    second = tmp_path / "replacement.bam"
    tagged = tmp_path / "annotated.bam"

    _make_unspliced_bam(first, nh_kind=first_nh)
    _make_unspliced_bam(second, nh_kind=second_nh)

    with pytest.raises(RuntimeError, match="did not see what the scan saw"):
        run_pipeline(
            first,
            index,
            config=_pipeline_cfg(tagged),
            before_annotated_bam=lambda _res: second.replace(first),
        )
    assert not tagged.exists()


def test_annotation_refuses_a_bam_that_lost_the_alignment_a_pair_is_placed_at(tmp_path):
    """A read pair is placed at its second alignment, the one without a mismatch, and the BAM read again holds only the
    first: the pass is refused by its counts, as after any other change."""
    index = two_gene_index(tmp_path)
    first = tmp_path / "active.bam"
    second = tmp_path / "replacement.bam"
    tagged = tmp_path / "annotated.bam"

    def pair(name, offset, *, nm=0, nh=1, extra=0):
        at = 110 + offset, 210 + offset
        return [
            record(name, R1_FWD | extra, at[0], "75M", at[1], nh=nh, nm=nm),
            record(name, R2_REV | extra, at[1], "75M", at[0], nh=nh, nm=0),
        ]

    held = [r for i in range(3) for r in pair(str(i), 0)] + pair("two", 0, nm=1, nh=2)
    write_bam(first, held + pair("two", 1000, nh=2, extra=SECONDARY), {"chr1": 2500})
    write_bam(second, held, {"chr1": 2500})
    with pytest.raises(RuntimeError, match="did not see what the scan saw"):
        run_pipeline(
            first,
            index,
            config=_pipeline_cfg(tagged),
            before_annotated_bam=lambda _res: second.replace(first),
        )
    assert not tagged.exists()


@pytest.mark.parametrize(
    "r1_nms, expected_conflicts, expected_mm, expected_bases",
    [
        # Missing or malformed NM paired with a single observed NM value is NOT a conflict.
        ([None, 2], 0, 2, 150),
        ([2, None], 0, 2, 150),
        (["bad", 2], 0, 2, 150),
        ([None, 0], 0, 0, 150),
        ([None, None], 0, 0, 75),
        # Two distinct observed NM values (including observed 0 vs positive) ARE a conflict, keeping max.
        ([0, 2], 1, 2, 150),
        ([1, 4], 1, 4, 150),
        ([None, 0, 3], 1, 3, 150),
    ],
    ids=[
        "missing_plus_pos",
        "pos_plus_missing",
        "invalid_plus_pos",
        "missing_plus_zero",
        "all_missing",
        "observed_zero_vs_pos",
        "observed_1_vs_4",
        "missing_plus_0_and_3",
    ],
)
def test_duplicate_alignment_nm_conflict_compares_only_observed_nm(
    tmp_path, r1_nms, expected_conflicts, expected_mm, expected_bases
):
    """Repeated records of one mate alignment compare only observed NM tags (has_nm == true):
    the numeric default 0 of a missing or invalid NM tag never triggers a false conflict."""
    index = two_gene_index(tmp_path)
    bam = tmp_path / "dup_nm.bam"
    records = []
    for k, val in enumerate(r1_nms):
        flag = R1_FWD | (SECONDARY if k > 0 else 0)
        nm_arg = val if isinstance(val, int) else None
        rec = record("p1", flag, 110, "75M", 210, nm=nm_arg)
        if val == "bad":
            rec.set_tag("NM", "bad", "Z")
        records.append(rec)
    records.append(record("p1", R2_REV, 210, "75M", 110, nm=0))
    write_bam(bam, records, {"chr1": 2500})

    stats, _sm, _buf, _payload = scan_and_buffer(str(bam), index, BamScanConfig(total_threads=1))
    assert stats.n_nm_conflicting == expected_conflicts
    assert stats.n_unique_unspliced_mismatches == expected_mm
    assert stats.n_unique_unspliced_bases == expected_bases
