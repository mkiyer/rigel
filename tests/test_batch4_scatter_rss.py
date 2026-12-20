"""Tests for Batch 4 Worktree 1: partition-scatter RSS reductions, pipeline buffer lifetimes, and candidate-weighted
EM locus scheduling."""

from __future__ import annotations

import dataclasses

import numpy as np
import pandas as pd
import pytest

from rigel.annotate import AnnotationTable
from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.estimator import AbundanceEstimator
from rigel.locus import Locus, MultiLocus
from rigel.locus_partition import partition_and_free
from rigel.native import (
    FRAG_AMBIG_OPP_STRAND,
    FRAG_AMBIG_SAME_STRAND,
    FRAG_MULTIMAPPER,
    FRAG_UNAMBIG,
    NativeFragmentScorer,
    StreamingScorer,
)
from rigel.pipeline import run_pipeline
from rigel.routing import FragmentRouter
from rigel.scored_fragments import LocusPartition, ScoredFragments
from rigel.sim import GDNAConfig, ReadSimConfig, Scenario
from rigel.splice import SpliceType
from rigel.stats import PipelineStats


def _make_native_scorer(n_transcripts: int = 4, *, oh_gate: bool = True) -> NativeFragmentScorer:
    """Minimal NativeFragmentScorer for direct StreamingScorer tests."""
    one = np.ones(n_transcripts, dtype=np.int32)
    return NativeFragmentScorer(
        log_p_sense=float(np.log(0.95)),
        log_p_antisense=float(np.log(0.05)),
        r1_antisense=False,
        overhang_log_penalty=-np.inf if oh_gate else -1.0,
        mismatch_log_penalty=-2.0,
        clip_log_penalty=-1.0,
        fl_log_prob=None,
        gdna_fl_log_prob=None,
        t_strand_arr=np.array([1, 1, -1, 1][:n_transcripts], dtype=np.int8),
        t_length_arr=500 * one,
        exon_offsets=np.arange(n_transcripts + 1, dtype=np.int32),
        exon_starts=np.zeros(n_transcripts, dtype=np.int32),
        exon_ends=500 * one,
        exon_cumsum=np.zeros(n_transcripts, dtype=np.int32),
        t_is_synthetic_arr=np.zeros(n_transcripts, dtype=np.uint8),
        t_ref_arr=np.zeros(n_transcripts, dtype=np.int32),
        pruning_max_ll_delta=10.0,
    )


def _mixed_scoring_chunk() -> dict[str, np.ndarray]:
    """A single chunk exercising every routing outcome:
    - deterministic spliced unambiguous (frag_id 10)
    - gated deterministic via overhang (frag_id 11)
    - EM-routed unspliced unambiguous (frag_id 12)
    - EM-routed ambig same-strand (frag_id 13)
    - EM-routed ambig opp-strand (frag_id 14)
    - EM-routed multimapper with genic + intergenic places (frag_id 15, two rows)
    - intergenic-only multimapper (frag_id 16, two rows with 0 transcript candidates)
    - gated multimapper (frag_id 17, spliced hit with overhang)
    """
    rows = [
        # (frag_id, fclass, stype, align_strand, read_len, g_fp, g_sta, nm, clip, cands[(t, flen, ebp)])
        (10, FRAG_UNAMBIG, int(SpliceType.SPLICED_ANNOT), 1, 100, 300, 10, 0, 0, [(0, 200, 100)]),
        (11, FRAG_UNAMBIG, int(SpliceType.SPLICED_ANNOT), 1, 100, 300, 10, 0, 0, [(0, 200, 90)]),
        (12, FRAG_UNAMBIG, int(SpliceType.UNSPLICED), 1, 100, 200, 50, 0, 0, [(0, 200, 100)]),
        (
            13,
            FRAG_AMBIG_SAME_STRAND,
            int(SpliceType.SPLICED_ANNOT),
            1,
            100,
            250,
            20,
            0,
            0,
            [(0, 200, 100), (1, 210, 100)],
        ),
        (
            14,
            FRAG_AMBIG_OPP_STRAND,
            int(SpliceType.UNSPLICED),
            1,
            100,
            200,
            30,
            0,
            0,
            [(0, 200, 100), (2, 200, 100)],
        ),
        # Multimapper with genic hit + intergenic hit
        (15, FRAG_MULTIMAPPER, int(SpliceType.UNSPLICED), 1, 100, 200, 40, 0, 0, [(1, 200, 100)]),
        (15, FRAG_MULTIMAPPER, int(SpliceType.UNSPLICED), 1, 100, 200, 400, 0, 0, []),
        # Intergenic-only multimapper (unspliced, 0 transcript candidates)
        (16, FRAG_MULTIMAPPER, int(SpliceType.UNSPLICED), 1, 100, 200, 100, 0, 0, []),
        (16, FRAG_MULTIMAPPER, int(SpliceType.UNSPLICED), 1, 100, 200, 300, 0, 0, []),
        # Gated multimapper (spliced with overhang > 0, so no RNA and no gDNA)
        (
            17,
            FRAG_MULTIMAPPER,
            int(SpliceType.SPLICED_ANNOT),
            1,
            100,
            200,
            50,
            0,
            0,
            [(0, 200, 80)],
        ),
    ]
    t_offsets = [0]
    t_indices, frag_lengths, exon_bp = [], [], []
    for r in rows:
        for t, fl, ebp in r[9]:
            t_indices.append(t)
            frag_lengths.append(fl)
            exon_bp.append(ebp)
        t_offsets.append(len(t_indices))
    return {
        "t_offsets": np.array(t_offsets, dtype=np.int32),
        "t_indices": np.array(t_indices, dtype=np.int32),
        "frag_lengths": np.array(frag_lengths, dtype=np.int32),
        "exon_bp": np.array(exon_bp, dtype=np.uint16),
        "junction_mismatches": np.zeros(len(t_indices), dtype=np.uint16),
        "splice_type": np.array([r[2] for r in rows], dtype=np.uint8),
        "align_strand": np.array([r[3] for r in rows], dtype=np.uint8),
        "fragment_classes": np.array([r[1] for r in rows], dtype=np.uint8),
        "frag_id": np.array([r[0] for r in rows], dtype=np.int64),
        "read_length": np.array([r[4] for r in rows], dtype=np.uint16),
        "genomic_footprint": np.array([r[5] for r in rows], dtype=np.int32),
        "genomic_start": np.array([r[6] for r in rows], dtype=np.int32),
        "nm": np.array([r[7] for r in rows], dtype=np.uint16),
        "clip": np.array([r[8] for r in rows], dtype=np.uint16),
    }


def _repeated_scoring_chunk(repeats):
    src = _mixed_scoring_chunk()
    chunk = {name: np.tile(v, repeats) for name, v in src.items() if name != "t_offsets"}
    chunk["frag_id"] += np.repeat(8 * np.arange(repeats), len(src["frag_id"]))
    sizes = np.tile(np.diff(src["t_offsets"]), repeats)
    chunk["t_offsets"] = np.concatenate(([0], np.cumsum(sizes))).astype(np.int32)
    return chunk


def _scoring_slice(chunk, start, stop):
    offsets = chunk["t_offsets"][start : stop + 1]
    result = {"t_offsets": offsets - offsets[0]}
    for key, v in chunk.items():
        if key in ("t_indices", "frag_lengths", "exon_bp", "junction_mismatches"):
            result[key] = v[offsets[0] : offsets[-1]]
        elif key != "t_offsets":
            result[key] = v[start:stop]
    return result


@pytest.mark.parametrize("annotations", [False, True])
def test_parallel_scoring_preserves_every_output_across_split_multimappers(annotations):
    # Each cut after row 5 separates the genic and intergenic hits of one
    # multimapper. The next call must continue that group on the caller.
    chunk = _repeated_scoring_chunk(17037)
    n = len(chunk["frag_id"])
    chunk["log_weight"] = np.linspace(-1, 0, n, dtype=np.float32)
    scorer = _make_native_scorer()

    def run(threads, cuts):
        counts = np.full((4, 6), 0.25)
        stream = StreamingScorer(scorer, counts, annotations, n_threads=threads)
        for a, b in zip(cuts[:-1], cuts[1:], strict=True):
            stream.score_chunk(_scoring_slice(chunk, a, b))
        return dict(stream.finish(), counts=counts)

    expected = run(1, [0, n])
    assert expected["n_em_multimapper"] == 17037
    assert expected["n_deterministic"] == 17037
    for threads in (2, 3, 8):
        actual = run(threads, [0, 6, 8226, 32766, n - 4, n - 4, n])
        assert actual.keys() == expected.keys()
        for name, values in expected.items():
            if isinstance(values, np.ndarray):
                assert actual[name].dtype == values.dtype
                assert actual[name].tobytes() == values.tobytes(), name
            else:
                assert actual[name] == values, name


@pytest.mark.parametrize("threads", [1, 4])
def test_packed_likelihoods_restore_original_bits_after_repeated_slices(threads):
    from rigel.native import PackedLikelihoods, build_partition_offsets, scatter_likelihoods

    chunk = _repeated_scoring_chunk(17003)
    chunk["log_weight"] = np.linspace(-0.7, 0.0, len(chunk["frag_id"]), dtype=np.float32)
    n = len(chunk["frag_id"])
    scorer = _make_native_scorer()

    def score(pack):
        stream = StreamingScorer(scorer, np.zeros((4, 6)), n_threads=threads, pack_likelihoods=pack)
        # Split a multimapper across chunks and leave the last group open.
        cuts = (0, 6, 6, 12913, n - 1, n)
        for start, end in zip(cuts[:-1], cuts[1:], strict=True):
            stream.score_chunk(_scoring_slice(chunk, start, end))
        return stream.finish()

    dense = score(False)
    result = score(True)
    scores = dense["log_liks"]
    packed = result["log_liks"]
    assert isinstance(packed, PackedLikelihoods)
    assert len(packed) == len(scores)
    assert packed.all_finite() == np.isfinite(scores).all()
    for indices in ([], [0, 65, -len(scores), 64, 63, 63, -1]):
        selected = np.array(indices, dtype=np.int64)
        np.testing.assert_array_equal(packed.take(selected), scores.take(selected), strict=True)
    for bad in (len(scores), -len(scores) - 1, np.iinfo(np.int64).min, np.iinfo(np.int64).max):
        with pytest.raises(IndexError):
            packed.take(np.array([0, bad], dtype=np.int64))
    with pytest.raises(TypeError):
        packed.take(np.array([0.5], dtype=np.float64))
    unaligned = np.ndarray(1, dtype=np.int64, buffer=bytearray(9), offset=1)
    with pytest.raises(ValueError, match="unaligned"):
        packed.take(unaligned)
    np.testing.assert_array_equal(result["offsets"], dense["offsets"])
    # A copy can begin in the middle of a run. Reorder overlapping slices
    # a second time, without retaining the original storage.
    boundaries = np.array([0, 1, 1, 63, 64, 65, 513, len(scores)], dtype=np.int64)
    first = [np.array([3, 0, 6, 5, 2, 5, 3, 1], dtype=np.int32)]
    mid = build_partition_offsets(boundaries, first, 1)
    (copy,) = scatter_likelihoods(packed, boundaries, first, mid, 1, threads, keep_packed=True)
    raw = np.concatenate([scores[boundaries[i] : boundaries[i + 1]] for i in first[0]])
    del result, packed
    more = [np.arange(len(first[0]) - 1, -1, -1, dtype=np.int64)]
    dest = build_partition_offsets(mid[0], more, 1)
    (actual,) = scatter_likelihoods(copy, mid[0], more, dest, 1, threads)
    expected = np.concatenate([raw[mid[0][i] : mid[0][i + 1]] for i in more[0]])
    assert actual.dtype == expected.dtype == np.float32
    assert actual.tobytes() == expected.tobytes()


@pytest.mark.parametrize("threads", [1, 4])
def test_packed_coverage_preserves_weights_across_scoring_chunks_and_partition_order(threads):
    from rigel.native import PackedCoverage, build_partition_offsets, scatter_coverage

    # The final multimapper is closed by finish(). Some internal groups
    # straddle chunk boundaries and the empty chunk closes none of them.
    chunk = _repeated_scoring_chunk(17037)
    chunk["frag_lengths"][:] = 80
    chunk["genomic_start"][:] = 160
    chunk["genomic_start"][::7] = 9
    n = len(chunk["frag_id"]) - 3
    scorer = _make_native_scorer()

    def run(pack):
        stream = StreamingScorer(scorer, np.zeros((4, 6)), n_threads=threads, pack_coverage=pack)
        cuts = (0, 6, 6, 513, n - 1, n)
        for start, end in zip(cuts[:-1], cuts[1:], strict=True):
            stream.score_chunk(_scoring_slice(chunk, start, end))
        return stream.finish()

    original = run(False)
    compact = run(True)
    expected = original["coverage_weights"]
    packed = compact["coverage_weights"]
    assert isinstance(packed, PackedCoverage)
    assert len(packed) == expected.size
    assert expected.min() == 1.0 < expected.max()
    assert packed.nbytes < expected.nbytes // 2
    offsets = original["offsets"]
    np.testing.assert_array_equal(offsets, compact["offsets"])

    ids = np.arange(offsets.size - 1, dtype=np.int32)
    units = [ids[::2].copy(), ids[1::2][::-1].astype(np.int64)]
    target = build_partition_offsets(offsets, units, 2)
    actual = scatter_coverage(packed, offsets, units, target, 2, threads)
    for rows, got in zip(units, actual, strict=True):
        want = np.concatenate([expected[offsets[i] : offsets[i + 1]] for i in rows])
        np.testing.assert_array_equal(got, want, strict=True)


def test_packed_coverage_copy_starts_and_ends_inside_groups():
    from rigel.native import build_partition_offsets, scatter_coverage

    chunk = _repeated_scoring_chunk(120)
    chunk["frag_lengths"][:] = 80
    chunk["genomic_start"][::5] = 160
    scorer = _make_native_scorer()
    results = []
    for pack in (False, True):
        stream = StreamingScorer(scorer, np.zeros((4, 6)), pack_coverage=pack)
        stream.score_chunk(chunk)
        results.append(stream.finish()["coverage_weights"])
    dense, packed = results
    assert dense.size > 257 and len(packed) == dense.size
    assert np.any(dense > 1.0) and np.any(dense == 1.0)
    # Include empty rows, a multi-word slice and an incomplete last word.
    offsets = np.array([0, 1, 63, 63, 64, 65, 257, dense.size], dtype=np.int64)
    units = [np.array([6, 0, 4, 2, 5, 1, 3, 5, 6], dtype=np.int32)]
    target = build_partition_offsets(offsets, units, 1)
    (actual,) = scatter_coverage(packed, offsets, units, target, 1)
    want = np.concatenate([dense[offsets[i] : offsets[i + 1]] for i in units[0]])
    np.testing.assert_array_equal(actual, want, strict=True)
    (repacked,) = scatter_coverage(packed, offsets, units, target, 1, keep_packed=True)
    assert len(repacked) == want.size
    # Request the last row first. Its first exception may belong to a word
    # containing the end of the preceding row.
    reverse = [np.arange(len(units[0]) - 1, -1, -1, dtype=np.int64)]
    back = build_partition_offsets(target[0], reverse, 1)
    (reversed_rows,) = scatter_coverage(repacked, target[0], reverse, back, 1)
    expected = np.concatenate([dense[offsets[i] : offsets[i + 1]] for i in units[0][::-1]])
    np.testing.assert_array_equal(reversed_rows, expected, strict=True)
    invalid = offsets.copy()
    invalid[-1] += 1
    with pytest.raises(ValueError, match="out of bounds"):
        scatter_coverage(packed, invalid, units, target, 1, keep_packed=True)
    target[0][-1] -= 1
    with pytest.raises(ValueError, match="disagree"):
        scatter_coverage(packed, offsets, units, target, 1)


def test_packed_coverage_accepts_no_candidates():
    from rigel.native import scatter_coverage

    stream = StreamingScorer(_make_native_scorer(), np.zeros((4, 6)), pack_coverage=True)
    packed = stream.finish()["coverage_weights"]
    assert len(packed) == packed.nbytes == 0
    offsets = np.zeros(2, dtype=np.int64)
    units = [np.array([0], dtype=np.int64)]
    (got,) = scatter_coverage(packed, offsets, units, [offsets], 1)
    np.testing.assert_array_equal(got, np.empty(0, dtype=np.float32), strict=True)

    (empty,) = scatter_coverage(packed, offsets, units, [offsets], 1, keep_packed=True)
    assert len(empty) == empty.nbytes == 0


@pytest.mark.parametrize("mode", ["map", "vbem", "map-newton", "map-sparse"])
@pytest.mark.parametrize("assignment", ["fractional", "sample"])
@pytest.mark.parametrize("score_width", [None, 2, 64, 129])
def test_packed_columns_match_dense_for_tied_rows(mode, assignment, score_width):
    from _em_harness import _make_locus_em_data
    from rigel.native import PackedCoverage, PackedLikelihoods

    # First use identical likelihoods so only coverage breaks the sorting
    # ties. Also exercise runs of equal scores interrupted by mismatches.
    # Width 64 aligns rows with words, with both explicit and implicit
    # coverage values in each. At width 129, each row crosses two word boundaries and starts
    # one bit later than its predecessor. All coverage weights equal one.
    use_scores = score_width is not None
    width = score_width or 2
    repeats = 193 if width == 2 else width * 32
    chunk = _repeated_scoring_chunk(repeats)
    chunk["frag_lengths"][:] = 80
    chunk["genomic_start"][:] = 160
    if width == 2:
        chunk["genomic_start"].reshape(repeats, -1)[:, 2] = np.arange(repeats) % 80
    elif width == 64:
        chunk["genomic_start"][::7] = 9

    if use_scores:
        chunk["t_indices"][chunk["t_indices"] == 2] = 3  # all candidates on the same strand
        chunk["junction_mismatches"][::167] = 1

    def partition(pack):
        stream = StreamingScorer(
            _make_native_scorer(),
            np.zeros((4, 6)),
            pack_coverage=pack,
            pack_likelihoods=pack and use_scores,
        )
        stream.score_chunk(chunk)
        scored = stream.finish()
        weights = scored["coverage_weights"]
        data, loci, _ = _make_locus_em_data([range(width)] * (len(weights) // width))
        data.coverage_weights = weights
        if use_scores:
            data.log_liks = scored["log_liks"]
            # Alternate the last label to break otherwise exact ties.
            data.count_cols[width - 1 :: 2 * width] = 1
        loci[0].unit_indices[:] = np.random.default_rng(37).permutation(data.n_units)
        part = partition_and_free(data, loci)[0]
        assert data.coverage_weights is None
        assert isinstance(part.coverage_weights, PackedCoverage if pack else np.ndarray)
        assert isinstance(part.log_liks, PackedLikelihoods if pack and use_scores else np.ndarray)
        return part

    def solve(part, consume):
        config = EMConfig(mode=mode, assignment_mode=assignment, n_threads=3, seed=17, iterations=5)
        est = AbundanceEstimator(width, em_config=config)
        result = est.run_batch_locus_em_partitioned(
            [part],
            [np.arange(width, dtype=np.int32)],
            np.zeros(1),
            emit_assignments=True,
            emit_class_mass=True,
            consume_coverage=consume,
            unit_group=(np.arange(part.n_units) % 2).astype(np.uint8)
            if assignment == "fractional"
            else None,
        )
        assert (part.coverage_weights is None) == consume
        return est.em_counts, *result

    dense, packed = partition(False), partition(True)
    assert packed.coverage_weights.nbytes < dense.coverage_weights.nbytes // 2
    expected = solve(dense, False)
    if width == 64:
        rows = dense.coverage_weights.reshape(-1, width)
        assert (rows.min(axis=1) == 1).all() and (rows.max(axis=1) > 1).all()
    if width == 129:
        assert np.all(dense.coverage_weights == 1)
        assert np.unique(dense.log_liks.reshape(-1, width), axis=0).shape[0] > 64
    if use_scores:
        assert np.unique(dense.log_liks).size > 1
        assert packed.log_liks.nbytes < dense.log_liks.nbytes
    elif mode == "map" and assignment == "fractional":
        rows = dense.coverage_weights.reshape(-1, 2).astype(np.float64)
        votes = (rows / rows.sum(axis=1, keepdims=True)).sum(axis=0)
        assert votes[0] > votes[1]
        np.testing.assert_allclose(expected[0].sum(axis=1), votes, rtol=1e-12)

    def check(consume):
        for actual, want in zip(solve(packed, consume), expected, strict=True):
            np.testing.assert_array_equal(actual, want, strict=True)

    check(False)
    check(True)
    if use_scores:
        # Likelihoods can also be compact when coverage is dense.
        packed.coverage_weights = dense.coverage_weights
        check(True)


@pytest.mark.parametrize("column", ["log_liks", "coverage_weights"])
def test_packed_length_is_checked_before_a_one_shot_transfer(column):
    from _em_harness import _make_locus_em_data

    data, loci, prior = _make_locus_em_data([[0]])
    part = partition_and_free(data, loci)[0]
    stream = StreamingScorer(
        _make_native_scorer(), np.zeros((4, 6)), pack_coverage=True, pack_likelihoods=True
    )
    empty = stream.finish()[column]
    setattr(part, column, empty)
    estimator = AbundanceEstimator(1, em_config=EMConfig(n_threads=1))
    with pytest.raises(ValueError, match="candidate array"):
        estimator.run_batch_locus_em_partitioned(
            [part], [loci[0].transcript_indices], prior, consume_coverage=True
        )
    assert getattr(part, column) is empty and part.coverage_weights is not None
    assert not estimator.em_counts.any()


def test_scoring_keeps_one_oversized_multimapper_whole():
    chunk = _repeated_scoring_chunk(15000)
    chunk["fragment_classes"][:] = FRAG_MULTIMAPPER
    chunk["frag_id"][:] = 9
    stream = StreamingScorer(_make_native_scorer(), np.zeros((4, 6)), n_threads=4)
    stream.score_chunk(chunk)
    out = stream.finish()
    assert out["n_em_multimapper"] == 1
    assert out["frag_ids"].tolist() == [9]


def test_scorer_refuses_negative_thread_count():
    with pytest.raises(ValueError, match="n_threads"):
        StreamingScorer(_make_native_scorer(), np.zeros((4, 6)), n_threads=-1)


def test_scored_fragments_and_locus_partition_drop_splice_type():
    sf_fields = {f.name for f in dataclasses.fields(ScoredFragments)}
    lp_fields = {f.name for f in dataclasses.fields(LocusPartition)}
    assert "splice_type" not in sf_fields
    assert "splice_type" not in lp_fields

    scorer = _make_native_scorer()
    unambig = np.zeros((4, 6), dtype=np.float64)
    ss = StreamingScorer(scorer, unambig)
    ss.score_chunk(_mixed_scoring_chunk())
    out = ss.finish()
    assert "splice_types" not in out


def test_streaming_scorer_emit_annotations_false_skips_annotation_arrays_and_keeps_exact_csr():
    scorer = _make_native_scorer()
    chunk = _mixed_scoring_chunk()

    ua_with = np.zeros((4, 6), dtype=np.float64)
    s_with = StreamingScorer(scorer, ua_with, emit_annotations=True)
    s_with.score_chunk(chunk)
    out_with = s_with.finish()

    ua_without = np.zeros((4, 6), dtype=np.float64)
    s_without = StreamingScorer(scorer, ua_without, emit_annotations=False)
    s_without.score_chunk(chunk)
    out_without = s_without.finish()

    # Non-vacuity: every outcome actually fired in the fixture
    assert out_with["n_deterministic"] == 1
    assert out_with["n_gated"] == 2
    assert out_with["n_em_unambig"] == 1
    assert out_with["n_em_ambig_same_strand"] == 1
    assert out_with["n_em_ambig_opp_strand"] == 1
    assert out_with["n_em_multimapper"] == 1
    assert out_with["n_intergenic"] == 1
    assert len(out_with["frag_classes"]) == 4
    assert len(out_with["det_tids"]) == 1
    assert len(out_with["det_fids"]) == 1
    assert len(out_with["gated_fids"]) == 2
    assert len(out_with["gated_classes"]) == 2
    assert len(out_with["intergenic_fids"]) == 1

    # Annotation-only arrays are empty with exact dtypes when emit_annotations=False
    expected_empty = {
        "frag_classes": np.int8,
        "det_tids": np.int32,
        "det_fids": np.int64,
        "gated_fids": np.int64,
        "gated_classes": np.int8,
        "intergenic_fids": np.int64,
    }
    for key, dtype in expected_empty.items():
        arr = out_without[key]
        assert arr.shape == (0,), f"{key} should be empty when emit_annotations=False"
        assert arr.dtype == dtype, f"{key} dtype mismatch: {arr.dtype} vs {dtype}"

    # CSR arrays, frag_ids (for BAM-order locus building), routing stats, and unambig_counts are bit-identical
    np.testing.assert_array_equal(ua_without, ua_with)
    for key in (
        "offsets",
        "t_indices",
        "log_liks",
        "count_cols",
        "coverage_weights",
        "gdna_excluded",
        "gdna_log_liks",
        "intergenic_log_liks",
        "frag_ids",
    ):
        np.testing.assert_array_equal(out_without[key], out_with[key], err_msg=f"mismatch in {key}")
    for stat_key in (
        "n_deterministic",
        "n_em_unambig",
        "n_em_ambig_same_strand",
        "n_em_ambig_opp_strand",
        "n_gated",
        "n_em_multimapper",
        "n_intergenic",
    ):
        assert out_without[stat_key] == out_with[stat_key], f"stat mismatch in {stat_key}"

    # gdna_excluded strictly contains {0, 1} as uint8 so .view(np.bool_) is valid zero-copy
    assert out_without["gdna_excluded"].dtype == np.uint8
    assert set(out_without["gdna_excluded"].tolist()) <= {0, 1}


def test_streaming_scorer_finish_preserves_contents_across_vector_growth():
    """Feed 1025 units (crossing power-of-two capacity 1024 -> 2048) so the output vectors reallocate while they grow;
    finish hands numpy every row."""
    scorer = _make_native_scorer()
    n_rows = 1025
    chunk = {
        "t_offsets": np.arange(n_rows + 1, dtype=np.int32),
        "t_indices": np.zeros(n_rows, dtype=np.int32),
        "frag_lengths": np.full(n_rows, 200, dtype=np.int32),
        "exon_bp": np.full(n_rows, 100, dtype=np.uint16),
        "junction_mismatches": np.zeros(n_rows, dtype=np.uint16),
        "splice_type": np.full(n_rows, int(SpliceType.UNSPLICED), dtype=np.uint8),
        "align_strand": np.ones(n_rows, dtype=np.uint8),
        "fragment_classes": np.full(n_rows, FRAG_UNAMBIG, dtype=np.uint8),
        "frag_id": np.arange(n_rows, dtype=np.int64),
        "read_length": np.full(n_rows, 100, dtype=np.uint16),
        "genomic_footprint": np.full(n_rows, 200, dtype=np.int32),
        "genomic_start": np.full(n_rows, 10, dtype=np.int32),
        "nm": np.zeros(n_rows, dtype=np.uint16),
        "clip": np.zeros(n_rows, dtype=np.uint16),
    }
    ua = np.zeros((4, 6), dtype=np.float64)
    ss = StreamingScorer(scorer, ua, emit_annotations=False)
    ss.score_chunk(chunk)
    out = ss.finish()
    assert len(out["offsets"]) == n_rows + 1
    assert out["offsets"][-1] == n_rows
    np.testing.assert_array_equal(out["frag_ids"], np.arange(n_rows, dtype=np.int64))
    assert out["frag_classes"].shape == (0,)
    assert out["n_em_unambig"] == n_rows


def test_partition_and_free_skips_none_annotation_arrays_and_scatters_present_ones():
    def _build_em(with_annotations: bool) -> ScoredFragments:
        return ScoredFragments(
            offsets=np.array([0, 1, 3, 4], dtype=np.int64),
            t_indices=np.array([0, 1, 2, 0], dtype=np.int32),
            log_liks=np.array([-1.0, -2.0, -3.0, -0.5], dtype=np.float32),
            count_cols=np.array([0, 2, 2, 1], dtype=np.uint8),
            coverage_weights=np.array([1.0, 1.2, 1.3, 1.1], dtype=np.float32),
            gdna_excluded=np.array([False, True, False], dtype=np.bool_),
            gdna_log_liks=np.array([-4.0, -np.inf, -5.0], dtype=np.float32),
            intergenic_log_liks=np.array([-np.inf, -np.inf, -6.0], dtype=np.float32),
            frag_ids=np.array([100, 200, 300], dtype=np.int64) if with_annotations else None,
            frag_class=np.array([0, 1, 3], dtype=np.int8) if with_annotations else None,
            n_units=3,
            n_candidates=4,
        )

    loci = [
        MultiLocus(
            multi_locus_id=0,
            transcript_indices=np.array([0], dtype=np.int32),
            unit_indices=np.array([2, 0], dtype=np.int32),
            span_bp=1000,
            loci=(Locus("chr1", 0, 0, 1000),),
        ),
        MultiLocus(
            multi_locus_id=1,
            transcript_indices=np.array([1, 2], dtype=np.int32),
            unit_indices=np.array([1], dtype=np.int32),
            span_bp=1000,
            loci=(Locus("chr1", 0, 2000, 3000),),
        ),
    ]

    em_none = _build_em(with_annotations=False)
    parts_none = partition_and_free(em_none, loci)
    for li in (0, 1):
        assert parts_none[li].frag_ids is None
        assert parts_none[li].frag_class is None

    em_ann = _build_em(with_annotations=True)
    parts_ann = partition_and_free(em_ann, loci)
    assert em_ann.frag_ids is None
    assert em_ann.frag_class is None
    np.testing.assert_array_equal(parts_ann[0].frag_ids, np.array([300, 100], dtype=np.int64))
    np.testing.assert_array_equal(
        parts_ann[0].frag_class.view(np.int8), np.array([3, 0], dtype=np.int8)
    )
    np.testing.assert_array_equal(parts_ann[1].frag_ids, np.array([200], dtype=np.int64))
    np.testing.assert_array_equal(
        parts_ann[1].frag_class.view(np.int8), np.array([1], dtype=np.int8)
    )

    # Every non-annotation array is bit-identical between the two partitions
    for li in (0, 1):
        for attr in (
            "offsets",
            "t_indices",
            "log_liks",
            "count_cols",
            "coverage_weights",
            "gdna_excluded",
            "gdna_log_liks",
            "intergenic_log_liks",
        ):
            np.testing.assert_array_equal(
                getattr(parts_none[li], attr),
                getattr(parts_ann[li], attr),
                err_msg=f"locus {li} {attr}",
            )
        assert set(parts_none[li].gdna_excluded.tolist()) <= {0, 1}


def test_gdna_excluded_zero_copy_bool_view_from_router():
    """FragmentRouter returns gdna_excluded as a bool array containing strictly {False, True}."""

    class _FakeChunk:
        def __init__(self, arrays):
            self._arrays = arrays
            self.size = len(arrays["frag_id"])
            self.place_offsets = None

        def to_scoring_arrays(self):
            return self._arrays

    class _FakeBuffer:
        def __init__(self, chunk):
            self._chunk = chunk
            self.total_fragments = chunk.size

        def iter_chunks_consuming(self):
            yield self._chunk

    class _FakeEstimator:
        def __init__(self, n_t):
            self.unambig_counts = np.zeros((n_t, 6), dtype=np.float64)

    class _FakeIndex:
        t_df = pd.DataFrame({"is_synthetic": [False, False, False, False]})
        t_to_g_arr = np.array([0, 0, 1, 2], dtype=np.int32)

    scorer = _make_native_scorer()
    chunk_data = _mixed_scoring_chunk()

    stats_no_ann = PipelineStats()
    router_no_ann = FragmentRouter(
        scorer, _FakeEstimator(4), stats_no_ann, _FakeIndex(), annotations=None
    )
    em_no_ann = router_no_ann.route(_FakeBuffer(_FakeChunk(chunk_data)), log_every=1000)

    ann = AnnotationTable.create(capacity=32)
    stats_ann = PipelineStats()
    router_ann = FragmentRouter(scorer, _FakeEstimator(4), stats_ann, _FakeIndex(), annotations=ann)
    em_ann = router_ann.route(_FakeBuffer(_FakeChunk(chunk_data)), log_every=1000)

    assert em_no_ann.gdna_excluded.dtype == np.bool_
    assert em_no_ann.frag_class is None
    assert em_no_ann.frag_ids is not None
    assert em_ann.frag_class is not None
    assert set(em_no_ann.gdna_excluded.view(np.uint8).tolist()) <= {0, 1}
    np.testing.assert_array_equal(em_no_ann.gdna_excluded, em_ann.gdna_excluded)
    assert stats_no_ann.n_intergenic == stats_ann.n_intergenic == 1
    assert stats_no_ann.n_gated_out == stats_ann.n_gated_out == 2
    assert stats_no_ann.deterministic_unambig_units == stats_ann.deterministic_unambig_units == 1


@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_pipeline_with_and_without_annotated_bam_are_bit_identical(
    tmp_path, assignment_mode, monkeypatch
):
    """End-to-end run_pipeline without annotated BAM produces bit-identical counts and stats to a run
    with annotated BAM, and releases frag_ids/frag_class before partition_and_free."""
    sc = Scenario("batch4_ann_parity", genome_length=8000, seed=31, work_dir=tmp_path / "sim")
    sc.add_gene(
        "g1",
        "+",
        [
            {"t_id": "t1", "exons": [(500, 900), (1500, 1900), (2500, 3000)], "abundance": 80},
            {"t_id": "t2", "exons": [(500, 900), (2500, 3000)], "abundance": 40},
        ],
    )
    sc.add_gene(
        "g2",
        "-",
        [
            {"t_id": "t3", "exons": [(4500, 5000), (5600, 6200)], "abundance": 60},
        ],
    )
    oracle = sc.build_oracle(
        n_rna_fragments=2000,
        gdna_fraction=0.25,
        gdna_config=GDNAConfig(),
        sim_config=ReadSimConfig(
            frag_mean=220,
            frag_std=45,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=0.98,
            seed=31,
        ),
    )
    try:
        seen_inputs: list[tuple[bool, bool]] = []
        import rigel.locus_partition as lp_mod

        real_partition = lp_mod.partition_and_free

        def _spy_partition(em_data, multi_loci, *, n_threads):
            assert n_threads == 2
            seen_inputs.append((em_data.frag_ids is None, em_data.frag_class is None))
            return real_partition(em_data, multi_loci, n_threads=n_threads)

        monkeypatch.setattr(lp_mod, "partition_and_free", _spy_partition)

        cfg_plain = PipelineConfig(
            em=EMConfig(seed=31, n_threads=2, assignment_mode=assignment_mode),
            scan=BamScanConfig(sj_strand_tag="auto", total_threads=1),
            annotated_bam_path=None,
        )
        res_plain = run_pipeline(oracle.bam_path, oracle.index, config=cfg_plain)

        ann_bam = tmp_path / f"annotated_{assignment_mode}.bam"
        cfg_ann = PipelineConfig(
            em=EMConfig(seed=31, n_threads=2, assignment_mode=assignment_mode),
            scan=BamScanConfig(sj_strand_tag="auto", total_threads=1),
            annotated_bam_path=ann_bam,
        )
        res_ann = run_pipeline(oracle.bam_path, oracle.index, config=cfg_ann)

        assert seen_inputs == [(True, True), (False, False)]
        assert ann_bam.is_file()

        np.testing.assert_array_equal(res_plain.estimator.t_counts, res_ann.estimator.t_counts)
        np.testing.assert_array_equal(
            res_plain.estimator.unambig_counts, res_ann.estimator.unambig_counts
        )
        np.testing.assert_array_equal(res_plain.estimator.em_counts, res_ann.estimator.em_counts)
        assert res_plain.estimator.gdna_em_count == res_ann.estimator.gdna_em_count
        pd.testing.assert_frame_equal(
            res_plain.estimator.get_counts_df(oracle.index),
            res_ann.estimator.get_counts_df(oracle.index),
            check_exact=True,
        )
        pd.testing.assert_frame_equal(
            res_plain.estimator.get_gene_counts_df(oracle.index),
            res_ann.estimator.get_gene_counts_df(oracle.index),
            check_exact=True,
        )
        pd.testing.assert_frame_equal(
            res_plain.estimator.get_loci_df(oracle.index),
            res_ann.estimator.get_loci_df(oracle.index),
            check_exact=True,
        )
        for field in (
            "n_fragments",
            "n_intergenic",
            "n_gated_out",
            "deterministic_unambig_units",
            "em_routed_unambig_units",
            "em_routed_ambig_same_strand_units",
            "em_routed_ambig_opp_strand_units",
            "em_routed_multimapper_units",
        ):
            assert getattr(res_plain.stats, field) == getattr(res_ann.stats, field), field
    finally:
        sc.cleanup()


def test_schedule_loci_weights_by_n_candidates_and_is_thread_count_invariant():
    """A dense locus with many candidates must be classified as a mega-locus ahead of a wide sparse
    locus with larger n_transcripts * n_units but far fewer candidates, and EM counts must stay
    bit-identical across thread counts."""
    # Locus 0 (wide sparse): 200 transcripts, 20 units, 1 candidate/unit -> n_candidates=20, T*U=4000
    n_t0, n_u0 = 200, 20
    # Locus 1 (dense): 10 transcripts, 50 units, 10 candidates/unit -> n_candidates=500, T*U=500
    n_t1, n_u1 = 10, 50
    n_total_t = n_t0 + n_t1

    t_idx0 = np.arange(n_t0, dtype=np.int32)
    t_idx1 = np.arange(n_t0, n_total_t, dtype=np.int32)

    p0 = LocusPartition(
        locus_id=0,
        n_units=n_u0,
        n_candidates=n_u0,
        offsets=np.arange(n_u0 + 1, dtype=np.int64),
        t_indices=np.arange(n_u0, dtype=np.int32),
        log_liks=np.zeros(n_u0, dtype=np.float32),
        count_cols=np.zeros(n_u0, dtype=np.uint8),
        coverage_weights=np.ones(n_u0, dtype=np.float32),
        gdna_excluded=np.ones(n_u0, dtype=np.uint8),
        gdna_log_liks=np.full(n_u0, -np.inf, dtype=np.float32),
        intergenic_log_liks=np.full(n_u0, -np.inf, dtype=np.float32),
    )

    rng = np.random.default_rng(123)
    ll1 = rng.normal(0.0, 0.5, size=n_u1 * n_t1).astype(np.float32)
    p1 = LocusPartition(
        locus_id=1,
        n_units=n_u1,
        n_candidates=n_u1 * n_t1,
        offsets=np.arange(0, (n_u1 + 1) * n_t1, n_t1, dtype=np.int64),
        t_indices=np.tile(t_idx1, n_u1).astype(np.int32),
        log_liks=ll1,
        count_cols=np.zeros(n_u1 * n_t1, dtype=np.uint8),
        coverage_weights=np.ones(n_u1 * n_t1, dtype=np.float32),
        gdna_excluded=np.zeros(n_u1, dtype=np.uint8),
        gdna_log_liks=np.full(n_u1, -1.5, dtype=np.float32),
        intergenic_log_liks=np.full(n_u1, -np.inf, dtype=np.float32),
    )

    results = {}
    for n_threads in (1, 2, 4):
        est = AbundanceEstimator(
            n_total_t,
            em_config=EMConfig(n_threads=n_threads, assignment_mode="fractional", seed=7),
        )
        total_gdna, rna_arr, gdna_arr, *_ = est.run_batch_locus_em_partitioned(
            [p0, p1],
            [t_idx0, t_idx1],
            gdna_prior_count=np.array([0.0, 5.0], dtype=np.float64),
            rna_prior_count=np.array([20.0, 45.0], dtype=np.float64),
            gdna_eff_len=np.array([1000.0, 1000.0], dtype=np.float64),
            emit_locus_stats=True,
            emit_assignments=False,
        )
        results[n_threads] = (
            est.t_counts.copy(),
            total_gdna,
            rna_arr.copy(),
            gdna_arr.copy(),
            est.locus_stats,
        )

    # At n_threads=2: total_work = 520, fair_share = 260 -> Locus 1 (500) is mega, Locus 0 (20) is not
    stats_by_locus = {s["locus_idx"]: s for s in results[2][4]}
    assert stats_by_locus[1]["is_mega_locus"] is True
    assert stats_by_locus[1]["estep_threads_used"] == 2
    assert stats_by_locus[0]["is_mega_locus"] is False
    assert stats_by_locus[0]["estep_threads_used"] == 1

    # Counts are bit-identical across n_threads = 1, 2, 4
    ref_counts, ref_gdna, ref_rna, ref_l_gdna, _ = results[1]
    for nt in (2, 4):
        t_counts, total_gdna, rna_arr, gdna_arr, _ = results[nt]
        np.testing.assert_array_equal(t_counts, ref_counts)
        assert total_gdna == ref_gdna
        np.testing.assert_array_equal(rna_arr, ref_rna)
        np.testing.assert_array_equal(gdna_arr, ref_l_gdna)


def test_schedule_loci_gives_gdna_only_locus_unit_work():
    """A locus with n_candidates == 0 and n_units > 0 (gDNA-only units) gets positive work = n_units
    and is promoted to mega-locus when it dominates under n_threads=2."""
    # Locus 0: 10 units with 1 RNA candidate each -> work = max(10, 10) = 10
    p0 = LocusPartition(
        locus_id=0,
        n_units=10,
        n_candidates=10,
        offsets=np.arange(11, dtype=np.int64),
        t_indices=np.zeros(10, dtype=np.int32),
        log_liks=np.zeros(10, dtype=np.float32),
        count_cols=np.zeros(10, dtype=np.uint8),
        coverage_weights=np.ones(10, dtype=np.float32),
        gdna_excluded=np.ones(10, dtype=np.uint8),
        gdna_log_liks=np.full(10, -np.inf, dtype=np.float32),
        intergenic_log_liks=np.full(10, -np.inf, dtype=np.float32),
    )
    # Locus 1: 50 gDNA-only units (0 RNA candidates) -> work = max(0, 50) = 50
    p1 = LocusPartition(
        locus_id=1,
        n_units=50,
        n_candidates=0,
        offsets=np.zeros(51, dtype=np.int64),
        t_indices=np.empty(0, dtype=np.int32),
        log_liks=np.empty(0, dtype=np.float32),
        count_cols=np.empty(0, dtype=np.uint8),
        coverage_weights=np.empty(0, dtype=np.float32),
        gdna_excluded=np.zeros(50, dtype=np.uint8),
        gdna_log_liks=np.full(50, -1.0, dtype=np.float32),
        intergenic_log_liks=np.full(50, -np.inf, dtype=np.float32),
    )

    est = AbundanceEstimator(
        2,
        em_config=EMConfig(n_threads=2, assignment_mode="fractional", seed=7),
    )
    est.run_batch_locus_em_partitioned(
        [p0, p1],
        [np.array([0], dtype=np.int32), np.array([1], dtype=np.int32)],
        gdna_prior_count=np.array([0.0, 10.0], dtype=np.float64),
        rna_prior_count=np.array([10.0, 0.0], dtype=np.float64),
        gdna_eff_len=np.array([1000.0, 1000.0], dtype=np.float64),
        emit_locus_stats=True,
        emit_assignments=False,
    )
    stats_by_locus = {s["locus_idx"]: s for s in est.locus_stats}
    # Total work = 60, fair_share = 30 -> Locus 1 (50) is mega, Locus 0 (10) is not
    assert stats_by_locus[1]["is_mega_locus"] is True
    assert stats_by_locus[1]["estep_threads_used"] == 2
    assert stats_by_locus[0]["is_mega_locus"] is False
    assert stats_by_locus[0]["estep_threads_used"] == 1
