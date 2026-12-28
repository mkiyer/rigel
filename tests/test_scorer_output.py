"""What the scorer hands the EM: its output across chunks and threads, the packed score and coverage columns, the
loci's views of them, and the order the EM takes the loci in."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from _em_harness import dense, em_partition

from rigel.annotate import AnnotationTable
from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.estimator import AbundanceEstimator
from rigel.locus import Locus, MultiLocus
from rigel.locus_partition import view_and_free
from rigel._scoring_impl.testing import CANDIDATES_PER_TASK, ROWS_PER_TASK
from rigel.native import (
    FRAG_AMBIG_OPP_STRAND,
    FRAG_AMBIG_SAME_STRAND,
    FRAG_MULTIMAPPER,
    FRAG_UNAMBIG,
    NativeFragmentScorer,
    PackedCoverage,
    PackedLikelihoods,
    StreamingScorer,
)
from rigel.pipeline import run_pipeline
from rigel.routing import FragmentRouter
from rigel.scored_fragments import ScoredFragments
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
        t_strand_arr=np.resize(np.array([1, 1, -1, 1], dtype=np.int8), n_transcripts),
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


def _scored(chunk, *, threads, cuts, annotations, n_transcripts=4):
    """Everything the scorer hands over for ``chunk``, given to it in the pieces between ``cuts``."""
    counts = np.full((n_transcripts, 6), 0.25)
    scorer = _make_native_scorer(n_transcripts)
    stream = StreamingScorer(scorer, counts, annotations, n_threads=threads)
    for a, b in zip(cuts[:-1], cuts[1:], strict=True):
        stream.score_chunk(_scoring_slice(chunk, a, b))
    out = dict(stream.finish(), counts=counts)
    return out | {name: dense(out[name]) for name in ("log_liks", "coverage_weights")}


def _assert_same_output(actual, expected):
    assert actual.keys() == expected.keys()
    for name, values in expected.items():
        if isinstance(values, np.ndarray):
            assert actual[name].dtype == values.dtype
            assert actual[name].tobytes() == values.tobytes(), name
        else:
            assert actual[name] == values, name


@pytest.mark.parametrize("annotations", [False, True])
def test_parallel_scoring_preserves_every_output_across_split_multimappers(annotations):
    # Each cut after row 5 separates the genic and intergenic hits of one
    # multimapper. The next call must continue that group on the caller.
    chunk = _repeated_scoring_chunk(17037)
    n = len(chunk["frag_id"])
    chunk["log_weight"] = np.linspace(-1, 0, n, dtype=np.float32)
    chunk["gdna_log_weight"] = np.linspace(0, 1, n, dtype=np.float32)
    expected = _scored(chunk, threads=1, cuts=[0, n], annotations=annotations)
    assert expected["n_em_multimapper"] == 17037
    assert expected["n_deterministic"] == 17037
    for threads in (2, 3, 8):
        cuts = [0, 6, 8226, 32766, n - 4, n - 4, n]
        actual = _scored(chunk, threads=threads, cuts=cuts, annotations=annotations)
        _assert_same_output(actual, expected)


def test_parallel_scoring_cuts_rows_of_many_candidates_between_fragments():
    """A repeat's rows fill a task with candidates long before they fill it with rows, so a task ends by its candidates:
    between two fragments, never inside a multimapper, and past the limit only for a fragment that alone exceeds it."""
    rng = np.random.default_rng(4)
    n_t, n = 24, ROWS_PER_TASK + 4000
    assert n_t * ROWS_PER_TASK > 2 * CANDIDATES_PER_TASK
    # multimappers of up to 40 hits, and one whose hits alone pass a task's limit
    hits = rng.integers(1, 40, n)
    hits[20] = CANDIDATES_PER_TASK // n_t + 50
    frag_id = np.repeat(np.arange(n), hits)[:n].astype(np.int64)
    multi = np.bincount(frag_id)[frag_id] > 1
    chunk = {
        "t_offsets": (n_t * np.arange(n + 1)).astype(np.int32),
        "t_indices": np.tile(np.arange(n_t, dtype=np.int32), n),
        "frag_lengths": rng.integers(150, 400, n * n_t).astype(np.int32),
        "exon_bp": np.full(n * n_t, 100, np.uint16),
        "junction_mismatches": np.zeros(n * n_t, np.uint16),
        "splice_type": np.full(n, int(SpliceType.UNSPLICED), np.uint8),
        "align_strand": rng.integers(1, 3, n).astype(np.uint8),
        "fragment_classes": np.where(multi, FRAG_MULTIMAPPER, FRAG_AMBIG_OPP_STRAND).astype(
            np.uint8
        ),
        "frag_id": frag_id,
        "read_length": np.full(n, 100, np.uint16),
        "genomic_footprint": np.full(n, 200, np.int32),
        "genomic_start": rng.integers(0, 300, n).astype(np.int32),
        "nm": rng.integers(0, 3, n).astype(np.uint16),
        "clip": np.zeros(n, np.uint16),
        "log_weight": np.linspace(-1, 0, n, dtype=np.float32),
        "gdna_log_weight": np.linspace(0, 1, n, dtype=np.float32),
    }
    kw = dict(cuts=[0, n], annotations=True, n_transcripts=n_t)
    expected = _scored(chunk, threads=1, **kw)
    assert expected["n_em_multimapper"] == np.unique(frag_id[multi]).size
    for threads in (2, 5):
        _assert_same_output(_scored(chunk, threads=threads, **kw), expected)


def _runs(rng, n):
    """Values in runs of a few to a few hundred, with every float a score can be: both zeros, infinities, a NaN."""
    ends = np.cumsum(rng.geometric(1 / 40, n))
    values = np.append(rng.normal(-3, 2, n), [0.0, -0.0, 0.0, np.inf, -np.inf, np.nan])
    return values.astype(np.float32)[rng.permutation(len(values))][np.searchsorted(ends, range(n))]


def _plateau(rng, n):
    """Coverage weights: one but for exceptions, alone and in stretches, some the next float to one."""
    values = np.where(rng.random(n) < 0.97, 1.0, rng.uniform(1, 9, n)).astype(np.float32)
    values[n // 3 : n // 3 + 200] = np.nextafter(np.float32(1), np.float32(2))
    return values


@pytest.mark.parametrize("column, make", [(PackedLikelihoods, _runs), (PackedCoverage, _plateau)])
@pytest.mark.parametrize("n", [1, 63, 64, 65, 20_000])
def test_a_packed_column_restores_every_bit(column, make, n):
    values = make(np.random.default_rng(n), n)
    packed = column(values)
    assert len(packed) == n
    assert dense(packed).tobytes() == values.tobytes()
    if n == 20_000:
        assert packed.nbytes < values.nbytes // 2
    chosen = np.array([0, -n, n - 1, n // 2, n // 2, -1], dtype=np.int64)
    assert packed.take(chosen).tobytes() == values.take(chosen).tobytes()
    assert packed.take(np.array([], dtype=np.int64)).shape == (0,)
    for bad in (n, -n - 1, np.iinfo(np.int64).min, np.iinfo(np.int64).max):
        with pytest.raises(IndexError):
            packed.take(np.array([0, bad], dtype=np.int64))
    with pytest.raises(TypeError):
        packed.take(np.array([0.5], dtype=np.float64))
    unaligned = np.ndarray(1, dtype=np.int64, buffer=bytearray(9), offset=1)
    with pytest.raises(ValueError, match="unaligned"):
        packed.take(unaligned)


def test_a_scorer_that_saw_no_fragment_hands_over_empty_columns():
    out = StreamingScorer(_make_native_scorer(), np.zeros((4, 6))).finish()
    for name, column in (("log_liks", PackedLikelihoods), ("coverage_weights", PackedCoverage)):
        assert isinstance(out[name], column)
        assert len(out[name]) == out[name].nbytes == 0


@pytest.mark.parametrize("mode", ["map", "vbem"])
@pytest.mark.parametrize("assignment", ["fractional", "sample"])
@pytest.mark.parametrize("width", [2, 64, 129])
def test_a_row_reads_the_same_wherever_it_starts_in_a_word(mode, assignment, width):
    """A packed column keeps 64 candidates' flags to a word, so where a unit's row starts decides which words the EM's
    sort, warm start and posteriors read it from. The same units laid out in another order, behind another locus's
    rows of odd length, must give the same result to the last bit. The units tie in likelihood by the dozen, so the
    order they sort in also reads their coverage and then their count columns."""
    rng = np.random.default_rng(width)
    n = 193 if width == 2 else 96
    scores = np.repeat(rng.normal(-1, 0.3, (8, 1)), width, axis=1)
    scores[2:, width // 2 :] -= 0.5
    scores[4:, width - 1] -= 0.25
    scores = scores.astype(np.float32)[rng.integers(0, 8, n)]
    coverage = np.stack([_plateau(rng, width + 600)[:width] for _ in range(6)])
    coverage[0] = 1.0
    coverage = coverage[rng.integers(0, 6, n)]
    columns = rng.integers(0, 6, (n, width), dtype=np.uint8)

    def solve(order, lead):
        """The units stored in ``order`` after ``lead`` rows of one candidate that belong to the other locus."""
        rows = lead + width * np.arange(n + 1)
        whole = em_partition(
            np.concatenate([np.arange(lead), rows]).astype(np.int64),
            np.concatenate([np.full(lead, width), np.tile(np.arange(width), n)]).astype(np.int32),
            np.concatenate([np.linspace(-9, -8, lead, dtype=np.float32), scores[order].ravel()]),
            np.concatenate([np.full(lead, 2.5, np.float32), coverage[order].ravel()]),
            np.concatenate([np.zeros(lead, np.uint8), columns[order].ravel()]),
            np.ones(lead + n, np.uint8),
            np.full(lead + n, -np.inf, np.float32),
            np.full(lead + n, -np.inf, np.float32),
        )
        whole.unit_indices = (lead + np.argsort(order)).astype(np.int32)  # the units' own order
        whole.n_units, whole.n_candidates = n, n * width
        est = AbundanceEstimator(
            width + 1,
            em_config=EMConfig(
                mode=mode, assignment_mode=assignment, n_threads=3, seed=17, iterations=5
            ),
        )
        result = est.run_batch_locus_em_partitioned(
            [whole],
            [np.arange(width, dtype=np.int32)],
            np.zeros(1),
            emit_assignments=True,
            emit_class_mass=True,
        )
        return est.em_counts, *result

    expected = solve(np.arange(n), 0)
    assert expected[0].sum() == pytest.approx(n, rel=1e-12)
    for lead in (1, 37, 63, 64):
        for got, want in zip(solve(rng.permutation(n), lead), expected, strict=True):
            np.testing.assert_array_equal(got, want, strict=True)


def test_the_initial_allocation_reads_the_packed_coverage():
    """Two transcripts no likelihood separates, and one EM step from the coverage-weighted start under MAP without a
    prior: each unit is shared by its two weights alone, whatever word they lie in."""
    rng = np.random.default_rng(3)
    n = 400
    weights = np.stack([_plateau(rng, n), np.ones(n, np.float32)], axis=1)
    weights[::7] = rng.uniform(1, 4, (len(weights[::7]), 2))
    part = em_partition(
        np.arange(0, 2 * n + 1, 2, dtype=np.int64),
        np.tile(np.array([0, 1], np.int32), n),
        np.zeros(2 * n),
        weights.ravel(),
        np.zeros(2 * n, np.uint8),
        np.ones(n, np.uint8),
        np.full(n, -np.inf, np.float32),
        np.full(n, -np.inf, np.float32),
    )
    est = AbundanceEstimator(
        2,
        em_config=EMConfig(mode="map", assignment_mode="fractional", n_threads=1, iterations=5),
    )
    est.run_batch_locus_em_partitioned([part], [np.array([0, 1], np.int32)], np.zeros(1))
    allocated = (weights / weights.sum(axis=1, keepdims=True, dtype=np.float64)).sum(axis=0)
    assert allocated[0] > allocated[1]
    np.testing.assert_allclose(est.em_counts.sum(axis=1), allocated, rtol=1e-12)


@pytest.mark.parametrize(
    "name, column", [("log_liks", PackedLikelihoods), ("coverage_weights", PackedCoverage)]
)
def test_a_packed_columns_length_is_checked(name, column):
    from _em_harness import _make_locus_em_data

    data, loci, prior = _make_locus_em_data([[0]])
    part = view_and_free(data, loci)[0]
    setattr(part, name, column(np.empty(0, np.float32)))
    estimator = AbundanceEstimator(1, em_config=EMConfig(n_threads=1))
    with pytest.raises(ValueError, match="candidate array"):
        estimator.run_batch_locus_em_partitioned([part], [loci[0].transcript_indices], prior)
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


def test_streaming_scorer_emit_annotations_false_skips_annotation_arrays_and_keeps_exact_csr():
    scorer = _make_native_scorer()
    chunk = _mixed_scoring_chunk()

    ua_with = np.zeros((4, 6), dtype=np.float64)
    s_with = StreamingScorer(scorer, ua_with, emit_annotations=True)
    s_with.score_chunk(chunk)
    out_with = s_with.finish()
    out_with |= {name: dense(out_with[name]) for name in ("log_liks", "coverage_weights")}

    ua_without = np.zeros((4, 6), dtype=np.float64)
    s_without = StreamingScorer(scorer, ua_without, emit_annotations=False)
    s_without.score_chunk(chunk)
    out_without = s_without.finish()
    out_without |= {name: dense(out_without[name]) for name in ("log_liks", "coverage_weights")}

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
    assert len(out_with["intergenic_fids"]) == len(out_with["intergenic_hits"]) == 1
    multimapper = out_with["frag_classes"] == FRAG_MULTIMAPPER
    n_candidates = np.diff(out_with["offsets"])[multimapper].sum()
    # one for each candidate, one for gDNA and one for the intergenic term
    assert len(out_with["best_hits"]) == n_candidates + 2

    # Annotation-only arrays are empty with exact dtypes when emit_annotations=False
    expected_empty = {
        "frag_classes": np.int8,
        "det_tids": np.int32,
        "det_fids": np.int64,
        "gated_fids": np.int64,
        "gated_classes": np.int8,
        "intergenic_fids": np.int64,
        "intergenic_hits": np.int32,
        "best_hits": np.int32,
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


@pytest.mark.parametrize("annotations", [False, True])
def test_a_locus_view_names_its_own_units_and_shares_every_array(annotations):
    arrays = dict(
        offsets=np.array([0, 1, 3, 4, 5, 6], dtype=np.int64),
        t_indices=np.array([0, 1, 2, 0, 0, 0], dtype=np.int32),
        log_liks=PackedLikelihoods(
            np.array([-1.0, -2.0, -3.0, -0.5, -0.7, -0.9], dtype=np.float32)
        ),
        count_cols=np.array([0, 2, 2, 1, 1, 1], dtype=np.uint8),
        coverage_weights=PackedCoverage(np.array([1.0, 1.2, 1.3, 1.1, 1.4, 1.5], dtype=np.float32)),
        # the fourth unit's one gDNA place is intergenic: gDNA is not excluded, and none of it is the locus's. The last
        # lies where gDNA could be and is known to be RNA
        gdna_log_liks=np.array([-4.0, -np.inf, -5.0, -np.inf, -4.5], dtype=np.float32),
        intergenic_log_liks=np.array([-np.inf, -np.inf, -6.0, -6.0, -np.inf], dtype=np.float32),
    )
    em_data = ScoredFragments(
        **arrays,
        gdna_excluded=np.array([False, True, False, False, True]),
        frag_ids=np.array([100, 200, 300, 400, 500], dtype=np.int64) if annotations else None,
        frag_class=np.array([0, 1, 3, 3, 0], dtype=np.int8) if annotations else None,
        n_units=5,
        n_candidates=6,
    )
    loci = [
        MultiLocus(
            multi_locus_id=i,
            transcript_indices=np.array(transcripts, dtype=np.int32),
            unit_indices=np.array(units, dtype=np.int32),
            span_bp=1000,
            loci=(Locus("chr1", 0, 2000 * i, 2000 * i + 1000),),
        )
        for i, (transcripts, units) in enumerate([([0], [2, 0, 3, 4]), ([1, 2], [1])])
    ]
    views = view_and_free(em_data, loci)
    assert em_data.offsets is em_data.log_liks is em_data.frag_ids is None  # released
    assert [(v.n_units, v.n_candidates, v.n_gdna_eligible) for v in views.values()] == [
        (4, 4, 2),
        (1, 2, 0),
    ]
    for i, view in views.items():
        assert view.unit_indices is loci[i].unit_indices
        assert all(getattr(view, name) is array for name, array in arrays.items())
        assert view.gdna_excluded.tolist() == [0, 1, 0, 0, 1]
        assert view.gdna_excluded.dtype == np.uint8
    ids = [None if v.frag_ids is None else v.frag_ids.tolist() for v in views.values()]
    classes = [None if v.frag_class is None else v.frag_class.tolist() for v in views.values()]
    assert ids == ([[300, 100, 400, 500], [200]] if annotations else [None, None])
    assert classes == ([[3, 0, 3, 0], [1]] if annotations else [None, None])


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
    with annotated BAM, and releases frag_ids/frag_class before the loci are partitioned."""
    sc = Scenario("annotation_parity", genome_length=8000, seed=31, work_dir=tmp_path / "sim")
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

        real_partition = lp_mod.view_and_free

        def _spy_partition(em_data, multi_loci):
            seen_inputs.append((em_data.frag_ids is None, em_data.frag_class is None))
            return real_partition(em_data, multi_loci)

        monkeypatch.setattr(lp_mod, "view_and_free", _spy_partition)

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

    p0 = em_partition(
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
    p1 = em_partition(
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
    p0 = em_partition(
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
    p1 = em_partition(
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
