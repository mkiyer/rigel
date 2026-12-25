"""Regression tests for EM, scoring, fast_exp, cut_shares, and native binding edge cases."""

from __future__ import annotations

import itertools
import math

import numpy as np
import pytest
from _em_harness import dense, em_partition
from rigel._em_impl import (
    ASSIGN_SAMPLE,
    EM_CLASSES,
)
from rigel._em_impl import (
    batch_locus_em_partitioned as _native_batch_em,
)
from rigel._em_impl.testing import estep_class_sums, estep_lane_widths, fast_exp
from test_multimapper_places import Hit, _route

from rigel.annotate import AF_UNRESOLVED
from rigel.calibration.effective_length import UNBOUNDED_REACH
from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator, TranscriptGeometry
from rigel.native import NativeFragmentScorer, StreamingScorer, side_shares
from rigel.pipeline import populate_em_annotations, run_locus_em_partitioned
from rigel.splice import NUM_SPLICE_STRAND_COLS

# =====================================================================
# 1. Zero-posterior FRACTIONAL winners map to EM_WINNER_NONE / AF_UNRESOLVED
# =====================================================================


@pytest.mark.parametrize("mode", ["vbem", "map"])
@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_zero_posterior_units_emit_winner_none_and_af_unresolved(mode, assignment_mode):
    """A unit whose candidates all have zero posterior must emit winner_tid == -1 (EM_WINNER_NONE) and
    winner_post == 0.0 in both FRACTIONAL and SAMPLE modes, and populate_em_annotations must stamp AF_UNRESOLVED."""
    # Unit 0: viable candidate t0; Unit 1: all candidates -inf (zero posterior).
    part = em_partition(
        offsets=np.array([0, 1, 3], dtype=np.int64),
        t_indices=np.array([0, 0, 1], dtype=np.int32),
        log_liks=np.array([0.0, -np.inf, -np.inf], dtype=np.float32),
        coverage_weights=np.array([1.0, 1.0, 1.0], dtype=np.float32),
        count_cols=np.zeros(3, dtype=np.uint8),
        gdna_excluded=np.array([1, 1], dtype=np.uint8),
        gdna_log_liks=np.array([-np.inf, -np.inf], dtype=np.float32),
        intergenic_log_liks=np.array([-np.inf, -np.inf], dtype=np.float32),
    )
    est = AbundanceEstimator(
        2,
        em_config=EMConfig(mode=mode, assignment_mode=assignment_mode, n_threads=1, seed=7),
    )
    total_gdna, locus_rna, locus_gdna, winner_tid, winner_post, n_candidates = (
        est.run_batch_locus_em_partitioned(
            [part],
            [np.array([0, 1], dtype=np.int32)],
            np.array([0.0], dtype=np.float64),
            rna_prior_count=np.array([0.0], dtype=np.float64),
            emit_assignments=True,
        )
    )
    assert float(total_gdna) == 0.0
    assert float(locus_gdna[0]) == 0.0
    assert float(locus_rna[0]) == pytest.approx(1.0)
    assert winner_tid.tolist() == [0, -1]
    assert winner_post[0] == pytest.approx(1.0, abs=1e-6)
    assert winner_post[1] == 0.0
    assert n_candidates.tolist() == [1, 2]

    # Verify populate_em_annotations maps EM_WINNER_NONE (-1) -> AF_UNRESOLVED and best_gid == -1.
    class _StubPart:
        frag_ids = np.array([100, 101], dtype=np.int64)
        frag_class = np.array([0, 0], dtype=np.int8)
        locus_id = 0

    class _StubIndex:
        import pandas as pd

        t_to_g_arr = np.array([10, 11], dtype=np.int32)
        t_df = pd.DataFrame({"is_synthetic": [False, False]})

    recorded = {}

    class _StubAnnotations:
        def add_batch(self, **kwargs):
            recorded.update(kwargs)

    populate_em_annotations(
        [_StubPart()],
        winner_tid,
        winner_post,
        n_candidates,
        _StubAnnotations(),
        _StubIndex(),
    )
    assert recorded["best_tids"].tolist() == [0, -1]
    assert recorded["best_gids"].tolist() == [10, -1]
    assert recorded["tx_flags"][1] == AF_UNRESOLVED


@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_zero_effective_length_all_candidates_emit_winner_none(assignment_mode):
    """When every candidate transcript has zero EM effective length, posteriors are all zero and
    every unit emits EM_WINNER_NONE (-1) with winner_post == 0.0."""
    geom = TranscriptGeometry(
        effective_lengths=np.ones(2, dtype=np.float64),
        effective_lengths_em=np.zeros(2, dtype=np.float64),
    )
    part = em_partition(
        offsets=np.array([0, 2], dtype=np.int64),
        t_indices=np.array([0, 1], dtype=np.int32),
        log_liks=np.array([0.0, 0.0], dtype=np.float32),
        coverage_weights=np.array([1.0, 1.0], dtype=np.float32),
        count_cols=np.zeros(2, dtype=np.uint8),
        gdna_excluded=np.array([1], dtype=np.uint8),
        gdna_log_liks=np.array([-np.inf], dtype=np.float32),
        intergenic_log_liks=np.array([-np.inf], dtype=np.float32),
    )
    est = AbundanceEstimator(
        2,
        em_config=EMConfig(mode="vbem", assignment_mode=assignment_mode, n_threads=1, seed=3),
        geometry=geom,
    )
    _, locus_rna, _, winner_tid, winner_post, n_candidates = est.run_batch_locus_em_partitioned(
        [part],
        [np.array([0, 1], dtype=np.int32)],
        np.array([0.0], dtype=np.float64),
        emit_assignments=True,
    )
    assert float(locus_rna[0]) == 0.0
    assert winner_tid.tolist() == [-1]
    assert winner_post.tolist() == [0.0]
    assert n_candidates.tolist() == [2]


# =====================================================================
# 2. VBEM read_out excludes dead-floor components from normalization
# =====================================================================


def test_vbem_read_out_excludes_dead_floor_terms_from_normalization():
    """Adding many dead transcripts sitting at VBEM_SQUAREM_PRIOR_FLOOR must not perturb live component
    readout or counts."""
    n_units = 20
    results = []
    for n_t in (1, 50):
        part = em_partition(
            offsets=np.arange(n_units + 1, dtype=np.int64),
            t_indices=np.zeros(n_units, dtype=np.int32),
            log_liks=np.zeros(n_units, dtype=np.float32),
            coverage_weights=np.ones(n_units, dtype=np.float32),
            count_cols=np.zeros(n_units, dtype=np.uint8),
            gdna_excluded=np.zeros(n_units, dtype=np.uint8),
            gdna_log_liks=np.full(n_units, -0.5, dtype=np.float32),
            intergenic_log_liks=np.full(n_units, -np.inf, dtype=np.float32),
        )
        est = AbundanceEstimator(
            n_t,
            em_config=EMConfig(mode="vbem", assignment_mode="fractional", n_threads=1, seed=5),
        )
        gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
            [part],
            [np.arange(n_t, dtype=np.int32)],
            np.array([5.0], dtype=np.float64),
            rna_prior_count=np.array([15.0], dtype=np.float64),
        )
        counts = est.em_counts.sum(axis=1)
        assert np.all(counts[1:] == 0.0)
        results.append((float(counts[0]), float(gdna), float(locus_rna[0]), float(locus_gdna[0])))
    assert results[0] == results[1]


# =====================================================================
# 3. Multimapper -inf RNA terms must not pollute mm.spans / merge places
# =====================================================================


@pytest.mark.parametrize("order", list(itertools.permutations(range(3))))
def test_multimapper_neginf_rna_term_does_not_bridge_disjoint_places(order):
    """An impossible RNA hit (ll == -inf via mismatch_log_penalty=-inf) whose coordinates overlap two
    otherwise disjoint places must NOT enter mm.spans and chain them into a single pruning place."""
    # Hit 0: [1000, 1250), nm=0 -> finite, strong
    # Hit 1: [1200, 1450), nm=1 -> ll == -inf under mismatch_log_penalty=-inf; overlaps both Hit 0 and Hit 2
    # Hit 2: [1400, 1650), nm=0, log_weight=-15.0 -> disjoint from Hit 0 (1400 >= 1250), past pruning delta
    hits = [
        Hit((0,), start=1000, footprint=250, nm=0, log_weight=0.0),
        Hit((0,), start=1200, footprint=250, nm=1, log_weight=0.0),
        Hit((1,), start=1400, footprint=250, nm=0, log_weight=-15.0),
    ]
    em = _route([[hits[i] for i in order]], mismatch_log_penalty=-math.inf)
    assert sorted(em.t_indices.tolist()) == [0, 1], (
        "Impossible -inf RNA hit bridged two disjoint places and caused t1 to be pruned"
    )
    by_t = dict(zip(em.t_indices.tolist(), dense(em.log_liks).tolist()))
    assert by_t[1] - by_t[0] == pytest.approx(-15.0, abs=1e-4)


def test_multimapper_zero_capture_weight_rna_term_does_not_bridge_disjoint_places():
    """An RNA hit with log_weight == -inf must also be excluded from mm.spans so it cannot merge disjoint places."""
    hits = [
        Hit((0,), start=1000, footprint=250, log_weight=0.0),
        Hit((0,), start=1200, footprint=250, log_weight=-math.inf),
        Hit((1,), start=1400, footprint=250, log_weight=-15.0),
    ]
    em = _route([hits])
    assert sorted(em.t_indices.tolist()) == [0, 1]


def test_multimapper_finite_bridge_hit_still_merges_places_and_prunes():
    """Positive control: when the bridging hit is finite (finite mismatch penalty), all three hits form one
    place and the -15 nat candidate is pruned."""
    hits = [
        Hit((0,), start=1000, footprint=250, nm=0, log_weight=0.0),
        Hit((0,), start=1200, footprint=250, nm=1, log_weight=0.0),
        Hit((1,), start=1400, footprint=250, nm=0, log_weight=-15.0),
    ]
    em = _route([hits], mismatch_log_penalty=-2.0)
    assert em.t_indices.tolist() == [0]


# =====================================================================
# 4. Zero intergenic_rate skips creating dead intergenic component
# =====================================================================


@pytest.mark.parametrize("mode", ["vbem", "map"])
def test_zero_intergenic_rate_omits_dead_intergenic_component(mode):
    """With intergenic_rate == 0.0, even when units carry finite intergenic_log_liks, no intergenic
    component is created: n_components == n_t + 1 and n_candidates excludes the dead intergenic slot."""
    n_units = 5
    part_with_ig = em_partition(
        offsets=np.arange(n_units + 1, dtype=np.int64),
        t_indices=np.zeros(n_units, dtype=np.int32),
        log_liks=np.zeros(n_units, dtype=np.float32),
        coverage_weights=np.ones(n_units, dtype=np.float32),
        count_cols=np.zeros(n_units, dtype=np.uint8),
        gdna_excluded=np.ones(n_units, dtype=np.uint8),
        gdna_log_liks=np.full(n_units, -np.inf, dtype=np.float32),
        intergenic_log_liks=np.zeros(n_units, dtype=np.float32),
    )
    part_no_ig = em_partition(
        offsets=part_with_ig.offsets,
        t_indices=part_with_ig.t_indices,
        log_liks=part_with_ig.log_liks,
        coverage_weights=part_with_ig.coverage_weights,
        count_cols=part_with_ig.count_cols,
        gdna_excluded=part_with_ig.gdna_excluded,
        gdna_log_liks=part_with_ig.gdna_log_liks,
        intergenic_log_liks=np.full(n_units, -np.inf, dtype=np.float32),
    )

    est_zero = AbundanceEstimator(
        2,
        em_config=EMConfig(mode=mode, assignment_mode="fractional", n_threads=1, seed=1),
    )
    out_zero = est_zero.run_batch_locus_em_partitioned(
        [part_with_ig],
        [np.array([0, 1], dtype=np.int32)],
        np.array([0.0], dtype=np.float64),
        intergenic_rate=0.0,
        emit_locus_stats=True,
        emit_assignments=True,
        emit_class_mass=True,
    )
    _, _, _, winner_tid, _, n_cand_zero, class_mass_zero = out_zero
    assert est_zero.locus_stats[0]["n_components"] == 3  # n_t (2) + gdna (1), NO intergenic
    assert n_cand_zero.tolist() == [1] * n_units  # only t0, NOT t0 + dead intergenic
    assert winner_tid.tolist() == [0] * n_units
    ig_col = EM_CLASSES.index("intergenic")
    assert np.all(class_mass_zero[:, ig_col] == 0.0)
    assert est_zero.gdna_intergenic_em_count == 0.0

    # Bit-identical to a partition with intergenic_log_liks == -inf.
    est_ref = AbundanceEstimator(
        2,
        em_config=EMConfig(mode=mode, assignment_mode="fractional", n_threads=1, seed=1),
    )
    out_ref = est_ref.run_batch_locus_em_partitioned(
        [part_no_ig],
        [np.array([0, 1], dtype=np.int32)],
        np.array([0.0], dtype=np.float64),
        intergenic_rate=0.0,
        emit_locus_stats=True,
        emit_assignments=True,
        emit_class_mass=True,
    )
    assert est_ref.locus_stats[0]["n_components"] == 3
    np.testing.assert_array_equal(est_zero.em_counts, est_ref.em_counts)
    np.testing.assert_array_equal(n_cand_zero, out_ref[5])

    # Positive control: with intergenic_rate > 0, intergenic IS created and counted.
    est_live = AbundanceEstimator(
        2,
        em_config=EMConfig(mode=mode, assignment_mode="fractional", n_threads=1, seed=1),
    )
    out_live = est_live.run_batch_locus_em_partitioned(
        [part_with_ig],
        [np.array([0, 1], dtype=np.int32)],
        np.array([0.0], dtype=np.float64),
        intergenic_rate=10.0,
        emit_locus_stats=True,
        emit_assignments=True,
    )
    assert est_live.locus_stats[0]["n_components"] == 4  # n_t (2) + gdna (1) + intergenic (1)
    assert out_live[5].tolist() == [2] * n_units


@pytest.mark.parametrize("bad_rate", [-1.0, float("nan"), float("inf")])
def test_native_batch_em_refuses_invalid_intergenic_rate(bad_rate):
    """Direct C++ binding rejects negative, NaN, or +inf intergenic_rate."""
    part = em_partition(
        offsets=np.array([0, 1], dtype=np.int64),
        t_indices=np.array([0], dtype=np.int32),
        log_liks=np.array([0.0], dtype=np.float32),
        coverage_weights=np.array([1.0], dtype=np.float32),
        count_cols=np.zeros(1, dtype=np.uint8),
        gdna_excluded=np.ones(1, dtype=np.uint8),
        gdna_log_liks=np.array([-np.inf], dtype=np.float32),
        intergenic_log_liks=np.array([-np.inf], dtype=np.float32),
    )
    with pytest.raises(ValueError, match="intergenic_rate"):
        _native_batch_em(
            [part],
            [np.array([0], dtype=np.int32)],
            np.zeros(1, dtype=np.float64),
            np.zeros(1, dtype=np.float64),
            np.ones(1, dtype=np.float64),
            np.zeros((1, NUM_SPLICE_STRAND_COLS), dtype=np.float64),
            np.ones(1, dtype=np.float64),
            np.zeros(0, dtype=np.float64),
            np.zeros((1, NUM_SPLICE_STRAND_COLS), dtype=np.float64),
            np.zeros(1, dtype=np.float64),
            np.zeros(1, dtype=np.float64),
            10,
            1e-6,
            True,
            ASSIGN_SAMPLE,
            0,
            1,
            False,
            False,
            bad_rate,
            np.zeros(0, dtype=np.uint8),
        )


# =====================================================================
# 5. Missing std::isfinite / UB guards (fast_exp, cut_shares, E-step, LogSumExp)
# =====================================================================


def test_fast_exp_handles_nan_pos_inf_neg_inf_and_overflow_without_ub():
    """Both vector lanes and scalar tail must return NaN for NaN, +inf for > EXP_MAX / +inf,
    0.0 for < EXP_CUTOFF / -inf, and accurate values for positive inputs <= 709."""
    # Length 9 exercises 4 NEON pairs + 1 scalar tail; single-element tests exercise pure scalar.
    vals = np.array(
        [np.nan, np.inf, -np.inf, 710.0, 1e10, -709.0, 709.0, 1.5, np.nan],
        dtype=np.float64,
    )
    out = fast_exp(vals)
    assert np.isnan(out[0])
    assert out[1] == np.inf
    assert out[2] == 0.0
    assert out[3] == np.inf
    assert out[4] == np.inf
    assert out[5] == 0.0
    assert out[6] == pytest.approx(math.exp(709.0), rel=1e-13)
    assert out[7] == pytest.approx(math.exp(1.5), rel=1e-14)
    assert np.isnan(out[8])

    # Pure scalar tail checks
    assert np.isnan(fast_exp(np.array([np.nan]))[0])
    assert fast_exp(np.array([np.inf]))[0] == np.inf
    assert fast_exp(np.array([1e30]))[0] == np.inf
    assert fast_exp(np.array([-np.inf]))[0] == 0.0


def test_fast_exp_vector_and_scalar_agree_bit_identically_at_half_integer_ties():
    """Half-integer values of x * log2(e) test ties-to-even alignment between NEON vrndnq_f64
    and scalar nearbyint / rounding bias."""
    log2e = 1.0 / math.log(2.0)
    for k in range(20):
        x = -(k + 0.5) / log2e
        arr = np.array([x, x, x], dtype=np.float64)
        out = fast_exp(arr)
        bits = out.view(np.uint64)
        assert bits[0] == bits[1] == bits[2], f"NEON vs scalar mismatch at tie k={k}, x={x}"


def test_cut_shares_handles_inf_huge_and_negative_values_and_rejects_nan():
    """side_shares clamps double indices before int64 conversion so ±inf / huge doubles avoid UB,
    +inf reaches match UNBOUNDED_REACH, -inf yields 0.0, and NaN raises ValueError."""
    pmf = np.zeros(201, dtype=np.float64)
    pmf[50:151] = 1.0 / 101.0
    w = np.arange(pmf.size, dtype=np.float64)
    live = np.where(w >= 2.0, pmf, 0.0)
    cum0 = np.concatenate([[0.0], np.cumsum(live)])
    cum1 = np.concatenate([[0.0], np.cumsum(live * w)])
    cumr = np.concatenate([[0.0], np.cumsum(live / np.maximum(w, 1.0))])

    a = np.array([40.0, 100.0], dtype=np.float64)
    ref = side_shares(
        cum0,
        cum1,
        cumr,
        a,
        np.full(2, UNBOUNDED_REACH),
        np.full(2, UNBOUNDED_REACH),
    )
    inf_out = side_shares(
        cum0,
        cum1,
        cumr,
        a,
        np.array([np.inf, 1e30]),
        np.array([np.inf, 1e30]),
    )
    np.testing.assert_allclose(inf_out, ref, rtol=1e-14, atol=0.0)

    neg_out = side_shares(
        cum0,
        cum1,
        cumr,
        np.array([-np.inf, 10.0, -np.inf, 40.0, -10.0]),
        np.array([-np.inf, -1e30, 100.0, -np.inf, 100.0]),
        np.array([-np.inf, 100.0, 10.0, np.inf, 10.0]),
    )
    np.testing.assert_array_equal(neg_out, np.zeros(5, dtype=np.float64))

    # a = +inf with finite near = 100, far = 100 clamps a to near (100) and stays finite
    a_inf_out = side_shares(
        cum0,
        cum1,
        cumr,
        np.array([np.inf]),
        np.array([100.0]),
        np.array([100.0]),
    )
    a_clamped_ref = side_shares(
        cum0,
        cum1,
        cumr,
        np.array([100.0]),
        np.array([100.0]),
        np.array([100.0]),
    )
    assert np.all(np.isfinite(a_inf_out))
    np.testing.assert_allclose(a_inf_out, a_clamped_ref, rtol=1e-14, atol=0.0)

    for bad_args in (
        (np.array([np.nan]), np.array([100.0]), np.array([100.0])),
        (np.array([10.0]), np.array([np.nan]), np.array([100.0])),
        (np.array([10.0]), np.array([100.0]), np.array([np.nan])),
    ):
        with pytest.raises(ValueError, match="NaN"):
            side_shares(cum0, cum1, cumr, *bad_args)


def test_estep_and_assign_guard_nonfinite_max_values():
    """Rows whose log-likelihood + log-weight produces +inf or NaN must be skipped safely in
    estep_class_sums and unit_posterior without leaking NaN into totals."""
    ll = np.array(
        [
            [np.inf, 0.0],
            [np.nan, 0.0],
            [-np.inf, -np.inf],
            [0.0, 0.0],
        ],
        dtype=np.float32,
    )
    for width in estep_lane_widths():
        sums = estep_class_sums(
            ll,
            np.array([0, 1], dtype=np.int32),
            np.ones(4, dtype=np.float64),
            np.zeros(2, dtype=np.float64),
            width,
        )
        assert np.all(np.isfinite(sums))
        np.testing.assert_allclose(sums, [0.5, 0.5], rtol=1e-12)

    # Also test end-to-end EM with +inf / NaN candidate rows alongside a valid row.
    part = em_partition(
        offsets=np.array([0, 2, 4, 6], dtype=np.int64),
        t_indices=np.array([0, 1, 0, 1, 0, 1], dtype=np.int32),
        log_liks=np.array([np.inf, 0.0, np.nan, 0.0, 0.0, -1.0], dtype=np.float32),
        coverage_weights=np.ones(6, dtype=np.float32),
        count_cols=np.zeros(6, dtype=np.uint8),
        gdna_excluded=np.ones(3, dtype=np.uint8),
        gdna_log_liks=np.full(3, -np.inf, dtype=np.float32),
        intergenic_log_liks=np.full(3, -np.inf, dtype=np.float32),
    )
    est = AbundanceEstimator(
        2,
        em_config=EMConfig(mode="vbem", assignment_mode="fractional", n_threads=1, seed=1),
    )
    _, locus_rna, _, winner_tid, winner_post, _ = est.run_batch_locus_em_partitioned(
        [part],
        [np.array([0, 1], dtype=np.int32)],
        np.array([0.0], dtype=np.float64),
        emit_assignments=True,
    )
    assert np.all(np.isfinite(est.em_counts))
    assert float(locus_rna[0]) == pytest.approx(1.0)
    assert winner_tid.tolist()[:2] == [-1, -1]
    assert winner_post.tolist()[:2] == [0.0, 0.0]


def test_multimapper_multiple_neginf_intergenic_hits_never_produce_nan():
    """Multiple -inf intergenic hits before a finite intergenic hit must never compute (-inf) - (-inf) = NaN."""
    hits = [
        Hit((0,), start=1000, nm=0),
        Hit((), start=5000, nm=1),
        Hit((), start=9000, nm=2),
        Hit((), start=13000, nm=0),
    ]
    em = _route([hits], mismatch_log_penalty=-math.inf)
    assert math.isfinite(float(em.intergenic_log_liks[0]))


# =====================================================================
# 6. API & RNG hardening (_gdna_em_total, SplitMix64::stream, scorer checks)
# =====================================================================


def test_estimator_accumulates_gdna_em_count_directly_and_pipeline_does_not_double_count():
    """Direct run_batch_locus_em_partitioned calls update estimator.gdna_em_count, and
    pipeline.run_locus_em_partitioned does not double-count it."""
    import pandas as pd

    n_units = 20
    part = em_partition(
        offsets=np.arange(n_units + 1, dtype=np.int64),
        t_indices=np.zeros(n_units, dtype=np.int32),
        log_liks=np.full(n_units, -2.0, dtype=np.float32),
        coverage_weights=np.ones(n_units, dtype=np.float32),
        count_cols=np.zeros(n_units, dtype=np.uint8),
        gdna_excluded=np.zeros(n_units, dtype=np.uint8),
        gdna_log_liks=np.zeros(n_units, dtype=np.float32),
        intergenic_log_liks=np.full(n_units, -np.inf, dtype=np.float32),
    )
    est = AbundanceEstimator(1, em_config=EMConfig(mode="vbem", n_threads=1, seed=42))
    g1, _, _ = est.run_batch_locus_em_partitioned(
        [part],
        [np.array([0], dtype=np.int32)],
        np.array([10.0], dtype=np.float64),
    )
    assert g1 > 0.0
    assert est.gdna_em_count == pytest.approx(float(g1), rel=1e-15, abs=0.0)

    # A second call accumulates into gdna_em_count, matching gdna_intergenic_em_count.
    g2, _, _ = est.run_batch_locus_em_partitioned(
        [part],
        [np.array([0], dtype=np.int32)],
        np.array([10.0], dtype=np.float64),
    )
    assert est.gdna_em_count == pytest.approx(float(g1 + g2), rel=1e-15, abs=0.0)

    # Pipeline wrapper must NOT double-count.
    class _StubLocus:
        multi_locus_id = 0
        transcript_indices = np.array([0], dtype=np.int32)
        unit_indices = np.arange(n_units, dtype=np.int32)
        span_bp = 1000

    class _StubIndex:
        t_to_g_arr = np.array([0], dtype=np.int32)
        g_df = pd.DataFrame({"is_synthetic": [False]})

    est_pipe = AbundanceEstimator(1, em_config=EMConfig(mode="vbem", n_threads=1, seed=42))
    run_locus_em_partitioned(
        est_pipe,
        {0: part},
        [_StubLocus()],
        _StubIndex(),
        gdna_count=np.array([10.0], dtype=np.float64),
        fragment_count=np.array([20.0], dtype=np.float64),
        gdna_eff_len=np.array([1.0], dtype=np.float64),
    )
    assert est_pipe.gdna_em_count == pytest.approx(
        est_pipe.locus_results[0]["count_gdna"], rel=1e-15, abs=0.0
    )


def test_splitmix64_stream_at_seed_zero_produces_independent_locus_streams():
    """With rng_seed == 0, adjacent loci must not receive shifted identical PRNG streams."""
    n_units = 40

    def _equal_pair_part(t0, t1):
        return em_partition(
            offsets=np.arange(0, 2 * n_units + 1, 2, dtype=np.int64),
            t_indices=np.tile(np.array([t0, t1], dtype=np.int32), n_units),
            log_liks=np.zeros(2 * n_units, dtype=np.float32),
            coverage_weights=np.ones(2 * n_units, dtype=np.float32),
            count_cols=np.zeros(2 * n_units, dtype=np.uint8),
            gdna_excluded=np.ones(n_units, dtype=np.uint8),
            gdna_log_liks=np.full(n_units, -np.inf, dtype=np.float32),
            intergenic_log_liks=np.full(n_units, -np.inf, dtype=np.float32),
        )

    out = _native_batch_em(
        [_equal_pair_part(0, 1), _equal_pair_part(2, 3)],
        [np.array([0, 1], dtype=np.int32), np.array([2, 3], dtype=np.int32)],
        np.zeros(2, dtype=np.float64),
        np.zeros(2, dtype=np.float64),
        np.ones(2, dtype=np.float64),
        np.zeros((4, NUM_SPLICE_STRAND_COLS), dtype=np.float64),
        np.ones(4, dtype=np.float64),
        np.zeros(0, dtype=np.float64),
        np.zeros((4, NUM_SPLICE_STRAND_COLS), dtype=np.float64),
        np.zeros(4, dtype=np.float64),
        np.zeros(4, dtype=np.float64),
        50,
        1e-9,
        True,
        ASSIGN_SAMPLE,
        0,  # rng_seed == 0
        1,
        False,
        True,
        0.0,
        np.zeros(0, dtype=np.uint8),
    )
    winner_tid = np.asarray(out[4])
    locus0 = winner_tid[:n_units]  # values in {0, 1}
    locus1 = winner_tid[n_units:] - 2  # values in {0, 1}
    # Previously, SplitMix64(0 ^ (1 * GAMMA)) produced the exact 1-step shift of locus 0's stream,
    # making locus1[:-1] identical (or nearly identical) to locus0[1:].
    assert not np.array_equal(locus0[1:], locus1[:-1])
    assert not np.array_equal(locus0, locus1)


def _valid_scorer_kwargs(n_t: int = 2) -> dict:
    one = np.ones(n_t, dtype=np.int32)
    return {
        "log_p_sense": 0.0,
        "log_p_antisense": 0.0,
        "r1_antisense": False,
        "overhang_log_penalty": 0.0,
        "mismatch_log_penalty": 0.0,
        "clip_log_penalty": 0.0,
        "fl_log_prob": None,
        "gdna_fl_log_prob": None,
        "t_strand_arr": np.ones(n_t, dtype=np.int8),
        "t_length_arr": 100 * one,
        "exon_offsets": np.arange(n_t + 1, dtype=np.int32),
        "exon_starts": np.zeros(n_t, dtype=np.int32),
        "exon_ends": 100 * one,
        "exon_cumsum": np.zeros(n_t, dtype=np.int32),
        "t_is_synthetic_arr": np.zeros(n_t, dtype=np.uint8),
        "t_ref_arr": np.zeros(n_t, dtype=np.int32),
        "pruning_max_ll_delta": 10.0,
    }


@pytest.mark.parametrize(
    "override, match",
    [
        ({"t_length_arr": np.ones(1, dtype=np.int32)}, "per-transcript arrays"),
        ({"t_is_synthetic_arr": np.zeros(3, dtype=np.uint8)}, "per-transcript arrays"),
        ({"t_ref_arr": np.zeros(1, dtype=np.int32)}, "per-transcript arrays"),
        ({"exon_offsets": np.array([0, 1], dtype=np.int32)}, "n_transcripts \\+ 1"),
        ({"exon_offsets": np.array([1, 1, 2], dtype=np.int32)}, "start at 0"),
        ({"exon_offsets": np.array([0, 2, 1], dtype=np.int32)}, "non-decreasing"),
        ({"exon_starts": np.zeros(1, dtype=np.int32)}, "exon_offsets\\[-1\\]"),
        ({"exon_ends": np.zeros(3, dtype=np.int32)}, "exon_offsets\\[-1\\]"),
        ({"exon_cumsum": np.zeros(1, dtype=np.int32)}, "exon_offsets\\[-1\\]"),
        ({"pruning_max_ll_delta": -1.0}, "non-negative"),
        ({"pruning_max_ll_delta": float("nan")}, "non-negative"),
    ],
)
def test_native_fragment_scorer_rejects_malformed_inputs(override, match):
    kw = _valid_scorer_kwargs(2)
    kw.update(override)
    with pytest.raises(ValueError, match=match):
        NativeFragmentScorer(**kw)


def _valid_chunk() -> dict:
    return {
        "t_offsets": np.array([0, 1], dtype=np.int32),
        "t_indices": np.array([0], dtype=np.int32),
        "frag_lengths": np.array([200], dtype=np.int32),
        "exon_bp": np.array([100], dtype=np.uint16),
        "junction_mismatches": np.array([0], dtype=np.uint16),
        "splice_type": np.array([0], dtype=np.uint8),
        "align_strand": np.array([1], dtype=np.uint8),
        "fragment_classes": np.array([0], dtype=np.uint8),
        "frag_id": np.array([1], dtype=np.int64),
        "read_length": np.array([100], dtype=np.uint16),
        "genomic_footprint": np.array([200], dtype=np.int32),
        "genomic_start": np.array([10], dtype=np.int32),
        "nm": np.array([0], dtype=np.uint16),
        "clip": np.array([0], dtype=np.uint16),
    }


@pytest.mark.parametrize(
    "mutator, match",
    [
        (lambda d: d.pop("nm"), "missing array nm"),
        (lambda d: d.update(frag_id=np.array([1, 2], dtype=np.int64)), "per-row chunk arrays"),
        (
            lambda d: d.update(log_weight=np.array([0.0, 0.0], dtype=np.float32)),
            "log_weight length",
        ),
        (lambda d: d.update(t_offsets=np.array([0], dtype=np.int32)), "n_rows \\+ 1"),
        (lambda d: d.update(t_offsets=np.array([1, 1], dtype=np.int32)), "start at 0"),
        (
            lambda d: d.update(
                t_offsets=np.array([0, 2, 1], dtype=np.int32),
                splice_type=np.zeros(2, dtype=np.uint8),
                align_strand=np.ones(2, dtype=np.uint8),
                fragment_classes=np.zeros(2, dtype=np.uint8),
                frag_id=np.arange(2, dtype=np.int64),
                read_length=np.full(2, 100, dtype=np.uint16),
                genomic_footprint=np.full(2, 200, dtype=np.int32),
                genomic_start=np.full(2, 10, dtype=np.int32),
                nm=np.zeros(2, dtype=np.uint16),
                clip=np.zeros(2, dtype=np.uint16),
            ),
            "non-decreasing",
        ),
        (lambda d: d.update(t_indices=np.array([0, 1], dtype=np.int32)), "t_offsets\\[-1\\]"),
        (lambda d: d.update(exon_bp=np.array([], dtype=np.uint16)), "t_offsets\\[-1\\]"),
        (
            lambda d: d.update(junction_mismatches=np.array([], dtype=np.uint16)),
            "t_offsets\\[-1\\]",
        ),
        (lambda d: d.pop("junction_mismatches"), "missing array junction_mismatches"),
        (lambda d: d.update(t_indices=np.array([-1], dtype=np.int32)), "transcript index"),
        (lambda d: d.update(t_indices=np.array([2], dtype=np.int32)), "transcript index"),
        (lambda d: d.update(splice_type=np.array([3], dtype=np.uint8)), "splice_type"),
    ],
)
def test_streaming_scorer_rejects_malformed_chunks(mutator, match):
    scorer = NativeFragmentScorer(**_valid_scorer_kwargs(2))
    stream = StreamingScorer(scorer, np.zeros((2, NUM_SPLICE_STRAND_COLS), dtype=np.float64))
    chunk = _valid_chunk()
    mutator(chunk)
    with pytest.raises(ValueError, match=match):
        stream.score_chunk(chunk)
