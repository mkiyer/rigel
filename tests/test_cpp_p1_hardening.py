"""Regression tests for the 16 native C++ P1 hardening fixes."""

from __future__ import annotations

import numpy as np
import pytest

from _em_harness import em_partition
from rigel._bam_impl.testing import Accumulator as NativeAccumulator
from rigel._em_impl import EM_CLASSES, testing as em_testing
from rigel._scoring_impl import NativeFragmentScorer, StreamingScorer
from rigel._solve_impl import (
    CapturePlaces,
    PlaceEvidence,
    departure_evidence,
    mixed_log_likelihood,
    solve_blocks,
    split_log_likelihood,
    testing as solve_testing,
)
from rigel.buffer import FRAG_UNAMBIG
from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator
from rigel.frag_length_model import FragmentLengthModel
from rigel.splice import SpliceType
from rigel.types import Strand

LAM = np.linspace(-12.0, 12.0, 121)


def _blank_cube_rows():
    return (
        np.zeros(0, dtype=np.int64),
        np.zeros((0, LAM.size), dtype=np.float64),
        np.zeros(0, dtype=bool),
        np.zeros((0, LAM.size), dtype=np.float64),
        np.zeros(0, dtype=bool),
        LAM.copy(),
        np.zeros(0, dtype=np.float64),
        np.zeros(0, dtype=np.float64),
        np.zeros(0, dtype=np.float64),
    )


def _simple_places(fl_pmf: np.ndarray | None = None) -> CapturePlaces:
    if fl_pmf is None:
        fl_pmf = np.zeros(51, dtype=np.float64)
        fl_pmf[40] = 1.0
    return CapturePlaces(
        ref_id=np.array([0, 0], dtype=np.int32),
        start=np.array([0, 100], dtype=np.int64),
        end=np.array([100, 200], dtype=np.int64),
        target=np.array([True, False], dtype=bool),
        fl_pmf=fl_pmf,
        n_threads=1,
    )


# ---- P1-1: Accumulator::sj_edge_id STRAND_AMBIGUOUS contract (#80) ----


def test_p1_1_sj_edge_ids_rejects_ambiguous_strand():
    acc = NativeAccumulator(
        region_bounds=np.array([0, 100, 200, 300], dtype=np.int64),
        region_types=np.array([2, 1, 2], dtype=np.uint8),
        max_length=1000,
        ref=0,
    )
    # Annotated SJ from bound 1 (100) to bound 2 (200) on POS strand
    acc.set_sj(
        np.array([0, 0, 1, 1, 1], dtype=np.int32),
        np.array([2], dtype=np.int32),
        np.array([int(Strand.POS)], dtype=np.int8),
    )
    starts = np.array([100, 100, 100, 100], dtype=np.int64)
    ends = np.array([200, 200, 200, 200], dtype=np.int64)
    strands = np.array(
        [int(Strand.POS), int(Strand.NEG), int(Strand.NONE), int(Strand.AMBIGUOUS)],
        dtype=np.int32,
    )
    got = np.asarray(acc.sj_edge_ids(starts=starts, ends=ends, sj_strand=strands), dtype=np.int64)
    assert got.tolist() == [0, -1, 0, -1]


# ---- P1-2: Strands::evidence tiny E[G] expm1 overflow ----


def test_p1_2_strands_evidence_extreme_low_mean_stays_finite():
    places = _simple_places()
    # 2 regions + 1 boundary = 3 objects
    k = np.array([0.0, 0.0, 0.0], dtype=np.float64)
    mean = np.array([1e-320, 1.0, 1e-320], dtype=np.float64)
    err = np.zeros(3, dtype=np.float64)
    weight = np.ones(3, dtype=np.float64)
    ev = PlaceEvidence(places, k, mean, err, weight, scatter=0.1, elsewhere=0.01)
    theta = np.array([1.0, 0.5, 0.5, 0.5, 0.5, 10.0], dtype=np.float64)
    total = np.array([100.0, 0.0, 100.0], dtype=np.float64)
    other = np.array([0.0, 0.0, 0.0], dtype=np.float64)
    kappa = np.array([0.01, -1.0, 0.01], dtype=np.float64)
    log_odds, by_strands, gdna, error = ev.own_evidence(theta, total, other, kappa, 0.0, 0.0)
    assert np.all(np.isfinite(log_odds))
    assert np.all(np.isfinite(by_strands))
    assert np.all(np.isfinite(gdna))
    assert np.all(np.isfinite(error))
    # Must feed cleanly into a subsequent PlaceEvidence constructor without throwing
    PlaceEvidence(places, gdna, mean, error, weight, scatter=0.1, elsewhere=0.01)


# ---- P1-3: PlaceEvidence huge error (known == 0) & zero extra (0/0 NaN) ----


def test_p1_3_place_evidence_huge_error_and_zero_extra_finite():
    places = _simple_places()
    k = np.array([10.0, 2.0, 5.0], dtype=np.float64)
    mean = np.array([1.0, 1.0, 1.0], dtype=np.float64)
    err = np.array([1e200, 0.0, 1e200], dtype=np.float64)
    weight = np.ones(3, dtype=np.float64)
    ev = PlaceEvidence(places, k, mean, err, weight, scatter=0.0, elsewhere=0.01)
    # theta[1] = V = 0.0 with scatter = 0.0 gives extra == 0.0 on objects with known > 0
    theta = np.array([1.0, 0.0, 0.5, 0.5, 0.5, 10.0], dtype=np.float64)
    val, grad = ev.loglik(theta, in_full=0.0)
    assert np.isfinite(val)
    assert np.all(np.isfinite(grad))
    chance, shape, rate = ev.posterior(theta)
    assert np.all(np.isfinite(chance))
    assert np.all(np.isfinite(shape))
    assert np.all(np.isfinite(rate))
    total = np.array([10.0, 2.0, 5.0], dtype=np.float64)
    other = np.array([1.0, 1.0, 1.0], dtype=np.float64)
    kappa = np.array([0.05, -1.0, 0.05], dtype=np.float64)
    s_chance, s_shape, s_rate = ev.posterior_by_strands(theta, total, other, kappa, 0.0, 0.0)
    assert np.all(np.isfinite(s_chance))
    assert np.all(np.isfinite(s_shape))
    assert np.all(np.isfinite(s_rate))


# ---- P1-4: mixed_log_likelihood depth validation, all--inf, no hang ----


def test_p1_4_mixed_log_likelihood_guards():
    nodes, weights = np.polynomial.legendre.leggauss(16)
    nodes = 0.5 * (nodes + 1.0)
    weights = 0.5 * weights
    read = np.array([-1.0, -2.0], dtype=np.float64)
    alike = np.array([-3.0, -4.0], dtype=np.float64)
    other = np.array([-2.0, -2.0], dtype=np.float64)

    for bad_depth in (0.0, -1.0, np.nan, np.inf):
        with pytest.raises(ValueError):
            mixed_log_likelihood(read, alike, other, nodes, weights, bad_depth)

    # All -inf for a gene must not produce NaN
    neg = np.array([-np.inf], dtype=np.float64)
    whole, right = mixed_log_likelihood(neg, neg, neg, nodes, weights, 30.0)
    assert not np.isnan(whole)
    assert np.isfinite(right)


# ---- P1-5: split_log_likelihood low == high == +/-inf & low > high ----


def test_p1_5_split_log_likelihood_inf_and_order_guards():
    first = np.array([5.0], dtype=np.float64)
    second = np.array([5.0], dtype=np.float64)
    ratio = np.array([0.0], dtype=np.float64)
    of = np.array([0], dtype=np.int64)
    weight = np.array([1.0], dtype=np.float64)

    for val in (np.inf, -np.inf):
        got = split_log_likelihood(
            first,
            second,
            np.array([val], dtype=np.float64),
            np.array([val], dtype=np.float64),
            ratio,
            size=10.0,
            of=of,
            n_sets=1,
            weight=weight,
        )
        assert np.all(np.isfinite(got))

    with pytest.raises(ValueError):
        split_log_likelihood(
            first,
            second,
            np.array([2.0], dtype=np.float64),
            np.array([1.0], dtype=np.float64),
            ratio,
            size=10.0,
            of=of,
            n_sets=1,
            weight=weight,
        )


# ---- P1-6 & P1-7: departure_evidence empty lam & IntronLaw::mixed underflow ----


def test_p1_6_departure_evidence_rejects_short_lam():
    sense = np.array([5.0], dtype=np.float64)
    anti = np.array([1.0], dtype=np.float64)
    exp = np.array([1.0], dtype=np.float64)
    out = np.zeros(1, dtype=np.float64)
    for bad_lam in (np.zeros(0, dtype=np.float64), np.array([0.0], dtype=np.float64)):
        with pytest.raises(ValueError):
            departure_evidence(sense, anti, exp, -2.0, 1.0, 0.99, bad_lam, out, 1, 0.0)


def test_p1_7_departure_evidence_extreme_low_log_rate_not_nan():
    sense = np.array([10.0], dtype=np.float64)
    anti = np.array([0.0], dtype=np.float64)
    exp = np.array([1.0], dtype=np.float64)
    out = np.zeros(1, dtype=np.float64)
    departure_evidence(sense, anti, exp, -1000.0, 1.0, 0.99, LAM, out, 1, 0.0)
    assert np.all(np.isfinite(out))


# ---- P1-8 & P1-9: steep split segment in gk7 & hard-support -inf in halve_cells ----


def test_p1_8_steep_delivered_row_split_stays_finite_and_accurate():
    # Steep delivered RNA level row (slope > STEEP_SLOPE) evaluated across a wide grid
    u = np.linspace(-20.0, 20.0, LAM.size)
    pos = np.where(u < 0.0, 200.0 * u, -200.0 * u)
    neg = np.where(u < 1.0, 150.0 * (u - 1.0), -150.0 * (u - 1.0))
    out = np.zeros((1, 5), dtype=np.float64)
    solve_testing.psi_solve(
        np.array([25.0]),
        np.array([25.0]),
        np.array([True]),
        np.array([True]),
        0.95,
        LAM,
        None,
        None,
        np.array([0], dtype=np.int64),
        pos[None, :],
        np.array([True]),
        neg[None, :],
        np.array([True]),
        u,
        np.array([50.0]),
        np.array([100.0]),
        np.array([0.5]),
        24,
        out,
        spread=0.0,
    )
    assert np.all(np.isfinite(out))
    assert 0.0 <= out[0, 0] <= 1.0


def test_p1_9_halve_cells_next_to_hard_support_neg_inf_finite():
    log_rho = np.linspace(-10.0, 2.0, 13)
    log_p = np.array(
        [
            -np.inf,
            -np.inf,
            -np.inf,
            -4.0,
            -1.0,
            0.0,
            -1.0,
            -4.0,
            -np.inf,
            -np.inf,
            -np.inf,
            -np.inf,
            -np.inf,
        ],
        dtype=np.float64,
    )
    gdna = (log_rho, log_p, np.array([10.0]), np.array([100.0]))
    out = np.zeros((1, 5), dtype=np.float64)
    solve_testing.psi_solve(
        np.array([5.0]),
        np.array([5.0]),
        np.array([True]),
        np.array([False]),
        0.95,
        LAM,
        gdna,
        None,
        *_blank_cube_rows(),
        24,
        out,
        spread=0.0,
    )
    assert np.all(np.isfinite(out))
    assert 0.0 < out[0, 0] < 1.0


# ---- P1-10: negative counts rejected (no OOB negative index in table_of) ----


def test_p1_10_psi_and_solve_blocks_reject_negative_counts():
    out = np.zeros((1, 5), dtype=np.float64)
    with pytest.raises(ValueError):
        solve_testing.psi_solve(
            np.array([-10.0]),
            np.array([11.0]),
            np.array([True]),
            np.array([True]),
            0.95,
            LAM,
            None,
            None,
            *_blank_cube_rows(),
            24,
            out,
            spread=0.0,
        )


# ---- P1-11: OwnRows extreme kappa=0/1 & Grid kappa/spread validation ----


def test_p1_11_own_rows_extreme_kappa_and_grid_spread_validation():
    lam_wide = np.linspace(-40.0, 40.0, 81)
    n = 2
    out_fpos = np.zeros(n, dtype=np.float64)
    out_fneg = np.zeros(n, dtype=np.float64)
    out_fg = np.zeros(n, dtype=np.float64)
    out_var = np.zeros(n, dtype=np.float64)
    out_err = np.zeros(n, dtype=np.float64)
    out_has = np.zeros(n, dtype=bool)
    out_cnt = np.zeros(n, dtype=bool)
    lam_rows = np.zeros((n, lam_wide.size), dtype=np.float64)
    diag = {"own_evidence": np.zeros(n, dtype=bool), "lam_rows": lam_rows}
    for kappa in (0.0, 1.0):
        out_fpos.fill(0.0)
        out_fneg.fill(0.0)
        out_fg.fill(0.0)
        solve_blocks(
            np.array([False, True]),
            np.array([True, True]),
            np.array([True, True]),
            np.array([False, False]),
            np.array([True, True]),
            np.array([False, False]),
            np.array([False, False]),
            np.array([-1, 0], dtype=np.int64),
            np.array([1, -1], dtype=np.int64),
            np.zeros(n, dtype=np.uint8),
            np.array([[10.0, 0.0], [10.0, 0.0]], dtype=np.float64),
            np.zeros((n, 2), dtype=np.float64),
            np.zeros((n, 2), dtype=np.float64),
            np.zeros((n, 2), dtype=np.float64),
            np.zeros((n, 2), dtype=np.float64),
            np.zeros((n, 2), dtype=np.float64),
            np.zeros((n, 2), dtype=np.float64),
            np.array([50.0, 50.0], dtype=np.float64),
            np.array([50.0, 50.0], dtype=np.float64),
            np.array([[0, n, n]], dtype=np.int64),
            kappa,
            lam_wide,
            12,
            1,  # POLICY_TRANSFER
            0.5,
            0.5,
            1.0,
            None,
            None,
            None,
            1.0,
            out_fpos,
            out_fneg,
            out_fg,
            out_var,
            out_err,
            out_has,
            out_cnt,
            None,
            None,
            diag,
            1,
            None,
            None,
            0.0,
        )
        assert np.all(np.isfinite(lam_rows))
        assert np.all(np.isfinite(out_fg))

    # kappa out of [0, 1] or spread^2 > kappa*(1 - kappa) must raise ValueError
    out = np.zeros((1, 5), dtype=np.float64)
    for bad_kappa, bad_spread in ((-0.1, 0.0), (1.1, 0.0), (0.99, 0.2), (1.0, 0.01)):
        with pytest.raises(ValueError):
            solve_testing.psi_solve(
                np.array([5.0]),
                np.array([5.0]),
                np.array([True]),
                np.array([False]),
                bad_kappa,
                LAM,
                None,
                None,
                *_blank_cube_rows(),
                24,
                out,
                spread=bad_spread,
            )


# ---- P1-12 & P1-13: CapturePlaces huge bait & W == 1 fl_pmf ----


def test_p1_12_capture_places_huge_bait_no_overflow():
    places = _simple_places()
    share_w, slope_w = places.target_share(float(places.longest_fragment))
    for huge in (1e20, 1e100, 1e300):
        share, slope = places.target_share(huge)
        assert np.all(np.isfinite(share))
        assert np.all(np.isfinite(slope))
        # Above W, E[min(target, b)] / b scales strictly as W / b
        np.testing.assert_allclose(
            share, share_w * (places.longest_fragment / huge), rtol=1e-12, atol=0.0
        )


def test_p1_13_capture_places_unit_length_fl_pmf_finite():
    places = _simple_places(fl_pmf=np.array([0.0, 1.0], dtype=np.float64))
    share, slope = places.target_share(10.0)
    assert np.all(np.isfinite(share))
    assert np.all(np.isfinite(slope))
    assert share[2] == 0.0 and slope[2] == 0.0


# ---- P1-14: count_deterministic infinite strand/mismatch & multi-candidate guard ----


def test_p1_14_deterministic_spliced_gates_and_multi_cand_routing():
    fl = FragmentLengthModel.from_pmf(np.array([0.0, 0.0, 0.0, 1.0], dtype=np.float64))
    # One transcript on POS strand, length 100
    scorer_inf_strand = NativeFragmentScorer(
        log_p_sense=0.0,
        log_p_antisense=-np.inf,
        r1_antisense=False,
        overhang_log_penalty=-1.0,
        mismatch_log_penalty=-np.inf,
        clip_log_penalty=0.0,
        fl_log_prob=fl._log_prob,
        gdna_fl_log_prob=fl._log_prob,
        t_strand_arr=np.array([int(Strand.POS), int(Strand.POS)], dtype=np.int8),
        t_length_arr=np.array([100, 100], dtype=np.int32),
        exon_offsets=np.array([0, 1, 2], dtype=np.int32),
        exon_starts=np.array([0, 0], dtype=np.int32),
        exon_ends=np.array([100, 100], dtype=np.int32),
        exon_cumsum=np.array([0, 0], dtype=np.int32),
        t_is_synthetic_arr=np.array([0, 0], dtype=np.uint8),
        t_ref_arr=np.array([0, 0], dtype=np.int32),
        pruning_max_ll_delta=20.0,
    )
    arrays = {
        "t_offsets": np.array([0, 1, 2, 4], dtype=np.int32),
        "t_indices": np.array([0, 0, 0, 1], dtype=np.int32),
        "frag_lengths": np.array([3, 3, 3, 3], dtype=np.int32),
        "exon_bp": np.array([3, 3, 3, 3], dtype=np.uint16),
        "junction_mismatches": np.array([1, 0, 0, 0], dtype=np.uint16),
        "splice_type": np.array([int(SpliceType.SPLICED_ANNOT)] * 3, dtype=np.uint8),
        "align_strand": np.array(
            [int(Strand.POS), int(Strand.NEG), int(Strand.POS)], dtype=np.uint8
        ),
        "fragment_classes": np.array([FRAG_UNAMBIG] * 3, dtype=np.uint8),
        "frag_id": np.array([0, 1, 2], dtype=np.int64),
        "read_length": np.array([3, 3, 3], dtype=np.uint16),
        "genomic_footprint": np.array([3, 3, 3], dtype=np.int32),
        "genomic_start": np.array([10, 10, 10], dtype=np.int32),
        "nm": np.array([0, 0, 0], dtype=np.uint16),
        "clip": np.array([0, 0, 0], dtype=np.uint16),
    }
    ua = np.zeros((2, 6), dtype=np.float64)
    stream = StreamingScorer(scorer_inf_strand, ua, emit_annotations=True, n_threads=1)
    stream.score_chunk(arrays)
    res = stream.finish()
    assert ua.sum() == 0.0
    assert res["n_gated"] == 2
    assert res["n_deterministic"] == 0
    assert res["n_em_unambig"] == 1


# ---- P1-15: apply_grouped_prior_update overflowing finite raw_counts / weights ----


def test_p1_15_em_prior_overflowing_finite_sum_stays_finite():
    raw = np.array([1e308, 1e308, 0.0], dtype=np.float64)
    empty = np.zeros(0, dtype=np.float64)
    got = em_testing.apply_grouped_prior_update(raw, empty, empty, 0.0, 0.0, 2, True, 0.0)
    assert np.all(np.isfinite(got))
    np.testing.assert_array_equal(got, raw)

    # Overflowing finite allocation weights still distribute rna_prior cleanly
    weights = np.array([1e308, 1e308, 0.0], dtype=np.float64)
    got_w = em_testing.apply_grouped_prior_update(
        np.array([1.0, 2.0, 0.0]), empty, weights, 0.0, 10.0, 2, True, 0.0
    )
    assert np.all(np.isfinite(got_w))
    np.testing.assert_allclose(got_w, [6.0, 7.0, 0.0], rtol=1e-12)


# ---- P1-16: batch_locus_em_partitioned empty loci & 0-transcript class_mass ----


def test_p1_16_em_empty_loci_and_zero_transcript_class_mass():
    est = AbundanceEstimator(
        2,
        em_config=EMConfig(iterations=50, n_threads=1, assignment_mode="fractional"),
        is_synthetic=np.array([False, False]),
    )
    out = est.run_batch_locus_em_partitioned(
        [],
        [],
        np.zeros(0, dtype=np.float64),
        emit_assignments=True,
        emit_class_mass=True,
    )
    total_gdna, l_rna, l_gdna, w_tid, w_post, n_cand, class_mass = out
    assert total_gdna == 0.0
    assert l_rna.shape == (0,) and l_gdna.shape == (0,)
    assert w_tid.dtype == np.int32 and w_tid.shape == (0,)
    assert w_post.dtype == np.float32 and w_post.shape == (0,)
    assert n_cand.dtype == np.int32 and n_cand.shape == (0,)
    assert class_mass.dtype == np.float64 and class_mass.shape == (0, len(EM_CLASSES))

    # 0-transcript estimator with a 1-unit gDNA-only locus still returns (1, 4) class_mass
    est0 = AbundanceEstimator(
        0,
        em_config=EMConfig(iterations=50, n_threads=1, assignment_mode="fractional"),
        is_synthetic=np.zeros(0, dtype=bool),
    )
    part = em_partition(
        offsets=np.array([0, 0], dtype=np.int64),
        t_indices=np.zeros(0, dtype=np.int32),
        log_liks=np.zeros(0, dtype=np.float32),
        coverage_weights=np.zeros(0, dtype=np.float32),
        count_cols=np.zeros(0, dtype=np.uint8),
        gdna_excluded=np.array([0], dtype=np.uint8),
        gdna_log_liks=np.array([-5.0], dtype=np.float32),
        intergenic_log_liks=np.array([-np.inf], dtype=np.float32),
    )
    out0 = est0.run_batch_locus_em_partitioned(
        [part],
        [np.zeros(0, dtype=np.int32)],
        np.array([1.0], dtype=np.float64),
        emit_assignments=True,
        emit_class_mass=True,
    )
    cm0 = out0[-1]
    assert cm0.shape == (1, len(EM_CLASSES))
    np.testing.assert_allclose(cm0[0], [0.0, 0.0, 1.0, 0.0])
