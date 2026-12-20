"""EM native offset, stride, scatter, and multi-locus indexing gates.

Exercises the 64-bit indexing paths across the EM pipeline:
- High-fanout equivalence classes (odd width > 512, NEON/lane tails, hoisted row pointers in
  ``em_step_rows``, ``marginal_data_loglik``, ``compute_grouped_warm_start``, and
  ``seed_uncovered_viable_rows``).
- Multi-locus cumulative unit offsets across annotations (``winner_tid``, ``winner_post``,
  ``n_candidates``) and ``class_mass``, with annotations/classes enabled and disabled.
- All count columns in ``unambig_counts`` and ``em_counts`` scatter.
- Sampled whole-count assignment with augmenting-path repair at non-zero locus unit offsets.
- Multi-thread bit-identical determinism across ``n_threads in (1, 2, 4)`` for VBEM/MAP and
  fractional/sample modes.
- Binding-level validation and overflow refusals in ``batch_locus_em_partitioned`` and the
  partition scatter helpers (``build_partition_offsets``, ``scatter_candidates_*``, ``scatter_units_*``).
"""

from __future__ import annotations

import numpy as np
import pytest
from _em_harness import em_partition

from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator
from rigel.native import (
    ASSIGN_FRACTIONAL,
    EM_CLASSES,
    EM_WINNER_GDNA,
    EM_WINNER_INTERGENIC,
    batch_locus_em_partitioned,
    build_partition_offsets,
    scatter_candidates_f32,
    scatter_units_f32,
)

N_COLS = 6


def _high_fanout_partition(n_transcripts: int, n_distinct_rows: int, repeats_per_row: int):
    """Build one locus with a high-fanout equivalence class (odd width > 512).

    Includes repeated rows (testing row deduplication + coverage weight summing), distinct rows
    (testing multi-row hoisted stride indexing), gDNA and intergenic terms, and one uncovered
    viable row with zero coverage weight (exercising ``seed_uncovered_viable_rows``).
    """
    n_units = n_distinct_rows * repeats_per_row + 1
    k = n_transcripts
    offsets = np.arange(0, (n_units + 1) * k, k, dtype=np.int64)
    t_row = np.arange(k, dtype=np.int32)
    t_indices = np.tile(t_row, n_units)

    rng = np.random.default_rng(12345)
    distinct_ll = rng.normal(loc=-2.0, scale=0.6, size=(n_distinct_rows, k)).astype(np.float32)
    distinct_wt = rng.uniform(0.2, 2.0, size=(n_distinct_rows, k)).astype(np.float32)

    ll_rows = np.repeat(distinct_ll, repeats_per_row, axis=0)
    wt_rows = np.repeat(distinct_wt, repeats_per_row, axis=0)
    # Extra row with distinct likelihoods and zero coverage weights
    extra_ll = np.linspace(-3.0, -0.5, k, dtype=np.float32)[None, :]
    extra_wt = np.zeros((1, k), dtype=np.float32)

    log_liks = np.concatenate([ll_rows, extra_ll], axis=0).ravel()
    cov_wts = np.concatenate([wt_rows, extra_wt], axis=0).ravel()
    count_cols = (np.arange(n_units * k, dtype=np.int64) % N_COLS).astype(np.uint8)

    gdna_excluded = np.zeros(n_units, dtype=np.uint8)
    gdna_log_liks = np.full(n_units, -1.5, dtype=np.float32)
    intergenic_log_liks = np.full(n_units, -np.inf, dtype=np.float32)
    intergenic_log_liks[-1] = -2.25

    part = em_partition(
        offsets,
        t_indices,
        log_liks,
        cov_wts,
        count_cols,
        gdna_excluded,
        gdna_log_liks,
        intergenic_log_liks,
    )
    return part, n_units


def _multi_locus_fixture():
    """Four disjoint loci spanning varying sizes, columns, synthetic flags, gDNA, and intergenic terms.

    Locus 0: 120 units, 4 transcripts (2 annotated, 2 synthetic), gDNA + intergenic.
    Locus 1: 80 units, 3 transcripts, designed to trigger stranded units and augmenting-path repair.
    Locus 2: 530 transcripts (high-fanout > 512), 18 units, mega-locus candidate.
    Locus 3: 40 units, 2 transcripts, spliced-only (no gDNA).
    """
    rng = np.random.default_rng(20261201)
    parts = []
    locus_t = []
    unit_counts = []
    next_t = 0

    # Locus 0: 4 transcripts, 120 units across all 6 count columns
    t0 = np.arange(next_t, next_t + 4, dtype=np.int32)
    next_t += 4
    n0 = 120
    off0 = np.arange(0, (n0 + 1) * 4, 4, dtype=np.int64)
    t_idx0 = np.tile(t0, n0)
    ll0 = rng.normal(-1.0, 0.8, size=n0 * 4).astype(np.float32)
    wt0 = rng.uniform(0.5, 1.5, size=n0 * 4).astype(np.float32)
    cc0 = (np.arange(n0 * 4) % N_COLS).astype(np.uint8)
    g_excl0 = np.zeros(n0, dtype=np.uint8)
    g_ll0 = np.full(n0, -1.2, dtype=np.float32)
    ig_ll0 = np.full(n0, -np.inf, dtype=np.float32)
    ig_ll0[::10] = -0.8
    parts.append(em_partition(off0, t_idx0, ll0, wt0, cc0, g_excl0, g_ll0, ig_ll0))
    locus_t.append(t0)
    unit_counts.append(n0)

    # Locus 1: 3 transcripts with overlapping subsets (A-B, B-C, A-C) that strand units under SAMPLE
    t1 = np.arange(next_t, next_t + 3, dtype=np.int32)
    next_t += 3
    pairs = [
        (t1[0], t1[1], (0.0, -0.15)),
        (t1[1], t1[2], (-0.1, 0.0)),
        (t1[0], t1[2], (-0.2, 0.0)),
        (t1[0], t1[1], (-0.3, 0.0)),
    ]
    rows1 = pairs * 20
    n1 = len(rows1)
    off1 = np.arange(0, (n1 + 1) * 2, 2, dtype=np.int64)
    t_idx1 = np.array([x for a, b, _ in rows1 for x in (a, b)], dtype=np.int32)
    ll1 = np.array([v for _, _, vals in rows1 for v in vals], dtype=np.float32)
    wt1 = np.ones(n1 * 2, dtype=np.float32)
    cc1 = (np.arange(n1 * 2) % N_COLS).astype(np.uint8)
    g_excl1 = np.ones(n1, dtype=np.uint8)
    g_ll1 = np.full(n1, -np.inf, dtype=np.float32)
    ig_ll1 = np.full(n1, -np.inf, dtype=np.float32)
    parts.append(em_partition(off1, t_idx1, ll1, wt1, cc1, g_excl1, g_ll1, ig_ll1))
    locus_t.append(t1)
    unit_counts.append(n1)

    # Locus 2: high-fanout 531 transcripts (odd width > 512 to exercise vector + scalar tail)
    k2 = 531
    t2 = np.arange(next_t, next_t + k2, dtype=np.int32)
    next_t += k2
    p2_local, n2 = _high_fanout_partition(k2, n_distinct_rows=6, repeats_per_row=3)
    p2 = em_partition(
        p2_local.offsets,
        p2_local.t_indices + t2[0],
        p2_local.log_liks,
        p2_local.coverage_weights,
        p2_local.count_cols,
        p2_local.gdna_excluded,
        p2_local.gdna_log_liks,
        p2_local.intergenic_log_liks,
    )
    parts.append(p2)
    locus_t.append(t2)
    unit_counts.append(n2)

    # Locus 3: 2 transcripts, 40 spliced units
    t3 = np.arange(next_t, next_t + 2, dtype=np.int32)
    next_t += 2
    n3 = 40
    off3 = np.arange(0, (n3 + 1) * 2, 2, dtype=np.int64)
    t_idx3 = np.tile(t3, n3)
    ll3 = np.tile(np.array([0.0, -0.7], dtype=np.float32), n3)
    wt3 = np.ones(n3 * 2, dtype=np.float32)
    cc3 = (np.arange(n3 * 2) % N_COLS).astype(np.uint8)
    g_excl3 = np.ones(n3, dtype=np.uint8)
    g_ll3 = np.full(n3, -np.inf, dtype=np.float32)
    ig_ll3 = np.full(n3, -np.inf, dtype=np.float32)
    parts.append(em_partition(off3, t_idx3, ll3, wt3, cc3, g_excl3, g_ll3, ig_ll3))
    locus_t.append(t3)
    unit_counts.append(n3)

    is_synthetic = np.zeros(next_t, dtype=bool)
    is_synthetic[2] = True
    is_synthetic[3] = True
    is_synthetic[t2[10::20]] = True

    gdna_prior = np.array([4.0, 0.0, 6.0, 0.0], dtype=np.float64)
    rna_prior = np.array([2.0, 1.0, 3.0, 1.0], dtype=np.float64)

    return parts, locus_t, unit_counts, next_t, is_synthetic, gdna_prior, rna_prior


@pytest.mark.parametrize("mode", ["vbem", "map"])
@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_high_fanout_heap_row_and_conservation(mode, assignment_mode):
    """High-fanout equivalence class (odd width = 531 + gDNA + intergenic) conserves mass."""
    k = 531
    part, n_units = _high_fanout_partition(k, n_distinct_rows=8, repeats_per_row=4)
    est = AbundanceEstimator(
        k,
        em_config=EMConfig(
            mode=mode,
            assignment_mode=assignment_mode,
            n_threads=1,
            seed=11,
            iterations=200,
        ),
    )
    # Seed non-zero unambiguous counts across all 6 columns to exercise unambig_totals stride
    for c in range(N_COLS):
        est.unambig_counts[c * 10, c] = float(c + 1)

    total_gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
        [part],
        [np.arange(k, dtype=np.int32)],
        np.array([5.0]),
        rna_prior_count=np.array([3.0]),
        intergenic_rate=10.0,
        emit_locus_stats=True,
    )

    assert len(est.locus_stats) == 1
    stat = est.locus_stats[0]
    assert stat["n_em_fragments"] == n_units
    assert stat["max_ec_width"] == k + 2  # k transcripts + gDNA + intergenic
    assert stat["max_ec_depth"] == 8
    assert stat["ec_total_elements"] == 8 * (k + 1) + 1 * (k + 2)
    assert np.isfinite(stat["final_data_loglik"])

    total_assigned = (
        float(est.em_counts.sum()) + float(total_gdna) + float(est.gdna_intergenic_em_count)
    )
    np.testing.assert_allclose(total_assigned, float(n_units), rtol=1e-9, atol=1e-9)
    np.testing.assert_allclose(
        float(locus_rna[0]), float(est.em_counts.sum()), rtol=1e-12, atol=1e-12
    )
    np.testing.assert_allclose(float(locus_gdna[0]), float(total_gdna), rtol=1e-12, atol=1e-12)
    if assignment_mode == "sample":
        assert np.all(est.em_counts == np.floor(est.em_counts))


@pytest.mark.parametrize("mode", ["vbem", "map"])
@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_multi_locus_offsets_and_thread_determinism(mode, assignment_mode):
    """Multi-locus batch with annotations + class masses is bit-identical across n_threads=(1, 2, 4)
    and matches solving each locus independently at its cumulative unit offset."""
    parts, locus_t, unit_counts, n_t, is_synthetic, gdna_prior, rna_prior = _multi_locus_fixture()
    total_units = sum(unit_counts)

    def _run_batch(n_threads: int, emit_assignments: bool, emit_class_mass: bool):
        est = AbundanceEstimator(
            n_t,
            em_config=EMConfig(
                mode=mode,
                assignment_mode=assignment_mode,
                n_threads=n_threads,
                seed=42,
                iterations=200,
            ),
            is_synthetic=is_synthetic,
        )
        for t in range(0, n_t, 17):
            est.unambig_counts[t, t % N_COLS] = 2.0
        out = est.run_batch_locus_em_partitioned(
            parts,
            locus_t,
            gdna_prior,
            rna_prior_count=rna_prior,
            intergenic_rate=15.0,
            emit_locus_stats=True,
            emit_assignments=emit_assignments,
            emit_class_mass=emit_class_mass,
        )
        return est, out

    ref_est, ref_out = _run_batch(1, emit_assignments=True, emit_class_mass=True)
    ref_gdna, ref_lrna, ref_lgdna, ref_wtid, ref_wpost, ref_ncand, ref_mass = ref_out

    assert ref_wtid.shape == (total_units,)
    assert ref_wpost.shape == (total_units,)
    assert ref_ncand.shape == (total_units,)
    assert ref_mass.shape == (total_units, len(EM_CLASSES))
    np.testing.assert_allclose(ref_mass.sum(axis=1), 1.0, rtol=1e-12, atol=1e-12)

    # Disabling annotations and class_mass must produce bit-identical counts and totals
    bare_est, bare_out = _run_batch(1, emit_assignments=False, emit_class_mass=False)
    bare_gdna, bare_lrna, bare_lgdna = bare_out
    assert bare_gdna == ref_gdna
    np.testing.assert_array_equal(bare_lrna, ref_lrna)
    np.testing.assert_array_equal(bare_lgdna, ref_lgdna)
    np.testing.assert_array_equal(bare_est.em_counts, ref_est.em_counts)
    assert bare_est.gdna_intergenic_em_count == ref_est.gdna_intergenic_em_count

    # Multi-thread bit-identical determinism for n_threads in (2, 4)
    for n_threads in (2, 4):
        thr_est, thr_out = _run_batch(n_threads, emit_assignments=True, emit_class_mass=True)
        thr_gdna, thr_lrna, thr_lgdna, thr_wtid, thr_wpost, thr_ncand, thr_mass = thr_out
        assert thr_gdna == ref_gdna
        np.testing.assert_array_equal(thr_lrna, ref_lrna)
        np.testing.assert_array_equal(thr_lgdna, ref_lgdna)
        np.testing.assert_array_equal(thr_est.em_counts, ref_est.em_counts)
        np.testing.assert_array_equal(thr_wtid, ref_wtid)
        np.testing.assert_array_equal(thr_wpost, ref_wpost)
        np.testing.assert_array_equal(thr_ncand, ref_ncand)
        np.testing.assert_array_equal(thr_mass, ref_mass)
        assert thr_est.gdna_intergenic_em_count == ref_est.gdna_intergenic_em_count
        assert [s["final_data_loglik"] for s in thr_est.locus_stats] == [
            s["final_data_loglik"] for s in ref_est.locus_stats
        ]

    # Verify each locus's annotation slice at cumulative offset [start:end] matches its transcript set,
    # and under fractional mode matches solving that locus independently bit-for-bit.
    offsets = np.cumsum([0] + unit_counts)
    for li, t_arr in enumerate(locus_t):
        s, e = int(offsets[li]), int(offsets[li + 1])
        valid_ids = {int(x) for x in t_arr} | {int(EM_WINNER_GDNA), int(EM_WINNER_INTERGENIC)}
        assert {int(x) for x in ref_wtid[s:e]}.issubset(valid_ids)
        assert ref_est.locus_stats[li]["n_em_fragments"] == unit_counts[li]

        if assignment_mode == "fractional":
            solo_est = AbundanceEstimator(
                n_t,
                em_config=EMConfig(
                    mode=mode,
                    assignment_mode="fractional",
                    n_threads=1,
                    seed=42,
                    iterations=200,
                ),
                is_synthetic=is_synthetic,
            )
            for t in range(0, n_t, 17):
                solo_est.unambig_counts[t, t % N_COLS] = 2.0
            solo_out = solo_est.run_batch_locus_em_partitioned(
                [parts[li]],
                [t_arr],
                gdna_prior[li : li + 1],
                rna_prior_count=rna_prior[li : li + 1],
                intergenic_rate=15.0,
                emit_assignments=True,
                emit_class_mass=True,
            )
            solo_gdna, solo_lrna, solo_lgdna, solo_wtid, solo_wpost, solo_ncand, solo_mass = (
                solo_out
            )
            assert solo_gdna == ref_lgdna[li]
            assert solo_lrna[0] == ref_lrna[li]
            assert solo_lgdna[0] == ref_lgdna[li]
            np.testing.assert_array_equal(solo_est.em_counts[t_arr], ref_est.em_counts[t_arr])
            np.testing.assert_array_equal(solo_wtid, ref_wtid[s:e])
            np.testing.assert_array_equal(solo_wpost, ref_wpost[s:e])
            np.testing.assert_array_equal(solo_ncand, ref_ncand[s:e])
            np.testing.assert_array_equal(solo_mass, ref_mass[s:e])

    # Under fractional assignment, each locus's class_mass rows sum to its pool counts
    if assignment_mode == "fractional":
        total_assigned = (
            float(ref_est.em_counts.sum())
            + float(ref_gdna)
            + float(ref_est.gdna_intergenic_em_count)
        )
        np.testing.assert_allclose(total_assigned, float(total_units), rtol=1e-9, atol=1e-9)


@pytest.mark.parametrize("n_threads", [1, 4])
def test_sampled_repair_at_nonzero_unit_offset(n_threads):
    """Verify WholeCountDraw::repair runs (stranded > 0) for a locus at non-zero cumulative unit_offset."""
    # Locus 0: 50 dummy units so locus 1 sits at unit_offset = 50
    n0 = 50
    p0 = em_partition(
        np.arange(0, n0 + 1, dtype=np.int64),
        np.zeros(n0, dtype=np.int32),
        np.zeros(n0, dtype=np.float32),
        np.ones(n0, dtype=np.float32),
        np.zeros(n0, dtype=np.uint8),
        np.ones(n0, dtype=np.uint8),
        np.full(n0, -np.inf, dtype=np.float32),
        np.full(n0, -np.inf, dtype=np.float32),
    )
    # Locus 1: 4 transcripts in a chain (1-2, 2-3, 3-4, 1-4) with near-equal posteriors that reliably
    # strand units during sequential drawing and require augmenting-path repair.
    t1 = np.array([1, 2, 3, 4], dtype=np.int32)
    edges = [(1, 2), (2, 3), (3, 4), (1, 4)]
    rows = []
    for _ in range(15):
        for a, b in edges:
            rows.append((a, b))
    n1 = len(rows)
    p1 = em_partition(
        np.arange(0, (n1 + 1) * 2, 2, dtype=np.int64),
        np.array([x for pair in rows for x in pair], dtype=np.int32),
        np.zeros(n1 * 2, dtype=np.float32),
        np.ones(n1 * 2, dtype=np.float32),
        (np.arange(n1 * 2) % N_COLS).astype(np.uint8),
        np.ones(n1, dtype=np.uint8),
        np.full(n1, -np.inf, dtype=np.float32),
        np.full(n1, -np.inf, dtype=np.float32),
    )

    stranded_seen = 0
    for seed in range(20):
        est = AbundanceEstimator(
            5,
            em_config=EMConfig(
                assignment_mode="sample", n_threads=n_threads, seed=seed, iterations=100
            ),
            is_synthetic=np.zeros(5, dtype=bool),
        )
        out = est.run_batch_locus_em_partitioned(
            [p0, p1],
            [np.array([0], dtype=np.int32), t1],
            np.zeros(2),
            rna_prior_count=np.zeros(2),
            emit_locus_stats=True,
            emit_assignments=True,
            emit_class_mass=True,
        )
        _, _, _, winner_tid, _, n_cand, mass = out
        assert winner_tid.shape == (n0 + n1,)
        assert np.all(winner_tid[:n0] == 0)
        assert np.all((winner_tid[n0:] >= 1) & (winner_tid[n0:] <= 4))
        assert np.all(n_cand[:n0] == 1) and np.all(n_cand[n0:] == 2)
        np.testing.assert_allclose(mass.sum(axis=1), 1.0, rtol=1e-12, atol=1e-12)
        assert est.em_counts.sum() == float(n0 + n1)
        stranded_seen += est.locus_stats[1]["assignment_stranded"]
        if stranded_seen > 0:
            break
    assert stranded_seen > 0, "fixture did not exercise WholeCountDraw::repair (stranded == 0)"


def test_scatter_and_partition_offset_refusals():
    """Partition scatter helpers refuse out-of-bounds unit indices, bad lengths, and int64 overflow."""
    g_off = np.array([0, 2, 5], dtype=np.int64)
    good_units = [np.array([0, 1], dtype=np.int32)]

    # Valid round-trip check
    p_off = build_partition_offsets(g_off, good_units, 1)
    np.testing.assert_array_equal(p_off[0], np.array([0, 2, 5], dtype=np.int64))
    vals = np.arange(5, dtype=np.float32)
    scattered = scatter_candidates_f32(vals, g_off, good_units, p_off, 1)
    np.testing.assert_array_equal(scattered[0], vals)
    u_vals = np.array([10.0, 20.0], dtype=np.float32)
    np.testing.assert_array_equal(scatter_units_f32(u_vals, good_units, 1)[0], u_vals)

    # build_partition_offsets refusals
    with pytest.raises(ValueError, match="n_loci"):
        build_partition_offsets(g_off, good_units, -1)
    with pytest.raises(ValueError, match="n_loci"):
        build_partition_offsets(g_off, good_units, 2)
    with pytest.raises(ValueError, match="g_offsets"):
        build_partition_offsets(np.zeros(0, dtype=np.int64), good_units, 1)
    with pytest.raises(ValueError, match="unit index out of range"):
        build_partition_offsets(g_off, [np.array([-1], dtype=np.int32)], 1)
    with pytest.raises(ValueError, match="unit index out of range"):
        build_partition_offsets(g_off, [np.array([2], dtype=np.int32)], 1)
    with pytest.raises(ValueError, match="negative or decreasing"):
        build_partition_offsets(np.array([0, 3, 1], dtype=np.int64), good_units, 1)
    # Direct int64 accumulation overflow without huge memory allocation
    huge_off = np.array([0, np.iinfo(np.int64).max - 5], dtype=np.int64)
    with pytest.raises(OverflowError, match="overflows int64"):
        build_partition_offsets(huge_off, [np.array([0, 0], dtype=np.int32)], 1)

    # scatter_candidates refusals
    with pytest.raises(ValueError, match="n_loci"):
        scatter_candidates_f32(vals, g_off, good_units, p_off, 2)
    with pytest.raises(ValueError, match="partition_offsets length"):
        scatter_candidates_f32(vals, g_off, good_units, [np.array([0, 5], dtype=np.int64)], 1)
    with pytest.raises(ValueError, match="unit index out of range"):
        scatter_candidates_f32(
            vals, g_off, [np.array([2], dtype=np.int32)], [np.array([0, 1], dtype=np.int64)], 1
        )
    with pytest.raises(ValueError, match="global offset range"):
        scatter_candidates_f32(np.arange(3, dtype=np.float32), g_off, good_units, p_off, 1)
    with pytest.raises(ValueError, match="destination partition offset"):
        scatter_candidates_f32(vals, g_off, good_units, [np.array([0, 4, 5], dtype=np.int64)], 1)

    # scatter_units refusals
    with pytest.raises(ValueError, match="n_loci"):
        scatter_units_f32(u_vals, good_units, -1)
    with pytest.raises(ValueError, match="unit index out of range"):
        scatter_units_f32(u_vals, [np.array([2], dtype=np.int32)], 1)
    with pytest.raises(ValueError, match="unit index out of range"):
        scatter_units_f32(u_vals, [np.array([-1], dtype=np.int32)], 1)


@pytest.mark.parametrize(
    ("units", "offsets"),
    [
        ([0, 1], [0, 1, 5]),  # two rows write the same destination
        ([0, 1], [0, 3, 6]),  # a hole between rows
        ([0, 1], [1, 3, 6]),  # nonzero origin
        ([0, 1], [0, 2, 6]),  # unused tail
        ([0, 2], [0, 2, 3]),  # a nonempty destination for an empty row
        ([], [1]),
        ([0], [0, np.iinfo(np.int64).max]),
    ],
)
def test_candidate_destinations_are_an_exact_partition(units, offsets):
    src = np.arange(5, dtype=np.float32)
    spans = np.array([0, 2, 5, 5], dtype=np.int64)
    with pytest.raises(ValueError, match="destination partition offset"):
        scatter_candidates_f32(
            src, spans, [np.array(units, dtype=np.int64)], [np.array(offsets, dtype=np.int64)], 1
        )


def test_candidate_gather_preserves_repeated_and_empty_rows():
    src = np.arange(5, dtype=np.float32)
    spans = np.array([0, 2, 5, 5], dtype=np.int64)
    units = [np.array([1, 2, 0, 1], dtype=np.int32), np.empty(0, dtype=np.int64)]
    offsets = build_partition_offsets(spans, units, 2)
    gathered = scatter_candidates_f32(src, spans, units, offsets, 2)
    np.testing.assert_array_equal(offsets[0], [0, 3, 3, 5, 8])
    np.testing.assert_array_equal(gathered[0], [2, 3, 4, 0, 1, 2, 3, 4])
    np.testing.assert_array_equal(gathered[1], np.empty(0, dtype=np.float32))


@pytest.mark.parametrize("dtype", [np.int32, np.int64])
def test_parallel_partition_keeps_whole_rows_and_empty_ranges(dtype):
    # Ragged candidate lists cross all the thread boundaries. Test an uneven
    # division, repeated units, a run of empty rows and a second large locus.
    n = 4 * 32768 + 3
    width = np.arange(n, dtype=np.int64) % 6
    width[: n // 3] = 0
    width[-1] = 9001
    offsets = np.r_[0, width.cumsum()]
    values = np.arange(offsets[-1], dtype=np.float32)
    units = np.arange(n, dtype=dtype)
    tail = units[::-1].copy()
    tail[-1] = n - 1
    groups = [units[:1], units, tail, units[:0]]
    local = build_partition_offsets(offsets, groups, len(groups))
    scores = units.astype(np.float32)
    expected = scatter_candidates_f32(values, offsets, groups, local, len(groups))
    np.testing.assert_array_equal(expected[1], values)
    for threads in (2, 3, 4):
        out = scatter_candidates_f32(values, offsets, groups, local, len(groups), n_threads=threads)
        single = scatter_units_f32(scores, groups, len(groups), n_threads=threads)
        for i, group in enumerate(groups):
            np.testing.assert_array_equal(out[i], expected[i])
            np.testing.assert_array_equal(single[i], scores[group])


def test_parallel_scatter_joins_before_propagating_bad_rows():
    n = 3 * 32768 + 1
    offsets = np.arange(n + 1, dtype=np.int64)
    units = [np.arange(n, dtype=np.int32)]
    values = np.arange(n, dtype=np.float32)
    with pytest.raises(ValueError, match="n_threads"):
        scatter_units_f32(values, units, 1, n_threads=-1)
    with pytest.raises(ValueError, match="n_threads"):
        scatter_candidates_f32(values, offsets, units, [offsets], 1, n_threads=-1)
    for cut in (n // 3, 2 * n // 3, n - 1):
        broken = offsets.copy()
        broken[cut] = np.iinfo(np.int64).min
        with pytest.raises(ValueError, match="destination partition offset"):
            scatter_candidates_f32(values, offsets, units, [broken], 1, n_threads=3)
    units[0][-1] = n
    with pytest.raises(ValueError, match="unit index"):
        scatter_units_f32(values, units, 1, n_threads=3)
    with pytest.raises(ValueError, match="unit index"):
        scatter_candidates_f32(values, offsets, units, [offsets], 1, n_threads=3)
    units[0][-1] = n - 1
    out = scatter_candidates_f32(values, offsets, units, [offsets], 1, n_threads=3)
    np.testing.assert_array_equal(out[0], values)


def test_batch_em_empty_offsets_and_shape_refusals():
    """batch_locus_em_partitioned refuses 0-length offsets and per-transcript axis mismatches cleanly."""
    empty_part = em_partition(
        np.zeros(0, dtype=np.int64),
        np.zeros(0, dtype=np.int32),
        np.zeros(0, dtype=np.float32),
        np.zeros(0, dtype=np.float32),
        np.zeros(0, dtype=np.uint8),
        np.zeros(0, dtype=np.uint8),
        np.zeros(0, dtype=np.float32),
        np.zeros(0, dtype=np.float32),
    )
    unambig = np.zeros((2, N_COLS), dtype=np.float64)
    eff = np.ones(2, dtype=np.float64)
    em_out = np.zeros((2, N_COLS), dtype=np.float64)
    psq = np.zeros(2, dtype=np.float64)
    pmass = np.zeros(2, dtype=np.float64)

    with pytest.raises(ValueError, match="holds no unit"):
        batch_locus_em_partitioned(
            [empty_part],
            [np.array([0, 1], dtype=np.int32)],
            np.array([0.0]),
            np.array([0.0]),
            np.array([1.0]),
            unambig,
            eff,
            np.zeros(0, dtype=np.float64),
            em_out,
            psq,
            pmass,
            10,
            1e-6,
            True,
            ASSIGN_FRACTIONAL,
            0,
            1,
            False,
            False,
            0.0,
            np.zeros(0, dtype=np.uint8),
        )

    valid_part = em_partition(
        np.array([0, 2], dtype=np.int64),
        np.array([0, 1], dtype=np.int32),
        np.zeros(2, dtype=np.float32),
        np.ones(2, dtype=np.float32),
        np.zeros(2, dtype=np.uint8),
        np.ones(1, dtype=np.uint8),
        np.full(1, -np.inf, dtype=np.float32),
        np.full(1, -np.inf, dtype=np.float32),
    )
    with pytest.raises(ValueError, match="em_counts_out's columns"):
        batch_locus_em_partitioned(
            [valid_part],
            [np.array([0, 1], dtype=np.int32)],
            np.array([0.0]),
            np.array([0.0]),
            np.array([1.0]),
            unambig,
            eff,
            np.zeros(0, dtype=np.float64),
            np.zeros((2, N_COLS - 1), dtype=np.float64),
            psq,
            pmass,
            10,
            1e-6,
            True,
            ASSIGN_FRACTIONAL,
            0,
            1,
            False,
            False,
            0.0,
            np.zeros(0, dtype=np.uint8),
        )


@pytest.mark.parametrize("index_dtype", [np.int32, np.int64])
def test_global_unit_indices_survive_all_partition_steps(index_dtype):
    from rigel.locus import _in_bam_order

    unit_ids = np.array([0, 1, 2], dtype=index_dtype)
    frag_ids = np.array([20, 30, 10], dtype=np.int64)
    order = _in_bam_order(unit_ids, frag_ids)
    assert order.dtype == index_dtype
    offsets = np.array([0, 2, 5, 6], dtype=np.int64)
    per_locus = build_partition_offsets(offsets, [order], 1)
    np.testing.assert_array_equal(per_locus[0], [0, 1, 3, 6])
    candidates = np.arange(6, dtype=np.float32)
    gathered = scatter_candidates_f32(candidates, offsets, [order], per_locus, 1)
    np.testing.assert_array_equal(gathered[0], [5, 0, 1, 2, 3, 4])
    gathered_units = scatter_units_f32(frag_ids.astype(np.float32), [order], 1)
    np.testing.assert_array_equal(gathered_units[0], [10, 20, 30])


@pytest.mark.parametrize("mode", ["vbem", "map", "map-newton", "map-sparse"])
def test_unit_groups_partition_fractional_counts_without_changing_the_fit(mode):
    """An independent tally records each unit in its own splice/strand column."""
    parts, loci, sizes, nt, synthetic, gdna, rna = _multi_locus_fixture()
    groups = np.random.default_rng(37).integers(2, size=sum(sizes), dtype=np.uint8)
    for p, group in zip(parts, np.split(groups, np.cumsum(sizes)[:-1]), strict=True):
        p.count_cols[:] = np.repeat(group, np.diff(p.offsets))

    def fit(threads, mask):
        est = AbundanceEstimator(
            nt,
            is_synthetic=synthetic,
            em_config=EMConfig(mode=mode, n_threads=threads, assignment_mode="fractional"),
        )
        est.unambig_counts[::7, 0] = 2.0
        out = est.run_batch_locus_em_partitioned(
            parts,
            loci,
            gdna,
            rna_prior_count=rna,
            intergenic_rate=1.5,
            emit_assignments=True,
            emit_class_mass=True,
            unit_group=mask,
        )
        return est, out

    ref, without = fit(1, None)
    same, with_groups = fit(4, groups)
    flipped, other = fit(1, 1 - groups)
    assert len(with_groups) == len(other) == len(without) + 1
    assert all(np.any(ref.em_counts[:, i] > 0) for i in (0, 1))
    for est, out in [(same, with_groups), (flipped, other)]:
        for a, b in zip(without, out[:-1], strict=True):
            np.testing.assert_array_equal(a, b)
        np.testing.assert_array_equal(ref.em_counts, est.em_counts)
        np.testing.assert_array_equal(ref.posterior_mean(), est.posterior_mean())
    # The two columns are accumulated separately, excluding the anchor counts.
    np.testing.assert_array_equal(with_groups[-1], ref.em_counts[:, :2])
    np.testing.assert_array_equal(other[-1], ref.em_counts[:, 1::-1])


def test_empty_unit_groups_return_zeros_for_all_transcripts():
    est = AbundanceEstimator(7, em_config=EMConfig(assignment_mode="fractional"))
    *_, mass, counts = est.run_batch_locus_em_partitioned(
        [],
        [],
        np.zeros(0),
        emit_class_mass=True,
        unit_group=np.empty(0, np.uint8),
    )
    assert mass.shape == (0, 4)
    np.testing.assert_array_equal(counts, np.zeros((7, 2)))


@pytest.mark.parametrize(
    ("mode", "emit", "bad", "match"),
    [
        ("fractional", True, "short", "one per unit"),
        ("fractional", True, "long", "one per unit"),
        ("fractional", True, "invalid", "0 or 1"),
        ("fractional", True, "wrong_type", "uint8"),
        ("fractional", True, "stride", "contiguous"),
        ("fractional", True, "wrong_axis", "1-D"),
        ("fractional", False, "", "emit_class_mass"),
        ("sample", True, "", "fractional"),
    ],
)
def test_unit_group_refusals_precede_consuming_the_partition(mode, emit, bad, match):
    parts, loci, sizes, nt, _, gdna, _ = _multi_locus_fixture()
    groups = np.zeros(sum(sizes), dtype=np.uint8)
    if bad == "invalid":
        groups[-1] = 2
    elif bad == "short":
        groups = groups[:-1]
    elif bad == "long":
        groups = np.append(groups, np.uint8(1))
    elif bad == "wrong_type":
        groups = groups.astype(float)
    elif bad == "stride":
        groups = groups[::-1]
    elif bad == "wrong_axis":
        groups = groups[:, None]
    est = AbundanceEstimator(nt, em_config=EMConfig(assignment_mode=mode))
    with pytest.raises(ValueError, match=match):
        est.run_batch_locus_em_partitioned(
            parts,
            loci,
            gdna,
            emit_class_mass=emit,
            unit_group=groups,
            consume_coverage=True,
        )
    assert not est.em_counts.any()
    assert all(p.coverage_weights is not None for p in parts)
