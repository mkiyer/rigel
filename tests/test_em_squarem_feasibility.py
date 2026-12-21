"""SQUAREM step feasibility, strict support preservation, finiteness, and intergenic M bounds.

``em_squarem.h`` accelerates EM iterations along ``state0 + 2·step·r + step²·v``. A feasible step must:

1. Preserve strict support (``e > floor``, not ``>=``) for every locus component ``state2`` keeps live, so the
   accelerator can never kill a live component to the floor (e.g. MAP ``(.5,.5) -> (.25,.75) -> (.125,.875)``).
2. Reject any step where ``step`` or ``step²`` overflows, any extrapolated entry (live or dead) is non-finite, or the
   locus sum is non-finite or unnormalisable (including underflow of a live component under MAP renormalisation).
3. Keep any intergenic slot ``M`` (or ``M / N`` in MAP) finite and in ``[0, ig_upper]``, while allowing a legitimate
   ``M == 0.0`` even under VBEM where locus components keep ``VBEM_SQUAREM_PRIOR_FLOOR``.
4. Roll back the entire candidate vector to ``state2`` whenever a non-finite entry occurs, rather than zeroing
   individual live entries to the floor.
5. Keep useful large jumps while preserving exact objective monotonicity (VBEM ELBO / MAP log-posterior) and
   using component-wise safe floor projection so a single dying transcript cannot stall a mega-locus.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from _em_harness import em_partition

from rigel._em_impl import testing as em_test
from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator, TranscriptGeometry

VBEM_FLOOR = em_test.VBEM_SQUAREM_PRIOR_FLOOR


def _rv(state0, state1, state2):
    s0 = np.asarray(state0, dtype=np.float64)
    s1 = np.asarray(state1, dtype=np.float64)
    s2 = np.asarray(state2, dtype=np.float64)
    r = s1 - s0
    v = (s2 - s1) - r
    return s0, r, v, s2


def _extrap(s0, r, v, step):
    return s0 + 2.0 * step * r + (step * step) * v


# ── 1. Strict support preservation ───────────────────────────────────────────────────────────────


@pytest.mark.parametrize("vbem", [True, False])
@pytest.mark.parametrize("death", [1, 2])
def test_plain_step_sets_support_for_the_jump(vbem, death):
    """A component removed during either plain step cannot affect extrapolation of the survivors."""
    floor = VBEM_FLOOR if vbem else 0.0
    # The remaining two components contract by a factor 7/8, giving step 8.
    states = np.array([[0.75, 0.25], [0.71875, 0.28125], [0.69140625, 0.30859375]])
    live, step = em_test.extrapolate(*states, vbem)
    assert step == pytest.approx(8.0)
    lost = np.array([0.25, 0.03125 if death == 2 else floor, floor])
    augmented = np.column_stack([lost, states])
    jump, actual = em_test.extrapolate(*augmented, vbem)
    assert actual == step
    assert jump[0] == floor
    np.testing.assert_array_equal(jump[1:], live)
    if death == 1:
        assert _extrap(*_rv(*augmented)[:3], step)[0] == pytest.approx(0.25 * (step - 1) ** 2)


@pytest.mark.parametrize("vbem", [True, False])
def test_zero_intergenic_count_is_not_a_dead_component(vbem):
    # All three states have a live transcript. An acceleration past M=0 must backtrack.
    states = np.array([[1.0, 1.0], [1.0, 0.375], [1.0, 0.0]])
    candidate, step = em_test.extrapolate(*states, vbem, n_all=1.0)
    assert step == 1
    np.testing.assert_array_equal(candidate, states[2])


@pytest.mark.parametrize("scale", [1.0, 1e160, 1e-170])
def test_s3_uses_norm_ratio_at_any_count_scale(scale):
    # r = (2, 1), v = (-1, 0). S3 gives ||r||_2 / ||v||_2 = sqrt(5) without overflow or underflow.
    states = np.array([[4, 4], [6, 5], [7, 6]], dtype=np.float64) * scale
    candidate, step = em_test.extrapolate(*states, vbem=True)
    assert step == pytest.approx(math.sqrt(5.0))
    assert np.isfinite(candidate).all()
    np.testing.assert_allclose(candidate / scale, [4 + 4 * step - step * step, 4 + 2 * step])


def test_s3_clamps_large_curvature_to_plain_double_step():
    # r = (1, 0), v = (-2, 0) => ||r||_2 < ||v||_2 => S3 must clamp step to 1.0 (plain double step).
    states = np.array([[4.0, 4.0], [5.0, 4.0], [4.0, 4.0]], dtype=np.float64)
    candidate, step = em_test.extrapolate(*states, vbem=True)
    assert step == 1.0
    np.testing.assert_array_equal(candidate, states[2])


def test_component_wise_safe_floor_projection_avoids_mega_locus_stall():
    """One linearly dying transcript alongside 500 slowly contracting transcripts must not collapse
    the global step to ~1.007; the dying component is safely projected strictly above floor while
    all remaining components retain the full accelerated step."""
    n = 501
    s0 = np.full(n, 100.0, dtype=np.float64)
    s1 = np.full(n, 99.0, dtype=np.float64)
    s2 = np.full(n, 98.05, dtype=np.float64)  # r = -1, v = +0.05 => S3 = 20.0
    # Component 0 is tiny and shrinking linearly: s0=2e-6, s1=1.0005e-6, s2=1e-9 => crosses floor for step > ~1.001
    s0[0], s1[0], s2[0] = 2e-6, 1.0005e-6, 1e-9
    candidate, step = em_test.extrapolate(s0, s1, s2, vbem=True)
    # Direct component-wise projection preserves the full step (~20) instead of collapsing to ~1.001
    assert step == pytest.approx(20.0, rel=1e-3)
    assert candidate[0] == pytest.approx(0.5 * s2[0])
    assert candidate[0] > VBEM_FLOOR
    assert np.all(candidate[1:] < s2[1:])


def test_large_synthetic_locus_dying_transcript_and_ridge_converges_fast_and_thread_invariant():
    """End-to-end VBEM on a large synthetic locus with a dying transcript and a slow ridge:
    converges rapidly with high step_scale_mean, preserves dead/live support, and is bit-identical across 1t vs 4t."""
    n_ridge = 60
    n_t = n_ridge + 1  # component 0 dies; 1..60 form 30 slow-ridge pairs
    offsets = [0]
    t_idx: list[int] = []
    lls: list[float] = []
    covs: list[float] = []
    cols: list[int] = []
    g_ex: list[int] = []
    g_ll: list[float] = []
    ig_ll: list[float] = []
    # Component 0 competes weakly with component 1 and dies out
    for _ in range(20):
        t_idx.extend([0, 1])
        lls.extend([-3.0, 0.0])
        covs.extend([0.05, 1.0])
        cols.extend([0, 0])
        offsets.append(len(t_idx))
        g_ex.append(1)
        g_ll.append(-np.inf)
        ig_ll.append(-np.inf)
    # 30 coupled isoform pairs with near-equal likelihoods (classic slow EM ridge)
    for p in range(30):
        a, b = 1 + 2 * p, 2 + 2 * p
        for _ in range(40):
            t_idx.extend([a, b])
            lls.extend([0.0, -0.02])
            covs.extend([1.0, 1.0])
            cols.extend([0, 0])
            offsets.append(len(t_idx))
            g_ex.append(1)
            g_ll.append(-np.inf)
            ig_ll.append(-np.inf)
    lengths = np.full(n_t, 1000.0)
    lengths[0] = 950.0
    part = em_partition(
        offsets=np.array(offsets, dtype=np.int64),
        t_indices=np.array(t_idx, dtype=np.int32),
        log_liks=np.array(lls, dtype=np.float32),
        coverage_weights=np.array(covs, dtype=np.float32),
        count_cols=np.array(cols, dtype=np.uint8),
        gdna_excluded=np.array(g_ex, dtype=np.uint8),
        gdna_log_liks=np.array(g_ll, dtype=np.float32),
        intergenic_log_liks=np.array(ig_ll, dtype=np.float32),
    )

    def run(threads: int):
        est = AbundanceEstimator(
            n_t,
            geometry=TranscriptGeometry(effective_lengths=lengths, effective_lengths_em=lengths),
            em_config=EMConfig(
                mode="vbem",
                assignment_mode="fractional",
                iterations=1000,
                convergence_delta=1e-8,
                n_threads=threads,
            ),
        )
        est.unambig_counts[1::2, 0] = 1.0
        est.unambig_counts[2::2, 0] = 1.0
        est.run_batch_locus_em_partitioned(
            [part],
            [np.arange(n_t, dtype=np.int32)],
            np.array([0.0]),
            rna_prior_count=np.array([10.0]),
            gdna_eff_len=np.array([1000.0]),
            emit_locus_stats=True,
        )
        return est.em_counts.copy(), est.locus_stats[0]

    c1, st1 = run(1)
    c4, st4 = run(4)
    np.testing.assert_array_equal(c1, c4)
    assert st1["squarem_stop_reason"] == "tolerance"
    assert st1["squarem_iterations"] == st4["squarem_iterations"]
    assert st1["squarem_step_scale_mean"] > 1.5
    assert st1["squarem_rejected_count"] <= st1["squarem_iterations"] * 0.25
    assert st1["squarem_nonfinite_count"] == 0
    assert c1[0].sum() == 0.0


@pytest.mark.parametrize("mode", ["vbem", "map"])
def test_elbo_safeguard_converges_cleanly_on_grouped_prior_loci(mode):
    """Frozen real loci with strong evidence-proportional grouped RNA priors (locus303, locus751,
    locus803) converge rapidly under S1 + exact scaled objective safeguard with near-zero rejections."""
    for loc in ("locus303", "locus751", "locus803"):
        fx = dict(np.load(Path(__file__).parent / "data" / "em_start" / f"g00_ss099_on_{loc}.npz"))
        n_t = int(fx["t_eff_len_em"].size)
        est = AbundanceEstimator(
            n_t,
            geometry=TranscriptGeometry(
                effective_lengths=np.maximum(fx["t_eff_len_em"], 1.0),
                effective_lengths_em=fx["t_eff_len_em"],
            ),
            em_config=EMConfig(
                mode=mode,
                assignment_mode="fractional",
                iterations=1000,
                convergence_delta=1e-9,
                n_threads=1,
            ),
        )
        est.unambig_counts[:] = fx["unambig"]
        est.run_batch_locus_em_partitioned(
            [
                em_partition(
                    offsets=fx["offsets"],
                    t_indices=fx["t_indices"],
                    log_liks=fx["log_liks"],
                    coverage_weights=fx["coverage_weights"],
                    count_cols=fx["count_cols"],
                    gdna_excluded=fx["gdna_excluded"],
                    gdna_log_liks=fx["gdna_log_liks"],
                    intergenic_log_liks=np.full(len(fx["offsets"]) - 1, -np.inf, dtype=np.float32),
                )
            ],
            [np.arange(n_t, dtype=np.int32)],
            np.array([float(fx["gdna_prior"])]),
            rna_prior_count=np.array([float(fx["rna_prior"])]),
            gdna_eff_len=np.array([float(fx["gdna_eff_len"])]),
            emit_locus_stats=True,
        )
        st = est.locus_stats[0]
        assert st["squarem_stop_reason"] == "tolerance", f"{loc} ({mode}) did not converge"
        assert st["squarem_rejected_count"] <= 2, f"{loc} ({mode}) had excessive rejections: {st}"
        assert st["squarem_nonfinite_count"] == 0
        assert st["em_fixed_point_residual"] < 1e-9


def test_roundoff_sized_curvature_cannot_set_unbounded_step():
    states = np.array([[1.0], [2.0], [np.nextafter(3.0, 2.0)]])
    candidate, step = em_test.extrapolate(*states, vbem=True)
    assert step == 2048.0
    assert 1.0 < candidate[0] <= 1.0 + 2 * step


def test_zero_curvature_uses_plain_double_step():
    states = np.array([[1.0, 2.0], [1.25, 1.75], [1.50, 1.50]])
    candidate, step = em_test.extrapolate(*states, vbem=True)
    np.testing.assert_array_equal(candidate, states[2])
    assert step == 1.0


def test_map_geometric_decay_preserves_strict_support():
    """Successive MAP states (.5,.5) -> (.25,.75) -> (.125,.875) give unconstrained step = 2.0, which lands
    on (0, 1) and kills live component 0 if equality to the floor is accepted."""
    s0, r, v, s2 = _rv([0.5, 0.5], [0.25, 0.75], [0.125, 0.875])
    step_raw = float(-np.dot(r, v) / np.dot(v, v))
    assert step_raw == pytest.approx(2.0)

    step, backtracks = em_test.backtracked_squarem_step(
        step_raw, s0, r, v, s2, floor=0.0, normalise=True
    )
    assert backtracks == 1
    assert step == pytest.approx(1.5)
    e = _extrap(s0, r, v, step)
    assert np.all(np.isfinite(e))
    assert np.all(e > 0.0)
    np.testing.assert_allclose(e, [0.03125, 0.96875])


def test_vbem_live_component_landing_exactly_on_floor_is_rejected():
    """A live VBEM component (state2 > floor) landing bit-exactly on VBEM_SQUAREM_PRIOR_FLOOR must backtrack."""
    f = VBEM_FLOOR
    # Power-of-2 multiples of f avoid rounding: 2f + 2*2*(-0.5f) + 4*(0.25f) = 2f - 2f + f = f exactly,
    # while s2[0] = 2f - f + 0.25f = 1.25f > f.
    s0 = np.array([2.0 * f, 10.0], dtype=np.float64)
    r = np.array([-0.5 * f, 0.0], dtype=np.float64)
    v = np.array([0.25 * f, 0.0], dtype=np.float64)
    s2 = np.array([1.25 * f, 10.0], dtype=np.float64)
    assert _extrap(s0, r, v, 2.0)[0] == f

    step, backtracks = em_test.backtracked_squarem_step(2.0, s0, r, v, s2, floor=f)
    assert backtracks >= 1
    assert step < 2.0
    e = _extrap(s0, r, v, step)
    assert e[0] > f


# ── 2. +inf rejection, step^2 overflow, dead-entry finiteness, and normalisability ──────────────


def test_step_squared_overflow_to_pos_inf_is_rejected():
    """Finite step=1e200 overflows step*step to +inf; with v > 0 that produced e = +inf and was accepted."""
    s0 = np.array([0.5, 0.5], dtype=np.float64)
    r = np.array([0.0, 0.0], dtype=np.float64)
    v = np.array([1e-10, 1e-10], dtype=np.float64)
    s2 = np.array([0.5, 0.5], dtype=np.float64)

    step, backtracks = em_test.backtracked_squarem_step(
        1e200, s0, r, v, s2, floor=0.0, normalise=True
    )
    assert backtracks > 0
    assert math.isfinite(step)
    assert math.isfinite(step * step)
    e = _extrap(s0, r, v, step)
    assert np.all(np.isfinite(e))
    assert math.isfinite(float(e.sum()))


def test_entry_overflow_with_finite_step_squared_is_rejected():
    """step=1e150 has finite step^2=1e300, yet step^2 * v = +inf; must backtrack to a finite vector."""
    s0 = np.array([1.0, 1.0], dtype=np.float64)
    r = np.array([0.0, 0.0], dtype=np.float64)
    v = np.array([1e20, 1e20], dtype=np.float64)
    s2 = np.array([1.0, 1.0], dtype=np.float64)

    step, backtracks = em_test.backtracked_squarem_step(1e150, s0, r, v, s2, floor=VBEM_FLOOR)
    assert backtracks > 0
    e = _extrap(s0, r, v, step)
    assert np.all(np.isfinite(e))
    assert math.isfinite(float(e.sum()))


def test_pos_inf_step_is_rejected_to_plain_double_step():
    """Passing step=+inf directly with positive r and v (avoiding inf*0=NaN) must return 1.0, not +inf."""
    s0 = np.array([0.5, 0.5], dtype=np.float64)
    r = np.array([1.0, 1.0], dtype=np.float64)
    v = np.array([1.0, 1.0], dtype=np.float64)
    s2 = np.array([0.5, 0.5], dtype=np.float64)

    step, backtracks = em_test.backtracked_squarem_step(
        math.inf, s0, r, v, s2, floor=0.0, normalise=True
    )
    assert step == 1.0
    assert backtracks == 1


def test_dead_component_overflowing_to_pos_inf_is_rejected():
    """Even when state2[0] == floor (dead), an extrapolated +inf in slot 0 must force backtracking."""
    s0 = np.array([0.0, 1.0], dtype=np.float64)
    r = np.array([0.0, 0.0], dtype=np.float64)
    v = np.array([1e20, 0.0], dtype=np.float64)
    s2 = np.array([0.0, 1.0], dtype=np.float64)

    step, backtracks = em_test.backtracked_squarem_step(
        1e150, s0, r, v, s2, floor=0.0, normalise=True
    )
    assert backtracks > 0
    e = _extrap(s0, r, v, step)
    assert np.all(np.isfinite(e))


def test_locus_sum_overflow_to_pos_inf_is_rejected():
    """Each entry is finite (~1e308), yet their sum overflows to +inf; must backtrack to a normalisable sum."""
    s0 = np.array([1.0, 1.0], dtype=np.float64)
    r = np.array([0.0, 0.0], dtype=np.float64)
    v = np.array([2.5e307, 2.5e307], dtype=np.float64)
    s2 = np.array([1.0, 1.0], dtype=np.float64)

    # At step=2.0: e = [1e308, 1e308], each finite (< DBL_MAX ~1.797e308), but e.sum() = 2e308 = +inf.
    step, backtracks = em_test.backtracked_squarem_step(
        2.0, s0, r, v, s2, floor=0.0, normalise=True
    )
    assert backtracks >= 1
    assert step < 2.0
    e = _extrap(s0, r, v, step)
    assert np.all(np.isfinite(e))
    assert math.isfinite(float(e.sum()))


def test_map_renormalisation_underflow_killing_live_component_is_rejected():
    """If live e[0] is tiny and e[1] is huge so e[0] / (e[0] + e[1]) underflows to 0.0, MAP must backtrack."""
    s0, r, v, s2 = _rv([1e-300, 0.5], [1e-300, 0.625], [1e-300, 1.0])
    # At step=1e15: e = [1e-300, ~2.5e29], both finite and > 0, sum finite,
    # yet e[0] * (1.0 / e.sum()) = 4e-330 -> 0.0!
    e_raw = _extrap(s0, r, v, 1e15)
    assert e_raw[0] * (1.0 / float(e_raw.sum())) == 0.0

    step, backtracks = em_test.backtracked_squarem_step(
        1e15, s0, r, v, s2, floor=0.0, normalise=True
    )
    assert backtracks >= 1
    e = s2 if step == 1.0 else _extrap(s0, r, v, step)
    normed = e * (1.0 / float(e.sum()))
    assert normed[0] > 0.0


# ── 3. Intergenic slot M bounds ──────────────────────────────────────────────────────────────────


def test_intergenic_vbem_exceeding_n_all_is_rejected():
    """In VBEM, the intergenic data count M must stay <= N (ig_upper)."""
    # s0[2]=50, s1[2]=70, s2[2]=95 -> r[2]=20, v[2]=5 -> at step=2.0, e[2] = 50 + 80 + 20 = 150 > 100
    s0, r, v, s2 = _rv([10.0, 10.0, 50.0], [10.0, 10.0, 70.0], [10.0, 10.0, 95.0])
    step, backtracks = em_test.backtracked_squarem_step(
        2.0, s0, r, v, s2, floor=VBEM_FLOOR, ig_idx=2, ig_upper=100.0
    )
    assert backtracks >= 1
    e = _extrap(s0, r, v, step)
    assert 0.0 <= e[2] <= 100.0


def test_intergenic_map_exceeding_one_is_rejected():
    """In MAP, the intergenic fraction M / N must stay <= 1.0."""
    s0, r, v, s2 = _rv([0.5, 0.5, 0.5], [0.5, 0.5, 0.7], [0.5, 0.5, 0.95])
    step, backtracks = em_test.backtracked_squarem_step(
        2.0, s0, r, v, s2, floor=0.0, ig_idx=2, ig_upper=1.0, normalise=True
    )
    assert backtracks >= 1
    e = _extrap(s0, r, v, step)
    assert 0.0 <= e[2] <= 1.0


def test_intergenic_below_zero_is_rejected_even_when_state2_is_zero():
    """In MAP, state2[ig_idx] == 0.0 must still guard against extrapolating M / N < 0."""
    # s0[2]=0.4, s1[2]=0.2, s2[2]=0.0 -> r[2]=-0.2, v[2]=0.0 -> any step > 1 gives e[2] < 0
    s0, r, v, s2 = _rv([0.5, 0.5, 0.4], [0.5, 0.5, 0.2], [0.5, 0.5, 0.0])
    step, backtracks = em_test.backtracked_squarem_step(
        2.0, s0, r, v, s2, floor=0.0, ig_idx=2, ig_upper=1.0, normalise=True
    )
    assert backtracks >= 1
    assert step == 1.0


def test_intergenic_legitimate_zero_is_accepted_in_vbem_and_map():
    """A legitimate M == 0.0 (all fragments intergenic) is accepted without backtracking in both VBEM and MAP."""
    # VBEM: s0[2]=4, s1[2]=2, s2[2]=1 -> r[2]=-2, v[2]=1 -> at step=2.0, e[2] = 0.0
    s0, r, v, s2 = _rv([10.0, 10.0, 4.0], [10.0, 10.0, 2.0], [10.0, 10.0, 1.0])
    step_v, bt_v = em_test.backtracked_squarem_step(
        2.0, s0, r, v, s2, floor=VBEM_FLOOR, ig_idx=2, ig_upper=100.0
    )
    assert bt_v == 0
    assert step_v == pytest.approx(2.0)
    assert _extrap(s0, r, v, step_v)[2] == 0.0

    # MAP: s0[2]=0.4, s1[2]=0.2, s2[2]=0.1 -> at step=2.0, e[2] = 0.0
    s0m, rm, vm, s2m = _rv([0.5, 0.5, 0.4], [0.5, 0.5, 0.2], [0.5, 0.5, 0.1])
    step_m, bt_m = em_test.backtracked_squarem_step(
        2.0, s0m, rm, vm, s2m, floor=0.0, ig_idx=2, ig_upper=1.0, normalise=True
    )
    assert bt_m == 0
    assert step_m == pytest.approx(2.0)
    assert _extrap(s0m, rm, vm, step_m)[2] == 0.0


# ── 4. Full-candidate rollback on non-finite ─────────────────────────────────────────────────────


@pytest.mark.parametrize("bad", [math.nan, math.inf, -math.inf])
def test_nonfinite_entry_rolls_back_entire_candidate_to_fallback(bad):
    """Any non-finite entry rolls the entire candidate vector back to fallback (state2), never zeroing one slot."""
    candidate = np.array([0.4, bad, 0.6], dtype=np.float64)
    fallback = np.array([0.3, 0.3, 0.4], dtype=np.float64)
    out, nonfinite = em_test.clamp_or_rollback(candidate, fallback, n_locus=3, floor=0.0)
    assert nonfinite == 1
    np.testing.assert_array_equal(out, fallback)


def test_nonfinite_intergenic_slot_rolls_back_entire_candidate():
    """A non-finite intergenic slot rolls the entire candidate back to fallback."""
    candidate = np.array([12.0, 8.0, math.nan], dtype=np.float64)
    fallback = np.array([10.0, 10.0, 5.0], dtype=np.float64)
    out, nonfinite = em_test.clamp_or_rollback(candidate, fallback, n_locus=2, floor=VBEM_FLOOR)
    assert nonfinite == 1
    np.testing.assert_array_equal(out, fallback)


def test_clamp_or_rollback_preserves_zero_intergenic_slot_in_vbem():
    """In VBEM, dead locus entries clamp to VBEM_SQUAREM_PRIOR_FLOOR while a legitimate M == 0.0 stays 0.0."""
    candidate = np.array([10.0, 0.0, 0.0], dtype=np.float64)
    fallback = np.array([10.0, VBEM_FLOOR, 1.0], dtype=np.float64)
    out, nonfinite = em_test.clamp_or_rollback(candidate, fallback, n_locus=2, floor=VBEM_FLOOR)
    assert nonfinite == 0
    assert out[0] == 10.0
    assert out[1] == VBEM_FLOOR
    assert out[2] == 0.0


def test_large_feasible_step_is_not_artificially_capped():
    """Legitimate large steps (e.g. ~130 on real loci) are accepted without artificial step-size capping."""
    # Gentle geometric drift along [0.6, 0.4]: at step = 200.0, e = [0.6 - 0.04 + 0.004, 0.4 + 0.04 - 0.004]
    s0 = np.array([0.6, 0.4], dtype=np.float64)
    r = np.array([-1e-4, 1e-4], dtype=np.float64)
    v = np.array([1e-7, -1e-7], dtype=np.float64)
    s2 = s0 + 2.0 * r + v

    step, backtracks = em_test.backtracked_squarem_step(
        200.0, s0, r, v, s2, floor=0.0, normalise=True
    )
    assert backtracks == 0
    assert step == pytest.approx(200.0)


# ── 5. MAP normalisation edge cases & VBEM non-finite convergence guard ──────────────────────────


def test_normalise_map_counts_handles_subnormal_and_overflowing_finite_sums():
    """normalise_map_counts normalises both subnormal totals (< 1/DBL_MAX) and overflowing finite sums,
    while leaving genuinely non-finite entries intact so rollback catches them."""
    # Subnormal total: 4e-310 < 1/DBL_MAX (~5.56e-309), where 1.0 / total overflows to +inf.
    sub = np.array([1e-310, 3e-310], dtype=np.float64)
    out_sub = em_test.normalise_map_counts(sub)
    np.testing.assert_allclose(out_sub, [0.25, 0.75], rtol=1e-12)
    assert float(out_sub.sum()) == pytest.approx(1.0)

    # Overflowing finite sum: each entry is finite, sum is +inf.
    big = np.array([1e308, 1e308], dtype=np.float64)
    out_big = em_test.normalise_map_counts(big)
    np.testing.assert_allclose(out_big, [0.5, 0.5], rtol=1e-12)
    assert float(out_big.sum()) == pytest.approx(1.0)

    # Genuinely non-finite entry stays non-finite (not silently normalised or zeroed).
    for bad in (math.nan, math.inf):
        arr = np.array([bad, 1.0], dtype=np.float64)
        out_bad = em_test.normalise_map_counts(arr)
        assert not math.isfinite(float(out_bad[0]))


@pytest.mark.parametrize(
    "before,after",
    [
        ([1e308, 1e308], [1.0, 1.0]),
        ([1.0, 1.0], [1e308, 1e308]),
        ([1.0, 1.0], [math.nan, 1.0]),
        ([1.0, 1.0], [math.inf, 1.0]),
    ],
)
def test_vbem_state_change_returns_inf_on_nonfinite_sum(before, after):
    """Non-finite VBEM locus sums must return +inf rather than 0.0 so convergence is never falsely declared."""
    delta = em_test.state_change(
        np.array(before, dtype=np.float64),
        np.array(after, dtype=np.float64),
        n_locus=2,
        vbem=True,
    )
    assert delta == math.inf


# ── 6. End-to-end caller-level EM tests ──────────────────────────────────────────────────────────


@pytest.mark.parametrize(
    "n,anchors,lengths,weight,death",
    [
        (200, 3, [1000, 1040, 300], 1e-5, 1),
        (100, 4, [1000, 1200, 300], 0.002, 2),
    ],
)
def test_vbem_preserves_plain_step_support_through_convergence(n, anchors, lengths, weight, death):
    """One ambiguous class with a short third transcript that receives very little warm mass.

    A jump that revives it can give it over 97% of the class even at a fixed point.
    Compare against plain digamma updates from the same seed, including the final
    fractional assignment, which uses the normalized state itself.
    """
    from scipy.special import digamma, softmax

    lengths = np.array(lengths, dtype=np.float64)
    direct = np.array([anchors, anchors, 0.0])
    coverage = np.array([1, 1, weight], dtype=np.float32)
    warm = coverage.astype(np.float64)
    alpha = direct + n * warm / warm.sum()
    for step in range(1, 10001):
        # No calibration prior. A zero has log weight -inf and receives no evidence.
        updated = direct + n * softmax(digamma(alpha) - np.log(lengths))
        if step <= 2:
            assert (updated[2] == 0) == (step >= death)
        change = np.abs(updated - alpha).sum()
        alpha = updated
        if change < 1e-12:
            break
    else:
        pytest.fail("ordinary VBEM did not converge")
    rates = alpha / lengths
    expected = n * rates / rates.sum()

    locus = em_partition(
        offsets=3 * np.arange(n + 1, dtype=np.int64),
        t_indices=np.tile(np.arange(3, dtype=np.int32), n),
        log_liks=np.zeros(n * 3, dtype=np.float32),
        coverage_weights=np.tile(coverage, n),
        count_cols=np.zeros(n * 3, dtype=np.uint8),
        gdna_excluded=np.ones(n, dtype=np.uint8),
        gdna_log_liks=np.full(n, -np.inf, dtype=np.float32),
        intergenic_log_liks=np.full(n, -np.inf, dtype=np.float32),
    )
    estimator = AbundanceEstimator(
        3,
        geometry=TranscriptGeometry(effective_lengths=lengths, effective_lengths_em=lengths),
        em_config=EMConfig(
            mode="vbem",
            assignment_mode="fractional",
            n_threads=1,
            iterations=10000,
            convergence_delta=1e-12,
        ),
    )
    estimator.unambig_counts[:, 0] = direct
    estimator.run_batch_locus_em_partitioned(
        [locus],
        [np.arange(3, dtype=np.int32)],
        np.zeros(1),
        rna_prior_count=np.zeros(1),
        gdna_eff_len=np.ones(1),
        emit_locus_stats=True,
    )
    stats = estimator.locus_stats[0]
    assert stats["squarem_stop_reason"] == "tolerance"
    assert stats["em_fixed_point_residual"] < 1e-11
    assert stats["squarem_step_scale_max"] > 2
    actual = estimator.em_counts.sum(axis=1)
    assert actual[2] == 0
    np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-10)


@pytest.mark.parametrize("mode", ["map", "vbem"])
def test_end_to_end_intergenic_locus_converges_cleanly_with_m_near_zero(mode):
    """An intergenic-dominated locus converges cleanly under both MAP and VBEM with bounded M and 0 nonfinite."""
    n_t = 2
    n_units = 20
    # Each unit has both transcripts and a strong intergenic placement (very high intergenic_rate).
    offsets = np.arange(0, 2 * n_units + 1, 2, dtype=np.int64)
    t_indices = np.tile(np.array([0, 1], dtype=np.int32), n_units)
    log_liks = np.full(2 * n_units, -5.0, dtype=np.float32)
    coverage_weights = np.ones(2 * n_units, dtype=np.float32)
    count_cols = np.zeros(2 * n_units, dtype=np.uint8)
    gdna_excluded = np.zeros(n_units, dtype=np.uint8)
    gdna_log_liks = np.full(n_units, -5.0, dtype=np.float32)
    intergenic_log_liks = np.zeros(n_units, dtype=np.float32)

    geometry = TranscriptGeometry(
        effective_lengths=np.array([1000.0, 1000.0]),
        effective_lengths_em=np.array([1000.0, 1000.0]),
    )
    config = EMConfig(
        mode=mode,
        assignment_mode="fractional",
        iterations=2000,
        convergence_delta=1e-9,
        n_threads=1,
    )
    est = AbundanceEstimator(n_t, geometry=geometry, em_config=config)
    gdna, _, _ = est.run_batch_locus_em_partitioned(
        [
            em_partition(
                offsets=offsets,
                t_indices=t_indices,
                log_liks=log_liks,
                coverage_weights=coverage_weights,
                count_cols=count_cols,
                gdna_excluded=gdna_excluded,
                gdna_log_liks=gdna_log_liks,
                intergenic_log_liks=intergenic_log_liks,
            )
        ],
        [np.arange(n_t, dtype=np.int32)],
        np.array([0.0]),
        rna_prior_count=np.array([0.0]),
        gdna_eff_len=np.array([1000.0]),
        emit_locus_stats=True,
        intergenic_rate=10.0,
    )
    st = est.locus_stats[0]
    assert st["squarem_nonfinite_count"] == 0
    assert st["squarem_grouped_stabilization_fail_count"] == 0
    total_mass = float(est.em_counts.sum() + gdna + est.gdna_intergenic_em_count)
    assert total_mass == pytest.approx(float(n_units), abs=1e-6)
    assert est.gdna_intergenic_em_count > 19.0


@pytest.mark.parametrize("mode", ["map", "vbem"])
def test_end_to_end_intergenic_locus_exercises_backtracking(mode):
    """A competing locus with an active intergenic term exercises SQUAREM backtracking cleanly under MAP and VBEM."""
    n_t = 3
    offsets = [0]
    t_idx: list[int] = []
    lls: list[float] = []
    covs: list[float] = []
    cols: list[int] = []
    g_ex: list[int] = []
    g_ll: list[float] = []
    ig_ll: list[float] = []
    for _ in range(40):
        t_idx.extend([0, 1, 2])
        lls.extend([-1.0, -1.0, -1.0])
        covs.extend([1.0, 20.0, 20.0])
        cols.extend([0, 0, 0])
        offsets.append(len(t_idx))
        g_ex.append(0)
        g_ll.append(-1.5)
        ig_ll.append(-1.2)
    for _ in range(30):
        t_idx.extend([0])
        lls.extend([-0.5])
        covs.extend([1.0])
        cols.extend([0])
        offsets.append(len(t_idx))
        g_ex.append(1)
        g_ll.append(-np.inf)
        ig_ll.append(-1.0)
    n_units = len(g_ex)

    est = AbundanceEstimator(
        n_t,
        geometry=TranscriptGeometry(
            effective_lengths=np.array([200.0, 2000.0, 5000.0]),
            effective_lengths_em=np.array([200.0, 2000.0, 5000.0]),
        ),
        em_config=EMConfig(
            mode=mode,
            assignment_mode="fractional",
            iterations=5000,
            convergence_delta=1e-9,
            n_threads=1,
        ),
    )
    gdna, _, _ = est.run_batch_locus_em_partitioned(
        [
            em_partition(
                offsets=np.array(offsets, dtype=np.int64),
                t_indices=np.array(t_idx, dtype=np.int32),
                log_liks=np.array(lls, dtype=np.float32),
                coverage_weights=np.array(covs, dtype=np.float32),
                count_cols=np.array(cols, dtype=np.uint8),
                gdna_excluded=np.array(g_ex, dtype=np.uint8),
                gdna_log_liks=np.array(g_ll, dtype=np.float32),
                intergenic_log_liks=np.array(ig_ll, dtype=np.float32),
            )
        ],
        [np.arange(n_t, dtype=np.int32)],
        np.array([2.0]),
        rna_prior_count=np.array([2.0]),
        gdna_eff_len=np.array([10000.0]),
        emit_locus_stats=True,
        intergenic_rate=0.05,
    )
    st = est.locus_stats[0]
    assert st["squarem_stop_reason"] == "tolerance"
    assert st["squarem_step_scale_max"] > 1.0
    assert st["squarem_nonfinite_count"] == 0
    assert st["squarem_grouped_stabilization_fail_count"] == 0
    assert 0.0 < est.gdna_intergenic_em_count < float(n_units)
    total_mass = float(est.em_counts.sum() + gdna + est.gdna_intergenic_em_count)
    assert total_mass == pytest.approx(float(n_units), abs=1e-6)


def test_elbo_safeguard_exercises_backtracking_on_curved_grouped_prior_loci():
    """Curved real loci with strong grouped priors (locus751, locus803) trigger the exact
    objective monotonicity safeguard's step halving while still converging cleanly to <1e-9."""
    total_bt = 0
    for loc in ("locus751", "locus803"):
        fx = dict(np.load(Path(__file__).parent / "data" / "em_start" / f"g00_ss099_on_{loc}.npz"))
        n_t = int(fx["t_eff_len_em"].size)
        est = AbundanceEstimator(
            n_t,
            geometry=TranscriptGeometry(
                effective_lengths=np.maximum(fx["t_eff_len_em"], 1.0),
                effective_lengths_em=fx["t_eff_len_em"],
            ),
            em_config=EMConfig(
                mode="vbem",
                assignment_mode="fractional",
                iterations=1000,
                convergence_delta=1e-9,
                n_threads=1,
            ),
        )
        est.unambig_counts[:] = fx["unambig"]
        est.run_batch_locus_em_partitioned(
            [
                em_partition(
                    offsets=fx["offsets"],
                    t_indices=fx["t_indices"],
                    log_liks=fx["log_liks"],
                    coverage_weights=fx["coverage_weights"],
                    count_cols=fx["count_cols"],
                    gdna_excluded=fx["gdna_excluded"],
                    gdna_log_liks=fx["gdna_log_liks"],
                    intergenic_log_liks=np.full(len(fx["offsets"]) - 1, -np.inf, dtype=np.float32),
                )
            ],
            [np.arange(n_t, dtype=np.int32)],
            np.array([float(fx["gdna_prior"])]),
            rna_prior_count=np.array([float(fx["rna_prior"])]),
            gdna_eff_len=np.array([float(fx["gdna_eff_len"])]),
            emit_locus_stats=True,
        )
        st = est.locus_stats[0]
        assert st["squarem_stop_reason"] == "tolerance"
        assert st["em_fixed_point_residual"] < 1e-9
        total_bt += int(st["squarem_backtrack_count"])
    assert total_bt > 0


def test_end_to_end_map_tiny_total_near_exp_cutoff():
    """An intergenic-dominated MAP locus with k=6 transcripts near EXP_CUTOFF (-708) and zero prior
    converges cleanly with finite normalised shares and conserved mass."""
    n_t = 6
    n_units = 4
    offsets = np.arange(0, n_t * n_units + 1, n_t, dtype=np.int64)
    t_indices = np.tile(np.arange(n_t, dtype=np.int32), n_units)
    # Near fast_exp's -708.0 cutoff relative to the intergenic term at 0.0
    log_liks = np.full(n_t * n_units, -706.0, dtype=np.float32)
    coverage_weights = np.ones(n_t * n_units, dtype=np.float32)
    count_cols = np.zeros(n_t * n_units, dtype=np.uint8)
    gdna_excluded = np.ones(n_units, dtype=np.uint8)
    gdna_log_liks = np.full(n_units, -np.inf, dtype=np.float32)
    intergenic_log_liks = np.zeros(n_units, dtype=np.float32)

    est = AbundanceEstimator(
        n_t,
        geometry=TranscriptGeometry(
            effective_lengths=np.ones(n_t),
            effective_lengths_em=np.ones(n_t),
        ),
        em_config=EMConfig(
            mode="map",
            assignment_mode="fractional",
            iterations=1000,
            convergence_delta=1e-9,
            n_threads=1,
        ),
    )
    gdna, _, _ = est.run_batch_locus_em_partitioned(
        [
            em_partition(
                offsets=offsets,
                t_indices=t_indices,
                log_liks=log_liks,
                coverage_weights=coverage_weights,
                count_cols=count_cols,
                gdna_excluded=gdna_excluded,
                gdna_log_liks=gdna_log_liks,
                intergenic_log_liks=intergenic_log_liks,
            )
        ],
        [np.arange(n_t, dtype=np.int32)],
        np.array([0.0]),
        rna_prior_count=np.array([0.0]),
        gdna_eff_len=np.array([1.0]),
        emit_locus_stats=True,
        intergenic_rate=1.0,
    )
    st = est.locus_stats[0]
    assert st["squarem_nonfinite_count"] == 0
    assert st["squarem_grouped_stabilization_fail_count"] == 0
    assert np.all(np.isfinite(est.em_counts))
    total_mass = float(est.em_counts.sum() + gdna + est.gdna_intergenic_em_count)
    assert total_mass == pytest.approx(float(n_units), abs=1e-6)
    assert est.gdna_intergenic_em_count == pytest.approx(float(n_units), abs=1e-6)


def test_frozen_locus_751_map_retains_large_bounded_steps():
    """Frozen locus 751 (MAP) still accepts legitimate large steps (> 100) with zero non-finite events."""
    fx = dict(np.load(Path(__file__).parent / "data" / "em_start" / "g00_ss099_on_locus751.npz"))
    n_t = int(fx["t_eff_len_em"].size)
    est = AbundanceEstimator(
        n_t,
        geometry=TranscriptGeometry(
            effective_lengths=np.maximum(fx["t_eff_len_em"], 1.0),
            effective_lengths_em=fx["t_eff_len_em"],
        ),
        em_config=EMConfig(
            mode="map",
            assignment_mode="fractional",
            iterations=10000,
            convergence_delta=1e-9,
            n_threads=1,
        ),
    )
    est.unambig_counts[:] = fx["unambig"]
    gdna, _, _ = est.run_batch_locus_em_partitioned(
        [
            em_partition(
                offsets=fx["offsets"],
                t_indices=fx["t_indices"],
                log_liks=fx["log_liks"],
                coverage_weights=fx["coverage_weights"],
                count_cols=fx["count_cols"],
                gdna_excluded=fx["gdna_excluded"],
                gdna_log_liks=fx["gdna_log_liks"],
                intergenic_log_liks=np.full(len(fx["offsets"]) - 1, -np.inf, dtype=np.float32),
            )
        ],
        [np.arange(n_t, dtype=np.int32)],
        np.array([float(fx["gdna_prior"])]),
        rna_prior_count=np.array([float(fx["rna_prior"])]),
        gdna_eff_len=np.array([float(fx["gdna_eff_len"])]),
        emit_locus_stats=True,
    )
    st = est.locus_stats[0]
    assert 100.0 < st["squarem_step_scale_max"] <= 256.0
    assert st["squarem_nonfinite_count"] == 0
    assert st["squarem_grouped_stabilization_fail_count"] == 0
    assert float(est.em_counts.sum() + gdna) == pytest.approx(757.0, abs=1e-6)
