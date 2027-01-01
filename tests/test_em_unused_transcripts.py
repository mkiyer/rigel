"""Adding unused transcripts to a locus must not revive dead components or move any count.

Under VBEM, a component with zero support sits at the solver's floor (``VBEM_SQUAREM_PRIOR_FLOOR = 1e-300``).
When ``apply_grouped_prior_update`` summed carried states without filtering at the floor, one dead RNA
component summed to ``1e-300 <= EM_LOG_EPSILON`` and stayed dead, whereas two or more dead RNA components
summed to ``k * 1e-300 > EM_LOG_EPSILON`` and revived the whole RNA pool with ``rna_prior``. Adding a single
unused transcript to the locus therefore moved ``t0`` from 0.0 to 7.4 fragments on the 30-unit equal-likelihood
fixture below.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import digamma

from _em_harness import em_partition

from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator, TranscriptGeometry


def _equal_likelihood_locus(n_units: int, warm: float):
    """``n_units`` identical units, each with ``t0`` and gDNA at equal log-likelihood 0.0."""
    return em_partition(
        offsets=np.arange(n_units + 1, dtype=np.int64),
        t_indices=np.zeros(n_units, dtype=np.int32),
        log_liks=np.zeros(n_units, dtype=np.float32),
        coverage_weights=np.full(n_units, warm, dtype=np.float32),
        count_cols=np.zeros(n_units, dtype=np.uint8),
        gdna_excluded=np.zeros(n_units, dtype=np.uint8),
        gdna_log_liks=np.zeros(n_units, dtype=np.float32),
        intergenic_log_liks=np.full(n_units, -np.inf, dtype=np.float32),
    )


def _solve(
    n_transcripts: int,
    *,
    warm: float,
    mode: str = "vbem",
    assignment_mode: str = "fractional",
    gdna_prior: float = 30.0,
    rna_prior: float = 10.0,
    rna_prior_weight: np.ndarray | None = None,
    n_units: int = 30,
):
    locus = _equal_likelihood_locus(n_units, warm)
    est = AbundanceEstimator(
        n_transcripts,
        em_config=EMConfig(
            mode=mode,
            assignment_mode=assignment_mode,
            n_threads=1,
            seed=7,
        ),
    )
    total_gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
        [locus],
        [np.arange(n_transcripts, dtype=np.int32)],
        np.array([gdna_prior], dtype=np.float64),
        rna_prior_count=np.array([rna_prior], dtype=np.float64),
        rna_prior_weight=rna_prior_weight,
    )
    counts = est.em_counts.sum(axis=1)
    assert counts.sum() + total_gdna == pytest.approx(float(n_units), rel=1e-12, abs=1e-12)
    assert locus_rna[0] == pytest.approx(float(counts.sum()), rel=1e-12, abs=1e-12)
    assert locus_gdna[0] == pytest.approx(float(total_gdna), rel=1e-12, abs=1e-12)
    return counts, float(total_gdna)


@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_vbem_zero_warm_start_is_invariant_to_unused_transcripts(assignment_mode):
    """Under VBEM with zero RNA warm start, ``t0`` starts at the floor and must stay dead whether the locus
    holds 1, 2, or 5 transcripts, in both fractional and sample assignment modes."""
    for n_transcripts in (1, 2, 5):
        counts, gdna = _solve(
            n_transcripts,
            warm=0.0,
            mode="vbem",
            assignment_mode=assignment_mode,
        )
        assert counts[0] == 0.0, (
            f"vbem/{assignment_mode} n_t={n_transcripts}: dead t0 was revived to {counts[0]}"
        )
        assert np.all(counts[1:] == 0.0)
        assert gdna == pytest.approx(30.0, rel=1e-12, abs=1e-12)


@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_map_zero_warm_start_preserves_behavior_and_is_invariant_to_unused_transcripts(
    assignment_mode,
):
    """Under MAP, the supported transcript gets a start even at zero coverage. The grouped
    prior fixes its 1/4 share. An unused transcript has no viable row and gets no start."""
    base_counts, base_gdna = _solve(1, warm=0.0, mode="map", assignment_mode=assignment_mode)
    if assignment_mode == "fractional":
        assert base_counts[0] == pytest.approx(7.5, rel=1e-9)
    else:
        assert base_counts[0] == pytest.approx(7.0, abs=1e-12)

    for n_transcripts in (2, 5):
        counts, gdna = _solve(
            n_transcripts,
            warm=0.0,
            mode="map",
            assignment_mode=assignment_mode,
        )
        assert counts[0] == pytest.approx(base_counts[0], rel=1e-12, abs=1e-12)
        assert gdna == pytest.approx(base_gdna, rel=1e-12, abs=1e-12)
        assert np.all(counts[1:] == 0.0)


@pytest.mark.parametrize("mode", ["vbem", "map"])
@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_positive_warm_start_is_invariant_to_unused_transcripts(mode, assignment_mode):
    """With positive RNA warm start, ``t0`` and gDNA must be invariant to adding unused transcripts, and every
    unused transcript must receive exactly zero mass."""
    base_counts, base_gdna = _solve(1, warm=1.0, mode=mode, assignment_mode=assignment_mode)
    assert base_counts[0] > 0.0
    if mode == "vbem" and assignment_mode == "fractional":
        # nothing but the priors, 10 and 30, distinguishes the transcript from gDNA: of the 30 units it holds the x at
        # which the odds are those of the two terms' own weights
        own = brentq(lambda x: digamma(10 + x) - digamma(60 - x) - np.log(x / (30 - x)), 1, 29)
        assert base_counts[0] == pytest.approx(own, abs=1e-5)

    for n_transcripts in (2, 5):
        counts, gdna = _solve(
            n_transcripts,
            warm=1.0,
            mode=mode,
            assignment_mode=assignment_mode,
        )
        assert counts[0] == pytest.approx(base_counts[0], rel=1e-12, abs=1e-12)
        assert gdna == pytest.approx(base_gdna, rel=1e-12, abs=1e-12)
        assert np.all(counts[1:] == 0.0)


@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_explicit_rna_prior_weight_still_allocates_at_zero_warm_start(assignment_mode):
    """Filtering carried floor states must preserve explicit ``rna_prior_weight`` allocation and remain
    invariant to extra unused transcripts carrying zero prior weight."""
    base_counts, base_gdna = _solve(
        1,
        warm=0.0,
        mode="vbem",
        assignment_mode=assignment_mode,
        rna_prior_weight=np.array([1.0], dtype=np.float64),
    )
    assert base_counts[0] > 0.0

    for n_transcripts in (2, 5):
        weight = np.zeros(n_transcripts, dtype=np.float64)
        weight[0] = 1.0
        counts, gdna = _solve(
            n_transcripts,
            warm=0.0,
            mode="vbem",
            assignment_mode=assignment_mode,
            rna_prior_weight=weight,
        )
        assert counts[0] == pytest.approx(base_counts[0], rel=1e-12, abs=1e-12)
        assert gdna == pytest.approx(base_gdna, rel=1e-12, abs=1e-12)
        assert np.all(counts[1:] == 0.0)


def _intergenic_locus(
    n_units: int,
    *,
    warm: float,
    rna_log_lik: float = 0.0,
    gdna_excluded: int = 0,
    gdna_log_lik: float = 0.0,
    intergenic_log_lik: float = 0.0,
):
    return em_partition(
        offsets=np.arange(n_units + 1, dtype=np.int64),
        t_indices=np.zeros(n_units, dtype=np.int32),
        log_liks=np.full(n_units, rna_log_lik, dtype=np.float32),
        coverage_weights=np.full(n_units, warm, dtype=np.float32),
        count_cols=np.zeros(n_units, dtype=np.uint8),
        gdna_excluded=np.full(n_units, gdna_excluded, dtype=np.uint8),
        gdna_log_liks=np.full(n_units, gdna_log_lik, dtype=np.float32),
        intergenic_log_liks=np.full(n_units, intergenic_log_lik, dtype=np.float32),
    )


@pytest.mark.parametrize(
    "rna_log_lik,intergenic_rate",
    [(0.0, 25.0), (-np.inf, 22.0)],
    ids=["equal_ll", "impossible_rna"],
)
def test_vbem_dead_component_is_not_revived_by_squarem_extrapolation_with_intergenic(
    rna_log_lik, intergenic_rate
):
    """When SQUAREM takes ``step > 2.0`` (driven here by the moving intergenic slot), an unfloored ``step()``
    leaves dead entries at 0.0 while ``state0`` holds ``VBEM_SQUAREM_PRIOR_FLOOR``, yielding
    ``extrap[d] = floor * (step - 1)^2 > floor`` and reviving dead components on the stabilising step.
    Even when RNA is impossible (``-inf``), a revived RNA component steals ``rna_prior`` and shifts gDNA vs
    intergenic away from the ``rna_prior=0`` result."""
    ref_locus = _intergenic_locus(30, warm=0.0, rna_log_lik=rna_log_lik)
    ref_est = AbundanceEstimator(
        1,
        em_config=EMConfig(mode="vbem", assignment_mode="fractional", n_threads=1, seed=7),
    )
    ref_gdna_zero_prior, _, _ = ref_est.run_batch_locus_em_partitioned(
        [ref_locus],
        [np.arange(1, dtype=np.int32)],
        np.array([30.0], dtype=np.float64),
        rna_prior_count=np.array([0.0], dtype=np.float64),
        intergenic_rate=intergenic_rate,
    )
    ref_gdna = float(ref_gdna_zero_prior)
    ref_ig = float(ref_est.gdna_intergenic_em_count)

    for n_transcripts in (1, 2, 5):
        locus = _intergenic_locus(30, warm=0.0, rna_log_lik=rna_log_lik)
        est = AbundanceEstimator(
            n_transcripts,
            em_config=EMConfig(mode="vbem", assignment_mode="fractional", n_threads=1, seed=7),
        )
        total_gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
            [locus],
            [np.arange(n_transcripts, dtype=np.int32)],
            np.array([30.0], dtype=np.float64),
            rna_prior_count=np.array([10.0], dtype=np.float64),
            intergenic_rate=intergenic_rate,
            emit_locus_stats=True,
        )
        counts = est.em_counts.sum(axis=1)
        ig_count = float(est.gdna_intergenic_em_count)
        assert est.locus_stats[0]["squarem_step_scale_max"] > 2.0, (
            "fixture must exercise SQUAREM step > 2.0"
        )
        assert counts[0] == 0.0, (
            f"n_t={n_transcripts}: dead t0 was revived via SQUAREM to {counts[0]}"
        )
        assert np.all(counts == 0.0)
        assert float(locus_rna[0]) == 0.0
        assert float(locus_gdna[0]) == pytest.approx(float(total_gdna), rel=1e-12, abs=1e-12)
        assert counts.sum() + total_gdna + ig_count == pytest.approx(30.0, rel=1e-12, abs=1e-12)
        assert float(total_gdna) == pytest.approx(ref_gdna, rel=1e-12, abs=1e-12)
        assert ig_count == pytest.approx(ref_ig, rel=1e-12, abs=1e-12)


@pytest.mark.parametrize("n_transcripts", [1, 2, 5])
def test_all_dead_vbem_locus_reads_out_zero_theta_with_and_without_intergenic(n_transcripts):
    """When every locus component stays at ``VBEM_SQUAREM_PRIOR_FLOOR`` (zero warm start, zero priors, and
    either intergenic can emit or no candidate can emit), ``read_out`` must zero every ``theta[0..n-1]`` and
    ``log_weights`` must not revive dead components via ``digamma(floor) - digamma(floor) == 0``."""
    # With intergenic term: intergenic can emit and carries starting mass, so t0 is not seeded; every unit goes
    # to intergenic, nothing to any transcript or gDNA.
    locus_ig = _intergenic_locus(
        30, warm=0.0, rna_log_lik=0.0, gdna_excluded=1, gdna_log_lik=-np.inf, intergenic_log_lik=0.0
    )
    est_ig = AbundanceEstimator(
        n_transcripts,
        em_config=EMConfig(mode="vbem", assignment_mode="fractional", n_threads=1, seed=7),
    )
    gdna_ig, locus_rna_ig, _ = est_ig.run_batch_locus_em_partitioned(
        [locus_ig],
        [np.arange(n_transcripts, dtype=np.int32)],
        np.array([0.0], dtype=np.float64),
        rna_prior_count=np.array([0.0], dtype=np.float64),
        intergenic_rate=10.0,
    )
    assert np.all(est_ig.em_counts == 0.0)
    assert float(locus_rna_ig[0]) == 0.0
    assert float(gdna_ig) == 0.0
    assert float(est_ig.gdna_intergenic_em_count) == pytest.approx(30.0, rel=1e-12, abs=1e-12)

    # Without intergenic term and with no viable candidate (all log-likelihoods -inf): zeroed theta leaves
    # every candidate weight -inf, assigning 0.
    locus_no_viable = _intergenic_locus(
        30,
        warm=0.0,
        rna_log_lik=-np.inf,
        gdna_excluded=1,
        gdna_log_lik=-np.inf,
        intergenic_log_lik=-np.inf,
    )
    est_no_viable = AbundanceEstimator(
        n_transcripts,
        em_config=EMConfig(mode="vbem", assignment_mode="fractional", n_threads=1, seed=7),
    )
    gdna_no_viable, locus_rna_no_viable, _ = est_no_viable.run_batch_locus_em_partitioned(
        [locus_no_viable],
        [np.arange(n_transcripts, dtype=np.int32)],
        np.array([0.0], dtype=np.float64),
        rna_prior_count=np.array([0.0], dtype=np.float64),
        intergenic_rate=0.0,
    )
    assert np.all(est_no_viable.em_counts == 0.0)
    assert float(locus_rna_no_viable[0]) == 0.0
    assert float(gdna_no_viable) == 0.0


@pytest.mark.parametrize("mode", ["vbem", "map"])
@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
@pytest.mark.parametrize("gdna_excluded", [1, 0], ids=["gdna_excluded", "gdna_neginf"])
@pytest.mark.parametrize("rna_prior", [0.0, 10.0], ids=["zero_prior", "positive_rna_prior"])
def test_sole_viable_candidate_conserves_fragments_and_is_invariant_to_unused_transcripts(
    mode, assignment_mode, gdna_excluded, rna_prior
):
    """When a row has zero starting mass and exactly one candidate can emit it (here ``t0``, with gDNA and
    intergenic unable to emit), ``t0`` must be seeded from the row so all 30 fragments are conserved on ``t0``
    and adding unused transcripts leaves the result invariant."""
    n_units = 30
    for n_transcripts in (1, 2, 5):
        locus = _intergenic_locus(
            n_units,
            warm=0.0,
            rna_log_lik=0.0,
            gdna_excluded=gdna_excluded,
            gdna_log_lik=-np.inf,
            intergenic_log_lik=-np.inf,
        )
        est = AbundanceEstimator(
            n_transcripts,
            em_config=EMConfig(mode=mode, assignment_mode=assignment_mode, n_threads=1, seed=7),
        )
        total_gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
            [locus],
            [np.arange(n_transcripts, dtype=np.int32)],
            np.array([0.0], dtype=np.float64),
            rna_prior_count=np.array([rna_prior], dtype=np.float64),
            intergenic_rate=0.0,
        )
        counts = est.em_counts.sum(axis=1)
        assert counts[0] == pytest.approx(float(n_units), rel=1e-12, abs=1e-12), (
            f"{mode}/{assignment_mode} n_t={n_transcripts}: sole viable t0 got {counts[0]} instead of {n_units}"
        )
        assert np.all(counts[1:] == 0.0)
        assert float(locus_rna[0]) == pytest.approx(float(n_units), rel=1e-12, abs=1e-12)
        assert float(total_gdna) == 0.0
        assert float(locus_gdna[0]) == 0.0


@pytest.mark.parametrize("mode", ["vbem", "map"])
@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_zero_effective_length_sole_candidate_is_not_seeded(mode, assignment_mode):
    """A transcript with zero EM effective length (``log_eff_len = +inf``) cannot emit and must not be seeded
    even when it is the only finite-likelihood candidate on the row."""
    n_units = 30
    for n_transcripts in (1, 2, 5):
        eff_em = np.ones(n_transcripts, dtype=np.float64)
        eff_em[0] = 0.0
        geom = TranscriptGeometry(
            effective_lengths=np.ones(n_transcripts, dtype=np.float64),
            effective_lengths_em=eff_em,
            conditional_effective_lengths=np.ones(n_transcripts),
        )
        locus = _intergenic_locus(
            n_units,
            warm=0.0,
            rna_log_lik=0.0,
            gdna_excluded=1,
            gdna_log_lik=-np.inf,
            intergenic_log_lik=-np.inf,
        )
        est = AbundanceEstimator(
            n_transcripts,
            em_config=EMConfig(mode=mode, assignment_mode=assignment_mode, n_threads=1, seed=7),
            geometry=geom,
        )
        total_gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
            [locus],
            [np.arange(n_transcripts, dtype=np.int32)],
            np.array([0.0], dtype=np.float64),
            rna_prior_count=np.array([0.0], dtype=np.float64),
            intergenic_rate=0.0,
        )
        assert np.all(est.em_counts == 0.0)
        assert float(locus_rna[0]) == 0.0
        assert float(total_gdna) == 0.0
        assert float(locus_gdna[0]) == 0.0


@pytest.mark.parametrize("mode", ["vbem", "map"])
@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_sole_viable_candidate_seeded_when_only_nonviable_peer_has_warm_mass(mode, assignment_mode):
    """When a row holds ``[t0 (ll=0, cov_wt=0), t1 (ll=-inf, cov_wt=1)]`` with gDNA and intergenic unable to
    emit, ``t1`` cannot emit so its warm mass does not cover the row; ``t0`` is the sole viable candidate and
    must be seeded so all 30 fragments are conserved on ``t0`` across unused-transcript counts."""
    n_units = 30
    for n_transcripts in (2, 5):
        locus = em_partition(
            offsets=np.arange(0, 2 * n_units + 1, 2, dtype=np.int64),
            t_indices=np.tile(np.array([0, 1], dtype=np.int32), n_units),
            log_liks=np.tile(np.array([0.0, -np.inf], dtype=np.float32), n_units),
            coverage_weights=np.tile(np.array([0.0, 1.0], dtype=np.float32), n_units),
            count_cols=np.zeros(2 * n_units, dtype=np.uint8),
            gdna_excluded=np.ones(n_units, dtype=np.uint8),
            gdna_log_liks=np.full(n_units, -np.inf, dtype=np.float32),
            intergenic_log_liks=np.full(n_units, -np.inf, dtype=np.float32),
        )
        est = AbundanceEstimator(
            n_transcripts,
            em_config=EMConfig(mode=mode, assignment_mode=assignment_mode, n_threads=1, seed=7),
        )
        total_gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
            [locus],
            [np.arange(n_transcripts, dtype=np.int32)],
            np.array([0.0], dtype=np.float64),
            rna_prior_count=np.array([0.0], dtype=np.float64),
            intergenic_rate=0.0,
        )
        counts = est.em_counts.sum(axis=1)
        assert counts[0] == pytest.approx(float(n_units), rel=1e-12, abs=1e-12)
        assert np.all(counts[1:] == 0.0)
        assert float(locus_rna[0]) == pytest.approx(float(n_units), rel=1e-12, abs=1e-12)
        assert float(total_gdna) == 0.0
        assert float(locus_gdna[0]) == 0.0


@pytest.mark.parametrize("mode", ["vbem", "map"])
@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
@pytest.mark.parametrize("gdna_excluded", [1, 0], ids=["gdna_excluded", "gdna_neginf"])
@pytest.mark.parametrize("rna_prior", [0.0, 10.0], ids=["zero_prior", "positive_rna_prior"])
def test_uncovered_multi_candidate_row_conserves_fragments_and_is_invariant_to_unused_transcripts(
    mode, assignment_mode, gdna_excluded, rna_prior
):
    """When an uncovered row has two viable candidates ``[t0, t1]`` with zero coverage weights and no
    viable gDNA or intergenic candidate, both viable candidates are seeded equally so all 30 fragments are
    conserved across ``t0`` and ``t1``, unused transcripts receive 0, and adding unused transcripts leaves
    the result invariant."""
    n_units = 30
    base_counts = None
    for n_transcripts in (2, 5):
        locus = em_partition(
            offsets=np.arange(0, 2 * n_units + 1, 2, dtype=np.int64),
            t_indices=np.tile(np.array([0, 1], dtype=np.int32), n_units),
            log_liks=np.zeros(2 * n_units, dtype=np.float32),
            coverage_weights=np.zeros(2 * n_units, dtype=np.float32),
            count_cols=np.zeros(2 * n_units, dtype=np.uint8),
            gdna_excluded=np.full(n_units, gdna_excluded, dtype=np.uint8),
            gdna_log_liks=np.full(n_units, -np.inf, dtype=np.float32),
            intergenic_log_liks=np.full(n_units, -np.inf, dtype=np.float32),
        )
        est = AbundanceEstimator(
            n_transcripts,
            em_config=EMConfig(mode=mode, assignment_mode=assignment_mode, n_threads=1, seed=7),
        )
        total_gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
            [locus],
            [np.arange(n_transcripts, dtype=np.int32)],
            np.array([0.0], dtype=np.float64),
            rna_prior_count=np.array([rna_prior], dtype=np.float64),
            intergenic_rate=0.0,
        )
        counts = est.em_counts.sum(axis=1)
        assert counts[0] + counts[1] == pytest.approx(float(n_units), rel=1e-12, abs=1e-12)
        assert counts[0] == pytest.approx(float(n_units) / 2.0, rel=1e-12, abs=1e-12)
        assert counts[1] == pytest.approx(float(n_units) / 2.0, rel=1e-12, abs=1e-12)
        assert np.all(counts[2:] == 0.0)
        assert float(locus_rna[0]) == pytest.approx(float(n_units), rel=1e-12, abs=1e-12)
        assert float(total_gdna) == 0.0
        assert float(locus_gdna[0]) == 0.0
        if base_counts is None:
            base_counts = counts[:2].copy()
        else:
            assert counts[:2] == pytest.approx(base_counts, rel=1e-12, abs=1e-12)


@pytest.mark.parametrize("mode", ["vbem", "map"])
@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_zero_intergenic_rate_with_finite_intergenic_ll_still_seeds_viable_transcript(
    mode, assignment_mode
):
    """When ``intergenic_log_lik`` is finite (creating an intergenic slot ``ig.idx >= 0``) while
    ``intergenic_rate == 0.0`` (``ig.log_rate == -inf``), the intergenic slot cannot emit and must not count
    as covering the row; ``t0`` is seeded and conserves all 30 fragments across unused-transcript counts."""
    n_units = 30
    for n_transcripts in (1, 2, 5):
        locus = _intergenic_locus(
            n_units,
            warm=0.0,
            rna_log_lik=0.0,
            gdna_excluded=1,
            gdna_log_lik=-np.inf,
            intergenic_log_lik=0.0,
        )
        est = AbundanceEstimator(
            n_transcripts,
            em_config=EMConfig(mode=mode, assignment_mode=assignment_mode, n_threads=1, seed=7),
        )
        total_gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
            [locus],
            [np.arange(n_transcripts, dtype=np.int32)],
            np.array([0.0], dtype=np.float64),
            rna_prior_count=np.array([0.0], dtype=np.float64),
            intergenic_rate=0.0,
        )
        counts = est.em_counts.sum(axis=1)
        assert counts[0] == pytest.approx(float(n_units), rel=1e-12, abs=1e-12)
        assert np.all(counts[1:] == 0.0)
        assert float(locus_rna[0]) == pytest.approx(float(n_units), rel=1e-12, abs=1e-12)
        assert float(total_gdna) == 0.0
        assert float(locus_gdna[0]) == 0.0
        assert float(est.gdna_intergenic_em_count) == 0.0


def test_map_log_weights_preserve_support_and_subnormal_shares():
    from rigel._em_impl.testing import map_log_weights

    tiny = np.nextafter(0.0, 1.0)
    log_weights = map_log_weights(
        np.array([0.0, tiny, 1.0, 0.5]), np.array([-800.0, 0.0, 0.0, np.inf])
    )
    assert log_weights[0] == log_weights[3] == -np.inf
    assert log_weights[1] == pytest.approx(np.log(tiny), abs=1e-12)
    assert log_weights[2] == 0.0


def test_map_cold_start_respects_finite_likelihood_per_row():
    # A viable component with no coverage must participate even when its
    # competitor's weight already covers the row. The third has no support.
    part = em_partition(
        np.array([0, 3, 6], np.int64),
        np.tile(np.arange(3, dtype=np.int32), 2),
        np.array([0, -5, -np.inf, -5, 0, -np.inf], np.float32),
        np.array([1, 0, 0, 1, 0, 0], np.float32),
        np.zeros(6, np.uint8),
        np.zeros(2, np.uint8),
        np.full(2, -np.inf, np.float32),
        np.full(2, -np.inf, np.float32),
    )
    est = AbundanceEstimator(
        3, em_config=EMConfig(mode="map", assignment_mode="fractional", n_threads=1)
    )
    est.run_batch_locus_em_partitioned(
        [part], [np.arange(3, dtype=np.int32)], np.zeros(1), rna_prior_count=np.array([10.0])
    )
    np.testing.assert_allclose(est.em_counts.sum(axis=1), [1.0, 1.0, 0.0], rtol=1e-8, atol=0)
