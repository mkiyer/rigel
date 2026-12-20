"""Independent checks on the native nonnegative Poisson mixture optimizer."""

import math

import numpy as np
import pytest
from _em_harness import em_partition
from scipy.optimize import minimize

from rigel import _em_impl


def _fit(
    ll,
    direct,
    *,
    prior=(2.0, 3.0),
    background=None,
    warm=None,
    lengths=None,
    threads=1,
    budget=75,
    mode=0,
    weights=None,
    report=None,
    synthetic=None,
    sparse=False,
    omit_impossible=False,
):
    # Last column of ll is gDNA. Only RNA is a deterministic candidate.
    ll = np.asarray(ll, dtype=np.float32)
    n, k = ll.shape
    ids = np.arange(k - 1, dtype=np.int32)
    ig = (
        np.full(n, -np.inf, np.float32)
        if background is None
        else np.asarray(background, np.float32)
    )
    coverage = (
        np.ones((n, k - 1), np.float32) if warm is None else np.broadcast_to(warm, (n, k - 1))
    )
    keep = np.isfinite(ll[:, :-1]) if omit_impossible else np.ones((n, k - 1), dtype=bool)
    offsets = np.r_[0, np.cumsum(keep.sum(axis=1), dtype=np.int64)]
    partition = em_partition(
        offsets,
        np.broadcast_to(ids, keep.shape)[keep],
        ll[:, :-1][keep],
        np.asarray(coverage, np.float32)[keep],
        np.zeros(offsets[-1], np.uint8),
        np.zeros(n, np.uint8),
        ll[:, -1].copy(),
        ig,
    )
    counts = np.zeros((k - 1, 6))
    unambig = np.zeros_like(counts)
    unambig[:, 0] = direct
    length = np.ones(k) if lengths is None else np.asarray(lengths, float)
    pw = np.array([], dtype=float) if weights is None else np.asarray(weights, float)
    result = _em_impl.batch_locus_em_partitioned(
        [partition],
        [ids],
        np.array([prior[0]], dtype=float),
        np.array([prior[1]], dtype=float),
        length[-1:].copy(),
        unambig,
        length[:-1].copy(),
        pw,
        counts,
        np.zeros(k - 1),
        np.zeros(k - 1),
        budget,
        1e-6,
        False,
        mode,
        774,
        threads,
        True,
        True,
        1.0,
        np.zeros(k - 1 if sparse else 0, np.uint8)
        if synthetic is None
        else np.asarray(synthetic, np.uint8),
        run_stats=report,
        use_newton=True,
        use_sparse=sparse,
        emit_class_mass=False,
    )
    estimates = np.r_[counts.sum(axis=1), result[0], result[7]]
    assert estimates.sum() == pytest.approx(n, rel=1e-11)
    assert (estimates >= 0).all()
    return result[3][0], estimates


def _reference(ll, direct, prior, background, lengths, weights):
    # Optimize over shares and total separately. Use double log likelihoods
    # from the same rounded float32 inputs as the scanner supplies.
    q = np.exp(np.array(ll, np.float32).astype(float)) / lengths
    b = np.exp(np.array(background, np.float32).astype(float))
    direct = np.array(direct, float)
    k = q.shape[1]
    n = len(q) + direct.sum()

    # These reference problems have interior solutions. Log ratios to the
    # last component parameterize the simplex without a redundant shift.
    def decode(params):
        odds = np.exp(np.append(params[:-1], 0.0))
        return odds / odds.sum(), np.exp(params[-1])

    def objective(params):
        theta, total = decode(params)
        rates = theta * total
        f = np.log(q @ rates + b).sum() + np.log(rates[:-1]) @ direct - total
        f += prior[0] * np.log(theta[-1])
        if weights is None:
            f += prior[1] * np.log(theta[:-1].sum())
        else:
            f += prior[1] * np.average(np.log(theta[:-1]), weights=weights)
        return -f

    ans = minimize(
        objective,
        np.r_[np.zeros(k - 1), math.log(n)],
        method="SLSQP",
        jac="cs",
        options={"ftol": 1e-13, "maxiter": 400},
    )
    assert ans.success, ans.message
    # Require stationarity in log coordinates as well as a successful line search.
    assert np.linalg.norm(ans.jac, ord=np.inf) < 1e-5
    theta, total = decode(ans.x)
    rates = theta * total
    den = q @ rates + b
    return -ans.fun, np.r_[(q * rates / den[:, None]).sum(axis=0), (b / den).sum()]


@pytest.mark.parametrize("seed", range(8))
def test_full_objective_and_posterior_match_an_independent_optimizer(seed):
    rng = np.random.default_rng(seed)
    ll = rng.normal(size=(37, 5))
    direct = rng.integers(1, 8, size=4)
    bg = rng.normal(-2, 1, len(ll))
    bg[:21] = -np.inf
    if seed % 2:
        bg[:] = -np.inf
    prior = (1.5, 3.75)
    weights = rng.random(4) if seed % 4 < 2 else None
    lengths = rng.uniform(1, 17, 5)
    optimum, expected = _reference(ll, direct, prior, bg, lengths, weights)
    profile, observed = _fit(
        ll, direct, prior=prior, background=bg, lengths=lengths, weights=weights
    )
    assert profile["map_stop_reason"] == "certified", profile
    gap = profile["map_gap"]
    assert 0 <= gap <= 1e-4
    assert -1e-7 <= optimum - profile["map_objective"] <= gap + 1e-7
    np.testing.assert_allclose(observed, expected, rtol=0, atol=1e-3)


@pytest.mark.parametrize("n, alternative", [(98, -np.inf), (2500, -228.0)])
def test_a_step_cannot_starve_the_only_plausible_candidate_for_one_row(n, alternative):
    # The first column is critical for just one observation. Dropping it can
    # improve the other rows enough to hide the loss. With a finite, tiny
    # alternative the next derivative can be as large as exp(228).
    ll = np.tile([-3.0, 0, -np.inf], (n, 1))
    ll[0, :2] = [0, alternative]
    profile, counts = _fit(ll, [0, 0], prior=(0, 0), budget=50)
    u = np.exp(alternative)
    optimum = 1 / (1 - np.exp(-3)) - (n - 1) * u / (1 - u)
    assert profile["map_stop_reason"] == "certified"
    assert counts[0] == pytest.approx(optimum, abs=1e-4)


def test_cold_boundary_optimum_has_no_floor_mass():
    # All 400 ambiguous units prefer the first component. Maximizing
    # 400 log(theta_1 + exp(-3) theta_2 + exp(-4) theta_g) puts all there.
    ll = np.tile([0.0, -3.0, -4.0], (400, 1))
    for warm in ([0, 1], [1, 0], [0, 0]):
        profile, counts = _fit(ll, [0, 0], prior=(0, 0), warm=warm)
        assert profile["map_stop_reason"] == "certified"
        np.testing.assert_array_equal(counts, [400, 0, 0, 0])


def test_nearly_tied_columns_are_robust_to_row_order_and_threads():
    rng = np.random.default_rng(78)
    ll = rng.normal(size=(200, 5)).astype(np.float32)
    ll[:, 1] = ll[:, 0] + 1e-5
    for mode in (0, 1):
        ref, expected = _fit(ll, [1, 0, 1, 2], mode=mode)
        assert ref["map_stop_reason"] == "certified"
        alt, counts = _fit(rng.permutation(ll), [1, 0, 1, 2], threads=4, mode=mode)
        for k in ("map_gap", "map_objective", "map_iterations"):
            assert alt[k] == ref[k]
        np.testing.assert_array_equal(counts, expected)


def test_an_exhausted_budget_does_not_claim_a_certificate():
    ll = np.random.default_rng(14).normal(size=(88, 5))
    p, _ = _fit(ll, [1, 5, 1, 3], budget=1)
    assert p["map_stop_reason"] == "iteration_limit"
    assert p["map_gap"] > 1e-4


@pytest.mark.parametrize("prior", [(0, 0), (5, 0), (3, 2)])
def test_entirely_intergenic_fit_is_an_actual_boundary(prior):
    # Every candidate contributes less than 0.02 per unit. Even before
    # the negative curvature, the data slope at zero is below one.
    ll = np.tile([-5, -6, -4.5], (5, 1))
    profile, counts = _fit(ll, [0, 0], prior=prior, background=np.zeros(5))
    assert profile["map_stop_reason"] == "certified"
    assert profile["map_gap"] <= 1e-4
    np.testing.assert_array_equal(counts, [0, 0, 0, 5])
    value = sum(p * math.log(p / sum(prior)) for p in prior if p)
    assert profile["map_objective"] == pytest.approx(value, abs=1e-10)


@pytest.mark.parametrize("seed", range(12))
def test_unanchored_bound_competes_against_every_point_in_a_dense_grid(seed):
    rng = np.random.default_rng(seed)
    ll = rng.uniform(-3, 1, size=(8, 2)).astype(np.float32)
    bg = rng.uniform(-1, 1, size=len(ll)).astype(np.float32)
    prior = rng.uniform(0.1, 2, size=2)
    profile, _ = _fit(ll, [0], prior=prior, background=bg, budget=150)
    # All rows permit intergenic competition. The search domain includes
    # m=0 and the exact optimal prior share at the boundary.
    t = np.r_[np.linspace(0.0001, 0.9999, 401), prior[0] / sum(prior)]
    m = np.linspace(0, len(ll), 201)[:, None]
    means = np.exp(ll.astype(float))
    value = -m + prior[0] * np.log(t) + prior[1] * np.log1p(-t)
    for (rna, dna), b in zip(means, np.exp(bg.astype(float)), strict=True):
        value += np.log(b + m * ((1 - t) * rna + t * dna))
    assert profile["map_stop_reason"] == "certified", profile
    assert value.max() <= profile["map_objective"] + profile["map_gap"] + 1e-9


def test_better_verification_probe_restarts_a_stationary_fit_within_budget():
    # At the RNA-only solution every feasible first derivative is
    # nonpositive. Moving into both pools can still improve the objective.
    ll = [[math.log(1.25), -12.0], [-12.0, math.log(3.0)]]
    prior = (0.0, 0.5)
    bg = np.zeros(2)
    local, _ = _fit(ll, [0], prior=prior, background=bg, warm=1e6, budget=1)
    assert local["map_iterations"] == 1
    assert local["map_stop_reason"] != "certified"
    assert local["map_gap"] is None

    profile, counts = _fit(ll, [0], prior=prior, background=bg, warm=1e6)
    optimum, expected = _reference(ll, [0], prior, bg, np.ones(2), None)
    assert profile["map_stop_reason"] == "certified"
    assert optimum > local["map_objective"] + 0.07
    assert -1e-7 <= optimum - profile["map_objective"] <= profile["map_gap"] + 1e-7
    np.testing.assert_allclose(counts, expected, rtol=0, atol=1e-3)


def test_mostly_intergenic_rows_do_not_amplify_one_dna_outlier():
    # Eleven rows all admit intergenic background. A single row has a
    # substantial DNA slope, but the joint optimum is at zero locus mass.
    slopes = np.array(
        [
            [0.035, 0.08],
            [0.002, 0],
            [0.020, 0],
            [0.356, 10.384],
            [0, 0.021],
            [0.124, 0.08],
            [0, 0.001],
            [0, 0],
            [0, 0.013],
            [0, 0.001],
            [0.053, 0.005],
        ]
    )
    prior = (0.12, 6.54)
    with np.errstate(divide="ignore"):
        ll = np.log(slopes)
    stats, counts = _fit(ll, [0], prior=prior, background=np.zeros(len(ll)))
    assert stats["map_stop_reason"] == "certified"
    assert stats["map_objective"] == pytest.approx(sum(p * math.log(p / sum(prior)) for p in prior))
    np.testing.assert_array_equal(counts, [0, 0, len(ll)])


@pytest.mark.parametrize(
    ("rna", "dna", "dna_prior", "warm"),
    [
        (np.linspace(0.010, 0.023, 7), 14.75, 0.016, 1.0),
        (0.016 * np.exp(np.linspace(-2, 0, 5)), 7.42, 0.019, 0.5),
    ],
)
def test_single_ambiguous_row_can_have_a_better_interior_mode(rna, dna, dna_prior, warm):
    # At the prior share even the best transcript gives a negative
    # radial derivative at zero. More gDNA makes a second mode viable.
    # For a single row all RNA can go to the best coefficient.
    ll = np.log([[*rna, dna]])
    prior = (dna_prior, 1 - dna_prior)
    bg = [0.0]
    optimum, expected = _reference(ll[:, -2:], [0], prior, bg, np.ones(2), None)
    profile, counts = _fit(
        ll, np.zeros(len(rna)), prior=prior, background=bg, warm=warm, budget=150
    )
    assert profile["map_stop_reason"] == "certified", profile
    assert 0 <= profile["map_gap"] <= 1e-4
    assert -1e-7 <= optimum - profile["map_objective"] <= profile["map_gap"] + 1e-7
    np.testing.assert_allclose([counts[:-2].sum(), *counts[-2:]], expected, rtol=0, atol=1e-3)


@pytest.mark.parametrize("slope", [0.2, 0.33, 0.45])
def test_partial_background_can_certify_an_anchored_optimum(slope):
    # One row forces positive mass, but the other two allow background.
    # The pooled prior and the anchored row prefer opposite pools.
    ll = np.log([[0.009, 1], [0.00005, slope], [0.0001, 0.1]])
    prior = (0.1, 2.9)
    bg = [-np.inf, 0, 0]
    optimum, expected = _reference(ll, [0], prior, bg, np.ones(2), None)
    profile, counts = _fit(ll, [0], prior=prior, background=bg, budget=150)
    assert profile["map_stop_reason"] == "certified", profile
    assert 0 <= profile["map_gap"] <= 1e-4
    assert -1e-7 <= optimum - profile["map_objective"] <= profile["map_gap"] + 1e-7
    np.testing.assert_allclose(counts, expected, rtol=0, atol=1e-3)


@pytest.mark.parametrize("prior", [(1.9, 0.1), (15.2, 0.8)])
def test_mass_certificate_counts_direct_observations_once(prior):
    # Direct RNA sets the lower mass bound and contributes a separate
    # log-rate term, even though all four ambiguous rows admit background.
    ll = np.log(np.tile([0.015, 0.05], (4, 1)))
    bg = np.zeros(len(ll))
    optimum, expected = _reference(ll, [1], prior, bg, np.ones(2), None)
    profile, counts = _fit(ll, [1], prior=prior, background=bg, budget=150)
    assert profile["map_stop_reason"] == "certified", profile
    assert 0 <= profile["map_gap"] <= 1e-4
    assert -1e-7 <= optimum - profile["map_objective"] <= profile["map_gap"] + 1e-7
    np.testing.assert_allclose(counts, expected, rtol=0, atol=1e-3)


def test_component_priors_at_zero_mass_have_a_finite_share_limit():
    # One RNA has twice the prior weight of the other. At every share
    # the data slope is below one, so the optimal mass is zero.
    ll = np.tile([-6.0, -7.0, -5.0], (4, 1))
    profile, counts = _fit(ll, [0, 0], prior=(0.5, 1.5), weights=[1, 2], background=np.zeros(4))
    assert profile["map_stop_reason"] == "certified", profile
    p = np.array([0.5, 1.0, 0.5])
    assert profile["map_objective"] == pytest.approx(p @ np.log(p / p.sum()), abs=1e-10)
    np.testing.assert_array_equal(counts, [0, 0, 0, 4])


def test_equal_coefficients_preserve_the_component_prior_at_positive_mass():
    # Every row has likelihood 1 + M. The data determine M = n - 1
    # and the prior determines all shares independently of M.
    ll = np.zeros((6, 4))
    profile, counts = _fit(
        ll, [0, 0, 0], prior=(2, 4), weights=[1, 1, 2], background=np.zeros(6), warm=[4, 1, 3]
    )
    assert profile["map_stop_reason"] == "certified", profile
    p = np.array([1, 1, 2, 2])
    optimum = 6 * math.log(6) - 5 + p @ np.log(p / p.sum())
    assert -1e-10 <= optimum - profile["map_objective"] <= profile["map_gap"] + 1e-10
    np.testing.assert_allclose(counts, np.r_[5 * p / p.sum(), 1.0], rtol=0, atol=1e-4)


@pytest.mark.parametrize("weights", [[1, 2], [1, 0]])
def test_background_competition_with_and_without_a_penalty_on_the_best_label(weights):
    ll = np.log([[0.4, 8.0, 0.45], [0.3, 2.7, 0.2]])
    bg = np.zeros(2)
    prior = (0.05, 0.12)
    optimum, expected = _reference(ll, [0, 0], prior, bg, np.ones(3), weights)
    profile, counts = _fit(ll, [0, 0], prior=prior, weights=weights, background=bg)
    assert profile["map_stop_reason"] == "certified", profile
    assert -1e-7 <= optimum - profile["map_objective"] <= profile["map_gap"] + 1e-7
    np.testing.assert_allclose(counts, expected, rtol=0, atol=1e-3)


def test_zero_mass_stationarity_under_a_dna_prior_does_not_certify_the_wrong_basin():
    # At zero the prior puts the entire share on DNA and its radial
    # derivative is negative. The expressed RNA mode is much better.
    profile, counts = _fit(np.tile([4, -10], (20, 1)), [0], prior=(1, 0), background=np.zeros(20))
    assert profile["map_stop_reason"] == "certified", profile
    assert counts[0] > 19
    assert profile["map_objective"] > 70


def test_symmetric_aliases_spend_only_the_reported_locus_budget():
    # One rounded float32 score is the only difference. An arbitrary
    # favored warm start must not dictate the final allocation.
    ll = np.tile([-1, -1, -8], (10000, 1)).astype(np.float32)
    ll[0, 0] = np.nextafter(ll[0, 0], np.float32(0))
    for warm in ([1, 0], [0, 1], [1, 1]):
        stats = {}
        profile, counts = _fit(ll, [0, 0], prior=(0, 0), warm=warm, report=stats)
        assert profile["map_stop_reason"] == "certified"
        assert profile["map_tied_transcripts"] == 2
        np.testing.assert_array_equal(stats["map_groups"], [0, 0])
        np.testing.assert_allclose(counts, [5000, 5000, 0, 0], rtol=0, atol=1e-5)
        exact = ll[0, 0].item() - 9999 + 10000 * (math.log(10000) - 1)
        assert exact - profile["map_objective"] <= profile["map_gap"] + 1e-9
        assert 0 <= profile["map_gap"] <= 1e-4


@pytest.mark.parametrize("sparse", [False, True])
def test_numerical_tie_charges_only_the_step_to_the_middle(sparse):
    # The cost of putting all mass on the other label exceeds the gap
    # budget. The cost of reaching the midpoint still fits comfortably.
    n = 192
    penalty = np.float32(2**-20)
    ll = np.tile([0.0, 0.0, -np.inf], (n, 1)).astype(np.float32)
    ll[:144, 1] = -penalty
    exact = n * (math.log(n) - 1)
    loss = -144 * math.log1p(0.5 * math.expm1(-float(penalty)))
    expected = 48 / 2 + 144 / (1 + math.exp(-float(penalty)))
    for swap in (False, True):
        columns = [1, 0, 2] if swap else [0, 1, 2]
        for warm in ([1, 0], [0, 1], [1, 1]):
            report = {}
            profile, counts = _fit(
                ll[:, columns], [0, 0], prior=(0, 0), warm=warm, sparse=sparse, report=report
            )
            assert profile["map_stop_reason"] == "certified"
            assert profile["map_tied_transcripts"] == 2
            np.testing.assert_array_equal(report["map_groups"], [0, 0])
            assert exact - profile["map_objective"] == pytest.approx(loss, abs=1e-10)
            assert loss - 1e-10 <= profile["map_gap"] <= 1e-4
            assert counts[int(swap)] == pytest.approx(expected, abs=1e-9)
            assert counts[1 - int(swap)] == pytest.approx(n - expected, abs=1e-9)


@pytest.mark.parametrize("order", [(0, 1, 2), (1, 2, 0), (2, 0, 1)])
def test_uniformly_ordered_labels_are_grouped_against_the_best(order):
    # Neighboring log scores differ by only 2^-21. The third component
    # is twice as far from the best one. Its near-zero starting share
    # cannot turn that difference into a numerical tie.
    ll = np.tile([0.0, -(2**-21), -(2**-20), -np.inf], (200, 1))
    inverse = np.argsort(order)
    for initial in ([1, 0, 0], [0, 0, 1], [1, 1, 1]):
        stats = {}
        profile, counts = _fit(
            ll[:, [*order, 3]],
            [0] * 3,
            prior=(0, 0),
            warm=np.array(initial)[list(order)],
            report=stats,
        )
        assert profile["map_stop_reason"] == "certified"
        assert profile["map_tied_transcripts"] == 2
        first, second, third = stats["map_groups"][inverse]
        assert first == second >= 0 and third == -1
        left, right, other = counts[inverse]
        assert abs(left - right) < 1e-4
        assert other < 2
        exact = 200 * (math.log(200) - 1)
        assert exact - profile["map_objective"] <= profile["map_gap"] + 1e-10
        assert 0 <= profile["map_gap"] <= 1e-4


@pytest.mark.parametrize("sparse", [False, True])
def test_uniformly_weaker_equal_yield_copy_does_not_keep_the_starting_vote(sparse):
    # One losing vote costs less than the stopping tolerance. Assigning
    # half the fragments to this copy would cost much more.
    n = 2400
    ll = np.tile([0, -(2**-22), -np.inf], (n, 1))
    for warm in ([1, 0], [0, 1], [1, 1], [1, 1 / 1000]):
        profile, counts = _fit(ll, [0, 0], prior=(0, 0), warm=warm, sparse=sparse)
        assert profile["map_stop_reason"] == "certified"
        assert profile["map_tied_transcripts"] == 0
        assert profile["map_objective"] == pytest.approx(n * (math.log(n) - 1), abs=1e-9)
        np.testing.assert_array_equal(counts, [n, 0, 0, 0])


def test_certified_vote_can_still_leave_mass_on_a_dominated_label():
    # The last unit is overwhelmingly DNA, with the first label a
    # possible alternative. Different candidate sets keep the original
    # (2399, 1, 1) vote. Its gap is already below the stopping target.
    n = 2400
    ll = np.tile([0, -(2**-22), -np.inf], (n + 1, 1))
    ll[-1] = [-100, -np.inf, 0]
    warm = np.tile([n - 1, 1], (n + 1, 1))
    warm[-1] = 0
    profile, counts = _fit(ll, [0, 0], prior=(0, 0), warm=warm, omit_impossible=True)
    assert profile["map_stop_reason"] == "certified"
    assert profile["map_iterations"] == 0
    assert profile["map_tied_transcripts"] == 0
    assert profile["map_tie_loss"] < 0
    np.testing.assert_allclose(counts, [n, 0, 1, 0], rtol=0, atol=1e-10)


@pytest.mark.parametrize("order", [(0, 1, 2), (1, 2, 0), (2, 0, 1)])
def test_weak_competitors_cannot_bridge_distinct_alternatives(order):
    # The last unit keeps the leading label's starting vote separate.
    # One opposing row prevents a dominance transfer. Each adjacent
    # score difference is small, but the extremes are too far apart.
    step = 2**-21
    ll = np.tile([0, -step, -2 * step, -np.inf], (201, 1))
    ll[-2] = [-step, 0, 0, -np.inf]
    ll[-1] = [-100, -np.inf, -np.inf, 0]
    warm = np.tile([198, 1, 1], (201, 1))
    warm[-1] = 0
    report = {}
    profile, counts = _fit(
        ll[:, [*order, 3]],
        [0] * 3,
        prior=(0, 0),
        warm=warm[:, list(order)],
        report=report,
        omit_impossible=True,
    )
    assert profile["map_stop_reason"] == "certified"
    assert profile["map_iterations"] == 0
    assert profile["map_tied_transcripts"] == 2
    inverse = np.argsort(order)
    first, second, third = report["map_groups"][inverse]
    assert first == second >= 0 and third == -1
    a, b, c = counts[inverse]
    assert abs(a - b) < 1e-4
    assert c == pytest.approx(1, abs=1e-5)


def test_one_opposing_row_prevents_a_dominance_transfer():
    # The equal start already certifies. Giving both rows to the
    # leading slope also fits the budget, but hurts the second row.
    a, b = float(np.float32(0.02)), float(np.float32(0.019999))
    ll = [[0, -a, -np.inf], [-b, 0, -np.inf]]
    profile, counts = _fit(ll, [0, 0], prior=(0, 0))
    assert profile["map_stop_reason"] == "certified"
    assert profile["map_iterations"] == 0
    assert profile["map_tied_transcripts"] == 0
    expected = 1 / (1 + math.exp(-a)) + 1 / (1 + math.exp(b))
    np.testing.assert_allclose(counts, [expected, 2 - expected, 0, 0], rtol=0, atol=1e-12)


def _witnesses(k, repeats, boost):
    # In each block, exactly one RNA likelihood is higher by exp(boost).
    rows = np.column_stack([np.eye(k) * boost, np.full(k, -np.inf)])
    return np.repeat(rows, repeats, axis=0)


def test_weak_distinguishing_rows_do_not_preserve_an_arbitrary_start():
    # The likelihood is strictly concave on the simplex and invariant
    # to permuting the labels. Its unique optimum has equal shares,
    # but even a very different split can pass the gap check.
    k, repeats = 8, 1000
    ll = _witnesses(k, repeats, 0.0004)
    for warm in (np.ones(k), np.eye(k)[0], np.eye(k)[-1]):
        profile, counts = _fit(ll, np.zeros(k), prior=(0, 0), warm=warm)
        assert profile["map_stop_reason"] == "certified"
        np.testing.assert_allclose(counts[:k], repeats, rtol=0, atol=1e-7)


def test_length_roundoff_does_not_break_an_affordable_split():
    # One extra witness weakly favors the leading label. The joint
    # loss at equal rates is still below the locus tolerance.
    k = 6
    ll = _witnesses(k, 1000, 2**-16)
    ll = np.vstack([ll, ll[0]])
    for scale in (1, 1 + 2**-48, 1 - 2**-48):
        report = {}
        lengths = np.ones(k + 1)
        lengths[0] = scale
        profile, counts = _fit(ll, np.zeros(k), prior=(0, 0), lengths=lengths, report=report)
        assert profile["map_stop_reason"] == "certified"
        assert profile["map_tied_transcripts"] == k
        assert profile["map_gap"] <= 1e-4
        np.testing.assert_array_equal(report["map_groups"], np.zeros(k))
        np.testing.assert_allclose(counts[:k], len(ll) / k, rtol=0, atol=1e-4)


def test_substantially_different_lengths_are_not_numerical_aliases():
    # The score offset nearly cancels the length ratio. Both coefficients
    # round to one. Eligibility also requires compatible exposures.
    ll = np.tile([0, 1, -np.inf], (200, 1))
    profile, _ = _fit(ll, [0, 0], prior=(0, 0), lengths=[1, math.e, 1])
    assert profile["map_stop_reason"] == "certified"
    assert profile["map_tied_transcripts"] == 0


def test_tie_proposals_share_one_budget_across_the_locus():
    # Each pair could use the allowance on its own. A simultaneous
    # equal split would cost more than the whole locus can spend.
    ll = np.full((288, 5), -np.inf)
    ll[:144, :2] = ll[144:, 2:4] = [0, -(2**-20)]
    stats = {}
    profile, counts = _fit(ll, [0] * 4, prior=(0, 0), report=stats, omit_impossible=True)
    assert profile["map_stop_reason"] == "certified"
    assert profile["map_tied_transcripts"] == 0
    np.testing.assert_array_equal(stats["map_groups"], [-1] * 4)
    assert counts[0] + counts[2] > 287


def test_ties_exclude_nascent_and_deterministic_components():
    ll = np.tile([-1, -1, -5], (100, 1))
    for kwargs in ({"synthetic": [0, 1], "direct": [0, 0]}, {"direct": [1, 0]}):
        stats = {}
        profile, _ = _fit(ll, prior=(0, 0), report=stats, **kwargs)
        assert profile["map_tied_transcripts"] == 0
        np.testing.assert_array_equal(stats["map_groups"], [-1, -1])


def test_a_single_informative_row_is_preserved():
    ll = np.tile([0.0, 0.0, -4.0], (1500, 1))
    ll[0, 1] = -0.01
    profile, counts = _fit(ll, [0, 0], prior=(0, 0))
    assert profile["map_tied_transcripts"] == 0
    assert counts[0] > 1499 and counts[1] < 1


@pytest.mark.parametrize("width", [65, 129, 257])
def test_wide_classes_return_the_known_symmetric_solution(width):
    # The RNA columns are a permutation orbit with equal, positive
    # deterministic support. The unique maximum has equal RNA shares.
    ll = np.column_stack([np.eye(width) * 3, np.full(width, -1000)])
    profile, counts = _fit(
        ll, np.ones(width), prior=(0, 0), warm=np.linspace(0, 3, width), budget=180
    )
    assert profile["map_stop_reason"] == "certified", profile
    np.testing.assert_allclose(counts[:-2], 1.0, atol=1e-4)
    np.testing.assert_array_equal(counts[-2:], [0.0, 0.0])


@pytest.mark.parametrize("prior_kind", ["none", "pooled", "weighted"])
def test_wide_locus_bounds_a_rare_exchange_independently_of_unrelated_depth(prior_kind):
    # Two transcripts have one direct observation each and share one
    # pair with likelihoods 2:1. All other observations are deterministic.
    # A single DNA-only row keeps both pools live.
    direct = np.r_[1, 1, np.full(64, 10_000)]
    ll = np.full((2, len(direct) + 1), -np.inf)
    ll[0, :2] = [math.log(2), 0.0]
    ll[1, -1] = 0.0
    n = direct.sum() + 2
    dna_prior = 0 if prior_kind == "none" else 2
    rna_prior = 0 if prior_kind == "none" else direct.sum()
    weights = direct if prior_kind == "weighted" else None
    opts = dict(
        prior=(dna_prior, rna_prior),
        weights=weights,
        warm=np.r_[0, 1, np.zeros(len(direct) - 2)],
    )
    first, _ = _fit(ll, direct, **opts, budget=1)
    final, _ = _fit(ll, direct, **opts)

    # Solve analytically for the rate ratio u in the pair. With a beta
    # count per label, maximize log(1 + u) + beta * log(u * (1 - u)).
    beta = 2 if weights is not None else 1
    a = 2 * beta + 1
    u = (1 - beta + math.sqrt((beta - 1) ** 2 + 4 * beta * a)) / (2 * a)
    dna = n * (1 + dna_prior) / (n + dna_prior + rna_prior)
    rna = np.r_[a * u, a * (1 - u), beta * direct[2:]]
    rna *= (n - dna) / rna.sum()
    optimum = np.log(rna) @ direct + math.log(2 * rna[0] + rna[1]) + math.log(dna) - n
    optimum += dna_prior * math.log(dna / n)
    if weights is not None:
        optimum += rna_prior * np.average(np.log(rna / n), weights=weights)
    else:
        optimum += rna_prior * math.log1p(-dna / n)

    # The rare exchange can affect only a few fragments even before
    # convergence. A bound using the largest slope times N is enormous.
    assert 0 < first["map_gap"] < 5
    assert 0 < optimum - first["map_objective"] <= first["map_gap"] + 1e-7
    assert final["map_stop_reason"] == "certified"
    assert -1e-7 <= optimum - final["map_objective"] <= final["map_gap"] + 1e-7


@pytest.mark.parametrize("pairs", [33, 65, 129])
def test_wide_class_keeps_likely_pairs_together_across_block_boundaries(pairs):
    # One candidate set, with a different pair dominating each row.
    # Its two members lie half a matrix apart in transcript order.
    # Every row favors its diagonal by the same small factor, so the
    # unique optimum gives one fragment to each member.
    n = 2 * pairs
    index = np.arange(n)
    ll = np.full((n, n + 1), -80.0)
    ll[index, index] = 0.0
    ll[index, (index + pairs) % n] = -0.02
    ll[:, -1] = -np.inf
    profile, counts = _fit(
        ll,
        np.zeros(n),
        prior=(0, 0),
        warm=np.repeat([1.0, 2.0], pairs),
        budget=75,
    )
    assert profile["map_stop_reason"] == "certified", profile
    np.testing.assert_allclose(counts[:-2], 1.0, atol=1e-4)
    np.testing.assert_array_equal(counts[-2:], 0)


def _linked_pairs(groups, shifts):
    # Each row joins A_i to B_(i+shift) with the same likelihood.
    a = 2 * np.repeat(np.arange(groups), len(shifts))
    b = (a + 1 + 2 * np.tile(shifts, groups)) % (2 * groups)
    rows = np.full((len(a), 2 * groups + 1), -np.inf, dtype=np.float32)
    rows[np.arange(len(a)), a] = 0.0
    rows[np.arange(len(a)), b] = 0.0
    return rows


@pytest.mark.parametrize(
    "groups,shifts",
    [(257, [0, 1] * 16), (512, [0] * 7 + [1]), (256, [0, 1, 16])],
    ids=["balanced", "weak-link", "cross-links"],
)
def test_one_direct_count_resolves_a_connected_network(groups, shifts):
    # Each component occurs in h rows. At the optimum each A gets h ambiguous
    # counts and each B gets zero. A_0 also gets one direct count. Every A
    # derivative vanishes and every B derivative is nonpositive. Equal optima
    # would have to agree on A_0 and all edge sums, hence on every rate.
    rows = _linked_pairs(groups, shifts)
    direct = np.zeros(2 * groups)
    direct[0] = 1
    order = np.random.default_rng(12531).permutation(len(direct))
    warm = np.tile([1.0, 12.0], groups)
    profile, counts = _fit(
        np.column_stack([rows[:, order], rows[:, -1]]),
        direct[order],
        warm=warm[order],
        prior=(0, 0),
        omit_impossible=True,
    )
    h = len(shifts)
    optimum = (groups - 1) * h * math.log(h) + (h + 1) * math.log(h + 1) - len(rows) - 1
    assert profile["map_stop_reason"] == "certified", profile
    assert -1e-7 <= optimum - profile["map_objective"] <= profile["map_gap"] + 1e-7
    expected = np.tile([h, 0], groups)
    np.testing.assert_allclose(counts[:-2], expected[order], atol=1e-3)


@pytest.mark.parametrize("sparse", [False, True])
def test_distinct_columns_can_still_admit_jointly_indistinguishable_allocations(sparse):
    # Without an anchor the likelihood depends only on the sums A_i+B_i
    # and A_i+B_(i+1). Any common shift of all A rates offset by the
    # opposite shift of all B rates preserves those sums.
    rows = _linked_pairs(4, [0] * 99 + [1])
    for start in ([1.0, 1.0], [1.0, 12.0]):
        profile, counts = _fit(
            rows,
            np.zeros(8),
            warm=np.tile(start, 4),
            prior=(0, 0),
            sparse=sparse,
            omit_impossible=True,
        )
        assert profile["map_stop_reason"] == "certified"
        assert profile["map_tied_transcripts"] == 0
        a, b = counts[:-2].reshape(4, 2).T
        np.testing.assert_allclose(a + b, 100)
        np.testing.assert_allclose(a + np.roll(b, -1), 100)
        assert profile["map_objective"] == pytest.approx(len(rows) * (math.log(100) - 1))


def test_pooled_prior_couples_a_long_chain_without_changing_the_known_split():
    # Fractional direct evidence reproduces the prior-to-data ratio of a
    # deep library while keeping the test matrix small.
    groups, h, depth = 512, 8, 1 / 512
    rows = _linked_pairs(groups, [0] * (h - 1) + [1])
    rows[:, -1] = 0
    k = 2 * groups
    order = np.random.default_rng(12531).permutation(k)
    profile, counts = _fit(
        np.column_stack([rows[:, order], rows[:, -1]]),
        np.full(k, depth),
        warm=np.tile([1.0, 12.0], groups)[order],
        lengths=np.r_[np.ones(k), groups],
        prior=(groups * depth, groups * depth),
        omit_impossible=True,
    )
    # Symmetry gives equal transcript rates. At DNA fraction d every
    # ambiguous row has intensity N/g. The remaining terms in d are
    # g * depth * (log d + 3 log(1-d)), maximized at d=1/4.
    assert profile["map_stop_reason"] == "certified", profile
    np.testing.assert_allclose(counts[:-2], 3 * h / 8, atol=1e-3)
    assert counts[-2] == pytest.approx(len(rows) / 4, abs=1e-2)
    n = len(rows) + k * depth
    optimum = (
        k * depth * math.log(0.75 * n / k)
        + len(rows) * math.log(n / groups)
        + groups * depth * math.log(0.25 * 0.75)
        - n
    )
    assert -1e-7 <= optimum - profile["map_objective"] <= profile["map_gap"] + 1e-7


@pytest.mark.parametrize(
    "left,right,flow,penalty",
    [
        ([4, 3], [3, 5, 2], [[6, 1, 0], [0, 1, 6]], 1e-4),
        ([7, 1], [6, 7, 2], [[2, 4, 0], [0, 3, 6]], 1e-4),
        ([5, 7], [3, 4, 1], [[2, 2, 0], [0, 6, 5]], 1e-3),
    ],
)
@pytest.mark.parametrize("reverse", [False, True])
def test_overlapping_ends_reach_the_unique_feasible_split(left, right, flow, penalty, reverse):
    # Each read identifies just one end of a transcript. Make the two
    # unused combinations slightly longer. Pinning all violated bounds
    # after a release used to cycle on these six-coordinate blocks.
    flow = np.asarray(flow)
    margins = np.r_[flow.sum(axis=1), flow.sum(axis=0)]
    repeats = margins * np.array(left + right)
    lengths = np.add.outer(left, right) + penalty * (flow == 0)
    rows, cols = np.indices(flow.shape)
    end = np.arange(len(margins))[:, None]
    matches = (end == rows.ravel()) | (end == len(left) + cols.ravel())
    ll = np.where(np.repeat(matches, repeats, axis=0), 0.0, -np.inf)
    order = np.arange(flow.size)
    if reverse:
        order = order[::-1]
    profile, counts = _fit(
        np.column_stack((ll[:, order], np.full(len(ll), -np.inf))),
        np.zeros(flow.size),
        lengths=np.r_[lengths.ravel()[order], 1.0],
        prior=(0, 0),
        omit_impossible=True,
        budget=30,
    )

    # For rate y times length L the penalty is L*y. The two end
    # derivatives at the proposed margins sum to left[i] + right[j],
    # equal to L on the support and strictly below it elsewhere.
    # The four occupied edges form a tree, so the margins fix each y.
    optimum = repeats @ np.log(margins) - repeats.sum()
    assert profile["map_stop_reason"] == "certified"
    assert -1e-9 <= optimum - profile["map_objective"] <= profile["map_gap"] + 1e-9
    assert 0 <= profile["map_gap"] <= 1e-4
    np.testing.assert_allclose(counts[:-2], (flow * lengths).ravel()[order], rtol=0, atol=1e-4)
    np.testing.assert_array_equal(counts[-2:], [0, 0])
