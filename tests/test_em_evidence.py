"""Evidence removal is a constrained likelihood comparison, never a count cutoff."""

import math
from itertools import permutations

import numpy as np
import pytest
from test_em_map_fit import _fit


def _weak_pairs(n):
    # One ambiguous row with likelihoods 1 and a=0.1, then three
    # observations exclusive to the second component. At M=4 the
    # unrestricted rates are 2/3 and 10/3. Dropping the first costs
    # log(1/0.4) + 3 log(10/12) = 0.369 nats.
    ll = np.full((4 * n, 2 * n + 1), -np.inf)
    for i in range(n):
        ll[4 * i, 2 * i : 2 * i + 2] = [0.0, math.log(0.1)]
        ll[4 * i + 1 : 4 * i + 4, 2 * i + 1] = 0
    return ll


@pytest.mark.parametrize("n", [1, 3])
def test_independent_weak_transcripts_have_independent_budgets(n):
    ll = _weak_pairs(n)
    d = np.zeros(2 * n)
    base, original = _fit(ll, d, prior=(0, 0))
    assert original[0] == pytest.approx(2 / 3, abs=1e-4)
    report = {}
    p, counts = _fit(ll, d, prior=(0, 0), sparse=True, report=report)
    exact = n * (math.log(2.5) + 3 * math.log(5 / 6))
    assert p["sparse_status"] == "removed"
    assert p["sparse_removed"] == n
    assert p["map_objective"] == base["map_objective"]
    assert p["map_objective"] - p["sparse_objective"] == pytest.approx(exact, abs=2e-4)
    assert report["sparse_transcripts"] == dict(
        seeds=2 * n, unresolved=0, removed=n, active_removed=n, grouped=0
    )
    assert p["sparse_loss_upper"] == pytest.approx(exact, abs=2e-4)
    assert p["sparse_gap"] <= 1e-4
    np.testing.assert_array_equal(counts, [0, 4] * n + [0, 0])
    np.testing.assert_array_equal(report["sparse_removed"], [1, 0] * n)
    np.testing.assert_array_equal(report["sparse_groups"], [-1, -1] * n)


@pytest.mark.parametrize("off", [0.0, -0.1])
def test_exchangeable_pair_reports_joint_mass_and_preserves_unpruned_fit(off):
    # Individual removals cost below one nat. Removing both forces
    # the locus onto a very unlikely alternative.
    ll = np.array([[0, off, -20], [off, 0, -20]] * 5)
    report = {}
    p, counts = _fit(ll, [0, 0], prior=(0, 0), sparse=True, report=report)
    assert p["sparse_status"] == "retained"
    assert p["sparse_removed"] == 0
    np.testing.assert_allclose(counts, [5, 5, 0, 0], atol=1e-6)
    np.testing.assert_array_equal(report["sparse_groups"], [0, 0])
    np.testing.assert_array_equal(report["sparse_removed"], [0, 0])


def test_follow_an_absorber_that_was_zero_in_the_full_solution():
    ll = [[0, -0.05, -np.inf]] * 10
    report = {}
    p, counts = _fit(ll, [0, 0], prior=(0, 0), sparse=True, report=report)
    assert p["sparse_removed"] == 0
    np.testing.assert_array_equal(counts, [10, 0, 0, 0])
    np.testing.assert_array_equal(report["sparse_groups"], [0, 0])


def test_only_explainer_and_direct_counts_are_protected():
    ll = _weak_pairs(1)
    report = {}
    _, counts = _fit(ll, [1, 0], prior=(0, 0), sparse=True, report=report)
    assert counts[0] > 0 and counts[1] >= 3
    np.testing.assert_array_equal(report["sparse_removed"], [0, 0])
    np.testing.assert_array_equal(report["sparse_groups"], [-1, -1])


def test_span_can_absorb_but_is_never_itself_priced():
    ll = [[0, -0.05, -np.inf]] * 10
    report = {}
    p, counts = _fit(ll, [0, 0], prior=(0, 0), synthetic=[0, 1], sparse=True, report=report)
    assert p["sparse_status"] == "removed"
    np.testing.assert_array_equal(counts, [0, 10, 0, 0])
    np.testing.assert_array_equal(report["sparse_groups"], [-1, -1])
    _, counts = _fit(ll, [0, 0], prior=(0, 0), synthetic=[1, 0], sparse=True)
    np.testing.assert_array_equal(counts, [10, 0, 0, 0])


@pytest.mark.parametrize("order", list(permutations(range(3))))
def test_identical_span_receiver_does_not_extend_the_removal_chain(order):
    # The first annotation costs 0.5 nats. Either remaining label can
    # explain the same observations. Their order cannot decide whether
    # the second annotation is forcibly excluded from the refit.
    ids = np.array(order)
    scores = np.tile([0.0, -0.05, -0.05, -np.inf], (10, 1))[:, [*ids, 3]]
    report = {}
    p, counts = _fit(
        scores,
        [0, 0, 0],
        prior=(0, 0),
        synthetic=np.array([0, 0, 1])[ids],
        sparse=True,
        report=report,
    )
    assert p["sparse_status"] == "removed"
    assert p["sparse_active_removed"] == 1
    assert p["sparse_loss_upper"] == pytest.approx(0.5, abs=2e-4)
    np.testing.assert_array_equal(report["sparse_removed"][ids.argsort()], [1, 0, 0])
    # Equal starting rates and identical scores preserve the even split here.
    np.testing.assert_allclose(counts[ids.argsort()], [0, 5, 5], atol=1e-5)


@pytest.mark.parametrize("difference", ["length", "score", "row", "admission"])
def test_a_distinct_span_does_not_end_the_removal_chain(difference):
    scores = np.tile([0.0, -0.05, -0.05, -np.inf], (10, 1))
    lengths = np.ones(4)
    if difference == "length":
        lengths[2] = 1.2
    elif difference == "score":
        scores[0, 2] = -1.0
    else:
        scores[0, 2] = -np.inf
    # The two annotations now cost at least one nat together. Protect both,
    # including the second label which started with zero mass.
    report = {}
    p, counts = _fit(
        scores,
        [0, 0, 0],
        prior=(0, 0),
        lengths=lengths,
        synthetic=[0, 0, 1],
        sparse=True,
        omit_impossible=difference == "admission",
        report=report,
    )
    assert p["sparse_status"] == "retained"
    np.testing.assert_array_equal(report["sparse_groups"], [0, 0, -1])
    np.testing.assert_allclose(counts, [10, 0, 0, 0, 0], atol=1e-5)


def test_dna_can_absorb_unless_the_grouped_prior_requires_rna():
    ll = [[0, -0.05]] * 10
    p, counts = _fit(ll, [0], prior=(0, 0), sparse=True)
    assert p["sparse_status"] == "removed"
    np.testing.assert_array_equal(counts, [0, 10, 0])
    p, counts = _fit(ll, [0], prior=(0, 1.0), sparse=True)
    assert p["sparse_removed"] == 0
    np.testing.assert_array_equal(counts, [10, 0, 0])


def test_uncertified_full_fit_never_triggers_removal():
    ll = [[math.log(1.25), -12.0], [-12.0, math.log(3.0)]]
    p, counts = _fit(
        ll, [0], prior=(0, 0.5), background=np.zeros(2), warm=1e6, budget=1, sparse=True
    )
    assert p["map_stop_reason"] != "certified"
    assert p["sparse_status"] == "uncertified"
    assert p["sparse_refits"] == 0
    assert counts[0] > 0


@pytest.mark.parametrize("offset,removed", [(-0.499, 1), (-0.5, 0), (-0.501, 0)])
def test_exact_one_nat_does_not_authorize_removal(offset, removed):
    # With only a synthetic alternative, the exact price is -2 * offset.
    p, _ = _fit([[0, offset, -np.inf]] * 2, [0, 0], prior=(0, 0), sparse=True, synthetic=[0, 1])
    assert p["sparse_removed"] == removed


def test_local_decisions_on_a_large_locus_still_require_a_full_joint_fit():
    # 260 candidates x 260 distinct rows x 260 columns exceeds the
    # full-refit work allowance. The optimum separates into 130 copies
    # of the analytic two-transcript problem, including hard exclusions.
    n = 130
    report = {}
    p, counts = _fit(_weak_pairs(n), np.zeros(2 * n), prior=(0, 0), sparse=True, report=report)
    assert p["sparse_status"] == "removed"
    assert p["sparse_local_tests"] == 2 * n
    assert p["sparse_unresolved"] == 0
    assert p["sparse_refits"] == 1
    assert p["sparse_removed"] == n
    assert p["sparse_loss_upper"] == pytest.approx(
        n * (math.log(2.5) + 3 * math.log(5 / 6)), abs=2e-4
    )
    np.testing.assert_array_equal(report["sparse_removed"], [1, 0] * n)
    np.testing.assert_array_equal(counts, [0, 4] * n + [0, 0])


def test_work_limit_preserves_large_unanchored_fit():
    ll = _weak_pairs(130)
    # No guaranteed assigned mass. The local bound must not extrapolate
    # outside the regime in which its tangent is a valid upper bound.
    d = np.zeros(260)
    bg = np.full(len(ll), -10.0)
    base, expected = _fit(ll, d, background=bg, prior=(0, 0))
    p, counts = _fit(ll, d, background=bg, prior=(0, 0), sparse=True)
    assert base["map_stop_reason"] == "certified"
    assert p["sparse_status"] == "work_limit"
    assert p["sparse_removed"] == p["sparse_refits"] == p["sparse_local_tests"] == 0
    np.testing.assert_array_equal(counts, expected)


def test_native_evidence_selection_requires_an_explicit_synthetic_mask():
    with pytest.raises(ValueError, match="synthetic mask"):
        _fit(_weak_pairs(1), [0, 0], prior=(0, 0), sparse=True, synthetic=[])
