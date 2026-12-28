"""The strand term where a place's split scatters (`native/transfer_rows.h`'s ``StrandLaw``), which the solve, the messages
and the introns' departure read, and the binomial that it is at a spread of 0.

The split of a place lies ``spread`` from the one its composition leads to expect, whatever it holds. A slot whose RNA is of
one strand holds each composition against the observed split at what its fragments are worth there, which reads it nearly as
the beta-binomial of that mean and spread does. A slot open to both strands takes its two counts at what they are worth at
the split they show. So what the strands say of one slot is bounded, and they inform by how far the expected split moves
from ½, never by how even one object's split is."""

from __future__ import annotations

import numpy as np
import pytest
from _psi_reference import blank_rows
from scipy.optimize import brentq
from scipy.special import expit, log_expit, rel_entr
from scipy.stats import betabinom

from rigel._solve_impl import testing

LAM = np.linspace(-12.0, 12.0, 121)


def _call(function, plus, minus, open_plus, open_minus, kappa, spread, out, lam=LAM):
    rows = blank_rows(0, lam)
    m = len(plus)
    function(
        np.asarray(plus, np.float64),
        np.asarray(minus, np.float64),
        np.broadcast_to(open_plus, m).copy(),
        np.broadcast_to(open_minus, m).copy(),
        kappa,
        lam,
        None,
        None,
        rows.slot,
        rows.profile_pos,
        rows.has_pos,
        rows.profile_neg,
        rows.has_neg,
        rows.u,
        rows.total,
        rows.opportunity,
        rows.rho_ref,
        24,
        out,
        spread=spread,
    )
    return out


def _term(plus, minus, on_plus, kappa, spread):
    """The strand term over ``LAM`` of one slot whose RNA is of one strand, up to a constant."""
    out = _call(
        testing.psi_marginal,
        [plus],
        [minus],
        on_plus,
        not on_plus,
        kappa,
        spread,
        np.zeros((1, LAM.size, 3)),
    )
    return out[0, :, 0] - 0.5 * (log_expit(LAM) + log_expit(-LAM))


def _solve(plus, minus, open_plus, open_minus, kappa, spread):
    out = np.zeros((len(plus), 5))
    return _call(testing.psi_solve, plus, minus, open_plus, open_minus, kappa, spread, out)[:, 0]


def _capped(plus, minus, on_plus, kappa, spread):
    """The two counts, those on the column that the slot's RNA is not on up to where the mean of its place's own rate, a
    Beta law's, is ½."""
    size, wrong = kappa * (1.0 - kappa) / spread**2 - 1.0, min(kappa, 1.0 - kappa)
    own_is_plus = on_plus == (kappa > 0.5)
    own, other = (plus, minus) if own_is_plus else (minus, plus)

    def past_even(x):
        return (wrong * size + x) / (size + own + x) - 0.5

    if past_even(other) > 0.0:
        other = brentq(past_even, 0.0, other, xtol=1e-12, rtol=1e-14)
    return (own, other) if own_is_plus else (other, own)


def _expected(on_plus, kappa):
    """The share of a slot's fragments on the plus column at every composition of ``LAM``."""
    share = expit(LAM)
    return 0.5 * share + (1.0 - share) * (kappa if on_plus else 1.0 - kappa)


LAWS = pytest.mark.parametrize(
    "kappa, spread", [(7e-4, 3.7e-3), (0.0167, 0.0197), (0.9, 0.05), (0.6, 0.1), (0.8, 0.173)]
)


@LAWS
@pytest.mark.parametrize(
    "plus, minus",
    [(0, 1), (3, 0), (7, 5), (40, 60), (900, 200), (3_000, 2_900), (1, 100_000), (5_557, 0)],
)
def test_each_composition_is_held_against_the_split_at_what_the_fragments_are_worth_there(
    kappa, spread, plus, minus
):
    for on_plus in (True, False):
        u, v = _capped(plus, minus, on_plus, kappa, spread)
        n, q, p = u + v, u / (u + v), _expected(on_plus, kappa)
        worth = n / (1.0 + max(n - 1.0, 0.0) * spread**2 / (p * (1.0 - p)))
        want = -worth * (rel_entr(q, p) + rel_entr(1.0 - q, 1.0 - p))
        got = _term(plus, minus, on_plus, kappa, spread)
        near = want > want.max() - 50.0
        assert near.sum() > 2
        np.testing.assert_allclose(got[near], want[near], atol=1e-7)


def _shares(plus, n, kappa, spread):
    """The gDNA share of a slot, mean and standard deviation, by the solve's term and by the beta-binomial of the same mean
    and spread, both at the solve's own reference and with no other evidence."""
    p, prior = _expected(True, kappa), 0.5 * (log_expit(LAM) + log_expit(-LAM))
    size = p * (1.0 - p) / spread**2 - 1.0
    law = betabinom.logpmf(plus, n, p * size, (1.0 - p) * size)
    for log_likelihood in (_term(plus, n - plus, True, kappa, spread), law):
        weight = np.exp(log_likelihood - log_likelihood.max() + prior)
        weight /= weight.sum()
        mean = weight @ expit(LAM)
        yield mean, np.sqrt(weight @ (expit(LAM) - mean) ** 2)


@LAWS
def test_it_reads_a_slot_nearly_as_the_beta_binomial_of_that_mean_and_spread_does(kappa, spread):
    """At RNA's own split, at gDNA's and between, the means lie within half of a standard deviation, most far closer, and the
    standard deviations within a fifth."""
    for n in (1, 12, 300, 50_000):
        for q in (kappa, 0.7 * kappa + 0.15, 0.5):
            (mean, width), (want, known) = _shares(round(n * q), n, kappa, spread)
            assert abs(mean - want) < 0.5 * known and width == pytest.approx(known, rel=0.2)


def test_the_two_differ_most_where_the_rate_is_far_smaller_than_the_spread():
    """There the beta-binomial's tail beside 0 is long, and a split a few spreads from the RNA's rate leaves it more gDNA: of
    50,000 fragments, 222 of them on the other strand, it reads 478 ± 248 as gDNA and the solve's term 302 ± 266. No split
    between RNA's and gDNA's lies much further off than that one, in standard deviations."""
    kappa, spread, n = 7e-4, 3.7e-3, 50_000
    (mean, width), (want, known) = _shares(222, n, kappa, spread)
    assert n * mean == pytest.approx(302, abs=1) and n * width == pytest.approx(266, abs=1)
    assert n * want == pytest.approx(478, abs=1) and n * known == pytest.approx(248, abs=1)
    off = []
    for plus in np.unique(np.geomspace(n * kappa, 0.5 * n, 60).astype(int)):
        (mean, _), (want, known) = _shares(plus, n, kappa, spread)
        off.append((mean - want) / known)
    assert -0.75 < min(off) < -0.7 and max(off) < 0.1


@LAWS
def test_so_many_fragments_show_a_split_as_surely_as_a_place_that_scatters_does(kappa, spread):
    """The split of ``n`` fragments whose place's own rate scatters about κ has the variance that ``n/(1 + (n − 1)·ρ)``
    fragments of one that does not would have, ``ρ = spread²/(κ(1 − κ))``, at every depth."""
    rng = np.random.default_rng(3)
    size = kappa * (1.0 - kappa) / spread**2 - 1.0
    place = rng.beta(kappa * size, (1.0 - kappa) * size, 400_000)
    for n in (2, 30, 1_000, 100_000):
        seen = np.var(rng.binomial(n, place) / n)
        assert seen == pytest.approx(
            kappa * (1.0 - kappa) / n + spread**2 * (1.0 - 1.0 / n), rel=0.1
        )


@LAWS
def test_a_slot_wholly_on_the_other_strand_is_not_the_rna_it_admits(kappa, spread):
    """Its fragments are those of an unannotated RNA of the other strand, and are left to gDNA. A beta-binomial would take
    them for the RNA that the slot admits: beside a rate near 0 its tail is so long. Here the fragments on the other column
    count only until the place's own rate would pass ½. Further ones say nothing, and a single one counts as it is."""
    up = kappa < 0.5
    most = abs(1.0 - 2.0 * kappa) * (kappa * (1.0 - kappa) / spread**2 - 1.0)

    def at(n, own=0.0):
        return _solve([n if up else own], [own if up else n], True, False, kappa, spread)[0]

    assert at(5_557.0) > 0.5 > at(0.0, own=5_557.0)
    assert at(most) == pytest.approx(at(10.0 * most), rel=1e-12) == at(1e6)
    alone = _solve([float(up)], [float(not up)], True, False, kappa, 0.0)[0]
    assert at(1.0) == pytest.approx(alone, rel=1e-9)


@LAWS
def test_where_both_strands_may_hold_rna_the_counts_are_taken_at_what_they_are_worth(kappa, spread):
    """At the split they show, but no nearer 0 or 1 than RNA of one strand leads to expect."""
    edge = min(kappa, 1.0 - kappa)
    for plus, minus in ((40.0, 60.0), (900.0, 200.0), (1.0, 100_000.0)):
        n = plus + minus
        p = min(max(plus / n, edge), 1.0 - edge)
        worth = 1.0 / (1.0 + (n - 1.0) * spread**2 / (p * (1.0 - p)))
        weighed = _solve([worth * plus], [worth * minus], True, True, kappa, 0.0)
        got = _solve([plus], [minus], True, True, kappa, spread)
        np.testing.assert_allclose(got, weighed, rtol=1e-12)


def test_a_spread_that_vanishes_is_the_binomial():
    """0 is the binomial to the bit, whatever is counted, and a spread too small to matter moves no share."""
    rng = np.random.default_rng(1)
    n = np.maximum(1.0, np.exp(rng.normal(2.5, 2.2, 3_000)).astype(int))
    plus, up = (
        rng.binomial(n.astype(int), rng.random(n.size)).astype(float),
        rng.random(n.size) < 0.5,
    )
    default = np.zeros((n.size, 5))
    rows = blank_rows(0, LAM)
    testing.psi_solve(
        plus, n - plus, up, ~up, 0.98, LAM, None, None, rows.slot, rows.profile_pos, rows.has_pos, rows.profile_neg,
        rows.has_neg, rows.u, rows.total, rows.opportunity, rows.rho_ref, 24, default,
    )  # fmt: skip
    np.testing.assert_array_equal(_solve(plus, n - plus, up, ~up, 0.98, 0.0), default[:, 0])
    np.testing.assert_allclose(
        _solve(plus, n - plus, up, ~up, 0.98, 1e-9), default[:, 0], atol=1e-9
    )


@pytest.mark.parametrize("both", [False, True])
def test_the_strands_of_one_place_say_no_more_than_its_split_may_be_off(both):
    """An even split in a library that keeps 60 % of its strands. Taken at one rate it is gDNA, the surer the more
    fragments there are. Where a place's split may lie 0.1 off, as far as the rate lies from ½, a million say as little as
    a thousand, and the slot stays open."""
    n = np.array([1e1, 1e2, 1e3, 1e4, 1e5, 1e6])
    sure = _solve(n / 2, n / 2, True, both, 0.6, 0.0)
    open_ = _solve(n / 2, n / 2, True, both, 0.6, 0.1)
    assert np.all(np.diff(sure) > 0.0) and sure[-1] > 0.99
    assert np.ptp(open_[2:]) < 0.01 and open_.max() < 0.65
    # and at a tenth of that spread the evidence is 2,500 fragments', whatever is counted
    some = _solve(n / 2, n / 2, True, both, 0.6, 0.01)
    np.testing.assert_allclose(
        some[-1], _solve([1_250.0], [1_250.0], True, both, 0.6, 0.0)[0], atol=0.02
    )


def test_an_even_split_is_no_evidence_where_the_strands_say_nothing():
    """The term depends on how far the expected split moves, not on how even one object's is: as κ nears ½ at a given
    spread every composition becomes as likely as another, at any depth."""
    for n in (10, 1_000, 100_000):
        moves = [
            np.ptp(_term(n // 2, n // 2, True, 0.5 + off, 0.03)) for off in (0.03, 0.003, 0.0003)
        ]
        assert moves[0] < 0.6 and moves[1] < 0.01 and moves[2] < 1e-3


def test_a_spread_is_a_number():
    for bad in (-0.1, np.nan, np.inf):
        with pytest.raises(ValueError, match="spread"):
            _solve([3.0], [4.0], True, False, 0.1, bad)
