"""Gate for ``other_strand``: what an object's two strands say for RNA of the strand its annotation admits none on.

The evidence is held to its definition by quadrature, the share to objects drawn at a known one. What the capture reader
makes of it is in ``test_capture_efficiency``."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import binom

from rigel.calibration.other_strand import (
    other_strand_evidence,
    other_strand_share,
    strand_columns,
    strand_vote,
)


def _evidence(own, other, kappa: float = 0.99) -> np.ndarray:
    """Of objects on the plus strand."""
    own, other = np.broadcast_arrays(np.asarray(own, float), np.asarray(other, float))
    plus = np.ones(own.size, bool)
    return other_strand_evidence(own.ravel(), other.ravel(), plus, ~plus, kappa)


def _integral(a: int, n: int, share) -> float:
    """The chance of ``a`` of ``n`` on the own strand's column, where a fragment lies there at ``share(t)``, ``t`` flat on
    [0, 1]."""
    t = np.linspace(0.0, 1.0, 2001)
    peak = t[np.argmax(binom.pmf(a, n, share(t)))]
    return quad(lambda t: binom.pmf(a, n, share(t)), 0.0, 1.0, points=[peak], limit=200)[0]


@pytest.mark.parametrize("kappa", [0.6, 0.99, 1.0])
@pytest.mark.parametrize("own, other", [(0, 2), (1, 1), (3, 9), (12, 1), (40, 38), (0, 60)])
def test_the_evidence_is_its_definition(own, other, kappa):
    """By direct integration, given that a fragment lies against the strand: gDNA with RNA of the object's own or without
    it, against the other strand's RNA with it or without. The own RNA's share ``t`` of itself and what lies on the other
    column, whichever that is, is flat."""
    n = own + other

    def laws(a):
        gdna = binom.pmf(a, n, 0.5)
        # a share t of the own RNA beside 1 - t of gDNA on either column
        beside_gdna = _integral(a, n, lambda t: (t * kappa + (1.0 - t)) / (2.0 - t))
        across = _integral(a, n, lambda f: 0.5 * f + (1.0 - f) * (1.0 - kappa))
        beside_rna = _integral(a, n, lambda t: t * kappa + (1.0 - t) * (1.0 - kappa))
        return np.array([gdna + beside_gdna, across + beside_rna]) / 2.0

    without, some = laws(own) / (1.0 - laws(n))
    assert _evidence(own, other, kappa)[0] == pytest.approx(np.log(some / without), rel=1e-7)


def test_the_strands_tell_the_other_strands_rna_from_gdna():
    """gDNA lies on both strands, alone or beside RNA of the object's own strand. What lies on the other strand alone, or
    there and hardly less on its own, is RNA."""
    assert _evidence(20, 20)[0] < -1.0
    assert _evidence(0, 20)[0] > 5.0 and _evidence(5, 40)[0] > 5.0
    assert np.all(np.diff(_evidence(np.arange(21), 20)) < 0.0)
    # beside plenty of its own RNA they cannot tell, and lean neither way
    assert np.abs(_evidence([2000, 20000], [20, 2])).max() < 0.05


@pytest.mark.parametrize(
    "case, given",
    [
        ("both strands annotated", dict(free_neg=np.ones(3, bool))),
        ("neither strand annotated", dict(free_pos=np.zeros(3, bool))),
        ("nothing on the other column", dict(minus=np.zeros(3))),
        ("a single fragment", dict(plus=np.zeros(3), minus=np.ones(3))),
        ("no fragment", dict(plus=np.zeros(3), minus=np.zeros(3))),
        ("a library without strands", dict(kappa=0.5)),
    ],
)
def test_strands_that_cannot_say_say_nothing(case, given):
    args = dict(
        plus=np.array([0.0, 3.0, 9.0]),
        minus=np.array([9.0, 5.0, 4.0]),
        free_pos=np.ones(3, bool),
        free_neg=np.zeros(3, bool),
        kappa=0.99,
    )
    assert np.all(other_strand_evidence(**args) != 0.0)
    np.testing.assert_array_equal(other_strand_evidence(**args | given), 0.0, err_msg=case)


def test_which_strand_and_which_protocol_make_no_difference():
    """The genome turned over, and the protocol that reads the other strand of every RNA, say the same."""
    rng = np.random.default_rng(1)
    plus, minus = rng.poisson(6.0, (2, 200)).astype(float)
    pos = rng.random(200) < 0.5
    want = other_strand_evidence(plus, minus, pos, ~pos, 0.97)
    assert np.unique(want).size > 50
    np.testing.assert_array_equal(other_strand_evidence(minus, plus, ~pos, pos, 0.97), want)
    np.testing.assert_allclose(
        other_strand_evidence(minus, plus, pos, ~pos, 1.0 - 0.97), want, rtol=1e-9
    )


def _drawn(rng, size: int, gdna: float, own: float, other: float, kappa: float = 0.99):
    """Objects of a mean ``gdna`` fragments, half holding RNA of their own and ``other`` of the other strand's."""
    dna, rna = rng.poisson(gdna, size), rng.poisson(own * (rng.random(size) < 0.5))
    across = rng.poisson(other, size)
    up = rng.binomial(dna, 0.5) + rng.binomial(rna, kappa) + rng.binomial(across, 1.0 - kappa)
    return up.astype(float), (dna + rna + across - up).astype(float)


@pytest.mark.parametrize("gdna", [0.3, 1.0, 5.0, 60.0])
@pytest.mark.parametrize("rna", [0.0, 30.0])
def test_gdna_is_not_the_other_strands_rna(gdna, rna):
    """gDNA, shallow or deep, half of the objects with RNA of their own beside it: none of the other strand's is read. A
    shallow object is looked at only because its one or two fragments happen to lie on the other column, and read without
    regard to that most of them would hold it. Where no object holds RNA of its own, as in no library, a few in a hundred
    may seem to, and hardly one is likelier to than not."""
    rng = np.random.default_rng(2)
    own, other = _drawn(rng, 20000, gdna, rna, 0.0)
    shows = other > 0.0
    evidence = _evidence(own, other)
    share = other_strand_share(evidence, shows.astype(float))
    assert share < (0.03 if rna > 0.0 else 0.2)
    assert np.average(strand_vote(evidence, share) < 1.0, weights=shows) < 0.01


@pytest.mark.parametrize("held", [0.2, 0.6, 1.0])
def test_the_share_of_objects_that_hold_it_is_found(held):
    """A part of the objects hold the other strand's RNA and no gDNA to speak of, the rest gDNA."""
    rng = np.random.default_rng(3)
    size = 6000
    at = rng.random(size) < held
    dna, rna = _drawn(rng, size, 12.0, 20.0, 0.0), _drawn(rng, size, 0.1, 20.0, 12.0)
    own, other = (np.where(at, a, b) for a, b in zip(rna, dna))
    evidence = _evidence(own, other)
    share = other_strand_share(evidence, (other > 0.0).astype(float))
    vote = strand_vote(evidence, share)
    # an object with plenty of its own RNA says little, and the share stays short of 1 where all of them hold it
    assert share == pytest.approx(held, abs=0.1) if held < 1.0 else share > 0.7
    # and which they are, where the object's own strand holds less than gDNA would lay there, or as much
    assert np.mean(vote[at & (own < other)] < 1.0) > 0.9
    if held < 1.0:
        assert np.mean(vote[~at] == 1.0) > 0.75


def test_a_set_that_says_little_stands_at_even_odds():
    """One object sure to hold the other strand's RNA and one sure not to are counted beside the set. So one that says
    nothing stands at a half, a lone object that leans one way moves it little, and many that lean together settle it."""
    assert other_strand_share(np.zeros(1000), np.ones(1000)) == pytest.approx(0.5, abs=1e-12)
    assert 0.5 < other_strand_share(np.array([0.7]), np.ones(1)) < 0.6
    assert other_strand_share(np.full(1000, 0.7), np.ones(1000)) > 0.99
    # an object counts as far as it is looked at
    evidence = np.array([8.0, 8.0, -4.0, 0.0])
    assert 0.5 < other_strand_share(evidence, np.array([1.0, 1.0, 1.0, 0.0])) < 0.75
    assert other_strand_share(evidence, np.array([0.0, 0.0, 1.0, 1.0])) < 0.5
    # nothing overflows
    assert other_strand_share(np.array([800.0, -800.0]), np.ones(2)) == pytest.approx(0.5)
    assert other_strand_share(np.full(50, 800.0), np.ones(50)) == pytest.approx(51 / 52)


def test_an_objects_word_is_taken_by_the_odds_of_gdna():
    """In full from even odds up, and below by the odds, so that no share of the set switches its members off at once. An
    object whose strands say nothing takes the set's odds."""
    evidence = np.array([0.0, np.log(3.0), -np.log(3.0)])
    np.testing.assert_allclose(strand_vote(evidence, 0.8), [1 / 4, 1 / 12, 3 / 4], rtol=1e-12)
    np.testing.assert_allclose(strand_vote(evidence, 0.5), [1.0, 1 / 3, 1.0], rtol=1e-12)
    np.testing.assert_allclose(strand_vote(evidence, 0.2), 1.0, rtol=1e-12)
    share = np.linspace(0.01, 0.99, 981)
    silent = np.array([strand_vote(np.zeros(1), s)[0] for s in share])
    assert np.all(np.diff(silent) <= 0.0) and np.abs(np.diff(silent)).max() < 0.005
    np.testing.assert_array_equal(strand_vote(np.array([-800.0, 800.0]), 0.5), [1.0, 0.0])


def test_the_columns_are_those_of_an_objects_own_strand():
    """An object of one strand has its RNA on one column but for the channel's error. Where both strands' RNA may lie, or
    none, and in a library without strands, neither column is the other one: the lesser is handed over, with no error."""
    plus, minus = np.array([9.0, 9.0, 9.0, 2.0]), np.array([1.0, 1.0, 4.0, 6.0])
    pos, neg = np.array([True, False, True, False]), np.array([False, True, True, False])
    for kappa, other in ((0.99, [1.0, 9.0, 4.0, 2.0]), (0.01, [9.0, 1.0, 4.0, 2.0])):
        got = strand_columns(plus, minus, pos, neg, kappa)
        np.testing.assert_array_equal(got[0], [10.0, 10.0, 13.0, 8.0])
        np.testing.assert_array_equal(got[1], other)
        np.testing.assert_allclose(got[2], [0.01, 0.01, -1.0, -1.0], rtol=1e-12)
    _, other, error = strand_columns(plus, minus, pos, neg, 0.5)
    np.testing.assert_array_equal(other, [1.0, 1.0, 4.0, 2.0])
    np.testing.assert_array_equal(error, -1.0)
