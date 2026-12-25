"""The premise of a composition message, that one composition holds on both sides of a face, and what it costs.

A recipient with a claim of its own reads the message under a law of how far apart the two compositions may lie: one
and the same at even odds, otherwise a normal displacement of any scale the grid resolves, every octave alike
(``transfer_rows.h``, ``Premise``). So strong evidence at the recipient outweighs a neighbour it contradicts, however
many reads the neighbour holds, and weak evidence does not. A recipient with no claim has nothing to set against the
message and takes it as sent.
"""

from dataclasses import replace

import numpy as np
import pytest
from scipy.special import expit, logsumexp
from scipy.stats import norm

from _transfer_harness import (
    FORWARD,
    SPLICE_OUT,
    TRANSPORT,
    BlockContext,
    _ctx_of,
    _full_policy,
    _prepared,
    _rule,
    _with_alt_splice_sites,
)
from rigel._solve_impl import testing as R
from rigel.calibration.messages.transfer import Library, TransferPolicy

KAPPA = 0.01  # the share of RNA on column 0: RNA lies on column 1


def _chain(boundary, intron, exon=(3, 90)):
    """An exon, its boundary and an intron with these strand counts. Every slot has as many places for a DNA fragment as
    for an RNA one, so a composition crosses each face unchanged."""
    return BlockContext(
        eff_gdna=np.array([300.0, 200.0, 700.0]),
        eff_rna=np.array([300.0, 200.0, 700.0]),
        sj_count=np.zeros((3, 2)),
        sj_count_lo=np.zeros((3, 2)),
        sj_count_hi=np.zeros((3, 2)),
        route_rate_lo=np.zeros((3, 2)),
        route_rate_hi=np.zeros((3, 2)),
        unspliced_count=np.array([exon, boundary, intron], np.float64),
        spliced_count=np.zeros((3, 2)),
        left=np.array([-1, 0, 1]),
        right=np.array([1, 2, -1]),
        is_boundary=np.array([False, True, False]),
        is_exon_region=np.array([True, False, False]),
        free_pos=np.ones(3, dtype=bool),
        free_neg=np.zeros(3, dtype=bool),
        exon_pos=np.array([True, False, False]),
        exon_neg=np.zeros(3, dtype=bool),
        boundary_flags=np.zeros(3, dtype=np.uint16),
        strand_live=True,
        has_own_composition=np.array([sum(c) > 0 for c in (exon, boundary, intron)]),
        n_grid=161,
        logodds_window=8.0,
    )


def _prepare(ctx):
    return _prepared(TransferPolicy(KAPPA), ctx, Library(0.1, 0.2, True))


def _dna_share(prepared, slot, *sent):
    """The slot's most likely DNA share given its own strands and the rows it received."""
    own = prepared.own[slot]
    rows = [r for r in (own, *sent) if r is not None]
    return expit(prepared.faces.lam[np.argmax(np.sum(rows, axis=0))])


def test_a_boundary_with_strands_of_its_own_is_not_overruled_by_a_deep_intron():
    """A boundary whose 47 fragments lie 1 : 46 on the strands is RNA by some 28 nats, beside an intron whose 345 lie
    192 : 153 and are DNA. The intron holds seven times the reads, and not one of them lies on the boundary."""
    prepared = _prepare(_chain(boundary=(1, 46), intron=(192, 153)))
    sent = _rule(prepared, 2, 1)
    assert _dna_share(prepared, 2) > 0.95, "the intron is DNA by its own strands"
    assert _dna_share(prepared, 1) < 0.1, "the boundary is RNA by its own strands"
    assert _dna_share(prepared, 1, sent) < 0.1, "the intron's reads overruled the boundary's own"


@pytest.mark.parametrize("boundary", [(0, 1), (0, 2), (1, 2)])
def test_a_read_or_two_do_not_overrule_the_neighbour(boundary):
    """One or two reads on the RNA strand are no evidence against an intron that is plainly DNA."""
    prepared = _prepare(_chain(boundary=boundary, intron=(192, 153)))
    assert prepared.own[1] is not None
    assert _dna_share(prepared, 1, _rule(prepared, 2, 1)) > 0.9


def test_evidence_at_the_recipient_wins_in_proportion_to_its_own_reads_alone():
    """How many reads on the RNA strand a boundary needs to be read as RNA does not grow with the neighbour's depth."""

    def needed(depth):
        intron = (depth * 0.5, depth * 0.5)
        for n in range(1, 60):
            prepared = _prepare(_chain(boundary=(0, n), intron=intron))
            if _dna_share(prepared, 1, _rule(prepared, 2, 1)) < 0.5:
                return n
        raise AssertionError(f"60 reads do not outweigh an intron of {depth}")

    shallow, deep = needed(200), needed(200_000)
    assert 3 < shallow <= deep <= shallow + 4, (shallow, deep)


@pytest.mark.parametrize("counts", [(192, 153), (3, 90), (40, 80)])
def test_a_recipient_without_a_claim_receives_the_row_as_sent(counts):
    """Nothing at a boundary without a read of its own can contradict the intron: its row crosses unchanged."""
    prepared = _prepare(_chain(boundary=(0, 0), intron=counts))
    assert prepared.own[1] is None
    own = prepared.own[2]
    np.testing.assert_allclose(_rule(prepared, 2, 1), own - own.max(), rtol=0, atol=1e-12)


def _by_quadrature(sent):
    """The law's definition on the grid, with no closed form: even odds of no displacement, else a normal one whose
    log scale is uniform from one step to the grid's span; past either end the sent row keeps its end value."""
    K = sent.size
    reach = 40 * K
    at = np.arange(-reach, reach + 1)
    node, weight = np.polynomial.legendre.leggauss(400)
    log_scale = 0.5 * (node + 1.0) * np.log(K - 1.0)
    chance = 0.5 * weight @ norm.pdf(at, scale=np.exp(log_scale)[:, None])
    assert chance.sum() == pytest.approx(1.0, abs=1e-7)
    weights = 0.5 * chance + 0.5 * (at == 0)
    padded = np.r_[np.full(reach, sent[0]), sent, np.full(reach, sent[-1])]
    out = np.array([logsumexp(padded[j : j + 2 * reach + 1], b=weights) for j in range(K)])
    return out - out.max()


@pytest.mark.parametrize("K", [3, 4, 25])
@pytest.mark.parametrize("shape", ["spike", "ramp", "step", "two peaks"])
def test_the_row_read_is_the_law_applied_to_the_row_sent(K, shape):
    x = np.linspace(0.0, 1.0, K)
    sent = {
        "spike": np.where(np.arange(K) == K // 2, 0.0, -900.0),
        "ramp": -30.0 * x,
        "step": np.where(x < 0.4, -50.0, 0.0),
        "two peaks": -np.minimum(80.0 * x, 60.0 * (1.0 - x) + 1.0),
    }[shape]
    np.testing.assert_allclose(R.premise_row(sent), _by_quadrature(sent), rtol=0, atol=2e-6)


def test_the_law_costs_a_composition_the_neighbour_supports_no_more_than_its_even_odds():
    """Whatever was sent, the row read is never more than ln 2 below it, and nothing is ruled out: far from a spike the
    cost is some eight nats, the same however sharp the spike."""
    rng = np.random.default_rng(20261222)
    for _ in range(50):
        sent = np.cumsum(rng.normal(0.0, rng.choice([0.1, 1.0, 10.0]), 101))
        sent -= sent.max()
        assert np.all(R.premise_row(sent) >= sent - np.log(2.0) - 1e-12)
    spike = np.where(np.arange(101) == 50, 0.0, -np.inf)
    read = R.premise_row(spike)
    assert np.argmax(read) == 50 and -9.0 < read.min() < -5.0
    np.testing.assert_allclose(read, R.premise_row(np.maximum(spike, -1e6)), rtol=0, atol=1e-12)


@pytest.mark.parametrize("K", [1, 2])
def test_a_grid_too_short_to_hold_a_scale_reads_the_row_as_sent(K):
    sent = np.array([-3.0, 0.0])[-K:]
    np.testing.assert_allclose(R.premise_row(sent), sent, rtol=0, atol=1e-12)


def test_every_composition_rule_is_read_under_the_premise(sweep_inputs):
    """On the toy, with and without alternative splice sites: at every face with a composition rule, whatever its kind,
    what a recipient with a claim reads is the law applied to what one without a claim receives."""
    policy, _, _ = _full_policy(sweep_inputs)
    kinds, unread = set(), 0
    for ctx in (
        _ctx_of(sweep_inputs),
        _with_alt_splice_sites(_ctx_of(sweep_inputs)),
    ):
        prepared = _prepared(policy, ctx)
        for s, i in prepared.faces.pairs():
            sent = _rule(prepared, s, i, claim=None)
            got = _rule(prepared, s, i)
            assert (sent is None) == (got is None), (s, i)
            if sent is None:
                continue
            if prepared.own[i] is None:
                unread += 1
                np.testing.assert_array_equal(got, sent)
                continue
            kinds.add(prepared.faces.kind_at(s, i))
            np.testing.assert_allclose(got, R.premise_row(sent), rtol=0, atol=1e-12)
            assert np.abs(got - sent).max() > 1e-3, (s, i)
    assert unread and kinds == {FORWARD, TRANSPORT, SPLICE_OUT}, (unread, kinds)


def test_what_a_claim_holds_does_not_alter_the_message():
    """A boundary reads the intron alike whichever composition it holds itself, and however surely: one fragment or
    forty-seven, on either strand."""
    base = _chain(boundary=(20, 27), intron=(192, 153))
    read = _rule(_prepare(base), 2, 1)
    for held in ((1.0, 46.0), (46.0, 1.0), (0.0, 1.0)):
        counts = np.array([[3.0, 90.0], held, [192.0, 153.0]])
        other = _prepare(replace(base, unspliced_count=counts))
        assert other.own[1] is not None
        np.testing.assert_array_equal(_rule(other, 2, 1), read)
