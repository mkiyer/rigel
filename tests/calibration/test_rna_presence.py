"""How often an object of an annotation class holds RNA: what certifies one, the classes, and the fit.

`rna_presence` holds the parts of the no-RNA hypothesis that are not the solve: which slots a spliced molecule
certifies (`certified`), which slots share one rate (`presence_class`), the rate of largest marginal likelihood per
class (`fit_presence`), and the hypothesis's prior odds as the kernel takes them (`atom_log_odds`). The certification
rules are read off a hand-built chain in which each rule certifies slots no other rule reaches; the fit is read against
closed forms and a planted share.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest
from _synthetic import make_chain_parts

from rigel.calibration.region_chain import REGION
from rigel.calibration.rna_presence import (
    atom_log_odds,
    certified,
    fit_presence,
    presence_class,
)
from rigel.calibration.signature import (
    BIT_EXON_NEG,
    BIT_EXON_POS,
    BIT_INTRON_NEG,
    BIT_INTRON_POS,
)
from rigel.config import CONSTANTS
from rigel.types import Strand

POS, NEG = int(Strand.POS), int(Strand.NEG)

# Region r is slot 2r, and the boundary between regions r and r + 1 is slot 2r + 1.
#   region   0           1      2        3       4      5       6      7             8
SIGNATURES = [
    0,
    BIT_EXON_POS,
    BIT_EXON_POS | BIT_EXON_NEG,
    BIT_INTRON_POS,
    BIT_EXON_POS,
    BIT_INTRON_POS,
    BIT_EXON_POS,
    BIT_EXON_POS | BIT_INTRON_NEG,
    0,
]


def _region(r: int) -> int:
    return 2 * r


def _boundary(r: int) -> int:
    """The slot of the boundary between regions ``r`` and ``r + 1``."""
    return 2 * r + 1


def _chain(*, sj=None, boundary_spliced=0.0, signatures=SIGNATURES, ref_names=None):
    return make_chain_parts(
        signatures,
        region_pos=5.0,
        region_neg=5.0,
        boundary_pos=1.0,
        boundary_neg=1.0,
        boundary_spliced=boundary_spliced,
        sj=sj,
        ref_names=ref_names,
    )


def _certified(parts, signatures=SIGNATURES) -> set[int]:
    held = certified(parts.chain, parts.statics, parts.geometry, np.asarray(signatures))
    return set(np.flatnonzero(held).tolist())


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# What a spliced molecule certifies
# ══════════════════════════════════════════════════════════════════════════════════════════════════════


def test_nothing_spliced_certifies_nothing():
    """An unspliced fragment certifies nothing, for its origin is what is to be inferred: a chain with counts everywhere
    and no spliced molecule has no certified slot."""
    assert _certified(_chain()) == set()


def test_a_spliced_crossing_certifies_its_boundary_and_both_regions_it_joins():
    """A molecule that crossed the boundary between regions 4 (an exon) and 5 (an intron) contiguously and spliced
    elsewhere lay in both: the boundary and both regions hold RNA. The exon is a block of its own, so nothing else
    is certified."""
    spliced = np.zeros(len(SIGNATURES) - 1)
    spliced[4] = 3.0
    assert _certified(_chain(boundary_spliced=spliced)) == {
        _region(4),
        _boundary(4),
        _region(5),
    }


def test_a_junctions_flux_certifies_the_region_its_body_lies_in_and_the_block_that_region_is_in():
    """A junction from region 2 to region 6 leaves the boundary right of region 2 and enters the one left of region 6.
    Its molecules' bodies lie in regions 2 and 6, not in the introns under the junction, and they did not cross either
    boundary: the low end's flux certifies the low neighbour, the high end's the high one. RNA crosses an exon|exon
    boundary freely, so each certified exon certifies its exonic block: regions 1 and 2 with the boundary between them,
    and regions 6 and 7 with theirs."""
    got = _certified(_chain(sj=[(2, 6, POS, 100.0, 100.0, 7.0)]))
    assert got == {
        _region(1),
        _boundary(1),
        _region(2),
        _region(6),
        _boundary(6),
        _region(7),
    }
    # the junction's own two boundaries, the introns it spans and the exon between them: none of them
    for slot in (_boundary(2), _region(3), _boundary(3), _region(4), _boundary(4), _region(5)):
        assert slot not in got
    assert _boundary(5) not in got


def test_a_block_ends_where_the_exons_end():
    """The spread stops at the first slot that is not an exon region or an exon|exon boundary: the intergenic|exon
    boundary before region 1 and the exon|intron boundary after region 2 are outside the block, as are the regions
    beyond them."""
    got = _certified(_chain(sj=[(2, 6, POS, 100.0, 100.0, 7.0)]))
    for slot in (_region(0), _boundary(0), _boundary(2), _boundary(7), _region(8)):
        assert slot not in got


def test_a_molecule_certifies_no_exon_that_only_the_other_strand_has():
    """Two genes' exons join end to end, + then an overlap then −, and one + molecule spliced into the first. It is RNA of
    the + strand, which reaches the overlap and stops there: the exon only − has, and the boundary before it, which no +
    RNA crosses, stay uncertified. A − junction certifies the mirror image, and both together the whole run."""
    signatures = [
        BIT_EXON_POS,
        BIT_INTRON_POS,
        BIT_EXON_POS,
        BIT_EXON_POS | BIT_EXON_NEG,
        BIT_EXON_NEG,
        BIT_INTRON_NEG,
        BIT_EXON_NEG,
    ]
    pos, neg = (0, 2, POS, 100.0, 100.0, 7.0), (4, 6, NEG, 100.0, 100.0, 7.0)
    plus = _certified(_chain(signatures=signatures, sj=[pos]), signatures)
    minus = _certified(_chain(signatures=signatures, sj=[neg]), signatures)
    assert plus == {_region(0), _region(2), _boundary(2), _region(3)}
    assert minus == {_region(3), _boundary(3), _region(4), _region(6)}
    both = _chain(signatures=signatures, sj=[pos, neg])
    assert _certified(both, signatures) == plus | minus


def test_a_crossing_is_evidence_for_each_strand_that_can_cross_there():
    """A spliced molecule that also crossed the boundary between an exon of + alone and the overlap can only be +: the
    exon of − alone beyond the overlap is not certified. One that crossed inside the overlap may be either strand's."""
    signatures = [
        0,
        BIT_EXON_POS,
        BIT_EXON_POS | BIT_EXON_NEG,
        BIT_EXON_POS | BIT_EXON_NEG,
        BIT_EXON_NEG,
        0,
    ]

    def crossing(at: int) -> set[int]:
        spliced = np.zeros(len(signatures) - 1)
        spliced[at] = 2.0
        return _certified(_chain(signatures=signatures, boundary_spliced=spliced), signatures)

    overlap = {_region(2), _boundary(2), _region(3)}
    assert crossing(1) == {_region(1), _boundary(1)} | overlap
    assert crossing(2) == {_region(1), _boundary(1)} | overlap | {_boundary(3), _region(4)}


@pytest.mark.parametrize("crossed", [1, 4, 6])
def test_a_crossing_certifies_alike_whichever_strand_its_read_aligned_to(crossed):
    """The two columns of the spliced crossings are the genome strands their reads aligned to. A protocol without strands
    fills both and a stranded one either, so a crossing in the second column certifies what one in the first does."""
    spliced = np.zeros(len(SIGNATURES) - 1)
    spliced[crossed] = 3.0
    parts = _chain(boundary_spliced=spliced)
    first = parts.geometry.spliced_count
    held = _certified(parts)
    assert {_region(crossed), _boundary(crossed), _region(crossed + 1)} <= held
    for count in (first[:, ::-1], first + first[:, ::-1]):
        parts.geometry = replace(parts.geometry, spliced_count=count)
        assert _certified(parts) == held


def test_a_block_does_not_run_from_one_reference_into_the_next():
    """A reference ends on a region and the next begins on one, so the two are consecutive slots with no boundary
    between them. An exon that ends one reference and an exon that begins the next are not one block."""
    signatures = [0, BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS, BIT_EXON_POS, 0]
    parts = _chain(
        signatures=signatures,
        ref_names=["chr1"] * 4 + ["chr2"] * 2,
        sj=[(1, 3, POS, 100.0, 100.0, 4.0)],
    )
    kind = np.asarray(parts.chain.kind)
    obj = np.asarray(parts.chain.obj_idx)
    got = certified(parts.chain, parts.statics, parts.geometry, np.asarray(signatures))
    region_slot = {int(obj[i]): int(i) for i in np.flatnonzero(kind == REGION)}
    assert got[region_slot[1]] and got[region_slot[3]]
    assert region_slot[4] == region_slot[3] + 1  # consecutive slots, no boundary between them
    assert not got[region_slot[4]]
    assert int(got.sum()) == 2


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# The classes
# ══════════════════════════════════════════════════════════════════════════════════════════════════════


def test_a_class_is_the_annotation_class_apart_for_both_strand_slots():
    """Regions of one type that admit the same number of strands share a class; a boundary's class is the unordered
    pair of types it joins; a slot that admits RNA on both strands is a class apart from one that admits a single
    strand; and no region shares a class with a boundary."""
    parts = _chain()
    label = presence_class(parts.chain, parts.statics)
    # single-strand exons
    assert label[_region(1)] == label[_region(4)] == label[_region(6)]
    # both-strand exons, apart from the single-strand ones
    assert label[_region(2)] == label[_region(7)] != label[_region(1)]
    # introns
    assert label[_region(3)] == label[_region(5)] != label[_region(1)]
    # exon|intron and intron|exon are one class: the pair is unordered
    assert label[_boundary(2)] == label[_boundary(3)] == label[_boundary(4)] == label[_boundary(5)]
    # an exon|exon boundary is its own class; boundary 1 admits one strand (region 1 is + only)
    assert label[_boundary(1)] != label[_boundary(2)]
    is_region = np.asarray(parts.chain.kind) == REGION
    assert not set(label[is_region].tolist()) & set(label[~is_region].tolist())
    # the same exon|exon pair on one strand and on both: regions 1|2 share only +
    both = _chain(
        signatures=[
            0,
            BIT_EXON_POS | BIT_EXON_NEG,
            BIT_EXON_POS | BIT_INTRON_NEG,
            BIT_EXON_POS,
            0,
        ]
    )
    label = presence_class(both.chain, both.statics)
    assert label[_boundary(1)] != label[_boundary(2)]


def test_a_class_is_the_same_on_either_strand():
    """A class counts the strands that may hold RNA and does not distinguish them: the same annotation with its two
    strands exchanged has the same classes, slot by slot."""
    other = {
        BIT_EXON_POS: BIT_EXON_NEG,
        BIT_EXON_NEG: BIT_EXON_POS,
        BIT_INTRON_POS: BIT_INTRON_NEG,
        BIT_INTRON_NEG: BIT_INTRON_POS,
    }
    exchanged = [sum(to for bit, to in other.items() if s & bit) for s in SIGNATURES]
    there, here = (_chain(signatures=s) for s in (exchanged, SIGNATURES))
    np.testing.assert_array_equal(
        presence_class(there.chain, there.statics), presence_class(here.chain, here.statics)
    )


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# The fit
# ══════════════════════════════════════════════════════════════════════════════════════════════════════


def test_a_class_with_no_eligible_slot_has_no_hypothesis():
    """A slot that is not eligible reads 1: it is solved as one that holds RNA, so it carries no atom. That is every
    slot of a class none of whose slots is eligible, and each ineligible slot of a class that has some."""
    label = np.array([0, 0, 0, 1, 1])
    eligible = np.array([True, True, False, False, False])
    presence = fit_presence(label, eligible, np.array([0.3, -0.2, 5.0, 5.0, np.nan]))
    assert np.all(presence[[2, 3, 4]] == 1.0)
    assert np.all((presence[[0, 1]] > 0.0) & (presence[[0, 1]] < 1.0))
    assert presence[0] == presence[1]


def test_one_pseudo_slot_on_each_side_decides_a_class_with_no_evidence():
    """A slot whose Bayes factor is 1 carries no information, so a class of such slots reads the prior's mode: ½,
    between one pseudo-slot that holds RNA and one that does not."""
    assert CONSTANTS.calibration.presence_pseudo_slots == 1.0
    presence = fit_presence(np.zeros(7, np.int64), np.ones(7, bool), np.zeros(7))
    np.testing.assert_allclose(presence, 0.5, rtol=0, atol=1e-12)


@pytest.mark.parametrize("n", [1, 8, 500])
def test_a_class_whose_slots_all_agree_is_held_inside_the_unit_interval(n):
    """Every slot decisively without RNA, the class reads ``1/(n + 2)``; every slot decisively with it, ``(n + 1)/
    (n + 2)``: the pseudo-slots keep the odds finite. Log odds of ±1000 are beyond what ``exp`` can hold and are read
    without overflow."""
    label, eligible = np.zeros(n, np.int64), np.ones(n, bool)
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        none = fit_presence(label, eligible, np.full(n, 1000.0))
        every = fit_presence(label, eligible, np.full(n, -1000.0))
    np.testing.assert_allclose(none, 1.0 / (n + 2), rtol=1e-9)
    np.testing.assert_allclose(every, (n + 1.0) / (n + 2), rtol=1e-9)


def test_decisive_slots_train_the_class_at_both_limits():
    """The class is fitted on all uncertified solved slots. Replacing either decisive log odds
    by its mathematical limit leaves the class estimate unchanged."""
    labels = np.zeros(5, np.int64)
    eligible = np.ones(5, bool)
    odds = np.array([-np.inf, -np.inf, 0.0, np.inf, np.inf])
    at_limit = fit_presence(labels, eligible, odds)
    np.testing.assert_allclose(at_limit, 0.5, atol=1e-15)
    finite = fit_presence(labels, eligible, np.clip(odds, -1000.0, 1000.0))
    np.testing.assert_array_equal(at_limit, finite)
    np.testing.assert_allclose(fit_presence(labels, eligible, [-np.inf] * 4 + [np.inf]), 5 / 7)


def test_an_eligible_slot_the_sweep_did_not_solve_is_refused():
    """The sweep writes odds at every slot it solves, so an eligible slot with none was called eligible by a gate
    that is not the sweep's. An unsolved slot that is not eligible is expected and ignored."""
    label = np.zeros(3, np.int64)
    log_odds = np.array([0.1, np.nan, -0.3])
    with pytest.raises(ValueError, match="did not solve"):
        fit_presence(label, np.ones(3, bool), log_odds)
    presence = fit_presence(label, np.array([True, False, True]), log_odds)
    assert presence[1] == 1.0 and 0.0 < presence[0] < 1.0


def _planted(rng, n: int, share: float, shift: float = 3.0) -> np.ndarray:
    """``n`` slots' log Bayes factors, no RNA against RNA, where ``share`` of them hold RNA: each slot's datum is
    ``N(0, 1)`` without RNA and ``N(shift, 1)`` with it, so its log Bayes factor is ``shift²/2 − shift·x``."""
    holds = rng.random(n) < share
    x = rng.normal(np.where(holds, shift, 0.0), 1.0)
    return 0.5 * shift * shift - shift * x


def test_the_fit_recovers_a_planted_share_in_each_class():
    """Three classes of 4,000 eligible slots with 10 %, 40 % and 90 % of them holding RNA, interleaved with slots that
    are not eligible: each class reads its own share within its sampling error, and the ineligible slots read 1."""
    rng = np.random.default_rng(5)
    shares = {3: 0.1, 8: 0.4, 11: 0.9}
    n = 4000
    label = np.repeat(list(shares), n + 50)
    eligible = np.tile(np.arange(n + 50) < n, len(shares))
    log_odds = np.concatenate(
        [np.append(_planted(rng, n, share), np.full(50, 9.0)) for share in shares.values()]
    )
    order = rng.permutation(label.shape[0])
    presence = np.empty(label.shape[0])
    presence[order] = fit_presence(label[order], eligible[order], log_odds[order])
    for q, share in shares.items():
        fitted = np.unique(presence[(label == q) & eligible])
        assert fitted.shape == (1,), "one rate per class"
        assert fitted[0] == pytest.approx(share, abs=0.03), (q, fitted[0])
    assert np.all(presence[~eligible] == 1.0)


def test_the_fit_is_the_marginal_likelihoods_maximum():
    """The fitted rate is the mode of ``Σ log(ε + (1 − ε)·BF_i) + log ε + log(1 − ε)``: no rate on a fine grid of the
    unit interval scores higher."""
    rng = np.random.default_rng(9)
    log_odds = _planted(rng, 300, 0.25, shift=1.5)
    fitted = fit_presence(np.zeros(300, np.int64), np.ones(300, bool), log_odds)[0]

    def score(eps):
        return float(np.logaddexp(np.log(eps), np.log1p(-eps) + log_odds).sum()) + float(
            np.log(eps) + np.log1p(-eps)
        )

    grid = np.linspace(1e-4, 1.0 - 1e-4, 9999)
    best = grid[int(np.argmax([score(e) for e in grid]))]
    assert abs(fitted - best) <= 1.0e-4, (fitted, best)
    assert score(fitted) >= max(score(e) for e in grid) - 1e-9


def test_a_slot_offered_the_hypothesis_in_part_enters_the_fit_in_part():
    """A slot to which the hypothesis applies at a chance ``c`` holds no RNA with the prior probability ``c·(1 − ε)``. The
    fitted rate is the mode of the marginal likelihood under these priors, and the slot's own share is what they leave. At
    a chance of nothing the slot has no atom and teaches the others nothing, and at one it is as any other."""
    rng = np.random.default_rng(4)
    log_odds = _planted(rng, 300, 0.25, shift=1.5)
    offered = np.where(np.arange(300) % 3 == 0, 0.3, 1.0)
    label, every = np.zeros(300, np.int64), np.ones(300, bool)
    got = fit_presence(label, every, log_odds, offered)
    fitted = got[1]
    np.testing.assert_allclose(1.0 - got, offered * (1.0 - fitted), rtol=1e-12)

    def score(eps):
        none = offered * (1.0 - eps)
        return float(np.log(none * np.exp(log_odds) + 1.0 - none).sum()) + float(
            np.log(eps) + np.log1p(-eps)
        )

    grid = np.linspace(1e-4, 1.0 - 1e-4, 9999)
    best = grid[int(np.argmax([score(e) for e in grid]))]
    assert abs(fitted - best) <= 1.0e-4
    without = fit_presence(label, every, log_odds, np.where(offered < 1.0, 0.0, 1.0))
    assert np.all(without[offered < 1.0] == 1.0)
    alone = fit_presence(label[offered == 1.0], every[offered == 1.0], log_odds[offered == 1.0])
    assert without[1] == pytest.approx(alone[0], abs=1e-9)
    np.testing.assert_array_equal(
        fit_presence(label, every, log_odds, np.ones(300)), fit_presence(label, every, log_odds)
    )


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# The hypothesis's prior odds
# ══════════════════════════════════════════════════════════════════════════════════════════════════════


def test_the_atom_is_handed_over_as_the_prior_odds_of_no_rna():
    """``log((1 − ε)/ε)``, even odds at ½. A slot that holds RNA for certain has no atom."""
    presence = np.array([0.5, 0.2, 0.9, 1.0])
    got = atom_log_odds(presence)
    np.testing.assert_allclose(got[:3], [0.0, np.log(4.0), -np.log(9.0)], rtol=1e-12)
    assert got[0] == 0.0 and got[3] == -np.inf


@pytest.mark.parametrize("share", [0.0, -0.1, 1.5, np.nan])
def test_a_share_outside_the_unit_interval_is_refused(share):
    """At 0 no object of the class could hold RNA and the atom's odds are infinite; the fit's pseudo-slots never
    return it, and a hand-set one is refused by name."""
    with pytest.raises(ValueError, match=r"lies in \(0, 1\]"):
        atom_log_odds(np.array([0.5, share]))
