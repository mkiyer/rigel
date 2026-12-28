"""How many of an exon's unspliced fragments can be RNA given the spliced ones beside it: the counts, their row in the
solve, and what a library without strands makes of it."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest
from _synthetic import make_chain_parts
from scipy.integrate import quad

from rigel.calibration.region_chain import REGION
from rigel.calibration.signature import (
    BIT_EXON_NEG,
    BIT_EXON_POS,
    BIT_INTRON_NEG,
    BIT_INTRON_POS,
    RegionType,
    coarse_type_array,
)
from rigel.calibration.splice_evidence import splice_evidence
from rigel.types import Strand

POS, NEG = int(Strand.POS), int(Strand.NEG)
EXON, INTRON = BIT_EXON_POS, BIT_INTRON_POS
#: `make_chain_parts` gives RNA one length, 100 bases: a junction with room on both sides has 99 starts across it.
ROOM = 99.0
#: Starts of such a fragment inside a region of 1,000 bases, and across a boundary.
INSIDE, ACROSS = 901.0, 99.0


def _parts(signatures, sj, *, region=0.0, boundary=0.0, one_exon=None, one_exon_cut=None, **more):
    parts = make_chain_parts(signatures, region_pos=region, boundary_pos=boundary, sj=sj, **more)
    alone = dict(one_exon=one_exon, one_exon_cut=one_exon_cut)
    alone = {name: np.asarray(x, bool) for name, x in alone.items() if x is not None}
    parts.region_arrays = replace(parts.region_arrays, **alone)
    return parts


def _evidence(parts):
    from _synthetic import delta_pmf

    return splice_evidence(
        parts.chain,
        parts.statics,
        parts.geometry,
        parts.region_arrays,
        parts.sj,
        np.asarray(parts.substrate.sj.total_count, np.float64),
        delta_pmf(100, 400),
    )


def _region(r):
    return 2 * r


def _boundary(r):
    """The slot of the boundary between regions ``r`` and ``r + 1``."""
    return 2 * r + 1


# ---- by hand ----


def test_an_exon_is_read_against_the_junctions_at_both_its_ends():
    """Exon 3 lies between two introns, a junction at either end. Its 901 fragments are one a start; as RNA they predict
    one spliced fragment for each of the 2 · 99 starts across its two junctions, and 5 + 7 are seen."""
    chain = [0, EXON, INTRON, EXON, INTRON, EXON, 0]
    sj = [(1, 3, POS, 500, 500, 5.0), (3, 5, POS, 500, 500, 7.0)]
    counts = [0, 0, 0, INSIDE, 0, 0, 0]
    got = _evidence(_parts(chain, sj, region=counts))
    assert got[_region(3)] == pytest.approx([12.0, 2 * ROOM])
    # the first and the last exon have one junction each, and nothing unspliced to explain
    assert got[_region(1)] == pytest.approx([0.0, 0.0]) and got[_region(5)] == pytest.approx(
        [0.0, 0.0]
    )


def test_introns_as_dense_as_the_exon_support_its_rna_and_the_less_dense_side_decides():
    """RNA left unspliced covers the exon and the introns on both sides alike. Introns of one fragment a start and of a
    quarter of that lie beside the exon: a quarter of what its fragments predict needs no splice."""
    chain = [0, EXON, INTRON, EXON, INTRON, EXON, 0]
    sj = [(1, 3, POS, 500, 500, 0.0), (3, 5, POS, 500, 500, 0.0)]
    counts = [0, 0, INSIDE, INSIDE, INSIDE / 4, 0, 0]
    got = _evidence(_parts(chain, sj, region=counts))
    assert got[_region(3)] == pytest.approx([0.25 * 2 * ROOM, 2 * ROOM])


def test_an_intron_with_no_room_for_a_fragment_is_read_at_the_exons_own_edges():
    """A fragment has 100 bases, and each intron 60: none lies inside one, which carries no information on the RNA left
    unspliced. The fragments that cross into it do, at one a start on one side of the exon and a quarter of that on the
    other."""
    chain = [0, EXON, INTRON, EXON, INTRON, EXON, 0]
    sj = [(1, 3, POS, 500, 500, 0.0), (3, 5, POS, 500, 500, 0.0)]
    size = np.where(np.asarray(chain) == INTRON, 60.0, 1000.0)
    crossing = np.array([0, 0, ACROSS, ACROSS / 4, 0, 0])
    parts = _parts(
        chain, sj, region=[0, 0, 0, INSIDE, 0, 0, 0], boundary=crossing, region_size_bp=size
    )
    assert parts.geometry.eff_rna[_region(2)] == parts.geometry.eff_rna[_region(4)] == 0.0
    assert _evidence(parts)[_region(3)] == pytest.approx([0.25 * 2 * ROOM, 2 * ROOM])


def test_an_intron_is_not_read_against_the_splices_across_it():
    """What lies in an intron, and where one meets an exon, is unspliced there whether it is RNA or gDNA. A transcript
    that keeps its intron leaves no splice, so that none is seen does not distinguish the two."""
    chain = [0, EXON, INTRON, EXON, 0]
    got = _evidence(_parts(chain, [(1, 3, POS, 500, 500, 0.0)], region=INSIDE, boundary=ACROSS))
    assert not got[[_boundary(1), _region(2), _boundary(2)]].any()
    # the exons beside it are, and the RNA that crosses the intron as densely supports theirs
    assert got[_region(1)] == pytest.approx([ROOM, ROOM])


def test_an_exonic_block_is_one_however_it_is_cut():
    """RNA crosses an exon|exon boundary freely: both halves of a cut exon and the seam between them are read against the
    junctions the whole leaves by, and a junction between the two halves is none of them."""
    chain = [0, EXON, INTRON, EXON, EXON, INTRON, EXON, 0]
    sj = [(1, 3, POS, 500, 500, 3.0), (4, 6, POS, 500, 500, 4.0), (3, 4, POS, 500, 500, 100.0)]
    parts = _parts(chain, sj, region=[0, 0, 0, INSIDE, INSIDE, 0, 0, 0], boundary=ACROSS)
    got = _evidence(parts)
    for slot in (_region(3), _boundary(3), _region(4)):
        assert got[slot] == pytest.approx([7.0, 2 * ROOM])


def test_no_junction_no_evidence():
    """A gene of one exon, an intergenic region and a chain without a junction give no splice evidence."""
    assert not _evidence(_parts([0, EXON, 0], [], region=INSIDE)).any()
    chain = [0, EXON, INTRON, EXON, 0, EXON, 0]
    got = _evidence(_parts(chain, [(1, 3, POS, 500, 500, 1.0)], region=INSIDE, boundary=ACROSS))
    for slot in (_region(0), _region(4), _region(5), _boundary(4)):
        assert not got[slot].any()
    assert got[_region(1)].any()


def test_a_transcript_of_one_exon_leaves_its_exon_without_splice_evidence():
    """Its RNA has no junction to splice at, so the junctions beside it carry no information on how much there is. A
    transcript of the other strand is another matter."""
    chain = [0, EXON, INTRON, EXON, 0]
    sj = [(1, 3, POS, 500, 500, 1.0)]
    alone = np.zeros((5, 2), bool)
    alone[3, 0] = True
    got = _evidence(_parts(chain, sj, region=INSIDE, one_exon=alone))
    assert not got[_region(3)].any() and got[_region(1)].any()
    alone = np.zeros((5, 2), bool)
    alone[3, 1] = True
    assert _evidence(_parts(chain, sj, region=INSIDE, one_exon=alone))[_region(3)].any()


def test_two_transcripts_of_one_exon_that_abut_do_not_cross_the_cut_between_them():
    """An exon that one of them ends in and the other begins in. Neither holds a fragment that crosses there, so what does
    is read against the junctions, though a transcript of one exon lies on either side."""
    chain = [0, EXON, EXON, INTRON, EXON, 0]
    sj = [(2, 4, POS, 500, 500, 0.0)]
    alone = np.zeros((6, 2), bool)
    alone[[1, 2], 0] = True
    for crossed in (False, True):
        cut = np.zeros((6, 2), bool)
        cut[1, 0] = crossed
        got = _evidence(_parts(chain, sj, boundary=ACROSS, one_exon=alone, one_exon_cut=cut))
        assert got[_boundary(1)].any() != crossed


def test_where_both_strands_may_hold_rna_the_better_supported_is_read():
    """An exon of both strands, whose plus junction shows nothing and whose minus junction shows thirty fragments: all of
    its RNA may be of the minus strand."""
    both = BIT_EXON_POS | BIT_EXON_NEG
    chain = [0, BIT_EXON_NEG, BIT_INTRON_NEG, both, BIT_INTRON_POS, BIT_EXON_POS, 0]
    sj = [(1, 3, NEG, 500, 500, 30.0), (3, 5, POS, 500, 500, 0.0)]
    got = _evidence(_parts(chain, sj, region=[0, 0, 0, INSIDE, 0, 0, 0]))
    assert got[_region(3)] == pytest.approx([30.0, ROOM])


@pytest.mark.parametrize(
    "left, right, supported", [(1.0, 2.0, 1.0), (4.0, 3.0, 3.0), (0.0, 9.0, 0.0)]
)
def test_rna_of_a_strand_without_an_exon_here_is_as_dense_as_beside_the_exon(
    left, right, supported
):
    """The last exon of a plus gene that is never spliced lies in an intron of a minus gene, whose RNA crosses it
    unspliced. The introns on either side show how dense that RNA is, and it is all that the plus junction cannot rule
    out. An exon that the minus gene's own span ends in is not bounded on that side."""
    across = BIT_INTRON_NEG
    chain = [
        0,
        EXON,
        INTRON,
        BIT_EXON_NEG | INTRON,
        across | INTRON,
        EXON | across,
        across,
        BIT_EXON_NEG,
        0,
    ]
    sj = [(1, 5, POS, 500, 500, 0.0), (3, 7, NEG, 500, 500, 0.0)]
    density = [0, 0, 0, 0, left, 5.0, right, 0, 0]
    got = _evidence(_parts(chain, sj, region=[INSIDE * d for d in density]))
    assert got[_region(5)] == pytest.approx([supported * ROOM, 5.0 * ROOM])
    chain[6], chain[7], sj = 0, 0, sj[:1]
    got = _evidence(_parts(chain, sj, region=[INSIDE * d for d in density]))
    assert got[_region(5)] == pytest.approx([left * ROOM, 5.0 * ROOM])


# ---- against a slow count ----


def _slowly(parts):
    """The evidence slot by slot, step by step: walk the exonic block to either end and look at each junction there."""
    chain, sj = parts.chain, parts.sj
    is_region = np.asarray(chain.kind) == REGION
    obj = np.asarray(chain.obj_idx)
    sig = np.asarray(parts.region_arrays.signature)
    kind = coarse_type_array(sig)
    slot_of = {int(o): i for i, o in enumerate(obj) if is_region[i]}
    count = np.asarray(parts.geometry.unspliced_count).sum(axis=1)
    room_here = np.asarray(parts.geometry.eff_rna)
    flux = np.asarray(parts.substrate.sj.total_count, float)
    out = np.zeros((chain.n_slots, 2))

    def dense(slots):
        total = sum(room_here[i] for i in slots)
        return sum(count[i] for i in slots) / total if total > 0 else None

    def beyond(j, edge):
        inside = [slot_of[r] for r in range(sj.src_region[j] + 1, sj.dst_region[j])]
        inside = dense([i for i in inside if kind[obj[i]] == RegionType.INTRON])
        return inside if inside is not None else dense([edge]) or 0.0

    for i in range(chain.n_slots):
        density = count[i] / room_here[i] if room_here[i] > 0 else 0.0
        ends = [obj[i]] * 2 if is_region[i] else [obj[chain.left[i]], obj[chain.right[i]]]
        by_strand = []
        for strand, free, bit, column in (
            (POS, parts.statics.free_pos, BIT_EXON_POS, 0),
            (NEG, parts.statics.free_neg, BIT_EXON_NEG, 1),
        ):
            mine = [j for j in range(sj.n_sj) if sj.strand[j] == strand and sj.reach_lo[j] > 0]
            if free[i] and all(sig[r] & bit for r in ends):
                low, high = ends
                ref = parts.region_arrays.ref_id
                while low - 1 >= 0 and ref[low - 1] == ref[low] and sig[low - 1] & bit:
                    low -= 1
                while high + 1 < len(sig) and ref[high + 1] == ref[high] and sig[high + 1] & bit:
                    high += 1
                block = range(low, high + 1)
                leaving = [
                    j for j in mine if sj.src_region[j] in block and sj.dst_region[j] not in block
                ]
                entering = [
                    j for j in mine if sj.dst_region[j] in block and sj.src_region[j] not in block
                ]
                sides = [
                    [beyond(j, chain.right[slot_of[sj.src_region[j]]]) for j in leaving],
                    [beyond(j, chain.left[slot_of[sj.dst_region[j]]]) for j in entering],
                ]
                sides = [s for s in sides if s]
                room = ROOM * len(sides)
                through = min((max(s) for s in sides), default=0.0)
                others = (parts.statics.free_neg, parts.statics.free_pos)[column]
                exon = (BIT_EXON_NEG, BIT_EXON_POS)[column]
                if others[i] and not all(sig[r] & exon for r in ends):
                    # RNA of the other strand, which has no exon here: as dense as beside the block
                    beside = []
                    for end, step in ((low, chain.left), (high, chain.right)):
                        edge = step[slot_of[end]]
                        region = step[edge] if edge >= 0 else -1
                        if region >= 0 and others[region]:
                            beside.append(
                                dense([region]) if room_here[region] > 0 else dense([edge]) or 0.0
                            )
                    through = max(through, min(beside, default=np.inf))
                through = min(through, density)
                seen = sum(flux[j] for j in leaving + entering) + through * room
                alone = (
                    parts.region_arrays.one_exon
                    if is_region[i]
                    else parts.region_arrays.one_exon_cut
                )
                if alone[ends[0], column]:
                    room = 0.0
                by_strand.append((density * room / (seen + 1.0), seen, density * room))
        if by_strand:
            _, seen, expected = min(by_strand)
            if expected > 0:
                out[i] = seen, expected
    return out


@pytest.mark.parametrize("seed", range(12))
def test_the_evidence_is_the_slow_count(seed):
    """Random partitions on two references with both strands' exons and introns laid over each other."""
    rng = np.random.default_rng(seed)
    n = 40
    names = ["a"] * 23 + ["b"] * (n - 23)
    choices = [0, 1, 2, 3]
    pos, neg = (
        rng.choice(choices, n, p=[0.2, 0.4, 0.4, 0.0]),
        rng.choice(choices, n, p=[0.6, 0.2, 0.2, 0.0]),
    )
    sig = np.where(pos == 1, BIT_EXON_POS, np.where(pos == 2, BIT_INTRON_POS, 0)) | np.where(
        neg == 1, BIT_EXON_NEG, np.where(neg == 2, BIT_INTRON_NEG, 0)
    )
    sj = []
    for bit, strand in ((BIT_EXON_POS, POS), (BIT_EXON_NEG, NEG)):
        for lo, hi in ((0, 23), (23, n)):
            exons = [r for r in range(lo, hi) if sig[r] & bit]
            for _ in range(8 if len(exons) > 2 else 0):
                a, b = sorted(rng.choice(exons, 2, replace=False))
                if b > a + 1 and (a, b, strand) not in [x[:3] for x in sj]:
                    sj.append((int(a), int(b), strand, 500, 500, float(rng.integers(0, 30))))
    parts = _parts(
        sig,
        sj,
        region=rng.integers(0, 400, n).astype(float),
        boundary=rng.integers(0, 60, n - 2).astype(float),
        one_exon=rng.random((n, 2)) < 0.1,
        one_exon_cut=rng.random((n, 2)) < 0.1,
        ref_names=names,
        # some introns are shorter than a fragment
        region_size_bp=np.where(rng.random(n) < 0.3, 60.0, 1000.0),
    )
    np.testing.assert_allclose(_evidence(parts), _slowly(parts), rtol=1e-9, atol=1e-9)


# ---- the row in the solve ----


def _solved(parts, splices, prior=None, **more):
    from rigel.calibration.region_geometry import init_beliefs
    from _synthetic import make_strand_models

    from rigel.calibration.messages.silent import SilentPolicy
    from rigel.calibration.strand_balance import fit_strand_balance
    from rigel.calibration.sweep import solve_chain

    return solve_chain(
        parts.chain,
        parts.statics,
        parts.geometry,
        init_beliefs(parts.statics),
        parts.region_arrays,
        strand=fit_strand_balance(make_strand_models(0.5, 0)),
        n_grid=101,
        logodds_window=10.0,
        gdna_prior=prior,
        splices=splices,
        policy=SilentPolicy(),
        **more,
    )


@pytest.mark.parametrize("weight", [0.0, 0.3, 1.0])
@pytest.mark.parametrize(
    "seen, expected", [(0.0, 50.0), (9.0, 50.0), (9.0, 2000.0), (100.0, 150.0)]
)
def test_rna_beyond_what_is_supported_is_less_likely_in_proportion(seen, expected, weight):
    """An exon alone, no strand, no neighbour, no prior: its gDNA share is the median of the reference times ``min(1,
    (seen + 1) / ((1 − f) · expected))``, at the chance ``weight`` that such gDNA can be there at all, and times 1 for
    the rest. That bounds its RNA and is no composition of its own. At a weight of 0 it is the solution without the
    evidence, to the bit."""
    parts = _parts([0, EXON, INTRON, EXON, 0], [(1, 3, POS, 500, 500, 0.0)], region=INSIDE)
    splices = np.zeros((parts.chain.n_slots, 2))
    splices[_region(1)] = seen, expected
    got = _solved(parts, splices, splice_weight=weight)

    def density(lam):
        f = 1.0 / (1.0 + np.exp(-lam))
        room = min(1.0, (seen + 1.0) / ((1.0 - f) * expected))
        return np.sqrt(f * (1.0 - f)) * (weight * room + 1.0 - weight)

    total = quad(density, -10, 10, limit=400)[0]
    f = got.f_g[_region(1)]
    below = quad(density, -10, np.log(f / (1.0 - f)), limit=400)[0]
    assert below / total == pytest.approx(0.5, abs=0.01)
    assert not got.has_composition[_region(1)]
    if weight == 0.0:
        np.testing.assert_array_equal(got.f_g, _solved(parts, None).f_g)


def test_evidence_that_predicts_no_more_than_is_seen_is_uninformative():
    """The solution is the one without the evidence, to the bit."""
    parts = _parts([0, EXON, INTRON, EXON, 0], [(1, 3, POS, 500, 500, 0.0)], region=INSIDE)
    splices = np.zeros((parts.chain.n_slots, 2))
    splices[_region(1)] = 50.0, 51.0
    got, without = _solved(parts, splices), _solved(parts, None)
    np.testing.assert_array_equal(got.f_g, without.f_g)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -1.0])
def test_evidence_that_is_no_count_is_refused(bad):
    parts = _parts([0, EXON, INTRON, EXON, 0], [(1, 3, POS, 500, 500, 0.0)], region=INSIDE)
    splices = np.zeros((parts.chain.n_slots, 2))
    splices[3, 1] = bad
    with pytest.raises(ValueError, match="finite and non-negative"):
        _solved(parts, splices)


@pytest.mark.parametrize("weight", [-0.1, 1.1, np.nan])
def test_a_weight_that_is_no_chance_is_refused(weight):
    parts = _parts([0, EXON, INTRON, EXON, 0], [(1, 3, POS, 500, 500, 0.0)], region=INSIDE)
    with pytest.raises(ValueError, match="splice_weight"):
        _solved(parts, np.zeros((parts.chain.n_slots, 2)), splice_weight=weight)
