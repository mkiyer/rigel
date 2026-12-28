"""Whether the boundaries of the exons are raised.

Capture raises the gDNA that crosses an exon's boundaries, those with intergenic space, the gene's edges, and those with
introns. RNA past a gene's annotated end raises the first kind alone, and RNA that keeps its introns the second. As far as
the strands of a library tell, gDNA shows on the column that RNA reaches by the strand error alone, and RNA raises
neither. For the rest, how often both kinds are raised shows whether gDNA was captured: how often, never how many.
"""

from __future__ import annotations

import importlib
from dataclasses import replace

import numpy as np
import pytest
from _synthetic import make_strand_models, make_synthetic_payload, make_synthetic_sj, spike_pmf
from scipy.special import expit
from scipy.stats import binom, nbinom

from rigel.calibration.gdna_density import (
    BackgroundLaw,
    above_background,
    background_chance,
    excess_share_gain,
)
from rigel.calibration.intron_departure import DepartureFit
from rigel.calibration.lock_departure import LockFit
from rigel.calibration.region_chain import BOUNDARY, REGION, RegionChain
from rigel.calibration.region_geometry import RegionGeometry, RegionStatics
from rigel.calibration.signature import RegionType
from rigel.calibration.strand_balance import StrandBalance, fit_strand_balance
from rigel.config import CalibrationConfig

#: the module, which the package's function of the same name shadows
calibrate_module = importlib.import_module("rigel.calibration.calibrate")


def _make_chain_and_statics(
    region_types: list[RegionType],
    free_pos_r: list[bool],
    free_neg_r: list[bool],
) -> tuple[RegionChain, RegionStatics]:
    """Build a single-reference alternating R B R B ... R chain and statics."""
    n_r = len(region_types)
    n_b = n_r - 1
    n_slots = n_r + n_b
    kind = np.empty(n_slots, dtype=np.int8)
    obj_idx = np.empty(n_slots, dtype=np.int64)
    left = np.full(n_slots, -1, dtype=np.int64)
    right = np.full(n_slots, -1, dtype=np.int64)
    rtype = np.zeros(n_slots, dtype=np.int8)
    fp = np.zeros(n_slots, dtype=bool)
    fn = np.zeros(n_slots, dtype=bool)
    flags = np.zeros(n_slots, dtype=np.uint16)

    for s in range(n_slots):
        if s > 0:
            left[s] = s - 1
        if s + 1 < n_slots:
            right[s] = s + 1
        if s % 2 == 0:
            r = s // 2
            kind[s] = REGION
            obj_idx[s] = r
            rtype[s] = int(region_types[r])
            fp[s] = free_pos_r[r]
            fn[s] = free_neg_r[r]
        else:
            b = s // 2
            kind[s] = BOUNDARY
            obj_idx[s] = b
            rtype[s] = int(RegionType.INTERGENIC)
            fp[s] = free_pos_r[b] and free_pos_r[b + 1]
            fn[s] = free_neg_r[b] and free_neg_r[b + 1]

    chain = RegionChain(
        kind=kind,
        obj_idx=obj_idx,
        left=left,
        right=right,
        n_regions_total=n_r,
        n_boundaries_total=n_b,
    )
    statics = RegionStatics(
        n_slots=n_slots,
        free_pos=fp,
        free_neg=fn,
        boundary_flags=flags,
        region_type=rtype,
    )
    return chain, statics


def _empty_geometry(n_slots: int) -> RegionGeometry:
    z2 = np.zeros((n_slots, 2), dtype=np.float64)
    return RegionGeometry(
        n_slots=n_slots,
        unspliced_count=z2.copy(),
        eff_gdna=np.full(n_slots, 200.0, dtype=np.float64),
        eff_rna=np.full(n_slots, 200.0, dtype=np.float64),
        spliced_count=z2.copy(),
        sj_count=z2.copy(),
        sj_count_lo=z2.copy(),
        sj_count_hi=z2.copy(),
        route_rate_lo=z2.copy(),
        route_rate_hi=z2.copy(),
    )


def _genes(
    n_genes: int,
    raised: int,
    raised_intergenic: int = 0,
    others: int | None = None,
    kind: str = "edges",
    rate: float = 1e-3,
):
    """``n_genes`` genes of two exons with 1 kb of intergenic space between them, at the background except ``raised`` of
    the ``2 n_genes`` boundaries of one kind, ``others`` of the ``2 n_genes`` of the other kind (all of them unless given)
    and ``raised_intergenic`` of the gaps, which hold twenty times its count. ``kind`` is ``edges``, the exons' boundaries
    with intergenic space, or ``introns``. No exon shows a splice."""
    types, plus = [RegionType.INTERGENIC], [False]
    for _ in range(n_genes):
        types += [RegionType.EXON, RegionType.INTRON, RegionType.EXON, RegionType.INTERGENIC]
        plus += [True, True, True, False]
    chain, statics = _make_chain_and_statics(types, plus, [False] * len(types))
    geometry = _empty_geometry(chain.n_slots)
    geometry.eff_gdna[:] = 1000.0
    unspliced = np.asarray(statics.region_type) == RegionType.EXON
    boundary = np.flatnonzero(np.asarray(chain.kind) == BOUNDARY).reshape(-1, 4)
    of = dict(edges=boundary[:, [0, 3]].ravel(), introns=boundary[:, [1, 2]].ravel())
    other = of["introns" if kind == "edges" else "edges"]
    region = np.flatnonzero(np.asarray(chain.kind) == REGION)
    gap = region[np.asarray(statics.region_type)[region] == RegionType.INTERGENIC]
    count = np.full(chain.n_slots, 1000.0 * rate)
    count[of[kind][:raised]] *= 20.0
    count[other[:others]] *= 20.0
    count[gap[:raised_intergenic]] *= 20.0
    geometry.unspliced_count[:] = (0.5 * count)[:, None]
    background = BackgroundLaw(
        log_rate=float(np.log(rate)),
        size=100.0,
        departure=0.01,
        pooled_rate=rate,
        n_objects=gap.size,
        kept=float(gap.size),
        total_exposure=1000.0 * gap.size,
    )
    return chain, statics, geometry, background, unspliced


def _strands(sense: float, scatter: float = 0.0) -> StrandBalance:
    """A library whose RNA lies on its own strand at the rate ``sense``, known from a million fragments, and one place's
    rate ``scatter`` from it."""
    return StrandBalance(
        rna_sense_frac=sense, n_observations=10**6, fallback_used=False, scatter=scatter
    )


def _locks(kept: np.ndarray) -> LockFit:
    """The locks of a library: each stands for the part ``kept``."""
    none = np.zeros(kept.size)
    return LockFit(0.0, kept.size, 0.0, none, kept, kept, 1.0 - kept, none, none)


def _chance(
    *library, sense: float = 0.5, scatter: float = 0.0, kept: np.ndarray | None = None
) -> float:
    """The chance that the boundaries are raised, both kinds of them. The library has no strands unless ``sense`` says
    so, and where no RNA is annotated its fragments are gDNA as far as the locks stand, ``kept``."""
    locks = _locks(np.ones(library[0].n_slots) if kept is None else kept)
    return calibrate_module._boundaries_raised(*library, locks, _strands(sense, scatter))


KINDS = pytest.mark.parametrize("kind", ["edges", "introns"])


@KINDS
def test_capture_shows_in_the_rate_of_raised_boundaries_and_not_in_a_count_of_them(kind):
    """The same 30 raised boundaries are capture among 100 genes and a genome's ordinary exceptions among 2,000. The
    other kind is raised throughout, so what is tested is this one."""
    assert _chance(*_genes(100, 30, kind=kind)) > 0.5
    assert _chance(*_genes(2000, 30, kind=kind)) < 0.5
    assert _chance(*_genes(2000, 400, kind=kind)) > 0.5
    assert _chance(*_genes(2000, 0, kind=kind)) < 0.5


@KINDS
def test_one_raised_boundary_of_a_two_gene_genome_is_not_capture(kind):
    """Three gaps hardly measure how often an uncaptured object is raised, so one boundary of four is little evidence."""
    assert _chance(*_genes(2, 1, kind=kind)) < 0.5
    assert _chance(*_genes(2, 4, kind=kind)) > 0.5


@KINDS
def test_boundaries_raised_no_more_often_than_intergenic_regions_are_not_capture(kind):
    """A zero-gDNA library's misplaced fragments raise a few per cent of everything. The intergenic share is the
    control: the share that reads as capture over a clean background does not over one raised as often."""
    assert _chance(*_genes(500, 60, kind=kind)) > 0.5
    assert _chance(*_genes(500, 60, raised_intergenic=30, kind=kind)) < 0.5


@KINDS
def test_boundaries_raised_as_often_as_objects_depart_by_themselves_are_not_capture(kind):
    """A hundredth of all objects leave the background for reasons of their own, 40 of 4,000 boundaries. Fifty-five are
    within that rate's noise, though no intergenic region is raised beside them."""
    assert _chance(*_genes(2000, 55, kind=kind)) < 0.5


@KINDS
def test_rna_raises_one_kind_of_boundary_and_capture_both(kind):
    """RNA runs past every annotated end where the annotation holds coding sequences alone, and an unspliced transcript
    crosses the boundaries with its introns. Neither is capture, however often it raises its own kind."""
    assert _chance(*_genes(500, 1000, others=1000, kind=kind)) > 0.99
    assert _chance(*_genes(500, 1000, others=0, kind=kind)) < 0.05


def test_an_exon_that_shows_a_splice_is_no_evidence_of_capture():
    """Real yeast without capture: RNA runs past every annotated end and some of it keeps its intron, so every boundary is
    raised. Nearly every exon with a junction shows splices. The few that show none are at the background, and they
    decide. Where a tenth of the exons shows none and capture raises them, they decide the other way."""
    chain, statics, geometry, background, unspliced = _genes(200, 400)
    exons = np.flatnonzero(unspliced)
    unspliced[exons[40:]] = False
    assert _chance(chain, statics, geometry, background, unspliced) > 0.99
    boundary = np.flatnonzero(np.asarray(chain.kind) == BOUNDARY).reshape(-1, 4)
    geometry.unspliced_count[boundary[:20, [1, 2]].ravel()] = 0.5  # the background's one fragment
    assert _chance(chain, statics, geometry, background, unspliced) < 0.1


@pytest.mark.parametrize(("sense", "scatter"), [(0.99, 0.0), (0.02, 0.01), (0.9, 0.05)])
def test_the_strands_raise_what_the_background_and_rnas_strand_error_leave_over(sense, scatter):
    """By scipy's negative binomial, at random counts of up to thousands on either column: a slot is raised where the
    column that its RNA reaches by the strand error alone holds more than half of the background and that error explain,
    and a departure is likelier. Where no RNA is annotated the fuller column is taken for RNA's, and a lock that stands
    counts whole. Neither column is the other's when the genome is read backwards."""
    rng, n = np.random.default_rng(3), 1500
    chain, statics = _make_chain_and_statics([RegionType.EXON] * n, [True] * n, [True] * n)
    pos, neg = rng.random((2, chain.n_slots)) < 0.6
    statics = replace(statics, free_pos=pos, free_neg=neg)
    geometry = _empty_geometry(chain.n_slots)
    geometry.eff_gdna[:] = 1000.0
    geometry.unspliced_count[:] = np.floor(10.0 ** rng.uniform(-0.5, 3.5, (pos.size, 2)))
    law, kept = _genes(1, 0)[3], rng.random(pos.size) * (rng.random(pos.size) < 0.5)
    plus, minus = geometry.unspliced_count.T
    right, eps, half = (
        max(sense, 1.0 - sense),
        law.departure,
        0.5,
    )  # of one fragment, the background here
    on_plus = np.where(pos == neg, plus > minus, pos == (sense > 0.5))
    own, other = np.where(on_plus, (plus, minus), (minus, plus))
    rna = own / right
    mean = half + (1.0 - right) * rna
    size = mean**2 / (half**2 / law.size + (scatter * rna) ** 2)
    raised = (other > mean) & (
        eps / (other + 1.0) > (1.0 - eps) * nbinom.pmf(other, size, size / (size + mean))
    )
    whole = np.floor(kept * (plus + minus))
    kept = whole / np.maximum(plus + minus, 1.0)
    stands = (whole > 1.0) & (
        eps / (whole + 1.0) > (1.0 - eps) * nbinom.pmf(whole, law.size, law.size / (law.size + 1.0))
    )
    raised |= stands & ~pos & ~neg
    given = law, _locks(kept), _strands(sense, scatter)
    found = calibrate_module._raised_by_strands(statics, geometry, *given)
    assert 200 < raised.sum() < pos.size - 200 and (stands & ~pos & ~neg).sum() > 50
    np.testing.assert_array_equal(found, raised)
    geometry.unspliced_count[:] = geometry.unspliced_count[:, ::-1].copy()
    turned = replace(statics, free_pos=neg, free_neg=pos)
    np.testing.assert_array_equal(
        calibrate_module._raised_by_strands(turned, geometry, *given), raised
    )


@pytest.mark.parametrize("sense", [0.95, 0.9, 0.12])
def test_the_strand_errors_of_much_rna_raise_no_boundary(sense):
    """An uncaptured library that keeps nine tenths of its strands. RNA runs past the annotated ends and keeps its
    introns, from ten fragments at a boundary to ten thousand, and at each its strand rate is a little off the library's.
    Its errors are then hundreds of fragments on the wrong strand, where the background is one. By their counts the
    boundaries are all raised. By the strands none is."""
    rng, scatter = np.random.default_rng(7), 0.02
    chain, statics, geometry, background, unspliced = library = _genes(300, 0, others=0)
    boundary = np.flatnonzero(np.asarray(chain.kind) == BOUNDARY)
    rate = np.clip(sense + scatter * rng.normal(size=boundary.size), 0.0, 1.0)
    held = rng.poisson(10.0 ** rng.uniform(1.0, 4.0, boundary.size))
    plus = rng.binomial(held, rate)
    geometry.unspliced_count[boundary] += np.column_stack([plus, held - plus])
    kept = np.ones(chain.n_slots)
    kept[boundary.reshape(-1, 4)[:, [0, 3]]] = 0.0  # the locks have found the RNA past the ends
    assert _chance(*library) > 0.99
    left = 1.0 - _strands(sense, scatter).information
    assert _chance(*library, sense=sense, scatter=scatter, kept=kept) < left + 0.05


@pytest.mark.parametrize("sense", [0.99, 0.02])
@pytest.mark.parametrize("splices", [False, True])
def test_rna_on_one_strand_raises_no_boundary_of_a_stranded_library(sense, splices):
    """An uncaptured library whose RNA keeps its introns and runs past every annotated end: it raises both kinds of
    boundary twentyfold. Without strands that is capture. With strands it is RNA, for it lies on one of them, and the
    locks have found as much past the ends. Capture raises gDNA, on both strands, and is seen under the same RNA, at
    exons that show splices as well as at others."""
    captured, bare = _genes(200, 400), _genes(200, 0, others=0)
    boundary = np.flatnonzero(np.asarray(bare[0].kind) == BOUNDARY).reshape(-1, 4)
    edges, inside = boundary[:, [0, 3]].ravel(), boundary[:, [1, 2]].ravel()
    for chain, statics, geometry, background, unspliced in (captured, bare):
        for at in (edges, inside):
            geometry.unspliced_count[at] += 20.0 * np.array([sense, 1.0 - sense])
        kept = np.ones(chain.n_slots)
        kept[edges] = 0.0  # none is gDNA alone
        library = chain, statics, geometry, background, unspliced & (not splices)
        chance = _chance(*library, sense=sense, kept=kept)
        if geometry is captured[2]:
            assert chance > 0.9
        else:
            assert chance < 0.1
            assert splices or _chance(*library) > 0.99


@pytest.mark.parametrize("sense", [0.99, 0.02])
def test_the_strands_reading_is_held_against_the_genes_and_the_intergenic_regions_too(sense):
    """In a stranded library, as without strands: a quarter of the genes, those with an intron, show a third for the
    others; an intron with no room for a fragment is none; the intergenic regions are read by their strands as the
    boundaries are, so RNA there that no annotation holds sets no bar; and all of them are compared, whether or not they
    hold a fragment."""
    chain, statics, geometry, background, unspliced = library = _genes(200, 400)
    intron = np.flatnonzero(np.asarray(statics.region_type) == RegionType.INTRON)
    assert _chance(*library, sense=sense) > 0.99
    geometry.eff_gdna[intron[50:]] = 0.0
    assert _chance(*library, sense=sense) == pytest.approx(1.0 / 3.0, abs=0.01)

    chain, statics, geometry, background, unspliced = library = _genes(200, 400, others=0)
    boundary = np.flatnonzero(np.asarray(chain.kind) == BOUNDARY).reshape(-1, 4)
    intron = np.flatnonzero(np.asarray(statics.region_type) == RegionType.INTRON)
    geometry.eff_gdna[intron[:100]] = 0.0
    geometry.unspliced_count[boundary[:100, [1, 2]].ravel()] *= 20.0
    assert _chance(*library, sense=sense) < 0.1

    library = _genes(200, 60, raised_intergenic=60, others=60)
    chain, statics, geometry, background, unspliced = library
    gap, kept = np.flatnonzero(np.asarray(chain.kind) == REGION)[::4][:60], np.ones(chain.n_slots)
    assert _chance(*library, sense=sense) < 0.1
    geometry.unspliced_count[gap] = 20.0 * np.array([sense, 1.0 - sense])
    kept[gap] = 0.0  # what lies there is RNA, as the locks have found
    assert _chance(*library, sense=sense, kept=kept) > 0.9

    library = _genes(1000, 0, others=0, rate=1e-5)
    chain, statics, geometry, background, unspliced = library
    boundary = np.flatnonzero(np.asarray(chain.kind) == BOUNDARY)
    gap = np.flatnonzero(np.asarray(chain.kind) == REGION)[::4]
    for at, much in ((gap, 12), (boundary, 480)):
        geometry.unspliced_count[at] = 0.0
        geometry.unspliced_count[at[: 8 * much]] = 0.5
        geometry.unspliced_count[at[:much]] = 3.0
    assert _chance(*library, sense=sense) > 0.9


def test_where_rna_of_both_strands_may_lie_the_strands_say_nothing():
    """Two transcripts of opposite strands share every gene, and both keep their introns: every boundary with an intron
    holds fragments on either column. The strands cannot tell that from gDNA, so these boundaries are left out."""
    chain, statics, geometry, background, unspliced = _genes(200, 400)
    both = np.asarray(statics.free_pos).copy()
    assert _chance(chain, statics, geometry, background, unspliced & False, sense=0.99) > 0.9
    statics = replace(statics, free_neg=both)
    assert _chance(chain, statics, geometry, background, unspliced & False, sense=0.99) < 0.1


def test_what_the_strands_show_counts_for_no_more_than_they_are_worth():
    """Every exon shows splices, so the counts can say next to nothing, and the gDNA is raised everywhere. The strands say
    so for certain from four fifths on. Below, the ten fragments on either column could be RNA's. What they say counts for
    the information that they keep, and the counts for the rest."""
    chain, statics, geometry, background, unspliced = _genes(200, 400)
    senses = np.linspace(0.5, 1.0, 21)
    library = chain, statics, geometry, background, unspliced & False
    chance = np.array([_chance(*library, sense=sense) for sense in senses])
    worth = 4.0 * (senses - 0.5) ** 2
    most = worth + (1.0 - worth) * chance[0]
    assert chance[0] < 0.07 and (chance < most + 1e-9).all()
    np.testing.assert_allclose(chance[senses > 0.79], most[senses > 0.79], atol=1e-3)


def test_the_strands_are_heard_as_far_as_they_keep_their_information():
    """RNA raises both kinds of boundary of a library that was not captured. Its counts take that for capture and its
    strands do not. From no strands to perfect ones the chance passes from the one to the other in step with the
    information that a fragment's strand keeps, ``4(κ − ½)²``."""
    chain, statics, geometry, background, unspliced = _genes(200, 0, others=0)
    boundary = np.flatnonzero(np.asarray(chain.kind) == BOUNDARY)
    none = np.zeros(chain.n_slots)
    held = geometry.unspliced_count.copy()
    for sense in np.linspace(0.5, 1.0, 26):
        geometry.unspliced_count[:] = held
        geometry.unspliced_count[boundary] += 20.0 * np.array([sense, 1.0 - sense])
        library = chain, statics, geometry, background, unspliced
        kept = 4.0 * (sense - 0.5) ** 2
        assert _chance(*library, sense=sense, kept=none) == pytest.approx(1.0 - kept, abs=0.01)


def test_without_an_intron_nothing_shows_capture():
    """A genome without introns, whose genes' edges are all raised, by RNA or by capture: nothing shows by which, and the
    library is taken for uncaptured. An intron too short for a fragment is none: it is how some
    annotations write a frameshift."""
    chain, statics, geometry, background, unspliced = library = _genes(100, 200)
    assert _chance(*library) > 0.99
    region_type = np.asarray(statics.region_type)
    intron = region_type == RegionType.INTRON
    geometry.eff_gdna[intron] = 0.0
    assert _chance(*library) == 0.0
    geometry.eff_gdna[intron] = 1000.0
    region_type[intron] = RegionType.EXON
    assert _chance(*library) == 0.0


@pytest.mark.parametrize("introns", [0, 12, 40, 200])
@pytest.mark.parametrize("edges", [0, 12, 40, 200])
@pytest.mark.parametrize("held", [100, 25])
def test_the_chance_is_the_product_of_the_two_kinds_and_the_genes(edges, introns, held):
    """Each kind of 100 genes' 200 boundaries has its own chance of being raised, from the likelihood of its share and
    Schwarz's price. The two are multiplied, with how far the genes with an intron, ``held`` of them, stand for the
    others."""
    chain, statics, geometry, background, unspliced = library = _genes(100, edges, others=0)
    boundary = np.flatnonzero(np.asarray(chain.kind) == BOUNDARY).reshape(-1, 4)
    geometry.unspliced_count[boundary[:, [1, 2]].ravel()[:introns]] *= 20.0
    intron = np.flatnonzero(np.asarray(statics.region_type) == RegionType.INTRON)
    geometry.eff_gdna[intron[held:]] = 0.0
    expected = min(1.0, held / max(100 - held, 1))
    for raised, n in ((edges, 200), (min(introns, 2 * held), 2 * held)):
        gain = excess_share_gain(raised, n, 0, 101, background.departure)
        expected *= expit(gain - 0.5 * np.log(n + 101))
    assert _chance(*library) == pytest.approx(expected, rel=1e-9)


def test_one_gene_with_an_intron_does_not_speak_for_a_genome_without():
    """Real bacteria: RNA runs past the annotated ends of all 200 genes, and one of them, expressed, is annotated in two
    pieces. Both of its boundaries with the gap are raised, and no other gene has any. Where at least half of the genes
    show the same, it is capture."""
    chain, statics, geometry, background, unspliced = _genes(200, 400)
    intron = np.flatnonzero(np.asarray(statics.region_type) == RegionType.INTRON)
    geometry.eff_gdna[intron[1:]] = 0.0
    assert _chance(chain, statics, geometry, background, unspliced) < 0.1
    for enough in (100, 150):
        geometry.eff_gdna[intron[:enough]] = 1000.0
        assert 0.99 < _chance(chain, statics, geometry, background, unspliced) <= 1.0
    geometry.eff_gdna[intron[50:]] = 0.0  # a third as many as without: each stands for one of these
    chance = _chance(chain, statics, geometry, background, unspliced)
    assert chance == pytest.approx(1.0 / 3.0, abs=0.01)
    # a gap too short for a fragment parts two genes too, as most gaps of a bacterium are
    gap = np.flatnonzero(np.asarray(chain.kind) == REGION)[::4]
    geometry.eff_gdna[gap[60:]] = 0.0
    chance = _chance(chain, statics, geometry, background, unspliced)
    assert chance == pytest.approx(1.0 / 3.0, abs=0.01)


def test_the_fewer_genes_have_an_intron_the_less_their_boundaries_show():
    """Every boundary of 2,000 genes is raised. The fewer of the genes have an intron the less do these show for the
    rest, down to nothing where there is none. Where the boundaries are at the background they speak against capture,
    whatever the number of introns. Where nothing lies between genes to compare them with they say neither: either kind is
    as likely raised as not, which weighs one to one beside what the RNA shows. Without an intron the chance is 0 there
    too."""
    for edges, introns in ((4000, 4000), (0, 0)):
        chain, statics, geometry, background, unspliced = library = _genes(
            2000, edges, others=introns
        )
        intron = np.flatnonzero(np.asarray(statics.region_type) == RegionType.INTRON)
        chance = []
        for held in (2000, 1000, 500, 100, 20, 0):
            geometry.eff_gdna[intron[held:]] = 0.0
            chance.append(_chance(*library))
        if edges:
            stands = np.array([1.0, 1.0, 1.0 / 3.0, 1.0 / 19.0, 1.0 / 99.0, 0.0])
            np.testing.assert_allclose(chance, stands, atol=0.01)
        else:
            assert max(chance) < 0.001
    unread = replace(background, log_rate=-np.inf, total_exposure=0.0)
    assert _chance(chain, statics, geometry, unread, unspliced) == 0.0
    geometry.eff_gdna[intron] = 1000.0
    for sense in (0.5, 0.99):
        assert _chance(chain, statics, geometry, unread, unspliced, sense=sense) == 0.25


def test_regions_without_room_are_not_compared():
    """Three in ten of the boundaries are raised, and of the hundred intergenic regions that have room for a fragment as
    many. The other 401 have none and hold nothing, which shows nothing."""
    chain, statics, geometry, background, unspliced = _genes(500, 300, raised_intergenic=30)
    assert _chance(chain, statics, geometry, background, unspliced) > 0.5
    gap = np.flatnonzero(np.asarray(chain.kind) == REGION)[::4]
    geometry.eff_gdna[gap[100:]] = 0.0
    geometry.unspliced_count[gap[100:]] = 0.0
    assert _chance(chain, statics, geometry, background, unspliced) < 0.5


def test_a_gene_that_fills_a_reference_is_counted_for_itself():
    """A hundred genes with an intron lie on one reference, and all their boundaries are raised. Three hundred genes of one
    exon fill a small reference each, without an intergenic region that would part them. They are three hundred genes and
    not one, so what the others show counts for a third."""
    chain, statics, geometry, background, unspliced = _genes(100, 200)
    n, more = chain.n_slots, 300
    regions = int((np.asarray(chain.kind) == REGION).sum())
    apart = np.full(more, -1, np.int64)
    chain = replace(
        chain,
        kind=np.append(chain.kind, np.full(more, REGION, np.int8)),
        obj_idx=np.append(chain.obj_idx, regions + np.arange(more)),
        left=np.append(chain.left, apart),
        right=np.append(chain.right, apart),
        n_regions_total=regions + more,
    )
    statics = replace(
        statics,
        n_slots=n + more,
        free_pos=np.append(statics.free_pos, np.ones(more, bool)),
        free_neg=np.append(statics.free_neg, np.zeros(more, bool)),
        boundary_flags=np.append(statics.boundary_flags, np.zeros(more, np.uint16)),
        region_type=np.append(statics.region_type, np.full(more, int(RegionType.EXON), np.int8)),
    )
    wider = _empty_geometry(n + more)
    wider.eff_gdna[:] = 1000.0
    wider.unspliced_count[:n] = geometry.unspliced_count
    unspliced = np.append(unspliced, np.zeros(more, bool))
    chance = _chance(chain, statics, wider, background, unspliced)
    assert chance == pytest.approx(1.0 / 3.0, abs=0.01)


def test_exons_that_hold_a_fragment_are_compared_with_regions_that_do():
    """Real fly libraries without capture hold next to no gDNA. Most intergenic regions are empty, and two fragments raise
    one. Only exons that hold a fragment are read, and of their 200 boundaries 24 are raised. So are 12 of the 1,001
    intergenic regions, but only 100 of these hold a fragment at all: it is the same share. Where 100 boundaries are
    raised it is far more."""
    chain, statics, geometry, background, unspliced = _genes(1000, 2000, rate=1e-5)
    unspliced[np.flatnonzero(unspliced)[200:]] = False
    region = np.flatnonzero(np.asarray(chain.kind) == REGION)
    gap = region[np.asarray(statics.region_type)[region] == RegionType.INTERGENIC]
    inside = np.flatnonzero(np.asarray(chain.kind) == BOUNDARY).reshape(-1, 4)[:100, [1, 2]].ravel()
    count = geometry.unspliced_count
    for at, two in ((gap, 12), (inside, 24)):
        count[at] = 0.0
        count[at[:100]] = 0.5
        count[at[:two]] = 1.0
    edges = np.flatnonzero(np.asarray(chain.kind) == BOUNDARY).reshape(-1, 4)[:, [0, 3]]
    count[edges] = 0.0
    count[edges[:100]] = 1.0  # a tenth of all edges, held against all intergenic regions
    assert _chance(chain, statics, geometry, background, unspliced) < 0.1
    count[inside[:100]] = 1.0
    assert _chance(chain, statics, geometry, background, unspliced) > 0.9


@pytest.mark.parametrize(
    ("raised", "n", "elsewhere", "n_elsewhere"),
    [(300, 20_000, 20, 10_000), (55, 4_000, 0, 2_001), (4, 4, 0, 3), (9, 10, 5, 10)],
)
def test_the_boundaries_gain_is_the_likelihood_ratio_against_the_other_share_plus_the_departure(
    raised, n, elsewhere, n_elsewhere
):
    departure = 0.01
    share = np.linspace(0.0, 1.0 - departure, 200_001)
    null = binom.logpmf(raised, n, share + departure) + binom.logpmf(elsewhere, n_elsewhere, share)
    own = binom.logpmf(raised, n, raised / n) + binom.logpmf(
        elsewhere, n_elsewhere, elsewhere / n_elsewhere
    )
    assert excess_share_gain(raised, n, elsewhere, n_elsewhere, departure) == pytest.approx(
        own - null.max(), abs=1e-3
    )


@KINDS
def test_boundaries_rise_together_only_past_schwarzs_price_of_one_parameter(kind):
    """Half the log of the 301 objects compared: the fewest raised boundaries that gain more read as capture, one fewer
    do not."""
    boundaries, gaps = 200, 101
    bar = 0.5 * np.log(boundaries + gaps)
    fewest = next(
        n for n in range(boundaries) if excess_share_gain(n, boundaries, 0, gaps, 0.01) > bar
    )
    assert 1 < fewest < boundaries
    assert _chance(*_genes(100, fewest, kind=kind)) > 0.5
    assert _chance(*_genes(100, fewest - 1, kind=kind)) < 0.5


@pytest.mark.parametrize("spoiled", ["no room", "not a gene's end"])
def test_only_a_genes_ends_with_room_for_gdna_are_its_edges(spoiled):
    """Every raised edge is spoiled in turn: too short for a gDNA fragment, or between two exons. What is left of the
    edges is at the background."""
    chain, statics, geometry, background, unspliced = _genes(100, 30)
    raised = np.flatnonzero(np.asarray(chain.kind) == BOUNDARY).reshape(-1, 4)[:, [0, 3]].ravel()
    raised = raised[:30]
    if spoiled == "no room":
        geometry.eff_gdna[raised] = 0.0
    else:
        kinds = np.asarray(statics.region_type)
        beside = np.unique(np.concatenate([chain.left[raised], chain.right[raised]]))
        kinds[beside[kinds[beside] == RegionType.INTERGENIC]] = RegionType.EXON
    assert _chance(chain, statics, geometry, background, unspliced) < 0.5


def test_an_object_is_raised_past_even_odds_of_departing():
    """Above the mean, and likelier any count up to its own at the chance of departing than a draw from the law at the
    chance of staying. At a chance of 0.4 both factors count."""
    law = _genes(1, 0)[3]
    law = replace(law, departure=0.4, size=4.0)
    n, exposure = np.arange(60.0), np.full(60, 10_000.0)  # a mean of 10
    stays = 0.6 * nbinom.pmf(n, 4.0, 4.0 / 14.0)
    departs = 0.4 / (n + 1.0)
    expected = (n > 10.0) & (departs > stays)
    assert 0 < expected.sum() < (n > 10.0).sum()
    np.testing.assert_array_equal(above_background(n, exposure, law), expected)
    chance = np.where(n > 10.0, stays / (stays + departs), 1.0)
    np.testing.assert_allclose(background_chance(n, exposure, law), chance, rtol=1e-12)


def test_a_share_raised_by_no_more_than_the_departure_gains_nothing():
    """Six in a thousand beside none is within a departure of one in a hundred, however well its own share fits."""
    assert excess_share_gain(6, 1000, 0, 1000, 0.01) == 0.0
    assert excess_share_gain(60, 1000, 0, 1000, 0.01) > 0.0


@pytest.mark.parametrize("sense", [0.5, 0.7, 0.84, 0.87, 0.95])
@pytest.mark.parametrize("chance", [1.0, 0.4, 0.0])
def test_the_boundaries_are_read_at_the_runs_own_setting(monkeypatch, sense, chance):
    """A boundary may leave the background as often as an intergenic region may, at the run's own setting, and not as
    often as the library's introns are found to. The same holds where a locked object is read by its count, which takes
    the chance itself. The strands are read at what they are worth, whatever that chance. The result states the chance,
    the strand rate and what a strand keeps of its information as they are."""
    own = CalibrationConfig().intron_departure_prior

    def shown(chain, statics, geometry, background, unspliced, lock, strand):
        assert background.departure == own and strand.live == (sense != 0.5)
        return chance

    def locks(
        statics,
        geometry,
        lock,
        background,
        strand,
        captured,
        read=calibrate_module._lock_by_count,
    ):
        assert background.departure == own and captured == chance
        return read(statics, geometry, lock, background, strand, captured)

    def introns(chain, statics, geometry, strand, background, config):
        assert strand.live == (sense != 0.5)
        return DepartureFit(0.9, 1, 12.0)

    monkeypatch.setattr(calibrate_module, "_departure", introns)
    monkeypatch.setattr(calibrate_module, "_boundaries_raised", shown)
    monkeypatch.setattr(calibrate_module, "_lock_by_count", locks)
    payload, region_arrays = make_synthetic_payload()
    result = calibrate_module.calibrate(
        payload=payload,
        region_arrays=region_arrays,
        strand_model=make_strand_models(sense, 10_000),
        gdna_fl_pmf=spike_pmf(),
        rna_fl_pmf=spike_pmf(),
        config=CalibrationConfig(),
        sj=make_synthetic_sj(),
        boundary_flags=np.zeros(int(payload.n_boundaries), np.uint16),
    )
    assert result.gdna_capture_weight == 0.0 and result.boundaries_raised == chance
    # the rate that is reported is the one the solve read
    strand = fit_strand_balance(make_strand_models(sense, 10_000))
    assert result.rna_sense_frac == strand.rna_sense_frac == pytest.approx(sense, abs=1e-3)
    assert result.strand_information == strand.information
    assert strand.information == pytest.approx(4.0 * (sense - 0.5) ** 2, abs=0.02)
