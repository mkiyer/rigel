"""Gate for the joint inference over linked exons in ``capture_efficiency``: is an exon captured whose gDNA is masked?

In a highly expressed exon the RNA masks the gDNA, and the solve assigns what an uncaptured exon would hold. Each test
draws a small library whose probes are known (``_probed_library``), assigns its gDNA as the solve does, and holds the
reading to what the fragments were drawn at. The exact sum behind the inference, ``native.chance_together``, is held to
its definition in ``test_capture_places``."""

from __future__ import annotations

import dataclasses
import math

import numpy as np
import pytest
from _probed_library import FL, Library, assigned, efficiency, library, tile
from scipy.special import gammaln, logsumexp, xlogy
from scipy.stats import binom

import rigel.calibration.capture_efficiency as CE
from rigel.calibration.gdna_density import reference_rates
from rigel.native import CapturePlaces

#: The strand channel's error in a stranded library.
_ERROR = 0.01


def _assigned(
    lib: Library, rate: float, rna: np.ndarray, seed: int, kappa: float = 1.0 - _ERROR, astray=None
):
    """The reader's arguments for a library of gDNA at ``rate`` and ``rna`` fragments on every object, all of their own
    strand, of which each object's column of the other strand takes the share ``1 - kappa`` or its own, ``astray``. The
    solve presumes an exon to be uncaptured: it assigns what the columns show to be gDNA where they show it by three
    standard errors, and elsewhere what the background expects, to a log error of 0.8."""
    rng = np.random.default_rng(seed)
    n, gdna = lib.n_regions, lib.draw(rate, seed)
    rna = np.where(rna > 0.0, np.maximum(rng.poisson(rna), 1), 0).astype(float)
    astray = 1.0 - kappa if astray is None else astray
    against = rng.binomial(gdna.astype(int), 0.5) + rng.binomial(rna.astype(int), astray)
    total, against = gdna + rna, against.astype(float)
    uncaptured = rate * lib.opportunity()[0]
    if kappa != 0.5:
        solved, blur = assigned(total, against, kappa, uncaptured)
        count, error = np.where(rna > 0.0, solved, gdna), np.where(rna > 0.0, blur, 0.0)
    else:
        masked = rna > gdna
        count = np.where(masked, np.minimum(uncaptured, total), gdna)
        error = np.where(masked, 0.8, 0.0)
    inside = lib.signature != 0
    free = np.concatenate([inside, inside[1:] & inside[:-1]])
    source = np.flatnonzero(lib.exon[:-2] & lib.intron[1:-1] & lib.exon[2:])
    return dict(
        count=count,
        error=error,
        rna=rna[:n],
        rna_boundary=rna[n:],
        obs_region=total[:n],
        obs_boundary=total[n:],
        strands=(total - against, against, free, np.zeros(free.size, bool), kappa, 0.0),
        junctions=(source, source + 2),
        rna_junction=np.minimum(rna[:n][source], rna[:n][source + 2]),
    )


def _genes(probes: list, n_probed: int = 60, n_bare: int = 120) -> Library:
    """Genes of three 400-base exons, the first ``n_probed`` of them with these probes."""
    pieces = [(True, 400), (False, 900), (True, 400), (False, 900), (True, 400)]
    return library([(pieces, probes)] * n_probed + [(pieces, [])] * n_bare)


def _highly_expressed(
    lib: Library, high: float, genes: tuple = (0, 60)
) -> tuple[np.ndarray, np.ndarray]:
    """Every object's RNA, 400 fragments on an exon of a probed gene and 40 on another's, where the molecules of the
    highly expressed ``genes`` skip the middle exon; and the regions of those genes' outer exons, which hold ``high``
    fragments each."""
    n = lib.n_regions
    exon = np.flatnonzero(lib.exon).reshape(-1, 3)
    outer = np.zeros(n, bool)
    outer[exon[list(genes)][:, [0, 2]]] = True
    rna = np.zeros(n)
    rna[exon[:60]], rna[exon[60:]] = 400.0, 40.0
    rna[outer] = high
    return np.concatenate([rna, np.where(lib.exon[:-1] | lib.exon[1:], 0.2, 0.0)]), outer


_FIRST = tile(0, 400)
_TILED = _FIRST + tile(1300, 400) + tile(2600, 400)


@pytest.mark.parametrize("kappa", [1.0 - _ERROR, 0.5])
def test_a_highly_expressed_exon_is_read_with_the_exons_spliced_to_it(kappa):
    """Evenly tiled genes, one of them highly expressed: 15,000 fragments on each outer exon mask its few dozen of gDNA,
    and the solve assigns what the background expects. The exon with little RNA between them and their own edges show
    theirs, and this library's exons are captured alike, so the highly expressed ones read as every other captured exon
    does. The outer exons of a highly expressed gene with no probe read 1."""
    lib = _genes(_TILED)
    rna, outer = _highly_expressed(lib, 15e3)
    reading = lib.read(**_assigned(lib, 4e-4, rna, 5, kappa))
    read, probed = reading.efficiency_region, lib.truth()[: lib.n_regions] > 1.0
    others = read[lib.exon & probed & ~outer]
    np.testing.assert_allclose(np.log2(read[outer & probed] / np.median(others)), 0.0, atol=0.5)
    np.testing.assert_array_equal(read[lib.exon & ~probed], 1.0)
    assert np.median(others) > (500.0 if kappa != 0.5 else 2.0)


@pytest.mark.parametrize("kappa", [1.0 - _ERROR, 0.5])
def test_a_probe_on_one_exon_is_no_evidence_for_the_others(kappa):
    """The same genes with the first exon probed alone. The library shows that exons spliced together are not captured
    alike, so a highly expressed exon with no probe reads 1, though an exon spliced to it is captured, and the highly
    expressed exon that holds the probe reads as captured by its edges."""
    lib = _genes(_FIRST)
    rna, outer = _highly_expressed(lib, 15e3)
    read = lib.read(**_assigned(lib, 4e-4, rna, 5, kappa)).efficiency_region
    probed = lib.truth()[: lib.n_regions] > 1.0
    np.testing.assert_array_equal(read[outer & ~probed], 1.0)
    assert read[outer & probed].min() > 1.5
    assert np.quantile(read[lib.exon & ~probed], 0.99) == 1.0


def test_an_exon_is_one_as_far_as_a_fragment_reaches_and_no_further():
    """Exons of 300 bases, probed from end to end, of which two are cut in fifteen pieces: no piece holds a fragment,
    and much RNA masks the gDNA that crosses the cuts. The exon is one place to a probe however it is annotated, so
    every cut reads as the whole exons do. Other exons have 1,500 bases and probes in the middle alone. No fragment that
    crosses an end of theirs can hold a probe, so the ends read 1, though the exon is captured and RNA masks what lies
    at the ends. Four probed genes of two exons hold the spliced RNA that shows the library to be captured."""
    short, long, whole, middle = [(True, 300)], [(True, 1500)], tile(0, 300), [630, 750]
    probed = [([(True, 20)] * 15, whole)] * 2 + [(short, whole)] * 78 + [(long, middle)] * 60
    two = [(True, 300), (False, 900), (True, 300)], whole + tile(1200, 300)
    lib = library(probed + [(short, [])] * 80 + [(long, [])] * 60 + [two] * 4)
    n, left, right = lib.n_regions, lib.exon[:-1], lib.exon[1:]
    cut, high = left & right, np.isin(lib.gene, (80, 81))
    end = (left ^ right) & (high[:-1] | high[1:])
    assert cut.sum() == 28 and end.sum() == 4
    rna = np.where(lib.exon & (lib.length >= 300), np.where(lib.gene < 140, 400.0, 40.0), 0.0)
    across = np.where(cut | end, 15e3, np.where(left | right, 0.2, 0.0))
    reading = lib.read(**_assigned(lib, 4e-4, np.concatenate([rna, across]), 5))
    others = np.median(reading.efficiency_region[lib.exon & (lib.length == 300) & (lib.gene < 80)])
    read = np.log2(reading.efficiency_boundary) / np.log2(others)
    assert others > 2.0 and np.all(lib.truth()[n:][end] == 1.0)
    assert 0.8 < read[cut].min() and read[cut].max() < 1.3
    np.testing.assert_array_equal(read[end], 0.0)


def test_the_strands_support_a_small_count():
    """Among evenly tiled genes a few hold no probe on their middle exon. RNA lies on it and across its edges, enough to
    keep the solve uncertain and little enough for the strands to show a captured exon's gDNA. They show none, so it
    reads 1 between two captured exons. Where the RNA masks what the strands would show, its neighbours are the only
    evidence there is."""
    bare = [p for p in _TILED if not 1300 <= p < 1700]
    pieces = [(True, 400), (False, 900), (True, 400), (False, 900), (True, 400)]
    lib = library([(pieces, _TILED)] * 60 + [(pieces, bare)] * 4 + [(pieces, [])] * 120)
    middle = np.flatnonzero(lib.exon).reshape(-1, 3)[60:64, 1]
    read = []
    for held in (100.0, 15e3):
        rna, _ = _highly_expressed(lib, 400.0)
        for at in (middle, lib.n_regions + middle - 1, lib.n_regions + middle):
            rna[at] = held
        args = _assigned(lib, 4e-4, rna, 5)
        args["count"][middle], args["error"][middle] = 0.05, 0.8
        read.append(lib.read(**args).efficiency_region[middle])
    np.testing.assert_array_equal(read[0], 1.0)
    assert read[1].min() > 5.0


def test_a_strand_error_that_differs_from_place_to_place_rules_out_no_capture(monkeypatch):
    """One of the evenly tiled genes is so highly expressed that the small part of its RNA on the wrong strand is more
    than all its gDNA, and on its outer exons that part is a standard deviation less than the library's. Their strands
    then show less than no gDNA. A reader given one error for every place, and no other RNA that could lie there, takes
    that for proof that no probe is there, and reads 1. For a reader given how far the error varies it is no such
    evidence, and the exons read as the others that are captured."""
    monkeypatch.setattr(CE, "other_strand_share", lambda *_: 0.0)
    lib, sigma = _genes(_TILED), 0.003
    rna, outer = _highly_expressed(lib, 1e5, (0,))
    astray = np.full(rna.size, _ERROR)
    astray[: lib.n_regions][outer] -= sigma
    args = _assigned(lib, 4e-3, rna, 5, astray=astray)
    others = lib.exon & (lib.truth()[: lib.n_regions] > 1.0) & ~outer
    *strands, _ = args.pop("strands")
    alike, apart = (
        lib.read(**args, strands=(*strands, scatter)).efficiency_region for scatter in (0.0, sigma)
    )
    np.testing.assert_array_equal(alike[outer], 1.0)
    np.testing.assert_allclose(alike[others], apart[others], rtol=0.01)
    assert outer.sum() == 2 and np.median(apart[others]) > 500.0
    np.testing.assert_allclose(np.log2(apart[outer] / np.median(apart[others])), 0.0, atol=0.5)


def _own(count, n, other, uncaptured, captured, share):
    """The evidence of one object's own fragments for its capture, in nats, and the mean number of its ``n`` fragments
    that are gDNA if it is captured, by the sum over them all. gDNA has the mean and the variance of that mean it is
    given and lies on either column alike, ``count`` is what is assigned to it, any number of the rest is RNA, and
    ``other`` lie on the column that RNA reaches only by ``_ERROR``, or as many as not where RNA of the other strand
    lies there too, at the chance ``share``."""
    G = np.arange(min(n, 4.0 * other + 100.0) + 1.0)  # more would show
    x = np.arange(other + 1.0)[:, None]
    lies = binom.logpmf(x, G, 0.5)
    columns = np.logaddexp(
        np.log1p(-share) + logsumexp(lies + binom.logpmf(other - x, n - G, _ERROR), axis=0),
        np.log(share)
        + logsumexp(np.where(other - x <= n - G, lies, -np.inf), axis=0)
        - np.log(n - G + 1.0),
    )

    def law(k, mean, extra):
        size = mean * mean / extra
        return (
            gammaln(k + size)
            - gammaln(size)
            - gammaln(k + 1.0)
            + xlogy(size, size / (size + mean))
            + xlogy(k, mean / (size + mean))
        )

    assigned = law(count, *captured) - law(count, *uncaptured)
    without, seen = columns + law(G, *uncaptured), columns + law(G, *captured)
    left = np.exp(seen - logsumexp(seen)) @ G
    return max(assigned, logsumexp(seen) - logsumexp(without)), left


def test_an_object_that_only_its_neighbours_show_is_read_by_the_gdna_its_strands_leave(monkeypatch):
    """A reader to which every object is given as captured. The exons of twenty genes with no probe hold from 5 to
    50,000 RNA fragments and none, a few or many fragments of stray gDNA, and the solve assigns the background's to all
    of them, so no count of their own shows them captured. The evidence of their strands is what the sum over all that
    may be gDNA gives, and each is read by the gDNA that they leave: about the library's level where its RNA masks what
    the strands could show, and what the stray fragments amount to where they show it."""
    lib = _genes(list(zip(_TILED, np.repeat([4.0, 0.4, 1.0], len(_FIRST)))))
    exon = np.flatnonzero(lib.exon).reshape(-1, 3)
    rna, at = np.zeros(2 * lib.n_regions - 1), exon[60:80].ravel()
    rna[exon[:60]], rna[exon[60:]] = 400.0, 40.0
    args = _assigned(lib, 4e-4, rna, 5)
    own, stray = np.geomspace(5.0, 5e4, at.size).round(), np.tile([0.0, 4.0, 40.0], at.size // 3)
    other = np.round(own * _ERROR) + stray / 2.0
    total = own + stray
    for column, held in zip(args["strands"][:2], (total - other, other)):
        column[at] = held
    background = 4e-4 * lib.opportunity()[0][at]
    args["count"][at], args["error"][at] = background, 0.8
    args["obs_region"][at], args["rna"][at] = total, own
    got, shares, fitted = [], [], CE.other_strand_share

    def all_captured(log_odds, *_):
        got.append(log_odds[at])
        return np.ones(log_odds.size)

    def share(*given):
        shares.append(fitted(*given))
        return shares[-1]

    monkeypatch.setattr(CE, "_joint_chance", all_captured)
    monkeypatch.setattr(CE, "other_strand_share", share)
    reading = lib.read(**args)
    S, bare = lib.opportunity()[0], np.flatnonzero(lib.signature == 0)
    size = 1.0 / reading.background_spread
    rate = reference_rates(args["count"][bare], S[bare], np.zeros(bare.size, int), 1, size)[0]
    fit, mu = reading.places, rate * S[at]
    layout = CapturePlaces(np.zeros(lib.n_regions, np.int32), lib.start, lib.end, lib.exon, FL, 1)
    T = layout.target_share(fit.bait)[0][at]
    more = fit.level * T * mu
    x0 = reading.background_spread * mu**2
    m1, v1 = mu + more, x0 + fit.spread * more**2
    laws = zip(zip(mu, x0), zip(m1, v1))
    log_odds, _ = np.array(
        [_own(*seen, *law, *shares) for seen, law in zip(zip(background, total, other), laws)]
    ).T
    assert len(shares) == 1 and shares[0] > 1e-4
    np.testing.assert_allclose(got[0], log_odds, atol=0.02, rtol=0.01)
    assert reading.weight == 1.0
    # with much RNA all read alike, with little by their gDNA
    read = reading.efficiency_region[at]
    few, many = read[:9].reshape(-1, 3), read[-3:]
    assert many.max() < 1.5 * many.min()
    assert np.all(few[:, 0] < 0.2 * few[:, 2]) and np.all(few[:, 1] < 0.6 * few[:, 2])


@pytest.mark.parametrize("captured", [0.0, 1.0])
def test_every_exon_is_read_by_its_joint_chance(monkeypatch, captured):
    """However much gDNA an exon or its edges show, or however little: where the joint chance of all of them is 0, the
    reader reads 1 on all of them, and where it is 1, on none that a fragment can lie on. What lies off the exons is not
    affected."""
    lib = _genes(_TILED)
    rna, _ = _highly_expressed(lib, 15e3)
    args = _assigned(lib, 4e-4, rna, 5)
    own = efficiency(lib.read(**args))
    monkeypatch.setattr(CE, "_joint_chance", lambda log_odds, *_: np.full(log_odds.size, captured))
    got = efficiency(lib.read(**args))
    exonic = np.concatenate([lib.exon, lib.exon[:-1] | lib.exon[1:]])
    assert np.sum(own[exonic] > 1.0) > 300 and np.sum(own[exonic] == 1.0) > 300
    assert np.all(got[exonic] > 1.0 if captured else got[exonic] == 1.0)
    np.testing.assert_array_equal(got[~exonic], own[~exonic])


def test_the_joint_inference_moves_no_number_of_the_library(monkeypatch):
    """It moves readings alone: an exon that only its neighbours show to be captured is no evidence on the level of the
    others, nor on how many there are."""
    lib = _genes(_TILED)
    rna, _ = _highly_expressed(lib, 15e3)
    args = _assigned(lib, 4e-4, rna, 5)
    together = lib.read(**args)
    monkeypatch.setattr(CE, "_joint_chance", lambda log_odds, *_: np.ones(log_odds.size))
    each = lib.read(**args)
    assert np.any(efficiency(each) != efficiency(together))
    for name in ("weight", "saturation", "places", "background_rate"):
        assert getattr(each, name) == getattr(together, name), name


@pytest.mark.parametrize("touching", [(0.0,), (0.0, 0.3, 0.8, 1.0)])
@pytest.mark.parametrize("alike", [0.0, 0.3, 0.9, 1.0])
def test_how_often_two_objects_are_captured_alike_is_estimated(alike, touching):
    """Links drawn from the model itself, whose ends have much, little or no evidence of their own: the share of them
    that are one draw is found again. Where some are one because their fragments share a base, it is the share among the
    rest."""
    rng = np.random.default_rng(1)
    n, share = 30000 * len(touching), 0.3
    touch = rng.choice(touching, n)
    one = rng.random(n) < share
    two = np.where(rng.random(n) < touch + (1.0 - touch) * alike, one, rng.random(n) < share)
    strength = rng.choice([0.0, 1.0, 8.0], (2, n))
    # evidence of a mean and a variance as a normal reading of that strength has
    log_odds = [
        rng.normal(np.where(on, 0.5, -0.5) * d**2, d)
        for on, d in zip((one, two), strength, strict=True)
    ]
    first = np.arange(n)
    found = CE._agreement(np.concatenate(log_odds), share, first, first + n, touch)
    assert found == pytest.approx(alike, abs=0.03)
    # nothing to estimate it from: ends without evidence, and ends that are one for certain
    assert CE._agreement(np.zeros(2), share, first[:1], first[1:2]) == pytest.approx(0.5)
    sure = CE._agreement(np.concatenate(log_odds), share, first, first + n, np.ones(n))
    assert sure == pytest.approx(0.5)


def test_the_links_are_an_exons_edges_and_then_the_splices_the_most_crossed_first(monkeypatch):
    """Four exons, the last two touching, and three junctions, one of them that no RNA crosses. An intron, and a cut
    that ends no exon, are linked to nothing. Here every exon is captured as its edges are and no two that are spliced
    together, and the agreement is estimated for either kind of link, for an exon and its edges beyond the chance that
    their fragments share a base."""
    lib = library([([(True, 400), (False, 900), (True, 300), (False, 900), (True, 200)], [])])
    lib = dataclasses.replace(
        lib,
        signature=np.insert(lib.signature, 6, lib.signature[5]),
        start=np.insert(lib.start, 6, lib.start[5] + 100),
        end=np.insert(lib.end, 5, lib.start[5] + 100),
        gene=np.insert(lib.gene, 6, lib.gene[5]),
    )
    n, handed = lib.n_regions, []
    assert np.flatnonzero(lib.exon).tolist() == [1, 3, 5, 6] and n == 8

    def recorded(each, share, first, second, agree, n_threads):
        np.testing.assert_array_equal(each, log_odds)
        handed.append((first, second, agree, share))
        return np.zeros(each.size)

    monkeypatch.setattr(CE, "chance_together", recorded)
    lo, cut = np.arange(n - 1), n + np.arange(n - 1)
    log_odds = np.zeros(2 * n - 1)
    log_odds[[3, cut[2], cut[3]]], log_odds[[1, 5, 6, *cut[[0, 1, 4, 5, 6]]]] = -20.0, 20.0
    spliced = np.array([2.0, 0.0, 7.0]), (cut[[1, 1, 3]], cut[[2, 4, 4]])
    touching = np.array([0.0, 0.2, 0.0, 0.0, 0.0, 1.0, 0.6, 0.0])
    skipped = np.array([900, 2100, 900])
    CE._joint_chance(log_odds, 0.1, lib.exon, lo, lo + 1, spliced[1], spliced[0], skipped, touching)
    first, second, agree, share = handed[0]
    assert share == 0.1
    want = {(1, cut[0]), (1, cut[1]), (3, cut[2]), (3, cut[3]), (5, cut[4]), (5, cut[5])}
    want |= {(6, cut[5]), (6, cut[6])}
    links = [tuple(sorted(x)) for x in zip(first.tolist(), second.tolist())]
    assert set(links[:-2]) == want and len(links) == 10
    assert links[-2:] == [(cut[3], cut[4]), (cut[1], cut[2])]
    ends, splices = slice(-2), slice(-2, None)
    touch = touching[np.where(first < n, first, second)[ends]]
    estimated = CE._agreement(log_odds, 0.1, first[ends], second[ends], touch)
    assert 0.7 < estimated < 1.0
    np.testing.assert_array_equal(agree[ends], touch + (1.0 - touch) * estimated)
    assert np.all(agree[splices] == CE._agreement(log_odds, 0.1, first[splices], second[splices]))
    assert np.all(agree[splices] < 0.5)


def _both_ways(log_odds, exon, length, junctions, spliced):
    """The joint chances of one reference's objects, read from its first base on and from its last, both in the first
    order. ``log_odds`` is the evidence of the regions, whose ``length`` is given, and then of the boundaries;
    ``junctions`` are the boundaries that each joins."""
    n = exon.size
    turned = np.r_[np.arange(n)[::-1], np.arange(n, 2 * n - 1)[::-1]]
    lo, touching = np.arange(n - 1), np.full(n, 0.25)
    source, target = junctions
    cut = np.cumsum(length)
    skipped = cut[target - n] - cut[source - n]
    on = CE._joint_chance(log_odds, 0.1, exon, lo, lo + 1, junctions, spliced, skipped, touching)
    back = 3 * n - 2 - target, 3 * n - 2 - source
    order = np.lexsort(back[::-1])  # an index lists its junctions along the genome
    back = tuple(ends[order] for ends in back)
    against = CE._joint_chance(
        log_odds[turned],
        0.1,
        exon[::-1],
        lo,
        lo + 1,
        back,
        spliced[order],
        skipped[order],
        touching,
    )
    return on, against[turned]


def test_junctions_of_as_many_fragments_are_taken_in_no_genomic_order():
    """Three exons, with the two junctions that include the middle one and the one that skips it, each of one fragment.
    One of the three would close a loop. That is the skipping one, whichever end of the genome is read first and in
    whatever order the junctions come."""
    log_odds = np.array([-1, 0, -1, 0, 0, 5, 0, 10, 10], float)
    exon = np.array([True, False, True, False, True])
    # boundaries 5 to 8 lie between the regions 0 to 4
    joined = np.array([(5, 6), (5, 8), (7, 8)])
    first = None
    for order in ([0, 1, 2], [2, 1, 0], [1, 0, 2]):
        on, against = _both_ways(
            log_odds, exon, np.full(5, 100), tuple(joined[order].T), np.ones(3)
        )
        np.testing.assert_allclose(on, against, rtol=1e-12)
        first = on if first is None else first
        np.testing.assert_allclose(on, first, rtol=1e-12)


@pytest.mark.parametrize("seed", range(6))
def test_a_genome_read_backwards_gives_the_same_chances(seed):
    """Genes of five exons, each joined to the next and to the next but one by one to three fragments: many junctions have
    as many fragments as another beside them."""
    rng = np.random.default_rng(seed)
    n_genes, gene = (
        40,
        10,
    )  # a gene is five exons and four introns, and an intergenic region follows
    exon = np.tile(np.array([True, False] * 5), n_genes)
    exon[gene - 1 :: gene] = False
    n = exon.size
    pairs = sorted(
        (n + g * gene + 2 * a, n + g * gene + 2 * b - 1)
        for g in range(n_genes)
        for a, b in ((0, 1), (1, 2), (2, 3), (3, 4), (0, 2), (1, 3), (2, 4))
    )
    log_odds, length = rng.normal(0.0, 4.0, 2 * n - 1), rng.integers(50, 100_000, n)
    spliced = rng.integers(1, 4, len(pairs)).astype(float)
    on, against = _both_ways(log_odds, exon, length, tuple(np.array(pairs).T), spliced)
    np.testing.assert_allclose(on, against, rtol=1e-9)


def test_a_genome_read_backwards_gives_the_same_reading():
    """Genes of four exons, the middle two of which exclude each other. Their four junctions hold as many fragments each
    and would close a loop, so the one that skips the most bases links nothing, from whichever end the genome is read. In
    ten of the genes the first exon alone is probed and RNA masks the gDNA of the middle two: whether these are read as
    captured depends on what they are linked to."""
    bases = [1500, 900, 300, 400, 200, 900, 1500]
    pieces = [(i % 2 == 0, size) for i, size in enumerate(bases)]
    tiled = [probe for i in (0, 2, 4, 6) for probe in tile(sum(bases[:i]), bases[i])]
    first = [(pieces, tile(0, 1500))] * 10
    lib = library(first + [(pieces, tiled)] * 40 + [(pieces, [])] * 50)
    n, exon = lib.n_regions, np.flatnonzero(lib.exon).reshape(-1, 4)
    middle = exon[:10, 1:3].ravel()
    edges = np.where(lib.exon[:-1] | lib.exon[1:], 20.0, 0.0)
    rna = np.concatenate([np.where(lib.exon, 2000.0, 0.0), edges])
    rna[np.concatenate([middle, n + middle - 1, n + middle])] = 1e6
    args = _assigned(lib, 1e-3, rna, 5)
    source, target = exon[:, [0, 0, 1, 2]].ravel(), exon[:, [1, 2, 3, 3]].ravel()
    args |= dict(junctions=(source, target), rna_junction=np.full(source.size, 1000.0))

    # the regions, and then the boundaries, in the order in which they come from the last base on
    at = np.concatenate([np.arange(n)[::-1], np.arange(n, 2 * n - 1)[::-1]])
    start, end = (lib.end[-1] - cut[::-1] for cut in (lib.end, lib.start))
    turned = dataclasses.replace(lib, signature=lib.signature[::-1], start=start, end=end)
    *columns, kappa, scatter = args["strands"]
    back = {name: x[::-1] for name, x in args.items() if isinstance(x, np.ndarray)}
    back |= dict(count=args["count"][at], error=args["error"][at])
    back |= dict(strands=(*(x[at] for x in columns), kappa, scatter))
    back |= dict(junctions=(n - 1 - target[::-1], n - 1 - source[::-1]))
    on, against = efficiency(lib.read(**args)), efficiency(turned.read(**back))[at]
    # the climbs to the fitted numbers do not end at the same digit, and a reading near even odds moves most by it
    np.testing.assert_allclose(against, on, rtol=0.05)


def test_the_links_follow_the_rna(monkeypatch):
    """In a whole reading a splice links the end that it leaves with the end that it enters, and not the exons."""
    lib = _genes(_TILED, 2, 2)
    rna, _ = _highly_expressed(lib, 400.0, (0, 1))
    args, handed = _assigned(lib, 4e-4, rna, 5), []
    monkeypatch.setattr(
        CE,
        "chance_together",
        lambda log_odds, *links: handed.append(links) or np.zeros(log_odds.size),
    )
    lib.read(**args)
    n, exon = lib.n_regions, np.flatnonzero(lib.exon).reshape(-1, 3)
    source, target = args["junctions"]
    held = args["rna_junction"] > 0.0
    want = {(x, n + x - 1) for x in exon.ravel()} | {(x, n + x) for x in exon.ravel()}
    want |= {(n + a, n + b - 1) for a, b in zip(source[held], target[held])}
    _, first, second, *_ = handed[0]
    links = list(zip(first.tolist(), second.tolist()))
    assert {(min(x), max(x)) for x in links} == want and len(links) == len(want)


@pytest.mark.parametrize("pieces", [2, 4, 16])
def test_a_fragment_that_crosses_many_cuts_is_counted_once(monkeypatch, pieces):
    """Six gDNA fragments lie across an unexpressed exon of 160 bases, in a gene without probes: a little more than half
    of what a captured one would hold. The annotation has the exon whole or in many pieces, and all six cross every cut.
    That makes them no stronger evidence, for its capture or against it."""
    joint_chance, chances, odds = CE._joint_chance, [], []
    monkeypatch.setattr(
        CE, "_joint_chance", lambda *args: chances.append(joint_chance(*args)) or chances[-1]
    )
    gene = [(True, 400), (False, 900), (True, 400), (False, 900), (True, 400)]
    for middle in ([(True, 160)], [(True, 160 // pieces)] * pieces):
        last = [*gene[:2], *middle, *gene[3:]]
        lib = library([(gene, _TILED)] * 60 + [(gene, [])] * 119 + [(last, [])])
        n = lib.n_regions
        exon = np.flatnonzero((lib.gene == 179) & lib.exon)[1:-1]
        ends = np.arange(exon[0] - 1, exon[-1] + 1)
        rna = np.zeros(2 * n - 1)
        rna[:n][lib.exon] = 40.0
        rna[exon] = 0.0
        args = _assigned(lib, 4e-4, rna, 5)
        for name in ("count", "obs_region"):
            args[name][exon] = 0.0
        args["count"][n + ends] = args["obs_boundary"][ends] = 6.0
        args["error"][n + ends] = 0.0
        for column in args["strands"][:2]:
            column[exon], column[n + ends] = 0.0, 3.0
        lib.read(**args)
        chance = np.median(chances[-1][n + ends])
        odds.append(math.log(chance / (1.0 - chance)))
    assert abs(odds[0] - odds[1]) < 3.0, odds


def test_no_reading_depends_on_the_threads_where_exons_are_inferred_jointly():
    lib = _genes(_TILED, 200, 400)
    rna, _ = _highly_expressed(lib, 15e3)
    args = _assigned(lib, 4e-4, rna, 5)
    assert lib.n_regions > 3000
    one, four = (lib.read(**args, n_threads=n) for n in (1, 4))
    np.testing.assert_array_equal(efficiency(one), efficiency(four))
