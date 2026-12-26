"""Gate for ``capture_efficiency``: an object's capture, read from the gDNA one fragment length around it.

Rigel does not know where a design's probes are, and a design may probe one exon of a gene of a hundred, all of a small
gene or an intron. Each test reads a small library whose probes are known (``_probed_library``) and holds the reading to
what its fragments were drawn at. The likelihood under the reading is held to its definition in ``test_capture_places``;
``calibrate``'s wiring of the reader closes the module."""

from __future__ import annotations

import dataclasses
import importlib
import logging
import math
import warnings

import numpy as np
import pytest
from _constants import replaced
from _probed_library import (
    FL,
    GAIN,
    LENGTHS,
    PROBE,
    Library,
    booked,
    efficiency,
    library,
    partly_probed,
    tile,
)
from _synthetic import spike_pmf
from scipy.optimize import minimize
from scipy.special import gammainc

import rigel.calibration.capture_efficiency as CE
from rigel.calibration.capture_efficiency import CaptureReading, effective_counts
from rigel.calibration.effective_length import UNBOUNDED_REACH
from rigel.calibration.gdna_density import reference_rates
from rigel.calibration.other_strand import other_strand_evidence, strand_columns
from rigel.calibration.region_arrays import boundary_region_indices
from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_POS
from rigel.config import CONSTANTS, CalibrationConfig
from rigel.native import CapturePlaces, PlaceEvidence
from rigel.scan_payload import OnePlaceShares

#: The longest distance between two bases of one fragment.
_REACH = int(LENGTHS.max()) - 1


def _objects(lib: Library, region: np.ndarray, boundary: np.ndarray | bool = False) -> np.ndarray:
    """A mask over regions then boundaries."""
    return np.concatenate([region, np.broadcast_to(boundary, lib.n_regions - 1)])


def _doublings(reading: CaptureReading, truth: np.ndarray, at: np.ndarray) -> np.ndarray:
    """How far these objects read from the truth, in doublings."""
    return np.log2(efficiency(reading)[at] / truth[at])


def _gap_to_capture(lib: Library, truth: np.ndarray) -> np.ndarray:
    """How far every region lies from the next one that holds a captured fragment."""
    at = np.flatnonzero(truth[: lib.n_regions] > 1.0)
    gap = np.maximum(lib.start[at][:, None] - lib.end, lib.start - lib.end[at][:, None])
    return np.min(gap, axis=0)


def _places(lib: Library) -> CapturePlaces:
    return CapturePlaces(np.zeros(lib.n_regions, np.int32), lib.start, lib.end, lib.exon, FL, 1)


def _theta(reading: CaptureReading) -> np.ndarray:
    """The fitted numbers as the likelihood takes them."""
    p = reading.places
    bait = p.bait / LENGTHS.max()
    return np.array([math.log(p.level), p.spread, p.common, p.agreement, math.log(p.share), bait])


def _evidence(
    lib: Library,
    count: np.ndarray,
    error: np.ndarray | float = 0.0,
    surroundings: bool = True,
) -> PlaceEvidence:
    """The evidence the reader weighs at these counts, each known to a log ``error``; without its surroundings, an
    object's own count alone."""
    (S, weight), law = lib.opportunity(), lib.background(count)
    at = lib.signature == 0
    each = np.zeros(int(at.sum()), np.int32)
    rate = reference_rates(count[: at.size][at], S[: at.size][at], each, 1, law.size)[0]
    return PlaceEvidence(
        _places(lib),
        count,
        rate * S,
        np.broadcast_to(error, count.shape).astype(np.float64),
        weight if surroundings else np.zeros_like(weight),
        1.0 / law.size,
        law.departure,
    )


@pytest.fixture(scope="module")
def partial():
    """A library of partly probed genes, its truth, its counts and its reading."""
    lib = partly_probed(1)
    count = lib.draw(0.004, 11)
    return lib, lib.truth(), count, lib.read(count)


# --- capture is read where the probes are, one fragment length at a time ----------------------------------------


def test_a_gene_probed_in_part_is_read_in_part(partial):
    """In one gene the probed exons read near their truth, and all but a stray exon that no fragment joins to a probe
    read exactly 1."""
    lib, truth, _, reading = partial
    S, _ = lib.opportunity()
    exon = _objects(lib, lib.exon) & (S > 0.0)
    probed = exon & (truth > 100.0)
    beyond = exon & (truth == 1.0) & _objects(lib, _gap_to_capture(lib, truth) > 2 * _REACH)
    mixed = np.intersect1d(lib.gene[beyond[: lib.n_regions]], lib.gene[probed[: lib.n_regions]])
    assert mixed.size > 20 and beyond.sum() > 80 and probed.sum() > 120
    assert np.sum(efficiency(reading)[beyond] != 1.0) < 4
    assert np.quantile(np.abs(_doublings(reading, truth, probed)), 0.9) < 0.8
    # the exons within reach of a probe that hold none of it: some read captured until gDNA of their own says otherwise
    near = exon & (truth == 1.0) & ~beyond
    assert np.mean(efficiency(reading)[near] == 1.0) > 0.8


def test_one_probe_in_a_gene_of_a_hundred_exons_is_read_where_it_lies():
    """Genes of a hundred exons with one probe among small genes covered in probes: the one exon and the small genes read
    captured, the ninety-nine others exactly 1. A reader that shares a gene's exons averages the one away, or raises
    them all."""
    rng = np.random.default_rng(5)
    genes = []
    for g in range(8):
        pieces, starts, at = [], [], 0
        for i in range(100):
            starts += tile(at, 150) if i == 50 and g % 2 == 0 else []
            pieces += [(True, 150), (False, 700)]
            at += 850
        genes.append((pieces[:-1], starts))
    for g in range(80):
        genes.append(([(True, 600)], tile(0, 600) if g % 2 else []))
    lib = library([genes[i] for i in rng.permutation(len(genes))])
    truth = lib.truth()
    reading = lib.read(lib.draw(0.02, 7))
    n = lib.n_regions
    large = np.bincount(lib.gene[lib.exon])[lib.gene] == 100
    lone = _objects(lib, lib.exon & large & (truth[:n] > 1.0))
    others = _objects(lib, lib.exon & large & (truth[:n] == 1.0))
    small = _objects(lib, lib.exon & ~large)
    assert lone.sum() == 4 and others.sum() == 796
    assert np.abs(_doublings(reading, truth, lone)).max() < 1.0
    np.testing.assert_array_equal(efficiency(reading)[others], 1.0)
    assert np.abs(_doublings(reading, truth, small)).max() < 0.5


def test_a_probe_says_nothing_of_an_exon_a_fragment_cannot_reach(partial):
    """At fixed numbers, an exon's own gDNA moves the posterior of the objects within one fragment of its target bases
    and of no other, however many exons of the same gene lie beyond."""
    lib, _, count, reading = partial
    places, theta = _places(lib), _theta(reading)
    S, weight = lib.opportunity()

    def posterior(k: np.ndarray):
        # at one uncaptured law, whatever the count that is moved
        zero = np.zeros_like(k)
        return PlaceEvidence(places, k, 0.004 * S, zero, weight, 0.1, 0.01).posterior(theta)

    base, n, cut = posterior(count), lib.n_regions, lib.end[:-1]
    far_in_gene = 0
    for r in np.flatnonzero(lib.exon & (lib.length >= 300))[::20]:
        more = count.copy()
        more[r] += 500.0
        moved = np.any([a != b for a, b in zip(base, posterior(more))], axis=(0, 1))
        assert moved[r] and moved[n:].any()
        # a region's fragments hold only its own bases; a boundary's, those within a fragment of the cut
        assert not np.any(moved[:n][np.arange(n) != r])
        outside = np.maximum(lib.start[r] - cut, cut - lib.end[r])
        assert not np.any(moved[n:][outside >= _REACH])
        gap = np.maximum(lib.start - lib.end[r], lib.start[r] - lib.end)
        far_in_gene += int(np.sum(lib.exon & (lib.gene == lib.gene[r]) & (gap >= _REACH)))
    assert far_in_gene > 20


def test_a_40_base_exon_is_read_from_the_fragments_around_it():
    """An exon of 40 bases holds no fragment, so all that is known of it lies in the fragments that cross its two edges.
    Probed, both edges read near their truth from a few gDNA fragments; not probed, both read exactly 1 but for a few
    where a stray fragment lies, though the exons at either end of the gene are probed alike. The exon itself, with
    nothing to read, is unresolved."""
    ends = tile(0, 400) + tile(3440, 400)
    pieces = [(True, 400), (False, 1500), (True, 40), (False, 1500), (True, 400)]
    lib = library([(pieces, ends + (tile(1900, 40) if g % 2 else [])) for g in range(160)])
    truth, n = lib.truth(), lib.n_regions
    count = lib.draw(4e-5, 3)
    reading = lib.read(count)
    tiny = np.flatnonzero(lib.length == 40)
    np.testing.assert_array_equal(reading.efficiency_region[tiny], 1.0)
    assert not reading.resolved_region[tiny].any()
    edges = np.zeros(2 * n - 1, bool)
    edges[n + tiny - 1] = edges[n + tiny] = True
    probed, bare = edges & (truth > 1.0), edges & (truth == 1.0)
    assert probed.sum() == bare.sum() == 160 and np.median(count[probed]) < 6.0
    assert np.mean(efficiency(reading)[probed] > 30.0) > 0.9
    assert np.quantile(np.abs(_doublings(reading, truth, probed)), 0.9) < 1.0
    raised = bare & (efficiency(reading) > 1.0)
    assert raised.sum() < 10 and (raised & (count == 0.0)).sum() < 3


def test_a_library_of_small_exons_is_read_from_the_fragments_on_their_edges():
    """An exon of 150 bases holds few fragments whole. In a thin library a probed one has a tenth of a fragment of its own
    and two or three across each edge, and those show its capture: they speak for the library's, and nine in ten of
    the probed exons read near their truth."""
    pieces = [(True, 150), (False, 900), (True, 150), (False, 900), (True, 150)]
    probes = tile(0, 150) + tile(1050, 150) + tile(2100, 150)
    lib = library([(pieces, each) for each in [probes, []] * 150])
    truth, count, n = lib.truth(), lib.draw(3e-5, 3), lib.n_regions
    probed = lib.exon & (truth[:n] > 1.0)
    assert probed.sum() == 450 and count[:n][probed].mean() < 0.2
    reading = lib.read(count)
    assert reading.weight == 1.0
    assert np.quantile(np.abs(_doublings(reading, truth, _objects(lib, probed))), 0.9) < 0.8
    assert np.mean(reading.efficiency_region[lib.exon & ~probed] == 1.0) > 0.95


def test_an_exon_with_no_gdna_of_its_own_is_read_from_its_surroundings():
    """A 130-base exon holds the shortest fragments alone. Beside a probed exon 80 bases away its edges' fragments hold
    the probe, and it reads captured before it has a fragment of its own; beside a bare exon it reads 1."""
    rng = np.random.default_rng(8)
    pieces = [(True, 300), (False, 80), (True, 130), (False, 1500), (True, 400)]
    genes = [(pieces, probes) for probes in [tile(0, 300) + tile(380, 130), []] * 80]
    lib = library([genes[i] for i in rng.permutation(len(genes))])
    truth, count = lib.truth(), lib.draw(0.0008, 21)
    reading = lib.read(count)
    small = np.flatnonzero(lib.length == 130)
    empty = count[small] == 0.0
    c, probed = reading.efficiency_region[small], truth[small] > 100.0
    assert (probed & empty).sum() > 20
    assert np.mean(c[probed & empty] > 30.0) > 0.9
    np.testing.assert_array_equal(c[~probed & empty], 1.0)


def test_exons_covered_at_their_ends_alone_are_read_captured():
    """Probes over both ends of a long exon raise the fragments on its edges far more than those inside it. An exon
    that falls short of the level its edges share is still captured, and reads so at every draw of a thin library."""
    pieces = [(True, 900), (False, 2000)] * 2 + [(True, 900)]
    ends = [first + at for first in (0, 2900, 5800) for at in (-PROBE // 2, 900 - PROBE // 2)]
    lib = library([(pieces, [] if g % 5 else ends) for g in range(40)])
    truth, n = lib.truth(), lib.n_regions
    exons = lib.exon & (truth[:n] > 1.0)
    assert truth[n:].max() > 8.0 * truth[:n][exons].max() > 80.0
    for seed in range(1, 7):
        reading = lib.read(lib.draw(2e-4, seed))
        assert reading.weight > 0.8
        assert np.median(reading.efficiency_region[exons]) > 5.0


def test_a_probe_in_an_intron_is_read_where_it_lies():
    """A design may lay probes where nothing is annotated as an exon. An intron that holds some reads what its own gDNA
    shows, a quarter of the exons' level, though the exons are so alike that the library's level hardly varies. All but a
    stray other intron read exactly 1, and what the introns hold moves no exon."""
    rng = np.random.default_rng(9)
    genes = []
    for g in range(150):
        starts = tile(0, 400) if g % 2 else []
        starts += [400 + 900 + 150 * i for i in range(3)] if rng.random() < 0.1 else []
        genes.append(([(True, 400), (False, 2500), (True, 400)], starts))
    lib = library(genes)
    truth, S = lib.truth(), lib.opportunity()[0]
    reading = lib.read(lib.draw(0.004, 2))
    n = lib.n_regions
    holds = _objects(lib, lib.intron & (truth[:n] > 1.0)) & (S > 0.0)
    bare = _objects(lib, lib.intron & (truth[:n] == 1.0))
    # the introns of a gene whose first exon is probed catch the probes' edges as well: those that hold their own
    held = holds & (truth > 20.0)
    assert held.sum() > 3 and bare.sum() > 60
    assert (
        math.sqrt(reading.places.spread) < 0.03 and truth[held].max() < 0.3 * reading.places.level
    )
    assert np.abs(_doublings(reading, truth, held)).max() < 0.2
    c = efficiency(reading)[bare]
    assert np.mean(c == 1.0) > 0.98 and c.max() < 2.0
    exon = _objects(lib, lib.exon)
    assert np.quantile(np.abs(_doublings(reading, truth, exon)), 0.9) < 0.5


def test_an_intron_is_not_captured_because_the_exons_are():
    """Every exon of the library is probed and no intron is. How often a place on the target is captured says nothing of
    an intron, so one that holds the few gDNA fragments the background expects of it, or none, reads 1."""
    pieces = [(True, 400), (False, 2500), (True, 400), (False, 2500), (True, 400)]
    lib = library([(pieces, tile(0, 400) + tile(2900, 400) + tile(5800, 400))] * 100)
    count = lib.draw(4e-4, 1)
    reading = lib.read(count)
    n, S = lib.n_regions, lib.opportunity()[0]
    assert reading.places.share > 0.98 and reading.weight == 1.0
    inside = np.flatnonzero(lib.intron)
    expected = 4e-4 * S[inside]
    assert np.all((expected > 0.5) & (expected < 1.5)) and count[inside].max() >= 3.0
    assert np.all(reading.efficiency_region[lib.exon] > 50.0) and inside.size == 200
    np.testing.assert_array_equal(reading.efficiency_region[inside], 1.0)
    assert n == lib.exon.size


def test_what_one_intron_holds_moves_no_other_introns_reading():
    """An intron holds none of the target, so nothing around it speaks for it and it speaks for nothing. Millions of
    fragments booked on one, as an unannotated transcript's might be, leave every other object's reading as it was, to
    the precision a reading is searched to, the weakly probed introns' among them."""
    genes = []
    for g in range(300):
        starts = tile(0, 300) + tile(1800, 500) + tile(3800, 500) if g % 3 == 0 else []
        starts += [(1000, 0.15)] if g % 10 == 1 else []
        genes.append(
            ([(True, 300), (False, 1500), (True, 500), (False, 1500), (True, 500)], starts)
        )
    lib = library(genes)
    count = lib.draw(2.5e-3, 3)
    far = np.flatnonzero(lib.intron)[-1]
    more = count.copy()
    more[far] = 1.0e7
    before, after = (efficiency(lib.read(k)) for k in (count, more))
    others = np.arange(count.size) != far
    raised = _objects(lib, lib.intron) & others & (before > 1.0)
    assert raised.sum() > 2 and before[raised].max() < 10.0
    np.testing.assert_allclose(after[others], before[others], rtol=1e-9)


def test_annotation_cuts_do_not_move_an_evenly_probed_exons_reading():
    """One 900-base probed exon, whole or cut by annotation into three or six: its pieces' readings, weighed by their
    opportunity, agree with the whole's within its counting error."""
    total = {}
    for cuts in (1, 3, 6):
        pieces = [(True, 900 // cuts)] * cuts + [(False, 800), (True, 300)]
        lib = library([(pieces, probes) for probes in [tile(0, 900), []] * 60])
        reading = lib.read(lib.draw(0.004, 30 + cuts))
        S, weight = lib.opportunity()
        n, inside = lib.n_regions, np.zeros(2 * lib.n_regions - 1, bool)
        for g in range(0, 120, 2):
            f = np.flatnonzero(lib.gene == g)[0]
            inside[f : f + cuts] = True
            inside[n + f : n + f + cuts - 1] = True
        # in fragments a base, so that a draw's own background rate stays out of the comparison
        each = reading.background_rate * efficiency(reading)
        total[cuts] = np.average(each[inside], weights=(S * weight)[inside])
    assert total[3] == pytest.approx(total[1], rel=0.05)
    assert total[6] == pytest.approx(total[1], rel=0.05)


def test_two_capture_levels_read_near_their_own():
    """Probes that catch well and probes that catch poorly, a gene each: every exon reads near its own truth, and the
    library's one level pulls neither toward the other."""
    tiers = [(0.05, [(s, 0.05) for s in tile(0, 900)]), (5.0, tile(0, 900)), (0.0, [])]
    lib = library([([(True, 900)], tiers[g % 3][1]) for g in range(240)])
    truth = lib.truth()
    reading = lib.read(lib.draw(0.02, 4))
    exon = _objects(lib, lib.exon)
    low, high = exon & (truth > 1.0) & (truth < 10.0), exon & (truth > 300.0)
    assert low.sum() == high.sum() == 80
    for tier in (low, high):
        assert abs(np.median(_doublings(reading, truth, tier))) < 0.2
        assert np.abs(_doublings(reading, truth, tier)).max() < 1.0
    assert np.sum(efficiency(reading)[exon & (truth == 1.0)] != 1.0) < 3


def test_levels_that_vary_widely_leave_the_uncaptured_exons_at_1():
    """Of six probed genes five are caught weakly and one strongly, so the levels vary more than an exponential does. The
    fit takes the widest law that does not pile up at zero. A wider one would describe exons that are not captured. Over
    twelve draws none of these sixty read above 1 at the widest law allowed, and up to three at the one the counts ask
    for, whose relative variance is 3.8."""
    gains = [0.02] * 5 + [5.0]
    probes = [[(s, gain) for s in tile(0, 900)] for gain in gains] + [[], []]
    lib = library([([(True, 900)], probes[g % 8]) for g in range(240)])
    truth = lib.truth()
    reading = lib.read(lib.draw(0.01, 8))
    exon = _objects(lib, lib.exon)
    captured = truth[exon & (truth > 1.0)] - 1.0
    assert np.var(captured) > 4.0 * np.mean(captured) ** 2
    assert reading.places.spread == 1.0
    assert abs(np.median(_doublings(reading, truth, exon & (truth > 1.0)))) < 0.1
    assert np.sum(efficiency(reading)[exon & (truth == 1.0)] > 1.0) < 2


@pytest.mark.parametrize("rate, apart", [(3e-6, 0.3), (1e-5, 0.42)])
def test_a_thin_library_sets_no_exon_far_apart_from_its_like(rate, apart):
    """Every other gene is probed at each of its eight exons, 1.1 kilobases apart, and a probed exon holds a fragment or
    less. Two isoforms take the odd and the even exons, which are captured alike, so their lengths should come out alike:
    the chance of a fragment may part them by this many doublings on average. A fit that leaves out how likely each
    object's surroundings are does not see how many places are captured, and parts them by 0.56 and 0.59."""
    pieces = [(True, 200), (False, 900)] * 7 + [(True, 200)]
    probes = [p for i in range(8) for p in tile(1100 * i, 200)]
    lib = library([(pieces, each) for each in [probes, []] * 60])
    n, S, at = lib.n_regions, lib.opportunity()[0], np.flatnonzero(lib.exon)
    probed = (lib.truth()[at] > 1.0).reshape(-1, 8)[:, 0]
    assert probed.sum() == 60
    parted = []
    for seed in range(6):
        length = efficiency(lib.read(lib.draw(rate, seed))) * S
        # an exon and half of the fragments across each of its edges
        each = (length[at] + 0.5 * (length[n + at - 1] + length[n + at])).reshape(-1, 8)[probed]
        parted.append(np.abs(np.log2(each[:, ::2].sum(axis=1) / each[:, 1::2].sum(axis=1))).mean())
    assert np.mean(parted) < apart


# --- what the surroundings are worth -----------------------------------------------------------------------------


def _small_exon_error(lib: Library, rate: float) -> tuple[float, float]:
    """The captured yield the readings of the exons under 200 bases get wrong over four draws, each exon read at the
    library's numbers from its own count alone and with its surroundings."""
    truth, S = lib.truth(), lib.opportunity()[0]
    small = _objects(lib, lib.exon & (lib.length < 200)) & (S > 0.0)
    wrong = [0.0, 0.0]
    for seed in range(4):
        count = lib.draw(rate, 100 + seed)
        theta = _theta(lib.read(count))
        for near in (0, 1):
            evidence = _evidence(lib, count, surroundings=bool(near))
            c = CE._median_efficiency(*evidence.posterior(theta))
            wrong[near] += float(np.sum((np.abs(c - truth) * S)[small]))
    return wrong[0], wrong[1]


def test_surroundings_mend_the_small_exons_of_a_library_probed_by_the_gene():
    """Where neighbours are probed alike, exons that hold a fragment or two of their own are read nearer their truth
    with their surroundings than alone."""
    rng = np.random.default_rng(6)
    genes = []
    for _ in range(120):
        pieces, starts, at, probed = [], [], 0, rng.random() < 0.4
        for bases, intron in zip(
            rng.choice([150, 180, 400, 900], 6), rng.choice([80, 150, 700], 6)
        ):
            starts += tile(at, int(bases)) if probed else []
            pieces += [(True, int(bases)), (False, int(intron))]
            at += int(bases + intron)
        genes.append((pieces[:-1], starts))
    alone, near = _small_exon_error(library(genes), 0.0003)
    assert near < 0.9 * alone


def test_surroundings_cost_little_where_every_exon_is_probed_or_not_on_its_own(partial):
    """The design least like its neighbours: a small unprobed exon beside a probed one is read captured until it holds
    gDNA of its own, and of what the small exons lose to that they gain most back."""
    alone, near = _small_exon_error(partial[0], 0.0008)
    assert near < 1.4 * alone


# --- what teaches the library, and what each object is read at ----------------------------------------------------


def _bare(n_genes: int = 200) -> Library:
    """Genes of four exons and no probe."""
    pieces = [
        (True, 300),
        (False, 900),
        (True, 600),
        (False, 900),
        (True, 300),
        (False, 900),
        (True, 900),
    ]
    return library([(pieces, [])] * n_genes)


def _misbooked(lib: Library, rate: float, seed: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """A library with no capture, one in fifty of whose loud exons books a part of its RNA as gDNA: its counts, its RNA
    and those exons."""
    rng = np.random.default_rng(seed)
    count = lib.draw(rate, seed)
    rna = lib.rna(np.exp(rng.normal(0.0, 1.5, lib.gene.max() + 2))[lib.gene])
    loud = np.sort(np.argsort(rna)[-300:][::25])
    count[loud] += np.round(0.05 * rna[loud])
    assert rna[loud].sum() < 0.1 * rna.sum()
    return count, rna, loud


@pytest.mark.parametrize("rate", [2e-6, 4e-5, 4e-3])
def test_rna_booked_as_gdna_is_not_capture(rate):
    """A dozen loud exons hold RNA the solve booked as gDNA, many times what the background expects. They carry less than
    a tenth of all RNA, and capture that raised them would have raised their RNA alike, so none is read, with hardly a
    gDNA fragment in the library or with many."""
    lib = _bare()
    count, rna, loud = _misbooked(lib, rate, 3)
    assert np.median(count[loud] / (rate * lib.opportunity()[0][loud])) > 5.0
    reading = lib.read(count, rna=rna)
    assert reading.places.level > 50.0
    _assert_flat(reading)


def test_a_count_the_solve_is_unsure_of_teaches_nothing():
    """In a library that keeps no strand the solve guesses what lies under RNA. RNA booked as gDNA and stated with a wide
    error teaches the library nothing, where the same count stated as known looks like places captured a hundredfold."""
    lib = _bare()
    count, rna, loud = _misbooked(lib, 0.004, 3)
    error = np.zeros(count.size)
    error[loud] = 3.0
    sure, unsure = (lib.read(count, rna=rna, error=e).places for e in (0.0, error))
    assert sure.level > 50.0 and unsure.level < 0.1


def test_a_captured_exons_level_is_what_is_known_around_it_not_its_own_unsure_count(partial):
    """An exon loud with RNA leaves the solve unsure of its gDNA, which may be booked at a fifth or at five times what
    it holds. Among probed exons it still reads captured, about a doubling from its truth at most: the fragments across
    its edges and the library's own level say how high, and its own count hardly does."""
    lib, truth, count, _ = partial
    n = lib.n_regions
    probed = np.flatnonzero(lib.exon & (truth[:n] > 100.0) & (lib.length >= 300))[::4]
    assert probed.size > 20
    read = []
    for part in (0.2, 1.0, 5.0):
        stated, error = count.copy(), np.zeros(count.size)
        stated[probed] *= part
        error[probed] = 3.0
        read.append(np.log2(lib.read(stated, error=error).efficiency_region[probed]))
        assert np.median(np.abs(read[-1] - np.log2(truth[probed]))) < 1.2
    # booked 25 times apart, they read less than half a doubling apart
    assert np.quantile(np.ptp(read, axis=0), 0.9) < 0.5


def test_whether_an_object_is_captured_is_asked_of_the_count_it_is_booked_with(partial):
    """In a captured library the gDNA booked on a loud bare exon, or in a loud bare intron, may be RNA. The solve says
    it is unsure, so the library learns nothing of it; but the EM's prior holds the object to that gDNA, and one booked
    at forty times the background is read as captured, for no uncaptured object would hold it."""
    lib, truth, count, reading = partial
    n = lib.n_regions
    S = lib.opportunity()[0][:n]
    bare = (truth[:n] == 1.0) & (reading.efficiency_region == 1.0) & (lib.length >= 300)
    for kind in (lib.exon, lib.intron):
        at = np.flatnonzero(kind & bare)[::4]
        stated, error = count.copy(), np.zeros(count.size)
        stated[at] = 40.0 * 0.004 * S[at]
        error[at] = 3.0
        read = lib.read(stated, error=error)
        assert at.size > 15 and np.all(read.efficiency_region[at] > 5.0)
        others = np.setdiff1d(np.arange(n), at)
        moved = np.log2(read.efficiency_region[others] / reading.efficiency_region[others])
        assert np.mean(np.abs(moved) < 0.1) > 0.95


@pytest.mark.parametrize("copies", [3.0, 10.0, 100.0, 1000.0])
def test_an_amplified_gene_does_not_hide_the_librarys_capture(copies):
    """One bare gene at up to a thousand copies, its introns too: the captured exons still read near their truth and
    the bare genes 1."""
    pieces = [(True, 400), (False, 900), (True, 400)]
    lib = library([(pieces, probes) for probes in [tile(0, 400) + tile(1300, 400), []] * 60])
    truth, n = lib.truth(), lib.n_regions
    at = np.where(lib.gene == 1, copies, 1.0)
    reading = lib.read(lib.draw(0.004, 5, copies=at))
    exon = _objects(lib, lib.exon & (lib.gene != 1))
    probed, bare = exon & (truth > 100.0), exon & (truth == 1.0)
    assert reading.weight > 0.9
    assert np.quantile(np.abs(_doublings(reading, truth, probed)), 0.9) < 0.5
    np.testing.assert_array_equal(efficiency(reading)[bare], 1.0)
    assert probed[:n].sum() == 120


def _with_a_second_genome(
    probes: list, gap: int = 6000, many: float = 5000.0
) -> tuple[Library, int, np.ndarray]:
    """120 genes, every other one at these probes, and a second reference of four genes of one exon at ``many`` copies,
    ``gap`` bases between them: the library, that reference's first region, and every region's copies."""
    pieces = [(True, 400), (False, 900), (True, 400)]
    lib = library([(pieces, each) for each in [probes, []] * 60] + [([(True, 700)], [])] * 4)
    first = lib.n_regions - 8  # the four exons, each with the gap after it
    length = lib.length.copy()
    length[first + 1 :: 2] = gap
    end = np.cumsum(length)
    copies = np.where(np.arange(lib.n_regions) >= first, many, 1.0)
    return dataclasses.replace(lib, start=end - length, end=end), first, copies


@pytest.mark.parametrize("rate", [2e-5, 4e-3])
def test_a_genome_of_many_copies_is_not_capture(rate):
    """A cell holds thousands of mitochondrial genomes. Their genes' gDNA stands far above the nuclear background with
    no probe near them, and so does what lies between them: they are not captured, however much of the RNA is theirs."""
    lib, first, copies = _with_a_second_genome([])
    rna = lib.rna(0.05) * np.where(copies > 1.0, 100.0, 1.0)
    for seed in range(3):
        reading = lib.read(lib.draw(rate, seed, copies), rna=rna, second=first)
        assert np.average(np.log2(reading.efficiency_region), weights=rna) < 0.25
        assert np.all(reading.efficiency_region[first:] < 1.5)


@pytest.mark.parametrize("gap", [121, 130, 180])
def test_a_genome_whose_copies_show_in_a_fragment_or_two_is_not_captured(gap):
    """Three hundred copies lie in genes this far apart, and none to a handful of gDNA fragments between them. A rate read
    from so few is hardly known, and what stands above it on the exons may as well be the copies: at no draw are they
    taken for more than a few-fold capture, never for three hundredfold."""
    lib, first, copies = _with_a_second_genome([], gap=gap, many=300.0)
    rna = lib.rna(0.05) * np.where(copies > 1.0, 20.0, 1.0)
    second = np.arange(lib.n_regions) >= first
    held, highest = [], []
    for seed in range(6):
        count = lib.draw(2e-4, seed, copies)
        held.append(count[: lib.n_regions][second & ~lib.exon].sum())
        reading = lib.read(count, rna=rna, second=first)
        highest.append(reading.efficiency_region[second].max())
    assert max(highest) < 4.0
    assert min(held) < 3.0 and max(held) < 20.0


@pytest.mark.parametrize("probes", [[], tile(0, 400) + tile(1300, 400)])
def test_a_genome_with_nothing_off_its_exons_reads_1_and_teaches_nothing(probes, caplog):
    """The many copies lie in genes 60 bases apart, so no fragment lies between them to say how many they are. Nothing
    tells that gDNA from captured gDNA: the genome reads 1, the log says so, and beside a captured nuclear genome or an
    uncaptured one the library reads as it does without it."""
    lib, first, copies = _with_a_second_genome(probes, gap=60)
    truth, count = lib.truth(), lib.draw(0.004, 5, copies)
    rna = lib.rna(0.05) * np.where(copies > 1.0, 20.0, 1.0)
    logger = "rigel.calibration.capture_efficiency"
    with caplog.at_level(logging.INFO, logger=logger):
        reading = lib.read(count, rna=rna, second=first)
    assert "1 reference sequences hold gDNA and nothing off the exons" in caplog.text
    n = lib.n_regions
    np.testing.assert_array_equal(reading.efficiency_region[first:], 1.0)
    assert reading.weight == 1.0 if probes else reading.weight < 0.15
    # and none of its RNA counts among the RNA that capture is asked to account for
    more = lib.read(count, rna=rna * np.where(copies > 1.0, 100.0, 1.0), second=first)
    assert more.added_share == pytest.approx(reading.added_share, rel=1e-9)
    probed = lib.exon & (truth[:n] > 100.0)
    if probes:
        error = np.log2(reading.efficiency_region[probed] / truth[:n][probed])
        assert probed.sum() == 120 and np.quantile(np.abs(error), 0.9) < 0.3


def test_a_genome_of_many_copies_leaves_the_librarys_capture_as_it_reads():
    """Beside a captured nuclear genome the many copies change no other reading: the probed exons read near their
    truth, and the second genome's read 1."""
    lib, first, copies = _with_a_second_genome(tile(0, 400) + tile(1300, 400))
    truth, count = lib.truth(), lib.draw(0.004, 5, copies)
    reading = lib.read(count, second=first)
    region = np.arange(lib.n_regions)
    probed = lib.exon & (truth[: lib.n_regions] > 100.0)
    assert reading.weight > 0.9 and probed.sum() == 120
    np.testing.assert_allclose(
        np.median(np.log2(reading.efficiency_region[probed] / truth[: lib.n_regions][probed])),
        0.0,
        atol=0.2,
    )
    np.testing.assert_array_equal(reading.efficiency_region[lib.exon & (region >= first)], 1.0)


@pytest.mark.parametrize("longest", [600, 1000])
def test_a_rare_long_fragment_moves_hardly_a_reading(partial, longest):
    """One fragment in a million of the length law is far longer than the rest, as a stray alignment makes it. Hardly a
    fragment is concerned, so the readings stay where they were: by a fiftieth of a doubling over the captured gDNA, and
    all but one object in thirty by less than a tenth."""
    lib, truth, count, reading = partial
    law = np.zeros(longest + 1)
    law[: FL.size] = FL
    law[longest] = 1e-6
    stray = lib.read(count, gdna_fl_pmf=law / law.sum())
    moved = np.abs(np.log2(efficiency(stray) / efficiency(reading)))
    assert np.average(moved, weights=lib.opportunity()[0] * truth) < 0.02
    assert np.mean(moved > 0.1) < 0.03


# --- where there is nothing to read ------------------------------------------------------------------------------


def _assert_flat(reading: CaptureReading) -> None:
    np.testing.assert_array_equal(efficiency(reading), 1.0)
    assert reading.weight == 0.0 and reading.saturation == 1.0
    assert reading.reason


@pytest.mark.parametrize("rate", [2e-6, 2e-5, 2e-4, 4e-3, 4e-2])
def test_a_library_with_no_capture_reads_1(rate):
    """Uncaptured libraries at every depth: whatever the fit makes of chance, no object is read above 1."""
    lib = _bare()
    for seed in range(3):
        _assert_flat(lib.read(lib.draw(rate, seed)))


def test_what_the_solve_books_on_every_exon_by_default_is_not_capture():
    """A library without gDNA: the solve still books a hundredth of a fragment on each exon, known to no better than a
    factor of eight, and over six hundred exons that comes to many times what the intergenic regions hold. No exon is
    seen to be captured, so whatever the fit makes of it, none is read above 1."""
    lib = library([([(True, 300), (False, 900), (True, 600)], [])] * 300)
    n = lib.n_regions
    exon = _objects(lib, lib.exon)
    for seed in range(3):
        count = np.zeros(2 * n - 1)
        count[exon] = 0.01 * np.random.default_rng(seed).exponential(size=exon.sum())
        count[np.flatnonzero(lib.signature == 0)[::200]] = 1.0
        reading = lib.read(count, rna=100.0 * lib.exon, error=np.where(exon, 2.15, 0.0))
        assert reading.places.level > 5.0
        _assert_flat(reading)


def test_gdna_uneven_from_place_to_place_is_not_capture():
    """Uncaptured gDNA whose level varies by a third from region to region, held by hundreds of fragments each, far
    more than counting them can vary. The background's law has learned that scatter from the intergenic regions, so the
    exons that lie above it move the RNA by a fiftieth of a doubling at most. Read against a background without scatter
    they would move it by a quarter of a doubling and more."""
    lib = _bare()
    for seed in range(3):
        copies = np.random.default_rng(100 + seed).gamma(9.0, 1.0 / 9.0, lib.n_regions)
        count = lib.draw(0.4, seed, copies)
        mean = 0.4 * lib.opportunity()[0]
        apart = np.abs(count - mean)[: lib.n_regions][lib.exon] > 5.0 * np.sqrt(
            mean[: lib.n_regions][lib.exon]
        )
        assert apart.mean() > 0.1
        law = lib.background(count)
        shift = [
            np.average(
                np.log2(lib.read(count, background=each).efficiency_region), weights=lib.rna()
            )
            for each in (law, dataclasses.replace(law, size=1e12))
        ]
        assert shift[0] < 0.04 and shift[1] > 0.1


def test_no_gdna_reads_no_capture():
    """Without one gDNA fragment capture is not measurable, whatever the RNA: the reading is flat and says why."""
    lib = partly_probed(4)
    count = np.zeros(2 * lib.n_regions - 1)
    reading = lib.read(count)
    _assert_flat(reading)
    assert reading.places is None and "no gDNA" in reading.reason


def test_no_gdna_where_the_reads_are_claims_no_capture(partial):
    """The captured level is seen on the exons' edges alone, and the exons that carry the RNA lie where no probe
    reaches them or their edges: nothing the gDNA shows accounts for a read, and no capture is claimed."""
    lib, truth, count, _ = partial
    n = lib.n_regions
    bare = lib.exon & (truth[:n] == 1.0) & (count[:n] == 0.0)
    # on one reference, region r lies between the boundaries r - 1 and r
    bare[1:-1] &= (truth[n:-1] == 1.0) & (truth[n + 1 :] == 1.0)
    assert bare.sum() > 100
    reading = lib.read(np.where(_objects(lib, lib.exon), 0.0, count), rna=250.0 * bare)
    _assert_flat(reading)
    assert reading.background_rate > 0.0 and reading.places is not None
    assert "speak against capture" in reading.reason


@pytest.mark.parametrize("rate", [1e-6, 1e-5, 4e-5, 2e-4])
def test_a_thin_library_is_read_or_stood_down_and_never_breaks(rate):
    """Few fragments, evenly captured: what is published is finite and at least 1, and the fitted level is within a
    few-fold of the most a probe adds."""
    pieces = [(True, 300), (False, 900), (True, 200)]
    lib = library([(pieces, probes) for probes in [tile(0, 300), []] * 125])
    for seed in range(3):
        c = efficiency(reading := lib.read(lib.draw(rate, seed)))
        assert np.all(np.isfinite(c)) and c.min() >= 1.0
        if reading.places is not None:
            assert all(np.isfinite(v) for v in dataclasses.astuple(reading.places))
            assert reading.places.level < 4.0 * GAIN * PROBE


def test_a_library_with_no_intergenic_sequence_is_read_on_its_introns(partial):
    """Where genes cover every base there is no intergenic region to read the background from. The introns take their
    place, and the exons read as they do beside intergenic regions. The library holds no RNA: genes that touch count as one,
    and what one gene alone shows is not read."""
    lib, truth, count, reading = partial
    covered = np.where(lib.signature == 0, BIT_INTRON_POS, lib.signature).astype(np.uint8)
    lib = dataclasses.replace(lib, signature=covered)
    assert not lib.background(count).informative
    alone = lib.read(count, rna=0.0 * lib.rna())
    assert alone.background_rate == pytest.approx(0.004, rel=0.3)
    probed = _objects(lib, lib.exon) & (truth > 100.0)
    np.testing.assert_allclose(efficiency(alone)[probed], efficiency(reading)[probed], rtol=0.3)


def test_probes_off_the_annotation_leave_the_exons_alone(partial):
    """Four probes in one intergenic gap in twenty: the background stays near the uncaptured gDNA's, the exons read as
    they did, and the gaps that hold probes read captured, for they are."""
    lib, truth, _, _ = partial
    held = np.flatnonzero(lib.signature == 0)[::20]
    strewn = np.sort(
        np.r_[lib.probes, np.add.outer(lib.start[held], 2000 + 150 * np.arange(4)).ravel()]
    )
    more = dataclasses.replace(lib, probes=strewn, gain=np.full(strewn.size, GAIN))
    reading = more.read(more.draw(0.004, 11))
    assert reading.background_rate == pytest.approx(0.004, rel=0.3)
    probed = _objects(lib, lib.exon) & (truth > 100.0)
    assert np.quantile(np.abs(_doublings(reading, truth, probed)), 0.9) < 0.8
    assert np.abs(_doublings(reading, more.truth(), held)).max() < 0.5


# --- whether the library was captured ----------------------------------------------------------------------------


def _share_of(lib: Library, args: dict, monkeypatch) -> float:
    """The share of the exons that look captured which the reader takes to hold RNA of the other strand."""
    shares, fitted = [], CE.other_strand_share
    monkeypatch.setattr(
        CE, "other_strand_share", lambda *a: shares.append(fitted(*a)) or shares[-1]
    )
    lib.read(**args)
    return shares[0]


@pytest.mark.parametrize("keeps", [True, False])
def test_the_library_is_read_by_the_share_of_its_exons_fragments_that_capture_has_added(
    keeps, monkeypatch
):
    """A spliced fragment is asked at the better seen of the two boundaries it may lie on, or half at each where neither is
    seen better, and the gDNA where it lies, once and as far as it is known. In a library that ``keeps`` its strands an exon or an edge
    says that it is captured, or that it is not, by ``tanh(d/2)``, where ``d`` nats is what its strands say. In another it
    says yes by the chance ``1 − e^−g`` that gDNA is known around it, if it is read as captured, and no by all the rest. Of
    the fragments on the objects that are read as captured, at a median ``c`` of what is known, as much is captured as says
    yes among all that says anything, and capture added ``1 − 1/c`` of that; and so on the others, where it added all. One
    fragment says yes and one no to begin with, in either set and of the whole. Where the odds of the share that capture
    added are one half or less no capture is read, and above that all of it is. The saturated level is the
    median efficiency of the RNA that capture is seen to have added, the gene that holds the most of it counted as the
    next, and of anything else no gene counts for more than all the others together."""
    pieces = [(True, 200), (False, 900), (True, 400)]
    probes = tile(0, 200) + tile(1100, 400)
    lib = library([(pieces, each) for each in [probes, []] * 100])
    n, captured, source = lib.n_regions, lib.truth() > 1.0, lib.junctions()[0]
    gene_of = np.r_[lib.gene, np.maximum(lib.gene[:-1], lib.gene[1:])]
    args = dict(count=lib.draw(3e-4, 3), error=np.zeros(2 * n - 1), rna=lib.rna())
    if keeps:
        args = _with_the_other_strands_rna(lib, np.zeros(2 * n - 1), 3e-4, 3)
    others = _share_of(lib, args, monkeypatch)
    count, error = args["count"], np.where(args["count"] > 0.0, args["error"], 0.0)
    unspliced, odds = np.r_[args["rna"], args.get("rna_boundary", np.zeros(n - 1))], []

    def heard(fragments, of):
        by_gene = np.bincount(gene_of[of], fragments, minlength=1)
        return min(by_gene.sum(), 2.0 * (by_gene.sum() - by_gene.max()))

    on, weight = _objects(lib, lib.exon, lib.exon[1:] | lib.exon[:-1]), lib.opportunity()[1]
    for loud in (0.2, 1.0, 1.5, 100.0):
        spliced = 1000.0 * np.where(captured[source], 1.0, loud)
        reading = lib.read(**args, rna_junction=spliced)
        evidence, theta = _evidence(lib, count, error), _theta(reading)
        known, *law = evidence.posterior(theta)
        added = 1.0 - 1.0 / CE._median_efficiency(known, *law)
        shows = -np.expm1(-evidence.known_count())
        yes = np.where(added > 0.0, shows, 0.0)
        no = 1.0 - yes
        if keeps:
            columns = strand_columns(*args["strands"][:5])
            word = np.tanh(evidence.own_evidence(theta, *columns, 0.0, others)[1] / 2.0)
            word = np.where(
                columns[2] >= 0.0, word, 0.0
            )  # nothing where RNA of one strand alone cannot lie
            yes, no = np.maximum(word, 0.0), np.maximum(-word, 0.0)
        ends = np.array([n + source, n + source + 1])
        seen = (added * shows)[ends]
        better = (seen == seen.max(axis=0)) / (seen == seen.max(axis=0)).sum(axis=0)
        spliced_at = np.bincount(ends.ravel(), (spliced * better).ravel(), minlength=count.size)
        asked = spliced_at + np.where(added > 0.0, weight * count / (1.0 + count * error**2), 0.0)
        by_capture = by_others = 1.0
        for group in (added > 0.0, added == 0.0):
            of = np.flatnonzero(on & group)
            says_yes, says_no = (1.0 + heard((asked * word)[of], of) for word in (yes, no))
            held = heard((asked * np.where(added > 0.0, added, 1.0))[of], of)
            held *= says_yes / (says_yes + says_no)
            by_capture, by_others = by_capture + held, by_others + heard(asked[of], of) - held
        odds.append(by_capture / by_others)
        if odds[-1] <= 0.5:
            _assert_flat(reading)
            continue
        assert reading.weight == 1.0
        assert reading.added_share == pytest.approx(by_capture / (by_capture + by_others), rel=1e-9)
        raised = (unspliced + spliced_at) * added * shows
        by_gene = np.array([raised[gene_of == g].sum() for g in range(200)])
        second, first = np.sort(by_gene)[-2:]
        raised[gene_of == by_gene.argmax()] *= second / first
        alone = CE._median_efficiency(_evidence(lib, count, 0.0).posterior(theta)[0], *law)
        assert reading.saturation == pytest.approx(CE._weighted_median(alone, raised), rel=1e-9)
        assert reading.saturation > 1.0 and np.any(alone != efficiency(reading))
    assert odds[0] > 1.0 and 0.5 < min(odds[1:3]) < 1.0 and odds[3] < 0.1, odds


@pytest.mark.parametrize("loud", [1.0, 10.0, 1e4])
def test_one_loud_gene_does_not_show_capture(loud):
    """An uncaptured library whose loudest gene holds ``loud`` times the RNA of all the others. RNA on that gene's other
    strand is booked as gDNA, forty times the background, so its exons are read as captured. No other gene shows
    capture, so none is read, however loud the one is."""
    lib = library([([(True, 600), (False, 900), (True, 400)], [])] * 150)
    count = lib.draw(0.002, 3)
    at = np.flatnonzero(lib.exon & (lib.gene == 40))
    count[at] = 40.0 * 0.002 * lib.opportunity()[0][at]
    rna = lib.rna()
    rna[at] = loud * rna[lib.exon].sum() / at.size
    crossing = np.zeros(lib.n_regions - 1)  # as much again over the edges of the gene's exons
    crossing[at - 1] = crossing[at] = rna[at]
    reading = lib.read(count, rna=rna, rna_boundary=crossing)
    assert reading.weight < 0.01 and efficiency(reading).max() < 1.1


@pytest.mark.parametrize("loud", [1.0, 10.0, 1e4])
def test_one_loud_gene_does_not_hide_the_librarys_capture(loud):
    """A captured library whose loudest gene holds no probe and ``loud`` times the RNA of all the others: the captured
    exons read as they do without it."""
    pieces = [(True, 600), (False, 900), (True, 400)]
    lib = library([(pieces, probes) for probes in [tile(0, 600) + tile(1500, 400), []] * 75])
    count, rna = lib.draw(0.002, 3), lib.rna()
    without = lib.read(count, rna=rna)
    at = np.flatnonzero(lib.exon & (lib.gene == 1))  # a gene with no probe
    rna[at] = loud * rna[lib.exon].sum() / at.size
    reading = lib.read(count, rna=rna)
    assert without.weight == reading.weight == 1.0
    np.testing.assert_array_equal(efficiency(reading), efficiency(without))
    assert reading.saturation == pytest.approx(without.saturation, rel=0.05)


def test_one_loud_gene_does_not_set_the_saturated_level():
    """A captured library with a gene of a hundred copies that holds ten times the RNA of all the others: the saturated
    level is that of the captured genes, not that of the one."""
    pieces = [(True, 600), (False, 900), (True, 400)]
    lib = library([(pieces, probes) for probes in [tile(0, 600) + tile(1500, 400), []] * 75])
    count, rna = lib.draw(0.002, 3), lib.rna()
    without = lib.read(count, rna=rna).saturation
    at = np.flatnonzero(lib.exon & (lib.gene == 0))
    count[at] *= 100.0
    rna[at] = 10.0 * rna[lib.exon].sum() / at.size
    reading = lib.read(count, rna=rna)
    assert efficiency(reading)[at].min() > 20.0 * without
    assert reading.saturation == pytest.approx(without, rel=0.1)


def test_which_of_two_loud_genes_is_the_louder_does_not_move_the_saturated_level():
    """Two captured genes hold most of the RNA, one thirty times above the others' level and one ten times below it. The
    level lies between the two whichever holds the more, and stays where it is when the other overtakes."""
    pieces = [(True, 600), (False, 900), (True, 400)]
    lib = library([(pieces, probes) for probes in [tile(0, 600) + tile(1500, 400), []] * 75])
    count, rna = lib.draw(0.002, 3), lib.rna()
    high, low = (np.flatnonzero(lib.exon & (lib.gene == g)) for g in (0, 2))
    count[high] *= 30.0
    count[low] = np.round(count[low] / 10.0)
    others = rna[lib.exon].sum()
    level = []
    for tilt in (0.99, 1.01):
        rna[high], rna[low] = 2.0 * others * tilt / high.size, 2.0 * others / tilt / low.size
        reading = lib.read(count, rna=rna)
        level.append(reading.saturation)
        read = efficiency(reading)
        assert 2.0 * read[low].max() < reading.saturation < 0.5 * read[high].min()
    assert level[0] == pytest.approx(level[1], rel=0.05)


def _with_the_other_strands_rna(
    lib: Library,
    across: np.ndarray,
    rate: float,
    seed: int,
    copies: np.ndarray | None = None,
    louder: np.ndarray | float = 1.0,
) -> dict:
    """The reader's arguments for a stranded library whose objects hold ``across`` fragments of the other strand's RNA:
    the solve books what lies against the strand as gDNA (``booked``), and the rest as the object's own RNA. ``copies`` are
    the regions' own multiples of the gDNA, and ``louder`` those of their RNA."""
    rng = np.random.default_rng(seed)
    n, kappa = lib.n_regions, 0.99
    gdna = lib.draw(rate, seed, copies=copies)
    own = rng.poisson(np.concatenate([louder * lib.rna(), np.zeros(n - 1)])).astype(float)
    across = rng.poisson(across).astype(float)
    total = gdna + own + across
    up = rng.binomial(gdna.astype(int), 0.5) + rng.binomial(own.astype(int), kappa)
    up = up + rng.binomial(across.astype(int), 1.0 - kappa)
    # RNA of the gene's strand may lie in it whole or cross a cut inside it
    inside = lib.signature != 0
    free = np.concatenate([inside, inside[1:] & inside[:-1]])
    against = total - up
    solved, blur = booked(total, against, kappa, rate * lib.opportunity()[0])
    count, error = np.where(free, solved, gdna), np.where(free, blur, 0.0)
    return dict(
        count=count,
        rna=(total - count)[:n],
        rna_boundary=(total - count)[n:],
        obs_region=total[:n],
        obs_boundary=total[n:],
        error=error,
        strands=(up, against, free, np.zeros(free.size, bool), kappa, 0.0),
    )


def _told(lib: Library, args: dict, evidence: np.ndarray) -> CaptureReading:
    """The reading of these counts where the strands are taken to say ``evidence`` for the other strand's RNA."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(CE, "other_strand_evidence", lambda *_: evidence)
        return lib.read(**args)


def _blind(lib: Library, args: dict) -> CaptureReading:
    """The reading of these counts by a reader that knows of no RNA on the other strand."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(CE, "other_strand_share", lambda *_: 0.0)
        return lib.read(**args)


def _on_every_so_many_exons(lib: Library, step: int, fragments: float = 20.0):
    """RNA of the other strand on every ``step``-th exon and its edges, ``fragments`` on a whole one; and those exons."""
    n = lib.n_regions
    on = np.zeros(n, bool)
    on[np.flatnonzero(lib.exon)[::step]] = True
    return fragments * np.concatenate([on, 0.3 * (on[1:] | on[:-1])]), on


@pytest.mark.parametrize("rate", [2e-5, 4e-4, 4e-3, 2e-2])
def test_the_other_strands_rna_is_not_capture(rate):
    """An uncaptured library in which a ninth, a third or all of the exons hold RNA the annotation does not know, on the
    other strand. The solve books it as gDNA, at many times the background, and those exons' own RNA bears it out as
    capture would. Their strands show no gDNA there, so no capture is read. A reader that knows of no such RNA reads it on
    all of the exons that hold it, where all of them do."""
    lib = _bare()
    for step in (9, 3, 1):
        across, _ = _on_every_so_many_exons(lib, step)
        args = _with_the_other_strands_rna(lib, across, rate, 3)
        _assert_flat(lib.read(**args))
    assert np.sum(efficiency(_blind(lib, args)) > 2.0) > 1000


@pytest.mark.parametrize("held", [0.5, 1.0])
def test_a_captured_library_full_of_the_other_strands_rna_is_read(partial, held):
    """A captured library in which half of the unprobed exons hold RNA of the other strand, or all: more exons look
    captured for that RNA than for a probe. The probed ones still bear the capture out, by the odds that what they show is
    gDNA. The probed exons read near their truth, and the others lower than by a reader that knows of no such RNA."""
    lib, truth, _, _ = partial
    n = lib.n_regions
    bare = np.flatnonzero(lib.exon & (truth[:n] == 1.0))
    on = np.zeros(n, bool)
    on[bare[np.random.default_rng(1).random(bare.size) < held]] = True
    across = 20.0 * np.concatenate([on, 0.3 * (on[1:] | on[:-1])])
    args = _with_the_other_strands_rna(lib, across, 4e-4, 7)
    reading, blind = lib.read(**args), _blind(lib, args)
    assert reading.weight == blind.weight == 1.0
    probed = _objects(lib, lib.exon) & (truth > 100.0)
    assert np.median(np.abs(_doublings(reading, truth, probed))) < 0.8
    read, blindly = reading.efficiency_region[on], blind.efficiency_region[on]
    assert np.all(read <= 1.01 * blindly) and np.mean(np.log2(blindly / read)[blindly > 1.0]) > 0.2


@pytest.mark.parametrize("genes", [3, 10])
@pytest.mark.parametrize("rate", [1e-4, 4e-4, 4e-3])
def test_a_small_panel_is_read_by_the_strands_of_its_exons(genes, rate):
    """A few probed genes among a hundred, in a library that keeps its strands. Each probed exon holds thousands of RNA
    fragments and from 10 to 1,000 of gDNA, which its strands show or half hide. All of them read as captured, within two
    doublings and a half of the truth or closer, and no other exon does."""
    pieces = [(True, 300), (False, 900), (True, 200), (False, 900), (True, 400)]
    probed = tile(0, 300) + tile(1200, 200) + tile(2300, 400)
    lib = library([(pieces, probed)] * genes + [(pieces, [])] * 100)
    truth, exon = lib.truth()[: lib.n_regions], lib.exon
    for seed in range(2):
        args = _with_the_other_strands_rna(lib, np.zeros(2 * lib.n_regions - 1), rate, seed)
        reading = lib.read(**args)
        assert reading.weight == 1.0
        off = np.abs(np.log2(reading.efficiency_region / truth))[exon & (truth > 100.0)]
        assert off.max() < (2.5 if rate < 2e-4 else 1.3 if rate < 2e-3 else 0.5)
        np.testing.assert_array_equal(reading.efficiency_region[exon & (truth == 1.0)], 1.0)


def test_the_other_strands_rna_moves_no_probed_exons_reading(partial):
    """A captured library in which a ninth of the exons hold RNA of the other strand besides. The probed exons without it
    read as they do where no exon holds any, and to a tenth as by a reader that knows of no such RNA."""
    lib, truth, _, _ = partial
    n = lib.n_regions
    across, on = _on_every_so_many_exons(lib, 9)
    without = lib.read(**_with_the_other_strands_rna(lib, 0.0 * across, 0.004, 11))
    args = _with_the_other_strands_rna(lib, across, 0.004, 11)
    reading, blind = lib.read(**args), _blind(lib, args)
    assert without.weight == reading.weight == blind.weight == 1.0
    probed = _objects(lib, lib.exon & (truth[:n] > 100.0) & ~on)
    for other, apart in ((without, 0.7), (blind, np.log2(1.1))):
        moved = _doublings(reading, efficiency(other), probed)
        assert np.quantile(np.abs(moved), 0.9) < apart


def test_what_surrounds_an_object_is_taken_anew_by_the_strands(monkeypatch, partial):
    """The places are read twice: every object first as the solve books it, and then those whose strands tell gDNA from RNA
    by the gDNA that these leave a captured one, known as far as they leave it known."""
    lib, _, _, _ = partial
    made, said, native = [], [], CE.PlaceEvidence

    class Recorded:
        def __init__(self, places, k, mean, error, *rest):
            made.append((np.array(k), np.array(error)))
            self.native = native(places, k, mean, error, *rest)

        def own_evidence(self, *told):
            said.append(self.native.own_evidence(*told))
            return said[-1]

        def __getattr__(self, name):
            return getattr(self.native, name)

    monkeypatch.setattr(CE, "PlaceEvidence", Recorded)
    args = _with_the_other_strands_rna(lib, np.zeros(2 * lib.n_regions - 1), 0.004, 7)
    assert lib.read(**args).weight == 1.0
    (booked_count, its_error), (count, error) = made
    _, _, gdna, slip = said[0]
    on = np.concatenate([lib.exon, lib.exon[:-1] | lib.exon[1:]])
    on &= strand_columns(*args["strands"][:5])[2] >= 0.0
    assert on.sum() > 500 and np.sum(~on & (booked_count > 0.0)) > 500
    np.testing.assert_array_equal(count, np.where(on, gdna, booked_count))
    np.testing.assert_array_equal(error, np.where(on, slip, its_error))
    assert np.mean(np.abs(slip - its_error)[on] > 0.05) > 0.2


def test_a_loud_exons_misread_rna_is_not_taken_for_an_amplified_segment():
    """A twentieth of the genes hold RNA in tens of thousands of fragments, and beside it a few hundred of the other strand's
    on each exon, which the solve books as ten times the gDNA that lies there. The exons' own strands cannot tell it from
    gDNA. The quiet boundaries around them hold no more than anywhere else, and so they are read."""
    pieces = [(True, 200), (True, 200), (False, 900), (True, 200), (True, 200)]
    lib = library([(pieces, probes) for probes in [tile(0, 400) + tile(1300, 400), []] * 60])
    n, truth = lib.n_regions, lib.truth()[: lib.n_regions]
    loud = lib.exon & (lib.gene % 40 == 0)
    gdna = 4e-3 * (lib.opportunity()[0] * lib.truth())
    across = 5.0 * gdna * np.concatenate([loud, loud[1:] & loud[:-1]])
    args = _with_the_other_strands_rna(lib, across, 4e-3, 4, louder=np.where(loud, 50.0, 1.0))
    reading = lib.read(**args)
    assert loud.sum() == 12 and args["rna"][loud].min() > 1e4 and reading.weight == 1.0
    assert np.all(args["count"][:n][loud] > 5.0 * gdna[:n][loud])
    assert np.median(np.abs(np.log2(reading.efficiency_region / truth))[loud]) < 1.0


def test_exons_that_genes_of_both_strands_reach_do_not_speak_against_capture():
    """Where RNA of either strand may lie any split of it is as likely as another, so an exon's strands cannot show its gDNA,
    whatever it holds, and they say nothing. A third of the genes are probed. The library is read alike where these are
    annotated on one strand and where they are on both."""
    pieces = [(True, 600), (False, 900), (True, 600)]
    lib = library([(pieces, [] if g % 3 else tile(0, 600) + tile(1500, 600)) for g in range(150)])
    truth, exon = lib.truth()[: lib.n_regions], lib.exon
    args = _with_the_other_strands_rna(lib, np.zeros(2 * lib.n_regions - 1), 4e-3, 3)
    plus, minus, free, _, *of_the_library = args.pop("strands")
    gene = np.concatenate([lib.gene, np.maximum(lib.gene[1:], lib.gene[:-1])])
    for both in (np.zeros(free.size, bool), free & (gene % 3 == 0)):
        reading = lib.read(**args, strands=(plus, minus, free, both, *of_the_library))
        assert reading.weight == 1.0
        off = np.abs(np.log2(reading.efficiency_region / truth))[exon & (truth > 100.0)]
        assert np.median(off) < 0.5
        np.testing.assert_array_equal(reading.efficiency_region[exon & (truth == 1.0)], 1.0)


def test_a_library_without_the_other_strands_rna_reads_the_same_with_the_check(partial):
    """gDNA lies on both strands. Where no object holds RNA of the other strand the check moves the reading of the few
    objects alone whose two columns chance has drawn furthest apart."""
    lib, _, _, _ = partial
    args = _with_the_other_strands_rna(lib, np.zeros(2 * lib.n_regions - 1), 0.004, 5)
    checked, blind = lib.read(**args), _blind(lib, args)
    assert np.unique(other_strand_evidence(*args["strands"][:5])).size > 50
    assert checked.saturation == blind.saturation
    read = efficiency(blind) > 1.0
    moved = np.abs(_doublings(checked, efficiency(blind), read))
    assert np.mean(moved > 0.1) < 0.03


def test_an_exon_that_shows_no_gdna_is_not_asked(monkeypatch):
    """An exon on which no gDNA is booked has next to nothing to explain. Its strands hardly speak for the share, however
    surely they deny the other strand's RNA there."""
    lib = _bare()
    across, on = _on_every_so_many_exons(lib, 9)
    args = _with_the_other_strands_rna(lib, across, 0.004, 3)
    silent = np.zeros(across.size, bool)
    silent[np.flatnonzero(lib.exon & ~on)[::2]] = True
    for name in ("count", "error"):
        args[name] = np.where(silent, 0.0, args[name])
    evidence = other_strand_evidence(*args["strands"][:5])
    shares = []
    for said in (-6.0, 0.0, 6.0):
        told = np.where(silent, said, evidence)
        monkeypatch.setattr(CE, "other_strand_evidence", lambda *_: told)
        shares.append(_share_of(lib, args, monkeypatch))
    assert min(shares) > 0.8 and np.ptp(shares) < 0.02


def test_the_other_strands_rna_on_introns_says_nothing_of_the_exons(partial, monkeypatch):
    """A captured library whose introns hold RNA of the other strand, and its exons none. The question is how many of the
    exons that look captured hold it, so the introns are not asked, and the capture is borne out as without it."""
    lib, _, _, _ = partial
    n = lib.n_regions
    intron = (lib.signature != 0) & ~lib.exon
    across = 60.0 * np.concatenate([intron, np.zeros(n - 1, bool)])
    args = _with_the_other_strands_rna(lib, across, 4e-4, 5)
    assert _share_of(lib, args, monkeypatch) < 0.01 and lib.read(**args).weight == 1.0


def test_a_spliced_fragment_is_asked_at_the_better_seen_of_its_two_ends():
    """Half of the genes hold a probe on the exon before their intron and none on the one after it, and all of their RNA is
    spliced across. It is asked at the edge that shows the gDNA, and bears the capture out."""
    pieces = [(True, 600), (False, 900), (True, 600)]
    lib = library([(pieces, tile(0, 600)), (pieces, [])] * 60)
    spliced = np.where(np.arange(120) % 2, 1.0, 200.0)
    reading = lib.read(
        count := lib.draw(0.004, 5),
        strands=_that_keeps_its_strands(count, lib),
        rna=np.zeros(lib.n_regions),
        rna_junction=spliced,
    )
    assert reading.added_share > 0.95 and reading.weight == 1.0


def test_a_gene_is_the_exons_that_touch_or_a_junction_joins():
    """Genes of three exons with a probe on the first and the last, whose RNA is spliced to the bare one between them: it
    is seen before one junction and after the other. In one gene, for the junctions join its exons, they are one witness
    and no capture is read, exactly. Two genes bear each other out, but not where the last exon of one touches the first of
    the other: that is one gene."""
    gene = [(True, 600), (False, 900), (True, 600), (False, 900), (True, 600)]
    probes = tile(0, 600) + tile(3000, 600)
    after = [p + 3600 for p in probes]
    readings = []
    for captured in ([(gene, probes)] * 2, [(gene, probes)], [(gene + gene, probes + after)]):
        lib = library(captured + [(gene, [])] * 100)
        readings.append(lib.read(lib.draw(0.004, 5)))
    two, *one = readings
    assert two.weight == 1.0 and two.reason == ""
    for reading in one:
        assert reading.places.level > 100.0
        _assert_flat(reading)


@pytest.mark.parametrize("genes", [3, 10])
def test_a_panel_of_a_few_genes_is_read(genes):
    """A panel of a few genes among two hundred that holds three fifths of the library's RNA, near half of that in one
    gene, is read at its own level."""
    pieces = [(True, 600), (False, 900), (True, 400)]
    probed = tile(0, 600) + tile(1500, 400)
    lib = library([(pieces, probed if g % (200 // genes) == 0 else []) for g in range(200)])
    count, truth = lib.draw(0.002, 7), lib.truth()
    caught = lib.exon & (truth[: lib.n_regions] > 1.0)
    loudest = caught & (lib.gene == 0)
    rna = 3e5 * (0.4 * (lib.exon & ~caught) / (lib.exon & ~caught).sum())
    rna += 3e5 * (
        0.27 * loudest / loudest.sum() + 0.33 * (caught & ~loudest) / (caught & ~loudest).sum()
    )
    reading = lib.read(count, rna=rna)
    assert reading.weight == 1.0
    near = _doublings(reading, truth, _objects(lib, caught))
    assert np.abs(near).max() < 0.7


def test_the_rna_of_exons_shorter_than_a_fragment_bears_capture_out():
    """Genes of 60-base exons, each probed whole. No fragment lies inside an exon: the RNA is spliced or across an edge,
    and the gDNA that shows the capture crosses the same edges. Every RNA fragment lies where capture is seen."""
    genes = [
        (
            [(True, 60), (False, 900)] * 3 + [(True, 60)],
            [p for i in range(4) for p in tile(960 * i, 60)],
        )
    ]
    lib = library(genes * 60)
    count, n = lib.draw(3e-4, 1), lib.n_regions
    assert not count[:n][lib.exon].any()
    junctions = lib.junctions()
    reading = lib.read(
        count, rna=np.zeros(n), rna_boundary=np.zeros(n - 1),
        rna_junction=np.ones(junctions[0].size), junctions=junctions,
    )  # fmt: skip
    assert reading.added_share > 0.9 and reading.weight == 1.0


def test_the_introns_rna_says_nothing_of_the_librarys_weight(partial):
    """Capture answers for the exons' RNA alone: ten times as much on the introns leaves the library's share as it was."""
    lib, _, count, reading = partial
    nascent = 10.0 * lib.rna().sum() * lib.intron / lib.intron.sum()
    more = lib.read(count, rna=lib.rna() + nascent)
    assert 0.5 < reading.added_share == pytest.approx(more.added_share, rel=1e-3)


def _that_keeps_its_strands(count: np.ndarray, lib: Library) -> tuple:
    """The strands of a library that keeps them, whose gDNA lies on both alike."""
    inside = lib.signature != 0
    free = np.concatenate([inside, inside[1:] & inside[:-1]])
    up = np.ceil(count / 2.0)
    return up, count - up, free, np.zeros(free.size, bool), 0.99, 0.0


def test_the_numbers_are_fitted_to_the_booked_counts_where_the_strands_tell(partial):
    """In a library without strands a count under RNA is the solve's guess: known exactly and to a log error of 2, each
    fit's numbers make the counts far likelier at its own error than the other fit's do. In one that keeps its strands the
    counts are fitted as they are booked, whatever the error."""
    lib, _, count, sure = partial
    unsure = lib.read(count, error=2.0)
    for error, own, other in ((0.0, sure, unsure), (2.0, unsure, sure)):
        evidence = _evidence(lib, count, error)
        height = [evidence.loglik(_theta(reading))[0] for reading in (own, other)]
        assert height[0] > height[1] + 10.0
    strands = _that_keeps_its_strands(count, lib)
    kept = [lib.read(count, error=error, strands=strands) for error in (0.0, 2.0)]
    assert kept[0].places == kept[1].places == sure.places
    assert np.any(efficiency(kept[0]) != efficiency(kept[1]))


def test_calibrate_hands_the_reader_every_rna_fragment_of_the_library(monkeypatch):
    """A panel may lie on exons shorter than its fragments, and nearly all of their RNA is then spliced or across an edge.
    The weight asks where the exons' RNA lies, so every fragment of it is handed over, and once."""
    module = importlib.import_module("rigel.calibration.calibrate")
    handed, read = {}, module.fit_capture_reading

    def reader(*args, **given):
        handed.update(given)
        return read(*args, **given)

    monkeypatch.setattr(module, "fit_capture_reading", reader)
    args = _captured_payload(0.99, capture_on=True)
    crossed = np.zeros_like(args["payload"].boundary_spliced_count)
    crossed[20:, 0] = 3
    args["payload"] = dataclasses.replace(
        args["payload"],
        boundary_spliced_count=crossed,
        boundary_spliced_mass=crossed.sum(axis=1).astype(np.float64),
    )
    result = module.calibrate(**args)
    held = [handed[f"rna_{where}"].sum() for where in ("region", "boundary", "junction")]
    assert min(held) > 0.0 and sum(held) == pytest.approx(result.library_rna_fragments, rel=1e-12)


@pytest.mark.parametrize(
    "kappa, own_rates",
    [(0.99, False), (0.999, True), (0.01, False), (0.8, False), (0.2, False), (0.5, False)],
)
def test_calibrate_hands_the_reader_what_the_strands_say(monkeypatch, kappa, own_rates):
    """Every object's two columns and the strand its annotation admits, each on its own object, and the library's sense
    fraction with how far the junctions show it to scatter; nothing where the library keeps no strand, or where its strands
    tell less than half as well as they could."""
    module = importlib.import_module("rigel.calibration.calibrate")
    handed, read = {}, module.fit_capture_reading

    def reader(*args, **given):
        handed.update(given)
        return read(*args, **given)

    monkeypatch.setattr(module, "fit_capture_reading", reader)
    args = _captured_payload(kappa, capture_on=True)
    if own_rates:
        args = _with_own_strand_rates(args, 1e-3, 200.0, 0)
    result = module.calibrate(**args)
    payload, signature = args["payload"], np.asarray(args["region_arrays"].signature)
    region = np.asarray(payload.region_contained_count, float)
    boundary = np.asarray(payload.boundary_unspliced_count, float)
    gene = (signature & (BIT_EXON_POS | BIT_INTRON_POS)) != 0
    lo, hi = boundary_region_indices(args["region_arrays"].ref_id)
    plus, minus = np.concatenate([region, boundary]).T
    *handed_over, sense, scatter = handed["strands"]
    want = plus, minus, np.concatenate([gene, gene[lo] & gene[hi]]), np.zeros(plus.size)
    for x, y in zip(handed_over, want, strict=True):
        np.testing.assert_array_equal(x, y)
    if 0.15 < kappa < 0.85:
        assert (sense, scatter) == (0.5, 0.0)
        return
    assert sense == result.rna_sense_frac
    assert scatter == args["strand_model"].strand_scatter and (scatter > 0.001) == own_rates


def test_a_fragment_that_fits_several_places_bears_no_witness(monkeypatch):
    """A fragment of a gene with copies was laid on one of them by a draw. The copies would bear each other out, so the
    reader is handed the fragments that fit one place, on every kind of object."""
    module = importlib.import_module("rigel.calibration.calibrate")
    handed, read = [], module.fit_capture_reading

    def reader(*args, **given):
        handed.append(
            {where: given[f"rna_{where}"] for where in ("region", "boundary", "junction")}
        )
        return read(*args, **given)

    monkeypatch.setattr(module, "fit_capture_reading", reader)
    args = _captured_payload(0.99, capture_on=True)
    payload = args["payload"]
    crossed = np.zeros_like(payload.boundary_spliced_count)
    crossed[20:, 0] = 3
    payload = dataclasses.replace(
        payload, boundary_spliced_count=crossed, boundary_spliced_mass=crossed.sum(axis=1).astype(np.float64)
    )  # fmt: skip
    rng = np.random.default_rng(0)
    one_place = OnePlaceShares(
        region_contained_count=rng.random(payload.n_regions),
        boundary_unspliced_mass=rng.random(payload.n_boundaries),
        boundary_spliced_mass=rng.random(payload.n_boundaries),
        sj_mass=rng.random(payload.n_sj),
    )
    results = [
        module.calibrate(**args | {"payload": dataclasses.replace(payload, one_place=shares)})
        for shares in (None, one_place)
    ]
    whole, sure = handed[-2:] if len(handed) == 2 else (handed[len(handed) // 2 - 1], handed[-1])
    np.testing.assert_allclose(
        sure["region"], whole["region"] * one_place.region_contained_count, rtol=1e-12
    )
    np.testing.assert_allclose(sure["junction"], whole["junction"] * one_place.sj_mass, rtol=1e-12)
    spliced = crossed.sum(axis=1)
    np.testing.assert_allclose(
        sure["boundary"],
        (whole["boundary"] - spliced) * one_place.boundary_unspliced_mass
        + spliced * one_place.boundary_spliced_mass,
        rtol=1e-9,
    )
    # nothing else of the calibration asks how a fragment came to lie where it does
    np.testing.assert_array_equal(results[0].count_gdna_region, results[1].count_gdna_region)


def test_an_annotation_without_a_junction_is_asked_by_the_rna_the_solve_books():
    """Genes of one exon hold no RNA that is certain to be RNA, so what the solve books on them is asked instead. It bears
    out the capture of a library whose probed genes hold most of it, and where a few loud exons of an uncaptured one hold
    RNA booked as gDNA it speaks against them."""
    probed = library([([(True, 900)], tile(0, 900) if g % 2 else []) for g in range(200)])
    assert probed.junctions()[0].size == 0
    reading, truth = probed.read(probed.draw(0.002, 3)), probed.truth()
    captured = _objects(probed, probed.exon) & (truth > 1.0)
    assert reading.weight == 1.0
    assert np.abs(_doublings(reading, truth, captured)).max() < 0.7
    bare = library([([(True, 900)], [])] * 600)
    rna = bare.rna(
        np.exp(np.random.default_rng(3).normal(0.0, 1.5, bare.gene.max() + 2))[bare.gene]
    )
    count, loud = bare.draw(0.002, 3), np.argsort(rna)[-300:][::25]
    count[loud] += np.round(0.05 * rna[loud])
    reading = bare.read(count, rna=rna)
    assert reading.places.level > 20.0
    _assert_flat(reading)


@pytest.mark.parametrize("strays", [0, 1, 5])
def test_a_captured_library_of_gdna_alone_is_read_whatever_is_booked_as_rna(strays):
    """With no RNA to learn the strands from the solve books all that lies on some captured exons as RNA. Those then look
    uncaptured and hold most of what is booked so. Two hundred genes have a junction that would show RNA to be RNA, and none
    is spliced at any, or one stray fragment at each of a few that no probe holds. The gDNA is asked beside them, and there
    is a thousand times as much of it."""
    pieces = [(True, 400), (False, 900), (True, 400)]
    probes = tile(0, 400) + tile(1300, 400)
    lib = library([(pieces, probes if g % 2 else []) for g in range(200)])
    n, count, truth = lib.n_regions, lib.draw(0.002, 3), lib.truth()
    hidden = lib.exon & (truth[:n] > 1.0) & (lib.gene % 8 == 1)
    rna, spliced = np.where(hidden, count[:n], 0.0), np.zeros(lib.junctions()[0].size)
    assert hidden.sum() == 50 and rna.sum() > 1000.0
    count[:n][hidden], spliced[2 * np.arange(strays)] = 0.0, 1.0
    reading = lib.read(count, rna=rna, rna_junction=spliced)
    assert reading.weight == 1.0
    seen = np.flatnonzero(lib.exon & (truth[:n] > 1.0) & ~hidden)
    assert np.abs(_doublings(reading, truth, seen)).max() < 1.0


def test_the_background_on_unprobed_exons_does_not_speak_against_a_small_panel():
    """Two of 200 genes are probed, and the gDNA stands some twenty times above the background there. It is plentiful, and
    most of what lies on exons lies on the other genes'. There is little RNA beside it, and nearly half of that is the
    probed genes'. The background shows that the panel is small, and not that there is none."""
    pieces = [(True, 400), (False, 900), (True, 400)]
    weak = [(at, 0.15) for at in tile(0, 400) + tile(1300, 400)]
    lib = library([(pieces, weak if g % 80 == 40 else []) for g in range(200)])
    n, count, truth = lib.n_regions, lib.draw(0.3, 3), lib.truth()
    probed = lib.exon & (truth[:n] > 1.0)
    assert probed.sum() == 4 and count[:n][lib.exon & ~probed].sum() > 2.0 * count[:n][probed].sum()
    rna = np.where(probed, 90.0, 1.0) * lib.exon
    reading = lib.read(count, rna=rna)
    assert reading.weight == 1.0
    assert np.abs(_doublings(reading, truth, np.flatnonzero(probed))).max() < 0.5


def test_an_annotation_with_a_junction_in_one_gene_is_asked_so_too():
    """The same uncaptured library with an intron in one of its genes. No two genes could show RNA that is certain, so the
    solve's booking is asked. Where that lies in one gene too nothing is read."""
    genes = [([(True, 900)], [])] * 599 + [([(True, 900), (False, 900), (True, 900)], [])]
    lib = library(genes)
    each = np.exp(np.random.default_rng(3).normal(0.0, 1.5, lib.gene.max() + 2))[lib.gene]
    rna = lib.rna(each)
    count, loud = lib.draw(0.002, 3), np.argsort(rna)[-300:][::25]
    count[loud] += np.round(0.05 * rna[loud])
    assert lib.junctions()[0].size == 1 and lib.spliced(rna)[0] > 1.0
    for held in (rna, np.where(lib.gene == 599, rna, 0.0)):
        reading = lib.read(count, rna=held)
        assert reading.places.level > 20.0
        _assert_flat(reading)
    assert "one gene" in reading.reason


def test_rna_on_exons_the_solve_is_unsure_of_speaks_neither_way():
    """Half of the genes are probed, and the others hold as much spliced RNA. Where the solve knows the others to hold the
    background's gDNA their RNA speaks against capture, one for one. Where it books forty times as much on them, known to
    no better than a factor of twenty, their exons look captured and it cannot tell: their RNA speaks neither way, and what
    the probed exons show stands alone."""
    pieces = [(True, 600), (False, 900), (True, 600)]
    lib = library([(pieces, tile(0, 600) + tile(1500, 600)), (pieces, [])] * 50)
    count, S = lib.draw(0.004, 3), lib.opportunity()[0]
    bare = np.flatnonzero(
        _objects(lib, lib.exon, lib.exon[1:] | lib.exon[:-1]) & (lib.truth() == 1.0)
    )
    spliced = np.full(lib.junctions()[0].size, 1e5)
    stated, error = count.copy(), np.zeros(count.size)
    stated[bare], error[bare] = np.round(40.0 * 0.004 * S[bare]), 3.0
    known, unsure = (
        lib.read(k, rna_junction=spliced, error=e, strands=_that_keeps_its_strands(k, lib))
        for k, e in ((count, 0.0), (stated, error))
    )
    assert known.added_share == pytest.approx(0.5, abs=0.03)
    assert unsure.added_share > 0.9


def test_the_uncaptured_rate_is_the_one_it_is_handed(partial):
    """The background is the solve's own law. The reader does not fit a second one where it was given one."""
    lib, _truth, count, _reading = partial
    law = lib.background(count)
    twice = dataclasses.replace(law, log_rate=law.log_rate + math.log(2.0))
    assert lib.read(count, background=twice).background_rate == math.exp(twice.log_rate)


def test_little_gdna_does_not_temper_a_captured_librarys_reading(partial):
    """At a gDNA fragment every hundred thousand bases the captured exons still hold a few fragments each. That is
    enough to see what capture added to their RNA, so the reading is published whole."""
    lib = partial[0]
    for seed in range(4):
        count = lib.draw(1e-5, seed)
        assert count.sum() < 1000.0
        assert lib.read(count).weight > 0.99


def test_rna_off_the_captured_exons_speaks_against_the_readings():
    """Half of the genes are probed from end to end. The more of the RNA lies on the others, the less it bears the capture
    out. Down to odds of one half every reading stands as it is, and below them none is above 1. The gDNA's own picture does
    not move."""
    pieces = [(True, 600), (False, 900), (True, 600)]
    lib = library([(pieces, tile(0, 600) + tile(1500, 600)), (pieces, [])] * 50)
    count, rna, captured = lib.draw(0.004, 3), lib.rna(50.0), lib.truth()[: lib.n_regions] > 1.0
    level = rna[lib.exon & captured].mean() / rna[lib.exon & ~captured].mean()
    strands = _that_keeps_its_strands(count, lib)
    read = [
        lib.read(count, strands=strands, rna=np.where(captured, rna, times * level * rna))
        for times in (1.0 / level, 0.5, 1.5, 3.0)
    ]
    whole, still, less, none = read
    assert whole.added_share > 0.95 > still.added_share > 0.5 > less.added_share > 1.0 / 3.0
    assert np.sum(efficiency(whole) > 1.5) > 200
    for reading in (still, less):
        assert reading.weight == whole.weight == 1.0
        np.testing.assert_array_equal(efficiency(whole), efficiency(reading))
    _assert_flat(none)
    for reading in (still, less, none):
        assert reading.places == whole.places
        assert reading.background_rate == whole.background_rate


# --- the parts of the reading ------------------------------------------------------------------------------------


def test_the_reading_is_the_posteriors_median():
    """Half of the posterior, an atom at 1 and two Gammas, lies on each side of a reading above 1, and a reading of 1
    has half of it at or below 1."""
    rng = np.random.default_rng(0)
    chance = rng.dirichlet([0.6, 0.6, 0.6], 5000).T[:2]
    shape = 10.0 ** rng.uniform(-1, 6, (2, 5000))
    rate = shape / 10.0 ** rng.uniform(-1, 3, (2, 5000))
    chance[1, :500] = 0.0  # a way that is ruled out
    c = CE._median_efficiency(chance, shape, rate)
    below = 1.0 - chance.sum(axis=0) + (chance * gammainc(shape, rate * c)).sum(axis=0)
    up = c > 1.0
    assert 1500 < up.sum() < 3500 and c.min() == 1.0
    np.testing.assert_allclose(below[up], 0.5, atol=1e-6)
    assert np.all(below[~up] >= 0.5 - 1e-12)
    np.testing.assert_array_equal(CE._median_efficiency(chance, shape, rate, 7), c)


def test_weighted_median_has_50pct_breakdown_and_stays_finite():
    """The saturated level is the captured-RNA-weighted median of the exons' readings: finite at 1e305, unmoved by any
    minority of the weight, and ``None`` for none."""
    assert CE._weighted_median(np.array([1.0e305, 1.0]), np.array([1.0e5, 0.0])) == 1.0e305
    vals = np.r_[1.0e305, np.full(20_000, 500.0)]
    wts = np.r_[10_000.0, np.ones(20_000)]
    assert CE._weighted_median(vals, wts) == 500.0
    assert CE._weighted_median(np.array([1.0e305, 500.0]), np.array([0.49, 0.51])) == 500.0
    assert CE._weighted_median(np.array([1.0e305, 500.0]), np.array([0.51, 0.49])) == 1.0e305
    assert CE._weighted_median(np.array([10.0, 20.0]), np.zeros(2)) is None


# --- effective_counts: the supported (count, opportunity) pairs ---------------------------------------------


def test_effective_counts_filters_invalid_and_keeps_raw_supported_pairs():
    """``effective_counts`` uses ``error`` only to decide validity: empty anchors with ``obs == 0`` keep their
    exposure even with ``error = inf``, valid positive observations keep their raw ``(k, S)`` at any finite
    non-negative ``error``, and non-finite or negative entries map to ``(0, 0)`` without warnings."""
    k = np.array([0.0, 10.0, 500.0, 20.0, np.nan, -3.0])
    S = np.array([1000.0, 1000.0, 1000.0, 1000.0, 1000.0, 1000.0])
    obs = np.array([0.0, 100.0, 1000.0, 50.0, 10.0, 10.0])
    vg = np.array([np.inf, 2.0, 55.0, np.inf, 0.0, 0.0])

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        kr, Sr = effective_counts(k, S, obs, vg)

    assert kr[0] == 0.0 and Sr[0] == 1000.0
    assert kr[1] == 10.0 and Sr[1] == 1000.0
    assert kr[2] == 500.0 and Sr[2] == 1000.0
    assert kr[3] == 0.0 and Sr[3] == 0.0
    assert kr[4] == 0.0 and Sr[4] == 0.0 and kr[5] == 0.0 and Sr[5] == 0.0


def test_invalid_sources_and_subfloor_exposures_are_unresolved():
    """Invalid variance, invalid/inconsistent obs, and sub-floor exposures map cleanly to ``(0, 0)`` under
    ``np.errstate(all='raise')``, while finite supported exposures above ``opportunity_floor`` are preserved."""
    opp = CONSTANTS.calibration.opportunity_floor
    k = np.ones(10)
    S = np.full_like(k, 1000.0)
    S[-2] = 0.5 * opp
    S[-1] = 2.0 * opp
    obs = np.array([1, 1, 1, 1, np.nan, np.inf, -1, 0, 1, 1], dtype=np.float64)
    v = np.array([np.inf, -np.inf, np.nan, -1, 0, 0, 0, 0, 0, 100], dtype=np.float64)

    with np.errstate(all="raise"):
        kr, Sr = effective_counts(k, S, obs, v)
    np.testing.assert_array_equal(kr[:-1], 0.0)
    np.testing.assert_array_equal(Sr[:-1], 0.0)
    assert kr[-1] == 1.0 and Sr[-1] == 2.0 * opp


def test_a_count_above_its_observation_is_unresolved():
    """Calibration books a share of what it observed, so a gDNA count above the unspliced fragments it was split from
    is inconsistent: the pair is unresolved, and the pair beside it is untouched."""
    k, S = np.array([2.0, 1.0, 1.0]), np.full(3, 1000.0)
    obs, v = np.array([1.0, 1.0, 5.0]), np.zeros(3)
    kk, SS = effective_counts(k, S, obs, v)
    np.testing.assert_array_equal(kk, [0.0, 1.0, 1.0])
    np.testing.assert_array_equal(SS, [0.0, 1000.0, 1000.0])


# --- validation, the step budget and the threads -----------------------------------------------------------------


_AXES = (
    "count_region", "eff_region", "obs_region", "error_region", "rna_region", "ref_id", "start", "end",
    "eff_boundary", "obs_boundary", "error_boundary", "boundary_conserved_share",
)  # fmt: skip


@pytest.mark.parametrize("axis", _AXES)
def test_a_misaligned_axis_is_refused(axis):
    """Every axis must be as long as the signature (the regions') or as the boundaries' count."""
    lib = partly_probed(6, n_genes=2)
    count = lib.draw(0.004, 1)
    S, weight = lib.opportunity()
    n = lib.n_regions
    whole = dict(
        count_region=count[:n], eff_region=S[:n], obs_region=count[:n], error_region=np.zeros(n),
        rna_region=np.zeros(n), ref_id=np.zeros(n, np.int32), start=lib.start, end=lib.end,
        eff_boundary=S[n:], obs_boundary=count[n:], error_boundary=np.zeros(n - 1),
        boundary_conserved_share=S[n:],
    )  # fmt: skip
    with pytest.raises(ValueError, match=rf"fit_capture_reading: {axis} has shape"):
        lib.read(count, **{axis: whole[axis][:-1]})


def test_a_boundary_axis_that_disagrees_with_the_reference_layout_is_refused():
    """The boundaries are the reference layout's: one between each two consecutive regions of a reference."""
    lib = partly_probed(6, n_genes=2)
    count = lib.draw(0.004, 1)
    n = lib.n_regions
    with pytest.raises(ValueError, match=f"{n - 1} boundaries on a reference layout with {n - 2}"):
        lib.read(count, ref_id=np.r_[0, np.ones(n - 1, np.int32)])


def test_a_rejected_observation_moves_no_published_number(partial):
    """An object whose uncertainty is not finite is rejected: it teaches nothing and reads 1. A rejected intron holding
    ten million fragments, booked empty or half gDNA, and a rejected exon holding a thousand or a billion fragments of
    RNA leave every published number where it was."""
    lib, truth, count, _ = partial
    n = lib.n_regions
    intron = np.flatnonzero(lib.intron & (lib.length > 500))[0]
    exon = np.flatnonzero(lib.exon & (truth[:n] == 1.0) & (lib.length > 200))[0]
    error = np.zeros(count.size)
    error[[intron, exon]] = np.inf

    def read(intron_booked: float, exon_rna: float) -> CaptureReading:
        k, rna = count.copy(), lib.rna()
        k[intron], rna[intron] = intron_booked, 1.0e7 - intron_booked
        k[exon], rna[exon] = 1.0, exon_rna
        spliced = lib.spliced(lib.rna())
        return lib.read(
            k, rna=rna, error=error, background=lib.background(count), rna_junction=spliced
        )

    base = read(0.0, 1.0e3)
    assert base.weight > 0.5 and base.efficiency_region[[intron, exon]].tolist() == [1.0, 1.0]
    for other in (read(5.0e6, 1.0e3), read(0.0, 1.0e9), read(5.0e6, 1.0e9)):
        np.testing.assert_array_equal(efficiency(other), efficiency(base))
        assert (other.weight, other.saturation, other.places) == (
            base.weight,
            base.saturation,
            base.places,
        )


def test_a_long_bait_and_a_short_one_read_the_same(monkeypatch):
    """Where every second long exon is tiled, a bait of one base and one as long as the longest fragment describe the same
    efficiencies, the long one at nearly twice the level. Each held in the fit, they read every object alike."""
    genes = []
    for g in range(80):
        pieces, starts = [], []
        for i in range(5):
            starts += tile(i * (1500 + 80), 1500) if (g + i) % 2 == 0 else []
            pieces += [(True, 1500), (False, 80)]
        genes.append((pieces[:-1], starts))
    lib = library(genes)
    count = lib.draw(2e-4, 1)
    minimize = CE.minimize

    def read(bait: float) -> CaptureReading:
        def climb(loss, start, *, bounds, **kwargs):
            return minimize(loss, [*start[:5], bait], bounds=[*bounds[:5], (bait, bait)], **kwargs)

        monkeypatch.setattr(CE, "minimize", climb)
        return lib.read(count)

    short, long = read(1.0 / LENGTHS.max()), read(1.0)
    assert (short.places.bait, long.places.bait) == pytest.approx((1.0, LENGTHS.max()))
    assert long.places.level > 1.5 * short.places.level
    apart = np.abs(np.log2(efficiency(long) / efficiency(short)))
    assert np.average(apart, weights=lib.opportunity()[0] * lib.truth()) < 0.06


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_a_bait_of_one_base_is_left_where_a_longer_one_explains_more(seed):
    """Genes of exons shorter than most fragments, probed whole or not at all. A fragment inside a 150-base exon holds 120
    bases of target, and one that crosses its end holds fewer and is captured less. A bait of one base takes them for
    captured alike, and reads the exon at two thirds of its level. The fit starts at one base, and leaves it."""
    exons = [(True, 150), (False, 900)]
    probes = [p for at in (0, 1050, 2100) for p in tile(at, 150)]
    lib = library([((exons * 3)[:-1], probes if g % 2 else []) for g in range(80)])
    truth = lib.truth()
    reading = lib.read(lib.draw(3e-3, seed))
    probed = _objects(lib, lib.exon) & (truth > 1.0)
    assert reading.places.bait > 100.0
    wrong = np.abs(_doublings(reading, truth, probed))
    assert np.average(wrong, weights=truth[probed]) < 0.3


@pytest.mark.parametrize("rate, seeds", [(2e-3, (5, 6, 7, 9, 10)), (3e-4, (7,))])
def test_the_climbs_find_the_length_of_the_bait(rate, seeds):
    """Nine genes in ten hold exons of 200 bases, each with one probe of 120 at its middle. The likelihood has lower
    peaks at longer baits: a first climb free to move the bait lands on one in every other draw of the deep library, and
    climbs that all move it after the first can stay on one in the thin. Held and let go in turn, the fit ends at the
    probe's own length, but for one draw in fifty."""
    exons = [(True, 200), (False, 900)]
    probes = [p for at in (0, 1100, 2200) for p in tile(at, 200)]
    lib = library([((exons * 3)[:-1], probes if g % 10 else []) for g in range(80)])
    baits = np.array([lib.read(lib.draw(rate, seed)).places.bait for seed in seeds])
    assert np.sum(np.abs(baits - PROBE) > 1.0) <= len(seeds) // 5, baits


@pytest.mark.parametrize("seed", [4, 8, 19, 31])
def test_the_fit_ends_at_the_highest_peak(seed, monkeypatch):
    """A library with no capture, two of whose exons were amplified. A few places captured much and all of them captured a
    little make the same excess, and each is a peak of the likelihood. A climb from the level half of the excess lies above
    ends two units of log-likelihood or more below the other in one draw in four, these among them. No start of a grid
    climbs higher than the fit ends."""
    climb, fit_places, climbed, fits = CE._climb, CE._fit_places, [], []

    def one_climb(loss, x, bounds):
        climbed.append((loss, bounds))
        return climb(loss, x, bounds)

    def whole_fit(*args):
        fits.append(fit_places(*args))
        return fits[-1]

    monkeypatch.setattr(CE, "_climb", one_climb)
    monkeypatch.setattr(CE, "_fit_places", whole_fit)
    lib = _bare()
    rng, copies = np.random.default_rng(seed), np.ones(lib.n_regions)
    copies[rng.choice(np.flatnonzero(lib.exon), 2, replace=False)] = 6.0
    lib.read(lib.draw(5e-3, seed, copies))
    (loss, bounds), n = climbed[0], 1.0 / climbed[0][1][3][0] - 1.0
    ends = [
        climb(loss, np.array([np.log(level), 1.0, 0.5, 0.5, np.log(share), bounds[-1][0]]), bounds)
        for level in (0.1, 1.0, 10.0)
        for share in (0.01, 0.5)
    ]
    assert n * (fits[0].fun - min(end.fun for end in ends)) < 1.0


def test_a_climb_that_stops_early_is_taken_up_again(partial, monkeypatch):
    """A climb may stop far from the top. Stopped after three steps each, the climbs go on from one another until one
    gains nothing, and what the first left is made good. Two of them leave a fifth of it."""
    lib = partial[0]
    count = lib.draw(0.004, 13)
    minimize, fit_places, stops, ends = CE.minimize, CE._fit_places, [], []

    def climb(*args, options, **kwargs):
        few = options | dict(maxiter=min(3, options["maxiter"]))
        fit = minimize(*args, options=few, **kwargs)
        stops.append((fit.fun, fit.nit))
        return fit

    def whole_fit(*args):
        ends.append(fit_places(*args))
        return ends[-1]

    monkeypatch.setattr(CE, "_fit_places", whole_fit)
    lib.read(count)
    monkeypatch.setattr(CE, "minimize", climb)
    lib.read(count)
    unhindered, hindered = ends
    assert hindered.nit == sum(steps for _, steps in stops) > 6
    left = stops[0][0] - unhindered.fun
    assert left > 0.1
    assert hindered.fun - unhindered.fun < 0.02 * left


def test_a_climb_that_states_a_gain_it_did_not_make_ends_the_fit(partial, monkeypatch):
    """Beside a whole base the slope jumps, and the search along a line can fail there. The routine then gives back the
    point it started from with the value of the last one it tried. Held and let go in turn, two such climbs stated the
    same gain for ever, and took no step that the limit could count. The fit goes by the value at the point itself."""
    lib, _, count, _ = partial
    minimize, fit_places, climbs, fits = CE.minimize, CE._fit_places, [], []

    def climb(loss, x, *args, bounds, **kwargs):
        fit = minimize(loss, x, *args, bounds=bounds, **kwargs)
        if bounds[-1][0] < bounds[-1][1]:
            fit.x, fit.fun, fit.nit = x, loss(x)[0] - 0.01, 0
        climbs.append(loss)
        assert len(climbs) < 200, "the climbs do not end"
        return fit

    def whole_fit(*args):
        fits.append(fit_places(*args))
        return fits[-1]

    monkeypatch.setattr(CE, "minimize", climb)
    monkeypatch.setattr(CE, "_fit_places", whole_fit)
    lib.read(count)
    assert fits[0].fun == climbs[0](fits[0].x)[0]


def test_the_other_numbers_are_at_their_best_beside_the_bait_the_fit_ends_at(monkeypatch):
    """A hundred genes of exons of 40 to 200 bases, seven in ten of them probed. The likeliest bait is as long as the
    shortest exon, where the slope jumps, and a climb of all six numbers that reaches it stops there. The climbs then hold
    the bait and go on in the others: held once more at the end, they gain nothing."""
    climb, fits, losses = CE._fit_places, [], []

    def whole_fit(*args):
        fits.append(climb(*args))
        return fits[-1]

    def one_climb(loss, x, bounds, real=CE._climb):
        losses.append((loss, bounds))
        return real(loss, x, bounds)

    monkeypatch.setattr(CE, "_fit_places", whole_fit)
    monkeypatch.setattr(CE, "_climb", one_climb)
    rng, genes = np.random.default_rng(2), []
    for _ in range(100):
        pieces, probes, at = [], [], 0
        for bases, gap in zip(rng.choice([40, 80, 120, 200], 4), rng.choice([100, 300, 900], 4)):
            if rng.random() < 0.7:
                probes += tile(at, bases)
            pieces += [(True, bases), (False, gap)]
            at += bases + gap
        genes.append((pieces[:-1], probes))
    lib = library(genes)
    lib.read(lib.draw(0.004, 2))
    (loss, bounds), x = losses[0], fits[0].x
    held = minimize(loss, x, jac=True, method="L-BFGS-B", bounds=[*bounds[:-1], (x[-1], x[-1])])
    assert x[-1] * LENGTHS.max() == pytest.approx(40.0, abs=1e-6)
    assert (fits[0].fun - held.fun) / bounds[3][0] < 0.01


def test_one_exon_that_contradicts_its_surroundings_does_not_stop_the_climb(caplog):
    """In genes probed whole or not at all every object is captured as what surrounds it is, and the climb's first steps
    make a rule of it. One exon with more gDNA than its probes explain is then all but impossible, and the slope there is
    a cliff. Kept one object short of the rule, the climb sees the exception and goes on to the top."""
    exons = [(True, 300), (False, 900)]
    probes = [p for at in (0, 1200, 2400) for p in tile(at, 300)]
    lib = library([((exons * 3)[:-1], probes if g % 2 else []) for g in range(40)])
    truth = lib.truth()
    count = lib.draw(5e-3, seed=2)
    odd = np.flatnonzero(lib.exon & (truth[: lib.n_regions] > 2.0))[10]
    count[odd] += 300.0
    with caplog.at_level(logging.WARNING, logger="rigel.calibration.capture_efficiency"):
        reading = lib.read(count)
    assert not caplog.records
    weight = lib.opportunity()[1]
    one = 1.0 / (weight.sum() + 1.0)
    assert one < 1.0 - reading.places.agreement < 0.01
    gdna = lib.opportunity()[0] * truth
    gdna[odd] = 0.0
    wrong = np.abs(np.log2(efficiency(reading) / truth))
    assert np.average(wrong, weights=gdna) < 0.1


def test_a_likelihood_that_is_no_number_ends_the_fit(partial, monkeypatch):
    """Every comparison with it is false, and a climb from it takes no step: neither may leave the fit climbing for
    ever."""
    lib, _, count, _ = partial
    minimize, climbs = CE.minimize, []

    class Broken:
        """A likelihood that turns into no number once a climb has begun."""

        def __init__(self, *args):
            self._evidence = PlaceEvidence(*args)

        def loglik(self, theta, booked):
            value, gradient = self._evidence.loglik(theta, booked)
            return (math.nan, np.zeros(gradient.size)) if climbs else (value, gradient)

        def __getattr__(self, name):
            return getattr(self._evidence, name)

    def climb(*args, **kwargs):
        climbs.append(None)
        assert len(climbs) < 20, "the fit goes on climbing"
        climbs[-1] = minimize(*args, **kwargs)
        return climbs[-1]

    monkeypatch.setattr(CE, "PlaceEvidence", Broken)
    monkeypatch.setattr(CE, "minimize", climb)
    lib.read(count)
    assert all(math.isnan(fit.fun) for fit in climbs)


def test_a_level_that_piles_up_at_zero_reads_one_and_ends(monkeypatch):
    """Where the uncaptured level itself varies widely, a captured level's Gamma can have a shape of a thousandth and its
    median lies near 1e-320, where no two numbers are a billionth apart. No object holds less than its uncaptured gDNA, so
    it reads 1, and the search for the median ends."""
    calls = []

    def counted(*args):
        calls.append(None)
        assert len(calls) < 200, "the search does not end"
        return gammainc(*args)

    monkeypatch.setattr(CE, "gammainc", counted)
    chance = np.array([[0.99993, 0.6, 0.5], [3e-5, 0.3, 0.4]])
    shape = np.array([[9.3474e-4, 40.0, 0.1], [9.3406e-4, 1.0, 1.0]])
    rate = np.array([[6.4726e-4, 0.5, 1.0], [6.4718e-4, 0.01, 1.0]])
    low, high, none = CE._median_efficiency(chance, shape, rate)
    assert low == 1.0 and none == 1.0
    below = (chance[:, 1] * gammainc(shape[:, 1], rate[:, 1] * high)).sum()
    assert high > 40.0 and below == pytest.approx(chance[:, 1].sum() - 0.5, rel=1e-6)
    # the two captured levels alone, neither of which is half of what is known: the first library that never ended
    assert CE._median_efficiency(chance[:, :1] * [[0.55], [0.4]], shape[:, :1], rate[:, :1]) == 1.0


def test_the_step_budget_is_logged(partial, monkeypatch, caplog):
    """The fit stops at its step budget when its tolerance is not yet met, and says so in the log. At the shipped budget
    the same library converges silently."""
    lib, _, count, _ = partial
    logger = "rigel.calibration.capture_efficiency"
    with caplog.at_level(logging.WARNING, logger=logger):
        assert lib.read(count).places.n_steps > 4 and not caplog.records
    monkeypatch.setattr(CE, "CONSTANTS", replaced(CONSTANTS, "landscape.capture_fit_max_steps", 2))
    with caplog.at_level(logging.WARNING, logger=logger):
        assert lib.read(count).places.n_steps == 2
    assert "the fit of the captured places stopped short" in caplog.text


def test_no_answer_depends_on_the_threads():
    """A layout of several thousand regions, so that more than one thread has work."""
    lib = partly_probed(3, n_genes=260)
    count = lib.draw(0.002, 5)
    assert lib.n_regions > 3000
    one, four = (lib.read(count, n_threads=n) for n in (1, 4))
    np.testing.assert_array_equal(efficiency(one), efficiency(four))
    assert one.places == four.places


def test_deep_counts_near_ten_million_stay_accurate():
    """Captured exons holding close to ten million gDNA fragments: finite, warning-free and near their truth."""
    pieces = [(True, 3000), (False, 2000), (True, 900)]
    lib = library([(pieces, probes) for probes in [tile(0, 3000) + tile(5000, 900), []] * 30])
    truth, (S, _) = lib.truth(), lib.opportunity()
    count = np.random.default_rng(1).poisson(10.0 * S * truth).astype(np.float64)
    assert count.max() > 8.0e6
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        reading = lib.read(count)
    assert reading.weight == 1.0
    exon = _objects(lib, lib.exon)
    assert np.abs(_doublings(reading, truth, exon & (truth > 1.0))).max() < 0.05
    np.testing.assert_array_equal(efficiency(reading)[exon & (truth == 1.0)], 1.0)


# --- calibrate wiring: no landscape, an intergenic-free reference, and the diagnostics -----------------------


def test_calibrate_publishes_exactly_one_and_no_bulk_without_a_landscape(caplog):
    """A solve with ``calib_refit_iters=0`` fits no landscape, so the result publishes ``gdna_bulk_density=None``,
    flat capture fields (weight=0, saturation=1, efficiencies=1), a logged reason, no reading in the diagnostics, and
    conserved boundary lengths."""
    from _synthetic import make_strand_models, make_synthetic_payload, make_synthetic_sj

    from rigel.calibration import calibrate
    from rigel.calibration.diagnostics import CalibrationDiagnostics
    from rigel.calibration.effective_length import conserved_cut_shares
    from rigel.config import CalibrationConfig

    payload, ra = make_synthetic_payload()
    pmf = np.zeros(251)
    pmf[150:251] = 1.0 / 101.0
    diag = CalibrationDiagnostics()
    with caplog.at_level(logging.INFO, logger="rigel.calibration.calibrate"):
        res = calibrate(
            payload=payload,
            region_arrays=ra,
            strand_model=make_strand_models(0.95, 40),
            gdna_fl_pmf=pmf,
            rna_fl_pmf=spike_pmf(),
            config=CalibrationConfig(calib_refit_iters=0),
            sj=make_synthetic_sj(),
            boundary_flags=np.zeros(int(payload.n_boundaries), np.uint16),
            diagnostics=diag,
        )
    assert res.gdna_bulk_density is None
    assert res.gdna_capture_weight == 0.0
    assert res.gdna_capture_saturation == 1.0
    np.testing.assert_array_equal(res.gdna_capture_efficiency_region, 1.0)
    np.testing.assert_array_equal(res.gdna_capture_efficiency_boundary, 1.0)
    assert diag.capture_reading is None
    assert "no gDNA landscape fitted" in caplog.text

    lo, hi = boundary_region_indices(np.asarray(ra.ref_id))
    length = np.asarray(ra.end, dtype=np.float64) - np.asarray(ra.start, dtype=np.float64)
    left, right = conserved_cut_shares(
        pmf, length[lo], length[hi], UNBOUNDED_REACH, UNBOUNDED_REACH
    )
    assert lo.size > 0
    np.testing.assert_array_equal(res.gdna_boundary_conserved_len, left + right)
    assert np.all(res.gdna_boundary_conserved_len < res.gdna_boundary_eff_len - 1.0)


def test_calibrate_publishes_the_capture_reading_on_an_intergenic_free_reference(caplog):
    """A reference with zero intergenic regions publishes ``gdna_bulk_density=None`` while still reading capture, and
    the result's capture fields are the reading ``CalibrationDiagnostics.capture_reading`` holds."""
    import pandas as pd
    from _synthetic import make_strand_models

    from rigel.calibration import calibrate
    from rigel.calibration.diagnostics import CalibrationDiagnostics
    from rigel.calibration.region_arrays import RegionArrays
    from rigel.calibration.splice_graph import SpliceJunctionGeometry
    from rigel.config import CalibrationConfig
    from rigel.scan_payload import (
        N_FRAGMENT_POOLS,
        AccumulatorPayload,
        DeferredFragments,
        GapCensus,
        ScanQC,
    )

    n_reg = 40
    n_bnd = n_reg - 1
    reg_len = 2000
    sigs = np.array(
        [BIT_INTRON_POS if i % 2 == 0 else BIT_EXON_POS for i in range(n_reg)], dtype=np.uint8
    )
    g_cnt = np.where(sigs == BIT_EXON_POS, 200.0, 6.0)
    rna_cnt = np.where(sigs == BIT_EXON_POS, 400.0, 0.0)
    c_pos = np.round(0.5 * g_cnt + 0.99 * rna_cnt).astype(np.uint32)
    c_neg = np.round(0.5 * g_cnt + 0.01 * rna_cnt).astype(np.uint32)
    contained = np.column_stack([c_pos, c_neg])

    bounds = np.arange(0, (n_reg + 1) * reg_len, reg_len, dtype=np.int64)
    payload = AccumulatorPayload(
        region_bounds=bounds,
        ref_region_bound_offsets=np.array([0, n_reg + 1], dtype=np.int64),
        ref_region_offsets=np.array([0, n_reg], dtype=np.int64),
        ref_boundary_offsets=np.array([0, n_bnd], dtype=np.int64),
        ref_sj_offsets=np.array([0, 0], dtype=np.int64),
        region_contained_count=contained,
        region_start_count=contained.copy(),
        boundary_unspliced_count=np.zeros((n_bnd, 2), dtype=np.uint32),
        boundary_unspliced_inv_length_sum=np.zeros(n_bnd, dtype=np.float64),
        boundary_unspliced_mass=np.zeros(n_bnd, dtype=np.float64),
        boundary_spliced_count=np.zeros((n_bnd, 2), dtype=np.uint32),
        boundary_spliced_mass=np.zeros(n_bnd, dtype=np.float64),
        sj_count=np.zeros((0, 2), dtype=np.uint32),
        sj_inv_length_sum=np.zeros(0, dtype=np.float64),
        sj_mass=np.zeros((0, 2), dtype=np.float64),
        pool_lengths=np.zeros((N_FRAGMENT_POOLS, 201), dtype=np.int64),
        deposited_lengths=np.zeros(201, dtype=np.uint32),
        deferred=DeferredFragments.empty(),
        gap_resolution=GapCensus.zeros(),
        qc=ScanQC(
            deposited=int(contained.sum()),
            dropped_too_long=0,
            dropped_empty=0,
            dropped_strand_undefined=0,
            deferred_undetermined_gap=0,
            deferred_multiple_placements=0,
        ),
        max_length=200,
        n_refs=1,
        mismatches=0,
        aligned_bases=0,
    )
    region_df = pd.DataFrame(
        {
            "region_id": np.arange(n_reg, dtype=np.int64),
            "ref_name": pd.array(["chr1"] * n_reg, dtype="string"),
            "start": bounds[:-1],
            "end": bounds[1:],
            "length": np.full(n_reg, reg_len, dtype=np.int64),
            "signature": sigs,
        }
    )
    ra = RegionArrays.from_frame(region_df, {"chr1": 0})
    empty_sj = SpliceJunctionGeometry(
        src_region=np.zeros(0, dtype=np.int64),
        dst_region=np.zeros(0, dtype=np.int64),
        strand=np.zeros(0, dtype=np.int8),
        reach_lo=np.zeros(0, dtype=np.float64),
        reach_hi=np.zeros(0, dtype=np.float64),
    )
    pmf = np.zeros(251)
    pmf[150:251] = 1.0 / 101.0
    diag = CalibrationDiagnostics()
    with caplog.at_level(logging.INFO, logger="rigel.calibration.calibrate"):
        res = calibrate(
            payload=payload,
            region_arrays=ra,
            strand_model=make_strand_models(0.99, 200),
            gdna_fl_pmf=pmf,
            rna_fl_pmf=spike_pmf(),
            config=CalibrationConfig(calib_refit_iters=2),
            sj=empty_sj,
            boundary_flags=np.zeros(n_bnd, np.uint16),
            diagnostics=diag,
        )
    assert res.gdna_bulk_density is None
    assert res.gdna_capture_weight > 0.8
    assert res.gdna_capture_saturation > 20.0
    reading = diag.capture_reading
    assert isinstance(reading, CaptureReading) and reading.reason == ""
    assert reading.weight == res.gdna_capture_weight
    assert reading.saturation == res.gdna_capture_saturation
    assert reading.efficiency_region is res.gdna_capture_efficiency_region
    assert reading.efficiency_boundary is res.gdna_capture_efficiency_boundary
    assert reading.resolved_region is res.gdna_capture_resolved_region
    assert "no intergenic bulk" in caplog.text


def _captured_payload(strand_frac: float, capture_on: bool) -> dict:
    """``calibrate``'s arguments for a library of 40 exons, two to a gene, each at fifty times its gDNA where captured, on
    20 intergenic regions' background."""
    import pandas as pd
    from _synthetic import make_strand_models

    from rigel.calibration.region_arrays import RegionArrays
    from rigel.calibration.splice_graph import (
        FLAG_ACCEPTOR_POS,
        FLAG_DONOR_POS,
        FLAG_TES_POS,
        FLAG_TSS_POS,
        SpliceJunctionGeometry,
    )
    from rigel.config import CalibrationConfig
    from rigel.scan_payload import (
        N_FRAGMENT_POOLS,
        AccumulatorPayload,
        DeferredFragments,
        GapCensus,
        ScanQC,
    )

    n_ig = 20
    n_genic = 80
    n_reg = n_ig + n_genic
    n_bnd = n_reg - 1
    reg_len = 2000
    sigs = np.array(
        [0] * n_ig + [BIT_INTRON_POS if i % 2 == 0 else BIT_EXON_POS for i in range(n_genic)],
        dtype=np.uint8,
    )
    # one gDNA density off the captured exons, on the boundaries too: 40 fragments to 1801 starts, 4 to 199
    g_cnt = np.where(sigs == BIT_EXON_POS, 2000.0 if capture_on else 40.0, 40.0)
    rna_cnt = np.where(sigs == BIT_EXON_POS, 4000.0, 0.0)
    c_pos = np.round(0.5 * g_cnt + strand_frac * rna_cnt).astype(np.uint32)
    c_neg = np.round(0.5 * g_cnt + (1.0 - strand_frac) * rna_cnt).astype(np.uint32)
    contained = np.column_stack([c_pos, c_neg])
    bounds = np.arange(0, (n_reg + 1) * reg_len, reg_len, dtype=np.int64)
    # each gene's junction certifies RNA even when unstranded: 199 starts at the density of its exons' 1801
    exons = np.flatnonzero(sigs == BIT_EXON_POS)
    n_sj, crossing = exons.size // 2, 442.0
    sj_pos = np.full(n_sj, int(round(strand_frac * crossing)), dtype=np.uint32)
    sj_neg = np.full(n_sj, int(round((1.0 - strand_frac) * crossing)), dtype=np.uint32)
    sj_counts = np.column_stack([sj_pos, sj_neg])
    bnd_u = np.full((n_bnd, 2), 50 if capture_on else 2, dtype=np.uint32)
    bnd_u[:n_ig] = 2
    payload = AccumulatorPayload(
        region_bounds=bounds,
        ref_region_bound_offsets=np.array([0, n_reg + 1], dtype=np.int64),
        ref_region_offsets=np.array([0, n_reg], dtype=np.int64),
        ref_boundary_offsets=np.array([0, n_bnd], dtype=np.int64),
        ref_sj_offsets=np.array([0, n_sj], dtype=np.int64),
        region_contained_count=contained,
        region_start_count=contained.copy(),
        boundary_unspliced_count=bnd_u,
        boundary_unspliced_inv_length_sum=bnd_u.sum(axis=1) / 200.0,
        boundary_unspliced_mass=bnd_u.sum(axis=1).astype(np.float64),
        boundary_spliced_count=np.zeros((n_bnd, 2), dtype=np.uint32),
        boundary_spliced_mass=np.zeros(n_bnd, dtype=np.float64),
        sj_count=sj_counts,
        sj_inv_length_sum=np.full(n_sj, crossing / 200.0, dtype=np.float64),
        sj_mass=np.full(n_sj, crossing, dtype=np.float64),
        pool_lengths=np.zeros((N_FRAGMENT_POOLS, 201), dtype=np.int64),
        deposited_lengths=np.zeros(201, dtype=np.uint32),
        deferred=DeferredFragments.empty(),
        gap_resolution=GapCensus.zeros(),
        qc=ScanQC(
            deposited=int(contained.sum() + sj_counts.sum()),
            dropped_too_long=0,
            dropped_empty=0,
            dropped_strand_undefined=0,
            deferred_undetermined_gap=0,
            deferred_multiple_placements=0,
        ),
        max_length=200,
        n_refs=1,
        mismatches=0,
        aligned_bases=0,
    )
    region_df = pd.DataFrame(
        {
            "region_id": np.arange(n_reg, dtype=np.int64),
            "ref_name": pd.array(["chr1"] * n_reg, dtype="string"),
            "start": bounds[:-1],
            "end": bounds[1:],
            "length": np.full(n_reg, reg_len, dtype=np.int64),
            "signature": sigs,
        }
    )
    ra = RegionArrays.from_frame(region_df, {"chr1": 0})
    sj_geom = SpliceJunctionGeometry(
        src_region=exons[::2].astype(np.int64),
        dst_region=exons[1::2].astype(np.int64),
        strand=np.ones(n_sj, dtype=np.int8),
        reach_lo=np.full(n_sj, float(reg_len), dtype=np.float64),
        reach_hi=np.full(n_sj, float(reg_len), dtype=np.float64),
    )
    # a boundary is numbered as the region before it; the last exon ends the reference
    first, last = exons[::2], exons[1::2]
    flags = np.zeros(n_reg, np.uint16)
    flags[first - 1], flags[first] = FLAG_TSS_POS, FLAG_DONOR_POS
    flags[last - 1], flags[last] = FLAG_ACCEPTOR_POS, FLAG_TES_POS
    pmf = np.zeros(251)
    pmf[150:251] = 1.0 / 101.0
    return dict(
        payload=payload,
        region_arrays=ra,
        strand_model=make_strand_models(strand_frac, 200),
        gdna_fl_pmf=pmf,
        rna_fl_pmf=spike_pmf(),
        config=CalibrationConfig(calib_refit_iters=2),
        sj=sj_geom,
        boundary_flags=flags[:n_bnd],
    )


def test_calibrate_warns_when_capture_is_detected_on_an_unstranded_library(caplog):
    """Unstranded capture is a known limitation: ``calibrate`` logs a WARNING where a library without strands is read as
    captured. A stranded captured library and an uncaptured unstranded one raise none."""
    from rigel.calibration import calibrate

    def _run(strand_frac: float, capture_on: bool):
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="rigel.calibration.calibrate"):
            res = calibrate(**_captured_payload(strand_frac, capture_on))
        return res, [rec.getMessage() for rec in caplog.records]

    # Unstranded + capture ON -> WARNING logged
    res_uc, msgs_uc = _run(0.50, capture_on=True)
    assert res_uc.gdna_capture_weight > 0.0
    assert any("unstranded" in m and "known limitation" in m for m in msgs_uc), msgs_uc

    # Stranded + capture ON -> no warning
    res_sc, msgs_sc = _run(0.99, capture_on=True)
    assert res_sc.gdna_capture_weight > 0.0
    assert not any("unstranded" in m for m in msgs_sc), msgs_sc

    # Unstranded + capture OFF -> no warning
    res_u0, msgs_u0 = _run(0.50, capture_on=False)
    assert res_u0.gdna_capture_weight < 0.01
    assert not any("unstranded" in m for m in msgs_u0), msgs_u0


def _with_own_strand_rates(d: dict, wrong_share: float, size: float, seed: int) -> dict:
    """``_captured_payload``'s library with ten times the RNA, its amount varying from exon to exon, and with the
    wrong-strand rate of every exon and of every junction drawn from one Beta law of mean ``wrong_share``."""
    from rigel.strand_model import SJStrandTable, StrandModel, StrandModels

    rng = np.random.default_rng(seed)
    exon = np.flatnonzero(d["region_arrays"].signature == BIT_EXON_POS)
    contained = d["payload"].region_contained_count.copy()
    gdna = contained[exon].sum(axis=1).astype(int) - 4000
    rna = np.round(40_000 * np.exp(rng.normal(0.0, 1.0, exon.size))).astype(int)
    depth = np.minimum(rng.lognormal(4.0, 1.8, 5_000).astype(int) + 1, 50_000)
    wrong, missed = (
        rng.binomial(n, rng.beta(wrong_share * size, (1.0 - wrong_share) * size, n.size))
        for n in (rna, depth)
    )
    contained[exon] = np.column_stack([gdna // 2 + rna - wrong, gdna // 2 + wrong])
    table = SJStrandTable(
        ref_id=np.zeros(depth.size, np.int32),
        start=np.arange(depth.size) * 1000,
        end=np.arange(depth.size) * 1000 + 100,
        motif_strand=np.ones(depth.size, np.int8),
        n_sense=depth - missed,
        n_antisense=missed,
    )
    d["payload"] = dataclasses.replace(
        d["payload"], region_contained_count=contained, region_start_count=contained.copy()
    )
    d["strand_model"] = StrandModels(exonic_spliced=StrandModel.from_sj_table(table))
    return d


@pytest.mark.parametrize(
    "wrong_share, size, weight, level",
    [(1e-3, 200.0, 0.1, (40.0, 60.0)), (0.2, 25.0, 0.3, (25.0, 100.0))],
    ids=["strongly stranded", "weakly stranded"],
)
def test_strand_errors_that_vary_from_place_to_place_are_not_capture(
    wrong_share, size, weight, level
):
    """In real libraries the share of RNA that reads on the wrong strand differs from place to place. The solve takes
    one rate for all, so an abundant exon above it holds gDNA that is RNA, and that looks like capture. The junctions
    show how far the rates scatter, and the reader weighs each count by it: the weight of an uncaptured library falls
    from 0.18 to 0.02 over six draws, and where one read in five lies on the wrong strand from 0.70 to 0.22. Exons
    captured some fifty times read at that level, and not at five times as much."""
    from rigel.calibration import calibrate

    def read(captured, seed):
        library = _captured_payload(1.0 - wrong_share, captured)
        return calibrate(**_with_own_strand_rates(library, wrong_share, size, seed))

    assert np.mean([read(False, seed).gdna_capture_weight for seed in range(6)]) < weight
    captured = read(True, 0)
    assert captured.gdna_capture_weight == 1.0
    assert level[0] < captured.gdna_capture_saturation < level[1]


def test_the_reader_is_handed_the_law_as_the_intergenic_pool_was_fitted(monkeypatch):
    """The introns read the background at the departure their strands measure, which can be nearly all of them. The reader
    asks the law of intergenic regions, so it is handed the pool's own."""
    from rigel.calibration.calibrate import CalibrationDiagnostics
    from rigel.calibration.intron_departure import DepartureFit

    module = importlib.import_module("rigel.calibration.calibrate")
    monkeypatch.setattr(module, "_departure", lambda *_args, **_kw: DepartureFit(0.9, 1, 12.0))
    handed, read = {}, module.fit_capture_reading

    def reader(*args, **given):
        handed.update(given)
        return read(*args, **given)

    monkeypatch.setattr(module, "fit_capture_reading", reader)
    diagnostics = CalibrationDiagnostics()
    module.calibrate(**_captured_payload(0.99, capture_on=True), diagnostics=diagnostics)
    setting = CalibrationConfig().intron_departure_prior
    assert diagnostics.background.departure == 0.9
    assert handed["background"] == dataclasses.replace(diagnostics.background, departure=setting)


def test_where_no_object_is_read_above_1_nothing_says_that_capture_is_read():
    """In a library of gDNA alone no RNA speaks against the readings, and they are believed. Where chance leaves none of
    them above 1 the library is published as one without capture: its weight is 0 and its saturated level 1."""
    lib, none = _bare(), 0
    for seed in range(3):
        for rate in (2e-5, 2e-4):
            reading = lib.read(lib.draw(rate, seed), rna=np.zeros(lib.n_regions))
            if efficiency(reading).max() > 1.0:
                assert reading.weight == 1.0
                continue
            _assert_flat(reading)
            none += reading.places is not None
    assert none > 1


def test_how_many_hold_the_other_strands_rna_is_asked_of_those_that_look_captured(monkeypatch):
    """Each exon and each of its edges, by the chance that it is captured and as far as gDNA is known to lie there at all.
    In a thin library of genes probed in part many are captured as likely as not, and on many hardly a fragment lies."""
    lib = partly_probed(1)
    count, asked, fitted = lib.draw(3e-5, 11), [], CE.other_strand_share
    monkeypatch.setattr(
        CE, "other_strand_share", lambda says, weight, *a: asked.append(weight) or fitted(says, weight, *a)
    )  # fmt: skip
    reading = lib.read(count, strands=_that_keeps_its_strands(count, lib))
    evidence = _evidence(lib, count)
    captured = evidence.posterior(_theta(reading))[0].sum(axis=0)
    shows = -np.expm1(-evidence.known_count())
    on = np.concatenate([lib.exon, lib.exon[:-1] | lib.exon[1:]])
    np.testing.assert_allclose(asked[0], np.where(on, captured * shows, 0.0), rtol=1e-6, atol=1e-12)
    assert np.sum(on & (captured > 0.1) & (captured < 0.9)) > 50
    assert np.sum(on & (captured > 0.1) & (shows < 0.5)) > 50


def test_the_saturated_level_is_set_by_the_rna_where_gdna_shows():
    """In a thin library an exon may be read as captured from a part of a fragment, at a level that is hardly its own. Its
    RNA counts for the saturated level by the chance that gDNA lies there at all."""
    pieces = [(True, 200), (False, 900), (True, 400)]
    probes = [(s, 0.2) for s in tile(0, 200)] + tile(1100, 400)
    lib = library([(pieces, probes)] * 300)
    n, count, rna = lib.n_regions, lib.draw(1.5e-5, 3), 1.0 * lib.exon
    reading = lib.read(count, rna=rna, rna_junction=np.zeros(lib.junctions()[0].size))
    evidence, theta = _evidence(lib, count), _theta(reading)
    known, *law = evidence.posterior(theta)
    raised = 1.0 - 1.0 / CE._median_efficiency(known, *law)[:n]
    shows = -np.expm1(-evidence.known_count())[:n]
    alone = CE._median_efficiency(evidence.booked_chance(theta), *law)[:n]
    levels = []
    for part in (shows, np.ones(n)):
        added = rna * raised * part
        by_gene = np.bincount(lib.gene[lib.exon], added[lib.exon])
        second, first = np.sort(by_gene)[-2:]
        added[lib.gene == by_gene.argmax()] *= second / first
        levels.append(CE._weighted_median(alone, added))
    assert np.sum((raised > 0.0) & (shows < 0.5)) > 100
    assert reading.saturation == pytest.approx(levels[0], rel=1e-9)
    assert levels[1] < 0.8 * levels[0]


@pytest.mark.parametrize("median", [None, 1.0])
def test_a_library_that_is_read_has_a_level_above_1(partial, monkeypatch, median):
    """The saturated level is the median reading of the RNA that capture is seen to have added, each object read by its own
    count. Where no two genes show any, or where the RNA lies on objects that read 1 by themselves and are captured by their
    neighbours' word, it is the level that the captured places were fitted to."""
    lib, _, count, _ = partial
    monkeypatch.setattr(CE, "_saturated_level", lambda *_: median)
    reading = lib.read(count)
    assert reading.weight == 1.0
    assert reading.saturation == pytest.approx(1.0 + reading.places.level)


def test_the_rna_across_an_exons_edges_sets_the_saturated_level_as_well():
    """A fragment across an edge of a captured exon holds fewer of its bases than one inside it, and is caught less. Where
    all of the RNA lies across such edges the saturated level is theirs, and not the exons' own."""
    pieces = [(True, 600), (False, 2500), (True, 600)]
    lib = library([(pieces, tile(0, 600) + tile(3100, 600) if g % 2 else []) for g in range(100)])
    n, count = lib.n_regions, lib.draw(0.004, 5)
    edge = (lib.exon[:-1] | lib.exon[1:]) & (lib.truth()[n:] > 1.0)
    reading = lib.read(
        count, rna=np.zeros(n), rna_boundary=1.0 * edge, rna_junction=np.zeros(lib.junctions()[0].size)
    )  # fmt: skip
    assert reading.weight == 1.0
    assert reading.saturation == pytest.approx(
        np.median(reading.efficiency_boundary[edge]), rel=0.02
    )
    captured = lib.exon & (lib.truth()[:n] > 1.0)
    assert reading.saturation < 0.8 * np.median(reading.efficiency_region[captured])
