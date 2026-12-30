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
from types import SimpleNamespace

import numpy as np
import pytest
from _constants import replaced
from _probed_library import (
    FL,
    GAIN,
    LENGTHS,
    PROBE,
    Library,
    assigned,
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
from rigel.calibration.diagnostics import CalibrationDiagnostics
from rigel.calibration.effective_length import UNBOUNDED_REACH
from rigel.calibration.gdna_density import reference_rates
from rigel.calibration.other_strand import other_strand_evidence, strand_columns
from rigel.calibration.region_arrays import boundary_region_indices
from rigel.calibration.region_chain import REGION
from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_POS
from rigel.config import CONSTANTS, CalibrationConfig
from rigel.native import CapturePlaces, PlaceEvidence
from rigel.scan_payload import OnePlaceShares
from rigel.types import Strand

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
    # the exons within reach of a probe that hold none of it: some read captured until gDNA of their own shows otherwise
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


def test_a_probe_is_no_evidence_for_an_exon_a_fragment_cannot_reach(partial):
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
    """An exon of 150 bases holds few fragments whole. In a shallow library a probed one has a tenth of a fragment of
    its own and two or three across each edge, and those show its capture: they are evidence for the library's, and nine
    in ten of the probed exons read near their truth."""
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
    """Probes over both ends of a long exon raise the fragments on its edges far more than those inside it. An exon that
    falls short of the level its edges share is still captured, and reads so at every draw of a shallow library."""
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
    # the introns of a gene whose first exon is probed hold the probes' edges as well: those that hold their own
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
    """Every exon of the library is probed and no intron is. How often a place on the target is captured carries no
    information on an intron, so one that holds the few gDNA fragments the background expects of it, or none, reads
    1."""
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
    """An intron holds none of the target, so nothing around it is evidence for it and it is evidence for nothing else.
    Millions of fragments assigned to the gDNA of one, as an unannotated transcript's might be, leave every other
    object's reading as it was, to the precision a reading is searched to, the weakly probed introns' among them."""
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
    """Probes that capture well and probes that capture poorly, a gene each: every exon reads near its own truth, and
    the library's one level pulls neither toward the other."""
    pieces, both = [(True, 900), (False, 900), (True, 900)], tile(0, 900) + tile(1800, 900)
    tiers = [[(s, 0.05) for s in both], both, []]
    lib = library([(pieces, tiers[g % 3]) for g in range(120)])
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
    """Of six probed genes five are captured weakly and one strongly, so the levels vary more than an exponential does.
    The fit takes the widest law that does not pile up at zero. A wider one would describe exons that are not captured.
    Over twelve draws none of these sixty read above 1 at the widest law allowed, and up to three at the one that fits
    the counts best, whose relative variance is 3.8."""
    gains = [0.02] * 5 + [5.0]
    pieces, both = [(True, 900), (False, 900), (True, 900)], tile(0, 900) + tile(1800, 900)
    probes = [[(s, gain) for s in both] for gain in gains] + [[], []]
    lib = library([(pieces, probes[g % 8]) for g in range(120)])
    truth = lib.truth()
    reading = lib.read(lib.draw(0.01, 8))
    exon = _objects(lib, lib.exon)
    captured = truth[exon & (truth > 1.0)] - 1.0
    assert np.var(captured) > 4.0 * np.mean(captured) ** 2
    assert reading.places.spread == 1.0
    assert abs(np.median(_doublings(reading, truth, exon & (truth > 1.0)))) < 0.1
    assert np.sum(efficiency(reading)[exon & (truth == 1.0)] > 1.0) < 2


@pytest.mark.parametrize("rate, apart", [(3e-6, 0.3), (1e-5, 0.42)])
def test_a_shallow_library_sets_no_exon_far_apart_from_its_like(rate, apart):
    """Every other gene is probed at each of its eight exons, 1.1 kilobases apart, and a probed exon holds a fragment or
    less. Two isoforms take the odd and the even exons, which are captured alike, so their lengths should come out
    alike: the chance of a fragment may part them by this many doublings on average. A fit that leaves out how likely
    each object's surroundings are does not show how many places are captured, and parts them by 0.56 and 0.59."""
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


def test_surroundings_improve_the_small_exons_of_a_library_probed_by_the_gene():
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


# --- what the library's numbers are fitted to, and what each object is read at ------------------------------------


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


def _misassigned(lib: Library, rate: float, seed: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """A library with no capture, where a part of the RNA of twelve of the 300 most highly expressed exons is assigned
    to gDNA: its counts, its RNA and those exons."""
    rng = np.random.default_rng(seed)
    count = lib.draw(rate, seed)
    rna = lib.rna(np.exp(rng.normal(0.0, 1.5, lib.gene.max() + 2))[lib.gene])
    high = np.sort(np.argsort(rna)[-300:][::25])
    count[high] += np.round(0.05 * rna[high])
    assert rna[high].sum() < 0.1 * rna.sum()
    return count, rna, high


@pytest.mark.parametrize("rate", [2e-6, 4e-5, 4e-3])
def test_rna_assigned_to_gdna_moves_the_exons_that_hold_it_alone(rate):
    """A dozen highly expressed exons hold RNA that the solve assigned to gDNA, many times what the background expects,
    with hardly a gDNA fragment in the library or with many. A reading describes the gDNA assigned to its object, so
    those exons read captured. Every other object reads exactly 1."""
    lib = _bare()
    count, rna, high = _misassigned(lib, rate, 3)
    assert np.median(count[high] / (rate * lib.opportunity()[0][high])) > 5.0
    reading = lib.read(count, rna=rna)
    assert reading.places.level > 50.0
    np.testing.assert_array_equal(np.flatnonzero(efficiency(reading) > 1.0), high)


def test_a_count_the_solve_is_uncertain_of_does_not_train_the_fit():
    """In a library that keeps no strand the solve does not measure what lies under RNA. RNA assigned to gDNA and stated
    with a wide error adds nothing to the library's numbers, where the same count stated as known looks like places
    captured a hundredfold."""
    lib = _bare()
    count, rna, high = _misassigned(lib, 0.004, 3)
    error = np.zeros(count.size)
    error[high] = 3.0
    sure, unsure = (lib.read(count, rna=rna, error=e).places for e in (0.0, error))
    assert sure.level > 50.0 and unsure.level < 0.1


def test_a_captured_exons_level_is_what_is_known_around_it_not_its_own_uncertain_count(partial):
    """In a highly expressed exon the solve is uncertain of the gDNA, and may assign a fifth or five times what the exon
    holds. Among probed exons it still reads captured, about a doubling from its truth at most: the fragments across its
    edges and the library's own level show how high, and its own count hardly does."""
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
    # assigned 25 times apart, they read less than half a doubling apart
    assert np.quantile(np.ptp(read, axis=0), 0.9) < 0.5


def test_whether_an_object_is_captured_is_decided_on_the_count_assigned_to_it(partial):
    """In a captured library the gDNA assigned to a bare exon with much RNA, or to a bare intron with much, may be RNA.
    The solve states that it is uncertain, so the library's numbers take nothing from it; but the EM's prior holds the
    object to that gDNA, and one assigned forty times the background is read as captured, for no uncaptured object would
    hold it."""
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


@pytest.mark.parametrize("edge", [0, 9])
@pytest.mark.parametrize("error", [0.5, 1.5])
def test_a_reading_has_no_step_where_an_objects_own_count_begins_to_show_capture(error, edge):
    """The edge of a probed exon, with 200 fragments of RNA. The solve assigns it two to seven of gDNA, known to within a
    factor alone. Two are too few to show capture, so the edge is read at what surrounds it, some twenty or a hundred
    times the background. Seven show it, and the edge is read at what they are, some ten times. Between the two the
    reading has to fall, and it falls as the count rises, not at one count: at two counts that lie 0.005 fragments apart
    it is the same to within a twentieth."""
    lib = partly_probed(1, n_genes=40)
    n, count = lib.n_regions, lib.draw(0.004, 11)
    captured = _objects(lib, np.zeros(n, bool), lib.exon[1:] | lib.exon[:-1])
    at = np.flatnonzero(captured & (lib.truth() > 100.0))[edge]

    def read(fragments: float) -> float:
        k, slip, held = count.copy(), np.zeros(count.size), count.copy()
        k[at], slip[at], held[at] = fragments, error, 200.0
        observed = dict(obs_region=held[:n] + lib.rna(), obs_boundary=held[n:])
        return float(np.log(efficiency(lib.read(k, error=slip, **observed))[at]))

    low, high = 2.0, 7.0
    above, below = read(low), read(high)
    halfway = 0.5 * (above + below)
    assert above - below > 0.5
    for _ in range(10):
        mid = 0.5 * (low + high)
        value = read(mid)
        low, high, above, below = (
            (mid, high, value, below) if value > halfway else (low, mid, above, value)
        )
    assert above - below < 0.05


@pytest.mark.parametrize("copies", [3.0, 10.0, 100.0, 1000.0])
def test_an_amplified_gene_does_not_mask_the_librarys_capture(copies):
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


@pytest.mark.parametrize("rate, most", [(2e-5, 1.5), (4e-3, 1.05)])
def test_a_genome_of_many_copies_is_not_capture(rate, most):
    """A cell holds thousands of mitochondrial genomes. Their genes' gDNA stands far above the nuclear background with
    no probe near them, and so does what lies between them. It is read against the latter, so by chance alone they read
    above 1, and by little."""
    lib, first, copies = _with_a_second_genome([])
    for seed in range(3):
        reading = lib.read(lib.draw(rate, seed, copies), second=first)
        assert reading.efficiency_region.max() < most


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
    assert max(highest) < 4.5
    assert min(held) < 3.0 and max(held) < 20.0


@pytest.mark.parametrize("probes", [[], tile(0, 400) + tile(1300, 400)])
def test_a_genome_with_nothing_off_its_exons_reads_1_and_trains_nothing(probes, caplog):
    """The many copies lie in genes 60 bases apart, so no fragment lies between them to show how many they are. Nothing
    distinguishes that gDNA from captured gDNA: the genome reads 1, the log reports it, and beside a captured nuclear
    genome or an uncaptured one the library reads as it does without it."""
    lib, first, copies = _with_a_second_genome(probes, gap=60)
    truth, count = lib.truth(), lib.draw(0.004, 5, copies)
    rna = lib.rna(0.05) * np.where(copies > 1.0, 20.0, 1.0)
    logger = "rigel.calibration.capture_efficiency"
    with caplog.at_level(logging.INFO, logger=logger):
        reading = lib.read(count, rna=rna, second=first)
    assert "1 reference sequences hold gDNA and nothing off the exons" in caplog.text
    n = lib.n_regions
    np.testing.assert_array_equal(reading.efficiency_region[first:], 1.0)
    # and none of its RNA sets the level of the library's
    more = lib.read(count, rna=rna * np.where(copies > 1.0, 100.0, 1.0), second=first)
    assert more.saturation == reading.saturation
    np.testing.assert_array_equal(efficiency(more), efficiency(reading))
    probed = lib.exon & (truth[:n] > 100.0)
    if probes:
        error = np.log2(reading.efficiency_region[probed] / truth[:n][probed])
        assert probed.sum() == 120 and np.quantile(np.abs(error), 0.9) < 0.3
    else:
        assert reading.efficiency_region.max() < 1.1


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


def _claimed_and_held(lib: Library, count: np.ndarray, reading: CaptureReading, rate: float):
    """On the exons and their edges, the gDNA that the readings take capture to have added, and what the objects hold
    above the uncaptured ``rate``: both in standard errors of the count that lies there at that rate."""
    on = _objects(lib, lib.exon, lib.exon[1:] | lib.exon[:-1])
    mean = (rate * lib.opportunity()[0])[on]
    claimed = (mean * (efficiency(reading)[on] - 1.0)).sum()
    return np.array([claimed, np.maximum(count[on] - mean, 0.0).sum()]) / np.sqrt(mean.sum())


@pytest.mark.parametrize("rate", [2e-6, 2e-5, 2e-4, 4e-3, 4e-2])
def test_a_library_with_no_capture_reads_1_but_for_chance(rate):
    """Uncaptured libraries at every depth, of 800 exons and of twenty. Some exons hold a little more than the
    intergenic regions by chance. The readings take that much for capture and no more, within four standard errors of
    the count on all of the exons. Off the exons and their edges every object reads 1. Where no fragment lies between the
    genes half of one stands for the rate, which then is not known."""
    few = library([([(True, 400), (False, 900), (True, 400)], [])] * 10)
    for lib, seeds in ((_bare(), range(2)), (few, range(6))):
        for seed in seeds:
            count = lib.draw(rate, seed)
            reading = lib.read(count)
            claimed, held = _claimed_and_held(lib, count, reading, rate)
            known = count[np.flatnonzero(lib.signature == 0)].any()
            assert not known or (claimed <= held + 1e-9 and claimed < 4.0)
            np.testing.assert_array_equal(reading.efficiency_region[~lib.exon], 1.0)


def test_gdna_uneven_from_place_to_place_is_not_capture():
    """Uncaptured gDNA whose level varies by a third from region to region, held by hundreds of fragments each, far more
    than counting them can vary. The background's law has that scatter, estimated from the intergenic regions, so the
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


def test_rna_in_one_of_six_gaps_hides_no_capture():
    """Five probed genes between six gaps that hold six fragments of gDNA each, and one gap that holds ten thousand of RNA
    besides. The background is what the other five show, neither high nor wide, and the exons' capture is read."""
    pieces = [(True, 300), (False, 900)] * 5 + [(True, 300)]
    lib = library([(pieces, [p for exon in range(6) for p in tile(1200 * exon, 300)])] * 5)
    read = []
    for seed in range(4):
        count = lib.draw(0.001, seed)
        count[np.flatnonzero(lib.signature == 0)[1]] += 1e4
        read.append(np.median(efficiency(lib.read(count))[: lib.n_regions][lib.exon]))
    assert np.mean(read) > 0.7 * np.median(lib.truth()[: lib.n_regions][lib.exon])


def test_no_gdna_reads_no_capture():
    """Without one gDNA fragment nothing shows capture, whatever the RNA: the reading is flat and gives the reason."""
    lib = partly_probed(4)
    count = np.zeros(2 * lib.n_regions - 1)
    reading = lib.read(count)
    _assert_flat(reading)
    assert reading.places is None and "no target holds more gDNA" in reading.reason


def test_the_first_fragment_that_no_probe_reaches_decides_nothing():
    """No fragment of a captured library lies between two genes, and then one does. That none does shows how little gDNA is
    there, half a fragment in all, and not that capture cannot be read. With one the background is twice as dense, and
    every enrichment half as large."""
    lib = partly_probed(4)
    count, between = lib.draw(0.002, 5), np.flatnonzero(lib.signature == 0)
    count[between] = 0.0
    none = lib.read(count)
    count[between[3]] = 1.0
    one = lib.read(count)
    assert none.weight == one.weight == 1.0 and none.saturation > 20.0
    high = efficiency(none) > 20.0
    shift = np.log2(efficiency(one) / efficiency(none))[high]
    assert high.sum() > 100 and np.quantile(np.abs(shift + 1.0), 0.9) < 0.3


def test_where_the_unspliced_rna_lies_moves_no_reading(partial):
    """The readings are gDNA's own. The unspliced RNA of the same library may lie on the captured exons, on the others
    or on a single gene, or there may be none: not one of them moves. Only the saturated level, which is the RNA's
    median, can."""
    lib, truth, count, reading = partial
    n = lib.n_regions
    captured, spliced = lib.exon & (truth[:n] > 100.0), lib.spliced(lib.rna())
    for on in (captured, lib.exon & ~captured, lib.gene == 3, np.zeros(n, bool)):
        crossing = 90.0 * (on[1:] | on[:-1])
        other = lib.read(
            count,
            rna=250.0 * on,
            rna_boundary=crossing,
            rna_junction=spliced,
            obs_region=count[:n] + lib.rna(),
        )
        np.testing.assert_array_equal(efficiency(other), efficiency(reading))
        assert other.places == reading.places and other.background_rate == reading.background_rate


@pytest.mark.parametrize("rate", [1e-6, 1e-5, 4e-5, 2e-4])
def test_a_shallow_library_gives_finite_readings_of_at_least_1(rate):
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
    place, and the exons read as they do beside intergenic regions."""
    lib, truth, count, reading = partial
    rna = dict(junctions=lib.junctions(), rna_junction=lib.spliced(lib.rna()))
    covered = np.where(lib.signature == 0, BIT_INTRON_POS, lib.signature).astype(np.uint8)
    lib = dataclasses.replace(lib, signature=covered)
    assert not lib.background(count).informative
    alone = lib.read(count, **rna)
    assert alone.weight == reading.weight == 1.0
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
def test_the_saturated_level_is_the_median_of_the_rna_that_capture_has_added(keeps):
    """Of the RNA on an object that reads ``c`` capture added ``1 − 1/c``, as far as gDNA is known to lie around it at
    all: by the chance ``1 − e^−g`` where ``g`` is known. A spliced fragment is divided between its two boundaries in
    proportion to what capture is seen to have added at each, in halves where it is seen at neither. The saturated level
    is the median efficiency of that RNA, each object read by its own assigned count, and the gene that holds the most
    of it counts as the next, however much more it holds. Whether the library ``keeps`` its strands makes no difference
    to the rule."""
    pieces = [(True, 200), (False, 900), (True, 400)]
    weak = [(at, 0.4) for at in tile(0, 200)]
    lib = library([(pieces, weak + tile(1100, 400) if g % 2 else []) for g in range(200)])
    n, (source, target) = lib.n_regions, lib.junctions()
    gene_of = np.r_[lib.gene, np.maximum(lib.gene[:-1], lib.gene[1:])]
    count, error = lib.draw(3e-4, 3), np.zeros(2 * n - 1)
    strands, levels = _that_keeps_its_strands(count, lib) if keeps else None, []
    for high in (1.0, 30.0):
        # one captured gene holds much more RNA than any other, or as much
        rna = lib.rna() * np.where(lib.gene == 41, high, 1.0)
        spliced = 1000.0 * np.where(lib.gene[source] == 41, high, 1.0)
        reading = lib.read(count, rna=rna, rna_junction=spliced, strands=strands)
        evidence, theta = _evidence(lib, count, error), _theta(reading)
        known, *law = evidence.posterior(theta)
        added = 1.0 - 1.0 / CE._median_efficiency(known, *law)
        seen = added * -np.expm1(-evidence.known_count())
        ends = np.array([n + source, n + target - 1])
        both = seen[ends].sum(axis=0)
        parts = np.where(both > 0.0, seen[ends] / np.maximum(both, 1e-300), 0.5)
        held = np.r_[rna, np.zeros(n - 1)]
        held += np.bincount(ends.ravel(), (spliced * parts).ravel(), minlength=held.size)
        raised = held * seen
        by_gene = np.array([raised[gene_of == g].sum() for g in range(200)])
        second, first = np.sort(by_gene)[-2:]
        raised[gene_of == by_gene.argmax()] *= second / first
        alone = CE._median_efficiency(evidence.assigned_chance(theta), *law)
        levels.append(CE._weighted_median(alone, raised))
        assert reading.saturation == pytest.approx(levels[-1], rel=1e-9)
        assert reading.saturation > 1.0
    assert levels[0] == pytest.approx(levels[1], rel=0.1)


@pytest.mark.parametrize("high", [1.0, 10.0, 1e4])
def test_what_one_highly_expressed_gene_holds_moves_no_other_reading(high):
    """An uncaptured library whose most highly expressed gene holds ``high`` times the RNA of all the others. RNA on
    that gene's other strand is assigned to gDNA, forty times the background, and its exons read so. No other object
    reads above 1, however highly the one gene is expressed."""
    lib = library([([(True, 600), (False, 900), (True, 400)], [])] * 150)
    count = lib.draw(0.002, 3)
    at = np.flatnonzero(lib.exon & (lib.gene == 40))
    count[at] = 40.0 * 0.002 * lib.opportunity()[0][at]
    rna = lib.rna()
    rna[at] = high * rna[lib.exon].sum() / at.size
    crossing = np.zeros(lib.n_regions - 1)  # as much again over the edges of the gene's exons
    crossing[at - 1] = crossing[at] = rna[at]
    read = efficiency(lib.read(count, rna=rna, rna_boundary=crossing))
    assert np.all(np.abs(np.log2(read[at] / 40.0)) < 0.5)
    np.testing.assert_array_equal(np.delete(read, at), 1.0)


@pytest.mark.parametrize("high", [1.0, 10.0, 1e4])
def test_one_highly_expressed_gene_does_not_mask_the_librarys_capture(high):
    """A captured library whose most highly expressed gene holds no probe and ``high`` times the RNA of all the others:
    the captured exons read as they do without it."""
    pieces = [(True, 600), (False, 900), (True, 400)]
    lib = library([(pieces, probes) for probes in [tile(0, 600) + tile(1500, 400), []] * 75])
    count, rna = lib.draw(0.002, 3), lib.rna()
    without = lib.read(count, rna=rna)
    at = np.flatnonzero(lib.exon & (lib.gene == 1))  # a gene with no probe
    rna[at] = high * rna[lib.exon].sum() / at.size
    reading = lib.read(count, rna=rna)
    assert without.weight == reading.weight == 1.0
    np.testing.assert_array_equal(efficiency(reading), efficiency(without))
    assert reading.saturation == pytest.approx(without.saturation, rel=0.05)


def test_one_highly_expressed_gene_does_not_set_the_saturated_level():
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


def test_which_of_two_highly_expressed_genes_holds_more_rna_does_not_move_the_saturated_level():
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
    expression: np.ndarray | float = 1.0,
) -> dict:
    """The reader's arguments for a stranded library whose objects hold ``across`` fragments of the other strand's RNA:
    the solve assigns what lies against the strand to gDNA (``assigned``), and the rest to the object's own RNA.
    ``copies`` are the regions' own multiples of the gDNA, and ``expression`` those of their RNA."""
    rng = np.random.default_rng(seed)
    n, kappa = lib.n_regions, 0.99
    gdna = lib.draw(rate, seed, copies=copies)
    own = rng.poisson(np.concatenate([expression * lib.rna(), np.zeros(n - 1)])).astype(float)
    across = rng.poisson(across).astype(float)
    total = gdna + own + across
    up = rng.binomial(gdna.astype(int), 0.5) + rng.binomial(own.astype(int), kappa)
    up = up + rng.binomial(across.astype(int), 1.0 - kappa)
    # RNA of the gene's strand may lie in it whole or cross a cut inside it
    inside = lib.signature != 0
    free = np.concatenate([inside, inside[1:] & inside[:-1]])
    against = total - up
    solved, blur = assigned(total, against, kappa, rate * lib.opportunity()[0])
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


def _blind(lib: Library, args: dict) -> CaptureReading:
    """The reading of these counts by a reader that does not allow for RNA on the other strand."""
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
def test_the_other_strands_rna_is_allowed_for(rate):
    """An uncaptured library in which a ninth, a third or all of the exons hold unannotated RNA on the other strand. The
    solve assigns it to gDNA, at many times the background, and it looks like capture. gDNA lies on both strands and
    that RNA on one. So the objects that hold it are read less than half as far above 1, on the scale of the log, as by
    a reader that does not allow for such RNA. Hardly another object reads above 1."""
    lib = _bare()
    for step in (9, 3, 1):
        across, on = _on_every_so_many_exons(lib, step)
        args = _with_the_other_strands_rna(lib, across, rate, 3)
        holds = _objects(lib, on, on[1:] | on[:-1])
        read, blindly = efficiency(lib.read(**args)), efficiency(_blind(lib, args))
        assert np.log2(read[holds]).mean() < 0.5 * np.log2(blindly[holds]).mean()
        assert np.mean(blindly[holds] > 1.0) > 0.6 and np.mean(read[~holds] > 1.0) < 0.01


@pytest.mark.parametrize("held", [0.5, 1.0])
def test_a_captured_library_full_of_the_other_strands_rna_is_read(partial, held):
    """A captured library in which half of the unprobed exons hold RNA of the other strand, or all: more exons look
    captured for that RNA than for a probe. The probed exons read near their truth all the same, and the others lower
    than by a reader that does not allow for such RNA."""
    lib, truth, _, _ = partial
    n = lib.n_regions
    bare = np.flatnonzero(lib.exon & (truth[:n] == 1.0))
    on = np.zeros(n, bool)
    on[bare[np.random.default_rng(1).random(bare.size) < held]] = True
    across = 20.0 * np.concatenate([on, 0.3 * (on[1:] | on[:-1])])
    args = _with_the_other_strands_rna(lib, across, 4e-4, 7)
    reading, blind = lib.read(**args), _blind(lib, args)
    probed = _objects(lib, lib.exon) & (truth > 100.0)
    assert np.median(np.abs(_doublings(reading, truth, probed))) < 0.8
    read, blindly = reading.efficiency_region[on], blind.efficiency_region[on]
    assert np.all(read <= 1.01 * blindly) and np.mean(np.log2(blindly / read)[blindly > 1.0]) > 0.2


@pytest.mark.parametrize("genes", [3, 10])
@pytest.mark.parametrize("rate", [1e-4, 4e-4, 4e-3])
def test_a_small_panel_is_read_by_the_strands_of_its_exons(genes, rate):
    """A few probed genes among a hundred, in a library that keeps its strands. Each probed exon holds thousands of RNA
    fragments and from 10 to 1,000 of gDNA, which its strands show in full or in part. All of them read as captured,
    within two doublings and a half of the truth or closer, and no other exon does."""
    pieces = [(True, 300), (False, 900), (True, 200), (False, 900), (True, 400)]
    probed = tile(0, 300) + tile(1200, 200) + tile(2300, 400)
    lib = library([(pieces, probed)] * genes + [(pieces, [])] * 100)
    truth, exon = lib.truth()[: lib.n_regions], lib.exon
    for seed in range(2):
        args = _with_the_other_strands_rna(lib, np.zeros(2 * lib.n_regions - 1), rate, seed)
        reading = lib.read(**args)
        off = np.abs(np.log2(reading.efficiency_region / truth))[exon & (truth > 100.0)]
        assert off.max() < (2.5 if rate < 2e-4 else 1.3 if rate < 2e-3 else 0.5)
        np.testing.assert_array_equal(reading.efficiency_region[exon & (truth == 1.0)], 1.0)


def test_the_other_strands_rna_moves_no_probed_exons_reading(partial):
    """A captured library in which a ninth of the exons hold RNA of the other strand besides. The probed exons without
    it read as they do where no exon holds any, and to a tenth as by a reader that does not allow for such RNA."""
    lib, truth, _, _ = partial
    n = lib.n_regions
    across, on = _on_every_so_many_exons(lib, 9)
    without = lib.read(**_with_the_other_strands_rna(lib, 0.0 * across, 0.004, 11))
    args = _with_the_other_strands_rna(lib, across, 0.004, 11)
    reading, blind = lib.read(**args), _blind(lib, args)
    probed = _objects(lib, lib.exon & (truth[:n] > 100.0) & ~on)
    for other, apart in ((without, 0.7), (blind, np.log2(1.1))):
        moved = _doublings(reading, efficiency(other), probed)
        assert np.quantile(np.abs(moved), 0.9) < apart


def test_what_surrounds_an_object_is_taken_anew_by_the_strands(monkeypatch, partial):
    """The places are read twice: every object first by the count that the solve assigns to it, and then those whose
    strands distinguish gDNA from RNA by the gDNA that these leave a captured one, known as far as they leave it
    known."""
    lib, _, _, _ = partial
    made, given, native = [], [], CE.PlaceEvidence

    class Recorded:
        def __init__(self, places, k, mean, error, *rest):
            made.append((np.array(k), np.array(error)))
            self.native = native(places, k, mean, error, *rest)

        def own_evidence(self, *handed):
            given.append(self.native.own_evidence(*handed))
            return given[-1]

        def __getattr__(self, name):
            return getattr(self.native, name)

    monkeypatch.setattr(CE, "PlaceEvidence", Recorded)
    args = _with_the_other_strands_rna(lib, np.zeros(2 * lib.n_regions - 1), 0.004, 7)
    lib.read(**args)
    (assigned_count, its_error), (count, error) = made
    _, _, gdna, slip = given[0]
    on = np.concatenate([lib.exon, lib.exon[:-1] | lib.exon[1:]])
    on &= strand_columns(*args["strands"][:5])[2] >= 0.0
    assert on.sum() > 500 and np.sum(~on & (assigned_count > 0.0)) > 500
    np.testing.assert_array_equal(count, np.where(on, gdna, assigned_count))
    np.testing.assert_array_equal(error, np.where(on, slip, its_error))
    assert np.mean(np.abs(slip - its_error)[on] > 0.05) > 0.2


def test_a_library_without_strands_reads_alike_at_one_half_and_beside_it(partial):
    """Its RNA lies on both columns evenly, as gDNA does, so even columns show nothing. That holds at a sense fraction of ½
    as it does a billionth beside it: no exon of one strand is read there as one whose RNA may be split in any way."""
    lib, _, _, _ = partial
    args = _with_the_other_strands_rna(lib, np.zeros(2 * lib.n_regions - 1), 0.004, 7)
    plus, minus, *free = args["strands"][:4]
    plus, total = np.random.default_rng(3).binomial((plus + minus).astype(int), 0.5), plus + minus
    below, half, above = (
        efficiency(
            lib.read(
                **args | dict(strands=(plus, total - plus, *free, kappa, 0.01), strands_kept=0)
            )
        )
        for kappa in (0.5 - 1e-9, 0.5, 0.5 + 1e-9)
    )
    assert np.sum(half > 2.0) > 100
    np.testing.assert_allclose(half, below, rtol=1e-4)
    np.testing.assert_allclose(half, above, rtol=1e-4)


def test_misread_rna_of_a_highly_expressed_exon_is_not_taken_for_an_amplified_segment():
    """A twentieth of the probed genes hold RNA in tens of thousands of fragments, and beside it a few hundred of the
    other strand's on each exon, for which the solve assigns ten times the gDNA that lies there. The exons' own strands
    cannot distinguish it from gDNA. The boundaries around them, with little RNA, hold no more than anywhere else, and
    so they are read."""
    pieces = [(True, 200), (True, 200), (False, 900), (True, 200), (True, 200)]
    lib = library([(pieces, probes) for probes in [tile(0, 400) + tile(1300, 400), []] * 60])
    n, truth = lib.n_regions, lib.truth()[: lib.n_regions]
    high = lib.exon & (lib.gene % 40 == 0)
    gdna = 4e-3 * (lib.opportunity()[0] * lib.truth())
    across = 5.0 * gdna * np.concatenate([high, high[1:] & high[:-1]])
    args = _with_the_other_strands_rna(lib, across, 4e-3, 4, expression=np.where(high, 50.0, 1.0))
    reading = lib.read(**args)
    assert high.sum() == 12 and args["rna"][high].min() > 1e4
    assert np.all(args["count"][:n][high] > 5.0 * gdna[:n][high])
    assert np.median(np.abs(np.log2(reading.efficiency_region / truth))[high]) < 1.0


def test_exons_that_genes_of_both_strands_reach_are_read_like_the_others():
    """Where RNA of either strand may lie any split of it is as likely as another, so an exon's strands cannot show its
    gDNA, whatever it holds, and they are no evidence. A third of the genes are probed, and hold nearly all of the RNA.
    The library is read alike where all of these are annotated on one strand and where every other one is on both."""
    pieces = [(True, 600), (False, 900), (True, 600)]
    lib = library([(pieces, [] if g % 3 else tile(0, 600) + tile(1500, 600)) for g in range(150)])
    truth, exon = lib.truth()[: lib.n_regions], lib.exon
    args = _with_the_other_strands_rna(lib, np.zeros(2 * lib.n_regions - 1), 4e-3, 3)
    plus, minus, free, _, *of_the_library = args.pop("strands")
    gene = np.concatenate([lib.gene, np.maximum(lib.gene[1:], lib.gene[:-1])])
    for both in (np.zeros(free.size, bool), free & (gene % 6 == 0)):
        reading = lib.read(**args, strands=(plus, minus, free, both, *of_the_library))
        off = np.abs(np.log2(reading.efficiency_region / truth))[exon & (truth > 100.0)]
        assert np.median(off) < 0.5
        np.testing.assert_array_equal(reading.efficiency_region[exon & (truth == 1.0)], 1.0)


def test_an_exon_that_genes_of_both_strands_reach_is_read_by_its_count():
    """In a library that keeps its strands the solve assigns a probed gene's exons four times the gDNA of their like.
    Annotated on one strand they are read by their columns, which show no more than the others'. Where RNA of either
    strand may lie the columns show nothing, and the exons are read at what was assigned to them."""
    pieces = [(True, 600), (False, 900), (True, 600)]
    lib = library([(pieces, [] if g % 3 else tile(0, 600) + tile(1500, 600)) for g in range(150)])
    args = _with_the_other_strands_rna(lib, np.zeros(2 * lib.n_regions - 1), 4e-3, 3)
    plus, minus, free, _, *of_the_library = args.pop("strands")
    at = np.flatnonzero(lib.exon & (lib.gene == 30))
    like = lib.exon & (lib.gene % 3 == 0) & (lib.gene != 30)
    args["count"][at] *= 4.0
    gene = np.concatenate([lib.gene, np.maximum(lib.gene[1:], lib.gene[:-1])])
    for both, times in ((np.zeros(free.size, bool), 1.0), (free & (gene == 30), 4.0)):
        strands = plus, minus, free, both, *of_the_library
        read = lib.read(**args, strands=strands).efficiency_region
        np.testing.assert_allclose(np.log2(read[at] / np.median(read[like]) / times), 0.0, atol=0.5)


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


def test_an_exon_that_shows_no_gdna_does_not_count(monkeypatch):
    """An exon to which no gDNA is assigned has next to nothing to explain. Its strands hardly count for the share,
    however strong their evidence against the other strand's RNA there."""
    lib = _bare()
    across, on = _on_every_so_many_exons(lib, 9)
    args = _with_the_other_strands_rna(lib, across, 0.004, 3)
    empty = np.zeros(across.size, bool)
    empty[np.flatnonzero(lib.exon & ~on)[::2]] = True
    for name in ("count", "error"):
        args[name] = np.where(empty, 0.0, args[name])
    evidence = other_strand_evidence(*args["strands"][:5])
    shares = []
    for given in (-6.0, 0.0, 6.0):
        handed = np.where(empty, given, evidence)
        monkeypatch.setattr(CE, "other_strand_evidence", lambda *_: handed)
        shares.append(_share_of(lib, args, monkeypatch))
    assert min(shares) > 0.8 and np.ptp(shares) < 0.02


def test_the_other_strands_rna_on_introns_is_no_evidence_on_the_exons(partial, monkeypatch):
    """A captured library whose introns hold RNA of the other strand, and its exons none. What is estimated is how many
    of the exons that look captured hold it, so the introns do not count."""
    lib, _, _, _ = partial
    n = lib.n_regions
    intron = (lib.signature != 0) & ~lib.exon
    across = 60.0 * np.concatenate([intron, np.zeros(n - 1, bool)])
    args = _with_the_other_strands_rna(lib, across, 4e-4, 5)
    assert _share_of(lib, args, monkeypatch) < 0.01


def test_a_gene_is_the_exons_that_touch_or_a_junction_joins():
    """Three exons of one gene, joined in a row by two junctions, two exons that touch, and one alone, between introns
    and intergenic regions. A boundary belongs to the exon beside it."""
    layout = [(True, 200), (False, 300), (True, 200), (False, 300), (True, 200)]
    lib = library([(layout, []), ([(True, 200), (True, 90)], []), ([(True, 400)], [])])
    exon, n = lib.exon, lib.n_regions
    lo = np.arange(n - 1)
    label = CE._genes(exon, lo, lo + 1, lib.junctions())
    assert lib.junctions()[0].size == 2
    own = [set(label[:n][exon & (lib.gene == g)].tolist()) for g in range(3)]
    assert [len(labels) for labels in own] == [1, 1, 1] and len(set.union(*own)) == 3
    for cut in np.flatnonzero(exon[:-1] | exon[1:]):
        beside = cut if exon[cut] else cut + 1
        assert label[n + cut] == label[beside]


def test_what_one_gene_shows_alone_sets_no_level():
    """The level is a median over genes. In a library with one captured gene there is nothing to take it over, and the
    saturated level is the one that the captured places were fitted to. The gene itself is read as it is beside a second
    one."""
    gene = [(True, 600), (False, 900), (True, 600), (False, 900), (True, 600)]
    probes = tile(0, 600) + tile(3000, 600)
    for captured in (1, 2):
        lib = library([(gene, probes)] * captured + [(gene, [])] * 100)
        reading, truth = lib.read(lib.draw(0.004, 5)), lib.truth()
        probed = _objects(lib, lib.exon) & (truth > 100.0)
        assert probed.sum() == 2 * captured
        assert np.abs(_doublings(reading, truth, probed)).max() < 0.5
        fitted = 1.0 + reading.places.level
        assert (reading.saturation == pytest.approx(fitted, rel=1e-12)) == (captured == 1)


@pytest.mark.parametrize("genes", [3, 10])
def test_a_panel_of_a_few_genes_is_read(genes):
    """A panel of a few genes among two hundred that holds three fifths of the library's RNA, near half of that in one
    gene, is read at its own level."""
    pieces = [(True, 600), (False, 900), (True, 400)]
    probed = tile(0, 600) + tile(1500, 400)
    lib = library([(pieces, probed if g % (200 // genes) == 0 else []) for g in range(200)])
    count, truth = lib.draw(0.002, 7), lib.truth()
    caught = lib.exon & (truth[: lib.n_regions] > 1.0)
    largest = caught & (lib.gene == 0)
    rna = 3e5 * (0.4 * (lib.exon & ~caught) / (lib.exon & ~caught).sum())
    rna += 3e5 * (
        0.27 * largest / largest.sum() + 0.33 * (caught & ~largest) / (caught & ~largest).sum()
    )
    reading = lib.read(count, rna=rna)
    assert np.abs(_doublings(reading, truth, _objects(lib, caught))).max() < 0.7
    assert reading.saturation == pytest.approx(np.median(truth[: lib.n_regions][caught]), rel=0.5)


def test_the_rna_of_exons_shorter_than_a_fragment_sets_the_saturated_level():
    """Genes of 60-base exons, each probed whole. No fragment lies inside an exon: the RNA is spliced, and the gDNA that
    shows the capture crosses the exons' edges. The level is that of the edges."""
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
    edges = reading.efficiency_boundary[lib.exon[1:] | lib.exon[:-1]]
    assert edges.min() > 100.0 and reading.saturation == pytest.approx(np.median(edges), rel=0.02)


def test_the_introns_rna_does_not_move_the_saturated_level(partial):
    """The level is the exons' RNA's: ten times as much on the introns leaves it as it was, and every reading too."""
    lib, _, count, reading = partial
    nascent = 10.0 * lib.rna().sum() * lib.intron / lib.intron.sum()
    more = lib.read(count, rna=lib.rna() + nascent)
    assert more.saturation == reading.saturation
    np.testing.assert_array_equal(efficiency(more), efficiency(reading))


def _that_keeps_its_strands(count: np.ndarray, lib: Library) -> tuple:
    """The strands of a library that keeps them, whose gDNA lies on both alike."""
    inside = lib.signature != 0
    free = np.concatenate([inside, inside[1:] & inside[:-1]])
    up = np.ceil(count / 2.0)
    return up, count - up, free, np.zeros(free.size, bool), 0.99, 0.0


def test_the_numbers_are_fitted_to_the_assigned_counts_where_the_strands_are_informative(partial):
    """In a library without strands a count under RNA is no measurement, and its error shows that: with the counts known
    exactly and to a log error of 2, each fit's numbers make them far likelier at its own error than the other fit's do.
    In one that keeps its strands the counts are fitted in full as they are assigned, whatever the error."""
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
    """A panel may lie on exons shorter than its fragments, and nearly all of their RNA is then spliced or across an
    edge. The saturated level is that RNA's, so every fragment of it is handed over, and once."""
    module = importlib.import_module("rigel.calibration.calibrate")
    handed, read = {}, module.fit_capture_reading

    def reader(*args, **given):
        handed.update(given)
        return read(*args, **given)

    monkeypatch.setattr(module, "fit_capture_reading", reader)
    # whatever its few genes show
    monkeypatch.setattr(module, "_exons_raised", lambda *_: 1.0)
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
def test_calibrate_hands_the_reader_the_strand_counts(monkeypatch, kappa, own_rates):
    """Every object's two columns and the strand its annotation admits, each on its own object, and the library's sense
    fraction with how far off it may be at one place: as far as the junctions show it to scatter, and as their fragments
    leave it unknown. So it is at any strandedness, and one half where the library keeps no strand."""
    module = importlib.import_module("rigel.calibration.calibrate")
    handed, read = {}, module.fit_capture_reading

    def reader(*args, **given):
        handed.update(given)
        return read(*args, **given)

    monkeypatch.setattr(module, "fit_capture_reading", reader)
    # whatever its few genes show
    monkeypatch.setattr(module, "_exons_raised", lambda *_: 1.0)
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
    *handed_over, sense, off = handed["strands"]
    want = plus, minus, np.concatenate([gene, gene[lo] & gene[hi]]), np.zeros(plus.size)
    for x, y in zip(handed_over, want, strict=True):
        np.testing.assert_array_equal(x, y)
    assert sense == result.rna_sense_frac
    if kappa == 0.5:
        assert sense == 0.5
        return
    strand_model = args["strand_model"]
    assert sense == pytest.approx(kappa, abs=0.01)
    assert off == module.fit_strand_balance(strand_model).spread > strand_model.strand_scatter
    if own_rates:
        assert strand_model.strand_scatter == pytest.approx(np.sqrt(1e-3 * 0.999 / 201.0), rel=0.3)


def test_a_fragment_that_fits_several_places_sets_no_level(monkeypatch):
    """A fragment of a gene with copies was laid on one of them by a draw, and shows nothing of how that one was
    captured. The reader is handed the RNA that fits one place, on every kind of object."""
    module = importlib.import_module("rigel.calibration.calibrate")
    handed, read = [], module.fit_capture_reading

    def reader(*args, **given):
        handed.append(
            {where: given[f"rna_{where}"] for where in ("region", "boundary", "junction")}
        )
        return read(*args, **given)

    monkeypatch.setattr(module, "fit_capture_reading", reader)
    # held here: whether the boundaries are raised is read on the same fragments, which the next test shows
    monkeypatch.setattr(module, "_exons_raised", lambda *_: 0.5)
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
    # nothing else of the calibration depends on how a fragment came to lie where it does, to the last bit
    np.testing.assert_array_equal(results[0].count_gdna_region, results[1].count_gdna_region)


def test_a_fragment_that_fits_several_places_raises_no_exon(monkeypatch):
    """Whether exons hold more gDNA than their introns is read on the fragments that fit one place alone, of the regions as
    of the boundaries. One that fits several was laid there by a draw. The next step already reads all
    fragments, wherever they were laid."""
    module = importlib.import_module("rigel.calibration.calibrate")
    read, raised, lock = {}, module._exons_raised, module._lock_by_count

    def spied(chain, geometry, *rest):
        read["chain"], read["raised"] = chain, geometry.unspliced_count
        return raised(chain, geometry, *rest)

    def locked(statics, geometry, *rest):
        read["all"] = geometry.unspliced_count
        return lock(statics, geometry, *rest)

    monkeypatch.setattr(module, "_exons_raised", spied)
    monkeypatch.setattr(module, "_lock_by_count", locked)
    args, rng = _captured_payload(0.99, capture_on=True), np.random.default_rng(0)
    payload = args["payload"]
    one_place = OnePlaceShares(
        region_contained_count=rng.random(payload.n_regions),
        boundary_unspliced_mass=rng.random(payload.n_boundaries),
        boundary_spliced_mass=rng.random(payload.n_boundaries),
        sj_mass=rng.random(payload.n_sj),
    )
    module.calibrate(**args | {"payload": dataclasses.replace(payload, one_place=one_place)})
    chain, share = read["chain"], np.empty(read["all"].shape[0])
    at_region = np.asarray(chain.kind) == REGION
    share[at_region] = one_place.region_contained_count[chain.obj_idx[at_region]]
    share[~at_region] = one_place.boundary_unspliced_mass[chain.obj_idx[~at_region]]
    assert (read["all"].sum(axis=1)[~at_region] > 0.0).any()
    np.testing.assert_allclose(read["raised"], read["all"] * share[:, None], rtol=1e-12)


@pytest.mark.parametrize("spliced_genes", [0, 1, 2])
def test_capture_is_read_without_a_single_junction(spliced_genes):
    """Half of 200 genes are probed, and the gDNA shows it. No gene has a junction, or one or two have, and the captured
    exons read near their truth all the same: the readings are the gDNA's, and no spliced RNA has to support them."""
    one, three = [(True, 900)], [(True, 900), (False, 900)] * 2 + [(True, 900)]
    all_three = tile(0, 900) + tile(1800, 900) + tile(3600, 900)
    genes = [(one, tile(0, 900) if g % 2 else []) for g in range(200)]
    lib = library(genes + [(three, all_three)] * spliced_genes)
    assert lib.junctions()[0].size == 2 * spliced_genes
    reading, truth = lib.read(lib.draw(0.002, 3)), lib.truth()
    probed = _objects(lib, lib.exon) & (truth > 100.0)
    assert np.abs(_doublings(reading, truth, probed)).max() < 0.7
    assert np.mean(reading.efficiency_region[lib.exon & ~probed[: lib.n_regions]] == 1.0) > 0.98


@pytest.mark.parametrize("strays", [0, 1, 5])
def test_a_captured_library_of_gdna_alone_is_read_whatever_is_assigned_to_rna(strays):
    """With no RNA to estimate the strands from the solve assigns all that lies on some captured exons to RNA. The
    others read near their truth all the same, with no spliced fragment at any junction or with one stray at each of a
    few that no probe holds."""
    pieces = [(True, 400), (False, 900), (True, 400)]
    probes = tile(0, 400) + tile(1300, 400)
    lib = library([(pieces, probes if g % 2 else []) for g in range(200)])
    n, count, truth = lib.n_regions, lib.draw(0.002, 3), lib.truth()
    masked = lib.exon & (truth[:n] > 1.0) & (lib.gene % 8 == 1)
    rna, spliced = np.where(masked, count[:n], 0.0), np.zeros(lib.junctions()[0].size)
    assert masked.sum() == 50 and rna.sum() > 1000.0
    count[:n][masked], spliced[2 * np.arange(strays)] = 0.0, 1.0
    reading = lib.read(count, rna=rna, rna_junction=spliced)
    seen = np.flatnonzero(lib.exon & (truth[:n] > 1.0) & ~masked)
    assert np.abs(_doublings(reading, truth, seen)).max() < 1.0


def test_a_panel_of_two_genes_in_much_gdna_is_read():
    """Two of 200 genes are probed, and the gDNA stands some twenty times above the background there. It is plentiful, and
    most of what lies on exons lies on the other genes'. That shows that the panel is small, and not that there is
    none: the two genes read near their truth."""
    pieces = [(True, 400), (False, 900), (True, 400)]
    weak = [(at, 0.15) for at in tile(0, 400) + tile(1300, 400)]
    lib = library([(pieces, weak if g % 80 == 40 else []) for g in range(200)])
    n, count, truth = lib.n_regions, lib.draw(0.3, 3), lib.truth()
    probed = lib.exon & (truth[:n] > 1.0)
    assert probed.sum() == 4 and count[:n][lib.exon & ~probed].sum() > 2.0 * count[:n][probed].sum()
    reading = lib.read(count, rna=np.where(probed, 90.0, 1.0) * lib.exon)
    assert np.abs(_doublings(reading, truth, np.flatnonzero(probed))).max() < 0.5


def test_the_uncaptured_rate_is_the_one_it_is_handed(partial):
    """The background is the solve's own law. The reader does not fit a second one where it was given one."""
    lib, _truth, count, _reading = partial
    law = lib.background(count)
    twice = dataclasses.replace(law, log_rate=law.log_rate + math.log(2.0))
    assert lib.read(count, background=twice).background_rate == math.exp(twice.log_rate)


def test_little_gdna_does_not_temper_a_captured_librarys_reading(partial):
    """At a gDNA fragment every fifty thousand bases the captured exons still hold a few fragments each. That is enough to
    see that they were captured several hundredfold, as a library two hundred times as deep shows."""
    lib, _, _, deep = partial
    for seed in range(4):
        count = lib.draw(2e-5, seed)
        assert count.sum() < 2000.0
        assert 0.3 < lib.read(count).saturation / deep.saturation < 3.0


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
    # of two genes the one with more of the RNA is scaled to the other's, so half of the weight ends exactly at the lower
    # reading: that one, and never by the rounding of the sums the other
    rng = np.random.default_rng(0)
    for _ in range(500):
        gene = np.repeat([0, 1], rng.integers(2, 12, 2))
        held = rng.lognormal(0.0, 2.0, gene.size)
        assert CE._saturated_level(np.where(gene == 0, 3.0, 5.0), held, gene) == 3.0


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
    """Calibration assigns to gDNA a share of what it observed, so a gDNA count above the unspliced fragments it was
    split from is inconsistent: the pair is unresolved, and the pair beside it is untouched."""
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
    """An object whose uncertainty is not finite is rejected: nothing is estimated from it and it reads 1. A rejected
    intron holding ten million fragments, none or half of them assigned to gDNA, and a rejected exon holding a thousand
    or a billion fragments of RNA leave every published number where it was."""
    lib, truth, count, _ = partial
    n = lib.n_regions
    intron = np.flatnonzero(lib.intron & (lib.length > 500))[0]
    exon = np.flatnonzero(lib.exon & (truth[:n] == 1.0) & (lib.length > 200))[0]
    error = np.zeros(count.size)
    error[[intron, exon]] = np.inf

    def read(intron_gdna: float, exon_rna: float) -> CaptureReading:
        k, rna = count.copy(), lib.rna()
        k[intron], rna[intron] = intron_gdna, 1.0e7 - intron_gdna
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
    climbs that all move it after the first can stay on one in the shallow. Held and let go in turn, the fit ends at the
    probe's own length, but for one draw in fifty."""
    exons = [(True, 200), (False, 900)]
    probes = [p for at in (0, 1100, 2200) for p in tile(at, 200)]
    lib = library([((exons * 3)[:-1], probes if g % 10 else []) for g in range(80)])
    baits = np.array([lib.read(lib.draw(rate, seed)).places.bait for seed in seeds])
    assert np.sum(np.abs(baits - PROBE) > 1.0) <= len(seeds) // 5, baits


@pytest.mark.parametrize("seed", [4, 8, 19, 31])
def test_the_fit_ends_at_the_highest_peak(seed, monkeypatch):
    """A library with no capture, two of whose exons were amplified. A few places captured much and all of them captured
    a little make the same excess, and each is a peak of the likelihood. A climb from the level half of the excess lies
    above ends two units of log-likelihood or more below the other in one draw in four, these among them. No start of a
    grid climbs higher than the fit ends."""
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
    make a rule of it. One exon with more gDNA than its probes explain is then all but impossible, and the likelihood
    falls off steeply there. Kept one object short of the rule, the climb allows for the exception and goes on to the
    top."""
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

        def loglik(self, theta, assigned):
            value, gradient = self._evidence.loglik(theta, assigned)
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


def test_a_low_loss_fit_is_invariant_to_ulp_perturbations(tmp_path, monkeypatch):
    """On a sparse low-loss library (``f ≈ 0.034 << 1``, matching the ``many_loci_10genes`` scenario),
    ``±1e-15`` perturbations of the input counts must converge to the same MLE rather than bifurcating
    between a mid-ridge iterate and the peak."""
    from rigel.config import BamScanConfig, EMConfig, PipelineConfig
    from rigel.pipeline import run_pipeline
    from rigel.sim import ReadSimConfig, Scenario

    sc = Scenario("cap_perturb", genome_length=60000, seed=42, work_dir=tmp_path / "cap_perturb")
    for i in range(10):
        base = 1000 + i * 5000
        strand = "+" if i % 2 == 0 else "-"
        if i % 3 == 0:
            exons = [(base, base + 600)]
        elif i % 3 == 1:
            exons = [(base, base + 300), (base + 700, base + 1000)]
        else:
            exons = [(base, base + 200), (base + 500, base + 700), (base + 1100, base + 1300)]
        sc.add_gene(
            f"g{i + 1}", strand, [{"t_id": f"t{i + 1}", "exons": exons, "abundance": 15 + i * 8}]
        )
    sim_cfg = ReadSimConfig(
        frag_mean=200,
        frag_std=30,
        frag_min=80,
        frag_max=450,
        read_length=100,
        strand_specificity=1.0,
        seed=42,
    )
    res = sc.build_oracle(n_fragments=1000, sim_config=sim_cfg)
    pe_args, fp_args = [], []
    orig_pe, orig_fp = CE.PlaceEvidence, CE._fit_places
    monkeypatch.setattr(CE, "PlaceEvidence", lambda *a: pe_args.append(a) or orig_pe(*a))
    monkeypatch.setattr(CE, "_fit_places", lambda *a: fp_args.append(a) or orig_fp(*a))
    try:
        run_pipeline(
            res.bam_path,
            res.index,
            config=PipelineConfig(
                em=EMConfig(seed=42, assignment_mode="fractional", n_threads=1),
                scan=BamScanConfig(sj_strand_tag="auto"),
            ),
        )
    finally:
        sc.cleanup()

    places, _, k, mean, w, in_full = fp_args[-1]
    _, _, _, error, _, spread, departure = pe_args[0]
    fits = []
    for eps in (-1e-15, -5e-16, 0.0, 5e-16, 1e-15):
        kp = k * (1.0 + eps)
        ev = orig_pe(places, kp, mean, error, w, spread, departure)
        fits.append(orig_fp(places, ev, kp, mean, w, in_full))

    xs = np.array([f.x for f in fits])
    fs = np.array([f.fun for f in fits])
    assert 0.0 < fs.max() < 0.1
    assert np.ptp(xs, axis=0).max() < 1e-6
    assert np.ptp(fs) < 1e-12


def test_climb_rescales_sparse_low_loss_objectives_and_returns_unscaled_fun():
    """When ``0 < f0 < 1``, ``_climb`` rescales ``(val, grad)`` by ``1/f0`` inside L-BFGS-B so
    L-BFGS-B's ``max(|f|, 1.0)`` floor does not stall sparse whole-genome fits (``f ~ 1e-5``),
    while always returning the exact unscaled ``fit.fun`` and preserving ``NaN``/non-positive handling."""
    # 1. Synthetic ill-conditioned 6-D objective with f ~ 1e-5 (unscaled ftol=1e-12 stalls on x[-1] with error 0.35)
    x_star = np.array([1.2, 0.35, 0.6, 0.25, -0.8, 0.4])
    curv = np.array([1.0, 1e-3, 1e-2, 5e-3, 2e-2, 1e-3])
    base_f = 1e-5

    def tiny_loss(theta: np.ndarray) -> tuple[float, np.ndarray]:
        d = theta - x_star
        return base_f * (1.0 + float(np.sum(curv * d * d))), base_f * (2.0 * curv * d)

    x0 = np.array([0.0, 0.9, 0.1, 0.8, -0.1, 0.05])
    bounds = [(-5.0, 5.0), (1e-8, 1.0), (0.0, 1.0), (1e-4, 1.0 - 1e-4), (-5.0, -1e-4), (0.01, 1.0)]
    fit = CE._climb(tiny_loss, x0, bounds)
    expected_val, expected_grad = tiny_loss(fit.x)
    assert fit.fun == expected_val
    np.testing.assert_array_equal(fit.jac, expected_grad)
    assert np.max(np.abs(fit.x - x_star)) < 1e-4
    assert fit.fun - base_f < 1e-15

    # 2. Sparse real PlaceEvidence where n >> excess so f ~ 3e-5: rescaling beats unscaled convergence clearly
    pieces = [(True, 250), (False, 700), (True, 250)]
    sparse_lib = library([(pieces, [])] * 600)
    S, w = sparse_lib.opportunity()
    places = _places(sparse_lib)
    mean = 1e-9 * S
    k = np.zeros_like(S)
    k[np.flatnonzero(sparse_lib.exon)[:2]] = [0.002, 0.004]
    ev = PlaceEvidence(places, k, mean, np.zeros_like(S), w, 0.5, 0.01)
    sparse_fit = CE._fit_places(places, ev, k, mean, w, 1.0)
    on = (places.target_share(1.0)[0] > 0.0) & (mean > 0.0)
    n = max(float(w[on].sum()), 1.0)
    exact_fun = -ev.loglik(sparse_fit.x, 1.0)[0] / n
    assert 1e-6 < sparse_fit.fun < 1e-4
    assert sparse_fit.fun == exact_fun
    assert sparse_fit.x[-1] * LENGTHS.max() > 100.0

    # 3. Non-finite (NaN / +inf) and non-positive starting losses keep scale = 1.0 and terminate cleanly
    nan_fit = CE._climb(lambda t: (math.nan, np.zeros_like(t)), x0, bounds)
    assert math.isnan(nan_fit.fun)
    inf_fit = CE._climb(lambda t: (math.inf, np.zeros_like(t)), x0, bounds)
    assert math.isinf(inf_fit.fun)
    zero_fit = CE._climb(lambda t: (0.0, np.zeros_like(t)), x0, bounds)
    assert zero_fit.fun == 0.0 and zero_fit.nit == 0
    neg_fit = CE._climb(
        lambda t: (-2.0 + float(np.sum((t - x_star) ** 2)), 2.0 * (t - x_star)), x0, bounds
    )
    assert neg_fit.fun == pytest.approx(-2.0, abs=1e-12)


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
    """The fit stops at its step budget when its tolerance is not yet met, and the log warns of it. At the shipped
    budget the same library converges without a warning."""
    lib, _, count, _ = partial
    logger = "rigel.calibration.capture_efficiency"
    with caplog.at_level(logging.WARNING, logger=logger):
        assert lib.read(count).places.n_steps > 4 and not caplog.records
    monkeypatch.setattr(CE, "CONSTANTS", replaced(CONSTANTS, "landscape.capture_fit_max_steps", 2))
    with caplog.at_level(logging.WARNING, logger=logger):
        assert lib.read(count).places.n_steps == 2
    assert "the fit of the captured places stopped short" in caplog.text


def test_no_result_depends_on_the_threads():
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


def test_calibrate_publishes_the_capture_reading_on_an_intergenic_free_reference(
    caplog, monkeypatch
):
    """A reference with zero intergenic regions publishes ``gdna_bulk_density=None`` while still reading capture, and
    the result's capture fields are the reading ``CalibrationDiagnostics.capture_reading`` holds."""
    import pandas as pd
    from _synthetic import make_strand_models

    from rigel.calibration import calibrate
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

    # whatever its few genes show
    module = importlib.import_module("rigel.calibration.calibrate")
    monkeypatch.setattr(module, "_exons_raised", lambda *_: 1.0)
    n_reg = 40
    n_bnd = n_reg - 1
    # genes of two exons: 1 with 3, 5 with 7, and so on
    source = np.arange(1, n_reg - 2, 4)
    spliced = np.full(source.size, 50, dtype=np.uint32)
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
        ref_sj_offsets=np.array([0, source.size], dtype=np.int64),
        region_contained_count=contained,
        region_start_count=contained.copy(),
        boundary_unspliced_count=np.zeros((n_bnd, 2), dtype=np.uint32),
        boundary_unspliced_inv_length_sum=np.zeros(n_bnd, dtype=np.float64),
        boundary_unspliced_mass=np.zeros(n_bnd, dtype=np.float64),
        boundary_spliced_count=np.zeros((n_bnd, 2), dtype=np.uint32),
        boundary_spliced_mass=np.zeros(n_bnd, dtype=np.float64),
        sj_count=np.column_stack([spliced, 0 * spliced]),
        sj_inv_length_sum=spliced / 200.0,
        sj_mass=np.column_stack([spliced, 0 * spliced]).astype(np.float64),
        pool_lengths=np.zeros((N_FRAGMENT_POOLS, 201), dtype=np.int64),
        intergenic_fragments=np.zeros((0, 3), dtype=np.int32),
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
    sj = SpliceJunctionGeometry(
        src_region=source,
        dst_region=source + 2,
        strand=np.full(source.size, int(Strand.POS), dtype=np.int8),
        reach_lo=np.full(source.size, float(reg_len)),
        reach_hi=np.full(source.size, float(reg_len)),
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
            sj=sj,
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


def _captured_payload(
    strand_frac: float,
    capture_on: bool,
    *,
    silent: bool = False,
    n_spliced: int = 200,
    genes: int = 20,
) -> dict:
    """``calibrate``'s arguments for a library of ``genes`` of two exons, each at fifty times its gDNA where captured, on
    the background of 20 intergenic regions and of one before each gene. ``silent``: every other gene holds no RNA.
    ``n_spliced`` fragments show the strand rate."""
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
    n_genic = 4 * genes
    n_reg = n_ig + n_genic
    n_bnd = n_reg - 1
    reg_len = 2000
    sigs = np.array(
        [0] * n_ig + [0, BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS] * genes,
        dtype=np.uint8,
    )
    expressed = np.ones(n_reg)
    if silent:
        expressed[n_ig:] = np.arange(n_genic) // 4 % 2 == 0
    # one gDNA density off the captured exons, on the boundaries too: 40 fragments to 1801 starts, 4 to 199
    g_cnt = np.where(sigs == BIT_EXON_POS, 2000.0 if capture_on else 40.0, 40.0)
    rna_cnt = np.where(sigs == BIT_EXON_POS, 4000.0 * expressed, 0.0)
    c_pos = np.round(0.5 * g_cnt + strand_frac * rna_cnt).astype(np.uint32)
    c_neg = np.round(0.5 * g_cnt + (1.0 - strand_frac) * rna_cnt).astype(np.uint32)
    contained = np.column_stack([c_pos, c_neg])
    bounds = np.arange(0, (n_reg + 1) * reg_len, reg_len, dtype=np.int64)
    # an expressed gene's junction certifies RNA even when unstranded: 199 starts at the density of its exons' 1801
    exons = np.flatnonzero(sigs == BIT_EXON_POS)
    n_sj, crossing = exons.size // 2, 442.0 * expressed[exons[::2]]
    sj_pos = np.round(strand_frac * crossing).astype(np.uint32)
    sj_neg = np.round((1.0 - strand_frac) * crossing).astype(np.uint32)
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
        sj_inv_length_sum=crossing / 200.0,
        sj_mass=crossing,
        pool_lengths=np.zeros((N_FRAGMENT_POOLS, 201), dtype=np.int64),
        intergenic_fragments=np.zeros((0, 3), dtype=np.int32),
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
        strand_model=make_strand_models(strand_frac, n_spliced),
        gdna_fl_pmf=pmf,
        rna_fl_pmf=spike_pmf(),
        config=CalibrationConfig(calib_refit_iters=2),
        sj=sj_geom,
        boundary_flags=flags[:n_bnd],
    )


def test_a_library_without_strands_is_read_as_captured_as_far_as_its_exons_show_it():
    """A captured library's exons are read as captured, with strands and without: without, the ends of its unexpressed
    exons show that the readings are measurements. An uncaptured library without strands is read at 1."""
    from rigel.calibration import calibrate

    for strand_frac, capture_on in ((0.5, True), (0.99, True), (0.5, False)):
        res = calibrate(**_captured_payload(strand_frac, capture_on, silent=True, genes=40))
        assert (res.exons_raised > 0.5) == capture_on
        assert (res.strand_information > 0.5) == (strand_frac > 0.9)
        exon = _captured_payload(0.5, True, genes=40)["region_arrays"].signature == BIT_EXON_POS
        if capture_on:
            assert res.readings_trusted > 0.8
            assert np.median(res.gdna_capture_efficiency_region[exon]) > 20.0
        else:
            assert res.readings_trusted < 0.2


@pytest.mark.parametrize("chance", [0.0, 0.3, 1.0])
@pytest.mark.parametrize("kappa", [0.5, 0.75, 0.9, 0.01])
def test_calibrate_states_how_far_the_readings_are_trusted_and_takes_them_in_full(
    monkeypatch, kappa, chance
):
    """A strand measures the gDNA under RNA as far as it keeps its information: ``4(κ − ½)²``, less what a thousand
    junctions leave open of one place's rate. For the rest a reading is trusted at the chance that the exons are raised.
    The result states that trust and that chance as they are, for what the RNA shows is weighed by them later. The readings
    are taken in full however far they are trusted: a library with half of its strands' information or less was captured
    as strongly as another, and the RNA may show capture where the exons show none."""
    module = importlib.import_module("rigel.calibration.calibrate")
    monkeypatch.setattr(module, "_exons_raised", lambda *_: chance)
    args = _captured_payload(kappa, capture_on=True, n_spliced=1_000_000)
    result = module.calibrate(**args)
    kept = result.strand_information
    assert 0.0 <= 4.0 * (kappa - 0.5) ** 2 - kept < 0.04
    assert result.readings_trusted == pytest.approx(kept + (1.0 - kept) * chance, abs=1e-12)
    assert result.exons_raised == chance
    assert result.gdna_capture_weight == 1.0
    exon = args["region_arrays"].signature == BIT_EXON_POS
    raised = np.median(result.gdna_capture_efficiency_region[exon])
    assert kappa == 0.5 or raised > 20.0


def test_the_trust_in_the_readings_has_no_step():
    """As a library keeps more of its strands, and as the boundaries of its exons show capture better, the readings are
    trusted further, and never by a jump. Without strands the trust is that chance alone, and a library that keeps them
    all needs no other evidence."""
    from rigel.calibration.strand_balance import StrandBalance

    module = importlib.import_module("rigel.calibration.calibrate")
    weigh = module._SweepInputs.capture_weight.fget
    rates, chances = np.linspace(0.5, 0.9999, 1001), np.linspace(0.0, 1.0, 101)
    for n, scatter in ((1_000, 0.05), (10**6, 0.0)):
        strands = [StrandBalance(rate, n, False, scatter) for rate in rates]
        weight = np.array(
            [[weigh(SimpleNamespace(strand=s, exons_raised=c)) for c in chances] for s in strands]
        )
        np.testing.assert_allclose(weight[0], chances, atol=1e-12)
        assert 0.7 < weight[-1].min() and weight.max() <= 1.0
        for axis, most in ((0, 0.005), (1, 0.011)):
            step = np.diff(weight, axis=axis)
            assert step.min() > -1e-12 and step.max() < most
        other = StrandBalance(1.0 - rates[700], n, False, scatter)
        assert weigh(SimpleNamespace(strand=other, exons_raised=0.3)) == pytest.approx(
            weigh(SimpleNamespace(strand=strands[700], exons_raised=0.3)), rel=1e-9
        )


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


def test_strand_errors_that_vary_from_place_to_place_are_allowed_for(monkeypatch):
    """In real libraries the share of RNA that reads on the wrong strand differs from place to place. The solve takes
    one rate for all, so an abundant exon above it holds gDNA that is RNA, and that looks like capture. The junctions
    show how far the rates scatter, and the reader weighs each count by it: in six uncaptured libraries the exon that
    reads highest reads little more than half as high as if every exon were taken to have the library's rate. Exons
    captured some fifty times read at that level."""
    module = importlib.import_module("rigel.calibration.calibrate")
    # whatever its few genes show
    monkeypatch.setattr(module, "_exons_raised", lambda *_: 1.0)
    fit = module.fit_strand_balance

    def read(captured, seed):
        library = _captured_payload(0.999, captured)
        return module.calibrate(**_with_own_strand_rates(library, 1e-3, 200.0, seed))

    def highest():
        return np.mean([read(False, s).gdna_capture_efficiency_region.max() for s in range(6)])

    weighed, captured = highest(), read(True, 0)
    monkeypatch.setattr(
        module, "fit_strand_balance", lambda model: dataclasses.replace(fit(model), scatter=0.0)
    )
    assert weighed < 0.7 * highest()
    assert captured.gdna_capture_weight > 0.98
    assert 40.0 < captured.gdna_capture_saturation < 60.0


@pytest.mark.parametrize("kept", [0.6, 0.7, 0.8, 0.9])
def test_strands_kept_in_part_show_the_gdna_of_a_small_library(kept):
    """The same uncaptured library where one read in ten to four in ten lie on the wrong strand, everywhere alike. Its
    regions hold 4,000 fragments of gDNA, spread evenly. They are few, so without strands the density leaves a third of
    the two million fragments of RNA to gDNA. Its strands leave less than a hundredth of them there, at any of these rates.

    The exons have a gDNA law of their own as far as the strands keep their information, and it learns from what the
    strands could not rule out. But it is weighed against all exons, known or not. So at seven strands in ten and more no
    more than a third too much is assigned, and at six in ten up to three times what is there."""
    from rigel.calibration import calibrate

    for seed in range(3):
        library = _with_own_strand_rates(_captured_payload(kept, False), 1.0 - kept, 1e6, seed)
        total = library["payload"].region_contained_count.sum()
        gdna = calibrate(**library).count_gdna_region.sum()
        assert 0.9 * 4000.0 < gdna < 4000.0 + 0.01 * (total - 4000.0)
        assert gdna < 4000.0 * (4.0 / 3.0 if kept > 0.6 else 3.0)


def test_the_reader_is_handed_the_law_as_the_intergenic_pool_was_fitted(monkeypatch):
    """The introns read the background at the departure their strands measure, which can be nearly all of them. The
    reader needs the law of intergenic regions, so it is handed the pool's own."""
    from rigel.calibration.intron_departure import DepartureFit

    module = importlib.import_module("rigel.calibration.calibrate")
    monkeypatch.setattr(module, "_departure", lambda *_args, **_kw: DepartureFit(0.9, 1, 12.0))
    handed, read = {}, module.fit_capture_reading

    def reader(*args, **given):
        handed.update(given)
        return read(*args, **given)

    monkeypatch.setattr(module, "fit_capture_reading", reader)
    # whatever its few genes show
    monkeypatch.setattr(module, "_exons_raised", lambda *_: 1.0)
    diagnostics = CalibrationDiagnostics()
    module.calibrate(**_captured_payload(0.99, capture_on=True), diagnostics=diagnostics)
    setting = CalibrationConfig().intron_departure_prior
    assert diagnostics.background.departure == 0.9
    assert handed["background"] == dataclasses.replace(diagnostics.background, departure=setting)


def test_where_no_object_is_read_above_1_the_library_is_published_without_capture():
    """Whatever the readings are trusted at. Where chance leaves none of them above 1 the library is published as one
    without capture: its weight is 0 and its saturated level 1."""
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


def test_how_many_hold_the_other_strands_rna_is_estimated_from_those_that_look_captured(
    monkeypatch,
):
    """Each exon and each of its edges counts by the chance that it is captured and as far as gDNA is known to lie there
    at all. In a shallow library of genes probed in part many are captured as likely as not, and on many hardly a
    fragment lies."""
    lib = partly_probed(1)
    count, counted, fitted = lib.draw(3e-5, 11), [], CE.other_strand_share
    monkeypatch.setattr(
        CE, "other_strand_share", lambda log_odds, weight, *a: counted.append(weight) or fitted(log_odds, weight, *a)
    )  # fmt: skip
    reading = lib.read(count, strands=_that_keeps_its_strands(count, lib))
    evidence = _evidence(lib, count)
    captured = evidence.posterior(_theta(reading))[0].sum(axis=0)
    shows = -np.expm1(-evidence.known_count())
    on = np.concatenate([lib.exon, lib.exon[:-1] | lib.exon[1:]])
    np.testing.assert_allclose(
        counted[0], np.where(on, captured * shows, 0.0), rtol=1e-6, atol=1e-12
    )
    assert np.sum(on & (captured > 0.1) & (captured < 0.9)) > 50
    assert np.sum(on & (captured > 0.1) & (shows < 0.5)) > 50


def test_the_saturated_level_is_set_by_the_rna_where_gdna_shows():
    """In a shallow library an exon may be read as captured from a part of a fragment, at a level that is hardly its
    own. Its RNA counts for the saturated level by the chance that gDNA lies there at all."""
    pieces = [(True, 200), (False, 900), (True, 400)]
    probes = [(s, 0.2) for s in tile(0, 200)] + tile(1100, 400)
    lib = library([(pieces, probes)] * 300)
    n, count, rna = lib.n_regions, lib.draw(1.5e-5, 3), 1.0 * lib.exon
    reading = lib.read(count, rna=rna, rna_junction=np.zeros(lib.junctions()[0].size))
    evidence, theta = _evidence(lib, count), _theta(reading)
    known, *law = evidence.posterior(theta)
    raised = 1.0 - 1.0 / CE._median_efficiency(known, *law)[:n]
    shows = -np.expm1(-evidence.known_count())[:n]
    alone = CE._median_efficiency(evidence.assigned_chance(theta), *law)[:n]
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
    """The saturated level is the median reading of the RNA that capture is seen to have added, each object read by its
    own count. Where no two genes show any, or where the RNA lies on objects that read 1 by themselves and are captured
    on the evidence of their neighbours, it is the level that the captured places were fitted to."""
    lib, _, count, _ = partial
    monkeypatch.setattr(CE, "_saturated_level", lambda *_: median)
    reading = lib.read(count)
    assert reading.weight == 1.0
    assert reading.saturation == pytest.approx(1.0 + reading.places.level)


def test_the_rna_across_an_exons_edges_sets_the_saturated_level_as_well():
    """A fragment across an edge of a captured exon holds fewer of its bases than one inside it, and is captured less.
    Where all of the RNA lies across such edges the saturated level is theirs, and not the exons' own."""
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
