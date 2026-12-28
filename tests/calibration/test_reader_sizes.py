"""The capture reader on inputs larger, or smaller, than most: sums that are shared out, tables that end, runs of regions
that a fragment reaches across, and a library of one gene."""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
from _probed_library import efficiency, library, tile
from scipy.optimize import brentq
from scipy.special import gammaln, logsumexp
from scipy.stats import betabinom, binom

from rigel._solve_impl.testing import surroundings
from rigel.calibration.other_strand import other_strand_evidence
from rigel.native import CapturePlaces, PlaceEvidence, likeliest_share


@pytest.mark.parametrize("n", [1_000, 200_001])
def test_the_likeliest_share_is_where_its_slope_is_zero_however_many_are_counted(n):
    """A whole genome has hundreds of thousands of links, and their sum is then taken in parts. No object is left out of
    it: the share is the root of the likelihood's slope, with one object certain to follow each law included."""
    rng = np.random.default_rng(n)
    log_odds, weight = rng.normal(-1.0, 3.0, n), rng.random(n)

    def slope(share):
        gain = np.expm1(log_odds)
        return (weight * gain / (1.0 + share * gain)).sum() + 1.0 / share - 1.0 / (1.0 - share)

    want = brentq(slope, 1e-9, 1.0 - 1e-9, xtol=1e-15, rtol=1e-14)
    for threads in (1, 3):
        assert likeliest_share(log_odds, weight, threads) == pytest.approx(want, rel=1e-10)


def test_the_other_strands_evidence_is_an_objects_own_however_many_are_evaluated():
    """Six thousand kinds of object, more than the quadrature takes at a time, have the same evidence evaluated together
    as in tens."""
    own, other = (x.ravel().astype(float) for x in np.mgrid[0:100, 1:61])
    plus = np.ones(own.size, bool)
    whole = other_strand_evidence(own, other, plus, ~plus, 0.98, 2)
    some = np.arange(0, own.size, 97)
    each = [
        other_strand_evidence(own[i], other[i], plus[i], ~plus[i], 0.98)
        for i in np.array_split(some, 7)
    ]
    assert np.unique(whole).size > 4096
    np.testing.assert_allclose(whole[some], np.concatenate(each), rtol=1e-12)


def _by_the_sum(own, other, kappa, sigma, laws):
    """The evidence of an object's strands for its capture, in nats, and the mean number of its fragments that are gDNA
    if it is captured, by the sum over every number that may be. More than a few thousand of them would show."""
    G, x = np.arange(4.0 * other + 1000.0), np.arange(other + 1.0)[:, None]
    rna = own + other - G
    if sigma > 0.0:
        size = kappa * (1.0 - kappa) / sigma**2 - 1.0
        lies = betabinom.logpmf(other - x, rna, kappa * size, (1.0 - kappa) * size)
    else:
        lies = binom.logpmf(other - x, rna, kappa)
    columns = logsumexp(binom.logpmf(x, G, 0.5) + lies, axis=0)
    seen = []
    for mean, extra in laws:
        size = mean * mean / extra
        law = gammaln(G + size) - gammaln(size) - gammaln(G + 1.0)
        seen.append(
            columns + law + size * np.log(size / (size + mean)) + G * np.log(mean / (size + mean))
        )
    return logsumexp(seen[1]) - logsumexp(seen[0]), np.exp(seen[1] - logsumexp(seen[1])) @ G


@pytest.mark.parametrize("sigma", [0.0, 0.001])
def test_a_deep_objects_strands_are_summed_as_a_shallow_ones(sigma):
    """Exons of 65,000 to 66,500 fragments, about where a table of factorials ends, a hundred of them on the wrong
    strand and a hundredth of that captured gDNA's: their evidence changes by hardly anything from one to the next, and
    is what the sum over all that may be gDNA gives."""
    n, kappa, fl = 24, 0.0015, np.eye(201)[200]
    start = np.arange(2 * n + 1) * 5000
    target = np.arange(2 * n + 1) % 2 == 1
    places = CapturePlaces(np.zeros(2 * n + 1, np.int32), start, start + 5000, target, fl)
    exon = np.flatnonzero(target)
    m = 4 * n + 1
    total, other, mean = np.zeros(m), np.zeros(m), np.full(m, 2.0)
    total[exon], other[exon] = np.linspace(65_000, 66_500, n).round(), 100.0
    evidence = PlaceEvidence(places, np.zeros(m), mean, np.zeros(m), np.ones(m), 0.02, 0.01)
    level, spread = 30.0, 0.3
    theta = np.array([np.log(level), spread, 0.5, 0.5, np.log(0.5), 1.0])
    added = level * places.target_share(200.0)[0][exon] * 2.0
    _, strands, gdna, _ = evidence.own_evidence(theta, total, other, np.full(m, kappa), sigma, 0.0)
    want = []
    for i, more in zip(exon, added):
        laws = (2.0, 0.02 * 4.0), (2.0 + more, 0.02 * 4.0 + spread * more**2)
        want.append(_by_the_sum(total[i] - 100.0, 100.0, kappa, sigma, laws))
    log_odds, held = np.array(want).T
    np.testing.assert_allclose(strands[exon], log_odds, atol=0.05)
    np.testing.assert_allclose(gdna[exon], held, rtol=0.01)
    assert np.abs(np.diff(strands[exon])).max() < 0.1


def test_what_a_long_fragment_reaches_is_counted_across_any_number_of_exons():
    """An exon that the annotation cuts at every base, and fragments of 600: one of them reaches past a thousand cuts.
    What surrounds a cut far from either end is the same wherever it lies."""
    n, longest = 3_600, 600
    start = np.arange(n)
    around = surroundings(
        np.zeros(n, np.int32), start, start + 1, np.ones(n, bool), np.eye(longest + 1)[longest],
        np.ones(2 * n - 1),
    )[n:]  # fmt: skip
    inside = around[2 * longest : -2 * longest]
    assert inside.size > longest and inside.min() > 1.0
    np.testing.assert_allclose(inside, inside[0], rtol=1e-5)


@pytest.mark.parametrize("first", [0, 1])
@pytest.mark.parametrize("n_genes", [1, 2])
def test_a_library_whose_first_gene_begins_its_reference(n_genes, first):
    """Genes of forty exons, every other one probed, and a reference that begins with the first exon or before it. The
    readings are gDNA's own, so one gene alone is read as two are, whether they hold RNA or not."""
    gene = [piece for i in range(40) for piece in ((True, 400), (False, 900))][:-1]
    probes = [p for i in range(0, 40, 2) for p in tile(1300 * i, 400)]
    lib = library([(gene, probes)] * n_genes)
    count = lib.draw(0.004, 3)
    if first == 0:
        n = lib.n_regions
        cut = lib.start[1]
        lib = dataclasses.replace(
            lib, signature=lib.signature[1:], start=lib.start[1:] - cut, end=lib.end[1:] - cut,
            gene=lib.gene[1:], probes=lib.probes - cut,
        )  # fmt: skip
        count = np.delete(count, [0, n])
    probed = lib.truth()[: lib.n_regions] > 100.0
    assert probed.sum() == 20 * n_genes
    for rna in (lib.rna(), 0.0 * lib.rna()):
        reading = lib.read(count, rna=rna)
        assert reading.weight == 1.0 and reading.saturation > 100.0
        assert np.all(efficiency(reading)[: lib.n_regions][probed] > 100.0)
