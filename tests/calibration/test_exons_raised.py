"""Whether the exons hold captured gDNA (``calibrate._exons_raised``).

A probe pulls down whole fragments, so the gDNA that a probe on an exon catches reaches out of the exon on both sides. A
fragment that lies wholly in the intron beside it cannot have touched the probe. An exon between two introns is raised if
more fragments cross both of its ends than the introns and the background foretell. No exon is decided on: all of them
together show whether gDNA was captured, by how large a share of them is raised and not by how many are.
"""

from __future__ import annotations

import importlib
from dataclasses import replace

import numpy as np
import pytest
from _synthetic import make_strand_models, make_synthetic_payload, make_synthetic_sj, spike_pmf
from scipy.stats import nbinom

from rigel.calibration.gdna_density import BackgroundLaw, above_background, background_chance
from rigel.calibration.intron_departure import DepartureFit
from rigel.calibration.region_chain import BOUNDARY, REGION, RegionChain
from rigel.calibration.region_geometry import RegionGeometry, RegionStatics
from rigel.calibration.signature import RegionType
from rigel.calibration.strand_balance import fit_strand_balance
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


INTERGENIC, EXON, INTRON = RegionType.INTERGENIC, RegionType.EXON, RegionType.INTRON


class _Genes:
    """``n`` genes of the given parts, 1 kb of intergenic space on either side, every object at the background's one
    fragment and with the same room for either origin. ``ends`` are the boundaries of each gene, in their order along the
    genome, ``parts`` its regions."""

    def __init__(self, n: int, parts=(EXON, INTRON, EXON, INTRON, EXON)):
        types = [INTERGENIC, *(list(parts) + [INTERGENIC]) * n]
        genic = [t != INTERGENIC for t in types]
        self.chain, statics = _make_chain_and_statics(types, genic, [False] * len(types))
        self.region_type = np.asarray(statics.region_type)
        self.geometry = _empty_geometry(self.chain.n_slots)
        self.geometry.eff_gdna[:] = self.geometry.eff_rna[:] = 1000.0
        self.count = np.ones(self.chain.n_slots)
        self.certified = np.zeros(self.chain.n_slots, bool)
        self.expected = (self.region_type == EXON).astype(np.float64)
        kind = np.asarray(self.chain.kind)
        self.ends = np.flatnonzero(kind == BOUNDARY).reshape(n, -1)
        self.parts = np.flatnonzero(kind == REGION)[1:].reshape(n, -1)[:, :-1]
        self.background = BackgroundLaw(
            log_rate=float(np.log(1e-3)),
            size=100.0,
            departure=0.01,
            pooled_rate=1e-3,
            n_objects=n + 1,
            kept=n + 1.0,
            total_exposure=1000.0 * (n + 1),
        )

    def chance(self) -> float:
        self.geometry.unspliced_count[:] = (0.5 * self.count)[:, None]
        return calibrate_module._exons_raised(
            self.chain,
            self.geometry,
            self.region_type,
            self.background,
            self.certified,
            self.expected,
        )


def _probed(n: int, raised: int) -> _Genes:
    """``n`` genes of three exons. A probe lies on the inner exon of the first ``raised``, and twenty fragments cross either
    end of it."""
    genes = _Genes(n)
    genes.count[genes.ends[:raised, 2:4]] = 20.0
    return genes


def _without_introns(genes: _Genes, which) -> None:
    """The exons of these genes are genes of one exon."""
    genes.region_type[genes.parts[which][:, [1, 3]]] = INTERGENIC
    genes.expected[genes.parts[which]] = 0.0


def test_capture_shows_in_the_share_of_raised_exons_and_not_in_their_number():
    """The same 30 raised exons are capture among 100 and a genome's ordinary exceptions among 4,000."""
    assert _probed(100, 30).chance() > 0.99
    assert _probed(4000, 30).chance() < 0.05
    assert _probed(4000, 1200).chance() > 0.99
    assert _probed(4000, 0).chance() < 0.05


@pytest.mark.parametrize("captured", [True, False])
def test_a_fragment_or_two_on_every_exon_add_up(captured):
    """An exome library of little depth. No end of any exon holds more than chance could have put there. That two thousand
    exons hold one fragment at either end is capture, and that one in a hundred does is not."""
    genes = _probed(2000, 0)
    genes.background = replace(genes.background, log_rate=np.log(1e-6))
    genes.count[genes.ends] = genes.count[genes.parts[:, [1, 3]]] = 0.0
    genes.geometry.eff_gdna[genes.parts[:, [1, 3]]] = 20_000.0
    genes.geometry.eff_rna[genes.parts[:, [1, 3]]] = 20_000.0
    genes.count[genes.ends[: 2000 if captured else 20, 2:4]] = 1.0
    alone = above_background(np.ones(1), np.full(1, 1000.0), genes.background, 0.5 / 20.0)
    assert not alone.any()
    assert (genes.chance() > 0.99) if captured else (genes.chance() < 0.05)


@pytest.mark.parametrize("end", [2, 3])
def test_an_exon_raised_at_one_end_is_not_captured(end):
    """RNA of transcripts that start, end or splice where the annotation has none crosses one end of an exon, here of one
    exon in ten."""
    genes = _probed(500, 0)
    genes.count[genes.ends[:50, end]] = 20.0
    assert genes.chance() < 0.05


@pytest.mark.parametrize("times", [2.0, 20.0, 1000.0])
def test_what_fills_the_introns_too_is_not_capture(times):
    """RNA that keeps its introns, and gDNA of a sequence that the sample holds in more copies, cross every boundary of a
    gene and fill its introns as densely. Neither raises an exon, however much there is."""
    genes = _probed(500, 0)
    genes.count[genes.ends], genes.count[genes.parts] = times, times
    assert genes.chance() < 0.05


def test_a_molecule_that_leaves_many_fragments_is_not_capture():
    """The cDNA of a cell was amplified before it was cut. Where a molecule keeps an inner exon's introns, here at one
    gene in ten, twenty of its fragments cross either end and ten lie in the intron beyond, more or fewer by chance. A probe
    on the exon would have left the introns as they are."""
    rng = np.random.default_rng(3)
    genes = _probed(500, 0)
    genes.count[genes.ends[:50, 2:4]] = rng.negative_binomial(3, 3 / 23, (50, 2)) + 1.0
    genes.count[genes.parts[:50][:, [1, 3]]] = rng.negative_binomial(3, 3 / 13, (50, 2)) + 3.0
    assert genes.chance() < 0.05
    genes.count[genes.parts[:50][:, [1, 3]]] = 1.0
    assert genes.chance() > 0.9


def test_an_end_that_holds_less_than_foretold_is_no_evidence():
    """The introns have room for a tenth of the fragments that the exons' ends have, as where they are hardly longer than a
    fragment. Two that lie there by chance foretell twenty at the end, and one or two are there, as many as the background
    has. That is no sign of a level of its own."""
    genes = _probed(500, 0)
    introns = genes.parts[:, [1, 3]]
    genes.geometry.eff_gdna[introns] = genes.geometry.eff_rna[introns] = 100.0
    genes.count[introns] = np.random.default_rng(4).poisson(0.1, introns.shape)
    genes.count[genes.ends] = np.random.default_rng(5).poisson(1.0, genes.ends.shape)
    assert genes.chance() < 0.05


@pytest.mark.parametrize("raised", [0, 40, 200])
def test_nothing_is_asked_of_a_genes_outer_exons(raised):
    """Whatever crosses the outer exons' ends or lies on them or between the genes, the chance is the same. A panel that
    leaves them out is seen by the inner exons, and RNA past the ends of the genes shows nothing."""
    rng = np.random.default_rng(5)
    genes = _probed(500, raised)
    before = genes.chance()
    between = (np.asarray(genes.chain.kind) == REGION) & (genes.region_type == INTERGENIC)
    outside = np.r_[genes.ends[:, [0, 1, 4, 5]].ravel(), genes.parts[:, [0, 4]].ravel()]
    outside = np.r_[outside, np.flatnonzero(between)]
    genes.count[outside] = rng.integers(0, 1000, outside.size)
    assert genes.chance() == before


def test_an_exon_that_shows_a_splice_is_left_out():
    """Beside a splice some of the RNA runs on into the intron, at both ends of an exon that two junctions join. Nine inner
    exons in ten show a splice, and all of these are raised. The others decide, by whether they are raised themselves."""
    genes = _probed(3000, 2700)
    genes.certified[genes.parts[:2700, 2]] = True
    assert genes.chance() < 0.05
    genes.count[genes.ends[2700:, 2:4]] = 20.0
    assert genes.chance() > 0.99


def test_an_exon_on_whose_ends_the_transcripts_disagree_is_left_out():
    """The inner exon has a second splice site in some transcripts, so it is two regions, each with an intron on one side.
    Either end may be far from what a probe catches."""
    genes = _Genes(500, (EXON, INTRON, EXON, EXON, INTRON, EXON))
    genes.count[genes.ends] = 20.0
    assert genes.chance() == 0.0


def test_a_molecules_length_raises_no_exon():
    """The fragments of an uncaptured library are twice as long as its gDNA: more of them cross an exon's end for each that
    the intron holds, and either law of lengths may be the one of what lies there."""
    genes = _probed(500, 0)
    genes.background = replace(genes.background, log_rate=float(np.log(0.2)), pooled_rate=0.2)
    genes.count[genes.parts] = 200.0
    genes.count[genes.ends] = 400.0
    assert genes.chance() > 0.99
    genes.geometry.eff_rna[genes.ends] = 2000.0
    assert genes.chance() < 0.05


def test_an_intron_that_holds_little_foretells_little():
    """Eight fragments cross either end of one inner exon in ten, and the introns beside it are empty. Where they are long
    that is capture. Where they have room for a fragment or two only, they do not show how much lies there."""
    genes = _probed(200, 0)
    genes.count[genes.parts[:20][:, [1, 3]]] = 0.0
    genes.count[genes.ends[:20, 2:4]] = 8.0
    for room, captured in ((10_000.0, True), (100.0, False)):
        genes.geometry.eff_gdna[genes.parts[:20][:, [1, 3]]] = room
        genes.geometry.eff_rna[genes.parts[:20][:, [1, 3]]] = room
        assert (genes.chance() > 0.5) == captured


def test_without_an_exon_between_introns_nothing_shows_capture():
    """No fragment could be spliced in a genome without introns, so none shows which genes hold RNA. In genes of two exons
    RNA past the annotated end may cross either exon's outer end. Introns with no room for a fragment show nothing."""
    genes = _Genes(100, (EXON,))
    genes.count[genes.ends] = 20.0
    assert genes.chance() == 0.0
    genes = _Genes(100, (EXON, INTRON, EXON))
    genes.count[genes.ends] = 20.0
    assert genes.chance() == 0.0
    genes = _probed(100, 100)
    assert genes.chance() > 0.99
    genes.geometry.eff_gdna[genes.parts[:, 1]] = 0.0
    assert genes.chance() == 0.0


def test_a_few_genes_with_introns_do_not_stand_for_a_genome_without():
    """Twenty genes have introns, and their inner exons are all raised. The other 15,000 have one exon. Those that hold a
    fragment could not show its origin, and count as not raised. Those that hold none count for nothing."""
    genes = _probed(5020, 20)
    assert genes.chance() < 0.05
    _without_introns(genes, slice(20, None))
    assert genes.chance() < 0.05
    genes.count[genes.parts[20:]] = 0.0
    assert genes.chance() > 0.99


@pytest.mark.parametrize("n", [1, 3, 30])
def test_a_few_exons_do_not_show_capture(n):
    """An annotation with one exon between two introns, with three and with thirty. Whether they show nothing, or nothing is
    read of them because a splice was seen, the library is uncaptured, and neither one raised exon nor three switch it."""
    genes = _probed(n, 0)
    genes.count[genes.ends] = 0.0
    nothing = genes.chance()
    genes.certified[genes.parts] = True
    assert genes.chance() == 0.0 and nothing < 0.03
    raised = _probed(n, n).chance()
    assert (raised < 0.2) if n < 5 else (raised > 0.99)


@pytest.mark.parametrize("n", [100, 1000])
def test_the_chance_rises_with_the_share_without_a_step(n):
    """From no exon raised to all, by one in fifty at a time."""
    chances = np.array([_probed(n, raised).chance() for raised in range(0, n + 1, n // 50)])
    assert chances[0] < 0.1 and chances[-1] > 0.99
    assert np.diff(chances).min() > -0.01 and np.diff(chances).max() < 0.5
    one_more = np.array([_probed(n, raised).chance() for raised in range(n // 10)])
    assert np.diff(one_more).max() < 0.2


def test_the_chance_is_as_the_definition_has_it():
    """At random counts and rooms, against plain loops with scipy's negative binomial and a dense sum over the shares, and
    the same when the genome is read from its other end."""
    rng = np.random.default_rng(9)
    genes = _Genes(120)
    _without_introns(genes, slice(0, 10))
    rate, size, eps = 1e-3, genes.background.size, genes.background.departure
    gdna, rna, count = genes.geometry.eff_gdna, genes.geometry.eff_rna, genes.count
    gdna[:] = 10.0 ** rng.uniform(2.0, 4.0, gdna.size)
    rna[:] = gdna * rng.uniform(0.7, 1.5, gdna.size)
    count[:] = np.floor(10.0 ** rng.uniform(-0.5, 1.0, count.size))
    genes.certified[:] = rng.random(count.size) < 0.2
    shows_none = (count > 0) & ~genes.certified
    single = int(shows_none[genes.parts[:10, [0, 2, 4]]].sum())
    read = [int(e) for e in genes.parts[10:, 2] if shows_none[e]]
    assert single > 10 and 40 < len(read) < 110

    def alone(end, intron):
        ratio, held = max(gdna[end] / gdna[intron], rna[end] / rna[intron]), count[intron] + 0.5
        own = rate * gdna[end]
        foretold = max(own, held * ratio)
        r = foretold**2 / (own**2 / size + held * ratio**2)
        r = max(r, 1.0) if count[end] < foretold else r
        mean = min(foretold, count[end])
        return (1.0 - eps) * nbinom.pmf(count[end], r, r / (r + mean)) + eps / (count[end] + 1.0)

    def at_background(intron):
        n, mean = count[intron], rate * gdna[intron]
        drawn = (1.0 - eps) * nbinom.pmf(n, size, size / (size + mean))
        return drawn / (drawn + eps / (n + 1.0)) if n > mean else 1.0

    shares = (np.arange(200_000) + 0.5) / 200_000
    captured, uncaptured, level = 0.0, 0.0, rate
    densest = max(count[x] / gdna[x] for e in read for x in (e - 1, e + 1))
    for _ in range(int(np.ceil(np.log2(densest / rate))) + 1):
        log = (single + 1.0 / eps) * np.log1p(-shares)
        for e in read:
            ratio = 1.0
            for end, intron in ((e - 1, e - 2), (e + 1, e + 2)):
                mean = level * gdna[end]
                raised = mean ** count[end] / (1.0 + mean) ** (count[end] + 1.0)
                ratio *= raised / alone(end, intron)
            log += np.log1p(shares * at_background(e - 2) * at_background(e + 2) * (ratio - 1.0))
        captured += np.exp(log).mean()
        uncaptured += (np.exp(log) * (1.0 / eps - 1.0) * (1.0 - shares) ** (1.0 / eps - 2.0)).mean()
        level *= 2.0
    expected = captured / (captured + uncaptured)
    assert 0.02 < expected < 0.98
    assert genes.chance() == pytest.approx(expected, rel=1e-3)
    for values in (gdna, rna, count, genes.certified, genes.expected, genes.region_type):
        values[:] = values[::-1].copy()
    assert genes.chance() == pytest.approx(expected, rel=1e-3)


def test_without_a_background_nothing_shows_capture():
    """Nothing lies between the genes to read a background from, so what fills an intron is not known."""
    for raised in (0, 300):
        genes = _probed(500, raised)
        genes.background = replace(genes.background, log_rate=-np.inf, total_exposure=0.0)
        assert genes.chance() < 0.03


def test_an_object_is_raised_past_even_odds_of_departing():
    """Above the mean, and likelier any count up to its own at the chance of departing than a draw from the law at the
    chance of staying. At a chance of 0.4 both factors count."""
    law = replace(_Genes(1).background, departure=0.4, size=4.0)
    n, exposure = np.arange(60.0), np.full(60, 10_000.0)  # a mean of 10
    stays = 0.6 * nbinom.pmf(n, 4.0, 4.0 / 14.0)
    departs = 0.4 / (n + 1.0)
    expected = (n > 10.0) & (departs > stays)
    assert 0 < expected.sum() < (n > 10.0).sum()
    np.testing.assert_array_equal(above_background(n, exposure, law), expected)
    chance = np.where(n > 10.0, stays / (stays + departs), 1.0)
    np.testing.assert_allclose(background_chance(n, exposure, law), chance, rtol=1e-12)


@pytest.mark.parametrize("sense", [0.5, 0.7, 0.84, 0.87, 0.95])
@pytest.mark.parametrize("chance", [1.0, 0.4, 0.0])
def test_the_exons_are_read_at_the_runs_own_setting(monkeypatch, sense, chance):
    """An exon may be raised for a reason of its own at the run's own setting, and not as often as the library's introns are
    found to leave the background. The same holds where a locked object is read by its count, which takes
    the chance itself. The strands are read at what they are worth, whatever that chance. The result states the chance,
    the strand rate and what a strand keeps of its information as they are."""
    own = CalibrationConfig().intron_departure_prior

    def shown(chain, geometry, region_type, background, certified, expected):
        assert background.departure == own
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
    monkeypatch.setattr(calibrate_module, "_exons_raised", shown)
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
    assert result.gdna_capture_weight == 0.0 and result.exons_raised == chance
    # the rate that is reported is the one the solve read
    strand = fit_strand_balance(make_strand_models(sense, 10_000))
    assert result.rna_sense_frac == strand.rna_sense_frac == pytest.approx(sense, abs=2e-3)
    assert result.strand_information == strand.information
    assert strand.information <= 4.0 * (strand.rna_sense_frac - 0.5) ** 2
