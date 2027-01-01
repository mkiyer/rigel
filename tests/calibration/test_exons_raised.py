"""Whether the exons hold captured gDNA (``calibrate._exons_raised``).

A probe pulls down whole fragments, so the gDNA that a probe on an exon catches reaches out of the exon on both sides. A
fragment that lies wholly in the intron beside it cannot have touched the probe. An exon is raised if more fragments cross
both of its ends than the background and the introns of its gene foretell. No exon is decided on, and a gene is one piece of
evidence: all of them together show whether gDNA was captured, by how large a share of them is raised and not by how many
are.
"""

from __future__ import annotations

import importlib
from dataclasses import replace

import numpy as np
import pytest
from _synthetic import make_strand_models, make_synthetic_payload, make_synthetic_sj, spike_pmf
from scipy.special import gammaincinv, gammaln, logit
from scipy.stats import binom, nbinom

from rigel.calibration.gdna_density import (
    BackgroundLaw,
    above_background,
    background_chance,
    background_law,
)
from rigel.calibration.intron_departure import DepartureFit
from rigel.calibration.lock_departure import log_one_strand
from rigel.calibration.region_chain import BOUNDARY, REGION, RegionChain
from rigel.calibration.region_geometry import RegionGeometry, RegionStatics
from rigel.calibration.signature import RegionType
from rigel.calibration.strand_balance import StrandBalance, fit_strand_balance
from rigel.config import CONSTANTS, CalibrationConfig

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


#: RNA's rate on the sense strand of a library that keeps its strands
KAPPA = 0.02


class _Genes:
    """``n`` genes of the given parts, 1 kb of intergenic space on either side, every object at the background's one
    fragment and with the same room for either origin. The exons are as long as their room and an end's together, so no
    fragment spans one. ``ends`` are the boundaries of each gene, in their order along the genome, ``parts`` its regions."""

    def __init__(self, n: int, parts=(EXON, INTRON, EXON, INTRON, EXON)):
        types = [INTERGENIC, *(list(parts) + [INTERGENIC]) * n]
        genic = [t != INTERGENIC for t in types]
        self.chain, statics = _make_chain_and_statics(types, genic, [False] * len(types))
        self.region_type = np.asarray(statics.region_type)
        self.geometry = _empty_geometry(self.chain.n_slots)
        self.geometry.eff_gdna[:] = self.geometry.eff_rna[:] = 1000.0
        self.length = np.full(self.chain.n_slots, 2000.0)
        self.count = np.ones(self.chain.n_slots)
        #: the fragments that are spliced at each boundary, by whether the exon that they enter or leave lies right or left
        self.spliced = np.zeros((self.chain.n_slots, 2))
        #: RNA's rate on the sense strand, here none that tells the strands apart, each object's share of the plus strand,
        #: and the share of its fragments that fit one place
        self.strand, self.plus = StrandBalance(0.5, 0, True), np.full(self.chain.n_slots, 0.5)
        self.one_place = np.ones(self.chain.n_slots)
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

    def chance(self, n_threads: int = 1) -> float:
        count = self.geometry.unspliced_count
        count[:, 0], count[:, 1] = self.plus * self.count, (1.0 - self.plus) * self.count
        self.geometry.sj_count_hi[:, 0], self.geometry.sj_count_lo[:, 1] = self.spliced.T
        return calibrate_module._exons_raised(
            self.chain,
            replace(self.geometry, unspliced_count=count * self.one_place[:, None]),
            self.region_type,
            self.length,
            self.background,
            self.strand,
            n_threads,
        )

    def chance_at(
        self, rate: float, size: float, shape: float = np.inf, n_threads: int = 1
    ) -> float:
        """The chance over a background of this rate and size whose rate is known to the shape of its posterior."""
        law = replace(self.background, log_rate=float(np.log(rate)), size=size, rate_shape=shape)
        self.background = law
        return self.chance(n_threads)


def _on(genes: _Genes, law: BackgroundLaw) -> _Genes:
    """The same genes on another background."""
    genes.background = law
    return genes


def _probed(n: int, raised: int) -> _Genes:
    """``n`` genes of three exons. A probe lies on the inner exon of the first ``raised``, and twenty fragments cross either
    end of it."""
    genes = _Genes(n)
    genes.count[genes.ends[:raised, 2:4]] = 20.0
    return genes


def _without_introns(genes: _Genes, which) -> None:
    """The exons of these genes are genes of one exon."""
    genes.region_type[genes.parts[which][:, [1, 3]]] = INTERGENIC


def test_capture_shows_in_the_share_of_raised_genes_and_not_in_their_number():
    """The same 30 raised genes are capture among 100 and a genome's ordinary exceptions among 4,000."""
    assert _probed(100, 30).chance() > 0.99
    assert _probed(4000, 30).chance() < 0.05
    assert _probed(4000, 1200).chance() > 0.99
    assert _probed(4000, 0).chance() < 0.05


@pytest.mark.parametrize("captured", [True, False])
def test_a_fragment_or_two_on_every_exon_add_up(captured):
    """An exome library of little depth. That two thousand exons hold one fragment at either end is capture, and that one in
    two hundred does is not."""
    genes = _probed(2000, 0)
    genes.background = replace(genes.background, log_rate=np.log(1e-6))
    genes.count[genes.ends] = genes.count[genes.parts[:, [1, 3]]] = 0.0
    genes.geometry.eff_gdna[genes.parts[:, [1, 3]]] = 20_000.0
    genes.geometry.eff_rna[genes.parts[:, [1, 3]]] = 20_000.0
    genes.count[genes.ends[: 2000 if captured else 10, 2:4]] = 1.0
    assert (genes.chance() > 0.99) if captured else (genes.chance() < 0.05)


def test_a_fragment_that_spans_an_exon_is_one():
    """Six fragments cross either end of thirty inner exons in a thousand, on both strands. Where the exon is long those are twelve
    and capture. Where it is a base long the same six cross both ends, and what each end shows is what the other does."""
    genes = _probed(1000, 0)
    genes.strand = StrandBalance(KAPPA, 1000, False)
    genes.count[genes.parts[:, [1, 3]]] = 0.0
    genes.count[genes.ends[:30, 2:4]] = 6.0
    assert genes.chance() > 0.95
    genes.geometry.eff_gdna[genes.parts[:, 2]] = 0.0
    genes.length[genes.parts[:, 2]] = 1.0
    assert genes.chance() < 0.05


@pytest.mark.parametrize("end", [2, 3])
def test_an_exon_raised_at_one_end_is_not_captured(end):
    """RNA of transcripts that start, end or splice where the annotation has none crosses one end of an exon, here in one
    gene in ten."""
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


def _with_short_introns(n: int, room: float, background: float = 1.0) -> tuple[_Genes, np.ndarray]:
    """``n`` genes of four exons whose first two introns have ``room``, and the third twenty times that of an end. Every
    object holds what the background gives it, ``background`` fragments an end. Returned with the short introns."""
    genes = _Genes(n, (EXON, INTRON, EXON, INTRON, EXON, INTRON, EXON))
    short, geometry = genes.parts[:, [1, 3]], genes.geometry
    genes.background = replace(genes.background, log_rate=float(np.log(background / 1000.0)))
    for of in (geometry.eff_gdna, geometry.eff_rna):
        of[short], of[genes.parts[:, 5]] = room, 20_000.0
    genes.count[:] = np.round(background / 1000.0 * geometry.eff_gdna)
    return genes, short


def test_gdna_that_lies_evenly_is_not_capture_where_introns_are_short():
    """Nobody captured the library, and its gDNA lies evenly over a genome whose introns are shorter than nearly all of its
    fragments: a hundred cross an end where a tenth of one lies in an intron. Such introns foretell nothing, and the ends
    hold more and less by chance alone. Too few fragments are no evidence, however many genes there are."""
    genes = _Genes(15_000, (EXON, INTRON, EXON, INTRON, EXON, INTRON, EXON))
    introns, rng = genes.parts[:, [1, 3, 5]], np.random.default_rng(3)
    genes.background = replace(genes.background, log_rate=float(np.log(0.1)), pooled_rate=0.1)
    genes.geometry.eff_gdna[introns] = genes.geometry.eff_rna[introns] = 1.0
    genes.count[:] = rng.poisson(100.0, genes.count.size)
    genes.count[introns] = rng.poisson(0.1, introns.shape)
    assert genes.chance() < 0.01


@pytest.mark.parametrize("gdna", [10_000.0, 1.0])
@pytest.mark.parametrize("rna", [10_000.0, 1.0])
def test_an_intron_without_room_does_not_show_that_no_rna_keeps_it(gdna, rna):
    """In one gene of ten twenty fragments cross either end of the exon between two introns that hold none. Where the introns
    are long nothing goes on there, and the exon is raised. Where hardly a fragment fits, by gDNA's lengths or by RNA's, RNA
    that keeps them looks the same, and the gene's long intron, which is spliced, does not show it."""
    genes, short = _with_short_introns(2000, gdna)
    genes.geometry.eff_rna[short], captured = rna, min(gdna, rna) > 1.0
    genes.count[short[:200]], genes.count[genes.ends[:200, 2:4]] = 0.0, 20.0
    assert (genes.chance() > 0.95) == captured and captured or genes.chance() < 0.05


@pytest.mark.parametrize("fragments, room", [(5, 200.0), (20, 50.0), (20, 200.0), (60, 50.0)])
def test_rna_that_keeps_short_introns_is_not_capture(fragments, room):
    """RNA keeps two introns in one gene of ten and lies in them as densely as it crosses the ends of the exon between. For
    the room there is that is one to four fragments an intron, and by chance often none. One exon may so look raised, and
    five hundred do not add up to a captured library."""
    genes, short = _with_short_introns(5000, room)
    genes.count[genes.ends[:500, 2:4]] = fragments
    genes.count[short[:500]] = np.random.default_rng(1).poisson(fragments * room / 1000.0, (500, 2))
    assert genes.chance() < 0.01


def test_a_short_fragment_does_not_switch_the_exons_beside_short_introns_on():
    """All fragments but one are longer than the introns on either side of the raised exons. By that one, wherever it lies, a
    fragment in a hundred thousand is short enough to fit. It tells nothing about the exons, and the chance stays."""
    chances = []
    for room in (0.0, 1e-3):
        genes, _ = _with_short_introns(500, room)
        genes.strand = StrandBalance(KAPPA, 1000, False)
        genes.count[genes.ends[:5, 2:4]] = 20.0
        chances.append(genes.chance())
    assert chances[1] == pytest.approx(chances[0], rel=0.01) and chances[0] < 0.01


@pytest.mark.parametrize("kept", [0, 1])
def test_an_exon_beside_one_filled_intron_does_not_count(kept):
    """Twenty fragments cross either end of an inner exon in one gene of ten. If both introns beside it are empty it is raised.
    If either of the two is as full as the ends are, RNA that keeps it accounts for them, though the other is empty and the
    gene's long intron foretells little."""
    genes, short = _with_short_introns(1000, 1000.0)
    genes.count[genes.ends[:100, 2:4]] = 20.0
    assert genes.chance() > 0.95
    genes.count[short[:100, kept]] = 20.0
    assert genes.chance() < 0.05


def test_outer_exons_count_and_none_is_asked_for():
    """RNA runs past the ends of genes and starts within their first exons. It raises an outer exon at one end, and shows
    nothing. A panel that leaves the outer exons out is seen by the inner ones, and genes of two exons show capture by their
    outer ones."""
    for raised, captured in ((0, False), (100, True)):
        genes = _probed(500, raised)
        genes.count[genes.ends[:, [0, 5]]] = np.random.default_rng(5).integers(0, 1000, (500, 2))
        assert (genes.chance() > 0.99) == captured and captured or genes.chance() < 0.01
    genes = _Genes(500, (EXON, INTRON, EXON))
    assert genes.chance() < 0.01
    genes.count[genes.ends[:100]] = 20.0
    assert genes.chance() > 0.99


def test_what_splices_account_for_raises_no_exon():
    """Beside a splice a few reads run on into the intron, at both ends of an exon that two junctions join: one for every
    twenty that are spliced, in nine genes in ten, and nothing else lies there. The other genes decide, by whether they are
    raised, and so do the nine where as many cross as are spliced. The splices at the far side of an intron are another
    exon's."""
    genes = _probed(3000, 0)
    genes.background = replace(genes.background, log_rate=np.log(1e-5))
    genes.count[:] = 0.0
    left, right = genes.ends[:2700, 2], genes.ends[:2700, 3]
    genes.count[left] = genes.count[right] = 20.0
    genes.spliced[left, 0] = genes.spliced[right, 1] = 400.0
    assert genes.chance() < 0.01
    genes.count[genes.ends[2700:, 2:4]] = 20.0
    assert genes.chance() > 0.99
    genes.count[genes.ends[2700:, 2:4]] = 0.0
    genes.count[genes.ends[:2700, 2:4]] = 400.0
    assert genes.chance() > 0.99
    genes.count[genes.ends[:2700, 2:4]] = 20.0
    genes.spliced[:] = genes.spliced[:, ::-1].copy()
    assert genes.chance() > 0.99


@pytest.mark.parametrize("raised", [2, 10])
def test_one_splice_takes_no_exon_out(raised):
    """Few exons are raised, by many fragments of both strands. One of them shows a splice at either end."""
    genes = _probed(500, raised)
    genes.count[genes.ends[:raised, 2:4]] = 200.0
    genes.strand = StrandBalance(KAPPA, 1000, False)
    before = logit(genes.chance())
    genes.spliced[genes.ends[0, 2], 0] = genes.spliced[genes.ends[0, 3], 1] = 1.0
    assert logit(genes.chance()) == pytest.approx(before, abs=0.1)


def test_an_exon_on_whose_ends_the_transcripts_disagree_is_left_out():
    """The inner exon has a second splice site in some transcripts, so it is two regions, each with an intron on one side.
    Either end may be far from what a probe catches."""
    genes = _Genes(500, (EXON, INTRON, EXON, EXON, INTRON, EXON))
    genes.count[genes.ends[:, 2:5]] = 20.0
    assert genes.chance() < 0.01


def test_a_molecules_length_raises_no_exon():
    """The fragments of an uncaptured library are twice as long as its gDNA: more of them cross an exon's end for each that
    the introns hold, and either law of lengths may be the one of what lies there."""
    genes = _probed(500, 0)
    genes.background = replace(genes.background, log_rate=float(np.log(0.2)), pooled_rate=0.2)
    genes.count[genes.parts] = 200.0
    genes.count[genes.ends] = 400.0
    assert genes.chance() > 0.99
    genes.geometry.eff_rna[genes.ends] = 2000.0
    assert genes.chance() < 0.05


def test_introns_that_hold_little_foretell_little():
    """Eight fragments cross either end of one inner exon in five, and the introns of the gene are empty. Where they are long
    that is capture. Where they have room for a fragment or two only, they do not show how much lies there."""
    genes = _probed(200, 0)
    introns = genes.parts[:40][:, [1, 3]]
    genes.count[introns], genes.count[genes.ends[:40, 2:4]] = 0.0, 8.0
    for room, captured in ((10_000.0, True), (100.0, False)):
        genes.geometry.eff_gdna[introns] = genes.geometry.eff_rna[introns] = room
        assert (genes.chance() > 0.5) == captured


def test_without_an_exon_beside_an_intron_nothing_shows_capture():
    """No fragment could be spliced in a genome without introns, so none shows which genes hold RNA. Introns with no room
    for a fragment show nothing. The chance is then that of a library whose exons show nothing. It is small and not 0: the
    RNA may still show capture."""
    genes = _Genes(100, (EXON,))
    genes.count[genes.ends] = 20.0
    assert 0.0 < genes.chance() < 0.02
    genes = _probed(100, 100)
    assert genes.chance() > 0.99
    genes.geometry.eff_gdna[genes.parts[:, [1, 3]]] = 0.0
    assert 0.0 < genes.chance() < 0.02


def test_no_fragment_brings_a_gene_in_or_takes_it_out():
    """Twenty genes hold nothing but one, with a fragment or without; and a fragment lies in a raised exon or none does. All
    genes of the annotation count, whatever they hold, and the inside of an exon is not read: RNA may lie there."""
    genes = _probed(20, 0)
    genes.count[genes.ends] = genes.count[genes.parts] = 0.0
    nothing = genes.chance()
    genes.count[genes.parts[0, 2]] = 1.0
    assert genes.chance() == nothing
    genes = _probed(500, 5)
    genes.strand = StrandBalance(KAPPA, 1000, False)
    before = genes.chance()
    genes.count[genes.parts[:, [0, 2, 4]]] = 0.0
    assert genes.chance() == before > 0.95


def test_a_few_genes_with_introns_do_not_stand_for_a_genome_without():
    """Forty genes have introns, and their inner exons are all raised. The other 15,000 have one exon. They could not show
    the origin of what they hold, and count as not raised."""
    genes = _probed(5040, 40)
    assert genes.chance() < 0.05
    _without_introns(genes, slice(40, None))
    assert genes.chance() < 0.05
    assert _probed(40, 40).chance() > 0.99


@pytest.mark.parametrize("n", [1, 3, 30])
def test_a_few_genes_do_not_show_capture_without_strands(n):
    """An annotation with one gene of three exons, with three and with thirty. If they show nothing the library is
    uncaptured, and neither one raised gene nor three switch it."""
    genes = _probed(n, 0)
    genes.count[genes.ends] = 0.0
    assert genes.chance() < 0.03
    raised = _probed(n, n).chance()
    assert (raised < 0.2) if n < 5 else (raised > 0.99)


@pytest.mark.parametrize("strands", [False, True])
@pytest.mark.parametrize("n", [100, 1000])
def test_the_chance_rises_with_the_share_without_a_step(n, strands):
    """From no gene raised to all, by one in fifty at a time, and by one at a time where that tells most: a gene of many
    fragments on both strands moves the chance by less than it takes to decide."""
    chances, one_more = [], []
    for raised in range(0, n + 1, n // 50):
        genes = _probed(n, raised)
        genes.strand = StrandBalance(KAPPA, 1000, False) if strands else genes.strand
        chances.append(genes.chance())
    for raised in range(12 if strands else n // 10):
        genes = _probed(n, raised)
        genes.strand = StrandBalance(KAPPA, 1000, False) if strands else genes.strand
        one_more.append(genes.chance())
    assert chances[0] < 0.1 and chances[-1] > 0.99
    assert np.diff(chances).min() > -0.01 and np.diff(one_more).min() > -0.01
    assert np.diff(one_more).max() < (0.7 if strands else 0.2)


#: how many parts the coarser of the plain sums over a share has
PARTS = 350


@pytest.mark.parametrize("raised", [5, 10, 25])
def test_strands_show_capture_in_few_genes(raised):
    """gDNA lies on both strands and RNA on one. So a few raised genes whose fragments lie on both evenly are capture, where
    the library keeps its strands. The same genes are none if their fragments lie on one strand, whichever it is, and
    without strands they are too few to tell."""
    genes = _probed(2000, raised)
    genes.strand = StrandBalance(KAPPA, 1000, False)
    assert genes.chance() > 0.95
    genes.plus[genes.ends[: raised // 2]], genes.plus[genes.ends[raised // 2 : raised]] = 0.0, 1.0
    assert genes.chance() < 0.02
    genes.strand = StrandBalance(0.5, 0, True)
    alone = genes.chance()
    genes.plus[:] = 0.5
    assert genes.chance() == alone < 0.6


def test_rna_of_opposite_strands_at_the_ends_is_no_gdna():
    """RNA of one strand crosses the left end of each raised exon and RNA of the other strand its right end. Together the
    fragments lie on both strands evenly, and at neither end do they."""
    genes = _probed(500, 25)
    genes.strand = StrandBalance(KAPPA, 1000, False)
    assert genes.chance() > 0.99
    genes.plus[genes.ends[:25, 2]], genes.plus[genes.ends[:25, 3]] = 0.0, 1.0
    assert genes.chance() < 0.01


def test_a_fragment_that_fits_several_places_takes_no_strands_away():
    """One of the 21 fragments that cross either end of the raised exons fits other places too. The other twenty count, and
    lie on the two strands as all of them do."""
    genes = _probed(500, 5)
    genes.strand = StrandBalance(KAPPA, 1000, False)
    before, ends = logit(genes.chance()), genes.ends[:5, 2:4]
    genes.count[ends], genes.one_place[ends], genes.plus[ends] = 21.0, 20.0 / 21.0, 11.0 / 21.0
    assert before > 3.0 and logit(genes.chance()) == pytest.approx(before, abs=0.1)


@pytest.mark.parametrize("exons", [3, 42])
def test_no_gene_shows_capture_by_itself(exons):
    """Every inner exon of a gene is raised by fragments of both strands, as where the product of a PCR on them got into the
    library. However many they are the gene is one piece of evidence, and five such genes are five."""
    genes = _Genes(200, (EXON, *(INTRON, EXON) * (exons - 1)))
    genes.strand = StrandBalance(KAPPA, 1000, False)
    nothing = genes.chance()
    genes.count[genes.ends[0, 2:-2]] = 20.0
    one = genes.chance()
    genes.count[genes.ends[:5, 2:-2]] = 20.0
    assert nothing < 0.01 and one < 0.1 and genes.chance() > 0.95


def test_genes_of_different_references_are_different_genes():
    """Each gene fills a reference of its own from end to end, so no intergenic region parts it from the next one. The
    raised exons of five genes are five pieces of evidence all the same."""
    genes = _probed(500, 5)
    genes.strand = StrandBalance(KAPPA, 1000, False)
    genes.count[genes.ends[:, [0, 5]]] = genes.count[genes.parts[:, [0, 4]]] = 0.0
    genes.geometry.eff_gdna[genes.ends[:, [0, 5]]] = 0.0  # the outer exons are not read
    apart = genes.chance()
    genes.region_type[
        (np.asarray(genes.chain.kind) == REGION) & (genes.region_type == INTERGENIC)
    ] = INTRON
    genes.chain.left[genes.parts[:, 0]] = genes.chain.right[genes.parts[:, -1]] = -1
    assert genes.chance() == pytest.approx(apart) and apart > 0.95


def test_a_captured_library_may_hold_rna_that_the_annotation_lacks():
    """RNA on one strand raises one gene in ten, and gDNA on both one in twenty. The one is no evidence against the other."""
    genes = _probed(500, 75)
    genes.strand = StrandBalance(KAPPA, 1000, False)
    genes.plus[genes.ends[:50]] = 1.0
    assert genes.chance() > 0.95
    genes.count[genes.ends[50:75, 2:4]] = 1.0
    assert genes.chance() < 0.05


def _at_levels(n: int, genes_at) -> _Genes:
    """``n`` genes of three exons whose inner exon's ends hold these fragments each, from the first gene on."""
    genes = _Genes(n)
    genes.count[genes.ends[: len(genes_at), 2:4]] = np.round(genes_at)[:, None]
    return genes


def test_highly_expressed_genes_do_not_hide_what_a_panel_caught():
    """RNA on one strand raises 100 genes a hundred times as far as captured gDNA raises 12 others. The RNA's level is not the
    gDNA's, and at the RNA's the gDNA would show nothing."""
    genes = _at_levels(5000, np.r_[np.full(100, 1000.0), np.full(12, 10.0)])
    genes.strand = StrandBalance(KAPPA, 1000, False)
    genes.plus[genes.ends[:100]] = 1.0
    assert genes.chance() > 0.95
    genes.count[genes.ends[100:112, 2:4]] = 1.0
    assert genes.chance() < 0.01


def test_captured_gdna_has_one_level_and_rna_many():
    """Without strands a panel shows by the level that its genes share. As many genes up to a hundredfold apart are RNA."""
    assert _at_levels(5000, np.full(100, 20.0)).chance() > 0.95
    assert _at_levels(5000, np.geomspace(20.0, 2000.0, 100)).chance() < 0.05


def test_strands_are_worth_what_they_keep():
    """How much likelier the split of an end's fragments is as RNA of one strand than as gDNA: as likely without strands or at
    one fragment, the less the more fragments lie on both strands, the same whichever strand is called plus, and the nearer
    to even the further one place's split may lie from the library's."""
    n = np.array([1.0, 2.0, 6.0, 20.0, 200.0])
    odds = [log_one_strand(n / 2, n / 2, kappa, 0.0) for kappa in (0.5, 0.4, 0.2, 0.02)]
    assert not odds[0].any()
    assert (np.diff(odds, axis=0)[:, 1:] <= 0.0).all() and (np.diff(odds[-1]) <= 0.0).all()
    one = log_one_strand(n, 0.0 * n, KAPPA, 0.0)
    assert one[0] == pytest.approx(0.0, abs=1e-12) and (np.diff(one) > 0.0).all()
    np.testing.assert_allclose(one, log_one_strand(0.0 * n, n, KAPPA, 0.0))
    np.testing.assert_allclose(one, log_one_strand(n, 0.0 * n, 1.0 - KAPPA, 0.0))
    chance = 0.5 * (binom.pmf(5, 6, KAPPA) + binom.pmf(1, 6, KAPPA)) / binom.pmf(5, 6, 0.5)
    assert log_one_strand(5.0, 1.0, KAPPA, 0.0) == pytest.approx(np.log(chance))
    wide = log_one_strand(n, 0.0 * n, KAPPA, 0.1)
    assert (wide[1:] < one[1:]).all() and (wide[1:] > 0.0).all()


@pytest.mark.parametrize("unannotated, rate, seed", [(0, 1e-3, 3), (25, 1e-3, 3), (0, 1e-9, 1)])
def test_the_chance_is_as_the_definition_has_it(unannotated, rate, seed):
    """At random counts and rooms, against plain loops with scipy's laws and dense sums over the shares, and the same when
    the genome is read from its other end. RNA on one strand may raise many of the genes. The background may foretell far
    less than a fragment in all ends together, and the levels then begin at half a fragment there."""
    rng = np.random.default_rng(seed)
    genes = _Genes(80)
    genes.background = replace(genes.background, log_rate=float(np.log(rate)))
    _without_introns(genes, slice(0, 10))
    constants = CONSTANTS.calibration
    size, departs = genes.background.size, genes.background.departure
    eps, even = constants.raised_by_rna, constants.rna_on_both_strands
    gdna, rna, count = genes.geometry.eff_gdna, genes.geometry.eff_rna, genes.count
    gdna[:] = 10.0 ** rng.uniform(2.0, 4.0, gdna.size)
    rna[:] = gdna * rng.uniform(0.7, 1.5, gdna.size)
    count[:] = np.floor(10.0 ** rng.uniform(-0.5, 1.0, count.size))
    genes.spliced[:] = np.floor(10.0 ** rng.uniform(-1.5, 0.5, genes.spliced.shape))
    genes.strand, genes.plus[:] = (
        StrandBalance(KAPPA, 1000, False),
        rng.choice([0.0, 0.5, 1.0], count.size, p=[0.35, 0.3, 0.35]),
    )
    genes.one_place[:] = rng.choice([1.0, 0.8, 0.5], count.size)
    ends = genes.ends[10 : 10 + unannotated, 2:4]
    count[ends], genes.plus[ends], genes.one_place[ends] = (
        np.floor(rng.uniform(20.0, 50.0, ends.shape)),
        1.0,
        1.0,
    )
    genes.spliced[ends] = 0.0
    genes.length[:] = gdna + rng.uniform(0.0, 1.2, gdna.size) * np.median(gdna)

    def end_shows(end, beyond, foretold_by):
        """How much likelier what an end holds is if gDNA raises it to a level, and if RNA does, than if nothing does."""
        held, gdna_room, rna_room = foretold_by
        n = genes.one_place[end] * count[end]
        ratio, own = max(gdna[end] / gdna_room, rna[end] / rna_room), rate * gdna[end]
        foretold = max(own, (held + 0.5) * ratio)
        r = foretold**2 / (own**2 / size + (held + 0.5) * ratio**2)
        r = max(r, 1.0) if n < foretold else r
        mean = max(min(foretold, n), 1e-300)
        drawn = np.exp(
            gammaln(n + r)
            - gammaln(r)
            - gammaln(n + 1.0)
            + r * np.log(r / (r + mean))
            + n * np.log(mean / (r + mean))
        )
        u, v = genes.plus[end] * n, (1.0 - genes.plus[end]) * n
        one = 0.5 * 2.0**n * (KAPPA**u * (1 - KAPPA) ** v + KAPPA**v * (1 - KAPPA) ** u)
        alone = (1.0 - departs) * drawn
        alone += departs / (n + 1.0) * ((1.0 - departs) * one + departs)
        most = (1.0 + min(gdna[beyond] / gdna[end], rna[beyond] / rna[end])) ** (n + 0.5)

        def at(level):
            raised = (level * gdna[end]) ** n / (1.0 + level * gdna[end]) ** (n + 1.0) / alone
            return min(raised, most), min(raised, most) * one

        return at

    def at_background(slot):
        n, mean = genes.one_place[slot] * count[slot], rate * gdna[slot]
        drawn = (1.0 - departs) * np.exp(
            gammaln(n + size)
            - gammaln(size)
            - gammaln(n + 1.0)
            + size * np.log(size / (size + mean))
            + n * np.log(mean / (size + mean))
        )
        return drawn / (drawn + departs / (n + 1.0)) if n > mean else 1.0

    shown, densest, room = [], 0.0, 0.0
    for g in range(10, 80):
        left, first, inner, second, right = genes.parts[g]
        introns = (first, second)
        total = [
            sum(x[i] * (genes.one_place[i] if x is count else 1.0) for i in introns)
            for x in (count, gdna, rna)
        ]
        exons = []
        for exon, (low, high) in zip(
            (left, inner, right), ((left - 2, first), (first, second), (second, right + 2))
        ):
            crossing = 0.5 * (gdna[exon - 1] + gdna[exon + 1])
            spans = min(max((gdna[exon] + crossing - genes.length[exon]) / crossing, 0.0), 1.0)
            splices = genes.spliced[exon - 1, 0], genes.spliced[exon + 1, 1]
            weight = at_background(low) * at_background(high)
            for end, s in zip((exon - 1, exon + 1), splices):
                n = genes.one_place[end] * count[end]
                weight *= (n + 0.5) / (n + 0.5 + s)
                densest, room = max(densest, n / gdna[end]), room + gdna[end]
            exons.append(
                (
                    weight,
                    1.0 - 0.5 * spans,
                    [end_shows(e, b, total) for e, b in ((exon - 1, low), (exon + 1, high))],
                )
            )
        shown.append(exons)

    level = max(rate, 0.5 / room)
    levels = level * 2.0 ** np.arange(int(np.ceil(np.log2(densest / level))) + 1)

    def by_sums(parts):
        """The log odds, by the middles of so many parts of either share."""
        shares = (np.arange(parts) + 0.5) / parts
        by_gdna, by_rna = np.empty((2, levels.size, len(shown)))
        for i, level in enumerate(levels):
            for g, exons in enumerate(shown):
                gdna_share, rna_share = np.ones(parts), np.ones(parts)
                for weight, worth, ends_at in exons:
                    (g1, r1), (g2, r2) = (at(level) for at in ends_at)
                    gdna_share *= 1.0 + shares * weight * ((g1 * g2) ** worth - 1.0)
                    rna_share *= 1.0 + shares * weight * ((r1 * r2) ** worth - 1.0)
                by_gdna[i, g] = gdna_share.mean()
                by_rna[i, g] = (1.0 - even) * rna_share.mean() + even * by_gdna[i, g]
        by_rna = by_rna.mean(axis=0)  # RNA has a level of its own in each gene

        own, rest = shares**2, 30 + 1.0 / eps  # the exons of the first ten are thirty genes of one
        prior = (1.0 / eps - 1.0) * (1.0 - own) ** (1.0 / eps - 2.0) * 2.0 * shares / parts
        none = rest * np.log1p(-own) + sum(np.log(1.0 - own + own * r) for r in by_rna)
        captured, uncaptured, others = 0.0, np.exp(none) @ prior, (1.0 - own)[:, None]
        for at_level in by_gdna:
            both = rest * np.log(others * (1.0 - shares))
            for g, r in zip(at_level, by_rna):
                both += np.log(others * (1.0 - shares + shares * g) + own[:, None] * r)
            captured += np.exp(both).mean(axis=1) @ prior / levels.size
        return np.log(captured) - np.log(uncaptured)

    # the error of such sums falls with the square of the number of parts
    coarse, fine = by_sums(PARTS), by_sums(2 * PARTS)
    expected = fine + (fine - coarse) / 3.0
    assert abs(expected) < 6.9
    assert logit(genes.chance()) == pytest.approx(expected, abs=0.005)
    for values in (gdna, rna, count, genes.region_type, genes.length, genes.one_place):
        values[:] = values[::-1].copy()
    genes.spliced[:] = genes.spliced[::-1, ::-1].copy()
    genes.plus[:] = 1.0 - genes.plus[::-1]
    assert logit(genes.chance()) == pytest.approx(expected, abs=0.005)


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
    found to leave the background, and with the regions' lengths. The same holds where a locked object is read by its count, which takes
    the chance itself. The strands are read at what they are worth, whatever that chance. The result states the chance,
    the strand rate and what a strand keeps of its information as they are."""
    own = CalibrationConfig().intron_departure_prior

    def shown(chain, unique, region_type, length, background, law, n_threads):
        assert background.departure == own and (law.information > 0.0) == (sense != 0.5)
        long = region_arrays.end - region_arrays.start
        np.testing.assert_array_equal(length[np.asarray(chain.kind) == REGION], long)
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
        assert (strand.information > 0.0) == (sense != 0.5)
        return DepartureFit(0.9, 1, 12.0)

    monkeypatch.setattr(calibrate_module, "_departure", introns)
    monkeypatch.setattr(calibrate_module, "_exons_raised", shown)
    monkeypatch.setattr(calibrate_module, "_lock_by_count", locks)
    payload, region_arrays = make_synthetic_payload()
    # regions of three lengths, so that none passes for another
    bounds = np.array([0, 80, 200, 300], np.int64)
    payload = replace(payload, region_bounds=bounds)
    region_arrays = replace(region_arrays, start=bounds[:-1], end=bounds[1:])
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
    assert result.rna_sense_frac == strand.rna_sense_frac == pytest.approx(sense, abs=3e-3)
    assert result.strand_information == strand.information
    assert strand.information <= 4.0 * (strand.rna_sense_frac - 0.5) ** 2


#: the medians of fifteen equally likely parts of a rate's posterior, over the rate
MEDIANS = (np.arange(CONSTANTS.calibration.integral_nodes - 1) + 0.5) / (
    CONSTANTS.calibration.integral_nodes - 1
)


def _saw_toothed() -> _Genes:
    """600 genes of a library that hardly keeps its strands, with five fragments at either end of 101 inner exons and twenty
    at those of 398. RNA at a level of its own in each gene and captured gDNA at one are about as likely. The octaves of the
    captured level start at the background's rate, so within one octave of the rate the chance falls and rises again."""
    genes = _Genes(600)
    genes.strand = StrandBalance(0.29434, 1000, False)
    genes.plus[:] = 0.29434
    genes.count[genes.parts[:, [1, 3]]] = genes.count[genes.ends] = 0.0
    genes.count[genes.ends[:101, 2:4]] = 5.0
    genes.count[genes.ends[101:499, 2:4]] = 20.0
    return genes


def test_every_rate_of_the_posterior_is_read_where_the_chance_is_no_slope():
    """Some dozens of fragments between the genes leave the rate unknown within an octave. The chance at the lowest, the
    middle and the highest of its fifteen quantiles is the same to six digits, and between them it falls by half. So three
    quantiles that agree say nothing of the others, and the chance is the mean of all fifteen."""
    genes, rate, shape = _saw_toothed(), 2.5149168172389544e-4, 40.0
    spread = 0.5 - 1.0 / shape
    at = gammaincinv(shape, MEDIANS) / shape
    assert at[-1] < 2.0 * at[0]
    each = np.array([genes.chance_at(rate * x, 1.0 / spread) for x in at])
    three = each[[0, 7, 14]]
    assert np.ptp(three) < 1e-5 and each.min() < three.min() - 0.3
    turns = np.diff(np.sign(np.diff(each)))
    assert (turns > 0).any() and (turns < 0).any()
    assert genes.chance_at(rate, 2.0, shape) == pytest.approx(each.mean(), abs=1e-12)
    assert abs(each.mean() - three.mean()) > 0.01


@pytest.mark.parametrize("n_threads", [2, 4, 0])
def test_the_chance_is_the_same_on_any_number_of_threads(n_threads):
    """Each thread takes whole rates and the mean is taken in their order, so no bit depends on how many there are."""
    for genes, rate, size, shape in (
        (_saw_toothed(), 2.5149168172389544e-4, 2.0, 40.0),
        (_probed(300, 9), 1e-3, 0.5, 0.5),
        (_probed(300, 9), 1e-3, 100.0, np.inf),
    ):
        alone = genes.chance_at(rate, size, shape)
        assert 0.0 < alone < 1.0
        assert genes.chance_at(rate, size, shape, n_threads) == alone


def test_what_is_unknown_of_the_rate_counts_once(monkeypatch):
    """Given a rate, an object's count scatters by the spread between places alone. The law's own size holds the rate's
    uncertainty too. At each rate that the chance is averaged over, that part is left out."""
    genes, seen = _probed(300, 9), []
    read = calibrate_module.background_chance

    def spied(counts, exposure, law):
        seen.append(law)
        return read(counts, exposure, law)

    monkeypatch.setattr(calibrate_module, "background_chance", spied)
    for spread, shape in ((0.35, 0.5), (0.35, 30_000.0), (0.0, 1.5)):
        seen.clear()
        got = genes.chance_at(1e-3, 1.0 / (spread + 1.0 / shape), shape)
        assert len(seen) == MEDIANS.size
        assert [1.0 / law.size for law in seen] == pytest.approx([spread] * len(seen), abs=1e-12)
        rates = np.exp([law.log_rate for law in seen])
        assert rates == pytest.approx(1e-3 * gammaincinv(shape, MEDIANS) / shape, rel=1e-12)
        known = 1.0 / spread if spread else np.inf
        assert got == pytest.approx(np.mean([genes.chance_at(r, known) for r in rates]), abs=1e-9)


def test_a_rate_that_is_known_is_one_rate():
    """There is no switch between a rate that is known and one that is not. As more fragments show it the fifteen quantiles
    close in on it. A background without room shows none, and is read once as well."""
    genes = _probed(100, 9)
    known = genes.chance_at(1.1e-3, 100.0)
    assert 0.0 < known < 1.0
    off = []
    for shape in (1e5, 1e8, 1e14):
        size = 1.0 / (0.01 + 1.0 / shape)
        off.append(abs(genes.chance_at(1.1e-3, size, shape) - known))
    assert off[0] < 1e-2 and off[1] < 1e-5 and off[2] < 1e-9
    bare = replace(genes.background, log_rate=-np.inf, size=np.inf, total_exposure=0.0)
    genes.background = replace(bare, rate_shape=0.5)
    assert genes.chance() == _on(genes, bare).chance()


def test_the_first_fragment_between_the_genes_does_not_decide():
    """One stretch between the genes has room for a fragment. Its first one triples the likeliest rate, and with that rate
    taken as known the library goes from captured to not captured. But one fragment leaves the rate unknown within a factor
    of ten or more, so the chance moves by less than half of that."""
    genes = _Genes(300)
    genes.strand = StrandBalance(KAPPA, 1000, False)
    genes.count[genes.parts[:, [1, 3]]] = genes.count[genes.ends] = 0.0
    genes.count[genes.ends[:180, 2:4]] = 12.0
    none, one = (background_law(np.array([k]), np.array([400.0]), 0.01) for k in (0.0, 1.0))
    assert none.rate_shape == 0.5 < one.rate_shape < 1.5
    known = [_on(genes, replace(law, rate_shape=np.inf)).chance() for law in (none, one)]
    assert known[0] - known[1] > 0.9
    before, after = (_on(genes, law).chance() for law in (none, one))
    assert 0.0 < before - after < 0.5 * (known[0] - known[1])
