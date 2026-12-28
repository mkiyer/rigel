"""The exons' own law of gDNA density: which exons train it, and what it makes of a library with and without capture.

Probes are laid on exons, so how much gDNA an exon holds in a captured library is another matter than how much an intron
does. The library here is a few hundred two-exon genes between intergenic regions, half of them captured. A third of the
genes are unexpressed, a third transcribed and spliced, and a third have no junction in the annotation. In a stranded
library the last hold RNA. Without strands nothing could distinguish it from captured gDNA, and they are unexpressed.
"""

from __future__ import annotations

import importlib
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest
from _synthetic import delta_pmf, make_chain_parts

from rigel.calibration.landscape import DensityLandscape
from rigel.calibration.region_chain import REGION
from rigel.calibration.region_geometry import region_gdna_geometry
from rigel.calibration.signature import (
    BIT_EXON_NEG,
    BIT_EXON_POS,
    BIT_INTRON_NEG,
    BIT_INTRON_POS,
)
from rigel.calibration.strand_balance import StrandBalance
from rigel.calibration.sweep import prepare_chain
from rigel.config import CalibrationConfig
from rigel.types import Strand

CAL = importlib.import_module("rigel.calibration.calibrate")
LIVE, DEAD = StrandBalance(0.99, 10_000, False), StrandBalance(0.5, 10_000, False)
# six reads of ten on their own strand, and one place's rate as far off as weakly stranded libraries show
WEAK = StrandBalance(0.6, 10_000, False, 0.05)
N_GENES, LENGTH, SHORT = (
    300,
    200,
    150,
)  # genes, and the bases of a gDNA and of an RNA fragment
INTERGENIC, EXON, INTRON = 5000, 500, 3000
BACKGROUND = 0.01  # gDNA fragments a start: 3 in an uncaptured exon, 28 in an intron
FOLD = 100.0
UNEXPRESSED, SPLICED, UNSPLICED = 0, 1, 2  # an unspliced gene has no junction
KIND = np.arange(N_GENES) % 3


def _library(strand, fold, seed=5, edges=1.0, introns=None, past=0.0):
    """Each gene's exons hold gDNA at ``fold`` times the background where it is captured, every second triple of genes.
    What crosses its outer edges is ``edges`` times the background there, and what crosses its exons' boundaries with
    the intron is ``introns`` times, as many unless given. RNA of the gene crosses those outer edges too, ``past`` times
    the background."""
    rng = np.random.default_rng(seed)
    kappa = float(strand.rna_sense_frac)
    sig, size, held, edge, sj = [], [], [], [], []

    def gdna(starts, times=1.0):
        n = rng.poisson(BACKGROUND * times * starts)
        plus = rng.binomial(n, 0.5)
        return np.array([plus, n - plus])

    def rna(mean, on_plus):
        n = rng.poisson(mean)
        sense = rng.binomial(n, kappa)
        return np.array([sense, n - sense] if on_plus else [n - sense, sense])

    captured = (np.arange(N_GENES) // 3) % 2 == 0
    kind = np.where((KIND == UNSPLICED) & (not strand.live), UNEXPRESSED, KIND)
    for g in range(N_GENES):
        on_plus, times = g % 2 == 0, fold if captured[g] else 1.0
        exon, intron = (BIT_EXON_POS, BIT_INTRON_POS) if on_plus else (BIT_EXON_NEG, BIT_INTRON_NEG)
        first = len(sig) + 1
        outer = edges if captured[g] else 1.0
        inner = outer if introns is None else introns if captured[g] else 1.0
        for signature, length, much, own, across, beyond in (
            (0, INTERGENIC, 1.0, 0.0, outer, past),
            (exon, EXON, times, 400.0 * (kind[g] != UNEXPRESSED), inner, 0.0),
            (intron, INTRON, 1.0, 0.0, inner, 0.0),
            (exon, EXON, times, 400.0 * (kind[g] != UNEXPRESSED), inner, 0.0),
            (intron, INTRON, 1.0, 0.0, inner, 0.0),
            (exon, EXON, times, 400.0 * (kind[g] != UNEXPRESSED), outer, past),
        ):
            sig.append(signature)
            size.append(length)
            held.append(gdna(length - LENGTH + 1, much) + rna(own, on_plus))
            edge.append(gdna(LENGTH - 1, across))
            if beyond and captured[g]:
                edge[-1] += rna(beyond * BACKGROUND * (LENGTH - 1), on_plus)
        if KIND[g] != UNSPLICED:
            seen = 90.0 * (kind[g] == SPLICED)
            for exon in (first, first + 2):
                sj.append(
                    (exon, exon + 2, int(Strand.POS if on_plus else Strand.NEG), 500.0, 500.0, seen)
                )
    sig.append(0)
    size.append(INTERGENIC)
    held.append(gdna(INTERGENIC - LENGTH + 1))
    held, edge = np.array(held, float), np.array(edge, float)
    parts = make_chain_parts(
        sig, region_size_bp=np.asarray(size, float), region_pos=held[:, 0], region_neg=held[:, 1],
        boundary_pos=edge[:, 0], boundary_neg=edge[:, 1], sj=sj,
        gdna_fl=delta_pmf(LENGTH, 400), rna_fl=delta_pmf(SHORT, 400),
    )  # fmt: skip
    return parts, captured


def _solve(monkeypatch, parts, strand):
    """Calibration's own inputs and solve on a chain built by hand; the belief, the landscape and the inputs."""
    for name, value in (
        ("build_region_chain", parts.chain),
        ("build_region_geometry", parts.geometry),
        ("build_region_statics", parts.statics),
        ("fit_strand_balance", strand),
    ):
        monkeypatch.setattr(CAL, name, lambda *a, _value=value, **k: _value)
    inputs = CAL._sweep_inputs(
        SimpleNamespace(ref_region_offsets=None, ref_boundary_offsets=None),
        parts.substrate, parts.region_arrays, parts.sj, delta_pmf(LENGTH, 400), delta_pmf(SHORT, 400),
        None, None, CalibrationConfig(),
    )  # fmt: skip
    belief, landscape = CAL._solve(inputs, None)
    return belief, landscape, inputs


def _exons(parts):
    """``int64[genes, 3]``: the slots of each gene's three exons."""
    chain = parts.chain
    region = np.asarray(chain.kind) == REGION
    slot = np.empty(int(chain.n_regions_total), np.int64)
    slot[np.asarray(chain.obj_idx)[region]] = np.flatnonzero(region)
    g = np.arange(N_GENES)
    return np.stack([slot[6 * g + part] for part in (1, 3, 5)], axis=1)


def _mass(landscape, log_p, low, high):
    """The share of a law between ``low`` and ``high`` times the background."""
    fold = np.exp(landscape.log_rho) / BACKGROUND
    return float(np.exp(log_p)[(fold >= low) & (fold < high)].sum())


def _gdna_share(belief, parts, slots):
    """The share of the slots' unspliced fragments that is assigned to gDNA."""
    count = np.asarray(parts.geometry.unspliced_count, float).sum(axis=1)[slots]
    return float((np.asarray(belief.f_g)[slots] * count).sum() / count.sum())


def test_the_exons_law_holds_the_captured_level_and_the_other_one_does_not(monkeypatch):
    """Half of the exons hold a hundred times the background and no intron or intergenic region does. The exons' law has
    much of its mass there and the law of everything else next to none. So the captured exons of the unexpressed genes are
    assigned to gDNA, which is all they hold. Under these laws those of the genes without a junction are so without
    strands too, where there is no other evidence of it, and read by the other law they are not."""
    parts, captured = _library(LIVE, FOLD)
    belief, landscape, _ = _solve(monkeypatch, parts, LIVE)
    assert _mass(landscape, landscape.exons, 30.0, 300.0) > 0.25
    assert _mass(landscape, landscape.logP, 30.0, 300.0) < 0.02
    unexpressed = _exons(parts)[captured & (KIND == UNEXPRESSED)]
    assert _gdna_share(belief, parts, unexpressed) > 0.97
    unstranded, _ = _library(DEAD, FOLD)
    bare = _exons(parts)[captured & (KIND == UNSPLICED)]
    monkeypatch.setattr(CAL, "_exons_raised", lambda *_: 1.0)
    monkeypatch.setattr(CAL, "_fit_gdna_hyperprior", lambda *_, **__: landscape)
    assert _gdna_share(_solve(monkeypatch, unstranded, DEAD)[0], unstranded, bare) > 0.97
    one = lambda self: np.stack([self.logP] * 3)  # noqa: E731
    monkeypatch.setattr(DensityLandscape, "curves", one)
    assert _gdna_share(_solve(monkeypatch, unstranded, DEAD)[0], unstranded, bare) < 0.9


@pytest.mark.parametrize("strand", [WEAK, DEAD], ids=["weak", "unstranded"])
def test_without_strands_the_exons_have_their_own_law_as_far_as_they_show_capture(
    monkeypatch, strand
):
    """The same library with weak strands or none. Exons with fewer splices than their fragments predict look captured,
    and in a library that nobody captured some hold RNA that the aligner misplaced. So the exons have a law of their own
    only as far as the library is seen to be captured where little RNA lies, at the ends of the exons."""
    for edges, own in ((1.0, False), (30.0, True)):
        parts, _ = _library(strand, FOLD, edges=edges)
        _, landscape, inputs = _solve(monkeypatch, parts, strand)
        assert (inputs.capture_weight > 0.99) if own else (inputs.capture_weight < 0.05)
        captured = _mass(landscape, landscape.exons, 30.0, 300.0)
        assert (captured > 0.3) if own else (captured < inputs.capture_weight)


@pytest.mark.parametrize("strand", [WEAK, DEAD], ids=["weak", "unstranded"])
def test_rna_past_the_genes_ends_is_not_taken_for_gdna(monkeypatch, strand):
    """RNA runs past the annotated ends of half of the genes, as in every library read against an annotation of coding
    sequences alone, and holds thirty times the background at their edges, on the genes' strands. The boundaries with the
    introns show that nobody captured the library. So such an edge counts for the gDNA of the background, both for the exon
    beside it and in the exons' law, but for the part of that law that the strands allow by themselves."""
    parts, _ = _library(strand, 1.0, past=30.0)
    _, landscape, inputs = _solve(monkeypatch, parts, strand)
    chance = inputs.exons_raised
    assert chance < 0.05
    count = np.asarray(parts.geometry.unspliced_count, float).sum(axis=1)
    told = np.asarray(inputs.message_geometry.unspliced_count, float).sum(axis=1)
    raised = np.flatnonzero(inputs.lock.share < 0.2)
    assert raised.size > 0.9 * N_GENES  # two edges of every second gene
    assert told[raised].sum() < 0.05 * count[raised].sum()
    gdna = np.asarray(inputs.lock.share)[raised] * count[raised]
    left = (1.0 - chance) * BACKGROUND * (LENGTH - 1)
    assert (gdna - chance * count[raised]).mean() == pytest.approx(left, rel=0.2)
    assert _mass(landscape, landscape.exons, 4.0, np.inf) < 0.03 + inputs.strand.information
    # captured, the same edges are gDNA whole
    parts, _ = _library(strand, 1.0, edges=30.0)
    inputs = _solve(monkeypatch, parts, strand)[2]
    assert inputs.exons_raised > 0.99
    assert np.asarray(inputs.lock.share).min() > 0.95


@pytest.mark.parametrize("strand", [LIVE, WEAK, DEAD], ids=["stranded", "weak", "unstranded"])
def test_where_nothing_is_captured_the_two_laws_agree(monkeypatch, strand):
    """With no capture the exons hold what everything else does. Their law starts from the other and has no reason to
    leave it, though many of them hold a hundred times their gDNA in RNA."""
    parts, _ = _library(strand, 1.0)
    _, landscape, _ = _solve(monkeypatch, parts, strand)
    for law in (landscape.logP, landscape.exons):
        assert _mass(landscape, law, 0.25, 4.0) > 0.92
        assert _mass(landscape, law, 4.0, np.inf) < 0.03


def test_an_exon_trains_as_far_as_its_gdna_is_known():
    """Six exons with a composition from a neighbour that rests on a count, or on strands, or only a bound, or nothing,
    their RNA certified by a spliced fragment or not. Where a count or a bound speaks and no fragment certifies RNA, the
    exon trains in full, whatever the strands. Where strands alone speak, those of an exon of one strand or a neighbour's,
    it trains as far as they keep their information, and not at all in a library without strands. Off the exons a
    certificate does not matter, and strands of the region's own speak only through its composition."""
    certified = np.array([True, True, False, False, False, False])
    counted = np.array([True, False, True, False, False, False])
    composed = np.array([True, False, True, False, False, True])
    splices = np.array([[9.0, 90.0], [9.0, 90.0], [0.0, 0.0], [0.0, 5.0], [3.0, 4.0], [3.0, 4.0]])
    both = np.array([0, 0, 0, 0, 0, 1], bool)
    belief = SimpleNamespace(has_composition=composed, counted=counted)

    def known(strand, region=CAL.RegionType.EXON, free_neg=both):
        statics = SimpleNamespace(
            free_pos=np.ones(6, bool), free_neg=free_neg, region_type=np.full(6, region)
        )
        inputs = SimpleNamespace(
            statics=statics, splices=splices, rna_certified=certified, strand=strand
        )
        inputs.one_strand = CAL._SweepInputs.one_strand.fget(inputs)
        return CAL._SweepInputs.known(inputs, belief).tolist()

    kept, good = WEAK.information, LIVE.information
    assert 0.0 < kept < 0.05 and good > 0.9
    assert known(DEAD) == [0.0, 0.0, 1.0, 1.0, 0.0, 0.0]
    assert known(WEAK) == [kept, kept, 1.0, 1.0, kept, kept]
    assert known(LIVE) == [good, good, 1.0, 1.0, good, good]
    assert known(LIVE, free_neg=np.ones(6, bool)) == [0.0, 0.0, 1.0, 1.0, 0.0, good]
    assert known(LIVE, CAL.RegionType.INTRON) == [1.0, 0.0, 1.0, 0.0, 0.0, good]
    assert known(DEAD, CAL.RegionType.INTRON) == [1.0, 0.0, 1.0, 0.0, 0.0, 0.0]


def test_where_no_exons_gdna_is_known_the_exons_read_what_lies_beside_them(monkeypatch):
    """Without strands or an intron, as in a bacterial genome, no exon that holds a fragment shows how much of it is gDNA.
    The empty exons alone would let no other hold any. The regions between the genes and the genes' edges hold gDNA
    alone, and the exons read their law."""
    parts, _ = _library(DEAD, FOLD)
    count = np.asarray(parts.geometry.unspliced_count, float).sum(axis=1)
    assert (count[_exons(parts)] == 0.0).sum() > 5
    known, exon = CAL._SweepInputs.known, np.zeros(count.size, bool)
    exon[_exons(parts).ravel()] = True
    monkeypatch.setattr(
        CAL._SweepInputs, "known", lambda *given: np.where(exon, 0.0, known(*given))
    )
    landscape = _solve(monkeypatch, parts, DEAD)[1]
    assert _mass(landscape, landscape.exons, 0.25, 4.0) > 0.92


def test_the_gene_edges_show_the_gdna_where_no_region_has_room(monkeypatch):
    """Genes that lie closer together than a fragment is long leave no region off the exons to read gDNA from. Their
    edges have room, and the law is fitted on them."""
    parts, _ = _library(DEAD, 1.0)
    belief, _, inputs = _solve(monkeypatch, parts, DEAD)
    region = np.asarray(parts.chain.kind) == REGION
    exon = np.zeros(region.size, bool)
    exon[_exons(parts).ravel()] = True
    room = np.where(region & ~exon, 0.0, inputs.eff_global)

    def fitted(chance):
        return CAL._fit_gdna_hyperprior(
            parts.chain, belief, parts.statics, inputs.mass_global, room,
            known=np.where(exon, 0.0, 1.0), captured=chance,
        )  # fmt: skip

    law = fitted(0.0)
    assert _mass(law, law.exons, 0.25, 4.0) > 0.8
    # nothing is left off the exons, where any density is then as likely as another
    assert np.ptp(law.logP) < 1e-9
    room[:] = 0.0
    assert fitted(1.0) is None  # no fragment fits anywhere


def test_an_exon_without_a_junction_is_offered_the_no_rna_hypothesis_as_far_as_capture_shows(
    monkeypatch,
):
    """Without strands no fragment could certify the RNA of an exon that has no junction, so that none does is no evidence
    against it. What can fill it with gDNA is capture, and the hypothesis is offered to it at the chance of that. As far as
    a library keeps its strands they would show the RNA, and it is offered to it. To any other object it is offered in
    full."""
    seen, fit = [], CAL.fit_presence
    monkeypatch.setattr(
        CAL,
        "fit_presence",
        lambda label, eligible, odds, offered: (
            seen.append((eligible, offered)) or fit(label, eligible, odds, offered)
        ),
    )

    def offered(strand, edges=1.0):
        parts, _ = _library(strand, FOLD, edges=edges)
        inputs = _solve(monkeypatch, parts, strand)[2]
        exons = _exons(parts)
        eligible, chance = seen.pop()
        held = np.asarray(parts.geometry.unspliced_count, float).sum(axis=1) > 0.0
        bare = exons[KIND == UNSPLICED].ravel()
        rest = held.copy()
        rest[bare] = False
        assert np.all(chance[rest] == 1.0) and eligible[rest].any()
        return chance[bare], eligible[bare] == held[bare], inputs.capture_weight

    chance, open_to, own = offered(DEAD)
    assert np.all(chance == own) and 0.0 < own < 0.05 and open_to.all()
    chance, open_to, own = offered(DEAD, edges=30.0)
    assert np.all(chance == own) and own > 0.99 and open_to.all()
    for strand in (WEAK, LIVE):
        chance, open_to, own = offered(strand)
        kept = strand.information
        assert np.all(chance == own) and kept < own < kept + 0.05 and open_to.all()


def test_only_an_exon_whose_junction_shows_no_splice_is_read_for_capture(monkeypatch):
    """Exons are read for capture where a splice could show RNA and none does: those of the unexpressed genes, not those of
    the spliced ones, nor those without a junction."""
    read, raised = [], CAL._exons_raised
    monkeypatch.setattr(
        CAL,
        "_exons_raised",
        lambda *given: read.append((given[5] > 0.0) & ~given[4]) or raised(*given),
    )
    parts, _ = _library(DEAD, FOLD, edges=30.0)
    _solve(monkeypatch, parts, DEAD)
    held = np.asarray(parts.geometry.unspliced_count, float).sum(axis=1) > 0.0
    expected = np.zeros(held.size, bool)
    expected[_exons(parts)[KIND == UNEXPRESSED].ravel()] = True
    np.testing.assert_array_equal(read[0], expected & held)


def test_a_boundary_between_two_exons_is_offered_the_hypothesis_as_they_are(monkeypatch):
    """Two transcripts of one exon each, on opposite strands, overlap. Nothing could certify RNA on the three regions they
    make, nor at the two boundaries between these. The hypothesis is offered to all five at the chance of capture."""
    seen, fit = [], CAL.fit_presence
    monkeypatch.setattr(
        CAL,
        "fit_presence",
        lambda label, eligible, odds, offered: (
            seen.append(offered) or fit(label, eligible, odds, offered)
        ),
    )
    monkeypatch.setattr(CAL, "_exons_raised", lambda *_: 0.25)
    gene = [BIT_EXON_POS, BIT_EXON_POS | BIT_EXON_NEG, BIT_EXON_NEG, 0]
    sig = [0] + gene * 40
    parts = make_chain_parts(
        sig, region_size_bp=1000.0, region_pos=40.0, region_neg=40.0, boundary_pos=9.0, boundary_neg=9.0,
        gdna_fl=delta_pmf(LENGTH, 400), rna_fl=delta_pmf(SHORT, 400),
    )  # fmt: skip
    inputs = _solve(monkeypatch, parts, DEAD)[2]
    inside = np.array([0, 0] + [1, 1, 1, 1, 1, 0, 0, 0] * 40, bool)[: seen[0].size]
    np.testing.assert_array_equal(inputs.exonic, inside)
    np.testing.assert_array_equal(seen[0], np.where(inside, 0.25, 1.0))


def test_an_edge_whose_gdna_is_unknown_does_not_train(monkeypatch):
    """What a raised edge holds of gDNA can be so uncertain that its density is unknown. Such an edge trains no law,
    as no such region does. An empty one holds none and trains."""
    parts, _ = _library(DEAD, 1.0, edges=30.0, introns=1.0)
    belief, _, inputs = _solve(monkeypatch, parts, DEAD)
    edge = CAL._gene_edges(parts.chain, parts.statics, inputs.eff_global)
    trained, fit = [], CAL.fit_landscape
    monkeypatch.setattr(
        CAL,
        "fit_landscape",
        lambda *a, **k: trained.append(np.asarray(a[0]).size) or fit(*a, **k),
    )

    def edges_that_train(error):
        trained.clear()
        errors = np.array(belief.error_gdna, float)
        errors[edge] = error
        CAL._fit_gdna_hyperprior(
            parts.chain, replace(belief, error_gdna=errors), parts.statics, inputs.mass_global,
            inputs.eff_global, known=inputs.known(belief), captured=0.0,
        )  # fmt: skip
        return trained[1] - trained[0]

    empty = int((np.asarray(inputs.mass_global)[edge] == 0.0).sum())
    assert edges_that_train(0.1) == edge.size == 2 * N_GENES
    assert edges_that_train(2.0) == empty > 0


@pytest.mark.parametrize("edges", [1.0, 30.0], ids=["uncaptured", "captured"])
def test_weak_strands_make_gdna_of_no_rna_in_a_library_that_nobody_captured(monkeypatch, edges):
    """Six reads of ten keep their strand, but the 40,000 of one exon without a junction lie on both strands alike, as
    those of a repeated RNA do. Taken at one rate for every place they are gDNA. But a place's rate differs from the
    library's by half of what that lies from one half, so its strands say little, however many fragments there are. Where
    nobody captured the library, gDNA lies as evenly there as elsewhere and cannot be so dense, and the exon's fragments
    are RNA. In a captured library gDNA can be so dense, and they are gDNA."""
    parts, _ = _library(WEAK, FOLD if edges > 1.0 else 1.0, edges=edges)
    exon = _exons(parts)[np.flatnonzero(KIND == UNSPLICED)[7], 0]
    count = parts.geometry.unspliced_count
    count[exon] = 20_000.0
    belief, _, inputs = _solve(monkeypatch, parts, WEAK)
    share, chance = float(np.asarray(belief.f_g)[exon]), inputs.exons_raised
    assert (chance > 0.9 and share > 0.9) if edges > 1.0 else (chance < 0.05 and share < 0.01)
    # and the messages between neighbours take them for as much evidence as they are
    view = prepare_chain(
        parts.chain, parts.statics, inputs.message_geometry, parts.region_arrays,
        strand=inputs.strand, policy=inputs.policy, block_slots=None,
    ).view  # fmt: skip
    assert view.strand_kept == WEAK.information


@pytest.mark.parametrize("fold", [1.0, FOLD], ids=["uncaptured", "captured"])
def test_strands_that_say_nothing_change_nothing(monkeypatch, fold):
    """Rates of one half and of a billionth beside it are the same library. With the second every place sends its
    neighbours what its strands say of the composition there. That is nothing, and does not keep the level of its gDNA
    from them."""
    parts, _ = _library(DEAD, fold, edges=30.0 if fold > 1.0 else 1.0)
    count = np.asarray(parts.geometry.unspliced_count, float).sum(axis=1)
    beside = StrandBalance(0.5 + 1e-9, 10_000, False)
    assert beside.live and not DEAD.live
    gdna = [np.asarray(_solve(monkeypatch, parts, s)[0].f_g) * count for s in (DEAD, beside)]
    # 462 of 158,041 fragments and 6,411 of 343,521 when it did
    assert np.abs(gdna[0] - gdna[1]).sum() < 1e-4 * count.sum()


def test_the_exons_law_moves_by_degrees_with_the_chance_of_capture(monkeypatch):
    """The exons are read by the mixture of their own law and of the law of everything that holds gDNA alone. For the
    second every exon counts as far as nobody captured the library, and for the first as far as it was captured and the
    exon's gDNA is known, with the law that they start from as one exon more."""
    parts, _ = _library(DEAD, FOLD, edges=30.0)
    belief, _, inputs = _solve(monkeypatch, parts, DEAD)
    fitted, fit = [], CAL.fit_landscape
    monkeypatch.setattr(
        CAL, "fit_landscape", lambda *a, **k: fitted.append(fit(*a, **k)) or fitted[-1]
    )

    def law(own):
        out = CAL._fit_gdna_hyperprior(
            parts.chain, belief, parts.statics, inputs.mass_global, inputs.eff_global,
            known=inputs.known(belief), captured=own,
        )  # fmt: skip
        return np.exp(out.exons)

    sure, never = law(1.0), law(0.0)
    half = law(0.3)
    known, exons = 0.3 * fitted[-1].weight, 0.7 * 3 * N_GENES
    assert 1.0 < fitted[-1].weight < 3 * N_GENES
    np.testing.assert_allclose(half, (known * sure + exons * never) / (known + exons), rtol=1e-9)
    assert np.abs(sure - never).sum() > 0.5


def test_an_exon_with_no_fragment_trains_as_one_that_holds_no_gdna(monkeypatch):
    """The exons handed to their own fit are those whose gDNA is known and those that sequenced nothing, the latter as
    empty."""
    parts, _ = _library(DEAD, 1.0)
    calls, fit = [], CAL.fit_landscape

    def spy(count, mass, *args, **given):
        calls.append((np.asarray(count), np.asarray(mass), given))
        return fit(count, mass, *args, **given)

    monkeypatch.setattr(CAL, "fit_landscape", spy)
    _solve(monkeypatch, parts, DEAD)
    count = np.asarray(parts.geometry.unspliced_count, float).sum(axis=1)[_exons(parts)]
    assert (count == 0.0).sum() > 5
    # each fit is one of the rest, one of the rest and the gene edges, and one of the exons
    assert [given["every"] for *_, given in calls[:3]] == [False, False, True]
    gdna, mass, exons = calls[2]
    assert np.count_nonzero(mass == 0.0) == np.count_nonzero(count == 0.0) == exons["anchor"].sum()
    assert not gdna[exons["anchor"]].any()


def _exons_law(count, known, captured=1.0, off=(4.0,)):
    """The laws fitted to exons that hold ``count`` fragments, 40 % of them gDNA, each known as far as ``known``, and to the
    regions off the exons, which hold ``off``, all of it gDNA; and the exons' densities."""
    count, off = np.asarray(count, float), np.asarray(off, float)
    parts = make_chain_parts(
        [0] * off.size + [BIT_EXON_POS] * count.size, region_pos=np.r_[off, count]
    )
    n, region = parts.chain.n_slots, np.asarray(parts.chain.kind) == REGION
    exon, far = np.zeros(n, bool), np.zeros(n)
    exon[np.flatnonzero(region)[off.size :]] = True
    far[exon] = known
    belief = SimpleNamespace(
        f_g=np.where(exon, 0.4, 1.0), var_gdna=np.full(n, 0.05), error_gdna=np.full(n, 0.1)
    )
    mass, eff = region_gdna_geometry(parts.geometry)
    law = CAL._fit_gdna_hyperprior(
        parts.chain, belief, parts.statics, mass, eff, known=np.where(exon, far, 1.0), captured=captured
    )  # fmt: skip
    return law, mass[exon] / eff[exon]


def _apart(a, b):
    """How much of one law lies elsewhere than in the other."""
    return 0.5 * float(np.abs(np.exp(a) - np.exp(b)).sum())


def test_the_exons_leave_the_law_of_one_region_for_where_their_gdna_lies():
    """Sixty exons whose gDNA is known, eight times as dense as in the one region off the exons. That region is enough for
    a law, and the exons' own lies where their gDNA does."""
    law, density = _exons_law(np.full(60, 80.0), 1.0)
    likeliest = np.exp(law.log_rho[[np.argmax(law.logP), np.argmax(law.exons)]])
    assert 0.8 < likeliest[1] / (0.4 * density[0]) < 1.25
    assert likeliest[0] < 0.2 * likeliest[1]


@pytest.mark.parametrize("last", ["empty", "known"])
def test_no_one_exon_sets_the_law_of_a_library_that_is_hardly_captured(last):
    """Sixty expressed exons whose gDNA their strands show for a hundredth, and one that sequenced nothing, or whose gDNA is
    known. That the library was captured is unlikely. Whether the last exon receives a fragment, or is known no better
    than the others, the law that the exons are read by stays where it is, that of everything else. Were what is known of
    the exons a law of its own at the chance of capture, that one exon would hold nearly all of it, and without it the
    sixty hundredths would."""
    count, known = np.full(61, 460.0), np.full(61, 0.01)
    if last == "empty":
        count[-1] = 0.0
    else:
        known[-1] = 1.0
    before = _exons_law(count, known, captured=0.1)[0]
    count[-1], known[-1] = max(count[-1], 1.0), 0.01
    after = _exons_law(count, known, captured=0.1)[0]
    common = _exons_law(count, 0.0, captured=0.0)[0].exons
    assert max(_apart(before.exons, after.exons), _apart(after.exons, common)) < 0.01


def test_exons_of_which_nothing_is_known_are_read_by_the_law_of_everything_else():
    """Captured or not, no exon shows where their gDNA lies, and they are read as what lies off them is. In a library that
    nobody captured that has the genes' edges in it."""
    count = np.full(60, 460.0)
    sure, never, perhaps = (_exons_law(count, 0.0, chance)[0] for chance in (1.0, 0.0, 0.5))
    assert _apart(sure.exons, sure.logP) < 0.01
    assert _apart(perhaps.exons, never.exons) < 0.02


def test_a_region_that_sequenced_nothing_is_an_anchor_of_the_law_it_belongs_to(monkeypatch):
    """That a region holds no gDNA is known for certain, whatever its composition, so it counts in full: an intron's or an
    intergenic region's for the law of the rest, and an exon's for the exons'."""
    rng = np.random.default_rng(5)
    signature = np.array([0, BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS] * 40 + [0])
    count = rng.poisson(1.5, signature.size).astype(float)
    parts = make_chain_parts(signature, region_pos=count)
    n, exon = parts.chain.n_slots, signature == BIT_EXON_POS
    # nothing is known of what is not there
    width = np.where(np.asarray(parts.geometry.unspliced_count).sum(axis=1) > 0.0, 0.1, np.inf)
    belief = SimpleNamespace(
        f_g=np.ones(n),
        var_gdna=width,
        error_gdna=width,
        has_composition=np.isfinite(width),
    )
    anchors, fit = [], CAL.fit_landscape

    def spy(count, *args, anchor, **given):
        anchors.append(np.asarray(anchor))
        assert not np.asarray(count)[anchor].any()
        return fit(count, *args, anchor=anchor, **given)

    monkeypatch.setattr(CAL, "fit_landscape", spy)
    mass, eff = region_gdna_geometry(parts.geometry)
    CAL._fit_gdna_hyperprior(
        parts.chain,
        belief,
        parts.statics,
        mass,
        eff,
        known=belief.has_composition.astype(float),
    )
    empty = [np.count_nonzero(count[of] == 0.0) for of in (~exon, exon)]
    assert [each.sum() for each in anchors] == empty and min(empty) > 5
    assert [each.size for each in anchors] == [np.count_nonzero(~exon), np.count_nonzero(exon)]


def test_the_solve_reads_the_splice_evidence_as_far_as_capture_is_possible(monkeypatch):
    """The spliced genes hold 400 unspliced fragments on each exon and 90 spliced at each junction. As RNA, those on an
    exon predict as many spliced ones for each of the 149 starts across a junction of it as there are for each of its own
    351 starts, 170 in all at an outer exon and twice as many at the inner one. In a library that was captured some of them are likelier gDNA than they would be without the
    splice evidence, on every such exon. gDNA cannot be so dense where nobody captured the library, so there a splice
    that is missing says nothing, and in between it says as much as the chance of capture."""
    parts, _ = _library(DEAD, 1.0)
    _, _, inputs = _solve(monkeypatch, parts, DEAD)
    slots = _exons(parts)[KIND == SPLICED].ravel()
    count = np.asarray(parts.geometry.unspliced_count, float).sum(axis=1)[slots]
    seen, expected = inputs.splices[slots].T
    junctions = np.tile([1.0, 2.0, 1.0], slots.size // 3)
    np.testing.assert_allclose(
        expected, junctions * count / (EXON - SHORT + 1.0) * (SHORT - 1.0), rtol=1e-12
    )
    assert np.all(seen >= 90.0) and np.median(expected) > 1.5 * np.median(seen)
    short = expected > seen + 1.0

    def gdna(chance, **changes):
        s = replace(inputs, exons_raised=chance, **changes)
        return np.asarray(CAL._sweep(s, CAL._init_belief(s), None, None, {}).f_g)[slots][short]

    never, perhaps, surely = (
        gdna(chance) - gdna(chance, splices=np.zeros_like(inputs.splices))
        for chance in (0.0, 0.5, 1.0)
    )
    np.testing.assert_array_equal(never, 0.0)
    assert np.all(perhaps > 0.003) and np.all(surely > perhaps + 0.003)


@pytest.mark.parametrize("strand", [LIVE, WEAK, DEAD], ids=["stranded", "weak", "unstranded"])
def test_every_slot_that_is_read_of_a_sweep_is_requested(monkeypatch, strand):
    """`calibrate` requests of a refit's sweep the slots the landscape's next fit can train on (`_SweepInputs.trains`),
    and of the even-odds sweep those no spliced molecule certifies. With the whole chain requested of every sweep, the
    last landscape, which depends on every fit before it, and the result are the same to the bit: nothing that was not
    requested is read."""
    parts, _ = _library(strand, FOLD)
    shipped, landscape, _ = _solve(monkeypatch, parts, strand)
    solve, requested = CAL.solve_chain, []

    def of_the_whole_chain(*args, **kw):
        requested.append(np.array(kw["requested"]))
        return solve(*args, **{**kw, "requested": None})

    monkeypatch.setattr(CAL, "solve_chain", of_the_whole_chain)
    whole, whole_landscape, _ = _solve(monkeypatch, parts, strand)
    held = np.asarray(parts.geometry.unspliced_count).sum(axis=1) > 0.0
    free = np.asarray(parts.statics.free_pos) | np.asarray(parts.statics.free_neg)
    solved = [int((a & held & free).sum()) for a in requested]
    assert max(solved[:-1]) < solved[-1] == int((held & free).sum())
    for name in ("log_rho", "logP", "exons"):
        assert np.array_equal(getattr(landscape, name), getattr(whole_landscape, name)), name
    for name in ("f_g", "f_pos", "f_neg", "var_gdna", "error_gdna"):
        assert np.array_equal(getattr(shipped, name), getattr(whole, name)), name


@pytest.mark.parametrize("gaps", [1, 2, 3])
def test_a_small_reference_has_a_law_as_well(monkeypatch, gaps):
    """One gene of 3,000 fragments of RNA, a second one beside it, and one to three stretches between them that hold
    nothing. No strand shows what the fragments are. That gDNA would lie in the stretches as well does, and whether the
    second gene holds a fragment or none makes no difference to the first."""
    signature = {
        1: [BIT_EXON_POS, 0, BIT_EXON_POS],
        2: [0, BIT_EXON_POS, 0, BIT_EXON_POS],
        3: [0, BIT_EXON_POS, 0, BIT_EXON_POS, 0],
    }[gaps]
    first = signature.index(BIT_EXON_POS)

    def gdna(beyond):
        held = np.zeros(len(signature))
        held[first], held[first + 2] = 1500.0, beyond
        parts = make_chain_parts(
            signature, region_size_bp=1500.0, region_pos=held, region_neg=held // 3
        )
        return float(np.asarray(_solve(monkeypatch, parts, DEAD)[0].f_g)[2 * first])

    assert gdna(0.0) == pytest.approx(gdna(1.0), abs=0.01) and gdna(0.0) < 0.2


@pytest.mark.parametrize("chance", [0.0, 1.0], ids=["uncaptured", "captured"])
def test_introns_make_gdna_of_an_exon_only_where_capture_can_have_put_it_there(monkeypatch, chance):
    """Three hundred genes of three exons hold the background's gDNA and nothing else, but for one exon of 40,000 fragments,
    ten thousand times the background. No strand or junction shows what they are. The introns beside it hold gDNA alone,
    and an exon is told that its fragments are of the same kind. In a captured library they can be. Where nobody captured
    it gDNA lies on an exon as densely as beside it, so these are RNA, whatever the introns hold."""
    rng = np.random.default_rng(5)
    signature, size = [], []
    for g in range(300):
        exon, intron = [(BIT_EXON_POS, BIT_INTRON_POS), (BIT_EXON_NEG, BIT_INTRON_NEG)][g % 2]
        signature += [0, exon, intron, exon, intron, exon]
        size += [INTERGENIC, EXON, INTRON, EXON, INTRON, EXON]
    size = np.array([*size, INTERGENIC], float)

    def gdna(starts):
        n = rng.poisson(BACKGROUND * starts)
        plus = rng.binomial(n, 0.5)
        return plus.astype(float), (n - plus).astype(float)

    held, edge, at = (
        gdna(size - LENGTH + 1),
        gdna(np.full(size.size - 1, LENGTH - 1.0)),
        6 * 150 + 1,
    )
    held[0][at] = held[1][at] = 20_000.0
    parts = make_chain_parts(
        [*signature, 0], region_size_bp=size, region_pos=held[0], region_neg=held[1],
        boundary_pos=edge[0], boundary_neg=edge[1],
        gdna_fl=delta_pmf(LENGTH, 400), rna_fl=delta_pmf(SHORT, 400),
    )  # fmt: skip
    monkeypatch.setattr(CAL, "_exons_raised", lambda *_: chance)
    share = float(np.asarray(_solve(monkeypatch, parts, DEAD)[0].f_g)[2 * at])
    assert share > 0.8 if chance else share < 0.01
