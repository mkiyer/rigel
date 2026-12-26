"""The exons' own law of gDNA density: which exons teach it, and what it makes of a library with and without capture.

Probes are laid on exons, so how much gDNA an exon holds in a captured library is another matter than how much an intron
does. The library here is a few hundred two-exon genes between intergenic regions, half of them captured. A third of the
genes are silent, a third transcribed and spliced, and in a library with strands a third hold RNA with no spliced fragment
to vouch for it. Without strands nothing could tell such RNA from captured gDNA, and those genes are silent.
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
from rigel.config import CalibrationConfig
from rigel.types import Strand

CAL = importlib.import_module("rigel.calibration.calibrate")
LIVE, DEAD = StrandBalance(0.99, 10_000, False), StrandBalance(0.5, 10_000, False)
WEAK = StrandBalance(0.6, 10_000, False)  # six reads of ten on their own strand
N_GENES, LENGTH, SHORT = 300, 200, 150  # genes, and the bases of a gDNA and of an RNA fragment
INTERGENIC, EXON, INTRON = 5000, 500, 3000
BACKGROUND = 0.01  # gDNA fragments a start: 3 in an uncaptured exon, 28 in an intron
FOLD = 100.0
SILENT, SPLICED, QUIET = 0, 1, 2  # a quiet gene's RNA shows no splice
KIND = np.arange(N_GENES) % 3


def _library(strand, fold, seed=5):
    """Each gene's exons hold gDNA at ``fold`` times the background where it is captured, every second triple of genes."""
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
    kind = np.where((KIND == QUIET) & (not strand.live), SILENT, KIND)
    for g in range(N_GENES):
        on_plus, times = g % 2 == 0, fold if captured[g] else 1.0
        exon, intron = (BIT_EXON_POS, BIT_INTRON_POS) if on_plus else (BIT_EXON_NEG, BIT_INTRON_NEG)
        first = len(sig) + 1
        for signature, length, much, own in (
            (0, INTERGENIC, 1.0, 0.0),
            (exon, EXON, times, 400.0 * (kind[g] != SILENT)),
            (intron, INTRON, 1.0, 0.0),
            (exon, EXON, times, 400.0 * (kind[g] != SILENT)),
        ):
            sig.append(signature)
            size.append(length)
            held.append(gdna(length - LENGTH + 1, much) + rna(own, on_plus))
            edge.append(gdna(LENGTH - 1))
        if kind[g] == SPLICED:
            sj.append(
                (first, first + 2, int(Strand.POS if on_plus else Strand.NEG), 500.0, 500.0, 90.0)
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
    """``int64[genes, 2]``: the slots of each gene's two exons."""
    chain = parts.chain
    region = np.asarray(chain.kind) == REGION
    slot = np.empty(int(chain.n_regions_total), np.int64)
    slot[np.asarray(chain.obj_idx)[region]] = np.flatnonzero(region)
    g = np.arange(N_GENES)
    return np.stack([slot[4 * g + 1], slot[4 * g + 3]], axis=1)


def _mass(landscape, log_p, low, high):
    """The share of a law between ``low`` and ``high`` times the background."""
    fold = np.exp(landscape.log_rho) / BACKGROUND
    return float(np.exp(log_p)[(fold >= low) & (fold < high)].sum())


def _booked(belief, parts, slots):
    count = np.asarray(parts.geometry.unspliced_count, float).sum(axis=1)[slots]
    return float((np.asarray(belief.f_g)[slots] * count).sum() / count.sum())


def test_the_exons_law_holds_the_captured_level_and_the_other_one_does_not(monkeypatch):
    """Half of the exons hold a hundred times the background and no intron or intergenic region does. The exons' law has
    much of its mass there and the law of everything else next to none. So the silent captured exons are booked as the gDNA
    they are. Under these laws they are so without strands too, where nothing else says it, and read by the other law they
    are not."""
    parts, captured = _library(LIVE, FOLD)
    belief, landscape, _ = _solve(monkeypatch, parts, LIVE)
    assert _mass(landscape, landscape.exons, 30.0, 300.0) > 0.25
    assert _mass(landscape, landscape.logP, 30.0, 300.0) < 0.02
    silent = _exons(parts)[captured & (KIND == SILENT)]
    assert _booked(belief, parts, silent) > 0.97
    blind, _ = _library(DEAD, FOLD)
    monkeypatch.setattr(CAL, "_fit_gdna_hyperprior", lambda *_, **__: landscape)
    assert _booked(_solve(monkeypatch, blind, DEAD)[0], blind, silent) > 0.97
    one = lambda self: np.stack([self.logP] * 3)  # noqa: E731
    monkeypatch.setattr(DensityLandscape, "curves", one)
    assert _booked(_solve(monkeypatch, blind, DEAD)[0], blind, silent) < 0.9


def test_without_strands_only_a_law_can_tell_the_exons_apart(monkeypatch):
    """The same library without strands, and its gDNA alone. Before there is a law nothing measures an exon's gDNA, so the
    exons start from the law of everything else. It holds the captured ones' gDNA for RNA, and they do not teach another."""
    parts, _ = _library(DEAD, FOLD)
    _, landscape, _ = _solve(monkeypatch, parts, DEAD)
    assert _mass(landscape, landscape.exons, 30.0, 300.0) < 0.02


@pytest.mark.parametrize("strand", [LIVE, WEAK, DEAD], ids=["stranded", "weak", "unstranded"])
def test_where_nothing_is_captured_the_two_laws_agree(monkeypatch, strand):
    """With no capture the exons hold what everything else does. Their law starts from the other and has no reason to
    leave it, though many of them hold a hundred times their gDNA in RNA."""
    parts, _ = _library(strand, 1.0)
    _, landscape, _ = _solve(monkeypatch, parts, strand)
    for law in (landscape.logP, landscape.exons):
        assert _mass(landscape, law, 0.25, 4.0) > 0.95
        assert _mass(landscape, law, 4.0, np.inf) < 0.03


def test_rna_that_is_known_to_be_there_does_not_teach_a_library_without_strands():
    """Six exons with a composition from a neighbour, or only a bound, or neither, vouched for by a spliced fragment or
    not. With no strands only the ones that nothing vouches for teach, and only if something speaks for them. With strands
    each exon of one strand teaches, and one of both strands as if there were none. Before there is a law nothing but the
    strands is asked, and those only where they are kept well: kept in part they bound the gDNA as a neighbour does."""
    vouched = np.array([True, True, False, False, False, False])
    composed = np.array([True, False, True, False, False, True])
    splices = np.array([[9.0, 90.0], [9.0, 90.0], [0.0, 0.0], [0.0, 5.0], [3.0, 4.0], [0.0, 5.0]])
    statics = SimpleNamespace(
        free_pos=np.ones(6, bool), free_neg=np.array([0, 0, 0, 0, 0, 1], bool)
    )
    belief = SimpleNamespace(has_composition=composed)

    def teach(strand, law=SimpleNamespace()):
        inputs = SimpleNamespace(statics=statics, splices=splices, vouched=vouched, strand=strand)
        return CAL._SweepInputs.exon_speaks(inputs, belief, law).tolist()

    assert teach(DEAD) == [False, False, True, True, False, True]
    assert teach(LIVE) == [True, True, True, True, True, True]
    assert teach(DEAD, None) == [False] * 6
    assert teach(LIVE, None) == [True, True, True, True, True, False]
    assert teach(WEAK, None) == [False] * 6 and teach(WEAK) == teach(LIVE)
    statics.free_neg[:] = True
    assert teach(LIVE) == teach(DEAD) == [False, False, True, True, False, True]


def test_empty_exons_do_not_teach_alone_that_exons_hold_nothing(monkeypatch):
    """Where no exon with a fragment speaks, as in an annotation without an intron, the exons have no law of their own."""
    parts, _ = _library(DEAD, FOLD)
    count = np.asarray(parts.geometry.unspliced_count, float).sum(axis=1)
    assert (count[_exons(parts)] == 0.0).sum() > 5
    assert _solve(monkeypatch, parts, DEAD)[1].exons is not None
    speaks = CAL._SweepInputs.exon_speaks
    monkeypatch.setattr(
        CAL._SweepInputs, "exon_speaks", lambda *given: np.zeros_like(speaks(*given))
    )
    assert _solve(monkeypatch, parts, DEAD)[1].exons is None


def test_an_exon_with_no_fragment_teaches_that_it_holds_no_gdna(monkeypatch):
    """The exons handed to their own fit are those that speak and those that sequenced nothing, the latter as empty."""
    parts, _ = _library(DEAD, 1.0)
    calls, fit = [], CAL.fit_landscape

    def spy(count, mass, *args, **given):
        calls.append((np.asarray(count), np.asarray(mass), given))
        return fit(count, mass, *args, **given)

    monkeypatch.setattr(CAL, "fit_landscape", spy)
    _solve(monkeypatch, parts, DEAD)
    count = np.asarray(parts.geometry.unspliced_count, float).sum(axis=1)[_exons(parts)]
    assert (count == 0.0).sum() > 5
    # the first fit has no exons to read: without strands none is asked before there is a law
    assert [given.get("every", False) for *_, given in calls[:3]] == [False, False, True]
    booked, mass, exons = calls[2]
    assert np.count_nonzero(mass == 0.0) == np.count_nonzero(count == 0.0) == exons["anchor"].sum()
    assert not booked[exons["anchor"]].any()


def test_where_the_rest_cannot_be_fitted_the_exons_are_read_with_it():
    """Sixty exons of a tenth of a fragment a base and one intergenic region: a law of the rest would be that of one
    region, which is none. One law is then fitted to all that there is, and it lies where the exons' gDNA does."""
    parts = make_chain_parts(
        [0] + [BIT_EXON_POS] * 60, region_pos=[4.0] + [40.0] * 60, region_neg=[4.0] + [40.0] * 60
    )
    n = parts.chain.n_slots
    is_region = np.asarray(parts.chain.kind) == REGION
    belief = SimpleNamespace(
        f_g=np.ones(n),
        var_gdna=np.full(n, 0.05),
        error_gdna=np.full(n, 0.1),
        has_composition=np.ones(n, bool),
    )
    mass, eff = region_gdna_geometry(parts.geometry)
    fitted = CAL._fit_gdna_hyperprior(
        parts.chain, belief, parts.statics, mass, eff, exon_speaks=np.ones(n, bool)
    )
    assert fitted is not None and fitted.exons is None and fitted.n_train == is_region.sum()
    likeliest = np.exp(fitted.log_rho[np.argmax(fitted.logP)])
    at = np.flatnonzero(is_region)[1:]
    assert 0.8 < likeliest / np.mean(mass[at] / eff[at]) < 1.25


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
        f_g=np.ones(n), var_gdna=width, error_gdna=width, has_composition=np.isfinite(width)
    )
    anchors, fit = [], CAL.fit_landscape

    def spy(count, *args, anchor, **given):
        anchors.append(np.asarray(anchor))
        assert not np.asarray(count)[anchor].any()
        return fit(count, *args, anchor=anchor, **given)

    monkeypatch.setattr(CAL, "fit_landscape", spy)
    mass, eff = region_gdna_geometry(parts.geometry)
    CAL._fit_gdna_hyperprior(
        parts.chain, belief, parts.statics, mass, eff, exon_speaks=belief.has_composition
    )
    empty = [np.count_nonzero(count[of] == 0.0) for of in (~exon, exon)]
    assert [each.sum() for each in anchors] == empty and min(empty) > 5
    assert [each.size for each in anchors] == [np.count_nonzero(~exon), np.count_nonzero(exon)]


def test_the_solve_reads_the_witness_of_the_librarys_rna(monkeypatch):
    """The spliced genes hold 400 unspliced fragments on each exon and 90 spliced between the two. As RNA, those on an exon
    foretell as many spliced ones for each of the 149 starts across its junction as there are for each of its own 351
    starts, 170 in all. So in a library without strands some of them are likelier gDNA than they would be with no
    witness, on every such exon."""
    parts, _ = _library(DEAD, 1.0)
    _, _, inputs = _solve(monkeypatch, parts, DEAD)
    slots = _exons(parts)[KIND == SPLICED].ravel()
    count = np.asarray(parts.geometry.unspliced_count, float).sum(axis=1)[slots]
    seen, foretold = inputs.splices[slots].T
    np.testing.assert_allclose(foretold, count / (EXON - SHORT + 1.0) * (SHORT - 1.0), rtol=1e-12)
    assert np.all(seen >= 90.0) and np.median(foretold) > 1.5 * np.median(seen)
    mute = replace(inputs, splices=np.zeros_like(inputs.splices))
    read, without = (
        np.asarray(CAL._sweep(s, CAL._init_belief(s), None, None, {}).f_g)[slots]
        for s in (inputs, mute)
    )
    assert np.all(read[foretold > seen + 1.0] > without[foretold > seen + 1.0] + 0.01)


@pytest.mark.parametrize("strand", [LIVE, WEAK, DEAD], ids=["stranded", "weak", "unstranded"])
def test_a_sweep_is_asked_for_every_slot_that_is_read_of_it(monkeypatch, strand):
    """`calibrate` asks a refit's sweep for the slots the landscape's next fit can train on (`_SweepInputs.trains`), and the
    even-odds sweep for those no spliced molecule certifies. With every sweep asked for the whole chain, the last
    landscape, which every fit before it bears on, and the answer are the same to the bit: nothing that was not asked for
    is read."""
    parts, _ = _library(strand, FOLD)
    shipped, landscape, _ = _solve(monkeypatch, parts, strand)
    solve, asked = CAL.solve_chain, []

    def of_the_whole_chain(*args, **kw):
        asked.append(np.array(kw["asked"]))
        return solve(*args, **{**kw, "asked": None})

    monkeypatch.setattr(CAL, "solve_chain", of_the_whole_chain)
    whole, whole_landscape, _ = _solve(monkeypatch, parts, strand)
    held = np.asarray(parts.geometry.unspliced_count).sum(axis=1) > 0.0
    free = np.asarray(parts.statics.free_pos) | np.asarray(parts.statics.free_neg)
    answered = [int((a & held & free).sum()) for a in asked]
    assert max(answered[:-1]) < answered[-1] == int((held & free).sum())
    for name in ("log_rho", "logP", "exons"):
        assert np.array_equal(getattr(landscape, name), getattr(whole_landscape, name)), name
    for name in ("f_g", "f_pos", "f_neg", "var_gdna", "error_gdna"):
        assert np.array_equal(getattr(shipped, name), getattr(whole, name)), name
