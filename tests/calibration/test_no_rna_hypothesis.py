"""The no-RNA hypothesis: an object holds RNA with its class's probability, and otherwise is gDNA whole.

ψ's reference, Beta(½, ½), answers "how much of this object is RNA" and has a density, so with nothing against it the
median it reads lies inside (0, 1): an object that holds gDNA alone is booked short of whole however deep the library.
The hypothesis asks the question before it, "is there RNA here at all", with a point mass at ``f_g = 1`` whose prior
weight is the share of the object's annotation class that holds none.

The first half reads the kernel's atom through `sweep.solve_chain` on hand-built slots. The second runs the whole
solve (`calibrate._sweep_inputs` and `_solve`) on a library of two-exon genes in which some are silent, some are
transcribed and spliced, and some are transcribed with no spliced molecule to vouch for them.
"""

from __future__ import annotations

import importlib
from types import SimpleNamespace

import numpy as np
import pytest
from _synthetic import delta_pmf, make_chain_parts
from scipy.special import expit, logsumexp

from rigel.calibration.diagnostics import SweepDiagnostics
from rigel.calibration.gdna_density import BackgroundLaw
from rigel.calibration.messages.silent import SilentPolicy
from rigel.calibration.messages.transfer import TransferPolicy
from rigel.calibration.region_chain import REGION
from rigel.calibration.region_geometry import init_beliefs
from rigel.calibration.signature import (
    BIT_EXON_NEG,
    BIT_EXON_POS,
    BIT_INTRON_NEG,
    BIT_INTRON_POS,
)
from rigel.calibration.strand_balance import StrandBalance
from rigel.calibration.sweep import solve_chain
from rigel.config import CalibrationConfig
from rigel.types import Strand

CAL = importlib.import_module("rigel.calibration.calibrate")

KAPPA = 0.99
LIVE = StrandBalance(KAPPA, 10_000, False)
DEAD = StrandBalance(0.5, 10_000, False)

# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# The kernel: the atom in one slot's solve
# ══════════════════════════════════════════════════════════════════════════════════════════════════════

N_GRID, WINDOW = 101, 10.0
STEP = 2.0 * WINDOW / (N_GRID - 1)
#: the lattice term of an atom's weight: its prior odds are carried onto ψ's scale by π/step
LATTICE = float(np.log(np.pi / STEP))


def _exons(plus, minus):
    """One-exon + genes between intergenic regions, exon ``k`` holding ``plus[k]`` and ``minus[k]`` unspliced fragments
    by genome strand. Returns the chain parts and each exon's slot."""
    n = len(plus)
    signatures = [0] + [BIT_EXON_POS, 0] * n
    pos, neg = np.zeros(2 * n + 1), np.zeros(2 * n + 1)
    pos[1::2], neg[1::2] = plus, minus
    parts = make_chain_parts(signatures, region_pos=pos, region_neg=neg)
    return parts, 2 * (1 + 2 * np.arange(n))


def _sweep(
    parts,
    strand,
    *,
    atom=None,
    atom_out=None,
    n_threads=1,
    block_slots=None,
    policy=None,
    diagnostics=None,
    window=WINDOW,
    gdna_prior=None,
    background=None,
):
    belief = init_beliefs(
        parts.geometry,
        parts.statics,
        rna_sense_frac=strand.rna_sense_frac,
        n_grid=N_GRID,
        logodds_window=window,
    )
    return solve_chain(
        parts.chain,
        parts.statics,
        parts.geometry,
        belief,
        parts.region_arrays,
        strand=strand,
        n_grid=N_GRID,
        logodds_window=window,
        gdna_prior=gdna_prior,
        background=background,
        policy=SilentPolicy() if policy is None else policy,
        atom=atom,
        atom_out=atom_out,
        n_threads=n_threads,
        block_slots=block_slots,
        diagnostics=diagnostics,
    )


def test_an_object_whose_strands_say_no_rna_reads_whole_with_the_atom_and_short_without_it():
    """A + exon of a κ = 0.99 library holding 50 fragments on each strand: RNA would put 99 in 100 on one, so the
    strands say there is none. Without the atom the reference's density keeps the median short of 1. With an atom at
    even prior odds, "no RNA" wins the posterior, so the median is exactly 1."""
    parts, slot = _exons([50.0], [50.0])
    n = int(parts.chain.n_slots)
    without = _sweep(parts, LIVE)
    odds = np.full(n, np.nan)
    with_atom = _sweep(parts, LIVE, atom=np.full(n, LATTICE), atom_out=odds)
    assert without.f_g[slot[0]] < 0.98, without.f_g[slot[0]]
    assert with_atom.f_g[slot[0]] == 1.0
    assert with_atom.f_pos[slot[0]] == with_atom.f_neg[slot[0]] == 0.0
    # the posterior prefers "no RNA", by a few to one: the strands' evidence at this depth
    assert 1.0 < odds[slot[0]] < 3.0, odds[slot[0]]
    np.testing.assert_allclose(
        with_atom.f_pos + with_atom.f_neg + with_atom.f_g, 1.0, rtol=0, atol=1e-12
    )


def test_an_object_whose_strands_show_rna_keeps_it_under_any_atom():
    """The same exon holding 99 fragments on its sense strand and 1 on the other is RNA. "No RNA" predicts an even
    split, so its posterior odds are far below even, and an atom of a thousand to one in its favour leaves the exon's
    gDNA under a tenth."""
    parts, slot = _exons([99.0], [1.0])
    n = int(parts.chain.n_slots)
    odds = np.full(n, np.nan)
    even = _sweep(parts, LIVE, atom=np.full(n, LATTICE), atom_out=odds)
    assert odds[slot[0]] < -40.0, odds[slot[0]]
    heavy = _sweep(parts, LIVE, atom=np.full(n, LATTICE + np.log(1000.0)))
    assert even.f_g[slot[0]] < 0.1 and heavy.f_g[slot[0]] < 0.1, (even.f_g, heavy.f_g)


def test_with_no_evidence_the_posterior_odds_are_the_prior_odds():
    """An unstranded library's strands say nothing and nothing else speaks here, so the posterior is the prior: the
    atom's posterior odds against the finite lattice equal its prior odds."""
    parts, slot = _exons([30.0, 4.0], [30.0, 3.0])
    n = int(parts.chain.n_slots)
    for prior in (0.0, np.log(4.0), -np.log(9.0)):
        odds = np.full(n, np.nan)
        _sweep(parts, DEAD, atom=np.full(n, prior + LATTICE), atom_out=odds)
        np.testing.assert_allclose(odds[slot], prior, rtol=0, atol=1e-11)


def _median(mass, lam, quantile=0.5):
    """The read-out's ½-quantile of a λ posterior: the lattice mass as a histogram on λ's midpoint edges, the crossing
    bin interpolated, mapped through σ (the kernel's ``posterior_median``, written out)."""
    cdf = np.concatenate([[0.0], np.cumsum(mass / mass.sum())])
    j = int(np.clip((cdf < quantile).sum(), 1, lam.shape[0]))
    edges = np.concatenate(
        [[lam[0] - 0.5 * STEP], 0.5 * (lam[:-1] + lam[1:]), [lam[-1] + 0.5 * STEP]]
    )
    t = (quantile - cdf[j - 1]) / (cdf[j] - cdf[j - 1])
    return float(expit(edges[j - 1] + t * (edges[j] - edges[j - 1])))


@pytest.mark.parametrize("prior", [1.0e-4, -1.0e-4, 1.5, -2.0, 1_000.0])
def test_the_read_out_is_the_mixtures(prior):
    """A discrete point at 1 has zero log fraction and takes no width on the continuous grid."""
    parts, slot = _exons([6.0], [5.0])
    n = int(parts.chain.n_slots)
    lam = np.linspace(-WINDOW, WINDOW, N_GRID)
    f = expit(lam)
    mass = np.sqrt(f * (1.0 - f))
    slab = float(expit(-prior))
    p = slab * mass / mass.sum()
    variance = float((p * np.log(f) ** 2).sum() - (p * np.log(f)).sum() ** 2)
    got = _sweep(parts, DEAD, atom=np.full(n, prior + LATTICE))
    median = 1.0 if slab < 0.5 else _median(mass, lam, 0.5 / slab)
    assert got.f_g[slot[0]] == pytest.approx(median, rel=1e-12)
    assert got.var_gdna[slot[0]] == pytest.approx(variance, rel=1e-9)


@pytest.mark.parametrize("plus,minus", [(1_000_150, 999_850), (90_000, 10_000)])
def test_deep_strand_odds_use_the_balanced_endpoint_in_log_space(plus, minus):
    """Evaluate the null at exactly p=1/2, including a Bayes factor too small to exponentiate."""
    parts, slot = _exons([plus], [minus])
    total = plus + minus
    i = slot[0]
    lam = np.linspace(-WINDOW, WINDOW, N_GRID)
    fg = expit(lam)
    log_ref = -0.5 * (np.logaddexp(0, lam) + np.logaddexp(0, -lam))
    # the binomial strand term at each cell's split, and at the null's p = ½
    split = 0.5 * fg + KAPPA * (1 - fg)
    strand = plus * np.log(split) + minus * np.log1p(-split)
    null = total * np.log(0.5)
    expected = null - logsumexp(strand + log_ref) + logsumexp(log_ref)
    odds = np.full(int(parts.chain.n_slots), np.nan)
    _sweep(parts, LIVE, atom=np.full_like(odds, LATTICE), atom_out=odds)
    assert odds[i] == pytest.approx(expected, rel=1e-10, abs=1e-10)


@pytest.mark.parametrize("log_odds", [-3.0, 3.0])
def test_deep_refinement_conditions_on_the_original_atom_odds(log_odds):
    """Give the same very sharp slab either decision, just by changing the atom prior."""
    plus, minus = 73_520, 26_480
    parts, slot = _exons([plus], [minus])
    n = int(parts.chain.n_slots)
    bf = np.full(n, np.nan)
    i = slot[0]
    _sweep(parts, LIVE, atom=np.full(n, LATTICE), atom_out=bf)
    # Compute the coarse log Bayes factor independently and set a non-negligible atom.
    grid = np.linspace(-WINDOW, WINDOW, N_GRID)
    f = expit(grid)
    p = KAPPA * (1 - f) + 0.5 * f
    ll = plus * np.log(p) + minus * np.log1p(-p)
    ref = 0.5 * np.log(f * (1 - f))
    expected = (plus + minus) * np.log(0.5) + logsumexp(ref) - logsumexp(ll + ref)
    assert bf[i] == pytest.approx(expected, abs=1e-9)
    odds = np.full(n, np.nan)
    fit = _sweep(parts, LIVE, atom=np.full(n, LATTICE - expected + log_odds), atom_out=odds)
    assert odds[i] == pytest.approx(log_odds, abs=1e-9)
    # Integrate the continuous component on a much finer grid, preserving those odds.
    lam = np.linspace(-1.0, 1.0, 40_001)
    f = expit(lam)
    p = KAPPA * (1 - f) + 0.5 * f
    ll = plus * np.log(p) + minus * np.log1p(-p) + 0.5 * np.log(f * (1 - f))
    mass = np.exp(ll - logsumexp(ll)) * expit(-log_odds)
    median = 1.0 if log_odds > 0 else _median(mass, lam, 0.5 / expit(-log_odds))
    variance = np.dot(mass, np.log(f) ** 2) - np.dot(mass, np.log(f)) ** 2
    assert fit.f_g[i] == pytest.approx(median, abs=1e-5)
    assert fit.var_gdna[i] == pytest.approx(variance, rel=1e-5)


def test_both_strand_odds_integrate_the_tilt_on_its_full_measure():
    """Compare a narrow RNA tilt peak and the wide null to an independent full-domain integral."""
    from scipy.integrate import quad

    signatures = [0, BIT_EXON_POS | BIT_EXON_NEG, 0]
    n = 200_000
    parts = make_chain_parts(signatures, region_pos=[0, n // 2, 0], region_neg=[0, n // 2, 0])
    lam = np.linspace(-WINDOW, WINDOW, N_GRID)
    log_ref = -0.5 * (np.logaddexp(0, lam) + np.logaddexp(0, -lam))
    # Balanced counts: against the null's p = ½, a tilt τ at slope a = (κ − ½)(1 − f_g) has the binomial likelihood
    # ratio (4p(1 − p))^(n/2) = (1 − 4a²τ²)^(n/2).
    slope2 = ((KAPPA - 0.5) * expit(-lam)) ** 2
    mixed = np.array(
        [
            2
            / np.pi
            * quad(
                lambda theta: np.exp(0.5 * n * np.log1p(-4 * a2 * np.sin(theta) ** 2)), 0, np.pi / 2
            )[0]
            for a2 in slope2
        ]
    )
    likelihood = (mixed + 2 * np.exp(0.5 * n * np.log1p(-4 * slope2))) / 3
    expected = logsumexp(log_ref) - logsumexp(log_ref + np.log(likelihood))
    odds = np.full(int(parts.chain.n_slots), np.nan)
    _sweep(parts, LIVE, atom=np.full_like(odds, LATTICE), atom_out=odds)
    assert odds[2] == pytest.approx(expected, abs=1e-8)


def test_null_reads_the_full_intron_count_and_density_on_a_short_lattice():
    parts = make_chain_parts([0, BIT_INTRON_POS, 0], region_pos=[0, 15, 0], region_neg=[0, 15, 0])
    slot, count, window = 2, 30, 1.8
    exposure = parts.geometry.eff_gdna[slot]
    log_density = np.log(count / exposure)
    landscape = SimpleNamespace(
        log_rho=log_density + np.array([-10.0, 1.0]), logP=np.array([-20.0, 2.0])
    )
    mean = 12.0
    background = BackgroundLaw(np.log(mean / exposure), 1.0, 1, exposure, 0.1, mean / exposure, 1.0)
    lam = np.linspace(-window, window, N_GRID)
    fg = expit(lam)

    def likelihood(f):
        # At size 1 the count law is geometric. The mode at zero is outside every cell.
        geometric = -np.log1p(mean) + count * f * (np.log(mean) - np.log1p(mean))
        abundance = np.logaddexp(np.log(0.9) + geometric, np.log(0.1 / (count + 1)))
        return 2 * np.log(f) + abundance

    reference = np.sqrt(fg * (1.0 - fg))
    expected = likelihood(1.0) - logsumexp(likelihood(fg), b=reference / reference.sum())
    odds = np.full(int(parts.chain.n_slots), np.nan)
    _sweep(
        parts,
        DEAD,
        atom=np.full_like(odds, np.log(np.pi / (lam[1] - lam[0]))),
        atom_out=odds,
        window=window,
        gdna_prior=landscape,
        background=background,
    )
    assert odds[slot] == pytest.approx(expected, abs=1e-11)


def test_the_posterior_odds_move_one_for_one_with_the_prior_odds():
    """The odds read back are the prior odds times the object's Bayes factor, so at even prior odds they are the Bayes
    factor, and any other prior shifts them by exactly its own log odds."""
    parts, slot = _exons([50.0, 9.0, 99.0], [50.0, 2.0, 1.0])
    n = int(parts.chain.n_slots)
    even, shifted = np.full(n, np.nan), np.full(n, np.nan)
    _sweep(parts, LIVE, atom=np.full(n, LATTICE), atom_out=even)
    _sweep(parts, LIVE, atom=np.full(n, LATTICE + 2.5), atom_out=shifted)
    np.testing.assert_allclose(shifted[slot] - even[slot], 2.5, rtol=0, atol=1e-9)


def test_an_atom_can_only_add_weight_to_gdna():
    """The atom is mass at ``f_g = 1`` and nowhere else, so no slot's gDNA share falls when it is added, at any depth
    or strand split, and the composition still closes."""
    rng = np.random.default_rng(3)
    plus = rng.integers(0, 80, 200).astype(float)
    minus = rng.integers(0, 80, 200).astype(float)
    parts, slot = _exons(plus, minus)
    n = int(parts.chain.n_slots)
    for strand in (LIVE, DEAD):
        without = _sweep(parts, strand)
        with_atom = _sweep(parts, strand, atom=np.full(n, LATTICE + rng.normal(0.0, 2.0, n)))
        assert np.all(with_atom.f_g >= without.f_g)
        assert np.any(with_atom.f_g[slot] > without.f_g[slot] + 0.01)
        held = slot[(plus + minus) > 0.0]
        np.testing.assert_allclose(
            (with_atom.f_pos + with_atom.f_neg + with_atom.f_g)[held], 1.0, rtol=0, atol=1e-12
        )


def test_no_atom_is_the_solve_without_one_bit_for_bit():
    """An atom of −∞ is no hypothesis: the belief is the one a sweep handed no atom returns, to the bit on every field,
    and the odds read back are −∞ at every slot the sweep solved. A slot it did not solve (a locked one, an empty one)
    is not written."""
    rng = np.random.default_rng(11)
    plus = rng.integers(0, 60, 64).astype(float)
    minus = rng.integers(0, 60, 64).astype(float)
    plus[:4] = minus[:4] = 0.0  # empty exons: not solved
    parts, slot = _exons(plus, minus)
    n = int(parts.chain.n_slots)
    plain = _sweep(parts, LIVE)
    odds = np.full(n, np.nan)
    none = _sweep(parts, LIVE, atom=np.full(n, -np.inf), atom_out=odds)
    for field in ("f_pos", "f_neg", "f_g", "var_gdna"):
        assert np.array_equal(getattr(none, field), getattr(plain, field), equal_nan=True), field
    solved = np.zeros(n, bool)
    solved[slot[4:]] = True
    assert np.all(odds[solved] == -np.inf) and np.all(np.isnan(odds[~solved]))


def test_the_atom_is_read_per_slot_in_every_block_and_at_every_thread_count():
    """Each slot reads its own atom: of two identical exons, the one handed an atom reads whole and the other does
    not, and each is written its own odds. The atom is part of one slot's own solve, so the answer and the odds are
    the same to the bit with the chain as one block, cut into blocks of a few loci, and with those blocks on three
    threads."""
    parts, slot = _exons([40.0] * 300, [40.0] * 300)
    n = int(parts.chain.n_slots)
    atom = np.full(n, -np.inf)
    atom[slot[::2]] = LATTICE
    odds = np.full(n, np.nan)
    got = _sweep(parts, LIVE, atom=atom, atom_out=odds)
    assert np.all(got.f_g[slot[::2]] == 1.0) and np.all(got.f_g[slot[1::2]] < 0.98)
    assert np.all(odds[slot[::2]] > 0.0) and np.all(odds[slot[1::2]] == -np.inf)
    for n_threads in (1, 3):
        odds_cut = np.full(n, np.nan)
        cut = _sweep(parts, LIVE, atom=atom, atom_out=odds_cut, n_threads=n_threads, block_slots=7)
        assert np.array_equal(cut.f_g, got.f_g), n_threads
        assert np.array_equal(cut.var_gdna, got.var_gdna, equal_nan=True), n_threads
        assert np.array_equal(odds_cut, odds, equal_nan=True), n_threads


@pytest.mark.parametrize("name", ["atom", "atom_out"])
def test_an_atom_array_of_another_length_is_refused(name):
    """The kernel reads and writes one value per slot; an array of any other length would be read past its end."""
    parts, _ = _exons([5.0], [5.0])
    n = int(parts.chain.n_slots)
    arrays = dict(atom=np.full(n, LATTICE), atom_out=np.full(n, np.nan))
    arrays[name] = arrays[name][:-1].copy()
    with pytest.raises(ValueError, match="one value per slot"):
        _sweep(parts, LIVE, **arrays)


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# The whole solve
# ══════════════════════════════════════════════════════════════════════════════════════════════════════

N_GENES = 600
INTERGENIC, EXON, INTRON, FRAGMENT = 4000, 1000, 3000, 200
BACKGROUND = 1.5e-2  # gDNA per placement: 12 fragments an exon, 42 an intron, 3 a boundary
EXON_RNA = 900  # unspliced RNA fragments per exon of a transcribed gene
INTRON_RNA = 450  # … in its intron
BOUNDARY_RNA = 36  # … across each exon|intron boundary
JUNCTION = 80  # spliced molecules across the intron of a spliced gene
#: each gene's kind, in a fixed cycle of ten: four silent (gDNA alone), three transcribed and spliced, two transcribed
#: with no spliced molecule, and one whose only RNA is spliced (its exons hold gDNA alone, and its junction vouches
#: for them)
SILENT, SPLICED, UNSPLICED, QUIET = 0, 1, 2, 3
KIND = np.array(
    [SILENT, SPLICED, UNSPLICED, SILENT, SPLICED, QUIET, SILENT, UNSPLICED, SPLICED, SILENT]
)[np.arange(N_GENES) % 10]
LEAKY = StrandBalance(0.7, 10_000, False)


def _library(seed: int, strand: StrandBalance):
    """``N_GENES`` two-exon genes of alternating strand, an intergenic region before each and after the last. gDNA
    lands at ``BACKGROUND`` per placement everywhere, its strands balanced. A transcribed gene's exons, intron and
    exon|intron boundaries hold unspliced RNA on its strand at κ; the junction of a spliced gene, and of one whose only
    RNA is spliced, carries ``JUNCTION`` molecules."""
    rng = np.random.default_rng(seed)
    kappa = float(strand.rna_sense_frac)
    sig, size, plus, minus, b_plus, b_minus, sj = [], [], [], [], [], [], []

    def gdna(placements):
        g = rng.poisson(BACKGROUND * placements)
        p = rng.binomial(g, 0.5)
        return np.array([p, g - p])

    def rna(n, on_plus):
        s = rng.binomial(n, kappa)
        return np.array([s, n - s] if on_plus else [n - s, s])

    def region(signature, length, counts):
        sig.append(signature)
        size.append(length)
        plus.append(counts[0])
        minus.append(counts[1])

    def boundary(counts):
        b_plus.append(counts[0])
        b_minus.append(counts[1])

    for k in range(N_GENES):
        on_plus = k % 2 == 0
        exon, intron = (BIT_EXON_POS, BIT_INTRON_POS) if on_plus else (BIT_EXON_NEG, BIT_INTRON_NEG)
        transcribed = KIND[k] in (SPLICED, UNSPLICED)

        def held(placements, n_rna):
            return gdna(placements) + (rna(n_rna, on_plus) if transcribed else 0)

        region(0, INTERGENIC, gdna(INTERGENIC - FRAGMENT + 1))
        boundary(gdna(FRAGMENT - 1))
        first = len(sig)
        region(exon, EXON, held(EXON - FRAGMENT + 1, EXON_RNA))
        boundary(held(FRAGMENT - 1, BOUNDARY_RNA))
        region(intron, INTRON, held(INTRON - FRAGMENT + 1, INTRON_RNA))
        boundary(held(FRAGMENT - 1, BOUNDARY_RNA))
        region(exon, EXON, held(EXON - FRAGMENT + 1, EXON_RNA))
        boundary(gdna(FRAGMENT - 1))
        if KIND[k] in (SPLICED, QUIET):
            strand_code = int(Strand.POS if on_plus else Strand.NEG)
            sj.append((first, first + 2, strand_code, 100.0, 100.0, float(JUNCTION)))
    region(0, INTERGENIC, gdna(INTERGENIC - FRAGMENT + 1))
    return make_chain_parts(
        sig,
        region_size_bp=np.asarray(size, float),
        region_pos=np.asarray(plus, float),
        region_neg=np.asarray(minus, float),
        boundary_pos=np.asarray(b_plus, float),
        boundary_neg=np.asarray(b_minus, float),
        sj=sj,
        gdna_fl=delta_pmf(FRAGMENT, 400),
        rna_fl=delta_pmf(150, 400),
    )


def _solve(monkeypatch, parts, strand: StrandBalance):
    """The whole solve on ``parts``: calibration's own inputs and its phases, the chain and its geometry handed in
    where `calibrate` would build them from a payload."""
    monkeypatch.setattr(CAL, "build_region_chain", lambda *a, **k: parts.chain)
    monkeypatch.setattr(CAL, "build_region_geometry", lambda *a, **k: parts.geometry)
    monkeypatch.setattr(CAL, "build_region_statics", lambda *a, **k: parts.statics)
    monkeypatch.setattr(CAL, "fit_strand_balance", lambda *a, **k: strand)
    payload = SimpleNamespace(ref_region_offsets=None, ref_boundary_offsets=None)
    inputs = CAL._sweep_inputs(
        payload,
        parts.substrate,
        parts.region_arrays,
        None,
        delta_pmf(FRAGMENT, 400),
        delta_pmf(150, 400),
        None,
        None,
        CalibrationConfig(),
    )
    belief, _ = CAL._solve(inputs, None)
    return belief


def _solve_without_the_hypothesis(monkeypatch, parts, strand: StrandBalance):
    """The solve with every class's share of objects that hold RNA at 1: no slot has an atom, so the final sweep is the
    refits' own. The line the hypothesis is read against."""
    with monkeypatch.context() as patch:
        patch.setattr(CAL, "fit_presence", lambda label, *a, **k: np.ones(np.shape(label)[0]))
        return _solve(patch, parts, strand)


def _slots(parts):
    """The library's slots by role, each ``(gene, …)``: a gene's two exons, its intron, and the two exon|intron
    boundaries; every slot's unspliced count; and whether the sweep solves the slot."""
    kind = np.asarray(parts.chain.kind)
    obj = np.asarray(parts.chain.obj_idx)
    region_slot = np.flatnonzero(kind == REGION)[np.argsort(obj[kind == REGION])]
    boundary_slot = np.flatnonzero(kind != REGION)[np.argsort(obj[kind != REGION])]
    g = np.arange(N_GENES)
    count = np.asarray(parts.geometry.unspliced_count, np.float64).sum(axis=1)
    admits = np.asarray(parts.statics.free_pos, bool) | np.asarray(parts.statics.free_neg, bool)
    return SimpleNamespace(
        exon=np.stack([region_slot[4 * g + 1], region_slot[4 * g + 3]], axis=1),
        intron=region_slot[4 * g + 2],
        inner=np.stack([boundary_slot[4 * g + 1], boundary_slot[4 * g + 2]], axis=1),
        count=count,
        solved=admits & (count > 0.0),
    )


def _booked(belief, s, slots):
    """The share of ``slots``' fragments the solve booked as gDNA."""
    slots = np.ravel(slots)
    return float((np.asarray(belief.f_g)[slots] * s.count[slots]).sum() / s.count[slots].sum())


def _silent(s):
    """The silent genes' objects by class: their exons, introns and exon|intron boundaries."""
    silent = KIND == SILENT
    return (
        ("exons", s.exon[silent]),
        ("introns", s.intron[silent]),
        ("exon|intron boundaries", s.inner[silent]),
    )


@pytest.mark.parametrize(
    "policy", [SilentPolicy(), TransferPolicy(kappa=KAPPA)], ids=["silent", "transfer"]
)
def test_nothing_before_the_final_solve_reads_the_atom(policy):
    """Only a sweep's final solve reads the atom. The self-solve, the precision of each slot's own evidence read at
    it, the rows the message layer delivers and the bit that says a slot holds a composition are the same to the bit
    with an atom at every slot and with none, on a chain whose genes exchange messages; the final solve is not."""
    parts = _library(7, LIVE)
    n = int(parts.chain.n_slots)
    plain_seen, atom_seen = SweepDiagnostics(), SweepDiagnostics()
    plain = _sweep(parts, LIVE, policy=policy, diagnostics=plain_seen)
    with_atom = _sweep(
        parts, LIVE, policy=policy, atom=np.full(n, LATTICE + 3.0), diagnostics=atom_seen
    )
    assert int((with_atom.f_g > plain.f_g + 0.01).sum()) > 500
    assert np.array_equal(atom_seen.fg_loc, plain_seen.fg_loc)
    assert np.array_equal(atom_seen.tau_lam, plain_seen.tau_lam)
    assert np.array_equal(with_atom.has_composition, plain.has_composition)
    if policy.name == "transfer":
        assert plain_seen.lam_rows is not None and np.any(plain_seen.lam_rows != 0.0)
        assert np.array_equal(atom_seen.lam_rows, plain_seen.lam_rows)


def test_objects_holding_gdna_alone_with_no_spliced_molecule_read_whole(monkeypatch):
    """A silent gene's exons, intron and exon|intron boundaries hold gDNA alone, and nothing spliced vouches for them.
    Their strands are even, which RNA at κ = 0.99 could not leave them, and each class is booked gDNA whole: over 99
    fragments in 100, where the solve without the hypothesis books 94 to 96."""
    parts = _library(7, LIVE)
    belief = _solve(monkeypatch, parts, LIVE)
    s = _slots(parts)
    for name, slots in _silent(s):
        assert _booked(belief, s, slots) > 0.99, (name, _booked(belief, s, slots))
    without = _solve_without_the_hypothesis(monkeypatch, parts, LIVE)
    for name, slots in _silent(s):
        assert _booked(without, s, slots) < 0.97, (name, _booked(without, s, slots))


@pytest.mark.parametrize("strand", [LEAKY, DEAD], ids=["0.70", "unstranded"])
def test_a_weak_or_dead_strand_channel_still_closes_most_of_the_shortfall(monkeypatch, strand):
    """ "No RNA" predicts an even strand split at every κ, so nothing in it reads the protocol. At κ = 0.70 the strands
    say less per fragment, and at κ = ½ nothing: the two hypotheses' strand terms are then equal and the density terms
    decide alone. The silent genes' objects sit at the library's own gDNA density, which "gDNA whole" explains, and
    the fragments they are booked short of whole fall by more than half in every class."""
    parts = _library(7, strand)
    belief = _solve(monkeypatch, parts, strand)
    without = _solve_without_the_hypothesis(monkeypatch, parts, strand)
    s = _slots(parts)
    for name, slots in _silent(s):
        short, short_without = 1.0 - _booked(belief, s, slots), 1.0 - _booked(without, s, slots)
        assert short_without > 0.05, (name, short_without)
        assert short < 0.5 * short_without, (name, short, short_without)


@pytest.mark.parametrize("strand", [LIVE, LEAKY, DEAD], ids=["0.99", "0.70", "unstranded"])
def test_the_hypothesis_moves_no_slot_away_from_gdna(monkeypatch, strand):
    """The atom is mass at ``f_g = 1`` in a slot's final solve and nowhere else, and no message reads it. So against
    the solve without the hypothesis no slot books less gDNA, some book more, and a slot the hypothesis does not
    reach (a locked one, an empty one, a certified one) is the same to the bit."""
    parts = _library(7, strand)
    belief = _solve(monkeypatch, parts, strand)
    without = _solve_without_the_hypothesis(monkeypatch, parts, strand)
    s = _slots(parts)
    assert np.all(belief.f_g >= without.f_g)
    assert int((belief.f_g > without.f_g + 0.01).sum()) > 500
    certified = np.zeros(int(parts.chain.n_slots), bool)
    certified[np.ravel(s.exon[np.isin(KIND, (SPLICED, QUIET))])] = True
    untouched = ~s.solved | certified
    assert untouched.sum() > 2000 and (s.solved & certified).sum() == 2 * int(
        np.isin(KIND, (SPLICED, QUIET)).sum()
    )
    for field in ("f_pos", "f_neg", "f_g", "var_gdna"):
        assert np.array_equal(
            getattr(belief, field)[untouched], getattr(without, field)[untouched], equal_nan=True
        ), field


def test_an_uncertified_object_that_holds_rna_keeps_it(monkeypatch):
    """A gene transcribed without a spliced molecule is in the same classes as the silent genes and has an atom as
    they do. Its own strands refute "no RNA", so its exons and intron keep their RNA: they book about the gDNA they
    hold, 12 fragments in 912 and 42 in 492, exactly as the solve without the hypothesis does."""
    parts = _library(7, LIVE)
    belief = _solve(monkeypatch, parts, LIVE)
    without = _solve_without_the_hypothesis(monkeypatch, parts, LIVE)
    s = _slots(parts)
    unspliced = KIND == UNSPLICED
    assert _booked(belief, s, s.exon[unspliced]) < 0.03
    assert _booked(belief, s, s.intron[unspliced]) < 0.10
    for slots in (s.exon[unspliced], s.intron[unspliced]):
        assert _booked(belief, s, slots) == pytest.approx(_booked(without, s, slots), abs=1e-6)


def test_a_certified_object_has_no_atom(monkeypatch):
    """A gene whose only RNA is spliced: its exons hold a few fragments of gDNA and nothing else unspliced, exactly as
    a silent gene's do, and its junction's molecules lie in them. A spliced molecule is the proof that an object holds
    RNA, so these exons are never read as RNA-free: they are booked short of whole, where a silent gene's are booked
    whole. Removing certification also changes the class's training set. Some of these quiet exons then read 1."""
    parts = _library(7, LIVE)
    s = _slots(parts)
    quiet, silent = KIND == QUIET, KIND == SILENT
    belief = _solve(monkeypatch, parts, LIVE)
    without = _solve_without_the_hypothesis(monkeypatch, parts, LIVE)
    slots = s.exon[quiet]
    np.testing.assert_array_equal(belief.f_g[slots], without.f_g[slots])
    assert _booked(belief, s, s.exon[quiet]) < 0.95, _booked(belief, s, s.exon[quiet])
    assert _booked(belief, s, s.exon[silent]) > 0.99
    monkeypatch.setattr(CAL, "certified", lambda chain, *a, **k: np.zeros(int(chain.n_slots), bool))
    knocked = _solve(monkeypatch, parts, LIVE)
    assert np.all(knocked.f_g[slots] >= belief.f_g[slots])
    assert np.any((knocked.f_g[slots] == 1.0) & (belief.f_g[slots] < 1.0))


def test_one_sweep_at_even_odds_then_the_final_sweep_at_the_fitted_shares(monkeypatch):
    """The hypothesis's own two sweeps, read off what `calibrate` hands `solve_chain`. The refits' sweeps carry no
    atom. Then one sweep under the last landscape holds an atom at even prior odds at every slot that is solved and
    not certified, and at no other, and the odds it writes are what the fit reads. The last sweep, whose belief is the
    answer, holds each of those slots' atoms at its class's fitted share on its own lattice's step."""
    parts = _library(7, LIVE)
    sweeps, fits = [], []
    solve, fit = CAL.solve_chain, CAL.fit_presence

    def spy_solve(*args, **kw):
        belief = solve(*args, **kw)
        sweeps.append(
            SimpleNamespace(
                atom=None if kw["atom"] is None else np.array(kw["atom"]),
                atom_out=kw["atom_out"],
                lattice=float(np.log(np.pi * (kw["n_grid"] - 1) / (2.0 * kw["logodds_window"]))),
                landscape=kw["gdna_prior"],
                belief=belief,
            )
        )
        return belief

    def spy_fit(label, eligible, log_odds):
        presence = fit(label, eligible, log_odds)
        fits.append(
            SimpleNamespace(eligible=np.array(eligible), log_odds=log_odds, presence=presence)
        )
        return presence

    monkeypatch.setattr(CAL, "solve_chain", spy_solve)
    monkeypatch.setattr(CAL, "fit_presence", spy_fit)
    belief = _solve(monkeypatch, parts, LIVE)
    *refits, even, final = sweeps
    (fitted,) = fits
    assert len(refits) == CalibrationConfig().calib_refit_iters
    assert all(q.atom is None and q.atom_out is None for q in refits)
    assert even.landscape is not None and final.landscape is even.landscape
    assert all(q.landscape is not even.landscape for q in refits)

    s = _slots(parts)
    certified = np.zeros(int(parts.chain.n_slots), bool)
    certified[np.ravel(s.exon[np.isin(KIND, (SPLICED, QUIET))])] = True
    eligible = s.solved & ~certified
    assert np.array_equal(fitted.eligible, eligible) and (s.solved & certified).sum() == 480
    np.testing.assert_allclose(even.atom[eligible], even.lattice, rtol=1e-12)
    assert np.all(np.isneginf(even.atom[~eligible]))
    assert even.atom_out is fitted.log_odds and np.all(
        np.isfinite(fitted.log_odds[eligible]) | np.isneginf(fitted.log_odds[eligible])
    )

    share = fitted.presence
    held = share < 1.0
    assert not held[~eligible].any() and held.sum() > 1000
    assert np.unique(share[held]).shape[0] >= 3 and not np.any(share[held] == 0.5)
    np.testing.assert_allclose(
        final.atom[held], np.log((1.0 - share[held]) / share[held]) + final.lattice, rtol=1e-12
    )
    assert np.all(np.isneginf(final.atom[~held])) and final.atom_out is None
    assert belief is final.belief
