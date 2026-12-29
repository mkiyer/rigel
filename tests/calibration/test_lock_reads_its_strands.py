"""A locked object reads its strands, and its count beside them.

An object whose annotation admits no RNA strand is locked as gDNA. Where a stranded library puts one-stranded fragments
on it (a transcript the annotation ends too soon, a read placed at the wrong copy of a duplicated sequence), its two
strands show that they are not gDNA: gDNA lands on either strand evenly. The lock then holds what its strands can share,
and the exon beside a locked boundary is not floored at the boundary's count. Where every locked object is balanced the
lock stands as it was. What lies above the background's count is gDNA at the chance that such an excess is: the chance of
capture where the strands say nothing, and what the library's own objects show where they do.

Each test runs the whole solve (`calibrate._sweep_inputs` and `_solve`) on a library of one-exon genes between
intergenic regions, so every exon has a locked boundary on each side.
"""

from __future__ import annotations

import importlib
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest
from _synthetic import delta_pmf, make_chain_parts

from rigel.calibration.region_chain import BOUNDARY, REGION
from rigel.calibration.signature import BIT_EXON_NEG, BIT_EXON_POS
from rigel.calibration.strand_balance import StrandBalance
from rigel.config import CONSTANTS, CalibrationConfig

CAL = importlib.import_module("rigel.calibration.calibrate")

KAPPA = 0.99
LIVE = StrandBalance(KAPPA, 10_000, False)
DEAD = StrandBalance(0.5, 10_000, False)
N_GENES = 400
INTERGENIC, EXON, FRAGMENT = 4000, 1000, 200
BACKGROUND = 5e-3  # gDNA per placement
RNA = 2000  # unspliced RNA fragments per exon
OVERHANG = 40  # one-stranded fragments on a marked gene's right boundary
BEYOND = 60  # … and in the intergenic region beyond it
MARKED = np.arange(N_GENES) % 20 == 7  # one gene in twenty


def _library(seed: int, *, overhang: bool, strand: StrandBalance):
    """``N_GENES`` one-exon genes of alternating strand, an intergenic region before each and after the last. gDNA
    lands at ``BACKGROUND`` per placement everywhere, its strands balanced; each exon holds ``RNA`` fragments on its
    strand at κ. With ``overhang`` a marked gene's right boundary and the region beyond it also hold fragments on the
    gene's own strand, as a transcript running past its annotated end would leave them."""
    rng = np.random.default_rng(seed)
    kappa = float(strand.rna_sense_frac)
    sig, size, plus, minus, b_plus, b_minus = [], [], [], [], [], []

    def gdna(placements):
        g = rng.poisson(BACKGROUND * placements)
        p = rng.binomial(g, 0.5)
        return p, g - p

    def rna(n, on_plus):
        s = rng.binomial(n, kappa)
        return (s, n - s) if on_plus else (n - s, s)

    def add(target_plus, target_minus, counts):
        target_plus.append(counts[0])
        target_minus.append(counts[1])

    def both(a, b):
        return a[0] + b[0], a[1] + b[1]

    for k in range(N_GENES):
        on_plus = k % 2 == 0
        marked_before = overhang and k > 0 and bool(MARKED[k - 1])
        before = gdna(INTERGENIC - FRAGMENT + 1)
        if marked_before:
            before = both(before, rna(BEYOND, (k - 1) % 2 == 0))
        sig.append(0)
        size.append(INTERGENIC)
        add(plus, minus, before)
        add(b_plus, b_minus, gdna(FRAGMENT - 1))  # the gene's left boundary
        sig.append(BIT_EXON_POS if on_plus else BIT_EXON_NEG)
        size.append(EXON)
        add(plus, minus, both(gdna(EXON - FRAGMENT + 1), rna(RNA, on_plus)))
        right = gdna(FRAGMENT - 1)
        if overhang and MARKED[k]:
            right = both(right, rna(OVERHANG, on_plus))
        add(b_plus, b_minus, right)
    last = gdna(INTERGENIC - FRAGMENT + 1)
    if overhang and MARKED[N_GENES - 1]:
        last = both(last, rna(BEYOND, (N_GENES - 1) % 2 == 0))
    sig.append(0)
    size.append(INTERGENIC)
    add(plus, minus, last)
    return make_chain_parts(
        sig,
        region_size_bp=np.asarray(size, float),
        region_pos=np.asarray(plus, float),
        region_neg=np.asarray(minus, float),
        boundary_pos=np.asarray(b_plus, float),
        boundary_neg=np.asarray(b_minus, float),
        gdna_fl=delta_pmf(FRAGMENT, 400),
        rna_fl=delta_pmf(150, 400),
    )


def _solve(monkeypatch, parts, strand: StrandBalance):
    """The whole solve on ``parts``: calibration's own inputs and its two phases, the chain and its geometry handed in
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
        parts.sj,
        delta_pmf(FRAGMENT, 400),
        delta_pmf(150, 400),
        None,
        None,
        CalibrationConfig(),
    )
    belief, _ = CAL._solve(inputs, None)
    return belief, inputs


def _slots(parts):
    """The library's slots by role: each gene's exon and its right boundary, and every locked slot."""
    kind = np.asarray(parts.chain.kind)
    obj = np.asarray(parts.chain.obj_idx)
    region_slot = np.flatnonzero(kind == REGION)[np.argsort(obj[kind == REGION])]
    boundary_slot = np.flatnonzero(kind == BOUNDARY)[np.argsort(obj[kind == BOUNDARY])]
    genes = np.arange(N_GENES)
    locked = ~(np.asarray(parts.statics.free_pos, bool) | np.asarray(parts.statics.free_neg, bool))
    return SimpleNamespace(
        exon=region_slot[2 * genes + 1],
        right=boundary_slot[2 * genes + 1],
        beyond=region_slot[2 * genes + 2],
        locked=locked,
        count=np.asarray(parts.geometry.unspliced_count, np.float64).sum(axis=1),
    )


def test_one_stranded_fragments_on_a_locked_boundary_are_not_gdna(monkeypatch):
    """A marked gene's right boundary holds about forty fragments on the gene's strand and one of gDNA. Its strands
    cannot share them, so a few of its fragments are assigned to gDNA, not forty; and the region beyond, with sixty more
    on one strand over nineteen of gDNA, is assigned about its gDNA."""
    parts = _library(11, overhang=True, strand=LIVE)
    belief, _ = _solve(monkeypatch, parts, LIVE)
    s = _slots(parts)
    gdna_count = np.asarray(belief.f_g) * s.count
    assert gdna_count[s.right[MARKED]].mean() < 0.25 * s.count[s.right[MARKED]].mean(), (
        gdna_count[s.right[MARKED]].mean(),
        s.count[s.right[MARKED]].mean(),
    )
    expected = BACKGROUND * (INTERGENIC - FRAGMENT + 1)
    assert gdna_count[s.beyond[MARKED]].mean() < 2.0 * expected, (
        gdna_count[s.beyond[MARKED]].mean(),
        expected,
    )


def test_the_remainder_is_rna_on_the_genes_strand_and_the_lock_has_no_location(monkeypatch):
    """What a marked boundary's strands cannot share is assigned to RNA of the strand it sits on, the gene's, so the
    simplex closes. Where its other strand holds one fragment or none, its share is a fragment or two give or take as
    much: wider than the landscape's location floor, so the boundary does not train the landscape."""
    parts = _library(11, overhang=True, strand=LIVE)
    belief, _ = _solve(monkeypatch, parts, LIVE)
    s = _slots(parts)
    f_pos, f_neg, f_g = (np.asarray(x) for x in (belief.f_pos, belief.f_neg, belief.f_g))
    np.testing.assert_allclose((f_pos + f_neg + f_g)[s.locked], 1.0, rtol=0, atol=1e-12)
    plus_gene = np.arange(N_GENES) % 2 == 0
    on_plus, on_minus = s.right[MARKED & plus_gene], s.right[MARKED & ~plus_gene]
    assert np.all(f_pos[on_plus] > 0.5) and np.all(f_neg[on_plus] < 0.05)
    assert np.all(f_neg[on_minus] > 0.5) and np.all(f_pos[on_minus] < 0.05)
    var = np.asarray(belief.var_gdna)
    marked = s.right[MARKED]
    bare = np.asarray(parts.geometry.unspliced_count, np.float64)[marked].min(axis=1) <= 1.0
    assert bare.sum() >= 10 and np.all(var[marked[bare]] > CONSTANTS.landscape.located_var), (
        bare.sum(),
        var[marked[bare]].min(),
    )
    assert np.all(np.isfinite(var[s.locked]))
    np.testing.assert_allclose(
        np.asarray(belief.error_gdna)[s.locked] ** 2, var[s.locked], rtol=1e-12
    )


def test_the_exon_beside_it_is_not_floored_at_its_count(monkeypatch):
    """The edge rule takes an exon to hold at least its locked boundary's gDNA density. With the overhang counted as gDNA
    a marked gene's exon should then hold 160 fragments of it, and is assigned tens against its own strands; with the
    boundary reading its strands the exon is assigned what the unmarked genes' exons are, within a factor of two."""
    parts = _library(11, overhang=True, strand=LIVE)
    belief, _ = _solve(monkeypatch, parts, LIVE)
    s = _slots(parts)
    gdna_count = np.asarray(belief.f_g) * s.count
    marked, plain = gdna_count[s.exon[MARKED]].mean(), gdna_count[s.exon[~MARKED]].mean()
    assert marked < 2.0 * plain, (marked, plain)


def test_a_lock_holding_only_gdna_keeps_it(monkeypatch):
    """gDNA until proven otherwise. In the same library the locked objects that hold only gDNA keep it: a boundary's
    one or two fragments are no evidence against the lock, and an intergenic region's nineteen are one-sided only by
    chance. The departed twentieth costs either kind a fragment or two in a hundred; a lock holding one fragment keeps
    it."""
    parts = _library(11, overhang=True, strand=LIVE)
    belief, _ = _solve(monkeypatch, parts, LIVE)
    s = _slots(parts)
    plain = s.locked.copy()
    plain[s.right[MARKED]] = False
    plain[s.beyond[MARKED]] = False
    gdna_count = np.asarray(belief.f_g) * s.count
    is_region = np.asarray(parts.chain.kind) == REGION
    for name, sel in (("regions", plain & is_region), ("boundaries", plain & ~is_region)):
        assert gdna_count[sel].sum() > 0.97 * s.count[sel].sum(), (
            name,
            gdna_count[sel].sum(),
            s.count[sel].sum(),
        )
    single = plain & (s.count == 1.0)  # the background expects 0.995 of a boundary
    assert single.sum() > 100 and np.all(np.asarray(belief.f_g)[single] > 0.999)


@pytest.mark.parametrize("seed", [3, 11, 29])
def test_a_library_with_no_overhang_is_the_lock(monkeypatch, seed):
    """Every locked object balanced: no strand refutes the lock, and the locked slots keep their gDNA whole but for the
    few whose fragments fall on one strand by chance."""
    parts = _library(seed, overhang=False, strand=LIVE)
    belief, _ = _solve(monkeypatch, parts, LIVE)
    s = _slots(parts)
    held = s.locked & (s.count > 0)
    kept = float(np.asarray(belief.f_g)[held] @ s.count[held] / s.count[held].sum())
    assert kept > 0.99, kept


@pytest.mark.parametrize(
    "strand",
    [
        DEAD,
        StrandBalance(0.6, 4, False, rate_error=0.18),
        StrandBalance(0.7, 10_000, False, scatter=0.2),
    ],
    ids=["unstranded", "too few reads", "too wide a scatter"],
)
def test_without_strands_a_lock_is_read_by_its_count(monkeypatch, strand):
    """The overhang library where the strands show next to nothing: an unstranded one, one whose κ of 0.6 from four spliced
    reads is known no better than it lies from ½, and one that keeps seven strands of ten at places that differ by two. An
    object that holds no more than the background's mean is all gDNA. The marked boundaries and the regions beyond them
    hold more than the background explains, and count for its part alone."""
    parts = _library(11, overhang=True, strand=strand)
    belief, inputs = _solve(monkeypatch, parts, strand)
    s = _slots(parts)
    share, variance = np.asarray(belief.f_g), np.asarray(belief.var_gdna)
    room = np.asarray(parts.geometry.eff_gdna)
    low = s.locked & (s.count <= np.exp(inputs.background.log_rate) * room)
    assert low.sum() > N_GENES // 2
    assert np.all(share[low] == 1.0) and np.all(variance[low] == 0.0)
    told = np.asarray(inputs.message_geometry.unspliced_count).sum(axis=1)
    marked = np.concatenate([s.right[MARKED], s.beyond[MARKED]])
    held = np.concatenate([s.right[~MARKED], s.beyond[~MARKED]])
    assert told[marked].sum() < 0.05 * s.count[marked].sum()
    assert (share[marked] * s.count[marked]).sum() < 1.5 * s.count[held].sum() / 19
    assert (share[held] @ s.count[held]) > 0.98 * s.count[held].sum()
    # with every fragment on one strand, as no gDNA lies, such strands still move little, and without any nothing
    one_sided = np.stack([s.count, np.zeros(s.count.size)], axis=1)
    lock = CAL._lock(
        parts.statics, replace(parts.geometry, unspliced_count=one_sided), inputs.strand
    )
    share = lock.share[s.locked & (s.count > 0)]
    assert share.mean() > 0.9 and (strand is not DEAD or np.all(share == 1.0))


def test_a_departed_lock_floors_nothing_and_still_counts_as_gdna_what_its_strands_share(
    monkeypatch,
):
    """The edge rule's floor is a structurally pure count's. A boundary whose strands proved it departed is no longer
    pure: what it shares is an estimate with a width, as any single-strand slot's gDNA is, and no such slot floors its
    neighbour. So the sweep is handed the part of its count that is still a lock, under half a fragment, while the
    boundary's own shared part, a fragment or more, still counts as its gDNA. A lock that stands hands the sweep its
    whole count."""
    parts = _library(11, overhang=True, strand=LIVE)
    belief, inputs = _solve(monkeypatch, parts, LIVE)
    s = _slots(parts)
    handed = np.asarray(inputs.message_geometry.unspliced_count, np.float64).sum(axis=1)
    gdna_count = np.asarray(belief.f_g) * s.count
    marked = s.right[MARKED]
    assert handed[marked].mean() < 0.5, handed[marked].mean()
    assert gdna_count[marked].mean() > 1.0, gdna_count[marked].mean()
    stands = s.locked & (np.asarray(belief.f_g) == 1.0)
    assert stands.sum() > 400 and np.array_equal(handed[stands], s.count[stands])
    assert np.array_equal(handed[~s.locked], s.count[~s.locked])


def test_the_backgrounds_law_reads_what_the_locks_share(monkeypatch):
    """The intergenic background is the locked regions' gDNA over their opportunity. With the overhang counted the
    pooled rate reads a sixth high; read at each region's share it is the library's rate within a twentieth."""
    parts = _library(11, overhang=True, strand=LIVE)
    _, inputs = _solve(monkeypatch, parts, LIVE)
    assert abs(inputs.background.pooled_rate / BACKGROUND - 1.0) < 0.05, (
        inputs.background.pooled_rate
    )
    s = _slots(parts)
    regions = s.locked & (np.asarray(parts.chain.kind) == REGION)
    counted = s.count[regions].sum() / (regions.sum() * (INTERGENIC - FRAGMENT + 1))
    assert counted / BACKGROUND > 1.1, counted


def test_a_deep_place_leaves_the_other_excesses_of_a_weakly_stranded_library_as_they_are(
    monkeypatch,
):
    """The overhang library with six fragments of ten on their own strand, which nobody captured. An intergenic region
    of it holds 200,000 fragments of a repeated RNA, on both strands alike. Its own strands, which keep little of their
    information, say that they are gDNA. The marked genes' RNA past their ends stays what it is without that place: next
    to none of it is counted as gDNA beyond the background's."""
    weak = StrandBalance(0.6, 10_000, False, 0.02)
    parts = _library(11, overhang=True, strand=weak)
    s = _slots(parts)
    beyond = np.concatenate([s.right[MARKED], s.beyond[MARKED]])
    excess = {}
    for deep in (False, True):
        if deep:
            parts.geometry.unspliced_count[s.beyond[~MARKED][3]] = 100_000.0
        _, inputs = _solve(monkeypatch, parts, weak)
        assert 0.0 < inputs.exons_raised < 0.02 and 0.0 < weak.information < 0.05
        room = np.asarray(parts.geometry.eff_gdna)[beyond]
        background = np.exp(inputs.background.log_rate) * room
        excess[deep] = (inputs.lock.share[beyond] * s.count[beyond] - background).sum()
    held = s.count[beyond].sum()
    assert held > 1500.0 and abs(excess[False]) < 0.05 * held
    assert excess[True] < excess[False] + 0.05 * held
