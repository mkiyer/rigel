"""gDNA / RNA fragment-length laws: the pools, the one rule that reads a law from its own pool's counts, and each law's
sampling variance.

RNA's pool is the fragments spliced across an annotated junction, gDNA's those that lie wholly between genes, each read by
the chance that its strand is the one of its region that holds fewer. The pool tests hold that each law reads its own pool and no other. A law
is its own counts', read at the chance its pool holds a length: a small pool is not pulled toward the majority's law, a
length the pool could reach and did not is evidence, an unreachable one is not, and an empty pool is the global anchor
exactly. gDNA lies between genes on both strands, captured or not, and the RNA of a gene on one: gDNA's law must not depend
on how unevenly gDNA lies there, on a gene that the annotation lacks, nor on what the introns hold. Nor may one region
set it, however many fragments it holds, nor one fragment more or less where its strands hold nearly as many. The accessor
tests cover the raw empirical views the QC report reads. Each law carries its per-length posterior variance, which the
EM's two length tables read to distinguish a difference from noise.
"""

from __future__ import annotations

import itertools
from types import SimpleNamespace

import numpy as np
import pytest

from _length_models import one_a_region
from rigel.calibration.fl import (
    fl_models_from_histograms,
    gdna_fl_mass,
    rna_fl_mass,
)
from rigel.scan_payload import (
    N_FRAGMENT_POOLS,
    POOL_DNA_INTERGENIC,
    POOL_DNA_INTERGENIC_EXON,
    POOL_DNA_INTRONIC,
    POOL_DNA_INTRON_EXON,
    POOL_RNA_SPLICED,
)


def _spike(at: int, total: float, n: int = 1001) -> np.ndarray:
    c = np.zeros(n, dtype=np.float64)
    c[at] = total
    return c


def _pools(n_bins: int = 5) -> np.ndarray:
    """A ``pool_lengths`` block with a different value in every pool, so a wrong index cannot pass."""
    pools = np.zeros((N_FRAGMENT_POOLS, n_bins), dtype=np.int64)
    pools[POOL_DNA_INTERGENIC, 2] = 1
    pools[POOL_DNA_INTRONIC, 3] = 3
    pools[POOL_DNA_INTRON_EXON, 2] = 700
    pools[POOL_DNA_INTERGENIC_EXON, 3] = 900
    pools[POOL_RNA_SPLICED, 4] = 11
    return pools


def _payload(pools: np.ndarray, deposited=None, between_genes=None) -> SimpleNamespace:
    """A payload's length banks. ``between_genes``: the intergenic pool's fragments, by default each in a region of its
    own, where it is read by half."""
    if between_genes is None:
        between_genes = one_a_region(pools[POOL_DNA_INTERGENIC])
    return SimpleNamespace(
        pool_lengths=pools,
        intergenic_fragments=between_genes,
        deposited_lengths=pools.sum(0) if deposited is None else deposited,
        max_length=pools.shape[1] - 1,
    )


def test_the_pool_indices_are_the_specifications_fragment_pool():
    """The reference enum, the C++ enum and these constants are one axis. A disagreement would re-label every pool (the
    gDNA model fitted from the RNA pool) with nothing looking wrong, so this checks against the executable specification
    itself.
    """
    from native._accumulator_reference import FragmentPool

    assert N_FRAGMENT_POOLS == len(FragmentPool)
    assert POOL_DNA_INTERGENIC == FragmentPool.DNA_INTERGENIC
    assert POOL_DNA_INTRONIC == FragmentPool.DNA_INTRONIC
    assert POOL_DNA_INTRON_EXON == FragmentPool.DNA_INTRON_EXON
    assert POOL_DNA_INTERGENIC_EXON == FragmentPool.DNA_INTERGENIC_EXON
    assert POOL_RNA_SPLICED == FragmentPool.RNA_SPLICED


def test_each_law_reads_its_own_pool_and_no_other():
    """gDNA cannot be spliced, so a fragment on an annotated sj certifies RNA, and only that pool does. The accumulator
    admits a splice whether sequenced or implied by the one hypothesis that survived arbitration: pool membership is by
    determinacy, not provenance. gDNA's pool is the fragments between genes, one by itself read by half. The introns and
    the fragments across a boundary hold RNA in amounts no length law may be corrected for. None of these enters."""
    payload = _payload(_pools())
    np.testing.assert_allclose(gdna_fl_mass(payload), [0.0, 0.0, 0.5, 0.0, 0.0])
    np.testing.assert_allclose(rna_fl_mass(payload), [0.0, 0.0, 0.0, 0.0, 11.0])
    for pool in range(N_FRAGMENT_POOLS):
        one = np.zeros((N_FRAGMENT_POOLS, 5), dtype=np.int64)
        one[pool, 1] = 5
        p = _payload(one)
        reached = [float(gdna_fl_mass(p).sum()), float(rna_fl_mass(p).sum())]
        want = {POOL_DNA_INTERGENIC: [2.5, 0.0], POOL_RNA_SPLICED: [0.0, 5.0]}
        assert reached == want.get(pool, [0.0, 0.0]), f"pool {pool} reaches {reached}"


def test_a_fragment_is_read_by_the_chance_that_its_strand_holds_fewer():
    """Region 0 holds three fragments on one strand and one on the other, region 7 one by itself. Of ``n`` fair strands at
    least as many fall on a fragment's as lie there with a chance of 5/16 for each of the three, 15/16 for the one, and one
    half for the one by itself. Over every way that four fair strands can fall, half of the fragments are read."""
    rows = [(0, 0, 1), (0, 0, 1), (0, 0, 2), (0, 1, 3), (7, 1, 4)]
    payload = _payload(_pools(), between_genes=np.array(rows, dtype=np.int32))
    np.testing.assert_allclose(
        gdna_fl_mass(payload), [0.0, 10 / 16, 5 / 16, 15 / 16, 1 / 2], rtol=1e-12
    )
    read = 0.0
    for strands in itertools.product((0, 1), repeat=4):
        four = np.array([(0, strand, 1) for strand in strands], dtype=np.int32)
        read += gdna_fl_mass(_payload(_pools(), between_genes=four)).sum() / 2**4
    assert read == pytest.approx(2.0, rel=1e-12)


def test_near_a_tie_one_fragment_more_moves_the_reading_by_little():
    """A region holds 500 fragments of one length on one strand and 498, 499 or 500 of another on the other. Read on the
    strand that holds fewer, the first 500 would be left out, read by half and read whole."""

    def mass(other: int) -> np.ndarray:
        rows = [(3, 0, 1)] * 500 + [(3, 1, 2)] * other
        return gdna_fl_mass(_payload(_pools(), between_genes=np.array(rows, dtype=np.int32)))

    for other in (498, 499):
        assert np.abs(mass(other + 1) - mass(other)).max() < 10.0
    np.testing.assert_allclose(mass(500)[1:3], 250.0, rtol=0.03)


def test_no_other_pool_stands_in_for_an_empty_one():
    """No fragment lies between genes, and the introns are full of them: gDNA's law is measured by none."""
    from rigel.calibration.fl import build_fl_models

    pools = np.zeros((N_FRAGMENT_POOLS, 501))
    pools[POOL_DNA_INTRONIC], pools[POOL_DNA_INTERGENIC_EXON] = (
        _spike(300, 5e5, 501),
        _spike(150, 5e5, 501),
    )
    pools[POOL_RNA_SPLICED] = _spike(200, 1e6, 501)
    m = build_fl_models(_payload(pools), sj_opportunity=np.ones(501), gdna_opportunity=np.ones(501))
    assert m.n_gdna == 0.0 and m.n_rna == 1e6
    np.testing.assert_array_equal(m.gdna_pmf, m.global_pmf)


def test_fragments_at_lengths_the_pool_cannot_hold_measure_nothing():
    """All 50 lie at a length whose chance is 0, as where a pair spans unknown bases. The law is the anchor, and it must
    not pass for a measured one: the length decision would then take the all-fragment law for gDNA's."""
    chance = np.ones(501)
    chance[300:] = 0.0
    m = fl_models_from_histograms(
        global_counts=_spike(100, 1e6, 501) + _spike(300, 1e5, 501),
        rna_counts=_spike(100, 1e6, 501),
        gdna_counts=_spike(300, 50.0, 501),
        gdna_selection=chance,
        max_size=500,
    )
    assert m.n_gdna == 0.0 and m.n_rna == 1e6
    np.testing.assert_array_equal(m.gdna_pmf, m.global_pmf)


def test_build_fl_large_pool_is_empirical():
    gdna = _spike(300, 1.0e7)  # huge gDNA pool, dominated by its own evidence
    glob = _spike(100, 1.0e8) + gdna  # most fragments have another length
    fl = fl_models_from_histograms(
        global_counts=glob, rna_counts=_spike(100, 1.0e6), gdna_counts=gdna, max_size=1000
    )
    assert int(np.argmax(fl.gdna_pmf)) == 300
    np.testing.assert_allclose(fl.gdna_pmf.sum(), 1.0)
    np.testing.assert_allclose(fl.global_pmf.sum(), 1.0)


def test_build_fl_empty_pool_collapses_to_global():
    glob = _spike(100, 1.0e6)
    fl = fl_models_from_histograms(
        global_counts=glob,
        rna_counts=glob,
        gdna_counts=np.zeros(1001, dtype=np.float64),
        max_size=1000,
    )
    np.testing.assert_allclose(fl.gdna_pmf, fl.global_pmf)  # no gDNA evidence → global
    assert fl.n_gdna == 0.0


def test_one_fragment_moves_the_law_and_does_not_make_it():
    """No threshold on a pool's size: a single gDNA fragment at 300 draws the law towards its length, and the anchor's
    other length keeps most of it."""
    glob = _spike(100, 1.0e6) + _spike(300, 1.0e6)
    before = fl_models_from_histograms(
        global_counts=glob, rna_counts=glob, gdna_counts=np.zeros(1001), max_size=1000
    )
    after = fl_models_from_histograms(
        global_counts=glob, rna_counts=glob, gdna_counts=_spike(300, 1.0), max_size=1000
    )
    assert before.gdna_pmf[300] == pytest.approx(0.5)
    assert 0.5 < after.gdna_pmf[300] < 1.0 and after.gdna_pmf[100] > 0.0


# ---------------------------------------------------------------------------
# Raw empirical counts + FragmentLengthModel accessors (QC report views)
# ---------------------------------------------------------------------------


def test_build_fl_stores_raw_aligned_counts():
    """Raw (unsmoothed) counts are stored aligned to max_size, totals = n_*."""
    rna = _spike(200, 300.0)
    gdna = _spike(300, 40.0)
    glob = _spike(100, 160.0) + rna + gdna  # every pool count is a deposited fragment
    fl = fl_models_from_histograms(
        global_counts=glob, rna_counts=rna, gdna_counts=gdna, max_size=1000
    )
    assert fl.global_counts.shape == (1001,)
    assert int(np.argmax(fl.rna_counts)) == 200
    assert int(np.argmax(fl.gdna_counts)) == 300
    # Raw counts are the empirical evidence, not the smoothed pmf.
    assert fl.rna_counts[200] == 300.0
    assert fl.gdna_counts[300] == 40.0
    assert float(fl.global_counts.sum()) == 500.0
    assert fl.n_rna == 300.0
    assert fl.n_gdna == 40.0


def test_build_fl_counts_overflow_folds_into_last_bin():
    """Counts beyond max_size fold into the overflow bin when aligned."""
    over = np.zeros(1201, dtype=np.float64)
    over[1150] = 7.0  # beyond max_size=1000
    everything = over.copy()
    everything[100] = 10.0
    fl = fl_models_from_histograms(
        global_counts=everything,
        rna_counts=_spike(100, 10.0),
        gdna_counts=over,
        max_size=1000,
    )
    assert fl.gdna_counts.shape == (1001,)
    assert fl.gdna_counts[1000] == 7.0
    assert fl.n_gdna == 7.0


def test_accessors_return_empirical_models():
    """rna_model()/gdna_model()/global_model() expose the raw empirical FL."""
    fl = fl_models_from_histograms(
        global_counts=_spike(100, 500.0) + _spike(200, 300.0) + _spike(325, 40.0),
        rna_counts=_spike(200, 300.0),
        gdna_counts=_spike(325, 40.0),
        max_size=1000,
    )
    rna_m = fl.rna_model()
    gdna_m = fl.gdna_model()
    glob_m = fl.global_model()
    # Empirical modes/means track the raw counts (not smoothed toward global).
    assert rna_m.mode == 200
    assert gdna_m.mode == 325
    assert glob_m.mode == 100
    assert rna_m.mean == pytest.approx(200.0)
    # n_observations = pool total.
    assert rna_m.n_observations == 300
    assert gdna_m.n_observations == 40
    # the summary QC report reads them as they are
    from rigel.quant_writer import length_summary

    assert length_summary(gdna_m)["mode"] == 325


# ── the variance: never None, because the length decision reads it unconditionally ────────────────


def test_more_evidence_carries_less_variance():
    """Each law's variance is its posterior's: ten times the counts, less variance at every length the law holds."""
    rng = np.random.default_rng(3)
    counts = rng.random(101) * 100.0
    one, ten = (
        fl_models_from_histograms(
            global_counts=counts, rna_counts=k * counts, gdna_counts=k * counts, max_size=100
        )
        for k in (1.0, 10.0)
    )
    for few, many, law in (
        (one.rna_pmf_var, ten.rna_pmf_var, one.rna_pmf),
        (one.gdna_pmf_var, ten.gdna_pmf_var, one.gdna_pmf),
    ):
        on = law > 1e-4
        assert np.all(many[on] < few[on])


def test_a_pool_without_a_fragment_carries_no_variance():
    """Its law is the anchor, a fallback that no count measured: the length decision must see that it is none."""
    glob = _spike(100, 1.0e3) + _spike(200, 1.0e3)
    fl = fl_models_from_histograms(
        global_counts=glob, rna_counts=glob, gdna_counts=np.zeros(1001), max_size=1000
    )
    assert fl.n_gdna == 0.0
    np.testing.assert_array_equal(fl.gdna_pmf, fl.global_pmf)
    assert not np.any(fl.gdna_pmf_var)


def test_de_tilting_adds_no_evidence_to_a_law():
    """The builder reads each pool's RAW counts at its opportunity: de-tilting rescales a length and adds no evidence, so
    a law and its variance are the own-count law of the raw counts, never of the de-tilted ones. Each then lies between the
    all-fragment law and that one, as far as it is supported."""
    from rigel.calibration.fl import build_fl_models, own_count_law
    from rigel.calibration.shared_length_law import geometric_path

    rng = np.random.default_rng(8)
    pools = np.zeros((N_FRAGMENT_POOLS, 101))
    pools[POOL_RNA_SPLICED] = np.round(rng.random(101) * 200.0)
    pools[POOL_DNA_INTERGENIC] = np.round(rng.random(101) * 50.0)
    pools[POOL_RNA_SPLICED, :5] = pools[POOL_DNA_INTERGENIC, 96:] = 0.0
    payload = _payload(pools)
    rises, falls = np.linspace(0.0, 1.0, 101), np.clip(np.linspace(1.0, -0.05, 101), 0.0, None)
    m = build_fl_models(payload, sj_opportunity=rises, gdna_opportunity=falls)
    half = 0.5 * pools[POOL_DNA_INTERGENIC]  # each by itself in its region
    assert 0.5 < m.gdna_support < m.rna_support < 1.0
    for pmf, var, raw, chance, support in (
        (m.rna_pmf, m.rna_pmf_var, pools[POOL_RNA_SPLICED], rises, m.rna_support),
        (m.gdna_pmf, m.gdna_pmf_var, half, falls, m.gdna_support),
    ):
        law, want, _ = own_count_law(raw, chance, m.global_pmf)
        np.testing.assert_array_equal(pmf, geometric_path(m.global_pmf, law, support))
        np.testing.assert_array_equal(var, want)
    # the report shows them de-tilted, at the same total
    for shown, raw, chance in (
        (m.rna_counts, pools[POOL_RNA_SPLICED], rises),
        (m.gdna_counts, half, falls),
    ):
        want = np.divide(raw, chance, out=np.zeros(101), where=chance > 0.0)
        np.testing.assert_allclose(shown, want * raw.sum() / want.sum())


def _rna_law_models(payload, pi):
    """The models' kernel on a payload's anchor and spliced pool at the sj opportunity ``pi``, as `build_fl_models`
    hands them to it (RNA's law reads nothing of gDNA's)."""
    pools = np.asarray(payload.pool_lengths, dtype=np.float64)
    return fl_models_from_histograms(
        global_counts=payload.deposited_lengths,
        rna_counts=pools[POOL_RNA_SPLICED],
        rna_selection=pi,
        gdna_counts=pools[POOL_DNA_INTERGENIC],
        max_size=int(payload.max_length),
    )


# ── RNA's law from its own counts, read as counts ─────────────────────────────────────────────────────────────

_L = np.arange(501, dtype=np.float64)


def _gauss(mu: float, sd: float, lo: int = 50) -> np.ndarray:
    p = np.exp(-0.5 * ((_L - mu) / sd) ** 2)
    p[:lo] = 0.0
    return p / p.sum()


def _rna_payload(n_rna: int, seed: int = 20261026, *, anchor_from: int = 50):
    """A 98 %-gDNA library: the all-fragment law is mostly gDNA's N(250, 150), RNA's own is N(100, 50), and the
    spliced pool is RNA's law drawn through a junction-crossing chance that rises with length and is zero below 30 bp."""
    rng = np.random.default_rng(seed)
    truth = _gauss(100.0, 50.0)
    anchor = 0.98 * _gauss(250.0, 150.0, anchor_from) + 0.02 * truth
    pi = np.clip((_L - 30.0) / 400.0, 0.0, 1.0)
    pools = np.zeros((N_FRAGMENT_POOLS, 501))
    if n_rna:
        pools[POOL_RNA_SPLICED] = rng.multinomial(n_rna, (truth * pi) / (truth * pi).sum())
    pools[POOL_DNA_INTERGENIC] = np.round(anchor * 1e6)
    return _payload(pools, np.round(anchor * 5e6)), pi, truth


def _h2(a: np.ndarray, b: np.ndarray) -> float:
    return float(((np.sqrt(a / a.sum()) - np.sqrt(b / b.sum())) ** 2).sum())


def test_a_small_rna_pool_reads_its_own_law_not_the_all_fragment_one():
    """2,000 spliced fragments in a 98 %-gDNA library: RNA's law is its own counts', not gDNA's shape at a weight no
    measurement supplied."""
    payload, pi, truth = _rna_payload(2_000)
    m = _rna_law_models(payload, pi)
    assert abs(m.rna_pmf @ _L - truth @ _L) < 3.0
    assert _h2(m.rna_pmf, truth) < 0.02


def test_an_empty_rna_pool_is_the_all_fragment_law_exactly():
    payload, pi, _ = _rna_payload(0)
    m = _rna_law_models(payload, pi)
    np.testing.assert_array_equal(m.rna_pmf, m.global_pmf)


def test_a_deep_rna_pool_is_its_own_law():
    payload, pi, truth = _rna_payload(2_000_000)
    m = _rna_law_models(payload, pi)
    assert _h2(m.rna_pmf, truth) < 1e-3


def test_a_length_the_pool_could_reach_and_did_not_is_evidence():
    """Past RNA's support the pool reached every length (its crossing chance is high there) and drew nothing, so the law
    is low there. The all-fragment law's long tail is gDNA's and carries no information on RNA."""
    payload, pi, truth = _rna_payload(2_000)
    m = _rna_law_models(payload, pi)
    assert m.rna_pmf[300:].sum() < 10.0 * truth[300:].sum() + 1e-3


def test_where_the_pool_cannot_reach_the_law_keeps_the_anchors_shape():
    """A length no spliced fragment can have (crossing chance zero) carries no evidence: the law there is the
    all-fragment law's shape, held at one ratio."""
    payload, pi, _ = _rna_payload(2_000, anchor_from=10)
    m = _rna_law_models(payload, pi)
    unreachable = (pi == 0.0) & (m.global_pmf > 0.0)
    assert unreachable.sum() >= 10
    ratio = m.rna_pmf[unreachable] / m.global_pmf[unreachable]
    np.testing.assert_allclose(ratio, ratio[0], rtol=1e-9)


def test_a_one_length_law_is_certain():
    """Normalised, a law of one length holds probability one whatever its count: no variance. The deviation's level,
    which only the pool's total fixes, is not a property of the law and must not reach its variance."""
    from rigel.calibration.fl import own_count_law

    law, var, _ = own_count_law(np.array([100.0]), np.array([1.0]), np.array([1.0]))
    np.testing.assert_array_equal(law, [1.0])
    np.testing.assert_array_equal(var, [0.0])


def test_a_two_length_laws_two_variances_are_equal():
    """``f_1 + f_2 = 1``, so ``Var f_1 = Var f_2``: the normalised law's variances, not the deviation's."""
    from rigel.calibration.fl import own_count_law

    _law, var, _ = own_count_law(np.array([30.0, 70.0]), None, np.array([0.5, 0.5]))
    assert var[0] > 0.0
    assert var[0] == pytest.approx(var[1], rel=1e-12)


def test_the_rna_laws_variance_is_its_normalised_delta_method():
    """Brute force: the posterior's Hessian rebuilt densely at the returned mode, ``H = diag(mu) + K / step`` with ``K``
    the path's first-difference precision and ``mu`` the fitted Poisson means (at the mode they sum to the pool's
    total, since the walk's penalty has no level), its inverse pushed through the normalisation's Jacobian
    ``J = diag(f) - f f'``: the reported variance is ``diag(J H^-1 J')`` at every length, over a window holding an
    unreachable length and an empty one, and zero outside the window."""
    from rigel.calibration.fl import own_count_law

    raw = np.array([0, 0, 4, 9, 0, 15, 22, 18, 11, 6, 2, 1, 0, 0], dtype=np.float64)
    reach = np.array([1, 1, 0.0, 0.3, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1, 1, 1, 1], dtype=np.float64)
    reach[2] = 0.0
    raw[2] = 0.0
    anchor = np.array([0, 0.02, 0.05, 0.08, 0.1, 0.12, 0.14, 0.13, 0.11, 0.09, 0.07, 0.05, 0.04, 0])
    law, var, step = own_count_law(raw, reach, anchor)
    lo, hi = 1, 13
    f = law[lo:hi]
    live = (reach[lo:hi] > 0.0) & (anchor[lo:hi] > 0.0)
    exposure = np.where(live, reach[lo:hi] * f, 0.0)
    mu = raw.sum() * exposure / exposure.sum()
    n = hi - lo
    walk = 2.0 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    walk[0, 0] = walk[-1, -1] = 1.0
    covariance = np.linalg.inv(np.diag(mu) + walk / step)
    jacobian = np.diag(f) - np.outer(f, f)
    np.testing.assert_allclose(var[lo:hi], np.diag(jacobian @ covariance @ jacobian.T), rtol=1e-6)
    assert np.all(var[:lo] == 0.0) and np.all(var[hi:] == 0.0)


def test_the_variance_solve_holds_a_block_of_lengths_not_the_support_squared(monkeypatch):
    """The variance's right-hand side is dense, one column per length: solved whole, a 10,000-length support (a
    configured ``max_frag_length``) would hold 800 MB. Each solve holds at most ``law_variance_block`` columns, and
    the block moves no number: the lengths' solves are independent, so one length at a time, a few, and the default
    give the same bits."""
    import scipy.linalg

    import rigel.calibration.fl as fl
    from _constants import replaced
    from rigel.config import CONSTANTS

    widths = []
    solve = scipy.linalg.solve_banded

    def recording(l_and_u, ab, b, *args, **kwargs):
        widths.append(np.shape(b)[1] if np.ndim(b) == 2 else 1)
        return solve(l_and_u, ab, b, *args, **kwargs)

    monkeypatch.setattr(scipy.linalg, "solve_banded", recording)
    anchor = _gauss(250.0, 80.0)
    raw = np.random.default_rng(3).poisson(2_000 * anchor).astype(np.float64)
    _law, var, _ = fl.own_count_law(raw, None, anchor)
    block = CONSTANTS.fragment_length.law_variance_block
    assert np.count_nonzero(anchor > 0.0) > block
    assert widths and max(widths) <= block
    for other in (1, 7):
        monkeypatch.setattr(
            fl, "CONSTANTS", replaced(CONSTANTS, "fragment_length.law_variance_block", other)
        )
        np.testing.assert_array_equal(fl.own_count_law(raw, None, anchor)[1], var)


def test_the_rna_laws_variance_predicts_what_replicate_libraries_show():
    """Repeated libraries at one law: the Hellinger noise the variance predicts, ``Σ Var f / 4 f``, against the replicate
    mean of ``H²(f̂, f)`` — what the length decision reads it for. At an exact null (RNA's law the anchor's, so the
    deviation is flat) the deviation's level variance would be most of the prediction; away from it the posterior
    stays on the safe side of what replicates show."""
    from rigel.calibration.fl import own_count_law

    pi = np.clip((_L - 30.0) / 400.0, 0.0, 1.0)
    rng = np.random.default_rng(20261027)
    for truth, anchor, bounds in (
        (_gauss(200.0, 60.0), _gauss(200.0, 60.0), (0.5, 2.0)),
        (_gauss(100.0, 50.0), 0.98 * _gauss(250.0, 150.0) + 0.02 * _gauss(100.0, 50.0), (0.8, 2.5)),
    ):
        draw = truth * pi / (truth * pi).sum()
        for n in (300, 10_000):
            seen, predicted = [], []
            for _ in range(40):
                law, var, _ = own_count_law(rng.multinomial(n, draw).astype(np.float64), pi, anchor)
                on = law > 0.0
                seen.append(float(((np.sqrt(law) - np.sqrt(truth)) ** 2).sum()))
                predicted.append(float((var[on] / (4.0 * law[on])).sum()))
            ratio = np.mean(predicted) / np.mean(seen)
            assert bounds[0] < ratio < bounds[1], (n, ratio)


def test_the_crossing_chance_is_an_exposure_up_to_a_constant():
    payload, pi, _ = _rna_payload(2_000)
    a = _rna_law_models(payload, pi)
    b = _rna_law_models(payload, 0.5 * pi)
    np.testing.assert_allclose(a.rna_pmf, b.rna_pmf, rtol=1e-6, atol=1e-12)


def test_the_smoothing_is_read_off_the_data():
    """The random walk's step is the evidence maximum, inside its search range on an ordinary pool: neither the flat
    deviation (the anchor's shape) nor no smoothing at all."""
    from rigel.calibration.fl import own_count_law
    from rigel.config import CONSTANTS

    payload, pi, _ = _rna_payload(2_000)
    anchor = np.asarray(payload.deposited_lengths, dtype=np.float64)
    _pmf, _var, step = own_count_law(
        np.asarray(payload.pool_lengths)[POOL_RNA_SPLICED], pi, anchor / anchor.sum()
    )
    fl = CONSTANTS.fragment_length
    assert fl.law_step_min * 10.0 < step < fl.law_step_max / 10.0


def test_a_pool_count_the_anchor_does_not_hold_is_refused():
    """The anchor is every deposited fragment and the pool is drawn from it: a pool count at a length the anchor has
    none at means the two came from different payloads, and the law refuses rather than drop it."""
    from rigel.calibration.fl import own_count_law

    anchor = _spike(100, 1.0)
    with pytest.raises(ValueError, match="different payloads"):
        own_count_law(_spike(200, 5.0), None, anchor)


# ── gDNA's law: its own, however unevenly it lies between genes, and whatever RNA lies there ───────


def _captured_library(n_intergenic: int = 450_000, n_intronic: int = 1_600_000, rna: float = 0.08):
    """The pools of a captured library that holds as much gDNA as RNA, as public mixtures of captured DNA and captured RNA
    show them: gDNA N(222, 60), RNA N(177, 65), and the introns part RNA. How the fragments lie over the regions, a
    quarter of them at the background and the rest beside probes, is no part of the payload that the laws read."""
    rng = np.random.default_rng(20261227)
    gdna, spliced = _gauss(222.0, 60.0), _gauss(177.0, 65.0)
    pools = np.zeros((N_FRAGMENT_POOLS, 501))
    pools[POOL_DNA_INTERGENIC] = rng.multinomial(n_intergenic, gdna)
    pools[POOL_DNA_INTRONIC] = rng.multinomial(n_intronic, (1.0 - rna) * gdna + rna * spliced)
    pools[POOL_RNA_SPLICED] = rng.multinomial(2_800_000, spliced)
    deposited = pools.sum(0) + rng.multinomial(6_000_000, 0.5 * gdna + 0.5 * spliced)
    return _payload(pools, deposited), gdna, spliced


def test_capture_between_genes_does_not_bend_gdnas_law():
    """gDNA's law is that of the fragments between genes, whatever share of them capture put there.

    An earlier rule took whatever lay between genes beyond an even background for RNA, and removed it by contrast with the
    introns. In a captured library that was gDNA that probes had captured, three quarters of the pool. The contrast then
    overshot: it read the law 17 bases too long and without its shortest tenth, so short gDNA fragments looked like RNA,
    and it multiplied the counts' noise. The EM took a tenth of a library's gDNA for RNA."""
    from rigel.calibration.fl import build_fl_models

    payload, gdna, _spliced = _captured_library()
    flat = np.ones(501)
    m = build_fl_models(payload, sj_opportunity=flat, gdna_opportunity=flat)
    assert float(_L @ m.gdna_pmf) == pytest.approx(float(_L @ gdna), abs=1.0)
    # its short side above all: the 5 % quantile, and the share of the fragments below 170 bases
    assert np.interp(0.05, np.cumsum(m.gdna_pmf), _L) == pytest.approx(
        np.interp(0.05, np.cumsum(gdna), _L), abs=2.0
    )
    assert m.gdna_pmf[:170].sum() == pytest.approx(gdna[:170].sum(), rel=0.03)


def test_what_the_introns_hold_does_not_move_gdnas_law():
    from rigel.calibration.fl import build_fl_models

    flat = np.ones(501)
    payload, _gdna, spliced = _captured_library()
    other = _payload(payload.pool_lengths.copy(), payload.deposited_lengths)
    other.pool_lengths[POOL_DNA_INTRONIC] = np.round(spliced * 1.6e6)
    a, b = (
        build_fl_models(p, sj_opportunity=flat, gdna_opportunity=flat).gdna_pmf
        for p in (payload, other)
    )
    np.testing.assert_array_equal(a, b)


def test_the_rna_of_a_gene_that_the_annotation_lacks_does_not_reach_gdnas_law():
    """300 regions between genes hold gDNA on both strands, and every third a gene of its own, ten times as dense and on
    either strand. The fragments are counted by the specification. gDNA's law is gDNA's, where the pool as a whole is
    mostly RNA's."""
    from native._accumulator_reference import Accumulator, Partition, Strand

    from rigel.calibration.fl import build_fl_models

    rng = np.random.default_rng(5)
    gdna, rna = _gauss(260.0, 30.0), _gauss(120.0, 20.0)
    bounds = np.arange(0, 601_000, 1000)
    acc = Accumulator(Partition.from_region_bounds([bounds], region_types=[[0, 2] * 300]), 500)

    def lay(region, strand, law, n):
        for length in rng.choice(501, size=n, p=law):
            start = 2000 * region + int(rng.integers(0, 1000 - length))
            acc.deposit(0, start, start + int(length), align_strand=strand)

    for region in range(300):
        lay(region, Strand.POS, gdna, rng.poisson(4.0))
        lay(region, Strand.NEG, gdna, rng.poisson(4.0))
        if region % 3 == 0:
            lay(region, (Strand.POS, Strand.NEG)[region % 2], rna, 80)
    t = acc.tally
    pool = t.pool_lengths[POOL_DNA_INTERGENIC]
    assert pool[:180].sum() > 0.7 * pool.sum()  # RNA's lengths
    payload = _payload(t.pool_lengths, t.deposited_lengths, t.intergenic_fragments)
    m = build_fl_models(payload, sj_opportunity=np.ones(501), gdna_opportunity=np.ones(501))
    assert m.n_gdna > 600
    assert float(_L @ m.gdna_pmf) == pytest.approx(260.0, abs=4.0)
    assert m.gdna_pmf[:180].sum() < 0.02


def test_gdnas_law_does_not_depend_on_how_many_fragments_a_region_holds():
    """Half of the gDNA fragments are 150 bases long and half 350. Most regions between genes are 400 bases long, where
    few of the long ones fit, and hold a fragment or none; a few are long and hold most of what there is. Read on the
    strand that holds fewer, the first would be left out, for a fragment by itself is on the strand that holds more. The
    law would then be read where the long ones fit, and corrected as if it had been read everywhere."""
    from native._accumulator_reference import Accumulator, Partition, Strand

    from rigel.calibration.fl import build_fl_models
    from rigel.calibration.gdna_opportunity import contained_opportunity

    rng = np.random.default_rng(3)
    size = np.r_[np.full(3000, 400), np.full(12, 20_000)]
    edges = np.r_[0, np.cumsum(np.stack([size, np.full(size.size, 100)], axis=1).ravel())]
    acc = Accumulator(Partition.from_region_bounds([edges], region_types=[[0, 2] * size.size]), 500)
    for start, length in zip(edges[:-1:2].tolist(), size.tolist(), strict=True):
        for w in (150, 350):
            for at in rng.integers(0, length - w + 1, rng.poisson(1.6e-3 * (length - w + 1))):
                strand = (Strand.POS, Strand.NEG)[rng.integers(2)]
                acc.deposit(0, start + int(at), start + int(at) + w, align_strand=strand)
    t = acc.tally
    payload = _payload(t.pool_lengths, t.deposited_lengths, t.intergenic_fragments)
    room = contained_opportunity(size, 500)
    m = build_fl_models(payload, sj_opportunity=np.ones(501), gdna_opportunity=room / room[1])
    assert m.gdna_pmf[350] == pytest.approx(0.5, abs=0.05)


def _between(lengths, regions):
    """The laws of a library of 1,000,000 fragments, gDNA and RNA alike N(200, 30), of which those between genes have
    ``lengths`` and lie in ``regions``, on both strands of each alike, or on one of a region of a negative number."""
    from rigel.calibration.fl import build_fl_models

    lengths, regions, strand = np.asarray(lengths), np.asarray(regions), np.zeros(len(lengths))
    strand[np.argsort(regions, kind="stable")] = np.arange(lengths.size) % 2
    pools = np.zeros((N_FRAGMENT_POOLS, 501))
    pools[POOL_DNA_INTERGENIC] = np.bincount(lengths, minlength=501)
    pools[POOL_RNA_SPLICED] = np.round(1e5 * _gauss(200.0, 30.0))
    on = np.where(regions < 0, 100 - regions, regions)
    rows = np.stack([on, np.where(regions < 0, 0, strand), lengths], axis=1).astype(np.int32)
    payload = _payload(pools, pools.sum(0) + np.round(9e5 * _gauss(200.0, 30.0)), rows)
    return build_fl_models(payload, sj_opportunity=np.ones(501), gdna_opportunity=np.ones(501))


def _in_regions(*held):
    """The laws where the regions between genes hold ``held`` fragments of 270 bases each, and nothing else lies there."""
    return _between([270] * sum(held), np.repeat(np.arange(len(held)), held))


def test_no_region_sets_gdnas_law_by_itself():
    """Fragments of 270 bases, where the library's are of 200. In one region they leave the law the library's, bit for bit,
    and in two, however many each holds: without the one the other is alone. As more regions show it the law follows."""
    for held in ((1,), (40,), (1, 1), (24, 5), (24, 6), (40, 40), (400, 400)):
        laws = _in_regions(*held)
        assert laws.gdna_support == 0.0, held
        np.testing.assert_array_equal(laws.gdna_pmf, laws.global_pmf)
    laws = [_in_regions(*[40] * n) for n in (2, 3, 4, 6, 41)]
    support = [m.gdna_support for m in laws]
    assert np.all(np.diff(support) > 0.0) and support[-1] > 0.95
    apart = [_h2(m.gdna_pmf, m.global_pmf) for m in laws]
    assert np.all(np.diff(apart) > 0.0)


def test_a_region_is_one_observation_however_many_fragments_it_holds():
    """The support of ``n`` regions is below that of ``n − 1`` observations, and a hundred times the fragments add next to
    nothing."""
    for n in (3, 5, 9):
        few, many = (_in_regions(*[each] * n).gdna_support for each in (10, 1000))
        most = 1.0 - 1.0 / (n - 1)
        assert most - 0.05 < few < many < most


def test_a_region_that_outweighs_the_others_takes_nothing_away():
    """The region that shows most is left out, so it is the same whether it holds as much as the others or 200 times that.
    So are two of them, with as many others beside them as show the difference more clearly by themselves."""
    assert _in_regions(5000, 24, 24, 24).gdna_support == pytest.approx(
        _in_regions(24, 24, 24, 24).gdna_support, abs=1e-3
    )
    assert _in_regions(5000, 5000, *[24] * 9).gdna_support == pytest.approx(
        _in_regions(24, *[24] * 9).gdna_support, abs=1e-3
    )


def test_a_region_that_contradicts_the_others_counts_against_them():
    """Nine regions hold 24 fragments of 270 bases each, and a tenth, the fullest, RNA's lengths. What is left out is one of
    the nine, which show most, and neither the fullest nor the one that shows most against the law. So the nine support
    it less than without the tenth."""
    common = np.repeat(np.arange(501), np.round(1000 * _gauss(200.0, 30.0)).astype(np.int64))
    laws = _between(
        np.r_[np.full(216, 270), common],
        np.r_[np.repeat(np.arange(9), 24), np.full(common.size, 9)],
    )
    assert 0.0 < laws.gdna_support < _in_regions(*[24] * 9).gdna_support - 0.05


def test_one_fragment_more_in_a_region_moves_the_support_by_little():
    """A region counts by what it holds beside the others. The second fragment of a third region counts most, by a ninth
    where the two others hold 24 each: it lies on the other strand, and the first is then read further too."""
    for held, most in (
        ((24, 24, 0), 0.06),
        ((24, 24, 1), 0.12),
        ((24, 24, 5), 0.06),
        ((24, 24, 24, 0), 0.06),
        ((24, 24, 24, 1), 0.06),
        ((24, 24, 24, 24, 0), 0.06),
    ):
        more = (*held[:-1], held[-1] + 1)
        moved = _in_regions(*more).gdna_support - _in_regions(*held).gdna_support
        assert 0.0 < moved < most, held


def test_single_fragments_support_a_law_the_more_of_them_there_are():
    """A region each, all of 270 bases, and each read by half. Without any one of ``n`` the others come to ``(n − 1)/2``, and
    one of so many is what chance could have made."""
    for n in (2, 3, 4, 6, 41):
        m = _between([270] * n, np.arange(n))
        assert m.gdna_support == pytest.approx(max(1.0 - 2.0 / (n - 1), 0.0), abs=1e-12)


def test_regions_that_are_not_read_support_no_law():
    """One region holds 400 fragments of 270 bases on both strands. In 40 others lie as many or more on one strand each, as a
    gene's that the annotation lacks: of RNA's lengths or of 270 bases too, they are read by next to nothing and show
    nothing. Nor do 40 regions that hold RNA's lengths on both strands, which contradict the one."""
    common = np.repeat(np.arange(501), np.round(4000 * _gauss(200.0, 30.0)).astype(np.int64))
    spread, deep = np.arange(common.size) % 40, np.arange(80_000) % 40
    for lengths, regions in (
        (common, spread),
        (common, -1 - spread),
        (np.full(common.size, 270), -1 - spread),
        (np.full(deep.size, 270), -1 - deep),
    ):
        m = _between(np.r_[np.full(400, 270), lengths], np.r_[np.full(400, 50), regions])
        assert m.gdna_support == 0.0
        np.testing.assert_array_equal(m.gdna_pmf, m.global_pmf)


def test_no_spliced_fragment_sets_rnas_law_by_itself():
    """Fragments of 270 bases are spliced, where the library's are of 200. One leaves RNA's law the library's, and so do
    two, for without either the other is alone. As more show it the law follows. The one that shows most is left out, be it
    long or short: one of two of 270 bases or of 130, beside one of 200, and what is left is worth less than two alike.
    Beside two of 200 bases it is the one of 270, and the two are worth a half. A law of RNA's own that is the library's is
    not missed."""
    from rigel.calibration.fl import build_fl_models

    def spliced(lengths):
        pools = np.zeros((N_FRAGMENT_POOLS, 501))
        pools[POOL_RNA_SPLICED] = np.bincount(lengths, minlength=501)
        payload = _payload(pools, pools.sum(0) + np.round(1e6 * _gauss(200.0, 30.0)))
        return build_fl_models(payload, sj_opportunity=np.ones(501), gdna_opportunity=np.ones(501))

    laws = [spliced([270] * n) for n in (0, 1, 2, 3, 5, 10, 40)]
    support = [m.rna_support for m in laws]
    np.testing.assert_allclose(support[:3], 0.0, atol=1e-12)
    assert np.all(np.diff(support[2:]) > 0.0) and support[-1] > 0.9
    for m in laws[:3]:
        np.testing.assert_allclose(m.rna_pmf, m.global_pmf, rtol=1e-12)
    apart = [_h2(m.rna_pmf, m.global_pmf) for m in laws]
    assert np.all(np.diff(apart[2:]) > 0.0)
    for lengths in ([200, 270, 270], [130, 130, 200]):
        assert 0.0 < spliced(lengths).rna_support < 0.45, lengths
    assert spliced([200, 200, 270]).rna_support == pytest.approx(0.5)
    common = np.repeat(np.arange(501), np.round(4000 * _gauss(200.0, 30.0)).astype(np.int64))
    m = spliced(common)
    assert _h2(m.rna_pmf, m.global_pmf) < 1e-3


def test_rna_between_genes_draws_the_laws_together_and_never_apart():
    """Without strands the RNA of genes that the annotation lacks lies on both, and stays in the pool. gDNA's law then lies
    between the two true ones: the EM tells them apart less well, and by no difference that is not there."""
    from rigel.calibration.fl import build_fl_models
    from rigel.calibration.shared_length_law import hellinger_sq

    flat, was = np.ones(501), None
    payload, gdna, spliced = _captured_library()
    true = hellinger_sq(gdna, spliced)
    for share in (0.0, 0.2, 0.5, 0.9):
        lengths = np.round(450_000 * ((1.0 - share) * gdna + share * spliced))
        payload.intergenic_fragments = one_a_region(lengths)
        m = build_fl_models(payload, sj_opportunity=flat, gdna_opportunity=flat)
        apart = hellinger_sq(m.gdna_pmf, m.rna_pmf)
        assert apart < 1.02 * true and (was is None or apart < was), share
        was = apart


# ── the length law over observable bases ───────────────────────────────────────────────────────────


def test_the_length_law_reads_the_index_mask(tmp_path, monkeypatch):
    """`pipeline.library_fl_models` hands `build_fl_models` the chance that a gDNA fragment lies between genes over the
    index's observable genome: an index whose genome holds a gap counts no start on it."""
    import rigel.calibration.fl as fl
    from _index_builder import MINI_GTF, write_fasta

    from rigel.calibration.gdna_opportunity import intergenic_probability
    from rigel.calibration.region_arrays import RegionArrays
    from rigel.index import TranscriptIndex
    from rigel.pipeline import library_fl_models

    seen = []
    monkeypatch.setattr(fl, "build_fl_models", lambda payload, **kw: seen.append(kw))
    for name, unknown in (("masked", [(1500, 1800)]), ("whole", [])):
        fasta = write_fasta(tmp_path / f"{name}.fa", {"chr1": 2000}, {"chr1": unknown})
        gtf = tmp_path / f"{name}.gtf"
        gtf.write_text(MINI_GTF)
        TranscriptIndex.build(fasta, gtf, tmp_path / name, write_tsv=False)
        index = TranscriptIndex.load(tmp_path / name)
        regions = RegionArrays.from_index(index)
        library_fl_models(SimpleNamespace(max_length=200), index, regions)
        np.testing.assert_array_equal(
            seen[-1]["gdna_opportunity"], intergenic_probability(regions, 200)
        )
    masked, whole = (kw["gdna_opportunity"] for kw in seen)
    assert np.any(masked != whole)
