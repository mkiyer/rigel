"""``shared_length_law``: one length table for both origins unless the data show a difference capture cannot make.

On equal chemistry the scorer's two tables are one however strong the capture, and whether or not the library shows it
elsewhere: gDNA's law is brought into RNA's captured frame as far as the two laws ask for it, and what that explains is no
difference. A capture that saturates with length is explained but for next to nothing. Of a real gap the table keeps the
part that neither capture nor chance can make, so nothing jumps as a library deepens and two noisy draws of one law are
hardly told apart. Capture only lengthens, so an RNA census no longer than gDNA's law is explained by none of it. The
weight and the mixture are continuous in every input. The table moves no further than gDNA's law is supported, and a law
that no fragment of its own measured gives one law. The geometric path is exact at both ends. On laws built from nested
pools and handed over as the pipeline hands them, equal chemistry under capture is next to one law at every RNA pool size,
most of a gap that the spliced fragments measure is kept, and RNA with no spliced fragment is one law.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy import stats

from rigel.calibration.shared_length_law import (
    capture_mixture,
    geometric_path,
    hellinger_sq,
    sampling_noise,
    shared_length_law,
    size_biased,
    trust,
)

L = np.arange(1001, dtype=np.float64)
ZERO = np.zeros(L.size)


def _law(mean: float, sd: float) -> np.ndarray:
    p = stats.gamma.pdf(L, a=(mean / sd) ** 2, scale=sd**2 / mean)
    return p / p.sum()


def _captured(g: np.ndarray, captured: float, m: np.ndarray) -> np.ndarray:
    """``g``'s census under a capture response ``m(l)`` with a fraction ``captured`` of it: ``(1 − c) g + c g m /
    <m>``, the response's weight ``1 + beta m(l)`` written at the fraction it captures."""
    out = (1.0 - captured) * g + captured * g * m / float(g @ m)
    return out / out.sum()


G = _law(225.0, 82.0)


def _tables(r, g, var_r=ZERO, var_g=ZERO):
    return shared_length_law(r, g, var_r, var_g, support=1.0)


def _worth(t) -> float:
    """What the two tables tell the origins apart by, in nats a fragment of RNA."""
    on = t.rna > 0.0
    return float(t.rna[on] @ np.log(t.rna[on] / t.gdna[on]))


# ── one law where capture explains the difference ──────────────────────────────────────────────────────


@pytest.mark.parametrize("captured", [0.0, 0.1, 0.3, 0.6, 0.98, 1.0])
def test_equal_chemistry_under_capture_is_one_table(captured):
    """RNA's census is gDNA's law with any fraction of it captured: the gDNA table is the RNA table."""
    r = size_biased(G, captured)
    t = _tables(r, G)
    assert t.decision.captured == pytest.approx(captured, abs=1e-6)
    assert t.decision.weight < 1e-9
    np.testing.assert_allclose(t.gdna, r, rtol=1e-9)
    assert t.rna is not t.gdna


def test_a_saturating_capture_response_is_next_to_one_table():
    """Overlap with a probe saturates at the probe's length, and no size-biased mixture has just its shape. What is left is
    worth less than 0.003 nats a fragment."""
    for mean, sd in ((120.0, 40.0), (225.0, 82.0), (430.0, 150.0)):
        g = _law(mean, sd)
        for probe in (60.0, 100.0, 150.0, 200.0, 400.0):
            for captured in (0.3, 0.9):
                t = _tables(_captured(g, captured, np.minimum(L, probe)), g)
                assert _worth(t) < 0.003, (mean, probe, captured)


def _drawn(rng, law: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    """``n`` fragments drawn from a law: the law they show, and its plug-in variance."""
    p = rng.multinomial(n, law) / n
    return p, p / n


# ── of a real gap, what neither chance nor capture can make ─────────────────────────────────────────────


def _distance_sq(a: np.ndarray, b: np.ndarray) -> float:
    """The squared Hellinger distance by the two laws' overlap."""
    return 2.0 * (1.0 - float(np.sqrt(a * b).sum()))


@pytest.mark.parametrize(
    "g_mean, r_mean", [(130.0, 260.0), (260.0, 130.0), (200.0, 300.0), (300.0, 200.0)]
)
def test_a_real_gap_keeps_the_part_that_capture_cannot_make(g_mean, r_mean):
    """A gap far beyond what capture can make, between two laws that are known. Where RNA is the longer the table lies most
    of the way to the captured law, short of it by the share of the squared distance that capture accounts for. Where it is
    the shorter capture accounts for none of it, and the table is gDNA's own law, bit for bit."""
    g, r = _law(g_mean, 70.0), _law(r_mean, 80.0)
    t = _tables(r, g)
    tilted, captured = capture_mixture(g, r)
    w = 1.0 - _distance_sq(g, tilted) / _distance_sq(g, r)
    assert t.decision.weight == pytest.approx(w, rel=1e-9) and 0.85 < w <= 1.0
    between = r ** (1.0 - w) * tilted**w
    np.testing.assert_allclose(t.gdna, between / between.sum(), rtol=1e-6, atol=1e-300)
    np.testing.assert_array_equal(t.rna, r)
    if r_mean < g_mean:
        assert captured == 0.0 and t.decision.weight == 1.0
        np.testing.assert_array_equal(t.gdna, g)


@pytest.mark.parametrize(
    "distance_sq, noise, explained_sq, weight",
    [
        (0.0, 0.0, 0.0, 0.0),
        (0.0, 0.01, 0.04, 0.0),
        (0.04, 0.0, 0.04, 0.0),  # all of it may be capture's
        (0.04, 0.04, 0.0, 0.0),  # or all of it noise
        (0.10, 0.07, 0.04, 0.0),  # or the two together
        (0.16, 0.0, 0.04, 0.75),
        (0.16, 0.04, 0.0, 0.75),
        (0.16, 0.04, 0.04, 0.5),
        (0.16, 0.0, 0.0, 1.0),  # nothing but a difference
    ],
)
def test_the_weight_is_the_part_of_the_distance_that_is_left(
    distance_sq, noise, explained_sq, weight
):
    """``max(D² − N − B², 0) / D²``."""
    assert trust(distance_sq, noise, explained_sq) == pytest.approx(weight, abs=1e-12)


def test_the_weight_rises_with_the_distance_and_never_reaches_one_under_noise():
    distances = np.geomspace(1e-6, 2.0, 4001)
    for noise, explained_sq in ((1e-6, 0.0), (1e-3, 0.0), (0.0, 0.04), (0.02, 0.04)):
        w = np.array([trust(x, noise, explained_sq) for x in distances])
        assert np.all(np.diff(w) >= 0.0) and w[0] == 0.0 and w[-1] > 0.9
        assert w.max() < 1.0
        # and more of either leaves less
        assert trust(0.1, 2.0 * noise, 2.0 * explained_sq) < trust(0.1, noise, explained_sq)


@pytest.mark.parametrize("captured", [0.0, 0.5])
def test_two_noisy_draws_of_one_law_are_hardly_told_apart(captured):
    """Two pools of one law, one of them captured or not, each with its own plug-in variance. They lie a little further
    apart than noise expects more often than not. The table then moves by as little, and never to the noisy law whole."""
    rng, weight = np.random.default_rng(3), []
    for _ in range(60):
        (g, var_g), (r, var_r) = (_drawn(rng, size_biased(G, c), 100_000) for c in (0.0, captured))
        weight.append(_tables(r, g, var_r, var_g).decision.weight)
    assert np.count_nonzero(weight) > 30
    assert np.mean(weight) < 0.2 and max(weight) < 0.35


def test_the_table_moves_without_a_step_as_a_library_deepens():
    """One pair of laws read at depths from a hundred fragments to ten million. The noise falls with the depth, and
    gDNA's table goes from RNA's law to its own by small steps alone."""
    g, r = _law(230.0, 75.0), _law(200.0, 70.0)
    read = [_tables(r, g, r / n, g / n).gdna for n in np.geomspace(1e2, 1e7, 400)]
    step = [0.5 * np.abs(b - a).sum() for a, b in zip(read, read[1:])]
    apart = 0.5 * np.abs(g - r).sum()
    np.testing.assert_array_equal(read[0], r)
    assert 0.5 * np.abs(read[-1] - g).sum() < 0.01 * apart
    assert max(step) < 0.03 * apart


# ── capture only lengthens ─────────────────────────────────────────────────────────────────────────────


def test_an_rna_census_at_most_as_long_as_gdnas_moves_nothing():
    """The mixture's slope at ``c = 0`` is ``mu_r / mu_g − 1``: an RNA census no longer than gDNA's law gives ``c = 0``
    and ``G_c`` is gDNA's own law, bit for bit."""
    for r_mean in (150.0, 200.0, 224.0):
        tilted, c = capture_mixture(G, _law(r_mean, 82.0))
        assert c == 0.0
        np.testing.assert_array_equal(tilted, G)


def test_the_mixture_finds_the_captured_fraction_and_is_whole_when_rna_is_far_longer():
    for captured in (0.05, 0.3, 0.9):
        _, c = capture_mixture(G, size_biased(G, captured))
        assert c == pytest.approx(captured, abs=1e-6)
    tilted, c = capture_mixture(G, _law(400.0, 90.0))
    assert c == 1.0
    np.testing.assert_array_equal(tilted, size_biased(G, 1.0))


def test_the_mixture_is_the_maximum_likelihood_fraction():
    """A brute-force grid over ``[0, 1]`` never beats the returned ``c``."""
    r = _captured(G, 0.5, np.minimum(L, 180.0))
    _, c = capture_mixture(G, r)
    on = r > 0

    def loglik(x):
        with np.errstate(divide="ignore"):
            return float((r[on] * np.log(size_biased(G, x)[on])).sum())

    best = max(loglik(x) for x in np.linspace(0.0, 1.0, 2001))
    assert loglik(c) >= best - 1e-12


def test_what_the_premise_costs():
    """Capture is allowed for in a library that no probe touched too. RNA there that is longer than its gDNA is taken for
    captured, as far as that can be: gDNA's table then lies between the two laws and never beyond RNA's. And a response that
    takes only fragments above a length rewards it faster than proportionally, so a part of it passes for chemistry."""
    g, r = _law(150.0, 50.0), _law(180.0, 55.0)
    t = _tables(r, g)
    assert t.decision.captured == 1.0 and 0.0 < _worth(t) < _worth(_tables(g, r))
    assert L @ g < L @ t.gdna < L @ r
    step = np.where(L > 300.0, L, 0.0)
    assert _tables(_captured(G, 0.6, step), G).decision.weight > 0.5


# ── continuous in every input ──────────────────────────────────────────────────────────────────────────


def test_the_weight_is_continuous_in_all_that_it_reads():
    """No step of a 20,000th of the range moves it by more than a thousandth."""
    distances, others = np.linspace(0.0, 0.25, 20_001), np.linspace(0.0, 0.3, 20_001)
    for w in (
        [trust(x, 0.01, 0.03) for x in distances],
        [trust(0.1, x, 0.03) for x in others],
        [trust(0.1, 0.01, x) for x in others],
    ):
        assert np.ptp(w) > 0.5 and np.abs(np.diff(w)).max() < 1e-3


def test_the_mixture_and_the_weight_are_continuous_through_equal_means():
    """``c`` falls to 0 without a step as RNA's census shortens to gDNA's law, and so does what it explains."""
    cs = np.array([capture_mixture(G, size_biased(G, x))[1] for x in np.linspace(0.05, 0.0, 501)])
    # zero to rounding: at equal laws the slope at c = 0 is a rounding residue of either sign, which the platform's
    # summation order decides, and a positive one leaves c at about residue / curvature (2e-15 on x86-64 Linux)
    assert cs[-1] < 1e-12 and np.max(np.abs(np.diff(cs))) < 1e-3
    laws = [_law(mean, 60.0) for mean in np.linspace(215.0, 235.0, 401)]
    explained = np.array([_tables(r, G).decision.explained for r in laws])
    assert explained[0] == 0.0 and explained[-1] > 0.0 and np.abs(np.diff(explained)).max() < 2e-3


# ── the ends of the path ────────────────────────────────────────────────────────────────────────────────


def test_noise_that_covers_the_difference_is_one_table():
    g, r = _law(201.0, 70.0), _law(200.0, 70.0)
    var = np.full(L.size, 1e-6) * g
    t = _tables(r, g, var_r=var, var_g=var)
    assert hellinger_sq(g, r) < sampling_noise(g, r, var, var)
    assert t.decision.weight == 0.0
    np.testing.assert_array_equal(t.gdna, r)


def test_a_noisy_near_empty_tail_of_one_law_does_not_mask_a_real_gap():
    """Where gDNA's law is all but empty and RNA's is not, a variance carried there must not read as a reason for one law:
    the noise is the null's, read at the two laws' common mass (as when gDNA's law sits near 100 bp, RNA's near 260, and
    gDNA's variance spreads over RNA's lengths).
    """
    g, r = _law(110.0, 30.0), _law(260.0, 60.0)
    g = (g + 1e-12) / (g + 1e-12).sum()
    # at RNA's own lengths gDNA's law sits at its floor, with a variance there in proportion to RNA's mass
    var_g = np.where(L > 200.0, 1e-3 * r, 1e-9 * g)
    var_r = 1e-9 * r
    t = _tables(r, g, var_r=var_r, var_g=var_g)
    assert t.decision.noise == pytest.approx(((var_g + var_r) / (2.0 * (g + r))).sum(), rel=1e-9)
    explained = _distance_sq(g, capture_mixture(g, r)[0])
    w = 1.0 - (t.decision.noise + explained) / _distance_sq(g, r)
    assert t.decision.weight == pytest.approx(w, rel=1e-9) and w > 0.75


def test_the_geometric_path_is_exact_at_both_ends_and_a_law_between():
    r, g = _law(200.0, 70.0), _law(260.0, 80.0)
    np.testing.assert_array_equal(geometric_path(r, g, 0.0), r)
    np.testing.assert_array_equal(geometric_path(r, g, 1.0), g)
    mid = geometric_path(r, g, 0.5)
    assert mid.sum() == pytest.approx(1.0)
    assert np.all(mid[(r > 0) | (g > 0)] > 0.0)
    expected = np.sqrt(r * g)
    np.testing.assert_allclose(mid, expected / expected.sum(), rtol=1e-12, atol=1e-300)


def test_an_rna_law_no_spliced_fragment_measured_shows_no_difference():
    """An empty spliced pool leaves RNA's law at the anchor, a fallback no count measured, and its zero variance is no
    precision: nothing supports a difference then, all of it is chance's, and one law is kept, however far the anchor
    sits from gDNA's law."""
    for g, anchor in (
        (_law(200.0, 70.0), _law(260.0, 80.0)),
        (_law(260.0, 80.0), _law(200.0, 70.0)),
    ):
        t = shared_length_law(anchor, g, ZERO, ZERO, support=0.0)
        assert t.decision.weight == 0.0 and t.decision.contrast == 0.0
        assert t.decision.noise == hellinger_sq(g, anchor)
        np.testing.assert_array_equal(t.gdna, anchor)
        np.testing.assert_array_equal(t.rna, anchor)
        np.testing.assert_array_equal(t.gdna_uncaptured, g)


def test_the_table_moves_no_further_than_gdnas_law_is_supported():
    """The table can move by the support, less what capture explains, and no step lies on the way."""
    support = np.linspace(0.0, 1.0, 21)
    for g, r in ((_law(200.0, 70.0), _law(260.0, 80.0)), (_law(260.0, 80.0), _law(200.0, 70.0))):
        explained = _distance_sq(g, capture_mixture(g, r)[0]) / _distance_sq(g, r)
        weight = [shared_length_law(r, g, ZERO, ZERO, support=x).decision.weight for x in support]
        np.testing.assert_allclose(weight, np.maximum(support - explained, 0.0), atol=1e-9)


def test_a_law_without_a_fragment_of_its_own_gives_one_table():
    """A library with no fragment between genes, or with none spliced, takes one table for both origins, however far the
    anchor lies from the law it has (`pipeline.length_tables`)."""
    from rigel.calibration.fl import fl_models_from_histograms
    from rigel.pipeline import length_tables

    gdna, rna = np.round(_law(260.0, 80.0) * 1e6), np.round(_law(200.0, 70.0) * 1e6)

    def tables(rna_pool, gdna_pool):
        laws = fl_models_from_histograms(
            global_counts=gdna + rna, rna_counts=rna_pool, gdna_counts=gdna_pool, max_size=1000
        )
        return length_tables(laws)

    assert tables(rna, gdna).decision.weight > 0.9
    for t in (tables(rna, ZERO), tables(ZERO, gdna)):
        assert t.decision.weight == 0.0
        np.testing.assert_array_equal(t.gdna, t.rna)


# ── the decision on built laws: pools nested in the anchor as production's are ─────────────────────────────

_BL = np.arange(601, dtype=np.float64)
_PI = np.clip((_BL - 30.0) / 400.0, 0.0, 1.0)


def _built_law(mean: float, sd: float) -> np.ndarray:
    p = stats.gamma.pdf(_BL, a=(mean / sd) ** 2, scale=sd**2 / mean)
    p[:20] = 0.0
    return p / p.sum()


def _built_tables(g_law, r_law, n_rna, seed, *, spliced=True):
    """The length models' kernel (``fl.fl_models_from_histograms``) on a gDNA histogram of every gDNA fragment, a
    spliced pool of RNA's fragments thinned by their junction-crossing chance (none with ``spliced`` False: RNA all
    unspliced), and an anchor of every fragment of both; then the decision exactly as the pipeline hands it over
    (``pipeline.length_tables``)."""
    from rigel.calibration.fl import fl_models_from_histograms
    from rigel.pipeline import length_tables
    from rigel.scan_payload import N_FRAGMENT_POOLS, POOL_DNA_INTERGENIC, POOL_RNA_SPLICED

    rng = np.random.default_rng(seed)
    g_all = rng.multinomial(400_000, g_law).astype(np.float64)
    r_all = rng.multinomial(n_rna, r_law).astype(np.float64)
    pools = np.zeros((N_FRAGMENT_POOLS, _BL.size))
    pools[POOL_DNA_INTERGENIC] = g_all
    if spliced:
        pools[POOL_RNA_SPLICED] = rng.binomial(r_all.astype(np.int64), _PI).astype(np.float64)
    models = fl_models_from_histograms(
        global_counts=g_all + r_all,
        rna_counts=pools[POOL_RNA_SPLICED],
        rna_selection=_PI,
        gdna_counts=g_all,
        max_size=_BL.size - 1,
        pool_counts=pools,
    )
    return length_tables(models)


def test_equal_chemistry_under_capture_is_next_to_one_law_at_every_rna_pool_size():
    """RNA's census is gDNA's law with a part of it captured, from an empty spliced pool to a deep one. With the built
    laws' own variances the two tables are never worth more than a hundredth of a nat a fragment."""
    g = _built_law(225.0, 82.0)
    for n_rna in (0, 1_000, 10_000, 100_000):
        for seed in range(6):
            t = _built_tables(g, size_biased(g, 0.3), n_rna, seed)
            assert _worth(t) < 0.01, (n_rna, seed)


def test_most_of_a_real_gap_measured_by_spliced_fragments_is_kept():
    """The more of it, the more spliced fragments measured it."""
    g = _built_law(225.0, 82.0)
    for r_law in (_built_law(130.0, 50.0), _built_law(300.0, 90.0)):
        explained = _distance_sq(g, capture_mixture(g, r_law)[0]) / _distance_sq(g, r_law)
        for seed in range(3):
            few, many = (_built_tables(g, r_law, n, seed).decision.weight for n in (1_000, 100_000))
            assert 0.5 < few < many <= 1.0
            assert many == pytest.approx(1.0 - explained, abs=0.02)


def test_rna_with_no_spliced_fragment_shows_no_length_difference():
    """RNA in the library but none of it spliced: its law is the anchor, which carries unspliced RNA of another length,
    and nothing measured RNA's own law, so it is one law; the anchor is never read as RNA's census against gDNA's law.
    """
    g = _built_law(225.0, 82.0)
    t = _built_tables(g, _built_law(130.0, 50.0), 200_000, 0, spliced=False)
    assert t.decision.weight == 0.0
    np.testing.assert_array_equal(t.gdna, t.rna)


def test_the_decision_reports_what_it_read():
    g, r = _law(130.0, 60.0), _law(260.0, 80.0)
    d = _tables(r, g).decision
    tilted, captured = capture_mixture(g, r)
    assert d.captured == captured
    assert d.contrast == pytest.approx(np.sqrt(hellinger_sq(g, r)))
    assert d.explained == pytest.approx(np.sqrt(hellinger_sq(g, tilted)))
    assert d.noise == 0.0 and d.weight == pytest.approx(1.0 - (d.explained / d.contrast) ** 2)
