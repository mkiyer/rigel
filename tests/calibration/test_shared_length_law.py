"""``shared_length_law``: one length table for both origins unless the data show a difference capture cannot make.

On equal chemistry the scorer's two tables are one array however strong the capture, because a captured census of gDNA's
law sits inside the bound; of a real gap the table keeps the part that neither capture nor sampling noise can make, so
nothing jumps as a library deepens and two noisy draws of one law are never told apart in full; capture only lengthens,
so an RNA census no longer than gDNA's law moves nothing; the mixture stays within RNA's captured fraction, and more
capture never widens what is left; the bound is the worst case over every capture response that rewards length at most
proportionally, and only over those; the weight and the mixture are continuous in every input; with no capture and no
noise each origin keeps its own law; a law that no fragment of its own measured gives one law; and the geometric path is
exact at both ends. On laws built from nested pools and handed over as the pipeline hands them, equal chemistry under capture
is one law at every RNA pool size, most of a gap that the spliced fragments measure is kept, and RNA with no spliced
fragment is one law.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy import stats

from rigel.calibration.shared_length_law import (
    capture_bound,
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


def _captured(g: np.ndarray, kappa: float, m: np.ndarray) -> np.ndarray:
    """``g``'s census under a capture response ``m(l)`` with captured fraction ``kappa``: ``(1 − kappa) g + kappa g m /
    <m>``, the response's weight ``1 + beta m(l)`` written at the fraction it captures."""
    out = (1.0 - kappa) * g + kappa * g * m / float(g @ m)
    return out / out.sum()


G = _law(225.0, 82.0)


def _tables(r, g, kappa, var_r=ZERO, var_g=ZERO):
    return shared_length_law(r, g, var_r, var_g, kappa, measured=True)


# ── one law where capture explains the difference ──────────────────────────────────────────────────────


@pytest.mark.parametrize("kappa", [0.2, 0.6, 0.98])
def test_equal_chemistry_under_capture_is_one_table(kappa):
    """RNA's census is gDNA's law captured at every fraction up to ``kappa``: the gDNA table is the RNA table."""
    for fraction in (0.0, 0.5 * kappa, kappa):
        r = size_biased(G, fraction)
        t = _tables(r, G, kappa)
        assert t.decision.weight == 0.0
        np.testing.assert_array_equal(t.gdna, r)
        assert t.rna is not t.gdna


def test_a_saturating_capture_response_is_one_table_too():
    """Overlap with a probe saturates at the probe's length: a response inside the bound's premise."""
    for probe in (60.0, 150.0, 400.0):
        r = _captured(G, 0.9, np.minimum(L, probe))
        assert _tables(r, G, 0.9).decision.weight == 0.0


def _drawn(rng, law: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    """``n`` fragments drawn from a law: the law they show, and its plug-in variance."""
    p = rng.multinomial(n, law) / n
    return p, p / n


def test_sampling_noise_alone_is_one_table_under_capture():
    """Two independent draws of one law, each with its plug-in variance: the noise term absorbs the difference."""
    rng = np.random.default_rng(11)
    for n_g, n_r in ((20_000, 100_000), (200_000, 1_000_000)):
        for _ in range(20):
            (g, var_g), (r, var_r) = _drawn(rng, G, n_g), _drawn(rng, size_biased(G, 0.5), n_r)
            assert _tables(r, g, 0.9, var_r, var_g).decision.weight == 0.0


# ── of a real gap, what neither noise nor capture can make ──────────────────────────────────────────────


def _distance_sq(a: np.ndarray, b: np.ndarray) -> float:
    """The squared Hellinger distance by the two laws' overlap."""
    return 2.0 * (1.0 - float(np.sqrt(a * b).sum()))


@pytest.mark.parametrize(
    "g_mean, r_mean", [(130.0, 260.0), (260.0, 130.0), (200.0, 300.0), (300.0, 200.0)]
)
def test_a_real_gap_keeps_the_part_that_capture_cannot_make(g_mean, r_mean):
    """A gap far beyond what capture can make, between two laws that are known: the table lies nearly all the way to the
    tilted law, short of it by the share of the squared distance that capture could account for."""
    g, r = _law(g_mean, 70.0), _law(r_mean, 80.0)
    t = _tables(r, g, 0.9)
    w = 1.0 - _distance_sq(g, size_biased(g, 0.9)) / _distance_sq(g, r)
    assert t.decision.weight == pytest.approx(w, rel=1e-9) and 0.9 < w < 1.0
    tilted, _ = capture_mixture(g, r, 0.9)
    between = r ** (1.0 - w) * tilted**w
    np.testing.assert_allclose(t.gdna, between / between.sum(), rtol=1e-6, atol=1e-300)
    np.testing.assert_array_equal(t.rna, r)


@pytest.mark.parametrize(
    "distance_sq, noise, bound_sq, weight",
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
def test_the_weight_is_the_part_of_the_distance_that_is_left(distance_sq, noise, bound_sq, weight):
    """``max(D² − N − B², 0) / D²``."""
    assert trust(distance_sq, noise, bound_sq) == pytest.approx(weight, abs=1e-12)


def test_the_weight_rises_with_the_distance_and_never_reaches_one_under_noise():
    distances = np.geomspace(1e-6, 2.0, 4001)
    for noise, bound_sq in ((1e-6, 0.0), (1e-3, 0.0), (0.0, 0.04), (0.02, 0.04)):
        w = np.array([trust(x, noise, bound_sq) for x in distances])
        assert np.all(np.diff(w) >= 0.0) and w[0] == 0.0 and w[-1] > 0.9
        assert w.max() < 1.0
        # and more of either leaves less
        assert trust(0.1, 2.0 * noise, 2.0 * bound_sq) < trust(0.1, noise, bound_sq)


def test_two_noisy_draws_of_one_law_are_hardly_told_apart():
    """Two pools of one law, without capture, each with its own plug-in variance. They lie a little further apart than
    noise expects more often than not. The table then moves by as little, and never to the noisy law whole."""
    rng, weight = np.random.default_rng(3), []
    for _ in range(60):
        (g, var_g), (r, var_r) = _drawn(rng, G, 100_000), _drawn(rng, G, 100_000)
        weight.append(_tables(r, g, 0.0, var_r, var_g).decision.weight)
    assert np.count_nonzero(weight) > 30
    assert np.mean(weight) < 0.2 and max(weight) < 0.35


def test_the_table_moves_without_a_step_as_a_library_deepens():
    """One pair of laws read at depths from a hundred fragments to ten million. The noise falls with the depth, and
    gDNA's table goes from RNA's law to its own by small steps alone."""
    g, r = _law(200.0, 70.0), _law(230.0, 75.0)
    read = [_tables(r, g, 0.0, r / n, g / n).gdna for n in np.geomspace(1e2, 1e7, 400)]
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
        tilted, c = capture_mixture(G, _law(r_mean, 82.0), 0.9)
        assert c == 0.0
        np.testing.assert_array_equal(tilted, G)


def test_the_mixture_never_exceeds_kappa_and_reaches_it_when_rna_is_far_longer():
    for kappa in (0.1, 0.5, 0.9):
        _, c = capture_mixture(G, _law(400.0, 90.0), kappa)
        assert c == kappa
        _, c = capture_mixture(G, size_biased(G, 0.3 * kappa), kappa)
        assert 0.0 < c <= kappa


def test_the_mixture_is_the_maximum_likelihood_fraction():
    """A brute-force grid over ``[0, kappa]`` never beats the returned ``c``."""
    r = _captured(G, 0.5, np.minimum(L, 180.0))
    kappa = 0.9
    _, c = capture_mixture(G, r, kappa)
    on = r > 0

    def loglik(x):
        return float((r[on] * np.log(size_biased(G, x)[on])).sum())

    best = max(loglik(x) for x in np.linspace(0.0, kappa, 2001))
    assert loglik(c) >= best - 1e-12


def test_more_capture_never_leaves_a_wider_contrast():
    """The family is nested in ``kappa``: a larger captured fraction can only bring gDNA's law nearer RNA's census."""
    r = _law(300.0, 90.0)

    def kl(a, b):
        on = (a > 0) & (b > 0)
        return float((a[on] * np.log(a[on] / b[on])).sum())

    previous = np.inf
    for kappa in np.linspace(0.0, 0.95, 39):
        tilted, _ = capture_mixture(G, r, kappa)
        here = kl(r, tilted)
        assert here <= previous + 1e-12
        previous = here


# ── the bound is a bound, and only under its premise ─────────────────────────────────────────────────────


def _proportional_responses(rng, n):
    """Random capture responses that reward length at most proportionally: ``m(l) = l s(l)``, ``s`` non-increasing and
    ``m`` non-decreasing (a probe overlap that grows with length and saturates). Each step keeps ``s(l + 1) / s(l)`` in
    ``[l / (l + 1), 1]``, the whole class, with half the draws concave."""
    out = []
    lo = np.divide(L[1:-1], L[2:])
    for k in range(n):
        if k % 2:
            steps = np.sort(rng.uniform(0.0, 1.0, L.size - 1))[::-1] ** rng.uniform(0.2, 5.0)
            out.append(np.concatenate(([0.0], np.cumsum(steps))))
            continue
        u = rng.uniform(0.0, 1.0, lo.size) ** rng.uniform(0.2, 5.0)
        s = np.concatenate(([1.0, 1.0], np.cumprod(lo + u * (1.0 - lo))))
        out.append(L * s)
    return out


def test_the_bound_is_the_worst_case_over_proportional_capture_responses():
    """For every response whose capture weight grows at most in proportion to length, the captured census is no further
    from the law than the size-biased one at the same captured fraction, in Hellinger distance, KL and chi-square alike
    (convex order)."""
    rng = np.random.default_rng(5)
    on = G > 0

    def kl(a, b):
        return float((a[on] * np.log(a[on] / b[on])).sum())

    def chi2(a, b):
        return float(((a[on] - b[on]) ** 2 / b[on]).sum())

    for m in _proportional_responses(rng, 300):
        for kappa in (0.2, 0.6, 0.95):
            census, linear = _captured(G, kappa, m), size_biased(G, kappa)
            assert hellinger_sq(G, census) <= capture_bound(G, kappa) * (1.0 + 1e-9)
            assert kl(census, G) <= kl(linear, G) * (1.0 + 1e-9)
            assert chi2(census, G) <= chi2(linear, G) * (1.0 + 1e-9)


def test_a_response_rewarding_length_faster_than_proportionally_can_exceed_the_bound():
    """The premise is necessary: capture that takes only fragments above a length breaks the bound."""
    step = np.where(L > 300.0, L, 0.0)
    assert hellinger_sq(G, _captured(G, 0.6, step)) > 5.0 * capture_bound(G, 0.6)


# ── continuous in every input ──────────────────────────────────────────────────────────────────────────


def test_the_weight_is_continuous_in_the_distance_the_noise_and_the_bound():
    """No step of a 20,000th of the range moves it by more than a thousandth."""
    distances, others = np.linspace(0.0, 0.25, 20_001), np.linspace(0.0, 0.3, 20_001)
    for w in (
        [trust(x, 0.01, 0.03) for x in distances],
        [trust(0.1, x, 0.03) for x in others],
        [trust(0.1, 0.01, x) for x in others],
    ):
        assert np.ptp(w) > 0.5 and np.abs(np.diff(w)).max() < 1e-3


def test_the_mixture_is_continuous_in_kappa_and_through_equal_means():
    r = _law(300.0, 90.0)
    cs = np.array([capture_mixture(G, r, k)[1] for k in np.linspace(0.0, 0.95, 2001)])
    assert np.max(np.abs(np.diff(cs))) < 1e-3
    # through equal means: c falls to 0 continuously as RNA's census shortens to gDNA's law
    cs = np.array(
        [capture_mixture(G, size_biased(G, x), 0.9)[1] for x in np.linspace(0.05, 0.0, 501)]
    )
    # zero to rounding: at equal laws the slope at c = 0 is a rounding residue of either sign, which the platform's
    # summation order decides, and a positive one leaves c at about residue / curvature (2e-15 on x86-64 Linux)
    assert cs[-1] < 1e-12 and np.max(np.abs(np.diff(cs))) < 1e-3


# ── no capture, and the ends of the path ─────────────────────────────────────────────────────────────────


def test_with_no_capture_and_no_noise_each_origin_keeps_its_own_law():
    """``kappa = 0``: no mixture, no bound, and the whole of a difference that is known: gDNA's own law, bit for bit."""
    g, r = _law(200.0, 70.0), _law(215.0, 75.0)
    t = _tables(r, g, 0.0)
    assert t.decision.captured == 0.0 and t.decision.bound == 0.0 and t.decision.weight == 1.0
    np.testing.assert_array_equal(t.gdna, g)
    np.testing.assert_array_equal(t.gdna_uncaptured, g)


def test_noise_that_covers_the_difference_is_one_table_even_without_capture():
    g, r = _law(200.0, 70.0), _law(201.0, 70.0)
    var = np.full(L.size, 1e-6) * g
    t = _tables(r, g, 0.0, var_r=var, var_g=var)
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
    t = _tables(r, g, 0.7, var_r=var_r, var_g=var_g)
    assert t.decision.noise == pytest.approx(((var_g + var_r) / (2.0 * (g + r))).sum(), rel=1e-9)
    distance, bound = _distance_sq(g, r), _distance_sq(g, size_biased(g, 0.7))
    w = 1.0 - (t.decision.noise + bound) / distance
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
    precision: the decision reads no RNA measurement as no difference and keeps one law, however far the anchor sits
    from gDNA's law, with or without capture."""
    g, anchor = _law(200.0, 70.0), _law(260.0, 80.0)
    for kappa in (0.0, 0.7):
        t = shared_length_law(anchor, g, ZERO, ZERO, kappa, measured=False)
        d = t.decision
        assert d.weight == 0.0 and d.contrast == 0.0 and d.captured == 0.0 and d.noise == 0.0
        assert d.rna_captured_fraction == kappa and d.bound == pytest.approx(
            np.sqrt(capture_bound(g, kappa))
        )
        np.testing.assert_array_equal(t.gdna, anchor)
        np.testing.assert_array_equal(t.rna, anchor)
        np.testing.assert_array_equal(t.gdna_uncaptured, g)


def test_a_law_without_a_fragment_of_its_own_gives_one_table(monkeypatch):
    """`pipeline.length_tables` tells the decision whether both laws were measured. A library with no fragment between
    genes, or with none spliced, takes one table for both origins, however far the anchor lies from the law it has."""
    import rigel.calibration.capture_eff_length as capture
    from rigel.calibration.fl import fl_models_from_histograms
    from rigel.pipeline import length_tables

    monkeypatch.setattr(capture, "rna_captured_fraction", lambda *_: 0.0)
    gdna, rna = np.round(_law(260.0, 80.0) * 1e6), np.round(_law(200.0, 70.0) * 1e6)

    def tables(rna_pool, gdna_pool):
        laws = fl_models_from_histograms(
            global_counts=gdna + rna, rna_counts=rna_pool, gdna_counts=gdna_pool, max_size=1000
        )
        return length_tables(laws, None, None)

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


def _built_tables(monkeypatch, g_law, r_law, n_rna, kappa, seed, *, spliced=True):
    """The length models' kernel (``fl.fl_models_from_histograms``) on a gDNA histogram of every gDNA fragment, a
    spliced pool of RNA's fragments thinned by their junction-crossing chance (none with ``spliced`` False: RNA all
    unspliced), and an anchor of every fragment of both; then the decision exactly as the pipeline hands it over
    (``pipeline.length_tables``), at a captured fraction ``kappa``."""
    import rigel.calibration.capture_eff_length as cel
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
    monkeypatch.setattr(cel, "rna_captured_fraction", lambda calibration, region_arrays: kappa)
    return length_tables(models, None, None)


def test_equal_chemistry_under_capture_is_one_law_at_every_rna_pool_size(monkeypatch):
    """RNA's census is gDNA's law captured at half the captured fraction, from an empty spliced pool to a deep one: the
    built laws' own variances keep it one law in every library."""
    g = _built_law(225.0, 82.0)
    for n_rna in (0, 1_000, 10_000, 100_000):
        for seed in range(6):
            t = _built_tables(monkeypatch, g, size_biased(g, 0.3), n_rna, 0.6, seed)
            assert t.decision.weight == 0.0, (n_rna, seed)


@pytest.mark.parametrize("kappa", [0.0, 0.6])
def test_most_of_a_real_gap_measured_by_spliced_fragments_is_kept(monkeypatch, kappa):
    """The more of it, the more spliced fragments measured it."""
    g = _built_law(225.0, 82.0)
    for r_law in (_built_law(130.0, 50.0), _built_law(300.0, 90.0)):
        bound = _distance_sq(g, size_biased(g, kappa)) / _distance_sq(g, r_law)
        for seed in range(3):
            few, many = (
                _built_tables(monkeypatch, g, r_law, n, kappa, seed).decision.weight
                for n in (1_000, 100_000)
            )
            assert 0.5 < few < many < 1.0
            assert many == pytest.approx(1.0 - bound, abs=0.02)


@pytest.mark.parametrize("kappa", [0.0, 0.6])
def test_rna_with_no_spliced_fragment_shows_no_length_difference(monkeypatch, kappa):
    """RNA in the library but none of it spliced: its law is the anchor, which carries unspliced RNA of another length,
    and nothing measured RNA's own law, so it is one law; the anchor is never read as RNA's census against gDNA's law.
    """
    g = _built_law(225.0, 82.0)
    t = _built_tables(monkeypatch, g, _built_law(130.0, 50.0), 200_000, kappa, 0, spliced=False)
    assert t.decision.weight == 0.0
    np.testing.assert_array_equal(t.gdna, t.rna)


def test_the_decision_reports_what_it_read():
    g, r = _law(130.0, 60.0), _law(260.0, 80.0)
    t = _tables(r, g, 0.7)
    d = t.decision
    assert d.rna_captured_fraction == 0.7 and 0.0 <= d.captured <= 0.7
    assert d.contrast == pytest.approx(np.sqrt(hellinger_sq(g, r)))
    assert d.bound == pytest.approx(np.sqrt(capture_bound(g, 0.7)))
    assert d.noise == 0.0 and d.weight == pytest.approx(1.0 - (d.bound / d.contrast) ** 2)
