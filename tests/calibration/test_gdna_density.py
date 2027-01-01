"""The gDNA background: the closed forms `poisson_lower_mean` and `nb_lower_mean`, the contamination-robust one-sided
root, the law of a pool some of whose regions are transcribed, and the rate of a reference sequence with copies of its
own."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest
from scipy.optimize import minimize
from scipy.special import expit, log_expit
from scipy.stats import gamma, nbinom, poisson

from rigel.calibration.gdna_density import (
    BackgroundLaw,
    _log_coefficient,
    background_chance,
    background_law,
    log_negbinom,
    nb_lower_mean,
    one_sided_rate,
    poisson_lower_mean,
    reference_rates,
)
from rigel.config import CONSTANTS
from rigel.native import BackgroundPool


LAMS = (0.05, 0.3, 1.0, 2.7, 10.0, 55.5, 200.0, 999.0)


# ── the closed form ──────────────────────────────────────────────────────────────────────────────


@pytest.mark.parametrize("lam", LAMS)
def test_poisson_lower_mean_matches_the_exact_truncated_sum(lam):
    """``E[(lam-N)+] = sum_{k<=lam} (lam-k) P(N=k)``: a different algorithm, not the same formula twice."""
    k = np.arange(0, int(np.floor(lam)) + 1)
    exact = float(((lam - k) * poisson.pmf(k, lam)).sum())
    assert poisson_lower_mean(np.array([lam]))[0] == pytest.approx(exact, rel=1e-12)


@pytest.mark.parametrize("lam", LAMS)
def test_the_two_one_sided_means_are_equal(lam):
    """``E[N-lam] = 0`` forces ``E[(lam-N)+] = E[(N-lam)+]``; the identity halves ``E|N-lam|``."""
    k = np.arange(0, int(lam) + 400)
    upper = float(((k - lam).clip(0) * poisson.pmf(k, lam)).sum())
    assert poisson_lower_mean(np.array([lam]))[0] == pytest.approx(upper, rel=1e-9)


def test_poisson_lower_mean_is_zero_at_zero_and_finite_at_scale():
    assert poisson_lower_mean(np.array([0.0]))[0] == 0.0
    assert np.isfinite(poisson_lower_mean(np.array([1e5]))[0])  # log-space, or this overflows


def test_dropping_the_floor_breaks_the_identity():
    """``lam**(lam+1)/Gamma(lam+1)``, with no ``floor``, is a different function."""
    from scipy.special import gammaln

    lam = 2.7
    wrong = float(np.exp((lam + 1.0) * np.log(lam) - lam - gammaln(lam + 1.0)))
    assert wrong != pytest.approx(poisson_lower_mean(np.array([lam]))[0], rel=1e-6)


def test_the_log_gamma_table_is_the_direct_form_to_the_bit():
    """The log-gamma inside the Poisson identity is evaluated at integers, so it is tabulated, and a table of the same
    function at the same points is exact: over a dense grid the two forms must be equal, not close. Both branches are
    covered (the table is used only when it is smaller than the data, so short arrays fall back to the direct call and
    long ones take the table); a table built at ``k`` instead of ``k + 1`` would fail on every row.
    """
    from scipy.special import gammaln

    from rigel.calibration.gdna_density import log_factorial

    for size in (1, 5, 1000, 200000):
        rng = np.random.default_rng(size)
        for hi in (0.5, 3.0, 40.0, 5000.0):
            k = np.floor(rng.uniform(0.0, hi, size=size))
            assert np.array_equal(log_factorial(k), gammaln(k + 1.0)), f"size={size} hi={hi}"
    # the degenerate ends: an empty array, every k zero, and one huge k that must take the fallback
    assert np.array_equal(log_factorial(np.zeros(0)), gammaln(np.zeros(0) + 1.0))
    assert np.array_equal(log_factorial(np.zeros(7)), gammaln(np.zeros(7) + 1.0))
    big = np.array([1e9, 2.0, 3.0])
    assert np.array_equal(log_factorial(big), gammaln(big + 1.0))


# ── the one-sided rate ───────────────────────────────────────────────────────────────────────────


def test_uncontaminated_poisson_recovers_its_own_rate():
    rng = np.random.default_rng(11)
    e = rng.uniform(50.0, 5000.0, size=4000)
    rho = 0.02
    n = rng.poisson(rho * e).astype(float)
    rate = one_sided_rate(n, e)
    assert rate == pytest.approx(rho, rel=0.05)
    assert rate / (n.sum() / e.sum()) == pytest.approx(1.0, rel=0.05)


def test_the_root_is_that_of_a_plain_bisection():
    """What a rate expects is found once for the objects that share an opportunity, and the root by secants and parabolas.
    A bisection that finds the expectation for each object ends at the same rate, whether none share theirs or many do."""

    def bisected(n, e, low, high):
        for _ in range(200):
            middle = 0.5 * (low + high)
            lam = middle * e
            above = (np.clip(lam - n, 0.0, None) - poisson_lower_mean(lam)).sum() > 0.0
            low, high = (low, middle) if above else (middle, high)
        return low

    rng = np.random.default_rng(5)
    for scale, size in ((0.002, 500), (0.02, 4000), (2.0, 300), (1e-5, 1000)):
        apart = rng.uniform(50.0, 5000.0, size=size)
        for e in (apart, np.ceil(apart / 100.0) * 100.0):
            n = rng.poisson(scale * e).astype(float)
            n[::10] += np.floor(
                10.0 + 2.0 * scale * e[::10]
            )  # RNA puts the root below the pooled rate
            pooled = n.sum() / e.sum()
            assert one_sided_rate(n, e) < pooled
            assert one_sided_rate(n, e) == pytest.approx(bisected(n, e, 0.0, pooled), rel=1e-9)


def test_objects_of_no_weight_do_not_break_the_root():
    """The chance that an object holds gDNA alone may be anything down to the smallest float. Where the objects that hold
    fragments weigh next to nothing the rate is next to nothing, at most the pooled one and never an error."""
    rng = np.random.default_rng(8)
    for _ in range(300):
        n = rng.poisson(10.0 ** rng.uniform(-1, 6, 12)) * (rng.random(12) < 0.6)
        e = 10.0 ** rng.uniform(1, 7, 12)
        w = 10.0 ** rng.uniform(-320, 0, 12)
        rate = one_sided_rate(n, e, rng.choice([1.0, 30.0, np.inf]), w)
        assert 0.0 <= rate <= (w @ n) / (w @ e) * (1.0 + 1e-12)


def test_contamination_moves_the_pooled_rate_but_not_the_one_sided_one():
    """Same gDNA, half the objects given a large additive contaminant: the pooled rate moves, the one-sided one does
    not."""
    rng = np.random.default_rng(3)
    e = rng.uniform(50.0, 5000.0, size=4000)
    rho = 0.02
    clean = rng.poisson(rho * e).astype(float)
    dirty = clean.copy()
    hit = rng.random(e.size) < 0.5
    dirty[hit] += rng.poisson(4.0 * rho * e[hit])

    pooled_shift = (dirty.sum() / e.sum()) / (clean.sum() / e.sum())
    assert pooled_shift > 2.0, "the fixture must actually contaminate, or this test proves nothing"
    rate = one_sided_rate(dirty, e)
    assert rate == pytest.approx(rho, rel=0.10)
    assert rate / (dirty.sum() / e.sum()) < 0.5  # it found the contamination


def test_the_bias_is_one_sided_never_low():
    """Contamination pushes the root up, never down, as the derivation claims."""
    rng = np.random.default_rng(5)
    e = rng.uniform(50.0, 5000.0, size=3000)
    rho = 0.02
    clean = rng.poisson(rho * e).astype(float)
    base = one_sided_rate(clean, e)
    for frac in (0.1, 0.3, 0.6):
        d = clean.copy()
        hit = rng.random(e.size) < frac
        d[hit] += rng.poisson(3.0 * rho * e[hit])
        assert one_sided_rate(d, e) >= base * 0.98


def test_adding_a_contaminant_never_lowers_the_estimate():
    """Monotone in the one direction the biology allows."""
    rng = np.random.default_rng(9)
    e = rng.uniform(100.0, 2000.0, size=1500)
    n = rng.poisson(0.03 * e).astype(float)
    prev = one_sided_rate(n, e)
    for _ in range(4):
        n = n + rng.poisson(0.01 * e)
        cur = one_sided_rate(n, e)
        assert cur >= prev - 1e-12
        prev = cur


def test_no_count_and_no_exposure_give_no_rate():
    """A library without gDNA has no gDNA density, and a pool without room none that a count could show."""
    assert one_sided_rate(np.zeros(100), np.full(100, 500.0)) == 0.0
    assert one_sided_rate(np.ones(10), np.zeros(10)) == 0.0


def test_the_returned_rate_is_actually_a_root():
    """``excess(rate) = 0``, re-derived here rather than taken from the bisection. A check of ``rate > 0`` alone could not
    fail, because a bracket starting at exactly 0.0 already walks off the boundary (``excess(0+) < 0``), so the root is
    checked directly.
    """
    rng = np.random.default_rng(2)
    e = rng.uniform(100.0, 1000.0, size=500)
    n = rng.poisson(0.05 * e).astype(float)
    n[::10] += 20.0  # RNA puts the root below the pooled rate
    rate = one_sided_rate(n, e)
    assert 0.0 < rate < n.sum() / e.sum()

    def excess(rho):
        lam = rho * e
        return float(np.clip(lam - n, 0.0, None).sum() - poisson_lower_mean(lam).sum())

    scale = max(abs(excess(0.0)), abs(excess(2.0 * rate)), 1.0)
    assert abs(excess(rate)) / scale < 1e-9
    assert (
        excess(rate * 0.5) < 0.0 < excess(rate * 2.0)
    )  # and it is the crossing, not a stationary point


def test_misaligned_inputs_raise():
    with pytest.raises(ValueError):
        one_sided_rate(np.ones(4), np.ones(5))


# ── the negative binomial's closed form, and the one-sided root at a size ────────────────────────────

NB_CASES = ((0.7, 3.0), (5.3, 20.0), (97.2, 8.0), (1234.5, 50.0))


@pytest.mark.parametrize(("lam", "size"), NB_CASES)
def test_nb_lower_mean_matches_the_exact_truncated_sum(lam, size):
    """``(lam/size)(m + size) P(X = m)`` against the direct sum ``sum_{k<=m} (lam - k) P(X = k)``: a different
    algorithm, not the same formula twice."""
    k = np.arange(0, int(np.floor(lam)) + 1)
    p = nbinom.pmf(k, size, size / (size + lam))
    exact = float(((lam - k) * p).sum())
    assert nb_lower_mean(np.array([lam]), size)[0] == pytest.approx(exact, rel=1e-10)


def test_nb_lower_mean_is_de_moivre_at_infinite_size():
    lam = np.array(LAMS)
    assert np.array_equal(nb_lower_mean(lam, np.inf), poisson_lower_mean(lam))
    assert nb_lower_mean(lam, 1e12) == pytest.approx(poisson_lower_mean(lam), rel=1e-6)


def test_the_one_sided_root_reads_a_scattered_pool_at_its_own_size():
    """A negative binomial pool (size 20, mean 90): read at its own size the one-sided root is its rate; read as
    Poisson, the expected deficit is far too small and the root lands well below it."""
    rng = np.random.default_rng(3)
    e = np.full(2000, 1800.0)
    lam = rng.gamma(20.0, 0.05 * 1800.0 / 20.0, size=e.size)
    n = rng.poisson(lam).astype(float)
    assert one_sided_rate(n, e, 20.0) == pytest.approx(0.05, rel=0.02)
    assert one_sided_rate(n, e) < 0.95 * 0.05


@pytest.mark.parametrize("size", [1.0, 5.0, np.inf])
def test_the_one_sided_rate_is_at_most_the_pooled_one(size):
    """Transcription only adds to gDNA. On a few counts the equation's root can lie above the pooled rate, and the rate
    is then the pooled one."""
    rng = np.random.default_rng(4)
    reached = []
    for _ in range(50):
        k, e, _ = _pool(rng, gdna=20, n=30)
        w = rng.random(k.size)
        reached.append(one_sided_rate(k, e, size, w) / ((w @ k) / (w @ e)))
    assert max(reached) == pytest.approx(1.0, rel=1e-12)
    assert np.mean(np.array(reached) > 1.0 - 1e-12) > 0.2


# ── the law of the background ────────────────────────────────────────────────────────────────────


def _pool(rng, *, gdna, transcribed=0.0, spread=0.0, n=1000, uneven=1.0):
    """``n`` regions of uneven opportunity that share out ``gdna`` fragments, at a level of this relative variance. This
    share of them holds RNA too, up to 10,000 fragments and every order of magnitude alike. The counts, the opportunity
    and the RNA."""
    e = np.exp(rng.normal(np.log(5000.0), uneven, n))
    level = rng.gamma(1.0 / spread, spread, n) if spread else 1.0
    k = rng.poisson(gdna * level * e / e.sum()).astype(float)
    rna = (rng.random(n) < transcribed) * np.floor(np.exp(rng.uniform(0.0, np.log(1e4), n)))
    return k + rna, e, rna


@pytest.mark.parametrize("transcribed", [0.2, 0.5])
@pytest.mark.parametrize("gdna", [0, 300, 3000, 300_000])
def test_transcription_does_not_set_the_background(gdna, transcribed):
    """A fifth of the regions or half of them hold RNA, some of them thousands of fragments. The law expects the gDNA
    that was laid and, over the whole pool, two fragments in a thousand of the RNA at most."""
    k, e, rna = _pool(np.random.default_rng(1), gdna=gdna, transcribed=transcribed)
    expected = float(np.exp(background_law(k, e, 0.01).log_rate) * e.sum())
    assert 0.8 * gdna < expected < 1.1 * gdna + 2e-3 * rna.sum()


@pytest.mark.parametrize("kept", [0.0, 0.2, 0.5])
def test_regions_an_aligner_loses_do_not_lower_the_rate(kept):
    """One region in twenty is repeated sequence, where the aligner keeps this share of the fragments. The pooled rate
    falls by what is lost. The rate stays that of the other regions, and so of the exons, which are seldom repeats."""
    rng = np.random.default_rng(1)
    _, e, _ = _pool(rng, gdna=0)
    laid = 200_000 * e / e.sum()
    law = background_law(
        rng.poisson(laid * np.where(rng.random(e.size) < 0.05, kept, 1.0)).astype(float), e, 0.01
    )
    assert law.pooled_rate * e.sum() < 0.98 * laid.sum()
    assert np.exp(law.log_rate) * e.sum() == pytest.approx(laid.sum(), rel=0.01)


def test_sparse_rna_moves_the_rate_less_than_the_likeliest_law():
    """Seven regions in ten hold RNA of the gDNA's own size, give or take. No law can distinguish it from scatter: the
    likeliest one has twice the gDNA's rate. The rate read from the shortfalls, which RNA cannot make, stays well below
    that."""
    rate = []
    for seed in range(4):
        rng = np.random.default_rng(seed)
        k, e, _ = _pool(rng, gdna=10_000)
        sparse = np.exp(rng.normal(np.log(10.0), 1.0, k.size)) * (rng.random(k.size) < 0.7)
        law = background_law(k + rng.poisson(sparse), e, 0.01)
        rate.append(np.exp(law.log_rate) * e.sum() / 10_000)
    assert np.mean(rate) < 1.84


@pytest.mark.parametrize("spread", [0.0, 0.1, 0.35, 1.0])
@pytest.mark.parametrize("gdna", [30_000, 3_000_000])
def test_a_clean_pools_rate_and_spread_are_its_own(gdna, spread):
    """gDNA alone, evenly laid or at a level that varies from region to region, up to the widest that does not pile up at
    none: the law has the pool's rate to within its sampling error and its spread to a quarter, and reads no region as
    transcribed."""
    k, e, _ = _pool(np.random.default_rng(2), gdna=gdna, spread=spread)
    law = background_law(k, e, 0.01)
    error = np.sqrt(1.0 / gdna + spread * np.sum(e**2) / e.sum() ** 2)
    assert np.exp(law.log_rate) * e.sum() == pytest.approx(gdna, rel=4.0 * error)
    assert 1.0 / law.size == pytest.approx(spread, abs=0.25 * spread + 0.01)
    assert law.kept > 0.97 * e.size


def test_the_pools_likelihood_is_its_definitions_and_its_slopes_are_its_own():
    """The native sum the law is climbed on, against scipy's negative binomial, and its two slopes against differences of
    the value. Each object's chance of holding gDNA alone is its part of the likelihood."""
    k, e, _ = _pool(np.random.default_rng(6), gdna=2_000, transcribed=0.3, spread=0.2, n=300)
    any_count, floor = -np.log(k + 1.0) - 2.0, CONSTANTS.calibration.rate_log_floor
    pool = BackgroundPool(k, e, any_count, floor)
    rate, odds, spread = np.log(1.3 * k.sum() / e.sum()), -0.7, 0.15

    def evaluate(rate, odds, pool=pool):
        return pool.loglik(
            _log_coefficient(k, 1.0 / spread),
            np.exp(rate),
            spread,
            expit(odds),
            log_expit(-odds),
            log_expit(odds),
        )

    clean = log_expit(-odds) + nbinom.logpmf(
        k, 1.0 / spread, 1.0 / (1.0 + spread * np.exp(rate) * e)
    )
    each = np.logaddexp(clean, log_expit(odds) + any_count)
    value, by_rate, by_odds = evaluate(rate, odds)
    assert value == pytest.approx(each.sum(), rel=1e-12)
    np.testing.assert_allclose(pool.alone(), np.exp(clean - each), rtol=1e-9)
    step = 1e-5
    assert by_rate == pytest.approx(
        (evaluate(rate + step, odds)[0] - evaluate(rate - step, odds)[0]) / (2.0 * step), rel=1e-6
    )
    assert by_odds == pytest.approx(
        (evaluate(rate, odds + step)[0] - evaluate(rate, odds - step)[0]) / (2.0 * step), rel=1e-6
    )
    # a climb steps as far as a rate below every float's, where the floor under the mean decides an object's reading
    assert np.exp(-1e4) == 0.0
    clean = log_expit(1e4) + log_negbinom(k, np.exp(-1e4) * e, 1.0 / spread)
    far = np.logaddexp(clean, log_expit(-1e4) + any_count)
    assert np.any(clean > log_expit(-1e4) + any_count) and np.isfinite(evaluate(-1e4, -1e4)).all()
    assert evaluate(-1e4, -1e4)[0] == pytest.approx(far.sum(), rel=1e-12)
    for wrong in (k[1:], np.r_[k, 0.0]):
        with pytest.raises(ValueError):
            pool.loglik(wrong, 1.0, spread, 0.5, -0.7, -0.7)
        with pytest.raises(ValueError):
            BackgroundPool(k, wrong, any_count, floor)
        with pytest.raises(ValueError):
            BackgroundPool(k, e, wrong, floor)


def test_the_threads_move_no_bit_of_the_law():
    """The fit stops at a tolerance, so a last bit moved in its likelihood or a slope could move the law by far more."""
    k, e, _ = _pool(np.random.default_rng(8), gdna=9_000, transcribed=0.1, spread=0.3, n=9000)
    at = _log_coefficient(k, 4.0), k.sum() / e.sum(), 0.25, 0.1, np.log(0.9), np.log(0.1)
    floor = CONSTANTS.calibration.rate_log_floor
    alone = BackgroundPool(k, e, -np.log(k + 1.0), floor)
    sums, law = alone.loglik(*at), background_law(k, e, 0.01)
    for threads in (2, 3, 8):
        pool = BackgroundPool(k, e, -np.log(k + 1.0), floor, threads)
        assert pool.loglik(*at) == sums and np.array_equal(pool.alone(), alone.alone())
        assert background_law(k, e, 0.01, threads) == law


def test_a_deep_even_pool_with_transcription_reads_no_spread():
    """Six hundred fragments a region, evenly laid, and RNA in a fifth of the regions. At the narrow spreads the law is a
    spike, every octave of the rate can lie outside it, and a climb from there can stop where every region is
    transcribed. Going on from the last spread's end it stays on the spike."""
    for seed in (7, 17):
        rng = np.random.default_rng(seed)
        k, e, _ = _pool(rng, gdna=60_000, transcribed=0.2, n=100, uneven=0.03)
        assert background_law(k, e, 0.01).size > 500.0


def test_a_region_may_hold_any_number_of_fragments():
    """Unannotated ribosomal genes can take most of a deep library. The law's cost does not grow with what one region
    holds, and its rate stays that of the rest."""
    k, e, _ = _pool(np.random.default_rng(4), gdna=30_000)
    k[0] = 1e13
    assert np.exp(background_law(k, e, 0.01).log_rate) * e.sum() == pytest.approx(30_000, rel=0.05)


def test_a_pool_of_less_than_a_fragment_a_region_is_gdna():
    """Reads that lie in several places count for a part in each. Twelve regions of nine tenths of a fragment each are the
    evenest pool there is, and most of it is kept."""
    law = background_law(np.full(12, 0.9), np.full(12, 2000.0), 0.01)
    assert np.exp(law.log_rate) * 2000.0 == pytest.approx(0.9, rel=0.02)
    assert law.kept > 6.0


# ── the rate on each reference sequence ──────────────────────────────────────────────────────────


def test_every_reference_has_the_rate_of_its_own_regions():
    """A genome at forty copies and a chromosome that lost one of its two are read at what their regions hold, whatever a
    few that depart from the rest hold. The rate of one that holds none is half a fragment's. One with no intergenic
    region at all could hold any number of copies, and nothing is expected of it."""
    rng = np.random.default_rng(5)
    library, many, uneven, lost, few, none, bare = range(7)
    regions = {library: 2000, many: 30, uneven: 300, lost: 300, few: 1, none: 1}
    ref = np.repeat(list(regions), list(regions.values()))
    count = rng.poisson(10.0 * np.array([1.0, 40.0, 1.0, 0.5, 0.0, 0.0])[ref]).astype(float)
    count[ref == few] = 3.0
    count[[2000, 2030, 2031, 2032]] = (
        1e5  # one of the copies' regions, three of the uneven reference's
    )
    exposure = np.full(ref.size, 1000.0)
    exposure[ref >= few] = 5.0
    law = background_law(count[ref == library], exposure[ref == library], 0.01)
    rate = reference_rates(count, exposure, ref, bare + 1, law.size)
    assert rate[many] == pytest.approx(0.4, rel=0.05)
    assert rate[lost] == pytest.approx(0.005, rel=0.1)
    assert rate[library] == pytest.approx(0.01, rel=0.05)
    assert count[ref == uneven].sum() / exposure[ref == uneven].sum() > 0.5
    assert rate[uneven] == pytest.approx(0.01, rel=0.1)
    assert 0.5 < rate[few] < 0.8 and rate[none] == 0.1 and rate[bare] == 0.0


def test_the_references_are_read_each_by_itself_in_any_order():
    """The objects of many references lie in any order, as regions and then boundaries do. Each reference has the rate
    that its own objects have alone, and every object is handed over once: a draft genome has a hundred thousand of
    them."""
    rng = np.random.default_rng(3)
    ref = rng.integers(0, 40, 2000)
    exposure = rng.uniform(100.0, 1000.0, ref.size)
    count = rng.poisson(0.01 * (1 + ref % 5) * exposure).astype(float)
    size = 50.0
    rate = reference_rates(count, exposure, ref, 41, size)
    alone = [one_sided_rate(count[ref == r], exposure[ref == r], size) for r in range(40)]
    assert rate[:40].tolist() == alone and rate[40] == 0.0


def _peaks(k, e, spread):
    """Every peak of the posterior of the rate and of the odds of RNA at this ``spread``, from their definition, by climbs
    from every second octave of the rate that use no slope: its height and each object's chance of holding gDNA alone."""
    any_count = -np.log(k + 1.0) - np.log(np.sum(1.0 / np.arange(1.0, k.max() + 2.0)))
    top, found = np.log(k.sum() / e.sum()), []

    def ways(at):
        gdna = nbinom.logpmf(k, 1.0 / spread, 1.0 / (1.0 + spread * np.exp(at[0]) * e))
        return log_expit(-at[1]) + gdna, log_expit(at[1]) + any_count

    def cost(at):
        prior = 0.5 * (at[0] + log_expit(at[1]) + log_expit(-at[1]))
        return -np.logaddexp(*ways(at)).sum() - prior

    for octaves in range(0, int(np.log2(2.0 * k.sum())) + 1, 2):
        start = top - octaves * np.log(2.0), 0.0
        end = minimize(cost, start, method="L-BFGS-B", bounds=((None, top), (None, None)))
        if not any(abs(end.fun - height) < 1e-4 for height, _ in found):
            alone, rna = ways(end.x)
            found.append((end.fun, np.exp(alone - np.logaddexp(alone, rna))))
    return found


def _evenly(counts):
    """Gaps of 1,000 bases that hold these counts."""
    return np.array(counts, dtype=float), np.full(len(counts), 1000.0)


# most of thirty gaps at 149 and the others at none, as where an aligner places nothing in them
THIRTY = [0, 164, 154, 144, 0, 179, 124, 0, 163, 150, 160, 115, 0, 0, 133]
THIRTY += [139, 0, 0, 157, 0, 138, 147, 163, 0, 151, 164, 0, 149, 144, 0]


@pytest.mark.parametrize(
    "pool, step, to",
    [
        (dict(gdna=40, transcribed=0.3), 0.5, 0.125),
        (dict(gdna=400, transcribed=0.4, spread=0.3), 0.5, 0.125),
        (dict(gdna=9_000, transcribed=0.3, spread=0.1), 0.5, 0.125),
        (THIRTY, 0.25, 0.05),
        ([60, 60, 200, 201], 1.0, 0.01),
        ([1, 2, 2, 3, 23, 73, 259, 285], 1.0, 0.01),
        ([0, 0, 4, 78, 0, 12], 1.0, 0.01),
        ([100, 100, 0, 0], 1.0, 0.01),
    ],
)
def test_the_law_is_the_mean_of_the_peaks(pool, step, to):
    """Pools of a few gaps, and shallow ones and deeper ones that RNA or an aligner's losses changed in a third of the
    regions. At every ``step`` of the spread in octaves every peak of the posterior is a law. It counts by its height, as
    far as it leaves any region with gDNA alone. Its rate is the one that the shortfalls give, at least half a fragment in
    the regions that it leaves. The pool's rate is the mean of theirs on the square root, and its spread theirs and the
    scatter of their logarithms about it. More regions know the spread to less than an octave, and two explanations count
    as they do here though the steps are halved about one of them."""
    k, e = (
        _evenly(pool)
        if isinstance(pool, list)
        else _pool(np.random.default_rng(6), n=120, **pool)[:2]
    )
    spreads = 2.0 ** -np.arange(0.0, np.log2(k.sum()) + 1.0, step)
    laws = [(spread, *peak) for spread in spreads for peak in _peaks(k, e, spread)]
    spread, cost, alone = (np.array(x) for x in zip(*laws))
    rate = np.array(
        [max(one_sided_rate(k, e, 1.0 / s, a), 0.5 / (a @ e)) for s, a in zip(spread, alone)]
    )
    weight = np.exp(cost.min() - cost) * (1.0 - np.prod(1.0 - alone, axis=1))
    weight /= weight.sum()
    mean = (weight @ np.sqrt(rate)) ** 2
    phi = weight @ (spread + np.log(rate / mean) ** 2)
    law = background_law(k, e, 0.01)
    assert law.kept == pytest.approx((weight @ alone).sum(), rel=to)
    assert law.log_rate == pytest.approx(np.log(mean), abs=to)
    assert 1.0 / law.size == pytest.approx(phi + 1.0 / (weight @ alone @ k + 0.5), rel=to)
    assert law.rate_shape == pytest.approx(weight @ alone @ k + 0.5, rel=2.0 * to)


@pytest.mark.parametrize(
    "held, gaps, rna",
    [(held, gaps, rna) for held, gaps in [(0, 5), (5, 5), (30, 3)] for rna in (1e3, 1e5, 1e7)]
    + [(5, 3, 1e3), (5, 3, 1e5)],
)
def test_a_gap_full_of_rna_does_not_set_the_background(held, gaps, rna):
    """A few gaps hold as much as each other and one holds a thousand to ten million fragments of RNA. That all of them are
    drawn at the mean of the counts is as good as impossible, but its rate is up to a million times the others'. The
    background stays at the others' level, to a half or to half a fragment in all of them. Three gaps of five fragments
    hold it against a hundred thousand of RNA."""
    k, e = _evenly([held] * gaps + [rna])
    rate, alone = np.exp(background_law(k, e, 0.01).log_rate), _evenly([held] * gaps)
    beside = np.exp(background_law(*alone, 0.01).log_rate)
    assert rate == pytest.approx(beside, rel=0.5, abs=0.5 / alone[1].sum())


@pytest.mark.parametrize("held", [[1, 2, 1], [10, 32, 19], [100, 310, 190]])
def test_short_gaps_with_rna_do_not_set_the_background(held):
    """Two gaps of 30 and 50 places, into which transcripts run on past their genes, hold 5 and 8 fragments of RNA. Three of
    1,000 to 3,000 places hold gDNA at a hundredth of that density and more. The rate is that of the long ones to a half,
    though the short ones agree with each other: no rate above the pooled one is a law's likeliest."""
    k, e = np.array([5.0, 8.0, *held]), np.array([30.0, 50.0, 1000.0, 3000.0, 2000.0])
    rate = np.exp(background_law(k, e, 0.01).log_rate)
    assert rate == pytest.approx(sum(held) / 6000.0, rel=0.5)


# a gap's counts in each of which some hold nothing or nearly so, and the others gDNA
FEW_AND_EMPTY = [
    [100, 100, 0, 0],
    [200, 200, 0, 0],
    [30, 30, 0, 0],
    [100, 105, 0, 0, 98, 0, 110, 0],
    [178, 271, 99, 120, 1, 1, 0, 1],
    [143, 41, 0, 0, 5, 0],
]


@pytest.mark.parametrize(
    "counts",
    [
        [60, 60, 200, 200],
        [60, 60, 200, 201],
        [1024, 2, 13, 84, 7],
        [60, 6, 134, 6, 2, 89],
        [4, 19, 45, 292, 1967, 1021, 8, 8],
        [1, 2, 2, 3, 23, 73, 259, 285],
        [7, 1182],
        [0, 0, 4, 78, 0, 12],
        [100, 100, 1, 0],
        *FEW_AND_EMPTY,
    ],
)
def test_one_fragment_does_not_choose_a_law(counts):
    """Two gaps at sixty fragments and two at two hundred are a level that varies by half, or an even one and RNA in two of
    them. The two are as likely, and so are other such pairs in pools of a few gaps, or a level that lies where some gaps
    hold nothing. One fragment more, in whichever gap, does not choose between them: introns that hold half as much as the
    gaps in the mean, as much and twice as much are at the background as likely as before, to an eighth."""
    k, e = _evenly(counts)
    introns = np.mean(k) * np.array([0.5, 1.0, 2.0]), np.full(3, 1000.0)
    chance = background_chance(*introns, background_law(k, e, 0.01))
    for gap in range(k.size):
        more = background_law(k + (np.arange(k.size) == gap), e, 0.01)
        np.testing.assert_allclose(background_chance(*introns, more), chance, atol=0.125)


@pytest.mark.parametrize("counts", FEW_AND_EMPTY)
def test_gaps_that_hold_nothing_make_no_rna_of_what_the_others_hold(counts):
    """Half of a few gaps hold gDNA and the others nothing, because the aligner places no read in them or because probes
    lie beside the first. Which of them show the level of an intron is not known, so one that holds as much as the full
    gaps is gDNA by far more than even odds."""
    k, e = _evenly(counts)
    full = np.median(k[k > k.max() / 4.0])
    assert background_chance([full], [1000.0], background_law(k, e, 0.01))[0] > 0.7


@pytest.mark.parametrize(
    "counts",
    [
        [2_234_036, 367_799, 820_785, 994_560],
        [725_409, 2_108_963, 1_088_396, 973_799, 1_090_245],
        [488_720, 140_178, 56_783],
        [809_568, 1_878_374],
    ],
)
def test_no_gap_at_a_level_of_its_own_is_an_even_background(counts):
    """Gaps of a million fragments or so, each at a level of its own. The likeliest law of all takes one or two of them for
    the background, exactly even, and the others for RNA, and an intron a tenth above that rate would be RNA. All laws
    together leave the level as uncertain as a few gaps can."""
    law = background_law(*_evenly(counts), 0.01)
    assert 1.0 / law.size > 0.005
    assert min(counts) < 1000.0 * np.exp(law.log_rate) < max(counts)


def test_what_is_unknown_of_the_rate_is_kept_apart_from_the_spread():
    """``rate_shape`` is half a fragment and the pool's own, those of the RNA in it left out. ``size`` joins it with the
    spread between places."""
    empty = background_law(np.zeros(10), np.full(10, 1000.0), 0.01)
    assert empty.rate_shape == empty.size == 0.5
    bare = background_law(np.zeros(10), np.zeros(10), 0.01)
    assert not bare.informative and bare.rate_shape == np.inf

    counts, exposure, _ = _pool(np.random.default_rng(2), gdna=30_000, spread=0.35)
    uneven = background_law(counts, exposure, 0.01)
    assert uneven.rate_shape == pytest.approx(30_000, rel=0.05)
    assert 1.0 / uneven.size - 1.0 / uneven.rate_shape == pytest.approx(0.35, rel=0.35)

    counts, exposure, rna = _pool(np.random.default_rng(1), gdna=300, transcribed=0.5)
    assert rna.sum() > 10_000
    assert 0.5 * 300 < background_law(counts, exposure, 0.01).rate_shape < 2.0 * 300


@pytest.mark.parametrize("gdna, spread", [(0, 0.0), (1, 0.0), (40, 0.3), (30_000, 0.3)])
def test_the_law_at_known_rates(gdna, spread):
    """The quantiles of the rate's posterior, in order. Their mean is the rate, and they lie as far apart as so many fragments
    leave it unknown. Each law's size holds the spread between places alone."""
    shape = gdna + 0.5
    law = BackgroundLaw(
        np.log(2e-3), 1.0 / (spread + 1.0 / shape), 9, 9e3, 0.01, 2e-3, 9.0, rate_shape=shape
    )
    laws = law.at_rates(15)
    rates = np.exp([at.log_rate for at in laws])
    assert len(laws) == 15 and (np.diff(rates) > 0.0).all()
    below = gamma.cdf(rates, shape, scale=2e-3 / shape)
    np.testing.assert_allclose(below, (np.arange(15) + 0.5) / 15, rtol=1e-9)
    assert rates.mean() == pytest.approx(2e-3, rel=0.15)
    for at in laws:
        assert 1.0 / at.size == pytest.approx(spread, abs=1e-12)
        assert at.at_rates(15) == [at]
        assert replace(at, log_rate=law.log_rate, size=law.size, rate_shape=shape) == law


def test_a_known_rate_has_no_quantiles():
    known = BackgroundLaw(np.log(2e-3), 7.0, 9, 9e3, 0.01, 2e-3, 9.0)
    assert known.at_rates(15) == [known]
    bare = background_law(np.zeros(3), np.zeros(3), 0.01)
    assert bare.at_rates(15) == [bare]
