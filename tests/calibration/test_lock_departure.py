"""The locks' departure: how much of a locked object's count is gDNA, by its strands or, without them, by its count.

An object the annotation admits no RNA strand at is assigned to gDNA. gDNA lands on either genome strand evenly, a
transcribed molecule on its own strand's column, so a stranded library's locked objects show which of them hold
something else, and how much of each one's count its two strands can share. An unstranded library's carry no such
information. There a count that the library's background explains is gDNA, and a higher one is as far as the library is
captured. Strands that keep a part of their information show that as far as they do.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import expit, logit
from scipy.stats import binom

from rigel.calibration.gdna_density import BackgroundLaw, background_chance
from rigel.calibration.lock_departure import (
    counts_at_worth,
    LockFit,
    excess_is_gdna,
    fit_lock_by_count,
    fit_lock_departure,
)

KAPPA = 0.99


def _gdna(rng, mean, size):
    """All-gDNA objects: a Poisson count at ``mean``, its strands balanced."""
    g = rng.poisson(mean, size)
    u = rng.binomial(g, 0.5)
    return u, g - u


def _with_rna(rng, u, v, rna, on_plus, kappa=KAPPA):
    """The same objects with ``rna`` transcribed fragments each, on one strand at ``kappa``."""
    s = rng.binomial(rna, kappa, u.shape[0])
    return (u + s, v + rna - s) if on_plus else (u + rna - s, v + s)


# --- the three properties the form has by construction ----------------------------------------------------------------


def test_a_dead_strand_channel_is_the_lock():
    """At κ = ½ transcribed fragments are balanced too: the strands are uninformative, and every object keeps its count,
    however one-sided."""
    fit = fit_lock_departure([40, 3, 0, 17], [0, 3, 0, 2], 0.5)
    assert fit.departure == 0.0 and fit.evidence == 0.0 and fit.n_objects == 3
    assert np.all(fit.share == 1.0) and np.all(fit.variance == 0.0)
    assert np.all(fit.rna_pos == 0.0) and np.all(fit.rna_neg == 0.0)


@pytest.mark.parametrize("seed", range(8))
def test_an_all_gdna_library_is_the_lock(seed):
    """Three thousand objects holding only gDNA, sixty fragments each on average. Binomial noise is not departure: the
    fit keeps their gDNA to a part in a thousand, where the bare shared part, twice the smaller strand, gives up a
    tenth of it."""
    rng = np.random.default_rng(seed)
    u, v = _gdna(rng, 60.0, 3000)
    fit = fit_lock_departure(u, v, KAPPA)
    n = (u + v).astype(float)
    assert (fit.share * n).sum() > 0.999 * n.sum(), (fit.departure, (fit.share * n).sum() / n.sum())
    assert (2.0 * np.minimum(u, v)).sum() < 0.92 * n.sum()


def test_most_all_gdna_libraries_are_the_lock_exactly():
    """Under the lock the likelihood's slope at ε = 0 has mean zero and a long right tail, so its maximum is at 0 in
    most all-gDNA libraries, and the fit is then the lock to the bit."""
    exact = 0
    for seed in range(40):
        u, v = _gdna(np.random.default_rng(100 + seed), 30.0, 2000)
        fit = fit_lock_departure(u, v, KAPPA)
        exact += fit.departure == 0.0 and bool(np.all(fit.share == 1.0))
    assert exact >= 30, exact


def test_transcription_on_both_strands_alike_stays_gdna():
    """A locked object holding as much transcription from one strand as from the other is balanced. Its strands cannot
    distinguish it from gDNA, and it keeps its count."""
    rng = np.random.default_rng(7)
    u, v = _gdna(rng, 20.0, 2000)
    u, v = _with_rna(rng, u, v, 30, True)
    u, v = _with_rna(rng, u, v, 30, False)
    fit = fit_lock_departure(u, v, KAPPA)
    n = (u + v).astype(float)
    assert (fit.share * n).sum() > 0.995 * n.sum(), fit.departure


# --- gDNA until proven otherwise ----------------------------------------------------------------------------------------


def test_a_lock_is_gdna_until_its_own_strands_show_otherwise():
    """A library where one lock in three is one-sided, so its rate of departed locks is high. A lock whose own strands
    do not favour the departed reading is still all gDNA, exactly: one fragment, which is no evidence either way; a
    balanced pair; three and three; thirty and thirty-one. The library's rate sets how much a one-sided lock's strands
    count for. It never moves a lock by itself."""
    u = np.concatenate([[1, 0, 1, 2, 3, 10, 30, 301], np.full(200, 40), np.full(400, 20)]).astype(
        float
    )
    v = np.concatenate([[0, 1, 1, 1, 3, 10, 31, 300], np.zeros(200), np.full(400, 20)]).astype(
        float
    )
    fit = fit_lock_departure(u, v, KAPPA)
    assert fit.departure > 0.2, fit.departure
    assert np.all(fit.share[:8] == 1.0), fit.share[:8]
    assert np.all(fit.variance[:8] == 0.0)
    assert np.all(fit.rna_pos[:8] == 0.0) and np.all(fit.rna_neg[:8] == 0.0)
    assert np.all(fit.share[8:208] < 0.2)


@pytest.mark.parametrize(("gdna", "kept_at_least"), [(13.0, 0.98), (60.0, 0.995)])
def test_all_gdna_locks_among_departed_ones_keep_their_gdna(gdna, kept_at_least):
    """Two thousand all-gDNA locks, holding a dozen fragments each or sixty, beside a hundred that also hold eighty
    transcribed ones. An all-gDNA lock is one-sided only by chance, and the deeper it is the less chance gives: the
    dozen-fragment locks keep 98 % of their gDNA and the sixty-fragment ones 99.5 %."""
    rng = np.random.default_rng(17)
    u0, v0 = _gdna(rng, gdna, 2000)
    u1, v1 = _with_rna(rng, *_gdna(rng, gdna, 100), 80, on_plus=True)
    fit = fit_lock_departure(np.concatenate([u0, u1]), np.concatenate([v0, v1]), KAPPA)
    n = (u0 + v0).astype(float)
    kept = fit.share[:2000] * n
    assert kept.sum() > kept_at_least * n.sum(), (fit.departure, kept.sum() / n.sum())


def test_where_every_lock_is_shallow_each_is_read_on_its_own_strands():
    """Two thousand all-gDNA locks of a fragment or two beside a hundred departed ones. Shallow locks cannot pin the
    library's rate, which reads high, so each lock stands on its own strands: one fragment, or a balanced two or three,
    is all gDNA exactly; two or three on one strand are read as departed in part. The all-gDNA locks keep about 19
    fragments in 20."""
    rng = np.random.default_rng(17)
    u0, v0 = _gdna(rng, 1.3, 2000)
    u1, v1 = _with_rna(rng, *_gdna(rng, 1.3, 100), 80, on_plus=True)
    fit = fit_lock_departure(np.concatenate([u0, u1]), np.concatenate([v0, v1]), KAPPA)
    n, share = (u0 + v0).astype(float), fit.share[:2000]
    assert fit.departure > 0.5, fit.departure
    assert np.all(share[n == 1.0] == 1.0)
    balanced = (n >= 2.0) & (np.abs(u0 - v0) <= 1)
    assert balanced.sum() > 100 and np.all(share[balanced] == 1.0)
    one_sided = (n >= 2.0) & (np.minimum(u0, v0) == 0)
    assert one_sided.sum() > 100 and np.all(share[one_sided] < 1.0)
    pair = one_sided & (n == 2.0)
    assert pair.sum() > 50 and np.all(share[pair] > 0.8), share[pair].min()
    assert (share * n).sum() > 0.93 * n.sum(), (share * n).sum() / n.sum()


# --- a departed lock --------------------------------------------------------------------------------------------------


def _mixed(seed, *, gdna=60.0, rna=80, n_null=2000, n_departed=100):
    rng = np.random.default_rng(seed)
    u0, v0 = _gdna(rng, gdna, n_null)
    g = _gdna(rng, gdna, n_departed)
    u1, v1 = _with_rna(rng, *g, rna, on_plus=True)
    return np.concatenate([u0, u1]), np.concatenate([v0, v1]), n_null, (g[0] + g[1]).astype(float)


def test_a_departed_lock_counts_as_gdna_what_its_strands_share():
    """One object in twenty holds eighty transcribed fragments on its sixty of gDNA. The departed objects are assigned
    their gDNA, within a tenth, and not their count; the rest keep theirs to a part in a hundred."""
    u, v, n_null, gdna = _mixed(1)
    fit = fit_lock_departure(u, v, KAPPA)
    n = (u + v).astype(float)
    gdna_count = fit.share * n
    assert 0.9 * gdna.sum() < gdna_count[n_null:].sum() < 1.1 * gdna.sum(), (
        gdna_count[n_null:].sum(),
        gdna.sum(),
        n[n_null:].sum(),
    )
    assert gdna_count[:n_null].sum() > 0.99 * n[:n_null].sum(), (
        gdna_count[:n_null].sum() / n[:n_null].sum()
    )
    assert fit.departure > 0.0 and fit.evidence > 100.0


def test_the_remainder_is_on_the_strand_that_holds_it():
    """The simplex closes, and the transcribed part is assigned to the strand whose column holds the excess: the plus
    strand's under a sense protocol, the minus strand's when read 1 is antisense."""
    u, v, n_null, _ = _mixed(2)
    for kappa, pos_heavy in ((KAPPA, True), (1.0 - KAPPA, False)):
        fit = fit_lock_departure(u, v, kappa)
        np.testing.assert_allclose(fit.share + fit.rna_pos + fit.rna_neg, 1.0, rtol=0, atol=1e-12)
        pos, neg = fit.rna_pos[n_null:].sum(), fit.rna_neg[n_null:].sum()
        assert (pos > 20.0 * neg) if pos_heavy else (neg > 20.0 * pos), (kappa, pos, neg)


def test_a_library_with_no_gdna_reads_every_lock_as_departed():
    """Every locked object one-sided: the library's rate is 1, and a few of each one's forty fragments are assigned to
    gDNA, two or three on average: twice its smaller strand and the width of that."""
    rng = np.random.default_rng(3)
    s = rng.binomial(40, KAPPA, 200)
    fit = fit_lock_departure(s, 40 - s, KAPPA)
    assert fit.departure > 0.99
    gdna_count = fit.share * 40.0
    assert gdna_count.mean() < 3.0 and gdna_count.max() < 10.0, (
        gdna_count.mean(),
        gdna_count.max(),
    )


def test_a_one_sided_lock_departs_further_as_its_count_grows():
    """In a library where one lock in six is one-sided, a lock holding fragments on one strand only is read as departed
    by degrees: one fragment proves nothing, two a little, and each further one more. A spectrum, with no count at which
    the reading switches."""
    kept = []
    for n in (1, 2, 3, 5, 8, 13, 21):
        u = np.concatenate([[n], np.full(300, 20), np.full(60, 40)]).astype(float)
        v = np.concatenate([[0], np.full(300, 20), np.zeros(60)]).astype(float)
        kept.append(float(fit_lock_departure(u, v, KAPPA).share[0]))
    assert kept[0] == 1.0, kept
    assert all(a > b for a, b in zip(kept, kept[1:])), kept
    assert kept[1] > 0.9 and kept[-1] < 0.2, kept


def test_a_lock_that_shares_about_one_fragment_has_no_location():
    """A one-sided lock's shared part is a bound near zero, a fragment or two give or take as much. Its log share is
    wider than one nat², the landscape's location floor, so it does not train the landscape; a lock that is all gDNA
    is certain."""
    u = np.concatenate([np.full(300, 30), np.full(60, 40)])
    v = np.concatenate([np.full(300, 30), np.zeros(60)])
    fit = fit_lock_departure(u, v, KAPPA)
    assert np.all(fit.variance[300:] > 1.0), fit.variance[300]
    assert np.all(fit.variance[:300] < 0.01), fit.variance[0]


def test_the_two_strands_are_read_alike():
    """Swapping an object's two columns swaps the strand its remainder is assigned to and changes nothing else, from one
    fragment to two hundred on one strand: the share and its spread are the same to rounding, and finite."""
    u = np.array([1, 0, 5, 40, 200, 200, 3, 60, 31, 0], float)
    v = np.array([0, 2, 0, 1, 0, 2, 3, 20, 29, 200], float)
    one, other = fit_lock_departure(u, v, KAPPA), fit_lock_departure(v, u, KAPPA)
    assert one.departure == pytest.approx(other.departure, rel=1e-9)
    np.testing.assert_allclose(one.share, other.share, rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(one.rna_pos, other.rna_neg, rtol=1e-9, atol=1e-12)
    assert np.all(np.isfinite(one.variance)) and np.all(np.isfinite(other.variance))
    np.testing.assert_allclose(one.variance, other.variance, rtol=1e-6, atol=1e-9)


def test_an_object_with_no_fragment_keeps_the_lock():
    fit = fit_lock_departure([0, 40, 0], [0, 0, 0], KAPPA)
    assert fit.n_objects == 1
    assert fit.share[0] == 1.0 and fit.share[2] == 1.0 and fit.variance[0] == 0.0


def test_counts_are_whole_fragments():
    with pytest.raises(ValueError, match="whole fragments"):
        fit_lock_departure([1.5], [1.0], KAPPA)
    with pytest.raises(ValueError, match="aligned"):
        fit_lock_departure([1.0, 2.0], [1.0], KAPPA)


# --- the closed forms against brute force -----------------------------------------------------------------------------


def _brute(u, n, kappa, eps):
    """One object's null probability, share and Var(log share) by direct integration over the departed share."""
    a = binom.pmf(u, n, 0.5)
    parts = []
    for q in (kappa, 1.0 - kappa):

        def lik(f, q=q):
            return binom.pmf(u, n, 0.5 * f + (1.0 - f) * q)

        b = quad(lik, 0.0, 1.0, limit=200)[0]
        m1 = quad(lambda f: f * lik(f), 0.0, 1.0, limit=200)[0]
        l1 = quad(lambda f: np.log(f) * lik(f), 0.0, 1.0, limit=200)[0]
        l2 = quad(lambda f: np.log(f) ** 2 * lik(f), 0.0, 1.0, limit=200)[0]
        parts.append((b, m1, l1, l2))
    b = 0.5 * (parts[0][0] + parts[1][0])
    w = min(1.0, a / ((1.0 - eps) * a + eps * b))
    total = parts[0][0] + parts[1][0]
    mean = (parts[0][1] + parts[1][1]) / total
    first = (1.0 - w) * (parts[0][2] + parts[1][2]) / total
    second = (1.0 - w) * (parts[0][3] + parts[1][3]) / total
    return w, w + (1.0 - w) * mean, second - first * first


@pytest.mark.parametrize("kappa", [0.99, 0.9, 0.7, 0.02])
def test_the_closed_forms_match_direct_integration(kappa):
    """Each object's share and the spread of its log share, against quadrature over the departed share at the fitted
    rate: the share to 1e-9, the variance to the midpoint quantiles' discretization."""
    u = np.array([0, 1, 3, 5, 10, 12, 20, 38, 40, 7, 30, 30], float)
    v = np.array([1, 0, 3, 0, 10, 2, 22, 2, 0, 33, 30, 28], float)
    fit: LockFit = fit_lock_departure(u, v, kappa)
    assert 0.0 < fit.departure < 1.0
    for j in range(u.shape[0]):
        w, share, var = _brute(u[j], u[j] + v[j], kappa, fit.departure)
        assert fit.share[j] == pytest.approx(share, rel=1e-9, abs=1e-12), (j, u[j], v[j])
        assert fit.variance[j] == pytest.approx(var, rel=0.05, abs=2e-4), (j, u[j], v[j], w)


# --- deep stranded counts (log-domain numerical stability) ------------------------------------------------------------


def _one_sided_analytic(n: int, q: float):
    """Exact departed log Bayes factor and departed posterior mean gDNA share for all-sense counts ``(n, 0)`` at
    specificity ``q > 0.5``."""
    # b = [q^(n+1) - (1-q)^(n+1)] / [(2q-1)(n+1)] averaged over both strands; null a = 2^(-n)
    log_b = (
        (n + 1) * np.log(q)
        + np.log1p(-np.exp((n + 1) * np.log((1.0 - q) / q)))
        - np.log((2.0 * q - 1.0) * (n + 1))
    )
    log_a = -n * np.log(2.0)
    # E[p | plus strand] = (n+1)/(n+2) * (q^(n+2) - 0.5^(n+2)) / (q^(n+1) - 0.5^(n+1))
    log_num = (n + 2) * np.log(q) + np.log1p(-np.exp((n + 2) * np.log(0.5 / q)))
    log_den = (n + 1) * np.log(q) + np.log1p(-np.exp((n + 1) * np.log(0.5 / q)))
    ep = ((n + 1) / (n + 2)) * np.exp(log_num - log_den)
    mean_f = (q - ep) / (q - 0.5)
    return float(log_b - log_a), float(mean_f)


@pytest.mark.parametrize(
    ("kappa", "n", "expected_share"),
    [
        (0.95, 10_000, 0.00021107),
        (0.95, 15_000, 0.00014072),
        (0.99, 50_000, 0.00004041),
        (0.99, 75_000, 0.00002694),
        (0.99927, 1_020_000, 0.00000196),
    ],
)
def test_deep_one_sided_lock_does_not_underflow_to_gdna(kappa, n, expected_share):
    """A single deep one-sided locked object must stay departed and match the analytic share and log Bayes factor
    rather than underflowing to share = 1."""
    log_bf, exact_share = _one_sided_analytic(n, kappa)
    assert exact_share == pytest.approx(expected_share, abs=1e-8)

    fit_pos = fit_lock_departure([float(n)], [0.0], kappa)
    assert fit_pos.departure == 1.0
    assert fit_pos.evidence == pytest.approx(log_bf, rel=1e-9)
    assert fit_pos.share[0] == pytest.approx(exact_share, rel=1e-9, abs=1e-12)
    assert fit_pos.kept[0] == pytest.approx(0.0, abs=1e-12)
    assert fit_pos.rna_pos[0] == pytest.approx(1.0 - exact_share, rel=1e-9)
    assert fit_pos.rna_neg[0] == pytest.approx(0.0, abs=1e-12)
    assert fit_pos.share[0] + fit_pos.rna_pos[0] + fit_pos.rna_neg[0] == pytest.approx(
        1.0, rel=0, abs=1e-12
    )
    assert np.isfinite(fit_pos.variance[0]) and fit_pos.variance[0] == pytest.approx(
        np.pi**2 / 6.0, rel=1e-3
    )

    # Reflected counts (0, n) must agree identically with strands swapped
    fit_neg = fit_lock_departure([0.0], [float(n)], kappa)
    assert fit_neg.departure == fit_pos.departure
    assert fit_neg.evidence == pytest.approx(fit_pos.evidence, rel=1e-12)
    assert fit_neg.share[0] == pytest.approx(fit_pos.share[0], rel=1e-12)
    assert fit_neg.rna_neg[0] == pytest.approx(fit_pos.rna_pos[0], rel=1e-12)
    assert fit_neg.rna_pos[0] == pytest.approx(0.0, abs=1e-12)
    assert fit_neg.variance[0] == pytest.approx(fit_pos.variance[0], rel=1e-9)


def test_deep_partial_imbalance_balanced_and_unstranded():
    """Deep locks with partial strand imbalance, exact balance, and reflected counts obey conservation, symmetry,
    nonnegative finite variance, and q = 0.5 invariance."""
    u = np.array([75_000, 0, 74_500, 500, 73_000, 2_000, 50_000, 40, 20], dtype=float)
    v = np.array([0, 75_000, 500, 74_500, 2_000, 73_000, 50_000, 0, 20], dtype=float)
    fit = fit_lock_departure(u, v, KAPPA)
    reflected = fit_lock_departure(v, u, KAPPA)

    # Conservation and finite nonnegative variance everywhere
    np.testing.assert_allclose(fit.share + fit.rna_pos + fit.rna_neg, 1.0, rtol=0, atol=1e-12)
    assert np.all(np.isfinite(fit.share)) and np.all((fit.share >= 0.0) & (fit.share <= 1.0))
    assert np.all(np.isfinite(fit.variance)) and np.all(fit.variance >= 0.0)

    # Exact symmetry under strand swap
    assert fit.departure == pytest.approx(reflected.departure, rel=1e-12)
    assert fit.evidence == pytest.approx(reflected.evidence, rel=1e-12)
    np.testing.assert_allclose(fit.share, reflected.share, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(fit.rna_pos, reflected.rna_neg, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(fit.variance, reflected.variance, rtol=1e-9, atol=1e-12)

    # Deep balanced lock keeps the lock completely
    assert fit.share[6] == 1.0 and fit.kept[6] == 1.0 and fit.variance[6] == 0.0
    assert fit.rna_pos[6] == 0.0 and fit.rna_neg[6] == 0.0

    # Deep one-sided locks inside a mixed batch still depart accurately
    assert fit.share[0] == pytest.approx(0.00002694, abs=1e-8)
    assert fit.share[1] == pytest.approx(0.00002694, abs=1e-8)
    assert fit.rna_pos[0] > 0.9999 and fit.rna_neg[1] > 0.9999

    # Deep partial imbalance (74500, 500) has p_hat = 0.9933 > 0.99: tiny gDNA share on + strand
    assert (
        fit.share[2] < 0.005
        and fit.rna_pos[2] > 0.995
        and fit.rna_neg[2] == pytest.approx(0.0, abs=1e-12)
    )
    # (73000, 2000) has p_hat = 73/75 = 0.97333 < 0.99: share near (0.99 - 73/75) / 0.49 = 0.03401
    expected_partial = (KAPPA - 73_000.0 / 75_000.0) / (KAPPA - 0.5)
    assert fit.share[4] == pytest.approx(expected_partial, rel=1e-2)
    assert fit.rna_pos[4] == pytest.approx(1.0 - fit.share[4], rel=1e-9)

    # Unstranded q = 0.5 keeps the lock even at 75,000 fragments
    unstranded = fit_lock_departure(u, v, 0.5)
    assert unstranded.departure == 0.0 and unstranded.evidence == 0.0
    assert np.all(unstranded.share == 1.0) and np.all(unstranded.variance == 0.0)


# --- without strands: by the count alone --------------------------------------------------------------------------------

LAW = BackgroundLaw(
    log_rate=float(np.log(1e-2)),
    size=50.0,
    n_objects=1000,
    total_exposure=1e6,
    departure=0.01,
    pooled_rate=1e-2,
    kept=1000.0,
)
EXPOSURE = 1000.0  # a mean of ten fragments


def test_a_count_that_the_background_explains_is_the_lock():
    """Up to the background's mean every object is the lock, and so is an empty one. Somewhat above it an object leaves
    only as far as a departure explains its count better."""
    n = np.arange(41.0)
    fit = fit_lock_by_count(n, np.full(41, EXPOSURE), LAW, 0.0)
    assert np.all(fit.kept[:11] == 1.0) and np.all(fit.share[:11] == 1.0)
    assert np.all(fit.variance[:11] == 0.0) and np.all(np.diff(fit.kept[10:]) < 0.0)
    assert fit.kept[14] > 0.95 and fit.kept[40] < 0.01
    at_background = background_chance(n, np.full(41, EXPOSURE), LAW)
    np.testing.assert_allclose(fit.kept, at_background, atol=1e-15)
    assert fit.n_objects == 40 and fit.departure == pytest.approx(1.0 - fit.kept[1:].mean())


def test_a_raised_object_is_gdna_as_far_as_the_library_is_captured():
    """Three hundred fragments where ten are expected. Capture leaves all of them gDNA. Without it the background's ten
    are, and the rest is RNA of either strand. Between the two the lock keeps the chance of capture."""
    for captured in (0.0, 0.25, 1.0):
        fit = fit_lock_by_count([300.0], [EXPOSURE], LAW, captured)
        assert fit.kept[0] == pytest.approx(captured, abs=1e-6)
        assert fit.share[0] * 300.0 == pytest.approx(300.0 * captured + 10.0 * (1.0 - captured))
        assert fit.rna_pos[0] == fit.rna_neg[0] == pytest.approx(0.5 * (1.0 - fit.share[0]))
    assert fit.departure == 0.0 and fit.variance[0] == 0.0


def test_a_departed_objects_gdna_is_as_uncertain_as_its_two_readings():
    """The log of the share is 0 where the object is the lock and the log of the background's part where it is not, as
    wide as one draw of the background: the spread of the two together, drawn."""
    fit = fit_lock_by_count([60.0], [EXPOSURE], LAW, 0.3)
    rng = np.random.default_rng(1)
    away = rng.random(2_000_000) >= fit.kept[0]
    log_share = np.where(
        away,
        np.log(10.0 / 60.0) + rng.normal(0.0, np.sqrt(1.0 / 10.0 + 1.0 / 50.0), away.size),
        0.0,
    )
    assert fit.variance[0] == pytest.approx(log_share.var(), rel=5e-3)


def test_no_locked_object_is_no_departure():
    fit = fit_lock_by_count([], [], LAW, 0.0)
    assert fit.departure == 0.0 and fit.n_objects == 0 and fit.share.size == 0


# --- whether an excess over the background is gDNA ------------------------------------------------------------------------


def _excesses(rng, gdna, rna, kappa: float, mean: float = 10.0):
    """``(plus, minus, support, mean, above)`` as :func:`excess_is_gdna` takes them: each object holds ``gdna`` fragments
    that lie on both strands evenly and ``rna`` of one strand, on the plus column at ``kappa``, where the background leads
    to expect ``mean``. All that they hold beyond it is an excess for certain."""
    plus = rng.binomial(gdna, 0.5) + rng.binomial(rna, kappa)
    minus = np.asarray(gdna) + rna - plus
    support = fit_lock_departure(plus, minus, kappa).support
    return plus, minus, support, np.full(plus.size, mean), np.ones(plus.size)


@pytest.mark.parametrize("captured", [0.0, 0.2, 1.0])
@pytest.mark.parametrize("part", [0.0, 0.3, 1.0])
def test_how_often_an_excess_is_gdna_is_where_the_objects_strands_put_it(part, captured):
    """Three hundred objects of a stranded library, ``part`` of them raised by gDNA and the others by RNA. Where every
    fragment's strand is kept, the pooled share is the one under which their strands are likeliest, with the chance of
    capture counting for one object, and each object's own chance follows from it by Bayes' rule."""
    rng, n = np.random.default_rng(3), 300
    raised = np.arange(n) < part * n
    size = rng.integers(12, 60, n)
    u, v, support, mean, above = _excesses(rng, np.where(raised, size, 10), size * ~raised, KAPPA)
    above = rng.random(n)
    chance, often = excess_is_gdna(u, v, support, KAPPA, 0.0, mean, above, captured, 1.0)
    # both readings beside the lock's: gDNA that the strands can share, and the background's part beside RNA of a strand
    lock, share = binom.logpmf(u, u + v, 0.5), mean / (u + v)
    beside = [binom.pmf(u, u + v, 0.5 * share + (1.0 - share) * q) for q in (KAPPA, 1.0 - KAPPA)]
    gdna, rna = np.exp(support + lock), 0.5 * sum(beside)

    def lacks(pi):
        prior = captured * np.log(pi) + (1.0 - captured) * np.log(1.0 - pi)
        return -(above @ np.log(pi * gdna + (1.0 - pi) * rna)) - prior

    best = minimize_scalar(lacks, bounds=(1e-12, 1.0 - 1e-12), method="bounded")
    assert often == pytest.approx(best.x, abs=1e-4)
    assert often == pytest.approx(part, abs=0.15)
    np.testing.assert_allclose(
        chance, often * gdna / (often * gdna + (1.0 - often) * rna), rtol=1e-6, atol=1e-12
    )


@pytest.mark.parametrize("captured", [0.0, 0.15, 0.9, 1.0])
def test_the_objects_share_counts_as_far_as_a_fragments_strand_keeps_its_information(captured):
    """All of the objects say that an excess is gDNA, or all that it is RNA. Where a strand keeps nothing the chance of
    capture stands, and where it keeps all of it the objects' share does. Between them the share moves from the one to
    the other in proportion, without a jump and never beyond either, and each object's own strands count beside it."""
    rng = np.random.default_rng(4)
    for gdna, rna in ((40, 0), (10, 30)):
        u, v, support, mean, above = _excesses(rng, np.full(80, gdna), np.full(80, rna), 0.9)
        kept = np.linspace(0.0, 1.0, 41)
        chance, often = zip(
            *(excess_is_gdna(u, v, support, 0.9, 0.0, mean, above, captured, k) for k in kept),
            strict=True,
        )
        shares = np.array(often)
        assert shares[0] == captured and (shares[-1] > 0.9) == (rna == 0)
        np.testing.assert_allclose(shares, captured + kept * (shares[-1] - captured), atol=1e-12)
        # what each object's own strands add to the share does not depend on it
        odds = logit(excess_is_gdna(u, v, support, 0.9, 0.0, mean, above, 0.5, 0.0)[0])
        for each, share in zip(chance, often, strict=True):
            np.testing.assert_allclose(each, expit(logit(share) + odds), rtol=1e-9, atol=1e-15)


def test_without_strands_an_excess_is_gdna_at_the_chance_of_capture():
    chance, often = excess_is_gdna(
        [40, 3], [0, 3], [0.0, 0.0], 0.5, 0.0, [1.0, 1.0], [1.0, 1.0], 0.3, 0.0
    )
    assert often == 0.3 and chance.tolist() == [0.3, 0.3]


def test_one_deep_place_does_not_decide_for_a_weakly_stranded_library():
    """Six fragments of ten lie on their own strand. One place holds a million, of a repeated RNA that lies on both
    strands alike, so that its strands say gDNA with a certainty that nothing else in the library has. A hundred others
    hold a few dozen, which say nothing. The library was not captured. How much an excess is gDNA there moves by no more
    than the twenty-fifth part of its information that a fragment's strand keeps."""
    kappa = 0.6
    kept = 4.0 * (kappa - 0.5) ** 2
    u, v, support, mean, above = _excesses(np.random.default_rng(5), np.full(101, 30), 0, kappa)
    u[0] = v[0] = 500_000
    support = fit_lock_departure(u, v, kappa).support
    for captured in (0.0, 0.01):
        given = (u, v, support, kappa, 0.0, mean, above, captured)
        chance, often = excess_is_gdna(*given, kept)
        assert excess_is_gdna(*given, 1.0)[1] > 0.5  # what the objects say by themselves
        assert captured < often <= captured + kept and chance[0] > 0.99
        assert np.median(chance[1:]) < 0.1


@pytest.mark.parametrize("kappa", [1.0 - 1e-7, 1e-7])
@pytest.mark.parametrize("captured", [0.0, 0.5, 1.0])
def test_strands_that_are_kept_raise_no_warning_at_a_million_fragments(kappa, captured):
    """The rate of a library of ten million spliced fragments that all lie on their own strand, under either protocol.
    Objects of a million fragments on one strand, on the other, on both alike and nearly all on one, and of a few. Every
    number is finite. Unless every excess is taken for the one or the other, what lies on both strands alike is gDNA,
    and what lies on one is not where the background leads to expect no fragment on the other."""
    u = np.array([1e6, 0.0, 5e5, 1e6 - 3.0, 1.0, 40.0])
    v = np.array([0.0, 1e6, 5e5, 3.0, 0.0, 40.0])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        fit = fit_lock_departure(u, v, kappa)
        for mean in (1e-6, 0.5, 30.0):
            given = u, v, fit.support, kappa, 0.0, np.full(6, mean), 1.0 * (u + v > mean), captured
            for kept in (0.0, 0.5, 1.0):
                chance, often = excess_is_gdna(*given, kept)
                assert np.all(np.isfinite(chance)) and 0.0 <= often <= 1.0
                if 0.0 < often < 1.0:
                    assert min(chance[2], chance[5]) > 0.999
                    assert mean > 1.0 or max(chance[0], chance[1]) < 1e-3


@pytest.mark.parametrize("kappa", [0.0, 0.3, 1.0])
def test_every_fragment_counts_where_no_place_scatters(kappa):
    """Whatever the split and the rate, those of 0 and 1 included."""
    count = np.array([10.0, 10.0, 10.0, 1.0, 0.0])
    with np.errstate(all="raise"):
        worth = counts_at_worth(np.array([0.0, 5.0, 10.0, 1.0, 0.0]), count, kappa, 0.0)
    np.testing.assert_array_equal(worth, 1.0)
