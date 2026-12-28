"""The population gDNA-density hyperprior (`calibration.landscape`), one property per test.

The fit must survive a library whose truth is a uniform depleted level plus a capture-enriched minority: the minority
stays a mode rather than being smoothed into the bulk, the grid spans exactly what ψ can represent, a zero-count region
decays downward instead of inventing a location at 1/E, an imprecise region is damped rather than dropped, and the
kernel widths come from the local neighbour spacing so they widen as regions thin out.
"""

import math

import numpy as np
import pytest
from scipy.special import gammaln
from scipy.stats import poisson

import rigel.calibration.landscape as LS
from rigel.calibration.landscape import DensityLandscape, fit_landscape, knn_widths
from rigel.config import CONSTANTS
from rigel.native import kernel_sums, neighbour_distances

LN10 = np.log(10.0)


def _a_group_each(count, eff, grid, prior=None, every=False) -> dict:
    """The native sum's arguments, on a log10 rate grid, with every region in a group of its own."""
    count, eff = np.asarray(count, float), np.asarray(eff, float)
    return dict(
        count=count,
        eff=eff,
        log_factorial=gammaln(count + 1.0),
        weight=np.ones(count.size),
        group=np.arange(count.size),
        n_groups=count.size,
        empty=np.unique(eff[count == 0.0]),
        rate=np.exp(np.asarray(grid) * LN10),
        prior=prior,
        every=every,
        floor=1e-12,
        rows=count.size,
    )


def kernels(count, eff, grid, prior=None, every=False) -> np.ndarray:
    """Every region's own kernel, ``(n, K)``: what the landscape sums."""
    return kernel_sums(**_a_group_each(count, eff, grid, prior, every))


def _two_mode(n_dep=340, n_enr=60, eff=500.0, seed=0):
    """A library shaped like the truth: a uniform depleted level plus a capture-enriched minority."""
    rng = np.random.default_rng(seed)
    rho = np.concatenate([np.full(n_dep, 0.05), np.full(n_enr, 25.0)])
    e = np.full(n_dep + n_enr, eff)
    count = rng.poisson(rho * e).astype(float)
    return count, np.maximum(count * 3.0, 10.0), e, np.full(count.size, 0.3)


def _density(ls):
    d = np.exp(ls.logP - ls.logP.max())
    return d / d.sum()


def test_fit_is_deterministic():
    args = _two_mode()
    anchor = np.zeros(args[0].size, bool)
    a = fit_landscape(*args, anchor=anchor)
    b = fit_landscape(*args, anchor=anchor)
    assert np.array_equal(a.logP, b.logP) and np.array_equal(a.log_rho, b.log_rho)


def test_the_row_tiles_and_the_threads_move_no_bit(monkeypatch):
    """The kernels are built and summed a row tile at a time on every thread. The tile's height is a resource setting
    (`simplex_logodds.block_rows`) and the threads are the run's, so neither may change the order of any addition: a
    population spanning several tiles, fitted and refitted (the refit's E-step runs tile by tile), gives the same bits at a
    one-row tile, an odd tile, the shipped tile and one tile for the whole population, and on one thread or many."""
    rng = np.random.default_rng(5)
    n = 1600
    eff = rng.uniform(100.0, 3000.0, n)
    enriched = rng.random(n) < 0.15
    rho = np.where(enriched, 10.0 ** rng.uniform(-0.5, 1.0, n), 10.0 ** rng.uniform(-3.5, -2.5, n))
    count = rng.poisson(rho * eff).astype(float)
    mass = np.maximum(count * rng.uniform(1.5, 4.0, n), 1.0)
    var = rng.uniform(0.01, 0.9, n)
    anchor = (count == 0.0) & (rng.random(n) < 0.2)

    def fit(prev=None, n_threads=1):
        return fit_landscape(count, mass, eff, var, anchor=anchor, prev=prev, n_threads=n_threads)

    shipped = LS.block_rows(CONSTANTS.landscape.grid_points, np.dtype(np.float64).itemsize)
    assert n > 2 * shipped, "the shipped tile must split the population, or the gate tests one tile"
    assert (count < 1.0).sum() > 100, "the refit's E-step must act on location-free kernels"
    first = fit()
    refit = fit(prev=first)
    for rows in (1, 7, 333, shipped, n):
        monkeypatch.setattr(LS, "block_rows", lambda cells, itemsize, rows=rows: rows)
        for threads in (1, 2, 5, 8):
            for got, want in (
                (fit(n_threads=threads), first),
                (fit(prev=first, n_threads=threads), refit),
            ):
                for field in ("log_rho", "logP", "logP_free"):
                    a, b = getattr(got, field), getattr(want, field)
                    assert np.array_equal(a, b), (
                        f"rows {rows}, threads {threads}, {field}: {int((a != b).sum())} cells moved"
                    )


def test_a_kernel_is_the_poisson_chance_of_its_count_at_unit_mass():
    """Against scipy's Poisson, over counts whose kernels are flat below the wall, whole on the grid, narrower than a node
    and off its top, and a part of a fragment by the density itself."""
    grid = np.linspace(-6.0, 3.0, 260)
    count = np.array([0.0, 1.0, 7.0, 300.0, 9e4, 5e6, 0.3])
    eff = np.array([20.0, 1e5, 300.0, 4e3, 200.0, 400.0, 1e4])
    mean = np.exp(grid * LN10)[None, :] * eff[:, None]
    log_chance = poisson.logpmf(count[:, None], mean)
    part = count % 1.0 != 0.0  # scipy gives a part of a fragment no chance
    log_chance[part] = (
        count[part, None] * np.log(mean[part]) - mean[part] - gammaln(count[part, None] + 1.0)
    )
    want = np.exp(log_chance - log_chance.max(1, keepdims=True))
    want /= want.sum(1, keepdims=True)
    got = kernels(count, eff, grid)
    # the chance of millions of fragments is the difference of two numbers a hundred million times its own size
    np.testing.assert_allclose(got, want, rtol=1e-6, atol=1e-300)
    np.testing.assert_allclose(got[:4], want[:4], rtol=1e-11, atol=1e-300)
    assert (got[5] > 0.0).sum() < 3 < (got[0] > 0.0).sum()


def test_an_empty_regions_kernel_is_the_same_built_once_or_every_time():
    """The empty regions of one length share a kernel. Built once for all of them or for each, it is the same bits, with a
    previous fit and without."""
    rng = np.random.default_rng(2)
    eff = rng.choice([30.0, 250.0, 4e4], 200)
    count = np.where(rng.random(200) < 0.7, 0.0, rng.poisson(2.0, 200)).astype(float)
    grid = np.linspace(-5.0, 1.0, 260)
    for prior in (None, np.exp(-np.linspace(0.0, 20.0, 260))):
        args = _a_group_each(count, eff, grid, prior)
        assert args["empty"].size == 3
        assert np.array_equal(kernel_sums(**args), kernel_sums(**{**args, "empty": np.zeros(0)}))


def test_recovers_both_modes():
    """The estimator exists to keep a capture-enriched minority (15 % of regions here); smoothing them into the depleted
    bulk is the failure mode."""
    count, mass, eff, var = _two_mode()
    ls = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    x, d = ls.log_rho / LN10, _density(ls)
    assert d[x < 0].sum() > 0.5, "depleted bulk lost"
    assert d[x > 0.5].sum() > 0.05, "enriched minority competed away"
    assert abs(x[d[x > 0.5].argmax() + int((x <= 0.5).sum())] - np.log10(25.0)) < 0.5


def test_grid_is_the_domain_logprior_is_asked_about():
    """ψ evaluates at ρ_g = f_g·M/E with f_g ≤ 1, so the grid top is max(M/E) and the bottom is the deepest one-count
    resolution wall; nothing outside is representable, so nothing outside is represented."""
    count, mass, eff, var = _two_mode()
    ls = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    x = ls.log_rho / LN10
    assert x[0] == pytest.approx(np.min(-np.log10(eff)))
    assert x[-1] == pytest.approx(np.max(np.log10(mass) - np.log10(eff)))


def test_the_grid_runs_from_the_longest_regions_wall_to_the_densest_region():
    """Over regions of every length, some with no fragment: the bottom is the least ``1/E`` and the top the greatest
    ``M/E``, whichever region holds the most fragments."""
    rng = np.random.default_rng(4)
    eff = np.exp(rng.uniform(np.log(20.0), np.log(1e6), 500))
    mass = rng.poisson(10.0 ** rng.uniform(-6.0, 0.0, 500) * eff).astype(float)
    grid = LS.log_rate_grid(mass, eff)
    held = mass > 0.0
    assert np.argmax(mass) != np.argmax(mass / eff) and not held.all()
    assert grid[0] == pytest.approx(np.min(-np.log10(eff)), rel=1e-15)
    assert grid[-1] == pytest.approx(np.max(np.log10(mass[held]) - np.log10(eff[held])), rel=1e-15)
    assert grid.size == CONSTANTS.landscape.grid_points
    # regions of different lengths may tie for the densest, and rounding sets their logs apart: the top is the greatest
    times = np.arange(1.0, 40.0)
    tops = np.log10(3.0 * times) - np.log10(70.0 * times)
    assert tops[0] < tops.max()
    assert LS.log_rate_grid(3.0 * times, 70.0 * times)[-1] == tops.max()


def test_the_bracket_is_the_widest_any_slot_asks_for():
    """A slot asks for the log odds of the share of gDNA that sets it on the landscape's lowest rate. One with no mass,
    with no opportunity or already below that rate asks for nothing."""
    count, mass, eff, var = _two_mode()
    ls = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    lowest = np.exp(ls.log_rho[0])
    m, e = np.array([3.0, 4_000.0, 50.0, 0.0, 9.0]), np.array([800.0, 200.0, 1e4, 500.0, 0.0])
    share = lowest * e[:3] / m[:3]
    asked = np.log((1.0 - share) / share)
    assert asked[0] < 0.0 < asked[2] < asked[1]
    assert ls.required_logodds_window(m, e) == pytest.approx(asked.max(), rel=1e-12)
    for slot in range(3):
        alone = ls.required_logodds_window(m[slot : slot + 1], e[slot : slot + 1])
        assert alone == pytest.approx(max(asked[slot], 0.0), rel=1e-12)
    assert ls.required_logodds_window(m[3:], e[3:]) == 0.0
    assert ls.required_logodds_window([1.0], [2.0 / lowest]) == 0.0


def test_zero_count_anchor_is_native_and_low():
    """A region with no gDNA says "ρ is anything below the wall": a downward decay, not an invented location at 1/E. It
    is also the depleted anchor, so dropping it would move the whole fit."""
    eff = np.full(200, 500.0)
    ls = fit_landscape(
        np.zeros(200), np.full(200, 1000.0), eff, np.full(200, np.inf), anchor=np.ones(200, bool)
    )
    d = _density(ls)
    assert d.argmax() < len(d) // 4, "zero-count mass must pile at the bottom of the grid"
    assert np.all(np.diff(d[d.argmax() :]) <= 1e-12), (
        "the zero-count kernel must decay monotonically"
    )


def test_reliability_weight_damps_but_never_deletes():
    """Precision belongs in a continuous weight; an admission threshold would be worse than ignoring precision. An
    imprecise region must be damped (a strictly smaller contribution), never deleted, since the one region reporting a
    real enriched mode may be the imprecise one."""
    count, mass, eff, var = _two_mode()
    # move a single region far from every other, so its contribution is separable on the axis
    count, var = count.copy(), var.copy()
    count[0], mass[0] = 5000.0, 6000.0
    at = np.log10(count[0] / eff[0]) * LN10
    anchor = np.zeros(count.size, bool)

    def mass_near(v):
        var[0] = v
        ls = fit_landscape(count, mass, eff, var, anchor=anchor)
        near = np.abs(ls.log_rho - at) < 0.4 * LN10
        return float(_density(ls)[near].sum())

    confident, vague = mass_near(0.01), mass_near(50.0)
    assert vague < confident, "an imprecise region must be damped"
    assert vague > 0.0, "and never deleted — a cutoff is what this design rejects"


def test_anchor_is_trusted_outright():
    """The zero-count structural anchor carries w = 1: its density is 0 for every f_g, so its composition ambiguity is
    irrelevant and must not down-weight it."""
    count, mass, eff, var = _two_mode()
    var = var.copy()
    var[:20] = np.inf  # unidentified composition, but zero mass ⇒ still an exact density statement
    count, mass = count.copy(), mass.copy()
    count[:20], mass[:20] = 0.0, 0.0
    anchored = fit_landscape(count, mass, eff, var, anchor=np.arange(count.size) < 20)
    unanchored = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    low = _density(anchored)[: len(anchored.logP) // 4].sum()
    low_un = _density(unanchored)[: len(unanchored.logP) // 4].sum()
    assert low > low_un, "the anchor must carry full weight into the depleted floor"


def test_knn_width_never_below_the_grid_step():
    """A kernel narrower than one cell is a delta at the wrong height, and the enriched half of the landscape would
    become a comb of them rather than a bump."""
    a = np.linspace(-3.0, 2.0, 500)
    step = 0.02
    assert (knn_widths(a, step) >= step).all()
    assert (knn_widths(np.zeros(50), step) == step).all()  # degenerate: all regions coincident


def test_knn_width_is_the_exact_kth_nearest_neighbour_distance():
    """The exact k-th nearest-neighbour distance, not the far boundary of a 2k window, which would hand the widest
    kernel to the most isolated region and on a zero-gDNA library manufacture a false enriched mode. Checked against
    brute force on samples built as a bulk plus outliers."""
    rng = np.random.default_rng(0)
    for _ in range(20):
        n = int(rng.integers(8, 300))
        a = rng.normal(size=n) * np.where(rng.random(n) < 0.12, 6.0, 1.0)
        k = max(int(round(np.sqrt(n))), 2)
        if n <= k:
            continue
        d = np.abs(a[:, None] - a[None, :])
        d.sort(1)
        assert np.allclose(knn_widths(a, 0.0) / CONSTANTS.landscape.knn_scale, d[:, k])


def test_the_threads_move_no_width():
    rng = np.random.default_rng(1)
    a = np.round(rng.normal(size=5000), 2)  # many regions share a density
    want = knn_widths(a, 1e-6)
    for threads in (2, 3, 8):
        assert np.array_equal(knn_widths(a, 1e-6, threads), want)


def test_knn_width_widens_as_the_sample_thins():
    """Fewer regions mean farther neighbours and wider kernels, with no tuning."""
    full = knn_widths(np.linspace(-3, 2, 1000), 1e-6)
    thin = knn_widths(np.linspace(-3, 2, 100), 1e-6)
    assert np.median(thin) > np.median(full)


def _arm(ls, fg, mass, eff):
    """ψ's fitted gDNA arm on a fraction grid, read through the kernel's own construction
    (`_psi_reference.gdna_arm`): the curve at ``log f_g + log M − log E`` per slot and cell."""
    from _psi_reference import gdna_arm

    fg = np.asarray(fg, np.float64)
    return gdna_arm(ls.log_rho, ls.logP, np.log(fg / (1.0 - fg)), mass, eff)


def test_the_arm_is_one_row_per_slot_and_finite():
    count, mass, eff, var = _two_mode()
    ls = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    lp = _arm(ls, np.linspace(0.01, 0.99, 7), np.full(4, 1000.0), np.full(4, 500.0))
    assert lp.shape == (4, 7) and np.isfinite(lp).all()


def test_the_arm_tracks_the_region_mass():
    """ρ_g = f_g·M/E, so at fixed f_g a heavier region sits higher on the landscape."""
    count, mass, eff, var = _two_mode()
    ls = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    lo = _arm(ls, [0.5], [100.0], [500.0])
    hi = _arm(ls, [0.5], [100000.0], [500.0])
    assert not np.allclose(lo, hi)


def test_the_kernels_arm_is_numpys_interpolation_of_the_curve_to_the_bit():
    """The arm ψ reads per cell (`native/psi_kernel.h`, ``Arm``) is ``np.interp`` of the curve at ``log σ(λ) + log M −
    log E``, with the ends held and the fraction, mass and opportunity clipped at the landscape's guard; numpy is a
    different implementation. An arm that extrapolated past the grid, or skipped a clip, would fail here.

    The held ends are copies and agree to the bit. Inside the grid the value is one multiply-add, ``fp[j] + s·(x −
    xp[j])``, which the kernel rounds twice. numpy's compiler may round it once (fused), as on arm64, so there the two
    agree within one ulp."""
    from scipy.special import expit

    from _psi_reference import gdna_arm

    from rigel.calibration.simplex_logodds import logodds_grid

    count, mass, eff, var = _two_mode()
    ls = fit_landscape(count, mass, eff, var, anchor=np.zeros(count.size, bool))
    lam, _fg = logodds_grid(101, 10.0)
    rng = np.random.default_rng(7)
    m = 40
    # two masses below the guard, one opportunity below it, and one heavy slot on a short opportunity that
    # lands above the curve's top: both held ends and every clip are exercised
    slot_mass = np.concatenate([rng.uniform(0.0, 3000.0, m - 3), [0.0, 1e-15, 1e6]])
    slot_eff = np.concatenate([rng.uniform(1.0, 5000.0, m - 2), [0.0, 1.0]])
    eps = 1e-12
    # the C library's log, the one the kernel calls: numpy's SIMD log may differ from it by an ulp, and the curve's
    # slope (up to about 60 here) carries that ulp of the abscissa into the value
    log = np.vectorize(math.log, otypes=[float])
    frac = np.clip(expit(lam), eps, 1.0 - eps)
    x = (
        log(frac)[None, :]
        + (log(np.maximum(slot_mass, eps)) - log(np.maximum(slot_eff, eps)))[:, None]
    )
    want = np.interp(x.ravel(), ls.log_rho, ls.logP, left=ls.logP[0], right=ls.logP[-1]).reshape(
        x.shape
    )
    got = gdna_arm(ls.log_rho, ls.logP, lam, slot_mass, slot_eff)
    held = (x < ls.log_rho[0]) | (x > ls.log_rho[-1])
    assert np.array_equal(got[held], want[held]), "a held end is not the curve's end value"
    np.testing.assert_array_max_ulp(got, want, maxulp=1)
    assert (x < ls.log_rho[0]).any() and (x > ls.log_rho[-1]).any(), "the ends were not exercised"


def test_declines_gracefully_on_degenerate_input():
    assert (
        fit_landscape(
            np.array([1.0]),
            np.array([1.0]),
            np.array([0.0]),
            np.array([1.0]),
            anchor=np.array([False]),
        )
        is None
    )
    assert (
        fit_landscape(np.zeros(0), np.zeros(0), np.zeros(0), np.zeros(0), anchor=np.zeros(0, bool))
        is None
    )


def test_one_region_makes_a_law_and_none_an_even_one():
    """However few regions there are, they make a law. One region's is its own kernel beside the one object of ignorance
    among the three that it is read at. Where none trains, any density is as likely as another."""
    domain = (np.array([0.0, 40.0, 900.0]), np.array([1000.0, 1000.0, 300.0]))
    given = lambda *x: [np.array(v, float) for v in x]  # noqa: E731
    one = fit_landscape(*given([40], [40], [1000], [0.01]), anchor=np.zeros(1, bool), domain=domain)
    assert one.log_rho[np.argmax(one.logP)] == pytest.approx(np.log(0.04), abs=0.05)
    far = np.exp(one.log_rho) > 0.4
    assert np.exp(one.logP)[far].sum() == pytest.approx(0.25 * far.mean(), rel=1e-6)
    none = fit_landscape(*given([], [], [], []), anchor=np.zeros(0, bool), domain=domain)
    np.testing.assert_allclose(none.logP, -np.log(none.logP.size))


def test_the_native_sums_refuse_what_they_would_read_past():
    args = _a_group_each([0.0, 2.0], [50.0, 80.0], np.linspace(-3.0, 0.0, 5))
    assert kernel_sums(**args).shape == (2, 5)
    for over in (
        dict(eff=np.ones(3)),
        dict(log_factorial=np.zeros(1)),
        dict(weight=np.ones(3)),
        dict(group=np.zeros(1, int)),
        dict(group=np.array([0, 2])),
        dict(group=np.array([-1, 0])),
        dict(n_groups=0),
        dict(prior=np.ones(4)),
        dict(rate=np.zeros(0)),
        dict(rows=0),
        dict(n_threads=-1),
    ):
        with pytest.raises(ValueError):
            kernel_sums(**{**args, **over})
    for k in (0, 3):
        with pytest.raises(ValueError):
            neighbour_distances(np.arange(3.0), np.arange(3.0), k)


def test_the_landscape_keeps_its_own_density_beside_the_padded_one():
    """``logP_free`` is the rendered population before the one pseudo-region of ignorance, and ``logP`` is that
    density plus the uniform pseudo-mass and nothing else: one affine map takes the first to the second exactly. The
    pseudo-region is one among all that the law is read at, and not among the regions that train it, which may be a
    few exons of a large library: so the law may weigh against a density by the logarithm of their number."""
    count, mass, e, var = _two_mode()
    for times in (1, 50):
        ls = fit_landscape(
            count,
            mass,
            e,
            var,
            anchor=np.zeros(count.size, bool),
            domain=(np.tile(mass, times), np.tile(e, times)),
        )
        free, padded = np.exp(ls.logP_free), np.exp(ls.logP)
        assert free.sum() == pytest.approx(1.0, abs=1e-12)
        slope, intercept = np.polyfit(free, padded, 1)
        np.testing.assert_allclose(padded, slope * free + intercept, rtol=0, atol=1e-15)
        read_at = times * count.size
        assert slope == pytest.approx(read_at / (read_at + 1.0), rel=1e-9)
        assert intercept == pytest.approx(1.0 / (free.size * (read_at + 1.0)), rel=1e-6)


def _walls_around_a_tail(seed=0, n_long=20_000, n_dep=200, n_short=600, n_tail=12):
    """A sparse human-like library, refitted through the loop's own E-step: the depleted bulk is 20,000 long anchors
    (walls at 10^-5) with 200 located intron pieces at the depleted level; 600 short anchors (20–60 bp intergenic
    slivers that sequenced nothing) whose resolution walls 1/E sit between 10^-1.8 and 10^-1.3; and twelve located exon
    kernels near 10^-1.3, a tail rather than a population."""
    rng = np.random.default_rng(seed)
    eff = np.concatenate(
        [
            np.full(n_long, 1e5),
            np.full(n_dep, 1e5),
            rng.uniform(20.0, 60.0, n_short),
            np.full(n_tail, 300.0),
        ]
    )
    count = np.concatenate(
        [
            np.zeros(n_long),
            rng.poisson(3e-5 * 1e5, n_dep) + 1.0,
            np.zeros(n_short),
            rng.poisson(0.05 * 300.0, n_tail) + 1.0,
        ]
    )
    mass = np.maximum(count * 2.0, 1.0)
    var = np.where(count > 0, 0.1, np.inf)
    anchor = count <= 0.0
    ls = None
    for _ in range(
        3
    ):  # calib_refit_iters: the E-step moves the walls' mass to the bulk, not their centres
        ls = fit_landscape(count, mass, eff, var, anchor=anchor, prev=ls)
    return ls


def test_walls_around_a_few_exons_lift_nothing_and_the_exons_stay_a_tail():
    """A sparse real library's shape, through the smoothed sweep prior: the short empty slivers put no mass at their
    resolution walls, the depleted bulk dominates, and the twelve exons near 0.05 stay a tail of under a part in a
    thousand.
    """
    ls = _walls_around_a_tail()
    assert ls is not None
    x = ls.log_rho / LN10
    d = np.exp(ls.logP_free)
    assert float(d[x < -3.0].sum()) > 0.99
    assert 0.0 < float(d[x > -2.0].sum()) < 1e-3


def test_regions_that_share_a_length_share_a_kernel_and_the_others_have_their_own():
    """Empty regions, most of them of a few lengths that others have too and the rest each of its own. What they come to
    together is the sum of what each comes to alone, with a last fit to place them by and without."""
    rng = np.random.default_rng(3)
    eff = np.concatenate([np.repeat([400.0, 5000.0], 6), rng.uniform(50.0, 20_000.0, 12)])
    count, grid = np.zeros(eff.size), np.linspace(-5.0, -1.0, 80)
    weight, width = rng.uniform(0.1, 1.0, eff.size), np.full(eff.size, 0.2)
    log_p = -((grid + 4.0) ** 2)
    last = DensityLandscape(log_rho=grid * np.log(10.0), logP=log_p, weight=1.0, logP_free=log_p)
    for before in (None, last):
        together = LS._render(count, eff, grid, before, weight, width)
        alone = sum(
            LS._render(count[[i]], eff[[i]], grid, before, weight[[i]], width[[i]])
            for i in range(eff.size)
        )
        np.testing.assert_allclose(together, alone, rtol=1e-12)


def test_a_region_of_one_fragment_has_a_location():
    """An intergenic region that holds one fragment holds one of gDNA, whole. Its kernel stays where that puts it; one of
    any less is placed where the last fit has the population."""
    grid = np.linspace(-5.0, 0.0, 120)
    count, eff = np.array([1.0, np.nextafter(1.0, 0.0), 0.0]), np.full(3, 300.0)
    before = np.exp(-0.5 * ((grid + 4.5) / 0.2) ** 2) + 1e-6
    free, placed = kernels(count, eff, grid), kernels(count, eff, grid, before)
    np.testing.assert_array_equal(placed[0], free[0])
    low = grid < -4.0
    assert free[0, low].sum() < 0.1 and np.all(placed[1:, low].sum(axis=1) > 0.9)


def test_where_an_exon_meets_what_is_none_either_law_may_be_the_fragments_own():
    """Off the exons a slot is read by the law of everything else and in them by the exons' own. A fragment that crosses
    from one to the other lies in both, so there the chance is the mean of the two. With no law of their own the exons are
    read as the rest, and so is every edge."""
    grid = np.linspace(-9.0, 0.0, 5)
    rest, exons = np.log([0.5, 0.3, 0.1, 0.06, 0.04]), np.log([0.1, 0.1, 0.1, 0.1, 0.6])
    one = DensityLandscape(log_rho=grid, logP=rest, weight=1.0, logP_free=rest)
    two = DensityLandscape(log_rho=grid, logP=rest, weight=1.0, logP_free=rest, exons=exons)
    off, inside, across = two.curves()
    np.testing.assert_array_equal(off, rest)
    np.testing.assert_array_equal(inside, exons)
    np.testing.assert_allclose(np.exp(across), 0.5 * (np.exp(rest) + np.exp(exons)), rtol=1e-12)
    np.testing.assert_allclose(one.curves(), np.stack([rest] * 3), rtol=1e-12)
