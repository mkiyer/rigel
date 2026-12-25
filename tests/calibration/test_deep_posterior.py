"""The read-out of a posterior narrower than the lattice's cells, against integration that knows where the mass is.

The solve starts at the λ lattice and halves the cells the posterior's mass is in, so its answer must not depend on how
a peak's width compares with a cell or on where between two nodes the peak stands. The reference here integrates the same
density on nodes laid geometrically around every point where a peak can stand, down to 10⁻⁹ of λ."""

from __future__ import annotations

import numpy as np
import pytest
from _psi_reference import (
    CENTRAL_95,
    MIDDLE_HALF,
    central_spread,
    cube_rows_of,
    ends,
    psi_solve,
    read_posterior,
)
from _synthetic import make_chain_parts
from scipy.special import expit, gammaln, log_expit, logit

from rigel.calibration.gdna_density import BackgroundLaw
from rigel.calibration.messages.silent import SilentPolicy
from rigel.calibration.region_geometry import init_beliefs
from rigel.calibration.signature import BIT_INTRON_POS
from rigel.calibration.strand_balance import StrandBalance
from rigel.calibration.sweep import solve_chain
from rigel.config import CONSTANTS

KAPPA = 0.99
LAM = np.linspace(-10.0, 10.0, 101)


def _reference(lam):
    return 0.5 * (log_expit(lam) + log_expit(-lam))


def _integrate(log_density, peaks):
    """``(median f_g, (least, most) error of log f_g, (least, most) variance of it)`` of a density over the lattice's
    span, by the trapezoid rule on a mesh geometric around each of ``peaks`` and dense everywhere else. The last two are
    ranges: what each is with both its ends a hundredth of the mass inward and outward, the share a node must move to
    earn its place in the solve's mesh."""
    steps = np.geomspace(1e-9, 20.0, 3000)
    lam = np.concatenate([LAM, *(p + s * steps for p in peaks for s in (-1.0, 1.0)), peaks])
    lam = np.unique(np.clip(np.r_[lam, np.linspace(-10.0, 10.0, 20_001)], -10.0, 10.0))
    log_w = log_density(lam)
    w = np.exp(log_w - log_w.max())
    cells = 0.5 * (w[1:] + w[:-1]) * np.diff(lam)
    cdf = np.r_[0.0, np.cumsum(cells)]

    def quantile(part):
        return np.interp(part * cdf[-1], cdf, lam)

    error, wide = (
        [
            central_spread(*log_expit(quantile(ends(part) + [-by, by])), part)
            for by in (-1.0 / LAM.size, 1.0 / LAM.size)
        ]
        for part in (MIDDLE_HALF, CENTRAL_95)
    )
    return expit(quantile(0.5)), error, np.square(wide)


def _one_strand(plus, minus, extra=None):
    """A + strand slot: its binomial strand term under the reference, plus any further rows."""

    def log_density(lam):
        fg = expit(lam)
        p = 0.5 * fg + KAPPA * (1 - fg)
        out = plus * np.log(p) + minus * np.log1p(-p) + _reference(lam)
        return out if extra is None else out + extra(lam, fg)

    return log_density


def _strand_cap(plus, minus, kappa=KAPPA):
    """The gDNA share at which gDNA and RNA of one strand give the split: no larger share can."""
    return logit(1.0 - abs((plus / (plus + minus) - 0.5) / (kappa - 0.5)))


def _both_strands(plus, minus, kappa=KAPPA):
    """A slot that admits both strands: RNA on both, at every tilt τ = sin θ with θ uniform, or on either alone, the
    three at equal weight. The integral over θ is a trapezoid over twelve standard deviations about its best."""
    n = plus + minus
    share = plus / n
    unit = np.linspace(0.0, 1.0, 801)

    def strand(slope, tau):
        return plus * np.log(0.5 + slope * tau) + minus * np.log(0.5 - slope * tau)

    def log_density(lam):
        out = np.empty(lam.size)
        for at in range(0, lam.size, 2000):
            slope = expit(-lam[at : at + 2000]) * (kappa - 0.5)
            best = np.clip((share - 0.5) / slope, -1.0, 1.0)
            width = 12.0 * np.sqrt(share * (1.0 - share) / n) / np.abs(slope)
            lo, hi = np.arcsin(np.clip([best - width, best + width], -1.0, 1.0))
            theta = lo[:, None] + (hi - lo)[:, None] * unit
            top = strand(slope, best)
            both = np.exp(strand(slope[:, None], np.sin(theta)) - top[:, None])
            both = np.trapezoid(both, axis=1) * (hi - lo) / (unit.size - 1) / np.pi
            one = np.exp(strand(slope, 1.0) - top) + np.exp(strand(slope, -1.0) - top)
            out[at : at + 2000] = top + np.log((both + one) / 3.0)
        return out + _reference(lam)

    return log_density


def _assert_reads(fg, var, error, expected):
    """The read-out against the integral: the median within a fiftieth of the posterior's own error, and the error and
    the variance each within its range."""
    exact_fg, (least, most), (narrow, wide) = expected
    assert fg == pytest.approx(exact_fg, abs=0.02 * exact_fg * least)
    assert least < error < most
    assert narrow < var < wide


@pytest.mark.parametrize("n", [1_000, 9_999, 10_000, 100_000, 9_500_000])
def test_a_peak_is_read_at_any_width_and_phase(n):
    """One strand, from a peak four cells wide to one a hundredth of a cell wide, on a node, halfway between two, and
    at both flanks of a cell."""
    truth = np.r_[0.52, expit(np.arange(-1.2, 1.21, 0.075))]
    plus = n * (0.5 * truth + KAPPA * (1 - truth))
    minus = n - plus
    allow = np.ones_like(plus, dtype=bool)
    kwargs = dict(kappa=KAPPA, n_grid=len(LAM), L=10.0)
    fit = psi_solve(plus, minus, allow, ~allow, **kwargs)
    for i, f in enumerate(truth):
        expected = _integrate(_one_strand(plus[i], minus[i]), [logit(f)])
        _assert_reads(fit.gdna_frac[i], fit.gdna_frac_var[i], fit.gdna_frac_error[i], expected)
    mirror = psi_solve(minus, plus, ~allow, allow, **kwargs)
    np.testing.assert_allclose(fit.gdna_frac, mirror.gdna_frac, atol=1e-10, rtol=0.0)


@pytest.mark.parametrize(
    "plus,minus,kappa,tilt",
    [(int(p), 100_000 - int(p), 0.99, 0.0) for p in range(27_000, 31_001, 400)]
    + [(80_257, 215_916, 0.99, 0.0), (39_342, 85_373, 0.02, 0.0), (40_000, 123_150, 0.95, 0.0)]
    + [(90, 210, 0.99, 0.0), (8_854_894, 1_807_074, 0.99, 0.3)],
)
def test_a_spike_on_a_shoulder_is_found(plus, minus, kappa, tilt):
    """A slot that admits both strands. RNA of both gives a broad shoulder below the strand cap, and RNA of one strand
    alone a spike at the cap, in a deep slot far narrower than a cell. The lattice sees the shoulder and, by where its
    nodes fall, all, some or none of the spike. The answer may not depend on that: at 296,173 fragments, a read of the
    lattice alone is 69,468 fragments off. A row that neighbours send, here a fall of ``tilt`` nats per unit of λ, lifts
    the shoulder until the lattice no longer leads to the spike: without the node laid at the cap, a quarter of that slot's
    fragments are misplaced."""
    n = plus + minus
    shape = _both_strands(plus, minus, kappa)
    kw = dict(kappa=kappa, n_grid=len(LAM), L=10.0, row_logprior=(-tilt * LAM)[None])
    fit = psi_solve([plus], [minus], [True], [True], **kw)
    expected = _integrate(lambda lam: shape(lam) - tilt * lam, [_strand_cap(plus, minus, kappa)])
    assert fit.gdna_frac[0] * n == pytest.approx(expected[0] * n, abs=max(5.0, 1e-5 * n))
    least, most = expected[1]
    assert least < fit.gdna_frac_error[0] < most


def _intron(count, share, size, departure):
    """One + strand intron of an unstranded library holding ``count`` fragments, ``share`` of them expected from the
    background: the shipped read, and the intron's own λ density written out."""
    parts = make_chain_parts(
        [0, BIT_INTRON_POS, 0],
        region_pos=[0, count // 2, 0],
        region_neg=[0, count - count // 2, 0],
    )
    slot, mean = 2, share * count
    exposure = parts.geometry.eff_gdna[slot]
    law = BackgroundLaw(np.log(mean / exposure), size, 1, exposure, departure, mean / exposure, 1.0)
    strand = StrandBalance(0.5, 10_000, False)
    fit = solve_chain(
        parts.chain,
        parts.statics,
        parts.geometry,
        init_beliefs(parts.statics),
        parts.region_arrays,
        strand=strand,
        n_grid=len(LAM),
        logodds_window=10.0,
        gdna_prior=None,
        background=law,
        policy=SilentPolicy(),
    )

    def log_density(lam):
        total = mean / expit(lam)
        kept = (
            gammaln(count + size)
            - gammaln(size)
            - gammaln(count + 1)
            - size * np.log1p(total / size)
            - count * np.log1p(size / total)
        )
        row = np.logaddexp(np.log1p(-departure) + kept, np.log(departure / (count + 1)))
        return row + _reference(lam)

    return fit.f_g[slot], fit.var_gdna[slot], fit.error_gdna[slot], log_density


@pytest.mark.parametrize(
    "count,share,size,departure",
    [
        (5_000, 0.3, 1e3, 0.3),
        (20_691, 0.69, 1e9, 0.5),
        (20_691, 0.69, 300.0, 0.01),
        (12, 0.4, 5.0, 0.3),
    ],
)
def test_an_introns_background_peak_is_read_where_it_stands(count, share, size, departure):
    """An intron's row peaks at the background's share of its count, on the flat floor its departure prior leaves. A
    row interpolated between the lattice's nodes would lose the peak: the law is evaluated at every node read."""
    *read, log_density = _intron(count, share, size, departure)
    _assert_reads(*read, _integrate(log_density, [logit(share)]))


def test_rows_keep_their_own_coordinates_between_the_lattices_nodes():
    """A density prior on log ρ, a composition row on λ and an RNA level row on log ρ_r, each read at every node where
    it is defined: linear in its own coordinate, not in the solve's."""
    n = 100_000
    plus = n * (0.5 * 0.52 + KAPPA * 0.48)
    axis = np.linspace(-4.0, 4.0, 41)
    curve = -8.0 * (axis + 0.8) ** 2
    message = -9.0 * abs(LAM + 0.8)
    profile = -2.0 * (LAM + 1.2) ** 2

    def extra(lam, fg):
        return (
            np.interp(np.log(1.5 * fg), axis, curve)
            + np.interp(lam, LAM, message)
            + np.interp(np.log(4 * (1 - fg)), LAM, profile)
        )

    out = psi_solve(
        [plus],
        [n - plus],
        [True],
        [False],
        kappa=KAPPA,
        n_grid=len(LAM),
        L=10.0,
        gdna_prior=(axis, curve),
        gdna_support=([n], [n / 1.5]),
        row_logprior=message[None, :],
        cube_rows=cube_rows_of({0: (profile, None, n, n / 2, 0.5)}, LAM),
    )
    expected = _integrate(_one_strand(plus, n - plus, extra), [logit(0.52)])
    _assert_reads(out.gdna_frac[0], out.gdna_frac_var[0], out.gdna_frac_error[0], expected)


def test_two_strand_readout_uses_original_rna_rate_axis():
    """A sharp composition row and two delivered RNA profiles enter through different axes: the same rows on a lattice
    twenty times as fine give the same posterior."""

    def solve(lam):
        # Explicitly retain the original piecewise-linear functions on both grids.
        message = np.interp(lam, LAM, -22.0 * np.abs(LAM))
        pos = np.interp(lam, LAM, -3.0 * (LAM - 0.5) ** 2)
        neg = np.interp(lam, LAM, -6.0 * (LAM + 1.0) ** 2)
        return psi_solve(
            [12_000.0],
            [8_000.0],
            [True],
            [True],
            kappa=KAPPA,
            n_grid=len(lam),
            L=10.0,
            row_logprior=message[None, :],
            cube_rows=cube_rows_of({0: (pos, neg, 20_000, 5_000, 1.0)}, lam),
        )

    coarse = solve(LAM)
    dense = solve(np.linspace(-10.0, 10.0, 2001))
    assert coarse.gdna_frac_error[0] > 0.0
    assert coarse.gdna_frac_error[0] == pytest.approx(dense.gdna_frac_error[0], rel=0.01)
    assert coarse.gdna_frac_var[0] == pytest.approx(dense.gdna_frac_var[0], rel=0.02)
    spread = dense.gdna_frac[0] * dense.gdna_frac_error[0]
    for field in ("gdna_frac", "rna_pos_frac", "rna_neg_frac"):
        assert getattr(coarse, field)[0] == pytest.approx(
            getattr(dense, field)[0], abs=0.01 * spread
        )


def test_separated_modes_keep_both_contributions():
    """Two narrow peaks far apart, the higher one of less mass: neither may be cropped away, and the median crosses to
    the one that holds more."""
    message = np.full_like(LAM, -60.0)
    message[10] = 0.0
    message[88:93] = [-60.0, -0.5, -0.5, -0.5, -60.0]
    fit = psi_solve(
        [5000],
        [5000],
        [True],
        [False],
        kappa=0.5,
        n_grid=len(LAM),
        L=10.0,
        row_logprior=message[None, :],
    )
    expected = _integrate(
        lambda lam: np.interp(lam, LAM, message) + _reference(lam), [LAM[10], LAM[90]]
    )
    assert expected[0] > 0.99  # the peak of three nodes, though each is lower
    _assert_reads(fit.gdna_frac[0], fit.gdna_frac_var[0], fit.gdna_frac_error[0], expected)


def test_the_joined_exponentials_are_integrated_in_closed_form():
    """Between two nodes a posterior is the exponential that joins them, a node more than 50 nats below the best read
    at that depth. The read-out of random node values, steep, flat and of either sign, against the same function
    integrated numerically."""
    rng = np.random.default_rng(5)
    lam = np.sort(rng.uniform(-6.0, 6.0, 12))
    log_density = rng.normal(0.0, 1.0, (40, lam.size)) * np.geomspace(1e-7, 20.0, 40)[:, None]
    fg, var, error = read_posterior(log_density, lam)
    fine = np.unique(np.concatenate([np.linspace(a, b, 4001) for a, b in zip(lam, lam[1:])]))
    for i, row in enumerate(log_density):
        w = np.exp(np.interp(fine, lam, np.maximum(row - row.max(), -50.0)))
        cells = 0.5 * (w[1:] + w[:-1]) * np.diff(fine)
        cdf = np.r_[0.0, np.cumsum(cells)]
        assert logit(fg[i]) == pytest.approx(np.interp(0.5 * cdf[-1], cdf, fine), abs=1e-4)
        for got, part in ((error[i], MIDDLE_HALF), (np.sqrt(var[i]), CENTRAL_95)):
            expected = central_spread(*log_expit(np.interp(ends(part) * cdf[-1], cdf, fine)), part)
            assert got == pytest.approx(expected, rel=1e-3, abs=1e-5)


@pytest.mark.parametrize("nats", [3.0, 7.0, 14.0])
def test_an_unlikely_level_does_not_unsettle_a_region_however_far_it_lies(nats):
    """A posterior that holds two parts in a hundred at a level far below the rest, as an exon's of a captured library
    without strands does at the uncaptured one, a thousandfold down. How surely it is known is what the likely level
    says. The variance as a moment grows with the square of the distance, and at 7 nats would leave such an exon out of
    the landscape's training, which then holds no captured level to find it by."""
    lam = np.linspace(-20.0, 20.0, 4001)
    width = 0.3
    peaks = [
        p - 0.5 * ((lam - at) / width) ** 2
        for at, p in ((-3.0, 0.0), (-3.0 - nats, np.log(0.02 / 0.98)))
    ]
    _, var, error = read_posterior(np.logaddexp(*peaks)[None], lam)
    assert np.sqrt(var[0]) == pytest.approx(error[0], rel=0.25)
    assert error[0] == pytest.approx(width, rel=0.1)
    assert var[0] < CONSTANTS.landscape.located_var
