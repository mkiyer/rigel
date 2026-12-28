"""The read-out of a posterior narrower than the lattice's cells, against integration that knows where the mass is.

The solve starts at the λ lattice and halves the cells it would misread, so its answer must not depend on how a peak's
width compares with a cell or on where between two nodes the peak stands. The reference here integrates the same
density on nodes laid geometrically around every point where a peak can stand, down to 10⁻⁹ of λ (`_integrate`), or on
a mesh finer than any feature of the density (`_assert_halves`)."""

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
    row_at,
    row_record,
)
from _synthetic import make_chain_parts
from scipy.special import expit, gammaln, log_expit, logit

from rigel.calibration.gdna_density import BackgroundLaw
from rigel.calibration.landscape import fit_landscape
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
    ranges: what each is with both its ends a hundredth of the mass inward and outward, an even share for one node of the
    lattice."""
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


def _assert_halves(fg, log_density, nodes, even=20_001):
    """Half of a posterior lies below the reported share, to within ``1/K`` of its mass, an even share for one node of the
    lattice: by the trapezoid rule on ``even`` nodes over the lattice's span and the ``nodes`` where the density turns."""
    lam = np.unique(np.r_[np.linspace(-10.0, 10.0, even), np.clip(nodes, -10.0, 10.0), logit(fg)])
    log_w = log_density(lam)
    w = np.exp(log_w - log_w.max())
    cdf = np.r_[0.0, np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(lam))]
    below = np.interp(logit(fg), lam, cdf) / cdf[-1]
    assert abs(below - 0.5) < 1.0 / LAM.size


def _one_strand(plus, minus, extra=None, kappa=KAPPA):
    """A + strand slot: its binomial strand term under the reference, plus any further rows."""

    def log_density(lam):
        fg = expit(lam)
        p = 0.5 * fg + kappa * (1 - fg)
        out = plus * np.log(p) + minus * np.log1p(-p) + _reference(lam)
        return out if extra is None else out + extra(lam, fg)

    return log_density


def _strand_cap(plus, minus, kappa=KAPPA):
    """The gDNA share at which gDNA and RNA of one strand give the split: no larger share can."""
    return logit(1.0 - abs((plus / (plus + minus) - 0.5) / (kappa - 0.5)))


def _both_strands(plus, minus, kappa=KAPPA, levels=None):
    """A slot that admits both strands: RNA on both, at every tilt τ = sin θ with θ uniform, or on either alone, the
    three at equal weight, under any RNA ``levels`` it holds (a record for `row_at`). The integral over θ is a
    trapezoid over twelve standard deviations of the strand term about its best."""
    n = plus + minus
    share = plus / n
    unit = np.linspace(0.0, 1.0, 801)

    def strand(slope, tau):
        return plus * np.log(0.5 + slope * tau) + minus * np.log(0.5 - slope * tau)

    def log_density(lam):
        out = np.empty(lam.size)
        for at in range(0, lam.size, 2000):
            fg = expit(lam[at : at + 2000])
            slope = (1.0 - fg) * (kappa - 0.5)
            if kappa == 0.5:
                best, lo, hi = 0.0, np.full(fg.size, -0.5 * np.pi), np.full(fg.size, 0.5 * np.pi)
            else:
                best = np.clip((share - 0.5) / slope, -1.0, 1.0)
                width = 12.0 * np.sqrt(share * (1.0 - share) / n) / np.abs(slope)
                lo, hi = np.arcsin(np.clip([best - width, best + width], -1.0, 1.0))
            theta = lo[:, None] + (hi - lo)[:, None] * unit
            tau = np.c_[np.sin(theta), np.ones(fg.size), -np.ones(fg.size)]  # and either alone
            top = strand(slope, best)
            given = strand(slope[:, None], tau) - top[:, None]
            if levels is not None:
                given = given + row_at(levels, fg, tau)
            weight = np.exp(given)
            both = np.trapezoid(weight[:, :-2], axis=1) * (hi - lo) / (unit.size - 1) / np.pi
            with np.errstate(divide="ignore"):
                out[at : at + 2000] = top + np.log((both + weight[:, -2] + weight[:, -1]) / 3.0)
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
    + [(90, 210, 0.99, 0.0), (8_854_894, 1_807_074, 0.99, 0.3), (163_600, 17_721, 0.95, 1.0)],
)
def test_a_spike_on_a_shoulder_is_found(plus, minus, kappa, tilt):
    """A slot that admits both strands. RNA of both gives a broad shoulder below the strand cap, and RNA of one strand
    alone a spike at the cap, in a deep slot far narrower than a cell. The lattice sees the shoulder and, by where its
    nodes fall, all, some or none of the spike. The answer may not depend on that: at 296,173 fragments, a read of the
    lattice alone is 69,468 fragments off. A row that neighbours send, here a fall of ``tilt`` nats per unit of λ, lifts
    the shoulder until the density at the lattice's nodes no longer leads to the spike. Without the node laid at the cap,
    the last slot's median is 0.06 of the mass off."""
    shape = _both_strands(plus, minus, kappa)
    kw = dict(kappa=kappa, n_grid=len(LAM), L=10.0, row_logprior=(-tilt * LAM)[None])
    fit = psi_solve([plus], [minus], [True], [True], **kw)
    expected = _integrate(lambda lam: shape(lam) - tilt * lam, [_strand_cap(plus, minus, kappa)])
    _assert_reads(fit.gdna_frac[0], fit.gdna_frac_var[0], fit.gdna_frac_error[0], expected)


def _intron(plus, minus, mean, size, departure, kappa=0.5):
    """One + strand intron holding ``plus`` and ``minus`` fragments, ``mean`` of them expected from the background, in a
    library whose RNA keeps its strand at ``kappa``: the shipped read, and the intron's own λ density written out."""
    count = plus + minus
    parts = make_chain_parts(
        [0, BIT_INTRON_POS, 0], region_pos=[0, plus, 0], region_neg=[0, minus, 0]
    )
    slot = 2
    exposure = parts.geometry.eff_gdna[slot]
    law = BackgroundLaw(np.log(mean / exposure), size, 1, exposure, departure, mean / exposure, 1.0)
    strand = StrandBalance(kappa, 10_000, kappa != 0.5)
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
        return row + strands(lam)

    strands = _one_strand(plus, minus, kappa=kappa)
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
    *read, log_density = _intron(count // 2, count - count // 2, share * count, size, departure)
    _assert_reads(*read, _integrate(log_density, [logit(share)]))


@pytest.mark.parametrize(
    "plus,minus,mean,kappa",
    [(175, 6, 10.3516, 0.990072), (793, 207, 450.04, 0.989306), (1_797, 538, 937.1, 0.99)],
)
def test_a_cell_is_judged_at_its_own_width(plus, minus, mean, kappa):
    """An intron whose strand cap and background peak each stand within three thousandths of a unit of λ of a node of the
    lattice, at the two ends of one cell. The cell has a very narrow neighbour on either side, over which a straight line
    misreads next to nothing. That is no evidence that the cell itself, which holds nearly half of the posterior, is read
    well. The first intron is one of a simulated library."""
    fg, _, _, log_density = _intron(plus, minus, mean, 1e9, 3e-4, kappa=kappa)
    peaks = [logit(mean / (plus + minus)), _strand_cap(plus, minus, kappa)]
    _assert_halves(fg, log_density, peaks)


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


def _laws(rng):
    """Densities that a fitted law can have, each ``(log_rho, logP)``: the landscapes of twenty deep regions at one or
    two levels; modes of any height, one step of the law's own grid wide, over a floor; and a plateau with a gap of two
    steps."""
    for levels in ((5.0,), (0.2,), (0.2, 9.0), (1.0, 1.6)):
        count = rng.poisson(1000.0 * np.resize(levels, 20)).astype(float)
        eff = np.full(21, 1000.0)
        domain = (np.r_[count, 50_000.0], eff)
        law = fit_landscape(count, count, eff[1:], 0 * count, anchor=count == 0, domain=domain)
        yield law.log_rho, law.logP
    for modes in (1, 1, 2, 3, 5, 8):
        log_rho = np.linspace(-7.0, 4.0, 260)
        density = np.full(log_rho.size, 1e-5)
        np.add.at(density, rng.integers(60, 250, modes), rng.lognormal(0.0, 1.5, modes))
        yield log_rho, np.log(density / density.sum())
    density = np.where(abs(log_rho) < 0.7, 1.0, 1e-5)
    density[165:167] = 1e-5
    yield log_rho, np.log(density / density.sum())


@pytest.mark.parametrize("kappa", [0.5, 0.9])
def test_a_law_is_read_at_its_own_knots_wherever_the_nodes_stand(kappa):
    """A law fitted to a few deep regions can have a mode a fifth of a cell wide, which can fall between two nodes of the
    lattice, and so can a gap. The law is known at every knot, so none may be missed. Eleven laws, each read by slots of
    50 to a million fragments at any density it covers."""
    rng, m = np.random.default_rng(3), 20
    for log_rho, logP in _laws(rng):
        shift = rng.uniform(log_rho[60], log_rho[-1], m)  # the log of each slot's whole density
        n = np.floor(np.exp(rng.uniform(np.log(50.0), np.log(1e6), m)))
        truth = expit(rng.uniform(-5.0, 3.0, m))
        plus = np.round(n * (0.5 * truth + kappa * (1.0 - truth)))
        allow = np.ones(m, dtype=bool)
        fit = psi_solve(
            plus,
            n - plus,
            allow,
            ~allow,
            kappa=kappa,
            n_grid=len(LAM),
            L=10.0,
            gdna_prior=(log_rho, logP),
            gdna_support=(n, n / np.exp(shift)),
        )
        for i in range(m):

            def law(lam, fg):
                return np.interp(np.log(fg) + shift[i], log_rho, logP)

            density = _one_strand(plus[i], n[i] - plus[i], law, kappa)
            knots = logit(np.exp(np.minimum(log_rho - shift[i], -1e-9)))
            _assert_halves(fit.gdna_frac[i], density, knots)


def _limit(share, least, fragments):
    """The log likelihood that a limit set by ``fragments``, of ``least`` at least, leaves to each ``share``."""
    less = np.minimum(np.log(share / least), 0.0)
    return fragments * (less - np.expm1(less))


@pytest.mark.parametrize(
    "both,least,fragments,most,level",
    [
        (False, 0.6, 2e4, 5_890, None),
        (True, 0.6, 2e4, 5_890, None),
        (True, 0.66, 2e5, 20_600, 0.43),
    ],
)
def test_a_row_and_the_strands_that_contradict_it_agree_best_between_two_nodes(
    both, least, fragments, most, level
):
    """The strands of a deep slot leave a fifth of it to gDNA. Its composition row is a limit, three fifths or two
    thirds at ``least``, and costs ``most`` nats at most, so that far below the limit it is flat. Most of the posterior
    is where the two agree best, a peak a twentieth of a cell wide that is neither's own. At both ends of the cell it
    stands in, the density is at least 10 nats below that at the strand cap. The third slot holds an RNA ``level`` as
    well, with which both peaks agree. The solve skips more than half of its nodes as negligible, and knows only a
    bound of their density."""
    n, cap = 200_000, 0.2
    plus = round(n * (0.5 * cap + KAPPA * (1.0 - cap)))
    message = np.logaddexp(_limit(expit(LAM), least, fragments), -float(most))
    kw, strands = {}, (_both_strands if both else _one_strand)(plus, n - plus)
    if level is not None:
        given = _limit(np.exp(LAM), 1.0, 5e4), None, n, 1.0, level * n
        kw["cube_rows"] = cube_rows_of({0: given}, LAM)
        strands = _both_strands(plus, n - plus, levels=row_record(given[0], None, LAM, *given[2:]))
    fit = psi_solve(
        [plus],
        [n - plus],
        [True],
        [both],
        kappa=KAPPA,
        n_grid=len(LAM),
        L=10.0,
        row_logprior=message[None],
        **kw,
    )
    nodes = np.linspace(logit(cap) - 0.1, logit(least), 8001)
    _assert_halves(
        fit.gdna_frac[0], lambda lam: strands(lam) + np.interp(lam, LAM, message), nodes, even=2001
    )


def _under_levels(plus, minus, kappa, share, held, wall, message, near):
    """Whether the solve halves the posterior of a slot open to both strands. Each strand in ``held`` has a level,
    ``wall`` nats against any less RNA than ``share`` of the slot's fragments, and ``message`` is the slot's
    composition row. The posterior is narrow around each λ in ``near``."""
    n = plus + minus
    level = np.where(np.arange(LAM.size) < 60, -wall, 0.0)
    pos, neg = (level if strand in held else None for strand in "+-")
    # the reference density that puts the level's edge, node 60 of the lattice, at the share
    given = n, 1.0, share * n / np.exp(LAM[60])
    fit = psi_solve(
        [plus],
        [minus],
        [True],
        [True],
        kappa=kappa,
        n_grid=len(LAM),
        L=10.0,
        row_logprior=message[None],
        cube_rows=cube_rows_of({0: (pos, neg, *given)}, LAM),
    )
    strands = _both_strands(plus, minus, kappa, row_record(pos, neg, LAM, *given))
    nodes = np.ravel(np.add.outer(near, np.linspace(-0.1, 0.1, 801)))
    _assert_halves(
        fit.gdna_frac[0], lambda lam: strands(lam) + np.interp(lam, LAM, message), nodes, even=2001
    )


@pytest.mark.parametrize(
    "held,edge,wall,rise",
    [(held, 2.78, 1000.0, 14.0) for held in ("+", "-", "+-")]
    + [("+", 2.7, 60.0, 12.0), ("-", 2.7, 60.0, 12.0), ("+-", 2.76, 60.0, 12.0)],
)
def test_the_least_rna_that_a_level_leaves_is_read_inside_a_cell(held, edge, wall, rise):
    """An unstranded slot. A level gives the least RNA of one strand, or of each, and the composition row rises toward
    gDNA in the cell in which the level ends the posterior. At both ends of that cell the density is far below that of
    a broad mass at low gDNA, though most of the posterior can lie between them."""
    message = np.select([LAM < 0.0, LAM < edge], [-10.0, -rise], 0.0)
    _under_levels(500, 500, 0.5, expit(-edge) / len(held), held, wall, message, [edge])


@pytest.mark.parametrize("held", ["+", "-"])
def test_a_level_and_the_strands_split_end_the_posterior_inside_a_cell(held):
    """A stranded slot with a level on the strand whose RNA is the lesser part of the observed split. Either the RNA is
    of both strands, no less than the level and the split together allow, which is a peak in the cell from 0.6 to 0.8.
    Or it is of one strand, against the level, at the strand cap. Under this composition row the two hold about as much
    of the posterior, and neither end of the cell shows the first."""
    kappa, n, split, edge = 0.99, 1_000_000, 0.28, 0.76
    sense = round(n * (0.5 + split * (kappa - 0.5)))
    plus = n - sense if held == "+" else sense
    message = -250.0 * np.maximum(1.0 - LAM, 0.0)
    share = 0.5 * (expit(-edge) - split)
    _under_levels(plus, n - plus, kappa, share, held, 54.0, message, [edge, logit(1.0 - split)])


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
