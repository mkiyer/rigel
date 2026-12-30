"""Joint tilt quadrature, endpoint-window stability, and grid validation for ``psi_kernel.h``.

Tests three numerical contracts of ψ's native tilt integration:
1. When a delivered RNA level profile is present, the continuous θ quadrature resolves the joint
   strand + delivered integrand (matching adaptive quadrature across λ and covering shifted modes,
   two-sided peaks, plateaus, bimodal floors, and antisense protocols).
2. When the unconstrained strand peak lies outside [−1, 1] at high depth and a sense fraction of 1
   (κ = 1.0, every fragment on one strand), the inward boundary reach and angular span are computed
   without catastrophic cancellation, keeping every continuous cell finite and accurate.
3. Invalid log-odds lattices (too short, non-finite, non-increasing, duplicate nodes, invalid
   n_tilt or kappa) are rejected with ValueError rather than producing NaN or dividing by zero.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from _psi_reference import (
    blank_rows,
    cube_rows_of,
    jeffreys_arms,
    kernel_args,
    lse,
    psi_cube,
    psi_marginal,
    psi_solve,
    read_posterior,
    strand_loglik_mixture,
)
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit

from rigel._solve_impl.testing import dc_upper_bound, psi_tilt_stats
from rigel._solve_impl.testing import psi_solve as psi_solve_native
from rigel.calibration.simplex_logodds import TILT_NODES


def _mapped_knots(u_grid: np.ndarray, prof: np.ndarray, sign: float, c_k: float) -> list[float]:
    """Exact θ ∈ (−π/2, π/2) where ``prof`` changes slope."""
    slopes = np.diff(prof) / np.diff(u_grid)
    pts: list[float] = []
    log2 = math.log(2.0)
    K = u_grid.size
    for j in range(K):
        if j == 0:
            keep = slopes[0] != 0.0
        elif j == K - 1:
            keep = slopes[K - 2] != 0.0
        else:
            keep = slopes[j] != slopes[j - 1]
        if not keep:
            continue
        z = float(u_grid[j]) - c_k - log2
        if z < 0.0:
            alpha = 2.0 * math.asin(math.exp(0.5 * z))
            th = -0.5 * math.pi + alpha if sign > 0.0 else 0.5 * math.pi - alpha
            if -0.5 * math.pi < th < 0.5 * math.pi:
                pts.append(th)
    return pts


def _strand_window(
    u_pos: float, n: float, fg: float, kappa: float, t_nats: float
) -> tuple[float, float, float]:
    """The strand term's peak in τ on [−1, 1] at one λ, and the two τ where it has fallen ``t_nats`` below the peak
    (the domain's end where it has not): found on the binomial itself, by root bracketing."""
    f_act = 1.0 - fg
    a = f_act * (kappa - 0.5)

    def term(tv: float) -> float:
        return float(
            strand_loglik_mixture(
                u_pos, n, fg, f_act * (1.0 + tv) / 2.0, f_act * (1.0 - tv) / 2.0, kappa
            )
        )

    tau_c = max(-1.0, min(1.0, (u_pos / n - 0.5) / a))
    target = term(tau_c) - t_nats
    lo = (
        -1.0
        if (tau_c <= -1.0 or term(-1.0) >= target)
        else brentq(lambda t: term(t) - target, -1.0, tau_c)
    )
    hi = (
        1.0
        if (tau_c >= 1.0 or term(1.0) >= target)
        else brentq(lambda t: term(t) - target, tau_c, 1.0)
    )
    return tau_c, lo, hi


def _joint_reference(
    u_pos: float,
    u_neg: float,
    kappa: float,
    lam: np.ndarray,
    prof_pos: np.ndarray | None,
    prof_neg: np.ndarray | None,
    total: float,
    opportunity: float,
    rho_ref: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Independent adaptive-quadrature reference for the joint θ-marginal log M(λ) (including the
    two endpoint atoms) and continuous RNA + share E[(1+τ)/2 | λ] at each λ."""
    fg = expit(lam)
    n = u_pos + u_neg
    scale = total / opportunity
    log_sr = math.log(scale) - math.log(rho_ref)
    t_nats = -math.log(np.finfo(np.float64).eps)

    out_logm = np.empty(lam.size, np.float64)
    out_wpos = np.empty(lam.size, np.float64)
    for j in range(lam.size):
        f_act = float(1.0 - fg[j])
        c_k = math.log(0.5 * f_act) + log_sr if f_act > 0.0 else -1e300

        def joint(theta: float, j: int = j, f_act: float = f_act) -> float:
            tv = math.sin(theta)
            val = float(
                strand_loglik_mixture(
                    u_pos,
                    n,
                    fg[j],
                    f_act * (1.0 + tv) / 2.0,
                    f_act * (1.0 - tv) / 2.0,
                    kappa,
                )
            )
            if prof_pos is not None:
                sp = 1.0 + tv
                uv = (
                    math.log(f_act * 0.5 * sp) + log_sr if (sp > 0.0 and f_act > 0.0) else -math.inf
                )
                val += float(np.interp(uv, lam, prof_pos, left=prof_pos[0], right=prof_pos[-1]))
            if prof_neg is not None:
                sn = 1.0 - tv
                uv = (
                    math.log(f_act * 0.5 * sn) + log_sr if (sn > 0.0 and f_act > 0.0) else -math.inf
                )
                val += float(np.interp(uv, lam, prof_neg, left=prof_neg[0], right=prof_neg[-1]))
            return val

        pts = [-0.5 * math.pi, 0.5 * math.pi]
        if n > 0.0 and f_act * (kappa - 0.5) != 0.0:
            pts.extend(math.asin(t) for t in _strand_window(u_pos, n, float(fg[j]), kappa, t_nats))
        if prof_pos is not None:
            pts.extend(_mapped_knots(lam, prof_pos, 1.0, c_k))
        if prof_neg is not None:
            pts.extend(_mapped_knots(lam, prof_neg, -1.0, c_k))
        pts = sorted(set(pts))

        best = -math.inf
        for i in range(len(pts) - 1):
            for s in np.linspace(pts[i], pts[i + 1], 17):
                best = max(best, joint(float(s)))
        tot_z = 0.0
        tot_wp = 0.0
        for i in range(len(pts) - 1):
            lo, hi = pts[i], pts[i + 1]
            if hi <= lo:
                continue
            xs = np.linspace(lo, hi, 17)
            vs = [joint(float(x)) for x in xs]
            if max(vs) < best - 60.0:
                continue
            sub_peak = float(xs[int(np.argmax(vs))])
            val, _ = quad(
                lambda t, b=best: math.exp(joint(t) - b),
                lo,
                hi,
                points=[sub_peak],
                epsabs=0.0,
                epsrel=1e-10,
                limit=200,
            )
            wp, _ = quad(
                lambda t, b=best: 0.5 * (1.0 + math.sin(t)) * math.exp(joint(t) - b),
                lo,
                hi,
                points=[sub_peak],
                epsabs=0.0,
                epsrel=1e-10,
                limit=200,
            )
            tot_z += val
            tot_wp += wp
        log_cont = best + math.log(tot_z / math.pi)
        out_wpos[j] = tot_wp / tot_z
        # The two endpoint atoms: a profile on the strand an atom leaves without RNA prices it at none
        atoms = joint(0.5 * math.pi), joint(-0.5 * math.pi)
        out_logm[j] = float(np.logaddexp.reduce([log_cont, *atoms]))
    return out_logm + jeffreys_arms(lam), out_wpos


# ── 1. Joint mode resolution with delivered RNA level profiles ────────────────────────────────────


def test_delivered_tilt_covers_shifted_joint_mode_and_matches_adaptive_reference():
    """Steep delivered + RNA profile shifts the joint mode from τ = 0 to τ = +0.25 at f_g = 0.5:
    native continuous nodes must cover τ = 0.25 with zero missed mass and match adaptive quadrature
    over the entire λ lattice."""
    grid = np.linspace(-4.0, 4.0, 81)
    profile = -100_000.0 * np.minimum(grid, 0.0) ** 2
    rows = cube_rows_of({0: (profile, None, 100_000.0, 31_250.0, 1.0)}, grid)
    psi, _fp, _fn, nodes = psi_cube(
        [50_000.0],
        [50_000.0],
        [True],
        [True],
        kappa=0.99,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )

    # Node coverage check at λ = 0 (f_g = 0.5): joint mode is at τ = 0.25.
    tau_dense = np.linspace(-1.0, 1.0, 200_001)
    strand = -0.5 * (100_000.0 * 0.245 * tau_dense) ** 2 / 25_000.0
    with np.errstate(divide="ignore"):
        level = np.log(0.8 * (1.0 + tau_dense))
    joint = strand + np.interp(level, grid, profile)
    continuous = nodes[0, grid.size // 2, :-2]
    covered = (tau_dense >= float(continuous.min())) & (tau_dense <= float(continuous.max()))
    assert float(tau_dense[np.argmax(joint)]) == pytest.approx(0.25, abs=1e-4)
    assert float(joint.max() - joint[covered].max()) == 0.0

    # Integrated λ-marginal shape against adaptive quadrature across all 81 λ cells.
    ref, _ = _joint_reference(
        50_000.0, 50_000.0, 0.99, grid, profile, None, 100_000.0, 31_250.0, 1.0
    )
    delta = lse(psi, axis=2)[0] - ref
    shape_err = float(np.max(np.abs(delta - delta.mean())))
    assert shape_err < 1e-4, shape_err

    # End-to-end psi_solve convergence (24 vs 60 tilt nodes) and exact simplex closure.
    out24 = psi_solve(
        [50_000.0],
        [50_000.0],
        [True],
        [True],
        kappa=0.99,
        n_grid=81,
        L=4.0,
        cube_rows=rows,
    )
    out60 = psi_solve(
        [50_000.0],
        [50_000.0],
        [True],
        [True],
        kappa=0.99,
        n_grid=81,
        L=4.0,
        cube_rows=rows,
        n_tilt=60,
    )
    assert abs(float(out24.gdna_frac[0] - out60.gdna_frac[0])) < 1e-6
    assert abs(float(out24.rna_pos_frac[0] - out60.rna_pos_frac[0])) < 1e-6
    assert float(
        out24.gdna_frac[0] + out24.rna_pos_frac[0] + out24.rna_neg_frac[0]
    ) == pytest.approx(1.0, abs=1e-12)


def test_delivered_tilt_mirror_symmetry_between_plus_and_minus_strands():
    """Delivering the same steep profile on the − strand instead of + shifts the mode to τ = −0.25
    and swaps the solved RNA strand fractions identically."""
    grid = np.linspace(-4.0, 4.0, 81)
    profile = -100_000.0 * np.minimum(grid, 0.0) ** 2
    rows_pos = cube_rows_of({0: (profile, None, 100_000.0, 31_250.0, 1.0)}, grid)
    rows_neg = cube_rows_of({0: (None, profile, 100_000.0, 31_250.0, 1.0)}, grid)
    kw = {
        "kappa": 0.99,
        "n_grid": 81,
        "L": 4.0,
    }
    out_p = psi_solve([50_000.0], [50_000.0], [True], [True], cube_rows=rows_pos, **kw)
    out_n = psi_solve([50_000.0], [50_000.0], [True], [True], cube_rows=rows_neg, **kw)
    assert float(out_p.gdna_frac[0]) == pytest.approx(float(out_n.gdna_frac[0]), abs=1e-12)
    assert float(out_p.rna_pos_frac[0]) == pytest.approx(float(out_n.rna_neg_frac[0]), abs=1e-12)
    assert float(out_p.rna_neg_frac[0]) == pytest.approx(float(out_n.rna_pos_frac[0]), abs=1e-12)


@pytest.mark.parametrize(
    "name, u_pos, u_neg, kappa, prof_kind, opp, tol",
    [
        ("both_agree_k05", 50_000.0, 50_000.0, 0.5, "both_cliff", 20_000.0, 5e-4),
        ("both_agree_k99", 90_000.0, 10_000.0, 0.99, "both_cliff", 20_000.0, 5e-4),
        ("both_conflict", 50_000.0, 50_000.0, 0.99, "both_cliff", 31_250.0, 5e-4),
        ("twosided_k05", 50_000.0, 50_000.0, 0.5, "twosided_pos", 31_250.0, 5e-4),
        ("twosided_k99", 50_000.0, 50_000.0, 0.99, "twosided_pos", 31_250.0, 5e-4),
        ("plateau_cliff_k05", 50_000.0, 50_000.0, 0.5, "cliff_pos", 31_250.0, 1e-4),
        ("near_endpoint", 50_000.0, 50_000.0, 0.99, "cliff_pos", 49_900.0, 5e-4),
        ("antisense_k01", 50_000.0, 50_000.0, 0.01, "cliff_pos", 31_250.0, 5e-4),
        ("bimodal_floor", 50_000.0, 50_000.0, 0.99, "bimodal_pos", 31_250.0, 2e-3),
    ],
)
def test_joint_tilt_quadrature_matches_adaptive_reference_across_regimes(
    name, u_pos, u_neg, kappa, prof_kind, opp, tol
):
    """Joint θ-marginal shape matches adaptive quadrature across competing strands, two-sided
    narrow peaks, flat plateaus with steep cliffs, near-endpoint modes, antisense protocols, and
    bimodal floored profiles."""
    grid = np.linspace(-4.0, 4.0, 41)
    cliff = -100_000.0 * np.minimum(grid, 0.0) ** 2
    if prof_kind == "cliff_pos":
        p_pos, p_neg = cliff, None
    elif prof_kind == "both_cliff":
        p_pos, p_neg = cliff, cliff
    elif prof_kind == "twosided_pos":
        p_pos, p_neg = -50_000.0 * grid**2, None
    elif prof_kind == "bimodal_pos":
        p_pos, p_neg = np.maximum(cliff, -750.3125), None
    else:
        raise ValueError(prof_kind)

    total = u_pos + u_neg
    rows = cube_rows_of({0: (p_pos, p_neg, total, opp, 1.0)}, grid)
    psi, fp, fn, _nodes = psi_cube(
        [u_pos],
        [u_neg],
        [True],
        [True],
        kappa=kappa,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    ref_logm, ref_wpos = _joint_reference(u_pos, u_neg, kappa, grid, p_pos, p_neg, total, opp, 1.0)
    delta = lse(psi, axis=2)[0] - ref_logm
    shape_err = float(np.max(np.abs(delta - delta.mean())))
    assert shape_err < tol, (name, shape_err)

    # On the unstranded plateau+cliff case, also verify the continuous RNA tilt moment
    # E[(1+τ)/2 | λ] so a single-node flat panel cannot pass on Z while corrupting w_pos.
    if name == "plateau_cliff_k05":
        cont = psi[0, :, :-2]
        w = np.exp(cont - lse(cont, axis=1, keepdims=True))
        rna = fp[0, :, :-2] + fn[0, :, :-2]
        got_wpos = np.sum(w * fp[0, :, :-2], axis=1) / np.sum(w * rna, axis=1)
        assert float(np.max(np.abs(got_wpos - ref_wpos))) < 1e-6


def test_flat_delivered_profile_matches_bare_marginal():
    """A delivered profile that is constant across u adds no tilt shape and yields the same
    continuous θ-marginal as a bare solve."""
    grid = np.linspace(-6.0, 6.0, 41)
    flat = np.zeros_like(grid)
    rows = cube_rows_of({0: (flat, None, 1000.0, 500.0, 1.0)}, grid)
    for kappa in (0.5, 0.99):
        bare, *_ = psi_cube(
            [700.0],
            [300.0],
            [True],
            [True],
            kappa=kappa,
            lam=grid,
            ambig=True,
        )
        with_flat, *_ = psi_cube(
            [700.0],
            [300.0],
            [True],
            [True],
            kappa=kappa,
            lam=grid,
            cube_rows=rows,
            ambig=True,
        )
        assert np.allclose(
            lse(bare[0, :, :-2], axis=1), lse(with_flat[0, :, :-2], axis=1), atol=1e-12
        )


# ── 2. Endpoint cancellation at |τ̂| ≥ 1 ──────────────────────────────────────────────────────────


@pytest.mark.parametrize(
    ("pos", "neg", "kappa"),
    [
        (1.5, 1.5, 1.0),  # drop close to the clipped probability at each end
        (1.0, 3.0, 0.99),  # no crossing
        (41.0, 3.0, 1.0),  # an asymmetric window with only one crossing
        (190.0, 10.0, 0.95),  # unconstrained mode on or near a vertex
        (1100.5, 789.25, 0.02),  # antisense, fractional evidence
        (4.75e6, 4.75e6, 0.51),
        (6.7e6, 2.8e6, 0.99),
        (0.0, 9.5e6, 1.0),
        (9.5e6, 0.0, 1.0),
    ],
)
def test_strand_window_nodes_match_bracketed_binomial_edges(pos, neg, kappa):
    """Exercise the production θ nodes, including vertices where a small τ error can widen the window."""
    lam = np.array([-24.0, -10.0, -2.0, 0.0, 2.0, 6.0, 10.0])
    _, _, _, tau = psi_cube([pos], [neg], [True], [True], kappa=kappa, lam=lam, ambig=True)
    for j, fg in enumerate(expit(lam)):
        _, lo, hi = _strand_window(pos, pos + neg, fg, kappa, -math.log(np.finfo(float).eps))
        nodes = tau[0, j, :-2]  # exclude the two tilt atoms
        np.testing.assert_allclose(nodes[[0, -1]], [lo, hi], rtol=0.0, atol=1.0e-10)
        assert np.all(np.diff(nodes) > 0.0)


@pytest.mark.parametrize("strand_sign", [1, -1], ids=["upper_plus_one", "lower_minus_one"])
def test_endpoint_window_avoids_cancellation_at_kappa_one(strand_sign):
    """At κ = 1.0 with all N = 500,000 fragments on one strand, |τ̂| > 1 across every λ with f_g > 0, and
    the far vertex's strand probability sits at the edge it is held to. The inward reach must not cancel
    to zero: every continuous ψ cell must be finite and the solve must return a closed simplex point."""
    lam = np.linspace(-10.0, 10.0, 41)
    n = 500_000.0
    if strand_sign > 0:
        u_pos, u_neg = n, 0.0
    else:
        u_pos, u_neg = 0.0, n

    psi, _fp, _fn, tau = psi_cube(
        [u_pos],
        [u_neg],
        [True],
        [True],
        kappa=1.0,
        lam=lam,
        ambig=True,
    )
    cont_psi = psi[0, :, :-2]
    assert np.all(np.isfinite(cont_psi)), "endpoint cancellation produced non-finite continuous ψ"
    assert not np.any(np.isnan(psi))
    assert np.all((tau >= -1.0) & (tau <= 1.0))

    # At λ = -10 (f_g ≈ 4.54e-5), |τ̂| ≈ 1.000045 > 1: the window is a sliver at the vertex. The solve
    # must still close on the simplex with the RNA on the observed strand.
    out = psi_solve(
        [u_pos],
        [u_neg],
        [True],
        [True],
        kappa=1.0,
        n_grid=41,
        L=10.0,
    )
    fg, fp, fn = float(out.gdna_frac[0]), float(out.rna_pos_frac[0]), float(out.rna_neg_frac[0])
    assert all(
        math.isfinite(x)
        for x in (fg, fp, fn, float(out.gdna_frac_var[0]), float(out.gdna_frac_error[0]))
    )
    assert fg + fp + fn == pytest.approx(1.0, abs=1e-12)
    if strand_sign > 0:
        assert fp > 0.99 and fn == pytest.approx(0.0, abs=1e-6)
    else:
        assert fn > 0.99 and fp == pytest.approx(0.0, abs=1e-6)


def test_endpoint_window_matches_adaptive_reference_when_tau_hat_exceeds_one():
    """Verify the continuous boundary integral itself (not masked by the atom) matches adaptive
    quadrature when τ̂ > 1 at high depth and κ = 0.9999."""
    lam = np.linspace(-8.0, 8.0, 33)
    fg = expit(lam)
    n = 500_000.0
    kappa = 0.9999
    psi, _fp, _fn, _tau = psi_cube(
        [n],
        [0.0],
        [True],
        [True],
        kappa=kappa,
        lam=lam,
        ambig=True,
    )
    cont_marginal = lse(psi[0, :, :-2], axis=1)
    assert np.all(np.isfinite(cont_marginal))

    t_nats = -math.log(np.finfo(np.float64).eps)
    ref = np.empty(lam.size, np.float64)
    for j in range(lam.size):
        f_act = float(1.0 - fg[j])
        # the peak sits at τ = 1; the window reaches inward to where the binomial has fallen T nats
        _tau_c, tau_lo, _tau_hi = _strand_window(n, n, float(fg[j]), kappa, t_nats)
        phi = 0.5 * math.pi - math.asin(tau_lo)

        def integrand_log(psi_ang: float, j: int = j, f_act: float = f_act) -> float:
            # psi_ang = pi/2 - theta in [0, pi], so 1 - tau = 2 sin^2(psi_ang / 2)
            s2 = math.sin(0.5 * psi_ang) ** 2
            f_pos = f_act * (1.0 - s2)
            f_neg = f_act * s2
            return float(
                strand_loglik_mixture(
                    n,
                    n,
                    fg[j],
                    f_pos,
                    f_neg,
                    kappa,
                )
            )

        peak = integrand_log(0.0)
        val, _ = quad(
            lambda ang, pk=peak: math.exp(integrand_log(ang) - pk),
            0.0,
            min(math.pi, 2.0 * phi),
            epsabs=0.0,
            epsrel=1e-9,
            limit=400,
        )
        ref[j] = peak + math.log(val / math.pi)
    ref += jeffreys_arms(lam)
    delta_m = cont_marginal - ref
    assert float(np.max(np.abs(delta_m - delta_m.mean()))) < 1e-5


# ── 3. Grid::Grid and delivered grid validation ──────────────────────────────────────────────────


@pytest.mark.parametrize(
    "bad_lam",
    [
        np.array([], np.float64),
        np.array([0.0], np.float64),
        np.array([0.0, 0.0], np.float64),
        np.array([1.0, 0.0], np.float64),
        np.array([-2.0, 0.0, 0.0, 2.0], np.float64),
        np.array([-2.0, 1.0, 0.5, 2.0], np.float64),
        np.array([-1.0, np.nan, 1.0], np.float64),
        np.array([-1.0, 0.0, np.inf], np.float64),
        np.array([-np.inf, 0.0, 1.0], np.float64),
    ],
    ids=[
        "empty",
        "single",
        "duplicate_pair",
        "descending",
        "duplicate_interior",
        "non_monotone",
        "nan",
        "pos_inf",
        "neg_inf",
    ],
)
def test_grid_rejects_invalid_logodds_lattices(bad_lam):
    """Grid::Grid must reject empty, single-point, duplicate, non-increasing, or non-finite λ grids
    through both psi_cube and psi_solve."""
    with pytest.raises(ValueError):
        psi_cube(
            [10.0],
            [10.0],
            [True],
            [True],
            kappa=0.9,
            lam=bad_lam,
            ambig=True,
        )
    with pytest.raises(ValueError):
        psi_solve_native(
            u_pos=np.array([10.0]),
            u_neg=np.array([10.0]),
            allow_pos=np.array([True]),
            allow_neg=np.array([True]),
            kappa=0.9,
            lam=bad_lam,
            gdna=None,
            row_logprior=None,
            **kernel_args(blank_rows(0, np.linspace(-1.0, 1.0, max(2, bad_lam.size)))),
            n_tilt=TILT_NODES,
            out=np.zeros((1, 4)),
        )


@pytest.mark.parametrize("bad_kappa", [float("nan"), float("inf"), float("-inf")])
def test_grid_rejects_nonfinite_kappa(bad_kappa):
    lam = np.linspace(-4.0, 4.0, 11)
    with pytest.raises(ValueError):
        psi_cube(
            [10.0],
            [10.0],
            [True],
            [True],
            kappa=bad_kappa,
            lam=lam,
            ambig=True,
        )


@pytest.mark.parametrize("bad_ntilt", [0, 1, -3])
def test_grid_rejects_invalid_n_tilt(bad_ntilt):
    lam = np.linspace(-4.0, 4.0, 11)
    with pytest.raises(ValueError):
        psi_cube(
            [10.0],
            [10.0],
            [True],
            [True],
            kappa=0.9,
            lam=lam,
            ambig=True,
            n_tilt=bad_ntilt,
        )


# ── 4. Adversarial edge cases: cubic extrema, valleys, ultra-steep cliffs, -inf, overflow ────────


def test_two_strand_negative_slopes_resolve_an_interior_maximum():
    """With bp = -10, bm = -2000 and 20,000 fragments on each strand at κ = 1 (tau_hat = 0, a peak of
    width 0.01) on [0.085, 0.85], J'(τ) = 0 has two roots (an interior local max +118 nats above both
    segment ends and a local min) even though dJ > 0 at both endpoints. Verify native quadrature
    resolves it."""
    # Place the lower knot of prof_neg at u = log(0.15) ≈ -1.897 (τ = 0.85) and drop sharply below
    # it so the interior maximum near τ ≈ 0.267 is the global maximum.
    u_edge = math.log(0.15)
    grid = np.array([-4.0, u_edge, 0.0, 2.0, 4.0], np.float64)
    prof_pos = -10.0 * grid
    prof_neg = np.array([-10_000.0, -2000.0 * u_edge, 0.0, -4000.0, -8000.0], np.float64)
    # At λ = 0 (fg = 0.5): n = 40000, kappa = 1.0, a = 0.25, tau_hat = 0.0, and the strand term is
    # 20000·log(¼ − τ²/16), of curvature −10000 at its peak; c_k = log(0.5 * 0.5 * 4) = 0.0.
    rows = cube_rows_of({0: (prof_pos, prof_neg, 40_000.0, 10_000.0, 1.0)}, grid)
    psi, _fp, _fn, nodes = psi_cube(
        [20_000.0],
        [20_000.0],
        [True],
        [True],
        kappa=1.0,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    k_mid = 2
    assert np.all(np.isfinite(psi[0, k_mid, :-2]))

    # Exact adaptive reference at λ = 0 over [-π/2, π/2] with the stationary points & grid knots supplied.
    # On τ in (0, 0.85) the joint is 20000·log(¼ − τ²/16) − 10·log(1 + τ) − 2000·log(1 − τ).
    def slope(tv: float) -> float:
        return -40_000.0 * tv / (4.0 - tv * tv) - 10.0 / (1.0 + tv) + 2000.0 / (1.0 - tv)

    assert slope(0.1) > 0.0 > slope(0.5) and slope(0.84) > 0.0
    roots = [brentq(slope, 0.1, 0.5, xtol=1e-14), brentq(slope, 0.5, 0.84, xtol=1e-14)]

    def joint(th: float) -> float:
        tv = math.sin(th)
        st = float(
            strand_loglik_mixture(
                20_000.0,
                40_000.0,
                0.5,
                0.25 * (1.0 + tv),
                0.25 * (1.0 - tv),
                1.0,
            )
        )
        up = math.log(1.0 + tv) if tv > -1.0 else -math.inf
        un = math.log(1.0 - tv) if tv < 1.0 else -math.inf
        return (
            st
            + float(np.interp(up, grid, prof_pos, left=prof_pos[0], right=prof_pos[-1]))
            + float(np.interp(un, grid, prof_neg, left=prof_neg[0], right=prof_neg[-1]))
        )

    # Check the interior local max near τ ≈ 0.267 is actually covered and dominant on [0.085, 0.85].
    t_max = min(roots)
    assert t_max == pytest.approx(0.2673, abs=1e-4)
    assert joint(math.asin(t_max)) > max(joint(math.asin(0.085)), joint(math.asin(0.85))) + 100.0
    cont_nodes = nodes[0, k_mid, :-2]
    assert float(cont_nodes.min()) <= t_max <= float(cont_nodes.max())

    # Compare full continuous integral against dense piecewise adaptive quad.
    knots = sorted(
        {
            -0.5 * math.pi,
            0.5 * math.pi,
            *[math.asin(r) for r in roots],
            *_mapped_knots(grid, prof_pos, 1.0, 0.0),
            *_mapped_knots(grid, prof_neg, -1.0, 0.0),
        }
    )
    peak = max(joint(x) for x in knots)
    tot = 0.0
    for i in range(len(knots) - 1):
        val, _ = quad(
            lambda t, pk=peak: math.exp(joint(t) - pk),
            knots[i],
            knots[i + 1],
            epsabs=0.0,
            epsrel=1e-10,
            limit=200,
        )
        tot += val
    ref_cont = peak + math.log(tot / math.pi)
    psi60, *_ = psi_cube(
        [20_000.0],
        [20_000.0],
        [True],
        [True],
        kappa=1.0,
        lam=grid,
        cube_rows=rows,
        ambig=True,
        n_tilt=60,
    )
    got_cont = float(lse(psi[0, k_mid, :-2], axis=0)) - float(jeffreys_arms(grid)[k_mid])
    assert abs(got_cont - ref_cont) < 1e-4, (got_cont, ref_cont)
    # And 24 vs 60 tilt nodes agree tightly across the whole grid.
    d24_60 = lse(psi[0, :, :-2], axis=1) - lse(psi60[0, :, :-2], axis=1)
    assert float(np.max(np.abs(d24_60 - d24_60.mean()))) < 1e-4


def test_single_strand_negative_slope_valley_trims_cleanly():
    """Single-strand negative slope (bp < 0) creates both a local maximum and a deep interior
    valley (minimum) separating two active regions; both roots must be located so the valley is
    trimmed and the integral matches adaptive quadrature."""
    grid = np.array([-4.0, -2.0, 0.0, 2.0, 4.0], np.float64)
    # Steep negative slope on [-4, 4] creates a local max near tau ≈ 0.44 and a valley near -0.94,
    # with a second peak where the profile clamps at u = -4 (tau ≈ -0.982).
    prof_pos = -200.0 * grid
    # At λ = 0 (fg = 0.5): n = 10000, kappa = 1.0, ref = (0.5, 0.25, 0.25) -> sig_tau = 0.02,
    # u_pos = 6250 -> d = 0.125, a = 0.25 -> tau_hat = 0.5, c_k = 0.0.
    rows = cube_rows_of({0: (prof_pos, None, 10_000.0, 2_500.0, 1.0)}, grid)
    psi, _fp, _fn, nodes = psi_cube(
        [6_250.0],
        [3_750.0],
        [True],
        [True],
        kappa=1.0,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    k_mid = 2
    assert np.all(np.isfinite(psi[0, k_mid, :-2]))

    def joint(th: float) -> float:
        tv = math.sin(th)
        st = float(
            strand_loglik_mixture(
                6_250.0,
                10_000.0,
                0.5,
                0.25 * (1.0 + tv),
                0.25 * (1.0 - tv),
                1.0,
            )
        )
        up = math.log(1.0 + tv) if tv > -1.0 else -math.inf
        return st + float(np.interp(up, grid, prof_pos, left=prof_pos[0], right=prof_pos[-1]))

    # Exact quadratic roots in s = 1 + tau: s^2 - 1.5 s + 200 * 0.0004 = 0 -> s^2 - 1.5 s + 0.08 = 0
    disc = 1.5 * 1.5 - 4.0 * 0.08
    s_hi = 0.5 * (1.5 + math.sqrt(disc))
    s_lo = 0.08 / s_hi
    knots = sorted(
        {
            -0.5 * math.pi,
            0.5 * math.pi,
            math.asin(s_hi - 1.0),
            math.asin(s_lo - 1.0),
            *_mapped_knots(grid, prof_pos, 1.0, 0.0),
        }
    )
    peak = max(joint(x) for x in knots)
    tot = 0.0
    for i in range(len(knots) - 1):
        val, _ = quad(
            lambda t, pk=peak: math.exp(joint(t) - pk),
            knots[i],
            knots[i + 1],
            epsabs=0.0,
            epsrel=1e-10,
            limit=200,
        )
        tot += val
    ref_cont = peak + math.log(tot / math.pi)
    got_cont = float(lse(psi[0, k_mid, :-2], axis=0)) - float(jeffreys_arms(grid)[k_mid])
    assert abs(got_cont - ref_cont) < 1e-4, (got_cont, ref_cont)


@pytest.mark.parametrize("slope", [1e8, 1e9])
def test_unstranded_ultra_steep_cliff_resolves_peak_mass(slope):
    """At κ = 0.5 with a delivered cliff of slope 1e8–1e9 (active decay width ~1e-8 rad inside a
    1.5-rad segment), adaptive relative trimming must locate the cliff edge accurately instead of
    stopping after a fixed small iteration count."""
    grid = np.linspace(-4.0, 4.0, 9)
    # Cliff at u = 0: flat 0 for u >= 0, drops at `slope` per nat below u = 0.
    prof = -slope * np.maximum(0.0, -grid)
    # At λ = 0 (fg = 0.5): scale = 3.2 -> u = log(0.8 * (1 + tau)), cliff at tau = 0.25.
    rows = cube_rows_of({0: (prof, None, 1000.0, 312.5, 1.0)}, grid)
    psi, fp, fn, _nodes = psi_cube(
        [500.0],
        [500.0],
        [True],
        [True],
        kappa=0.5,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    # Also test a narrow two-sided ultra-steep tent peaking at u = 0 (no flat plateau masking the cliff!).
    prof_tent = -slope * np.abs(grid)
    rows_tent = cube_rows_of({0: (prof_tent, None, 1000.0, 312.5, 1.0)}, grid)
    psi_t, _fpt, _fnt, nodes_t = psi_cube(
        [500.0],
        [500.0],
        [True],
        [True],
        kappa=0.5,
        lam=grid,
        cube_rows=rows_tent,
        ambig=True,
    )
    k_mid = grid.size // 2
    assert np.all(np.isfinite(psi[0, k_mid, :-2]))
    assert np.all(np.isfinite(psi_t[0, k_mid, :-2]))

    # Exact integral of exp(-slope * |log(0.8 * (1 + sin theta))|) / pi around theta* = asin(0.25).
    th_star = math.asin(0.25)
    du_dth = math.cos(th_star) / 1.25
    scale = slope * du_dth

    def tent_exp(x: float) -> float:
        # Integrate in units of the peak width. At theta* + d the log argument
        # differs from 1 by (cos(d) − 1 + sqrt(15) sin(d)) / 5. Retain that tiny
        # difference before multiplying by slopes as large as 1e9.
        d = x / scale
        offset = (math.sqrt(15) * math.sin(d) - 2 * math.sin(d / 2) ** 2) / 5
        return math.exp(-slope * abs(math.log1p(offset))) / scale

    val_l, _ = quad(tent_exp, -50.0, 0.0, epsabs=0.0, epsrel=1e-9, limit=200)
    val_r, _ = quad(tent_exp, 0.0, 50.0, epsabs=0.0, epsrel=1e-9, limit=200)
    st_const = float(
        strand_loglik_mixture(
            500.0,
            1000.0,
            0.5,
            0.25,
            0.25,
            0.5,
        )
    )
    ref_tent = st_const + math.log((val_l + val_r) / math.pi)
    got_tent = float(lse(psi_t[0, k_mid, :-2], axis=0)) - float(jeffreys_arms(grid)[k_mid])
    assert abs(got_tent - ref_tent) < 1e-4, (slope, got_tent, ref_tent)

    # Also verify the plateau+cliff continuous RNA share w_pos at λ = 0.
    cont = psi[0, k_mid, :-2]
    w = np.exp(cont - lse(cont, axis=0))
    got_wpos = float(
        np.sum(w * fp[0, k_mid, :-2]) / np.sum(w * (fp[0, k_mid, :-2] + fn[0, k_mid, :-2]))
    )
    # Flat 1 on [th_star, pi/2]: E[(1 + sin theta)/2] = 0.5 + cos(th_star) / (2 * (pi/2 - th_star))
    ref_wpos = 0.5 + math.cos(th_star) / (2.0 * (0.5 * math.pi - th_star))
    assert abs(got_wpos - ref_wpos) < 1e-6


def test_partially_neginf_delivered_profile_produces_no_nan_and_matches_finite_support():
    """A delivered profile containing -inf entries (e.g. [-inf, -inf, -10, 0, 0]) must never form
    NaN in slopes, panels, or add_delivered_row, and must integrate accurately over its finite
    support."""
    grid = np.array([-2.0, -1.0, 0.0, 1.0, 2.0], np.float64)
    prof = np.array([-np.inf, -np.inf, -10.0, 0.0, 0.0], np.float64)
    rows = cube_rows_of({0: (prof, None, 1000.0, 312.5, 1.0)}, grid)
    psi, fp, fn, nodes = psi_cube(
        [500.0],
        [500.0],
        [True],
        [True],
        kappa=0.5,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    assert not np.any(np.isnan(psi))
    assert not np.any(np.isnan(fp)) and not np.any(np.isnan(fn)) and not np.any(np.isnan(nodes))
    # At λ = 0 (fg = 0.5): u = log(0.8 * (1 + tau)) >= 0 iff tau >= 0.25 (finite support [asin(0.25), pi/2]).
    k_mid = 2
    assert np.all(np.isfinite(psi[0, k_mid, :-2]))
    assert np.all(nodes[0, k_mid, :-2] >= 0.25 - 1e-12)
    # Exact integral over [asin(0.25), pi/2]: prof(u) = min(0, -10 + 10 * u) for u >= 0.
    th_lo = math.asin(0.25)

    def integrand(th: float) -> float:
        uv = math.log(0.8 * (1.0 + math.sin(th)))
        pv = 0.0 if uv >= 1.0 else (-10.0 + 10.0 * uv)
        return math.exp(pv)

    val, _ = quad(integrand, th_lo, 0.5 * math.pi, epsabs=0.0, epsrel=1e-10, limit=200)
    st_const = float(
        strand_loglik_mixture(
            500.0,
            1000.0,
            0.5,
            0.25,
            0.25,
            0.5,
        )
    )
    ref_cont = st_const + math.log(val / math.pi)
    got_cont = float(lse(psi[0, k_mid, :-2], axis=0)) - float(jeffreys_arms(grid)[k_mid])
    assert abs(got_cont - ref_cont) < 1e-5, (got_cont, ref_cont)

    out = psi_solve(
        [500.0],
        [500.0],
        [True],
        [True],
        kappa=0.5,
        n_grid=5,
        L=2.0,
        cube_rows=rows,
    )
    fg_o, fp_o, fn_o = (
        float(out.gdna_frac[0]),
        float(out.rna_pos_frac[0]),
        float(out.rna_neg_frac[0]),
    )
    assert all(
        math.isfinite(x)
        for x in (fg_o, fp_o, fn_o, float(out.gdna_frac_var[0]), float(out.gdna_frac_error[0]))
    )
    assert fg_o + fp_o + fn_o == pytest.approx(1.0, abs=1e-12)


def test_kappa_near_half_overflowing_delta_remains_finite_and_matches_unstranded():
    """At κ = 0.5 + 1e-200, σ_τ² overflows to +inf; both bare and delivered paths must fall back
    to the unstranded full domain without producing NaN or -inf."""
    grid = np.linspace(-4.0, 4.0, 21)
    prof = -50.0 * np.minimum(grid, 0.0) ** 2
    rows = cube_rows_of({0: (prof, None, 1000.0, 500.0, 1.0)}, grid)
    kappa_tiny = 0.5 + 1e-200

    for cube_rows in (None, rows):
        psi_half, *_ = psi_cube(
            [700.0],
            [300.0],
            [True],
            [True],
            kappa=0.5,
            lam=grid,
            cube_rows=cube_rows,
            ambig=True,
        )
        psi_near, _fp, _fn, nodes_near = psi_cube(
            [700.0],
            [300.0],
            [True],
            [True],
            kappa=kappa_tiny,
            lam=grid,
            cube_rows=cube_rows,
            ambig=True,
        )
        assert np.all(np.isfinite(psi_near[0, :, :-2]))
        assert not np.any(np.isnan(psi_near))
        assert np.all((nodes_near >= -1.0) & (nodes_near <= 1.0))
        assert np.allclose(
            lse(psi_near[0, :, :-2], axis=1),
            lse(psi_half[0, :, :-2], axis=1),
            atol=1e-12,
        )


@pytest.mark.parametrize("strand_sign", [1, -1])
@pytest.mark.parametrize(
    "starts", [[32], list(range(1, 42, 3))], ids=["one-band", "fourteen-bands"]
)
def test_finite_tilt_support_has_its_exact_mass_and_mean(strand_sign, starts):
    grid = np.linspace(-4.0, 4.0, 81)
    prof = np.full(grid.size, -np.inf)
    width = moment = 0.0
    for i in starts:
        prof[i : i + 2] = 0.0
        # At lambda zero the delivered log level is log(.8 * (1 +/- sin(theta))).
        left, right = np.arcsin(np.exp(grid[i : i + 2]) / 0.8 - 1.0)
        width += right - left
        moment += np.cos(left) - np.cos(right)
    pos, neg = (prof, None) if strand_sign == 1 else (None, prof)
    rows = cube_rows_of({0: (pos, neg, 32.0, 10.0, 1.0)}, grid)
    psi, _, _, tau = psi_cube(
        [50],
        [50],
        [True],
        [True],
        kappa=0.5,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    mid = grid.size // 2
    logs = psi[0, mid, :-2]
    total = float(lse(logs, axis=0))
    constants = jeffreys_arms(grid)[mid] + 100.0 * math.log(
        0.5
    )  # at κ = ½ each of the 100 fragments has p = ½
    assert total - constants == pytest.approx(math.log(width / math.pi), abs=1e-10)
    assert np.dot(np.exp(logs - total), tau[0, mid, :-2]) == pytest.approx(
        strand_sign * moment / width, abs=1e-10
    )


def test_delivered_profile_is_invariant_to_rate_units():
    grid = np.linspace(-4.0, 4.0, 41)
    profile = -16.0 * np.minimum(grid, 0.0) ** 2

    def marginal(opportunity, rho_ref):
        rows = cube_rows_of({0: (profile, None, 1000.0, opportunity, rho_ref)}, grid)
        psi, *_ = psi_cube(
            [30],
            [20],
            [True],
            [True],
            kappa=0.9,
            lam=grid,
            cube_rows=rows,
            ambig=True,
        )
        result = lse(psi[0], axis=1)
        return result - result.max()

    np.testing.assert_allclose(marginal(3.125e-306, 1e308), marginal(312.5, 1.0), atol=2e-10)


# ── 5. Exact-knot DC-bounded G3-K7: multi-knot accuracy, kinks, convergence, empty posterior, parity ──


@pytest.mark.parametrize(
    "name,u_pos,u_neg,kappa,prof_kind,opp,tol",
    [
        # Every active knot is split and refined under GK_RTOL = 1e-5; all five multi-knot profiles
        # must match adaptive scipy.quad to < 1e-9 on both marginal shape and tilt moment.
        ("gaussian_k99", 180.0, 220.0, 0.99, "gaussian_both", 1200.0, 1e-9),
        ("gaussian_k05", 180.0, 220.0, 0.50, "gaussian_both", 1200.0, 1e-9),
        ("bimodal_k05", 50.0, 50.0, 0.50, "bimodal_conflict", 120.0, 1e-9),
        ("poisson_lower_side", 300.0, 180.0, 0.90, "poisson_lower", 800.0, 1e-9),
        ("poisson_two_sided", 250.0, 250.0, 0.50, "poisson_both", 600.0, 1e-9),
    ],
)
def test_smooth_multi_knot_profiles_match_adaptive_reference(
    name: str,
    u_pos: float,
    u_neg: float,
    kappa: float,
    prof_kind: str,
    opp: float,
    tol: float,
):
    """Multi-knot smooth, bimodal, and Poisson/lower-side profiles (K=101) under exact-knot
    DC-bounded G3-K7 must match adaptive quadrature to < 1e-9 on both marginal shape and tilt
    moment."""
    grid = np.linspace(-10.0, 10.0, 101)
    if prof_kind == "gaussian_both":
        p_pos = -0.5 * ((grid - 1.2) ** 2) / 0.8
        p_neg = -0.5 * ((grid + 0.7) ** 2) / 1.4
    elif prof_kind == "bimodal_conflict":
        # Two smooth peaks shifted well below c_k create a genuine bimodal integrand at κ = 0.5.
        p_pos = -0.5 * ((grid + 2.0) ** 2) / 0.4
        p_neg = -0.5 * ((grid + 2.0) ** 2) / 0.4
    elif prof_kind == "poisson_lower":
        # Lower-side Poisson: flat plateau left of peak, smooth shoulder + exponential right cliff.
        raw = 80.0 * grid - 80.0 * np.exp(grid)
        raw -= raw.max()
        peak_i = int(np.argmax(raw))
        p_pos = raw.copy()
        p_pos[:peak_i] = 0.0
        p_neg = None
    elif prof_kind == "poisson_both":
        p_pos = 35.0 * grid - 35.0 * np.exp(grid - 0.5)
        p_pos -= p_pos.max()
        p_neg = 20.0 * grid - 20.0 * np.exp(grid + 0.5)
        p_neg -= p_neg.max()
    else:
        raise AssertionError(prof_kind)

    total = u_pos + u_neg
    rho_ref = 0.05
    rows = cube_rows_of({0: (p_pos, p_neg, total, opp, rho_ref)}, grid)
    psi, _, _, tau = psi_cube(
        [u_pos],
        [u_neg],
        [True],
        [True],
        kappa=kappa,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    got = lse(psi[0], axis=1)
    ref, ref_w = _joint_reference(u_pos, u_neg, kappa, grid, p_pos, p_neg, total, opp, rho_ref)
    g_n = got - got.max()
    r_n = ref - ref.max()
    live = r_n > -30.0
    shape_err = float(np.max(np.abs(g_n[live] - r_n[live])))
    assert shape_err < tol, (name, shape_err)

    # Check continuous tilt moment w_pos at the MAP λ row.
    k_peak = int(np.argmax(ref))
    c_logs = psi[0, k_peak, :TILT_NODES]
    c_w = np.exp(c_logs - float(lse(c_logs, axis=0)))
    got_w = float(np.sum(c_w * 0.5 * (1.0 + tau[0, k_peak, :TILT_NODES])))
    assert abs(got_w - float(ref_w[k_peak])) < 1e-9, (name, got_w, float(ref_w[k_peak]))


def test_non_uniform_large_grid_delivered_profile_matches_adaptive_reference():
    """A non-uniform K=101 lattice exercises the binary-search branch of the exact-knot merge."""
    t = np.linspace(-1.0, 1.0, 101)
    grid = 8.0 * (0.65 * t + 0.35 * (t**3))
    p_pos = -0.5 * ((grid - 0.5) ** 2) / 0.6
    p_neg = -0.5 * ((grid + 1.0) ** 2) / 1.1
    u_pos, u_neg, opp, rho_ref = 140.0, 110.0, 600.0, 0.05
    rows = cube_rows_of({0: (p_pos, p_neg, u_pos + u_neg, opp, rho_ref)}, grid)
    psi, _, _, _ = psi_cube(
        [u_pos],
        [u_neg],
        [True],
        [True],
        kappa=0.95,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    got = lse(psi[0], axis=1)
    ref, _ = _joint_reference(u_pos, u_neg, 0.95, grid, p_pos, p_neg, u_pos + u_neg, opp, rho_ref)
    g_n = got - got.max()
    r_n = ref - ref.max()
    live = r_n > -30.0
    assert float(np.max(np.abs(g_n[live] - r_n[live]))) < 1e-9


def _assert_marginals_match(got, cube):
    """The solve's marginal at each λ node, ``(log_mass, f_pos, f_neg)``, against the cube's cells, ``(psi, f_pos,
    f_neg)``. A node the solve skips holds no share, and a bound of its log mass more than 50 nats below the best."""
    log_mass, f_pos, f_neg = got
    psi, cell_pos, cell_neg = cube
    expected = lse(psi, axis=1)
    kept = f_pos + f_neg > 0.0
    assert kept.any() and np.all(expected[~kept] <= log_mass[~kept] + 1e-9)
    assert np.all(log_mass[~kept] < expected.max() - 50.0)
    np.testing.assert_allclose(log_mass[kept], expected[kept], rtol=0, atol=1e-9)
    w = np.exp(psi - lse(psi, axis=1, keepdims=True))[kept]
    np.testing.assert_allclose(f_pos[kept], (w * cell_pos[kept]).sum(axis=1), rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(f_neg[kept], (w * cell_neg[kept]).sum(axis=1), rtol=1e-9, atol=1e-12)


def test_sub_quarter_nat_kinks_are_split_and_exact():
    """Profiles with > 16 active knots and subtle sub-0.25-nat slope kinks must still split at
    every knot: neither psi_cube nor psi_solve may integrate across a kink."""
    grid = np.linspace(-6.0, 6.0, 101)
    # Build a concave profile with 25 interior kinks of 0.05..0.20 nats per grid step in the peak region.
    slopes = np.empty(grid.size - 1, dtype=np.float64)
    du = float(grid[1] - grid[0])
    for j in range(grid.size - 1):
        mid = 0.5 * (grid[j] + grid[j + 1])
        # Smooth quadratic base plus alternating sub-0.25-nat piecewise slope bends.
        bend = 0.12 / du if (j % 2 == 0 and -2.5 <= mid <= 2.5) else 0.0
        slopes[j] = -1.2 * mid - bend * np.sign(mid + 0.05)
    p_pos = np.concatenate([[0.0], np.cumsum(slopes * du)])
    p_pos -= p_pos.max()
    p_neg = p_pos[::-1].copy()

    u_pos, u_neg, opp, rho_ref = 120.0, 140.0, 500.0, 0.05
    total = u_pos + u_neg
    rows = cube_rows_of({0: (p_pos, p_neg, total, opp, rho_ref)}, grid)
    psi, fp_c, fn_c, _ = psi_cube(
        [u_pos],
        [u_neg],
        [True],
        [True],
        kappa=0.50,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    got = lse(psi[0], axis=1)
    ref, _ = _joint_reference(u_pos, u_neg, 0.50, grid, p_pos, p_neg, total, opp, rho_ref)
    g_n = got - got.max()
    r_n = ref - ref.max()
    live = r_n > -30.0
    assert float(np.max(np.abs(g_n[live] - r_n[live]))) < 1e-9

    # the solve's own integrator sees the same kinks, node by node
    log_mass, f_pos, f_neg = psi_marginal(
        [u_pos], [u_neg], [True], [True], kappa=0.50, lam=grid, cube_rows=rows
    )
    _assert_marginals_match((log_mass[0], f_pos[0], f_neg[0]), (psi[0], fp_c[0], fn_c[0]))


@pytest.mark.parametrize("kappa", [0.99, 0.50, 0.01])
def test_the_solves_marginal_matches_the_cubes(kappa: float):
    """The solve integrates θ directly, skipping the λ nodes that cannot matter. At every node it keeps, its log mass
    and its RNA's strand shares match the cube's, for endpoint-steep, low-λ, single-strand, bimodal, deep and shallow
    slots with a gDNA arm and a composition row."""
    grid = np.linspace(-8.0, 8.0, 101)
    lam = grid
    u_pos = np.array([6.13, 458.4, 4653.4, 50.0, 1890.0, 120.0], dtype=np.float64)
    u_neg = np.array([23.91, 465.3, 2812.6, 50.0, 15.0, 180.0], dtype=np.float64)
    m = u_pos.size
    ap = np.ones(m, dtype=bool)
    an = np.ones(m, dtype=bool)

    pos = np.vstack(
        [
            -0.5 * ((grid - 3.60) / 0.15) ** 2,  # steep upward slope right to τ = +1 (x = 0)
            -0.5 * ((grid - 0.50) / 1.10) ** 2,  # low-λ variance tail sensitivity
            -0.5 * ((grid - 2.10) / 0.45) ** 2,  # single-strand delivered with live tilt atom
            np.logaddexp(-0.5 * ((grid + 2.5) / 0.35) ** 2, -0.5 * ((grid - 2.5) / 0.35) ** 2),
            -0.5 * ((grid - 1.50) / 0.25) ** 2,  # high-depth stranded steep sub-split
            -0.5 * ((grid + 0.80) / 0.90) ** 2,  # with gDNA arm + row_logprior
        ]
    )
    neg = np.vstack(
        [
            -0.5 * ((grid + 2.28) / 1.40) ** 2,
            -0.5 * ((grid + 0.30) / 0.95) ** 2,
            np.zeros_like(grid),
            np.logaddexp(-0.5 * ((grid + 2.2) / 0.35) ** 2, -0.5 * ((grid - 2.2) / 0.35) ** 2),
            -0.5 * ((grid + 1.00) / 0.80) ** 2,
            -0.5 * ((grid - 0.40) / 0.75) ** 2,
        ]
    )
    has_neg = np.array([True, True, False, True, True, True], dtype=bool)
    tot = u_pos + u_neg + 1.0
    opp = np.array([2429.5, 450.0, 900.0, 120.0, 600.0, 800.0], dtype=np.float64)
    rho = np.full(m, 0.05)

    # Also exercise non-null fitted gDNA arm and row_logprior on every slot.
    arm_log_rho = np.linspace(-10.0, 2.0, 41)
    arm_logp = -0.3 * ((arm_log_rho + 3.0) ** 2)
    row_logprior = np.ascontiguousarray(
        -0.05 * ((lam[None, :] - np.linspace(-2.0, 2.0, m)[:, None]) ** 2),
        dtype=np.float64,
    )

    rows = cube_rows_of(
        {
            i: (
                pos[i],
                neg[i] if bool(has_neg[i]) else None,
                float(tot[i]),
                float(opp[i]),
                float(rho[i]),
            )
            for i in range(m)
        },
        grid,
    )
    kwargs = dict(
        kappa=kappa,
        lam=lam,
        gdna_prior=(arm_log_rho, arm_logp),
        gdna_support=(tot.copy(), opp.copy()),
        row_logprior=row_logprior,
        cube_rows=rows,
    )
    psi, fp_c, fn_c, _ = psi_cube(u_pos, u_neg, ap, an, ambig=True, **kwargs)
    log_mass, f_pos, f_neg = psi_marginal(u_pos, u_neg, ap, an, **kwargs)
    for i in range(m):
        _assert_marginals_match((log_mass[i], f_pos[i], f_neg[i]), (psi[i], fp_c[i], fn_c[i]))


@pytest.mark.parametrize("kappa", [0.99, 0.50, 0.01])
def test_a_slot_with_no_level_reads_the_cubes_marginal_and_stands_alone(kappa: float):
    """A slot no neighbour's RNA level reached is solved off tables: the strand logs of the lattice where it admits one
    strand, and where it admits both, one tilt table that every slot of the same few fragments shares. Its marginal is
    the cube's, whatever its counts, and it reads the same after any other slot as alone, to the bit."""
    lam = np.linspace(-8.0, 8.0, 99)
    few = [(a, n - a) for n in range(1, 11) for a in range(n + 1)]
    counts = np.array(few + [(2.5, 1.0), (0.0, 3.5), (400.0, 90.0), (31.0, 5000.0)], float)
    rng = np.random.default_rng(8)
    u_pos, u_neg = np.repeat(counts, 2, axis=0)[rng.permutation(2 * len(counts))].T
    m = u_pos.size
    arm = np.linspace(-10.0, 2.0, 41)
    prior = dict(
        gdna_prior=(arm, -0.3 * (arm + 3.0) ** 2),
        gdna_support=(u_pos + u_neg, np.exp(rng.uniform(1.0, 8.0, m))),
        row_logprior=-0.05 * (lam[None, :] - rng.uniform(-3.0, 3.0, m)[:, None]) ** 2,
    )
    for strands in ((True, True), (True, False), (False, True)):
        ap, an = (np.full(m, admits) for admits in strands)
        psi, cell_pos, cell_neg, _ = psi_cube(
            u_pos, u_neg, ap, an, kappa=kappa, lam=lam, ambig=all(strands), **prior
        )
        log_mass, f_pos, f_neg = psi_marginal(u_pos, u_neg, ap, an, kappa=kappa, lam=lam, **prior)
        for i in range(m):
            _assert_marginals_match(
                (log_mass[i], f_pos[i], f_neg[i]), (psi[i], cell_pos[i], cell_neg[i])
            )
        together = psi_solve(u_pos, u_neg, ap, an, kappa=kappa, n_grid=lam.size, L=8.0, **prior)
        for i in range(m):
            alone = psi_solve(
                u_pos[[i]], u_neg[[i]], ap[[i]], an[[i]], kappa=kappa, n_grid=lam.size, L=8.0,
                gdna_prior=prior["gdna_prior"], gdna_support=[x[[i]] for x in prior["gdna_support"]],
                row_logprior=prior["row_logprior"][[i]],
            )  # fmt: skip
            assert [x[i] for x in together] == [x[0] for x in alone]


def test_single_strand_delivered_slot_does_not_reuse_prior_ambig_slopes():
    """Solving a single-strand slot with a delivered profile immediately after an AMBIG slot on the same u grid must not
    reuse the AMBIG slot's cached profile slopes in add_delivered_row: solved after it or alone, the slot reads the same.
    """
    grid = np.linspace(-8.0, 8.0, 81)
    prof_ambig = -2.0 * ((grid - 2.0) ** 2)
    prof_single = -0.3 * ((grid + 3.0) ** 2)
    kw = dict(kappa=0.95, n_grid=grid.size, L=8.0)
    both = {0: (prof_ambig, None, 200.0, 500.0, 0.05), 1: (prof_single, None, 90.0, 500.0, 0.05)}
    joint = psi_solve(
        [100.0, 80.0], [100.0, 10.0], [True, True], [True, False],
        cube_rows=cube_rows_of(both, grid), **kw,
    )  # fmt: skip
    alone = psi_solve(
        [80.0], [10.0], [True], [False], cube_rows=cube_rows_of({0: both[1]}, grid), **kw
    )
    for after, single in zip(joint, alone):
        assert after[1] == pytest.approx(single[0], rel=0.0, abs=1e-13)


def test_steep_slope_near_endpoint_has_no_error_floor():
    """A steep slope (9,500 per nat) on a panel near x = 0 must match adaptive scipy.quad to < 1e-9
    without any approximation floor."""
    u_lo_seg = math.log(1.84)
    grid = np.array([-4.0, 0.0, u_lo_seg, math.log(2.0), 4.0], dtype=np.float64)
    p_pos = np.array(
        [-1000.0, -1000.0, -9500.0 * (math.log(2.0) - u_lo_seg), 0.0, 0.0], dtype=np.float64
    )
    rows = cube_rows_of({0: (p_pos, None, 400.0, 100.0, 1.0)}, grid)
    psi, _, _, _ = psi_cube(
        [200.0],
        [200.0],
        [True],
        [True],
        kappa=0.50,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    got = lse(psi[0], axis=1)
    ref, _ = _joint_reference(200.0, 200.0, 0.50, grid, p_pos, None, 400.0, 100.0, 1.0)
    g_n = got - got.max()
    r_n = ref - ref.max()
    live = r_n > -30.0
    assert float(np.max(np.abs(g_n[live] - r_n[live]))) < 1e-9


def test_empty_posterior_reads_upper_lattice_endpoint():
    """A posterior that is zero everywhere, such as a slot's whose delivered profile is −inf throughout, reads the
    lattice's gDNA end, not one half."""
    grid = np.linspace(-6.0, 6.0, 25)
    expected_fg = float(expit(grid[-1]))
    med, *_ = read_posterior(np.full((1, grid.size), -np.inf), grid)
    assert float(med[0]) == pytest.approx(expected_fg, rel=0.0, abs=1e-15)

    prof_dead = np.full(grid.size, -np.inf, dtype=np.float64)
    rows = cube_rows_of({0: (prof_dead, None, 200.0, 100.0, 1.0)}, grid)
    out = psi_solve(
        [100.0],
        [100.0],
        [True],
        [True],
        kappa=0.50,
        n_grid=grid.size,
        L=6.0,
        cube_rows=rows,
    )
    assert float(out.gdna_frac[0]) == pytest.approx(expected_fg, rel=0.0, abs=1e-15)


def _tilt_integrals(grid, rows, max_splits: int = 256):
    return psi_tilt_stats(
        u_pos=np.array([200.0]),
        u_neg=np.array([200.0]),
        allow_pos=np.array([True]),
        allow_neg=np.array([True]),
        kappa=0.5,
        lam=grid,
        **kernel_args(rows),
        n_tilt=TILT_NODES,
        max_splits=max_splits,
        details=True,
    )


@pytest.mark.parametrize("slope", [1e11, 1e12, 1e13, 1e14])
@pytest.mark.parametrize("positive", [True, False])
def test_steep_tent_integrals_and_compressed_nodes(slope, positive):
    """An independent limit in log-rate coordinates checks all four interior positions."""
    grid = np.array([-4.0, -0.5, 0.0, 0.5, 4.0])
    profile = -slope * abs(grid)
    profiles = (profile, None) if positive else (None, profile)
    rows = cube_rows_of({0: (*profiles, 400.0, 100.0, 1.0)}, grid)
    unresolved, splits, results = _tilt_integrals(grid, rows)
    # The last row has its maximum below -2.6e11 nats, too large in
    # magnitude for the requested log tolerance even at one ulp.
    assert len(results) == 5 and unresolved == 1 and not results[-1][2]
    assert splits < 128
    log_mass = []
    for k, (_, index, converged, _, peak, mass, pos, neg) in enumerate(results[:-1]):
        assert k == index and converged and mass > 0.0
        # At u = 0, tau = (exp(lambda)-1)/2 on the positive strand.
        # The Jacobian dtheta/du equals sqrt((1+tau)/(1-tau)). The
        # symmetric tent integrates to 2/slope with relative O(slope^-2)
        # corrections from curvature over the width of this peak.
        tau = 0.5 * math.expm1(grid[k])
        jacobian = math.sqrt((1 + tau) / (1 - tau))
        expected = -400 * math.log(2.0) + math.log(2 * jacobian / (math.pi * slope))
        log_mass.append(peak + math.log(mass))
        assert log_mass[-1] == pytest.approx(expected, abs=1e-7)
        assert (pos if positive else neg) / mass == pytest.approx(1 + tau, abs=1e-10)
        assert (pos + neg) / mass == pytest.approx(2.0, abs=1e-13)

    psi, _, _, _ = psi_cube(
        [200.0], [200.0], [True], [True], kappa=0.5, lam=grid, cube_rows=rows, ambig=True
    )
    # The same unknown normalizer is subtracted from every delivered cube cell.
    compressed = lse(psi[0, :-1, :-2], axis=1) - jeffreys_arms(grid[:-1])
    np.testing.assert_allclose(
        compressed - compressed[0], np.subtract(log_mass, log_mass[0]), rtol=0, atol=1e-7
    )


def test_asymmetric_tent_close_to_tilt_endpoint():
    """Check the rapidly changing arcsine Jacobian near +1 by direct integration in log rate."""
    # At lambda = 0 and total/opportunity = 4, u = log(1+tau). This
    # peak is close enough to log(2) that a constant Jacobian would fail.
    gap = 1e-7
    center = math.log(2.0) - gap
    grid = np.array([-4.0, -0.5, 0.0, center, 4.0])
    lower, upper = 4e10, 1e10
    profile = np.minimum(lower * (grid - center), upper * (center - grid))
    rows = cube_rows_of({0: (profile, None, 400.0, 100.0, 1.0)}, grid)
    _, _, results = _tilt_integrals(grid, rows)
    _, _, ok, _, peak, mass, *_ = results[2]
    assert ok

    def integrand(y):
        scale = lower if y < 0.0 else upper
        return math.exp(-abs(y)) / (scale * math.sqrt(math.expm1(gap - y / scale)))

    reference, _ = quad(integrand, -50.0, 50.0, epsabs=0.0, epsrel=1e-10, points=[0.0])
    expected = -400 * math.log(2.0) + math.log(reference / math.pi)
    assert peak + math.log(mass) == pytest.approx(expected, abs=1e-7)


@pytest.mark.parametrize("slope", [1e15, 1e16, 1e17, 1e18])
def test_tilt_precision_floor_terminates_without_claiming_convergence(slope):
    grid = np.array([-4.0, -0.5, 0.0, 0.5, 4.0])
    rows = cube_rows_of({0: (-slope * abs(grid), None, 400.0, 100.0, 1.0)}, grid)
    unresolved, splits, results = _tilt_integrals(grid, rows)
    assert unresolved > 0 and not results[-1][2]
    assert splits < 256
    for _, _, _, _, peak, mass, *_ in results:
        assert math.isfinite(peak) and mass > 0.0


@pytest.mark.parametrize("slope", [1.25e14, 2.25e14])
@pytest.mark.parametrize("positive", [True, False])
def test_transition_band_slopes_avoid_tail_chopping_at_width_floor(slope, positive):
    """Slopes just above the width-floor convergence boundary must stop once splittable panels
    meet GK_RTOL instead of bisecting converged tail panels up to GK_MAX_SPLITS."""
    grid = np.array([-4.0, -0.5, 0.0, 0.5, 4.0])
    profile = -slope * np.abs(grid)
    profiles = (profile, None) if positive else (None, profile)
    rows = cube_rows_of({0: (*profiles, 400.0, 100.0, 1.0)}, grid)
    stats_128 = _tilt_integrals(grid, rows, max_splits=128)
    stats_256 = _tilt_integrals(grid, rows, max_splits=256)
    assert stats_128 == stats_256
    unresolved, splits, results = stats_128
    assert splits < 128
    expected_unconv = 4 if slope == 1.25e14 else 5
    assert unresolved == expected_unconv
    assert not results[2 if slope == 1.25e14 else 3][2]
    assert not results[-1][2]
    for k, (_, index, _, row_splits, peak, mass, pos, neg) in enumerate(results[:-1]):
        assert k == index and row_splits < 128 and mass > 0.0
        tau = 0.5 * math.expm1(grid[k])
        jacobian = math.sqrt((1.0 + tau) / (1.0 - tau))
        expected = -400.0 * math.log(2.0) + math.log(2.0 * jacobian / (math.pi * slope))
        assert peak + math.log(mass) == pytest.approx(expected, abs=1e-7)
        assert (pos if positive else neg) / mass == pytest.approx(1.0 + tau, abs=1e-10)
        assert (pos + neg) / mass == pytest.approx(2.0, abs=1e-13)


@pytest.mark.parametrize(("slope_lo", "slope_hi"), [(1e15, 1e12), (1e12, 1e15)])
@pytest.mark.parametrize("positive", [True, False])
def test_asymmetric_steep_cliff_avoids_tail_chopping(slope_lo, slope_hi, positive):
    """An asymmetric peak with one width-floor cliff (1e15) and one smooth side (1e12) must not
    burn splits up to max_splits on the smooth side while keeping accurate mass and moments."""
    grid = np.array([-4.0, -0.5, 0.0, 0.5, 4.0])
    profile = np.where(grid < 0.0, slope_lo * grid, -slope_hi * grid)
    profiles = (profile, None) if positive else (None, profile)
    rows = cube_rows_of({0: (*profiles, 400.0, 100.0, 1.0)}, grid)
    stats_128 = _tilt_integrals(grid, rows, max_splits=128)
    stats_256 = _tilt_integrals(grid, rows, max_splits=256)
    assert stats_128 == stats_256
    unresolved, splits, results = stats_128
    assert splits < 128
    assert unresolved == len(grid)
    for k, (_, index, converged, row_splits, peak, mass, pos, neg) in enumerate(results[:-1]):
        assert k == index and not converged and row_splits < 128 and mass > 0.0
        tau = 0.5 * math.expm1(grid[k])
        jacobian = math.sqrt((1.0 + tau) / (1.0 - tau))
        expected = -400.0 * math.log(2.0) + math.log(
            (1.0 / slope_lo + 1.0 / slope_hi) * jacobian / math.pi
        )
        assert peak + math.log(mass) == pytest.approx(expected, abs=1e-6)
        assert (pos if positive else neg) / mass == pytest.approx(1.0 + tau, abs=1e-10)
        assert (pos + neg) / mass == pytest.approx(2.0, abs=1e-13)


def test_gk7_convergence_tracking_records_split_cap():
    """gk7_integrate must converge (unconverged_rows == 0) on ultra-steep slope-1e9 cliffs and
    cubic interior peaks under GK_MAX_SPLITS and explicitly report a split cap."""
    # 1. Ultra-steep slope-1e9 tent peak (unstranded)
    grid_cliff = np.array([-4.0, -0.5, 0.0, 0.5, 4.0], dtype=np.float64)
    p_cliff = -1.0e9 * np.abs(grid_cliff)
    rows_cliff = cube_rows_of({0: (p_cliff, None, 400.0, 100.0, 1.0)}, grid_cliff)
    unconv_default, max_splits_default = psi_tilt_stats(
        u_pos=np.array([200.0]),
        u_neg=np.array([200.0]),
        allow_pos=np.array([True]),
        allow_neg=np.array([True]),
        kappa=0.50,
        lam=grid_cliff,
        **kernel_args(rows_cliff),
        n_tilt=TILT_NODES,
    )
    assert unconv_default == 0
    assert max_splits_default > 10

    # Artificially tiny cap (max_splits = 2) on the same cliff must record non-convergence.
    unconv_capped, max_splits_capped = psi_tilt_stats(
        u_pos=np.array([200.0]),
        u_neg=np.array([200.0]),
        allow_pos=np.array([True]),
        allow_neg=np.array([True]),
        kappa=0.50,
        lam=grid_cliff,
        **kernel_args(rows_cliff),
        n_tilt=TILT_NODES,
        max_splits=2,
    )
    assert unconv_capped > 0
    assert max_splits_capped == 2

    # 2. Cubic interior maximum (bp = -10, bm = -2000, kappa = 1.0)
    u_edge = math.log(0.15)
    grid_cubic = np.array([-4.0, u_edge, 0.0, 2.0, 4.0], dtype=np.float64)
    prof_pos = -10.0 * grid_cubic
    prof_neg = np.array([-10_000.0, -2000.0 * u_edge, 0.0, -4000.0, -8000.0], dtype=np.float64)
    rows_cubic = cube_rows_of({0: (prof_pos, prof_neg, 40_000.0, 10_000.0, 1.0)}, grid_cubic)
    unconv_cubic, _ = psi_tilt_stats(
        u_pos=np.array([20_000.0]),
        u_neg=np.array([20_000.0]),
        allow_pos=np.array([True]),
        allow_neg=np.array([True]),
        kappa=1.0,
        lam=grid_cubic,
        **kernel_args(rows_cubic),
        n_tilt=TILT_NODES,
    )
    assert unconv_cubic == 0


def _build_seeded_fuzz_cases(seed: int = 106, n: int = 28) -> dict[str, dict]:
    """Deterministic mixture/Poisson/plateau delivered profiles on the production K=101 lattice."""
    rng = np.random.default_rng(seed)
    g = np.linspace(-10.0, 10.0, 101)

    def poisson_prof(count: float, shift: float) -> np.ndarray:
        p = count * (g - shift) - count * np.exp(g - shift)
        return p - p.max()

    def draw_prof() -> np.ndarray:
        kind = int(rng.integers(4))
        if kind == 0:
            p = poisson_prof(float(rng.uniform(0.5, 40.0)), float(rng.uniform(-4.0, 3.0)))
        elif kind == 1:
            p = np.maximum(
                poisson_prof(float(rng.uniform(1.0, 60.0)), float(rng.uniform(-4.0, 3.0))),
                -float(rng.uniform(2.0, 40.0)),
            )
        elif kind == 2:
            a = poisson_prof(float(rng.uniform(1.0, 30.0)), float(rng.uniform(-5.0, 0.0)))
            b = poisson_prof(float(rng.uniform(1.0, 30.0)), float(rng.uniform(0.0, 4.0))) - float(
                rng.uniform(0.0, 8.0)
            )
            p = np.logaddexp(a, b)
        else:
            u0, u1 = sorted(float(x) for x in rng.uniform(-6.0, 4.0, 2))
            p = -float(rng.uniform(0.2, 6.0)) * np.maximum(g - u1, 0.0) - float(
                rng.uniform(0.2, 6.0)
            ) * np.maximum(u0 - g, 0.0)
        return p - p.max()

    out: dict[str, dict] = {}
    for i in range(n):
        both = bool(rng.random() < 0.6)
        pos = draw_prof()
        neg = draw_prof() if both else None
        if not both and rng.random() < 0.5:
            pos, neg = None, pos
        kap = float(rng.choice([0.5, 0.75, 0.95, 0.99]))
        up, un = (float(x) for x in rng.uniform(3.0, 400.0, 2))
        opp = float(np.exp(rng.uniform(np.log(20.0), np.log(5000.0))))
        rho = float(np.exp(rng.uniform(np.log(0.005), np.log(0.5))))
        out[f"fz{i:02d}"] = dict(
            u_pos=up,
            u_neg=un,
            kappa=kap,
            grid=g,
            p_pos=pos,
            p_neg=neg,
            total=up + un,
            opp=opp,
            rho=rho,
        )
    return out


# High-precision frozen continuous-tilt marginal references (k_map, {k: (logm[k] - logm[k_map], w_pos[k])}) for four
# seeded fuzz profiles sensitive to GK_RTOL degradation: 34-digit quadrature of the integrand as `_psi_reference`
# states it (the binomial strand term plus each profile read by linear interpolation), split at every profile knot.
_FROZEN_FUZZ_REFS: dict[str, tuple[int, dict[int, tuple[float, float]]]] = {
    "fz06": (
        0,
        {
            0: (0.0, 0.55225745628017411),
            4: (-0.00049450620814890571, 0.55225654934760195),
            8: (-0.0015951057765582276, 0.5522545297573703),
            12: (-0.004044810948867627, 0.55225002923141319),
            16: (-0.0094980915918149423, 0.55223998387780855),
            20: (-0.021641286148451279, 0.55221747940747428),
            24: (-0.048699111534179246, 0.55216662583973025),
            28: (-0.10907392863367629, 0.55204926801884102),
            32: (-0.24416851120992108, 0.55176375882813382),
            36: (-0.54807647325233411, 0.5509826631283003),
            40: (-1.2374676281520807, 0.54855827622404157),
            44: (-2.7879841114522751, 0.541324482750867),
            47: (-5.0025170483106313, 0.52606927795747532),
            48: (-6.0174504378552099, 0.51704488227062953),
            52: (-11.517409750612108, 0.43833516692375289),
            56: (-17.971760704246393, 0.20244518111796276),
            61: (-28.048073337660906, 0.03721106757189346),
        },
    ),
    "fz11": (
        61,
        {
            0: (-18.519600156492094, 0.52449600435832002),
            6: (-18.521268503559277, 0.52453194219501347),
            13: (-18.528526118174302, 0.52468930081052006),
            20: (-18.557349593164051, 0.52533092434066482),
            26: (-18.640029866260534, 0.52732673944639425),
            33: (-18.902745407481232, 0.53542337774794271),
            40: (-19.210800130960709, 0.54883731867522701),
            46: (-19.07655925110876, 0.56697546272968538),
            53: (-11.027497285022962, 0.39185977809944231),
            60: (-0.41189130269426, 0.80396613261443757),
            61: (0.0, 0.8919569739373362),
            66: (-8.5753827529711558, 0.97455392184142413),
            73: (-17.884741023510715, 0.58758357932631652),
            80: (-17.90531236570685, 0.52218235250417664),
            86: (-17.906563720790471, 0.50670056126348442),
            93: (-17.906681538088422, 0.50165344861652074),
            100: (-17.906688711712903, 0.50040779468451837),
        },
    ),
    "fz20": (
        50,
        {
            0: (-12.719319272361192, 0.25998957131413784),
            6: (-12.719180084341887, 0.25996378137070495),
            13: (-12.718571604695465, 0.25985102412401494),
            20: (-12.716105002698395, 0.25939372347623947),
            26: (-12.708517985354505, 0.25798497569488834),
            32: (-12.683417908483644, 0.25330236657148485),
            33: (-12.675491645481544, 0.2518169760310139),
            40: (-12.543012893319884, 0.22662655626191986),
            46: (-4.6628532895868808, 0.0012374596667291769),
            50: (0.0, 0.0015897008056693215),
            53: (-1.1538917963068291, 0.0022413948116494922),
            60: (-8.837759116824682, 0.0066574803051574857),
            66: (-12.653234736827836, 0.020259247205485572),
            73: (-13.740348542115634, 0.079766848027739478),
            80: (-13.370696411580005, 0.32209625255281944),
            86: (-12.529928216406169, 0.94872140753727985),
            93: (-26.345428762860201, 0.49701910424929966),
            100: (-26.345461078343345, 0.4992648055455131),
        },
    ),
    "fz27": (
        44,
        {
            0: (-4.029010892944117, 0.0045572023615099295),
            6: (-4.0252304780937911, 0.0045478467851516872),
            12: (-4.0126969793857757, 0.0045170305391685908),
            18: (-3.9712816714232042, 0.0044173639272604298),
            24: (-3.8359465778073595, 0.0041136450538221445),
            30: (-3.4101706525137802, 0.0033446162604153681),
            36: (-2.237467368420266, 0.0021661797175296611),
            42: (-0.28205354706455643, 0.0015096247886631621),
            44: (0.0, 0.0014750359792655551),
            48: (-1.9587570675035153, 0.001643161883646867),
            54: (-13.385047965782514, 0.0028109060721118158),
            60: (-26.004304745883502, 0.0070321589529119928),
            66: (-24.160275634559454, 0.98534994164272269),
            69: (-21.021775634425968, 0.97431789540555887),
            72: (-18.588327426913848, 0.95362316086351119),
            78: (-14.574460037644703, 0.84633118242955551),
            84: (-11.178395270008649, 0.49012827576588117),
            91: (-26.025489921769903, 0.074570586506399877),
        },
    ),
}


@pytest.mark.parametrize("case_name", ["fz06", "fz11", "fz20", "fz27"])
def test_fuzz_profiles_match_frozen_reference_within_1e8(case_name: str):
    """Four seeded random delivered profiles must match their frozen 1e-14 continuous-tilt
    references to < 1e-8 on both MAP-relative log marginal and tilt moment. GK_RTOL = 1e-5 holds
    them within 2.1e-9; a 100x looser GK_RTOL misses by up to 8.3e-8, so the gate catches
    tolerance degradation."""
    c = _build_seeded_fuzz_cases(seed=106, n=28)[case_name]
    lam = c["grid"]
    rows = cube_rows_of({0: (c["p_pos"], c["p_neg"], c["total"], c["opp"], c["rho"])}, lam)
    psi, _, _, tau = psi_cube(
        [c["u_pos"]],
        [c["u_neg"]],
        [True],
        [True],
        kappa=c["kappa"],
        lam=lam,
        cube_rows=rows,
        ambig=True,
        n_tilt=TILT_NODES,
    )
    p = psi[0, :, :TILT_NODES]
    t = tau[0, :, :TILT_NODES]
    got_logm = lse(p, axis=1) - jeffreys_arms(lam)
    w = np.exp(p - lse(p, axis=1)[:, None])
    got_wpos = np.sum(w * 0.5 * (1.0 + t), axis=1)

    kmap, ref_rows = _FROZEN_FUZZ_REFS[case_name]
    for k, (ref_rel_logm, ref_wpos) in ref_rows.items():
        got_rel_logm = float(got_logm[k] - got_logm[kmap])
        assert abs(got_rel_logm - ref_rel_logm) < 1e-8, (case_name, k, got_rel_logm, ref_rel_logm)
        assert abs(float(got_wpos[k]) - ref_wpos) < 1e-8, (
            case_name,
            k,
            float(got_wpos[k]),
            ref_wpos,
        )


def test_dc_upper_bound_dominates_interior_on_random_segments():
    """Direct property check of native dc_upper_bound across 3,000 random knot-free segments:
    U_DC must strictly dominate every interior evaluation J(x) (failing if dc_upper_bound
    collapses to the endpoint max J_end) while never exceeding the componentwise bound."""
    rng = np.random.default_rng(1060)
    n_interior_peaks = 0
    grid_t = np.linspace(0.0, 1.0, 33)

    for _ in range(3000):
        left_half = bool(rng.integers(2))
        x1, x2 = sorted(float(v) for v in rng.uniform(0.02, 0.99, 2))
        if x2 - x1 < 1e-3:
            x2 = min(1.0, x1 + 0.05)
        has_strand = bool(rng.integers(2))
        # The strand term is the binomial at p = ½ + a·τ: a count, a slope a = (1 − f_g)(κ − ½), and the split the
        # peak sits at. Place the peak outside [t_lo, t_hi] (as merge_half splits at x_hat).
        n_frag = float(10.0 ** rng.uniform(1.0, 5.0))
        a_coef = float(rng.choice([-1.0, 1.0]) * rng.uniform(0.05, 0.49))
        t_lo = (x1 * x1 - 1.0) if left_half else (1.0 - x2 * x2)
        t_hi = (x2 * x2 - 1.0) if left_half else (1.0 - x1 * x1)
        tau_hat = float(rng.uniform(-2.0, 2.0))
        if has_strand and t_lo < tau_hat < t_hi:
            # Mirror merge_half's invariant: strand term is monotone on each knot-free segment.
            tau_hat = t_hi + 0.2 if rng.integers(2) else t_lo - 0.2
        p_hat = min(max(0.5 + a_coef * tau_hat, 1.0e-3), 1.0 - 1.0e-3)  # a split is a probability
        tau_hat = (p_hat - 0.5) / a_coef
        if has_strand and t_lo < tau_hat < t_hi:
            continue  # holding the split inside (0, 1) moved the peak into the segment
        u_pos = n_frag * p_hat
        mp = float(rng.uniform(-200.0, 200.0))
        mm = float(rng.uniform(-200.0, 200.0))
        ss = 2.0 * mp if left_half else 2.0 * mm
        sb = mm if left_half else mp

        def eval_parts(x: float) -> tuple[float, float, float]:
            x2v = x * x
            tv = (x2v - 1.0) if left_half else (1.0 - x2v)
            p_v = 0.5 + a_coef * tv
            s_v = (
                u_pos * math.log(p_v) + (n_frag - u_pos) * math.log(1.0 - p_v)
                if has_strand
                else 0.0
            )
            ps_v = ss * math.log(x) if ss != 0.0 else 0.0
            pb_v = sb * math.log(2.0 - x2v) if sb != 0.0 else 0.0
            return s_v, ps_v, pb_v

        Sa, psa, pba = eval_parts(x1)
        Sb, psb, pbb = eval_parts(x2)
        ub = float(
            dc_upper_bound(
                left_half,
                x1,
                x2,
                Sa,
                psa,
                pba,
                Sb,
                psb,
                pbb,
                ss,
                sb,
                has_strand,
                u_pos,
                n_frag,
                a_coef,
            )
        )
        comp_ub = max(Sa, Sb) + max(psa, psb) + max(pba, pbb)
        j_end = max(Sa + psa + pba, Sb + psb + pbb)

        xs = x1 + (x2 - x1) * grid_t
        max_j = max(sum(eval_parts(float(xv))) for xv in xs)
        tol = 1e-11 * max(1.0, abs(ub), abs(max_j))
        assert ub >= max_j - tol, (ub, max_j, j_end, left_half, x1, x2, mp, mm, has_strand)
        assert ub <= comp_ub + tol, (ub, comp_ub)
        if max_j > j_end + 1e-6:
            n_interior_peaks += 1

    # Confirm the random sample actually exercised genuine interior maxima (so returning J_end fails).
    assert n_interior_peaks > 100
