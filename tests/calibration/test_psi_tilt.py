"""Joint tilt quadrature, endpoint-window stability, and grid validation for ``psi_kernel.h``.

Tests three numerical contracts of ψ's native tilt integration:
1. When a delivered RNA level profile is present, the continuous θ quadrature resolves the joint
   strand + delivered integrand (matching adaptive quadrature across λ and covering shifted modes,
   two-sided peaks, plateaus, bimodal floors, and antisense protocols).
2. When the unconstrained strand peak lies outside [−1, 1] at high depth and tiny variance
   (κ = 1.0, var = 1e−9), the inward boundary reach and angular span are computed without
   catastrophic cancellation, keeping every continuous cell finite and accurate.
3. Invalid log-odds lattices (too short, non-finite, non-increasing, duplicate nodes, invalid
   n_tilt or kappa) are rejected with ValueError rather than producing NaN or dividing by zero.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from _psi_reference import (
    cube_rows_of,
    jeffreys_arms,
    lse,
    posterior_median_fg,
    psi_cube,
    psi_solve,
    strand_loglik_mixture,
)
from scipy.integrate import quad
from scipy.special import expit

from rigel._solve_impl.testing import dc_upper_bound, psi_tilt_stats
from rigel.calibration.simplex_logodds import TILT_NODES, CubeRows
from rigel.native import psi_solve as psi_solve_native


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


def _joint_reference(
    u_pos: float,
    u_neg: float,
    fg_ref: float,
    fpos_ref: float,
    fneg_ref: float,
    kappa: float,
    lam: np.ndarray,
    prof_pos: np.ndarray | None,
    prof_neg: np.ndarray | None,
    total: float,
    opportunity: float,
    rho_ref: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Independent adaptive-quadrature reference for the joint θ-marginal log M(λ) (including
    surviving endpoint atoms) and continuous RNA + share E[(1+τ)/2 | λ] at each λ."""
    fg = expit(lam)
    n = u_pos + u_neg
    scale = total / opportunity
    log_sr = math.log(scale) - math.log(rho_ref)
    d = (u_pos / n - 0.5) if n > 0.0 else 0.0
    t_nats = -math.log(np.finfo(np.float64).eps)
    p_ref = 0.5 * fg_ref + kappa * fpos_ref + (1.0 - kappa) * fneg_ref
    var = max(n * p_ref * (1.0 - p_ref), 1.0e-9)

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
                    fg_ref,
                    fpos_ref,
                    fneg_ref,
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
        a = f_act * (kappa - 0.5)
        if n > 0.0 and a != 0.0:
            tau_hat = d / a
            sig_tau = math.sqrt(var) / (n * abs(a))
            tau_c = max(-1.0, min(1.0, tau_hat))
            pts.append(math.asin(tau_c))
            c = tau_c - tau_hat
            delta = 2.0 * sig_tau * sig_tau * t_nats
            if tau_hat >= 1.0:
                r = min(2.0, delta / (math.hypot(c, math.sqrt(delta)) + abs(c)))
                pts.append(0.5 * math.pi - 2.0 * math.asin(math.sqrt(0.5 * r)))
            elif tau_hat <= -1.0:
                r = min(2.0, delta / (math.hypot(c, math.sqrt(delta)) + abs(c)))
                pts.append(-0.5 * math.pi + 2.0 * math.asin(math.sqrt(0.5 * r)))
            else:
                rho = math.sqrt(delta)
                pts.append(math.asin(max(-1.0, tau_hat - rho)))
                pts.append(math.asin(min(1.0, tau_hat + rho)))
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
        # Surviving endpoint atoms (a profile on one strand excludes the opposite pure atom)
        log_m = log_cont
        if prof_neg is None:
            log_m = float(np.logaddexp(log_m, joint(0.5 * math.pi)))
        if prof_pos is None:
            log_m = float(np.logaddexp(log_m, joint(-0.5 * math.pi)))
        out_logm[j] = log_m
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
        [0.5],
        [0.25],
        [0.25],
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
        50_000.0, 50_000.0, 0.5, 0.25, 0.25, 0.99, grid, profile, None, 100_000.0, 31_250.0, 1.0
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
        fg_ref=[0.5],
        fpos_ref=[0.25],
        fneg_ref=[0.25],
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
        fg_ref=[0.5],
        fpos_ref=[0.25],
        fneg_ref=[0.25],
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
        "fg_ref": [0.5],
        "fpos_ref": [0.25],
        "fneg_ref": [0.25],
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
        [0.5],
        [0.25],
        [0.25],
        kappa=kappa,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    ref_logm, ref_wpos = _joint_reference(
        u_pos, u_neg, 0.5, 0.25, 0.25, kappa, grid, p_pos, p_neg, total, opp, 1.0
    )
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
            [0.5],
            [0.25],
            [0.25],
            kappa=kappa,
            lam=grid,
            ambig=True,
        )
        with_flat, *_ = psi_cube(
            [700.0],
            [300.0],
            [True],
            [True],
            [0.5],
            [0.25],
            [0.25],
            kappa=kappa,
            lam=grid,
            cube_rows=rows,
            ambig=True,
        )
        assert np.allclose(
            lse(bare[0, :, :-2], axis=1), lse(with_flat[0, :, :-2], axis=1), atol=1e-12
        )


# ── 2. Endpoint cancellation at |τ̂| ≥ 1 ──────────────────────────────────────────────────────────


@pytest.mark.parametrize("strand_sign", [1, -1], ids=["upper_plus_one", "lower_minus_one"])
def test_endpoint_window_avoids_cancellation_at_kappa_one_and_variance_floor(strand_sign):
    """At κ = 1.0, frozen reference at pure strand (var = STRAND_VARIANCE_FLOOR = 1e−9), and
    N = 500,000, |τ̂| > 1 across every λ with f_g > 0. The inward reach must not cancel to zero:
    every continuous ψ cell must be finite and the solve must return a closed simplex point."""
    lam = np.linspace(-10.0, 10.0, 41)
    n = 500_000.0
    if strand_sign > 0:
        u_pos, u_neg, fpos_ref, fneg_ref = n, 0.0, 1.0, 0.0
    else:
        u_pos, u_neg, fpos_ref, fneg_ref = 0.0, n, 0.0, 1.0

    psi, _fp, _fn, tau = psi_cube(
        [u_pos],
        [u_neg],
        [True],
        [True],
        [0.0],
        [fpos_ref],
        [fneg_ref],
        kappa=1.0,
        lam=lam,
        ambig=True,
    )
    cont_psi = psi[0, :, :-2]
    assert np.all(np.isfinite(cont_psi)), "endpoint cancellation produced non-finite continuous ψ"
    assert not np.any(np.isnan(psi))
    assert np.all((tau >= -1.0) & (tau <= 1.0))

    # At λ = -10 (f_g ≈ 4.54e-5), |τ̂| ≈ 1.000045 > 1 with var = 1e-9; check the marginal shape
    # against an exact inward-angle integral on a high-κ regime where |τ̂| > 1 across λ.
    out = psi_solve(
        [u_pos],
        [u_neg],
        [True],
        [True],
        kappa=1.0,
        n_grid=41,
        L=10.0,
        fg_ref=[0.0],
        fpos_ref=[fpos_ref],
        fneg_ref=[fneg_ref],
    )
    fg, fp, fn = float(out.gdna_frac[0]), float(out.rna_pos_frac[0]), float(out.rna_neg_frac[0])
    assert all(math.isfinite(x) for x in (fg, fp, fn, float(out.gdna_frac_var[0])))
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
    # Reference at (0, 1, 0): p_ref = 0.9999, var = n * p_ref * (1 - p_ref) ≈ 50.0
    psi, _fp, _fn, _tau = psi_cube(
        [n],
        [0.0],
        [True],
        [True],
        [0.0],
        [1.0],
        [0.0],
        kappa=kappa,
        lam=lam,
        ambig=True,
    )
    cont_marginal = lse(psi[0, :, :-2], axis=1)
    assert np.all(np.isfinite(cont_marginal))

    t_nats = -math.log(np.finfo(np.float64).eps)
    var = max(n * kappa * (1.0 - kappa), 1.0e-9)
    ref = np.empty(lam.size, np.float64)
    for j in range(lam.size):
        f_act = float(1.0 - fg[j])
        a = f_act * (kappa - 0.5)
        tau_hat = 0.5 / a
        sig_tau = math.sqrt(var) / (n * abs(a))
        c = 1.0 - tau_hat
        delta = 2.0 * sig_tau * sig_tau * t_nats
        r = min(2.0, delta / (math.hypot(c, math.sqrt(delta)) + abs(c)))
        phi = 2.0 * math.asin(math.sqrt(0.5 * r))

        def integrand_log(psi_ang: float, j: int = j, f_act: float = f_act) -> float:
            # psi_ang = pi/2 - theta in [0, pi], so 1 - tau = 2 sin^2(psi_ang / 2)
            s2 = math.sin(0.5 * psi_ang) ** 2
            f_pos = f_act * (1.0 - s2)
            f_neg = f_act * s2
            return float(strand_loglik_mixture(n, n, fg[j], f_pos, f_neg, kappa, 0.0, 1.0, 0.0))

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
            [0.5],
            [0.25],
            [0.25],
            kappa=0.9,
            lam=bad_lam,
            ambig=True,
        )
    out = [np.zeros(1) for _ in range(4)]
    with pytest.raises(ValueError):
        psi_solve_native(
            slots=np.array([0], np.int64),
            u_pos=np.array([10.0]),
            u_neg=np.array([10.0]),
            allow_pos=np.array([True]),
            allow_neg=np.array([True]),
            fg_ref=np.array([0.5]),
            fpos_ref=np.array([0.25]),
            fneg_ref=np.array([0.25]),
            kappa=0.9,
            lam=bad_lam,
            gdna=None,
            row_logprior=None,
            **CubeRows.blank(0, np.linspace(-1.0, 1.0, max(2, bad_lam.size))).kernel_args(),
            n_tilt=TILT_NODES,
            out_fg=out[0],
            out_fpos=out[1],
            out_fneg=out[2],
            out_var=out[3],
            n_threads=1,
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
            [0.5],
            [0.25],
            [0.25],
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
            [0.5],
            [0.25],
            [0.25],
            kappa=0.9,
            lam=lam,
            ambig=True,
            n_tilt=bad_ntilt,
        )


# ── 4. Adversarial edge cases: cubic extrema, valleys, ultra-steep cliffs, -inf, overflow ────────


def test_two_strand_negative_slopes_resolve_cubic_interior_maximum():
    """With bp = -10, bm = -2000, tau_hat = 0, sig_tau = 0.01 on [0.085, 0.85], J'(τ) = 0 is a
    non-concave cubic with two roots (an interior local max +87 nats above both segment ends and a
    local min) even though dJ > 0 at both endpoints. Verify native quadrature resolves it."""
    # Place the lower knot of prof_neg at u = log(0.15) ≈ -1.897 (τ = 0.85) and drop sharply below
    # it so the cubic interior maximum near τ ≈ 0.275 is the global maximum (+87 nats above τ = 0.85).
    u_edge = math.log(0.15)
    grid = np.array([-4.0, u_edge, 0.0, 2.0, 4.0], np.float64)
    prof_pos = -10.0 * grid
    prof_neg = np.array([-10_000.0, -2000.0 * u_edge, 0.0, -4000.0, -8000.0], np.float64)
    # At λ = 0 (fg = 0.5): n = 40000, kappa = 1.0, ref = (0.5, 0.25, 0.25) -> var = 10000,
    # a = 0.25, sig_tau = 0.01, tau_hat = 0.0, c_k = log(0.5 * 0.5 * 4) = 0.0.
    rows = cube_rows_of({0: (prof_pos, prof_neg, 40_000.0, 10_000.0, 1.0)}, grid)
    psi, _fp, _fn, nodes = psi_cube(
        [20_000.0],
        [20_000.0],
        [True],
        [True],
        [0.5],
        [0.25],
        [0.25],
        kappa=1.0,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    k_mid = 2
    assert np.all(np.isfinite(psi[0, k_mid, :-2]))
    # Exact adaptive reference at λ = 0 over [-π/2, π/2] with cubic roots & grid knots supplied.
    c1 = 1.0 + (-10.0 - 2000.0) * 1e-4
    c0 = (-10.0 - (-2000.0)) * 1e-4
    roots = [
        r.real for r in np.roots([1.0, 0.0, -c1, c0]) if abs(r.imag) < 1e-12 and -1 < r.real < 1
    ]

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
                0.5,
                0.25,
                0.25,
            )
        )
        up = math.log(1.0 + tv) if tv > -1.0 else -math.inf
        un = math.log(1.0 - tv) if tv < 1.0 else -math.inf
        return (
            st
            + float(np.interp(up, grid, prof_pos, left=prof_pos[0], right=prof_pos[-1]))
            + float(np.interp(un, grid, prof_neg, left=prof_neg[0], right=prof_neg[-1]))
        )

    # Check the cubic interior local max near τ ≈ 0.305 is actually covered and dominant on [0.085, 0.85].
    t_max = min(r for r in roots if 0.085 < r < 0.85)
    assert joint(math.asin(t_max)) > max(joint(math.asin(0.085)), joint(math.asin(0.85))) + 50.0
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
    # Remove add_delivered_row's rmax offset by comparing against the reference + exact offset at the mode
    # (or across two λ cells? Even cleaner: evaluate add_delivered_row offset directly via psi_cube at n_tilt=60).
    psi60, *_ = psi_cube(
        [20_000.0],
        [20_000.0],
        [True],
        [True],
        [0.5],
        [0.25],
        [0.25],
        kappa=1.0,
        lam=grid,
        cube_rows=rows,
        ambig=True,
        n_tilt=60,
    )
    # Compute exact cube rmax for psi[0] so we compare absolute continuous integral directly!
    f_act_all = (1.0 - expit(grid))[:, None]
    with np.errstate(divide="ignore"):
        up_all = np.log(f_act_all * (1.0 + nodes[0]) / 2.0 * 4.0)
        un_all = np.log(f_act_all * (1.0 - nodes[0]) / 2.0 * 4.0)
    rmax = float(
        (
            np.interp(up_all, grid, prof_pos, left=prof_pos[0], right=prof_pos[-1])
            + np.interp(un_all, grid, prof_neg, left=prof_neg[0], right=prof_neg[-1])
        ).max()
    )
    got_cont = float(lse(psi[0, k_mid, :-2], axis=0)) - float(jeffreys_arms(grid)[k_mid]) + rmax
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
        [0.5],
        [0.25],
        [0.25],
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
                0.5,
                0.25,
                0.25,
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
    f_act_all = (1.0 - expit(grid))[:, None]
    with np.errstate(divide="ignore"):
        up_all = np.log(f_act_all * (1.0 + nodes[0]) / 2.0 * 4.0)
    rmax = float(np.interp(up_all, grid, prof_pos, left=prof_pos[0], right=prof_pos[-1]).max())
    got_cont = float(lse(psi[0, k_mid, :-2], axis=0)) - float(jeffreys_arms(grid)[k_mid]) + rmax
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
        [0.5],
        [0.25],
        [0.25],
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
        [0.5],
        [0.25],
        [0.25],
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
    half_w = 50.0 / (slope * du_dth)

    def tent_exp(th: float) -> float:
        return math.exp(-slope * abs(math.log(0.8 * (1.0 + math.sin(th)))))

    val_l, _ = quad(tent_exp, th_star - half_w, th_star, epsabs=0.0, epsrel=1e-9, limit=200)
    val_r, _ = quad(tent_exp, th_star, th_star + half_w, epsabs=0.0, epsrel=1e-9, limit=200)
    st_const = float(strand_loglik_mixture(500.0, 1000.0, 0.5, 0.25, 0.25, 0.5, 0.5, 0.25, 0.25))
    ref_tent = st_const + math.log((val_l + val_r) / math.pi)
    f_act_all = (1.0 - expit(grid))[:, None]
    with np.errstate(divide="ignore"):
        u_all = np.log(f_act_all * (1.0 + nodes_t[0]) / 2.0 * 3.2)
    rmax_t = float(np.interp(u_all, grid, prof_tent, left=prof_tent[0], right=prof_tent[-1]).max())
    got_tent = float(lse(psi_t[0, k_mid, :-2], axis=0)) - float(jeffreys_arms(grid)[k_mid]) + rmax_t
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
        [0.5],
        [0.25],
        [0.25],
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
    st_const = float(strand_loglik_mixture(500.0, 1000.0, 0.5, 0.25, 0.25, 0.5, 0.5, 0.25, 0.25))
    # Compute rmax = 0.0 (max finite value of prof on the cube is 0.0 at low λ, high τ)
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
        fg_ref=[0.5],
        fpos_ref=[0.25],
        fneg_ref=[0.25],
        cube_rows=rows,
    )
    fg_o, fp_o, fn_o = (
        float(out.gdna_frac[0]),
        float(out.rna_pos_frac[0]),
        float(out.rna_neg_frac[0]),
    )
    assert all(math.isfinite(x) for x in (fg_o, fp_o, fn_o, float(out.gdna_frac_var[0])))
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
            [0.5],
            [0.25],
            [0.25],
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
            [0.5],
            [0.25],
            [0.25],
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
        [0.5],
        [0.25],
        [0.25],
        kappa=0.5,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    mid = grid.size // 2
    logs = psi[0, mid, :-2]
    total = float(lse(logs, axis=0))
    constants = jeffreys_arms(grid)[mid] - 0.5 * math.log(25.0)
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
            [0.5],
            [0.25],
            [0.25],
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
        [0.5],
        [0.25],
        [0.25],
        kappa=kappa,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    got = lse(psi[0], axis=1)
    ref, ref_w = _joint_reference(
        u_pos, u_neg, 0.5, 0.25, 0.25, kappa, grid, p_pos, p_neg, total, opp, rho_ref
    )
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
        [0.5],
        [0.25],
        [0.25],
        kappa=0.95,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    got = lse(psi[0], axis=1)
    ref, _ = _joint_reference(
        u_pos, u_neg, 0.5, 0.25, 0.25, 0.95, grid, p_pos, p_neg, u_pos + u_neg, opp, rho_ref
    )
    g_n = got - got.max()
    r_n = ref - ref.max()
    live = r_n > -30.0
    assert float(np.max(np.abs(g_n[live] - r_n[live]))) < 1e-9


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
        [0.5],
        [0.25],
        [0.25],
        kappa=0.50,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    got = lse(psi[0], axis=1)
    ref, _ = _joint_reference(
        u_pos, u_neg, 0.5, 0.25, 0.25, 0.50, grid, p_pos, p_neg, total, opp, rho_ref
    )
    g_n = got - got.max()
    r_n = ref - ref.max()
    live = r_n > -30.0
    assert float(np.max(np.abs(g_n[live] - r_n[live]))) < 1e-9

    # Direct G3-K7 path in psi_solve must agree with psi_cube marginals to < 1e-10 relative.
    out = [np.zeros(1) for _ in range(4)]
    psi_solve_native(
        slots=np.array([0], np.int64),
        u_pos=np.array([u_pos]),
        u_neg=np.array([u_neg]),
        allow_pos=np.array([True]),
        allow_neg=np.array([True]),
        fg_ref=np.array([0.5]),
        fpos_ref=np.array([0.25]),
        fneg_ref=np.array([0.25]),
        kappa=0.50,
        lam=grid,
        gdna=None,
        row_logprior=None,
        **rows.kernel_args(),
        n_tilt=TILT_NODES,
        out_fg=out[0],
        out_fpos=out[1],
        out_fneg=out[2],
        out_var=out[3],
        n_threads=1,
    )
    w = np.exp(psi[0] - float(np.max(psi[0])))
    post_lam = np.sum(w, axis=1)
    post_lam /= float(np.sum(post_lam))
    fg_cube = float(posterior_median_fg(post_lam[None, :], grid)[0])
    m_pos = float(np.sum(w * fp_c[0]))
    m_neg = float(np.sum(w * fn_c[0]))
    w_pos = m_pos / (m_pos + m_neg)
    fp_cube = (1.0 - fg_cube) * w_pos
    fn_cube = (1.0 - fg_cube) * (1.0 - w_pos)
    log_fg = -np.logaddexp(0.0, -grid)
    e1 = float(np.sum(post_lam * log_fg))
    vg_cube = float(np.sum(post_lam * (log_fg**2)) - e1 * e1)
    for got_v, exp_v in zip([float(a[0]) for a in out], [fg_cube, fp_cube, fn_cube, vg_cube]):
        assert got_v == pytest.approx(exp_v, rel=1e-10, abs=1e-12)


@pytest.mark.parametrize("kappa", [0.99, 0.50, 0.01])
def test_psi_solve_direct_gk7_matches_psi_cube_marginals(kappa: float):
    """psi_solve's dead-row pruning and direct G3-K7 integrator must match exact psi_cube
    marginals to < 1e-9 relative across endpoint-steep, low-λ variance-tail, single-strand-atom,
    bimodal, high-depth sub-split, and gDNA-arm + row-prior slots."""
    grid = np.linspace(-8.0, 8.0, 101)
    lam = grid
    u_pos = np.array([6.13, 458.4, 4653.4, 50.0, 1890.0, 120.0], dtype=np.float64)
    u_neg = np.array([23.91, 465.3, 2812.6, 50.0, 15.0, 180.0], dtype=np.float64)
    m = u_pos.size
    ap = np.ones(m, dtype=bool)
    an = np.ones(m, dtype=bool)
    fg_ref = np.array([0.4, 0.85, 0.70, 0.50, 0.05, 0.30], dtype=np.float64)
    fpos_ref = (1.0 - fg_ref) * np.array([0.3, 0.5, 0.7, 0.5, 0.9, 0.4], dtype=np.float64)
    fneg_ref = 1.0 - fg_ref - fpos_ref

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
    gdna = (arm_log_rho, arm_logp, tot.copy(), opp.copy())
    row_logprior = np.ascontiguousarray(
        -0.05 * ((lam[None, :] - np.linspace(-2.0, 2.0, m)[:, None]) ** 2),
        dtype=np.float64,
    )

    slots = np.arange(m, dtype=np.int64)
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
    out = [np.zeros(m) for _ in range(4)]
    psi_solve_native(
        slots=slots,
        u_pos=u_pos,
        u_neg=u_neg,
        allow_pos=ap,
        allow_neg=an,
        fg_ref=fg_ref,
        fpos_ref=fpos_ref,
        fneg_ref=fneg_ref,
        kappa=kappa,
        lam=lam,
        gdna=gdna,
        row_logprior=row_logprior,
        **rows.kernel_args(),
        n_tilt=TILT_NODES,
        out_fg=out[0],
        out_fpos=out[1],
        out_fneg=out[2],
        out_var=out[3],
        n_threads=1,
    )
    psi, fp_c, fn_c, _ = psi_cube(
        u_pos,
        u_neg,
        ap,
        an,
        fg_ref,
        fpos_ref,
        fneg_ref,
        kappa=kappa,
        lam=lam,
        gdna_prior=(arm_log_rho, arm_logp),
        gdna_support=(tot.copy(), opp.copy()),
        row_logprior=row_logprior,
        cube_rows=rows,
        ambig=True,
    )
    log_fg = -np.logaddexp(0.0, -lam)
    for i in range(m):
        w = np.exp(psi[i] - float(np.max(psi[i])))
        post_lam = np.sum(w, axis=1)
        post_lam /= float(np.sum(post_lam))
        fg_c = float(posterior_median_fg(post_lam[None, :], lam)[0])
        mp = float(np.sum(w * fp_c[i]))
        mn = float(np.sum(w * fn_c[i]))
        wp = mp / (mp + mn)
        fp_exp = (1.0 - fg_c) * wp
        fn_exp = (1.0 - fg_c) * (1.0 - wp)
        e1 = float(np.sum(post_lam * log_fg))
        vg_c = float(np.sum(post_lam * (log_fg**2)) - e1 * e1)
        for name, got_v, exp_v in (
            ("fg", float(out[0][i]), fg_c),
            ("fp", float(out[1][i]), fp_exp),
            ("fn", float(out[2][i]), fn_exp),
            ("vg", float(out[3][i]), vg_c),
        ):
            assert got_v == pytest.approx(exp_v, rel=1e-9, abs=1e-12), (
                kappa,
                i,
                name,
                got_v,
                exp_v,
            )


def test_single_strand_delivered_slot_does_not_reuse_prior_ambig_slopes():
    """Solving a single-strand slot with a delivered profile immediately after an AMBIG slot on the
    same u grid must not reuse the AMBIG slot's cached profile slopes in add_delivered_row."""
    grid = np.linspace(-8.0, 8.0, 81)
    prof_ambig = -2.0 * ((grid - 2.0) ** 2)
    prof_single = -0.3 * ((grid + 3.0) ** 2)

    def run_block(slots, ap, an, cube_pos, cube_has_pos, u_p, u_n):
        m = len(slots)
        out = [np.zeros(m) for _ in range(4)]
        psi_solve_native(
            slots=np.asarray(slots, dtype=np.int64),
            u_pos=np.asarray(u_p, dtype=np.float64),
            u_neg=np.asarray(u_n, dtype=np.float64),
            allow_pos=np.asarray(ap, dtype=bool),
            allow_neg=np.asarray(an, dtype=bool),
            fg_ref=np.full(m, 0.5),
            fpos_ref=np.full(m, 0.25),
            fneg_ref=np.full(m, 0.25),
            kappa=0.95,
            lam=grid,
            gdna=None,
            row_logprior=None,
            cube_slot=np.arange(m, dtype=np.int64),
            cube_u=grid,
            cube_pos=np.ascontiguousarray(cube_pos, dtype=np.float64),
            cube_has_pos=np.asarray(cube_has_pos, dtype=bool),
            cube_neg=np.zeros((m, grid.size), dtype=np.float64),
            cube_has_neg=np.zeros(m, dtype=bool),
            cube_total=np.asarray(u_p, dtype=np.float64) + np.asarray(u_n, dtype=np.float64),
            cube_opportunity=np.full(m, 500.0),
            cube_rho=np.full(m, 0.05),
            n_tilt=TILT_NODES,
            out_fg=out[0],
            out_fpos=out[1],
            out_fneg=out[2],
            out_var=out[3],
            n_threads=1,
        )
        return out

    # Joint 2-slot block (slot 0 AMBIG, slot 1 single-strand) on 1 thread shares the same Scratch.
    joint = run_block(
        slots=[0, 1],
        ap=[True, True],
        an=[True, False],
        cube_pos=np.vstack([prof_ambig, prof_single]),
        cube_has_pos=[True, True],
        u_p=[100.0, 80.0],
        u_n=[100.0, 10.0],
    )
    isolated = run_block(
        slots=[0],
        ap=[True],
        an=[False],
        cube_pos=prof_single[None, :],
        cube_has_pos=[True],
        u_p=[80.0],
        u_n=[10.0],
    )
    for arr_j, arr_i in zip(joint, isolated):
        assert arr_j[1] == pytest.approx(arr_i[0], rel=0.0, abs=1e-13)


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
        [0.5],
        [0.25],
        [0.25],
        kappa=0.50,
        lam=grid,
        cube_rows=rows,
        ambig=True,
    )
    got = lse(psi[0], axis=1)
    ref, _ = _joint_reference(
        200.0, 200.0, 0.5, 0.25, 0.25, 0.50, grid, p_pos, None, 400.0, 100.0, 1.0
    )
    g_n = got - got.max()
    r_n = ref - ref.max()
    live = r_n > -30.0
    assert float(np.max(np.abs(g_n[live] - r_n[live]))) < 1e-9


def test_empty_posterior_reads_upper_lattice_endpoint():
    """An all-zero posterior (or an AMBIG slot whose delivered profile is -inf everywhere) must
    preserve the empty-CDF histogram readout at sigmoid(lam[-1]), not fall back to 0.5."""
    grid = np.linspace(-6.0, 6.0, 25)
    expected_fg = float(expit(grid[-1]))
    med = posterior_median_fg(np.zeros((1, grid.size), dtype=np.float64), grid)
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
        fg_ref=[0.5],
        fpos_ref=[0.25],
        fneg_ref=[0.25],
        cube_rows=rows,
    )
    assert float(out.gdna_frac[0]) == pytest.approx(expected_fg, rel=0.0, abs=1e-15)


def test_gk7_convergence_tracking_records_split_cap_and_width_floor():
    """gk7_integrate must converge (unconverged_rows == 0) on ultra-steep slope-1e9 cliffs and
    cubic interior peaks under GK_MAX_SPLITS, and must explicitly record unconverged_rows > 0
    both when the split cap is exhausted and when a hostile feature hits the machine-epsilon
    panel width floor."""
    # 1. Ultra-steep slope-1e9 tent peak (unstranded)
    grid_cliff = np.array([-4.0, -0.5, 0.0, 0.5, 4.0], dtype=np.float64)
    p_cliff = -1.0e9 * np.abs(grid_cliff)
    rows_cliff = cube_rows_of({0: (p_cliff, None, 400.0, 100.0, 1.0)}, grid_cliff)
    unconv_default, max_splits_default = psi_tilt_stats(
        u_pos=np.array([200.0]),
        u_neg=np.array([200.0]),
        allow_pos=np.array([True]),
        allow_neg=np.array([True]),
        fg_ref=np.array([0.5]),
        fpos_ref=np.array([0.25]),
        fneg_ref=np.array([0.25]),
        kappa=0.50,
        lam=grid_cliff,
        **rows_cliff.kernel_args(),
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
        fg_ref=np.array([0.5]),
        fpos_ref=np.array([0.25]),
        fneg_ref=np.array([0.25]),
        kappa=0.50,
        lam=grid_cliff,
        **rows_cliff.kernel_args(),
        n_tilt=TILT_NODES,
        max_splits=2,
    )
    assert unconv_capped > 0
    assert max_splits_capped == 2

    # 2. Sub-ULP hostile cliff (slope 1e18): hits the MIN_PANEL_ULP * eps width floor before
    # converging and must also increment unconverged_rows rather than stopping silently.
    p_hostile = -1.0e18 * np.abs(grid_cliff)
    rows_hostile = cube_rows_of({0: (p_hostile, None, 400.0, 100.0, 1.0)}, grid_cliff)
    unconv_floor, max_splits_floor = psi_tilt_stats(
        u_pos=np.array([200.0]),
        u_neg=np.array([200.0]),
        allow_pos=np.array([True]),
        allow_neg=np.array([True]),
        fg_ref=np.array([0.5]),
        fpos_ref=np.array([0.25]),
        fneg_ref=np.array([0.25]),
        kappa=0.50,
        lam=grid_cliff,
        **rows_hostile.kernel_args(),
        n_tilt=TILT_NODES,
        max_splits=256,
    )
    assert unconv_floor > 0
    assert max_splits_floor < 256

    # 3. Cubic interior maximum (bp = -10, bm = -2000, kappa = 1.0)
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
        fg_ref=np.array([0.5]),
        fpos_ref=np.array([0.25]),
        fneg_ref=np.array([0.25]),
        kappa=1.0,
        lam=grid_cubic,
        **rows_cubic.kernel_args(),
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


# High-precision (1e-14) frozen continuous-tilt marginal references (k_map, {k: (logm[k] - logm[k_map], w_pos[k])})
# for four seeded fuzz profiles sensitive to GK_RTOL degradation.
_FROZEN_FUZZ_REFS: dict[str, tuple[int, dict[int, tuple[float, float]]]] = {
    "fz06": (
        0,
        {
            0: (0.0, 0.55226998580488174),
            4: (-0.00049459976815313667, 0.55226906564371303),
            8: (-0.0015954073403516844, 0.55226701662494859),
            12: (-0.0040455743516769616, 0.55226245066526358),
            16: (-0.0094998774445507195, 0.55225225998673633),
            20: (-0.021645320444550364, 0.55222943357769305),
            24: (-0.048708012057872452, 0.55217787087369918),
            28: (-0.10909294002369663, 0.55205897079841826),
            32: (-0.24420617602834938, 0.55177019686501128),
            36: (-0.54813624142674477, 0.55098246900690429),
            40: (-1.2375147046234733, 0.54854463592517388),
            44: (-2.7878855807086769, 0.54128836482985265),
            47: (-5.0019988182100956, 0.52600783248976624),
            48: (-6.0166869427029557, 0.51696934794895166),
            52: (-11.514093068749061, 0.43800344108599293),
            56: (-17.954761386320257, 0.2007236144731899),
            61: (-28.044678290827051, 0.037176007362531384),
        },
    ),
    "fz11": (
        61,
        {
            0: (-18.516311606605345, 0.52457774618881126),
            6: (-18.51797833020667, 0.52461383193735833),
            13: (-18.525228883679549, 0.5247718359593434),
            20: (-18.554024340402261, 0.52541605502296695),
            26: (-18.636624602696738, 0.52741962936774622),
            33: (-18.899090283775568, 0.53554586969094065),
            40: (-19.206473205650855, 0.54904162181957905),
            46: (-19.071805797803723, 0.56726089406659208),
            53: (-11.012103790972347, 0.39110669220294442),
            60: (-0.41153010154353353, 0.80392227344260581),
            61: (0.0, 0.89191237973941373),
            66: (-8.5742014419545391, 0.9745520056493514),
            73: (-17.883209581562792, 0.587581887168516),
            80: (-17.903779965270157, 0.52218232510520113),
            86: (-17.905031316611225, 0.50670056050847001),
            93: (-17.905149133877966, 0.50165344860517591),
            100: (-17.905156307502327, 0.50040779468434771),
        },
    ),
    "fz20": (
        50,
        {
            0: (-12.581375982145914, 0.25485423387727857),
            6: (-12.581205806382204, 0.25482064262069681),
            13: (-12.580459562164833, 0.25467321911976404),
            20: (-12.577394288096894, 0.25406557192036539),
            26: (-12.567489965153616, 0.25207875601054652),
            32: (-12.525893516973476, 0.24338818773160154),
            33: (-12.507874971926583, 0.23951427304316053),
            40: (-10.59706998347702, 0.037087900045741917),
            46: (-2.9661548674730049, 0.0011695460879746981),
            50: (0.0, 0.0015897191860036199),
            53: (-0.95339399411474979, 0.0022415543938999619),
            60: (-8.2253571167350366, 0.0066575993585731661),
            66: (-12.01407162585911, 0.020259291355901127),
            73: (-13.100160195656596, 0.079766857104879851),
            80: (-12.730496082481878, 0.32209625296660011),
            86: (-11.889727864419928, 0.94872140764601709),
            93: (-25.705228417374748, 0.49701910427354951),
            100: (-25.705260732857326, 0.49926480554587749),
        },
    ),
    "fz27": (
        44,
        {
            0: (-3.2086585414637909, 0.002857517718515262),
            6: (-3.2057594762296802, 0.0028542138092443876),
            12: (-3.1961475733064191, 0.0028433118507778742),
            18: (-3.1643815984460417, 0.0028078463734790581),
            24: (-3.0605204804344268, 0.0026977034063676401),
            30: (-2.7329754045695793, 0.0024019988213980358),
            36: (-1.8207821431174551, 0.0018739498565957292),
            42: (-0.24213971678506852, 0.0014979512960735545),
            44: (0.0, 0.0014828336157875063),
            48: (-1.7344713721794704, 0.0016599008945096846),
            54: (-12.592861558340189, 0.0028215915570106694),
            60: (-25.06091255397412, 0.0070389300708437142),
            66: (-23.205173693014068, 0.98535021709780102),
            69: (-20.067048124411706, 0.9743179018978273),
            72: (-17.633660666834047, 0.9536231638641729),
            78: (-13.61980366820147, 0.84633118295695942),
            84: (-10.223739032233162, 0.49012827577376755),
            91: (-25.070833684063665, 0.074570586507750475),
        },
    ),
}


@pytest.mark.parametrize("case_name", ["fz06", "fz11", "fz20", "fz27"])
def test_fuzz_profiles_match_frozen_reference_within_1e8(case_name: str):
    """Four seeded random delivered profiles must match their frozen 1e-14 continuous-tilt
    references to < 1e-8 on both MAP-relative log marginal and tilt moment. GK_RTOL = 1e-5 holds
    them within 2.1e-9; a 100x looser GK_RTOL misses by up to 8.1e-8, so the gate catches
    tolerance degradation."""
    c = _build_seeded_fuzz_cases(seed=106, n=28)[case_name]
    lam = c["grid"]
    rows = cube_rows_of({0: (c["p_pos"], c["p_neg"], c["total"], c["opp"], c["rho"])}, lam)
    psi, _, _, tau = psi_cube(
        [c["u_pos"]],
        [c["u_neg"]],
        [True],
        [True],
        [0.5],
        [0.25],
        [0.25],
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
        sig_tau = float(10.0 ** rng.uniform(-2.0, 0.5))
        sig_tau2 = sig_tau * sig_tau
        # Place tau_hat outside [t_lo, t_hi] (as merge_half splits at x_hat), or anywhere for stress.
        t_lo = (x1 * x1 - 1.0) if left_half else (1.0 - x2 * x2)
        t_hi = (x2 * x2 - 1.0) if left_half else (1.0 - x1 * x1)
        tau_hat = float(rng.uniform(-2.0, 2.0))
        if has_strand and t_lo < tau_hat < t_hi:
            # Mirror merge_half's invariant: strand term is monotone on each knot-free segment.
            tau_hat = t_hi + 0.2 if rng.integers(2) else t_lo - 0.2
        mp = float(rng.uniform(-200.0, 200.0))
        mm = float(rng.uniform(-200.0, 200.0))
        ss = 2.0 * mp if left_half else 2.0 * mm
        sb = mm if left_half else mp

        def eval_parts(x: float) -> tuple[float, float, float]:
            x2v = x * x
            tv = (x2v - 1.0) if left_half else (1.0 - x2v)
            s_v = -0.5 * ((tv - tau_hat) ** 2) / sig_tau2 if has_strand else 0.0
            ps_v = ss * math.log(x) if ss != 0.0 else 0.0
            pb_v = sb * math.log(2.0 - x2v) if sb != 0.0 else 0.0
            return s_v, ps_v, pb_v

        Sa, psa, pba = eval_parts(x1)
        Sb, psb, pbb = eval_parts(x2)
        ub = float(
            dc_upper_bound(
                left_half, x1, x2, Sa, psa, pba, Sb, psb, pbb, ss, sb, has_strand, tau_hat, sig_tau2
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
