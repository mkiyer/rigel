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
    psi_cube,
    psi_solve,
    strand_loglik_mixture,
)
from scipy.integrate import quad
from scipy.special import expit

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
