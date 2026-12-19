"""Identifiable totals, isoform sensitivity and stopping behavior on five synthetic EM loci.

The fractional fixtures independently recover the Dirichlet state to check one plain VBEM
step. A flat likelihood can conserve gene and gDNA counts while redistributing isoforms.
The tight-tolerance checks exercise a larger budget than the shipped settings.
"""

from __future__ import annotations

import math
import numpy as np
import pytest
from scipy.special import digamma

from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator, TranscriptGeometry
from rigel.scored_fragments import LocusPartition

_VBEM_FLOOR = 1e-300
_EM_EPS = 1e-300


def _make_partition(unit_rows: list[tuple[list[int], list[float], float]]) -> LocusPartition:
    offsets = [0]
    t_idx: list[int] = []
    lls: list[float] = []
    wts: list[float] = []
    cols: list[int] = []
    g_excl: list[int] = []
    g_ll: list[float] = []
    ig_ll: list[float] = []
    for ts, l_vals, gval in unit_rows:
        t_idx.extend(ts)
        lls.extend(l_vals)
        wts.extend([1.0] * len(ts))
        cols.extend([0] * len(ts))
        offsets.append(len(t_idx))
        if math.isfinite(gval):
            g_excl.append(0)
            g_ll.append(gval)
        else:
            g_excl.append(1)
            g_ll.append(-math.inf)
        ig_ll.append(-math.inf)
    n_u = len(unit_rows)
    return LocusPartition(
        locus_id=0,
        offsets=np.array(offsets, dtype=np.int64),
        t_indices=np.array(t_idx, dtype=np.int32),
        log_liks=np.array(lls, dtype=np.float32),
        coverage_weights=np.array(wts, dtype=np.float32),
        count_cols=np.array(cols, dtype=np.uint8),
        gdna_excluded=np.array(g_excl, dtype=np.uint8),
        gdna_log_liks=np.array(g_ll, dtype=np.float32),
        intergenic_log_liks=np.array(ig_ll, dtype=np.float32),
        frag_ids=np.arange(n_u, dtype=np.int64),
        frag_class=np.zeros(n_u, dtype=np.int8),
        n_units=n_u,
        n_candidates=len(t_idx),
    )


def _exact_vbem_fp_residual(
    part: LocusPartition,
    eff_lens: np.ndarray,
    counts: np.ndarray,
    gdna_count: float,
    *,
    gdna_prior: float,
    rna_prior: float,
    gdna_eff_len: float,
) -> tuple[float, float]:
    """Recover exact C++ converged VBEM state alpha* from fractional counts and return
    (vbem_fp_resid_l1, count_fit_l1).

    AbundanceEstimator assigns fractional counts via MAP log-weights log(theta*) - log(L) at
    the converged Dirichlet share theta* = alpha* / sum(alpha*). Because the log-partition
    function of the ambiguous E-step rows is strictly convex on the connected locus support,
    damped Newton on its dual uniquely recovers log(theta*) to machine precision (~1e-15), even
    along a flat likelihood ridge. Scaling by the exact grouped-prior mass
    alpha_sum = N_valid + P_gdna + P_rna reconstructs alpha* and evaluates one exact VBEM step.
    """
    n_t = len(eff_lens)
    n_c = n_t + 1
    log_eff = np.empty(n_c, dtype=np.float64)
    log_eff[:n_t] = np.where(eff_lens > 0, np.log(np.maximum(eff_lens, _EM_EPS)), math.inf)
    log_eff[n_t] = math.log(gdna_eff_len) if gdna_eff_len > 0 else math.inf

    off = part.offsets
    ti = part.t_indices
    ll = part.log_liks
    ge = part.gdna_excluded
    gll = part.gdna_log_liks
    unamb = np.zeros(n_c, dtype=np.float64)
    row_counts: dict[bytes, tuple[np.ndarray, float]] = {}
    has_g = False
    for u in range(part.n_units):
        s, e = int(off[u]), int(off[u + 1])
        g_ok = (ge[u] == 0) and math.isfinite(float(gll[u]))
        if g_ok:
            has_g = True
        k_cand = (e - s) + (1 if g_ok else 0)
        if k_cand == 0:
            continue
        if k_cand == 1:
            if e - s == 1:
                unamb[int(ti[s])] += 1.0
            else:
                unamb[n_t] += 1.0
            continue
        row = np.full(n_c, -math.inf, dtype=np.float64)
        row[ti[s:e]] = ll[s:e].astype(np.float64)
        if g_ok:
            row[n_t] = float(gll[u])
        key = row.tobytes()
        if key in row_counts:
            row_counts[key] = (row_counts[key][0], row_counts[key][1] + 1.0)
        else:
            row_counts[key] = (row, 1.0)

    if not row_counts:
        return 0.0, 0.0
    LL = np.vstack([v[0] for v in row_counts.values()])
    RU = np.array([v[1] for v in row_counts.values()], dtype=np.float64)

    tot_counts = np.concatenate([counts, [gdna_count]])
    amb_target = np.maximum(tot_counts - unamb, 0.0)
    in_amb = np.any(np.isfinite(LL), axis=0)
    live_all = tot_counts > 0.0
    live_amb = live_all & in_amb
    idx_amb = np.flatnonzero(live_amb)
    k_a = len(idx_amb)

    A = LL[:, idx_amb] - log_eff[None, idx_amb]
    row_ok = np.any(np.isfinite(A), axis=1)
    A_ok = A[row_ok]
    RU_ok = RU[row_ok]
    t_vec = amb_target[idx_amb]

    z0 = np.log(np.maximum(tot_counts[idx_amb], 1e-300))
    z_f = (z0 - z0[0])[1:].copy() if k_a > 1 else np.zeros(0, dtype=np.float64)

    def obj_grad_hess(z_free: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        z = np.empty(k_a, dtype=np.float64)
        z[0] = 0.0
        z[1:] = z_free
        V = A_ok + z[None, :]
        mx = np.max(V, axis=1)
        ex = np.exp(V - mx[:, None])
        rs = ex.sum(axis=1)
        val = float(np.dot(RU_ok, mx + np.log(rs)) - np.dot(t_vec, z))
        P = ex / rs[:, None]
        wP = P * RU_ok[:, None]
        grad = (wP.sum(axis=0) - t_vec)[1:]
        H = (np.diag(wP.sum(axis=0)) - P.T @ wP)[1:, 1:]
        return val, grad, H

    if k_a > 1:
        val, g, H = obj_grad_hess(z_f)
        for _ in range(60):
            gnorm = float(np.max(np.abs(g)))
            if gnorm < 1e-12:
                break
            reg = 1e-14 * max(float(np.max(np.diag(H))), 1.0)
            step = -np.linalg.solve(H + reg * np.eye(k_a - 1), g)
            slope = float(np.dot(g, step))
            if slope >= 0.0:
                step = -g / max(gnorm, 1.0)
                slope = float(np.dot(g, step))
            alpha_ls = 1.0
            while alpha_ls > 1e-12:
                nv, ng, nH = obj_grad_hess(z_f + alpha_ls * step)
                if math.isfinite(nv) and nv <= val + 1e-4 * alpha_ls * slope:
                    z_f, val, g, H = z_f + alpha_ls * step, nv, ng, nH
                    break
                alpha_ls *= 0.5
            else:
                break

    rna_obs = float(tot_counts[:n_t].sum())
    n_valid = float(tot_counts.sum())
    alpha_sum = n_valid + (gdna_prior if has_g else 0.0) + (rna_prior if rna_obs > _EM_EPS else 0.0)

    theta = np.zeros(n_c, dtype=np.float64)
    for c in np.flatnonzero(live_all & (~live_amb)):
        if c == n_t:
            theta[c] = (unamb[c] + (gdna_prior if has_g else 0.0)) / alpha_sum
        else:
            theta[c] = (unamb[c] * (rna_obs + rna_prior) / rna_obs) / alpha_sum
    rem_mass = max(1.0 - float(theta.sum()), 0.0)
    if k_a > 0:
        z_full = np.empty(k_a, dtype=np.float64)
        z_full[0] = 0.0
        z_full[1:] = z_f
        z_full -= np.max(z_full)
        p_amb = np.exp(z_full)
        p_amb /= float(p_amb.sum())
        theta[idx_amb] = p_amb * rem_mass

    # Verify recovered theta* reproduces MAP-assigned fractional counts
    live = theta > 0.0
    lw_map = np.full(n_c, -math.inf, dtype=np.float64)
    lw_map[live] = np.log(theta[live]) - log_eff[live]
    Vm = LL + lw_map[None, :]
    mxm = np.max(Vm, axis=1)
    okm = np.isfinite(mxm)
    exm = np.exp(Vm[okm] - mxm[okm, None])
    pred_tot = unamb + (RU[okm] / exm.sum(axis=1)) @ exm
    count_fit_l1 = float(np.sum(np.abs(pred_tot - tot_counts)))

    # Reconstruct exact alpha* and evaluate ONE true VBEM step
    alpha0 = np.where(live, np.maximum(theta * alpha_sum, _VBEM_FLOOR), _VBEM_FLOOR)
    lv0 = alpha0 > _VBEM_FLOOR
    asum0 = float(alpha0[lv0].sum())
    lw_vb = np.full(n_c, -math.inf, dtype=np.float64)
    lw_vb[lv0] = digamma(alpha0[lv0]) - float(digamma(max(asum0, _EM_EPS))) - log_eff[lv0]
    Vv = LL + lw_vb[None, :]
    mxv = np.max(Vv, axis=1)
    okv = np.isfinite(mxv)
    exv = np.exp(Vv[okv] - mxv[okv, None])
    raw1 = unamb + (RU[okv] / exv.sum(axis=1)) @ exv

    alpha1 = np.full(n_c, _VBEM_FLOOR, dtype=np.float64)
    if has_g:
        alpha1[n_t] = max(float(raw1[n_t]), 0.0) + gdna_prior
    rsum1 = float(np.maximum(raw1[:n_t], 0.0).sum())
    if rsum1 > _EM_EPS:
        alpha1[:n_t] = np.maximum(raw1[:n_t], 0.0) * ((rsum1 + rna_prior) / rsum1)
    alpha1 = np.maximum(alpha1, _VBEM_FLOOR)

    th0 = np.where(alpha0 > _VBEM_FLOOR, alpha0, 0.0)
    th1 = np.where(alpha1 > _VBEM_FLOOR, alpha1, 0.0)
    th0 /= max(float(th0.sum()), _EM_EPS)
    th1 /= max(float(th1.sum()), _EM_EPS)
    return float(np.sum(np.abs(th1 - th0))), count_fit_l1


def _solve_and_audit(
    part: LocusPartition,
    eff_lens: np.ndarray,
    *,
    gdna_prior: float = 50.0,
    rna_prior: float = 5000.0,
    gdna_eff_len: float = 17000.0,
    iterations: int = 1000,
    tol: float = 1e-6,
    mode: str = "vbem",
) -> dict:
    n_t = len(eff_lens)
    geom = TranscriptGeometry(effective_lengths=eff_lens, effective_lengths_em=eff_lens)
    cfg = EMConfig(
        mode=mode,
        iterations=iterations,
        convergence_delta=tol,
        assignment_mode="fractional",
        n_threads=1,
    )
    est = AbundanceEstimator(n_t, em_config=cfg, geometry=geom)
    _, _, gdna_arr = est.run_batch_locus_em_partitioned(
        [part],
        [np.arange(n_t, dtype=np.int32)],
        np.array([gdna_prior], dtype=np.float64),
        rna_prior_count=np.array([rna_prior], dtype=np.float64),
        gdna_eff_len=np.array([gdna_eff_len], dtype=np.float64),
        emit_locus_stats=True,
    )
    counts = est.t_counts.sum(axis=1)
    gdna = float(gdna_arr[0])
    st = est.locus_stats[0]
    max_sq = max(iterations // 3, 1)
    n_iters = int(st["squarem_iterations"])
    within_tolerance = st["squarem_final_delta"] < tol and st["squarem_incoming_residual"] < tol
    assert st["squarem_stop_reason"] == ("tolerance" if within_tolerance else "iteration_limit")
    if st["squarem_stop_reason"] == "iteration_limit":
        assert n_iters == max_sq
    assert math.isfinite(st["em_fixed_point_residual"])
    fp_resid, count_fit = _exact_vbem_fp_residual(
        part,
        eff_lens,
        counts,
        gdna,
        gdna_prior=gdna_prior,
        rna_prior=rna_prior,
        gdna_eff_len=gdna_eff_len,
    )
    assert count_fit < 1e-7, f"Dual theta* recovery fit failed: {count_fit}"
    return {
        "counts": counts,
        "gdna": gdna,
        "n_iters": n_iters,
        "max_sq_iters": max_sq,
        "converged": st["squarem_stop_reason"] == "tolerance",
        "backtracks": int(st["squarem_backtrack_count"]),
        "step_max": float(st["squarem_step_scale_max"]),
        "data_ll": float(st["final_data_loglik"]),
        "fp_resid_l1": fp_resid,
        "dual_count_fit_l1": count_fit,
    }


def _perturbations(base_eff: np.ndarray) -> dict[str, np.ndarray]:
    return {
        "plus_1ulp": np.nextafter(base_eff, np.inf),
        "minus_1ulp": np.nextafter(base_eff, -np.inf),
        "rand_1e-15_s0": base_eff
        * (1.0 + np.random.default_rng(7).uniform(-1e-15, 1e-15, size=len(base_eff))),
        "rand_1e-15_s1": base_eff
        * (1.0 + np.random.default_rng(19).uniform(-1e-15, 1e-15, size=len(base_eff))),
    }


def _build_gb4_ba_fixture() -> tuple[LocusPartition, np.ndarray]:
    """gB4_capcluster_ba archetype: T1..T10 (1-10 bp 3' ends, equal truth) + U."""
    n_t = 11
    all_t = list(range(n_t))
    zeros_all = [0.0] * n_t
    rows: list[tuple[list[int], list[float], float]] = []
    rows.extend([(all_t, zeros_all, -1.5)] * 7000)
    rows.extend([(all_t, zeros_all, -math.inf)] * 1000)
    rows.extend([([10], [0.0], -1.5)] * 500)
    for k, cnt in enumerate([45, 16, 12, 8, 6, 5, 4, 3, 2], start=1):
        ts = list(range(k - 1, n_t))
        lls = [-2.302585] + [0.0] * (n_t - k)
        rows.extend([(ts, lls, -math.inf)] * cnt)
    rows.extend([(all_t, [-4.6] * n_t, 0.0)] * 100)
    eff = np.array(
        [1897.1, 1907.1, 1909.1, 1911.1, 1912.1, 1913.1, 1914.1, 1915.1, 1917.1, 1918.1, 2771.1],
        dtype=np.float64,
    )
    return _make_partition(rows), eff


def _build_gb4_ab_fixture() -> tuple[LocusPartition, np.ndarray, float, np.ndarray, float]:
    """gB4_capcluster_ab archetype: U >> T1..T10 (93% truth on U), comparing CNV-distorted vs balanced L_em."""
    n_t = 11
    all_t = list(range(n_t))
    zeros_all = [0.0] * n_t
    rows: list[tuple[list[int], list[float], float]] = []
    # Shared exons 1-2 + proximal exon 3 (~68% of U's fragments + all T1..T10 fragments)
    rows.extend([(all_t, zeros_all, -1.5)] * 6000)
    rows.extend([(all_t, zeros_all, -math.inf)] * 1200)
    # Distal 853 bp unique to U (~30% of U's fragments)
    rows.extend([([10], [0.0], -1.5)] * 2600)
    # Small overhang evidence supporting T2..T10 + U over T1
    for k, cnt in enumerate([45, 16, 12, 8, 6, 5, 4, 3, 2], start=1):
        ts = list(range(k - 1, n_t))
        lls = [-2.302585] + [0.0] * (n_t - k)
        rows.extend([(ts, lls, -math.inf)] * cnt)
    rows.extend([(all_t, [-4.6] * n_t, 0.0)] * 100)
    plain = np.array(
        [1897.3, 1907.3, 1909.3, 1911.3, 1912.3, 1913.3, 1914.3, 1915.3, 1917.3, 1918.3, 2771.3],
        dtype=np.float64,
    )
    # CNV-distorted factors & capture-scaled gDNA length observed on cnv/g05_on (fac_U / fac_T1 = 1.615x)
    cnv_fac = np.array(
        [311.0, 325.9, 328.8, 331.7, 333.2, 334.6, 336.0, 337.4, 340.2, 341.6, 502.2]
    )
    bal_fac = np.array([1000.0] * 10 + [1006.6])
    cnv_gdna_len = 1.406e6
    bal_gdna_len = 2.800e6
    return _make_partition(rows), plain * cnv_fac, cnv_gdna_len, plain * bal_fac, bal_gdna_len


def _build_rgl4_fixture() -> tuple[LocusPartition, np.ndarray]:
    """RGL4 archetype (10 isoforms: nested 5'-ends + clustered 3'-ends 3-5 bp apart, after ENSG00000159496.15)."""
    n_t = 10
    rows: list[tuple[list[int], list[float], float]] = []
    # Shared core exons across long isoforms 0..7
    rows.extend([(list(range(8)), [0.0] * 8, -2.0)] * 2500)
    # 3' cluster (isoforms 0, 1, 3, 4, 7, 8 share distal 3' UTR within 8 bp)
    c3 = [0, 1, 3, 4, 7, 8]
    rows.extend([(c3, [0.0] * len(c3), -2.0)] * 1800)
    # Tiny 3-5 bp 3'-end overhang steps separating 4 -> 3 -> {0,1,7,8}
    rows.extend([([0, 1, 3, 4, 7, 8], [0.0, 0.0, 0.0, -2.302585, 0.0, 0.0], -math.inf)] * 12)
    rows.extend([([0, 1, 3, 7, 8], [0.0, 0.0, -2.302585, 0.0, 0.0], -math.inf)] * 9)
    # 5' cluster (isoforms 0, 1 differ by 6 bp at 5' end; 2, 3 share 5' end; 5, 6, 7 share 5' end)
    rows.extend([([0, 1], [0.0, 0.0], -math.inf)] * 600)
    rows.extend([([0, 1], [0.0, -2.302585], -math.inf)] * 8)
    rows.extend([([2, 3], [0.0, 0.0], -math.inf)] * 450)
    rows.extend([([5, 6, 7], [0.0, 0.0, 0.0], -math.inf)] * 700)
    rows.extend([([5, 6], [0.0, 0.0], -math.inf)] * 180)
    # Short isoforms 8, 9 with distinct evidence
    rows.extend([([8], [0.0], -math.inf)] * 120)
    rows.extend([([9], [0.0], -math.inf)] * 90)
    rows.extend([(list(range(n_t)), [-4.6] * n_t, 0.0)] * 120)
    eff = (
        np.array([3550.0, 2200.0, 2420.0, 2790.0, 2500.0, 2110.0, 2430.0, 2475.0, 560.0, 210.0])
        * 750.0
    )
    return _make_partition(rows), eff


def _build_ifnar1_fixture() -> tuple[LocusPartition, np.ndarray]:
    """IFNAR1 archetype (16 isoforms: clustered 5'-ends 3-7 bp apart + shared 3' UTR, after ENSG00000142166.15)."""
    n_t = 16
    rows: list[tuple[list[int], list[float], float]] = []
    # Main long cluster 0..11 sharing 3' UTR & core internal exons
    long_c = list(range(12))
    rows.extend([(long_c, [0.0] * 12, -2.0)] * 4500)
    rows.extend([(long_c, [0.0] * 12, -math.inf)] * 1200)
    # Staggered 3-7 bp 5'-end overhangs across 0..7
    for k, cnt in enumerate([30, 18, 14, 11, 9, 7, 5], start=1):
        ts = list(range(k - 1, 12))
        lls = [-2.302585] + [0.0] * (12 - k)
        rows.extend([(ts, lls, -math.inf)] * cnt)
    # Alternative internal splice subsets (partial identifiability)
    rows.extend([([0, 1, 2, 8, 9], [0.0] * 5, -math.inf)] * 420)
    rows.extend([([3, 4, 5, 10, 11], [0.0] * 5, -math.inf)] * 380)
    rows.extend([([6, 7, 12, 13], [0.0] * 4, -math.inf)] * 310)
    # Shorter distinct isoforms 12..15
    rows.extend([([12], [0.0], -math.inf)] * 200)
    rows.extend([([13], [0.0], -math.inf)] * 160)
    rows.extend([([14], [0.0], -math.inf)] * 250)
    rows.extend([([15], [0.0], -math.inf)] * 140)
    rows.extend([(list(range(n_t)), [-4.6] * n_t, 0.0)] * 150)
    eff = (
        np.array(
            [
                5950.0,
                5810.0,
                5450.0,
                5690.0,
                5640.0,
                5780.0,
                5450.0,
                5550.0,
                5720.0,
                5850.0,
                5240.0,
                5630.0,
                3220.0,
                3260.0,
                1910.0,
                1430.0,
            ]
        )
        * 750.0
    )
    return _make_partition(rows), eff


def test_identifiable_locus_ulp_invariant():
    """Well-conditioned 3-isoform locus converges early and is invariant to 1e-15 jitter."""
    rows = (
        [([0, 1, 2], [0.0, 0.0, 0.0], -2.0)] * 1000
        + [([0], [0.0], -math.inf)] * 500
        + [([1], [0.0], -math.inf)] * 600
        + [([2], [0.0], -math.inf)] * 700
        + [([0, 1, 2], [-4.6, -4.6, -4.6], 0.0)] * 100
    )
    part = _make_partition(rows)
    base_eff = np.array([1500.0, 2000.0, 2500.0], dtype=np.float64)
    base = _solve_and_audit(part, base_eff, iterations=1000, tol=1e-6)
    assert base["converged"] and base["n_iters"] < 50
    # Reaching the budget and meeting tolerance on the final step can coincide.
    exact = _solve_and_audit(part, base_eff, iterations=3 * base["n_iters"], tol=1e-6)
    assert exact["converged"] and exact["n_iters"] == exact["max_sq_iters"]
    truncated = _solve_and_audit(part, base_eff, iterations=3, tol=1e-12)
    assert not truncated["converged"] and truncated["n_iters"] == 1
    assert base["fp_resid_l1"] < 1e-6
    for pname, peff in _perturbations(base_eff).items():
        r = _solve_and_audit(part, peff, iterations=1000, tol=1e-6)
        assert r["converged"] and r["n_iters"] < 50, pname
        assert np.sum(np.abs(r["counts"] - base["counts"])) < 1e-5, pname
        assert abs(r["gdna"] - base["gdna"]) < 1e-5, pname
        assert abs(r["data_ll"] - base["data_ll"]) < 1e-9, pname
        assert r["fp_resid_l1"] < 1e-6, pname


def test_gb4_capcluster_ba_flat_ridge_invariants_and_convergence():
    """gB4_capcluster_ba archetype: flat ridge conserves identifiable invariants & converges at tol=1e-12."""
    part, base_eff = _build_gb4_ba_fixture()
    base_1k = _solve_and_audit(part, base_eff, iterations=1000, tol=1e-6)
    base_tight = _solve_and_audit(part, base_eff, iterations=120000, tol=1e-12)
    assert base_tight["converged"], (
        f"tight base hit cap {base_tight['n_iters']}/{base_tight['max_sq_iters']}"
    )
    assert base_tight["fp_resid_l1"] < 1e-10

    for pname, peff in _perturbations(base_eff).items():
        r1k = _solve_and_audit(part, peff, iterations=1000, tol=1e-6)
        assert abs(r1k["counts"].sum() - base_1k["counts"].sum()) < 1.0, pname
        assert abs(r1k["counts"][10] - base_1k["counts"][10]) < 1.0, pname
        assert abs(r1k["gdna"] - base_1k["gdna"]) < 1.0, pname
        assert abs(r1k["data_ll"] - base_1k["data_ll"]) < 1.0, pname

        rt = _solve_and_audit(part, peff, iterations=120000, tol=1e-12)
        assert rt["converged"], f"{pname} tight hit cap {rt['n_iters']}/{rt['max_sq_iters']}"
        assert rt["fp_resid_l1"] < 1e-10, pname
        assert np.sum(np.abs(rt["counts"] - base_tight["counts"])) < 1.0, pname
        assert abs(rt["data_ll"] - base_tight["data_ll"]) < 1e-5, pname


def test_gb4_capcluster_ab_converges_cleanly_and_separates_lem_distortion():
    """gB4_capcluster_ab archetype:
    - Under CNV-distorted L_em (1.61x), EM converges quickly (<= 60 iters), ULP-invariant, fp_resid < 1e-6,
      and shifts thousands of fragments from U onto T1 purely due to the distorted L_em ratio.
    - Under balanced L_em (1.007x), the exact same EM accurately assigns > 80% of fragments to U.
    """
    part, cnv_eff, cnv_gl, bal_eff, bal_gl = _build_gb4_ab_fixture()
    # (a) CNV-distorted L_em: clean fast convergence, zero ULP sensitivity
    base_cnv = _solve_and_audit(part, cnv_eff, gdna_eff_len=cnv_gl, iterations=1000, tol=1e-6)
    assert base_cnv["converged"] and base_cnv["n_iters"] <= 60
    assert base_cnv["fp_resid_l1"] < 1e-6
    assert base_cnv["counts"][0] > 3000.0 and base_cnv["counts"][10] > 3000.0
    for pname, peff in _perturbations(cnv_eff).items():
        r = _solve_and_audit(part, peff, gdna_eff_len=cnv_gl, iterations=1000, tol=1e-6)
        assert r["converged"] and r["n_iters"] <= 60, pname
        assert np.sum(np.abs(r["counts"] - base_cnv["counts"])) < 1e-4, pname
        assert r["fp_resid_l1"] < 1e-6, pname

    # (b) Balanced L_em: EM recovers U dominance (> 80% of gene total; theoretical MLE ~82.9%) cleanly
    base_bal = _solve_and_audit(part, bal_eff, gdna_eff_len=bal_gl, iterations=1000, tol=1e-6)
    assert base_bal["counts"][10] / base_bal["counts"].sum() > 0.80
    # And confirm CNV distortion (1.61x) is what shifted mass from U to T1:
    assert base_cnv["counts"][0] > base_bal["counts"][0] + 3000.0


@pytest.mark.parametrize(
    "name,builder", [("RGL4", _build_rgl4_fixture), ("IFNAR1", _build_ifnar1_fixture)]
)
def test_human_cluster_loci_conserve_gene_totals_and_converge_tight(name, builder):
    """RGL4 & IFNAR1 archetypes: gene & gDNA totals conserved at shipped 1k/1e-6; unique fixed point at tol=1e-12."""
    part, base_eff = builder()
    base_1k = _solve_and_audit(
        part, base_eff, iterations=1000, tol=1e-6, gdna_eff_len=25000.0 * 750.0
    )
    base_tight = _solve_and_audit(
        part, base_eff, iterations=120000, tol=1e-12, gdna_eff_len=25000.0 * 750.0
    )
    assert base_tight["converged"], (
        f"{name} tight base hit cap {base_tight['n_iters']}/{base_tight['max_sq_iters']}"
    )
    assert base_tight["fp_resid_l1"] < 1e-10, f"{name} fp_resid={base_tight['fp_resid_l1']}"

    for pname, peff in _perturbations(base_eff).items():
        r1k = _solve_and_audit(part, peff, iterations=1000, tol=1e-6, gdna_eff_len=25000.0 * 750.0)
        assert abs(r1k["counts"].sum() - base_1k["counts"].sum()) < 2.0, f"{name}/{pname}"
        assert abs(r1k["gdna"] - base_1k["gdna"]) < 2.0, f"{name}/{pname}"

        rt = _solve_and_audit(
            part, peff, iterations=120000, tol=1e-12, gdna_eff_len=25000.0 * 750.0
        )
        assert rt["converged"], f"{name}/{pname} tight hit cap {rt['n_iters']}/{rt['max_sq_iters']}"
        assert rt["fp_resid_l1"] < 1e-10, f"{name}/{pname} fp={rt['fp_resid_l1']}"
        assert np.sum(np.abs(rt["counts"] - base_tight["counts"])) < 1e-2, f"{name}/{pname}"
        assert abs(rt["data_ll"] - base_tight["data_ll"]) < 1e-5, f"{name}/{pname}"
