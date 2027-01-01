"""Identifiable totals, isoform sensitivity and stopping behavior on five synthetic EM loci.

One plain VBEM step, written out here, must return the fractional counts that the EM reports.
A flat likelihood can conserve gene and gDNA counts while redistributing isoforms.
The tight-tolerance checks exercise a larger budget than the shipped settings.
"""

from __future__ import annotations

import math
from types import SimpleNamespace

import numpy as np
import pytest
from _em_harness import dense, em_partition
from scipy.special import digamma, softmax

from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator, TranscriptGeometry


def _make_partition(unit_rows: list[tuple[list[int], list[float], float]]) -> SimpleNamespace:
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
    return em_partition(
        offsets=np.array(offsets, dtype=np.int64),
        t_indices=np.array(t_idx, dtype=np.int32),
        log_liks=lls,
        coverage_weights=wts,
        count_cols=np.array(cols, dtype=np.uint8),
        gdna_excluded=np.array(g_excl, dtype=np.uint8),
        gdna_log_liks=np.array(g_ll, dtype=np.float32),
        intergenic_log_liks=np.array(ig_ll, dtype=np.float32),
    )


def _moved_by_one_step(
    part: SimpleNamespace,
    eff_lens: np.ndarray,
    counts: np.ndarray,
    gdna_count: float,
    *,
    gdna_prior: float,
    rna_prior: float,
    gdna_eff_len: float,
) -> float:
    """What one exact VBEM step changes of the reported fractional counts: the L1 distance, as a share of the locus's
    fragments. The counts are the fragments' shares at the weights the EM stopped at, so at its fixed point the step
    returns them."""
    n_t = len(eff_lens)
    log_liks = dense(part.log_liks)
    score = np.full((part.n_units, n_t + 1), -math.inf)
    for u in range(part.n_units):
        s, e = int(part.offsets[u]), int(part.offsets[u + 1])
        score[u, part.t_indices[s:e]] = log_liks[s:e]
        if not part.gdna_excluded[u]:
            score[u, n_t] = part.gdna_log_liks[u]
    seen = np.r_[counts, gdna_count]
    # RNA's pseudo-fragments are shared out as its fragments are; gDNA's are its own, where a unit can be gDNA
    alpha = np.r_[counts * (1.0 + rna_prior / counts.sum()), gdna_count]
    if np.isfinite(score[:, n_t]).any():
        alpha[n_t] += gdna_prior
    weight = digamma(alpha) - np.log(np.r_[eff_lens, gdna_eff_len])
    again = softmax(score + weight, axis=1).sum(axis=0)
    return float(np.abs(again - seen).sum() / seen.sum())


def _solve_and_audit(
    part: SimpleNamespace,
    eff_lens: np.ndarray,
    *,
    gdna_prior: float = 50.0,
    rna_prior: float = 5000.0,
    gdna_eff_len: float = 17000.0,
    iterations: int = 1000,
    tol: float = 1e-6,
) -> dict:
    n_t = len(eff_lens)
    geom = TranscriptGeometry(
        effective_lengths=eff_lens,
        effective_lengths_em=eff_lens,
        conditional_effective_lengths=eff_lens,
    )
    cfg = EMConfig(
        mode="vbem",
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
    moved = _moved_by_one_step(
        part,
        eff_lens,
        counts,
        gdna,
        gdna_prior=gdna_prior,
        rna_prior=rna_prior,
        gdna_eff_len=gdna_eff_len,
    )
    return {
        "counts": counts,
        "gdna": gdna,
        "n_iters": n_iters,
        "max_sq_iters": max_sq,
        "converged": st["squarem_stop_reason"] == "tolerance",
        "backtracks": int(st["squarem_backtrack_count"]),
        "step_max": float(st["squarem_step_scale_max"]),
        "data_ll": float(st["final_data_loglik"]),
        "fp_resid_l1": moved,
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


def _build_gb4_ba_fixture() -> tuple[SimpleNamespace, np.ndarray]:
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


def _build_gb4_ab_fixture() -> tuple[SimpleNamespace, np.ndarray, float, np.ndarray, float]:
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


def _build_rgl4_fixture() -> tuple[SimpleNamespace, np.ndarray]:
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


def _build_ifnar1_fixture() -> tuple[SimpleNamespace, np.ndarray]:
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
