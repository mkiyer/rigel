"""Unit tests for Milestone 2A calibration fixes:
- Defect A: statistical spliced-flux certification & NB spliced-flux upper bound on unstranded/G3 captured slots
- Defect B: EDGE one-sided bounds do not claim composition (do not poison DensityLandscape)
- Defect C: belief-free captured-gDNA regime detection & stratified exon_arm DensityLandscape
- Defect D: density-step blur on intron->boundary faces across capture steps (preserving pure-gDNA introns)
- #83/#119/#132: focal-amplification outlier exclusion without saturation inflation & within-gene shrinkage
"""

from __future__ import annotations

import numpy as np
import pytest

from rigel.calibration.calibrate import _has_captured_gdna_regime
from rigel.calibration.capture_efficiency import fit_capture_reading
from rigel.calibration.gdna_density import BackgroundLaw
from rigel.calibration.landscape import DensityLandscape
from rigel.calibration.region_chain import BOUNDARY, REGION, RegionChain
from rigel.calibration.region_geometry import RegionGeometry, RegionStatics
from rigel.calibration.rna_presence import certified
from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_POS, RegionType
from rigel.calibration.splice_graph import FLAG_TERMINUS


def _make_chain_and_statics(
    region_types: list[RegionType],
    free_pos_r: list[bool],
    free_neg_r: list[bool],
    bflags: list[int] | None = None,
) -> tuple[RegionChain, RegionStatics]:
    """Build a single-reference alternating R B R B ... R chain and statics."""
    n_r = len(region_types)
    n_b = n_r - 1
    n_slots = n_r + n_b
    kind = np.empty(n_slots, dtype=np.int8)
    obj_idx = np.empty(n_slots, dtype=np.int64)
    left = np.full(n_slots, -1, dtype=np.int64)
    right = np.full(n_slots, -1, dtype=np.int64)
    rtype = np.zeros(n_slots, dtype=np.int8)
    fp = np.zeros(n_slots, dtype=bool)
    fn = np.zeros(n_slots, dtype=bool)
    flags = np.zeros(n_slots, dtype=np.uint16)

    for s in range(n_slots):
        if s > 0:
            left[s] = s - 1
        if s + 1 < n_slots:
            right[s] = s + 1
        if s % 2 == 0:
            r = s // 2
            kind[s] = REGION
            obj_idx[s] = r
            rtype[s] = int(region_types[r])
            fp[s] = free_pos_r[r]
            fn[s] = free_neg_r[r]
        else:
            b = s // 2
            kind[s] = BOUNDARY
            obj_idx[s] = b
            rtype[s] = int(RegionType.INTERGENIC)
            fp[s] = free_pos_r[b] and free_pos_r[b + 1]
            fn[s] = free_neg_r[b] and free_neg_r[b + 1]
            if bflags is not None:
                flags[s] = np.uint16(bflags[b])

    chain = RegionChain(
        kind=kind,
        obj_idx=obj_idx,
        left=left,
        right=right,
        n_regions_total=n_r,
        n_boundaries_total=n_b,
    )
    statics = RegionStatics(
        n_slots=n_slots,
        free_pos=fp,
        free_neg=fn,
        boundary_flags=flags,
        region_type=rtype,
    )
    return chain, statics


def _empty_geometry(n_slots: int) -> RegionGeometry:
    z2 = np.zeros((n_slots, 2), dtype=np.float64)
    return RegionGeometry(
        n_slots=n_slots,
        unspliced_count=z2.copy(),
        eff_gdna=np.full(n_slots, 200.0, dtype=np.float64),
        eff_rna=np.full(n_slots, 200.0, dtype=np.float64),
        spliced_count=z2.copy(),
        sj_count=z2.copy(),
        sj_count_lo=z2.copy(),
        sj_count_hi=z2.copy(),
        route_rate_lo=z2.copy(),
        route_rate_hi=z2.copy(),
    )


def test_certified_gates_trace_flux_and_barriers_on_unstranded_captured_slots():
    """In a captured regime without strand discrimination, trace spliced flux (<5% of scale)
    and weak/barrier exon|exon boundaries keep the no-RNA atom active, while substantial flux
    certifies the block and non-captured / stranded single-strand slots retain full block certification."""
    # Chain: IG(0) | EX(2) =[FLAG_TERMINUS, slot 3]= EX(4) | IG(6)
    chain, statics = _make_chain_and_statics(
        [RegionType.INTERGENIC, RegionType.EXON, RegionType.EXON, RegionType.INTERGENIC],
        [False, True, True, False],
        [False, False, False, False],
        bflags=[0, int(FLAG_TERMINUS), 0],
    )
    geom = _empty_geometry(chain.n_slots)
    geom.unspliced_count[2] = [500.0, 500.0]
    geom.unspliced_count[3] = [200.0, 200.0]
    geom.unspliced_count[4] = [500.0, 500.0]
    # 1 stray spliced read at exon 2's low boundary (slot 1 -> sj_count_hi certifies slot 2 directly)
    geom.sj_count_hi[1] = [1.0, 0.0]

    # Case 1: trace flux (W_J = 1 vs scale = 500 -> 0.2% < 5%)
    sj_trace = np.zeros((chain.n_slots, 4), dtype=np.float64)
    sj_trace[[2, 3, 4], 0] = 1.0
    sj_trace[[2, 3, 4], 1] = 500.0

    # Unstranded captured regime: no-RNA atom stays active on exons 2, 4 and boundary 3
    cert_cap_unstr = certified(
        chain, statics, geom, sj_flux=sj_trace, captured_regime=True, strand_live=False
    )
    assert not cert_cap_unstr[2]
    assert not cert_cap_unstr[3]
    assert not cert_cap_unstr[4]

    # Outside captured regime or on stranded single-strand slots: full block certification preserved
    cert_uncap = certified(
        chain, statics, geom, sj_flux=sj_trace, captured_regime=False, strand_live=False
    )
    assert cert_uncap[2] and cert_uncap[3] and cert_uncap[4]

    cert_stranded = certified(
        chain, statics, geom, sj_flux=sj_trace, captured_regime=True, strand_live=True
    )
    assert cert_stranded[2] and cert_stranded[3] and cert_stranded[4]

    # Case 2: substantial flux (W_J = 100 vs scale = 500 -> 20% >= 5%) certifies exons across terminus
    sj_strong = np.zeros((chain.n_slots, 4), dtype=np.float64)
    sj_strong[[2, 3, 4], 0] = 100.0
    sj_strong[[2, 3, 4], 1] = 500.0
    geom.spliced_count[3] = [30.0, 30.0]  # 60 / 400 = 15% >= 5%
    cert_strong = certified(
        chain, statics, geom, sj_flux=sj_strong, captured_regime=True, strand_live=False
    )
    assert cert_strong[2] and cert_strong[3] and cert_strong[4]


def test_has_captured_gdna_regime_detects_bimodal_locks_and_rejects_zero_dna():
    """Belief-free EXON|INTERGENIC G1 check triggers on >= 6 strongly elevated locks and stays False on 0% DNA."""
    # 8 alternating IG - EX - IG units -> 16 EXON|INTERGENIC G1 locks
    rtypes = [RegionType.INTERGENIC]
    fp = [False]
    fn = [False]
    for _ in range(8):
        rtypes.extend([RegionType.EXON, RegionType.INTERGENIC])
        fp.extend([True, False])
        fn.extend([False, False])
    chain, statics = _make_chain_and_statics(rtypes, fp, fn)
    geom = _empty_geometry(chain.n_slots)

    # Set elevated counts on EXON|INTERGENIC boundaries (all boundaries in this chain)
    is_bnd = np.asarray(chain.kind) == BOUNDARY
    geom.unspliced_count[is_bnd] = [10.0, 10.0]  # 20 reads on 200 bp = 0.10/bp vs bg = 1e-4/bp

    bg_real = BackgroundLaw(
        log_rate=float(np.log(1e-4)),
        size=20.0,
        departure=0.01,
        pooled_rate=1e-4,
        n_objects=100,
        kept=95.0,
        total_exposure=1e6,
    )
    assert _has_captured_gdna_regime(chain, statics, geom, bg_real)

    # 0% DNA: tiny background size (< 1.0) or uninformative must return False
    bg_zero = BackgroundLaw(
        log_rate=float(np.log(1e-6)),
        size=1e-5,
        departure=0.01,
        pooled_rate=1e-6,
        n_objects=100,
        kept=95.0,
        total_exposure=1e6,
    )
    assert not _has_captured_gdna_regime(chain, statics, geom, bg_zero)

    # Flat uncaptured library (counts match bg = 0.1/bp): must return False
    bg_flat = BackgroundLaw(
        log_rate=float(np.log(0.10)),
        size=50.0,
        departure=0.01,
        pooled_rate=0.10,
        n_objects=100,
        kept=95.0,
        total_exposure=1e6,
    )
    assert not _has_captured_gdna_regime(chain, statics, geom, bg_flat)


def test_landscape_exon_arm_widens_required_logodds_window():
    """Stratified DensityLandscape includes its exon_arm span when computing required_logodds_window."""
    bg = DensityLandscape(
        log_rho=np.linspace(-10.0, -5.0, 51),
        logP=np.zeros(51),
        n_train=50,
        logP_free=np.zeros(51),
    )
    ex = DensityLandscape(
        log_rho=np.linspace(-2.0, 2.0, 41),
        logP=np.zeros(41),
        n_train=50,
        logP_free=np.zeros(41),
    )
    strat = DensityLandscape(
        log_rho=bg.log_rho,
        logP=bg.logP,
        n_train=bg.n_train,
        logP_free=bg.logP_free,
        exon_arm=ex,
    )
    mass = np.array([100.0])
    eff = np.array([100.0])  # log(M/E) = 0
    assert strat.required_logodds_window(mass, eff) >= bg.required_logodds_window(mass, eff)


def test_focal_outlier_exclusion_and_within_gene_shrinkage_on_capture_reading():
    """A single focal-amplification outlier gene must not inflate saturation or mask genome-wide capture,
    low-exposure exons inside captured genes shrink toward the gene's pooled rate, and genuine missing-probe
    or empty high-exposure exons remain uncaptured (c = 1.0)."""
    rng = np.random.default_rng(42)
    sig_ig = 0
    sig_in = BIT_INTRON_POS
    sig_ex = BIT_EXON_POS

    # 30 genes separated by intergenic regions; each gene has 4 exons + 3 introns.
    # Background rate = 1e-4 / bp, captured rate = 0.10 / bp (1000x).
    sigs, k_r, S_r, obs_r, vg_r = [], [], [], [], []
    rho_bg = 1e-4
    rho_cap = 0.10
    missing_exon_idx = -1
    short_cap_exon_idx = -1
    empty_uncap_exon_idx = -1

    for g in range(30):
        sigs.append(sig_ig)
        k_r.append(float(rng.poisson(rho_bg * 5000.0)))
        S_r.append(5000.0)
        obs_r.append(k_r[-1])
        vg_r.append(0.0)

        for ex_i in range(4):
            if ex_i > 0:
                sigs.append(sig_in)
                ki = float(rng.poisson(rho_bg * 2000.0))
                k_r.append(ki)
                S_r.append(2000.0)
                obs_r.append(ki)
                vg_r.append(0.01)

            sigs.append(sig_ex)
            if g == 0 and ex_i == 1:
                # Missing probe exon: long 800 bp exon with 0 gDNA (mu_cap = 80 >> 0)
                missing_exon_idx = len(sigs) - 1
                k_r.append(0.0)
                S_r.append(800.0)
                obs_r.append(500.0)  # expressed RNA, zero gDNA
                vg_r.append(0.05)
            elif g == 1 and ex_i == 1:
                # Short low-exposure captured exon sliver: S = 5 bp (mu_cap = 0.5), k = 0.4, RNA obs = 50
                short_cap_exon_idx = len(sigs) - 1
                k_r.append(0.4)
                S_r.append(5.0)
                obs_r.append(50.0)
                vg_r.append(0.05)
            elif g == 2 and ex_i == 1:
                # Empty uncaptured exon inside strongly expressed gene (E_tot >> 3, obs = 0)
                empty_uncap_exon_idx = len(sigs) - 1
                k_r.append(0.0)
                S_r.append(20.0)
                obs_r.append(0.0)
                vg_r.append(0.0)
            elif g == 29:
                # Single focal-amplification outlier gene at 20x normal capture (2.0 / bp = 20,000x bg)
                ke = float(rng.poisson(2.0 * 800.0))
                k_r.append(ke)
                S_r.append(800.0)
                obs_r.append(ke + 500.0)
                vg_r.append(0.01)
            else:
                ke = float(rng.poisson(rho_cap * 800.0))
                k_r.append(ke)
                S_r.append(800.0)
                obs_r.append(ke + (1500.0 if g == 2 else 500.0))
                vg_r.append(0.01)

    n_r = len(sigs)
    n_b = n_r - 1
    reading = fit_capture_reading(
        np.asarray(sigs, dtype=np.uint8),
        np.asarray(k_r, dtype=np.float64),
        np.asarray(S_r, dtype=np.float64),
        np.asarray(obs_r, dtype=np.float64),
        np.asarray(vg_r, dtype=np.float64),
        np.zeros(n_b, dtype=np.float64),
        np.zeros(n_b, dtype=np.float64),
        np.zeros(n_b, dtype=np.float64),
        np.zeros(n_b, dtype=np.float64),
        ref_id=np.zeros(n_r, dtype=np.int32),
        boundary_conserved_share=np.zeros(n_b, dtype=np.float64),
    )
    assert reading.weight > 0.95
    # Saturation must stay near true 1000x (focal 20,000x amplicon excluded from inflating law)
    assert 400.0 <= reading.saturation <= 2500.0
    # Missing-probe exon stays uncaptured
    assert reading.efficiency_region[missing_exon_idx] == pytest.approx(1.0, abs=1e-6)
    # Short captured exon sliver shrinks cleanly toward ~1000x instead of collapsing to 1x
    assert reading.efficiency_region[short_cap_exon_idx] > 300.0
    # Empty uncaptured exon inside high-expression gene stays at 1.0
    assert reading.efficiency_region[empty_uncap_exon_idx] == pytest.approx(1.0, abs=1e-6)
