"""gDNA's density scale on each reference (``calibration.local_gdna``), from the fit to the counts of a merged locus."""

from __future__ import annotations

import json
import logging
import math
from types import SimpleNamespace

import numpy as np
import pysam
import pytest

from rigel.calibration.capture_eff_length import GdnaPlaceWeights
from rigel.calibration.local_gdna import fit_reference_gdna_scales, scaled_gdna_calibration
from rigel.calibration.priors import assemble_priors
from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.index import TranscriptIndex
from rigel.locus import Locus, MultiLocus
from rigel.pipeline import run_pipeline
from rigel.quant_writer import write_quant_outputs


def _mock_calibration(
    ref_ids: list[int],
    k_reg: list[float],
    w_reg: list[float],
    *,
    c_reg: list[float] | None = None,
    k_bnd: list[float] | None = None,
    w_bnd: list[float] | None = None,
    c_bnd: list[float] | None = None,
):
    ref_id = np.asarray(ref_ids, dtype=np.int32)
    n_reg = int(ref_id.size)
    n_refs = int(ref_id.max()) + 1 if n_reg else 0
    n_bnd = int(np.sum(ref_id[:-1] == ref_id[1:])) if n_reg > 1 else 0

    starts = np.arange(n_reg, dtype=np.int64) * 1000
    ends = starts + 1000
    ref_offsets = np.zeros(n_refs + 1, dtype=np.int64)
    for r in range(n_refs):
        ref_offsets[r + 1] = ref_offsets[r] + int(np.sum(ref_id == r))

    ra = SimpleNamespace(
        n_refs=n_refs,
        n_regions=n_reg,
        n_boundaries=n_bnd,
        ref_id=ref_id,
        start=starts,
        end=ends,
        ref_offsets=ref_offsets,
    )
    c_r = np.ones(n_reg, dtype=np.float64) if c_reg is None else np.asarray(c_reg, dtype=np.float64)
    c_b = np.ones(n_bnd, dtype=np.float64) if c_bnd is None else np.asarray(c_bnd, dtype=np.float64)
    k_b = (
        np.zeros(n_bnd, dtype=np.float64) if k_bnd is None else np.asarray(k_bnd, dtype=np.float64)
    )
    w_b = (
        np.zeros(n_bnd, dtype=np.float64) if w_bnd is None else np.asarray(w_bnd, dtype=np.float64)
    )
    cal = SimpleNamespace(
        n_regions=n_reg,
        n_boundaries=n_bnd,
        count_gdna_region=np.asarray(k_reg, dtype=np.float64),
        gdna_region_eff_len=np.asarray(w_reg, dtype=np.float64),
        gdna_capture_efficiency_region=c_r,
        count_gdna_boundary=k_b,
        boundary_mass_per_crossing=np.ones(n_bnd, dtype=np.float64),
        gdna_boundary_conserved_len=w_b,
        gdna_capture_efficiency_boundary=c_b,
        region_conserved_mass=np.asarray(k_reg, dtype=np.float64),
        boundary_conserved_mass=k_b,
        sj_conserved_mass=np.zeros(0, dtype=np.float64),
        sj_eff_len=None,
        sj_src_region=np.zeros(0, dtype=np.int64),
        sj_dst_region=np.zeros(0, dtype=np.int64),
        gdna_capture_weight=0.0,
    )
    return cal, ra


def test_single_reference_exact_invariance():
    cal, ra = _mock_calibration([0, 0, 0], [10.0, 20.0, 30.0], [1e4, 1e4, 1e4])
    scales = fit_reference_gdna_scales(cal, ra)
    assert not scales.active
    assert math.isinf(scales.alpha)
    assert np.array_equal(scales.s_ref, np.ones(1, dtype=np.float64))
    assert np.array_equal(scales.s_region, np.ones(3, dtype=np.float64))
    assert np.array_equal(scales.s_boundary, np.ones(2, dtype=np.float64))
    assert scaled_gdna_calibration(cal, scales) is cal


def test_uniform_multi_reference_exact_invariance():
    cal, ra = _mock_calibration(
        [0, 0, 1, 1, 2, 2, 3, 3],
        [50.0] * 8,
        [1e5] * 8,
    )
    scales = fit_reference_gdna_scales(cal, ra)
    assert not scales.active
    assert math.isinf(scales.alpha)
    assert np.array_equal(scales.s_ref, np.ones(4, dtype=np.float64))
    assert scaled_gdna_calibration(cal, scales) is cal


def test_poisson_noise_alone_moves_the_scales_little_or_not_at_all():
    """Counts drawn at one true density are not always exactly uniform: in part of the draws their noise alone favours a
    finite dispersion, and then the scales stay within that noise."""
    rng = np.random.default_rng(7)
    w = np.linspace(2e6, 1e7, 24)
    active = 0
    for _ in range(200):
        k = rng.poisson(1e-4 * w).astype(float)
        cal, ra = _mock_calibration(list(range(24)), k.tolist(), w.tolist())
        scales = fit_reference_gdna_scales(cal, ra)
        raw = np.log(k / w / (k.sum() / w.sum()))
        active += scales.active
        assert np.ptp(np.log(scales.s_ref)) < np.ptp(raw)
    assert 0 < active < 200


def test_zero_opportunity_and_empty_contigs_are_safe():
    # chr0, chr1 uniform; chr2 is 200x; chr3 has zero opportunity (masked/empty contig)
    cal, ra = _mock_calibration(
        [0, 1, 2, 3],
        [1000.0, 1000.0, 2000.0, 0.0],
        [1e6, 1e6, 1e4, 0.0],
    )
    scales = fit_reference_gdna_scales(cal, ra)
    assert scales.active
    assert np.all(np.isfinite(scales.s_ref))
    assert np.all(scales.s_ref > 0.0)
    assert scales.s_ref[3] == 1.0
    assert scales.s_ref[2] > 100.0 * scales.s_ref[0]


def test_chrm_500x_recovery_and_extreme_spike_in_anchoring():
    # 22 nuclear autosomes (100 Mb each, 100k gDNA) + 1 chrM (16.5 kb, 8,250 gDNA = 500x)
    n_auto = 22
    ref_ids = list(range(n_auto)) + [n_auto]
    k_reg = [100_000.0] * n_auto + [8_250.0]
    w_reg = [1e8] * n_auto + [16_500.0]
    cal, ra = _mock_calibration(ref_ids, k_reg, w_reg)
    scales = fit_reference_gdna_scales(cal, ra)
    assert scales.active
    assert 0.99 <= scales.s_ref[0] <= 1.01
    assert 450.0 <= scales.s_ref[n_auto] <= 550.0

    # Extreme spike-in: 1 tiny plasmid holds 99.99% of ALL gDNA reads (10^8 vs 10^3 per nuclear chr).
    # Opportunity-weighted median anchoring must keep nuclear autosomes at s ~ 1.0 so log(s) never
    # drops below the scorer's pruning margin.
    k_extreme = [1_000.0] * n_auto + [1e8]
    w_extreme = [1e8] * n_auto + [1e4]
    cal_e, ra_e = _mock_calibration(ref_ids, k_extreme, w_extreme)
    scales_e = fit_reference_gdna_scales(cal_e, ra_e)
    assert scales_e.active
    assert 0.95 <= scales_e.s_ref[0] <= 1.05
    assert scales_e.s_ref[n_auto] > 1e8


def test_exact_gdna_mass_conservation_in_priors_and_place_weights():
    # Two references merged into one MultiLocus: ref 0 (1x, c=2.0) and ref 1 (100x, c=1.0)
    cal, ra = _mock_calibration(
        [0, 0, 1, 1],
        [100.0, 100.0, 10_000.0, 10_000.0],
        [1e5, 1e5, 1e5, 1e5],
        c_reg=[2.0, 2.0, 1.0, 1.0],
        w_bnd=[100.0, 100.0],
        c_bnd=[2.0, 1.0],
    )
    scales = fit_reference_gdna_scales(cal, ra)
    assert scales.active
    gcal = scaled_gdna_calibration(cal, scales)
    # Build one multi-ref locus spanning both references
    ml = MultiLocus(
        multi_locus_id=0,
        loci=[
            Locus(ref="chr0", ref_id=0, start=0, end=2000),
            Locus(ref="chr1", ref_id=1, start=2000, end=4000),
        ],
        transcript_indices=np.array([0, 1], dtype=np.int32),
        unit_indices=np.zeros(0, dtype=np.int32),
        span_bp=4000,
    )
    priors = assemble_priors(cal, ra, [ml], scales=scales)
    expected_eff = float(
        np.sum(cal.gdna_region_eff_len * cal.gdna_capture_efficiency_region * scales.s_region)
        + np.sum(
            cal.gdna_boundary_conserved_len
            * cal.gdna_capture_efficiency_boundary
            * scales.s_boundary
        )
    )
    assert priors.gdna_eff_len[0] == pytest.approx(expected_eff, rel=1e-12)
    # the loci table's length and the counts leave the scales out
    plain = assemble_priors(cal, ra, [ml])
    assert (
        priors.reported_gdna_eff_len[0] == plain.gdna_eff_len[0] == plain.reported_gdna_eff_len[0]
    )
    assert priors.gdna_eff_len[0] != priors.reported_gdna_eff_len[0]
    assert priors.gdna_count[0] == plain.gdna_count[0]
    assert priors.fragment_count[0] == plain.fragment_count[0]

    # GdnaPlaceWeights log_ratio must equal log((c_gdna * s) / c_rna) at both references
    import pandas as pd

    mock_index = SimpleNamespace(
        t_df=pd.DataFrame({"ref": ["chr0", "chr1"]}),
        ref_name_to_id={"chr0": 0, "chr1": 1},
    )
    gw = GdnaPlaceWeights(gcal, cal, ra, mock_index)
    lr = gw.log_ratio(
        np.array([0, 1, 2], dtype=np.int64),
        np.array([0, 1], dtype=np.int32),
        np.array([100, 2100], dtype=np.int64),
        np.array([200, 200], dtype=np.int64),
    )
    assert lr[0] == pytest.approx(math.log(scales.s_ref[0]), abs=1e-5)
    assert lr[1] == pytest.approx(math.log(scales.s_ref[1]), abs=1e-5)


def _build_chrm_numt_index(work):
    rng = np.random.default_rng(77)
    bases = np.array(list("ACGT"))
    seqs = {
        "chr1": "".join(rng.choice(bases, 120_000)),
        "chr2": "".join(rng.choice(bases, 120_000)),
        "chrM": "".join(rng.choice(bases, 16_500)),
    }
    fa = work / "genome.fa"
    with fa.open("w") as f:
        for name, s in seqs.items():
            f.write(f">{name}\n{s}\n")
    pysam.faidx(str(fa))

    gtf = work / "genes.gtf"
    meta: dict[str, list[dict]] = {"chr1": [], "chr2": [], "chrM": []}
    with gtf.open("w") as f:
        for ref in ("chr1", "chr2"):
            for i in range(6):
                gid, tid = f"{ref}_G{i}", f"{ref}_T{i}"
                strand = "+" if i % 2 == 0 else "-"
                b = 4_000 + i * 18_000
                exons = [(b, b + 400), (b + 1400, b + 1800), (b + 2800, b + 3200)]
                meta[ref].append({"gid": gid, "tid": tid, "strand": strand, "exons": exons})
                f.write(
                    f"{ref}\tsim\tgene\t{exons[0][0] + 1}\t{exons[-1][1]}\t.\t{strand}\t.\t"
                    f'gene_id "{gid}"; gene_name "{gid}"; gene_type "protein_coding";\n'
                )
                f.write(
                    f"{ref}\tsim\ttranscript\t{exons[0][0] + 1}\t{exons[-1][1]}\t.\t{strand}\t.\t"
                    f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gid}"; transcript_type "protein_coding";\n'
                )
                for e0, e1 in exons:
                    f.write(
                        f"{ref}\tsim\texon\t{e0 + 1}\t{e1}\t.\t{strand}\t.\t"
                        f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gid}";\n'
                    )
        for i in range(10):
            gid, tid = f"MT_G{i}", f"MT_T{i}"
            strand = "+"
            s = 800 + i * 1_450
            e = s + 1_100
            meta["chrM"].append({"gid": gid, "tid": tid, "strand": strand, "exons": [(s, e)]})
            f.write(
                f"chrM\tsim\tgene\t{s + 1}\t{e}\t.\t{strand}\t.\t"
                f'gene_id "{gid}"; gene_name "{gid}"; gene_type "protein_coding";\n'
            )
            f.write(
                f"chrM\tsim\ttranscript\t{s + 1}\t{e}\t.\t{strand}\t.\t"
                f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gid}"; transcript_type "protein_coding";\n'
            )
            f.write(
                f"chrM\tsim\texon\t{s + 1}\t{e}\t.\t{strand}\t.\t"
                f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gid}";\n'
            )
    idx_dir = work / "index"
    TranscriptIndex.build(fasta_file=fa, gtf_file=gtf, output_dir=idx_dir, allow_missing_rrna=True)
    return TranscriptIndex.load(idx_dir), meta


def _write_pair(bam, qname, ref_id, pos1, cig1, pos2, cig2, r1_rev, nh=1, xs=None, rlen=75):
    def _rlen(cig):
        return sum(n for op, n in cig if op in (0, 2, 3, 7, 8))

    span = max(pos1 + _rlen(cig1), pos2 + _rlen(cig2)) - min(pos1, pos2)
    tlen1 = span if pos1 <= pos2 else -span
    for is_r1, p, mp, cig, rev, tl in (
        (True, pos1, pos2, cig1, r1_rev, tlen1),
        (False, pos2, pos1, cig2, not r1_rev, -tlen1),
    ):
        a = pysam.AlignedSegment(bam.header)
        a.query_name = qname
        a.query_sequence = "A" * rlen
        a.query_qualities = pysam.qualitystring_to_array("I" * rlen)
        a.flag = 0x1 | 0x2 | (0x40 if is_r1 else 0x80) | (0x10 if rev else 0x20)
        a.reference_id = ref_id
        a.reference_start = int(p)
        a.mapping_quality = 255 if nh == 1 else 3
        a.cigar = cig
        a.next_reference_id = ref_id
        a.next_reference_start = int(mp)
        a.template_length = int(tl)
        a.set_tag("NH", nh)
        a.set_tag("NM", 0)
        if xs is not None:
            a.set_tag("XS", xs)
        bam.write(a)


def _write_chrm_bam(
    bam_path, meta, *, n_nuc_rna, n_mt_rna, n_nuc_gdna, n_mt_gdna, ss=0.99, numt=True
):
    rng = np.random.default_rng(42)
    header = {
        "HD": {"VN": "1.6", "SO": "queryname"},
        "SQ": [
            {"SN": "chr1", "LN": 120_000},
            {"SN": "chr2", "LN": 120_000},
            {"SN": "chrM", "LN": 16_500},
        ],
    }
    r2i = {"chr1": 0, "chr2": 1, "chrM": 2}
    rlen = 75
    qid = 0
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as bam:
        nuc_genes = [(ref, g) for ref in ("chr1", "chr2") for g in meta[ref]]
        for _ in range(n_nuc_rna):
            ref, g = nuc_genes[int(rng.integers(0, len(nuc_genes)))]
            ex = g["exons"]
            sense = bool(rng.random() < ss)
            mol_plus = (g["strand"] == "+") if sense else (g["strand"] == "-")
            r1_rev = mol_plus
            if rng.random() < 0.6:
                ei = int(rng.integers(0, 2))
                lb = int(rng.integers(20, 55))
                rb = rlen - lb
                p1 = ex[ei][1] - lb
                cig1 = [(0, lb), (3, ex[ei + 1][0] - ex[ei][1]), (0, rb)]
                p2 = ex[ei + 1][0] + int(rng.integers(rb, 250))
                if r1_rev:
                    _write_pair(
                        bam, f"NR:{qid}", r2i[ref], p2, [(0, rlen)], p1, cig1, True, xs=g["strand"]
                    )
                else:
                    _write_pair(
                        bam, f"NR:{qid}", r2i[ref], p1, cig1, p2, [(0, rlen)], False, xs=g["strand"]
                    )
            else:
                e0, e1 = ex[int(rng.integers(0, 3))]
                fl = int(rng.integers(160, 240))
                lo = int(rng.integers(e0, e1 - fl))
                hi = lo + fl - rlen
                if r1_rev:
                    _write_pair(bam, f"NR:{qid}", r2i[ref], hi, [(0, rlen)], lo, [(0, rlen)], True)
                else:
                    _write_pair(bam, f"NR:{qid}", r2i[ref], lo, [(0, rlen)], hi, [(0, rlen)], False)
            qid += 1

        mt_genes = meta["chrM"]
        for _ in range(n_mt_rna):
            g = mt_genes[int(rng.integers(0, len(mt_genes)))]
            e0, e1 = g["exons"][0]
            sense = bool(rng.random() < ss)
            r1_rev = sense  # all chrM test genes are + strand
            fl = int(rng.integers(160, 240))
            lo = int(rng.integers(e0, e1 - fl))
            hi = lo + fl - rlen
            if r1_rev:
                _write_pair(bam, f"MR:{qid}", 2, hi, [(0, rlen)], lo, [(0, rlen)], True)
            else:
                _write_pair(bam, f"MR:{qid}", 2, lo, [(0, rlen)], hi, [(0, rlen)], False)
            qid += 1

        for _ in range(n_nuc_gdna):
            rid = int(rng.integers(0, 2))
            fl = int(rng.integers(160, 240))
            lo = int(rng.integers(100, 120_000 - fl - 100))
            hi = lo + fl - rlen
            r1_rev = bool(rng.random() < 0.5)
            if r1_rev:
                _write_pair(bam, f"NG:{qid}", rid, hi, [(0, rlen)], lo, [(0, rlen)], True)
            else:
                _write_pair(bam, f"NG:{qid}", rid, lo, [(0, rlen)], hi, [(0, rlen)], False)
            qid += 1

        for _ in range(n_mt_gdna):
            fl = int(rng.integers(160, 240))
            lo = int(rng.integers(50, 16_500 - fl - 50))
            hi = lo + fl - rlen
            r1_rev = bool(rng.random() < 0.5)
            if r1_rev:
                _write_pair(bam, f"MG:{qid}", 2, hi, [(0, rlen)], lo, [(0, rlen)], True)
            else:
                _write_pair(bam, f"MG:{qid}", 2, lo, [(0, rlen)], hi, [(0, rlen)], False)
            qid += 1

        if numt:
            c1_ex = meta["chr1"][0]["exons"][0]
            c2_ex = meta["chr2"][0]["exons"][0]
            for g in mt_genes:
                me = g["exons"][0]
                for k in range(2):
                    q = f"NUMT:{qid}"
                    _write_pair(
                        bam,
                        q,
                        2,
                        me[0] + 220 + k * 20,
                        [(0, rlen)],
                        me[0] + 100 + k * 20,
                        [(0, rlen)],
                        True,
                        nh=3,
                    )
                    _write_pair(
                        bam,
                        q,
                        0,
                        c1_ex[0] + 170 + k * 20,
                        [(0, rlen)],
                        c1_ex[0] + 50 + k * 20,
                        [(0, rlen)],
                        True,
                        nh=3,
                    )
                    _write_pair(
                        bam,
                        q,
                        1,
                        c2_ex[0] + 170 + k * 20,
                        [(0, rlen)],
                        c2_ex[0] + 50 + k * 20,
                        [(0, rlen)],
                        True,
                        nh=3,
                    )
                    qid += 1


def test_pure_zero_gdna_high_expression_chrm_immunity(tmp_path):
    """High-expression chrM (25k pure RNA, 0 true gDNA, SS=0.99) merged with chr1+chr2 must not
    mistake 1% RNA strand leakage for high-copy gDNA under either 0% or 5% nuclear gDNA."""
    index, meta = _build_chrm_numt_index(tmp_path)
    cfg = PipelineConfig(
        em=EMConfig(mode="vbem", assignment_mode="sample", seed=42, n_threads=1),
        scan=BamScanConfig(total_threads=1),
    )

    # Case A: 0% global gDNA, 25k pure RNA on chrM
    bam_a = tmp_path / "case_a.bam"
    _write_chrm_bam(
        bam_a, meta, n_nuc_rna=25_000, n_mt_rna=25_000, n_nuc_gdna=0, n_mt_gdna=0, numt=True
    )
    res_a = run_pipeline(str(bam_a), index, cfg)
    gdf_a = res_a.estimator.get_gene_counts_df(index)
    mt_a = float(gdf_a[gdf_a["ref"] == "chrM"]["count"].sum())
    assert sorted(gdf_a[gdf_a["ref"] == "chrM"]["locus_id"].unique()) == [0]
    assert mt_a >= 24_900.0, f"Pure chrM RNA lost under 0% gDNA: {mt_a}"

    # Case B: 5% nuclear gDNA (3k on chr1+chr2), ZERO true gDNA on chrM, 25k pure RNA on chrM
    bam_b = tmp_path / "case_b.bam"
    _write_chrm_bam(
        bam_b, meta, n_nuc_rna=25_000, n_mt_rna=25_000, n_nuc_gdna=3_000, n_mt_gdna=0, numt=True
    )
    res_b = run_pipeline(str(bam_b), index, cfg)
    gdf_b = res_b.estimator.get_gene_counts_df(index)
    mt_b = float(gdf_b[gdf_b["ref"] == "chrM"]["count"].sum())
    assert sorted(gdf_b[gdf_b["ref"] == "chrM"]["locus_id"].unique()) == [0]
    assert mt_b >= 24_700.0, f"Pure chrM RNA lost under 5% nuclear gDNA: {mt_b}"


def test_numt_merged_high_copy_chrm_gdna_matches_unmerged_oracle(tmp_path):
    """When NUMT multimappers merge high-copy chrM (100x gDNA) with nuclear chromosomes into one
    multi-reference locus, per-reference EB gDNA scaling keeps nuclear and chrM counts matching the
    unmerged oracle instead of over-calling chrM gDNA as RNA and stealing nuclear RNA."""
    index, meta = _build_chrm_numt_index(tmp_path)
    cfg = PipelineConfig(
        em=EMConfig(mode="vbem", assignment_mode="sample", seed=42, n_threads=1),
        scan=BamScanConfig(total_threads=1),
    )

    # Nuclear density: 2,400 / 240 kb = 10/kb; chrM gDNA: 16,500 / 16.5 kb = 1,000/kb (100x nuclear!)
    bam_unmerged = tmp_path / "unmerged.bam"
    _write_chrm_bam(
        bam_unmerged,
        meta,
        n_nuc_rna=12_000,
        n_mt_rna=6_000,
        n_nuc_gdna=2_400,
        n_mt_gdna=16_500,
        numt=False,
    )
    bam_merged = tmp_path / "merged.bam"
    _write_chrm_bam(
        bam_merged,
        meta,
        n_nuc_rna=12_000,
        n_mt_rna=6_000,
        n_nuc_gdna=2_400,
        n_mt_gdna=16_500,
        numt=True,
    )

    g_unm = run_pipeline(str(bam_unmerged), index, cfg).estimator.get_gene_counts_df(index)
    g_mrg = run_pipeline(str(bam_merged), index, cfg).estimator.get_gene_counts_df(index)

    mt_unm = float(g_unm[g_unm["ref"] == "chrM"]["count"].sum())
    mt_mrg = float(g_mrg[g_mrg["ref"] == "chrM"]["count"].sum())
    nuc_unm = float(g_unm[g_unm["ref"] != "chrM"]["count"].sum())
    nuc_mrg = float(g_mrg[g_mrg["ref"] != "chrM"]["count"].sum())

    # NUMT merged chrM with chr1+chr2 into locus 0
    assert sorted(g_mrg[g_mrg["ref"] == "chrM"]["locus_id"].unique()) == [0]
    # Without per-reference EB scaling, NUMT merging inflates chrM by >1,400 fragments (+43%)
    # and drops nuclear RNA by >350 fragments. With per-reference EB scaling, chrM has zero
    # upward gDNA->RNA inflation and nuclear RNA matches the unmerged oracle.
    assert mt_mrg <= mt_unm + 200.0, f"chrM NUMT inflation: merged={mt_mrg} vs unmerged={mt_unm}"
    assert mt_mrg >= 0.75 * mt_unm, (
        f"chrM over-depleted under NUMT merge: merged={mt_mrg} vs unmerged={mt_unm}"
    )
    assert abs(nuc_mrg - nuc_unm) < 100.0, (
        f"nuclear stolen by chrM gDNA: merged={nuc_mrg} vs unmerged={nuc_unm}"
    )


def test_a_scale_that_is_common_to_a_locus_cancels(tmp_path, monkeypatch):
    """Where no multimapper joins the references, every locus lies on one, and its scale is in gDNA's place weights and in
    its length alike. So the counts are those without any scale, although ``chrM``'s is far from 1. A run that put it
    into one of the two alone would price all of ``chrM``'s gDNA wrongly, merged or not."""
    import rigel.calibration.local_gdna as L

    index, meta = _build_chrm_numt_index(tmp_path)
    bam = tmp_path / "unmerged.bam"
    _write_chrm_bam(
        bam, meta, n_nuc_rna=6_000, n_mt_rna=3_000, n_nuc_gdna=2_400, n_mt_gdna=16_500, numt=False
    )
    cfg = PipelineConfig(
        em=EMConfig(assignment_mode="fractional", seed=42, n_threads=1),
        scan=BamScanConfig(total_threads=1),
    )
    scaled = run_pipeline(str(bam), index, cfg).estimator
    assert scaled.reference_gdna_scales.s_ref[index.ref_name_to_id["chrM"]] > 20.0

    def no_scale(calibration, region_arrays, ref_group_ids):
        fitted = scaled.reference_gdna_scales
        ones = (np.ones_like(x) for x in (fitted.s_ref, fitted.s_region, fitted.s_boundary))
        return L.ReferenceGdnaScales(*ones, alpha=math.inf, n_live=fitted.n_live, active=False)

    monkeypatch.setattr(L, "fit_reference_gdna_scales", no_scale)
    plain = run_pipeline(str(bam), index, cfg).estimator
    assert not plain.reference_gdna_scales.active
    a, b = (e.get_gene_counts_df(index).set_index("gene_id")["count"] for e in (scaled, plain))
    # the scorer stores gDNA's term as a float32, so the two agree to its rounding and the solver's tolerance
    np.testing.assert_allclose(a, b, rtol=1e-3, atol=0.05)


def test_the_loci_table_reports_the_unscaled_length_and_the_run_reports_the_scales(
    tmp_path, caplog, monkeypatch
):
    """A locus on ``chrM`` alone keeps its own capture-weighted length in ``loci.feather``, although the EM divides by
    that length times the reference's scale. The scales themselves go to the log and to ``summary.json``."""
    import rigel.estimator as E

    index, meta = _build_chrm_numt_index(tmp_path)
    bam = tmp_path / "unmerged.bam"
    _write_chrm_bam(
        bam, meta, n_nuc_rna=6_000, n_mt_rna=3_000, n_nuc_gdna=2_400, n_mt_gdna=16_500, numt=False
    )
    read = []
    run = E.AbundanceEstimator.run_batch_locus_em_partitioned

    def spy(self, *args, **kwargs):
        read.append(np.array(kwargs["gdna_eff_len"]))
        return run(self, *args, **kwargs)

    monkeypatch.setattr(E.AbundanceEstimator, "run_batch_locus_em_partitioned", spy)
    cfg = PipelineConfig(em=EMConfig(seed=42, n_threads=1), scan=BamScanConfig(total_threads=1))
    with caplog.at_level(logging.INFO, logger="rigel.pipeline"):
        res = run_pipeline(str(bam), index, cfg)
    scales = res.estimator.reference_gdna_scales
    chrm = index.ref_name_to_id["chrM"]
    assert scales.active and scales.s_ref[chrm] > 20.0

    loci = res.estimator.get_loci_df(index).set_index("locus_id")
    genes = res.estimator.get_gene_counts_df(index)
    on_chrm = sorted(genes.loc[genes["ref"] == "chrM", "locus_id"].unique())
    assert on_chrm and min(on_chrm) >= 0
    reported = loci.loc[on_chrm, "gdna_em_effective_length"].to_numpy()
    span = loci.loc[on_chrm, "locus_span_bp"].to_numpy()
    # an uncaptured locus holds no more starts than its span and a fragment at either end
    assert np.all(reported <= span + 2 * 240)
    np.testing.assert_allclose(read[0][on_chrm], reported * scales.s_ref[chrm], rtol=1e-12)

    told = [r.getMessage() for r in caplog.records if "gDNA density by reference" in r.getMessage()]
    assert len(told) == 1 and "3 references" in told[0] and "chrM" in told[0]
    out = tmp_path / "run"
    out.mkdir()
    write_quant_outputs(
        res, index, out, tsv=False, command={}, write_config=lambda path: path.write_text("")
    )
    written = json.loads((out / "summary.json").read_text())["gdna_reference_scales"]
    assert written["references"] == 3
    assert written["dispersion"] == scales.alpha
    assert written["by_reference"] == {
        name: float(s) for name, s in zip(index.ref_names, scales.s_ref) if s != 1.0
    }
