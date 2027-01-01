"""Consistency between fragment-length support, unfloored EM effective lengths, and mate-gap gDNA routing (#189).

Verifies:
  1. ``FragmentLengthModel.from_pmf`` preserves exact zeros outside observed support (no ``2.2e-308``
     floor leaking into ``compute_all_transcript_eff_lens(..., min_value=0.0)``) and sets ``_log_prob``
     to ``-inf`` strictly outside ``[min_support, max_support]`` while keeping sparse interior zero bins
     finite.
  2. ``transcript_geometry`` computes unfloored ``effective_lengths_em`` (exact ``0.0`` when a transcript
     has zero observable starts from short length or an unobservable mask; exact ``(0, 1)`` yield for
     reachable short RNAs) while keeping the ``1.0``-bp floor on output ``effective_length``.
  3. Zero-yield transcripts (``em_effective_length == 0.0``) cannot emit RNA on either the EM path or
     the deterministic spliced path, while valid unspliced gDNA fragments over them still route to the
     locus's gDNA component instead of being dropped.
  4. Unspliced paired-end gDNA fragments whose mate gap completely encloses an isolated short gene
     (neither mate touching any exon) route to that gene's locus as gDNA-only EM units (posterior 1.0
     for gDNA, 0.0 for the spanned transcripts) under both ``fractional`` and ``sample`` assignment
     modes, rather than falling out into ``intergenic``.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pysam
import pytest

from _bam_builder import R1_FWD, R2_REV, record, write_bam
from _index_builder import build_index
from rigel import cli
from rigel.annotate import AF_GDNA_EM
from rigel.calibration.capture_eff_length import TranscriptFrame, observable_fl_eff_lengths
from rigel.calibration.region_arrays import RegionArrays
from rigel.calibration.shared_length_law import LengthTables
from rigel.frag_length_model import FragmentLengthModel
from rigel.pipeline import transcript_geometry


def _run_quant_cli(
    base: Path,
    gtf: str,
    refs: dict[str, int],
    rows: list,
    *,
    unknown=None,
    annotated: bool = False,
    assignment_mode: str = "fractional",
):
    base.mkdir(parents=True, exist_ok=True)
    idx = build_index(base, gtf, refs, unknown=unknown)
    bam = write_bam(base / "reads.bam", rows, refs)
    out = base / "quant"
    cmd = [
        "quant",
        "--index",
        str(base / "index"),
        "--bam",
        bam,
        "--threads",
        "1",
        "--assignment-mode",
        assignment_mode,
        "-o",
        str(out),
    ]
    if annotated:
        cmd.extend(["--annotated-bam", str(base / "out.annotated.bam")])
    args = cli.build_parser().parse_args(cmd)
    assert args.func(args) == 0
    return (
        idx,
        pd.read_feather(out / "quant.feather").set_index("transcript_id"),
        pd.read_feather(out / "loci.feather"),
        json.loads((out / "summary.json").read_text()),
        out,
    )


def test_from_pmf_unfloored_support_and_exact_zero_eff_len():
    """Exact zero probability outside [min_support, max_support] gives exact 0.0 unfloored effective
    length and -inf scoring log-prob outside support, while sparse interior zeros remain finite."""
    pmf = np.zeros(501, dtype=np.float64)
    pmf[150:251] = 1.0
    pmf[200] = 0.0  # sparse interior zero bin
    pmf /= pmf.sum()

    m = FragmentLengthModel.from_pmf(pmf, max_size=500)

    # Exact unfloored PMF preserved to machine precision (no 2.2e-308 floor).
    np.testing.assert_allclose(m.pmf, pmf, rtol=0.0, atol=1e-15)
    assert np.all(m.pmf[:150] == 0.0)
    assert np.all(m.pmf[251:] == 0.0)
    assert m.pmf[200] == 0.0

    # Zero-start transcripts get exact 0.0 unfloored effective length, not ~1e-304.
    eff = m.compute_all_transcript_eff_lens(np.array([1, 80, 149, 150, 200]), min_value=0.0)
    assert eff[0] == 0.0
    assert eff[1] == 0.0
    assert eff[2] == 0.0
    assert eff[3] == pytest.approx(pmf[150], rel=1e-12)
    assert eff[4] > 1.0

    # Scoring log-prob is -inf strictly outside [150, 250], finite at sparse interior zero 200.
    assert np.all(m._log_prob[:150] == -np.inf)
    assert np.all(m._log_prob[251:] == -np.inf)
    assert m._log_prob[150] == pytest.approx(math.log(pmf[150]))
    assert m._log_prob[250] == pytest.approx(math.log(pmf[250]))
    assert np.isfinite(m._log_prob[200])


def test_reachable_short_transcript_keeps_unfloored_em_yield_and_floored_output_length(
    tmp_path: Path,
):
    """A transcript with 0 < observable_starts < 1 keeps its exact unfloored yield in
    effective_lengths_em while output effective_lengths keeps the 1.0-bp floor."""
    refs = {"chr1": 4000}
    gtf = (
        'chr1\tt\texon\t501\t650\t.\t+\t.\tgene_id "G_SHORT"; transcript_id "T_SHORT";\n'
        'chr1\tt\texon\t1501\t2500\t.\t+\t.\tgene_id "G_LONG"; transcript_id "T_LONG";\n'
        'chr1\tt\texon\t3001\t3080\t.\t+\t.\tgene_id "G_ZERO"; transcript_id "T_ZERO";\n'
    )
    idx = build_index(tmp_path, gtf, refs)
    ra = RegionArrays.from_index(idx)
    pmf = np.zeros(501, dtype=np.float64)
    pmf[150:251] = 1.0 / 101.0  # T_SHORT (150 bp) has exact observable yield 1/101 < 1.0
    fl = FragmentLengthModel.from_pmf(pmf, max_size=500)
    tables = LengthTables(pmf, pmf, pmf, None)
    cal = SimpleNamespace(
        gdna_capture_weight=0.0,
        gdna_capture_saturation=1.0,
        gdna_capture_efficiency_region=np.ones(ra.n_regions),
        gdna_capture_efficiency_boundary=np.ones(max(ra.n_regions - 1, 0)),
        gdna_region_eff_len=np.ones(ra.n_regions),
    )
    _, geom = transcript_geometry(idx, fl, cal, ra, tables)
    t_map = {tid: i for i, tid in enumerate(idx.t_df["t_id"])}

    # T_SHORT: 0 < true_eff < 1 -> unfloored in EM, floored to 1.0 in output
    i_short = t_map["T_SHORT"]
    assert geom.effective_lengths_em[i_short] == pytest.approx(1.0 / 101.0, rel=1e-12)
    assert geom.effective_lengths[i_short] == 1.0

    # T_ZERO (80 bp < 150): exact 0.0 in EM, floored to 1.0 in output
    i_zero = t_map["T_ZERO"]
    assert geom.effective_lengths_em[i_zero] == 0.0
    assert geom.effective_lengths[i_zero] == 1.0

    # T_LONG: identical in both
    i_long = t_map["T_LONG"]
    assert geom.effective_lengths_em[i_long] == pytest.approx(
        geom.effective_lengths[i_long], rel=1e-12
    )

    # observable_fl_eff_lengths supports min_value=0.0 directly
    unfloored = observable_fl_eff_lengths(TranscriptFrame(idx, ra, tables), fl, min_value=0.0)
    assert unfloored[i_zero] == 0.0
    assert unfloored[i_short] == pytest.approx(1.0 / 101.0, rel=1e-12)


def test_zero_start_transcript_and_gap_transcript_cannot_emit_and_route_gdna(tmp_path: Path):
    """A zero-start short transcript and a 100-N gap-masked transcript both get em_effective_length == 0.0,
    receive 0.0 RNA count, and valid unspliced 200-bp gDNA pairs overlapping the short gene route cleanly
    to its locus's gDNA component (not gated out)."""
    refs = {"chr1": 10000}
    gtf = (
        'chr1\tt\texon\t1001\t1080\t.\t+\t.\tgene_id "SHORT"; transcript_id "SHORT";\n'
        'chr1\tt\texon\t3001\t3330\t.\t+\t.\tgene_id "GAP"; transcript_id "GAP";\n'
        'chr1\tt\texon\t6001\t6500\t.\t+\t.\tgene_id "LONG"; transcript_id "LONG";\n'
        'chr1\tt\texon\t7001\t7500\t.\t+\t.\tgene_id "LONG"; transcript_id "LONG";\n'
    )
    rows = []
    # 30 spliced RNA pairs of exact spliced length 200 bp on LONG (intron [6500, 7000))
    for i in range(30):
        # R1 spliced across [6500, 7000): 40M500N40M at 6460, R2 unspliced 80M at 7080 -> spliced len = 200
        rows.append(
            record(
                f"rna_s{i}",
                R1_FWD,
                6460 - (i % 10),
                f"{40 + (i % 10)}M500N{40 - (i % 10)}M",
                7080 - (i % 10),
                xs="+",
                nm=0,
            )
        )
        rows.append(record(f"rna_s{i}", R2_REV, 7080 - (i % 10), "80M", 6460 - (i % 10), nm=0))
    # 20 unspliced RNA pairs of exact length 200 bp inside LONG exon 1
    for i in range(20):
        p = 6050 + i * 5
        rows.append(record(f"rna_u{i}", R1_FWD, p, "80M", p + 120, nm=0))
        rows.append(record(f"rna_u{i}", R2_REV, p + 120, "80M", p, nm=0))
    # 10 unspliced 200-bp gDNA pairs directly overlapping SHORT [1000, 1080) (e_bp = 80 > 0, overhang = 80)
    for i in range(10):
        p = 940 + i
        rows.append(record(f"gdna_short{i}", R1_FWD, p, "80M", p + 120, nm=0))
        rows.append(record(f"gdna_short{i}", R2_REV, p + 120, "80M", p, nm=0))
    # 10 intergenic 200-bp gDNA pairs far from all genes
    for i in range(10):
        p = 8500 + i * 50
        rows.append(record(f"ig{i}", R1_FWD, p, "80M", p + 120, nm=0))
        rows.append(record(f"ig{i}", R2_REV, p + 120, "80M", p, nm=0))

    _, qdf, loci_df, summary, _ = _run_quant_cli(
        tmp_path / "run", gtf, refs, rows, unknown={"chr1": [(3115, 3215)]}
    )

    assert qdf.loc["SHORT", "em_effective_length"] == 0.0
    assert qdf.loc["SHORT", "effective_length"] == 1.0
    assert qdf.loc["SHORT", "count"] == 0.0
    assert qdf.loc["SHORT", "tpm"] == 0.0

    assert qdf.loc["GAP", "em_effective_length"] == 0.0
    assert qdf.loc["GAP", "effective_length"] == 1.0
    assert qdf.loc["GAP", "count"] == 0.0

    # The 10 gDNA pairs overlapping SHORT must be assigned to SHORT's locus gDNA, not gated out!
    assert summary["quantification"]["n_gated_out"] == 0
    short_lid = int(qdf.loc["SHORT", "locus_id"])
    assert short_lid >= 0
    short_locus = loci_df.set_index("locus_id").loc[short_lid]
    assert short_locus["count_gdna"] == pytest.approx(10.0)
    assert short_locus["count_annotated"] == pytest.approx(0.0)


def test_zero_start_spliced_transcript_gated_on_deterministic_path(tmp_path: Path):
    """A spliced transcript shorter than the library's minimum fragment length has em_effective_length == 0.0
    and must NOT receive deterministic unambiguous counts from overhanging spliced pairs."""
    refs = {"chr1": 10000}
    # T_SHORT has two 60-bp exons -> spliced length 120 bp (< 200 bp min library length)
    gtf = (
        'chr1\tt\texon\t1001\t1060\t.\t+\t.\tgene_id "G_SHORT"; transcript_id "T_SHORT";\n'
        'chr1\tt\texon\t1501\t1560\t.\t+\t.\tgene_id "G_SHORT"; transcript_id "T_SHORT";\n'
        'chr1\tt\texon\t5001\t5500\t.\t+\t.\tgene_id "G_LONG"; transcript_id "T_LONG";\n'
        'chr1\tt\texon\t6001\t6500\t.\t+\t.\tgene_id "G_LONG"; transcript_id "T_LONG";\n'
    )
    rows = []
    # 30 spliced pairs of exact spliced length 200 bp on T_LONG -> library min_support == 200
    for i in range(30):
        off = i % 10
        rows.append(
            record(
                f"long_s{i}",
                R1_FWD,
                5460 - off,
                f"{40 + off}M500N{40 - off}M",
                6080 - off,
                xs="+",
                nm=0,
            )
        )
        rows.append(record(f"long_s{i}", R2_REV, 6080 - off, "80M", 5460 - off, nm=0))
    # 3 overhanging SPLICED_ANNOT pairs across T_SHORT's annotated intron [1060, 1500):
    # R1 starts at 960 (40 bp upstream overhang) with 100M440N20M, R2 at 1520 with 80M (40 bp downstream overhang)
    # -> spliced fragment length = 200 bp (within library support), unambiguous SPLICED_ANNOT on T_SHORT!
    for i in range(3):
        rows.append(record(f"short_s{i}", R1_FWD, 960, "100M440N20M", 1520, xs="+", nm=0))
        rows.append(record(f"short_s{i}", R2_REV, 1520, "80M", 960, nm=0))

    _, qdf, _, summary, _ = _run_quant_cli(tmp_path / "det", gtf, refs, rows)

    assert qdf.loc["T_SHORT", "em_effective_length"] == 0.0
    assert qdf.loc["T_SHORT", "count"] == 0.0
    assert qdf.loc["T_SHORT", "count_unambig"] == 0.0
    assert summary["quantification"]["n_gated_out"] == 3


@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_mate_gap_straddling_gdna_routes_to_locus_gdna_not_intergenic(
    tmp_path: Path, assignment_mode: str
):
    """Unspliced gDNA pairs whose mate gap encloses an isolated 80-bp gene (neither mate overlapping
    the gene) route to that gene's locus as EM gDNA under both fractional and sample modes, with
    ZF=AF_GDNA_EM and ZL=locus_id in the annotated BAM."""
    refs = {"chr1": 10000}
    gtf = (
        'chr1\tt\texon\t2001\t2080\t.\t+\t.\tgene_id "TINY"; transcript_id "TINY";\n'
        'chr1\tt\texon\t6001\t7000\t.\t+\t.\tgene_id "NORM"; transcript_id "NORM";\n'
    )
    rows = []
    # 30 normal 300-bp RNA pairs inside NORM [6000, 7000)
    for i in range(30):
        p = 6050 + i * 15
        rows.append(record(f"norm{i}", R1_FWD, p, "80M", p + 220, nm=0))
        rows.append(record(f"norm{i}", R2_REV, p + 220, "80M", p, nm=0))
    # 20 unspliced 300-bp gDNA pairs straddling TINY [2000, 2080) purely inside their mate gap:
    # R1 = [1840+i, 1920+i), R2 = [2080+20+i, 2160+20+i)? Keep R1.end <= 2000 and R2.start >= 2080,
    # genomic footprint = 300 bp: R1=[1860+i, 1940+i), R2=[2080+i, 2160+i) -> gap=[1940+i, 2080+i) covers [2000, 2080)
    # for i in 0..19: R1.end = 1940..1959 < 2000, R2.start = 2080..2099 >= 2080!
    for i in range(20):
        r1 = 1860 + i
        r2 = r1 + 220  # 2080..2099 >= 2080
        rows.append(record(f"straddle{i}", R1_FWD, r1, "80M", r2, nm=0))
        rows.append(record(f"straddle{i}", R2_REV, r2, "80M", r1, nm=0))
    # 10 genuinely intergenic 300-bp gDNA pairs far from all genes
    for i in range(10):
        p = 8000 + i * 50
        rows.append(record(f"ig{i}", R1_FWD, p, "80M", p + 220, nm=0))
        rows.append(record(f"ig{i}", R2_REV, p + 220, "80M", p, nm=0))

    _, qdf, loci_df, summary, _ = _run_quant_cli(
        tmp_path / assignment_mode,
        gtf,
        refs,
        rows,
        annotated=True,
        assignment_mode=assignment_mode,
    )

    # TINY cannot emit RNA, and its locus absorbs all 20 straddling pairs as gDNA (not intergenic, not gated).
    assert qdf.loc["TINY", "em_effective_length"] == 0.0
    assert qdf.loc["TINY", "count"] == 0.0
    assert summary["quantification"]["n_gated_out"] == 0
    assert summary["fragment_stats"]["intergenic"] == 10

    tiny_lid = int(qdf.loc["TINY", "locus_id"])
    assert tiny_lid >= 0
    tiny_locus = loci_df.set_index("locus_id").loc[tiny_lid]
    assert tiny_locus["n_em_fragments"] == 20
    assert tiny_locus["count_gdna"] == pytest.approx(20.0)
    assert tiny_locus["count_annotated"] == pytest.approx(0.0)
    assert tiny_locus["fraction_gdna"] == pytest.approx(1.0)

    # Annotated BAM records for straddle* carry AF_GDNA_EM and TINY's locus_id.
    with pysam.AlignmentFile(str(tmp_path / assignment_mode / "out.annotated.bam"), "rb") as bf:
        straddle_recs = [r for r in bf if r.query_name.startswith("straddle")]
        assert len(straddle_recs) == 40
        assert {r.get_tag("ZF") for r in straddle_recs} == {AF_GDNA_EM}
        assert {r.get_tag("ZL") for r in straddle_recs} == {tiny_lid}


def test_mate_gap_straddling_multimapper_routes_to_locus_gdna(tmp_path: Path):
    """A multimapper whose only hits straddle isolated short genes in their mate gaps routes to
    EM gDNA at those loci instead of being gated out."""
    refs = {"chr1": 10000}
    gtf = (
        'chr1\tt\texon\t2001\t2080\t.\t+\t.\tgene_id "T1"; transcript_id "T1";\n'
        'chr1\tt\texon\t4001\t4080\t.\t+\t.\tgene_id "T2"; transcript_id "T2";\n'
        'chr1\tt\texon\t7001\t8000\t.\t+\t.\tgene_id "NORM"; transcript_id "NORM";\n'
    )
    rows = []
    for i in range(30):
        p = 7050 + i * 15
        rows.append(record(f"norm{i}", R1_FWD, p, "80M", p + 220, nm=0))
        rows.append(record(f"norm{i}", R2_REV, p + 220, "80M", p, nm=0))
    # 5 multimappers, each with two hits straddling T1 and T2 purely in their mate gaps
    for i in range(5):
        rows.append(record(f"mm{i}", R1_FWD, 1860 + i, "80M", 2080 + i, nh=2, nm=0))
        rows.append(record(f"mm{i}", R2_REV, 2080 + i, "80M", 1860 + i, nh=2, nm=0))
        rows.append(record(f"mm{i}", R1_FWD | 0x100, 3860 + i, "80M", 4080 + i, nh=2, nm=0))
        rows.append(record(f"mm{i}", R2_REV | 0x100, 4080 + i, "80M", 3860 + i, nh=2, nm=0))

    _, qdf, loci_df, summary, _ = _run_quant_cli(tmp_path / "mm", gtf, refs, rows)

    assert qdf.loc["T1", "count"] == 0.0
    assert qdf.loc["T2", "count"] == 0.0
    assert summary["quantification"]["n_gated_out"] == 0
    assert summary["fragment_stats"]["intergenic"] == 0
    t1_lid = int(qdf.loc["T1", "locus_id"])
    t2_lid = int(qdf.loc["T2", "locus_id"])
    assert t1_lid >= 0 and t1_lid == t2_lid
    loc = loci_df.set_index("locus_id").loc[t1_lid]
    assert loc["count_gdna"] == pytest.approx(5.0)
    assert loc["count_annotated"] == pytest.approx(0.0)


def test_adjacent_gene_and_gap_enclosed_gene_merge_into_one_locus(tmp_path: Path):
    """When Mate 1 hits live gene A and the unread mate gap encloses zero-yield gene B
    (or a gDNA pair spans both A and B), B is attached with exon_bp=0 and emitted as a -inf
    locus anchor so build_multi_loci merges A and B into one locus with exact gDNA conservation."""
    refs = {"chr1": 10000}
    gtf = (
        'chr1\tt\texon\t2001\t2120\t.\t+\t.\tgene_id "A"; transcript_id "A";\n'
        'chr1\tt\texon\t2141\t2200\t.\t+\t.\tgene_id "B"; transcript_id "B";\n'
        'chr1\tt\texon\t6001\t7000\t.\t+\t.\tgene_id "NORM"; transcript_id "NORM";\n'
    )
    rows = []
    for i in range(30):
        p = 6050 + i * 15
        rows.append(record(f"norm{i}", R1_FWD, p, "60M", p + 160, nm=0))
        rows.append(record(f"norm{i}", R2_REV, p + 160, "60M", p, nm=0))
    for i in range(12):
        r1 = 2060 + (i % 10)
        r2 = r1 + 160
        rows.append(record(f"ab{i}", R1_FWD, r1, "60M", r2, nm=0))
        rows.append(record(f"ab{i}", R2_REV, r2, "60M", r1, nm=0))

    _, qdf, loci_df, summary, _ = _run_quant_cli(tmp_path / "r1r2", gtf, refs, rows)
    assert qdf.loc["B", "em_effective_length"] == 0.0
    assert qdf.loc["B", "count"] == 0.0
    assert summary["quantification"]["n_gated_out"] == 0
    lid_a = int(qdf.loc["A", "locus_id"])
    lid_b = int(qdf.loc["B", "locus_id"])
    assert lid_a >= 0 and lid_a == lid_b, (lid_a, lid_b)
    loc = loci_df.set_index("locus_id").loc[lid_a]
    assert loc["n_em_fragments"] == 12
    assert loc["count_gdna"] == pytest.approx(12.0)


def test_zero_opportunity_sj_excluded_from_certification_and_priors():
    """A zero-opportunity SJ (sj_eff_len == 0) does not certify exons in rna_presence.certified
    and does not inflate fragment_count in assemble_priors."""
    from rigel.calibration.priors import assemble_priors
    from rigel.calibration.region_arrays import RegionArrays
    from rigel.calibration.region_chain import build_region_chain
    from rigel.calibration.region_geometry import build_region_geometry, build_region_statics
    from rigel.calibration.rna_presence import certified
    from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_POS
    from rigel.calibration.splice_graph import SpliceJunctionGeometry
    from rigel.calibration.substrate import CalibrationSubstrate, PopulationView
    from rigel.types import Strand

    ra = RegionArrays(
        ref_id=np.array([0, 0, 0], dtype=np.int32),
        start=np.array([0, 35, 115], dtype=np.int64),
        end=np.array([35, 115, 150], dtype=np.int64),
        signature=np.array([BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS], dtype=np.uint8),
        region_size_bp=np.array([35.0, 80.0, 35.0], dtype=np.float64),
        ref_offsets=np.array([0, 3], dtype=np.int32),
        n_refs=1,
    )
    chain = build_region_chain(np.array([0, 3]), np.array([0, 2]))
    statics = build_region_statics(chain, ra, np.zeros(2, dtype=np.uint16))
    sub = CalibrationSubstrate(
        n_regions=3,
        n_boundaries=2,
        n_sj=1,
        region_contained=PopulationView("rc", np.zeros((3, 2), dtype=np.int64)),
        boundary_unspliced=PopulationView("bu", np.zeros((2, 2), dtype=np.int64), mass=np.zeros(2)),
        boundary_spliced=PopulationView("bs", np.zeros((2, 2), dtype=np.int64), mass=np.zeros(2)),
        sj=PopulationView("sj", np.array([[3, 0]], dtype=np.int64), mass=np.array([3.0])),
    )
    sj = SpliceJunctionGeometry(
        src_region=np.array([0], dtype=np.int64),
        dst_region=np.array([2], dtype=np.int64),
        strand=np.array([Strand.POS], dtype=np.int8),
        reach_lo=np.array([35.0]),
        reach_hi=np.array([35.0]),
    )
    pmf = np.zeros(120, dtype=np.float64)
    pmf[90] = 1.0
    geom = build_region_geometry(chain, sub, ra, sj, pmf, pmf)
    assert np.all(geom.route_rate_lo == 0.0) and np.all(geom.route_rate_hi == 0.0)
    assert not certified(chain, statics, geom, ra.signature).any()

    loci = [
        SimpleNamespace(
            multi_locus_id=0,
            loci=(SimpleNamespace(ref="chr1", ref_id=0, start=0, end=150),),
            transcript_indices=np.array([0], dtype=np.int32),
        )
    ]
    cal = SimpleNamespace(
        n_regions=3,
        n_boundaries=2,
        region_conserved_mass=np.zeros(3),
        boundary_conserved_mass=np.zeros(2),
        sj_conserved_mass=np.array([3.0]),
        sj_eff_len=np.array([0.0]),
        count_gdna_region=np.zeros(3),
        count_gdna_boundary=np.zeros(2),
        boundary_mass_per_crossing=np.zeros(2),
        gdna_region_eff_len=np.ones(3),
        gdna_boundary_conserved_len=np.ones(2),
        gdna_capture_efficiency_region=np.ones(3),
        gdna_capture_efficiency_boundary=np.ones(2),
        sj_src_region=sj.src_region,
        sj_dst_region=sj.dst_region,
    )
    priors = assemble_priors(cal, ra, loci)
    assert priors.fragment_count[0] == 0.0


def test_multi_exon_intronic_transcript_not_anchored_when_nascent_emits(tmp_path: Path):
    """An unspliced intronic fragment inside a multi-exon gene emits its single-exon synthetic nascent span,
    not a spurious -inf anchor for the zero-exon multi-exon annotated isoform (which would bridge unexpressed
    multi-exon isoforms into mega-loci while adding zero genomic span beyond the nascent span)."""
    refs = {"chr1": 20000}
    gtf = (
        'chr1\tt\texon\t1001\t1300\t.\t+\t.\tgene_id "G_M"; transcript_id "T_MULTI";\n'
        'chr1\tt\texon\t3001\t3300\t.\t+\t.\tgene_id "G_M"; transcript_id "T_MULTI";\n'
        'chr1\tt\texon\t10001\t12000\t.\t+\t.\tgene_id "NORM"; transcript_id "NORM";\n'
    )
    rows = []
    for i in range(30):
        p0 = 10050 + i * 25
        rows.append(record(f"norm{i}", R1_FWD, p0, "50M", p0 + 100, nm=0))
        rows.append(record(f"norm{i}", R2_REV, p0 + 100, "50M", p0, nm=0))
    # Intronic unspliced fragments strictly inside T_MULTI's intron [1300, 3000)
    for i in range(10):
        p0 = 1800 + i * 30
        rows.append(record(f"in{i}", R1_FWD, p0, "50M", p0 + 100, nm=0))
        rows.append(record(f"in{i}", R2_REV, p0 + 100, "50M", p0, nm=0))

    _, qdf, loci_df, _, _ = _run_quant_cli(tmp_path / "intronic_no_bridge", gtf, refs, rows)
    assert int(qdf.loc["T_MULTI", "locus_id"]) == -1
    assert qdf.loc["T_MULTI", "count"] == 0.0
    assert int(loci_df["n_em_fragments"].sum()) >= 10


def test_mate_gap_enclosed_live_multi_exon_gene_anchors_via_nascent_span(tmp_path: Path):
    """When Mate 1 hits live gene A and the unread mate gap encloses a live
    multi-exon gene M (neither mate touching M), M's single-exon synthetic nascent span is attached
    and anchored into A's locus so A's locus covers M's genomic span."""
    refs = {"chr1": 10000}
    # A: [2000, 2120), live at fl=120. M is live too: 120 bp spliced across a 10-bp intron, [2140, 2200) + [2210, 2270),
    # a span of 130 bp. The 320-bp pairs straddle it: the gap between their mates, [2100, 2300), encloses M.
    gtf = (
        'chr1\tt\texon\t2001\t2120\t.\t+\t.\tgene_id "A"; transcript_id "A";\n'
        'chr1\tt\texon\t2141\t2200\t.\t+\t.\tgene_id "M"; transcript_id "M";\n'
        'chr1\tt\texon\t2211\t2270\t.\t+\t.\tgene_id "M"; transcript_id "M";\n'
        'chr1\tt\texon\t6001\t7000\t.\t+\t.\tgene_id "NORM"; transcript_id "NORM";\n'
    )
    rows = []
    # Mix of 120-bp and 320-bp RNA pairs on NORM so both A (120 bp) and M (120 bp) are live (can_emit == True)
    # and 320-bp gDNA straddlers are within library length support!
    for i in range(20):
        p = 6050 + i * 20
        rows.append(record(f"norm120_{i}", R1_FWD, p, "60M", p + 60, nm=0))
        rows.append(record(f"norm120_{i}", R2_REV, p + 60, "60M", p, nm=0))
        rows.append(record(f"norm320_{i}", R1_FWD, p, "60M", p + 260, nm=0))
        rows.append(record(f"norm320_{i}", R2_REV, p + 260, "60M", p, nm=0))
    # 10 unspliced 320-bp pairs: R1=[2040, 2100) hits A, mate gap [2100, 2300) encloses live multi-exon M [2140, 2270)
    for i in range(10):
        r1 = 2040 + (i % 5)
        r2 = r1 + 260
        rows.append(record(f"am{i}", R1_FWD, r1, "60M", r2, nm=0))
        rows.append(record(f"am{i}", R2_REV, r2, "60M", r1, nm=0))

    idx, qdf, loci_df, summary, _ = _run_quant_cli(tmp_path / "r1r2_multi", gtf, refs, rows)
    assert qdf.loc["A", "em_effective_length"] > 0.0
    assert qdf.loc["M", "em_effective_length"] > 0.0
    assert summary["quantification"]["n_gated_out"] == 0
    lid_a = int(qdf.loc["A", "locus_id"])
    assert lid_a >= 0
    # Unexpressed multi-exon M stays unanchored (consistent with intronic-fragment rule), while M's
    # synthetic nascent span anchors into A's locus so A's locus footprint spans both A (120 bp) and M (130 bp).
    assert int(qdf.loc["M", "locus_id"]) == -1
    assert (
        idx.t_df["is_synthetic"] & (idx.t_df["start"] == 2140) & (idx.t_df["end"] == 2270)
    ).any()
    loc = loci_df.set_index("locus_id").loc[lid_a]
    assert loc["locus_span_bp"] == 120 + 130
    assert loc["n_em_fragments"] == 10
