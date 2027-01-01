"""Conditional-length TPM (``tpm_cond``) across geometry, estimator, export and QC report (#182).

``L_cond(ℓ) = L_raw(ℓ) / F_rna(ℓ) = E_{w ~ p_rna}[S(w) | S(w) > 0]`` is computed from the exact unfloored
smoothed EM RNA fragment-length law over each transcript's unmasked observable runs, with ``NaN`` where
``F_rna(r_max) == 0`` (never floored to 1). Straight ``tpm`` and all counts remain bit-for-bit unchanged.
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pysam
import pytest

from rigel import cli, outputs
from rigel.calibration.capture_eff_length import (
    TranscriptFrame,
    observable_conditional_eff_lengths,
    observable_fl_eff_lengths,
)
from rigel.calibration.region_arrays import RegionArrays
from rigel.calibration.shared_length_law import LengthDecision, LengthTables
from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator, TranscriptGeometry
from rigel.frag_length_model import FragmentLengthModel
from rigel.index import TranscriptIndex
from rigel.report import build_report
from rigel.report.model import build_view_model
from rigel.report.substrate import load_substrate
from rigel.sim import ReadSimConfig, Scenario
from rigel.types import Strand

from _em_harness import _UNSPLICED_SENSE
from test_estimator import MockIndex
from test_report import _js_function, _write_substrate


def _one_law(pmf: np.ndarray) -> LengthTables:
    p = np.asarray(pmf, dtype=np.float64)
    return LengthTables(
        rna=p,
        gdna=p,
        gdna_uncaptured=p,
        decision=LengthDecision(captured=0.0, contrast=0.0, explained=0.0, noise=0.0, weight=0.0),
    )


def _write_fasta_and_gtf(tmp_path, seq: str, transcripts: list[tuple[str, str, int, int]]):
    """Write a minimal single-contig FASTA + single-exon GTF and build a Format-15 index."""
    fasta = tmp_path / "genome.fa"
    fasta.write_text(f">chr1\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fasta))

    lines = []
    for gid, tid, start, end in transcripts:
        # GTF is 1-based inclusive; inputs are 0-based half-open
        s1, e1 = start + 1, end
        attrs = (
            f'gene_id "{gid}"; gene_name "{gid}"; gene_type "protein_coding"; '
            f'transcript_id "{tid}"; transcript_type "protein_coding";'
        )
        lines.append(f"chr1\ttest\tgene\t{s1}\t{e1}\t.\t+\t.\t{attrs}\n")
        lines.append(f"chr1\ttest\ttranscript\t{s1}\t{e1}\t.\t+\t.\t{attrs}\n")
        lines.append(f"chr1\ttest\texon\t{s1}\t{e1}\t.\t+\t.\t{attrs}\n")
    gtf = tmp_path / "ann.gtf"
    gtf.write_text("".join(lines), encoding="utf-8")

    idx_dir = tmp_path / "index"
    TranscriptIndex.build(fasta, gtf, idx_dir, write_tsv=False)
    return TranscriptIndex.load(idx_dir)


# ---------------------------------------------------------------------------
# 1. Exact conditional effective length: unmasked & masked observable runs
# ---------------------------------------------------------------------------


def test_observable_conditional_eff_lengths_unmasked_exact(tmp_path):
    """Exact ``L_raw(ℓ) / F_rna(ℓ)`` on unmasked transcripts, ``NaN`` below ``w_min``, exact match above ``w_max``."""
    seq = "ACGT" * 2000  # 8000 bp, zero N gaps
    # Transcripts of lengths: 30 (<w_min), 49 (w_min-1), 50 (==w_min), 60 (lower tail), 250 (>w_max), 1500
    specs = [
        ("g_30", "t_30", 100, 130),
        ("g_49", "t_49", 300, 349),
        ("g_50", "t_50", 500, 550),
        ("g_60", "t_60", 700, 760),
        ("g_250", "t_250", 1000, 1250),
        ("g_1500", "t_1500", 2000, 3500),
    ]
    index = _write_fasta_and_gtf(tmp_path, seq, specs)
    ra = RegionArrays.from_index(index)

    # Smooth PMF supported strictly on [50, 200] (exact zeros for w < 50)
    pmf = np.zeros(301, dtype=np.float64)
    w = np.arange(50, 201, dtype=np.float64)
    weights = np.exp(-0.5 * ((w - 130.0) / 25.0) ** 2)
    pmf[50:201] = weights / weights.sum()

    tables = _one_law(pmf)
    frame = TranscriptFrame(index, ra, tables, price_shares=False)
    l_cond = observable_conditional_eff_lengths(frame, pmf)
    rna_fl = FragmentLengthModel.from_pmf(pmf, pmf.size - 1)
    l_eff = observable_fl_eff_lengths(frame, rna_fl)

    by_id = dict(zip(index.t_df["t_id"], l_cond, strict=True))
    eff_by_id = dict(zip(index.t_df["t_id"], l_eff, strict=True))

    # Below w_min = 50 -> NaN (NOT floored to 1, and unaffected by FragmentLengthModel tiny floor)
    assert np.isnan(by_id["t_30"])
    assert np.isnan(by_id["t_49"])

    # Exactly at w_min = 50 -> only w=50 fits -> 50 - 50 + 1 = 1.0
    assert by_id["t_50"] == pytest.approx(1.0, rel=1e-12)

    # Lower tail ℓ = 60: exact conditional expectation E[60 - w + 1 | 50 <= w <= 60]
    sub_w = np.arange(50, 61, dtype=np.float64)
    sub_p = pmf[50:61]
    expected_60 = float(np.sum(sub_p * (60.0 - sub_w + 1.0)) / np.sum(sub_p))
    assert by_id["t_60"] == pytest.approx(expected_60, rel=1e-12)
    assert 1.0 < by_id["t_60"] <= 60.0
    assert by_id["t_60"] > eff_by_id["t_60"]  # strictly larger than floored L_raw when F < 1

    # Above w_max = 200 -> F_rna(ℓ) == 1.0 -> L_cond == L_raw == effective_length
    assert by_id["t_250"] == pytest.approx(eff_by_id["t_250"], rel=1e-12)
    assert by_id["t_1500"] == pytest.approx(eff_by_id["t_1500"], rel=1e-12)

    # Zero-length mass at pmf[0] is dropped BEFORE normalizing (no 1/(1-p0) skew)
    pmf_with_p0 = pmf.copy()
    pmf_with_p0[0] = 0.25
    l_cond_p0 = observable_conditional_eff_lengths(frame, pmf_with_p0)
    np.testing.assert_allclose(l_cond_p0, l_cond, rtol=1e-12, atol=0.0, equal_nan=True)


def test_observable_conditional_eff_lengths_masked_runs(tmp_path):
    """Masked transcripts compute ``Σ L_raw(run) / F_rna(max(run))``, returning ``NaN`` when ``max(run) < w_min``."""
    # Place >= 100 N gaps (mask rule) to split specific transcripts into known observable runs.
    buf = list("ACGT" * 2000)  # 8000 bp
    # Transcript t_full: [200, 350) completely inside a 150-N gap [200, 350) -> 0 observable runs -> NaN
    buf[200:350] = ["N"] * 150
    # Transcript t_short_runs: [600, 780) with 100-N gap [640, 740) -> runs of 40 and 40 (< w_min=100) -> NaN
    buf[640:740] = ["N"] * 100
    # Transcript t_asym: [1000, 1300) with 100-N gap [1120, 1220) -> runs of 120 and 80 (r_max=120)
    buf[1120:1220] = ["N"] * 100
    # Transcript t_sym: [2000, 2400) with 100-N gap [2150, 2250) -> runs of 150 and 150 (r_max=150)
    buf[2150:2250] = ["N"] * 100
    # Transcript t_clean: [4000, 4500) untouched -> run of 500
    seq = "".join(buf)

    specs = [
        ("g_full", "t_full", 200, 350),
        ("g_short_runs", "t_short_runs", 600, 780),
        ("g_asym", "t_asym", 1000, 1300),
        ("g_sym", "t_sym", 2000, 2400),
        ("g_clean", "t_clean", 4000, 4500),
    ]
    index = _write_fasta_and_gtf(tmp_path, seq, specs)
    ra = RegionArrays.from_index(index)
    assert ra.unobservable.shape[0] == 4

    # Uniform PMF on [100, 200] (101 bins)
    pmf = np.zeros(251, dtype=np.float64)
    pmf[100:201] = 1.0 / 101.0
    frame = TranscriptFrame(index, ra, _one_law(pmf), price_shares=False)
    l_cond = observable_conditional_eff_lengths(frame, pmf)
    by_id = dict(zip(index.t_df["t_id"], l_cond, strict=True))

    assert np.isnan(by_id["t_full"])
    assert np.isnan(by_id["t_short_runs"])

    # t_asym: runs (120, 80); only 120 admits w in [100, 120]; E[120 - w + 1 | 100<=w<=120] = (21 + 1)/2 = 11.0
    assert by_id["t_asym"] == pytest.approx(11.0, rel=1e-12)

    # t_sym: two runs of 150 each; conditioned on w <= 150, starts = 2 * (150 - w + 1), mean = 2 * (51 + 1)/2 = 52.0
    assert by_id["t_sym"] == pytest.approx(52.0, rel=1e-12)

    # t_clean: 500 >= 200 -> F == 1 -> 500 - 150 + 1 = 351.0
    assert by_id["t_clean"] == pytest.approx(351.0, rel=1e-12)


# ---------------------------------------------------------------------------
# 2. Estimator DataFrames: tpm_cond, NaN handling, gene aggregation, straight-tpm freeze
# ---------------------------------------------------------------------------


def test_estimator_tpm_cond_nan_gene_aggregation_and_straight_tpm_freeze():
    """Verify ``tpm_cond`` in ``get_counts_df`` and ``get_gene_counts_df``, including NaN edges and straight-tpm freeze."""
    # 5 annotated transcripts across 4 genes + 1 synthetic nascent span (g4):
    #   g0: t0 (short, L_eff=1, L_cond=10), t1 (ultra-short, L_eff=1, L_cond=NaN, even with nonzero count!)
    #   g1: t2 (mRNA A, L_eff=1000, L_cond=1000)
    #   g2: t3 (mRNA B, L_eff=500, L_cond=500)
    #   g3: t4 (all-NaN gene, L_eff=1, L_cond=NaN)
    #   g4: t5 (synthetic span, excluded from annotated TPM & tpm_cond)
    index = MockIndex(
        num_transcripts=6,
        num_genes=5,
        t_to_g=[0, 0, 1, 2, 3, 4],
        t_to_strand=[int(Strand.POS)] * 6,
        g_to_strand=[int(Strand.POS)] * 5,
    )
    index.t_df.loc[5, "is_synthetic"] = True
    index.g_df.loc[4, "is_synthetic"] = True

    eff = np.array([1.0, 1.0, 1000.0, 500.0, 1.0, 1000.0])
    cond = np.array([10.0, np.nan, 1000.0, 500.0, np.nan, 1000.0])
    geom = TranscriptGeometry(
        effective_lengths=eff,
        effective_lengths_em=eff,
        conditional_effective_lengths=cond,
    )
    est = AbundanceEstimator(
        6,
        em_config=EMConfig(seed=42),
        geometry=geom,
        is_synthetic=index.t_df["is_synthetic"].values,
    )
    est.unambig_counts[0, _UNSPLICED_SENSE] = 50.0  # short RNA
    est.unambig_counts[1, _UNSPLICED_SENSE] = 5.0  # ultra-short < w_min (still NaN tpm_cond)
    est.unambig_counts[2, _UNSPLICED_SENSE] = 1000.0  # mRNA A -> rate 1.0
    est.unambig_counts[3, _UNSPLICED_SENSE] = 250.0  # mRNA B -> rate 0.5
    est.unambig_counts[4, _UNSPLICED_SENSE] = 3.0  # all-NaN gene
    est.unambig_counts[5, _UNSPLICED_SENSE] = 500.0  # synthetic span -> excluded

    tx = est.get_counts_df(index).set_index("transcript_id")
    genes = est.get_gene_counts_df(index).set_index("gene_id")

    # Straight tpm does not read the conditional lengths: with others in their place it is the same to the bit
    est_base = AbundanceEstimator(
        6,
        em_config=EMConfig(seed=42),
        geometry=TranscriptGeometry(
            effective_lengths=eff, effective_lengths_em=eff, conditional_effective_lengths=eff
        ),
        is_synthetic=index.t_df["is_synthetic"].values,
    )
    est_base.unambig_counts[:] = est.unambig_counts
    tx_base = est_base.get_counts_df(index).set_index("transcript_id")
    genes_base = est_base.get_gene_counts_df(index).set_index("gene_id")
    np.testing.assert_array_equal(tx["tpm"].to_numpy(), tx_base["tpm"].to_numpy())
    np.testing.assert_array_equal(tx["count"].to_numpy(), tx_base["count"].to_numpy())
    np.testing.assert_array_equal(genes["tpm"].to_numpy(), genes_base["tpm"].to_numpy())

    # NaN on undefined transcripts (t1, t4); finite transcripts sum to 1e6
    assert np.isnan(tx.loc["t1", "tpm_cond"])
    assert np.isnan(tx.loc["t4", "tpm_cond"])
    finite_tx = tx["tpm_cond"].dropna()
    assert len(finite_tx) == 3
    assert finite_tx.sum() == pytest.approx(1e6, rel=1e-12)

    # Exact values: rates = [50/10=5.0, 1000/1000=1.0, 250/500=0.5], sum = 6.5
    assert tx.loc["t0", "tpm_cond"] == pytest.approx(1e6 * 5.0 / 6.5, rel=1e-12)
    assert tx.loc["t2", "tpm_cond"] == pytest.approx(1e6 * 1.0 / 6.5, rel=1e-12)
    assert tx.loc["t3", "tpm_cond"] == pytest.approx(1e6 * 0.5 / 6.5, rel=1e-12)

    # mRNA pairwise ratio invariance: tpm_cond_A / tpm_cond_B == tpm_A / tpm_B exactly
    assert (tx.loc["t2", "tpm_cond"] / tx.loc["t3", "tpm_cond"]) == pytest.approx(
        tx.loc["t2", "tpm"] / tx.loc["t3", "tpm"], rel=1e-12
    )

    # Gene aggregation:
    # g0 has one finite (t0) and one NaN (t1) -> equals t0's tpm_cond (NOT NaN!)
    assert genes.loc["g0", "tpm_cond"] == pytest.approx(tx.loc["t0", "tpm_cond"], rel=1e-12)
    assert genes.loc["g1", "tpm_cond"] == pytest.approx(tx.loc["t2", "tpm_cond"], rel=1e-12)
    assert genes.loc["g2", "tpm_cond"] == pytest.approx(tx.loc["t3", "tpm_cond"], rel=1e-12)
    # g3 has ONLY NaN isoform t4 -> NaN
    assert np.isnan(genes.loc["g3", "tpm_cond"])
    assert genes["tpm_cond"].dropna().sum() == pytest.approx(1e6, rel=1e-12)


def test_the_conditional_lengths_have_no_stand_in():
    """A geometry without them is refused. Another length in their place would give a ``tpm_cond`` that is none, and
    nothing would show it."""
    eff = np.array([100.0, 200.0])
    with pytest.raises(TypeError, match="conditional_effective_lengths"):
        TranscriptGeometry(effective_lengths=eff, effective_lengths_em=eff)
    with pytest.raises(ValueError, match="conditional_effective_lengths"):
        AbundanceEstimator(
            2, em_config=EMConfig(seed=42), geometry=TranscriptGeometry(eff, eff, None)
        )


def test_estimator_tpm_cond_zero_count_and_validation():
    """Zero-count library gives ``0.0`` for finite ``L_cond`` and ``NaN`` for undefined; invalid lengths are refused."""
    index = MockIndex(
        num_transcripts=3,
        num_genes=2,
        t_to_g=[0, 0, 1],
        t_to_strand=[int(Strand.POS)] * 3,
        g_to_strand=[int(Strand.POS)] * 2,
    )
    geom = TranscriptGeometry(
        effective_lengths=np.array([100.0, 1.0, 1.0]),
        effective_lengths_em=np.array([100.0, 1.0, 1.0]),
        conditional_effective_lengths=np.array([100.0, np.nan, np.nan]),
    )
    est = AbundanceEstimator(3, em_config=EMConfig(seed=42), geometry=geom)
    tx = est.get_counts_df(index).set_index("transcript_id")
    genes = est.get_gene_counts_df(index).set_index("gene_id")

    assert tx.loc["t0", "tpm_cond"] == 0.0
    assert np.isnan(tx.loc["t1", "tpm_cond"])
    assert np.isnan(tx.loc["t2", "tpm_cond"])
    assert genes.loc["g0", "tpm_cond"] == 0.0  # has finite isoform t0
    assert np.isnan(genes.loc["g1", "tpm_cond"])  # all isoforms NaN

    for bad in ([100.0, 0.0, 50.0], [100.0, -5.0, 50.0], [100.0, np.inf, 50.0], [100.0, 50.0]):
        bad_geom = TranscriptGeometry(
            effective_lengths=np.array([100.0, 100.0, 100.0]),
            effective_lengths_em=np.array([100.0, 100.0, 100.0]),
            conditional_effective_lengths=np.array(bad),
        )
        with pytest.raises(ValueError, match="conditional_effective_lengths"):
            AbundanceEstimator(3, em_config=EMConfig(seed=42), geometry=bad_geom)


# ---------------------------------------------------------------------------
# 3. End-to-end pipeline, Feather/TSV/Parquet export & HTML report with NaN
# ---------------------------------------------------------------------------


def test_end_to_end_pipeline_export_and_report_with_short_and_nan_rna(tmp_path):
    """Full pipeline run with long mRNAs, a lower-tail short RNA, and an ultra-short ``< w_min`` RNA."""
    sc = Scenario("tpm_cond_e2e", genome_length=12000, seed=7, work_dir=tmp_path / "sim")
    # Two long multi-exon mRNAs (spliced reads train RNA FL model on [110, 350])
    sc.add_gene(
        "g_mrna_a",
        "+",
        [
            {
                "t_id": "t_mrna_a",
                "exons": [(500, 1000), (1500, 2000), (2500, 3000)],
                "abundance": 100,
            }
        ],
    )
    sc.add_gene(
        "g_mrna_b",
        "-",
        [
            {
                "t_id": "t_mrna_b",
                "exons": [(4000, 4500), (5000, 5500), (6000, 6500)],
                "abundance": 50,
            }
        ],
    )
    # Short single-exon RNA in lower FL tail (length 180 bp, high molar abundance like a snoRNA)
    sc.add_gene(
        "g_short",
        "+",
        [{"t_id": "t_short", "exons": [(7500, 7680)], "abundance": 5000}],
    )
    # Ultra-short single-exon RNA strictly below frag_min=110 (length 50 bp -> F_rna(50) == 0 -> NaN)
    sc.add_gene(
        "g_tiny",
        "+",
        [{"t_id": "t_tiny", "exons": [(8500, 8550)], "abundance": 0}],
    )
    sim_cfg = ReadSimConfig(
        frag_mean=220,
        frag_std=30,
        frag_min=110,
        frag_max=360,
        read_length=75,
        strand_specificity=1.0,
        seed=7,
    )
    sim_res = sc.build_oracle(n_fragments=2000, sim_config=sim_cfg)

    out = tmp_path / "quant_out"
    args = cli.build_parser().parse_args(
        [
            "quant",
            "--index",
            str(sim_res.index_dir),
            "--bam",
            str(sim_res.bam_path),
            "--threads",
            "1",
            "--seed",
            "42",
            "--assignment-mode",
            "fractional",
            "-o",
            str(out),
            "--tsv",
        ]
    )
    assert (args.func(args) or 0) == 0
    summary = json.loads((out / outputs.SUMMARY).read_text(encoding="utf-8"))
    assert summary["schema_version"] == outputs.SUMMARY_SCHEMA_VERSION == 13

    tx = pd.read_feather(out / "quant.feather").set_index("transcript_id")
    genes = pd.read_feather(out / "gene_quant.feather").set_index("gene_id")

    # Ultra-short transcript and gene have NaN tpm_cond (NOT floored), finite transcripts/genes sum to 1e6
    assert np.isnan(tx.loc["t_tiny", "tpm_cond"])
    assert np.isnan(genes.loc["g_tiny", "tpm_cond"])
    assert tx["tpm_cond"].dropna().sum() == pytest.approx(1e6, rel=1e-12)
    assert genes["tpm_cond"].dropna().sum() == pytest.approx(1e6, rel=1e-12)

    # Undefined exactly where no fragment can come from: the EM's length is 0 there and holds no fragment
    undefined = tx["tpm_cond"].isna()
    np.testing.assert_array_equal(undefined, tx["em_effective_length"] == 0.0)
    assert undefined.any() and tx.loc[undefined, "count"].sum() == 0.0

    # Short RNA in the lower FL tail has strictly smaller tpm_cond share than straight tpm
    assert tx.loc["t_short", "count"] > 0
    assert tx.loc["t_short", "tpm_cond"] < tx.loc["t_short", "tpm"]

    # Long mRNAs preserve exact pairwise ratio between tpm and tpm_cond
    assert (tx.loc["t_mrna_a", "tpm_cond"] / tx.loc["t_mrna_b", "tpm_cond"]) == pytest.approx(
        tx.loc["t_mrna_a", "tpm"] / tx.loc["t_mrna_b", "tpm"], rel=1e-12
    )

    # TSV writes empty field (never literal "nan") for NaN tpm_cond
    tsv_lines = (out / "quant.tsv").read_text(encoding="utf-8").splitlines()
    header = tsv_lines[0].split("\t")
    col_idx = header.index("tpm_cond")
    tiny_row = next(line.split("\t") for line in tsv_lines[1:] if line.startswith("t_tiny\t"))
    assert tiny_row[col_idx] == ""

    # rigel export to Parquet preserves NaN losslessly
    exp_dir = tmp_path / "exported"
    exp_args = cli.build_parser().parse_args(
        ["export", str(out), "--format", "parquet", "--output", str(exp_dir)]
    )
    assert (exp_args.func(exp_args) or 0) == 0
    pq_tx = pd.read_parquet(exp_dir / "quant.parquet").set_index("transcript_id")
    assert np.isnan(pq_tx.loc["t_tiny", "tpm_cond"])
    np.testing.assert_allclose(
        pq_tx["tpm_cond"].to_numpy(), tx["tpm_cond"].to_numpy(), rtol=0, atol=0, equal_nan=True
    )

    # rigel report builds strict-JSON HTML cleanly (even with NaN tpm_cond) and surfaces tpm_cond
    report_path = build_report(out)
    assert report_path.exists()
    vm = build_view_model(load_substrate(out))
    assert "tpm_cond_share" in vm["quant"]["short_rna"]
    assert vm["genes"]["has_tpm_cond"] is True


def test_report_handles_expressed_nan_tpm_cond_gene_json_safely(tmp_path):
    """An expressed gene with ``tpm_cond = NaN`` must serialize as ``null`` (strict JSON ``allow_nan=False``)."""
    d = _write_substrate(tmp_path / "run")
    gq = pd.read_feather(d / "gene_quant.feather")
    gq["tpm_cond"] = [45000.0, 40000.0, 1500.0, np.nan, 10000.0]
    gq.to_feather(d / "gene_quant.feather")

    pd.DataFrame(
        {
            "transcript_id": ["SNORD104", "TINY", "LONG1"],
            "effective_length": [1.0, 1.0, 1200.0],
            "count": [50.0, 2.0, 948.0],
            "tpm": [400_000.0, 20_000.0, 580_000.0],
            "tpm_cond": [100_000.0, np.nan, 900_000.0],
        }
    ).to_feather(d / "quant.feather")

    sub = load_substrate(d)
    vm = build_view_model(sub)
    # Strict JSON serialization succeeds (zero NaN leaked into view model)
    encoded = json.dumps(vm, allow_nan=False)
    assert encoded

    short = vm["quant"]["short_rna"]
    assert short["tpm_share"] == pytest.approx(0.42)
    assert short["tpm_cond_share"] == pytest.approx(0.10)

    # Row for MYC (index 3) has None in slot 9 (tpm_cond)
    by_id = {row[1]: row for row in vm["genes"]["rows"]}
    assert by_id["ENSG00003"][9] is None
    assert by_id["ENSG00000"][9] == pytest.approx(45000.0)
    assert build_report(d).exists()
    assert "TPM (cond)" in _js_function("geneTable")
    assert "tpm_cond" in _js_function("quantNote")
