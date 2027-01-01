"""Shared-read transparency (``count_own``, ``shares_with``, ``shares_count``) and isoform own counts (#173, #156).

Verifies exact per-gene and per-transcript own-fragment accounting, top-competitor attribution,
leave-one-out stability (``|Δcount_own| <= 1.0``), strict bounds (``0 <= count_own <= count``,
``0 <= shares_count <= count - count_own``, ``Σ tx.count_own <= gene.count_own``), single- vs
multi-threaded mega-locus parity (fractional and sample), and end-to-end export/report compatibility.
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from rigel import cli, outputs
from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator, TranscriptGeometry
from rigel.locus_partition import view_and_free
from rigel.report import build_report
from rigel.sim import ReadSimConfig, Scenario
from rigel.types import Strand

from _em_harness import _UNSPLICED_SENSE, _make_locus_em_data
from test_estimator import MockIndex


def _run_em(
    index: MockIndex,
    units: list[list[tuple[int, float]]],
    *,
    mode: str = "vbem",
    assignment_mode: str = "fractional",
    n_threads: int = 1,
    seed: int = 42,
    eff_lens: np.ndarray | None = None,
    gdna_ll: float | None = None,
    gdna_prior: float = 0.0,
    unambig: dict[int, float] | None = None,
    pass_t_to_g: bool = True,
) -> AbundanceEstimator:
    """Build a single-locus EM problem from ``units`` (each a list of ``(t_idx, log_lik)``) and solve it."""
    n_t = index.num_transcripts
    lengths = (
        np.full(n_t, 1000.0, dtype=np.float64)
        if eff_lens is None
        else np.asarray(eff_lens, dtype=np.float64)
    )
    geom = TranscriptGeometry(
        effective_lengths=lengths,
        effective_lengths_em=lengths,
        conditional_effective_lengths=lengths,
    )
    est = AbundanceEstimator(
        n_t,
        em_config=EMConfig(
            mode=mode,
            assignment_mode=assignment_mode,
            n_threads=n_threads,
            seed=seed,
            iterations=1000,
        ),
        geometry=geom,
        is_synthetic=index.t_df["is_synthetic"].values,
        t_to_g=index.t_to_g_arr if pass_t_to_g else None,
        num_genes=index.num_genes if pass_t_to_g else None,
    )
    if unambig:
        for tid, cnt in unambig.items():
            est.unambig_counts[tid, _UNSPLICED_SENSE] = float(cnt)

    t_list = [[t for t, _ in u] for u in units]
    ll_list = [[ll for _, ll in u] for u in units]
    em_data, loci, gdna_prior_arr = _make_locus_em_data(
        t_list,
        log_liks_per_unit=ll_list,
        num_transcripts=n_t,
        include_gdna=gdna_ll is not None,
        gdna_log_lik=gdna_ll if gdna_ll is not None else -np.inf,
        gdna_prior_count=gdna_prior,
    )
    partitions = view_and_free(em_data, loci)
    est.run_batch_locus_em_partitioned(
        [partitions[i] for i in range(len(loci))],
        [loc.transcript_indices for loc in loci],
        gdna_prior_arr,
        gdna_eff_len=np.full(len(loci), 10000.0, dtype=np.float64),
    )
    return est


@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
@pytest.mark.parametrize("mode", ["vbem", "map"])
def test_smn1_smn2_paralog_sharing_and_vbem_collapse(mode, assignment_mode):
    """SMN1/SMN2 paralogs report exact ``count_own``, ``shares_with``, and ``shares_count`` even under VBEM collapse."""
    # Genes: g0=SMN1 (t0, t1), g1=SMN2 (t2, t3), g2=ACTB (t4), g3=SMN3 (t5)
    index = MockIndex(
        num_transcripts=6,
        num_genes=4,
        t_to_g=[0, 0, 1, 1, 2, 3],
        t_to_strand=[int(Strand.POS)] * 6,
        g_to_strand=[int(Strand.POS)] * 4,
        t_ids=["SMN1_a", "SMN1_b", "SMN2_a", "SMN2_b", "ACTB_a", "SMN3_a"],
        g_ids=["SMN1", "SMN2", "ACTB", "SMN3"],
        g_names=["SMN1", "SMN2", "ACTB", "SMN3"],
    )
    units: list[list[tuple[int, float]]] = []
    # 200 fragments shared equally between SMN1_a and SMN2_a
    units.extend([[(0, 0.0), (2, 0.0)]] * 200)
    # 10 fragments shared between SMN1_a and SMN3_a (minor competitor)
    units.extend([[(0, 0.0), (5, 0.0)]] * 10)
    # 5 fragments unique to SMN1_a (globally own to SMN1_a and SMN1)
    units.extend([[(0, 0.0)]] * 5)
    # 3 fragments shared between SMN1_a and SMN1_b (own to SMN1 gene, NOT own to either isoform!)
    units.extend([[(0, 0.0), (1, 0.0)]] * 3)
    # 40 fragments unique to ACTB_a
    units.extend([[(4, 0.0)]] * 40)

    est = _run_em(index, units, mode=mode, assignment_mode=assignment_mode)
    tx = est.get_counts_df(index).set_index("transcript_id")
    genes = est.get_gene_counts_df(index).set_index("gene_id")

    # Strict bounds everywhere
    assert np.all(tx["count_own"] >= 0.0)
    assert np.all(tx["count_own"] <= tx["count"])
    assert np.all(genes["count_own"] >= 0.0)
    assert np.all(genes["count_own"] <= genes["count"])
    assert np.all(genes["shares_count"] >= 0.0)
    assert np.all(genes["shares_count"] <= genes["count"] - genes["count_own"] + 1e-12)

    # Hierarchy: sum of isoform count_own <= gene count_own <= gene count
    tx_own_by_gene = tx.groupby("gene_id", observed=True)["count_own"].sum()
    for gid in genes.index:
        assert tx_own_by_gene[gid] <= genes.loc[gid, "count_own"] + 1e-12

    # SMN1 has 5 + 3 = 8 own fragments; SMN1_a has 5 own fragments, SMN1_b has 0 own fragments
    assert genes.loc["SMN1", "count_own"] == pytest.approx(8.0, abs=1e-10)
    assert tx.loc["SMN1_a", "count_own"] == pytest.approx(5.0, abs=1e-10)
    assert tx.loc["SMN1_b", "count_own"] == pytest.approx(0.0, abs=1e-10)
    assert genes.loc["SMN1", "shares_with"] == "SMN2"
    assert genes.loc["SMN1", "shares_count"] > 0.0

    # SMN2 has 0 own fragments; if it received any shared reads, its top competitor is SMN1 and shares_count == count
    assert genes.loc["SMN2", "count_own"] == pytest.approx(0.0, abs=1e-10)
    if genes.loc["SMN2", "count"] > 0.0:
        assert genes.loc["SMN2", "shares_with"] == "SMN1"
        assert genes.loc["SMN2", "shares_count"] == pytest.approx(
            genes.loc["SMN2", "count"], rel=1e-12
        )

    # ACTB is completely unshared
    assert genes.loc["ACTB", "count"] == pytest.approx(40.0, abs=1e-10)
    assert genes.loc["ACTB", "count_own"] == pytest.approx(40.0, abs=1e-10)
    assert tx.loc["ACTB_a", "count_own"] == pytest.approx(40.0, abs=1e-10)
    assert genes.loc["ACTB", "shares_with"] == ""
    assert genes.loc["ACTB", "shares_count"] == 0.0


def test_leave_one_out_moves_count_own_by_at_most_one_even_when_em_flips_paralogs():
    """Leaving out any single read pair moves ``count_own`` by ``<= 1.0``, even at a VBEM tipping point."""
    index = MockIndex(
        num_transcripts=3,
        num_genes=2,
        t_to_g=[0, 0, 1],
        t_to_strand=[int(Strand.POS)] * 3,
        g_to_strand=[int(Strand.POS)] * 2,
        t_ids=["SMN1_a", "SMN1_b", "SMN2_a"],
        g_ids=["SMN1", "SMN2"],
        g_names=["SMN1", "SMN2"],
    )
    # Near-tie paralogs under VBEM: 400 shared units + 2 own units on SMN1_a + 1 own on SMN1_{a,b} + 2 own on SMN2_a.
    # Slightly shorter SMN2_a (999.9 vs 1000.0) puts VBEM right on a knife-edge where dropping 1 own read flips SMN1/SMN2!
    base_units: list[list[tuple[int, float]]] = (
        [[(0, 0.0), (2, 0.0)]] * 400
        + [[(0, 0.0)]] * 2
        + [[(0, 0.0), (1, 0.0)]] * 1
        + [[(2, 0.0)]] * 2
    )
    eff = np.array([1000.0, 1000.0, 999.9], dtype=np.float64)

    est_full = _run_em(index, base_units, mode="vbem", assignment_mode="fractional", eff_lens=eff)
    g_full = est_full.get_gene_counts_df(index).set_index("gene_id")
    t_full = est_full.get_counts_df(index).set_index("transcript_id")

    # Drop one of each unit type: a shared unit (0), an SMN1_a-own unit (400), an SMN1-gene-own unit (402), an SMN2-own unit (403)
    max_total_flip = 0.0
    for drop_idx in (0, 400, 402, 403):
        loo_units = base_units[:drop_idx] + base_units[drop_idx + 1 :]
        est_loo = _run_em(index, loo_units, mode="vbem", assignment_mode="fractional", eff_lens=eff)
        g_loo = est_loo.get_gene_counts_df(index).set_index("gene_id")
        t_loo = est_loo.get_counts_df(index).set_index("transcript_id")

        max_total_flip = max(max_total_flip, float((g_full["count"] - g_loo["count"]).abs().max()))
        assert float((g_full["count_own"] - g_loo["count_own"]).abs().max()) <= 1.0 + 1e-12
        assert float((t_full["count_own"] - t_loo["count_own"]).abs().max()) <= 1.0 + 1e-12

    # Confirm the scenario actually triggered a large EM paralog swing (>50 reads) while count_own moved <= 1.0!
    assert max_total_flip > 50.0


def test_multi_isoform_cltc_style_own_fragment_certainty():
    """#156 gate: when VBEM collapses isoform B to 0, isoform A's ``count_own`` reports ONLY the 3 unique fragments."""
    # Single gene CLTC with 2 annotated isoforms (t0, t1) + 1 synthetic nascent span (t2 -> g1 synthetic)
    index = MockIndex(
        num_transcripts=3,
        num_genes=2,
        t_to_g=[0, 0, 1],
        t_to_strand=[int(Strand.POS)] * 3,
        g_to_strand=[int(Strand.POS)] * 2,
        t_ids=["CLTC_X", "CLTC_Y", "RIGEL_NASCENT_CLTC"],
        g_ids=["CLTC", "RIGEL_NASCENT_CLTC"],
        g_names=["CLTC", "RIGEL_NASCENT_CLTC"],
    )
    index.t_df.loc[2, "is_synthetic"] = True
    index.g_df.loc[1, "is_synthetic"] = True

    # 500 reads shared by CLTC_X and CLTC_Y (slightly shorter X wins all 500 under VBEM), plus 3 unique to CLTC_X
    units = [[(0, 0.0), (1, 0.0), (2, -5.0)]] * 500 + [[(0, 0.0), (2, -5.0)]] * 3
    eff = np.array([5000.0, 5001.0, 50000.0], dtype=np.float64)
    est = _run_em(index, units, mode="vbem", assignment_mode="fractional", eff_lens=eff)
    tx = est.get_counts_df(index).set_index("transcript_id")
    genes = est.get_gene_counts_df(index).set_index("gene_id")

    # CLTC_X absorbed ~503 fragments, but only ~3 are uniquely its own!
    assert tx.loc["CLTC_X", "count"] > 495.0
    assert tx.loc["CLTC_X", "count_own"] <= 3.0 + 1e-9
    assert tx.loc["CLTC_X", "count_own"] > 2.9
    assert tx.loc["CLTC_Y", "count_own"] == 0.0
    # At gene level, all ~503 annotated fragments belong to CLTC alone (synthetic span is not a competing gene)
    assert genes.loc["CLTC", "count_own"] == pytest.approx(genes.loc["CLTC", "count"], rel=1e-12)
    assert genes.loc["CLTC", "shares_with"] == ""
    assert genes.loc["CLTC", "shares_count"] == 0.0


@pytest.mark.parametrize("assignment_mode", ["fractional", "sample"])
def test_parallel_mega_locus_matches_single_thread_and_preserves_counts_bit_for_bit(
    assignment_mode,
):
    """Parallel mega-locus path (``n_threads=4``) matches ``n_threads=1`` and keeps counts/TPM bit-exact."""
    rng = np.random.default_rng(123)
    n_genes = 10
    n_tx = 20
    t_to_g = [i // 2 for i in range(n_tx)]
    index = MockIndex(
        num_transcripts=n_tx,
        num_genes=n_genes,
        t_to_g=t_to_g,
        t_to_strand=[int(Strand.POS)] * n_tx,
        g_to_strand=[int(Strand.POS)] * n_genes,
        g_ids=[f"G{i:02d}" for i in range(n_genes)],
    )
    # 9,000 units (> ROWS_PER_TASK=4096) mixing single-tx, intra-gene, cross-gene 2-way, and 6-gene repeat classes
    units: list[list[tuple[int, float]]] = []
    units.extend([[(0, 0.0)]] * 500)
    units.extend([[(0, 0.0), (1, 0.0)]] * 600)
    units.extend([[(0, 0.0), (2, -0.1)]] * 1500)
    units.extend([[(2, 0.0), (4, 0.0), (6, 0.0), (8, 0.0), (10, 0.0), (12, 0.0)]] * 2500)
    for _ in range(3900):
        k = int(rng.integers(1, 5))
        ts = sorted(rng.choice(n_tx, size=k, replace=False).tolist())
        units.append([(t, float(-rng.uniform(0.0, 2.0))) for t in ts])

    est_1 = _run_em(
        index, units, assignment_mode=assignment_mode, n_threads=1, gdna_ll=-3.0, gdna_prior=20.0
    )
    est_4 = _run_em(
        index, units, assignment_mode=assignment_mode, n_threads=4, gdna_ll=-3.0, gdna_prior=20.0
    )
    est_no = _run_em(
        index,
        units,
        assignment_mode=assignment_mode,
        n_threads=4,
        gdna_ll=-3.0,
        gdna_prior=20.0,
        pass_t_to_g=False,
    )

    tx1, tx4, tx_no = (
        est_1.get_counts_df(index),
        est_4.get_counts_df(index),
        est_no.get_counts_df(index),
    )
    g1, g4, g_no = (
        est_1.get_gene_counts_df(index),
        est_4.get_gene_counts_df(index),
        est_no.get_gene_counts_df(index),
    )

    # Counts & TPM bit-for-bit invariant whether sharing accounting is enabled or disabled
    np.testing.assert_array_equal(tx4["count"].to_numpy(), tx_no["count"].to_numpy())
    np.testing.assert_array_equal(tx4["tpm"].to_numpy(), tx_no["tpm"].to_numpy())
    np.testing.assert_array_equal(g4["count"].to_numpy(), g_no["count"].to_numpy())
    np.testing.assert_array_equal(g4["tpm"].to_numpy(), g_no["tpm"].to_numpy())

    # 1-thread vs 4-thread parity
    np.testing.assert_allclose(
        tx1["count_own"].to_numpy(), tx4["count_own"].to_numpy(), rtol=1e-11, atol=1e-11
    )
    np.testing.assert_allclose(
        g1["count_own"].to_numpy(), g4["count_own"].to_numpy(), rtol=1e-11, atol=1e-11
    )
    np.testing.assert_allclose(
        g1["shares_count"].to_numpy(), g4["shares_count"].to_numpy(), rtol=1e-11, atol=1e-11
    )
    assert g1["shares_with"].tolist() == g4["shares_with"].tolist()

    # Strict invariants on every row
    assert np.all(tx4["count_own"] <= tx4["count"])
    assert np.all(g4["count_own"] <= g4["count"])
    assert np.all(g4["shares_count"] <= g4["count"] - g4["count_own"] + 1e-12)


def test_tie_breaking_deterministic_silent_gdna_and_neg_inf_candidates():
    """Exact tie breaks by ascending ``gene_id``; silent gDNA yields 0 ``count_own``; ``-inf`` candidate is ignored."""
    # Unsorted gene_ids in index: index 0="GENE_B", index 1="GENE_C", index 2="GENE_A", index 3="SILENT"
    index = MockIndex(
        num_transcripts=4,
        num_genes=4,
        t_to_g=[0, 1, 2, 3],
        t_to_strand=[int(Strand.POS)] * 4,
        g_to_strand=[int(Strand.POS)] * 4,
        t_ids=["t_b", "t_c", "t_a", "t_silent"],
        g_ids=["GENE_B", "GENE_C", "GENE_A", "SILENT"],
        g_names=["GENE_B", "GENE_C", "GENE_A", "SILENT"],
    )
    # 100 units equally shared by GENE_B, GENE_C, GENE_A (all tie on shared mass -> GENE_A wins alphabetically!)
    # 5 units on GENE_B where GENE_C has -inf log-lik -> strictly own to GENE_B!
    # 50 unspliced gDNA units on SILENT where gDNA dominates (ll=0 for gDNA, -20 for t_silent) -> count_own == 0!
    units = (
        [[(0, 0.0), (1, 0.0), (2, 0.0)]] * 100
        + [[(0, 0.0), (1, float("-inf"))]] * 5
        + [[(3, -30.0)]] * 50
    )
    est = _run_em(
        index, units, mode="map", assignment_mode="fractional", gdna_ll=0.0, gdna_prior=50.0
    )
    genes = est.get_gene_counts_df(index).set_index("gene_id")

    # GENE_B shares equally with GENE_A and GENE_C -> tie broken by ascending gene_id -> "GENE_A"
    assert genes.loc["GENE_B", "shares_with"] == "GENE_A"
    # The 5 units with -inf on GENE_C are NOT treated as shared with GENE_C
    assert genes.loc["GENE_B", "count_own"] > 0.0
    # SILENT gene got ~0 RNA from the 50 gDNA reads -> count_own <= count << 1 (never 50!)
    assert genes.loc["SILENT", "count_own"] <= genes.loc["SILENT", "count"]
    assert genes.loc["SILENT", "count_own"] < 0.01


def test_end_to_end_pipeline_paralog_and_export_roundtrip(tmp_path):
    """Full ``rigel quant --tsv``, ``rigel export --format parquet``, and ``rigel report`` with shared-read columns."""
    sc = Scenario("shared_reads_e2e", genome_length=12000, seed=11, work_dir=tmp_path / "sim")
    sc.add_gene(
        "g_multi",
        "+",
        [
            {"t_id": "t_long", "exons": [(500, 1000), (1500, 2000), (2500, 3000)], "abundance": 80},
            {"t_id": "t_short", "exons": [(500, 1000), (2500, 3000)], "abundance": 40},
        ],
    )
    sc.add_gene(
        "g_solo",
        "-",
        [{"t_id": "t_solo", "exons": [(6000, 6500), (7000, 7500)], "abundance": 60}],
    )
    sim_cfg = ReadSimConfig(
        frag_mean=200,
        frag_std=25,
        frag_min=100,
        frag_max=350,
        read_length=75,
        strand_specificity=1.0,
        seed=11,
    )
    sim_res = sc.build_oracle(n_fragments=1000, sim_config=sim_cfg)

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

    assert "count_own" in tx.columns
    assert {"count_own", "shares_with", "shares_count"} <= set(genes.columns)

    # g_multi has 2 isoforms sharing exons 1 & 3 -> sum(tx count_own) < gene count_own == gene count!
    assert genes.loc["g_multi", "count_own"] == pytest.approx(
        genes.loc["g_multi", "count"], rel=1e-12
    )
    assert tx.loc[["t_long", "t_short"], "count_own"].sum() < genes.loc["g_multi", "count_own"]
    assert tx.loc["t_long", "count_own"] > 0.0
    assert tx.loc["t_short", "count_own"] > 0.0

    # g_solo has 1 isoform and no competing gene -> tx.count_own == gene.count_own == gene.count!
    assert tx.loc["t_solo", "count_own"] == pytest.approx(genes.loc["g_solo", "count"], rel=1e-12)
    assert genes.loc["g_solo", "count_own"] == pytest.approx(
        genes.loc["g_solo", "count"], rel=1e-12
    )
    assert genes.loc["g_solo", "shares_with"] == ""
    assert genes.loc["g_solo", "shares_count"] == 0.0

    # Parquet export and HTML report succeed cleanly
    exp = tmp_path / "exp"
    exp_args = cli.build_parser().parse_args(
        ["export", str(out), "--format", "parquet", "--output", str(exp)]
    )
    assert (exp_args.func(exp_args) or 0) == 0
    pq_g = pd.read_parquet(exp / "gene_quant.parquet").set_index("gene_id")
    assert pq_g.loc["g_solo", "shares_with"] == ""
    assert build_report(out).exists()
