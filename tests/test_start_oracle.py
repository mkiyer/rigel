"""Exhaustive 36,601-fragment Start Oracle tests for complete start & mask parity (#177, #189).

Verifies zero disagreement between scored fragment starts and effective lengths across all
annotated transcripts, synthetic nascent spans, genomic gDNA, calibration regions/boundaries/SJs,
``pi(w)``, locus priors, and targeted edge probes.
"""

from __future__ import annotations

import pytest

from _start_oracle import FRAG_LENGTHS, run_oracle


@pytest.fixture(scope="module")
def oracle() -> dict:
    return run_oracle()


def test_oracle_workload_totals(oracle: dict):
    assert oracle["n_enumerated_rna"] == 6524
    assert oracle["n_enumerated_gdna"] == 30068
    assert oracle["n_enumerated_probes"] == 9
    assert len(oracle["rna_transcripts"]) == 20
    assert len(oracle["nascent_spans"]) == 5


def test_unmasked_99n_twin_parity(oracle: dict):
    gap99 = oracle["rna_transcripts"]["T_GAP99"]
    assert gap99["expected_obs_starts"] == pytest.approx(118.5)
    assert gap99["em_effective_length"] == pytest.approx(118.5)
    assert gap99["scored_starts_total"] == pytest.approx(118.5)
    p = oracle["probes"]["probe_gap99_mate_gap_bridge"]
    assert p["placed"] == 1
    assert p["withheld_unobservable"] == 0
    assert p["em_rna_tids"] == ["T_GAP99"]


def test_clean_gdna_region_contained_parity(oracle: dict):
    assert oracle["clean_region_max_abs_err"] == pytest.approx(0.0, abs=1e-9)


def test_unmasked_sj_opportunity_parity(oracle: dict):
    for row in oracle["cal_sj_rows"]:
        if row["sj_idx"] == 5:
            continue
        assert row["diff_model_minus_drained"] == pytest.approx(0.0, abs=1e-6)


def test_masked_gdna_withheld_unobservable(oracle: dict):
    mg = oracle["gdna_by_mask"]["mate_gap_only"]
    mo = oracle["gdna_by_mask"]["mate_overlaps_mask"]
    assert mg["enumerated"] == 126
    assert mg["placed"] == 0
    assert mg["withheld_unobservable"] == 126
    assert mg["acc_deposited"] == 0
    assert mo["enumerated"] == 5670
    assert mo["placed"] == 0
    assert mo["withheld_unobservable"] == 5670
    assert mo["acc_deposited"] == 0
    p = oracle["probes"]["probe_gap100_mate_gap_bridge"]
    assert p["placed"] == 0
    assert p["withheld_unobservable"] == 1


def test_masked_annotated_and_nascent_rna_withheld(oracle: dict):
    for tid in ("T_GAP100", "T_GAP100_ZERO", "T_CHR2_GAP", "T_SJ_EXON_GAP"):
        row = oracle["rna_transcripts"][tid]
        assert row["scored_starts_masked"] == pytest.approx(0.0, abs=1e-9), tid
        assert row["scored_starts_total"] == pytest.approx(row["expected_obs_starts"], abs=1e-6), (
            tid
        )
    for row in oracle["nascent_spans"]:
        assert row["scored_starts_masked"] == pytest.approx(0.0, abs=1e-9), row["t_id"]
        assert row["em_len_minus_scored"] == pytest.approx(0.0, abs=1e-6), row["t_id"]


def test_calibration_alignable_region_and_masked_intron_boundary_parity(oracle: dict):
    assert oracle["cal_alignable_region_mismatches"] == []
    assert len(oracle["masked_intron_boundary_diffs"]) == 4
    for row in oracle["masked_intron_boundary_diffs"]:
        assert row["diff_crossing"] == pytest.approx(0.0, abs=1e-6), row
        assert row["diff_mass"] == pytest.approx(0.0, abs=1e-6), row


def test_intronic_gap_implicit_splice_and_soft_overhang(oracle: dict):
    sj4 = oracle["cal_sj_rows"][4]
    assert sj4["clean_rna_sj_p1"] == pytest.approx(122.0, abs=1e-6)
    p1 = oracle["probes"]["probe_1bp_overhang_implicit_skip_intron_gap"]
    assert p1["placed"] == 1
    assert p1["em_rna_tids"] == ["T_INTRON_GAP"]
    assert p1["em_gdna_eligible"] is False
    assert p1["cal_dep_sjs"] == [4]
    assert p1["cal_deferred"] == 0

    # 1-bp soft overhang into clean intron 1 while mate gap skips masked intron 2
    p2 = oracle["probes"]["probe_2intron_1bp_overhang_skips_gap2"]
    assert p2["placed"] == 1
    assert p2["withheld_unobservable"] == 0
    assert p2["em_rna_tids"] == ["T_2INTRON_GAP"]
    assert p2["em_gdna_eligible"] is False
    assert p2["cal_dep_sjs"] == [7]
    assert p2["cal_deferred"] == 0


def test_sj_reach_respects_unobservable_exon_mask(oracle: dict):
    sj5 = oracle["cal_sj_rows"][5]
    assert sj5["reach_lo"] == 100
    assert sj5["reach_hi"] == 200
    assert sj5["cal_sj_eff_length"] == pytest.approx(97.25, abs=1e-6)
    for row in oracle["cal_sj_rows"]:
        assert row["diff_model_minus_drained"] == pytest.approx(0.0, abs=1e-6), row


def test_sj_opportunity_pi_respects_unobservable_exon_mask(oracle: dict):
    for fl in FRAG_LENGTHS:
        row = oracle["cal_sj_pi_check"][fl]
        assert row["diff"] == pytest.approx(0.0, abs=1e-9), (fl, row)


def test_all_annotated_rna_unfloored_em_start_parity(oracle: dict):
    for tid, row in oracle["rna_transcripts"].items():
        assert row["em_effective_length"] == pytest.approx(row["expected_obs_starts"], abs=1e-6), (
            tid
        )
        assert row["em_len_minus_scored"] == pytest.approx(0.0, abs=1e-6), tid
        assert row["effective_length"] >= 1.0, tid
    assert oracle["rna_transcripts"]["T_SUB1"]["em_effective_length"] == pytest.approx(0.5)
    assert oracle["rna_transcripts"]["T_SUB1"]["effective_length"] == pytest.approx(1.0)
    for zero_tid in (
        "T_SHORT70",
        "T_SPLICE_SHORT",
        "T_ISOL80",
        "T_GAP100_ZERO",
        "T_CHR2_SHORT",
        "T_CHR2_GAP",
    ):
        assert oracle["rna_transcripts"][zero_tid]["em_effective_length"] == 0.0, zero_tid
        assert oracle["rna_transcripts"][zero_tid]["effective_length"] == 1.0, zero_tid


def test_isolated_short_gene_mate_gap_straddlers_route_to_em_gdna(oracle: dict):
    chk = oracle["isol80_straddle_check"]
    assert chk["total_straddling_pairs"] == 42
    assert chk["routed_intergenic"] == 0
    assert chk["routed_em_gdna"] == 42
    assert chk["routed_em_rna_finite"] == 0
    assert chk["routed_em_anchors_neginf"] == 42
    assert chk["gated"] == 0


def test_zero_start_rna_probes_gated_or_anchored(oracle: dict):
    p_spl = oracle["probes"]["probe_zero_start_spliced_det"]
    assert p_spl["gated"] == 1
    assert p_spl["det_tids"] == []
    assert p_spl["em_rna_tids"] == []

    p_unspl = oracle["probes"]["probe_zero_start_unspliced_T_SHORT70"]
    assert p_unspl["gated"] == 0
    assert p_unspl["em_rna_tids"] == []
    assert p_unspl["em_anchor_tids"] == ["T_SHORT70"]
    assert p_unspl["em_gdna_eligible"] is True


def test_all_loci_priors_gdna_eff_len_matches_em_starts(oracle: dict):
    rows = oracle["locus_gdna_rows"]
    assert len(rows) > 0
    for row in rows:
        assert row["priors_minus_em_gdna"] == pytest.approx(0.0, abs=1e-6), row
        assert row["block_minus_em_gdna"] == pytest.approx(0.0, abs=1e-6), row


def test_mate_gap_enclosed_genes_attached_even_when_mate_hits_adjacent_gene(oracle: dict):
    p_ab = oracle["probes"]["probe_mate1_hits_A_gap_encloses_B"]
    assert p_ab["em_rna_tids"] == ["T_NEAR_A"]
    assert p_ab["em_anchor_tids"] == ["T_NEAR_B"]
    assert p_ab["em_gdna_eligible"] is True

    p_cd = oracle["probes"]["probe_mate1_hits_C_gap_encloses_live_D"]
    assert p_cd["em_rna_tids"] == ["T_NEAR_C"]
    assert p_cd["em_anchor_tids"] == ["T_NEAR_D_LIVE"]
    assert p_cd["em_gdna_eligible"] is True


def test_partial_start_overhang_design_contract(oracle: dict):
    # Live short transcript (em_eff = 0.50 > 0) keeps soft UTR overhang pricing (DESIGN.md §9.1),
    # while large fl - L overhang pays >= (fl - L) * oh_log_pen (29 * log(0.1) = -66.8 nats vs gDNA),
    # crushing RNA posterior to < 1e-28, and strict --overhang-alpha 0 hard-gates it.
    assert oracle["rna_transcripts"]["T_SUB1"]["em_effective_length"] == pytest.approx(0.5)
    p = oracle["probes"]["probe_partial_start_overhang_T_SUB1"]
    assert p["em_rna_tids"] == ["T_SUB1"]
    assert p["em_gdna_eligible"] is True
    assert p["em_rna_lls"]["T_SUB1"] - p["em_gdna_ll"] < -60.0
    assert p["hard_overhang_gated"] == 1


def test_zero_opportunity_sj_excluded_from_priors_and_certification(oracle: dict):
    sj_check = oracle["sj_check"]
    assert sj_check["sj3_eff"] == 0.0
    assert sj_check["route_rate_max"] == 0.0
    assert sj_check["n_certified_slots"] == 0
    assert sj_check["priors_fragment_count"] == 0.0
