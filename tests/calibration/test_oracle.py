"""The CI check for the calibration oracle (``scripts/design/_oracle.py``).

The oracle's correctness rests on one identity: partitioning the sim BAM by true fragment origin and running the
production accumulator on each partition reproduces the full payload, because the accumulator deposits each fragment
independently. A tiny gDNA + annotated RNA + nascent scenario asserts that identity on every bank, so an accumulator change that
breaks per-fragment linearity fails here instead of corrupting the truth source every instrument reads. The other tests
cover the perfect-calibration lever built from the same partitions and the two frames the validator recognises: a
spliced deposit in the gdna partition is impossible before the drain and a recorded fact after it, while sum-to-full
raises in both.
"""

import dataclasses

import numpy as np
import pytest

from rigel.config import PipelineConfig
from rigel.sim import Scenario, ReadSimConfig, GDNAConfig

from _oracle import BANKS, ORIGINS, OracleTruth


@pytest.fixture(scope="module")
def oracle_scenario(tmp_path_factory):
    wd = tmp_path_factory.mktemp("oracle_scn")
    sc = Scenario("orc", genome_length=6000, seed=11, work_dir=wd / "sim")
    sc.add_gene("g1", "+", [{"t_id": "t1", "exons": [(400, 700), (1200, 1500)], "abundance": 60}])
    sc.add_gene("g2", "-", [{"t_id": "t2", "exons": [(3000, 3300), (3800, 4100)], "abundance": 40}])
    result = sc.build_oracle(
        n_rna_fragments=1500,
        gdna_fraction=1.0,
        nascent_abundance=20.0,
        sim_config=ReadSimConfig(
            frag_mean=180,
            frag_std=30,
            frag_min=80,
            frag_max=400,
            read_length=90,
            strand_specificity=0.99,
            seed=11,
        ),
        gdna_config=GDNAConfig(abundance=0.0, frag_mean=200, frag_std=40),
    )
    return result


def test_oracle_validates_and_partitions_sum_to_full(oracle_scenario, tmp_path):
    # from_bam runs the sum-to-full, channel-sanity and fragment-accounting checks internally and raises on any failure.
    orc = OracleTruth.from_bam(
        str(oracle_scenario.bam_path), oracle_scenario.index, PipelineConfig(), tmp_path, "orc"
    )

    # Every bank on all three axes sums to full exactly. Every bank is integer-valued, but six are float64, and float
    # addition across scanner threads can land a hair under an integer, so round before the integer cast: a real
    # one-fragment loss survives rounding, a 1e-14 re-association does not.
    for bank in BANKS:
        full = np.rint(np.asarray(getattr(orc.full, bank), np.float64)).astype(np.int64)
        parts = np.rint(
            sum(np.asarray(getattr(orc.parts[k], bank), np.float64) for k in ORIGINS)
        ).astype(np.int64)
        np.testing.assert_array_equal(parts, full, err_msg=f"{bank} does not sum to full")

    # gDNA is never spliced, on the contiguous-boundary spliced bank and on the sj axis.
    assert np.asarray(orc.parts["gdna"].boundary_spliced_count, np.int64).sum() == 0
    assert np.asarray(orc.parts["gdna"].sj_count, np.int64).sum() == 0

    # The scenario must exercise the RNA-only banks, or "gDNA is zero there" is vacuous.
    assert np.asarray(orc.full.sj_count, np.int64).sum() > 0

    # every read accounted for; gDNA and annotated RNA partitions both non-empty (scenario has both).
    assert orc.read_counts["gdna"] > 0 and orc.read_counts["annotated"] > 0


def test_oracle_override_conserves_mass_on_each_axis_separately(oracle_scenario, tmp_path):
    """The override masses must equal the full object count, checked per axis, not pooled: ``E`` and ``N`` differ by
    only ``n_refs``, so an error on the region axis could cancel an opposite one on the boundary axis.
    """
    from rigel.calibration.region_arrays import RegionArrays
    from rigel.calibration.substrate import CalibrationSubstrate

    orc = OracleTruth.from_bam(
        str(oracle_scenario.bam_path), oracle_scenario.index, PipelineConfig(), tmp_path, "orc2"
    )
    ra = RegionArrays.from_frame(
        oracle_scenario.index.regions_df, oracle_scenario.index.ref_name_to_id
    )
    ov = orc.override_masses(ra)
    full = CalibrationSubstrate.from_payload(orc.full, ra)

    # REGION axis: a region's contained population holds no spliced molecule, so its total is one bank.
    np.testing.assert_allclose(
        ov["count_gdna_region"] + ov["count_rna_region"],
        np.asarray(full.region_contained.count, np.float64).sum(1),
    )
    # BOUNDARY axis: unspliced + spliced, because count_rna_boundary is spliced-inclusive.
    np.testing.assert_allclose(
        ov["count_gdna_boundary"] + ov["count_rna_boundary"],
        np.asarray(full.boundary_unspliced.count, np.float64).sum(1)
        + np.asarray(full.boundary_spliced.count, np.float64).sum(1),
    )
    # SJ axis: never deconvolved, the flux verbatim.
    np.testing.assert_allclose(ov["count_rna_sj"], np.asarray(full.sj.count, np.float64).sum(1))


def test_the_oracle_result_is_a_valid_calibration_result(oracle_scenario, tmp_path):
    """``override_masses`` returns exactly the fields ``dataclasses.replace`` needs, so a schema rename it missed
    surfaces here rather than in the first A/B that used it."""
    import dataclasses

    from rigel.calibration.region_arrays import RegionArrays
    from rigel.calibration.result import CalibrationResult

    orc = OracleTruth.from_bam(
        str(oracle_scenario.bam_path), oracle_scenario.index, PipelineConfig(), tmp_path, "orc3"
    )
    ra = RegionArrays.from_frame(
        oracle_scenario.index.regions_df, oracle_scenario.index.ref_name_to_id
    )
    ov = orc.override_masses(ra)
    n, e, j = orc.full.n_regions, orc.full.n_boundaries, orc.full.n_sj
    blank = CalibrationResult(
        count_gdna_region=np.zeros(n),
        count_rna_region=np.zeros(n),
        unannotated_excess_region=np.zeros(n),
        count_gdna_boundary=np.zeros(e),
        count_rna_boundary=np.zeros(e),
        count_rna_spliced_boundary=np.zeros(e),
        # Geometry, not a split: the mean conserved fragment mass one crossing carries. 1.0 is the identity (a boundary
        # whose flanks both exceed every fragment length, where an incidence is a fragment), so a fixture that does not
        # exercise K-inflation states it explicitly.
        boundary_mass_per_crossing=np.ones(e),
        count_rna_sj=np.zeros(j),
        boundary_spliced_mass_per_crossing=np.ones(e),
        sj_mass_per_crossing=np.ones(j),
        sj_src_region=np.zeros(j, dtype=np.int64),
        sj_dst_region=np.zeros(j, dtype=np.int64),
        gdna_region_eff_len=np.ones(n),
        gdna_boundary_eff_len=np.ones(e),
        gdna_boundary_conserved_len=np.ones(e),
        gdna_frac_region=np.zeros(n),
        rna_pos_frac_region=np.zeros(n),
        rna_neg_frac_region=np.zeros(n),
        gdna_frac_boundary=np.zeros(e),
        rna_pos_frac_boundary=np.zeros(e),
        rna_neg_frac_boundary=np.zeros(e),
        gdna_density_global=0.0,
        gdna_bulk_density=None,
        gdna_capture_weight=1.0,
        gdna_capture_saturation=1.0,
        gdna_capture_efficiency_region=np.ones(n),
        gdna_capture_efficiency_boundary=np.ones(e),
        gdna_capture_resolved_region=np.ones(n, dtype=bool),
        rna_sense_frac=0.5,
        n_regions=n,
        n_boundaries=e,
        n_sj=j,
    )
    truth = dataclasses.replace(blank, **ov)  # __post_init__ re-validates every axis
    assert truth.count_rna_sj.sum() > 0


def _as_drained(payload):
    """The same payload marked as drained (a zero-filled DrainQC, which is what frame detection reads). The banks are
    untouched, so sum-to-full still holds and the tests vary only which frame the validator believes it is in.
    """
    from rigel.scan_payload import DrainQC

    qc = DrainQC(**{f.name: 0 for f in dataclasses.fields(DrainQC)})
    return dataclasses.replace(payload, drain=qc)


def test_the_undrained_frame_refuses_gdna_spliced_deposits(oracle_scenario, tmp_path):
    """In the pass-one (undrained) frame a spliced deposit in the gdna partition is physically impossible and must
    raise. The injection keeps sum-to-full intact (full and part move together), so the exact-zeros check is what fires.
    """
    orc = OracleTruth.from_bam(
        str(oracle_scenario.bam_path), oracle_scenario.index, PipelineConfig(), tmp_path, "orc_uz"
    )
    np.asarray(orc.parts["gdna"].boundary_spliced_count).flat[0] += 1
    np.asarray(orc.full.boundary_spliced_count).flat[0] += 1
    with pytest.raises(AssertionError, match="gdna partition has"):
        OracleTruth.from_parts(orc.full, orc.parts)


def test_drained_frame_records_the_leak_instead_of_refusing(oracle_scenario, tmp_path):
    """In the drained frame the same deposits are part of production's tally (the whole-library drain draws a spliced
    hypothesis for some true-gDNA fragments, independently of any lift ambiguity), so the oracle records them per bank
    instead of refusing to describe the frame the calibrator reads."""
    orc = OracleTruth.from_bam(
        str(oracle_scenario.bam_path), oracle_scenario.index, PipelineConfig(), tmp_path, "orc_dz"
    )
    np.asarray(orc.parts["gdna"].boundary_spliced_count).flat[0] += 3
    np.asarray(orc.full.boundary_spliced_count).flat[0] += 3
    np.asarray(orc.parts["gdna"].sj_count).flat[0] += 2
    np.asarray(orc.full.sj_count).flat[0] += 2
    truth = OracleTruth.from_parts(_as_drained(orc.full), orc.parts)
    assert truth.gdna_spliced_leak == {
        "boundary_spliced_count": 3,
        "sj_count": 2,
        "boundary_spliced_mass": 0.0,
        "sj_mass": 0.0,
    }
    assert truth.gdna_spliced_mass == 0.0


def test_the_drained_frame_enforces_sum_to_full(oracle_scenario, tmp_path):
    """The frame changes one check: sum-to-full is the lift's end-to-end identity and must keep raising in the drained
    frame."""
    orc = OracleTruth.from_bam(
        str(oracle_scenario.bam_path), oracle_scenario.index, PipelineConfig(), tmp_path, "orc_ds"
    )
    np.asarray(orc.parts["gdna"].region_contained_count).flat[0] += (
        1  # part only: breaks the identity
    )
    with pytest.raises(AssertionError, match="sum to full"):
        OracleTruth.from_parts(_as_drained(orc.full), orc.parts)


@pytest.mark.parametrize("bank", ["boundary_spliced_mass", "sj_mass"])
def test_pass_one_rejects_fractional_spliced_dna_even_without_a_count(
    bank, oracle_scenario, tmp_path
):
    truth = OracleTruth.from_bam(
        str(oracle_scenario.bam_path), oracle_scenario.index, PipelineConfig(), tmp_path, "orc_mass"
    )
    for payload in (truth.full, truth.parts["gdna"]):
        np.asarray(getattr(payload, bank)).flat[0] += 0.25
    with pytest.raises(AssertionError, match=bank):
        OracleTruth.from_parts(truth.full, truth.parts)
    assert truth.gdna_spliced_mass is None


def test_spliced_dna_mass_retains_fractional_shares(oracle_scenario, tmp_path):
    truth = OracleTruth.from_bam(
        str(oracle_scenario.bam_path),
        oracle_scenario.index,
        PipelineConfig(),
        tmp_path,
        "orc_shares",
    )
    for payload in (truth.full, truth.parts["gdna"]):
        np.asarray(payload.boundary_spliced_count).flat[0] += 3
        np.asarray(payload.boundary_spliced_mass).flat[0] += 0.75
        np.asarray(payload.sj_count).flat[:2] += 1
        np.asarray(payload.sj_mass).flat[:2] += 0.625
    drained = OracleTruth.from_parts(_as_drained(truth.full), truth.parts)
    assert drained.gdna_spliced_leak == {
        "boundary_spliced_count": 3,
        "sj_count": 2,
        "boundary_spliced_mass": 0.75,
        "sj_mass": 1.25,
    }
    assert drained.gdna_spliced_mass == 2.0


@pytest.mark.parametrize("value", [-0.125, np.nan])
def test_negative_or_nonfinite_spliced_dna_mass_is_invalid(value, oracle_scenario, tmp_path):
    truth = OracleTruth.from_bam(
        str(oracle_scenario.bam_path), oracle_scenario.index, PipelineConfig(), tmp_path, "orc_bad"
    )
    for payload in (truth.full, truth.parts["gdna"]):
        np.asarray(payload.sj_mass).flat[0] += value
    with pytest.raises(AssertionError, match="invalid mass"):
        OracleTruth.from_parts(_as_drained(truth.full), truth.parts)
