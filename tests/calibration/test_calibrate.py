"""`calibrate()`: the schema and the structural invariants of one single-pass calibration.

These pin the mechanics: a valid result, conservation on each axis, bounded masses, a sane exposure, κ_rna's provenance
and the confidence knob. Converged biology (paralog rescue, exon→RNA) needs realistic data and belongs to the scenario
suite. Every expected number is arithmetic on ``_synthetic.make_synthetic_payload``'s banks rather than a recorded
output, so a solver change moves the composition but never the totals, and an axis change fails immediately. The three
axes have three different lengths (3 regions / 2 boundaries / 1 sj), so an axis mix-up cannot pass.
"""

from __future__ import annotations

import numpy as np
import pytest
from _synthetic import (
    spike_pmf,
    make_strand_models,
    make_synthetic_sj,
    make_synthetic_payload,
)

from rigel.calibration import calibrate
from rigel.calibration.result import CalibrationResult
from rigel.config import CalibrationConfig

# region_contained_count summed over the two genome-strand columns: [10+2, 1+20, 7+8]
REGION_TOTAL = np.array([12.0, 21.0, 15.0])
# boundary_unspliced + boundary_spliced: [4+1, 2+3] + [0+0, 6+0]
BOUNDARY_TOTAL = np.array([5.0, 11.0])
BOUNDARY_SPLICED = np.array([0.0, 6.0])
SJ_FLUX = np.array([13.0])  # sj_count [9, 4]


def _run(config=None, sj=None, strand=None, diagnostics=None):
    payload, ra = make_synthetic_payload()
    return calibrate(
        payload=payload,
        region_arrays=ra,
        strand_model=make_strand_models(0.95, 40) if strand is None else strand,
        gdna_fl_pmf=spike_pmf(),
        rna_fl_pmf=spike_pmf(),  # a valid pmf; these tests pin mechanics, not the splice fraction
        config=config or CalibrationConfig(),
        diagnostics=diagnostics,
        sj=make_synthetic_sj() if sj is None else sj,
        boundary_flags=np.zeros(int(payload.n_boundaries), np.uint16),
    )


def test_returns_valid_result_on_all_three_axes():
    result = _run()
    assert isinstance(result, CalibrationResult)
    assert (result.n_regions, result.n_boundaries, result.n_sj) == (3, 2, 1)


def test_mass_conserved_per_region():
    """A region's gDNA + RNA equals its contained count. There is no spliced term to add: the
    accumulator credits ``region_contained`` only when the fragment used no sj."""
    result = _run()
    np.testing.assert_allclose(result.count_gdna_region + result.count_rna_region, REGION_TOTAL)


def test_mass_conserved_per_boundary_including_the_spliced_crossings():
    """A boundary's gDNA + RNA equals unspliced + spliced. ``count_rna_boundary`` is spliced-inclusive (a certified-RNA
    crossing is RNA whatever the unspliced mixture resolves to, since gDNA cannot splice), so dropping it would lose 6
    of boundary 1's 11 fragments."""
    result = _run()
    np.testing.assert_allclose(
        result.count_gdna_boundary + result.count_rna_boundary, BOUNDARY_TOTAL
    )
    np.testing.assert_allclose(result.count_rna_spliced_boundary, BOUNDARY_SPLICED)
    assert np.all(result.count_rna_boundary >= result.count_rna_spliced_boundary - 1e-9)


def test_sj_flux_is_exported_verbatim_and_never_deconvolved():
    """A sj boundary is pure mature RNA by construction, so there is nothing to split: the result carries ``sj_count``
    summed over the genome-strand columns, exactly. It is a different population from ``count_rna_spliced_boundary`` (a
    molecule that jumped rather than crossed contiguously), and the two differ widely even in this toy.
    """
    result = _run()
    np.testing.assert_array_equal(result.count_rna_sj, SJ_FLUX)


def test_the_result_names_the_two_regions_each_sj_joins():
    """The sj axis alone cannot say where an sj is, so the result carries the splice graph's own answer, unswapped: the
    fixture's sj runs region 0 → region 2, and a consumer placing its conserved mass on a locus reads those."""
    result = _run()
    np.testing.assert_array_equal(result.sj_src_region, [0])
    np.testing.assert_array_equal(result.sj_dst_region, [2])


def test_the_conserved_sj_mass_recovers_the_accumulators_own_sj_mass_bank():
    """``sj_conserved_mass`` is ``sj_count × (sj_mass / sj_count)``, so it must come back as ``sj_mass`` itself, the
    bank the scanner wrote. The fixture's sj carries 13 incidences against an ``sj_mass`` of 1.3, so the two cannot
    coincide.
    """
    payload, _ = make_synthetic_payload()
    result = _run()
    # Summed over the strand columns: `sj_mass` is per strand and `substrate` folds it, because the incidence→fragment
    # conversion has no strand in it. This pins the fold as well as the conversion, and the fixture's columns are
    # unequal (0.9 / 0.4), so a fold that took one column or their mean cannot pass.
    np.testing.assert_allclose(
        result.sj_conserved_mass, payload.sj_mass.sum(axis=1), rtol=0, atol=1e-12
    )
    assert payload.sj_mass[0, 0] != payload.sj_mass[0, 1], (
        "the fixture cannot separate the fold rules"
    )
    # The incidence is 10× the mass here, so the test cannot pass by accident.
    assert not np.allclose(payload.sj_mass.sum(axis=1), SJ_FLUX)


def test_masses_bounded_by_their_own_totals():
    result = _run()
    for g, tot in (
        (result.count_gdna_region, REGION_TOTAL),
        (result.count_gdna_boundary, BOUNDARY_TOTAL),
    ):
        assert np.all(g >= -1e-9)
        assert np.all(g <= tot + 1e-9)


def test_an_intergenic_region_is_all_gdna():
    """Region 2 carries no exon or intron bit, so no RNA can be contained in it: a structural lock, not an inference.
    ``count_rna_region[2] == 0`` exactly; a floored or smoothed answer would manufacture RNA where the annotation says
    none exists.
    """
    result = _run()
    assert result.count_rna_region[2] == 0.0
    assert result.count_gdna_region[2] == REGION_TOTAL[2]


# --- the two geometric supports ---------------------------------------------------------------


def test_the_supports_are_the_two_frames_of_one_formula_family():
    """Arithmetic, not a recorded number. Every region is 100 bp and the gDNA pmf is a delta at 50::

        contained  E_f[(100 − 50 + 1)+]                    = 51   starts that fit inside
        crossing   E_f[min(w−1, R_lo, R_hi, ...)] at R = ∞  = 49   offsets that span the boundary

    The two differ by 2 and neither is the region length: ``region_size_bp`` ignores the fit-inside constraint and
    ``mean_FL`` ignores the ``−1``.
    """
    result = _run()
    np.testing.assert_allclose(result.gdna_region_eff_len, [51.0, 51.0, 51.0])
    np.testing.assert_allclose(result.gdna_boundary_eff_len, [49.0, 49.0])


def test_gdna_density_global_is_a_ratio_of_sums_over_both_axes():
    """Σ gDNA mass / Σ gDNA support, pooled across regions and boundaries, never a mean of per-object ratios, which
    differs whenever the supports differ."""
    result = _run()
    expected = (result.count_gdna_region.sum() + result.count_gdna_boundary.sum()) / (
        result.gdna_region_eff_len.sum() + result.gdna_boundary_eff_len.sum()
    )
    assert result.gdna_density_global == pytest.approx(expected)


# --- library scalars --------------------------------------------------------------------------


def _strand_models_from(n_sense, n_antisense):
    """A real :class:`StrandModels` from a hand-built per-sj table, every sj on the + motif strand."""
    from rigel.strand_model import SJStrandTable, StrandModel, StrandModels
    from rigel.types import Strand

    n = len(n_sense)
    table = SJStrandTable(
        ref_id=np.zeros(n, dtype=np.int32),
        start=np.arange(n, dtype=np.int64) * 1000,
        end=np.arange(n, dtype=np.int64) * 1000 + 100,
        motif_strand=np.full(n, int(Strand.POS), dtype=np.int8),
        n_sense=np.asarray(n_sense, dtype=np.int64),
        n_antisense=np.asarray(n_antisense, dtype=np.int64),
    )
    return StrandModels(exonic_spliced=StrandModel.from_sj_table(table))


def test_an_empty_spliced_census_calibrates_as_unstranded():
    """No spliced read gives κ = ½ and a dead strand channel, never an exception: calibration must work with no RNA."""
    from rigel.calibration.strand_balance import strand_discriminability

    result = _run(strand=_strand_models_from([], []))
    assert result.rna_sense_frac == 0.5
    assert strand_discriminability(result.rna_sense_frac, 0) == 0.0


@pytest.mark.parametrize("sense", [0.4, 0.6])
@pytest.mark.parametrize("refits", [0, 2])
def test_silent_strand_channel_uses_half_throughout_calibration(sense, refits):
    """Sampling noise around one half cannot give any composition information once the channel is off."""
    from rigel.calibration.diagnostics import CalibrationDiagnostics
    from rigel.calibration.strand_balance import fit_strand_balance

    model = make_strand_models(sense, 40)
    balance = fit_strand_balance(model)
    assert balance.rna_sense_frac != 0.5 and not balance.live
    config = CalibrationConfig(calib_refit_iters=refits)
    diagnostics = CalibrationDiagnostics()
    observed = _run(config, strand=model, diagnostics=diagnostics)
    assert diagnostics.rna_sense_frac == balance.rna_sense_frac
    neutral = _run(config, strand=make_strand_models(0.5, 40))
    for axis in ("region", "boundary"):
        for family in ("gdna", "rna_pos", "rna_neg"):
            field = f"{family}_frac_{axis}"
            np.testing.assert_array_equal(getattr(observed, field), getattr(neutral, field))
    assert observed.rna_sense_frac == neutral.rna_sense_frac == 0.5


def test_kappa_matches_strand_balance():
    # κ_rna is the posterior-predictive strand fit; the calibrator passes it through.
    from rigel.calibration.strand_balance import fit_strand_balance

    sb = fit_strand_balance(make_strand_models(0.95, 40))
    assert _run().rna_sense_frac == sb.rna_sense_frac


def test_density_and_supports_sane():
    result = _run()
    assert np.isfinite(result.gdna_density_global) and result.gdna_density_global >= 0.0
    for arr in (result.gdna_region_eff_len, result.gdna_boundary_eff_len):
        assert np.all(np.isfinite(arr)) and np.all(arr >= 0.0)
    assert 0.0 <= result.rna_sense_frac <= 1.0


# --- the sj axis is checked, not assumed ------------------------------------------------


def test_a_mismatched_sj_axis_is_refused():
    """A sj axis built against a different graph would place every splice on the wrong boundary with a plausible shape
    and nothing downstream faulting, so it is refused at the door."""
    from rigel.calibration.splice_graph import SpliceJunctionGeometry

    empty = SpliceJunctionGeometry(
        src_region=np.zeros(0, dtype=np.int64),
        dst_region=np.zeros(0, dtype=np.int64),
        strand=np.zeros(0, dtype=np.int8),
        reach_lo=np.zeros(0),
        reach_hi=np.zeros(0),
    )
    with pytest.raises(ValueError, match="sj axis"):
        _run(sj=empty)  # the payload declares one sj; an empty axis is not it


def test_the_sj_axis_length_is_what_is_checked_not_its_content():
    from rigel.calibration.splice_graph import SpliceJunctionGeometry
    from rigel.types import Strand

    two = SpliceJunctionGeometry(
        src_region=np.array([0, 0], dtype=np.int64),
        dst_region=np.array([2, 2], dtype=np.int64),
        strand=np.full(2, int(Strand.POS), dtype=np.int8),
        reach_lo=np.full(2, 100.0),
        reach_hi=np.full(2, 100.0),
    )
    with pytest.raises(ValueError, match="2 splice junctions but the payload has 1"):
        _run(sj=two)


def test_the_logodds_window_has_one_source_the_config(monkeypatch):
    """``CalibrationConfig.sweep_logodds_window`` is the window's one source. No consumer carries a default of its own,
    and ``calibrate`` hands the configured value to every initial belief and to the prior-free sweep, at the lattice
    size the step gives it; a fitted prior can only widen a later sweep's bracket. The window here is not the shipped
    one, so a consumer that reads a literal instead of the config fails. Perturbation: a default restored on any
    consumer fails the first assertion, and a call that drops the configured window fails the second."""
    import importlib
    import inspect

    from rigel.calibration.region_geometry import init_beliefs
    from rigel.calibration.simplex_logodds import logodds_grid
    from rigel.calibration.sweep import solve_chain

    for consumer, argument in (
        (init_beliefs, "logodds_window"),
        (solve_chain, "logodds_window"),
        (logodds_grid, "L"),
    ):
        default = inspect.signature(consumer).parameters[argument].default
        assert default is inspect.Parameter.empty, f"{consumer.__name__}({argument}={default})"

    module = importlib.import_module("rigel.calibration.calibrate")
    calls = []

    def recording(consumer):
        def call(*args, **kwargs):
            calls.append((consumer.__name__, kwargs["logodds_window"], kwargs["n_grid"]))
            return consumer(*args, **kwargs)

        return call

    monkeypatch.setattr(module, "init_beliefs", recording(init_beliefs))
    monkeypatch.setattr(module, "solve_chain", recording(solve_chain))
    window = 7.0
    assert window != CalibrationConfig.sweep_logodds_window
    _run(CalibrationConfig(sweep_logodds_window=window))

    points = module.lattice_points(window, CalibrationConfig.sweep_logodds_step)
    inits = [c for c in calls if c[0] == "init_beliefs"]
    sweeps = [c for c in calls if c[0] == "solve_chain"]
    assert inits and all(c[1:] == (window, points) for c in inits), calls
    assert sweeps[0][1:] == (window, points), calls
    assert all(c[1] >= window for c in sweeps), calls
