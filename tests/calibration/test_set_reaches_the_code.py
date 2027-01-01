"""A ``--set`` the instrument never hands to the code it measures is refused, before any I/O.

`calibration_vs_oracle.py`, `policy_benchmark.py` and `ruler_vs_truth.py` calibrate a cached scan and pass
``config.calibration`` alone, so an ``em.``, ``scan.`` or ``scoring.`` override was applied to a config nothing read
and the run reported the shipped numbers under the override's name ("on BOTH arms"). `ruler_vs_truth.py --scale`
runs the pipeline to the prior assembly, so it consumes the scan and the scoring too, and never the EM.
`policy_benchmark.py` sets the message policy itself, once per arm, so a ``--set`` of it would make every row one
policy.

Every run here points at an empty directory, so the unfixed instruments fail later and differently (no panel, no
index): only the refusal's own message passes.
"""

from __future__ import annotations

import sys
from types import SimpleNamespace

import numpy as np
import pytest
from _probed_library import FL, partly_probed

import _shared
import calibration_vs_oracle as cvo
import policy_benchmark as pb
import ruler_vs_truth as rvt
from rigel.calibration import effective_length
from rigel.calibration.substrate import PopulationView
from rigel.config import CalibrationConfig

#: the refusal names the sections it hands on, so a different early exit cannot pass for it
REFUSAL = "never read"


def _run(module, argv, monkeypatch):
    monkeypatch.setattr(sys, "argv", [module.__name__, *argv])
    with pytest.raises(SystemExit) as exc:
        module.main()
    return str(exc.value)


@pytest.fixture
def empty_panels(tmp_path, monkeypatch):
    panels = {name: (tmp_path / "idx", tmp_path / "panel") for name in _shared.PANELS}
    monkeypatch.setattr(pb, "PANELS", panels)
    monkeypatch.setattr(rvt, "PANELS", panels)
    return tmp_path


@pytest.mark.parametrize(
    "spec", ["em.mode=map", "scan.total_threads=1", "scoring.overhang_log_penalty=-1.0"]
)
def test_calibration_vs_oracle_refuses_a_section_it_does_not_consume(spec, tmp_path, monkeypatch):
    msg = _run(
        cvo, ["--suite", str(tmp_path), "--index", str(tmp_path), "--set", spec], monkeypatch
    )
    assert REFUSAL in msg and spec in msg


@pytest.mark.parametrize("spec", ["em.mode=map", "scan.total_threads=1"])
def test_policy_benchmark_refuses_a_section_it_does_not_consume(spec, empty_panels, monkeypatch):
    msg = _run(pb, ["--panel", "test", "--set", spec], monkeypatch)
    assert REFUSAL in msg and spec in msg


def test_policy_benchmark_refuses_a_set_of_the_policy_it_varies(empty_panels, monkeypatch):
    msg = _run(pb, ["--panel", "test", "--set", "calibration.message_policy=silent"], monkeypatch)
    assert "once per arm" in msg


@pytest.mark.parametrize("spec", ["em.mode=map", "scan.total_threads=1"])
def test_ruler_vs_truth_refuses_a_section_its_arms_do_not_consume(spec, empty_panels, monkeypatch):
    msg = _run(rvt, ["--panel", "test", "--set", spec], monkeypatch)
    assert REFUSAL in msg and spec in msg


def test_ruler_vs_truth_scale_consumes_the_scan_and_the_scoring_but_never_the_em(
    empty_panels, monkeypatch
):
    msg = _run(rvt, ["--panel", "test", "--scale", "--set", "em.mode=map"], monkeypatch)
    assert REFUSAL in msg
    assert rvt.consumed_sections(True) == {"scan", "scoring", "calibration"}


def test_a_calibration_set_is_accepted_everywhere():
    """The refusal is not a blanket one: every instrument still takes the section it hands on."""
    for consumed in (cvo.CONSUMED_SECTIONS, pb.CONSUMED_SECTIONS, rvt.consumed_sections(False)):
        _shared.refuse_unconsumed(["calibration.sweep_logodds_step=0.1"], consumed, "x")


@pytest.mark.parametrize("prior", [0.01, 0.2])
def test_the_rulers_oracle_arm_reads_the_true_counts_at_the_runs_setting(
    prior, monkeypatch, tmp_path
):
    """The arm on certified counts fits its background itself, so a ``--set`` must reach that fit as it reaches the
    shipped arm's, or the two are read under different settings. Its evidence of RNA is the shipped arm's too: the RNA
    that fits one place."""
    lib = partly_probed(1, n_genes=4)
    n, count, (S, _) = lib.n_regions, lib.draw(0.01, 1), lib.opportunity()
    certified = SimpleNamespace(
        certified_gdna=lambda *_: {"region": count[:n], "boundary": count[n:]}
    )
    monkeypatch.setattr(rvt, "sibling", lambda _: certified)
    monkeypatch.setattr(rvt, "region_gdna_geometry", lambda _: (None, None))
    monkeypatch.setattr(rvt, "on_object_axis", lambda _chain, _mass, _kind, size: np.zeros(size))
    monkeypatch.setattr(effective_length, "observable_cut_shares", lambda *_: np.ones(n - 1))
    read = {}

    class Read(Exception):
        pass

    def reader(*_, **given):
        read.update(given)
        raise Read

    monkeypatch.setattr(rvt, "fit_capture_reading", reader)
    regions = SimpleNamespace(
        signature=lib.signature, ref_id=np.zeros(n, np.int32), start=lib.start, end=lib.end
    )
    result = SimpleNamespace(
        gdna_region_eff_len=S[:n],
        gdna_boundary_eff_len=S[n:],
        region_conserved_mass=count[:n] + 4.0,
        boundary_conserved_mass=count[n:],
        boundary_mass_per_crossing=np.ones(n - 1),
        sj_conserved_mass=np.zeros(0),
        sj_eff_len=None,
        sj_src_region=np.zeros(0, np.int64),
        sj_dst_region=np.zeros(0, np.int64),
    )

    def bank(size, share, mass=None):
        return PopulationView("a bank", np.zeros((size, 2)), mass, np.full(size, share))

    substrate = SimpleNamespace(
        region_contained=bank(n, 0.25),
        boundary_unspliced=bank(n - 1, 0.5, count[n:] + 6.0),
        boundary_spliced=bank(n - 1, 0.125, np.full(n - 1, 8.0)),
        sj=bank(0, 1.0, np.zeros(0)),
    )
    inputs = dict(
        scan_provenance=None, chain=None, geometry=None, gdna_fl_pmf=FL, substrate=substrate
    )
    config = CalibrationConfig(intron_departure_prior=prior)
    with pytest.raises(Read):
        rvt.oracle_gdna_result(result, regions, tmp_path, "any", inputs, config)
    assert read["background"].departure == prior
    np.testing.assert_allclose(read["rna_region"], 4.0 * 0.25)
    np.testing.assert_allclose(read["rna_boundary"], 6.0 * 0.5 + 8.0 * 0.125)
