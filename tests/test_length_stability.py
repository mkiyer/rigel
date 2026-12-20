"""Changing units must preserve the solver's evidence and its unscaled result."""

import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import length_stability as stability
from _em_harness import em_partition
from rigel import pipeline
from rigel.estimator import AbundanceEstimator, TranscriptGeometry
from rigel.sim import ReadSimConfig, Scenario


def test_span_includes_both_directions():
    # Each perturbation is within one fragment of the original split.
    x = np.array([[1.0, 1.0], [0.25, 1.75], [1.75, 0.25]])
    out = stability.movement(np.ptp(x, axis=0), ["a", "b"])
    assert out == dict(maximum=1.5, l1=3.0, at_least_one=2, worst="a")
    assert stability.movement(np.array([]), [])["worst"] is None


@pytest.mark.parametrize("mode", ["vbem", "map", "map-newton", "map-sparse"])
def test_probe_reuses_rows_and_rescales_all_three_terms(monkeypatch, mode):
    ids = pd.DataFrame(
        dict(
            t_index=[0, 1, 2],
            t_id=["a", "b", "n"],
            g_id=["g", "g", "n"],
            is_synthetic=[False, False, True],
        )
    )
    index = SimpleNamespace(t_df=ids)
    geometry = TranscriptGeometry(np.ones(3), np.array([100.0, 211.0, 312.0]))
    opts = stability.config(mode, 150, 1)
    original = AbundanceEstimator.run_batch_locus_em_partitioned
    calls = []

    def record(est, parts, targets, dna, **kwargs):
        calls.append((est, parts, targets, dna, kwargs))
        return original(est, parts, targets, dna, **kwargs)

    monkeypatch.setattr(AbundanceEstimator, "run_batch_locus_em_partitioned", record)

    def single(bam, index, cfg):
        est = AbundanceEstimator(
            3, em_config=cfg.em, geometry=geometry, is_synthetic=ids.is_synthetic
        )
        est.unambig_counts[:, 1] = [6, 8, 4]
        n = 64
        part = em_partition(
            np.arange(n + 1, dtype=np.int64) * 3,
            np.tile(np.arange(3, dtype=np.int32), n),
            np.zeros(3 * n, np.float32),
            np.ones(3 * n, np.float32),
            np.zeros(3 * n, np.uint8),
            np.zeros(n, np.uint8),
            np.zeros(n, np.float32),
            np.zeros(n, np.float32),
        )
        part.locus_id = 12
        est.run_batch_locus_em_partitioned(
            [part],
            [np.arange(3, dtype=np.int32)],
            np.array([9.0]),
            rna_prior_count=np.array([5.0]),
            gdna_eff_len=np.array([414.0]),
            intergenic_rate=0.25,
            emit_locus_stats=True,
            consume_coverage=True,
        )
        assert part.coverage_weights is None
        return SimpleNamespace(estimator=est)

    monkeypatch.setattr(pipeline, "run_pipeline", single)
    ref = single("test", index, opts).estimator
    calls.clear()
    run, report = stability.measure("test", index, opts)
    assert AbundanceEstimator.run_batch_locus_em_partitioned is record
    np.testing.assert_array_equal(run.estimator.t_counts, ref.t_counts)
    assert ref.gdna_em_count == run.estimator.gdna_em_count > 0.0
    assert ref.gdna_intergenic_em_count == run.estimator.gdna_intergenic_em_count > 0.0
    assert len(calls) == len(report["fits"]) == 5
    assert report["units"] == 64 and report["loci"] == 1
    for (est, parts, targets, dna, kw), row, t in zip(
        calls, report["fits"], [1.0, 1.0 + 1e-12, 1.0 - 1e-12, 0.5, 2.0], strict=True
    ):
        assert parts is calls[0][1] and targets is calls[0][2] and dna is calls[0][3]
        assert kw["rna_prior_count"] is calls[0][4]["rna_prior_count"]
        np.testing.assert_array_equal(est.unambig_counts, ref.unambig_counts)
        np.testing.assert_array_equal(est._t_eff_len_em, t * geometry.effective_lengths_em)
        np.testing.assert_array_equal(kw["gdna_eff_len"], [414.0 * t])
        assert kw["intergenic_rate"] == 0.25 / t
        assert row["factor"] == t and sum(row["stops"].values()) == 1
    assert set(report["spans"]) == {"annotated", "gene", "nascent", "gdna", "intergenic"}
    assert max(x["maximum"] for x in report["spans"].values()) < 1e-6


def test_empty_measurement_and_failed_run_restore_estimator(monkeypatch):
    before = AbundanceEstimator.run_batch_locus_em_partitioned
    opts = stability.config("map", 50, 1)
    monkeypatch.setattr(pipeline, "run_pipeline", lambda *args: None)
    with pytest.raises(ValueError, match="no EM"):
        stability.measure("test", None, opts)
    assert AbundanceEstimator.run_batch_locus_em_partitioned is before

    def failed(*args):
        raise OSError("scan failure")

    monkeypatch.setattr(pipeline, "run_pipeline", failed)
    with pytest.raises(OSError, match="scan failure"):
        stability.measure("test", None, opts)
    assert AbundanceEstimator.run_batch_locus_em_partitioned is before


@pytest.mark.parametrize(
    "arg,bad",
    [
        ("--max-span", "nan"),
        ("--max-span", "-0.1"),
        ("--max-span", "inf"),
        ("--threads", "0"),
        ("--iterations", "0"),
    ],
)
def test_invalid_settings_before_index_load(arg, bad, capsys):
    with pytest.raises(SystemExit, match="2"):
        stability.main(["--index", "absent", "--bam", "absent", arg, bad])
    assert "absent" not in capsys.readouterr().err.splitlines()[-1]


def test_scaled_inputs_cannot_silently_disappear():
    with pytest.raises(FloatingPointError):
        stability._scaled(np.array([np.nextafter(0.0, 1.0)]), 0.5)
    with pytest.raises(FloatingPointError):
        stability._scaled(np.finfo(np.float64).max, 0.5, rate=True)


def test_real_scan_and_limit(tmp_path, capsys, monkeypatch):
    scenario = Scenario("scale", genome_length=6500, seed=403, work_dir=tmp_path / "sim")
    scenario.add_gene(
        "g",
        "+",
        [
            {"t_id": "a", "exons": [(200, 800), (1200, 1700)], "abundance": 45},
            {"t_id": "b", "exons": [(200, 800), (1200, 1800)], "abundance": 15},
        ],
    )
    sim = scenario.build_oracle(
        n_rna_fragments=800,
        sim_config=ReadSimConfig(frag_mean=180, frag_std=30, read_length=90, seed=224),
    )
    argv = ["--index", str(sim.index_dir), "--bam", str(sim.bam_path), "--iterations", "30"]
    capsys.readouterr()
    assert stability.main(argv + ["--max-span", "1"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["units"] > 0 and result["mode"] == "vbem"
    assert result["fits"][0]["changes"]["gene"]["l1"] == 0.0
    # A platform with exactly zero movement must pass the same test.
    # Use a known count range to check the threshold and the failing report.
    result["spans"]["nascent"]["maximum"] = 1.0
    monkeypatch.setattr(stability, "measure", lambda *args: (None, result))
    assert stability.main(argv + ["--max-span", "1"]) == 0
    capsys.readouterr()
    assert stability.main(argv + ["--max-span", "0.99"]) == 1
    assert json.loads(capsys.readouterr().out) == result
