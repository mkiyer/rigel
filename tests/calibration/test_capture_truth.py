"""Paired length diagnostic. Check the physical sampling space apart from the EM."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from rigel.calibration.region_arrays import RegionArrays
from rigel.sim.capture import CaptureConfig, CaptureSampler
from ruler_vs_truth import Sim


def _example(off=0.375, bind=3.5):
    lengths = {"first": 23, "short": 4, "spike": 9, "masked": 5}
    ids = {ref: i for i, ref in enumerate(lengths)}
    edges = [[0, 1, 4, 5, 6, 7, 9, 10, 11, 21, 23], [0, 4], [0, 3, 7, 9], [0, 1, 5]]
    data = [
        (ref, start, end, 0)
        for ref, positions in zip(ids, edges, strict=True)
        for start, end in zip(positions[:-1], positions[1:], strict=True)
    ]
    regions = pd.DataFrame(data, columns=["ref_name", "start", "end", "signature"])
    masks = pd.DataFrame(
        [("first", 12, 14), ("first", 17, 19), ("spike", 6, 7), ("masked", 0, 5)],
        columns=["ref", "start", "end"],
    )
    ra = RegionArrays.from_frame(regions, ids, masks)
    cfg = CaptureConfig(off_target_weight=off, binding_per_base=bind, min_overlap=2)
    sampler = CaptureSampler(cfg, [], lengths, enabled=True)
    for ref, group in masks.groupby("ref"):
        sampler.mask_unknown("gdna", ref, group[["start", "end"]].to_numpy())
    # Two overlapping probes with different strengths, one split probe and a probed RNA-only reference.
    sampler._add_gdna_blocks("first", [(0, 6), (8, 23)], 0.7)
    sampler._add_gdna_blocks("first", [(3, 11)], 0.4)
    for ref in ("short", "spike", "masked"):
        sampler._add_gdna_blocks(ref, [(1, lengths[ref])], 0.9)
    sim = Sim(
        sampler,
        np.array([2]),
        np.ones(1),
        off,
        bind,
        lengths,
        [],
        np.array([1, 2, 4, 7, 9, 12, 24]),
        np.array([2, 3, 5, 2, 4, 1, 2]) / 19,
        frozenset(["first", "short", "masked"]),
    )
    return sim, ids, ra


def _enumerate(sim, ids, ra):
    """Every concrete start, sliced at every cut in its interior, including reference ends and tiny intervals."""
    plain = np.zeros(ra.n_regions + ra.n_boundaries)
    captured = np.zeros_like(plain)
    boundary = ra.n_regions
    for name, rid in ids.items():
        lo, hi = ra.ref_offsets[rid : rid + 2]
        length = sim.ref_lengths[name]
        cuts = ra.end[lo : hi - 1]
        for w, p in zip(sim.gdna_widths, sim.gdna_pmf, strict=True):
            for start in range(length - w + 1):
                weight = sim.sampler.fragment_weight("gdna", name, length, start, w)
                if not weight:
                    continue
                hit = np.flatnonzero((start < cuts) & (cuts < start + w))
                fractions = np.zeros_like(plain)
                if not len(hit):
                    fractions[lo + np.sum(cuts <= start)] = 1
                else:
                    path = [start, *cuts[hit], start + w]
                    for i, size in enumerate(np.diff(path)):
                        owners = hit[max(i - 1, 0) : i + 1]
                        fractions[boundary + owners] += size / (w * len(owners))
                assert fractions.sum() == pytest.approx(1)
                plain += p * sim.off * fractions
                captured += p * weight * fractions
        boundary += len(cuts)
    return np.divide(captured, plain, out=np.ones_like(plain), where=plain > 0), plain


@pytest.mark.parametrize("bind", [0.0, 3.5])
def test_factors_follow_every_fragment_and_conserve_crossing_mass(bind):
    from _capture_truth import gdna_capture_factors

    sim, ids, ra = _example(bind=bind)
    expected, support = _enumerate(sim, ids, ra)
    factors = gdna_capture_factors(sim, ids, ra)
    actual = np.r_[factors.region, factors.boundary]
    np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=1e-13)
    np.testing.assert_array_equal(actual[support == 0], 1.0)
    assert factors.unsupported_regions == np.sum(support[: ra.n_regions] == 0)
    assert factors.unsupported_boundaries == np.sum(support[ra.n_regions :] == 0)
    if not bind:
        np.testing.assert_array_equal(actual, 1.0)
    else:
        assert factors.region[ra.ref_id == ids["spike"]].max() > 1


def test_refuse_unknown_scale_or_inconsistent_frame():
    from _capture_truth import gdna_capture_factors

    with pytest.raises(ValueError, match="off_target_weight"):
        gdna_capture_factors(*_example(off=0.0))
    sim, ids, ra = _example()
    sim.ref_lengths["short"] += 1
    with pytest.raises(ValueError, match="short"):
        gdna_capture_factors(sim, ids, ra)
    sim.ref_lengths["short"] -= 1
    sim.sampler.mask_unknown("gdna", "spike", [])
    with pytest.raises(ValueError, match="spike"):
        gdna_capture_factors(sim, ids, ra)


def test_paired_cache_and_scale(tmp_path):
    import dataclasses
    import json

    import quant_accuracy as qa
    from ruler_vs_truth import _self_test_panel

    panel = _self_test_panel(tmp_path)
    name = "toy_capture_on"
    widths = dict(frag_mean=95, frag_std=20, frag_min=80, frag_max=100)
    capture = dataclasses.asdict(panel.sampler.config)
    gdna = dict(widths, genomic_refs=[])
    data = dict(
        genome=str(tmp_path / "optimum.fa"),
        simulation=widths,
        gdna=gdna,
        capture_configs=[dict(label="on", config=capture)],
    )

    def load():
        (tmp_path / "manifest.json").write_text(json.dumps(data))
        return qa.gdna_capture_truth(tmp_path, panel.index, name)

    def caches():
        return list((tmp_path / "oracle_cache").glob("gdna_capture_*.npz"))

    factors = load()
    assert factors.boundary.max() > 1
    np.testing.assert_array_equal(load().boundary, factors.boundary)
    assert len(caches()) == 1
    gdna["frag_mean"] = 80
    assert not np.array_equal(load().boundary, factors.boundary)
    assert len(caches()) == 2
    gdna["level_size"] = 1
    with pytest.raises(ValueError, match="level_size"):
        load()
    gdna.pop("level_size")
    capture["off_target_weight"] = 0
    with pytest.raises(ValueError, match="off_target_weight"):
        load()
    assert len(caches()) == 2


def test_unenriched_low_probability_transcript_keeps_the_unit_factor():
    from ruler_vs_truth import sampler_truth

    sampler = CaptureSampler.disabled()
    lengths = [2, 1]
    plain, factor, _ = sampler_truth(sampler, lengths, [2, 4], [1e-16, 1 - 1e-16], 1.0)
    np.testing.assert_array_equal(plain, [1e-16, 0])
    assert factor[0] == 1
    assert np.isnan(factor[1])


def test_capture_length_error_on_the_fitted_conserved_support(capsys):
    """Opposite errors on two regions must survive aggregation. Crossings do not own a full start."""
    import dataclasses

    import calibration_vs_oracle as cvo
    from _capture_truth import GdnaFactors

    fit = dataclasses.replace(
        cvo._toy_calibration(n_regions=4, n_boundaries=2),
        gdna_region_eff_len=np.array([3.0, 6.0, 10.0, 0.0]),
        gdna_boundary_eff_len=np.array([15.0, 10.0]),
        gdna_boundary_conserved_len=np.array([0.5, 1.0]),
        gdna_capture_efficiency_region=np.array([3.0, 1.0, 1.0, 1.0]),
        gdna_capture_efficiency_boundary=np.array([5.0, 1.0]),
    )
    factors = GdnaFactors(np.array([1.0, 2.0, 4.0, 1.0]), np.array([2.0, 5.0]), 1, 0)
    refs = np.array([0, 0, 1, 1])
    result = cvo.capture_length_scores(fit, factors, refs, [0])
    assert result["region"]["genomic"] == dict(
        objects=2, plain_bp=9, fitted_bp=15, oracle_bp=15, abs_err_bp=12, flat_abs_err_bp=6
    )
    assert result["region"]["hypothetical"] == dict(
        objects=2, plain_bp=10, fitted_bp=10, oracle_bp=40, abs_err_bp=30, flat_abs_err_bp=30
    )
    assert result["boundary"]["genomic"] == dict(
        objects=1, plain_bp=0.5, fitted_bp=2.5, oracle_bp=1, abs_err_bp=1.5, flat_abs_err_bp=0.5
    )
    assert result["boundary"]["hypothetical"]["abs_err_bp"] == 4
    assert result["unsupported_regions"] == 1
    zero = cvo.capture_length_scores(fit, factors, refs, [])
    assert zero["boundary"]["genomic"]["objects"] == 0
    assert zero["boundary"]["hypothetical"]["abs_err_bp"] == 5.5
    assert zero["region"]["hypothetical"]["abs_err_bp"] == 42
    np.testing.assert_array_equal(fit.gdna_capture_efficiency_boundary, [5, 1])
    cvo._print_capture_lengths([{"condition": "zero", "capture_lengths": zero}])
    text = capsys.readouterr().out
    assert "hypothetical" in text and "boundary" in text and "42.0" in text


def test_length_projection_cannot_substitute_the_wrong_geometry():
    import calibration_vs_oracle as cvo
    from _capture_truth import GdnaFactors

    cal = cvo._toy_calibration(n_regions=4, n_boundaries=2)
    factors = GdnaFactors(np.ones(4), np.ones(2), 0, 0)
    with pytest.raises(ValueError, match="partition"):
        cvo.capture_length_scores(cal, factors, np.array([0, 0, 0, 0]), [0])
    with pytest.raises(ValueError, match="boundary"):
        bad = GdnaFactors(np.ones(4), np.ones(1), 0, 0)
        cvo.capture_length_scores(cal, bad, np.array([0, 0, 1, 1]), [0])
