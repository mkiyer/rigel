"""The fragments in regions without an annotated gene, from calibration to a run's summary and log."""

from __future__ import annotations

import dataclasses
import importlib
import json
import logging

import numpy as np
import pandas as pd
import pytest
from _synthetic import make_strand_models
from test_capture_efficiency import _captured_payload
from test_summary_report import quant_run  # noqa: F401  (the fixture: one run's outputs)

from rigel import cli, quant_writer
from rigel.calibration.track import build_gdna_track

CAL = importlib.import_module("rigel.calibration.calibrate")


def test_calibration_publishes_the_excess_and_its_track_shows_it():
    """Twenty intergenic regions at the background, one of which holds 3,000 fragments more on one strand, and exons that
    hold as many and more. The result holds the one region's excess and nothing elsewhere, and the track shows what the
    result holds."""
    args, region, more = _captured_payload(0.99, capture_on=False), 7, 3000
    count = args["payload"].region_contained_count.copy()
    count[region, 0] += more
    args["payload"] = dataclasses.replace(args["payload"], region_contained_count=count)
    result = CAL.calibrate(**args)
    excess = result.unannotated_excess_region
    assert np.flatnonzero(excess).tolist() == [region]
    # of the 40 of gDNA that every region holds; the library's 200 spliced fragments leave open how many of 3,000 of RNA lie
    # on the other strand, by one standard deviation of 26
    assert excess[region] == pytest.approx(more, abs=26.0)
    track = build_gdna_track(result, args["region_arrays"], ["chr1"])
    np.testing.assert_array_equal(track["unannotated_excess"], excess)
    assert np.sum(track["count_gdna"] > 0.0) > 50


def test_a_run_compares_the_excess_with_its_largest_gene_and_names_it(quant_run, tmp_path, caplog):  # noqa: F811
    """A run whose track shows an excess larger than any transcript's count and smaller than that of the gene with the
    most fragments, whose isoforms share them: the summary records that it does not exceed that gene, and the log names
    the region. Where the library is likelier captured than not, though its capture is applied in part, and keeps no
    strands, the log adds that the excess may be gDNA that the probes pulled down."""
    run, result, args, *_ = quant_run
    genes, transcripts = (
        float(table(result.index)["count"].max())
        for table in (run.estimator.get_gene_counts_df, run.estimator.get_counts_df)
    )
    assert transcripts < 0.9 * genes
    track = run.calibration_track.copy()
    track["unannotated_excess"] = 0.0
    track.loc[0, "unannotated_excess"] = excess = 0.5 * (genes + transcripts)
    with caplog.at_level(logging.INFO):
        cli.write_quant_outputs(
            dataclasses.replace(run, calibration_track=track), result.index, tmp_path, args
        )
    found = json.loads((tmp_path / "summary.json").read_text())["unannotated"]
    assert found["regions"] == 1 and found["exceeds_every_gene"] is False
    named = [r for r in caplog.records if "without an annotated gene" in r.message]
    assert len(named) == 1 and named[0].levelno == logging.INFO
    assert f"{excess:,.0f} fragments" in named[0].message
    assert "the probes pulled down" not in caplog.text
    captured = dict(
        calibration=dataclasses.replace(
            run.calibration, gdna_capture_weight=0.75, gdna_capture_saturation=2.0
        ),
        strand_models=make_strand_models(0.5, 1000),
    )
    with caplog.at_level(logging.INFO):
        cli.write_quant_outputs(
            dataclasses.replace(run, calibration_track=track, **captured),
            result.index,
            tmp_path,
            args,
        )
    assert "the probes pulled down" in caplog.text


def test_the_largest_regions_are_those_furthest_above_the_background():
    """A long region may hold thousands of fragments and few more than the background expects of it. The regions are
    named in the order of their excess over it, whatever they hold in all."""
    excess, expected = (
        np.array([5.0, 60.0, 0.0, 300.0, 40.0]),
        np.array([4000.0, 900.0, 8000.0, 1.0, 2000.0]),
    )
    track = pd.DataFrame(
        dict(
            ref=["chr1"] * 5, start=1000 * np.arange(5), end=1000 * np.arange(5) + 900, count_gdna=excess + expected,
            count_rna=0.0, unannotated_excess=excess,
        )
    )  # fmt: skip
    found = quant_writer.unannotated_summary(track, [100.0])
    assert [x["start"] for x in found["largest"]] == [3000, 1000, 4000, 0]
    assert [x["fragments"] for x in found["largest"]] == [301.0, 960.0, 2040.0, 4005.0]
