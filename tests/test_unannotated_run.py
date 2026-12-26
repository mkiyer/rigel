"""What lies where no gene is annotated, from calibration to a run's summary and log."""

from __future__ import annotations

import dataclasses
import importlib
import json
import logging

import numpy as np
import pandas as pd
import pytest
from test_capture_efficiency import _captured_payload
from test_summary_report import quant_run  # noqa: F401  (the fixture: one run's outputs)

from rigel import cli, quant_writer
from rigel.calibration.track import build_gdna_track

CAL = importlib.import_module("rigel.calibration.calibrate")


def test_calibration_publishes_the_excess_and_its_track_shows_it():
    """Twenty intergenic regions at the background, one of which holds 3,000 fragments more on one strand, and exons that
    hold as many and more. The result holds the one region's excess and nothing elsewhere, and the track shows what the
    result holds."""
    args, loud, more = _captured_payload(0.99, capture_on=False), 7, 3000
    count = args["payload"].region_contained_count.copy()
    count[loud, 0] += more
    args["payload"] = dataclasses.replace(args["payload"], region_contained_count=count)
    result = CAL.calibrate(**args)
    excess = result.unannotated_excess_region
    assert np.flatnonzero(excess).tolist() == [loud]
    assert excess[loud] == pytest.approx(more, abs=5.0)  # of the 40 that every region holds
    track = build_gdna_track(result, args["region_arrays"], ["chr1"])
    np.testing.assert_array_equal(track["unannotated_excess"], excess)
    assert np.sum(track["count_gdna"] > 0.0) > 50


def test_a_run_holds_the_excess_against_its_loudest_gene_and_names_it(quant_run, tmp_path, caplog):  # noqa: F811
    """A run whose track shows an excess larger than any transcript's count and smaller than the loudest gene's, whose
    isoforms share its fragments: the summary says that it does not exceed that gene, and the log names the place."""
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
    said = json.loads((tmp_path / "summary.json").read_text())["unannotated"]
    assert said["regions"] == 1 and said["exceeds_loudest_gene"] is False
    named = [r for r in caplog.records if "where no gene is annotated" in r.message]
    assert len(named) == 1 and named[0].levelno == logging.INFO
    assert f"{excess:,.0f} fragments" in named[0].message


def test_the_loudest_places_are_those_furthest_beyond_the_background():
    """A long region may hold thousands of fragments and few more than the background expects of it. The places are named in
    the order of what they hold beyond it, whatever they hold in all."""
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
    assert [x["start"] for x in found["loudest"]] == [3000, 1000, 4000, 0]
    assert [x["fragments"] for x in found["loudest"]] == [301.0, 960.0, 2040.0, 4005.0]
