"""The fragments that lie where no gene is annotated and that the gDNA background does not explain: found per region by
calibration, and named in the run's summary and log."""

from __future__ import annotations

import importlib
import logging
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from _synthetic import make_chain_parts

from rigel import quant_writer
from rigel.calibration.region_chain import REGION
from rigel.calibration.region_geometry import region_gdna_geometry
from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_POS

CAL = importlib.import_module("rigel.calibration.calibrate")


def _found(parts, law, *, live=False, share=1.0, prior=0.01):
    """The excess of every region under the background ``law``, in a library that keeps its strands or none, whose strands
    say that ``share`` of what lies on each object no gene reaches is gDNA."""
    inputs = SimpleNamespace(
        chain=parts.chain,
        geometry=parts.geometry,
        region_arrays=parts.region_arrays,
        background=law,
        intergenic=replace(law, departure=prior),
        strand=SimpleNamespace(live=live),
        lock=SimpleNamespace(share=np.broadcast_to(share, parts.chain.n_slots)),
    )
    return CAL._unannotated_excess(inputs, parts.region_arrays.signature.size)


def test_only_a_region_without_a_gene_that_the_background_does_not_explain_is_reported():
    """Two hundred intergenic regions at the background, one of them holding 5,000 fragments where 8 are expected, and one
    15. An exon and an intron that hold as many as the loud one belong to a gene. What is reported is the loud region's
    count beyond the background's mean."""
    rng = np.random.default_rng(2)
    signature = np.tile([0, BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS], 200)
    count = rng.poisson(8.0, signature.size).astype(float)
    count[[80, 160]], count[81], count[82] = [5000.0, 15.0], 5000.0, 5000.0
    parts = make_chain_parts(signature, region_pos=count, region_size_bp=1000.0)
    law = CAL._background(parts.chain, parts.statics, parts.geometry, 0.01)
    excess = _found(parts, law)
    assert np.flatnonzero(excess).tolist() == [80]
    assert excess[80] == pytest.approx(5000.0 - 8.0, abs=1.0)


def test_how_often_the_introns_leave_the_background_says_nothing_of_the_regions_between_genes():
    """The solve's background carries the introns' own departure, which nears 1 in a captured library. The regions between
    the genes are held against the law as they were fitted."""
    rng = np.random.default_rng(3)
    signature = np.zeros(400, np.uint8)
    parts = make_chain_parts(
        signature, region_pos=rng.poisson(8.0, 400).astype(float), region_size_bp=1000.0
    )
    law = CAL._background(parts.chain, parts.statics, parts.geometry, 0.01)
    assert not _found(parts, law).any()
    assert not _found(parts, replace(law, departure=0.95)).any()
    assert np.count_nonzero(_found(parts, law, prior=0.95)) > 100


def test_what_the_strands_show_to_be_gdna_is_not_reported():
    """gDNA that probes pull down between two genes lies on both strands. Where a library keeps its strands they say how much
    of a loud place is gDNA, and the rest alone is reported. A library without strands reports all of it."""
    signature = np.zeros(300, np.uint8)
    count = np.full(300, 8.0)
    count[[50, 200]] = 4008.0
    parts = make_chain_parts(signature, region_pos=count, region_size_bp=1000.0)
    law = CAL._background(parts.chain, parts.statics, parts.geometry, 0.01)
    share = np.zeros(parts.chain.n_slots)
    share[np.flatnonzero(np.asarray(parts.chain.kind) == REGION)[50]] = 0.75
    kept, none = _found(parts, law, live=True, share=share), _found(parts, law, share=share)
    assert np.flatnonzero(kept).tolist() == np.flatnonzero(none).tolist() == [50, 200]
    assert none[50] == none[200] == pytest.approx(4000.0, abs=1.0)
    assert kept[50] == pytest.approx(0.25 * 4008.0) and kept[200] == none[200]


@pytest.mark.parametrize("rna", [500.0, 1000.0, 10_000.0])
def test_the_rna_beside_the_background_is_reported_whole(rna):
    """A wide region holds the background's thousand fragments of gDNA and RNA of a gene that the annotation lacks. The
    strands say what part of the whole count is gDNA. The background is part of that, and it is taken off once."""
    size = np.full(300, 1000.0)
    size[50] = 100_000.0
    signature = np.zeros(300, np.uint8)
    room = region_gdna_geometry(make_chain_parts(signature, region_size_bp=size).geometry)[1][::2]
    count = 1000.0 * room / room[50]
    count[50] += rna
    parts = make_chain_parts(signature, region_pos=count, region_size_bp=size)
    law = CAL._background(parts.chain, parts.statics, parts.geometry, 0.01)
    share = np.ones(parts.chain.n_slots)
    share[np.flatnonzero(np.asarray(parts.chain.kind) == REGION)[50]] = 1000.0 / count[50]
    kept, none = _found(parts, law, live=True, share=share), _found(parts, law)
    assert np.flatnonzero(kept).tolist() == np.flatnonzero(none).tolist() == [50]
    assert kept[50] == pytest.approx(rna, rel=0.02) and none[50] == pytest.approx(rna, rel=0.02)


def _track(excess):
    n = len(excess)
    return pd.DataFrame(
        dict(
            ref=pd.Categorical(["chr1"] * (n - 1) + ["chrM"]), start=1000 * np.arange(n), end=1000 * np.arange(n) + 900,
            count_gdna=np.asarray(excess) + 2.0, count_rna=1.0, unannotated_excess=np.asarray(excess, float),
        )
    )  # fmt: skip


def test_the_summary_names_the_loudest_places_and_counts_them_all():
    excess = [0.0, 30.0, 700.0, 0.0, 5.0, 80.0, 60.0, 40.0]
    found = quant_writer.unannotated_summary(_track(excess), pd.Series([900.0, 3.0]))
    assert found["regions"] == 6 and found["excess_fragments"] == 915.0
    assert [x["excess_fragments"] for x in found["loudest"]] == [700.0, 80.0, 60.0, 40.0, 30.0]
    assert found["loudest"][0] == dict(
        ref="chr1", start=2000, end=2900, fragments=703.0, excess_fragments=700.0
    )
    assert found["exceeds_loudest_gene"] is True
    assert not quant_writer.unannotated_summary(_track(excess), [916.0])["exceeds_loudest_gene"]
    nothing = quant_writer.unannotated_summary(_track([0.0, 0.0]), [])
    assert nothing == dict(regions=0, excess_fragments=0.0, exceeds_loudest_gene=False, loudest=[])


@pytest.mark.parametrize("loudest_gene, level", [(900.0, logging.WARNING), (916.0, logging.INFO)])
def test_the_log_names_them_and_warns_where_they_outnumber_the_loudest_gene(
    caplog, loudest_gene, level
):
    """One gene that is missing may be spread over several regions, so their sum is held against the loudest gene."""
    track = _track([0.0, 30.0, 700.0, 0.0, 5.0, 80.0, 60.0, 40.0])
    with caplog.at_level(logging.INFO):
        quant_writer._log_unannotated(quant_writer.unannotated_summary(track, [loudest_gene]))
        quant_writer._log_unannotated(quant_writer.unannotated_summary(_track([0.0]), [1.0]))
    (record,) = caplog.records
    assert record.levelno == level
    assert "915 fragments" in record.message and "chr1:2,001-2,900 (700)" in record.message
    assert "and 1 more" in record.message


def test_a_captured_library_without_strands_is_not_told_that_genes_are_missing(caplog):
    """Its captured gDNA between the genes may outnumber every gene, and nothing tells it from RNA."""
    found = quant_writer.unannotated_summary(_track([0.0, 700.0]), [10.0])
    with caplog.at_level(logging.INFO):
        quant_writer._log_unannotated(found, captured=True)
    (record,) = caplog.records
    assert record.levelno == logging.INFO and "may be gDNA that the probes" in record.message
