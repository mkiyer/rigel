"""Capture on a library without strands: the one question asked of it, and the warning the answer raises.

Without strands a captured silent exon's gDNA looks like RNA, and the capture reader can stand down. The boundary between
an exon and intergenic space holds gDNA alone, so how often those edges are raised says whether gDNA was captured. It is
how often, never how many. Where the probes reach no gene end the edges are silent, and the reader answers if it lays the
greater part of the RNA to capture. No estimate reads the answer; the run warns with it.
"""

from __future__ import annotations

import importlib
import logging
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest
from _synthetic import make_strand_models, make_synthetic_payload, make_synthetic_sj, spike_pmf
from scipy.stats import binom, nbinom

from rigel.calibration.calibrate import _captured_regime
from rigel.calibration.gdna_density import BackgroundLaw, above_background, excess_share_gain
from rigel.calibration.region_chain import BOUNDARY, REGION, RegionChain
from rigel.calibration.region_geometry import RegionGeometry, RegionStatics
from rigel.calibration.signature import RegionType
from rigel.config import CalibrationConfig

#: the module, which the package's function of the same name hides
calibrate_module = importlib.import_module("rigel.calibration.calibrate")


def _make_chain_and_statics(
    region_types: list[RegionType],
    free_pos_r: list[bool],
    free_neg_r: list[bool],
) -> tuple[RegionChain, RegionStatics]:
    """Build a single-reference alternating R B R B ... R chain and statics."""
    n_r = len(region_types)
    n_b = n_r - 1
    n_slots = n_r + n_b
    kind = np.empty(n_slots, dtype=np.int8)
    obj_idx = np.empty(n_slots, dtype=np.int64)
    left = np.full(n_slots, -1, dtype=np.int64)
    right = np.full(n_slots, -1, dtype=np.int64)
    rtype = np.zeros(n_slots, dtype=np.int8)
    fp = np.zeros(n_slots, dtype=bool)
    fn = np.zeros(n_slots, dtype=bool)
    flags = np.zeros(n_slots, dtype=np.uint16)

    for s in range(n_slots):
        if s > 0:
            left[s] = s - 1
        if s + 1 < n_slots:
            right[s] = s + 1
        if s % 2 == 0:
            r = s // 2
            kind[s] = REGION
            obj_idx[s] = r
            rtype[s] = int(region_types[r])
            fp[s] = free_pos_r[r]
            fn[s] = free_neg_r[r]
        else:
            b = s // 2
            kind[s] = BOUNDARY
            obj_idx[s] = b
            rtype[s] = int(RegionType.INTERGENIC)
            fp[s] = free_pos_r[b] and free_pos_r[b + 1]
            fn[s] = free_neg_r[b] and free_neg_r[b + 1]

    chain = RegionChain(
        kind=kind,
        obj_idx=obj_idx,
        left=left,
        right=right,
        n_regions_total=n_r,
        n_boundaries_total=n_b,
    )
    statics = RegionStatics(
        n_slots=n_slots,
        free_pos=fp,
        free_neg=fn,
        boundary_flags=flags,
        region_type=rtype,
    )
    return chain, statics


def _empty_geometry(n_slots: int) -> RegionGeometry:
    z2 = np.zeros((n_slots, 2), dtype=np.float64)
    return RegionGeometry(
        n_slots=n_slots,
        unspliced_count=z2.copy(),
        eff_gdna=np.full(n_slots, 200.0, dtype=np.float64),
        eff_rna=np.full(n_slots, 200.0, dtype=np.float64),
        spliced_count=z2.copy(),
        sj_count=z2.copy(),
        sj_count_lo=z2.copy(),
        sj_count_hi=z2.copy(),
        route_rate_lo=z2.copy(),
        route_rate_hi=z2.copy(),
    )


def _gene_edges(n_genes: int, raised: int, raised_intergenic: int = 0, rate: float = 1e-3):
    """``n_genes`` one-exon genes with 1 kb of intergenic space between them, at the background except ``raised`` of
    their ``2 n_genes`` edges and ``raised_intergenic`` of the gaps, which hold twenty times its count."""
    types, plus = [RegionType.INTERGENIC], [False]
    for _ in range(n_genes):
        types += [RegionType.EXON, RegionType.INTERGENIC]
        plus += [True, False]
    chain, statics = _make_chain_and_statics(types, plus, [False] * len(types))
    geometry = _empty_geometry(chain.n_slots)
    geometry.eff_gdna[:] = 1000.0
    boundary = np.flatnonzero(np.asarray(chain.kind) == BOUNDARY)
    region = np.flatnonzero(np.asarray(chain.kind) == REGION)
    gap = region[np.asarray(statics.region_type)[region] == RegionType.INTERGENIC]
    count = np.full(chain.n_slots, 1000.0 * rate)
    count[boundary[:raised]] *= 20.0
    count[gap[:raised_intergenic]] *= 20.0
    geometry.unspliced_count[:] = (0.5 * count)[:, None]
    background = BackgroundLaw(
        log_rate=float(np.log(rate)),
        size=100.0,
        departure=0.01,
        pooled_rate=rate,
        n_objects=gap.size,
        kept=float(gap.size),
        total_exposure=1000.0 * gap.size,
    )
    return chain, statics, geometry, background


def test_a_captured_regime_is_a_rate_of_raised_gene_edges_and_not_a_count_of_them():
    """The same 30 raised edges are capture among 100 genes and a genome's ordinary exceptions among 2,000."""
    assert _captured_regime(*_gene_edges(100, raised=30))
    assert not _captured_regime(*_gene_edges(2000, raised=30))
    assert _captured_regime(*_gene_edges(2000, raised=400))
    assert not _captured_regime(*_gene_edges(2000, raised=0))


def test_one_raised_edge_of_a_two_gene_genome_is_not_capture():
    """Three gaps hardly measure how often an uncaptured object is raised, so one edge of four says little."""
    assert not _captured_regime(*_gene_edges(2, raised=1))
    assert _captured_regime(*_gene_edges(2, raised=4))


def test_gene_edges_raised_no_more_often_than_intergenic_regions_are_not_capture():
    """A zero-gDNA library's misplaced fragments raise a few per cent of everything. The intergenic share is the
    control: the edge share that reads as capture over a clean background does not over one raised as often."""
    assert _captured_regime(*_gene_edges(500, raised=60))
    assert not _captured_regime(*_gene_edges(500, raised=60, raised_intergenic=30))


def test_gene_edges_raised_as_often_as_objects_depart_by_themselves_are_not_capture():
    """A hundredth of all objects leave the background for reasons of their own, 40 of 4,000 edges. Fifty-five are
    within that rate's noise, though no intergenic region is raised beside them."""
    assert not _captured_regime(*_gene_edges(2000, raised=55))


@pytest.mark.parametrize(
    ("raised", "n", "elsewhere", "n_elsewhere"),
    [(300, 20_000, 20, 10_000), (55, 4_000, 0, 2_001), (4, 4, 0, 3), (9, 10, 5, 10)],
)
def test_the_edges_gain_is_the_likelihood_ratio_against_the_other_share_plus_the_departure(
    raised, n, elsewhere, n_elsewhere
):
    departure = 0.01
    share = np.linspace(0.0, 1.0 - departure, 200_001)
    null = binom.logpmf(raised, n, share + departure) + binom.logpmf(elsewhere, n_elsewhere, share)
    own = binom.logpmf(raised, n, raised / n) + binom.logpmf(
        elsewhere, n_elsewhere, elsewhere / n_elsewhere
    )
    assert excess_share_gain(raised, n, elsewhere, n_elsewhere, departure) == pytest.approx(
        own - null.max(), abs=1e-3
    )


def test_edges_rise_together_only_past_schwarzs_price_of_one_parameter():
    """Half the log of the 301 objects compared: the fewest raised edges that gain more read as capture, one fewer do
    not."""
    edges, gaps = 200, 101
    bar = 0.5 * np.log(edges + gaps)
    fewest = next(n for n in range(edges) if excess_share_gain(n, edges, 0, gaps, 0.01) > bar)
    assert 1 < fewest < edges
    assert _captured_regime(*_gene_edges(100, raised=fewest))
    assert not _captured_regime(*_gene_edges(100, raised=fewest - 1))


@pytest.mark.parametrize("spoiled", ["no room", "may hold RNA", "not a gene's end"])
def test_only_a_genes_ends_with_room_for_gdna_alone_are_asked(spoiled):
    """Every raised edge is spoiled in turn: too short for a gDNA fragment, inside a transcript on the plus strand, or
    between an exon and an intron. What is left is at the background."""
    chain, statics, geometry, background = _gene_edges(100, raised=30)
    raised = np.flatnonzero(np.asarray(chain.kind) == BOUNDARY)[:30]
    if spoiled == "no room":
        geometry.eff_gdna[raised] = 0.0
    elif spoiled == "may hold RNA":
        statics.free_pos[raised] = True
    else:
        kinds = np.asarray(statics.region_type)
        beside = np.unique(np.concatenate([chain.left[raised], chain.right[raised]]))
        kinds[beside[kinds[beside] == RegionType.INTERGENIC]] = RegionType.INTRON
    assert not _captured_regime(chain, statics, geometry, background)


def test_an_object_is_raised_past_even_odds_of_departing():
    """Above the mean, and likelier any count up to its own at the chance of departing than a draw from the law at the
    chance of staying. At a chance of 0.4 both factors count."""
    law = _gene_edges(1, raised=0)[3]
    law = replace(law, departure=0.4, size=4.0)
    n, exposure = np.arange(60.0), np.full(60, 10_000.0)  # a mean of 10
    stays = 0.6 * nbinom.pmf(n, 4.0, 4.0 / 14.0)
    departs = 0.4 / (n + 1.0)
    expected = (n > 10.0) & (departs > stays)
    assert 0 < expected.sum() < (n > 10.0).sum()
    np.testing.assert_array_equal(above_background(n, exposure, law), expected)


def test_a_share_raised_by_no_more_than_the_departure_gains_nothing():
    """Six in a thousand beside none is within a departure of one in a hundred, however well its own share fits."""
    assert excess_share_gain(6, 1000, 0, 1000, 0.01) == 0.0
    assert excess_share_gain(60, 1000, 0, 1000, 0.01) > 0.0


def test_a_library_with_no_background_has_no_captured_regime():
    chain, statics, geometry, background = _gene_edges(100, raised=30)
    empty = replace(background, log_rate=-np.inf, total_exposure=0.0)
    assert not _captured_regime(chain, statics, geometry, empty)


#: a sense share, and what the warning calls such a library: strands tell gDNA from RNA there by less than half of what
#: they would if every read kept its strand, or by more (None)
_STRANDS = [
    (0.5, "an unstranded library"),
    (0.7, "a weakly stranded library"),
    (0.84, "a weakly stranded library"),
    (0.87, None),
    (0.95, None),
]


@pytest.mark.parametrize(("sense", "called"), _STRANDS)
@pytest.mark.parametrize("raised", [True, False])
def test_capture_without_strands_is_a_warning_even_where_the_reader_reads_none(
    monkeypatch, caplog, sense, called, raised
):
    """The gene edges can show capture that the capture reader stands down on. The user must still hear of it, where the
    strands are too weak to tell gDNA from RNA as well as where there are none, and a stranded library never consults
    the edges."""

    def edges(chain, statics, geometry, background):
        assert called, "a stranded library consulted the gene edges"
        assert geometry is inputs["message_geometry"]  # a departed lock's count is no gDNA count
        return raised

    inputs = {}
    locked_at = calibrate_module._locked_at

    def first_locked(*args):
        # where no lock departs it is the very geometry it was given
        out = replace(locked_at(*args))
        inputs.setdefault("message_geometry", out)
        return out

    monkeypatch.setattr(calibrate_module, "_locked_at", first_locked)
    monkeypatch.setattr(calibrate_module, "_captured_regime", edges)
    payload, region_arrays = make_synthetic_payload()
    with caplog.at_level(logging.WARNING, logger="rigel.calibration.calibrate"):
        result = calibrate_module.calibrate(
            payload=payload,
            region_arrays=region_arrays,
            strand_model=make_strand_models(sense, 10_000),
            gdna_fl_pmf=spike_pmf(),
            rna_fl_pmf=spike_pmf(),
            config=CalibrationConfig(),
            sj=make_synthetic_sj(),
            boundary_flags=np.zeros(int(payload.n_boundaries), np.uint16),
        )
    assert result.gdna_capture_weight == 0.0
    warned = raised and called is not None
    assert result.unstranded_capture is warned
    assert ("capture detected on" in caplog.text) is warned
    assert not warned or f"capture detected on {called}" in caplog.text


@pytest.mark.parametrize(("sense", "called"), _STRANDS)
@pytest.mark.parametrize(("share", "weight"), [(0.0, 0.0), (0.3, 3.0 / 7.0), (0.7, 1.0)])
def test_the_reader_warns_where_it_lays_most_of_the_rna_to_capture(
    monkeypatch, caplog, sense, called, share, weight
):
    """Probes that reach no gene end leave the edges flat, and then the reader alone can tell. Every library has some
    RNA it reads as captured, so the greater part is what says the library was: the reader's weight is then 1."""
    fields = calibrate_module._capture_fields

    def read(*args):
        return fields(*args)[0], SimpleNamespace(
            rna_share=share, weight=weight, reason="a stub", places=None
        )

    monkeypatch.setattr(calibrate_module, "_capture_fields", read)
    monkeypatch.setattr(calibrate_module, "_captured_regime", lambda *_: False)
    payload, region_arrays = make_synthetic_payload()
    with caplog.at_level(logging.WARNING, logger="rigel.calibration.calibrate"):
        result = calibrate_module.calibrate(
            payload=payload,
            region_arrays=region_arrays,
            strand_model=make_strand_models(sense, 10_000),
            gdna_fl_pmf=spike_pmf(),
            rna_fl_pmf=spike_pmf(),
            config=CalibrationConfig(),
            sj=make_synthetic_sj(),
            boundary_flags=np.zeros(int(payload.n_boundaries), np.uint16),
        )
    warned = weight == 1.0 and called is not None
    assert result.unstranded_capture is warned
    assert ("capture detected on" in caplog.text) is warned
    assert not warned or f"capture detected on {called}" in caplog.text
