"""``GdnaPlaceWeights``: what capture gives gDNA at the place of an unspliced fragment, over what it gives RNA there.

gDNA and RNA compete for an unspliced fragment, and each is captured at efficiencies of its own. The scorer adds the log
of the ratio of the two weights to gDNA's term. The reference is the native deposit rule itself: the mass that the
accumulator gives every object of a placement, times the object's efficiency, for the one field and for the other. The
partitions are drawn at random over several references, with regions of a single base among them, and the placements lie
wherever an unspliced fragment can.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import rigel.native as N
from rigel._bam_impl.testing import Accumulator
from rigel.calibration.capture_eff_length import GdnaPlaceWeights, place_log_weights
from rigel.calibration.region_arrays import RegionArrays, boundary_region_indices

NAMES = ("chrB", "chrM", "chrA", "chrC")


def _partition(seed: int) -> list[list[int]]:
    """Every reference's cuts, from its first base to past its last: regions of one base to a few hundred, one reference
    that is a single region, and references of different lengths."""
    rng, cuts = np.random.default_rng(seed), []
    for n in (12, 1, 30, 7):
        sizes = rng.choice([1, 1, 2, 7, 40, 150, 400], n)
        cuts.append(np.r_[0, np.cumsum(sizes)].tolist() if n > 1 else [0, 350])
    return cuts


def _regions(cuts) -> RegionArrays:
    rows = [(name, a, b) for name, each in zip(NAMES, cuts) for a, b in zip(each, each[1:])]
    frame = pd.DataFrame(rows, columns=["ref_name", "start", "end"]).assign(signature=np.uint8(1))
    return RegionArrays.from_frame(frame, {name: i for i, name in enumerate(NAMES)})


def _field(regions: RegionArrays, rng) -> SimpleNamespace:
    """An efficiency from 1 to 1,000 for every region and every boundary, no two alike."""
    n, m = int(regions.n_regions), int(regions.n_boundaries)
    return SimpleNamespace(
        gdna_capture_efficiency_region=1000.0 ** rng.random(n),
        gdna_capture_efficiency_boundary=1000.0 ** rng.random(m),
    )


class _DepositRule:
    """The native accumulator of every reference: the masses of a placement, on the flat axes of the efficiencies."""

    def __init__(self, cuts) -> None:
        sizes = np.array([len(each) - 1 for each in cuts])
        self.first_region = np.r_[0, np.cumsum(sizes)]
        self.first_boundary = np.r_[0, np.cumsum(sizes - 1)]
        self.references = [
            Accumulator(
                region_bounds=np.asarray(each, np.int64),
                region_types=np.zeros(len(each) - 1, np.uint8),
                max_length=100_000,
                ref=ref,
            )
            for ref, each in enumerate(cuts)
        ]

    def masses(self, ref: int, start: int, end: int):
        """``(kinds, ids, masses)`` of the contiguous placement ``[start, end)``."""
        kinds, ids, masses = self.references[ref].placement_masses(start=start, end=end)
        first = np.where(kinds == N.PLACE_REGION, self.first_region[ref], self.first_boundary[ref])
        return kinds, ids + first, masses

    def weight(self, field, ref: int, start: int, end: int) -> float:
        kinds, ids, masses = self.masses(ref, start, end)
        assert masses.sum() == pytest.approx(1.0, abs=1e-12)
        region = field.gdna_capture_efficiency_region
        boundary = field.gdna_capture_efficiency_boundary
        return sum(
            m * (region if k == N.PLACE_REGION else boundary)[i]
            for k, i, m in zip(kinds, ids, masses, strict=True)
        )


def _index(references_of_transcripts) -> SimpleNamespace:
    """What the weights read of an index: each transcript's reference by its name, and the names' ids."""
    names = [NAMES[ref] for ref in references_of_transcripts]
    return SimpleNamespace(
        t_df=pd.DataFrame({"ref": names}), ref_name_to_id={name: i for i, name in enumerate(NAMES)}
    )


def _placements(cuts, rng) -> list[tuple[int, int, int]]:
    """``(reference, start, end)``: every single base beside a cut, every pair of cuts, a base to either side of them,
    a whole reference, its first and its last base, and others at random."""
    placed = []
    for ref, each in enumerate(cuts):
        last = each[-1]
        placed += [(ref, 0, last), (ref, 0, 1), (ref, last - 1, last)]
        for a in each:
            placed += [(ref, a - 1, a), (ref, a, a + 1), (ref, a - 1, a + 1)]
            for b in each:
                placed += [(ref, a + i, b + j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
        for _ in range(200):
            a, b = np.sort(rng.integers(0, last + 1, 2)).tolist()
            placed.append((ref, a, b))
    return sorted({(r, a, b) for r, a, b in placed if 0 <= a < b <= cuts[r][-1]})


@pytest.mark.parametrize("seed", range(4))
def test_the_ratio_is_that_of_the_deposit_rules_masses(seed):
    """Fragments inside a region, across one cut and across all of them, that begin or end exactly at a cut, one base
    long, and at the first and the last base of their reference, on every reference: the log ratio is that of the masses
    of the native deposit rule under the two fields. The transcripts are numbered in another order than the
    references, and only the first candidate's reference is read."""
    rng, cuts = np.random.default_rng(seed), _partition(seed)
    regions, rule = _regions(cuts), _DepositRule(cuts)
    gdna, rna = _field(regions, rng), _field(regions, rng)
    placed = _placements(cuts, rng)
    ref, start, end = np.array(placed).T
    crossed = [len([c for c in cuts[r][1:-1] if a < c < b]) for r, a, b in placed]
    assert min(crossed) == 0 and max(crossed) == 29 and np.bincount(crossed)[1] > 100
    of_transcript = [2, 0, 3, 1, 2, 0]
    candidates = [[t for t, r in enumerate(of_transcript) if r == own] for own in ref]
    offsets = np.r_[0, np.cumsum([len(c) for c in candidates])]
    weights = GdnaPlaceWeights(gdna, rna, regions, _index(of_transcript))
    got = weights.log_ratio(offsets, np.concatenate(candidates), start, end - start)
    want = [np.log(rule.weight(gdna, *p) / rule.weight(rna, *p)) for p in placed]
    assert got.dtype == np.float32
    np.testing.assert_allclose(got, want, rtol=1e-6, atol=1e-6)
    assert np.ptp(want) > 5.0


def test_a_row_without_a_candidate_reads_0():
    """An intergenic place is uncaptured, so nothing is added to its gDNA, whatever lies between the rows."""
    rng, cuts = np.random.default_rng(5), _partition(5)
    regions = _regions(cuts)
    gdna, rna = _field(regions, rng), _field(regions, rng)
    weights = GdnaPlaceWeights(gdna, rna, regions, _index([0, 2]))
    offsets, start, footprint = [0, 0, 1, 1, 3, 3], [5, 5, 5, 5, 5], [60, 60, 60, 60, 60]
    ratio = weights.log_ratio(offsets, [0, 1, 1], start, footprint)
    alone = [weights.log_ratio([0, 1], [t], [5], [60])[0] for t in (0, 1)]
    assert ratio.tolist() == [0.0, alone[0], 0.0, alone[1], 0.0] and 0.0 not in alone
    none = np.zeros(0, np.int32)
    assert weights.log_ratio(np.zeros(1, np.int32), none, none, none).size == 0


def test_two_equal_fields_weigh_nothing():
    """Exactly 0 at every place where gDNA and RNA are captured alike, and at every place of an uncaptured library."""
    rng, cuts = np.random.default_rng(6), _partition(6)
    regions, placed = _regions(cuts), _placements(cuts, rng)
    ref, start, end = np.array(placed).T
    offsets = np.arange(len(placed) + 1)
    n, m = int(regions.n_regions), int(regions.n_boundaries)
    none = SimpleNamespace(
        gdna_capture_efficiency_region=np.ones(n), gdna_capture_efficiency_boundary=np.ones(m)
    )
    for field in (_field(regions, rng), none):
        weights = GdnaPlaceWeights(field, field, regions, _index(range(4)))
        assert not weights.log_ratio(offsets, ref, start, end - start).any()


def test_an_unspliced_multimappers_place_weighs_the_same_by_both_rules():
    """A multimapper's place carries RNA's weight from the masses that the scan buffered (``place_log_weights``), and
    gDNA's term this ratio besides. Together they are gDNA's own weight at the place."""
    rng, cuts = np.random.default_rng(7), _partition(7)
    regions, rule = _regions(cuts), _DepositRule(cuts)
    gdna, rna = _field(regions, rng), _field(regions, rng)
    placed = _placements(cuts, rng)
    each = [rule.masses(*p) for p in placed]
    offsets = np.r_[0, np.cumsum([kinds.size for kinds, _, _ in each])]
    kinds, ids, masses = (np.concatenate(part) for part in zip(*each, strict=True))

    def by_masses(field):
        return place_log_weights(
            offsets,
            kinds,
            ids,
            masses,
            intergenic=np.zeros(len(placed), bool),
            c_region=field.gdna_capture_efficiency_region,
            c_boundary=field.gdna_capture_efficiency_boundary,
            c_sj=np.zeros(0),
            c_sj_crossing=np.zeros(0),
            sj_low_boundary=np.zeros(0, np.int64),
            sj_high_boundary=np.zeros(0, np.int64),
        )

    ref, start, end = np.array(placed).T
    weights = GdnaPlaceWeights(gdna, rna, regions, _index(range(4)))
    ratio = weights.log_ratio(np.arange(len(placed) + 1), ref, start, end - start)
    np.testing.assert_allclose(by_masses(rna) + ratio, by_masses(gdna), atol=2e-6)


def test_the_ratio_holds_far_along_a_genome():
    """The slices between two cuts are read off a running total over all regions. Two hundred million bases into it, at
    efficiencies of up to 1,000, what a fragment of a few hundred bases reads there is still its own."""
    rng = np.random.default_rng(8)
    sizes = np.r_[np.full(200, 1_000_000), rng.integers(1, 60, 400)]
    cuts = [np.r_[0, np.cumsum(sizes)].tolist()]
    rows = [("chrB", a, b) for a, b in zip(cuts[0], cuts[0][1:])]
    frame = pd.DataFrame(rows, columns=["ref_name", "start", "end"]).assign(signature=np.uint8(1))
    regions, rule = RegionArrays.from_frame(frame, {"chrB": 0}), _DepositRule(cuts)
    gdna, rna = _field(regions, rng), _field(regions, rng)
    start = rng.integers(200_000_000 - 200, cuts[0][-1] - 400, 300)
    weights = GdnaPlaceWeights(gdna, rna, regions, _index([0]))
    got = weights.log_ratio(np.arange(301), np.zeros(300, int), start, np.full(300, 300))
    each = [(0, int(a), int(a) + 300) for a in start]
    want = [np.log(rule.weight(gdna, *p) / rule.weight(rna, *p)) for p in each]
    lo, _ = boundary_region_indices(np.asarray(regions.ref_id))
    assert lo.size == 599
    np.testing.assert_allclose(got, want, atol=1e-5)
