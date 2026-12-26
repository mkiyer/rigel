"""What a junction with little room, or with none, says of the unspliced fragments beside it."""

from __future__ import annotations

import numpy as np
import pytest
from _synthetic import delta_pmf, make_chain_parts

from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_POS
from rigel.calibration.splice_witness import splice_witness
from rigel.types import Strand

EXON, INTRON, POS = BIT_EXON_POS, BIT_INTRON_POS, int(Strand.POS)
LENGTH = 100  # every RNA fragment's
WHOLE, SHORT = (
    LENGTH - 1.0,
    30.0,
)  # the starts that cross a junction, all of them or as many as 30 bases of exon leave
FAR = 500.0
#: One fragment a start in every region of 1,000 bases and across every boundary.
INSIDE, ACROSS = 1000.0 - LENGTH + 1.0, LENGTH - 1.0
CHAIN = [0, EXON, INTRON, EXON, INTRON, EXON, 0]


def _witness(junctions):
    """The witness of each region of ``CHAIN``, its junctions as ``(source, target, room before, room after, count)``."""
    sj = [(a, b, POS, before, after, count) for a, b, before, after, count in junctions]
    parts = make_chain_parts(
        CHAIN, region_pos=INSIDE, boundary_pos=ACROSS, sj=sj, rna_fl=delta_pmf(LENGTH, 400)
    )
    return splice_witness(
        parts.chain, parts.statics, parts.geometry, parts.region_arrays, parts.sj,
        np.asarray(parts.substrate.sj.total_count, np.float64), delta_pmf(LENGTH, 400),
    )[::2]  # fmt: skip


def test_an_exon_foretells_no_more_than_its_least_roomy_junction_could_hold():
    """Two junctions enter the last exon, one of them from an exon that leaves 30 starts to cross it. Which one the RNA
    takes is not known, so its fragments foretell the 30. Off the exons RNA may lie under either, and foretells their mean."""
    got = _witness([(1, 5, FAR, FAR, 2.0), (3, 5, SHORT, FAR, 4.0)])
    assert got[5] == pytest.approx([6.0 + SHORT, SHORT])
    assert got[4] == pytest.approx([6.0, 0.5 * (WHOLE + SHORT)])
    assert got[1] == pytest.approx([2.0 + WHOLE, WHOLE])


def test_a_junction_that_no_fragment_can_cross_foretells_nothing():
    """One with no exon base on a side holds no spliced fragment whatever the RNA, and is as though it were not there."""
    whole = (1, 3, FAR, FAR, 2.0)
    np.testing.assert_array_equal(
        _witness([whole, (1, 5, 0.0, FAR, 0.0), (3, 5, FAR, 0.0, 0.0)]), _witness([whole])
    )
