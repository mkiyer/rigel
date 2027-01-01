"""The warning that an aligner stopped reporting at a limit (``stats.alignment_limit``).

An aligner told to report so many alignments and no more leaves every read that fits more places at that number, and
nothing in the BAM says so. HISAT2's ``NH`` is the number reported, and minimap2 writes none.
"""

from __future__ import annotations

import logging

import numpy as np
import pytest
from test_hit_verdict import SUPPLEMENTARY, _index, _pair, _scan_collated

from rigel.config import CONSTANTS
from rigel.pipeline import _log_hit_verdicts
from rigel.stats import PipelineStats, alignment_limit

# Read pairs by the alignments reported for a mate, from none on, counted in real public libraries: archived breast tissue
# (SRR26217842, and SRR26217851 that was not captured) and whole-genome DNA (SRR7890869, SRR7890966), the first 12 million
# records of each. STAR 2.7.11b leaves out a read that fits more than 50 places (--outFilterMultimapNmax 50), HISAT2 2.2.3
# ran with -k 50 and minimap2 2.31 with -N 50.
STAR_TISSUE = [
    1242697, 545625, 36792, 18588, 7336, 4638, 3849, 3856, 7745, 3546, 1402, 940, 10378,
    10137, 4973, 1524, 42840, 3409, 291, 233, 214, 358, 208, 183, 340, 133, 167, 97, 231, 87,
    69, 146, 114, 78, 56, 66, 182, 32, 50, 44, 35, 47, 46, 37, 49, 72, 32, 43, 33, 36, 42,
]  # fmt: skip
STAR_UNCAPTURED = [
    3033084, 1700341, 51692, 21820, 11846, 7874, 7118, 6249, 4534, 4205, 3931, 2498, 5972,
    8882, 4064, 3827, 18976, 1782, 492, 341, 381, 436, 270, 226, 298, 200, 208, 158, 244, 107,
    185, 116, 174, 104, 108, 89, 147, 93, 84, 93, 87, 88, 96, 49, 75, 114, 57, 42, 62, 45, 27,
]  # fmt: skip
STAR_DNA = [
    208724, 4657611, 80913, 34329, 20086, 11967, 9014, 6802, 7581, 3256, 2753, 2054, 2062,
    1738, 1730, 1665, 2828, 841, 883, 646, 681, 759, 465, 454, 615, 383, 349, 395, 434, 323,
    393, 275, 253, 303, 245, 210, 382, 232, 198, 278, 213, 157, 211, 164, 210, 233, 186, 144,
    240, 154, 141,
]  # fmt: skip
HISAT2_TISSUE = [
    1210501, 541650, 26421, 23114, 8199, 4832, 10335, 5760, 10647, 5100, 2749, 1237, 11851,
    8915, 5732, 2867, 42511, 3183, 484, 422, 456, 761, 495, 471, 361, 345, 245, 262, 201, 260,
    442, 163, 129, 120, 246, 129, 209, 153, 168, 135, 49, 95, 130, 132, 85, 244, 202, 143,
    206, 125, 20322,
]  # fmt: skip
HISAT2_DNA = [
    68736, 4482548, 79780, 39109, 10655, 6026, 6259, 2928, 2421, 1448, 2567, 1184, 1354, 1754,
    715, 1583, 1874, 409, 452, 699, 479, 1232, 373, 343, 274, 346, 156, 155, 680, 410, 159,
    461, 132, 154, 131, 152, 762, 311, 148, 936, 157, 137, 131, 84, 145, 285, 195, 66, 712,
    120, 10814,
]  # fmt: skip
MINIMAP2_TISSUE = [
    185767, 228314, 27403, 12834, 8300, 9360, 7645, 5860, 19205, 17937, 14546, 10294, 7460,
    6670, 6315, 6795, 5220, 3545, 1536, 924, 974, 1224, 909, 730, 2767, 900, 899, 644, 377,
    424, 421, 365, 342, 342, 303, 459, 236, 246, 236, 217, 232, 144, 118, 144, 119, 129, 140,
    163, 240, 281, 473, 78560,
]  # fmt: skip
MINIMAP2_DNA = [
    5471, 3464590, 159243, 55228, 29745, 17297, 12847, 9217, 12382, 9237, 4969, 3822, 8623,
    3305, 3264, 2120, 1823, 1440, 1295, 1301, 1470, 1518, 1959, 2075, 2372, 1710, 1428, 1084,
    1361, 1618, 1040, 913, 838, 635, 407, 325, 337, 317, 305, 287, 298, 296, 291, 282, 295,
    301, 341, 338, 347, 398, 549, 12071,
]  # fmt: skip


@pytest.mark.parametrize("pairs", [STAR_TISSUE, STAR_UNCAPTURED, STAR_DNA])
def test_an_aligner_that_leaves_such_reads_out_shows_no_limit(pairs):
    """Nothing piles up where STAR stops. The sixteen copies of one family of repeats stand out in both tissues, with more
    than twice the pairs of any number down to eight, and reads with more places lie above them."""
    assert alignment_limit(pairs) is None


@pytest.mark.parametrize(
    "pairs, limit",
    [(HISAT2_TISSUE, 50), (HISAT2_DNA, 50), (MINIMAP2_TISSUE, 51), (MINIMAP2_DNA, 51)],
)
def test_the_limit_is_read_from_the_pairs(pairs, limit):
    """HISAT2 stops at the number that it was given and minimap2 one above. Nobody tells Rigel which it was: the same pairs
    cut short at 10 or 35 show that number. A read pair or two above the limit, as where a BAM holds a read name twice, do
    not hide it."""
    assert alignment_limit(pairs) == limit
    assert alignment_limit([*pairs, 0, 1, 0, 0, 1]) == limit
    for cut in (10, 35):
        assert alignment_limit([*pairs[:cut], sum(pairs[cut:])]) == cut


def test_a_family_of_repeats_below_a_limit_can_hide_it():
    """The rule would rather miss a limit than name one that is none. Cut short at 20, the tissue has fewer pairs there than
    its family of sixteen copies."""
    cut = [*HISAT2_TISSUE[:20], sum(HISAT2_TISSUE[20:])]
    assert cut[20] > 20_000 and cut[16] > cut[20] and alignment_limit(cut) is None


def test_a_tail_without_a_limit_shows_none():
    """Pairs that get fewer with every place more, by three laws of decay, at four depths, with the scatter of counting."""
    rng = np.random.default_rng(5)
    at = np.arange(1, 60)
    for decay in (at**-1.5, at**-3.0, np.exp(-at / 4.0)):
        for depth in (1e2, 1e4, 1e6, 1e8):
            for _ in range(50):
                assert alignment_limit([0, *rng.poisson(depth * decay).tolist()]) is None


def test_a_handful_of_pairs_is_no_limit():
    least = CONSTANTS.qc.alignment_limit_min_pairs
    assert alignment_limit([0, 500, 0, 0, least - 1]) is None
    assert alignment_limit([0, 500, 0, 0, least]) == 4
    assert alignment_limit([]) is alignment_limit([7]) is alignment_limit([0, 500]) is None
    # a single alignment is no limit that the pairs could show
    assert alignment_limit([0, 10_000, 0]) is None


def _template(name: str, first: int, second: int) -> list:
    """A read pair whose mates have this many alignments reported, each at a place of its own."""
    records = []
    for k in range(max(first, second)):
        r1, r2 = _pair(name, 1000 + 10 * k, "50M", 1100 + 10 * k, "50M", secondary=k > 0)
        records += [r1] * (k < first) + [r2] * (k < second)
    return records


def test_the_scan_counts_the_alignments_of_the_mate_that_has_more(tmp_path):
    """The pairings of two mates can be more than an aligner's limit, and the alignments of one mate are not. A supplementary
    record is a piece of an alignment and none of its own."""
    index = _index(tmp_path)
    records = _template("a", 1, 1) + _template("b", 3, 2) + _template("c", 1, 3)
    records += _template("d", 2, 2)
    piece = _pair("d", 3000, "50M", 3100, "50M")[0]
    piece.flag |= SUPPLEMENTARY
    stats = _scan_collated(tmp_path / "counted.bam", index, [*records, piece])
    assert stats.reported_alignments == [0, 1, 1, 2]
    assert stats.n_nh_above_reported == 0


@pytest.mark.parametrize("reported, warned", [(4, True), (1, False)])
def test_the_run_warns_of_the_limit_that_its_own_reads_show(tmp_path, caplog, reported, warned):
    """Thirty pairs with four alignments each, and none with two, three or more than four."""
    index = _index(tmp_path)
    records = [r for k in range(30) for r in _template(f"r{k:02d}", reported, reported)]
    records += _template("s", 1, 1)
    stats = _scan_collated(tmp_path / "limit.bam", index, records)
    with caplog.at_level(logging.WARNING, logger="rigel.pipeline"):
        _log_hit_verdicts(stats)
    found = [r.getMessage() for r in caplog.records if "aligner's limit" in r.getMessage()]
    assert len(found) == warned
    if warned:
        assert found[0].startswith("30 read pairs, 100.0 % of those with more than one alignment")
        assert "exactly 4 reported" in found[0]


def test_an_empty_scan_shows_no_limit(caplog):
    with caplog.at_level(logging.WARNING, logger="rigel.pipeline"):
        _log_hit_verdicts(PipelineStats())
    assert not caplog.records
