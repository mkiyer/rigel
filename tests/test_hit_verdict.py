"""The hit verdict: which of a template's alignment pairs are usable hits, and why each other one is dropped.

A hit is usable when its two mates can be one molecule: one reference, opposite strands, their 5' ends facing once
each 5' soft clip is walked back (a mate may run past the other's 5' end, as a 5'-trimmed read does). Its fragment
length, the molecule's bases less every observed skip, must lie in 1..max_frag_length along the genome or along one
annotated transcript that overlaps both mates (overlap, not containment) and holds every observed junction. A spliced
hit is usable only if such a transcript exists and neither mate lies in what the other skips; otherwise it is
contradictory, a novel junction, or unsupported. The molecule is judged first, so the junction rule withholds only
molecules. Hits come from geometry alone (every R1 place with every R2 place; STAR's HI is not read), one alignment
written in several records is one place, and a hit off the index or with a chimeric mate (SA, or a hard-clipped 5' end)
is dropped. A template left with no hit is withheld, not counted intergenic, by its first reason: off the index,
chimeric, unannotated splice, else unpaired.

The toy reference, 0-based half-open:
- tK (+): exons [1000,1200) [2100,2400), the intron [1200,2100) for the tolerance case;
- T1 (+): [10050,10110) [10210,10400); T2 (+): [10250,10300) [11300,11800); T3 (+, the second index only):
  [10050,10110) [10210,10300) [11300,11800). T1 holds the hybrid pair's observed junction [10110,10210), T2 the intron
  [10300,11300) that would shorten it, and only T3 holds both.
"""

from __future__ import annotations

import logging
from functools import partial

import pysam
import pytest
from _bam_builder import R1_FWD, R1_REV, R2_FWD, R2_REV, SECONDARY, record, write_bam
from _index_builder import build_index

from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.pipeline import _log_hit_verdicts, run_pipeline, scan_and_buffer

GENOME = 20_000
SUPPLEMENTARY = 0x800


TOY = [
    ("gK", "tK", [(1000, 1200), (2100, 2400)]),
    ("gH", "T1", [(10050, 10110), (10210, 10400)]),
    ("gH", "T2", [(10250, 10300), (11300, 11800)]),
]
T3 = ("gH", "T3", [(10050, 10110), (10210, 10300), (11300, 11800)])


def _gtf(rows) -> str:
    return "".join(
        f'chr1\tt\texon\t{s + 1}\t{e}\t.\t+\t.\tgene_id "{g}"; transcript_id "{t}";\n'
        for g, t, exons in rows
        for s, e in exons
    )


def _index(base, rows=TOY, n_refs=1):
    return build_index(base, _gtf(rows), {f"chr{i + 1}": GENOME for i in range(n_refs)})


#: Every record here carries NM (0 unless a test sets it); ``nm=None`` drops the tag.
_record = partial(record, nm=0)


def _pair(qname, f_pos, f_cigar, r_pos, r_cigar, nh=1, hi=None, secondary=False, xs=None, ref=0):
    extra = SECONDARY if secondary else 0
    return [
        _record(qname, R1_FWD | extra, f_pos, f_cigar, r_pos, nh=nh, hi=hi, xs=xs, ref=ref),
        _record(qname, R2_REV | extra, r_pos, r_cigar, f_pos, nh=nh, hi=hi, xs=xs, ref=ref),
    ]


def _bam(base, records, name="p.bam"):
    """The records, name-sorted, under chr1 and as many further references (chr2, ...) as they name; the index has
    chr1 only."""
    n_refs = 1 + max(r.reference_id for r in records)
    return write_bam(base / name, records, {f"chr{i + 1}": GENOME for i in range(n_refs)})


def _scan(base, index, records, **scan):
    return _scan_full(base, index, records, **scan)[0]


def _scan_full(base, index, records, **scan):
    """The scan's stats and its accumulator payload."""
    stats, _strand, _buffer, payload = scan_and_buffer(
        _bam(base, records), index, BamScanConfig(total_threads=1, **scan)
    )
    return stats, payload


def _scan_buffered(base, index, records, column):
    """The scan's stats, and one column of every fragment it buffered."""
    stats, _strand, buffer, _payload = scan_and_buffer(
        _bam(base, records), index, BamScanConfig(total_threads=1)
    )
    return stats, [
        int(x) for chunk in buffer.iter_chunks_consuming() for x in getattr(chunk, column)
    ]


REASONS = (
    "missing_mate",
    "reference",
    "strand",
    "outward",
    "length",
    "oversized",
    "contradictory",
    "novel_junction",
    "unsupported",
    "off_index",
    "chimeric",
)


def _rejected(stats):
    return {r: getattr(stats, f"n_hits_rejected_{r}") for r in REASONS}


CONTROL = ("control", 1010, "100M", 1100, "100M")  # inward, L 190 along the genome


@pytest.fixture(scope="module")
def index(tmp_path_factory):
    return _index(tmp_path_factory.mktemp("pairs"))


@pytest.fixture(scope="module")
def index_t3(tmp_path_factory):
    return _index(tmp_path_factory.mktemp("pairs_t3"), [*TOY, T3])


@pytest.fixture(scope="module")
def index_two_refs(tmp_path_factory):
    """The toy index over chr1 and chr2; every transcript on chr1."""
    return _index(tmp_path_factory.mktemp("pairs_two_refs"), n_refs=2)


def test_a_valid_pair_is_a_fragment(index, tmp_path):
    stats = _scan(tmp_path, index, _pair(*CONTROL))
    assert stats.n_fragments == 1
    assert _rejected(stats) == dict.fromkeys(REASONS, 0)
    assert stats.n_withheld_unpaired == 0


def test_a_pair_facing_outward_is_withheld_not_intergenic(index, tmp_path):
    """F forward at 5300, R reverse ending at 5200: their 5' ends point away from each other."""
    stats = _scan(tmp_path, index, _pair("outward", 5300, "100M", 5100, "100M"))
    assert stats.n_fragments == 0, "an unclipped pair facing outward is no molecule"
    assert stats.n_intergenic == 0
    assert _rejected(stats)["outward"] == 1
    assert stats.n_withheld_unpaired == 1


@pytest.mark.parametrize(
    "f_cigar, r_cigar",
    [("90M5S", "5S90M"), ("90M5S5H", "5H5S90M")],
    ids=["soft-clipped", "soft-clipped-inside-a-hard-clip"],
)
def test_a_3_prime_soft_clip_is_read_past_a_hard_clip_outside_it(index, tmp_path, f_cigar, r_cigar):
    """Each mate's 3' end is soft clipped five bases, once with a hard clip outside it: SAM puts H outermost, so both
    pairs clip ten bases, which the routing's sequence likelihood reads (a hard clip there hid the soft one)."""
    stats, clip = _scan_buffered(
        tmp_path, index, _pair("clip3", 1010, f_cigar, 1100, r_cigar), "clip"
    )
    assert stats.n_fragments == 1 and clip == [10]


def test_a_5_prime_soft_clip_is_walked_back(index, tmp_path):
    """F `10S90M` at 1020 and R at [1012,1112): on their aligned bases R starts before F's, but F's 5' end, its clip
    walked back, is at 1010, so the mates face inward over [1010,1112) and L is 102."""
    stats = _scan(tmp_path, index, _pair("clipped", 1020, "10S90M", 1012, "100M"))
    assert stats.n_fragments == 1 and sum(_rejected(stats).values()) == 0


OVERRUN = (
    "overrun",
    1014,
    "42M",
    1010,
    "42M",
)  # 5' ends 1014 and 1052; each mate runs 4 past the other's


def test_mates_that_run_past_each_others_5_prime_ends_are_one_molecule(index, tmp_path):
    """F `42M` at [1014,1056) and R `42M` at [1010,1052): their 5' ends face each other, and each mate's aligned bases
    run 4 past the other's 5' end, as when both reads were trimmed at their 5' ends. One molecule spans both mates,
    [1010,1056): its footprint is 46."""
    stats, footprint = _scan_buffered(tmp_path, index, _pair(*OVERRUN), "genomic_footprint")
    assert stats.n_fragments == 1 and sum(_rejected(stats).values()) == 0, (
        "mates running past each other's 5' ends were read as facing away"
    )
    assert footprint == [46]


def test_mates_whose_5_prime_ends_meet_face_away(index, tmp_path):
    """F at [1052,1094) and R at [1010,1052): the forward mate starts where the reverse one ends, so their 5' ends do
    not face each other, and the mates are no molecule however they abut."""
    stats = _scan(tmp_path, index, _pair("abut", 1052, "42M", 1010, "42M"))
    assert stats.n_fragments == 0 and _rejected(stats)["outward"] == 1


def test_a_molecule_past_both_5_prime_ends_is_measured_whole(index, tmp_path):
    """The pair above spans 46 bases, though its 5' ends lie 38 apart: at max_frag_length 45 it is too long, and at 46
    it is a molecule."""
    too_long = _scan(tmp_path, index, _pair(*OVERRUN), max_frag_length=45)
    assert too_long.n_fragments == 0 and _rejected(too_long)["length"] == 1
    assert _scan(tmp_path, index, _pair(*OVERRUN), max_frag_length=46).n_fragments == 1


def test_spliced_mates_that_run_past_each_other_are_one_molecule(index, tmp_path):
    """F `46M900N50M` at 1154 and R `50M900N46M` at 1150 both cross tK's intron [1200,2100), and each runs 4 past the
    other's 5' end: one molecule over [1150,2150), L 100 with the intron removed once."""
    records = _pair("overrun_spliced", 1154, "46M900N50M", 1150, "50M900N46M", xs="+")
    stats = _scan(tmp_path, index, records, max_frag_length=100)
    assert stats.n_fragments == 1 and sum(_rejected(stats).values()) == 0


NESTED = [
    ("gT", "T", [(1000, 1100), (3000, 3060), (4000, 4100)]),
    ("gU", "U", [(3100, 3400)]),
]


@pytest.fixture(scope="module")
def index_nested(tmp_path_factory):
    """T over [1000,4100), and U's one exon [3100,3400) inside T's second intron [3060,4000)."""
    return _index(tmp_path_factory.mktemp("pairs_nested"), NESTED)


def test_a_pair_the_rule_accepts_is_quantified_whole(index_nested, tmp_path):
    """F `50M1900N50M` at 1050 crosses T's first intron [1100,3000), and R lies at [3150,3250) in U's exon, inside T's
    second intron: 300 bases along the genome once the junction is removed, and T holds the junction and overlaps both
    mates. The pair is one molecule, T's RNA spliced at its first intron and not at its second, and the EM takes it
    whole, though its blocks' transcripts do not meet (T's exons and U's) and its outer span is 2,200 bases."""
    records = _pair("nested", 1050, "50M1900N50M", 3150, "100M", xs="+")
    stats = _scan(tmp_path, index_nested, records)
    assert stats.n_fragments == 1 and sum(_rejected(stats).values()) == 0
    assert stats.n_with_exon == 1, "a pair the pair rule accepts was set aside as a chimera"


def test_a_pair_too_long_along_every_path_is_withheld(index, tmp_path):
    """Mates 2,100 bases apart over no annotated intron: L 2,100 against max_frag_length 1,000."""
    stats = _scan(tmp_path, index, _pair("far", 6000, "100M", 8000, "100M"))
    assert stats.n_fragments == 0
    assert _rejected(stats)["length"] == 1
    assert stats.n_withheld_unpaired == 1


@pytest.mark.parametrize("edited", [None, 0, 1])
def test_a_transcript_whose_intron_a_mate_reads_offers_no_path(index, tmp_path, edited):
    """F [1103,1203) runs 3 bases into tK's intron [1200,2100), one of which the exon across does not share; R at
    [2150,2250): 1,147 along the genome, 247 with the intron cut. F holds a base of the intron, so tK offers no path,
    and a mismatch of either mate, written in NM without its place, excuses none."""
    records = _pair("run", 1103, "100M", 2150, "100M")
    if edited is not None:
        records[edited].set_tag("NM", 1)
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == 0 and _rejected(stats)["length"] == 1


# ── a run into an intron at a gap's edge and at the fragment's outer end ────────────────────────────────────────────

#: O's second intron [1300,2400) is long, so a pair across it needs O as its supporting transcript; P's [5300,5500) is
#: short, so a pair across it is one molecule along the genome and the resolver alone judges P.
OUTER = [
    ("gO", "O", [(1000, 1100), (1200, 1300), (2400, 2500)]),
    ("gP", "P", [(5000, 5100), (5200, 5300), (5500, 5600)]),
]
#: The bases F runs into an intron, none or three. The exon across does not share the first of the three, so F then
#: holds a base of the intron.
OVERRUNS = [pytest.param(0, True, id="none"), pytest.param(3, False, id="the intron's")]


@pytest.fixture(scope="module")
def index_outer(tmp_path_factory):
    return _index(tmp_path_factory.mktemp("pairs_outer"), OUTER)


@pytest.mark.parametrize("d, kept", OVERRUNS)
def test_a_base_of_an_intron_at_the_fragments_outer_end_leaves_its_transcript_no_path(
    index_outer, tmp_path, d, kept
):
    """F `50M` starts d bases inside O's first intron [1100,1200), at the fragment's outer end; R lies at [2420,2470) in
    O's third exon. The pair is 1,270 + d bases along the genome, so it needs O, whose second intron lies between the
    mates (L 170). With a base of O's first intron at the outer end O offers no path, and the pair is too long."""
    stats = _scan(tmp_path, index_outer, _pair("outer", 1200 - d, "50M", 2420, "50M"))
    assert stats.n_fragments == int(kept)
    assert _rejected(stats)["length"] == int(not kept)


@pytest.mark.parametrize("d, kept", OVERRUNS)
def test_a_supporting_transcript_cuts_the_gap_intron_beside_an_observed_splice(
    index_outer, tmp_path, d, kept
):
    """F `40M100N(100+d)M` at 1060 splices O's first intron and runs d bases into its second, [1300,2400), which spans
    the gap to R at [2420,2470): 1,310 bases along the genome less the observed junction. O's second intron is cut
    whole (L 210); with a base of it in F O offers no path, and the pair is too long."""
    records = _pair("beside", 1060, f"40M100N{100 + d}M", 2420, "50M", xs="+")
    stats = _scan(tmp_path, index_outer, records)
    assert stats.n_fragments == int(kept)
    assert _rejected(stats)["length"] == int(not kept)


@pytest.mark.parametrize("d, implicit", OVERRUNS)
def test_a_base_of_an_intron_at_the_outer_end_leaves_its_transcript_no_gap_intron(
    index_outer, tmp_path, d, implicit
):
    """F `50M` starts d bases inside P's first intron [5100,5200), at the fragment's outer end; R lies at [5520,5570):
    one molecule along the genome. The gap between them holds P's second intron [5300,5500), which the resolver finds
    while P stands, and the fragment is an implicit splice; a base of the first intron contradicts P, which then
    explains nothing, and the fragment is unspliced."""
    stats = _scan(tmp_path, index_outer, _pair("outer_gap", 5200 - d, "50M", 5520, "50M"))
    assert stats.n_fragments == 1
    assert (stats.n_census_spliced_implicit, stats.n_census_unspliced) == (
        (1, 0) if implicit else (0, 1)
    )


@pytest.mark.parametrize("d, cut", OVERRUNS)
def test_the_gap_intron_is_cut_beside_an_observed_splice(index_outer, tmp_path, d, cut):
    """F `40M100N(100+d)M` at 5060 splices P's first intron and runs d bases into its second, [5300,5500), which spans
    the gap to R at [5520,5570): 410 bases along the genome less the observed junction. P's second intron is cut whole
    and P's length is 210; where F holds a base of it it is not, and P keeps the 410 of the molecule with that intron
    retained."""
    records = _pair("beside_gap", 5060, f"40M100N{100 + d}M", 5520, "50M", xs="+")
    _stats, _strand, buffer, _payload = scan_and_buffer(
        _bam(tmp_path, records), index_outer, BamScanConfig(total_threads=1)
    )
    t_p = int(index_outer.t_df.loc[index_outer.t_df.t_id == "P", "t_index"].iloc[0])
    lengths = {
        int(t): int(n)
        for chunk in buffer.iter_chunks_consuming()
        for t, n in zip(chunk.t_indices, chunk.frag_lengths)
    }
    assert lengths[t_p] == (210 if cut else 410)


def test_a_junction_one_base_off_is_novel(index, tmp_path):
    """F `50M901N50M` at 1150 observes [1200,2101), one base from tK's intron [1200,2100): no transcript holds it, so
    the hit is a novel junction."""
    records = _pair("off_by_one", 1150, "50M901N50M", 2200, "50M", xs="+")
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == 0 and _rejected(stats)["novel_junction"] == 1


def test_one_transcript_supports_the_whole_path(index, index_t3, tmp_path):
    """F `10M100N10M` at 10100 (T1's junction) and R `10M` at 11700: 1,510 along the genome and along T1. T2's
    intron [10300,11300) would give 510, but T2 does not hold the observed junction, so no hybrid path is formed.
    With T3, which holds both, the pair is a hit at L 510."""
    records = _pair("hybrid", 10100, "10M100N10M", 11700, "10M", xs="+")
    without = _scan(tmp_path, index, records)
    assert without.n_fragments == 0 and _rejected(without)["length"] == 1
    with_t3 = _scan(tmp_path, index_t3, records)
    assert with_t3.n_fragments == 1 and sum(_rejected(with_t3).values()) == 0


def test_every_intron_between_the_mates_is_cut(index_t3, tmp_path):
    """F at [10050,10110) and R at [11600,11700) lie in T3's first and last exon, 1,650 bases along the genome. T3's two
    introns between them, 100 and 1,000 bases, leave 550: one molecule at max_frag_length 550, and too long at 549."""
    records = _pair("two_introns", 10050, "60M", 11600, "100M")
    for longest, kept in ((550, 1), (549, 0)):
        stats = _scan(tmp_path, index_t3, records, max_frag_length=longest)
        assert stats.n_fragments == kept and _rejected(stats)["length"] == 1 - kept


def test_a_transcript_between_the_mates_supports_no_path(index, tmp_path):
    """F at [800,900) and R at [2500,2600), both outside tK [1000,2400): 1,800 along the genome. Cutting tK's intron
    [1200,2100), which lies between them, would give 900, but tK overlaps neither mate, so it offers no path: a
    supporting transcript overlaps both mates. Rejected for length."""
    stats = _scan(tmp_path, index, _pair("between", 800, "100M", 2500, "100M"))
    assert stats.n_fragments == 0, "a transcript that misses both mates supported their path"
    assert _rejected(stats)["length"] == 1
    assert stats.n_withheld_unpaired == 1


def test_a_long_spliced_pair_whose_holders_miss_a_mate_is_too_long(index_t3, tmp_path):
    """F `10M100N10M` at 10100 crosses [10110,10210), which T1 and T3 hold; R `10M` at [11850,11860) lies past both
    transcripts' ends: 1,660 along the genome. T3's intron [10300,11300) between the mates would cut it to 660, but T3
    does not overlap R, so it offers no path. Rejected for length, which is judged before the junctions, so not
    withheld as unsupported."""
    stats = _scan(
        tmp_path, index_t3, _pair("long_spliced", 10100, "10M100N10M", 11850, "10M", xs="+")
    )
    assert stats.n_fragments == 0, "a holder that misses a mate supported the path"
    assert _rejected(stats)["length"] == 1 and _rejected(stats)["unsupported"] == 0


def test_an_invalid_hit_is_dropped_and_its_template_kept(index, tmp_path):
    """R1 at [1010,1110); R2 at [1100,1200), the control pair, and at [900,1000), where the two face away from each
    other: that hit is dropped, the template kept as one fragment, a unique mapper, not a multimapper whose second place
    does not exist."""
    records = [
        _record("mixed", R1_FWD, 1010, "100M", 1100, nh=2),
        _record("mixed", R2_REV, 1100, "100M", 1010, nh=2),
        _record("mixed", R2_REV | SECONDARY, 900, "100M", 1010, nh=2),
    ]
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == 1
    assert _rejected(stats)["outward"] == 1
    assert stats.n_withheld_unpaired == 0
    assert stats.n_multimapper_groups == 0, "an invalid place still counted toward the multiplicity"


def _unmapped_mate(qname, mate_pos):
    """R2 unmapped, placed beside its mate as aligners write it; the scan reads no unmapped record."""
    a = pysam.AlignedSegment()
    a.query_name = qname
    a.flag = 0x1 | 0x80 | 0x4
    a.reference_id = 0
    a.reference_start = mate_pos
    a.next_reference_id = 0
    a.next_reference_start = mate_pos
    a.query_sequence = "A" * 100
    a.query_qualities = pysam.qualitystring_to_array("I" * 100)
    return a


def test_a_mate_whose_partner_is_unmapped_is_no_hit(index, tmp_path):
    """R1 at [1010,1110) and R2 unmapped: one mate gives no fragment length, so the template is withheld rather than
    read as a 100-bp fragment."""
    records = [_record("lone", R1_FWD | 0x8, 1010, "100M", 1010), _unmapped_mate("lone", 1010)]
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == 0, "a lone mate is no molecule"
    assert _rejected(stats)["missing_mate"] == 1
    assert stats.n_withheld_unpaired == 1


def test_a_place_with_no_partner_is_no_hit(index, tmp_path):
    """A secondary R1 flagged mate-unmapped is one more R1 place: the search tries it with R2 at [1100,1200), where the
    two face away from each other, so it is no hit, and the primary pair stays, calibration's one placement. The search
    reads geometry, not the aligner's mate flags."""
    records = _pair("nohi", 1010, "100M", 1100, "100M", nh=2) + [
        _record("nohi", R1_FWD | SECONDARY | 0x8, 1500, "100M", 1500, nh=2)
    ]
    stats, payload = _scan_full(tmp_path, index, records)
    assert payload.qc.deferred_multiple_placements == 0, "the lone secondary became a placement"
    assert stats.n_fragments == 1
    assert _rejected(stats)["outward"] == 1 and _rejected(stats)["missing_mate"] == 0
    assert stats.n_withheld_unpaired == 0


# ── pairing: every R1 place with every R2 place, by geometry alone ──────────────────────────────────────────────────


def test_the_search_finds_a_partner_outside_the_gene(index, tmp_path):
    """R1 at [2250,2350) in tK's last exon; R2 at [1500,1600) in tK's intron and at [2400,2500), just past tK's end,
    the true partner (L 250). A pairing by shared transcripts matches R1 with the intron place through gK's nascent
    span and never tries the true partner; the search tries both, and keeps the one molecule."""
    records = [
        _record("outside", R1_FWD, 2250, "100M", 1500, nh=2),
        _record("outside", R2_REV, 1500, "100M", 2250, nh=2),
        _record("outside", R2_REV | SECONDARY, 2400, "100M", 2250, nh=2),
    ]
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == 1, "the true pair was never tried"
    assert _rejected(stats)["outward"] == 1 and stats.n_multimapper_groups == 0


def test_a_record_repeated_for_each_pair_is_one_location(index, tmp_path):
    """As STAR writes a template whose R1 has one place and R2 two: R1's record twice, once beside each R2 place. The
    two R1 records are one alignment, so one place, and the template has two hits, not four."""
    records = [
        _record("repeat", R1_FWD, 1010, "100M", 1100, nh=2),
        _record("repeat", R2_REV, 1100, "100M", 1010, nh=2),
        _record("repeat", R1_FWD | SECONDARY, 1010, "100M", 1050, nh=2),
        _record("repeat", R2_REV | SECONDARY, 1050, "100M", 1010, nh=2),
    ]
    stats = _scan(tmp_path, index, records)
    assert stats.n_multimapper_groups == 1
    assert stats.n_multimapper_alignments == 2, "a repeated record paired again"


def test_a_location_paired_once_is_tried_with_every_partner(index, tmp_path):
    """R1 at [2250,2350) in tK's last exon; R2 at [2300,2400) in that exon (L 150) and at [2400,2500) past tK's end
    (L 250): two molecules, so a multimapper. A pairing by shared transcripts matches R1 with the exon place and leaves
    the other as a one-mate hit."""
    records = [
        _record("twice", R1_FWD, 2250, "100M", 2300, nh=2),
        _record("twice", R2_REV, 2300, "100M", 2250, nh=2),
        _record("twice", R2_REV | SECONDARY, 2400, "100M", 2250, nh=2),
    ]
    stats = _scan(tmp_path, index, records)
    assert stats.n_multimapper_groups == 1 and stats.n_multimapper_alignments == 2
    assert _rejected(stats)["missing_mate"] == 0


def test_a_same_strand_combination_is_no_candidate(index, tmp_path):
    """R1 forward at [1010,1110) and reverse at [3010,3110), R2 reverse at [1100,1200): the two reverse places are no
    pair to judge, so the template is one fragment with no rejection counted."""
    records = [
        _record("strands", R1_FWD, 1010, "100M", 1100, nh=2),
        _record("strands", (R1_FWD | SECONDARY | 0x10) & ~0x20, 3010, "100M", 1100, nh=2),
        _record("strands", R2_REV, 1100, "100M", 1010, nh=2),
    ]
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == 1
    assert _rejected(stats) == dict.fromkeys(REASONS, 0), "a same-strand combination was judged"


def _scan_collated(path, index, records):
    # A name sort may impose a record order within this one query name.
    n_refs = 1 + max(r.reference_id for r in records)
    header = {"SQ": [{"SN": f"chr{i + 1}", "LN": GENOME} for i in range(n_refs)]}
    with pysam.AlignmentFile(path, "wb", header=header) as stream:
        for r in records:
            stream.write(r)
    return scan_and_buffer(str(path), index, BamScanConfig(total_threads=1))[0]


@pytest.mark.parametrize(
    ("extra_ref", "mate_ref", "hard_clip", "reason"),
    [
        (0, 1, False, "reference"),
        (1, 1, False, "strand"),
        (0, 1, True, "chimeric"),
        (1, 0, True, "chimeric"),
        (2, 2, False, "off_index"),
    ],
)
def test_no_candidate_has_one_order_independent_reason(
    index_two_refs, tmp_path, extra_ref, mate_ref, hard_clip, reason
):
    # No opposite strands. The secondary R1 can change the furthest check
    # reached or supply a higher-priority reason to withhold the template.
    records = [
        _record("none", R1_FWD, 1010, "100M", 1100, nh=2),
        _record(
            "none",
            R1_FWD | SECONDARY,
            1060,
            "5H95M" if hard_clip else "100M",
            1100,
            nh=2,
            ref=extra_ref,
        ),
        _record("none", R2_FWD, 1100, "100M", 1010, nh=2, ref=mate_ref),
    ]
    for order in (records, records[::-1]):
        stats = _scan_collated(tmp_path / "none.bam", index_two_refs, order)
        assert stats.n_fragments == 0
        assert _rejected(stats) == {k: int(k == reason) for k in REASONS}
        if reason in ("strand", "reference"):
            assert stats.n_withheld_unpaired == 1
            assert getattr(stats, f"n_withheld_unpaired_{reason}") == 1
        else:
            assert stats.n_withheld_unpaired == 0
            assert getattr(stats, f"n_withheld_{reason}") == 1


def test_conflicting_nh_warns_if_any_record_reports_more(index_two_refs, tmp_path):
    # Separate references rule out cross-pairings. Geometry gives exactly two hits.
    records = _pair("short", 1010, "100M", 1100, "100M", nh=2) + _pair(
        "short", 1500, "100M", 1600, "100M", nh=3, secondary=True, ref=1
    )
    for order in (records, records[::-1]):
        stats = _scan_collated(tmp_path / "short.bam", index_two_refs, order)
        assert stats.n_nh_above_reported == 1
        assert stats.n_multimapper_alignments == 2


def test_mates_on_two_references_are_judged_once(index_two_refs, tmp_path):
    """R1 at two places on chr1 and R2 on chr2, both references in the index: no candidate. Count the
    rejection once for the template, regardless of the number of combinations."""
    records = [
        _record("trans", R1_FWD, 1010, "100M", 1100, nh=2),
        _record("trans", R1_FWD | SECONDARY, 5010, "100M", 1100, nh=2),
        _record("trans", R2_REV, 1100, "100M", 1010, nh=2, ref=1),
    ]
    stats = _scan(tmp_path, index_two_refs, records)
    assert stats.n_fragments == 0
    assert _rejected(stats)["reference"] == 1 and stats.n_withheld_unpaired == 1


def test_an_alias_is_written_with_its_alignments_hit(index, tmp_path):
    """The repeated R1 record of the two-place template, in the annotated BAM: written with the hit of the alignment it
    repeats, not swept up at the end of its template as an intergenic pass-through."""
    records = [
        r for k in range(200) for r in _pair(f"ok{k:03d}", 1010 + k, "100M", 1100 + k, "100M")
    ]
    records += [
        _record("repeat", R1_FWD, 1010, "100M", 1100, nh=2),
        _record("repeat", R2_REV, 1100, "100M", 1010, nh=2),
        _record("repeat", R1_FWD | SECONDARY, 1010, "100M", 1050, nh=2),
        _record("repeat", R2_REV | SECONDARY, 1050, "100M", 1010, nh=2),
    ]
    out = tmp_path / "annotated.bam"
    config = PipelineConfig(
        em=EMConfig(seed=7), scan=BamScanConfig(total_threads=1), annotated_bam_path=out
    )
    run_pipeline(_bam(tmp_path, records), index, config=config)
    with pysam.AlignmentFile(str(out), "rb") as bam:
        r1 = [
            (r.get_tag("ZF"), r.get_tag("ZT"), r.get_tag("ZC"))
            for r in bam
            if r.query_name == "repeat" and r.is_read1
        ]
    assert len(r1) == 2
    assert r1[0] == r1[1], "the alias was not written with its alignment's hit"
    assert r1[0][0] & 0x01 and r1[0][0] != 0x25


# ── references outside the index: Rigel can place nothing there ─────────────────────────────────────────────────


def test_a_pair_off_the_index_is_withheld_not_counted_gdna(index, tmp_path):
    """Both mates on chr2, a reference the BAM names and the index does not hold (a spike-in, alternate or decoy
    contig). It has no partition, no transcript and no length along one, so the hit is dropped and the template
    withheld. It is no intergenic fragment, which `summary.json` counts as gDNA."""
    stats = _scan(tmp_path, index, _pair("spike", 1010, "100M", 1100, "100M", ref=1))
    assert stats.n_fragments == 0 and stats.n_intergenic == 0, (
        "a pair off the index was counted intergenic"
    )
    assert _rejected(stats)["off_index"] == 1
    assert stats.n_withheld_off_index == 1 and stats.n_withheld_unpaired == 0


def test_mates_on_two_references_off_the_index_are_two_references(index, tmp_path):
    """R1 on chr2 and R2 on chr3, neither in the index: mates on two references, as on any two, not one fragment merged
    by coordinate."""
    records = [
        _record("trans_off", R1_FWD, 1010, "100M", 1100, ref=1),
        _record("trans_off", R2_REV, 1100, "100M", 1010, ref=2),
    ]
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == 0 and stats.n_intergenic == 0, (
        "the two references were merged into one fragment"
    )
    assert _rejected(stats)["reference"] == 1 and stats.n_withheld_unpaired == 1


def test_a_place_off_the_index_is_no_place_of_the_template(index, tmp_path):
    """One pair on chr1 (L 190), and the same pair again on chr2, off the index: that place is dropped and counted, and
    the template is placed on chr1 alone, a unique mapper."""
    records = _pair("decoy", 1010, "100M", 1100, "100M", nh=2) + _pair(
        "decoy", 1010, "100M", 1100, "100M", nh=2, secondary=True, ref=1
    )
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == 1 and stats.n_intergenic == 0
    assert stats.n_multimapper_groups == 0, (
        "the place off the index was one of the template's places"
    )
    assert _rejected(stats)["off_index"] == 1


def test_the_annotated_bam_labels_a_template_off_the_index(index, tmp_path):
    """A template off the index is written unresolved (ZF 0), class `off_index`, not as intergenic gDNA (ZF 0x25)."""
    records = [
        r for k in range(200) for r in _pair(f"ok{k:03d}", 1010 + k, "100M", 1100 + k, "100M")
    ]
    records += _pair("spike", 1010, "100M", 1100, "100M", ref=1)
    out = tmp_path / "annotated.bam"
    config = PipelineConfig(
        em=EMConfig(seed=7), scan=BamScanConfig(total_threads=1), annotated_bam_path=out
    )
    run_pipeline(_bam(tmp_path, records), index, config=config)
    with pysam.AlignmentFile(str(out), "rb") as bam:
        tags = {(r.query_name, r.is_read1): (r.get_tag("ZF"), r.get_tag("ZC")) for r in bam}
    assert tags[("spike", True)] == tags[("spike", False)] == (0, "off_index")


# ── chimeric alignments: withheld ──────────────────────────────────────────────────────────────────────────────


def _spanning_chimera(qname="chimera"):
    """A spanning chimera as STAR writes it (`--chimOutType WithinBAM HardClip`): R1's first 77 bases at 1010, written
    as the supplementary record, and its last 23 at 1175 with R2 at 1187, the representative pair. The SA tags name
    each other. Read as a pair, the representative's walked clip makes it a molecule of L 189 along the genome."""
    return [
        _record(
            qname, R1_FWD | SUPPLEMENTARY, 1010, "77M23H", 1187, sa="chr1,1176,+,77S23M,255,0;"
        ),
        _record(qname, R1_FWD, 1175, "77S23M", 1187, sa="chr1,1011,+,77M23H,255,0;"),
        _record(qname, R2_REV, 1187, "100M", 1175),
    ]


def test_a_spanning_chimera_is_withheld(index, tmp_path):
    """STAR writes a chimeric read in place of its linear alignment, and Rigel does not quantify chimeras: the template
    is withheld as chimeric. It is no fragment, chimeric or intergenic, and its pieces are not joined into one."""
    stats = _scan(tmp_path, index, _spanning_chimera())
    assert stats.n_fragments == 0 and stats.n_intergenic == 0
    assert _rejected(stats)["chimeric"] == 1 and stats.n_withheld_chimeric == 1


def test_a_chimeric_mate_keeps_a_self_contained_alignment(index, tmp_path):
    """The chimera above, and R1 also aligned whole at 1010 (a secondary record with no SA): the chimeric hit is dropped
    and the template is placed by the whole alignment, a unique mapper."""
    records = _spanning_chimera("alt") + [
        _record("alt", R1_FWD | SECONDARY, 1010, "100M", 1187, nh=2)
    ]
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == 1 and stats.n_multimapper_groups == 0
    assert _rejected(stats)["chimeric"] == 1


def test_a_secondary_chimeras_pieces_join_no_other_alignment(index, tmp_path):
    """R1 whole at 1010 with R2 at 1187 (L 277), and R1 also aligned as a secondary chimera: 60 bases at 5000 and its
    supplementary record at 15000. The pieces join no other alignment, so the fragment spans
    the pair alone."""
    records = [
        _record("sec", R1_FWD, 1010, "100M", 1187, nh=2),
        _record("sec", R2_REV, 1187, "100M", 1010, nh=2),
        _record(
            "sec", R1_FWD | SECONDARY, 5000, "60M40S", 1187, nh=2, sa="chr1,15001,+,60H40M,0,0;"
        ),
        _record(
            "sec",
            R1_FWD | SECONDARY | SUPPLEMENTARY,
            15000,
            "60H40M",
            1187,
            nh=2,
            sa="chr1,5001,+,60M40S,0,0;",
        ),
    ]
    stats, footprint = _scan_buffered(tmp_path, index, records, "genomic_footprint")
    assert footprint == [277], (
        "the secondary chimera's supplementary record joined the primary location's fragment"
    )
    assert stats.n_multimapper_groups == 0


def test_a_chain_without_sa_withholds_its_mate(index, tmp_path):
    """R1's supplementary record names no partner, and no R1 record carries SA: which alignment it belongs to is
    ambiguous, so every R1 location is withheld with it."""
    records = [
        _record("nosa", R1_FWD, 1010, "60M40S", 1187),
        _record("nosa", R1_FWD | SUPPLEMENTARY, 5000, "60H40M", 1187),
        _record("nosa", R2_REV, 1187, "100M", 1010),
    ]
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == 0 and stats.n_withheld_chimeric == 1


@pytest.mark.parametrize(
    "flag, cigar, pos, usable",
    [
        pytest.param(R1_FWD, "10H90M", 1020, False, id="forward-5prime"),
        pytest.param(R1_FWD, "90M10H", 1010, True, id="forward-3prime"),
        pytest.param(R1_REV, "90M10H", 1197, False, id="reverse-5prime"),
        pytest.param(R1_REV, "10H90M", 1197, True, id="reverse-3prime"),
    ],
)
def test_a_hard_clipped_5prime_end_is_withheld(index, tmp_path, flag, cigar, pos, usable):
    """A hard clip removes the bases from the record, and at a read's 5' end they are the molecule's end: the mate's
    alignment is not wholly in its record, so it is read as chimeric. A hard clip at the 3' end ends no molecule.
    The mate is R2 at 1100 (forward when R1 is reverse) or 1187."""
    mate_flag = R2_REV if flag == R1_FWD else R2_FWD
    mate_pos = 1187 if flag == R1_FWD else 1100
    records = [
        _record("hard", flag, pos, cigar, mate_pos),
        _record("hard", mate_flag, mate_pos, "100M", pos),
    ]
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == (1 if usable else 0)
    assert stats.n_withheld_chimeric == (0 if usable else 1)


def test_the_annotated_bam_labels_a_chimeric_template(index, tmp_path):
    """A withheld chimeric template's records, its supplementary record too, are written unresolved (ZF 0), class
    `chimeric`. A placed template's supplementary record is written with the same mate's primary location, never swept
    up as intergenic gDNA (ZF 0x25)."""
    records = [
        r for k in range(200) for r in _pair(f"ok{k:03d}", 1010 + k, "100M", 1100 + k, "100M")
    ]
    records += _spanning_chimera()
    records += _spanning_chimera("alt") + [
        _record("alt", R1_FWD | SECONDARY, 1010, "100M", 1187, nh=2)
    ]
    out = tmp_path / "annotated.bam"
    config = PipelineConfig(
        em=EMConfig(seed=7), scan=BamScanConfig(total_threads=1), annotated_bam_path=out
    )
    run_pipeline(_bam(tmp_path, records), index, config=config)
    with pysam.AlignmentFile(str(out), "rb") as bam:
        rows = [(r.query_name, r.is_supplementary, r.get_tag("ZF"), r.get_tag("ZC")) for r in bam]
    chimera = [(zf, zc) for q, _supp, zf, zc in rows if q == "chimera"]
    assert len(chimera) == 3 and set(chimera) == {(0, "chimeric")}
    alt_supp = [zf for q, supp, zf, _zc in rows if q == "alt" and supp]
    assert len(alt_supp) == 1 and alt_supp[0] != 0x25 and alt_supp[0] & 0x01


# ── a record's integer tags: NM and NH ─────────────────────────────────────────────────────────────────────────


def _scan_nm(base, index, records):
    """The scan's stats, and the NM of each fragment it buffered."""
    stats, _strand, buffer, _payload = scan_and_buffer(
        _bam(base, records), index, BamScanConfig(total_threads=1)
    )
    return stats, [int(x) for chunk in buffer.iter_chunks_consuming() for x in chunk.nm]


def test_a_record_without_nm_is_counted_and_read_as_zero(index, tmp_path):
    """A record without NM is counted, and its edit distance read as 0: a disclosed approximation, which can favor an
    alignment of unknown NM over one whose NM is known. STAR writes NM only on request."""
    records = [
        _record("no_nm", R1_FWD, 1010, "100M", 1100, nm=3),
        _record("no_nm", R2_REV, 1100, "100M", 1010, nm=None),
    ]
    stats, nm = _scan_nm(tmp_path, index, records)
    assert nm == [3]
    assert stats.n_nm_tag_missing == 1 and stats.n_nm_tag_invalid == 0


def test_tags_of_another_type_are_counted_and_read_as_absent(index, tmp_path):
    """NM and NH are integers. One held as a string is an input defect: counted, and read as absent (NM 0, NH 1)."""
    records = _pair("typed", 1010, "100M", 1100, "100M")
    records[0].set_tag("NM", "2", "Z")
    records[1].set_tag("NH", "1", "Z")
    stats, nm = _scan_nm(tmp_path, index, records)
    assert nm == [0] and stats.n_placed_unique == 1 and stats.n_nh_above_reported == 0
    assert stats.n_nm_tag_invalid == 1 and stats.n_nh_tag_invalid == 1
    assert stats.n_nm_tag_missing == 0 and stats.n_nh_tag_missing == 0


def test_a_record_without_nh_is_counted(index, tmp_path):
    """An aligner that writes no NH (bwa) marks its other alignments secondary instead: each record is counted, and its
    NH reads 1."""
    records = [
        _record("no_nh", R1_FWD, 1010, "100M", 1100, nh=None),
        _record("no_nh", R2_REV, 1100, "100M", 1010, nh=None),
    ]
    stats, _nm = _scan_nm(tmp_path, index, records)
    assert stats.n_placed_unique == 1 and stats.n_nh_above_reported == 0
    assert stats.n_nh_tag_missing == 2


def test_records_of_one_alignment_that_disagree_on_nm_keep_the_larger(index, tmp_path):
    """R1's alignment written twice, as STAR writes it beside each partner, with NM 1 and NM 4: an input defect, counted
    once for the alignment, which keeps the larger NM. R2 at 1100 and at 1600 (NM 0) make two hits."""
    records = [
        _record("nm_conflict", R1_FWD, 1010, "100M", 1100, nh=2, nm=1),
        _record("nm_conflict", R2_REV, 1100, "100M", 1010, nh=2),
        _record("nm_conflict", R1_FWD | SECONDARY, 1010, "100M", 1600, nh=2, nm=4),
        _record("nm_conflict", R2_REV | SECONDARY, 1600, "100M", 1010, nh=2),
    ]
    stats, nm = _scan_nm(tmp_path, index, records)
    assert nm == [4, 4], "the alignment did not keep the larger NM"
    assert stats.n_nm_conflicting == 1


# ── multiplicity: a template's distinct valid hits ──────────────────────────────────────────────────


def test_two_distinct_valid_hits_are_a_multimapper(index, tmp_path):
    """R1 at [1010,1110); R2 at [1100,1200) (L 190) and at [1600,1700) (L 690): two molecules."""
    records = [
        _record("two", R1_FWD, 1010, "100M", 1100, nh=2),
        _record("two", R2_REV, 1100, "100M", 1010, nh=2),
        _record("two", R2_REV | SECONDARY, 1600, "100M", 1010, nh=2),
    ]
    stats = _scan(tmp_path, index, records)
    assert stats.n_multimapper_groups == 1 and stats.n_multimapper_alignments == 2


def test_a_spliced_and_a_contiguous_reading_stay_two_hits(index, tmp_path):
    """R1's record twice, as STAR writes it beside each partner, one place; R2 from 1150, contiguous (`100M`, 50 bases
    into tK's intron) and spliced across tK's intron [1200,2100) (`50M900N50M`). One start, two readings of L 240: the
    EM decides between them, so nothing may merge them into one hit."""
    records = [
        _record("compete", R1_FWD, 1010, "100M", 1150, nh=2),
        _record("compete", R2_REV, 1150, "100M", 1010, nh=2),
        _record("compete", R1_FWD | SECONDARY, 1010, "100M", 1150, nh=2),
        _record("compete", R2_REV | SECONDARY, 1150, "50M900N50M", 1010, nh=2, xs="+"),
    ]
    stats = _scan(tmp_path, index, records)
    assert stats.n_multimapper_groups == 1 and stats.n_multimapper_alignments == 2


def test_an_nh_above_the_records_reported_is_counted(index, tmp_path):
    """NH 3, and each mate reported in two records: a truncated output, counted. The places reported are the template's
    multiplicity: R1 at 1010 pairs with R2 at 1100 and 1600, R1 at 1500 with R2 at 1600."""
    records = _pair("trunc", 1010, "100M", 1100, "100M", nh=3) + _pair(
        "trunc", 1500, "100M", 1600, "100M", nh=3, secondary=True
    )
    stats = _scan(tmp_path, index, records)
    assert stats.n_nh_above_reported == 1
    assert stats.n_multimapper_groups == 1 and stats.n_multimapper_alignments == 3


def test_a_read_pair_written_in_two_places_is_counted_in_each_and_the_warning_advises_collating(
    index, tmp_path, caplog
):
    """One template's two alignments (NH 2) written apart, another template between them, in a BAM that is not
    collated, as STAR's unsorted output can write a chimeric multimapper. The scan reads each run of the name as a
    template, so the pair is counted twice and each run's NH is above its records. The warning names both causes, a
    truncated output and a pair split in an output that is not collated, and advises collating."""
    records = (
        _pair("split", 1010, "100M", 1100, "100M", nh=2)
        + _pair("between", 2150, "100M", 2250, "100M")
        + _pair("split", 1500, "100M", 1600, "100M", nh=2, secondary=True)
    )
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chr1", "LN": GENOME}]}
    path = str(tmp_path / "split.bam")
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for r in records:
            out.write(r)
    stats, _strand, _buffer, _payload = scan_and_buffer(path, index, BamScanConfig(total_threads=1))
    assert stats.n_fragments == 3, (
        "the split pair is one fragment in each place, beside the pair between"
    )
    assert stats.n_nh_above_reported == 2
    with caplog.at_level(logging.WARNING, logger="rigel.pipeline"):
        _log_hit_verdicts(stats)
    warning = " ".join(r.getMessage() for r in caplog.records if r.name == "rigel.pipeline")
    assert "truncated" in warning and "two places" in warning and "samtools collate" in warning


def test_the_aligners_pairing_is_not_read(index, tmp_path):
    """STAR's HI groups pair R1 at 1010 with R2 at 10290 (too long) and R1 at 10220 with R2 at 1100 (facing away); the
    true molecules are the other two combinations, in tK (L 190) and in T1 (L 170). The search reads geometry, not HI,
    so it keeps both: a multimapper, where pairing by HI would withhold the template."""
    records = [
        _record("hi", R1_FWD, 1010, "100M", 10290, nh=2, hi=1),
        _record("hi", R2_REV, 10290, "100M", 1010, nh=2, hi=1),
        _record("hi", R1_FWD | SECONDARY, 10220, "100M", 1100, nh=2, hi=2),
        _record("hi", R2_REV | SECONDARY, 1100, "100M", 10220, nh=2, hi=2),
    ]
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == 1, "the pairing followed HI"
    assert stats.n_multimapper_groups == 1 and stats.n_multimapper_alignments == 2
    assert _rejected(stats)["length"] == 1 and _rejected(stats)["outward"] == 1


def test_the_annotated_bam_labels_a_withheld_template_unresolved(index, tmp_path):
    """A withheld template's records are written unresolved (ZF 0), class `unpaired`, not as intergenic gDNA."""
    records = [
        r for k in range(200) for r in _pair(f"ok{k:03d}", 1010 + k, "100M", 1100 + k, "100M")
    ]
    records += _pair("outward", 5300, "100M", 5100, "100M")
    out = tmp_path / "annotated.bam"
    config = PipelineConfig(
        em=EMConfig(seed=7), scan=BamScanConfig(total_threads=1), annotated_bam_path=out
    )
    run_pipeline(_bam(tmp_path, records), index, config=config)
    with pysam.AlignmentFile(str(out), "rb") as bam:
        tags = {(r.query_name, r.is_read1): (r.get_tag("ZF"), r.get_tag("ZC")) for r in bam}
    assert tags[("outward", True)] == tags[("outward", False)] == (0, "unpaired")
    assert tags[("ok000", True)][0] & 0x01, "a placed template stays resolved"


# ── the annotated-path rule: one annotated transcript holds every junction a hit observes ─────────────────────────────


def _withheld(stats):
    return {
        "unpaired": stats.n_withheld_unpaired,
        "unannotated_splice": stats.n_withheld_unannotated_splice,
    }


def test_a_novel_junction_is_withheld_and_a_contiguous_reading_kept(index, tmp_path):
    """HI 1 splices F across [1060,1160), inside gK, where no transcript has an intron; HI 2 reads the same pair
    contiguous. The spliced hit is dropped and the contiguous one kept: one place, so a unique mapper."""
    records = _pair("novel", 1010, "50M100N50M", 1300, "100M", nh=2, hi=1, xs="+") + _pair(
        "novel", 1010, "100M", 1300, "100M", nh=2, hi=2, secondary=True
    )
    stats = _scan(tmp_path, index, records)
    assert _rejected(stats)["novel_junction"] == 1
    assert stats.n_fragments == 1 and stats.n_multimapper_groups == 0
    assert _withheld(stats) == {"unpaired": 0, "unannotated_splice": 0}


def test_an_annotated_and_a_novel_junction_are_a_novel_junction(index, tmp_path):
    """F crosses T1's intron [10110,10210), R crosses [10240,10340), which no transcript has. One matching junction
    is not enough: the hit is withheld, an unannotated splice."""
    stats = _scan(tmp_path, index, _pair("half", 10100, "10M100N10M", 10220, "20M100N20M", xs="+"))
    assert _rejected(stats)["novel_junction"] == 1
    assert stats.n_fragments == 0
    assert _withheld(stats) == {"unpaired": 0, "unannotated_splice": 1}


def test_annotated_junctions_no_one_transcript_holds_are_unsupported(index, index_t3, tmp_path):
    """F crosses T1's intron [10110,10210), R T2's [10300,11300): each is annotated, and no transcript holds both
    until T3 does."""
    records = _pair("combo", 10100, "10M100N10M", 10290, "10M1000N10M", xs="+")
    without = _scan(tmp_path, index, records)
    assert _rejected(without)["unsupported"] == 1 and without.n_fragments == 0
    assert _withheld(without)["unannotated_splice"] == 1
    with_t3 = _scan(tmp_path, index_t3, records)
    assert sum(_rejected(with_t3).values()) == 0 and with_t3.n_fragments == 1


def test_a_spliced_hit_needs_a_holder_overlapping_both_mates(index, tmp_path):
    """F splices across tK's intron [1200,2100) (`50M900N50M` from 1150); R lies wholly past tK's end, at [2450,2550).
    Short along the genome (L 500), so no supporting transcript is needed for its length, but tK, its one holder, does
    not overlap R: no one transcript explains both mates, so the hit is unsupported. R at [2350,2450) runs 50
    bases past tK's end and still overlaps it: overlap, not containment, so that hit is usable, its extra bases the
    EM's overhang."""
    past = _scan(tmp_path, index, _pair("past", 1150, "50M900N50M", 2450, "100M", xs="+"))
    assert past.n_fragments == 0, "a holder that misses a mate made the hit usable"
    assert _rejected(past)["unsupported"] == 1
    assert _withheld(past) == {"unpaired": 0, "unannotated_splice": 1}
    overhang = _scan(tmp_path, index, _pair("overhang", 1150, "50M900N50M", 2350, "100M", xs="+"))
    assert sum(_rejected(overhang).values()) == 0 and overhang.n_fragments == 1


def test_mates_whose_junctions_overlap_unequal_contradict(index, tmp_path):
    """F splices at T1's donor 10110, R at 10115, both to 10210: the mates disagree on the donor, so no molecule
    carries both junctions."""
    stats = _scan(tmp_path, index, _pair("donor", 10100, "10M100N10M", 10105, "10M95N15M", xs="+"))
    assert _rejected(stats)["contradictory"] == 1 and stats.n_fragments == 0


def test_a_mate_inside_the_junction_its_partner_skips_contradicts_it(index, tmp_path):
    """F skips [1200,2100) and R lies wholly inside it. tK holds the junction and overlaps both mates, and the length
    less the junction is in range, but one molecule cannot skip R's bases and hold them: the pair is withheld, no
    fragment, and trains no strand."""
    stats = _scan(tmp_path, index, _pair("inside", 1150, "50M900N50M", 1500, "100M", xs="+"))
    assert stats.n_fragments == 0, "a mate was paired with a junction that removes it"
    assert _rejected(stats)["contradictory"] == 1
    assert _withheld(stats) == {"unpaired": 0, "unannotated_splice": 1}
    assert stats.n_strand_trained == 0


@pytest.mark.parametrize("d", [1, 3, 40])
@pytest.mark.parametrize("nm", [None, 0, 40])
@pytest.mark.parametrize("side", ["donor", "acceptor"])
def test_a_mate_that_holds_a_base_its_partner_skips_contradicts_it(index, tmp_path, side, nm, d):
    """One mate crosses tK's intron [1200,2100), 50 bases each side; the other is contiguous, 100 bases, and runs ``d``
    of them into it past either splice site. The exon across does not share the first of them, so the read holds a base
    of the intron that its partner skips: the pair is no molecule, however short the run and whatever the read's
    mismatches, whose places NM does not tell. It is withheld and trains no strand."""
    if side == "donor":
        records = _pair("run", 1100 + d, "100M", 1150, "50M900N50M", xs="+")
    else:
        records = _pair("run", 1150, "50M900N50M", 2100 - d, "100M", xs="+")
    records[side == "acceptor"].set_tag("NM", nm)
    stats = _scan(tmp_path, index, records)
    assert stats.n_fragments == stats.n_strand_trained == 0
    assert _rejected(stats)["contradictory"] == 1


@pytest.mark.parametrize(
    "r_pos, r_cigar",
    [
        pytest.param(10210, "92M", id="its-second-junction"),
        pytest.param(10090, "20M100N92M", id="from-the-second-block"),
        pytest.param(10207, "93M1000N20M", id="from-the-first-of-two-blocks"),
    ],
)
def test_every_block_of_a_mate_is_held_against_every_junction_its_partner_skips(
    index_t3, tmp_path, r_pos, r_cigar
):
    """F skips both of T3's introns, [10110,10210) and [10300,11300). R holds bases of one of them: of the second, past
    an exon it reads whole; of the second, from its second block, the first intron skipped; of the first, before a block
    that lies past both. The other pairs of a block and a junction show nothing."""
    records = _pair("one", 10100, "10M100N90M1000N10M", r_pos, r_cigar, xs="+")
    stats = _scan(tmp_path, index_t3, records)
    assert stats.n_fragments == 0 and _rejected(stats)["contradictory"] == 1


def test_mates_on_two_exons_with_no_junction_read_are_spliced(index, tmp_path):
    """Neither read crosses tK's intron [1200,2100), and along the genome the pair is 1,100 bases, longer than any
    fragment: only a splice makes it one molecule, 200 bases. No mate lies in what its partner skips, for neither skips
    anything."""
    stats = _scan(tmp_path, index, _pair("implicit", 1100, "100M", 2100, "100M"))
    assert stats.n_fragments == stats.n_census_spliced_implicit == 1
    assert sum(_rejected(stats).values()) == 0


def test_a_contradicted_placement_leaves_the_pair_its_others(index, tmp_path):
    """R2 lies inside the junction R1 skips and, in its other alignment, past it: one placement goes, and the pair is
    a unique mapper that trains the strand model once."""
    records = [
        _record("other", R1_FWD, 1150, "50M900N50M", 1500, nh=2, xs="+"),
        _record("other", R2_REV, 1500, "100M", 1150, nh=2),
        _record("other", R2_REV | SECONDARY, 2150, "100M", 1150, nh=2),
    ]
    stats = _scan(tmp_path, index, records)
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert _rejected(stats)["contradictory"] == 1 and stats.n_strand_trained == 1


def test_motifs_naming_both_strands_contradict(index, tmp_path):
    """T1's junction read on '+' by F and on '-' by R; and, in a second template, a record whose XS and ts
    disagree, whose own motif is ambiguous. Either way the hit names both strands."""
    mates = [
        _record("opposite", R1_FWD, 10100, "10M100N10M", 10105, xs="+"),
        _record("opposite", R2_REV, 10105, "5M100N10M", 10100, xs="-"),
    ]
    stats = _scan(tmp_path, index, mates)
    assert _rejected(stats)["contradictory"] == 1 and stats.n_fragments == 0
    tags = [
        _record("tags", R1_FWD, 10100, "10M100N10M", 10300, xs="+", ts="-"),
        _record("tags", R2_REV, 10300, "10M", 10100),
    ]
    stats = _scan(tmp_path, index, tags)
    assert _rejected(stats)["contradictory"] == 1 and stats.n_fragments == 0


@pytest.mark.parametrize("primary", [False, True])
@pytest.mark.parametrize(
    ("first", "second", "reason"),
    [
        ("+", "-", "contradictory"),
        (None, "-", "novel_junction"),
        (None, "+", None),
        ("+", "+", None),
    ],
)
def test_repeated_location_combines_splice_strands(index, tmp_path, primary, first, second, reason):
    # T1's junction belongs to the plus strand. STAR can repeat one mate's
    # alignment in several records. Keep its geometry once and read all tags.
    flag = R1_FWD if primary else R1_FWD | SECONDARY
    records = [
        _record("copies", flag, 10100, "10M100N10M", 10300, xs=first),
        _record("copies", R1_FWD | SECONDARY, 10100, "10M100N10M", 10300, xs=second),
        _record("copies", R2_REV, 10300, "10M", 10100),
    ]
    for order in (records, records[::-1]):
        stats = _scan_collated(tmp_path / "copies.bam", index, order)
        assert stats.n_fragments == int(reason is None)
        assert _rejected(stats) == {k: int(k == reason) for k in REASONS}
        assert stats.n_withheld_unannotated_splice == int(reason is not None)
        # The tag census still describes individual records.
        assert stats.n_sj_tag_tagged == 1 + int(first is not None)
        assert stats.n_sj_tag_untagged == int(first is None)
        assert stats.n_sj_tag_conflicting == 0


def test_a_junction_is_held_on_its_motifs_strand_or_either_without_one(index, tmp_path):
    """T1's intron [10110,10210) is on '+': read on '-' it is a junction no transcript has; read with no tag it
    matches at either strand."""
    opposite = _scan(tmp_path, index, _pair("minus", 10100, "10M100N10M", 10300, "10M", xs="-"))
    assert _rejected(opposite)["novel_junction"] == 1 and opposite.n_fragments == 0
    untagged = _scan(tmp_path, index, _pair("untagged", 10100, "10M100N10M", 10300, "10M"))
    assert sum(_rejected(untagged).values()) == 0 and untagged.n_fragments == 1


def test_a_spliced_pair_outside_every_gene_is_withheld(index, tmp_path):
    stats = _scan(tmp_path, index, _pair("intergenic", 15000, "50M100N50M", 15200, "100M", xs="+"))
    assert _rejected(stats)["novel_junction"] == 1
    assert stats.n_fragments == 0 and stats.n_intergenic == 0
    assert _withheld(stats) == {"unpaired": 0, "unannotated_splice": 1}


def test_the_length_is_judged_before_the_junctions(index, tmp_path):
    """A pair 2,000 bases long with a novel junction is no molecule: rejected for its length, so the rule withholds
    only molecules, each with a fragment length."""
    stats = _scan(tmp_path, index, _pair("long", 15000, "50M100N50M", 17000, "100M", xs="+"))
    assert _rejected(stats)["length"] == 1 and _rejected(stats)["novel_junction"] == 0
    assert _withheld(stats) == {"unpaired": 1, "unannotated_splice": 0}


def test_a_template_with_a_molecule_the_rule_withheld_is_an_unannotated_splice(index, tmp_path):
    """HI 1 is too long, HI 2 a molecule with a novel junction: the template is an unannotated splice, not
    unpaired."""
    records = _pair("both", 15000, "50M100N50M", 17000, "100M", nh=2, hi=1, xs="+") + _pair(
        "both", 15000, "50M100N50M", 15200, "100M", nh=2, hi=2, secondary=True, xs="+"
    )
    stats = _scan(tmp_path, index, records)
    assert _rejected(stats)["length"] == 1 and _rejected(stats)["novel_junction"] == 1
    assert _withheld(stats) == {"unpaired": 0, "unannotated_splice": 1}


def test_the_annotated_bam_labels_an_unannotated_splice(index, tmp_path):
    """A template the rule withheld is written unresolved (ZF 0), class `unannotated_splice`."""
    records = [
        r for k in range(200) for r in _pair(f"ok{k:03d}", 1010 + k, "100M", 1100 + k, "100M")
    ]
    records += _pair("intergenic", 15000, "50M100N50M", 15200, "100M", xs="+")
    out = tmp_path / "annotated.bam"
    config = PipelineConfig(
        em=EMConfig(seed=7), scan=BamScanConfig(total_threads=1), annotated_bam_path=out
    )
    run_pipeline(_bam(tmp_path, records), index, config=config)
    with pysam.AlignmentFile(str(out), "rb") as bam:
        tags = {(r.query_name, r.is_read1): (r.get_tag("ZF"), r.get_tag("ZC")) for r in bam}
    assert tags[("intergenic", True)] == tags[("intergenic", False)] == (0, "unannotated_splice")


def test_no_intron_lies_among_a_mates_clipped_bases(tmp_path):
    """A 5' soft clip is read bases, all of them the molecule's, though they are aligned nowhere. So an intron of the
    supporting transcript that the clip runs over cuts nothing: the molecule has the clip's length there on any path."""
    rows = [
        ("gC", "tLead", [(500, 1188), (1198, 1300), (2400, 2500)]),
        ("gT", "tTrail", [(5000, 5100), (6200, 6300), (6310, 7000)]),
    ]
    idx = _index(tmp_path, rows)
    # F `10S50M` at 1200 has its 5' end at 1190, inside [1188,1198); to 2470 less [1300,2400) that is 180 bases. R
    # `50M10S` at 6248 has its 5' end at 6308, inside [6300,6310); from 5050 less [5100,6200) that is 158
    pairs = {
        180: _pair("lead_clip", 1200, "10S50M", 2420, "50M"),
        158: _pair("trail_clip", 5050, "50M", 6248, "50M10S"),
    }
    for length, records in pairs.items():
        accepted = _scan(tmp_path, idx, records, max_frag_length=length)
        assert accepted.n_fragments == 1 and sum(_rejected(accepted).values()) == 0
        rejected = _scan(tmp_path, idx, records, max_frag_length=length - 1)
        assert rejected.n_fragments == 0 and _rejected(rejected)["length"] == 1


#: A hole in tF's first exon, by its length in the annotation and whether it is an intron: the shortest has two splice
#: sites of two bases each.
HOLES = [(1, False), (2, False), (3, False), (4, True)]


@pytest.mark.parametrize("hole, intron", HOLES)
def test_a_hole_too_short_for_two_splice_sites_is_no_intron(tmp_path, hole, intron):
    """An annotation writes a frameshift as an exon with a hole of one to three bases, which the RNA holds. R1 reads
    straight through the hole and R2 lies past an intron neither mate read: one spliced molecule, 200 bases, whole in
    tF's exons. A hole of four bases is an intron, which R1 contradicts. Between the mates the hole is no splice."""
    exons = [(1000, 1100), (1100 + hole, 1200), (2100, 2400)]
    index = _index(tmp_path, [("gF", "tF", exons)])
    frame = _pair("frame", 1050, "100M", 2150, "100M")
    stats, exon_bp = _scan_buffered(tmp_path, index, frame, "exon_bp")
    assert stats.n_fragments == stats.n_census_spliced_implicit == int(not intron)
    assert _rejected(stats)["length"] == int(intron)
    assert set(exon_bp) == (set() if intron else {200})
    stats = _scan(tmp_path, index, _pair("hole", 1000, "80M", 1120 + hole, "60M"))
    assert stats.n_fragments == 1 and stats.n_census_spliced_implicit == int(intron)


@pytest.mark.parametrize("hole", [0, 1, 2, 3])
def test_a_frameshift_moves_no_fragment_to_another_isoform(tmp_path, hole):
    """Twenty pairs read F's first two exons and five its last two. H has the first exon too, and no junction that the
    five read. Without a hole F takes all 25, and a hole of up to three bases in F's first exon, which the twenty read
    through, changes nothing. Priced as overhang those bases gave H 19 of them."""
    rows = [
        ("gG", "F", [(1000, 1100), (1100 + hole, 1200), (2100, 2300), (2700, 2800)]),
        ("gG", "H", [(1000, 1200), (2100, 2320), (2800, 2970)]),
    ]
    records = []
    for i in range(20):
        records += _pair(f"shared{i}", 1040 + i, "100M", 1150, "50M900N50M")
    for i in range(5):
        records += _pair(f"own{i}", 2100 + i, "100M", 2250, "50M400N50M")
    config = PipelineConfig(
        em=EMConfig(assignment_mode="fractional"), scan=BamScanConfig(total_threads=1)
    )
    index = _index(tmp_path, rows)
    counts = run_pipeline(_bam(tmp_path, records), index, config=config).estimator.t_counts.sum(1)
    found = dict(zip(index.t_df["t_id"], counts))
    assert found["F"] == pytest.approx(25.0, abs=1e-6) and found["H"] == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize("op", ["N", "D"])
@pytest.mark.parametrize("skip, intron", HOLES)
def test_a_skip_too_short_for_two_splice_sites_is_a_deletion(tmp_path, skip, intron, op):
    """R1 skips bases of tF's first exon, where the annotation has a hole of the same length. As `N` a skip of four is
    tF's intron, spliced; a shorter one is a deletion, as when the aligner writes `D`: an unspliced read that trains no
    strand, deposits on no junction and covers the exon whole."""
    index = _index(tmp_path, [("gF", "tF", [(1000, 1100), (1100 + skip, 1400)])])
    records = _pair("skip", 1060, f"40M{skip}{op}60M", 1200, "100M", xs="+")
    stats, payload = _scan_full(tmp_path, index, records)
    spliced = intron and op == "N"
    assert stats.n_fragments == 1 and stats.n_sj_observed == int(spliced)
    assert stats.n_strand_trained == stats.n_with_annotated_sj == int(spliced)
    assert int(payload.sj_count.sum()) == int(spliced)


# ── a mismatch's place: NM counts the mismatches and does not say where they are ────────────────────────────────


def _edited(records, mate, cigar):
    """The pair with one mismatch in ``mate``, at the end ``cigar`` writes it."""
    records[mate].cigarstring = cigar
    records[mate].set_tag("NM", 1)
    return records


@pytest.mark.parametrize("cigar", ["99=1X", "100M"])
def test_a_mismatch_elsewhere_lets_no_intron_base_teach_the_strands(index, tmp_path, cigar):
    """Six DNA pairs that a splice fits by chance: F crosses tK's intron [1200,2100), and R begins one base inside it,
    the intron's own. R's one mismatch lies at its other end, 99 bases away. The base still contradicts the splice."""
    records = []
    for i in range(6):
        pair = _pair(f"dna{i}", 1140 + i, f"{60 - i}M900N{40 + i}M", 2099, "100M", xs="+")
        records += _edited(pair, 1, cigar)
    stats = _scan(tmp_path, index, records)
    assert _rejected(stats)["contradictory"] == 6
    assert stats.n_fragments == stats.n_strand_trained == 0


@pytest.mark.parametrize("cigar", ["99=1X", "100M"])
def test_a_mismatch_of_one_mate_excuses_no_base_of_the_other(index, tmp_path, cigar):
    """F ends one base inside tK's intron, the intron's own, and R lies past it with a mismatch at its far end. F
    contradicts tK, whose splice alone makes the pair one molecule: too long, and no implicit splice."""
    records = _edited(_pair("other", 1101, "100M", 2150, "100M"), 1, cigar)
    stats = _scan(tmp_path, index, records)
    assert _rejected(stats)["length"] == 1
    assert stats.n_fragments == stats.n_census_spliced_implicit == 0
