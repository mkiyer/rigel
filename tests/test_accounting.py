"""Every read pair has exactly one outcome and every record exactly one status, both counted by the scan.

A read pair (a template) is a run of records sharing a read name, filtered records included. Its outcome, decided in
this order: excluded (every record unmapped, or one of them QC-failed or a skipped duplicate); withheld, by reason (`off_index` >
`chimeric` > `unannotated_splice` > `unpaired`, and `unpaired` by the furthest check any hit reached, `missing_mate` <
`reference` < `strand` < `outward` < `length` < `oversized`); excluded by the multimap option; or placed, unique or multimapping by
its usable hits. A record is filtered, used (its alignment is a location of a usable hit), unused (in a placed
template, in no usable hit) or unplaced (every eligible record of a template with any other outcome). So

    read pairs = excluded + withheld + excluded by the option + placed unique + placed multimapping
    records = filtered + used + unused + unplaced

Each flag counter counts every record carrying its flag; `proper_pair` counts the primary records flagged as a proper
pair. The toy reference is `test_hit_verdict.py`'s: tK (+) [1000,1200) [2100,2400) on chr1, T1 and T2 near 10 kb; the
index holds chr1 only, so chr2 is off the index.
"""

from __future__ import annotations

import itertools
import multiprocessing
import random
import sys

import pysam
import pytest

from rigel.config import BamScanConfig
from rigel.pipeline import scan_and_buffer
from test_hit_verdict import (
    GENOME,
    R1_FWD,
    R1_REV,
    R2_FWD,
    R2_REV,
    SECONDARY,
    SUPPLEMENTARY,
    TOY,
    _bam,
    _index,
    _pair,
    _record,
)

UNMAPPED, MATE_UNMAPPED, QC_FAIL, DUPLICATE = 0x4, 0x8, 0x200, 0x400


@pytest.fixture(scope="module")
def index(tmp_path_factory):
    return _index(tmp_path_factory.mktemp("accounting"))


def _unmapped(qname, read1, pos, extra=0):
    """A record the aligner left unmapped, placed beside its mate as aligners place one."""
    a = pysam.AlignedSegment()
    a.query_name = qname
    a.flag = 0x1 | UNMAPPED | (0x40 if read1 else 0x80) | extra
    a.reference_id = 0
    a.reference_start = pos
    a.next_reference_id = 0
    a.next_reference_start = pos
    a.query_sequence = "A" * 50
    a.query_qualities = pysam.qualitystring_to_array("I" * 50)
    return a


def _counters_bam_records():
    """Sixteen read names, each a case; the comment gives its outcome and its records' statuses."""
    nh2 = {"nh": 2}
    rec = []
    # a: placed unique, genic (inside tK's first exon): 2 used
    rec += _pair("a_unique", 1050, "50M", 1100, "50M")
    # b: placed multimapping, two usable hits (6000/6200, 8000/8200), intergenic; the cross pairs are rejected,
    # (6000, 8200) for length and (8000, 6200) for facing outward: 4 used
    rec += _pair("b_multi", 6000, "50M", 6200, "50M", **nh2)
    rec += _pair("b_multi", 8000, "50M", 8200, "50M", secondary=True, **nh2)
    # q: placed multimapping; R1's alignment at 6500 is written twice, as STAR writes a mate beside each partner, and
    # pairs with R2 at 6700 and at 6600: two usable hits, and the repeated record is used with the alignment: 4 used
    rec += _pair("q_repeat", 6500, "50M", 6700, "50M", **nh2)
    rec += _pair("q_repeat", 6500, "50M", 6600, "50M", secondary=True, **nh2)
    # c: placed unique; R2's secondary at 9500 pairs only with R1 at 7000, too long: 2 used, 1 unused
    rec += _pair("c_rejected", 7000, "50M", 7200, "50M", **nh2)
    rec.append(_record("c_rejected", R2_REV | SECONDARY, 9500, "50M", 7000, nh=2))
    # d: placed unique; R1's secondary on chr2 has no R2 there, so it is in no candidate hit: 2 used, 1 unused
    rec += _pair("d_nohit", 4000, "50M", 4200, "50M", **nh2)
    rec.append(_record("d_nohit", R1_FWD | SECONDARY, 100, "50M", 4200, nh=2, ref=1))
    # e: placed unique; a supplementary record of R1 that names its primary in SA: 2 used, 1 unused
    rec += _pair("e_supp", 3000, "50M", 3200, "50M")
    rec.append(
        _record("e_supp", R1_FWD | SUPPLEMENTARY, 15000, "25M25S", 3200, sa="chr1,3001,+,50M,60,0;")
    )
    # f: withheld unpaired, missing mate: R2 unmapped (filtered): 1 unplaced, 1 filtered
    rec.append(_record("f_missing", (R1_FWD & ~0x2) | MATE_UNMAPPED, 12000, "50M", 12000))
    rec.append(_unmapped("f_missing", read1=False, pos=12000))
    # g: withheld unpaired, reference: R2 on chr2: 2 unplaced
    rec.append(_record("g_reference", R1_FWD, 13000, "50M", 500))
    rec.append(_record("g_reference", R2_REV, 500, "50M", 13000, ref=1))
    # h: withheld unpaired, strand: both forward: 2 unplaced
    rec.append(_record("h_strand", R1_FWD, 14000, "50M", 14200))
    rec.append(_record("h_strand", R2_FWD, 14200, "50M", 14000))
    # i: withheld unpaired, outward: R1 reverse at 16000, R2 forward at 16300: 2 unplaced
    rec.append(_record("i_outward", R1_REV, 16000, "50M", 16300))
    rec.append(_record("i_outward", R2_FWD, 16300, "50M", 16000))
    # j: withheld unpaired, length: 1,550 bases along the genome, no transcript between: 2 unplaced
    rec += _pair("j_length", 17000, "50M", 18500, "50M")
    # k: withheld, an unannotated splice: [1200,2101) is one base from tK's intron: 2 unplaced
    rec += _pair("k_novel", 1150, "50M901N50M", 2200, "50M", xs="+")
    # l: withheld, off the index: both mates on chr2: 2 unplaced
    rec += _pair("l_off_index", 1000, "50M", 1200, "50M", ref=1)
    # m: withheld, chimeric: R1's record carries SA: 2 unplaced
    rec.append(_record("m_chimeric", R1_FWD, 19000, "50M", 19200, sa="chr1,5001,+,30M20S,60,0;"))
    rec.append(_record("m_chimeric", R2_REV, 19200, "50M", 19000))
    # n: excluded, both mates unmapped, one also QC-failed: 2 filtered
    rec.append(_unmapped("n_unmapped", read1=True, pos=5500, extra=MATE_UNMAPPED | QC_FAIL))
    rec.append(_unmapped("n_unmapped", read1=False, pos=5500, extra=MATE_UNMAPPED))
    # o: excluded, a copy: both primaries are skipped duplicates, which leaves out its supplementary record too: 3
    # filtered
    rec.append(_record("o_nohit", R1_FWD | DUPLICATE, 5600, "50M", 5800))
    rec.append(_record("o_nohit", R2_REV | DUPLICATE, 5800, "50M", 5600))
    rec.append(
        _record(
            "o_nohit", R1_FWD | SUPPLEMENTARY, 15500, "25M25S", 5800, sa="chr1,5601,+,50M,60,0;"
        )
    )
    return rec


#: The counters of the counters BAM, derived by hand from the comments above.
EXPECTED = {
    "total": 40,
    "filtered": 6,
    "qc_fail": 1,
    "unmapped": 3,
    "duplicate": 2,
    "secondary": 6,
    "supplementary": 2,
    "proper_pair": 28,
    "n_read_pairs": 16,
    "n_excluded": 2,
    "n_excluded_duplicates": 1,
    "n_excluded_by_option": 0,
    "n_placed_unique": 4,
    "n_placed_multimapping": 2,
    "n_fragments": 6,
    "n_intergenic": 5,
    "n_withheld_unpaired": 5,
    "n_withheld_unpaired_missing_mate": 1,
    "n_withheld_unpaired_reference": 1,
    "n_withheld_unpaired_strand": 1,
    "n_withheld_unpaired_outward": 1,
    "n_withheld_unpaired_length": 1,
    "n_withheld_unannotated_splice": 1,
    "n_withheld_off_index": 1,
    "n_withheld_chimeric": 1,
    "n_records_used": 16,
    "n_records_unused": 3,
    "n_records_unplaced": 15,
    "n_hits_rejected_missing_mate": 1,
    "n_hits_rejected_reference": 1,
    "n_hits_rejected_strand": 1,
    "n_hits_rejected_outward": 2,
    "n_hits_rejected_length": 3,
    "n_hits_rejected_contradictory": 0,
    "n_hits_rejected_novel_junction": 1,
    "n_hits_rejected_unsupported": 0,
    "n_hits_rejected_off_index": 1,
    "n_hits_rejected_chimeric": 1,
    "n_nh_above_reported": 0,
}

#: The same BAM under `--no-include-multimap`: the option excludes a read pair with more than one usable hit, b and q,
#: and their 8 records are unplaced. c and d, which the aligner calls multimapping (NH 2 and a secondary record), have
#: one usable hit each and are placed.
EXPECTED_WITHOUT_MULTIMAP = {
    **EXPECTED,
    "n_excluded_by_option": 2,
    "n_placed_multimapping": 0,
    "n_fragments": 4,
    "n_intergenic": 3,
    "n_records_used": 8,
    "n_records_unplaced": 23,
}


def _bam_as_given(base, records, name="given.bam"):
    """The records in the order given, each name's records together or not: no sort."""
    bam = str(base / name)
    header = {
        "HD": {"VN": "1.6", "SO": "unsorted"},
        "SQ": [{"SN": f"chr{i + 1}", "LN": GENOME} for i in range(2)],
    }
    with pysam.AlignmentFile(bam, "wb", header=header) as out:
        for r in records:
            out.write(r)
    return bam


def _counters(stats, keys):
    return {k: getattr(stats, k) for k in keys}


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("include_multimap", [True, False], ids=["multimap", "no-multimap"])
def test_every_counter_on_the_counters_bam(index, tmp_path, threads, include_multimap):
    expected = EXPECTED if include_multimap else EXPECTED_WITHOUT_MULTIMAP
    stats, _strand, _buffer, _payload = scan_and_buffer(
        _bam(tmp_path, _counters_bam_records()),
        index,
        BamScanConfig(total_threads=threads, include_multimap=include_multimap),
    )
    assert _counters(stats, expected) == expected


def test_the_counters_do_not_depend_on_the_order_of_a_names_records(index, tmp_path):
    """Each name's records shuffled, the names kept together: a template is its records, in any order."""
    by_name: dict[str, list] = {}
    for r in _counters_bam_records():
        by_name.setdefault(r.query_name, []).append(r)
    rng = random.Random(7)
    records = []
    for name in sorted(by_name):
        group = by_name[name]
        rng.shuffle(group)
        records += group
    stats, _strand, _buffer, _payload = scan_and_buffer(
        _bam_as_given(tmp_path, records), index, BamScanConfig(total_threads=1)
    )
    assert _counters(stats, EXPECTED) == EXPECTED


def test_mismatches_beyond_32_bits_do_not_contradict_a_transcript(index, tmp_path):
    """Two mates over tK's intron, one molecule of 100 bases along tK and of 1,000 along the genome, each with an NM
    whose sum with the other's passes 32 bits: the pair is refused for that, not for its length."""
    records = _pair("wide", 1150, "50M", 2100, "50M")
    for r in records:
        r.set_tag("NM", 2_000_000_000)
    stats, _strand, _buffer, _payload = scan_and_buffer(
        _bam_as_given(tmp_path, records),
        index,
        BamScanConfig(total_threads=1, max_frag_length=500),
    )
    assert (stats.n_hits_rejected_oversized, stats.n_hits_rejected_length) == (1, 0)


#: Which records of a read pair a tool has flagged: its primary ones, as `samtools markdup` does; every one; one mate's
#: primary alone; or none.
FLAGGED = {
    "primaries": lambda r: not r.is_secondary,
    "all": lambda r: True,
    "one mate": lambda r: r.is_read1 and not r.is_secondary,
    "none": lambda r: False,
}


def _at_two_places(name, flag=0, flagged="none"):
    """A read pair with two placements, ``flag`` set on the records ``flagged`` names, and no NM on any."""
    records = _pair(name, 1050, "50M", 1100, "50M", nh=2)
    records += _pair(name, 6000, "50M", 6200, "50M", nh=2, secondary=True)
    for r in records:
        r.set_tag("NM", None)
        r.flag |= flag if FLAGGED[flagged](r) else 0
    return records


@pytest.mark.parametrize("last_first", [False, True], ids=["primary_first", "primary_last"])
@pytest.mark.parametrize("flagged", list(FLAGGED))
@pytest.mark.parametrize("flag", [DUPLICATE, QC_FAIL], ids=["duplicate", "qc_fail"])
def test_a_flagged_read_pair_is_left_out_at_every_place(index, tmp_path, flag, flagged, last_first):
    """A read pair that is a copy, or that failed quality control, is so at both places it aligns to, whichever of its
    records carry the flag and in whatever order they come. Dropping those records alone would count it at the other
    place. Left out, it lends the counters of the tags nothing, and its NH of 2 is no sign of a truncated output."""
    records = _at_two_places("multi", flag, flagged)
    stats, _strand, _buffer, _payload = scan_and_buffer(
        _bam_as_given(tmp_path, records[::-1] if last_first else records),
        index,
        BamScanConfig(total_threads=1),
    )
    out = flagged != "none"
    assert (stats.n_excluded, stats.n_placed_multimapping) == ((1, 0) if out else (0, 1))
    assert stats.n_excluded_duplicates == int(out and flag == DUPLICATE)
    assert (stats.filtered, stats.n_records_used) == ((4, 0) if out else (0, 4))
    assert stats.n_nm_tag_missing == (0 if out else 4)
    assert stats.n_nh_above_reported == 0


def test_copies_are_counted_when_they_are_kept(index, tmp_path):
    stats, _strand, _buffer, _payload = scan_and_buffer(
        _bam_as_given(tmp_path, _at_two_places("multi", DUPLICATE, "primaries")),
        index,
        BamScanConfig(total_threads=1, skip_duplicates=False),
    )
    assert (stats.n_excluded, stats.n_excluded_duplicates, stats.n_placed_multimapping) == (0, 0, 1)
    assert stats.duplicate == 2


def test_a_filtered_record_of_another_name_ends_a_read_pair(index, tmp_path):
    """A read pair is a run of records sharing a name, filtered records included: a filtered record of another name
    between a pair's two records splits it, in the scan as in the annotation pass, into two read pairs of one mate
    each, both withheld for a missing mate, with the filtered name excluded between them."""
    a1, a2 = _pair("a", 5000, "50M", 5200, "50M")
    records = [
        a1,
        _unmapped("b", True, 5500, MATE_UNMAPPED),
        _unmapped("b", False, 5500, MATE_UNMAPPED),
        a2,
    ]
    stats, _strand, _buffer, _payload = scan_and_buffer(
        _bam_as_given(tmp_path, records), index, BamScanConfig(total_threads=1)
    )
    assert (stats.n_read_pairs, stats.n_excluded, stats.n_fragments) == (3, 1, 0)
    assert stats.n_withheld_unpaired == stats.n_withheld_unpaired_missing_mate == 2
    assert (stats.filtered, stats.n_records_unplaced) == (2, 2)


@pytest.mark.parametrize("order", ["outward first", "length first"])
def test_an_unpaired_read_pair_is_withheld_for_the_furthest_check_any_hit_reached(
    index, tmp_path, order
):
    """R1 at 2700 pairs with R2 at 2600, their 5' ends facing away, and with R2's other alignment at 3900, 1,250
    bases along the genome: the pair rule reached the length check, its last, so the read pair is withheld for its
    length, in whichever order the records come."""
    r1 = _record("two_reasons", R1_FWD, 2700, "50M", 2600)
    outward = _record("two_reasons", R2_REV, 2600, "50M", 2700)
    too_long = _record("two_reasons", R2_REV | SECONDARY, 3900, "50M", 2700)
    records = [r1, outward, too_long] if order == "outward first" else [r1, too_long, outward]
    stats, _strand, _buffer, _payload = scan_and_buffer(
        _bam_as_given(tmp_path, records), index, BamScanConfig(total_threads=1)
    )
    assert (stats.n_hits_rejected_outward, stats.n_hits_rejected_length) == (1, 1)
    assert stats.n_withheld_unpaired == stats.n_withheld_unpaired_length == 1


#: An alignment of a read pair for each reason to withhold it, in their order: both mates on chr2; R1 hard-clipped at its
#: 5' end; a junction one base longer than tK's; 1,550 bases along the genome.
REFUSED = {
    "off_index": dict(f_pos=1000, f_cigar="50M", r_pos=1200, r_cigar="50M", ref=1),
    "chimeric": dict(f_pos=15000, f_cigar="5H45M", r_pos=15200, r_cigar="50M"),
    "unannotated_splice": dict(f_pos=1150, f_cigar="50M901N50M", r_pos=2200, r_cigar="50M"),
    "unpaired": dict(f_pos=17000, f_cigar="50M", r_pos=18500, r_cigar="50M"),
}


@pytest.mark.parametrize("first, second", list(itertools.combinations(REFUSED, 2)))
def test_a_read_pair_is_withheld_for_the_first_of_its_reasons(index, tmp_path, first, second):
    """One alignment refused for each of two reasons: the earlier of the two, whichever the aligner wrote first."""
    for order in ((first, second), (second, first)):
        records = [
            r
            for k, reason in enumerate(order)
            for r in _pair("two_reasons", **REFUSED[reason], nh=2, secondary=k > 0)
        ]
        stats, _strand, _buffer, _payload = scan_and_buffer(
            _bam_as_given(tmp_path, records), index, BamScanConfig(total_threads=1)
        )
        assert getattr(stats, f"n_withheld_{first}") == stats.n_read_pairs == 1


# ── every R1 location with every R2 location: each rejection is counted, and none is stored ──────────────────────


def _locations(rng, n, chimeric=None):
    """``n`` alignments of one mate over tK and past it, some on chr2, off the index, on either strand, and some
    hard-clipped at the read's 5' end, so chimeric: ``(ref, reverse, position, CIGAR)`` each. Where ``chimeric`` is a
    strand, reverse or not, every one on it is."""
    some = []
    for pos in rng.sample(range(1000, 5000), n):
        reverse, clipped = rng.random() < 0.5, rng.random() < 0.2
        clipped = clipped or reverse == chimeric
        cigar = ("45M5H" if reverse else "5H45M") if clipped else "50M"
        some.append((int(rng.random() < 0.3), reverse, pos, cigar))
    return some


def _located(name, r1s, r2s):
    """One read pair with these alignments of its mates, the first of each its primary one."""
    return [
        _record(name, flags[reverse] | (SECONDARY if k else 0), pos, cigar, pos, ref=ref)
        for flags, some in (((R1_FWD, R1_REV), r1s), ((R2_FWD, R2_REV), r2s))
        for k, (ref, reverse, pos, cigar) in enumerate(some)
    ]


@pytest.mark.parametrize(
    "seed, chimeric", [(0, None), (1, None), (2, None), (3, None), (4, False), (4, True)]
)
def test_a_template_counts_every_combination_as_that_pair_alone_is_judged(
    index, tmp_path, seed, chimeric
):
    """Every R1 location goes with every R2 location on one reference and opposite strands. A template of 21 locations a
    mate has the usable hits, and the rejections by reason, of those combinations each written as a read pair alone. One
    of them is a molecule of exactly the longest length. In two templates all R1 locations on one strand, the forward or
    the reverse one, are chimeric."""
    rng = random.Random(seed)
    r1s, r2s = _locations(rng, 20, chimeric), _locations(rng, 20)
    # the longest molecule begins past every other location, and its R1 lies on the strand where R1 can be whole
    longest = [(0, False, 5000, "50M"), (0, True, 4950 + BamScanConfig().max_frag_length, "50M")]
    r1s.append(longest[chimeric is False]), r2s.append(longest[chimeric is not False])
    alone = [
        record
        for i, a in enumerate(r1s)
        for j, b in enumerate(r2s)
        if a[0] == b[0] and a[1] != b[1]
        for record in _located(f"p{i:02d}_{j:02d}", [a], [b])
    ]

    def scan(records, name):
        return scan_and_buffer(
            _bam(tmp_path, records, name), index, BamScanConfig(total_threads=1)
        )[0]

    whole, each = scan(_located("whole", r1s, r2s), "whole.bam"), scan(alone, "alone.bam")
    reasons = [f"n_hits_rejected_{r}" for r in ("outward", "length", "off_index", "chimeric")]
    assert _counters(whole, reasons) == _counters(each, reasons)
    assert all(_counters(each, reasons).values()) and each.n_fragments > 1
    assert whole.n_multimapper_alignments == each.n_fragments


def _scan_rejected_combinations(base, n):
    """In a process of its own, whose peak memory is its own: scan one read pair of ``n`` locations a mate, off the
    index and so rejected in all ``n * n`` combinations, after one of a single location."""
    import resource

    index = _index(base)
    peak = []
    for m in (1, n):
        records = [
            r
            for i in range(m)
            for r in _pair("q", 100 + i, "50M", 200 + i, "50M", nh=m, secondary=i > 0, ref=1)
        ]
        stats = scan_and_buffer(
            _bam(base, records, f"{m}.bam"), index, BamScanConfig(total_threads=1)
        )[0]
        assert stats.n_hits_rejected_off_index == m * m
        assert stats.n_withheld_off_index == stats.n_read_pairs == 1
        peak.append(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    unit = 1 if sys.platform == "darwin" else 1024  # what `ru_maxrss` counts in
    assert (peak[1] - peak[0]) * unit < n * n, "a rejected combination takes memory"


def test_a_rejected_combination_takes_no_memory(tmp_path):
    """4,000 locations a mate and 16 million rejected combinations: the scan's peak grows by less than a byte for
    each."""
    child = multiprocessing.get_context("spawn").Process(
        target=_scan_rejected_combinations, args=(tmp_path, 4000)
    )
    child.start()
    child.join()
    assert child.exitcode == 0


@pytest.mark.parametrize(
    "field",
    [
        "n_excluded",
        "n_withheld_chimeric",
        "n_withheld_unobservable",
        "n_placed_unique",
        "n_records_unused",
        "n_withheld_unpaired_length",
        "n_withheld_unpaired_oversized",
    ],
)
def test_counts_that_do_not_reconcile_stop_the_run(index, tmp_path, field):
    """The outcomes sum to the read pairs, the statuses to the records, the unpaired reasons to the unpaired, the placed
    to the fragments, by construction: one counter off, and the scan's check stops the run."""
    from rigel.pipeline import check_scan_accounting

    stats, _strand, _buffer, _payload = scan_and_buffer(
        _bam(tmp_path, _counters_bam_records()), index, BamScanConfig(total_threads=1)
    )
    check_scan_accounting(stats)
    setattr(stats, field, getattr(stats, field) + 1)
    with pytest.raises(RuntimeError, match="do not reconcile"):
        check_scan_accounting(stats)


def test_the_scan_checks_its_counts(index, tmp_path, monkeypatch):
    """The scan runs the reconciliation check on its own counts before anything reads them."""
    import rigel.pipeline as pipeline

    checked = []
    monkeypatch.setattr(pipeline, "check_scan_accounting", checked.append)
    stats, _strand, _buffer, _payload = scan_and_buffer(
        _bam(tmp_path, _counters_bam_records()), index, BamScanConfig(total_threads=1)
    )
    assert checked == [stats]


# ── the annotated BAM stamps what the scan decided ─────────────────────────────────────────────────────────────────


def _annotated(tmp_path, index, records, write=None, scoring=None, **scan):
    """Each record's ZF, ZC, ZH and ZS in a run's annotated BAM, keyed by (name, flag, reference, position). ``write``
    writes the input BAM, `_bam` unless given."""
    from rigel.config import EMConfig, FragmentScoringConfig, PipelineConfig
    from rigel.pipeline import run_pipeline

    out = tmp_path / "annotated.bam"
    config = PipelineConfig(
        scan=BamScanConfig(total_threads=1, **scan),
        em=EMConfig(seed=1, assignment_mode="fractional"),
        scoring=scoring or FragmentScoringConfig(),
        annotated_bam_path=out,
    )
    run_pipeline((write or _bam)(tmp_path, records), index, config=config)
    with pysam.AlignmentFile(str(out), "rb") as f:
        return {
            (r.query_name, r.flag, r.reference_name, r.reference_start): {
                t: r.get_tag(t) for t in ("ZF", "ZC", "ZH", "ZS") if r.has_tag(t)
            }
            for r in f.fetch(until_eof=True)
        }


@pytest.mark.parametrize("last_first", [False, True], ids=["primary_first", "primary_last"])
def test_the_annotated_bam_leaves_a_copy_as_it_came(index, tmp_path, last_first):
    """The second pass leaves out the read pairs that the scan does: a copy's records are written with no tag, and the
    read pairs after it keep their own."""
    copy = _at_two_places("a_copy", DUPLICATE, "primaries")
    records = (copy[::-1] if last_first else copy) + _pair("b_unique", 1050, "50M", 1100, "50M")
    tags = _annotated(tmp_path, index, records, write=_bam_as_given)
    assert len(tags) == 6
    for (name, *_), found in tags.items():
        assert set(found) == (set() if name == "a_copy" else {"ZF", "ZC", "ZH", "ZS"})


@pytest.mark.parametrize("include_multimap", [False, True])
def test_an_oversized_hit_does_not_displace_a_usable_hit(index, tmp_path, include_multimap):
    # Only the secondary alignment of 'mixed' fits. The same primary pair alone is withheld.
    records = []
    for name, nh in (("mixed", 2), ("alone", 1)):
        records.extend(
            [
                _record(name, R1_FWD, 7000, "50M", 7200, nh=nh, nm=65535),
                _record(name, R2_REV, 7200, "50M", 7000, nh=nh, nm=1),
            ]
        )
    records.extend(_pair("mixed", 1010, "50M", 1100, "50M", secondary=True, nh=2))
    stats, _, buffer, _ = scan_and_buffer(
        _bam(tmp_path, records),
        index,
        BamScanConfig(total_threads=1, include_multimap=include_multimap),
    )
    assert stats.n_placed_unique == stats.n_fragments == 1
    assert stats.n_read_pairs == 2 and stats.n_excluded_by_option == 0
    assert stats.n_records_used == stats.n_records_unused == stats.n_records_unplaced == 2
    assert stats.n_hits_rejected_oversized == 2
    assert stats.n_withheld_unpaired == stats.n_withheld_unpaired_oversized == 1
    assert stats.n_unique_unspliced_mismatches == 0 and stats.n_unique_unspliced_bases == 100
    assert [int(n) for chunk in buffer.iter_chunks_consuming() for n in chunk.num_hits] == [1]
    tags = _annotated(tmp_path, index, records, include_multimap=include_multimap)
    assert len(tags) == 6
    for (name, flag, _, _), row in tags.items():
        if name == "alone":
            assert row["ZC"] == "unpaired"
        elif flag & SECONDARY:
            assert row["ZC"] not in {"unpaired", "unused_alignment"}
        else:
            assert row["ZC"] == "unused_alignment" and row["ZH"] == 0


def _key(name, pos, ref="chr1", pick=lambda r: True):
    """The annotated BAM's key of the counters BAM's record at ``pos`` in read pair ``name``."""
    (r,) = [
        r
        for r in _counters_bam_records()
        if r.query_name == name
        and r.reference_start == pos
        and f"chr{r.reference_id + 1}" == ref
        and pick(r)
    ]
    return (name, r.flag, ref, pos)


def test_an_unused_alignment_is_stamped_unused(index, tmp_path):
    """A placed read pair's records outside its usable alignments (a rejected hit's, one that pairs with nothing, a
    supplementary record) carry the fragment's outcome, ZC ``unused_alignment``, ZH 0 and ZS ``unknown``; its used
    records carry its class and their own alignment's splice type."""
    tags = _annotated(tmp_path, index, _counters_bam_records())
    unused = {
        "c_rejected": _key("c_rejected", 9500),
        "d_nohit": _key("d_nohit", 100, ref="chr2"),
        "e_supp": _key("e_supp", 15000),
    }
    used = {
        "c_rejected": _key("c_rejected", 7000),
        "d_nohit": _key("d_nohit", 4000),
        "e_supp": _key("e_supp", 3000),
    }
    for name, key in unused.items():
        assert tags[key] == {
            "ZF": tags[used[name]]["ZF"],
            "ZC": "unused_alignment",
            "ZH": 0,
            "ZS": "unknown",
        }
    placed = {"a_unique", "b_multi", "c_rejected", "d_nohit", "e_supp", "q_repeat"}
    for key, t in tags.items():
        if key[0] in placed and key not in unused.values():
            assert t["ZC"] != "unused_alignment" and t["ZS"] == "unspliced", key


def _placed_at(tags):
    """The records with ZH 1 by read pair: ``{name: sorted (read 1, reference, position)}``."""
    placed = {name: [] for name, *_ in tags}
    for (name, flag, ref, pos), t in tags.items():
        if t.get("ZH"):
            placed[name].append((bool(flag & 0x40), ref, pos))
    return {name: sorted(at, reverse=True) for name, at in placed.items()}


def test_the_records_with_zh_1_hold_each_read_pair_once(index, tmp_path):
    """A placed read pair has one read-1 and one read-2 record with ZH 1, whatever its records: two placements; an
    alignment written beside each of two partners, both or only one of them usable (``repeat``); records in no usable
    alignment. A withheld one has none."""
    records = _counters_bam_records()
    records += _pair("repeat", 6500, "50M", 6700, "50M", nh=2)
    records += _pair("repeat", 6500, "50M", 9900, "50M", nh=2, secondary=True)
    tags = _annotated(tmp_path, index, records)
    placed = {"a_unique", "b_multi", "c_rejected", "d_nohit", "e_supp", "q_repeat", "repeat"}
    mates = {name: [read1 for read1, *_ in at] for name, at in _placed_at(tags).items()}
    assert {name for name, at in mates.items() if at == [True, False]} == placed
    assert all(not at for name, at in mates.items() if name not in placed)


def test_a_read_pair_that_nothing_can_have_made_has_no_placement(tmp_path):
    """Where no base may lie past an exon, a read pair that runs 10 and 30 bases into an intron has no candidate left. The
    scorer drops it, so the annotated BAM gives it to nothing and marks neither of its records as its placement."""
    from rigel.config import FragmentScoringConfig

    index = _index(tmp_path, [*TOY, ("gS", "tS", [(15000, 15300)])])
    records = [r for i in range(50) for r in _pair(f"a{i:02d}", 1010 + i, "50M", 1090 + i, "50M")]
    records += _pair("dropped", 15250, "70M", 15260, "80M")
    tags = _annotated(tmp_path, index, records, scoring=FragmentScoringConfig(overhang_alpha=0.0))
    dropped = [(t["ZF"], t["ZH"]) for (name, *_), t in tags.items() if name == "dropped"]
    assert dropped == [(0, 0), (0, 0)]
    assert len(_placed_at(tags)["a00"]) == 2


def test_a_read_pair_outside_every_gene_is_marked_at_its_first_alignment_in_the_file(
    index, tmp_path
):
    """Two alignments that nothing scores. The first is written twice, its primary records last."""
    first, second = (6500, "50M", 6700, "50M"), (8000, "50M", 8200, "50M")
    records = [
        *_pair("outside", *first, nh=2, secondary=True),
        *_pair("outside", *second, nh=2, secondary=True),
        *_pair("outside", *first, nh=2),
    ]
    tags = _annotated(tmp_path, index, records, write=_bam_as_given)
    assert _placed_at(tags) == {"outside": [(True, "chr1", 6500), (False, "chr1", 6700)]}


#: Two alignments of one read pair that tK holds, across its intron and in its last exon.
HELD_TWICE = [(1150, "50M900N50M", 2150, "50M"), (2200, "100M", 2300, "50M")]


@pytest.mark.parametrize("better", [0, 1])
@pytest.mark.parametrize("better_first", [True, False])
def test_the_placement_marked_is_the_one_its_transcript_scores_best(
    index, tmp_path, better, better_first
):
    """tK holds both alignments of a read pair, one of them with a mismatch, in a library that has none otherwise, so
    that alignment has no likelihood: the other one is the placement, wherever the aligner wrote it. Marking every
    alignment the transcript holds counts the read pair twice."""
    records = [
        r
        for k in range(100)
        for r in _pair(f"spliced{k:03d}", 1160, "40M900N60M", 2150 + k, "50M", xs="+")
        + _pair(f"exonic{k:03d}", 2110 + k, "50M", 2160 + k, "50M")
    ]
    for at in (better, 1 - better) if better_first else (1 - better, better):
        f_pos, f_cigar, r_pos, r_cigar = HELD_TWICE[at]
        secondary = SECONDARY if (at == better) != better_first else 0
        nm = int(at != better)
        records += [
            _record("twice", R1_FWD | secondary, f_pos, f_cigar, r_pos, nh=2, nm=nm),
            _record("twice", R2_REV | secondary, r_pos, r_cigar, f_pos, nh=2),
        ]
    tags = _annotated(tmp_path, index, records)
    f_pos, _, r_pos, _ = HELD_TWICE[better]
    assert _placed_at(tags)["twice"] == [(True, "chr1", f_pos), (False, "chr1", r_pos)]


def test_a_read_pair_given_to_gdna_is_marked_at_its_likeliest_alignment(index, tmp_path):
    """gDNA tiles the reference, one read pair in four with a mismatch. A read pair with two alignments in tK's
    intron, the first with two mismatches, is the EM's gDNA, and marked at the second."""
    records = [
        r
        for k, pos in enumerate(range(100, GENOME - 200, 20))
        for r in _pair(f"gdna{k:04d}", pos, "50M", pos + 100, "50M")
    ]
    for r in records[::8]:
        r.set_tag("NM", 1)
    records += _pair("intron", 1300, "50M", 1400, "50M", nh=2)
    records[-2].set_tag("NM", 2)
    records += _pair("intron", 1700, "50M", 1800, "50M", nh=2, secondary=True)
    tags = _annotated(tmp_path, index, records)
    assert {t["ZF"] for (name, *_), t in tags.items() if name == "intron"} == {0x05}
    assert _placed_at(tags)["intron"] == [(True, "chr1", 1700), (False, "chr1", 1800)]


def test_a_read_pair_the_multimap_option_drops_has_no_winning_alignment(index, tmp_path):
    """The option drops b and q, each with two usable hits; c and d, one usable hit each, are placed."""
    tags = _annotated(tmp_path, index, _counters_bam_records(), include_multimap=False)
    dropped = [t for key, t in tags.items() if key[0] in {"b_multi", "q_repeat"}]
    assert len(dropped) == 8
    assert all((t["ZF"], t["ZH"]) == (0x80, 0) for t in dropped)
    placed = [t for key, t in tags.items() if key[0] in {"c_rejected", "d_nohit"}]
    assert len(placed) == 6 and all(t["ZF"] == 0x25 for t in placed)


def test_each_alignment_is_stamped_with_its_own_splice_type(index, tmp_path):
    """A multimapping read pair's placements can splice differently: one across T1's junction and one unspliced, or
    one across tK's intron implicitly and one unspliced. Each record carries its own placement's splice type."""
    records = [
        *_pair("s_annot", 10070, "40M100N10M", 10300, "50M", nh=2, xs="+"),
        *_pair("s_annot", 13000, "50M", 13200, "50M", nh=2, secondary=True),
        *_pair("s_implicit", 1150, "50M", 2150, "50M", nh=2),
        *_pair("s_implicit", 14000, "50M", 14200, "50M", nh=2, secondary=True),
    ]
    tags = _annotated(tmp_path, index, records)

    def splice(name, positions):
        return {t["ZS"] for (n, _f, _ref, pos), t in tags.items() if n == name and pos in positions}

    assert splice("s_annot", {10070, 10300}) == {"spliced_annot"}
    assert splice("s_annot", {13000, 13200}) == {"unspliced"}
    assert splice("s_implicit", {1150, 2150}) == {"spliced_implicit"}
    assert splice("s_implicit", {14000, 14200}) == {"unspliced"}


# ── the annotation pass sees what the scan saw, read pair by read pair ───────────────────────────────────────────


def _two_placed_pairs(first, second):
    """Two read pairs, each placed uniquely with both records used, named ``first`` then ``second``, in this order."""
    return [*_pair(first, 5000, "50M", 5200, "50M"), *_pair(second, 7000, "50M", 7200, "50M")]


def _run_with_annotation(tmp_path, index, bam, before=None):
    from rigel.config import EMConfig, PipelineConfig
    from rigel.pipeline import run_pipeline

    out = tmp_path / "annotated.bam"
    config = PipelineConfig(
        scan=BamScanConfig(total_threads=1),
        em=EMConfig(seed=1, assignment_mode="fractional"),
        annotated_bam_path=out,
    )
    run_pipeline(bam, index, config=config, before_annotated_bam=before)
    return out


def test_the_annotation_pass_sees_what_the_scan_saw(index, tmp_path):
    """The counters BAM, and a BAM a filtered record of another name splits a name in: both passes close each read
    pair at the same record, judge it alike, and the pass's digest equals the scan's."""
    assert _run_with_annotation(tmp_path, index, _bam(tmp_path, _counters_bam_records())).exists()
    a1, a2 = _pair("a", 5000, "50M", 5200, "50M")
    split = [
        a1,
        _unmapped("b", True, 5500, MATE_UNMAPPED),
        _unmapped("b", False, 5500, MATE_UNMAPPED),
        a2,
    ]
    assert _run_with_annotation(
        tmp_path, index, _bam_as_given(tmp_path, split, "split.bam")
    ).exists()


def test_an_annotation_pass_that_judges_otherwise_stops_the_run(index, tmp_path, monkeypatch):
    """The pass re-judges every read pair; one given another fragment-length limit than the scan's judges otherwise,
    and the run stops, the annotated BAM deleted, rather than stamp what the scan did not decide."""
    import dataclasses

    import rigel.annotate

    real = rigel.annotate.write_annotated_bam

    def given_another_limit(*args, scan, **kwargs):
        return real(*args, scan=dataclasses.replace(scan, max_frag_length=100), **kwargs)

    monkeypatch.setattr(rigel.annotate, "write_annotated_bam", given_another_limit)
    with pytest.raises(RuntimeError, match="annotation pass"):
        _run_with_annotation(tmp_path, index, _bam(tmp_path, _counters_bam_records()))
    assert not (tmp_path / "annotated.bam").exists()


def test_an_annotation_pass_given_other_read_pairs_stops_the_run(index, tmp_path):
    """Two read pairs alike in every count, their names swapped in the BAM the pass reads: the same outcomes, records
    and statuses, but other read pairs, which only their names distinguish, so the run stops."""
    import shutil

    bam = _bam_as_given(tmp_path, _two_placed_pairs("x1", "x2"), "pairs.bam")
    swapped = _bam_as_given(tmp_path, _two_placed_pairs("x2", "x1"), "swapped.bam")
    with pytest.raises(RuntimeError, match="annotation pass"):
        _run_with_annotation(
            tmp_path, index, bam, before=lambda _result: shutil.copyfile(swapped, bam)
        )


@pytest.mark.parametrize("both", [False, True], ids=["one-mate", "both-mates"])
def test_a_record_with_no_aligned_base_is_no_location(index, tmp_path, both):
    """A mapped record whose CIGAR aligns no base (``50S``) has nothing to place, so it is no mate location, like a
    supplementary record: a read pair whose mate has only such a record is withheld for a missing mate, its records
    unplaced, rather than the other mate alone making a fragment."""
    r1 = _record("no_base", R1_FWD, 5000, "50S", 5200)
    r2 = _record("no_base", R2_REV, 5200, "50S" if both else "50M", 5000)
    stats, _strand, _buffer, _payload = scan_and_buffer(
        _bam(tmp_path, [r1, r2]), index, BamScanConfig(total_threads=1)
    )
    assert (stats.n_fragments, stats.n_withheld_unpaired_missing_mate) == (0, 1)
    assert (stats.n_records_unplaced, stats.n_records_used) == (2, 0)


def test_a_record_with_no_aligned_base_beside_a_used_alignment_is_unused(index, tmp_path):
    """R1 aligned at 5000 and again with no aligned base, R2 at 5200: the pair is placed on its one usable hit, and the
    record with no aligned base, written beside R1's alignment, is unused."""
    records = [
        *_pair("beside", 5000, "50M", 5200, "50M"),
        _record("beside", R1_FWD | SECONDARY, 5000, "50S", 5200),
    ]
    stats, _strand, _buffer, _payload = scan_and_buffer(
        _bam(tmp_path, records), index, BamScanConfig(total_threads=1)
    )
    assert (stats.n_fragments, stats.n_placed_unique) == (1, 1)
    assert (stats.n_records_used, stats.n_records_unused) == (2, 1)
