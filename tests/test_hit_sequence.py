"""A hit's sequence: what distinguishes a fragment's alignments beyond where they sit.

Each read base of a hit is aligned or soft-clipped. At the library's mismatch rate ε an aligned base reads its
reference base with probability 1 − ε and each of the three others with ε/3; a clipped base is placed nowhere and reads
at the composition of the four bases, ¼. Against an aligned base that matches, a mismatch therefore costs
log[ε / (3(1 − ε))] and a clipped base log[1 / (4(1 − ε))] (``rigel.scoring.sequence_log_penalties``).

* ε is the library's own: NM over the read bases (M, =, X and I) of its unique unspliced hits. A junction's alignment
  is the aligner's choice of where to cut, and a multimapper's hits are what the prices decide between.
* A hit carries its records' NM and soft clips, both mates'.
* The prices are read only on a multimapper's hits, which they distinguish: one hit's sequence is common to all its
  candidates and cancels.
* A candidate's own sequence is its junction mismatches: the bases its junction overhang reads that the exon across the
  junction does not share (`test_junction_microhomology.py`). Each is a mismatch of the read against that candidate
  alone, so it is priced on every unit, unique or not, at the same rate.
"""

from __future__ import annotations

import itertools
import math

import numpy as np
import pytest
from _em_harness import dense
from test_multimapper_places import (
    CLIP_LP,
    GENIC,
    GENIC_SPLICED,
    INTERGENIC,
    MISMATCH_LP,
    Hit,
    _build_index,
    _route,
    _route_all,
    _scan_chunks,
    _template,
    _term,
    _write_bam,
)

from rigel.buffer import FRAG_AMBIG_SAME_STRAND, FRAG_MULTIMAPPER, FRAG_UNAMBIG
from rigel.config import FragmentScoringConfig
from rigel.scoring import sequence_log_penalties
from rigel.splice import SpliceType

BASES = "ACGT"


@pytest.fixture(scope="module")
def index(tmp_path_factory):
    """One gene, tA's exons at [1000, 1300) and [2000, 2300) on chr1."""
    return _build_index(tmp_path_factory.mktemp("sequence"), ["chr1"])


# ── the prices ──────────────────────────────────────────────────────────────────────────────────────────────────────


def _emissions(eps):
    """P(read base | reference base), by enumeration: an aligned base, and a clipped one."""
    aligned = {(r, b): (1.0 - eps) if b == r else eps / 3.0 for r in BASES for b in BASES}
    clipped = {(r, b): 0.25 for r in BASES for b in BASES}
    return aligned, clipped


@pytest.mark.parametrize("eps", [1e-4, 0.002, 0.01, 0.1, 0.5, 0.7])
def test_the_prices_are_the_emission_ratios(eps):
    aligned, clipped = _emissions(eps)
    for r in BASES:  # each a distribution over the read base
        assert sum(aligned[r, b] for b in BASES) == pytest.approx(1.0)
        assert sum(clipped[r, b] for b in BASES) == pytest.approx(1.0)
    mismatch, clip = sequence_log_penalties(eps)
    for r, b in itertools.product(BASES, BASES):
        if b != r:
            assert mismatch == pytest.approx(math.log(aligned[r, b] / aligned[r, r]), rel=1e-12)
        assert clip == pytest.approx(math.log(clipped[r, b] / aligned[r, r]), rel=1e-12)


def test_no_mismatch_makes_one_impossible_and_no_unique_unspliced_hit_prices_nothing():
    assert sequence_log_penalties(0.0) == (-math.inf, -math.log(4.0))
    assert sequence_log_penalties(None) == (0.0, 0.0)


@pytest.mark.parametrize("eps", [-1e-9, math.nan])
def test_a_rate_no_count_gives_is_refused(eps):
    with pytest.raises(ValueError, match="no count gives"):
        sequence_log_penalties(eps)


@pytest.mark.parametrize("eps", [0.75, 0.9, 1.5])
def test_at_or_past_three_quarters_the_sequence_prices_nothing(eps):
    """At ε = 3/4 a mismatch is as likely as a match and a clipped base as an aligned one: both prices are 0, the limit
    they reach from below. Past it NM carries no information, so the sequence is priced at nothing rather than refused."""
    assert sequence_log_penalties(eps) == (0.0, 0.0)


def test_the_prices_reach_nothing_continuously_at_three_quarters():
    mismatch, clip = sequence_log_penalties(0.75 - 1e-12)
    assert abs(mismatch) < 1e-9 and abs(clip) < 1e-9


def test_the_smallest_rate_above_none_prices_a_mismatch_finitely():
    """A rate as small as a float holds still makes a mismatch possible, if very costly, rather than underflowing to
    an impossible one."""
    mismatch, _clip = sequence_log_penalties(5e-324)
    assert math.isfinite(mismatch) and mismatch < -740.0


# ── the scan: a hit's clips, and the library's rate ────────────────────────────────────────────────────────────────


def _clips(chunks):
    return [int(c) for chunk in chunks for c in chunk.clip]


def test_a_hit_carries_the_soft_clips_of_all_its_records(index, tmp_path):
    """Both ends of both mates: a unique hit, and a multimapper's two hits, each its own."""
    records = _template("a_unique", (1050, "10S90M", 1150, "92M8S"))
    records += _template(
        "b_multimapper", (1050, "3S95M2S", 1150, "100M"), (8050, "100M", 8150, "4S96M")
    )
    _stats, chunks = _scan_chunks(tmp_path, index, records)
    assert _clips(chunks) == [10 + 8, 3 + 2, 4]


def test_the_mismatch_rate_reads_the_unique_unspliced_hits_alone(index, tmp_path):
    """NM over the read bases a hit aligns — M and I, never a deletion's or a clip's — summed over the unique
    unspliced hits: a spliced hit and a multimapper's hits stay out, an intergenic unique hit comes in."""
    records = _template("a_unique", (1050, "5S45M2I48M", 1150, "50M3D50M"), nm=(2,))
    records += _template("b_intergenic", INTERGENIC, nm=(1,))
    records += _template("c_spliced", GENIC_SPLICED, nm=(3,))
    records += _template("d_multimapper", GENIC, INTERGENIC, nm=(4, 4))
    stats, _chunks = _scan_chunks(tmp_path, index, records)
    assert (
        stats.n_unique_unspliced_mismatches == 2 * 2 + 2 * 1
    )  # each record of a place carries the place's NM
    assert stats.n_unique_unspliced_bases == (45 + 2 + 48) + (50 + 50) + 2 * 100
    assert (
        stats.mismatch_rate == stats.n_unique_unspliced_mismatches / stats.n_unique_unspliced_bases
    )


def test_a_library_with_no_unique_unspliced_hit_has_no_rate(index, tmp_path):
    stats, _chunks = _scan_chunks(tmp_path, index, _template("s", GENIC_SPLICED, nm=(1,)))
    assert stats.n_unique_unspliced_bases == 0 and stats.mismatch_rate is None


def test_a_record_without_nm_leaves_its_bases_out_of_the_rate(index, tmp_path):
    """A record with no NM has an unknown number of mismatches, not none: its bases stay out of the rate, and its
    mate's, which carries NM, come in. A library none of whose records carries NM has no rate at all."""
    from _bam_builder import R1_FWD, R2_REV, record

    def pair(qname, nm1, nm2):
        f_pos, f_cigar, r_pos, r_cigar = GENIC
        return [
            record(qname, R1_FWD, f_pos, f_cigar, r_pos, nm=nm1),
            record(qname, R2_REV, r_pos, r_cigar, f_pos, nm=nm2),
        ]

    stats, _chunks = _scan_chunks(tmp_path, index, pair("a", None, None) + pair("b", None, None))
    assert stats.n_unique_unspliced_bases == 0 and stats.mismatch_rate is None
    stats, _chunks = _scan_chunks(tmp_path, index, pair("a", 2, 1) + pair("b", 3, None))
    assert stats.n_unique_unspliced_mismatches == 2 + 1 + 3
    assert stats.n_unique_unspliced_bases == 100 + 100 + 100
    assert stats.n_nm_tag_missing == 1


def test_an_alignment_one_of_whose_records_carries_nm_is_read_with_it(index, tmp_path):
    """An aligner writes a mate's record once per pair alignment that holds it. When the primary record of an alignment
    carries no NM and a repeat of it does, the alignment's NM is the one carried, so its mismatches and its bases both
    count toward the rate."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    f_pos, f_cigar, r_pos, r_cigar = GENIC
    records = [
        record("a", R1_FWD, f_pos, f_cigar, r_pos, nm=None),
        record("a", R1_FWD | SECONDARY, f_pos, f_cigar, r_pos, nm=2),
        record("a", R2_REV, r_pos, r_cigar, f_pos, nm=0),
    ]
    stats, _chunks = _scan_chunks(tmp_path, index, records)
    assert stats.n_unique_unspliced_mismatches == 2
    assert stats.n_unique_unspliced_bases == 100 + 100


# ── the scorer: a multimapper's hits ────────────────────────────────────────────────────────────────────────────────


def _rna(em):
    return dict(zip(em.t_indices.tolist(), dense(em.log_liks).tolist()))


@pytest.mark.parametrize("swap", [False, True])
def test_a_multimappers_hits_differ_by_their_sequence(swap):
    """Two hits alike but for their sequence, each its own place: every candidate at a hit carries its sequence price,
    RNA's and gDNA's alike, so the transcripts differ by it and gDNA sums the two prices' terms. One mismatch and one
    clipped base, 8.7 nats, stay within the pruning bound."""
    plain, dirty = Hit((0,), nm=0, clip=0), Hit((1,), nm=1, clip=1)
    em = _route([[dirty, plain] if swap else [plain, dirty]])
    price = MISMATCH_LP + CLIP_LP
    assert _rna(em)[1] - _rna(em)[0] == pytest.approx(price, abs=1e-5)
    assert float(em.gdna_log_liks[0]) == pytest.approx(
        np.logaddexp(_term(250), _term(250) + price), abs=1e-5
    )


def test_the_hit_that_explains_every_base_is_the_more_likely_place():
    """The splice artifact's case: a spliced hit that aligns every base beside a contiguous one that clips the bases
    it cannot place. The contiguous reading's candidates pay ¼ per clipped base, and only they do."""
    em = _route([[Hit((0,), start=1000, clip=0), Hit((1,), start=1000, clip=3)]])
    assert _rna(em)[0] - _rna(em)[1] == pytest.approx(-3 * CLIP_LP, abs=1e-5)


# ── the scorer: a candidate's junction mismatches ───────────────────────────────────────────────────────────────────


def _priced(groups, classes, eps, **kw):
    """The scored units, the router's stats and its stamps, at mismatch rate ``eps`` (``None``: no rate)."""
    return _route_all(groups, classes, mismatch_log_penalty=sequence_log_penalties(eps)[0], **kw)


@pytest.mark.parametrize("eps", [1e-4, 0.002, 0.1])
@pytest.mark.parametrize("d", [1, 3])
@pytest.mark.parametrize("unit", ["unique", "multimapper"])
def test_a_junction_mismatch_costs_its_candidate_one_mismatch(eps, d, unit):
    """d junction mismatches move the candidate's term by exactly d mismatches at the library's rate, on a unique
    fragment as on a multimapper's hit: they are the candidate's own sequence, not the hit's."""
    if unit == "unique":

        def term(jm):
            em, _, _ = _priced([[Hit((0,), junction_mismatches=(jm,))]], [FRAG_UNAMBIG], eps)
            return _rna(em)[0]
    else:

        def term(jm):
            hits = [Hit((0,), start=1000, junction_mismatches=(jm,)), Hit((1,), start=9000)]
            em, _, _ = _priced([hits], [FRAG_MULTIMAPPER], eps)
            return _rna(em)[0]

    mismatch, _clip = sequence_log_penalties(eps)
    assert term(d) - term(0) == pytest.approx(d * mismatch, abs=1e-4)


def test_one_candidates_junction_mismatch_moves_no_other_candidate():
    """Two candidates of one hit: only the one whose junction the read runs past pays; the other's term is unmoved."""
    em0, _, _ = _priced([[Hit((0, 1))]], [FRAG_AMBIG_SAME_STRAND], 0.002)
    em1, _, _ = _priced(
        [[Hit((0, 1), junction_mismatches=(1, 0))]], [FRAG_AMBIG_SAME_STRAND], 0.002
    )
    assert _rna(em1)[1] == _rna(em0)[1]
    assert _rna(em1)[0] - _rna(em0)[0] == pytest.approx(MISMATCH_LP, abs=1e-4)


@pytest.mark.parametrize("eps", [None, 0.8], ids=["no_rate", "past_three_quarters"])
def test_with_no_rate_to_price_it_a_junction_mismatch_costs_its_overhang(eps):
    """A library with no rate to price a mismatch at (no unique unspliced base read with NM, or an NM per base at or
    past 3/4) cannot price its candidates' own sequence either: each junction mismatch costs what its base cost before
    it was the exon across's, the overhang price."""
    em0, _, _ = _priced([[Hit((0,))]], [FRAG_UNAMBIG], eps)
    em1, _, _ = _priced([[Hit((0,), junction_mismatches=(2,))]], [FRAG_UNAMBIG], eps)
    overhang = FragmentScoringConfig().overhang_log_penalty
    assert _rna(em1)[0] - _rna(em0)[0] == pytest.approx(2 * overhang, abs=1e-4)


def test_with_no_rate_the_overhang_gate_drops_a_candidate_with_a_junction_mismatch():
    """Under the overhang gate (``overhang_alpha`` 0) and with no rate, a junction mismatch is overhang, so the
    candidate with one is no candidate, and its partner with none stays."""
    em, stats, _ = _priced(
        [[Hit((0, 1), junction_mismatches=(1, 0))]],
        [FRAG_AMBIG_SAME_STRAND],
        None,
        overhang_log_penalty=-math.inf,
    )
    assert list(_rna(em)) == [1] and stats.n_gated_out == 0


def test_in_a_library_with_no_mismatch_a_multimappers_candidate_with_a_junction_mismatch_drops():
    """At ε = 0, on a multimapper's hit as on a unique fragment: the candidate with a junction mismatch is dropped, and
    the other hit's candidate holds the fragment."""
    hits = [Hit((0,), start=1000, junction_mismatches=(1,)), Hit((1,), start=9000)]
    em, stats, _ = _priced([hits], [FRAG_MULTIMAPPER], 0.0)
    assert list(_rna(em)) == [1] and stats.n_gated_out == 0


def test_in_a_library_with_no_mismatch_a_junction_mismatch_drops_the_candidate():
    """At ε = 0 a mismatch is impossible: the candidate with one is no candidate, as a candidate with overhang is under
    the overhang gate, and its partner with none stays, its term finite (0 mismatches at −inf is no NaN)."""
    em, stats, _ = _priced(
        [[Hit((0, 1), junction_mismatches=(1, 0))]], [FRAG_AMBIG_SAME_STRAND], 0.0
    )
    assert list(_rna(em)) == [1] and math.isfinite(_rna(em)[1])
    assert stats.n_gated_out == 0


@pytest.mark.parametrize("splice_type", [SpliceType.UNSPLICED, SpliceType.SPLICED_ANNOT])
def test_a_fragment_whose_every_candidate_is_impossible_is_gated(splice_type):
    """At ε = 0, one candidate and a junction mismatch on it: no pool holds the fragment, on the EM's path (unspliced)
    and on the deterministic one (one spliced annotated candidate), exactly as the overhang gate drops one."""
    em, stats, _ = _priced(
        [[Hit((0,), splice_type=splice_type, junction_mismatches=(1,))]], [FRAG_UNAMBIG], 0.0
    )
    assert em.n_units == 0 and stats.n_gated_out == 1
    assert stats.deterministic_unambig_units == 0


def test_a_deterministic_fragment_with_a_priced_junction_mismatch_is_still_counted():
    """One spliced annotated candidate: its price is common to the fragment's one reading, so at ε > 0 it is counted
    to its transcript as any deterministic fragment is."""
    hit = Hit((0,), splice_type=SpliceType.SPLICED_ANNOT, junction_mismatches=(2,))
    em, stats, _ = _priced([[hit]], [FRAG_UNAMBIG], 0.002)
    assert stats.deterministic_unambig_units == 1 and stats.n_gated_out == 0


# ── the pipeline: the scan's rate prices the scorer ─────────────────────────────────────────────────────────────────


def test_the_pipeline_prices_a_hit_at_the_librarys_own_rate(index, tmp_path, monkeypatch):
    import rigel.pipeline as PL
    from rigel.config import BamScanConfig, PipelineConfig

    records = [
        r
        for i in range(40)
        for r in _template(f"u{i:03d}", (1010 + 3 * i, "100M", 1110 + 3 * i, "100M"), nm=(i % 3,))
    ]
    records += _template("zz_multimapper", GENIC, INTERGENIC, nm=(1, 0))
    seen = {}
    shipped = PL.build_scorer

    def spy(*args, **kw):
        seen.update(kw)
        return shipped(*args, **kw)

    monkeypatch.setattr(PL, "build_scorer", spy)
    result = PL.run_pipeline(
        _write_bam(tmp_path, index, records),
        index,
        PipelineConfig(scan=BamScanConfig(total_threads=1)),
    )
    eps = sum(2 * (i % 3) for i in range(40)) / (40 * 200)
    assert result.stats.mismatch_rate == pytest.approx(eps, rel=1e-12)
    mismatch, clip = sequence_log_penalties(eps)
    assert seen["mismatch_log_penalty"] == pytest.approx(mismatch, rel=1e-12)
    assert seen["clip_log_penalty"] == pytest.approx(clip, rel=1e-12)


def test_a_library_whose_nm_outruns_its_bases_runs_with_its_sequence_unpriced(
    index, tmp_path, monkeypatch, caplog
):
    """NM counts deleted bases, which no read base aligns, so a library's NM per aligned base can reach 3/4 and pass it.
    The run then prices no sequence, warns of it and finishes; it used to end in a ValueError after the scan."""
    import logging

    import rigel.pipeline as PL
    from rigel.config import BamScanConfig, PipelineConfig

    records = [
        r
        for i in range(40)
        for r in _template(f"u{i:03d}", (1010 + 3 * i, "100M", 1110 + 3 * i, "100M"), nm=(80,))
    ]
    records += _template("zz_multimapper", GENIC, INTERGENIC, nm=(1, 0))
    seen = {}
    shipped = PL.build_scorer

    def spy(*args, **kw):
        seen.update(kw)
        return shipped(*args, **kw)

    monkeypatch.setattr(PL, "build_scorer", spy)
    with caplog.at_level(logging.WARNING):
        result = PL.run_pipeline(
            _write_bam(tmp_path, index, records),
            index,
            PipelineConfig(scan=BamScanConfig(total_threads=1)),
        )
    assert result.stats.mismatch_rate == pytest.approx(0.8, rel=1e-12)
    assert (seen["mismatch_log_penalty"], seen["clip_log_penalty"]) == (0.0, 0.0)
    assert any("prices no sequence" in r.getMessage() for r in caplog.records)


def test_a_library_without_nm_runs_with_its_sequence_unpriced(index, tmp_path, monkeypatch, caplog):
    """No record carries NM, as STAR writes by default: the library's mismatches are unknown, so it has no rate and no
    hit's sequence is priced; a run into an intron is priced as overhang. The run warns of it."""
    import logging

    import rigel.pipeline as PL
    from rigel.config import BamScanConfig, PipelineConfig

    records = [
        r
        for i in range(40)
        for r in _template(f"u{i:03d}", (1010 + 3 * i, "100M", 1110 + 3 * i, "100M"), nm=(None,))
    ]
    records += _template("zz_multimapper", GENIC, INTERGENIC, nm=(None, None))
    seen = {}
    shipped = PL.build_scorer

    def spy(*args, **kw):
        seen.update(kw)
        return shipped(*args, **kw)

    monkeypatch.setattr(PL, "build_scorer", spy)
    with caplog.at_level(logging.WARNING):
        result = PL.run_pipeline(
            _write_bam(tmp_path, index, records),
            index,
            PipelineConfig(scan=BamScanConfig(total_threads=1)),
        )
    assert result.stats.mismatch_rate is None
    assert (seen["mismatch_log_penalty"], seen["clip_log_penalty"]) == (0.0, 0.0)
    assert any("no rate" in r.getMessage() for r in caplog.records)
