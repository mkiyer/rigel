"""The drain: one tally path, conservation, and byte-identity with the specification.

The second pass replays each held fragment with one chosen hypothesis by re-entering ``Accumulator.deposit`` with a set
of size one, so the arbitration is degenerate and the fragment deposits or is rejected by the ordinary rules. That is
checked directly: a fragment drained with hypothesis ``h`` must give a byte-identical tally to the same fragment offered
``hypotheses=(h,)``. The rest of the module covers what the replay cannot inherit: conservation and the emptied bank,
the draw's reproducibility and confinement to its own record's run, the per-reference sj arithmetic on a two-contig
payload, the arbitration census (which must not move with the draw, or it would depend on the RNG), and the rule that
combines the score's factors. Specification: ``tests/native/_accumulator_reference.py``, ``Accumulator.drain``.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
from _bam_builder import R1_FWD, R2_REV, SECONDARY, record, write_bam
from _index_builder import build_index
from _second_pass_harness import combine_factors, strand_terms

from rigel.scan_payload import ADDITIVE_AXES
from rigel.types import Strand

from ._accumulator_reference import (
    Accumulator as ReferenceAccumulator,
)
from ._accumulator_reference import (
    GapHypothesis,
    Partition,
    Tally,
)


GENOME_REGION_BOUNDS = [0, 1000, 1600, 1700, 1900, 2000, 2200, 4000]
#: Two annotated introns inside the gap, so an unspliced fragment spanning it has three hypotheses.
SJ = ((0, 1600, 2000, int(Strand.POS)), (0, 1700, 1900, int(Strand.NEG)))
MAX_LENGTH = 1000


def _partition() -> Partition:
    return Partition.from_region_bounds([GENOME_REGION_BOUNDS], sj=SJ)


def _hypotheses() -> tuple[GapHypothesis, ...]:
    """The three competing explanations of the gap ``[1600, 2000)``: two introns and the genomic path."""
    return (
        GapHypothesis(introns=((1600, 2000),), sj_strand=int(Strand.POS)),
        GapHypothesis(introns=((1700, 1900),), sj_strand=int(Strand.NEG)),
        GapHypothesis(),
    )


def _offer_held(accumulator: ReferenceAccumulator, n: int = 1) -> None:
    """Offer ``n`` fragments that span the gap unspliced, so each is held with three hypotheses."""
    for _ in range(n):
        outcome = accumulator.deposit(
            0,
            1500,
            2100,
            align_strand=int(Strand.POS),
            sj_strand=int(Strand.NONE),
            hypotheses=_hypotheses(),
        )
        assert outcome.value == "deferred_undetermined_gap", (
            f"the fixture must HOLD this fragment or there is nothing to drain; got {outcome}"
        )


def _fresh() -> ReferenceAccumulator:
    return ReferenceAccumulator(_partition(), max_fragment_length=MAX_LENGTH)


def _tally_fields() -> list[str]:
    return [f.name for f in dataclasses.fields(Tally)]


def _compare(left: Tally, right: Tally) -> list[str]:
    """Field names on which two tallies differ, read off ``dataclasses.fields`` so a new channel is compared
    automatically."""
    differing = []
    for name in _tally_fields():
        a, b = getattr(left, name), getattr(right, name)
        if isinstance(a, np.ndarray):
            same = a.shape == b.shape and a.dtype == b.dtype and np.array_equal(a, b)
        elif name == "deferred":
            same = len(a) == len(b)
        else:
            same = a == b
        if not same:
            differing.append(name)
    return differing


# ── One tally path ─────────────────────────────────────────────────────────────────────────────────


@pytest.mark.parametrize("choice", [0, 1, 2])
def test_draining_a_choice_equals_depositing_it_directly(choice):
    """Draining a held fragment with hypothesis ``choice`` gives byte-identically the tally that offering only that
    hypothesis would have given.

    The two routes share only the deposit: one goes through arbitration over three hypotheses, a canonical sort and a
    replay; the other deposits once. ``qc`` must agree too: the drained route counted a ``deferred`` on the way in, and
    the drain takes it back out with the bank. The one field allowed to differ is ``gap_resolution``, named in the
    assertion.
    """
    drained = _fresh()
    _offer_held(drained)
    drained.drain([choice])

    direct = _fresh()
    outcome = direct.deposit(
        0,
        1500,
        2100,
        align_strand=int(Strand.POS),
        sj_strand=int(Strand.NONE),
        hypotheses=(_hypotheses()[choice],),
    )
    assert outcome.value == "deposited"

    differing = set(_compare(drained.tally, direct.tally))
    # `gap_resolution` differs by construction: the direct route arbitrated one hypothesis and the drained route three,
    # and the drain restores pass one's census.
    assert differing <= {"gap_resolution"}, (
        f"a drained deposit must be byte-identical to a direct one on every tally channel; differs on "
        f"{sorted(differing)}"
    )
    assert "region_start_count" not in differing and "deposited_lengths" not in differing


def test_the_drain_consumes_the_bank_and_conserves():
    """The conservation identity, exactly, and the bank empty afterwards."""
    accumulator = _fresh()
    _offer_held(accumulator, n=7)
    held_before = accumulator.tally.qc["deferred_undetermined_gap"]
    assert held_before == 7

    counters = accumulator.drain([0, 1, 2, 0, 1, 2, 0])

    assert counters["offered"] == 7
    dropped = sum(v for k, v in counters.items() if k.startswith("dropped_"))
    assert counters["deposited"] + dropped == counters["offered"], (
        f"every offered fragment must deposit or be rejected exactly once; got {counters}"
    )
    assert counters["chose_no_implied_intron"] + counters["chose_implied_intron"] == 7
    assert len(accumulator.tally.deferred) == 0, "the drain consumes the bank"
    # The held counter goes to 0 with the bank. The two describe one population: the payload refuses a bank that
    # disagrees with its counter, drained or not.
    assert accumulator.tally.qc["deferred_undetermined_gap"] == 0
    assert int(accumulator.tally.region_start_count.sum()) == accumulator.tally.qc["deposited"]
    assert int(accumulator.tally.deposited_lengths.sum()) == accumulator.tally.qc["deposited"]


def test_the_drain_leaves_the_arbitration_census_alone():
    """``_record_gap_resolution`` sends a size-one spliced set to ``RESOLVED_SPLICED`` and returns early on an
    all-unspliced one, so a drain that let it run would move the census by however many draws picked a spliced path, and
    chosen-∅ fragments would vanish from it. The census must read the same whatever was chosen; the drain's own axis
    carries the difference.
    """
    censuses = []
    for choices in ([0, 0, 0], [2, 2, 2], [0, 1, 2]):
        accumulator = _fresh()
        _offer_held(accumulator, n=3)
        before = dict(accumulator.tally.gap_resolution)
        counters = accumulator.drain(choices)
        censuses.append(dict(accumulator.tally.gap_resolution))
        assert counters["census_before"] == before
        assert counters["chose_no_implied_intron"] == sum(1 for c in choices if c == 2)

    assert censuses[0] == censuses[1] == censuses[2], (
        f"the arbitration census must not depend on what the drain chose; got {censuses}"
    )
    # The three deferred_* go to 0 with the bank; `gap_resolved_spliced` is pass one's and stays.
    assert censuses[0]["gap_deferred_rna_or_gdna"] == 0
    assert censuses[0]["gap_deferred_which_introns"] == 0
    assert censuses[0]["gap_deferred_both"] == 0


def test_a_choice_vector_of_the_wrong_length_is_refused():
    """The choices index the canonical queue. A length mismatch means the producer of the scores and the consumer of the
    draw walked different queues, a wrong result that looks plausible."""
    accumulator = _fresh()
    _offer_held(accumulator, n=3)
    with pytest.raises(ValueError, match="choices"):
        accumulator.drain([0, 1])


# ── The draw and its reproducibility ───────────────────────────────────────────────────────────────


def test_the_draw_respects_the_scores_and_is_reproducible():
    """One multinomial draw per record, from one seed and one stream, in canonical order. A degenerate score vector
    gives a test without a threshold: a hypothesis with all the mass must always be chosen, and one with none never.
    """
    from rigel.second_pass import choose_hypotheses

    n, k = 200, 3
    offsets = np.arange(n + 1, dtype=np.int64) * k
    score = np.zeros(n * k)
    score[1::k] = 1.0  # all the mass on local index 1, in every record

    payload = _FakeDeferred(offsets, n)
    picked = choose_hypotheses(_FakeScores(score), payload, seed=7)
    assert np.array_equal(picked, np.ones(n, np.int64)), (
        "a hypothesis holding all the posterior mass must always be the one drawn"
    )

    # Uniform scores: the draw must use all three, and repeat exactly at one seed.
    uniform = _FakeScores(np.full(n * k, 1.0 / k))
    first = choose_hypotheses(uniform, payload, seed=7)
    again = choose_hypotheses(uniform, payload, seed=7)
    other = choose_hypotheses(uniform, payload, seed=8)
    assert np.array_equal(first, again), "one seed must give one result"
    assert set(first.tolist()) == {0, 1, 2}, (
        f"the draw must reach every hypothesis; got {set(first)}"
    )
    assert not np.array_equal(first, other), "a different seed must give a different draw"
    assert first.min() >= 0 and first.max() < k, "every choice must be inside its own record's run"


def test_the_draw_never_leaks_into_the_next_records_run():
    """A draw that overshoots its run's cumulative total would land on the next run's first slot, another fragment's
    hypothesis, with every downstream number still plausible.

    The case is constructed, not sampled: with normalised scores an overshoot needs a uniform within one ULP of the run
    total, which random draws never produce. Scores summing to 0.5 per run make every draw above 0.5 overshoot, half of
    them. The contract is that a choice always lies inside its own record's run, whatever the caller's normalisation.
    """
    from rigel.second_pass import choose_hypotheses

    n, k = 400, 3
    offsets = np.arange(n + 1, dtype=np.int64) * k
    undersummed = _FakeScores(np.full(n * k, 0.5 / k))
    picked = choose_hypotheses(undersummed, _FakeDeferred(offsets, n), seed=3)
    assert picked.min() >= 0 and picked.max() < k, (
        f"a choice escaped its run: got range [{picked.min()}, {picked.max()}] for runs of {k}. Scores "
        f"summing to less than 1 must still never index another fragment's hypotheses."
    )

    # The degenerate run: one hypothesis can only ever be index 0.
    single = np.arange(n + 1, dtype=np.int64)
    assert np.array_equal(
        choose_hypotheses(_FakeScores(np.ones(n)), _FakeDeferred(single, n), seed=3),
        np.zeros(n, np.int64),
    )


def test_an_overshooting_draw_lands_on_a_positive_hypothesis():
    """The clamp keeps a choice inside its own run and also off a hypothesis with no mass: a run ending in zero-score
    hypotheses would otherwise hand an overshooting uniform to a candidate the score excluded. Constructed like the leak
    test: each run holds 0.5 of mass on its first two slots and none on its last, so half the uniforms overshoot.
    """
    from rigel.second_pass import choose_hypotheses

    n, k = 400, 3
    offsets = np.arange(n + 1, dtype=np.int64) * k
    score = np.tile([0.25, 0.25, 0.0], n)
    picked = choose_hypotheses(_FakeScores(score), _FakeDeferred(offsets, n), seed=3)
    assert picked.min() >= 0 and picked.max() <= 1, (
        f"a choice landed on a hypothesis with no mass: got range [{picked.min()}, {picked.max()}]"
    )


@dataclasses.dataclass
class _FakeScores:
    """Only the field :func:`choose_hypotheses` reads. Not a real ``HeldScores``, so the test shows the draw depends on
    the scores and the offsets and nothing else.
    """

    score: np.ndarray


class _FakeDeferred:
    """The two payload attributes the draw reaches: the records' runs of the hypothesis axis
    (``deferred.record_hypothesis_offsets``) and ``n_fragments``."""

    def __init__(self, offsets: np.ndarray, n: int) -> None:
        self.deferred = dataclasses.make_dataclass(
            "_D", ["record_hypothesis_offsets", "n_fragments"]
        )(offsets, n)


# ── non-vacuity ────────────────────────────────────────────────────────────────────────────────────


def test_the_fixture_reaches_all_three_hypotheses_and_they_differ():
    """If the three hypotheses gave the same ``L`` and touched the same objects, every test above would pass over a
    distinction that does not exist."""
    lengths = set()
    for choice in range(3):
        accumulator = _fresh()
        _offer_held(accumulator)
        accumulator.drain([choice])
        nz = np.nonzero(accumulator.tally.deposited_lengths)[0]
        assert nz.size == 1
        lengths.add(int(nz[0]))
    assert lengths == {200, 400, 600}, (
        f"the three hypotheses must imply three different L (600 span, minus a 400 bp intron, a 200 bp "
        f"one, or nothing); got {sorted(lengths)}"
    )


def test_every_additive_channel_is_named_in_additive_axes():
    """The drain adds only what ``ADDITIVE_AXES`` names. A channel the accumulator fills but the table omits would go
    short by exactly the drained fragments, and ``pool_lengths`` has no externally checkable sum to show it. One channel
    is meant to: ``intergenic_fragments`` holds the fragments that fit one place, as pass one saw them.
    """
    named = {name for name, _axis in ADDITIVE_AXES}
    assert "intergenic_fragments" not in named
    named |= {"intergenic_fragments"}
    array_fields = {
        f.name
        for f in dataclasses.fields(Tally)
        if isinstance(getattr(_fresh().tally, f.name), np.ndarray)
    }
    assert array_fields <= named, (
        f"these accumulator array channels are not in ADDITIVE_AXES and so would not be drained: "
        f"{sorted(array_fields - named)}"
    )


# ══ The payload path: score, draw, drain, on a real scan across two contigs ════════════════════════
#
# Two contigs on purpose. A constant `ref` stamp or a constant `AccumulatorSet` id passes any fixture that is
# single-contig or defers only on reference 0. The drain rebuilds one accumulator per reference from the payload and
# slices the sj CSR per reference; reference 0's slot base is 0, so an arithmetic error there is invisible, while chr2's
# is not.

DRAIN_GENOME = 6_000


def _drain_reads(n_spliced: int, n_ambiguous: int, n_multi: int = 0) -> list:
    """The drain fixture's records. On each contig, ``n_spliced`` fragments across each of its two sj and
    ``n_ambiguous`` whose gap is unsequenced; then ``n_multi`` multimappers with one hit per contig (NH 2, the second
    hit secondary and numbered HI 2), contained in the first exon on both, so held on their placements, not their
    gap."""
    reads = []
    for ref in (0, 1):
        for k in range(n_spliced):
            for donor, acceptor in ((1600, 2000), (1700, 1900)):
                name, cigar = f"sp_{ref}_{donor}_{k}", f"200M{acceptor - donor}N100M"
                reads += [
                    record(name, R1_FWD, donor - 200, cigar, acceptor + 100, ref=ref),
                    record(name, R2_REV, acceptor + 100, "100M", donor - 200, ref=ref),
                ]
        for k in range(n_ambiguous):
            reads += [
                record(f"amb_{ref}_{k}", R1_FWD, 1500, "100M", 2000, ref=ref),
                record(f"amb_{ref}_{k}", R2_REV, 2000, "100M", 1500, ref=ref),
            ]
    for k in range(n_multi):
        for ref, hi in ((0, 1), (1, 2)):
            secondary = SECONDARY if hi == 2 else 0
            reads += [
                record(f"mm_{k}", R1_FWD | secondary, 1100, "100M", 1300, ref=ref, nh=2, hi=hi),
                record(f"mm_{k}", R2_REV | secondary, 1300, "100M", 1100, ref=ref, nh=2, hi=hi),
            ]
    return reads


def _drain_gtf() -> str:
    rows = []
    for ref in ("chr1", "chr2"):
        rows += [
            f'{ref}\tt\texon\t1001\t1600\t.\t+\t.\tgene_id "gW_{ref}"; transcript_id "tW_{ref}";\n',
            f'{ref}\tt\texon\t2001\t2200\t.\t+\t.\tgene_id "gW_{ref}"; transcript_id "tW_{ref}";\n',
            f'{ref}\tt\texon\t1001\t1700\t.\t+\t.\tgene_id "gN_{ref}"; transcript_id "tN_{ref}";\n',
            f'{ref}\tt\texon\t1901\t2200\t.\t+\t.\tgene_id "gN_{ref}"; transcript_id "tN_{ref}";\n',
        ]
    return "".join(rows)


@pytest.fixture(scope="module")
def two_contig_inputs(tmp_path_factory):
    """The two-contig fixture's BAM and index."""
    base = tmp_path_factory.mktemp("drain_two_contigs")
    index = build_index(base, _drain_gtf(), {"chr1": DRAIN_GENOME, "chr2": DRAIN_GENOME})
    # depth on both sj, so neither reads zero and the draw has something to weigh; three ambiguous fragments per
    # contig, so both banks are non-empty; and four multimappers
    bam = write_bam(
        base / "drain.bam",
        _drain_reads(n_spliced=12, n_ambiguous=3, n_multi=4),
        {"chr1": DRAIN_GENOME, "chr2": DRAIN_GENOME},
    )
    return bam, index


@pytest.fixture(scope="module")
def scanned_two_contigs(two_contig_inputs):
    """Scan a two-contig fixture; return everything the payload-path gates read."""
    from rigel.calibration.region_arrays import RegionArrays
    from rigel.calibration.splice_graph import (
        build_sj_arrays,
        build_region_partition_arrays,
    )
    from rigel.config import BamScanConfig
    from rigel.pipeline import scan_and_buffer

    bam, index = two_contig_inputs
    _s, strand_model, _b, payload = scan_and_buffer(
        bam, index, BamScanConfig(sj_strand_tag="XS", total_threads=1)
    )
    _, _, region_types = build_region_partition_arrays(index)
    return (
        payload,
        region_types,
        build_sj_arrays(index),
        strand_model,
        RegionArrays.from_index(index),
    )


def _drained(scanned_two_contigs, seed=11):
    from _length_models import payload_fl_models
    from rigel.second_pass import choose_hypotheses, drain, score_held_fragments

    payload, region_types, sj, strand_model, regions = scanned_two_contigs
    scores = score_held_fragments(
        payload,
        fl_models=payload_fl_models(payload),
        rna_sense_frac=strand_model.p_r1_sense,
        regions=regions,
        sj=sj,
    )
    choices = choose_hypotheses(scores, payload, seed=seed)
    return payload, drain(payload, choices, region_types=region_types, sj=sj), choices


def test_the_fixture_holds_fragments_on_both_contigs(scanned_two_contigs):
    """If everything deferred on reference 0, every per-reference slice would be exercised only where its base offset is
    0."""
    payload = scanned_two_contigs[0]
    refs = set(payload.deferred.materialise().ref.tolist())
    assert refs == {0, 1}, f"both contigs must hold fragments; got {refs}"
    assert payload.deferred.n_fragments == 10, "six held on their gap, four on their placements"
    assert (
        sorted(np.diff(payload.deferred.materialise().placement_offsets).tolist())
        == [1] * 6 + [2] * 4
    )
    assert (
        payload.qc.deferred_undetermined_gap == 6 and payload.qc.deferred_multiple_placements == 4
    )


def test_one_tied_dna_choice_can_move_multiple_boundary_incidences(
    tmp_path, two_contig_inputs, scanned_two_contigs
):
    """The same two draws can produce different per-origin counts on the same full tally."""
    from _oracle import ORIGINS, OracleTruth
    from rigel.config import BamScanConfig
    from rigel.pipeline import scan_and_buffer
    from rigel.second_pass import drain

    _, index = two_contig_inputs
    _, regions, sj, _, _ = scanned_two_contigs
    config = BamScanConfig(sj_strand_tag="XS", total_threads=1)
    reads = _drain_reads(n_spliced=0, n_ambiguous=3)

    def scan(tag, records):
        bam = write_bam(
            tmp_path / f"{tag}.bam", records, {"chr1": DRAIN_GENOME, "chr2": DRAIN_GENOME}
        )
        return scan_and_buffer(bam, index, config)[3]

    full = scan("all", reads)
    parts = {
        origin: scan(origin, [r for r in reads if r.query_name.endswith(f"_{i}")])
        for i, origin in enumerate(ORIGINS)
    }
    bank = full.deferred.materialise()
    assert bank.n_fragments == 6
    np.testing.assert_array_equal(np.diff(bank.hypothesis_offsets), np.full(6, 3))
    (genomic,) = np.flatnonzero(np.diff(bank.hypothesis_intron_offsets)[:3] == 0)
    spliced = (genomic + 1) % 3
    # Only chr1 varies, and its single DNA fragment goes to the first choice.
    choices = np.array([genomic, spliced, spliced, genomic, genomic, genomic], np.int64)
    drained = drain(full, choices, region_types=regions, sj=sj)

    def replay(draws):
        lift = dict(undrained=full, choices=draws, region_types=regions, sj=sj)
        return OracleTruth.from_cached_parts(drained, parts, lift)

    first = replay(choices)
    second = replay(choices[[1, 0, 2, 3, 4, 5]])
    assert first.n_ambiguous == second.n_ambiguous == 6
    assert (
        first.gdna_tie_report
        == second.gdna_tie_report
        == {"mixed_keys": 2, "variable_keys": 1, "fragment_bound": 1}
    )
    assert first.gdna_spliced_mass == 0
    assert second.gdna_spliced_mass == pytest.approx(1)
    before = first.parts["gdna"].boundary_unspliced_count.astype(np.int64)
    after = second.parts["gdna"].boundary_unspliced_count.astype(np.int64)
    assert np.abs(before - after).sum() > 1


def test_the_drained_payload_conserves_and_the_bank_is_empty(scanned_two_contigs):
    """The same conservation at the payload: the identity, the emptied bank, and both externally checkable sums."""
    before, after, _choices = _drained(scanned_two_contigs)

    assert after.drain is not None and after.drain.conserved
    assert (
        after.drain.offered
        == before.qc.deferred_undetermined_gap + before.qc.deferred_multiple_placements
    )
    assert after.drain.offered_multimapper == before.qc.deferred_multiple_placements == 4
    assert after.qc.deferred_multiple_placements == 0
    assert after.deferred.n_fragments == 0
    assert after.qc.deferred_undetermined_gap == 0
    assert after.qc.deposited == before.qc.deposited + after.drain.deposited
    # The two invariants that survive the per-reference placement arithmetic in `_gather_delta`.
    assert int(after.region_start_count.sum()) == after.qc.deposited
    assert int(after.deposited_lengths.sum()) == after.qc.deposited
    # Pass one's payload must be untouched: the delta is a separate object, so the drain's contribution to every channel
    # is a subtraction rather than a rerun.
    assert before.deferred.n_fragments == 10
    assert before.drain is None


def test_the_drained_payload_states_what_fits_one_place(scanned_two_contigs):
    """A fragment that fits several places lies at one of them by a draw, and one held for its mate gap lies where it
    lies, whichever introns were drawn for it. For each bank that holds a fragment of an object once, the drained
    payload keeps the share laid by fragments that fit one place, 1 where nothing lies."""
    from rigel.scan_payload import ONE_PLACE_BANKS
    from rigel.second_pass import drain

    before, after, choices = _drained(scanned_two_contigs)
    _, region_types, sj, _, _ = scanned_two_contigs
    assert before.one_place is None
    bank = before.deferred.materialise()
    # what each fragment that fits several places lays down, replayed by itself
    alone = [
        drain(
            dataclasses.replace(before, deferred=bank.slice(i, i + 1)),
            choices[i : i + 1],
            region_types=region_types,
            sj=sj,
        )
        for i in np.flatnonzero(np.diff(bank.placement_offsets) > 1)
    ]
    assert len(alone) == 4 and bank.n_fragments == 10

    def laid(payload, name):
        held = np.asarray(getattr(payload, name), dtype=np.float64)
        return held.reshape(held.shape[0], -1).sum(axis=1)

    drawn_among_places = drawn_in_a_gap = 0
    for name in ONE_PLACE_BANKS:
        share, start, total = getattr(after.one_place, name), laid(before, name), laid(after, name)
        drawn = sum(laid(x, name) - start for x in alone)
        np.testing.assert_allclose(share * total, total - drawn, atol=1e-9, err_msg=name)
        assert np.all(share[total == 0.0] == 1.0) and np.all(share[drawn == 0.0] == 1.0)
        drawn_among_places += int((share < 1.0).sum())
        drawn_in_a_gap += int(((total > start) & (drawn == 0.0)).sum())
    assert drawn_among_places > 1 and drawn_in_a_gap > 1, "both kinds must be held"


@pytest.mark.parametrize(
    "placements, one",
    [
        ([(0, 100, 200)], True),
        ([(0, 100, 200), (0, 100, 260)], True),
        ([(0, 100, 200), (0, 150, 250), (0, 240, 300)], True),
        ([(0, 100, 300), (0, 120, 140), (0, 290, 350)], True),  # not the last end, the furthest
        ([(0, 100, 200), (0, 200, 300)], False),
        ([(0, 100, 200), (1, 100, 200)], False),
        ([(0, 100, 200), (0, 150, 250), (1, 240, 300)], False),
    ],
)
def test_extents_that_overlap_on_one_reference_are_one_place(placements, one):
    """The EM's rule for a fragment's hits, so that two ends for one junction are one place and a repeat's copies are
    not. Each record is read by itself, whatever lies beside it in the bank."""
    from types import SimpleNamespace

    from rigel.second_pass import _fits_one_place

    apart = [(0, 10, 20), (3, 500, 900)]
    records = [apart, placements, [(3, 0, 1000)], placements, apart]
    flat = np.array([p for record in records for p in record], dtype=np.int64)
    bank = SimpleNamespace(
        n_fragments=len(records),
        n_placements=len(flat),
        placement_offsets=np.cumsum([0, *map(len, records)]),
        ref=flat[:, 0],
        start=flat[:, 1],
        end=flat[:, 2],
    )
    np.testing.assert_array_equal(_fits_one_place(bank), [False, one, True, one, False])


def test_the_identity_instrument_reads_a_drained_payload(scanned_two_contigs):
    """``rename_identity.py`` refuses a value it cannot read, and compares by name what it can. A drained payload holds
    more than a scan's, so it is read here as the instrument reads it."""
    from rename_identity import content_multiset, run_values

    _before, after, _choices = _drained(scanned_two_contigs)
    assert len(content_multiset(after)) > len(content_multiset(after.one_place)) == 4
    named = run_values({}, after, after.one_place)["arrays"]
    np.testing.assert_array_equal(named["payload.one_place.sj_mass"], after.one_place.sj_mass)


def test_the_drain_credits_the_sj_on_the_right_contig(scanned_two_contigs):
    """A drained spliced choice must credit a sj slot on its own contig, and chr2's slots are not zero-based, which
    makes the arithmetic visible. It catches two silent failures: sj never installed (every slot stays at pass one's
    value, because an observed intron with no table reads as unannotated), and a slot base of 0 for every reference
    (chr2's traffic landing on chr1's sj).
    """
    before, after, choices = _drained(scanned_two_contigs)
    delta = after.sj_count.astype(np.int64) - before.sj_count.astype(np.int64)
    n_spliced = after.drain.chose_implied_intron
    assert n_spliced > 0, "the fixture must have drawn at least one spliced hypothesis to gate this"
    assert int(delta.sum()) == n_spliced, (
        f"every spliced choice credits exactly one sj slot; {n_spliced} were chosen but the sj "
        f"banks moved by {int(delta.sum())}. Zero means the sj table was never installed."
    )
    # Which contig did the movement land on? Slots are reference-major, so compare against ref_sj_offsets.
    moved = np.flatnonzero(delta.sum(axis=1))
    chr2_slot_base = int(after.ref_sj_offsets[1])
    assert chr2_slot_base > 0, (
        "the fixture must give chr2 a non-zero slot base or this gate is vacuous"
    )
    held_refs = before.deferred.materialise().ref
    spliced_on_chr2 = sum(
        1
        for i in range(before.deferred.n_fragments)
        if int(held_refs[i]) == 1
        and len(
            before.deferred.materialise().hypothesis_introns_of(
                int(before.deferred.materialise().hypothesis_offsets[i]) + int(choices[i])
            )
        )
    )
    if spliced_on_chr2:
        assert np.any(moved >= chr2_slot_base), (
            f"{spliced_on_chr2} chr2 fragments chose a spliced path, but every credited slot is below "
            f"chr2's base {chr2_slot_base} — chr2's sj traffic landed on chr1's slots."
        )


def test_the_drain_is_reproducible_and_the_seed_is_what_moves_it(scanned_two_contigs):
    """Same payload, same seed: byte-identical on every channel. The drain runs after the worker merge over a
    canonically sorted bank. Its draw follows the bank order."""
    _b, first, choices_a = _drained(scanned_two_contigs, seed=11)
    _b, again, choices_b = _drained(scanned_two_contigs, seed=11)
    assert np.array_equal(choices_a, choices_b)
    for name, _axis in ADDITIVE_AXES:
        assert np.array_equal(getattr(first, name), getattr(again, name)), (
            f"{name} differs between two drains at one seed"
        )
    assert first.drain == again.drain


@pytest.mark.parametrize("n_threads", [1, 2, 4])
@pytest.mark.parametrize("records_per_slice", [1, 2, 3, 7, 10])
def test_the_drain_a_slice_at_a_time_is_the_whole_drain_bit_for_bit(
    scanned_two_contigs, records_per_slice, n_threads, monkeypatch
):
    """The pipeline drains the side buffer a slice at a time (``drain_held``) so a deep library's bank is never
    scored whole; that is a memory choice only if every bit is the whole drain's. A slice of one record carries the
    draw's running sum and the generator's stream across every record boundary, and splits each reference's deposits
    across slices; the slice holding the whole bank is the whole path."""
    from _length_models import payload_fl_models

    from rigel.config import CONSTANTS
    from rigel.second_pass import drain_held, score_held_fragments

    # Split even this ten-record fixture across workers. A short last
    # window exercises a nonempty tail smaller than the thread count.
    limits = dataclasses.replace(CONSTANTS.resources, held_min_records_per_worker=1)
    monkeypatch.setattr(
        "rigel.second_pass.CONSTANTS", dataclasses.replace(CONSTANTS, resources=limits)
    )
    _, whole, choices = _drained(scanned_two_contigs, seed=11)
    payload, region_types, sj, strand_model, regions = scanned_two_contigs
    kwargs = {
        "fl_models": payload_fl_models(payload),
        "rna_sense_frac": strand_model.p_r1_sense,
        "regions": regions,
        "sj": sj,
    }
    sliced = drain_held(
        payload,
        **kwargs,
        region_types=region_types,
        seed=11,
        records_per_slice=records_per_slice,
        n_threads=n_threads,
        keep_choices=True,
    )
    assert np.array_equal(sliced.choices, choices), (
        "the slices drew other hypotheses than the whole bank"
    )
    for name, _axis in ADDITIVE_AXES:
        left, right = getattr(sliced.payload, name), getattr(whole, name)
        assert left.dtype == right.dtype and np.array_equal(
            left.view(np.uint8), right.view(np.uint8)
        ), f"{name} differs, to the bit, between the sliced drain and the whole one"
    assert sliced.payload.drain == whole.drain
    assert sliced.n_undecided == score_held_fragments(payload, **kwargs).n_undecided


def test_workers_read_disjoint_records_before_ordered_replay(scanned_two_contigs, monkeypatch):
    from threading import get_ident

    from _length_models import payload_fl_models
    from rigel import second_pass
    from rigel.config import CONSTANTS
    from rigel.scan_payload import NativeDeferred

    payload, region_types, sj, strand_model, regions = scanned_two_contigs
    n = payload.deferred.n_fragments
    limits = dataclasses.replace(CONSTANTS.resources, held_min_records_per_worker=1)
    monkeypatch.setattr(second_pass, "CONSTANTS", dataclasses.replace(CONSTANTS, resources=limits))
    caller = get_ident()
    reads = []
    original = NativeDeferred.slice

    def observe(bank, start, stop):
        reads.append((start, stop, get_ident()))
        return original(bank, start, stop)

    monkeypatch.setattr(NativeDeferred, "slice", observe)
    second_pass.drain_held(
        payload,
        fl_models=payload_fl_models(payload),
        rna_sense_frac=strand_model.p_r1_sense,
        regions=regions,
        sj=sj,
        region_types=region_types,
        seed=11,
        records_per_slice=n,
        n_threads=2,
    )
    first, last = sorted(reads)
    assert first == (0, (n + 1) // 2, caller)
    assert last[:2] == (first[1], n)
    assert last[2] != caller


class _Uniforms:
    """A generator that hands out fixed uniforms in order, as ``rng.random`` would its own."""

    def __init__(self, values: np.ndarray) -> None:
        self.values, self.at = values, 0

    def random(self, m: int) -> np.ndarray:
        self.at += m
        return self.values[self.at - m : self.at]


def test_record_local_draw_is_invariant_to_slicing_and_preceding_records():
    """Each record accumulates its own prefix from 0 in ``[0, 1]``, so:

    1. Sliced drawing matches whole-bank drawing bit-for-bit even on exact boundary uniforms, without carrying any
       running sum across slices.
    2. Precision does not degrade with record index: a ``1e-12`` posterior placed after 200,000 preceding records
       (where ``ulp(200_000) ≈ 2.9e-11 > 1e-12``, so a global ``np.cumsum`` collapses the candidate to 0) draws
       identically to record 0.
    3. Upper-endpoint roundoff (``u = 1 - eps`` or ``u = 1.0``) lands on the run's last strictly positive candidate,
       never on a trailing zero or the next record.
    """
    from rigel.native import draw_categorical
    from rigel.second_pass import _Draw, _draw

    rng = np.random.default_rng(3)
    n, k, size = 20_000, 3, 997
    runs = np.arange(n + 1, dtype=np.int64) * k
    raw = rng.random(n * k)
    score = raw / np.repeat(np.add.reduceat(raw, runs[:-1]), k)
    # Put uniforms directly on each record's local first boundary.
    uniforms = np.clip(score[runs[:-1]], 0.0, np.nextafter(1.0, 0.0))

    whole = _Draw(_Uniforms(uniforms))(score, runs)
    stream = _Draw(_Uniforms(uniforms))
    sliced, independent = [], []
    for r0 in range(0, n, size):
        r1 = min(r0 + size, n)
        local, part = runs[r0 : r1 + 1] - runs[r0], score[runs[r0] : runs[r1]]
        sliced.append(stream(part, local))
        independent.append(_Draw(_Uniforms(uniforms[r0:r1]))(part, local))
    assert np.array_equal(np.concatenate(sliced), whole)
    assert np.array_equal(np.concatenate(independent), whole), (
        "record-local selection must not depend on preceding slices or carry state"
    )

    # High record index precision: 200,000 unit-weight records precede a [1e-12, 1 - 1e-12] target record.
    n_prefix = 200_000
    assert np.spacing(float(n_prefix)) > 1e-12, (
        "prefix must exceed 1e-12 in ULP to falsify global cumsum"
    )
    tiny = 1e-12
    tail_runs = np.arange(n_prefix + 3, dtype=np.int64) * 2
    tail_scores = np.tile([0.5, 0.5], n_prefix + 2)
    tail_scores[2 * n_prefix : 2 * n_prefix + 2] = [tiny, 1.0 - tiny]
    tail_scores[2 * (n_prefix + 1) : 2 * (n_prefix + 1) + 2] = [tiny, 1.0 - tiny]
    tail_u = np.full(n_prefix + 2, 0.25, dtype=np.float64)
    tail_u[n_prefix] = 0.5 * tiny  # strictly below tiny -> must pick 0
    tail_u[n_prefix + 1] = tiny  # at exact boundary -> side="right" semantics picks 1
    picked = _draw(tail_scores, tail_runs, tail_u)
    assert int(picked[n_prefix]) == 0, (
        "tiny 1e-12 posterior must not be rounded away at high record index"
    )
    assert int(picked[n_prefix + 1]) == 1

    # Upper-endpoint roundoff with a trailing zero-weight candidate: always lands on the last positive slot (index 2).
    edge_runs = np.array([0, 4, 8], dtype=np.int64)
    edge_scores = np.array([0.3, 0.3, 0.4, 0.0, 0.33, 0.33, 0.33, 0.0], dtype=np.float64)
    edge_u = np.array([np.nextafter(1.0, 0.0), 1.0], dtype=np.float64)
    assert _draw(edge_scores, edge_runs, edge_u).tolist() == [2, 2]

    # Sole positive entry surrounded by zeros: picked at both u = 0.0 and u = 1.0 - eps.
    sole_runs = np.array([0, 3, 6], dtype=np.int64)
    sole_scores = np.array([0.0, 1.0, 0.0, 0.0, 1.0, 0.0], dtype=np.float64)
    sole_u = np.array([0.0, np.nextafter(1.0, 0.0)], dtype=np.float64)
    assert _draw(sole_scores, sole_runs, sole_u).tolist() == [1, 1]

    # Invalid inputs are refused: malformed runs, all-zero runs, non-finite/negative scores (including trailing NaN
    # after an already-winning prefix), and out-of-range/non-finite draws.
    with pytest.raises(ValueError, match="runs"):
        draw_categorical(np.zeros(0, np.float64), np.zeros(0, np.int64), np.zeros(0, np.float64))
    with pytest.raises(ValueError, match="draws"):
        draw_categorical(
            np.ones(2, np.float64), np.array([0, 2], np.int64), np.zeros(2, np.float64)
        )
    with pytest.raises(ValueError, match="non-empty"):
        draw_categorical(
            np.ones(2, np.float64), np.array([0, 0, 2], np.int64), np.zeros(2, np.float64)
        )
    with pytest.raises(ValueError, match="positive"):
        draw_categorical(
            np.array([0.0, 0.0], np.float64), np.array([0, 2], np.int64), np.array([0.5])
        )
    for bad_scores in (
        np.array([np.nan, 1.0], np.float64),
        np.array([0.8, np.nan], np.float64),  # trailing NaN after winning prefix
        np.array([-0.1, 1.0], np.float64),
        np.array([np.inf, 0.5], np.float64),
    ):
        with pytest.raises(ValueError, match="scores"):
            draw_categorical(bad_scores, np.array([0, 2], np.int64), np.array([0.1]))
    for bad_draw in (np.nan, -1e-12, 1.0 + 1e-12, np.inf):
        with pytest.raises(ValueError, match="draws"):
            draw_categorical(
                np.array([0.5, 0.5], np.float64), np.array([0, 2], np.int64), np.array([bad_draw])
            )


def test_the_generator_draws_one_stream_however_it_is_sliced():
    """``drain_held`` draws ``rng.random(len(slice))`` slice after slice where the whole path draws ``rng.random(n)``
    once; the two are one stream only while the generator hands out uniforms one by one, in order."""
    whole = np.random.default_rng(11).random(10_000)
    rng = np.random.default_rng(11)
    sliced = np.concatenate([rng.random(m) for m in (1, 2, 997, 4000, 4999, 1)])
    assert np.array_equal(whole.view(np.uint64), sliced.view(np.uint64))


def test_a_scanner_scans_once_and_its_first_payload_stays_whole(two_contig_inputs):
    """The payload takes the scan's held fragments whole, so a second scan with the same scanner would report
    tallies of both BAMs over a bank of the second alone. It is refused, and the first payload, whose bank is its own,
    still agrees with its counters."""
    from rigel.config import BamScanConfig
    from rigel.pipeline import _native_scanner
    from rigel.scan_payload import AccumulatorPayload

    bam, index = two_contig_inputs
    scan = BamScanConfig(sj_strand_tag="XS", total_threads=1)
    scanner = _native_scanner(index, scan)
    kwargs = {
        "chunk_callback": lambda raw: None,
        "chunk_size": scan.fragments_per_chunk,
        "n_workers": 1,
        "n_decomp_threads": 0,
        "qname_batch_size": scan.read_name_batch_size,
    }
    first = scanner.scan(str(bam), **kwargs)
    with pytest.raises(RuntimeError, match="already scanned"):
        scanner.scan(str(bam), **kwargs)
    payload = AccumulatorPayload.from_scan_result(first, graph_hash=index.graph_hash)
    held = payload.qc.deferred_undetermined_gap + payload.qc.deferred_multiple_placements
    assert payload.deferred.n_fragments == held > 0


def test_a_payload_cannot_be_drained_twice(scanned_two_contigs):
    """The drain consumes the bank, so a second drain would deposit nothing and double the bookkeeping."""
    from rigel.second_pass import drain

    _before, after, choices = _drained(scanned_two_contigs)
    payload, region_types, sj, _strand, _regions = scanned_two_contigs
    with pytest.raises(ValueError, match="already been drained"):
        drain(after, np.zeros(0, np.int64), region_types=region_types, sj=sj)
    assert len(choices) == 10


def _record(d, p: int, hypotheses: range) -> dict:
    """Placement ``p`` of the held bank as the per-record bindings take it, offered *hypotheses* of the flat axis."""
    return dict(
        start=int(d.start[p]),
        end=int(d.end[p]),
        observed_introns=[tuple(q) for q in d.observed_introns_of(p).tolist()],
        align_strand=int(d.align_strand[p]),
        sj_strand=int(d.sj_strand[p]),
        hypotheses=[
            GapHypothesis(
                introns=tuple(tuple(q) for q in d.hypothesis_introns_of(h).tolist()),
                sj_strand=int(d.hypothesis_sj_strand[h]),
            )
            for h in hypotheses
        ],
    )


@pytest.fixture(scope="module")
def spliced_multimappers(tmp_path_factory):
    """The strand module's library: spliced multimappers held on both placements, on two contigs."""
    from test_second_pass_strand import _scan

    return _scan(tmp_path_factory, "tagged", "+")


def _held_banks(scanned_two_contigs, spliced_multimappers):
    """``(bank, fresh accumulators)`` of the two held fixtures, both on two contigs: this module's, whose gap-held
    placements carry three hypotheses of different lengths, and the strand module's spliced multimappers, whose held
    placements carry observed introns."""
    from rigel.calibration.signature import coarse_type_array
    from rigel.second_pass import _Accumulators

    payload, region_types, sj, _strand, _regions = scanned_two_contigs
    spliced, regions, spliced_sj, _strand_model = spliced_multimappers
    return [
        (payload.deferred.materialise(), lambda: _Accumulators(payload, region_types, sj)),
        (
            spliced.deferred.materialise(),
            lambda: _Accumulators(spliced, coarse_type_array(regions.signature), spliced_sj),
        ),
    ]


def test_the_batch_reads_return_what_the_per_record_bindings_do(
    scanned_two_contigs, spliced_multimappers
):
    """``held_reads`` reads one reference's held placements straight off the bank. Every hypothesis's ``L`` and every
    placement's path must be what ``length_under`` and ``placement_masses`` give for the same record marshalled one at a
    time, in the bank's order, on both contigs of both fixtures.

    Perturbation: reading the next hypothesis's ``L``, or offering the placement without its observed introns, fires it.
    """
    from rigel.second_pass import _held_bank

    distinct_runs, observed, objects = 0, 0, 0
    for d, accumulators in _held_banks(scanned_two_contigs, spliced_multimappers):
        accumulators, bank = accumulators(), _held_bank(d)
        for ref in np.unique(d.ref).tolist():
            accumulator = accumulators[ref]
            placements = np.flatnonzero(d.ref == ref)
            lengths, offsets, kinds, ids = accumulator.held_reads(placements, bank)
            k = 0
            for i, p in enumerate(placements.tolist()):
                h0, h1 = int(d.hypothesis_offsets[p]), int(d.hypothesis_offsets[p + 1])
                record = _record(d, p, range(h0, h1))
                expected = [
                    accumulator.length_under(**record, hypothesis_index=local)
                    for local in range(h1 - h0)
                ]
                assert lengths[k : k + h1 - h0].tolist() == expected, f"placement {p}"
                distinct_runs += len(set(expected)) > 1
                k += h1 - h0
                del record["hypotheses"]
                observed += len(record["observed_introns"])
                want_kinds, want_ids, _masses = accumulator.placement_masses(**record)
                lo, hi = int(offsets[i]), int(offsets[i + 1])
                assert np.asarray(kinds[lo:hi]).tolist() == np.asarray(want_kinds).tolist(), (
                    f"placement {p}"
                )
                assert np.asarray(ids[lo:hi]).tolist() == np.asarray(want_ids).tolist(), (
                    f"placement {p}"
                )
                objects += hi - lo
            assert k == len(lengths)
    assert distinct_runs > 0, "some placement must hold hypotheses of different lengths"
    assert observed > 0 and objects > 0, (
        "some held placement must carry an observed intron, and a path"
    )


def test_the_batch_deposit_tallies_as_the_per_record_deposits(
    scanned_two_contigs, spliced_multimappers
):
    """``deposit_held`` replays a reference's chosen records off the bank. Its tally and outcomes must be byte-identical
    to ``deposit`` called on each record alone, with the chosen hypothesis and nothing else, in the bank's order, on
    both fixtures. The choices cycle through each record's hypotheses, so every hypothesis of a gap and both placements
    of a multimapper are replayed.

    Perturbation: depositing each record's first hypothesis instead of its chosen one fires it."""
    from collections import Counter

    from rigel.second_pass import _held_bank

    for d, accumulators in _held_banks(scanned_two_contigs, spliced_multimappers):
        runs = d.record_hypothesis_offsets
        chosen = runs[:-1] + np.arange(d.n_fragments) % np.diff(runs)
        assert (chosen != runs[:-1]).any(), (
            "some record must choose other than its first hypothesis"
        )
        placement = np.searchsorted(d.hypothesis_offsets, chosen, side="right") - 1
        batch, single, bank = accumulators(), accumulators(), _held_bank(d)
        got, want = Counter(), Counter()
        for ref in np.unique(d.ref[placement]).tolist():
            mine = d.ref[placement] == ref
            got.update(batch[ref].deposit_held(placement[mine], chosen[mine], bank))
            for p, h in zip(placement[mine].tolist(), chosen[mine].tolist()):
                want[single[ref].deposit(**_record(d, p, range(h, h + 1)))] += 1
        assert got == want and got["deposited"] > 0
        assert len(single.built) == 2, "both contigs must be replayed"
        for ref in single.built:
            for name, _axis in ADDITIVE_AXES:
                left = np.asarray(getattr(batch[ref], name))
                right = np.asarray(getattr(single[ref], name))
                assert left.tobytes() == right.tobytes(), f"reference {ref}: {name}"


def test_the_drained_payload_is_byte_identical_at_1_2_4_8_workers(tmp_path_factory):
    """Worker independence, composed through the drain.

    The deferred bank is worker-independent and the drain runs after the worker merge over its canonical order, so this
    holds by structure; the test catches any change that drains per worker or consumes the queue in append order. It
    compares every additive channel and the choice vector, since identical tallies from different choices would mean the
    draw stopped depending on queue order. The canonical sort itself is tested upstream in the parity and
    worker-determinism modules; this adds only the composition. ``bgzf_threads=0`` gives every thread to a worker, so
    the thread count is the worker count.
    """
    from _length_models import payload_fl_models
    from rigel.calibration.region_arrays import RegionArrays
    from rigel.calibration.splice_graph import (
        build_sj_arrays,
        build_region_partition_arrays,
    )
    from rigel.config import BamScanConfig
    from rigel.pipeline import scan_and_buffer
    from rigel.second_pass import choose_hypotheses, drain, score_held_fragments

    base = tmp_path_factory.mktemp("drain_workers")
    index = build_index(base, _drain_gtf(), {"chr1": DRAIN_GENOME, "chr2": DRAIN_GENOME})

    # enough fragments that several chunks and several workers are in play
    bam = write_bam(
        base / "workers.bam",
        _drain_reads(n_spliced=60, n_ambiguous=40),
        {"chr1": DRAIN_GENOME, "chr2": DRAIN_GENOME},
    )
    _, _, region_types = build_region_partition_arrays(index)
    sj = build_sj_arrays(index)
    regions = RegionArrays.from_index(index)

    results = {}
    for threads in (1, 2, 4, 8):
        _s, strand_model, _b, payload = scan_and_buffer(
            bam,
            index,
            # A small chunk so several chunks and workers are in flight; at the default 1 M the whole fixture is one
            # chunk.
            BamScanConfig(
                sj_strand_tag="XS", total_threads=threads, bgzf_threads=0, fragments_per_chunk=32
            ),
        )
        scores = score_held_fragments(
            payload,
            fl_models=payload_fl_models(payload),
            rna_sense_frac=strand_model.p_r1_sense,
            regions=regions,
            sj=sj,
        )
        choices = choose_hypotheses(scores, payload, seed=5)
        results[threads] = (
            choices,
            drain(payload, choices, region_types=region_types, sj=sj),
        )

    assert results[1][1].drain.offered == 80, (
        f"the fixture must hold 80 fragments across two contigs; got {results[1][1].drain.offered}"
    )
    reference_choices, reference_payload = results[1]
    for threads in (2, 4, 8):
        choices, drained = results[threads]
        assert np.array_equal(choices, reference_choices), (
            f"the draw differs at {threads} workers; the deferred bank's canonical order is what makes "
            f"'the i-th record' mean one thing, so this is that order having become observable."
        )
        for name, _axis in ADDITIVE_AXES:
            assert np.array_equal(getattr(drained, name), getattr(reference_payload, name)), (
                f"{name} differs between 1 and {threads} workers after the drain"
            )
        assert drained.drain == reference_payload.drain
        assert drained.qc == reference_payload.qc


# ══ The combination rule: a factor that is zero for every candidate must not annihilate the others ══
#
# The score is a product of three factors, normalised within each fragment's candidate set. If one factor were zero for
# every candidate, the product would be zero everywhere, normalisation could not run, and the record would fall back to
# a uniform coin toss, discarding the other two factors.
#
# Because the score is normalised within the candidate set, a factor with the same value for every candidate cancels.
# Zero is the one value where the arithmetic loses that property, so an all-zero factor is treated as uninformative and
# dropped from that fragment's product; no constant is needed.
#
# A factor that is zero for some candidates and positive for others is informative ("no evidence for this path") and
# stays decisive.


def _score_one(rho, f, s):
    """Score one synthetic record with the given per-candidate factors and return the normalised scores. Drives the real
    ``score_held_fragments`` combination step through a payload with forced factors, so the test has no second copy of
    the rule.
    """
    return combine_factors(
        np.asarray(rho, np.float64), np.asarray(f, np.float64), np.asarray(s, np.float64)
    )


def test_an_all_zero_factor_is_uninformative_and_does_not_annihilate_the_others():
    """Every candidate has zero local traffic but the length term separates them, so an all-zero factor must read as no
    evidence rather than as evidence against everything."""
    scores, undecided = _score_one(rho=[0.0, 0.0], f=[0.0001, 0.0], s=[0.99, 1.0])
    assert not undecided, "the length term decides this record; it is not undecided"
    assert scores[0] > scores[1], (
        f"the candidate with 100x the length plausibility must win; got {scores}. A factor that is zero "
        f"for EVERY candidate carries no information and must drop out, not zero the product."
    )
    assert scores[1] == 0.0, "and the impossible length keeps zero posterior"


def test_a_partial_zero_stays_decisive():
    """A zero for some candidates is evidence (that path has no support), so a partial zero stays decisive."""
    scores, undecided = _score_one(rho=[1.0, 0.0], f=[0.5, 0.5], s=[1.0, 1.0])
    assert not undecided
    assert scores[0] == 1.0 and scores[1] == 0.0, (
        f"a partial zero must remain decisive; got {scores}."
    )


def test_a_factor_that_is_constant_and_positive_already_cancels():
    """Normalisation makes any constant factor irrelevant, so dropping an all-zero one is consistent with it rather than
    a special case."""
    with_it, _ = _score_one(rho=[2.0, 6.0], f=[0.3, 0.3], s=[1.0, 1.0])
    without, _ = _score_one(rho=[2.0, 6.0], f=[1.0, 1.0], s=[1.0, 1.0])
    assert np.allclose(with_it, without), (
        f"a constant positive factor must already cancel under normalisation; got {with_it} vs {without}"
    )


def test_a_weaker_factor_cannot_exclude_what_a_stronger_one_retained():
    """Factors are applied strongest evidence first, and a weaker one only refines within the survivors.

    Traffic favours candidate 0 and the strand term candidate 1, with the length term allowing both. A plain product
    would zero both and draw at random. The ordered rule lets the strand term, which rests on the library's whole spliced
    population, narrow to candidate 1; traffic is then flat zero among the survivors and is uninformative. Each factor
    either narrows a non-empty set or is skipped, so the product never collapses to zero everywhere.
    """
    scores, undecided = _score_one(rho=[1.0, 0.0], f=[0.5, 0.5], s=[0.0, 1.0])
    assert not undecided
    assert np.allclose(scores, [0.0, 1.0]), (
        f"the strand term excluded candidate 0; traffic is zero for the one survivor and so is "
        f"uninformative, not an exclusion. got {scores}"
    )


def test_all_three_factors_absent_is_a_genuine_coin_toss():
    """No evidence of any kind means uniform."""
    scores, undecided = _score_one(rho=[0.0, 0.0, 0.0], f=[0.0, 0.0, 0.0], s=[0.0, 0.0, 0.0])
    assert undecided
    assert np.allclose(scores, [1 / 3, 1 / 3, 1 / 3])


def test_an_impossible_length_cannot_be_chosen_however_much_traffic_favours_it():
    """A length the library never produced cannot be chosen, however much traffic favours it. ``f = 0`` means no
    fragment of this length was observed anywhere in the library, the statement ``max_fragment_length`` makes, read off
    the measured distribution; so a candidate beyond the pmf's support is excluded by evidence, not by a chosen
    threshold. A held record can carry heavy traffic behind two impossible lengths and only the length term behind the
    true one.
    """
    # Traffic likes candidates 0 and 1; the length term rules both out and likes candidate 2.
    scores, undecided = combine_factors(
        np.array([11.25, 11.25, 0.0]),
        np.array([0.0, 0.0, 0.0014]),
        np.array([1.0, 1.0, 1.0]),
    )
    assert not undecided, (
        "the length term excludes both impossible candidates and traffic is then flat-zero among the one "
        "survivor, so it is uninformative — this is decidable, not a coin toss"
    )
    assert scores[2] == 1.0 and scores[0] == 0.0 and scores[1] == 0.0, (
        f"a length the library does not contain cannot be chosen however much traffic favours it; "
        f"got {scores}"
    )

    # When the length term rules out everything it cannot narrow anything: uniform over all.
    scores, undecided = combine_factors(
        np.array([0.0, 0.0]), np.array([0.0, 0.0]), np.array([1.0, 1.0])
    )
    assert undecided and np.allclose(scores, [0.5, 0.5])


def test_factors_that_underflow_for_every_candidate_decide():
    """The factors are combined in logs. A product of probabilities and densities can underflow to zero for every
    candidate of a record (a sequence price at many mismatches does), and the zero rule would then read the record as
    uninformative though the factors separate its candidates two to one.
    """
    scores, undecided = _score_one(rho=[1e-150, 2e-150], f=[1e-200, 1e-200], s=[1.0, 1.0])
    assert not undecided
    np.testing.assert_allclose(scores, [1.0 / 3.0, 2.0 / 3.0], rtol=1e-12)


def test_survivors_are_weighted_by_likelihood_not_tossed_for():
    """The length term leaves two candidates possible and prefers one by two orders of magnitude, while traffic is zero
    for both. Restricting to the survivors and drawing uniformly would pick the far less likely candidate half the time;
    the draw must be weighted by the likelihood, not only narrowed.
    """
    scores, undecided = _score_one(
        rho=[11.247, 11.247, 0.0, 0.0, 0.010],
        f=[0.0, 0.0, 9.9236e-06, 1.4225e-03, 0.0],
        s=[1.0, 1.0, 1.0, 1.0, 1.0],
    )
    assert not undecided
    assert scores.argmax() == 3, f"the 143x more likely candidate must win; got {scores}"
    assert scores[3] / scores[2] == pytest.approx(1.4225e-03 / 9.9236e-06, rel=1e-9), (
        f"and it must win BY THAT RATIO, not by a coin toss over the two survivors; got {scores}"
    )
    assert scores[0] == 0.0 and scores[1] == 0.0 and scores[4] == 0.0


# ══ The ∅ strand term: gDNA is 50/50 ═════════════════════════════════════════════════════════════
#
# Under a hypothesis the two orientations' likelihoods sum to 1, so a genomic candidate cannot carry
# `s = 1.0` in both.
#
# Let `t` be the strand a candidate implies, `a` the strand the fragment aligned to, and
# `p = P(a == t | RNA)` the library's directional sense fraction (≈ 0.01 on dUTP).
#
#     H_spliced   used a sj; gDNA cannot splice, so RNA on strand t:   p  or  1 - p
#     H_genomic   crossed contiguously; the discriminating component is gDNA, which is double-stranded
#                 and has no sense direction:                               0.5, either orientation
#
# ∅ also covers unspliced RNA, but that gives the same p / (1-p) as the spliced candidate and cancels;
# only ∅'s gDNA component separates it, and its orientation likelihood is a constant, not a fit.
#
# With any constant c for ∅ the orientation discrimination is [c/p] / [c/(1-p)] = (1-p)/p, so c cancels
# and 0.5 is the value that is a probability. An orientation-dependent ∅ term q/(1-q) from a
# library-wide genic marginal would give q(1-p)/p(1-q), moving ∅ in the same direction as the spliced
# term and destroying most of the signal; a global value carries no information on one
# fragment, whose gene may be unexpressed (pure gDNA) or highly expressed.


def test_gdna_is_strand_symmetric_in_both_orientations():
    """Double-stranded DNA has no sense direction."""
    for align in (int(Strand.POS), int(Strand.NEG)):
        _spliced, genomic = strand_terms(
            align=align, implied_strand=int(Strand.POS), rna_sense_frac=0.0101
        )
        assert genomic == 0.5, (
            f"gDNA must be 50/50 in either orientation; got {genomic}. A flat 1.0 is not a probability — "
            f"the two orientations would sum to 2."
        )


def test_the_rna_unlikely_orientation_favours_the_genomic_candidate():
    """The orientation term, with the direction protocol-dependent so nothing here hard-codes it. On a dUTP library ``p
    = 0.01``, so a fragment co-oriented with the candidate's strand is the RNA-unlikely case: RNA produces that
    orientation 1 % of the time and DNA half the time, so ∅ is favoured 50:1. Counter-oriented, RNA is favoured only
    about 2:1.
    """
    p = 0.0101
    co_spliced, co_genomic = strand_terms(
        align=int(Strand.POS), implied_strand=int(Strand.POS), rna_sense_frac=p
    )
    assert co_spliced == pytest.approx(p) and co_genomic == 0.5
    assert co_genomic / co_spliced == pytest.approx(0.5 / p), (
        "the RNA-unlikely orientation must favour ∅ by 0.5/p"
    )

    ct_spliced, ct_genomic = strand_terms(
        align=int(Strand.NEG), implied_strand=int(Strand.POS), rna_sense_frac=p
    )
    assert ct_spliced == pytest.approx(1.0 - p) and ct_genomic == 0.5
    assert ct_spliced > ct_genomic, "the RNA-likely orientation must favour RNA, and only mildly"
    assert ct_spliced / ct_genomic == pytest.approx((1.0 - p) / 0.5)


def test_the_orientation_discrimination_is_exactly_the_library_specificity_odds():
    """The term's information is the odds ratio between the two orientations, which must equal ``(1 - p) / p``, the
    library's strand-specificity odds, exactly. That makes ∅'s constant irrelevant to the discrimination; a fitted
    global marginal would collapse the odds several fold.
    """
    p = 0.0101
    co_s, co_g = strand_terms(
        align=int(Strand.POS), implied_strand=int(Strand.POS), rna_sense_frac=p
    )
    ct_s, ct_g = strand_terms(
        align=int(Strand.NEG), implied_strand=int(Strand.POS), rna_sense_frac=p
    )
    discrimination = (co_g / co_s) / (ct_g / ct_s)
    assert discrimination == pytest.approx((1.0 - p) / p), (
        f"the orientation discrimination must be the library specificity odds {(1 - p) / p:.2f}; got "
        f"{discrimination:.2f}. A value below it means ∅'s term has become orientation-dependent — which "
        f"is what a fitted mixture marginal does, and it cost 78 % of the signal when measured."
    )


def test_an_unstranded_library_gives_a_neutral_strand_term():
    """At ``p = 0.5`` there is no strand information, so every candidate scores 0.5 and the factor cancels, which
    ``_combine_joint`` then skips as uninformative."""
    for align in (int(Strand.POS), int(Strand.NEG)):
        spliced, genomic = strand_terms(
            align=align, implied_strand=int(Strand.POS), rna_sense_frac=0.5
        )
        assert spliced == pytest.approx(0.5) and genomic == pytest.approx(0.5)


def test_an_ambiguous_implied_strand_is_uninformative():
    """One path claimed by both strands names no orientation to compare against, so the spliced candidate cannot be
    scored on strand either and falls back to symmetric."""
    spliced, genomic = strand_terms(
        align=int(Strand.POS), implied_strand=int(Strand.AMBIGUOUS), rna_sense_frac=0.0101
    )
    assert spliced == 0.5 and genomic == 0.5
