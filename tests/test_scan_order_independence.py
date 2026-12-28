"""One BAM gives one result whatever the scan's thread count, for the fragment buffer the EM reads and for the
accumulator's tally alike.

Workers send completed chunks in varying orders. The reader numbers each fragment, the scan sums
weights exactly and the EM puts units in canonical score order before it solves or samples.
"""

from __future__ import annotations

import dataclasses
import math
from itertools import groupby

import numpy as np
import pysam
import pytest

from rigel._bam_impl.testing import deferred_bank_of_parts, sum_scan_weights
from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.pipeline import run_pipeline, scan_and_buffer
from rigel.scan_payload import (
    POOL_DNA_INTERGENIC,
    POOL_DNA_INTRONIC,
    AccumulatorPayload,
    NativeDeferred,
)
from rigel.sim import GDNAConfig, ReadSimConfig, Scenario


# ── The fragment buffer: the pipeline's result at every scan thread count ───────────────────────
#
# The remedy is an ordering by identity, not a per-fragment seed: a draw derived from a hash of the
# fragment's content would also be order-independent, but identical fragments would all draw alike,
# turning a 60/40 posterior into 100/0 for every group of duplicates. Ordering by identity with one
# stream per locus keeps the multinomial spread.


SEED = 7

#: Thread counts spanning single-chunk and many-chunk scans. A low pair alone passes on a small BAM
#: even without the ordering: the gate needs a count high enough that the scanner really does emit
#: several chunks concurrently, which is what makes the row order vary.
THREAD_COUNTS = (1, 4, 16)


@pytest.fixture(scope="module")
def oracle(tmp_path_factory):
    """A locus with two isoforms sharing an exon, so units land in different equivalence classes.

    Fragments that are all interchangeable would be permuted with no effect on the result: the
    assignment only moves when units with *different* posteriors swap draws.
    ``t1``/``t2`` share their first exon and differ in the second, so a fragment in the shared region is
    ambiguous while one in the unique region is not.
    """
    work = tmp_path_factory.mktemp("scan_order")
    scenario = Scenario("scan_order", genome_length=8000, seed=SEED, work_dir=work / "sim")
    scenario.add_gene(
        "g1",
        "+",
        [
            {"t_id": "t1", "exons": [(1000, 1400), (2000, 2400)], "abundance": 100},
            {"t_id": "t2", "exons": [(1000, 1400), (2200, 2400)], "abundance": 60},
        ],
    )
    scenario.add_gene("g2", "-", [{"t_id": "t3", "exons": [(4000, 4600)], "abundance": 40}])
    result = scenario.build_oracle(
        n_rna_fragments=3000,
        gdna_fraction=0.2,
        gdna_config=GDNAConfig(),
        sim_config=ReadSimConfig(
            frag_mean=220,
            frag_std=50,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=0.99,
            seed=SEED,
        ),
    )
    yield result
    scenario.cleanup()


def _counts(oracle, threads: int, mode: str = "sample") -> np.ndarray:
    config = PipelineConfig(
        em=EMConfig(seed=1234, assignment_mode=mode),
        scan=BamScanConfig(sj_strand_tag="auto", total_threads=threads),
    )
    estimator = run_pipeline(oracle.bam_path, oracle.index, config=config).estimator
    return np.asarray(estimator.t_counts, dtype=np.float64)


#: Two repeats per thread count, not one. The permutation is random, so a single pair can agree by luck
#: (two runs at the same thread count can disagree while three different counts happen to match). Six
#: runs against one baseline make the gate reliable.
REPEATS = 2


@pytest.mark.parametrize("mode", ["sample", "fractional"])
def test_the_result_is_the_same_at_every_scan_thread_count(oracle, mode):
    """The contract, for both assignment modes: one BAM and one seed give one result.

    Byte-identical across thread counts and across repeats, which is strictly stronger than
    "reproducible at the default".

    Both modes, because each fails a different way. ``sample`` draws the units in order, so a
    permutation changes which fragment draws which transcript and, through the re-weighting toward
    the counts, which fragments the counts are met with. ``fractional`` scatters float posteriors into
    shared accumulators, so a permutation reorders the summation and the result drifts by ULPs. One
    ordering fixes both.
    """
    runs = [_counts(oracle, threads, mode) for threads in THREAD_COUNTS for _ in range(REPEATS)]
    assert runs[0].sum() > 0, "nothing was assigned; this fixture cannot detect a permutation"
    for i, other in enumerate(runs[1:], start=1):
        assert np.array_equal(runs[0], other), (
            f"{mode}: run {i} of {len(runs)} disagrees with the first by up to "
            f"{np.abs(runs[0] - other).max()}. The result must not depend on the order the scanner "
            f"happened to fill the fragment buffer in."
        )


def test_the_shipped_defaults_give_one_result_run_after_run(oracle):
    """No seed given and the shipped sampled assignment: three runs of one BAM, one result.

    The gate above pins its own seed, so it cannot see the default; an entropy-seeded default would make
    two runs of one input differ by whole fragments.
    """
    config = PipelineConfig(scan=BamScanConfig(sj_strand_tag="auto"))
    assert config.em.assignment_mode == "sample", "the gate is on the shipped SAMPLED assignment"
    runs = [
        np.asarray(
            run_pipeline(oracle.bam_path, oracle.index, config=config).estimator.t_counts,
            np.float64,
        )
        for _ in range(3)
    ]
    assert runs[0].sum() > 0, "nothing was assigned; a draw that assigns nothing cannot differ"
    for i, other in enumerate(runs[1:], start=1):
        assert np.array_equal(runs[0], other), (
            f"run {i} disagrees with the first by up to {np.abs(runs[0] - other).max()} under the shipped "
            f"defaults: the default seed is not fixed"
        )


def test_an_unset_seed_is_refused():
    """``None`` would seed the draw from the OS's entropy, so it is refused rather than silently
    honoured."""
    with pytest.raises(TypeError, match="seed must be an integer"):
        EMConfig(seed=None)


@pytest.fixture(scope="module")
def many_loci(tmp_path_factory):
    """Twelve genes, each its own locus, under gDNA: enough per-locus gDNA totals, none of them round,
    that adding them in two different orders rounds differently."""
    work = tmp_path_factory.mktemp("many_loci")
    scenario = Scenario("many_loci", genome_length=40000, seed=SEED, work_dir=work / "sim")
    for i in range(12):
        base = 1000 + i * 3000
        exons = [(base, base + 400), (base + 900, base + 1300)] if i % 2 else [(base, base + 700)]
        scenario.add_gene(
            f"g{i}",
            "+" if i % 3 else "-",
            [{"t_id": f"t{i}", "exons": exons, "abundance": 20 + 7 * i}],
        )
    result = scenario.build_oracle(
        n_rna_fragments=6000,
        gdna_fraction=0.4,
        gdna_config=GDNAConfig(),
        sim_config=ReadSimConfig(
            frag_mean=220,
            frag_std=50,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=0.99,
            seed=SEED,
        ),
    )
    yield result
    scenario.cleanup()


@pytest.mark.parametrize("em_threads", [1, 8])
def test_the_reported_gdna_total_is_the_loci_summed_in_locus_order(many_loci, em_threads):
    """The solver combines fractional counts in locus order after the workers finish."""
    config = PipelineConfig(
        em=EMConfig(n_threads=em_threads, assignment_mode="fractional"),
        scan=BamScanConfig(sj_strand_tag="auto", total_threads=1),
    )
    estimator = run_pipeline(many_loci.bam_path, many_loci.index, config=config).estimator
    per_locus = [float(r["count_gdna"]) for r in estimator.locus_results]
    assert sum(g > 0 for g in per_locus) >= 6, "too few loci carry gDNA for the order to matter"
    # Check the exact reduction order even when two ways of adding the
    # counts would both be close enough to the true sum.
    total = correction = 0.0
    for count in per_locus:
        term = count - correction
        updated = total + term
        correction = (updated - total) - term
        total = updated
    assert estimator.gdna_em_count == total
    reference = math.fsum(per_locus)
    assert abs(estimator.gdna_em_count - reference) <= math.ulp(reference)


@pytest.mark.parametrize("mode", ["sample", "fractional"])
def test_a_known_buffer_permutation_preserves_the_pipeline_result(oracle, monkeypatch, mode):
    """Exercise a guaranteed permutation instead of requiring a scheduler race.

    Reverse whole scanner chunks, preserving every fragment and candidate array. The
    actual scorer, locus builder and EM consume the reversed stream. Removing the
    fragment-identity sort must break this gate in both assignment modes.
    """
    from rigel.buffer import FragmentBuffer

    config = PipelineConfig(
        em=EMConfig(seed=1234, assignment_mode=mode),
        # Request four input batches so one serial scan supplies multiple chunks.
        scan=BamScanConfig(
            sj_strand_tag="auto", total_threads=1, fragments_per_chunk=oracle.n_simulated // 4
        ),
    )
    baseline = np.asarray(
        run_pipeline(oracle.bam_path, oracle.index, config=config).estimator.t_counts
    ).copy()
    consume = FragmentBuffer.iter_chunks_consuming
    permutations = []

    def reversed_chunks(buffer):
        chunks = list(consume(buffer))
        assert len(chunks) > 1, "the fixture must contain more than one completed chunk"
        original = np.concatenate([chunk.frag_id for chunk in chunks])
        reverse = np.concatenate([chunk.frag_id for chunk in reversed(chunks)])
        assert not np.array_equal(original, reverse), (
            "the intervention must actually reorder fragments"
        )
        np.testing.assert_array_equal(np.sort(original), np.sort(reverse))
        permutations.append(original.size)
        yield from reversed(chunks)

    monkeypatch.setattr(FragmentBuffer, "iter_chunks_consuming", reversed_chunks)
    actual = np.asarray(
        run_pipeline(oracle.bam_path, oracle.index, config=config).estimator.t_counts
    )
    assert permutations and baseline.sum() > 0.0
    np.testing.assert_array_equal(actual, baseline)


def test_frag_id_is_an_identity_which_is_what_makes_it_a_legal_sort_key(oracle):
    """The assumption the ordering rests on, pinned where the ordering is gated.

    Ordering by ``frag_id`` canonicalises the units only if no two units share one. If ids could repeat,
    ``argsort(kind="stable")`` would break the tie by the unit's buffer row, silently reintroducing the
    exact dependence the ordering removes, on exactly the duplicates it matters for.

    Uniqueness, not contiguity: the EM's units are a subset of the scanned fragments, so the ids have
    gaps, which is fine because the sort needs a total order rather than a dense one.
    """
    import numpy as np_

    from rigel import locus as locus_module

    captured: dict[str, np_.ndarray] = {}
    original = locus_module.build_multi_loci

    def capture(em_data, index):
        captured["frag_ids"] = np_.asarray(em_data.frag_ids).copy()
        return original(em_data, index)

    locus_module.build_multi_loci = capture
    try:
        _counts(oracle, threads=THREAD_COUNTS[-1])
    finally:
        locus_module.build_multi_loci = original

    frag_ids = captured["frag_ids"]
    assert frag_ids.size > 0, "no EM units were built, so this proves nothing"
    assert np_.unique(frag_ids).size == frag_ids.size, (
        f"{frag_ids.size - np_.unique(frag_ids).size} EM units share a frag_id. The canonical unit "
        f"order is a sort on that id, so duplicates fall back to buffer-row order and the pipeline "
        f"stops being reproducible for precisely the fragments where it matters most."
    )


# ── The split: how the budget is divided between decompression and workers ──────────────────────


def test_the_thread_split_is_derived_from_the_budget_and_an_explicit_one_wins():
    """The split is a ratio, not a count: one decompression thread keeps about eight scan workers fed,
    so the budget is divided by that ratio rather than by a fixed reservation.

    This gate holds the arithmetic: every thread is spent, none is spent twice, at least one worker
    always runs, and an explicit request still overrides. That the result cannot move with the split is
    the tally's own gate below.
    """
    for total, expect in (
        (1, (1, 0)),
        (2, (2, 0)),
        (4, (4, 0)),
        (8, (7, 1)),
        (16, (14, 2)),
        (64, (56, 8)),
    ):
        got = BamScanConfig(total_threads=total).resolved_scan_threads()
        assert got == expect, f"budget {total} split {got}, expected {expect}"
        workers, bgzf = got
        assert workers + bgzf == total and workers >= 1
    # an explicit request is honoured, and still capped to leave a worker
    assert BamScanConfig(total_threads=8, bgzf_threads=4).resolved_scan_threads() == (4, 4)
    assert BamScanConfig(total_threads=8, bgzf_threads=0).resolved_scan_threads() == (8, 0)
    assert BamScanConfig(total_threads=2, bgzf_threads=9).resolved_scan_threads() == (1, 1)


# ── The tally: the same BAM gives the same accumulator payload at any worker count ──────────────
#
# Every array must agree byte for byte. This exercises the scanner's worker
# path, which a direct test of ``Accumulator.merge_from`` cannot: each worker builds its own
# ``AccumulatorSet`` from the scanner's members, and the chunk-to-worker split is data-dependent, so
# a worker whose set was constructed differently (for example, the sj installed on the template but not
# on the copies) shows up only here. Every bank of the tally must receive something, or a bit-identity
# gate over an all-zero array passes for the wrong reason.


TALLY_SEED = 20260730


@pytest.fixture
def every_bank_oracle(tmp_path):
    """A scenario built so that every bank of the tally receives something.

    Two single-isoform genes alone leave both contiguous-boundary banks identically zero: every region
    boundary is an exon boundary, so a spliced transcript's fragment either fits inside an exon
    (contained) or splices across the gap (sj boundary) and never has bases on both sides of a
    boundary. So:

    * ``t2`` starts at 500, inside ``t1``'s first exon. That makes 500 a region boundary, and a ``t1``
      fragment spanning it has bases on both sides, a contiguous crossing. If that fragment also uses
      the sj, it is a crossing in the spliced bank, which is a channel of its own.
    * ``t4`` ends at 650, which cuts a 50 bp region out of ``[500, 700)``. Nothing else here can be
      spanned: spanning needs one segment covering a region whole, so at 200 bp regions and 220 bp
      fragments it essentially never happens, and spliced RNA can never span the region before a sj (it
      has no base past the exon end, it splices there). A 50 bp region is spanned by gDNA.
    * ``gdna_fraction`` puts genomic fragments in the intronic and intergenic regions, which is the
      unspliced bank and the two contained gDNA length pools.

    Each is a population the tally has, and a determinism gate that never sees one is not testing it.
    """
    scenario = Scenario(
        "worker_determinism",
        genome_length=6000,
        seed=TALLY_SEED,
        work_dir=tmp_path / "worker_determinism",
    )
    scenario.add_gene(
        "g1",
        "+",
        [
            {"t_id": "t1", "exons": [(200, 700), (1200, 1700)], "abundance": 60},
            {"t_id": "t2", "exons": [(500, 700), (1200, 1700)], "abundance": 25},
            {"t_id": "t4", "exons": [(200, 650), (1200, 1700)], "abundance": 15},
        ],
    )
    scenario.add_gene(
        "g2",
        "-",
        [{"t_id": "t3", "exons": [(3000, 3400), (4000, 4400)], "abundance": 40}],
    )
    # 300 bp mean at 12,000 fragments, and both numbers are load-bearing. The resolved-gap case needs a
    # fragment whose two 100 bp mates straddle the sj with the intron strictly inside the gap, so it
    # needs length ≥ ~300 on a 1,000 nt transcript — and the simulator models the effective length, so
    # a 600 bp fragment has 401 placements on that transcript against an 80 bp fragment's 921 and the
    # long tail is genuinely suppressed. A shorter mean or a smaller budget empties that case entirely,
    # and the assertion below then holds over nothing.
    result = scenario.build_oracle(
        n_rna_fragments=12000,
        gdna_fraction=0.3,
        gdna_config=GDNAConfig(),
        sim_config=ReadSimConfig(
            frag_mean=300,
            frag_std=60,
            frag_min=80,
            frag_max=600,
            read_length=100,
            strand_specificity=1.0,
            seed=TALLY_SEED,
        ),
    )
    yield result
    scenario.cleanup()


def _tally(result, n_workers: int) -> AccumulatorPayload:
    """Scan at ``n_workers`` (every thread a worker) and return the accumulator payload."""
    _, _, _, payload = scan_and_buffer(
        str(result.bam_path),
        result.index,
        BamScanConfig(sj_strand_tag="auto", total_threads=n_workers, bgzf_threads=0),
    )
    assert payload is not None, "the scan produced no accumulator payload"
    return payload


def test_scan_sums_round_once_in_every_order():
    # Exercise every exponent, both ends of the allowed interval, carries
    # across the 64-bit boundary and a tail just above a rounding midpoint.
    rng = np.random.default_rng(54)
    small = 2.0**-32
    terms = np.ldexp(rng.uniform(1, 2, 3200), np.tile(np.arange(-32, 0), 100))
    midpoint = [1.0, small, small + 2.0**-53]
    above = midpoint[:2] + [math.nextafter(midpoint[2], math.inf)]
    below = midpoint[:2] + [math.nextafter(midpoint[2], 0)]
    assert math.fsum(above) > math.fsum(midpoint) == math.fsum(below)
    for weights in ([], [0], [small], [1.0] * 4096, terms, midpoint, above, below):
        expected = math.fsum(weights)
        for order in (weights, reversed(weights), rng.permutation(weights)):
            assert sum_scan_weights(order) == expected


@pytest.mark.parametrize("bad", [-0.1, 2.0**-33, 1.01, math.inf, math.nan])
def test_exact_scan_sum_rejects_out_of_domain_operands(bad):
    with pytest.raises(ValueError, match="calibration weight"):
        sum_scan_weights([bad])


@pytest.mark.parametrize("assignment", ["fractional", "sample"])
def test_permuting_read_pairs_preserves_the_scan_and_quantification(
    every_bank_oracle, tmp_path, assignment
):
    result = every_bank_oracle
    permuted = tmp_path / "permuted.bam"
    with (
        pysam.AlignmentFile(result.bam_path, "rb") as src,
        pysam.AlignmentFile(permuted, "wb", template=src) as dest,
    ):
        groups = [list(records) for _, records in groupby(src, key=lambda r: r.query_name)]
        assert len(groups) > 1000
        rng = np.random.default_rng(851)
        for i in rng.permutation(len(groups)):
            for record in groups[i]:
                dest.write(record)

    def run(bam, workers, batch):
        scan = BamScanConfig(total_threads=workers, bgzf_threads=0, read_name_batch_size=batch)
        config = PipelineConfig(em=EMConfig(seed=1234, assignment_mode=assignment), scan=scan)
        payload = scan_and_buffer(str(bam), result.index, scan)[-1]
        fit = run_pipeline(bam, result.index, config=config).estimator
        return payload, fit

    before, ref = run(result.bam_path, 1, 64)
    after, candidate = run(permuted, 4, 13)
    for field in dataclasses.fields(AccumulatorPayload):
        a = getattr(before, field.name)
        if isinstance(a, np.ndarray):
            np.testing.assert_array_equal(a, getattr(after, field.name), err_msg=field.name)
    np.testing.assert_array_equal(ref.t_counts, candidate.t_counts)
    np.testing.assert_array_equal(ref.em_counts, candidate.em_counts)
    assert ref.gdna_em_count == candidate.gdna_em_count
    assert ref.gdna_intergenic_em_count == candidate.gdna_intergenic_em_count


def test_the_tally_is_bit_identical_at_1_2_4_and_8_workers(every_bank_oracle):
    baseline = _tally(every_bank_oracle, 1)

    # A tally of zeros would satisfy bit-identity trivially, so the baseline has to be shown to contain
    # something first.
    for key, why in [
        ("region_start_count", "nothing was deposited at all"),
        ("region_contained_count", "no fragment fitted inside a region"),
        (
            "boundary_unspliced_count",
            "no unspliced contiguous crossing — the mixture being deconvolved",
        ),
        ("boundary_spliced_count", "no SPLICED contiguous crossing — the certified-RNA channel"),
        ("sj_count", "no annotated sj was used"),
        ("pool_lengths", "no fragment entered a length pool"),
    ]:
        assert int(getattr(baseline, key).sum()) > 0, f"{key}: {why}"
    for pool in (POOL_DNA_INTERGENIC, POOL_DNA_INTRONIC):
        assert int(np.asarray(baseline.pool_lengths)[pool].sum()) > 0, (
            f"contained gDNA pool {pool} is empty: the fixture simulated no gDNA"
        )

    # Read off the payload's own fields, so a bank added later joins this gate automatically.
    array_keys = [
        f.name
        for f in dataclasses.fields(AccumulatorPayload)
        if isinstance(getattr(baseline, f.name), np.ndarray)
    ]
    assert len(array_keys) >= 16, (
        f"only {len(array_keys)} arrays on the payload; the gate is too narrow"
    )
    # The side buffer is the one bank this is not free for, and it is read the same way — off its own
    # fields, so an array added to it joins this gate too. Every other bank is a sum, compared below
    # exactly. The deferred queue is a list:
    # concatenating per-worker queues gives a different byte sequence at 1, 2, 4 and 8 workers with
    # identical contents, so the C++ export sorts on the record's own content, which this checks.
    deferred_keys = [f.name for f in dataclasses.fields(baseline.deferred.materialise())]
    assert baseline.deferred.n_fragments > 0, (
        "no fragment was deferred, so the canonical sort is compared only against an empty bank — which "
        "is bit-identical for free. The fixture must produce an undetermined gap."
    )

    for n_workers in (2, 4, 8):
        other = _tally(every_bank_oracle, n_workers)
        assert other.graph_hash == baseline.graph_hash, f"{n_workers} workers: different index"
        for key in array_keys:
            expected = np.asarray(getattr(baseline, key))
            actual = np.asarray(getattr(other, key))
            assert actual.dtype == expected.dtype, f"{n_workers} workers: {key} dtype"
            assert actual.shape == expected.shape, f"{n_workers} workers: {key} shape"
            assert actual.tobytes() == expected.tobytes(), f"{n_workers} workers: {key}"
        for key in deferred_keys:
            expected = getattr(baseline.deferred.materialise(), key)
            actual = getattr(other.deferred.materialise(), key)
            assert actual.dtype == expected.dtype, f"{n_workers} workers: deferred.{key} dtype"
            assert np.array_equal(actual, expected), (
                f"{n_workers} workers: deferred.{key} is not bit-identical to the single-worker run. "
                f"The queue's ORDER is observable — this is the canonical sort failing, not a tally bug."
            )
        assert other.qc == baseline.qc, f"{n_workers} workers: qc"
        assert other.gap_resolution == baseline.gap_resolution, (
            f"{n_workers} workers: gap_resolution"
        )


def test_the_deferred_bank_holds_the_fragments_its_counter_claims(every_bank_oracle):
    """The fragment census on a real scan. ``deposited + deferred + dropped_* == offered`` is worth
    nothing if the deferred term is a number with no fragments behind it.

    Two identities, and they are different statements: the bank holds as many records as the counter
    counts, and the umbrella census's three ``gap_deferred_*`` partition exactly that population. The
    payload refuses both at its door, so this test's real content is that the fixture reaches the
    population at all: a conservation identity over an empty term is satisfied by any bookkeeping.
    """
    payload = _tally(every_bank_oracle, 1)
    assert payload.deferred.n_fragments == payload.qc.deferred_undetermined_gap > 0
    assert payload.gap_resolution.deferred == payload.qc.deferred_undetermined_gap
    assert payload.gap_resolution.gap_resolved_spliced > 0, (
        "no fragment's gap was RESOLVED, so this fixture only exercises the deferral arm"
    )

    # Every record replays: two or more hypotheses, an extent inside its own reference, and a strand.
    bank = payload.deferred.materialise()
    runs = np.diff(bank.hypothesis_offsets)
    assert int(runs.min()) >= 2
    assert np.all(bank.end > bank.start)
    assert np.all(bank.ref < payload.n_refs)


def test_the_handed_over_bank_orders_more_parts_than_sixteen_bits_address():
    """The scan hands its side buffer over as parts, one per worker per reference holding held records, so a genome
    of thousands of contigs read by tens of workers can pass 2**16 of them. The bank must order them all canonically,
    not refuse: a refusal here is a scan that fails on a many-contig assembly at a high thread count."""
    n_parts = (1 << 16) + 1
    bank = NativeDeferred(deferred_bank_of_parts(n_parts))
    assert bank.n_fragments == bank.n_placements == n_parts
    # part i holds the record starting at 100 * (n_parts - i), so the canonical order is the parts reversed
    assert np.array_equal(bank.materialise().start, 100 * np.arange(1, n_parts + 1))


@pytest.mark.parametrize("threads", [1, 2, 4, 7])
def test_the_held_bank_has_one_order_at_every_thread_count(threads):
    """Past one task's worth of records each thread sorts a share of the bank and the shares are merged. The draw reads
    the records in that order, so a merge that slips changes the counts with the thread count. The parts come scattered,
    so every share spans the whole order, and seven records at each placement, which only their mismatches distinguish,
    lie in different shares."""
    n, copies = 40_000, 7
    bank = NativeDeferred(deferred_bank_of_parts(n, threads, copies, 7919)).materialise()
    place = np.arange(n)
    np.testing.assert_array_equal(bank.start, 100 * (place // copies + 1))
    np.testing.assert_array_equal(bank.nm, place % copies)


def test_concurrent_native_slices_own_their_arrays():
    from concurrent.futures import ThreadPoolExecutor

    n = 4097
    bank = deferred_bank_of_parts(n)
    with ThreadPoolExecutor(4) as pool:
        first = pool.submit(bank.slice, 0, n)
        bad = pool.submit(bank.slice, 0, n + 1)
        second = pool.submit(bank.slice, 1, n)
        with pytest.raises(IndexError, match="deferred bank"):
            bad.result()
        a, b = first.result(), second.result()

    del bank
    for name in a:
        assert not np.shares_memory(a[name], b[name])
    np.testing.assert_array_equal(a["start"], 100 * np.arange(1, n + 1))
    np.testing.assert_array_equal(b["start"], a["start"][1:])
    np.testing.assert_array_equal(b["hypothesis_offsets"], 2 * np.arange(n))
    np.testing.assert_array_equal(b["hypothesis_introns"], a["hypothesis_introns"][2:])


def test_the_start_count_invariant_holds_on_a_real_scan(every_bank_oracle):
    """``sum(region_start_count) == deposited`` — the accumulator's one non-tautological invariant.

    An identity that can only be evaluated by re-running the deposit is satisfied by a deliberately
    broken replay, whatever the crossings contain. This one is checkable against a number the deposit
    counts independently, which is what makes it worth asserting.
    """
    tally = _tally(every_bank_oracle, 1)
    assert int(tally.region_start_count.sum()) == tally.qc.deposited
