"""``second_pass.score_held_fragments`` on fragments held on their placements: the placement term decides.

A two-contig scan with the same exon geometry on both, unique contained depth at the first exon of each
contig in a known ratio, and multimapping fragments (``NH = 2``, one hit per contig) contained in both.
The multimapper's two placements tie on every existing factor — the same length, the same unspliced
path, no contested intron, no motif — so only the placement abundance ``A_p`` separates them, and it
must read the unique traffic in exactly the ratio the fixture put there; where the fixture puts none,
the record is undecided and the draw is even; where it puts some on one contig only, the zero stays
hard. Specification: ``second_pass.placement_abundance`` and ``combine_factors``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from _bam_builder import R1_FWD, R2_REV, SECONDARY, record, write_bam
from _index_builder import build_index
from _length_models import payload_fl_models

from rigel.calibration.region_arrays import RegionArrays
from rigel.calibration.splice_graph import build_region_partition_arrays, build_sj_arrays
from rigel.config import BamScanConfig
from rigel.pipeline import scan_and_buffer
from rigel.second_pass import choose_hypotheses, drain, score_held_fragments

GENOME = 6_000
N_MULTI = 200


def _gtf() -> str:
    rows = []
    for ref in ("chr1", "chr2"):
        rows += [
            f'{ref}\tt\texon\t1001\t1600\t.\t+\t.\tgene_id "gW_{ref}"; transcript_id "tW_{ref}";\n',
            f'{ref}\tt\texon\t2001\t2200\t.\t+\t.\tgene_id "gW_{ref}"; transcript_id "tW_{ref}";\n',
        ]
    return "".join(rows)


def _scan(
    tmp_path_factory,
    label: str,
    unique_depth: tuple[int, int],
    unknown=None,
    *,
    background: int = 0,
    multi_nm: tuple[int, int] = (0, 0),
    unique_nm: int = 0,
):
    """Scan a fixture with ``unique_depth[f]`` uniquely mapped contained pairs in contig ``f``'s first exon and
    ``N_MULTI`` multimapping pairs contained in both, the genome holding ``N`` over *unknown*'s runs; return what
    the scorer reads. ``background`` unique pairs per contig lie in its last intergenic region, the library's gDNA
    bulk; a multimapper's read 1 carries ``multi_nm[f]`` mismatches on contig ``f``, and every unique read
    ``unique_nm``, which sets the library's mismatch rate."""
    base = tmp_path_factory.mktemp(f"placements_{label}")
    index = build_index(base, _gtf(), {"chr1": GENOME, "chr2": GENOME}, unknown)

    reads = []
    for ref_id, depth in enumerate(unique_depth):
        for k in range(depth):
            reads += [
                record(f"u_{ref_id}_{k}", R1_FWD, 1100, "100M", 1300, ref=ref_id, nm=unique_nm),
                record(f"u_{ref_id}_{k}", R2_REV, 1300, "100M", 1100, ref=ref_id, nm=unique_nm),
            ]
    for ref_id in (0, 1):
        for k in range(background):
            pos = 3000 + 10 * k
            reads += [
                record(f"b_{ref_id}_{k}", R1_FWD, pos, "100M", pos + 200, ref=ref_id, nm=unique_nm),
                record(f"b_{ref_id}_{k}", R2_REV, pos + 200, "100M", pos, ref=ref_id, nm=unique_nm),
            ]
    for k in range(N_MULTI):
        for ref_id, hi in ((0, 1), (1, 2)):
            reads += [
                record(
                    f"mm_{k}",
                    R1_FWD | (SECONDARY if hi == 2 else 0),
                    1120,
                    "100M",
                    1320,
                    ref=ref_id,
                    nh=2,
                    hi=hi,
                    nm=multi_nm[ref_id],
                ),
                record(
                    f"mm_{k}",
                    R2_REV | (SECONDARY if hi == 2 else 0),
                    1320,
                    "100M",
                    1120,
                    ref=ref_id,
                    nh=2,
                    hi=hi,
                    nm=0,
                ),
            ]
    bam = write_bam(base / "p.bam", reads, {"chr1": GENOME, "chr2": GENOME})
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


def _scored(scanned):
    payload, region_types, sj, strand_model, regions = scanned
    scores = score_held_fragments(
        payload,
        fl_models=payload_fl_models(payload),
        rna_sense_frac=strand_model.p_r1_sense,
        regions=regions,
        sj=sj,
    )
    d = payload.deferred.materialise()
    multi = np.flatnonzero(np.diff(d.placement_offsets) > 1)
    runs = d.record_hypothesis_offsets
    return payload, scores, multi, runs, region_types, sj


@pytest.fixture(scope="module")
def three_to_one(tmp_path_factory):
    return _scan(tmp_path_factory, "3to1", (30, 10))


@pytest.fixture(scope="module")
def nothing_unique(tmp_path_factory):
    return _scan(tmp_path_factory, "none", (0, 0))


@pytest.fixture(scope="module")
def one_side_only(tmp_path_factory):
    return _scan(tmp_path_factory, "one", (12, 0))


@pytest.fixture(scope="module")
def one_side_only_over_a_bulk(tmp_path_factory):
    return _scan(tmp_path_factory, "one_bulk", (12, 0), background=100)


#: A library whose unique reads carry one mismatch a mate in 100 bases (rate 0.01), and a multimapper whose read 1
#: matches chr1's copy and mismatches chr2's once; the unique depth is the same on both copies.
@pytest.fixture(scope="module")
def one_mismatch_apart(tmp_path_factory):
    return _scan(tmp_path_factory, "nm", (10, 10), multi_nm=(0, 1), unique_nm=1)


@pytest.fixture(scope="module")
def one_mismatch_in_a_clean_library(tmp_path_factory):
    return _scan(tmp_path_factory, "nm0", (10, 10), multi_nm=(0, 1), unique_nm=0)


#: chr2's copy of the first exon ([1000, 1600)) holds an N run beyond every read, so the index masks it: of the
#: library's 300 bp fragments the copy's observable support is 151 starts, chr1's whole copy 301.
_MASKED_COPY = {"chr2": [(1450, 1600)]}


@pytest.fixture(scope="module")
def one_density_one_copy_masked(tmp_path_factory):
    return _scan(tmp_path_factory, "masked", (301, 151), unknown=_MASKED_COPY)


def test_the_fixture_holds_every_multimapper_on_its_two_placements(three_to_one):
    payload = three_to_one[0]
    d = payload.deferred.materialise()
    assert payload.qc.deferred_multiple_placements == N_MULTI
    assert int((np.diff(d.placement_offsets) == 2).sum()) == N_MULTI
    assert payload.qc.deferred_undetermined_gap == 0, (
        "no gap is open here: the placement is the only question"
    )
    assert set(d.ref.tolist()) == {0, 1}


def test_unique_contained_depth_in_a_3_to_1_ratio_scores_the_placements_3_to_1(three_to_one):
    payload, scores, multi, runs, _rt, _sj = _scored(three_to_one)
    assert multi.size == N_MULTI
    for i in multi:
        r0, r1 = int(runs[i]), int(runs[i + 1])
        assert r1 - r0 == 2
        a = scores.terms.placement_abundance[r0:r1]
        assert a[0] == pytest.approx(3.0 * a[1], rel=1e-12), (
            "the same geometry, three times the unique traffic"
        )
        np.testing.assert_allclose(scores.score[r0:r1], [0.75, 0.25], rtol=1e-12, atol=0.0)
        # the other factors tie and say nothing: same L, same path, no contested intron, no motif
        assert scores.terms.length[r0] == scores.terms.length[r1 - 1]
        assert scores.terms.density[r0] == scores.terms.density[r1 - 1] == 0.0
        assert scores.terms.strand[r0] == scores.terms.strand[r1 - 1]
    assert scores.n_undecided == 0


def test_the_draw_follows_the_placement_scores_and_the_drain_deposits_where_it_drew(three_to_one):
    """Over 200 records at 0.75 the binomial's own four standard deviations bound the drawn share, and the
    drained contained counts on the two exons move by exactly the records drawn to each."""
    payload, scores, multi, runs, region_types, sj = _scored(three_to_one)
    choices = choose_hypotheses(scores, payload, seed=7)
    chr1 = int((choices[multi] == 0).sum())
    sd = np.sqrt(N_MULTI * 0.75 * 0.25)
    assert abs(chr1 - 0.75 * N_MULTI) < 4.0 * sd, f"{chr1} of {N_MULTI} drawn to chr1 against 0.75"
    drained = drain(payload, choices, region_types=region_types, sj=sj)
    d = payload.deferred.materialise()

    def exon(ref: int) -> int:  # the first exon region of each contig
        return int(payload.ref_region_offsets[ref]) + 1

    before = np.asarray(payload.region_contained_count, dtype=np.int64).sum(axis=1)
    after = np.asarray(drained.region_contained_count, dtype=np.int64).sum(axis=1)
    assert after[exon(0)] - before[exon(0)] == chr1
    assert after[exon(1)] - before[exon(1)] == N_MULTI - chr1
    assert drained.drain.offered_multimapper == N_MULTI
    assert drained.qc.deferred_multiple_placements == 0 and drained.deferred.n_fragments == 0
    assert d.n_fragments == N_MULTI


def test_no_unique_evidence_anywhere_is_undecided_and_splits_evenly(nothing_unique):
    payload, scores, multi, runs, _rt, _sj = _scored(nothing_unique)
    assert multi.size == N_MULTI
    for i in multi:
        r0, r1 = int(runs[i]), int(runs[i + 1])
        assert (
            scores.terms.placement_abundance[r0] == scores.terms.placement_abundance[r1 - 1] == 0.0
        )
        np.testing.assert_array_equal(scores.score[r0:r1], [0.5, 0.5])
    assert scores.n_undecided == N_MULTI


def test_unique_evidence_on_one_side_only_is_a_hard_zero_on_the_other(one_side_only):
    payload, scores, multi, runs, region_types, sj = _scored(one_side_only)
    for i in multi:
        r0, r1 = int(runs[i]), int(runs[i + 1])
        np.testing.assert_array_equal(scores.score[r0:r1], [1.0, 0.0])
    choices = choose_hypotheses(scores, payload, seed=3)
    assert np.all(choices[multi] == 0)
    drained = drain(payload, choices, region_types=region_types, sj=sj)
    exon2 = int(payload.ref_region_offsets[1]) + 1
    assert int(np.asarray(drained.region_contained_count)[exon2].sum()) == 0, (
        "nothing reaches the silent copy"
    )


def _bulk_by_hand(scanned) -> float:
    """The pass-one bulk counted directly: the unique contained fragments over the intergenic regions' observable
    contained support, in the unit a contained placement's term reads."""
    from rigel.calibration.effective_length import observable_contained_eff_length
    from rigel.calibration.signature import coarse_type_array

    payload, _rt, _sj, _sm, regions = scanned
    support = observable_contained_eff_length(regions, payload_fl_models(payload).global_pmf)
    intergenic = coarse_type_array(regions.signature) == 0
    counts = np.asarray(payload.region_contained_count, dtype=np.float64).sum(axis=1)
    return float(counts[intergenic].sum() / support[intergenic].sum())


def test_a_copy_with_no_unique_traffic_reads_the_bulk_beside_one_that_has_some(
    one_side_only_over_a_bulk,
):
    """gDNA's floor: a copy every fragment of which multimaps reads no unique traffic, but gDNA is one template at a
    uniform rate before capture and capture only enriches, so a place gDNA can be holds at least the bulk. The silent
    copy reads the library's bulk, not a hard zero, and the draw weighs the copies by their terms.

    Perturbation: without the floor the silent copy reads 0 and is never drawn; with a sum in place of the bound the
    copy with traffic reads its own density plus the bulk.
    """
    from rigel.calibration.effective_length import observable_contained_eff_length

    payload, scores, multi, runs, _rt, _sj = _scored(one_side_only_over_a_bulk)
    bulk = _bulk_by_hand(one_side_only_over_a_bulk)
    regions = one_side_only_over_a_bulk[4]
    support = observable_contained_eff_length(regions, payload_fl_models(payload).global_pmf)
    exon = int(payload.ref_region_offsets[0]) + 1  # chr1's first exon, where its unique pairs sit
    own = float(np.asarray(payload.region_contained_count[exon], dtype=np.float64).sum()) / float(
        support[exon]
    )
    assert own > bulk > 0.0
    for i in multi:
        r0, r1 = int(runs[i]), int(runs[i + 1])
        a = scores.terms.placement_abundance[r0:r1]
        assert a[0] == pytest.approx(own, rel=1e-12), "chr1's copy keeps its own unique density"
        assert a[1] == pytest.approx(bulk, rel=1e-12), "chr2's silent copy reads the bulk"
        np.testing.assert_allclose(scores.score[r0:r1], a / a.sum(), rtol=1e-12, atol=0.0)


def test_two_copies_one_mismatch_apart_are_drawn_at_the_mismatch_price(one_mismatch_apart):
    """The draw reads a multimapper's sequence at the EM's own prices: at the library's mismatch rate 0.01 a copy
    with one more mismatch is weighed by ``ε / (3(1 − ε))`` against the one it matches, everything else tied.

    Perturbation: a draw that reads no sequence splits these records evenly.
    """
    from rigel.scoring import sequence_log_penalties

    payload, scores, multi, runs, _rt, _sj = _scored(one_mismatch_apart)
    mismatch, _clip = sequence_log_penalties(0.01)
    assert payload.mismatch_rate == pytest.approx(0.01, rel=1e-12)
    assert multi.size == N_MULTI
    for i in multi:
        r0, r1 = int(runs[i]), int(runs[i + 1])
        np.testing.assert_array_equal(scores.terms.sequence[r0:r1], [0.0, mismatch])
        np.testing.assert_allclose(
            scores.score[r0:r1],
            np.array([1.0, np.exp(mismatch)]) / (1.0 + np.exp(mismatch)),
            rtol=1e-12,
        )


def test_in_a_library_with_no_mismatch_a_mismatched_copy_is_never_drawn(
    one_mismatch_in_a_clean_library,
):
    """At a mismatch rate of zero a mismatch is impossible, so the mismatched copy takes no part, as in the EM."""
    payload, scores, multi, runs, region_types, sj = _scored(one_mismatch_in_a_clean_library)
    assert payload.mismatch_rate == 0.0
    for i in multi:
        r0, r1 = int(runs[i]), int(runs[i + 1])
        np.testing.assert_array_equal(scores.score[r0:r1], [1.0, 0.0])
    choices = choose_hypotheses(scores, payload, seed=5)
    assert np.all(choices[multi] == 0)


def test_one_density_over_observable_bases_scores_the_placements_evenly(
    one_density_one_copy_masked,
):
    """Unique depth 301 on chr1's copy and 151 on chr2's, whose last 150 bases are N: one density per observable
    start on both, so the placement term ties and the draw is even. Read over the whole exon the masked copy's
    density is understated by 151/301 and the draw weighs it low, 0.67 against 0.33."""
    payload, scores, multi, runs, _rt, _sj = _scored(one_density_one_copy_masked)
    assert multi.size == N_MULTI
    assert one_density_one_copy_masked[4].unobservable.tolist() == [[1, 1450, 1600]]
    for i in multi:
        r0, r1 = int(runs[i]), int(runs[i + 1])
        a = scores.terms.placement_abundance[r0:r1]
        assert a[0] == pytest.approx(a[1], rel=1e-12), (
            "one density on both copies' observable bases"
        )
        np.testing.assert_allclose(scores.score[r0:r1], [0.5, 0.5], rtol=1e-12, atol=0.0)
    assert scores.n_undecided == N_MULTI, "a tie on every record, so every draw is a fair coin"


def test_a_frame_of_another_partition_is_refused(three_to_one):
    """The frame is the partition the scan deposited into, or the placement term would read another region's
    support: one with another region count is refused before anything is scored."""
    payload, _region_types, sj, strand_model, _regions = three_to_one
    other = RegionArrays.from_frame(
        pd.DataFrame({"ref_name": ["chr1"], "start": [0], "end": [GENOME], "signature": [0]}),
        {"chr1": 0, "chr2": 1},
    )
    with pytest.raises(ValueError, match="different partitions"):
        score_held_fragments(
            payload,
            fl_models=payload_fl_models(payload),
            rna_sense_frac=strand_model.p_r1_sense,
            regions=other,
            sj=sj,
        )


@pytest.mark.parametrize(
    ("tag", "splice_strand", "probabilities"),
    [
        ("XS", 0.5, [0.74246, 0.12334, 0.13421]),
        ("auto", 1.0, [0.85219, 0.07078, 0.07702]),
    ],
)
def test_a_singleton_placement_beside_a_multipath_placement_keeps_its_mass(
    tmp_path, tag, splice_strand, probabilities
):
    """A multimapper with two paths on chr1 (spliced + genomic across a contested gap) and one genomic path on chr2:
    the joint whole-path prior puts all three candidates on one starts-per-base scale (spliced junction density on
    ``(chr1, spliced)``, unspliced crossing density on ``(chr1, genomic)``, contained density on ``(chr2, genomic)``),
    so chr1's gap traffic never extinguishes chr2 and real junction traffic still counts across placements.

    Also gates bit-identical whole vs sliced drain on mixed-path-count multimappers.
    """
    from rigel.pipeline import library_fl_models
    from rigel.second_pass import drain_held

    refs = {"chr1": GENOME, "chr2": GENOME}
    exons = {"chr1": [(1001, 1600), (2001, 2500)], "chr2": [(1001, 2500)]}
    gtf = "".join(
        f'{ref}\ts\texon\t{lo}\t{hi}\t.\t+\t.\tgene_id "{ref}"; transcript_id "{ref}";\n'
        for ref, spans in exons.items()
        for lo, hi in spans
    )

    def pair(name, ref, start1, cigar1, start2, cigar2, *, multi=False, secondary=False):
        flags = SECONDARY if secondary else 0
        tags = {"ref": ref, "nm": 0, "nh": 2 if multi else 1, "hi": ref + 1 if multi else 1}
        return [
            record(name, R1_FWD | flags, start1, cigar1, start2, **tags),
            record(name, R2_REV | flags, start2, cigar2, start1, **tags),
        ]

    index = build_index(tmp_path, gtf, refs)
    reads = []
    for i in range(30):
        reads.extend(pair(f"cross{i}", 0, 1450, "300M", 1750, "300M"))
        reads.extend(pair(f"junction{i}", 0, 1500, "100M400N50M", 2050, "50M"))
        reads.extend(pair(f"short{i}", 1, 1300, "100M", 1400, "100M"))
        reads.extend(pair(f"long{i}", 1, 1300, "300M", 1600, "300M"))
    reads.extend(pair("mixed", 0, 1500, "100M", 2000, "100M", multi=True))
    reads.extend(pair("mixed", 1, 1300, "100M", 1400, "100M", multi=True, secondary=True))
    bam = write_bam(tmp_path / "held.bam", reads, refs)
    cfg = BamScanConfig(total_threads=1, sj_strand_tag=tag)
    _, strand, buffer, payload = scan_and_buffer(bam, index, cfg)
    try:
        regions = RegionArrays.from_index(index)
        sj = build_sj_arrays(index)
        fl = library_fl_models(payload, index, regions)
        scored = score_held_fragments(
            payload, fl_models=fl, rna_sense_frac=strand.p_r1_sense, regions=regions, sj=sj
        )
        d = payload.deferred.materialise()
        assert d.hypothesis_offsets.tolist() == [0, 2, 3]
        t = scored.terms
        assert t.density[0] > 0.0 and t.density[1] > 0.0 and t.density[2] == 0.0
        # Exact joint whole-path prior: implied splice uses sj density, genomic paths use bare-path abundance.
        pi = np.array([t.density[0], t.placement_abundance[1], t.placement_abundance[2]])
        # All 30 untagged junction pairs agree with chr1's forward transcript in
        # auto mode. Only the spliced path gains a factor of two. The two genomic
        # alternatives keep the same odds, even though one has a spliced sibling.
        np.testing.assert_array_equal(t.strand, [splice_strand, 0.5, 0.5])
        raw = pi * t.length_likelihood * t.strand
        expected = raw / raw.sum()
        np.testing.assert_allclose(scored.score, expected, rtol=1e-12, atol=0.0)
        np.testing.assert_allclose(scored.score, probabilities, rtol=0.0, atol=5e-6)
        assert scored.score[2] > scored.score[1]

        _, _, region_types = build_region_partition_arrays(index)
        choices = choose_hypotheses(scored, payload, seed=13)
        whole = drain(payload, choices, region_types=region_types, sj=sj)
        sliced = drain_held(
            payload,
            fl_models=fl,
            rna_sense_frac=strand.p_r1_sense,
            regions=regions,
            sj=sj,
            region_types=region_types,
            seed=13,
            records_per_slice=1,
            keep_choices=True,
        )
        assert np.array_equal(sliced.choices, choices)
        assert sliced.payload.drain == whole.drain
    finally:
        buffer.cleanup()


@pytest.mark.parametrize("copy_reads", [0, 12])
def test_native_spliced_gap_competes_with_unspliced_copy_at_zero_intron_crossing(
    tmp_path, copy_reads
):
    """End-to-end two-contig BAM: chr1 has 12 spliced reads across an intron and 0 unspliced intron crossings; chr2
    is a 398-bp single-exon copy with 199 contained L=200 starts (matching chr1's 199 junction starts) holding either
    0 (silent) or 12 (equal-rate) unique reads.

    Both the pre-fix raw product and the conditional path prior failed here (zeroing chr1 when copy_reads=12, or
    giving silent chr2 half the mass when copy_reads=0). Under the joint whole-path prior, the silent copy gets 0 and
    the equal-rate copy splits 50/50, with bit-identical whole vs sliced drain across seeds.
    """
    from types import SimpleNamespace

    from rigel.scan_payload import ADDITIVE_AXES
    from rigel.second_pass import drain_held

    refs = {"chr1": GENOME, "chr2": GENOME}
    spans = {"chr1": [(1001, 1600), (2001, 2500)], "chr2": [(1301, 1698)]}
    gtf = "".join(
        f'{ref}\ts\texon\t{lo}\t{hi}\t.\t+\t.\tgene_id "{ref}"; transcript_id "{ref}";\n'
        for ref, exons in spans.items()
        for lo, hi in exons
    )
    index = build_index(tmp_path, gtf, refs)
    reads = []

    def pair(name, ref, left, cigar1, right, cigar2, *, multi=False):
        flag = SECONDARY if ref and multi else 0
        tags = {"ref": ref, "nm": 0, "nh": 2 if multi else 1, "hi": ref + 1 if multi else 1}
        reads.extend(
            [
                record(name, R1_FWD | flag, left, cigar1, right, **tags),
                record(name, R2_REV | flag, right, cigar2, left, **tags),
            ]
        )

    for i in range(12):
        pair(f"junction{i}", 0, 1500, "100M400N50M", 2050, "50M")
    for i in range(copy_reads):
        pair(f"copy{i}", 1, 1340, "100M", 1440, "100M")
    for i in range(13):
        pair(f"held{i}", 0, 1500, "100M", 2000, "100M", multi=True)
        pair(f"held{i}", 1, 1340, "100M", 1440, "100M", multi=True)

    bam = write_bam(tmp_path / "competition.bam", reads, refs)
    _, _, buffer, payload = scan_and_buffer(bam, index, BamScanConfig(total_threads=1))
    try:
        pmf = np.zeros(payload.max_length + 1, dtype=np.float64)
        pmf[200] = 1.0
        regions, sj = RegionArrays.from_index(index), build_sj_arrays(index)
        _, _, region_types = build_region_partition_arrays(index)
        kw = {
            "fl_models": SimpleNamespace(global_pmf=pmf, rna_pmf=pmf, max_size=payload.max_length),
            "rna_sense_frac": 0.5,
            "regions": regions,
            "sj": sj,
        }
        bank = payload.deferred.materialise()
        assert bank.n_fragments == 13
        assert np.all(np.diff(bank.placement_offsets) == 2)
        ref = np.repeat(bank.ref, np.diff(bank.hypothesis_offsets))
        implies = np.diff(bank.hypothesis_intron_offsets) > 0
        copy = ref == 1
        assert implies.sum() == copy.sum() == 13

        result = score_held_fragments(payload, **kw)
        assert np.all(result.terms.placement_abundance[implies] == 0.0)
        np.testing.assert_allclose(result.terms.density[implies], 12 / 199)
        np.testing.assert_allclose(result.terms.placement_abundance[copy], copy_reads / 199)
        np.testing.assert_allclose(result.score[implies], 12 / (12 + copy_reads))
        np.testing.assert_allclose(result.score[copy], copy_reads / (12 + copy_reads))
        np.testing.assert_array_equal(result.score[~(implies | copy)], 0.0)

        for seed in range(4):
            choices = choose_hypotheses(result, payload, seed=seed)
            whole = drain(payload, choices, region_types=region_types, sj=sj)
            sliced = drain_held(
                payload,
                **kw,
                region_types=region_types,
                seed=seed,
                records_per_slice=3,
                keep_choices=True,
            )
            np.testing.assert_array_equal(sliced.choices, choices)
            assert sliced.payload.drain == whole.drain
            for name, _ in ADDITIVE_AXES:
                np.testing.assert_array_equal(getattr(sliced.payload, name), getattr(whole, name))
    finally:
        buffer.cleanup()


def _joint_posterior(
    counts,
    gap,
    bare,
    implies,
    *,
    observed=None,
    length=None,
    strand=None,
    seq=None,
    measured=None,
):
    from rigel.second_pass import combine_factors

    n = sum(counts)
    scores, _ = combine_factors(
        density=np.asarray(gap, dtype=np.float64),
        length_likelihood=np.ones(n, dtype=np.float64)
        if length is None
        else np.asarray(length, dtype=np.float64),
        strand=np.ones(n, dtype=np.float64)
        if strand is None
        else np.asarray(strand, dtype=np.float64),
        placement_abundance=np.repeat(np.asarray(bare, dtype=np.float64), counts),
        sequence=np.zeros(n, dtype=np.float64)
        if seq is None
        else np.asarray(seq, dtype=np.float64),
        placement_offsets=np.r_[0, np.cumsum(counts)].astype(np.int64),
        implies=np.asarray(implies, dtype=bool),
        observed_spliced=np.zeros(len(counts), dtype=bool)
        if observed is None
        else np.asarray(observed, dtype=bool),
        measured_abundance=None if measured is None else np.asarray(measured, dtype=bool),
    )
    return scores


@pytest.mark.parametrize("own,expected", [(0, [0.0, 1.0, 0.0]), (10, [0.0, 0.5, 0.5])])
def test_implied_splice_competes_with_a_singleton_on_its_own_traffic(own, expected):
    np.testing.assert_allclose(
        _joint_posterior([2, 1], [0, 10, 0], [0, own], [0, 1, 0]), expected, rtol=1e-12, atol=0.0
    )


def test_two_spliced_placements_keep_junction_scale_and_single_implied_path_wins():
    np.testing.assert_allclose(
        _joint_posterior([2, 2], [0, 100, 0, 1], [0, 0], [0, 1, 0, 1]),
        np.array([0.0, 100.0, 0.0, 1.0]) / 101.0,
        rtol=1e-12,
        atol=0.0,
    )
    np.testing.assert_array_equal(_joint_posterior([1, 1], [8, 0], [0, 0], [1, 0]), [1.0, 0.0])


def test_only_genomic_paths_inherit_a_gdna_floor():
    np.testing.assert_allclose(
        _joint_posterior([2, 1], [0, 10, 0], [0.05, 0.05], [0, 1, 0]),
        np.array([0.05, 10.0, 0.05]) / 10.1,
        rtol=1e-12,
        atol=0.0,
    )
    np.testing.assert_array_equal(
        _joint_posterior([2, 1], [0, 0, 0], [5, 5], [0, 1, 0]), [0.5, 0.0, 0.5]
    )


def test_observed_junction_caps_all_surviving_gap_paths_together():
    """Observed-junction capping preserves within-placement ratios and runs over surviving paths only."""
    path = [100, 20, 0, 0]
    args = ([3, 1], path, [10, 10], [1, 1, 0, 0])
    np.testing.assert_allclose(
        _joint_posterior(*args, observed=[1, 0]), [5 / 12, 1 / 12, 0.0, 0.5], rtol=1e-12, atol=0.0
    )
    for emission in ("length", "strand"):
        np.testing.assert_allclose(
            _joint_posterior(*args, observed=[1, 0], **{emission: [0, 1, 1, 1]}),
            [0.0, 0.5, 0.0, 0.5],
            rtol=1e-12,
            atol=0.0,
        )


def test_zero_observed_junction_falls_back_only_when_no_measured_sibling_exists():
    """A zero-traffic observed junction falls back to measured gap traffic when the whole record has no measured
    support (including when a sibling only carries an imputed gDNA floor), but stays decisive beside a measured
    sibling."""
    np.testing.assert_array_equal(
        _joint_posterior([2, 1], [100, 0, 0], [0, 0], [1, 0, 0], observed=[1, 1]), [1.0, 0.0, 0.0]
    )
    np.testing.assert_array_equal(
        _joint_posterior([2, 1], [100, 0, 0], [0, 0.5], [1, 0, 0], observed=[1, 1]), [0.0, 0.0, 1.0]
    )
    # Two copies share a zero-unique-traffic observed junction; a third genomic copy carries only the bulk floor.
    np.testing.assert_allclose(
        _joint_posterior(
            [1, 1, 1],
            [100, 0, 0],
            [0, 0, 0.01],
            [1, 1, 0],
            observed=[1, 1, 0],
            measured=[False, False, False],
        ),
        np.array([100.0, 0.0, 0.01]) / 100.01,
        rtol=1e-12,
        atol=0.0,
    )
    np.testing.assert_array_equal(
        _joint_posterior(
            [1, 1, 1],
            [100, 0, 0],
            [0, 0, 0.01],
            [1, 1, 0],
            observed=[1, 1, 0],
            measured=[False, False, True],
        ),
        [0.0, 0.0, 1.0],
    )


def test_all_zero_traffic_splits_uniformly_per_surviving_placement_without_path_count_bias():
    """When every surviving candidate reads zero traffic, each surviving placement receives equal prior weight split
    uniformly across its own surviving paths ``1 / |E_p|`` (unaffected by dead paths)."""
    args = ([1, 2, 3], [0] * 6, [0, 0, 0], [0, 1, 0, 1, 1, 0])
    np.testing.assert_allclose(
        _joint_posterior(*args), [1 / 3, 1 / 6, 1 / 6, 1 / 9, 1 / 9, 1 / 9], rtol=1e-12, atol=0.0
    )
    np.testing.assert_allclose(
        _joint_posterior(*args, length=[1, 0, 1, 1, 0, 1]),
        [1 / 3, 0.0, 1 / 3, 1 / 6, 0.0, 1 / 6],
        rtol=1e-12,
        atol=0.0,
    )
    np.testing.assert_allclose(
        _joint_posterior(*args, seq=[0, -np.inf, -np.inf, 0, 0, 0]),
        [0.5, 0.0, 0.0, 1 / 6, 1 / 6, 1 / 6],
        rtol=1e-12,
        atol=0.0,
    )


def test_single_placement_keeps_gap_score_with_floor_and_cap_inactive():
    for observed in (True, False):
        np.testing.assert_array_equal(
            _joint_posterior([2], [0, 0.012], [1], [0, 1], observed=[observed]), [0.0, 1.0]
        )


def test_observed_cap_is_stable_at_extreme_finite_densities():
    scores = _joint_posterior(
        [2, 1], [1e308, 1e308, 0], [1e-300, 1e-300], [1, 1, 0], observed=[1, 0]
    )
    np.testing.assert_allclose(scores, [0.25, 0.25, 0.5], rtol=1e-12, atol=0.0)


def test_shared_implied_junction_budget_applies_once_after_emission_filtering():
    """Two distinct multi-intron paths sharing a 10-unit junction within one placement share its 10-unit budget
    instead of claiming 10 each; eliminating one path restores the other's full 10-unit claim."""
    from rigel.second_pass import _SharedJunctions, _combine_joint

    shared = _SharedJunctions.from_edges(
        owner=np.array([0, 0, 0], dtype=np.int64),
        sj=np.array([0, 0, 0], dtype=np.int64),
        hyp=np.array([1, 0, 1], dtype=np.int64),  # unsorted + duplicate edge to exercise dedup
        traffic=np.array([10.0], dtype=np.float64),
    )
    assert shared.incidences.tolist() == [[0, 0, 0], [0, 0, 1]]
    base_kw = {
        "density": np.array([10.0, 10.0, 0.0]),
        "placement_abundance": np.array([0.0, 0.0, 10.0]),
        "sequence": np.zeros(3),
        "strand": np.ones(3),
        "observed_spliced": np.array([False, False]),
        "implies": np.array([True, True, False]),
    }
    unbounded, _ = _combine_joint(
        np.array([0, 2]), np.array([0, 2, 3]), length_likelihood=np.ones(3), **base_kw
    )
    np.testing.assert_allclose(unbounded, [1 / 3, 1 / 3, 1 / 3], rtol=1e-12, atol=0.0)
    bounded, _ = _combine_joint(
        np.array([0, 2]),
        np.array([0, 2, 3]),
        length_likelihood=np.ones(3),
        shared_junctions=shared,
        **base_kw,
    )
    np.testing.assert_allclose(bounded, [0.25, 0.25, 0.5], rtol=1e-12, atol=0.0)
    filtered, _ = _combine_joint(
        np.array([0, 2]),
        np.array([0, 2, 3]),
        length_likelihood=np.array([1.0, 0.0, 1.0]),
        shared_junctions=shared,
        **base_kw,
    )
    np.testing.assert_allclose(filtered, [0.5, 0.0, 0.5], rtol=1e-12, atol=0.0)


def test_certified_spliced_crossings_keep_retained_gap_alive_and_bound_is_exact():
    """Spliced molecules crossing downstream gap boundaries enter ``boundary_spliced_count``, not
    ``boundary_unspliced_inv_length_sum``. ``_crossing_lower_bound`` credits them conservatively from the deposited
    ``POOL_RNA_SPLICED`` length histogram."""
    from types import SimpleNamespace

    from rigel.native import Accumulator as NativeAccumulator
    from rigel.scan_payload import POOL_RNA_SPLICED
    from rigel.second_pass import _HeldScorer, _crossing_lower_bound

    # Direct histogram check: two L=2, one L=4; L=1 cannot cross.
    lengths = np.array([0, 1, 2, 0, 1], dtype=np.int64)
    np.testing.assert_allclose(
        _crossing_lower_bound(np.arange(4), lengths), [0.0, 1 / 3, 4 / 3, 7 / 3], rtol=1e-12
    )
    with pytest.raises(ValueError, match="spliced length pool"):
        _crossing_lower_bound(np.array([4]), lengths)

    bounds = np.arange(0, 601, 100, dtype=np.int64)
    acc = NativeAccumulator(bounds, np.full(6, 2, dtype=np.uint8), 600, 0)
    acc.set_sj(
        np.array([0, 0, 1, 1, 2, 2, 2, 2], dtype=np.int32),
        np.array([2, 4], dtype=np.int32),
        np.ones(2, dtype=np.int8),
    )
    for start, end, intron in [(50, 450, (100, 200))] * 4 + [(250, 550, (300, 400))]:
        assert acc.deposit(start, end, [intron], hypotheses=[]) == "deposited"
    np.testing.assert_array_equal(acc.boundary_spliced_count[2:4].sum(axis=1), [4, 4])
    np.testing.assert_array_equal(acc.boundary_unspliced_inv_length_sum[2:4], [0.0, 0.0])

    payload = SimpleNamespace(
        region_bounds=bounds,
        ref_region_bound_offsets=np.array([0, 7], dtype=np.int64),
        ref_sj_offsets=np.array([0, 2], dtype=np.int64),
        ref_boundary_offsets=np.array([0, 5], dtype=np.int64),
        sj_inv_length_sum=np.asarray(acc.sj_inv_length_sum, dtype=np.float64),
        boundary_unspliced_inv_length_sum=np.asarray(
            acc.boundary_unspliced_inv_length_sum, dtype=np.float64
        ),
        boundary_spliced_count=np.asarray(acc.boundary_spliced_count, dtype=np.int64),
        pool_lengths=np.asarray(acc.pool_lengths, dtype=np.int64),
    )
    d = SimpleNamespace(
        n_hypotheses=3,
        n_placements=2,
        ref=np.array([0, 0], dtype=np.int64),
        placement_offsets=np.array([0, 2], dtype=np.int64),
        hypothesis_offsets=np.array([0, 2, 3], dtype=np.int64),
        hypothesis_intron_offsets=np.array([0, 1, 1, 1], dtype=np.int64),
        hypothesis_introns=np.array([300, 400], dtype=np.int64),
        hypothesis_sj_strand=np.ones(3, dtype=np.int64),
        sj_strand=np.ones(2, dtype=np.int64),
    )
    scorer = _HeldScorer(
        payload=payload,
        rna_pmf=np.ones(1, dtype=np.float64),
        global_pmf=np.ones(1, dtype=np.float64),
        max_size=0,
        rna_sense_frac=0.5,
        region_support=np.zeros(0, dtype=np.float64),
        bulk=0.0,
        mismatch_price=0.0,
        clip_price=0.0,
        junction_strands=np.zeros(0, dtype=np.int64),
        accumulators={0: acc},
    )
    implies = np.array([True, False, False])
    placement = np.array([0, 0, 1], dtype=np.int64)
    raw, shared = scorer._gap_evidence(d, implies, placement, d.hypothesis_intron_offsets)
    assert shared is None
    repaired, _ = scorer._gap_evidence(
        d,
        implies,
        placement,
        d.hypothesis_intron_offsets,
        multi_placement=np.array([True, True]),
        observed_spliced=np.array([True, False]),
    )
    assert raw[1] == 0.0 and raw[0] > 0.0
    # The four longest certified molecules all have L=300, so the lower bound 4/299 is exact.
    np.testing.assert_allclose(repaired, [raw[0], 4 / 299, 0.0], rtol=1e-12, atol=0.0)
    assert int(payload.pool_lengths[POOL_RNA_SPLICED].sum()) == 5


def test_combine_factors_checks_offset_order_before_expanding_runs(monkeypatch):
    from rigel import second_pass

    def should_not_score(*args, **kwargs):
        pytest.fail("invalid placement offsets reached the scorer")

    monkeypatch.setattr(second_pass, "_combine_joint", should_not_score)
    limit = np.iinfo(np.int64)
    with pytest.raises(ValueError, match="placement_offsets must be strictly increasing"):
        second_pass.combine_factors(
            density=np.ones(4),
            length_likelihood=np.ones(4),
            strand=np.ones(4),
            placement_offsets=np.array([0, limit.max, limit.min, -1, 4], np.int64),
        )


@pytest.mark.parametrize("bad_density", [-0.1, np.nan, np.inf])
def test_combine_factors_refuses_negative_or_nonfinite_density(bad_density):
    """Negative, NaN, or infinite path traffic must be refused even on ineligible candidates."""
    from rigel.second_pass import combine_factors

    with pytest.raises(ValueError, match="density"):
        combine_factors(
            density=np.array([bad_density, 1.0]),
            length_likelihood=np.array([0.0, 0.5]),
            strand=np.array([0.5, 0.5]),
        )
    with pytest.raises(ValueError, match="density"):
        combine_factors(
            density=np.array([0.0, 0.0]),
            length_likelihood=np.array([0.0, 0.5]),
            strand=np.array([0.5, 0.5]),
            placement_abundance=np.array([bad_density, 1.0]),
            placement_offsets=np.array([0, 1, 2], dtype=np.int64),
        )


def test_score_held_fragments_wiring_shared_budgets_crossing_bound_and_singleton_slice(tmp_path):
    """End-to-end through ``score_held_fragments`` on real scanned BAMs:
    - Shared implied-junction budgets reduce multi-placement paths sharing a junction (kills missing
      ``shared_junctions`` wiring).
    - Observed-spliced multi-placement retained-gap paths receive the certified-crossing lower bound
      from ``boundary_spliced_count`` when unspliced crossing is zero (kills missing ``observed_spliced``
      wiring).
    - A one-placement record sharing the same slice with multi-placement records is scored identically to
      an isolated one-placement scan (neither shared-junction budgeting nor the retained-gap crossing
      bound leaks onto one-placement records)."""
    # chr1 has four exons separated by J1=(1100,1200), J2=(1300,1400), J3=(1500,1600):
    #   t_both: [1000,1100], [1200,1300], [1400,1500], [1600,1700]  (uses J1, J2, J3)
    #   t_j2:   [1000,1100], [1200,1300], [1400,1700]               (uses J1, J2; retains J3)
    #   t_ret:  [1000,1100], [1200,1700]                            (uses J1; retains J2 & J3)
    # chr2 has a single unspliced locus [1000,1700] so NH=2 records have a competing placement.
    gtf = "".join(
        [
            'chr1\tt\texon\t1001\t1100\t.\t+\t.\tgene_id "g1"; transcript_id "t_both";\n',
            'chr1\tt\texon\t1201\t1300\t.\t+\t.\tgene_id "g1"; transcript_id "t_both";\n',
            'chr1\tt\texon\t1401\t1500\t.\t+\t.\tgene_id "g1"; transcript_id "t_both";\n',
            'chr1\tt\texon\t1601\t1700\t.\t+\t.\tgene_id "g1"; transcript_id "t_both";\n',
            'chr1\tt\texon\t1001\t1100\t.\t+\t.\tgene_id "g1"; transcript_id "t_j2";\n',
            'chr1\tt\texon\t1201\t1300\t.\t+\t.\tgene_id "g1"; transcript_id "t_j2";\n',
            'chr1\tt\texon\t1401\t1700\t.\t+\t.\tgene_id "g1"; transcript_id "t_j2";\n',
            'chr1\tt\texon\t1001\t1100\t.\t+\t.\tgene_id "g1"; transcript_id "t_ret";\n',
            'chr1\tt\texon\t1201\t1700\t.\t+\t.\tgene_id "g1"; transcript_id "t_ret";\n',
            # Independent alternative intron J4=(1350,1550) (200 bp intron, L=310 matching rna_pmf) not
            # sharing J2, so halving J2 on a one-placement record shifts ratios vs J4 (kills M7).
            'chr1\tt\texon\t1001\t1100\t.\t+\t.\tgene_id "g1"; transcript_id "t_alt";\n',
            'chr1\tt\texon\t1201\t1350\t.\t+\t.\tgene_id "g1"; transcript_id "t_alt";\n',
            'chr1\tt\texon\t1551\t1700\t.\t+\t.\tgene_id "g1"; transcript_id "t_alt";\n',
            'chr2\tt\texon\t1001\t1700\t.\t+\t.\tgene_id "g2"; transcript_id "t_sib";\n',
        ]
    )
    index = build_index(tmp_path, gtf, {"chr1": GENOME, "chr2": GENOME})

    def _base_unique_reads():
        reads = []
        # Unique spliced reads on J1 (observed) crossing the entire J2..J3 body without splicing them,
        # populating boundary_spliced_count across J2/J3 boundaries while leaving unspliced crossing = 0.
        # Vary R1 start (1010..1070) so deposited spliced lengths span 450..530 bp (covering ∅ L=510).
        for k in range(6):
            r1_start = 1010 + 10 * k
            r1_len = 1100 - r1_start
            reads += [
                record(f"uj1_{k}", R1_FWD, r1_start, f"{r1_len}M100N50M", 1280, ref=0, xs="+"),
                record(f"uj1_{k}", R2_REV, 1280, "360M", r1_start, ref=0, xs="+"),
            ]
        # Unique spliced reads on J2 (L=310..330) and J3 (L=400..420) so rna_pmf covers 310, 410, 510
        # with zero held helper reads (R2 spans across J3/exon boundary unambiguously for J2 via 1400..1620).
        for k in range(6):
            reads += [
                record(f"uj2_{k}", R1_FWD, 1250, "50M100N50M", 1400, ref=0, xs="+"),
                record(f"uj2_{k}", R2_REV, 1400, "260M", 1250, ref=0, xs="+"),
            ]
            reads += [
                record(f"uj3_{k}", R1_FWD, 1450, "50M100N50M", 1600, ref=0, xs="+"),
                record(f"uj3_{k}", R2_REV, 1600, "90M", 1450, ref=0, xs="+"),
            ]
            # Unique reads on independent intron J4=(1350,1550) so t_alt has positive traffic.
            reads += [
                record(f"uj4_{k}", R1_FWD, 1300, "50M200N50M", 1600, ref=0, xs="+"),
                record(f"uj4_{k}", R2_REV, 1600, "80M", 1300, ref=0, xs="+"),
            ]
        # Unique contained reads on chr2's sibling locus spanning 220..620 bp (covers global_pmf & abundance).
        for k, span in enumerate((220, 310, 360, 410, 460, 510, 560, 620)):
            reads += [
                record(f"usib_{k}", R1_FWD, 1020, "50M", 1020 + span - 50, ref=1),
                record(f"usib_{k}", R2_REV, 1020 + span - 50, "50M", 1020, ref=1),
            ]
        return reads

    # Held record template on chr1: R1 spans J1 (1050..1250), R2 at 1610..1660 -> 3 hypotheses on chr1:
    #   {J2, J3} (L=310), {J2} (L=410), and ∅ retained gap (L=510).
    def _held_chr1(qname: str, *, nh: int, hi: int | None):
        kw = {"nh": nh, "hi": hi} if nh > 1 else {}
        return [
            record(qname, R1_FWD, 1050, "50M100N50M", 1610, ref=0, xs="+", **kw),
            record(qname, R2_REV, 1610, "50M", 1050, ref=0, xs="+", **kw),
        ]

    def _held_chr2(qname: str):
        return [
            record(qname, R1_FWD | SECONDARY, 1100, "50M", 1560, ref=1, nh=2, hi=2),
            record(qname, R2_REV | SECONDARY, 1560, "50M", 1100, ref=1, nh=2, hi=2),
        ]

    # Scan 1: mixed slice containing ONE one-placement held record (q_one) AND ONE multi-placement
    # held record (q_multi).
    mixed_reads = (
        _base_unique_reads()
        + _held_chr1("q_one", nh=1, hi=None)
        + _held_chr1("q_multi", nh=2, hi=1)
        + _held_chr2("q_multi")
    )
    # Scan 2: isolated slice containing ONLY the one-placement held record (q_one).
    solo_reads = _base_unique_reads() + _held_chr1("q_one", nh=1, hi=None)

    def _run(tag: str, reads):
        bam = write_bam(tmp_path / f"{tag}.bam", reads, {"chr1": GENOME, "chr2": GENOME})
        _s, strand_model, _b, payload = scan_and_buffer(
            bam, index, BamScanConfig(sj_strand_tag="XS", total_threads=1)
        )
        sj = build_sj_arrays(index)
        regions = RegionArrays.from_index(index)
        scores = score_held_fragments(
            payload,
            fl_models=payload_fl_models(payload),
            rna_sense_frac=strand_model.p_r1_sense,
            regions=regions,
            sj=sj,
        )
        return payload.deferred.materialise(), scores

    d_mix, scores_mix = _run("mixed", mixed_reads)
    _d_solo, scores_solo = _run("solo", solo_reads)

    # Identify the one-placement record and the multi-placement record in the mixed slice.
    p_off = d_mix.placement_offsets
    h_off = d_mix.hypothesis_offsets
    per_rec = np.diff(p_off)
    assert per_rec.tolist() == [1, 2]

    # 1. One-placement record in the mixed slice must match the isolated one-placement scan bit-for-bit
    #    (kills M7_share_on_singletons and M8_retained_on_singletons).
    one_start, one_end = int(h_off[p_off[0]]), int(h_off[p_off[1]])
    one_scores_mix = scores_mix.score[one_start:one_end]
    one_scores_solo = scores_solo.score
    np.testing.assert_array_equal(one_scores_mix, one_scores_solo)
    # On the one-placement record, the retained-gap hypothesis (zero unspliced crossing) gets 0,
    # while the 3 spliced paths ({J2,J3}, {J2}, {J4}) all survive with unbudgeted ratios.
    assert one_scores_mix.size == 4
    assert one_scores_mix[-1] == 0.0

    # 2. On the multi-placement record (placement 0 on chr1 has 4 paths: {J4}, {J2,J3}, {J2}, ∅; placement 1 on
    #    chr2 has 1 unspliced path):
    m_p0_s, m_p0_e = int(h_off[p_off[1]]), int(h_off[p_off[1] + 1])
    m_p1_s, m_p1_e = int(h_off[p_off[1] + 1]), int(h_off[p_off[2]])
    assert m_p0_e - m_p0_s == 4 and m_p1_e - m_p1_s == 1
    p0_scores = scores_mix.score[m_p0_s:m_p0_e]
    p1_score = float(scores_mix.score[m_p1_s])

    # 2a. Retained-gap path (∅, last hypothesis) on observed-spliced chr1 MUST get positive score via the
    #     certified-crossing lower bound even though unspliced crossing is 0 (kills M16_no_retained_wiring).
    assert p0_scores[-1] > 0.0

    # 2b. Shared-junction budgeting MUST split J2's traffic across the two J2-sharing paths while leaving
    #     the independent {J4} path and ∅ unhalved (kills M17_no_shared_wiring).
    t = scores_mix.terms
    em_p0 = t.length_likelihood[m_p0_s:m_p0_e] * t.strand[m_p0_s:m_p0_e]
    # Identify the two J2-sharing hypotheses vs ∅ (last) by intron count / coordinates in d_mix.
    h_io = d_mix.hypothesis_intron_offsets
    h_in = d_mix.hypothesis_introns
    j2_idx = [
        i
        for i in range(4)
        if any(
            int(h_in[2 * k]) == 1300 and int(h_in[2 * k + 1]) == 1400
            for k in range(int(h_io[m_p0_s + i]), int(h_io[m_p0_s + i + 1]))
        )
    ]
    assert len(j2_idx) == 2
    rho_j2 = float(t.density[m_p0_s + j2_idx[0]])
    rho_ret = float(t.density[m_p0_s + 3])
    assert rho_j2 > 0.0 and rho_ret > 0.0
    expected_ratio_budgeted = (0.5 * rho_j2 * float(em_p0[j2_idx[0]] + em_p0[j2_idx[1]])) / (
        rho_ret * float(em_p0[3])
    )
    unbudgeted_ratio = (rho_j2 * float(em_p0[j2_idx[0]] + em_p0[j2_idx[1]])) / (
        rho_ret * float(em_p0[3])
    )
    got_ratio = float(p0_scores[j2_idx[0]] + p0_scores[j2_idx[1]]) / float(p0_scores[3])
    assert got_ratio == pytest.approx(expected_ratio_budgeted, rel=1e-9)
    assert abs(got_ratio - unbudgeted_ratio) / unbudgeted_ratio > 0.25
    assert p1_score > 0.0 and float(p0_scores.sum() + p1_score) == pytest.approx(1.0, abs=1e-12)


def test_score_held_fragments_wiring_floor_guard_and_dead_cap_exclusion(tmp_path):
    """End-to-end through ``score_held_fragments`` on a real scanned BAM:
    - When an observed-spliced placement has ``A_p = 0`` (unobserved junction J1) and positive implied-gap
      traffic (J2), it survives beside a floor-only sibling (``raw_bare == 0`` floored to ``bulk > 0``)
      (kills M1_measured_from_floored, M3_drop_guard, M18_no_measured_wiring).
    - When the sibling has genuine measured traffic (``raw_bare > 0``), the ``A_p = 0`` cap holds and
      zeroes out the observed-spliced placement (kills M4_guard_any_bare).
    - When an observed-spliced placement has ``A_p > 0`` plus a surviving implied path (J2) and a
      length-impossible implied path (J_dead), the dead path does not steal cap mass from J2
      (kills M5_cap_over_dead)."""
    # chr1: J1=(1100,1200) [0 unique reads -> A_p=0], J2=(1300,1400) [unique reads -> rho>0]
    #       Plus a second locus at 3000..4700 with J1b=(3100,3200) [A_p>0], J2b=(3300,3400) [surviving],
    #       and J_dead=(3250,4200) [huge traffic, yields tiny L=110 outside observed length support].
    # chr2: locus U0 at [1000,1600] (0 unique reads -> floor-only),
    #       locus U1 at [2000,2600] (unique reads -> measured raw_bare > 0),
    #       plus intergenic background at [4500,5500] so bulk > 0.
    gtf = "".join(
        [
            # Locus 1 on chr1 (for floor guard tests)
            'chr1\tt\texon\t1001\t1100\t.\t+\t.\tgene_id "g1"; transcript_id "t1_sp";\n',
            'chr1\tt\texon\t1201\t1300\t.\t+\t.\tgene_id "g1"; transcript_id "t1_sp";\n',
            'chr1\tt\texon\t1401\t1600\t.\t+\t.\tgene_id "g1"; transcript_id "t1_sp";\n',
            'chr1\tt\texon\t1001\t1100\t.\t+\t.\tgene_id "g1"; transcript_id "t1_ret";\n',
            'chr1\tt\texon\t1201\t1600\t.\t+\t.\tgene_id "g1"; transcript_id "t1_ret";\n',
            # Locus 2 on chr1 (for M5_cap_over_dead)
            'chr1\tt\texon\t3001\t3100\t.\t+\t.\tgene_id "g2"; transcript_id "t2_ok";\n',
            'chr1\tt\texon\t3201\t3300\t.\t+\t.\tgene_id "g2"; transcript_id "t2_ok";\n',
            'chr1\tt\texon\t3401\t4400\t.\t+\t.\tgene_id "g2"; transcript_id "t2_ok";\n',
            'chr1\tt\texon\t3001\t3100\t.\t+\t.\tgene_id "g2"; transcript_id "t2_dead";\n',
            'chr1\tt\texon\t3201\t3250\t.\t+\t.\tgene_id "g2"; transcript_id "t2_dead";\n',
            'chr1\tt\texon\t4201\t4400\t.\t+\t.\tgene_id "g2"; transcript_id "t2_dead";\n',
            # Sibling loci on chr2
            'chr2\tt\texon\t1001\t1600\t.\t+\t.\tgene_id "gU0"; transcript_id "tU0";\n',
            'chr2\tt\texon\t2001\t2600\t.\t+\t.\tgene_id "gU1"; transcript_id "tU1";\n',
            'chr2\tt\texon\t3001\t4400\t.\t+\t.\tgene_id "gU2"; transcript_id "tU2";\n',
        ]
    )
    index = build_index(tmp_path, gtf, {"chr1": GENOME, "chr2": GENOME})

    reads = []
    # Intergenic background on chr2 (4600..5400) so bulk > 0.
    for k in range(10):
        pos = 4600 + 20 * k
        reads += [
            record(f"bg_{k}", R1_FWD, pos, "50M", pos + 350, ref=1),
            record(f"bg_{k}", R2_REV, pos + 350, "50M", pos, ref=1),
        ]
    # Unique reads on J2=(1300,1400) ONLY (zero unique reads on J1=(1100,1200)!).
    for k in range(6):
        reads += [
            record(f"uj2_{k}", R1_FWD, 1250, "50M100N50M", 1500, ref=0, xs="+"),
            record(f"uj2_{k}", R2_REV, 1500, "50M", 1250, ref=0, xs="+"),
        ]
    # Unique contained read on chr2 U1 (2000..2600) so raw_bare > 0 (even with just 1 read < bulk!).
    reads += [
        record("u1_0", R1_FWD, 2100, "50M", 2450, ref=1),
        record("u1_0", R2_REV, 2450, "50M", 2100, ref=1),
    ]
    # Locus 2 unique reads: small A_p on J1b=(3100,3200) (1 read, L=400), moderate traffic on J2b=(3300,3400)
    # (1 read, L=400), and HUGE traffic on J_dead=(3250,4200) (20 reads, L=400).
    # Note: every deposited spliced read has length 200..400, so an implied length of 1200 is outside max_size!
    # Actually: for J_dead=(3250,4200), a held read spanning 3050..3240 + 4250..4300 has:
    #   under t2_dead (jumps 3250..4200, 950bp): L = (3100-3050)+(3250-3200)+(4300-4200) = 200 bp
    #   under t2_ok   (jumps 3300..3400, 100bp): L = (3100-3050)+(3300-3200)+(4300-3400) = 1050 bp
    # Swap roles! Make ALL unique reads short (L=200..300), so L=1050 (t2_ok) exceeds max_size (dead!)
    # while L=200 (t2_dead) survives, and put HUGE traffic on J2b=(3300,3400) (the dead path) and SMALL
    # traffic on J_dead=(3250,4200) (the surviving path) + SMALL A_p on J1b!
    reads += [
        # 1 unique read on J1b=(3100,3200) with R2 contiguous at 3220..3245 (L=145? make L=250: 3020..3100+100N+3200..3245, R2 3210..3370? no, keep R2 inside [3200,3250] so it's unambiguous!)
        record("uj1b_0", R1_FWD, 3020, "80M100N40M", 3205, ref=0, xs="+"),
        record("uj1b_0", R2_REV, 3205, "45M", 3020, ref=0, xs="+"),
        # 2 unique reads on J_surv=(3250,4200) (L=250)
        record("ujs_0", R1_FWD, 3205, "45M950N50M", 4350, ref=0, xs="+"),
        record("ujs_0", R2_REV, 4350, "50M", 3205, ref=0, xs="+"),
        record("ujs_1", R1_FWD, 3205, "45M950N50M", 4350, ref=0, xs="+"),
        record("ujs_1", R2_REV, 4350, "50M", 3205, ref=0, xs="+"),
    ]
    # 30 unique reads on J_dead=(3300,3400) (L=250) -> huge traffic on the path whose held length (1150) is dead!
    for k in range(30):
        reads += [
            record(f"ujd_{k}", R1_FWD, 3255, "45M100N50M", 3500, ref=0, xs="+"),
            record(f"ujd_{k}", R2_REV, 3500, "50M", 3255, ref=0, xs="+"),
        ]
    # Unique contained reads on chr2 U2 (3000..4400) so sibling placement has measured abundance > 0.
    for k in range(6):
        reads += [
            record(f"uu2_{k}", R1_FWD, 3200, "50M", 3400, ref=1),
            record(f"uu2_{k}", R2_REV, 3400, "50M", 3200, ref=1),
        ]

    # Held Record 0: chr1 (J1 observed A_p=0, J2 implied rho>0) vs chr2 U0 (floor-only, raw_bare=0)
    reads += [
        record("h_floor", R1_FWD, 1050, "50M100N50M", 1450, ref=0, xs="+", nh=2, hi=1),
        record("h_floor", R2_REV, 1450, "50M", 1050, ref=0, xs="+", nh=2, hi=1),
        record("h_floor", R1_FWD | SECONDARY, 1100, "50M", 1300, ref=1, nh=2, hi=2),
        record("h_floor", R2_REV | SECONDARY, 1300, "50M", 1100, ref=1, nh=2, hi=2),
    ]
    # Held Record 1: chr1 (J1 observed A_p=0, J2 implied rho>0) vs chr2 U1 (measured raw_bare>0)
    reads += [
        record("h_meas", R1_FWD, 1050, "50M100N50M", 1450, ref=0, xs="+", nh=2, hi=1),
        record("h_meas", R2_REV, 1450, "50M", 1050, ref=0, xs="+", nh=2, hi=1),
        record("h_meas", R1_FWD | SECONDARY, 2100, "50M", 2300, ref=1, nh=2, hi=2),
        record("h_meas", R2_REV | SECONDARY, 2300, "50M", 2100, ref=1, nh=2, hi=2),
    ]
    # Held Record 2: chr1 Locus 2 (J1b observed A_p>0; J_surv L=250 alive, J_dead L=1100 dead!) vs chr2 U2
    reads += [
        record("h_cap", R1_FWD, 3050, "50M100N40M", 4250, ref=0, xs="+", nh=2, hi=1),
        record("h_cap", R2_REV, 4250, "50M", 3050, ref=0, xs="+", nh=2, hi=1),
        record("h_cap", R1_FWD | SECONDARY, 3200, "50M", 3400, ref=1, nh=2, hi=2),
        record("h_cap", R2_REV | SECONDARY, 3400, "50M", 3200, ref=1, nh=2, hi=2),
    ]
    # Held Record 3: chr1 Locus 2 (J1b observed with POSITIVE A_p < rho_surv!) vs chr2 U0 (floor-only).
    # Because bare = log(A_p) is finite, the floor guard MUST NOT uncap placement 0 to rho_surv
    # (kills M4_guard_any_bare).
    reads += [
        record("h_pos_bare", R1_FWD, 3050, "50M100N40M", 4250, ref=0, xs="+", nh=2, hi=1),
        record("h_pos_bare", R2_REV, 4250, "50M", 3050, ref=0, xs="+", nh=2, hi=1),
        record("h_pos_bare", R1_FWD | SECONDARY, 1100, "50M", 1300, ref=1, nh=2, hi=2),
        record("h_pos_bare", R2_REV | SECONDARY, 1300, "50M", 1100, ref=1, nh=2, hi=2),
    ]

    bam = write_bam(tmp_path / "guard.bam", reads, {"chr1": GENOME, "chr2": GENOME})
    _s, strand_model, _b, payload = scan_and_buffer(
        bam, index, BamScanConfig(sj_strand_tag="XS", total_threads=1)
    )
    sj = build_sj_arrays(index)
    regions = RegionArrays.from_index(index)
    scores = score_held_fragments(
        payload,
        fl_models=payload_fl_models(payload),
        rna_sense_frac=strand_model.p_r1_sense,
        regions=regions,
        sj=sj,
    )

    d = payload.deferred.materialise()
    p_off = d.placement_offsets
    h_off = d.hypothesis_offsets
    assert p_off.size == 5  # 4 held records

    # Record 0 (h_floor): placement 0 (chr1, A_p=0, implied J2>0) MUST get positive score beside floor-only U0.
    r0_p0 = scores.score[h_off[p_off[0]] : h_off[p_off[0] + 1]]
    r0_p1 = scores.score[h_off[p_off[0] + 1] : h_off[p_off[1]]]
    assert float(r0_p0.max()) > 0.0 and float(r0_p1[0]) > 0.0

    # Record 1 (h_meas): sibling U1 has measured raw_bare > 0 -> chr1's A_p = 0 cap MUST hold (score == 0.0).
    r1_p0 = scores.score[h_off[p_off[1]] : h_off[p_off[1] + 1]]
    r1_p1 = scores.score[h_off[p_off[1] + 1] : h_off[p_off[2]]]
    np.testing.assert_array_equal(r1_p0, 0.0)
    assert float(r1_p1[0]) == pytest.approx(1.0, abs=1e-12)

    # Record 2 (h_cap): on chr1, J_dead is length-impossible (length_likelihood == 0) while J_surv survives.
    # Because dead paths are excluded from the A_p cap, J_surv receives the full min(rho_surv, A_p) rather than
    # being diluted by J_dead's 30-read traffic (kills M5_cap_over_dead).
    r2_p0_s, r2_p0_e = int(h_off[p_off[2]]), int(h_off[p_off[2] + 1])
    r2_p1_s = int(h_off[p_off[2] + 1])
    t = scores.terms
    ll_p0 = t.length_likelihood[r2_p0_s:r2_p0_e]
    alive_idx = np.flatnonzero(ll_p0 > 0.0)
    dead_idx = np.flatnonzero(ll_p0 == 0.0)
    assert alive_idx.size == 1 and dead_idx.size >= 1
    ai = int(alive_idx[0])
    a_p = float(t.placement_abundance[r2_p0_s + ai])
    rho_alive = float(t.density[r2_p0_s + ai])
    rho_dead_sum = float(t.density[r2_p0_s + dead_idx].sum())
    assert a_p > 0.0 and rho_dead_sum > 5.0 * a_p
    expected_prior_p0 = min(rho_alive, a_p)
    em_p0 = float(t.length_likelihood[r2_p0_s + ai] * t.strand[r2_p0_s + ai])
    em_p1 = float(t.length_likelihood[r2_p1_s] * t.strand[r2_p1_s])
    prior_p1 = float(t.placement_abundance[r2_p1_s])
    expected_p0_score = (expected_prior_p0 * em_p0) / (expected_prior_p0 * em_p0 + prior_p1 * em_p1)
    assert float(scores.score[r2_p0_s + ai]) == pytest.approx(expected_p0_score, rel=1e-9)

    # Record 3 (h_pos_bare): placement 0 has finite A_p > 0 strictly below rho_alive, beside floor-only U0.
    # The floor guard applies ONLY when bare == -inf (A_p == 0), so A_p MUST still cap placement 0 here
    # (kills M4_guard_any_bare).
    r3_p0_s = int(h_off[p_off[3]])
    r3_p1_s = int(h_off[p_off[3] + 1])
    assert rho_alive > a_p > 0.0
    em3_p0 = float(t.length_likelihood[r3_p0_s + ai] * t.strand[r3_p0_s + ai])
    em3_p1 = float(t.length_likelihood[r3_p1_s] * t.strand[r3_p1_s])
    prior3_p1 = float(t.placement_abundance[r3_p1_s])
    expected_r3_p0 = (a_p * em3_p0) / (a_p * em3_p0 + prior3_p1 * em3_p1)
    assert float(scores.score[r3_p0_s + ai]) == pytest.approx(expected_r3_p0, rel=1e-9)
