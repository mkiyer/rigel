"""``rigel.second_pass.score_held_fragments`` discriminates, on hand-built loci where the truth is known.

A locus with no depth scores every hypothesis uniformly, so every locus carries real depth and non-vacuity is
asserted directly. No threshold is tuned: the loci come in mirror pairs (the deep sj swapped, the crossed end of the
mate gap swapped, or the library's sense fraction flipped), so a moved winner isolates one term of the score. The
strand model is prior-only (``p_r1_sense = 0.5``; no read carries ``XS``), which holds the strand term constant across
each locus's spliced hypotheses so the other arms test the density and length terms alone. The fixture goes through
the scan, because driving ``FragmentResolver`` directly leaves ``t_strand_arr_`` empty and every implied strand reads
``NONE``.
"""

from __future__ import annotations

import numpy as np
import pytest
from _bam_builder import R1_FWD, R2_REV, record, write_bam
from _index_builder import build_index
from _length_models import payload_fl_models

from rigel.config import BamScanConfig
from rigel.pipeline import scan_and_buffer

GENOME = 30_000
M, N = 0, 3

#: The seven loci, containing two mirror pairs: 1/2 swap which sj is deep, and 4/6 swap which end of the
#: mate gap is crossed.
L1, L2, L3, L4, L5, L6, L7 = 1000, 4000, 7000, 10_000, 13_000, 16_000, 19_000

#: Depths. Fixture quantities, not algorithm constants: DEEP and SHALLOW are far enough apart to separate
#: and both are non-zero, so the gates test discrimination rather than elimination by zero.
DEEP, SHALLOW, CONTIGUOUS = 40, 4, 8

#: Ballast sets the length pmf and touches no locus. The models do not smooth the global anchor
#: (`_normalized`, not `_smooth_eb`), so ``global_pmf[L]`` is exactly 0 unless some deposited fragment had
#: that length, and every ∅ hypothesis here is 600 bp. Keeping the pmf's source apart from the loci stops a
#: length coincidence from doing the density term's work.
#:
#: ``(half, count)``, so ``L = 2 * half``. Mass at one length rescales every ``global_pmf`` entry by a
#: common factor, which cancels in a score normalised within a record, so the ballast sets length ratios
#: and disturbs nothing else. Arm 5's two lengths (300 and 500) are reachable by no locus (``_SHAPES``
#: gives 200/400/600), so its 3:1 ratio is a property of this table alone and cannot drift when a locus
#: is added.
BALLAST = ((100, 60), (150, 60), (200, 60), (250, 180), (300, 60))

#: The implied lengths. Arms 1–4 put a 400 bp gap in a 600 bp span; arm 5's introns are 300 and 100 bp.
L_WIDE, L_NARROW, L_GENOMIC = 200, 400, 600
L_ARM5_WIDE, L_ARM5_NARROW = 300, 500


def _gtf() -> str:
    rows = []
    for base, wide, narrow in ((L1, "A1", "B1"), (L2, "A2", "B2")):
        rows += [
            f'chr1\tt\texon\t{base + 1}\t{base + 600}\t.\t+\t.\tgene_id "g{wide}"; transcript_id "t{wide}";\n',
            f'chr1\tt\texon\t{base + 1001}\t{base + 1200}\t.\t+\t.\tgene_id "g{wide}"; transcript_id "t{wide}";\n',
            f'chr1\tt\texon\t{base + 1}\t{base + 700}\t.\t+\t.\tgene_id "g{narrow}"; transcript_id "t{narrow}";\n',
            f'chr1\tt\texon\t{base + 901}\t{base + 1200}\t.\t+\t.\tgene_id "g{narrow}"; transcript_id "t{narrow}";\n',
        ]
    # Loci 3, 4 and 6 have one isoform on purpose, so the intron's endpoints are adjacent region_bounds and
    # the intron spans exactly one region: the set of boundaries strictly between them is empty, and the
    # scorer must still give ∅ its evidence.
    for base, gene in ((L3, "C"), (L4, "D"), (L6, "G")):
        rows += [
            f'chr1\tt\texon\t{base + 1}\t{base + 600}\t.\t+\t.\tgene_id "g{gene}"; transcript_id "t{gene}";\n',
            f'chr1\tt\texon\t{base + 1001}\t{base + 1200}\t.\t+\t.\tgene_id "g{gene}"; transcript_id "t{gene}";\n',
        ]
    # Locus 5: two isoforms whose introns differ in width (300 vs 100), so their implied lengths are 300
    # and 500 — bins only the ballast fills. Both sj get the same depth, so only ``f`` can decide.
    rows += [
        f'chr1\tt\texon\t{L5 + 1}\t{L5 + 650}\t.\t+\t.\tgene_id "gE"; transcript_id "tE";\n',
        f'chr1\tt\texon\t{L5 + 951}\t{L5 + 1200}\t.\t+\t.\tgene_id "gE"; transcript_id "tE";\n',
        f'chr1\tt\texon\t{L5 + 1}\t{L5 + 700}\t.\t+\t.\tgene_id "gF"; transcript_id "tF";\n',
        f'chr1\tt\texon\t{L5 + 801}\t{L5 + 1200}\t.\t+\t.\tgene_id "gF"; transcript_id "tF";\n',
    ]
    # Locus 7: opposite-strand isoforms whose introns have the same width (200 bp), so the two
    # hypotheses tie on implied length and, given equal depth, on rho. Only the strand can separate
    # them. Their coordinates differ, so the two introns are not strand-coincident and the index is quiet.
    rows += [
        f'chr1\tt\texon\t{L7 + 1}\t{L7 + 600}\t.\t+\t.\tgene_id "gH"; transcript_id "tH";\n',
        f'chr1\tt\texon\t{L7 + 801}\t{L7 + 1200}\t.\t+\t.\tgene_id "gH"; transcript_id "tH";\n',
        f'chr1\tt\texon\t{L7 + 1}\t{L7 + 700}\t.\t-\t.\tgene_id "gI"; transcript_id "tI";\n',
        f'chr1\tt\texon\t{L7 + 901}\t{L7 + 1200}\t.\t-\t.\tgene_id "gI"; transcript_id "tI";\n',
    ]
    return "".join(rows)


#: Three block layouts, so the depth fragments span the same lengths the ballast does and no hypothesis
#: length is reachable only through one kind of evidence.
_SHAPES = ((100, 50, 50), (200, 100, 100), (300, 150, 150))


def _spliced(qname, donor, acceptor, k):
    """A fully-sequenced fragment observing ``(donor, acceptor)``. No mate gap, so it deposits."""
    a, b, c = _SHAPES[k % len(_SHAPES)]
    return [
        record(qname, R1_FWD, donor - a, [(M, a), (N, acceptor - donor), (M, b)], acceptor + b),
        record(qname, R2_REV, acceptor + b, [(M, c)], donor - a),
    ]


def _contiguous(qname, start, half):
    """A fully-sequenced unspliced fragment: it crosses every boundary strictly inside its span."""
    return [
        record(qname, R1_FWD, start, [(M, half)], start + half),
        record(qname, R2_REV, start + half, [(M, half)], start),
    ]


def _ambiguous(qname, base):
    """The held fragment: ``[base+500, base+600)`` and ``[base+1000, base+1100)``, gap unsequenced."""
    return [
        record(qname, R1_FWD, base + 500, [(M, 100)], base + 1000),
        record(qname, R2_REV, base + 1000, [(M, 100)], base + 500),
    ]


@pytest.fixture(scope="module")
def scored(tmp_path_factory):
    """Scan the fixture once and score its held fragments. Returns everything the gates read."""

    from rigel.calibration.region_arrays import RegionArrays
    from rigel.calibration.splice_graph import build_sj_arrays
    from rigel.second_pass import score_held_fragments

    base = tmp_path_factory.mktemp("second_pass_scoring")
    index = build_index(base, _gtf(), {"chr1": GENOME})

    reads = []
    for i, (half, count) in enumerate(BALLAST):
        for k in range(count):
            reads += _contiguous(f"ballast_{i}_{k}", 23_000 + (k % 20) * 100, half)

    # arms 1 and 2: the same locus twice, with the deep sj swapped
    for locus, deep_offset, shallow_offset in (
        (L1, (600, 1000), (700, 900)),
        (L2, (700, 900), (600, 1000)),
    ):
        for k in range(DEEP):
            reads += _spliced(
                f"deep_{locus}_{k}", locus + deep_offset[0], locus + deep_offset[1], k
            )
        for k in range(SHALLOW):
            reads += _spliced(
                f"shallow_{locus}_{k}", locus + shallow_offset[0], locus + shallow_offset[1], k
            )
        for k in range(CONTIGUOUS):
            reads += _contiguous(f"contig_{locus}_{k}", locus + 500, 300)
        reads += _ambiguous(f"ambig_{locus}", locus)

    # arm 3: ∅ is the truth — the gap is crossed contiguously DEEP and spliced only SHALLOW
    for k in range(DEEP):
        reads += _contiguous(f"contig_{L3}_{k}", L3 + 500, 300)
    for k in range(SHALLOW):
        reads += _spliced(f"spliced_{L3}_{k}", L3 + 600, L3 + 1000, k)
    reads += _ambiguous(f"ambig_{L3}", L3)

    # arm 4: the donor end of the gap is deeply crossed and the acceptor end never is. These fragments
    # span [L4+400, L4+800) — over the boundary at L4+600, and stopping well short of the one at L4+1000.
    for k in range(DEEP):
        reads += _contiguous(f"contig_{L4}_{k}", L4 + 400, 200)
    for k in range(SHALLOW):
        reads += _spliced(f"spliced_{L4}_{k}", L4 + 600, L4 + 1000, k)
    reads += _ambiguous(f"ambig_{L4}", L4)

    # arm 6: the mirror of arm 4, the acceptor end deeply crossed and the donor end never.
    # These span [L6+800, L6+1200), over the boundary at L6+1000 and starting well past the one at L6+600.
    for k in range(DEEP):
        reads += _contiguous(f"contig_{L6}_{k}", L6 + 800, 200)
    for k in range(SHALLOW):
        reads += _spliced(f"spliced_{L6}_{k}", L6 + 600, L6 + 1000, k)
    reads += _ambiguous(f"ambig_{L6}", L6)

    # arm 5: both sj at equal depth, the same k range, so the deposited length multiset and
    # therefore the deposited density are identical. Only the implied length differs.
    for k in range(DEEP):
        reads += _spliced(f"wide_{L5}_{k}", L5 + 650, L5 + 950, k)
        reads += _spliced(f"narrow_{L5}_{k}", L5 + 700, L5 + 800, k)
    reads += _ambiguous(f"ambig_{L5}", L5)

    # arm 7: two opposite-strand hypotheses, equal width and equal depth — only strand can separate them
    for k in range(DEEP):
        reads += _spliced(f"plus_{L7}_{k}", L7 + 600, L7 + 800, k)
        reads += _spliced(f"minus_{L7}_{k}", L7 + 700, L7 + 900, k)
    reads += _ambiguous(f"ambig_{L7}", L7)

    bam = write_bam(base / "fixture.bam", reads, {"chr1": GENOME})

    _stats, strand_model, _buffer, payload = scan_and_buffer(
        bam, index, BamScanConfig(sj_strand_tag="XS", total_threads=1)
    )
    regions = RegionArrays.from_index(index)
    sj = build_sj_arrays(index)
    # the laws over the payload's own pools, so the ballast alone sets the length ratios the gates read
    fl_models = payload_fl_models(payload)

    def rescore(rna_sense_frac: float):
        """Re-score the same payload at a different library sense fraction. Isolates the strand term
        exactly: nothing else in the score can move, because nothing else is a function of it."""
        return score_held_fragments(
            payload,
            fl_models=fl_models,
            rna_sense_frac=rna_sense_frac,
            regions=regions,
            sj=sj,
        )

    return payload, rescore(strand_model.p_r1_sense), rescore


def _shares(payload, result, base: int) -> dict[tuple, float]:
    """The held record at ``base`` as ``{implied introns: normalised score}``; ``()`` is ∅."""
    d = payload.deferred.materialise()
    matches = [i for i in range(d.n_fragments) if int(d.start[i]) == base + 500]
    assert len(matches) == 1, f"expected one held record at {base + 500}, got {matches}"
    i = matches[0]
    return {
        tuple(tuple(p) for p in d.hypothesis_introns_of(h).tolist()): float(result.score[h])
        for h in range(int(d.hypothesis_offsets[i]), int(d.hypothesis_offsets[i + 1]))
    }


def _terms(payload, result, base: int) -> dict[tuple, tuple]:
    """The same record's ``(L, f, strand)`` per hypothesis — everything except ``rho``."""
    d = payload.deferred.materialise()
    i = next(i for i in range(d.n_fragments) if int(d.start[i]) == base + 500)
    t = result.terms
    return {
        tuple(tuple(p) for p in d.hypothesis_introns_of(h).tolist()): (
            int(t.length[h]),
            float(t.length_likelihood[h]),
            float(t.strand[h]),
        )
        for h in range(int(d.hypothesis_offsets[i]), int(d.hypothesis_offsets[i + 1]))
    }


# ── arms 1 and 2: the deep sj wins, and the answer flips when the depth moves ────────────────


def test_the_sj_ids_the_scorer_reads_are_the_payload_axis_on_every_reference():
    """The scorer asks the kernel for sj ids, and the kernel answers in its own reference-local slots.
    The payload's axis is their concatenation, so every reference but the first needs its base added, and
    a fixture with one reference cannot tell a correct base from a missing one.

    So this builds two references whose sj blocks are both non-empty, and asserts the flat ids. It also
    pins the motif the lookup filters on: the observed one when the aligner wrote it, else the
    hypothesis's implied strand. The third fragment observes ``+`` while its hypothesis implies ``−`` at
    a junction annotated ``−``, so the rule decides between a match and a miss.

    Perturbations: dropping the base returns the second reference's junction as the first's slot;
    taking the implied strand over an observed one turns the third fragment's miss into a hit.
    """
    from types import SimpleNamespace

    from rigel.native import Accumulator as NativeAccumulator
    from rigel.second_pass import resolve_intron_lookups
    from rigel.types import Strand

    def accumulator(ref, bounds, offsets, right, strand):
        a = NativeAccumulator(
            region_bounds=np.asarray(bounds, np.int64),
            region_types=np.zeros(max(len(bounds) - 1, 0), np.uint8),
            max_length=1000,
            ref=ref,
        )
        a.set_sj(
            np.asarray(offsets, np.int32), np.asarray(right, np.int32), np.asarray(strand, np.int8)
        )
        return a

    # ref 0: bounds [0,100,200], one junction 0→100. ref 1: bounds [10,200,300,400], two junctions.
    accumulators = {
        0: accumulator(0, [0, 100, 200], [0, 1, 1, 1], [1], [int(Strand.POS)]),
        1: accumulator(
            1, [10, 200, 300, 400], [0, 1, 1, 2, 2], [1, 3], [int(Strand.POS), int(Strand.NEG)]
        ),
    }
    deferred = SimpleNamespace(
        ref=np.array([0, 1, 1], np.int64),
        # the third fragment observed a + motif; its hypothesis implies − at a − junction
        sj_strand=np.array([int(Strand.NONE), int(Strand.NONE), int(Strand.POS)], np.int64),
        hypothesis_offsets=np.array([0, 1, 2, 3], np.int64),
        hypothesis_sj_strand=np.array(
            [int(Strand.POS), int(Strand.POS), int(Strand.NEG)], np.int64
        ),
        hypothesis_intron_offsets=np.array([0, 1, 2, 3], np.int64),
        hypothesis_introns=np.array([0, 100, 10, 200, 300, 400], np.int64),
        n_fragments=3,
        n_placements=3,
        n_hypotheses=3,
    )
    payload = SimpleNamespace(
        deferred=deferred,
        region_bounds=np.array([0, 100, 200, 10, 200, 300, 400], np.int64),
        ref_region_bound_offsets=np.array([0, 3, 7], np.int64),
        ref_sj_offsets=np.array([0, 1, 3], np.int64),
    )

    sj_of, first_of, last_of = resolve_intron_lookups(payload, accumulators)
    assert sj_of.tolist() == [0, 1, -1], (
        "reference 1's junction is payload slot 1, not its ref-local 0, and the third fragment's "
        "observed + motif must not match a − junction"
    )
    # the distinguishing range comes back local to each reference, clamped to interior boundaries
    # ``1 .. len(region_bounds) - 2`` (the outer contig endpoints have no boundary traffic slot)
    assert first_of.tolist() == [1, 1, 2] and last_of.tolist() == [2, 2, 3]
    # not vacuous: the second reference's base is what makes the first two ids differ at all, and the
    # third fragment's junction is annotated: it is the motif that rejects it
    assert int(payload.ref_sj_offsets[1]) > 0
    heard_none = dict(deferred.__dict__)
    heard_none["sj_strand"] = np.array([int(Strand.NONE)] * 3, np.int64)
    with_none = resolve_intron_lookups(
        SimpleNamespace(**{**payload.__dict__, "deferred": SimpleNamespace(**heard_none)}),
        accumulators,
    )[0]
    assert with_none.tolist() == [0, 1, 2], "with no observed motif the implied strand must find it"


def test_the_strand_term_decides_when_rho_and_length_both_tie(scored):
    """Arm 7. Dropping the strand term entirely passes arms 1–6, because every locus there offers
    hypotheses of one strand and the term cancels. This locus offers two.

    ``tH`` (+) and ``tI`` (−) imply introns of the same width at different coordinates, observed by the
    same number of fragments, so implied length and density both tie and only the strand is left. Scored
    twice on one payload, at an R1-sense and an R1-antisense library: nothing but the strand term is a
    function of ``rna_sense_frac``, so a flipped winner isolates it exactly.

    The direction matters. ``rna_sense_frac`` is ``P(align_strand agrees | RNA)``, ≈ 0.01 on a dUTP
    library, so the hypothesis that disagrees with ``align_strand`` is the likely one; a scorer written as
    "agreement ⇒ multiply by ``rna_sense_frac``" is backwards.
    """
    payload, _default, rescore = scored
    plus, minus = ((L7 + 600, L7 + 800),), ((L7 + 700, L7 + 900),)
    sense = _shares(payload, rescore(0.99), L7)
    antisense = _shares(payload, rescore(0.01), L7)
    assert sense[plus] > sense[minus], (
        f"the held fragment aligned to +, and at rna_sense_frac=0.99 agreement is likely, so the + "
        f"hypothesis must win; got {sense}"
    )
    assert antisense[minus] > antisense[plus], (
        f"at rna_sense_frac=0.01 — a dUTP library, which is what real cfRNA is — DISAGREEMENT is the "
        f"likely case, so the − hypothesis must win; got {antisense}. An unmoved winner means the "
        f"strand term is not being used, and a winner that moved the other way means it is inverted."
    )

    # And ∅'s own term must be symmetric here. This locus offers candidates on both strands, so there is
    # no locus orientation for an unspliced molecule to be sense or antisense to, and a rule that picked
    # one anyway would make the answer depend on which annotation row was read first.
    d = payload.deferred.materialise()
    i = next(j for j in range(d.n_fragments) if int(d.start[j]) == L7 + 500)
    result = rescore(0.99)
    for h in range(int(d.hypothesis_offsets[i]), int(d.hypothesis_offsets[i + 1])):
        if len(d.hypothesis_introns_of(h)) == 0:
            assert float(result.terms.strand[h]) == 0.5, (
                f"at a both-strands locus the genomic candidate has no sense direction, so its strand term "
                f"must be 0.5 by symmetry; got {float(result.terms.strand[h])}"
            )


def test_the_deep_sj_takes_the_larger_share(scored):
    """Arm 1. Locus 1's wide intron carries ``DEEP`` observed sj fragments and its narrow rival
    ``SHALLOW``; the held fragment is compatible with both. The wide hypothesis must win.

    Both rivals have non-zero flux by construction, so this tests discrimination rather than
    elimination by zero, which is why ``SHALLOW`` is 4 rather than 0.
    """
    shares = _shares(scored[0], scored[1], L1)
    wide, narrow = ((1600, 2000),), ((1700, 1900),)
    assert shares[wide] > shares[narrow], (
        f"the DEEP sj must take the larger share; got wide={shares[wide]:.4f} "
        f"narrow={shares[narrow]:.4f}. The two differ only in how many fragments were observed "
        f"crossing them."
    )
    assert shares[wide] == max(shares.values()), f"the deep sj must be the winner; got {shares}"


def test_moving_the_depth_flips_the_answer(scored):
    """Arm 2, the mirror, and the reason no threshold is needed in this module.

    Locus 2 is locus 1's geometry with the deep sj moved to the narrow intron. Every implied length is
    unchanged, so ``f`` and the strand term are unchanged (the next test checks this), and a flipped winner
    isolates ``rho`` exactly.
    """
    first = _shares(scored[0], scored[1], L1)
    second = _shares(scored[0], scored[1], L2)
    wide1, narrow1 = ((1600, 2000),), ((1700, 1900),)
    wide2, narrow2 = ((4600, 5000),), ((4700, 4900),)
    assert first[wide1] > first[narrow1] and second[narrow2] > second[wide2], (
        f"moving the depth from the wide intron to the narrow one must flip the winner; got "
        f"locus1={first} locus2={second}"
    )


def test_the_two_arms_differ_only_in_rho(scored):
    """The mirror argument is a claim about the fixture, so it is checked: if ``f`` or the strand term
    differed between the two loci, a flipped winner would no longer isolate ``rho``."""
    first, second = _terms(scored[0], scored[1], L1), _terms(scored[0], scored[1], L2)
    pairs = ((((1600, 2000),), ((4600, 5000),)), (((1700, 1900),), ((4700, 4900),)), ((), ()))
    for a, b in pairs:
        assert first[a] == second[b], (
            f"hypothesis {a} at locus 1 has (L, f, strand) = {first[a]} but its mirror {b} at locus 2 "
            f"has {second[b]}. The two loci must differ in rho and in nothing else."
        )


# ── arm 3: the genomic path, when the gap is genuinely crossed ─────────────────────────────────────


def test_a_deeply_crossed_gap_is_won_by_the_genomic_hypothesis(scored):
    """Arm 3. Locus 3's gap is crossed contiguously by ``DEEP`` fully-sequenced fragments and spliced by only
    ``SHALLOW``, so the evidence says the molecule is genomic. Its intron spans exactly one region (one
    isoform, so the intron's endpoints are adjacent region_bounds), where an evidence set of the boundaries
    strictly inside the intron would be empty and hand ∅ a structural ``rho = 0``.

    The deposit rule settles the right set: a boundary is crossed iff it is strictly inside a segment, so
    the boundaries distinguishing ∅ from a path splicing ``[a, b)`` are those at region_bounds
    ``a <= c <= b``, endpoints included, and both endpoints are always region_bounds.
    """
    shares = _shares(scored[0], scored[1], L3)
    genomic, spliced = (), ((7600, 8000),)
    assert shares[genomic] > shares[spliced], (
        f"the gap is crossed contiguously {DEEP} times and spliced only {SHALLOW} times, so ∅ must take "
        f"the larger share; got genomic={shares[genomic]:.4f} spliced={shares[spliced]:.4f}. A "
        f"genomic share of exactly 0 means ∅'s contiguous-boundary evidence set was empty — D-6."
    )


@pytest.mark.parametrize("base,crossed_end", [(L4, "donor"), (L6, "acceptor")])
def test_the_genomic_hypothesis_needs_evidence_at_both_ends_of_the_gap(scored, base, crossed_end):
    """Arms 4 and 6: the genomic hypothesis needs evidence at both ends of the gap.

    Keeping only the donor boundary of the distinguishing set passes every other gate in this module,
    because at locus 3 both ends carry the same deep coverage. Loci 4 and 6 are a mirror pair: locus 4
    crosses only the donor boundary and locus 6 only the acceptor, so a rule that consults either end alone
    fails one of the two.

    A molecule that crosses the gap contiguously is present at both of its ends, so the scarcest object on
    the path bounds it (``min`` aggregation). With no fragment crossing one end there is no evidence for a
    contiguous crossing however deep the other side is, and ∅ must lose to the sj that has flux. That zero
    is correct: a hypothesis with no evidence is unselectable rather than floored.
    """
    shares = _shares(scored[0], scored[1], base)
    genomic, spliced = (), ((base + 600, base + 1000),)
    empty_end = base + 1000 if crossed_end == "donor" else base + 600
    assert shares[spliced] > shares[genomic], (
        f"nothing was ever observed crossing the {'acceptor' if crossed_end == 'donor' else 'donor'} "
        f"boundary at {empty_end}, so ∅ has no evidence for a contiguous crossing; got "
        f"genomic={shares[genomic]:.4f} spliced={shares[spliced]:.4f}. A winning ∅ means only ONE end "
        f"of the gap was consulted."
    )


def test_when_rho_ties_the_length_term_decides(scored):
    """Arm 5. Dropping the length term from the score entirely passes arms 1–4, because the density is
    decisive there. This locus removes the density from the contest.

    Both sj are observed by the same number of fragments over the same block layouts, so their deposited
    densities are identical, which is checked below. What differs is the implied length: 300 bp for
    the wide intron and 500 bp for the narrow one, and the ballast puts three times the mass at 500.
    Neither bin is reachable by any locus's depth fragments, so that 3:1 is structural rather than a
    count that happens to come out right. The narrow hypothesis must win, through the length term.
    """
    payload, result = scored[0], scored[1]
    shares = _shares(payload, result, L5)
    wide, narrow = ((L5 + 650, L5 + 950),), ((L5 + 700, L5 + 800),)
    d = payload.deferred.materialise()
    i = next(j for j in range(d.n_fragments) if int(d.start[j]) == L5 + 500)
    rho = {
        tuple(tuple(p) for p in d.hypothesis_introns_of(h).tolist()): float(result.terms.density[h])
        for h in range(int(d.hypothesis_offsets[i]), int(d.hypothesis_offsets[i + 1]))
    }
    assert rho[wide] == rho[narrow], (
        f"the two sj were built with identical depth and identical block layouts, so their "
        f"densities must be equal; got {rho[wide]!r} and {rho[narrow]!r}. Without that this gate is not "
        f"isolating the length term."
    )
    assert shares[narrow] > shares[wide], (
        f"rho ties, so the anchor's greater mass at L={L_ARM5_NARROW} than at L={L_ARM5_WIDE} must "
        f"decide it; got narrow={shares[narrow]:.4f} wide={shares[wide]:.4f}"
    )


# ── non-vacuity ────────────────────────────────────────────────────────────────────────────────────


def test_the_fixture_actually_decides_something(scored):
    """The trap this module exists to avoid: a shallow fixture scores every hypothesis uniformly, which
    is a green gate over a scorer that decided nothing. Uniformity is therefore a failure condition
    here, checked directly rather than argued for in the fixture's design."""
    payload, result = scored[0], scored[1]
    assert payload.deferred.n_fragments == 7, (
        f"the seven ambiguous fragments, and only those, must be held; got "
        f"{payload.deferred.n_fragments}"
    )
    # Arm 7's locus is expected to tie here: its two candidates differ only in strand, and this fixture
    # carries no strand information, so `p_r1_sense` is the neutral 0.5 and the strand term is 0.5 either
    # way. The arm 7 test breaks that tie by rescoring the same payload at 0.99 and at 0.01.
    assert result.n_undecided == 1, (
        f"{result.n_undecided} records had two or more candidates tied for the lead. Exactly one is "
        f"expected — arm 7's, which ties by construction at a neutral strand fraction. More than that "
        f"means a gate above is comparing equal numbers."
    )
    for base in (L1, L2, L3, L4, L5, L6):
        shares = _shares(payload, result, base)
        uniform = 1.0 / len(shares)
        assert max(shares.values()) > uniform, (
            f"the record at {base + 500} is uniform ({shares}); the evidence separated nothing"
        )
    assert payload.qc.dropped_too_long == 0 and payload.qc.dropped_empty == 0


def test_the_length_term_has_support_at_every_hypothesis_length(scored):
    """The length models do not smooth the global anchor, so ``global_pmf[L]`` is exactly zero
    unless a deposited fragment had that length — and a zero there would kill ∅ for a reason that has
    nothing to do with the density. That is what the ballast is for, and this checks it worked."""
    payload, result = scored[0], scored[1]
    for length in (L_WIDE, L_ARM5_WIDE, L_NARROW, L_ARM5_NARROW, L_GENOMIC):
        assert payload.deposited_lengths[length] > 0, (
            f"no deposited fragment has L = {length}, so the anchor has no mass there and every "
            f"hypothesis at that length scores 0 through f alone. Anchor support: "
            f"{np.nonzero(payload.deposited_lengths)[0].tolist()}"
        )
    assert np.all(result.terms.length_likelihood > 0.0), (
        "every hypothesis in this fixture must have positive length likelihood, or the gates above are "
        "measuring the length term's support rather than the density"
    )


def test_distinguishing_boundaries_clamps_to_interior_boundaries_and_never_reads_across_contigs():
    """``_distinguishing_boundaries`` must return only interior region-bound indices ``1 .. B - 2`` (as a half-open
    slice ``[first, last)`` inside ``[1, max(B - 1, 1)]``).

    ``boundary_unspliced_inv_length_sum`` stores only interior boundaries, indexed as ``base + b - 1``. Returning ``0``
    reads ``base - 1`` (the previous contig's last boundary, or index ``-1`` on contig 0); returning ``B - 1`` reads
    ``base + B - 2`` (the next contig's first boundary, or out-of-bounds ``IndexError`` on the last contig).
    """
    from types import SimpleNamespace

    from rigel.native import Accumulator as NativeAccumulator
    from rigel.second_pass import _distinguishing_boundaries, _HeldScorer
    from rigel.types import Strand

    # Direct boundary-helper edge cases: left edge, right edge, full contig, interior, single-region (0 interior).
    bounds = np.array([0, 100, 200, 300], dtype=np.int64)
    first, last = _distinguishing_boundaries(
        bounds,
        np.array([0, 200, 0, 100], dtype=np.int64),
        np.array([100, 300, 300, 200], dtype=np.int64),
    )
    assert first.tolist() == [1, 2, 1, 1]
    assert last.tolist() == [2, 3, 3, 3]

    # Single-region contig [0, 500]: no interior boundaries exist, so every distinguishing range must be empty.
    f_empty, l_empty = _distinguishing_boundaries(
        np.array([0, 500], dtype=np.int64),
        np.array([0], dtype=np.int64),
        np.array([500], dtype=np.int64),
    )
    assert f_empty.tolist() == [1] and l_empty.tolist() == [1]

    # End-to-end `_HeldScorer._gap_evidence` across two contigs with implied introns touching every outer contig endpoint:
    #   ref 0 bounds [0, 100, 200]       -> 1 interior boundary (pos 100), traffic 0.25
    #   ref 1 bounds [0, 100, 200, 300]  -> 2 interior boundaries (pos 100, 200), traffic [0.80, 0.90]
    def _acc(ref: int, b: list[int]) -> NativeAccumulator:
        a = NativeAccumulator(
            region_bounds=np.asarray(b, np.int64),
            region_types=np.zeros(len(b) - 1, np.uint8),
            max_length=1000,
            ref=ref,
        )
        a.set_sj(np.zeros(len(b) + 1, np.int32), np.zeros(0, np.int32), np.zeros(0, np.int8))
        return a

    # Four placements, each with 2 hypotheses (1 implied intron touching a contig edge, plus genomic ∅):
    #   p0: ref 0, implied (0, 100)   -> left edge of ref 0; must read 0.25 (NOT wrap to index -1 = 0.90)
    #   p1: ref 0, implied (100, 200) -> right edge of ref 0; must read 0.25 (NOT bleed into ref 1's 0.80)
    #   p2: ref 1, implied (0, 100)   -> left edge of ref 1; must read 0.80 (NOT bleed into ref 0's 0.25)
    #   p3: ref 1, implied (200, 300) -> right edge of ref 1; must read 0.90 (NOT raise IndexError)
    d = SimpleNamespace(
        ref=np.array([0, 0, 1, 1], dtype=np.int64),
        sj_strand=np.full(4, int(Strand.NONE), dtype=np.int64),
        hypothesis_offsets=np.array([0, 2, 4, 6, 8], dtype=np.int64),
        hypothesis_sj_strand=np.array([int(Strand.POS), int(Strand.NONE)] * 4, dtype=np.int64),
        hypothesis_intron_offsets=np.array([0, 1, 1, 2, 2, 3, 3, 4, 4], dtype=np.int64),
        hypothesis_introns=np.array([0, 100, 100, 200, 0, 100, 200, 300], dtype=np.int64),
        n_fragments=4,
        n_placements=4,
        n_hypotheses=8,
    )
    payload = SimpleNamespace(
        deferred=d,
        region_bounds=np.array([0, 100, 200, 0, 100, 200, 300], dtype=np.int64),
        ref_region_bound_offsets=np.array([0, 3, 7], dtype=np.int64),
        ref_boundary_offsets=np.array([0, 1, 3], dtype=np.int64),
        ref_sj_offsets=np.array([0, 0, 0], dtype=np.int64),
        sj_inv_length_sum=np.zeros(0, dtype=np.float64),
        boundary_unspliced_inv_length_sum=np.array([0.25, 0.80, 0.90], dtype=np.float64),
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
        accumulators={0: _acc(0, [0, 100, 200]), 1: _acc(1, [0, 100, 200, 300])},
    )
    implies = np.diff(d.hypothesis_intron_offsets) > 0
    placement = np.repeat(np.arange(4, dtype=np.int64), 2)
    density, shared = scorer._gap_evidence(d, implies, placement, d.hypothesis_intron_offsets)
    assert shared is None
    # Odd indices are the genomic ∅ hypotheses for p0..p3.
    np.testing.assert_allclose(density[1::2], [0.25, 0.25, 0.80, 0.90], rtol=0.0, atol=0.0)
