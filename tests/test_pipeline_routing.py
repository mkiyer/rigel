"""How the pipeline routes a fragment into EM units, and what it counts on the way.

A multimapper's EM unit carries transcript candidates only, spliced or not (synthetic nascent spans are ordinary
transcripts, and the gDNA candidate is appended per locus inside the EM), and an unspliced one carries a finite
per-unit gDNA log-likelihood; a multimapper's gDNA likelihood is the sum over the hits gDNA can explain, the places it
could have come from, never their mean and never over `NH`; the route counters are exclusive, so each unit is
counted once; and the `NM` penalty discriminates between a multimapper's hits when enabled and is exactly inert when
not.
"""

import math
from dataclasses import dataclass

import numpy as np
import pytest

from _em_harness import dense
from rigel.buffer import (
    FRAG_AMBIG_OPP_STRAND,
    FRAG_AMBIG_SAME_STRAND,
    FRAG_MULTIMAPPER,
    FRAG_UNAMBIG,
)
from rigel.splice import SpliceType
from rigel.config import EMConfig, FragmentScoringConfig, alpha_log_penalty
from rigel.estimator import AbundanceEstimator
from rigel.frag_length_model import FragmentLengthModel
from rigel.scoring import build_scorer, sequence_log_penalties
from rigel.routing import FragmentRouter
from rigel.stats import PipelineStats
from rigel.strand_model import StrandModel, StrandModels
from rigel.types import Strand


@dataclass
class _BF:
    t_inds: np.ndarray
    splice_type: int
    align_strand: int
    frag_lengths: np.ndarray | None
    exon_bp: np.ndarray
    intron_bp: np.ndarray
    read_length: int
    nm: int = 0
    clip: int = 0
    genomic_footprint: int = 200
    genomic_start: int = -1


#: A multimapper's hit's sequence prices at a typical library's mismatch rate, per mismatch and per clipped base.
MISMATCH_LP, CLIP_LP = sequence_log_penalties(0.002)


class _Chunk:
    """Columnar mock chunk: the ``size`` and ``to_scoring_arrays`` that ``FragmentRouter.route`` reads."""

    def __init__(self, bfs, fragment_classes, frag_ids):
        self._bfs = bfs
        n = len(bfs)

        # Per-fragment columnar arrays
        self.splice_type = np.array([bf.splice_type for bf in bfs], dtype=np.uint8)
        self.align_strand = np.array([bf.align_strand for bf in bfs], dtype=np.uint8)
        self.fragment_classes = np.array(fragment_classes, dtype=np.uint8)
        self.frag_id = np.array(frag_ids, dtype=np.int64)
        self.read_length = np.array([bf.read_length for bf in bfs], dtype=np.uint16)
        self.genomic_footprint = np.array([bf.genomic_footprint for bf in bfs], dtype=np.int32)
        self.genomic_start = np.array([bf.genomic_start for bf in bfs], dtype=np.int32)
        self.nm = np.array([bf.nm for bf in bfs], dtype=np.uint16)
        self.clip = np.array([bf.clip for bf in bfs], dtype=np.uint16)
        self.size = n

        # CSR transcript indices (variable-length per fragment)
        offsets = [0]
        flat_t = []
        flat_fl = []
        flat_exon = []
        for bf in bfs:
            n_cand = len(bf.t_inds)
            flat_t.extend(bf.t_inds)
            if bf.frag_lengths is not None:
                flat_fl.extend(bf.frag_lengths)
            else:
                flat_fl.extend([200] * n_cand)
            flat_exon.extend(bf.exon_bp)
            offsets.append(len(flat_t))

        self.t_offsets = np.array(offsets, dtype=np.int32)
        self.t_indices = np.array(flat_t, dtype=np.int32)
        self.frag_lengths = np.array(flat_fl, dtype=np.int32)
        self.exon_bp = np.array(flat_exon, dtype=np.uint16)
        # no mock fragment runs into an intron from an exon
        self.junction_mismatches = np.zeros(len(flat_t), dtype=np.uint16)

    def to_scoring_arrays(self):
        dtypes = dict(
            t_offsets=np.int32,
            t_indices=np.int32,
            frag_lengths=np.int32,
            exon_bp=np.uint16,
            junction_mismatches=np.uint16,
            splice_type=np.uint8,
            align_strand=np.uint8,
            fragment_classes=np.uint8,
            frag_id=np.int64,
            read_length=np.uint16,
            genomic_footprint=np.int32,
            genomic_start=np.int32,
            nm=np.uint16,
            clip=np.uint16,
        )
        return {k: np.ascontiguousarray(getattr(self, k), dtype=t) for k, t in dtypes.items()}


class _Buffer:
    def __init__(self, chunks):
        self._chunks = list(chunks)
        self.total_fragments = sum(ch.size for ch in self._chunks)

    def iter_chunks_consuming(self):
        while self._chunks:
            yield self._chunks.pop(0)


class _Index:
    def __init__(self, t_to_g, t_to_strand, g_to_strand):
        import pandas as pd

        self.t_to_g_arr = np.array(t_to_g, dtype=np.int64)
        self.t_to_strand_arr = np.array(t_to_strand, dtype=np.int8)
        self.num_transcripts = len(t_to_g)
        self.num_genes = len(g_to_strand)
        self.t_df = pd.DataFrame(
            {
                "t_id": [f"t{i}" for i in range(self.num_transcripts)],
                "ref": ["chr1"] * self.num_transcripts,
                "start": np.zeros(self.num_transcripts, dtype=np.int32),
                "end": np.full(self.num_transcripts, 10000, dtype=np.int32),
                "length": np.full(self.num_transcripts, 1000, dtype=np.int32),
                "is_single_exon": np.zeros(self.num_transcripts, dtype=bool),
                "is_synthetic": np.zeros(self.num_transcripts, dtype=bool),
            }
        )

    def build_exon_csr(self):
        n_t = self.num_transcripts
        offsets = np.zeros(n_t + 1, dtype=np.int32)
        empty = np.empty(0, dtype=np.int32)
        return offsets, empty, empty, empty


def _make_env(index):
    strand_models = StrandModels(exonic_spliced=StrandModel(pos_pos=20))
    # Only the size is needed here: an int, rather than a whole length-model container threaded
    # through several frames as an object.
    max_frag_size = 1000
    estimator = AbundanceEstimator(index.num_transcripts, em_config=EMConfig(seed=1))
    stats = PipelineStats()
    return strand_models, max_frag_size, estimator, stats


def _route_buffer(
    buffer,
    index,
    strand_models,
    max_frag_size,
    estimator,
    stats,
    log_every=1_000_000,
    *,
    overhang_log_penalty=FragmentScoringConfig().overhang_log_penalty,
    mismatch_log_penalty=MISMATCH_LP,
    clip_log_penalty=CLIP_LP,
    annotations=None,
    fl=None,
):
    """Build EM data from a buffer using the shipped scorer and FragmentRouter."""
    # Routing tests don't exercise FL scoring: pass unfinalized (empty) FL models so the scorer's
    # FL LUT is inert (_log_prob is None). A test that must see the length term passes ``fl``.
    empty_fl = fl if fl is not None else FragmentLengthModel(max_size=max_frag_size)
    scorer = build_scorer(
        strand_models,
        empty_fl,
        empty_fl,
        index,
        overhang_log_penalty=overhang_log_penalty,
        mismatch_log_penalty=mismatch_log_penalty,
        clip_log_penalty=clip_log_penalty,
    )
    builder = FragmentRouter(
        scorer,
        estimator,
        stats,
        index,
        annotations=annotations,
    )
    return builder.route(buffer, log_every)


def test_multimapper_spliced_annot_has_transcript_candidates_only():
    index = _Index(
        t_to_g=[0, 0],
        t_to_strand=[int(Strand.POS), int(Strand.POS)],
        g_to_strand=[int(Strand.POS)],
    )
    strand_models, max_frag_size, estimator, stats = _make_env(index)

    bfs = [
        _BF(
            t_inds=np.array([0], dtype=np.int32),
            splice_type=int(SpliceType.SPLICED_ANNOT),
            align_strand=int(Strand.POS),
            frag_lengths=np.array([200], dtype=np.int32),
            exon_bp=np.array([100], dtype=np.int16),
            intron_bp=np.array([0], dtype=np.int16),
            read_length=100,
        ),
        _BF(
            t_inds=np.array([1], dtype=np.int32),
            splice_type=int(SpliceType.SPLICED_ANNOT),
            align_strand=int(Strand.POS),
            frag_lengths=np.array([200], dtype=np.int32),
            exon_bp=np.array([100], dtype=np.int16),
            intron_bp=np.array([0], dtype=np.int16),
            read_length=100,
        ),
    ]
    chunk = _Chunk(
        bfs=bfs,
        fragment_classes=[FRAG_MULTIMAPPER, FRAG_MULTIMAPPER],
        frag_ids=[10, 10],
    )
    buffer = _Buffer([chunk])

    em = _route_buffer(
        buffer,
        index,
        strand_models,
        max_frag_size,
        estimator,
        stats,
        log_every=1_000_000,
    )

    assert em.n_units == 1
    assert stats.em_routed_multimapper_units == 1
    # Spliced multimappers: only transcript candidates
    assert np.all(em.t_indices < index.num_transcripts)


def test_multimapper_unspliced_has_transcript_candidates_only_and_a_gdna_log_lik():
    """An unspliced multimapper's unit carries transcript candidates only in the global CSR.

    Synthetic nascent spans are ordinary transcripts, so nothing is appended for them, and the
    gDNA candidate is appended per locus inside the locus EM. What the unit does carry is a finite
    per-unit gDNA log-likelihood.
    """
    index = _Index(
        t_to_g=[0, 0],
        t_to_strand=[int(Strand.POS), int(Strand.POS)],
        g_to_strand=[int(Strand.POS)],
    )
    strand_models, max_frag_size, estimator, stats = _make_env(index)

    bfs = [
        _BF(
            t_inds=np.array([0], dtype=np.int32),
            splice_type=int(SpliceType.UNSPLICED),
            align_strand=int(Strand.POS),
            frag_lengths=np.array([200], dtype=np.int32),
            exon_bp=np.array([90], dtype=np.int16),
            intron_bp=np.array([10], dtype=np.int16),
            read_length=100,
        ),
        _BF(
            t_inds=np.array([1], dtype=np.int32),
            splice_type=int(SpliceType.UNSPLICED),
            align_strand=int(Strand.POS),
            frag_lengths=np.array([200], dtype=np.int32),
            exon_bp=np.array([95], dtype=np.int16),
            intron_bp=np.array([5], dtype=np.int16),
            read_length=100,
        ),
    ]
    chunk = _Chunk(
        bfs=bfs,
        fragment_classes=[FRAG_MULTIMAPPER, FRAG_MULTIMAPPER],
        frag_ids=[11, 11],
    )
    buffer = _Buffer([chunk])

    em = _route_buffer(
        buffer,
        index,
        strand_models,
        max_frag_size,
        estimator,
        stats,
        log_every=1_000_000,
    )

    assert em.n_units == 1
    assert stats.em_routed_multimapper_units == 1
    # All candidates are transcript-level (nothing is appended for synthetic spans)
    assert np.all(em.t_indices < index.num_transcripts)
    # gDNA candidates not in global CSR (added per-locus)
    # gDNA log-likelihood is pre-computed per unit for unspliced
    assert em.gdna_log_liks[0] > -np.inf


def test_route_counters_are_exclusive_per_unit():
    index = _Index(
        t_to_g=[0, 0, 1],
        t_to_strand=[int(Strand.POS), int(Strand.POS), int(Strand.NEG)],
        g_to_strand=[int(Strand.POS), int(Strand.NEG)],
    )
    strand_models, max_frag_size, estimator, stats = _make_env(index)

    bfs = [
        # Deterministic unique: FRAG_UNAMBIG + SPLICED_ANNOT
        _BF(
            np.array([0], dtype=np.int32),
            int(SpliceType.SPLICED_ANNOT),
            int(Strand.POS),
            np.array([200], dtype=np.int32),
            np.array([100], dtype=np.int16),
            np.array([0], dtype=np.int16),
            100,
        ),
        # Unique routed to EM: FRAG_UNAMBIG + UNSPLICED
        _BF(
            np.array([0], dtype=np.int32),
            int(SpliceType.UNSPLICED),
            int(Strand.POS),
            np.array([200], dtype=np.int32),
            np.array([100], dtype=np.int16),
            np.array([0], dtype=np.int16),
            100,
        ),
        # Isoform ambiguous
        _BF(
            np.array([0, 1], dtype=np.int32),
            int(SpliceType.UNSPLICED),
            int(Strand.POS),
            np.array([200, 200], dtype=np.int32),
            np.array([95, 90], dtype=np.int16),
            np.array([5, 10], dtype=np.int16),
            100,
        ),
        # Gene ambiguous
        _BF(
            np.array([0, 2], dtype=np.int32),
            int(SpliceType.UNSPLICED),
            int(Strand.POS),
            np.array([200, 200], dtype=np.int32),
            np.array([90, 85], dtype=np.int16),
            np.array([10, 15], dtype=np.int16),
            100,
        ),
        # Multimapper group (2 hits, same frag_id)
        _BF(
            np.array([0], dtype=np.int32),
            int(SpliceType.UNSPLICED),
            int(Strand.POS),
            np.array([200], dtype=np.int32),
            np.array([95], dtype=np.int16),
            np.array([5], dtype=np.int16),
            100,
        ),
        _BF(
            np.array([2], dtype=np.int32),
            int(SpliceType.UNSPLICED),
            int(Strand.POS),
            np.array([200], dtype=np.int32),
            np.array([90], dtype=np.int16),
            np.array([10], dtype=np.int16),
            100,
        ),
    ]

    chunk = _Chunk(
        bfs=bfs,
        fragment_classes=[
            FRAG_UNAMBIG,
            FRAG_UNAMBIG,
            FRAG_AMBIG_SAME_STRAND,
            FRAG_AMBIG_OPP_STRAND,
            FRAG_MULTIMAPPER,
            FRAG_MULTIMAPPER,
        ],
        frag_ids=[1, 2, 3, 4, 5, 5],
    )
    buffer = _Buffer([chunk])

    em = _route_buffer(
        buffer,
        index,
        strand_models,
        max_frag_size,
        estimator,
        stats,
        log_every=1_000_000,
    )

    assert stats.deterministic_unambig_units == 1
    assert stats.em_routed_unambig_units == 1
    assert stats.em_routed_ambig_same_strand_units == 1
    assert stats.em_routed_ambig_opp_strand_units == 1
    assert stats.em_routed_multimapper_units == 1

    total_units = (
        stats.deterministic_unambig_units
        + stats.em_routed_unambig_units
        + stats.em_routed_ambig_same_strand_units
        + stats.em_routed_ambig_opp_strand_units
        + stats.em_routed_multimapper_units
    )
    assert total_units == 5
    assert em.n_units == 4


def test_nm_penalty_discriminates_multimapper_hits():
    """A multimapper's hits with different NM → each mismatch costs its price, log[ε / (3(1 − ε))].

    Hit A: maps to t0 with NM=0 (perfect match)
    Hit B: maps to t1 with NM=1, one mismatch, within the pruning bound (two would be past it)
    Both have identical geometry (oh=0), strand, fragment length.
    The NM penalty should make t0 score significantly higher than t1.
    """
    index = _Index(
        t_to_g=[0, 1],
        t_to_strand=[int(Strand.POS), int(Strand.POS)],
        g_to_strand=[int(Strand.POS), int(Strand.POS)],
    )
    strand_models, max_frag_size, estimator, stats = _make_env(index)

    # Hit A: maps to t0 with NM=0
    bf_a = _BF(
        t_inds=np.array([0], dtype=np.int32),
        splice_type=int(SpliceType.UNSPLICED),
        align_strand=int(Strand.POS),
        frag_lengths=np.array([200], dtype=np.int32),
        exon_bp=np.array([100], dtype=np.int16),
        intron_bp=np.array([0], dtype=np.int16),
        read_length=100,
        nm=0,
    )
    # Hit B: maps to t1 with NM=1
    bf_b = _BF(
        t_inds=np.array([1], dtype=np.int32),
        splice_type=int(SpliceType.UNSPLICED),
        align_strand=int(Strand.POS),
        frag_lengths=np.array([200], dtype=np.int32),
        exon_bp=np.array([100], dtype=np.int16),
        intron_bp=np.array([0], dtype=np.int16),
        read_length=100,
        nm=1,
    )

    chunk = _Chunk(
        bfs=[bf_a, bf_b],
        fragment_classes=[FRAG_MULTIMAPPER, FRAG_MULTIMAPPER],
        frag_ids=[1, 1],
    )
    buffer = _Buffer([chunk])

    em = _route_buffer(
        buffer,
        index,
        strand_models,
        max_frag_size,
        estimator,
        stats,
        log_every=1_000_000,
    )

    assert em.n_units == 1
    # Both transcripts should be candidates
    annotated_t = em.t_indices
    annotated_ll = dense(em.log_liks)
    assert len(annotated_t) == 2
    # t0 (NM=0) should have higher log-lik than t1 (NM=1)
    t0_idx = np.where(annotated_t == 0)[0][0]
    t1_idx = np.where(annotated_t == 1)[0][0]
    # one mismatch at the price for ε = 0.002, −7.3 nats
    assert annotated_ll[t0_idx] > annotated_ll[t1_idx]
    assert annotated_ll[t0_idx] - annotated_ll[t1_idx] == pytest.approx(-MISMATCH_LP, abs=0.01)


def test_a_one_hit_fragment_reads_no_sequence():
    """One hit's mismatches and clipped bases are common to all its candidates and cancel: two fragments that differ
    only in their hit's NM and soft clips score identically, the gDNA term included, at the shipped prices."""
    index = _Index(
        t_to_g=[0],
        t_to_strand=[int(Strand.POS)],
        g_to_strand=[int(Strand.POS)],
    )
    strand_models, max_frag_size, _, _ = _make_env(index)

    def routed(nm, clip):
        bf = _BF(
            t_inds=np.array([0], dtype=np.int32),
            splice_type=int(SpliceType.UNSPLICED),
            align_strand=int(Strand.POS),
            frag_lengths=np.array([200], dtype=np.int32),
            exon_bp=np.array([100], dtype=np.int16),
            intron_bp=np.array([0], dtype=np.int16),
            read_length=100,
            nm=nm,
            clip=clip,
        )
        _, _, estimator, stats = _make_env(index)
        chunk = _Chunk(bfs=[bf], fragment_classes=[FRAG_UNAMBIG], frag_ids=[1])
        return _route_buffer(
            _Buffer([chunk]), index, strand_models, max_frag_size, estimator, stats
        )

    clean, dirty = routed(0, 0), routed(5, 7)
    assert dense(clean.log_liks).tolist() == dense(dirty.log_liks).tolist()
    assert clean.gdna_log_liks.tolist() == dirty.gdna_log_liks.tolist()


# ── `--overhang-alpha 0` is a hard gate, not a NaN ─────────────────────────────────────────────────


def _overhang_pair(fragment_class):
    """One fragment with two candidates that differ only in overhang: t0 holds the whole read in its exon
    (overhang 0), t1 leaves 10 bp outside (overhang 10). A multimapper carries them as two hits."""
    if fragment_class == FRAG_MULTIMAPPER:
        bfs = [
            _BF(
                t_inds=np.array([t], dtype=np.int32),
                splice_type=int(SpliceType.UNSPLICED),
                align_strand=int(Strand.POS),
                frag_lengths=np.array([200], dtype=np.int32),
                exon_bp=np.array([ebp], dtype=np.int16),
                intron_bp=np.array([0], dtype=np.int16),
                read_length=100,
            )
            for t, ebp in ((0, 100), (1, 90))
        ]
        return _Chunk(bfs=bfs, fragment_classes=[FRAG_MULTIMAPPER] * 2, frag_ids=[1, 1])
    bf = _BF(
        t_inds=np.array([0, 1], dtype=np.int32),
        splice_type=int(SpliceType.UNSPLICED),
        align_strand=int(Strand.POS),
        frag_lengths=np.array([200, 200], dtype=np.int32),
        exon_bp=np.array([100, 90], dtype=np.int16),
        intron_bp=np.array([0, 0], dtype=np.int16),
        read_length=100,
    )
    return _Chunk(bfs=[bf], fragment_classes=[fragment_class], frag_ids=[1])


@pytest.mark.parametrize(
    "fragment_class",
    [FRAG_AMBIG_SAME_STRAND, FRAG_MULTIMAPPER],
    ids=["one-alignment", "multimapper"],
)
def test_an_overhang_alpha_of_zero_gates_overhang_and_scores_the_rest(fragment_class):
    """`--overhang-alpha 0` is a hard gate: a candidate with any overhang is excluded and a candidate with none is
    scored as under any other alpha. The penalty is ``log 0 = -inf``, and ``0 * -inf`` is NaN, which every prune
    test rejects, so an unguarded scorer would drop every candidate and silently quantify almost nothing. Both
    scoring paths carry the term."""
    index = _Index(
        t_to_g=[0, 0],
        t_to_strand=[int(Strand.POS), int(Strand.POS)],
        g_to_strand=[int(Strand.POS)],
    )
    strand_models, max_frag_size, estimator, stats = _make_env(index)
    em = _route_buffer(
        _Buffer([_overhang_pair(fragment_class)]),
        index,
        strand_models,
        max_frag_size,
        estimator,
        stats,
        overhang_log_penalty=alpha_log_penalty(0.0),
    )
    assert em.n_units == 1
    assert list(em.t_indices) == [0]
    assert np.all(np.isfinite(dense(em.log_liks)))

    # the gate costs nothing where nothing overhangs: t0's likelihood equals its score at the default alpha
    _, _, default_estimator, default_stats = _make_env(index)
    default = _route_buffer(
        _Buffer([_overhang_pair(fragment_class)]),
        index,
        strand_models,
        max_frag_size,
        default_estimator,
        default_stats,
    )
    t0 = list(default.t_indices).index(0)
    assert dense(em.log_liks)[0] == dense(default.log_liks)[t0]


def test_a_hard_gate_drops_a_deterministic_fragment_as_it_drops_an_em_routed_one():
    """At alpha 0 an overhang excludes a candidate outright. A fragment whose only candidate fails the gate is dropped
    and counted as gated whatever its routing: the deterministic path, which assigns an unambiguous annotated-spliced
    fragment without scoring it, reads the overhang too, so the same fragment is never kept when deterministic and
    dropped when EM-routed."""
    index = _Index(
        t_to_g=[0],
        t_to_strand=[int(Strand.POS)],
        g_to_strand=[int(Strand.POS)],
    )
    strand_models, max_frag_size, estimator, stats = _make_env(index)
    bf = _BF(
        t_inds=np.array([0], dtype=np.int32),
        splice_type=int(SpliceType.SPLICED_ANNOT),
        align_strand=int(Strand.POS),
        frag_lengths=np.array([200], dtype=np.int32),
        exon_bp=np.array([90], dtype=np.int16),
        intron_bp=np.array([0], dtype=np.int16),
        read_length=100,
    )
    chunk = _Chunk(bfs=[bf], fragment_classes=[FRAG_UNAMBIG], frag_ids=[1])
    _route_buffer(
        _Buffer([chunk]),
        index,
        strand_models,
        max_frag_size,
        estimator,
        stats,
        overhang_log_penalty=alpha_log_penalty(0.0),
    )
    assert stats.deterministic_unambig_units == 0
    assert stats.n_gated_out == 1

    # the same fragment at the default alpha is assigned deterministically, so the gate is what dropped it
    _, _, default_estimator, default_stats = _make_env(index)
    _route_buffer(
        _Buffer([chunk]), index, strand_models, max_frag_size, default_estimator, default_stats
    )
    assert default_stats.deterministic_unambig_units == 1
    assert default_stats.n_gated_out == 0


@pytest.mark.parametrize(
    "strand_model",
    [StrandModel(pos_pos=20), StrandModel(pos_neg=20), StrandModel()],
    ids=["r1_sense", "r1_antisense", "no_observations"],
)
@pytest.mark.parametrize("align_strand", [Strand.POS, Strand.NEG], ids=["same", "opposite"])
def test_a_fragment_takes_the_same_antisense_column_on_every_route(strand_model, align_strand):
    """A unique spliced fragment, counted directly, and the same fragment routed to the EM take the sense or antisense
    column by one rule at every library, including the uninformative ½ of a library with no spliced observations."""
    index = _Index(
        t_to_g=[0, 1],
        t_to_strand=[int(Strand.POS), int(Strand.POS)],
        g_to_strand=[int(Strand.POS), int(Strand.POS)],
    )

    def bf(t_inds):
        n = len(t_inds)
        return _BF(
            t_inds=np.array(t_inds, dtype=np.int32),
            splice_type=int(SpliceType.SPLICED_ANNOT),
            align_strand=int(align_strand),
            frag_lengths=np.full(n, 200, dtype=np.int32),
            exon_bp=np.full(n, 100, dtype=np.int16),
            intron_bp=np.zeros(n, dtype=np.int16),
            read_length=100,
        )

    strand_models = StrandModels(exonic_spliced=strand_model)
    _, max_frag_size, estimator, stats = _make_env(index)
    em = _route_buffer(
        _Buffer(
            [
                _Chunk(bfs=[bf([0])], fragment_classes=[FRAG_UNAMBIG], frag_ids=[1]),
                _Chunk(bfs=[bf([0, 1])], fragment_classes=[FRAG_AMBIG_SAME_STRAND], frag_ids=[2]),
            ]
        ),
        index,
        strand_models,
        max_frag_size,
        estimator,
        stats,
    )
    assert stats.deterministic_unambig_units == 1 and em.n_units == 1
    (direct_col,) = np.flatnonzero(estimator.unambig_counts[0])
    (em_col,) = em.count_cols[em.t_indices == 0]
    assert direct_col == em_col


def _gated_chunk(route):
    """One fragment every candidate of which overhangs its exons by 10 bp, so an overhang alpha of 0 gates it, on the
    route named: assigned deterministically (unambiguous and spliced), EM-routed, or a multimapper's two hits."""

    def bf(t_inds, splice_type):
        n = len(t_inds)
        return _BF(
            t_inds=np.array(t_inds, dtype=np.int32),
            splice_type=int(splice_type),
            align_strand=int(Strand.POS),
            frag_lengths=np.full(n, 200, dtype=np.int32),
            exon_bp=np.full(n, 90, dtype=np.int16),
            intron_bp=np.zeros(n, dtype=np.int16),
            read_length=100,
        )

    if route == "deterministic":
        return _Chunk(
            bfs=[bf([0], SpliceType.SPLICED_ANNOT)], fragment_classes=[FRAG_UNAMBIG], frag_ids=[1]
        )
    if route == "em":
        return _Chunk(
            bfs=[bf([0, 1], SpliceType.UNSPLICED)],
            fragment_classes=[FRAG_AMBIG_SAME_STRAND],
            frag_ids=[1],
        )
    return _Chunk(
        bfs=[bf([0], SpliceType.UNSPLICED), bf([1], SpliceType.UNSPLICED)],
        fragment_classes=[FRAG_MULTIMAPPER] * 2,
        frag_ids=[1, 1],
    )


@pytest.mark.parametrize(
    "route, fragment_class",
    [
        ("deterministic", FRAG_UNAMBIG),
        ("em", FRAG_AMBIG_SAME_STRAND),
        ("multimapper", FRAG_MULTIMAPPER),
    ],
)
def test_a_gated_fragment_is_annotated_unresolved(route, fragment_class):
    """A fragment a hard gate drops reaches no pool, and the annotated BAM shows it: its row is unresolved (ZF 0) with
    its class, and placed at none of its hits. Without a row the annotation pass would take it for the intergenic fast
    path and stamp it gDNA."""
    from rigel.annotate import AF_UNRESOLVED, AnnotationTable

    index = _Index(
        t_to_g=[0, 0],
        t_to_strand=[int(Strand.POS), int(Strand.POS)],
        g_to_strand=[int(Strand.POS)],
    )
    strand_models, max_frag_size, estimator, stats = _make_env(index)
    annotations = AnnotationTable.create(capacity=4)
    _route_buffer(
        _Buffer([_gated_chunk(route)]),
        index,
        strand_models,
        max_frag_size,
        estimator,
        stats,
        overhang_log_penalty=alpha_log_penalty(0.0),
        annotations=annotations,
    )
    assert stats.n_gated_out == 1
    assert annotations.size == 1
    row = (
        annotations.frag_ids[0],
        annotations.best_tid[0],
        annotations.tx_flags[0],
        annotations.frag_class[0],
        annotations.hit[0],
    )
    assert row == (1, -1, AF_UNRESOLVED, fragment_class, -1)


# ── which fragments may be gDNA: one rule, by alignment ───────────────────────────────────────────
#
# gDNA can explain an alignment it can produce: an unspliced one, and an implicit one (an unspliced pair whose
# mate gap could hold an annotated intron, where the gap is unobserved and only the fragment length distinguishes the
# readings). A multimapper can be gDNA if any of its alignments can, and its gDNA term is the sum over those
# alignments.
# gDNA's term is the unspliced term at the footprint whatever the label, and gDNA then competes exactly as an
# RNA candidate does: it is pruned when its likelihood falls more than -log(pruning_min_posterior) below the
# unit's best RNA candidate. No length rule of its own: a footprint the length law cannot produce is pruned.


def _one_unit(bfs, fragment_classes, frag_ids, fl=None):
    index = _Index(
        t_to_g=[0, 0, 0],
        t_to_strand=[int(Strand.POS)] * 3,
        g_to_strand=[int(Strand.POS)],
    )
    strand_models, max_frag_size, estimator, stats = _make_env(index)
    em = _route_buffer(
        _Buffer([_Chunk(bfs=bfs, fragment_classes=fragment_classes, frag_ids=frag_ids)]),
        index,
        strand_models,
        max_frag_size,
        estimator,
        stats,
        fl=fl,
    )
    assert em.n_units == 1
    return em, max_frag_size


def _hit(splice_type, footprint, t=0, nm=0):
    """One hit on transcript ``t``, at a place of its own: a multimapper's hits on distinct transcripts are distinct
    places."""
    return _BF(
        t_inds=np.array([t], dtype=np.int32),
        splice_type=int(splice_type),
        align_strand=int(Strand.POS),
        frag_lengths=np.array([200], dtype=np.int32),
        exon_bp=np.array([100], dtype=np.int16),
        intron_bp=np.array([0], dtype=np.int16),
        read_length=100,
        nm=nm,
        genomic_footprint=footprint,
        genomic_start=1000 + 10_000 * t,
    )


def _unspliced_term(footprint, nm=0, fl=None):
    """One place's gDNA term: the law at the footprint and ½, read off a unique unspliced fragment (one hit, whose
    sequence is common to its candidates and not read), and the hit's mismatches at a multimapper's price."""
    em, _ = _one_unit([_hit(SpliceType.UNSPLICED, footprint)], [FRAG_UNAMBIG], [1], fl=fl)
    return float(em.gdna_log_liks[0]) + nm * MISMATCH_LP


def _live_fl():
    """A length law that varies with length on [50, 500] and has no mass beyond."""
    pmf = np.zeros(1001)
    pmf[50:501] = np.linspace(1.0, 2.0, 451)
    return FragmentLengthModel.from_pmf(pmf, 1000)


def test_a_sequenced_junction_is_rna_only():
    em, _ = _one_unit([_hit(SpliceType.SPLICED_ANNOT, 300)], [FRAG_AMBIG_SAME_STRAND], [1])
    assert em.gdna_excluded[0]
    assert em.gdna_log_liks[0] == -np.inf


def test_a_multimapper_with_one_unspliced_alignment_is_a_gdna_candidate():
    """One spliced alignment does not remove gDNA from the group: the unspliced alignment is a place
    gDNA could have come from, and the gDNA term is taken over the eligible alignments alone."""
    em, _ = _one_unit(
        [_hit(SpliceType.SPLICED_ANNOT, 300, t=0), _hit(SpliceType.UNSPLICED, 250, t=1)],
        [FRAG_MULTIMAPPER] * 2,
        [7, 7],
    )
    assert not em.gdna_excluded[0]
    assert float(em.gdna_log_liks[0]) == _unspliced_term(250)


def test_a_multimapper_of_implicit_and_unspliced_alignments_is_a_gdna_candidate():
    em, _ = _one_unit(
        [_hit(SpliceType.SPLICED_IMPLICIT, 400, t=0), _hit(SpliceType.UNSPLICED, 400, t=1)],
        [FRAG_MULTIMAPPER] * 2,
        [8, 8],
    )
    assert not em.gdna_excluded[0]
    # two places gDNA can explain, at one term each: the sum is twice one place's
    assert float(em.gdna_log_liks[0]) == pytest.approx(_unspliced_term(400) + math.log(2), abs=1e-5)


@pytest.mark.parametrize("splice_type", [SpliceType.UNSPLICED, SpliceType.SPLICED_IMPLICIT])
def test_the_gdna_term_is_the_unspliced_term_at_the_footprint_whatever_the_label(splice_type):
    fl = _live_fl()
    assert _unspliced_term(250, fl=fl) != _unspliced_term(300, fl=fl)  # the law is live
    em, _ = _one_unit([_hit(splice_type, 300)], [FRAG_UNAMBIG], [1], fl=fl)
    assert float(em.gdna_log_liks[0]) == pytest.approx(fl._log_prob[300] + math.log(0.5), abs=1e-5)


def test_a_multimappers_gdna_term_excludes_its_spliced_hit_and_keeps_its_type():
    fl = _live_fl()
    em, _ = _one_unit(
        [_hit(SpliceType.SPLICED_ANNOT, 400, t=0), _hit(SpliceType.UNSPLICED, 250, t=1, nm=1)],
        [FRAG_MULTIMAPPER] * 2,
        [7, 7],
        fl=fl,
    )
    assert float(em.gdna_log_liks[0]) == pytest.approx(_unspliced_term(250, nm=1, fl=fl), abs=1e-5)
    assert int(em.count_cols[0] // 2) == int(SpliceType.SPLICED_ANNOT)
    assert int(em.count_cols[1] // 2) == int(SpliceType.UNSPLICED)


def test_a_multimappers_gdna_term_is_the_sum_of_its_eligible_hits_terms():
    fl = _live_fl()
    a = _unspliced_term(300, nm=0, fl=fl)
    b = _unspliced_term(300, nm=1, fl=fl)
    em, _ = _one_unit(
        [
            _hit(SpliceType.SPLICED_IMPLICIT, 300, t=0),
            _hit(SpliceType.UNSPLICED, 300, t=1, nm=1),
        ],
        [FRAG_MULTIMAPPER] * 2,
        [8, 8],
        fl=fl,
    )
    assert float(em.gdna_log_liks[0]) == pytest.approx(np.logaddexp(a, b), abs=1e-5)


def _geometric_fl():
    """A law whose mass falls geometrically with length, so a footprint moves gDNA's term by whole nats."""
    pmf = np.zeros(1001)
    lengths = np.arange(50, 1001)
    pmf[50:] = np.exp(-lengths / 20.0)
    return FragmentLengthModel.from_pmf(pmf, 1000)


@pytest.mark.parametrize("splice_type", [SpliceType.UNSPLICED, SpliceType.SPLICED_IMPLICIT])
def test_gdna_is_pruned_exactly_as_an_rna_candidate_is(splice_type):
    """The unit's RNA candidate reads its own length (200); gDNA reads the footprint. gDNA stays a candidate
    iff its term is within -log(1e-4) of the best RNA candidate's, and that bound — not a length — decides:
    both outcomes occur across the footprints, and each matches the bound computed from the two terms."""
    fl = _geometric_fl()
    delta = -math.log(1e-4)
    kept, pruned = 0, 0
    for footprint in range(200, 700, 7):
        em, _ = _one_unit([_hit(splice_type, footprint)], [FRAG_UNAMBIG], [1], fl=fl)
        best_rna = float(np.max(dense(em.log_liks)))
        gdna_term = fl._log_prob[footprint] + math.log(0.5)
        competes = best_rna - gdna_term <= delta
        assert bool(em.gdna_excluded[0]) == (not competes), footprint
        if competes:
            kept += 1
            assert float(em.gdna_log_liks[0]) == pytest.approx(gdna_term, abs=1e-5)
        else:
            pruned += 1
            assert em.gdna_log_liks[0] == -np.inf
            # excluded from gDNA and still its own splice type: the exclusion is not a splice
            assert int(em.count_cols[0] // 2) == int(splice_type)
    assert kept and pruned


def test_an_implicit_splice_whose_footprint_the_law_cannot_produce_is_pruned():
    """Its footprint spans the annotated intron its mate gap may hold; at 5,000 bp the law has no mass, so gDNA does
    not compete."""
    em, _ = _one_unit([_hit(SpliceType.SPLICED_IMPLICIT, 5000)], [FRAG_UNAMBIG], [1], fl=_live_fl())
    assert em.gdna_excluded[0]
    assert em.gdna_log_liks[0] == -np.inf


def test_a_multimappers_gdna_sum_takes_every_eligible_hit_even_an_impossible_one():
    fl = _live_fl()
    a = fl._log_prob[1000] + math.log(0.5)  # an implicit hit at 1,000 bp: the floor
    b = _unspliced_term(250, nm=1, fl=fl)
    em, _ = _one_unit(
        [_hit(SpliceType.SPLICED_IMPLICIT, 1000, t=0), _hit(SpliceType.UNSPLICED, 250, t=1, nm=1)],
        [FRAG_MULTIMAPPER] * 2,
        [7, 7],
        fl=fl,
    )
    assert float(em.gdna_log_liks[0]) == pytest.approx(np.logaddexp(a, b), abs=1e-5)


def test_a_multimapper_is_rna_only_if_no_alignment_can_be_gdna_or_its_gdna_is_pruned():
    fl = _live_fl()
    certified, _ = _one_unit(
        [_hit(SpliceType.SPLICED_ANNOT, 300, t=0), _hit(SpliceType.SPLICED_ANNOT, 300, t=1)],
        [FRAG_MULTIMAPPER] * 2,
        [9, 9],
        fl=fl,
    )
    pruned, _ = _one_unit(
        [_hit(SpliceType.SPLICED_ANNOT, 300, t=0), _hit(SpliceType.SPLICED_IMPLICIT, 1500, t=1)],
        [FRAG_MULTIMAPPER] * 2,
        [9, 9],
        fl=fl,
    )
    for em in (certified, pruned):
        assert em.gdna_excluded[0]
        assert em.gdna_log_liks[0] == -np.inf


# ---------------------------------------------------------------------------
# The coverage weight is read along the transcript, 5'→3'
# ---------------------------------------------------------------------------

_TX_START, _TX_LEN, _FLEN = 1000, 1000, 200
_ONE_EXON = [(_TX_START, _TX_START + _TX_LEN)]


class _ExonIndex(_Index):
    """Transcript 0 on the minus strand and transcript 1 on the plus strand, both with the same ``exons``
    (``[start, end)`` in genomic order), present in the exon CSR the scorer reads."""

    def __init__(self, exons):
        strands = [int(Strand.NEG), int(Strand.POS)]
        super().__init__(t_to_g=[0, 1], t_to_strand=strands, g_to_strand=strands)
        self.exons = [tuple(e) for e in exons]
        self.t_df["start"] = self.exons[0][0]
        self.t_df["end"] = self.exons[-1][1]
        self.t_df["length"] = sum(e - s for s, e in self.exons)

    def build_exon_csr(self):
        k = len(self.exons)
        starts = np.array([s for s, _ in self.exons] * 2, dtype=np.int32)
        ends = np.array([e for _, e in self.exons] * 2, dtype=np.int32)
        before = np.concatenate([[0], np.cumsum(ends[:k] - starts[:k])[:-1]]).astype(np.int32)
        return (
            np.array([0, k, 2 * k], dtype=np.int32),
            starts,
            ends,
            np.concatenate([before, before]),
        )


def _fragment(t, genomic_start, flen=_FLEN):
    """A ``flen``-bp fragment on transcript ``t`` (sense) whose genomic start is ``genomic_start``."""
    return _BF(
        t_inds=np.array([t], dtype=np.int32),
        splice_type=int(SpliceType.UNSPLICED),
        align_strand=int(Strand.NEG) if t == 0 else int(Strand.POS),
        frag_lengths=np.array([flen], dtype=np.int32),
        exon_bp=np.array([100], dtype=np.int16),
        intron_bp=np.array([0], dtype=np.int16),
        read_length=100,
        genomic_footprint=flen,
        genomic_start=genomic_start,
    )


def _weights(exons, bfs, fragment_classes, frag_ids):
    index = _ExonIndex(exons)
    strand_models, max_frag_size, estimator, stats = _make_env(index)
    em = _route_buffer(
        _Buffer([_Chunk(bfs=bfs, fragment_classes=fragment_classes, frag_ids=frag_ids)]),
        index,
        strand_models,
        max_frag_size,
        estimator,
        stats,
    )
    return {
        (u, int(em.t_indices[j])): float(dense(em.coverage_weights)[j])
        for u in range(em.n_units)
        for j in range(int(em.offsets[u]), int(em.offsets[u + 1]))
    }


def _trapezoid_weight(lo, hi, length):
    """Enumerate possible starts on unit intervals, independently of the
    scorer's area formula. Their convolution with a fragment gives the
    coverage at integer positions. Interpolate linearly within each base.
    """
    f = hi - lo
    if f <= 0 or f == length:
        return 1.0
    knots = np.convolve(np.ones(length - f), np.ones(f))
    coverage = np.pad(knots, (1, 1))
    mean = (coverage[lo:hi] + coverage[lo + 1 : hi + 1]).mean() / 2
    return coverage.max() / max(mean, 1.0)


def test_high_coordinate_multimapper_overlaps_count_as_one_place():
    # The two starts fit in int32, but the ends do not. A wrapped end
    # makes the same transcript and the same gDNA place count twice.
    start = int(np.iinfo(np.int32).max) - 150
    hits = [_fragment(1, start), _fragment(1, start + 100)]
    em, _ = _one_unit(hits, [FRAG_MULTIMAPPER] * 2, [3, 3])
    single, _ = _one_unit(hits[:1], [FRAG_MULTIMAPPER], [3])
    np.testing.assert_array_equal(dense(em.log_liks), dense(single.log_liks))
    np.testing.assert_array_equal(em.gdna_log_liks, single.gdna_log_liks)


@pytest.mark.parametrize("length", [259, 260, 261])
def test_long_fragments_use_the_remaining_start_range(length):
    # Cover both sides of the midpoint, very short start ranges and the
    # full-span limit. Test every admissible start on both strands.
    sizes = [length // 2 - 1, length // 2, length // 2 + 1, 250, length - 1, length]
    cases = [(t, start, f) for t in (0, 1) for f in sizes for start in range(length - f + 1)]
    weights = _weights(
        [(1000, 1000 + length)],
        [_fragment(t, 1000 + start, f) for t, start, f in cases],
        [FRAG_UNAMBIG] * len(cases),
        range(len(cases)),
    )
    for i, (t, start, f) in enumerate(cases):
        expected = _trapezoid_weight(start, start + f, length)
        assert weights[i, t] == pytest.approx(expected, rel=1e-6)


def _forward_start(genomic_start, exons):
    """The fragment's start in the transcript's forward coordinates: inside an exon it is the exon's offset; in an
    intron or before the first exon it sits the overhang's length before the next exon's start; past the last
    exon it sits that far past the transcript's end."""
    before = 0
    for s, e in exons:
        if genomic_start < s:
            return before - (s - genomic_start)
        if genomic_start < e:
            return before + (genomic_start - s)
        before += e - s
    return before + (genomic_start - exons[-1][1])


def _expected_weight(exons, genomic_start, flen, strand):
    """The coverage model on the interval the fragment occupies in the transcript's own 5'→3' coordinates, cut to
    the transcript: ``[a, a + f)`` forward from its start ``a``, the mirror ``[L − a − f, L − a)`` on the minus
    strand, whose 5'→3' runs against the genome."""
    length = sum(e - s for s, e in exons)
    a = _forward_start(genomic_start, exons)
    lo, hi = (a, a + flen) if strand == "plus" else (length - a - flen, length - a)
    return _trapezoid_weight(max(lo, 0), min(hi, length), length)


# Offsets of the fragment's genomic start into a 1,000-bp exon: both ramps (the first and last _FLEN bases), their
# edges, the plateau between, and fragments overhanging either end of the transcript.
_OFFSETS = [-150, -1, 0, 1, 50, 199, 200, 400, 600, 601, 750, 800, 801, 950]


@pytest.mark.parametrize("offset", _OFFSETS)
def test_a_minus_strand_fragment_weighs_what_its_plus_strand_mirror_weighs(offset):
    """The trapezoid coverage is read along the transcript 5'→3', and on the minus strand that runs against
    the genome: a fragment whose genomic start sits ``offset`` bp into the exon covers transcript positions
    ``[L − offset − f, L − offset)``, exactly the interval a plus-strand fragment at ``L − offset − f`` covers,
    so the genome's mirror image of a fragment weighs what the fragment weighs. Anchored on the flipped start
    instead, the interval would run off the transcript's 3' end, and at an end of the minus-strand transcript the
    weight would read 1 (the plateau's) instead of 2."""
    mirror = _TX_LEN - offset - _FLEN
    w = _weights(
        _ONE_EXON,
        [_fragment(0, _TX_START + offset), _fragment(1, _TX_START + mirror)],
        [FRAG_UNAMBIG, FRAG_UNAMBIG],
        [1, 2],
    )
    assert w[(0, 0)] == pytest.approx(w[(1, 1)], rel=1e-12)
    # At either end the fragment fills one ramp: coverage averages f/2 against the plateau's f, weight 2.
    if offset in (0, _TX_LEN - _FLEN):
        assert w[(0, 0)] == pytest.approx(2.0, rel=1e-12)


@pytest.mark.parametrize("offset", _OFFSETS)
def test_a_multimapper_s_hits_are_weighed_along_their_own_transcripts(offset):
    """The multimapper path weighs each hit on its own transcript by the same rule as a single fragment."""
    mirror = _TX_LEN - offset - _FLEN
    w = _weights(
        _ONE_EXON,
        [_fragment(0, _TX_START + offset), _fragment(1, _TX_START + mirror)],
        [FRAG_MULTIMAPPER] * 2,
        [3, 3],
    )
    assert w[(0, 0)] == pytest.approx(w[(0, 1)], rel=1e-12)
    if offset in (0, _TX_LEN - _FLEN):
        assert w[(0, 0)] == pytest.approx(2.0, rel=1e-12)


# (exons, genomic start, fragment length): every offset above; a transcript shorter than two fragments, where a
# fragment overhanging an end weighs differently cut (its part on the transcript) than shifted wholly onto it; and
# two exons, with starts before the first exon, inside each, in the intron — where the start is measured back from
# the next exon's start, as the resolver measures the fragment's length — and past the end.
_SHORT = [(1000, 1300)]
_TWO_EXONS = [(1000, 1300), (2000, 2150)]
_CASES = (
    [(_ONE_EXON, _TX_START + o, _FLEN) for o in _OFFSETS]
    + [(_SHORT, g, 200) for g in (850, 900, 1000, 1050, 1100, 1250)]
    + [(_TWO_EXONS, g, 110) for g in (950, 1000, 1200, 1250, 1300, 1990, 2000, 2040, 2100)]
)


@pytest.mark.parametrize("exons,genomic_start,flen", _CASES)
@pytest.mark.parametrize("strand", ["minus", "plus"])
def test_every_fragment_weighs_what_the_coverage_model_gives(exons, genomic_start, flen, strand):
    """Against an independent evaluation of the coverage model on the interval the fragment occupies. The weight
    is stored as a float32, so the bound is float32's."""
    t = 0 if strand == "minus" else 1
    w = _weights(exons, [_fragment(t, genomic_start, flen)], [FRAG_UNAMBIG], [1])
    assert w[(0, t)] == pytest.approx(
        _expected_weight(exons, genomic_start, flen, strand), rel=1e-6
    )
