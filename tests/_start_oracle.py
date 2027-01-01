"""Exhaustive Start Oracle for Rigel start-vs-effective-length parity (#177 & #189).

Constructs a compact two-reference synthetic genome (``chr1`` 5,800 bp + ``chr2`` 2,000 bp)
exercising every structural case where scored fragments and effective lengths can disagree:

  1. ``G_SKIP`` (``T_INC`` 3-exon, ``T_EXC`` 2-exon skipping internal exon) — normal spliced,
     exon skipping, and implied-intron mate-gap paths.
  2. ``G_SHORT70`` (``T_SHORT70``, 70 bp single-exon, ``< min_fl=90``) — zero observable starts.
  3. ``G_SUB1`` (``T_SUB1``, 91 bp single-exon) — reachable short RNA with ``0 < L_obs < 1``
     (exact ``0.50`` starts under uniform ``{90, 120, 160, 200}``).
  4. ``G_SPLICE_SHORT`` (``T_SPLICE_SHORT``, two 35-bp exons = 70 bp spliced ``< min_fl=90``) —
     zero-start spliced transcript probed by overhanging unambiguous spliced pairs.
  5. ``G_ISOL80`` (``T_ISOL80``, 80 bp isolated single-exon) — zero RNA starts, straddlable
     inside the 120-bp unsequenced mate gap of ``fl=200`` gDNA pairs.
  6. ``G_GAP100`` (``T_GAP100``, 340 bp exon with central ``100 N`` gap leaving 120-bp flanks) —
     partially masked exon bridged by ``fl=200`` mate gaps.
  7. ``G_GAP100_ZERO`` (``T_GAP100_ZERO``, 260 bp exon with central ``100 N`` gap leaving 80-bp
     flanks ``< min_fl=90``) vs twin ``G_GAP99`` (``T_GAP99``, 260 bp exon with ``99 N``).
  8. ``G_INTRON_GAP`` (``T_INTRON_GAP``, two 160-bp exons around a 200-bp intron with a central
     ``100 N`` gap) — spliced RNA skips the gap; unspliced gDNA / nascent span hits it.
  9. ``G_OPP_POS`` / ``G_OPP_NEG`` — opposing-strand overlapping genes.
 10. ``G_NEAR_A`` (100 bp) + ``G_NEAR_B`` (60 bp, 20 bp away) — Mate 1 hits Gene A while the
     unread mate gap encloses zero-yield Gene B.
 11. ``G_SJ_EXON_GAP`` (``T_SJ_EXON_GAP``, 260-bp exon 1 holding a ``100 N`` gap + 120-bp intron
     + 200-bp exon 2) — calibration SJ reach and ``pi(w)`` under unobservable exon masks.
 12. ``chr2`` (``G_CHR2_SHORT`` 80 bp + ``G_CHR2_GAP`` 260 bp with ``100 N``) — multi-reference
     guard.
 13. ``G_2INTRON_GAP`` on ``chr2`` — clean intron 1 + masked intron 2 (1-bp soft overhang into
     clean intron 1 while mate gap skips masked intron 2).
 14. ``G_NEAR_C`` (100 bp) + ``G_NEAR_D_LIVE`` (95 bp, ``em_eff = 1.50 > 0``) on ``chr2`` —
     Mate 1 hits Gene C while the unread mate gap encloses live Gene D.

Enumerates every ``(origin, start, fl)`` fragment across ``fl in {90, 120, 160, 200}`` at read
length ``r = 40`` (mate gaps ``10, 40, 80, 120 bp``), pushes them through Rigel's native
``BamScanner`` -> ``FragmentBuffer`` -> ``FragmentRouter`` / ``NativeFragmentScorer`` ->
``build_multi_loci`` -> ``assemble_priors`` and calibration ``RegionGeometry`` / ``effective_length``
functions, and returns a structured audit dictionary.
"""

from __future__ import annotations

import inspect
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pysam

from rigel.buffer import FinalizedChunk, FragmentBuffer
from rigel.calibration.effective_length import (
    crossing_eff_length,
    observable_contained_eff_length,
    observable_crossing_eff_length,
    observable_cut_shares,
)
from rigel.calibration.priors import assemble_priors
from rigel.calibration.region_arrays import RegionArrays
from rigel.calibration.region_chain import build_region_chain
from rigel.calibration.region_geometry import build_region_geometry, build_region_statics
from rigel.calibration.rna_presence import certified
from rigel.calibration.shared_length_law import LengthTables
from rigel.calibration.sj_opportunity import crossing_probability_from_index
from rigel.calibration.splice_graph import (
    ScanGraph,
    build_boundary_flags_array,
    build_sj_geometry_arrays,
)
from rigel.calibration.substrate import CalibrationSubstrate
from rigel.config import BamScanConfig, EMConfig, FragmentScoringConfig
from rigel.estimator import AbundanceEstimator
from rigel.frag_length_model import FragmentLengthModel
from rigel.index import TranscriptIndex
from rigel.locus import build_multi_loci
from rigel.pipeline import _native_scanner, drain_side_buffer, transcript_geometry
from rigel.routing import FragmentRouter
from rigel.scan_payload import AccumulatorPayload
from rigel.scoring import build_scorer
from rigel.stats import PipelineStats
from rigel.strand_model import StrandModel, StrandModels

READ_LEN = 40
FRAG_LENGTHS = (90, 120, 160, 200)
MAX_FRAG_LEN = 500

REFS = {"chr1": 5800, "chr2": 2000}

UNKNOWN_RUNS: dict[str, list[tuple[int, int]]] = {
    "chr1": [
        (2220, 2320),  # 100 N inside G_GAP100 exon [2100, 2440) -> 120-bp flanks
        (2780, 2880),  # 100 N inside G_GAP100_ZERO exon [2700, 2960) -> 80-bp flanks
        (3280, 3379),  # 99 N inside G_GAP99 exon [3200, 3460) -> unmasked (< 100 N)
        (3910, 4010),  # 100 N inside G_INTRON_GAP intron [3860, 4060)
        (5060, 5160),  # 100 N inside G_SJ_EXON_GAP exon 1 [5000, 5260) -> 60 left, 100 right
    ],
    "chr2": [
        (680, 780),  # 100 N inside G_CHR2_GAP exon [600, 860) -> 80-bp flanks
        (1190, 1290),  # 100 N inside intron 2 [1140, 1340) of G_2INTRON_GAP
    ],
}

TX_SPECS: list[tuple[str, str, str, str, list[tuple[int, int]]]] = [
    ("chr1", "G_SKIP", "T_INC", "+", [(200, 340), (460, 560), (680, 820)]),
    ("chr1", "G_SKIP", "T_EXC", "+", [(200, 340), (680, 820)]),
    ("chr1", "G_SHORT70", "T_SHORT70", "+", [(1050, 1120)]),
    ("chr1", "G_SUB1", "T_SUB1", "+", [(1300, 1391)]),
    ("chr1", "G_SPLICE_SHORT", "T_SPLICE_SHORT", "+", [(1550, 1585), (1665, 1700)]),
    ("chr1", "G_ISOL80", "T_ISOL80", "+", [(1860, 1940)]),
    ("chr1", "G_GAP100", "T_GAP100", "+", [(2100, 2440)]),
    ("chr1", "G_GAP100_ZERO", "T_GAP100_ZERO", "+", [(2700, 2960)]),
    ("chr1", "G_GAP99", "T_GAP99", "+", [(3200, 3460)]),
    ("chr1", "G_INTRON_GAP", "T_INTRON_GAP", "+", [(3700, 3860), (4060, 4220)]),
    ("chr1", "G_OPP_POS", "T_OPP_POS", "+", [(4400, 4600)]),
    ("chr1", "G_OPP_NEG", "T_OPP_NEG", "-", [(4500, 4700)]),
    ("chr1", "G_NEAR_A", "T_NEAR_A", "+", [(4760, 4860)]),
    ("chr1", "G_NEAR_B", "T_NEAR_B", "+", [(4880, 4940)]),
    ("chr1", "G_SJ_EXON_GAP", "T_SJ_EXON_GAP", "+", [(5000, 5260), (5380, 5580)]),
    ("chr2", "G_CHR2_SHORT", "T_CHR2_SHORT", "-", [(250, 330)]),
    ("chr2", "G_CHR2_GAP", "T_CHR2_GAP", "+", [(600, 860)]),
    ("chr2", "G_2INTRON_GAP", "T_2INTRON_GAP", "+", [(1000, 1080), (1100, 1140), (1340, 1440)]),
    ("chr2", "G_NEAR_C", "T_NEAR_C", "+", [(1460, 1560)]),
    ("chr2", "G_NEAR_D_LIVE", "T_NEAR_D_LIVE", "+", [(1580, 1675)]),
]

R1_FWD = 0x1 | 0x2 | 0x40 | 0x20
R2_REV = 0x1 | 0x2 | 0x80 | 0x10
R1_REV = 0x1 | 0x2 | 0x40 | 0x10
R2_FWD = 0x1 | 0x2 | 0x80 | 0x20


def build_gtf() -> str:
    lines = []
    for ref, gid, tid, strand, exons in TX_SPECS:
        for s, e in exons:
            lines.append(
                f"{ref}\toracle\texon\t{s + 1}\t{e}\t.\t{strand}\t.\t"
                f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gid}"; '
                f'gene_type "protein_coding";'
            )
    return "\n".join(lines) + "\n"


def write_oracle_fasta(path: Path) -> Path:
    """Write ACGT-tiled FASTA with zero microhomology at every annotated intron and N on UNKNOWN_RUNS."""
    introns: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for ref, _gid, _tid, _strand, exons in TX_SPECS:
        for a, b in zip(exons, exons[1:]):
            introns[ref].append((a[1], b[0]))

    with open(path, "w") as fh:
        for ref_name, ref_len in REFS.items():
            seq = list(("ACGT" * (ref_len // 4 + 1))[:ref_len])
            partners: dict[int, set[int]] = {}
            for s, e in introns.get(ref_name, []):
                for a, b in ((s, e), (s - 1, e - 1)):
                    if 0 <= a < ref_len and 0 <= b < ref_len:
                        partners.setdefault(a, set()).add(b)
                        partners.setdefault(b, set()).add(a)
            settled: set[int] = set()
            for a in sorted(partners, key=lambda x: (-len(partners[x]), x)):
                taken = {seq[b] for b in partners[a] & settled}
                if seq[a] in taken:
                    free = [x for x in "ACGT" if x not in taken]
                    seq[a] = free[0]
                settled.add(a)
            for s, e in UNKNOWN_RUNS.get(ref_name, []):
                seq[s:e] = ["N"] * (e - s)
            fh.write(f">{ref_name}\n")
            text = "".join(seq)
            for i in range(0, len(text), 80):
                fh.write(text[i : i + 80] + "\n")
    pysam.faidx(str(path))
    return path


def _make_record(
    qname: str,
    flag: int,
    ref_id: int,
    pos: int,
    cigar: list[tuple[int, int]],
    mate_pos: int,
    *,
    xs: str | None = None,
) -> pysam.AlignedSegment:
    a = pysam.AlignedSegment()
    a.query_name = qname
    a.flag = flag
    a.reference_id = ref_id
    a.reference_start = pos
    a.mapping_quality = 60
    a.cigar = cigar
    qlen = sum(n for op, n in cigar if op in (0, 1, 4, 7, 8))
    a.query_sequence = "A" * qlen
    a.query_qualities = pysam.qualitystring_to_array("I" * qlen)
    a.next_reference_id = ref_id
    a.next_reference_start = mate_pos
    tags: list[tuple] = [("NH", 1, "i"), ("NM", 0, "i")]
    if xs is not None:
        tags.append(("XS", xs, "A"))
    a.set_tags(tags)
    return a


def _project_tx_interval(
    exons: list[tuple[int, int]], tx_start: int, tx_end: int
) -> tuple[int, list[tuple[int, int]], list[tuple[int, int]], bool]:
    """Project 0-based transcript-space ``[tx_start, tx_end)`` onto genomic blocks and CIGAR."""
    blocks: list[tuple[int, int]] = []
    cursor = 0
    for es, ee in exons:
        elen = ee - es
        lo = max(tx_start, cursor)
        hi = min(tx_end, cursor + elen)
        if hi > lo:
            blocks.append((es + (lo - cursor), es + (hi - cursor)))
        cursor += elen
    assert sum(b - a for a, b in blocks) == tx_end - tx_start
    cigar: list[tuple[int, int]] = []
    has_intron = False
    for idx, (a, b) in enumerate(blocks):
        if idx > 0:
            gap = a - blocks[idx - 1][1]
            if gap > 0:
                cigar.append((3, gap))
                has_intron = True
        cigar.append((0, b - a))
    return blocks[0][0], cigar, blocks, has_intron


def _blocks_intersect_runs(blocks: list[tuple[int, int]], runs: list[tuple[int, int]]) -> bool:
    for a, b in blocks:
        for rs, re in runs:
            if a < re and rs < b:
                return True
    return False


def _mask_relation(
    full_path_blocks: list[tuple[int, int]],
    mate_blocks: list[tuple[int, int]],
    runs: list[tuple[int, int]],
) -> str:
    if not _blocks_intersect_runs(full_path_blocks, runs):
        return "none"
    if _blocks_intersect_runs(mate_blocks, runs):
        return "mate_overlaps_mask"
    return "mate_gap_only"


@dataclass
class EnumeratedFrag:
    qname: str
    kind: str  # "rna_own", "nascent_own", "gdna", "probe"
    origin: str
    ref: str
    ref_id: int
    start: int
    fl: int
    mask_rel: str
    r1_pos: int
    r1_cigar: list[tuple[int, int]]
    r2_pos: int
    r2_cigar: list[tuple[int, int]]
    strand: str
    xs1: str | None
    xs2: str | None
    g_start: int
    g_end: int


def enumerate_all_fragments(
    ref_name_to_id: dict[str, int],
    unobs_by_ref: dict[str, list[tuple[int, int]]],
) -> list[EnumeratedFrag]:
    """Enumerate all RNA own-origin starts, all genomic gDNA starts, and targeted edge probes."""
    frags: list[EnumeratedFrag] = []
    seq_id = 0

    for ref, _gid, tid, strand, exons in TX_SPECS:
        ref_id = ref_name_to_id[ref]
        t_len = sum(e - s for s, e in exons)
        runs = unobs_by_ref.get(ref, [])
        for fl in FRAG_LENGTHS:
            if fl > t_len:
                continue
            for s in range(0, t_len - fl + 1):
                p1, c1, b1, has_n1 = _project_tx_interval(exons, s, s + READ_LEN)
                p2, c2, b2, has_n2 = _project_tx_interval(exons, s + fl - READ_LEN, s + fl)
                _, _, b_full, _ = _project_tx_interval(exons, s, s + fl)
                mrel = _mask_relation(b_full, b1 + b2, runs)
                frags.append(
                    EnumeratedFrag(
                        qname=f"r{seq_id:06d}",
                        kind="rna_own",
                        origin=tid,
                        ref=ref,
                        ref_id=ref_id,
                        start=s,
                        fl=fl,
                        mask_rel=mrel,
                        r1_pos=p1,
                        r1_cigar=c1,
                        r2_pos=p2,
                        r2_cigar=c2,
                        strand=strand,
                        xs1=strand if has_n1 else None,
                        xs2=strand if has_n2 else None,
                        g_start=b_full[0][0],
                        g_end=b_full[-1][1],
                    )
                )
                seq_id += 1

    for ref, ref_len in REFS.items():
        ref_id = ref_name_to_id[ref]
        runs = unobs_by_ref.get(ref, [])
        for fl in FRAG_LENGTHS:
            for g in range(0, ref_len - fl + 1):
                b1 = [(g, g + READ_LEN)]
                b2 = [(g + fl - READ_LEN, g + fl)]
                b_full = [(g, g + fl)]
                mrel = _mask_relation(b_full, b1 + b2, runs)
                frags.append(
                    EnumeratedFrag(
                        qname=f"g{seq_id:06d}",
                        kind="gdna",
                        origin=ref,
                        ref=ref,
                        ref_id=ref_id,
                        start=g,
                        fl=fl,
                        mask_rel=mrel,
                        r1_pos=g,
                        r1_cigar=[(0, READ_LEN)],
                        r2_pos=g + fl - READ_LEN,
                        r2_cigar=[(0, READ_LEN)],
                        strand="+",
                        xs1=None,
                        xs2=None,
                        g_start=g,
                        g_end=g + fl,
                    )
                )
                seq_id += 1

    chr1_id = ref_name_to_id["chr1"]
    chr2_id = ref_name_to_id["chr2"]

    probes = [
        (
            "probe_zero_start_spliced_det",
            "chr1",
            chr1_id,
            1540,
            90,
            "none",
            1540,
            [(0, 45), (3, 80), (0, 15)],
            1670,
            [(0, 40)],
            "+",
            "+",
            None,
            1540,
            1710,
        ),
        (
            "probe_zero_start_unspliced_T_SHORT70",
            "chr1",
            chr1_id,
            1040,
            90,
            "none",
            1040,
            [(0, 40)],
            1090,
            [(0, 40)],
            "+",
            None,
            None,
            1040,
            1130,
        ),
        (
            "probe_partial_start_overhang_T_SUB1",
            "chr1",
            chr1_id,
            1285,
            120,
            "none",
            1285,
            [(0, 40)],
            1365,
            [(0, 40)],
            "+",
            None,
            None,
            1285,
            1405,
        ),
        (
            "probe_1bp_overhang_implicit_skip_intron_gap",
            "chr1",
            chr1_id,
            3821,
            200,
            "none",
            3821,
            [(0, 39)],
            4181,
            [(0, 40)],
            "+",
            None,
            None,
            3821,
            4221,
        ),
        (
            "probe_mate1_hits_A_gap_encloses_B",
            "chr1",
            chr1_id,
            4800,
            200,
            "none",
            4800,
            [(0, 40)],
            4960,
            [(0, 40)],
            "+",
            None,
            None,
            4800,
            5000,
        ),
        (
            "probe_gap100_mate_gap_bridge",
            "chr1",
            chr1_id,
            2160,
            200,
            "mate_gap_only",
            2160,
            [(0, 40)],
            2320,
            [(0, 40)],
            "+",
            None,
            None,
            2160,
            2360,
        ),
        (
            "probe_gap99_mate_gap_bridge",
            "chr1",
            chr1_id,
            3220,
            200,
            "none",
            3220,
            [(0, 40)],
            3380,
            [(0, 40)],
            "+",
            None,
            None,
            3220,
            3420,
        ),
        (
            "probe_2intron_1bp_overhang_skips_gap2",
            "chr2",
            chr2_id,
            1041,
            139,
            "none",
            1041,
            [(0, 40)],
            1340,
            [(0, 40)],
            "+",
            None,
            None,
            1041,
            1380,
        ),
        (
            "probe_mate1_hits_C_gap_encloses_live_D",
            "chr2",
            chr2_id,
            1530,
            200,
            "none",
            1530,
            [(0, 40)],
            1690,
            [(0, 40)],
            "+",
            None,
            None,
            1530,
            1730,
        ),
    ]
    for (
        origin,
        ref,
        ref_id,
        start,
        fl,
        mrel,
        r1_pos,
        r1_cigar,
        r2_pos,
        r2_cigar,
        strand,
        xs1,
        xs2,
        g_start,
        g_end,
    ) in probes:
        frags.append(
            EnumeratedFrag(
                qname=f"p{seq_id:06d}",
                kind="probe",
                origin=origin,
                ref=ref,
                ref_id=ref_id,
                start=start,
                fl=fl,
                mask_rel=mrel,
                r1_pos=r1_pos,
                r1_cigar=r1_cigar,
                r2_pos=r2_pos,
                r2_cigar=r2_cigar,
                strand=strand,
                xs1=xs1,
                xs2=xs2,
                g_start=g_start,
                g_end=g_end,
            )
        )
        seq_id += 1

    return frags


def write_enumerated_bam(path: Path, frags: list[EnumeratedFrag]) -> str:
    header = {
        "HD": {"VN": "1.6", "SO": "queryname"},
        "SQ": [{"SN": name, "LN": length} for name, length in REFS.items()],
    }
    ordered = sorted(frags, key=lambda f: f.qname)
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for f in ordered:
            if f.strand == "+":
                out.write(
                    _make_record(
                        f.qname, R1_FWD, f.ref_id, f.r1_pos, f.r1_cigar, f.r2_pos, xs=f.xs1
                    )
                )
                out.write(
                    _make_record(
                        f.qname, R2_REV, f.ref_id, f.r2_pos, f.r2_cigar, f.r1_pos, xs=f.xs2
                    )
                )
            else:
                out.write(
                    _make_record(
                        f.qname, R1_REV, f.ref_id, f.r2_pos, f.r2_cigar, f.r1_pos, xs=f.xs2
                    )
                )
                out.write(
                    _make_record(
                        f.qname, R2_FWD, f.ref_id, f.r1_pos, f.r1_cigar, f.r2_pos, xs=f.xs1
                    )
                )
    return str(path)


def _unpack_lls(col) -> np.ndarray:
    n = len(col)
    if n == 0:
        return np.empty(0, dtype=np.float64)
    return np.asarray(col.take(np.arange(n, dtype=np.int64)), dtype=np.float64)


def _scan_and_route_batch(
    index: TranscriptIndex,
    ra: RegionArrays,
    pmf: np.ndarray,
    bam_path: str,
    *,
    em_eff_lens: np.ndarray,
    output_eff_lens: np.ndarray,
    graph: ScanGraph,
    overhang_log_penalty: float | None = None,
):
    scan_cfg = BamScanConfig(
        max_frag_length=MAX_FRAG_LEN,
        total_threads=1,
        include_multimap=True,
    )
    scanner = _native_scanner(index, scan_cfg, graph)
    buf = FragmentBuffer(max_memory_bytes=0)
    result = scanner.scan(
        bam_path,
        chunk_callback=lambda raw: buf.inject_chunk(FinalizedChunk.from_raw(raw)),
        chunk_size=100_000,
        n_workers=1,
        n_decomp_threads=1,
        qname_batch_size=10_000,
    )

    stats = PipelineStats()
    for k, v in result["stats"].items():
        if hasattr(stats, k):
            setattr(stats, k, v)
    payload = AccumulatorPayload.from_scan_result(result, graph_hash=graph.graph_hash)

    sm = StrandModels(
        exonic_spliced=StrandModel(pos_pos=4950, pos_neg=50, neg_pos=50, neg_neg=4950)
    )

    rna_fl = FragmentLengthModel.from_pmf(pmf, max_size=MAX_FRAG_LEN)
    gdna_fl = FragmentLengthModel.from_pmf(pmf, max_size=MAX_FRAG_LEN)

    geom = SimpleNamespace(
        effective_lengths=output_eff_lens,
        effective_lengths_em=em_eff_lens,
        conditional_effective_lengths=output_eff_lens,
    )
    est = AbundanceEstimator(
        index.num_transcripts,
        em_config=EMConfig(n_threads=1),
        geometry=geom,
        is_synthetic=index.t_df["is_synthetic"].values,
    )

    scorer_sig = inspect.signature(build_scorer)
    oh_pen = (
        FragmentScoringConfig().overhang_log_penalty
        if overhang_log_penalty is None
        else overhang_log_penalty
    )
    scorer_kw: dict = dict(
        overhang_log_penalty=oh_pen,
        mismatch_log_penalty=0.0,
        clip_log_penalty=0.0,
        pruning_min_posterior=0.0,
    )
    if "t_eff_len_em" in scorer_sig.parameters:
        scorer_kw["t_eff_len_em"] = est._t_eff_len_em
    scorer = build_scorer(sm, rna_fl, gdna_fl, index, **scorer_kw)

    det_by_fid: dict[int, int] = {}
    gated_fids: set[int] = set()

    class _Recorder:
        def add_batch(self, *, frag_ids, best_tids, tx_flags, **kw):
            for fid, tid, flg in zip(frag_ids, best_tids, tx_flags):
                if int(tid) >= 0:
                    det_by_fid[int(fid)] = int(tid)
                elif int(flg) == 0:
                    gated_fids.add(int(fid))

    router = FragmentRouter(scorer, est, stats, index, annotations=_Recorder())
    scored = router.route(buf, log_every=1_000_000, n_threads=1)
    return stats, payload, scored, det_by_fid, gated_fids


def run_oracle() -> dict:
    """Run the full 36,601-fragment Start Oracle audit and return structured metrics."""
    with tempfile.TemporaryDirectory(prefix="rigel_start_oracle_") as tmp:
        base = Path(tmp)
        gtf_path = base / "oracle.gtf"
        gtf_path.write_text(build_gtf())
        fasta_path = write_oracle_fasta(base / "genome.fa")
        idx_dir = base / "index"
        TranscriptIndex.build(fasta_path, gtf_path, idx_dir, write_tsv=False)
        index = TranscriptIndex.load(idx_dir)
        ra = RegionArrays.from_index(index)
        graph = ScanGraph(index)
        sj_geom = build_sj_geometry_arrays(index, slots=graph.junctions)

        pmf = np.zeros(MAX_FRAG_LEN + 1, dtype=np.float64)
        for fl in FRAG_LENGTHS:
            pmf[fl] = 1.0 / len(FRAG_LENGTHS)
        w_fl = 1.0 / len(FRAG_LENGTHS)
        rna_fl = FragmentLengthModel.from_pmf(pmf, max_size=MAX_FRAG_LEN)
        tables = LengthTables(pmf, pmf, pmf, None)
        cal_unit = SimpleNamespace(
            gdna_capture_weight=0.0,
            gdna_capture_saturation=1.0,
            gdna_capture_efficiency_region=np.ones(ra.n_regions, dtype=np.float64),
            gdna_capture_efficiency_boundary=np.ones(ra.n_boundaries, dtype=np.float64),
            gdna_region_eff_len=observable_contained_eff_length(ra, pmf),
        )
        _, geom = transcript_geometry(index, rna_fl, cal_unit, ra, tables)

        unobs_by_ref: dict[str, list[tuple[int, int]]] = defaultdict(list)
        if index.unobservable_df is not None and len(index.unobservable_df) > 0:
            for r, s, e in zip(
                index.unobservable_df["ref"].astype(str),
                index.unobservable_df["start"].astype(int),
                index.unobservable_df["end"].astype(int),
            ):
                unobs_by_ref[r].append((int(s), int(e)))

        t_id_to_idx = {str(tid): i for i, tid in enumerate(index.t_df["t_id"])}
        idx_to_t_id = {i: str(tid) for i, tid in enumerate(index.t_df["t_id"])}
        ref_name_to_id = dict(index.ref_name_to_id)

        all_frags = enumerate_all_fragments(ref_name_to_id, unobs_by_ref)
        rna_frags = [f for f in all_frags if f.kind == "rna_own"]
        gdna_frags = [f for f in all_frags if f.kind == "gdna"]
        probe_frags = [f for f in all_frags if f.kind == "probe"]

        # 1a. Annotated RNA transcripts
        def eval_rna_transcript(tid: str, t_frags: list[EnumeratedFrag]) -> dict:
            t_idx = t_id_to_idx[tid]
            bam_p = base / f"rna_{tid}.bam"
            write_enumerated_bam(bam_p, t_frags)
            _stats, payload, _scored, _det, _gated = _scan_and_route_batch(
                index,
                ra,
                pmf,
                str(bam_p),
                em_eff_lens=geom.effective_lengths_em,
                output_eff_lens=geom.effective_lengths,
                graph=graph,
            )

            by_mask: dict[str, dict] = {}
            scored_starts_weighted = 0.0
            scored_clean_starts_weighted = 0.0
            scored_masked_starts_weighted = 0.0
            for mrel in ("none", "mate_gap_only", "mate_overlaps_mask"):
                sub = [f for f in t_frags if f.mask_rel == mrel]
                if not sub:
                    continue
                sbam = base / f"rna_{tid}_{mrel}.bam"
                write_enumerated_bam(sbam, sub)
                s_stats, _s_pay, s_scored, s_det, s_gated = _scan_and_route_batch(
                    index,
                    ra,
                    pmf,
                    str(sbam),
                    em_eff_lens=geom.effective_lengths_em,
                    output_eff_lens=geom.effective_lengths,
                    graph=graph,
                )
                n_det_t = sum(1 for dt in s_det.values() if dt == t_idx)
                n_em_t = 0
                n_em_gdna_eligible = 0
                offs = np.asarray(s_scored.offsets, dtype=np.int64)
                t_inds = np.asarray(s_scored.t_indices, dtype=np.int32)
                t_lls = _unpack_lls(s_scored.log_liks)
                g_excl = np.asarray(s_scored.gdna_excluded, dtype=bool)
                g_ll = np.asarray(s_scored.gdna_log_liks, dtype=np.float64)
                for u in range(s_scored.n_units):
                    lo, hi = int(offs[u]), int(offs[u + 1])
                    mask_t = (t_inds[lo:hi] == t_idx) & np.isfinite(t_lls[lo:hi])
                    if np.any(mask_t):
                        n_em_t += 1
                    if (not g_excl[u]) and np.isfinite(g_ll[u]):
                        n_em_gdna_eligible += 1
                w = (n_det_t + n_em_t) * w_fl
                scored_starts_weighted += w
                if mrel == "none":
                    scored_clean_starts_weighted += w
                else:
                    scored_masked_starts_weighted += w
                by_mask[mrel] = {
                    "enumerated": len(sub),
                    "placed": int(s_stats.n_placed_unique + s_stats.n_placed_multimapping),
                    "withheld_unobservable": int(getattr(s_stats, "n_withheld_unobservable", 0)),
                    "scored_det_for_t": n_det_t,
                    "scored_em_for_t": n_em_t,
                    "scored_total_for_t": n_det_t + n_em_t,
                    "em_gdna_eligible": n_em_gdna_eligible,
                    "gated": len(s_gated),
                }

            expected_obs_starts = sum(pmf[f.fl] for f in t_frags if f.mask_rel == "none")
            return {
                "t_id": tid,
                "t_idx": t_idx,
                "tx_len": int(index.t_df.loc[t_idx, "length"]),
                "expected_obs_starts": round(expected_obs_starts, 6),
                "effective_length": round(float(geom.effective_lengths[t_idx]), 6),
                "em_effective_length": round(float(geom.effective_lengths_em[t_idx]), 6),
                "scored_starts_total": round(scored_starts_weighted, 6),
                "scored_starts_clean": round(scored_clean_starts_weighted, 6),
                "scored_starts_masked": round(scored_masked_starts_weighted, 6),
                "em_len_minus_scored": round(
                    float(geom.effective_lengths_em[t_idx]) - scored_starts_weighted, 6
                ),
                "by_mask": by_mask,
                "sj_deposited_total": int(np.asarray(payload.sj_count).sum()),
            }

        rna_by_tx: dict[str, list[EnumeratedFrag]] = defaultdict(list)
        for f in rna_frags:
            rna_by_tx[f.origin].append(f)
        rna_results = {
            tid: eval_rna_transcript(tid, rna_by_tx.get(tid, []))
            for _ref, _gid, tid, _strand, _exons in TX_SPECS
        }

        # 1b. Synthetic nascent spans
        nascent_rows = []
        for s_idx in range(index.num_transcripts):
            if not bool(index.t_df.loc[s_idx, "is_synthetic"]):
                continue
            s_ref = str(index.t_df.loc[s_idx, "ref"])
            s_tid = str(index.t_df.loc[s_idx, "t_id"])
            s_strand = str(index.t_df.loc[s_idx, "strand"])
            s_lo = int(index.t_df.loc[s_idx, "start"])
            s_hi = int(index.t_df.loc[s_idx, "end"])
            s_rid = ref_name_to_id[s_ref]
            s_runs = unobs_by_ref.get(s_ref, [])
            s_frags: list[EnumeratedFrag] = []
            for fl in FRAG_LENGTHS:
                for pos in range(s_lo, s_hi - fl + 1):
                    end = pos + fl
                    rel = _mask_relation(
                        [(pos, end)],
                        [(pos, pos + READ_LEN), (end - READ_LEN, end)],
                        s_runs,
                    )
                    s_frags.append(
                        EnumeratedFrag(
                            qname=f"n_{s_idx:03d}_{fl:03d}_{pos:05d}",
                            kind="nascent_own",
                            origin=s_tid,
                            ref=s_ref,
                            ref_id=s_rid,
                            start=pos - s_lo,
                            fl=fl,
                            mask_rel=rel,
                            r1_pos=pos,
                            r1_cigar=[(0, READ_LEN)],
                            r2_pos=end - READ_LEN,
                            r2_cigar=[(0, READ_LEN)],
                            strand=s_strand,
                            xs1=None,
                            xs2=None,
                            g_start=pos,
                            g_end=end,
                        )
                    )
            exp_obs = sum(pmf[f.fl] for f in s_frags if f.mask_rel == "none")
            sc_tot = sc_cln = sc_msk = 0.0
            for mrel in ("none", "mate_gap_only", "mate_overlaps_mask"):
                sub = [f for f in s_frags if f.mask_rel == mrel]
                if not sub:
                    continue
                nbam = base / f"nascent_{s_idx}_{mrel}.bam"
                write_enumerated_bam(nbam, sub)
                _, _, n_sc, n_det, _ = _scan_and_route_batch(
                    index,
                    ra,
                    pmf,
                    str(nbam),
                    em_eff_lens=geom.effective_lengths_em,
                    output_eff_lens=geom.effective_lengths,
                    graph=graph,
                )
                n_hits = sum(1 for dt in n_det.values() if dt == s_idx)
                offs = np.asarray(n_sc.offsets, dtype=np.int64)
                t_inds = np.asarray(n_sc.t_indices, dtype=np.int32)
                t_lls = _unpack_lls(n_sc.log_liks)
                for u in range(n_sc.n_units):
                    lo, hi = int(offs[u]), int(offs[u + 1])
                    if np.any((t_inds[lo:hi] == s_idx) & np.isfinite(t_lls[lo:hi])):
                        n_hits += 1
                w = n_hits * w_fl
                sc_tot += w
                if mrel == "none":
                    sc_cln += w
                else:
                    sc_msk += w
            nascent_rows.append(
                {
                    "t_id": s_tid,
                    "t_idx": int(s_idx),
                    "expected_obs_starts": round(exp_obs, 6),
                    "em_effective_length": round(float(geom.effective_lengths_em[s_idx]), 6),
                    "scored_starts_total": round(sc_tot, 6),
                    "scored_starts_clean": round(sc_cln, 6),
                    "scored_starts_masked": round(sc_msk, 6),
                    "em_len_minus_scored": round(
                        float(geom.effective_lengths_em[s_idx]) - sc_tot, 6
                    ),
                }
            )

        # 2. Exhaustive genomic gDNA audit
        gdna_by_mask: dict[str, dict] = {}
        for mrel in ("none", "mate_gap_only", "mate_overlaps_mask"):
            sub = [f for f in gdna_frags if f.mask_rel == mrel]
            if not sub:
                continue
            gbam = base / f"gdna_mask_{mrel}.bam"
            write_enumerated_bam(gbam, sub)
            g_stats, g_pay, g_sc, _g_det, g_gated = _scan_and_route_batch(
                index,
                ra,
                pmf,
                str(gbam),
                em_eff_lens=geom.effective_lengths_em,
                output_eff_lens=geom.effective_lengths,
                graph=graph,
            )
            g_excl = np.asarray(g_sc.gdna_excluded, dtype=bool)
            g_ll = np.asarray(g_sc.gdna_log_liks, dtype=np.float64)
            gdna_by_mask[mrel] = {
                "enumerated": len(sub),
                "placed": int(g_stats.n_placed_unique + g_stats.n_placed_multimapping),
                "intergenic": int(g_stats.n_intergenic),
                "withheld_unobservable": int(getattr(g_stats, "n_withheld_unobservable", 0)),
                "em_units": int(g_sc.n_units),
                "em_gdna_eligible": int(np.sum((~g_excl) & np.isfinite(g_ll))),
                "gated": len(g_gated),
                "acc_deposited": int(g_pay.qc.deposited),
            }

        clean_gdna_frags = [f for f in gdna_frags if f.mask_rel == "none"]
        alignable_gdna = [f for f in gdna_frags if f.mask_rel != "mate_overlaps_mask"]

        al_gbam = base / "gdna_alignable.bam"
        write_enumerated_bam(al_gbam, alignable_gdna)
        _, al_g_pay, al_g_sc, _, _ = _scan_and_route_batch(
            index,
            ra,
            pmf,
            str(al_gbam),
            em_eff_lens=geom.effective_lengths_em,
            output_eff_lens=geom.effective_lengths,
            graph=graph,
        )
        al_reg_dep = (
            np.asarray(al_g_pay.region_contained_count, dtype=np.float64).sum(axis=1) * w_fl
        )
        al_bnd_cross = (
            np.asarray(al_g_pay.boundary_unspliced_count, dtype=np.float64).sum(axis=1) * w_fl
        )
        al_bnd_mass = np.asarray(al_g_pay.boundary_unspliced_mass, dtype=np.float64) * w_fl

        exp_reg_contained = observable_contained_eff_length(ra, pmf)
        exp_bnd_crossing = observable_crossing_eff_length(ra, pmf)
        exp_bnd_cut = observable_cut_shares(ra, pmf)

        multi_loci = build_multi_loci(al_g_sc, index)
        cal_for_priors = SimpleNamespace(
            n_regions=ra.n_regions,
            n_boundaries=ra.n_boundaries,
            region_conserved_mass=np.asarray(al_g_pay.region_contained_count, dtype=np.float64).sum(
                axis=1
            ),
            boundary_conserved_mass=np.asarray(al_g_pay.boundary_unspliced_mass, dtype=np.float64),
            sj_conserved_mass=np.zeros(al_g_pay.n_sj, dtype=np.float64),
            sj_eff_len=None,
            count_gdna_region=np.asarray(al_g_pay.region_contained_count, dtype=np.float64).sum(
                axis=1
            ),
            count_gdna_boundary=np.asarray(al_g_pay.boundary_unspliced_count, dtype=np.float64).sum(
                axis=1
            ),
            boundary_mass_per_crossing=np.divide(
                np.asarray(al_g_pay.boundary_unspliced_mass, dtype=np.float64),
                np.asarray(al_g_pay.boundary_unspliced_count, dtype=np.float64).sum(axis=1),
                out=np.zeros(al_g_pay.n_boundaries, dtype=np.float64),
                where=np.asarray(al_g_pay.boundary_unspliced_count, dtype=np.float64).sum(axis=1)
                > 0,
            ),
            gdna_region_eff_len=exp_reg_contained,
            gdna_boundary_conserved_len=exp_bnd_cut,
            gdna_capture_efficiency_region=np.ones(ra.n_regions, dtype=np.float64),
            gdna_capture_efficiency_boundary=np.ones(ra.n_boundaries, dtype=np.float64),
            sj_src_region=sj_geom.src_region,
            sj_dst_region=sj_geom.dst_region,
        )
        priors = assemble_priors(cal_for_priors, ra, multi_loci)

        al_g_excl = np.asarray(al_g_sc.gdna_excluded, dtype=bool)
        al_g_ll = np.asarray(al_g_sc.gdna_log_liks, dtype=np.float64)
        locus_gdna_rows = []
        for loc in multi_loci:
            lid = loc.multi_locus_id
            u_idx = np.asarray(loc.unit_indices, dtype=np.int64)
            n_elig = int(np.sum((~al_g_excl[u_idx]) & np.isfinite(al_g_ll[u_idx])))
            tx_names = sorted(
                idx_to_t_id[int(t)]
                for t in loc.transcript_indices
                if not bool(index.t_df.loc[int(t), "is_synthetic"])
            )
            true_block_overlap_clean = sum(
                w_fl
                for f in clean_gdna_frags
                if any(
                    f.ref == blk.ref and f.g_start < blk.end and f.g_end > blk.start
                    for blk in loc.loci
                )
            )
            locus_gdna_rows.append(
                {
                    "locus_id": int(lid),
                    "transcripts": tx_names,
                    "em_gdna_starts_weighted": round(n_elig * w_fl, 6),
                    "true_block_overlap_starts": round(true_block_overlap_clean, 6),
                    "priors_gdna_eff_len": round(float(priors.gdna_eff_len[lid]), 6),
                    "priors_minus_em_gdna": round(
                        float(priors.gdna_eff_len[lid]) - n_elig * w_fl, 6
                    ),
                    "block_minus_em_gdna": round(true_block_overlap_clean - n_elig * w_fl, 6),
                }
            )

        # Isolated 80-bp gene straddling pairs
        isol_straddle = [
            f
            for f in clean_gdna_frags
            if f.ref == "chr1" and f.g_start + READ_LEN <= 1860 and f.g_end - READ_LEN >= 1940
        ]
        ibam = base / "isol80_straddle.bam"
        write_enumerated_bam(ibam, isol_straddle)
        i_stats, i_pay, i_sc, _, i_gated = _scan_and_route_batch(
            index,
            ra,
            pmf,
            str(ibam),
            em_eff_lens=geom.effective_lengths_em,
            output_eff_lens=geom.effective_lengths,
            graph=graph,
        )
        i_g_excl = np.asarray(i_sc.gdna_excluded, dtype=bool)
        i_g_ll = np.asarray(i_sc.gdna_log_liks, dtype=np.float64)
        i_t_lls = _unpack_lls(i_sc.log_liks)
        isol_check = {
            "total_straddling_pairs": len(isol_straddle),
            "routed_intergenic": int(i_stats.n_intergenic),
            "routed_em_gdna": int(np.sum((~i_g_excl) & np.isfinite(i_g_ll))),
            "routed_em_rna_finite": int(np.sum(np.isfinite(i_t_lls))),
            "routed_em_anchors_neginf": int(np.sum(~np.isfinite(i_t_lls))),
            "gated": len(i_gated),
            "cal_deposited_on_isol80_boundaries": round(
                float(np.asarray(i_pay.boundary_unspliced_mass).sum()), 4
            ),
        }

        # 3. Calibration SJ opportunity & pi(w)
        sj_eff_model = crossing_eff_length(pmf, sj_geom.reach_lo, sj_geom.reach_hi)
        all_clean_rna = [f for f in rna_frags if f.mask_rel == "none"]
        crbam = base / "rna_all_clean.bam"
        write_enumerated_bam(crbam, all_clean_rna)
        _, cr_pay, _, _, _ = _scan_and_route_batch(
            index,
            ra,
            pmf,
            str(crbam),
            em_eff_lens=geom.effective_lengths_em,
            output_eff_lens=geom.effective_lengths,
            graph=graph,
        )
        comb_bam = base / "combined_clean.bam"
        write_enumerated_bam(comb_bam, all_clean_rna + clean_gdna_frags)
        _, comb_pay, _, _, _ = _scan_and_route_batch(
            index,
            ra,
            pmf,
            str(comb_bam),
            em_eff_lens=geom.effective_lengths_em,
            output_eff_lens=geom.effective_lengths,
            graph=graph,
        )
        sm_drain = StrandModels(
            exonic_spliced=StrandModel(pos_pos=4950, pos_neg=50, neg_pos=50, neg_neg=4950)
        )
        comb_drained = drain_side_buffer(
            comb_pay,
            index,
            sm_drain,
            regions=ra,
            seed=42,
            n_threads=1,
            _graph=graph,
        )

        pi_model = crossing_probability_from_index(index, MAX_FRAG_LEN)
        pi_check = {}
        tx_exons_map = {tid: exons for _r, _g, tid, _s, exons in TX_SPECS}
        for fl in FRAG_LENGTHS:
            n_tot = 0
            n_cross = 0
            for f in all_clean_rna:
                if f.fl != fl:
                    continue
                n_tot += 1
                _, _, b_full, _ = _project_tx_interval(
                    tx_exons_map[f.origin], f.start, f.start + f.fl
                )
                if len(b_full) > 1:
                    n_cross += 1
            pi_true = (n_cross / n_tot) if n_tot > 0 else 0.0
            pi_check[fl] = {
                "pi_model": float(pi_model[fl]),
                "pi_true_clean": float(pi_true),
                "diff": float(pi_model[fl]) - pi_true,
            }

        sj_rows = []
        for j in range(sj_geom.n_sj):
            src_r = int(sj_geom.src_region[j])
            dst_r = int(sj_geom.dst_region[j])
            sj_clean_p1 = float(np.asarray(cr_pay.sj_count[j], dtype=np.float64).sum()) * w_fl
            sj_clean_p2 = float(np.asarray(comb_drained.sj_count[j], dtype=np.float64).sum()) * w_fl
            sj_rows.append(
                {
                    "sj_idx": j,
                    "ref": str(index.regions_df.loc[src_r, "ref_name"]),
                    "start": int(index.regions_df.loc[src_r, "end"]),
                    "end": int(index.regions_df.loc[dst_r, "start"]),
                    "reach_lo": int(sj_geom.reach_lo[j]),
                    "reach_hi": int(sj_geom.reach_hi[j]),
                    "cal_sj_eff_length": round(float(sj_eff_model[j]), 6),
                    "clean_rna_sj_p1": round(sj_clean_p1, 6),
                    "clean_rna_sj_drained": round(sj_clean_p2, 6),
                    "diff_model_minus_drained": round(float(sj_eff_model[j]) - sj_clean_p2, 6),
                }
            )

        # 4. Targeted edge probes, with the hard overhang gate and the junctions that the priors leave out
        probes_out: dict[str, dict] = {}
        chain = build_region_chain(al_g_pay.ref_region_offsets, al_g_pay.ref_boundary_offsets)
        statics = build_region_statics(chain, ra, build_boundary_flags_array(index))
        sj_check: dict = {}

        for pf in probe_frags:
            pbam = base / f"{pf.origin}.bam"
            write_enumerated_bam(pbam, [pf])
            p_stats, p_pay, p_sc, p_det, p_gated = _scan_and_route_batch(
                index,
                ra,
                pmf,
                str(pbam),
                em_eff_lens=geom.effective_lengths_em,
                output_eff_lens=geom.effective_lengths,
                graph=graph,
            )
            t_inds = np.asarray(p_sc.t_indices, dtype=np.int32)
            t_lls = _unpack_lls(p_sc.log_liks)
            em_rna_tids = [idx_to_t_id[int(t)] for t, ll in zip(t_inds, t_lls) if np.isfinite(ll)]
            em_anchor_tids = [
                idx_to_t_id[int(t)] for t, ll in zip(t_inds, t_lls) if not np.isfinite(ll)
            ]
            det_tids = [idx_to_t_id[int(t)] for t in p_det.values()]
            g_excl = np.asarray(p_sc.gdna_excluded, dtype=bool)
            g_ll = np.asarray(p_sc.gdna_log_liks, dtype=np.float64)
            gdna_ok = bool(p_sc.n_units > 0 and (not g_excl[0]) and np.isfinite(g_ll[0]))
            rec = {
                "placed": int(p_stats.n_placed_unique + p_stats.n_placed_multimapping),
                "withheld_unobservable": int(getattr(p_stats, "n_withheld_unobservable", 0)),
                "intergenic": int(p_stats.n_intergenic),
                "gated": len(p_gated),
                "det_tids": det_tids,
                "em_rna_tids": em_rna_tids,
                "em_anchor_tids": em_anchor_tids,
                "em_gdna_eligible": gdna_ok,
                "em_rna_lls": {
                    idx_to_t_id[int(t)]: float(ll)
                    for t, ll in zip(t_inds, t_lls)
                    if np.isfinite(ll)
                },
                "em_gdna_ll": float(g_ll[0]) if p_sc.n_units > 0 else float("-inf"),
                "cal_dep_regions": np.flatnonzero(
                    np.asarray(p_pay.region_contained_count).sum(axis=1) > 0
                ).tolist(),
                "cal_dep_boundaries": np.flatnonzero(
                    np.asarray(p_pay.boundary_unspliced_count).sum(axis=1) > 0
                ).tolist(),
                "cal_dep_sjs": np.flatnonzero(np.asarray(p_pay.sj_count).sum(axis=1) > 0).tolist(),
                "cal_deferred": int(p_pay.deferred.n_fragments),
            }
            if pf.origin == "probe_partial_start_overhang_T_SUB1":
                _, _, _, _, hard_gated = _scan_and_route_batch(
                    index,
                    ra,
                    pmf,
                    str(pbam),
                    em_eff_lens=geom.effective_lengths_em,
                    output_eff_lens=geom.effective_lengths,
                    graph=graph,
                    overhang_log_penalty=float("-inf"),
                )
                rec["hard_overhang_gated"] = len(hard_gated)
            if pf.origin == "probe_zero_start_spliced_det":
                sub_full = CalibrationSubstrate.from_payload(p_pay, ra)
                from dataclasses import replace as _dc_replace
                from rigel.calibration.substrate import PopulationView as _PopView

                sub_sj = _dc_replace(
                    sub_full,
                    boundary_spliced=_PopView(
                        "boundary_spliced",
                        np.zeros_like(sub_full.boundary_spliced.count),
                        mass=np.zeros_like(sub_full.boundary_spliced.mass),
                    ),
                )
                geom_sj = build_region_geometry(chain, sub_sj, ra, sj_geom, pmf, pmf)
                cert_sj = certified(chain, statics, geom_sj, ra.signature)
                # Build a single-locus priors fixture around T_SPLICE_SHORT's exons
                t_ss_idx = t_id_to_idx["T_SPLICE_SHORT"]
                t_ss_loci = [
                    SimpleNamespace(
                        multi_locus_id=0,
                        loci=(
                            SimpleNamespace(
                                ref="chr1",
                                ref_id=ref_name_to_id["chr1"],
                                start=1550,
                                end=1700,
                            ),
                        ),
                        transcript_indices=np.array([t_ss_idx], dtype=np.int32),
                    )
                ]
                cal_sj = SimpleNamespace(
                    n_regions=ra.n_regions,
                    n_boundaries=ra.n_boundaries,
                    region_conserved_mass=np.zeros(ra.n_regions, dtype=np.float64),
                    boundary_conserved_mass=np.zeros(ra.n_boundaries, dtype=np.float64),
                    sj_conserved_mass=np.asarray(p_pay.sj_mass, dtype=np.float64).sum(axis=1),
                    sj_eff_len=sj_eff_model,
                    count_gdna_region=np.zeros(ra.n_regions, dtype=np.float64),
                    count_gdna_boundary=np.zeros(ra.n_boundaries, dtype=np.float64),
                    boundary_mass_per_crossing=np.zeros(ra.n_boundaries, dtype=np.float64),
                    gdna_region_eff_len=exp_reg_contained,
                    gdna_boundary_conserved_len=exp_bnd_cut,
                    gdna_capture_efficiency_region=np.ones(ra.n_regions, dtype=np.float64),
                    gdna_capture_efficiency_boundary=np.ones(ra.n_boundaries, dtype=np.float64),
                    sj_src_region=sj_geom.src_region,
                    sj_dst_region=sj_geom.dst_region,
                )
                priors_sj = assemble_priors(cal_sj, ra, t_ss_loci)
                sj_check = {
                    "sj3_eff": float(sj_eff_model[3]),
                    "route_rate_max": float(
                        max(geom_sj.route_rate_lo.max(), geom_sj.route_rate_hi.max())
                    ),
                    "n_certified_slots": int(cert_sj.sum()),
                    "priors_fragment_count": float(priors_sj.fragment_count[0]),
                }
            probes_out[pf.origin] = rec

        # 5. Calibration region & masked-intron boundary parity
        reg_mismatches = [
            {
                "region": r,
                "diff_alignable": round(float(al_reg_dep[r] - exp_reg_contained[r]), 6),
            }
            for r in range(ra.n_regions)
            if abs(float(al_reg_dep[r] - exp_reg_contained[r])) > 1e-6
        ]

        # Boundaries flanking the two masked introns ([3860,4060) on chr1 & [1140,1340) on chr2)
        masked_intron_bounds = {("chr1", 3860), ("chr1", 4060), ("chr2", 1140), ("chr2", 1340)}
        masked_intron_bnd_diffs = []
        lo_reg = np.flatnonzero(ra.ref_id[:-1] == ra.ref_id[1:])
        for e, r_lo in enumerate(lo_reg):
            ref_name = str(index.regions_df.iloc[int(r_lo)]["ref_name"])
            pos = int(ra.end[int(r_lo)])
            if (ref_name, pos) in masked_intron_bounds:
                masked_intron_bnd_diffs.append(
                    {
                        "boundary": e,
                        "ref": ref_name,
                        "pos": pos,
                        "diff_crossing": round(float(al_bnd_cross[e] - exp_bnd_crossing[e]), 6),
                        "diff_mass": round(float(al_bnd_mass[e] - exp_bnd_cut[e]), 6),
                    }
                )

        cl_gbam = base / "gdna_clean.bam"
        write_enumerated_bam(cl_gbam, clean_gdna_frags)
        _, cl_pay, _, _, _ = _scan_and_route_batch(
            index,
            ra,
            pmf,
            str(cl_gbam),
            em_eff_lens=geom.effective_lengths_em,
            output_eff_lens=geom.effective_lengths,
            graph=graph,
        )
        cl_reg = np.asarray(cl_pay.region_contained_count, dtype=np.float64).sum(axis=1) * w_fl

        return {
            "n_enumerated_rna": len(rna_frags),
            "n_enumerated_gdna": len(gdna_frags),
            "n_enumerated_probes": len(probe_frags),
            "rna_transcripts": rna_results,
            "nascent_spans": nascent_rows,
            "gdna_by_mask": gdna_by_mask,
            "isol80_straddle_check": isol_check,
            "locus_gdna_rows": locus_gdna_rows,
            "clean_region_max_abs_err": float(np.max(np.abs(cl_reg - exp_reg_contained))),
            "cal_alignable_region_mismatches": reg_mismatches,
            "masked_intron_boundary_diffs": masked_intron_bnd_diffs,
            "cal_sj_rows": sj_rows,
            "cal_sj_pi_check": pi_check,
            "probes": probes_out,
            "sj_check": sj_check,
        }
