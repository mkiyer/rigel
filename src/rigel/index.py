"""Build, load and query the rigel reference index.

The index is built from a genome FASTA (with a samtools .fai) and a GTF annotation. It writes Feather files, with
optional TSV mirrors, to an output directory:

    ref_lengths.feather        — reference names, lengths and opportunity groups
    transcripts.feather        — one row per transcript with integer indices and the digest of its
                                 spliced sequence
    intervals.feather          — each transcript's exons and span, and the intergenic gaps
    regions.feather            — the splice graph's regions (the calibration partition)
    edges.feather              — the splice graph's boundaries: contiguous and splice-junction
    sj.feather                 — annotated splice junctions from transcript introns, each with its
                                 microhomology on either side and the bases beside both of its ends
                                 (`junction_sequence`)
    unobservable.feather       — the unobservable mask: the FASTA's gaps, its long runs of N
                                 (`rigel.observable`)
    mappability.feather        — each region's and boundary's mappable share at the read lengths
                                 of the alignable store; no column without one
    transcript_aliases.feather — dropped → kept transcript IDs of the duplicates
                                 ``--collapse-duplicate-transcripts`` folded
    manifest.json              — the format version, the build sources and flags

:class:`TranscriptIndex` builds the index (``build()``) and loads and queries it for quantification (``load()``).
"""

import bisect
import collections
import hashlib
import itertools
import json
import logging
import os
import stat
from contextlib import ExitStack
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Iterator

import numpy as np
import pandas as pd
import pysam

from ._locking import LOCK, LockError, directory_lock
from .config import CONSTANTS, BamScanConfig, GtfParseMode, IndexConfig
from .dna import DNA_COMPLEMENT
from .rrna import (
    PRECURSOR,
    RNAS,
    Copy,
    Exons,
    check_annotation,
    counted,
    lacking_rnas,
    load_units,
    missing_genes,
    open_genome,
    read_annotation,
    scan_genome,
    shortfall,
)
from .types import AnnotatedInterval, Interval, IntervalType, Strand
from .transcript import Transcript

if TYPE_CHECKING:
    from .observable import MappableShares

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Output file names
# ---------------------------------------------------------------------------

REF_LENGTHS_FEATHER = "ref_lengths.feather"
REF_LENGTHS_TSV = "ref_lengths.tsv"

TRANSCRIPTS_FEATHER = "transcripts.feather"
TRANSCRIPTS_TSV = "transcripts.tsv"

INTERVALS_FEATHER = "intervals.feather"
INTERVALS_TSV = "intervals.tsv"

REGIONS_FEATHER = "regions.feather"
REGIONS_TSV = "regions.tsv"

EDGES_FEATHER = "edges.feather"
EDGES_TSV = "edges.tsv"

SJ_FEATHER = "sj.feather"
SJ_TSV = "sj.tsv"

#: The unobservable mask: the gaps of the reference, which no read pair is counted over (`rigel.observable`).
UNOBSERVABLE_FEATHER = "unobservable.feather"
UNOBSERVABLE_TSV = "unobservable.tsv"

#: How often an aligner places a read pair back, for each region and boundary (`rigel.observable`).
MAPPABILITY_FEATHER = "mappability.feather"
MAPPABILITY_TSV = "mappability.tsv"

#: ``dropped_t_id → kept_t_id`` for every transcript ``--collapse-duplicate-transcripts`` folded into an
#: identical one; written for the user and loaded only when ``include_aliases=True``.
TRANSCRIPT_ALIASES_FEATHER = "transcript_aliases.feather"
TRANSCRIPT_ALIASES_TSV = "transcript_aliases.tsv"

MANIFEST_JSON = "manifest.json"

#: On-disk index format version, bumped whenever the schema or the meaning of any persisted column changes;
#: :meth:`TranscriptIndex.load` refuses any other.
INDEX_FORMAT_VERSION = 16

#: Default opportunity group name assigned to every reference when ``--ref-groups`` is not given.
DEFAULT_REF_GROUP = "default"


def _rigel_version() -> str:
    from . import __version__

    return str(__version__)


def _sha256_of_file(path: Path) -> str:
    import hashlib

    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while chunk := fh.read(CONSTANTS.resources.digest_chunk_bytes):
            h.update(chunk)
    return h.hexdigest()


def _sha256_of_directory(path: Path, files: list[Path]) -> str:
    """Digest a directory source — an unpackaged ``.zarr`` store — over its files, each by its path relative to it.

    ``files`` is the tree's files in ``sorted(rglob)`` order, so the digest is a property of the tree's contents and
    layout and never of the filesystem's iteration order.
    """
    import hashlib

    h = hashlib.sha256()
    for entry in files:
        h.update(str(entry.relative_to(path)).encode())
        h.update(_sha256_of_file(entry).encode())
    return h.hexdigest()


def source_record(path: str | Path) -> dict:
    """Provenance for one build input: its path, its size and its content's sha256.

    The genome and the annotation are not in the index, so this hash is provenance, not a cache key on the index's
    own content (``partition_hash`` and ``graph_hash`` are computed on demand). It is sha256, unlike those blake2b
    keys, so a user can check it with ``shasum -a 256``.
    """
    resolved = Path(path).resolve()
    if resolved.is_dir():
        files = sorted(p for p in resolved.rglob("*") if p.is_file())
        return {
            "path": str(resolved),
            "bytes": sum(p.stat().st_size for p in files),
            "sha256": _sha256_of_directory(resolved, files),
        }
    return {
        "path": str(resolved),
        "bytes": resolved.stat().st_size,
        "sha256": _sha256_of_file(resolved),
    }


class IndexLoadError(RuntimeError):
    """An index :meth:`TranscriptIndex.load` refuses: no manifest, another format version, a missing file, or a
    transcript table whose ``t_index`` is not its row order or whose ``g_index`` does not number the genes 0..n−1. The
    message names the rebuild."""


def load_manifest(index_dir: str | Path) -> dict | None:
    """Load ``manifest.json`` from an index directory; ``None`` when there is none, which
    :meth:`TranscriptIndex.load` refuses."""
    path = Path(index_dir) / MANIFEST_JSON
    if not path.exists():
        return None
    try:
        with open(path) as fh:
            manifest = json.load(fh)
    except (OSError, ValueError) as exc:
        raise IndexLoadError(
            f"{path} is not a readable JSON manifest ({exc}). Rebuild the index."
        ) from exc
    if not isinstance(manifest, dict):
        raise IndexLoadError(
            f"{path} holds no mapping, so it is not an index manifest. Rebuild the index."
        )
    return manifest


def load_ref_lengths_and_groups(path: str | Path) -> tuple[dict[str, int], dict[str, str]]:
    """Read ``ref_lengths.feather`` into ``(ref_lengths, ref_groups)``, both insertion-ordered in canonical
    ``ref_id`` order. Refuses a table missing the ``group`` column or holding an empty group name."""
    df = pd.read_feather(str(path))
    if "group" not in df.columns:
        raise IndexLoadError(f"{path} is missing the 'group' column. Rebuild the index.")
    lengths = {str(r): int(L) for r, L in zip(df["ref"], df["length"], strict=True)}
    groups: dict[str, str] = {}
    for r, g in zip(df["ref"], df["group"], strict=True):
        gs = str(g).strip()
        if not gs or pd.isna(g):
            raise IndexLoadError(
                f"{path} has an empty group name for reference {str(r)!r}. Rebuild the index."
            )
        groups[str(r)] = gs
    return lengths, groups


def load_ref_groups_tsv(path: str | Path, ref_lengths: dict[str, int]) -> dict[str, str]:
    """Parse and validate a 2-column ``ref\\tgroup`` TSV mapping every reference in ``ref_lengths`` to an
    opportunity group.

    Skips blank lines and lines starting with ``#``. An optional header row ``ref\\tgroup`` (or
    ``reference\\tgroup``) is skipped when its first column is not a reference in ``ref_lengths``.
    Every reference in ``ref_lengths`` must appear exactly once, and no unknown reference is permitted.
    """
    mapping: dict[str, str] = {}
    first_data = True
    with open(path, encoding="utf-8") as fh:
        for lineno, raw in enumerate(fh, start=1):
            line = raw.rstrip("\r\n")
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) != 2:
                raise ValueError(
                    f"{path}:{lineno}: expected 2 tab-separated columns (ref<TAB>group), got {len(parts)}"
                )
            ref = parts[0].strip()
            grp = parts[1].strip()
            if first_data:
                first_data = False
                if (
                    ref.lower() in ("ref", "reference")
                    and grp.lower() == "group"
                    and ref not in ref_lengths
                ):
                    continue
            if not ref:
                raise ValueError(f"{path}:{lineno}: empty reference name")
            if not grp or any(ch.isspace() for ch in grp):
                raise ValueError(
                    f"{path}:{lineno}: group name for {ref!r} must be non-empty without whitespace; got {grp!r}"
                )
            if ref in mapping:
                raise ValueError(f"{path}:{lineno}: duplicate reference {ref!r}")
            if ref not in ref_lengths:
                raise ValueError(f"{path}:{lineno}: reference {ref!r} is not present in the FASTA")
            mapping[ref] = grp
    missing = [r for r in ref_lengths if r not in mapping]
    if missing:
        raise ValueError(
            f"{path}: missing {len(missing):,} FASTA reference(s) ({CONSTANTS.qc.examples(missing, sep=', ')}); "
            "every reference in the FASTA must be assigned to a group"
        )
    return {r: mapping[r] for r in ref_lengths}


def _check_ref_groups(
    ref_groups: dict[str, str], regions_df: pd.DataFrame, mask: pd.DataFrame
) -> None:
    """Refuse a group that no gDNA background can be read from, and warn of one where little can.

    Each group reads its background from its own sequence between genes. A group without any has none, so without
    strands its unspliced RNA would be taken for gDNA. One whose longest stretch between genes is shorter than the
    longest fragment a scan keeps holds only its shorter fragments, and few of those.
    """
    names = list(dict.fromkeys(ref_groups.values()))
    if len(names) < 2:
        return
    from .calibration.region_arrays import RegionArrays, observable_pieces
    from .calibration.signature import RegionType, coarse_type_array

    refs = list(ref_groups)
    arrays = RegionArrays.from_frame(regions_df, {ref: i for i, ref in enumerate(refs)}, mask)
    piece_region, piece_len = observable_pieces(arrays)
    between = coarse_type_array(arrays.signature)[piece_region] == RegionType.INTERGENIC
    group_of_ref = np.array([names.index(ref_groups[ref]) for ref in refs])
    longest = np.zeros(len(names), dtype=np.int64)
    np.maximum.at(longest, group_of_ref[arrays.ref_id[piece_region[between]]], piece_len[between])
    none = [name for name, n in zip(names, longest, strict=True) if n == 0]
    if none:
        raise ValueError(
            f"reference group(s) {CONSTANTS.qc.examples(none, sep=', ')} have no sequence between genes, so they "
            "have no gDNA background of their own. Put a compact genome, such as a virus, into its host's group. "
            "Spike-in controls belong in a group with the genome too; name them to rigel quant with "
            "--rna-only-manifest."
        )
    wanted = BamScanConfig.max_frag_length
    sparse = [f"{name} ({n:,} bases)" for name, n in zip(names, longest, strict=True) if n < wanted]
    if sparse:
        logger.warning(
            "No stretch between genes is as long as the longest fragment a scan keeps, %s bases, in the reference "
            "group(s) %s (the longest stretch in brackets). Their gDNA background rests on little sequence; consider "
            "putting them into the group of the genome they came with.",
            f"{wanted:,}",
            CONSTANTS.qc.examples(sparse, sep=", "),
        )


# ---------------------------------------------------------------------------
# The annotation: references, transcripts and their nascent spans
# ---------------------------------------------------------------------------


def load_reference_lengths(fasta_file: str | Path) -> dict[str, int]:
    """Read reference names and lengths from a FASTA file's index (``samtools faidx``; pysam builds it when it is
    missing) rather than scanning the sequence.

    The lengths are read from the index's own text: pysam reports a length as a C int, clipped at 2^31 - 1. A reference
    longer than that is refused by name, since a coordinate is an int32 from the index to the scan, as it is in BAM.

    Returns
    -------
    dict[str, int]
        Ordered mapping from reference name to length.
    """
    fasta_file = str(fasta_file)
    with pysam.FastaFile(fasta_file) as fh:
        names = list(fh.references)
    with open(fasta_file + ".fai") as fai:
        indexed = dict(line.split("\t")[:2] for line in fai)
    ref_lengths = {name: int(indexed[name]) for name in names}
    longest = int(np.iinfo(np.int32).max)
    too_long = [name for name, length in ref_lengths.items() if length > longest]
    if too_long:
        listed = CONSTANTS.qc.examples(
            (f"{name} ({ref_lengths[name]:,} bp)" for name in too_long), sep="; "
        )
        raise ValueError(
            f"{len(too_long):,} reference(s) are longer than {longest:,} bp, the most an int32 coordinate "
            f"addresses (as in BAM): {listed}"
        )
    return ref_lengths


def _duplicate_transcript_groups(transcripts: list[Transcript]) -> dict[tuple, list[int]]:
    """Group transcripts by identical exon structure.

    Two transcripts are duplicates when they share reference, strand and sorted ``(start, end)`` exon tuple; no read
    data can distinguish them. Transcripts that share an intron chain but differ at a UTR end are not duplicates.

    Returns ``{(ref, strand, exon_tuple): [transcript list-index, ...]}`` for the groups of two or more. Exon-less
    transcripts are ignored.
    """
    from collections import defaultdict

    sig_to_idx: dict[tuple, list[int]] = defaultdict(list)
    for i, t in enumerate(transcripts):
        if not t.exons:
            continue
        exon_tuple = tuple(sorted((iv.start, iv.end) for iv in t.exons))
        sig_to_idx[(t.ref, int(t.strand), exon_tuple)].append(i)

    return {k: v for k, v in sig_to_idx.items() if len(v) > 1}


def _check_no_duplicate_transcripts(transcripts: list[Transcript]) -> None:
    """Raise ``ValueError`` if two transcripts share an identical exon structure (:func:`_duplicate_transcript_groups`).

    They must be resolved before indexing: in the GTF upstream, or with ``--collapse-duplicate-transcripts``.
    """
    duplicates = _duplicate_transcript_groups(transcripts)
    if not duplicates:
        return

    examples = []
    for (ref, strand, _exons), idxs in list(duplicates.items())[: CONSTANTS.qc.report_examples]:
        tids = [transcripts[i].t_id or f"<t_index={transcripts[i].t_index}>" for i in idxs]
        examples.append(f"  ({ref}, strand={strand}): {tids}")
    n_groups = len(duplicates)
    n_tx = sum(len(v) for v in duplicates.values())
    raise ValueError(
        f"GTF contains {n_groups} group(s) totalling {n_tx} transcript(s) "
        f"with identical exon coordinates. Such transcripts are "
        f"mathematically unidentifiable and must be collapsed before indexing.\n"
        f"Pass --collapse-duplicate-transcripts to have rigel drop them "
        f"automatically (keeping the lexicographically-smallest transcript ID per "
        f"group), or collapse them in the GTF upstream.\n"
        f"First {min(CONSTANTS.qc.report_examples, n_groups)} duplicate group(s):\n"
        + "\n".join(examples)
    )


def _collapse_duplicate_transcripts(transcripts: list[Transcript]) -> list[Transcript]:
    """Drop duplicate transcripts (:func:`_duplicate_transcript_groups`), keeping the lexicographically smallest ID per
    group and recording the dropped IDs as its aliases.

    Identical transcripts are unidentifiable, so the collapse is loss-free. Returns the filtered list in its original
    order (the input itself when there are no duplicates) and logs what was dropped.
    """
    duplicates = _duplicate_transcript_groups(transcripts)
    if not duplicates:
        return transcripts

    drop_idx: set[int] = set()
    examples: list[str] = []
    for (ref, strand, _exons), idxs in duplicates.items():
        keep = min(idxs, key=lambda i: transcripts[i].t_id or "")
        dropped = [i for i in idxs if i != keep]
        drop_idx.update(dropped)
        transcripts[keep].aliases = tuple(sorted(transcripts[i].t_id for i in dropped))
        if len(examples) < CONSTANTS.qc.report_examples:
            examples.append(
                f"  ({ref}, strand={strand}): kept {transcripts[keep].t_id!r}, "
                f"dropped {[transcripts[i].t_id for i in dropped]}"
            )

    logger.warning(
        "Collapsed %d duplicate transcript(s) across %d group(s) with identical exon "
        "coordinates (kept the lexicographically-smallest transcript ID per group).\n"
        "First %d group(s):\n%s",
        len(drop_idx),
        len(duplicates),
        min(CONSTANTS.qc.report_examples, len(duplicates)),
        "\n".join(examples),
    )
    return [t for i, t in enumerate(transcripts) if i not in drop_idx]


def _on_the_fasta(
    transcripts: list[Transcript], ref_lengths: dict[str, int], gtf_parse_mode: str
) -> list[Transcript]:
    """The transcripts that lie on the FASTA. One on a reference it lacks, before 0, or past a reference's end, is
    refused by name under strict parsing and dropped with a warning under warn-and-skip."""
    off = [
        t
        for t in transcripts
        if t.ref not in ref_lengths or t.start < 0 or t.end > ref_lengths[t.ref]
    ]
    if not off:
        return transcripts

    def where(t):
        if t.ref not in ref_lengths:
            return f"{t.t_id} on {t.ref}, which the FASTA lacks"
        if t.start < 0:
            return f"{t.t_id} starting at {t.ref}:{t.start:,}, before 0"
        return f"{t.t_id} ending at {t.ref}:{t.end:,}, past its end at {ref_lengths[t.ref]:,}"

    names = CONSTANTS.qc.examples((where(t) for t in off), sep="; ")
    if gtf_parse_mode == "strict":
        raise ValueError(f"{len(off):,} transcript(s) lie off the FASTA: {names}")
    logger.warning("Skipping %s transcript(s) that lie off the FASTA: %s", f"{len(off):,}", names)
    dropped = {id(t) for t in off}
    return [t for t in transcripts if id(t) not in dropped]


def _one_reference_per_gene(
    transcripts: list[Transcript], ref_lengths: dict[str, int] | None, gtf_parse_mode: str
) -> list[Transcript]:
    """The transcripts of each gene's one reference. A gene's row takes one reference and strand and spans its
    transcripts' extremes, so a gene on two references would span coordinates of both, and the annotation does not
    say which copy is the gene's own. Strict parsing refuses such a gene by name. Warn-and-skip keeps the copy on the
    longest reference, the earlier in the FASTA among equals, and drops the others with a warning: an alternate
    contig, a patch or an unplaced scaffold is a short stand-in for part of a chromosome. The choice is read off the
    FASTA's lengths, so a reader given none refuses in either mode."""
    refs: dict[str, list[str]] = {}
    for t in transcripts:
        on = refs.setdefault(t.g_id, [])
        if t.ref not in on:
            on.append(t.ref)
    split = {g_id: on for g_id, on in refs.items() if len(on) > 1}
    if not split:
        return transcripts
    if gtf_parse_mode == "strict" or ref_lengths is None:
        names = CONSTANTS.qc.examples(
            (f"{g_id} on {', '.join(on)}" for g_id, on in split.items()), sep="; "
        )
        why = (
            ""
            if gtf_parse_mode == "strict"
            else ". Which copy to keep is read off the FASTA's reference lengths, and this reader was given none"
        )
        raise ValueError(
            f"{len(split):,} gene(s) have transcripts on more than one reference: {names}{why}"
        )
    fasta_order = {ref: i for i, ref in enumerate(ref_lengths)}
    kept = {
        g_id: min(on, key=lambda ref: (-ref_lengths[ref], fasta_order[ref]))
        for g_id, on in split.items()
    }
    on_kept = [t for t in transcripts if kept.get(t.g_id, t.ref) == t.ref]
    names = CONSTANTS.qc.examples(
        (
            f"{g_id} kept on {kept[g_id]}, dropped on {', '.join(ref for ref in on if ref != kept[g_id])}"
            for g_id, on in split.items()
        ),
        sep="; ",
    )
    logger.warning(
        "%s gene(s) have transcripts on more than one reference. Each keeps its copy on the longest of them (the "
        "earlier in the FASTA among equals); skipping the %s transcript(s) on the others: %s",
        f"{len(split):,}",
        f"{len(transcripts) - len(on_kept):,}",
        names,
    )
    return on_kept


def read_transcripts(
    gtf_file: str | Path,
    *,
    gtf_parse_mode: GtfParseMode = "strict",
    collapse_duplicate_transcripts: bool = False,
    ref_lengths: dict[str, int] | None = None,
) -> list[Transcript]:
    """Parse a GTF file and return a sorted list of Transcript objects.

    Each transcript is assigned a sequential ``t_index`` and a ``g_index``
    (unique integer per ``g_id``). Transcripts are sorted by
    ``(ref, start, end, strand)`` so that downstream interval generation
    can process them in genomic order.

    Parameters
    ----------
    gtf_file : str or Path
        The annotation.
    gtf_parse_mode : {"strict", "warn-skip"}
        ``"strict"`` refuses a malformed record; ``"warn-skip"`` logs and skips it.
    collapse_duplicate_transcripts : bool
        Transcripts with identical exon structure raise ``ValueError`` when ``False`` (the default), and are collapsed
        by :func:`_collapse_duplicate_transcripts` when ``True``.
    ref_lengths : dict, optional
        The FASTA's references and lengths, in the FASTA's order. A transcript on a reference it lacks, or running
        past one's end, follows ``gtf_parse_mode``: strict refuses it by name, warn-and-skip drops it with a warning.
        A gene with transcripts on more than one reference is refused by name under strict parsing; warn-and-skip
        keeps its copy on the longest reference (:func:`_one_reference_per_gene`).

    Raises
    ------
    ValueError
        On duplicate transcripts when ``collapse_duplicate_transcripts`` is ``False``; under strict parsing, on a
        transcript off the FASTA; and on a gene with transcripts on more than one reference, under strict parsing or
        when ``ref_lengths`` is not given.
    """
    transcripts = Transcript.read_gtf(
        str(gtf_file),
        parse_mode=gtf_parse_mode,
    )
    if ref_lengths is not None:
        transcripts = _on_the_fasta(transcripts, ref_lengths, gtf_parse_mode)
    transcripts = _one_reference_per_gene(transcripts, ref_lengths, gtf_parse_mode)
    if gtf_parse_mode == "warn-skip":
        # A gene has one strand. There is no principled way to choose a strand
        # from conflicting transcripts, or to manufacture a second gene ID.
        strands: dict[str, Strand] = {}
        mixed = {t.g_id for t in transcripts if strands.setdefault(t.g_id, t.strand) != t.strand}
        if mixed:
            logger.warning(
                "Skipping all transcripts of %d gene(s) on more than one strand: %s",
                len(mixed),
                CONSTANTS.qc.examples(sorted(mixed), sep=", "),
            )
            transcripts = [t for t in transcripts if t.g_id not in mixed]

    if collapse_duplicate_transcripts:
        transcripts = _collapse_duplicate_transcripts(transcripts)
    else:
        _check_no_duplicate_transcripts(transcripts)

    # Assign integer indices
    g_id_to_index: dict[str, int] = {}
    for ti, t in enumerate(transcripts):
        t.t_index = ti
        if t.g_id not in g_id_to_index:
            g_id_to_index[t.g_id] = len(g_id_to_index)
        t.g_index = g_id_to_index[t.g_id]

    return transcripts


def transcripts_to_dataframe(transcripts: list[Transcript]) -> pd.DataFrame:
    """Convert a list of Transcript objects to a pandas DataFrame."""
    return pd.DataFrame(t.to_dict() for t in transcripts)


# -- Synthetic nascent spans: one entity per extent within a tolerance at both ends ---


def _linked_components(points: list[tuple[int, int]], tolerance: int) -> list[int]:
    """Each ``(start, end)`` point's component: two points whose starts and ends each lie within *tolerance* bp are
    linked, and a component is a connected set of links (union-find over a start-sorted sweep)."""
    parent = list(range(len(points)))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    order = sorted(range(len(points)), key=lambda i: points[i])
    for a, i in enumerate(order):
        for b in range(a + 1, len(order)):
            j = order[b]
            if points[j][0] - points[i][0] > tolerance:
                break
            if abs(points[j][1] - points[i][1]) <= tolerance:
                parent[find(i)] = find(j)
    return [find(i) for i in range(len(points))]


def _entity_labels(points: list[tuple[int, int]], tolerance: int) -> list[int]:
    """Each point's entity: its component (:func:`_linked_components`), then the components' envelopes linked again
    until no two envelopes lie within *tolerance* at both ends. An envelope takes its start from one member and its
    end from another, so two components no member of which is near the other's can still have near envelopes."""
    labels = _linked_components(points, tolerance)
    while True:
        ids = sorted(set(labels))
        position = {label: k for k, label in enumerate(ids)}
        envelope = [[np.iinfo(np.int64).max, np.iinfo(np.int64).min] for _ in ids]
        for (start, end), label in zip(points, labels):
            env = envelope[position[label]]
            env[0], env[1] = min(env[0], start), max(env[1], end)
        merged = _linked_components([(a, b) for a, b in envelope], tolerance)
        if len(set(merged)) == len(ids):
            return labels
        labels = [merged[position[label]] for label in labels]


def _merged_spans(
    transcripts: list[Transcript], tolerance: int
) -> tuple[dict[int, tuple], dict[tuple, int], dict[tuple, Transcript]]:
    """The nascent entities. On each reference and strand, every multi-exon transcript's extent and every
    single-exon transcript are points; points within *tolerance* at both ends are one entity, transitively
    (:func:`_entity_labels`). An entity holding a multi-exon transcript is a span, its multi-exon members'
    envelope. A single-exon transcript of the entity whose ends lie within *tolerance* of the span's own is that
    span: a single-exon transcript is its own nascent RNA, so no span equal to one is made; where several are, the one
    nearest the span, then the smallest ``t_id``. One that is near a member but not the span (a chain's far end) is not
    the span's equal and stands for nothing. Returns each multi-exon transcript's span key ``(ref, strand, start,
    end)`` by ``t_index``, each span's contributor count, and each span's single-exon transcript where it has one."""
    places: dict[tuple[str, int], list[Transcript]] = collections.defaultdict(list)
    for t in transcripts:
        places[(t.ref, int(t.strand))].append(t)
    t_to_span_key: dict[int, tuple] = {}
    contributors: dict[tuple, int] = {}
    single_exon: dict[tuple, Transcript] = {}
    for (ref, strand), members in places.items():
        labels = _entity_labels([(t.start, t.end) for t in members], tolerance)
        entities: dict[int, list[Transcript]] = collections.defaultdict(list)
        for t, label in zip(members, labels):
            entities[label].append(t)
        for entity in entities.values():
            multi = [t for t in entity if len(t.exons) >= 2]
            if not multi:
                continue
            key = (ref, strand, min(t.start for t in multi), max(t.end for t in multi))
            for t in multi:
                t_to_span_key[t.t_index] = key
            contributors[key] = contributors.get(key, 0) + len(multi)
            singles = [
                t
                for t in entity
                if len(t.exons) == 1
                and max(abs(t.start - key[2]), abs(t.end - key[3])) <= tolerance
            ]
            if singles:
                if key in single_exon:
                    singles.append(single_exon[key])
                single_exon[key] = min(
                    singles, key=lambda t: (max(abs(t.start - key[2]), abs(t.end - key[3])), t.t_id)
                )
    return t_to_span_key, contributors, single_exon


def _containing_transcripts(transcripts: list[Transcript], spans) -> dict[tuple, Transcript]:
    """The single-exon transcript that contains each span whole, beyond the tolerance (the first, by start then
    end, on the span's reference and strand): it carries the span too.

    Per place, the candidates sorted by start then end, with each prefix's largest end: the ones starting at or
    before the span's start are a prefix, and the first of them reaching its end is where that running maximum first
    does, so a span costs two binary searches."""
    by_place: dict[tuple[str, int], list[Transcript]] = collections.defaultdict(list)
    for t in transcripts:
        if len(t.exons) == 1:
            by_place[(t.ref, int(t.strand))].append(t)
    places = {}
    for place, candidates in by_place.items():
        candidates.sort(key=lambda t: (t.start, t.end))
        places[place] = (
            [t.start for t in candidates],
            list(itertools.accumulate((t.end for t in candidates), max)),
            candidates,
        )
    containing: dict[tuple, Transcript] = {}
    for span_key in spans:
        ref, strand, m_start, m_end = span_key
        if (ref, strand) not in places:
            continue
        starts, reach, candidates = places[(ref, strand)]
        eligible = bisect.bisect_right(starts, m_start)
        first = bisect.bisect_left(reach, m_end, 0, eligible)
        if first < eligible:
            containing[span_key] = candidates[first]
    return containing


#: Leads every synthetic nascent span's ``t_id``, followed by ``{ref}_{strand}_{start}_{end}``.
NASCENT_SPAN_PREFIX = "RIGEL_NASCENT_"


def _synthetic_span(span_key: tuple, n_contributors: int) -> Transcript:
    """The synthetic single-exon transcript over a merged span. It is gene-neutral: its sentinel ``g_id`` is its own
    ``t_id``, which keeps the ``g_id`` column non-null, and the index builder gives it a ``g_index`` of its own."""
    ref, strand, start, end = span_key
    t_id = f"{NASCENT_SPAN_PREFIX}{ref}_{strand}_{start}_{end}"
    return Transcript(
        ref=ref,
        strand=Strand(strand),
        exons=[Interval(start, end)],
        length=end - start,
        t_id=t_id,
        g_id=t_id,
        g_name="",
        g_type="nascent_rna",
        is_single_exon=True,
        is_synthetic=True,
        span_n_contributors=n_contributors,
    )


def create_nascent_spans(
    transcripts: list[Transcript],
    tolerance: int = IndexConfig.end_tolerance,
) -> tuple[list[Transcript], dict[int, tuple], dict[tuple, Transcript]]:
    """Create the synthetic nascent spans and detect their annotated equivalents.

    1. Each multi-exon transcript's extent and each single-exon transcript, on one reference and strand, are one
       entity with every other within *tolerance* bp at both ends, transitively (:func:`_merged_spans`); a span is
       its multi-exon members' envelope.
    2. A single-exon transcript of a span's entity whose ends lie within *tolerance* of the span's own is the span: a
       single-exon transcript is its own nascent RNA. A span no single-exon transcript is near is carried by one that
       contains it whole, if any
       (:func:`_containing_transcripts`). Either way its ``span_n_contributors`` counts the span's transcripts.
    3. Each span not carried becomes a synthetic single-exon ``Transcript`` (``is_synthetic``, ``is_single_exon``).
       Synthetics are gene-neutral (:func:`_synthetic_span`): a merged span may draw on transcripts of several genes,
       so inheriting one contributor's gene would be arbitrary; gene summaries are derived downstream from annotated
       contributors only.

    *transcripts* is the sorted transcript list, ``t_index`` already assigned. Returns ``(synthetics, t_to_span_key,
    carriers)``: the synthetics to append, in their spans' first-seen order (the caller assigns their ``t_index``
    and ``g_index``); each annotated multi-exon transcript's span key ``(ref, strand, start, end)``, by ``t_index``,
    from which the caller sets ``span_t_index``; and the annotated single-exon transcript carrying each carried span.
    """
    if not any(len(t.exons) >= 2 for t in transcripts):
        return [], {}, {}
    t_to_span_key, contributors, carriers = _merged_spans(transcripts, tolerance)
    carriers.update(
        _containing_transcripts(transcripts, [k for k in contributors if k not in carriers])
    )
    for span_key, s_tx in carriers.items():
        s_tx.span_n_contributors += contributors[span_key]
    synthetics = [
        _synthetic_span(span_key, n)
        for span_key, n in contributors.items()
        if span_key not in carriers
    ]
    logger.info(
        f"Nascent: {len(contributors)} merged spans "
        f"({len(carriers)} annotated equiv, "
        f"{len(synthetics)} synthetic)"
    )
    return synthetics, t_to_span_key, carriers


def _add_nascent_spans(transcripts: list[Transcript], tolerance: int) -> None:
    """Append the synthetic spans that model the transcripts' nascent RNA (:func:`create_nascent_spans`) and set
    every span entity's ``span_t_index``. Each synthetic gets a ``g_index`` of its own (they are gene-neutral), which
    keeps ``t.g_index == row in g_df`` and keeps synthetics out of annotated genes' summaries."""
    logger.info("[START] Creating synthetic nascent spans")
    synthetics, t_to_span_key, carriers = create_nascent_spans(transcripts, tolerance=tolerance)
    next_g_index = max((t.g_index for t in transcripts), default=-1) + 1
    span_entity_t_index: dict[tuple, int] = {}
    for i, syn in enumerate(synthetics):
        syn.t_index = len(transcripts) + i
        syn.g_index = next_g_index + i
        span_entity_t_index[(syn.ref, int(syn.strand), syn.start, syn.end)] = syn.t_index
    # A carried span's entity is the annotated single-exon transcript that carries it: near its ends, or containing it
    for span_key, equiv_tx in carriers.items():
        span_entity_t_index[span_key] = equiv_tx.t_index
        equiv_tx.span_t_index = equiv_tx.t_index
    for me_tidx, span_key in t_to_span_key.items():
        transcripts[me_tidx].span_t_index = span_entity_t_index.get(span_key, -1)
    transcripts.extend(synthetics)
    logger.info(f"[DONE] {len(synthetics)} synthetics added, {len(transcripts)} total transcripts")


def build_splice_sj(transcripts: list[Transcript]) -> pd.DataFrame:
    """Extract splice junctions (introns) from all transcripts.

    Each intron of each transcript produces one row.
    The resulting DataFrame is sorted by (ref, start, end, strand).
    """
    rows = [
        (t.ref, start, end, t.strand, t.t_index) for t in transcripts for start, end in t.introns()
    ]
    rows.sort(key=lambda sj: (sj[0], sj[1], sj[2], sj[3]))
    if not rows:
        return pd.DataFrame(
            {
                "ref": pd.Series(dtype=object),
                "start": pd.Series(dtype=np.int64),
                "end": pd.Series(dtype=np.int64),
                "strand": pd.Series(dtype=np.int64),
                "t_index": pd.Series(dtype=np.int64),
            }
        )
    return pd.DataFrame(rows, columns=["ref", "start", "end", "strand", "t_index"])


_POS_CANONICAL_MOTIFS = frozenset({("GT", "AG"), ("GC", "AG")})
_NEG_CANONICAL_MOTIFS = frozenset({("CT", "AC"), ("CT", "GC")})


#: The four runs of bases beside a junction, each read outward from it: exon 1's end, the intron's two ends, exon 2's
#: start. `junction_sequence` names two columns for each.
_FLANKS = ("exon_left", "intron_left", "intron_right", "exon_right")
_BASES = "ACGT"


def _junction_sequence_features(
    fasta_file: str | Path, sj_df: pd.DataFrame
) -> tuple[pd.DataFrame, dict[tuple[str, int, int], tuple[str, str]]]:
    """Read per-junction microhomology, flanking bases, and 2-bp splice-site dinucleotides in one FASTA pass."""
    cap = int(np.iinfo(np.uint8).max)
    held = np.iinfo(np.uint32).bits

    def run(a: str, b: str) -> int:
        n = 0
        for x, y in zip(a, b):
            if x != y or x not in _BASES:
                break
            n += 1
        return n

    def packed(seq: str) -> tuple[int, int]:
        codes = [_BASES.find(x) for x in seq[:held]]
        return (
            sum(code << 2 * i for i, code in enumerate(codes) if code >= 0),
            sum(1 << i for i, code in enumerate(codes) if code >= 0),
        )

    keys = sj_df[["ref", "start", "end"]].drop_duplicates()
    found: dict[tuple[str, int, int], tuple[int, ...]] = {}
    motifs: dict[tuple[str, int, int], tuple[str, str]] = {}
    if len(keys) > 0:
        with pysam.FastaFile(str(fasta_file)) as fh:
            for ref, s, e in zip(keys["ref"], keys["start"], keys["end"], strict=True):
                s_i, e_i = int(s), int(e)
                n = fh.get_reference_length(ref)
                around_s = fh.fetch(ref, max(s_i - cap, 0), min(s_i + cap, n)).upper()
                around_e = fh.fetch(ref, max(e_i - cap, 0), min(e_i + cap, n)).upper()
                ds, de = s_i - max(s_i - cap, 0), e_i - max(e_i - cap, 0)
                exon_left, intron_left = around_s[:ds][::-1], around_s[ds:]
                intron_right, exon_right = around_e[:de][::-1], around_e[de:]
                flanks = (exon_left, intron_left, intron_right, exon_right)
                found[(ref, s, e)] = (
                    run(exon_left, intron_right),
                    run(intron_left, exon_right),
                    *itertools.chain.from_iterable(map(packed, flanks)),
                )
                if 0 <= s_i and e_i <= n and e_i - s_i >= 4:
                    donor = around_s[ds : ds + 2]
                    acceptor = around_e[de - 2 : de]
                    motifs[(ref, s_i, e_i)] = (
                        (donor, acceptor) if len(donor) == 2 and len(acceptor) == 2 else ("", "")
                    )
                else:
                    motifs[(ref, s_i, e_i)] = ("", "")
    rows = [found[k] for k in zip(sj_df["ref"], sj_df["start"], sj_df["end"], strict=True)]
    columns = {"microhomology_left": np.uint8, "microhomology_right": np.uint8}
    for flank in _FLANKS:
        columns |= {flank: np.uint64, f"{flank}_known": np.uint32}
    sequence_df = pd.DataFrame(
        {
            name: np.array([r[j] for r in rows], dtype=dtype)
            for j, (name, dtype) in enumerate(columns.items())
        },
        index=sj_df.index,
    )
    return sequence_df, motifs


def junction_sequence(fasta_file: str | Path, sj_df: pd.DataFrame) -> pd.DataFrame:
    """Each junction's microhomology and the bases beside it, read from the genome, row by row with ``sj_df``.

    For an intron ``[s, e)`` four runs of bases are read outward from the junction, case ignored: ``exon_left``, exon 1
    from its end, base ``i`` at ``genome[s - 1 - i]``; ``intron_left``, the intron from its start, ``genome[s + i]``;
    ``intron_right``, the intron from its end, ``genome[e - 1 - i]``; and ``exon_right``, exon 2 from its start,
    ``genome[e + i]``.

    - ``microhomology_left``, ``microhomology_right`` (uint8): how many bases from the junction ``exon_left`` and
      ``intron_right``, and ``intron_left`` and ``exon_right``, are one of A, C, G or T alike, held at the column's
      largest value. A read's block beyond the junction within it is, base for base, also the block read contiguously,
      so it proves no splice.
    - Each run's first bases (uint64): base ``i`` in bits ``2i`` and ``2i + 1``, A, C, G and T as 0 to 3. Its ``_known``
      column (uint32) has bit ``i`` set where base ``i`` is one of these; an ambiguous base, or one past the
      reference's end, is not.
    """
    sequence_df, _ = _junction_sequence_features(fasta_file, sj_df)
    return sequence_df


def junction_agreement(sj_df: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """``(left, right)`` uint32: bit ``i`` set where base ``i`` into the intron is the exon's across the junction, from
    exon 2 and from exon 1 (:func:`junction_sequence`'s runs). A transcript whose molecule is spliced at the junction
    reads a block's bases entering the intron as the exon's across, so each not shared is a mismatch of the read against
    it."""

    def shared(intron: str, exon: str) -> np.ndarray:
        differ = sj_df[intron].to_numpy(np.uint64) ^ sj_df[exon].to_numpy(np.uint64)
        known = (sj_df[f"{intron}_known"] & sj_df[f"{exon}_known"]).to_numpy(np.uint32)
        out = np.zeros(len(sj_df), dtype=np.uint32)
        for i in range(np.iinfo(np.uint32).bits):
            same = (differ >> np.uint64(2 * i)) & np.uint64(3) == 0
            out |= same.astype(np.uint32) << np.uint32(i)
        return out & known

    return shared("intron_right", "exon_left"), shared("intron_left", "exon_right")


def spliced_sequence_digests(
    fasta_file: str | Path, transcripts: list[Transcript]
) -> list[bytes | None]:
    """Each transcript's SHA-256 over its spliced sequence from 5' to 3' in upper case; ``None`` for a synthetic span.
    Two transcripts have one digest exactly when no read of a whole molecule can tell them apart. Kept as 32 bytes, for
    nothing compresses them and their hex is as long again."""
    digests: list[bytes | None] = [None] * len(transcripts)
    by_ref: dict[str, list[int]] = {}
    for i, t in enumerate(transcripts):
        if not t.is_synthetic:
            by_ref.setdefault(t.ref, []).append(i)
    with pysam.FastaFile(str(fasta_file)) as fh:
        for ref, members in by_ref.items():
            bases = fh.fetch(ref).upper().encode("ascii")
            for i in members:
                t = transcripts[i]
                seq = b"".join(bases[exon.start : exon.end] for exon in t.exons)
                if t.strand == Strand.NEG:
                    seq = seq.translate(DNA_COMPLEMENT)[::-1]
                digests[i] = hashlib.sha256(seq).digest()
    return digests


def _wrong_strand_genes(
    t_df: pd.DataFrame,
    g_df: pd.DataFrame,
    sj_df: pd.DataFrame,
    motifs: dict[tuple[str, int, int], tuple[str, str]],
) -> dict:
    """Identify annotated genes whose unique introns carry more canonical opposite-strand splice motifs than
    annotated-strand motifs (GT..AG / GC..AG on ``+`` vs CT..AC / CT..GC on ``-``). Warning/provenance only:
    nothing is altered or dropped."""
    if sj_df.empty:
        return {"count": 0, "genes": []}

    t_to_g = t_df["g_index"].to_numpy(dtype=np.int64)
    g_info = {
        int(row.g_index): (str(row.g_id), str(row.g_name), str(row.ref), int(row.strand))
        for row in g_df.itertuples(index=False)
        if not bool(row.is_synthetic)
    }

    seen: set[tuple[int, str, int, int]] = set()
    counts: dict[int, list[int]] = {}
    for ref, s, e, t_idx in zip(
        sj_df["ref"], sj_df["start"], sj_df["end"], sj_df["t_index"], strict=True
    ):
        g_idx = int(t_to_g[int(t_idx)])
        info = g_info.get(g_idx)
        if info is None:
            continue
        strand = info[3]
        if strand not in (int(Strand.POS), int(Strand.NEG)):
            continue
        key = (g_idx, str(ref), int(s), int(e))
        if key in seen:
            continue
        seen.add(key)
        motif = motifs.get((key[1], key[2], key[3]), ("", ""))
        is_pos = motif in _POS_CANONICAL_MOTIFS
        is_neg = motif in _NEG_CANONICAL_MOTIFS
        if not (is_pos or is_neg):
            continue
        pair = counts.setdefault(g_idx, [0, 0])
        if strand == int(Strand.POS):
            pair[0 if is_pos else 1] += 1
        else:
            pair[0 if is_neg else 1] += 1

    flagged = []
    for g_idx, (n_ann, n_opp) in counts.items():
        if n_opp > n_ann:
            g_id, g_name, ref, strand = g_info[g_idx]
            flagged.append(
                {
                    "gene_id": g_id,
                    "gene_name": g_name,
                    "ref": ref,
                    "strand": Strand(strand).to_str(),
                    "introns_annotated_strand": n_ann,
                    "introns_opposite_strand": n_opp,
                }
            )
    flagged.sort(key=lambda g: (-g["introns_opposite_strand"], g["ref"], g["gene_id"]))
    return {"count": len(flagged), "genes": flagged}


def write_bed12(
    transcripts: list[Transcript],
    bed_path: str | Path,
) -> Path:
    """Write transcripts as BED12 for minimap2 ``-j`` annotation.

    Each transcript with exons becomes one BED12 line, one block per exon.
    Coordinates are already 0-based half-open (BED convention).

    Parameters
    ----------
    transcripts : list of Transcript
        Transcripts to write (must have exons populated).
    bed_path : str or Path
        Output BED12 file path.

    Returns
    -------
    Path
        The written BED12 file path.
    """
    bed_path = Path(bed_path)
    with open(bed_path, "w") as fh:
        for t in transcripts:
            if not t.exons:
                continue
            ref = t.ref
            ref_start = t.exons[0].start
            ref_end = t.exons[-1].end
            name = t.t_id or "."
            score = 0
            strand = t.strand.to_str()
            thick_start = ref_start
            thick_end = ref_end
            rgb = "0"
            block_count = len(t.exons)
            block_sizes = ",".join(str(e.end - e.start) for e in t.exons)
            block_starts = ",".join(str(e.start - ref_start) for e in t.exons)
            fh.write(
                f"{ref}\t{ref_start}\t{ref_end}\t{name}\t"
                f"{score}\t{strand}\t{thick_start}\t{thick_end}\t"
                f"{rgb}\t{block_count}\t{block_sizes}\t{block_starts}\n"
            )
    return bed_path


def _gen_transcript_intervals(t: Transcript) -> Iterator[AnnotatedInterval]:
    """Yield exon and transcript-span intervals for a single transcript.

    Each exon produces an EXON interval.  One TRANSCRIPT interval spans
    the full transcript ``[first_exon.start, last_exon.end)``. Only annotated
    transcripts reach it (:func:`iter_reference_layout` filters the synthetic
    spans out): the C++ resolver derives a synthetic candidate from the
    transcripts a fragment hits, through each one's ``span_t_index``.
    """
    # Exons
    for e in t.exons:
        yield AnnotatedInterval(t.ref, e.start, e.end, t.strand, IntervalType.EXON, t.t_index)
    # One transcript span
    if t.exons:
        yield AnnotatedInterval(
            t.ref, t.exons[0].start, t.exons[-1].end, t.strand, IntervalType.TRANSCRIPT, t.t_index
        )


@dataclass(frozen=True, slots=True)
class IntergenicSpan:
    """A reference span containing no real (non-synthetic) transcript.

    Half-open coordinates ``[start, end)``.
    """

    start: int
    end: int


@dataclass(frozen=True, slots=True)
class GenicSpan:
    """A reference span covered by one connected (strand-agnostic) transcript cluster.

    ``transcripts`` is the cluster's transcript list in input order; it
    is strand-agnostic and excludes the synthetic spans, which
    :func:`iter_reference_layout` filters out.
    """

    start: int
    end: int
    transcripts: tuple = field(default_factory=tuple)


def iter_reference_layout(
    ref_length: int,
    transcripts: list[Transcript],
) -> Iterator["IntergenicSpan | GenicSpan"]:
    """Yield interleaved ``IntergenicSpan`` / ``GenicSpan`` tiling [0, ref_length).

    ``transcripts`` is the per-reference list (already filtered to one
    reference), and **must be sorted by ``(start, end)``**. Synthetic
    transcripts are excluded from the sweep so they cannot coalesce
    real genic spans.

    Invariants:
      - Spans alternate (no two intergenic in a row) and tile the
        reference exactly with no gaps and no overlaps.
      - Each ``GenicSpan`` contains at least one (non-synthetic)
        transcript with at least one exon.
      - If the reference contains no real transcripts, a single
        ``IntergenicSpan(0, ref_length)`` is yielded (when
        ``ref_length > 0``).
    """
    real_ts = [t for t in transcripts if not t.is_synthetic]

    if not real_ts:
        if ref_length > 0:
            yield IntergenicSpan(0, ref_length)
        return

    cursor = 0
    cluster_start = real_ts[0].start
    cluster_end = real_ts[0].end
    cluster: list[Transcript] = [real_ts[0]]

    for t in real_ts[1:]:
        if t.start > cluster_end:
            # Close current cluster.
            if cursor < cluster_start:
                yield IntergenicSpan(cursor, cluster_start)
            yield GenicSpan(cluster_start, cluster_end, tuple(cluster))
            cursor = cluster_end
            cluster_start = t.start
            cluster_end = t.end
            cluster = [t]
        else:
            if t.end > cluster_end:
                cluster_end = t.end
            cluster.append(t)

    # Final cluster.
    if cursor < cluster_start:
        yield IntergenicSpan(cursor, cluster_start)
    yield GenicSpan(cluster_start, cluster_end, tuple(cluster))
    if cluster_end < ref_length:
        yield IntergenicSpan(cluster_end, ref_length)


def _emit_genomic_intervals(
    ref: str,
    layout: Iterator["IntergenicSpan | GenicSpan"],
) -> Iterator[AnnotatedInterval]:
    """Convert a per-reference layout stream into ``AnnotatedInterval`` rows.

    Each ``IntergenicSpan`` becomes one INTERGENIC interval. Each
    ``GenicSpan`` is decomposed via :func:`_gen_transcript_intervals`
    (per-exon EXON intervals plus one TRANSCRIPT span per transcript).
    The synthetic spans never reach it: :func:`iter_reference_layout` filters them out.
    """
    for span in layout:
        if isinstance(span, IntergenicSpan):
            yield AnnotatedInterval(ref, span.start, span.end)
        else:
            assert isinstance(span, GenicSpan)
            for tc in span.transcripts:
                yield from _gen_transcript_intervals(tc)


def _group_transcripts_by_ref(
    transcripts: list[Transcript],
    ref_lengths: dict[str, int],
) -> dict[str, list[Transcript]]:
    """Group transcripts by reference, validating each ref appears in ``ref_lengths``."""
    ref_transcripts: dict[str, list[Transcript]] = collections.defaultdict(list)
    for t in transcripts:
        if t.ref not in ref_lengths:
            raise ValueError(
                f"Transcript {t.t_id} has reference '{t.ref}' not found in the FASTA index"
            )
        ref_transcripts[t.ref].append(t)
    return ref_transcripts


def build_index_artifacts(
    transcripts: list[Transcript],
    ref_lengths: dict[str, int],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Build ``intervals.feather`` and the splice graph (``regions`` + ``boundaries``).

    The per-reference layout (intergenic / genic spans) feeds only the annotated interval table
    (:func:`_emit_genomic_intervals`); the calibration partition is built separately, by
    :func:`rigel.calibration.splice_graph.build_splice_graph`.

    Returns ``(intervals_df, regions_df, edges_df)``, typed per the on-disk schemas. ``intervals_df``
    carries the columns of :class:`AnnotatedInterval`, sorted by ``(ref, start, end, strand)``.

    Transcripts must be sorted by ``(ref, start, end)``.
    """
    from .calibration.splice_graph import build_splice_graph, validate_graph

    ref_transcripts = _group_transcripts_by_ref(transcripts, ref_lengths)

    intervals: list[AnnotatedInterval] = []

    for ref, ref_length in ref_lengths.items():
        layout = iter_reference_layout(ref_length, ref_transcripts.get(ref, []))
        intervals.extend(_emit_genomic_intervals(ref, layout))

    intervals.sort(key=lambda iv: (iv.ref, iv.start, iv.end, iv.strand))
    iv_df = pd.DataFrame(intervals, columns=AnnotatedInterval._fields)
    regions_df, edges_df = build_splice_graph(transcripts, ref_lengths)
    validate_graph(regions_df, edges_df, ref_lengths, transcripts=transcripts)
    return iv_df, regions_df, edges_df


# ---------------------------------------------------------------------------
# Build steps
# ---------------------------------------------------------------------------


# Include every mirror even with --no-tsv, since rebuilding removes stale ones.
_INDEX_MIRRORS = {
    REF_LENGTHS_FEATHER: REF_LENGTHS_TSV,
    TRANSCRIPTS_FEATHER: TRANSCRIPTS_TSV,
    TRANSCRIPT_ALIASES_FEATHER: TRANSCRIPT_ALIASES_TSV,
    SJ_FEATHER: SJ_TSV,
    INTERVALS_FEATHER: INTERVALS_TSV,
    REGIONS_FEATHER: REGIONS_TSV,
    EDGES_FEATHER: EDGES_TSV,
    UNOBSERVABLE_FEATHER: UNOBSERVABLE_TSV,
    MAPPABILITY_FEATHER: MAPPABILITY_TSV,
}
_INDEX_PRODUCTS = (MANIFEST_JSON, *_INDEX_MIRRORS, *_INDEX_MIRRORS.values())


def _directory_stat_manifest(path: Path) -> tuple[tuple[str, os.stat_result], ...]:
    """Snapshot relative paths and stat metadata for every regular file under *path*."""
    resolved = path.resolve()
    files = sorted(p for p in resolved.rglob("*") if p.is_file())
    return tuple((str(p.relative_to(resolved)), p.stat()) for p in files)


def _dir_unchanged(
    before: os.stat_result | None,
    after: os.stat_result | None,
    before_entries: tuple[tuple[str, os.stat_result], ...],
    after_entries: tuple[tuple[str, os.stat_result], ...],
    record: dict | None,
) -> bool:
    """Compare a directory input via its per-file stat manifest before falling back to re-hashing."""
    if before is None or after is None:
        return before is after
    if (
        not os.path.samestat(before, after)
        or before.st_mtime_ns != after.st_mtime_ns
        or len(before_entries) != len(after_entries)
    ):
        return False
    ctime_changed = before.st_ctime_ns != after.st_ctime_ns
    for (b_rel, b_st), (a_rel, a_st) in zip(before_entries, after_entries, strict=True):
        if (
            b_rel != a_rel
            or not os.path.samestat(b_st, a_st)
            or b_st.st_size != a_st.st_size
            or b_st.st_mtime_ns != a_st.st_mtime_ns
        ):
            return False
        if b_st.st_ctime_ns != a_st.st_ctime_ns:
            ctime_changed = True
    if not ctime_changed:
        return True
    return record is not None and source_record(record["path"]) == record


def _unchanged(
    before: os.stat_result | None, after: os.stat_result | None, record: dict | None
) -> bool:
    """Check identity first. NFS can advance ctime alone on a newly closed file."""
    if before is None or after is None:
        return before is after
    if (
        not os.path.samestat(before, after)
        or before.st_size != after.st_size
        or before.st_mtime_ns != after.st_mtime_ns
    ):
        return False
    if not stat.S_ISDIR(after.st_mode) and before.st_ctime_ns == after.st_ctime_ns:
        return True
    # A same-size rewrite can restore mtime. Compare bytes on a ctime change.
    return record is not None and source_record(record["path"]) == record


@dataclass(frozen=True, slots=True)
class _BuildSnapshot:
    sources: dict[str, os.stat_result]
    manifest: os.stat_result | None
    #: The permissions a new manifest may have: the earlier one's, or the narrowest of the tables an interrupted
    #: rebuild left behind; ``None`` in a directory that holds no index.
    manifest_mode: int | None = None
    dir_entries: dict[str, tuple[tuple[str, os.stat_result], ...]] = field(default_factory=dict)

    def record(self, inputs: dict[str, Path], output_dir: Path) -> dict[str, dict]:
        """Capture the manifest's source digests before parsing, and guard sidecars and any earlier index."""
        # A CLI configuration supplied through a pipe has already been consumed.
        records = {
            key: source_record(path)
            for key, path in inputs.items()
            if key != "--config" or stat.S_ISREG(self.sources[key].st_mode)
        }
        if self.manifest is not None:
            records[MANIFEST_JSON] = source_record(output_dir / MANIFEST_JSON)
        return records

    def verify(
        self, previous: "_BuildSnapshot", output_dir: Path, records: dict[str, dict]
    ) -> None:
        # Another writer can finish during parsing, before this writer takes its lock.
        if not _unchanged(previous.manifest, self.manifest, records.get(MANIFEST_JSON)):
            raise OSError(
                f"Index {output_dir} changed during construction. Check the new index before retrying."
            )
        for key, info in self.sources.items():
            if key == "--config" and not stat.S_ISREG(previous.sources[key].st_mode):
                continue
            if stat.S_ISDIR(info.st_mode):
                unchanged = _dir_unchanged(
                    previous.sources[key],
                    info,
                    previous.dir_entries.get(key, ()),
                    self.dir_entries.get(key, ()),
                    records.get(key),
                )
            else:
                unchanged = _unchanged(previous.sources[key], info, records.get(key))
            if not unchanged:
                raise ValueError(f"{key} input changed during index construction")


def _is_rigel_index_manifest(path: Path) -> bool:
    """Whether *path* holds a readable JSON object carrying Rigel index provenance keys."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    if not isinstance(data, dict):
        return False
    fv = data.get("format_version")
    return (
        isinstance(fv, int)
        and not isinstance(fv, bool)
        and isinstance(data.get("rigel_version"), str)
        and isinstance(data.get("sources"), dict)
    )


def _inspect_build(
    output_dir: Path, inputs: dict[str, Path], *, verify_foreign: bool = True
) -> _BuildSnapshot:
    """Validate every destination and capture the versions of inputs and any earlier index."""
    from .outputs import OutputConflictError, SUMMARY

    if output_dir.exists() and not os.access(output_dir, os.R_OK | os.W_OK | os.X_OK):
        raise PermissionError(
            f"Index directory {output_dir} must be readable, writable and searchable"
        )
    if os.path.lexists(output_dir / SUMMARY):
        raise OutputConflictError(
            f"Refusing to build an index in {output_dir}: it holds a rigel quant run ({SUMMARY}). "
            "Choose a separate directory."
        )
    sources = {key: path.stat() for key, path in inputs.items()}
    dir_entries: dict[str, tuple[tuple[str, os.stat_result], ...]] = {}
    for key, info in sources.items():
        if stat.S_ISDIR(info.st_mode):
            if output_dir.resolve().is_relative_to(inputs[key].resolve()):
                raise ValueError(
                    f"Index directory {output_dir} is inside {key} input {inputs[key]}"
                )
            dir_entries[key] = _directory_stat_manifest(inputs[key])

    manifest = manifest_mode = None
    for name in (LOCK, *_INDEX_PRODUCTS):
        path = output_dir / name
        try:
            entry = path.lstat()
        except FileNotFoundError:
            continue
        if not stat.S_ISREG(entry.st_mode):
            raise OSError(f"Refusing to replace non-regular index entry {path}")
        for key, info in sources.items():
            if os.path.samestat(entry, info):
                raise ValueError(f"Index entry {path} collides with {key} input {inputs[key]}")
        if name == MANIFEST_JSON:
            if verify_foreign and entry.st_size > 0 and not _is_rigel_index_manifest(path):
                raise OutputConflictError(
                    f"Refusing to overwrite {path}: it is not a rigel index manifest."
                )
            manifest = entry
        elif name != LOCK:
            mode = stat.S_IMODE(entry.st_mode)
            manifest_mode = mode if manifest_mode is None else manifest_mode & mode
    if manifest is not None:
        manifest_mode = stat.S_IMODE(manifest.st_mode)
    return _BuildSnapshot(sources, manifest, manifest_mode, dir_entries)


@dataclass(frozen=True, slots=True)
class _TableWriter:
    """Publishes each index table atomically as Feather, with its TSV mirror when enabled (removing stale mirrors
    when disabled)."""

    output_dir: Path
    compression: str
    write_tsv: bool

    def __call__(self, df: pd.DataFrame, feather_name: str) -> None:
        from .outputs import publish

        publish(
            self.output_dir / feather_name,
            lambda tmp: df.to_feather(tmp, compression=self.compression),
        )
        tsv_path = self.output_dir / _INDEX_MIRRORS[feather_name]
        if self.write_tsv:
            # the digests are bytes, which a reader of text wants in hex
            text = df
            if "sequence_sha256" in df:
                text = df.assign(sequence_sha256=[x and x.hex() for x in df["sequence_sha256"]])
            publish(tsv_path, lambda tmp: text.to_csv(tmp, sep="\t", index=False))
        else:
            tsv_path.unlink(missing_ok=True)


@dataclass(frozen=True, slots=True)
class _GenomeInputs:
    """What the build reads of the genome: the references, the unobservable mask, and the manifest's record of the
    alignable store, ``None`` without one (`rigel.observable`)."""

    ref_lengths: dict[str, int]
    mask: pd.DataFrame
    store: dict | None

    @property
    def masked_bases(self) -> int:
        return int((self.mask["end"] - self.mask["start"]).sum())

    @property
    def genome_bases(self) -> int:
        return int(sum(self.ref_lengths.values()))


def _read_genome(fasta_file: str | Path, alignable_zarr_path: str | Path | None) -> _GenomeInputs:
    """The references and the mask, each read and checked before the first write: a store that cannot be read, is
    incomplete, or was built for other references or another assembly refuses the build and leaves the index it would
    replace intact."""
    logger.info(f"[START] Loading references from {fasta_file}")
    ref_lengths = load_reference_lengths(fasta_file)
    logger.info(f"[DONE] Read {len(ref_lengths)} references")

    from .observable import mask_from_fasta, store_record

    store = None if alignable_zarr_path is None else store_record(alignable_zarr_path, ref_lengths)
    logger.info("[START] Recording the reference's gaps")
    genome = _GenomeInputs(ref_lengths, mask_from_fasta(fasta_file, ref_lengths), store)
    logger.info(
        f"[DONE] {len(genome.mask):,} gaps: {genome.masked_bases:,} of {genome.genome_bases:,} bp"
    )
    return genome


def _ribosomal_copies(fasta_file) -> tuple[list[str], dict[Copy, list]]:
    """The genome's references, and the copies of the ribosomal RNA repeat they hold (:func:`~.rrna.scan_genome`)."""
    with open_genome(fasta_file) as genome:
        # a reference too long for a coordinate is refused before the genome is searched
        refs = list(load_reference_lengths(fasta_file))
        logger.info("[START] Looking for copies of the ribosomal RNA repeat in the genome")
        found = scan_genome(genome, load_units())
    logger.info("[DONE] %s", counted(len(found), "copy", "copies"))
    return refs, found


def _without_ribosomal_genes(found: dict[Copy, list], exons: Exons, gtf_file) -> tuple[dict, str]:
    """The manifest's record of the genome's ribosomal RNA, and the message for the RNAs of it that have no gene.

    The genes that count as missing are those `rigel rrna` would add. The record holds the number of copies of the repeat,
    the places where an RNA has none, at how many copies 18S and 28S have one together and none each, and at how many of
    the copies with all RNAs the whole unit, spacers included, has none, or the opposite strand. The last three give a
    warning and no refusal: by the first RNA is still counted as RNA, and the others matter to total RNA libraries alone."""
    genes = missing_genes(found, exons)
    missing = lacking_rnas(genes)
    lacking = {gene.copy for gene in genes if gene.rna in RNAS}
    others = [gene.rna for gene in genes if gene.copy not in lacking]
    record = {
        "copies": len(found),
        "unmodelled": missing,
        "without_own_genes": sum(map(exons.share, found)),
        "without_whole_unit": others.count(PRECURSOR),
        "without_other_strand": others.count(None),
    }
    what = (
        f"The genome holds {counted(len(found), 'copy', 'copies')} of the ribosomal RNA repeat, whole or in part, and the "
        f"annotation {gtf_file} lacks genes for the RNA of {len(missing)} of them "
        f"({CONSTANTS.qc.examples(missing, sep='; ')})."
    )
    turned = sum(copy.turned(exons) for copy in found)
    if turned:
        what += (
            f" At {turned} of these it has an exon on the opposite strand only. If that is meant to be the ribosomal "
            "gene, its strand is wrong."
        )
    return record, (
        f"{what} Ribosomal RNA is most of the RNA in a cell, and without its genes it is counted as gDNA and as the "
        "nascent RNA of the genes around it."
    )


def _require_ribosomal_genes(
    found: dict[Copy, list], refs: list[str], fasta_file, gtf_file
) -> None:
    """Refuse an annotation without a gene for an RNA of a copy. The exons alone decide, and reading them takes a fraction
    of the time the whole annotation does."""
    check_annotation(gtf_file, refs)
    exons, _ = read_annotation(gtf_file, {copy.ref for copy in found})
    record, what = _without_ribosomal_genes(found, exons, gtf_file)
    if record["unmodelled"]:
        raise ValueError(
            f"{what}\nAdd the genes that are missing, then index the new annotation. Those it has stay as they are:\n\n"
            f"    rigel rrna --fasta {fasta_file} --gtf {gtf_file} -o annotation_with_rrna.gtf\n\n"
            "For libraries without ribosomal RNA, --allow-missing-rrna builds the index as it is."
        )


def _ribosomal_record(
    found: dict[Copy, list], transcripts: list[Transcript], gtf_file, allow_missing: bool
) -> dict:
    """The manifest's record of the genome's ribosomal RNA (:func:`_without_ribosomal_genes`), by the transcripts read."""
    refs = {copy.ref for copy in found}
    exons = Exons(
        (t.ref, t.strand, e.start, e.end) for t in transcripts if t.ref in refs for e in t.exons
    )
    record, what = _without_ribosomal_genes(found, exons, gtf_file)
    if record["unmodelled"]:
        if not allow_missing:
            raise ValueError(
                f"{what}\nIt holds records of these genes, but they were skipped as malformed (see the warnings above). "
                "Take them out, then add the genes with 'rigel rrna'."
            )
        logger.warning(
            "%s --allow-missing-rrna was given, so the index is built without them.", what
        )
    if message := shortfall(record):
        logger.warning(message)
    return record


def _build_manifest(
    sources: dict[str, dict | None],
    build_flags: dict,
    genome: _GenomeInputs,
    ribosomal: dict,
    wrong_strand_genes: dict | None = None,
) -> dict:
    """Build ``manifest.json``'s payload: everything needed to rebuild this index — each source's path, size and
    digest (``null`` for an alignable store not supplied), every flag with its default written out, so a rebuild need
    not know this version's defaults, what the mask is and how much of the reference it holds, where the genome holds
    ribosomal RNA (:func:`_ribosomal_record`), and any annotated genes whose splice motifs favour the opposite strand."""
    return {
        "format_version": INDEX_FORMAT_VERSION,
        "rigel_version": _rigel_version(),
        # `null`, never omitted: null says "no store was supplied", a missing key would say the field is unknown
        "sources": sources,
        "build_flags": build_flags,
        # the runs are `unobservable.feather`
        "observable": {
            "rule": f"no gap of the reference: {CONSTANTS.fragment_length.min_gap_bases} or more N or n in a row",
            "unobservable_bases": genome.masked_bases,
            "observable_bases": genome.genome_bases - genome.masked_bases,
        },
        # the shares are `mappability.feather`; `null` without a store
        "mappability": genome.store,
        "ribosomal": ribosomal,
        "wrong_strand_genes": wrong_strand_genes or {"count": 0, "genes": []},
    }


def _publish_manifest(output_dir: Path, manifest: dict, prior_mode: int | None) -> None:
    """Publish ``manifest.json`` atomically via a temporary sibling rename."""
    from .outputs import publish

    def _dump(tmp: Path) -> None:
        with open(tmp, "w") as fh:
            json.dump(manifest, fh, indent=2, sort_keys=True)

    publish(output_dir / MANIFEST_JSON, _dump, prior_mode=prior_mode)


# ---------------------------------------------------------------------------
# Load steps
# ---------------------------------------------------------------------------

#: The files every index has, checked before any is read. The alias table is optional and read only on demand.
_REQUIRED_FILES = tuple(name for name in _INDEX_MIRRORS if name != TRANSCRIPT_ALIASES_FEATHER)

#: The transcript table's integer columns, each held at its narrowest safe dtype.
_TRANSCRIPT_INT_DTYPES = {
    "strand": np.int8,
    "t_index": np.int32,
    "g_index": np.int32,
    "span_t_index": np.int32,
    "span_n_contributors": np.int32,
    "length": np.int32,
}


def _load_aliases(index_dir: Path) -> dict[str, list[str]]:
    """``{kept t_id: [dropped t_ids]}``: the duplicates the index folded into each transcript it kept."""
    aliases: dict[str, list[str]] = {}
    alias_path = index_dir / TRANSCRIPT_ALIASES_FEATHER
    if alias_path.exists():
        columns = pd.read_feather(alias_path)[["dropped_t_id", "kept_t_id"]]
        for dropped, kept in columns.itertuples(index=False):
            aliases.setdefault(str(kept), []).append(str(dropped))
    return aliases


def _checked_manifest(index_dir: str) -> dict:
    """The index's manifest, refused when absent or of another format version, and every required file present."""
    manifest = load_manifest(index_dir)
    if manifest is None:
        raise IndexLoadError(
            f"Index at {index_dir} has no manifest.json. "
            f"Rebuild the index (rigel index --fasta ... --gtf ...). "
            f"Older indexes are not supported."
        )
    raw_version = manifest.get("format_version", -1)
    if isinstance(raw_version, bool) or not isinstance(raw_version, int):
        raise IndexLoadError(
            f"Index at {index_dir} has invalid format_version={raw_version!r}. "
            f"Rebuild: rigel index --fasta ... --gtf ... -o {index_dir}"
        )
    on_disk_version = raw_version
    if on_disk_version != INDEX_FORMAT_VERSION:
        built_by = manifest.get("rigel_version")
        built_str = f" (built by rigel {built_by})" if built_by else ""
        raise IndexLoadError(
            f"Index at {index_dir} has format_version={on_disk_version}"
            f"{built_str}, but this rigel build (v{_rigel_version()}) "
            f"requires {INDEX_FORMAT_VERSION}. "
            f"Rebuild: rigel index --fasta ... --gtf ... -o {index_dir}"
        )
    missing = [
        name for name in _REQUIRED_FILES if not os.path.exists(os.path.join(index_dir, name))
    ]
    if missing:
        raise IndexLoadError(
            f"Index at {index_dir} is missing {', '.join(missing)}. "
            f"Rebuild the index (rigel index --fasta ... --gtf ... -o {index_dir})."
        )
    return manifest


def _load_transcript_table(index_dir: str) -> pd.DataFrame:
    """The transcript table, its rows in ``t_index`` order, held compactly: string columns categorical (integer codes
    and a small dictionary), integer columns at their narrowest safe dtype. The sequence digests stay on disk, since no
    step of a run reads them."""
    t_df = pd.read_feather(os.path.join(index_dir, TRANSCRIPTS_FEATHER))
    t_df = t_df.drop(columns="sequence_sha256")
    if not (t_df.index == t_df["t_index"]).all():
        raise IndexLoadError(
            f"Invalid index in {index_dir}: row index does not match "
            f"'t_index' column in {TRANSCRIPTS_FEATHER}; rebuild index"
        )
    for col in ("ref", "t_id", "g_id", "g_name", "g_type"):
        t_df[col] = t_df[col].astype("category")
    for col, dtype in _TRANSCRIPT_INT_DTYPES.items():
        t_df[col] = t_df[col].astype(dtype)
    return t_df


def _key_runs(*keys: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sort rows by *keys*, the first the most significant, and find the runs of rows that agree on every key:
    returns the sort order and each run's first and one-past-last position in it."""
    order = np.lexsort(keys[::-1])
    n = len(order)
    changed = np.empty(n, dtype=bool)
    if n > 0:
        changed[0] = True
    if n > 1:
        changed[1:] = np.logical_or.reduce([np.diff(key[order]) != 0 for key in keys])
    first = np.where(changed)[0]
    last = np.append(first[1:], n) if n > 0 else first
    return order, first, last


def _ref_codes(refs) -> np.ndarray:
    """Each row's reference as its rank among the distinct names in sorted order, the codes ``np.unique`` gives, by
    hashing rather than sorting the strings."""
    return pd.factorize(pd.Series(refs), sort=True)[0].astype(np.int64)


def _run_members(
    order: np.ndarray,
    first: np.ndarray,
    last: np.ndarray,
    values: np.ndarray,
    *,
    drop_negative: bool,
):
    """``(flat, offsets)``: each run's distinct *values* in ascending order, the negative ones dropped where asked, as a
    CSR over the runs. The runs are ``_key_runs``' over the rows *order* sorts."""
    run = np.repeat(np.arange(first.shape[0], dtype=np.int64), last - first)
    v = np.asarray(values)[order]
    if drop_negative:
        kept = v >= 0
        run, v = run[kept], v[kept]
    by = np.lexsort((v, run))
    run, v = run[by], v[by]
    new = np.ones(v.shape[0], dtype=bool)
    new[1:] = (run[1:] != run[:-1]) | (v[1:] != v[:-1])
    run, v = run[new], v[new]
    offsets = np.zeros(first.shape[0] + 1, dtype=np.int64)
    np.cumsum(np.bincount(run, minlength=first.shape[0]), out=offsets[1:])
    return v, offsets


def _index_column(values, dtype=np.int32) -> np.ndarray:
    """One native resolver column. Never wrap a malformed on-disk integer."""
    x = np.asarray(values)
    if x.size and not np.can_cast(x.dtype, dtype, casting="safe"):
        bounds = np.iinfo(dtype)
        if x.dtype.kind not in "iu" or int(x.min()) < bounds.min or int(x.max()) > bounds.max:
            raise IndexLoadError(
                f"Resolver column does not fit {np.dtype(dtype)}. Rebuild the index."
            )
    return np.require(x, dtype=dtype, requirements=["C", "A"])


def _collapsed_intervals(iv_df: pd.DataFrame) -> tuple:
    """One interval per unique (ref, start, end, type), and its sorted transcript
    set as CSR with the intergenic sentinel -1 dropped."""
    refs = iv_df["ref"].values
    starts = iv_df["start"].values
    ends = iv_df["end"].values
    itypes = iv_df["interval_type"].values
    order, first, last = _key_runs(_ref_codes(refs), starts, ends, itypes)
    t_flat, t_offsets = _run_members(
        order, first, last, iv_df["t_index"].values, drop_negative=True
    )
    logger.debug(f"Interval index: {len(iv_df)} rows → {len(first)} collapsed")
    rows = order[first]
    return (
        refs[rows].tolist(),
        _index_column(starts[rows]),
        _index_column(ends[rows]),
        _index_column(itypes[rows]),
        _index_column(t_flat),
        _index_column(t_offsets),
    )


def _exon_csr(
    iv_df: pd.DataFrame, t_df: pd.DataFrame
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """``(offsets, starts, ends, cumsum_before)``: every transcript's exons as CSR over ``t_index``, int32, sorted by
    start, with each exon's cumulative exon length before it in its transcript. Synthetics are absent from the interval
    table (:func:`iter_reference_layout` filters them out), but the native code still needs their single exon,
    ``[start, end)`` from the transcript table; a synthetic's own span replaces anything the table holds for it."""
    n_t = int(t_df.shape[0])
    syn = t_df["is_synthetic"].to_numpy(dtype=bool)
    tidx = iv_df["t_index"].values
    exon = (iv_df["interval_type"].values == int(IntervalType.EXON)) & (tidx >= 0)
    exon[exon] = ~syn[tidx[exon]]
    syn_t = np.flatnonzero(syn)
    t = np.concatenate([tidx[exon].astype(np.int64), syn_t])
    start = np.concatenate(
        [iv_df["start"].values[exon].astype(np.int32), t_df["start"].to_numpy(dtype=np.int32)[syn]]
    )
    end = np.concatenate(
        [iv_df["end"].values[exon].astype(np.int32), t_df["end"].to_numpy(dtype=np.int32)[syn]]
    )
    order = np.lexsort((start, t))
    t, start, end = t[order], start[order], end[order]
    offsets = np.zeros(n_t + 1, dtype=np.int32)
    np.cumsum(np.bincount(t, minlength=n_t), out=offsets[1:])
    length = (end - start).astype(np.int64)
    within = np.cumsum(length) - length
    cumsum_before = (within - within[offsets[:-1]][t] if t.size else within).astype(np.int32)
    return offsets, start, end, cumsum_before


def _sj_csr(sj_df: pd.DataFrame) -> tuple:
    """Junctions in (ref, start, end, strand) order, their transcripts as CSR,
    and the microhomology lengths and agreement masks (:func:`junction_agreement`) on either side."""
    refs = sj_df["ref"].values
    starts = sj_df["start"].values
    ends = sj_df["end"].values
    strands = sj_df["strand"].values
    order, first, last = _key_runs(_ref_codes(refs), starts, ends, strands)
    t_flat, t_offsets = _run_members(
        order, first, last, sj_df["t_index"].values, drop_negative=False
    )
    logger.debug(f"Splice junctions: {len(first)} unique, {len(sj_df)} total")
    rows = order[first]
    agreement_left, agreement_right = junction_agreement(sj_df.iloc[rows])
    return (
        refs[rows].tolist(),
        _index_column(starts[rows]),
        _index_column(ends[rows]),
        _index_column(strands[rows]),
        _index_column(t_flat),
        _index_column(t_offsets),
        _index_column(sj_df["microhomology_left"].values[rows]),
        _index_column(sj_df["microhomology_right"].values[rows]),
        _index_column(agreement_left, np.uint32),
        _index_column(agreement_right, np.uint32),
    )


def _nascent_parents(t_df: pd.DataFrame) -> np.ndarray:
    """Each transcript's synthetic span, by ``t_index``, -1 where its span entity is no synthetic. Synthetics are absent
    from the interval table (:func:`iter_reference_layout` filters them out), so the resolver derives each synthetic
    candidate from the annotated transcripts a fragment hits, through this index."""
    is_synth = t_df["is_synthetic"].to_numpy(dtype=bool)
    span_idx = t_df["span_t_index"].to_numpy(dtype=np.int32)
    parent = np.full(span_idx.shape, -1, dtype=np.int32)
    valid = (span_idx >= 0) & (span_idx < is_synth.size)
    parent_is_synth = np.zeros_like(span_idx, dtype=bool)
    parent_is_synth[valid] = is_synth[span_idx[valid]]
    parent[parent_is_synth] = span_idx[parent_is_synth]
    return parent


def _unobservable_csr(
    unobservable_df: pd.DataFrame | None, ref_name_to_id: dict[str, int]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per-reference unobservable mask runs as CSR ``(offsets, starts, ends)`` in canonical ``ref_id`` order."""
    n_refs = len(ref_name_to_id)
    if unobservable_df is None or len(unobservable_df) == 0:
        empty = np.zeros(0, dtype=np.int32)
        return np.zeros(n_refs + 1, dtype=np.int32), empty, empty
    rids = np.array([ref_name_to_id[str(r)] for r in unobservable_df["ref"]], dtype=np.int64)
    starts = unobservable_df["start"].to_numpy(dtype=np.int64)
    ends = unobservable_df["end"].to_numpy(dtype=np.int64)
    order = np.lexsort((starts, rids))
    rids, starts, ends = rids[order], starts[order], ends[order]
    offsets = np.zeros(n_refs + 1, dtype=np.int64)
    np.cumsum(np.bincount(rids, minlength=n_refs), out=offsets[1:])
    return _index_column(offsets), _index_column(starts), _index_column(ends)


# ---------------------------------------------------------------------------
# TranscriptIndex — unified index class
# ---------------------------------------------------------------------------


class TranscriptIndex:
    """The in-memory reference index.

    ``TranscriptIndex.build()`` writes the on-disk index from a FASTA and a GTF; ``TranscriptIndex.load()`` reads it
    back for quantification. The gene table is derived from the transcript table at load, never stored.
    """

    def __init__(self):
        self.index_dir: str | None = None
        #: the index's parsed ``manifest.json``, stored once at :meth:`load`.
        self.manifest: dict | None = None
        self.ref_lengths: dict[str, int] = {}
        self.ref_groups: dict[str, str] = {}
        self.ref_names: list[str] = []
        self.ref_name_to_id: dict[str, int] = {}
        self.group_names: tuple[str, ...] = ()
        self.ref_group_ids: np.ndarray = np.zeros(0, dtype=np.int32)
        self.aliases_by_transcript: dict[str, list[str]] = {}
        #: the splice graph's region partition; :meth:`load` requires it (older formats are refused).
        self.regions_df = None
        #: the unobservable mask, ``ref, start, end`` runs (`rigel.observable.check_mask`); :meth:`load` requires it.
        self.unobservable_df: pd.DataFrame | None = None
        #: how often a read pair is placed back, by region and boundary (`rigel.observable.check_shares`).
        self.mappable_shares: "MappableShares | None" = None
        self.edges_df = None
        self.t_df: pd.DataFrame | None = None
        self.g_df: pd.DataFrame | None = None
        self.t_to_g_arr: np.ndarray | None = None
        self.t_to_strand_arr: np.ndarray | None = None
        #: every transcript's exons as flat CSR arrays (:func:`_exon_csr`), built once by :meth:`load`.
        self._exon_csr_cache: tuple | None = None

    # -- properties -----------------------------------------------------------

    @property
    def has_multiple_groups(self) -> bool:
        """Whether the index declares more than one reference opportunity group."""
        return len(self.group_names) > 1

    @property
    def num_transcripts(self) -> int:
        return len(self.t_df)

    @property
    def num_genes(self) -> int:
        """Rows in ``g_df``, annotated genes and synthetic nascent spans, so ``g_index == row``.

        User-facing summaries use :attr:`num_annotated_genes`.
        """
        return len(self.g_df)

    @property
    def num_annotated_genes(self) -> int:
        """Number of real (non-synthetic) gene rows in ``g_df``."""
        return int((~self.g_df["is_synthetic"].to_numpy()).sum())

    @property
    def partition_hash(self) -> str:
        """16-hex-char content hash of the region partition a scan deposits into: the payload's region axis.

        Hashes the ``(boundary_positions, ref_pos_offsets, region_types)`` triple that
        :meth:`rigel.native.BamScanner.set_regions` receives, plus the reference lengths, so two indexes share a
        hash iff they give the accumulator payload the same region axis. Computed on demand, never stored, so it
        cannot go stale against the Feather files.

        It is not a scan's key. The scan reads more of the index than the region bounds: resolution reads which
        transcripts hold a fragment's blocks and junctions, and the junctions decide what it offers, so two indexes
        that share this hash can tally one BAM differently. ``edges.feather`` can change
        while every region stays byte-identical too; :attr:`graph_hash` adds the junction axis.
        """
        from .calibration.splice_graph import ScanGraph

        return ScanGraph(self).partition_hash

    @property
    def graph_hash(self) -> str:
        """16-hex-char content hash of the accumulator payload's two axes: its regions and its junctions.

        A tally's sj axis is meaningless against a different sj CSR, and the boundaries can change while the regions
        stay byte-identical, so this hashes ``partition_hash``'s inputs plus the sj CSR that crosses into ``set_sj``:
        the offsets over each low end, the high ends' region-bound indices and the annotated strands. A payload
        records it, so a cached tally can be checked against the index it is read with. It is not all a scan depends
        on: the transcript models resolution reads and the scan settings are not in it. Computed on demand, never
        stored.
        """
        from .calibration.splice_graph import ScanGraph

        return ScanGraph(self).graph_hash

    # -- build (static) -------------------------------------------------------

    @staticmethod
    def build(
        fasta_file: str | Path,
        gtf_file: str | Path,
        output_dir: str | Path,
        *,
        feather_compression: str = IndexConfig.feather_compression,
        write_tsv: bool = IndexConfig.write_tsv,
        gtf_parse_mode: GtfParseMode = IndexConfig.gtf_parse_mode,
        collapse_duplicate_transcripts: bool = IndexConfig.collapse_duplicate_transcripts,
        end_tolerance: int = IndexConfig.end_tolerance,
        allow_missing_rrna: bool = IndexConfig.allow_missing_rrna,
        alignable_zarr_path: str | Path | None = None,
        ref_groups_path: str | Path | None = None,
        resolved_config_path: str | Path | None = None,
    ) -> None:
        """Build the rigel reference index and write to disk.

        The settings are validated as one :class:`~rigel.config.IndexConfig`, so a value it refuses raises
        ``ValueError`` before anything is written, whoever the caller.

        Parameters
        ----------
        fasta_file : path
            Genome FASTA (must be indexed with ``samtools faidx``).
        gtf_file : path
            Gene annotation in GTF format (GENCODE recommended). One that yields no transcripts
            raises ``ValueError`` before any file is written.
        output_dir : path
            Directory to write index files into (created if needed). An existing
            ``manifest.json`` in it is deleted before the first write.
        collapse_duplicate_transcripts : bool
            When ``False`` (default), transcripts with identical exon
            coordinates raise ``ValueError`` (they are unidentifiable in
            quantification). When ``True``, collapse each such group to its
            lexicographically-smallest transcript ID instead of failing.
        feather_compression : str
            Compression for Feather files (``'lz4'``, ``'zstd'``, or
            ``'uncompressed'``).
        write_tsv : bool
            If True, write human-readable TSV mirrors alongside Feather files.
        gtf_parse_mode : {"strict", "warn-skip"}
            GTF parsing behavior. ``"strict"`` (default) fails fast on
            malformed lines; ``"warn-skip"`` logs warnings and skips.
        end_tolerance : int
            Nascent entities whose start and end sites each lie within this many bp are one
            (``IndexConfig.end_tolerance``): the synthetic spans that model the transcripts' nascent RNA are merged
            so, and none is made equal to a single-exon transcript.
        allow_missing_rrna : bool
            When ``False`` (default), an annotation without a gene for 18S, 5.8S or 28S at a copy of the ribosomal RNA
            repeat in the genome raises ``ValueError``, naming the places and the command that adds the genes. When
            ``True``, the places are recorded in the manifest and every run against the index warns of them.
        alignable_zarr_path : path, optional
            Path to an alignable Zarr store built for the same genome and aligner, which the mappable shares are
            read from (`rigel.observable`).  When ``None``, none is recorded.
        ref_groups_path : path, optional
            Two-column table (``ref<TAB>group``) that puts every reference of the FASTA into an opportunity group, each
            calibrated on its own. When ``None``, all are one group.
        resolved_config_path : path, optional
            Protect this file during publication and cleanup. The caller has already resolved its
            settings into the arguments above. The builder does not read options from this path.
        """
        IndexConfig(
            feather_compression=feather_compression,
            write_tsv=write_tsv,
            gtf_parse_mode=gtf_parse_mode,
            collapse_duplicate_transcripts=collapse_duplicate_transcripts,
            end_tolerance=end_tolerance,
            allow_missing_rrna=allow_missing_rrna,
        )

        output_dir = Path(output_dir)
        sources = {
            "fasta": fasta_file,
            "gtf": gtf_file,
            "alignable_zarr": alignable_zarr_path,
            "ref_groups": ref_groups_path,
        }
        inputs = {key: Path(value) for key, value in sources.items() if value is not None}
        if resolved_config_path is not None:
            inputs["--config"] = Path(resolved_config_path)
        # pysam may create a missing FASTA index on first use.
        for suffix in (".fai", ".gzi"):
            sidecar = Path(f"{fasta_file}{suffix}")
            if sidecar.exists():
                inputs[f"fasta{suffix}"] = sidecar
        from .outputs import retire_marker, writer_lock

        initial = _inspect_build(output_dir, inputs)
        targets = [output_dir / name for name in _INDEX_PRODUCTS]
        with ExitStack() as stack:
            writer = None
            if output_dir.exists():
                # Acquire the exclusive lock early on an existing directory so contention
                # fails fast before multi-minute FASTA/Zarr/GTF parsing.
                writer = stack.enter_context(
                    writer_lock(output_dir, kind="index", targets=targets, inputs=inputs.values())
                )
                initial = _inspect_build(output_dir, inputs)

            logger.info("[START] Digesting build sources for the manifest")
            records = initial.record(inputs, output_dir)
            logger.info("[DONE] Sources digested")

            refs, found = _ribosomal_copies(fasta_file)
            if found and not allow_missing_rrna:
                _require_ribosomal_genes(found, refs, fasta_file, gtf_file)
            genome = _read_genome(fasta_file, alignable_zarr_path)
            ref_groups = (
                load_ref_groups_tsv(ref_groups_path, genome.ref_lengths)
                if ref_groups_path is not None
                else {ref: DEFAULT_REF_GROUP for ref in genome.ref_lengths}
            )
            logger.info(f"[START] Reading transcripts from {gtf_file}")
            transcripts = read_transcripts(
                gtf_file,
                gtf_parse_mode=gtf_parse_mode,
                collapse_duplicate_transcripts=collapse_duplicate_transcripts,
                ref_lengths=genome.ref_lengths,
            )
            if not transcripts:
                raise ValueError(
                    f"GTF {gtf_file} yields no transcripts; an index needs at least one"
                )
            logger.info(f"[DONE] Read {len(transcripts)} transcripts")
            ribosomal = _ribosomal_record(found, transcripts, gtf_file, allow_missing_rrna)

            # Build and validate every table and digest every input before creating/mutating output_dir
            # or unlinking an existing manifest.json.
            _add_nascent_spans(transcripts, end_tolerance)
            t_df = transcripts_to_dataframe(transcripts)
            t_df["sequence_sha256"] = spliced_sequence_digests(fasta_file, transcripts)
            g_df = TranscriptIndex._build_gene_table(t_df)
            aliases_df = pd.DataFrame(
                [(alias, t.t_id) for t in transcripts for alias in t.aliases],
                columns=["dropped_t_id", "kept_t_id"],
                dtype=object,
            )
            logger.info("[START] Building splice junctions")
            sj_df = build_splice_sj([t for t in transcripts if not t.is_synthetic])
            sequence_df, sj_motifs = _junction_sequence_features(fasta_file, sj_df)
            sj_df = sj_df.join(sequence_df)
            wrong_strand_genes = _wrong_strand_genes(t_df, g_df, sj_df, sj_motifs)
            if wrong_strand_genes["count"]:
                listed = CONSTANTS.qc.examples(
                    (
                        f"{g['gene_id']} ({g['gene_name']}, {g['ref']} {g['strand']}: "
                        f"{g['introns_opposite_strand']} opposite vs {g['introns_annotated_strand']} annotated)"
                        for g in wrong_strand_genes["genes"]
                    ),
                    sep="; ",
                )
                logger.warning(
                    "%s gene(s) have more introns with canonical splice motifs on the opposite strand "
                    "than on their annotated strand (%s). The annotation may have these genes on the "
                    "wrong strand; no gene was altered (full list in %s).",
                    f"{wrong_strand_genes['count']:,}",
                    listed,
                    MANIFEST_JSON,
                )
            logger.info(f"[DONE] Found {len(sj_df)} splice junctions")

            logger.info("[START] Building genomic intervals + the splice graph")
            iv_df, regions_df, edges_df = build_index_artifacts(transcripts, genome.ref_lengths)
            _check_ref_groups(ref_groups, regions_df, genome.mask)
            logger.info(
                f"[DONE] {len(iv_df)} genomic intervals, {len(regions_df)} regions, {len(edges_df)} boundaries"
            )
            shares_df = pd.DataFrame(index=pd.RangeIndex(0))
            if alignable_zarr_path is not None:
                from .observable import mappable_shares

                logger.info(f"[START] Reading the mappable shares from {alignable_zarr_path}")
                shares_df = mappable_shares(alignable_zarr_path, regions_df, genome.mask)
                logger.info(f"[DONE] Mappable shares of {len(shares_df):,} regions")
            ref_lengths_df = pd.DataFrame(
                [(ref, length, ref_groups[ref]) for ref, length in genome.ref_lengths.items()],
                columns=["ref", "length", "group"],
            )
            manifest = _build_manifest(
                {key: records.get(key) for key in sources},
                # Every parameter of `build` must appear here; a test checks this set against build's signature
                {
                    "collapse_duplicate_transcripts": collapse_duplicate_transcripts,
                    "feather_compression": feather_compression,
                    "gtf_parse_mode": gtf_parse_mode,
                    "end_tolerance": end_tolerance,
                    "allow_missing_rrna": allow_missing_rrna,
                    "write_tsv": write_tsv,
                },
                genome,
                ribosomal,
                wrong_strand_genes=wrong_strand_genes,
            )

            if writer is None:
                output_dir.mkdir(parents=True, exist_ok=True)
                writer = stack.enter_context(
                    writer_lock(output_dir, kind="index", targets=targets, inputs=inputs.values())
                )

            # Recheck after the long read, under the lock, before retiring the previous index.
            current = _inspect_build(output_dir, inputs, verify_foreign=False)
            current.verify(initial, output_dir, records)
            writer.recover(output_dir)
            retire_marker(output_dir / MANIFEST_JSON)
            write = _TableWriter(output_dir, feather_compression, write_tsv)
            write(ref_lengths_df, REF_LENGTHS_FEATHER)
            write(t_df, TRANSCRIPTS_FEATHER)
            write(aliases_df, TRANSCRIPT_ALIASES_FEATHER)
            write(sj_df, SJ_FEATHER)
            write(iv_df, INTERVALS_FEATHER)
            write(regions_df, REGIONS_FEATHER)
            write(edges_df, EDGES_FEATHER)
            write(genome.mask, UNOBSERVABLE_FEATHER)
            write(shares_df, MAPPABILITY_FEATHER)
            _publish_manifest(output_dir, manifest, current.manifest_mode)
        logger.info(f"Index written to {output_dir}")

    # -- load (classmethod) ---------------------------------------------------

    @staticmethod
    def _build_gene_table(t_df: pd.DataFrame) -> pd.DataFrame:
        """Derive the gene table from the transcript table.

        Every ``g_index`` gets one row, including each synthetic transcript's gene-neutral placeholder, flagged
        ``is_synthetic`` for callers to filter; keeping them preserves ``g_df.index == g_df["g_index"]``.
        Every gene's transcripts must share one strand.
        """
        g_df = (
            t_df.groupby("g_index", sort=True)
            .agg(
                ref=("ref", "first"),
                start=("start", "min"),
                end=("end", "max"),
                strand=("strand", "first"),
                _strand_min=("strand", "min"),
                _strand_max=("strand", "max"),
                g_id=("g_id", "first"),
                g_name=("g_name", "first"),
                num_transcripts=("t_index", "count"),
                is_synthetic=("is_synthetic", "all"),
            )
            .reset_index()
        )
        mixed = g_df["_strand_min"] != g_df["_strand_max"]
        if mixed.any():
            bad_ids = [str(gid) for gid in g_df.loc[mixed, "g_id"].tolist()]
            raise ValueError(
                f"{int(mixed.sum()):,} gene(s) have transcripts on more than one strand: "
                f"{CONSTANTS.qc.examples(bad_ids, sep=', ')}"
            )
        g_df = g_df.drop(columns=["_strand_min", "_strand_max"])
        # Re-apply categorical encoding (groupby first() returns plain strings).
        for col in ("ref", "g_id", "g_name"):
            g_df[col] = g_df[col].astype("category")
        return g_df

    @classmethod
    def load(cls, index_dir: str | Path, *, include_aliases: bool = False) -> "TranscriptIndex":
        """Load an index from the Feather files in *index_dir*: the version gate, the references and the mask, the
        transcript and gene tables, the splice graph, and the native resolver built from the intervals and junctions.
        A file that cannot be read or decoded is refused as an :class:`IndexLoadError` naming the index and its
        rebuild, never a raw parser error."""
        try:
            with directory_lock(Path(index_dir), exclusive=False, kind="index"):
                index = cls._load(str(index_dir))
                if include_aliases:
                    index.aliases_by_transcript = _load_aliases(Path(index_dir))
                return index
        except LockError as exc:
            # Rebuilding cannot fix contention or a missing filesystem capability.
            raise IndexLoadError(str(exc)) from exc
        except IndexLoadError:
            raise
        except (OSError, ValueError, KeyError, IndexError, TypeError) as exc:
            raise IndexLoadError(
                f"Index at {index_dir} could not be read: {exc}. Rebuild the index "
                f"(rigel index --fasta ... --gtf ... -o {index_dir})."
            ) from exc

    @classmethod
    def _load(cls, index_dir: str) -> "TranscriptIndex":
        self = cls()
        self.index_dir = index_dir
        self.manifest = _checked_manifest(index_dir)

        self.ref_lengths, self.ref_groups = load_ref_lengths_and_groups(
            os.path.join(index_dir, REF_LENGTHS_FEATHER)
        )
        self.ref_names = list(self.ref_lengths.keys())
        self.ref_name_to_id = {name: i for i, name in enumerate(self.ref_names)}
        group_order: dict[str, int] = {}
        for name in self.ref_names:
            grp = self.ref_groups[name]
            if grp not in group_order:
                group_order[grp] = len(group_order)
        self.group_names = tuple(group_order.keys())
        self.ref_group_ids = np.array(
            [group_order[self.ref_groups[name]] for name in self.ref_names], dtype=np.int32
        )
        from .observable import check_mask, check_shares

        try:
            self.unobservable_df = check_mask(
                pd.read_feather(os.path.join(index_dir, UNOBSERVABLE_FEATHER)), self.ref_lengths
            )
        except ValueError as exc:
            raise IndexLoadError(
                f"Index at {index_dir}: {exc}. Rebuild the index (rigel index --fasta ... --gtf ... -o {index_dir})."
            ) from exc

        self.t_df = _load_transcript_table(index_dir)
        self.g_df = cls._build_gene_table(self.t_df)
        if not (self.g_df.index == self.g_df["g_index"]).all():
            raise IndexLoadError(
                f"Invalid index in {index_dir}: derived gene table row index "
                f"does not match 'g_index'; rebuild index"
            )
        self.t_to_g_arr = self.t_df["g_index"].values
        self.t_to_strand_arr = self.t_df["strand"].values

        # The splice graph, the calibration partition. Load checks only that the graph is internally consistent and
        # complete; the checks against the transcripts run at build, so a `signature` or `flags` column that has
        # drifted from the annotation loads clean
        from .calibration.splice_graph import load_edges, load_regions, validate_graph

        logger.debug("Reading splice graph")
        self.regions_df = load_regions(os.path.join(index_dir, REGIONS_FEATHER))
        self.edges_df = load_edges(os.path.join(index_dir, EDGES_FEATHER))
        validate_graph(self.regions_df, self.edges_df, self.ref_lengths)
        self.mappable_shares = check_shares(
            pd.read_feather(os.path.join(index_dir, MAPPABILITY_FEATHER)),
            len(self.regions_df),
            (self.manifest["mappability"] or {}).get("read_length_bins", []),
        )

        self.resolver = self._build_resolver()
        logger.debug("Built native FragmentResolver for C++ resolution")
        return self

    def _build_resolver(self):
        """Install each table before loading the next. Only the exons are also
        needed in Python for scoring, so retain their CSR on the index."""
        from .native import FragmentResolver

        resolver = FragmentResolver()
        # The ref-ID space, seeded in ref_names order. The resolver would otherwise number refs in first-seen interval
        # order, and the accumulator deposit, which indexes a partition laid out in ref_names order by the resolver's
        # ref id, would be mis-routed on a multi-reference genome (one reference hides it).
        resolver.set_ref_names([str(name) for name in self.ref_names])
        logger.debug("Reading intervals")
        iv_df = pd.read_feather(os.path.join(self.index_dir, INTERVALS_FEATHER))
        resolver.build_overlap_index(*_collapsed_intervals(iv_df))
        self._exon_csr_cache = _exon_csr(iv_df, self.t_df)
        del iv_df
        offsets, starts, ends, _ = self.build_exon_csr()
        resolver.build_exon_index(offsets, starts, ends)

        logger.debug("Reading splice junctions")
        resolver.build_sj_map(*_sj_csr(pd.read_feather(os.path.join(self.index_dir, SJ_FEATHER))))
        resolver.set_metadata(self.num_transcripts)
        resolver.set_transcript_strands(_index_column(self.t_to_strand_arr))
        resolver.set_nascent_parent_index(_nascent_parents(self.t_df))
        resolver.set_unobservable_runs(*self.unobservable_csr())
        return resolver

    def unobservable_csr(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Per-reference unobservable mask runs as CSR ``(offsets, starts, ends)`` in canonical ``ref_id`` order."""
        return _unobservable_csr(self.unobservable_df, self.ref_name_to_id)

    def get_exon_intervals(self, t_idx: int) -> np.ndarray:
        """Transcript ``t_idx``'s exons, ``(n_exons, 2)`` int32 ``[start, end)`` sorted by start: its slice of the exon
        CSR (:meth:`build_exon_csr`). A ``t_idx`` outside the transcript table raises ``IndexError``."""
        if not 0 <= t_idx < self.num_transcripts:
            raise IndexError(
                f"transcript index {t_idx} is outside the index's {self.num_transcripts} transcripts"
            )
        offsets, starts, ends, _ = self.build_exon_csr()
        lo, hi = int(offsets[t_idx]), int(offsets[t_idx + 1])
        return np.column_stack((starts[lo:hi], ends[lo:hi]))

    def build_exon_csr(
        self,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """The per-transcript exon positions as the CSR arrays the native code reads directly, built once by
        :meth:`load` (:func:`_exon_csr`).

        Returns
        -------
        offsets : np.ndarray
            int32[num_transcripts + 1] — CSR offsets.
        starts : np.ndarray
            int32[total_exons] — exon start positions.
        ends : np.ndarray
            int32[total_exons] — exon end positions.
        cumsum_before : np.ndarray
            int32[total_exons] — cumulative exon length before each exon.
        """
        return self._exon_csr_cache
