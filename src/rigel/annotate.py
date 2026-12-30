"""rigel.annotate — the annotated BAM: the input's records, stamped with their fragments' assignments.

The pipeline fills an :class:`AnnotationTable`, parallel arrays keyed by ``frag_id`` holding each fragment's
assignment. :func:`write_annotated_bam` then re-reads the input BAM in the same name-sorted order and stamps every
record that the scan read, in C++ (``BamAnnotationWriter``), with the tags below. A record that it left out, unmapped or
of a pair that its flags exclude, is written without them, and none keeps an earlier run's:

====  ====  ==============================================================================================
Tag   Type  Meaning
====  ====  ==============================================================================================
ZT    Z     transcript ID (``.`` for intergenic or gDNA-only)
ZG    Z     gene ID (``.`` for intergenic)
ZR    Z     gene name (``.`` for intergenic)
ZI    i     transcript index into the rigel reference (``-1`` if unassigned)
ZJ    i     gene index into the rigel reference (``-1`` if unassigned)
ZF    i     the outcome bitfield (the ``AF_*`` constants below)
ZW    f     posterior probability of the assignment
ZC    Z     input-ambiguity class: ``unambig``, ``ambig_same_strand``, ``ambig_opp_strand``, ``multimapper``,
            or ``.`` for a fragment that never entered the EM; ``unused_alignment`` on a placed read pair's
            record in none of its usable alignments (a rejected one's, one that pairs with nothing, a
            supplementary record); for a read pair withheld with no usable alignment (ZF 0), its reason:
            ``off_index``, ``chimeric``, ``unannotated_splice`` or ``unpaired``
ZH    i     1 on two records of a resolved read pair, one of each mate, at the placement it is assigned to (of
            those its winner explains, the likeliest), 0 on every other record
ZN    i     number of EM candidate components
ZS    Z     splice type of the record's own placement (``unspliced``, ``spliced_annot`` or
            ``spliced_implicit``), or ``unknown`` on a record that is no usable alignment
ZL    i     locus ID (``-1`` if none)
====  ====  ==============================================================================================
"""

import errno
import logging
import secrets
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import outputs
from .config import CONSTANTS
from .outputs import publish

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# ZF, the per-fragment outcome bitfield: one AND-mask per predicate gives what happened to the fragment
#
#   bit 0 (0x01)  is_resolved             a candidate won, or the intergenic fast path took it
#   bit 1 (0x02)  is_annotated            the winner is a reference transcript, single-exon included
#   bit 2 (0x04)  is_gdna                 the winner is gDNA (unspliced intergenic + EM-gDNA)
#   bit 3 (0x08)  reserved                never set, so an older BAM's bit is never read with a new meaning
#   bit 4 (0x10)  is_nascent              the winner is a synthetic span, which models a multi-exon
#                                         transcript's unspliced RNA
#   bit 5 (0x20)  is_intergenic           no transcript holds it (the deterministic fast path), so it is
#                                         unspliced, and gDNA
#   bit 6 (0x40)  reserved                never set, as bit 3
#   bit 7 (0x80)  is_multimapper_dropped  unresolved because --no-include-multimap dropped it
#
# Bits 1, 2 and 4 record which kind of candidate won. Invariants (gate: tests/test_annotate.py):
#   1. is_resolved and is_multimapper_dropped are never both set; ZF = 0, unresolved, sets neither
#   2. exactly one winner-kind bit is set when is_resolved is, and none otherwise
#   3. is_intergenic implies is_resolved, and never comes with is_annotated or is_nascent
#   4. bits 3 and 6 are never set
# ---------------------------------------------------------------------------

# Primitive bits
AF_RESOLVED_BIT: int = 0x01
AF_ANNOTATED_BIT: int = 0x02
AF_GDNA_BIT: int = 0x04
AF_NASCENT_BIT: int = 0x10
AF_INTERGENIC_BIT: int = 0x20
AF_MULTIMAPPER_DROP_BIT: int = 0x80

# Canonical composed values (the only legitimate ZF outputs).
AF_UNRESOLVED: int = 0x00
AF_ANNOTATED: int = AF_RESOLVED_BIT | AF_ANNOTATED_BIT  # 0x03
AF_NASCENT: int = AF_RESOLVED_BIT | AF_NASCENT_BIT  # 0x11
AF_GDNA_EM: int = AF_RESOLVED_BIT | AF_GDNA_BIT  # 0x05
AF_GDNA_INTERGENIC: int = AF_GDNA_EM | AF_INTERGENIC_BIT  # 0x25
AF_MULTIMAPPER_DROP: int = AF_MULTIMAPPER_DROP_BIT  # 0x80


def winner_flags(is_synthetic: np.ndarray) -> np.ndarray:
    """The ZF value of each fragment a transcript won, from the winners' ``is_synthetic`` flags: ``AF_NASCENT`` for a
    synthetic span, ``AF_ANNOTATED`` for every reference transcript, as ``uint8``. A gDNA winner is stamped
    ``AF_GDNA_EM`` at the call site instead."""
    is_synth_b = np.asarray(is_synthetic, dtype=bool)
    return np.where(is_synth_b, AF_NASCENT, AF_ANNOTATED).astype(np.uint8)


@dataclass(slots=True)
class AnnotationTable:
    """The per-fragment annotation table: parallel numpy arrays, one entry per annotated fragment.

    Attributes
    ----------
    frag_ids : np.ndarray
        int64 — frag_id for each row (populated densely from 0).
    best_tid : np.ndarray
        int32 — assigned transcript index (-1 = none).
    best_gid : np.ndarray
        int32 — assigned gene index (-1 = none).
    tx_flags : np.ndarray
        uint8 — assignment flags bitfield (see AF_* constants).
    posterior : np.ndarray
        float32 — posterior probability of assignment.
    frag_class : np.ndarray
        int8 — fragment class code, one of the buffer's ``FRAG_*`` constants.
    n_candidates : np.ndarray
        int32 — number of EM candidate components.
    locus_id : np.ndarray
        int32 — locus id of the EM subproblem (-1 = none, or not yet filled).
    hit : np.ndarray
        int32 — the usable hit the fragment is placed at, by its number in ``ScoredFragments.best_hits``' order
        (-1 = none: no pool holds it).
    _size : int
        Number of rows currently written.
    """

    frag_ids: np.ndarray = field(repr=False)
    best_tid: np.ndarray = field(repr=False)
    best_gid: np.ndarray = field(repr=False)
    tx_flags: np.ndarray = field(repr=False)
    posterior: np.ndarray = field(repr=False)
    frag_class: np.ndarray = field(repr=False)
    n_candidates: np.ndarray = field(repr=False)
    locus_id: np.ndarray = field(repr=False)
    hit: np.ndarray = field(repr=False)
    _size: int = 0

    @classmethod
    def create(cls, capacity: int) -> "AnnotationTable":
        """Allocate an empty table with room for ``capacity`` rows."""
        return cls(
            frag_ids=np.full(capacity, -1, dtype=np.int64),
            best_tid=np.full(capacity, -1, dtype=np.int32),
            best_gid=np.full(capacity, -1, dtype=np.int32),
            tx_flags=np.zeros(capacity, dtype=np.uint8),
            posterior=np.zeros(capacity, dtype=np.float32),
            frag_class=np.full(capacity, -1, dtype=np.int8),
            n_candidates=np.zeros(capacity, dtype=np.int32),
            locus_id=np.full(capacity, -1, dtype=np.int32),
            hit=np.zeros(capacity, dtype=np.int32),
        )

    def add_batch(
        self,
        frag_ids: np.ndarray,
        best_tids: np.ndarray,
        best_gids: np.ndarray,
        tx_flags: np.ndarray,
        posteriors: np.ndarray,
        frag_classes: np.ndarray,
        n_candidates: np.ndarray,
        locus_ids: np.ndarray | None = None,
        hits: np.ndarray | None = None,
    ) -> None:
        """Append a batch of annotation rows.

        ``locus_ids`` is each fragment's locus from the EM partition. When omitted, ``locus_id`` stays -1 and
        :func:`write_annotated_bam` fills it from the winning transcript. ``hits``, when omitted, is each fragment's
        first hit, a unique fragment's only one.
        """
        n = len(frag_ids)
        if n == 0:
            return

        start = self._size
        end = start + n

        self.frag_ids[start:end] = frag_ids
        self.best_tid[start:end] = best_tids
        self.best_gid[start:end] = best_gids
        self.tx_flags[start:end] = tx_flags
        self.posterior[start:end] = posteriors
        self.frag_class[start:end] = frag_classes
        self.n_candidates[start:end] = n_candidates
        if locus_ids is not None:
            self.locus_id[start:end] = locus_ids
        if hits is not None:
            self.hit[start:end] = hits

        self._size = end

    @property
    def size(self) -> int:
        return self._size


def _tag_strings(values) -> list[str]:
    """IDs and names as the BAM's string tags: a missing or empty one is ``.``."""
    return [v if isinstance(v, str) and v else "." for v in values]


#: The counts the annotation pass reports, each named and counted as the scan counts it, and the digest of its read
#: pairs: every one must equal the scan's, or the pass stamped what the scan did not decide.
SAME_AS_THE_SCAN = (
    "n_read_pairs",
    "n_excluded",
    "n_excluded_duplicates",
    "n_withheld_unpaired",
    "n_withheld_unannotated_splice",
    "n_withheld_off_index",
    "n_withheld_chimeric",
    "n_withheld_unpaired_missing_mate",
    "n_withheld_unpaired_reference",
    "n_withheld_unpaired_strand",
    "n_withheld_unpaired_outward",
    "n_withheld_unpaired_length",
    "n_withheld_unpaired_oversized",
    "n_excluded_by_option",
    "n_placed_unique",
    "n_placed_multimapping",
    "n_records_used",
    "n_records_unused",
    "n_records_unplaced",
    "filtered",
    "n_nm_tag_missing",
    "n_nm_tag_invalid",
    "n_nm_conflicting",
    "n_unique_unspliced_mismatches",
    "n_unique_unspliced_bases",
    "template_digest",
)


def write_annotated_bam(
    bam_path: str,
    output_path: str,
    annotations: AnnotationTable,
    index,
    *,
    stats,
    scan,
    locus_id_per_transcript: np.ndarray,
    program_token: str | None = None,
    before_replace: Callable[[Path, str], bool | None] | None = None,
) -> dict:
    """The annotated-BAM pass: write every record, those that the scan read with assignment tags.

    Re-reads the input BAM in the scan's name-sorted order, looks up each read-name group's annotation by
    ``frag_id`` and writes the tags, in C++ (``BamAnnotationWriter``).

    Parameters
    ----------
    bam_path : str
        Path to input name-sorted BAM.
    output_path : str
        Path to output annotated BAM.
    annotations : AnnotationTable
        The annotation table built during quantification.
    index : TranscriptIndex
        Reference index (for transcript / gene ID lookup).
    stats : PipelineStats
        The scan's counts. The pass re-reads the BAM and re-judges every read pair, and must see what the scan saw:
        every count in :data:`SAME_AS_THE_SCAN`, the digest of its read pairs among them, and every record written. On
        any difference the annotated BAM is deleted and the run stops.
    scan : BamScanConfig
        Pass 1's own scan settings, so this pass reads and judges as it did: the duplicate and multimapper rules,
        the splice-junction tag spec, and the resolver's settings (:func:`rigel.pipeline.resolver_policy`).
    locus_id_per_transcript : np.ndarray
        int32 array mapping transcript index → locus_id, the ZL tag of a row the EM did not place in a locus
        (:func:`_fill_locus_ids`).

    Returns
    -------
    dict
        Summary statistics of the annotation pass.
    """
    from .native import BamAnnotationWriter
    from .pipeline import resolver_policy

    out = Path(output_path)
    if out.is_symlink():
        raise OSError(
            errno.ELOOP,
            f"Refusing to overwrite symbolic link destination: {out}",
            str(out),
        )
    # the scan's own resolver tables, under the scan's own settings
    writer = BamAnnotationWriter(
        index.resolver,
        scan.sj_tag_spec,
        scan.skip_duplicates,
        scan.include_multimap,
        **resolver_policy(scan),
    )
    n = annotations.size
    _fill_locus_ids(annotations, locus_id_per_transcript)
    # Written to a temporary sibling and moved into place only once it agrees with the scan, so a pass that fails
    # leaves a good annotated BAM already at the path as it was.
    written: dict = {}
    token = program_token or secrets.token_hex(16)

    def _write(path) -> None:
        # The writer takes strings; an unnamed gene (NaN in the index) is written `.`
        parallel = (
            scan.resolved_total_threads() >= CONSTANTS.resources.annotation_parallel_min_threads
        )
        written.update(
            _annotate(
                writer,
                bam_path,
                str(path),
                annotations,
                n,
                index,
                parallel_compression=parallel,
                program_description=f"{outputs.ANNOTATED_BAM_PG_PREFIX}{token}",
            )
        )
        _check_against_the_scan(written, stats, str(path))

    hook = (lambda tmp: before_replace(tmp, token)) if before_replace is not None else None
    publish(Path(output_path), _write, before_replace=hook)
    summary = written
    summary["annotation_token"] = token
    logger.info(
        f"[ANNOTATE] Wrote {summary['n_records_written']:,} records to {output_path}: "
        f"{summary['n_read_pairs']:,} read pairs, as the scan judged them"
    )
    return summary


def _annotate(
    writer,
    bam_path: str,
    output_path: str,
    annotations: AnnotationTable,
    n: int,
    index,
    *,
    parallel_compression: bool,
    program_description: str = "",
) -> dict:
    """One pass of the native writer over the BAM, its summary returned."""
    from . import __version__

    return writer.write(
        bam_path,
        output_path,
        annotations.frag_ids[:n],
        annotations.best_tid[:n],
        annotations.best_gid[:n],
        annotations.tx_flags[:n],
        annotations.posterior[:n],
        annotations.frag_class[:n],
        annotations.n_candidates[:n],
        annotations.locus_id[:n],
        annotations.hit[:n],
        _tag_strings(index.t_df["t_id"].values),
        _tag_strings(index.g_df["g_id"].values),
        _tag_strings(index.g_df["g_name"].values),
        parallel_compression=parallel_compression,
        program_version=__version__,
        program_description=program_description,
    )


def _fill_locus_ids(annotations: AnnotationTable, locus_id_per_transcript: np.ndarray) -> None:
    """ZL: the fragment's own locus from the EM scatter, which carries in-locus gDNA winners. A row still -1, such as
    one from the deterministic path that bypasses the EM, falls back to its winning transcript's locus; intergenic
    gDNA stays -1."""
    n = annotations.size
    best_tid = annotations.best_tid[:n]
    need = (annotations.locus_id[:n] < 0) & (best_tid >= 0)
    if need.any():
        annotations.locus_id[:n][need] = locus_id_per_transcript[best_tid[need]]


def _check_against_the_scan(summary: dict, stats, output_path: str) -> None:
    """The annotation pass re-reads the BAM and re-judges every read pair, so it must see what the scan saw: every
    count in :data:`SAME_AS_THE_SCAN` and every record written. On any difference its BAM is deleted and the run
    stops."""
    differ = {
        key: (summary[key], getattr(stats, key))
        for key in SAME_AS_THE_SCAN
        if summary[key] != getattr(stats, key)
    }
    if summary["n_records_written"] != stats.total:
        differ["records written"] = (summary["n_records_written"], stats.total)
    if differ:
        Path(output_path).unlink(missing_ok=True)
        raise RuntimeError(
            "The annotation pass did not see what the scan saw, so its BAM is deleted: "
            + "; ".join(
                f"{key} {seen:,} against the scan's {scanned:,}"
                for key, (seen, scanned) in differ.items()
            )
            + ". The BAM must not change between the two passes."
        )
