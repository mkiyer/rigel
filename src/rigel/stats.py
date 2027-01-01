"""rigel.stats — the pipeline's counters (:class:`PipelineStats`) and the library's mismatch rate."""

from collections.abc import Sequence
from dataclasses import asdict, dataclass, field

from .config import CONSTANTS


def library_mismatch_rate(mismatches: int, bases: int) -> float | None:
    """The library's mismatch rate: NM per aligned read base over its unique unspliced hits' records that carry NM, with
    one base that mismatches and one that matches counted besides (Laplace's rule, as for the strand rate), so that
    no library's bases make a mismatch impossible; ``None`` with no such base. The EM's prices
    (:class:`PipelineStats`) and the second pass's draw (the payload) both read it."""
    return (mismatches + 1) / (bases + 2) if bases else None


def alignment_limit(pairs: Sequence[int]) -> int | None:
    """The number of alignments at which an aligner seems to have stopped reporting, or ``None``. ``pairs[m]`` is how many
    read pairs have ``m`` alignments reported for the mate that has more of them.

    With more places the pairs get fewer, without an end at any one number. A limit puts all that fit more places at the
    limit itself. So it shows as a number that holds more than twice the pairs of any other down to half of it, which makes
    most of its pairs ones that were cut short, and above which no more lie than at the emptiest of those. The number is
    read from the pairs, for an aligner can report one more than it was told (minimap2's ``-N`` counts the secondary
    alignments). A repeat of exactly so many copies, with nothing above it, looks the same, and one of fewer copies that
    holds as many pairs hides a limit."""
    above = 0
    for m in range(len(pairs) - 1, 1, -1):
        below = pairs[(m + 1) // 2 : m]
        if (
            pairs[m] >= CONSTANTS.qc.alignment_limit_min_pairs
            and pairs[m] > 2 * max(below)
            and above <= min(below)
        ):
            return m
        above += pairs[m]
    return None


@dataclass
class PipelineStats:
    """The pipeline's counters. ``pipeline._apply_scan_stats`` copies the scan counters from the native scanner;
    ``FragmentRouter.route`` adds the routing and gating counters. ``to_dict()`` serializes them."""

    # --- Records: each flag counter counts every record carrying the flag ---
    total: int = 0
    qc_fail: int = 0
    unmapped: int = 0
    secondary: int = 0
    supplementary: int = 0
    duplicate: int = 0
    proper_pair: int = 0  # primary records flagged as a proper pair
    filtered: int = 0  # records the scan drops: unmapped, or of a pair with a QC-failed record or a skipped duplicate

    # --- One outcome per read pair (a run of records sharing a name), one status per eligible record ---
    #   n_read_pairs = n_excluded + the n_withheld_* + n_excluded_by_option + n_placed_unique + n_placed_multimapping
    #   total = filtered + n_records_used + n_records_unused + n_records_unplaced
    n_read_pairs: int = 0
    n_excluded: int = 0  # every record filtered
    n_excluded_duplicates: int = 0  # of them left out as copies: a record flagged as a duplicate
    n_excluded_by_option: int = 0  # dropped by --no-include-multimap
    n_placed_unique: int = 0  # one usable hit
    n_placed_multimapping: int = 0  # more than one usable hit
    n_records_used: int = 0  # the alignment of a usable hit's location
    n_records_unused: int = 0  # in a placed read pair, in no usable hit
    n_records_unplaced: int = 0  # in a read pair withheld or excluded by the option
    template_digest: int = (
        0  # every read pair with an eligible record folded into 64 bits, for the annotation pass
    )

    # --- Resolution-level ---
    n_fragments: int = 0
    # templates that reach no locus: unspliced, gDNA by construction — the scan's, none of whose hits resolves, and
    # the router's, a multimapper whose only places the gates left are intergenic
    n_intergenic: int = 0
    n_with_exon: int = 0
    n_with_annotated_sj: int = 0
    n_same_strand: int = 0
    n_ambig_strand: int = 0

    # --- Strand model training ---
    n_strand_trained: int = 0
    n_strand_skipped_no_sj: int = 0
    n_strand_skipped_ambig_strand: int = 0
    n_strand_skipped_ambiguous: int = 0

    # --- Routing ---
    deterministic_unambig_units: int = 0
    em_routed_unambig_units: int = 0
    em_routed_ambig_same_strand_units: int = 0
    em_routed_ambig_opp_strand_units: int = 0
    em_routed_multimapper_units: int = 0

    # --- Gating ---
    n_gated_out: int = 0

    # --- Multimapping fragments with a hit in a transcript, and those hits ---
    n_multimapper_groups: int = 0
    n_multimapper_alignments: int = 0

    # --- CIGAR junctions (per read, across all alignments) ---
    n_sj_observed: int = 0

    # --- The junction-strand tag on each spliced record (``sj_strand_tag``; read per record) ---
    n_sj_tag_tagged: int = 0  # spliced records given a strand
    n_sj_tag_untagged: int = 0  # spliced records no tag gave a strand
    n_sj_tag_conflicting: int = 0  # spliced records whose XS and ts disagree (ambiguous)
    n_sj_tag_invalid: int = 0  # XS or ts tags holding neither '+' nor '-' (read as absent)

    # --- NM and NH on each record: absent, or not an integer of 0..2^31-1 (read as absent: NM 0, NH 1) ---
    n_nm_tag_missing: int = 0
    n_nm_tag_invalid: int = 0
    n_nm_conflicting: int = 0  # alignments whose records disagree on NM (each keeps the larger)
    n_nh_tag_missing: int = 0
    n_nh_tag_invalid: int = 0

    # --- The library's mismatch rate, read on its unique unspliced hits: their NM, and the read bases they align ---
    n_unique_unspliced_mismatches: int = 0
    n_unique_unspliced_bases: int = 0

    # --- Hits that are not usable, by reason, and the templates left with none (no fragment, not intergenic) ---
    n_hits_rejected_missing_mate: int = 0  # one mate only: no fragment length at all
    n_hits_rejected_reference: int = 0  # the mates on two references
    n_hits_rejected_strand: int = 0  # on one strand
    n_hits_rejected_outward: int = 0  # their 5' ends facing away from each other
    n_hits_rejected_length: int = 0  # no path gives a fragment length in [1, max_frag_length]
    n_hits_rejected_oversized: int = 0  # aligned bases, NM or soft-clipped bases exceed 65,535
    n_hits_rejected_contradictory: int = (
        0  # a mate lies in what the other skips, or junctions overlap unequal or name both strands
    )
    n_hits_rejected_novel_junction: int = (
        0  # a molecule with a junction no annotated transcript holds
    )
    n_hits_rejected_unsupported: int = 0  # junctions no one transcript over both mates holds
    n_hits_rejected_off_index: int = 0  # both mates on one reference the index does not hold
    n_hits_rejected_chimeric: int = 0  # a mate aligned in pieces (SA, or a 5' hard clip)
    n_hits_rejected_unobservable: int = (
        0  # every valid template path intersects an unobservable run
    )
    n_withheld_unpaired: int = (
        0  # no hit yields a representable molecule, including templates with no hit
    )
    # ... by the furthest check any of its hits reached
    n_withheld_unpaired_missing_mate: int = 0
    n_withheld_unpaired_reference: int = 0
    n_withheld_unpaired_strand: int = 0
    n_withheld_unpaired_outward: int = 0
    n_withheld_unpaired_length: int = 0
    n_withheld_unpaired_oversized: int = 0
    n_withheld_unannotated_splice: int = (
        0  # templates whose splicing no annotated transcript explains
    )
    n_withheld_off_index: int = 0  # templates with a hit on a reference outside the index
    n_withheld_chimeric: int = 0  # templates with a chimeric hit, none usable
    n_withheld_unobservable: int = (
        0  # templates whose hits intersect an unobservable run, none usable
    )
    n_nh_above_reported: int = 0  # NH above a mate's reported records (truncated, or a pair split)
    # read pairs by the alignments reported for the mate that has more of them (primary and secondary records)
    reported_alignments: list[int] = field(default_factory=list)
    # read pairs a record of which calls its mate mapped while the run holds no record of it: the mate is elsewhere
    # in the BAM (one not grouped by read name) or was removed
    n_read_pairs_lacking_mate: int = 0

    # --- The per-fragment splice census (scanner QC; ``rigel report``'s splice breakdown) ---
    # One observation per fragment the scanner offers the accumulator, intergenic ones included, as its first hit with a
    # candidate, else as its first hit (so ``spliced_annot`` counts what ``n_with_annotated_sj`` counts). The
    # names come from ``rigel.splice.census_field`` and the C++ builds the same keys from ``splice_type_label``;
    # ``pipeline._apply_scan_stats`` refuses a scan key with no field, so a renamed field fails the scan.
    n_census_unspliced: int = 0
    n_census_spliced_annot: int = 0
    n_census_spliced_implicit: int = 0

    @property
    def mismatch_rate(self) -> float | None:
        """NM per aligned read base over the unique unspliced hits; ``None`` when the library has none."""
        return library_mismatch_rate(
            self.n_unique_unspliced_mismatches, self.n_unique_unspliced_bases
        )

    def to_dict(self) -> dict:
        """Convert to a JSON-serializable dictionary."""
        return asdict(self)
