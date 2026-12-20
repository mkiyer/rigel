"""rigel.scored_fragments — the EM's input containers, pure dataclasses.

``ScoredFragments`` is the global CSR linking fragment units to candidate transcripts, built by ``rigel.routing``;
``LocusPartition`` is one locus's slice of it, scattered by ``locus_partition.partition_and_free``.
"""

from dataclasses import dataclass

import numpy as np

from .native import PackedCoverage, PackedLikelihoods


@dataclass(slots=True)
class ScoredFragments:
    """The EM's candidate data, scored from the fragment buffer by ``FragmentRouter``: CSR arrays linking each
    fragment unit the EM resolves to its candidate transcripts and their log-likelihoods. Transcript candidates only; the
    gDNA candidate is added per locus.

    Attributes
    ----------
    offsets : np.ndarray
        int64[n_units + 1] — CSR offsets into flat arrays.
    t_indices : np.ndarray
        int32[n_candidates] — candidate transcript indices.
    log_liks : np.ndarray or PackedLikelihoods
        float32[n_candidates] — per candidate, ``log P_strand + log P_insert`` plus the overhang penalty
        (log-penalty × overhang bases) and its junction mismatches at the mismatch price; a multimapper's candidate
        also carries its hit's sequence price (NM and soft-clipped bases) and its place weight
        (``native/scoring.cpp``). Packed scores store runs of identical float32 values.
    count_cols : np.ndarray
        uint8[n_candidates] — ``SpliceStrandCol`` index per candidate (0–5).
    coverage_weights : np.ndarray or PackedCoverage
        The float32 weight per candidate. Packed weights omit exact ones.
    gdna_excluded : np.ndarray
        bool[n_units] — True when the unit has no gDNA reading, at its locus or intergenic: gDNA can explain
        none of its alignments (each carries a sequenced junction; the scorer's ``gdna_can_explain``), or
        its locus gDNA term fell outside the pruning bound of the unit's best RNA candidate
        (``gdna_competes``) and it has no intergenic place. An unspliced or implicit unit is True only in
        the second case.
    gdna_log_liks : np.ndarray
        float32[n_units] — the unit's gDNA log-likelihood, summed over its places in the locus; -inf where the
        locus's gDNA is no candidate.
    intergenic_log_liks : np.ndarray
        float32[n_units] — the sum of the gDNA terms at a multimapper's places with no transcript candidate,
        which no locus carries: the EM reads it at the intergenic rate, and it is never pruned. -inf where no
        intergenic place survived its gates.
    frag_ids : np.ndarray or None
        int64[n_units] — buffer frag_id for each EM unit, or None once freed after locus building.
    frag_class : np.ndarray or None
        int8[n_units] — fragment class code per unit, or None when not annotating.
    n_units : int
        Number of units the EM resolves.
    n_candidates : int
        Total number of (unit, candidate) entries.
    """

    offsets: np.ndarray
    t_indices: np.ndarray
    log_liks: np.ndarray | PackedLikelihoods
    count_cols: np.ndarray
    coverage_weights: np.ndarray | PackedCoverage
    gdna_excluded: np.ndarray
    gdna_log_liks: np.ndarray
    frag_ids: np.ndarray | None = None
    frag_class: np.ndarray | None = None
    n_units: int = 0
    n_candidates: int = 0
    intergenic_log_liks: np.ndarray | None = None


@dataclass(slots=True)
class LocusPartition:
    """One locus's slice of the global CSR, contiguous and 0-indexed: ``offsets`` is a local CSR over ``n_units`` rows
    and ``n_candidates`` entries. ``t_indices`` stay global; the C++ ``extract_locus_sub_problem_from_partition``
    remaps them."""

    locus_id: int
    n_units: int
    n_candidates: int

    # CSR structure
    offsets: np.ndarray  # int64[n_units + 1]

    # Per-candidate arrays (indexed by offsets)
    t_indices: np.ndarray  # int32 — global transcript indices
    log_liks: np.ndarray | PackedLikelihoods  # float32
    count_cols: np.ndarray  # uint8
    coverage_weights: np.ndarray | PackedCoverage | None  # cleared after a one-shot warm start

    # Per-unit arrays
    gdna_excluded: np.ndarray  # uint8 (bool viewed as uint8 for C++)
    gdna_log_liks: np.ndarray  # float32

    # Per-unit annotation metadata (not passed to C++ EM; None when not annotating)
    frag_ids: np.ndarray | None = None  # int64[n_units] — buffer frag_id per unit
    frag_class: np.ndarray | None = None  # uint8[n_units] — fragment class code

    intergenic_log_liks: np.ndarray | None = None  # float32[n_units]

    def all_likelihoods_finite(self) -> bool:
        """Check RNA support without expanding a packed column."""
        if isinstance(self.log_liks, PackedLikelihoods):
            return self.log_liks.all_finite()
        return bool(np.isfinite(self.log_liks).all())
