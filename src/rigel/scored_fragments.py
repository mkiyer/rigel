"""rigel.scored_fragments — the EM's input, a pure dataclass: the global CSR linking fragment units to candidate
transcripts, built by ``rigel.routing``. A locus reads its own rows of it (``rigel.locus_partition``)."""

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
    log_liks : PackedLikelihoods
        float32[n_candidates] — per candidate, ``log P_strand + log P_insert`` plus the overhang penalty
        (log-penalty × overhang bases) and its junction mismatches at the mismatch price; a multimapper's candidate
        also carries its hit's sequence price (NM and soft-clipped bases) and its place weight
        (``native/scoring.cpp``). Packed scores store runs of identical float32 values.
    count_cols : np.ndarray
        uint8[n_candidates] — ``SpliceStrandCol`` index per candidate (0–5).
    coverage_weights : PackedCoverage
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
    best_hits : np.ndarray or None
        int32 — for each multimapper unit in turn, the hit its every candidate scores best at, then its gDNA's and its
        intergenic term's (-1 without one), or None when not annotating. A hit is named by its number among the read
        pair's usable hits as the scan buffers them: those with a transcript candidate first, then the intergenic ones.
    n_units : int
        Number of units the EM resolves.
    n_candidates : int
        Total number of (unit, candidate) entries.
    """

    offsets: np.ndarray
    t_indices: np.ndarray
    log_liks: PackedLikelihoods
    count_cols: np.ndarray
    coverage_weights: PackedCoverage
    gdna_excluded: np.ndarray
    gdna_log_liks: np.ndarray
    frag_ids: np.ndarray | None = None
    frag_class: np.ndarray | None = None
    best_hits: np.ndarray | None = None
    n_units: int = 0
    n_candidates: int = 0
    intergenic_log_liks: np.ndarray | None = None
