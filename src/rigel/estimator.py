"""The abundance estimator: per-transcript and per-gene counts from the deterministic path and the locus EM.

The EM starts from a coverage-weighted seed and adds a gDNA-vs-RNA prior per locus: ``a_g`` on
gDNA and ``a_r`` on the RNA pool, shared among the RNA components in proportion to their current EM count unless
``rna_prior_weight`` names the shares (``apply_grouped_prior_update`` in em_prior.h). Production passes no
weights, so the distribution within the RNA pool is the data's.

``ScoredFragments`` lives in ``rigel.scored_fragments``, ``LocusView`` in ``rigel.locus_partition``, ``MultiLocus`` in
``rigel.locus``, and the per-locus prior is assembled in ``rigel.calibration.priors``.
"""

import math
import logging
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .config import CONSTANTS, EMConfig
from .native import (
    ASSIGN_FRACTIONAL,
    ASSIGN_SAMPLE,
    EM_CLASSES,
)
from .native import batch_locus_em_partitioned as _batch_locus_em_partitioned
from .splice import NUM_SPLICE_STRAND_COLS, SPLICED_COLS

logger = logging.getLogger(__name__)


@dataclass
class TranscriptGeometry:
    """The per-transcript effective lengths the estimator reads, a run's result and not a setting:
    ``pipeline.transcript_geometry`` computes them in ``run_pipeline``, after calibration and before
    ``quant_from_buffer``, from the index, the RNA length model, the calibration result, the region frame and the
    length tables.

    The RNA model is built by ``FragmentLengthModel.from_pmf`` from ``FLModels.rna_pmf``, which is derived from the
    accumulator payload alone. The effective lengths here and the calibration divisors read the same pmf, so a change
    to it reaches every transcript in the EM, not only calibration.

    Parameters
    ----------
    effective_lengths : np.ndarray
        float64[n_transcripts] — effective transcript lengths (the output lengths, TPM's).
    effective_lengths_em : np.ndarray
        float64[n_transcripts] — the EM's effective lengths, capture-contracted; equal to
        ``effective_lengths`` off capture.
    conditional_effective_lengths : np.ndarray
        float64[n_transcripts] — the lengths ``tpm_cond`` divides by, ``L_raw / F_rna(r_max)``, ``NaN`` where no
        fragment of the library fits (``F_rna(r_max) == 0``). Required: another length in their place would give a
        ``tpm_cond`` that is none.
    """

    effective_lengths: np.ndarray
    effective_lengths_em: np.ndarray
    conditional_effective_lengths: np.ndarray


#: ``EMConfig``'s mode names → the codes the native EM defines (it refuses any other code).
ASSIGNMENT_MODE_CODES = {"fractional": ASSIGN_FRACTIONAL, "sample": ASSIGN_SAMPLE}


# ======================================================================
# Helpers
# ======================================================================


def _aggregate_to_gene(t_to_g: np.ndarray, n_genes: int, values: np.ndarray) -> np.ndarray:
    """Sum per-transcript *values* to gene level using np.add.at."""
    shape = (n_genes,) if values.ndim == 1 else (n_genes, values.shape[1])
    out = np.zeros(shape, dtype=np.float64)
    np.add.at(out, t_to_g, values)
    return out


def _gene_locus_ids(
    t_to_g: np.ndarray,
    n_genes: int,
    locus_id_per_transcript: np.ndarray,
    t_total: np.ndarray,
) -> np.ndarray:
    """For each gene, the locus_id of its highest-count transcript.

    The caller passes each transcript's total count as ``t_total``.
    """
    g_locus_id = np.full(n_genes, -1, dtype=np.int32)
    g_best_total = np.full(n_genes, -1.0, dtype=np.float64)
    valid = locus_id_per_transcript >= 0
    if not valid.any():
        return g_locus_id
    v_g = t_to_g[valid]
    v_total = t_total[valid]
    v_lid = locus_id_per_transcript[valid]
    # Descending count order; the first write per gene wins
    order = np.argsort(-v_total, kind="stable")
    for i in order:
        g = int(v_g[i])
        if v_total[i] > g_best_total[g]:
            g_best_total[g] = v_total[i]
            g_locus_id[g] = int(v_lid[i])
    return g_locus_id


#: Strand code (rigel.types.Strand: NONE=0, POS=1, NEG=2, AMBIGUOUS=3) → display glyph.
_STRAND_STR = np.array([".", "+", "-", "."])


def _strand_glyph(strand_codes: np.ndarray) -> np.ndarray:
    """Map an int strand-code array to ``+`` / ``-`` / ``.`` glyphs; a code that is no ``Strand`` is refused."""
    codes = np.asarray(strand_codes)
    if np.any((codes < 0) | (codes >= _STRAND_STR.size)):
        raise ValueError(
            f"a strand code outside 0..{_STRAND_STR.size - 1}: {sorted(set(codes.tolist()))}"
        )
    return _STRAND_STR[codes]


def _tpm(
    counts: np.ndarray, eff_len: np.ndarray, denom_counts: np.ndarray | None = None
) -> np.ndarray:
    """Transcripts per million from count + effective-length arrays.

    If ``denom_counts`` is provided, TPM is normalized by the rpk sum of
    that alternate pool (used for ``tpm_total_rna``, where annotated
    counts are normalized over the annotated + synthetic pool).

    All inputs must share the same length; the denominator uses
    ``eff_len`` in both the numerator and denominator rpk.
    """
    floor = CONSTANTS.fragment_length.min_effective_length
    rpk = counts / np.maximum(eff_len, floor)
    denom_rpk = rpk if denom_counts is None else denom_counts / np.maximum(eff_len, floor)
    # summed exactly, so that transcripts which count nothing, another genome's say, change no bit
    denom = math.fsum(denom_rpk)
    return (rpk / denom * 1e6) if denom > 0 else np.zeros_like(rpk)


def _tpm_cond(counts: np.ndarray, cond_eff_len: np.ndarray) -> np.ndarray:
    """Conditional-length TPM over transcripts with finite ``L_cond > 0``; ``NaN`` where undefined.

    Unlike :func:`_tpm`, no floor is applied: transcripts with undefined ``L_cond`` (``NaN``, e.g.
    shorter than the shortest supported RNA fragment length) carry ``NaN`` and are excluded from the
    normalization denominator. Finite-length transcripts receive ``0.0`` when all finite rates are 0.
    """
    valid = np.isfinite(cond_eff_len) & (cond_eff_len > 0.0)
    out = np.full(counts.shape, np.nan, dtype=np.float64)
    if not np.any(valid):
        return out
    rate = np.divide(counts, cond_eff_len, out=np.zeros_like(counts, dtype=np.float64), where=valid)
    denom = math.fsum(rate[valid])
    if denom > 0.0:
        out[valid] = rate[valid] / denom * 1e6
    else:
        out[valid] = 0.0
    return out


def _by_group(tpm, counts: np.ndarray, eff_len: np.ndarray, groups: np.ndarray) -> np.ndarray:
    """``tpm`` (:func:`_tpm` or :func:`_tpm_cond`) of each reference group's rows on their own: a million to a group."""
    out = np.empty(counts.shape[0], dtype=np.float64)
    for group in pd.unique(groups):
        rows = groups == group
        out[rows] = tpm(counts[rows], eff_len[rows])
    return out


def _span_children_counts(
    span_t_idx: np.ndarray,
    t_totals: np.ndarray,
    n_transcripts: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Aggregate multi-exon children to their span entity.

    For every transcript ``i`` with ``span_t_idx[i] >= 0`` and
    ``span_t_idx[i] != i`` (i.e., a *proper* child — not the self-reference
    of a single-exon transcript that covers a span), accumulate
    ``t_totals[i]`` into the entity's row.

    Returns
    -------
    n_children : int32[n_transcripts]
        Number of proper children per transcript.
    children_count : float64[n_transcripts]
        Sum of children's totals per transcript.
    """
    child_mask = (span_t_idx >= 0) & (span_t_idx != np.arange(n_transcripts))
    parents = span_t_idx[child_mask]
    n_children = np.bincount(parents, minlength=n_transcripts).astype(np.int32)
    children_count = np.bincount(
        parents,
        weights=t_totals[child_mask],
        minlength=n_transcripts,
    ).astype(np.float64)
    return n_children, children_count


def _per_locus(values, n_loci: int, name: str, *, fill: float) -> np.ndarray:
    """A per-locus float64 array for the native EM: *values*, checked to hold one entry per locus, or *fill* at every
    locus when ``None``."""
    if values is None:
        return np.full(n_loci, fill, dtype=np.float64)
    values = np.ascontiguousarray(values, dtype=np.float64)
    if values.shape[0] != n_loci:
        raise ValueError(f"{name} length {values.shape[0]} != n_loci {n_loci}.")
    return values


def _rna_prior_shares(weight, n_transcripts: int) -> np.ndarray:
    """``rna_prior_weight`` as the native EM reads it: per transcript, flat and whole, never indexed by locus; an empty
    array shares the RNA prior by current evidence."""
    if weight is None:
        return np.zeros(0, dtype=np.float64)
    weight = np.ascontiguousarray(weight, dtype=np.float64)
    if weight.shape[0] != n_transcripts:
        raise ValueError(
            f"rna_prior_weight length {weight.shape[0]} != n_transcripts "
            f"{n_transcripts}: the array is indexed per transcript, not per locus."
        )
    if not np.all(np.isfinite(weight)) or np.any(weight < 0.0):
        raise ValueError(
            "rna_prior_weight must be finite and non-negative — it is a share of a "
            "pseudo-fragment count."
        )
    return weight


def _gene_effective_lengths(
    t_to_g: np.ndarray, n_genes: int, t_counts: np.ndarray, t_eff: np.ndarray
) -> np.ndarray:
    """Each gene's effective length, abundance-weighted: ``Σc / Σ(c/L)`` over its transcripts, ``c`` each one's count
    and ``L`` its effective length floored as the TPM floors it, the transcripts' lengths weighted by their abundance
    ``c/L``. A gene's count over this length is the sum of its transcripts' rates, so its TPM is the sum of their TPMs.
    A gene with no count reads its transcripts' unweighted mean length. Floored at
    ``CONSTANTS.fragment_length.min_effective_length``."""
    floor = CONSTANTS.fragment_length.min_effective_length
    g_count = _aggregate_to_gene(t_to_g, n_genes, t_counts)
    g_rate = _aggregate_to_gene(t_to_g, n_genes, t_counts / np.maximum(t_eff, floor))
    g_eff_sum = _aggregate_to_gene(t_to_g, n_genes, t_eff)
    g_eff_cnt = _aggregate_to_gene(t_to_g, n_genes, np.ones_like(t_eff))
    with np.errstate(divide="ignore", invalid="ignore"):
        g_eff_mean = np.where(g_eff_cnt > 0, g_eff_sum / g_eff_cnt, floor)
        g_eff_len = np.where(g_rate > 0, g_count / g_rate, g_eff_mean)
    return np.maximum(g_eff_len, floor)


#: The nascent table's columns, in order (:meth:`AbundanceEstimator.get_nascent_quant_df`).
_NASCENT_COLUMNS = (
    "nascent_id",
    "effective_length",
    "em_effective_length",
    "locus_id",
    "count",
    "n_annotated",
    "count_annotated",
    "tpm_total_rna",
)

#: The loci table's columns, in order (:meth:`AbundanceEstimator.get_loci_df`).
_LOCI_COLUMNS = (
    "locus_id",
    "locus_span_bp",
    "n_transcripts",
    "n_nascent",
    "n_genes",
    "n_em_fragments",
    "count_unambig",
    "count_annotated",
    "count_nascent",
    "count_gdna",
    "count",
    "fraction_gdna",
    "count_gdna_prior",
    "count_rna_prior",
    "has_gdna",
    "gdna_em_effective_length",
)


def _locus_row(
    r: dict,
    members: np.ndarray,
    t_total: np.ndarray,
    t_unambig: np.ndarray,
    is_synthetic: np.ndarray,
) -> dict:
    """One locus's row of the loci table, from its EM result *r* and its member transcripts.

    ``r["rna_total"]`` (em_assign.h, assign_posteriors) is the posterior count of every non-gDNA component in the
    locus, the annotated transcripts and the synthetic spans together. The table's counts do not overlap::

        count_nascent   = the synthetic spans' counts
        count_annotated = rna_total - count_nascent + unambig (annotated only)
        count           = count_annotated + count_nascent + count_gdna
    """
    syn_in_locus = members[is_synthetic[members]]
    annot_in_locus = members[~is_synthetic[members]]
    count_nascent = float(t_total[syn_in_locus].sum())
    n_nascent = int(syn_in_locus.size)
    # Unambiguous counts for annotated transcripts in this locus (splice-confirmed fragments that bypass EM)
    count_unambig = float(t_unambig[annot_in_locus].sum())
    rna_total = float(r["rna_total"])  # EM: annotated transcripts + synthetic spans
    annotated_em = max(rna_total - count_nascent, 0.0)  # the annotated transcripts' EM part
    count_annotated = annotated_em + count_unambig
    count_gdna = float(r["count_gdna"])
    count = count_annotated + count_nascent + count_gdna
    return {
        "locus_id": r["locus_id"],
        "locus_span_bp": r["locus_span_bp"],
        "n_transcripts": int(members.size) - n_nascent,
        "n_nascent": n_nascent,
        "n_genes": r["n_genes"],
        "n_em_fragments": r["n_em_fragments"],
        "count_unambig": count_unambig,
        "count_annotated": count_annotated,
        "count_nascent": count_nascent,
        "count_gdna": count_gdna,
        "count": count,
        "fraction_gdna": count_gdna / count if count > 0 else 0.0,
        "count_gdna_prior": float(r["count_gdna_prior"]),
        "count_rna_prior": float(r["count_rna_prior"]),
        "has_gdna": bool(r["has_gdna"]),
        "gdna_em_effective_length": float(r["gdna_em_effective_length"]),
    }


# ======================================================================
# AbundanceEstimator
# ======================================================================


class AbundanceEstimator:
    """Bayesian fragment abundance estimator with locus-level EM.

    Accumulates per-transcript and per-gene fragment counts from both the
    deterministic path (an unambiguous SPLICED_ANNOT fragment, assigned with no EM)
    and the probabilistic (EM) path.
    Estimates transcript abundances and each locus's gDNA count.

    Locus-level EM architecture::

        Per locus:
        [0, n_t)       - transcript components (annotated transcripts + synthetic nascent RNA spans)
        [n_t]          - gDNA: one component per locus

    Parameters
    ----------
    num_transcripts : int
    em_config : EMConfig or None
        EM algorithm configuration.  Defaults to ``EMConfig()``.
    geometry : TranscriptGeometry or None
        The effective lengths.  None gives every transcript length 1 (minimal construction in tests).
    """

    def __init__(
        self,
        num_transcripts: int,
        *,
        em_config: EMConfig | None = None,
        geometry: TranscriptGeometry | None = None,
        is_synthetic: np.ndarray | None = None,
        t_to_g: np.ndarray | None = None,
        num_genes: int | None = None,
    ):
        if em_config is None:
            em_config = EMConfig()
        self.em_config = em_config
        self.num_transcripts = num_transcripts
        self._rng = np.random.default_rng(em_config.seed)
        self._synthetic_mask = (
            np.asarray(is_synthetic, dtype=bool)
            if is_synthetic is not None
            else np.zeros(num_transcripts, dtype=bool)
        )

        # --- Effective lengths: from TranscriptGeometry, or 1 per transcript ---
        if geometry is not None:
            output = np.asarray(geometry.effective_lengths, dtype=np.float64)
            # The EM's yields, unfloored: a yield of 0 is a component that cannot emit (the C++ reads it
            # so) and every positive yield enters as it is — the E-step decides on ratios within a locus.
            em = np.asarray(geometry.effective_lengths_em, dtype=np.float64)
            # The output lengths are floored below, so only the EM's must be non-negative already.
            for name, lengths in (("effective_lengths", output), ("effective_lengths_em", em)):
                if lengths.shape != (num_transcripts,) or not np.all(np.isfinite(lengths)):
                    raise ValueError(
                        f"{name} must hold one finite length per transcript ({num_transcripts:,})"
                    )
            if np.any(em < 0.0):
                raise ValueError("effective_lengths_em must be non-negative")
            self._t_eff_len_output = np.maximum(
                output, CONSTANTS.fragment_length.min_effective_length
            )
            self._t_eff_len_em = em
            cond = np.asarray(geometry.conditional_effective_lengths, dtype=np.float64)
            if cond.shape != (num_transcripts,):
                raise ValueError(
                    "conditional_effective_lengths must hold one entry per transcript "
                    f"({num_transcripts:,})"
                )
            if np.any(np.isinf(cond)) or np.any(cond <= 0.0):
                raise ValueError(
                    "conditional_effective_lengths entries must be finite and positive, "
                    "or NaN where undefined"
                )
            self._t_eff_len_cond = cond
        else:
            self._t_eff_len_output = np.ones(num_transcripts, dtype=np.float64)
            self._t_eff_len_em = self._t_eff_len_output
            self._t_eff_len_cond = self._t_eff_len_output

        self.unambig_counts = np.zeros((num_transcripts, NUM_SPLICE_STRAND_COLS), dtype=np.float64)
        self.em_counts = np.zeros((num_transcripts, NUM_SPLICE_STRAND_COLS), dtype=np.float64)

        # --- gDNA: per locus, not per gene ---
        # Total gDNA count as assigned by locus EM (sum across all loci)
        self._gdna_em_total = 0.0
        # The intergenic term's mass: the multimappers' gDNA the EM put at a place outside every locus
        self._gdna_intergenic_em_total = 0.0

        # Per-locus results, one dict per locus (``pipeline.run_locus_em_partitioned``).
        self.locus_results: list[dict] = []

        # Per-transcript locus_id assignment (-1 = no locus).
        self.locus_id_per_transcript = np.full(num_transcripts, -1, dtype=np.int32)

        # Per-transcript confidence tracking:
        self._em_posterior_sq_sum: np.ndarray | None = None
        self._em_posterior_mass: np.ndarray | None = None

        # Per-locus profiling stats (populated if emit_locus_stats=True)
        self.locus_stats: list[dict] | None = None
        self.iteration_limit_loci = 0
        #: gDNA's density scale on each reference, as its place weights and its length carried them
        #: (``calibration.local_gdna``); ``None`` until a run fits them
        self.reference_gdna_scales = None

        # Own-fragment and cross-gene shared-fragment accounting.
        self._em_tx_own_counts = np.zeros(num_transcripts, dtype=np.float64)
        self._em_gene_shared: dict[int, dict[int, float]] = {}
        if t_to_g is not None:
            t2g = np.ascontiguousarray(t_to_g, dtype=np.int32)
            if t2g.shape != (num_transcripts,):
                raise ValueError(
                    f"t_to_g length {t2g.shape[0]} != num_transcripts {num_transcripts}"
                )
            if np.any(t2g < 0):
                raise ValueError("t_to_g entries must be non-negative")
            n_g = (
                int(num_genes) if num_genes is not None else (int(t2g.max()) + 1 if t2g.size else 0)
            )
            if t2g.size and int(t2g.max()) >= n_g:
                raise ValueError(f"t_to_g max index {int(t2g.max())} >= num_genes {n_g}")
            self._t_to_g: np.ndarray | None = t2g
            self._em_gene_own_counts: np.ndarray | None = np.zeros(n_g, dtype=np.float64)
        else:
            self._t_to_g = None
            self._em_gene_own_counts = None

    @property
    def effective_lengths(self) -> np.ndarray:
        """Per-transcript effective lengths (read-only)."""
        return self._t_eff_len_output

    @property
    def conditional_effective_lengths(self) -> np.ndarray:
        """Per-transcript conditional effective lengths (NaN where undefined; read-only)."""
        return self._t_eff_len_cond

    @property
    def gdna_em_count(self) -> float:
        """Total EM-assigned gDNA count across all loci."""
        return self._gdna_em_total

    @property
    def gdna_intergenic_em_count(self) -> float:
        """The EM's gDNA at intergenic places, outside every locus: intergenic gDNA beside the templates no hit of
        which resolves."""
        return self._gdna_intergenic_em_total

    @property
    def synthetic_count(self) -> float:
        """Total count on the synthetic spans: their unambiguous and EM counts, summed."""
        mask = self._synthetic_mask
        if not mask.any():
            return 0.0
        return float(self.t_counts[mask].sum())

    @property
    def t_counts(self) -> np.ndarray:
        """Total transcript counts (unambig + EM).

        Shape (N_t, NUM_SPLICE_STRAND_COLS) = (N_t, 6).
        """
        return self.unambig_counts + self.em_counts

    # ------------------------------------------------------------------
    # Batch locus EM (partition-native)
    # ------------------------------------------------------------------

    def run_batch_locus_em_partitioned(
        self,
        partitions: list,
        locus_transcript_indices: list,
        gdna_prior_count: np.ndarray,
        *,
        rna_prior_count: np.ndarray | None = None,
        rna_prior_weight: np.ndarray | None = None,
        gdna_eff_len: np.ndarray | None = None,
        intergenic_rate: float = 0.0,
        emit_locus_stats: bool = False,
        emit_assignments: bool = False,
        emit_class_mass: bool = False,
        unit_group: np.ndarray | None = None,
    ) -> tuple[float, np.ndarray, np.ndarray, ...]:
        """Run locus-level EM from pre-partitioned data.

        Parameters
        ----------
        partitions : list[LocusView]
            One per locus: the rows its units hold (``unit_indices``) in the scorer's candidate CSR and per-unit
            arrays, each read by its name (``offsets``, ``t_indices``, ``log_liks``, ``coverage_weights``,
            ``count_cols``, ``gdna_excluded``, ``gdna_log_liks``, ``intergenic_log_liks``).
        locus_transcript_indices : list[np.ndarray]
            List of int32 transcript index arrays, one per locus.
        gdna_prior_count : np.ndarray
            float64 — additive aggregate gDNA alpha per locus.
        rna_prior_count : np.ndarray, optional
            float64 — additive aggregate RNA alpha per locus; the pipeline always
            passes it, and ``None`` means zeros.
        rna_prior_weight : np.ndarray, optional
            float64[n_transcripts] — how the per-locus RNA prior is shared among
            a locus's RNA components. ``None`` (the default) shares it in proportion
            to the evidence each component already carries. It is per transcript,
            like ``t_eff_lens``: passed to the C++ flat and whole, never indexed by
            ``multi_locus_id``, and the C++ refuses any length but ``n_transcripts`` or 0.
        gdna_eff_len : np.ndarray, optional
            float64 array of length ``n_loci``: the capture-contracted effective
            length of each locus's gDNA component (``LocusPriors.gdna_eff_len``,
            uncontracted off capture); the pipeline always passes it, and ``None``
            means ones.

        emit_locus_stats : bool
            If True, collect per-locus profiling stats.
        emit_assignments : bool
            If True, return per-unit winner_tid / posterior / n_candidates.
        emit_class_mass : bool
            If True, return every unit's posterior mass by class, ``(n_units, 4)`` float64 with the
            columns ``native.EM_CLASSES`` names (annotated transcripts, synthetic spans, the locus's
            gDNA, the intergenic term), from the posterior the assignment keeps or draws from: each
            row sums to 1 (0 for a unit no component can emit), and under fractional assignment
            the columns add up to the pools. Its rows are the units in the per-unit annotation's
            order, each locus's units in its partition's order. It changes no count.
        unit_group : np.ndarray, optional
            Audit fractional assignments with ``emit_class_mass=True``. The pipeline passes
            neither: they are how a mixture of known sources is scored against its truth.
            Supply a contiguous uint8 vector of zeros and ones in the class masses' row order. The final
            additional result has shape (n_transcripts, 2). It splits only *this batch's*
            EM counts by group, including synthetic spans. It excludes direct assignments.
            The labels are read only at posterior assignment.

        Returns
        -------
        tuple
            (total_gdna_em, locus_rna, locus_gdna[, winner_tid, winner_post, n_candidates][,
            class_mass][, group_mass]): the EM's total gDNA count, then per locus its RNA count (annotated
            transcripts plus synthetic nascent RNA spans) and its gDNA count.
        """
        n_transcripts = self.num_transcripts
        n_loci = len(partitions)
        gdna_eff_len = _per_locus(gdna_eff_len, n_loci, "gdna_eff_len", fill=1.0)
        rna_prior_count = _per_locus(rna_prior_count, n_loci, "rna_prior_count", fill=0.0)
        t_rna_prior_weight = _rna_prior_shares(rna_prior_weight, n_transcripts)
        if self._em_posterior_sq_sum is None:
            self._em_posterior_sq_sum = np.zeros(n_transcripts, dtype=np.float64)
            self._em_posterior_mass = np.zeros(n_transcripts, dtype=np.float64)

        rng_seed = int(self._rng.integers(0, 2**63))

        if not (np.isfinite(intergenic_rate) and intergenic_rate >= 0.0):
            raise ValueError(
                f"intergenic_rate must be finite and non-negative; got {intergenic_rate!r}."
            )
        # The EM's per-transcript effective lengths. The C++ EM subtracts log L_t per component in the E-step and in
        # assign_posteriors, in place of any per-fragment length correction.
        t_eff_lens = np.ascontiguousarray(self._t_eff_len_em, dtype=np.float64)
        run_stats = {}
        (
            total_gdna_em,
            locus_rna,
            locus_gdna,
            locus_stats_raw,
            *assignments,  # each unit's winner, its posterior and its candidate count
            total_intergenic_em,
            class_mass,
        ) = _batch_locus_em_partitioned(
            partitions,
            locus_transcript_indices,
            np.ascontiguousarray(gdna_prior_count, dtype=np.float64),
            rna_prior_count,
            gdna_eff_len,
            self.unambig_counts,
            t_eff_lens,
            t_rna_prior_weight,
            self.em_counts,
            self._em_posterior_sq_sum,
            self._em_posterior_mass,
            self.em_config.iterations,
            self.em_config.convergence_delta,
            self.em_config.mode == "vbem",
            ASSIGNMENT_MODE_CODES[self.em_config.assignment_mode],
            rng_seed,
            self.em_config.n_threads,
            emit_locus_stats,
            emit_assignments,
            float(intergenic_rate),
            np.ascontiguousarray(self._synthetic_mask, dtype=np.uint8)
            if (emit_class_mass or self._t_to_g is not None)
            else np.zeros(0, dtype=np.uint8),
            run_stats=run_stats,
            emit_class_mass=emit_class_mass,
            unit_group=unit_group,
            t_to_g=self._t_to_g,
        )
        self.iteration_limit_loci += run_stats["iteration_limit"]
        if self._t_to_g is not None and "tx_own_count" in run_stats:
            self._em_tx_own_counts += np.asarray(run_stats["tx_own_count"], dtype=np.float64)
            g_own = np.asarray(run_stats["gene_own_count"], dtype=np.float64)
            if g_own.size > 0 and self._em_gene_own_counts is not None:
                self._em_gene_own_counts[: g_own.size] += g_own
            ga = np.asarray(run_stats["shared_gene_a"], dtype=np.int64)
            gb = np.asarray(run_stats["shared_gene_b"], dtype=np.int64)
            sm = np.asarray(run_stats["shared_mass"], dtype=np.float64)
            for a, b, m in zip(ga.tolist(), gb.tolist(), sm.tolist(), strict=True):
                row = self._em_gene_shared.setdefault(a, {})
                row[b] = row.get(b, 0.0) + m
        self._gdna_em_total += float(total_gdna_em)
        self._gdna_intergenic_em_total += float(total_intergenic_em)

        if emit_locus_stats:
            if self.locus_stats is None:
                self.locus_stats = []
            self.locus_stats.extend(locus_stats_raw)

        result = (total_gdna_em, np.asarray(locus_rna), np.asarray(locus_gdna))
        if emit_assignments:
            result = (*result, *(np.asarray(a) for a in assignments))
        if emit_class_mass:
            no_units = np.zeros((0, len(EM_CLASSES)), dtype=np.float64)
            result = (*result, no_units if class_mass is None else np.asarray(class_mass))
        if unit_group is not None:
            result = (*result, np.asarray(run_stats["group_mass"]))
        return result

    # ------------------------------------------------------------------
    # Confidence / posterior metrics
    # ------------------------------------------------------------------

    def posterior_mean(self) -> np.ndarray:
        """Per-transcript mean posterior at assignment, ``Σp² / Σp`` over the EM units with a candidate at the
        transcript (in sample mode the units drawn to it), ``p`` each unit's posterior there. ``NaN`` where the EM
        assigned it nothing: a transcript whose every fragment is deterministic, or that no unit gave any posterior
        (a component the EM left at zero takes none)."""
        mass = self._em_posterior_mass
        if mass is None:
            return np.full(self.num_transcripts, np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(mass > 0, self._em_posterior_sq_sum / mass, np.nan)

    # ------------------------------------------------------------------
    # Output - primary counts
    # ------------------------------------------------------------------

    def get_counts_df(self, index) -> pd.DataFrame:
        """Primary transcript-level abundance estimates: one row per annotated transcript.

        Every reference transcript is a row, single-exon included. The synthetic spans are not:
        they are the rows of the nascent table (:meth:`get_nascent_quant_df`).

        Columns
        -------
        transcript_id, gene_id, gene_name, gene_type : identifiers + biotype
        ref, strand, start, end, length : genomic locus + spliced length
        effective_length : FL-marginal effective length floored at 1 (TPM's length)
        em_effective_length : the EM's effective length
        locus_id : int32, EM locus (-1 if no locus)
        nascent_id : str, the transcript's synthetic span ("." when it has none: a
            single-exon transcript, or a multi-exon one whose span an annotated
            single-exon transcript covers)
        is_basic, is_mane : GENCODE flags
        is_single_exon : bool, the transcript has one exon
        count : fragment count assigned to this transcript
        count_unambig : uniquely-assigned count
        count_em : EM-assigned count
        count_spliced : spliced fragment count
        count_own : assigned fragments on units whose only viable annotated-transcript candidate is this transcript
        count_nascent : the synthetic span's own count (0 when ``nascent_id`` is ".")
        tpm : transcripts per million (annotated transcripts only)
        tpm_cond : conditional-length TPM (annotated transcripts with finite ``L_cond > 0``; ``NaN`` where undefined)
        tpm_total_rna : TPM normalized over all RNA (annotated transcripts + synthetic spans)
        posterior_mean : mean posterior at EM assignment (:meth:`posterior_mean`), NaN where the EM assigned the
            transcript nothing
        """
        total = self.t_counts
        unique = self.unambig_counts

        t_total = total.sum(axis=1)
        count_unambig = unique.sum(axis=1)
        count_spliced = total[:, list(SPLICED_COLS)].sum(axis=1)
        count_em = self.em_counts.sum(axis=1)

        # A synthetic span's count is the nascent table's: 0 here, and its row is dropped below.
        is_synthetic = index.t_df["is_synthetic"].values
        is_single_exon = index.t_df["is_single_exon"].values
        count = np.where(is_synthetic, 0.0, t_total)
        count_own = np.where(
            is_synthetic,
            0.0,
            np.minimum(count_unambig + self._em_tx_own_counts, count),
        )
        pmean = self.posterior_mean()

        # TPM:
        #   - ``tpm``           — annotated-only (synthetic counts forced to 0).
        #   - ``tpm_cond``      — annotated-only, divided by unfloored conditional effective length
        #     ``L_raw / F_rna(r_max)`` (``NaN`` where undefined, excluded from denominator).
        #   - ``tpm_total_rna`` — annotated-only numerator, but normalized over
        #     annotated + synthetic so values are directly comparable to the
        #     nascent table's ``tpm_total_rna``.
        eff = self._t_eff_len_output
        em_eff = self._t_eff_len_em
        tpm = _tpm(count, eff)
        annot = ~is_synthetic
        tpm_cond = np.full(self.num_transcripts, np.nan, dtype=np.float64)
        tpm_cond[annot] = _tpm_cond(count[annot], self._t_eff_len_cond[annot])
        tpm_total_rna = _tpm(count, eff, denom_counts=t_total)

        # The nascent span: the span entity ``span_t_index`` names, when that entity is a
        # synthetic span. An annotated single-exon transcript that covers a multi-exon span is the
        # entity there (it names itself), and it is annotated RNA with a row of its own here, so a
        # transcript whose span it covers has no nascent span. The column is guaranteed by the
        # index schema (see TranscriptIndex.load).
        t_ids = index.t_df["t_id"].values
        span = index.t_df["span_t_index"].values
        has_nascent = (span >= 0) & is_synthetic[span.clip(0)]
        nascent_id = np.where(has_nascent, t_ids[span.clip(0)], ".")
        count_nascent = np.where(has_nascent, t_total[span.clip(0)], 0.0)

        has_groups = bool(getattr(index, "has_multiple_groups", False))
        t_groups = (
            np.array([index.ref_groups[str(r)] for r in index.t_df["ref"].values], dtype=object)
            if has_groups
            else None
        )
        data = {
            "transcript_id": t_ids,
            "gene_id": index.t_df["g_id"].values,
            "gene_name": index.t_df["g_name"].values,
            "gene_type": index.t_df["g_type"].values,
            "ref": index.t_df["ref"].values,
        }
        if has_groups:
            data["group"] = t_groups
        data.update(
            {
                "strand": _strand_glyph(index.t_df["strand"].to_numpy()),
                "start": index.t_df["start"].values,
                "end": index.t_df["end"].values,
                "length": index.t_df["length"].values,
                "effective_length": eff,
                "em_effective_length": em_eff,
                "locus_id": self.locus_id_per_transcript,
                "nascent_id": nascent_id,
                "is_basic": index.t_df["is_basic"].values,
                "is_mane": index.t_df["is_mane"].values,
                "is_single_exon": is_single_exon,
                "count": count,
                "count_unambig": count_unambig,
                "count_em": count_em,
                "count_spliced": count_spliced,
                "count_own": count_own,
                "count_nascent": count_nascent,
                "tpm": tpm,
                "tpm_cond": tpm_cond,
                "tpm_total_rna": tpm_total_rna,
                "posterior_mean": pmean,
            }
        )
        if has_groups:
            data["group_tpm"] = _by_group(_tpm, count, eff, t_groups)
            group_tpm_cond = np.full(self.num_transcripts, np.nan, dtype=np.float64)
            group_tpm_cond[annot] = _by_group(
                _tpm_cond, count[annot], self._t_eff_len_cond[annot], t_groups[annot]
            )
            data["group_tpm_cond"] = group_tpm_cond
        df = pd.DataFrame(data)

        # Drop the synthetic spans (they are the nascent table's rows)
        df = df[~is_synthetic].reset_index(drop=True)
        for col in df.select_dtypes(include="category").columns:
            df[col] = df[col].cat.remove_unused_categories()
        # Sort by transcript_id for deterministic output
        df = df.sort_values("transcript_id").reset_index(drop=True)
        return df

    def get_gene_counts_df(self, index) -> pd.DataFrame:
        """Primary gene-level abundance estimates.

        A gene's counts sum its annotated transcripts, single-exon included. The synthetic spans
        are gene-neutral (one span may model transcripts of more than one gene): they are the rows
        of the nascent table (:meth:`get_nascent_quant_df`), never attributed to a gene here.

        Columns
        -------
        gene_id, gene_name, gene_type : identifiers + biotype
        ref, strand, start, end : genomic locus
        n_transcripts : int, number of annotated transcripts
        locus_id : int32, primary EM locus for this gene (-1 if none)
        effective_length : abundance-weighted effective length, Σc / Σ(c/L) over the gene's transcripts
            (their unweighted mean for a gene with no count)
        count : sum of annotated transcript counts
        count_unambig : uniquely-assigned count
        count_em : EM-assigned count
        count_spliced : spliced fragment count
        count_own : assigned fragments on units whose viable annotated-transcript candidates all belong to this gene
        shares_with : gene_id of the competing annotated gene with the largest shared fragment mass ("" when none)
        shares_count : assigned fragments on units shared with ``shares_with`` (0.0 <= shares_count <= count - count_own)
        tpm : transcripts per million, the sum of the gene's transcripts' TPMs
        tpm_cond : conditional-length TPM, the sum of the gene's annotated isoforms' finite ``tpm_cond``
            (``NaN`` iff all annotated isoforms have ``NaN`` ``tpm_cond``)
        """
        t_to_g = index.t_to_g_arr
        n_genes = index.num_genes
        # The annotated transcripts only: every synthetic span is its own gene row, so no aggregate puts its count on
        # an annotated gene, and the synthetic rows are dropped below
        annot_t = ~index.t_df["is_synthetic"].values
        annotated_mask = annot_t.astype(np.float64)
        t_counts_all = self.t_counts.sum(axis=1)

        def gene_cond(annotated_tpm_cond: np.ndarray) -> np.ndarray:
            """Each gene's sum of its annotated transcripts' conditional-length TPM, ``NaN`` where none has one."""
            t_cond = np.full(self.num_transcripts, np.nan, dtype=np.float64)
            t_cond[annot_t] = annotated_tpm_cond
            valid = np.isfinite(t_cond)
            has = _aggregate_to_gene(t_to_g, n_genes, valid.astype(np.float64)) > 0.0
            total = _aggregate_to_gene(t_to_g, n_genes, np.where(valid, t_cond, 0.0))
            return np.where(has, total, np.nan)

        cond = t_counts_all[annot_t], self._t_eff_len_cond[annot_t]
        g_tpm_cond = gene_cond(_tpm_cond(*cond))
        g_count = _aggregate_to_gene(t_to_g, n_genes, t_counts_all * annotated_mask)
        g_annot_unambig = _aggregate_to_gene(
            t_to_g, n_genes, self.unambig_counts.sum(axis=1) * annotated_mask
        )
        g_em_own = (
            self._em_gene_own_counts[:n_genes]
            if self._em_gene_own_counts is not None and self._em_gene_own_counts.size >= n_genes
            else np.zeros(n_genes, dtype=np.float64)
        )
        g_count_own = np.minimum(g_annot_unambig + g_em_own, g_count)
        g_ids_all = index.g_df["g_id"].astype(str).to_numpy()
        annotated_gene_all = ~index.g_df["is_synthetic"].to_numpy()
        shares_with = np.full(n_genes, "", dtype=object)
        shares_count = np.zeros(n_genes, dtype=np.float64)
        for g_idx, comps in self._em_gene_shared.items():
            if g_idx < 0 or g_idx >= n_genes or not annotated_gene_all[g_idx]:
                continue
            max_allowed = max(float(g_count[g_idx] - g_count_own[g_idx]), 0.0)
            if max_allowed <= 0.0:
                continue
            best_h = -1
            best_mass = 0.0
            best_id = ""
            for h_idx, mass in comps.items():
                if (
                    h_idx == g_idx
                    or h_idx < 0
                    or h_idx >= n_genes
                    or not annotated_gene_all[h_idx]
                    or mass <= 0.0
                ):
                    continue
                hid = g_ids_all[h_idx]
                if mass > best_mass or (mass == best_mass and (best_h < 0 or hid < best_id)):
                    best_h = h_idx
                    best_mass = mass
                    best_id = hid
            if best_h >= 0:
                shares_with[g_idx] = best_id
                shares_count[g_idx] = min(best_mass, max_allowed)
        columns = {
            "n_transcripts": _aggregate_to_gene(t_to_g, n_genes, annotated_mask).astype(int),
            # the locus of the gene's highest-count transcript
            "locus_id": _gene_locus_ids(
                t_to_g, n_genes, self.locus_id_per_transcript, t_counts_all
            ),
            "effective_length": _gene_effective_lengths(
                t_to_g, n_genes, t_counts_all, self._t_eff_len_output
            ),
            "count": g_count,
            "count_unambig": _aggregate_to_gene(t_to_g, n_genes, self.unambig_counts).sum(axis=1),
            "count_em": _aggregate_to_gene(
                t_to_g, n_genes, self.em_counts.sum(axis=1) * annotated_mask
            ),
            "count_spliced": _aggregate_to_gene(t_to_g, n_genes, self.t_counts)[
                :, list(SPLICED_COLS)
            ].sum(axis=1),
            "count_own": g_count_own,
            "shares_with": shares_with,
            "shares_count": shares_count,
        }
        annotated_gene = ~index.g_df["is_synthetic"].to_numpy()
        columns = {name: values[annotated_gene] for name, values in columns.items()}
        # Per-gene biotype (g_df carries no g_type): the first g_type per gene, keyed by the transcript→gene map
        g_type = (
            pd.Series(index.t_df["g_type"].to_numpy())
            .groupby(np.asarray(t_to_g))
            .first()
            .reindex(range(n_genes))
            .to_numpy()
        )[annotated_gene]

        has_groups = bool(getattr(index, "has_multiple_groups", False))
        g_refs = index.g_df["ref"].values[annotated_gene]
        g_groups = (
            np.array([index.ref_groups[str(r)] for r in g_refs], dtype=object)
            if has_groups
            else None
        )
        data = {
            "gene_id": index.g_df["g_id"].values[annotated_gene],
            "gene_name": index.g_df["g_name"].values[annotated_gene],
            "gene_type": g_type,
            "ref": g_refs,
        }
        if has_groups:
            data["group"] = g_groups
        data.update(
            {
                "strand": _strand_glyph(index.g_df["strand"].to_numpy()[annotated_gene]),
                "start": index.g_df["start"].values[annotated_gene],
                "end": index.g_df["end"].values[annotated_gene],
                **columns,
                "tpm": _tpm(columns["count"], columns["effective_length"]),
                "tpm_cond": g_tpm_cond[annotated_gene],
            }
        )
        if has_groups:
            data["group_tpm"] = _by_group(
                _tpm, columns["count"], columns["effective_length"], g_groups
            )
            t_groups = np.array(
                [index.ref_groups[str(r)] for r in index.t_df["ref"].values[annot_t]], dtype=object
            )
            data["group_tpm_cond"] = gene_cond(_by_group(_tpm_cond, *cond, t_groups))[
                annotated_gene
            ]
        df = pd.DataFrame(data)
        for col in df.select_dtypes(include="category").columns:
            df[col] = df[col].cat.remove_unused_categories()
        # Sort by gene_id for deterministic output
        return df.sort_values("gene_id").reset_index(drop=True)

    # ------------------------------------------------------------------
    # Output - nascent RNA table
    # ------------------------------------------------------------------

    def get_nascent_quant_df(self, index) -> pd.DataFrame:
        """Nascent RNA table: one row per synthetic span.

        A synthetic span is the transcript the index adds to model the unspliced RNA of the
        multi-exon transcripts whose merged span it is, and those transcripts name it in
        ``span_t_index``. A merged span that an annotated single-exon transcript covers gets no
        synthetic span: that transcript is annotated RNA, a row of the transcript table, and is no
        row here. Every synthetic span is made from the multi-exon transcripts that name it, so one that none names
        is an inconsistent index, refused.

        Columns
        -------
        nascent_id : str, the synthetic span's transcript ID
        effective_length : FL-marginal effective length floored at 1 (TPM's length)
        em_effective_length : the EM's effective length
        locus_id : int32, EM locus
        count : float, the span's own fragment count
        n_annotated : int, the annotated transcripts the span models (the ones that name it)
        count_annotated : float, the sum of their counts
        tpm_total_rna : float, TPM over all RNA (comparable to the transcript table's)
        """
        t_df = index.t_df
        is_synthetic = t_df["is_synthetic"].values

        if not is_synthetic.any():
            return pd.DataFrame(
                {
                    "nascent_id": pd.Series(dtype="object"),
                    "effective_length": pd.Series(dtype=np.float64),
                    "em_effective_length": pd.Series(dtype=np.float64),
                    "locus_id": pd.Series(dtype=np.int32),
                    "count": pd.Series(dtype=np.float64),
                    "n_annotated": pd.Series(dtype=np.int64),
                    "count_annotated": pd.Series(dtype=np.float64),
                    "tpm_total_rna": pd.Series(dtype=np.float64),
                },
                columns=list(_NASCENT_COLUMNS),
            )

        t_total = self.t_counts.sum(axis=1)
        # The span → named-by aggregation once (span_t_index is in the index schema)
        n_annotated_per_span, count_annotated_per_span = _span_children_counts(
            t_df["span_t_index"].values,
            t_total,
            n_transcripts=len(t_df),
        )
        idx = np.where(is_synthetic)[0]
        unnamed = idx[n_annotated_per_span[idx] == 0]
        if unnamed.size:
            raise ValueError(
                f"the index holds {unnamed.size} synthetic span(s) no transcript names (first: "
                f"{t_df['t_id'].iloc[int(unnamed[0])]!r}); a span is made from the transcripts that name it, so the "
                "index is inconsistent: rebuild it"
            )
        counts = t_total[idx]
        eff = self._t_eff_len_output[idx]

        # Total RNA TPM over the annotated + synthetic pool, so it is comparable to the transcript table's
        tpm_total_rna = _tpm(t_total, self._t_eff_len_output)[idx]

        df = pd.DataFrame(
            {
                "nascent_id": t_df["t_id"].values[idx],
                "effective_length": eff,
                "em_effective_length": self._t_eff_len_em[idx],
                "locus_id": self.locus_id_per_transcript[idx],
                "count": counts,
                "n_annotated": n_annotated_per_span[idx],
                "count_annotated": count_annotated_per_span[idx],
                "tpm_total_rna": tpm_total_rna,
            },
            columns=list(_NASCENT_COLUMNS),
        )
        for col in df.select_dtypes(include="category").columns:
            df[col] = df[col].cat.remove_unused_categories()
        return df.sort_values("nascent_id").reset_index(drop=True)

    # ------------------------------------------------------------------
    # Output - locus-level breakdown
    # ------------------------------------------------------------------

    def get_loci_df(self, index) -> pd.DataFrame:
        """Locus-level output: one row per EM locus, its count by population.

        Returns an empty DataFrame (with correct columns) if no loci
        were processed.

        Columns
        -------
        locus_id : int, sequential locus identifier
        locus_span_bp : int, merged genomic footprint in base pairs
        n_transcripts : int, annotated transcripts in the locus
        n_nascent : int, synthetic spans in the locus
        n_genes : int, annotated genes
        n_em_fragments : int, ambiguous fragments entering EM
        count_unambig : float, unambiguous (splice-confirmed) fragments on the annotated transcripts
        count_annotated : float, the annotated transcripts' count (EM + unambig)
        count_nascent : float, the synthetic spans' count
        count_gdna : float, gDNA count from the locus EM
        count : float, count_annotated + count_nascent + count_gdna
        fraction_gdna : float, count_gdna / count
        count_gdna_prior : float, per-locus gDNA Dirichlet prior scalar
        count_rna_prior : float, per-locus RNA Dirichlet prior scalar
        has_gdna : bool, whether the locus admits a gDNA component
        gdna_em_effective_length : float
            Exposure-adjusted EM effective length for the locus gDNA component.
        """
        if not self.locus_results:
            return pd.DataFrame(
                {
                    "locus_id": pd.Series(dtype=np.int64),
                    "locus_span_bp": pd.Series(dtype=np.int64),
                    "n_transcripts": pd.Series(dtype=np.int64),
                    "n_nascent": pd.Series(dtype=np.int64),
                    "n_genes": pd.Series(dtype=np.int64),
                    "n_em_fragments": pd.Series(dtype=np.int64),
                    "count_unambig": pd.Series(dtype=np.float64),
                    "count_annotated": pd.Series(dtype=np.float64),
                    "count_nascent": pd.Series(dtype=np.float64),
                    "count_gdna": pd.Series(dtype=np.float64),
                    "count": pd.Series(dtype=np.float64),
                    "fraction_gdna": pd.Series(dtype=np.float64),
                    "count_gdna_prior": pd.Series(dtype=np.float64),
                    "count_rna_prior": pd.Series(dtype=np.float64),
                    "has_gdna": pd.Series(dtype=bool),
                    "gdna_em_effective_length": pd.Series(dtype=np.float64),
                },
                columns=list(_LOCI_COLUMNS),
            )

        t_total = self.t_counts.sum(axis=1)
        t_unambig = self.unambig_counts.sum(axis=1)
        is_synthetic = index.t_df["is_synthetic"].values
        locus_ids = self.locus_id_per_transcript
        # Transcripts grouped by locus once, by a stable sort that keeps each locus's members in index order, so
        # every sum adds the values a per-locus mask would select, in the same order
        order = np.argsort(locus_ids, kind="stable")
        sorted_ids = locus_ids[order]
        # Every locus's member range in two vectorised searches rather than one call per locus
        lids = np.array([r["locus_id"] for r in self.locus_results], dtype=sorted_ids.dtype)
        first = np.searchsorted(sorted_ids, lids, side="left")
        last = np.searchsorted(sorted_ids, lids, side="right")
        rows = [
            _locus_row(r, order[lo:hi], t_total, t_unambig, is_synthetic)
            for r, lo, hi in zip(self.locus_results, first, last)
        ]
        return pd.DataFrame(rows, columns=list(_LOCI_COLUMNS))
