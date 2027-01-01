"""rigel.scoring — the native fragment scorer, built from one run's models.

The fragment-scoring math lives in the C++ extension (``src/rigel/native/scoring.cpp``). :func:`build_scorer` gathers
what it reads — the trained strand and fragment-length models, the penalties and the index's transcript geometry —
into one ``NativeFragmentScorer``, which ``rigel.routing.FragmentRouter`` drives over the buffer. A hit's sequence is
priced at the library's own mismatch rate (:func:`sequence_log_penalties`).
"""

import math

import numpy as np

from .config import CONSTANTS, FragmentScoringConfig


#: A base is one of four.
_N_BASES = 4


def sequence_log_penalties(mismatch_rate: float | None) -> tuple[float, float]:
    """A hit's two sequence prices per base, each against an aligned base that matches: ``(mismatch, clip)``.

    At the library's mismatch rate ε an aligned base reads its reference base with probability 1 − ε and each of the
    three others with ε/3, while a soft-clipped base is placed nowhere and reads at the composition of the four bases,
    ¼. So a mismatch costs log[ε / (3(1 − ε))] and a clipped base log[1 / (4(1 − ε))]. With no unique unspliced base
    read with NM to read ε on, a hit's sequence is not priced.

    At ε = 3/4 a mismatch is as likely as a match and a clipped base as an aligned one, so both prices reach 0. NM
    counts deleted bases, which no read base aligns, so a library's rate can reach 3/4 and pass it; its sequence then
    distinguishes no hit from another and is not priced (:func:`sequence_is_priced`).
    """
    if mismatch_rate is None:
        return 0.0, 0.0
    eps = float(mismatch_rate)
    if not eps > 0.0:
        raise ValueError(f"a mismatch rate of {eps:g} is one no count gives")
    if not sequence_is_priced(eps):
        return 0.0, 0.0
    return math.log(eps) - math.log((_N_BASES - 1) * (1.0 - eps)), -math.log(_N_BASES * (1.0 - eps))


def sequence_is_priced(mismatch_rate: float | None) -> bool:
    """Whether a library's mismatch rate prices a hit's sequence: it is read (not ``None``) and below 3/4, where a
    mismatch is still less likely than a match."""
    return mismatch_rate is not None and mismatch_rate < (_N_BASES - 1) / _N_BASES


def build_scorer(
    strand_models,
    rna_fl,
    gdna_fl,
    index,
    *,
    overhang_log_penalty: float = FragmentScoringConfig().overhang_log_penalty,
    mismatch_log_penalty: float = 0.0,
    clip_log_penalty: float = 0.0,
    pruning_min_posterior: float = FragmentScoringConfig.pruning_min_posterior,
    t_eff_len_em=None,
    gdna_ref_log_weight=None,
):
    """The run's ``NativeFragmentScorer``.

    Parameters
    ----------
    strand_models : StrandModels
    rna_fl, gdna_fl : FragmentLengthModel
        The finalised RNA and gDNA fragment-length scoring models.
    index : TranscriptIndex
    overhang_log_penalty : float
        Log-penalty per base of overhang (``FragmentScoringConfig``'s).
    mismatch_log_penalty, clip_log_penalty : float
        The library's sequence prices (:func:`sequence_log_penalties`): per NM mismatch and per soft-clipped base on a
        multimapper's hits, and per junction mismatch on every candidate; 0, the default, prices no sequence, and a
        junction mismatch then costs ``overhang_log_penalty``.
    pruning_min_posterior : float
        A candidate whose likelihood falls below this fraction of its pool's best is pruned.
    t_eff_len_em : np.ndarray or None
        Per-transcript unfloored EM effective lengths. A transcript whose yield is 0 cannot emit RNA on either the
        deterministic path or the EM path. ``None`` treats every transcript as able to emit.
    gdna_ref_log_weight : np.ndarray or None
        float64[n_refs] — the log of gDNA's rate in each reference's group over the highest group's
        (``calibration.group_slice.GroupRates``), which a place's gDNA term takes after pruning. ``None``: one rate.
    """
    from .native import NativeFragmentScorer

    p_sense = strand_models.exonic_spliced.p_r1_sense
    p_antisense = strand_models.exonic_spliced.p_r1_antisense
    # Pool-separated likelihood pruning: Δ = -log(threshold)
    threshold = max(pruning_min_posterior, CONSTANTS.scoring.pruning_floor)
    # The coverage weight's exon CSR, built once by the index and cached there
    exon_offsets, exon_starts, exon_ends, exon_cumsum = index.build_exon_csr()
    t_df = index.t_df
    t_can_emit = (
        None
        if t_eff_len_em is None
        else np.ascontiguousarray(np.asarray(t_eff_len_em, dtype=np.float64) > 0.0, dtype=np.uint8)
    )
    t_refs_str = t_df["ref"].astype(str).to_numpy()
    ref_map = getattr(index, "ref_name_to_id", None)
    unobs = getattr(index, "unobservable_df", None)
    unobs_csr = index.unobservable_csr() if unobs is not None and len(unobs) > 0 else None
    if ref_map:
        t_ref_arr = np.ascontiguousarray([ref_map.get(r, -1) for r in t_refs_str], dtype=np.int32)
    else:
        t_ref_arr = np.ascontiguousarray(
            np.unique(t_refs_str, return_inverse=True)[1], dtype=np.int32
        )
    return NativeFragmentScorer(
        log_p_sense=math.log(p_sense),
        log_p_antisense=math.log(p_antisense),
        r1_antisense=not strand_models.read1_sense,
        overhang_log_penalty=float(overhang_log_penalty),
        mismatch_log_penalty=float(mismatch_log_penalty),
        clip_log_penalty=float(clip_log_penalty),
        fl_log_prob=rna_fl._log_prob,
        gdna_fl_log_prob=gdna_fl._log_prob,
        t_strand_arr=np.ascontiguousarray(index.t_to_strand_arr, dtype=np.int8),
        t_length_arr=np.ascontiguousarray(t_df["length"].values, dtype=np.int32),
        exon_offsets=np.ascontiguousarray(exon_offsets, dtype=np.int32),
        exon_starts=np.ascontiguousarray(exon_starts, dtype=np.int32),
        exon_ends=np.ascontiguousarray(exon_ends, dtype=np.int32),
        exon_cumsum=np.ascontiguousarray(exon_cumsum, dtype=np.int32),
        # Only rigel's synthetic spans form the span pool; an annotated single-exon transcript is pruned with the
        # annotated ones, even one carrying a multi-exon transcript's span
        t_is_synthetic_arr=np.ascontiguousarray(t_df["is_synthetic"].values, dtype=np.uint8),
        # Each transcript's reference, in canonical ref_id order when available (keying places and unobservable runs)
        t_ref_arr=t_ref_arr,
        pruning_max_ll_delta=-math.log(threshold) if threshold < 1.0 else 0.0,
        t_can_emit=t_can_emit,
        unobservable_csr=unobs_csr,
        gdna_ref_log_weight=gdna_ref_log_weight,
    )
