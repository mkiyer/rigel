"""The annotated-sj opportunity: the length tilt of the spliced pool (layer 2, opportunity).

The spliced pool (fragments whose path used an annotated sj) is a length-dependent selection: a longer fragment
crosses an sj more often, so the pool reads long against the library's RNA lengths. The tilt is computable from the
annotation. For a transcript with exon lengths ``e_1 .. e_K`` in transcript space and ``L = SUM e_i``, the starts at
which a length-``w`` window crosses at least one sj number::

    A_j(w)  =  (L - w + 1)+  -  SUM_i (e_i - w + 1)+

by the complement: a window crosses no sj iff it lies inside one exon, and the exons partition those placements, so
no inclusion-exclusion is needed. Over transcripts, weighted by molar abundance ``theta``::

    T(w) = SUM_t theta_t (L_t - w + 1)+          every placement
    A(w) = SUM_t theta_t A_j(w, t)               the placements that cross something
    pi(w) = A(w) / T(w)                          the probability a placement lands in the pool

and the corrected pool is ``pool(w) / pi(w)``. The divisor is ``pi``, not ``A``: ``A`` alone recovers the law lengths
were drawn from, while consumers need the law the library realizes, the drawn one weighted by its placements ``T``;
and because ``A`` and ``T`` sum over the same transcripts, the ratio tolerates a wrong ``theta``. ``theta`` must be
molar (copies), never a fragment count, which would apply the length weighting twice.
:func:`crossing_probability_from_index` weights every non-synthetic transcript equally, which needs no expression
estimate because the ratio cancels most of the dependence on ``theta``.

Gate: ``tests/calibration/test_sj_opportunity.py``.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .gdna_opportunity import contained_opportunity

if TYPE_CHECKING:
    from ..index import TranscriptIndex

__all__ = [
    "crossing_probability",
    "crossing_probability_from_index",
    "detilt_pool",
    "sj_opportunity",
]


def sj_opportunity(
    exon_lengths: np.ndarray,
    transcript_offsets: np.ndarray,
    theta: np.ndarray,
    max_length: int,
) -> tuple[np.ndarray, np.ndarray]:
    """``(T, A)``: total and sj-crossing placements, abundance-weighted, over ``w``.

    Parameters
    ----------
    exon_lengths
        int[n_exons] — every exon's length in transcript space, CSR-packed by transcript.
    transcript_offsets
        int[n_transcripts + 1] — the CSR offsets into ``exon_lengths``.
    theta
        float[n_transcripts] — molar abundance. A zero excludes the transcript entirely.
    max_length
        the largest fragment length to return, inclusive.

    Both curves come from the same two length spectra, one over transcripts and one over exons, so they agree on
    what a length is.
    """
    exon_lengths = np.asarray(exon_lengths, dtype=np.int64)
    transcript_offsets = np.asarray(transcript_offsets, dtype=np.int64)
    theta = np.asarray(theta, dtype=np.float64)
    if theta.size != transcript_offsets.size - 1:
        raise ValueError(
            f"theta has {theta.size} entries for {transcript_offsets.size - 1} transcripts"
        )

    n_exons = np.diff(transcript_offsets)
    # a prefix-sum difference, because `add.reduceat` mishandles an empty slice and a transcript with no cached
    # exons is an ordinary state
    prefix = np.concatenate([[0], np.cumsum(exon_lengths)])
    transcript_lengths = prefix[transcript_offsets[1:]] - prefix[transcript_offsets[:-1]]

    total = contained_opportunity(transcript_lengths, max_length, weights=theta)
    inside_one_exon = contained_opportunity(
        exon_lengths, max_length, weights=np.repeat(theta, n_exons)
    )
    crossing = total - inside_one_exon

    # Bin 0 is not a fragment length, and the complement identity is negative there: a zero-length window sits on an
    # exon boundary, so `SUM_i (e_i + 1)` counts every internal boundary twice and `A_j(0) = 1 - K`. Both curves are
    # defined on `w >= 1`, so bin 0 is zeroed rather than left a negative divisor.
    total[0] = 0.0
    crossing[0] = 0.0
    return total, crossing


def crossing_probability(
    exon_lengths: np.ndarray,
    transcript_offsets: np.ndarray,
    theta: np.ndarray,
    max_length: int,
) -> np.ndarray:
    """``pi(w) = A(w) / T(w)``: the chance a uniformly placed length-``w`` fragment crosses an sj.

    Zero where there are no placements (``w`` beyond every expressed transcript): the pool cannot hold such a fragment.
    """
    total, crossing = sj_opportunity(exon_lengths, transcript_offsets, theta, max_length)
    return np.divide(crossing, total, out=np.zeros_like(total), where=total > 0.0)


def crossing_probability_from_index(index: "TranscriptIndex", max_length: int) -> np.ndarray:
    """``pi(w)`` for an index, weighting every non-synthetic transcript equally over observable exon runs.

    The filter is ``~is_synthetic`` alone. Synthetic spans are not sequenced molecules, while a single-exon
    transcript is a real one and must stay in: it adds placements to ``T`` and none to ``A``. Exons are cut at
    ``index.unobservable_df`` so ``T(w)`` counts observable placements across unmasked transcript runs and
    ``A(w)`` subtracts placements wholly inside one observable exon piece; with no masked exon this matches
    the unmasked formula bit-for-bit.
    """
    offsets, exon_starts, exon_ends, exon_cumsum = (
        np.asarray(a, dtype=np.int64) for a in index.build_exon_csr()
    )
    is_real = ~index.t_df["is_synthetic"].to_numpy(dtype=bool)
    from .splice_graph import (
        _mask_touched_transcripts,
        _merged_mask_by_ref,
        _transcript_mask_intervals,
    )

    mask_by_ref = _merged_mask_by_ref(getattr(index, "unobservable_df", None))
    if not mask_by_ref:
        return crossing_probability(
            exon_ends - exon_starts, offsets, is_real.astype(np.float64), max_length
        )

    t_refs = index.t_df["ref"].astype(str).to_numpy()
    touched = _mask_touched_transcripts(
        offsets, exon_starts, exon_ends, t_refs, is_real, mask_by_ref
    )
    if not touched.any():
        return crossing_probability(
            exon_ends - exon_starts, offsets, is_real.astype(np.float64), max_length
        )

    # Untouched real transcripts contribute their raw transcript and exon lengths.
    total, crossing = sj_opportunity(
        exon_ends - exon_starts, offsets, (is_real & ~touched).astype(np.float64), max_length
    )

    # Touched real transcripts contribute observable transcript runs to T(w) and observable exon pieces to U(w).
    run_lens: list[np.ndarray] = []
    piece_lens: list[np.ndarray] = []
    for ti in np.flatnonzero(touched).tolist():
        o0, o1 = int(offsets[ti]), int(offsets[ti + 1])
        es, ee, cs = exon_starts[o0:o1], exon_ends[o0:o1], exon_cumsum[o0:o1]
        tx_len = int(cs[-1] + (ee[-1] - es[-1]))
        ms, me = mask_by_ref[str(t_refs[ti])]
        mts, mte = _transcript_mask_intervals(es, ee, cs, ms, me)
        runs = np.r_[mts, tx_len] - np.r_[0, mte]
        runs = runs[runs > 0]
        if runs.size:
            run_lens.append(runs)
        cuts = np.unique(np.concatenate(([0, tx_len], cs[1:], mts, mte)))
        a, b = cuts[:-1], cuts[1:]
        j = np.searchsorted(mts, a, side="right") - 1
        masked = (j >= 0) & (a < mte[np.maximum(j, 0)])
        pieces = (b - a)[~masked]
        if pieces.size:
            piece_lens.append(pieces)

    if run_lens:
        t_runs = contained_opportunity(np.concatenate(run_lens), max_length)
        t_pieces = contained_opportunity(np.concatenate(piece_lens), max_length)
        t_runs[0] = 0.0
        t_pieces[0] = 0.0
        total = total + t_runs
        crossing = crossing + (t_runs - t_pieces)

    return np.divide(crossing, total, out=np.zeros_like(total), where=total > 0.0)


def detilt_pool(counts: np.ndarray, crossing_probability: np.ndarray) -> np.ndarray:
    """Divide a pool histogram by its selection probability, keeping its total.

    De-tilting changes the pool's shape, not how many fragments stand behind it, so the total is preserved for any
    consumer that reads it as an evidence weight. A bin whose probability is zero cannot legitimately hold mass (a
    fragment is in the pool only through a placement the probability counts); it contributes nothing and the surviving
    mass is renormalised over it. With no opportunity anywhere (every transcript single-exon, or an empty annotation)
    ``counts`` comes back unchanged: a correction with no information is inert.
    """
    counts = np.asarray(counts, dtype=np.float64)
    pi = np.asarray(crossing_probability, dtype=np.float64)
    if pi.size < counts.size:
        pi = np.concatenate([pi, np.zeros(counts.size - pi.size)])
    pi = pi[: counts.size]

    out = np.divide(counts, pi, out=np.zeros_like(counts), where=pi > 0.0)
    scale = out.sum()
    if scale <= 0.0:
        return counts.copy()
    return out * (counts.sum() / scale)
