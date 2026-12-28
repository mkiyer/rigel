"""rigel.locus_partition — the per-locus EM's inputs, from the global ``ScoredFragments`` CSR.

Each locus is a ``LocusView``: its unit indices beside the shared global arrays, never copied. Unrelated to the region
partition.
"""

from dataclasses import dataclass

import numpy as np

from .buffer import FRAG_MULTIMAPPER
from .native import EM_WINNER_GDNA, EM_WINNER_INTERGENIC, PackedCoverage, PackedLikelihoods
from .scored_fragments import ScoredFragments


@dataclass(slots=True)
class LocusView:
    """One locus's view of the shared read-only global ``ScoredFragments`` CSR, which
    ``_em_impl.batch_locus_em_partitioned`` reads at the rows ``unit_indices`` names."""

    locus_id: int
    n_units: int
    n_candidates: int
    n_gdna_eligible: int
    unit_indices: np.ndarray
    offsets: np.ndarray
    t_indices: np.ndarray
    log_liks: PackedLikelihoods
    count_cols: np.ndarray
    coverage_weights: PackedCoverage
    gdna_excluded: np.ndarray
    gdna_log_liks: np.ndarray
    intergenic_log_liks: np.ndarray
    _global_frag_ids: np.ndarray | None = None
    _global_frag_class: np.ndarray | None = None
    _global_best_hits: np.ndarray | None = None

    @property
    def frag_ids(self) -> np.ndarray | None:
        if self._global_frag_ids is None:
            return None
        return np.ascontiguousarray(self._global_frag_ids[self.unit_indices], dtype=np.int64)

    @property
    def frag_class(self) -> np.ndarray | None:
        if self._global_frag_class is None:
            return None
        return np.ascontiguousarray(self._global_frag_class[self.unit_indices], dtype=np.uint8)


def view_and_free(
    em_data: ScoredFragments,
    multi_loci: list,
) -> dict[int, LocusView]:
    """Build zero-copy ``LocusView`` objects over ``em_data`` and release ``em_data``'s references."""
    offsets = em_data.offsets
    t_indices = em_data.t_indices
    log_liks = em_data.log_liks
    count_cols = em_data.count_cols
    coverage_weights = em_data.coverage_weights
    gdna_excluded = em_data.gdna_excluded
    if gdna_excluded.dtype in (np.bool_, np.int8):
        gdna_excluded = gdna_excluded.view(np.uint8)
    gdna_log_liks = em_data.gdna_log_liks
    intergenic_log_liks = em_data.intergenic_log_liks
    if intergenic_log_liks is None:
        intergenic_log_liks = np.full(len(gdna_log_liks), -np.inf, dtype=np.float32)
    frag_ids = em_data.frag_ids
    frag_class = em_data.frag_class
    best_hits = em_data.best_hits
    if frag_class is not None and frag_class.dtype in (np.bool_, np.int8):
        frag_class = frag_class.view(np.uint8)

    # Clear all references on em_data so only the LocusView objects own the global CSR.
    for attr in (
        "offsets",
        "t_indices",
        "log_liks",
        "count_cols",
        "coverage_weights",
        "gdna_excluded",
        "gdna_log_liks",
        "intergenic_log_liks",
        "frag_ids",
        "frag_class",
        "best_hits",
    ):
        setattr(em_data, attr, None)

    cand_counts = np.diff(offsets)
    eligible = (gdna_excluded == 0) & np.isfinite(gdna_log_liks)
    views: dict[int, LocusView] = {}
    for li, locus in enumerate(multi_loci):
        u = locus.unit_indices
        views[li] = LocusView(
            locus_id=li,
            n_units=int(u.shape[0]),
            n_candidates=int(cand_counts[u].sum()),
            n_gdna_eligible=int(np.count_nonzero(eligible[u])),
            unit_indices=u,
            offsets=offsets,
            t_indices=t_indices,
            log_liks=log_liks,
            count_cols=count_cols,
            coverage_weights=coverage_weights,
            gdna_excluded=gdna_excluded,
            gdna_log_liks=gdna_log_liks,
            intergenic_log_liks=intergenic_log_liks,
            _global_frag_ids=frag_ids,
            _global_frag_class=frag_class,
            _global_best_hits=best_hits,
        )
    del cand_counts, eligible
    return views


def winning_hits(views: list[LocusView], winner_tid: np.ndarray) -> np.ndarray:
    """The hit each unit is placed at, over the views' units in turn, given each one's winner (a transcript or an
    ``EM_WINNER_*`` code): the one a multimapper's winner scores best at (``ScoredFragments.best_hits``), 0 for a
    fragment with one hit, and -1 where nothing won (a winner of -1)."""
    shared = views[0]  # every view reads the same global arrays
    hits = np.where(winner_tid == -1, -1, 0).astype(np.int32)
    unit = np.concatenate([v.unit_indices for v in views])
    placed = np.flatnonzero((shared._global_frag_class[unit] == FRAG_MULTIMAPPER) & (hits == 0))
    unit, winner = unit[placed], winner_tid[placed]
    stop = shared.offsets[unit + 1]
    # a unit's candidates ascend, so its winner is found by halving
    at, last = shared.offsets[unit], stop - 1
    while (at < last).any():
        middle = (at + last) // 2
        below = shared.t_indices[middle] < winner
        at, last = np.where(below, middle + 1, at), np.where(below, last, middle)
    # a multimapper's hits are its candidates', then its gDNA's and its intergenic term's: counted from their end
    back = np.where(
        winner == EM_WINNER_INTERGENIC, 1, np.where(winner == EM_WINNER_GDNA, 2, stop - at + 2)
    )
    multi = np.flatnonzero(shared._global_frag_class == FRAG_MULTIMAPPER)
    ends = np.cumsum(shared.offsets[multi + 1] - shared.offsets[multi] + 2)
    hits[placed] = shared._global_best_hits[ends[np.searchsorted(multi, unit)] - back]
    return hits
