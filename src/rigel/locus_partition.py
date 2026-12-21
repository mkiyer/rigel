"""rigel.locus_partition — scatter the global ``ScoredFragments`` CSR into one ``LocusPartition`` per locus.

The per-locus EM's inputs (unrelated to the region partition). Each global array is freed as soon as it is scattered,
to bound peak memory.
"""

from dataclasses import dataclass
from functools import partial

import numpy as np

from .native import (
    PackedCoverage,
    PackedLikelihoods,
    build_partition_offsets,
    scatter_coverage,
    scatter_likelihoods,
    scatter_candidates_f32,
    scatter_candidates_i32,
    scatter_candidates_u8,
    scatter_units_f32,
    scatter_units_i64,
    scatter_units_u8,
)
from .scored_fragments import LocusPartition, ScoredFragments


def partition_and_free(
    em_data: ScoredFragments,
    multi_loci: list,
    *,
    n_threads: int = 1,
) -> dict[int, LocusPartition]:
    """Scatter the global CSR into per-locus partitions, freeing each global array once scattered.

    Parameters
    ----------
    em_data : ScoredFragments
        Global CSR arrays. All data arrays are set to None after scatter.
    multi_loci : list[MultiLocus]
        MultiLocus objects with ``unit_indices`` arrays.
    n_threads : int
        Thread budget for copying large loci within a column, as for the EM.

    Returns
    -------
    dict[int, LocusPartition]
        Mapping from multi-locus index to LocusPartition. Likelihoods and coverage
        retain their input representation, packed or dense.
    """
    n_loci = len(multi_loci)
    locus_units = [locus.unit_indices for locus in multi_loci]

    # ---- Build per-locus CSR offsets ----
    offsets_list = build_partition_offsets(em_data.offsets, locus_units, n_loci)

    # Keep compact columns packed when gathering rows in locus order.
    likelihoods = (
        partial(scatter_likelihoods, keep_packed=True)
        if isinstance(em_data.log_liks, PackedLikelihoods)
        else scatter_candidates_f32
    )
    coverage = (
        partial(scatter_coverage, keep_packed=True)
        if isinstance(em_data.coverage_weights, PackedCoverage)
        else scatter_candidates_f32
    )
    cand_results = {}
    for attr, scatter_fn in (
        ("log_liks", likelihoods),
        ("t_indices", scatter_candidates_i32),
        ("count_cols", scatter_candidates_u8),
        ("coverage_weights", coverage),
    ):
        global_arr = getattr(em_data, attr)
        cand_results[attr] = scatter_fn(
            global_arr, em_data.offsets, locus_units, offsets_list, n_loci, n_threads
        )
        setattr(em_data, attr, None)
        del global_arr

    # The global offsets have been scattered into per-locus arrays; release them.
    em_data.offsets = None

    # ---- Scatter per-unit arrays ----
    if em_data.intergenic_log_liks is None:
        em_data.intergenic_log_liks = np.full(len(em_data.gdna_log_liks), -np.inf, dtype=np.float32)
    UNIT_ARRAYS = [
        ("gdna_log_liks", scatter_units_f32),
        ("intergenic_log_liks", scatter_units_f32),
        ("gdna_excluded", scatter_units_u8),
        ("frag_ids", scatter_units_i64),
        ("frag_class", scatter_units_u8),
    ]
    unit_results = {}
    for attr, scatter_fn in UNIT_ARRAYS:
        global_arr = getattr(em_data, attr)
        if global_arr is None:
            unit_results[attr] = None
            continue
        if global_arr.dtype in (np.bool_, np.int8):
            global_arr = global_arr.view(np.uint8)
        unit_results[attr] = scatter_fn(global_arr, locus_units, n_loci, n_threads)
        setattr(em_data, attr, None)
        del global_arr

    # ---- Assemble LocusPartition objects ----
    frag_ids_list = unit_results["frag_ids"]
    frag_class_list = unit_results["frag_class"]
    partitions = {}
    for li in range(n_loci):
        partitions[li] = LocusPartition(
            locus_id=li,
            n_units=len(offsets_list[li]) - 1,
            n_candidates=int(offsets_list[li][-1]),
            offsets=offsets_list[li],
            t_indices=cand_results["t_indices"][li],
            log_liks=cand_results["log_liks"][li],
            count_cols=cand_results["count_cols"][li],
            coverage_weights=cand_results["coverage_weights"][li],
            gdna_excluded=unit_results["gdna_excluded"][li],
            gdna_log_liks=unit_results["gdna_log_liks"][li],
            intergenic_log_liks=unit_results["intergenic_log_liks"][li],
            frag_ids=None if frag_ids_list is None else frag_ids_list[li],
            frag_class=None if frag_class_list is None else frag_class_list[li],
        )

    return partitions


_DEFAULT_PARTITION_AND_FREE = partition_and_free


@dataclass(slots=True)
class LocusView:
    """Zero-copy view of one locus into the shared read-only global ``ScoredFragments`` CSR.

    Recognised directly by ``_em_impl.batch_locus_em_partitioned`` via ``unit_indices`` so
    per-candidate arrays (``t_indices``, ``log_liks``, ``count_cols``, ``coverage_weights``)
    are never copied into per-locus allocations.
    """

    locus_id: int
    n_units: int
    n_candidates: int
    n_gdna_eligible: int
    unit_indices: np.ndarray
    offsets: np.ndarray
    t_indices: np.ndarray
    log_liks: object
    count_cols: np.ndarray
    coverage_weights: object
    gdna_excluded: np.ndarray
    gdna_log_liks: np.ndarray
    intergenic_log_liks: np.ndarray
    _global_frag_ids: np.ndarray | None = None
    _global_frag_class: np.ndarray | None = None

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
        )
    del cand_counts, eligible
    return views
