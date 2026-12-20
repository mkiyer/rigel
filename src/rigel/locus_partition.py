"""rigel.locus_partition — scatter the global ``ScoredFragments`` CSR into one ``LocusPartition`` per locus.

The per-locus EM's inputs (unrelated to the region partition). Each global array is freed as soon as it is scattered,
to bound peak memory.
"""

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
