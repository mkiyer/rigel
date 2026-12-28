"""One held record scored by `rigel.second_pass`'s own kernels, from factors written by hand."""

import numpy as np

from rigel.second_pass import _combine_joint, _strand_terms


def strand_terms(*, align: int, implied_strand: int, rna_sense_frac: float) -> tuple[float, float]:
    """``(spliced, genomic)`` of one fragment (`second_pass._strand_terms`)."""
    spliced, genomic = _strand_terms(np.array([align]), np.array([implied_strand]), rna_sense_frac)
    return float(spliced[0]), float(genomic[0])


def combine_factors(
    density,
    length_likelihood,
    strand,
    placement_abundance=None,
    sequence=None,
    placement_offsets=None,
    *,
    implies=None,
    observed_spliced=None,
    measured_abundance=None,
) -> tuple[np.ndarray, bool]:
    """``(scores, undecided)`` of one record (`second_pass._combine_joint`): one placement unless ``placement_offsets``
    gives more, and with ``placement_abundance`` every path unspliced unless ``implies`` marks it. No junction is
    shared between paths."""
    n = len(density)
    offsets = np.asarray([0, n] if placement_offsets is None else placement_offsets, np.int64)
    scores, undecided = _combine_joint(
        np.array([0, offsets.size - 1], np.int64),
        offsets,
        density=density,
        length_likelihood=length_likelihood,
        strand=strand,
        placement_abundance=np.ones(n) if placement_abundance is None else placement_abundance,
        sequence=np.zeros(n) if sequence is None else sequence,
        observed_spliced=np.zeros(offsets.size - 1, bool)
        if observed_spliced is None
        else observed_spliced,
        implies=np.full(n, placement_abundance is None) if implies is None else implies,
        measured_abundance=measured_abundance,
    )
    return scores, bool(undecided[0])
