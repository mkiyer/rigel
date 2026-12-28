"""The chance that a gDNA fragment lies wholly between genes, by its length (layer 2, opportunity).

gDNA's length law is read from the fragments contained in one intergenic region (``fl``). A longer fragment fits there
less often, so the pool's lengths are divided by this chance. For regions of lengths ``ell_n`` a length-``w`` fragment
has ::

    A(w) = SUM_n (ell_n - w + 1)+

starts inside one of them, of the ``T(w) = SUM_refs (L_ref - w + 1)+`` it has in the genome, and the chance is
``pi(w) = A(w)/T(w)``, as for the sj pool (:mod:`rigel.calibration.sj_opportunity`): ``count/A`` recovers the law lengths
were drawn from, while consumers need the law the library realizes. It takes gDNA to be placed uniformly. Hybrid capture
breaks that, and a captured fragment between genes is still gDNA: capture moves the pool's size, and its lengths by no
more than a captured fragment's differ from any other's.

Gate: ``tests/calibration/test_gdna_opportunity.py``.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .region_arrays import observable_pieces, observable_stretches
from .signature import RegionType, coarse_type_array

if TYPE_CHECKING:
    from .region_arrays import RegionArrays

__all__ = ["contained_opportunity", "intergenic_probability"]


def contained_opportunity(
    region_lengths: np.ndarray, max_width: int, weights: np.ndarray | None = None
) -> np.ndarray:
    """``SUM_n weight_n (ell_n - w + 1)+``: the starts at which a length-``w`` fragment fits inside one region, each
    region counted at its weight (once, with no weights).

    O(max_width + n): regions longer than ``max_width`` always contribute, so they reduce to
    ``sum(weight·ell) - (w - 1) * sum(weight)``, and the rest come from a weighted length histogram's reverse
    cumulative sums.
    """
    lengths = np.asarray(region_lengths, dtype=np.int64)
    weight = (
        np.ones(lengths.shape, dtype=np.float64)
        if weights is None
        else np.asarray(weights, dtype=np.float64)
    )
    width = np.arange(max_width + 1, dtype=np.float64)

    long = lengths > max_width
    out = float((weight * lengths)[long].sum()) - (width - 1.0) * float(weight[long].sum())

    short = lengths[~long]
    if short.size:
        histogram = np.bincount(short, weights=weight[~long], minlength=max_width + 2)
        index = np.arange(len(histogram), dtype=np.float64)
        # Reverse cumulative sums over lengths >= w.
        count_above = np.cumsum(histogram[::-1])[::-1]
        sum_above = np.cumsum((histogram * index)[::-1])[::-1]
        slot = np.arange(max_width + 1)
        out = out + (sum_above[slot] - (width - 1.0) * count_above[slot])
    return np.maximum(out, 0.0)


def intergenic_probability(region_arrays: "RegionArrays", max_width: int) -> np.ndarray:
    """``pi(w)``, ``float64[max_width + 1]``: of the starts a length-``w`` gDNA fragment has over the observable genome
    (`rigel.observable`), the part from which it lies wholly in one intergenic region; 0 where it has none.

    A start counts only where its fragment touches no masked base: the regions are summed over their observable pieces and
    the references over their observable stretches. Every reference counts, RNA-only spike-ins included: the tool does not
    know which references carry genomic DNA, and their contribution is negligible by length.
    """
    types = coarse_type_array(region_arrays.signature)
    piece_region, piece_len = observable_pieces(region_arrays)
    inside = contained_opportunity(
        piece_len[types[piece_region] == RegionType.INTERGENIC], max_width
    )
    total = contained_opportunity(observable_stretches(region_arrays), max_width)
    return np.divide(inside, total, out=np.zeros_like(inside), where=total > 0.0)
