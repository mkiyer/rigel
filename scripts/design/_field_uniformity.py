"""Variance of gDNA incidence totals when a placement crosses several boundaries.

For uniform Poisson starts at rate rho and a length PMF, a slot count Y_i
has mean and variance rho E_i. The covariance of Y_i and Y_j is rho times
the opportunity for a *single* placement to hit both. Contained fragments
never share a placement with any other slot. Unspliced boundary crossings
do. Every intervening cut then shares the same placement.

Use connected runs of such cuts as the local checks. For either a run or
an annotation class, sum the individual opportunities plus twice each
within-set joint opportunity to obtain Var(sum Y) / rho. Keep only these
sums and the run labels. There is no square matrix of boundaries.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from rigel.calibration.region_arrays import boundary_reaches, boundary_region_indices
from rigel.calibration.region_chain import BOUNDARY


@dataclass(frozen=True)
class CrossingRuns:
    """Per slot, the first slot in its run and the two off-diagonal variance terms.

    Each pair's contribution is stored at the earlier cut. Sum over whole
    runs for ``extra`` or whole classes on a reference for ``same_class``.
    """

    group: np.ndarray
    extra: np.ndarray
    same_class: np.ndarray


def crossing_runs(chain, regions, fl_pmf, classes: np.ndarray) -> CrossingRuns:
    """Find overlapping starts under the same mask and reach convention as the field."""
    p = np.asarray(fl_pmf, dtype=np.float64)
    if p.ndim != 1 or not p.size or not np.all(np.isfinite(p) & (p >= 0)):
        raise ValueError("invalid gDNA fragment-length PMF")
    group = np.arange(chain.n_slots)
    extra = np.zeros(chain.n_slots)
    same_class = np.zeros(chain.n_slots)
    runs = CrossingRuns(group, extra, same_class)

    cuts = np.flatnonzero(chain.kind == BOUNDARY)
    widths = np.flatnonzero(p > 0)
    if len(cuts) < 2 or not len(widths) or widths[-1] < 3:
        return runs

    lo, _ = boundary_region_indices(regions.ref_id)
    lo = lo[chain.obj_idx[cuts]]
    pos = regions.end[lo]
    ref = regions.ref_id[lo]
    left, right = boundary_reaches(regions, lo)
    # A reach at least the longest fragment cannot bind.
    left = np.minimum(left, widths[-1]).astype(np.int64)
    right = np.minimum(right, widths[-1]).astype(np.int64)

    # Crossing two cuts d bases apart takes w >= d+2. Without any mask
    # the number of starts is (w-1-d)+. Two reverse prefix sums give
    # its expectation at all separations in one pass.
    tail = np.cumsum(p[::-1] / p.sum())
    ramp = np.r_[np.cumsum(tail)[::-1][2:], 0., 0.]

    def starts(distance):
        return ramp[np.minimum(distance, len(p) - 1)]

    # Extend only pairs that admitted a shared start at the last cut.
    # A placement crossing the new cut must have crossed its predecessor.
    i = np.arange(len(cuts) - 1)
    linked = np.zeros(len(cuts), dtype=bool)
    for step in range(1, len(cuts)):
        j = i + step
        d = pos[j] - pos[i]
        usable = (ref[i] == ref[j]) & (d < widths[-1] - 1) & (right[i] > d) & (left[j] > d)
        i, j, d = i[usable], j[usable], d[usable]

        # A short observable stretch between two masks may admit none
        # of the lengths in the PMF, even with room on both sides.
        a, b = left[i], right[j]
        shortest = widths[np.searchsorted(widths, d + 2)]
        fits = (a > 0) & (b > 0) & (shortest <= d + a + b)
        i, j, d, a, b = i[fits], j[fits], d[fits], a[fits], b[fits]
        if not i.size:
            break
        if step == 1:
            linked[j] = True

        # Subtract starts that extend past either reach and restore
        # the intersection. Clamp cancellation at zero.
        common = starts(d) - starts(d + a) - starts(d + b) + starts(d + a + b)
        twice = 2 * np.maximum(common, 0.)
        slots = cuts[i]
        extra[slots] += twice
        same_class[slots] += twice * (classes[slots] == classes[cuts[j]])
        i = i[j + 1 < len(cuts)]

    group[cuts] = np.maximum.accumulate(np.where(linked, 0, cuts))
    return runs
