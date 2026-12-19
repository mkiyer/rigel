"""Decompose the calibration oracle score by annotation context.

The analytic floor uses the same realized per-strand DNA shares as the release
instrument. It integrates out the draws. It cannot correct the use of estimated
shares or dependence between crossings of the same fragment.
"""
from __future__ import annotations

import numpy as np
from rigel.calibration.region_arrays import RegionArrays, boundary_region_indices
from rigel.calibration.signature import RegionType, coarse_type_array


def contexts(regions: RegionArrays, axis: str):
    """Disjoint masks for the region types or unordered contiguous boundary types present."""
    types = coarse_type_array(regions.signature)
    if axis == "region":
        for code in np.unique(types):
            yield RegionType(code).name.lower(), types == code
    elif axis == "boundary":
        left, right = boundary_region_indices(regions.ref_id)
        a, b = types[left], types[right]
        lo, hi = np.minimum(a, b), np.maximum(a, b)
        for first in RegionType:
            for second in RegionType:
                if first <= second:
                    mask = (lo == first) & (hi == second)
                    if mask.any():
                        yield f"{first.name}-{second.name}".lower(), mask
    else:
        raise ValueError(f"Unknown calibration axis {axis!r}.")



def strand_chance_errors(true_gdna: np.ndarray, total: np.ndarray) -> np.ndarray:
    """Return E|X+Y−k| by object for independent strands with fitted means summing to k.

    Let S = X+Y and B_j be one Bernoulli trial with probability p_j.
    E[(B_j−p_j) 1(S>k)] = p_j(1−p_j) P(S−B_j=k)
                          = p_j P(S=k, B_j=0).
    Sum over trials and double the positive deviation. Only the slice S=k
    of the joint distribution is needed, weighted by the remaining failures
    on each strand. Process it in bounded batches even for a single deep object.
    """
    from scipy.stats import binom

    g = np.asarray(true_gdna)
    n = np.asarray(total)
    if n.shape != g.shape or n.ndim != 2 or n.shape[1] != 2:
        raise ValueError("Expected matching (objects, 2) arrays.")
    if not (
        g.dtype.kind in "iuf" and n.dtype.kind in "iuf"
        and np.all((0 <= g) & (g <= n)) and np.all(n < 2**53)
        and np.array_equal(g, np.floor(g)) and np.array_equal(n, np.floor(n))
    ):
        raise ValueError("Expected integer counts 0 <= gDNA <= total < 2**53.")
    g = g.astype(np.int64, copy=False)
    n = n.astype(np.int64, copy=False)
    p = np.divide(g, n, out=np.zeros_like(n, dtype=float), where=n > 0)
    a, b = n.T
    u, v = p.T
    k = g.sum(axis=1)
    lo = np.maximum(0, k - b)
    hi = np.minimum(a, k)
    # A deterministic strand fixes both counts on the slice.
    fixed = np.any((g == 0) | (g == n), axis=1)
    lo[fixed] = hi[fixed] = g[fixed, 0]
    mixed = np.any((g > 0) & (g < n), axis=1)
    offsets = np.empty(len(k) + 1, dtype=np.int64)
    offsets[0] = 0
    np.cumsum((hi - lo + 1) * mixed, out=offsets[1:])
    if np.any(offsets[1:] < offsets[:-1]):
        raise OverflowError("The chance floor support exceeds the int64 range.")
    error = np.zeros(len(k))
    # At most a few MiB of terms per temporary array.
    block = 1 << 17
    for start in range(0, int(offsets[-1]), block):
        pos = np.arange(start, min(start + block, offsets[-1]))
        i = np.searchsorted(offsets[1:], pos, side="right")
        x = lo[i] + pos - offsets[i]
        y = k[i] - x
        pmf = binom.pmf(x, a[i], u[i]) * binom.pmf(y, b[i], v[i])
        weight = u[i] * (a[i] - x) + v[i] * (b[i] - y)
        first = np.r_[0, np.flatnonzero(i[1:] != i[:-1]) + 1]
        error[i[first]] += np.add.reduceat(2 * pmf * weight, first)
    return error
