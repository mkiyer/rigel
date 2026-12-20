"""Simulator gDNA capture factors in the same units as the EM's locus lengths.

For each object, divide its expected conserved mass under capture by that from the same
starts at off-target weight. Both sums use the pre-capture width law. An unprobed object
and an object with no possible placement receive 1. The latter are counted separately.
On RNA-only references the question is hypothetical, using the same probes and width law.
No observed counts, fitted capture estimates or realised DNA levels enter the ratio.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from rigel.calibration.effective_length import conserved_cut_shares, observable_contained_eff_length
from rigel.calibration.region_arrays import RegionArrays, boundary_reaches, boundary_region_indices


@dataclass(frozen=True, slots=True)
class GdnaFactors:
    region: np.ndarray
    boundary: np.ndarray
    unsupported_regions: int
    unsupported_boundaries: int


def _support(ra, lengths, pmf):
    """The finite simulator reference stops at both ends, including where there is no mask."""
    lo, hi = boundary_region_indices(ra.ref_id)
    left, right = boundary_reaches(ra, lo)
    cut = ra.end[lo]
    left = np.minimum(left, cut)
    right = np.minimum(right, lengths[ra.ref_id[lo]] - cut)
    a, b = conserved_cut_shares(
        pmf, np.minimum(left, ra.region_size_bp[lo]), np.minimum(right, ra.region_size_bp[hi]), left, right,
    )
    return observable_contained_eff_length(ra, pmf), a + b


def _deposit(cuts, start, width, weight, region, boundary):
    """Split the extra mass of one width's bound starts exactly as the accumulator splits a read.

    Contained starts contribute one unit to their region. For a crossing, each outer piece
    belongs to its one cut. Each inner piece contributes half to each end. Walk only the
    remaining inner pieces, without materialising a matrix of all starts by all cuts.
    """
    end = start + width
    first = np.searchsorted(cuts, start, side="right")
    stop = np.searchsorted(cuts, end, side="left")
    inside = first == stop
    region += np.bincount(first[inside], weights=weight[inside], minlength=region.size)

    crossed = ~inside
    i, last = first[crossed], stop[crossed] - 1
    per_base = weight[crossed] / width
    np.add.at(boundary, i, per_base * (cuts[i] - start[crossed]))
    np.add.at(boundary, last, per_base * (end[crossed] - cuts[last]))
    while (more := i < last).any():
        i, last, per_base = i[more], last[more], per_base[more]
        half = per_base * (cuts[i + 1] - cuts[i]) / 2
        np.add.at(boundary, i, half)
        np.add.at(boundary, i + 1, half)
        i += 1


def _factor(extra, support, scale):
    if np.any((support <= 0) & (extra > 0)):
        raise ValueError("A bound start contributed mass to an object with no support")
    return 1 + scale * np.divide(extra, support, out=np.zeros_like(extra), where=support > 0)


def gdna_capture_factors(sim, ref_name_to_id: dict, ra: RegionArrays) -> GdnaFactors:
    """Integrate the sampler's binding landscape over every gDNA width on the index partition."""
    if not np.isfinite(sim.off) or sim.off <= 0:
        raise ValueError("Paired lengths require a finite, positive off_target_weight")
    if not np.isfinite(sim.bind) or sim.bind < 0:
        raise ValueError("Paired lengths require a finite, nonnegative binding_per_base")
    if sorted(ref_name_to_id.values()) != list(range(ra.n_refs)) or set(sim.ref_lengths) != set(ref_name_to_id):
        raise ValueError("Simulator and index reference axes disagree")
    lengths = np.empty(ra.n_refs, dtype=np.int64)
    pmf = np.bincount(sim.gdna_widths, weights=sim.gdna_pmf)
    if (not np.isfinite(pmf).all() or (pmf < 0).any() or not np.isclose(pmf.sum(), 1)
            or pmf[0] != 0):
        raise ValueError("Invalid pre-capture gDNA width law")
    pmf /= pmf.sum()
    region, boundary = np.zeros(ra.n_regions), np.zeros(ra.n_boundaries)
    edge = 0
    for name, rid in sorted(ref_name_to_id.items(), key=lambda x: x[1]):
        lo, hi = ra.ref_offsets[rid : rid + 2]
        size = sim.ref_lengths[name]
        lengths[rid] = size
        if (lo == hi or ra.start[lo] != 0 or ra.end[hi - 1] != size
                or not np.array_equal(ra.end[lo:hi - 1], ra.start[lo + 1:hi])):
            raise ValueError(f"Regions do not tile reference {name}")
        mask = ra.unobservable[ra.unobservable[:, 0] == rid, 1:]
        if not np.array_equal(sim.sampler.unknown("gdna", name), mask):
            raise ValueError(f"Index and simulator masks disagree for {name}")
        cuts = ra.end[lo:hi - 1]
        objects = boundary[edge:edge + len(cuts)]
        edge += len(cuts)
        if not sim.sampler.enabled or not sim.bind or not sim.sampler.probe_intervals("gdna", name):
            continue
        for w in np.flatnonzero(pmf):
            pos, binding = sim.sampler.binding_landscape("gdna", name, size, int(w))
            if pos.size:
                _deposit(cuts, pos, int(w), pmf[w] * binding, region[lo:hi], objects)
    region_support, boundary_support = _support(ra, lengths, pmf)
    scale = sim.bind / sim.off
    return GdnaFactors(
        _factor(region, region_support, scale),
        _factor(boundary, boundary_support, scale),
        int(np.count_nonzero(region_support <= 0)),
        int(np.count_nonzero(boundary_support <= 0)),
    )
