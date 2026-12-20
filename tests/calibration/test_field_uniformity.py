"""The gDNA oracle counts one crossing per boundary and checks each run once."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

import calibration_oracle as co


def layout(cuts, masks=()):
    """Only the contiguous region ends and mask are needed to price joint starts."""
    ends = [(*row, 10000) for row in cuts]
    offsets = np.cumsum([0, *map(len, ends)])
    chain = co.build_region_chain(offsets, offsets - np.arange(len(offsets)))
    ra = SimpleNamespace(
        end=np.concatenate(ends),
        ref_id=np.repeat(np.arange(len(cuts)), np.diff(offsets)),
        unobservable=np.array(masks, dtype=np.int64).reshape(-1, 3),
    )
    return chain, ra


@pytest.mark.parametrize("masks", [(), ((0, 6, 7), (0, 14, 18), (1, 3, 4), (1, 9, 10))])
def test_run_and_class_variances_against_all_starts(masks):
    cuts = [(1, 2, 4, 5, 8, 11, 12, 14, 17, 18, 20), (1, 4, 5, 6, 7, 8, 9), ()]
    chain, ra = layout(cuts, masks)
    pmf = np.array([0, 0, 2, 0, 1, 0, 0, 5], dtype=float)
    at = np.flatnonzero(chain.kind == co.BOUNDARY)
    classes = np.full(chain.n_slots, "region", dtype=object)
    classes[at] = np.where(np.arange(len(at)) % 2, "odd", "even")
    runs = co.crossing_runs(chain, ra, pmf, classes)
    # As in the density model, starts can extend beyond the annotated
    # partition. The nearest masked base alone restricts a flank.
    joint = np.zeros((chain.n_slots, chain.n_slots))
    start = 0
    for ref, points in enumerate(cuts):
        for width in np.flatnonzero(pmf):
            for x in range(-width, max(points, default=0)):
                if any(r == ref and x < high and x + width > low for r, low, high in masks):
                    continue
                seen = [at[start + j] for j, p in enumerate(points) if x < p < x + width]
                joint[np.ix_(seen, seen)] += pmf[width] / pmf.sum()
        start += len(points)
    upper = 2 * np.triu(joint, 1)
    np.testing.assert_allclose(runs.extra, upper.sum(axis=1), atol=1e-13)
    same = classes[:, None] == classes[None, :]
    np.testing.assert_allclose(runs.same_class, (upper * same).sum(axis=1), atol=1e-13)
    # Connected components from the exhaustive joint table.
    neighbors = (joint > 0) | np.eye(len(joint), dtype=bool)
    for k in range(len(joint)):
        neighbors |= neighbors[:, k, None] & neighbors[None, k, :]
    np.testing.assert_array_equal(runs.group[:, None] == runs.group[None, :], neighbors)


def test_exact_limit_and_transitive_overlap_do_not_cross_references():
    chain, ra = layout([(10, 13, 16, 20), (21,), ()])
    runs = co.crossing_runs(chain, ra, [0] * 5 + [1], np.zeros(chain.n_slots))
    at = chain.kind == co.BOUNDARY
    a, b, c, d, e = runs.group[at]
    assert a == b == c and len({a, d, e}) == 3
    np.testing.assert_array_equal(runs.extra[at], [2, 2, 0, 0, 0])
    # A single region has no adjacent cuts.
    chain, ra = layout([()])
    runs = co.crossing_runs(chain, ra, [0, 1], np.zeros(1))
    assert runs.extra.tolist() == [0]


def test_one_high_draw_fires_once_and_class_bias_still_fails():
    chain, ra = layout([range(1, 11), *([()] * 2490)])
    at = chain.kind == co.BOUNDARY
    labels = np.where(at, "cut", "contained")
    runs = co.crossing_runs(chain, ra, [0] * 101 + [1], labels)
    all_slots = np.ones(chain.n_slots, bool)
    exposure = np.full(chain.n_slots, 100.0)
    n = np.where(at, 150.0, 100.0)
    assert not co.gate_uniformity(n, exposure, labels, all_slots)["ok"]
    result = co.gate_uniformity(n, exposure, labels, all_slots, runs=runs)
    assert result["ok"]
    assert result["n_flagged"] == 1
    assert result["n_z_scored"] == np.sum(~at) + 1
    assert result["slot_flag_rate"] == pytest.approx(10 / len(labels))
    cut = next(c for c in result["classes"] if c["class"] == "cut")
    rho = n.sum() / exposure.sum()
    second = 1000 + 2 * sum((10 - d) * (100 - d) for d in range(1, 10))
    assert cut["z"] == pytest.approx((1500 - rho * 1000) / np.sqrt(rho * second))
    n[at] = 0
    assert not co.gate_uniformity(n, exposure, labels, all_slots, runs=runs)["ok"]


def test_repeating_a_sparse_draw_does_not_make_it_deep():
    chain, ra = layout([range(1, 11)])
    at = chain.kind == co.BOUNDARY
    labels = np.where(at, "cut", "contained")
    runs = co.crossing_runs(chain, ra, [0] * 101 + [1], labels)
    exposure = np.where(at, 100.0, 1000.0)
    n = 0.01 * exposure
    gate = co.gate_uniformity(n, exposure, labels, np.ones_like(at), runs=runs)
    assert gate["n_z_scored"] == np.sum(~at)


def test_positive_count_at_zero_opportunity_fails_the_density_check():
    gate = co.gate_uniformity(
        np.array([10.0, 1.0]), np.array([10.0, 0.0]), np.array(["a", "b"]), np.ones(2, bool)
    )
    assert not gate["ok"] and gate["unsupported"] == 1
