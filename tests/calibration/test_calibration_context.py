"""Audit the chance integration independently and close the incidence ledger by annotation type."""

from dataclasses import replace
from itertools import product
from math import comb
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.stats import binom

import calibration_vs_oracle as cvo
from _calibration_context import contexts, strand_chance_errors
from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_NEG, BIT_EXON_NEG


def _distribution(dna, total):
    """Full mass function for a small independent reference calculation."""
    p = dna / total if total else 0.0
    return [comb(total, i) * p**i * (1 - p) ** (total - i) for i in range(total + 1)]


def test_both_strands_against_full_convolution():
    cells = [(dna, n) for n in range(11) for dna in range(n + 1)]
    cases = list(product(cells, repeat=2))
    g, n = np.array(cases).transpose(2, 0, 1)
    expected = []
    for (a, b), (c, d) in cases:
        mass = np.convolve(_distribution(a, b), _distribution(c, d))
        expected.append(mass @ np.abs(np.arange(b + d + 1) - a - c))
    np.testing.assert_allclose(strand_chance_errors(g, n), expected, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(
        strand_chance_errors(g[:, ::-1], n[:, ::-1]), expected, rtol=1e-12, atol=1e-12
    )


def test_deep_symmetric_cell_crosses_a_work_block():
    # Equal success probabilities allow pooling into one Binomial(2n, 1/2).
    n = 150000
    g = np.array([[0, 0], [1, 0], [n // 2, n // 2], [1, 0], [0, 0]])
    total = np.array([[0, 0], [2, 0], [n, n], [1, 1], [2, 0]])
    expected = [0, 0.5, n * binom.pmf(n, 2 * n, 0.5), 0, 0]
    np.testing.assert_allclose(strand_chance_errors(g, total), expected, rtol=1e-10)
    assert strand_chance_errors(g[:0], total[:0]).size == 0


@pytest.mark.parametrize("bad", [-1, 3, 1.5, np.inf, np.nan, "x"])
def test_impossible_counts(bad):
    with pytest.raises(ValueError):
        strand_chance_errors(np.array([[0, bad]]), np.array([[2, 2]]))


def test_shape_checks():
    with pytest.raises(ValueError):
        strand_chance_errors(np.zeros((1, 2)), np.zeros((2, 2)))
    with pytest.raises(ValueError):
        strand_chance_errors(np.zeros(3), np.zeros(3))


def _regions():
    # Host with a terminal exon and an overlapping exon/intron, then another reference.
    return SimpleNamespace(
        signature=np.array(
            [
                0,
                BIT_EXON_POS,
                BIT_INTRON_NEG,
                BIT_EXON_POS | BIT_INTRON_NEG,
                BIT_EXON_NEG,
                BIT_EXON_POS,
            ],
            np.uint8,
        ),
        ref_id=np.array([0, 0, 0, 0, 1, 1], np.int32),
    )


def test_boundary_context_ignores_orientation_and_stops_at_reference_ends():
    masks = dict(contexts(_regions(), "boundary"))
    assert set(masks) == {"intergenic-exon", "intron-exon", "exon-exon"}
    np.testing.assert_array_equal(masks["intron-exon"], [False, True, True, False])
    np.testing.assert_array_equal(masks["exon-exon"], [False, False, False, True])
    with pytest.raises(ValueError):
        list(contexts(_regions(), "junction"))


@pytest.mark.parametrize("axis,size", [("boundary", 4), ("region", 6)])
def test_each_context_is_additive_without_changing_the_release_score(axis, size, capsys):
    g = np.tile([1, 0], (size, 1))
    n = np.tile([2, 2], (size, 1))
    base = cvo._toy_calibration(n_regions=6, n_boundaries=4)

    def make(dna):
        return replace(base, **{f"count_gdna_{axis}": dna, f"count_rna_{axis}": 4.0 - dna})

    p, o = make(np.arange(size) % 3), make(np.ones(size))
    default = cvo.score_axis_row(p, o, axis, (g, n))
    audit = cvo.score_axis_row(p, o, axis, (g, n), regions=_regions())
    groups = audit.pop("by_context")
    sources = audit.pop("by_origin")
    assert sources["mixed"]["n_scored"] == size
    for name in ("gDNA only", "RNA only"):
        assert sources[name]["n_scored"] == 0
        assert (
            sources[name]["mass"] == sources[name]["abs_err"] == sources[name]["chance_exact"] == 0
        )
    assert audit == default
    for key in ("abs_err", "over_call", "under_call", "net_err", "mass", "n_scored"):
        assert sum(part[key] for part in groups.values()) == pytest.approx(default[key])
    assert sum(part["chance_exact"] for part in groups.values()) == pytest.approx(size * 0.5)
    assert sum(part["true_gdna"] for part in groups.values()) == size
    item = {"condition": "toy", "axes": {"region": default, "boundary": default}}
    cvo._print_contexts([item])
    assert not capsys.readouterr().out
    item["axes"]["region"] = {**default, "by_context": groups}
    cvo._print_contexts([item])
    assert "toy" in capsys.readouterr().out


def test_oracle_composition_uses_true_counts_and_includes_spliced_rna(capsys):
    # The third object has DNA alone among unspliced hits and one spliced
    # RNA crossing. The empty object must contribute to no group.
    gdna = np.array([[2, 1], [0, 0], [2, 0], [0, 0]])
    total = np.array([[2, 1], [0, 4], [2, 0], [0, 0]])
    spliced = np.array([0.0, 0, 1, 0])
    base = cvo._toy_calibration(n_regions=6, n_boundaries=4)

    def arm(dna):
        return replace(
            base,
            count_gdna_boundary=dna,
            count_rna_boundary=total.sum(axis=1) + spliced - dna,
            count_rna_spliced_boundary=spliced,
        )

    shipped = arm(np.array([2.0, 3.0, 1.5, 0]))
    oracle = arm(gdna.sum(axis=1))
    row = cvo.score_axis_row(shipped, oracle, "boundary", (gdna, total), regions=_regions())
    groups = row["by_origin"]
    assert set(groups) == {"gDNA only", "RNA only", "mixed"}
    assert groups["gDNA only"]["under_call"] == 1
    assert groups["RNA only"]["over_call"] == 3
    assert groups["mixed"]["true_gdna"] == 2
    assert groups["mixed"]["mass"] == 3
    assert groups["mixed"]["under_call"] == 0.5
    assert groups["mixed"]["by_context"]["intron-exon"]["under_call"] == 0.5
    assert groups["gDNA only"]["by_context"]["intergenic-exon"]["under_call"] == 1
    for name, marginal in row["by_context"].items():
        for key in ("mass", "abs_err", "n_scored", "chance_exact"):
            assert sum(
                group["by_context"][name][key] for group in groups.values()
            ) == pytest.approx(marginal[key])
    for group in groups.values():
        assert group["n_scored"] == 1 and group["chance_exact"] == 0
    for key in ("abs_err", "over_call", "under_call", "net_err", "mass", "n_scored"):
        assert sum(part[key] for part in groups.values()) == pytest.approx(row[key])
    item = {"condition": "toy", "axes": {"region": {}, "boundary": row}}
    cvo._print_contexts([item])
    text = capsys.readouterr().out
    assert "gDNA only" in text and "boundary" in text and "RNA only" in text
