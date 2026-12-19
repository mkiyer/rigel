"""Origin-specific fragment mass and the incidence-based calibration score use distinct units."""

from dataclasses import replace

import calibration_vs_oracle as cvo
import numpy as np
import pytest


def _arm(gdna):
    # One DNA fragment crosses both boundaries and one RNA fragment crosses only the first.
    # The third boundary has only certified spliced RNA. None of the spliced crossings
    # participate in the unspliced count or use its pooled mass per crossing.
    spliced = np.array([17, 0, 3])
    return replace(
        cvo._toy_calibration(n_boundaries=3),
        boundary_mass_per_crossing=np.array([0.75, 0.5, 1.0]),
        count_gdna_boundary=np.array(gdna, float),
        count_rna_spliced_boundary=spliced,
        count_rna_boundary=np.array([2, 1, 0]) - gdna + spliced,
    )


def test_correct_crossing_counts_can_still_misstate_conserved_mass(capsys):
    p = _arm([0.5, 1, 0])
    o = _arm([1, 1, 0])
    b = cvo.boundary_fragment_scores(p, o, [1.5, 0.5, 0], [0.5, 0.5, 0])
    assert b["true_gdna"] == 1
    assert b["estimate"]["n_scored"] == 2
    assert b["estimate"]["mass"] == 2
    assert b["estimate"]["under_call"] == b["estimate"]["abs_err"] == 0.125
    assert b["pooled_oracle"]["over_call"] == b["pooled_oracle"]["abs_err"] == 0.25
    assert "chance_floor" not in b["estimate"]
    cvo._print_boundary_fragments([{"condition": "old"}])
    assert not capsys.readouterr().out
    cvo._print_boundary_fragments([{"condition": "paired", "boundary_fragments": b}])
    assert "paired" in capsys.readouterr().out


@pytest.mark.parametrize(
    "total,actual",
    [
        ([1.5, 0.5], [0.5, 0.5]),
        ([1.5, 0.5, 0], [0.5, np.nan, 0]),
        ([1.5, 0.5, 0], [0.5, 1, 0]),
        ([1.5, 0.5, 0], [0.5, -0.1, 0]),
        ([2, 0.5, 0], [0.5, 0.5, 0]),
    ],
)
def test_invalid_boundary_fragment_truth_is_refused(total, actual):
    o = _arm([1, 1, 0])
    with pytest.raises(ValueError):
        cvo.boundary_fragment_scores(o, o, total, actual)


def test_separate_dna_accumulation_can_exceed_total_by_an_ulp(monkeypatch):
    observed = []
    real = cvo.OA.score_axis

    def checked(g, r, dna, rna):
        observed.append(rna.copy())
        return real(g, r, dna, rna)

    monkeypatch.setattr(cvo.OA, "score_axis", checked)
    arm = _arm([1, 1, 0])
    cvo.boundary_fragment_scores(arm, arm, [1.5, 0.5, 0], [0.5, np.nextafter(0.5, 1.0), 0])
    assert len(observed) == 2
    for rna in observed:
        np.testing.assert_array_equal(rna, [1, 0, 0])
