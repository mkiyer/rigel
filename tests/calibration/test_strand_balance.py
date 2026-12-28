"""The library's strand law: its rate, how far that is known, and how far one place's may lie from it.

The rate is the mean of a posterior over a library that keeps no strand and one that does, so a balanced deep library reads
at one half, a few fragments that agree say little, and no number jumps where one more fragment is read. The pipeline's
unstranded warning is the law's own statement that the strands say nothing, not a second test.
"""

from __future__ import annotations

import logging
from types import SimpleNamespace

import numpy as np
import pytest

from rigel.calibration.calibrate import _policy
from rigel.calibration.strand_balance import StrandBalance, fit_strand_balance
from rigel.config import CalibrationConfig
from rigel.junction_fit import one_rate, strand_rate
from rigel.pipeline import warn_if_calibration_strand_unidentifiable
from rigel.strand_model import StrandModel, StrandModels


def _law(n_same: int, n_opposite: int = 0) -> StrandBalance:
    model = StrandModel(pos_pos=n_same, pos_neg=n_opposite)
    return fit_strand_balance(StrandModels(exonic_spliced=model))


@pytest.mark.parametrize("n", [2, 6, 12, 60])
def test_the_rate_and_its_error_are_those_of_the_libraries_that_look_so(n):
    """400,000 libraries of ``n`` spliced fragments, half of which keep no strand and half a rate of any size. Among those
    that show the same count the true rates have the mean and the standard deviation that the fit states."""
    rng = np.random.default_rng(3)
    true = np.where(rng.random(400_000) < 0.5, 0.5, rng.random(400_000))
    seen = rng.binomial(n, true)
    for k in {0, n // 3, n // 2, n}:
        at = seen == k
        fit = one_rate(float(k), float(n))
        assert fit.kappa == pytest.approx(true[at].mean(), abs=5.0 / np.sqrt(at.sum()))
        assert fit.error == pytest.approx(true[at].std(), rel=0.05)


def test_a_fluctuation_of_a_deep_unstranded_library_is_no_protocol():
    """An unbiased estimate of (κ − ½)² floored at zero would read a balanced library as stranded about a third of the
    time. A deep library one standard error from ½ keeps a rate of ½ to a hundredth of that error, and its strands say
    nothing. The excursion that a fluctuation must clear grows with the sample: four standard errors are a protocol at a
    million fragments and none at a hundred million."""
    n = 3_090_137
    one_off = _law(int(0.5 * n + 0.5 * np.sqrt(n)), n - int(0.5 * n + 0.5 * np.sqrt(n)))
    assert abs(one_off.rna_sense_frac - 0.5) < 0.01 * 0.5 / np.sqrt(n)
    assert one_off.information == 0.0 and one_off.channel_kappa == 0.5
    assert _law(3_060_000, 30_000).information > 0.9

    def off(z: float, n: int) -> StrandBalance:
        k = int(0.5 * n + 0.5 * z * np.sqrt(n))
        return _law(k, n - k)

    assert off(3.0, 100).live and not off(3.0, 1_000_000).live
    assert off(4.0, 1_000_000).live and not off(4.0, 100_000_000).live


def test_without_a_spliced_fragment_the_strands_say_nothing():
    law = _law(0)
    assert law.fallback_used and law.rna_sense_frac == law.channel_kappa == 0.5
    assert law.information == 0.0 and not law.live
    # the two answers are as likely as each other: ½, and a rate of any size
    assert law.rate_error == pytest.approx(np.sqrt(0.5 / 12.0))


def test_the_pipeline_warns_exactly_when_the_strands_say_nothing(caplog):
    """A balanced spliced 2×2 of 100,000 fragments warns, and so does one three standard errors off ½. A sense fraction of
    0.99 or 0.52 does not, and nor does a library without a spliced fragment, which is warned about where it is counted."""

    def warns(n_same, n_opposite):
        models = StrandModels(exonic_spliced=StrandModel(pos_pos=n_same, pos_neg=n_opposite))
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="rigel.pipeline"):
            warn_if_calibration_strand_unidentifiable(models)
        warned = "reads the library as unstranded" in caplog.text
        assert warned == (n_same + n_opposite > 0 and not fit_strand_balance(models).live)
        return warned

    assert warns(50_000, 50_000) and warns(50_474, 49_526)
    assert not warns(99_000, 1_000) and not warns(52_000, 48_000) and not warns(0, 0)


def test_the_rate_is_known_as_well_as_its_fragments_show_it():
    """With 600 fragments the stated error is how far the estimates of 20,000 such libraries lie from the truth."""
    kappa, n = 0.1, 600
    read = [
        strand_rate((k + 1.0) / (n + 2.0), n, np.inf)[0]
        for k in np.random.default_rng(1).binomial(n, kappa, 20_000)
    ]
    assert _law(60, 540).rate_error == pytest.approx(np.std(read), rel=0.05)


@pytest.mark.parametrize("kappa", [0.05, 0.5, 0.9])
def test_a_place_may_lie_as_far_off_as_its_scatter_and_the_rates_error_allow(kappa):
    """The rate of a place is drawn about a rate that is itself drawn about the library's: the spread is the standard
    deviation of what comes out. No share of the mean κ varies by more than √(κ(1 − κ)), and nor does the spread."""
    rng = np.random.default_rng(7)

    def beta(mean, correlation, n):
        size = 1.0 / correlation - 1.0
        return np.clip(rng.beta(mean * size, (1.0 - mean) * size, n), 1e-300, 1.0 - 1e-16)

    widest = np.sqrt(kappa * (1.0 - kappa))
    for known, alike in ((0.01, 0.02), (0.2, 0.5), (0.9, 0.9)):
        law = StrandBalance(kappa, 100, False, widest * np.sqrt(alike), widest * np.sqrt(known))
        place = beta(beta(kappa, known, 2_000_000), alike, 2_000_000)
        assert law.spread == pytest.approx(place.std(), rel=0.05)
        assert law.spread < widest
    assert StrandBalance(kappa, 100, False, rate_error=0.1 * widest).spread == pytest.approx(
        0.1 * widest
    )
    assert StrandBalance(kappa, 100, False, 0.1 * widest).spread == pytest.approx(0.1 * widest)


def test_strands_that_lie_no_further_from_one_half_than_a_place_may_say_nothing():
    """What a fragment's strand keeps of its information is read at a place one spread nearer to ½, either protocol. A
    public fly library keeps 61 % of its strands with a scatter of 0.12, and its strands say nothing. The messages read
    them as the solve does."""
    fly = StrandBalance(0.61, 156_106, False, 0.12, 0.001)
    assert not fly.live and fly.channel_kappa == 0.5
    kept = StrandBalance(0.9, 10**6, False, 0.1)
    assert kept.information == pytest.approx(4.0 * 0.3**2) and kept.channel_kappa == 0.9
    assert StrandBalance(0.1, 10**6, False, 0.1).information == pytest.approx(0.36)
    for law in (fly, kept):
        assert _policy(CalibrationConfig(), law).kappa == law.channel_kappa


def test_no_step_leads_from_a_strandless_library_to_a_stranded_one():
    """What the strands are worth moves by degrees, with the rate and with the fragments that show it."""
    for alike in (0.0, 0.01):
        kept = [
            StrandBalance(r, 10**6, False, np.sqrt(alike * r * (1.0 - r)), 1e-3).information
            for r in np.linspace(0.5, 0.99, 1_001)
        ]
        assert np.diff(kept).min() >= 0.0 and np.diff(kept).max() < 0.005
    agree = [_law(n).information for n in range(0, 1_001)]
    assert np.diff(agree).min() >= 0.0 and np.diff(agree).max() < 0.1
    assert agree[1] == 0.0 and max(agree[:6]) < 0.1 and agree[-1] > 0.95


def test_the_prior_on_the_strand_rate_is_counted_once():
    """Three spliced fragments that agree: the scorer and calibration take one rate, two parts of 4 in 5 and one of ½."""
    models = StrandModels(exonic_spliced=StrandModel(pos_pos=3))
    assert models.p_r1_sense == pytest.approx((2.0 * 4 / 5 + 0.5) / 3.0)
    law = fit_strand_balance(models)
    assert (law.rna_sense_frac, law.rate_error) == (models.p_r1_sense, models.rate_error)
    given = SimpleNamespace(n_observations=9, p_r1_sense=0.7, rate_error=0.1, strand_scatter=0.02)
    law = fit_strand_balance(given)
    assert (law.rna_sense_frac, law.rate_error, law.scatter) == (0.7, 0.1, 0.02)
