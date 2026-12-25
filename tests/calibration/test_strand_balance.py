"""The strand protocol decision: whether calibration reads a library as stranded.

`strand_is_live` decides by the Bayes factor of a free sense fraction κ against κ = ½ on the spliced strand
counts `fit_strand_balance` fits, never by a sampling band, so a balanced deep library reads unstranded and the channel
is dead at κ = ½ exactly. The pipeline's unstranded warning is that same decision, not a second test.
"""

from __future__ import annotations

import logging

import numpy as np
import pytest

from rigel.calibration.strand_balance import StrandBalance, fit_strand_balance, strand_is_live
from rigel.pipeline import warn_if_calibration_strand_unidentifiable
from rigel.strand_model import StrandModel, StrandModels


def test_the_strand_channel_is_a_protocol_decision_not_a_sampling_band():
    """The strand channel is live by the Bayes factor of a free κ against κ = ½ exactly, not by a sampling band: an
    unbiased estimate of (κ−½)² floored at zero would read a balanced unstranded library live about a third of the time.
    A deep unstranded library fitting κ̂ ≈ 1σ from ½ reads dead, the stranded case live by a wide margin, and at κ = ½
    exactly the channel is dead at every N.
    """
    kappa, n = 0.500298, 3_090_137.0
    assert not strand_is_live(kappa, n)
    assert 4.0 * ((kappa - 0.5) ** 2 - 0.25 / n) > 0.0, (
        "the replaced form's verdict on the same fit"
    )
    assert strand_is_live(0.009883, 3_093_241.0)
    for n in (10.0, 1e3, 1e6):
        assert not strand_is_live(0.5, n)


def test_the_occam_penalty_grows_with_the_spliced_sample():
    """ln BF₁₀ ≈ ½·[z² − ln(2N/π)]: the excursion a sampling fluctuation must clear to read as a protocol grows with the
    sample (3σ is live at N = 100 and dead at N = 10⁶, 4σ live at 10⁶ and dead at 10⁸), so no multiple of σ is the
    threshold; the free parameter's Occam penalty is."""

    def at(z, n):
        return strand_is_live(0.5 + z * np.sqrt(0.25 / n), n)

    assert at(3.0, 100.0) and not at(3.0, 1e6)
    assert at(4.0, 1e6) and not at(4.0, 1e8)


def test_no_spliced_observations_is_no_protocol_decision():
    """With no spliced fragment the two hypotheses have equal marginal likelihood, so the channel is dead
    whatever κ a caller claims (`calibrate` raises before this on a real library)."""
    assert not strand_is_live(0.99, 0.0)
    assert not strand_is_live(0.5, 0.0)


def test_the_pipeline_warns_exactly_when_calibration_reads_the_library_unstranded(caplog):
    """The pipeline's warning is calibration's own strand decision (`strand_is_live` on `fit_strand_balance`'s
    fit and its spliced count), not a second test: at N = 10⁵ a balanced spliced 2×2 warns, a sense fraction of 0.99 or
    0.52 is silent, and a 3σ excursion, which a 99 % normal-approximation band would read as stranded, warns because the
    Bayes factor reads it unstranded. No spliced observation is silent (`calibrate` raises there)."""

    def warns(n_same, n_opp):
        models = StrandModels(exonic_spliced=StrandModel(pos_pos=n_same, pos_neg=n_opp))
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="rigel.pipeline"):
            warn_if_calibration_strand_unidentifiable(models)
        return "reads the library as unstranded" in caplog.text

    n = 100_000
    assert warns(n // 2, n // 2)
    assert not warns(99_000, 1_000)
    assert not warns(52_000, 48_000)
    n_same = 50_474  # posterior-mean sense fraction 0.504740, 3.0σ above ½
    band = fit_strand_balance(
        StrandModels(exonic_spliced=StrandModel(pos_pos=n_same, pos_neg=n - n_same))
    )
    assert 2.9 < (band.rna_sense_frac - 0.5) / np.sqrt(0.25 / n) < 3.1
    assert not strand_is_live(band.rna_sense_frac, band.n_observations)
    assert warns(n_same, n - n_same)
    assert not warns(0, 0)


@pytest.mark.parametrize("kappa", [0.002, 0.95])
def test_the_scatter_widens_an_error_by_what_the_strands_then_misread(kappa):
    """Objects of 100 gDNA and 10,000 RNA fragments, each RNA with a strand rate of its own. The gDNA their strands show
    at the library's rate scatters by counting and by those rates, and the error with the scatter in it covers both. An
    object that may hold no RNA, a dead channel and a library without scatter keep the solve's error."""
    rng = np.random.default_rng(1)
    gdna, rna, size = 100, 10_000, 400.0
    own = rng.beta(kappa * size, (1.0 - kappa) * size, 40_000)
    sense = rng.binomial(gdna, 0.5, own.size) + rng.binomial(rna, own)
    n = gdna + rna
    read = (sense / n - kappa) / (0.5 - kappa) * n
    counted = (rng.binomial(gdna, 0.5, own.size) + rng.binomial(rna, kappa, own.size)) / n
    chance = np.std((counted - kappa) / (0.5 - kappa) * n) / gdna
    scatter = float(np.sqrt(kappa * (1.0 - kappa) / (size + 1.0)))
    strand = StrandBalance(kappa, 10_000, False, scatter)
    share, admits = np.array([gdna / n, 1.0, 0.0]), np.array([True, False, True])
    error = np.array([chance, 0.3, 0.3])
    wide = strand.with_scatter(error, share, admits)
    assert wide[0] == pytest.approx(np.std(read) / gdna, rel=0.03)
    assert wide[0] > 1.5 * chance
    np.testing.assert_array_equal(wide[1:], error[1:])
    for other in (StrandBalance(kappa, 10_000, False), StrandBalance(0.5, 10_000, False, scatter)):
        np.testing.assert_array_equal(other.with_scatter(error, share, admits), error)


@pytest.mark.parametrize("rna", [1.0, 0.99, 0.5])
@pytest.mark.parametrize("kappa, scatter", [(0.002, 0.003), (0.2, 0.08), (0.374, 0.107)])
def test_rna_that_is_booked_as_gdna_does_not_pass_for_known(kappa, scatter, rna):
    """Objects of one share of RNA, each with a strand rate of its own, are booked at the library's. In a weakly stranded
    library many rates lie near ½ or past it, and such an object is booked as gDNA alone. The error is that of the RNA
    it may hold, not of the RNA it is booked with: no booked count lies further from the truth, in stated errors, than
    the object's rate lies from the library's, in standard deviations."""
    size = kappa * (1.0 - kappa) / scatter**2 - 1.0
    own = np.random.default_rng(1).beta(kappa * size, (1.0 - kappa) * size, 40_000)
    wrong = 0.5 * (1.0 - rna) + rna * own
    booked = np.clip((wrong - kappa) / (0.5 - kappa), 1e-9, 1.0)
    error = StrandBalance(kappa, 10_000, False, scatter).with_scatter(
        np.zeros(own.size), booked, np.ones(own.size, dtype=bool)
    )
    off = np.abs(booked - (1.0 - rna))
    far = np.abs(own - kappa) / scatter
    assert np.all(off <= far * booked * error * (1.0 + 1e-9))
    assert (booked == 1.0).any() == (kappa > 0.1)
