"""``capture_efficiency``: the capture reader's contract, one property per test.

The reader fits two regimes to a library's genic objects (an uncaptured background and the captured levels above it),
tests them against one freely dispersed background, reads each object against the law from its own count alone, and
tempers every departure by two library weights. Each test builds a small library of genes with numpy, states one
statement of that contract, and was checked to fail with the code it guards broken.

``calibrate``'s wiring of the reader closes the module.
"""

from __future__ import annotations

import dataclasses
import logging
import math
import warnings

import numpy as np
import pytest
from _constants import replaced
from _synthetic import spike_pmf

import rigel.calibration.capture_efficiency as CE
from rigel.calibration.capture_efficiency import (
    CaptureReading,
    effective_counts,
    fit_capture_reading,
)
from rigel.calibration.effective_length import UNBOUNDED_REACH
from rigel.calibration.region_arrays import boundary_region_indices
from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_POS
from rigel.config import CONSTANTS

#: One gene, alone on its reference: intron, exon, intron, exon, intron, and a boundary between each two.
_GENE = np.array(
    [BIT_INTRON_POS, BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS, BIT_INTRON_POS], dtype=np.uint8
)
#: The reasons a flat reading gives.
_ONE_BACKGROUND = "one dispersed background explains the gDNA"
_NOT_MEASURABLE = "the gDNA is not measurable where the reads are"
_TOO_LITTLE = "too little genic gDNA to read"


def _scalars(reading: CaptureReading) -> dict:
    """Every scalar a reading publishes."""
    values = {f.name: getattr(reading, f.name) for f in dataclasses.fields(reading)}
    return {name: value for name, value in values.items() if not isinstance(value, np.ndarray)}


@dataclasses.dataclass(frozen=True)
class _Library:
    """One library on the reader's own axes, and which of its objects the capture was drawn on."""

    signature: np.ndarray
    ref_id: np.ndarray
    count_region: np.ndarray
    opp_region: np.ndarray
    obs_region: np.ndarray
    var_region: np.ndarray
    count_boundary: np.ndarray
    opp_boundary: np.ndarray
    obs_boundary: np.ndarray
    var_boundary: np.ndarray
    conserved_share: np.ndarray
    captured_region: np.ndarray
    captured_boundary: np.ndarray

    @property
    def exon(self) -> np.ndarray:
        return self.signature == BIT_EXON_POS

    @property
    def intron(self) -> np.ndarray:
        return self.signature == BIT_INTRON_POS

    def boundaries(self) -> tuple[np.ndarray, np.ndarray]:
        return boundary_region_indices(self.ref_id)

    def replace(self, **changes) -> "_Library":
        return dataclasses.replace(self, **changes)

    def with_rna(self, rna: np.ndarray) -> "_Library":
        """The same gDNA under another RNA: the unspliced fragments are the gDNA count plus ``rna``."""
        return self.replace(obs_region=self.count_region + rna)

    def read(self) -> CaptureReading:
        return fit_capture_reading(
            self.signature,
            self.count_region,
            self.opp_region,
            self.obs_region,
            self.var_region,
            self.count_boundary,
            self.opp_boundary,
            self.obs_boundary,
            self.var_boundary,
            ref_id=self.ref_id,
            boundary_conserved_share=self.conserved_share,
        )


def _library(
    seed: int,
    *,
    n_genes: int = 200,
    rate: float = 0.01,
    fold: float = 1.0,
    captured: float = 0.0,
    size: float = math.inf,
    exon_opp: float = 300.0,
    intron_opp: float = 2000.0,
    boundary_opp: float = 200.0,
    rna: float = 5000.0,
) -> _Library:
    """``n_genes`` genes whose gDNA is a background of ``rate`` fragments per unit opportunity, scattered as a
    negative binomial of ``size`` (``inf``: Poisson), with the exons of a ``captured`` share of the genes, and the
    boundaries beside them, at ``fold`` times the background and no scatter beyond the Poisson. The RNA, ``rna``
    fragments an exon, sits on the captured exons (on every exon when none is captured). A boundary conserves all of
    its crossing opportunity, and calibration identified every gDNA count exactly (variance 0)."""
    rng = np.random.default_rng(seed)
    signature = np.tile(_GENE, n_genes)
    gene = np.repeat(np.arange(n_genes, dtype=np.int32), _GENE.size)
    lo, hi = boundary_region_indices(gene)
    exon = signature == BIT_EXON_POS
    opp_region = np.where(exon, exon_opp, intron_opp)
    opp_boundary = np.full(lo.size, boundary_opp)
    captured_region = exon & (rng.random(n_genes) < captured)[gene]
    captured_boundary = captured_region[lo] | captured_region[hi]

    def draw(opp: np.ndarray, is_captured: np.ndarray) -> np.ndarray:
        scatter = rng.gamma(size, 1.0 / size, opp.size) if math.isfinite(size) else 1.0
        return rng.poisson(rate * opp * np.where(is_captured, fold, scatter)).astype(np.float64)

    count_region = draw(opp_region, captured_region)
    count_boundary = draw(opp_boundary, captured_boundary)
    rna_region = np.where(captured_region if captured_region.any() else exon, rna, 0.0)
    return _Library(
        signature=signature,
        ref_id=gene,
        count_region=count_region,
        opp_region=opp_region,
        obs_region=count_region + rna_region,
        var_region=np.zeros_like(count_region),
        count_boundary=count_boundary,
        opp_boundary=opp_boundary,
        obs_boundary=count_boundary.copy(),
        var_boundary=np.zeros_like(count_boundary),
        conserved_share=opp_boundary.copy(),
        captured_region=captured_region,
        captured_boundary=captured_boundary,
    )


def _capture_library(seed: int = 3, **kw) -> _Library:
    """A captured library: the exons of three genes in ten at 30 times a Poisson background, the RNA on them."""
    return _library(seed, **{"fold": 30.0, "captured": 0.3, **kw})


def _assert_flat(reading: CaptureReading) -> None:
    np.testing.assert_array_equal(reading.efficiency_region, 1.0)
    np.testing.assert_array_equal(reading.efficiency_boundary, 1.0)
    assert reading.weight == 0.0 and reading.saturation == 1.0 and reading.captured_share == 0.0
    assert reading.reason


# --- effective_counts: the supported (count, opportunity) pairs ---------------------------------------------


def test_effective_counts_training_and_readout():
    """Training mode (``attenuate=True``) applies exact Fisher scaling while preserving ``k/S`` and keeping zero-count
    anchors untouched; readout mode (``attenuate=False``) keeps raw counts for all finite ``var_g`` (including high
    unstranded exon variance) and zeros only non-finite ``var_g`` without warnings."""
    k = np.array([0.0, 10.0, 500.0, 20.0, np.nan, -3.0])
    S = np.array([1000.0, 1000.0, 1000.0, 1000.0, 1000.0, 1000.0])
    obs = np.array([0.0, 100.0, 1000.0, 50.0, 10.0, 10.0])
    vg = np.array([np.inf, 2.0, 55.0, np.inf, 0.0, 0.0])

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        kt, St = effective_counts(k, S, obs, vg, attenuate=True)
        kr, Sr = effective_counts(k, S, obs, vg, attenuate=False)

    # Training mode: exact Fisher scaling
    assert kt[0] == 0.0 and St[0] == 1000.0  # obs==0 anchor keeps full exposure even with var_g=inf
    assert kt[1] == pytest.approx(10.0 / (1.0 + 10.0 * 2.0))
    assert kt[1] / St[1] == pytest.approx(10.0 / 1000.0)
    assert kt[2] == pytest.approx(500.0 / (1.0 + 500.0 * 55.0))
    assert kt[3] == 0.0 and St[3] == 0.0  # obs>0 & var_g=inf -> zeroed
    assert kt[4] == 0.0 and St[4] == 0.0 and kt[5] == 0.0 and St[5] == 0.0

    # Readout mode: raw counts preserved for all finite var_g (even var_g=55); only non-finite var_g zeroed
    assert kr[0] == 0.0 and Sr[0] == 1000.0
    assert kr[1] == 10.0 and Sr[1] == 1000.0
    assert kr[2] == 500.0 and Sr[2] == 1000.0
    assert kr[3] == 0.0 and Sr[3] == 0.0
    assert kr[4] == 0.0 and Sr[4] == 0.0 and kr[5] == 0.0 and Sr[5] == 0.0


def test_invalid_sources_and_vanishing_exposures_are_unresolved():
    """Invalid variance, invalid/inconsistent obs, and sub-floor exposures (before or after attenuation)
    map cleanly to ``(0, 0)`` under ``np.errstate(all='raise')``."""
    opp = CONSTANTS.calibration.opportunity_floor
    k = np.ones(10)
    S = np.full_like(k, 1000.0)
    S[-2] = 0.5 * opp  # sub-floor on input (cleared in both training and readout)
    S[-1] = 2.0 * opp  # vanishes below floor after Fisher attenuation (v=100)
    obs = np.array([1, 1, 1, 1, np.nan, np.inf, -1, 0, 1, 1], dtype=np.float64)
    v = np.array([np.inf, -np.inf, np.nan, -1, 0, 0, 0, 0, 0, 100], dtype=np.float64)

    with np.errstate(all="raise"):
        kt, St = effective_counts(k, S, obs, v, attenuate=True)
        kr, Sr = effective_counts(k, S, obs, v, attenuate=False)
    np.testing.assert_array_equal(kt, 0.0)
    np.testing.assert_array_equal(St, 0.0)
    np.testing.assert_array_equal(kr[:-1], 0.0)
    np.testing.assert_array_equal(Sr[:-1], 0.0)
    assert kr[-1] == 1.0 and Sr[-1] == 2.0 * opp


def test_a_count_above_its_observation_is_unresolved():
    """Calibration books a share of what it observed, so a gDNA count above the unspliced fragments it was split from
    is inconsistent: the pair is unresolved in training and at readout, and the pair beside it is untouched."""
    k, S = np.array([2.0, 1.0, 1.0]), np.full(3, 1000.0)
    obs, v = np.array([1.0, 1.0, 5.0]), np.zeros(3)
    for attenuate in (True, False):
        kk, SS = effective_counts(k, S, obs, v, attenuate=attenuate)
        np.testing.assert_array_equal(kk, [0.0, 1.0, 1.0])
        np.testing.assert_array_equal(SS, [0.0, 1000.0, 1000.0])


# --- The library test: no capture is read where one background explains the gDNA ----------------------------


@pytest.mark.parametrize("rate", [0.001, 0.01, 0.1])
def test_one_poisson_background_reads_flat(rate):
    """A library whose genic objects are one Poisson background, at a fragment in three exons or at thirty an exon,
    reads flat: every efficiency exactly 1, no weight, no captured share, and a reason."""
    reading = _library(1, rate=rate).read()
    _assert_flat(reading)
    assert reading.anchor == pytest.approx(rate, rel=0.05)


@pytest.mark.parametrize("size", [0.25, 0.5, 2.0, 4.0])
def test_one_dispersed_background_reads_flat(size):
    """One freely dispersed background and no captured group reads flat, and the published background is that one.
    Where its Gamma piles up at zero (a size under 1), which the two regimes' own unimodal background cannot follow,
    the captured regime takes up the excess and it is the library test that refuses it: two regimes do not beat one
    negative binomial."""
    reading = _library(2, size=size).read()
    _assert_flat(reading)
    assert abs(math.log(reading.background_size / size)) < math.log(1.5)
    if size < 1.0:
        assert reading.reason == _ONE_BACKGROUND


def _skewed_library():
    """101 introns and exons of one gene row: 70 empty and 20 single-fragment regions of unit opportunity, ten exons
    of eight fragments beside 100 RNA fragments each, and one region of 5,000 fragments on 5,000 units. Its pooled
    rate is 1 and its moment excess over the Poisson is negative, by the one large region alone."""
    k = np.r_[np.zeros(70), np.ones(20), np.full(10, 8.0), 5000.0]
    S = np.r_[np.ones(100), 5000.0]
    obs = np.r_[np.zeros(70), np.ones(20), np.full(10, 108.0), 5000.0]
    sig = np.r_[np.full(90, BIT_INTRON_POS), np.full(10, BIT_EXON_POS), BIT_INTRON_POS].astype(
        np.uint8
    )
    return sig, k, S, obs


def test_a_dispersed_background_that_fits_better_wins_the_library_test():
    """The rival to two regimes is the best single negative binomial of free dispersion, wherever in the allowed range
    it lies. On the skewed library a Poisson scores −211.2 and a size of 0.19 scores −128.8, above the two regimes'
    −147.0: no capture is read. A search bounded by the moment excess, which is negative here, returns the Poisson and
    reads the ten exons at 8."""
    sig, k, S, obs = _skewed_library()
    lgk1 = np.array([math.lgamma(x + 1.0) for x in k])
    w = np.ones_like(k)
    rate, size = CE._fit_background(k, S, w, lgk1, 1.0, math.inf, unimodal=False, n_threads=1)
    best = float(np.dot(w, CE._log_negbin(k, S, lgk1, rate, size, 1)))
    assert 0.15 < size < 0.25 and best == pytest.approx(-128.79, abs=0.01), (rate, size, best)
    nb = k.size - 1
    reading = fit_capture_reading(
        sig,
        k,
        S,
        obs,
        np.zeros_like(k),
        np.zeros(nb),
        np.zeros(nb),
        np.zeros(nb),
        np.zeros(nb),
        ref_id=np.zeros(k.size, np.int32),
        boundary_conserved_share=np.zeros(nb),
    )
    _assert_flat(reading)
    assert reading.reason == _ONE_BACKGROUND


def test_the_backgrounds_rate_is_solved_however_far_from_the_pooled_rate():
    """At a fixed dispersion the rate's score falls as the rate rises, so its root is bracketed and found: two
    fragments on a thousandth of a unit beside an empty million units, at dispersion 1, put the rate at 500, twenty
    units of log rate above the pooled 2e-6."""
    from rigel.native import negbin_profile

    k, S, w = np.array([0.0, 2.0]), np.array([1.0e6, 1.0e-3]), np.ones(2)
    lgk1 = np.array([0.0, math.lgamma(3.0)])
    c_cal, c_land = CONSTANTS.calibration, CONSTANTS.landscape
    ll, rate = negbin_profile(
        k,
        S,
        w,
        lgk1,
        2.0,
        float(S.sum()),
        1.0,
        float(c_cal.rate_log_floor),
        int(c_land.capture_background_newton_steps),
        float(c_land.capture_background_newton_tol),
        1,
    )
    mean = rate * S
    score = float(np.sum(k - (k + 1.0) * mean / (1.0 + mean)))
    assert abs(score) < 1e-6 and rate == pytest.approx(500.0, rel=0.01), (rate, score, ll)


def test_too_little_genic_gdna_reads_flat():
    """With no object at all, or under half a gDNA fragment in the whole library, there is no law to fit."""
    empty = np.zeros(0)
    nothing = fit_capture_reading(
        np.zeros(0, dtype=np.uint8),
        *(empty,) * 8,
        ref_id=np.zeros(0, dtype=np.int32),
        boundary_conserved_share=empty,
    )
    assert nothing.efficiency_region.size == 0 and nothing.reason == _TOO_LITTLE

    lib = _capture_library()
    trace = lib.replace(
        count_region=np.zeros_like(lib.count_region),
        count_boundary=np.where(np.arange(lib.count_boundary.size) == 0, 0.25, 0.0),
    )
    reading = trace.read()
    _assert_flat(reading)
    assert reading.reason == _TOO_LITTLE and reading.anchor == 0.0


# --- Capture: each object's own reading ---------------------------------------------------------------------


def test_capture_reads_each_captured_object_near_its_fold_and_the_rest_at_one():
    """Three genes in ten captured at 30 times the background, ninety gDNA fragments a captured exon, the RNA on the
    captured exons: every captured region and boundary reads within 0.2 in log of 30, the weight is 1, the saturated
    level is the fold, and the law converged. An uncaptured object reads exactly 1 unless its count is a draw from the
    background's far upper tail: every one within two standard deviations of the background does, and so do more than
    99 in 100 of them all."""
    lib = _capture_library()
    reading = lib.read()
    assert reading.reason == "" and reading.converged
    assert reading.weight == 1.0 and reading.visibility_weight == 1.0
    assert lib.captured_region.sum() >= 100 and lib.captured_boundary.sum() >= 200
    c_r, c_b = reading.efficiency_region, reading.efficiency_boundary
    assert np.max(np.abs(np.log(c_r[lib.captured_region] / 30.0))) < 0.2
    assert np.max(np.abs(np.log(c_b[lib.captured_boundary] / 30.0))) < 0.2
    for c, count, opp, is_captured in (
        (c_r, lib.count_region, lib.opp_region, lib.captured_region),
        (c_b, lib.count_boundary, lib.opp_boundary, lib.captured_boundary),
    ):
        expected = reading.anchor * opp
        near = ~is_captured & (count <= expected + 2.0 * np.sqrt(expected))
        assert near.sum() > 0.9 * (~is_captured).sum()
        np.testing.assert_array_equal(c[near], 1.0)
        assert np.mean(c[~is_captured] == 1.0) > 0.99
    assert abs(math.log(reading.saturation / 30.0)) < 0.05
    assert reading.anchor == pytest.approx(0.01, rel=0.05)
    assert reading.captured_share == pytest.approx(
        (lib.captured_region.sum() + lib.captured_boundary.sum())
        / (lib.captured_region.size + lib.captured_boundary.size),
        abs=0.03,
    )
    np.testing.assert_array_equal(reading.resolved_region, True)


def _with_intergenic(lib: _Library, count, opp, obs, *, chained: bool) -> _Library:
    """``lib`` with intergenic regions appended: each alone on a new reference, or ``chained`` on one new reference
    with a boundary between each two, every such boundary at its two regions' mean count."""
    count, opp, obs = (np.asarray(a, dtype=np.float64) for a in (count, opp, obs))
    n = count.size
    first = int(lib.ref_id.max()) + 1
    ref = np.full(n, first, dtype=np.int32) if chained else first + np.arange(n, dtype=np.int32)
    n_b = n - 1 if chained else 0
    count_b = 0.5 * (count[:-1] + count[1:]) if chained else np.zeros(0)
    opp_b = np.full(n_b, 200.0)

    def joined(a, b):
        return np.concatenate([a, b])

    return lib.replace(
        signature=joined(lib.signature, np.zeros(n, dtype=np.uint8)),
        ref_id=joined(lib.ref_id, ref),
        count_region=joined(lib.count_region, count),
        opp_region=joined(lib.opp_region, opp),
        obs_region=joined(lib.obs_region, obs),
        var_region=joined(lib.var_region, np.zeros(n)),
        count_boundary=joined(lib.count_boundary, count_b),
        opp_boundary=joined(lib.opp_boundary, opp_b),
        obs_boundary=joined(lib.obs_boundary, count_b),
        var_boundary=joined(lib.var_boundary, np.zeros(n_b)),
        conserved_share=joined(lib.conserved_share, opp_b),
        captured_region=joined(lib.captured_region, np.zeros(n, dtype=bool)),
        captured_boundary=joined(lib.captured_boundary, np.zeros(n_b, dtype=bool)),
    )


def test_intergenic_regions_change_no_published_number():
    """Intergenic regions, and the boundaries between two of them, neither train the law nor are read: appended to a
    captured library empty, at the background, at a thousand times it or carrying most of the library's reads, alone or
    chained on one reference, they leave every genic efficiency and every published scalar as it was, and themselves
    read exactly 1. The efficiencies and the law's scalars are the same to the bit; the saturated level and the RNA
    share are sums over every region, which a longer axis may round differently, and are held to that rounding."""
    lib = _capture_library()
    base = lib.read()
    n_r, n_b = lib.count_region.size, lib.count_boundary.size
    rng = np.random.default_rng(4)
    opp = rng.uniform(500.0, 20_000.0, 60)
    background = rng.poisson(0.01 * opp).astype(np.float64)
    fields = {
        "empty": (np.zeros(60), opp, np.zeros(60)),
        "background": (background, opp, background),
        "a thousand times the background": (1000.0 * background, opp, 1000.0 * background),
        "most of the reads, no gDNA": (np.zeros(60), opp, np.full(60, 1e6)),
        "one gDNA fragment each under most of the reads": (np.ones(60), opp, np.full(60, 1e6)),
    }
    for name, (count, opp_ig, obs) in fields.items():
        for chained in (False, True):
            reading = _with_intergenic(lib, count, opp_ig, obs, chained=chained).read()
            where = f"{name}, chained={chained}"
            np.testing.assert_array_equal(
                reading.efficiency_region[:n_r], base.efficiency_region, err_msg=where
            )
            np.testing.assert_array_equal(
                reading.efficiency_boundary[:n_b], base.efficiency_boundary, err_msg=where
            )
            np.testing.assert_array_equal(reading.efficiency_region[n_r:], 1.0, err_msg=where)
            np.testing.assert_array_equal(reading.efficiency_boundary[n_b:], 1.0, err_msg=where)
            got, want = _scalars(reading), _scalars(base)
            for summed in ("saturation", "rna_share"):
                assert got.pop(summed) == pytest.approx(want.pop(summed), rel=1e-12), where
            assert got == want, where


def test_an_intron_or_a_boundary_with_no_opportunity_reads_exactly_one():
    """An intron with no opportunity between two captured exons, whatever was booked on it, and a boundary with none
    beside a captured exon, at a captured count and a conserved share: both read exactly 1, the intron is not
    resolved, and nothing overflows on the way."""
    lib = _capture_library()
    lo, hi = lib.boundaries()
    void_region = np.zeros(lib.ref_id.size, dtype=bool)
    # the middle intron of five captured genes, and the boundary on its left
    void_region[np.flatnonzero(lib.captured_region)[:10:2] + 1] = True
    void_boundary = void_region[hi]
    assert np.all(lib.intron[void_region]) and void_region.sum() == 5 == void_boundary.sum()
    assert np.all(lib.captured_boundary[void_boundary]) and np.all(
        lib.count_boundary[void_boundary] > 20.0
    )
    voided = lib.replace(
        opp_region=np.where(void_region, 0.0, lib.opp_region),
        count_region=np.where(void_region, 40.0, lib.count_region),
        obs_region=np.where(void_region, 40.0, lib.obs_region),
        opp_boundary=np.where(void_boundary, 0.0, lib.opp_boundary),
    )
    assert np.all(voided.conserved_share[void_boundary] > 0.0)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        reading = voided.read()
    assert reading.weight == 1.0
    np.testing.assert_array_equal(reading.resolved_region, ~void_region)
    np.testing.assert_array_equal(reading.efficiency_region[void_region], 1.0)
    np.testing.assert_array_equal(reading.efficiency_boundary[void_boundary], 1.0)
    # the boundary on the void intron's right still reads its own captured count
    assert np.all(reading.efficiency_boundary[void_region[lo]] > 20.0)


def test_an_exon_with_no_opportunity_between_captured_boundaries_reads_exactly_one():
    """An object is read from its own count alone. An exon region with no opportunity, between two boundaries that
    both read captured, takes nothing from them: it publishes exactly 1 and is not resolved, with nothing booked on
    it and with a captured count booked on it."""
    lib = _capture_library()
    lo, hi = lib.boundaries()
    void = np.zeros(lib.ref_id.size, dtype=bool)
    void[np.flatnonzero(lib.captured_region)[:10:2]] = True  # the first exon of five captured genes
    assert np.all(lib.exon[void]) and void.sum() == 5
    for booked in (0.0, 90.0):
        reading = lib.replace(
            opp_region=np.where(void, 0.0, lib.opp_region),
            count_region=np.where(void, booked, lib.count_region),
            obs_region=np.where(void, booked + 5000.0, lib.obs_region),
        ).read()
        assert reading.weight == 1.0
        assert np.all(reading.efficiency_boundary[void[hi]] > 20.0)  # the boundary on its left
        assert np.all(reading.efficiency_boundary[void[lo]] > 20.0)  # and on its right
        np.testing.assert_array_equal(reading.efficiency_region[void], 1.0)
        np.testing.assert_array_equal(reading.resolved_region, ~void)


def test_a_count_inside_the_backgrounds_spread_reads_exactly_one():
    """A dispersed background (size 2, so its own spread reaches 1.9 times its rate) under exons captured at three
    times it. Every intron and boundary whose count is inside the background's spread reads exactly 1, even where the
    captured level explains the count better than the background does: the twenty introns given one fragment on an
    opportunity of 0.6."""
    lib = _library(12, n_genes=300, rate=0.2, fold=3.0, captured=0.4, size=2.0, rna=50_000.0)
    captured_gene = np.zeros(int(lib.ref_id.max()) + 1, dtype=bool)
    captured_gene[lib.ref_id[lib.captured_region]] = True
    probe = np.zeros(lib.ref_id.size, dtype=bool)
    probe[np.flatnonzero(~captured_gene)[-20:] * _GENE.size] = True
    probed = lib.replace(
        opp_region=np.where(probe, 0.6 / 0.2, lib.opp_region),
        count_region=np.where(probe, 1.0, lib.count_region),
        obs_region=np.where(probe, 1.0, lib.obs_region),
    )
    reading = probed.read()
    assert reading.weight == 1.0 and reading.background_size == pytest.approx(2.0, rel=0.2)
    c_r, c_b = reading.efficiency_region, reading.efficiency_boundary
    assert np.median(c_r[lib.captured_region]) == pytest.approx(3.0, rel=0.1)

    # the background's own spread, a hair inside it
    reach = math.exp(math.sqrt(math.log1p(1.0 / reading.background_size))) * reading.anchor
    inside_r = lib.intron & (probed.count_region <= 0.999 * reach * probed.opp_region)
    inside_b = probed.count_boundary <= 0.999 * reach * probed.opp_boundary
    assert np.all(inside_r[probe]) and inside_r.sum() > 500 and inside_b.sum() > 400
    np.testing.assert_array_equal(c_r[inside_r], 1.0)
    np.testing.assert_array_equal(c_b[inside_b], 1.0)


# --- The library weights -------------------------------------------------------------------------------------


def test_the_visibility_weight_is_the_chance_of_two_fragments_at_the_typical_count():
    """``P(Poisson(k) >= 2) = 1 − (1 + k) exp(−k)`` at the genic regions' shifted geometric mean gDNA count, each
    weighted by the unspliced fragments it holds. An intergenic region, a region with no opportunity and a region with
    no reads do not enter."""
    genic = np.array([True, True, True, True, False, True, True])
    count = np.array([0.0, 1.0, 4.0, 30.0, 1000.0, 1000.0, 1000.0])
    opp = np.array([100.0, 100.0, 100.0, 100.0, 100.0, 0.0, 100.0])
    obs = np.array([50.0, 10.0, 200.0, 40.0, 5000.0, 5000.0, 0.0])
    used = slice(0, 4)
    typical = math.expm1(float(np.dot(obs[used], np.log1p(count[used])) / obs[used].sum()))
    assert 1.0 < typical < 4.0
    expected = 1.0 - (1.0 + typical) * math.exp(-typical)
    assert CE._visibility_weight(genic, count, opp, obs) == pytest.approx(expected, rel=1e-12)
    # no reads at all, and no gDNA where the reads are
    assert CE._visibility_weight(genic, count, opp, np.zeros(7)) == 0.0
    assert CE._visibility_weight(genic, np.zeros(7), opp, obs) == 0.0


def test_a_rejected_observation_moves_no_published_number():
    """An object whose variance is not finite is rejected: it trains nothing and reads 1. It must not move a library
    weight either. A rejected intron holding ten million fragments, booked empty or half gDNA, and a rejected exon
    holding a thousand or a billion fragments of RNA, leave every published number where it was."""
    lib = _capture_library(rate=0.0003)
    intron, exon = np.flatnonzero(lib.intron)[0], np.flatnonzero(lib.exon & ~lib.captured_region)[0]
    var = lib.var_region.copy()
    var[[intron, exon]] = np.inf

    def read(intron_booked: float, exon_rna: float) -> CaptureReading:
        count, obs = lib.count_region.copy(), lib.obs_region.copy()
        count[intron], obs[intron] = intron_booked, 1.0e7
        count[exon], obs[exon] = 1.0, 1.0 + exon_rna
        return lib.replace(count_region=count, obs_region=obs, var_region=var).read()

    base = read(0.0, 1.0e3)
    assert 0.0 < base.weight < 1.0 and base.efficiency_region[[intron, exon]].tolist() == [1.0, 1.0]
    for other in (read(5.0e6, 1.0e3), read(0.0, 1.0e9), read(5.0e6, 1.0e9)):
        assert _scalars(other) == _scalars(base)
        np.testing.assert_array_equal(other.efficiency_region, base.efficiency_region)
        np.testing.assert_array_equal(other.efficiency_boundary, base.efficiency_boundary)


def test_the_saturated_level_is_finite_at_any_efficiency():
    """The saturated level averages the log efficiencies by the captured gDNA each object stands for, ``S (c − 1)``,
    a weight that overflows a double long before the log does. One object at 1e305 is its own average; two objects
    at 1e300 and 1e305 on equal opportunity average at the larger to one part in 1e5."""
    genic = np.ones(2, bool)
    assert CE._saturated(np.array([1.0e5, 0.0]), np.array([1.0e305, 1.0]), genic) == pytest.approx(
        1.0e305, rel=1e-9
    )
    two = CE._saturated(np.full(2, 1.0e5), np.array([1.0e300, 1.0e305]), genic)
    assert math.isfinite(two) and math.log(two) == pytest.approx(math.log(1.0e305), abs=2e-4)
    # an ordinary case is the weighted mean it always was
    S, c = np.array([10.0, 30.0, 5.0]), np.array([3.0, 9.0, 1.0])
    weight = S * (c - 1.0)
    assert CE._saturated(S, c, np.ones(3, bool)) == pytest.approx(
        math.exp(float(np.dot(weight, np.log(c)) / weight.sum())), rel=1e-12
    )


def test_a_library_at_trace_depth_claims_no_capture():
    """The captured library at a three-hundredth of its depth, a gDNA fragment in four captured exons and about a
    hundred in the library: no capture is claimed, the weight is 0 and every efficiency exactly 1."""
    lib = _capture_library(rate=3e-5)
    assert 60.0 < lib.count_region.sum() + lib.count_boundary.sum() < 200.0
    _assert_flat(lib.read())


def test_no_gdna_where_the_reads_are_claims_no_capture():
    """No region holds a gDNA fragment, and the captured level is seen on the boundaries alone: they depart from the
    background, but no region that carries reads shows a gDNA fragment and no exon reads captured, so both library
    weights are 0 and no capture is claimed. The reading is flat, the boundaries' efficiencies too, and says why."""
    lib = _capture_library()
    unseen = lib.replace(count_region=np.zeros_like(lib.count_region)).with_rna(
        np.where(lib.exon, 500.0, 0.0)
    )
    reading = unseen.read()
    _assert_flat(reading)
    assert reading.reason == _NOT_MEASURABLE
    assert reading.visibility_weight == 0.0 and reading.rna_share == 0.0
    assert reading.anchor > 0.0 and reading.n_steps > 1


def test_rna_off_the_captured_exons_tempers_every_departure_alike():
    """The same gDNA under two RNAs. With the RNA on the captured exons the gDNA's claim accounts for it and the weight
    is 1. With nineteen parts in twenty of it on the uncaptured exons, the share of exon RNA the claim accounts for
    falls under one half, the weight is that share's odds times the visibility weight, and every efficiency and the
    saturated level are the untempered ones raised to it."""
    lib = _capture_library()
    on = lib.read()
    rna_off = np.where(lib.captured_region, 250.0, np.where(lib.exon, 4750.0, 0.0))
    off = lib.with_rna(rna_off).read()

    assert on.weight == 1.0 and on.rna_share > 0.9
    assert 0.0 < off.rna_share < 0.5 and 0.0 < off.visibility_weight < 1.0
    odds = off.rna_share / (1.0 - off.rna_share)
    assert off.weight == pytest.approx(odds * off.visibility_weight, rel=1e-12)
    assert 0.0 < off.weight < 0.1
    # the gDNA's own picture did not move
    assert (off.anchor, off.captured_share, off.n_steps) == (
        on.anchor,
        on.captured_share,
        on.n_steps,
    )
    np.testing.assert_allclose(off.efficiency_region, on.efficiency_region**off.weight, rtol=1e-12)
    np.testing.assert_allclose(
        off.efficiency_boundary, on.efficiency_boundary**off.weight, rtol=1e-12
    )
    assert off.saturation == pytest.approx(on.saturation**off.weight, rel=1e-12)
    assert np.all(off.efficiency_region[lib.captured_region] > 1.0)


# --- Validation and the step budget --------------------------------------------------------------------------


_AXES = (
    "count_region",
    "opp_region",
    "obs_region",
    "var_region",
    "ref_id",
    "opp_boundary",
    "obs_boundary",
    "var_boundary",
    "conserved_share",
)


@pytest.mark.parametrize("axis", _AXES)
def test_a_misaligned_axis_is_refused(axis):
    """Every axis must be as long as the signature (the regions') or as the boundaries' count."""
    lib = _library(6, n_genes=4)
    with pytest.raises(ValueError, match=r"fit_capture_reading: \w+ has shape"):
        lib.replace(**{axis: getattr(lib, axis)[:-1]}).read()


def test_a_boundary_axis_that_disagrees_with_the_reference_layout_is_refused():
    """The boundaries are the reference layout's: one between each two consecutive regions of a reference. A boundary
    axis of any other length, however consistent with itself, is refused."""
    lib = _library(6, n_genes=4)
    lib.read()
    short = {
        name: getattr(lib, name)[:-1]
        for name in (
            "count_boundary",
            "opp_boundary",
            "obs_boundary",
            "var_boundary",
            "conserved_share",
        )
    }
    with pytest.raises(ValueError, match="15 boundaries on a reference layout with 16"):
        lib.replace(**short).read()
    with pytest.raises(ValueError, match="16 boundaries on a reference layout with 19"):
        lib.replace(ref_id=np.zeros_like(lib.ref_id)).read()


def test_the_step_budget_is_logged_and_published(monkeypatch, caplog):
    """The law's EM stops at its step budget when its tolerance is not yet met: it says so in the log and the reading
    publishes ``converged`` false at that many steps. At the shipped budget the same library converges silently."""
    lib = _capture_library()
    with caplog.at_level(logging.WARNING, logger="rigel.calibration.capture_efficiency"):
        shipped = lib.read()
    assert shipped.converged and shipped.n_steps > 10 and not caplog.records

    budget = 5
    monkeypatch.setattr(
        CE, "CONSTANTS", replaced(CONSTANTS, "landscape.capture_fit_max_steps", budget)
    )
    with caplog.at_level(logging.WARNING, logger="rigel.calibration.capture_efficiency"):
        cut = lib.read()
    assert not cut.converged and cut.n_steps == budget
    assert f"stopped at its {budget}-step budget" in caplog.text


# --- calibrate wiring: no landscape, an intergenic-free reference, and the diagnostics -----------------------


def test_calibrate_publishes_exactly_one_and_no_bulk_without_a_landscape(caplog):
    """A solve with ``calib_refit_iters=0`` fits no landscape, so the result publishes ``gdna_bulk_density=None``,
    flat capture fields (weight=0, saturation=1, efficiencies=1), a logged reason, no reading in the diagnostics, and
    conserved boundary lengths."""
    from _synthetic import make_strand_models, make_synthetic_payload, make_synthetic_sj

    from rigel.calibration import calibrate
    from rigel.calibration.diagnostics import CalibrationDiagnostics
    from rigel.calibration.effective_length import conserved_cut_shares
    from rigel.config import CalibrationConfig

    payload, ra = make_synthetic_payload()
    pmf = np.zeros(251)
    pmf[150:251] = 1.0 / 101.0
    diag = CalibrationDiagnostics()
    with caplog.at_level(logging.INFO, logger="rigel.calibration.calibrate"):
        res = calibrate(
            payload=payload,
            region_arrays=ra,
            strand_model=make_strand_models(0.95, 40),
            gdna_fl_pmf=pmf,
            rna_fl_pmf=spike_pmf(),
            config=CalibrationConfig(calib_refit_iters=0),
            sj=make_synthetic_sj(),
            boundary_flags=np.zeros(int(payload.n_boundaries), np.uint16),
            diagnostics=diag,
        )
    assert res.gdna_bulk_density is None
    assert res.gdna_capture_weight == 0.0
    assert res.gdna_capture_saturation == 1.0
    np.testing.assert_array_equal(res.gdna_capture_efficiency_region, 1.0)
    np.testing.assert_array_equal(res.gdna_capture_efficiency_boundary, 1.0)
    assert diag.capture_reading is None
    assert "no gDNA landscape fitted" in caplog.text

    lo, hi = boundary_region_indices(np.asarray(ra.ref_id))
    length = np.asarray(ra.end, dtype=np.float64) - np.asarray(ra.start, dtype=np.float64)
    left, right = conserved_cut_shares(
        pmf, length[lo], length[hi], UNBOUNDED_REACH, UNBOUNDED_REACH
    )
    assert lo.size > 0
    np.testing.assert_array_equal(res.gdna_boundary_conserved_len, left + right)
    assert np.all(res.gdna_boundary_conserved_len < res.gdna_boundary_eff_len - 1.0)


def test_calibrate_publishes_the_capture_reading_on_an_intergenic_free_reference(caplog):
    """A reference with zero intergenic regions publishes ``gdna_bulk_density=None`` while still reading capture, and
    the result's capture fields are the reading ``CalibrationDiagnostics.capture_reading`` holds."""
    import pandas as pd
    from _synthetic import make_strand_models

    from rigel.calibration import calibrate
    from rigel.calibration.diagnostics import CalibrationDiagnostics
    from rigel.calibration.region_arrays import RegionArrays
    from rigel.calibration.splice_graph import SpliceJunctionGeometry
    from rigel.config import CalibrationConfig
    from rigel.scan_payload import (
        N_FRAGMENT_POOLS,
        AccumulatorPayload,
        DeferredFragments,
        GapCensus,
        ScanQC,
    )

    n_reg = 40
    n_bnd = n_reg - 1
    reg_len = 2000
    sigs = np.array(
        [BIT_INTRON_POS if i % 2 == 0 else BIT_EXON_POS for i in range(n_reg)], dtype=np.uint8
    )
    g_cnt = np.where(sigs == BIT_EXON_POS, 200.0, 2.0)
    rna_cnt = np.where(sigs == BIT_EXON_POS, 400.0, 0.0)
    c_pos = np.round(0.5 * g_cnt + 0.99 * rna_cnt).astype(np.uint32)
    c_neg = np.round(0.5 * g_cnt + 0.01 * rna_cnt).astype(np.uint32)
    contained = np.column_stack([c_pos, c_neg])

    bounds = np.arange(0, (n_reg + 1) * reg_len, reg_len, dtype=np.int64)
    payload = AccumulatorPayload(
        region_bounds=bounds,
        ref_region_bound_offsets=np.array([0, n_reg + 1], dtype=np.int64),
        ref_region_offsets=np.array([0, n_reg], dtype=np.int64),
        ref_boundary_offsets=np.array([0, n_bnd], dtype=np.int64),
        ref_sj_offsets=np.array([0, 0], dtype=np.int64),
        region_contained_count=contained,
        region_start_count=contained.copy(),
        boundary_unspliced_count=np.zeros((n_bnd, 2), dtype=np.uint32),
        boundary_unspliced_inv_length_sum=np.zeros(n_bnd, dtype=np.float64),
        boundary_unspliced_mass=np.zeros(n_bnd, dtype=np.float64),
        boundary_spliced_count=np.zeros((n_bnd, 2), dtype=np.uint32),
        boundary_spliced_mass=np.zeros(n_bnd, dtype=np.float64),
        sj_count=np.zeros((0, 2), dtype=np.uint32),
        sj_inv_length_sum=np.zeros(0, dtype=np.float64),
        sj_mass=np.zeros((0, 2), dtype=np.float64),
        pool_lengths=np.zeros((N_FRAGMENT_POOLS, 201), dtype=np.int64),
        deposited_lengths=np.zeros(201, dtype=np.uint32),
        deferred=DeferredFragments.empty(),
        gap_resolution=GapCensus.zeros(),
        qc=ScanQC(
            deposited=int(contained.sum()),
            dropped_too_long=0,
            dropped_empty=0,
            dropped_strand_undefined=0,
            deferred_undetermined_gap=0,
            deferred_multiple_placements=0,
        ),
        max_length=200,
        n_refs=1,
        mismatches=0,
        aligned_bases=0,
    )
    region_df = pd.DataFrame(
        {
            "region_id": np.arange(n_reg, dtype=np.int64),
            "ref_name": pd.array(["chr1"] * n_reg, dtype="string"),
            "start": bounds[:-1],
            "end": bounds[1:],
            "length": np.full(n_reg, reg_len, dtype=np.int64),
            "signature": sigs,
        }
    )
    ra = RegionArrays.from_frame(region_df, {"chr1": 0})
    empty_sj = SpliceJunctionGeometry(
        src_region=np.zeros(0, dtype=np.int64),
        dst_region=np.zeros(0, dtype=np.int64),
        strand=np.zeros(0, dtype=np.int8),
        reach_lo=np.zeros(0, dtype=np.float64),
        reach_hi=np.zeros(0, dtype=np.float64),
    )
    pmf = np.zeros(251)
    pmf[150:251] = 1.0 / 101.0
    diag = CalibrationDiagnostics()
    with caplog.at_level(logging.INFO, logger="rigel.calibration.calibrate"):
        res = calibrate(
            payload=payload,
            region_arrays=ra,
            strand_model=make_strand_models(0.99, 200),
            gdna_fl_pmf=pmf,
            rna_fl_pmf=spike_pmf(),
            config=CalibrationConfig(calib_refit_iters=2),
            sj=empty_sj,
            boundary_flags=np.zeros(n_bnd, np.uint16),
            diagnostics=diag,
        )
    assert res.gdna_bulk_density is None
    assert res.gdna_capture_weight > 0.8
    assert res.gdna_capture_saturation > 20.0
    reading = diag.capture_reading
    assert isinstance(reading, CaptureReading) and reading.reason == ""
    assert reading.weight == res.gdna_capture_weight
    assert reading.saturation == res.gdna_capture_saturation
    assert reading.efficiency_region is res.gdna_capture_efficiency_region
    assert reading.efficiency_boundary is res.gdna_capture_efficiency_boundary
    assert reading.resolved_region is res.gdna_capture_resolved_region
    assert "no intergenic bulk" in caplog.text
