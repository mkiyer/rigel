"""``capture_efficiency``: the capture reader's contract, one property per test.

The reader fits a two-component Negative Binomial law to a library's genic objects (a unimodal uncaptured background
and a captured regime above it) under Jensen-interpolated fractional-count likelihood, tests them against one freely
dispersed background via Schwarz BIC and dual linear-weight self-normalized Vuong, reads each elevated object by its
evidence-weighted arithmetic posterior mean, and tempers every departure and the captured-RNA-weighted median
saturation by the unified library weight ``w = D / max(A, T - A)``. Each test builds a small library of genes with
numpy, states one statement of that contract, and was checked to fail with the code it guards broken.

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
    captured_scatter: bool = False,
    exon_opp: float = 300.0,
    intron_opp: float = 2000.0,
    boundary_opp: float = 200.0,
    rna: float = 5000.0,
) -> _Library:
    """``n_genes`` genes whose gDNA is a background of ``rate`` fragments per unit opportunity, scattered as a
    negative binomial of ``size`` (``inf``: Poisson), with the exons of a ``captured`` share of the genes, and the
    boundaries beside them, at ``fold`` times the background (keeping the background's Gamma scatter when
    ``captured_scatter=True``, or with no scatter beyond the Poisson when ``False``). The RNA, ``rna`` fragments an
    exon, sits on the captured exons (on every exon when none is captured). A boundary conserves all of its crossing
    opportunity, and calibration identified every gDNA count exactly (variance 0)."""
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
        scale = (
            scatter * np.where(is_captured, fold, 1.0)
            if captured_scatter
            else np.where(is_captured, fold, scatter)
        )
        return rng.poisson(rate * opp * scale).astype(np.float64)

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


def test_effective_counts_filters_invalid_and_keeps_raw_supported_pairs():
    """``effective_counts`` uses ``var_gdna`` only to decide validity: empty anchors with ``obs == 0`` keep their
    exposure even with ``var_gdna = inf``, valid positive observations keep their raw ``(k, S)`` at any finite
    non-negative ``var_gdna``, and non-finite or negative entries map to ``(0, 0)`` without warnings."""
    k = np.array([0.0, 10.0, 500.0, 20.0, np.nan, -3.0])
    S = np.array([1000.0, 1000.0, 1000.0, 1000.0, 1000.0, 1000.0])
    obs = np.array([0.0, 100.0, 1000.0, 50.0, 10.0, 10.0])
    vg = np.array([np.inf, 2.0, 55.0, np.inf, 0.0, 0.0])

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        kr, Sr = effective_counts(k, S, obs, vg)

    assert kr[0] == 0.0 and Sr[0] == 1000.0
    assert kr[1] == 10.0 and Sr[1] == 1000.0
    assert kr[2] == 500.0 and Sr[2] == 1000.0
    assert kr[3] == 0.0 and Sr[3] == 0.0
    assert kr[4] == 0.0 and Sr[4] == 0.0 and kr[5] == 0.0 and Sr[5] == 0.0


def test_invalid_sources_and_subfloor_exposures_are_unresolved():
    """Invalid variance, invalid/inconsistent obs, and sub-floor exposures map cleanly to ``(0, 0)`` under
    ``np.errstate(all='raise')``, while finite supported exposures above ``opportunity_floor`` are preserved."""
    opp = CONSTANTS.calibration.opportunity_floor
    k = np.ones(10)
    S = np.full_like(k, 1000.0)
    S[-2] = 0.5 * opp
    S[-1] = 2.0 * opp
    obs = np.array([1, 1, 1, 1, np.nan, np.inf, -1, 0, 1, 1], dtype=np.float64)
    v = np.array([np.inf, -np.inf, np.nan, -1, 0, 0, 0, 0, 0, 100], dtype=np.float64)

    with np.errstate(all="raise"):
        kr, Sr = effective_counts(k, S, obs, v)
    np.testing.assert_array_equal(kr[:-1], 0.0)
    np.testing.assert_array_equal(Sr[:-1], 0.0)
    assert kr[-1] == 1.0 and Sr[-1] == 2.0 * opp


def test_a_count_above_its_observation_is_unresolved():
    """Calibration books a share of what it observed, so a gDNA count above the unspliced fragments it was split from
    is inconsistent: the pair is unresolved, and the pair beside it is untouched."""
    k, S = np.array([2.0, 1.0, 1.0]), np.full(3, 1000.0)
    obs, v = np.array([1.0, 1.0, 5.0]), np.zeros(3)
    kk, SS = effective_counts(k, S, obs, v)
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
    it lies. On the skewed library a Poisson scores −211.2 and a size of 0.19 scores −128.8, above the two regimes:
    no capture is read. A search bounded by the moment excess, which is negative here, returns the Poisson and reads
    the ten exons at 8."""
    from rigel.native import negbin_rows

    sig, k, S, obs = _skewed_library()
    w = np.ones_like(k)
    phi_max = math.exp(float(CONSTANTS.landscape.capture_background_max_log_dispersion))
    rate, phi, best = CE._fit_nb_2nb(k, S, w, rho_init=1.0, phi_lo=0.0, phi_hi=phi_max, n_threads=1)
    size = CE._size_from_phi(phi)
    floor = float(CONSTANTS.calibration.rate_log_floor)
    assert best == pytest.approx(
        float(np.dot(w, negbin_rows(k, S, rate, size, floor, True, 1))), rel=1e-12
    )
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


@pytest.mark.parametrize("interp_k", [False, True])
def test_the_backgrounds_rate_is_solved_however_far_from_the_pooled_rate(interp_k):
    """At a fixed dispersion the rate's score falls as the rate rises, so its root is bracketed and found: two
    fragments on a thousandth of a unit beside an empty million units, at dispersion 1, put the rate at 500, twenty
    units of log rate above the pooled 2e-6."""
    from rigel.native import negbin_profile

    k, S, w = np.array([0.0, 2.0]), np.array([1.0e6, 1.0e-3]), np.ones(2)
    c_cal, c_land = CONSTANTS.calibration, CONSTANTS.landscape
    ll, rate = negbin_profile(
        k,
        S,
        w,
        2.0,
        float(S.sum()),
        1.0,
        float(c_cal.rate_log_floor),
        int(c_land.capture_background_newton_steps),
        float(c_land.capture_background_newton_tol),
        interp_k,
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
    """A dispersed background (size 2, so its own spread reaches 1.9 times its rate) under exons that keep the
    background's Gamma scatter at 6x (and 3x) its rate: the physical model domain ``phi_c >= phi_bg``. At 6x the
    weight is 1, the anchor, background size, and captured median match truth (``6 * median(Gamma(2, 1/2)) ≈ 5.03``),
    and every count inside the background's spread reads exactly 1. At 3x the anchor still matches within 5%."""
    from scipy.stats import gamma as gamma_dist

    lib = _library(
        12,
        n_genes=300,
        rate=0.2,
        fold=6.0,
        captured=0.4,
        size=2.0,
        captured_scatter=True,
        rna=50_000.0,
    )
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
    assert reading.weight == 1.0
    assert reading.anchor == pytest.approx(0.2, rel=0.1)
    assert reading.background_size == pytest.approx(2.0, rel=0.2)
    assert reading.captured_size <= reading.background_size * (1.0 + 1e-12)
    c_r, c_b = reading.efficiency_region, reading.efficiency_boundary
    expected_med = 6.0 * float(gamma_dist.ppf(0.5, 2.0, scale=0.5))
    assert np.median(c_r[lib.captured_region]) == pytest.approx(expected_med, rel=0.1)

    # the background's own spread, a hair inside it
    reach = math.exp(math.sqrt(math.log1p(1.0 / reading.background_size))) * reading.anchor
    inside_r = lib.intron & (probed.count_region <= 0.999 * reach * probed.opp_region)
    inside_b = probed.count_boundary <= 0.999 * reach * probed.opp_boundary
    assert np.all(inside_r[probe]) and inside_r.sum() > 500 and inside_b.sum() > 400
    np.testing.assert_array_equal(c_r[inside_r], 1.0)
    np.testing.assert_array_equal(c_b[inside_b], 1.0)

    # Physical 3x capture: anchor stays within 5% (weight tempered by design)
    lib3 = _library(
        12,
        n_genes=300,
        rate=0.2,
        fold=3.0,
        captured=0.4,
        size=2.0,
        captured_scatter=True,
        rna=50_000.0,
    )
    r3 = lib3.read()
    assert r3.anchor == pytest.approx(0.2, rel=0.05)


def test_no_scatter_capture_tighter_than_background_underestimates_anchor():
    """Stated domain limit: the 2-NB law constrains ``phi_c >= phi_bg`` (a captured object's density is its template
    level times its efficiency, so it scatters at least as much as the background). When synthetic captured exons are
    drawn with zero extra scatter at 3x over a size-2 dispersed background (outside the law's domain), ``phi_c`` hits
    its floor ``phi_bg``, the anchor falls below 0.6x truth, and the captured median reads above the true fold."""
    lib = _library(12, n_genes=300, rate=0.2, fold=3.0, captured=0.4, size=2.0, rna=50_000.0)
    reading = lib.read()
    assert reading.anchor < 0.6 * 0.2
    assert np.median(reading.efficiency_region[lib.captured_region]) > 3.0
    assert reading.captured_size == pytest.approx(reading.background_size, rel=0.05)


# --- The library weights -------------------------------------------------------------------------------------


def test_library_weights_satisfy_exact_algebraic_identity():
    """Library weight ``w = D / max(A, T - A)`` equals ``(D / A) * min(1, odds(A / T))`` identically,
    returns zeros when ``A == 0`` or ``T == 0``, ignores non-exons / unresolved / NaN masked entries, and returns
    exact 1.0 when all claimed exons carry at least 2 gDNA fragments and account for at least half the RNA."""
    exon = np.array([True, True, True, True, False, True, True])
    resolved = np.array([True, True, True, True, True, False, True])
    k = np.array([0.5, 1.4, 2.0, 10.0, np.nan, np.nan, 0.0])
    obs = np.array([100.5, 201.4, 302.0, 510.0, 9999.0, 9999.0, 1000.0])
    eff = np.array([10.0, 20.0, 50.0, 100.0, 500.0, 500.0, 1.0])

    w, vis, rna_share, a_r = CE._library_weights(exon, resolved, k, obs, eff)
    n_used = np.array([100.0, 200.0, 300.0, 500.0, 0.0, 0.0, 1000.0])
    a_used = n_used * np.array([0.9, 0.95, 0.98, 0.99, 0.0, 0.0, 0.0])
    A, T = float(a_used.sum()), float(n_used.sum())
    D = float(np.dot(a_used[:4], [0.0, 0.4, 1.0, 1.0]))
    assert vis == pytest.approx(D / A, rel=1e-13)
    assert rna_share == pytest.approx(A / T, rel=1e-13)
    odds = rna_share / (1.0 - rna_share)
    assert w == pytest.approx(D / max(A, T - A), rel=1e-13)
    assert w == pytest.approx(vis * min(1.0, odds), rel=1e-13)
    np.testing.assert_allclose(a_r, a_used, rtol=1e-13)

    # Zero RNA or zero captured efficiency -> exact zeros
    assert CE._library_weights(exon, resolved, k, np.zeros_like(obs), eff)[:3] == (0.0, 0.0, 0.0)
    assert CE._library_weights(exon, resolved, k, obs, np.ones_like(eff))[:3] == (0.0, 0.0, 0.0)

    # Exact w == 1.0 when k >= 2 on all claimed exons and A >= T - A (even with NaN on masked rows)
    k_hi = np.array([2.0, 5.0, 20.0, 100.0, np.nan, np.nan, 0.0])
    obs_hi = np.array([102.0, 205.0, 320.0, 1100.0, np.nan, 5000.0, 100.0])
    w1, vis1, rna1, _ = CE._library_weights(exon, resolved, k_hi, obs_hi, eff)
    assert w1 == 1.0 and vis1 == 1.0 and rna1 > 0.5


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


def test_weighted_median_saturation_has_50pct_breakdown_and_stays_finite():
    """The saturated level is the captured-RNA-weighted median of ``c_r`` (50% breakdown point, finite at 1e305,
    and returns ``None`` for zero total weight)."""
    # Single extreme object stays exact and finite (no S*(c-1) overflow)
    assert CE._weighted_median(np.array([1.0e305, 1.0]), np.array([1.0e5, 0.0])) == pytest.approx(
        1.0e305, rel=1e-12
    )
    # One 1e305 outlier cannot budge 20,000 objects at 500.0 (50% breakdown point)
    vals = np.r_[1.0e305, np.full(20_000, 500.0)]
    wts = np.r_[10_000.0, np.ones(20_000)]
    assert CE._weighted_median(vals, wts) == 500.0
    # Exact 50% threshold
    assert CE._weighted_median(np.array([1.0e305, 500.0]), np.array([0.49, 0.51])) == 500.0
    assert CE._weighted_median(np.array([1.0e305, 500.0]), np.array([0.51, 0.49])) == 1.0e305
    # Zero positive weight -> None
    assert CE._weighted_median(np.array([10.0, 20.0]), np.zeros(2)) is None


def test_a_library_at_trace_depth_claims_no_capture():
    """The captured library at a three-hundredth of its depth, a gDNA fragment in four captured exons and about a
    hundred in the library: no capture is claimed, the weight is 0 and every efficiency exactly 1."""
    lib = _capture_library(rate=3e-5)
    assert 60.0 < lib.count_region.sum() + lib.count_boundary.sum() < 200.0
    _assert_flat(lib.read())


def test_no_gdna_where_the_reads_are_claims_no_capture():
    """No exon holds a gDNA fragment, and the captured level is seen on the boundaries alone: they depart from the
    introns' background so two regimes fit, but no exon that carries reads shows a gDNA fragment and no exon reads
    captured, so both library weights are 0 and no capture is claimed. The reading is flat, the boundaries'
    efficiencies too, and says why."""
    lib = _capture_library()
    # Library weights sum over resolved exons carrying RNA, so zeroing exon counts drives both weights to 0
    unseen = lib.replace(count_region=np.where(lib.exon, 0.0, lib.count_region)).with_rna(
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
    # Visibility D/A reaches exact 1.0 once every claimed exon carries >= 2 gDNA fragments
    assert 0.0 < off.rna_share < 0.5 and 0.0 < off.visibility_weight <= 1.0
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
    """The law's ECM stops at its step budget when its tolerance is not yet met: it says so in the log and the reading
    publishes ``converged`` false at that many steps. At the shipped budget the same library converges silently."""
    # Two-component ECM converges rapidly on clean libraries, so a dispersed 5x library exercises the budget cleanly
    lib = _library(3, fold=5.0, captured=0.3, size=2.0)
    with caplog.at_level(logging.WARNING, logger="rigel.calibration.capture_efficiency"):
        shipped = lib.read()
    assert shipped.converged and shipped.n_steps >= 4 and not caplog.records

    budget = 2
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
    g_cnt = np.where(sigs == BIT_EXON_POS, 200.0, 6.0)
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


# --- Two-component law contract, outlier/leverage hardening, and unstranded capture warning ------------------


def test_readout_is_strictly_monotone_in_count_up_to_max_dispersion():
    """Evidence-weighted arithmetic object reading is strictly non-decreasing in ``k`` across the full
    dispersion domain up to ``phi_cap = exp(12)`` and fold down to ``nextafter(exp(sigma), inf)``."""
    phi_max = math.exp(float(CONSTANTS.landscape.capture_background_max_log_dispersion))
    k = np.unique(
        np.concatenate(
            [
                np.linspace(1e-4, 2.0, 80),
                np.geomspace(2.0, 1e6, 120),
            ]
        )
    )
    S = np.full_like(k, 100.0)
    allowed = np.ones(k.size, dtype=bool)
    rho = 0.01
    for size_bg in (math.inf, 20.0, 2.0, 1.0):
        phi_bg = 0.0 if not math.isfinite(size_bg) else 1.0 / size_bg
        spread = math.exp(math.sqrt(math.log1p(phi_bg)))
        for phi_cap in (phi_bg, max(phi_bg, 0.5), max(phi_bg, 1.0), 10.0, 1e3, phi_max):
            shape = CE._size_from_phi(phi_cap)
            for fold in (math.nextafter(spread, math.inf), 2.0 * spread, 50.0, 500.0):
                law = CE._Law(rho, size_bg, 0.25, fold, shape, 5, True)
                c = CE._read(law, k, S, allowed, n_threads=1)
                assert np.all(np.isfinite(c)) and np.all(c >= 1.0)
                assert np.all(np.diff(c) >= -1e-14), (
                    size_bg,
                    phi_cap,
                    fold,
                    float(np.min(np.diff(c))),
                )


def test_unprobed_rna_exon_slider_is_flat_above_half_then_smoothly_decays():
    """Adding an unprobed zero-gDNA exon carrying up to 40% of total exon RNA leaves ``w == 1.0`` and raw
    saturation unchanged; once unprobed RNA pushes ``rna_share < 0.50``, ``w`` decays smoothly as ``D / (T - A)``."""
    lib = _library(21, n_genes=150, rate=0.01, fold=30.0, captured=0.35, rna=5000.0)
    base = lib.read()
    assert base.weight == 1.0
    uncap_exons = np.flatnonzero(lib.exon & ~lib.captured_region)
    sink = uncap_exons[0]
    cap_rna = float(np.maximum(lib.obs_region - lib.count_region, 0.0)[lib.captured_region].sum())

    weights = {}
    for frac in (0.0, 0.25, 0.40, 0.50, 0.60, 0.80):
        extra = 0.0 if frac == 0.0 else cap_rna * frac / (1.0 - frac)
        k_mod = lib.count_region.copy()
        obs_mod = lib.obs_region.copy()
        k_mod[sink] = 0.0
        obs_mod[sink] = extra
        r = lib.replace(count_region=k_mod, obs_region=obs_mod).read()
        weights[frac] = r.weight
        if frac <= 0.40:
            assert r.weight == 1.0
            assert r.saturation == pytest.approx(base.saturation, rel=0.02)
    assert weights[0.40] >= weights[0.50] > weights[0.60] > weights[0.80] > 0.0


def test_a_heavy_outlier_with_normal_large_introns_reads_no_capture():
    """10,000 Poisson(1) background rows + 5 large-exposure normal introns (S=10_000, k=10_000) + 1 extreme exonic
    spike (S=1, k=5_170, rna=50_000): raw dLL exceeds 8,000 nats, yet the library test stands down to exact w = 0."""
    rng = np.random.default_rng(77)
    n_bg = 10_000
    k = np.r_[rng.poisson(1.0, n_bg).astype(np.float64), np.full(5, 10_000.0), 5_170.0]
    S = np.r_[np.ones(n_bg), np.full(5, 10_000.0), 1.0]
    obs = k.copy()
    obs[-1] += 50_000.0
    sig = np.r_[np.full(n_bg + 5, BIT_INTRON_POS), BIT_EXON_POS].astype(np.uint8)
    ref_id = np.arange(k.size, dtype=np.int32)
    empty = np.zeros(0, dtype=np.float64)
    reading = fit_capture_reading(
        sig,
        k,
        S,
        obs,
        np.zeros_like(k),
        empty,
        empty,
        empty,
        empty,
        ref_id=ref_id,
        boundary_conserved_share=empty,
    )
    _assert_flat(reading)
    assert reading.reason == _ONE_BACKGROUND


def test_zero_count_rows_cannot_manufacture_positive_share_evidence():
    """Zero-inflated Poisson background plus 5 extreme 1e6 spikes: ``k = 0`` rows where dispersed ``b(0) > a(0)``
    cannot contribute positive evidence to the Vuong statistic over elevated objects, so it stays <= sqrt(5) and the
    library test stands down."""
    rng = np.random.default_rng(88)
    n_bg = 4_000
    k_bg = rng.poisson(2.0, n_bg).astype(np.float64)
    k_bg[:1_200] = 0.0  # strong zero inflation so a dispersed captured component has b(0) > a(0)
    k = np.r_[k_bg, np.full(5, 1.0e6)]
    S = np.ones(k.size, dtype=np.float64)
    obs = k + np.r_[np.zeros(n_bg), np.full(5, 1.0e6)]
    sig = np.r_[np.full(n_bg, BIT_INTRON_POS), np.full(5, BIT_EXON_POS)].astype(np.uint8)
    ref_id = np.arange(k.size, dtype=np.int32)
    empty = np.zeros(0, dtype=np.float64)
    reading = fit_capture_reading(
        sig,
        k,
        S,
        obs,
        np.zeros_like(k),
        empty,
        empty,
        empty,
        empty,
        ref_id=ref_id,
        boundary_conserved_share=empty,
    )
    _assert_flat(reading)


def test_robust_capture_limits_only_the_interval_norm(monkeypatch, caplog):
    """Two supported regimes and a single conflicting interval, through the actual fitted law."""
    count = np.repeat([2.0, 10.0, 100.0], [300, 200, 1])
    # One exon per reference. Reversing the order changes every interval number.
    empty = np.empty(0)
    args = dict(
        signature=np.full(count.size, BIT_EXON_POS, dtype=np.uint8),
        ref_id=np.arange(count.size, dtype=np.int32),
        count_region=count,
        eff_region=np.full(count.size, 100.0),
        obs_region=count + 100,
        var_gdna_region=np.zeros_like(count),
        count_boundary=empty,
        eff_boundary=empty,
        obs_boundary=empty,
        var_gdna_boundary=empty,
        boundary_conserved_share=empty,
    )
    assert fit_capture_reading(**args).reason == _ONE_BACKGROUND
    with caplog.at_level(logging.INFO, logger=CE.__name__):
        robust = fit_capture_reading(**args, gate="robust")
    assert "robust capture test passed" in caplog.text
    assert robust.weight > 0
    rev = dict(args, count_region=count[::-1], obs_region=count[::-1] + 100)
    reverse = fit_capture_reading(**rev, gate="robust", n_threads=2)
    # Reference reordering changes the order of the final RNA weight sum. Each ordering
    # must reproduce its own forced-on answer exactly, as must a change of thread count.
    np.testing.assert_array_max_ulp(
        robust.efficiency_region, reverse.efficiency_region[::-1], maxulp=4
    )
    parallel = fit_capture_reading(**args, gate="robust", n_threads=2)
    np.testing.assert_array_equal(parallel.efficiency_region, robust.efficiency_region)
    assert _scalars(parallel) == _scalars(robust)
    # If the decision alone changes, the unchanged downstream reader, forced on, is the oracle.
    monkeypatch.setattr(CE, "_two_regimes", lambda *a, **kw: True)
    for inputs, observed in [(args, robust), (rev, reverse)]:
        forced = fit_capture_reading(**inputs)
        np.testing.assert_array_equal(observed.efficiency_region, forced.efficiency_region)
        assert _scalars(observed) == _scalars(forced)


def test_robust_gate_requires_one_negative_majority_and_independent_elevation():
    # 100 units of diffuse gain, one loss of 30. The raw score is 70/sqrt(1000), the capped score
    # 70/sqrt(200). Subdividing the conflict on the same interval cannot change the decision.
    def accepted(*, loss=-30.0, outside=1.0, groups=(2, 2)):
        d = np.array([1.0, loss])
        e = np.array([outside, 1.0])
        w = np.r_[100.0, np.full(10, 0.1)]
        group = np.r_[1, np.repeat(groups, 5)]
        rows = CE._IntervalRows(w, group, np.r_[0, np.ones(10, dtype=int)])
        return rows.supports_capture(d, e, 100 + loss, 4.0)

    assert accepted()
    assert not accepted(groups=[2, 3])  # two equally strong, distinct intervals
    assert not accepted(loss=30.0)  # positive spikes are never clipped
    assert not accepted(outside=0.0)  # the conflicting interval supplies all the elevation
    assert not accepted(loss=-90.0)  # the loss is still charged in full to the numerator
    assert not accepted(groups=[1, 1])  # all evidence comes from one interval


def test_interval_boundaries_and_merged_likelihood_row_lookup():
    genic = np.array([True, True, False, True, True, True, False])
    refs = np.array([0, 0, 0, 0, 1, 1, 1])
    np.testing.assert_array_equal(CE._genic_intervals(genic, refs), [1, 1, 0, 2, 3, 3, 0])
    k = np.array([0, 10, 3, 0, 10, 0, 10], float)
    s = np.array([5, 5, 8, 6, 5, 5, 9], float)
    w = np.array([1, 1, 1, 0.5, 0.25, 0.125, 1])
    inv = np.full(len(k), -1)
    counts, exposure, weight = CE._merge_rows(k, s, w, inverse=inv)
    assert len(counts) == 5 and np.all(inv >= 0)
    np.testing.assert_array_equal(counts[inv], k)
    np.testing.assert_array_equal(exposure[inv], s)
    np.testing.assert_array_equal(weight, np.bincount(inv, weights=w))


def test_vuong_linear_weight_norm_is_invariant_to_fractional_subdivision():
    """Subdividing one weight-1 spike into 25 identical weight-1/25 copies leaves ``dLL``, ``Z_vuong``, and the
    Vuong statistic over elevated objects identical to 1e-12 and stands down; 25 physical weight-1 spikes stay below
    ``sqrt(3*log W)`` while 50 physical weight-1 targets clear it."""
    rng = np.random.default_rng(99)
    n_bg = 5_000
    k_bg = rng.poisson(1.0, n_bg).astype(np.float64)
    S_bg = np.ones(n_bg, dtype=np.float64)
    w_bg = np.ones(n_bg, dtype=np.float64)

    k1 = np.r_[k_bg, 5_000.0]
    S1 = np.r_[S_bg, 10.0]
    w1 = np.r_[w_bg, 1.0]

    k25 = np.r_[k_bg, np.full(25, 5_000.0)]
    S25 = np.r_[S_bg, np.full(25, 10.0)]
    w25 = np.r_[w_bg, np.full(25, 1.0 / 25.0)]

    law1, r0_1, p0_1 = CE._fit_law(k1, S1, w1, n_threads=1)
    assert law1 is not None
    # Verify exact invariance of the library-test statistics on the same law under 25-way fractional subdivision
    phi_bg = (1.0 / law1.size) if math.isfinite(law1.size) else 0.0
    phi_c = max((1.0 / law1.shape) if math.isfinite(law1.shape) else 0.0, phi_bg)
    spread = math.exp(math.sqrt(math.log1p(phi_bg)))

    def stats(kk, SS, ww):
        l0 = CE._log_nb_rows(kk, SS, r0_1, p0_1, interp_k=True, n_threads=1)
        la = CE._log_nb_rows(kk, SS, law1.rate, phi_bg, interp_k=True, n_threads=1)
        lb = CE._log_nb_rows(kk, SS, law1.rate * law1.fold, phi_c, interp_k=True, n_threads=1)
        l1 = np.logaddexp(math.log1p(-law1.share) + la, math.log(law1.share) + lb)
        d0 = l1 - l0
        db = l1 - la
        dbe = np.where(kk > spread * law1.rate * SS, db, np.minimum(db, 0.0))
        return float(np.dot(ww, d0)), CE._vuong_z(d0, ww), CE._vuong_z(dbe, ww)

    s1, s25 = stats(k1, S1, w1), stats(k25, S25, w25)
    for a, b in zip(s1, s25):
        assert a == pytest.approx(b, rel=1e-12, abs=1e-12)
    assert not CE._two_regimes(law1, r0_1, p0_1, k1, S1, w1, 1)
    assert not CE._two_regimes(law1, r0_1, p0_1, k25, S25, w25, 1)

    # 25 physical weight-1 spikes stay below sqrt(3 * log W) (~5.06 at W=5025), whereas 50 clear it
    k_p25 = np.r_[k_bg, np.full(25, 200.0)]
    S_p25 = np.r_[S_bg, np.full(25, 0.4)]
    w_p25 = np.ones_like(k_p25)
    law_p25, r0_p25, p0_p25 = CE._fit_law(k_p25, S_p25, w_p25, n_threads=1)
    assert law_p25 is not None and not CE._two_regimes(
        law_p25, r0_p25, p0_p25, k_p25, S_p25, w_p25, 1
    )

    k_p50 = np.r_[k_bg, np.full(50, 200.0)]
    S_p50 = np.r_[S_bg, np.full(50, 0.4)]
    w_p50 = np.ones_like(k_p50)
    law_p50, r0_p50, p0_p50 = CE._fit_law(k_p50, S_p50, w_p50, n_threads=1)
    assert law_p50 is not None and CE._two_regimes(law_p50, r0_p50, p0_p50, k_p50, S_p50, w_p50, 1)


def test_readout_matches_exact_bayes_posterior_arithmetic_mean():
    """``_read`` matches ``1 + moved * max((a + k)/(a/fold + mu) - 1, 0)`` to 1e-13 for finite ``a`` and
    ``1 + moved * (fold - 1)`` for Poisson captured, staying finite at extreme dispersions."""
    from rigel.native import negbin_rows

    k = np.array([0.0, 2.0, 10.0, 50.0, 500.0, 50_000.0])
    S = np.full_like(k, 100.0)
    allowed = np.ones(k.size, dtype=bool)
    rho, share, fold = 0.01, 0.3, 40.0
    floor = float(CONSTANTS.calibration.rate_log_floor)

    for size_bg, shape in ((50.0, 0.5), (50.0, 25.0), (1e305, 1e305), (math.inf, math.inf)):
        phi_bg = 0.0 if not math.isfinite(size_bg) else 1.0 / size_bg
        spread = math.exp(math.sqrt(math.log1p(phi_bg)))
        elev = k > spread * rho * S
        law = CE._Law(rho, size_bg, share, fold, shape, 5, True)
        got = CE._read(law, k, S, allowed, n_threads=1)
        assert np.all(np.isfinite(got))
        np.testing.assert_array_equal(got[~elev], 1.0)
        ka, Sa = k[elev], S[elev]
        la = np.maximum(
            negbin_rows(ka, Sa, rho, size_bg, floor, False, 1),
            negbin_rows(ka, Sa, spread * rho, math.inf, floor, False, 1),
        )
        lb = negbin_rows(ka, Sa, rho * fold, shape, floor, False, 1)
        gain = np.maximum(lb - la, 0.0)
        moved = np.where(
            gain > 0.0,
            share * -np.expm1(-gain) / ((1.0 - share) * np.exp(-gain) + share),
            0.0,
        )
        if math.isfinite(shape):
            c_cap = (
                (shape + ka) / (shape / fold + rho * Sa)
                if shape <= 1.0
                else (1.0 + ka / shape) / (1.0 / fold + (rho * Sa) / shape)
            )
        else:
            c_cap = np.full_like(ka, fold)
        want = 1.0 + moved * np.maximum(c_cap - 1.0, 0.0)
        np.testing.assert_allclose(got[elev], want, rtol=1e-13, atol=1e-13)


def test_fit_capture_reading_is_bit_deterministic_across_thread_counts():
    """Full ``fit_capture_reading`` on a 20,000-object captured library with fractional counts produces the
    exact same bits on 1 thread and 4 threads."""
    rng = np.random.default_rng(123)
    lib = _library(123, n_genes=2_250, rate=0.01, fold=25.0, captured=0.3, size=3.0)
    # Introduce fractional deconvolved counts on regions and boundaries
    k_r = lib.count_region * rng.uniform(0.6, 1.0, lib.count_region.size)
    k_b = lib.count_boundary * rng.uniform(0.6, 1.0, lib.count_boundary.size)
    obs_r = np.maximum(lib.obs_region, k_r)
    obs_b = np.maximum(lib.obs_boundary, k_b)
    args = (
        lib.signature,
        k_r,
        lib.opp_region,
        obs_r,
        lib.var_region,
        k_b,
        lib.opp_boundary,
        obs_b,
        lib.var_boundary,
    )
    kw = dict(ref_id=lib.ref_id, boundary_conserved_share=lib.conserved_share)
    r1 = fit_capture_reading(*args, **kw, n_threads=1)
    r4 = fit_capture_reading(*args, **kw, n_threads=4)
    assert r1.weight > 0.5
    assert _scalars(r1) == _scalars(r4)
    np.testing.assert_array_equal(r1.efficiency_region, r4.efficiency_region)
    np.testing.assert_array_equal(r1.efficiency_boundary, r4.efficiency_boundary)


def test_leave_top_k_out_leverage_gate():
    """Deleting the top K in {1, 5} regions by gDNA count or by RNA count keeps uncaptured + 5 extreme spikes
    at exact w = 0, and moves a 500x captured panel by |dw| < 0.02 and |d log sat| < 0.05."""
    # (a) Uncaptured Poisson(1) + 5 extreme 1e6 spikes -> always exact w = 0
    rng = np.random.default_rng(31)
    n_bg = 3_000
    k_s = np.r_[rng.poisson(1.0, n_bg).astype(np.float64), np.full(5, 1.0e6)]
    S_s = np.ones(k_s.size, dtype=np.float64)
    obs_s = k_s + np.r_[np.zeros(n_bg), np.full(5, 1.0e6)]
    sig_s = np.r_[np.full(n_bg, BIT_INTRON_POS), np.full(5, BIT_EXON_POS)].astype(np.uint8)
    empty = np.zeros(0, dtype=np.float64)
    for drop_k in (0, 1, 5):
        keep = np.ones(k_s.size, dtype=bool)
        if drop_k:
            keep[np.argsort(k_s)[-drop_k:]] = False
        r = fit_capture_reading(
            sig_s[keep],
            k_s[keep],
            S_s[keep],
            obs_s[keep],
            np.zeros(int(keep.sum())),
            empty,
            empty,
            empty,
            empty,
            ref_id=np.arange(int(keep.sum()), dtype=np.int32),
            boundary_conserved_share=empty,
        )
        _assert_flat(r)

    # (b) 500x captured panel -> bounded weight & log-saturation leverage under top-K deletion
    lib = _library(32, n_genes=250, rate=0.005, fold=500.0, captured=0.35, rna=5000.0)
    base = lib.read()
    assert base.weight == 1.0 and base.saturation > 300.0
    rna_r = np.maximum(lib.obs_region - lib.count_region, 0.0)
    for axis_vals in (lib.count_region, rna_r):
        for K in (1, 5):
            drop = np.argsort(axis_vals)[-K:]
            k_m = lib.count_region.copy()
            S_m = lib.opp_region.copy()
            obs_m = lib.obs_region.copy()
            k_m[drop], S_m[drop], obs_m[drop] = 0.0, 0.0, 0.0
            r = lib.replace(count_region=k_m, opp_region=S_m, obs_region=obs_m).read()
            assert abs(r.weight - base.weight) < 0.02
            assert abs(math.log(r.saturation / base.saturation)) < 0.05


def test_subnormal_phi_and_nan_k_safety():
    """``_library_weights`` stays finite when masked entries hold ``NaN`` in ``k``, and ``_fit_nb_2nb`` with
    subnormal ``phi_lo = 1e-320`` routes cleanly to the exact Poisson limit without overflow."""
    exon = np.array([True, True, False, True])
    resolved = np.array([True, True, True, False])
    k = np.array([3.0, 4.0, np.nan, np.nan])
    obs = np.array([103.0, 104.0, 500.0, 500.0])
    eff = np.array([20.0, 30.0, 100.0, 100.0])
    w, vis, rna, _ = CE._library_weights(exon, resolved, k, obs, eff)
    assert w == 1.0 and vis == 1.0 and rna > 0.9

    rng = np.random.default_rng(55)
    S_p = np.full(200, 10.0)
    k_p = rng.poisson(0.5 * S_p).astype(np.float64)
    w_p = np.ones_like(k_p)
    r_sub, p_sub, ll_sub = CE._fit_nb_2nb(
        k_p, S_p, w_p, rho_init=0.5, phi_lo=1e-320, phi_hi=1e-320, n_threads=1
    )
    r_z, p_z, ll_z = CE._fit_nb_2nb(
        k_p, S_p, w_p, rho_init=0.5, phi_lo=0.0, phi_hi=0.0, n_threads=1
    )
    assert math.isfinite(r_sub) and math.isfinite(ll_sub)
    assert r_sub == r_z and ll_sub == ll_z


def test_calibrate_warns_when_capture_is_detected_on_an_unstranded_library(caplog):
    """Unstranded capture is a known limitation: ``calibrate`` logs a WARNING iff ``not strand.live`` and
    ``gdna_capture_weight > 0``; stranded capture and flat unstranded runs emit no warning."""
    import pandas as pd
    from _synthetic import make_strand_models

    from rigel.calibration import calibrate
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

    def _run(strand_frac: float, capture_on: bool):
        n_ig = 20
        n_genic = 80
        n_reg = n_ig + n_genic
        n_bnd = n_reg - 1
        reg_len = 2000
        sigs = np.array(
            [0] * n_ig + [BIT_INTRON_POS if i % 2 == 0 else BIT_EXON_POS for i in range(n_genic)],
            dtype=np.uint8,
        )
        g_cnt = np.where(sigs == BIT_EXON_POS, 200.0 if capture_on else 4.0, 4.0)
        rna_cnt = np.where(sigs == BIT_EXON_POS, 400.0, 0.0)
        c_pos = np.round(0.5 * g_cnt + strand_frac * rna_cnt).astype(np.uint32)
        c_neg = np.round(0.5 * g_cnt + (1.0 - strand_frac) * rna_cnt).astype(np.uint32)
        contained = np.column_stack([c_pos, c_neg])
        bounds = np.arange(0, (n_reg + 1) * reg_len, reg_len, dtype=np.int64)
        # Spliced junctions connecting consecutive exons certify RNA even when unstranded
        exons = np.flatnonzero(sigs == BIT_EXON_POS)
        n_sj = exons.size - 1
        sj_pos = np.full(n_sj, int(round(strand_frac * 200.0)), dtype=np.uint32)
        sj_neg = np.full(n_sj, int(round((1.0 - strand_frac) * 200.0)), dtype=np.uint32)
        sj_counts = np.column_stack([sj_pos, sj_neg])
        bnd_u = np.full((n_bnd, 2), 20 if capture_on else 1, dtype=np.uint32)
        bnd_u[:n_ig] = 1
        payload = AccumulatorPayload(
            region_bounds=bounds,
            ref_region_bound_offsets=np.array([0, n_reg + 1], dtype=np.int64),
            ref_region_offsets=np.array([0, n_reg], dtype=np.int64),
            ref_boundary_offsets=np.array([0, n_bnd], dtype=np.int64),
            ref_sj_offsets=np.array([0, n_sj], dtype=np.int64),
            region_contained_count=contained,
            region_start_count=contained.copy(),
            boundary_unspliced_count=bnd_u,
            boundary_unspliced_inv_length_sum=bnd_u.sum(axis=1) / 200.0,
            boundary_unspliced_mass=bnd_u.sum(axis=1).astype(np.float64),
            boundary_spliced_count=np.zeros((n_bnd, 2), dtype=np.uint32),
            boundary_spliced_mass=np.zeros(n_bnd, dtype=np.float64),
            sj_count=sj_counts,
            sj_inv_length_sum=np.full(n_sj, 200.0 / 200.0, dtype=np.float64),
            sj_mass=np.full(n_sj, 200.0, dtype=np.float64),
            pool_lengths=np.zeros((N_FRAGMENT_POOLS, 201), dtype=np.int64),
            deposited_lengths=np.zeros(201, dtype=np.uint32),
            deferred=DeferredFragments.empty(),
            gap_resolution=GapCensus.zeros(),
            qc=ScanQC(
                deposited=int(contained.sum() + sj_counts.sum()),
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
        sj_geom = SpliceJunctionGeometry(
            src_region=exons[:-1].astype(np.int64),
            dst_region=exons[1:].astype(np.int64),
            strand=np.ones(n_sj, dtype=np.int8),
            reach_lo=np.full(n_sj, float(reg_len), dtype=np.float64),
            reach_hi=np.full(n_sj, float(reg_len), dtype=np.float64),
        )
        pmf = np.zeros(251)
        pmf[150:251] = 1.0 / 101.0
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="rigel.calibration.calibrate"):
            res = calibrate(
                payload=payload,
                region_arrays=ra,
                strand_model=make_strand_models(strand_frac, 200),
                gdna_fl_pmf=pmf,
                rna_fl_pmf=spike_pmf(),
                config=CalibrationConfig(calib_refit_iters=2),
                sj=sj_geom,
                boundary_flags=np.zeros(n_bnd, np.uint16),
            )
        return res, [rec.getMessage() for rec in caplog.records]

    # Unstranded + capture ON -> WARNING logged
    res_uc, msgs_uc = _run(0.50, capture_on=True)
    assert res_uc.gdna_capture_weight > 0.0
    assert any("unstranded" in m and "known limitation" in m for m in msgs_uc), msgs_uc

    # Stranded + capture ON -> no warning
    res_sc, msgs_sc = _run(0.99, capture_on=True)
    assert res_sc.gdna_capture_weight > 0.0
    assert not any("unstranded" in m for m in msgs_sc), msgs_sc

    # Unstranded + capture OFF -> no warning
    res_u0, msgs_u0 = _run(0.50, capture_on=False)
    assert res_u0.gdna_capture_weight == 0.0
    assert not any("unstranded" in m for m in msgs_u0), msgs_u0


# --- Initialization invariance, sparse-background identifiability, and small-dispersion null search ----------


def _read_regions(
    k: np.ndarray,
    S: np.ndarray,
    obs: np.ndarray | None = None,
    sig: np.ndarray | None = None,
    *,
    n_threads: int = 1,
) -> CaptureReading:
    k = np.asarray(k, dtype=np.float64)
    S = np.asarray(S, dtype=np.float64)
    obs_arr = k.copy() if obs is None else np.asarray(obs, dtype=np.float64)
    sig_arr = (
        np.full(k.size, BIT_EXON_POS, dtype=np.uint8)
        if sig is None
        else np.asarray(sig, dtype=np.uint8)
    )
    empty = np.zeros(0, dtype=np.float64)
    return fit_capture_reading(
        sig_arr,
        k,
        S,
        obs_arr,
        np.zeros_like(k),
        empty,
        empty,
        empty,
        empty,
        ref_id=np.arange(k.size, dtype=np.int32),
        boundary_conserved_share=empty,
        n_threads=n_threads,
    )


@pytest.mark.parametrize(
    "counts,repeats",
    [
        pytest.param([0, 2, 40], [250, 75, 25], id="vuong"),
        pytest.param([1, 2, 5], [40, 8, 40], id="bic"),
        pytest.param([0, 6, 20], [25, 500, 25], id="elevated"),
    ],
)
def test_one_library_test_alone_keeps_the_reader_flat(counts, repeats):
    """Three histograms on equal opportunities, each failing just one part of the library test.

    In order, the likelihood gain, Vuong Z and elevated Z divided by their cutoffs are
    (1.54, 0.56, 1.16), (0.55, 1.18, 1.23) and (13.60, 2.19, 0.77). Crediting zero-count
    objects for positive evidence would lift the last 0.77 to 1.18. Eight times as many
    physical objects at the same rates clear all three tests in each case.
    """
    k = np.repeat(np.array(counts, dtype=float), repeats)
    for copies in (1, 8):
        cells = np.tile(k, copies)
        rna = np.where(cells == k.max(), 100.0, 0.0)
        reading = _read_regions(cells, np.ones_like(cells), cells + rna)
        assert reading.converged
        if copies == 1:
            _assert_flat(reading)
            assert reading.reason == _ONE_BACKGROUND
        else:
            assert reading.weight > 0.0
            assert reading.efficiency_region.max() > 1.0


def test_fractional_readout_uses_continuous_likelihoods():
    """A Poisson(0.1) background and a geometric captured law of mean 1 have closed forms
    for fractional counts. The fit's interpolation between integer log masses changes the odds."""
    law = CE._Law(0.1, math.inf, 0.25, 10.0, 1.0, 1, True)
    k = np.array([0.75, 1.5, 2.5])
    got = CE._read(law, k, np.ones_like(k), np.ones(k.size, dtype=bool))
    for count, efficiency in zip(k, got):
        background = math.exp(-0.1) * 0.1**count / math.gamma(count + 1.0)
        captured = 0.5 ** (count + 1.0)
        assert captured > background
        moved = (captured - background) / (3.0 * background + captured)
        conditional_fold = (1.0 + count) / (0.1 + 0.1)
        assert efficiency == pytest.approx(1.0 + moved * (conditional_fold - 1.0), rel=1e-12)


def test_fractional_readout_distinguishes_both_background_laws():
    """Each background wins once. All three log likelihoods curve between integer counts."""
    law = CE._Law(2.0, 2.0, 0.25, 4.0, 2.0, 1, True)
    k = np.array([8.5, 12.5])
    got = CE._read(law, k, np.ones_like(k), np.ones(k.size, dtype=bool))
    spread_mean = 2.0 * math.exp(math.sqrt(math.log1p(0.5)))

    def nb(count, mean):
        # Size two gives Gamma(k+2) / (Gamma(2) Gamma(k+1)) = k+1.
        return (count + 1) * (2 / (2 + mean)) ** 2 * (mean / (2 + mean)) ** count

    for count, efficiency in zip(k, got):
        background = nb(count, 2.0)
        poisson = math.exp(-spread_mean) * spread_mean**count / math.gamma(count + 1)
        assert (poisson > background) == (count == 8.5)
        null = max(background, poisson)
        captured = nb(count, 8.0)
        assert captured > null
        moved = (captured - null) / (3 * null + captured)
        conditional_fold = (2 + count) / (2 / 4 + 2)
        expected = 1 + moved * (conditional_fold - 1)
        assert efficiency == pytest.approx(expected, rel=1e-12)


def test_ecm_background_stays_unimodal_with_a_dispersed_captured_start():
    """The best unrestricted first background update has dispersion above one.
    Starting the captured dispersion at four leaves room for that violation."""
    k = np.array([0.0, 2.0, 40.0])
    w = np.array([250.0, 75.0, 25.0])
    law, _ = CE._run_ecm(k, np.ones_like(k), w, 1.0, 0.5, 30.0, 4.0, n_threads=1)
    assert law.converged and 0.0 < law.share < 1.0
    assert law.size == pytest.approx(1.0, abs=1e-12)


def test_ecm_captured_rate_starts_above_the_background_spread():
    """With no support for the second component the initial bound is observable before any refit."""
    k = np.ones(2)
    law, _ = CE._run_ecm(k, k, k, 1.0, 0.5, 1.1, 0.5, n_threads=1)
    assert law.share == 0.0
    edge = math.exp(math.sqrt(math.log1p(0.5)))
    assert law.captured_rate == math.nextafter(edge, math.inf)


@pytest.mark.parametrize("bad_step", ["background", "captured"])
def test_ecm_rejects_a_likelihood_decrease_in_either_step(monkeypatch, bad_step):
    """Force one legal but inferior profile proposal. Both mixture shares remain positive,
    so only the likelihood comparison can reject it. The other proposal is the current point."""
    k = np.array([1.0, 10.0])
    w = np.array([100.0, 20.0])
    opportunity = np.ones_like(k)

    def likelihood(background, captured):
        a = CE._log_nb_rows(k, opportunity, background, 0.0, interp_k=True)
        b = CE._log_nb_rows(k, opportunity, captured, 0.0, interp_k=True)
        share = CE.captured_share(a, b, w, 1)
        assert 0.0 < share < 1.0
        return float(w @ np.logaddexp(math.log1p(-share) + a, math.log(share) + b))

    rates = (0.1, 10.0) if bad_step == "background" else (1.0, 16.0)
    start = likelihood(1.0, 10.0)
    assert likelihood(*rates) < start
    proposed = []

    def propose(k, S, weights, *, rho_init, **kwargs):
        component = 0 if rho_init == 1.0 else 1
        proposed.append(component)
        return rates[component], 0.0, 0.0

    monkeypatch.setattr(CE, "_fit_nb_2nb", propose)
    law, ll = CE._run_ecm(k, opportunity, w, 1.0, 0.0, 10.0, 0.0, n_threads=1)
    assert set(proposed) == {0, 1}
    assert ll == pytest.approx(start, abs=1e-10)
    assert (law.rate, law.captured_rate) == (1.0, 10.0)


def test_initialization_is_invariant_to_ulp_shifts_weight_splitting_and_reordering():
    """Law fitting operates strictly on canonical merged rows with continuous quantile and mixture-mean starts:
    1-ULP exposure or count shifts, 512-way fractional boundary subdivision, and arbitrary row permutations leave
    every reading invariant across thread counts."""
    # 1. 1-ULP exposure shift at captured share 0.80 (100x2 + 400x20 on S = 100)
    base_c1 = None
    for n in (0, 100, 150, 151, 300, 400):
        k = np.r_[np.full(100, 2.0), np.full(400, 20.0)]
        S = np.full(500, 100.0)
        if n:
            S[-n:] = np.nextafter(100.0, 0.0)
        obs = k + np.r_[np.zeros(100), np.full(400, 1000.0)]
        r = _read_regions(k, S, obs)
        assert r.weight == 1.0 and r.reason == ""
        assert r.saturation == pytest.approx(10.0, rel=1e-3)
        assert r.anchor == pytest.approx(0.02, rel=1e-3)
        assert r.captured_share == pytest.approx(0.80, abs=1e-3)
        if base_c1 is None:
            base_c1 = r
        else:
            assert r.saturation == pytest.approx(base_c1.saturation, rel=1e-10)
            assert r.anchor == pytest.approx(base_c1.anchor, rel=1e-10)
            assert r.captured_share == pytest.approx(base_c1.captured_share, rel=1e-10)

    # 2. 1-ULP count perturbation splitting a duplicate value (1.0 -> nextafter(1.0, 2.0))
    r_dup = []
    for v in (1.0, math.nextafter(1.0, 2.0)):
        k = np.r_[np.zeros(5000), np.full(499, 1.0), [v], np.full(500, 10.0), [100.0]]
        S = np.ones_like(k)
        obs = k + np.r_[np.zeros(5500), np.full(501, 1000.0)]
        r_dup.append(_read_regions(k, S, obs))
    assert r_dup[0].weight == 1.0 and r_dup[1].weight == 1.0
    assert r_dup[0].saturation == pytest.approx(r_dup[1].saturation, rel=1e-10)
    assert r_dup[0].anchor == pytest.approx(r_dup[1].anchor, rel=1e-10)
    assert r_dup[0].captured_share == pytest.approx(r_dup[1].captured_share, rel=1e-10)

    # 3. 512-way fractional boundary subdivision: bit-for-bit identical on sparse, review, and active libraries
    k_rev = np.repeat([0.0, 1.0, 3.0], [790, 150, 60])
    res_rev = []
    for n_b in (1, 512):
        refs = np.arange(k_rev.size, dtype=np.int32)
        refs[: n_b + 1] = 0
        res_rev.append(
            fit_capture_reading(
                np.full(k_rev.size, BIT_EXON_POS, dtype=np.uint8),
                k_rev,
                np.full_like(k_rev, 100.0),
                k_rev + 100.0 * (k_rev > 2.0),
                np.zeros_like(k_rev),
                np.full(n_b, 3.0),
                np.full(n_b, 100.0),
                np.full(n_b, 3.0),
                np.zeros(n_b),
                ref_id=refs,
                boundary_conserved_share=np.full(n_b, 100.0 / n_b),
            )
        )
    assert res_rev[0].weight == 1.0 and res_rev[0].saturation == pytest.approx(14.45, rel=0.02)
    assert _scalars(res_rev[0]) == _scalars(res_rev[1])
    np.testing.assert_array_equal(res_rev[0].efficiency_region, res_rev[1].efficiency_region)

    rng = np.random.default_rng(701)
    for k_bg_arr, expect_active in (
        (np.zeros(1000), False),
        (rng.poisson(0.3, 1000).astype(np.float64), True),
    ):
        res_split = []
        for n_b in (1, 512):
            k_r = np.r_[k_bg_arr, np.full(100, 20.0)]
            S_r = np.ones_like(k_r)
            obs_r = k_r + np.r_[np.zeros(1000), np.full(100, 1000.0)]
            sig = np.r_[np.full(1000, BIT_INTRON_POS), np.full(100, BIT_EXON_POS)].astype(np.uint8)
            ref_id = np.arange(k_r.size, dtype=np.int32)
            ref_id[: n_b + 1] = 0
            k_b = np.full(n_b, 20.0)
            S_b = np.full(n_b, 1.0)
            res_split.append(
                fit_capture_reading(
                    sig,
                    k_r,
                    S_r,
                    obs_r,
                    np.zeros_like(k_r),
                    k_b,
                    S_b,
                    k_b,
                    np.zeros_like(k_b),
                    ref_id=ref_id,
                    boundary_conserved_share=np.full(n_b, 1.0 / n_b),
                )
            )
        if expect_active:
            assert res_split[0].weight == 1.0 and res_split[0].saturation > 40.0
        else:
            _assert_flat(res_split[0])
        assert _scalars(res_split[0]) == _scalars(res_split[1])
        np.testing.assert_array_equal(
            res_split[0].efficiency_region, res_split[1].efficiency_region
        )

    # 4. Permutations preserve the fitted law exactly and the final reductions to roundoff.
    k_p = np.r_[rng.poisson(1.5, 400).astype(float), rng.poisson(40.0, 200).astype(float)]
    k_p *= rng.uniform(0.5, 1.0, k_p.size)
    S_p = rng.uniform(10.0, 500.0, k_p.size)
    obs_p = k_p + rng.uniform(0.0, 5000.0, k_p.size)
    sig_p = np.where(np.arange(k_p.size) >= 400, BIT_EXON_POS, BIT_INTRON_POS).astype(np.uint8)
    base_p = _read_regions(k_p, S_p, obs_p, sig_p, n_threads=1)
    assert base_p.weight > 0.5
    for seed, nt in ((11, 1), (12, 4), (13, 4)):
        perm = np.random.default_rng(seed).permutation(k_p.size)
        rp = _read_regions(k_p[perm], S_p[perm], obs_p[perm], sig_p[perm], n_threads=nt)
        inv = np.argsort(perm)
        got, want = _scalars(rp), _scalars(base_p)
        for summed in ("rna_share", "visibility_weight", "weight", "saturation"):
            assert got.pop(summed) == pytest.approx(want.pop(summed), rel=1e-13)
        assert got == want
        np.testing.assert_allclose(rp.efficiency_region[inv], base_p.efficiency_region, rtol=1e-13)


def test_zero_background_hurdle_declines_without_collapse_and_positive_bg_recovers():
    """A zero-background hurdle (``wk_bg < 0.5``) has no identifiable multiplicative fold and declines cleanly
    without a ``10^18`` collapse or overflow; ``_fit_nb_2nb`` is continuous at ``wk == 0``; and adding even one
    genuine background fragment recovers the finite physical fold."""
    # _fit_nb_2nb continuity at wk == 0 -> returns rate_log_floor rather than freezing at rho_init
    k_z = np.zeros(100, dtype=np.float64)
    S_z = np.ones(100, dtype=np.float64)
    w_z = np.ones(100, dtype=np.float64)
    r_z, p_z, ll_z = CE._fit_nb_2nb(k_z, S_z, w_z, rho_init=0.5, phi_lo=0.0, phi_hi=1.0)
    assert r_z == float(CONSTANTS.calibration.rate_log_floor) and p_z == 0.0 and math.isfinite(ll_z)

    # All zero-background hurdle cases decline cleanly with anchor == 0 and no 1e18 blowup
    for k_hi in (2.0, 3.0, 10.0, 10.219912785513307, 10.219912785513309, 11.0, 200.0, 1.0e20):
        k = np.r_[np.zeros(1000), np.full(100, k_hi)]
        S = np.ones_like(k)
        obs = k + np.r_[np.zeros(1000), np.full(100, 1000.0)]
        r = _read_regions(k, S, obs)
        _assert_flat(r)
        assert r.anchor == 0.0
        assert r.reason == "no measurable uncaptured background gDNA"

    # Genuine positive background counts (even 1 fragment in 1000 regions) recover finite physical scale
    for n_bg1 in (1, 5, 20):
        k = np.r_[np.zeros(1000 - n_bg1), np.ones(n_bg1), np.full(100, 10.0)]
        S = np.ones_like(k)
        obs = k + np.r_[np.zeros(1000), np.full(100, 1000.0)]
        r = _read_regions(k, S, obs)
        assert r.weight == 1.0 and r.reason == ""
        assert r.anchor == pytest.approx(n_bg1 / 1000.0, rel=0.1)
        assert r.saturation == pytest.approx(10.0 / r.anchor, rel=0.15)


def test_small_dispersion_null_search_and_scan_step_wiring(monkeypatch):
    """Adaptive Fisher-scale bracketing plus the exact Jensen MoM probe locates small positive dispersions
    ``phi in (0, 1e-4)`` so high-mean NB nulls stand down, and ``capture_background_scan_step`` directly controls
    the dispersion scan grid."""
    phi_max = math.exp(float(CONSTANTS.landscape.capture_background_max_log_dispersion))

    # 1. High-mean NB(100_000, 0.5) null (true phi = 1e-5) -> H0 beats Poisson by >350 nats and stands down
    rng = np.random.default_rng(1)
    k = rng.negative_binomial(100_000, 0.5, 2000).astype(np.float64)
    S = np.ones_like(k)
    w = np.ones_like(k)
    _, phi_h0, ll_h0 = CE._fit_nb_2nb(k, S, w, rho_init=float(k.mean()), phi_lo=0.0, phi_hi=phi_max)
    assert 5e-6 < phi_h0 < 2e-5 and ll_h0 > -15_102.0
    reading = _read_regions(k, S, k + 1.0e6)
    _assert_flat(reading)
    assert reading.reason == _ONE_BACKGROUND
    assert 5e4 < reading.background_size < 2e5

    # 2. Ultra-small dispersion (phi = 1e-8) and adversarial skewed small-phi null also stand down
    k8 = rng.negative_binomial(10**8, 0.5, 500).astype(np.float64)
    r8 = _read_regions(k8, np.ones_like(k8), k8 + 1.0e9)
    _assert_flat(r8)
    assert r8.reason == _ONE_BACKGROUND
    assert 5e7 < r8.background_size < 2e8

    k_sk = np.r_[k[:500], 1.0e9]
    S_sk = np.r_[S[:500], 1.0e4]
    r_sk = _read_regions(k_sk, S_sk, k_sk + 1.0e6)
    _assert_flat(r_sk)
    assert r_sk.reason == _ONE_BACKGROUND

    # 3. CONSTANTS.landscape.capture_background_scan_step directly controls _fit_nb_2nb's scan grid density
    calls = []
    orig_prof = CE.negbin_profile

    def spy_prof(*args, **kwargs):
        calls.append(args[5])
        return orig_prof(*args, **kwargs)

    monkeypatch.setattr(CE, "negbin_profile", spy_prof)
    _, _, ll_coarse = CE._fit_nb_2nb(k, S, w, rho_init=float(k.mean()), phi_lo=0.0, phi_hi=phi_max)
    n_coarse = len(calls)

    calls.clear()
    monkeypatch.setattr(
        CE, "CONSTANTS", replaced(CONSTANTS, "landscape.capture_background_scan_step", 0.25)
    )
    _, _, ll_fine = CE._fit_nb_2nb(k, S, w, rho_init=float(k.mean()), phi_lo=0.0, phi_hi=phi_max)
    n_fine = len(calls)
    assert n_fine > 2 * n_coarse
    assert ll_fine >= ll_coarse - 1e-9


def _tie_reading(counts, repeats, middle_exposure: float = 1.0) -> CaptureReading:
    k = np.repeat(np.asarray(counts, dtype=np.float64), repeats)
    exposure = np.repeat([1.0, middle_exposure, 1.0], repeats)
    return _read_regions(k, exposure, k + 10.0)


def test_capture_at_a_pooled_rate_tie():
    """A tied group straddling the pooled rate must not switch the fit between basins under a 1-ULP exposure shift."""
    args = ([1.0, 50.0, 100.0], [5000, 9900, 4900])
    a = _tie_reading(*args)
    b = _tie_reading(*args, middle_exposure=math.nextafter(1.0, 0.0))
    assert a.converged and b.converged
    assert a.weight > 0.0 and b.weight > 0.0
    assert a.saturation == pytest.approx(b.saturation, rel=1e-6)
    np.testing.assert_allclose(a.efficiency_region, b.efficiency_region, rtol=1e-6)


def test_capture_at_an_upper_start_tie():
    """A tied group straddling the upper start's 1-nat boundary must not jump under a 1-ULP count shift."""
    mid = 5.0 * math.e
    a, b = [
        _tie_reading([5.0, y, 150.0], [1000, 500, 50]) for y in (mid, math.nextafter(mid, math.inf))
    ]
    assert a.converged and b.converged
    assert a.weight > 0.0 and b.weight > 0.0
    assert a.saturation == pytest.approx(b.saturation, rel=1e-6)
    np.testing.assert_allclose(a.efficiency_region, b.efficiency_region, rtol=1e-6)


@pytest.mark.parametrize(
    "counts,exposures,repeats",
    [
        ([10, 29, 2900, 116], [1, 1, 100, 1], [30, 2, 1, 30]),
        ([1, 20, 200, 160], [1, 1, 10, 1], [40, 200, 200, 30]),
        ([1, 20, 200, 80], [1, 1, 10, 1], [75, 500, 50, 1000]),
    ],
)
def test_equal_rates_with_different_opportunities(counts, exposures, repeats):
    """Changing the rate ordering by one exposure ULP must not choose a new component."""
    k = np.repeat(np.asarray(counts, dtype=np.float64), repeats)
    S = np.repeat(np.asarray(exposures, dtype=np.float64), repeats)
    tie = _read_regions(k, S, k + 10.0)
    assert tie.converged and tie.weight > 0.0
    for towards in (0.0, math.inf):
        moved = S.copy()
        changed = k == counts[2]
        moved[changed] = np.nextafter(S[changed], towards)
        current = _read_regions(k, moved, k + 10.0)
        assert current.converged and current.weight > 0.0
        assert current.saturation == pytest.approx(tie.saturation, rel=1e-4)
        np.testing.assert_allclose(current.efficiency_region, tie.efficiency_region, rtol=1e-4)


def test_unequal_exposures_with_a_single_sparse_tie():
    """A single representable step once changed neutral to over 4,700-fold enrichment."""
    reps = [501, 1, 1, 500]
    k = np.repeat(np.array([0.0, 1.0, 2.0, 30.0]), reps)
    for x in (math.nextafter(2.0, 0.0), 2.0, math.nextafter(2.0, math.inf)):
        S = np.repeat([1.0, 1.0, x, 1.0], reps)
        rd = _read_regions(k, S, k + 10.0)
        assert rd.converged and rd.weight == 0.0 and rd.saturation == 1.0
        np.testing.assert_array_equal(rd.efficiency_region, 1.0)


@pytest.mark.parametrize("descending", [False, True])
@pytest.mark.parametrize("exposure_mass", [False, True])
def test_soft_half_obeys_mass_and_order(descending, exposure_mass):
    """Check the ordinary, tied, interior and clipped cases around the crossing."""
    span = math.sqrt(np.finfo(float).eps)
    for n in (1, 2, 3, 4, 17, 101):
        for width in (0.0, 0.15, 1.0, 2.0, 10.0, 1e8):
            rates = np.exp(np.linspace(-width * span, width * span, n))
            weights = np.geomspace(0.1, 1.0, n)
            sizes = np.geomspace(0.05, 100.0, n)
            order = np.argsort(rates, kind="stable")
            if descending:
                order = order[::-1]
            idx, assigned = CE._half_rows(order, rates, weights, sizes if exposure_mass else None)
            mass = sizes if exposure_mass else np.ones(n)
            assert assigned @ mass[idx] == pytest.approx(0.5 * (weights @ mass), rel=1e-13)
            fractions = assigned / weights[idx]
            assert np.all(np.diff(fractions) <= 1e-14)
            assert np.all((0.0 <= fractions) & (fractions <= 1.0))


def test_sparse_lower_half_fragment_crossing_is_continuous():
    """The initializer should vary continuously across half a fragment of tapered support."""
    ks = [1.397703574056145, 1.3977035740561454, 1.3977035740561456]
    for k in ks:
        counts = np.repeat([0.0, k, 10.0], [20, 1, 20])
        rd = _read_regions(counts, np.ones_like(counts), counts + 10.0)
        assert rd.converged and rd.weight == 0.0 and rd.saturation == 1.0
        np.testing.assert_array_equal(rd.efficiency_region, 1.0)


@pytest.mark.parametrize(
    ("values", "weights", "expected"),
    [
        # A positive middle mass is decisive even when 1 + mass rounds to 1.
        ([2, 3, 4], [1.0, 1e-16, 1.0], 3),
        ([2, 3, 4], [1.0, 1e-16, math.nextafter(1.0, math.inf)], 4),
        # In a genuine tie, return the lower value.
        ([2, 2, 2, 4, 4, 4], [0.3] * 6, 2),
    ],
)
def test_weighted_median_resolves_rounding_at_half(values, weights, expected):
    v = np.asarray(values, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    for seed in range(10):
        order = np.random.default_rng(seed).permutation(v.size)
        assert CE._weighted_median(v[order], w[order]) == expected


def test_weighted_median_saturation_is_invariant_to_exon_permutation():
    """The same raw median must win every permutation of this nearly balanced exon fixture."""
    rng = np.random.default_rng(314)
    k = np.repeat([1.0, 20.0, 200.0], [200, 100, 100])
    S = np.ones_like(k)
    obs = k.copy()
    obs[-200:] += 1.0
    obs[-200:-100] += rng.integers(1, 10, 100)
    obs[-100:] += rng.integers(0, 4, 100)
    obs[-1] = 519.9878223511462
    reference = _read_regions(k, S, obs)
    assert reference.converged and reference.weight > 0.0
    for _ in range(100):
        order = rng.permutation(np.arange(k.size))
        candidate = _read_regions(k[order], S, obs[order])
        np.testing.assert_array_equal(
            reference.efficiency_region[order], candidate.efficiency_region
        )
        assert reference.weight == candidate.weight
        assert reference.anchor == candidate.anchor
        assert reference.saturation == candidate.saturation


# --- Ground-truth generative coverage: composite background, boundary weights, heterogeneous & bimodal capture ---


def test_composite_background_ceiling_protects_dispersed_tail_and_spread_edge():
    """Both halves of the background ceiling do distinct statistical work on dispersed libraries:
    (a) the fitted negative binomial keeps genuine upper-tail uncaptured introns (3x the background mean under
        size 2) near 1 rather than collapsing to the super-exponential Poisson tail and reading ~3x;
    (b) the spread-edge Poisson prevents a spurious jump on an uncaptured intron sitting just past the background's
        one-sigma spread boundary."""
    # (a) Dispersed upper tail: mu = 100, size = 2, fold = 15 -> 3x background mean (k = 300) is a genuine
    # ~97th-percentile NB(100, 2) draw where NB(300; 100, 2) stays competitive with NB(300; 1500, 2).
    lib_tail = _library(
        41,
        n_genes=300,
        rate=0.05,
        fold=15.0,
        captured=0.30,
        size=2.0,
        captured_scatter=True,
        rna=50_000.0,
    )
    probe_tail = int(np.flatnonzero(lib_tail.intron)[0])
    k_tail = lib_tail.count_region.copy()
    obs_tail = lib_tail.obs_region.copy()
    k_tail[probe_tail] = 3.0 * 0.05 * lib_tail.opp_region[probe_tail]
    obs_tail[probe_tail] = k_tail[probe_tail]
    r_tail = lib_tail.replace(count_region=k_tail, obs_region=obs_tail).read()
    assert r_tail.weight == 1.0 and r_tail.anchor == pytest.approx(0.05, rel=0.1)
    assert r_tail.efficiency_region[probe_tail] < 1.5
    assert np.mean(r_tail.efficiency_region[lib_tail.intron] == 1.0) > 0.96

    # (b) Spread edge: mu = 100, size = 2, fold = 5 -> an uncaptured intron just past exp(sigma) * mu
    # (~1.05x the spread boundary) sits within one Poisson SD of the spread edge and reads exactly 1.
    lib_edge = _library(
        42,
        n_genes=300,
        rate=0.05,
        fold=5.0,
        captured=0.35,
        size=2.0,
        captured_scatter=True,
        rna=50_000.0,
    )
    probe_edge = int(np.flatnonzero(lib_edge.intron)[0])
    spread_true = math.exp(math.sqrt(math.log1p(0.5)))
    k_edge = lib_edge.count_region.copy()
    obs_edge = lib_edge.obs_region.copy()
    k_edge[probe_edge] = round(1.05 * spread_true * 0.05 * lib_edge.opp_region[probe_edge])
    obs_edge[probe_edge] = k_edge[probe_edge]
    r_edge = lib_edge.replace(count_region=k_edge, obs_region=obs_edge).read()
    assert r_edge.weight == 1.0 and r_edge.anchor == pytest.approx(0.05, rel=0.1)
    assert r_edge.efficiency_region[probe_edge] == 1.0
    assert np.mean(r_edge.efficiency_region[lib_edge.intron] == 1.0) > 0.91


def test_boundary_conserved_share_weights_law_training():
    """Each boundary trains the law at its conserved share of crossing opportunity (strictly below 1), so the
    fitted captured share matches the conserved-weighted captured fraction rather than the unweighted object share."""
    lib = _capture_library(seed=43, n_genes=200, rate=0.01, fold=30.0, captured=0.30)
    frac = 0.10
    weighted = lib.replace(conserved_share=frac * lib.opp_boundary)
    reading = weighted.read()
    assert reading.weight == 1.0
    assert reading.anchor == pytest.approx(0.01, rel=0.05)
    assert reading.saturation == pytest.approx(30.0, rel=0.05)

    n_cap_r = float(lib.captured_region.sum())
    n_cap_b = float(lib.captured_boundary.sum())
    n_r = float(lib.captured_region.size)
    n_b = float(lib.captured_boundary.size)
    expected_share = (n_cap_r + frac * n_cap_b) / (n_r + frac * n_b)
    unweighted_share = (n_cap_r + n_cap_b) / (n_r + n_b)
    assert abs(unweighted_share - expected_share) > 0.05
    assert reading.captured_share == pytest.approx(expected_share, abs=0.015)


def test_heterogeneous_gene_capture_efficiencies_track_each_genes_fold():
    """With positive gene-level log-efficiency variance (Var(log f_g) > 0), each captured exon reads near its own
    gene's true fold, the captured regime carries finite dispersion, and saturation tracks the RNA-weighted median."""
    rng = np.random.default_rng(44)
    n_genes = 250
    rate = 0.01
    lib = _library(44, n_genes=n_genes, rate=rate, fold=1.0, captured=0.35, rna=5000.0)
    gene_fold = np.exp(rng.normal(math.log(25.0), 0.7, n_genes))
    region_fold = np.where(lib.captured_region, gene_fold[lib.ref_id], 1.0)
    lo, hi = lib.boundaries()
    boundary_fold = np.where(
        lib.captured_boundary,
        np.maximum(region_fold[lo], region_fold[hi]),
        1.0,
    )
    count_r = rng.poisson(rate * lib.opp_region * region_fold).astype(np.float64)
    count_b = rng.poisson(rate * lib.opp_boundary * boundary_fold).astype(np.float64)
    rna_r = np.where(lib.captured_region, 5000.0, 0.0)
    het = lib.replace(
        count_region=count_r,
        obs_region=count_r + rna_r,
        count_boundary=count_b,
        obs_boundary=count_b.copy(),
    )
    reading = het.read()
    assert reading.converged and reading.weight == 1.0
    assert reading.anchor == pytest.approx(rate, rel=0.05)
    assert reading.captured_size < 10.0

    cap = lib.captured_region
    got = reading.efficiency_region[cap]
    truth = region_fold[cap]
    assert np.median(np.abs(np.log(got / truth))) < 0.15
    assert np.corrcoef(np.log(got), np.log(truth))[0, 1] > 0.95
    assert reading.saturation == pytest.approx(float(np.median(truth)), rel=0.15)
    assert np.mean(reading.efficiency_region[~cap] == 1.0) > 0.99


def test_two_distinct_capture_levels_read_near_their_own_folds():
    """A library mixing two distinct capture levels (6x and 80x) reads each group near its own true fold rather
    than collapsing both groups to a single pooled factor."""
    rng = np.random.default_rng(45)
    n_genes = 300
    rate = 0.01
    lib = _library(45, n_genes=n_genes, rate=rate, fold=1.0, captured=0.0, rna=0.0)
    tier = np.zeros(n_genes, dtype=np.int8)
    tier[:45] = 1  # 15% of genes at 6x
    tier[45:90] = 2  # 15% of genes at 80x
    low_cap = lib.exon & (tier[lib.ref_id] == 1)
    high_cap = lib.exon & (tier[lib.ref_id] == 2)
    region_fold = np.where(high_cap, 80.0, np.where(low_cap, 6.0, 1.0))
    lo, hi = lib.boundaries()
    boundary_fold = np.maximum(region_fold[lo], region_fold[hi])
    count_r = rng.poisson(rate * lib.opp_region * region_fold).astype(np.float64)
    count_b = rng.poisson(rate * lib.opp_boundary * boundary_fold).astype(np.float64)
    rna_r = np.where(low_cap | high_cap, 5000.0, 0.0)
    reading = lib.replace(
        count_region=count_r,
        obs_region=count_r + rna_r,
        count_boundary=count_b,
        obs_boundary=count_b.copy(),
    ).read()
    assert reading.converged and reading.weight == 1.0
    assert reading.anchor == pytest.approx(rate, rel=0.05)
    c_low = reading.efficiency_region[low_cap]
    c_high = reading.efficiency_region[high_cap]
    assert np.median(c_low) == pytest.approx(6.0, rel=0.15)
    assert np.median(c_high) == pytest.approx(80.0, rel=0.15)
    assert np.percentile(c_low, 95) < np.percentile(c_high, 5)
    assert np.mean(reading.efficiency_region[~(low_cap | high_cap)] == 1.0) > 0.99


def test_ultra_deep_counts_near_ten_million_stay_accurate():
    """Full library reading with captured exon gDNA counts near 10^7 stays finite, warning-free, and accurate."""
    lib = _library(
        46,
        n_genes=100,
        rate=100.0,
        fold=30.0,
        captured=0.30,
        exon_opp=3_000.0,
        intron_opp=2_000.0,
        boundary_opp=200.0,
        rna=1.0e7,
    )
    assert float(lib.count_region[lib.captured_region].max()) > 8.0e6
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        reading = lib.read()
    assert reading.converged and reading.weight == 1.0
    assert reading.anchor == pytest.approx(100.0, rel=0.02)
    assert reading.saturation == pytest.approx(30.0, rel=0.02)
    assert np.all(np.isfinite(reading.efficiency_region))
    assert np.all(np.isfinite(reading.efficiency_boundary))
    np.testing.assert_allclose(reading.efficiency_region[lib.captured_region], 30.0, rtol=0.02)
    assert np.mean(reading.efficiency_region[~lib.captured_region] == 1.0) > 0.99
