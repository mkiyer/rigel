"""gDNA's density on each reference, for the loci that span several (layer 7, assemble).

The locus EM gives each locus one gDNA rate. Multimappers can join references that hold very different numbers of copies
into one locus: a cell holds hundreds or thousands of mitochondrial genomes, and their nuclear copies tie ``chrM`` to
the chromosomes. At one rate the locus then underprices gDNA on the reference with more copies, and calls it RNA.

Each reference ``r`` therefore gets a scale ``s_r``, its uncaptured gDNA density over that of the genome at large.
Calibration counted ``K_r`` gDNA fragments over the opportunity ``W_r`` (its objects' conserved lengths at their capture
efficiencies), and the references are one Gamma-Poisson family::

    K_r | s_r  ~  Poisson(s_r · ρ · W_r),     s_r  ~  Gamma(α, α),     ρ = Σ K_r / Σ W_r

``α`` is the maximum of the negative binomial marginal likelihood, and the scale is the posterior mean
``(K_r + α) / (ρ W_r + α)`` over the opportunity-weighted median of those means, so that half of the genome's opportunity
lies at or below 1 and half at or above, however much one small contig holds. A reference without opportunity keeps 1.

Every scale is exactly 1, and nothing changes, where fewer than two references have opportunity, or where the counts
differ by no more than Poisson noise explains (``α = ∞``). Equal true densities do not ensure that: the noise of the
counts alone can favour a finite ``α``, and the scales then lie close to 1.

The scales multiply gDNA's efficiencies in its place weights (``GdnaPlaceWeights``) and in its length
(``assemble_priors``) alike. A scale that is common to a locus cancels between the two, and RNA's weights, the
transcripts' lengths and the intergenic rate do not read them.

An index that declares several reference groups (``rigel index --ref-groups``) fits each group's references as a family
of their own, so that a genome the library holds little of, or nothing, moves no scale of another. What the groups
themselves differ by is their background rate. :func:`with_group_weights` multiplies it in where a locus that joins groups
needs it.

Gate: ``tests/calibration/test_local_gdna.py``, ``tests/test_ref_groups.py``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from scipy.optimize import minimize_scalar

from ..config import CONSTANTS
from .gdna_density import log_negbinom
from .region_arrays import boundary_region_indices

if TYPE_CHECKING:
    from .region_arrays import RegionArrays
    from .result import CalibrationResult

__all__ = [
    "ReferenceGdnaScales",
    "fit_reference_gdna_scales",
    "scaled_gdna_calibration",
    "with_group_weights",
]


@dataclass(frozen=True, slots=True)
class ReferenceGdnaScales:
    """gDNA's density on each reference over that of the genome at large.

    ``s_ref`` holds one positive finite scale per reference, ``s_region`` and ``s_boundary`` the same on the regions and
    the contiguous boundaries. ``alpha`` is the fitted negative binomial size, ``inf`` where the references do not
    differ beyond Poisson noise, and of several groups' the smallest. ``n_live`` counts the references with opportunity.
    ``active`` is False where every scale is exactly 1.
    """

    s_ref: np.ndarray
    s_region: np.ndarray
    s_boundary: np.ndarray
    alpha: float
    n_live: int
    active: bool


def _fit_nb_dispersion(y: np.ndarray, mu: np.ndarray) -> float:
    """The ``alpha`` that maximises the likelihood of ``y ~ NegBinom(mean mu, size alpha)``, or ``inf`` where the Poisson
    fits no worse than any finite one, or fewer than two counts are informative."""
    y = np.asarray(y, dtype=np.float64)
    mu = np.asarray(mu, dtype=np.float64)
    live = np.isfinite(y) & np.isfinite(mu) & (y >= 0.0) & (mu > 0.0)
    y, mu = y[live], mu[live]
    c = CONSTANTS.calibration
    total = float(y.sum())
    if y.size < 2 or total <= float(c.mass_floor):
        return math.inf

    ll_poisson = float(log_negbinom(y, mu, math.inf).sum())

    def neg_ll(log_alpha: float) -> float:
        val = float(log_negbinom(y, mu, math.exp(log_alpha)).sum())
        return -val if math.isfinite(val) else math.inf

    # octaves from 1/total to total: past either end the likelihood is at its limit, the Poisson above
    span = int(math.ceil(math.log2(max(total, 2.0)))) + 1
    grid = np.arange(-span, span + 1, dtype=np.float64) * math.log(2.0)
    vals = np.array([neg_ll(float(g)) for g in grid], dtype=np.float64)
    best = int(np.argmin(vals))
    opt = minimize_scalar(
        neg_ll,
        bounds=(float(grid[max(best - 1, 0)]), float(grid[min(best + 1, grid.size - 1)])),
        method="bounded",
        options={"xatol": float(c.background_peak_tolerance)},
    )
    best_ll = -float(opt.fun)
    if not math.isfinite(best_ll) or best_ll <= ll_poisson + float(c.background_fit_tolerance):
        return math.inf
    return float(math.exp(float(opt.x)))


def _weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    """The weighted median of ``values`` under strictly positive ``weights``."""
    order = np.argsort(values, kind="mergesort")
    cum = np.cumsum(weights[order])
    at = int(np.searchsorted(cum, 0.5 * float(cum[-1]), side="left"))
    return float(values[order][min(at, values.size - 1)])


def _on_objects(
    s_ref: np.ndarray, region_arrays: "RegionArrays", alpha: float, n_live: int
) -> ReferenceGdnaScales:
    """The references' scales on the regions and the boundaries too."""
    ref_of_region = np.asarray(region_arrays.ref_id, dtype=np.int64)
    left_region, _ = boundary_region_indices(ref_of_region)
    return ReferenceGdnaScales(
        s_ref=s_ref,
        s_region=s_ref[ref_of_region],
        s_boundary=s_ref[ref_of_region[left_region]],
        alpha=alpha,
        n_live=n_live,
        active=bool(np.any(s_ref != 1.0)),
    )


def with_group_weights(
    scales: ReferenceGdnaScales, ref_weight: np.ndarray, region_arrays: "RegionArrays"
) -> ReferenceGdnaScales:
    """``scales`` times each reference's ``ref_weight``, its group's gDNA rate over the highest group's. In a group without
    gDNA the weight is 0, and its sequence then takes no part in a locus's gDNA length."""
    return _on_objects(
        scales.s_ref * np.asarray(ref_weight, dtype=np.float64),
        region_arrays,
        scales.alpha,
        scales.n_live,
    )


def fit_reference_gdna_scales(
    calibration: "CalibrationResult",
    region_arrays: "RegionArrays",
    ref_group_ids: np.ndarray | None = None,
) -> ReferenceGdnaScales:
    """Fit gDNA's density scale on each reference from calibration's conserved gDNA counts and opportunities, among the
    references of each group of ``ref_group_ids`` (``None``: one group)."""
    n_refs = int(region_arrays.n_refs)
    ref_of_region = np.asarray(region_arrays.ref_id, dtype=np.int64)
    left_region, _ = boundary_region_indices(ref_of_region)
    ref_of_boundary = ref_of_region[left_region]

    def by_reference(region, boundary) -> np.ndarray:
        return np.bincount(ref_of_region, weights=region, minlength=n_refs) + np.bincount(
            ref_of_boundary, weights=boundary, minlength=n_refs
        )

    def column(name: str) -> np.ndarray:
        return np.asarray(getattr(calibration, name), dtype=np.float64)

    k_ref = by_reference(
        column("count_gdna_region"),
        column("count_gdna_boundary") * column("boundary_mass_per_crossing"),
    )
    w_ref = by_reference(
        column("gdna_region_eff_len") * column("gdna_capture_efficiency_region"),
        column("gdna_boundary_conserved_len") * column("gdna_capture_efficiency_boundary"),
    )

    c = CONSTANTS.calibration
    has_opportunity = np.isfinite(w_ref) & (w_ref > float(c.opportunity_floor))
    group = np.zeros(n_refs, dtype=np.int64) if ref_group_ids is None else np.asarray(ref_group_ids)
    s_ref = np.ones(n_refs, dtype=np.float64)
    alpha = math.inf
    for g in np.unique(group):
        live = np.flatnonzero(has_opportunity & (group == g))
        k, w = np.maximum(k_ref[live], 0.0), w_ref[live]
        if live.size < 2 or float(k.sum()) <= float(c.mass_floor):
            continue
        mu = float(k.sum()) / float(w.sum()) * w
        size = _fit_nb_dispersion(k, mu)
        if math.isfinite(size):
            mean = (k + size) / (mu + size)
            s_ref[live] = mean / _weighted_median(mean, w)
            alpha = min(alpha, size)
    return _on_objects(s_ref, region_arrays, alpha, int(has_opportunity.sum()))


class _ScaledGdnaCalibration:
    """A read-only view of a ``CalibrationResult`` whose gDNA efficiencies are multiplied by the references' scales."""

    __slots__ = (
        "_base",
        "gdna_capture_efficiency_region",
        "gdna_capture_efficiency_boundary",
    )

    def __init__(
        self,
        base: "CalibrationResult",
        eff_region: np.ndarray,
        eff_boundary: np.ndarray,
    ) -> None:
        self._base = base
        self.gdna_capture_efficiency_region = eff_region
        self.gdna_capture_efficiency_boundary = eff_boundary

    def __getattr__(self, name: str):
        return getattr(self._base, name)


def scaled_gdna_calibration(
    calibration: "CalibrationResult", scales: ReferenceGdnaScales
) -> "CalibrationResult":
    """``calibration`` itself where no scale is active, else a view of it with gDNA's efficiencies times ``scales``."""
    if not scales.active:
        return calibration
    c_region = np.asarray(calibration.gdna_capture_efficiency_region, dtype=np.float64)
    c_boundary = np.asarray(calibration.gdna_capture_efficiency_boundary, dtype=np.float64)
    return _ScaledGdnaCalibration(  # type: ignore[return-value]
        calibration, c_region * scales.s_region, c_boundary * scales.s_boundary
    )
