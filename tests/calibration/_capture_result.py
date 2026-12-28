"""A calibration result whose capture efficiencies are stated outright, for the tests of what reads them: the
transcripts' lengths, the junction cap, RNA's response to capture and gDNA's weight at a place."""

from __future__ import annotations

import numpy as np
from _synthetic import normal_pmf

from rigel.calibration.effective_length import contained_eff_length
from rigel.calibration.region_arrays import RegionArrays, boundary_region_indices
from rigel.calibration.result import CalibrationResult

PMF = normal_pmf()
MU = float(np.dot(np.arange(PMF.shape[0]), PMF))


def flank_mean(ra: RegionArrays, c) -> np.ndarray:
    """A boundary's efficiency on a field where capture adds over bases and both flanks are longer than a fragment: its
    crossing fragments lie half on each side, so it reads its two flanks' mean."""
    lo, hi = boundary_region_indices(np.asarray(ra.ref_id))
    c = np.asarray(c, dtype=np.float64)
    return 0.5 * (c[lo] + c[hi])


def capture_result(
    ra: RegionArrays,
    efficiency,
    bulk: float | None,
    boundary=None,
    saturation: float = 1.0,
    rna_region=None,
    sj_mass=None,
    *,
    weight: float | None = None,
    resolved: np.ndarray | None = None,
    boundaries_raised: float = 1.0,
    readings_trusted: float = 1.0,
    strand_information: float = 1.0,
) -> CalibrationResult:
    """A result whose capture efficiencies are stated outright (a region's, and a boundary's, its flanks' mean unless
    given), with counts that carry nothing unless given (``rna_region``, each region's unspliced RNA; ``sj_mass``, each
    junction's conserved spliced mass, on the sj axis); the supports are the geometry the ruler reads to find an intron
    piece too short to contain a fragment. ``bulk`` ``None`` with default ``weight`` is a library with no capture
    (``gdna_capture_weight == 0``), where saturation and every efficiency are 1; passing ``weight > 0`` with
    ``bulk=None`` exercises active capture on an intergenic-free reference. ``boundaries_raised`` is the
    chance that the exons' boundaries hold more than the background, ``readings_trusted`` how far the efficiencies are
    measurements, and ``strand_information`` the part of its information that a fragment's strand keeps."""
    n = int(ra.n_regions)
    lo, _hi = boundary_region_indices(np.asarray(ra.ref_id))
    ne = lo.shape[0]
    z = np.zeros(n)
    ez = np.zeros(ne)
    c = np.asarray(efficiency, dtype=np.float64)
    sj = np.zeros(0) if sj_mass is None else np.asarray(sj_mass, dtype=np.float64)
    w = (0.0 if bulk is None else 1.0) if weight is None else float(weight)
    sat = 1.0 if w == 0.0 else float(saturation)
    res = np.ones(n, dtype=bool) if resolved is None else np.asarray(resolved, dtype=bool)
    return CalibrationResult(
        count_gdna_region=z.copy(),
        count_rna_region=z.copy() if rna_region is None else np.asarray(rna_region, np.float64),
        unannotated_excess_region=z.copy(),
        count_gdna_boundary=ez.copy(),
        count_rna_boundary=ez.copy(),
        count_rna_spliced_boundary=ez.copy(),
        boundary_mass_per_crossing=np.ones(ne),
        count_rna_sj=sj,
        boundary_spliced_mass_per_crossing=np.ones(ne),
        sj_mass_per_crossing=np.ones(sj.shape[0]),
        # not read here: the ruler and the cap take each junction's regions from the index
        sj_src_region=np.zeros(sj.shape[0], dtype=np.int64),
        sj_dst_region=np.zeros(sj.shape[0], dtype=np.int64),
        gdna_region_eff_len=contained_eff_length(
            np.asarray(ra.region_size_bp, dtype=np.float64), PMF
        ),
        gdna_boundary_eff_len=np.full(ne, MU - 1.0),
        gdna_boundary_conserved_len=np.full(ne, MU - 1.0),
        gdna_frac_region=z.copy(),
        rna_pos_frac_region=z.copy(),
        rna_neg_frac_region=z.copy(),
        gdna_frac_boundary=ez.copy(),
        rna_pos_frac_boundary=ez.copy(),
        rna_neg_frac_boundary=ez.copy(),
        gdna_density_global=0.01,
        gdna_bulk_density=bulk,
        gdna_capture_weight=w,
        gdna_capture_saturation=sat,
        gdna_capture_efficiency_region=c,
        gdna_capture_efficiency_boundary=(
            flank_mean(ra, c) if boundary is None else np.asarray(boundary, dtype=np.float64)
        ),
        gdna_capture_resolved_region=res,
        rna_sense_frac=0.9,
        n_regions=n,
        n_boundaries=ne,
        n_sj=sj.shape[0],
        boundaries_raised=boundaries_raised,
        readings_trusted=readings_trusted,
        strand_information=strand_information,
    )
