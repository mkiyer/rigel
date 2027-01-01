"""CalibrationResult: the calibrator's output schema (layer 7).

The splice graph has three kinds of object, so the result has three axes::

    regions                N             deconvolved contained count and its geometric support
    contiguous boundaries  E = N − refs  deconvolved crossing count and its geometric support
    splice junctions       J             the jumping flux: certified RNA, never deconvolved; and the two
                                         regions each sj joins

A contiguous boundary is a 0-bp object with one set of numbers, never a left/right pair, so no consumer pools faces
and halves them. ``__post_init__`` enforces the intrinsic invariants (per-axis shape, dtype, finiteness, sign); mass
conservation against the raw counts needs the substrate, which the result does not carry.

Gate: ``tests/calibration/test_result_schema.py``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..config import CONSTANTS


def _check_axis_array(arr: np.ndarray, name: str, n: int) -> None:
    """Validate one per-object array: shape against its own axis, dtype (float64 or an integer count), finite and
    non-negative.

    The shape check matters most: ``E = N − n_refs`` differs from ``N`` by only a few hundred genome-wide, so an array
    keyed to the wrong axis has a plausible length and would silently read the wrong object's number.
    """
    if not isinstance(arr, np.ndarray):
        raise ValueError(f"CalibrationResult.{name} must be a numpy array.")
    if arr.dtype != np.float64 and arr.dtype.kind not in ("i", "u"):
        raise ValueError(
            f"CalibrationResult.{name} must be float64 or an integer count; got {arr.dtype}."
        )
    if arr.shape != (n,):
        raise ValueError(f"CalibrationResult.{name} has shape {arr.shape}; expected ({n},).")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"CalibrationResult.{name} contains non-finite values.")
    if np.any(arr < 0.0):
        raise ValueError(f"CalibrationResult.{name} must be non-negative.")


def _check_unit_interval(value: float, name: str) -> None:
    v = float(value)
    if not (v >= 0.0 and v <= 1.0):
        raise ValueError(f"CalibrationResult.{name} must be in [0, 1]; got {v}.")


#: The per-object arrays on each axis, each checked against its own axis length (:func:`_check_axis_array`).
_REGION_ARRAYS = (
    "count_gdna_region",
    "count_rna_region",
    "unannotated_excess_region",
    "gdna_region_eff_len",
    "gdna_frac_region",
    "rna_pos_frac_region",
    "rna_neg_frac_region",
    "gdna_capture_efficiency_region",
)
_BOUNDARY_ARRAYS = (
    "count_gdna_boundary",
    "count_rna_boundary",
    "count_rna_spliced_boundary",
    "boundary_mass_per_crossing",
    "boundary_spliced_mass_per_crossing",
    "gdna_boundary_eff_len",
    "gdna_boundary_conserved_len",
    "gdna_frac_boundary",
    "rna_pos_frac_boundary",
    "rna_neg_frac_boundary",
    "gdna_capture_efficiency_boundary",
)
_SJ_ARRAYS = ("count_rna_sj", "sj_mass_per_crossing")
#: The three-way composition on both axes: fractions, so bounded by 1.
_FRACTIONS = (
    "gdna_frac_region",
    "rna_pos_frac_region",
    "rna_neg_frac_region",
    "gdna_frac_boundary",
    "rna_pos_frac_boundary",
    "rna_neg_frac_boundary",
)


@dataclass(frozen=True, slots=True)
class CalibrationResult:
    """Deconvolved gDNA / RNA mass on the region and contiguous-boundary axes, the sj flux, the two
    gDNA geometric supports, and the library scalars."""

    # --- the deconvolved mixture, per region (float64[n_regions]) ---
    #: ``chain_region_deconv``: the region's contained unspliced count split by the converged belief.
    count_gdna_region: np.ndarray
    count_rna_region: np.ndarray
    #: float64[n_regions]: in a region with no annotated gene, the fragments beyond those the gDNA background expects of
    #: it, where the background does not explain its count (:func:`.gdna_density.above_background`); 0 everywhere else.
    #: They are counted in ``count_gdna_region`` with the rest, though most such places hold RNA of a gene the annotation
    #: lacks. Reported (``track``, ``summary.json``) and read by no estimate.
    unannotated_excess_region: np.ndarray

    # --- the deconvolved mixture, per contiguous boundary (float64[n_boundaries]) ---
    #: ``chain_boundary_deconv``: the boundary's unspliced crossing count split by the converged belief.
    #: ``count_rna_boundary`` includes the boundary's certified-RNA crossings (gDNA cannot splice), so
    #: ``count_gdna_boundary + count_rna_boundary == unspliced + spliced`` per boundary.
    count_gdna_boundary: np.ndarray
    count_rna_boundary: np.ndarray

    #: float64[n_boundaries]: the ``boundary_spliced`` part of ``count_rna_boundary``, molecules that crossed this
    #: boundary contiguously having spliced elsewhere, carried apart so a consumer can separate certified from
    #: deconvolved RNA. A region has no twin: its contained population cannot hold a spliced molecule.
    count_rna_spliced_boundary: np.ndarray

    #: float64[n_boundaries]: the incidence-to-fragment conversion, ``mass / count`` off the accumulator's
    #: conserved-mass bank, i.e. the mean fragment mass one crossing at this boundary carries. It is geometry, not a
    #: deconvolved mass: a property of the partition and the fragment-length law, identical under any gDNA/RNA split,
    #: so an oracle arm never overrides it. ``assemble_priors`` multiplies the gDNA boundary mass by it, because a
    #: fragment deposits +1 on each of the ``max(K, 1)`` boundaries it crosses and the EM reads a fragment count. It
    #: is 1.0 where both flanking regions exceed every fragment length and falls toward the region spacing otherwise.
    boundary_mass_per_crossing: np.ndarray

    # --- the jumping population, per sj (float64[n_sj]) ---
    #: An incidence count, not a mass: ``sj_count`` summed over the genome-strand columns. A fragment deposits +1 on
    #: every sj it uses, so this over-counts the conserved mass in proportion to how many sj a fragment spans;
    #: :attr:`sj_conserved_mass` is the mass. Never deconvolved, since an sj is pure RNA, so it is no part of
    #: a locus's gDNA count; ``assemble_priors`` reads its mass into the locus's fragment count, and the incidences are
    #: exported for QC and reporting, because this population dominates the boundary at an sj's end.
    count_rna_sj: np.ndarray

    #: float64[n_boundaries] and float64[n_sj]: the ``boundary_spliced`` and sj twins of
    #: ``boundary_mass_per_crossing`` (the sj one is ``sj_mass / sj_count``), geometry in the same sense. The sj one
    #: makes a conserved library fragment count computable: a spliced fragment whose blocks all lie inside one region
    #: crosses no boundary and is not contained, so only the sj bank holds it.
    boundary_spliced_mass_per_crossing: np.ndarray
    sj_mass_per_crossing: np.ndarray

    #: int64[n_sj] each: the two regions an sj joins, as global region ids: the intron starts where ``sj_src_region``
    #: ends and ends where ``sj_dst_region`` begins. Geometry, identical under any split. It places an sj's conserved
    #: mass on the locus that owns its exons (``assemble_priors``), which the sj axis alone does not give.
    sj_src_region: np.ndarray
    sj_dst_region: np.ndarray

    # --- the gDNA geometric supports: expected admissible start positions, per object ---
    #: float64[n_regions]: gDNA's contained placements over the region's observable pieces
    #: (`effective_length.observable_contained_eff_length`), ``E_f[(region_len − w + 1)+]`` with nothing masked. Under
    #: uniform gDNA at density ρ the expected contained mass is exactly ``ρ · gdna_region_eff_len`` (a fragment must
    #: fit to be contained), so this, not the region length, is the density-correct divisor.
    gdna_region_eff_len: np.ndarray
    #: float64[n_boundaries]: gDNA's crossing placements over the observable genome
    #: (`effective_length.observable_crossing_eff_length`). gDNA's template is the chromosome, so each side's reach
    #: runs to the nearest masked base and the divisor is ``mu_g − 1`` where nothing is masked.
    gdna_boundary_eff_len: np.ndarray
    #: float64[n_boundaries]: gDNA's conserved share at each boundary: of the starts whose fragments cross it, the
    #: part of each placement's unit the deposit rule gives this boundary (`effective_length.observable_cut_shares` on
    #: the gDNA pmf). With ``gdna_region_eff_len`` it partitions gDNA's starts over the objects exactly, a start
    #: counted once however many boundaries its fragment crosses, so a locus's gDNA length is its objects' shares at
    #: their efficiencies (`priors`). Geometry: identical under any split.
    gdna_boundary_conserved_len: np.ndarray

    # --- the three-way composition ψ solves, per object ---
    #: float64[n_regions] / float64[n_boundaries]: the solved ``(f_g, f_pos, f_neg)`` at each object, the gDNA share
    #: and the two RNA strand shares of its unspliced population, over
    #: ``{gDNA} ∪ {RNA+ if free_pos} ∪ {RNA− if free_neg}``. ``count_gdna_*`` and ``count_rna_*`` are this solution with
    #: the two RNA strands summed. The three close by construction (ψ's ``compose``, ``native/psi_kernel.h``), a slot
    #: the solve does not reach keeps its initial belief (signature-binary, or the share that a departed lock
    #: keeps), and they are published as solved, never renormalised.
    gdna_frac_region: np.ndarray
    rna_pos_frac_region: np.ndarray
    rna_neg_frac_region: np.ndarray
    gdna_frac_boundary: np.ndarray
    rna_pos_frac_boundary: np.ndarray
    rna_neg_frac_boundary: np.ndarray

    # --- library scalars ---
    gdna_density_global: float  # >= 0, global gDNA density (mass/bp); 0 in a zero-gDNA library
    #: The physical intergenic gDNA density ``(K_ig + ½) / E_ig``, in gDNA fragments per bp (`calibrate`). Strictly the
    #: intergenic background rate — decoupled from whether a capture field was fitted. ``None`` when the genome carries
    #: no intergenic opportunity or fewer than half a deconvolved intergenic gDNA fragment; otherwise positive and finite.
    gdna_bulk_density: float | None
    #: The power, in ``[0, 1]``, that saturation and every efficiency are raised to: 1 as gDNA was read
    #: (`capture_efficiency.fit_capture_reading`), and 0 where no capture is, and they are exactly 1. The pipeline raises
    #: them to the chance that they are capture, once the library's own RNA has shown that
    #: (`capture_eff_length.fit_capture_response`, `captured_as_gdna`).
    gdna_capture_weight: float
    #: The capture reader's saturated level in canonical uncaptured-baseline units (uncaptured background = ``1.0``):
    #: finite and at least ``1.0``, and ``1.0`` when capture is flat. It is the level as applied: the fold enrichment
    #: read, raised to the weight. The ruler's junction cap starts here and RNA's spliced fragments can raise it
    #: (`capture_eff_length.fit_junction_cap`).
    gdna_capture_saturation: float
    #: float64[n_regions]: each region's capture efficiency in canonical uncaptured-baseline units
    #: (`capture_efficiency.fit_capture_reading`): the median of what its own gDNA and the gDNA one fragment length around
    #: it leave. Exactly ``1.0`` where being captured is the less likely, and everywhere when
    #: ``gdna_capture_weight == 0``.
    gdna_capture_efficiency_region: np.ndarray
    #: float64[n_boundaries]: each boundary's capture efficiency, read alike from its crossing fragments, in the same
    #: units. The ruler and the locus prior price every conserved boundary share at it, and the
    #: ruler prices a junction from the efficiencies beside it (`capture_eff_length`).
    gdna_capture_efficiency_boundary: np.ndarray
    #: bool[n_regions]: whether each region had positive readout opportunity when the capture field was read.
    #: Unresolved regions publish exact canonical neutral ``1.0``.
    gdna_capture_resolved_region: np.ndarray
    rna_sense_frac: float  # in [0, 1], the RNA sense fraction κ the solve read the strands by

    # --- provenance: the three axis lengths, independent of each other ---
    n_regions: int
    n_boundaries: int
    n_sj: int

    #: The chance that the library's exons are raised, as captured gDNA raises them (`calibrate._exons_raised`).
    #: What its RNA shows is added to it (`capture_eff_length.fit_capture_response`).
    exons_raised: float = 1.0
    #: How far gDNA's readings of its capture are measurements and not the solve's own estimate
    #: (`calibrate._SweepInputs.capture_weight`): so far RNA that follows them is evidence that they are capture.
    readings_trusted: float = 1.0
    #: The part of its information that a fragment's strand keeps in this library
    #: (`strand_balance.StrandBalance.information`).
    strand_information: float = 1.0
    #: float64[n_sj]: each sj's RNA crossing opportunity (``crossing_eff_length`` on the mask-clipped reaches).
    #: ``assemble_priors`` leaves a junction without any out of a locus's fragment count, as the EM gates every fragment
    #: spliced there. ``None`` leaves none out.
    sj_eff_len: np.ndarray | None = None

    def __post_init__(self) -> None:
        for axis in ("n_regions", "n_boundaries", "n_sj"):
            if int(getattr(self, axis)) < 0:
                raise ValueError(
                    f"CalibrationResult.{axis} must be >= 0; got {getattr(self, axis)}."
                )
        for names, axis in (
            (_REGION_ARRAYS, self.n_regions),
            (_BOUNDARY_ARRAYS, self.n_boundaries),
            (_SJ_ARRAYS, self.n_sj),
        ):
            for name in names:
                _check_axis_array(getattr(self, name), name, axis)
        if self.sj_eff_len is not None:
            _check_axis_array(self.sj_eff_len, "sj_eff_len", self.n_sj)
        self._check_sj_regions()
        self._check_fractions()
        if not np.isfinite(self.gdna_density_global) or self.gdna_density_global < 0.0:
            raise ValueError(
                "CalibrationResult.gdna_density_global must be finite and >= 0; "
                f"got {self.gdna_density_global}."
            )
        _check_unit_interval(self.rna_sense_frac, "rna_sense_frac")
        _check_unit_interval(self.gdna_capture_weight, "gdna_capture_weight")
        _check_unit_interval(self.exons_raised, "exons_raised")
        _check_unit_interval(self.readings_trusted, "readings_trusted")
        _check_unit_interval(self.strand_information, "strand_information")
        self._check_capture()

    def _check_sj_regions(self) -> None:
        """Each sj names two regions of this result's own region axis: integer ids, one per sj, below ``n_regions``."""
        for name in ("sj_src_region", "sj_dst_region"):
            arr = getattr(self, name)
            _check_axis_array(arr, name, int(self.n_sj))
            if arr.dtype.kind not in ("i", "u"):
                raise ValueError(
                    f"CalibrationResult.{name} holds region ids and must be an integer array; got {arr.dtype}."
                )
            if np.any(arr >= int(self.n_regions)):
                i = int(np.flatnonzero(arr >= int(self.n_regions))[0])
                raise ValueError(
                    f"CalibrationResult.{name} names region {int(arr[i])} at sj {i}, but the result has "
                    f"{int(self.n_regions)} regions."
                )

    def _check_fractions(self) -> None:
        """Each composition component is a fraction, bounded by 1 up to rounding; closure holds by construction (ψ's
        ``compose``)."""
        ceiling = 1.0 + CONSTANTS.calibration.fraction_tolerance
        for name in _FRACTIONS:
            arr = np.asarray(getattr(self, name), dtype=np.float64)
            if np.any(arr > ceiling):
                i = int(np.flatnonzero(arr > ceiling)[0])
                raise ValueError(
                    f"CalibrationResult.{name} is a fraction and must not exceed 1; index {i} is "
                    f"{float(arr[i])!r}."
                )

    def _check_capture(self) -> None:
        """The capture reading: decoupled from the physical intergenic bulk density, published in canonical
        uncaptured-baseline units (``saturation >= 1.0``), carrying a boolean resolved-region mask, and identically flat
        ``1.0`` when ``gdna_capture_weight == 0``."""
        c = np.asarray(self.gdna_capture_efficiency_region, dtype=np.float64)
        cb = np.asarray(self.gdna_capture_efficiency_boundary, dtype=np.float64)
        resolved = self.gdna_capture_resolved_region
        if not isinstance(resolved, np.ndarray) or resolved.dtype != np.bool_:
            raise ValueError(
                "CalibrationResult.gdna_capture_resolved_region must be a boolean numpy array; "
                f"got {type(resolved).__name__}"
                + (f" ({resolved.dtype})" if isinstance(resolved, np.ndarray) else "")
                + "."
            )
        if resolved.shape != (int(self.n_regions),):
            raise ValueError(
                f"CalibrationResult.gdna_capture_resolved_region has shape {resolved.shape}; "
                f"expected ({int(self.n_regions)},)."
            )
        if self.gdna_bulk_density is not None and not (
            np.isfinite(self.gdna_bulk_density) and self.gdna_bulk_density > 0.0
        ):
            raise ValueError(
                "CalibrationResult.gdna_bulk_density must be None or finite and > 0; "
                f"got {self.gdna_bulk_density}."
            )
        if not (
            np.isfinite(self.gdna_capture_saturation) and float(self.gdna_capture_saturation) >= 1.0
        ):
            raise ValueError(
                "CalibrationResult.gdna_capture_saturation must be finite and >= 1.0; "
                f"got {self.gdna_capture_saturation}."
            )
        if float(self.gdna_capture_weight) == 0.0 and (
            float(self.gdna_capture_saturation) != 1.0 or np.any(c != 1.0) or np.any(cb != 1.0)
        ):
            raise ValueError(
                "CalibrationResult capture fields (gdna_capture_saturation, "
                "gdna_capture_efficiency_region, gdna_capture_efficiency_boundary) must be exactly 1 "
                "when gdna_capture_weight == 0."
            )

    # ── the conserved sj mass: the third axis in fragment units ──

    @property
    def sj_conserved_mass(self) -> np.ndarray:
        """float64[n_sj]: the conserved fragment mass at each sj, ``count_rna_sj · sj_mass_per_crossing``.

        This recovers the accumulator's ``sj_mass`` bank up to float rounding. It must stay a plain product:
        ``mass_per_crossing`` is 1.0 where the count is zero, so a branch that fell back to the factor would publish
        phantom mass at every sj nothing crossed. It is a property rather than a stored field because an oracle arm
        swaps ``count_rna_sj`` with ``dataclasses.replace``, and a cached array would survive the swap.
        """
        return np.asarray(self.count_rna_sj, dtype=np.float64) * np.asarray(
            self.sj_mass_per_crossing, dtype=np.float64
        )

    # ── every fragment calibration deposited, per object, in fragment units ──

    def _rna_unspliced_boundary(self) -> np.ndarray:
        """float64[n_boundaries]: RNA's unspliced crossings, ``count_rna_boundary`` less its certified part."""
        return np.maximum(
            np.asarray(self.count_rna_boundary, dtype=np.float64)
            - np.asarray(self.count_rna_spliced_boundary, dtype=np.float64),
            0.0,
        )

    @property
    def region_conserved_mass(self) -> np.ndarray:
        """float64[n_regions]: every fragment contained in each region, gDNA and RNA together. A contained fragment
        deposits on exactly one region, so the count is the conserved mass."""
        return np.asarray(self.count_gdna_region, dtype=np.float64) + np.asarray(
            self.count_rna_region, dtype=np.float64
        )

    @property
    def boundary_conserved_mass(self) -> np.ndarray:
        """float64[n_boundaries]: every fragment's conserved mass at each boundary, both components and both banks:
        the unspliced crossings, gDNA's and RNA's, at ``boundary_mass_per_crossing``, and the spliced ones at
        ``boundary_spliced_mass_per_crossing``.

        With :attr:`region_conserved_mass` and :attr:`sj_conserved_mass` it holds every deposited fragment once, so
        the three sum to ``library_gdna_fragments + library_rna_fragments``. The gDNA part of each object's mass is
        the term ``assemble_priors`` counts as gDNA, so a locus's gDNA count never exceeds its sum of these.
        Properties for the same reason as :attr:`sj_conserved_mass`: an oracle arm swaps the masses.
        """
        gdna = np.asarray(self.count_gdna_boundary, dtype=np.float64)
        unspliced = gdna + self._rna_unspliced_boundary()
        spliced = np.asarray(self.count_rna_spliced_boundary, dtype=np.float64)
        per_unspliced = np.asarray(self.boundary_mass_per_crossing, dtype=np.float64)
        per_spliced = np.asarray(self.boundary_spliced_mass_per_crossing, dtype=np.float64)
        return unspliced * per_unspliced + spliced * per_spliced

    # ── the library fragment counts, in fragment units ──

    @property
    def library_gdna_fragments(self) -> float:
        """gDNA fragments in the library: a conserved count, not an object-incidence sum.

        gDNA cannot splice, so it sits on two axes; containment is exclusive, so only the crossing term needs
        converting.
        """
        return float(
            np.asarray(self.count_gdna_region, dtype=np.float64).sum()
            + (
                np.asarray(self.count_gdna_boundary, dtype=np.float64)
                * np.asarray(self.boundary_mass_per_crossing, dtype=np.float64)
            ).sum()
        )

    @property
    def library_rna_fragments(self) -> float:
        """RNA fragments in the library over all three axes, each converted by its own population's mass per crossing.

        The raw incidences must never be summed instead: a fragment counts as ``max(K, 1)`` boundary crossings and one
        incidence per sj it uses, so the sum over-counts, and differently for the two components because gDNA cannot
        splice. Adding the spliced crossings and the sj flux is not double counting: the deposit rule splits a spliced
        fragment's bases between ``boundary_spliced_mass`` and ``sj_mass``. A property for the same reason as
        :attr:`sj_conserved_mass`.
        """
        unspliced_boundary = self._rna_unspliced_boundary()
        return float(
            np.asarray(self.count_rna_region, dtype=np.float64).sum()
            + (
                unspliced_boundary * np.asarray(self.boundary_mass_per_crossing, dtype=np.float64)
            ).sum()
            + (
                np.asarray(self.count_rna_spliced_boundary, dtype=np.float64)
                * np.asarray(self.boundary_spliced_mass_per_crossing, dtype=np.float64)
            ).sum()
            # the sj conversion has one home, `sj_conserved_mass`
            + self.sj_conserved_mass.sum()
        )


__all__ = ["CalibrationResult"]
