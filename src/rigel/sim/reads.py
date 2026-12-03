"""Single-condition read-simulation configuration: the dataclasses :class:`scenario.Scenario` reads and translates
into the engine's ``SimulationParams`` / ``GDNASimConfig``."""

from dataclasses import dataclass

import numpy as np

from ..config import CONSTANTS

__all__ = ["ReadSimConfig", "GDNAConfig", "check_gdna_level_field"]


def check_gdna_level_field(level_size: float | None, level_segment: int) -> None:
    """Refuse a gDNA level field no draw can make: its levels are a gamma's, whose shape is positive and finite, and
    its segments a whole number of bases. The segment is checked with the field off too."""
    if level_size is not None and not (np.isfinite(float(level_size)) and float(level_size) > 0.0):
        raise ValueError(
            f"gdna level_size must be positive and finite, or None for one even level; got {level_size!r}"
        )
    if isinstance(level_segment, bool) or not (
        isinstance(level_segment, (int, np.integer)) and level_segment >= 1
    ):
        raise ValueError(
            f"gdna level_segment must be a whole number of bases, 1 or more; got {level_segment!r}"
        )


@dataclass
class ReadSimConfig:
    """Configuration for a single-condition read simulation.

    Attributes
    ----------
    frag_mean, frag_std, frag_min, frag_max : fragment-length normal distribution (bp).
    read_length : read length (bp); R1 and R2 share it.
    error_rate : per-base substitution error rate (0.0 = no errors).
    strand_specificity : probability an RNA fragment preserves correct read orientation
        (1.0 = perfectly stranded, 0.5 = no strand information); implemented as an R1↔R2 swap
        with probability ``1 − strand_specificity`` per fragment.
    r1_sense : the orientation the protocol targets — ``False`` (default) emits R1-antisense (dUTP),
        ``True`` emits R1-sense. This is a direction and ``strand_specificity`` is a fidelity about it;
        the two are independent.
    seed : random seed for reproducibility.
    """

    frag_mean: float = 250.0
    frag_std: float = 50.0
    frag_min: int = 50
    frag_max: int = 1000
    read_length: int = 150
    error_rate: float = 0.0
    strand_specificity: float = 1.0
    r1_sense: bool = False
    seed: int = CONSTANTS.simulator.seed

    def __post_init__(self) -> None:
        if isinstance(self.read_length, bool) or not (
            isinstance(self.read_length, (int, np.integer)) and self.read_length >= 1
        ):
            raise ValueError(f"read_length must be an integer >= 1; got {self.read_length!r}")
        if not (np.isfinite(float(self.error_rate)) and 0.0 <= float(self.error_rate) <= 1.0):
            raise ValueError(f"error_rate must be finite in [0, 1]; got {self.error_rate!r}")
        if not (
            np.isfinite(float(self.strand_specificity))
            and 0.0 <= float(self.strand_specificity) <= 1.0
        ):
            raise ValueError(
                f"strand_specificity must be finite in [0, 1]; got {self.strand_specificity!r}"
            )


@dataclass
class GDNAConfig:
    """Configuration for genomic DNA contamination.

    gDNA fragments are drawn from both genomic strands with their own fragment-length distribution.
    ``abundance`` is on the transcript-abundance scale: the gDNA fraction is ``abundance × genome_eff_len``
    over the total abundance × effective-length weight
    (:meth:`rigel.sim.wgs_engine.WholeGenomeSimulator.rna_gdna_split`).

    Attributes
    ----------
    abundance : relative gDNA abundance (transcript-abundance scale).
    frag_mean, frag_std, frag_min, frag_max : gDNA fragment-length distribution (bp).
    strand_overdispersion : float
        The intra-class correlation of the per-region sense/antisense split, in ``[0, 1)``, in the
        calibrator's units. ``0`` is an exact Binomial 50/50; larger is more region-to-region skew.
    level_size : float or None
        The unevenness of gDNA along a reference. Each run of ``level_segment`` bases draws one level from a gamma
        law of this shape and mean 1, and a fragment's weight is multiplied by the level of the segment holding
        its start, so the gDNA count of a region inside one segment is negative binomial of about this size rather
        than Poisson; a region across several segments averages their levels and is less dispersed. Smaller is
        more uneven. ``None`` is one even level: no field is built and nothing more is drawn.
    level_segment : int
        The length (bp) of one segment of the level field; read only with a ``level_size``.
    """

    abundance: float = 10.0
    frag_mean: float = 350.0
    frag_std: float = 100.0
    frag_min: int = 100
    frag_max: int = 1000
    strand_overdispersion: float = 0.0
    level_size: float | None = None
    level_segment: int = CONSTANTS.simulator.gdna_level_segment

    def __post_init__(self) -> None:
        if not (np.isfinite(float(self.abundance)) and float(self.abundance) >= 0.0):
            raise ValueError(
                f"GDNAConfig.abundance must be finite and nonnegative; got {self.abundance!r}."
            )
        if not (0.0 <= float(self.strand_overdispersion) < 1.0):
            raise ValueError(
                "GDNAConfig.strand_overdispersion must be in [0, 1); "
                f"got {self.strand_overdispersion!r}."
            )
        check_gdna_level_field(self.level_size, self.level_segment)
