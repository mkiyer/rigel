"""How the library's RNA lies on the two strands: one law for every reader (layer 4).

A fragment of RNA lies on its own strand's column at the library's sense rate κ, ``rna_sense_frac``, and a fragment of gDNA
on either column alike. κ is not known exactly. It is read from the annotated spliced fragments, and a few of them leave
even open whether the library keeps strands at all; so κ is the mean of its posterior over both answers and
``rate_error`` its standard deviation (:func:`rigel.junction_fit.fit_junction_strand`). And RNA does not lie at one rate
everywhere: its rate differs from place to place, by the ``scatter`` that the library's own junctions show. What one
place's split may differ by, for either reason, is the :attr:`~StrandBalance.spread`.

The locks, the introns' departure, the messages, the solve and the capture reader take κ and that spread. So the evidence of
an object's strands for gDNA grows with its count only as far as the spread allows, and it fades as κ nears ½ or the spread
grows, with no step. Where one number must stand for how much the strands are worth, it is their :attr:`~StrandBalance.information`.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ..strand_model import strand_information

if TYPE_CHECKING:
    from ..strand_model import StrandModels


@dataclass(frozen=True, slots=True)
class StrandBalance:
    """The library's strand law: κ, how far κ is known and how far one place's rate lies from it, and its provenance."""

    rna_sense_frac: float  # κ, the mean of the RNA sense fraction's posterior, in (0, 1)
    n_observations: int  # spliced strand observations (fragments) behind it
    fallback_used: bool  # True when there are none (κ = ½)
    scatter: float = 0.0  # the standard deviation of one place's own sense fraction about κ
    rate_error: float = 0.0  # that of κ's posterior, an error that every place shares

    @property
    def spread(self) -> float:
        """The standard deviation of one place's own rate as far as the library shows it: its scatter about κ and what is
        unknown of κ itself, by the law of total variance, so that a Beta of mean κ can hold it."""
        widest = self.rna_sense_frac * (1.0 - self.rna_sense_frac)
        kept = 1.0 - self.rate_error**2 / widest if widest > 0.0 else 0.0
        return float(np.sqrt(self.rate_error**2 + self.scatter**2 * max(kept, 0.0)))

    @property
    def information(self) -> float:
        """The part of its information that a fragment's strand keeps (:func:`~rigel.strand_model.strand_information`), at
        a place whose own rate lies one :attr:`spread` nearer to ½ than the library's. 0 where ½ itself lies no further
        away than that."""
        return strand_information(0.5 + max(abs(self.rna_sense_frac - 0.5) - self.spread, 0.0))

    @property
    def live(self) -> bool:
        """Whether the strands are informative: a place's rate lies further from ½ than it may differ by."""
        return self.information > 0.0

    @property
    def channel_kappa(self) -> float:
        """κ as the solve reads the strands, and ½ where they are uninformative."""
        return self.rna_sense_frac if self.live else 0.5


def fit_strand_balance(strand_model: StrandModels) -> StrandBalance:
    """The strand law that the spliced fragments of the ``StrandModel`` show."""
    n_obs = int(strand_model.n_observations)
    return StrandBalance(
        rna_sense_frac=float(strand_model.p_r1_sense),
        n_observations=n_obs,
        fallback_used=n_obs == 0,
        rate_error=float(strand_model.rate_error),
        scatter=float(strand_model.strand_scatter),
    )


__all__ = ["StrandBalance", "fit_strand_balance"]
