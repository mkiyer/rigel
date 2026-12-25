"""Restrict post-calibration hypotheses on explicitly declared external RNA controls.

A control may have no reads. Where it has evidence, its single transcript
must explain every unit on its own. Check isolation twice, both before
scoring (which can prune a shared placement) and on the EM inputs.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from .config import RNAOnlyError, RNAOnlyManifest

if TYPE_CHECKING:
    from .buffer import FinalizedChunk
    from .index import TranscriptIndex
    from .locus import MultiLocus
    from .scored_fragments import ScoredFragments


logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class RNAOnlyControls:
    """One boolean per indexed transcript, constructed before the scan."""

    mask: np.ndarray

    @classmethod
    def bind(cls, manifest: RNAOnlyManifest, index: TranscriptIndex) -> RNAOnlyControls:
        try:
            digest = index.manifest["sources"]["fasta"]["sha256"]
        except (KeyError, TypeError):
            digest = None
        if digest != manifest.fasta_sha256:
            raise RNAOnlyError("RNA-only fasta_sha256 does not match the index manifest.")

        t = index.t_df
        mask = t["ref"].isin(manifest.contigs).to_numpy()
        seen = set()
        for row in t.loc[mask].itertuples(index=False):
            if (
                row.ref in seen
                or row.is_synthetic
                or not row.is_single_exon
                or row.start != 0
                or row.end != row.length
                or row.end != index.ref_lengths.get(row.ref)
            ):
                raise RNAOnlyError(
                    f"RNA-only contig {row.ref!r} must have exactly one full-length, "
                    "annotated single-exon transcript."
                )
            seen.add(row.ref)
        missing = set(manifest.contigs) - seen
        if missing:
            raise RNAOnlyError(f"RNA-only contigs absent from the annotation: {sorted(missing)}")
        logger.info("Declared %d reference contigs as external RNA-only controls", len(seen))
        return cls(mask)

    def check_chunk(self, chunk: FinalizedChunk) -> None:
        """Refuse any usable alternative hit, even one pruned by the scorer."""
        candidates = np.flatnonzero(self.mask[chunk.t_indices])
        if not candidates.size:
            return
        rows = np.searchsorted(chunk.t_offsets[1:], candidates, side="right")
        if np.any(chunk.num_hits[rows] != 1) or np.any(
            chunk.t_offsets[rows + 1] - chunk.t_offsets[rows] != 1
        ):
            raise RNAOnlyError(
                "An RNA-only control shares a fragment with another placement or transcript."
            )

    def exclude_gdna(self, loci: list[MultiLocus], em_data: ScoredFragments) -> None:
        """For isolated controls only, remove the DNA candidate before priors and assignments."""
        n_loci = 0
        controlled = []
        for loc in loci:
            tids = loc.transcript_indices
            if not self.mask[tids].any():
                continue
            lid, units = loc.multi_locus_id, loc.unit_indices
            first = em_data.offsets[units]
            single = em_data.offsets[units + 1] - first == 1
            if len(tids) != 1 or not np.all(em_data.t_indices[first[single]] == tids[0]):
                raise RNAOnlyError(f"Mixed RNA-only control locus {lid}.")
            intergenic = em_data.intergenic_log_liks
            if intergenic is not None and not np.isneginf(intergenic[units]).all():
                raise RNAOnlyError(f"Intergenic alternative at RNA-only control locus {lid}.")
            if not single.all() or not np.isfinite(em_data.log_liks.take(first)).all():
                raise RNAOnlyError(f"Missing RNA support at RNA-only control locus {lid}.")
            n_loci += 1
            controlled.append(units)
        n_units = sum(map(len, controlled))
        if n_units:
            em_data.gdna_excluded[np.concatenate(controlled)] = True
        logger.info("RNA-only controls: %d active loci, %d EM units", n_loci, n_units)
