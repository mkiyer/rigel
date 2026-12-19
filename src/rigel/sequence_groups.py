"""Report repeated spliced sequences across the entire retained annotation.

Fit-independent. Genomic placement, splice structure and the set of alignments a
mapper kept can differ even when the mature sequences coincide.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from hashlib import sha256
from math import fsum
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import pysam

from .dna import DNA_COMPLEMENT, IUPAC_BASES
from .index import source_record
from .types import Strand

if TYPE_CHECKING:
    from pathlib import Path

    from .index import TranscriptIndex


@dataclass(frozen=True)
class SequenceGroups:
    """SHA-256 of the source FASTA and the non-singleton sequence digests with their transcript IDs."""

    fasta_sha256: str
    repeats: dict[str, tuple[str, ...]]

    @classmethod
    def from_reference(cls, index: TranscriptIndex, path: Path) -> SequenceGroups:
        """Read one contig at a time without reading or writing any FASTA sidecar."""
        try:
            expected = index.manifest["sources"]["fasta"]["sha256"]
        except (TypeError, KeyError) as exc:
            raise ValueError("Index manifest has no FASTA SHA-256") from exc
        before = path.stat()
        if source_record(path)["sha256"] != expected:
            raise ValueError("FASTA SHA-256 differs from the index manifest")

        tx = index.t_df
        annotated = tx.loc[~tx["is_synthetic"]]
        by_ref = annotated.groupby("ref", observed=True, sort=False).groups
        offsets, starts, ends, _ = index.build_exon_csr()
        lengths = tx["length"].to_numpy()
        ids = tx["t_id"].to_numpy()
        strands = tx["strand"].to_numpy()
        first: dict[bytes, str] = {}
        repeats: dict[bytes, list[str]] = {}
        unseen = set(index.ref_lengths)
        with pysam.FastxFile(str(path), persist=False) as records:
            for record in records:
                ref = record.name
                if ref not in unseen:
                    raise ValueError(f"Repeated or unknown FASTA contig {ref!r}")
                unseen.remove(ref)
                bases = record.sequence
                if bases is None or len(bases) != index.ref_lengths[ref]:
                    raise ValueError(f"FASTA contig length disagrees with index for {ref!r}")
                for i in by_ref.get(ref, ()):
                    seq = (
                        "".join(
                            bases[starts[j] : ends[j]] for j in range(offsets[i], offsets[i + 1])
                        )
                        .upper()
                        .encode("ascii")
                    )
                    if not seq or len(seq) != lengths[i]:
                        raise ValueError(f"Spliced length disagrees with index for {ids[i]!r}")
                    if seq.translate(None, IUPAC_BASES):
                        raise ValueError(f"Non-IUPAC DNA in transcript {ids[i]!r}")
                    if strands[i] == Strand.NEG:
                        seq = seq.translate(DNA_COMPLEMENT)[::-1]
                    elif strands[i] != Strand.POS:
                        raise ValueError(f"Missing transcript strand for {ids[i]!r}")
                    key = sha256(seq).digest()
                    if key in first:
                        repeats.setdefault(key, [first[key]]).append(ids[i])
                    else:
                        first[key] = ids[i]
                del bases

        if unseen:
            raise ValueError(f"Missing FASTA contig {min(unseen)!r}")
        after = path.stat()
        if not os.path.samestat(before, after) or before.st_ctime_ns != after.st_ctime_ns:
            raise ValueError("FASTA changed while reading it")
        return cls(expected, {k.hex(): tuple(v) for k, v in repeats.items()})

    def annotate(self, tx: pd.DataFrame, genes: pd.DataFrame) -> None:
        """Append sequence totals and marginal gene count bounds without moving any mass.

        A shared class contributes zero to the minimum of each participating
        gene and its full mass once to each maximum, regardless of how many
        copies that gene carries. Sum the fixed terms directly to retain small
        counts alongside large shared ones.
        """
        gene = pd.Index(genes["gene_id"]).get_indexer(tx["gene_id"])
        rows = pd.Index(tx["transcript_id"]).get_indexer(
            [t for members in self.repeats.values() for t in members]
        )
        if (rows < 0).any() or (gene < 0).any():
            raise ValueError("Sequence groups and count tables disagree on transcript or gene IDs")
        counts = tx["count"].to_numpy()
        labels = np.full(len(tx), ".", dtype=object)
        totals = np.zeros(len(tx))
        n_genes = np.zeros(len(tx), dtype=np.int32)
        available = np.zeros(len(genes))
        pos = 0
        for key, members in self.repeats.items():
            group = rows[pos : pos + len(members)]
            pos += len(members)
            owners = np.unique(gene[group])
            total = fsum(counts[group])
            labels[group] = key
            totals[group] = total
            n_genes[group] = len(owners)
            if len(owners) > 1:
                available[owners] += total
        tx["sequence_id"] = labels
        tx["sequence_count"] = totals
        tx["sequence_n_genes"] = n_genes

        fixed = n_genes <= 1
        minimum = np.bincount(gene[fixed], weights=counts[fixed], minlength=len(genes))
        # The estimator sums in index order, these tables in transcript ID order.
        # Keep the fitted count inside the bounds even at the last bit.
        fitted = genes["count"].to_numpy()
        genes["sequence_min_count"] = np.where(available, np.minimum(fitted, minimum), fitted)
        genes["sequence_max_count"] = np.where(
            available, np.maximum(fitted, minimum + available), fitted
        )

    def summary(self, tx: pd.DataFrame) -> dict:
        shared = tx["sequence_n_genes"] > 1
        return {
            "fasta_sha256": self.fasta_sha256,
            "repeated_sequences": len(self.repeats),
            "member_transcripts": sum(map(len, self.repeats.values())),
            "cross_gene_sequences": int(tx.loc[shared, "sequence_id"].nunique()),
            "affected_genes": int(tx.loc[shared, "gene_id"].nunique()),
        }
