"""Compare annotated fragment counts on one simulated library, including silent and missing targets.

Use the same annotation for all tools. Pass the Rigel index that generated the simulation,
its realized truth directory, the Rigel output directory, Salmon's quant.sf and kallisto's
abundance.tsv. Optionally add RSEM's isoforms.results and one featureCounts gene table.
Redirect stdout to a TSV per library, adding --by-gene for the underlying rows.
Use --transcriptome with the original oriented transcript FASTA for additional sensitivity scores
that pool identical sequences and genes with identical sets of sequences, respectively.
Use --end-groups to pool nearby ends with identical intron chains using the same index for all tools.

For one gene let E and D be the summed excess and deficit of its transcripts. Then transcript
absolute error E + D equals gene absolute error |E - D| plus twice min(E, D). The last term
measures cancellation when aggregating counts. It cannot tell which fragments changed hands.
No normalization by assigned mass, and no attempt to infer unreported gDNA or nascent counts.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from rigel._locking import directory_lock
from rigel.index import TranscriptIndex, _linked_components
from rigel.outputs import is_complete, shared_lock


def _ids(series: pd.Series, label: str, *, unique: bool = True) -> pd.Series:
    ids = series.astype("string")
    if ids.isna().any() or ids.str.strip().eq("").any():
        raise ValueError(f"{label} has a missing identifier")
    if unique and not ids.is_unique:
        raise ValueError(f"{label} has duplicate identifiers")
    return ids


def _counts(series: pd.Series) -> pd.Series:
    counts = series.astype("float64")
    if not np.isfinite(counts).all() or (counts < 0).any():
        raise ValueError("Counts must be finite and nonnegative")
    return counts


def read_estimate(tool: str, path: Path) -> pd.DataFrame:
    """Return one row per original target, preserving version suffixes and literal IDs like NA."""
    if tool == "rigel":
        with shared_lock(path):
            if not is_complete(path):
                raise ValueError(f"Incomplete Rigel run: {path}")
            return pd.read_feather(
                path / "quant.feather", columns=["transcript_id", "gene_id", "count"]
            )
    if tool == "rsem":
        return pd.read_csv(
            path, sep="\t", usecols=["transcript_id", "gene_id", "expected_count"],
            dtype={"transcript_id": str, "gene_id": str}, keep_default_na=False,
        ).rename(columns={"expected_count": "count"})
    name, count = {"salmon": ("Name", "NumReads"), "kallisto": ("target_id", "est_counts")}[tool]
    table = pd.read_csv(
        path, sep="\t", usecols=[name, count], dtype={name: str}, keep_default_na=False
    )
    return table.rename(columns={name: "transcript_id", count: "count"})


def read_featurecounts(path: Path) -> pd.DataFrame:
    """Read exactly one sample, either the CLI output or gene_id and count exported from R."""
    with path.open() as stream:
        skip, header = next(
            ((i, line) for i, line in enumerate(stream) if not line.startswith("#")), (0, "")
        )
    fields = header.rstrip("\r\n").split("\t")
    if fields == ["gene_id", "count"]:
        return pd.read_csv(path, sep="\t", skiprows=skip, dtype={"gene_id": str}, keep_default_na=False)
    if len(fields) != 7 or fields[:6] != ["Geneid", "Chr", "Start", "End", "Strand", "Length"]:
        raise ValueError("Expected a single-sample featureCounts table or gene_id and count")
    table = pd.read_csv(
        path, sep="\t", skiprows=skip, usecols=[0, 6], dtype={"Geneid": str}, keep_default_na=False
    )
    table.columns = ["gene_id", "count"]
    return table


@dataclass(frozen=True)
class SequenceGroups:
    """One label per transcript and one per gene. Either can be shared across loci."""

    transcripts: pd.Series
    genes: pd.Series


def end_groups(index: TranscriptIndex, tolerance: int) -> np.ndarray:
    """Label annotated components of nearby endpoints and identical intron chains.

    Return a representative t_index per transcript, -1 outside groups: singletons and synthetic
    spans have none. The ID of the representative is independent of index order.
    """
    transcripts = index.t_df
    offsets, starts, ends, _ = index.build_exon_csr()
    result = np.full(len(transcripts), -1, dtype=np.int32)
    selected = np.flatnonzero(~transcripts["is_synthetic"].to_numpy(dtype=bool))
    if selected.size < 2:
        return result
    if np.any(offsets[selected] >= offsets[selected + 1]):
        raise ValueError("Cannot group transcript ends without annotated exons")

    # A gap larger than the tolerance splits the start-sorted sweep.
    # Materialize intron chains only for nearby runs on the same strand.
    ref, _ = pd.factorize(transcripts["ref"])
    strand = transcripts["strand"].to_numpy()
    start = transcripts["start"].to_numpy(dtype=np.int64)
    end = transcripts["end"].to_numpy(dtype=np.int64)
    names = transcripts["t_id"].to_numpy()
    order = selected[np.lexsort((start[selected], strand[selected], ref[selected]))]
    left, right = order[:-1], order[1:]
    boundary = (
        (ref[left] != ref[right])
        | (strand[left] != strand[right])
        | (start[right] - start[left] > tolerance)
    )
    bounds = np.r_[0, np.flatnonzero(boundary) + 1, len(order)]
    for run in np.flatnonzero(np.diff(bounds) > 1):
        chains = defaultdict(list)
        for i in order[bounds[run] : bounds[run + 1]]:
            a, b = int(offsets[i]), int(offsets[i + 1])
            # Exons are stored in reference order on either strand. A
            # single exon has two empty slices, hence an empty chain.
            chain = ends[a : b - 1].tobytes(), starts[a + 1 : b].tobytes()
            chains[chain].append(i)
        for indices in chains.values():
            if len(indices) < 2:
                continue
            labels = _linked_components([(start[i], end[i]) for i in indices], tolerance)
            members = defaultdict(list)
            for label, i in zip(labels, indices, strict=True):
                members[label].append(i)
            for group in members.values():
                if len(group) > 1:
                    result[group] = min(group, key=names.__getitem__)
    return result


def _target_table(index: Path, grouped: bool) -> pd.DataFrame:
    """Only the optional geometry score needs the full index. Label each singleton with its own ID."""
    columns = ["t_id", "g_id", "is_synthetic"]
    if not grouped:
        return pd.read_feather(index / "transcripts.feather", columns=columns)
    reference = TranscriptIndex.load(index)
    targets = reference.t_df[columns].copy()
    labels = end_groups(reference, reference.manifest["build_flags"]["end_tolerance"])
    names = targets["t_id"].to_numpy()
    targets["end_group"] = np.where(labels >= 0, names[labels], names)
    return targets


class CountComparison:
    """A fixed transcript-to-gene map and realized truth shared by all arms for one library."""

    def __init__(self, index: Path, truth: Path, *, end_groups: bool = False):
        with directory_lock(index, exclusive=False, kind="index"):
            targets = _target_table(index, end_groups)
            aliases = pd.read_feather(index / "transcript_aliases.feather")
        targets = targets.loc[~targets["is_synthetic"]]
        ids = _ids(targets["t_id"], "Annotated targets")
        genes = _ids(targets["g_id"], "Target genes", unique=False)
        self.targets = pd.Series(genes.array, index=ids)
        dropped = _ids(aliases["dropped_t_id"], "Dropped aliases")
        kept = _ids(aliases["kept_t_id"], "Alias representatives", unique=False)
        if not kept.isin(ids).all() or dropped.isin(ids).any():
            raise ValueError("Aliases must map dropped IDs to retained targets")
        self.aliases = dict(zip(dropped, kept, strict=True))

        data = pd.read_csv(
            truth / "truth_abundances.tsv",
            sep="\t",
            keep_default_na=False,
            usecols=["transcript_id", "gene_id", "observed_annotated_fragments"],
            dtype={"transcript_id": str, "gene_id": str},
        )
        tid = _ids(data["transcript_id"], "Truth")
        if tid.isin(dropped).any():
            raise ValueError(
                "Truth contains dropped targets. Use the index that generated the simulation"
            )
        gid = _ids(data["gene_id"], "Truth genes", unique=False)
        known = tid.map(self.targets)
        if (known.notna() & known.ne(gid)).any():
            raise ValueError("Truth and index disagree about a gene")
        self.truth = pd.Series(_counts(data["observed_annotated_fragments"]).array, index=tid)
        expected = json.loads((truth / "truth_summary.json").read_text())["origin_counts"][
            "annotated"
        ]
        if self.truth.sum() != expected:
            raise ValueError("Annotated truth does not match the library total")
        # Shadow transcripts may be absent from every tool. Estimate-only targets need a gene too.
        extra = ~ids.isin(tid)
        self.genes = pd.concat([pd.Series(gid.array, index=tid), self.targets[extra.to_numpy()]])
        self.genes.index.name = "transcript_id"
        self.end_groups = None
        if end_groups:
            # A truth-only transcript has no reference geometry and remains a singleton.
            labels = dict(zip(ids, targets["end_group"], strict=True))
            union = self.genes.index
            self.end_groups = pd.Series([labels.get(t, t) for t in union], index=union)

    def sequence_groups(self, fasta: Path) -> SequenceGroups:
        """Use full oriented sequences. Sharing a single isoform does not make two genes identical."""
        expected = set(self.targets.index).union(self.aliases)
        labels: dict[bytes, str] = {}
        sequences: dict[str, str] = {}
        with pysam.FastxFile(str(fasta)) as records:
            for record in records:
                name = record.name
                if record.quality is not None or not record.sequence:
                    raise ValueError(f"Expected nonempty transcript FASTA sequences in {fasta}")
                if name in sequences:
                    raise ValueError(f"Transcript FASTA has duplicate identifier {name!r}")
                if name not in expected:
                    raise ValueError(f"Unknown transcript FASTA identifier {name!r}")
                digest = hashlib.sha256(record.sequence.upper().encode("ascii")).digest()
                sequences[name] = labels.setdefault(digest, name)
        missing = expected.difference(sequences)
        if missing:
            raise ValueError(f"Transcript FASTA is missing {len(missing)} identifiers")
        for alias, kept in self.aliases.items():
            if sequences[alias] != sequences[kept]:
                raise ValueError(f"Sequence mismatch for alias {alias!r} and {kept!r}")

        # Keep unindexed truth in its own classes, including shadow transcription. No other
        # transcript can acquire a missing target's ID as its sequence label.
        ids = self.genes.index
        tx = pd.Series([sequences.get(t, t) for t in ids], index=ids)
        profiles = defaultdict(set)
        for gene, label in zip(self.genes, tx, strict=True):
            profiles[gene].add(label)
        groups: dict[frozenset[str], str] = {}
        # Keep the ledger's first-seen order and string dtype. Inferring an index
        # from dict keys can turn a pandas string index into an object index.
        genes = pd.Index(self.genes.unique(), name="gene_id")
        gene_labels = [groups.setdefault(frozenset(profiles[g]), g) for g in genes]
        return SequenceGroups(tx, pd.Series(gene_labels, index=genes))

    def _paired(self, estimate: pd.DataFrame) -> tuple[pd.Series, pd.Series]:
        ids = _ids(estimate["transcript_id"], "Estimate")
        canonical = ids.map(self.aliases).fillna(ids) if self.aliases else ids
        mapped = canonical.map(self.targets)
        if mapped.isna().any():
            raise ValueError(f"Unknown estimated target {ids[mapped.isna()].iloc[0]!r}")
        if "gene_id" in estimate:
            genes = _ids(estimate["gene_id"], "Estimated genes", unique=False)
            # RSEM reports a dropped duplicate's original gene. Collapsing
            # identical exon structures can cross a gene boundary. Check the
            # retained IDs and score each alias at its representative's gene.
            if (ids.eq(canonical) & mapped.ne(genes)).any():
                raise ValueError("Estimate and index disagree about a gene")
        counts = pd.Series(_counts(estimate["count"]).array, index=canonical)
        if not counts.index.is_unique:
            counts = counts.groupby(level=0, sort=False).sum()
        truth = self.truth.reindex(self.genes.index, fill_value=0.0)
        est = counts.reindex(self.genes.index, fill_value=0.0)
        return truth, est

    def _ledger(self, truth: pd.Series, est: pd.Series) -> pd.DataFrame:
        delta = est - truth
        rows = (
            pd.DataFrame(
                {
                    "gene_id": self.genes,
                    "truth": truth,
                    "estimate": est,
                    "excess": delta.clip(lower=0),
                    "deficit": (-delta).clip(lower=0),
                    "silent_mass": est.where(truth == 0, 0.0),
                    "missed_mass": truth.where(est == 0, 0.0),
                }
            )
            .groupby("gene_id", sort=False)
            .sum()
        )
        rows["transcript_l1"] = rows.excess + rows.deficit
        rows["gene_l1"] = (rows.excess - rows.deficit).abs()
        rows["within_gene"] = np.minimum(rows.excess, rows.deficit)
        return rows

    def by_gene(self, estimate: pd.DataFrame) -> pd.DataFrame:
        """Compute one independent error ledger per gene. Only documented aliases can be summed."""
        return self._ledger(*self._paired(estimate))

    def gene_only(self, estimate: pd.DataFrame) -> pd.DataFrame:
        """Score a gene counter on the same truth union without inferring transcript counts."""
        ids = _ids(estimate["gene_id"], "Estimated genes")
        unknown = ~ids.isin(self.targets)
        if unknown.any():
            raise ValueError(f"Unknown estimated gene {ids[unknown].iloc[0]!r}")
        counts = pd.Series(_counts(estimate["count"]).array, index=ids)
        truth = self.truth.reindex(self.genes.index, fill_value=0.0).groupby(self.genes, sort=False).sum()
        truth.index.name = "gene_id"
        est = counts.reindex(truth.index, fill_value=0.0)
        return pd.DataFrame({"truth": truth, "estimate": est, "gene_l1": (est - truth).abs()})

    def totals(self, estimate: pd.DataFrame, groups: SequenceGroups | None = None) -> pd.Series:
        """Keep ID-based errors beside the optional sequence-based sensitivity analysis."""
        truth, est = self._paired(estimate)
        rows = self._ledger(truth, est)
        return self._totals(rows, groups, est - truth)

    def _totals(
        self, rows: pd.DataFrame, groups: SequenceGroups | None, tx_delta: pd.Series | None
    ) -> pd.Series:
        result = rows.sum()
        if self.end_groups is not None and tx_delta is not None:
            labels = self.end_groups
            result["end_group_l1"] = tx_delta.groupby(labels, sort=False).sum().abs().sum()
            members = labels.duplicated(keep=False)
            result["end_group_transcripts"] = members.sum()
            result["end_groups"] = labels[members].nunique()
            n_genes = self.genes[members].groupby(labels[members], sort=False).nunique()
            result["cross_gene_end_groups"] = (n_genes > 1).sum()
        if groups is None:
            return result
        if not groups.genes.index.equals(rows.index):
            raise ValueError("Sequence classes and count targets disagree")
        if tx_delta is not None:
            if not groups.transcripts.index.equals(tx_delta.index):
                raise ValueError("Sequence classes and count targets disagree")
            result["sequence_l1"] = tx_delta.groupby(groups.transcripts, sort=False).sum().abs().sum()
            result["tied_transcripts"] = groups.transcripts.duplicated(keep=False).sum()
        net = rows.estimate - rows.truth
        result["gene_set_l1"] = net.groupby(groups.genes, sort=False).sum().abs().sum()
        result["tied_genes"] = groups.genes.duplicated(keep=False).sum()
        return result


def score_table(comparison: CountComparison, tool: str, path: Path, by_gene: bool, groups=None) -> pd.DataFrame:
    """Expose common gene-level metrics in their own columns, separate from transcript errors."""
    if tool == "featurecounts":
        ledger = comparison.gene_only(read_featurecounts(path))
        tx_delta = None
    else:
        truth, est = comparison._paired(read_estimate(tool, path))
        ledger = comparison._ledger(truth, est)
        tx_delta = est - truth
    net = ledger.estimate - ledger.truth
    ledger["gene_excess"] = net.clip(lower=0)
    ledger["gene_deficit"] = (-net).clip(lower=0)
    ledger["gene_silent"] = ledger.estimate.where(ledger.truth == 0, 0.0)
    ledger["gene_missed"] = ledger.truth.where(ledger.estimate == 0, 0.0)
    # A rank can look good when every tool exceeds the error of assigning no annotated RNA.
    ledger["gene_gain_over_zero"] = ledger.truth - ledger.gene_l1
    if tx_delta is not None:
        ledger["transcript_gain_over_zero"] = ledger.truth - ledger.transcript_l1
    if by_gene:
        return ledger.reset_index()
    return comparison._totals(ledger, groups, tx_delta).to_frame().T


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("index", "truth", "rigel", "salmon", "kallisto"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--rsem", type=Path, help="RSEM sample.isoforms.results")
    parser.add_argument("--featurecounts", type=Path, help="single-sample gene counts")
    detail = parser.add_mutually_exclusive_group()
    detail.add_argument(
        "--by-gene", action="store_true", help="print individual genes instead of totals"
    )
    detail.add_argument(
        "--transcriptome", type=Path, help="include sensitivity scores on the full transcript FASTA"
    )
    parser.add_argument(
        "--end-groups", action="store_true", help="also score index-defined near-end groups"
    )
    args = parser.parse_args()
    if args.by_gene and args.end_groups:
        parser.error("--end-groups can span genes and cannot be used with --by-gene")
    comparison = CountComparison(args.index, args.truth, end_groups=args.end_groups)
    groups = comparison.sequence_groups(args.transcriptome) if args.transcriptome else None
    frames = []
    for tool in ("rigel", "salmon", "kallisto", "rsem", "featurecounts"):
        path = getattr(args, tool)
        if path is None:
            continue
        rows = score_table(comparison, tool, path, args.by_gene, groups)
        rows.insert(0, "tool", tool)
        frames.append(rows)
    pd.concat(frames, ignore_index=True).to_csv(sys.stdout, sep="\t", index=False)


if __name__ == "__main__":
    main()
