"""Bound a paired absolute count error contrast under alternative exact sequence labels.

Keep every molecule and both estimates fixed. Allow integer truth to move among
copies of the same full oriented transcript sequence, including an isoform shared
by genes with different repertoires. Report the original comparison and the
extremes on one common truth per comparison. Negative favors the first method.
Use --allocations for the transcript-level truth attaining each extreme.
With --baseline, compare the change in error between two libraries sharing
exactly the same annotated RNA, using one assignment for all four estimates.
Use repeated --additional arguments to sum contrasts across a block of libraries
with identical realized RNA counts and one common copy allocation.

These are sensitivity bounds for labels in a simulation. Reads can provide
additional locus evidence, for example when the library has genomic context.
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from compare_counts import CountComparison, read_estimate, read_featurecounts


@dataclass
class LabelBounds:
    observed: float
    lower: float
    upper: float
    variable_classes: int
    variable_fragments: int
    lower_truth: pd.Series
    upper_truth: pd.Series


def _optimize(mass, target, family, fixed, estimates, weights):
    """One integer flow per eligible transcript. Each class has a fixed supply."""
    supplies = defaultdict(list)
    incoming = defaultdict(list)
    for i, (f, j) in enumerate(zip(family, target, strict=True)):
        supplies[f].append(i)
        incoming[j].append(i)
    sizes = {f: int(mass[indices].sum()) for f, indices in supplies.items()}
    switches = []
    cost = [0.0] * len(mass)
    upper = [sizes[f] for f in family]
    rows, cols, data, lb, ub = [], [], [], [], []

    def constraint(entries, low, high):
        for col, value in entries:
            rows.append(len(lb))
            cols.append(col)
            data.append(value)
        lb.append(low)
        ub.append(high)

    for f, indices in supplies.items():
        constraint([(i, 1) for i in indices], sizes[f], sizes[f])

    for j, indices in incoming.items():
        # The incoming variable truth y lies between 0 and limit. Each estimate
        # contributes |r-y| with r the estimate minus the immovable truth.
        limit = sum(sizes[f] for f in {family[i] for i in indices})
        # Increments of |r-y| at integer y are constant up to floor(r),
        # across the possible one-count step to ceil(r), and after it.
        # Use integer constraints even when estimated counts are fractional.
        residual = estimates[:, j] - fixed[j]
        cuts = {0, limit}
        for r in residual:
            if 0 < r < limit:
                cuts.update((int(np.floor(r)), int(np.ceil(r))))
        edges = sorted(cuts)
        bands = []
        for lo, hi in zip(edges[:-1], edges[1:], strict=True):
            delta = 1 - 2 * np.clip(residual - lo, 0, 1)
            slot = len(cost)
            cost.append(float(np.dot(weights, delta)))
            upper.append(hi - lo)
            if bands:
                # A later interval can receive counts only after its
                # predecessor is full. This holds for either objective sign.
                prev = bands[-1]
                switch = len(cost)
                switches.append(switch)
                cost.append(0)
                upper.append(1)
                constraint([(slot, 1), (switch, -upper[slot])], -np.inf, 0)
                constraint([(prev, -1), (switch, upper[prev])], -np.inf, 0)
            bands.append(slot)
        constraint([(i, 1) for i in indices] + [(i, -1) for i in bands], 0, 0)

    matrix = coo_matrix((data, (rows, cols)), shape=(len(lb), len(cost))).tocsc()
    # Once interval choices are fixed, all remaining variables are a
    # capacitated flow from sequences to targets to intervals. Supplies
    # and capacities are integral, so an optimal vertex has integer counts.
    # Branch only on switches. Verify the entire rounded flow below.
    integer = np.zeros(len(cost), dtype=np.uint8)
    integer[switches] = 1
    # Independent blocks are connected components of the bipartite graph
    # of variables and constraints. Separating them avoids branching on
    # unrelated sequence families together. Genes shared across families
    # stay in one block.
    size = len(cost) + len(lb)
    graph = coo_matrix(
        (np.ones(len(rows)), (np.asarray(rows) + len(cost), cols)), shape=(size, size)
    )
    _, blocks = connected_components(graph, directed=False)
    variables = defaultdict(list)
    constraints = defaultdict(list)
    for i, group in enumerate(blocks[: len(cost)]):
        variables[group].append(i)
    for i, group in enumerate(blocks[len(cost) :]):
        constraints[group].append(i)
    cost, upper, lb, ub = map(np.asarray, (cost, upper, lb, ub))
    for sign in (1, -1):
        solution = np.empty(len(cost), dtype=np.int64)
        dual = 0.0
        for group, cols_in_block in variables.items():
            active = constraints[group]
            model = LinearConstraint(matrix[:, cols_in_block][active], lb[active], ub[active])
            result = milp(
                sign * cost[cols_in_block],
                integrality=integer[cols_in_block],
                bounds=Bounds(0, upper[cols_in_block]),
                constraints=model,
                options={"mip_rel_gap": 0.0},
            )
            if not result.success:
                raise RuntimeError(f"Label optimization failed: {result.message}")
            bound = result.mip_dual_bound if integer[cols_in_block].any() else result.fun
            if bound is None or not np.isfinite(bound) or not np.isfinite(result.x).all():
                raise RuntimeError("Missing or non-finite solver output")
            rounded = np.rint(result.x).astype(np.int64)
            # Certify each disconnected problem before adding the objectives.
            # Opposite residuals in two blocks must never mask each other.
            primal = sign * np.dot(cost[cols_in_block], rounded)
            if not np.isfinite(primal) or abs(primal - bound) > 1e-5:
                raise RuntimeError(f"Could not certify component {group} against the solver bound")
            solution[cols_in_block] = rounded
            dual += bound
        activity = matrix @ solution
        if (
            (solution < 0).any()
            or (solution > upper).any()
            or (activity < lb).any()
            or (activity > ub).any()
        ):
            raise RuntimeError("Invalid integer allocation")
        value = np.dot(cost, solution)
        if abs(sign * value - dual) > 1e-5:
            raise RuntimeError("Could not certify the assignment against the solver bound")
        yield solution[: len(mass)], value


def label_bounds(
    truth: pd.Series,
    targets: pd.Series,
    sequences: pd.Series,
    first: pd.Series,
    second: pd.Series,
    *,
    baseline: tuple[pd.Series, pd.Series] | None = None,
    additional: Sequence[tuple[pd.Series, pd.Series]] = (),
) -> LabelBounds:
    """Use transcript-indexed truth and labels, and target-indexed estimates.

    For gene scores targets maps transcript to gene. For transcript scores
    it maps each transcript to itself. Optional baseline estimates subtract
    their paired contrast on exactly the same RNA, keeping the assignment fixed
    across doses. Alternatively, add the paired differences for every
    additional library using a single assignment throughout. Include
    unexpressed targets explicitly.
    """
    if not truth.index.is_unique or truth.index.hasnans:
        raise ValueError("Truth needs unique transcript IDs")
    for labels in (targets, sequences):
        if not labels.index.equals(truth.index) or labels.isna().any():
            raise ValueError("Expected one aligned label per transcript")
    counts = truth.to_numpy(dtype=float)
    if not np.isfinite(counts).all() or (counts < 0).any() or (counts != np.floor(counts)).any():
        raise ValueError("Truth requires nonnegative integer fragments")
    if counts.sum() >= 2**53:
        raise ValueError("Count total exceeds floating-point integer precision")
    counts = counts.astype(np.int64)
    target, names = pd.factorize(targets)
    if baseline is not None and additional:
        raise ValueError("Choose a baseline subtraction or an additive panel")
    pairs = [(first, second), *additional]
    if baseline is not None:
        pairs.append(baseline[::-1])
    if any(len(pair) != 2 for pair in pairs):
        raise ValueError("Expected a pair of estimates per library")
    methods = [estimate for pair in pairs for estimate in pair]
    weights = [1, -1] * len(pairs)
    for method in methods:
        if (
            not method.index.is_unique
            or len(method) != len(names)
            or not names.isin(method.index).all()
        ):
            raise ValueError("Estimate must cover the target universe exactly once")
    estimates = np.stack([m.reindex(names).to_numpy(dtype=float) for m in methods])
    if not np.isfinite(estimates.sum()) or (estimates < 0).any():
        raise ValueError("Estimates must be finite and nonnegative")

    def score(values):
        return float(np.dot(weights, np.abs(estimates - values).sum(axis=1)))

    family, _ = pd.factorize(sequences)
    variable = targets.groupby(family, sort=False).transform("nunique").to_numpy() > 1
    variable &= np.bincount(family, weights=counts)[family] > 0
    fixed = np.bincount(target[~variable], weights=counts[~variable], minlength=len(names))
    total = np.bincount(target, weights=counts, minlength=len(names))
    observed = score(total)
    truth_int = pd.Series(counts, index=truth.index)
    if not variable.any():
        return LabelBounds(observed, observed, observed, 0, 0, truth_int, truth_int.copy())

    solutions = []
    for x, change in _optimize(
        counts[variable], target[variable], family[variable], fixed, estimates, weights
    ):
        allocation = truth_int.copy()
        allocation.iloc[np.flatnonzero(variable)] = x
        value = score(np.bincount(target, weights=allocation, minlength=len(names)))
        if abs(value - score(fixed) - change) > 1e-5:
            raise RuntimeError("Reconstructed error disagrees with the optimization")
        solutions.append((value, allocation))
    (low, left), (high, right) = solutions
    if low > observed + 1e-5 or high < observed - 1e-5:
        raise RuntimeError("The bounds exclude the supplied truth")
    return LabelBounds(
        observed,
        low,
        high,
        len(np.unique(family[variable])),
        int(counts[variable].sum()),
        left,
        right,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("index", "truth", "transcriptome"):
        parser.add_argument("--" + name, type=Path, required=True)
    for side in ("first", "second"):
        parser.add_argument(
            "--" + side,
            nargs=2,
            required=True,
            metavar=("TOOL", "PATH"),
            help="rigel, salmon, kallisto, rsem or featurecounts and its count path",
        )
    parser.add_argument("--allocations", type=Path, help="new TSV with both attaining assignments")
    panel = parser.add_mutually_exclusive_group()
    panel.add_argument(
        "--baseline",
        nargs=3,
        type=Path,
        metavar=("TRUTH", "FIRST_PATH", "SECOND_PATH"),
        help="subtract the contrast at the baseline dose with the same RNA truth and tools",
    )
    panel.add_argument(
        "--additional",
        nargs=3,
        type=Path,
        action="append",
        default=[],
        metavar=("TRUTH", "FIRST_PATH", "SECOND_PATH"),
        help="add this library to a shared-truth contrast sum (repeatable)",
    )
    args = parser.parse_args()
    comparison = CountComparison(args.index, args.truth)
    sequences = comparison.sequence_groups(args.transcriptome).transcripts
    genes = comparison.genes
    truth = comparison.truth.reindex(genes.index, fill_value=0)

    other = [args.baseline] if args.baseline else args.additional
    for path, _, _ in other:
        member = CountComparison(args.index, path)
        if not (
            member.genes.sort_index().equals(genes.sort_index())
            and member.truth.reindex(genes.index, fill_value=0).equals(truth)
        ):
            kind = "baseline" if args.baseline else "additional library"
            raise ValueError(f"The {kind} {path} must have the same annotated RNA truth")

    def read(tool, path):
        if tool == "featurecounts":
            return {"gene": comparison.gene_only(read_featurecounts(Path(path))).estimate}
        if tool not in ("rigel", "salmon", "kallisto", "rsem"):
            parser.error(f"Unknown tool {tool!r}")
        _, tx = comparison._paired(read_estimate(tool, Path(path)))
        return {"gene": tx.groupby(genes, sort=False).sum(), "transcript": tx}

    a, b = read(*args.first), read(*args.second)
    panel_counts = [(read(args.first[0], x), read(args.second[0], y)) for _, x, y in other]
    rows, tables = [], []
    for endpoint in sorted(a.keys() & b.keys()):
        labels = genes if endpoint == "gene" else genes.index.to_series()
        pairs = [(first[endpoint], second[endpoint]) for first, second in panel_counts]
        result = label_bounds(
            truth, labels, sequences, a[endpoint], b[endpoint],
            baseline=pairs[0] if args.baseline else None,
            additional=pairs if args.additional else (),
        )
        rows.append(
            {
                "endpoint": endpoint,
                "measure": "increment" if args.baseline else ("panel_sum" if args.additional else "absolute"),
                "first": args.first[0],
                "second": args.second[0],
                "observed": result.observed,
                "lower": result.lower,
                "upper": result.upper,
                "variable_classes": result.variable_classes,
                "variable_fragments": result.variable_fragments,
            }
        )
        if args.allocations:
            tables.append(
                pd.DataFrame(
                    {
                        "endpoint": endpoint,
                        "transcript_id": truth.index,
                        "target": labels,
                        "sequence": sequences,
                        "truth": truth,
                        "lower_truth": result.lower_truth,
                        "upper_truth": result.upper_truth,
                    }
                )
            )
    if args.allocations:
        pd.concat(tables).to_csv(args.allocations, mode="x", index=False, sep="\t")
    pd.DataFrame(rows).to_csv(sys.stdout, index=False, sep="\t")


if __name__ == "__main__":
    main()
