"""Attribute a change in transcript count error to gene totals and isoform proportions.

Supply two estimates for the same simulated library and its realized annotated truth.
Use the same TOOL PATH forms as paired_bounds.py. Either estimate can be a Rigel
output directory, Salmon quant.sf, kallisto abundance.tsv or RSEM isoforms.results.
The TSV has one row per gene. Positive effects mean more absolute error after the
change. The swaps are arithmetic diagnostics, with no assumption that a fragment
assignment could realize the hybrid counts.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from compare_counts import CountComparison, read_estimate


def compare(comparison: CountComparison, before: pd.DataFrame, after: pd.DataFrame) -> pd.DataFrame:
    """Average the effects of each change when made first and when made last."""
    truth, a = comparison._paired(before)
    _, b = comparison._paired(after)
    genes = comparison.genes
    totals = pd.DataFrame({"before": a, "after": b}).groupby(genes, sort=False).transform("sum")

    def rescale(source, target, old, new):
        # With no source proportions, take the target's. Equal totals are
        # already at the requested scale, including genes absent in both runs.
        scaled = source.div(old.where(old > 0)) * new
        return scaled.where(old > 0, target).where(old != new, source)

    new_split = rescale(b, a, totals.after, totals.before)
    new_mass = rescale(a, b, totals.before, totals.after)
    rows = pd.DataFrame({
        "truth": truth,
        "before": a,
        "after": b,
        "movement": (b - a).abs(),
        "net_before": a - truth,
        "net_after": b - truth,
        "transcript_l1_before": (a - truth).abs(),
        "transcript_l1_after": (b - truth).abs(),
        "split_only": (new_split - truth).abs(),
        "mass_only": (new_mass - truth).abs(),
    })
    result = rows.groupby(genes, sort=False).sum()
    result.index.name = "gene_id"
    result["gene_l1_before"] = result.pop("net_before").abs()
    result["gene_l1_after"] = result.pop("net_after").abs()
    start, end = result.transcript_l1_before, result.transcript_l1_after
    split_loss = result.pop("split_only")
    mass_loss = result.pop("mass_only")
    result["split_first"] = split_loss - start
    result["mass_last"] = end - split_loss
    result["mass_first"] = mass_loss - start
    result["split_last"] = end - mass_loss
    result["split_effect"] = (result.split_first + result.split_last) / 2
    result["mass_effect"] = (result.mass_first + result.mass_last) / 2
    result["interaction"] = result.split_last - result.split_first
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", type=Path, required=True)
    parser.add_argument("--truth", type=Path, required=True)
    for side in ("before", "after"):
        parser.add_argument("--" + side, nargs=2, metavar=("TOOL", "PATH"), required=True)
    args = parser.parse_args()
    for tool, _ in (args.before, args.after):
        if tool not in ("rigel", "salmon", "kallisto", "rsem"):
            parser.error(f"Expected a transcript quantifier, got {tool!r}")
    comparison = CountComparison(args.index, args.truth)
    a, b = (read_estimate(tool, Path(path)) for tool, path in (args.before, args.after))
    compare(comparison, a, b).to_csv(sys.stdout, sep="\t")


if __name__ == "__main__":
    main()
