"""Bound the expected two-label error for nested transcript ends in a uniform-start simulation.

One pair per decision. Known total fragment count, no cross-gene, visit or read-name information.
The five possible long-transcript fractions have equal prior weight. See scripts/README.md for
the observation model and derivation. The results describe repeated draws.
"""

import argparse
import math
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.stats import binom


@dataclass(frozen=True)
class Risk:
    mark_probability: float
    pure_long_no_marks: float
    oracle_lower_l1: float
    marks_only_l1: float


def _size(x: int, name: str) -> int:
    if (
        isinstance(x, (bool, np.bool_))
        or not isinstance(x, (int, np.integer))
        or not 0 <= int(x) <= 2**31 - 1
    ):
        raise ValueError(f"{name} must be a nonnegative 32-bit integer")
    return int(x)


def insert_law(mean: float, sd: float, low: int, high: int) -> tuple[np.ndarray, np.ndarray]:
    """Round a normal draw to the nearest integer and clip it, including both tails."""
    low, high = _size(low, "min insert"), _size(high, "max insert")
    if not (math.isfinite(mean) and math.isfinite(sd) and sd > 0 and 0 < low <= high):
        raise ValueError("need a finite mean, positive finite sd and 1 <= min <= max")
    # This design probe materializes the insert law. Reject accidental
    # chromosome-sized ranges before allocating a dense array.
    if high - low >= 1_000_000:
        raise ValueError("the insert range must contain at most one million sizes")
    lengths = np.arange(low, high + 1, dtype=np.int64)
    with np.errstate(over="ignore"):
        edges = (lengths[:-1] + 0.5 - mean) / sd
    # Difference the smaller tail to retain rare long fragments.
    left = np.diff(np.r_[0.0, ndtr(edges), 1.0])
    right = -np.diff(np.r_[1.0, ndtr(-edges), 0.0])
    return lengths, np.where(lengths <= mean, left, right)


def _loss_bounds(counts: np.ndarray, p: float, hellinger_sq: float) -> tuple[float, float]:
    """Average L1 over the equally likely count hypotheses, per library."""
    # Given M, couple the long-origin subsets of the unmarked reads
    # by a single random permutation. Only |K-J| length laws can differ.
    # TV <= sqrt(1 - affinity**(2*|K-J|)). Rationalize 1 - TV.
    delta = np.abs(counts[:, None] - counts)
    log_affinity_sq = 2.0 * delta * math.log1p(-hellinger_sq)
    overlap = np.exp(log_affinity_sq) / (1.0 + np.sqrt(-np.expm1(log_affinity_sq)))

    # Above the second largest K the marker count identifies the pure
    # long case with certainty. Process the rest in bounded slices.
    stop = int(counts[-2]) + 1
    lower = upper = 0.0
    for start in range(0, stop, 65_536):
        m = np.arange(start, min(stop, start + 65_536))
        joint = binom.pmf(m, counts[:, None], p) / len(counts)
        for cut, gap in enumerate(np.diff(counts), 1):
            left, right = joint[:cut], joint[cut:]
            a, b = left.sum(axis=0), right.sum(axis=0)
            # A posterior median minimizes mistakes at every cut simultaneously.
            upper += 2 * gap * np.minimum(a, b).sum()
            # Lower-bound the conditional mixture overlap with the average
            # pairwise overlap. min(a,b)/(a*b) = 1/max(a,b) when both are positive.
            scale = np.maximum(a, b)
            normalized = left / np.where(scale > 0, scale, 1.0)
            common = normalized.T @ overlap[:cut, cut:]
            lower += 2 * gap * (common * right.T).sum()
    if hellinger_sq == 0.0:
        return float(upper), float(upper)
    return float(lower), float(upper)


def end_risk(length: int, gap: int, depth: int, inserts: tuple[np.ndarray, np.ndarray]) -> Risk:
    """Use the 0, 10, 50, 90 and 100 percent rotation, averaged over the five compositions."""
    length, gap, depth = (
        _size(length, "length"),
        _size(gap, "gap"),
        _size(depth, "depth"),
    )
    if length < 1 or depth <= 0 or depth % 10:
        raise ValueError(
            "need positive length, nonnegative gap and depth a positive multiple of ten"
        )
    sizes, law = inserts
    if (
        sizes.ndim != 1
        or law.shape != sizes.shape
        or not np.issubdtype(sizes.dtype, np.integer)
        or np.any((sizes < 1) | (sizes > length))
        or law.dtype.kind not in "fiu"
        or not np.isfinite(law).all()
        or (law < 0).any()
        or not math.isclose(math.fsum(law), 1.0, rel_tol=1e-13)
    ):
        raise ValueError(
            "need a probability law for integer insert sizes that fit the shorter transcript"
        )
    common = length + 1 - sizes.astype(np.int64, copy=False)
    law = law.astype(np.float64, copy=False) / math.fsum(law)
    mark = gap / (common + gap)
    p = math.fsum(law * mark)
    # Given a common start, a long-origin insert has law Q proportional
    # to P(f) * (1 - mark(f)). Compute 1 - affinity(P,Q) without cancellation.
    # Use direct probabilities for both events to retain the smaller tail.
    remaining = common / (common + gap)
    q = math.fsum(law * remaining)
    ratio = remaining / q
    hellinger_sq = 0.5 * math.fsum(law * np.square(np.sqrt(ratio) - 1.0))
    counts = (depth // 10) * np.array([0, 1, 5, 9, 10], dtype=np.int64)
    lower, upper = _loss_bounds(counts, p, hellinger_sq)
    log_no_mark = math.log1p(-p) if p <= 0.5 else math.log(q)
    return Risk(p, math.exp(depth * log_no_mark), lower, upper)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path, help="TSV with group, length, gap and depth columns")
    parser.add_argument("--insert-mean", type=float, required=True)
    parser.add_argument("--insert-sd", type=float, required=True)
    parser.add_argument("--min-insert", type=int, required=True)
    parser.add_argument("--max-insert", type=int, required=True)
    args = parser.parse_args(argv)

    try:
        inserts = insert_law(args.insert_mean, args.insert_sd, args.min_insert, args.max_insert)
        fields = ["group", "length", "gap", "depth"]
        pairs = pd.read_table(
            args.panel, usecols=fields, dtype={"group": str}, keep_default_na=False
        )
        if pairs.empty or not pairs.group.is_unique or pairs.group.str.strip().eq("").any():
            raise ValueError("need one row per distinct nonempty group")
        if any(not pd.api.types.is_integer_dtype(pairs[k]) for k in fields[1:]):
            raise ValueError("length, gap and depth must be integers")
        rows = [asdict(end_risk(t.length, t.gap, t.depth, inserts)) for t in pairs.itertuples()]
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    pairs.join(pd.DataFrame(rows)).to_csv(sys.stdout, sep="\t", index=False)


if __name__ == "__main__":
    main()
