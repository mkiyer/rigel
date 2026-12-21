"""How much does a library constrain the split among RNA rates?

Run Rigel once with default calibration, the pooled RNA prior, fractional
assignment and MAP Newton. Supply retained annotated transcript IDs.

--groups (TSV headed group and transcript_id) searches each small set for
four distinct score profiles with the same two scores per unit on either
side. The exchange moves rate between pairs in proportion
to the reported effective lengths within each pair. The reported loss_upper
applies in either direction as long as rates stay nonnegative. A missing
pattern gives no guarantee about other ways the rates could trade off.

--pairs (TSV headed first and second) asks about each pair alone.

Hold the pair total positive and every other rate fixed. For one fragment
the likelihood at fraction x on the first member is

    background + total * (a*x + b*(1-x)).

Here a and b are the candidate likelihoods divided by EM effective length.
Moving down to x can only lose on rows with a > b. The loss is largest with
zero background and an initial fraction of one. It is then at most

    -log(x + (1-x)*exp(-d)),    d = log(a/b).

An exclusive or direct observation costs at most -log(x). Moving up to x
uses the reverse bound. The pooled prior and Poisson penalty stay constant.
The larger sum bounds the loss from ANY starting split, including a maximizer.
This concerns the full MAP objective before any support restriction. It does
not require a converged fit. Calibration and retained candidates stay fixed.

The TSV gives a sufficient interval [low, high] for x at the requested loss.
An inconclusive bound leaves the endpoints blank. It cannot establish that
the split is well determined. A pair with zero total rate has no split.
Only objective loss is bounded. Neither confidence levels nor ranges of
assigned counts follow. Do not combine simultaneous transfers.
"""

from __future__ import annotations

import argparse
import csv
import heapq
import math
import sys
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, groupby
from operator import itemgetter
from pathlib import Path
from unittest.mock import patch

import numpy as np


@dataclass(frozen=True)
class Direction:
    """Observations favouring one member. Equal log advantages share a term."""

    exclusive: float
    differences: np.ndarray
    multiplicity: np.ndarray

    @classmethod
    def from_scores(cls, exclusive: float, contrast: np.ndarray) -> Direction:
        d, n = np.unique(contrast[contrast > 0], return_counts=True)
        return cls(exclusive, d, n)

    def cost(self, moved: float) -> float:
        """Upper bound in nats at a fraction 1 - moved on this member."""
        if not 0 <= moved <= 1:
            raise ValueError("moved must lie in [0, 1]")
        if moved == 0:
            return 0.0
        d = self.differences
        if moved == 1:
            return math.inf if self.exclusive else math.fsum(d * self.multiplicity)
        solo = -math.log1p(-moved)
        # Preserve tiny advantages. At a large advantage and a nearly complete
        # transfer, 1 - exp(-d) may already have rounded to one. Add the two
        # surviving terms in log space there.
        terms = -np.log1p(moved * np.expm1(-d))
        if moved > 0.5:
            far = d > 0.5
            terms[far] = -np.logaddexp(-solo, math.log(moved) - d[far])
        return self.exclusive * solo + math.fsum(terms * self.multiplicity)

    def allowed_motion(self, budget: float) -> float:
        """Keep the feasible endpoint, bisecting to absolute binary64 precision."""
        if self.cost(1.0) <= budget:
            return 1.0
        low, high = 0.0, 1.0
        for _ in range(sys.float_info.mant_dig):
            mid = (low + high) / 2
            if self.cost(mid) <= budget:
                low = mid
            else:
                high = mid
        return low


@dataclass(frozen=True)
class Evidence:
    first: Direction
    second: Direction
    shared: int

    def interval(self, budget: float) -> tuple[float, float] | None:
        """Sufficient interval for the fraction on the first transcript."""
        if not math.isfinite(budget) or budget < 0:
            raise ValueError("loss budget must be finite and nonnegative")
        movement = self.first.allowed_motion(budget)
        low = 1.0 - movement
        if 1.0 - low > movement:
            low = math.nextafter(low, 1.0)
        high = self.second.allowed_motion(budget)
        return (low, high) if low <= high else None


def _log_ratio(a: float, b: float) -> float:
    """Take the length difference before the logarithm when the lengths are close."""
    if a < b:
        return -_log_ratio(b, a)
    if a - b <= b:
        return math.log1p((a - b) / b)
    return math.log(a) - math.log(b)


@dataclass(frozen=True)
class _Column:
    rows: np.ndarray
    scores: np.ndarray
    direct: float
    length: float

    @property
    def supported(self) -> bool:
        return self.length > 0 and (self.direct > 0 or len(self.rows) > 0)

    def events(self, label):
        for row, score in zip(self.rows, self.scores, strict=True):
            yield row, score, label


def _column(part, label, lengths, direct) -> _Column:
    length = float(lengths[label])
    count = math.fsum(direct[label])
    if not math.isfinite(length) or length < 0 or not math.isfinite(count) or count < 0:
        raise ValueError("invalid effective length or direct count")
    where = np.flatnonzero(part.t_indices == label)
    scores = part.log_liks.take(where).astype(np.float64)
    rows = np.searchsorted(part.offsets, where, side="right") - 1
    if np.any(np.diff(rows) <= 0) or np.isnan(scores).any() or np.isposinf(scores).any():
        raise ValueError("repeated candidate or invalid log score")
    ok = np.isfinite(scores)
    return _Column(rows[ok], scores[ok], count, length)


def evidence(part, first: int, second: int, lengths, direct) -> Evidence | None:
    """Read one validated locus partition with the pooled RNA prior."""
    if first == second or min(first, second) < 0:
        raise ValueError("two distinct nonnegative transcript indices are required")

    a = _column(part, first, lengths, direct)
    b = _column(part, second, lengths, direct)
    if not a.supported or not b.supported:
        return None
    shared, u, v = np.intersect1d(a.rows, b.rows, assume_unique=True, return_indices=True)
    signed = (a.scores[u] - b.scores[v]) + _log_ratio(b.length, a.length)
    return Evidence(
        Direction.from_scores(a.direct + (len(a.rows) - len(shared)), signed),
        Direction.from_scores(b.direct + (len(b.rows) - len(shared)), -signed),
        len(shared),
    )


def _annotated_ids(index):
    tx = index.t_df
    ids = tx.loc[~tx.is_synthetic.astype(bool), ["t_id", "t_index"]].set_index("t_id").t_index
    if not ids.index.is_unique:
        raise ValueError("annotated transcript IDs must be unique")
    return ids


def read_pairs(path: Path, index) -> list[tuple[str, str, int, int]]:
    """Require two different retained labels and only one row per unordered pair."""
    ids = _annotated_ids(index)
    pairs, seen = [], set()
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        if next(reader, None) != ["first", "second"]:
            raise ValueError(f"{path} needs a TSV header of first and second")
        for row in reader:
            if len(row) != 2 or row[0] == row[1] or any(name not in ids for name in row):
                raise ValueError(
                    f"{path}:{reader.line_num} needs two distinct retained annotated IDs"
                )
            key = frozenset(row)
            if key in seen:
                raise ValueError(f"{path}:{reader.line_num} repeats a transcript pair")
            seen.add(key)
            a, b = row
            pairs.append((a, b, int(ids[a]), int(ids[b])))
    if not pairs:
        raise ValueError(f"{path} has no transcript pairs")
    return pairs


def _report(estimator, parts, pairs, budget):
    loci = estimator.locus_id_per_transcript
    for a, b, i, j in pairs:
        row = dict(
            first=a,
            second=b,
            first_locus=loci[i],
            second_locus=loci[j],
            loss_nats=budget,
            status="",
            shared=None,
            first_only=None,
            second_only=None,
            loss_to_first=None,
            loss_to_second=None,
            low=None,
            high=None,
        )
        if min(loci[i], loci[j]) < 0:
            row["status"] = "no_locus"
        elif loci[i] != loci[j]:
            row["status"] = "different_loci"
        if row["status"]:
            yield row
            continue

        if loci[i] not in parts:
            raise RuntimeError(f"missing partition for locus {loci[i]}")
        pair = evidence(
            parts[loci[i]],
            i,
            j,
            estimator._t_eff_len_em,
            estimator.unambig_counts,
        )
        if pair is None:
            row["status"] = "no_support"
            yield row
            continue

        # Moving all mass to the first member can lose only on rows favouring the second.
        row.update(
            shared=pair.shared,
            first_only=pair.first.exclusive,
            second_only=pair.second.exclusive,
            loss_to_first=pair.second.cost(1),
            loss_to_second=pair.first.cost(1),
        )
        interval = pair.interval(budget)
        if interval is None:
            row["status"] = "inconclusive"
        else:
            row.update(status="interval", low=interval[0], high=interval[1])
        yield row


def read_groups(path: Path, index) -> dict[str, dict[str, int]]:
    """Read small nominated sets and preserve group order."""
    ids = _annotated_ids(index)
    groups: dict[str, dict[str, int]] = {}
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        if next(reader, None) != ["group", "transcript_id"]:
            raise ValueError(f"{path} needs a TSV header of group and transcript_id")
        for row in reader:
            if len(row) != 2 or not row[0].strip() or row[1] not in ids:
                raise ValueError(
                    f"{path}:{reader.line_num} needs a group and retained annotated ID"
                )
            group, name = row
            labels = groups.setdefault(group, {})
            if name in labels:
                raise ValueError(f"{path}:{reader.line_num} repeats a group member")
            labels[name] = int(ids[name])
    if not groups or any(len(labels) < 4 for labels in groups.values()):
        raise ValueError(f"{path} needs at least four transcript IDs per group")
    return groups


def _quartets(columns: dict[str, _Column]):
    """Find pairs whose multiset of scores agrees on every unit, including absence."""
    if len(columns) < 4:
        return
    # Each (unit, score) occurs on a subset of the labels. Repeated subsets
    # impose the same condition. Store just one bit per distinct subset.
    events = heapq.merge(*(col.events(name) for name, col in columns.items()))
    patterns = {
        frozenset(label for _, _, label in items) for _, items in groupby(events, itemgetter(0, 1))
    }
    bits = dict.fromkeys(columns, 0)
    for j, pattern in enumerate(patterns):
        for label in pattern:
            bits[label] |= 1 << j

    # Union records at least one match and intersection records two. Require
    # four distinct profiles to isolate what pair comparisons can miss.
    seen = defaultdict(list)
    for c, d in combinations(sorted(bits), 2):
        if bits[c] == bits[d]:
            continue
        key = (bits[c] | bits[d], bits[c] & bits[d])
        for a, b in seen[key]:
            if len({bits[k] for k in (a, b, c, d)}) == 4:
                yield a, b, c, d
        seen[key].append((c, d))


def _loss_bound(lengths: list[float], n_units: int) -> float:
    """Upper bound for any feasible exchange of two length-weighted mixtures.

    Within a pair use rate shares L_i/(L_i + L_j). On each affected unit
    the numerator sum(exp(score_i)) agrees across the two pairs, leaving
    only the ratio of the two length sums. Other contributions are fixed
    and nonnegative, so the loss is at most |log(A/B)| per affected unit.
    Use log(1+x) <= x with exact sums of the input doubles. A difference
    smaller than a rounding unit in A or B can still matter.
    """
    a, b, c, d = map(Fraction, lengths)
    left, right = a + b, c + d
    bound = n_units * abs(left - right) / min(left, right)
    if bound > sys.float_info.max:
        return math.inf
    upper = float(bound)
    return math.nextafter(upper, math.inf) if upper < bound else upper


def _group_report(estimator, parts, groups, budget):
    """Keep loci separate. Require a pooled RNA prior and zero direct counts."""
    for group, labels in groups.items():
        by_locus = defaultdict(dict)
        for name, idx in labels.items():
            by_locus[estimator.locus_id_per_transcript[idx]][name] = idx
        for locus, members in sorted(by_locus.items()):
            columns = {}
            if locus >= 0:
                if locus not in parts:
                    raise RuntimeError(f"missing partition for locus {locus}")
                for name, idx in members.items():
                    col = _column(
                        parts[locus], idx, estimator._t_eff_len_em, estimator.unambig_counts
                    )
                    if col.supported and col.direct == 0:
                        columns[name] = col
            base = dict(
                group=group,
                locus=locus,
                members=len(members),
                eligible=len(columns),
                loss_nats=budget,
                status="no_locus" if locus < 0 else "no_pattern",
                first=None,
                second=None,
                third=None,
                fourth=None,
                length_first=None,
                length_second=None,
                length_third=None,
                length_fourth=None,
                units=None,
                loss_upper=None,
            )
            found = False
            for a, b, c, d in _quartets(columns):
                lengths = [columns[k].length for k in (a, b, c, d)]
                n = len(np.union1d(columns[a].rows, columns[b].rows))
                upper = _loss_bound(lengths, n)
                found = True
                yield dict(
                    base,
                    first=a,
                    second=b,
                    third=c,
                    fourth=d,
                    length_first=lengths[0],
                    length_second=lengths[1],
                    length_third=lengths[2],
                    length_fourth=lengths[3],
                    units=n,
                    loss_upper=upper,
                    status="bounded" if upper <= budget else "inconclusive",
                )
            if not found:
                yield base


def config(threads: int):
    from rigel.config import BamScanConfig, CalibrationConfig, EMConfig, PipelineConfig

    return PipelineConfig(
        scan=BamScanConfig(total_threads=threads),
        calibration=CalibrationConfig(n_threads=threads),
        em=EMConfig(assignment_mode="fractional", mode="vbem", n_threads=threads),
    )


def measure(bam, index, cfg, targets, budget, *, report=_report):
    """Read the validated CSR during this single CLI run, without retaining it."""
    from rigel.estimator import AbundanceEstimator
    from rigel.pipeline import run_pipeline

    original = AbundanceEstimator.run_batch_locus_em_partitioned
    rows = None

    def record(estimator, partitions, *args, **kwargs):
        nonlocal rows
        if rows is not None or kwargs.get("rna_prior_weight") is not None:
            raise RuntimeError("expected a single EM batch with a pooled RNA prior")
        result = original(estimator, partitions, *args, **kwargs)
        by_id = {p.locus_id: p for p in partitions}
        rows = list(report(estimator, by_id, targets, budget))
        return result

    with patch.object(AbundanceEstimator, "run_batch_locus_em_partitioned", record):
        result = run_pipeline(bam, index, cfg)
    if rows is None:
        if result.estimator.locus_results:
            raise RuntimeError("the pipeline solved loci without recording their inputs")
        rows = list(report(result.estimator, {}, targets, budget))
    return result, rows


def main(argv=None) -> None:
    from rigel.index import IndexLoadError, TranscriptIndex

    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--index", required=True, type=Path)
    parser.add_argument("--bam", required=True, type=Path, help="name-collated paired-end BAM")
    targets = parser.add_mutually_exclusive_group(required=True)
    targets.add_argument("--pairs", type=Path, help="TSV with columns first and second")
    targets.add_argument("--groups", type=Path, help="TSV with columns group and transcript_id")
    parser.add_argument(
        "--loss-nats", required=True, type=float, help="nonnegative objective loss budget"
    )
    parser.add_argument("--threads", default=1, type=int)
    args = parser.parse_args(argv)
    if not math.isfinite(args.loss_nats) or args.loss_nats < 0:
        parser.error("--loss-nats must be finite and nonnegative")
    if args.threads < 1:
        parser.error("--threads must be positive")
    try:
        cfg = config(args.threads)
        index = TranscriptIndex.load(args.index)
        if args.groups:
            labels = read_groups(args.groups, index)
            report = _group_report
        else:
            labels = read_pairs(args.pairs, index)
            report = _report
        _, rows = measure(args.bam, index, cfg, labels, args.loss_nats, report=report)
    except (IndexLoadError, OSError, ValueError, csv.Error) as error:
        parser.error(str(error))
    writer = csv.DictWriter(
        sys.stdout, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
