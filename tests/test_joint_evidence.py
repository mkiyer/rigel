"""Can four distinct emission profiles support two equivalent mixtures?"""

from __future__ import annotations

import csv
import io
import math
from fractions import Fraction
from itertools import combinations
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import split_evidence as splits
from rigel.sim import GDNAConfig, ReadSimConfig, Scenario


def _crossing(scores, lengths=(7, 13, 9, 11), direct=(), loci=(0, 0, 0, 0)):
    scores = np.array(scores, dtype=np.float32)
    n, k = scores.shape
    part = SimpleNamespace(
        offsets=k * np.arange(n + 1), t_indices=np.tile(np.arange(k), n), log_liks=scores.ravel()
    )
    counts = np.zeros((k, 2))
    counts[list(direct), 0] = 1
    est = SimpleNamespace(
        _t_eff_len_em=np.array(lengths),
        unambig_counts=counts,
        locus_id_per_transcript=np.array(loci),
    )
    return est, {0: part}


def _report(est, parts, budget=0):
    return list(splits._group_report(est, parts, {"test": dict(a=0, b=1, c=2, d=3)}, budget))


MISSING = -math.inf
ENDS = [
    [0, MISSING, 0, MISSING],
    [0, MISSING, MISSING, 0],
    [MISSING, 0, 0, MISSING],
    [MISSING, 0, MISSING, 0],
]


def test_two_starts_and_two_ends_have_an_exchange_without_a_single_alias():
    extra = [[-1, -2, -2, -1], [-4] * 4, [-4] * 4, [MISSING] * 4]
    est, parts = _crossing([*ENDS, *extra])
    for i, j in combinations(range(4), 2):
        pair = splits.evidence(parts[0], i, j, est._t_eff_len_em, est.unambig_counts)
        assert pair.interval(0) is None
    (row,) = _report(est, parts)
    assert (row["first"], row["second"], row["third"], row["fourth"]) == tuple("abcd")
    assert row["status"] == "bounded" and row["loss_upper"] == 0
    assert row["units"] == 7


def test_a_single_distinguishing_unit_or_direct_observation_breaks_the_exchange():
    for est, parts in (
        _crossing(ENDS, direct=[2]),
        _crossing([*ENDS, [-1, -1, -1, -1.00001]]),
        _crossing([*ENDS, [0, MISSING, MISSING, MISSING]]),
        _crossing(ENDS, lengths=(7, 13, 9, 0)),
        _crossing(np.array(ENDS)[:, [0, 1, 1, 0]]),
    ):
        (row,) = _report(est, parts)
        assert row["status"] == "no_pattern" and row["loss_upper"] is None


def test_unequal_length_cost_bounds_both_transfers_with_other_rates_fixed():
    lengths = np.array([7, 13, 9, 12], dtype=float)
    log_scores = [*ENDS, [-1, -2, -2, -1]]
    est, parts = _crossing(log_scores, lengths)
    (row,) = _report(est, parts)
    assert row["status"] == "inconclusive"
    loss = row["loss_upper"]
    assert loss == pytest.approx(5 / 20)
    assert _report(est, parts, loss)[0]["status"] == "bounded"

    design = np.exp(log_scores) / lengths
    left, right = lengths.copy(), lengths.copy()
    left[2:] = right[:2] = 0
    for other in (np.zeros(4), np.array([2, 5, 13, 7])):
        for background in (0, 1.5):
            values = []
            for t in np.linspace(0, 1, 9):
                mix = t * left / left.sum() + (1 - t) * right / right.sum()
                values.append(np.log(background + design @ (other + 17 * mix)).sum())
            assert 0 < max(values) - min(values) <= loss


@pytest.mark.parametrize("x", [1.0, 1e-300, 1e300])
def test_equal_rounded_sums_do_not_prove_an_exact_exchange(x):
    upper = math.nextafter(x, math.inf)
    a, b = (x, upper) if x + upper == 2 * x else (upper, x)
    assert a + b == 2 * a
    value = splits._loss_bound([a, b, a, a], 113)
    assert value > 0
    cost = (
        Fraction(113)
        * abs(Fraction(a) - Fraction(b))
        / min(Fraction(a) + Fraction(b), 2 * Fraction(a))
    )
    assert Fraction(math.nextafter(value, 0)) < cost <= Fraction(value)


def test_exchange_search_matches_explicit_score_lists_with_missing_entries():
    rng = np.random.default_rng(779)
    found = 0
    for _ in range(24):
        values = rng.choice([MISSING, 0.0, 3.5], (4, 12))
        # Add a second pair with the scores exchanged on some units.
        values[::2, 2:4] = values[::2, :2]
        values[1::2, 2:4] = values[1::2, 1::-1]
        columns = {}
        for i, v in enumerate(values.T):
            use = np.isfinite(v)
            if use.any():
                columns[i] = splits._Column(np.flatnonzero(use), v[use], direct=0, length=1.0)
        expected = set()
        for (i, j), (k, m) in combinations(combinations(columns, 2), 2):
            if len({tuple(values[:, t]) for t in (i, j, k, m)}) != 4:
                continue
            if all(sorted([v[i], v[j]]) == sorted([v[k], v[m]]) for v in values):
                expected.add((i, j, k, m))
        assert sorted(splits._quartets(columns)) == sorted(expected)
        found += len(expected)
    assert found > 10


def test_a_group_requires_four_distinct_annotated_members(tmp_path):
    tx = pd.DataFrame(dict(t_id=list("abcde"), is_synthetic=[0] * 4 + [1], t_index=range(5)))
    labels = SimpleNamespace(t_df=tx)
    path = tmp_path / "sets.tsv"
    header = "group\ttranscript_id\n"
    lines = "".join(f"cross\t{k}\n" for k in "dcba")
    for text in (
        "",
        lines,
        header,
        header + lines.removeprefix("cross\td\n"),
        header + lines + "cross\ta\n",
        header + lines + "cross\te\n",
    ):
        path.write_text(text)
        with pytest.raises(ValueError):
            splits.read_groups(path, labels)


def test_short_fragments_identify_the_ends_separately(tmp_path, capsys):
    scenario = Scenario("quartet", genome_length=6500, seed=404, work_dir=tmp_path / "sim")
    # Each fragment can see at most one alternative exon. Each choice
    # of first exon occurs with each choice of last exon.
    scenario.add_gene(
        "g",
        "+",
        [
            {
                "t_id": name,
                "abundance": 25,
                "exons": [(start, start + 400), (1700, 2700), (end, end + 400)],
            }
            for name, start, end in [
                ("a", 150, 3500),
                ("b", 900, 4500),
                ("c", 150, 4500),
                ("d", 900, 3500),
            ]
        ],
    )
    sim = scenario.build_oracle(
        n_rna_fragments=1200,
        gdna_fraction=0,
        gdna_config=GDNAConfig(),
        sim_config=ReadSimConfig(frag_mean=180, frag_std=30, frag_max=300, read_length=90, seed=82),
    )
    path = tmp_path / "sets.tsv"
    lines = (f"{group}\t{k}\n" for group in ("cross", "again") for k in "dcba")
    path.write_text("group\ttranscript_id\n" + "".join(lines))
    capsys.readouterr()
    splits.main(
        [
            "--index",
            str(sim.index_dir),
            "--bam",
            str(sim.bam_path),
            "--groups",
            str(path),
            "--loss-nats",
            "1e-4",
        ]
    )
    rows = list(csv.DictReader(io.StringIO(capsys.readouterr().out), delimiter="\t"))
    assert [(r["group"], r["first"], r["second"], r["status"]) for r in rows] == [
        ("cross", "a", "b", "bounded"),
        ("again", "a", "b", "bounded"),
    ]
    assert int(rows[0]["units"]) > 0


def test_cross_locus_matches_and_missing_support_do_not_produce_exchanges():
    est, parts = _crossing(ENDS, loci=(0, 0, 0, -1))
    missing, local = _report(est, parts)
    assert missing["status"] == "no_locus" and missing["members"] == 1
    assert local["status"] == "no_pattern" and local["members"] == 3
    with pytest.raises(RuntimeError, match="missing partition"):
        _report(est, {})
