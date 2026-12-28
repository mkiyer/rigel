"""Evidence for a two-transcript split on scored fragment rows."""

from __future__ import annotations

import csv
import io
import math
from types import SimpleNamespace

import numpy as np
import pytest

import split_evidence as splits
from rigel.estimator import AbundanceEstimator
from rigel.pipeline import run_pipeline
from rigel.sim import GDNAConfig, ReadSimConfig, Scenario


def observations(log_scores, lengths=(1, 1), direct=(0, 0)):
    scores = np.asarray(log_scores, dtype=np.float32).reshape(-1, 2)
    part = SimpleNamespace(
        t_indices=np.tile([0, 1], len(scores)),
        offsets=2 * np.arange(len(scores) + 1),
        log_liks=scores.ravel(),
    )
    return splits.evidence(part, 0, 1, lengths, np.array(direct).reshape(2, 1))


def test_equal_scores_distinct_lengths_and_no_competition_are_sharp():
    # Each of four shared fragments is twice as likely on A. All rates
    # in [1/2, 1] give at most 4 log(4/3) loss against the optimum at 1.
    e = observations([(0, 0)] * 4, lengths=[100, 200])
    assert e.shared == 4
    assert e.first.cost(1) == pytest.approx(4 * math.log(2))
    assert e.second.cost(1) == 0
    assert e.interval(4 * math.log(4 / 3)) == pytest.approx((0.5, 1))
    assert e.interval(3) == (0, 1)
    assert observations([(0, 0)]).interval(0) == (0, 1)


def test_exclusive_rows_and_direct_counts_cannot_be_discarded():
    # A appears once alone. B has two direct counts and a shared row.
    e = observations([(0, -math.inf), (-3, -3)], direct=(0, 2))
    assert e.first.exclusive == 1 and e.second.exclusive == 2
    assert math.isinf(e.first.cost(1)) and math.isinf(e.second.cost(1))
    assert e.interval(0.1) is None
    assert e.interval(math.log(4)) == pytest.approx((0.25, 0.5))


def test_tiny_length_contrast_and_near_complete_transfer():
    a = 1e6
    b = math.nextafter(a, math.inf)
    e = observations([(0, 0)], lengths=(a, b))
    assert e.first.cost(1) == pytest.approx(math.log1p((b - a) / a), abs=1e-30)
    assert e.first.cost(0.5) > 0
    assert e.interval(0) == (1, 1)
    e = observations([(0, -36)])
    moved = math.nextafter(1.0, 0.0)
    expected = -math.log(1.0 - moved + moved * math.exp(-36))
    assert e.first.cost(moved) == pytest.approx(expected, abs=1e-13)
    assert observations([(0, -10000)]).first.cost(1) == 10000


def test_arbitrary_competitors_and_both_directions():
    rng = np.random.default_rng(284)
    for _ in range(12):
        raw = rng.normal(0, 2, size=(13, 2)).astype(np.float32)
        lengths = rng.uniform(10, 500, size=2)
        direct = rng.integers(0, 3, size=2)
        e = observations(raw, lengths, direct)
        swapped = observations(raw[::-1, ::-1], lengths[::-1], direct[::-1])
        q = np.exp(raw.astype(np.float64)) / lengths
        other = rng.uniform(0, 0.04, size=len(q))

        def score(x):
            weights = np.array([x, 1 - x])
            return np.log(q @ weights + other).sum() + direct @ np.log(weights)

        x = np.linspace(0.01, 0.99, 41)
        grid = [score(a) for a in x]
        for a, value in zip(x, grid, strict=True):
            # The reference varies the previous allocation over the whole grid.
            loss = max(e.first.cost(1 - a), e.second.cost(a))
            assert max(grid) - value <= loss + 1e-12
            assert swapped.first.cost(a) == e.second.cost(a)
        lo, hi = e.interval(25)
        assert swapped.interval(25) == pytest.approx((1 - hi, 1 - lo))
        assert e.first.cost(1 - lo) <= 25 and e.second.cost(hi) <= 25


@pytest.mark.parametrize("bad", [-1, math.inf, math.nan])
def test_budget_is_a_finite_nonnegative_loss(bad):
    with pytest.raises(ValueError, match="budget"):
        observations([(0, 0)]).interval(bad)


def test_sparse_rows_include_empty_rows_shared_and_one_sided_support():
    # The first and last rows have no RNA candidates. The shared pair is
    # stored in reverse order alongside a third transcript.
    part = SimpleNamespace(
        offsets=np.array([0, 0, 1, 2, 5, 5]),
        t_indices=np.array([1, 0, 2, 1, 0]),
        log_liks=np.array([0, -4, -1, -5, -3], dtype=np.float32),
    )
    counts = np.array([[2, 0], [0, 1], [0, 0]])
    pair = splits.evidence(part, 0, 1, np.ones(3), counts)
    assert pair.shared == 1
    assert (pair.first.exclusive, pair.second.exclusive) == (3, 2)
    assert pair.first.cost(0.5) == pytest.approx(
        3 * math.log(2) - math.log(0.5 + 0.5 * math.exp(-2))
    )
    assert pair.second.cost(0.5) == pytest.approx(2 * math.log(2))
    part.t_indices[2] = 0
    with pytest.raises(ValueError, match="repeated"):
        splits.evidence(part, 0, 1, np.ones(3), counts)


def test_endpoint_losses_describe_the_destination_and_missing_rows_stay_blank():
    part = SimpleNamespace(
        offsets=np.array([0, 2]),
        t_indices=np.array([0, 1]),
        log_liks=np.array([-3, -2], dtype=np.float32),
    )
    estimator = SimpleNamespace(
        locus_id_per_transcript=np.array([8, 8, 8, -1]),
        _t_eff_len_em=np.ones(4),
        unambig_counts=np.zeros((4, 2)),
    )
    pairs = [("a", b, 0, j) for j, b in enumerate("bcd", start=1)]
    first, missing, unassigned = splits._report(estimator, {8: part}, pairs, 0)
    assert first["loss_to_first"] == 1 and first["loss_to_second"] == 0
    assert first["low"] == first["high"] == 0
    assert missing["status"] == "no_support"
    assert unassigned["status"] == "no_locus"
    for row in missing, unassigned:
        assert row["low"] is row["high"] is row["shared"] is None
    with pytest.raises(RuntimeError, match="partition"):
        list(splits._report(estimator, {}, pairs, 1))


def test_direct_observations_alone_limit_the_split():
    e = observations([], direct=(1, 3))
    assert e.shared == 0
    assert e.interval(3 * math.log(2)) == pytest.approx((0.125, 0.5))
    assert observations([], direct=(1, 0)) is None


def test_no_solved_loci_and_missed_instrumentation_are_distinct(monkeypatch):
    from rigel import pipeline

    estimator = SimpleNamespace(locus_results=[], locus_id_per_transcript=np.array([-1, -1]))
    result = SimpleNamespace(estimator=estimator)
    monkeypatch.setattr(pipeline, "run_pipeline", lambda *args: result)
    pairs = [("a", "b", 0, 1)]
    _, rows = splits.measure(None, None, splits.config(1), pairs, 1)
    assert rows[0]["status"] == "no_locus"
    estimator.locus_results.append({})
    with pytest.raises(RuntimeError, match="without recording"):
        splits.measure(None, None, splits.config(1), pairs, 1)


def test_prior_guard_restores_the_estimator(monkeypatch):
    from rigel import pipeline

    before = AbundanceEstimator.run_batch_locus_em_partitioned

    def weighted(*args):
        AbundanceEstimator.run_batch_locus_em_partitioned(None, [], rna_prior_weight=np.ones(2))

    monkeypatch.setattr(pipeline, "run_pipeline", weighted)
    with pytest.raises(RuntimeError, match="pooled RNA prior"):
        splits.measure(None, None, splits.config(1), [], 1)
    assert AbundanceEstimator.run_batch_locus_em_partitioned is before


@pytest.mark.parametrize(("option", "value"), [("--loss-nats", "nan"), ("--threads", "0")])
def test_cli_rejects_bad_arguments_before_opening_files(option, value, capsys):
    argv = ["--bam", "none", "--index", "none", "--pairs", "none", "--loss-nats", "1"]
    with pytest.raises(SystemExit) as exc:
        splits.main([*argv, option, value])
    assert exc.value.code == 2
    assert f"error: {option}" in capsys.readouterr().err


def test_nonemitting_columns_and_invalid_scores():
    assert observations([(0, -math.inf)]) is None
    assert observations([(0, 0)], lengths=(0, 1)) is None
    for bad in (math.nan, math.inf):
        with pytest.raises(ValueError, match="score"):
            observations([(bad, 0)])


@pytest.mark.parametrize(
    "data",
    [
        "second\tfirst",
        "first\tsecond",
        "first\tsecond\nt1\tt1",
        "first\tsecond\nt0\tt1\nt1\tt0",
        "first\tsecond\nt1\tt9",
        "first\tsecond\nt0\tt1\textra",
    ],
)
def test_ambiguity_in_pair_specification_is_rejected(tmp_path, mini_index, data):
    path = tmp_path / "pairs.tsv"
    path.write_text(data + "\n")
    with pytest.raises(ValueError):
        splits.read_pairs(path, mini_index)


def test_instrument_preserves_counts_and_reports_each_requested_pair(tmp_path, capsys):
    scenario = Scenario("pairs", genome_length=6500, seed=404, work_dir=tmp_path / "sim")
    scenario.add_gene(
        "g1",
        "+",
        [
            {"t_id": "a", "exons": [(100, 500), (1000, 1600)], "abundance": 30},
            {"t_id": "b", "exons": [(100, 500), (1000, 1601)], "abundance": 25},
        ],
    )
    scenario.add_gene("g2", "-", [{"t_id": "c", "exons": [(3500, 4900)], "abundance": 40}])
    sim = scenario.build_oracle(
        n_rna_fragments=1200,
        gdna_fraction=0.05,
        gdna_config=GDNAConfig(),
        sim_config=ReadSimConfig(frag_mean=180, frag_std=30, read_length=90, seed=82),
    )
    path = tmp_path / "pairs.tsv"
    path.write_text("first\tsecond\na\tb\na\tc\n")
    config = splits.config(1)
    pairs = splits.read_pairs(path, sim.index)
    before = AbundanceEstimator.run_batch_locus_em_partitioned
    ref = run_pipeline(sim.bam_path, sim.index, config)
    result, rows = splits.measure(sim.bam_path, sim.index, config, pairs, 2.0)
    assert AbundanceEstimator.run_batch_locus_em_partitioned is before
    np.testing.assert_array_equal(ref.estimator.t_counts, result.estimator.t_counts)
    assert ref.estimator.gdna_em_count == result.estimator.gdna_em_count
    assert rows[0]["shared"] > 0
    capsys.readouterr()
    splits.main(
        [
            "--bam",
            str(sim.bam_path),
            "--index",
            str(sim.index_dir),
            "--pairs",
            str(path),
            "--loss-nats",
            "2",
        ]
    )
    output = list(csv.DictReader(io.StringIO(capsys.readouterr().out), delimiter="\t"))
    assert [(r["first"], r["second"]) for r in output] == [("a", "b"), ("a", "c")]
    assert output[0]["status"] in {"interval", "inconclusive"}
    assert output[1]["status"] == "different_loci"
    assert output[1]["low"] == output[1]["high"] == ""
    assert int(output[0]["shared"]) == rows[0]["shared"]
