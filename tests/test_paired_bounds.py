"""Exhaust integer allocations without using the optimization under test."""

import io
import itertools
import sys

import numpy as np
import pandas as pd
import pytest

import paired_bounds as pb


def test_one_shared_isoform_can_reverse_gene_ranking():
    # One of A's two isoforms is identical to the sole isoform of B.
    truth = pd.Series([8, 4, 0], index=["x", "u", "y"])
    genes = pd.Series(["A", "A", "B"], index=truth.index)
    sequences = pd.Series(["shared", "only_A", "shared"], index=truth.index)
    a = pd.Series({"A": 12.0, "B": 0.0})
    b = pd.Series({"A": 4.0, "B": 8.0})
    result = pb.label_bounds(truth, genes, sequences, a, b[::-1])
    assert (result.lower, result.observed, result.upper) == (-16, -16, 16)
    assert result.variable_classes == 1 and result.variable_fragments == 8
    assert result.lower_truth.tolist() == [8, 4, 0]
    assert result.upper_truth.tolist() == [0, 4, 8]
    # The two competitors must be scored on one common allocation, even at the extremes.
    same = pb.label_bounds(truth, genes, sequences, a, a)
    assert same.lower == same.upper == 0


def test_inseparable_truth_is_integer_and_cannot_move_between_classes():
    # Both tools can match the pooled total. With one molecule there is no
    # allocation where either is exactly right, even though the estimates are fractional.
    truth = pd.Series([1, 0, 2, 0])
    labels = pd.Series(list("abcd"))
    sequences = pd.Series([1, 1, 2, 2])
    a = pd.Series([0.9, 0.1, 1.25, 0.75], index=list("abcd"))
    b = pd.Series([0.5, 0.5, 1.5, 0.5], index=list("abcd"))
    result = pb.label_bounds(truth, labels, sequences, a, b)
    assert result.lower == pytest.approx(-1.3)
    assert result.upper == pytest.approx(1.3)
    for allocation in [result.lower_truth, result.upper_truth]:
        assert list(allocation.groupby(sequences).sum()) == [1, 2]
        assert np.equal(allocation, np.floor(allocation)).all()


def test_identical_isoforms_within_a_gene_do_not_free_its_other_counts():
    truth = pd.Series([1, 2, 3, 0, 0])
    targets = pd.Series(list("AAABB"))
    seq = pd.Series([1, 1, 2, 3, 3])
    a = pd.Series({"A": 4.0, "B": 1.0})
    b = pd.Series({"A": 6.0, "B": 0.0})
    res = pb.label_bounds(truth, targets, seq, a, b)
    assert res.lower == res.upper == res.observed == 3
    assert res.variable_classes == res.variable_fragments == 0


@pytest.mark.parametrize("difference_of_differences", [False, True])
def test_overlapping_classes_match_all_joint_labelings(difference_of_differences):
    rng = np.random.default_rng(1432)
    truth = pd.Series([2, 0, 1, 2, 0, 1, 5, 0, 0])
    targets = pd.Series(list("ABBCCCBAC"))
    seq = pd.Series(list("xxyyzzurr"))
    for _ in range(12):
        a, b, u, v = (pd.Series(row, index=list("ABC")) for row in rng.uniform(0, 11, (4, 3)))
        baseline = (u, v) if difference_of_differences else None
        result = pb.label_bounds(truth, targets, seq, a, b, baseline=baseline)

        def score(x, a=a, b=b, u=u, v=v, baseline=baseline):
            delta = abs(a - x).sum() - abs(b - x).sum()
            if baseline is not None:
                delta -= abs(u - x).sum() - abs(v - x).sum()
            return delta

        values = [
            score(np.array([i, 2 - i + j + 5, 3 - j + 1]))
            for i, j in itertools.product(range(3), range(4))
        ]
        assert result.lower == pytest.approx(min(values), abs=1e-7)
        assert result.upper == pytest.approx(max(values), abs=1e-7)
        assert result.observed == pytest.approx(score(truth.groupby(targets).sum()))
        for allocation, extreme in [
            (result.lower_truth, result.lower),
            (result.upper_truth, result.upper),
        ]:
            assert allocation.groupby(seq).sum().equals(truth.groupby(seq).sum())
            assert score(allocation.groupby(targets).sum()) == pytest.approx(extreme)


@pytest.mark.parametrize("bad", [-1, np.nan, np.inf, 1.5])
def test_invalid_fragment_truth_is_refused(bad):
    labels = pd.Series(["x", "y"])
    a = pd.Series({"x": 1, "y": 0})
    with pytest.raises(ValueError):
        pb.label_bounds(pd.Series([bad, 0]), labels, labels, a, a)


def test_unaligned_labels_or_estimates_are_refused():
    truth = pd.Series([1, 2])
    labels = pd.Series(["x", "y"])
    a = pd.Series({"x": 1, "y": 0})
    for wrong in [labels[::-1], labels.iloc[:1], pd.Series(["x", None])]:
        with pytest.raises(ValueError):
            pb.label_bounds(truth, wrong, labels, a, a)
    for wrong in [a.iloc[:1], pd.Series([1, 2], index=["x", "x"]), a * np.inf, -a]:
        with pytest.raises(ValueError):
            pb.label_bounds(truth, labels, labels, a, wrong)


def test_failed_optimization_cannot_issue_a_ranking(monkeypatch):
    from types import SimpleNamespace

    labels = pd.Series(["x", "y"])
    a = pd.Series({"x": 1, "y": 0})
    b = pd.Series({"y": 1, "x": 0})
    monkeypatch.setattr(
        pb, "milp", lambda *args, **kw: SimpleNamespace(success=False, message="limit")
    )
    with pytest.raises(RuntimeError, match="limit"):
        pb.label_bounds(pd.Series([1, 0]), labels, pd.Series([1, 1]), a, b)


@pytest.fixture
def shared_isoform(tmp_path):
    pd.DataFrame(
        {"t_id": ["x", "u", "y"], "g_id": ["A", "A", "B"], "is_synthetic": False}
    ).to_feather(tmp_path / "transcripts.feather")
    pd.DataFrame({"dropped_t_id": [], "kept_t_id": []}).to_feather(
        tmp_path / "transcript_aliases.feather"
    )
    (tmp_path / "truth_abundances.tsv").write_text(
        "transcript_id\tgene_id\tobserved_annotated_fragments\nx\tA\t8\nu\tA\t4\n"
    )
    (tmp_path / "truth_summary.json").write_text('{"origin_counts":{"annotated":12}}')
    (tmp_path / "tx.fa").write_text(">x\nAGA\n>u\nAAA\n>y\nAGA\n")
    (tmp_path / "quant.sf").write_text("Name\tNumReads\nx\t8\nu\t4\ny\t0\n")
    (tmp_path / "counts.tsv").write_text("gene_id\tcount\nA\t4\nB\t8\n")
    argv = [
        "paired_bounds.py",
        "--index",
        str(tmp_path),
        "--truth",
        str(tmp_path),
        "--transcriptome",
        str(tmp_path / "tx.fa"),
        "--first",
        "salmon",
        str(tmp_path / "quant.sf"),
        "--second",
        "featurecounts",
        str(tmp_path / "counts.tsv"),
        "--allocations",
        str(tmp_path / "alloc.tsv"),
    ]
    return argv


def test_two_tool_cli_uses_original_ids_and_emits_gene_allocations(
    tmp_path, monkeypatch, capsys, shared_isoform
):
    monkeypatch.setattr(sys, "argv", shared_isoform)
    pb.main()
    df = pd.read_table(io.StringIO(capsys.readouterr().out))
    assert df.endpoint.tolist() == ["gene"]
    assert df.lower.item() == -16 and df.upper.item() == 16
    alloc = pd.read_table(tmp_path / "alloc.tsv").set_index("transcript_id")
    assert alloc.at["y", "upper_truth"] == 8
    with pytest.raises(FileExistsError):
        pb.main()


def test_paired_doses_share_truth_even_at_the_extremes(
    tmp_path, monkeypatch, capsys, shared_isoform
):
    # Optimizing the two doses independently would allow an impossible interval of [-32, 32].
    paths = [str(tmp_path), str(tmp_path / "quant.sf"), str(tmp_path / "counts.tsv")]
    monkeypatch.setattr(sys, "argv", shared_isoform[:-2] + ["--baseline", *paths])
    pb.main()
    row = pd.read_table(io.StringIO(capsys.readouterr().out)).iloc[0]
    assert row.measure == "increment" and row.lower == row.observed == row.upper == 0
    # Same sequenced molecules in this experiment, but changed count truth is not valid input.
    ref = tmp_path / "changed"
    ref.mkdir()
    (ref / "truth_summary.json").write_bytes((tmp_path / "truth_summary.json").read_bytes())
    (ref / "truth_abundances.tsv").write_text(
        "transcript_id\tgene_id\tobserved_annotated_fragments\ny\tB\t8\nu\tA\t4\n"
    )
    monkeypatch.setattr(sys, "argv", shared_isoform[:-2] + ["--baseline", str(ref), *paths[1:]])
    with pytest.raises(ValueError, match="baseline"):
        pb.main()


def test_cannot_split_one_molecule_into_fractional_truth():
    labels = pd.Series(["x", "y"])
    a = pd.Series({"x": 0.4, "y": 0.6})
    # With fractional truth a perfect fit of a would give -1. No integer labeling does.
    x = pb.label_bounds(pd.Series([1, 0]), labels, pd.Series([1, 1]), a, a * 0)
    assert (x.lower, x.upper) == pytest.approx((-0.2, 0.2))


def test_independent_blocks_at_high_counts_and_fractional_estimates():
    ids = pd.Series(list("abcd"))
    n = 216635
    truth = pd.Series([0, n, n, 0])
    seq = pd.Series([1, 1, 2, 2])
    a = pd.Series([0.000001, n - 0.000001, 101493.512, 115141.488], index=ids)
    b = pd.Series([n - 0.000001, 0.000001, n / 2, n / 2], index=ids)
    res = pb.label_bounds(truth, ids, seq, a, b)
    grid = np.arange(n + 1)
    values = np.array([2 * abs(grid - a.iloc[j]) - 2 * abs(grid - b.iloc[j]) for j in [0, 2]])
    assert res.lower == pytest.approx(values.min(axis=1).sum(), abs=1e-6)
    assert res.upper == pytest.approx(values.max(axis=1).sum(), abs=1e-6)


@pytest.mark.parametrize("error", ["assignment", "bound", "nonfinite"])
def test_bad_solver_output_is_detected(monkeypatch, error):
    real = pb.milp

    def broken(*args, **kwargs):
        ans = real(*args, **kwargs)
        if error == "assignment":
            ans.x[:] = 0.0
        else:
            ans.mip_dual_bound = float("nan") if error == "nonfinite" else ans.mip_dual_bound + 1
        return ans

    monkeypatch.setattr(pb, "milp", broken)
    a = pd.Series({"x": 0.4, "y": 0.6})
    with pytest.raises(RuntimeError):
        pb.label_bounds(pd.Series([3, 0]), pd.Series(["x", "y"]), pd.Series([1, 1]), a, a * 0)


def test_two_components_cannot_cancel_opposite_solver_errors(monkeypatch):
    solver = pb.milp
    shifts = itertools.cycle([1.0, -1.0])

    def wrong_bound(*args, **kwargs):
        result = solver(*args, **kwargs)
        result.mip_dual_bound += next(shifts)
        return result

    monkeypatch.setattr(pb, "milp", wrong_bound)
    a = pd.Series([0.4, 0.6, 0.4, 0.6], index=list("abcd"))
    with pytest.raises(RuntimeError, match="component"):
        pb.label_bounds(
            pd.Series([3, 0, 3, 0]), pd.Series(list("abcd")), pd.Series([1, 1, 2, 2]), a, a * 0
        )


def test_panel_uses_one_assignment_for_all_six_libraries():
    truth = pd.Series([4, 0, 2, 1, 3])
    seq = pd.Series(list("aabbc"))
    gene = pd.Series(list("ABBCA"))
    draws = np.random.default_rng(101).uniform(0, 9, (6, 2, 3))
    pairs = [(pd.Series(a, index=list("ABC")), pd.Series(b, index=list("ABC"))) for a, b in draws]

    def score(counts):
        error = abs(draws - np.asarray(counts)).sum(axis=2)
        return (error[:, 0] - error[:, 1]).sum()

    options = [score([3 + a, 4 - a + b, 3 - b]) for a in range(5) for b in range(4)]
    result = pb.label_bounds(truth, gene, seq, *pairs[0], additional=pairs[1:])
    assert result.observed == pytest.approx(score([7, 2, 1]))
    assert result.lower == pytest.approx(min(options))
    assert result.upper == pytest.approx(max(options))
    assert result.variable_fragments == 7
    for allocation, best in (
        (result.lower_truth, result.lower),
        (result.upper_truth, result.upper),
    ):
        assert allocation.groupby(seq).sum().equals(truth.groupby(seq).sum())
        assert score(allocation.groupby(gene).sum()) == pytest.approx(best)
    with pytest.raises(ValueError, match="additive"):
        pb.label_bounds(truth, gene, seq, *pairs[0], baseline=pairs[1], additional=pairs[2:])
    with pytest.raises(ValueError, match="pair"):
        pb.label_bounds(truth, gene, seq, *pairs[0], additional=[pairs[1][:1]])


def test_multiple_library_cli_cannot_relabel_copies_between_doses(
    tmp_path, monkeypatch, capsys, shared_isoform
):
    (tmp_path / "reverse.sf").write_text("Name\tNumReads\nx\t0\nu\t4\ny\t8\n")
    (tmp_path / "reverse.tsv").write_text("gene_id\tcount\nA\t12\nB\t0\n")
    other = [
        "--additional",
        str(tmp_path),
        str(tmp_path / "reverse.sf"),
        str(tmp_path / "reverse.tsv"),
    ]
    monkeypatch.setattr(sys, "argv", shared_isoform[:-2] + other + other)
    pb.main()
    row = pd.read_table(io.StringIO(capsys.readouterr().out)).iloc[0]
    # Two opposite pairs cancel at every allocation. Independent bounds would reach ±48.
    assert row.measure == "panel_sum"
    assert (row.lower, row.observed, row.upper) == (-16, 16, 16)
    changed = tmp_path / "changed"
    changed.mkdir()
    (changed / "truth_summary.json").write_bytes((tmp_path / "truth_summary.json").read_bytes())
    (changed / "truth_abundances.tsv").write_text(
        "transcript_id\tgene_id\tobserved_annotated_fragments\ny\tB\t8\nu\tA\t4\n"
    )
    monkeypatch.setattr(
        sys, "argv", shared_isoform[:-2] + other + ["--additional", str(changed), *other[2:]]
    )
    with pytest.raises(ValueError, match="additional library"):
        pb.main()
