"""Independent checks of the per-library, cross-quantifier count comparison."""

import json

import compare_counts as compare
import numpy as np
import pandas as pd
import pytest


@pytest.fixture()
def library(tmp_path):
    pd.DataFrame(
        {
            "t_id": ["a", "b", "NA", "span"],
            "g_id": ["g", "g", "unexpressed", "n"],
            "is_synthetic": [False, False, False, True],
        }
    ).to_feather(tmp_path / "transcripts.feather")
    pd.DataFrame({"dropped_t_id": ["alias"], "kept_t_id": ["a"]}).to_feather(
        tmp_path / "transcript_aliases.feather"
    )
    (tmp_path / "truth_summary.json").write_text(json.dumps({"origin_counts": {"annotated": 15}}))
    (tmp_path / "truth_abundances.tsv").write_text(
        "transcript_id\tgene_id\tobserved_annotated_fragments\n"
        "a\tg\t8\nb\tg\t4\nshadow\tmissing\t3\nspan\tn\t0\n"
    )
    return compare.CountComparison(tmp_path, tmp_path)


@pytest.mark.parametrize("tool", ["rigel", "salmon", "kallisto", "rsem"])
def test_count_comparison_uses_counts_and_realized_truth(tmp_path, library, tool):
    # Gene g has 3 fragments of excess at a and 2 of deficit at b.
    if tool == "rigel":
        (tmp_path / "summary.json").write_text("{}")
        pd.DataFrame(
            {
                "transcript_id": ["a", "b", "NA"],
                "gene_id": ["g", "g", "unexpressed"],
                "count": [11, 2, 1.5],
            }
        ).to_feather(tmp_path / "quant.feather")
        path = tmp_path
    elif tool == "rsem":
        path = tmp_path / "sample.isoforms.results"
        path.write_text(
            "transcript_id\tgene_id\tTPM\texpected_count\n"
            "b\tg\t1.5\t2\nNA\tunexpressed\t0\t1.5\na\tg\t9\t1\nalias\tg\t0\t10\n"
        )
    else:
        path = tmp_path / "estimates"
        header = "Name\tTPM\tNumReads" if tool == "salmon" else "target_id\ttpm\test_counts"
        path.write_text(header + "\nb\t0\t2\nNA\t0\t1.5\na\t0\t1\nalias\t0\t10\n")
    rows = library.by_gene(compare.read_estimate(tool, path))
    assert rows.loc["g", ["transcript_l1", "gene_l1", "within_gene"]].tolist() == [5, 1, 2]
    assert rows.loc["missing", "missed_mass"] == 3
    assert rows.loc["unexpressed", "unexpressed_mass"] == 1.5
    assert rows.truth.sum() == 15 and rows.estimate.sum() == 14.5
    assert rows.transcript_l1.sum() == 9.5 and rows.gene_l1.sum() == 5.5
    np.testing.assert_allclose(rows.transcript_l1, rows.gene_l1 + 2 * rows.within_gene)
    total = compare.score_table(library, tool, path, False).iloc[0]
    assert total.gene_excess == 2.5 and total.gene_deficit == 3
    assert total.gene_unexpressed == 1.5 and total.gene_missed == 3
    assert total.gene_gain_over_zero == 9.5 and total.transcript_gain_over_zero == 5.5


@pytest.mark.parametrize("tool", ["salmon", "kallisto", "rsem", "featurecounts"])
def test_names_that_are_numbers_are_kept_as_text(tmp_path, tool):
    """A tool assigns the thousand fragments of gene 007, whose transcript is 01, to gene 7 with its transcript 1. In
    every table these names are text: as numbers the two genes would be one, and so would the transcripts."""
    estimates = dict(
        salmon="Name\tNumReads\n01\t0\n1\t1000\n",
        kallisto="target_id\test_counts\n01\t0\n1\t1000\n",
        rsem="transcript_id\tgene_id\texpected_count\n01\t007\t0\n1\t7\t1000\n",
        featurecounts="gene_id\tcount\n007\t0\n7\t1000\n",
    )
    pd.DataFrame({"t_id": ["01", "1"], "g_id": ["007", "7"], "is_synthetic": False}).to_feather(
        tmp_path / "transcripts.feather"
    )
    pd.DataFrame({"dropped_t_id": [], "kept_t_id": []}, dtype=str).to_feather(
        tmp_path / "transcript_aliases.feather"
    )
    (tmp_path / "truth_summary.json").write_text('{"origin_counts": {"annotated": 1000}}')
    (tmp_path / "truth_abundances.tsv").write_text(
        "transcript_id\tgene_id\tobserved_annotated_fragments\n01\t007\t1000\n1\t7\t0\n"
    )
    (tmp_path / "estimates").write_text(estimates[tool])
    library = compare.CountComparison(tmp_path, tmp_path)
    scores = compare.score_table(library, tool, tmp_path / "estimates", False).iloc[0]
    assert scores.gene_l1 == 2000


@pytest.mark.parametrize(
    "a,b,gene_gain,tx_gain",
    [
        (0, 0, 0, 0),
        (16, 8, 0, 0),
        (17, 8, -1, -1),
        (0, 12, 12, -4),
    ],
)
def test_gain_over_zero_keeps_losses_and_gene_cancellation(
    library, tmp_path, a, b, gene_gain, tx_gain
):
    path = tmp_path / "quant.sf"
    path.write_text(f"Name\tNumReads\na\t{a}\nb\t{b}\n")
    scores = compare.score_table(library, "salmon", path, False).iloc[0]
    assert scores.gene_gain_over_zero == gene_gain
    assert scores.transcript_gain_over_zero == tx_gain
    detail = compare.score_table(library, "salmon", path, True).set_index("gene_id")
    for name in ("gene_gain_over_zero", "transcript_gain_over_zero"):
        assert detail.loc["missing", name] == 0
        assert detail[name].sum() == scores[name]


@pytest.mark.parametrize(
    "table",
    [
        "gene_id\tcount\nunexpressed\t1.5\ng\t13\n",
        "# Program:featureCounts\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tsample.bam\n"
        "g\tchr1\t2\t7\t+\t6\t13\nunexpressed\tchr2\t2\t4\t-\t3\t1.5\n",
    ],
)
def test_gene_counter_uses_common_truth_without_transcript_estimates(library, tmp_path, table):
    path = tmp_path / "counts.tsv"
    path.write_text(table)
    rows = compare.score_table(library, "featurecounts", path, True).set_index("gene_id")
    assert rows.loc["missing", "gene_missed"] == 3
    assert rows.loc["unexpressed", "gene_unexpressed"] == 1.5
    assert rows.loc["g", "gene_excess"] == 1
    fasta = tmp_path / "transcripts.fa"
    fasta.write_text(">a\nAAA\n>alias\nAAA\n>b\nAAA\n>NA\nAAA\n")
    groups = library.sequence_groups(fasta)
    total = compare.score_table(library, "featurecounts", path, False, groups).iloc[0]
    assert total.truth == 15 and total.estimate == 14.5
    assert total.gene_l1 == total.gene_set_l1 == 5.5
    assert total.gene_gain_over_zero == 9.5
    assert rows.loc["unexpressed", "gene_gain_over_zero"] == -1.5
    assert "transcript_gain_over_zero" not in total and "transcript_gain_over_zero" not in rows
    assert "transcript_l1" not in total and "sequence_l1" not in total
    assert "within_gene" not in total


@pytest.mark.parametrize(
    "table,reason",
    [
        ("Geneid\tChr\tStart\tEnd\tStrand\tLength\ta\tb\n", "single-sample"),
        ("gene_id\tcount\ng\t3\ng\t4\n", "duplicate"),
        ("gene_id\tcount\tTPM\n", "single-sample"),
        ("gene_id\tcount\t\n", "single-sample"),
        ("gene_id\tcount\nforeign\t0\n", "Unknown"),
        ("gene_id\tcount\ng\t-1\n", "nonnegative"),
    ],
)
def test_gene_table_refuses_ambiguous_inputs(library, tmp_path, table, reason):
    path = tmp_path / "bad-counts.tsv"
    path.write_text(table)
    with pytest.raises(ValueError, match=reason):
        compare.score_table(library, "featurecounts", path, False)


@pytest.mark.parametrize(
    "ids,counts,match",
    [
        (["a", "a"], [1, 2], "duplicate"),
        (["a", ""], [1, 2], "missing"),
        (["absent"], [0], "Unknown"),
        (["span"], [1], "Unknown"),
        (["a"], [-1], "nonnegative"),
        (["b"], [np.inf], "finite"),
        (["NA"], [np.nan], "finite"),
    ],
)
def test_bad_estimate_is_a_failure(library, ids, counts, match):
    with pytest.raises(ValueError, match=match):
        library.by_gene(pd.DataFrame({"transcript_id": ids, "count": counts}))


def test_comparison_rejects_wrong_gene_or_library(library, tmp_path):
    with pytest.raises(ValueError, match="gene"):
        library.by_gene(pd.DataFrame({"transcript_id": ["a"], "gene_id": ["other"], "count": [1]}))
    (tmp_path / "truth_summary.json").write_text(json.dumps({"origin_counts": {"annotated": 16}}))
    with pytest.raises(ValueError, match="total"):
        compare.CountComparison(tmp_path, tmp_path)


def test_sequence_sensitivity_preserves_raw_scores_and_partial_overlaps(library, tmp_path):
    # g and unexpressed have one indistinguishable sequence in common. Only g has b.
    fasta = tmp_path / "transcripts.fa"
    fasta.write_text(">NA\nACT\n>a name\nac\nt\n>alias\nACT\n>b\nAGT\n")
    estimate = pd.DataFrame({"transcript_id": ["alias", "b", "NA"], "count": [1, 4, 7]})
    groups = library.sequence_groups(fasta)
    summary = library.totals(estimate, groups)
    assert summary["gene_l1"] == summary["transcript_l1"] == 17
    assert summary["sequence_l1"] == 3  # only the missing shadow
    assert summary["gene_set_l1"] == 17
    assert summary["tied_transcripts"] == 2
    assert summary["tied_genes"] == 0
    # A reverse complement must not be merged with an oriented transcript.
    fasta.write_text(">NA\nAGT\n>a\nACT\n>alias\nACT\n>b\nATC\n")
    assert library.totals(estimate, library.sequence_groups(fasta))["sequence_l1"] == 17


def test_gene_classes_preserve_the_count_index_and_reject_permutations(library, tmp_path):
    fasta = tmp_path / "transcripts.fa"
    fasta.write_text(">NA\nACT\n>a\nACT\n>b\nACT\n>alias\nACT\n")
    estimate = pd.DataFrame({"transcript_id": ["NA"], "count": [12]})
    groups = library.sequence_groups(fasta)
    expected = library.by_gene(estimate).index
    pd.testing.assert_index_equal(groups.genes.index, expected, exact=True)
    wrong = compare.SequenceGroups(groups.transcripts, groups.genes.iloc[::-1])
    with pytest.raises(ValueError, match="Sequence classes and count targets"):
        library.totals(estimate, wrong)


def test_identical_gene_repertoires_can_have_different_id_errors(library, tmp_path):
    fasta = tmp_path / "transcripts.fa"
    fasta.write_text(">NA\nACT\n>a\nACT\n>b\nACT\n>alias\nACT\n")
    estimate = pd.DataFrame({"transcript_id": ["NA"], "count": [12]})
    result = library.totals(estimate, library.sequence_groups(fasta))
    assert result["gene_l1"] == 27
    assert result["gene_set_l1"] == result["sequence_l1"] == 3
    assert result["tied_genes"] == 2
    assert result["tied_transcripts"] == 3


@pytest.mark.parametrize(
    "records,reason",
    [
        (">a\nACT\n>alias\nACT\n", "missing"),
        (">a\nACT\n>alias\nAGT\n>b\nTTA\n>NA\nAAT\n", "alias"),
        (">a\nACT\n>a\nACT\n", "duplicate"),
        (">other\nAAA\n", "Unknown"),
        ("@a\nACG\n+\n!!!\n", "FASTA"),
    ],
)
def test_sequence_control_rejects_mismatched_targets(library, tmp_path, records, reason):
    fasta = tmp_path / "bad.fa"
    fasta.write_text(records)
    with pytest.raises(ValueError, match=reason):
        library.sequence_groups(fasta)


def test_rigel_reader_requires_marker_and_holds_lock(tmp_path, monkeypatch):
    from rigel.outputs import OutputLockError, exclusive_lock

    with exclusive_lock(tmp_path):
        with pytest.raises(OutputLockError, match="locked"):
            compare.read_estimate("rigel", tmp_path)
    with pytest.raises(ValueError, match="Incomplete"):
        compare.read_estimate("rigel", tmp_path)
    (tmp_path / "summary.json").write_text("{}")

    def read(*args, **kwargs):
        with pytest.raises(OutputLockError, match="locked"):
            with exclusive_lock(tmp_path):
                pytest.fail("lost reader lock")
        return pd.DataFrame()

    monkeypatch.setattr(pd, "read_feather", read)
    assert compare.read_estimate("rigel", tmp_path).empty
    with exclusive_lock(tmp_path):
        pass


def test_rsem_duplicate_across_genes_maps_to_simulated_representative(library, tmp_path):
    path = tmp_path / "sample.isoforms.results"
    path.write_text(
        "transcript_id\tgene_id\texpected_count\na\tg\t2\nalias\toriginal\t6\nb\tg\t4\n"
    )
    row = compare.score_table(library, "rsem", path, True).set_index("gene_id")
    assert row.loc["g", "gene_l1"] == 0
    assert "original" not in row.index
    path.write_text(
        "transcript_id\tgene_id\texpected_count\na\toriginal\t2\nalias\tg\t6\nb\tg\t4\n"
    )
    with pytest.raises(ValueError, match="disagree about a gene"):
        compare.score_table(library, "rsem", path, True)


@pytest.fixture()
def end_library(tmp_path):
    from _index_builder import write_fasta
    from rigel.index import TranscriptIndex

    # a and NA are 24 bases apart, connected only through b. y is 13 bases beyond NA.
    records = []
    for name, gene, start, strand in (
        ("a", "g", 100, "+"),
        ("z", "g", 100, "+"),
        ("b", "g", 112, "+"),
        ("NA", "unexpressed", 124, "+"),
        ("x", "opp", 124, "-"),
        ("y", "unexpressed", 137, "+"),
    ):
        exons = [(start, 400)] if name == "x" else [(start, 200), (301, 400)]
        for lo, hi in exons:
            records.append(
                f"chr1\ttest\texon\t{lo}\t{hi}\t.\t{strand}\t.\t"
                f'gene_id "{gene}"; transcript_id "{name}"; gene_name "{gene}"; gene_type "lncRNA";'
            )
    gtf = tmp_path / "test.gtf"
    gtf.write_text("\n".join(records) + "\n")
    fasta = write_fasta(tmp_path / "genome.fa", {"chr1": 1000})
    TranscriptIndex.build(
        fasta,
        gtf,
        tmp_path / "index",
        write_tsv=False,
        collapse_duplicate_transcripts=True,
        end_tolerance=12,
    )
    (tmp_path / "truth_summary.json").write_text(json.dumps({"origin_counts": {"annotated": 16}}))
    (tmp_path / "truth_abundances.tsv").write_text(
        "transcript_id\tgene_id\tobserved_annotated_fragments\n"
        "x\topp\t1\nshadow\tmissing\t3\nb\tg\t4\na\tg\t8\n"
    )
    (tmp_path / "sequences.fa").write_text(">a\nA\n>z\nA\n>b\nC\n>NA\nG\n>x\nT\n>y\nAA\n")
    return tmp_path / "index"


def test_end_groups_keep_unindexed_truth_and_do_not_depend_on_estimated_counts(
    end_library, tmp_path
):
    estimate = pd.DataFrame({"transcript_id": ["NA", "z", "b"], "count": [7, 1, 4]})
    plain = compare.CountComparison(end_library, tmp_path).totals(estimate)
    grouped = compare.CountComparison(end_library, tmp_path, end_groups=True)
    scores = grouped.totals(estimate, grouped.sequence_groups(tmp_path / "sequences.fa"))
    pd.testing.assert_series_equal(scores.loc[plain.index], plain)
    assert "end_group_l1" not in plain
    assert scores.transcript_l1 == scores.gene_l1 == scores.sequence_l1 == 18
    assert scores.end_group_l1 == 4  # x and the missing shadow
    assert scores.end_groups == scores.cross_gene_end_groups == 1
    assert scores.end_group_transcripts == 3
    # The opposite strand cannot absorb the excess in this group.
    second = grouped.totals(estimate.assign(count=[8, 1, 4]))
    assert second.end_group_l1 == 5


def test_no_nearby_ends_retains_every_error(mini_index, tmp_path):
    from pathlib import Path

    (tmp_path / "truth_summary.json").write_text(json.dumps({"origin_counts": {"annotated": 12}}))
    (tmp_path / "truth_abundances.tsv").write_text(
        "transcript_id\tgene_id\tobserved_annotated_fragments\nt1\tg1\t12\n"
    )
    comparison = compare.CountComparison(Path(mini_index.index_dir), tmp_path, end_groups=True)
    scores = comparison.totals(pd.DataFrame({"transcript_id": ["t2"], "count": [12]}))
    assert scores.end_group_l1 == scores.transcript_l1 == 24
    assert scores.gene_l1 == 0
    assert scores.end_group_transcripts == scores.end_groups == scores.cross_gene_end_groups == 0


def test_end_group_comparison_cli(end_library, tmp_path, monkeypatch, capsys):
    import io
    import sys

    (tmp_path / "summary.json").write_text("{}")
    pd.DataFrame(
        {
            "transcript_id": ["a", "b", "NA"],
            "gene_id": ["g", "g", "unexpressed"],
            "count": [1, 4, 7],
        }
    ).to_feather(tmp_path / "quant.feather")
    (tmp_path / "salmon").write_text("Name\tNumReads\nNA\t7\na\t1\nb\t4\n")
    (tmp_path / "kallisto").write_text("target_id\test_counts\nb\t4\nNA\t7\nz\t1\n")
    (tmp_path / "rsem").write_text(
        "transcript_id\tgene_id\texpected_count\na\tg\t1\nb\tg\t4\nNA\tunexpressed\t7\n"
    )
    (tmp_path / "fc").write_text("gene_id\tcount\ng\t5\nunexpressed\t7\n")
    paths = dict(
        index=end_library,
        truth=tmp_path,
        rigel=tmp_path,
        featurecounts=tmp_path / "fc",
        salmon=tmp_path / "salmon",
        kallisto=tmp_path / "kallisto",
        rsem=tmp_path / "rsem",
    )
    args = ["compare_counts", "--end-groups"]
    for key, path in paths.items():
        args.extend(["--" + key, str(path)])
    monkeypatch.setattr(sys, "argv", [*args, "--transcriptome", str(tmp_path / "sequences.fa")])
    compare.main()
    result = pd.read_csv(io.StringIO(capsys.readouterr().out), sep="\t").set_index("tool")
    assert result.index.tolist() == ["rigel", "salmon", "kallisto", "rsem", "featurecounts"]
    assert result.gene_l1.eq(18).all()
    for name in ("end_group_l1", "end_groups", "cross_gene_end_groups", "end_group_transcripts"):
        assert pd.isna(result.loc["featurecounts", name])
    tx = result.drop(index="featurecounts")
    assert tx.end_group_l1.eq(4).all() and tx.sequence_l1.eq(18).all()
    monkeypatch.setattr(sys, "argv", [*args, "--by-gene"])
    with pytest.raises(SystemExit) as error:
        compare.main()
    assert error.value.code == 2
    assert "--by-gene" in capsys.readouterr().err


def test_comparison_keeps_target_and_alias_reads_under_one_lock(library, tmp_path, monkeypatch):
    from rigel._locking import LockError, directory_lock

    original = pd.read_feather
    reads = []

    def read(path, **kwargs):
        reads.append(path.name)
        with pytest.raises(LockError, match="locked"):
            with directory_lock(tmp_path, exclusive=True, kind="index"):
                pytest.fail("lost reader lock")
        return original(path, **kwargs)

    monkeypatch.setattr(pd, "read_feather", read)
    compare.CountComparison(tmp_path, tmp_path)
    assert reads == ["transcripts.feather", "transcript_aliases.feather"]


def test_split_contrast_checks_both_orders_and_keeps_truth_only_labels(library):
    from compare_splits import compare

    # 9:3 at total 12 changes to 6:12 at total 18. Truth is 8:4.
    before = pd.DataFrame({"transcript_id": ["b", "alias", "a", "NA"], "count": [3, 2, 7, 1]})
    after = pd.DataFrame({"transcript_id": ["a", "b"], "count": [6, 12]})
    a = compare(library, before, after)
    assert set(a.index) == {"g", "unexpressed", "missing", "n"}
    assert a.index.name == "gene_id"
    g = a.loc["g"]
    assert (g.truth, g.before, g.after, g.movement) == (12, 12, 18, 12)
    assert (g.transcript_l1_before, g.transcript_l1_after) == (2, 10)
    assert (g.gene_l1_before, g.gene_l1_after) == (0, 6)
    # Changing the split first yields 4:8 (error 8), changing the total
    # first yields 13.5:4.5 (error 6). The two paths each add 8.
    assert (g.split_first, g.mass_last) == (6, 2)
    assert (g.mass_first, g.split_last) == (4, 4)
    assert (g.split_effect, g.mass_effect, g.interaction) == (5, 3, -2)
    assert a.loc["missing", "transcript_l1_after"] == 3
    assert a.loc["missing", "movement"] == 0
    assert a.loc["unexpressed", "mass_effect"] == -1
    assert a.loc["unexpressed", "split_effect"] == 0
    assert a.loc["n"].eq(0).all()
    for data, suffix in [(before, "before"), (after, "after")]:
        old = library.by_gene(data)
        for field in ["gene_l1", "transcript_l1"]:
            np.testing.assert_allclose(a[f"{field}_{suffix}"], old.loc[a.index, field])
    b = compare(library, after, before)
    for one, two in [
        ("split_first", "split_last"),
        ("mass_last", "mass_first"),
        ("split_effect", "split_effect"),
        ("mass_effect", "mass_effect"),
    ]:
        np.testing.assert_allclose(a[one], -b[two])
    assert a.interaction.equals(b.interaction)


@pytest.mark.parametrize("reverse", [False, True])
def test_missing_or_unchanged_split_has_no_attributed_effect(library, reverse):
    from compare_splits import compare

    measured = pd.DataFrame({"transcript_id": ["b", "a"], "count": [3.3, 7.9]})
    for other in (measured.iloc[:0], measured.copy()):
        endpoints = (other, measured) if reverse else (measured, other)
        result = compare(library, *endpoints)
        assert np.isfinite(result.to_numpy()).all()
        for field in ["split_first", "split_last", "split_effect", "interaction"]:
            assert result[field].eq(0).all()
        delta = result.transcript_l1_after - result.transcript_l1_before
        np.testing.assert_allclose(delta, result.mass_effect)


def test_split_contrast_keeps_cancelling_transcript_errors(library):
    from compare_splits import compare

    old = pd.DataFrame({"transcript_id": ["a", "b"], "count": [8, 4]})
    new = pd.DataFrame({"transcript_id": ["a"], "count": [12]})
    result = compare(library, old, new)
    assert result.mass_effect.eq(0).all()
    assert result.split_effect.sum() == 8
    assert result.gene_l1_after.equals(result.gene_l1_before)
    for invalid in [pd.concat([new, new], ignore_index=True), new.assign(count=np.inf)]:
        for a, b in [(old, invalid), (invalid, old)]:
            with pytest.raises(ValueError):
                compare(library, a, b)


def test_split_contrast_cli(tmp_path, library, capsys, monkeypatch):
    import io
    import sys

    from compare_splits import main

    old = tmp_path / "quant.sf"
    old.write_text("Name\tNumReads\na\t9\nb\t3\n")
    new = tmp_path / "abundance.tsv"
    new.write_text("target_id\test_counts\nb\t12\na\t6\n")
    args = [
        "compare_splits",
        "--index",
        str(tmp_path),
        "--truth",
        str(tmp_path),
        "--before",
        "salmon",
        str(old),
        "--after",
        "kallisto",
        str(new),
    ]
    monkeypatch.setattr(sys, "argv", args)
    main()
    result = pd.read_csv(io.StringIO(capsys.readouterr().out), sep="\t").set_index("gene_id")
    assert result.loc["g", "split_effect"] == 5
    assert result.loc["missing", "truth"] == 3
    for i in [6, 9]:
        bad = args.copy()
        bad[i] = "featurecounts"
        monkeypatch.setattr(sys, "argv", bad)
        with pytest.raises(SystemExit) as error:
            main()
        assert error.value.code == 2
        assert "featurecounts" in capsys.readouterr().err
