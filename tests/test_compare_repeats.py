"""Compare by ID and distinguish changed counts, priors and stopping decisions."""

import json

import compare_repeats as repeat
import numpy as np
import pandas as pd
import pytest


def _run(path, *, counts=(2.0, 1.0), prior=1.0, stop="tolerance", stats=True, **overrides):
    path.mkdir()
    args = dict(
        assignment_mode="sample",
        seed=0,
        threads=8,
        scan_bgzf_threads=None,
        scan_read_name_batch_size=512,
        em_mode="vbem",
        em_iterations=1000,
        bam_file="/inputs/reads.bam",
        index_dir="/inputs/index",
        output_dir=str(path),
        emit_locus_stats=stats,
    )
    args.update(overrides)
    summary = {
        "schema_version": 12,
        "rigel_version": "0.8.3",
        "command": {"arguments": args},
        "read_pairs": {"total": 5},
        "quantification": {
            "n_transcripts": 3,
            "n_genes": 2,
            "n_nascent": 1,
            "n_loci": 1,
            "count_annotated": round(sum(counts), 2),
            "count_nascent": 1,
        },
    }
    (path / "summary.json").write_text(json.dumps(summary))
    pd.DataFrame(
        {
            "transcript_id": ["t2.3", "t1.7", "NA"],
            "gene_id": ["g", "g", "silent"],
            "locus_id": [6, 6, -1],
            "count": [*counts, 0.0],
        }
    ).to_feather(path / "quant.feather")
    pd.DataFrame(
        dict(gene_id=["g", "silent"], locus_id=[6, -1], count=[sum(counts), 0])
    ).to_feather(path / "gene_quant.feather")
    pd.DataFrame(dict(nascent_id=["pre"], locus_id=[6], count=[1.0])).to_feather(
        path / "nascent_quant.feather"
    )
    pd.DataFrame(dict(locus_id=[6], count_gdna_prior=[prior], count_rna_prior=[4.0])).to_feather(
        path / "loci.feather"
    )
    if stats:
        pd.DataFrame(dict(locus_idx=[6], squarem_stop_reason=[stop])).to_feather(
            path / "locus_stats.feather"
        )
    return path


def _edit(directory, table, column, values):
    path = directory / (table + ".feather")
    frame = pd.read_feather(path)
    frame[column] = values
    frame.to_feather(path)


@pytest.mark.parametrize("fallback", [True, False])
def test_report_actual_solver_stop_including_newton_fallback(tmp_path, capsys, fallback):
    first = _run(tmp_path / "a", em_mode="map-newton", stop="not_run")
    second = _run(
        tmp_path / "b",
        counts=(1, 2),
        em_mode="map-newton",
        stop="iteration_limit" if fallback else "not_run",
    )
    stop = "log_space_fallback" if fallback else "iteration_limit"
    for run, reason in [(first, "certified"), (second, stop)]:
        path = run / "summary.json"
        data = json.loads(path.read_text())
        data["map_stops"] = {reason: 1}
        path.write_text(json.dumps(data))
        _edit(run, "locus_stats", "map_stop_reason", [reason])
    assert repeat.main([str(first), str(second)]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["stops"] == {"different": 1, "at_limit_in_either": 1}
    for change in result["largest_transcript_changes"]:
        assert change["stop_reasons"] == ["certified", "iteration_limit"]


def test_isoform_exchange_changes_neither_gene_nor_nascent(tmp_path, capsys):
    a = _run(tmp_path / "a")
    b = _run(tmp_path / "b", counts=(0, 3), prior=np.nextafter(1.0, 2.0), stop="iteration_limit")
    assert repeat.main([str(a), str(b), "--top", "1", "--check-counts"]) == 1
    result = json.loads(capsys.readouterr().out)
    assert result["counts"]["gene"]["changed"] == result["counts"]["nascent"]["changed"] == 0
    assert result["counts"]["transcript"] == {
        "targets": 3,
        "changed": 2,
        "maximum": 2.0,
        "l1": 4.0,
        "l1_at_changed_prior": 4.0,
        "l1_at_iteration_limit": 4.0,
    }
    assert result["priors"]["count_gdna_prior"]["maximum"] == np.spacing(1.0)
    assert result["loci_with_changed_priors"] == 1
    assert result["stops"] == {"different": 1, "at_limit_in_either": 1}
    assert result["largest_transcript_changes"] == [
        {
            "transcript": "t1.7",
            "gene": "g",
            "locus": 6,
            "absolute_change": 2.0,
            "counts": [1.0, 3.0],
            "gene_counts": [3.0, 3.0],
            "prior_changed": True,
            "stop_reasons": ["tolerance", "iteration_limit"],
        }
    ]


def test_row_order_and_paths_can_differ(tmp_path, capsys):
    a = _run(tmp_path / "a", stats=False)
    b = _run(tmp_path / "b", stats=False, bam_file="/local/input.bam", index_dir="/local/idx")
    for name in ("quant", "gene_quant"):
        file = b / (name + ".feather")
        pd.read_feather(file).iloc[::-1].reset_index(drop=True).to_feather(file)
    assert repeat.main([str(a), str(b), "--check-counts", "--check-priors"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["input_paths_equal"] == {"bam_file": False, "index_dir": False}
    assert result["stops"] is None
    assert result["counts"]["transcript"]["targets"] == 3
    assert "l1_at_iteration_limit" not in result["counts"]["gene"]
    assert result["largest_transcript_changes"] == []


def test_separate_exact_checks(tmp_path, capsys):
    a = _run(tmp_path / "a")
    b = _run(tmp_path / "b", prior=np.nextafter(1.0, 0.0))
    args = [str(a), str(b)]
    assert repeat.main([*args, "--check-counts"]) == 0
    assert repeat.main([*args, "--check-priors"]) == 1
    capsys.readouterr()
    _edit(b, "loci", "count_gdna_prior", [1.0])
    _edit(b, "nascent_quant", "count", [0.0])
    file = b / "summary.json"
    j = json.loads(file.read_text())
    j["quantification"]["count_nascent"] = 0.0
    file.write_text(json.dumps(j))
    assert repeat.main([*args, "--check-priors"]) == 0
    assert repeat.main([*args, "--check-counts"]) == 1


def test_setting_change_is_reported_only_by_explicit_request(tmp_path):
    a = _run(tmp_path / "a")
    b = _run(tmp_path / "b", seed=91, scan_bgzf_threads=7, stats=False)
    with pytest.raises(ValueError, match="Different settings"):
        repeat.compare(a, b)
    result = repeat.compare(a, b, allow_setting_changes=True)
    assert result["settings_changed"] == ["emit_locus_stats", "scan_bgzf_threads", "seed"]
    assert result["runs"][1]["seed"] == 91
    assert result["stops"] is None


def test_fractional_uses_unrounded_counts_with_a_rounded_summary(tmp_path):
    a = _run(tmp_path / "a", assignment_mode="fractional")
    b = _run(tmp_path / "b", assignment_mode="fractional", counts=(2.004, 1.0))
    result = repeat.compare(a, b, top=0)
    assert result["counts"]["transcript"]["maximum"] == pytest.approx(0.004)
    assert result["counts"]["gene"]["l1"] == pytest.approx(0.004)
    assert result["largest_transcript_changes"] == []


@pytest.mark.parametrize(
    "table,column,values,error",
    [
        ("quant", "transcript_id", ["t2.3", "t2.3", "NA"], "duplicate transcript_id"),
        ("quant", "transcript_id", ["t2.3", "t1.8", "NA"], "Different transcript identifiers"),
        ("quant", "gene_id", ["g", "g", None], "missing gene_id"),
        ("quant", "gene_id", ["g", "g", "  "], "blank gene_id"),
        ("quant", "locus_id", [6, 6, 3], "Unknown transcript locus"),
        ("quant", "locus_id", [6, 6, 6], "Different transcript to locus_id mapping"),
        ("quant", "count", [2, -1, 0], "invalid count"),
        ("quant", "count", [2.1, 0.9, 0], "Nonintegral"),
        ("gene_quant", "count", [2, 0], "Gene counts disagree"),
        ("nascent_quant", "count", [2], "total disagrees"),
        ("loci", "count_gdna_prior", [np.inf], "invalid count_gdna_prior"),
        ("loci", "count_rna_prior", [np.nan], "missing count_rna_prior"),
        ("locus_stats", "locus_idx", [5], "do not cover"),
    ],
)
def test_reject_bad_or_unmatched_output(tmp_path, table, column, values, error):
    a = _run(tmp_path / "a")
    b = _run(tmp_path / "b")
    _edit(b, table, column, values)
    with pytest.raises(ValueError, match=error):
        repeat.compare(a, b)


def test_require_separate_runs_and_complete_outputs(tmp_path, capsys):
    a = _run(tmp_path / "a")
    alias = tmp_path / "alias"
    alias.symlink_to(a)
    with pytest.raises(ValueError, match="distinct"):
        repeat.compare(a, alias)
    b = _run(tmp_path / "b")
    with pytest.raises(ValueError, match="nonnegative"):
        repeat.compare(a, b, top=-1)
    (b / "locus_stats.feather").unlink()
    with pytest.raises(SystemExit) as caught:
        repeat.main([str(a), str(b)])
    assert caught.value.code == 2
    assert "locus_stats.feather" in capsys.readouterr().err


def test_reader_uses_a_shared_run_lock(tmp_path):
    from rigel.outputs import OutputLockError, exclusive_lock

    a = _run(tmp_path / "a")
    b = _run(tmp_path / "b")
    with exclusive_lock(b), pytest.raises(OutputLockError):
        repeat.compare(a, b)
    # The first shared lock must have been released when acquiring the second failed.
    with exclusive_lock(a):
        pass


def test_gene_locus_follows_the_largest_isoform(tmp_path):
    a = _run(tmp_path / "a")
    b = _run(tmp_path / "b", counts=(1, 2))
    for d in (a, b):
        _edit(d, "quant", "locus_id", [6, 7, -1])
        pd.DataFrame(
            dict(locus_id=[6, 7], count_gdna_prior=[1.0, 1.0], count_rna_prior=[3.0, 3.0])
        ).to_feather(d / "loci.feather")
        pd.DataFrame(dict(locus_idx=[6, 7], squarem_stop_reason=["tolerance"] * 2)).to_feather(
            d / "locus_stats.feather"
        )
        file = d / "summary.json"
        j = json.loads(file.read_text())
        j["quantification"]["n_loci"] = 2
        file.write_text(json.dumps(j))
    _edit(b, "gene_quant", "locus_id", [7, -1])
    result = repeat.compare(a, b)
    assert result["counts"]["gene"]["l1"] == 0
    assert result["genes_changing_reported_locus"] == 1


@pytest.mark.parametrize(
    "field,value,message",
    [
        ("schema_version", -1, "schema"),
        ("read_pairs", {"total": -10}, "Invalid input"),
        ("read_pairs", {"total": 6}, "totals differ"),
    ],
)
def test_reject_wrong_summary_or_input(tmp_path, field, value, message):
    a = _run(tmp_path / "a")
    b = _run(tmp_path / "b")
    file = b / "summary.json"
    j = json.loads(file.read_text())
    j[field] = value
    file.write_text(json.dumps(j))
    with pytest.raises(ValueError, match=message):
        repeat.compare(a, b, allow_setting_changes=True)


def test_no_locus_profile_when_no_locus_was_fitted(tmp_path):
    dirs = [_run(tmp_path / name, stats=False) for name in ("a", "b")]
    for out in dirs:
        marker = out / "summary.json"
        summary = json.loads(marker.read_text())
        summary["quantification"]["n_loci"] = 0
        summary["command"]["arguments"]["emit_locus_stats"] = True
        marker.write_text(json.dumps(summary))
        loci = out / "loci.feather"
        pd.read_feather(loci).iloc[:0].to_feather(loci)
        for table, count in (("quant", 3), ("gene_quant", 2), ("nascent_quant", 1)):
            _edit(out, table, "locus_id", [-1] * count)
    report = repeat.compare(*dirs, check_profile=True)
    assert report["changed_profile_fields"] == []
    assert report["stops"] is None
    assert report["counts"]["transcript"]["l1"] == 0


def _complete_output(path):
    _edit(path, "quant", "count_spliced", [1.0, 0.0, 0.0])
    _edit(path, "gene_quant", "count_spliced", [1.0, 0.0])
    for stem in ["fragment_lengths", "calibration_track"]:
        pd.DataFrame({"n": [1]}).to_feather(path / f"{stem}.feather")
    marker = path / "summary.json"
    summary = json.loads(marker.read_text())
    summary["fragment_stats"] = {
        "total": 5,
        "with_annotated_sj": 1,
        "splice": {"spliced_annotated": 1, "unspliced": 3, "spliced_implicit": 1},
    }
    summary["timestamp"] = path.name
    marker.write_text(json.dumps(summary))
    return path


def test_gate_detects_changed_splicing_even_when_all_total_counts_are_fixed(tmp_path, capsys):
    first, second = [_complete_output(_run(tmp_path / name)) for name in ("first", "second")]
    args = [str(first), str(second)]
    # Timing profiles and timestamps may differ.
    _edit(second, "locus_stats", "seconds", [5.0])
    assert repeat.main([*args, "--check-output"]) == 0
    capsys.readouterr()
    _edit(second, "quant", "count_spliced", [0.0, 0.0, 0.0])
    _edit(second, "gene_quant", "count_spliced", [0.0, 0.0])
    assert repeat.main([*args, "--check-output"]) == 1
    report = json.loads(capsys.readouterr().out)
    assert not any(r["changed"] for r in report["counts"].values())
    assert set(report["output"]["changed_tables"]) == {"quant", "gene_quant"}
    assert report["output"]["changed_sections"] == []


def test_gate_checks_scan_census_and_requires_complete_tables(tmp_path, capsys):
    first, second = [_complete_output(_run(tmp_path / name)) for name in ("first", "second")]
    args = [str(first), str(second), "--check-output"]
    marker = second / "summary.json"
    summary = json.loads(marker.read_text())
    counts = summary["fragment_stats"]
    counts["splice"].update(spliced_annotated=2, spliced_implicit=0)
    counts["with_annotated_sj"] = 2
    marker.write_text(json.dumps(summary))
    assert repeat.main(args) == 1
    report = json.loads(capsys.readouterr().out)
    assert report["output"] == {"changed_tables": [], "changed_sections": ["fragment_stats"]}
    for root in [first, second]:
        (root / "calibration_track.feather").unlink()
    with pytest.raises(SystemExit) as err:
        repeat.main(args)
    assert err.value.code == 2


@pytest.mark.parametrize("field", ["with_annotated_sj", "total"])
def test_invalid_census_is_not_accepted_even_in_matching_files(tmp_path, field):
    a, b = [_complete_output(_run(tmp_path / name)) for name in ("a", "b")]
    for run in (a, b):
        marker = run / "summary.json"
        data = json.loads(marker.read_text())
        data["fragment_stats"][field] += 1
        marker.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="Invalid splice census"):
        repeat.compare(a, b, check_output=True)


def test_profile_gate_checks_fits_beneath_equal_tables(tmp_path, capsys):
    first, second = [
        _complete_output(_run(tmp_path / name, threads=n)) for name, n in (("a", 1), ("b", 8))
    ]
    for n, root in [(1, first), (8, second)]:
        path = root / "locus_stats.feather"
        pd.read_feather(path).assign(
            map_us=n * 1.5,
            total_us=n * 2.0,
            estep_threads_used=n,
            map_threads_used=n,
            assignment_threads_used=n,
            is_mega_locus=n > 1,
            em_fixed_point_residual=1.0e-8,
            map_objective=np.nan,
        ).to_feather(path)

    args = [str(first), str(second), "--check-output", "--check-profile", "--allow-setting-changes"]
    assert repeat.main(args) == 0
    assert json.loads(capsys.readouterr().out)["changed_profile_fields"] == []

    _edit(second, "locus_stats", "em_fixed_point_residual", [np.nextafter(1.0e-8, np.inf)])
    _edit(second, "locus_stats", "sparse_status", ["retained"])
    _edit(second, "locus_stats", "squarem_stop_reason", ["iteration_limit"])
    assert repeat.main(args) == 1
    report = json.loads(capsys.readouterr().out)
    assert not any(report["output"].values())
    assert report["stops"]["different"] == 1
    assert report["changed_profile_fields"] == [
        "em_fixed_point_residual",
        "sparse_status",
        "squarem_stop_reason",
    ]


def test_profile_gate_matches_by_locus_including_missing_objective(tmp_path):
    a, b = [_run(tmp_path / name) for name in ("a", "b")]
    for out in (a, b):
        marker = out / "summary.json"
        data = json.loads(marker.read_text())
        data["quantification"]["n_loci"] = 2
        marker.write_text(json.dumps(data))
        rows = pd.read_feather(out / "loci.feather")
        pd.concat([rows, rows.assign(locus_id=9)], ignore_index=True).to_feather(
            out / "loci.feather"
        )
        stats = pd.DataFrame(
            dict(
                locus_idx=[6, 9],
                squarem_stop_reason=["tolerance", "iteration_limit"],
                map_objective=[-17.0, np.nan],
            )
        )
        if out == b:
            stats = stats.iloc[::-1].reset_index(drop=True)
        stats.to_feather(out / "locus_stats.feather")
    assert repeat.compare(a, b, check_profile=True)["changed_profile_fields"] == []
    _edit(b, "locus_stats", "map_objective", [0.0, -17.0])
    assert repeat.compare(a, b, check_profile=True)["changed_profile_fields"] == ["map_objective"]


def test_profile_gate_refuses_unrecorded_fits(tmp_path):
    a, b = [_run(tmp_path / name, stats=False) for name in ("a", "b")]
    with pytest.raises(ValueError, match="--emit-locus-stats"):
        repeat.compare(a, b, check_profile=True)
