"""Real-library labels carry no posterior truth beyond the known spike."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import paired_score as ps
import source_mass as sm


def _toy_pair():
    run, records = ps._toy_run()
    tagged = [
        (("dna:" if name.startswith("gdna") else "rna:") + name, flag, zf)
        for name, flag, zf in records
    ]
    return run, ps.read_pairs(tagged, skip_duplicates=True, kind_of=sm.source_code)


@pytest.mark.parametrize("name", ["foo", "RNA:q", "dna:", "gdna:q", "@rna:q", "rna"])
def test_only_nonempty_tagged_names(name):
    with pytest.raises(ValueError, match="query name"):
        sm.source_code(name)


def test_assignments_cover_all_pairs_without_scoring_the_rna_library(monkeypatch):
    run, pairs = _toy_pair()
    monkeypatch.setattr(ps, "scores", lambda *_: pytest.fail("no simulated truth here"))
    tab, report = sm.assignments(run, pairs)
    assert report["sources"] == {"rna": 3, "dna": 2}
    assert report["accepted"] and "scores" not in report
    assert tab["key"].is_unique
    assert tab["source"].tolist() == ["rna", "rna", "dna", "rna", "dna"]
    assert tab["locus_id"].tolist() == [7, -1, -1, -1, -1]
    assert tab["status"].tolist() == [ps.FORECAST] * 3 + [ps.WITHHELD, ps.EXCLUDED]
    assert tab["gdna"].tolist() == [0.375, 0, 0, 0, 0]
    assert tab["intergenic"].tolist() == [0, 0, 1, 0, 0]
    assert tab[list(ps.EM_CLASSES)].sum(axis=1).tolist() == [1, 1, 1, 0, 0]


@pytest.mark.parametrize("defect", ["duplicate", "nonfinite", "closure", "unknown"])
def test_corrupted_records_do_not_pass(defect):
    run, pairs = _toy_pair()
    if defect == "duplicate":
        pairs.key[1] = pairs.key[0]
    elif defect == "nonfinite":
        run.pools["gdna"] = np.nan
    elif defect == "closure":
        run.pools["nascent"] += 0.01
    elif defect == "unknown":
        pairs.kind[0] = 2
    with pytest.raises(ValueError):
        sm.assignments(run, pairs)


def test_frozen_counts_must_agree_at_full_precision(tmp_path: Path):
    tab = pd.DataFrame({"count": [1.0, 0.5]})
    tab.to_feather(tmp_path / "quant.feather")
    sm.check_table(tmp_path, "quant", tab)
    tab.loc[1, "count"] = np.nextafter(0.5, 0.0)
    with pytest.raises(AssertionError):
        sm.check_table(tmp_path, "quant", tab)


def test_completion_marker_follows_the_verified_assignment_table(tmp_path, monkeypatch):
    quant = tmp_path / "quant"
    quant.mkdir()
    (quant / "summary.json").write_text("{}")
    out = tmp_path / "audit"
    monkeypatch.setattr(sm, "replay", lambda *_: (*sm.assignments(*_toy_pair()), None))
    sm.audit(quant, out, tmp_path)
    report = json.loads((out / "closure.json").read_text())
    assert report["assignment_sha256"] == ps._sha256(out / "assignment.feather")
    assert "targets_sha256" not in report and not (out / "targets.feather").exists()
    with pytest.raises(FileExistsError):
        sm.audit(quant, out, tmp_path)


@pytest.fixture
def tagged_quant(tmp_path):
    """Save a real command, including both library tags and the actual input paths."""
    import pysam
    from _two_genes import three_pairs, two_gene_index

    from rigel import cli

    index = two_gene_index(tmp_path)
    source = tmp_path / "source.bam"
    bam = tmp_path / "tagged.bam"
    three_pairs(source, 0)
    with (
        pysam.AlignmentFile(source, "rb") as pairs,
        pysam.AlignmentFile(bam, "wb", template=pairs) as tagged,
    ):
        for read in pairs:
            prefix = "dna:" if read.query_name == "pair1" else "rna:"
            read.query_name = prefix + read.query_name
            tagged.write(read)
    quant = tmp_path / "quant"
    args = cli.build_parser().parse_args(
        [
            "quant",
            "--bam",
            str(bam),
            "--index",
            str(index.index_dir),
            "--assignment-mode",
            "fractional",
            "--threads",
            "1",
            "--tmpdir",
            str(tmp_path),
            "-o",
            str(quant),
        ]
    )
    assert args.func(args) == 0
    return bam, quant


def test_replay_publishes_each_tagged_pair_and_the_original_input_digest(tagged_quant, tmp_path):
    bam, quant = tagged_quant
    out = tmp_path / "audit"
    sm.audit(quant, out, tmp_path)
    report = json.loads((out / "closure.json").read_text())
    assert report["accepted"]
    assert report["sources"] == {"rna": 2, "dna": 1}
    assert report["inputs"]["bam_sha256"] == ps._sha256(bam)
    assert report["inputs"]["index_manifest_sha256"] == ps._sha256(tmp_path / "index/manifest.json")
    assignment = pd.read_feather(out / "assignment.feather")
    assert assignment["source"].tolist() == ["rna", "dna", "rna"]


def test_replay_rejects_a_replaced_bam_before_publication(tagged_quant, tmp_path, monkeypatch):
    bam, quant = tagged_quant
    original = ps.capture_run

    def swap_bam(*args):
        result = original(*args)
        other = tmp_path / "other.bam"
        other.write_bytes(bam.read_bytes())
        other.replace(bam)
        return result

    monkeypatch.setattr(ps, "capture_run", swap_bam)
    out = tmp_path / "audit"
    with pytest.raises(ValueError, match="Input BAM changed"):
        sm.audit(quant, out, tmp_path)
    assert not out.exists()


def test_replay_tallies_even_direct_assignments_by_target(tagged_quant, tmp_path):
    _, quant = tagged_quant
    out = tmp_path / "by_target"
    sm.audit(quant, out, tmp_path, by_target=True)
    check = json.loads((out / "closure.json").read_bytes())
    path = out / "targets.feather"
    assert check["targets_sha256"] == ps._sha256(path)
    targets = pd.read_feather(path).set_index("target_id")
    assert targets.index.is_unique
    assert targets.loc["A", ["dna", "rna"]].tolist() == [1.0, 2.0]
    assert targets.loc["B", ["dna", "rna"]].tolist() == [0.0, 0.0]
    assert targets["is_synthetic"].sum() == 2
    assert targets[["dna", "rna"]].sum().tolist() == [1.0, 2.0]


@pytest.mark.parametrize("field", ["key", "eligible", "kind"])
def test_replay_refuses_a_misaligned_source_vector(tagged_quant, tmp_path, monkeypatch, field):
    _, quant = tagged_quant
    out = tmp_path / "bad"
    read_pairs = ps.read_pairs
    calls = []

    def changed(*args, **kw):
        pairs = read_pairs(*args, **kw)
        calls.append(len(pairs.key))
        if len(calls) == 2:
            values = getattr(pairs, field)
            values[0] = int(values[0]) ^ 1
        return pairs

    monkeypatch.setattr(ps, "read_pairs", changed)
    with pytest.raises(ValueError, match="pair order"):
        sm.audit(quant, out, tmp_path, by_target=True)
    assert calls == [3, 3] and not out.exists()


def test_target_counts_reconcile_fractional_and_direct_rows():
    run, pairs = _toy_pair()
    # The first eligible pair is fractional. Only the second has a direct hit.
    pairs.kind[0] = 0
    frame, _ = sm.assignments(run, pairs)
    mass = np.array([[0.5, 0], [0.125, 0]])
    counts = sm.target_counts(run, pairs, frame, mass, np.array([1, 0]), np.array([1.5, 0.125]))
    np.testing.assert_array_equal(counts, [[0.5, 1], [0.125, 0]])


@pytest.mark.parametrize(
    ("defect", "message"),
    [
        ("negative", "EM mass"),
        ("missing", "EM mass"),
        ("shape", "EM mass"),
        ("wrong_source", "source"),
        ("direct", "direct"),
        ("total", "target"),
    ],
)
def test_target_counts_require_both_margins_and_exact_direct_counts(defect, message):
    run, pairs = _toy_pair()
    frame, _ = sm.assignments(run, pairs)
    mass = np.array([[0.0, 0.5], [0.0, 0.125]])
    direct = np.array([1.0, 0.0])
    total = np.array([1.5, 0.125])
    if defect == "negative":
        mass[0] = [-0.25, 0.75]
    elif defect == "missing":
        mass[1, 0] = np.nan
    elif defect == "shape":
        mass = mass[:, :1]
    elif defect == "wrong_source":
        mass = mass[:, ::-1]
    elif defect == "direct":
        direct += 1
    elif defect == "total":
        total[0] += 1e-10
    with pytest.raises(ValueError, match=message):
        sm.target_counts(run, pairs, frame, mass, direct, total)
