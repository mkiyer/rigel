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
    monkeypatch.setattr(sm, "replay", lambda *_: sm.assignments(*_toy_pair()))
    sm.audit(quant, out, tmp_path)
    report = json.loads((out / "closure.json").read_text())
    assert report["assignment_sha256"] == ps._sha256(out / "assignment.feather")
    with pytest.raises(FileExistsError):
        sm.audit(quant, out, tmp_path)
