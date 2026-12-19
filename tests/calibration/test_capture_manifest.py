"""The capture setting used to score a library must be the one that generated it."""

import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import _shared
import calibration_oracle as oracle
import quant_accuracy as qa


@pytest.mark.parametrize("suffix", ["_capture_sparse_2", "_capture_on_target", ""])
def test_probe_panels_are_never_silently_pooled_with_release_rows(suffix):
    condition = "gdna_g05_ss_0.99_nascent_file" + suffix
    label = suffix.removeprefix("_capture_") or "on"
    cfg = {"probes": "tile.bed"}
    row = dict(name=condition, capture_label=label, capture_config=cfg, capture_enabled=True)
    manifest = {"conditions": [row], "capture_configs": []}
    if suffix:
        manifest["capture_configs"] = [
            {"label": "off", "config": {"probes": None}},
            {"label": label, "config": cfg},
        ]
    else:
        manifest["capture"] = cfg
    assert _shared.capture_config(manifest, condition) == cfg
    assert "capture" in oracle.nonuniform_reason(manifest, condition)
    assert _shared.scope(_shared.stratum(condition)) == "APART"
    assert _shared.stratum(condition) != _shared.stratum(condition + "_capture_other")


def test_manifest_distinguishes_old_axis_and_implicit_configs():
    cfg = {"probes": "tile.bed"}
    old = {"capture_configs": [{"label": "sparse", "config": cfg}]}
    assert _shared.capture_config(old, "c_capture_sparse") == cfg
    assert _shared.capture_config({"capture": cfg}, "c") == cfg
    assert oracle.nonuniform_reason({"capture": {"probes": None}}, "c") is None
    with pytest.raises(ValueError, match="No capture config"):
        _shared.capture_config(old, "c_capture_off")


@pytest.mark.parametrize(
    "change",
    [
        {"capture_label": "off"},
        {"capture_config": {"probes": "different.bed"}},
        {"capture_enabled": False},
    ],
)
def test_manifest_cannot_contradict_itself(change):
    condition = "c_capture_on"
    cfg = {"probes": "tile.bed"}
    row = dict(name=condition, capture_label="on", capture_config=cfg, capture_enabled=True)
    manifest = {
        "conditions": [{**row, **change}],
        "capture_configs": [{"label": "on", "config": cfg}],
    }
    with pytest.raises(ValueError, match="Conflicting"):
        _shared.capture_config(manifest, condition)
    with pytest.raises(ValueError, match="Conflicting"):
        oracle.nonuniform_reason(manifest, condition)


def test_ruler_cache_checks_geometry_masks_and_sources(tmp_path, monkeypatch):
    """Move the exon, keeping its length, transcript ID, reference and label the same."""
    calls = []
    start = np.array([5])
    index = SimpleNamespace(
        index_dir=tmp_path,
        t_df=pd.DataFrame(
            {"t_id": ["t"], "ref": ["r"], "length": [3], "strand": [1], "is_synthetic": [False]}
        ),
        build_exon_csr=lambda: (np.array([0, 1]), start, start + 3, None),
    )
    genome, probes = tmp_path / "ref.fa", tmp_path / "probes.bed"
    genome.write_text(">r\nAGTCAGTTAGT\n")
    probes.write_text("r\t1\t3\n")
    aliases, lengths = tmp_path / "transcript_aliases.feather", tmp_path / "ref_lengths.feather"
    aliases.write_bytes(b"aliases")
    lengths.write_bytes(b"lengths")
    cfg = {"probes": str(probes)}
    manifest = {
        "genome": str(genome),
        "gdna": {"genomic_refs": ["r"]},
        "capture_configs": [{"label": "on", "config": cfg}],
        "simulation": {"frag_mean": 3, "frag_std": 1, "frag_min": 1, "frag_max": 4},
    }

    def measure(*args):
        calls.append(args)
        return SimpleNamespace(
            L_plain=np.ones(1), factor=np.array([len(calls)]), probed_frac=np.ones(1)
        )

    monkeypatch.setattr(qa, "sibling", lambda path: SimpleNamespace(load_truth=measure))

    def read(n):
        (tmp_path / "manifest.json").write_text(json.dumps(manifest))
        result = qa.capture_truth_factor(tmp_path, index, "c_capture_on")
        assert len(calls) == n
        np.testing.assert_allclose(result, [n])

    read(1)
    read(1)
    start[0] += 1
    read(2)
    genome.write_text(">r\nAGTCANTTAGT\n")
    read(3)
    probes.write_text("r\t2\t4\n")
    read(4)
    manifest["gdna"]["genomic_refs"] = []
    read(5)
    aliases.write_bytes(b"changed")
    read(6)
    lengths.write_bytes(b"changed")
    read(7)
    read(7)
