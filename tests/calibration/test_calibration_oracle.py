"""Tests for ``scripts/design/calibration_oracle.py``'s gate on gDNA outside the genomic references.

Which references are genomic is an input to the simulator (the manifest's ``gdna.genomic_refs``), never an
inference from where gDNA landed: an annotated reference can be an RNA-only spike-in. A gate that derives the set
from the realized gDNA counts certifies whatever it is shown, so these tests plant gDNA where the manifest says
none can be.
"""

from __future__ import annotations

import sys

import numpy as np
import pytest

import calibration_oracle as co


@pytest.mark.parametrize(
    "composition,field,allow,expected",
    [
        (True, False, False, 1),
        (True, False, True, 0),
        (False, False, True, 1),
        (True, True, True, 0),
    ],
)
def test_panel_may_accept_only_the_density_gate_failing(
    tmp_path, monkeypatch, composition, field, allow, expected
):
    out = tmp_path / "slot_truth.npz"
    argv = ["calibration_oracle.py", "--condition", "c", "--out", str(out)]
    if allow:
        argv.append("--allow-composition-only")
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.setattr(co.TranscriptIndex, "load", lambda path: object())
    applied = [{"gate": "gate gdna-field-uniformity", "ref": 0, "ok": field, "vacuous": False}]
    monkeypatch.setattr(co, "derive", lambda *args: ({}, applied))
    monkeypatch.setattr(co, "report", lambda *args: (composition, field))
    assert co.main() == expected
    assert out.exists() == composition
    if composition:
        with np.load(out, allow_pickle=False) as data:
            assert bool(data["field_certified"]) == field


#: two references: a genome and an RNA-only spike-in backbone
REF_IDS = {"chr1": 0, "ERCC-00002": 1}


def _manifest(genomic_refs, n_gdna=1000, name="c"):
    return {
        "gdna": {"genomic_refs": genomic_refs},
        "conditions": [{"name": name, "n_gdna": n_gdna}],
    }


def _outside_gate(verdicts):
    (gate,) = [v for v in verdicts if v["gate"] == "gate exact-zeros:gdna outside genomic refs"]
    return gate


def _slots():
    """Four slots: two on the genome, two on the spike-in."""
    ref = np.array([0, 0, 1, 1])
    eff_g = np.full(4, 100.0)
    label = np.array(["R intron", "R exon", "R exon", "R exon"])
    return ref, eff_g, label


def test_gdna_planted_on_a_spike_in_fails_the_gate():
    ref, eff_g, label = _slots()
    n_g = np.array([7.0, 9.0, 0.0, 3.0])  # three gDNA fragments on the RNA-only spike-in
    gdna_refs = co.genomic_ref_ids(_manifest(["chr1"]), "c", REF_IDS)
    gate = _outside_gate(co.gdna_scope_verdicts(None, n_g, eff_g, label, ref, gdna_refs))
    assert not gate["vacuous"]
    assert not gate["ok"] and gate["mass"] == 3.0


def test_gdna_confined_to_the_genomic_references_passes_the_gate():
    ref, eff_g, label = _slots()
    n_g = np.array([7.0, 9.0, 0.0, 0.0])
    gdna_refs = co.genomic_ref_ids(_manifest(["chr1"]), "c", REF_IDS)
    gate = _outside_gate(co.gdna_scope_verdicts(None, n_g, eff_g, label, ref, gdna_refs))
    assert gate["ok"] and not gate["vacuous"]


def test_a_zero_gdna_condition_holds_every_reference_to_zero():
    ref, eff_g, label = _slots()
    n_g = np.array([1.0, 0.0, 0.0, 0.0])  # one gDNA fragment in a condition that simulated none
    gdna_refs = co.genomic_ref_ids(_manifest(["chr1"], n_gdna=0), "c", REF_IDS)
    assert gdna_refs.size == 0
    gate = _outside_gate(co.gdna_scope_verdicts(None, n_g, eff_g, label, ref, gdna_refs))
    assert not gate["ok"]


def test_the_genomic_set_does_not_follow_the_realized_counts():
    """The set is the manifest's, whatever the counts: no argument carries them."""
    gdna_refs = co.genomic_ref_ids(_manifest(["chr1"]), "c", REF_IDS)
    assert gdna_refs.tolist() == [0]


def test_a_genomic_reference_the_index_does_not_hold_is_refused():
    with pytest.raises(ValueError, match="chr9"):
        co.genomic_ref_ids(_manifest(["chr1", "chr9"]), "c", REF_IDS)


def test_a_condition_the_manifest_does_not_list_is_refused():
    with pytest.raises(KeyError, match="other"):
        co.genomic_ref_ids(_manifest(["chr1"]), "other", REF_IDS)


def _uniformity_gates(verdicts):
    return [v for v in verdicts if v["gate"] == "gate gdna-field-uniformity"]


def test_an_uneven_panel_is_not_held_to_a_uniform_gdna_field():
    """A panel simulated with a gDNA level field (the manifest's ``gdna.level_size``) is uneven by design, as a
    capture-ON condition is: the uniformity gate must not apply to it, and must still apply to an even panel.

    Perturbation: reading the field's reason from the condition's capture label alone holds the uneven panel to
    uniformity, which its field fails."""
    rng = np.random.default_rng(3)
    n = 2000
    ref = np.zeros(n, np.int64)
    eff_g = np.full(n, 1000.0)
    label = np.array(["R intron", "R exon"])[np.arange(n) % 2]
    # half the genome at a tenth of the other half's level, deep enough that each slot's z shows it
    n_g = rng.poisson(np.where(np.arange(n) < n // 2, 5.0, 50.0)).astype(float)
    gdna_refs = np.array([0], np.int64)

    even = {"gdna": {"genomic_refs": ["chr1"], "level_size": None}}
    uneven = {"gdna": {"genomic_refs": ["chr1"], "level_size": 1.5}}
    assert co.nonuniform_reason(even, "g05_capture_off") is None
    assert co.nonuniform_reason({"gdna": {"genomic_refs": ["chr1"]}}, "g05_capture_off") is None
    assert "capture" in co.nonuniform_reason(even, "g05_capture_on")
    assert "level_size" in co.nonuniform_reason(uneven, "g05_capture_off")

    (held,) = _uniformity_gates(co.gdna_scope_verdicts(None, n_g, eff_g, label, ref, gdna_refs))
    assert not held["ok"] and not held["vacuous"]
    reason = co.nonuniform_reason(uneven, "g05_capture_off")
    (skipped,) = _uniformity_gates(
        co.gdna_scope_verdicts(reason, n_g, eff_g, label, ref, gdna_refs)
    )
    assert skipped["ok"] and skipped["vacuous"] and reason in skipped["note"]


def test_interrupted_certification_preserves_the_last_table(tmp_path, monkeypatch):
    out = tmp_path / "slot_truth.npz"
    out.write_bytes(b"previous generation")
    monkeypatch.setattr(
        sys, "argv", ["calibration_oracle.py", "--condition", "c", "--out", str(out)]
    )
    monkeypatch.setattr(co.TranscriptIndex, "load", lambda path: object())
    monkeypatch.setattr(co, "derive", lambda *args: ({}, {}))
    monkeypatch.setattr(co, "report", lambda *args: (True, True))

    def fail(stream, **kwargs):
        stream.write(b"partial")
        raise OSError("no space")

    monkeypatch.setattr(np, "savez_compressed", fail)
    with pytest.raises(OSError, match="no space"):
        co.main()
    assert list(tmp_path.iterdir()) == [out]
    assert out.read_bytes() == b"previous generation"


@pytest.mark.parametrize("reason", [None, "capture", "uneven"])
def test_skipped_field_is_never_certified(tmp_path, monkeypatch, capsys, reason):
    out = tmp_path / "truth.npz"
    verdicts = co.uniformity_verdicts(reason, None, None, None, None, np.array([], dtype=int))
    monkeypatch.setattr(
        sys, "argv", ["calibration_oracle.py", "--condition", "c", "--out", str(out)]
    )
    monkeypatch.setattr(co.TranscriptIndex, "load", lambda path: object())
    monkeypatch.setattr(co, "derive", lambda *args: ({}, verdicts))
    assert co.main() == 0
    with np.load(out, allow_pickle=False) as data:
        assert not data["field_certified"] and not data["field_tested"]
    log = capsys.readouterr().out
    assert "COMPOSITION + FIELD" not in log
    assert reason is None or reason in log


def test_a_single_region_cannot_establish_reference_uniformity(tmp_path, monkeypatch):
    path = tmp_path / "truth.npz"
    label = np.array(["a", "b", "a"])
    ref = np.array([3, 3, 7])
    counts = np.array([100.0, 200.0, 5.0])
    checks = co.uniformity_verdicts(None, counts, counts, label, ref, np.array([3, 7]))
    assert checks[0]["ok"] and not checks[0]["vacuous"]
    assert checks[1]["ok"] and checks[1]["vacuous"]
    monkeypatch.setattr(
        sys, "argv", ["calibration_oracle.py", "--condition", "c", "--out", str(path)]
    )
    monkeypatch.setattr(co.TranscriptIndex, "load", lambda path: object())
    monkeypatch.setattr(co, "derive", lambda *args: ({}, checks))
    assert co.main() == 0
    with np.load(path, allow_pickle=False) as data:
        assert not data["field_certified"]
        assert not data["field_tested"]
        np.testing.assert_array_equal(data["field_ref"], [3, 7])
        np.testing.assert_array_equal(data["field_verdict"], ["passed", "untested"])


def test_zero_opportunity_cannot_look_like_a_vacuous_pass(capsys):
    check = co.gate_uniformity(np.ones(1), np.zeros(1), np.array(["only"]), np.ones(1, dtype=bool))
    assert co.report("fail", [check]) == (True, False)
    assert "zero opportunity" in capsys.readouterr().out
