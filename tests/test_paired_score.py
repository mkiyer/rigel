"""Gate for ``scripts/design/paired_score.py``: the paired proper score, recorded through the real pipeline.

The instrument's ``--self-test`` plants each defect in hand-built arrays. This gate runs the record step end to end on
a small simulated library, so the hooks, the annotated-BAM join and the closure are exercised on a real run: the class
sums close on the pools ``quant_accuracy.score_library`` reports, the hooks change no count, every read pair is
accounted for, a pinned arm re-recorded pairs with itself at a difference of exactly zero, and a class swapped or a
read name mis-joined on real records is refused.
"""

from __future__ import annotations

import dataclasses
import importlib
import os

import numpy as np
import pytest

import paired_score as PS
from rigel.pipeline import run_pipeline
from rigel.sim import GDNAConfig, ReadSimConfig, Scenario

#: Named as a panel condition is, so the record and the pair read its stratum from it.
CONDITION = "toy_ss_0.99_capture_off"


@pytest.fixture(scope="module")
def toy(tmp_path_factory):
    """Three genes with staggered isoforms, gDNA at 1x the RNA fragment count and nascent RNA in the introns."""
    sc = Scenario("ps", genome_length=9000, seed=17, work_dir=tmp_path_factory.mktemp("ps_sim"))
    sc.add_gene(
        "g1",
        "+",
        [
            {"t_id": "t1", "exons": [(600, 1100), (1800, 2300)], "abundance": 60},
            {"t_id": "t1b", "exons": [(1000, 1100), (1800, 1900)], "abundance": 30},
        ],
    )
    sc.add_gene("g2", "-", [{"t_id": "t2", "exons": [(4000, 4500), (5200, 5700)], "abundance": 40}])
    sc.add_gene(
        "g3",
        "+",
        [
            {"t_id": "t3", "exons": [(6600, 7100), (7800, 8300)], "abundance": 25},
            {"t_id": "t3b", "exons": [(6600, 7100), (7400, 7440), (7800, 8300)], "abundance": 12},
        ],
    )
    return sc.build_oracle(
        n_rna_fragments=3000,
        gdna_fraction=1.0,
        nascent_abundance=15.0,
        sim_config=ReadSimConfig(
            frag_mean=180,
            frag_std=30,
            frag_min=80,
            frag_max=400,
            read_length=90,
            strand_specificity=0.99,
            seed=17,
        ),
        gdna_config=GDNAConfig(abundance=0.0, frag_mean=240, frag_std=45),
    )


def _record(toy, tmp_path, settings=()):
    cfg = PS.protocol_config(list(settings))
    return PS.record_bam("arm", toy.bam_path, toy.index, cfg, tmp_path / "work", {}, CONDITION)


@pytest.fixture(scope="module")
def shipped(toy, tmp_path_factory):
    return _record(toy, tmp_path_factory.mktemp("ps_shipped"))


def _as_record(arrays, row, arm):
    return {"meta": {**row, "arm": arm}, **arrays}


def test_a_real_run_is_accepted_and_its_class_sums_close_on_the_pools(shipped):
    arrays, row = shipped
    assert row["accepted"], row["checks"]
    assert set(row["closure"]) == {"annotated", "nascent", "gdna", "intergenic"}
    for name, c in row["closure"].items():
        assert c["diff"] <= c["bound"], (name, c)
        assert c["pool"] > 0, f"the toy holds no {name} mass, so its closure checks nothing"
    assert row["checks"]["ledger_mismatches"] == 0 and row["checks"]["zf_not_the_tables_flag"] == 0
    assert row["counts"]["fast_path_intergenic"] > 0 and row["counts"]["deterministic"] > 0
    assert row["counts"]["em_units"] > 0
    assert row["settings"] == {"scan.total_threads": 1, "em.assignment_mode": "fractional"}


def test_every_read_pair_has_one_status_and_only_the_forecast_ones_are_scored(shipped):
    arrays, row = shipped
    n = arrays["key"].size
    assert sum(sum(v.values()) for v in row["status"].values()) == n
    assert sum(row["in_bam"].values()) == n
    forecast = arrays["status"] == PS.FORECAST
    assert row["scores"]["n_forecast"] == int(forecast.sum())
    assert np.all(arrays["mass"][forecast].sum(1) > 0) and np.all(arrays["mass"][~forecast] == 0)


def test_the_hooks_change_no_count(toy, tmp_path):
    """The record's run writes the annotated BAM and requests the EM's class masses; neither may move a number."""
    cfg = PS.protocol_config([])
    hooked, units, mass, _ = PS.capture_run(toy.bam_path, toy.index, cfg, tmp_path / "a.bam")
    plain = run_pipeline(str(toy.bam_path), toy.index, cfg)
    a, b = hooked.estimator, plain.estimator
    np.testing.assert_array_equal(
        a.get_counts_df(toy.index)["count"], b.get_counts_df(toy.index)["count"]
    )
    assert (a.gdna_em_count, a.synthetic_count, a.gdna_intergenic_em_count) == (
        b.gdna_em_count,
        b.synthetic_count,
        b.gdna_intergenic_em_count,
    )
    assert mass.shape == (units["fid"].size, 4)


def test_a_pinned_arm_re_recorded_pairs_with_itself_at_exactly_zero(toy, shipped, tmp_path):
    again = _record(toy, tmp_path)
    row = PS.pair_records(_as_record(*shipped, "a"), _as_record(*again, "a2"))
    assert row["delta"]["brier"] == 0.0 and row["delta"]["mcb"] == 0.0
    assert sum(row["moved"].values()) == 0
    assert sum(row["sets"]["both"].values()) == row["common"]["a"]["n_forecast"]


def test_two_settings_pair_on_every_read_name(toy, shipped, tmp_path):
    silent = _record(toy, tmp_path, ["calibration.message_policy=silent"])
    row = PS.pair_records(_as_record(*shipped, "shipped"), _as_record(*silent, "silent"))
    assert row["varies"] == {"calibration.message_policy": [None, "silent"]}
    total = sum(sum(row["sets"][s].values()) for s in ("both", "a_only", "b_only", "neither"))
    assert total == shipped[0]["key"].size
    assert row["stamps"]["a"]["revision"] == row["stamps"]["b"]["revision"]


def test_the_record_files_round_trip_and_a_changed_file_is_refused(shipped, tmp_path):
    arrays, row = shipped
    PS.write_record(tmp_path, CONDITION, arrays, row)
    back = PS.load_record(tmp_path, CONDITION)
    for k in ("key", "kind", "status", "mass"):
        np.testing.assert_array_equal(back[k], arrays[k])
    # another run's arrays under this record's row
    PS.write_record(tmp_path / "other", CONDITION, {**arrays, "mass": arrays["mass"][::-1]}, row)
    (tmp_path / "other" / f"{CONDITION}.npz").replace(tmp_path / f"{CONDITION}.npz")
    with pytest.raises(SystemExit, match="digest"):
        PS.load_record(tmp_path, CONDITION)


def test_offsetting_locus_errors_are_refused_even_if_the_library_closes(toy, tmp_path, monkeypatch):
    original = PS.compose

    def shifted(run, pairs):
        # Transfer mass only in the solver-side ledger, leaving every
        # read, posterior and library total unchanged.
        totals = dict(run.locus_totals)
        a, b = sorted(totals)[:2]
        for locus, delta in ((a, 1e-6), (b, -1e-6)):
            dna, rna = totals[locus]
            totals[locus] = (dna + delta, rna)
        return original(dataclasses.replace(run, locus_totals=totals), pairs)

    monkeypatch.setattr(PS, "compose", shifted)
    _, row = _record(toy, tmp_path)
    assert not row["accepted"]
    assert row["checks"]["locus_gdna_over_bound"] == 2
    assert row["checks"]["closure_over_bound"] == 0


def test_a_swapped_class_on_a_real_run_is_refused(toy, tmp_path, monkeypatch):
    """Break the fixed code: count the annotated column as gDNA and the gDNA column as annotated. The closure and the
    winner check must fire."""
    ann, gdna = PS.ANN, PS.GDNA
    monkeypatch.setattr(PS, "ANN", gdna)
    monkeypatch.setattr(PS, "GDNA", ann)
    _, row = _record(toy, tmp_path)
    assert not row["accepted"]
    assert row["checks"]["closure_over_bound"] >= 2
    assert row["checks"]["winner_above_its_class"] > 0


def _plant_capture(monkeypatch):
    """Plant a capture reading on the capture-OFF toy, whose reader reads none: the reader's own result with half its
    regions at efficiency 3, saturated at 3, at weight 1. It moves the toy's pools, so a record that never reached
    the ``no_capture`` arm reads it."""
    calibrate = importlib.import_module("rigel.calibration.calibrate")
    inner = calibrate._capture_fields

    def planted(*args, **kwargs):
        fields, reading = inner(*args, **kwargs)
        eff = np.array(fields["gdna_capture_efficiency_region"], dtype=np.float64)
        eff[: eff.size // 2] = 3.0
        return dict(
            fields,
            gdna_capture_efficiency_region=eff,
            gdna_capture_saturation=3.0,
            gdna_capture_weight=1.0,
        ), reading

    monkeypatch.setattr(calibrate, "_capture_fields", planted)


def _state_the_exons_as_raised(monkeypatch):
    """No exon of the toy lies between two introns, so nothing there could show capture."""
    calibrate = importlib.import_module("rigel.calibration.calibrate")
    monkeypatch.setattr(calibrate, "_exons_raised", lambda *_: 1.0)


def test_a_no_capture_record_reads_no_capture_and_closes_on_quant_accuracys_no_capture_pools(
    toy, tmp_path, monkeypatch
):
    """Every capture-ON row is read beside ``no_capture``, so a record can run under it: every capture efficiency
    read as 1, through ``quant_accuracy.install_no_capture`` and refused by its ``check_no_capture``. Under a planted
    capture reading the shipped record reads the plant and the ``no_capture`` record does not: its pools are
    ``quant_accuracy.py --arm no_capture``'s on the same run, bit for bit, and the pair names the arm as what varies."""
    _state_the_exons_as_raised(monkeypatch)
    qa = PS.sibling("quant_accuracy.py")
    cfg = PS.protocol_config([])
    restore, _ = qa.install_no_capture()
    try:
        plain = run_pipeline(str(toy.bam_path), toy.index, cfg)
    finally:
        restore()
    want = qa.score_library(plain, plain.estimator.get_counts_df(toy.index), {})

    _plant_capture(monkeypatch)
    base = PS.record_bam("base", toy.bam_path, toy.index, cfg, tmp_path / "work", {}, CONDITION)
    nc = PS.record_bam(
        "nc", toy.bam_path, toy.index, cfg, tmp_path / "work", {}, CONDITION, qa_arm="no_capture"
    )
    for arrays, row in (base, nc):
        assert row["accepted"], row["checks"]
    pools = ("annotated_est", "nascent_est", "gdna_est", "n_intergenic_gdna")
    assert [nc[1]["library"][k] for k in pools] == [want[k] for k in pools]
    assert base[1]["library"]["annotated_est"] != want["annotated_est"], (
        "the plant moved nothing, so this test checks nothing"
    )
    assert (base[1]["qa_arm"], nc[1]["qa_arm"]) == ("base", "no_capture")
    row = PS.pair_records(_as_record(*base, "base"), _as_record(*nc, "nc"))
    assert row["varies"] == {"qa_arm": ["base", "no_capture"]}
    assert sum(row["moved"].values()) > 0


def test_a_no_capture_record_whose_run_read_capture_is_refused(toy, tmp_path, monkeypatch):
    """Break the arm: its wrapper installed, but the reading it replaces handed back untouched. The record must refuse
    the run rather than record the shipped reading as ``no_capture``."""
    _state_the_exons_as_raised(monkeypatch)
    qa = PS.sibling("quant_accuracy.py")
    _plant_capture(monkeypatch)
    real = qa.install_no_capture

    def inert():
        restore, fired = real()
        restore()
        return (lambda: None), {"n": 1}

    monkeypatch.setattr(qa, "install_no_capture", inert)
    with pytest.raises(RuntimeError, match="no_capture"):
        PS.record_bam(
            "nc",
            toy.bam_path,
            toy.index,
            PS.protocol_config([]),
            tmp_path / "work",
            {},
            CONDITION,
            qa_arm="no_capture",
        )


def test_a_mis_joined_read_name_on_real_records_is_refused(shipped):
    arrays, row = shipped
    shifted = {**arrays, "key": np.roll(arrays["key"], 1)}
    with pytest.raises(SystemExit, match="same_source"):
        PS.pair_records(_as_record(arrays, row, "a"), _as_record(shifted, row, "b"))


def test_same_name_and_read_keys_do_not_establish_bam_identity(shipped, toy):
    arrays, meta = shipped
    assert meta["bam_sha256"] == PS._sha256(toy.bam_path)
    assert meta["build_sha256"] == PS._build_sha256()
    a = _as_record(arrays, meta, "a")
    b = _as_record(arrays, {**meta, "bam_sha256": "1" * 64}, "b")
    with pytest.raises(SystemExit, match="BAM bytes"):
        PS.pair_records(a, b)
    b = _as_record(arrays, {**meta, "not_in_bam": {**meta["not_in_bam"], "gdna": 12}}, "b")
    with pytest.raises(SystemExit, match="same_origin_totals"):
        PS.pair_records(a, b)


@pytest.mark.parametrize("action", ["metadata", "replace", "rewrite", "missing"])
def test_bam_revision_during_recording(toy, tmp_path, monkeypatch, action):
    """A fresh NFS file can change ctime after closing. A same-size edit can restore mtime."""
    bam = tmp_path / "reads.bam"
    content = toy.bam_path.read_bytes()
    bam.write_bytes(content)
    original = PS.capture_run

    def change_after_read(*args):
        result = original(*args)
        before = bam.stat()
        if action == "missing":
            bam.unlink()
        elif action == "metadata":
            bam.chmod(0o400)
        else:
            if action == "replace":
                other = tmp_path / "replacement"
                other.write_bytes(content)
                other.replace(bam)
            else:
                bam.write_bytes(bytes([content[0] ^ 1]) + content[1:])
            os.utime(bam, ns=(before.st_atime_ns, before.st_mtime_ns))
        return result

    monkeypatch.setattr(PS, "capture_run", change_after_read)
    work = tmp_path / "work"

    def record():
        return PS.record_bam("arm", bam, toy.index, PS.protocol_config([]), work, {}, CONDITION)

    if action == "metadata":
        _, row = record()
        assert row["accepted"]
        assert row["bam_sha256"] == PS._sha256(toy.bam_path)
    else:
        with pytest.raises(SystemExit, match="input BAM changed"):
            record()
    assert list(work.iterdir()) == []


def test_two_builds_of_one_version_are_distinct(shipped):
    arrays, row = shipped
    a = _as_record(arrays, row, "a")
    b = _as_record(arrays, {**row, "build_sha256": "e" * 64}, "b")
    pair = PS.pair_records(a, b)
    assert pair["varies"] == {"build_sha256": [row["build_sha256"], "e" * 64]}
    assert pair["stamps"]["b"]["build_sha256"] == "e" * 64
    PS.check_pair_file([pair])


@pytest.mark.parametrize("field", ["bam_sha256", "build_sha256"])
@pytest.mark.parametrize("bad", [None, "", 42, "g" * 64, "d" * 63])
def test_pairing_requires_valid_digests(shipped, field, bad):
    arrays, row = shipped
    record = _as_record(arrays, {**row, field: bad}, "a")
    with pytest.raises(SystemExit, match=field):
        PS.pair_records(record, record)


def test_legacy_tables_remain_readable_but_new_joins_must_be_verified(shipped):
    record = _as_record(*shipped, "a")
    legacy = PS.pair_records(record, record)
    for arm in legacy["stamps"].values():
        del arm["bam_sha256"], arm["build_sha256"]
    PS.report([legacy])
    assert "Historical" in PS._header_lines([legacy])[-1]
    del record["meta"]["bam_sha256"], record["meta"]["build_sha256"]
    with pytest.raises(SystemExit, match="Re-record"):
        PS.pair_records(record, record)


def _two_conditions(tmp_path, shipped, **changes):
    arrays, meta = shipped
    a, b = tmp_path / "a", tmp_path / "b"
    other = "toy_ss_0.50_capture_off"
    for path in (a, b):
        PS.write_record(path, CONDITION, arrays, {**meta, "arm": path.name})
        row = {**meta, "arm": path.name, "condition": other, "bam_sha256": "b" * 64, **changes}
        PS.write_record(path, other, arrays, row)
    return a, b


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("settings", {"em.assignment_mode": "fractional", "calibration.message_policy": "silent"}),
        ("qa_arm", "no_capture"),
        ("revision", "r2"),
        ("build_sha256", "7" * 64),
    ],
)
def test_two_arms_changing_together_cannot_be_pooled(tmp_path, shipped, key, value):
    a, b = _two_conditions(tmp_path, shipped, **{key: value})
    with pytest.raises(SystemExit, match="different arms"):
        PS.pair_dirs(a, b)


def test_two_conditions_need_distinct_names_and_may_have_different_inputs(tmp_path, shipped):
    a, b = _two_conditions(tmp_path, shipped)
    rows = PS.pair_dirs(a, b)
    assert len(rows) == 2
    PS.check_pair_file(rows)
    assert len({r["stamps"]["a"]["bam_sha256"] for r in rows}) == 2
    with pytest.raises(SystemExit, match="distinct conditions"):
        PS.pair_dirs(a, b, [CONDITION, CONDITION])
    with pytest.raises(SystemExit, match="distinct conditions"):
        PS.check_pair_file([rows[0], rows[0]])
    rows[0]["stamps"]["b"]["bam_sha256"] = "f" * 64
    with pytest.raises(SystemExit, match="BAM bytes"):
        PS.check_pair_file(rows)


def test_condition_files_cannot_impersonate_another_row(tmp_path, shipped):
    a, _ = _two_conditions(tmp_path, shipped)
    other = next(p for p in a.glob("*.json") if p.stem != CONDITION)
    (a / f"{CONDITION}.json").write_bytes(other.read_bytes())
    with pytest.raises(SystemExit, match="condition or fragment"):
        PS.load_record(a, CONDITION)


def test_paired_reader_loads_the_very_archive_it_hashed(shipped, tmp_path, monkeypatch):
    arrays, row = shipped
    PS.write_record(tmp_path, CONDITION, arrays, row)
    replacement = tmp_path / "replacement.npz"
    np.savez(replacement, **{**arrays, "mass": np.zeros_like(arrays["mass"])})
    load = np.load

    def replace_after_hash(*args, **kwargs):
        replacement.replace(tmp_path / f"{CONDITION}.npz")
        return load(*args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(np, "load", replace_after_hash)
        read = PS.load_record(tmp_path, CONDITION)
    np.testing.assert_array_equal(read["mass"], arrays["mass"])
    with pytest.raises(SystemExit, match="digest"):
        PS.load_record(tmp_path, CONDITION)


def test_paired_writers_are_independent_only_for_distinct_conditions(
    shipped, tmp_path, monkeypatch
):
    from rigel._locking import LockError

    arrays, row = shipped
    other = "other_ss_0.99_capture_on"
    digest = PS._sha256
    attempts = []

    def compete(path):
        monkeypatch.setattr(PS, "_sha256", digest)
        PS.write_record(tmp_path, other, arrays, {**row, "condition": other})
        with pytest.raises(LockError, match="already locked"):
            PS.write_record(tmp_path, CONDITION, {}, {**row, "accepted": False})
        attempts.append(path)
        return digest(path)

    monkeypatch.setattr(PS, "_sha256", compete)
    PS.write_record(tmp_path, CONDITION, arrays, row)
    assert len(attempts) == 1
    assert PS.recorded_conditions(tmp_path) == sorted([CONDITION, other])
    for name in (CONDITION, other):
        np.testing.assert_array_equal(PS.load_record(tmp_path, name)["mass"], arrays["mass"])


def test_paired_write_failure_leaves_no_partial_archive(shipped, tmp_path, monkeypatch):
    arrays, row = shipped
    PS.write_record(tmp_path, CONDITION, arrays, row)
    files = set(tmp_path.iterdir())

    def fail(stream, **kwargs):
        stream.write(b"partial")
        raise OSError("no space")

    monkeypatch.setattr(np, "savez_compressed", fail)
    with pytest.raises(OSError, match="no space"):
        PS.write_record(tmp_path, CONDITION, arrays, row)
    assert set(tmp_path.iterdir()) == files
    np.testing.assert_array_equal(PS.load_record(tmp_path, CONDITION)["mass"], arrays["mass"])


def test_paired_scratch_never_borrows_a_pid_named_bam(toy, tmp_path):
    import os

    work = tmp_path / "work"
    work.mkdir()
    other_job = work / f".{CONDITION}.{os.getpid()}.annotated.bam"
    other_job.write_bytes(b"another node")
    _record(toy, tmp_path)
    assert list(work.iterdir()) == [other_job]
    assert other_job.read_bytes() == b"another node"


@pytest.mark.parametrize("flagged", [0, 1, 2])
def test_one_flagged_record_takes_the_fragment_id_from_its_whole_read_pair(flagged):
    """As the scan leaves a copy out at every place it aligns to, whichever of its records carries the flag."""
    copy = [
        ("copy", flag | (0x400 if i == flagged else 0), None)
        for i, flag in enumerate((0x41, 0x81, 0x141))
    ]
    records = copy + [("read", 0x41, 1), ("read", 0x81, 1)]
    pairs = PS.read_pairs(records, skip_duplicates=True, kind_of=lambda name: 0)
    assert pairs.eligible.tolist() == [False, True] and pairs.zf_on_filtered == 0
    assert PS.read_pairs(records, False, lambda name: 0).eligible.tolist() == [True, True]
    tagged = [(name, flag, 1) for name, flag, _ in records]
    assert PS.read_pairs(tagged, True, lambda name: 0).zf_on_filtered == 1


def test_group_audit_tracks_fragment_ids_across_loci(toy, tmp_path):
    """Assign independent groups to eligible pairs before partitioning into loci."""
    cfg = PS.protocol_config([])
    pairs = PS.read_pairs(PS._bam_records(toy.bam_path), cfg.scan.skip_duplicates)
    groups = np.random.default_rng(824).integers(2, size=pairs.eligible.sum(), dtype=np.uint8)
    result, units, mass, _ = PS.capture_run(
        toy.bam_path, toy.index, cfg, tmp_path / "a.bam", group_by_fragment=groups
    )
    fid = units["fid"]
    assert len(np.unique(units["lid"])) > 1
    assert np.any(fid != np.arange(len(fid)))
    est = result.estimator
    grouped = units["group_mass"]
    np.testing.assert_allclose(grouped.sum(axis=1), est.em_counts.sum(axis=1), atol=0, rtol=2e-15)
    spans = toy.index.t_df["is_synthetic"].to_numpy(dtype=bool)
    for group in (0, 1):
        values = mass[groups[fid] == group]
        for mask, column in [(spans, PS.NAS), (~spans, PS.ANN)]:
            total = grouped[mask, group].sum()
            assert total > 0
            assert total == pytest.approx(values[:, column].sum(), rel=2e-14, abs=0)
    with pytest.raises(ValueError, match="outside the group vector"):
        PS.capture_run(
            toy.bam_path, toy.index, cfg, tmp_path / "b.bam", group_by_fragment=groups[:1]
        )
