"""Hygiene and defensive-validation gates for scan-cache atomicity/validation and sim capture YAML parsing."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np
import pytest

import _scan_cache as scan_cache
from _scan_cache import (
    MANIFEST_JSON,
    PAYLOAD_NPZ,
    STRAND_NPZ,
    ScanCacheKeyError,
    _payload_from_parts,
    _strand_arrays,
    _strand_from_arrays,
    check_scan_cache,
    read_scan_cache,
    write_scan_cache,
)
from _sim_config import parse_yaml_config


# ── fixtures ─────────────────────────────────────────────────────────────────────────────────────


@pytest.fixture(scope="module")
def scanned_fixture(tmp_path_factory):
    """A real tiny scan producing non-empty banks and a non-empty deferred side buffer."""
    from rigel.config import BamScanConfig
    from rigel.pipeline import scan_and_buffer
    from rigel.sim import ReadSimConfig, Scenario

    work = tmp_path_factory.mktemp("hygiene_scan_cache")
    scenario = Scenario("hygiene", genome_length=6000, seed=1234, work_dir=work / "sim")
    scenario.add_gene(
        "g1",
        "+",
        [{"t_id": "t1", "exons": [(200, 400), (600, 800), (1200, 1500)], "abundance": 60}],
    )
    scenario.add_gene(
        "g2",
        "-",
        [{"t_id": "t2", "exons": [(2500, 2700), (3000, 3200)], "abundance": 40}],
    )
    result = scenario.build_oracle(
        n_fragments=400,
        sim_config=ReadSimConfig(
            frag_mean=200,
            frag_std=40,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=0.99,
            seed=1234,
        ),
    )
    scan = BamScanConfig(sj_strand_tag="auto")
    _stats, strand_model, _buffer, payload = scan_and_buffer(
        str(result.bam_path), result.index, scan
    )
    yield result.index, str(result.bam_path), scan, payload, strand_model
    scenario.cleanup()


def _cached_parts(scanned_fixture, tmp_path: Path) -> tuple[dict[str, np.ndarray], dict]:
    """Write a valid cache and return copies of its ``(arrays, payload_scalars)`` for mutation tests."""
    index, bam, scan, payload, strand_model = scanned_fixture
    cache_dir = tmp_path / "parts_cache"
    write_scan_cache(
        cache_dir,
        payload=payload,
        strand_model=strand_model,
        index=index,
        bam=bam,
        scan_config=scan,
    )
    manifest = json.loads((cache_dir / MANIFEST_JSON).read_text())
    with np.load(cache_dir / PAYLOAD_NPZ) as data:
        arrays = {name: np.array(data[name], copy=True) for name in data.files}
    return arrays, copy.deepcopy(manifest["payload_scalars"])


# ── scan cache atomic writes ─────────────────────────────────────────────────────────────────────


class TestScanCacheAtomicWrites:
    def test_write_publishes_data_files_before_manifest_and_leaves_no_tmp_files(
        self, scanned_fixture, tmp_path, monkeypatch
    ):
        """`payload.npz` and `strand.npz` must be published via `publish` before `manifest.json`
        (the completion marker), leaving the three data files and their persistent lock."""
        index, bam, scan, payload, strand_model = scanned_fixture
        cache_dir = tmp_path / "ordered"
        published: list[str] = []
        real_publish = scan_cache.publish

        def spy_publish(path, writer):
            published.append(Path(path).name)
            return real_publish(path, writer)

        monkeypatch.setattr(scan_cache, "publish", spy_publish)
        write_scan_cache(
            cache_dir,
            payload=payload,
            strand_model=strand_model,
            index=index,
            bam=bam,
            scan_config=scan,
        )

        assert published == [PAYLOAD_NPZ, STRAND_NPZ, MANIFEST_JSON]
        assert sorted(p.name for p in cache_dir.iterdir()) == sorted(
            [MANIFEST_JSON, PAYLOAD_NPZ, STRAND_NPZ, ".rigel.lock"]
        )
        lock = cache_dir / ".rigel.lock"
        assert lock.is_file() and not lock.is_symlink() and lock.stat().st_size == 0

    @pytest.mark.parametrize("fail_target", [PAYLOAD_NPZ, STRAND_NPZ, MANIFEST_JSON])
    def test_failed_mid_write_retires_manifest_and_leaves_no_tmp_siblings(
        self, scanned_fixture, tmp_path, monkeypatch, fail_target
    ):
        """If writing any of the three cache files fails mid-way (after partial bytes hit the
        temporary sibling), no `.tmp` sibling remains, the failing target is never left partially
        written, and `manifest.json` was retired before archive writes so the directory never
        reads as a torn/mixed cache."""
        index, bam, scan, payload, strand_model = scanned_fixture
        cache_dir = tmp_path / f"fail_{fail_target}"
        write_scan_cache(
            cache_dir,
            payload=payload,
            strand_model=strand_model,
            index=index,
            bam=bam,
            scan_config=scan,
        )
        prior_bytes = (cache_dir / fail_target).read_bytes()
        real_publish = scan_cache.publish

        def failing_publish(path, writer):
            if Path(path).name == fail_target:

                def broken_writer(tmp: Path) -> None:
                    tmp.write_bytes(b"corrupt-partial-write")
                    raise OSError(f"simulated crash while writing {fail_target}")

                return real_publish(path, broken_writer)
            return real_publish(path, writer)

        monkeypatch.setattr(scan_cache, "publish", failing_publish)
        with pytest.raises(OSError, match="simulated crash"):
            write_scan_cache(
                cache_dir,
                payload=payload,
                strand_model=strand_model,
                index=index,
                bam=bam,
                scan_config=scan,
            )

        names = [p.name for p in cache_dir.iterdir()]
        assert not any(".tmp" in name for name in names), f"leftover temp files: {names}"
        assert not (cache_dir / MANIFEST_JSON).exists()
        if fail_target != MANIFEST_JSON:
            assert (cache_dir / fail_target).read_bytes() == prior_bytes
        with pytest.raises(FileNotFoundError):
            check_scan_cache(cache_dir, index, scan_config=scan)
        with pytest.raises(FileNotFoundError):
            read_scan_cache(cache_dir, index, scan)

    def test_interrupted_overwrite_after_payload_publish_leaves_no_manifest(
        self, scanned_fixture, tmp_path, monkeypatch
    ):
        """An overwrite stopped after `payload.npz` is published must leave no `manifest.json`,
        so `check_scan_cache` / `read_scan_cache` refuse it as absent rather than silently
        loading mixed arrays under the old manifest."""
        index, bam, scan, payload, strand_model = scanned_fixture
        cache_dir = tmp_path / "torn_overwrite"
        write_scan_cache(
            cache_dir,
            payload=payload,
            strand_model=strand_model,
            index=index,
            bam=bam,
            scan_config=scan,
        )
        assert (cache_dir / MANIFEST_JSON).is_file()

        real_publish = scan_cache.publish
        published: list[str] = []

        def stop_after_payload(path, writer):
            name = Path(path).name
            if name == STRAND_NPZ:
                raise OSError("simulated crash after payload.npz publish")
            result = real_publish(path, writer)
            published.append(name)
            return result

        monkeypatch.setattr(scan_cache, "publish", stop_after_payload)
        with pytest.raises(OSError, match="after payload.npz"):
            write_scan_cache(
                cache_dir,
                payload=payload,
                strand_model=strand_model,
                index=index,
                bam=bam,
                scan_config=scan,
            )

        assert published == [PAYLOAD_NPZ]
        assert not (cache_dir / MANIFEST_JSON).exists()
        with pytest.raises(FileNotFoundError):
            check_scan_cache(cache_dir, index, scan_config=scan)
        with pytest.raises(FileNotFoundError):
            read_scan_cache(cache_dir, index, scan)

    def test_savez_compressed_receives_open_file_and_cleans_up_on_crash(
        self, scanned_fixture, tmp_path, monkeypatch
    ):
        """`np.savez_compressed` must receive an open binary file object so NumPy never appends
        `.npz` to the temporary sibling name, and a crash inside `savez_compressed` leaves the
        prior archive intact, no stray `.tmp` or `.tmp.npz` files, and no stale `manifest.json`."""
        index, bam, scan, payload, strand_model = scanned_fixture
        cache_dir = tmp_path / "savez_crash"
        write_scan_cache(
            cache_dir,
            payload=payload,
            strand_model=strand_model,
            index=index,
            bam=bam,
            scan_config=scan,
        )
        prior_payload = (cache_dir / PAYLOAD_NPZ).read_bytes()
        lock = cache_dir / ".rigel.lock"
        original_lock = lock.stat()
        seen_types: list[bool] = []

        def crashing_savez(file_obj, **kwargs):
            seen_types.append(hasattr(file_obj, "write"))
            file_obj.write(b"partial-zip-header")
            raise OSError("disk full during np.savez_compressed")

        monkeypatch.setattr(np, "savez_compressed", crashing_savez)
        with pytest.raises(OSError, match="disk full"):
            write_scan_cache(
                cache_dir,
                payload=payload,
                strand_model=strand_model,
                index=index,
                bam=bam,
                scan_config=scan,
            )

        assert seen_types == [True]
        assert (cache_dir / PAYLOAD_NPZ).read_bytes() == prior_payload
        assert sorted(p.name for p in cache_dir.iterdir()) == sorted(
            [PAYLOAD_NPZ, STRAND_NPZ, ".rigel.lock"]
        )
        assert lock.stat().st_ino == original_lock.st_ino


# ── scan cache payload validation ────────────────────────────────────────────────────────────────


class TestPayloadFromPartsValidation:
    def test_rejects_missing_array(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        del arrays["region_contained_count"]
        with pytest.raises(ScanCacheKeyError, match="region_contained_count"):
            _payload_from_parts(arrays, scalars)

    def test_rejects_missing_scalar(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        del scalars["max_length"]
        with pytest.raises(ScanCacheKeyError, match="max_length"):
            _payload_from_parts(arrays, scalars)

    def test_rejects_two_column_bank_collapsed_to_one_dimension(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        arrays["region_contained_count"] = arrays["region_contained_count"].ravel()
        with pytest.raises(ScanCacheKeyError, match="region_contained_count"):
            _payload_from_parts(arrays, scalars)

    def test_rejects_wrong_bank_row_count(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        arrays["region_contained_count"] = arrays["region_contained_count"][:-1]
        with pytest.raises(ScanCacheKeyError, match="region_contained_count"):
            _payload_from_parts(arrays, scalars)

    def test_rejects_wrong_bank_dtype(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        arrays["region_contained_count"] = arrays["region_contained_count"].astype(np.int64)
        with pytest.raises(ScanCacheKeyError, match="dtype"):
            _payload_from_parts(arrays, scalars)

    def test_rejects_single_column_bank_with_two_columns(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        col = arrays["boundary_unspliced_mass"]
        arrays["boundary_unspliced_mass"] = np.column_stack([col, col])
        with pytest.raises(ScanCacheKeyError, match="boundary_unspliced_mass"):
            _payload_from_parts(arrays, scalars)

    def test_rejects_flattened_pool_lengths(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        arrays["pool_lengths"] = arrays["pool_lengths"].ravel()
        with pytest.raises(ScanCacheKeyError, match="pool_lengths"):
            _payload_from_parts(arrays, scalars)

    def test_rejects_start_count_ledger_mismatch(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        scalars["qc"]["deposited"] += 1
        with pytest.raises(ScanCacheKeyError, match="region_start_count"):
            _payload_from_parts(arrays, scalars)

    def test_rejects_deposited_lengths_ledger_mismatch(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        arrays["deposited_lengths"][0] += np.uint32(1)
        with pytest.raises(ScanCacheKeyError, match="deposited_lengths"):
            _payload_from_parts(arrays, scalars)

    def test_rejects_inconsistent_partition_offsets(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        arrays["ref_region_offsets"][-1] += 1
        with pytest.raises(ScanCacheKeyError, match="ref_region_offsets"):
            _payload_from_parts(arrays, scalars)

    def test_rejects_corrupt_deferred_bank_dtype_and_missing_field(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        arrays_bad_dtype = dict(arrays)
        arrays_bad_dtype["deferred__ref"] = arrays["deferred__ref"].astype(np.int32)
        with pytest.raises(ScanCacheKeyError, match="int64"):
            _payload_from_parts(arrays_bad_dtype, scalars)

        arrays_missing = dict(arrays)
        del arrays_missing["deferred__clip"]
        with pytest.raises(ScanCacheKeyError, match="clip"):
            _payload_from_parts(arrays_missing, scalars)

    def test_rejects_gap_resolution_deferred_mismatch(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        scalars["gap_resolution"]["gap_deferred_rna_or_gdna"] += 1
        with pytest.raises(ScanCacheKeyError, match="gap census"):
            _payload_from_parts(arrays, scalars)

    def test_rejects_non_none_drain_in_cache(self, scanned_fixture, tmp_path):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        scalars["drain"] = {"offered": 0}
        with pytest.raises(ScanCacheKeyError, match="drain"):
            _payload_from_parts(arrays, scalars)

    @pytest.mark.parametrize("field", ["n_refs", "max_length", "mismatches", "aligned_bases"])
    @pytest.mark.parametrize(
        "bad_value",
        [True, False, 1.5, "10", None, -1],
        ids=["bool_true", "bool_false", "float", "str", "none", "negative"],
    )
    def test_rejects_non_int_or_negative_top_level_scalars(
        self, scanned_fixture, tmp_path, field, bad_value
    ):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        scalars[field] = bad_value
        with pytest.raises(ScanCacheKeyError, match=field):
            _payload_from_parts(arrays, scalars)

    @pytest.mark.parametrize(
        ("block", "field"),
        [
            ("qc", "deposited"),
            ("qc", "dropped_too_long"),
            ("gap_resolution", "gap_resolved_spliced"),
            ("gap_resolution", "gap_deferred_rna_or_gdna"),
        ],
    )
    @pytest.mark.parametrize(
        "bad_value",
        [True, 1.5, "5", None, -1],
        ids=["bool", "float", "str", "none", "negative"],
    )
    def test_rejects_non_int_or_negative_nested_qc_and_gap_scalars(
        self, scanned_fixture, tmp_path, block, field, bad_value
    ):
        arrays, scalars = _cached_parts(scanned_fixture, tmp_path)
        scalars[block][field] = bad_value
        with pytest.raises(ScanCacheKeyError, match=field):
            _payload_from_parts(arrays, scalars)

    def test_corrupt_cache_triggers_load_or_build_oracle_rebuild(self, scanned_fixture, tmp_path):
        """A corrupt on-disk scan cache must raise `ScanCacheKeyError` so `load_or_build_oracle`
        rebuilds it cleanly instead of crashing with an uncaught `ValueError`."""
        from _oracle_arms import load_or_build_oracle
        from rigel.calibration.region_arrays import RegionArrays
        from rigel.config import PipelineConfig
        from rigel.pipeline import drain_side_buffer

        index, bam, scan, payload, strand_model = scanned_fixture
        cfg = PipelineConfig(scan=scan)
        regions = RegionArrays.from_index(index)
        lift: dict = {}
        drained = drain_side_buffer(
            payload, index, strand_model, regions=regions, seed=cfg.second_pass_seed, lift=lift
        )
        work_dir = tmp_path / "oracle_work"
        cache_root = tmp_path / "oracle_cache"
        tag = "cond"

        truth_first = load_or_build_oracle(
            bam, index, cfg, work_dir, tag, drained, cache_root, lift=lift
        )

        # Corrupt one origin's cached payload.npz by dropping a required array.
        corrupt_dir = cache_root / tag / "annotated"
        with np.load(corrupt_dir / PAYLOAD_NPZ) as data:
            arrays = {name: np.array(data[name], copy=True) for name in data.files}
        del arrays["region_contained_count"]
        np.savez_compressed(corrupt_dir / PAYLOAD_NPZ, **arrays)

        with pytest.raises(ScanCacheKeyError, match="region_contained_count"):
            read_scan_cache(corrupt_dir, index, scan)

        # load_or_build_oracle(force=False) must catch ScanCacheKeyError and rebuild cleanly.
        truth_rebuilt = load_or_build_oracle(
            bam, index, cfg, work_dir, tag, drained, cache_root, lift=lift, force=False
        )
        assert np.array_equal(
            truth_rebuilt.parts["annotated"].region_contained_count,
            truth_first.parts["annotated"].region_contained_count,
        )
        assert np.array_equal(
            truth_rebuilt.parts["gdna"].region_contained_count,
            truth_first.parts["gdna"].region_contained_count,
        )
        # Rebuilt cache now loads cleanly without error.
        reloaded = read_scan_cache(corrupt_dir, index, scan)
        assert reloaded.payload.graph_hash == payload.graph_hash


# ── scan cache strand model validation ───────────────────────────────────────────────────────────


class TestStrandFromArraysValidation:
    def test_round_trips_unstranded_zero_spliced_obs_models(self):
        """An unstranded/unspliced scan with `n_spliced_obs == 0` (both `sj_table=None` and
        `SJStrandTable.empty()`) must survive `_strand_arrays` -> `_strand_from_arrays` intact."""
        from rigel.strand_model import SJStrandTable, StrandModel, StrandModels

        for empty_table in (None, SJStrandTable.empty()):
            models = StrandModels(
                exonic_spliced=StrandModel(sj_table=empty_table),
                exonic=StrandModel(),
            )
            rebuilt = _strand_from_arrays(_strand_arrays(models))
            assert rebuilt.exonic_spliced.n_observations == 0
            if empty_table is None:
                assert rebuilt.exonic_spliced.sj_table is None
            else:
                assert rebuilt.exonic_spliced.sj_table is not None
                assert rebuilt.exonic_spliced.sj_table.n_sj == 0

    @pytest.mark.parametrize(
        "bad_has_table",
        [
            np.array([], dtype=bool),
            np.array(True, dtype=bool),
            np.array([True, False], dtype=bool),
            np.array([1], dtype=np.int64),
            np.array([1], dtype=np.uint8),
        ],
        ids=["empty", "scalar_0d", "len_2", "int64_dtype", "uint8_dtype"],
    )
    def test_rejects_corrupt_has_table_shape_or_dtype(self, scanned_fixture, bad_has_table):
        strand_model = scanned_fixture[4]
        data = _strand_arrays(strand_model)
        data["exonic_spliced__has_table"] = bad_has_table
        with pytest.raises(ScanCacheKeyError, match="has_table"):
            _strand_from_arrays(data)

    @pytest.mark.parametrize(
        "bad_dtype",
        [np.float64, np.int32, np.bool_],
        ids=["float64", "int32", "bool"],
    )
    def test_rejects_corrupt_counts_dtype(self, scanned_fixture, bad_dtype):
        strand_model = scanned_fixture[4]
        data = _strand_arrays(strand_model)
        data["exonic_spliced__counts"] = data["exonic_spliced__counts"].astype(bad_dtype)
        with pytest.raises(ScanCacheKeyError, match="counts"):
            _strand_from_arrays(data)

    def test_rejects_2d_or_mismatched_sj_table_columns(self, scanned_fixture):
        strand_model = scanned_fixture[4]
        assert strand_model.exonic_spliced.sj_table is not None
        assert strand_model.exonic_spliced.sj_table.n_sj > 0

        data_2d = _strand_arrays(strand_model)
        data_2d["exonic_spliced__sj_n_sense"] = data_2d["exonic_spliced__sj_n_sense"][:, None]
        with pytest.raises(ScanCacheKeyError, match="expected 1D"):
            _strand_from_arrays(data_2d)

        data_mismatch = _strand_arrays(strand_model)
        data_mismatch["exonic_spliced__sj_n_antisense"] = data_mismatch[
            "exonic_spliced__sj_n_antisense"
        ][:-1]
        with pytest.raises(ScanCacheKeyError, match="n_antisense"):
            _strand_from_arrays(data_mismatch)


# ── sim config capture YAML validation ───────────────────────────────────────────────────────────


def _parse_capture(tmp_path: Path, capture_yaml: str):
    config_path = tmp_path / "sim.yaml"
    config_path.write_text("genome: /tmp/genome.fa\ngtf: /tmp/genes.gtf\n" + capture_yaml)
    return parse_yaml_config(config_path)


class TestCaptureConfigValidation:
    @pytest.mark.parametrize(
        "capture_yaml",
        [
            "",
            "capture: {}\n",
            "capture: null\n",
            "capture:\n  enabled: false\n",
            "capture:\n  enabled: false\n  off_target_weight: 2.0\n",
        ],
        ids=["omitted", "empty_map", "null", "disabled", "disabled_with_params"],
    )
    def test_accepts_omitted_empty_or_explicitly_disabled_capture(self, tmp_path, capture_yaml):
        cfg = _parse_capture(tmp_path, capture_yaml)
        assert cfg.capture.probes is None
        assert cfg.capture_configs == []

    def test_accepts_disabled_scenario_in_capture_configs(self, tmp_path):
        cfg = _parse_capture(
            tmp_path,
            'capture:\n  off_target_weight: 1.0\n  configs:\n    - {label: "off", enabled: false}\n',
        )
        assert len(cfg.capture_configs) == 1
        assert cfg.capture_configs[0].label == "off"
        assert cfg.capture_configs[0].config.probes is None

    def test_accepts_probes_inherited_from_capture_defaults(self, tmp_path):
        cfg = _parse_capture(
            tmp_path,
            "capture:\n"
            "  probes: /tmp/probes.bed\n"
            "  configs:\n"
            '    - {label: "off", enabled: false}\n'
            '    - {label: "tight", off_target_weight: 0.5}\n',
        )
        assert cfg.capture_configs[0].config.probes is None
        assert cfg.capture_configs[1].config.probes == "/tmp/probes.bed"
        assert cfg.capture_configs[1].config.off_target_weight == pytest.approx(0.5)

    @pytest.mark.parametrize(
        "capture_yaml",
        [
            "capture:\n  enabled: true\n",
            "capture:\n  off_target_weight: 2.0\n",
            'capture:\n  probes: ""\n',
            'capture:\n  probes: "   "\n',
            "capture:\n  probes: null\n",
            'capture:\n  configs:\n    - {label: "on"}\n',
            'capture:\n  configs:\n    - {label: "on", enabled: true}\n',
            "capture:\n  configs:\n    - {}\n",
            'capture:\n  off_target_weight: 1.0\n  configs:\n    - {label: "on"}\n',
        ],
        ids=[
            "enabled_true_no_probes",
            "non_empty_settings_no_probes",
            "empty_probes_string",
            "whitespace_probes_string",
            "null_probes",
            "configs_entry_no_probes_no_disabled",
            "configs_entry_enabled_true_no_probes",
            "configs_empty_entry",
            "configs_entry_with_defaults_no_probes",
        ],
    )
    def test_rejects_enabled_or_ambiguous_capture_without_probes(self, tmp_path, capture_yaml):
        with pytest.raises(ValueError, match="probes"):
            _parse_capture(tmp_path, capture_yaml)

    @pytest.mark.parametrize(
        "capture_yaml",
        [
            'capture:\n  enabled: "false"\n',
            'capture:\n  enabled: "true"\n  probes: /tmp/probes.bed\n',
            "capture:\n  enabled: 0\n",
            'capture:\n  configs:\n    - {label: "off", enabled: "false"}\n',
            'capture:\n  enabled: "false"\n  configs:\n    - {label: "off", enabled: false}\n',
        ],
        ids=[
            "string_false",
            "string_true",
            "int_zero",
            "configs_string_false",
            "defaults_string_false",
        ],
    )
    def test_rejects_non_boolean_enabled(self, tmp_path, capture_yaml):
        with pytest.raises(ValueError, match="boolean"):
            _parse_capture(tmp_path, capture_yaml)

    @pytest.mark.parametrize(
        "capture_yaml",
        [
            "capture:\n  probes: 123\n",
            "capture:\n  probes: true\n",
            'capture:\n  probes: ["a.bed"]\n',
            "capture:\n  probes: []\n",
            'capture:\n  configs:\n    - {label: "on", probes: 123}\n',
            'capture:\n  configs:\n    - {label: "on", probes: true}\n',
            'capture:\n  configs:\n    - {label: "on", probes: ["a.bed"]}\n',
            'capture:\n  configs:\n    - {label: "on", probes: []}\n',
        ],
        ids=[
            "int",
            "bool_true",
            "non_empty_list",
            "empty_list",
            "configs_int",
            "configs_bool_true",
            "configs_non_empty_list",
            "configs_empty_list",
        ],
    )
    def test_rejects_non_string_probes(self, tmp_path, capture_yaml):
        with pytest.raises(ValueError, match="path string"):
            _parse_capture(tmp_path, capture_yaml)

    @pytest.mark.parametrize(
        "capture_yaml",
        [
            "capture: false\n",
            "capture: []\n",
            'capture: ""\n',
            "capture: 0\n",
        ],
        ids=["false", "empty_list", "empty_string", "zero"],
    )
    def test_rejects_falsy_non_dict_capture_section(self, tmp_path, capture_yaml):
        with pytest.raises(ValueError, match="YAML mapping"):
            _parse_capture(tmp_path, capture_yaml)
