"""Scan once, calibrate many times, and refuse a cache whose index or BAM has moved underneath it.

The cache key covers the graph and reaches, transcript models, native resolver inputs and builds,
the scan's tally settings and a payload-schema digest that folds in the deposit rule. Anything
derivable from the index is rebuilt on load and never stored. The round trips compare arrays as arrays at any depth,
and each refusal is tested by tampering with exactly one part of the key.
"""

from __future__ import annotations

import dataclasses
import json
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from rigel import scan_payload
from rigel.calibration.region_arrays import RegionArrays
from rigel.calibration.splice_graph import EDGE_KIND_CONTIGUOUS, EDGE_KIND_SJ
from rigel.scan_payload import AccumulatorPayload, NativeDeferred

#: The scan cache is an instrument's helper (`scripts/design/_scan_cache.py`), imported by name as the instruments
#: import it.
import _scan_cache as scan_cache
from _scan_cache import (
    REACH_COLUMNS,
    ScanCacheKeyError,
    _payload_field_types,
    _schema_names,
    calibration_inputs,
    check_scan_cache,
    deposit_digest,
    index_derived_inputs,
    payload_schema_digest,
    reach_digest,
    read_scan_cache,
    write_scan_cache,
)


SEED = 1234


@pytest.fixture(scope="module")
def scanned(tmp_path_factory):
    """A real scan of a tiny oracle BAM: the payload, strand model and FL histograms it produced.

    The cache must reproduce what the scanner emitted, including the per-sj strand table and the five length
    pools, and a hand-built payload could not catch a field the writer forgot.
    """
    from rigel.config import BamScanConfig
    from rigel.pipeline import scan_and_buffer
    from rigel.sim import ReadSimConfig, Scenario

    work = tmp_path_factory.mktemp("scan_cache")
    scenario = Scenario("cache", genome_length=6000, seed=SEED, work_dir=work / "sim")
    scenario.add_gene(
        "g1",
        "+",
        [{"t_id": "t1", "exons": [(200, 400), (600, 800), (1200, 1500)], "abundance": 60}],
    )
    scenario.add_gene(
        "g2", "-", [{"t_id": "t2", "exons": [(2500, 2700), (3000, 3200)], "abundance": 40}]
    )
    scenario.add_gene("g3", "+", [{"t_id": "t3", "exons": [(4000, 4600)], "abundance": 25}])
    result = scenario.build_oracle(
        n_fragments=600,
        sim_config=ReadSimConfig(
            frag_mean=200,
            frag_std=40,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=0.99,
            seed=SEED,
        ),
    )
    scan = BamScanConfig(sj_strand_tag="auto")
    _stats, strand_model, _buffer, payload = scan_and_buffer(
        str(result.bam_path), result.index, scan
    )
    yield result.index, str(result.bam_path), scan, payload, strand_model
    scenario.cleanup()


def round_trip(scanned, tmp_path: Path) -> tuple:
    index, bam, scan, payload, strand_model = scanned
    cache_dir = tmp_path / "cache"
    write_scan_cache(
        cache_dir,
        payload=payload,
        strand_model=strand_model,
        index=index,
        bam=bam,
        scan_config=scan,
    )
    return cache_dir, read_scan_cache(cache_dir, index)


def _assert_round_trip(before, after, name: str) -> None:
    """``after`` is ``before``: an array by dtype, shape and content, a dataclass by type and then field by
    field over ``dataclasses.fields`` at whatever depth it nests, anything else by type and value. The scan's native
    side buffer is compared by its arrays, which are what the cache holds."""
    if isinstance(before, NativeDeferred):
        before = before.materialise()
    if isinstance(before, np.ndarray):
        assert isinstance(after, np.ndarray), f"{name} came back as {type(after).__name__}"
        assert after.dtype == before.dtype, f"{name} dtype moved"
        assert after.shape == before.shape, f"{name} shape moved"
        assert np.array_equal(after, before), f"{name} content moved"
    elif dataclasses.is_dataclass(before):
        assert type(after) is type(before), (
            f"{name} came back as {type(after).__name__}, not {type(before).__name__} — a bank "
            f"rebuilt as a plain dict has lost its validation as well as its type"
        )
        for sub in dataclasses.fields(before):
            _assert_round_trip(
                getattr(before, sub.name), getattr(after, sub.name), f"{name}.{sub.name}"
            )
    else:
        assert type(after) is type(before), (
            f"{name} came back as {type(after).__name__}, not {type(before).__name__}"
        )
        assert after == before, name


class TestTheCachedTallyIsTheScannedTally:
    """Byte-identity, field by field: the cached inputs must be the scanned inputs, array for array and
    dtype for dtype."""

    def test_every_payload_array_survives_the_round_trip_byte_identical(self, scanned, tmp_path):
        """Field by field, and one level down: a nested bank's arrays are the point, not its repr.

        ``dataclasses.asdict(after) == dataclasses.asdict(before)`` is a plain ``==``, which on a bank of
        arrays such as ``DeferredFragments`` either raises or, on a stringified bank, compares two truncated
        reprs and passes. Arrays are compared as arrays, with their dtype, at whatever depth they sit.
        """
        _cache_dir, cache = round_trip(scanned, tmp_path)
        original: AccumulatorPayload = scanned[3]
        for field in dataclasses.fields(AccumulatorPayload):
            _assert_round_trip(
                getattr(original, field.name), getattr(cache.payload, field.name), field.name
            )

    def test_the_side_buffer_survives_the_round_trip_and_is_not_empty(self, scanned, tmp_path):
        """Byte-identity over an empty bank is free, so the fixture must defer something.

        And the bank must come back as a ``DeferredFragments``, not as whatever JSON happened to hold. The write
        path splits a nested dataclass by the type of each sub-field because ``json.dumps(..., default=str)``
        would silently stringify an ndarray to a truncated repr.
        """
        from rigel.scan_payload import DeferredFragments

        _cache_dir, cache = round_trip(scanned, tmp_path)
        original: AccumulatorPayload = scanned[3]
        assert original.deferred.n_fragments > 0, (
            "nothing was deferred, so this round trip is asserted over an empty bank — which survives any "
            "serialisation at all. The fixture must produce an undetermined gap."
        )
        assert isinstance(cache.payload.deferred, DeferredFragments)
        for field in dataclasses.fields(DeferredFragments):
            before = getattr(original.deferred.materialise(), field.name)
            after = getattr(cache.payload.deferred, field.name)
            assert after.dtype == np.int64 == before.dtype, f"deferred.{field.name} dtype moved"
            assert np.array_equal(after, before), f"deferred.{field.name} content moved"
        assert cache.payload.gap_resolution == original.gap_resolution

    def test_the_strand_model_survives_field_by_field_including_its_per_sj_table(
        self, scanned, tmp_path
    ):
        """The 2x2 is the marginal of the per-sj table; the junction fit behind κ needs the table
        itself, so a cache that kept only the 2x2 would silently fall back to the pooled κ.

        Compared over ``dataclasses.fields`` at every level — the sub-models, their counters, the table's
        columns — and never over names written here. Every field has a default, so a list restating the
        cache's own would stay green beside it while a field both missed was dropped on write and
        defaulted on load.
        """
        _cache_dir, cache = round_trip(scanned, tmp_path)
        original = scanned[4]
        table = original.exonic_spliced.sj_table
        assert table is not None and table.n_sj > 0, (
            "the fixture's spliced model carries no per-sj table, so its round trip proves nothing"
        )
        _assert_round_trip(original, cache.strand_model, "strand_model")

    def test_an_added_strand_counter_is_written_and_read_back_not_defaulted(
        self, scanned, tmp_path, monkeypatch
    ):
        """Perturbation: a counter added to ``StrandModel`` must reach the cache. Every field has a
        default, so a layout that did not know the counter would drop it on write and fill in the default
        on load, and nothing would fail."""
        from rigel import strand_model

        @dataclasses.dataclass(frozen=True)
        class WithACounter(strand_model.StrandModel):
            added: int = 0

        monkeypatch.setattr(strand_model, "StrandModel", WithACounter)
        index, bam, scan, payload, original = scanned
        models = {}
        for i, field in enumerate(dataclasses.fields(original)):
            sub = getattr(original, field.name)
            kept = {f.name: getattr(sub, f.name) for f in dataclasses.fields(sub)}
            models[field.name] = WithACounter(**kept, added=7 + i)  # anything but the default
        widened = strand_model.StrandModels(**models)
        cache_dir = tmp_path / "cache"
        write_scan_cache(
            cache_dir,
            payload=payload,
            strand_model=widened,
            index=index,
            bam=bam,
            scan_config=scan,
        )
        _assert_round_trip(widened, read_scan_cache(cache_dir, index).strand_model, "strand_model")

    def test_a_strand_model_field_the_cache_cannot_store_is_refused(
        self, scanned, tmp_path, monkeypatch
    ):
        """A sub-model is cached as its int counters, one int64 vector, and its per-sj table. A field that
        is neither has no place in that layout, and packed into the vector it would be truncated to an
        int, so the write refuses it by name."""
        from rigel import strand_model

        @dataclasses.dataclass(frozen=True)
        class WithARate(strand_model.StrandModel):
            rate: float = 0.5

        monkeypatch.setattr(strand_model, "StrandModel", WithARate)
        index, bam, scan, payload, original = scanned
        with pytest.raises(TypeError, match="rate"):
            write_scan_cache(
                tmp_path / "refused",
                payload=payload,
                strand_model=original,
                index=index,
                bam=bam,
                scan_config=scan,
            )

    def test_the_fl_histograms_are_the_payload_and_are_not_cached_separately(
        self, scanned, tmp_path
    ):
        """There is nothing to cache beside the payload.

        Every fragment-length histogram is a field of the payload, so caching the payload caches them all, in
        one frame; a second FL block beside it could disagree. The derived pmfs are not cached, so that a change
        to ``build_fl_models`` applies to cached scans too.
        """
        import dataclasses

        from rigel.pipeline import library_fl_models

        _cache_dir, cache = round_trip(scanned, tmp_path)

        fields = {f.name for f in dataclasses.fields(cache)}
        assert not {"fl_global_counts", "fl_rna_counts", "fl_max_size"} & fields, (
            f"a separate fragment-length block survives on the cache: {sorted(fields)}"
        )

        # And the models rebuild from the cached payload alone, identically to the live scan's.
        index = scanned[0]
        live = library_fl_models(scanned[3], index, RegionArrays.from_index(index))
        cached = library_fl_models(cache.payload, index, RegionArrays.from_index(index))
        assert np.array_equal(cached.global_counts, live.global_counts)
        assert np.array_equal(cached.rna_counts, live.rna_counts)
        assert np.array_equal(cached.gdna_counts, live.gdna_counts)


class TestTheKeyRefusesAMovedIndex:
    def test_a_changed_graph_hash_is_refused(self, scanned, tmp_path):
        cache_dir, _cache = round_trip(scanned, tmp_path)
        manifest = json.loads((cache_dir / "manifest.json").read_text())
        manifest["graph_hash"] = "0" * 16
        (cache_dir / "manifest.json").write_text(json.dumps(manifest))
        with pytest.raises(ScanCacheKeyError, match="graph_hash"):
            read_scan_cache(cache_dir, scanned[0])

    def test_a_changed_reach_is_refused(self, scanned, tmp_path):
        """The one neither existing hash covers: an index rebuild can move the splice-junction
        reaches with `partition_hash` and `graph_hash` byte-identical, and this notices."""
        cache_dir, _cache = round_trip(scanned, tmp_path)
        manifest = json.loads((cache_dir / "manifest.json").read_text())
        manifest["reach_digest"] = "0" * 16
        (cache_dir / "manifest.json").write_text(json.dumps(manifest))
        with pytest.raises(ScanCacheKeyError, match="reach"):
            read_scan_cache(cache_dir, scanned[0])

    def test_a_cache_from_a_different_accumulator_schema_is_refused(self, scanned, tmp_path):
        """The gap none of the other three keys covers: the accumulator's own field list.

        `graph_hash` describes the index, `reach_digest` the reaches, the recorded `scan_config` the scan
        settings; none moves when the accumulator gains or loses a bank. Without this key such a cache is
        accepted and then dies deep in `_payload_from_parts` with a bare `KeyError`.
        """
        cache_dir, _cache = round_trip(scanned, tmp_path)
        manifest = json.loads((cache_dir / "manifest.json").read_text())
        manifest["payload_schema_digest"] = "0" * 16
        (cache_dir / "manifest.json").write_text(json.dumps(manifest))
        with pytest.raises(ScanCacheKeyError, match="schema"):
            read_scan_cache(cache_dir, scanned[0])

    def test_a_cache_predating_the_key_entirely_is_refused(self, scanned, tmp_path):
        """A manifest with no such entry is refused: absent must not read as agreement, or a stale cache
        verifies clean."""
        cache_dir, _cache = round_trip(scanned, tmp_path)
        manifest = json.loads((cache_dir / "manifest.json").read_text())
        del manifest["payload_schema_digest"]
        (cache_dir / "manifest.json").write_text(json.dumps(manifest))
        with pytest.raises(ScanCacheKeyError, match="schema"):
            read_scan_cache(cache_dir, scanned[0])

    def test_the_schema_digest_moves_when_a_payload_field_moves(self):
        """Teeth on the digest itself: it must be a function of the field list, not a constant."""

        before = payload_schema_digest()
        original = scan_payload.AccumulatorPayload.__dataclass_fields__
        trimmed = {k: v for k, v in original.items() if k != "sj_inv_length_sum"}
        try:
            scan_payload.AccumulatorPayload.__dataclass_fields__ = trimmed
            assert payload_schema_digest() != before, "dropping a field must move the digest"
        finally:
            scan_payload.AccumulatorPayload.__dataclass_fields__ = original
        assert payload_schema_digest() == before

    def test_the_deposit_digest_is_stable_across_calls_and_across_processes(self):
        """A key that wobbles refuses every cache, which is as useless as one that never moves.

        Across processes as well as calls: the digest deposits one fixed fragment set in one fixed
        order into one accumulator, so the uint32 counts are exact and every float64 sum is added in
        the same order each time — deterministic by construction rather than by luck.
        """
        import subprocess
        import sys

        first = deposit_digest()
        assert first == deposit_digest()
        other = subprocess.run(
            [
                sys.executable,
                "-c",
                f"import sys; sys.path.insert(0, {str(Path(scan_cache.__file__).parent)!r}); "
                "from _scan_cache import deposit_digest; print(deposit_digest())",
            ],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        assert other == first, f"digest differs across processes: {other} != {first}"

    def test_the_deposit_digest_enters_the_schema_digest(self):
        """The deposit digest is folded into the key.

        ``payload_schema_digest`` hashes field names and column counts, and a deposit-rule change moves
        neither, so without the deposit digest a cache written under the old rule would be accepted and
        serve old values to new code.
        """
        before = scan_cache.payload_schema_digest()
        original = scan_cache.deposit_digest
        try:
            scan_cache.deposit_digest = lambda: "not-the-real-digest"
            assert scan_cache.payload_schema_digest() != before, (
                "the deposit digest does not reach the cache key, so a deposit-rule change would "
                "leave every stale cache accepted"
            )
        finally:
            scan_cache.deposit_digest = original
        assert scan_cache.payload_schema_digest() == before

    def test_a_changed_deposit_rule_moves_the_digest(self):
        """The digest is a function of behaviour, not of names.

        Perturbation: the deposit rule in the executable specification, which the C++ is held byte-identical
        to, is perturbed, and the digest computed over it must move. No field name, dtype or shape changes,
        so only a behavioural hash can see it.
        """
        from native._accumulator_reference import Accumulator, Partition

        from native._digest_fixture import reference_deposit_digest

        before = reference_deposit_digest(Accumulator, Partition)
        original = Accumulator.deposit
        try:
            # A rule change that renames nothing: halve every conserved-mass deposit.
            def perturbed(self, *args, **kwargs):
                outcome = original(self, *args, **kwargs)
                self.tally.sj_mass //= 2
                return outcome

            Accumulator.deposit = perturbed
            assert reference_deposit_digest(Accumulator, Partition) != before, (
                "a changed deposit rule left the digest where it was — it is hashing names, not "
                "behaviour, and every stale cache would still be accepted"
            )
        finally:
            Accumulator.deposit = original
        assert reference_deposit_digest(Accumulator, Partition) == before

    def test_the_deposit_digest_agrees_between_the_native_and_the_specification(self):
        """The key certifies what the production scanner deposited, so it is computed from the C++, which
        must agree with the specification on the digest fixture."""
        from native._accumulator_reference import Accumulator, Partition

        from native._digest_fixture import reference_deposit_digest

        assert reference_deposit_digest(Accumulator, Partition) == deposit_digest(), (
            "the specification and the C++ disagree on the digest fixture, so the cache key certifies "
            "an artifact the scanner does not produce"
        )

    def test_the_schema_digest_moves_when_a_bank_changes_shape(self):
        """A bank's column count is part of the key, and a name-only digest cannot see it.

        A bank moving from two genome-strand columns to one keeps its name, dtype and axis, and
        ``_payload_from_parts`` puts the ``.npz`` arrays straight into the payload with no shape check, so a
        stale cache would be accepted and fail with a shape error far from its cause.
        """

        before = payload_schema_digest()
        original = scan_payload.SINGLE_COLUMN_AXES
        moved = tuple(row for row in original if row[0] != "sj_inv_length_sum")
        try:
            scan_payload.SINGLE_COLUMN_AXES = moved
            assert payload_schema_digest() != before, (
                "a bank changing its column count must move the digest — the field NAMES are identical, "
                "so nothing else can notice"
            )
        finally:
            scan_payload.SINGLE_COLUMN_AXES = original
        assert payload_schema_digest() == before

    def test_the_schema_digest_moves_when_a_nested_bank_field_moves(self):
        """A digest over ``AccumulatorPayload``'s top-level field names alone cannot see a change inside a
        nested bank: renaming a ``ScanQC`` field would let a stale cache be accepted and then fail deep in
        ``_payload_from_parts`` with a bare ``TypeError``.

        Tested one level down on each nested bank, because the claim is that each bank is covered, and a
        recursion that skipped one would still recurse. A bank is found as the reader finds it, through a
        union: the side buffer is arrays or the scan's native bank, and the drain's report and the shares that
        fit one place are optional.
        """

        before = payload_schema_digest()
        names = set(_schema_names())
        banks = {
            name: scan_cache._nested_dataclass(cls)
            for name, cls in _payload_field_types().items()
            if scan_cache._nested_dataclass(cls) is not None
        }
        assert set(banks) == {"qc", "deferred", "gap_resolution", "drain", "one_place"}, (
            f"the payload's nested banks are {sorted(banks)}; a new one must join this gate deliberately "
            f"rather than by a recursion that happens to reach it"
        )
        for bank, nested in banks.items():
            for sub in dataclasses.fields(nested):
                assert f"{bank}__{sub.name}" in names, (
                    f"{bank}.{sub.name} is not in the digest's name list, so a cache written before it "
                    f"existed would be accepted by the key"
                )
            original = nested.__dataclass_fields__
            dropped = next(iter(original))
            try:
                nested.__dataclass_fields__ = {k: v for k, v in original.items() if k != dropped}
                assert payload_schema_digest() != before, (
                    f"dropping {bank}.{dropped} did not move the digest — a change inside a nested bank "
                    f"is invisible to the key"
                )
            finally:
                nested.__dataclass_fields__ = original
        assert payload_schema_digest() == before

    def test_the_schema_digest_moves_when_a_strand_model_field_moves(self):
        """The strand half of the cache is keyed as the payload is. Every ``StrandModels`` and
        ``StrandModel`` field has a default, so a cache written before a field existed would load with
        that field silently defaulted; the key refuses such a cache instead.

        Each of the three dataclasses is perturbed in turn, because the claim is that each is covered. The
        counters are also reordered: they are stored as one vector and read back by position, so a
        reorder that keeps every name would swap two counts.
        """
        from rigel.strand_model import SJStrandTable, StrandModel, StrandModels

        before = payload_schema_digest()
        for owner in (StrandModels, StrandModel, SJStrandTable):
            original = owner.__dataclass_fields__
            dropped = next(iter(original))
            try:
                owner.__dataclass_fields__ = {k: v for k, v in original.items() if k != dropped}
                assert payload_schema_digest() != before, (
                    f"dropping {owner.__name__}.{dropped} did not move the digest, so a cache written "
                    f"before that field existed would load it defaulted"
                )
            finally:
                owner.__dataclass_fields__ = original
        original = StrandModel.__dataclass_fields__
        try:
            StrandModel.__dataclass_fields__ = dict(reversed(original.items()))
            assert payload_schema_digest() != before, (
                "reordering StrandModel's counters did not move the digest, so a cache written under "
                "the old order would load with its counts swapped"
            )
        finally:
            StrandModel.__dataclass_fields__ = original
        assert payload_schema_digest() == before

    def test_a_changed_tally_setting_is_refused(self, scanned, tmp_path):
        """Two scans of one BAM under different tally settings are different tallies: the key refuses one
        read against the other's settings."""
        index, _bam, scan, *_ = scanned
        cache_dir, _cache = round_trip(scanned, tmp_path)
        other = dataclasses.replace(scan, include_multimap=not scan.include_multimap)
        with pytest.raises(ScanCacheKeyError, match="scan"):
            read_scan_cache(cache_dir, index, other)

    def test_the_manifest_check_refuses_a_changed_tally_setting_too(self, scanned, tmp_path):
        """`build_scan_cache.py` decides a skip and `preflight.py` calls a cache valid from the manifest alone
        (`check_scan_cache`), so the manifest check compares the recorded settings too; otherwise both would
        accept a cache that every reader holding settings refuses."""
        index, _bam, scan, *_ = scanned
        cache_dir, _cache = round_trip(scanned, tmp_path)
        check_scan_cache(cache_dir, index, scan_config=scan)
        check_scan_cache(cache_dir, index, scan_config=dataclasses.replace(scan, total_threads=7))
        with pytest.raises(ScanCacheKeyError, match="scan settings"):
            check_scan_cache(
                cache_dir, index, scan_config=dataclasses.replace(scan, sj_strand_tag="XS")
            )

    def test_a_thread_count_is_not_part_of_the_key(self, scanned, tmp_path):
        """A thread count divides the work and not the tally, so a cache scanned under one budget reads under
        any other; a key that hashed it would refuse every cache whenever the default changed."""
        index, _bam, scan, payload, _strand = scanned
        cache_dir, _cache = round_trip(scanned, tmp_path)
        other = dataclasses.replace(scan, total_threads=7, bgzf_threads=3)
        _assert_round_trip(payload, read_scan_cache(cache_dir, index, other).payload, "payload")

    def test_the_key_is_derived_from_the_recorded_settings_and_no_stored_string_decides(
        self, scanned, tmp_path
    ):
        """The manifest records the settings the scan ran under, and the key is computed from them at
        read time. So a stored digest string decides nothing, while an edit to a recorded tally setting is
        refused against the settings the reader holds."""
        index, _bam, scan, *_ = scanned
        cache_dir, _cache = round_trip(scanned, tmp_path)
        manifest = json.loads((cache_dir / "manifest.json").read_text())
        manifest["scan_config_digest"] = "0" * 16
        (cache_dir / "manifest.json").write_text(json.dumps(manifest))
        read_scan_cache(cache_dir, index, scan)
        manifest["scan_config"]["max_frag_length"] = scan.max_frag_length + 1
        (cache_dir / "manifest.json").write_text(json.dumps(manifest))
        with pytest.raises(ScanCacheKeyError, match="scan"):
            read_scan_cache(cache_dir, index, scan)

    @pytest.mark.parametrize("column", REACH_COLUMNS)
    def test_the_reach_digest_depends_on_every_reach_column_of_a_junction(self, scanned, column):
        """Perturbation: teeth on the digest itself, one column at a time, on a splice-junction row, the
        rows `build_sj_geometry_arrays` reads.

        Perturbing a single column lets a digest that covers only that strand's pair pass, leaving half
        the reach unguarded. Per strand and per side, each column must move the digest.
        """
        index = scanned[0]
        before = reach_digest(index)
        row = index.edges_df.index[index.edges_df["kind"] == EDGE_KIND_SJ][0]
        original = index.edges_df[column].copy()
        try:
            index.edges_df.loc[row, column] = int(original.loc[row]) + 1
            assert reach_digest(index) != before, f"{column} does not reach the digest"
        finally:
            index.edges_df[column] = original
        assert reach_digest(index) == before

    @pytest.mark.parametrize("column", REACH_COLUMNS)
    def test_a_contiguous_boundary_reach_is_not_part_of_the_key(self, scanned, column):
        """Nothing reads a contiguous boundary's reach: the one reader of a reach,
        `build_sj_geometry_arrays`, takes the splice-junction rows. Moving every contiguous row's value
        must leave the digest where it was, because a key over values no consumer sees refuses a good
        cache."""
        index = scanned[0]
        before = reach_digest(index)
        contiguous = index.edges_df["kind"] == EDGE_KIND_CONTIGUOUS
        assert contiguous.any(), "the fixture must have contiguous rows, or this asserts nothing"
        original = index.edges_df[column].copy()
        moved = (original[contiguous] + 1).astype(original.dtype)
        try:
            index.edges_df.loc[contiguous, column] = moved
            assert index.edges_df[column].dtype == original.dtype
            assert reach_digest(index) == before, f"{column} on a contiguous row reaches the digest"
        finally:
            index.edges_df[column] = original

    def test_a_cache_whose_graph_hash_disagrees_with_the_index_is_refused(self, scanned, tmp_path):
        """Distinct from the manifest-tampering test above, which trips the self-consistency check
        first and so never reaches the index comparison. Move the manifest and the payload together: a
        cache that is internally consistent but describes a different index."""
        cache_dir, _cache = round_trip(scanned, tmp_path)
        manifest = json.loads((cache_dir / "manifest.json").read_text())
        manifest["graph_hash"] = "0" * 16
        manifest["payload_scalars"]["graph_hash"] = "0" * 16
        (cache_dir / "manifest.json").write_text(json.dumps(manifest))
        with pytest.raises(ScanCacheKeyError, match="index graph_hash"):
            read_scan_cache(cache_dir, scanned[0])


class TestTheCacheDescribesItsBAM:
    """A cache is OF one BAM, and a BAM re-simulated in place keeps its path, so the recorded path proves nothing.
    The cache records the file's size, its modification time and a digest of its bytes, and refuses a BAM whose
    bytes differ. A copy (the same bytes under a new time) still matches, and a BAM no longer at its path cannot
    be compared, so it is not."""

    @staticmethod
    def _cache_of(scanned, tmp_path):
        index, bam, scan, payload, strand_model = scanned
        local = tmp_path / "scanned.bam"
        shutil.copyfile(bam, local)
        cache_dir = tmp_path / "cache"
        write_scan_cache(
            cache_dir,
            payload=payload,
            strand_model=strand_model,
            index=index,
            bam=str(local),
            scan_config=scan,
        )
        return index, local, cache_dir

    @staticmethod
    def _touch_later(path: Path) -> None:
        stat = path.stat()
        os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1_000_000_000))

    def test_a_bam_rewritten_in_place_is_refused(self, scanned, tmp_path):
        index, local, cache_dir = self._cache_of(scanned, tmp_path)
        local.write_bytes(local.read_bytes() + b"\0")
        with pytest.raises(ScanCacheKeyError, match="BAM"):
            read_scan_cache(cache_dir, index)

    def test_a_bam_rewritten_to_the_same_size_is_refused(self, scanned, tmp_path):
        """Size alone cannot decide: one changed byte under a new modification time must fail the content
        check."""
        index, local, cache_dir = self._cache_of(scanned, tmp_path)
        data = bytearray(local.read_bytes())
        data[len(data) // 2] ^= 0xFF
        local.write_bytes(bytes(data))
        self._touch_later(local)
        with pytest.raises(ScanCacheKeyError, match="BAM"):
            read_scan_cache(cache_dir, index)

    def test_other_bytes_under_the_recorded_size_and_time_are_refused(self, scanned, tmp_path):
        """A replacement with its time set back to the recorded one: the digest still decides, so the cache of
        another BAM is never reused under a matched time."""
        index, local, cache_dir = self._cache_of(scanned, tmp_path)
        stat = local.stat()
        data = bytearray(local.read_bytes())
        data[len(data) // 2] ^= 0xFF
        local.write_bytes(bytes(data))
        os.utime(local, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        with pytest.raises(ScanCacheKeyError, match="BAM"):
            read_scan_cache(cache_dir, index)

    def test_a_copy_of_the_bam_matches(self, scanned, tmp_path):
        """The same bytes under a new modification time are the same BAM: the content digest decides."""
        index, local, cache_dir = self._cache_of(scanned, tmp_path)
        self._touch_later(local)
        _assert_round_trip(scanned[3], read_scan_cache(cache_dir, index).payload, "payload")

    def test_a_bam_missing_from_its_path_is_not_checked(self, scanned, tmp_path):
        """A cache carried to another machine without its BAM still loads: there is nothing to compare."""
        index, local, cache_dir = self._cache_of(scanned, tmp_path)
        local.unlink()
        _assert_round_trip(scanned[3], read_scan_cache(cache_dir, index).payload, "payload")

    @pytest.mark.parametrize("digest", [None, "", "Z" * 16])
    def test_archived_scan_still_needs_a_valid_identity(self, scanned, tmp_path, digest):
        index, local, cache_dir = self._cache_of(scanned, tmp_path)
        local.unlink()
        path = cache_dir / "manifest.json"
        record = json.loads(path.read_text())
        if digest is None:
            del record["bam"]["blake2b"]
        else:
            record["bam"]["blake2b"] = digest
        path.write_text(json.dumps(record))
        with pytest.raises(ScanCacheKeyError, match="BAM"):
            read_scan_cache(cache_dir, index)

    def test_a_cache_recording_only_the_bam_path_is_refused(self, scanned, tmp_path):
        """A manifest that records only a path is refused: a path carries no information on the bytes."""
        index, local, cache_dir = self._cache_of(scanned, tmp_path)
        manifest = json.loads((cache_dir / "manifest.json").read_text())
        manifest["bam"] = str(local)
        (cache_dir / "manifest.json").write_text(json.dumps(manifest))
        with pytest.raises(ScanCacheKeyError, match="BAM"):
            read_scan_cache(cache_dir, index)

    def test_the_build_script_finds_a_stale_cache_from_the_manifest_alone(self, scanned, tmp_path):
        """`build_scan_cache.py` calls `check_scan_cache` before it skips an existing cache, so a BAM re-simulated
        in place is re-scanned; the check reads the manifest and never the arrays."""
        index, local, cache_dir = self._cache_of(scanned, tmp_path)
        check_scan_cache(cache_dir, index, local)
        # The BAM the caller names is the one compared, not the recorded path: a suite copied elsewhere and
        # re-simulated there is refused even while the file the cache recorded is untouched.
        elsewhere = tmp_path / "elsewhere.bam"
        shutil.copyfile(local, elsewhere)
        check_scan_cache(cache_dir, index, elsewhere)
        elsewhere.write_bytes(elsewhere.read_bytes() + b"\0")
        with pytest.raises(ScanCacheKeyError, match="BAM"):
            check_scan_cache(cache_dir, index, elsewhere)


class TestNothingDerivableFromTheIndexIsStored:
    def test_the_cache_holds_no_region_arrays_or_boundary_flags(self, scanned, tmp_path):
        """They are cheap to rebuild, and a stale copy of them is a silent wrong result."""
        cache_dir, _cache = round_trip(scanned, tmp_path)
        stored = {p.name for p in cache_dir.iterdir()}
        assert not any("region" in name or "boundary" in name for name in stored), stored

    def test_the_index_derived_inputs_are_rebuilt_not_loaded(self, scanned, tmp_path):
        index = scanned[0]
        from rigel.calibration.region_arrays import RegionArrays
        from rigel.calibration.splice_graph import build_boundary_flags_array

        inputs = index_derived_inputs(index)
        assert inputs["region_arrays"].n_regions == RegionArrays.from_index(index).n_regions
        assert np.array_equal(inputs["boundary_flags"], build_boundary_flags_array(index))

    def test_the_index_derived_names_are_ones_calibrate_accepts(self, scanned):
        """Read off `calibrate`'s signature, never written out here — a renamed parameter fails this
        test rather than silently escaping the cache."""
        import inspect

        from rigel.calibration.calibrate import calibrate

        accepted = set(inspect.signature(calibrate).parameters)
        offered = set(index_derived_inputs(scanned[0]))
        assert offered <= accepted, f"not accepted by calibrate(): {offered - accepted}"

    def test_calibration_inputs_offers_every_argument_calibrate_needs(self, scanned, tmp_path):
        """The builder must offer every argument `calibrate` has no usable default for, or a cached
        scan cannot drive calibration at all — which is the one thing the cache exists for."""
        import inspect

        from rigel.calibration.calibrate import calibrate

        _cache_dir, cache = round_trip(scanned, tmp_path)
        inputs = calibration_inputs(cache, scanned[0])
        accepted = set(inspect.signature(calibrate).parameters)
        assert set(inputs) <= accepted, f"not accepted by calibrate(): {set(inputs) - accepted}"
        # Every argument without a usable default, not a hand-kept list: an argument added to
        # `calibrate` while this helper is not updated is invisible to a hand-kept `required` set,
        # because the omission only shows up when something calls it.
        required = {
            name
            for name, param in inspect.signature(calibrate).parameters.items()
            if param.default is inspect.Parameter.empty and name != "config"
        } | {"sj"}
        assert required <= set(inputs), f"missing: {required - set(inputs)}"
        assert inputs["gdna_fl_pmf"].sum() == pytest.approx(1.0, abs=1e-9)

    def test_calibration_inputs_actually_drive_calibrate(self, scanned, tmp_path):
        """The signature check above cannot see a mis-sized argument, only a missing name.

        `sj` must address the same graph the payload was scanned on; an axis of the wrong length
        places every splice on the wrong boundary. Calling `calibrate` for real is the only check that
        covers it, and it is cheap on this fixture.
        """
        from rigel.calibration.calibrate import calibrate
        from rigel.config import CalibrationConfig

        _cache_dir, cache = round_trip(scanned, tmp_path)
        result = calibrate(**calibration_inputs(cache, scanned[0]), config=CalibrationConfig())
        assert result.n_regions > 0
        assert result.n_sj == cache.payload.n_sj

    def test_calibration_inputs_hand_calibrate_the_drained_frame(self, scanned, tmp_path):
        """Production drains the side buffer before calibrating, so the instrument-facing input builder
        hands out the drained payload, and publishes the lift box that puts cached oracle partitions
        into the same frame (`_oracle.lift_drain_parts`). An instrument reading the
        undrained frame would score a different library from the one production calibrates."""
        _cache_dir, cache = round_trip(scanned, tmp_path)
        # the cache stores pass one, by design (write_scan_cache refuses a drained payload)
        assert cache.payload.drain is None
        held = int(cache.payload.deferred.n_fragments)
        assert held > 0, "vacuous fixture: nothing held, so this test would prove nothing"

        lift: dict = {}
        inputs = calibration_inputs(cache, scanned[0], lift_out=lift)
        drained = inputs["payload"]
        assert drained.drain is not None, "calibration_inputs returned the pass-one frame"
        assert int(drained.drain.offered) == held
        # after the drain nothing is held — the counter and the fragments it counts stay one population
        assert int(drained.deferred.n_fragments) == 0
        assert {"undrained", "choices", "region_types", "sj"} <= set(lift)
        assert lift["undrained"].drain is None

        # determinism at the production seed: the same cache must reproduce the same frame
        # byte-identically, or two instruments would score two different libraries.
        again = calibration_inputs(cache, scanned[0])["payload"]
        np.testing.assert_array_equal(
            np.asarray(drained.region_contained_count),
            np.asarray(again.region_contained_count),
        )
        np.testing.assert_array_equal(
            np.asarray(drained.boundary_spliced_count),
            np.asarray(again.boundary_spliced_count),
        )


# ══ the drain and the cache ═════════════════════════════════════════════════════════════════════════


def test_the_schema_digest_sees_fields_nested_two_levels_deep():
    """`DrainQC` nests a `GapCensus` inside itself, so a digest that recurses exactly one level cannot
    see `drain__census_before__*` at all.

    And `drain` is `DrainQC | None`, for which `dataclasses.is_dataclass` is False, so a plain check
    drops the whole bank rather than just its nesting. Both halves are gated here.
    """

    names = set(_schema_names())
    assert "drain" in names
    assert "drain__offered" in names, (
        "the drain bank's own fields are missing from the schema key — `DrainQC | None` is a union, and "
        "`is_dataclass` is False for it."
    )
    assert "drain__census_before__gap_resolved_spliced" in names, (
        "a field nested TWO levels deep is invisible to the schema key; the digest is what refuses a "
        "stale cache instead of failing deep in the loader."
    )


def test_the_cache_refuses_a_drained_payload(scanned, tmp_path):
    """The cache holds a scan. Caching a drained payload would bake one draw into it, and the second pass
    relies on one scan being drained repeatedly at different seeds without re-reading the BAM. It would also
    silently serialise `DrainQC.census_before` through `json.dumps(default=str)` as a stringified repr.
    """
    import dataclasses

    from rigel.scan_payload import DrainQC, GapCensus

    index, bam, scan_config, payload, strand_model = scanned
    drained = dataclasses.replace(
        payload,
        drain=DrainQC(
            offered=0,
            offered_multimapper=0,
            deposited=0,
            dropped_too_long=0,
            dropped_empty=0,
            dropped_strand_undefined=0,
            chose_no_implied_intron=0,
            chose_implied_intron=0,
            census_before=GapCensus.zeros(),
        ),
    )
    with pytest.raises(ValueError, match="DRAINED"):
        write_scan_cache(
            tmp_path / "refused",
            payload=drained,
            strand_model=strand_model,
            index=index,
            bam=bam,
            scan_config=scan_config,
        )


def test_an_undrained_payload_round_trips_with_drain_none(scanned, tmp_path):
    """The other side of the refusal: the field must not break the ordinary path, and `drain` must
    come back as `None` rather than as the string ``"None"``."""

    index, bam, scan_config, payload, strand_model = scanned
    assert payload.drain is None
    write_scan_cache(
        tmp_path / "ok",
        payload=payload,
        strand_model=strand_model,
        index=index,
        bam=bam,
        scan_config=scan_config,
    )
    loaded = read_scan_cache(tmp_path / "ok", index)
    assert loaded.payload.drain is None, (
        f"drain came back as {loaded.payload.drain!r}; a JSON round trip must not turn None into a string"
    )
    assert loaded.payload.deferred.n_fragments == payload.deferred.n_fragments


# ── the transcript models: what resolution reads beyond the graph ──────────────────────────────────


def _models_gtf(models) -> str:
    return "".join(
        f'chr1\ttest\texon\t{s}\t{e}\t.\t+\t.\tgene_id "g1"; transcript_id "{tid}";\n'
        for tid, exons in models
        for s, e in exons
    )


#: Three exons. Both annotations have one exon union, one junction set, one set of termini and the same reach per
#: junction, so `graph_hash` and the reach digest are byte-identical; the transcripts that hold each junction differ,
#: and resolution reads exactly that.
_E1, _E2, _E3 = (100, 200), (300, 400), (500, 600)
_MODELS_A = [("t1", [_E1, _E2, _E3]), ("t2", [_E1, _E2]), ("t3", [_E2, _E3])]
_MODELS_B = [("t1", [_E1, _E2, _E3]), ("t2", [_E2])]


@pytest.fixture(scope="module")
def two_model_sets(tmp_path_factory):
    """``(index A, index B, a cache of one read pair scanned against A)``."""
    from _bam_builder import R1_FWD, R2_REV, record, write_bam
    from _index_builder import build_index
    from rigel.config import BamScanConfig
    from rigel.pipeline import scan_and_buffer

    base = tmp_path_factory.mktemp("two_model_sets")
    (base / "a").mkdir()
    (base / "b").mkdir()
    index_a = build_index(base / "a", _models_gtf(_MODELS_A), {"chr1": 2000})
    index_b = build_index(base / "b", _models_gtf(_MODELS_B), {"chr1": 2000})
    pair = [record("r1", R1_FWD, 120, "50M", 150), record("r1", R2_REV, 150, "50M", 120)]
    bam = write_bam(base / "pair.bam", pair, {"chr1": 2000})
    scan = BamScanConfig()
    _stats, strand_model, _buffer, payload = scan_and_buffer(bam, index_a, scan)
    cache_dir = write_scan_cache(
        base / "cache",
        payload=payload,
        strand_model=strand_model,
        index=index_a,
        bam=bam,
        scan_config=scan,
    )
    return index_a, index_b, cache_dir


class TestTheKeyRefusesMovedTranscriptModels:
    def test_the_two_annotations_share_every_other_part_of_the_key(self, two_model_sets):
        index_a, index_b, _cache_dir = two_model_sets
        assert index_a.graph_hash == index_b.graph_hash
        assert reach_digest(index_a) == reach_digest(index_b)
        assert index_a.num_transcripts != index_b.num_transcripts

    def test_a_cache_reads_against_the_models_it_was_scanned_under(self, two_model_sets):
        index_a, _index_b, cache_dir = two_model_sets
        read_scan_cache(cache_dir, index_a)

    def test_a_cache_scanned_under_other_transcript_models_is_refused(self, two_model_sets):
        _index_a, index_b, cache_dir = two_model_sets
        with pytest.raises(ScanCacheKeyError, match="transcript model"):
            read_scan_cache(cache_dir, index_b)

    def test_a_cache_with_no_transcript_model_record_is_refused(self, two_model_sets, tmp_path):
        index_a, _index_b, cache_dir = two_model_sets
        copy = tmp_path / "cache"
        shutil.copytree(cache_dir, copy)
        manifest = json.loads((copy / "manifest.json").read_text())
        del manifest["transcript_model_digest"]
        (copy / "manifest.json").write_text(json.dumps(manifest))
        with pytest.raises(ScanCacheKeyError, match="transcript model"):
            read_scan_cache(copy, index_a)

    def test_the_scan_key_moves_with_the_transcript_models(self, two_model_sets):
        """The key a derived table records (`slot_truth.npz`) is the cache's whole key, so it moves with it."""
        index_a, _index_b, cache_dir = two_model_sets
        manifest = json.loads((cache_dir / "manifest.json").read_text())
        moved = dict(manifest, transcript_model_digest="0" * 16)
        assert scan_cache.scan_cache_key(manifest) != scan_cache.scan_cache_key(moved)
        assert scan_cache.scan_cache_key(manifest) == scan_cache.scan_cache_key(
            read_scan_cache(cache_dir, index_a).provenance
        )


@pytest.mark.parametrize("native", ["_bam_impl", "_resolve_impl"])
def test_native_build_is_part_of_the_scan_key(scanned, tmp_path, monkeypatch, native):
    """The binary can change template judgment without changing the deposit rule or version."""
    import importlib

    index = scanned[0]
    cache, _ = round_trip(scanned, tmp_path)
    module = importlib.import_module(f"rigel.{native}")
    copy = tmp_path / Path(module.__file__).name
    shutil.copyfile(module.__file__, copy)
    monkeypatch.setattr(module, "__file__", str(copy))
    read_scan_cache(cache, index)
    with copy.open("ab") as f:
        f.write(b"other build")
    with pytest.raises(ScanCacheKeyError, match="resolver"):
        check_scan_cache(cache, index)


def test_changed_reference_bases_invalidate_the_scan(scanned, tmp_path, monkeypatch):
    """Junction agreement and microhomology depend on bases even at a fixed graph and GTF."""
    index = scanned[0]
    cache, _ = round_trip(scanned, tmp_path)
    src = index.manifest["sources"]["fasta"]
    monkeypatch.setitem(src, "path", "other-location.fa")
    read_scan_cache(cache, index)
    monkeypatch.setitem(src, "sha256", "a" * 64)
    with pytest.raises(ScanCacheKeyError, match="resolver"):
        read_scan_cache(cache, index)


def test_older_scans_and_derived_tables_need_the_resolver_record(scanned, tmp_path):
    cache, new = round_trip(scanned, tmp_path)
    old = dict(new.provenance)
    old.pop("resolver_digest", None)
    (cache / "manifest.json").write_text(json.dumps(old))
    with pytest.raises(ScanCacheKeyError, match="resolver"):
        read_scan_cache(cache, scanned[0])
    assert scan_cache.scan_cache_key(old) != scan_cache.scan_cache_key(new.provenance)


def test_a_panels_default_settings_are_checked(scanned, tmp_path):
    """The calibration-only instruments assume build_scan_cache.py's defaults."""
    index = scanned[0]
    cache, _ = round_trip(scanned, tmp_path)
    dest = tmp_path / "scan_cache" / "condition"
    dest.parent.mkdir()
    cache.rename(dest)
    scan_cache.read_panel_cache(tmp_path, "condition", index)
    path = dest / "manifest.json"
    record = json.loads(path.read_text())
    record["scan_config"]["sj_strand_tag"] = "XS"
    path.write_text(json.dumps(record))
    with pytest.raises(ScanCacheKeyError, match="scan settings"):
        scan_cache.read_panel_cache(tmp_path, "condition", index)


def test_changed_gene_assignment_invalidates_a_scan(scanned, tmp_path, monkeypatch):
    index = scanned[0]
    cache, _ = round_trip(scanned, tmp_path)
    assignment = index.t_to_g_arr.copy()
    assignment[0] += 1
    monkeypatch.setattr(index, "t_to_g_arr", assignment)
    with pytest.raises(ScanCacheKeyError, match="resolver"):
        read_scan_cache(cache, index)


class TestConcurrentScanCacheAccess:
    def test_reader_keeps_one_generation_after_manifest_check(self, scanned, tmp_path, monkeypatch):
        """Pause at the last check before array loads and try replacing the strand archive."""
        from rigel._locking import LockError

        index, bam, scan, payload, model = scanned
        cache, _ = round_trip(scanned, tmp_path)
        other = dataclasses.replace(model, exonic=dataclasses.replace(model.exonic, pos_pos=9999))
        check = scan_cache._check_manifest
        attempted = []

        def overwrite():
            write_scan_cache(
                cache, payload=payload, strand_model=other, index=index, bam=bam, scan_config=scan
            )

        def after_check(*args):
            check(*args)
            try:
                overwrite()
            except LockError:
                attempted.append("busy")
            else:
                attempted.append("replaced")

        with monkeypatch.context() as patch:
            patch.setattr(scan_cache, "_check_manifest", after_check)
            read = read_scan_cache(cache, index, scan)
        assert read.strand_model.exonic == model.exonic
        assert attempted == ["busy"]
        overwrite()
        assert read_scan_cache(cache, index, scan).strand_model.exonic == other.exonic

    def test_partial_publication_excludes_readers_and_writers(self, scanned, tmp_path, monkeypatch):
        """While one archive is new and the other is old, all competing operations must fail fast."""
        from rigel._locking import LockError

        index, bam, scan, payload, model = scanned
        cache, _ = round_trip(scanned, tmp_path)
        save = scan_cache.publish_npz
        checks = []

        def rewrite():
            write_scan_cache(
                cache, payload=payload, strand_model=model, index=index, bam=bam, scan_config=scan
            )

        def after_archive(path, arrays):
            save(path, arrays)
            if path.name == scan_cache.PAYLOAD_NPZ:
                monkeypatch.setattr(scan_cache, "publish_npz", save)
                with pytest.raises(LockError, match="already locked"):
                    rewrite()
                with pytest.raises(LockError, match="already locked"):
                    read_scan_cache(cache, index)
                with pytest.raises(LockError, match="already locked"):
                    check_scan_cache(cache, index)
                checks.append(path.name)

        monkeypatch.setattr(scan_cache, "publish_npz", after_archive)
        rewrite()
        assert checks == [scan_cache.PAYLOAD_NPZ]
        read_scan_cache(cache, index, scan)

    def test_nested_readers_and_a_missing_cache(self, scanned, tmp_path):
        from rigel._locking import directory_lock

        index = scanned[0]
        missing = tmp_path / "absent"
        for read in (check_scan_cache, read_scan_cache):
            with pytest.raises(FileNotFoundError):
                read(missing, index)
            assert not missing.exists()
        cache, _ = round_trip(scanned, tmp_path)
        with directory_lock(cache, exclusive=False, kind="scan cache"):
            check_scan_cache(cache, index)
            read_scan_cache(cache, index)


def test_build_refuses_same_size_replacement_during_scan(scanned, tmp_path, monkeypatch):
    import build_scan_cache as builder

    index, original, *_ = scanned
    bam, cache = tmp_path / "current.bam", tmp_path / "scan"
    shutil.copyfile(original, bam)
    builder.cache_one(index, bam, cache)
    before = {p.name: p.read_bytes() for p in cache.iterdir()}
    scan = builder.scan_and_buffer

    def replace_after_scan(*args):
        result = scan(*args)
        metadata = bam.stat()
        replacement = bam.with_suffix(".new")
        content = bytearray(bam.read_bytes())
        content[0] ^= 1
        replacement.write_bytes(content)
        os.utime(replacement, ns=(metadata.st_atime_ns, metadata.st_mtime_ns))
        replacement.replace(bam)
        return result

    monkeypatch.setattr(builder, "scan_and_buffer", replace_after_scan)
    with pytest.raises(ScanCacheKeyError, match="bytes differ"):
        builder.cache_one(index, bam, cache)
    assert {p.name: p.read_bytes() for p in cache.iterdir()} == before
    read_scan_cache(cache, index, builder.SCAN, bam=original)
