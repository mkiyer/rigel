"""Scan once, calibrate many times: the scan cache every calibration instrument reads. A helper module, so it has
no row on the shelf; `build_scan_cache.py` writes the caches.

    Gate: `tests/test_scan_cache.py`

Scanning is the expensive step, so a calibration sweep reads a cached scan instead of re-scanning. The cache stores the
scan's two outputs, the accumulator payload and the strand model. What the index can derive (``RegionArrays``, the
boundary flags, the sj geometry) and the fragment-length pmfs are rebuilt on load, so no stored copy can go stale; the
length histograms are payload fields and are cached with it.

The key has six parts:

* ``graph_hash``: the region partition plus the sj CSR, carried by the payload;
* the payload-schema digest (:func:`payload_schema_digest`): the accumulator's and the strand model's fields, and what
  the deposit rule does;
* the reach digest: the splice-junction reaches calibration reads, which no other hash covers;
* the transcript-model digest (:func:`transcript_model_digest`): every transcript's reference, strand and exons, which
  resolution reads to decide which transcripts hold a fragment, and which two annotations can differ in with the
  graph and the reaches byte-identical; and the index's format version, which names what else the index holds for
  resolution (each junction's microhomology and agreement, and which gaps between exons are introns);
* the two native binaries that judge fragments, the indexed FASTA digest and the transcript-to-gene
  assignments used to find nascent parents;
* the scan settings that can change a tally.

A table derived from a cache (`calibration_oracle.py`'s ``slot_truth.npz``) records :func:`scan_cache_key`, the whole
key with the BAM's digest, and is refused against any other scan.

The BAM is not part of the key, since the caller names it, but the cache records its path, size, modification time and
a digest of its bytes, and refuses a BAM at the recorded path whose bytes differ. Arrays go to ``.npz`` and scalars and
provenance to JSON; a pickle would be fragile across the schema changes the cache must survive.

The bank axes and the strand-model classes are imported where they are read, not at module load, so the layout the key
hashes is always the one the classes have when it is computed.
"""

from __future__ import annotations

import dataclasses
import functools
import hashlib
import json
import logging
import os
import re
import typing
import zipfile
from contextlib import contextmanager
from pathlib import Path

import numpy as np

from rigel.calibration.region_arrays import RegionArrays
from rigel.calibration.signature import RegionType
from rigel.calibration.splice_graph import (
    EDGE_KIND_SJ,
    build_boundary_flags_array,
    build_sj_geometry_arrays,
)
from rigel.config import BamScanConfig, PipelineConfig
from rigel.index import INDEX_FORMAT_VERSION, TranscriptIndex
from rigel.native import Accumulator
from rigel.outputs import publish
from rigel.pipeline import drain_side_buffer, library_fl_models
from rigel.scan_payload import AccumulatorPayload, NativeDeferred

logger = logging.getLogger(__name__)

MANIFEST_JSON = "manifest.json"
PAYLOAD_NPZ = "payload.npz"
STRAND_NPZ = "strand.npz"

#: The four reach columns the key covers; an index missing one is refused.
REACH_COLUMNS = ("reach_lo_pos", "reach_hi_pos", "reach_lo_neg", "reach_hi_neg")


class ScanCacheKeyError(RuntimeError):
    """The cache does not describe this index or this scan configuration."""


def _digest(*parts: bytes) -> str:
    h = hashlib.blake2b(digest_size=8)
    for part in parts:
        h.update(part)
    return h.hexdigest()


def reach_digest(index: TranscriptIndex) -> str:
    """Hash the splice-junction rows' reach columns, the part of the index calibration reads that no other key covers.

    Only the sj rows: `build_sj_geometry_arrays`, the one reader of a reach, reads only those, and the contiguous rows
    hold 0. Computed on demand and stored only in the cache's manifest.
    """
    boundaries = index.edges_df
    if boundaries is None:
        raise ScanCacheKeyError("index has no edges_df loaded; cannot compute the reach digest")
    missing = [column for column in REACH_COLUMNS if column not in boundaries.columns]
    if missing:
        raise ScanCacheKeyError(f"edges.feather is missing reach columns {missing}")
    sj_rows = boundaries["kind"].to_numpy() == EDGE_KIND_SJ
    parts: list[bytes] = []
    for column in REACH_COLUMNS:
        values = np.ascontiguousarray(boundaries[column].to_numpy()[sj_rows])
        parts.append(column.encode())
        parts.append(str(values.dtype).encode())
        parts.append(values.tobytes())
    return _digest(*parts)


def transcript_model_digest(index: TranscriptIndex) -> str:
    """Hash every transcript's model, in ``t_index`` order: its reference, strand and synthetic flag, and its exons
    as the resolver holds them (the exon CSR the index built at load); and the index's format version. Resolution
    reads which transcripts hold a fragment's blocks and junctions, and two annotations can share every region,
    boundary, junction and reach while differing in that; a scan under another format read other junction facts."""
    t_df = index.t_df
    offsets, starts, ends, _cumsum = index.build_exon_csr()
    parts: list[bytes] = [b"format_version", str(INDEX_FORMAT_VERSION).encode()]
    for name, values in (
        ("ref", np.asarray(t_df["ref"].astype(str).to_numpy(), dtype=str)),
        ("strand", np.asarray(t_df["strand"].to_numpy(), dtype=np.int64)),
        ("is_synthetic", np.asarray(t_df["is_synthetic"].to_numpy(), dtype=bool)),
        ("exon_offsets", np.asarray(offsets, dtype=np.int64)),
        ("exon_starts", np.asarray(starts, dtype=np.int64)),
        ("exon_ends", np.asarray(ends, dtype=np.int64)),
    ):
        parts.append(name.encode())
        parts.append(np.ascontiguousarray(values).tobytes())
    return _digest(*parts)


def _bam_digest(recorded) -> str:
    """Require a content identity even on a machine where the BAM itself is unavailable."""
    digest = recorded.get("blake2b") if isinstance(recorded, dict) else None
    if not isinstance(digest, str) or not re.fullmatch("[0-9a-f]{16}", digest):
        raise ScanCacheKeyError("cache records no valid digest for its BAM. Re-scan.")
    return digest


def scan_cache_key(manifest: dict) -> str:
    """One digest of a cache's whole key and the BAM it was scanned from, from its manifest: what a table derived
    from the cache records, so the table is refused against any other scan."""
    key = {
        name: manifest.get(name)
        for name in (
            "graph_hash",
            "reach_digest",
            "payload_schema_digest",
            "transcript_model_digest",
            "resolver_digest",
        )
    }
    if not isinstance(manifest.get("scan_config"), dict):
        raise ScanCacheKeyError("cache manifest is missing scan_config")
    key["scan_settings"] = _scan_config_digest(manifest["scan_config"])
    key["bam"] = _bam_digest(manifest.get("bam"))
    return _digest(json.dumps(key, sort_keys=True).encode())


@functools.lru_cache(maxsize=None)
def _bytes_digest(path: str, size: int, inode: int, ctime_ns: int) -> str:
    """The digest of one file's bytes, read once per process for one (path, size, inode, change time): an instrument
    checks many caches of one BAM, and any write to the file, in place or by replacement, moves its change time, which
    unlike the modification time cannot be set back."""
    with open(path, "rb") as handle:
        return hashlib.file_digest(handle, lambda: hashlib.blake2b(digest_size=8)).hexdigest()


def file_digest(source: str | Path) -> str:
    """Hash bytes once per file revision, including a large genome shared across a panel."""
    path = Path(source).resolve()
    stat = path.stat()
    return _bytes_digest(str(path), stat.st_size, stat.st_ino, stat.st_ctime_ns)


def resolver_digest(index: TranscriptIndex) -> str:
    """Identify the deployed scan and resolution code and the index inputs absent from the graph.

    The same splice sites and exons can have different junction microhomology and agreement.
    The index records the FASTA digest at build time, so the source can move or be archived.
    A changed native binary conservatively invalidates the scan, even at the same release version.
    """
    from rigel import _bam_impl, _resolve_impl

    try:
        fasta = index.manifest["sources"]["fasta"]["sha256"]
    except (KeyError, TypeError, AttributeError) as exc:
        raise ScanCacheKeyError("index has no FASTA digest for the resolver") from exc
    if not isinstance(fasta, str) or not re.fullmatch("[0-9a-f]{64}", fasta):
        raise ScanCacheKeyError("invalid FASTA digest for the resolver")
    return _digest(
        file_digest(_bam_impl.__file__).encode(),
        file_digest(_resolve_impl.__file__).encode(),
        fasta.encode(),
        np.ascontiguousarray(index.t_to_g_arr, dtype=np.int64).tobytes(),
    )


def bam_identity(bam: str | Path) -> dict:
    """What the cache records about the BAM it scanned: the resolved path, the size, the modification time and a
    digest of the bytes. The digest decides; the time is a record, never a substitute for it."""
    path = Path(bam).resolve()
    stat = path.stat()
    return {
        "path": str(path),
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "blake2b": _bytes_digest(str(path), stat.st_size, stat.st_ino, stat.st_ctime_ns),
    }


def check_bam_identity(recorded, bam: str | Path | None) -> dict:
    """Return the current identity only if *bam* still holds the bytes scanned.

    A manifest without an identity is refused before *bam* is looked at, so *bam* may be None then. A different
    size refuses at once; otherwise the digest decides, so a copy under a new time still matches and different bytes
    under the recorded size and time do not.
    """
    if not isinstance(recorded, dict) or not {"size", "mtime_ns", "blake2b"} <= recorded.keys():
        raise ScanCacheKeyError(
            "the cache records no identity for its BAM, only a path, and a path does not identify the bytes. "
            "Re-scan."
        )
    path = Path(bam)
    stat = path.stat()
    if stat.st_size != recorded["size"]:
        raise ScanCacheKeyError(
            f"the BAM at {path} has {stat.st_size:,} bytes; the cache was scanned from {recorded['size']:,}. "
            f"Re-scan."
        )
    current = bam_identity(path)
    if current["blake2b"] != recorded["blake2b"]:
        raise ScanCacheKeyError(
            f"the BAM at {path} is not the one this cache was scanned from: its bytes differ. Re-scan."
        )
    return current


def _payload_field_types() -> dict[str, type]:
    """``AccumulatorPayload``'s annotations resolved to classes. ``dataclasses.fields()`` gives strings under
    ``from __future__ import annotations``, from which the nested banks cannot be rebuilt."""
    return typing.get_type_hints(AccumulatorPayload)


def _nested_dataclass(annotation) -> type | None:
    """The dataclass an annotation names, looking through unions; ``None`` if none.

    The union case matters: ``AccumulatorPayload.drain`` is ``DrainQC | None``, for which ``is_dataclass`` is False.
    """
    if dataclasses.is_dataclass(annotation):
        return annotation
    for argument in typing.get_args(annotation):
        if dataclasses.is_dataclass(argument):
            return argument
    return None


def _schema_names() -> list[str]:
    """Every name the cache is keyed by, nested banks included, in a stable order.

    The walk must stay fully recursive: ``DrainQC`` nests a ``GapCensus``, whose fields a one-level walk would miss.
    """

    def walk(owner: type, prefix: str) -> list[str]:
        hints = typing.get_type_hints(owner)
        names: list[str] = []
        for field in dataclasses.fields(owner):
            names.append(prefix + field.name)
            nested = _nested_dataclass(hints.get(field.name))
            if nested is not None:
                names += walk(nested, f"{prefix}{field.name}__")
        return names

    return walk(AccumulatorPayload, "")


def payload_schema_digest() -> str:
    """Hash the schema the cached arrays were written under: the payload's fields and those of every bank nested in
    it (:func:`_schema_names`), each bank's column count, the strand model's layout (:func:`_strand_layout`) and the
    deposit rule's behaviour (:func:`deposit_digest`).

    No other key moves when the accumulator or the strand model changes. Without this, a cache written before a new
    payload field would fail in ``_payload_from_parts`` with a bare ``KeyError``, and one written before a new
    strand-model field would load it at its default.

    The column count is hashed as well as the name so :func:`check_scan_cache` refuses a cache whose bank shape moved
    from the manifest alone, before reading any ``.npz`` arrays. It is read from the axis tables, so the digest needs
    no payload in hand.
    """
    return _digest(
        *(name.encode() for name in _schema_names()),
        *(shape.encode() for shape in _schema_shapes()),
        *(part.encode() for part in _strand_schema()),
        deposit_digest().encode(),
    )


def deposit_digest() -> str:
    """A hash of what the accumulator does: a fixed fragment set deposited into a fixed tiny partition, its banks
    hashed.

    A deposit-rule change moves no field name or column count, so without this a cache written under the old rule
    would serve old values to new code. One fragment set goes into one accumulator in one order, so the digest is
    stable across runs. The fixture is deliberately awkward (two annotated sj, a short region whose far boundary a
    fragment may or may not reach; contained, crossing, spliced and sj-only fragments) so that a change confined to
    one case still moves it.

    It runs the native accumulator, not the specification: the cache holds what the production scanner deposited.
    """
    # The sj CSR is keyed by region-bound index, not coordinate: 260 is bound 3, 1000 bound 4, 1120 bound 6 and
    # 2000 bound 7.
    region_bounds = np.array([0, 60, 200, 260, 1000, 1060, 1120, 2000, 2400], dtype=np.int64)
    accumulator = Accumulator(
        region_bounds=region_bounds,
        region_types=np.array(
            [
                RegionType.INTERGENIC,
                RegionType.EXON,
                RegionType.EXON,
                RegionType.INTRON,
                RegionType.EXON,
                RegionType.EXON,
                RegionType.INTRON,
                RegionType.EXON,
            ],
            dtype=np.uint8,
        ),
        max_length=1000,
        ref=0,
    )
    accumulator.set_sj(
        np.array(
            [0, 0, 0, 0, 1, 1, 1, 2, 2, 2], dtype=np.int32
        ),  # per-donor-region_bound CSR offsets
        np.array([4, 7], dtype=np.int32),  # acceptor region_bound of each sj
        np.array([1, 1], dtype=np.int8),  # STRAND_POS
    )
    for start, end, introns in (
        (10, 50, ()),  # contained in one region, crosses nothing
        (30, 150, ()),  # crosses one boundary
        (30, 280, ()),  # crosses three boundaries
        (150, 1060, ((260, 1000),)),  # spliced; both blocks cross a boundary
        (210, 1040, ((260, 1000),)),  # spliced; neither block crosses a boundary
        (150, 2100, ((260, 1000), (1120, 2000))),  # two sj and boundaries
        (1030, 2050, ((1120, 2000),)),  # one sj, one boundary
        (100, 1060, ((100, 150), (260, 1000))),  # a leading intron, then an sj: each junction its own two ends
    ):
        # The native binding has no default for `hypotheses`; an empty set means the unspliced-only set.
        accumulator.deposit(
            start=start, end=end, observed_introns=introns, sj_strand=1, hypotheses=()
        )

    parts: list[bytes] = []
    for name in sorted(_schema_names()):
        value = getattr(accumulator, name.split("__")[0], None)
        if isinstance(value, np.ndarray):
            parts.append(name.encode())
            parts.append(np.ascontiguousarray(value).tobytes())
    if not parts:
        raise RuntimeError(
            "deposit_digest hashed NO bank — the native accumulator exposed none of the payload's "
            "field names, so this key would be a constant and would certify nothing."
        )
    return _digest(*parts)


def _schema_shapes() -> list[str]:
    """``name:columns`` for every bank, in a stable order — the shape half of the key above."""
    from rigel.scan_payload import BANK_AXES, N_STRAND_COLUMNS, SINGLE_COLUMN_AXES

    return [f"{name}:{N_STRAND_COLUMNS}" for name, _axis, _dtype in BANK_AXES] + [
        f"{name}:1" for name, _axis, _dtype in SINGLE_COLUMN_AXES
    ]


#: Settings that divide the scan's work, not its tally: the tally is identical at any worker count, so these stay
#: out of the key.
_WORK_ONLY_FIELDS = ("total_threads", "bgzf_threads")


def _scan_config_digest(scan_config) -> str:
    """The scan settings' part of the key: every field that can change a tally, and none that cannot."""
    fields = (
        dataclasses.asdict(scan_config)
        if dataclasses.is_dataclass(scan_config)
        else dict(scan_config)
    )
    tally = {k: v for k, v in fields.items() if k not in _WORK_ONLY_FIELDS}
    return _digest(json.dumps(tally, sort_keys=True, default=str).encode())


@dataclasses.dataclass(frozen=True, slots=True)
class ScanCache:
    """Everything one BAM scan produced that calibration consumes."""

    payload: AccumulatorPayload  # the tally — the expensive artifact
    strand_model: object  # StrandModels, including its per-sj table
    provenance: dict  # the key, the BAM, the scan config, the counts
    source_bam: Path | None = None  # the caller's current location, which can differ from the recorded path


# ── strand model round-trip ──────────────────────────────────────────────────────────────────────
# The per-sj table is stored, not only its 2x2 marginal, because the junction fit reads κ from the table.


def _strand_layout() -> tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...]]:
    """The strand half of the cache, read off the strand model's dataclasses: the sub-models, the int counters each
    stores as one int64 vector (in field order), and the per-sj table's columns.

    Derived rather than listed, so a new field is stored and moves :func:`payload_schema_digest` instead of loading
    at its default. A sub-model field that is neither an int counter nor ``sj_table`` has no place here and is refused.
    """
    from rigel.strand_model import SJStrandTable, StrandModel, StrandModels

    hints = typing.get_type_hints(StrandModel)
    counters = tuple(f.name for f in dataclasses.fields(StrandModel) if hints[f.name] is int)
    unstored = [
        f.name for f in dataclasses.fields(StrandModel) if f.name not in (*counters, "sj_table")
    ]
    if unstored:
        raise TypeError(
            f"StrandModel fields {unstored} are neither int counters nor sj_table, and the scan cache "
            f"stores a sub-model as exactly those, so it has nowhere to put them."
        )
    submodels = tuple(f.name for f in dataclasses.fields(StrandModels))
    columns = tuple(f.name for f in dataclasses.fields(SJStrandTable))
    return submodels, counters, columns


def _strand_schema() -> list[str]:
    """The strand half of the schema key: :func:`_strand_layout`, order included, since a sub-model's counters are
    read back by position."""
    submodels, counters, columns = _strand_layout()
    return [
        f"strand submodels:{','.join(submodels)}",
        f"strand counters:{','.join(counters)}",
        f"strand sj columns:{','.join(columns)}",
    ]


def _strand_arrays(strand_model) -> dict[str, np.ndarray]:
    submodels, counters, columns = _strand_layout()
    out: dict[str, np.ndarray] = {}
    for name in submodels:
        sub = getattr(strand_model, name)
        out[f"{name}__counts"] = np.array(
            [getattr(sub, field) for field in counters], dtype=np.int64
        )
        table = sub.sj_table
        out[f"{name}__has_table"] = np.array([table is not None], dtype=bool)
        if table is not None:
            for column in columns:
                out[f"{name}__sj_{column}"] = np.ascontiguousarray(getattr(table, column))
    return out


def _strand_from_arrays(data) -> object:
    from rigel.strand_model import SJStrandTable, StrandModel, StrandModels

    submodels, counters, columns = _strand_layout()
    built = {}
    for name in submodels:
        counts_key = f"{name}__counts"
        has_table_key = f"{name}__has_table"
        if counts_key not in data or has_table_key not in data:
            raise ScanCacheKeyError(
                f"cached strand model is missing {counts_key!r} or {has_table_key!r}"
            )
        counts = np.asarray(data[counts_key])
        if counts.shape != (len(counters),) or counts.dtype != np.int64:
            raise ScanCacheKeyError(
                f"cached strand model {counts_key!r} has shape {counts.shape} and dtype {counts.dtype}, "
                f"expected ({len(counters)},) int64"
            )
        has_table = np.asarray(data[has_table_key])
        if has_table.shape != (1,) or has_table.dtype != np.bool_:
            raise ScanCacheKeyError(
                f"cached strand model {has_table_key!r} has shape {has_table.shape} and dtype {has_table.dtype}, "
                f"expected (1,) bool"
            )
        table = None
        if bool(has_table[0]):
            missing = [c for c in columns if f"{name}__sj_{c}" not in data]
            if missing:
                raise ScanCacheKeyError(
                    f"cached strand model {name!r} is missing sj_table columns {missing}"
                )
            table_cols: dict[str, np.ndarray] = {}
            expected_len: int | None = None
            for col in columns:
                arr = np.asarray(data[f"{name}__sj_{col}"])
                if arr.ndim != 1:
                    raise ScanCacheKeyError(
                        f"cached strand model {name!r} sj_table column {col!r} has shape {arr.shape}, expected 1D"
                    )
                if expected_len is None:
                    expected_len = int(arr.shape[0])
                elif int(arr.shape[0]) != expected_len:
                    raise ScanCacheKeyError(
                        f"cached strand model {name!r} sj_table column {col!r} has length {arr.shape[0]}, "
                        f"expected {expected_len}"
                    )
                table_cols[col] = arr
            table = SJStrandTable(**table_cols)
        built[name] = StrandModel(**dict(zip(counters, (int(v) for v in counts))), sj_table=table)
    return StrandModels(**built)


def publish_npz(path: Path, arrays: dict[str, object]) -> None:
    """Write *arrays* to *path* atomically via an open binary file handle on a temporary sibling so
    ``np.savez_compressed`` never appends ``.npz`` to the temporary name and a failed write leaves any prior file
    untouched."""

    def _write(tmp: Path) -> None:
        with open(tmp, "wb") as handle:
            np.savez_compressed(handle, **arrays)

    publish(path, _write)


def _cache_lock(directory: Path, *, exclusive: bool):
    # Paired comparisons also import the helpers under 0.8.3, which predates
    # directory_lock. Only the cache operations need the newer lock protocol.
    from rigel._locking import directory_lock

    return directory_lock(directory, exclusive=exclusive, kind="scan cache")


def write_scan_cache(
    cache_dir: str | Path,
    *,
    payload: AccumulatorPayload,
    strand_model,
    index: TranscriptIndex,
    bam: str,
    scan_config,
    scanned_bam: dict | None = None,
) -> Path:
    """Persist one scan's calibration inputs under *cache_dir*, keyed to this index and config.

    Builders pass the identity measured before scanning or splitting. Check it
    before retiring any previous generation, and use the same observation in
    the manifest. Direct imports of an existing payload may lack this record.
    """
    cache_dir = Path(cache_dir)

    # The cache holds pass one, so the drain can re-run at any seed after loading.
    if payload.drain is not None:
        raise ValueError(
            "refusing to cache a DRAINED payload. The cache stores pass one so that the drain can be "
            "re-run at any seed; cache the payload `scan_and_buffer` returned and drain after loading."
        )

    # A nested bank's arrays go to the .npz as `field__sub` and its counters to the manifest: the manifest's
    # `json.dumps(default=str)` would write an array as a truncated repr.
    arrays: dict[str, np.ndarray] = {}
    scalars: dict[str, object] = {}
    for field in dataclasses.fields(AccumulatorPayload):
        value = getattr(payload, field.name)
        if isinstance(value, NativeDeferred):  # the side buffer as the scan hands it over, copied out as arrays
            value = value.materialise()
        if isinstance(value, np.ndarray):
            arrays[field.name] = np.ascontiguousarray(value)
        elif dataclasses.is_dataclass(value):
            nested: dict[str, object] = {}
            for sub in dataclasses.fields(value):
                sub_value = getattr(value, sub.name)
                if isinstance(sub_value, np.ndarray):
                    arrays[f"{field.name}__{sub.name}"] = np.ascontiguousarray(sub_value)
                else:
                    nested[sub.name] = sub_value
            scalars[field.name] = nested
        else:
            scalars[field.name] = value

    strand_arrays = _strand_arrays(strand_model)
    manifest = {
        # ── the key ──────────────────────────────────────────────────────────────────────────────
        "graph_hash": payload.graph_hash,
        "reach_digest": reach_digest(index),
        "payload_schema_digest": payload_schema_digest(),
        "transcript_model_digest": transcript_model_digest(index),
        "resolver_digest": resolver_digest(index),
        # The scan settings; their part of the key is derived from this record when the cache is checked.
        "scan_config": dataclasses.asdict(scan_config)
        if dataclasses.is_dataclass(scan_config)
        else dict(scan_config),
        # ── provenance: what this cache is of ────────────────────────────────────────────────────
        "bam": bam_identity(bam) if scanned_bam is None else check_bam_identity(scanned_bam, bam),
        "payload_scalars": scalars,
    }
    manifest_text = json.dumps(manifest, indent=2, sort_keys=True, default=str)

    # publish() replaces one file atomically. Hold the directory lock across all
    # three replacements and leave no completion marker after an interrupted build.
    cache_dir.mkdir(parents=True, exist_ok=True)
    with _cache_lock(cache_dir, exclusive=True):
        (cache_dir / MANIFEST_JSON).unlink(missing_ok=True)
        publish_npz(cache_dir / PAYLOAD_NPZ, arrays)
        publish_npz(cache_dir / STRAND_NPZ, strand_arrays)
        publish(cache_dir / MANIFEST_JSON, lambda tmp: tmp.write_text(manifest_text))
    return cache_dir


def read_manifest(cache_dir: Path) -> dict:
    """Read and parse ``manifest.json``; a missing file raises FileNotFoundError and corrupt JSON raises
    ScanCacheKeyError."""
    manifest_text = (cache_dir / MANIFEST_JSON).read_text()
    try:
        manifest = json.loads(manifest_text)
    except json.JSONDecodeError as exc:
        raise ScanCacheKeyError(f"corrupt {MANIFEST_JSON} in {cache_dir}: {exc}") from exc
    if not isinstance(manifest, dict):
        raise ScanCacheKeyError(f"corrupt {MANIFEST_JSON} in {cache_dir}: expected JSON object")
    return manifest


@contextmanager
def _checked_manifest(cache_dir: Path, index: TranscriptIndex, bam, scan_config):
    """Keep the validated manifest and any archives loaded with it in one generation."""
    # A missing directory is a cache miss. Lock contention is a distinct error and
    # must reach the caller without triggering a rebuild.
    cache_dir.stat()
    with _cache_lock(cache_dir, exclusive=False):
        manifest = read_manifest(cache_dir)
        _check_manifest(manifest, index, bam, scan_config)
        yield manifest


def check_scan_cache(
    cache_dir: str | Path,
    index: TranscriptIndex,
    bam: str | Path | None = None,
    scan_config=None,
    parent_dir: Path | None = None,
) -> None:
    """Refuse a cache, from its manifest alone, unless it describes this index and this BAM and, when *scan_config*
    is given, was scanned under those settings.

    These are the checks :func:`read_scan_cache` makes before it reads the arrays: the reach, the payload schema, the
    transcript models, the graph hash, the BAM and the scan settings. *bam* names the BAM the caller will use; without it
    the BAM at the recorded path is compared, if it is still there. A caller that holds settings should pass them,
    or a cache scanned under other settings reads as valid.
    """
    with _checked_manifest(Path(cache_dir), index, bam, scan_config) as manifest:
        if parent_dir is not None:
            check_parent(manifest, read_manifest(parent_dir))


def check_parent(part: dict, parent: dict) -> None:
    """Distinct BAMs can have identical tallies. Conservation alone cannot certify the split."""
    if scan_cache_key(part) != scan_cache_key(parent):
        raise ScanCacheKeyError("oracle partition came from a different parent scan")


def _check_manifest(
    manifest: dict, index: TranscriptIndex, bam: str | Path | None, scan_config=None
) -> None:
    """Every refusal :func:`check_scan_cache` makes, in order: the index's key, the scan settings, the BAM."""
    _check_index_key(manifest, index)
    if scan_config is not None:
        _check_scan_settings(manifest, scan_config)
    _check_recorded_bam(manifest, bam)


def _check_index_key(manifest: dict, index: TranscriptIndex) -> None:
    """The reach, the payload schema, the transcript models and the graph hash the cache was keyed by."""
    expected_reach = reach_digest(index)
    if manifest.get("reach_digest") != expected_reach:
        raise ScanCacheKeyError(
            f"cache reach digest {manifest.get('reach_digest')!r} != index reach digest {expected_reach}. "
            f"The boundary reaches moved. Neither partition_hash nor graph_hash covers reach, so this is "
            f"the only check that notices: a rebuild can move the splice-junction reaches "
            f"with both of those byte-identical. Re-scan against this index."
        )

    expected_schema = payload_schema_digest()
    if manifest.get("payload_schema_digest") != expected_schema:
        raise ScanCacheKeyError(
            f"cache payload_schema_digest {manifest.get('payload_schema_digest')!r} != "
            f"{expected_schema!r}. The ACCUMULATOR's or the STRAND MODEL's schema moved, so these arrays "
            f"are not the fields this build reads — a missing one would otherwise surface as a bare "
            f"KeyError far from here, or load at its default. Re-scan; nothing derivable from the index "
            f"needs rebuilding."
        )

    expected_models = transcript_model_digest(index)
    if manifest.get("transcript_model_digest") != expected_models:
        raise ScanCacheKeyError(
            f"cache transcript model digest {manifest.get('transcript_model_digest')!r} != index "
            f"{expected_models!r}. Resolution reads which transcripts hold a fragment's blocks and junctions, and the "
            f"graph and the reaches can stay byte-identical when the transcript models move. Re-scan against this "
            f"index."
        )

    if manifest.get("resolver_digest") != resolver_digest(index):
        raise ScanCacheKeyError(
            "cache resolver digest missing or changed. Re-scan with the same indexed reference, "
            "gene assignments and native scanner and resolver builds."
        )

    scalars = manifest.get("payload_scalars")
    if not isinstance(scalars, dict) or "graph_hash" not in scalars or "graph_hash" not in manifest:
        raise ScanCacheKeyError("cache manifest is missing graph_hash or payload_scalars.graph_hash")
    if scalars["graph_hash"] != manifest["graph_hash"]:
        raise ScanCacheKeyError(
            "cache manifest graph_hash disagrees with its own payload's graph_hash"
        )
    if manifest["graph_hash"] != index.graph_hash:
        raise ScanCacheKeyError(
            f"cache graph_hash {manifest['graph_hash']} != index graph_hash {index.graph_hash}. The region "
            f"partition or the sj CSR moved; this tally does not describe this index."
        )


def _check_scan_settings(manifest: dict, scan_config) -> None:
    """The tally settings the cache was scanned under. Both digests are computed here, from the recorded settings and
    the caller's, so a thread count on either side decides nothing (`_WORK_ONLY_FIELDS`)."""
    recorded = manifest.get("scan_config")
    if not isinstance(recorded, dict):
        raise ScanCacheKeyError("cache manifest is missing scan_config")
    recorded_settings = _scan_config_digest(recorded)
    expected_settings = _scan_config_digest(scan_config)
    if recorded_settings != expected_settings:
        raise ScanCacheKeyError(
            f"cache scan settings digest {recorded_settings} != {expected_settings}. Two scans of one BAM "
            f"under different tally settings are different tallies."
        )


def _check_recorded_bam(manifest: dict, bam: str | Path | None) -> None:
    """The BAM's bytes against the identity the cache recorded. Without *bam*, the BAM at the recorded path is
    compared when it is still there."""
    recorded = manifest.get("bam")
    _bam_digest(recorded)
    if bam is None and isinstance(recorded, dict):
        rec_path = recorded.get("path")
        if not isinstance(rec_path, str):
            raise ScanCacheKeyError("cache manifest BAM record is missing a string 'path'")
        if not os.path.exists(rec_path):
            logger.info(
                "the BAM this cache was scanned from is not at %s, so its identity is not checked",
                rec_path,
            )
            return
        bam = rec_path
    check_bam_identity(recorded, bam)


def read_panel_cache(suite: str | Path, condition: str, index: TranscriptIndex, scan_config=None) -> ScanCache:
    """Check the current condition's BAM, even when a relocated scan's original path still exists.

    A panel archived without BAMs can still be read against the recorded provenance.
    """
    from _shared import ORACLE_BAM

    suite = Path(suite)
    bam = suite / condition / ORACLE_BAM
    if scan_config is None:
        scan_config = BamScanConfig()
    return read_scan_cache(suite / "scan_cache" / condition, index, scan_config, bam=bam if bam.exists() else None)


def read_scan_cache(
    cache_dir: str | Path, index: TranscriptIndex, scan_config=None, bam: str | Path | None = None
) -> ScanCache:
    """Load a cache, refusing it as :func:`check_scan_cache` does.

    Pass *scan_config* whenever you have one: without it a cache scanned under other settings loads silently.
    """
    cache_dir = Path(cache_dir)
    with _checked_manifest(cache_dir, index, bam, scan_config) as manifest:
        payload_scalars = manifest["payload_scalars"]
        if not isinstance(payload_scalars, dict):
            raise ScanCacheKeyError("cached payload 'payload_scalars' must be a dict")

        try:
            with np.load(cache_dir / PAYLOAD_NPZ) as data:
                arrays = {name: data[name] for name in data.files}
            with np.load(cache_dir / STRAND_NPZ) as data:
                strand = {name: data[name] for name in data.files}
        except (zipfile.BadZipFile, EOFError, ValueError) as exc:
            raise ScanCacheKeyError(f"corrupt cache archive in {cache_dir}: {exc}") from exc
    payload = _payload_from_parts(arrays, payload_scalars)
    if payload.graph_hash != manifest["graph_hash"]:
        raise ScanCacheKeyError(
            f"cache graph_hash {payload.graph_hash} != manifest graph_hash {manifest['graph_hash']}"
        )

    return ScanCache(
        payload=payload,
        strand_model=_strand_from_arrays(strand),
        provenance=manifest,
        source_bam=Path(bam) if bam is not None else None,
    )


_PARTITION_OFFSET_FIELDS = (
    "ref_region_bound_offsets",
    "ref_region_offsets",
    "ref_boundary_offsets",
    "ref_sj_offsets",
)


def _require_int_scalar(scalars: dict, name: str, *, where: str = "cached payload") -> int:
    if name not in scalars:
        raise ScanCacheKeyError(f"{where} is missing scalar {name!r}")
    value = scalars[name]
    if isinstance(value, bool) or not isinstance(value, int):
        raise ScanCacheKeyError(f"{where} scalar {name!r} must be an int, got {value!r}")
    if value < 0:
        raise ScanCacheKeyError(f"{where} scalar {name!r} must be non-negative, got {value!r}")
    return value


def _require_array(arrays: dict, name: str) -> np.ndarray:
    if name not in arrays:
        raise ScanCacheKeyError(f"cached payload is missing array {name!r}")
    return np.ascontiguousarray(arrays[name])


def _payload_from_parts(arrays: dict, scalars: dict) -> AccumulatorPayload:
    """Rebuild and validate the payload from the ``.npz`` arrays and the manifest's scalars.

    Enforces every shape, dtype, CSR and ledger invariant that :meth:`AccumulatorPayload.from_scan_result` checks,
    plus strict 2D bank shapes so a flattened or transposed ``.npz`` array is refused instead of reshaped silently.
    Raises :class:`ScanCacheKeyError` on any corrupt or incompatible cached content so callers' rebuild/explain
    handlers treat it uniformly with stale caches.
    """
    from rigel.scan_payload import (
        BANK_AXES,
        N_FRAGMENT_POOLS,
        N_STRAND_COLUMNS,
        SINGLE_COLUMN_AXES,
        DeferredFragments,
        GapCensus,
        ScanQC,
    )

    if scalars.get("drain") is not None:
        raise ScanCacheKeyError(
            "cached payload cannot carry a non-None drain; the scan cache holds pass one"
        )
    if "graph_hash" not in scalars:
        raise ScanCacheKeyError("cached payload is missing scalar 'graph_hash'")
    graph_hash = scalars["graph_hash"]
    if graph_hash is not None and not isinstance(graph_hash, str):
        raise ScanCacheKeyError(
            f"cached payload 'graph_hash' must be a str or None, got {graph_hash!r}"
        )

    n_refs = _require_int_scalar(scalars, "n_refs")
    max_length = _require_int_scalar(scalars, "max_length")
    mismatches = _require_int_scalar(scalars, "mismatches")
    aligned_bases = _require_int_scalar(scalars, "aligned_bases")

    validated_blocks: dict[str, dict[str, int]] = {}
    for name, block_cls in (("qc", ScanQC), ("gap_resolution", GapCensus)):
        if name not in scalars or not isinstance(scalars[name], dict):
            raise ScanCacheKeyError(f"cached payload is missing dict block {name!r}")
        block = scalars[name]
        validated_blocks[name] = {
            f.name: _require_int_scalar(block, f.name, where=f"cached payload {name!r}")
            for f in dataclasses.fields(block_cls)
        }

    cal: dict[str, object] = {
        "n_refs": n_refs,
        "n_strand_columns": N_STRAND_COLUMNS,
        "max_length": max_length,
        "qc": validated_blocks["qc"],
        "gap_resolution": validated_blocks["gap_resolution"],
        "unique_unspliced_mismatches": mismatches,
        "unique_unspliced_bases": aligned_bases,
    }

    region_bounds = _require_array(arrays, "region_bounds")
    if region_bounds.ndim != 1 or region_bounds.dtype != np.int64:
        raise ScanCacheKeyError(
            f"cached payload 'region_bounds' has shape {region_bounds.shape} and dtype {region_bounds.dtype}, "
            f"expected 1D int64"
        )
    cal["region_bounds"] = region_bounds

    for name in _PARTITION_OFFSET_FIELDS:
        arr = _require_array(arrays, name)
        if arr.ndim != 1 or arr.dtype != np.int64:
            raise ScanCacheKeyError(
                f"cached payload {name!r} has shape {arr.shape} and dtype {arr.dtype}, expected 1D int64"
            )
        if arr.shape[0] == 0 or int(arr[0]) != 0 or np.any(arr[1:] < arr[:-1]):
            raise ScanCacheKeyError(
                f"cached payload {name!r} must be a non-decreasing CSR offset array starting at 0"
            )
        cal[name] = arr

    for name, _axis, _dtype in BANK_AXES:
        arr = _require_array(arrays, name)
        if arr.ndim != 2 or arr.shape[1] != N_STRAND_COLUMNS:
            raise ScanCacheKeyError(
                f"cached payload {name!r} has shape {arr.shape}, expected 2D with {N_STRAND_COLUMNS} strand columns"
            )
        cal[name] = arr

    for name, _axis, _dtype in SINGLE_COLUMN_AXES:
        cal[name] = _require_array(arrays, name)

    pool_lengths = _require_array(arrays, "pool_lengths")
    if pool_lengths.ndim != 2 or pool_lengths.shape[0] != N_FRAGMENT_POOLS:
        raise ScanCacheKeyError(
            f"cached payload 'pool_lengths' has shape {pool_lengths.shape}, "
            f"expected ({N_FRAGMENT_POOLS}, {max_length + 1})"
        )
    cal["pool_lengths"] = pool_lengths
    cal["intergenic_fragments"] = _require_array(arrays, "intergenic_fragments")
    cal["deposited_lengths"] = _require_array(arrays, "deposited_lengths")

    cal["deferred"] = {
        sub.name: arrays[f"deferred__{sub.name}"]
        for sub in dataclasses.fields(DeferredFragments)
        if f"deferred__{sub.name}" in arrays
    }

    try:
        return AccumulatorPayload.from_scan_result({"calibration": cal}, graph_hash=graph_hash)
    except (ValueError, KeyError, TypeError) as exc:
        raise ScanCacheKeyError(str(exc)) from exc


def index_derived_inputs(index: TranscriptIndex) -> dict:
    """The calibrate() arguments that come from the index, rebuilt every time rather than cached: they rebuild in
    under a second, and a stored copy could go stale against the index."""
    return {
        "region_arrays": RegionArrays.from_index(index),
        "boundary_flags": build_boundary_flags_array(index),
        # Required: `calibrate` refuses an sj axis whose length disagrees with the payload's `n_sj`.
        "sj": build_sj_geometry_arrays(index),
    }


def calibration_inputs(
    cache: ScanCache,
    index: TranscriptIndex,
    *,
    lift_out: dict | None = None,
) -> dict:
    """The keyword arguments `calibrate` needs, in production's frame.

    The payload is drained here, as production drains it before ``build_fl_models`` and ``calibrate``, and the fl
    models are production's own (`pipeline.library_fl_models`) on the drained payload, drained at production's
    ``second_pass_seed``. *lift_out*, a dict, receives the drain's ``lift`` box ``(undrained, choices, region_types,
    sj)``, which `_oracle.lift_drain_parts` needs to put cached oracle partitions in the same frame; it
    stays empty when the side buffer held nothing.
    """
    lift = {} if lift_out is None else lift_out
    derived = index_derived_inputs(index)
    regions = derived["region_arrays"]
    payload = drain_side_buffer(
        cache.payload,
        index,
        cache.strand_model,
        regions=regions,
        seed=PipelineConfig().second_pass_seed,
        lift=lift,
    )
    fl_models = library_fl_models(payload, index, regions)
    return {
        "payload": payload,
        "strand_model": cache.strand_model,
        "gdna_fl_pmf": fl_models.gdna_pmf,
        "rna_fl_pmf": fl_models.rna_pmf,
        **derived,
    }
