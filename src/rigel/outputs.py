"""``rigel quant``'s output directory as one contract, read by the writer (``rigel quant``), the exporter (``rigel
export``) and the reader (``rigel report``): every product's file name, the derivatives a product may have, the summary's
schema version, and the rules that keep a directory one run's.

- ``summary.json`` is the completion marker. A run removes it before anything else, then every product and derivative
  an earlier run may have left, and writes it last; a directory without it holds no complete run, and the report and
  the exporter refuse it.
- Every file is written to a temporary sibling and moved into place, so a reader never sees a partial write.
- A product's derivatives (its ``--tsv`` mirror, what ``rigel export`` writes) are this module's to remove; a file it
  does not name is never touched.
"""

from __future__ import annotations

import errno
import fcntl
import hashlib
import json
import os
import re
import secrets
import stat
import threading
from collections.abc import Callable
from contextlib import contextmanager
from pathlib import Path

#: summary.json's layout version, which a consumer reads before parsing; ``rigel report`` reads this one only.
SUMMARY_SCHEMA_VERSION = 12

#: The completion marker, the run's own configuration, and the report built from it.
SUMMARY = "summary.json"
CONFIG = "config.yaml"
REPORT = "report.html"
CONFIG_HEADER = "# Rigel run configuration\n"

# The lock must keep its inode across reruns. Never add it to managed_paths().
LOCK = ".rigel.lock"
PENDING = ".rigel-pending-modes.json"

#: The quantification tables every run writes, in the order written.
QUANT_TABLES = ("quant", "gene_quant", "nascent_quant", "loci")
#: The raw fragment-length histograms, the genome-wide gDNA track and the per-locus EM profile (written when the run
#: collects it).
FRAGMENT_LENGTHS = "fragment_lengths"
CALIBRATION_TRACK = "calibration_track"
LOCUS_STATS = "locus_stats"
#: Every product written as Feather.
TABLES = (*QUANT_TABLES, FRAGMENT_LENGTHS, CALIBRATION_TRACK, LOCUS_STATS)
#: The compression of every table a run writes (Feather, and Parquet on export).
TABLE_COMPRESSION = "zstd"
#: The track's genome-browser view.
BEDGRAPH = f"{CALIBRATION_TRACK}.bedgraph"
#: A Feather product's derivatives: its ``--tsv`` mirror, and what ``rigel export`` writes.
DERIVED_SUFFIXES = (".tsv", ".parquet")


def table_path(output_dir, name: str) -> Path:
    """A product's Feather file."""
    return Path(output_dir) / f"{name}.feather"


def managed_paths(output_dir) -> list[Path]:
    """Every file ``rigel quant`` writes, ``rigel export`` derives, or ``rigel report`` writes in *output_dir*,
    the completion marker first."""
    d = Path(output_dir)
    paths = [d / SUMMARY, d / CONFIG, d / BEDGRAPH, d / REPORT]
    for name in TABLES:
        paths.append(table_path(d, name))
        paths += [d / f"{name}{suffix}" for suffix in DERIVED_SUFFIXES]
    return paths


class OutputConflictError(OSError):
    """A run would overwrite an unrelated file or a non-regular directory entry."""


class OutputLockError(OSError):
    """Raised when an output-directory lock cannot be acquired (e.g. conflicting same-thread re-entry)."""


_LOCK_STATE = threading.local()


def _held_locks() -> tuple[dict[tuple[int, int], int], dict[tuple[int, int], int]]:
    exclusive = getattr(_LOCK_STATE, "exclusive", None)
    if exclusive is None:
        exclusive = {}
        _LOCK_STATE.exclusive = exclusive
    shared = getattr(_LOCK_STATE, "shared", None)
    if shared is None:
        shared = {}
        _LOCK_STATE.shared = shared
    return exclusive, shared


def _open_lock(path: Path, *, exclusive: bool) -> int | None:
    # O_NONBLOCK avoids hanging on a FIFO during open. The flock itself remains blocking.
    flags = (os.O_RDWR if exclusive else os.O_RDONLY) | os.O_NOFOLLOW | os.O_NONBLOCK
    try:
        return os.open(path, flags)
    except FileNotFoundError:
        if not exclusive and not is_complete(path.parent):
            raise OutputLockError(
                f"No {SUMMARY} in {path.parent}: it holds no complete run"
            ) from None
        try:
            return os.open(path, flags | os.O_CREAT, 0o666)
        except OSError as exc:
            # A complete read-only run directory with no lock file cannot host a writer; let readers proceed.
            if not exclusive and exc.errno in (errno.EACCES, errno.EROFS, errno.EPERM):
                return None
            raise


@contextmanager
def output_lock(output_dir: str | os.PathLike, *, exclusive: bool):
    """Take a blocking lock on a persistent, empty file in *output_dir*.

    Directory flock can be host-local on NFS. Writers need a writable descriptor for an exclusive
    network lock. Readers open an existing file read-only; on a read-only complete directory without
    a lock file, readers proceed without creating one since no writer can lock or modify the directory.
    Incompatible same-thread re-entry fails immediately. Closing the descriptor releases the lock,
    including on process termination.
    """
    path = Path(output_dir) / LOCK
    fd = None
    try:
        try:
            fd = _open_lock(path, exclusive=exclusive)
            if fd is None:
                key = None
            else:
                st = os.fstat(fd)
                if not stat.S_ISREG(st.st_mode) or st.st_nlink != 1 or st.st_size:
                    raise OutputLockError(
                        f"Run lock {path} must be an empty regular file with one link"
                    )
                key = (st.st_dev, st.st_ino)
                held_ex, held_sh = _held_locks()
                if key in held_ex or (exclusive and key in held_sh):
                    raise OutputLockError(
                        f"Output directory {output_dir} is already locked by an active rigel operation"
                    )
                fcntl.flock(fd, fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH)
                if not os.path.samestat(st, path.lstat()):
                    raise OutputLockError(f"Run lock {path} was replaced during acquisition")
        except OutputLockError:
            raise
        except OSError as exc:
            raise OutputLockError(f"Cannot acquire run lock {path}: {exc}") from exc
        if key is None:
            yield
            return
        table = held_ex if exclusive else held_sh
        table[key] = table.get(key, 0) + 1
        try:
            yield
        finally:
            remaining = table.get(key, 0) - 1
            if remaining <= 0:
                table.pop(key, None)
            else:
                table[key] = remaining
    finally:
        if fd is not None:
            os.close(fd)


def exclusive_lock(output_dir: str | os.PathLike):
    """Acquire an exclusive output-directory lock for writing a complete run."""
    return output_lock(output_dir, exclusive=True)


def shared_lock(output_dir: str | os.PathLike):
    """Acquire a shared output-directory lock for reading one consistent generation."""
    return output_lock(output_dir, exclusive=False)


def destination_path(path: str | os.PathLike) -> Path:
    """Normalize a file destination by resolving its parent directory without following a final-component symlink.

    Matches the directory entry that :func:`os.replace` replaces, so identity checks and ``config.yaml`` replay target
    the exact same entry even through relative paths or symlinked parent directories."""
    p = Path(path)
    if p.name in ("", ".", ".."):
        return p.resolve()
    return p.parent.resolve() / p.name


def paths_collide(a: str | os.PathLike, b: str | os.PathLike) -> bool:
    """Whether *a* and *b* denote the same entry or existing file (directly, via symlinked parents, leaf symlinks, or
    hard links)."""
    pa, pb = Path(a), Path(b)
    if destination_path(pa) == destination_path(pb) or pa.resolve() == pb.resolve():
        return True
    try:
        return pa.exists() and pb.exists() and pa.samefile(pb)
    except OSError:
        return False


def regular_file(path: Path) -> bool:
    """Whether a product is a regular file in this directory, without following symlinks."""
    return path.is_file() and not path.is_symlink()


def check_foreign_product(output_dir: Path, destination: Path) -> None:
    """Keep explicit destinations out of another run's managed file set."""
    target = destination_path(destination)
    parent = target.parent
    if parent == output_dir.resolve():
        return
    marker = parent / SUMMARY
    if target in managed_paths(parent):
        if not ((parent / LOCK).exists() or regular_file(marker)):
            return
    else:
        # A completed run's optional BAM has a user-defined filename. Read metadata
        # only when replacing an existing file in another run's directory.
        if not target.is_file() or not regular_file(marker) or not (parent / LOCK).is_file():
            return
        try:
            summary = json.loads(marker.read_text(encoding="utf-8"))
            annotation = summary.get("command", {}).get("arguments", {}).get("annotated_bam")
        except (OSError, ValueError, AttributeError) as exc:
            raise OutputConflictError(f"Could not check ownership of {target} in {marker}") from exc
        if not isinstance(annotation, str) or not paths_collide(target, annotation):
            return
    raise OutputConflictError(f"{target} is a product of another run. Choose a different path.")


def check_reserved_directory(output_dir: Path, directory: Path) -> None:
    """A file name reserved by quant must never be created as a directory."""
    root = output_dir.resolve()
    normalized = directory.resolve()
    if normalized.is_relative_to(root) and normalized != root:
        component = normalized.relative_to(root).parts[0]
        if component in (LOCK, PENDING) or root / component in managed_paths(root):
            raise OutputConflictError(f"{root / component} is reserved for a run file")


def saved_modes(summary: dict) -> dict[str, int]:
    """Recover permissions for products retired by quant but regenerated later."""
    values = summary.get("retired_modes")
    if not isinstance(values, dict):
        return {}
    return {k: v & 0o666 for k, v in values.items() if type(v) is int and 0 <= v <= 0o777}


def config_digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _read_pending(output_dir: Path) -> tuple[dict[str, int], str | None]:
    """Read the permissions and, while there is no marker, the expected generated YAML."""
    journal = output_dir / PENDING
    try:
        mode = journal.lstat().st_mode
    except FileNotFoundError:
        return {}, None
    except OSError as exc:
        raise OutputConflictError(f"Cannot inspect mode journal {journal}: {exc}") from exc
    if not stat.S_ISREG(mode) or mode & 0o022:
        raise OutputConflictError(f"Refusing non-regular or writable-by-others journal {journal}")
    try:
        record = json.loads(journal.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise OutputConflictError(
            f"Cannot read mode journal {journal}: {exc}. "
            "Remove it or choose a different output directory."
        ) from exc
    if not isinstance(record, dict) or record.keys() - {"rigel_pending_modes_v1", "config_sha256"}:
        raise OutputConflictError(f"Unexpected file at {journal}")
    modes = record.get("rigel_pending_modes_v1")
    digest = record.get("config_sha256")
    allowed = {path.name for path in managed_paths(output_dir)}
    if (
        not isinstance(modes, dict)
        or (not modes and digest is None)
        or (
            "config_sha256" in record
            and (not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest))
        )
        or any(
            name not in allowed or type(bits) is not int or bits < 0 or bits & ~0o666
            for name, bits in modes.items()
        )
    ):
        raise OutputConflictError(f"Invalid mode journal {journal}")
    return modes, digest


def _write_pending(output_dir: Path, modes: dict[Path, int], digest: str | None) -> None:
    record: dict[str, object] = {
        "rigel_pending_modes_v1": {path.name: bits & 0o666 for path, bits in modes.items()}
    }
    if digest is not None:
        record["config_sha256"] = digest
    try:
        publish(
            output_dir / PENDING,
            lambda tmp: tmp.write_text(json.dumps(record), encoding="utf-8"),
            prior_mode=0o600,
        )
    except PermissionError as exc:
        raise OutputConflictError(
            f"Cannot write mode journal {output_dir / PENDING}: {exc}. "
            "Check directory permissions or choose a different output directory."
        ) from exc


def publish_config(path: Path, write: Callable[[Path], None], modes: dict[Path, int]) -> str:
    """Record the expected bytes before exposing the YAML. Never adopt edits to the final path."""

    def stage(tmp: Path) -> None:
        nonlocal digest
        write(tmp)
        digest = config_digest(tmp)
        _write_pending(path.parent, modes, digest)

    digest = ""
    publish(path, stage, prior_mode=modes.get(destination_path(path)))
    return digest


def _inspect_run_dir(output_dir: Path) -> tuple[list[Path], dict[Path, int], str | None]:
    """Validate managed entries, existing config.yaml ownership, and pending journal without mutating disk."""
    paths = managed_paths(output_dir)
    prior_modes: dict[Path, int] = {}
    for path in paths:
        try:
            mode = path.lstat().st_mode
        except FileNotFoundError:
            continue
        except OSError as exc:
            raise OutputConflictError(f"Cannot inspect run product {path}: {exc}") from exc
        if not stat.S_ISREG(mode):
            raise OutputConflictError(f"Refusing to replace non-regular run product {path}")
        prior_modes[destination_path(path)] = stat.S_IMODE(mode)
    marker = output_dir / SUMMARY
    try:
        previous = json.loads(marker.read_text(encoding="utf-8"))
    except (FileNotFoundError, ValueError):
        previous = {}
    except OSError as exc:
        raise OutputConflictError(
            f"Cannot read run summary {marker}: {exc}. Choose a different output directory."
        ) from exc
    if not isinstance(previous, dict):
        previous = {}
    pending, expected = _read_pending(output_dir)
    digest = None
    config = output_dir / CONFIG
    if destination_path(config) in prior_modes:
        # A generated header alone cannot distinguish an original file from a user edit.
        version = previous.get("schema_version")
        if destination_path(marker) not in prior_modes:
            digest = expected
        elif type(version) is int and version == SUMMARY_SCHEMA_VERSION:
            digest = previous.get("config_sha256")
        try:
            with config.open("rb") as stream:
                generated = stream.read(len(CONFIG_HEADER)) == CONFIG_HEADER.encode()
            actual_digest = config_digest(config) if generated else None
        except OSError as exc:
            raise OutputConflictError(
                f"Cannot read {config}: {exc}. "
                "Move it to another filename or choose a different output directory."
            ) from exc
        if not generated or digest != actual_digest:
            raise OutputConflictError(
                f"Refusing to overwrite handwritten, modified or unverified {config}. "
                "Move it to another filename or choose a different output directory."
            )
    deferred = saved_modes(previous)
    for path in paths:
        if path.name in deferred:
            prior_modes.setdefault(destination_path(path), deferred[path.name])
    for name, bits in pending.items():
        dest = destination_path(output_dir / name)
        prior_modes[dest] = prior_modes.get(dest, 0o666) & bits
    return paths, prior_modes, digest


def preflight_run(output_dir: str | os.PathLike) -> None:
    """Verify *output_dir* can be safely retired by a new run before loading the index or scanning reads."""
    _inspect_run_dir(Path(output_dir))


def begin_run(output_dir) -> dict[Path, int]:
    """Retire the previous run before anything of this one is written: snapshot existing regular-file permissions
    first so restrictive modes survive replacement, then unlink the completion marker first and every product and
    derivative it may have left so nothing of another run survives beside this one's."""
    out = Path(output_dir)
    paths, prior_modes, digest = _inspect_run_dir(out)
    if prior_modes:
        _write_pending(out, prior_modes, digest)
    for path in paths:
        path.unlink(missing_ok=True)
    return prior_modes


def publish(
    path,
    write: Callable[[Path], None],
    *,
    prior_mode: int | None = None,
) -> None:
    """Write *path* by ``write(temporary sibling)``, then move the sibling into place: a reader sees no file or the
    whole one, never a partial write, and a failed write leaves no sibling behind.

    Refuses a final-component symbolic link so atomic replacement never silently unlinks a symlink or diverges from a
    resolved path. Preserves restrictive permissions from *prior_mode* (when snapshotted before cleanup) or from the
    existing regular file at *path*."""
    path = Path(path)
    try:
        old = path.lstat().st_mode
    except FileNotFoundError:
        old = None
    if old is not None and stat.S_ISLNK(old):
        raise OSError(
            errno.ELOOP,
            f"Refusing to overwrite symbolic link destination: {path}",
            str(path),
        )
    if old is not None and not stat.S_ISREG(old):
        raise OutputConflictError(f"Refusing to replace non-regular destination {path}")
    if old is not None:
        prior_permissions: int | None = old & 0o777
        if prior_mode is not None:
            prior_permissions &= prior_mode
    elif prior_mode is not None:
        prior_permissions = prior_mode & 0o777
    else:
        prior_permissions = None
    # The callback opens the sibling by name. Only its owner needs temporary write access.
    create_mode = 0o666 if prior_permissions is None else prior_permissions | stat.S_IWUSR
    while True:
        temporary = path.with_name(f".{path.name}.{secrets.token_hex(6)}.tmp")
        try:
            fd = os.open(temporary, os.O_CREAT | os.O_EXCL | os.O_WRONLY, create_mode)
            os.close(fd)
            break
        except FileExistsError:
            continue
    try:
        write(temporary)
        if prior_permissions is not None:
            temporary.chmod(temporary.stat().st_mode & prior_permissions)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def is_complete(output_dir) -> bool:
    """Whether *output_dir* holds a complete run: its completion marker is there."""
    return regular_file(Path(output_dir) / SUMMARY)
