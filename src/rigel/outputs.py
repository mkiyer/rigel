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
import hashlib
import json
import logging
import os
import re
import secrets
import stat
import threading
from collections.abc import Callable, Collection, Iterable, Iterator
from contextlib import contextmanager, nullcontext, suppress
from pathlib import Path

from ._locking import LOCK as LOCK, LockError, directory_lock

OutputLockError = LockError

logger = logging.getLogger(__name__)

#: summary.json's layout version, which a consumer reads before parsing; ``rigel report`` reads this one only.
SUMMARY_SCHEMA_VERSION = 13

#: The completion marker, the run's own configuration, and the report built from it.
SUMMARY = "summary.json"
CONFIG = "config.yaml"
REPORT = "report.html"
CONFIG_HEADER = "# Rigel run configuration\n"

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


# Recovery metadata belongs only to the thread doing the writes. The locks
# themselves are shared across threads by directory_lock.
_writers = threading.local()
os.register_at_fork(after_in_child=lambda: _writers.__dict__.clear())


def output_lock(output_dir: str | os.PathLike, *, exclusive: bool):
    """Lock the run without queuing a writer behind an active operation."""
    return directory_lock(Path(output_dir), exclusive=exclusive, kind="run", marker=SUMMARY)


def exclusive_lock(output_dir: str | os.PathLike, *, annotated=None, inputs=()):
    """Acquire the run writer lock and associate only this run's destinations with its temporary files."""
    out = Path(output_dir)
    targets = [*managed_paths(out), out / PENDING]
    if annotated is not None:
        targets.append(Path(annotated))
        inputs = (*inputs, annotated)
    return writer_lock(out, kind="run", targets=targets, inputs=inputs)


@contextmanager
def writer_lock(
    root: Path, *, kind: str, targets: Iterable[Path], inputs: Iterable[Path]
) -> Iterator[_Writer]:
    """Track publication under the same exclusive lock that authorizes recovery on retry."""
    with directory_lock(root, exclusive=True, kind=kind):
        previous = getattr(_writers, "writer", None)
        writer = _Writer(root, targets, inputs)
        _writers.writer = writer
        try:
            yield writer
        finally:
            _writers.writer = previous


class _Writer:
    """A hard link identifies a file interrupted during a locked write, without copying its contents.

    A temporary-looking name alone proves nothing. Require both links, the same writer lock, destination,
    random name, inode and user. Never follow a link or trust a destination from an earlier run. Device
    numbers can change across hosts, so compare them only between the two entries on the current host.
    """

    def __init__(self, root: Path, targets: Iterable[Path], inputs: Iterable[Path]):
        self.root = root.resolve()
        self.lock = (self.root / LOCK).lstat()
        self.targets = {destination_path(p) for p in targets}
        self.inputs = tuple(p for p in inputs if p is not None)

    def marker(self, temporary: Path, st: os.stat_result) -> Path:
        # Hash path relative to self.root rather than mount-specific absolute paths
        # so recovery works across containers/hosts mounting the same tree at different prefixes.
        try:
            rel = os.path.relpath(temporary, self.root)
        except ValueError:
            rel = temporary.name
        fields = (self.lock.st_ino, rel, st.st_ino, st.st_uid)
        key = hashlib.sha256(json.dumps(fields).encode()).hexdigest()
        return temporary.with_name(f".rigel-stage-{key}")

    @contextmanager
    def writing(self, temporary: Path):
        st = temporary.lstat()
        marker: Path | None = self.marker(temporary, st)
        linked = False
        try:
            os.link(temporary, marker, follow_symlinks=False)
            linked = True
        except OSError:
            # Publication also works on filesystems without hard links. A later retry will leave
            # unmarked files alone, just as it does with legacy temporary files.
            marker = None

        def _unlink_marker() -> None:
            nonlocal marker
            if marker is None:
                return
            try:
                if os.path.samestat(marker.lstat(), st):
                    marker.unlink()
            except FileNotFoundError:
                pass
            marker = None

        def refresh() -> None:
            """Re-link the stage marker if the callback replaced *temporary* with a new inode."""
            nonlocal st, marker
            if not linked:
                return
            new_st = temporary.lstat()
            if os.path.samestat(new_st, st):
                return
            _unlink_marker()
            if not stat.S_ISREG(new_st.st_mode):
                return
            new_marker = self.marker(temporary, new_st)
            try:
                os.link(temporary, new_marker, follow_symlinks=False)
            except OSError:
                return
            st = new_st
            marker = new_marker

        try:
            yield refresh
        finally:
            _unlink_marker()

    def recover(self, out: Path) -> None:
        if self.root != out.resolve() or not os.path.samestat(
            (self.root / LOCK).lstat(), self.lock
        ):
            return
        for directory in {p.parent for p in self.targets}:
            temps: list[Path] = []
            stage_markers: list[Path] = []
            try:
                with os.scandir(directory) as entries:
                    for entry in entries:
                        name = re.fullmatch(
                            r"\.(.+)\.[0-9a-f]{12}\.tmp", entry.name, flags=re.DOTALL
                        )
                        if name and directory / name[1] in self.targets:
                            temp = directory / entry.name
                            temps.append(temp)
                            self._recover_one(temp)
                        elif entry.name.startswith(".rigel-stage-"):
                            stage_markers.append(directory / entry.name)
            except OSError:
                # Listing the directory is optional. A write-only directory can still host a run.
                continue
            self._recover_published(stage_markers)
            if stage_markers and temps:
                self._recover_orphan_markers(stage_markers, temps)

    def _recover_published(self, stage_markers: list[Path]) -> None:
        """Remove a stage marker left beside its published product by a writer killed just after the rename: a second
        link, which would keep the whole old file once the product is replaced. The product keeps its own name, so this
        is safe even where the product is an input of this run. An input that goes by the marker's name is kept."""
        inputs = {destination_path(p) for p in self.inputs}
        for stage in stage_markers:
            try:
                mst = stage.lstat()
                if (
                    any(
                        target.parent == stage.parent
                        and regular_file(target)
                        and os.path.samestat(mst, target.lstat())
                        for target in self.targets
                    )
                    and destination_path(stage) not in inputs
                ):
                    stage.unlink()
            except FileNotFoundError:
                pass
            except OSError as exc:
                logger.warning("Could not recover stage marker %s: %s", stage, exc)

    def _recover_orphan_markers(self, stage_markers: list[Path], temps: list[Path]) -> None:
        """Remove empty st_nlink==1 placeholder markers left if a callback replaced *temporary* before crashing."""
        for stage in stage_markers:
            try:
                mst = stage.lstat()
                if (
                    not stat.S_ISREG(mst.st_mode)
                    or mst.st_nlink != 1
                    or mst.st_size != 0
                    or mst.st_uid != os.geteuid()
                ):
                    continue
                if any(paths_collide(stage, p) for p in self.inputs):
                    continue
                if any(
                    self.marker(temp, mst) == stage
                    and not any(paths_collide(temp, p) for p in self.inputs)
                    for temp in temps
                ):
                    if os.path.samestat(mst, stage.lstat()):
                        stage.unlink()
            except FileNotFoundError:
                pass
            except OSError as exc:
                logger.warning("Could not recover orphan stage marker %s: %s", stage, exc)

    def _recover_one(self, temporary: Path) -> None:
        try:
            st = temporary.lstat()
            if not stat.S_ISREG(st.st_mode) or st.st_nlink != 2 or st.st_uid != os.geteuid():
                return
            marker = self.marker(temporary, st)
            if not os.path.samestat(st, marker.lstat()):
                return
            if any(paths_collide(temporary, p) for p in self.inputs):
                return
            # Check both entries again before removing either one.
            if not os.path.samestat(st, temporary.lstat()) or not os.path.samestat(
                st, marker.lstat()
            ):
                return
            marker.unlink()
            temporary.unlink()
        except FileNotFoundError:
            pass
        except OSError as exc:
            # An inaccessible pair must not prevent recovery of unrelated entries.
            logger.warning("Could not recover interrupted write %s: %s", temporary, exc)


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


def same_folder(a: Path, b: Path) -> bool:
    """Whether two paths are one folder. Where both exist the disk decides: on some, names that differ in capital
    letters alone are one."""
    try:
        return a.samefile(b)
    except OSError:
        return a.resolve() == b.resolve()


def entry_in(folder: Path, path: Path) -> Path | None:
    """The entry of *folder* that *path* is or lies in; ``None`` where it lies elsewhere."""
    path = destination_path(path)
    return next((p for p in (path, *path.parents) if same_folder(p.parent, folder)), None)


def paths_collide(a: str | os.PathLike, b: str | os.PathLike) -> bool:
    """Whether *a* and *b* denote the same entry or existing file (directly, via symlinked parents, leaf symlinks, or
    hard links). Two names in one directory that differ in capital letters alone do: on some disks they are one file."""
    pa, pb = Path(a), Path(b)
    da, db = destination_path(pa), destination_path(pb)
    if da.name.casefold() == db.name.casefold() and same_folder(da.parent, db.parent):
        return True
    if pa.resolve() == pb.resolve():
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
    if same_folder(parent, output_dir):
        return
    marker = parent / SUMMARY
    if any(paths_collide(target, path) for path in managed_paths(parent)):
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
    entry = entry_in(output_dir, directory.resolve())
    if entry is not None:
        run_files = (output_dir / LOCK, output_dir / PENDING, *managed_paths(output_dir))
        if any(paths_collide(entry, path) for path in run_files):
            raise OutputConflictError(f"{entry} is reserved for a run file")


def _paths(record: object, written: Collection[str] = ()) -> Iterator[Path]:
    """Every absolute path in a JSON *record*, but those under the keys *written*."""
    if isinstance(record, (dict, list)):
        for key, value in record.items() if isinstance(record, dict) else enumerate(record):
            if key not in written:
                yield from _paths(value, written)
    elif isinstance(record, str) and os.path.isabs(record):
        yield Path(record)


def recorded_files(
    command: object, written: Collection[str] = ("output_dir", "tmpdir")
) -> list[Path]:
    """What no output may replace, by the *command* in a run's record: every path there but those under the keys *written*,
    by default the folders the run wrote in, and the files that its index was built from. So an option that names another
    input protects it as soon as the record holds it."""
    paths = list(_paths(command, written))
    for path in tuple(paths):
        with suppress(OSError, ValueError):
            manifest = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
            paths += (source for source in _paths(manifest) if source.is_file())
    return paths


def check_inputs(output: Path, inputs: Iterable[Path]) -> None:
    """Refuse an *output* that would replace one of a command's *inputs*, or lie in a folder among them."""
    # the index of a genome, written or yet to be, has its name and one of these endings
    genome = output.with_suffix("") if output.suffix.casefold() in (".fai", ".gzi") else output
    for path in inputs:
        inside = entry_in(path, output) is not None
        if inside or any(paths_collide(name, path) for name in {output, genome}):
            raise OutputConflictError(
                f"{output} {'lies in' if inside else 'would replace'} the input {path}: name another path"
            )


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
    """Verify *output_dir* can be safely retired by a new run before loading the index or scanning reads. Without the
    lock file that every run leaves, what has the name of a product may be somebody's own."""
    out = Path(output_dir)
    paths, *_ = _inspect_run_dir(out)
    if not os.path.lexists(out / LOCK) and (own := [path.name for path in paths if path.exists()]):
        raise OutputConflictError(
            f"{out} holds {', '.join(own)}, but not the lock file of an earlier run ({LOCK}). A run would remove what has "
            "the name of its products: move it, or name another directory."
        )


def begin_run(output_dir) -> dict[Path, int]:
    """Retire the previous run before anything of this one is written: snapshot existing regular-file permissions
    first so restrictive modes survive replacement, then unlink the completion marker first and every product and
    derivative it may have left so nothing of another run survives beside this one's, but for an annotated BAM, whose
    name the user chose."""
    out = Path(output_dir)
    paths, prior_modes, digest = _inspect_run_dir(out)
    writer = getattr(_writers, "writer", None)
    if writer is not None:
        writer.recover(out)
    if prior_modes:
        _write_pending(out, prior_modes, digest)
    # Persist retirement before removing any file the old marker certifies.
    # Otherwise a power loss can leave a complete-looking, partial generation.
    marker, *products = paths
    retire_marker(marker)
    for path in products:
        path.unlink(missing_ok=True)
    return prior_modes


def retire_marker(marker: Path) -> None:
    """Persist retirement before replacing any product the old completion marker certified."""
    try:
        marker.unlink()
    except FileNotFoundError:
        return
    _sync_directory(marker.parent)


def _sync_directory(directory: Path) -> None:
    """Persist a rename where directory sync is supported and the directory readable."""
    try:
        fd = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
    except PermissionError:
        # A directory can allow writes and search but not listing.
        return
    try:
        try:
            os.fsync(fd)
        except OSError as exc:
            if exc.errno not in (
                errno.EINVAL,
                errno.ENOTSUP,
                errno.EOPNOTSUPP,
                errno.EROFS,
                errno.EBADF,
            ):
                raise
    finally:
        os.close(fd)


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
        writer = getattr(_writers, "writer", None)
        track = writer is not None and destination_path(path) in writer.targets
        with writer.writing(destination_path(temporary)) if track else nullcontext() as refresh:
            write(temporary)
            if refresh is not None:
                refresh()
            # Writers may replace the sibling. Flush the finished file, including
            # any mode change, before exposing it under the product name.
            fd = os.open(temporary, os.O_WRONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
            try:
                if prior_permissions is not None:
                    os.fchmod(fd, os.fstat(fd).st_mode & prior_permissions)
                os.fsync(fd)
            finally:
                os.close(fd)
            os.replace(temporary, path)
        _sync_directory(path.parent)
    finally:
        temporary.unlink(missing_ok=True)


def is_complete(output_dir) -> bool:
    """Whether *output_dir* holds a complete run: its completion marker is there."""
    return regular_file(Path(output_dir) / SUMMARY)
