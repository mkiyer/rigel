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
from dataclasses import dataclass
from pathlib import Path

from ._locking import LOCK as LOCK, LockError, directory_lock, empty_file_lock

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
#: The lasting ownership record of a run directory: its ``.rigel.lock`` inode, what its runs wrote at the paths of
#: ``--annotated-bam``, and the SHA-256 of the ``config.yaml`` it last wrote. No run removes it: the summary goes with
#: every rerun, and a workflow removes the outputs that it declares.
ANNOTATED_BAMS = ".rigel-annotated-bams.json"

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
    targets = [*managed_paths(out), out / PENDING, out / ANNOTATED_BAMS]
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
            if not stat.S_ISREG(st.st_mode) or st.st_uid != os.geteuid():
                return
            if st.st_nlink == 3:
                # An atomic os.link(temporary, target) killed before unlinking temporary leaves
                # temporary, marker, and target on one inode: remove temporary and marker, keep target.
                marker = self.marker(temporary, st)
                if not os.path.samestat(st, marker.lstat()):
                    return
                published = [
                    target
                    for target in self.targets
                    if target.parent == temporary.parent
                    and regular_file(target)
                    and os.path.samestat(st, target.lstat())
                ]
                # an annotated BAM is among the inputs under its own name, and keeps that one
                kept = [p for p in self.inputs if destination_path(p) not in published]
                if not published or any(
                    paths_collide(temporary, p) or paths_collide(marker, p) for p in kept
                ):
                    return
                if not os.path.samestat(st, temporary.lstat()) or not os.path.samestat(
                    st, marker.lstat()
                ):
                    return
                marker.unlink()
                temporary.unlink()
                return
            if st.st_nlink != 2:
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
        run_files = (
            output_dir / LOCK,
            output_dir / PENDING,
            output_dir / ANNOTATED_BAMS,
            *managed_paths(output_dir),
        )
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


def _rebase_path(path: Path, recorded_root: Path, current_root: Path) -> Path | None:
    """Rebase *path* from *recorded_root* to *current_root* when a run tree moved, if the rebased entry exists."""
    try:
        rel = os.path.relpath(path, recorded_root)
    except ValueError:
        return None
    rebased = Path(os.path.normpath(os.path.join(current_root, rel)))
    if rebased != path and os.path.lexists(rebased):
        return rebased
    return None


def recorded_files(
    command: object,
    written: Collection[str] = ("output_dir", "tmpdir"),
    *,
    current_output_dir: str | os.PathLike | None = None,
) -> list[Path]:
    """What no output may replace, by the *command* in a run's record: every path there but those under the keys *written*,
    by default the folders the run wrote in, and the files that its index was built from. So an option that names another
    input protects it as soon as the record holds it. When *current_output_dir* differs from the recorded ``output_dir``
    (a run tree that moved or was renamed), existing paths at the same position relative to it are protected too."""
    paths = list(_paths(command, written))
    recorded_out: Path | None = None
    current_out: Path | None = None
    if current_output_dir is not None and isinstance(command, dict):
        args = command.get("arguments")
        raw = args.get("output_dir") if isinstance(args, dict) else None
        if isinstance(raw, str) and os.path.isabs(raw):
            rec = Path(raw)
            cur = Path(current_output_dir).resolve()
            if rec != cur:
                recorded_out, current_out = rec, cur
    if recorded_out is not None and current_out is not None:
        for path in tuple(paths):
            rebased = _rebase_path(path, recorded_out, current_out)
            if rebased is not None:
                paths.append(rebased)
    for path in tuple(paths):
        with suppress(OSError, ValueError):
            manifest = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
            for source in _paths(manifest):
                if source.is_file():
                    paths.append(source)
                if recorded_out is not None and current_out is not None:
                    rebased = _rebase_path(source, recorded_out, current_out)
                    if rebased is not None and rebased.is_file():
                        paths.append(rebased)
    return paths


@dataclass(frozen=True, slots=True)
class AnnotatedBamOwnership:
    """Verified pre-publication state of an ``--annotated-bam`` destination for one run directory."""

    state: str  # "absent" | "empty" | "owned"
    record: dict[str, object] | None = None
    stat_key: tuple[int, int, int, int, int] | None = None


def file_sha256(path: Path) -> str:
    """Streaming SHA-256 hex digest of *path*."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _lock_ino(output_dir: Path) -> int | None:
    """The inode of *output_dir*'s writer lock, or ``None`` if absent or non-regular."""
    try:
        st = (output_dir / LOCK).lstat()
    except (FileNotFoundError, NotADirectoryError):
        return None
    return st.st_ino if stat.S_ISREG(st.st_mode) else None


def _read_ownership(output_dir: Path) -> tuple[list[dict[str, object]], str | None]:
    """Read *output_dir*'s lasting ownership record: the annotated BAMs its runs wrote and the SHA-256 of the
    ``config.yaml`` it last wrote. Records bound to another ``.rigel.lock`` inode (e.g. from ``cp -r``) do not belong
    to *output_dir* and return empty."""
    journal = output_dir / ANNOTATED_BAMS
    try:
        if not stat.S_ISREG(journal.lstat().st_mode):
            raise ValueError("not a regular file")
        payload = json.loads(journal.read_text(encoding="utf-8"))
        if not isinstance(payload, dict):
            raise ValueError("not a mapping")
        if payload.keys() - {"lock_ino", "annotated_bams", "config_sha256"}:
            raise ValueError("unexpected keys")
        lock_ino = payload["lock_ino"]
        if type(lock_ino) is not int or lock_ino < 0:
            raise ValueError("invalid lock_ino")
        records = payload["annotated_bams"]
        if not isinstance(records, list):
            raise ValueError("not a record of annotated BAMs")
        for record in records:
            if not isinstance(record, dict):
                raise ValueError("not a record of annotated BAMs")
            size, digest = record["size"], record["sha256"]
            if (
                record.keys() != {"path", "output_dir", "size", "sha256"}
                or not all(
                    isinstance(record[key], str) and os.path.isabs(record[key])
                    for key in ("path", "output_dir")
                )
                or type(size) is not int
                or size <= 0
                or not isinstance(digest, str)
                or not re.fullmatch(r"[0-9a-f]{64}", digest)
            ):
                raise ValueError("not a record of annotated BAMs")
        cfg_sha = payload.get("config_sha256")
        if "config_sha256" in payload and (
            not isinstance(cfg_sha, str) or not re.fullmatch(r"[0-9a-f]{64}", cfg_sha)
        ):
            raise ValueError("invalid config_sha256")
    except (FileNotFoundError, NotADirectoryError):
        return [], None
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        raise OutputConflictError(
            f"Cannot read {journal} ({exc}), so no annotated BAM can be told for one of this run directory's. Remove it, "
            "and the annotated BAM that is to be replaced."
        ) from exc
    current_ino = _lock_ino(output_dir)
    if current_ino is None or current_ino != lock_ino:
        return [], None
    return records, cfg_sha


def _write_ownership(
    output_dir: Path,
    records: list[dict[str, object]],
    config_sha256: str | None,
) -> None:
    """Persist *output_dir*'s lasting ownership record, stamped with the current ``.rigel.lock`` inode."""
    lock_ino = _lock_ino(output_dir)
    if lock_ino is None:
        raise OutputConflictError(f"Cannot record ownership in {output_dir}: missing {LOCK}")
    payload: dict[str, object] = {"lock_ino": lock_ino, "annotated_bams": records}
    if config_sha256 is not None:
        payload["config_sha256"] = config_sha256
    text = json.dumps(payload, indent=2)
    publish(output_dir / ANNOTATED_BAMS, lambda tmp: tmp.write_text(text, encoding="utf-8"))


def _record_config_digest(output_dir: Path, digest: str) -> None:
    """Record *digest* in *output_dir*'s lasting ownership record while keeping its verified annotated-BAM list."""
    out = output_dir.resolve()
    records, _ = _read_ownership(out)
    _write_ownership(out, records, digest)


def _is_recorded_at(record: dict[str, object], target: Path, output_dir: Path) -> bool:
    """Whether *target* is the path of *record*, or lies where that is now if the run directory moved with it."""
    path, recorded_out = Path(str(record["path"])), Path(str(record["output_dir"]))
    if paths_collide(target, path):
        return True
    rebased = _rebase_path(path, recorded_out, output_dir) if recorded_out != output_dir else None
    return rebased is not None and paths_collide(target, rebased)


def record_annotated_bam(
    path: str | os.PathLike,
    output_dir: str | os.PathLike,
    staged: Path,
    prior: AnnotatedBamOwnership,
) -> None:
    """Record *staged* as what this run writes at *path*, just before it is moved there. The BAM that it replaces
    (*prior*) stays on record beside it, so whichever of the two a killed run leaves there, the next one may replace."""
    target, out = Path(path), Path(output_dir).resolve()
    new = {
        "path": str(destination_path(target)),
        "output_dir": str(out),
        "size": staged.lstat().st_size,
        "sha256": file_sha256(staged),
    }
    records, cfg_sha = _read_ownership(out)
    kept = [
        record
        for record in records
        if record != new and (record == prior.record or not _is_recorded_at(record, target, out))
    ]
    _write_ownership(out, [*kept, new], cfg_sha)


def verify_annotated_bam_destination(
    path: str | os.PathLike,
    output_dir: str | os.PathLike,
    *,
    prior: AnnotatedBamOwnership | None = None,
) -> AnnotatedBamOwnership:
    """Verify that *path* is absent, empty, or an unmodified annotated BAM written to *path* by a run in *output_dir*.
    When *prior* verified *path* as owned earlier in the same process and its stat key is unchanged, reuse that
    verification without re-hashing *path*."""
    target, out = Path(path), Path(output_dir).resolve()
    records, _ = _read_ownership(out)
    try:
        st = target.lstat()
    except (FileNotFoundError, NotADirectoryError):
        return AnnotatedBamOwnership(state="absent")
    if stat.S_ISLNK(st.st_mode):
        raise OutputConflictError(f"{target} is a symbolic link: name a concrete file path.")
    if not stat.S_ISREG(st.st_mode):
        raise OutputConflictError(f"{target} must be a regular file.")
    stat_key = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
    if st.st_size == 0:
        return AnnotatedBamOwnership(state="empty", stat_key=stat_key)
    if (
        prior is not None
        and prior.state == "owned"
        and prior.stat_key == stat_key
        and prior.record is not None
        and prior.record in records
    ):
        return prior
    hint = f"if an older Rigel or another run wrote it, remove {target} or pass another --annotated-bam path"
    matching = [record for record in records if _is_recorded_at(record, target, out)]
    if not matching:
        raise OutputConflictError(
            f"{target} already exists and cannot be verified as an annotated BAM owned by {out} ({hint})."
        )
    if not os.access(target, os.R_OK):
        raise OutputConflictError(
            f"{target} already exists and cannot be read to verify ownership ({hint})."
        )
    # a BAM of another size need not be read
    sized = [record for record in matching if record["size"] == st.st_size]
    digest = file_sha256(target) if sized else None
    verified = next((record for record in sized if record["sha256"] == digest), None)
    if verified is None:
        raise OutputConflictError(
            f"{target} already exists and has been modified since this run wrote it ({hint})."
        )
    return AnnotatedBamOwnership(state="owned", record=verified, stat_key=stat_key)


def recheck_annotated_bam_destination(
    path: str | os.PathLike, output_dir: str | os.PathLike, prior: AnnotatedBamOwnership
) -> bool:
    """Recheck *path* immediately before exposing a newly staged annotated BAM.

    Returns ``True`` when publication must atomically create a new directory entry (``create_only``),
    or ``False`` when replacing a verified empty placeholder or this run's verified prior BAM.
    """
    target = Path(path)
    try:
        st = target.lstat()
    except FileNotFoundError:
        return True
    if stat.S_ISLNK(st.st_mode):
        raise OutputConflictError(f"Refusing to overwrite symbolic link destination: {target}")
    if not stat.S_ISREG(st.st_mode):
        raise OutputConflictError(f"Refusing to replace non-regular destination {target}")
    if prior.state == "absent":
        raise OutputConflictError(
            f"{target} appeared while this run was executing; refusing to overwrite it."
        )
    if prior.state == "empty":
        if st.st_size != 0:
            raise OutputConflictError(
                f"{target} became non-empty while this run was executing; refusing to overwrite it."
            )
        return False
    now_key = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
    if now_key != prior.stat_key:
        verify_annotated_bam_destination(target, output_dir)
    return False


def annotated_bam_placeholder_lock(path: str | os.PathLike):
    """Hold a nonblocking exclusive lock on an existing empty placeholder at *path* so concurrent runs fail early."""
    return empty_file_lock(Path(path), kind="annotated BAM")


def check_export_target(path: str | os.PathLike, *, allow_overwrite: bool) -> bool:
    """Refuse a symlink, non-regular file, or (outside the run's own folder) any existing non-empty file, and return
    whether nothing is there: for every table before the first is written, and for each once more as it is moved into
    place, for a file may have come to lie there since."""
    target = Path(path)
    try:
        st = target.lstat()
    except FileNotFoundError:
        return True
    if stat.S_ISLNK(st.st_mode):
        raise OutputConflictError(f"Refusing to overwrite symbolic link destination: {target}")
    if not stat.S_ISREG(st.st_mode):
        raise OutputConflictError(f"Refusing to replace non-regular destination {target}")
    if not allow_overwrite and st.st_size > 0:
        raise OutputConflictError(
            f"Export destination {target} is already there and not empty; choose another directory."
        )
    return False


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
        _record_config_digest(path.parent, digest)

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
    _, saved_config_sha256 = _read_ownership(output_dir)
    digest = None
    config = output_dir / CONFIG
    if destination_path(config) in prior_modes:
        # A generated header alone cannot distinguish an original file from a user edit.
        version = previous.get("schema_version")
        if destination_path(marker) not in prior_modes:
            digest = expected or saved_config_sha256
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
    before_replace: Callable[[Path], bool | None] | None = None,
    create_only: bool = False,
) -> None:
    """Write *path* by ``write(temporary sibling)``, then move the sibling into place: a reader sees no file or the
    whole one, never a partial write, and a failed write leaves no sibling behind.

    Refuses a final-component symbolic link so atomic replacement never silently unlinks a symlink or diverges from a
    resolved path. Preserves restrictive permissions from *prior_mode* (when snapshotted before cleanup) or from the
    existing regular file at *path*. When *before_replace* is given, it runs on the flushed staged sibling right before
    publication and may return a bool selecting atomic create-only (``os.link``) vs replacement (``os.replace``)."""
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
            use_create_only = create_only
            if before_replace is not None:
                decision = before_replace(temporary)
                if isinstance(decision, bool):
                    use_create_only = decision
            if use_create_only:
                try:
                    os.link(temporary, path, follow_symlinks=False)
                except FileExistsError as exc:
                    raise OutputConflictError(
                        f"{path} appeared while this run was executing; refusing to overwrite it."
                    ) from exc
                except OSError as exc:
                    if exc.errno not in (
                        errno.EPERM,
                        errno.ENOTSUP,
                        errno.EOPNOTSUPP,
                        errno.EXDEV,
                        errno.EMLINK,
                        errno.ENOSYS,
                    ):
                        raise
                    if os.path.lexists(path):
                        raise OutputConflictError(
                            f"{path} appeared while this run was executing; refusing to overwrite it."
                        ) from exc
                    os.replace(temporary, path)
                else:
                    temporary.unlink(missing_ok=True)
            else:
                os.replace(temporary, path)
        _sync_directory(path.parent)
    finally:
        temporary.unlink(missing_ok=True)


def is_complete(output_dir) -> bool:
    """Whether *output_dir* holds a complete run: its completion marker is there."""
    return regular_file(Path(output_dir) / SUMMARY)
