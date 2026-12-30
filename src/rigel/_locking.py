"""Nonblocking process and cross-host locks for Rigel directories.

A directory flock can be host-local. Use one persistent regular file and never
unlink it. On filesystems emulating flock with process-associated record locks,
closing a second descriptor can release the first lock. Keep one descriptor per
inode, including for nested or concurrent readers in this process.
"""

from __future__ import annotations

import errno
import fcntl
import os
import stat
import threading
from contextlib import contextmanager, suppress
from dataclasses import dataclass
from pathlib import Path

LOCK = ".rigel.lock"


class LockError(OSError):
    """The requested directory cannot be locked safely."""


@dataclass
class _Lease:
    key: tuple[int, int]
    fd: int
    exclusive: bool
    users: int = 1


_guard = threading.Lock()
_held: dict[tuple[int, int], _Lease] = {}


def _after_fork() -> None:
    # A child must contend with the parent, and must not keep its locks alive.
    for lease in _held.values():
        os.close(lease.fd)
    _held.clear()
    _guard.release()


os.register_at_fork(
    before=_guard.acquire, after_in_parent=_guard.release, after_in_child=_after_fork
)


def _identity(st: os.stat_result, path: Path, kind: str) -> tuple[int, int]:
    # a copy of the directory made of hard links shares its lock
    if not stat.S_ISREG(st.st_mode) or st.st_size:
        raise LockError(f"{kind} lock {path} must be an empty regular file")
    return st.st_dev, st.st_ino


def _refresh(directory: Path) -> None:
    """Revalidate names after handover on NFS clients with close-to-open consistency.

    A cached negative lookup can hide the previous owner's new completion marker.
    A stat on the directory can itself be cached. Open the directory without
    enumerating entries or touching the lock file descriptor.
    """
    # A directory can allow writes and search but not listing, and still host a run.
    with suppress(PermissionError):
        os.close(os.open(directory, os.O_RDONLY | os.O_DIRECTORY))


def _open_to_sharers(fd: int, directory: Path) -> None:
    """Give a new lock its directory's permissions: whoever may list the directory may share the lock, and whoever may
    write in it may hold the lock alone.

    The lock outlives the process that happens to create it, often a reader with a umask of its own. It locks whatever
    its permissions, so a change the system refuses is left undone: a user namespace, as in a container without setuid,
    refuses a group it does not map."""
    home = directory.stat()
    # in a sticky directory only its owner may replace a file; opening to write takes read permission as well
    shared = home.st_mode & (0o444 if home.st_mode & stat.S_ISVTX else 0o666)
    mode = stat.S_IMODE(os.fstat(fd).st_mode) | shared | (shared & 0o222) << 1
    for change in (lambda: os.fchown(fd, -1, home.st_gid), lambda: os.fchmod(fd, mode)):
        with suppress(OSError):
            change()


def _acquire(path: Path, kind: str, exclusive: bool, marker: str | None) -> _Lease | None:
    """Called under _guard. Never reopen an inode already held by this process."""
    busy = f"{kind} directory {path.parent} is already locked by an active rigel operation"
    flags = (os.O_RDWR if exclusive else os.O_RDONLY) | os.O_NOFOLLOW | os.O_NONBLOCK
    try:
        st = path.lstat()
    except FileNotFoundError:
        if not exclusive and marker is not None:
            if not (path.parent / marker).is_file() or (path.parent / marker).is_symlink():
                raise LockError(f"No {marker} in {path.parent}: it holds no complete run") from None
            # no run starts beside files of a run's names without this one, and a reader must not make them pass for a run's
            return None
        flags |= os.O_CREAT
    else:
        held = _held.get(_identity(st, path, kind))
        if held is not None:
            if exclusive or held.exclusive:
                raise LockError(busy)
            held.users += 1
            return held
    try:
        fd = os.open(path, flags, 0o666)
    except OSError as exc:
        if exclusive or exc.errno not in (errno.EACCES, errno.EROFS, errno.EPERM):
            raise
        if not os.path.lexists(path):
            # An immutable directory without a lock: nobody holds what is not there.
            return None
        raise LockError(
            f"{kind} lock {path} cannot be read, so a process that is writing in this directory would go unnoticed. "
            f"Its owner can make it readable: chmod a+r {path}"
        ) from exc
    try:
        key = _identity(os.fstat(fd), path, kind)
        if flags & os.O_CREAT:
            _open_to_sharers(fd, path.parent)
        mode = fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH
        try:
            fcntl.flock(fd, mode | fcntl.LOCK_NB)
        except OSError as exc:
            if exc.errno in (errno.EAGAIN, errno.EWOULDBLOCK, errno.EACCES):
                raise LockError(busy) from exc
            if exc.errno in (errno.ENOSYS, errno.ENOTSUP, errno.EOPNOTSUPP, errno.ENOLCK):
                raise LockError(
                    f"Filesystem locking unavailable for {path} ({exc}). "
                    "Use a filesystem with cross-host file locking enabled."
                ) from exc
            raise
        _refresh(path.parent)
        if key != _identity(path.lstat(), path, kind):
            raise LockError(f"{kind} lock {path} was replaced during acquisition")
        lease = _Lease(key, fd, exclusive)
        _held[key] = lease
        return lease
    except BaseException:
        os.close(fd)
        raise


@contextmanager
def directory_lock(directory: Path, *, exclusive: bool, kind: str, marker: str | None = None):
    """Try once. Hold the mutex only during lookup, acquisition and final close."""
    path = directory / LOCK
    try:
        # The persistent lock itself may be new on another client.
        _refresh(directory)
        with _guard:
            lease = _acquire(path, kind, exclusive, marker)
    except LockError:
        raise
    except OSError as exc:
        raise LockError(f"Cannot acquire {kind} lock {path}: {exc}") from exc
    try:
        yield
    finally:
        if lease is not None:
            with _guard:
                # The child may unwind an inherited context after a fork.
                if _held.get(lease.key) is lease:
                    lease.users -= 1
                    if lease.users == 0:
                        del _held[lease.key]
                        os.close(lease.fd)


def _acquire_empty_file(path: Path, kind: str) -> _Lease | None:
    """Called under _guard. Lock an existing writable empty regular file without creating or following links."""
    busy = f"{kind} {path} is already locked by an active rigel operation"
    try:
        st = path.lstat()
    except (FileNotFoundError, NotADirectoryError):
        return None
    if not stat.S_ISREG(st.st_mode) or st.st_size != 0:
        return None
    key = (st.st_dev, st.st_ino)
    if key in _held:
        raise LockError(busy)
    try:
        fd = os.open(path, os.O_RDWR | os.O_NOFOLLOW | os.O_NONBLOCK)
    except OSError as exc:
        if exc.errno in (
            errno.ENOENT,
            errno.ENOTDIR,
            errno.ELOOP,
            errno.EACCES,
            errno.EROFS,
            errno.EPERM,
        ):
            return None
        raise
    try:
        fst = os.fstat(fd)
        if not stat.S_ISREG(fst.st_mode) or fst.st_size != 0:
            os.close(fd)
            return None
        fkey = (fst.st_dev, fst.st_ino)
        if fkey in _held:
            raise LockError(busy)
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            if exc.errno in (errno.EAGAIN, errno.EWOULDBLOCK, errno.EACCES):
                raise LockError(busy) from exc
            if exc.errno in (errno.ENOSYS, errno.ENOTSUP, errno.EOPNOTSUPP, errno.ENOLCK):
                raise LockError(
                    f"Filesystem locking unavailable for {path} ({exc}). "
                    "Use a filesystem with cross-host file locking enabled."
                ) from exc
            raise
        try:
            cur = path.lstat()
        except FileNotFoundError:
            os.close(fd)
            return None
        if not os.path.samestat(fst, cur) or cur.st_size != 0:
            os.close(fd)
            return None
        lease = _Lease(fkey, fd, exclusive=True)
        _held[fkey] = lease
        return lease
    except BaseException:
        with suppress(OSError):
            os.close(fd)
        raise


@contextmanager
def empty_file_lock(path: Path, *, kind: str):
    """Hold an exclusive nonblocking lock on an existing empty regular file (e.g. a workflow placeholder) so
    concurrent runs targeting the same external destination fail before expensive work."""
    try:
        with _guard:
            lease = _acquire_empty_file(path, kind)
    except LockError:
        raise
    except OSError as exc:
        raise LockError(f"Cannot acquire {kind} lock on {path}: {exc}") from exc
    try:
        yield
    finally:
        if lease is not None:
            with _guard:
                if _held.get(lease.key) is lease:
                    lease.users -= 1
                    if lease.users == 0:
                        del _held[lease.key]
                        os.close(lease.fd)
