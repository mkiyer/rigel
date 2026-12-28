"""Regression tests for shared run and index locks and durable file publication."""

import errno
import fcntl
import os
import stat
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import pytest

from rigel import outputs
from rigel._locking import LockError, directory_lock


@pytest.mark.parametrize("exclusive", [False, True])
@pytest.mark.parametrize("kind", ["index", "run"])
def test_process_scoped_locks_survive_conflicts_and_reader_exit(
    tmp_path, monkeypatch, exclusive, kind
):
    """Emulate server-side process locks even on a local filesystem.

    A second open followed by close would drop a POSIX lock on this inode.
    Test the result with an unrelated process, outside the in-memory registry.
    """
    monkeypatch.setattr(fcntl, "flock", fcntl.lockf)
    alias = tmp_path / "alias"
    alias.symlink_to(tmp_path, target_is_directory=True)
    path = tmp_path / outputs.LOCK

    def attempt(write):
        with directory_lock(alias, exclusive=write, kind=kind):
            return True

    def probe():
        script = """
import fcntl,sys
with open(sys.argv[1], 'r+b') as f:
    try:
        fcntl.lockf(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print("busy")
    else:
        print("acquired")
"""
        return subprocess.check_output(
            [sys.executable, "-c", script, path], text=True, timeout=10
        ).strip()

    with ThreadPoolExecutor(max_workers=1) as pool:
        with directory_lock(tmp_path, exclusive=exclusive, kind=kind):
            with pytest.raises(LockError, match="locked"):
                pool.submit(attempt, True).result(timeout=3)
            if exclusive:
                with pytest.raises(LockError, match="locked"):
                    pool.submit(attempt, False).result(timeout=3)
            else:
                assert pool.submit(attempt, False).result(timeout=3)
            assert probe() == "busy"
        assert probe() == "acquired"


def test_child_does_not_keep_or_reuse_parent_lease(tmp_path):
    # Fork in a fresh single-threaded interpreter, never in the pytest process.
    script = """
import os,sys
from pathlib import Path
from rigel._locking import directory_lock

root = Path(sys.argv[1])
r,w = os.pipe()
with directory_lock(root, exclusive=True, kind="index"):
    child = os.fork()
    if not child:
        os.close(w)
        assert os.read(r,1) == b'x'
        # No inherited descriptor or registry record can block a new writer.
        with directory_lock(root, exclusive=True, kind="index"):
            pass
if not child:
    os._exit(0)
os.close(r)
os.write(w,b'x')
assert os.waitstatus_to_exitcode(os.waitpid(child,0)[1]) == 0
"""
    subprocess.run([sys.executable, "-c", script, tmp_path], check=True, timeout=15)


@pytest.mark.parametrize("kind", ["index", "run"])
@pytest.mark.parametrize("err", [errno.ENOSYS, errno.ENOLCK, errno.ENOTSUP, errno.EOPNOTSUPP])
def test_unsupported_lock_never_proceeds(tmp_path, monkeypatch, kind, err):
    def unavailable(*args):
        raise OSError(err, "locking disabled")

    monkeypatch.setattr(fcntl, "flock", unavailable)
    with pytest.raises(LockError, match="cross-host file locking"):
        with directory_lock(tmp_path, exclusive=True, kind=kind):
            pytest.fail("continued without a lock")


def test_a_read_only_index_is_refused_only_where_its_lock_cannot_be_read(tmp_path):
    """A reader that may not read the lock cannot tell whether the index is being rebuilt. It is refused, and the command
    in the message is enough. An index in a folder without a lock is read as it is, for there is none to hold."""
    from _index_builder import MINI_GTF, write_fasta

    from rigel.index import IndexLoadError, TranscriptIndex

    fasta = write_fasta(tmp_path / "genome.fa", {"chr1": 2000})
    gtf = tmp_path / "genes.gtf"
    gtf.write_text(MINI_GTF)
    idx_dir = tmp_path / "idx"
    TranscriptIndex.build(fasta, gtf, idx_dir, write_tsv=False)
    lock_file = idx_dir / outputs.LOCK
    try:
        lock_file.chmod(0o000)
        idx_dir.chmod(0o555)
        if os.access(idx_dir, os.W_OK) or os.access(lock_file, os.R_OK):
            pytest.skip("privileged user bypasses 0555/0000 permissions")
        with pytest.raises(IndexLoadError, match="cannot be read") as refusal:
            TranscriptIndex.load(idx_dir)
        assert f"chmod a+r {lock_file}" in str(refusal.value)
        assert "Rebuild" not in str(refusal.value)
        with pytest.raises(LockError):
            with directory_lock(idx_dir, exclusive=True, kind="index"):
                pytest.fail("exclusive writer should not bypass unreadable lock")
        lock_file.chmod(0o444)
        assert TranscriptIndex.load(idx_dir).num_transcripts == 5
        idx_dir.chmod(0o755)
        lock_file.unlink()
        idx_dir.chmod(0o555)
        assert TranscriptIndex.load(idx_dir).num_transcripts == 5
        assert not lock_file.exists()
        with pytest.raises(LockError):
            with directory_lock(idx_dir, exclusive=True, kind="index"):
                pytest.fail("a writer went on without a lock")
    finally:
        idx_dir.chmod(0o755)


@pytest.mark.parametrize("err", [errno.EROFS, errno.EACCES, errno.EPERM])
def test_a_folder_that_can_hold_no_lock_can_be_read_and_not_written(tmp_path, monkeypatch, err):
    """On a read-only file system no lock can be made, and nobody can be writing there: a reader goes on without one. A
    writer does not."""
    os_open = os.open

    def refuse(path, flags, *args, **kwargs):
        if flags & os.O_CREAT:
            raise OSError(err, os.strerror(err), str(path))
        return os_open(path, flags, *args, **kwargs)

    monkeypatch.setattr(os, "open", refuse)
    with directory_lock(tmp_path, exclusive=False, kind="index"):
        assert not (tmp_path / outputs.LOCK).exists()
    with pytest.raises((LockError, OSError)):
        with directory_lock(tmp_path, exclusive=True, kind="index"):
            pytest.fail("a writer went on without a lock")


def test_a_copy_made_of_hard_links_shares_the_lock_of_its_original(tmp_path):
    """``cp -al`` and ``rsync --link-dest`` copy a directory as hard links, its lock among them. Both then load, at once
    too, and a writer in either waits for no reader of the other to finish: it is refused, as in one directory."""
    first, copy = tmp_path / "first", tmp_path / "copy"
    first.mkdir()
    copy.mkdir()
    with directory_lock(first, exclusive=True, kind="index"):
        pass
    os.link(first / outputs.LOCK, copy / outputs.LOCK)
    with directory_lock(first, exclusive=False, kind="index"):
        with directory_lock(copy, exclusive=False, kind="index"):
            pass
        with pytest.raises(LockError, match="already locked"):
            with directory_lock(copy, exclusive=True, kind="index"):
                pytest.fail("a writer beside a reader")
    with directory_lock(copy, exclusive=True, kind="index"):
        pass


@pytest.mark.parametrize("exclusive", [False, True])
@pytest.mark.parametrize(
    "directory,lock",
    [(0o775, 0o664), (0o777, 0o666), (0o755, 0o644), (0o750, 0o640), (0o700, 0o600)]
    # whoever may write may lock, listing or not; a sticky directory lets only a file's owner replace it
    + [(0o733, 0o666), (0o1777, 0o644)],
)
def test_a_new_lock_takes_its_directorys_permissions(tmp_path, exclusive, directory, lock):
    """The lock is never removed, so one that kept a private reader's umask would shut every later writer out."""
    tmp_path.chmod(directory)
    before = os.umask(0o077)
    try:
        with directory_lock(tmp_path, exclusive=exclusive, kind="index"):
            pass
    finally:
        os.umask(before)
        tmp_path.chmod(0o755)
    assert stat.S_IMODE((tmp_path / outputs.LOCK).stat().st_mode) == lock


def test_a_new_lock_requests_its_directorys_group(tmp_path, monkeypatch):
    """Whoever may write in a shared directory by its group must be able to hold the lock. The request is what is read,
    since some filesystems give a new file its directory's group by themselves."""
    requested = []
    monkeypatch.setattr(os, "fchown", lambda _fd, uid, gid: requested.append((uid, gid)))
    with directory_lock(tmp_path, exclusive=True, kind="index"):
        pass
    assert requested == [(-1, tmp_path.stat().st_gid)]


@pytest.mark.parametrize("err", [errno.EPERM, errno.EINVAL, errno.ENOTSUP])
@pytest.mark.parametrize("call", ["fchown", "fchmod"])
def test_a_refused_permission_change_does_not_stop_the_lock(tmp_path, monkeypatch, call, err):
    """A lock works whatever its permissions. A filesystem may refuse to change them, and a user namespace (a container
    without setuid) refuses a group it does not map with EINVAL."""

    def refuse(*_):
        raise OSError(err, os.strerror(err))

    monkeypatch.setattr(os, call, refuse)
    with directory_lock(tmp_path, exclusive=True, kind="run"):
        assert (tmp_path / outputs.LOCK).is_file()


def test_an_existing_lock_keeps_its_permissions(tmp_path):
    lock = tmp_path / outputs.LOCK
    lock.touch()
    lock.chmod(0o600)
    tmp_path.chmod(0o775)
    with directory_lock(tmp_path, exclusive=True, kind="index"):
        pass
    assert stat.S_IMODE(lock.stat().st_mode) == 0o600


@pytest.mark.parametrize("exclusive", [False, True])
def test_a_directory_that_cannot_be_listed_can_be_locked(tmp_path, exclusive):
    tmp_path.chmod(0o300)
    try:
        if os.access(tmp_path, os.R_OK):
            pytest.skip("privileged user bypasses 0300 permissions")
        with directory_lock(tmp_path, exclusive=exclusive, kind="run"):
            with pytest.raises(LockError, match="locked"):
                with directory_lock(tmp_path, exclusive=True, kind="run"):
                    pytest.fail("two writers at once")
    finally:
        tmp_path.chmod(0o755)


@pytest.mark.parametrize(
    "err",
    [errno.EINVAL, errno.ENOTSUP, errno.EOPNOTSUPP, errno.EROFS, errno.EBADF],
)
def test_sync_directory_ignores_portable_unsupported_errnos(tmp_path, monkeypatch, err):
    def unsupported_fsync(fd):
        raise OSError(err, "directory fsync unsupported")

    monkeypatch.setattr(os, "fsync", unsupported_fsync)
    outputs._sync_directory(tmp_path)


def test_index_uses_the_same_reader_writer_contract(tmp_path):
    from rigel.index import IndexLoadError, TranscriptIndex

    with directory_lock(tmp_path, exclusive=True, kind="index"):
        with pytest.raises(IndexLoadError, match="locked") as caught:
            TranscriptIndex.load(tmp_path)
        assert "Rebuild" not in str(caught.value)
    assert (tmp_path / outputs.LOCK).is_file()


def test_publish_syncs_closed_product_before_rename_and_directory_after(tmp_path, monkeypatch):
    path = tmp_path / "product"
    path.write_bytes(b"before")
    events = []

    def sync(fd):
        events.append(
            ("directory" if stat.S_ISDIR(os.fstat(fd).st_mode) else "file", path.read_bytes())
        )

    monkeypatch.setattr(os, "fsync", sync)
    outputs.publish(path, lambda p: p.write_bytes(b"after"))
    assert events == [("file", b"before"), ("directory", b"after")]


def test_publish_sync_failure_preserves_the_previous_generation(tmp_path, monkeypatch):
    def failed(fd):
        raise OSError(errno.EIO, "sync failed")

    path = tmp_path / "product"
    path.write_bytes(b"before")
    monkeypatch.setattr(os, "fsync", failed)
    with pytest.raises(OSError, match="sync failed"):
        outputs.publish(path, lambda p: p.write_bytes(b"after"))
    assert path.read_bytes() == b"before"
    assert list(tmp_path.iterdir()) == [path]


def test_failed_retirement_sync_preserves_certified_products(tmp_path, monkeypatch):
    marker = tmp_path / outputs.SUMMARY
    marker.write_text("{}")
    product = tmp_path / outputs.BEDGRAPH
    product.write_text("old")
    sync = outputs._sync_directory

    def fail_after_retirement(directory):
        if not marker.exists():
            raise OSError(errno.EIO, "retirement sync failed")
        sync(directory)

    monkeypatch.setattr(outputs, "_sync_directory", fail_after_retirement)
    with pytest.raises(OSError, match="retirement sync failed"):
        outputs.begin_run(tmp_path)
    assert not marker.exists()
    assert product.read_text() == "old"


@pytest.mark.parametrize("exclusive", [False, True])
def test_lock_handover_revalidates_cached_absence(tmp_path, monkeypatch, exclusive):
    """On NFS a negative lookup can outlive lock handover, even after stat(directory)."""
    marker = tmp_path / "manifest.json"
    assert not marker.exists()
    publish_pending = False
    real_open, real_flock = os.open, fcntl.flock

    def acquire(fd, operation):
        nonlocal publish_pending
        real_flock(fd, operation)
        # The previous owner published just before handing over the lock.
        publish_pending = True

    def open_file(path, flags, *args, **kwargs):
        fd = real_open(path, flags, *args, **kwargs)
        if path == tmp_path and flags & os.O_DIRECTORY and publish_pending:
            marker.write_text("complete")
        return fd

    monkeypatch.setattr(fcntl, "flock", acquire)
    monkeypatch.setattr(os, "open", open_file)
    with directory_lock(tmp_path, exclusive=exclusive, kind="index"):
        assert marker.read_text() == "complete"


def test_failed_directory_refresh_releases_the_lock(tmp_path, monkeypatch):
    real_open, real_flock = os.open, fcntl.flock
    locked = False

    def acquire(fd, operation):
        nonlocal locked
        real_flock(fd, operation)
        locked = True

    def fail_directory(path, flags, *args, **kwargs):
        if locked and path == tmp_path and flags & os.O_DIRECTORY:
            raise OSError(errno.EIO, "refresh failed")
        return real_open(path, flags, *args, **kwargs)

    (tmp_path / outputs.LOCK).touch()
    with monkeypatch.context() as patch:
        patch.setattr(fcntl, "flock", acquire)
        patch.setattr(os, "open", fail_directory)
        with pytest.raises(LockError, match="refresh failed"):
            with directory_lock(tmp_path, exclusive=True, kind="index"):
                pytest.fail("accepted an unreadable generation")
    with directory_lock(tmp_path, exclusive=True, kind="index"):
        pass
