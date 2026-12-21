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


def test_shared_readonly_index_with_unreadable_lock_allows_load(tmp_path):
    """A shared non-writable index whose .rigel.lock is mode 0600 (unreadable to another user)
    falls back cleanly for readers while still refusing writers and invalid symlink locks."""
    from _index_builder import MINI_GTF, write_fasta

    from rigel.index import TranscriptIndex

    fasta = write_fasta(tmp_path / "genome.fa", {"chr1": 2000})
    gtf = tmp_path / "genes.gtf"
    gtf.write_text(MINI_GTF)
    idx_dir = tmp_path / "idx"
    TranscriptIndex.build(fasta, gtf, idx_dir, write_tsv=False)
    lock_file = idx_dir / outputs.LOCK
    assert lock_file.is_file()
    try:
        lock_file.chmod(0o000)
        idx_dir.chmod(0o555)
        if os.access(idx_dir, os.W_OK) or os.access(lock_file, os.R_OK):
            pytest.skip("privileged user bypasses 0555/0000 permissions")
        loaded = TranscriptIndex.load(idx_dir)
        assert loaded.num_transcripts == 5
        with pytest.raises(LockError):
            with directory_lock(idx_dir, exclusive=True, kind="index"):
                pytest.fail("exclusive writer should not bypass unreadable lock")
    finally:
        idx_dir.chmod(0o755)
        if lock_file.exists():
            lock_file.chmod(0o644)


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
