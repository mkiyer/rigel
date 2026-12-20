"""Exercise Rigel's locks and interrupted publication on two Slurm nodes.

Run once in a two-node allocation. Pass existing, shared parent directories.
Each test runs in a fresh private subdirectory. The only process killed is a
child that stops itself while holding its own writer lock.
"""

from __future__ import annotations

import argparse
import os
import signal
import socket
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from rigel import outputs
from rigel._locking import LockError, directory_lock


class Rendezvous:
    """Each peer appends to one file. Keep earlier steps visible to a slower reader."""

    def __init__(self, work: Path, rank: int, host: str):
        self.mine = work / str(rank)
        self.other = work / str(1 - rank)
        self.host = host
        self.step = 0

    def meet(self, label: str) -> None:
        with self.mine.open("a") as out:
            print(self.host, label, file=out)
            out.flush()
            os.fsync(out.fileno())
        deadline = time.monotonic() + 60
        while time.monotonic() < deadline:
            rows = self.other.read_text().splitlines(keepends=True)
            if len(rows) > self.step and rows[self.step].endswith("\n"):
                host, stage = rows[self.step].split()
                if host == self.host or stage != label:
                    raise RuntimeError(f"Expected another host at {label}, got {host} at {stage}")
                self.step += 1
                return
            time.sleep(0.05)
        raise TimeoutError(f"{self.host} waited for {self.other} at {label}")


def _expect_busy(lock) -> None:
    start = time.monotonic()
    try:
        with lock:
            raise RuntimeError("Granted a conflicting lock")
    except LockError as exc:
        if "already locked" not in str(exc):
            raise
    if time.monotonic() - start >= 5:
        raise TimeoutError("Conflicting lock took at least five seconds to fail")


def _check_locks(probe: Path, rank: int, sync: Rendezvous, kind: str) -> None:
    def lock(exclusive: bool):
        if kind == "index":
            return directory_lock(probe, exclusive=exclusive, kind=kind)
        return outputs.exclusive_lock(probe) if exclusive else outputs.shared_lock(probe)

    if rank == 0:
        with lock(True), ThreadPoolExecutor(max_workers=1) as pool:
            pool.submit(_expect_busy, lock(True)).result(timeout=10)
            sync.meet(f"{kind}-writer")
            sync.meet(f"{kind}-rejected")
    else:
        sync.meet(f"{kind}-writer")
        _expect_busy(lock(True))
        _expect_busy(lock(False))
        sync.meet(f"{kind}-rejected")
    sync.meet(f"{kind}-released")
    with lock(False):
        sync.meet(f"{kind}-readers")
        _expect_busy(lock(True))
        sync.meet(f"{kind}-both")
    sync.meet(f"{kind}-closed")
    if rank == 1:
        with lock(True):
            pass
    sync.meet(f"{kind}-handover")


_CRASH = """
import os, signal, sys
from pathlib import Path
from rigel import outputs

def interrupt(path):
    if path.stat().st_nlink != 2:
        raise RuntimeError("Recovery requires a hard link to the staging file")
    os.kill(os.getpid(), signal.SIGKILL)

root = Path(sys.argv[1])
with outputs.exclusive_lock(root):
    outputs.publish(root / outputs.SUMMARY, interrupt)
"""


def _peer(work: Path, rank: int, host: str) -> None:
    if not work.name.startswith(".rigel-probe-") or work.is_symlink():
        raise ValueError(f"Expected a private probe workspace, got {work}")
    if rank not in (0, 1):
        raise ValueError("Expected two Slurm tasks")
    sync = Rendezvous(work, rank, host)
    probe = work / "probe"
    if probe.is_symlink() or any(probe.iterdir()):
        raise ValueError(f"Expected an empty probe directory in {work}")
    sync.meet("ready")
    for kind in ("index", "run"):
        _check_locks(probe, rank, sync, kind)

    if rank == 0:
        child = subprocess.run([sys.executable, "-B", "-c", _CRASH, probe], timeout=30)
        if child.returncode != -signal.SIGKILL:
            raise RuntimeError(f"Writer exited with status {child.returncode}")
    sync.meet("interrupted")
    if rank == 1:
        with outputs.exclusive_lock(probe):
            if len(list(probe.glob(".rigel-stage-*"))) != 1:
                raise RuntimeError("Missing staging link after the interruption")
            outputs.begin_run(probe)
            if set(probe.iterdir()) != {probe / outputs.LOCK}:
                raise RuntimeError("Incomplete recovery on the second node")
    sync.meet("recovered")
    print(f"{host} verified locking and recovery under {work.parent}", flush=True)


def check(parent: Path) -> None:
    with tempfile.TemporaryDirectory(dir=parent.resolve(strict=True), prefix=".rigel-probe-") as d:
        work = Path(d)
        # Pre-create the rendezvous files to avoid cached negative lookups on NFS.
        (work / "0").touch()
        (work / "1").touch()
        (work / "probe").mkdir()
        subprocess.run(
            [
                "srun",
                "--nodes=2",
                "--ntasks=2",
                "--ntasks-per-node=1",
                "--cpus-per-task=1",
                "--kill-on-bad-exit=1",
                sys.executable,
                "-B",
                Path(__file__).resolve(),
                "--peer",
                work,
            ],
            check=True,
            timeout=300,
        )
        for rank in (0, 1):
            if not (work / str(rank)).read_text().endswith(" recovered\n"):
                raise RuntimeError(f"Task {rank} did not finish the probe")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path, nargs="+")
    parser.add_argument("--peer", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if not os.environ.get("SLURM_JOB_ID"):
        parser.error("Run in a two-node Slurm allocation")
    if args.peer:
        (work,) = args.parent
        _peer(work, int(os.environ["SLURM_PROCID"]), socket.gethostname())
    else:
        for directory in args.parent:
            check(directory)


if __name__ == "__main__":
    main()
