"""What resources did one foreground command use inside a Linux CPU allocation?

Run once per command, with a separate JSON report outside the private work
directory. Output and error streams go directly to the caller. Commands
must wait for their descendants. Do not put secrets in arguments.
"""

from __future__ import annotations

import argparse
import json
import os
import signal
import socket
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from contextlib import suppress
from datetime import UTC, datetime
from pathlib import Path
from threading import Event

INTERVAL = 0.2  # seconds between samples, excluding the cost of walking the tree


def tree_bytes(root: Path) -> int:
    """Count regular files reachable without following links, once per directory entry."""
    total = 0
    try:
        with os.scandir(root) as entries:
            for entry in entries:
                try:
                    if entry.is_dir(follow_symlinks=False):
                        total += tree_bytes(Path(entry.path))
                    elif entry.is_file(follow_symlinks=False):
                        total += entry.stat(follow_symlinks=False).st_size
                except FileNotFoundError:
                    # The child can remove its own intermediates between directory reads.
                    continue
    except FileNotFoundError:
        pass
    return total


def process_tree(root: int, allowed: set[int]) -> tuple[int, int, int, bool]:
    """Resident pages, process and thread counts, and any excess CPU affinity."""
    seen: set[int] = set()
    pending = [root]
    pages = threads = 0
    widened = False
    while pending:
        pid = pending.pop()
        if pid in seen:
            continue
        seen.add(pid)
        proc = Path("/proc") / str(pid)
        try:
            stats = (proc / "statm").read_text().split()
            if len(stats) >= 2:
                pages += int(stats[1])
            for task in (proc / "task").iterdir():
                try:
                    # A disappearing task can be listed as 0. Passing 0 to
                    # sched_getaffinity would sample our own observer thread.
                    tid = int(task.name)
                    if tid == 0:
                        continue
                    widened |= not os.sched_getaffinity(tid) <= allowed
                    threads += 1
                    pending.extend(map(int, (task / "children").read_text().split()))
                except (FileNotFoundError, ProcessLookupError):
                    continue
        except (FileNotFoundError, ProcessLookupError):
            continue
    return pages, len(seen), threads, widened


def sample(pid: int, allowed: set[int], directory: Path | None, done: Event) -> dict:
    """Capture peaks. Short-lived children can fall entirely between samples."""
    rss = processes = threads = size = samples = 0
    widened = False
    while True:
        pages, procs, count, escaped = process_tree(pid, allowed)
        widened |= escaped
        rss = max(rss, pages)
        processes = max(processes, procs)
        threads = max(threads, count)
        if directory is not None:
            size = max(size, tree_bytes(directory))
        samples += 1
        if done.wait(INTERVAL):
            break
    final = tree_bytes(directory) if directory is not None else None
    return {
        "sample_interval_s": INTERVAL,
        "samples": samples,
        "affinity_widened": widened,
        "sampled_peak_processes": processes,
        "sampled_peak_threads": threads,
        "sampled_peak_tree_rss_bytes": rss * os.sysconf("SC_PAGE_SIZE"),
        "sampled_peak_tree_bytes": max(size, final) if final is not None else None,
        "final_tree_bytes": final,
    }


def measure(command: list[str], cpus: set[int], directory: Path | None) -> dict:
    """Sample separately from the kernel timer. Leave the observer spare CPUs if possible."""
    available = os.sched_getaffinity(0)
    if not cpus or not cpus <= available:
        raise ValueError("Requested CPUs must belong to this allocation")
    done = Event()
    child = None
    started = datetime.now(UTC)
    try:
        # Only this thread changes affinity. Its new child inherits the restriction.
        os.sched_setaffinity(0, cpus)
        before = time.perf_counter()
        child = subprocess.Popen(command, start_new_session=True)
        os.sched_setaffinity(0, available - cpus or cpus)
        with ThreadPoolExecutor(max_workers=1) as pool:
            try:
                watch = pool.submit(sample, child.pid, cpus, directory, done)
                # Retain ownership of the PID until the observer stops walking /proc.
                os.waitid(os.P_PID, child.pid, os.WEXITED | os.WNOWAIT)
                elapsed = time.perf_counter() - before
            finally:
                done.set()
        _, status, usage = os.wait4(child.pid, 0)
        child.returncode = os.waitstatus_to_exitcode(status)
    finally:
        if child is not None and child.returncode is None:
            # The command runs in a private group. Include its pipeline on interruption.
            with suppress(ProcessLookupError):
                os.killpg(child.pid, signal.SIGKILL)
            child.wait()
        os.sched_setaffinity(0, available)
    return {
        "host": socket.gethostname(),
        "started_utc": started.isoformat(),
        "command": command,
        "allocated_cpus": sorted(available),
        "cpus": sorted(cpus),
        "returncode": child.returncode,
        "wall_s": elapsed,
        "user_s": usage.ru_utime,
        "system_s": usage.ru_stime,
        "max_rss_kib": usage.ru_maxrss,
        "input_blocks": usage.ru_inblock,
        "output_blocks": usage.ru_oublock,
        **watch.result(),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpus", type=int, required=True, help="Logical CPUs from this allocation")
    parser.add_argument("--report", type=Path, required=True, help="New JSON file")
    parser.add_argument("--work-tree", type=Path, help="Sample logical file bytes in this directory")
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command
    if command[:1] == ["--"]:
        command = command[1:]
    if not command:
        parser.error("Provide a command after --")
    if not Path("/proc/self/task").is_dir() or not hasattr(os, "sched_getaffinity"):
        parser.error("Measurement requires Linux /proc and CPU affinity support")
    available = sorted(os.sched_getaffinity(0))
    if not 1 <= args.cpus <= len(available):
        parser.error(f"Requested {args.cpus} CPUs, available {len(available)}")
    if args.work_tree is not None:
        if args.work_tree.is_symlink() or not args.work_tree.is_dir():
            parser.error("Provide a private work directory without a symlink at its root")
        if args.report.resolve().is_relative_to(args.work_tree.resolve()):
            parser.error("Write the report outside the work tree")

    # Reserve the name before starting an expensive job. A launch or observation
    # failure must never look like a successful measurement.
    try:
        with args.report.open("x") as stream:
            result = measure(command, set(available[: args.cpus]), args.work_tree)
            json.dump(result, stream, indent=2, allow_nan=False)
            stream.write("\n")
    except OSError as exc:
        parser.exit(1, f"Measurement failed: {exc}\n")
    code = result["returncode"]
    if code:
        return code if code > 0 else 128 - code
    if result["affinity_widened"]:
        parser.exit(1, "A task widened its allowed CPU set during measurement\n")
    return 0


def interrupt(signum: int, _frame) -> None:
    """Unwind the foreground group on cancellation by a batch scheduler."""
    raise SystemExit(128 + signum)


if __name__ == "__main__":
    for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, interrupt)
    raise SystemExit(main())
