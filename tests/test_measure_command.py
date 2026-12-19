"""Resource reports must preserve command results, limits and failures."""

from __future__ import annotations

import json
import os
import runpy
import select
import signal
import subprocess
import sys
from pathlib import Path

import pytest

DRIVER = Path(__file__).resolve().parents[1] / "scripts" / "profiling" / "measure_command.py"
pytestmark = pytest.mark.skipif(
    not sys.platform.startswith("linux") or not Path("/proc/self/task").is_dir(),
    reason="requires Linux /proc and CPU affinity",
)


def _driver(report, *options, cpus=1):
    return [
        sys.executable,
        str(DRIVER),
        "--cpus",
        str(cpus),
        "--report",
        str(report),
        *map(str, options),
        "--",
    ]


def _run(report, command, *options, cpus=1):
    return subprocess.run(
        [*_driver(report, *options, cpus=cpus), *command],
        capture_output=True,
        timeout=15,
        text=True,
    )


def test_argv_tree_and_cpu_limits(tmp_path):
    work = tmp_path / "trials"
    work.mkdir()
    (work / "nested").mkdir()
    other = tmp_path / "other"
    other.write_bytes(b"outside")
    (work / "link").symlink_to(other)
    (work / "loop").symlink_to(work, target_is_directory=True)
    report = tmp_path / "run.json"
    command = [
        sys.executable,
        "-c",
        """
import json
import os
from pathlib import Path
import sys

Path(sys.argv[1]).write_bytes(b'abc')
print(json.dumps([sorted(os.sched_getaffinity(0)), sys.argv[2]]))
print("log", file=sys.stderr)
""",
        str(work / "nested" / "output"),
        "argument with spaces $HOME *",
    ]
    before = sorted(os.sched_getaffinity(0))
    run = _run(report, command, "--work-tree", work)
    assert run.returncode == 0, run.stderr
    assert json.loads(run.stdout) == [before[:1], command[-1]]
    assert run.stderr == "log\n"
    result = json.loads(report.read_bytes())
    assert result["cpus"] == before[:1]
    assert result["allocated_cpus"] == before
    assert result["command"] == command
    assert result["returncode"] == 0
    assert result["samples"] > 0
    assert result["affinity_widened"] is False
    assert result["max_rss_kib"] > 0
    assert result["user_s"] >= 0 and result["system_s"] >= 0 and result["wall_s"] > 0
    assert result["sampled_peak_tree_bytes"] == result["final_tree_bytes"] == 3


@pytest.mark.parametrize(
    ("code", "status", "exit_status"),
    [("raise SystemExit(23)", 23, 23), ("import os\nos.kill(os.getpid(),15)", -15, 143)],
)
def test_command_failure_is_measured(tmp_path, code, status, exit_status):
    report = tmp_path / "failed.json"
    run = _run(report, [sys.executable, "-c", code])
    assert run.returncode == exit_status
    result = json.loads(report.read_bytes())
    assert result["returncode"] == status
    assert result["final_tree_bytes"] is None and result["sampled_peak_tree_bytes"] is None


def test_live_tree_includes_child_and_checks_affinity():
    sample = runpy.run_path(str(DRIVER))["process_tree"]
    # A pipe, rather than a sleep, keeps the child present for both samples.
    with subprocess.Popen(
        [sys.executable, "-c", "input()"], stdin=subprocess.PIPE, text=True
    ) as child:
        try:
            allowed = os.sched_getaffinity(0)
            pages, count, threads, _ = sample(os.getpid(), allowed)
            assert pages > 0 and count >= 2 and threads >= 2
            assert sample(child.pid, allowed)[3] is False
            assert sample(child.pid, set())[3] is True
        finally:
            child.communicate("\n", timeout=10)


def test_transient_task_zero_never_samples_observer(monkeypatch):
    sample = runpy.run_path(str(DRIVER))["process_tree"]
    pid = os.getpid()
    tasks = Path("/proc", str(pid), "task")
    iterdir = Path.iterdir
    affinity = os.sched_getaffinity
    allowed = affinity(0)

    def with_departing_thread(path):
        if path == tasks:
            yield path / "0"
        yield from iterdir(path)

    def require_measured_task(tid):
        assert tid > 0, "TID 0 would measure the observer itself"
        return affinity(tid)

    monkeypatch.setattr(Path, "iterdir", with_departing_thread)
    monkeypatch.setattr(os, "sched_getaffinity", require_measured_task)
    assert sample(pid, allowed)[2] > 0
    assert sample(pid, set())[3] is True


def test_invalid_inputs_fail_before_command(tmp_path):
    report = tmp_path / "run.json"
    marker = tmp_path / "started"
    command = [
        sys.executable,
        "-c",
        "import sys\nfrom pathlib import Path\nPath(sys.argv[1]).touch()",
        str(marker),
    ]
    for count in (0, len(os.sched_getaffinity(0)) + 1):
        assert _run(report, command, cpus=count).returncode == 2
    assert _run(report, []).returncode == 2
    assert _run(report, command, "--work-tree", tmp_path).returncode == 2
    assert _run(report, command, "--work-tree", tmp_path / "missing").returncode == 2
    link = tmp_path / "dir"
    link.symlink_to(tmp_path, target_is_directory=True)
    assert _run(report, command, "--work-tree", link).returncode == 2
    assert not report.exists()
    report.write_bytes(b"previous")
    assert _run(report, command).returncode != 0
    assert report.read_bytes() == b"previous" and not marker.exists()


def test_launch_failure_restores_observer_affinity(tmp_path):
    driver = runpy.run_path(str(DRIVER))
    original = os.sched_getaffinity(0)
    with pytest.raises(ValueError, match="allocation"):
        driver["measure"]([sys.executable], {max(original) + 1}, None)
    with pytest.raises(FileNotFoundError):
        driver["measure"]([str(tmp_path / "absent")], {min(original)}, None)
    assert os.sched_getaffinity(0) == original


def test_termination_reaps_command(tmp_path):
    report = tmp_path / "interrupted.json"
    sleeper = "import os, time\nprint(os.getpid(), flush=True)\ntime.sleep(30)"
    with subprocess.Popen(
        [*_driver(report), sys.executable, "-c", sleeper], stdout=subprocess.PIPE, text=True
    ) as driver:
        try:
            assert select.select([driver.stdout], [], [], 10)[0]
            pid = int(driver.stdout.readline())
            driver.terminate()
            assert driver.wait(timeout=10) == 128 + signal.SIGTERM
            assert not Path("/proc", str(pid)).exists()
            assert not report.read_bytes()
        finally:
            if driver.poll() is None:
                driver.kill()
