"""Storage probe coordination on a local filesystem. The release check uses two real hosts."""

import os
from pathlib import Path
import subprocess
import sys

import pytest

import check_shared_storage as probe


def test_peer_rejects_unrelated_and_nonempty_directories(tmp_path):
    with pytest.raises(ValueError, match="private probe"):
        probe._peer(tmp_path, 1, "node")
    workspace = tmp_path / ".rigel-probe-test"
    target = workspace / "probe" / "summary.json"
    target.parent.mkdir(parents=True)
    target.write_text("user data")
    with pytest.raises(ValueError, match="empty probe"):
        probe._peer(workspace, 1, "node")
    assert target.read_text() == "user data"


@pytest.mark.parametrize("line", ["here ready\n", "there wrong\n"])
def test_peer_rejects_same_host_or_out_of_step(tmp_path, line):
    (tmp_path / "1").write_text(line)
    with pytest.raises(RuntimeError, match="another host"):
        probe.Rendezvous(tmp_path, 0, "here").meet("ready")


def test_empty_job_step_cannot_pass(monkeypatch, tmp_path):
    monkeypatch.setattr(probe.subprocess, "run", lambda *a, **kw: None)
    with pytest.raises(RuntimeError, match="did not finish"):
        probe.check(tmp_path)
    assert not list(tmp_path.iterdir())


def test_local_lock_and_interruption_round_trip(monkeypatch, tmp_path):
    # Slurm supplies the rank and separate hosts in the real check. Exercise the
    # identical probe in fresh interpreters, with the same package as this suite.
    run = subprocess.run

    def two_processes(command, **kwargs):
        assert command[0] == "srun"
        work = command[-1]
        assert str(work.parent) == str(tmp_path.resolve())
        script = Path(probe.__file__).resolve()
        env = os.environ.copy()
        env["PYTHONPATH"] = os.pathsep.join(
            (str(script.parent), str(Path(probe.outputs.__file__).resolve().parents[1]))
        )
        code = (
            "import check_shared_storage as p, sys;"
            "p._peer(p.Path(sys.argv[1]), int(sys.argv[2]), 'node' + sys.argv[2])"
        )
        with subprocess.Popen([sys.executable, "-B", "-c", code, work, "0"], env=env) as proc:
            try:
                run([sys.executable, "-B", "-c", code, work, "1"], env=env, check=True, timeout=45)
                assert proc.wait(timeout=15) == 0
            finally:
                if proc.poll() is None:
                    proc.kill()

    monkeypatch.setattr(probe.subprocess, "run", two_processes)
    probe.check(tmp_path)
    assert not list(tmp_path.iterdir())
