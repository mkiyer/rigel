"""The instruments that carry their own falsification, run inside the suite.

An instrument's `--self-test` perturbs every one of its own comparators, with no I/O, and requires each to fire. A
self-test nothing invokes goes stale silently, so this file runs every one under `scripts/` in-process on every suite
run, and asserts the count of gates as well as the pass: losing a perturbation fails. In-process, not a subprocess, so
an import error surfaces as itself and the instruments' imports of their sibling helpers are proved to resolve. The
profiler's is the exception: it checks that a 200 MB allocation raises the process's resident size, which a suite that
has freed memory before it cannot promise. Run it in its own process: `python scripts/profiling/profiler.py
--self-test`.
"""

from __future__ import annotations

import importlib
import io
import sys
from contextlib import redirect_stdout
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"

#: ``(the script under scripts/, gates, the line the instrument prints when they all fire)``. Re-derive a count from
#: the instrument's own output rather than adjusting it here: a self-test that silently lost a case reads exactly like
#: one that never had it.
INSTRUMENTS = [
    ("design/calibration_vs_oracle.py", 31, "{n}/{n} self-test gates fired"),
    ("design/ruler_vs_truth.py", 50, "{n}/{n} self-test gates fired"),
    ("design/paired_score.py", 47, "{n}/{n} self-test gates fired"),
    ("design/calibration_oracle.py", 18, "self-test: {n} passed, 0 failed"),
    ("design/rename_identity.py", 45, "{n}/{n} comparator perturbations fire"),
    ("design/preflight.py", 17, "self-test: {n} passed, 0 failed"),
    ("sim/build_test_reference.py", 51, "self-test: {n} passed, 0 failed"),
]


def _instrument(script: str):
    """The instrument at ``scripts/<script>``, imported by name with its own directory first on the path, as it
    runs."""
    path = SCRIPTS / script
    sys.path.insert(0, str(path.parent))
    try:
        return importlib.import_module(path.stem)
    finally:
        sys.path.remove(str(path.parent))


@pytest.mark.parametrize(
    "script,gates,fired", INSTRUMENTS, ids=[Path(i[0]).stem for i in INSTRUMENTS]
)
def test_every_self_test_perturbation_fires(script, gates, fired):
    stem = Path(script).stem
    module = _instrument(script)
    buf = io.StringIO()
    with redirect_stdout(buf):
        rc = module.self_test()
    out = buf.getvalue()
    assert rc == 0, f"{stem} --self-test FAILED:\n{out}"
    assert fired.format(n=gates) in out, (
        f"{stem}'s self-test no longer reports {gates} gates. Re-derive the count from the output "
        f"below and change it here only with a perturbation added or removed on purpose:\n{out}"
    )
    assert "⛔" not in out, f"a {stem} self-test gate did not fire:\n{out}"


def test_profiler_probes_all_resolve():
    """Every dotted target in scripts/profiling/profiler.py:PROBES resolves in rigel."""
    import importlib.util
    import pathlib

    profiler_path = (
        pathlib.Path(__file__).resolve().parents[1] / "scripts" / "profiling" / "profiler.py"
    )
    spec = importlib.util.spec_from_file_location("_gate_profiler_probes", profiler_path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    missing = []
    for _label, mod_name, attr_path in mod.PROBES:
        target = importlib.import_module(mod_name)
        for part in attr_path.split("."):
            if not hasattr(target, part):
                missing.append(f"{mod_name}.{attr_path}")
                break
            target = getattr(target, part)
    assert not missing, f"profiler.py:PROBES targets that no longer resolve: {missing}"
