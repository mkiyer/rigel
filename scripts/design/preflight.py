#!/usr/bin/env python3
"""Can this session run and regenerate everything? One command, one verdict, before anything else.

A broken environment otherwise surfaces hours in, as a wrong number rather than an error. This checks the
toolchain (the `rigel` conda env, the compiled native extension, the `rigel` CLI), both references (the
panel's genome, GTF, index and probes; the test chromosome's YAML and its renders), both panels (scan caches
and oracle caches with every part `panel.py` requires, each keyed against this build and the panel's index by
the cache module's own check, so a stale cache never reads as present; the certified `slot_truth.npz`, keyed on
the scan it was derived from) and that
every `scripts/design/` instrument imports. It changes and measures nothing: every check is a read or an
import, and a failed check prints the command that regenerates the missing or stale artifact. `--full` adds
every instrument's `--self-test`, each in a subprocess: run it after a deposit-rule change, a default flip,
or before a commit that touches many instruments.

Usage::

    python scripts/design/preflight.py            # the fast path: toolchain, data and cache keys, imports
    python scripts/design/preflight.py --full     # + every instrument's --self-test, in parallel
    python scripts/design/preflight.py --self-test
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import os
import shutil
import subprocess
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")

from _shared import ORACLE_BAM, PANELS, RUNS, refuses  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
REFERENCE = RUNS / "suite" / "reference"
SUITE_INDEX, LADDER = PANELS["ladder"]
TESTREF = RUNS / "test_reference"
TESTREF_INDEX, TESTREF_SCENARIOS = PANELS["test"]


class Report:
    """Every check as ``(ok, what, detail, fix)``; a missing thing always names its command."""

    def __init__(self) -> None:
        self.rows: list[tuple[bool, str, str, str]] = []

    def add(self, ok: bool, what: str, detail: str = "", fix: str = "") -> bool:
        self.rows.append((bool(ok), what, detail, fix))
        return bool(ok)

    def print(self, title: str) -> None:
        print(f"\n══ {title}")
        for ok, what, detail, fix in self.rows:
            print(f"   {'✔' if ok else '✘'} {what:<58} {detail}")
            if not ok and fix:
                print(f"       ↳ {fix}")

    @property
    def n_bad(self) -> int:
        return sum(1 for ok, *_ in self.rows if not ok)


def check_toolchain(rep: Report) -> None:
    rep.add(os.environ.get("CONDA_DEFAULT_ENV") == "rigel"
            or "rigel" in sys.prefix,
            "conda env `rigel` is active", sys.prefix,
            'source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate rigel')
    try:
        import rigel  # noqa: F401
        from rigel import native  # noqa: F401
        ok, detail = True, "rigel + native extension import"
    except Exception as exc:  # noqa: BLE001
        ok, detail = False, f"{type(exc).__name__}: {exc}"
    rep.add(ok, "the compiled native extension imports", detail,
            'pip install --no-build-isolation -e ".[dev]"')
    cli = shutil.which("rigel")
    rep.add(bool(cli), "the `rigel` CLI is on PATH", cli or "not found",
            'pip install --no-build-isolation -e ".[dev]"')


def _reference_verdict(root: Path, present: dict[str, bool]) -> tuple[bool, str]:
    """``(ok, detail)`` for required files under *root*: fails naming every missing file."""
    missing = [name for name, ok in present.items() if not ok]
    if missing:
        return False, f"missing {', '.join(missing)} in {root}"
    return True, str(root)


def check_reference(rep: Report) -> None:
    ref_ok, ref_detail = _reference_verdict(
        REFERENCE,
        {name: (REFERENCE / name).is_file() for name in ("genome.fa", "genes.gtf")},
    )
    rep.add(ref_ok, "panel reference genome + GTF",
            ref_detail,
            "scripts/sim/build_suite_reference.py --fasta <source.fa> --gtf <source.gtf> "
            "--refs chr21 chr22 --ercc -o <reference>")
    _, why = _load_index(SUITE_INDEX)
    rep.add(not why, "panel rigel index loads (its format is this build's)", why or str(SUITE_INDEX),
            f"rigel index --fasta {REFERENCE / 'genome.fa'} --gtf {REFERENCE / 'genes.gtf'} "
            f"--collapse-duplicate-transcripts --no-mappability --allow-missing-rrna --no-tsv -o {SUITE_INDEX}, then each panel's "
            "`panel.py simulate` and `panel.py cache`")
    rep.add((REFERENCE / "capture_panel.tsv").is_file(), "panel capture probes", "",
            "python scripts/sim/panel.py build --config scripts/sim/configs/gdna_ladder.yaml")
    # the method-development reference: one hand-edited YAML in the repo, the GTFs / abundances /
    # probe panels rendered beside it, everything else derived
    spec = REPO / "scripts" / "sim" / "test_reference" / "test_chr.yaml"
    gtf = spec.parent / "test_chr.gtf"
    rep.add(spec.is_file(), "test chromosome YAML (the ONE hand-edited file)", str(spec))
    rep.add(test_chromosome_renders_in_sync(spec), "test chromosome renders match the YAML", str(gtf),
            "python scripts/sim/build_test_reference.py")
    rep.add((TESTREF / "test_chr.fa").is_file(), "test chromosome FASTA (DERIVED)", str(TESTREF),
            "python scripts/sim/build_test_reference.py")
    _, why = _load_index(TESTREF_INDEX)
    rep.add(not why, "test chromosome rigel index loads (DERIVED)", why,
            f"rigel index --fasta {TESTREF / 'test_chr.fa'} --gtf {TESTREF / 'test_chr.gtf'} "
            f"--collapse-duplicate-transcripts --no-mappability --no-tsv -o {TESTREF_INDEX}, then each test panel's "
            "`panel.py simulate` and `panel.py cache`")


def _sim_script(name: str):
    """A ``scripts/sim/`` script loaded by path, so a check here reads the rule from the script that
    builds what it checks instead of restating it. Its directory goes on the path, as running it puts it
    there: the sim scripts import their helper modules by name."""
    import importlib.util

    sim = REPO / "scripts" / "sim"
    if str(sim) not in sys.path:
        sys.path.insert(0, str(sim))
    spec = importlib.util.spec_from_file_location(name, sim / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_chromosome_renders_in_sync(spec: Path) -> bool:
    """Do the checked-in renders (GTFs, abundances, probe panels) match what the YAML renders now?
    In-process and read-only — the builder's own `--check`, without a subprocess."""
    if not spec.is_file():
        return False
    module = _sim_script("build_test_reference")
    loaded = module.load_spec(spec)
    return not module.check_spec(loaded) and not module.check_renders(loaded, spec.parent)


def _conditions(root: Path) -> list[str]:
    """The panel's conditions as its manifest names them, never as its caches do: a condition whose cache is missing
    must be reported missing, not dropped from the check."""
    import json

    manifest = root / "manifest.json"
    if not manifest.is_file():
        return []
    return sorted(c["name"] for c in json.loads(manifest.read_text()).get("conditions", []))


def _unexpected_caches(root: Path, conds: list[str]) -> list[tuple[str, str]]:
    """A cache directory the manifest names no condition for: left by another simulation of the panel."""
    d = root / "scan_cache"
    found = sorted(p.name for p in d.iterdir() if p.is_dir()) if d.is_dir() else []
    return [(name, "not a condition of the panel's manifest") for name in found if name not in set(conds)]


def _refusal(check, *args) -> str:
    """Why ``check(*args)`` refuses a cache, as the first sentence of its refusal, or "" when it accepts.

    A refusal is what `build_scan_cache.py` re-scans and the instruments refuse to read: a key that does
    not describe this build and index, a manifest without a key it needs, a file that is not there.
    Anything else escapes, because it is not a stale cache."""
    from _scan_cache import ScanCacheKeyError

    try:
        check(*args)
    except ScanCacheKeyError as exc:
        return str(exc).split(". ")[0]
    except (FileNotFoundError, KeyError) as exc:
        return f"{type(exc).__name__}: {exc}"
    return ""


def _cache_refusal(cache_dir: Path, index, bam: Path | None = None, parent: Path | None = None) -> str:
    """"" when the cache at *cache_dir* is one this build reads against *index*, else why it is not.

    The cache module's own check, from the manifest alone: `_scan_cache.check_scan_cache`, the one
    `build_scan_cache.py` decides a skip by, under the scan settings every instrument reads a cache with. The BAM is
    checked at the current panel location when present, otherwise at the recorded path if available."""
    from rigel.config import BamScanConfig
    from _scan_cache import check_scan_cache

    if not (cache_dir / "payload.npz").is_file():
        return "missing"
    return _refusal(check_scan_cache, cache_dir, index, bam if bam and bam.exists() else None, BamScanConfig(), parent)


def _first_part_refusal(cond_dir: Path, parts, index, bam: Path) -> tuple[str, str]:
    """``(name, why)`` for one condition's oracle cache: its first part that is not valid, or the
    condition with "" when every part is."""
    parent = cond_dir.parent.parent / "scan_cache" / cond_dir.name
    for part in parts:
        why = _cache_refusal(cond_dir / part, index, bam, parent)
        if why:
            return f"{cond_dir.name}/{part}", why
    return cond_dir.name, ""


def cache_verdict(refusals: list[tuple[str, str]]) -> tuple[bool, str]:
    """``(ok, detail)`` over caches given as ``(name, why)``, ``why`` "" for a valid one: how many are
    valid, and the first stale one named with its reason. No cache at all is not a pass."""
    stale = [(name, why) for name, why in refusals if why]
    detail = f"{len(refusals) - len(stale)}/{len(refusals)} valid"
    if stale:
        detail += f"; {stale[0][0]}: {stale[0][1]}"
    return bool(refusals) and not stale, detail


def _load_index(index_dir: Path):
    """``(index, "")``, or ``(None, why)`` when the index is not there or does not load."""
    from rigel.index import IndexLoadError, TranscriptIndex

    if not index_dir.is_dir():
        return None, f"no index at {index_dir}"
    try:
        return TranscriptIndex.load(str(index_dir)), ""
    except (IndexLoadError, ValueError) as exc:
        return None, f"the index does not load: {str(exc).split('. ')[0]}"


def check_panel(rep: Report, root: Path, index_dir: Path, label: str, rebuild: str) -> None:
    """A panel's caches, each keyed to this build and the panel's index as the instruments that read it
    require, so a stale cache never reads as present."""
    conds = _conditions(root)
    if not conds:
        rep.add(False, f"{label}: scan caches", "0 conditions", rebuild)
        return
    recache = rebuild.replace("simulate", "cache")
    oracle = root / "oracle_cache"
    index, why = _load_index(index_dir)
    if index is None:
        for what in ("scan caches", "oracle caches, every part"):
            rep.add(False, f"{label}: {what}", f"{len(conds)} conditions, keys unchecked: {why}",
                    "the index must load first; REFERENCE DATA names the command that builds it")
    else:
        ok, detail = cache_verdict(
            [(c, _cache_refusal(root / "scan_cache" / c, index, root / c / ORACLE_BAM)) for c in conds]
            + _unexpected_caches(root, conds)
        )
        rep.add(ok, f"{label}: scan caches", detail, recache)
        parts = _sim_script("panel").ORACLE_PARTS
        ok, detail = cache_verdict([
            _first_part_refusal(oracle / c, parts, index, root / c / ORACLE_BAM) for c in conds
        ])
        rep.add(ok, f"{label}: oracle caches, every part", detail, recache)
    ok, detail = cache_verdict([(c, _slot_truth_refusal(root, c)) for c in conds])
    rep.add(ok, f"{label}: certified slot_truth", detail, "python scripts/design/calibration_oracle.py")


def _slot_truth_refusal(root: Path, condition: str) -> str:
    """"" when the condition's `slot_truth.npz` was certified on the scan its scan cache holds, else why not: a
    re-scan leaves the table behind until it is re-certified, and every reader refuses it then."""
    from _scan_cache import read_manifest
    from _shared import sibling

    table, manifest = root / "oracle_cache" / condition / "slot_truth.npz", root / "scan_cache" / condition
    if not table.is_file():
        return "missing"
    return _refusal(lambda: sibling("_oracle_arms.py").slot_truth(table.parent, read_manifest(manifest)))


def check_instruments(rep: Report, full: bool) -> None:
    import importlib.util

    design = REPO / "scripts" / "design"
    files = sorted(p for p in design.glob("*.py") if p.name != "__init__.py")
    broken = []
    for path in files:
        name = f"_preflight_{path.stem}"
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        sys.path.insert(0, str(path.parent))
        try:
            spec.loader.exec_module(module)
        except SystemExit:
            pass
        except Exception as exc:  # noqa: BLE001
            broken.append(f"{path.name}: {type(exc).__name__}")
        finally:
            sys.path.remove(str(path.parent))
            sys.modules.pop(name, None)
    rep.add(not broken, "every scripts/design/ instrument imports",
            f"{len(files)} files" + (f"; {broken[:2]}" if broken else ""),
            "an instrument that cannot import cannot be run — repair or delete it")
    if not full:
        rep.add(True, "instrument --self-test sweep",
                "SKIPPED (default; --full runs it)")
        return
    # a narrow outer pool: several instruments parallelise themselves (by arm or by condition), so a wide one
    # would oversubscribe the machine; three lets the quick instruments overlap
    have = [p for p in files if '"--self-test"' in p.read_text()]
    workers = max(1, min(3, (os.cpu_count() or 2) - 1))

    def _run(path):
        r = subprocess.run([sys.executable, str(path), "--self-test"], capture_output=True,
                           text=True, cwd=str(REPO))
        return path.name, r.returncode

    with cf.ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(_run, have))
    failed = sorted(name for name, code in results if code != 0)
    rep.add(not failed, "every instrument's --self-test passes",
            f"{len(have) - len(failed)}/{len(have)}" + (f"; {failed}" if failed else ""),
            "run the named instrument's --self-test and read its output")


def self_test() -> int:
    """The reporter and the cache verdict perturbed, with no I/O: a preflight that cannot report a
    failure is decoration."""
    ok = fail = 0

    def check(name, cond):
        nonlocal ok, fail
        if cond:
            ok += 1
        else:
            fail += 1
            print(f"   ⛔ {name}")

    r = Report()
    check("a passing check counts as good", r.add(True, "x") is True and r.n_bad == 0)
    check("a failing check is counted", r.add(False, "y", "d", "fix me") is False and r.n_bad == 1)
    check("a second failure accumulates", r.add(False, "z") is False and r.n_bad == 2)
    check("truthiness is normalised to bool", r.add([], "empty") is False)

    import io
    import contextlib

    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        r.print("T")
    out = buf.getvalue()
    check("a failure prints its fix", "fix me" in out)
    check("a pass does not print a fix line", out.count("↳") == 1)
    check("both marks are rendered", "✔" in out and "✘" in out)

    # the cache rows: a stale cache is counted and the first one named with the reason the cache module
    # gave; an error that is not a refusal is not turned into a verdict
    from _scan_cache import ScanCacheKeyError

    check("every cache valid passes", cache_verdict([("a", ""), ("b", "")]) == (True, "2/2 valid"))
    check("a stale cache fails the row, counted, the FIRST named with its reason",
          cache_verdict([("a", ""), ("b", "moved"), ("c", "gone")]) == (False, "1/3 valid; b: moved"))
    check("no cache at all is not a pass", cache_verdict([])[0] is False)

    def refuse():
        raise ScanCacheKeyError("cache reach digest a != index reach digest b. The reaches moved. Re-scan.")

    def broken():
        raise ValueError("not a stale cache")

    check("a refusal reads as its first sentence",
          _refusal(refuse) == "cache reach digest a != index reach digest b")
    check("an accepted cache has no refusal", _refusal(lambda: None) == "")
    check("a manifest without a key is a refusal",
          _refusal(lambda: {}["reach_digest"]) == "KeyError: 'reach_digest'")
    check("an error that is not a refusal escapes", refuses(_refusal, broken, exc=ValueError))
    check("reference verdict passes when both genome.fa and genes.gtf exist",
          _reference_verdict(Path("/r"), {"genome.fa": True, "genes.gtf": True}) == (True, "/r"))
    check("reference verdict fails when genes.gtf is missing",
          _reference_verdict(Path("/r"), {"genome.fa": True, "genes.gtf": False})
          == (False, "missing genes.gtf in /r"))
    check("reference verdict fails when genome.fa is missing",
          _reference_verdict(Path("/r"), {"genome.fa": False, "genes.gtf": True})
          == (False, "missing genome.fa in /r"))
    print(f"\n   self-test: {ok} passed, {fail} failed")
    return 1 if fail else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", action="store_true",
                    help="also run every instrument's --self-test, in parallel")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        return self_test()

    tool, ref, panel, testref, inst = Report(), Report(), Report(), Report(), Report()
    check_toolchain(tool)
    check_reference(ref)
    check_panel(panel, LADDER, SUITE_INDEX, "panel (16 conditions)",
                "python scripts/sim/panel.py simulate --config scripts/sim/configs/gdna_ladder.yaml --jobs 16")
    check_panel(testref, TESTREF_SCENARIOS, TESTREF_INDEX, "test chromosome",
                "python scripts/sim/panel.py simulate --config scripts/sim/configs/test_reference.yaml")
    check_instruments(inst, args.full)

    tool.print("TOOLCHAIN")
    ref.print("REFERENCE DATA")
    panel.print("THE PANEL — the benchmark")
    testref.print("THE TEST CHROMOSOME — where the policy is developed")
    inst.print("INSTRUMENTS")

    bad = sum(r.n_bad for r in (tool, ref, panel, testref, inst))
    print()
    if bad:
        print(f"⛔ {bad} check(s) failed. Each one above names the command that regenerates it.")
        print("   ⚠ A missing or stale DERIVED artifact is not damage — it is a command you have not run yet.")
    else:
        print("⭐ everything present and working: the toolchain, the references, both panels and every "
              "instrument.")
    print("\n⚠ This checks PRESENCE, the caches' KEYS and IMPORTABILITY. It does not run the suite — do "
          "that too:")
    print("   python -m pytest tests/ -q   (ANY failure is a regression; the baseline count lives in CLAUDE.md)")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
