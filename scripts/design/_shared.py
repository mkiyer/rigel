"""Helpers shared by the instruments under ``scripts/design/``; a helper module, not an instrument.

An instrument runs as ``python scripts/design/<name>.py``, so ``scripts/design/`` is not a package and a
sibling cannot be imported by name: ``sibling("_oracle_arms.py")`` loads the file beside this one once and
shares the module. The module also holds the data root and the panels' paths, a panel's conditions and its
oracle cache, ``set_field`` (the one ``SECTION.FIELD=VALUE`` parser behind every ``--set``), the option
that feeds it and the refusal of one the run would never read (``refuse_unconsumed``), the stamp a row carries
(``config_overrides``, ``code_revision``), the override fields, the strata and the release scope, the pool
ledger, ``read_tsv`` (the one reader of a table that names transcripts or genes), the subprocess sharder behind
every ``--jobs`` and the self-tests' refusal check.

Usage::

    from _shared import sibling
    OA = sibling("_oracle_arms.py")
"""

from __future__ import annotations

import dataclasses
import importlib.util
import json
import os
import re
import subprocess
import sys
import tempfile
import typing
from pathlib import Path

DESIGN = Path(__file__).resolve().parent


#: The data root every script reads by default — ``$RIGEL_RUNS``, else ``Downloads/rigel_runs`` in the home
#: directory — and the panel and its index under it: one spelling, here, for every script. The sim configs
#: name their paths under ``$RIGEL_RUNS``, so a script that reads a config exports this first.
RUNS = Path(os.environ.get("RIGEL_RUNS") or Path.home() / "Downloads" / "rigel_runs").expanduser()
DEFAULT_SUITE = RUNS / "suite" / "ladder"
DEFAULT_INDEX = RUNS / "suite" / "rigel_index"

#: Where an instrument's scratch work goes by default (split BAMs, shards): ``$RIGEL_SCRATCH``, else ``/tmp``.
SCRATCH = Path(os.environ.get("RIGEL_SCRATCH", "/tmp"))

#: the substrates, each: (index dir, the panel dir holding `scan_cache/` and `oracle_cache/`)
PANELS = {
    "test": (RUNS / "test_reference" / "idx", RUNS / "test_reference" / "scenarios"),
    # the same chromosome under the two other probe designs (junction-only and sparse probes)
    "test_junction": (RUNS / "test_reference" / "idx", RUNS / "test_reference" / "scenarios_probes_junction"),
    "test_sparse": (RUNS / "test_reference" / "idx", RUNS / "test_reference" / "scenarios_probes_sparse"),
    "ladder": (DEFAULT_INDEX, DEFAULT_SUITE),
}

#: The simulator's own alignments, every read placed where it was drawn: a condition directory is one that
#: holds this BAM, and it is the input every instrument reads by default.
ORACLE_BAM = "sim_oracle.bam"


def panel_conditions(suite: Path, names=None) -> list[str]:
    """``names`` when any are given, else every condition under ``suite``: each directory holding
    :data:`ORACLE_BAM`, sorted."""
    if names:
        return list(names)
    return sorted(p.name for p in Path(suite).iterdir() if (p / ORACLE_BAM).is_file())


def oracle_cache_dir(suite: Path, given: Path | None = None) -> Path | None:
    """``given``, else ``<suite>/oracle_cache`` when that directory exists, else ``None``."""
    if given is None and (Path(suite) / "oracle_cache").is_dir():
        return Path(suite) / "oracle_cache"
    return given


#: The mass arrays ``OracleTruth.override_masses`` replaces. Named here so the ``noop`` gate can re-inject
#: exactly this set from the shipped result and demand byte-identity: an override of a field nothing reads
#: would never run.
OVERRIDE_FIELDS = (
    "count_gdna_region",
    "count_rna_region",
    "count_gdna_boundary",
    "count_rna_boundary",
    "count_rna_spliced_boundary",
    "count_rna_sj",
)


def check_override_fields(override: dict) -> None:
    """Refuse an ``override_masses`` result that does not write exactly :data:`OVERRIDE_FIELDS`, so the
    oracle arm differs from the shipped one in the deconvolution alone and the ``noop`` gate tests the set
    the arm replaces."""
    missing = set(OVERRIDE_FIELDS) - set(override)
    extra = set(override) - set(OVERRIDE_FIELDS)
    if missing or extra:
        raise RuntimeError(
            f"override_masses no longer writes OVERRIDE_FIELDS: missing={sorted(missing)} "
            f"extra={sorted(extra)}."
        )


#: The strand axis's two halves, keyed by the strand specificity a condition name spells (``_ss_0.50_``). A
#: library between them is in neither half: the test panel's ss 0.70 rows are a stratum of their own, never
#: pooled into a half whose bar they would move.
STRAND_HALVES = {"0.50": "unstranded", "0.99": "stranded"}

#: The four strata of the two halves, in report order. ``strata`` appends any other a panel carries.
STRATA = (
    ("stranded", "capture OFF"),
    ("stranded", "capture ON"),
    ("unstranded", "capture OFF"),
    ("unstranded", "capture ON"),
)

#: The stratum reported on every benchmark but outside the release scope; the other three of
#: :data:`STRATA` are in scope.
DEFERRED = ("unstranded", "capture ON")


def strandedness(cond: str) -> str:
    """``unstranded`` (ss 0.50), ``stranded`` (ss 0.99), or ``ss <value>`` for any other specificity,
    which is reported apart. A name that spells no specificity raises rather than landing in a half."""
    token = re.search(r"_ss_(\d+\.\d+)(?:_|$)", cond)
    if token is None:
        raise ValueError(f"{cond!r} names no strand specificity (`_ss_<value>_`)")
    return STRAND_HALVES.get(token.group(1), f"ss {token.group(1)}")


def stratum(cond: str) -> tuple[str, str]:
    """Keep named probe designs and unspecified capture apart from the two release settings."""
    label = capture_label(cond)
    name = {"on": "ON", "off": "OFF", "": "unspecified"}.get(label, f"panel {label}")
    return (strandedness(cond), f"capture {name}")


def strata(conds) -> list[tuple[str, str]]:
    """:data:`STRATA`, then every other stratum among ``conds``, sorted: the list a per-stratum report
    iterates, so a condition apart from both halves is printed on its own row rather than dropped."""
    return [*STRATA, *sorted({stratum(c) for c in conds} - set(STRATA))]


def scope(st) -> str:
    """A stratum's release scope: ``DEFERRED`` for :data:`DEFERRED`, ``IN SCOPE`` for the rest of
    :data:`STRATA`, and ``APART`` for a stratum in neither strand half."""
    st = tuple(st)
    if st == DEFERRED:
        return "DEFERRED"
    return "IN SCOPE" if st in STRATA else "APART"


def is_zero_gdna(cond: str) -> bool:
    """``g00``, the zero-gDNA control. Truth is exactly 0, so every gDNA fragment in the prior there is a
    false positive with nothing to cancel it, and a relative change is unbounded. Read per condition."""
    return "_g00_" in cond


def stratum_selections(conds, label=" x ".join) -> list[tuple[str, typing.Callable[[str], bool]]]:
    """``(label(stratum), predicate)`` for every stratum among ``conds`` (:func:`strata`), the predicate
    selecting its conditions with the zero-gDNA control excluded: the rows a per-stratum table prints."""
    return [
        (label(st), lambda c, st=st: stratum(c) == st and not is_zero_gdna(c))
        for st in strata(conds)
    ]


def pool_ledger(condition_dir: Path) -> dict:
    """The simulator's starting fragment count per origin pool (``gdna``, ``annotated``, ``nascent``).

    ``calibrate`` estimates gDNA and RNA only, so its RNA estimate is scored against ``annotated + nascent``; the
    split between annotated and nascent RNA is the EM's, scored in ``quant_accuracy.py``'s pool table. Read
    from ``truth_summary.json``, never from the condition name; a missing pool reads 0, a missing file raises.
    """
    summary = json.loads((Path(condition_dir) / "truth_summary.json").read_text())
    counts = summary["origin_counts"]
    return {k: float(counts.get(k, 0.0)) for k in ("gdna", "annotated", "nascent")}


def read_tsv(path, identifiers: typing.Iterable[str], **options):
    """A tab-separated table whose ``identifiers``, the columns that name a transcript or a gene, are the text the file
    holds; ``options`` go to ``pandas.read_csv``. By itself pandas takes a gene named NA, nan or null for a missing value,
    which a join or a grouping then drops with all its fragments, and one named 007 for the number 7. Here an empty field
    alone is missing, and no identifier may be."""
    import pandas as pd

    text = dict.fromkeys(identifiers, str)
    table = pd.read_csv(path, sep="\t", dtype=text, keep_default_na=False, na_values=[""], **options)
    for column in text.keys() & table.columns:
        unnamed = int(table[column].fillna("").str.strip().eq("").sum())
        if unnamed:
            raise ValueError(f"{path}: {column} is empty in {unnamed} of {len(table)} rows")
    return table


def capture_label(cond: str) -> str:
    """The complete label. A panel with a single implicit setting has no suffix."""
    return cond.partition("_capture_")[2]


def capture_config(manifest: dict, cond: str) -> dict:
    """Read the recorded condition. Older manifests list only the settings for the capture axis."""
    entries = [c for c in manifest.get("conditions", ()) if c["name"] == cond]
    if len(entries) > 1:
        raise ValueError(f"Duplicate condition {cond!r} in the panel manifest")
    row = entries[0] if entries else {}
    named = capture_label(cond)
    label = row.get("capture_label", named)
    if named and named != label:
        raise ValueError(f"Conflicting capture labels for {cond!r}")
    configs = [c["config"] for c in manifest.get("capture_configs", ()) if c["label"] == label]
    if "capture_config" in row:
        configs.append(row["capture_config"])
    if not named and not manifest.get("capture_configs") and "capture" in manifest:
        configs.append(manifest["capture"])
    if not configs:
        raise ValueError(f"No capture config for {cond!r} in the panel manifest")
    cfg = configs[0]
    if any(other != cfg for other in configs[1:]):
        raise ValueError(f"Conflicting capture configs for {cond!r}")
    enabled = bool(cfg.get("probes"))
    if row.get("capture_enabled", enabled) != enabled or (
        named in ("on", "off") and enabled != (named == "on")
    ):
        raise ValueError(f"Conflicting capture state for {cond!r}")
    return cfg


def run_shards(script: Path, names: list, jobs: int, scratch: Path, shard_args) -> list[Path]:
    """Run ``script`` on ``names`` split round-robin into ``jobs`` shards, each its own subprocess, and return
    the shards' output files in shard order; ``shard_args(out, conditions)`` is one shard's command line.

    Shards, not threads: conditions share nothing but a read-only index and cache, so this changes no number.
    Every shard is waited on before any failure is raised, and one failed shard refuses the whole panel,
    because a short output would read as a complete one.
    """
    shards = [s for s in (names[i::jobs] for i in range(jobs)) if s]
    scratch.mkdir(parents=True, exist_ok=True)
    outs = [scratch / f"shard{i}.json" for i in range(len(shards))]
    procs = [
        subprocess.Popen([sys.executable, str(script), *shard_args(out, shard)],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        for out, shard in zip(outs, shards)
    ]
    failed = False
    for i, proc in enumerate(procs):
        log, _ = proc.communicate()
        if proc.returncode != 0:
            failed = True
            print(f"  ⛔ shard {i} FAILED (rc={proc.returncode}):\n{log}", flush=True)
        else:
            print(f"  shard {i}: {len(shards[i])} conditions ok", flush=True)
    if failed:
        raise SystemExit("⛔ a shard failed; refusing to report a partial panel")
    return outs


def run_json_shards(script: Path, names: list, jobs: int, work_dir: Path, shard_args) -> list[dict]:
    """:func:`run_shards` in a directory of this run's own under ``work_dir``, for an instrument whose shard
    writes its rows as one JSON list: every shard's rows, merged in shard order."""
    work_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=work_dir, prefix="shards_") as td:
        outs = run_shards(script, names, jobs, Path(td), shard_args)
        return [row for out in outs for row in json.loads(out.read_text())]


def set_args(settings) -> list[str]:
    """``--set`` specs as the command-line arguments a shard is handed."""
    return [arg for spec in settings for arg in ("--set", spec)]


def sibling(name: str):
    """Load ``scripts/design/<name>`` once and return the module; ``name`` includes ``.py``."""
    key = name[:-3]
    if key not in sys.modules:
        spec = importlib.util.spec_from_file_location(key, DESIGN / name)
        module = importlib.util.module_from_spec(spec)
        sys.modules[key] = module
        spec.loader.exec_module(module)
    return sys.modules[key]


def add_set_option(ap, help: str) -> None:
    """The repeatable ``--set SECTION.FIELD=VALUE`` option, collected into ``args.settings``."""
    ap.add_argument("--set", dest="settings", action="append", default=[], metavar="SECTION.FIELD=VALUE",
                    help=help)


def config_overrides(cfg) -> dict:
    """Every field of *cfg*, a ``PipelineConfig``, that differs from the shipped one, keyed as ``--set`` spells it
    (``SECTION.FIELD``; a field outside every section by its own name), valued as JSON can carry it: what a row
    stamps, so the config a number was scored under travels with it."""
    from rigel.config import PipelineConfig

    def jsonable(v):
        return v if isinstance(v, (bool, int, float, str, type(None))) else str(v)

    out = {}
    shipped = PipelineConfig()
    for f in dataclasses.fields(cfg):
        mine, theirs = getattr(cfg, f.name), getattr(shipped, f.name)
        if dataclasses.is_dataclass(mine):
            for g in dataclasses.fields(mine):
                if getattr(mine, g.name) != getattr(theirs, g.name):
                    out[f"{f.name}.{g.name}"] = jsonable(getattr(mine, g.name))
        elif mine != theirs:
            out[f.name] = jsonable(mine)
    return out


def code_revision() -> str:
    """The revision of the ``rigel`` this process imports: the commit of the checkout it lives in, ``+dirty`` when
    that package's sources differ from it, else its version where it is no checkout (an installed wheel)."""
    import rigel

    pkg = Path(rigel.__file__).resolve().parent

    def git(*args):
        return subprocess.run(["git", "-C", str(pkg), *args], capture_output=True, text=True, check=True).stdout

    try:
        sha = git("rev-parse", "HEAD").strip()
        dirty = bool(git("status", "--porcelain", "--untracked-files=no", "--", ".").strip())
    except (OSError, subprocess.CalledProcessError):
        return f"rigel {rigel.__version__} (no checkout)"
    return sha + ("+dirty" if dirty else "")


def refuse_unconsumed(settings, consumed, instrument: str, *, varied: frozenset[str] = frozenset()) -> None:
    """Refuse a ``--set`` spec the run would apply to a config nothing reads.

    *consumed* names the ``PipelineConfig`` sections this run hands to the code it measures; a spec on any other
    section would be accepted, printed, and then never read, so the run would report the shipped numbers under the
    override's name. *varied* names ``SECTION.FIELD`` keys the instrument sets per arm itself, which a ``--set``
    would silently overwrite on every arm. Checked before any I/O, so a refused run costs nothing."""
    for spec in settings:
        dotted = spec.partition("=")[0]
        section = dotted.partition(".")[0]
        if section not in consumed:
            raise SystemExit(
                f"⛔ --set {spec}: {instrument} hands only {sorted(consumed)} to the code it measures, so a "
                f"{section!r} value would be printed and never read"
            )
        if dotted in varied:
            raise SystemExit(f"⛔ --set {spec}: {instrument} sets {dotted} itself, once per arm")


def configured(settings, base=None):
    """``base``, the shipped ``PipelineConfig`` by default, with every ``--set`` spec applied in order."""
    if base is None:
        from rigel.config import PipelineConfig

        base = PipelineConfig()
    for spec in settings:
        base = set_field(base, spec)
    return base


def set_field(cfg, spec: str):
    """``SECTION.FIELD=VALUE`` applied to a frozen ``PipelineConfig``: the one parser behind every
    instrument's ``--set``, so an arm is spelled the same way everywhere. The value is typed from the field's
    annotation (a ``Literal`` by membership; ``bool``, ``int``, ``float``, ``str``; ``none`` where the field
    admits ``None``). An unknown section or field, a malformed spec, or a value the type refuses raises
    ``SystemExit`` naming it; the config's own ``__post_init__`` validation still runs on the result."""
    dotted, sep, raw = spec.partition("=")
    section_name, dot, field_name = dotted.partition(".")
    if not (sep and dot and section_name and field_name):
        raise SystemExit(f"⛔ --set expects SECTION.FIELD=VALUE, got {spec!r}")
    section = getattr(cfg, section_name, None)
    if not dataclasses.is_dataclass(section):
        raise SystemExit(f"⛔ --set: {type(cfg).__name__} has no section {section_name!r}")
    if field_name not in {f.name for f in dataclasses.fields(section)}:
        raise SystemExit(f"⛔ --set: {section_name} has no field {field_name!r}")
    hint = typing.get_type_hints(type(section))[field_name]
    # a ``Literal[...]`` field's args are its values, not callables, so it is matched by membership
    literal = typing.get_origin(hint) is typing.Literal
    kinds = [t for t in (typing.get_args(hint) or (hint,)) if t is not type(None)]
    try:
        if literal:
            allowed = {str(v): v for v in typing.get_args(hint)}
            value = allowed[raw]
        elif len(kinds) < len(typing.get_args(hint) or (hint,)) and raw.lower() == "none":
            value = None
        elif bool in kinds:
            words = {"true": True, "false": False, "1": True, "0": False, "yes": True, "no": False}
            value = words[raw.lower()]
        elif int in kinds:
            value = int(raw)
        elif float in kinds:
            value = float(raw)
        else:
            value = kinds[0](raw)
    except (KeyError, ValueError, TypeError) as e:
        raise SystemExit(f"⛔ --set: {dotted} takes {hint!r}, got {raw!r}") from e
    return dataclasses.replace(
        cfg, **{section_name: dataclasses.replace(section, **{field_name: value})}
    )


def refuses(fn, *args, exc=SystemExit) -> bool:
    """Whether ``fn(*args)`` raises ``exc``: a self-test's check that a gate fires."""
    try:
        fn(*args)
    except exc:
        return True
    return False
