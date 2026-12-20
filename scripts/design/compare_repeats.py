"""Compare two Rigel quant runs on the same BAM and index, by target ID.

Report absolute count movement and the loci where the inputs to EM changed.
Hash the actual BAM, index and executables separately. Their paths in summary.json
do not establish identity. The report measures repeatability, not accuracy.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

from rigel import outputs

# These arguments describe file locations, not the numerical settings.
_PATHS = {"output_dir", "tmpdir", "bam_file", "index_dir", "annotated_bam"}
_PRIORS = ("count_gdna_prior", "count_rna_prior")
_LEVELS = {
    "transcript": ("quant", "transcript_id", "n_transcripts"),
    "gene": ("gene_quant", "gene_id", "n_genes"),
    "nascent": ("nascent_quant", "nascent_id", "n_nascent"),
}


# Execution details vary across schedules even when every estimate is identical.
# Ignore only named columns so a new solver diagnostic joins the check by default.
_PROFILE_EXECUTION = {
    "extract_us",
    "build_ec_us",
    "warm_start_us",
    "squarem_us",
    "map_us",
    "assign_us",
    "total_us",
    "estep_threads_used",
    "map_threads_used",
    "assignment_threads_used",
    "is_mega_locus",
}


def _table(path: Path, key: str, fields: list[str], *, read_all: bool = False) -> pd.DataFrame:
    data = pd.read_feather(path, columns=None if read_all else [key, *fields])
    if not data.columns.is_unique:
        raise ValueError(f"{path.name} has duplicate column names")
    for column in [key, *fields]:
        values = data[column]
        if values.isna().any():
            raise ValueError(f"{path.name} has missing {column}")
        if column in {"locus_id", "locus_idx"}:
            if len(values) and not pd.api.types.is_integer_dtype(values.dtype):
                raise ValueError(f"{path.name} requires integer {column}")
        elif column.endswith(("_id", "_stop_reason")):
            data[column] = values.astype("string")
            if data[column].str.strip().eq("").any():
                raise ValueError(f"{path.name} has blank {column}")
        else:
            data[column] = values.astype("float64")
            if not np.isfinite(data[column]).all() or (data[column] < 0).any():
                raise ValueError(f"{path.name} has invalid {column}")
    if not data[key].is_unique:
        raise ValueError(f"{path.name} has duplicate {key}")
    return data.set_index(key).sort_index()


def _load(
    directory: Path, *, check_profile: bool = False
) -> tuple[dict, dict, dict[str, pd.DataFrame]]:
    summary = json.loads((directory / "summary.json").read_text())
    if summary["schema_version"] != outputs.SUMMARY_SCHEMA_VERSION:
        raise ValueError("Unsupported summary schema")
    pairs = summary["read_pairs"]["total"]
    if type(pairs) is not int or pairs < 0:
        raise ValueError("Invalid input pair total")
    args = summary["command"]["arguments"]
    totals = summary["quantification"]
    mode = args["assignment_mode"]
    if mode not in {"sample", "fractional"}:
        raise ValueError(f"Unsupported assignment mode {mode}")
    tables = {}
    loci = _table(directory / "loci.feather", "locus_id", list(_PRIORS))
    if len(loci) != totals["n_loci"] or (loci.index < 0).any():
        raise ValueError("Invalid locus set")
    tables["loci"] = loci
    for level, (stem, key, n) in _LEVELS.items():
        columns = ["count", "locus_id"]
        if level == "transcript":
            columns.append("gene_id")
        data = _table(directory / f"{stem}.feather", key, columns)
        if len(data) != totals[n]:
            raise ValueError(f"Wrong number of {level} targets")
        if mode == "sample" and not data["count"].mod(1).eq(0).all():
            raise ValueError(f"Nonintegral sampled {level} count")
        # -1 is the sentinel for a target without a fitted locus.
        if not data["locus_id"].isin(loci.index.union([-1])).all():
            raise ValueError(f"Unknown {level} locus")
        tables[level] = data

    genes = tables["gene"]["count"]
    grouped = tables["transcript"].groupby("gene_id")["count"].sum()
    if not grouped.index.equals(genes.index) or not np.allclose(
        grouped, genes, rtol=1e-12, atol=1e-6
    ):
        raise ValueError("Gene counts disagree with their transcript sums")
    # Summary masses are rounded to two decimal places.
    for level, field in [("transcript", "count_annotated"), ("nascent", "count_nascent")]:
        if not math.isclose(
            math.fsum(tables[level]["count"]), totals[field], rel_tol=0, abs_tol=0.00501
        ):
            raise ValueError(f"{level} total disagrees with summary.json")

    # With no fitted loci the writer emits no profile, even when requested.
    if check_profile and len(loci) and not args["emit_locus_stats"]:
        raise ValueError("Run both quantifications with --emit-locus-stats to check profiles")
    if args["emit_locus_stats"] and len(loci):
        path = directory / "locus_stats.feather"
        fields = ["squarem_stop_reason"]
        if "map_stops" in summary:
            fields.append("map_stop_reason")
        stats = _table(path, "locus_idx", fields, read_all=check_profile)
        # The fallback really ran SQUAREM. Use its stop reason there.
        stopped = stats["squarem_stop_reason"]
        if "map_stop_reason" in stats:
            stopped = stopped.mask(stopped.eq("not_run"), stats["map_stop_reason"])
        if not stats.index.equals(loci.index):
            raise ValueError("Locus statistics do not cover the fitted loci")
        tables["stats"] = stopped.to_frame("stop")
        if check_profile:
            tables["profile"] = stats
    return summary, args, tables


def _profile_changes(left: pd.DataFrame, right: pd.DataFrame) -> list[str]:
    """Compare all scientific columns by locus, including missing or newly added fields."""
    fields = (set(left) | set(right)) - _PROFILE_EXECUTION
    return sorted(
        k for k in fields if k not in left or k not in right or not left[k].equals(right[k])
    )


def _movement(delta: pd.Series) -> dict:
    return {
        "targets": len(delta),
        "changed": int(delta.ne(0).sum()),
        "l1": math.fsum(delta),
        "maximum": float(delta.max()) if len(delta) else 0.0,
    }


# Version and command are reported separately. The configuration digest
# changes with a thread or path setting even when the estimates are identical.
_RUN_METADATA = {"timestamp", "rigel_version", "command", "configuration", "config_sha256"}


def _scientific_sections(summary: dict) -> dict[str, str]:
    fragments = summary["fragment_stats"]
    splice = fragments["splice"]
    counts = [splice[k] for k in ("unspliced", "spliced_annotated", "spliced_implicit")]
    census = (*counts, fragments["total"], fragments["with_annotated_sj"])
    if (
        any(type(v) is not int or v < 0 for v in census)
        or fragments["total"] > summary["read_pairs"]["total"]
        or sum(counts) != fragments["total"]
        or splice["spliced_annotated"] != fragments["with_annotated_sj"]
    ):
        raise ValueError("Invalid splice census")
    return {
        k: json.dumps(v, sort_keys=True, allow_nan=False)
        for k, v in summary.items()
        if k not in _RUN_METADATA
    }


def _digest(directory: Path, name: str) -> bytes:
    path = outputs.table_path(directory, name)
    if path.stat().st_size == 0:
        raise ValueError(f"Empty table {path.name}")
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").digest()


def _output_changes(first: Path, second: Path, left: dict, right: dict) -> dict:
    """Compare while both shared locks are held. Only the profile contains timings."""
    a = _scientific_sections(left)
    b = _scientific_sections(right)
    return {
        "changed_sections": sorted(k for k in a.keys() | b.keys() if a.get(k) != b.get(k)),
        "changed_tables": [
            name
            for name in outputs.TABLES
            if name != outputs.LOCUS_STATS and _digest(first, name) != _digest(second, name)
        ],
    }


def compare(
    first: Path,
    second: Path,
    *,
    top: int = 10,
    allow_setting_changes: bool = False,
    check_output: bool = False,
    check_profile: bool = False,
) -> dict:
    """Use identifiers for alignment. Never infer missing labels or round fractional counts."""
    if top < 0:
        raise ValueError("top must be nonnegative")
    if first.samefile(second):
        raise ValueError("Supply two distinct output directories")
    # Hold the same shared locks as a Rigel reader. Materialize both snapshots
    # before comparing, so no read mixes two output generations.
    with outputs.shared_lock(first), outputs.shared_lock(second):
        left, a, x = _load(first, check_profile=check_profile)
        right, b, y = _load(second, check_profile=check_profile)
        changes = _output_changes(first, second, left, right) if check_output else None
    if left["read_pairs"]["total"] != right["read_pairs"]["total"]:
        raise ValueError("Input pair totals differ")
    settings = sorted(
        k for k in (a.keys() | b.keys()) - _PATHS if k not in a or k not in b or a[k] != b[k]
    )
    if settings and not allow_setting_changes:
        raise ValueError(
            f"Different settings ({', '.join(settings)}). Check --allow-setting-changes"
        )
    for key in ["loci", *_LEVELS]:
        if not x[key].index.equals(y[key].index):
            raise ValueError(f"Different {key} identifiers")
    # A gene's reported locus comes from its most abundant transcript and can
    # legitimately change when an isoform's estimated count changes.
    for level in ("transcript", "nascent"):
        for key in x[level].columns.drop("count"):
            if not x[level][key].equals(y[level][key]):
                raise ValueError(f"Different {level} to {key} mapping")

    priors = (x["loci"] - y["loci"]).abs()
    changed = priors.index[priors.ne(0).any(axis=1)]
    changed_profile = []
    if check_profile and len(x["loci"]):
        changed_profile = _profile_changes(x["profile"], y["profile"])
    stops = None
    if "stats" in x and "stats" in y:
        u = x["stats"]["stop"]
        v = y["stats"]["stop"]
        capped = u.index[u.eq("iteration_limit") | v.eq("iteration_limit")]
        stops = {"different": int(u.ne(v).sum()), "at_limit_in_either": len(capped)}

    counts = {}
    largest = pd.Series(dtype="float64")
    for level in _LEVELS:
        delta = (x[level]["count"] - y[level]["count"]).abs()
        loci = x[level]["locus_id"]
        other_loci = y[level]["locus_id"]
        counts[level] = _movement(delta)
        counts[level]["l1_at_changed_prior"] = math.fsum(
            delta[loci.isin(changed) | other_loci.isin(changed)]
        )
        if stops is not None:
            counts[level]["l1_at_iteration_limit"] = math.fsum(
                delta[loci.isin(capped) | other_loci.isin(capped)]
            )
        if level == "transcript":
            # The index is sorted by ID, so ties are stable under a permutation of the rows.
            largest = delta[delta.gt(0)].nlargest(top)
    examples = []
    for target, change in largest.items():
        locus = int(x["transcript"].at[target, "locus_id"])
        gene = x["transcript"].at[target, "gene_id"]
        examples.append(
            {
                "transcript": target,
                "gene": gene,
                "locus": locus,
                "absolute_change": change,
                "counts": [float(z["transcript"].at[target, "count"]) for z in (x, y)],
                "gene_counts": [float(z["gene"].at[gene, "count"]) for z in (x, y)],
                "prior_changed": locus in changed,
                "stop_reasons": [
                    z["stats"].at[locus, "stop"] if "stats" in z and locus != -1 else None
                    for z in (x, y)
                ],
            }
        )

    return {
        "versions": [r["rigel_version"] for r in (left, right)],
        "pairs": left["read_pairs"]["total"],
        "input_paths_equal": {k: a[k] == b[k] for k in ("bam_file", "index_dir")},
        "settings_changed": settings,
        "runs": [
            {
                k: r[k]
                for k in (
                    "assignment_mode",
                    "seed",
                    "threads",
                    "scan_bgzf_threads",
                    "scan_read_name_batch_size",
                    "em_mode",
                    "em_iterations",
                )
            }
            for r in (a, b)
        ],
        "priors": {k: _movement(priors[k]) for k in _PRIORS},
        "loci_with_changed_priors": len(changed),
        "stops": stops,
        "genes_changing_reported_locus": int(x["gene"]["locus_id"].ne(y["gene"]["locus_id"]).sum()),
        "counts": counts,
        "largest_transcript_changes": examples,
        **({"output": changes} if check_output else {}),
        **({"changed_profile_fields": changed_profile} if check_profile else {}),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("--top", type=int, default=10, help="Number of changed transcripts to show")
    parser.add_argument(
        "--allow-setting-changes",
        action="store_true",
        help="Compare intentional variants and list the settings that changed",
    )
    parser.add_argument(
        "--check-counts",
        action="store_true",
        help="Exit 1 on any transcript, gene or nascent count difference",
    )
    parser.add_argument(
        "--check-priors",
        action="store_true",
        help="Exit 1 on any DNA or RNA locus prior difference",
    )
    parser.add_argument(
        "--check-output",
        action="store_true",
        help="Require byte-identical non-profile Feather tables and identical scientific summary fields",
    )
    parser.add_argument(
        "--check-profile",
        action="store_true",
        help="Require identical per-locus diagnostics except timers and thread scheduling",
    )
    args = parser.parse_args(argv)
    try:
        result = compare(
            args.first,
            args.second,
            top=args.top,
            allow_setting_changes=args.allow_setting_changes,
            check_output=args.check_output,
            check_profile=args.check_profile,
        )
    except (KeyError, OSError, TypeError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, allow_nan=False))
    if args.check_output and any(result["output"].values()):
        return 1
    if args.check_profile and result["changed_profile_fields"]:
        return 1
    if args.check_counts and any(v["changed"] for v in result["counts"].values()):
        return 1
    return int(args.check_priors and result["loci_with_changed_priors"] != 0)


if __name__ == "__main__":
    raise SystemExit(main())
