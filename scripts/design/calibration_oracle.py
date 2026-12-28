"""What is the certified per-object truth? Run this before debugging calibration against anything.

For every slot of the chain, in the drained frame production calibrates, this derives the accumulator's tally
``count``, the realized ``n_gdna`` / ``n_nascent`` / ``n_annotated`` from the origin-split oracle caches, the RNA split by
transcript strand (``n_rna_pos`` / ``n_rna_neg``), and ``true_f_g``. No solver runs. It writes
``slot_truth.npz`` beside each oracle cache only if the gates pass:

- sum-to-full: the partitions reconstruct every bank of the full scan;
- partition-projects-exactly: ``n_gdna + n_nascent + n_annotated == count`` at every slot;
- gdna-field-uniformity on an even field. Check each contained region and
  each connected run of boundaries once. Use the joint placement variance
  both there and for the class totals.
- exact-zeros: a bank that must be empty is identically zero (an empty selection is vacuous, not a pass);
- nascent-in-annotation: nascent RNA only where a transcript span admits RNA;
- rna-strands-close: the strand split and the mature/nascent split partition the same reads.

Composition certification covers ``true_f_g``. Field certification additionally
requires an applicable, passing uniformity check on every genomic reference. ``--build`` first builds the origin-split caches (the
oracle BAM split by read-name origin, each part scanned by the production scanner), one condition per ``--jobs``
worker at about 2 GB each, then certifies; ``panel.py cache`` runs it.

Usage::

    python scripts/design/calibration_oracle.py --condition <name>     # certify one condition
    python scripts/design/calibration_oracle.py                        # certify the whole ladder
    python scripts/design/calibration_oracle.py --build --jobs 8       # build every cache, then certify
    python scripts/design/calibration_oracle.py --condition <name> --out truth.npz
    python scripts/design/calibration_oracle.py --self-test            # perturb every gate, no I/O
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from collections.abc import Mapping
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np  # noqa: E402

from _field_uniformity import CrossingRuns, crossing_runs  # noqa: E402
from _oracle import RNA_STRAND_ORIGINS, OracleTruth, lift_drain_parts  # noqa: E402
from _shared import DEFAULT_INDEX, DEFAULT_SUITE, ORACLE_BAM, SCRATCH, capture_config, capture_label, sibling  # noqa: E402

from rigel.calibration.region_chain import BOUNDARY, REGION, build_region_chain  # noqa: E402
from rigel.calibration.region_geometry import (  # noqa: E402
    build_region_geometry,
    build_region_statics,
    g1_locked,
)
from rigel.calibration.signature import (  # noqa: E402
    BIT_EXON_NEG,
    BIT_EXON_POS,
    RegionType,
    coarse_type_array,
)
from rigel.calibration.substrate import CalibrationSubstrate  # noqa: E402
from rigel.config import PipelineConfig  # noqa: E402
from rigel.index import TranscriptIndex  # noqa: E402
from _scan_cache import calibration_inputs, publish_npz, read_panel_cache, read_scan_cache, scan_cache_key  # noqa: E402

_EPS = 1.0e-12
#: The local flag threshold and minimum equivalent Poisson mean.
_Z_FLAG = 4.0
_MIN_LAMBDA = 5.0


# ── the gates: arrays in, verdict out, so the self-test can feed synthetic inputs ─────────────────


def gate_partition(count: np.ndarray, n_g, n_n, n_m, atol: float = 1e-6) -> dict:
    """partition-projects-exactly: the origin partition must reproduce the accumulator count at every slot."""
    gap = np.abs((n_g + n_n + n_m) - count)
    worst = float(gap.max()) if gap.size else 0.0
    return {"gate": "gate partition-projects-exactly", "ok": bool(worst <= atol), "worst_gap": worst,
            "n_bad": int((gap > atol).sum())}


def gate_uniformity(n_g: np.ndarray, eff_g: np.ndarray, classes: np.ndarray,
                    select: np.ndarray, *, runs: CrossingRuns | None = None) -> dict:
    """Check an even field on one reference. Synthetic independent slots need no runs.

    Use one score per contained region or connected boundary run. The class
    ratios still use every incidence. Both checks include the covariance
    from shared starts. The estimated rate and length law make these
    diagnostic thresholds, without a nominal significance level.
    """
    if (not np.all(np.isfinite(n_g[select]) & (n_g[select] >= 0))
            or not np.all(np.isfinite(eff_g[select]) & (eff_g[select] >= 0))):
        raise ValueError("the gDNA field needs finite nonnegative counts and opportunities")
    unsupported = float(n_g[select & (eff_g == 0)].sum())
    sel = select & (eff_g > 0)
    total = float(n_g[sel].sum())
    gate = "gate gdna-field-uniformity"
    if total == 0:
        return {"gate": gate, "ok": unsupported == 0, "vacuous": unsupported == 0,
                "unsupported": unsupported, "note": "no gDNA at positive opportunity"}

    # With only one score the observation sets its own expectation.
    # It can expose neither a class difference nor variation across runs.
    labels = sorted(set(classes[sel].tolist()))
    if not unsupported and len(labels) == 1:
        n_groups = np.count_nonzero(sel) if runs is None else np.unique(runs.group[sel]).size
        if n_groups == 1:
            return {"gate": gate, "ok": True, "vacuous": True,
                    "note": "only one measurable region or run and one class"}

    rho = total / float(eff_g[sel].sum())
    mean = rho * eff_g[sel]
    counts = n_g[sel]
    deep = mean >= _MIN_LAMBDA
    raw_z = (counts[deep] - mean[deep]) / np.sqrt(mean[deep])
    raw_rate = float(np.mean(np.abs(raw_z) > _Z_FLAG)) if raw_z.size else 0.0
    if runs is None:
        variance = mean
    else:
        def pool(x):
            return np.bincount(runs.group[sel], weights=x)

        variance = pool(mean + rho * runs.extra[sel])
        counts, mean = pool(counts), pool(mean)
        # Five incidences from a single repeated draw are still one draw.
        # Require the same minimum precision as a Poisson mean of five.
        deep = (variance > 0) & (mean**2 >= _MIN_LAMBDA * variance)
    z = (counts[deep] - mean[deep]) / np.sqrt(variance[deep])
    flagged = int(np.count_nonzero(np.abs(z) > _Z_FLAG))
    rate = flagged / z.size if z.size else 0.0

    rows = []
    ok = unsupported == 0 and rate < 1e-3
    for cls in labels:
        m = sel & (classes == cls)
        cn, ce = float(n_g[m].sum()), float(rho * eff_g[m].sum())
        var = ce if runs is None else ce + rho * runs.same_class[m].sum()
        cz = (cn - ce) / np.sqrt(max(var, _EPS))
        rows.append({"class": cls, "n": cn, "expected": ce, "ratio": cn / max(ce, _EPS), "z": cz})
        if abs(cz) > 6.0:
            ok = False
    return {"gate": gate, "ok": ok, "vacuous": False, "rho": rho, "classes": rows,
            "unsupported": unsupported, "slot_flag_rate": raw_rate, "n_slots_scored": int(raw_z.size),
            "flag_rate": rate, "n_flagged": flagged, "n_z_scored": int(z.size)}


def gate_zero(n: np.ndarray, select: np.ndarray, what: str) -> dict:
    """exact-zeros: a bank that must be empty, checked as exactly zero. Vacuous if nothing is selected."""
    if not select.any():
        return {"gate": f"gate exact-zeros:{what}", "ok": True, "vacuous": True}
    bad = float(n[select].sum())
    return {"gate": f"gate exact-zeros:{what}", "ok": bool(bad == 0.0), "vacuous": False, "mass": bad}


def gate_rna_strands_close(n_pos: np.ndarray, n_neg: np.ndarray, n_m: np.ndarray,
                           n_n: np.ndarray, atol: float = 1e-6) -> dict:
    """rna-strands-close: the transcript-strand and mature/nascent splits must agree at every slot."""
    gap = np.abs((n_pos + n_neg) - (n_m + n_n))
    worst = float(gap.max()) if gap.size else 0.0
    return {"gate": "gate rna-strands-close", "ok": bool(worst <= atol), "worst_gap": worst,
            "n_bad": int((gap > atol).sum())}


def gate_nascent_scope(n_n: np.ndarray, rna_admissible: np.ndarray) -> dict:
    """nascent-in-annotation: nascent RNA may exist only where the annotation admits any RNA."""
    bad = float(n_n[~rna_admissible].sum())
    return {"gate": "gate nascent-in-annotation", "ok": bool(bad == 0.0), "out_of_scope_mass": bad}


# ── the per-slot strata and counts the truth table is keyed by, from the annotation and the payload ──

#: Either strand's exon bit: a boundary flank is "exonic" if any transcript has an exon there.
_EXON_BITS = BIT_EXON_POS | BIT_EXON_NEG

#: The seven slot populations, in report order, a partition of the chain (asserted in :func:`stratum_labels`).
#: Boundaries are split by whether mature RNA can cross them, not by whether a splice junction attaches.
STRATA = (
    "R intergenic",
    "R intron",
    "R exon",
    "B exon|intron",
    "B exon|exon",
    "B intron|intron",
    "B gene edge",
)


def stratum_labels(chain, statics, region_arrays) -> np.ndarray:
    """Per-slot stratum label, from the annotation alone, asserted to partition the chain.

    A boundary is classified by the exon-ness of its two flanks, since mature RNA crosses a boundary
    contiguously only where both sides are exon:

    - ``B exon|intron``: one flank exonic, both in a gene; mature RNA splices rather than crossing, so near-pure
      gDNA, and the on-target gDNA anchor under capture;
    - ``B exon|exon``: both flanks exonic (an alternative splice site); mature RNA crosses freely;
    - ``B intron|intron``: neither flank exonic, both in a gene; off-target, nascent-only RNA;
    - ``B gene edge``: at least one flank intergenic (a TSS/TES); the ``g1_locked`` class, pure gDNA.

    ``R intergenic`` must equal ``g1_locked`` on regions, the predicate the solver pins on; this raises if they
    separate.
    """
    kind = np.asarray(chain.kind)
    obj = np.asarray(chain.obj_idx, np.int64)
    is_region, is_boundary = kind == REGION, kind == BOUNDARY
    sig = np.asarray(region_arrays.signature).astype(np.int64)
    n_regions = sig.shape[0]
    rtype = coarse_type_array(np.asarray(region_arrays.signature)).astype(np.int64)
    slot_type = np.where(is_region, rtype[np.clip(obj, 0, max(n_regions - 1, 0))], -1)
    locked = g1_locked(np.asarray(statics.free_pos, bool), np.asarray(statics.free_neg, bool))

    # the two flanks' signatures through the chain's adjacency (a boundary always has a region on both sides)
    slot_sig = np.where(is_region, sig[np.clip(obj, 0, max(n_regions - 1, 0))] if n_regions else 0, 0)
    left = np.clip(np.asarray(chain.left), 0, max(int(chain.n_slots) - 1, 0))
    right = np.clip(np.asarray(chain.right), 0, max(int(chain.n_slots) - 1, 0))
    sig_l = np.where(is_boundary, slot_sig[left], 0)
    sig_r = np.where(is_boundary, slot_sig[right], 0)
    exon_l = (sig_l & _EXON_BITS) != 0
    exon_r = (sig_r & _EXON_BITS) != 0
    gene_both = is_boundary & (sig_l != 0) & (sig_r != 0)

    label = np.full(int(chain.n_slots), "", dtype=object)
    label[is_region & (slot_type == int(RegionType.INTERGENIC))] = "R intergenic"
    label[is_region & (slot_type == int(RegionType.INTRON))] = "R intron"
    label[is_region & (slot_type == int(RegionType.EXON))] = "R exon"
    label[is_boundary & ~gene_both] = "B gene edge"
    label[gene_both & exon_l & exon_r] = "B exon|exon"
    label[gene_both & (exon_l ^ exon_r)] = "B exon|intron"
    label[gene_both & ~exon_l & ~exon_r] = "B intron|intron"

    counted = sum(int(np.sum(label == s)) for s in STRATA)
    if counted != int(chain.n_slots):
        raise AssertionError(
            f"the stratum labels do not partition the chain: {counted:,} labelled of "
            f"{int(chain.n_slots):,} slots. Every slot must take exactly one label."
        )
    if not np.array_equal(label == "R intergenic", is_region & locked):
        raise AssertionError(
            f"`intergenic & REGION` ({int(np.sum(label == 'R intergenic')):,}) and `g1_locked & REGION` "
            f"({int(np.sum(is_region & locked)):,}) have SEPARATED on this index. They are the same "
            "population by construction — no transcript covers an intergenic region, so neither RNA "
            "strand is admissible."
        )
    return label


def slot_counts(payload, region_arrays, chain) -> np.ndarray:
    """One payload's unspliced count per slot, the mixture ψ deconvolves: ``region_contained`` at a region and
    ``boundary_unspliced`` at a boundary, as :attr:`RegionGeometry.unspliced_count` carries."""
    sub = CalibrationSubstrate.from_payload(payload, region_arrays)
    kind = np.asarray(chain.kind)
    obj = np.asarray(chain.obj_idx, np.int64)
    out = np.zeros(int(chain.n_slots), np.float64)
    r, b = kind == REGION, kind == BOUNDARY
    out[r] = np.asarray(sub.region_contained.count, np.float64).sum(1)[obj[r]]
    out[b] = np.asarray(sub.boundary_unspliced.count, np.float64).sum(1)[obj[b]]
    return out


# ── the derivation ────────────────────────────────────────────────────────────────────────────────


def slot_refs(chain, region_arrays) -> np.ndarray:
    """Per slot, its reference: a region's own; a boundary takes its left flank's (both flanks share one
    reference)."""
    is_region = np.asarray(chain.kind) == REGION
    obj = np.asarray(chain.obj_idx, np.int64)
    left = np.clip(np.asarray(chain.left, np.int64), 0, int(chain.n_slots) - 1)
    ref = np.where(is_region, region_arrays.ref_id[np.clip(obj, 0, len(region_arrays.ref_id) - 1)], -1)
    return np.where(is_region, ref, ref[left])


def origin_slot_counts(index, oracle_cache: Path, condition: str, payload, lift: dict, region_arrays, chain, parent):
    """``(truth, counts, n_ambiguous_strands)``: the drained whole's per-slot count and each origin-split partition's,
    by origin (``n_gdna`` / ``n_nascent`` / ``n_annotated``) and by transcript strand (``n_rna_pos`` / ``n_rna_neg``), every
    partition drained by replaying the whole's choices."""
    OA = sibling("_oracle_arms.py")
    # sum-to-full is a hard gate inside from_cached_parts on the drained frame; an exception is the verdict
    parts = OA.oracle_parts(oracle_cache, condition, index, parent=parent)
    truth = OracleTruth.from_cached_parts(payload, parts, lift)

    def count(p):
        return slot_counts(p, region_arrays, chain)

    counts = {"count": count(payload), **{f"n_{k}": count(truth.parts[k]) for k in ("gdna", "nascent", "annotated")}}
    # the same RNA reads keyed by transcript strand, the per-component truth; refused if absent
    try:
        strand_parts = OA.oracle_parts(oracle_cache, condition, index, RNA_STRAND_ORIGINS, parent=parent)
    except FileNotFoundError as exc:
        raise FileNotFoundError(
            f"{Path(oracle_cache) / condition} has no {list(RNA_STRAND_ORIGINS)} partitions ({type(exc).__name__}). They are "
            "built by `calibration_oracle.py --build` (via `panel.py cache`) alongside the three ORIGINS ones; "
            "without them there is no per-strand RNA truth and the three-arm map cannot be scored."
        ) from exc
    # the second partitioning, drained with the same choice queue; gdna comes first in both lists so it takes the
    # identical choice slice, and `drain` is pure, so the undrained `parts["gdna"]` is reused
    strand_drained, n_amb_strand = lift_drain_parts(
        lift, [parts["gdna"], strand_parts["rna_pos"], strand_parts["rna_neg"]]
    )
    counts["n_rna_pos"] = count(strand_drained[1])
    counts["n_rna_neg"] = count(strand_drained[2])
    return truth, counts, int(n_amb_strand)


def genomic_ref_ids(manifest: dict, condition: str, ref_name_to_id: Mapping[str, int]) -> np.ndarray:
    """The reference ids *condition* drew gDNA from: the manifest's ``gdna.genomic_refs``, an input to the simulator
    and never an inference from where gDNA landed, or none at all when the condition simulated no gDNA.

    A condition the manifest does not list, or a genomic reference the index does not hold, is refused: either means
    the manifest and the index describe different panels.
    """
    entry = {c["name"]: c for c in manifest["conditions"]}.get(condition)
    if entry is None:
        raise KeyError(f"condition {condition!r} is not in the panel's manifest")
    if int(entry["n_gdna"]) == 0:
        return np.zeros(0, np.int64)
    names = manifest["gdna"].get("genomic_refs") or []
    unknown = sorted(set(names) - set(ref_name_to_id))
    if unknown:
        raise ValueError(f"the manifest's genomic references {unknown} are not in the index")
    return np.array(sorted(int(ref_name_to_id[n]) for n in names), np.int64)


def nonuniform_reason(manifest: Mapping, condition: str) -> str | None:
    """Why a condition's gDNA field is uneven by design, or ``None`` for an even one: capture concentrates gDNA on
    the probes, and a panel's level field (the manifest's ``gdna.level_size``) draws one level per segment. A panel
    recorded before the field existed names no ``level_size``, and is even."""
    # A custom label or a single implicit setting carries no information on the presence of probes.
    has_config = manifest.get("capture_configs") or "capture" in manifest or any(
        c["name"] == condition and "capture_config" in c for c in manifest.get("conditions", ())
    )
    if has_config:
        enabled = bool(capture_config(manifest, condition).get("probes"))
    else:
        # Pre-config manifests only distinguish the two standard labels.
        enabled = capture_label(condition) == "on"
    if enabled:
        return "capture-ON: the field is deliberately non-uniform"
    level_size = (manifest.get("gdna") or {}).get("level_size")
    if level_size is not None:
        return f"gdna.level_size {level_size}: the panel's gDNA level field is deliberately non-uniform"
    return None


def gdna_scope_verdicts(nonuniform: str | None, n_g, eff_g, label, ref, gdna_refs, *, runs=None) -> list[dict]:
    """Where gDNA may be: uniform over each genomic reference (an even field; ``nonuniform`` is
    :func:`nonuniform_reason`), and exactly zero on every other one (the spike-in backbone, and every reference in a
    zero-gDNA condition)."""
    return [
        *uniformity_verdicts(nonuniform, n_g, eff_g, label, ref, gdna_refs, runs=runs),
        gate_zero(n_g, ~np.isin(ref, gdna_refs), "gdna outside genomic refs"),
    ]


def uniformity_verdicts(nonuniform: str | None, n_g, eff_g, label, ref, gdna_refs, *, runs=None) -> list[dict]:
    """gdna-field-uniformity on every reference that carries gDNA; not applicable where the field is uneven by design
    (``nonuniform`` names why), vacuous where there is no gDNA."""
    if nonuniform is not None:
        return [{"gate": "gate gdna-field-uniformity", "ok": True, "vacuous": True,
                 "note": f"{nonuniform}; gate not applicable"}]
    out = []
    for r in gdna_refs:
        v = gate_uniformity(n_g, eff_g, label, ref == r, runs=runs)
        v["ref"] = int(r)
        out.append(v)
    if gdna_refs.size == 0:
        out.append({"gate": "gate gdna-field-uniformity", "ok": True, "vacuous": True,
                    "note": "no gDNA anywhere (a zero condition)"})
    return out


def derive(index, suite: Path, condition: str) -> tuple[dict, list[dict]]:
    """One condition's certified per-slot truth table plus its gate verdicts."""
    cache = read_panel_cache(suite, condition, index)
    lift: dict = {}
    kw = calibration_inputs(cache, index, lift_out=lift)
    # the drained frame: the whole and every partition below are drained consistently, as production calibrates
    payload, region_arrays = kw["payload"], kw["region_arrays"]
    chain = build_region_chain(payload.ref_region_offsets, payload.ref_boundary_offsets)
    statics = build_region_statics(chain, region_arrays, kw["boundary_flags"])
    geom = build_region_geometry(
        chain, CalibrationSubstrate.from_payload(payload, region_arrays),
        region_arrays, kw["sj"], kw["gdna_fl_pmf"], kw["rna_fl_pmf"],
    )
    label = stratum_labels(chain, statics, region_arrays)
    truth, c, n_amb_strand = origin_slot_counts(
        index, Path(suite) / "oracle_cache", condition, payload, lift, region_arrays, chain, cache
    )
    n_g, n_n, n_m = c["n_gdna"], c["n_nascent"], c["n_annotated"]
    ref = slot_refs(chain, region_arrays)
    eff_g = np.asarray(geom.eff_gdna, np.float64)
    manifest = json.loads((Path(suite) / "manifest.json").read_text())
    gdna_refs = genomic_ref_ids(manifest, condition, index.ref_name_to_id)

    nonuniform = nonuniform_reason(manifest, condition)
    runs = None
    if nonuniform is None and gdna_refs.size:
        runs = crossing_runs(chain, region_arrays, kw["gdna_fl_pmf"], label)

    verdicts = [
        gate_partition(c["count"], n_g, n_n, n_m),
        gate_rna_strands_close(c["n_rna_pos"], c["n_rna_neg"], n_m, n_n),
        # The historical duplicate counts include keys lying entirely within one origin.
        {"gate": "drained-frame report", "ok": True, "vacuous": False,
         "gdna_spliced_leak": truth.gdna_spliced_leak,
         "n_ambiguous_origins": int(truth.n_ambiguous),
         "gdna_ties": truth.gdna_tie_report,
         "n_ambiguous_strands": n_amb_strand},
        *gdna_scope_verdicts(nonuniform, n_g, eff_g, label, ref, gdna_refs, runs=runs),
        gate_nascent_scope(n_n, np.asarray(statics.free_pos, bool) | np.asarray(statics.free_neg, bool)),
    ]
    mass = n_g + n_n + n_m
    table = {
        "condition": condition,
        # the scan this table was derived from: a reader refuses it against any other (`_oracle_arms.slot_truth`)
        "scan_key": scan_cache_key(cache.provenance),
        "kind": np.asarray(chain.kind), "obj": np.asarray(chain.obj_idx, np.int64),
        "stratum": label.astype(str), "ref": ref, "eff_g": eff_g, "eff_r": np.asarray(geom.eff_rna, np.float64),
        **c,
        "true_f_g": np.where(mass > 0, n_g / np.maximum(mass, _EPS), 0.0),
        "live": mass > 0,
    }
    return table, verdicts


def report(condition: str, verdicts: list[dict]) -> tuple[bool, bool]:
    """Print the verdicts and return ``(composition_ok, field_ok)``, the two certification levels."""
    comp_ok, field_ok = True, True
    print(f"\n== {condition}")
    for v in verdicts:
        ok = v["ok"]
        if v["gate"].startswith("gate gdna-field"):
            field_ok &= ok
        else:
            comp_ok &= ok
        mark = "✔" if ok else "⛔"
        extra = ""
        if v.get("vacuous"):
            mark = "–"
            extra = f"  (skipped, {v.get('note', 'empty selection')})"
        elif v["gate"].startswith("gate gdna-field"):
            if v.get("unsupported"):
                extra = f"  gDNA at zero opportunity {v['unsupported']:.6g}"
            if "rho" in v:
                extra += (f"  rho={v['rho']:.6g}  flagged {v['n_flagged']:,}/{v['n_z_scored']:,} "
                          f"region or boundary-run scores ({v['flag_rate']:.2e})"
                          f"  raw slot flag rate {v['slot_flag_rate']:.2e} over {v['n_slots_scored']:,} slots")
        ref_tag = f"  ref {v['ref']}" if "ref" in v else ""
        print(f"   {mark} {v['gate']:<34}{ref_tag}{extra}")
        if v["gate"].startswith("gate gdna-field") and "classes" in v:
            for c in v["classes"]:
                flag = "" if abs(c["z"]) <= 6.0 else "   ⛔ CLASS BIAS"
                print(f"        {c['class']:<18} n {c['n']:>13,.0f}  expected {c['expected']:>13,.0f}"
                      f"  ratio {c['ratio']:.4f}  z {c['z']:+8.2f}{flag}")
    return comp_ok, field_ok


# ── self-test: every gate fires on the defect it exists for ───────────────────────────────────────


def self_test() -> int:
    ok = fail = 0

    def check(name, cond):
        nonlocal ok, fail
        if cond:
            ok += 1
        else:
            fail += 1
            print(f"   ⛔ {name}")

    rng = np.random.default_rng(7)
    n = 4000
    eff = rng.uniform(50, 5000, n)
    cls = np.array(["R intron", "R exon", "B exon|exon", "B exon|intron"])[np.arange(n) % 4]
    rho = 0.05
    n_g = rng.poisson(rho * eff).astype(float)
    sel = np.ones(n, bool)

    v = gate_uniformity(n_g, eff, cls, sel)
    check("uniformity passes on a genuinely uniform field", v["ok"] and not v["vacuous"])

    # ① the counting-bug shape: one class deposited at half weight
    bad = n_g.copy()
    bad[cls == "B exon|exon"] *= 0.5
    check("a half-weight class fires the class ratio-z",
          not gate_uniformity(bad, eff, cls, sel)["ok"])
    # ② a wrong divisor on one class (eff doubled) fires the same way
    bad_e = eff.copy()
    bad_e[cls == "R intron"] *= 2.0
    check("a doubled divisor on one class fires", not gate_uniformity(n_g, bad_e, cls, sel)["ok"])
    # ③ vacuous is not a pass
    check("an empty field reports VACUOUS", gate_uniformity(np.zeros(n), eff, cls, sel)["vacuous"])

    n_n = rng.poisson(2.0, n).astype(float)
    n_m = rng.poisson(10.0, n).astype(float)
    count = n_g + n_n + n_m
    check("partition gate passes when exact", gate_partition(count, n_g, n_n, n_m)["ok"])
    check("one lost fragment fires the partition gate",
          not gate_partition(count, n_g - (np.arange(n) == 17), n_n, n_m)["ok"])

    admissible = np.arange(n) % 3 != 0
    n_n2 = np.where(admissible, n_n, 0.0)
    check("rna-strand closure passes when the two partitions agree",
          gate_rna_strands_close(n_m * 0.4, n_m * 0.6 + n_n, n_m, n_n)["ok"])
    check("one fragment on the wrong strand partition fires the closure gate",
          not gate_rna_strands_close(n_m * 0.4, n_m * 0.6 + n_n - (np.arange(n) == 5), n_m, n_n)["ok"])

    check("nascent-scope passes when confined", gate_nascent_scope(n_n2, admissible)["ok"])
    leak = n_n2.copy()
    leak[0] = 1.0  # slot 0 is inadmissible
    check("one intergenic nascent fragment fires", not gate_nascent_scope(leak, admissible)["ok"])

    z = np.zeros(n)
    check("zero gate passes on exact zeros", gate_zero(z, ~admissible, "t")["ok"])
    z[3] = 1e-9
    check("1e-9 of forbidden mass fires the zero gate", not gate_zero(z, ~admissible, "t")["ok"])
    check("zero gate on empty selection is VACUOUS", gate_zero(z, np.zeros(n, bool), "t")["vacuous"])

    # gDNA on a reference the manifest calls RNA-only: the genomic set is the manifest's, not the counts'
    names = {"genome": 0, "spike_in": 1}
    manifest = {"gdna": {"genomic_refs": ["genome"]}, "conditions": [{"name": "c", "n_gdna": 1}]}
    on_ref = np.arange(n) % 2
    planted = n_g + (on_ref == 1)

    def outside(field):
        refs = genomic_ref_ids(manifest, "c", names)
        reason = nonuniform_reason(manifest, "c_capture_on")
        return [v for v in gdna_scope_verdicts(reason, field, eff, cls, on_ref, refs)
                if v["gate"].endswith("gdna outside genomic refs")][0]

    check("gDNA confined to the genomic references passes", outside(np.where(on_ref == 0, n_g, 0.0))["ok"])
    check("gDNA planted on an RNA-only reference fires", not outside(planted)["ok"])

    # an uneven panel (a gDNA level field) is exempt from uniformity, as capture-ON is; an even one is not
    uneven = {"gdna": {"genomic_refs": ["genome"], "level_size": 1.5}}
    patchy = np.where(np.arange(n) < n // 2, n_g, 10.0 * n_g)
    check("an even capture-OFF panel is held to uniformity", nonuniform_reason(manifest, "c") is None)
    check("a patchy field fails uniformity on an even panel",
          not uniformity_verdicts(None, patchy, eff, cls, np.zeros(n), np.array([0]))[0]["ok"])
    exempt = uniformity_verdicts(nonuniform_reason(uneven, "c"), patchy, eff, cls, np.zeros(n), np.array([0]))
    check("an uneven panel's field is not applicable to the uniformity gate", exempt[0]["vacuous"])

    print(f"\n   self-test: {ok} passed, {fail} failed")
    return 1 if fail else 0


def build_one(index, suite: Path, condition: str, work_dir: Path, force: bool = False) -> None:
    """One condition's oracle cache under ``<suite>/oracle_cache/<condition>``, via
    `_oracle_arms.load_or_build_oracle`; the whole stays in ``<suite>/scan_cache/<condition>``."""
    OA = sibling("_oracle_arms.py")
    scan_dir = Path(suite) / "scan_cache" / condition
    if not (scan_dir / "payload.npz").is_file():
        raise FileNotFoundError(f"no scan cache at {scan_dir} — run build_scan_cache.py first")
    bam = str(Path(suite) / condition / ORACLE_BAM)
    config = PipelineConfig()
    cache = read_scan_cache(scan_dir, index, config.scan, bam=bam)
    lift: dict = {}
    kw = calibration_inputs(cache, index, lift_out=lift)
    OA.load_or_build_oracle(
        bam, index, config, Path(work_dir) / f"w_{condition}", condition, kw["payload"],
        Path(suite) / "oracle_cache", lift, force=force, scanned_bam=cache.provenance["bam"],
    )


def build(index, suite: Path, conds: list[str], jobs: int, work_dir: Path, args_index: Path,
          force: bool = False) -> None:
    """Every condition's cache, in parallel when ``jobs > 1``: each worker is this script on one condition with
    ``--skip-certify``, and a failed worker's condition is rebuilt serially here."""
    todo = list(conds)
    failed = set(todo)  # what the serial pass must build itself
    if jobs > 1 and len(todo) > 1:
        import concurrent.futures as cf
        import subprocess

        base = [sys.executable, str(Path(__file__).resolve()), "--suite", str(suite), "--index",
                str(args_index), "--work-dir", str(work_dir), "--build", "--skip-certify",
                *(["--force"] if force else []), "--condition"]

        def one(c):
            return c, subprocess.run(base + [c], capture_output=True, text=True).returncode

        n = max(1, min(int(jobs), len(todo)))
        print(f"  building {len(todo)} oracle cache(s), {n} worker(s) …", flush=True)
        with cf.ThreadPoolExecutor(max_workers=n) as ex:
            for c, rc in ex.map(one, todo):
                print(f"    {'✔' if rc == 0 else '⚠ rebuilding serially'} {c}", flush=True)
                if rc == 0:
                    failed.discard(c)
    for c in todo:
        build_one(index, suite, c, work_dir, force=force and c in failed)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--suite", type=Path, default=DEFAULT_SUITE)
    ap.add_argument("--index", type=Path, default=DEFAULT_INDEX)
    ap.add_argument("--condition", nargs="*", default=None, help="one or more conditions (default: every one with a scan cache)")
    ap.add_argument("--out", type=Path, default=None,
                    help="write the one --condition's certified per-slot table as .npz to this exact path "
                         "(default: <suite>/oracle_cache/<condition>/slot_truth.npz)")
    ap.add_argument("--build", action="store_true", help="build the origin-split caches before certifying")
    ap.add_argument("--jobs", type=int, default=1, help="--build's worker processes, one condition each")
    ap.add_argument("--work-dir", type=Path, default=SCRATCH / "rigel_oracle_build",
                    help="--build's scratch for the split BAMs")
    ap.add_argument("--skip-certify", action="store_true", help="--build only (the worker half of --jobs)")
    ap.add_argument("--allow-composition-only", action="store_true",
                    help="accept a certified composition table even when its density field is uncertified")
    ap.add_argument("--force", action="store_true",
                    help="--build rebuilds every cached partition (after a change to what the scan offers)")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    if args.out is not None and (args.condition is None or len(args.condition) != 1):
        ap.error("--out names one table: give exactly one --condition")

    index = TranscriptIndex.load(args.index)
    conds = args.condition or sorted(
        p.name for p in (args.suite / "scan_cache").iterdir()
    )
    if args.build:
        build(index, args.suite, conds, args.jobs, args.work_dir, args.index, force=args.force)
        if args.skip_certify:
            return 0
    bad = 0
    for c in conds:
        try:
            table, verdicts = derive(index, args.suite, c)
        except Exception as exc:  # noqa: BLE001 — sum-to-full failures surface here and must be a verdict
            print(f"\n== {c}\n   ⛔ gate sum-to-full / cache validation FAILED: {type(exc).__name__}: {exc}")
            bad += 1
            continue
        comp_ok, field_ok = report(c, verdicts)
        if comp_ok:
            out = args.out or (args.suite / "oracle_cache" / c / "slot_truth.npz")
            field = [v for v in verdicts if v["gate"] == "gate gdna-field-uniformity" and "ref" in v]
            tested = bool(field) and all(not v["vacuous"] for v in field)
            table["field_tested"] = tested
            table["field_certified"] = tested and field_ok
            table["field_ref"] = np.array([v["ref"] for v in field], dtype=np.int64)
            table["field_verdict"] = np.array([
                "untested" if v["vacuous"] else "passed" if v["ok"] else "failed" for v in field
            ], dtype="U8")
            publish_npz(out, {k: v for k, v in table.items() if k != "condition"})
            if not field_ok:
                level = "COMPOSITION only (field gate failed)"
            elif not tested:
                level = "COMPOSITION only (no complete field check)"
            else:
                level = "COMPOSITION + FIELD"
            print(f"   → table written [{level}]: {out}")
        if not comp_ok:
            bad += 1
            print("   ⛔ NOT CERTIFIED — no table written. Fix the gate, not the gate's bound.")
        elif not field_ok and not args.allow_composition_only:
            bad += 1
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
