"""Transform a :class:`ReportSubstrate` into the render-ready view model: a JSON-serializable dict the front end
only lays out, so no logic runs in the browser.

Every value is a raw number the front end formats by its tag (``fmtValue``), so tooltips, tables, charts and the
headline tiles' notes, which are lists of text and values, share one formatting; only labels are text here, and some
table cells are rounded here to bound the page. Every tile cut, table cap and rounding is ``CONSTANTS.qc``'s. The
summary is read only through :class:`~rigel.report.substrate.SummaryReader`."""

from __future__ import annotations

import numpy as np
import pandas as pd

from ..config import CONSTANTS
from ..strand_model import weakly_stranded
from .specs import fl_label
from .substrate import ReportSubstrate, SubstrateError, SummaryReader

# Categorical colour slots of the palette; the front end resolves them to colours per theme.
_C = {i: f"f{i}" for i in range(1, 9)}

#: The ``gene_quant`` columns the gene table shows, in order.
GENE_COLUMNS = (
    "gene_name",
    "gene_id",
    "gene_type",
    "ref",
    "strand",
    "tpm",
    "count",
    "effective_length",
    "n_transcripts",
)


def _pct(numer: float, denom: float) -> float:
    return (numer / denom) if denom else 0.0


def _capture(summary: SummaryReader) -> dict:
    """Calibration's capture result: the physical intergenic bulk density (fragments per bp, or ``None`` when
    unavailable), the power that gDNA's readings are raised to (``weight``, 0 to 1), the saturated levels of gDNA and of RNA
    over the uncaptured background (``1.0``), as applied, the chance that the readings are capture (``chance``),
    whether exon ends were raised (``exons_raised``), spliced junction evidence (``junction_evidence``), and the
    headline capture label (``Seen on the exons``, ``Seen in the RNA alone``, or ``Not seen``, each at the model's
    Bayes even-odds line 0.5)."""
    cal, response = summary["calibration"], summary["calibration.capture_response"]
    shared = response["alike"] + (1.0 - response["alike"]) * response["part"]
    saturation = float(cal["gdna_capture_saturation"])
    weight = float(cal["gdna_capture_weight"])
    chance = float(response["chance"])
    raw_raised = response.get("exons_raised")
    exons_raised = None if raw_raised is None else float(raw_raised)
    raw_je = response.get("junction_evidence")
    junction_evidence = None if raw_je is None else float(raw_je)
    if weight <= 0.0:
        detection = "Not seen"
    elif exons_raised is not None and exons_raised >= 0.5:
        detection = "Seen on the exons"
    elif chance >= 0.5:
        detection = "Seen in the RNA alone"
    else:
        detection = "Not seen"
    return {
        "bulk_density": cal["gdna_bulk_density"],
        "weight": weight,
        "saturation": saturation,
        "rna_saturation": saturation**shared,
        "chance": chance,
        "exons_raised": exons_raised,
        "junction_evidence": junction_evidence,
        "detection": detection,
    }


def _verdicts(summary: SummaryReader) -> list[dict]:
    """Headline QC tiles: mapping, strandedness, gDNA, usable fragments and calibration's capture result."""
    return [
        _mapping_tile(summary),
        _strandedness_tile(summary),
        _gdna_tile(summary),
        _usable_tile(summary),
        _capture_tile(_capture(summary)),
    ]


def _tile(k: str, icon: str, v, fmt: str, s: str, n: list) -> dict:
    """One headline tile: its label, icon, value and the value's format, status and note. The note is a list of parts,
    each text or a ``{"v", "fmt"}`` value, which the front end formats as it formats every value."""
    return {"k": k, "icon": icon, "v": v, "fmt": fmt, "s": s, "n": n}


def _grade(value: float, good: float, warning: float, *, higher_is_better: bool) -> str:
    """``good``, ``warning`` or ``critical``: *value* against the two cuts. A higher-is-better value passes a cut at
    or above it, a lower-is-better one strictly below it."""

    def passes(cut: float) -> bool:
        return value >= cut if higher_is_better else value < cut

    if passes(good):
        return "good"
    return "warning" if passes(warning) else "critical"


def _mapping_tile(summary: SummaryReader) -> dict:
    qc = CONSTANTS.qc
    aln = summary["alignment_stats"]
    total, mapped = aln["total_reads"], aln["mapped_reads"]
    rate = _pct(mapped, total)
    status = _grade(rate, qc.mapping_rate_good, qc.mapping_rate_warning, higher_is_better=True)
    note = [{"v": mapped, "fmt": "int"}, " of ", {"v": total, "fmt": "int"}, " reads mapped"]
    return _tile("Mapping rate", "check", rate, "pct", status, note)


def _strandedness_tile(summary: SummaryReader) -> dict:
    """The strand model's own verdict, whether its strands are informative, and whether they carry enough information
    (:func:`~rigel.strand_model.weakly_stranded`)."""
    strand = summary["strand_model"]
    if strand["strand_live"]:
        label = "Reverse (R1−)" if not strand["read1_sense"] else "Forward (R1+)"
        status = "warning" if weakly_stranded(strand["strand_specificity"]) else "good"
    else:
        status, label = "warning", "Unstranded"
    note = [
        {"v": strand["strand_specificity"], "fmt": "pct"},
        f" strand-specific · {_protocol(strand)}",
    ]
    return _tile("Strandedness", "arrow", label, "text", status, note)


def _gdna_tile(summary: SummaryReader) -> dict:
    qc = CONSTANTS.qc
    fraction = summary["quantification"]["fraction_gdna"]
    status = _grade(
        fraction, qc.gdna_fraction_good, qc.gdna_fraction_warning, higher_is_better=False
    )
    return _tile(
        "gDNA contamination",
        "warn",
        fraction,
        "pct",
        status,
        ["EM-corrected; incl. unspliced intergenic"],
    )


def _usable_tile(summary: SummaryReader) -> dict:
    """The genic fragments, the ones the quantifier can assign to RNA."""
    frag = summary["fragment_stats"]
    total, genic = frag["total"], frag["genic"]
    rate = _pct(genic, total)
    status = "good" if rate >= CONSTANTS.qc.genic_fraction_good else "warning"
    return _tile(
        "Usable fragments",
        "check",
        genic,
        "count",
        status,
        [{"v": rate, "fmt": "pct"}, " genic of ", {"v": total, "fmt": "count"}],
    )


def _capture_tile(capture: dict) -> dict:
    """Capture is descriptive: a captured library is neither good nor bad, so the tile is neutral ("info")."""
    if capture["weight"] <= 0.0:
        note = ["no capture read, lengths not corrected; with little gDNA it may not show"]
        return _tile("Capture", "target", "Not seen", "text", "info", note)
    note: list = []
    if capture["exons_raised"] is not None:
        note += ["chance exons are raised ", {"v": capture["exons_raised"], "fmt": "pct"}, " · "]
    note += [
        {"v": capture["chance"], "fmt": "pct"},
        " gDNA correction applied; enrichment ",
        {"v": capture["saturation"], "fmt": "times"},
        ", of RNA ",
        {"v": capture["rna_saturation"], "fmt": "times"},
    ]
    if capture["bulk_density"] is not None:
        note += [" · bulk ", {"v": capture["bulk_density"], "fmt": "g4"}, " fragments/bp"]
    else:
        note += [" (no intergenic bulk)"]
    return _tile("Capture", "target", capture["detection"], "text", "info", note)


def _alignment(summary: SummaryReader) -> dict:
    a = summary["alignment_stats"]
    # Records (individual BAM alignment records).
    total = a["total_reads"]
    mapped = a["mapped_reads"]
    # Read pairs, one outcome each, summing to the total: the read fate's one denominator.
    pairs = summary["read_pairs"]
    n_pairs = pairs["total"]
    unique = summary["read_pairs.placed"]["unique"]
    multi = summary["read_pairs.placed"]["multimapping"]
    withheld = sum(v or 0 for v in summary["read_pairs.withheld"].values())
    copies = pairs["excluded_duplicates"]
    excluded = pairs["excluded"] - copies
    by_option = pairs["excluded_by_option"]

    fate = [
        {"label": "Placed, unique", "value": unique, "cls": _C[1]},
        {"label": "Placed, multimapping", "value": multi, "cls": _C[3]},
        {"label": "Withheld", "value": withheld, "cls": _C[6]},
        {"label": "Duplicates", "value": copies, "cls": _C[7]},
        {"label": "Unmapped or QC-failed", "value": excluded, "cls": "fmuted"},
        {"label": "Excluded: multimapping", "value": by_option, "cls": _C[5]},
    ]
    fate = [seg for seg in fate if seg["value"] > 0]

    kpis = [
        {"l": "Read pairs", "v": n_pairs, "fmt": "count"},
        {"l": "Placed", "v": _pct(unique + multi, n_pairs), "fmt": "pct"},
        {"l": "Multimapping", "v": _pct(multi, n_pairs), "fmt": "pct"},
        {"l": "Alignment records", "v": total, "fmt": "count"},
        {"l": "Duplicates", "v": _pct(a["duplicate_reads"], total), "fmt": "pct"},
    ]
    # The table shows both units, read pairs and alignment records, each labelled.
    rows = [
        ["Read pairs", n_pairs, 1.0 if n_pairs else 0.0],
        ["  placed, unique", unique, _pct(unique, n_pairs)],
        ["  placed, multimapping", multi, _pct(multi, n_pairs)],
        ["  withheld", withheld, _pct(withheld, n_pairs)],
        ["  duplicates", copies, _pct(copies, n_pairs)],
        ["  unmapped or QC-failed", excluded, _pct(excluded, n_pairs)],
        ["  excluded: multimapping", by_option, _pct(by_option, n_pairs)],
        ["Alignment records", total, 1.0 if total else 0.0],
        ["  mapped", mapped, _pct(mapped, total)],
        ["  secondary", a["secondary_reads"], _pct(a["secondary_reads"], total)],
        ["  supplementary", a["supplementary_reads"], _pct(a["supplementary_reads"], total)],
        ["  flagged proper pair", a["proper_pairs"], _pct(a["proper_pairs"], total)],
        ["  duplicates", a["duplicate_reads"], _pct(a["duplicate_reads"], total)],
        ["  QC-fail", a["qc_fail_reads"], _pct(a["qc_fail_reads"], total)],
    ]
    return {"kpis": kpis, "fate": fate, "table": rows}


def _fragments(summary: SummaryReader) -> dict:
    f = summary["fragment_stats"]
    total = f["total"]
    genic = f["genic"]
    inter = f["intergenic"]
    sp = summary["fragment_stats.splice"]
    spliced = sum(sp[k] for k in ("spliced_annotated", "spliced_implicit"))

    ctx = [
        {"label": "Genic", "value": genic, "cls": _C[1]},
        {"label": "Intergenic", "value": inter, "cls": _C[3]},
    ]
    splice_bar = [
        {"label": "Unspliced", "value": sp["unspliced"], "cls": "fmuted"},
        {"label": "Annotated", "value": sp["spliced_annotated"], "cls": _C[1]},
        {"label": "Implicit", "value": sp["spliced_implicit"], "cls": _C[2]},
    ]
    kpis = [
        {"l": "Fragments", "v": total, "fmt": "count"},
        {"l": "Genic", "v": _pct(genic, total), "fmt": "pct"},
        {"l": "Intergenic", "v": _pct(inter, total), "fmt": "pct"},
        {"l": "Spliced", "v": spliced, "fmt": "count"},
    ]
    return {"kpis": kpis, "ctx": ctx, "splice": splice_bar}


def _protocol(strand: dict) -> str:
    """The library protocol's name, the strand model's one verdict: from which read the RNA strand follows where the
    strands are informative, and unstranded where they are not, whatever orientation the fit gives."""
    if not strand["strand_live"]:
        return "unstranded"
    return "R1-sense" if strand["read1_sense"] else "R1-antisense"


def _strand(summary: SummaryReader) -> dict:
    s = summary["strand_model"]
    d = summary["strand_model.diagnostics"]
    low, high = s["ci_95"]
    exonic = d["exonic_all_specificity"]
    return {
        "spec": s["strand_specificity"],
        # the orientation diagram is drawn for a live directional call only
        "live": bool(s["strand_live"]),
        "read1_sense": bool(s["read1_sense"]),
        "protocol": _protocol(s),
        "exonic_all_spec": exonic,
        "contamination_gap": d["contamination_gap"],
        "kpis": [
            {"l": "P(R1 sense)", "v": s["p_r1_sense"], "fmt": "float3"},
            {"l": "Specificity", "v": s["strand_specificity"], "fmt": "float3"},
            {"l": "95% CI", "v": (high - low) / 2, "fmt": "pm4"},
            {"l": "Exonic (all)", "v": exonic, "fmt": "float3"},
        ],
    }


def _fragment_length(summary: SummaryReader) -> dict:
    """The summary table, one row per category in the order ``rigel quant`` wrote them: the category, its
    statistics, and the label it shows."""
    table = []
    for cat, d in summary["fragment_length.*"].items():
        table.append(
            [
                cat,
                d["n_observations"],
                d["mean"],
                d["std"],
                d["median"],
                d["mode"],
                round(d["overflow_fraction"] * 100, CONSTANTS.qc.overflow_percent_decimals),
                fl_label(cat),
            ]
        )
    return {"table": table}


def _short_rna_tpm(quant_df: pd.DataFrame | None) -> dict | None:
    """Share of annotated TPM and fragments held by short transcripts, those whose ``effective_length``, which ``tpm``
    divides by, is at most the cutoff. ``tpm_cond_share``, where the run has the column, is the share of ``tpm_cond``
    that these same transcripts hold: they are chosen by ``tpm``'s length and not by ``tpm_cond``'s own, which is longer."""
    if quant_df is None or quant_df.empty:
        return None
    if not {"effective_length", "tpm", "count"} <= set(quant_df.columns):
        return None
    cutoff = float(CONSTANTS.qc.short_transcript_eff_len_bp)
    eff = quant_df["effective_length"].to_numpy(dtype="float64")
    tpm = quant_df["tpm"].to_numpy(dtype="float64")
    cnt = quant_df["count"].to_numpy(dtype="float64")
    short_mask = (eff <= cutoff) & (cnt > 0.0)
    total_tpm = float(tpm.sum())
    total_count = float(cnt.sum())
    short_tpm = float(tpm[short_mask].sum())
    short_count = float(cnt[short_mask].sum())
    out = {
        "cutoff_bp": cutoff,
        "n_transcripts": int(short_mask.sum()),
        "tpm_share": _pct(short_tpm, total_tpm),
        "count_share": _pct(short_count, total_count),
        "count": short_count,
    }
    if "tpm_cond" in quant_df.columns:
        tpm_cond = quant_df["tpm_cond"].to_numpy(dtype="float64")
        finite = np.isfinite(tpm_cond)
        total_cond = float(tpm_cond[finite].sum())
        short_cond = float(tpm_cond[short_mask & finite].sum())
        out["tpm_cond_share"] = _pct(short_cond, total_cond)
    return out


def _quant(summary: SummaryReader, quant_df: pd.DataFrame | None = None) -> dict:
    q = summary["quantification"]
    annotated = q["count_annotated"]
    nascent = q["count_nascent"]
    gdna_em = q["count_gdna_em"]
    # every intergenic fragment is gDNA: unspliced, since a spliced one the scan keeps has a transcript. The pool is
    # summary.json's own, which holds the EM's share of the multimappers at their intergenic alignments beside the
    # fragments that reach no transcript, so the four pools add to its three
    inter = q["count_intergenic"]
    pools = [
        {"label": "Annotated transcripts", "value": annotated, "cls": _C[1]},
        {"label": "Nascent RNA", "value": nascent, "cls": _C[2]},
        {"label": "gDNA (EM)", "value": gdna_em, "cls": _C[8]},
        {"label": "Intergenic gDNA", "value": inter, "cls": _C[3]},
    ]
    table = [
        [
            "Annotated transcripts",
            annotated,
            q["fraction_annotated"],
            "every reference transcript, single-exon included",
        ],
        [
            "Nascent RNA",
            nascent,
            q["fraction_nascent"],
            "Rigel's synthetic spans, which model the unspliced RNA of multi-exon transcripts",
        ],
        [
            "gDNA (EM)",
            gdna_em,
            q["fraction_gdna_em"],
            "genic fragments the EM assigns to gDNA",
        ],
        [
            "Intergenic gDNA",
            inter,
            q["fraction_intergenic"],
            "no annotation overlap; gDNA by construction",
        ],
    ]
    rna_share = q["fraction_annotated"] + q["fraction_nascent"]
    kpis = [
        {"l": "Transcripts", "v": q["n_transcripts"], "fmt": "count"},
        {"l": "Genes", "v": q["n_genes"], "fmt": "count"},
        {"l": "Loci", "v": q["n_loci"], "fmt": "count"},
        {"l": "Annotated transcripts", "v": annotated, "fmt": "count"},
        {"l": "Nascent RNA", "v": nascent, "fmt": "count"},
    ]
    short_rna = _short_rna_tpm(quant_df)
    if short_rna is not None:
        kpis.append(
            {
                "l": f"TPM on transcripts with an effective length ≤ {short_rna['cutoff_bp']:g}",
                "v": short_rna["tpm_share"],
                "fmt": "pct",
            }
        )
        if "tpm_cond_share" in short_rna:
            kpis.append(
                {
                    "l": "tpm_cond on the same transcripts",
                    "v": short_rna["tpm_cond_share"],
                    "fmt": "pct",
                }
            )
    return {
        "pools": pools,
        "table": table,
        "rna_share": rna_share,
        "kpis": kpis,
        "short_rna": short_rna,
    }


def _text_cell(v) -> str:
    """A table text cell: missing values render blank rather than literal ``nan`` or ``None``."""
    return "" if pd.isna(v) else str(v)


def _genes(sub: ReportSubstrate) -> dict:
    """The gene table's rows: a gene's RNA is its annotated ``count``, since a nascent span belongs to no gene."""
    qc = CONSTANTS.qc
    gq = sub.gene_quant
    missing = [c for c in GENE_COLUMNS if c not in gq.columns]
    if missing:
        raise SubstrateError(f"gene_quant.feather lacks {missing}")
    has_tpm_cond = "tpm_cond" in gq.columns
    selected = [*GENE_COLUMNS, "tpm_cond"] if has_tpm_cond else list(GENE_COLUMNS)
    # Embed only expressed genes, capped to bound the HTML size; the rest stay in gene_quant.feather.
    df = gq.loc[gq["count"] > 0, selected].sort_values("tpm", ascending=False)
    total = len(df)
    truncated = total > qc.gene_table_rows
    df = df.head(qc.gene_table_rows)

    # Rows are built column-wise, not with iterrows.
    # each cell as the front end shows it: text, or a number to its decimals (NaN -> None for strict JSON)
    cast = {
        "tpm": lambda v: round(float(v), qc.tpm_decimals),
        "tpm_cond": lambda v: None if pd.isna(v) else round(float(v), qc.tpm_decimals),
        "count": lambda v: round(float(v), qc.count_decimals),
        "effective_length": lambda v: round(float(v), qc.length_decimals),
        "n_transcripts": int,
    }
    cols = [[cast.get(name, _text_cell)(v) for v in df[name].to_numpy()] for name in selected]
    rows = [list(r) for r in zip(*cols)]
    return {
        "rows": rows,
        "total": total,
        "shown": len(rows),
        "truncated": truncated,
        "has_tpm_cond": has_tpm_cond,
    }


def _calibration(summary: SummaryReader, track) -> dict:
    """Two panels' worth of data: 'enrichment' (calibration's capture result + its KPIs) and
    'density' (the genome track + per-reference table + its KPIs)."""
    cal = summary["calibration"]
    has_track = len(track) > 0

    # Enrichment panel KPIs (capture): intergenic bulk density is decoupled from capture field availability.
    capture = _capture(summary)
    enrichment_kpis: list[dict] = [
        {"l": "ρg bulk", "v": capture["bulk_density"], "fmt": "g4"}
        if capture["bulk_density"] is not None
        else {"l": "ρg bulk", "v": "None", "fmt": "text"},
        {"l": "Capture", "v": capture["detection"], "fmt": "text"},
    ]
    if capture["weight"] > 0.0:
        if capture["exons_raised"] is not None:
            enrichment_kpis.append(
                {"l": "Chance exons are raised", "v": capture["exons_raised"], "fmt": "pct"}
            )
        enrichment_kpis.append(
            {"l": "gDNA correction applied", "v": capture["chance"], "fmt": "pct"}
        )
        enrichment_kpis.append({"l": "Saturation × base", "v": capture["saturation"], "fmt": "g4"})

    # gDNA-density panel KPIs: calibration's library scalars, then the track's.
    density_kpis = [
        {"l": "Regions", "v": cal["n_regions"], "fmt": "count"},
        {"l": "ρg global", "v": cal["gdna_density_global"], "fmt": "g4"},
        {"l": "RNA sense", "v": cal["fraction_rna_sense"], "fmt": "float3"},
    ]
    if has_track:
        gf = track["fraction_gdna"].to_numpy(dtype="float64")
        cut = CONSTANTS.qc.region_gdna_fraction
        density_kpis.append({"l": "Mean gDNA fraction", "v": float(gf.mean()), "fmt": "pct"})
        density_kpis.append(
            {"l": f"Regions >{cut:.0%} gDNA", "v": int((gf > cut).sum()), "fmt": "count"}
        )

    ref_table = reference_table(track) if has_track else []
    return {
        "enrichment_kpis": enrichment_kpis,
        "density_kpis": density_kpis,
        "capture": capture,
        "ref_table": ref_table,
        # the genome track's reference cap, which its caption states
        "genome_track_refs": CONSTANTS.qc.genome_track_refs,
    }


def reference_table(track) -> list:
    """Per-reference gDNA summary of every reference, by gDNA count descending (the track facets only the top few).

    Rows are ``[ref, n_regions, count_gdna, mean_density, fraction_gdna]``. ``mean_density`` is the reference's gDNA
    count per bp (Σ gDNA count / Σ region length): a per-region median is 0 on most references.
    """
    qc = CONSTANTS.qc
    length = track["end"] - track["start"]
    if (length <= 0).any():
        # the track's regions are the index's, each of positive length: a region of none is a broken file
        raise SubstrateError("calibration_track.feather holds a region of no length")
    agg = (
        track.assign(_len=length)
        .groupby("ref", observed=True)
        .agg(
            n_regions=("start", "size"),
            count_gdna=("count_gdna", "sum"),
            count_rna=("count_rna", "sum"),
            len_bp=("_len", "sum"),
        )
    )
    agg["mean_density"] = (agg["count_gdna"] / agg["len_bp"]).fillna(0.0)
    agg["fraction_gdna"] = (agg["count_gdna"] / (agg["count_gdna"] + agg["count_rna"])).fillna(0.0)
    agg = agg.sort_values("count_gdna", ascending=False)
    return [
        [
            str(ref),
            int(v["n_regions"]),
            round(float(v["count_gdna"]), qc.count_decimals),
            float(v["mean_density"]),
            round(float(v["fraction_gdna"]), qc.fraction_decimals),
        ]
        for ref, v in agg.iterrows()
    ]


def _config(summary: SummaryReader) -> dict:
    cfg = summary[""]["configuration"]
    groups: dict[str, dict] = {}
    # top-level scalars first
    top = {k: v for k, v in cfg.items() if not isinstance(v, dict)}
    if top:
        groups["General"] = {k: _fmt_val(v) for k, v in top.items()}
    for key, val in cfg.items():
        if isinstance(val, dict):
            groups[key.capitalize()] = {k: _fmt_val(v) for k, v in val.items()}
    return groups


def _fmt_val(v) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if v is None:
        return "—"
    if isinstance(v, (list, tuple)):
        return ", ".join(str(x) for x in v) if v else "—"
    return str(v)


def build_view_model(sub: ReportSubstrate) -> dict:
    """Assemble the complete JSON-serializable view model for the report."""
    s = SummaryReader(sub.summary)
    top = s[""]
    return {
        "meta": {
            "sample": sub.sample_name,
            "index": s["command.arguments"]["index_dir"],
            "created": top["timestamp"],
            "version": top["rigel_version"],
            "schema_version": top["schema_version"],
        },
        "verdicts": _verdicts(s),
        "alignment": _alignment(s),
        "fragments": _fragments(s),
        "strand": _strand(s),
        "fl": _fragment_length(s),
        "quant": _quant(s, sub.quant),
        "calibration": _calibration(s, sub.calibration_track),
        "genes": _genes(sub),
        "config": _config(s),
    }
