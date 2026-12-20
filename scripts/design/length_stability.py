"""Check whether changing length units alters fractional assignments.

Run the ordinary scanner and calibration once. At the EM boundary multiply every
RNA and genomic length by t and divide the intergenic rate by t. At any fixed
state this divides every candidate weight by the same number. In exact arithmetic
the posterior fractions and the share updates are invariant. Measure variation
in the final counts, including iteration limits and changes in stopping behavior.

Use a separate process for each invocation. The probe intercepts one solver batch
and retains coverage weights until the last solve. It writes only JSON to stdout.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import sys
from typing import get_args
from unittest.mock import patch

import numpy as np
import pandas as pd

from rigel.config import BamScanConfig, CalibrationConfig, EMConfig, EMMode, PipelineConfig
from rigel.estimator import AbundanceEstimator, TranscriptGeometry

FACTORS = (1.0, 1.0 + 1e-12, 1.0 - 1e-12, 0.5, 2.0)


def config(mode: EMMode, iterations: int, threads: int) -> PipelineConfig:
    if threads < 1:
        raise ValueError("--threads must be positive")
    return PipelineConfig(
        scan=BamScanConfig(total_threads=threads),
        calibration=CalibrationConfig(n_threads=threads),
        em=EMConfig(
            mode=mode, iterations=iterations, n_threads=threads, assignment_mode="fractional"
        ),
        emit_locus_stats=True,
    )


def movement(delta, labels):
    """Measure absolute differences or the range across the entire grid."""
    d = np.abs(delta)
    top = int(np.argmax(d)) if d.size else None
    maximum = float(d[top]) if top is not None else 0.0
    return dict(
        maximum=maximum,
        l1=float(d.sum()),
        at_least_one=int((d >= 1).sum()),
        worst=str(labels[top]) if maximum else None,
    )


def _status(profile):
    if profile["squarem_stop_reason"] == "not_run":
        return profile["map_stop_reason"], profile["map_iterations"]
    return profile["squarem_stop_reason"], profile["squarem_iterations"]


def _scaled(data, factor, *, rate=False):
    with np.errstate(over="raise", under="raise", invalid="raise"):
        out = np.divide(data, factor) if rate else np.multiply(data, factor)
    if not np.isfinite(out).all() or np.any(out < 0):
        raise ValueError("invalid scaled length or rate")
    return out


def _refit(estimator, nascent, factor):
    # The displayed TPM lengths and all deterministic counts stay fixed.
    geometry = TranscriptGeometry(
        estimator.effective_lengths, _scaled(estimator._t_eff_len_em, factor)
    )
    fit = AbundanceEstimator(
        estimator.num_transcripts,
        em_config=estimator.em_config,
        geometry=geometry,
        is_synthetic=nascent,
    )
    fit.unambig_counts[:] = estimator.unambig_counts
    return fit


def _grid(
    solve,
    index,
    estimator,
    parts,
    *args,
    gdna_eff_len,
    intergenic_rate,
    consume_coverage,
    **options,
):
    tx = index.t_df
    if not np.array_equal(tx.t_index, np.arange(estimator.num_transcripts)):
        raise ValueError("transcripts must be in index order")
    nascent = tx.is_synthetic.to_numpy(bool)
    genes, gene_ids = pd.factorize(tx.g_id[~nascent], sort=True)
    if (genes < 0).any():
        raise ValueError("missing gene ID")
    labels = dict(
        annotated=tx.t_id[~nascent].to_numpy(),
        gene=gene_ids,
        nascent=tx.t_id[nascent].to_numpy(),
        gdna=[p.locus_id for p in parts],
        intergenic=["total"],
    )
    counts = {key: [] for key in labels}
    fits = []
    for t in FACTORS:
        # Return the initial unmodified solution to the pipeline. Give each
        # perturbation independent EM outputs, with identical direct assignments.
        fit = estimator if t == 1.0 else _refit(estimator, nascent, t)
        result = solve(
            fit,
            parts,
            *args,
            gdna_eff_len=_scaled(gdna_eff_len, t),
            intergenic_rate=float(_scaled(intergenic_rate, t, rate=True)),
            consume_coverage=consume_coverage and t == FACTORS[-1],
            **options,
        )
        profile = fit.locus_stats
        if not profile or [p["locus_idx"] for p in profile] != list(range(len(parts))):
            raise ValueError("incomplete solver profile")
        stops, updates = zip(*map(_status, profile), strict=True)
        if t == 1.0:
            original = result
            reference_stops, reference_updates = stops, updates
        total = fit.t_counts.sum(axis=1)
        values = dict(
            annotated=total[~nascent],
            gene=np.bincount(genes, weights=total[~nascent]),
            nascent=total[nascent],
            gdna=result[2],
            intergenic=np.array([fit.gdna_intergenic_em_count]),
        )
        changes = {}
        for key, data in values.items():
            if len(data) != len(labels[key]) or not np.isfinite(data).all() or (data < 0).any():
                raise ValueError(f"invalid {key} counts at scale {t}")
            counts[key].append(data)
            changes[key] = movement(data - counts[key][0], labels[key])
        fits.append(
            dict(
                factor=t,
                stops=Counter(stops),
                assigned_em=float(fit.em_counts.sum() + result[0] + fit.gdna_intergenic_em_count),
                changed_stops=int(np.count_nonzero(np.not_equal(stops, reference_stops))),
                changed_updates=int(np.count_nonzero(np.not_equal(updates, reference_updates))),
                changes=changes,
            )
        )
    spans = {key: movement(np.ptp(rows, axis=0), labels[key]) for key, rows in counts.items()}
    return original, dict(
        loci=len(parts), units=sum(len(p.offsets) - 1 for p in parts), fits=fits, spans=spans
    )


def measure(bam, index, cfg):
    """Keep the original fit and a summary of the perturbed fits, never the partitions."""
    from rigel.pipeline import run_pipeline

    if cfg.em.assignment_mode != "fractional" or not cfg.emit_locus_stats:
        raise ValueError("expected fractional assignments with locus statistics")
    original = AbundanceEstimator.run_batch_locus_em_partitioned
    report = None

    def probe(estimator, parts, *args, **kwargs):
        nonlocal report
        if report is not None:
            raise ValueError("expected a single solver batch")
        out, report = _grid(original, index, estimator, parts, *args, **kwargs)
        return out

    with patch.object(AbundanceEstimator, "run_batch_locus_em_partitioned", probe):
        result = run_pipeline(bam, index, cfg)
    if report is None or not report["units"]:
        raise ValueError("no EM units to test")
    report.update(mode=cfg.em.mode, iterations=cfg.em.iterations, threads=cfg.em.n_threads)
    return result, report


def main(argv=None) -> int:
    from rigel.index import IndexLoadError, TranscriptIndex

    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--index", required=True, type=Path)
    parser.add_argument("--bam", required=True, type=Path, help="name-collated paired-end BAM")
    parser.add_argument("--mode", choices=get_args(EMMode), default="vbem")
    parser.add_argument("--iterations", type=int, default=1000)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument(
        "--max-span", type=float, help="fail if any count range exceeds this many fragments"
    )
    args = parser.parse_args(argv)
    if args.max_span is not None and not (0 <= args.max_span < math.inf):
        parser.error("--max-span must be finite and nonnegative")
    try:
        cfg = config(args.mode, args.iterations, args.threads)
        _, report = measure(args.bam, TranscriptIndex.load(args.index), cfg)
    except (IndexLoadError, ValueError, OSError, FloatingPointError) as error:
        parser.error(str(error))
    print(json.dumps(report, indent=2, allow_nan=False))
    if args.max_span is not None and any(
        r["maximum"] > args.max_span for r in report["spans"].values()
    ):
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
