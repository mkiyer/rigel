"""Exon-level probe panel builders for physical capture simulations.

Generates genomic probe intervals (and standard BED12 files readable by :class:`.sampler.CaptureSampler`)
for full-exon tiling, central-only interior probes, partial-exon coverage, and flanking overhang designs.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

from ...transcript import Transcript
from ..intervals import extend_between, merged_exons

__all__ = ["design_exon_probes", "write_bed12_probes"]


def _is_valid_int(value: object) -> bool:
    return not isinstance(value, bool) and isinstance(value, (int, np.integer))


def _tile_interval(start: int, end: int, probe_length: int) -> list[tuple[int, int]]:
    """Tile ``[start, end)`` end-to-end with contiguous probes of up to ``probe_length`` bp."""
    length = end - start
    if length <= probe_length:
        return [(start, end)]
    out: list[tuple[int, int]] = []
    pos = start
    while pos < end:
        hi = min(pos + probe_length, end)
        out.append((pos, hi))
        pos = hi
    return out


def design_exon_probes(
    transcripts: Sequence[Transcript],
    *,
    layout: str = "full",
    probe_length: int = 120,
    coverage_fraction: float | tuple[float, float] | None = None,
    min_partial_exon_bp: int = 0,
    overhang_bp: int = 0,
    ref_lengths: Mapping[str, int] | None = None,
    capture_fraction: float = 1.0,
    seed: int = 42,
) -> list[tuple[str, int, int]]:
    """Design genomic exon probes for one of three physical layouts.

    Parameters
    ----------
    transcripts : Sequence[Transcript]
        Annotated transcripts (synthetic nascent rows are ignored).
    layout : {"full", "central", "partial"}
        - ``"full"``: tile each selected merged exon end-to-end in chunks of ``probe_length``.
        - ``"central"``: place one centered probe inside each selected merged exon whose length is
          at least ``min_partial_exon_bp`` (width from ``probe_length`` and/or ``coverage_fraction``),
          keeping probes away from exon boundaries on long exons.
        - ``"partial"``: cover only a contiguous sub-span of fraction ``coverage_fraction`` (a fixed
          float in ``(0, 1]`` or a ``(lo, hi)`` range drawn uniformly per exon) on each selected
          merged exon of length ``>= min_partial_exon_bp``, leaving shorter exons fully tiled. Where
          the sub-span lies is drawn too, any place in the exon as likely as another.
    probe_length : int
        Probe width in bp (positive integer).
    coverage_fraction : float, tuple[float, float], or None
        Required for ``layout="partial"``; optional for ``layout="central"``; refused for ``"full"``.
    min_partial_exon_bp : int
        Minimum merged exon length (bp) subjected to central or partial cropping.
    overhang_bp : int
        Flanking overhang (bp) of the probes at an exon's two ends into the sequence beside it. A probe's
        end inside an exon stays where it is, so no tile is widened over its neighbour, and an overhang
        ends where the next exon begins, so none covers a base of any annotated exon.
    ref_lengths : Mapping[str, int] or None
        Optional reference lengths for clamping overhanging probes.
    capture_fraction : float
        Fraction of merged exons selected to receive probes, in ``[0, 1]``.
    seed : int
        Seed of the exon selection and of the partial sub-spans' widths and places.

    Returns
    -------
    list[tuple[str, int, int]]
        Sorted, deduplicated ``(ref, start, end)`` genomic probe intervals.
    """
    if layout not in ("full", "central", "partial"):
        raise ValueError(f"layout must be 'full', 'central', or 'partial'; got {layout!r}")
    if not _is_valid_int(probe_length) or int(probe_length) < 1:
        raise ValueError(f"probe_length must be a positive integer; got {probe_length!r}")
    if not _is_valid_int(min_partial_exon_bp) or int(min_partial_exon_bp) < 0:
        raise ValueError(
            f"min_partial_exon_bp must be a non-negative integer; got {min_partial_exon_bp!r}"
        )
    if not _is_valid_int(overhang_bp) or int(overhang_bp) < 0:
        raise ValueError(f"overhang_bp must be a non-negative integer; got {overhang_bp!r}")
    if not (np.isfinite(float(capture_fraction)) and 0.0 <= float(capture_fraction) <= 1.0):
        raise ValueError(f"capture_fraction must be finite in [0, 1]; got {capture_fraction!r}")
    if not _is_valid_int(seed) or int(seed) < 0:
        raise ValueError(f"seed must be a non-negative integer; got {seed!r}")

    frac_range: tuple[float, float] | None = None
    if coverage_fraction is not None:
        if layout == "full":
            raise ValueError("coverage_fraction is not used when layout='full'")
        if isinstance(coverage_fraction, tuple):
            if len(coverage_fraction) != 2:
                raise ValueError(
                    f"coverage_fraction range must be a (lo, hi) pair; got {coverage_fraction!r}"
                )
            lo_f, hi_f = float(coverage_fraction[0]), float(coverage_fraction[1])
            if not (np.isfinite(lo_f) and np.isfinite(hi_f) and 0.0 < lo_f <= hi_f <= 1.0):
                raise ValueError(
                    f"coverage_fraction range must satisfy 0 < lo <= hi <= 1; got {coverage_fraction!r}"
                )
            frac_range = (lo_f, hi_f)
        else:
            f_val = float(coverage_fraction)
            if not (np.isfinite(f_val) and 0.0 < f_val <= 1.0):
                raise ValueError(
                    f"coverage_fraction must be finite in (0, 1]; got {coverage_fraction!r}"
                )
            frac_range = (f_val, f_val)
    elif layout == "partial":
        raise ValueError("coverage_fraction is required when layout='partial'")

    if layout == "full" and int(min_partial_exon_bp) != 0:
        raise ValueError("min_partial_exon_bp is not used when layout='full'")

    merged = merged_exons(transcripts)
    all_exons: list[tuple[str, int, int]] = [
        (ref, start, end) for ref in sorted(merged) for start, end in merged[ref]
    ]
    if not all_exons or float(capture_fraction) <= 0.0:
        return []

    rng = np.random.default_rng(int(seed))
    if float(capture_fraction) < 1.0:
        n_keep = max(1, int(round(len(all_exons) * float(capture_fraction))))
        chosen = sorted(rng.choice(len(all_exons), size=n_keep, replace=False).tolist())
        selected = [all_exons[i] for i in chosen]
    else:
        selected = all_exons

    p_len = int(probe_length)
    min_ex = int(min_partial_exon_bp)
    delta = int(overhang_bp)
    raw: list[tuple[str, int, int]] = []
    for ref, start, end in selected:
        length = end - start
        if layout == "full" or length < min_ex:
            pieces = _tile_interval(start, end, p_len)
        elif layout == "central":
            if frac_range is not None:
                frac = (
                    frac_range[0]
                    if frac_range[0] == frac_range[1]
                    else float(rng.uniform(frac_range[0], frac_range[1]))
                )
                w = min(length, p_len, max(1, int(round(length * frac))))
            else:
                w = min(length, p_len)
            c_start = start + (length - w) // 2
            pieces = [(c_start, c_start + w)]
        else:
            assert frac_range is not None
            frac = (
                frac_range[0]
                if frac_range[0] == frac_range[1]
                else float(rng.uniform(frac_range[0], frac_range[1]))
            )
            w = min(length, max(1, int(round(length * frac))))
            p_start = start + int(rng.integers(length - w + 1))
            pieces = _tile_interval(p_start, p_start + w, p_len)

        ref_len = int(ref_lengths[ref]) if ref_lengths is not None and ref in ref_lengths else None
        raw.extend((ref, *extend_between(lo, hi, delta, merged[ref], ref_len)) for lo, hi in pieces)

    return sorted(set(raw))


def write_bed12_probes(probes: Sequence[tuple[str, int, int]], path: str | Path) -> Path:
    """Write single-block genomic ``(ref, start, end)`` probes as a 12-column BED12 file."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as handle:
        for idx, (ref, start, end) in enumerate(probes):
            lo, hi = int(start), int(end)
            if hi <= lo or lo < 0:
                raise ValueError(f"invalid probe interval ({ref!r}, {lo}, {hi})")
            size = hi - lo
            row = (ref, lo, hi, f"p{idx}", 0, "+", lo, hi, 0, 1, size, 0)
            handle.write("\t".join(str(v) for v in row) + "\n")
    return out
