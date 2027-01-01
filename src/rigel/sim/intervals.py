"""Interval helpers shared by the capture sampler and the probe designers: merging intervals, the annotated exons as
disjoint intervals, extending a probe over the sequence beside them, and projecting genomic blocks onto a transcript's
spliced coordinates."""

from __future__ import annotations

from bisect import bisect_left
from collections.abc import Iterable, Sequence

from ..transcript import Transcript
from ..types import Strand


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    """Sort and union overlapping/touching ``(start, end)`` intervals."""
    ordered = sorted(intervals)
    if not ordered:
        return []
    merged = [ordered[0]]
    for start, end in ordered[1:]:
        last_start, last_end = merged[-1]
        if start <= last_end:
            merged[-1] = (last_start, max(last_end, end))
        else:
            merged.append((start, end))
    return merged


def merged_exons(transcripts: Iterable[Transcript]) -> dict[str, list[tuple[int, int]]]:
    """Per reference, the annotated exons as disjoint ``(start, end)`` intervals in order; the synthetic nascent spans
    hold none."""
    by_ref: dict[str, list[tuple[int, int]]] = {}
    for t in transcripts:
        if not t.is_synthetic and t.ref is not None:
            by_ref.setdefault(str(t.ref), []).extend((int(e.start), int(e.end)) for e in t.exons)
    return {ref: merge_intervals(exons) for ref, exons in by_ref.items()}


def extend_between(
    start: int,
    end: int,
    reach: int,
    taken: Sequence[tuple[int, int]],
    ref_len: int | None = None,
) -> tuple[int, int]:
    """``[start, end)`` extended on either side by ``reach`` bases at most, over sequence that no interval in ``taken``
    holds: a side that lies inside one or touches it stays, and one that comes to one stops there. ``taken`` is disjoint
    and in order, as :func:`merge_intervals` gives it. ``ref_len`` is the reference's length, where it is known."""
    before = bisect_left(taken, (start,))  # the first interval that does not start before `start`
    floor = min(taken[before - 1][1], start) if before else 0
    after = bisect_left(taken, (end + 1,))  # the first interval that starts beyond `end`
    if after and taken[after - 1][1] > end:
        ceiling = end
    else:
        ceiling = taken[after][0] if after < len(taken) else ref_len
    far = end + reach
    return max(start - reach, floor), far if ceiling is None else min(far, ceiling)


def clip_blocks_to_transcript(
    transcript: Transcript, blocks: Sequence[tuple[int, int]]
) -> list[tuple[int, int]]:
    """The parts of genomic ``blocks`` inside ``transcript``'s exons, in strand-oriented transcript coordinates,
    merged only when both transcript coordinates and probe-relative coordinates are contiguous. A block need not be
    fully exonic: a probe hanging off an exon edge still binds the bases that are there, while unhybridized internal
    probe bases across an alternative splice site keep the flanking parts separate."""
    ordered = merge_intervals(blocks)
    if not ordered:
        return []
    probe_len = sum(block_end - block_start for block_start, block_end in ordered)
    tx_len = int(transcript.length or transcript.compute_length())
    pieces: list[tuple[int, int, int, int]] = []
    probe_offset = 0
    for block_start, block_end in ordered:
        consumed = 0
        for exon in transcript.exons:
            lo = max(block_start, exon.start)
            hi = min(block_end, exon.end)
            if lo < hi:
                tx_start = consumed + (lo - exon.start)
                tx_end = consumed + (hi - exon.start)
                probe_start = probe_offset + (lo - block_start)
                probe_end = probe_offset + (hi - block_start)
                if transcript.strand == Strand.NEG:
                    tx_start, tx_end = tx_len - tx_end, tx_len - tx_start
                    probe_start, probe_end = probe_len - probe_end, probe_len - probe_start
                pieces.append((tx_start, tx_end, probe_start, probe_end))
            consumed += exon.end - exon.start
        probe_offset += block_end - block_start

    if not pieces:
        return []
    pieces.sort()
    merged: list[tuple[int, int, int, int]] = [pieces[0]]
    for tx_start, tx_end, probe_start, probe_end in pieces[1:]:
        last_tx_start, last_tx_end, last_probe_start, last_probe_end = merged[-1]
        if tx_start == last_tx_end and probe_start == last_probe_end:
            merged[-1] = (last_tx_start, tx_end, last_probe_start, probe_end)
        else:
            merged.append((tx_start, tx_end, probe_start, probe_end))
    return [(tx_start, tx_end) for tx_start, tx_end, _, _ in merged]
