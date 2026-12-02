"""Interval helpers shared by the capture sampler and the probe designer: merging intervals, and projecting genomic
blocks onto a transcript's spliced coordinates."""

from __future__ import annotations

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
