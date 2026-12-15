#!/usr/bin/env python3
"""Genome-agnostic de novo rRNA GTF builder for Rigel (zero hardcoded coordinates).

Aligns canonical rRNA sequence(s) (e.g., NCBI GenBank KY962518.1 for human, BK000964.3 for mouse,
or any multi-FASTA of rRNA precursors/subunits) against ANY genome FASTA using minimap2, detects
full-length and assembly-truncated (contig-end or N-gap) copies on either strand automatically,
projects nested subunits through exact CIGAR alignments, deduplicates against an existing user GTF
(e.g., keeping GENCODE's existing 5.8S models), and emits single-exon sense (`rRNA`) + separately
labeled opposite-strand antisense (`rRNA_antisense`) GTF records.

Zero Python third-party dependencies (Python 3.12+ stdlib + minimap2 binary).
"""
from __future__ import annotations

import argparse
import bisect
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import BinaryIO, NamedTuple, Sequence, TextIO

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_ATTR_RE = re.compile(r'(\w+)\s+"([^"]+)"')


def _is_gzip(path: Path) -> bool:
    with path.open("rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def _open_in(path: Path) -> TextIO:
    return gzip.open(path, "rt", encoding="utf-8") if _is_gzip(path) else path.open("rt", encoding="utf-8")


def _open_in_bin(path: Path) -> BinaryIO:
    return gzip.open(path, "rb") if _is_gzip(path) else path.open("rb")


def _open_out(path: Path, *, compress: bool | None = None) -> TextIO:
    use_gz = (path.suffix.lower() == ".gz") if compress is None else compress
    return gzip.open(path, "wt", encoding="utf-8", compresslevel=6) if use_gz else path.open("wt", encoding="utf-8")


def _paths_alias(a: Path, b: Path) -> bool:
    """Return True if *a* and *b* refer to the same file (direct, symlink, or hardlink alias)."""
    # Resolve symlinks before interpreting "..", including for two missing outputs.
    if a.resolve() == b.resolve():
        return True
    try:
        if os.path.samestat(os.stat(a), os.stat(b)):
            return True
    except OSError:
        pass
    try:
        if os.path.samestat(os.lstat(a), os.lstat(b)):
            return True
    except OSError:
        pass
    return False


def _validate_io_paths(
    inputs: list[tuple[str, Path]],
    outputs: list[tuple[str, Path]],
) -> None:
    """Validate all input files exist and reject any input/output or output/output path alias."""
    for flag, inp in inputs:
        if not inp.is_file():
            sys.exit(f"Error: {flag} file not found: {inp}")
    for flag, out in outputs:
        if out.is_symlink() or (out.exists() and not out.is_file()):
            sys.exit(f"Error: {flag} requires a regular output file: {out}")
    for out_flag, out_path in outputs:
        for in_flag, in_path in inputs:
            if _paths_alias(out_path, in_path):
                sys.exit(
                    f"Error: {out_flag} ({out_path}) aliases input {in_flag} ({in_path}); "
                    "refusing to overwrite an input file"
                )
    for i, (flag_a, path_a) in enumerate(outputs):
        for flag_b, path_b in outputs[i + 1 :]:
            a, b = path_a.resolve(), path_b.resolve()
            if a in b.parents or b in a.parents:
                sys.exit(f"Error: an output is the parent of another output: {a}, {b}")
            if _paths_alias(path_a, path_b):
                sys.exit(
                    f"Error: {flag_a} ({path_a}) aliases {flag_b} ({path_b}); "
                    "output paths must be distinct"
                )


def _genome_lines(stream: BinaryIO):
    """Stream sequence chunks in both passes, including wrapped and unwrapped FASTA."""
    while block := stream.read(65536):
        # Most blocks contain only sequence. Strip whitespace in bulk so cost scales with
        # bases, independent of the number of wrapped lines. Keep record headers intact.
        if b">" not in block:
            yield block.translate(None, b" \t\r\n")
            continue
        for line in block.splitlines(keepends=True):
            if line.startswith(b">") and not line.endswith(b"\n"):
                line += stream.readline()
            yield line if line.startswith(b">") else line.translate(None, b" \t\r\n")


def _publish(staged: list[tuple[Path, Path]]) -> None:
    """Undo a partial commit on ordinary I/O failures. Preserve any failed restore for recovery."""
    backups: dict[Path, Path] = {}
    published: list[Path] = []
    try:
        # A hard link keeps the old inode available without copying a large reference.
        for tmp, dest in staged:
            if dest.exists():
                backup = tmp.with_name(tmp.name + ".previous")
                os.link(dest, backup)
                backups[dest] = backup
                shutil.copymode(backup, tmp)
        for tmp, dest in staged:
            os.replace(tmp, dest)
            published.append(dest)
    except BaseException as exc:
        for dest in reversed(published):
            old = backups.pop(dest, None)
            try:
                if old is None:
                    dest.unlink(missing_ok=True)
                else:
                    os.replace(old, dest)
            except OSError as failure:
                recovery = f" Recover the previous file from {old}." if old else ""
                exc.add_note(f"Could not restore {dest} ({failure}).{recovery}")
        raise
    finally:
        for backup in backups.values():
            backup.unlink(missing_ok=True)


def _copy_stream_with_lf_guard(fin: TextIO, fout: TextIO, *, ensure_trailing_lf: bool) -> None:
    """Stream *fin* into *fout* in bounded chunks, inserting a single LF before appended lines if needed."""
    saw_any = False
    last_char = ""
    while True:
        chunk = fin.read(8 << 20)
        if not chunk:
            break
        saw_any = True
        last_char = chunk[-1]
        fout.write(chunk)
    if ensure_trailing_lf and saw_any and last_char != "\n":
        fout.write("\n")


class WindowedSeq:
    """Bounded-memory sparse chromosome view storing only merged candidate-hit windows."""

    def __init__(self, chrom_len: int, windows: list[tuple[int, int, str]]):
        self.chrom_len = chrom_len
        self._windows = windows
        self._starts = [w[0] for w in windows]

    def __len__(self) -> int:
        return self.chrom_len

    def covers(self, lo: int, hi: int) -> bool:
        lo_c = max(0, lo)
        hi_c = min(self.chrom_len, hi)
        if hi_c <= lo_c:
            return True
        idx = bisect.bisect_right(self._starts, lo_c) - 1
        if idx >= 0:
            ws, we, _ = self._windows[idx]
            return ws <= lo_c and hi_c <= we
        return False

    def __getitem__(self, key: int | slice) -> str:
        if isinstance(key, int):
            if key < 0:
                key += self.chrom_len
            idx = bisect.bisect_right(self._starts, key) - 1
            if idx >= 0:
                ws, we, wseq = self._windows[idx]
                if ws <= key < we:
                    return wseq[key - ws]
            raise IndexError(f"Position {key} not covered by extracted sequence windows")
        if isinstance(key, slice):
            if key.step not in (None, 1):
                raise ValueError("WindowedSeq only supports contiguous step-1 slices")
            lo, hi, _ = key.indices(self.chrom_len)
            if hi <= lo:
                return ""
            idx = bisect.bisect_right(self._starts, lo) - 1
            if idx >= 0:
                ws, we, wseq = self._windows[idx]
                if ws <= lo and hi <= we:
                    return wseq[lo - ws : hi - ws]
            raise IndexError(f"Slice [{lo}:{hi}) not covered by extracted sequence windows")
        raise TypeError(f"Invalid key type: {type(key).__name__}")


def _merge_windows(intervals: list[tuple[int, int]], merge_dist: int = 1024) -> list[tuple[int, int]]:
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged: list[tuple[int, int]] = [ordered[0]]
    for s, e in ordered[1:]:
        ps, pe = merged[-1]
        if s <= pe + merge_dist:
            merged[-1] = (ps, max(pe, e))
        else:
            merged.append((s, e))
    return merged


def _extract_sequence_windows(
    genome_fa: Path,
    chrom_lengths: dict[str, int],
    hit_windows: dict[str, list[tuple[int, int]]],
) -> dict[str, WindowedSeq]:
    """Stream *genome_fa* once and extract only the requested small genomic windows per chromosome."""
    if not hit_windows:
        return {}
    merged_by_chrom = {c: _merge_windows(iv) for c, iv in hit_windows.items() if iv}
    if not merged_by_chrom:
        return {}
    out: dict[str, WindowedSeq] = {}
    cur_name: str | None = None
    cur_wins: list[tuple[int, int]] = []
    cur_bufs: list[list[bytes]] = []
    pos = 0
    w_idx = 0

    def _finalize_chrom() -> None:
        if cur_name is None or not cur_wins:
            return
        realized = [
            (ws, we, b"".join(buf).decode("ascii"))
            for (ws, we), buf in zip(cur_wins, cur_bufs)
        ]
        out[cur_name] = WindowedSeq(chrom_lengths.get(cur_name, pos), realized)

    with _open_in_bin(genome_fa) as fg:
        for raw_line in _genome_lines(fg):
            if raw_line.startswith(b">"):
                _finalize_chrom()
                cur_name = raw_line[1:].strip().split()[0].decode("utf-8", errors="replace")
                cur_wins = merged_by_chrom.get(cur_name, [])
                cur_bufs = [[] for _ in cur_wins]
                pos = 0
                w_idx = 0
            elif cur_wins:
                seq_b = raw_line.strip().upper()
                if not seq_b:
                    continue
                line_end = pos + len(seq_b)
                while w_idx < len(cur_wins) and cur_wins[w_idx][1] <= pos:
                    w_idx += 1
                j = w_idx
                while j < len(cur_wins) and cur_wins[j][0] < line_end:
                    ws, we = cur_wins[j]
                    ov_s = max(pos, ws)
                    ov_e = min(line_end, we)
                    if ov_e > ov_s:
                        cur_bufs[j].append(seq_b[ov_s - pos : ov_e - pos])
                    j += 1
                while w_idx < len(cur_wins) and cur_wins[w_idx][1] <= line_end:
                    w_idx += 1
                pos = line_end
        _finalize_chrom()
    return out


class ProjectedInterval(NamedTuple):
    """Exact CIGAR-projected genomic interval and aligned model support for a subunit."""

    start0: int
    end0: int
    m_start0: int
    m_end0: int
    aligned_bp: int


def read_fasta_dict(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    order: list[str] = []
    cur: str | None = None
    with _open_in(path) as fh:
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].strip().split()[0]
                if cur in seqs:
                    raise ValueError(f"Duplicate FASTA record name {cur!r} in {path}")
                seqs[cur] = []
                order.append(cur)
            elif cur is not None:
                seqs[cur].append(line.strip().upper())
    return {k: "".join(seqs[k]) for k in order}


def parse_subunits_spec(spec: str, source_seq: str) -> dict[str, str]:
    """Parse 'RNA45S=1-13376,RNA18S=3658-5526,...' (1-based inclusive) from a single GenBank sequence."""
    out: dict[str, str] = {}
    for item in spec.split(","):
        item = item.strip()
        if not item:
            continue
        if "=" not in item or "-" not in item.split("=", 1)[1]:
            raise ValueError(f"Invalid --subunits token {item!r}; expected NAME=START-END (1-based)")
        name, rng = item.split("=", 1)
        s_s, e_s = rng.split("-", 1)
        s1, e1 = int(s_s), int(e_s)
        if not (1 <= s1 <= e1 <= len(source_seq)):
            raise ValueError(f"Subunit {name}={s1}-{e1} out of bounds for sequence length {len(source_seq)}")
        out[name.strip()] = source_seq[s1 - 1 : e1]
    return out


def detect_nesting(models: dict[str, str]) -> tuple[dict[str, str], dict[str, list[tuple[str, int, int]]]]:
    """Separate top-level sequences from exact substrings nested inside a longer precursor.

    Returns (top_level_models, nested_map: parent_name -> [(child_name, start0, end0), ...]).
    """
    names_desc = sorted(models.keys(), key=lambda k: len(models[k]), reverse=True)
    top_level: dict[str, str] = {}
    nested: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    for name in names_desc:
        seq = models[name]
        parent_found = None
        for pname, pseq in top_level.items():
            if len(seq) < len(pseq):
                idx = pseq.find(seq)
                if idx >= 0:
                    parent_found = (pname, idx, idx + len(seq))
                    break
        if parent_found is not None:
            pname, s0, e0 = parent_found
            nested[pname].append((name, s0, e0))
        else:
            top_level[name] = seq
    return top_level, dict(nested)


@dataclass
class Hit:
    model: str
    model_len: int
    chrom: str
    chrom_len: int
    start0: int          # 0-based genomic start (may be tip-extended / N-trimmed)
    end0: int            # 0-based half-open genomic end
    strand: str          # '+' or '-'
    m_start0: int        # 0-based start on canonical rRNA model
    m_end0: int          # 0-based half-open end on canonical rRNA model
    matches: int
    block_len: int
    cigar: str           # PAF CIGAR (query=genome_tile, target=rRNA_model)
    aln_start0: int = -1     # immutable raw PAF genomic start0 matching cigar
    aln_end0: int = -1       # immutable raw PAF genomic end0 matching cigar
    aln_m_start0: int = -1   # immutable raw PAF model start0 matching cigar
    aln_m_end0: int = -1     # immutable raw PAF model end0 matching cigar
    is_truncated: bool = False
    trunc_reason: str = ""
    parent_uid: str = ""

    def __post_init__(self):
        if self.aln_start0 < 0:
            self.aln_start0 = self.start0
        if self.aln_end0 < 0:
            self.aln_end0 = self.end0
        if self.aln_m_start0 < 0:
            self.aln_m_start0 = self.m_start0
        if self.aln_m_end0 < 0:
            self.aln_m_end0 = self.m_end0

    @property
    def identity(self) -> float:
        return self.matches / max(self.block_len, 1)

    @property
    def coverage(self) -> float:
        return (self.m_end0 - self.m_start0) / max(self.model_len, 1)


def project_model_interval_via_cigar(
    hit: Hit, sub_s0: int, sub_e0: int
) -> ProjectedInterval | None:
    """Project 0-based [sub_s0, sub_e0) on target rRNA model -> genomic [g_s0, g_e0) via PAF CIGAR.

    In our inverted minimap2 call:
      - query  = genome tile segment [hit.aln_start0, hit.aln_end0) (forward if '+', revcomp if '-')
      - target = rRNA model segment  [hit.aln_m_start0, hit.aln_m_end0)
    Tracks aligned base support (`aligned_bp`, counting only M/=/X bases overlapping [sub_s0, sub_e0))
    separately from bounding endpoints so deleted target spans (D/N) do not inflate coverage.
    Returns ProjectedInterval(start0, end0, m_start0, m_end0, aligned_bp) or None if no aligned
    bases overlap [sub_s0, sub_e0).
    """
    ov_s = max(sub_s0, hit.aln_m_start0)
    ov_e = min(sub_e0, hit.aln_m_end0)
    if ov_e <= ov_s:
        return None

    # Walk CIGAR consuming target (rRNA) and query (genome tile, in alignment orientation)
    t_pos = hit.aln_m_start0
    q_pos = 0  # offset from aligned query start

    q_hit_s: int | None = None
    q_hit_e: int | None = None
    m_hit_s: int | None = None
    m_hit_e: int | None = None
    aligned_bp = 0

    for num_s, op in _CIGAR_RE.findall(hit.cigar):
        n = int(num_s)
        if op in ("M", "=", "X"):
            t_next = t_pos + n
            if t_next > ov_s and t_pos < ov_e:
                a = max(t_pos, ov_s)
                b = min(t_next, ov_e)
                qa = q_pos + (a - t_pos)
                qb = q_pos + (b - t_pos)
                aligned_bp += b - a
                if q_hit_s is None or qa < q_hit_s:
                    q_hit_s = qa
                if q_hit_e is None or qb > q_hit_e:
                    q_hit_e = qb
                if m_hit_s is None or a < m_hit_s:
                    m_hit_s = a
                if m_hit_e is None or b > m_hit_e:
                    m_hit_e = b
            t_pos = t_next
            q_pos += n
        elif op == "I":
            # Query insertion consumes query bases; internal insertions between aligned M/=/X blocks
            # inside [ov_s, ov_e) are automatically spanned by [q_hit_s, q_hit_e) without inflating
            # aligned target base support or creating bogus spans inside deleted intervals.
            q_pos += n
        elif op in ("D", "N"):
            # Deletion in query (genome) relative to target (rRNA): consumes target only.
            t_pos += n

    if (
        aligned_bp <= 0
        or q_hit_s is None
        or q_hit_e is None
        or q_hit_e <= q_hit_s
        or m_hit_s is None
        or m_hit_e is None
    ):
        return None

    if hit.strand == "+":
        g_s0 = hit.aln_start0 + q_hit_s
        g_e0 = hit.aln_start0 + q_hit_e
    else:
        # On '-' strand, query offset 0 corresponds to hit.aln_end0 (reverse-complemented)
        g_s0 = hit.aln_end0 - q_hit_e
        g_e0 = hit.aln_end0 - q_hit_s
    if g_e0 <= g_s0:
        return None
    return ProjectedInterval(g_s0, g_e0, m_hit_s, m_hit_e, aligned_bp)


def _has_ngap_near(
    seq: Sequence[str], pos0: int, direction: int, window: int = 50, min_n: int = 10
) -> bool:
    """Check if >= min_n consecutive N bases appear within `window` bp of `pos0` in `direction` (-1 or +1)."""
    if direction < 0:
        lo = max(0, pos0 - window)
        hi = min(len(seq), pos0 + 5)
    else:
        lo = max(0, pos0 - 5)
        hi = min(len(seq), pos0 + window)
    return ("N" * min_n) in seq[lo:hi]


def _check_truncation_and_trim_tips(
    hit: Hit,
    chrom_seq: Sequence[str],
    min_cov: float,
    min_trunc_cov: float,
    edge_tol: int = 50,
    tip_extend_max: int = 25,
) -> bool:
    """Optionally extend tiny (<25bp) SNP-clipped tips, then verify full or assembly-truncated coverage."""
    clen = hit.chrom_len
    # Clean tip extension if minimap2 soft-clipped <= tip_extend_max bases due to terminal SNP
    left_m_clip = hit.m_start0
    right_m_clip = hit.model_len - hit.m_end0

    if hit.strand == "+":
        if 0 < left_m_clip <= tip_extend_max and hit.start0 >= left_m_clip:
            ext = chrom_seq[hit.start0 - left_m_clip : hit.start0]
            if "N" not in ext:
                hit.start0 -= left_m_clip
                hit.m_start0 = 0
        if 0 < right_m_clip <= tip_extend_max and hit.end0 + right_m_clip <= clen:
            ext = chrom_seq[hit.end0 : hit.end0 + right_m_clip]
            if "N" not in ext:
                hit.end0 += right_m_clip
                hit.m_end0 = hit.model_len
    else:
        if 0 < left_m_clip <= tip_extend_max and hit.end0 + left_m_clip <= clen:
            ext = chrom_seq[hit.end0 : hit.end0 + left_m_clip]
            if "N" not in ext:
                hit.end0 += left_m_clip
                hit.m_start0 = 0
        if 0 < right_m_clip <= tip_extend_max and hit.start0 >= right_m_clip:
            ext = chrom_seq[hit.start0 - right_m_clip : hit.start0]
            if "N" not in ext:
                hit.start0 -= right_m_clip
                hit.m_end0 = hit.model_len

    # Trim any trailing/leading N bases inside hit bounds
    n_left = 0
    while hit.start0 < hit.end0 and chrom_seq[hit.start0] == "N":
        hit.start0 += 1
        n_left += 1
    n_right = 0
    while hit.end0 > hit.start0 and chrom_seq[hit.end0 - 1] == "N":
        hit.end0 -= 1
        n_right += 1
    if hit.end0 <= hit.start0:
        return False
    if n_left or n_right:
        if hit.strand == "+":
            hit.m_start0 = min(hit.m_end0, hit.m_start0 + n_left)
            hit.m_end0 = max(hit.m_start0, hit.m_end0 - n_right)
        else:
            hit.m_start0 = min(hit.m_end0, hit.m_start0 + n_right)
            hit.m_end0 = max(hit.m_start0, hit.m_end0 - n_left)

    if hit.coverage >= min_cov:
        # Also detect if full-ish copy actually abuts contig end / N-gap (e.g. U2 at 80.5%, U6/U8 at 92.8%)
        reasons = _trunc_reasons(hit, chrom_seq, edge_tol)
        if reasons and (hit.m_start0 > tip_extend_max or (hit.model_len - hit.m_end0) > tip_extend_max):
            hit.is_truncated = True
            hit.trunc_reason = ",".join(reasons)
        return True

    if hit.coverage >= min_trunc_cov:
        reasons = _trunc_reasons(hit, chrom_seq, edge_tol)
        if reasons:
            hit.is_truncated = True
            hit.trunc_reason = ",".join(reasons)
            return True
    return False


def _trunc_reasons(hit: Hit, chrom_seq: Sequence[str], edge_tol: int) -> list[str]:
    reasons: list[str] = []
    clen = hit.chrom_len
    missing_5p = hit.m_start0 > 25
    missing_3p = (hit.model_len - hit.m_end0) > 25
    if hit.strand == "+":
        if missing_5p:
            if hit.start0 <= edge_tol:
                reasons.append("5p_contig_start")
            elif _has_ngap_near(chrom_seq, hit.start0, -1, edge_tol):
                reasons.append("5p_N_gap")
        if missing_3p:
            if clen - hit.end0 <= edge_tol:
                reasons.append("3p_contig_end")
            elif _has_ngap_near(chrom_seq, hit.end0, +1, edge_tol):
                reasons.append("3p_N_gap")
    else:
        if missing_5p:
            if clen - hit.end0 <= edge_tol:
                reasons.append("5p_contig_end")
            elif _has_ngap_near(chrom_seq, hit.end0, +1, edge_tol):
                reasons.append("5p_N_gap")
        if missing_3p:
            if hit.start0 <= edge_tol:
                reasons.append("3p_contig_start")
            elif _has_ngap_near(chrom_seq, hit.start0, -1, edge_tol):
                reasons.append("3p_N_gap")
    return reasons


def run_tiled_minimap2(
    genome_fa: Path,
    target_models: dict[str, str],
    minimap2_bin: str,
    threads: int,
    tile_size: int,
    tile_overlap: int,
    min_identity: float = 0.0,
    min_seq_cov: float = 0.0,
    window_pad: int = 512,
) -> tuple[list[Hit], dict[str, int], dict[str, WindowedSeq]]:
    """Stream genome lazily in overlapping tiles into minimap2 (target=rRNA, query=genome_tiles).

    Memory is O(tile_size + candidate_hit_windows) regardless of chromosome length:
      - Pass 1 streams tiles through a bounded sliding bytearray while draining stderr concurrently.
      - Pass 2 extracts only small padded windows around candidate hits (never full chromosomes).
    Returns (raw_hits, chrom_lengths, chrom_windowed_seqs).
    """
    if tile_size <= 0:
        raise ValueError(f"--tile-size must be > 0 (got {tile_size})")
    if tile_overlap < 0:
        raise ValueError(f"--tile-overlap must be >= 0 (got {tile_overlap})")
    if tile_overlap >= tile_size:
        raise ValueError(f"--tile-overlap ({tile_overlap}) must be < --tile-size ({tile_size})")
    step = tile_size - tile_overlap

    with tempfile.TemporaryDirectory(prefix="rigel_denovo_rrna_") as td:
        td_path = Path(td)
        target_fa = td_path / "targets.fa"
        with target_fa.open("w", encoding="ascii") as fh:
            for name, seq in target_models.items():
                fh.write(f">{name}\n{seq}\n")

        paf_path = td_path / "align.paf"
        cmd = [
            minimap2_bin,
            "-x", "asm20",
            "-k", "15",
            "-w", "5",
            "-c",
            "-K", "20M",
            "--secondary=yes",
            "-N", "50",
            "-p", "0.05",
            "-t", str(threads),
            str(target_fa),
            "-",
        ]
        chrom_lengths: dict[str, int] = {}
        # Pass 1: lazily stream overlapping tiles into minimap2 stdin while draining stderr concurrently
        with paf_path.open("wb") as fpaf:
            proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=fpaf, stderr=subprocess.PIPE)
            assert proc.stdin is not None and proc.stderr is not None

            stderr_chunks: list[bytes] = []
            stderr_limit = 1 << 20
            stderr_bytes = 0
            stderr_truncated = False

            def _drain_stderr(stream: BinaryIO) -> None:
                nonlocal stderr_bytes, stderr_truncated
                try:
                    while True:
                        chunk = stream.read(65536)
                        if not chunk:
                            break
                        if stderr_bytes < stderr_limit:
                            take = chunk[: stderr_limit - stderr_bytes]
                            stderr_chunks.append(take)
                            stderr_bytes += len(take)
                            if len(take) < len(chunk):
                                stderr_truncated = True
                        else:
                            stderr_truncated = True
                finally:
                    stream.close()

            stderr_thread = threading.Thread(target=_drain_stderr, args=(proc.stderr,), daemon=True)
            stderr_thread.start()

            cur_name: str | None = None
            buf = bytearray()
            tile_off = 0
            clen = 0
            emitted_any = False

            def _write_tile(cname: str, off: int, data: bytes | bytearray | memoryview) -> None:
                proc.stdin.write(f">{cname}|{off}\n".encode("utf-8"))
                proc.stdin.write(data)
                proc.stdin.write(b"\n")

            def _finish_contig() -> None:
                if cur_name is None:
                    return
                chrom_lengths[cur_name] = clen
                if (not emitted_any and len(buf) > 0) or (emitted_any and len(buf) > tile_overlap):
                    _write_tile(cur_name, tile_off, buf)

            pipe_closed = False
            try:
                with _open_in_bin(genome_fa) as fg:
                    for raw_line in _genome_lines(fg):
                        if raw_line.startswith(b">"):
                            _finish_contig()
                            header = raw_line[1:].split(None, 1)
                            if not header:
                                raise ValueError("Empty genome FASTA identifier")
                            cur_name = header[0].decode("utf-8")
                            if cur_name in chrom_lengths:
                                raise ValueError(f"Duplicate genome FASTA identifier: {cur_name}")
                            buf.clear()
                            tile_off = 0
                            clen = 0
                            emitted_any = False
                        elif cur_name is not None:
                            seq_b = raw_line.strip().upper()
                            if not seq_b:
                                continue
                            clen += len(seq_b)
                            buf.extend(seq_b)
                            while len(buf) >= tile_size:
                                _write_tile(cur_name, tile_off, memoryview(buf)[:tile_size])
                                emitted_any = True
                                del buf[:step]
                                tile_off += step
                    _finish_contig()
            except BrokenPipeError:
                pipe_closed = True
            except BaseException:
                try:
                    proc.stdin.close()
                except OSError:
                    pass
                proc.kill()
                stderr_thread.join()
                proc.wait()
                raise
            finally:
                try:
                    proc.stdin.close()
                except OSError:
                    pipe_closed = True

            stderr_thread.join()
            rc = proc.wait()
            if rc != 0:
                stderr_txt = b"".join(stderr_chunks).decode("utf-8", errors="replace")
                if stderr_truncated:
                    stderr_txt += "\n... [stderr truncated]"
                raise RuntimeError(f"minimap2 failed (rc={rc}):\n{stderr_txt}")

            if pipe_closed:
                raise RuntimeError("minimap2 closed its input before all genome tiles were written")
            if not chrom_lengths or not any(chrom_lengths.values()):
                raise ValueError("Genome FASTA has no sequence records")

        # Parse PAF
        raw_hits: list[Hit] = []
        hit_windows: dict[str, list[tuple[int, int]]] = defaultdict(list)
        with paf_path.open("rt", encoding="utf-8") as fh:
            for lineno, line in enumerate(fh, 1):
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 12:
                    raise ValueError(f"Malformed minimap2 PAF at line {lineno}: expected 12 or more columns")
                qhdr = parts[0]
                cname, off_s = qhdr.rsplit("|", 1)
                tile_off = int(off_s)
                clen = chrom_lengths.get(cname, int(parts[1]) + tile_off)
                g_s0 = tile_off + int(parts[2])
                g_e0 = tile_off + int(parts[3])
                strand = parts[4]
                mname = parts[5]
                mlen = int(parts[6])
                m_s0 = int(parts[7])
                m_e0 = int(parts[8])
                matches = int(parts[9])
                blen = int(parts[10])
                cigar = ""
                for tag in parts[12:]:
                    if tag.startswith("cg:Z:"):
                        cigar = tag[5:]
                        break
                h = Hit(
                    model=mname, model_len=mlen, chrom=cname, chrom_len=clen,
                    start0=g_s0, end0=g_e0, strand=strand,
                    m_start0=m_s0, m_end0=m_e0, matches=matches, block_len=blen, cigar=cigar,
                )
                raw_hits.append(h)
                max_possible_cov = (h.m_end0 - h.m_start0 + 50) / max(h.model_len, 1)
                if h.identity >= min_identity and (h.coverage >= min_seq_cov or max_possible_cov >= min_seq_cov):
                    ws = max(0, h.start0 - window_pad)
                    we = min(clen, h.end0 + window_pad)
                    hit_windows[cname].append((ws, we))

    # Pass 2: stream genome once to extract ONLY small padded windows around candidate hits
    chrom_seqs = _extract_sequence_windows(genome_fa, chrom_lengths, hit_windows)
    return raw_hits, chrom_lengths, chrom_seqs


def deduplicate_hits(hits: list[Hit], recip_ov: float = 0.80) -> list[Hit]:
    """Deduplicate overlapping hits of the same model on (chrom, strand) from tile overlaps."""
    by_key: dict[tuple[str, str, str], list[Hit]] = defaultdict(list)
    for h in hits:
        by_key[(h.model, h.chrom, h.strand)].append(h)
    kept: list[Hit] = []
    for key, grp in by_key.items():
        grp.sort(key=lambda h: (h.matches, h.end0 - h.start0), reverse=True)
        chosen: list[Hit] = []
        for h in grp:
            dup = False
            hlen = max(h.end0 - h.start0, 1)
            for c in chosen:
                ov = min(h.end0, c.end0) - max(h.start0, c.start0)
                if ov > 0:
                    clen = max(c.end0 - c.start0, 1)
                    if ov / min(hlen, clen) >= recip_ov:
                        dup = True
                        break
            if not dup:
                chosen.append(h)
        kept.extend(chosen)
    kept.sort(key=lambda h: (h.chrom, h.start0, h.end0, h.model))
    return kept


def canonical_subunit_class(model_name: str, *, is_antisense: bool = False) -> str:
    """Normalize canonical model name to a clean subunit class (e.g. RNA45S -> 45S, RNA5-8S -> 5.8S)."""
    base = model_name.strip()
    if base.upper().endswith("-AS"):
        base = base[:-3]
        is_antisense = True
    elif base.upper().endswith("_AS"):
        base = base[:-3]
        is_antisense = True
    m = re.match(r"^(?:RNA|rRNA)?[_\-]?(\d+(?:[._\-]\d+)?S.*)$", base, flags=re.IGNORECASE)
    if m:
        norm = re.sub(r"(\d+)[_\-](\d+)", r"\1.\2", m.group(1)).upper()
    else:
        norm = base
    return f"{norm}_antisense" if is_antisense else norm


def default_manifest_path(output_path: Path) -> Path:
    """Derive automatic companion .manifest.json path from -o output GTF path."""
    name = output_path.name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    if name.lower().endswith(".gtf"):
        name = name[:-4]
    return output_path.parent / f"{name}.manifest.json"


def scan_existing_rrna_exons(
    gtf_path: Path, target_chroms: set[str]
) -> tuple[dict[tuple[str, str], list[dict]], set[str]]:
    """Scan user GTF for existing single-exon rRNA / rRNA_antisense transcripts + RIGEL_DENOVO_ IDs."""
    tx_exons: dict[str, list[dict]] = defaultdict(list)
    gene_biotypes: dict[str, str] = {}
    existing_ids: set[str] = set()
    with _open_in(gtf_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            tab1 = line.find("\t")
            if tab1 <= 0:
                continue
            chrom = line[:tab1]
            if "RIGEL_DENOVO_" in line:
                for k, v in _ATTR_RE.findall(line):
                    if k in ("gene_id", "transcript_id"):
                        existing_ids.add(v)
            if chrom not in target_chroms:
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            feat = parts[2]
            if feat not in ("gene", "transcript", "exon"):
                continue
            attrs = dict(_ATTR_RE.findall(parts[8]))
            gtype = (
                attrs.get("gene_type")
                or attrs.get("gene_biotype")
                or attrs.get("transcript_type")
                or attrs.get("transcript_biotype")
                or ""
            )
            tid = attrs.get("transcript_id", "")
            gid = attrs.get("gene_id", tid)
            if feat in ("gene", "transcript"):
                if gid and gtype.lower() in ("rrna", "rrna_antisense"):
                    gene_biotypes.setdefault(gid, gtype)
                continue
            if not gtype and gid:
                gtype = gene_biotypes.get(gid, "")
            gtype_norm = gtype.lower()
            if gtype_norm not in ("rrna", "rrna_antisense"):
                continue
            gname = attrs.get("gene_name", gid)
            if tid:
                tx_exons[tid].append({
                    "chrom": chrom,
                    "strand": parts[6],
                    "start0": int(parts[3]) - 1,
                    "end0": int(parts[4]),
                    "gene_id": gid,
                    "transcript_id": tid,
                    "gene_name": gname,
                    "biotype": gtype,
                    "is_antisense": gtype_norm == "rrna_antisense",
                })

    existing_single: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for tid, exs in tx_exons.items():
        if len(exs) == 1:
            ex = exs[0]
            existing_single[(ex["chrom"], ex["strand"])].append(ex)
    return dict(existing_single), existing_ids


def overlaps_existing(
    existing: dict[tuple[str, str], list[dict]],
    chrom: str,
    strand: str,
    s0: int,
    e0: int,
    min_recip: float = 0.80,
    *,
    is_antisense: bool | None = None,
) -> dict | None:
    cand_len = max(e0 - s0, 1)
    for ex in existing.get((chrom, strand), ()):
        if is_antisense is not None and bool(ex.get("is_antisense", False)) != is_antisense:
            continue
        es, ee = ex["start0"], ex["end0"]
        ov = min(e0, ee) - max(s0, es)
        if ov > 0:
            elen = max(ee - es, 1)
            if ov / cand_len >= min_recip and ov / elen >= min_recip:
                return ex
    return None


def fmt_gtf_single_exon(
    chrom: str, s0: int, e0: int, strand: str,
    gid: str, tid: str, gname: str, biotype: str, source: str = "RIGEL_DENOVO_RRNA",
) -> list[str]:
    s1 = s0 + 1
    e1 = e0
    g_attr = f'gene_id "{gid}"; gene_type "{biotype}"; gene_name "{gname}";'
    t_attr = (
        f'gene_id "{gid}"; transcript_id "{tid}"; gene_type "{biotype}"; '
        f'gene_name "{gname}"; transcript_type "{biotype}"; transcript_name "{gname}-201";'
    )
    e_attr = f'{t_attr} exon_number 1; exon_id "{tid}.E1";'
    return [
        f"{chrom}\t{source}\tgene\t{s1}\t{e1}\t.\t{strand}\t.\t{g_attr}\n",
        f"{chrom}\t{source}\ttranscript\t{s1}\t{e1}\t.\t{strand}\t.\t{t_attr}\n",
        f"{chrom}\t{source}\texon\t{s1}\t{e1}\t.\t{strand}\t.\t{e_attr}\n",
    ]


def validate_against_rmsk(
    rmsk_path: Path,
    emitted_sense: list[dict],
    genome_chroms: set[str],
) -> dict:
    """Cross-validate de novo emitted models directly against UCSC RepeatMasker rRNA table."""
    # Map UCSC rmsk contig names -> genome contig names dynamically (handles chrUn_GL000220v1 <-> GL000220.1, etc.)
    def map_rmsk_chrom(rc: str) -> str | None:
        if rc in genome_chroms:
            return rc
        if rc.startswith("chr") and rc[3:] in genome_chroms:
            return rc[3:]
        # UCSC unplaced/random: chrUn_GL000220v1 -> GL000220.1, chr22_KI270733v1_random -> KI270733.1
        m = re.match(r"^chr(?:Un|[0-9XYM]+)_([A-Z]{2}\d+)v(\d+)(?:_random)?$", rc)
        if m:
            gb = f"{m.group(1)}.{m.group(2)}"
            if gb in genome_chroms:
                return gb
        return None

    # Load RepeatMasker LSU/SSU/5S rows
    rmsk_rows = []
    with _open_in(rmsk_path) as fh:
        next(fh, None)
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 12:
                parts = line.strip().split()
            if len(parts) < 12:
                continue
            div = float(parts[1])
            raw_c = parts[4]
            s0 = int(parts[5]) - 1
            e0 = int(parts[6])
            st = "-" if parts[8] == "C" else parts[8]
            repname = parts[9]
            mc = map_rmsk_chrom(raw_c)
            rmsk_rows.append({
                "raw_chrom": raw_c, "chrom": mc, "start0": s0, "end0": e0,
                "len": e0 - s0, "strand": st, "repname": repname, "div": div,
            })

    # Merge fragmented adjacent RepeatMasker LSU/SSU segments on same (chrom, strand) within 150 bp
    # (RepeatMasker splits 28S across GC-rich expansion segments by ~40 bp!)
    def merge_rmsk(target_rep: str) -> list[dict]:
        by_cs = defaultdict(list)
        for r in rmsk_rows:
            if r["repname"] == target_rep and r["chrom"] is not None:
                by_cs[(r["chrom"], r["strand"])].append(r)
        merged = []
        for (c, st), grp in by_cs.items():
            grp.sort(key=lambda x: x["start0"])
            cur = None
            for r in grp:
                if cur is None or r["start0"] > cur["end0"] + 150:
                    cur = {
                        "chrom": c, "strand": st, "start0": r["start0"], "end0": r["end0"],
                        "repname": target_rep, "n_segs": 1,
                        "weighted_div": r["div"] * r["len"], "bp_sum": r["len"],
                    }
                    merged.append(cur)
                else:
                    cur["end0"] = max(cur["end0"], r["end0"])
                    cur["n_segs"] += 1
                    cur["weighted_div"] += r["div"] * r["len"]
                    cur["bp_sum"] += r["len"]
            for m in merged:
                if "div" not in m:
                    m["div"] = round(m["weighted_div"] / max(m["bp_sum"], 1), 3)
                    m["span_len"] = m["end0"] - m["start0"]
        return merged

    rmsk_ssu = merge_rmsk("SSU-rRNA_Hsa")
    rmsk_lsu = merge_rmsk("LSU-rRNA_Hsa")

    # Compare emitted 18S vs rmsk_ssu and emitted 28S vs rmsk_lsu
    def compare_subunit(model_substr: str, rmsk_list: list[dict], high_id_div_max: float = 5.0, min_len: int = 800):
        em = [x for x in emitted_sense if model_substr in x["model"].upper()]
        matched_pairs = []
        matched_rmsk_idx = set()
        for e in em:
            best = None
            for i, r in enumerate(rmsk_list):
                if r["chrom"] == e["chrom"] and r["strand"] == e["strand"]:
                    ov = min(e["end0"], r["end0"]) - max(e["start0"], r["start0"])
                    if ov > 0 and (best is None or ov > best[0]):
                        best = (ov, i, r)
            if best is not None:
                ov, idx, r = best
                matched_rmsk_idx.add(idx)
                matched_pairs.append({
                    "unit": e["gene_name"], "chrom": e["chrom"], "strand": e["strand"],
                    "denovo": [e["start0"] + 1, e["end0"]],
                    "rmsk_merged": [r["start0"] + 1, r["end0"]],
                    "rmsk_segs": r["n_segs"], "rmsk_div_pct": r["div"],
                    "start_diff_bp": (e["start0"] + 1) - (r["start0"] + 1),
                    "end_diff_bp": e["end0"] - r["end0"],
                    "jaccard": round(ov / max(max(e["end0"], r["end0"]) - min(e["start0"], r["start0"]), 1), 6),
                })
            else:
                matched_pairs.append({"unit": e["gene_name"], "chrom": e["chrom"], "unmatched_in_rmsk": True})

        unmatched_high_id_long = []
        unmatched_high_id_short = []
        unmatched_diverged_pseudo = []
        for i, r in enumerate(rmsk_list):
            if i in matched_rmsk_idx:
                continue
            if r["div"] <= high_id_div_max:
                if r["span_len"] >= min_len:
                    unmatched_high_id_long.append(r)
                else:
                    unmatched_high_id_short.append({
                        "chrom": r["chrom"], "strand": r["strand"],
                        "coords": [r["start0"] + 1, r["end0"]], "len": r["span_len"], "div": r["div"],
                    })
            else:
                unmatched_diverged_pseudo.append(r)

        return {
            "n_emitted": len(em),
            "n_matched_rmsk": len(matched_rmsk_idx),
            "matches": matched_pairs,
            "unmatched_rmsk_high_id_long": len(unmatched_high_id_long),
            "unmatched_rmsk_high_id_short": unmatched_high_id_short,
            "unmatched_rmsk_diverged_pseudogenes_gt5pct": len(unmatched_diverged_pseudo),
        }

    n_off_genome = sum(1 for r in rmsk_rows if r["chrom"] is None and r["repname"] in ("SSU-rRNA_Hsa", "LSU-rRNA_Hsa"))
    return {
        "rmsk_total_rows": len(rmsk_rows),
        "rmsk_lsu_ssu_off_primary_genome": n_off_genome,
        "18S_vs_SSU": compare_subunit("18S", rmsk_ssu),
        "28S_vs_LSU": compare_subunit("28S", rmsk_lsu),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="General, genome-agnostic de novo rRNA GTF builder for Rigel (aligns canonical rRNA FASTA with minimap2)."
    )
    ap.add_argument("--genome", required=True, type=Path, help="Target genome FASTA (.fa, .fa.gz, or .fa.bgz)")
    ap.add_argument("--rrna-fasta", required=True, type=Path, help="Canonical rRNA sequence(s) FASTA (single repeat or multi-FASTA)")
    ap.add_argument(
        "--subunits",
        default=None,
        help="Optional 1-based slices from a single --rrna-fasta record, e.g. 'RNA45S=1-13376,RNA18S=3658-5526,RNA5-8S=6597-6753,RNA28S=7921-12971'",
    )
    ap.add_argument("--gtf", type=Path, default=None, help="Optional user GTF (.gtf[.gz]) to deduplicate against and augment")
    ap.add_argument("-o", "--output", required=True, type=Path, help="Output GTF path (.gtf or .gtf.gz)")
    ap.add_argument("--supplement-out", type=Path, default=None, help="Optional path to also write standalone de novo GTF records")
    ap.add_argument("--manifest", type=Path, default=None, help="Path to write companion rRNA gene manifest JSON (default: <output>.manifest.json)")
    ap.add_argument("--no-manifest", action="store_true", help="Disable automatic companion .manifest.json emission")
    ap.add_argument("--report-json", type=Path, default=None, help="Optional path to write structured discovery & validation report JSON")
    ap.add_argument("--validate-rmsk", type=Path, default=None, help="Optional UCSC RepeatMasker rRNA TSV (.gz) for validation")
    ap.add_argument("--minimap2", default="minimap2", help="Path to minimap2 binary (default: minimap2 in PATH)")
    ap.add_argument("--threads", type=int, default=4, help="Threads for minimap2 (default: 4)")
    ap.add_argument("--min-identity", type=float, default=0.95, help="Minimum alignment base identity (default: 0.95)")
    ap.add_argument("--min-cov", type=float, default=0.80, help="Minimum query coverage for full copies (default: 0.80)")
    ap.add_argument("--min-trunc-cov", type=float, default=0.50, help="Minimum query coverage for contig-end / N-gap truncated copies (default: 0.50)")
    ap.add_argument("--existing-overlap", type=float, default=0.80, help="Reciprocal overlap threshold to skip rRNA already in --gtf (default: 0.80)")
    ap.add_argument("--no-antisense", action="store_true", help="Disable separately labeled opposite-strand rRNA_antisense records")
    ap.add_argument("--tile-size", type=int, default=2_000_000, help="Genome streaming tile size in bp (default: 2,000,000)")
    ap.add_argument("--tile-overlap", type=int, default=50_000, help="Genome tile overlap in bp (default: 50,000)")
    args = ap.parse_args(argv)

    t0 = time.monotonic()
    # Validate numeric CLI parameters up front before opening files or invoking minimap2
    if args.tile_size <= 0:
        sys.exit(f"Error: --tile-size must be > 0 (got {args.tile_size})")
    if args.tile_overlap < 0:
        sys.exit(f"Error: --tile-overlap must be >= 0 (got {args.tile_overlap})")
    if args.tile_overlap >= args.tile_size:
        sys.exit(
            f"Error: --tile-overlap ({args.tile_overlap}) must be strictly less than "
            f"--tile-size ({args.tile_size})"
        )
    if args.threads <= 0:
        sys.exit(f"Error: --threads must be >= 1 (got {args.threads})")
    for flag, val in (
        ("--min-identity", args.min_identity),
        ("--min-cov", args.min_cov),
        ("--min-trunc-cov", args.min_trunc_cov),
        ("--existing-overlap", args.existing_overlap),
    ):
        if not (0.0 <= val <= 1.0):
            sys.exit(f"Error: {flag} must be in [0.0, 1.0] (got {val})")
    if args.no_manifest and args.manifest is not None:
        sys.exit("Error: --manifest and --no-manifest are mutually exclusive")

    manifest_path: Path | None = None
    if not args.no_manifest:
        manifest_path = args.manifest if args.manifest is not None else default_manifest_path(args.output)

    inputs_to_check: list[tuple[str, Path]] = [
        ("--genome", args.genome),
        ("--rrna-fasta", args.rrna_fasta),
    ]
    if args.gtf is not None:
        inputs_to_check.append(("--gtf", args.gtf))
    if args.validate_rmsk is not None:
        inputs_to_check.append(("--validate-rmsk", args.validate_rmsk))

    outputs_to_check: list[tuple[str, Path]] = [("--output", args.output)]
    if args.supplement_out is not None:
        outputs_to_check.append(("--supplement-out", args.supplement_out))
    if manifest_path is not None:
        outputs_to_check.append(("--manifest", manifest_path))
    if args.report_json is not None:
        outputs_to_check.append(("--report-json", args.report_json))

    mm2 = shutil.which(args.minimap2)
    if not mm2 and Path(args.minimap2).is_file():
        mm2 = shutil.which(str(Path(args.minimap2).resolve()))
    if not mm2:
        sys.exit(f"Error: minimap2 binary not found or not executable: {args.minimap2}")
    inputs_to_check.append(("--minimap2", Path(mm2)))
    _validate_io_paths(inputs_to_check, outputs_to_check)

    raw_models = read_fasta_dict(args.rrna_fasta)
    if args.subunits:
        if len(raw_models) != 1:
            sys.exit(f"Error: --subunits requires a single-record --rrna-fasta (got {len(raw_models)} records)")
        src_seq = next(iter(raw_models.values()))
        models = parse_subunits_spec(args.subunits, src_seq)
    else:
        models = raw_models

    top_level, nested = detect_nesting(models)
    print(
        f"[1/4] Canonical rRNA models: top-level={list(top_level.keys())}, "
        f"nested={ {k: [c[0] for c in v] for k, v in nested.items()} }",
        file=sys.stderr, flush=True,
    )

    t_aln0 = time.monotonic()
    min_seq_cov = max(0.0, min(args.min_cov, args.min_trunc_cov) - 0.05)
    raw_hits, chrom_lengths, chrom_seqs = run_tiled_minimap2(
        args.genome, top_level, mm2, args.threads, args.tile_size, args.tile_overlap,
        min_identity=args.min_identity, min_seq_cov=min_seq_cov,
    )
    t_aln = time.monotonic() - t_aln0
    print(f"[2/4] minimap2 tiled scan finished in {t_aln:.1f}s ({len(raw_hits)} raw alignments across {len(chrom_lengths)} contigs)", file=sys.stderr, flush=True)

    # Filter top-level hits by identity + full/assembly-truncated coverage
    passed_top: list[Hit] = []
    rejected_summary = defaultdict(int)
    rejected_examples = []
    for h in raw_hits:
        if h.identity < args.min_identity:
            rejected_summary["low_identity"] += 1
            if h.block_len >= 500:
                rejected_examples.append({
                    "model": h.model, "chrom": h.chrom, "coords": [h.start0 + 1, h.end0],
                    "strand": h.strand, "cov": round(h.coverage, 3), "id": round(h.identity, 4), "reason": "low_identity",
                })
            continue
        cseq = chrom_seqs.get(h.chrom)
        can_inspect = cseq is not None and (
            not isinstance(cseq, WindowedSeq)
            or cseq.covers(max(0, h.start0 - 75), min(h.chrom_len, h.end0 + 75))
        )
        if can_inspect and _check_truncation_and_trim_tips(h, cseq, args.min_cov, args.min_trunc_cov):
            passed_top.append(h)
        else:
            rejected_summary["partial_non_truncated"] += 1
            if h.block_len >= 300:
                rejected_examples.append({
                    "model": h.model, "chrom": h.chrom, "coords": [h.start0 + 1, h.end0],
                    "strand": h.strand, "cov": round(h.coverage, 3), "id": round(h.identity, 4), "reason": "partial_non_truncated",
                })

    passed_top = deduplicate_hits(passed_top, recip_ov=0.80)
    print(f"[3/4] Retained {len(passed_top)} verified top-level rDNA unit(s) (rejected: {dict(rejected_summary)})", file=sys.stderr, flush=True)

    # Project nested subunits via exact CIGAR on every retained top-level unit
    all_candidates: list[dict] = []
    copy_idx_by_model: dict[str, int] = defaultdict(int)
    for unit_num, h in enumerate(passed_top, 1):
        unit_tag = f"U{unit_num}"
        copy_idx_by_model[h.model] += 1
        all_candidates.append({
            "unit": unit_tag, "model": h.model, "is_precursor": True,
            "chrom": h.chrom, "start0": h.start0, "end0": h.end0, "strand": h.strand,
            "identity": round(h.identity, 5), "coverage": round(h.coverage, 5),
            "is_truncated": h.is_truncated, "trunc_reason": h.trunc_reason,
            "gene_name": f"{h.model}_{unit_tag}",
            "gene_id": f"RIGEL_DENOVO_{h.model}_{unit_tag}.1",
            "tx_id": f"RIGEL_DENOVO_TX_{h.model}_{unit_tag}.1",
        })
        for child_name, cs0, ce0 in nested.get(h.model, []):
            proj = project_model_interval_via_cigar(h, cs0, ce0)
            if proj is None:
                continue
            gs0, ge0 = proj.start0, proj.end0
            # Trim any trailing/leading N inside projected subunit and reject empty spans
            cseq = chrom_seqs[h.chrom]
            n_trimmed = 0
            while gs0 < ge0 and cseq[gs0] == "N":
                gs0 += 1
                n_trimmed += 1
            while ge0 > gs0 and cseq[ge0 - 1] == "N":
                ge0 -= 1
                n_trimmed += 1
            eff_aligned = max(0, proj.aligned_bp - n_trimmed)
            if ge0 <= gs0 or eff_aligned <= 0:
                continue
            sub_cov = eff_aligned / max(ce0 - cs0, 1)
            # Keep full subunit OR assembly-truncated subunit (>= min_trunc_cov on a truncated parent!)
            if sub_cov >= args.min_cov or (sub_cov >= args.min_trunc_cov and h.is_truncated):
                all_candidates.append({
                    "unit": unit_tag, "model": child_name, "is_precursor": False,
                    "chrom": h.chrom, "start0": gs0, "end0": ge0, "strand": h.strand,
                    "identity": round(h.identity, 5), "coverage": round(sub_cov, 5),
                    "is_truncated": sub_cov < args.min_cov, "trunc_reason": h.trunc_reason if sub_cov < args.min_cov else "",
                    "gene_name": f"{child_name}_{unit_tag}",
                    "gene_id": f"RIGEL_DENOVO_{child_name}_{unit_tag}.1",
                    "tx_id": f"RIGEL_DENOVO_TX_{child_name}_{unit_tag}.1",
                })

    # Deduplicate against existing user GTF if provided (reconciling BOTH sense rRNA and rRNA_antisense)
    existing_rrna: dict[tuple[str, str], list[dict]] = {}
    existing_ids: set[str] = set()
    if args.gtf is not None:
        existing_rrna, existing_ids = scan_existing_rrna_exons(args.gtf, {c["chrom"] for c in all_candidates})

    emitted_sense: list[dict] = []
    skipped_existing: list[dict] = []
    gtf_lines: list[str] = []
    emitted_ids: set[str] = set()

    for c in all_candidates:
        c["subunit_class"] = canonical_subunit_class(c["model"], is_antisense=False)
        c["is_antisense"] = False
        hit_existing = overlaps_existing(
            existing_rrna, c["chrom"], c["strand"], c["start0"], c["end0"],
            args.existing_overlap, is_antisense=False,
        )
        if hit_existing is not None:
            skipped_existing.append({
                **c,
                "existing_gene": hit_existing["gene_name"],
                "existing_gene_id": hit_existing["gene_id"],
                "existing_transcript_id": hit_existing["transcript_id"],
                "existing_biotype": hit_existing["biotype"],
                "existing_start0": hit_existing["start0"],
                "existing_end0": hit_existing["end0"],
            })
            continue
        if c["gene_id"] in existing_ids or c["tx_id"] in existing_ids:
            sys.exit(f"Error: duplicate ID {c['gene_id']} already present in {args.gtf}")
        emitted_sense.append(c)
        emitted_ids.add(c["gene_id"])
        gtf_lines.extend(fmt_gtf_single_exon(
            c["chrom"], c["start0"], c["end0"], c["strand"],
            c["gene_id"], c["tx_id"], c["gene_name"], "rRNA",
        ))

    emitted_as: list[dict] = []
    if not args.no_antisense:
        for c in all_candidates:
            if not c["is_precursor"]:
                continue
            opp = "-" if c["strand"] == "+" else "+"
            gid = f"RIGEL_DENOVO_{c['model']}_AS_{c['unit']}.1"
            tid = f"RIGEL_DENOVO_TX_{c['model']}_AS_{c['unit']}.1"
            gname = f"{c['gene_name']}-AS"
            as_cand = {
                "unit": c["unit"],
                "model": f"{c['model']}-AS",
                "subunit_class": canonical_subunit_class(c["model"], is_antisense=True),
                "is_precursor": True,
                "is_antisense": True,
                "chrom": c["chrom"],
                "start0": c["start0"],
                "end0": c["end0"],
                "strand": opp,
                "gene_name": gname,
                "gene_id": gid,
                "tx_id": tid,
            }
            hit_existing_as = overlaps_existing(
                existing_rrna, c["chrom"], opp, c["start0"], c["end0"],
                args.existing_overlap, is_antisense=True,
            )
            if hit_existing_as is not None:
                skipped_existing.append({
                    **as_cand,
                    "existing_gene": hit_existing_as["gene_name"],
                    "existing_gene_id": hit_existing_as["gene_id"],
                    "existing_transcript_id": hit_existing_as["transcript_id"],
                    "existing_biotype": hit_existing_as["biotype"],
                    "existing_start0": hit_existing_as["start0"],
                    "existing_end0": hit_existing_as["end0"],
                })
                continue
            if gid in existing_ids or tid in existing_ids:
                sys.exit(f"Error: duplicate ID {gid} already present in {args.gtf}")
            emitted_as.append(as_cand)
            gtf_lines.extend(fmt_gtf_single_exon(
                c["chrom"], c["start0"], c["end0"], opp, gid, tid, gname, "rRNA_antisense",
            ))

    # Build manifest & report payloads and run optional rmsk validation BEFORE committing any outputs
    manifest_emitted_genes: list[dict] = []
    emitted_by_class: dict[str, list[str]] = defaultdict(list)
    all_by_class: dict[str, list[str]] = defaultdict(list)

    for c in emitted_sense:
        rec = {
            "gene_id": c["gene_id"],
            "transcript_id": c["tx_id"],
            "gene_name": c["gene_name"],
            "unit": c["unit"],
            "model": c["model"],
            "subunit_class": c["subunit_class"],
            "biotype": "rRNA",
            "is_antisense": False,
            "is_precursor": bool(c["is_precursor"]),
            "chrom": c["chrom"],
            "start0": c["start0"],
            "end0": c["end0"],
            "start1": c["start0"] + 1,
            "end1": c["end0"],
            "strand": c["strand"],
            "identity": c["identity"],
            "coverage": c["coverage"],
            "is_truncated": bool(c["is_truncated"]),
            "trunc_reason": c["trunc_reason"],
        }
        manifest_emitted_genes.append(rec)
        emitted_by_class[rec["subunit_class"]].append(rec["gene_id"])
        all_by_class[rec["subunit_class"]].append(rec["gene_id"])

    for c in emitted_as:
        rec = {
            "gene_id": c["gene_id"],
            "transcript_id": c["tx_id"],
            "gene_name": c["gene_name"],
            "unit": c["unit"],
            "model": c["model"],
            "subunit_class": c["subunit_class"],
            "biotype": "rRNA_antisense",
            "is_antisense": True,
            "is_precursor": True,
            "chrom": c["chrom"],
            "start0": c["start0"],
            "end0": c["end0"],
            "start1": c["start0"] + 1,
            "end1": c["end0"],
            "strand": c["strand"],
        }
        manifest_emitted_genes.append(rec)
        emitted_by_class[rec["subunit_class"]].append(rec["gene_id"])
        all_by_class[rec["subunit_class"]].append(rec["gene_id"])

    manifest_existing_genes: list[dict] = []
    seen_existing_gids: set[str] = set()
    for x in skipped_existing:
        egid = x["existing_gene_id"]
        rec = {
            "gene_id": egid,
            "transcript_id": x["existing_transcript_id"],
            "gene_name": x["existing_gene"],
            "unit": x["unit"],
            "model": x["model"],
            "subunit_class": x["subunit_class"],
            "biotype": x["existing_biotype"],
            "is_antisense": bool(x.get("is_antisense", False)),
            "is_precursor": bool(x.get("is_precursor", False)),
            "chrom": x["chrom"],
            "start0": x["existing_start0"],
            "end0": x["existing_end0"],
            "start1": x["existing_start0"] + 1,
            "end1": x["existing_end0"],
            "strand": x["strand"],
        }
        manifest_existing_genes.append(rec)
        if egid not in seen_existing_gids:
            seen_existing_gids.add(egid)
            all_by_class[rec["subunit_class"]].append(egid)

    all_unit_bounds = [
        {
            "unit": f"U{i}",
            "model": h.model,
            "subunit_class": canonical_subunit_class(h.model, is_antisense=False),
            "chrom": h.chrom,
            "start0": h.start0,
            "end0": h.end0,
            "start1": h.start0 + 1,
            "end1": h.end0,
            "strand": h.strand,
        }
        for i, h in enumerate(passed_top, 1)
    ]

    all_gene_ids: list[str] = []
    seen_all_gids: set[str] = set()
    for g in (*manifest_emitted_genes, *manifest_existing_genes):
        gid = g["gene_id"]
        if gid not in seen_all_gids:
            seen_all_gids.add(gid)
            all_gene_ids.append(gid)

    manifest_payload: str | None = None
    if manifest_path is not None:
        manifest_obj = {
            "schema_version": 1,
            "generator": "build_rrna_gtf.py",
            "genome": str(args.genome),
            "rrna_fasta": str(args.rrna_fasta),
            "gtf_augmented": None if args.gtf is None else str(args.gtf),
            "output_gtf": str(args.output),
            "supplement_gtf": None if args.supplement_out is None else str(args.supplement_out),
            "emitted_genes": manifest_emitted_genes,
            "existing_gtf_rrna_genes": manifest_existing_genes,
            "all_unit_bounds": all_unit_bounds,
            "emitted_by_subunit_class": dict(emitted_by_class),
            "by_subunit_class": dict(all_by_class),
            "emitted_gene_ids": [g["gene_id"] for g in manifest_emitted_genes],
            "all_gene_ids": all_gene_ids,
        }
        manifest_payload = json.dumps(manifest_obj, indent=2) + "\n"

    rmsk_val = None
    if args.validate_rmsk is not None:
        rmsk_val = validate_against_rmsk(args.validate_rmsk, emitted_sense, set(chrom_lengths.keys()))

    dt = time.monotonic() - t0
    report_payload: str | None = None
    if args.report_json is not None:
        report = {
            "runtime_sec": round(dt, 2),
            "align_sec": round(t_aln, 2),
            "manifest_path": None if manifest_path is None else str(manifest_path),
            "n_top_units": len(passed_top),
            "n_emitted_sense": len(emitted_sense),
            "n_emitted_antisense": len(emitted_as),
            "n_skipped_existing_in_gtf": len(skipped_existing),
            "skipped_existing": [
                {"unit": x["unit"], "model": x["model"], "subunit_class": x["subunit_class"],
                 "is_antisense": bool(x.get("is_antisense", False)),
                 "chrom": x["chrom"], "coords": [x["start0"] + 1, x["end0"]],
                 "existing_gene": x["existing_gene"], "existing_gene_id": x["existing_gene_id"]}
                for x in skipped_existing
            ],
            "emitted_sense": emitted_sense,
            "emitted_antisense": emitted_as,
            "rejected_summary": dict(rejected_summary),
            "rejected_notable": rejected_examples[:30],
            "rmsk_validation": rmsk_val,
        }
        report_payload = json.dumps(report, indent=2) + "\n"

    # Stage all requested outputs into sibling temp files, then commit atomically so any failure
    # leaves pre-existing outputs untouched.
    header = (
        "# Rigel de novo rRNA supplemental GTF (aligner-discovered, zero hardcoded coordinates)\n"
        f"# Genome: {args.genome.name} | Query: {args.rrna_fasta.name} | min_id={args.min_identity} min_cov={args.min_cov}\n"
    )
    staged: list[tuple[Path, Path]] = []

    def _stage_file(final_path: Path) -> Path:
        final_path.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp_name = tempfile.mkstemp(
            prefix=f".{final_path.name}.", suffix=".tmp", dir=str(final_path.parent)
        )
        os.close(fd)
        tmp_path = Path(tmp_name)
        staged.append((tmp_path, final_path))
        return tmp_path

    try:
        if args.supplement_out is not None:
            tmp_supp = _stage_file(args.supplement_out)
            with _open_out(tmp_supp, compress=(args.supplement_out.suffix.lower() == ".gz")) as fs:
                fs.write(header)
                fs.writelines(gtf_lines)

        tmp_out = _stage_file(args.output)
        out_gz = args.output.suffix.lower() == ".gz"
        if args.gtf is None:
            with _open_out(tmp_out, compress=out_gz) as fout:
                fout.write(header)
                fout.writelines(gtf_lines)
        else:
            with _open_in(args.gtf) as fin, _open_out(tmp_out, compress=out_gz) as fout:
                _copy_stream_with_lf_guard(fin, fout, ensure_trailing_lf=bool(gtf_lines))
                fout.writelines(gtf_lines)

        if manifest_path is not None and manifest_payload is not None:
            tmp_manifest = _stage_file(manifest_path)
            tmp_manifest.write_text(manifest_payload, encoding="utf-8")

        if args.report_json is not None and report_payload is not None:
            tmp_report = _stage_file(args.report_json)
            tmp_report.write_text(report_payload, encoding="utf-8")

        _publish(staged)
    except BaseException:
        for tmp_path, _ in staged:
            tmp_path.unlink(missing_ok=True)
        raise

    print(
        f"[4/4] Done in {dt:.1f}s: {len(passed_top)} unit(s), {len(emitted_sense)} sense + "
        f"{len(emitted_as)} antisense genes emitted, {len(skipped_existing)} existing GTF rRNAs skipped -> {args.output}",
        file=sys.stderr, flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
