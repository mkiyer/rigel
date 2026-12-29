"""rigel.observable — the observable genome, the bases a read pair can be observed at.

Observability describes whether a fragment spanning a base can be placed back at its origin. The index
records the complement as a mask of merged half-open runs on each reference, written beside the regions
(``unobservable.feather``).

* With an alignable store (the companion tool that tiles a genome with read pairs, aligns them and counts, per base and
  read-length bin, the pairs covering the base and those placed back where they came from), the mask is the store's
  zero set at its longest read-length bin: every base no covering pair was placed back at
  (``AlignableStore.unmappable_regions`` at threshold 0). A pair placed on flanking sequence can span a short
  run of unknown bases, so the store can leave those bases observable. The longest bin serves every read
  length: a longer read maps more, so what it cannot place is unobservable to shorter reads too, up to a sliver. A
  reference the store lacks takes its gaps, with a warning; one it holds at another length is another assembly, and
  is refused.
* Without a store (synthetic genomes, and panels whose simulator places every fragment by truth), the mask is the
  reference's gaps, its long runs of ``N`` or ``n`` (:func:`gaps`): the one unobservability known without an aligner.
  Fewer unknown bases mask nothing, since aligners place the pairs over them. The simulator draws no fragment over any
  unknown base (``rigel.sim.capture.sampler``).

Gate: ``tests/test_index_observable.py``.
"""

from __future__ import annotations

import logging
from contextlib import contextmanager
from pathlib import Path
from typing import Mapping

import numpy as np
import pandas as pd

from .config import CONSTANTS

__all__ = [
    "UNOBSERVABLE_COLUMNS",
    "check_mask",
    "gaps",
    "mask_from_fasta",
    "mask_from_store",
    "open_alignable_store",
    "true_runs",
    "unknown_bases",
    "unknown_runs",
]

logger = logging.getLogger(__name__)

#: The mask's on-disk columns: one half-open ``[start, end)`` run per row.
UNOBSERVABLE_COLUMNS = ("ref", "start", "end")

#: ASCII separates a letter's two cases by one bit, so ORing it in lower-cases a letter, and only ``N`` and ``n`` become
#: ``n``.
_CASE_BIT = ord("a") - ord("A")
_N_LOWER = ord("n")


def unknown_bases(seq: str | bytes | np.ndarray) -> np.ndarray:
    """``bool[len(seq)]`` — True where the base is unknown (``N`` or ``n``)."""
    if isinstance(seq, str):
        seq = seq.encode()
    raw = (
        np.frombuffer(seq, dtype=np.uint8)
        if isinstance(seq, bytes)
        else np.asarray(seq, dtype=np.uint8)
    )
    return (raw | _CASE_BIT) == _N_LOWER


def true_runs(mask: np.ndarray) -> np.ndarray:
    """``int64[n, 2]`` — the ``[start, end)`` runs where a boolean array is true, ascending."""
    mask = np.asarray(mask, dtype=bool)
    if not mask.any():
        return np.empty((0, 2), dtype=np.int64)
    edges = np.diff(np.concatenate(([0], mask.view(np.int8), [0])))
    return np.stack([np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)], axis=1).astype(
        np.int64
    )


def unknown_runs(seq: str | bytes | np.ndarray) -> np.ndarray:
    """``int64[n, 2]`` — the ``[start, end)`` runs of unknown bases in a sequence, ascending."""
    return true_runs(unknown_bases(seq))


def _frame(runs_by_ref: Mapping[str, np.ndarray]) -> pd.DataFrame:
    """The mask as a frame, in the references' order and ascending within each."""
    refs, starts, ends = [], [], []
    for ref, runs in runs_by_ref.items():
        runs = np.asarray(runs, dtype=np.int64).reshape(-1, 2)
        refs.extend([ref] * runs.shape[0])
        starts.append(runs[:, 0])
        ends.append(runs[:, 1])
    return pd.DataFrame(
        {
            "ref": pd.Series(refs, dtype=object),
            "start": np.concatenate(starts) if starts else np.zeros(0, np.int64),
            "end": np.concatenate(ends) if ends else np.zeros(0, np.int64),
        }
    )


def gaps(seq: str | bytes | np.ndarray) -> np.ndarray:
    """``int64[n, 2]`` — the gaps of a sequence, ascending: its runs of ``CONSTANTS.fragment_length.min_gap_bases``
    unknown bases or more."""
    runs = unknown_runs(seq)
    return runs[runs[:, 1] - runs[:, 0] >= CONSTANTS.fragment_length.min_gap_bases]


def _fasta_gaps(fasta_file: str | Path, refs) -> dict[str, np.ndarray]:
    """Each named reference's gaps, from the FASTA's own sequence."""
    import pysam

    with pysam.FastaFile(str(fasta_file)) as fa:
        return {ref: gaps(fa.fetch(ref)) for ref in refs}


def mask_from_fasta(fasta_file: str | Path, ref_lengths: Mapping[str, int]) -> pd.DataFrame:
    """The mask with no store: every reference's gaps."""
    return _frame(_fasta_gaps(fasta_file, list(ref_lengths)))


def open_alignable_store(path: str | Path):
    """The alignable store at *path*, through the companion package's public API (``alignable.open``)."""
    if not Path(path).exists():
        raise FileNotFoundError(f"No alignable store at {path}")
    try:
        import alignable
    except ImportError as exc:  # pragma: no cover - environment guard
        raise RuntimeError(
            "Reading an alignable store requires the 'alignable' package. Install it into the rigel "
            "environment, or rebuild the index with --no-mappability."
        ) from exc
    # no chunk cache: the windows below read each chunk once, in order
    try:
        return alignable.open(str(path), cache_size=0)
    except FileNotFoundError as exc:
        directory = Path(path)
        if directory.name == "mappability.zarr" and not (directory / directory.name).exists():
            raise FileNotFoundError(
                f"Pass the Alignable output directory {directory.parent} to --alignable-zarr. "
                "The reader needs the directory containing mappability.zarr and its metadata."
            ) from exc
        raise


def _store_runs(store, ref: str, length: int, read_length: int, window: int) -> np.ndarray:
    """The store's zero set on one reference, read a window at a time and stitched where a run reaches a window's
    edge, so the window sets memory and never a run."""
    out: list[list[int]] = []
    for lo in range(0, length, window):
        hi = min(lo + window, length)
        for _ref, start, end in store.unmappable_regions(ref, lo, hi, read_length, threshold=0.0):
            if out and out[-1][1] == start:
                out[-1][1] = end
            else:
                out.append([int(start), int(end)])
    return np.asarray(out, dtype=np.int64).reshape(-1, 2)


def _close_store(store) -> None:
    """Release any open handles held by an alignable store."""
    close = getattr(store, "close", None)
    if callable(close):
        close()
        return
    root = getattr(store, "_root", None)
    underlying = getattr(root, "store", None)
    underlying_close = getattr(underlying, "close", None)
    if callable(underlying_close):
        underlying_close()


@contextmanager
def _managed_store(store_path: str | Path):
    """Open an alignable store and ensure its resources are closed on exit."""
    store = open_alignable_store(store_path)
    if hasattr(store, "__enter__") and hasattr(store, "__exit__"):
        with store as entered:
            yield entered
        return
    exc_active = False
    try:
        yield store
    except BaseException:
        exc_active = True
        raise
    finally:
        try:
            _close_store(store)
        except Exception:
            if not exc_active:
                raise
            logger.warning(
                "Failed to close alignable store %s during error cleanup",
                store_path,
                exc_info=True,
            )


def mask_from_store(
    store_path: str | Path,
    ref_lengths: Mapping[str, int],
    fasta_file: str | Path,
    *,
    window: int = CONSTANTS.resources.alignable_window_bp,
) -> tuple[pd.DataFrame, dict]:
    """The mask from an alignable store: its zero set at its longest read-length bin on every reference it holds at
    the FASTA's length, and the FASTA's gaps on any it does not hold. Returns ``(mask, record)``, the record
    being what the manifest keeps of the store's measure.

    Refused, before anything is written: a store that is not complete (a chunk never computed reads as unmappable
    everywhere it lies), one that holds a reference at another length (another assembly) and one that holds none of
    the FASTA's references (another genome, or other names).
    """
    with _managed_store(store_path) as store:
        status = str(store.status)
        if status != "complete":
            raise ValueError(
                f"The alignable store {store_path} is {status!r}, not 'complete': a chunk it never computed reads as "
                "unmappable, so its mask would exclude sequence an aligner can place. Finish the store "
                "(alignable finalize) or rebuild the index with --no-mappability."
            )
        chroms = {str(k): int(v) for k, v in store.chromosomes.items()}
        differ = [r for r, n in ref_lengths.items() if r in chroms and chroms[r] != int(n)]
        if differ:
            shown = ", ".join(
                f"{r} ({ref_lengths[r]:,} against {chroms[r]:,})"
                for r in differ[: CONSTANTS.qc.report_examples]
            )
            raise ValueError(
                f"The alignable store {store_path} holds {len(differ):,} of the FASTA's references at another length "
                f"({shown}): it was built for another assembly."
            )
        absent = [r for r in ref_lengths if r not in chroms]
        if len(absent) == len(ref_lengths):
            raise ValueError(
                f"None of the FASTA's {len(ref_lengths):,} references is in the alignable store {store_path} "
                f"({CONSTANTS.qc.examples(list(ref_lengths))}, against {CONSTANTS.qc.examples(list(chroms))}): the store "
                "was built for another genome or names its references differently."
            )
        if absent:
            logger.warning(
                "%s of the FASTA's %s references are not in the alignable store (%s): their unobservable runs are "
                "their gaps, %d N or more in a row.",
                f"{len(absent):,}",
                f"{len(ref_lengths):,}",
                CONSTANTS.qc.examples(absent),
                CONSTANTS.fragment_length.min_gap_bases,
            )
        if not store.read_length_bins:
            raise ValueError(
                f"alignable store {store_path} has no read_length_bins; rebuild the alignable store."
            )
        read_length = int(max(store.read_length_bins))
        from_fasta = _fasta_gaps(fasta_file, absent) if absent else {}
        runs = {
            ref: (
                _store_runs(store, ref, int(n), read_length, window)
                if ref in chroms
                else from_fasta[ref]
            )
            for ref, n in ref_lengths.items()
        }
        record = {
            "rule": "alignable store: no covering read pair placed back, at the store's longest read-length bin",
            "read_length": read_length,
            "read_length_bins": [int(b) for b in store.read_length_bins],
            "aligner": str(store.aligner),
            "aligner_version": None
            if store.aligner_version is None
            else str(store.aligner_version),
            "frag_len_mean": int(store.frag_len_mean),
            "frag_len_sd": int(store.frag_len_sd),
            "error_rate": float(store.error_rate),
            "references_from_fasta": absent,
        }
        return _frame(runs), record


def check_mask(mask: pd.DataFrame, ref_lengths: Mapping[str, int]) -> pd.DataFrame:
    """The mask as :meth:`TranscriptIndex.load` takes it, or ``ValueError``: exactly the three columns, every reference
    one of the index's, every run inside its reference, and the runs of each reference ascending and merged (no two
    touch). Returns the frame with ``start``/``end`` as int64."""
    if tuple(mask.columns) != UNOBSERVABLE_COLUMNS:
        raise ValueError(
            f"the unobservable mask's columns are {list(mask.columns)}, not {list(UNOBSERVABLE_COLUMNS)}"
        )
    ref = mask["ref"].astype(str).to_numpy()
    start = mask["start"].to_numpy(np.int64)
    end = mask["end"].to_numpy(np.int64)
    order = {name: i for i, name in enumerate(ref_lengths)}
    unknown = sorted(set(ref) - set(order))
    if unknown:
        raise ValueError(
            "the unobservable mask names references the index lacks: "
            f"{unknown[: CONSTANTS.qc.report_examples]}"
        )
    length = np.array([ref_lengths[r] for r in ref], dtype=np.int64)
    if np.any(start < 0) or np.any(end <= start) or np.any(end > length):
        raise ValueError("the unobservable mask holds a run that is empty or outside its reference")
    rid = np.array([order[r] for r in ref], dtype=np.int64)
    same = rid[1:] == rid[:-1]
    if np.any(rid[1:] < rid[:-1]) or np.any(same & (start[1:] <= end[:-1])):
        raise ValueError(
            "the unobservable mask is not in the references' order with each reference's runs ascending and merged"
        )
    return pd.DataFrame({"ref": pd.Series(ref, dtype=object), "start": start, "end": end})
