"""rigel.observable — the observable genome: where a read pair can be observed, and how often it is.

The index records two things, and they never mix.

* **The mask** (``unobservable.feather``): the reference's gaps, its long runs of ``N`` or ``n`` (:func:`gaps`), as merged
  half-open runs on each reference. How much sequence a gap stands for is not known, so no fragment over one has a
  length and none has a start. Fewer unknown bases mask nothing, since aligners place the pairs over them. The simulator
  draws no fragment over any unknown base (``rigel.sim.capture.sampler``).
* **The mappable shares** (``mappability.feather``): for every region, and for the boundary at its right end, the share
  of read pairs that an aligner places back where they came from, at each read length an alignable store measured (the
  companion tool that tiles a genome with read pairs, aligns them and counts, per base and read-length bin, the pairs
  covering the base and those placed back). A pair with several placements counts as placed back when one of them is its
  origin, as the EM sees all of them. A reference the store lacks has no share, with a warning; one it holds at another
  length is another assembly, and is refused. Without a store nothing is measured and the table has no column.

Gate: ``tests/test_index_observable.py``.
"""

from __future__ import annotations

import logging
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

import numpy as np
import pandas as pd

from .config import CONSTANTS

__all__ = [
    "UNOBSERVABLE_COLUMNS",
    "MappableShares",
    "check_mask",
    "check_shares",
    "gaps",
    "mappable_shares",
    "mask_from_fasta",
    "open_alignable_store",
    "store_record",
    "true_runs",
    "unknown_bases",
    "unknown_runs",
]

logger = logging.getLogger(__name__)

#: The mask's on-disk columns: one half-open ``[start, end)`` run per row.
UNOBSERVABLE_COLUMNS = ("ref", "start", "end")

#: A mappable share on disk: the fraction of this type's largest value.
SHARE_DTYPE = np.uint16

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


def mask_from_fasta(fasta_file: str | Path, ref_lengths: Mapping[str, int]) -> pd.DataFrame:
    """The mask: every reference's gaps, from the FASTA's own sequence."""
    import pysam

    with pysam.FastaFile(str(fasta_file)) as fa:
        return _frame({ref: gaps(fa.fetch(ref)) for ref in ref_lengths})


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


def store_record(store_path: str | Path, ref_lengths: Mapping[str, int]) -> dict:
    """What the manifest keeps of an alignable store: how it was made, the read lengths it measured and the references
    it lacks.

    Refused, before anything is written: a store that is not complete (a chunk never computed reads as unmappable
    everywhere it lies), one that holds a reference at another length (another assembly) and one that holds none of
    the FASTA's references (another genome, or other names).
    """
    with _managed_store(store_path) as store:
        status = str(store.status)
        if status != "complete":
            raise ValueError(
                f"The alignable store {store_path} is {status!r}, not 'complete': a chunk it never computed reads as "
                "unmappable, so its shares would be zero where an aligner can place reads. Finish the store "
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
                "%s of the FASTA's %s references are not in the alignable store (%s): how often reads are placed on "
                "them is not known, and every pair on them is taken to be placed.",
                f"{len(absent):,}",
                f"{len(ref_lengths):,}",
                CONSTANTS.qc.examples(absent),
            )
        bins = [int(b) for b in store.read_length_bins]
        if not bins or bins != sorted(set(bins)) or bins[0] < 1:
            raise ValueError(
                f"The alignable store {store_path} names no ascending read lengths ({bins}); rebuild the store."
            )
        return {
            "read_length_bins": bins,
            "aligner": str(store.aligner),
            "aligner_version": None
            if store.aligner_version is None
            else str(store.aligner_version),
            "frag_len_mean": int(store.frag_len_mean),
            "frag_len_sd": int(store.frag_len_sd),
            "error_rate": float(store.error_rate),
            "references_not_measured": absent,
        }


def _shares_at(
    store, read_length: int, regions_df: pd.DataFrame, mask: pd.DataFrame, window: int
) -> tuple[pd.Series, pd.Series]:
    """Every region's share, and its right boundary's, at one read length (:func:`mappable_shares`)."""
    n = len(regions_df)
    held = {str(name) for name in store.chromosomes}
    ref = regions_df["ref_name"].astype(str).to_numpy()
    start = regions_df["start"].to_numpy(np.int64)
    end = regions_df["end"].to_numpy(np.int64)
    gap_ref = mask["ref"].astype(str).to_numpy()
    first_rows = np.flatnonzero(np.r_[True, ref[1:] != ref[:-1]]) if n else np.zeros(0, np.int64)
    # the pairs over an object's bases, and those of them placed back: int64[n, 2]
    region = np.zeros((n, 2), dtype=np.int64)
    boundary = np.zeros((n, 2), dtype=np.int64)
    for row, stop in zip(first_rows, np.r_[first_rows[1:], n], strict=True):
        name = str(ref[row])
        if name not in held:
            continue
        starts, length = start[row:stop], int(end[stop - 1])
        gap_runs = mask.loc[gap_ref == name, ["start", "end"]].to_numpy(np.int64)
        for lo in range(0, length, window):
            hi = min(lo + window, length)
            # a store's first two channels: the pairs covering the base, and those placed back
            pairs = np.asarray(store.counts(name, lo, hi, read_length))[:, :2].astype(np.int64)
            for s, e in gap_runs[(gap_runs[:, 0] < hi) & (gap_runs[:, 1] > lo)]:
                pairs[max(s - lo, 0) : e - lo] = 0
            a, b = np.searchsorted(starts, lo, side="right") - 1, np.searchsorted(starts, hi)
            cuts = np.maximum(starts[a:b], lo) - lo
            region[row + a : row + b] += np.add.reduceat(pairs, cuts, axis=0)
            # a pair over a boundary covers the base on either side of it
            for base in (starts[1:] - 1, starts[1:]):
                a, b = np.searchsorted(base, [lo, hi])
                boundary[row + a : row + b] += pairs[base[a:b] - lo]

    def stored(pairs: np.ndarray) -> pd.Series:
        unmeasured = pairs[:, 0] == 0
        share = np.divide(pairs[:, 1], pairs[:, 0], out=np.zeros(n), where=~unmeasured)
        held_as = np.rint(share * np.iinfo(SHARE_DTYPE).max).astype(SHARE_DTYPE)
        return pd.Series(pd.arrays.IntegerArray(held_as, unmeasured))

    return stored(region), stored(boundary)


def mappable_shares(
    store_path: str | Path,
    regions_df: pd.DataFrame,
    mask: pd.DataFrame,
    *,
    window: int = CONSTANTS.resources.alignable_window_bp,
) -> pd.DataFrame:
    """The mappable shares from an alignable store: a row for each row of ``regions.feather``, and for each read length
    ``r`` of the store the columns ``region_r`` and ``boundary_r``, the latter of the boundary at the region's right end.

    A share is the pairs placed back over the pairs simulated, summed over a region's bases outside the mask, or over the
    two bases beside a boundary, which every pair over it covers. It is stored as the fraction of ``SHARE_DTYPE``'s
    largest value. Null where no pair was simulated: in a gap, on a reference the store lacks, and for the boundary of a
    reference's last region, which has none. A read length is read by a thread of its own, a window at a time.
    """
    with _managed_store(store_path) as store:
        bins = [int(b) for b in store.read_length_bins]

    def read(read_length: int) -> tuple[pd.Series, pd.Series]:
        with _managed_store(store_path) as own:
            return _shares_at(own, read_length, regions_df, mask, window)

    with ThreadPoolExecutor(len(bins)) as pool:
        found = list(pool.map(read, bins))
    columns = {f"region_{r}": region for r, (region, _) in zip(bins, found, strict=True)}
    columns |= {f"boundary_{r}": boundary for r, (_, boundary) in zip(bins, found, strict=True)}
    return pd.DataFrame(columns)


@dataclass(frozen=True, slots=True)
class MappableShares:
    """The index's mappable shares as a run reads them: NaN where nothing was measured."""

    #: int64[B], ascending: the read lengths measured; empty without a store.
    read_lengths: np.ndarray
    #: float32[R, B]: each region's share at each read length.
    region: np.ndarray
    #: float32[R, B]: the share of the boundary at each region's right end.
    boundary: np.ndarray


def check_shares(shares: pd.DataFrame, n_regions: int, read_lengths: list[int]) -> MappableShares:
    """The mappable shares as :meth:`TranscriptIndex.load` takes them, or ``ValueError``: exactly the columns of the
    read lengths the manifest names, in their stored type, and a row for each region."""
    expected = [f"{kind}_{r}" for kind in ("region", "boundary") for r in read_lengths]
    if list(shares.columns) != expected:
        raise ValueError(f"the mappable shares' columns are {list(shares.columns)}, not {expected}")
    if expected and len(shares) != n_regions:
        raise ValueError(f"the mappable shares have {len(shares):,} rows for {n_regions:,} regions")
    full = np.iinfo(SHARE_DTYPE).max

    def matrix(kind: str) -> np.ndarray:
        out = np.full((n_regions, len(read_lengths)), np.nan, dtype=np.float32)
        for j, r in enumerate(read_lengths):
            column = shares[f"{kind}_{r}"]
            known = column.notna().to_numpy()
            # a column without a null is read back as plain integers, one with nulls as floats
            values = column.to_numpy(dtype=np.float64, na_value=np.nan)[known]
            if np.any((values < 0) | (values > full) | (values != np.rint(values))):
                raise ValueError(f"the mappable shares' column {kind}_{r} holds no stored share")
            out[known, j] = values / full
        return out

    return MappableShares(
        np.asarray(read_lengths, dtype=np.int64), matrix("region"), matrix("boundary")
    )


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
