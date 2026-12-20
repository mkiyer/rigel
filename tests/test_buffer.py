"""`rigel.buffer` — the fragment buffer the EM reads, over the native accumulator.

The accumulator behind it, the chunks the buffer takes and hands back, `frag_id` assignment, the
fragment classes, spilling to disk and reading back, the finalizer, and the resolved-fragment surface.
Every chunk is built the way the scanner builds it — C++ `ResolvedFragment`s from
the resolver's `resolve_fragment` test seam, appended to the native `FragmentChunk`, finalized and handed
to `FragmentBuffer.inject_chunk` — so these exercise the real native path rather than a Python stand-in
that could diverge from it.
"""

import collections
import gc
import threading
import weakref

import numpy as np
import pytest

import rigel.buffer as buffer_mod
from rigel._resolve_impl.testing import FragmentChunk
from rigel.types import Strand
from rigel.splice import SpliceType
from _resolution_reference import GenomicInterval, make_fragment, resolve_fragment
from rigel.buffer import (
    FragmentBuffer,
    FRAG_AMBIG_SAME_STRAND,
    FRAG_MULTIMAPPER,
    FinalizedChunk,
)

# =====================================================================
# Fixtures -- use shared mini_index from conftest.py
# =====================================================================


def _resolve(index, exons, introns=()):
    """Create a Fragment and resolve it via C++ FragmentResolver.

    Returns the C++ ResolvedFragment, or None when the fragment has no exon blocks; an intergenic
    fragment resolves, with empty ``t_inds``.
    """
    frag = make_fragment(exons=tuple(exons), introns=tuple(introns))
    return resolve_fragment(frag, index)


def _exon(ref, start, end, strand=Strand.POS):
    """Shorthand for creating a GenomicInterval."""
    return GenomicInterval(ref, start, end, strand)


def _inject(buf, fragments, chunk_size=100, frag_ids=None):
    """Hand ``fragments`` to ``buf`` the way the scanner does: the native accumulator finalizes every
    ``chunk_size`` of them into a chunk. ``frag_ids`` defaults to each fragment's position."""
    if frag_ids is None:
        frag_ids = range(len(fragments))
    frag_ids = list(frag_ids)
    for lo in range(0, len(fragments), chunk_size):
        acc = FragmentChunk()
        for resolved, frag_id in zip(
            fragments[lo : lo + chunk_size], frag_ids[lo : lo + chunk_size]
        ):
            acc.append(resolved, frag_id)
        buf.inject_chunk(FinalizedChunk.from_raw(acc.finalize()))


def _consume(buf):
    return list(buf.iter_chunks_consuming())


def _only_chunk(buf):
    (chunk,) = _consume(buf)
    return chunk


def _spill_dirs(path):
    return [p for p in path.iterdir() if p.is_dir()]


_CHUNK_ARRAY_FIELDS = (
    "splice_type",
    "align_strand",
    "num_hits",
    "t_offsets",
    "t_indices",
    "frag_lengths",
    "exon_bp",
    "ambig_strand",
    "frag_id",
    "read_length",
    "genomic_footprint",
    "genomic_start",
    "nm",
    "clip",
    "junction_mismatches",
)


def _chunk_payloads(buf):
    return [
        (chunk.size, {name: getattr(chunk, name).copy() for name in _CHUNK_ARRAY_FIELDS})
        for chunk in buf.iter_chunks_consuming()
    ]


def _assert_chunk_payloads_equal(left, right):
    assert len(left) == len(right)
    for (left_size, left_arrays), (right_size, right_arrays) in zip(left, right):
        assert left_size == right_size
        for name in _CHUNK_ARRAY_FIELDS:
            assert np.array_equal(left_arrays[name], right_arrays[name]), name


# =====================================================================
# FragmentChunk -- direct C++ tests
# =====================================================================


class TestFragmentAccumulator:
    """Test FragmentChunk directly (no FragmentBuffer)."""

    def test_append_and_size(self, mini_index):
        acc = FragmentChunk()
        assert acc.size == 0

        result = _resolve(mini_index, [_exon("chr1", 120, 180)])
        assert result is not None
        acc.append(result, 0)
        assert acc.size == 1

    def test_finalize_returns_dict(self, mini_index):
        acc = FragmentChunk()
        result = _resolve(mini_index, [_exon("chr1", 120, 180)])
        acc.append(result, 0)

        raw = acc.finalize()
        assert isinstance(raw, dict)
        assert raw["size"] == 1
        assert "splice_type" in raw
        assert "t_offsets" in raw
        assert "t_indices" in raw

    def test_finalize_carries_the_stored_ambig_strand(self, mini_index):
        acc = FragmentChunk()
        result = _resolve(mini_index, [_exon("chr1", 120, 180)])
        assert result.ambig_strand == 0
        assert len(result.t_inds) >= 2

        acc.append(result, 0)
        raw = acc.finalize()

        assert raw["ambig_strand"].tolist() == [0]

    def test_finalize_multiple(self, mini_index):
        acc = FragmentChunk()

        # Exon in g1 region -> hits t1, t2
        r1 = _resolve(mini_index, [_exon("chr1", 120, 180)])
        # Exon in g2 region -> hits t3
        r2 = _resolve(mini_index, [_exon("chr1", 1020, 1080, Strand.NEG)])
        acc.append(r1, 0)
        acc.append(r2, 1)
        assert acc.size == 2

        raw = acc.finalize()
        assert raw["size"] == 2

    def test_finalize_buffer_payload_dtypes(self, mini_index):
        acc = FragmentChunk()
        result = _resolve(mini_index, [_exon("chr1", 120, 180)])
        acc.append(result, 0)

        raw = acc.finalize()
        assert raw["frag_lengths"].dtype == np.int32
        assert raw["exon_bp"].dtype == np.uint16
        assert raw["read_length"].dtype == np.uint16
        assert raw["nm"].dtype == np.uint16
        assert raw["clip"].dtype == np.uint16
        assert raw["junction_mismatches"].dtype == np.uint16
        assert raw["num_hits"].dtype == np.int32
        assert "intron_bp" not in raw

    def test_append_read_length_overflow_names_column(self, mini_index):
        result = _resolve(mini_index, [_exon("chr1", 10_000, 10_000 + 65_536)])
        assert result is not None
        assert result.read_length == 65_536

        acc = FragmentChunk()
        with pytest.raises(RuntimeError, match="read_length"):
            acc.append(result, 0)

    def test_append_nm_overflow_names_column(self, mini_index):
        """An NM past 16 bits is refused, naming its column, as read_length is: it would wrap silently."""
        result = _resolve(mini_index, [_exon("chr1", 120, 180)])
        result.nm = 65_536
        acc = FragmentChunk()
        with pytest.raises(RuntimeError, match="'nm'"):
            acc.append(result, 0)

    def test_num_hits_past_16_bits_is_stored_whole(self, mini_index):
        """A template's valid hits are its R1 places times its R2 places, so a read pair in a repeat can have more than
        65,535. In 16 bits 65,536 hits would read as 0 and 65,537 as 1, a unique mapper."""
        result = _resolve(mini_index, [_exon("chr1", 120, 180)])
        result.num_hits = 65_537
        acc = FragmentChunk()
        acc.append(result, 0)
        assert acc.finalize()["num_hits"].tolist() == [65_537]

    def test_append_read_length_uint16_boundary(self, mini_index):
        result = _resolve(mini_index, [_exon("chr1", 10_000, 10_000 + 65_535)])
        assert result is not None
        assert result.read_length == 65_535

        acc = FragmentChunk()
        acc.append(result, 0)
        raw = acc.finalize()
        assert raw["read_length"].tolist() == [65_535]


# =====================================================================
# FragmentBuffer -- the chunks it takes and hands back
# =====================================================================


class TestFragmentBufferBasic:
    def test_empty_buffer(self, mini_index):
        buf = FragmentBuffer()
        assert buf.total_fragments == 0
        assert _consume(buf) == []

    def test_single_fragment(self, mini_index):
        buf = FragmentBuffer()
        result = _resolve(mini_index, [_exon("chr1", 120, 180)])
        assert result is not None
        _inject(buf, [result])

        assert buf.total_fragments == 1
        chunk = _only_chunk(buf)
        assert chunk.size == 1
        # t1 and t2 both have exon (99,200), so this should hit both
        assert int(np.diff(chunk.t_offsets)[0]) >= 1

    def test_roundtrip_preserves_splice_type(self, mini_index):
        """Splice type should survive through the C++ accumulator."""
        r_unspliced = _resolve(mini_index, [_exon("chr1", 120, 180)])
        assert r_unspliced is not None

        buf = FragmentBuffer()
        _inject(buf, [r_unspliced])

        assert _only_chunk(buf).splice_type[0] == int(SpliceType.UNSPLICED)

    def test_roundtrip_preserves_strand(self, mini_index):
        """Exon strand should survive through the C++ accumulator."""
        r = _resolve(mini_index, [_exon("chr1", 120, 180, Strand.POS)])
        buf = FragmentBuffer()
        _inject(buf, [r])

        assert _only_chunk(buf).align_strand[0] == int(Strand.POS)

    def test_multiple_fragments_different_genes(self, mini_index):
        """Fragments from different genes should be buffered correctly."""
        r1 = _resolve(mini_index, [_exon("chr1", 120, 180)])
        r2 = _resolve(mini_index, [_exon("chr1", 1020, 1080, Strand.NEG)])

        buf = FragmentBuffer()
        _inject(buf, [r1, r2])

        assert _only_chunk(buf).size == 2

    def test_chunks_are_consumed_in_order(self, mini_index):
        buf = FragmentBuffer()
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 25, chunk_size=10)

        assert buf.total_fragments == 25

        chunks = _consume(buf)
        assert [chunk.size for chunk in chunks] == [10, 10, 5]
        assert np.concatenate([chunk.frag_id for chunk in chunks]).tolist() == list(range(25))
        assert _consume(buf) == []
        assert buf.memory_bytes == 0

    def test_num_hits_preserved(self, mini_index):
        """num_hits set on ResolvedFragment should survive buffer round-trip."""
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        r.num_hits = 3

        buf = FragmentBuffer()
        _inject(buf, [r])

        assert _only_chunk(buf).num_hits[0] == 3

    def test_nm_preserved(self, mini_index):
        """NM edit distance should survive buffer round-trip."""
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        r.nm = 5

        buf = FragmentBuffer()
        _inject(buf, [r])

        assert _only_chunk(buf).nm[0] == 5

    def test_nm_default_zero(self, mini_index):
        """Default NM should be 0."""
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])

        buf = FragmentBuffer()
        _inject(buf, [r])

        assert _only_chunk(buf).nm[0] == 0

    def test_chunk_payload_dtypes(self, mini_index):
        """Buffer chunks store bounded hot-path payloads as uint16."""
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])

        buf = FragmentBuffer()
        _inject(buf, [r])

        chunk = _only_chunk(buf)
        assert chunk.frag_lengths.dtype == np.int32
        assert chunk.exon_bp.dtype == np.uint16
        assert chunk.junction_mismatches.dtype == np.uint16
        assert chunk.read_length.dtype == np.uint16
        assert not hasattr(chunk, "intron_bp")

    def test_memory_bytes_positive(self, mini_index):
        buf = FragmentBuffer()
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 50)

        assert buf.memory_bytes > 0
        assert _only_chunk(buf).memory_bytes > 0


# =====================================================================
# FragmentBuffer -- frag_id round-trip
# =====================================================================


class TestFragId:
    def test_frag_id_preserves_value(self, mini_index):
        """Explicit frag_id should survive append -> finalize -> inject -> consume."""
        buf = FragmentBuffer()
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 3, frag_ids=[42, 42, 99])

        assert _only_chunk(buf).frag_id.tolist() == [42, 42, 99]

    def test_frag_id_chunk_array(self, mini_index):
        """frag_id should be accessible as chunk array."""
        buf = FragmentBuffer()
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 5, frag_ids=[i // 2 for i in range(5)])

        assert list(_only_chunk(buf).frag_id) == [0, 0, 1, 1, 2]

    def test_frag_id_survives_spill(self, mini_index, tmp_path):
        """frag_id should survive Arrow IPC spill and reload."""
        buf = FragmentBuffer(
            max_memory_bytes=1,  # force spill
            spill_dir=tmp_path,
        )
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        frag_ids = [i // 3 for i in range(100)]
        _inject(buf, [r] * 100, chunk_size=50, frag_ids=frag_ids)

        assert buf.n_spilled > 0
        result_ids = np.concatenate([chunk.frag_id for chunk in _consume(buf)]).tolist()
        assert result_ids == frag_ids


# =====================================================================
# FragmentBuffer -- fragment_classes
# =====================================================================


class TestFragmentClasses:
    def test_unique_gene_single_transcript(self, mini_index):
        """g2 exon region -> t3 + synthetic span -> FRAG_AMBIG_SAME_STRAND."""
        r = _resolve(mini_index, [_exon("chr1", 1020, 1080, Strand.NEG)])
        assert r is not None
        assert r.ambig_strand == 0
        t_inds = list(r.t_inds)
        assert len(t_inds) == 2  # t3 + synthetic span

        buf = FragmentBuffer()
        _inject(buf, [r])

        assert _only_chunk(buf).fragment_classes[0] == FRAG_AMBIG_SAME_STRAND

    def test_isoform_ambiguous(self, mini_index):
        """g1 shared exon region -> t1 + t2 (same strand) -> FRAG_AMBIG_SAME_STRAND."""
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        assert r is not None
        assert r.ambig_strand == 0
        assert len(list(r.t_inds)) == 3  # t1, t2 + synthetic span

        buf = FragmentBuffer()
        _inject(buf, [r])

        assert _only_chunk(buf).fragment_classes[0] == FRAG_AMBIG_SAME_STRAND

    def test_multimapper(self, mini_index):
        """NH > 1 -> FRAG_MULTIMAPPER regardless of gene count."""
        r = _resolve(mini_index, [_exon("chr1", 1020, 1080, Strand.NEG)])
        r.num_hits = 3

        buf = FragmentBuffer()
        _inject(buf, [r])

        assert _only_chunk(buf).fragment_classes[0] == FRAG_MULTIMAPPER

    def test_mixed_classes(self, mini_index):
        """Multiple fragment classes in one chunk."""
        r_unambig = _resolve(mini_index, [_exon("chr1", 1020, 1080, Strand.NEG)])
        r_iso = _resolve(mini_index, [_exon("chr1", 120, 180)])
        r_mm = _resolve(mini_index, [_exon("chr1", 1020, 1080, Strand.NEG)])
        r_mm.num_hits = 2

        buf = FragmentBuffer()
        _inject(buf, [r_unambig, r_iso, r_mm])

        fc = _only_chunk(buf).fragment_classes
        assert fc[0] == FRAG_AMBIG_SAME_STRAND  # t3 + synthetic span
        assert fc[1] == FRAG_AMBIG_SAME_STRAND
        assert fc[2] == FRAG_MULTIMAPPER

    def test_the_class_codes_are_the_native_scorers(self):
        """The codes have one definition, in the native scorer that routes on them: ``rigel.buffer`` reads
        them from ``_scoring_impl`` rather than restating them. Their values are pinned as the splice types'
        are: they cross the ABI in uint8 and int8 arrays, where -1 is no class."""
        import rigel._scoring_impl as native_scoring

        names = (
            "FRAG_UNAMBIG",
            "FRAG_AMBIG_SAME_STRAND",
            "FRAG_AMBIG_OPP_STRAND",
            "FRAG_MULTIMAPPER",
        )
        native = [getattr(native_scoring, name) for name in names]
        assert [getattr(buffer_mod, name) for name in names] == native
        assert native == [0, 1, 2, 3]


# =====================================================================
# FragmentBuffer -- disk spill
# =====================================================================


class TestDiskSpill:
    def test_spill_triggers_above_threshold(self, mini_index, tmp_path):
        """When in-memory chunks exceed max_memory_bytes, spill to disk."""
        buf = FragmentBuffer(
            max_memory_bytes=1,
            spill_dir=tmp_path,
        )
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 150, chunk_size=50)

        assert buf.n_spilled > 0
        assert buf.total_fragments == 150
        buf.cleanup()

    def test_spill_preserves_data(self, mini_index, tmp_path):
        """Data roundtrips correctly through Arrow IPC spill."""
        buf = FragmentBuffer(
            max_memory_bytes=1,
            spill_dir=tmp_path,
        )
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 100, chunk_size=50)

        assert buf.n_spilled > 0
        chunks = _consume(buf)
        assert sum(chunk.size for chunk in chunks) == 100
        for chunk in chunks:
            assert (chunk.splice_type == int(SpliceType.UNSPLICED)).all()
        buf.cleanup()

    def test_forced_spill_matches_in_memory_chunks(self, mini_index, tmp_path):
        """Forced-spill chunks match the in-memory path exactly."""
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])

        in_memory = FragmentBuffer(
            max_memory_bytes=0,
        )
        spilled = FragmentBuffer(
            max_memory_bytes=1,
            spill_dir=tmp_path,
        )
        _inject(in_memory, [r] * 75, chunk_size=25)
        _inject(spilled, [r] * 75, chunk_size=25)

        try:
            assert spilled.n_spilled > 0
            _assert_chunk_payloads_equal(_chunk_payloads(in_memory), _chunk_payloads(spilled))
        finally:
            in_memory.cleanup()
            spilled.cleanup()

    def test_forced_spill_keeps_each_candidates_junction_mismatches(self, mini_index, tmp_path):
        """A block 10 bases into t0's and t1's intron: its junction mismatches, one per candidate, read back from a
        spill as they were written."""
        r = _resolve(mini_index, [_exon("chr1", 150, 210)])
        assert max(r.junction_mismatches) > 0

        in_memory = FragmentBuffer(max_memory_bytes=0)
        spilled = FragmentBuffer(max_memory_bytes=1, spill_dir=tmp_path)
        _inject(in_memory, [r] * 30, chunk_size=10)
        _inject(spilled, [r] * 30, chunk_size=10)
        try:
            assert spilled.n_spilled > 0
            expected, found = _chunk_payloads(in_memory), _chunk_payloads(spilled)
            _assert_chunk_payloads_equal(expected, found)
            assert all(fields["junction_mismatches"].any() for _size, fields in found)
        finally:
            in_memory.cleanup()
            spilled.cleanup()

    def test_iter_chunks_consuming_waits_and_deletes_spill(self, mini_index, tmp_path):
        buf = FragmentBuffer(
            max_memory_bytes=1,
            spill_dir=tmp_path,
        )
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 40, chunk_size=20)

        spill_paths = [c.path for c in buf._chunks if isinstance(c, buffer_mod.PendingSpill)]
        assert spill_paths
        chunks = _consume(buf)

        assert sum(chunk.size for chunk in chunks) == 40
        assert len(buf._chunks) == 0
        assert all(not path.exists() for path in spill_paths)
        buf.cleanup()

    def test_the_spill_writer_drops_a_chunk_before_reporting_it_written(
        self, mini_index, tmp_path, monkeypatch
    ):
        """A chunk is up to a million fragments against a 2 GiB budget, so a written chunk the writer still held
        while blocked on its queue would be one chunk over the budget. A chunk takes no weak reference; its arrays
        do, and die with it."""
        written = []
        original = buffer_mod.spill_chunk

        def spill(chunk, path):
            written.append(weakref.ref(chunk.frag_id))
            original(chunk, path)

        monkeypatch.setattr(buffer_mod, "spill_chunk", spill)
        buf = FragmentBuffer(max_memory_bytes=1, spill_dir=tmp_path)
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 20, chunk_size=20)
        try:
            (pending,) = [c for c in buf._chunks if isinstance(c, buffer_mod.PendingSpill)]
            pending.done.wait()
            gc.collect()
            assert len(written) == 1 and written[0]() is None
        finally:
            buf.cleanup()

    def test_consuming_releases_a_chunk_before_loading_the_next(
        self, mini_index, tmp_path, monkeypatch
    ):
        """The consumer drops each chunk before it advances (as scoring does); holding it in the iterator
        while the next one loads from disk would put two chunks in memory at once."""
        buf = FragmentBuffer(max_memory_bytes=1, spill_dir=tmp_path)
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 60, chunk_size=20)
        yielded, alive_at_load = [], []
        original = buffer_mod.load_chunk

        def load(path):
            gc.collect()
            alive_at_load.append([ref() is not None for ref in yielded])
            return original(path)

        monkeypatch.setattr(buffer_mod, "load_chunk", load)
        try:
            for chunk in buf.iter_chunks_consuming():
                yielded.append(weakref.ref(chunk.frag_id))
                del chunk
            assert alive_at_load == [[], [False], [False, False]]
        finally:
            buf.cleanup()

    def test_writer_exception_reaches_next_consumer(self, mini_index, tmp_path, monkeypatch):
        def fail_spill(chunk, path):
            raise OSError("synthetic spill failure")

        monkeypatch.setattr(buffer_mod, "spill_chunk", fail_spill)
        buf = FragmentBuffer(
            max_memory_bytes=1,
            spill_dir=tmp_path,
        )
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 10, chunk_size=10)

        with pytest.raises(RuntimeError, match="Failed to spill buffer chunk"):
            buf.cleanup()
        with pytest.raises(RuntimeError, match="Failed to spill buffer chunk"):
            _consume(buf)
        assert _spill_dirs(tmp_path) == []

    @pytest.mark.parametrize("budget", [0, 1], ids=["no-spill", "spill-every-chunk"])
    def test_a_chunks_insertion_never_walks_the_earlier_chunks(self, mini_index, tmp_path, budget):
        """Checking earlier chunks for a failed spill at each insertion would take quadratic time."""

        class CountingDeque(collections.deque):
            walks = 0

            def __iter__(self):
                CountingDeque.walks += 1
                return super().__iter__()

        buf = FragmentBuffer(max_memory_bytes=budget, spill_dir=tmp_path)
        buf._chunks = CountingDeque()
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        try:
            _inject(buf, [r] * 60, chunk_size=5, frag_ids=range(60))
            assert CountingDeque.walks == 0
            assert buf.n_spilled == (12 if budget else 0)
            chunks = _consume(buf)
            assert [int(i) for chunk in chunks for i in chunk.frag_id] == list(range(60))
        finally:
            buf.cleanup()
        assert _spill_dirs(tmp_path) == []

    def test_resident_chunks_leave_before_the_first_spill_load(
        self, mini_index, tmp_path, monkeypatch
    ):
        """At the first disk read the scorer is still growing its own candidate arrays."""
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        with FragmentBuffer(max_memory_bytes=0) as sample:
            _inject(sample, [r] * 5)
            size = sample.memory_bytes
        loads = []
        original = buffer_mod.load_chunk

        def record(path):
            loads.append(buf.memory_bytes)
            return original(path)

        monkeypatch.setattr(buffer_mod, "load_chunk", record)
        with FragmentBuffer(max_memory_bytes=2 * size, spill_dir=tmp_path) as buf:
            _inject(buf, [r] * 20, chunk_size=5)
            assert buf.memory_bytes == 2 * size
            assert buf.n_spilled == 2
            chunks = _consume(buf)
            assert loads == [0, 0]
            np.testing.assert_array_equal(
                np.concatenate([x.frag_id for x in chunks]), np.arange(20)
            )
            assert buf.memory_bytes == 0
        assert _spill_dirs(tmp_path) == []

    def test_spilling_an_oversized_chunk_keeps_earlier_and_later_rows(self, mini_index, tmp_path):
        """An oversized input leaves space for a later small chunk. Replay stays in arrival order."""
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        with FragmentBuffer(max_memory_bytes=0) as sample:
            _inject(sample, [r] * 2)
            size = sample.memory_bytes
        with FragmentBuffer(max_memory_bytes=2 * size, spill_dir=tmp_path) as buf:
            _inject(buf, [r] * 2)
            _inject(buf, [r] * 100, frag_ids=range(2, 102))
            assert buf.memory_bytes == size
            _inject(buf, [r] * 2, frag_ids=range(102, 104))
            assert buf.n_spilled == 1
            assert buf.memory_bytes == 2 * size
            assert buf.total_fragments == 104
            chunks = _consume(buf)
            assert [chunk.size for chunk in chunks] == [2, 100, 2]
            np.testing.assert_array_equal(
                np.concatenate([x.frag_id for x in chunks]), np.arange(104)
            )
        assert _spill_dirs(tmp_path) == []

    def test_reading_between_insertions_preserves_order(self, mini_index, tmp_path):
        """Consume a spill, append another, then finish the same iterator."""
        buf = FragmentBuffer(max_memory_bytes=1, spill_dir=tmp_path)
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        try:
            _inject(buf, [r] * 10, chunk_size=5, frag_ids=range(10))
            reading = buf.iter_chunks_consuming()
            first = [int(i) for i in next(reading).frag_id]
            _inject(buf, [r] * 5, chunk_size=5, frag_ids=range(10, 15))
            assert buf.n_spilled == 3 and buf.memory_bytes == 0
            rest = [int(i) for chunk in reading for i in chunk.frag_id]
            assert first + rest == list(range(15))
        finally:
            buf.cleanup()

    def test_a_failed_spill_stops_the_next_insertion(self, mini_index, tmp_path, monkeypatch):
        """A spill that fails is reported by the next chunk's insertion, not only when the buffer is read, so a scan
        does not run on into a buffer it can no longer read back; the failed chunk's own error is the cause."""
        written = []
        original = buffer_mod.spill_chunk

        def fail_second(chunk, path):
            written.append(path)
            if len(written) == 2:
                raise OSError("synthetic spill failure")
            original(chunk, path)

        monkeypatch.setattr(buffer_mod, "spill_chunk", fail_second)
        buf = FragmentBuffer(max_memory_bytes=1, spill_dir=tmp_path)
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 10, chunk_size=5)
        spilled = [c for c in buf._chunks if isinstance(c, buffer_mod.PendingSpill)]
        for pending in spilled:
            pending.done.wait(timeout=5)
        with pytest.raises(RuntimeError, match="Failed to spill buffer chunk") as raised:
            _inject(buf, [r] * 5, chunk_size=5)
        assert isinstance(raised.value.__cause__, OSError)
        assert str(spilled[1].path) in str(raised.value)
        with pytest.raises(RuntimeError, match="Failed to spill buffer chunk"):
            buf.cleanup()
        assert _spill_dirs(tmp_path) == []

    def test_cleanup_waits_for_pending_spill(self, mini_index, tmp_path, monkeypatch):
        real_spill = buffer_mod.spill_chunk
        started = threading.Event()
        allow_write = threading.Event()

        def slow_spill(chunk, path):
            started.set()
            assert allow_write.wait(timeout=5)
            real_spill(chunk, path)

        monkeypatch.setattr(buffer_mod, "spill_chunk", slow_spill)
        buf = FragmentBuffer(
            max_memory_bytes=1,
            spill_dir=tmp_path,
        )
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 10, chunk_size=10)

        assert started.wait(timeout=5)
        (pending,) = [c for c in buf._chunks if isinstance(c, buffer_mod.PendingSpill)]
        assert not pending.done.is_set()

        cleanup_done = threading.Event()
        cleanup_errors = []

        def run_cleanup():
            try:
                buf.cleanup()
            except BaseException as exc:
                cleanup_errors.append(exc)
            finally:
                cleanup_done.set()

        cleanup_thread = threading.Thread(target=run_cleanup)
        cleanup_thread.start()
        assert not cleanup_done.wait(timeout=0.05)
        allow_write.set()
        cleanup_thread.join(timeout=5)

        assert cleanup_done.is_set()
        assert cleanup_errors == []
        assert _spill_dirs(tmp_path) == []

    def test_cleanup_idempotent_with_spills(self, mini_index, tmp_path):
        buf = FragmentBuffer(
            max_memory_bytes=1,
            spill_dir=tmp_path,
        )
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 40, chunk_size=20)

        buf.cleanup()
        buf.cleanup()

        assert _spill_dirs(tmp_path) == []

    def test_cleanup_removes_files(self, mini_index, tmp_path):
        buf = FragmentBuffer(
            max_memory_bytes=1,
            spill_dir=tmp_path,
        )
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 100, chunk_size=50)

        assert buf.n_spilled > 0
        assert len(_spill_dirs(tmp_path)) > 0

        buf.cleanup()
        assert _spill_dirs(tmp_path) == []

    def test_context_manager_cleanup(self, mini_index, tmp_path):
        with FragmentBuffer(
            max_memory_bytes=1,
            spill_dir=tmp_path,
        ) as buf:
            r = _resolve(mini_index, [_exon("chr1", 120, 180)])
            _inject(buf, [r] * 100, chunk_size=50)
            assert buf.n_spilled > 0

        assert _spill_dirs(tmp_path) == []

    def test_no_spill_when_disabled(self, mini_index):
        """max_memory_bytes=0 disables spilling."""
        buf = FragmentBuffer(
            max_memory_bytes=0,
        )
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 25, chunk_size=10)

        assert buf.n_spilled == 0
        assert len(_consume(buf)) == 3

    def test_no_spill_under_threshold(self, mini_index):
        """Small buffer should not spill."""
        buf = FragmentBuffer(
            max_memory_bytes=100 * 1024**2,
        )
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 25)

        assert buf.n_spilled == 0


# =====================================================================
# FragmentBuffer -- the finalizer, for a buffer dropped without cleanup()
# =====================================================================


class TestFinalizer:
    def test_dropped_buffer_is_collected_and_its_spill_dir_removed(self, mini_index, tmp_path):
        """The finalizer must not hold the buffer: one that does keeps it, its chunks and its writer
        thread alive until the interpreter exits."""
        buf = FragmentBuffer(max_memory_bytes=1, spill_dir=tmp_path)
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 20, chunk_size=10)
        assert buf.n_spilled > 0
        assert _spill_dirs(tmp_path)

        alive = weakref.ref(buf)
        thread = buf._spill_writer._thread
        del buf
        gc.collect()

        assert alive() is None
        thread.join(timeout=5)  # the finalizer queues the stop without waiting for it
        assert not thread.is_alive()
        assert _spill_dirs(tmp_path) == []

    def test_finalizer_never_waits_on_the_writer(self, mini_index, tmp_path, monkeypatch):
        """Garbage collection can run the finalizer on a thread holding a lock the writer needs: a logging handler's,
        when a collection runs inside a log call while the writer logs its chunk. Waiting on the writer there would
        deadlock, so the finalizer only queues the stop; the writer still writes what it holds once the lock is free,
        removes the directory and exits."""
        real_spill = buffer_mod.spill_chunk
        lock = threading.Lock()  # the logging handler's lock, in miniature
        writing = threading.Event()
        holding, ready, finalized = threading.Event(), threading.Event(), threading.Event()
        box = {}

        def spill_under_the_lock(chunk, path):
            writing.set()
            with lock:
                real_spill(chunk, path)

        def collect_inside_a_log_call():
            with lock:
                holding.set()
                if ready.wait(timeout=5):
                    box["finalizer"]()  # what garbage collection would call, on this thread
            finalized.set()

        monkeypatch.setattr(buffer_mod, "spill_chunk", spill_under_the_lock)
        threading.Thread(target=collect_inside_a_log_call, daemon=True).start()
        assert holding.wait(timeout=5)
        buf = FragmentBuffer(max_memory_bytes=1, spill_dir=tmp_path)
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 10, chunk_size=10)
        assert writing.wait(timeout=5)  # the writer holds the chunk and waits for the lock
        box["finalizer"] = buf._spill_finalizer
        thread = buf._spill_writer._thread
        ready.set()

        assert finalized.wait(timeout=5), (
            "the finalizer waited on a writer blocked on its caller's lock"
        )
        thread.join(timeout=5)
        assert not thread.is_alive()
        assert _spill_dirs(tmp_path) == []

    def test_finalizer_on_the_writer_thread_does_not_wait_on_itself(
        self, mini_index, tmp_path, monkeypatch
    ):
        """Garbage collection can run the finalizer on the spill writer's own thread. There it must
        neither join nor wait on that thread; the thread still writes what it holds, removes the
        directory and exits."""
        real_spill = buffer_mod.spill_chunk
        ready = threading.Event()
        finalized = threading.Event()
        errors = []
        box = {}

        def spill_then_finalize(chunk, path):
            assert ready.wait(timeout=5)
            real_spill(chunk, path)
            try:
                box["finalizer"]()  # what garbage collection would call, on this thread
            except BaseException as exc:
                errors.append(exc)
            finally:
                finalized.set()

        monkeypatch.setattr(buffer_mod, "spill_chunk", spill_then_finalize)
        buf = FragmentBuffer(max_memory_bytes=1, spill_dir=tmp_path)
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        _inject(buf, [r] * 10, chunk_size=10)
        box["finalizer"] = buf._spill_finalizer
        thread = buf._spill_writer._thread
        ready.set()

        assert finalized.wait(timeout=5)
        assert errors == []
        thread.join(timeout=5)
        assert not thread.is_alive()
        assert _spill_dirs(tmp_path) == []

    def test_context_manager_preserves_body_exception_when_spill_fails(
        self, mini_index, tmp_path, monkeypatch
    ):
        """If the context body raises while a background spill also failed, __exit__ must clean up
        the writer and temp dir without masking the active body exception."""
        failed = threading.Event()

        def fail_spill(chunk, path):
            failed.set()
            raise OSError("simulated disk full")

        monkeypatch.setattr(buffer_mod, "spill_chunk", fail_spill)
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])

        with pytest.raises(ValueError, match="body failed"):
            with FragmentBuffer(max_memory_bytes=1, spill_dir=tmp_path) as buf:
                _inject(buf, [r] * 10, chunk_size=10)
                assert failed.wait(timeout=5)
                # Ensure the background thread has recorded pending.error before exiting
                buf._chunks[0].done.wait(timeout=5)
                raise ValueError("body failed")

        assert _spill_dirs(tmp_path) == []

    def test_spill_and_load_preserves_64bit_place_offsets(self, mini_index, tmp_path):
        """Place-mass CSR columns spill as 64-bit LargeListArray and round-trip without narrowing."""
        import pyarrow as pa
        import pyarrow.feather as pf

        acc = FragmentChunk()
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        acc.append(r, 0)
        acc.append(r, 1)
        raw = acc.finalize()
        raw["place_offsets"] = np.array([0, 2, 3], dtype=np.int64)
        raw["place_kind"] = np.array([0, 1, 2], dtype=np.int8)
        raw["place_index"] = np.array([10, 20, 30], dtype=np.int64)
        raw["place_mass"] = np.array([0.25, 0.75, 1.0], dtype=np.float32)
        chunk = FinalizedChunk.from_raw(raw)

        spill_path = tmp_path / "chunk_places.arrow"
        buffer_mod.spill_chunk(chunk, spill_path)

        table = pf.read_table(str(spill_path))
        assert pa.types.is_large_list(table.schema.field("place_kind").type)
        loaded = buffer_mod.load_chunk(spill_path)
        assert loaded.place_offsets.dtype == np.int64
        np.testing.assert_array_equal(loaded.place_offsets, chunk.place_offsets)
        np.testing.assert_array_equal(loaded.place_kind, chunk.place_kind)
        np.testing.assert_array_equal(loaded.place_index, chunk.place_index)
        np.testing.assert_array_equal(loaded.place_mass, chunk.place_mass)


# =====================================================================
# ResolvedFragment -- C++ object properties
# =====================================================================


class TestResolvedFragment:
    """Test the C++ ResolvedFragment object returned by resolve_fragment."""

    def test_t_inds_type(self, mini_index):
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        assert r is not None
        t_list = list(r.t_inds)
        assert len(t_list) >= 1

    def test_unspliced_fragment(self, mini_index):
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        assert r.splice_type == int(SpliceType.UNSPLICED)

    def test_spliced_fragment(self, mini_index):
        """Fragment with annotated intron -> SPLICED_ANNOT."""
        r = _resolve(
            mini_index,
            exons=[
                _exon("chr1", 120, 200),
                _exon("chr1", 299, 380),
            ],
            introns=[
                GenomicInterval("chr1", 200, 299, Strand.POS),
            ],
        )
        assert r is not None
        assert r.splice_type == int(SpliceType.SPLICED_ANNOT)

    def test_intergenic_resolves_with_no_candidates(self, mini_index):
        """Fragment in intergenic region -> resolves with empty t_inds.

        Zero-candidate fragments are not dropped at the resolver boundary; they
        flow through with empty ``t_inds`` so calibration can deposit them as
        INTERGENIC.
        """
        r = _resolve(mini_index, [_exon("chr1", 1500, 1600)])
        assert r is not None
        assert len(r.t_inds) == 0

    def test_unique_gene_property(self, mini_index):
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        assert r.is_same_strand is True

    def test_num_hits_default(self, mini_index):
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        assert r.num_hits == 1

    def test_num_hits_mutable(self, mini_index):
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        r.num_hits = 5
        assert r.num_hits == 5

    def test_genomic_footprint(self, mini_index):
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        assert r.genomic_footprint == 60  # 180 - 120

    def test_genomic_start(self, mini_index):
        r = _resolve(mini_index, [_exon("chr1", 120, 180)])
        assert r.genomic_start == 120
