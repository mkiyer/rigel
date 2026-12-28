"""Unit and end-to-end tests for ``FragIdIndex`` (the compact ``frag_id -> row`` index in ``AnnotationPass``)."""

from __future__ import annotations

import numpy as np
import pysam
import pytest

from _two_genes import three_pairs, two_gene_index
from rigel._bam_impl.testing import frag_id_index_lookup
from rigel.annotate import (
    AF_ANNOTATED,
    AF_GDNA_EM,
    AF_GDNA_INTERGENIC,
    AF_NASCENT,
    AnnotationTable,
    write_annotated_bam,
)
from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.native import BamAnnotationWriter
from rigel.pipeline import run_pipeline

INT64_MIN = -(1 << 63)
INT64_MAX = (1 << 63) - 1


def _ref_lookup(frag_ids: np.ndarray, queries: np.ndarray) -> np.ndarray:
    """Exact ``unordered_map`` reference with last-wins semantics for duplicate ``frag_id``s."""
    mapping = {int(fid): row for row, fid in enumerate(frag_ids.tolist())}
    return np.array([mapping.get(int(q), -1) for q in queries.tolist()], dtype=np.int64)


class TestFragIdIndexLookup:
    """Direct tests of ``FragIdIndex`` mode selection and lookup parity across dense32, dense64, sparse, and empty."""

    def test_empty_table(self):
        frag_ids = np.empty(0, dtype=np.int64)
        queries = np.array([INT64_MIN, -1, 0, 1, 42, INT64_MAX], dtype=np.int64)
        mode, rows = frag_id_index_lookup(frag_ids, queries)
        assert mode == "empty"
        np.testing.assert_array_equal(rows, np.full(len(queries), -1, dtype=np.int64))

        mode_empty_q, rows_empty_q = frag_id_index_lookup(frag_ids, np.empty(0, dtype=np.int64))
        assert mode_empty_q == "empty"
        assert rows_empty_q.shape == (0,)

    def test_dense_sequential(self):
        n = 500
        frag_ids = np.arange(n, dtype=np.int64)
        queries = np.array(
            [INT64_MIN, -100, -1, 0, 1, 250, n - 1, n, n + 10, INT64_MAX], dtype=np.int64
        )
        mode, rows = frag_id_index_lookup(frag_ids, queries)
        assert mode == "dense32"
        np.testing.assert_array_equal(rows, _ref_lookup(frag_ids, queries))

    def test_dense_with_gaps_and_out_of_order(self):
        frag_ids = np.array([15, 0, 42, 7, 3, 100, 22], dtype=np.int64)
        queries = np.array([-5, -1, 0, 1, 3, 7, 14, 15, 22, 42, 99, 100, 101, 1000], dtype=np.int64)
        mode, rows = frag_id_index_lookup(frag_ids, queries)
        assert mode == "dense32"
        np.testing.assert_array_equal(rows, _ref_lookup(frag_ids, queries))

    def test_dense_duplicates_last_wins(self):
        frag_ids = np.array([3, 1, 3, 0, 2, 1, 3, 0], dtype=np.int64)
        queries = np.array([-1, 0, 1, 2, 3, 4], dtype=np.int64)
        mode, rows = frag_id_index_lookup(frag_ids, queries)
        assert mode == "dense32"
        np.testing.assert_array_equal(rows, _ref_lookup(frag_ids, queries))
        assert rows.tolist() == [-1, 7, 5, 4, 6, -1]

    def test_dense64_mode_parity(self):
        frag_ids = np.array([8, 0, 3, 8, 2, 3, 12], dtype=np.int64)
        queries = np.array([INT64_MIN, -1, 0, 1, 2, 3, 8, 12, 13, INT64_MAX], dtype=np.int64)
        mode_32, rows_32 = frag_id_index_lookup(frag_ids, queries, max_dense32_rows=len(frag_ids))
        mode_64, rows_64 = frag_id_index_lookup(
            frag_ids, queries, max_dense32_rows=len(frag_ids) - 1
        )
        expected = _ref_lookup(frag_ids, queries)
        assert mode_32 == "dense32"
        assert mode_64 == "dense64"
        np.testing.assert_array_equal(rows_32, expected)
        np.testing.assert_array_equal(rows_64, expected)

    def test_sparse_huge_frag_ids(self):
        frag_ids = np.array([10**12, 0, 10**12 + 5, INT64_MAX], dtype=np.int64)
        queries = np.array(
            [
                INT64_MIN,
                -1,
                0,
                1,
                10**12 - 1,
                10**12,
                10**12 + 1,
                10**12 + 5,
                INT64_MAX - 1,
                INT64_MAX,
            ],
            dtype=np.int64,
        )
        mode, rows = frag_id_index_lookup(frag_ids, queries)
        assert mode == "sparse"
        np.testing.assert_array_equal(rows, _ref_lookup(frag_ids, queries))

    def test_negative_frag_ids(self):
        frag_ids = np.array([-1, -100, 0, 5, INT64_MIN], dtype=np.int64)
        queries = np.array(
            [INT64_MIN, INT64_MIN + 1, -101, -100, -99, -2, -1, 0, 1, 5, 6, INT64_MAX],
            dtype=np.int64,
        )
        mode, rows = frag_id_index_lookup(frag_ids, queries)
        assert mode == "sparse"
        np.testing.assert_array_equal(rows, _ref_lookup(frag_ids, queries))

    def test_trailing_negative_forces_sparse(self):
        frag_ids = np.array([0, 1, 2, 3, -1], dtype=np.int64)
        queries = np.array([-2, -1, 0, 1, 2, 3, 4], dtype=np.int64)
        mode, rows = frag_id_index_lookup(frag_ids, queries)
        assert mode == "sparse"
        np.testing.assert_array_equal(rows, _ref_lookup(frag_ids, queries))

    def test_sparse_duplicates_last_wins(self):
        frag_ids = np.array(
            [
                10**12,
                -5,
                10**12,
                0,
                -5,
                -5,
                10**12 + 9,
                0,
                INT64_MAX,
                INT64_MAX,
                INT64_MIN,
                INT64_MIN,
            ],
            dtype=np.int64,
        )
        queries = np.array(
            [INT64_MIN, -6, -5, -4, 0, 1, 10**12, 10**12 + 9, INT64_MAX - 1, INT64_MAX],
            dtype=np.int64,
        )
        mode, rows = frag_id_index_lookup(frag_ids, queries)
        assert mode == "sparse"
        np.testing.assert_array_equal(rows, _ref_lookup(frag_ids, queries))

    @pytest.mark.parametrize("n", [1, 2, 10, 250])
    def test_dense_to_sparse_threshold_boundary(self, n: int):
        """Exact transition at ``max_fid == 4 * n + 1024`` (dense32) vs ``4 * n + 1025`` (sparse)."""
        threshold = 4 * n + 1024
        base = np.arange(n, dtype=np.int64)

        at_boundary = base.copy()
        at_boundary[-1] = threshold
        past_boundary = base.copy()
        past_boundary[-1] = threshold + 1

        queries = np.array(
            [-1, 0, n - 1, threshold - 1, threshold, threshold + 1, threshold + 2], dtype=np.int64
        )

        mode_dense, rows_dense = frag_id_index_lookup(at_boundary, queries)
        assert mode_dense == "dense32"
        np.testing.assert_array_equal(rows_dense, _ref_lookup(at_boundary, queries))

        mode_sparse, rows_sparse = frag_id_index_lookup(past_boundary, queries)
        assert mode_sparse == "sparse"
        np.testing.assert_array_equal(rows_sparse, _ref_lookup(past_boundary, queries))

    def test_negative_max_dense32_rows_refused(self):
        frag_ids = np.array([0, 1, 2], dtype=np.int64)
        queries = np.array([0, 1], dtype=np.int64)
        with pytest.raises(ValueError, match="non-negative"):
            frag_id_index_lookup(frag_ids, queries, max_dense32_rows=-1)
        mode, rows = frag_id_index_lookup(frag_ids, queries, max_dense32_rows=0)
        assert mode == "dense64"
        np.testing.assert_array_equal(rows, np.array([0, 1], dtype=np.int64))

    def test_randomized_parity_against_dict(self):
        rng = np.random.default_rng(20261202)
        for _ in range(30):
            n = int(rng.integers(0, 200))
            kind = int(rng.integers(0, 4))
            if n == 0:
                frag_ids = np.empty(0, dtype=np.int64)
            elif kind == 0:
                # Dense with duplicates and gaps
                frag_ids = rng.integers(0, max(1, 2 * n), size=n, dtype=np.int64)
            elif kind == 1:
                # Sparse positive with duplicates
                pool = rng.integers(0, 10**12, size=max(1, n // 2), dtype=np.int64)
                frag_ids = rng.choice(pool, size=n, replace=True).astype(np.int64)
            elif kind == 2:
                # Mixed negative and positive with duplicates
                pool = rng.integers(-1000, 1000, size=max(1, n // 2), dtype=np.int64)
                frag_ids = rng.choice(pool, size=n, replace=True).astype(np.int64)
            else:
                # Extreme 64-bit values
                extremes = np.array(
                    [INT64_MIN, INT64_MIN + 1, -1, 0, 1, INT64_MAX - 1, INT64_MAX], dtype=np.int64
                )
                frag_ids = rng.choice(extremes, size=n, replace=True).astype(np.int64)

            extra_q = np.array([INT64_MIN, -1, 0, 1, 10**12, INT64_MAX], dtype=np.int64)
            queries = (
                np.concatenate([frag_ids, frag_ids[frag_ids < INT64_MAX] + 1, extra_q])
                if n > 0
                else extra_q
            )
            _, rows = frag_id_index_lookup(frag_ids, queries)
            np.testing.assert_array_equal(rows, _ref_lookup(frag_ids, queries))


class TestAnnotationWriterWithFragIdIndex:
    """End-to-end ``BamAnnotationWriter`` and ``write_annotated_bam`` checks across dense, duplicate, empty,
    and sparse/negative annotation tables."""

    @staticmethod
    def _read_pair_tags(bam_path) -> dict[str, list[dict]]:
        by_qname: dict[str, list[dict]] = {}
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            for rec in bam.fetch(until_eof=True):
                by_qname.setdefault(rec.query_name, []).append(
                    {
                        "ZT": rec.get_tag("ZT"),
                        "ZG": rec.get_tag("ZG"),
                        "ZF": rec.get_tag("ZF"),
                        "ZW": round(rec.get_tag("ZW"), 4),
                        "ZL": rec.get_tag("ZL"),
                        "ZI": rec.get_tag("ZI"),
                    }
                )
        return by_qname

    @staticmethod
    def _write_with_arrays(
        index, in_bam, out_bam, frag_ids, best_tid, best_gid, tx_flags, posterior, locus_id
    ):
        n = len(frag_ids)
        writer = BamAnnotationWriter(index.resolver, "XS", True, True, 1000, 0)
        return writer.write(
            str(in_bam),
            str(out_bam),
            np.asarray(frag_ids, dtype=np.int64),
            np.asarray(best_tid, dtype=np.int32),
            np.asarray(best_gid, dtype=np.int32),
            np.asarray(tx_flags, dtype=np.uint8),
            np.asarray(posterior, dtype=np.float32),
            np.zeros(n, dtype=np.int8),
            np.ones(n, dtype=np.int32),
            np.asarray(locus_id, dtype=np.int32),
            np.zeros(n, dtype=np.int32),
            list(index.t_df["t_id"].values),
            list(index.g_df["g_id"].values),
            list(index.g_df["g_id"].values),
        )

    def test_reannotation_replaces_all_owned_tags_and_preserves_other_fields(self, tmp_path):
        from array import array

        index = two_gene_index(tmp_path)
        src = tmp_path / "source.bam"
        three_pairs(src, offset=0)
        owned = "ZT ZG ZR ZI ZJ ZF ZW ZC ZH ZN ZS ZL".split()
        prior = tmp_path / "previous.bam"
        clean = tmp_path / "clean.bam"
        with (
            pysam.AlignmentFile(str(src), "rb") as inp,
            pysam.AlignmentFile(str(prior), "wb", template=inp) as stale,
            pysam.AlignmentFile(str(clean), "wb", template=inp) as plain,
        ):
            for rec in inp.fetch(until_eof=True):
                rec.set_tag("ZZ", "ZS:Z:text")
                rec.set_tag("XA", array("i", [0, -1, 4096]))
                rec.set_tag("AZ", 27)
                plain.write(rec)
                rec.set_tag("AZ", None)
                for key in owned:
                    if key == "ZF":
                        rec.set_tag("AZ", 27)
                    rec.set_tag(key, "stale", replace=False)
                    rec.set_tag(key, 7, replace=False)
                stale.write(rec)

        def annotate(source, filename):
            dest = tmp_path / filename
            result = self._write_with_arrays(
                index,
                source,
                dest,
                [0, 1],
                [0, 0],
                [0, 0],
                [AF_ANNOTATED, AF_NASCENT],
                [0.83, 0.46],
                [0, 0],
            )
            with pysam.AlignmentFile(str(dest), "rb") as bam:
                rows = list(bam.fetch(until_eof=True))
            assert len(rows) == result["n_records_written"] == 6
            for row in rows:
                names = [name for name, _ in row.get_tags()]
                assert all(names.count(key) == 1 for key in owned)
                assert row.get_tag("ZZ") == "ZS:Z:text"
                assert list(row.get_tag("XA")) == [0, -1, 4096]
                assert row.get_tag("AZ") == 27
            return dest, [row.to_string() for row in rows]

        _, expected = annotate(clean, "expected.bam")
        dest, actual = annotate(prior, "actual.bam")
        assert actual == expected
        assert annotate(dest, "again.bam")[1] == expected

    def test_filtered_records_are_not_moved_ahead_of_their_mates(self, tmp_path):
        index = two_gene_index(tmp_path)
        src = tmp_path / "pairs.bam"
        three_pairs(src, offset=0)
        mixed = tmp_path / "mixed.bam"
        # Keep a serial ID on every record, including a duplicate after
        # each eligible record and a read name with no eligible record.
        serial = 0
        with (
            pysam.AlignmentFile(str(src), "rb") as inp,
            pysam.AlignmentFile(str(mixed), "wb", template=inp) as out,
        ):
            for rec in inp.fetch(until_eof=True):
                for duplicate in (False, True):
                    rec.is_duplicate = duplicate
                    rec.set_tag("XI", serial)
                    out.write(rec)
                    serial += 1
                if rec.query_name == "pair1" and rec.is_read2:
                    rec.query_name = "only_duplicates"
                    rec.set_tag("XI", serial)
                    out.write(rec)
                    serial += 1

        dest = tmp_path / "annotated.bam"
        summary = self._write_with_arrays(index, mixed, dest, [], [], [], [], [], [])
        assert summary["n_read_pairs"] == 4
        assert summary["n_records_written"] == serial
        with pysam.AlignmentFile(str(dest), "rb") as bam:
            rows = list(bam.fetch(until_eof=True))
        assert [r.get_tag("XI") for r in rows] == list(range(serial))
        for r in rows:
            assert r.has_tag("ZT") == (not r.is_duplicate)

    def test_dense_out_of_order_and_duplicate_last_wins(self, tmp_path):
        index = two_gene_index(tmp_path)
        in_bam = tmp_path / "pairs.bam"
        three_pairs(in_bam, offset=0)

        out_bam = tmp_path / "out_dup.bam"
        # frag_id 1 appears twice: row 1 (posterior 0.25, locus 10) is superseded by row 3 (posterior 0.9, locus 77)
        self._write_with_arrays(
            index,
            in_bam,
            out_bam,
            frag_ids=[2, 1, 0, 1],
            best_tid=[0, 0, 0, 0],
            best_gid=[0, 0, 0, 0],
            tx_flags=[AF_NASCENT, AF_GDNA_EM, AF_ANNOTATED, AF_ANNOTATED],
            posterior=[0.8, 0.25, 0.99, 0.9],
            locus_id=[20, 10, 5, 77],
        )
        tags = self._read_pair_tags(out_bam)
        assert set(tags) == {"pair0", "pair1", "pair2"}
        for rec_tags in tags["pair0"]:
            assert rec_tags["ZF"] == AF_ANNOTATED
            assert rec_tags["ZW"] == pytest.approx(0.99, abs=1e-3)
            assert rec_tags["ZL"] == 5
        for rec_tags in tags["pair1"]:
            assert rec_tags["ZF"] == AF_ANNOTATED
            assert rec_tags["ZW"] == pytest.approx(0.9, abs=1e-3)
            assert rec_tags["ZL"] == 77
        for rec_tags in tags["pair2"]:
            assert rec_tags["ZF"] == AF_NASCENT
            assert rec_tags["ZW"] == pytest.approx(0.8, abs=1e-3)
            assert rec_tags["ZL"] == 20

    def test_empty_annotation_table_defaults_to_intergenic(self, tmp_path):
        index = two_gene_index(tmp_path)
        in_bam = tmp_path / "pairs.bam"
        three_pairs(in_bam, offset=0)

        out_bam = tmp_path / "out_empty.bam"
        summary = self._write_with_arrays(index, in_bam, out_bam, [], [], [], [], [], [])
        assert summary["n_read_pairs"] == 3
        assert summary["n_records_written"] == 6

        tags = self._read_pair_tags(out_bam)
        for qname in ("pair0", "pair1", "pair2"):
            for rec_tags in tags[qname]:
                assert rec_tags["ZT"] == "."
                assert rec_tags["ZG"] == "."
                assert rec_tags["ZF"] == AF_GDNA_INTERGENIC
                assert rec_tags["ZW"] == pytest.approx(1.0)
                assert rec_tags["ZL"] == -1
                assert rec_tags["ZI"] == -1

    @pytest.mark.parametrize(
        "frag_ids",
        [
            [0, 10**12, 2],  # sparse huge id triggers sparse fallback
            [-100, 0, 2],  # negative id triggers sparse fallback
        ],
    )
    def test_sparse_and_negative_tables_stamp_matching_pairs(self, tmp_path, frag_ids):
        index = two_gene_index(tmp_path)
        in_bam = tmp_path / "pairs.bam"
        three_pairs(in_bam, offset=0)

        out_bam = tmp_path / "out_sparse.bam"
        # Rows correspond to frag_ids: pair0 and pair2 annotated, pair1 absent -> intergenic default
        row_for_0 = frag_ids.index(0)
        row_for_2 = frag_ids.index(2)
        posteriors = [0.1, 0.2, 0.3]
        posteriors[row_for_0] = 0.75
        posteriors[row_for_2] = 0.85
        loci = [9, 9, 9]
        loci[row_for_0] = 11
        loci[row_for_2] = 22

        self._write_with_arrays(
            index,
            in_bam,
            out_bam,
            frag_ids=frag_ids,
            best_tid=[0, 0, 0],
            best_gid=[0, 0, 0],
            tx_flags=[AF_ANNOTATED, AF_ANNOTATED, AF_ANNOTATED],
            posterior=posteriors,
            locus_id=loci,
        )
        tags = self._read_pair_tags(out_bam)
        for rec_tags in tags["pair0"]:
            assert rec_tags["ZF"] == AF_ANNOTATED
            assert rec_tags["ZW"] == pytest.approx(0.75, abs=1e-3)
            assert rec_tags["ZL"] == 11
        for rec_tags in tags["pair1"]:
            assert rec_tags["ZF"] == AF_GDNA_INTERGENIC
            assert rec_tags["ZT"] == "."
            assert rec_tags["ZL"] == -1
        for rec_tags in tags["pair2"]:
            assert rec_tags["ZF"] == AF_ANNOTATED
            assert rec_tags["ZW"] == pytest.approx(0.85, abs=1e-3)
            assert rec_tags["ZL"] == 22

    @pytest.mark.parametrize(("budget", "parallel"), [(1, False), (2, False), (3, True), (8, True)])
    def test_write_annotated_bam_pipeline_parity(self, tmp_path, monkeypatch, budget, parallel):
        """Full ``run_pipeline`` + ``write_annotated_bam`` produces identical tags whether fed via the pipeline
        or directly through ``write_annotated_bam`` with an equivalent table."""
        index = two_gene_index(tmp_path)
        in_bam = tmp_path / "pairs.bam"
        three_pairs(in_bam, offset=0)

        from rigel import annotate

        modes = []
        original = annotate._annotate

        def record_mode(*args, **kwargs):
            modes.append(kwargs["parallel_compression"])
            return original(*args, **kwargs)

        monkeypatch.setattr(annotate, "_annotate", record_mode)
        pipe_bam = tmp_path / "pipe_annotated.bam"
        scan_cfg = BamScanConfig(sj_strand_tag="XS", total_threads=1)
        pr = run_pipeline(
            in_bam,
            index,
            config=PipelineConfig(
                em=EMConfig(seed=42, assignment_mode="fractional"),
                scan=scan_cfg,
                annotated_bam_path=pipe_bam,
            ),
        )
        pipe_tags = self._read_pair_tags(pipe_bam)
        assert set(pipe_tags) == {"pair0", "pair1", "pair2"}
        for qname in ("pair0", "pair1", "pair2"):
            for rec_tags in pipe_tags[qname]:
                assert rec_tags["ZT"] == "A"
                assert rec_tags["ZG"] == "A"
                assert rec_tags["ZF"] == AF_ANNOTATED

        # Also exercise write_annotated_bam directly with an AnnotationTable carrying sparse extra row
        tbl = AnnotationTable.create(4)
        tbl.add_batch(
            frag_ids=np.array([2, 0, 1, 10**12], dtype=np.int64),
            best_tids=np.array([0, 0, 0, 0], dtype=np.int32),
            best_gids=np.array([0, 0, 0, 0], dtype=np.int32),
            tx_flags=np.full(4, AF_ANNOTATED, dtype=np.uint8),
            posteriors=np.full(4, 1.0, dtype=np.float32),
            frag_classes=np.zeros(4, dtype=np.int8),
            n_candidates=np.ones(4, dtype=np.int32),
            locus_ids=np.full(4, -1, dtype=np.int32),
        )
        direct_bam = tmp_path / "direct_annotated.bam"
        summary = write_annotated_bam(
            str(in_bam),
            str(direct_bam),
            tbl,
            index,
            stats=pr.stats,
            scan=BamScanConfig(sj_strand_tag="XS", total_threads=budget),
            locus_id_per_transcript=np.full(len(index.t_df), -1, dtype=np.int32),
        )
        assert summary["n_read_pairs"] == pr.stats.n_read_pairs
        assert summary["n_records_written"] == pr.stats.total
        assert modes == [False, parallel]
        assert self._read_pair_tags(direct_bam) == pipe_tags


def _write_with_file_limit(root):
    """Set the limit only in this child, after building an ordinary complete BAM."""
    import resource
    import signal

    from rigel.outputs import publish

    index = two_gene_index(root)
    source, dest = root / "pairs.bam", root / "annotated.bam"
    three_pairs(source, offset=0)
    writer = BamAnnotationWriter(index.resolver, "XS", True, True, 1000, 0)
    empty = [np.empty(0, dtype=t) for t in ("i8", "i4", "i4", "u1", "f4", "i1", "i4", "i4", "i4")]

    def write(path):
        writer.write(str(source), str(path), *empty, [], [], [], parallel_compression=True)

    publish(dest, write)
    complete = dest.read_bytes()
    signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
    _, hard = resource.getrlimit(resource.RLIMIT_FSIZE)
    resource.setrlimit(resource.RLIMIT_FSIZE, (len(complete) - 1, hard))
    with pytest.raises(RuntimeError, match="Failed to (write|close)"):
        publish(dest, write)
    assert dest.read_bytes() == complete


def test_late_compression_error_keeps_previous_bam(tmp_path):
    """A successful last record does not imply the last BGZF block reached disk."""
    import multiprocessing
    import signal

    if not hasattr(signal, "SIGXFSZ"):
        pytest.skip("requires a POSIX file-size limit")
    worker = multiprocessing.get_context("spawn").Process(
        target=_write_with_file_limit, args=(tmp_path,)
    )
    worker.start()
    worker.join(timeout=45)
    if worker.is_alive():
        worker.kill()
        worker.join()
        pytest.fail("threaded BAM output did not stop after disk write failure")
    assert worker.exitcode == 0
