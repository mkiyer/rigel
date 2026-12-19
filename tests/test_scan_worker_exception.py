"""A C++ exception in a scan worker must reach Python and unblock the reader.

The first pair is on a reference deliberately missing from the workers' calibration partition.
Ordinary pairs on the other reference follow, one batch each, outnumbering the input queue.
Run in a child process so an exception escaping a thread can't abort pytest.
"""

from __future__ import annotations

import subprocess
import sys
import textwrap

import pytest
from _bam_builder import R1_FWD, R2_REV, record, write_bam
from _index_builder import build_index


@pytest.mark.parametrize("n_workers", [1, 4])
def test_worker_exception_propagates_to_python(tmp_path, n_workers):
    refs = {"chr1": 100_000, "chr2": 100_000}
    gtf = (
        'chr1\ttest\texon\t101\t300\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
        'chr2\ttest\texon\t101\t300\t.\t+\t.\tgene_id "g2"; transcript_id "t2";\n'
    )
    index = build_index(tmp_path, gtf, refs)
    reads = []
    for i in range(65):
        ref = int(i == 0)
        reads.extend(
            [
                record(f"pair{i:03d}", R1_FWD, 1000, "100M", 1100, ref=ref),
                record(f"pair{i:03d}", R2_REV, 1100, "100M", 1000, ref=ref),
            ]
        )
    bam_path = write_bam(tmp_path / "pairs.bam", reads, refs)
    script = textwrap.dedent(f"""
        import numpy as np
        from rigel._bam_impl import BamScanner
        from rigel.index import TranscriptIndex

        index = TranscriptIndex.load({str(index.index_dir)!r})
        scanner = BamScanner(index.resolver, "auto", True, True, 1000, 0)
        scanner.set_regions(
            np.array([0, 100000], dtype=np.int64),
            np.array([0, 2], dtype=np.int64),
            1, np.array([2], dtype=np.uint8), 1000
        )
        scanner.set_sj(np.zeros(3, dtype=np.int64), np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int8))
        scanner.scan({str(bam_path)!r}, lambda chunk: None, chunk_size=10, n_workers={n_workers},
                     n_decomp_threads=0, qname_batch_size=1)
    """)
    proc = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, timeout=60
    )
    assert proc.returncode == 1, proc.stderr
    assert "IndexError: accumulator set: ref_id 1 of 1" in proc.stderr, proc.stderr
