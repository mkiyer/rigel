"""Regression tests for Python P1 safety and NaN hardening items.

Covers:
  1. ``rigel rrna -o`` refuses to overwrite existing non-empty files or foreign Rigel products.
  2. ``rigel index -o`` refuses to build into an existing ``rigel quant`` directory (``summary.json``)
     or overwrite an unrelated non-Rigel ``manifest.json``.
  3. ``calibration.fl._shown`` / ``_stands`` never emit ``NaN`` or ``RuntimeWarning`` when
     ``chance @ law == 0`` or ``chance @ other == 0``.
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pysam
import pytest

from rigel.calibration.fl import _shown, _stands
from rigel.index import MANIFEST_JSON, TranscriptIndex
from rigel.outputs import OutputConflictError
from rigel.rrna import annotate


def _minimal_fasta_gtf(tmp_path: Path) -> tuple[Path, Path]:
    fa = tmp_path / "genome.fa"
    fa.write_text(">chr1\n" + "ACGT" * 500 + "\n")
    pysam.faidx(str(fa))
    gtf = tmp_path / "ann.gtf"
    gtf.write_text('chr1\tsrc\texon\t101\t400\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n')
    return fa, gtf


def test_rrna_refuses_existing_nonempty_file_and_foreign_products(tmp_path: Path):
    """rigel rrna -o must not silently clobber an existing non-empty file or a foreign Rigel product."""
    fa, gtf = _minimal_fasta_gtf(tmp_path)

    victim = tmp_path / "precious.txt"
    victim.write_text("DO NOT OVERWRITE\n")
    with pytest.raises((OutputConflictError, ValueError, OSError)):
        annotate(fa, gtf, victim)
    assert victim.read_text() == "DO NOT OVERWRITE\n"

    # Foreign quant directory product (even if 0 bytes, summary.json in a locked run is refused)
    qdir = tmp_path / "quant_run"
    qdir.mkdir()
    (qdir / ".rigel.lock").write_text("")
    summary = qdir / "summary.json"
    summary.write_text('{"schema_version": 13}\n')
    with pytest.raises((OutputConflictError, ValueError, OSError)):
        annotate(fa, gtf, summary)
    assert summary.read_text() == '{"schema_version": 13}\n'

    # Foreign index manifest
    idir = tmp_path / "idx_dir"
    idir.mkdir()
    manifest = idir / MANIFEST_JSON
    manifest.write_text('{"format_version": 15}\n')
    with pytest.raises((OutputConflictError, ValueError, OSError)):
        annotate(fa, gtf, manifest)
    assert manifest.read_text() == '{"format_version": 15}\n'


def test_index_build_refuses_quant_dir_and_foreign_manifest(tmp_path: Path):
    """TranscriptIndex.build must refuse building into a rigel quant directory or replacing a
    non-Rigel manifest.json, while still allowing rebuilds into an existing Rigel index."""
    fa, gtf = _minimal_fasta_gtf(tmp_path)

    # 1. Existing quant directory (summary.json present)
    qdir = tmp_path / "quant_out"
    qdir.mkdir()
    (qdir / "summary.json").write_text('{"schema_version": 13}\n')
    with pytest.raises((OutputConflictError, ValueError, OSError)):
        TranscriptIndex.build(fa, gtf, qdir, write_tsv=False)
    assert not (qdir / MANIFEST_JSON).exists()
    assert (qdir / "summary.json").read_text() == '{"schema_version": 13}\n'

    # 2. Unrelated non-Rigel manifest.json
    foreign = tmp_path / "web_app"
    foreign.mkdir()
    (foreign / MANIFEST_JSON).write_text('{"name": "unrelated-app", "important": 42}\n')
    with pytest.raises((OutputConflictError, ValueError, OSError)):
        TranscriptIndex.build(fa, gtf, foreign, write_tsv=False)
    assert json.loads((foreign / MANIFEST_JSON).read_text()) == {
        "name": "unrelated-app",
        "important": 42,
    }

    # 3. Legitimate rebuild into an existing Rigel index still succeeds
    idx_dir = tmp_path / "real_index"
    TranscriptIndex.build(fa, gtf, idx_dir, write_tsv=False)
    TranscriptIndex.build(fa, gtf, idx_dir, write_tsv=False)
    assert (idx_dir / MANIFEST_JSON).is_file()


def test_fl_shown_and_stands_guard_disjoint_support_without_nan_or_warning():
    """Disjoint chance vs law/other support returns finite zeros without RuntimeWarning or NaN."""
    law = np.zeros(20, dtype=np.float64)
    other = np.zeros(20, dtype=np.float64)
    chance = np.zeros(20, dtype=np.float64)
    law[5] = 1.0
    other[10] = 1.0
    chance[10] = 1.0  # chance @ law == 0.0, chance @ other == 1.0

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        z1 = _shown(law, other, chance)
        z2 = _shown(other, law, chance)
        s_inf = _stands(np.array([np.inf]), np.array([np.inf]))

    assert np.all(np.isfinite(z1))
    assert np.all(z1 == 0.0)
    assert np.all(np.isfinite(z2))
    assert np.all(z2 == 0.0)
    assert np.isfinite(s_inf) and s_inf == 0.0
