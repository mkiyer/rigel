"""Unit and end-to-end integration tests for ``scripts/build_rrna_gtf.py``.

Covers pure-Python parsing/CIGAR/truncation/deduplication/RepeatMasker helpers plus a full
self-contained ``minimap2`` integration test (zero external data or private paths):
  1. Subunit slicing, nesting detection, canonical subunit class normalization, and manifest naming.
  2. Exact CIGAR projection on ``+`` and ``-`` strands with internal insertions/deletions and tip clips.
  3. End-to-end CLI via ``python -I -S`` (stdlib-only check) for both multi-FASTA and ``--subunits`` modes:
     - ``-``-strand unit with 3-bp terminal SNP clip + 10-bp internal 18S insertion + 5-bp ITS1 deletion
       verified to exact 0-bp on sense (``-``) and antisense (``+``) records;
     - ``-``-strand N-gap assembly truncation recovery;
     - ``-``-strand existing-GTF single-exon rRNA deduplication (5.8S skipped and tracked in manifest);
     - zero false positives on random DNA, 12%-diverged pseudogene, and 30% non-truncated internal fragment;
     - strict ``rigel.gtf.GTFRecord.parse_file(..., parse_mode="strict")`` validation;
     - automatic sibling and explicit ``--manifest`` JSON round-trip ID parity.
"""

from __future__ import annotations

import gzip
import importlib.util
import io
import json
import os
import random
import shutil
import stat
import subprocess
import sys
from pathlib import Path
from unittest.mock import patch

import pytest

from rigel.gtf import GTFRecord

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "build_rrna_gtf.py"
_COMP = str.maketrans("ACGTN", "TGCAN")


def _load_script():
    spec = importlib.util.spec_from_file_location("_test_build_rrna_gtf_mod", SCRIPT)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.modules.pop(spec.name, None)
    return mod


def _revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _mutate_seq(seq: str, frac: float, rng: random.Random) -> str:
    bases = "ACGT"
    arr = list(seq)
    for i, base in enumerate(arr):
        if rng.random() < frac:
            arr[i] = rng.choice([b for b in bases if b != base])
    return "".join(arr)


def _parse_exon_records(gtf_path: Path) -> list[dict]:
    """Parse exon records strictly via Rigel's GTFRecord and return metadata dicts."""
    recs = list(GTFRecord.parse_file(str(gtf_path), parse_mode="strict"))
    assert len(recs) > 0, f"No records parsed from {gtf_path}"
    out = []
    for r in recs:
        if r.feature == "exon":
            bt = r.attrs.get("gene_type") or r.attrs.get("gene_biotype") or ""
            out.append(
                {
                    "chrom": r.seqname,
                    "start1": r.start + 1,
                    "end1": r.end,
                    "strand": r.strand,
                    "biotype": bt,
                    "gene_id": r.attrs.get("gene_id", ""),
                    "transcript_id": r.attrs.get("transcript_id", ""),
                }
            )
    return out


def _parse_exon_set(gtf_path: Path) -> set[tuple[str, int, int, str, str]]:
    return {
        (e["chrom"], e["start1"], e["end1"], e["strand"], e["biotype"])
        for e in _parse_exon_records(gtf_path)
    }


def _verify_manifest_roundtrip(
    manifest_path: Path, supp_gtf: Path, merged_gtf: Path | None = None
) -> dict:
    assert manifest_path.is_file(), f"Missing manifest: {manifest_path}"
    m = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert m["schema_version"] == 1
    supp_exons = _parse_exon_records(supp_gtf)
    emitted = m["emitted_genes"]
    assert len(emitted) == len(supp_exons)
    supp_by_gid = {e["gene_id"]: e for e in supp_exons}
    assert set(m["emitted_gene_ids"]) == set(supp_by_gid.keys())
    for g in emitted:
        e = supp_by_gid[g["gene_id"]]
        assert g["transcript_id"] == e["transcript_id"]
        assert g["biotype"] == e["biotype"]
        assert (g["chrom"], g["start1"], g["end1"], g["strand"]) == (
            e["chrom"],
            e["start1"],
            e["end1"],
            e["strand"],
        )
        assert g["subunit_class"]
    if merged_gtf is not None:
        merged_gids = {e["gene_id"] for e in _parse_exon_records(merged_gtf)}
        for gid in m["all_gene_ids"]:
            assert gid in merged_gids
    return m


def test_subunits_nesting_and_class_normalization():
    mod = _load_script()
    rng = random.Random(7)
    s45 = "".join(rng.choices("ACGT", k=1000))
    models = mod.parse_subunits_spec(
        "RNA45S=1-1000,RNA18S=101-300,RNA5-8S=451-500,RNA28S=601-950", s45
    )
    assert len(models["RNA45S"]) == 1000
    assert models["RNA18S"] == s45[100:300]
    top, nested = mod.detect_nesting(models)
    assert list(top.keys()) == ["RNA45S"]
    assert nested["RNA45S"] == [("RNA28S", 600, 950), ("RNA18S", 100, 300), ("RNA5-8S", 450, 500)]
    assert mod.canonical_subunit_class("RNA45S") == "45S"
    assert mod.canonical_subunit_class("RNA5-8S") == "5.8S"
    assert mod.canonical_subunit_class("RNA45S", is_antisense=True) == "45S_antisense"
    assert mod.default_manifest_path(Path("/tmp/out.gtf.gz")) == Path("/tmp/out.manifest.json")
    assert mod.default_manifest_path(Path("/tmp/out.gtf")) == Path("/tmp/out.manifest.json")
    with pytest.raises(ValueError, match="out of bounds"):
        mod.parse_subunits_spec("RNA18S=900-1100", s45)


def test_cigar_projection_and_truncation_on_both_strands():
    mod = _load_script()
    # Model length 1000; aligned [10, 990) on '+' with 5bp insertion at model pos 200 and 3bp deletion at 500
    hit_pos = mod.Hit(
        model="RNA45S",
        model_len=1000,
        chrom="chr1",
        chrom_len=5000,
        start0=1000,
        end0=1982,
        strand="+",
        m_start0=10,
        m_end0=990,
        matches=970,
        block_len=985,
        cigar="190=5I300=3D487=",
    )
    # Subunit [100, 300) contains the 5bp insertion -> length 205, starting at 1000 + (100 - 10) = 1090
    proj = mod.project_model_interval_via_cigar(hit_pos, 100, 300)
    assert proj == mod.ProjectedInterval(1090, 1295, 100, 300, 200)
    # Subunit [600, 700) is downstream of +5I and -3D -> net shift +2
    assert mod.project_model_interval_via_cigar(hit_pos, 600, 700) == mod.ProjectedInterval(
        1592, 1692, 600, 700, 100
    )

    # Tip extension updates start0/end0 without mutating aln_start0/aln_end0 used by CIGAR projection
    cseq = "A" * 5000
    assert mod._check_truncation_and_trim_tips(hit_pos, cseq, min_cov=0.80, min_trunc_cov=0.50)
    assert (hit_pos.start0, hit_pos.end0) == (990, 1992)
    assert (hit_pos.aln_start0, hit_pos.aln_end0) == (1000, 1982)
    assert mod.project_model_interval_via_cigar(hit_pos, 100, 300) == mod.ProjectedInterval(
        1090, 1295, 100, 300, 200
    )

    # Internal non-truncated 60% fragment is rejected; N-gap-abutting 60% fragment is retained
    hit_part = mod.Hit(
        model="RNA45S",
        model_len=1000,
        chrom="chr1",
        chrom_len=5000,
        start0=1000,
        end0=1600,
        strand="+",
        m_start0=0,
        m_end0=600,
        matches=600,
        block_len=600,
        cigar="600=",
    )
    assert not mod._check_truncation_and_trim_tips(hit_part, cseq, min_cov=0.80, min_trunc_cov=0.50)
    ngap_seq = "A" * 1600 + "N" * 50 + "A" * 3350
    assert mod._check_truncation_and_trim_tips(hit_part, ngap_seq, min_cov=0.80, min_trunc_cov=0.50)
    assert hit_part.is_truncated and "3p_N_gap" in hit_part.trunc_reason


def test_rmsk_validation_contig_mapping_and_segment_merge(tmp_path: Path):
    mod = _load_script()
    rmsk = tmp_path / "rmsk.tsv"
    rmsk.write_text(
        "sw\tdiv\tdel\tins\tchrom\tstart\tend\tleft\tstrand\trepname\trepclass\trepfam\n"
        "1000\t0.2\t0\t0\tchrUn_GL000220v1\t1001\t2800\t0\t+\tSSU-rRNA_Hsa\trRNA\trRNA\n"
        "1000\t0.3\t0\t0\tchr22_KI270733v1_random\t5001\t7000\t0\tC\tLSU-rRNA_Hsa\trRNA\trRNA\n"
        "1000\t0.3\t0\t0\tchr22_KI270733v1_random\t7040\t9500\t0\tC\tLSU-rRNA_Hsa\trRNA\trRNA\n",
        encoding="utf-8",
    )
    emitted = [
        {
            "model": "RNA18S",
            "gene_name": "RNA18S_U1",
            "chrom": "GL000220.1",
            "strand": "+",
            "start0": 1000,
            "end0": 2800,
        },
        {
            "model": "RNA28S",
            "gene_name": "RNA28S_U2",
            "chrom": "KI270733.1",
            "strand": "-",
            "start0": 5000,
            "end0": 9500,
        },
    ]
    res = mod.validate_against_rmsk(rmsk, emitted, {"GL000220.1", "KI270733.1"})
    assert res["18S_vs_SSU"]["n_matched_rmsk"] == 1
    assert res["18S_vs_SSU"]["matches"][0]["jaccard"] == 1.0
    assert res["28S_vs_LSU"]["n_matched_rmsk"] == 1
    assert res["28S_vs_LSU"]["matches"][0]["rmsk_segs"] == 2
    assert res["28S_vs_LSU"]["matches"][0]["jaccard"] == 1.0


def _write_stub_minimap2(path: Path, paf_lines: list[str]) -> Path:
    """Hermetic minimap2 stand-in draining tiled stdin and emitting exact PAF alignments when minimap2 is absent."""
    body = (
        f"#!{sys.executable}\n"
        "import sys\n"
        "sys.stdin.buffer.read()\n"
        f"for ln in {paf_lines!r}:\n"
        "    sys.stdout.write(ln + '\\n')\n"
    )
    path.write_text(body, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


def test_synthetic_minus_strand_trunc_negatives_and_dedup(tmp_path: Path):
    """End-to-end stdlib-only (python -I -S) integration test using real minimap2 when available on PATH
    (or a hermetic PAF stub otherwise so CI never skips) on a self-contained synthetic 13.4-kb rRNA precursor."""
    rng = random.Random(20261214)

    def rand_dna(n: int) -> str:
        return "".join(rng.choices("ACGT", k=n))

    # Build a synthetic 13,376-bp canonical rRNA precursor with exact nested subunit intervals
    s45 = rand_dna(13376)
    idx18, l18 = 3657, 1869
    idx58, l58 = 6596, 157
    idx28, l28 = 7920, 5051
    s18 = s45[idx18 : idx18 + l18]
    s58 = s45[idx58 : idx58 + l58]
    s28 = s45[idx28 : idx28 + l28]

    rrna_multi_fa = tmp_path / "rrna_multi.fa"
    rrna_multi_fa.write_text(
        f">RNA45S\n{s45}\n>RNA18S\n{s18}\n>RNA5-8S\n{s58}\n>RNA28S\n{s28}\n",
        encoding="utf-8",
    )
    rrna_single_fa = tmp_path / "rrna_single.fa"
    rrna_single_fa.write_text(f">SYN_45S\n{s45}\n", encoding="utf-8")

    # Modified 45S copy: 3-bp 5' tip SNP mismatch + 10-bp internal 18S insertion + 5-bp ITS1 deletion
    ins10 = "ACGTTGCATG"
    mod45 = (
        _mutate_seq(s45[:3], 1.0, rng)
        + s45[3 : idx18 + 1]
        + ins10
        + s45[idx18 + 1 : 6000]
        + s45[6005:]
    )
    mod_l45 = len(mod45)
    m18_s, m18_e = idx18, idx18 + l18 + 10
    m58_s, m58_e = idx58 + 5, idx58 + 5 + l58
    m28_s, m28_e = idx28 + 5, idx28 + 5 + l28

    flank = 5000
    ctg_minus = rand_dna(flank) + _revcomp(mod45) + rand_dna(flank)

    def rc_coords(a: int, b: int) -> tuple[int, int]:
        return flank + (mod_l45 - b) + 1, flank + (mod_l45 - a)

    exp_minus_45 = rc_coords(0, mod_l45)
    exp_minus_18 = rc_coords(m18_s, m18_e)
    exp_minus_58 = rc_coords(m58_s, m58_e)
    exp_minus_28 = rc_coords(m28_s, m28_e)

    # '-' strand N-gap truncated 45S (74% coverage abutting 500 N bases)
    ctg_minus_ngap = rand_dna(3000) + _revcomp(s45[3500:]) + ("N" * 500) + rand_dna(3000)
    # Negative controls: 12%-diverged pseudogene, non-truncated 30% internal fragment, random DNA
    ctg_neg = (
        rand_dna(4000)
        + _mutate_seq(s45, 0.12, rng)
        + rand_dna(4000)
        + s45[3500:7500]
        + rand_dna(4000)
    )
    ctg_rand = rand_dna(30000)

    gfa = tmp_path / "synth.fa"
    gfa.write_text(
        f">ctg_minus\n{ctg_minus}\n"
        f">ctg_minus_ngap\n{ctg_minus_ngap}\n"
        f">ctg_neg\n{ctg_neg}\n"
        f">ctg_rand\n{ctg_rand}\n",
        encoding="utf-8",
    )
    ugtf = tmp_path / "existing.gtf"
    s58_1, e58_1 = exp_minus_58
    ugtf.write_text(
        f'ctg_minus\tUSER\tgene\t{s58_1}\t{e58_1}\t.\t-\t.\tgene_id "USER_58S"; gene_type "rRNA"; gene_name "RNA5-8S";\n'
        f'ctg_minus\tUSER\ttranscript\t{s58_1}\t{e58_1}\t.\t-\t.\tgene_id "USER_58S"; transcript_id "USER_TX_58S"; gene_type "rRNA"; gene_name "RNA5-8S";\n'
        f'ctg_minus\tUSER\texon\t{s58_1}\t{e58_1}\t.\t-\t.\tgene_id "USER_58S"; transcript_id "USER_TX_58S"; gene_type "rRNA"; gene_name "RNA5-8S"; exon_number 1;\n',
        encoding="utf-8",
    )

    out_gtf = tmp_path / "merged.gtf"
    supp_gtf = tmp_path / "supp.gtf"
    rep_json = tmp_path / "report.json"

    mm2 = shutil.which("minimap2")
    if mm2 is None:
        stub_paf = [
            f"ctg_minus|0\t{len(ctg_minus)}\t{flank}\t{flank + mod_l45 - 3}\t-\tRNA45S\t13376\t3\t13376\t13368\t13383\t60\tcg:Z:3655M10I2342M5D7371M",
            f"ctg_minus_ngap|0\t{len(ctg_minus_ngap)}\t3000\t{3000 + 13376 - 3500}\t-\tRNA45S\t13376\t3500\t13376\t9876\t9876\t60\tcg:Z:9876M",
            f"ctg_neg|0\t{len(ctg_neg)}\t4000\t{4000 + 13376}\t+\tRNA45S\t13376\t0\t13376\t11770\t13376\t60\tcg:Z:13376M",
            f"ctg_neg|0\t{len(ctg_neg)}\t{8000 + 13376}\t{8000 + 13376 + 4000}\t+\tRNA45S\t13376\t3500\t7500\t4000\t4000\t60\tcg:Z:4000M",
        ]
        mm2 = str(_write_stub_minimap2(tmp_path / "stub_minimap2.py", stub_paf))

    cmd = [
        sys.executable,
        "-I",
        "-S",
        str(SCRIPT),
        "--genome",
        str(gfa),
        "--rrna-fasta",
        str(rrna_multi_fa),
        "--gtf",
        str(ugtf),
        "-o",
        str(out_gtf),
        "--supplement-out",
        str(supp_gtf),
        "--report-json",
        str(rep_json),
        "--minimap2",
        mm2,
        "--threads",
        "2",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0, f"Script failed:\n{res.stderr}"

    supp_exons = _parse_exon_set(supp_gtf)
    assert not [e for e in supp_exons if e[0] in ("ctg_neg", "ctg_rand")]

    expected_cm = {
        ("ctg_minus", exp_minus_45[0], exp_minus_45[1], "-", "rRNA"),
        ("ctg_minus", exp_minus_18[0], exp_minus_18[1], "-", "rRNA"),
        ("ctg_minus", exp_minus_28[0], exp_minus_28[1], "-", "rRNA"),
        ("ctg_minus", exp_minus_45[0], exp_minus_45[1], "+", "rRNA_antisense"),
    }
    assert {e for e in supp_exons if e[0] == "ctg_minus"} == expected_cm

    ng_exons = {e for e in supp_exons if e[0] == "ctg_minus_ngap"}
    assert len(ng_exons) == 5
    assert any(e[3] == "+" and e[4] == "rRNA_antisense" for e in ng_exons)
    assert len(_parse_exon_set(out_gtf)) == len(supp_exons) + 1

    # Automatic sibling .manifest.json + explicit --manifest round-trip parity
    m = _verify_manifest_roundtrip(tmp_path / "merged.manifest.json", supp_gtf, out_gtf)
    assert set(m["by_subunit_class"].keys()) == {"45S", "18S", "5.8S", "28S", "45S_antisense"}
    assert "USER_58S" in m["by_subunit_class"]["5.8S"]
    assert len(m["all_unit_bounds"]) == 2

    # Single-FASTA + --subunits mode produces identical exon coordinates & custom manifest path
    out_sub = tmp_path / "sub_merged.gtf"
    supp_sub = tmp_path / "sub_supp.gtf"
    custom_manifest = tmp_path / "custom_dir" / "explicit.manifest.json"
    sub_spec = (
        f"RNA45S=1-{len(s45)},RNA18S={idx18 + 1}-{idx18 + l18},"
        f"RNA5-8S={idx58 + 1}-{idx58 + l58},RNA28S={idx28 + 1}-{idx28 + l28}"
    )
    res2 = subprocess.run(
        [
            sys.executable,
            "-I",
            "-S",
            str(SCRIPT),
            "--genome",
            str(gfa),
            "--rrna-fasta",
            str(rrna_single_fa),
            "--subunits",
            sub_spec,
            "--gtf",
            str(ugtf),
            "-o",
            str(out_sub),
            "--supplement-out",
            str(supp_sub),
            "--manifest",
            str(custom_manifest),
            "--minimap2",
            mm2,
            "--threads",
            "2",
        ],
        capture_output=True,
        text=True,
    )
    assert res2.returncode == 0, f"--subunits run failed:\n{res2.stderr}"
    assert _parse_exon_set(supp_sub) == supp_exons
    _verify_manifest_roundtrip(custom_manifest, supp_sub, out_sub)


def _make_mock_builder_fixtures(tmp_path: Path):
    """Create tiny deterministic FASTA fixtures and a helper invoking builder.main with mocked minimap2."""
    mod = _load_script()
    genome = tmp_path / "tiny.fa"
    models = tmp_path / "models.fa"
    genome.write_text(">unit\n" + "A" * 1000 + "\n", encoding="utf-8")
    models.write_text(">M\n" + "A" * 1000 + "\n", encoding="utf-8")

    def fake_align(*args, **kwargs):
        hit = mod.Hit("M", 1000, "unit", 1000, 0, 1000, "+", 0, 1000, 1000, 1000, "1000M")
        return [hit], {"unit": 1000}, {"unit": "A" * 1000}

    def run_build(gtf_in: Path | None, dest: Path, *extra: str | Path) -> int:
        argv: list[str] = [
            "--genome",
            str(genome),
            "--rrna-fasta",
            str(models),
            "-o",
            str(dest),
            "--minimap2",
            sys.executable,
        ]
        if gtf_in is not None:
            argv.extend(["--gtf", str(gtf_in)])
        argv.extend(str(x) for x in extra)
        with patch.object(mod, "run_tiled_minimap2", fake_align):
            return mod.main(argv)

    return mod, genome, models, run_build


def test_cigar_deletion_projection_and_n_trim_empty_rejection(tmp_path: Path):
    """CIGAR deletions must not inflate aligned subunit coverage; N-emptied intervals must be rejected."""
    mod = _load_script()

    # Exact review reproducer: 40-bp deletion across a 50-bp subunit leaves only 10 aligned bases.
    hit_del_start = mod.Hit("M", 1000, "unit", 1000, 0, 960, "+", 0, 1000, 960, 1000, "450M40D510M")
    assert mod.project_model_interval_via_cigar(hit_del_start, 450, 500) == mod.ProjectedInterval(
        450, 460, 490, 500, 10
    )

    # Same 40-bp deletion on '-' strand projects to [1500, 1510) with aligned_bp == 10.
    hit_del_minus = mod.Hit(
        "M", 1000, "unit", 3000, 1000, 1960, "-", 0, 1000, 960, 1000, "450M40D510M"
    )
    assert mod.project_model_interval_via_cigar(hit_del_minus, 450, 500) == mod.ProjectedInterval(
        1500, 1510, 490, 500, 10
    )

    # Internal deletion inside subunit: bounding model span is 50 bp, but aligned_bp is only 20.
    hit_del_mid = mod.Hit("M", 1000, "unit", 1000, 0, 970, "+", 0, 1000, 970, 1000, "460M30D510M")
    assert mod.project_model_interval_via_cigar(hit_del_mid, 450, 500) == mod.ProjectedInterval(
        450, 470, 450, 500, 20
    )

    # Trailing deletion at subunit end: only leading 10 bp aligned.
    hit_del_end = mod.Hit("M", 1000, "unit", 1000, 0, 960, "+", 0, 1000, 960, 1000, "460M40D500M")
    assert mod.project_model_interval_via_cigar(hit_del_end, 450, 500) == mod.ProjectedInterval(
        450, 460, 450, 460, 10
    )

    # Deletion spanning the entire subunit (with or without an insertion inside the gap) -> None.
    hit_del_full = mod.Hit("M", 1000, "unit", 1000, 0, 930, "+", 0, 1000, 930, 1000, "440M70D490M")
    assert mod.project_model_interval_via_cigar(hit_del_full, 450, 500) is None

    hit_del_ins = mod.Hit(
        "M", 1000, "unit", 1000, 0, 940, "+", 0, 1000, 930, 1010, "440M30D10I40D480M"
    )
    assert mod.project_model_interval_via_cigar(hit_del_ins, 450, 500) is None

    # Internal insertion + deletion: genomic length is 25 (5M+5I+15M), aligned target support is 20.
    hit_ins_del = mod.Hit("M", 1000, "unit", 1000, 0, 975, "+", 0, 1000, 970, 1005, "455M5I30D510M")
    assert mod.project_model_interval_via_cigar(hit_ins_del, 450, 500) == mod.ProjectedInterval(
        450, 475, 450, 500, 20
    )

    # Top-level hit emptied by N-trimming must be rejected.
    hit_all_n = mod.Hit("M", 100, "unit", 200, 20, 120, "+", 0, 100, 100, 100, "100M")
    assert not mod._check_truncation_and_trim_tips(
        hit_all_n, "N" * 200, min_cov=0.80, min_trunc_cov=0.50
    )

    # End-to-end: deleted subunit (cov=0.20) AND N-emptied subunit are both skipped, while intact
    # subunit is emitted and output passes strict GTF parsing.
    rng = random.Random(99)
    s_parent = "".join(rng.choices("ACGT", k=1000))
    genome = tmp_path / "del_genome.fa"
    models = tmp_path / "del_models.fa"
    # Replace genomic region corresponding to [600, 650) (shifted by -40D -> [560, 610)) with N's.
    chrom_seq = "A" * 560 + "N" * 50 + "A" * 390
    genome.write_text(f">unit\n{chrom_seq}\n", encoding="utf-8")
    models.write_text(
        f">RNA45S\n{s_parent}\n"
        f">SUB_OK\n{s_parent[100:200]}\n"
        f">SUB_DEL\n{s_parent[450:500]}\n"
        f">SUB_ALLN\n{s_parent[600:650]}\n",
        encoding="utf-8",
    )
    out = tmp_path / "del_out.gtf"

    def fake_del_align(*args, **kwargs):
        hit = mod.Hit("RNA45S", 1000, "unit", 1000, 0, 960, "+", 0, 1000, 960, 1000, "450M40D510M")
        return [hit], {"unit": 1000}, {"unit": chrom_seq}

    with patch.object(mod, "run_tiled_minimap2", fake_del_align):
        rc = mod.main(
            [
                "--genome",
                str(genome),
                "--rrna-fasta",
                str(models),
                "-o",
                str(out),
                "--minimap2",
                sys.executable,
            ]
        )
    assert rc == 0
    exons = _parse_exon_records(out)
    gids = {e["gene_id"] for e in exons}
    assert "RIGEL_DENOVO_RNA45S_U1.1" in gids
    assert "RIGEL_DENOVO_RNA45S_AS_U1.1" in gids
    assert "RIGEL_DENOVO_SUB_OK_U1.1" in gids
    assert "RIGEL_DENOVO_SUB_DEL_U1.1" not in gids
    assert "RIGEL_DENOVO_SUB_ALLN_U1.1" not in gids


def test_merged_gtf_missing_trailing_lf_plain_gz_and_empty(tmp_path: Path):
    """Merging onto plain, gzipped, empty, or already-terminated GTFs must produce strict valid GTF."""
    _, _, _, run_build = _make_mock_builder_fixtures(tmp_path)
    row = (
        'unit\tuser\texon\t1\t100\t.\t+\t.\tgene_id "old"; transcript_id "old"; gene_type "other";'
    )

    # 1. Plain GTF missing final LF
    no_lf = tmp_path / "no_lf.gtf"
    no_lf.write_text(row, encoding="utf-8")
    out_plain = tmp_path / "merged_plain.gtf"
    assert run_build(no_lf, out_plain) == 0
    exons_plain = _parse_exon_records(out_plain)
    assert {e["gene_id"] for e in exons_plain} == {
        "old",
        "RIGEL_DENOVO_M_U1.1",
        "RIGEL_DENOVO_M_AS_U1.1",
    }

    # 2. Gzipped GTF missing final LF -> merged gzipped GTF
    no_lf_gz = tmp_path / "no_lf.gtf.gz"
    with gzip.open(no_lf_gz, "wt", encoding="utf-8") as fh:
        fh.write(row)
    out_gz = tmp_path / "merged.gtf.gz"
    assert run_build(no_lf_gz, out_gz) == 0
    exons_gz = _parse_exon_records(out_gz)
    assert {e["gene_id"] for e in exons_gz} == {
        "old",
        "RIGEL_DENOVO_M_U1.1",
        "RIGEL_DENOVO_M_AS_U1.1",
    }

    # 3. Empty GTF (0 bytes) -> no spurious leading blank line
    empty_gtf = tmp_path / "empty.gtf"
    empty_gtf.write_text("", encoding="utf-8")
    out_empty = tmp_path / "merged_empty.gtf"
    assert run_build(empty_gtf, out_empty) == 0
    assert not out_empty.read_text(encoding="utf-8").startswith("\n")
    assert {e["gene_id"] for e in _parse_exon_records(out_empty)} == {
        "RIGEL_DENOVO_M_U1.1",
        "RIGEL_DENOVO_M_AS_U1.1",
    }

    # 4. Already LF-terminated GTF -> no double newline inserted
    with_lf = tmp_path / "with_lf.gtf"
    with_lf.write_text(row + "\n", encoding="utf-8")
    out_lf = tmp_path / "merged_lf.gtf"
    assert run_build(with_lf, out_lf) == 0
    assert "\n\n" not in out_lf.read_text(encoding="utf-8")
    assert {e["gene_id"] for e in _parse_exon_records(out_lf)} == {
        "old",
        "RIGEL_DENOVO_M_U1.1",
        "RIGEL_DENOVO_M_AS_U1.1",
    }


def test_idempotent_repeated_augmentation_and_antisense_reconciliation(tmp_path: Path):
    """Repeated augmentation and pre-existing sense/antisense GTFs reconcile both strands cleanly."""
    _, _, _, run_build = _make_mock_builder_fixtures(tmp_path)
    row = (
        "unit\tuser\texon\t1\t100\t.\t+\t.\t"
        'gene_id "old"; transcript_id "old"; gene_type "other";\n'
    )
    old = tmp_path / "old.gtf"
    old.write_text(row, encoding="utf-8")

    # Pass 1 -> one.gtf
    one = tmp_path / "one.gtf"
    assert run_build(old, one) == 0
    m1 = json.loads((tmp_path / "one.manifest.json").read_text(encoding="utf-8"))
    assert m1["all_gene_ids"] == ["RIGEL_DENOVO_M_U1.1", "RIGEL_DENOVO_M_AS_U1.1"]

    # Pass 2 on one.gtf -> again.gtf must emit 0 new models and keep BOTH sense + antisense IDs in manifest
    again = tmp_path / "again.gtf"
    supp2 = tmp_path / "supp2.gtf"
    assert run_build(one, again, "--supplement-out", supp2) == 0
    assert again.read_text(encoding="utf-8") == one.read_text(encoding="utf-8")
    assert list(GTFRecord.parse_file(str(supp2), parse_mode="strict")) == []

    m2 = json.loads((tmp_path / "again.manifest.json").read_text(encoding="utf-8"))
    assert m2["emitted_genes"] == []
    assert m2["emitted_gene_ids"] == []
    assert m2["all_gene_ids"] == m1["all_gene_ids"]
    assert m2["by_subunit_class"] == m1["by_subunit_class"]
    existing_by_gid = {g["gene_id"]: g for g in m2["existing_gtf_rrna_genes"]}
    assert existing_by_gid["RIGEL_DENOVO_M_U1.1"]["is_antisense"] is False
    assert existing_by_gid["RIGEL_DENOVO_M_AS_U1.1"]["is_antisense"] is True

    # Pre-existing antisense-only GTF -> emits missing sense, skips & reconciles existing antisense
    as_only = tmp_path / "as_only.gtf"
    as_only.write_text(
        "unit\tuser\texon\t1\t1000\t.\t-\t.\t"
        'gene_id "USER_M_AS"; transcript_id "USER_TX_M_AS"; gene_type "rRNA_antisense"; gene_name "M-AS";\n',
        encoding="utf-8",
    )
    out_as = tmp_path / "out_as_only.gtf"
    assert run_build(as_only, out_as) == 0
    m_as = json.loads((tmp_path / "out_as_only.manifest.json").read_text(encoding="utf-8"))
    assert m_as["emitted_gene_ids"] == ["RIGEL_DENOVO_M_U1.1"]
    assert [g["gene_id"] for g in m_as["existing_gtf_rrna_genes"]] == ["USER_M_AS"]
    assert m_as["existing_gtf_rrna_genes"][0]["is_antisense"] is True
    assert m_as["by_subunit_class"] == {"M": ["RIGEL_DENOVO_M_U1.1"], "M_antisense": ["USER_M_AS"]}
    assert set(m_as["all_gene_ids"]) == {"RIGEL_DENOVO_M_U1.1", "USER_M_AS"}
    assert len(_parse_exon_records(out_as)) == 2

    # Pre-existing sense-only precursor GTF -> skips sense, emits missing antisense, then 2nd pass idempotent
    sense_only = tmp_path / "sense_only.gtf"
    sense_only.write_text(
        "unit\tuser\texon\t1\t1000\t.\t+\t.\t"
        'gene_id "USER_M"; transcript_id "USER_TX_M"; gene_type "rRNA"; gene_name "M";\n',
        encoding="utf-8",
    )
    out_sense = tmp_path / "out_sense_only.gtf"
    assert run_build(sense_only, out_sense) == 0
    m_s = json.loads((tmp_path / "out_sense_only.manifest.json").read_text(encoding="utf-8"))
    assert m_s["emitted_gene_ids"] == ["RIGEL_DENOVO_M_AS_U1.1"]
    assert [g["gene_id"] for g in m_s["existing_gtf_rrna_genes"]] == ["USER_M"]
    assert set(m_s["all_gene_ids"]) == {"USER_M", "RIGEL_DENOVO_M_AS_U1.1"}
    out_sense_2 = tmp_path / "out_sense_only_2.gtf"
    assert run_build(out_sense, out_sense_2) == 0
    assert out_sense_2.read_text(encoding="utf-8") == out_sense.read_text(encoding="utf-8")
    m_s2 = json.loads((tmp_path / "out_sense_only_2.manifest.json").read_text(encoding="utf-8"))
    assert m_s2["emitted_gene_ids"] == []
    assert set(m_s2["all_gene_ids"]) == {"USER_M", "RIGEL_DENOVO_M_AS_U1.1"}


def test_io_alias_collision_and_atomic_staging_preserve_files(tmp_path: Path):
    """Direct, symlink, and hardlink input/output or output/output aliases abort before touching any file."""
    mod, genome, _, run_build = _make_mock_builder_fixtures(tmp_path)
    row = (
        "unit\tuser\texon\t1\t100\t.\t+\t.\t"
        'gene_id "old"; transcript_id "old"; gene_type "other";\n'
    )
    old = tmp_path / "old.gtf"
    old.write_text(row, encoding="utf-8")

    # Pre-existing sentinel outputs that must remain untouched whenever a run fails
    sentinel_out = tmp_path / "sentinel.gtf"
    sentinel_out.write_text("# SENTINEL_OUT\n", encoding="utf-8")
    sentinel_manifest = tmp_path / "sentinel.manifest.json"
    sentinel_manifest.write_text('{"sentinel": true}\n', encoding="utf-8")
    sentinel_report = tmp_path / "sentinel.report.json"
    sentinel_report.write_text('{"sentinel_report": true}\n', encoding="utf-8")

    sym_old = tmp_path / "sym_old.gtf"
    sym_old.symlink_to(old)
    hard_old = tmp_path / "hard_old.gtf"
    os.link(old, hard_old)
    link_dir = tmp_path / "link_dir"
    link_dir.symlink_to(tmp_path)
    sym_out = tmp_path / "sym_sentinel.gtf"
    sym_out.symlink_to(sentinel_out)

    # Default manifest collision: output "foo.gtf" has default manifest "foo.manifest.json"
    manifest_as_input = tmp_path / "default_col.manifest.json"
    manifest_as_input.write_text(row, encoding="utf-8")

    collision_cases = [
        # Direct input/output aliases (including exact review reproducer)
        (old, sentinel_out, ("--supplement-out", old)),
        (old, old, ()),
        (old, sentinel_out, ("--manifest", old)),
        (old, sentinel_out, ("--report-json", genome)),
        (manifest_as_input, tmp_path / "default_col.gtf", ()),
        # Symlink aliases (file and parent directory)
        (old, sentinel_out, ("--supplement-out", sym_old)),
        (old, sym_old, ()),
        (old, sentinel_out, ("--manifest", link_dir / "old.gtf")),
        # Hardlink aliases
        (old, sentinel_out, ("--supplement-out", hard_old)),
        (old, hard_old, ()),
        # Output-vs-output aliases (direct + symlink)
        (old, sentinel_out, ("--supplement-out", sentinel_out)),
        (old, sentinel_out, ("--supplement-out", sym_out)),
        (old, sentinel_out, ("--manifest", sentinel_out)),
        (old, sentinel_out, ("--manifest", sentinel_report, "--report-json", sentinel_report)),
    ]

    for gtf_in, dest, extra in collision_cases:
        with pytest.raises(SystemExit) as exc_info:
            run_build(gtf_in, dest, *extra)
        assert exc_info.value.code != 0
        assert old.read_text(encoding="utf-8") == row
        assert manifest_as_input.read_text(encoding="utf-8") == row
        assert sentinel_out.read_text(encoding="utf-8") == "# SENTINEL_OUT\n"
        assert sentinel_manifest.read_text(encoding="utf-8") == '{"sentinel": true}\n'
        assert sentinel_report.read_text(encoding="utf-8") == '{"sentinel_report": true}\n'

    # Atomic staging rollback: corrupt --validate-rmsk must leave ALL pre-existing outputs untouched
    sentinel_supp = tmp_path / "sentinel_supp.gtf"
    sentinel_supp.write_text("# SENTINEL_SUPP\n", encoding="utf-8")
    bad_rmsk = tmp_path / "bad_rmsk.tsv"
    bad_rmsk.write_text("hdr\nbad\tnot_a_float\t0\t0\tc\t1\t2\t0\t+\tX\tY\tZ\n", encoding="utf-8")
    with pytest.raises(ValueError):
        run_build(
            old,
            sentinel_out,
            "--supplement-out",
            sentinel_supp,
            "--manifest",
            sentinel_manifest,
            "--report-json",
            sentinel_report,
            "--validate-rmsk",
            bad_rmsk,
        )
    assert sentinel_out.read_text(encoding="utf-8") == "# SENTINEL_OUT\n"
    assert sentinel_supp.read_text(encoding="utf-8") == "# SENTINEL_SUPP\n"
    assert sentinel_manifest.read_text(encoding="utf-8") == '{"sentinel": true}\n'
    assert sentinel_report.read_text(encoding="utf-8") == '{"sentinel_report": true}\n'
    assert not list(tmp_path.glob(".*.tmp"))

    # Also verify staging cleanup when writing fails mid-staging
    with patch.object(mod, "_copy_stream_with_lf_guard", side_effect=OSError("simulated io error")):
        with pytest.raises(OSError, match="simulated io error"):
            run_build(
                old,
                sentinel_out,
                "--supplement-out",
                sentinel_supp,
                "--manifest",
                sentinel_manifest,
                "--report-json",
                sentinel_report,
            )
    assert sentinel_out.read_text(encoding="utf-8") == "# SENTINEL_OUT\n"
    assert sentinel_supp.read_text(encoding="utf-8") == "# SENTINEL_SUPP\n"
    assert sentinel_manifest.read_text(encoding="utf-8") == '{"sentinel": true}\n'
    assert sentinel_report.read_text(encoding="utf-8") == '{"sentinel_report": true}\n'
    assert not list(tmp_path.glob(".*.tmp"))


def test_tile_validation_streaming_windows_and_concurrent_stderr(tmp_path: Path):
    """Validate tile parameters, lazy tile streaming, bounded WindowedSeq extraction, and stderr drain."""
    mod = _load_script()
    rng = random.Random(12345)
    seq_multi = "".join(rng.choices("ACGT", k=10001))
    seq_exact = "".join(rng.choices("ACGT", k=4000))
    seq_short = "".join(rng.choices("ACGT", k=500))

    gfa = tmp_path / "tiled.fa"
    lines = [">ctg_multi\n"]
    lines.extend(seq_multi[i : i + 60] + "\n" for i in range(0, len(seq_multi), 60))
    lines.append(">ctg_exact\n")
    lines.extend(seq_exact[i : i + 60] + "\n" for i in range(0, len(seq_exact), 60))
    lines.append(">ctg_short\n")
    lines.append(seq_short + "\n")
    gfa.write_text("".join(lines), encoding="utf-8")

    models_fa = tmp_path / "m.fa"
    models_fa.write_text(">M\n" + seq_multi[3500:4500] + "\n", encoding="utf-8")

    # 1. Invalid tile parameters rejected both in library call and CLI
    for bad_size, bad_ov in ((0, 0), (-100, 0), (1000, -1), (1000, 1000), (1000, 1500)):
        with pytest.raises(ValueError):
            mod.run_tiled_minimap2(gfa, {"M": "ACGT"}, sys.executable, 1, bad_size, bad_ov)
        with pytest.raises(SystemExit) as exc_info:
            mod.main(
                [
                    "--genome",
                    str(gfa),
                    "--rrna-fasta",
                    str(models_fa),
                    "-o",
                    str(tmp_path / "never.gtf"),
                    "--minimap2",
                    sys.executable,
                    "--tile-size",
                    str(bad_size),
                    "--tile-overlap",
                    str(bad_ov),
                ]
            )
        assert exc_info.value.code != 0

    # 2. Lazy sliding-buffer tile streaming + exact tile boundaries + WindowedSeq bounded storage
    recorded_tiles_json = tmp_path / "recorded_tiles.json"
    inspector_stub = tmp_path / "tile_inspector.py"
    inspector_stub.write_text(
        f"#!{sys.executable}\n"
        "import json, sys\n"
        "tiles = []\n"
        "cur = None\n"
        "buf = []\n"
        "for line in sys.stdin:\n"
        "    if line.startswith('>'):\n"
        "        if cur is not None:\n"
        "            tiles.append((cur, ''.join(buf)))\n"
        "        cur = line[1:].strip()\n"
        "        buf = []\n"
        "    else:\n"
        "        buf.append(line.strip())\n"
        "if cur is not None:\n"
        "    tiles.append((cur, ''.join(buf)))\n"
        f"with open({str(recorded_tiles_json)!r}, 'w', encoding='utf-8') as fh:\n"
        "    json.dump([[k, len(v), v[:16], v[-16:]] for k, v in tiles], fh)\n"
        "# Emit a hit at genomic [3500, 4500) on tile ctg_multi|3000 -> tile local [500, 1500)\n"
        "sys.stdout.write('ctg_multi|3000\\t4000\\t500\\t1500\\t+\\tM\\t1000\\t0\\t1000\\t1000\\t1000\\t60\\tcg:Z:1000M\\n')\n",
        encoding="utf-8",
    )
    inspector_stub.chmod(inspector_stub.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    hits, chrom_lengths, chrom_seqs = mod.run_tiled_minimap2(
        gfa,
        {"M": seq_multi[3500:4500]},
        str(inspector_stub),
        threads=1,
        tile_size=4000,
        tile_overlap=1000,
        min_identity=0.95,
        min_seq_cov=0.50,
        window_pad=256,
    )
    assert chrom_lengths == {"ctg_multi": 10001, "ctg_exact": 4000, "ctg_short": 500}
    rec = json.loads(recorded_tiles_json.read_text(encoding="utf-8"))
    # ctg_multi (10001, tile=4000, ov=1000, step=3000): [0,4000), [3000,7000), [6000,10000), [9000,10001)
    # ctg_exact (4000): [0,4000) ONLY (no redundant tail tile)
    # ctg_short (500): [0,500)
    expected_specs = [
        ("ctg_multi|0", seq_multi[0:4000]),
        ("ctg_multi|3000", seq_multi[3000:7000]),
        ("ctg_multi|6000", seq_multi[6000:10000]),
        ("ctg_multi|9000", seq_multi[9000:10001]),
        ("ctg_exact|0", seq_exact),
        ("ctg_short|0", seq_short),
    ]
    assert [(r[0], r[1]) for r in rec] == [(k, len(s)) for k, s in expected_specs]
    for (hdr, _, pfx, sfx), (_, exp_s) in zip(rec, expected_specs):
        assert pfx == exp_s[:16], f"Prefix mismatch on {hdr}"
        assert sfx == exp_s[-16:], f"Suffix mismatch on {hdr}"

    assert len(hits) == 1
    assert (hits[0].start0, hits[0].end0, hits[0].chrom_len) == (3500, 4500, 10001)
    assert set(chrom_seqs.keys()) == {"ctg_multi"}
    wseq = chrom_seqs["ctg_multi"]
    assert isinstance(wseq, mod.WindowedSeq)
    assert len(wseq) == 10001
    # Only the padded hit window [3244, 4756) (~1512 bp) is stored, never the full 10 kb contig.
    stored_bp = sum(len(w[2]) for w in wseq._windows)
    assert stored_bp == 1512
    assert wseq[3500:4500] == seq_multi[3500:4500]
    assert wseq[3244] == seq_multi[3244]
    with pytest.raises(IndexError):
        _ = wseq[0]

    # 3. Concurrent stderr draining (>300 KB written to stderr BEFORE reading >300 KB stdin): must not deadlock
    big_fa = tmp_path / "big_pipe.fa"
    big_fa.write_text(">big\n" + ("ACGT" * 80000) + "\n", encoding="utf-8")  # 320 KB stdin
    noisy_stub = tmp_path / "noisy_stderr.py"
    noisy_stub.write_text(
        f"#!{sys.executable}\n"
        "import sys\n"
        "# Write >300 KB to stderr BEFORE reading stdin to guarantee deadlock if parent does not drain concurrently\n"
        "sys.stderr.buffer.write(b'E' * 320000)\n"
        "sys.stderr.buffer.flush()\n"
        "sys.stdin.buffer.read()\n",
        encoding="utf-8",
    )
    noisy_stub.chmod(noisy_stub.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    hits_n, lens_n, seqs_n = mod.run_tiled_minimap2(
        big_fa, {"M": "ACGT"}, str(noisy_stub), threads=1, tile_size=4096, tile_overlap=0
    )
    assert hits_n == [] and lens_n == {"big": 320000} and seqs_n == {}

    # 4. Early child failure while parent is streaming raises RuntimeError with child's stderr (not BrokenPipeError)
    fail_stub = tmp_path / "fail_early.py"
    fail_stub.write_text(
        f"#!{sys.executable}\n"
        "import sys\n"
        "sys.stderr.write('simulated minimap2 crash\\n')\n"
        "sys.stderr.flush()\n"
        "sys.exit(7)\n",
        encoding="utf-8",
    )
    fail_stub.chmod(fail_stub.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    with pytest.raises(RuntimeError, match="simulated minimap2 crash"):
        mod.run_tiled_minimap2(
            big_fa, {"M": "ACGT"}, str(fail_stub), threads=1, tile_size=4096, tile_overlap=0
        )


@pytest.mark.parametrize("failed_step", [2, 3, 4])
@pytest.mark.parametrize("existing", [False, True])
def test_builder_rolls_back_publication_in_each_directory(
    tmp_path, monkeypatch, failed_step, existing
):
    mod, _, _, run = _make_mock_builder_fixtures(tmp_path)
    products = [
        tmp_path / str(i) / name
        for i, name in enumerate(("supp.gtf", "merged.gtf", "manifest.json", "report.json"))
    ]
    for path in products:
        path.parent.mkdir()
        if existing:
            path.write_text("before " + path.name)
            path.chmod(0o640)
    replace = os.replace
    calls = 0

    def fail_once(src, dst):
        nonlocal calls
        calls += 1
        if calls == failed_step:
            raise OSError("replacement interrupted")
        return replace(src, dst)

    monkeypatch.setattr(os, "replace", fail_once)
    with pytest.raises(OSError, match="replacement interrupted"):
        run(
            None,
            products[1],
            "--supplement-out",
            products[0],
            "--manifest",
            products[2],
            "--report-json",
            products[3],
        )
    for path in products:
        if existing:
            assert path.read_text() == "before " + path.name
            assert stat.S_IMODE(path.stat().st_mode) == 0o640
        assert list(path.parent.iterdir()) == ([path] if existing else [])


def test_builder_preflights_nested_destinations(tmp_path):
    _, _, _, run = _make_mock_builder_fixtures(tmp_path)
    dest = tmp_path / "new.gtf"
    with pytest.raises(SystemExit):
        run(None, dest, "--report-json", dest / "report.json")
    assert not dest.exists()


def test_reader_bounds_sequence_chunks_and_retains_wrapped_records(tmp_path):
    mod = _load_script()
    filename = tmp_path / "unwrapped.fa.gz"
    sequence = b"ATGC" * 100_000
    with gzip.open(filename, "wb") as stream:
        stream.write(b">A\n" + sequence + b"\n>B\nTGC\nGTA")
    with mod._open_in_bin(filename) as stream:
        chunks = list(mod._genome_lines(stream))
    assert max(map(len, chunks)) <= 65536
    assert b"".join(chunks).replace(b"\n", b"") == b">A" + sequence + b">BTGCGTA"
    seq = mod._extract_sequence_windows(
        filename, {"A": len(sequence), "B": 6}, {"A": [(65530, 65550)], "B": [(0, 6)]}
    )
    assert seq["A"][65530:65550] == sequence[65530:65550].decode()
    assert seq["B"][0:6] == "TGCGTA"


def test_builder_keeps_recovery_copy_if_restore_itself_fails(tmp_path, monkeypatch):
    mod, _, _, run = _make_mock_builder_fixtures(tmp_path)
    out = tmp_path / "merged.gtf"
    supp = tmp_path / "supp.gtf"
    out.write_text("previous merged")
    supp.write_text("previous supplement")
    replace = os.replace
    calls = 0

    def fail_twice(src, dst):
        nonlocal calls
        calls += 1
        if calls in (3, 4):
            raise OSError("simulated publish or restore failure")
        return replace(src, dst)

    monkeypatch.setattr(mod.os, "replace", fail_twice)
    with pytest.raises(OSError) as exc:
        run(None, out, "--supplement-out", supp)
    assert supp.read_text() == "previous supplement"
    (saved,) = tmp_path.glob("*.previous")
    assert saved.read_text() == "previous merged"
    assert str(saved) in str(exc.value.__notes__)


@pytest.mark.parametrize("prefix", [65534, 65535, 65536, 65537])
def test_partial_header_between_genome_blocks(tmp_path, prefix):
    mod = _load_script()
    path = tmp_path / "genome.fa"
    path.write_bytes(b">A\n" + b"T" * (prefix - 4) + b"\n>contig name\nAGC\nTTA")
    extracted = mod._extract_sequence_windows(
        path, {"A": prefix - 4, "contig": 6}, {"contig": [(0, 6)]}
    )
    assert extracted["contig"][0:6] == "AGCTTA"


def test_builder_keeps_existing_access_mode(tmp_path):
    _, _, _, run = _make_mock_builder_fixtures(tmp_path)
    out = tmp_path / "merged.gtf"
    out.write_text("replace this")
    out.chmod(0o640)
    assert run(None, out) == 0
    assert stat.S_IMODE(out.stat().st_mode) == 0o640
    assert "replace this" not in out.read_text()


def test_builder_refuses_output_links_before_staging(tmp_path):
    _, _, _, run = _make_mock_builder_fixtures(tmp_path)
    out = tmp_path / "merged.gtf"
    dest = tmp_path / "original"
    dest.write_text("keep")
    out.symlink_to(dest)
    with pytest.raises(SystemExit):
        run(None, out)
    assert out.is_symlink() and dest.read_text() == "keep"


def _write_shell_stub(path: Path, script: str) -> str:
    path.write_text("#!/bin/sh\n" + script + "\n", encoding="utf-8")
    path.chmod(0o700)
    return str(path)


def test_builder_protects_minimap2_executable(tmp_path: Path):
    _, _, _, run = _make_mock_builder_fixtures(tmp_path)
    binary = tmp_path / "custom_mm2"
    _write_shell_stub(binary, "exit 0")
    original = binary.read_bytes()
    with pytest.raises(SystemExit, match="minimap2"):
        run(None, binary, "--minimap2", binary)
    assert binary.read_bytes() == original

    # Non-executable file supplied as --minimap2 must be rejected cleanly
    non_exec = tmp_path / "not_exec"
    non_exec.write_text("data\n", encoding="utf-8")
    non_exec.chmod(0o600)
    with pytest.raises(SystemExit, match="not executable"):
        run(None, tmp_path / "out.gtf", "--minimap2", non_exec)


def test_builder_rejects_early_aligner_pipe_closure(tmp_path: Path):
    mod = _load_script()
    fasta = tmp_path / "genome.fa"
    fasta.write_bytes(b">unit\n" + b"G" * 2_000_000 + b"\n")
    cmd = _write_shell_stub(tmp_path / "stub", "exit 0")
    with pytest.raises(RuntimeError, match="closed"):
        mod.run_tiled_minimap2(fasta, {"M": "AG"}, cmd, 1, 65536, 0)


def test_builder_rejects_duplicate_or_empty_genome_contigs(tmp_path: Path):
    mod = _load_script()
    cmd = _write_shell_stub(tmp_path / "stub", "cat >/dev/null")

    dup_fa = tmp_path / "dup.fa"
    dup_fa.write_text(">same original\nACTG\n>same duplicate\nGTT\n", encoding="utf-8")
    with pytest.raises(ValueError, match="[Dd]uplicate"):
        mod.run_tiled_minimap2(dup_fa, {"M": "AG"}, cmd, 1, 65536, 0)

    empty_id_fa = tmp_path / "empty_id.fa"
    empty_id_fa.write_text(">   \nACTG\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Empty genome FASTA identifier"):
        mod.run_tiled_minimap2(empty_id_fa, {"M": "AG"}, cmd, 1, 65536, 0)

    empty_seq_fa = tmp_path / "empty_seq.fa"
    empty_seq_fa.write_text(">unit\n\n", encoding="utf-8")
    with pytest.raises(ValueError, match="no sequence records"):
        mod.run_tiled_minimap2(empty_seq_fa, {"M": "AG"}, cmd, 1, 65536, 0)


def test_builder_rejects_malformed_paf_rows(tmp_path: Path):
    mod = _load_script()
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">unit\nAGGGTA\n", encoding="utf-8")
    cmd = _write_shell_stub(tmp_path / "stub", "cat >/dev/null\necho invalid")
    with pytest.raises(ValueError, match="PAF"):
        mod.run_tiled_minimap2(fasta, {"M": "AG"}, cmd, 1, 65536, 0)


def test_genome_lines_strips_sequence_whitespace_consistently():
    mod = _load_script()
    data = b">name\n" + b"A G T C\n" * 30000
    contents = b"".join(
        chunk.strip() for chunk in mod._genome_lines(io.BytesIO(data)) if not chunk.startswith(b">")
    )
    assert contents == b"AGTC" * 30000
