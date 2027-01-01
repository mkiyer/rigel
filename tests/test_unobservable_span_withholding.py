"""Withhold fragments whose template span intersects an index unobservable run (#177).

The observable effective length removes every fragment start whose template touches a base of
`unobservable.feather` (runs of >= 100 N without an alignable store, or zero-mappability runs with
one). The scan must apply the exact same support rule:
  - an unspliced pair whose aligned blocks or unsequenced middle intersects an unobservable run is
    withheld (`HIT_UNOBSERVABLE` / `WITHHELD_UNOBSERVABLE`), matching the length's zero starts;
  - a spliced pair (explicit CIGAR-N or implicit mate-gap splice) whose spliced-out intron contains
    an unobservable run is kept for the spliced transcript, while any unspliced/gDNA/nascent path
    crossing the run is excluded;
  - a multimapper with one unobservable hit and one observable hit drops only the unobservable hit.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pysam
import pytest

from _bam_builder import R1_FWD, R2_REV, record, write_bam
from _index_builder import build_index
from rigel import cli
from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.pipeline import run_pipeline
from rigel.report.build import build_report


def _run_quant(
    base: Path, gtf: str, refs: dict[str, int], rows: list, *, unknown=None, annotated=False
):
    base.mkdir(parents=True, exist_ok=True)
    idx = build_index(base, gtf, refs, unknown=unknown)
    bam = write_bam(base / "reads.bam", rows, refs)
    out = base / "quant"
    cmd = ["quant", "--index", str(base / "index"), "--bam", bam, "--threads", "1", "-o", str(out)]
    if annotated:
        cmd.extend(["--annotated-bam", str(base / "out.annotated.bam")])
    args = cli.build_parser().parse_args(cmd)
    assert args.func(args) == 0
    return (
        idx,
        pd.read_feather(out / "quant.feather").set_index("transcript_id"),
        json.loads((out / "summary.json").read_text()),
        out,
    )


def test_gap_99_vs_100_withholds_unobservable_pairs_and_eliminates_tpm_spike(tmp_path: Path):
    """Exact #177 discontinuity: 21 pairs of 310 bp across a 100-N exon gap (no read base touches N)
    are withheld at 100 N (giving A count=0, TPM=0, B TPM=1,000,000) instead of inflating A to ~954k TPM."""
    refs = {"chr1": 5000}
    gtf = (
        'chr1\tt\texon\t1001\t1330\t.\t+\t.\tgene_id "A"; transcript_id "A";\n'
        'chr1\tt\texon\t3001\t3330\t.\t+\t.\tgene_id "B"; transcript_id "B";\n'
    )
    rows = []
    for gene, start in (("A", 1000), ("B", 3000)):
        for i in range(21):
            first = start + i
            last = first + 230
            rows.append(record(f"{gene}{i}", R1_FWD, first, "80M", last, nm=0))
            rows.append(record(f"{gene}{i}", R2_REV, last, "80M", first, nm=0))

    # 99 N is below min_gap_bases=100 -> unmasked -> 500k / 500k TPM.
    _, df99, sum99, _ = _run_quant(
        tmp_path / "g99", gtf, refs, rows, unknown={"chr1": [(1115, 1214)]}
    )
    assert sum99["read_pairs"]["withheld"]["unobservable"] == 0
    assert df99.loc["A", "count"] == pytest.approx(21.0)
    assert df99.loc["B", "count"] == pytest.approx(21.0)
    assert df99.loc["A", "tpm"] == pytest.approx(500_000.0, rel=1e-3)
    assert df99.loc["B", "tpm"] == pytest.approx(500_000.0, rel=1e-3)

    # 100 N -> unobservable run [1115, 1215) -> all 21 pairs on A span the gap in their unread middle -> withheld.
    _, df100, sum100, out100 = _run_quant(
        tmp_path / "g100", gtf, refs, rows, unknown={"chr1": [(1115, 1215)]}, annotated=True
    )
    assert sum100["read_pairs"]["withheld"]["unobservable"] == 21
    assert sum100["fragment_stats"]["hits_rejected"]["unobservable"] == 21
    assert df100.loc["A", "count"] == pytest.approx(0.0)
    assert df100.loc["A", "tpm"] == pytest.approx(0.0)
    assert df100.loc["B", "count"] == pytest.approx(21.0)
    assert df100.loc["B", "tpm"] == pytest.approx(1_000_000.0, rel=1e-3)

    # Annotated BAM marks withheld pairs ZF=0, ZC="unobservable", and report builds cleanly.
    with pysam.AlignmentFile(str(tmp_path / "g100" / "out.annotated.bam"), "rb") as bf:
        a_recs = [r for r in bf if r.query_name.startswith("A")]
        assert len(a_recs) == 42
        assert all(r.get_tag("ZF") == 0 and r.get_tag("ZC") == "unobservable" for r in a_recs)
    html = build_report(out100).read_text()
    assert "Rigel" in html


def test_partially_masked_exon_gives_equal_tpm_when_uniformly_tiled(tmp_path: Path):
    """Two 1000-bp single-exon genes, A with a 100-N gap at its middle and B unmasked, tiled with
    every 200-bp start (80M + 40 gap + 80M) whose reads do not touch N. Gap-bridging pairs on A are
    withheld so A's count matches its observable effective length and both genes get 500k / 500k TPM."""
    refs = {"chr1": 8000}
    gtf = (
        'chr1\tt\texon\t1001\t2000\t.\t+\t.\tgene_id "A"; transcript_id "A";\n'
        'chr1\tt\texon\t5001\t6000\t.\t+\t.\tgene_id "B"; transcript_id "B";\n'
    )
    gap_lo, gap_hi = 1450, 1550
    rows = []
    n_bridging = 0
    for gene, start in (("A", 1000), ("B", 5000)):
        # Fixed 200-bp fragments: 60M + 80bp unsequenced middle + 60M (no read base touches [1450, 1550)
        # when 1450-60 < first <= 1450-60? Let's use 50M + 100bp middle + 50M, fragment length = 200,
        # and include all starts where neither 50M read overlaps [gap_lo, gap_hi)).
        for i in range(0, 801, 4):
            first = start + i
            last = first + 150
            # Include all pairs whose aligned reads lie on known bases.
            if gene == "A":
                r1_hits_gap = first < gap_hi and (first + 50) > gap_lo
                r2_hits_gap = last < gap_hi and (last + 50) > gap_lo
                if r1_hits_gap or r2_hits_gap:
                    continue
                if first + 50 <= gap_lo and last >= gap_hi:
                    n_bridging += 1
            rows.append(record(f"{gene}_{i}", R1_FWD, first, "50M", last, nm=0))
            rows.append(record(f"{gene}_{i}", R2_REV, last, "50M", first, nm=0))
    assert n_bridging >= 1

    _, df, summary, _ = _run_quant(
        tmp_path / "partial", gtf, refs, rows, unknown={"chr1": [(gap_lo, gap_hi)]}
    )
    assert summary["read_pairs"]["withheld"]["unobservable"] == n_bridging
    # Both A (masked middle, fewer kept pairs & proportionally smaller eff_len) and B get 500k TPM.
    assert df.loc["A", "tpm"] == pytest.approx(500_000.0, rel=0.02)
    assert df.loc["B", "tpm"] == pytest.approx(500_000.0, rel=0.02)


def test_spliced_pairs_skipping_an_intronic_gap_are_kept_while_gdna_is_excluded(tmp_path: Path):
    """A 100-N assembly gap inside an intron does NOT make a spliced RNA molecule unobservable
    (whether observed via CIGAR-N or implied across the mate gap), whereas gDNA spanning that
    intronic gap is excluded."""
    refs = {"chr1": 6000}
    # Exon 1 [1000, 1200), Intron [1200, 1500) with 100-N gap [1300, 1400), Exon 2 [1500, 1700)
    gtf = (
        'chr1\tt\texon\t1001\t1200\t.\t+\t.\tgene_id "G"; transcript_id "T";\n'
        'chr1\tt\texon\t1501\t1700\t.\t+\t.\tgene_id "G"; transcript_id "T";\n'
    )
    rows = []
    # 10 explicit CIGAR-N spliced pairs across annotated intron [1200, 1500)
    for i in range(10):
        rows.append(
            record(f"spl_{i}", R1_FWD, 1140 + i, f"{60 - i}M300N{20 + i}M", 1560 + i, nm=0, xs="+")
        )
        rows.append(record(f"spl_{i}", R2_REV, 1560 + i, "80M", 1140 + i, nm=0))
    # 5 implicit-splice pairs: R1 in Exon 1 [1110, 1190), R2 in Exon 2 [1510, 1590);
    # genomic footprint is 480 <= 1000, unsequenced middle spans the intronic gap [1300, 1400).
    for i in range(5):
        rows.append(record(f"imp_{i}", R1_FWD, 1110 + i, "80M", 1510 + i, nm=0))
        rows.append(record(f"imp_{i}", R2_REV, 1510 + i, "80M", 1110 + i, nm=0))

    _, df, summary, _ = _run_quant(
        tmp_path / "intron_gap", gtf, refs, rows, unknown={"chr1": [(1300, 1400)]}
    )
    assert summary["read_pairs"]["withheld"]["unobservable"] == 0
    assert df.loc["T", "count"] == pytest.approx(15.0)
    assert summary["quantification"]["count_gdna"] == pytest.approx(0.0)


def test_gdna_cannot_explain_a_pair_over_a_masked_intron_at_a_length_it_has(tmp_path: Path):
    """A pair whose mates lie in two exons may be gDNA that covers the intron, where gDNA has fragments as long. With a
    masked base in the intron it cannot be: such a fragment would be unobservable. Two genes differ in the mask alone, and
    gDNA between the genes is as long as their pairs are wide, so its length does not decide."""
    refs = {"chr1": 20000}
    exon = 'chr1\tt\texon\t{}\t{}\t.\t+\t.\tgene_id "{}"; transcript_id "{}";\n'
    gtf = "".join(
        exon.format(lo, hi, gene, gene)
        for gene, at in (("MASKED", 1000), ("CLEAN", 4000), ("LONG", 8000))
        for lo, hi in (
            ((at + 1, at + 200), (at + 501, at + 700))
            if gene != "LONG"
            else ((at + 1, at + 1000), (at + 1501, at + 2500))
        )
    )

    def pair(name, first, last, cigar="80M", **tags):
        return [
            record(name, R1_FWD, first, cigar, last, nm=0, **tags),
            record(name, R2_REV, last, "80M", first, nm=0),
        ]

    rows = []
    for i in range(10):
        # both mates unspliced, each inside its exon: 480 bases of the genome, 180 of the transcript
        rows += pair(f"masked_{i}", 1110 + i, 1510 + i)
        rows += pair(f"clean_{i}", 4110 + i, 4510 + i)
    for i in range(20):
        # RNA across a sequenced junction, 180 and 480 bases long
        rows += pair(f"short_{i}", 8940 + i, 9540 + i, f"{60 - i}M500N{20 + i}M", xs="+")
        rows += pair(f"long_{i}", 8940 + i, 9840 + i, f"{60 - i}M500N{20 + i}M", xs="+")
    for i in range(200):
        rows += pair(f"dna_{i}", 12000 + 30 * i, 12400 + 30 * i)  # 480 bases, between the genes
    index = build_index(tmp_path, gtf, refs, unknown={"chr1": [(1300, 1400)]})
    result = run_pipeline(
        write_bam(tmp_path / "reads.bam", rows, refs),
        index,
        config=PipelineConfig(em=EMConfig(seed=0), scan=BamScanConfig(total_threads=1)),
    )
    assert result.stats.n_withheld_unobservable == 0
    locus = result.estimator.get_counts_df(index).set_index("transcript_id")["locus_id"]
    can_be_gdna = result.estimator.get_loci_df(index).set_index("locus_id")["has_gdna"]
    assert can_be_gdna[locus["CLEAN"]], "gDNA has no such length here, so the mask decides nothing"
    assert not can_be_gdna[locus["MASKED"]]


def test_multimapper_drops_only_unobservable_hit_and_keeps_observable_copy(tmp_path: Path):
    """A read pair with one alignment spanning a 100-N gap on gene A and a second alignment on
    unmasked gene B rejects the A hit (`HIT_UNOBSERVABLE`) and places uniquely on B."""
    refs = {"chr1": 6000}
    gtf = (
        'chr1\tt\texon\t1001\t1400\t.\t+\t.\tgene_id "A"; transcript_id "A";\n'
        'chr1\tt\texon\t3001\t3400\t.\t+\t.\tgene_id "B"; transcript_id "B";\n'
    )
    rows = [
        # Hit 1 on A: spans [1150, 1250) gap in unread middle
        record("mm0", R1_FWD, 1050, "80M", 1270, nm=0, nh=2),
        record("mm0", R2_REV, 1270, "80M", 1050, nm=0, nh=2),
        # Hit 2 on B: completely observable
        record("mm0", R1_FWD | 0x100, 3050, "80M", 3270, nm=0, nh=2),
        record("mm0", R2_REV | 0x100, 3270, "80M", 3050, nm=0, nh=2),
    ]
    mm_dir = tmp_path / "mm"
    mm_dir.mkdir(parents=True, exist_ok=True)
    idx = build_index(mm_dir, gtf, refs, unknown={"chr1": [(1150, 1250)]})
    bam = write_bam(mm_dir / "reads.bam", rows, refs)
    res = run_pipeline(
        bam,
        idx,
        config=PipelineConfig(
            em=EMConfig(seed=0),
            scan=BamScanConfig(total_threads=1),
        ),
    )
    assert res.stats.n_hits_rejected_unobservable == 1
    assert res.stats.n_withheld_unobservable == 0
    assert res.stats.n_placed_unique == 1
    q = res.estimator.get_counts_df(idx).set_index("transcript_id")
    assert q.loc["A", "count"] == pytest.approx(0.0)
    assert q.loc["B", "count"] == pytest.approx(1.0)


@pytest.mark.parametrize("gap_n", [99, 100, 101])
def test_99_100_101_n_partially_masked_exon_gives_equal_tpm(tmp_path: Path, gap_n: int):
    """Uniformly tiled 1000-bp gene A with a central 99/100/101-N run vs unmasked 1000-bp gene B:
    at 99 N (unmasked) every start is observable, at 100 N and 101 N (masked) gap-bridging starts
    are withheld and observable effective length removes the exact same starts, yielding equal
    500k / 500k TPM across 99, 100, and 101 N within counting."""
    refs = {"chr1": 8000}
    gtf = (
        'chr1\tt\texon\t1001\t2000\t.\t+\t.\tgene_id "A"; transcript_id "A";\n'
        'chr1\tt\texon\t5001\t6000\t.\t+\t.\tgene_id "B"; transcript_id "B";\n'
    )
    gap_lo = 1450
    gap_hi = gap_lo + gap_n
    rows = []
    expected_withheld = 0
    for gene, start in (("A", 1000), ("B", 5000)):
        for i in range(0, 801, 2):
            first = start + i
            last = first + 150
            if gene == "A" and gap_n >= 100:
                r1_hits = first < gap_hi and (first + 50) > gap_lo
                r2_hits = last < gap_hi and (last + 50) > gap_lo
                if r1_hits or r2_hits:
                    continue
                if first + 50 <= gap_lo and last >= gap_hi:
                    expected_withheld += 1
            rows.append(record(f"{gene}_{i}", R1_FWD, first, "50M", last, nm=0))
            rows.append(record(f"{gene}_{i}", R2_REV, last, "50M", first, nm=0))

    _, df, summary, _ = _run_quant(
        tmp_path / f"gap_{gap_n}", gtf, refs, rows, unknown={"chr1": [(gap_lo, gap_hi)]}
    )
    assert summary["read_pairs"]["withheld"]["unobservable"] == expected_withheld
    assert df.loc["A", "tpm"] == pytest.approx(500_000.0, rel=0.01)
    assert df.loc["B", "tpm"] == pytest.approx(500_000.0, rel=0.01)


def test_gap_101_matches_100_n_full_withholding(tmp_path: Path):
    """101 N withholds all bridging pairs identically to 100 N (count=0, TPM=0 on A, 1M on B)."""
    refs = {"chr1": 5000}
    gtf = (
        'chr1\tt\texon\t1001\t1330\t.\t+\t.\tgene_id "A"; transcript_id "A";\n'
        'chr1\tt\texon\t3001\t3330\t.\t+\t.\tgene_id "B"; transcript_id "B";\n'
    )
    rows = []
    for gene, start in (("A", 1000), ("B", 3000)):
        for i in range(21):
            first = start + i
            last = first + 230
            rows.append(record(f"{gene}{i}", R1_FWD, first, "80M", last, nm=0))
            rows.append(record(f"{gene}{i}", R2_REV, last, "80M", first, nm=0))

    _, df101, sum101, _ = _run_quant(
        tmp_path / "g101", gtf, refs, rows, unknown={"chr1": [(1115, 1216)]}
    )
    assert sum101["read_pairs"]["withheld"]["unobservable"] == 21
    assert df101.loc["A", "count"] == pytest.approx(0.0)
    assert df101.loc["A", "tpm"] == pytest.approx(0.0)
    assert df101.loc["B", "count"] == pytest.approx(21.0)
    assert df101.loc["B", "tpm"] == pytest.approx(1_000_000.0, rel=1e-3)


def test_multi_isoform_sj_reach_clips_per_isoform_before_max(tmp_path: Path):
    """When two isoforms share an SJ and only one has an upstream masked exon, taking the
    per-isoform clipped reach before max preserves the unmasked isoform's longer reach while
    truncating a solely-masked SJ to the unmasked flank."""
    from rigel.calibration.splice_graph import build_sj_geometry_arrays

    refs = {"chr1": 4000}
    # Shared intron [1500, 1700):
    # - T_MASKED has upstream E1 [1000, 1500) with 100 N at [1250, 1350) -> clipped reach_lo = 150
    # - T_CLEAN starts after the mask at [1360, 1500) -> reach_lo = 140 (< 150, so max = 150)
    # - T_ALT uses an unmasked upstream exon [600, 800) spliced to [1360, 1500) -> reach_lo = 340
    gtf = (
        'chr1\tt\texon\t1001\t1500\t.\t+\t.\tgene_id "G"; transcript_id "T_MASKED";\n'
        'chr1\tt\texon\t1701\t2000\t.\t+\t.\tgene_id "G"; transcript_id "T_MASKED";\n'
        'chr1\tt\texon\t601\t800\t.\t+\t.\tgene_id "G"; transcript_id "T_ALT";\n'
        'chr1\tt\texon\t1361\t1500\t.\t+\t.\tgene_id "G"; transcript_id "T_ALT";\n'
        'chr1\tt\texon\t1701\t2000\t.\t+\t.\tgene_id "G"; transcript_id "T_ALT";\n'
    )
    (tmp_path / "only_masked").mkdir()
    (tmp_path / "both").mkdir()
    idx_only = build_index(
        tmp_path / "only_masked",
        'chr1\tt\texon\t1001\t1500\t.\t+\t.\tgene_id "G"; transcript_id "T_MASKED";\n'
        'chr1\tt\texon\t1701\t2000\t.\t+\t.\tgene_id "G"; transcript_id "T_MASKED";\n',
        refs,
        unknown={"chr1": [(1250, 1350)]},
    )
    sj_only = build_sj_geometry_arrays(idx_only)
    assert sj_only.reach_lo[0] == 150.0
    assert sj_only.reach_hi[0] == 300.0

    idx_both = build_index(tmp_path / "both", gtf, refs, unknown={"chr1": [(1250, 1350)]})
    sj_both = build_sj_geometry_arrays(idx_both)
    # Two SJs: [800, 1360) and [1500, 1700)
    reg_ends = idx_both.regions_df["end"].to_numpy()
    j_shared = int(next(i for i, s in enumerate(sj_both.src_region) if reg_ends[s] == 1500))
    assert sj_both.reach_lo[j_shared] == 340.0
    assert sj_both.reach_hi[j_shared] == 300.0
