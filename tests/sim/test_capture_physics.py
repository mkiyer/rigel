"""Physical capture-simulator modes: exact default byte-invariance, brute-force oracle equivalence
for ``linear_thresh`` and ``mean_probe_bases`` pull, flanking probe overhang halos, central-only and
partial-exon probe layouts, and Gamma / LogNormal per-probe strength variation.
"""

from __future__ import annotations

import gzip
import math
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pysam
import pytest

from rigel.sim.capture import (
    CaptureConfig,
    CaptureSampler,
    ProbeInterval,
    design_exon_probes,
    write_bed12_probes,
)
from rigel.sim.capture.sampler import gc_strength
from rigel.sim.genome import random_dna_array
from rigel.sim.wgs_config import GDNASimConfig, SimulationParams
from rigel.sim.wgs_engine import WholeGenomeSimulator
from rigel.transcript import Transcript
from rigel.types import Interval, Strand

from _index_builder import write_fasta_sequences


OPTIMUM_UNIT = 20


def _transcript(
    t_id: str,
    exons: list[tuple[int, int]],
    *,
    ref: str = "chr1",
    strand: Strand = Strand.POS,
    abundance: float = 100.0,
    gene_id: str | None = None,
    is_synthetic: bool = False,
) -> Transcript:
    t = Transcript(
        ref=ref,
        strand=strand,
        exons=[Interval(start, end) for start, end in exons],
        t_id=t_id,
        g_id=gene_id or f"g_{t_id}",
        abundance=abundance,
        is_synthetic=is_synthetic,
        is_single_exon=len(exons) == 1,
    )
    t.length = t.compute_length()
    return t


def _optimum_sequence(length: int) -> str:
    n_gc = round(OPTIMUM_UNIT * CaptureConfig.gc_optimum)
    unit = ("GC" * OPTIMUM_UNIT)[:n_gc] + ("AT" * OPTIMUM_UNIT)[: OPTIMUM_UNIT - n_gc]
    return (unit * (length // OPTIMUM_UNIT + 1))[:length]


@pytest.fixture
def optimum_fasta(tmp_path: Path):
    path = write_fasta_sequences(
        tmp_path / "opt.fa",
        {"chr1": _optimum_sequence(20_000)},
    )
    with pysam.FastaFile(str(path)) as fasta:
        yield path, fasta


def _bed12(path: Path, rows: list[tuple[str, list[tuple[int, int]]]]) -> Path:
    lines = []
    for i, (ref, blocks) in enumerate(rows):
        lo, hi = blocks[0][0], blocks[-1][1]
        sizes = ",".join(str(e - s) for s, e in blocks)
        starts = ",".join(str(s - lo) for s, _ in blocks)
        lines.append(
            f"{ref}\t{lo}\t{hi}\tp{i}\t0\t+\t{lo}\t{hi}\t0\t{len(blocks)}\t{sizes}\t{starts}\n"
        )
    path.write_text("".join(lines))
    return path


def _iv(start: int, end: int, strength: float = 1.0) -> ProbeInterval:
    return ProbeInterval(start=start, end=end, strength=strength)


# ── 1. Exact default byte-for-byte invariance ────────────────────────────────────────────────────


def test_default_capture_config_fields_preserve_baseline_defaults():
    cfg = CaptureConfig()
    assert cfg.probes is None
    assert cfg.probe_format == "auto"
    assert cfg.off_target_weight == 1.0
    assert cfg.binding_per_base == 10.0
    assert cfg.min_overlap == 1
    assert cfg.gc_optimum == 0.55
    assert cfg.gc_half_distance == 0.21
    assert cfg.pull_mode == "max_overlap"
    assert cfg.overlap_threshold_bp == 0.0
    assert cfg.overlap_saturation_bp is None
    assert cfg.probe_overhang_bp == 0
    assert cfg.probe_layout == "as_is"
    assert cfg.probe_coverage_fraction is None
    assert cfg.central_probe_bp is None
    assert cfg.partial_min_exon_bp == 0
    assert cfg.layout_seed == 0
    assert cfg.strength_distribution == "none"
    assert cfg.strength_variance is None
    assert cfg.strength_seed == 0


def test_default_capture_config_is_byte_identical_end_to_end(tmp_path: Path):
    """Default CaptureConfig writes byte-identical FASTQ and oracle BAM and matches explicit
    baseline defaults to the bit across RNA, nascent entities, gDNA, and N-masked sequence."""
    rng = np.random.default_rng(19)
    seq_chars = random_dna_array(10_000, rng)
    seq_chars[4200:4250] = "N"
    fasta_path = write_fasta_sequences(tmp_path / "genome.fa", {"chr1": "".join(seq_chars)})

    t1 = _transcript("T1", [(500, 1100), (1600, 2200)], abundance=200.0, gene_id="G1")
    t2 = _transcript("T2", [(5000, 5800)], abundance=100.0, gene_id="G2")
    n1 = _transcript("N_G1", [(500, 2200)], abundance=0.0, gene_id="G1", is_synthetic=True)
    n1.nascent_abundance = 50.0
    transcripts = [t1, t2, n1]

    probes = _bed12(
        tmp_path / "probes.bed",
        [
            ("chr1", [(600, 720)]),
            ("chr1", [(1040, 1100), (1600, 1660)]),  # splice-junction probe
            ("chr1", [(5200, 5320)]),
        ],
    )

    cfg_implicit = CaptureConfig(probes=str(probes), probe_format="bed12", binding_per_base=10.0)
    cfg_explicit = CaptureConfig(
        probes=str(probes),
        probe_format="bed12",
        off_target_weight=1.0,
        binding_per_base=10.0,
        min_overlap=1,
        gc_optimum=0.55,
        gc_half_distance=0.21,
        pull_mode="max_overlap",
        overlap_threshold_bp=0.0,
        overlap_saturation_bp=None,
        probe_overhang_bp=0,
        probe_layout="as_is",
        probe_coverage_fraction=None,
        central_probe_bp=None,
        partial_min_exon_bp=0,
        strength_distribution="none",
        strength_variance=None,
        strength_seed=0,
    )

    outputs = []
    strengths = []
    partitions = []
    for tag, cfg in (("implicit", cfg_implicit), ("explicit", cfg_explicit)):
        out_dir = tmp_path / tag
        sim = WholeGenomeSimulator(
            fasta_path,
            transcripts,
            SimulationParams(
                sim_seed=77,
                frag_mean=200.0,
                frag_std=40.0,
                frag_min=80,
                frag_max=400,
                read_length=75,
            ),
            GDNASimConfig(frag_mean=220.0, frag_std=50.0, frag_min=80, frag_max=400),
            genomic_refs=["chr1"],
            capture_config=cfg,
        )
        try:
            strengths.append(sim.capture.probe_strengths().copy())
            partitions.append(
                sim.capture.partition_array(
                    "transcript", [0, 1, 2], np.array([1200, 800, 1700]), 200
                )
            )
            r1, r2, bam = sim.simulate_and_write(out_dir, n_rna=300, n_gdna=200, oracle_bam=True)
            assert bam is not None
            outputs.append(
                (
                    gzip.decompress(r1.read_bytes()),
                    gzip.decompress(r2.read_bytes()),
                    bam.read_bytes(),
                )
            )
        finally:
            sim.close()

    np.testing.assert_array_equal(strengths[0], strengths[1])
    np.testing.assert_array_equal(partitions[0], partitions[1])
    assert outputs[0][0] == outputs[1][0]
    assert outputs[0][1] == outputs[1][1]
    assert outputs[0][2] == outputs[1][2]


# ── 2. Independent brute-force oracle equivalence for basewise pull modes ───────────────────────


ORACLE_LAYOUTS: dict[str, list[ProbeInterval]] = {
    "single mid": [_iv(300, 420, 0.8)],
    "flush start": [_iv(0, 120, 1.0)],
    "flush end": [_iv(880, 1000, 0.6)],
    "far apart": [_iv(100, 220, 1.0), _iv(700, 820, 0.5)],
    "touching tiled": [_iv(100, 220, 1.0), _iv(220, 340, 0.6), _iv(340, 460, 0.9)],
    "unequal lengths": [_iv(100, 160, 0.9), _iv(260, 620, 0.4)],
    "overlapping equal": [_iv(100, 220, 1.0), _iv(160, 280, 1.0)],
    "overlapping unequal": [_iv(100, 220, 1.0), _iv(160, 280, 0.25)],
    "weak long beside strong short": [_iv(100, 160, 0.9), _iv(160, 560, 0.2)],
    "split probe parts": [_iv(100, 160, 0.7), _iv(400, 460, 0.7)],
    "empty": [],
}


def brute_force_basewise_partition(
    intervals: list[ProbeInterval],
    seq_len: int,
    frag_len: int,
    *,
    pull_mode: str,
    off_target_weight: float = 1.0,
    binding_per_base: float = 10.0,
    min_overlap: int = 1,
    u0: float = 0.0,
    b: float | None = None,
    unknown_runs: Sequence[tuple[int, int]] = (),
    segment_weights: tuple[int, np.ndarray] | None = None,
) -> float:
    """Deliberately naive base-by-base Python reference: builds base height ``h[x] = max_p s_p``
    and sums exact per-start weights over every admissible start."""
    eff_len = max(0, seq_len - frag_len + 1)
    if eff_len <= 0:
        return 0.0
    h = [0.0] * seq_len
    for iv in intervals:
        lo = max(0, iv.start)
        hi = min(seq_len, iv.end)
        for x in range(lo, hi):
            if iv.strength > h[x]:
                h[x] = iv.strength
    masked = [False] * seq_len
    for u_lo, u_hi in unknown_runs:
        for x in range(max(0, u_lo), min(seq_len, u_hi)):
            masked[x] = True

    total = 0.0
    for s in range(eff_len):
        if any(masked[s : s + frag_len]):
            continue
        u = 0
        h_sum = 0.0
        for x in range(s, s + frag_len):
            if h[x] > 0.0:
                u += 1
                h_sum += h[x]
        if u < min_overlap or u == 0:
            score = 0.0
        elif pull_mode == "linear_thresh":
            assert b is not None
            eff_u = min(max(float(u) - u0, 0.0), b - u0)
            score = (h_sum / u) * eff_u
        elif pull_mode == "mean_probe_bases":
            score = h_sum / float(frag_len)
        else:
            raise AssertionError(pull_mode)
        w = off_target_weight + binding_per_base * score
        if segment_weights is not None:
            seg_size, levels = segment_weights
            w *= float(levels[s // seg_size])
        total += w
    return total


def _make_injected_sampler(
    intervals_by_key: dict[int, list[ProbeInterval]], **cfg_kwargs
) -> CaptureSampler:
    cfg = CaptureConfig(probes="unused", probe_format="transcript", **cfg_kwargs)
    sampler = CaptureSampler(cfg, transcripts=(), ref_lengths={}, enabled=True)
    sampler._transcript_intervals = intervals_by_key
    return sampler


class TestBasewisePullAgainstBruteForce:
    @pytest.mark.parametrize("layout_name", list(ORACLE_LAYOUTS))
    @pytest.mark.parametrize("frag_len", [1, 30, 35, 36, 60, 120, 200, 240, 500, 1001])
    def test_linear_thresh_matches_brute_force(self, layout_name: str, frag_len: int):
        intervals = ORACLE_LAYOUTS[layout_name]
        seq_len = 1000
        sampler = _make_injected_sampler(
            {0: intervals} if intervals else {},
            pull_mode="linear_thresh",
            overlap_threshold_bp=35.0,
            overlap_saturation_bp=240.0,
        )
        expected = brute_force_basewise_partition(
            intervals,
            seq_len,
            frag_len,
            pull_mode="linear_thresh",
            u0=35.0,
            b=240.0,
        )
        actual = float(
            sampler.partition_array(
                "transcript", [0], np.array([seq_len], dtype=np.int64), frag_len
            )[0]
        )
        assert actual == pytest.approx(expected, rel=1e-12, abs=1e-9)
        assert sampler.partition("transcript", 0, seq_len, frag_len) == pytest.approx(
            expected, rel=1e-12, abs=1e-9
        )

    @pytest.mark.parametrize("layout_name", list(ORACLE_LAYOUTS))
    @pytest.mark.parametrize("frag_len", [1, 30, 60, 120, 200, 500, 1001])
    def test_mean_probe_bases_matches_brute_force(self, layout_name: str, frag_len: int):
        intervals = ORACLE_LAYOUTS[layout_name]
        seq_len = 1000
        sampler = _make_injected_sampler(
            {0: intervals} if intervals else {},
            pull_mode="mean_probe_bases",
            binding_per_base=200.0,
        )
        expected = brute_force_basewise_partition(
            intervals,
            seq_len,
            frag_len,
            pull_mode="mean_probe_bases",
            binding_per_base=200.0,
        )
        actual = float(
            sampler.partition_array(
                "transcript", [0], np.array([seq_len], dtype=np.int64), frag_len
            )[0]
        )
        assert actual == pytest.approx(expected, rel=1e-12, abs=1e-9)

    @pytest.mark.parametrize(
        "cfg_kwargs",
        [
            dict(
                pull_mode="linear_thresh",
                overlap_threshold_bp=35.0,
                overlap_saturation_bp=240.0,
                min_overlap=50,
            ),
            dict(pull_mode="mean_probe_bases", binding_per_base=100.0, min_overlap=40),
        ],
    )
    def test_fragment_weight_binding_landscape_mask_and_segment_weights_agree(self, cfg_kwargs):
        intervals = ORACLE_LAYOUTS["touching tiled"] + [_iv(180, 260, 1.2)]
        seq_len = 800
        frag_len = 160
        unknown_runs = [(240, 255), (600, 610)]
        levels = np.array([0.4, 2.5, 0.8, 1.7], dtype=np.float64)
        seg_size = 200

        sampler = _make_injected_sampler({0: intervals}, **cfg_kwargs)
        sampler.mask_unknown("transcript", 0, unknown_runs)

        # Every start's fragment_weight must agree with binding_landscape.
        pos, scores = sampler.binding_landscape("transcript", 0, seq_len, frag_len)
        landscape_map = dict(zip(pos.tolist(), scores.tolist()))
        manual_sum = 0.0
        for s in range(seq_len - frag_len + 1):
            fw = sampler.fragment_weight("transcript", 0, seq_len, s, frag_len)
            if fw == 0.0:
                assert s not in landscape_map
            else:
                expected_fw = (
                    sampler.config.off_target_weight
                    + sampler.config.binding_per_base * landscape_map.get(s, 0.0)
                )
                assert fw == pytest.approx(expected_fw, rel=1e-12, abs=1e-12)
                manual_sum += fw

        assert sampler.partition("transcript", 0, seq_len, frag_len) == pytest.approx(
            manual_sum, rel=1e-12, abs=1e-9
        )

        # With segment weights: partition_array matches brute-force reference.
        expected_sw = brute_force_basewise_partition(
            intervals,
            seq_len,
            frag_len,
            pull_mode=cfg_kwargs["pull_mode"],
            binding_per_base=cfg_kwargs.get("binding_per_base", 10.0),
            min_overlap=cfg_kwargs["min_overlap"],
            u0=cfg_kwargs.get("overlap_threshold_bp", 0.0),
            b=cfg_kwargs.get("overlap_saturation_bp"),
            unknown_runs=unknown_runs,
            segment_weights=(seg_size, levels),
        )
        actual_sw = float(
            sampler.partition_array(
                "transcript",
                [0],
                np.array([seq_len], dtype=np.int64),
                frag_len,
                segment_weights={0: (seg_size, levels)},
            )[0]
        )
        assert actual_sw == pytest.approx(expected_sw, rel=1e-12, abs=1e-9)

    def test_multi_chunk_pool_over_150_runs_matches_scalar_and_bounds_memo(self):
        """Exercises > 64 runs (multi-chunk prefix sums) and verifies memo boundedness."""
        n_keys = 150
        rng = np.random.default_rng(13)
        intervals_by_key = {
            k: [
                _iv(100, 220, float(rng.uniform(0.2, 2.0))),
                _iv(220, 340, float(rng.uniform(0.2, 2.0))),
            ]
            for k in range(n_keys)
        }
        lengths = np.full(n_keys, 600, dtype=np.int64)
        sampler = _make_injected_sampler(
            intervals_by_key,
            pull_mode="linear_thresh",
            overlap_threshold_bp=35.0,
            overlap_saturation_bp=240.0,
        )
        batched = sampler.partition_array("transcript", range(n_keys), lengths, 180)
        scalar = np.array(
            [sampler.partition("transcript", k, 600, 180) for k in range(n_keys)], dtype=np.float64
        )
        np.testing.assert_allclose(batched, scalar, rtol=1e-12, atol=1e-9)
        assert len(sampler._partition_memo) == 1


# ── 3. Emergent physical regimes (LinearThresh, mean_probe_bases, overhang, layouts, strengths) ─


def test_linear_thresh_boundary_ramp_and_saturation(tmp_path: Path, optimum_fasta):
    """Piecewise-linear overlap-threshold capture law: flat at background for u <= u0, linear ramp on (u0, b),
    saturated plateau for u >= b."""
    _path, fasta = optimum_fasta
    # Five contiguous 120-bp probes tiling [2000, 2600)
    probes = _bed12(
        tmp_path / "tiled.bed",
        [("chr1", [(2000 + 120 * i, 2000 + 120 * (i + 1))]) for i in range(5)],
    )
    cfg = CaptureConfig(
        probes=str(probes),
        probe_format="bed12",
        off_target_weight=1.0,
        binding_per_base=10.0,
        pull_mode="linear_thresh",
        overlap_threshold_bp=35.0,
        overlap_saturation_bp=240.0,
    )
    sampler = CaptureSampler.from_config(cfg, [], {"chr1": 20_000}, fasta=fasta)

    # 300 bp fragments crossing the left boundary 2000 by u bases: start = 2000 - 300 + u
    sat_excess = 10.0 * (240.0 - 35.0)
    for u in (0, 1, 15, 29, 35):
        w = sampler.fragment_weight("gdna", "chr1", 20_000, 2000 - 300 + u, 300)
        assert w == pytest.approx(1.0, abs=1e-12), f"u={u} must sit at background"

    for u in (36, 60, 100, 150, 200, 239):
        w = sampler.fragment_weight("gdna", "chr1", 20_000, 2000 - 300 + u, 300)
        assert (w - 1.0) / sat_excess == pytest.approx((u - 35.0) / (240.0 - 35.0), rel=1e-12)

    for u in (240, 260, 300):
        w = sampler.fragment_weight("gdna", "chr1", 20_000, 2000 - 300 + u, 300)
        assert w == pytest.approx(1.0 + sat_excess, rel=1e-12)


def test_linear_thresh_attenuates_short_fragments_and_short_exons(tmp_path: Path, optimum_fasta):
    """Under LinearThresh(u0=35, b=240), BOTH short <100 bp interior fragments AND short 120 bp
    targets emerge naturally as strongly attenuated relative to long fragments / long targets,
    whereas default max_overlap with 120-bp probes gives zero short-exon dip."""
    fasta_path, fasta = optimum_fasta
    # Short exon [1000, 1120) (120 bp) and long exon [4000, 4960) (960 bp, 8 tiled 120-bp probes).
    short_probe = [("chr1", [(1000, 1120)])]
    long_probes = [("chr1", [(4000 + 120 * i, 4000 + 120 * (i + 1))]) for i in range(8)]
    bed = _bed12(tmp_path / "exons.bed", short_probe + long_probes)

    lt_cfg = CaptureConfig(
        probes=str(bed),
        probe_format="bed12",
        off_target_weight=1.0,
        binding_per_base=10.0,
        pull_mode="linear_thresh",
        overlap_threshold_bp=35.0,
        overlap_saturation_bp=240.0,
    )
    lt_sampler = CaptureSampler.from_config(lt_cfg, [], {"chr1": 20_000}, fasta=fasta)

    # (1) Interior plateau attenuation for <100 bp fragments inside the 960 bp target (u == fl):
    w_60 = lt_sampler.fragment_weight("gdna", "chr1", 20_000, 4200, 60)
    w_80 = lt_sampler.fragment_weight("gdna", "chr1", 20_000, 4200, 80)
    w_200 = lt_sampler.fragment_weight("gdna", "chr1", 20_000, 4200, 200)
    w_260 = lt_sampler.fragment_weight("gdna", "chr1", 20_000, 4200, 260)
    assert w_60 < w_80 < w_200 < w_260
    assert w_60 / w_260 == pytest.approx((1.0 + 250.0) / (1.0 + 2050.0), rel=1e-12)

    # (2) Short-exon dip: 200 bp fragment centered on 120 bp exon vs interior of 960 bp exon:
    w_short_exon = lt_sampler.fragment_weight("gdna", "chr1", 20_000, 960, 200)
    assert w_short_exon / w_200 == pytest.approx((1.0 + 850.0) / (1.0 + 1650.0), rel=1e-12)
    assert 0.40 < w_short_exon / w_200 < 0.65

    # Contrast: default max_overlap with 120-bp probes gives NO short-exon dip at fl=200.
    default_sampler = CaptureSampler.from_config(
        CaptureConfig(
            probes=str(bed), probe_format="bed12", off_target_weight=1.0, binding_per_base=10.0
        ),
        [],
        {"chr1": 20_000},
        fasta=fasta,
    )
    assert default_sampler.fragment_weight("gdna", "chr1", 20_000, 960, 200) == pytest.approx(
        default_sampler.fragment_weight("gdna", "chr1", 20_000, 4200, 200)
    )

    # (3) End-to-end WholeGenomeSimulator gDNA marginal: <100 bp share drops strongly under LinearThresh.
    gdna_cfg = GDNASimConfig(frag_mean=160.0, frag_std=70.0, frag_min=50, frag_max=400)
    sim_params = SimulationParams(sim_seed=31, read_length=50)
    shares_lt100 = {}
    for label, cfg in (("off", None), ("linear_thresh", lt_cfg)):
        sim = WholeGenomeSimulator(
            fasta_path, [], sim_params, gdna_cfg, genomic_refs=["chr1"], capture_config=cfg
        )
        try:
            counts = sim._accumulate_gdna_counts(15_000)
        finally:
            sim.close()
        total = sum(counts.values())
        shares_lt100[label] = sum(c for (_r, fl), c in counts.items() if fl < 100) / total
    assert shares_lt100["linear_thresh"] < shares_lt100["off"] * 0.6


def test_mean_probe_bases_matches_measured_ratios_and_keeps_gdna_length_flat(
    tmp_path: Path, optimum_fasta
):
    """Under mean_probe_bases: partly-on-probe 45% pulls at ~0.45x; longer fragment on lone probe
    dilutes as 190/320; wholly-on-probe stays flat across lengths; gDNA marginal length does not rise."""
    fasta_path, fasta = optimum_fasta
    lone = [("chr1", [(1000, 1120)])]
    tiled = [("chr1", [(4000 + 120 * i, 4000 + 120 * (i + 1))]) for i in range(8)]
    bed = _bed12(tmp_path / "mpb.bed", lone + tiled)

    cfg = CaptureConfig(
        probes=str(bed),
        probe_format="bed12",
        off_target_weight=1.0,
        binding_per_base=1000.0,
        pull_mode="mean_probe_bases",
    )
    sampler = CaptureSampler.from_config(cfg, [], {"chr1": 20_000}, fasta=fasta)

    # Partly on probes: 200 bp fragment with 90 bp (45%) on tiled exon vs 200 bp wholly on exon.
    w_part = sampler.fragment_weight("gdna", "chr1", 20_000, 4000 - 110, 200)
    w_full = sampler.fragment_weight("gdna", "chr1", 20_000, 4200, 200)
    assert (w_part - 1.0) / (w_full - 1.0) == pytest.approx(0.45, rel=1e-12)

    # Wholly on tiled probes: 450 bp vs 190 bp pull identically (ratio == 1.0).
    assert sampler.fragment_weight("gdna", "chr1", 20_000, 4100, 450) == pytest.approx(
        sampler.fragment_weight("gdna", "chr1", 20_000, 4100, 190), rel=1e-12
    )

    # Longer fragment on a lone 120-bp probe: 320 bp vs 190 bp pulls in ratio 190/320.
    w_lone_320 = sampler.fragment_weight("gdna", "chr1", 20_000, 900, 320)
    w_lone_190 = sampler.fragment_weight("gdna", "chr1", 20_000, 960, 190)
    assert (w_lone_320 - 1.0) / (w_lone_190 - 1.0) == pytest.approx(190.0 / 320.0, rel=1e-12)

    # Analytic partition invariance: sum_s H(s, w)/w == total probed bases (1080), independent of w!
    for w in (80, 160, 300, 500):
        expected = (20_000 - w + 1) * 1.0 + 1000.0 * (120 + 8 * 120)
        assert sampler.partition("gdna", "chr1", 20_000, w) == pytest.approx(expected, rel=1e-12)

    # End-to-end gDNA mean length stays essentially flat under mean_probe_bases capture.
    gdna_cfg = GDNASimConfig(frag_mean=200.0, frag_std=80.0, frag_min=80, frag_max=500)
    sim_params = SimulationParams(sim_seed=41, read_length=50)
    means = {}
    for label, c in (("off", None), ("mpb", cfg)):
        sim = WholeGenomeSimulator(
            fasta_path, [], sim_params, gdna_cfg, genomic_refs=["chr1"], capture_config=c
        )
        try:
            counts = sim._accumulate_gdna_counts(25_000)
        finally:
            sim.close()
        means[label] = sum(fl * cnt for (_r, fl), cnt in counts.items()) / sum(counts.values())
    assert abs(means["mpb"] - means["off"]) < 3.0


def test_probe_overhang_generates_flanking_intron_halo_and_clips_spliced_rna(
    tmp_path: Path, optimum_fasta
):
    """Flanking overhang delta=40 extends probes into introns on gDNA and nascent spans (producing
    an elevated flanking halo for wholly-intronic fragments at d=1..35 bp outside the exon) while
    nothing changes for the spliced transcript, and a junction probe stays contiguous on it."""
    fasta_path, fasta = optimum_fasta
    tx = _transcript("T1", [(2000, 2400), (4000, 4400)])
    nascent = _transcript("N1", [(2000, 4400)], is_synthetic=True)
    bed = _bed12(
        tmp_path / "exon_and_sj.bed",
        [
            ("chr1", [(2000, 2400)]),
            ("chr1", [(2340, 2400), (4000, 4060)]),  # SJ probe
        ],
    )

    no_oh = CaptureSampler.from_config(
        CaptureConfig(
            probes=str(bed), probe_format="bed12", binding_per_base=10.0, probe_overhang_bp=0
        ),
        [tx, nascent],
        {"chr1": 20_000},
        fasta=fasta,
    )
    with_oh = CaptureSampler.from_config(
        CaptureConfig(
            probes=str(bed), probe_format="bed12", binding_per_base=10.0, probe_overhang_bp=40
        ),
        [tx, nascent],
        {"chr1": 20_000},
        fasta=fasta,
    )

    # Wholly intronic 100 bp fragment ending 10 bp BEFORE exon 1 start (genomic [1890, 1990)):
    # d = 10 bp outside exon -> zero overlap when delta=0, 30 bp overlap with [1960, 2440) when delta=40!
    assert no_oh.fragment_weight("gdna", "chr1", 20_000, 1890, 100) == pytest.approx(1.0)
    assert with_oh.fragment_weight("gdna", "chr1", 20_000, 1890, 100) == pytest.approx(
        1.0 + 10.0 * 30
    )

    # Wholly intronic fragment 10 bp AFTER exon 1 end (genomic [2410, 2510)):
    assert no_oh.fragment_weight("gdna", "chr1", 20_000, 2410, 100) == pytest.approx(1.0)
    assert with_oh.fragment_weight("gdna", "chr1", 20_000, 2410, 100) == pytest.approx(
        1.0 + 10.0 * 30
    )

    # Deep intron (d = 200 bp outside exon: [2600, 2700)): background in both.
    assert with_oh.fragment_weight("gdna", "chr1", 20_000, 2600, 100) == pytest.approx(1.0)

    # Spliced transcript: exon 1 is [0, 400) in T1, exon 2 is [400, 800). Both outer ends of the SJ probe lie inside an
    # exon, so it stays (2340, 2400), (4000, 4060) and is contiguous on T1, [340, 460).
    for sampler in (no_oh, with_oh):
        assert sampler.fragment_weight("transcript", 0, 800, 300, 200) == pytest.approx(
            1.0 + 10.0 * 120
        )
        assert sampler.probed_bases("transcript", [0]).tolist() == [460]
    # Nascent entity spans [2000, 4400): sees the downstream overhang [2400, 2440) and the exon-2 part [4000, 4060).
    assert no_oh.probed_bases("transcript", [1]).tolist() == [460]
    assert with_oh.probed_bases("transcript", [1]).tolist() == [500]

    # Reference boundary clamping: probe at [0, 100) and [19900, 20000) clamps cleanly to [0, 20000).
    edge_bed = _bed12(tmp_path / "edge.bed", [("chr1", [(0, 100)]), ("chr1", [(19_900, 20_000)])])
    edge_sampler = CaptureSampler.from_config(
        CaptureConfig(
            probes=str(edge_bed),
            probe_format="bed12",
            probe_overhang_bp=50,
            gc_half_distance=math.inf,
        ),
        [],
        {"chr1": 20_000},
    )
    gdna_ivs = [(p.start, p.end) for p in edge_sampler.probe_intervals("gdna", "chr1")]
    assert gdna_ivs == [(0, 150), (19_850, 20_000)]

    # End-to-end gDNA simulation: flanking intron [1960, 2000) & [2400, 2440) holds strong excess.
    flank_bed = _bed12(tmp_path / "single_exon.bed", [("chr1", [(2000, 2400)])])
    sim = WholeGenomeSimulator(
        fasta_path,
        [tx],
        SimulationParams(sim_seed=53, read_length=50),
        GDNASimConfig(frag_mean=100.0, frag_std=1.0, frag_min=100, frag_max=100),
        genomic_refs=["chr1"],
        capture_config=CaptureConfig(
            probes=str(flank_bed),
            probe_format="bed12",
            binding_per_base=20.0,
            probe_overhang_bp=40,
        ),
    )
    try:
        starts = sim.capture.sample_starts(
            "gdna", "chr1", 20_000, 100, 20_000, np.random.default_rng(7)
        )
    finally:
        sim.close()
    # Fragments wholly in upstream intron ending within 40 bp of exon start: start in [1861, 1900]
    halo_upstream = int(((starts >= 1861) & (starts <= 1900)).sum())
    # Deep intron control of identical 40-bp start window far from exon: start in [10000, 10039]
    deep_control = int(((starts >= 10_000) & (starts <= 10_039)).sum())
    assert halo_upstream > max(20, deep_control * 15)


def test_central_and_partial_probe_layouts_and_design_helper(tmp_path: Path, optimum_fasta):
    """Central-only probes leave exon ends unprobed on long exons; partial-exon probes leave
    (1 - fraction) of long exons unprobed while keeping short exons below partial_min_exon_bp intact,
    and synthetic nascent entities are ignored when building merged exons."""
    _fasta_path, fasta = optimum_fasta
    # Long exon [1000, 2200) (1200 bp), short exon [4000, 4200) (200 bp), plus synthetic nascent entity.
    tx = _transcript("T1", [(1000, 2200), (4000, 4200)])
    nascent = _transcript("N1", [(1000, 4200)], is_synthetic=True)

    # Full tiling written as BED12 via design_exon_probes:
    full_probes = design_exon_probes([tx, nascent], layout="full", probe_length=120)
    assert len(full_probes) == 12  # 10 on 1200 bp exon + 2 on 200 bp exon; intron untouched!
    assert all(hi <= 2200 or lo >= 4000 for _r, lo, hi in full_probes)
    full_bed = write_bed12_probes(full_probes, tmp_path / "full.bed")

    # (1) probe_layout="central" with central_probe_bp=125:
    central_sampler = CaptureSampler.from_config(
        CaptureConfig(
            probes=str(full_bed),
            probe_format="bed12",
            binding_per_base=10.0,
            probe_layout="central",
            central_probe_bp=125,
            partial_min_exon_bp=300,
        ),
        [tx, nascent],
        {"chr1": 20_000},
        fasta=fasta,
    )
    gdna_central = sorted((p.start, p.end) for p in central_sampler.probe_intervals("gdna", "chr1"))
    # Long exon [1000, 2200) gets one centered 125 bp probe [1537, 1662); short 200 bp exon keeps its two tiles.
    assert gdna_central == [(1537, 1662), (4000, 4120), (4120, 4200)]

    # Fragments of 200 bp crossing EITHER boundary of the 1200 bp exon have ZERO probe overlap!
    assert central_sampler.fragment_weight("gdna", "chr1", 20_000, 900, 200) == pytest.approx(1.0)
    assert central_sampler.fragment_weight("gdna", "chr1", 20_000, 2100, 200) == pytest.approx(1.0)
    # Interior fragment over the central probe is strongly captured:
    central_strength = float(central_sampler.probe_strengths()[0])
    assert central_sampler.fragment_weight("gdna", "chr1", 20_000, 1500, 200) == pytest.approx(
        1.0 + 10.0 * 125 * central_strength, rel=1e-12
    )

    # Empirical draw on the long exon: captured starts lie strictly in the interior, zero excess at ends.
    draws = central_sampler.sample_starts(
        "gdna", "chr1", 20_000, 200, 20_000, np.random.default_rng(5)
    )
    long_exon_interior = int(((draws >= 1000) & (draws + 200 <= 2200)).sum())
    long_exon_boundaries = int(
        (((draws < 1000) & (draws + 200 > 1000)) | ((draws < 2200) & (draws + 200 > 2200))).sum()
    )
    assert long_exon_interior > 30 * max(1, long_exon_boundaries)

    # (2) probe_layout="partial" with probe_coverage_fraction=0.3, partial_min_exon_bp=300:
    partial_sampler = CaptureSampler.from_config(
        CaptureConfig(
            probes=str(full_bed),
            probe_format="bed12",
            binding_per_base=10.0,
            probe_layout="partial",
            probe_coverage_fraction=0.3,
            partial_min_exon_bp=300,
        ),
        [tx, nascent],
        {"chr1": 20_000},
        fasta=fasta,
    )
    gdna_partial = sorted((p.start, p.end) for p in partial_sampler.probe_intervals("gdna", "chr1"))
    # Long 1200 bp exon -> 360 bp somewhere on it; short 200 bp exon keeps its two tiles.
    (lo, hi), *short = gdna_partial
    assert short == [(4000, 4120), (4120, 4200)]
    assert hi - lo == 360 and 1000 < lo and hi < 2200
    assert partial_sampler.fragment_weight("gdna", "chr1", 20_000, lo + 80, 200) > 1000.0
    off = 1000 if lo - 1000 > 2200 - hi else 2000
    assert partial_sampler.fragment_weight("gdna", "chr1", 20_000, off, 200) == pytest.approx(1.0)

    # (3) Standalone design_exon_probes central & variable-fraction partial round-trip through BED12:
    c_probes = design_exon_probes(
        [tx, nascent], layout="central", probe_length=125, min_partial_exon_bp=300
    )
    assert ("chr1", 1537, 1662) in c_probes
    many_txs = [_transcript(f"M{i}", [(1000 * i, 1000 * i + 800)]) for i in range(40)]
    var_partial = design_exon_probes(
        many_txs, layout="partial", probe_length=800, coverage_fraction=(0.2, 0.8), seed=9
    )
    widths = [hi - lo for _r, lo, hi in var_partial]
    assert len(widths) == 40
    assert min(widths) >= 160 and max(widths) <= 640
    assert len(set(widths)) > 10  # genuine per-exon coverage continuum


@pytest.mark.parametrize("dist", ["gamma", "lognormal"])
def test_stochastic_per_probe_strengths_match_target_mean_and_variance(tmp_path: Path, dist: str):
    """Gamma and LogNormal per-probe strength multipliers have mean 1.0, relative variance V=0.5,
    strictly positive finite values, deterministic seed reproducibility, shared strength across split
    probe blocks, and multiplicative composition with GC strength."""
    n_probes = 2_000
    target_v = 0.5
    rows = [("chr1", [(i * 150, i * 150 + 120)]) for i in range(n_probes)]
    bed = _bed12(tmp_path / f"{dist}.bed", rows)
    ref_len = n_probes * 150 + 200

    cfg = CaptureConfig(
        probes=str(bed),
        probe_format="bed12",
        gc_half_distance=math.inf,
        strength_distribution=dist,
        strength_variance=target_v,
        strength_seed=101,
    )
    s1 = CaptureSampler.from_config(cfg, [], {"chr1": ref_len})
    s2 = CaptureSampler.from_config(cfg, [], {"chr1": ref_len})
    s_other = CaptureSampler.from_config(
        CaptureConfig(
            probes=str(bed),
            probe_format="bed12",
            gc_half_distance=math.inf,
            strength_distribution=dist,
            strength_variance=target_v,
            strength_seed=202,
        ),
        [],
        {"chr1": ref_len},
    )

    vals = s1.probe_strengths()
    np.testing.assert_array_equal(vals, s2.probe_strengths())
    assert not np.allclose(vals, s_other.probe_strengths())
    assert len(vals) == n_probes
    assert np.isfinite(vals).all() and (vals > 0.0).all()

    emp_mean = float(vals.mean())
    emp_var = float(vals.var(ddof=1))
    # 5-sigma sampling tolerance on N=2000 draws:
    se_mean = math.sqrt(target_v / n_probes)
    assert abs(emp_mean - 1.0) < 5.0 * se_mean
    assert abs(emp_var - target_v) < 0.12

    if dist == "lognormal":
        sigma = math.sqrt(math.log1p(target_v))
        log_vals = np.log(vals)
        assert abs(float(log_vals.mean()) - (-0.5 * sigma * sigma)) < 5.0 * sigma / math.sqrt(
            n_probes
        )
        assert abs(float(log_vals.std(ddof=1)) - sigma) < 0.05


def test_stochastic_strength_multiplies_gc_and_shares_across_split_probe(tmp_path: Path):
    """A split probe across a splice junction draws ONE multiplier shared across both blocks, and
    when GC bias is active the realized strength is exactly gc_strength * multiplier."""
    # 60 bp GC + 60 bp AT -> joined GC = 0.50
    seq = "A" * 100 + "GC" * 30 + "A" * 240 + "AT" * 30 + "A" * 540
    fasta_path = write_fasta_sequences(tmp_path / "split.fa", {"chr1": seq})
    bed = _bed12(tmp_path / "split.bed", [("chr1", [(100, 160), (400, 460)])])
    tx = _transcript("T", [(0, 160), (400, 1000)])

    with pysam.FastaFile(str(fasta_path)) as fasta:
        no_gc = CaptureSampler.from_config(
            CaptureConfig(
                probes=str(bed),
                probe_format="bed12",
                gc_half_distance=math.inf,
                strength_distribution="gamma",
                strength_variance=0.5,
                strength_seed=17,
            ),
            [tx],
            {"chr1": len(seq)},
            fasta=fasta,
        )
        with_gc = CaptureSampler.from_config(
            CaptureConfig(
                probes=str(bed),
                probe_format="bed12",
                gc_optimum=0.55,
                gc_half_distance=0.21,
                strength_distribution="gamma",
                strength_variance=0.5,
                strength_seed=17,
            ),
            [tx],
            {"chr1": len(seq)},
            fasta=fasta,
        )

    mult = float(no_gc.probe_strengths()[0])
    expected_gc = gc_strength(0.5, with_gc.config)
    assert float(with_gc.probe_strengths()[0]) == pytest.approx(expected_gc * mult, rel=1e-12)
    gdna_parts = with_gc.probe_intervals("gdna", "chr1")
    tx_parts = with_gc.probe_intervals("transcript", 0)
    assert len(gdna_parts) == 2 and gdna_parts[0].strength == gdna_parts[1].strength
    assert len(tx_parts) == 1 and tx_parts[0].strength == gdna_parts[0].strength


def test_combined_physical_kit_composability(tmp_path: Path, optimum_fasta):
    """All four physical regimes compose cleanly in one WholeGenomeSimulator run:
    pull_mode="linear_thresh" (u0=35, b=240) + probe_overhang_bp=40 + partial long-exon probes + Gamma(V=0.5)."""
    fasta_path, fasta = optimum_fasta
    short_tx = _transcript("SHORT", [(1000, 1150)], abundance=100.0)
    long_tx = _transcript("LONG", [(4000, 5200)], abundance=100.0)
    probes = design_exon_probes([short_tx, long_tx], layout="full", probe_length=120)
    bed = write_bed12_probes(probes, tmp_path / "kit.bed")

    cfg = CaptureConfig(
        probes=str(bed),
        probe_format="bed12",
        off_target_weight=1.0,
        binding_per_base=10.0,
        pull_mode="linear_thresh",
        overlap_threshold_bp=35.0,
        overlap_saturation_bp=240.0,
        probe_overhang_bp=40,
        probe_layout="partial",
        probe_coverage_fraction=0.5,
        partial_min_exon_bp=300,
        strength_distribution="gamma",
        strength_variance=0.5,
        strength_seed=7,
    )
    sim = WholeGenomeSimulator(
        fasta_path,
        [short_tx, long_tx],
        SimulationParams(
            sim_seed=19, frag_mean=180.0, frag_std=60.0, frag_min=60, frag_max=360, read_length=50
        ),
        GDNASimConfig(frag_mean=180.0, frag_std=60.0, frag_min=60, frag_max=360),
        genomic_refs=["chr1"],
        capture_config=cfg,
    )
    try:
        # The short 150 bp exon keeps its two tiles, and their outer ends reach 40 bp on. The long 1200 bp exon gets one
        # probe over half of it, whose ends lie inside the exon and stay.
        *short, (lo, hi) = sorted(
            (p.start, p.end) for p in sim.capture.probe_intervals("gdna", "chr1")
        )
        assert short == [(960, 1120), (1120, 1190)]
        assert hi - lo == 600 and 4000 < lo and hi < 5200
        assert len(sim.capture.probe_strengths()) == 3
        assert np.isfinite(sim.capture.probe_strengths()).all()
        assert (sim.capture.probe_strengths() > 0.0).all()

        # Flanking halo on the upstream side of SHORT ([960, 1000)) with u=40 > u0=35:
        assert sim.capture.fragment_weight("gdna", "chr1", 20_000, 900, 100) > 1.0
        # What the partial probe leaves out of LONG is strictly background:
        off = 4000 if lo - 4000 > 5200 - hi else 5000
        assert sim.capture.fragment_weight("gdna", "chr1", 20_000, off, 200) == pytest.approx(1.0)
        # End-to-end simulation completes cleanly and emits requested counts:
        r1, r2, bam = sim.simulate_and_write(
            tmp_path / "out", n_rna=200, n_gdna=200, oracle_bam=True
        )
        assert r1.is_file() and r2.is_file() and bam is not None and bam.is_file()
    finally:
        sim.close()


# ── 4. Probe geometry: what a layout and an overhang leave alone ─────────────────────────────────


def _sampler(bed: Path, transcripts, **config) -> CaptureSampler:
    """A sampler over 20 kb whose probes all bind alike."""
    return CaptureSampler.from_config(
        CaptureConfig(probes=str(bed), gc_half_distance=math.inf, **config),
        list(transcripts),
        {"chr1": 20_000},
    )


def _parts(sampler: CaptureSampler, space: str = "gdna", key: int | str = "chr1"):
    return sorted((p.start, p.end) for p in sampler.probe_intervals(space, key))


CROPPED = [
    dict(probe_layout="central", central_probe_bp=120),
    dict(probe_layout="partial", probe_coverage_fraction=0.25),
]


@pytest.mark.parametrize("layout", CROPPED)
def test_an_exon_below_the_minimum_keeps_its_tiles_apart(tmp_path: Path, layout: dict):
    """A 480 bp exon under four tiles of 120 bp, below a minimum of 600. A fragment of 300 bp over it overlaps one tile
    by 120 bases at most. Were the tiles fused it would overlap 300. The long exon beside it gets its one probe."""
    tx = _transcript("T", [(1000, 1480), (3000, 4000)])
    tiles = [[(1000 + 120 * i, 1120 + 120 * i)] for i in range(4)]
    tiles += [[(3000 + 120 * i, 3120 + 120 * i)] for i in range(8)]
    bed = _bed12(tmp_path / "tiles.bed", [("chr1", blocks) for blocks in tiles])
    as_is = _sampler(bed, [tx])
    cropped = _sampler(bed, [tx], partial_min_exon_bp=600, **layout)
    assert _parts(cropped)[:4] == _parts(as_is)[:4] == [tile[0] for tile in tiles[:4]]
    assert len(_parts(cropped)) == 5
    for start in range(800, 1500, 25):
        weight = cropped.fragment_weight("gdna", "chr1", 20_000, start, 300)
        assert weight == as_is.fragment_weight("gdna", "chr1", 20_000, start, 300) <= 1201.0
    assert cropped.fragment_weight("gdna", "chr1", 20_000, 1050, 300) == 1201.0


@pytest.mark.parametrize("layout", CROPPED)
def test_a_probe_over_a_junction_of_short_exons_stays_whole(tmp_path: Path, layout: dict):
    """A probe of 60 and 60 bases over a junction. Both exons are below the minimum, so on the spliced transcript it is one
    part of 120. gDNA binds the better half."""
    tx = _transcript("T", [(1000, 1100), (1500, 1600)])
    bed = _bed12(tmp_path / "junction.bed", [("chr1", [(1040, 1100), (1500, 1560)])])
    for sampler in (_sampler(bed, [tx]), _sampler(bed, [tx], partial_min_exon_bp=600, **layout)):
        assert _parts(sampler, "transcript", 0) == [(40, 160)]
        assert sampler.fragment_weight("transcript", 0, 200, 40, 120) == 1201.0
        assert sampler.fragment_weight("gdna", "chr1", 20_000, 1020, 120) == 601.0
        assert len(sampler.probe_strengths()) == 1


@pytest.mark.parametrize("layout", CROPPED)
def test_a_probe_over_exons_of_both_kinds_keeps_what_lies_on_the_shorter(
    tmp_path: Path, layout: dict
):
    """Probes over the junctions of a short exon, a long one and a short one. Each keeps its part on the short exon. On the
    long exon its own one probe stands alone, and it stands once. So nothing binds at the long exon's ends."""
    tx = _transcript("T", [(1000, 1100), (2000, 2800), (4000, 4100)])
    junctions = [[(1040, 1100), (2000, 2060)], [(2740, 2800), (4000, 4060)]]
    bed = _bed12(tmp_path / "junctions.bed", [("chr1", blocks) for blocks in junctions])
    sampler = _sampler(bed, [tx], partial_min_exon_bp=600, **layout)
    first, (lo, hi), last = _parts(sampler)
    assert (first, last) == ((1040, 1100), (4000, 4060))
    assert 2000 < lo < hi < 2800 and hi - lo == (120 if "central_probe_bp" in layout else 200)
    if "central_probe_bp" in layout:
        for end in (2000, 2800):
            assert sampler.fragment_weight("gdna", "chr1", 20_000, end - 50, 100) == 1.0


def _tiled_exon() -> tuple[Transcript, Transcript, list[tuple[int, int]]]:
    """A 480 bp exon under four tiles, one of 300 bp far from it, and the gene's nascent span."""
    exons = [(2000, 2480), (6000, 6300)]
    nascent = _transcript("N", [(2000, 6300)], is_synthetic=True)
    return _transcript("T", exons), nascent, [(2000 + 120 * i, 2120 + 120 * i) for i in range(4)]


def test_an_overhang_widens_no_tile_inside_an_exon(tmp_path: Path):
    """Only the two outer ends of the tiled exon reach on. A fragment inside the exon is pulled as without an overhang,
    at the seams between tiles too, and one beside the exon is pulled by the overhang."""
    tx, nascent, tiles = _tiled_exon()
    bed = _bed12(tmp_path / "tiles.bed", [("chr1", [tile]) for tile in tiles])
    bare = _sampler(bed, [tx, nascent])
    reach = _sampler(bed, [tx, nascent], probe_overhang_bp=40)
    assert _parts(reach) == [(1960, 2120), (2120, 2240), (2240, 2360), (2360, 2520)]
    for width in (60, 100, 165, 200, 300, 480):
        for start in range(2000, 2480 - width + 1):
            weight = bare.fragment_weight("gdna", "chr1", 20_000, start, width)
            assert reach.fragment_weight("gdna", "chr1", 20_000, start, width) == weight
    for start in (1900, 2480):  # the hundred bases on either side of the exon
        assert bare.fragment_weight("gdna", "chr1", 20_000, start, 100) == 1.0
        assert reach.fragment_weight("gdna", "chr1", 20_000, start, 100) == 401.0
    designed = design_exon_probes([tx, nascent], probe_length=120, overhang_bp=40)
    assert [(lo, hi) for _, lo, hi in designed[:4]] == _parts(reach)


@pytest.mark.parametrize("overhang", [0, 20, 40, 60, 5000])
def test_an_overhang_ends_where_the_next_exon_begins(tmp_path: Path, overhang: int):
    """An intron of 40 bases, and a probe on the exon before it. However far the overhang reaches it covers no base of the
    next exon, so the spliced transcript holds the probe alone. gDNA and the nascent span hold the overhang too."""
    tx = _transcript("T", [(1000, 1100), (1140, 1240)])
    nascent = _transcript("N", [(1000, 1240)], is_synthetic=True)
    bed = _bed12(tmp_path / "one.bed", [("chr1", [(1000, 1100)])])
    sampler = _sampler(bed, [tx, nascent], probe_overhang_bp=overhang)
    assert _parts(sampler, "transcript", 0) == [(0, 100)]
    right = min(overhang, 40)
    assert _parts(sampler) == [(max(1000 - overhang, 0), 1100 + right)]
    assert _parts(sampler, "transcript", 1) == [(0, 100 + right)]
    designed = design_exon_probes(
        [tx, nascent], probe_length=120, overhang_bp=overhang, ref_lengths={"chr1": 20_000}
    )
    last = min(1240 + overhang, 20_000)
    assert designed == [
        ("chr1", max(1000 - overhang, 0), 1100 + right),
        ("chr1", 1140 - right, last),
    ]


def test_an_overhang_changes_nothing_for_any_annotated_transcript(tmp_path: Path):
    """Random transcripts of both strands that overlap, with introns shorter than the overhang, and random probes of one
    block or two, on exons and off them. What an overhang adds lies outside every exon and every probe and within its reach of
    a probe. Every annotated transcript is pulled as without one."""
    rng = np.random.default_rng(11)
    added = 0
    for case in range(60):
        transcripts = []
        for k in range(4):
            cuts = np.sort(rng.choice(np.arange(200, 3000), 2 * int(rng.integers(1, 5)), False))
            exons = [(int(a), int(b)) for a, b in cuts.reshape(-1, 2)]
            strand = Strand.NEG if rng.random() < 0.5 else Strand.POS
            transcripts.append(_transcript(f"T{k}", exons, strand=strand))
        rows = []
        for _ in range(8):
            lo = int(rng.integers(0, 2900))
            blocks = [(lo, lo + int(rng.integers(20, 120)))]
            if rng.random() < 0.3:
                far = blocks[0][1] + int(rng.integers(1, 300))
                blocks.append((far, far + 60))
            rows.append(("chr1", blocks))
        bed = _bed12(tmp_path / f"{case}.bed", rows)
        reach = int(rng.integers(1, 150))
        bare = _sampler(bed, transcripts)
        wide = _sampler(bed, transcripts, probe_overhang_bp=reach)
        for t in range(len(transcripts)):
            assert _parts(wide, "transcript", t) == _parts(bare, "transcript", t)
        held, near, covered = (np.zeros(20_000, bool) for _ in range(3))
        for t in transcripts:
            for exon in t.exons:
                held[exon.start : exon.end] = True
        for lo, hi in _parts(bare):
            held[lo:hi] = True
            near[max(lo - reach, 0) : hi + reach] = True
        for lo, hi in _parts(wide):
            covered[lo:hi] = True
        beyond = covered.copy()
        for lo, hi in _parts(bare):
            beyond[lo:hi] = False
        assert not (beyond & held).any() and not (beyond & ~near).any()
        added += int(beyond.sum())
    assert added > 5000


def test_an_overhang_leaves_a_probe_its_strength(tmp_path: Path):
    """A probe binds as its own sequence does. The intron beside the exon is all GC, and an overhang into it does not make
    the probe a GC-rich one."""
    exon = _optimum_sequence(200)
    genome = "G" * 1000 + exon + "G" * 1000
    path = write_fasta_sequences(tmp_path / "gc.fa", {"chr1": genome})
    bed = _bed12(tmp_path / "p.bed", [("chr1", [(1000, 1200)])])
    tx = _transcript("T", [(1000, 1200)])
    with pysam.FastaFile(str(path)) as fasta:
        for overhang in (0, 100):
            config = CaptureConfig(probes=str(bed), probe_overhang_bp=overhang)
            sampler = CaptureSampler.from_config(config, [tx], {"chr1": 2200}, fasta=fasta)
            assert sampler.probe_strengths() == pytest.approx([1.0])
            assert sampler.fragment_weight("transcript", 0, 200, 0, 200) == pytest.approx(2001.0)
            assert _parts(sampler) == [(1000 - overhang, 1200 + overhang)]


def test_a_partial_probe_lies_anywhere_in_its_exon(tmp_path: Path):
    """Where a partial probe lies is drawn, in the sampler and in the designer: at the left end of an exon no more often
    than at the right, so on neither strand always at the 5' end. The seed fixes the draw."""
    exons = [(1000 * i, 1000 * i + 800) for i in range(1, 400)]
    transcripts = [_transcript(f"T{i}", [exon]) for i, exon in enumerate(exons)]
    bed = _bed12(tmp_path / "full.bed", [("chr1", [exon]) for exon in exons])

    def sampled(seed: int) -> np.ndarray:
        config = CaptureConfig(
            probes=str(bed),
            gc_half_distance=math.inf,
            probe_layout="partial",
            probe_coverage_fraction=0.25,
            layout_seed=seed,
        )
        sampler = CaptureSampler.from_config(config, transcripts, {"chr1": 500_000})
        return np.array(_parts(sampler))

    def designed(seed: int) -> np.ndarray:
        probes = design_exon_probes(
            transcripts, layout="partial", probe_length=800, coverage_fraction=0.25, seed=seed
        )
        return np.array([probe[1:] for probe in probes])

    for draw in (sampled, designed):
        parts = draw(3)
        offset = parts[:, 0] - np.array(exons)[:, 0]
        assert (parts[:, 1] - parts[:, 0] == 200).all()
        assert (0 <= offset).all() and (offset <= 600).all()
        # uniform over 0..600: the mean's standard error is 8.7 over 399 exons
        assert abs(offset.mean() - 300.0) < 40.0 and offset.min() < 15 and offset.max() > 585
        np.testing.assert_array_equal(draw(3), parts)
        assert (draw(4) != parts).any()


def test_the_probed_bases_of_a_fragment_count_together(tmp_path: Path):
    """Under ``linear_thresh`` a fragment is read by all its probed bases, whichever probes hold them. Two stubs of 30
    bases that meet at a splice junction pass a threshold of 35, which neither does on gDNA."""
    tx = _transcript("T", [(1000, 1100), (1500, 1600)])
    bed = _bed12(tmp_path / "stubs.bed", [("chr1", [(1070, 1100)]), ("chr1", [(1500, 1530)])])
    sampler = _sampler(
        bed,
        [tx],
        pull_mode="linear_thresh",
        overlap_threshold_bp=35.0,
        overlap_saturation_bp=240.0,
    )
    assert sampler.fragment_weight("transcript", 0, 200, 40, 120) == pytest.approx(1.0 + 10.0 * 25)
    assert sampler.fragment_weight("gdna", "chr1", 20_000, 1000, 120) == 1.0


def test_the_strengths_of_an_exons_tiles_average_out(tmp_path: Path):
    """``strength_variance`` is that of one probe. Each tile draws its own, so the pull inside an exon under ``m`` tiles
    varies from exon to exon by about ``V / m``."""
    variance, widths = 0.5, {}
    for tiles in (1, 4):
        exons = [(1000 * i, 1000 * i + 480) for i in range(1, 1500)]
        size = 480 // tiles
        rows = [
            ("chr1", [(lo + size * k, lo + size * (k + 1))])
            for lo, _ in exons
            for k in range(tiles)
        ]
        bed = _bed12(tmp_path / f"{tiles}.bed", rows)
        config = CaptureConfig(
            probes=str(bed),
            gc_half_distance=math.inf,
            pull_mode="mean_probe_bases",
            strength_distribution="gamma",
            strength_variance=variance,
        )
        sampler = CaptureSampler.from_config(config, [], {"chr1": 2_000_000})
        pull = sampler.probe_strengths().reshape(-1, tiles).mean(axis=1)
        over = [sampler.fragment_weight("gdna", "chr1", 2_000_000, lo, 480) for lo, _ in exons[:20]]
        np.testing.assert_allclose(over, 1.0 + 10.0 * pull[:20], rtol=1e-12)
        widths[tiles] = pull.var() / pull.mean() ** 2
    assert widths[1] == pytest.approx(variance, rel=0.2)
    assert widths[4] == pytest.approx(variance / 4, rel=0.2)


# ── 5. Strict validation and refusal tests ──────────────────────────────────────────────────────


@pytest.mark.parametrize(
    "bad_kwargs",
    [
        dict(pull_mode="unknown"),
        dict(pull_mode="max_overlap", overlap_threshold_bp=10.0),
        dict(pull_mode="max_overlap", overlap_saturation_bp=200.0),
        dict(pull_mode="mean_probe_bases", overlap_threshold_bp=10.0),
        dict(pull_mode="mean_probe_bases", overlap_saturation_bp=200.0),
        dict(pull_mode="linear_thresh"),  # missing saturation
        dict(pull_mode="linear_thresh", overlap_threshold_bp=-1.0, overlap_saturation_bp=200.0),
        dict(pull_mode="linear_thresh", overlap_threshold_bp=35.0, overlap_saturation_bp=35.0),
        dict(pull_mode="linear_thresh", overlap_threshold_bp=50.0, overlap_saturation_bp=40.0),
        dict(pull_mode="linear_thresh", overlap_threshold_bp=math.nan, overlap_saturation_bp=200.0),
        dict(pull_mode="linear_thresh", overlap_threshold_bp=35.0, overlap_saturation_bp=math.inf),
        dict(probe_overhang_bp=-5),
        dict(probe_overhang_bp=True),
        dict(probe_layout="unknown"),
        dict(probe_layout="as_is", probe_coverage_fraction=0.5),
        dict(probe_layout="as_is", central_probe_bp=120),
        dict(probe_layout="as_is", partial_min_exon_bp=300),
        dict(probe_layout="central"),  # neither width nor fraction
        dict(probe_layout="central", central_probe_bp=0),
        dict(probe_layout="central", central_probe_bp=True),
        dict(probe_layout="central", probe_coverage_fraction=0.0),
        dict(probe_layout="central", probe_coverage_fraction=1.5),
        dict(probe_layout="partial"),  # missing fraction
        dict(probe_layout="partial", probe_coverage_fraction=0.3, central_probe_bp=120),
        dict(probe_layout="partial", probe_coverage_fraction=0.3, partial_min_exon_bp=-1),
        dict(strength_distribution="exponential"),
        dict(strength_distribution="none", strength_variance=0.5),
        dict(strength_distribution="gamma"),  # missing variance
        dict(strength_distribution="gamma", strength_variance=0.0),
        dict(strength_distribution="lognormal", strength_variance=-0.2),
        dict(strength_distribution="lognormal", strength_variance=math.inf),
        dict(strength_seed=-1),
        dict(strength_seed=True),
        dict(layout_seed=-1),
        dict(layout_seed=True),
    ],
)
def test_invalid_capture_config_is_refused(tmp_path: Path, bad_kwargs: dict):
    bed = _bed12(tmp_path / "p.bed", [("chr1", [(100, 220)])])
    cfg = CaptureConfig(
        probes=str(bed), probe_format="bed12", gc_half_distance=math.inf, **bad_kwargs
    )
    with pytest.raises(ValueError):
        CaptureSampler.from_config(cfg, [], {"chr1": 1000})


@pytest.mark.parametrize(
    "bad_kwargs",
    [
        dict(layout="bad"),
        dict(probe_length=0),
        dict(probe_length=True),
        dict(overhang_bp=-1),
        dict(capture_fraction=-0.1),
        dict(capture_fraction=1.1),
        dict(layout="full", coverage_fraction=0.5),
        dict(layout="full", min_partial_exon_bp=100),
        dict(layout="partial"),
        dict(layout="partial", coverage_fraction=0.0),
        dict(layout="partial", coverage_fraction=(0.6, 0.3)),
        dict(layout="partial", coverage_fraction=(0.0, 0.5)),
        dict(seed=-1),
    ],
)
def test_invalid_design_exon_probes_args_refused(bad_kwargs: dict):
    tx = _transcript("T", [(0, 1000)])
    with pytest.raises(ValueError):
        design_exon_probes([tx], **bad_kwargs)
