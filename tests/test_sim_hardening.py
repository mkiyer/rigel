"""Regression tests for simulator hardening:
- direct segment-weighted gDNA level sampling, weight propagation, and small-shape underflow;
- full IUPAC complement table with no NUL bytes;
- probe-relative contiguity when projecting probes across alternative splice sites;
- upper-tail precision in ``window_law``, pure-gDNA runs with short transcripts,
  linear-time ``_run_landscape``, zero-mass ``sample_starts``, empty BED12 ``blockCount``,
  and failure-safe ``_write_sharded`` cleanup.
"""

from __future__ import annotations

import gzip
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pysam
import pytest
from scipy.special import log_ndtr
from scipy.stats import chi2

from rigel.sim import genome as sim_genome
from rigel.sim import wgs_engine
from rigel.sim.capture import CaptureConfig, CaptureSampler
from rigel.sim.capture.sampler import ProbeInterval
from rigel.sim.genome import MutableGenome, reverse_complement
from rigel.sim.intervals import clip_blocks_to_transcript
from rigel.sim.read_name import parse_origin
from rigel.sim.sampling import window_law
from rigel.sim.wgs_config import GDNASimConfig, SimulationParams
from rigel.sim.wgs_engine import WholeGenomeSimulator, _LevelField
from rigel.transcript import Transcript
from rigel.types import Interval, Strand

from _index_builder import write_fasta_sequences


def _make_transcript(
    t_id: str,
    exons: list[tuple[int, int]],
    *,
    ref: str = "chr1",
    strand: Strand = Strand.POS,
    abundance: float = 0.0,
) -> Transcript:
    tx = Transcript(
        ref=ref,
        strand=strand,
        exons=[Interval(s, e) for s, e in exons],
        t_id=t_id,
        g_id=f"g_{t_id}",
        g_name=f"g_{t_id}",
        abundance=abundance,
    )
    tx.length = tx.compute_length()
    return tx


# ── 1. gDNA level field: direct sampling, propagation, and small-shape underflow ────────────────


def test_gdna_level_field_exact_agreement_with_brute_force_enumeration():
    """Segment-weighted ``partition_array`` and ``sample_starts`` must match brute-force
    enumeration over every start, with capture on/off, unknown-base masks spanning segment
    boundaries, and segments whose realized level underflowed to 0.
    """
    seq_len = 1_000
    segment = 100
    frag_len = 80
    levels = np.array([2.5, 0.0, 0.4, 8.0, 1.2, 0.0, 3.1, 0.7, 5.0, 0.2], dtype=np.float64)
    probes = [ProbeInterval(150, 270, 1.0), ProbeInterval(610, 730, 0.5)]
    n_runs = [(85, 115), (650, 665)]  # first N run crosses the segment 0/1 boundary

    for enabled, off_w in [(True, 1.0), (True, 0.0), (False, 1.0)]:
        cfg = CaptureConfig(
            probes="unused",
            probe_format="transcript",
            off_target_weight=off_w,
            binding_per_base=10.0,
        )
        sampler = CaptureSampler(
            cfg, transcripts=(), ref_lengths={"chr1": seq_len}, enabled=enabled
        )
        sampler._gdna_intervals = {"chr1": list(probes)}
        sampler.mask_unknown("gdna", "chr1", n_runs)

        eff_len = seq_len - frag_len + 1
        brute = np.array(
            [
                levels[s // segment] * sampler.fragment_weight("gdna", "chr1", seq_len, s, frag_len)
                for s in range(eff_len)
            ],
            dtype=np.float64,
        )
        got_part = sampler.partition_array(
            "gdna",
            ["chr1"],
            np.array([seq_len], dtype=np.int64),
            frag_len,
            segment_weights={"chr1": (segment, levels)},
        )[0]
        assert got_part == pytest.approx(float(brute.sum()), rel=1e-12, abs=1e-9)

        n_draws = 200_000
        starts = sampler.sample_starts(
            "gdna",
            "chr1",
            seq_len,
            frag_len,
            n_draws,
            np.random.default_rng(17),
            segment_weights=(segment, levels),
        )
        assert len(starts) == n_draws
        assert (brute[starts] > 0.0).all(), "drew a start with zero weight (masked or zero-level)"

        obs = np.bincount(starts, minlength=eff_len)
        exp = n_draws * brute / brute.sum()
        live = exp >= 5.0
        stat = float(((obs[live] - exp[live]) ** 2 / exp[live]).sum())
        dof = int(live.sum()) - 1
        assert chi2.sf(stat, dof) > 1e-3, (enabled, off_w, stat, dof)


@pytest.mark.parametrize("level_size", [0.02, 0.1, 0.5])
def test_gdna_level_field_small_level_size_sparse_capture_single_pass(tmp_path, level_size):
    """Small ``level_size`` with sparse capture must never collapse into rejection thinning
    or repeatedly recompute ``binding_landscape``."""
    g = MutableGenome(200_000, seed=4, name="chr1")
    g.edit(50_000, "N" * 500)
    fasta = write_fasta_sequences(tmp_path / "genome.fa", {"chr1": g.seq})
    # Sparse panel: a single 120-bp probe in a 200-kb chromosome
    bed = tmp_path / "panel.bed"
    bed.write_text("chr1\t10000\t10120\tp1\t0\t+\t10000\t10120\t0\t1\t120\t0\n")

    tx = _make_transcript("T1", [(10_000, 10_500)], abundance=10.0)
    sim = WholeGenomeSimulator(
        fasta,
        [tx],
        SimulationParams(
            sim_seed=19, frag_mean=200, frag_std=30, frag_min=100, frag_max=300, read_length=50
        ),
        GDNASimConfig(
            frag_mean=200,
            frag_std=30,
            frag_min=100,
            frag_max=300,
            level_size=level_size,
            level_segment=1_000,
        ),
        genomic_refs=["chr1"],
        capture_config=CaptureConfig(
            probes=str(bed), probe_format="bed12", off_target_weight=0.01, binding_per_base=50.0
        ),
    )

    calls: list[int] = []
    orig_landscape = sim.capture.binding_landscape

    def counting_landscape(space, key, seq_len, frag_len):
        calls.append(int(frag_len))
        return orig_landscape(space, key, seq_len, frag_len)

    sim.capture.binding_landscape = counting_landscape
    t0 = time.monotonic()
    try:
        r1, _, _ = sim.simulate_and_write(
            tmp_path / f"out_{level_size}", n_rna=0, n_gdna=5_000, oracle_bam=False
        )
    finally:
        sim.close()
    elapsed = time.monotonic() - t0
    assert elapsed < 5.0
    # At most one binding_landscape call per distinct fragment length drawn
    assert len(calls) == len(set(calls))
    with gzip.open(r1, "rt") as fh:
        n_reads = sum(1 for line in fh if line.startswith("@"))
    assert n_reads == 5_000


def test_gdna_level_field_underflow_at_small_size_across_300k_segments():
    """At tiny ``level_size`` across 300k segments, individual Gamma draws underflow to 0.0;
    initialization and sampling must handle that cleanly while rejecting all-zero draws."""
    sim = WholeGenomeSimulator.__new__(WholeGenomeSimulator)
    sim._rng = np.random.default_rng(7)
    sim.genomic_refs = ("chr1",)
    segment = 1_000
    n_segments = 300_000
    sim._gdna_ref_lengths = [n_segments * segment]
    sim._gdna_level_field = {}
    sim._init_gdna_level_field(0.01, segment)

    levels = sim._gdna_level_field["chr1"].levels
    assert len(levels) == n_segments
    assert (levels == 0.0).any(), "expected individual segment underflows at level_size=0.01"
    assert float(levels.sum()) > 0.0

    sampler = CaptureSampler.disabled((), {"chr1": n_segments * segment})
    starts = sampler.sample_starts(
        "gdna",
        "chr1",
        n_segments * segment,
        200,
        10_000,
        np.random.default_rng(11),
        segment_weights=(segment, levels),
    )
    assert len(starts) == 10_000
    assert (levels[starts // segment] > 0.0).all()

    # All-zero field must still be rejected cleanly
    sim_zero = WholeGenomeSimulator.__new__(WholeGenomeSimulator)
    sim_zero._rng = np.random.default_rng(0)
    sim_zero.genomic_refs = ("chr1",)
    sim_zero._gdna_ref_lengths = [segment]
    sim_zero._gdna_level_field = {}
    with pytest.raises(ValueError, match="all-zero"):
        sim_zero._init_gdna_level_field(1e-6, segment)


def test_gdna_level_field_preserves_allocated_pool_chromosome_and_length(tmp_path):
    """A change in local start intensity preserves the draw that selected its reference and length."""
    g_a = MutableGenome(20_000, seed=1, name="chrA")
    g_b = MutableGenome(20_000, seed=2, name="chrB")
    fasta = write_fasta_sequences(tmp_path / "genome.fa", {"chrA": g_a.seq, "chrB": g_b.seq})
    # Put one 120-bp probe well inside segment 2 ([2000, 3000)) of chrA so every overlapping
    # fragment start (up to frag_max=360) also lies in segment 2.
    bed = tmp_path / "panel.bed"
    bed.write_text("chrA\t2500\t2620\tp1\t0\t+\t2500\t2620\t0\t1\t120\t0\n")

    tx = _make_transcript("T1", [(15_000, 16_000)], ref="chrA", abundance=10.0)
    params = SimulationParams(
        sim_seed=3, frag_mean=200, frag_std=40, frag_min=80, frag_max=350, read_length=50
    )
    gdna_cfg = GDNASimConfig(frag_mean=180, frag_std=50, frag_min=60, frag_max=360)
    capture_cfg = CaptureConfig(
        probes=str(bed), probe_format="bed12", off_target_weight=1.0, binding_per_base=1.0
    )

    sim_even = WholeGenomeSimulator(
        fasta, [tx], params, gdna_cfg, genomic_refs=["chrA", "chrB"], capture_config=capture_cfg
    )
    sim_weighted = WholeGenomeSimulator(
        fasta, [tx], params, gdna_cfg, genomic_refs=["chrA", "chrB"], capture_config=capture_cfg
    )
    try:
        # Inject deterministic high level on the 1-kb segment of chrA holding the probe (seg 2),
        # and level 1.0 everywhere else: probe mass grows 50x while off-target mass grows ~2.2x.
        levels_a = np.ones(20, dtype=np.float64)
        levels_a[2] = 50.0
        levels_b = np.ones(20, dtype=np.float64)
        sim_weighted._gdna_level_field = {
            "chrA": _LevelField(1_000, levels_a),
            "chrB": _LevelField(1_000, levels_b),
        }

        assert sim_weighted._gdna_weight(1.0) == sim_even._gdna_weight(1.0)
        assert sim_weighted.rna_gdna_split(40_000, 1.0) == sim_even.rna_gdna_split(40_000, 1.0)
        assert sim_weighted._accumulate_gdna_counts(40_000) == sim_even._accumulate_gdna_counts(
            40_000
        )
        # With a reference and length fixed, only the conditional start distribution changes.
        even = sim_even._gdna_starts("chrA", 20_000, 150, 5_000)
        weighted = sim_weighted._gdna_starts("chrA", 20_000, 150, 5_000)
        assert (weighted // 1_000 == 2).mean() > (even // 1_000 == 2).mean() + 0.05
        levels_a[:] = 0.0
        with pytest.raises(ValueError, match="opportunity is 0"):
            sim_weighted._gdna_starts("chrA", 20_000, 150, 1)
    finally:
        sim_even.close()
        sim_weighted.close()


# ── 2. IUPAC ambiguity bases: zero NUL bytes, valid standard complements ────────────────────────


def test_byte_complement_and_reverse_complement_full_iupac_no_nul():
    """Both ``genome._BYTE_COMPLEMENT`` and ``wgs_engine._BYTE_COMPLEMENT`` must have zero NUL
    entries, default unmapped bytes to ``N``, and implement the complete IUPAC complement table."""
    pairs = {
        "A": "T",
        "T": "A",
        "C": "G",
        "G": "C",
        "R": "Y",
        "Y": "R",
        "S": "S",
        "W": "W",
        "K": "M",
        "M": "K",
        "B": "V",
        "V": "B",
        "D": "H",
        "H": "D",
        "N": "N",
    }
    for table in (sim_genome._BYTE_COMPLEMENT, wgs_engine._BYTE_COMPLEMENT):
        assert table.shape == (256,)
        assert table.dtype == np.uint8
        assert not (table == 0).any(), "complement table contains NUL byte"
        mapped = set()
        for b, c in pairs.items():
            for bb, cc in ((b, c), (b.lower(), c.lower())):
                assert table[ord(bb)] == ord(cc)
                mapped.add(ord(bb))
        for code in range(256):
            if code not in mapped:
                assert table[code] == ord("N")

    iupac_upper = "ACGTRYSWKMBDHVN"
    iupac_lower = iupac_upper.lower()
    assert reverse_complement(iupac_upper) == "NBDHVKMWSRYACGT"
    assert reverse_complement(iupac_lower) == "nbdhvkmwsryacgt"
    assert reverse_complement(reverse_complement(iupac_upper)) == iupac_upper
    assert reverse_complement(reverse_complement(iupac_lower)) == iupac_lower


def test_ambiguity_reads_reproducer_zero_nul_and_valid_complements(tmp_path):
    """Genome composed of all 10 IUPAC ambiguity codes ``RYSWKMBDHV`` × 200 produces zero NUL
    bytes and valid IUPAC complements in R1/R2 FASTQ and oracle BAM across +/− transcripts and gDNA."""
    iupac_codes = "RYSWKMBDHV"
    seq = iupac_codes * 200
    fasta = write_fasta_sequences(tmp_path / "ambig.fa", {"chr1": seq})
    tx_pos = _make_transcript("T_pos", [(100, 900)], strand=Strand.POS, abundance=50.0)
    tx_neg = _make_transcript("T_neg", [(1000, 1800)], strand=Strand.NEG, abundance=50.0)

    sim = WholeGenomeSimulator(
        fasta,
        [tx_pos, tx_neg],
        SimulationParams(
            sim_seed=42, frag_mean=200, frag_std=20, frag_min=120, frag_max=280, read_length=75
        ),
        GDNASimConfig(frag_mean=200, frag_std=20, frag_min=120, frag_max=280),
        genomic_refs=["chr1"],
    )
    try:
        r1_path, r2_path, bam_path = sim.simulate_and_write(
            tmp_path / "out", n_rna=200, n_gdna=200, oracle_bam=True
        )
    finally:
        sim.close()

    valid_chars = set(iupac_codes)
    for fq_path in (r1_path, r2_path):
        raw = gzip.decompress(fq_path.read_bytes())
        assert b"\x00" not in raw, f"NUL byte found in {fq_path}"
        lines = raw.decode("ascii").splitlines()
        seqs = lines[1::4]
        assert len(seqs) == 400
        for read_seq in seqs:
            assert set(read_seq) <= valid_chars, f"unexpected base in {read_seq!r}"
            assert "N" not in read_seq

    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        n_records = 0
        for rec in bam:
            n_records += 1
            qseq = rec.query_sequence
            assert qseq is not None and "\x00" not in qseq
            assert set(qseq) <= valid_chars
            # Verify genomic match on unspliced gDNA reads
            origin = parse_origin(rec.query_name)
            if origin.kind == "gdna":
                ref_slice = seq[rec.reference_start : rec.reference_end]
                assert qseq == ref_slice
        assert n_records == 800


# ── 3. Alternative-splice probe merging ─────────────────────────────────────────────────────────


@pytest.mark.parametrize("strand", [Strand.POS, Strand.NEG])
def test_clip_blocks_to_transcript_preserves_probe_bulges(strand):
    """Projected pieces merge only when both transcript coordinates AND probe-relative
    coordinates are contiguous."""
    # Probe spanning [170, 200) + [300, 330) (60 bp)
    sj_blocks = [(170, 200), (300, 330)]

    # Exact junction match -> single 60-bp contiguous part
    tx_exact = _make_transcript("exact", [(100, 200), (300, 400)], strand=strand)
    assert clip_blocks_to_transcript(tx_exact, sj_blocks) == [(70, 130)]

    # Alternative 5' splice (exon 1 shortened by 10 bp -> 10-bp probe bulge) -> stays split
    tx_alt5 = _make_transcript("alt5", [(100, 190), (300, 400)], strand=strand)
    parts_alt5 = clip_blocks_to_transcript(tx_alt5, sj_blocks)
    assert len(parts_alt5) == 2
    assert sorted(e - s for s, e in parts_alt5) == [20, 30]

    # Alternative 3' splice (exon 2 shortened by 10 bp -> 10-bp probe bulge) -> stays split
    tx_alt3 = _make_transcript("alt3", [(100, 200), (310, 400)], strand=strand)
    parts_alt3 = clip_blocks_to_transcript(tx_alt3, sj_blocks)
    assert len(parts_alt3) == 2
    assert sorted(e - s for s, e in parts_alt3) == [20, 30]

    # Both exons shortened by 10 bp -> 20-bp internal probe bulge -> stays split into 20 + 20
    tx_both = _make_transcript("both", [(100, 190), (310, 400)], strand=strand)
    parts_both = clip_blocks_to_transcript(tx_both, sj_blocks)
    assert len(parts_both) == 2
    assert [e - s for s, e in parts_both] == [20, 20]

    # Single-block genomic probe spanning an intron -> intronic bases form a probe bulge -> stays split
    single_block = [(150, 270)]
    tx_intron = _make_transcript("intron", [(100, 200), (220, 300)], strand=strand)
    parts_intron = clip_blocks_to_transcript(tx_intron, single_block)
    assert len(parts_intron) == 2
    assert [e - s for s, e in parts_intron] == [50, 50]

    # 3-exon probe on an exon-skipping isoform -> skipped middle exon is a probe bulge -> stays split
    three_exon_blocks = [(180, 200), (250, 270), (300, 320)]
    tx_skip = _make_transcript("skip", [(100, 200), (300, 400)], strand=strand)
    parts_skip = clip_blocks_to_transcript(tx_skip, three_exon_blocks)
    assert len(parts_skip) == 2
    assert [e - s for s, e in parts_skip] == [20, 20]

    # Cassette exon inserted between probe blocks -> transcript gap -> stays split
    tx_ins = _make_transcript("ins", [(100, 200), (240, 260), (300, 400)], strand=strand)
    parts_ins = clip_blocks_to_transcript(tx_ins, sj_blocks)
    assert len(parts_ins) == 2
    assert [e - s for s, e in parts_ins] == [30, 30]


@pytest.mark.parametrize("strand", [Strand.POS, Strand.NEG])
def test_capture_sampler_alt_splice_binds_better_part_never_sum(tmp_path, strand):
    """A splice-junction probe mapped onto an alternative-splice isoform with an internal probe
    bulge must bind through at most one contiguous flanking part, never their sum."""
    tx_ref = _make_transcript("T_ref", [(100, 200), (300, 400)], strand=strand)
    tx_alt = _make_transcript("T_alt", [(100, 190), (310, 400)], strand=strand)
    probes = tmp_path / "probes.tsv"
    probes.write_text("transcript_id\tstart\tend\nT_ref\t70\t130\n")

    sampler = CaptureSampler.from_config(
        CaptureConfig(
            probes=str(probes),
            binding_per_base=1.0,
            off_target_weight=1.0,
            gc_half_distance=float("inf"),
        ),
        [tx_ref, tx_alt],
        {"chr1": 1_000},
    )
    # Matching isoform binds all 60 bases contiguously
    assert sampler.fragment_weight("transcript", 0, 200, 70, 60) == pytest.approx(61.0)
    # Alternative-splice isoform has two separate 20-bp parts -> max(20, 20) + 1 = 21, never 41
    assert len(sampler.probe_intervals("transcript", 1)) == 2
    assert sampler.fragment_weight("transcript", 1, 180, 70, 40) == pytest.approx(21.0)


# ── 4. window_law upper tail, pure-gDNA short transcripts, _run_landscape, sample_starts, BED12, sharding ──


def test_window_law_preserves_upper_tail_on_standard_window():
    """A standard window straddling the mean must keep accurate non-zero upper-tail mass beyond
    mean + 5*std and mean + 8.2*std, symmetric with the lower tail."""
    mean, std = 200.0, 40.0
    lengths, pmf = window_law(mean, std, 0, 600)
    assert np.isfinite(pmf).all()
    assert pmf.sum() == pytest.approx(1.0, rel=1e-12)

    # Upper tail at +5*std (400), +8.25*std (530), and +10*std (600) must all be strictly positive
    for k in (400, 530, 600):
        idx = int(k - lengths[0])
        assert pmf[idx] > 0.0, f"upper tail zeroed at length {k}"
        lo = (k - 0.5 - mean) / std
        hi = (k + 0.5 - mean) / std
        expected_unnorm = float(
            np.exp(log_ndtr(-lo) + np.log(-np.expm1(log_ndtr(-hi) - log_ndtr(-lo))))
        )
        # Compare ratio against peak bin at k = 200
        peak_idx = int(200 - lengths[0])
        peak_expected = float(np.exp(log_ndtr(0.5 / std)) - np.exp(log_ndtr(-0.5 / std)))
        assert pmf[idx] / pmf[peak_idx] == pytest.approx(expected_unnorm / peak_expected, rel=1e-10)

    # Symmetry around mean out to ±5*std (within [0, 400])
    for offset in (1, 50, 120, 200):
        lo_idx = int(200 - offset - lengths[0])
        hi_idx = int(200 + offset - lengths[0])
        assert pmf[hi_idx] == pytest.approx(pmf[lo_idx], rel=1e-12)


def test_pure_gdna_split_and_simulation_with_short_transcripts(tmp_path):
    """Pure-gDNA runs must not crash in ``_rna_weight`` / ``rna_gdna_split`` when every
    transcript is shorter than ``frag_min``."""
    g = MutableGenome(5_000, seed=9, name="chr1")
    fasta = write_fasta_sequences(tmp_path / "genome.fa", {"chr1": g.seq})
    for abund in (0.0, 10.0):
        short_tx = _make_transcript("T_short", [(100, 150)], abundance=abund)
        sim = WholeGenomeSimulator(
            fasta,
            [short_tx],
            SimulationParams(
                sim_seed=5, frag_mean=200, frag_std=30, frag_min=80, frag_max=300, read_length=50
            ),
            GDNASimConfig(frag_mean=200, frag_std=30, frag_min=80, frag_max=300),
            genomic_refs=["chr1"],
        )
        try:
            assert sim._rna_weight() == 0.0
            assert sim.rna_gdna_split(500, gdna_abundance=1.0) == (0, 500)
            with pytest.raises(ValueError, match="no template can hold one"):
                sim.rna_gdna_split(500, gdna_abundance=0.0)
            r1, _, _ = sim.simulate_and_write(
                tmp_path / f"out_{abund}", n_rna=0, n_gdna=100, oracle_bam=False
            )
            with gzip.open(r1, "rt") as fh:
                assert sum(1 for line in fh if line.startswith("@")) == 100
        finally:
            sim.close()


def test_run_landscape_high_slot_count_matches_brute_force_and_scales_linearly():
    """A dense tiled run with hundreds of overlapping probes alongside thousands of other probes
    must match brute-force ``fragment_weight`` and run in linear time."""
    n_dense = 300
    dense_probes = [
        ProbeInterval(i * 10, i * 10 + 120, 0.5 + 0.5 * (i % 5) / 4.0) for i in range(n_dense)
    ]
    intervals_by_key = {0: dense_probes}
    for k in range(1, 500):
        intervals_by_key[k] = [ProbeInterval(100 + j * 300, 220 + j * 300, 0.8) for j in range(10)]

    cfg = CaptureConfig(
        probes="unused", probe_format="transcript", off_target_weight=1.0, binding_per_base=5.0
    )
    sampler = CaptureSampler(cfg, transcripts=(), ref_lengths={}, enabled=True)
    sampler._transcript_intervals = intervals_by_key
    lengths = np.full(500, 4_000, dtype=np.int64)

    t0 = time.monotonic()
    parts = sampler.partition_array("transcript", range(500), lengths, 150)
    elapsed = time.monotonic() - t0
    assert elapsed < 2.0

    # Verify the 300-probe dense key against brute-force enumeration
    brute_0 = sum(
        sampler.fragment_weight("transcript", 0, 4_000, s, 150) for s in range(4_000 - 150 + 1)
    )
    assert parts[0] == pytest.approx(brute_0, rel=1e-12, abs=1e-9)


def test_sample_starts_zero_capture_mass_raises_instead_of_uniform():
    """When capture mass is genuinely 0 (``off_target_weight=0`` with no binding), ``sample_starts``
    must raise ``ValueError`` rather than silently falling back to uniform sampling."""
    cfg_no_off = CaptureConfig(
        probes="unused", probe_format="transcript", off_target_weight=0.0, binding_per_base=10.0
    )
    sampler = CaptureSampler(cfg_no_off, transcripts=(), ref_lengths={}, enabled=True)
    with pytest.raises(ValueError, match="capture mass is 0"):
        sampler.sample_starts("transcript", 0, 1_000, 100, 10, np.random.default_rng(0))

    # With a probe whose overlap is below min_overlap -> also 0 capture mass -> raises
    cfg_min_ov = CaptureConfig(
        probes="unused",
        probe_format="transcript",
        off_target_weight=0.0,
        binding_per_base=10.0,
        min_overlap=80,
    )
    sampler_ov = CaptureSampler(cfg_min_ov, transcripts=(), ref_lengths={}, enabled=True)
    sampler_ov._transcript_intervals = {0: [ProbeInterval(400, 450, 1.0)]}
    with pytest.raises(ValueError, match="capture mass is 0"):
        sampler_ov.sample_starts("transcript", 0, 1_000, 100, 10, np.random.default_rng(0))

    # With a valid probe and off_target_weight=0 -> draws strictly on-target starts
    sampler._transcript_intervals = {0: [ProbeInterval(400, 520, 1.0)]}
    starts = sampler.sample_starts("transcript", 0, 1_000, 100, 500, np.random.default_rng(1))
    assert (starts > 300).all() and (starts < 520).all()

    # binding_per_base=0 and off_target_weight=0 -> raises
    cfg_both_zero = CaptureConfig(
        probes="unused", probe_format="transcript", off_target_weight=0.0, binding_per_base=0.0
    )
    sampler_zero = CaptureSampler(cfg_both_zero, transcripts=(), ref_lengths={}, enabled=True)
    with pytest.raises(ValueError, match="capture weight is 0"):
        sampler_zero.sample_starts("transcript", 0, 1_000, 100, 10, np.random.default_rng(0))


def test_bed12_empty_block_count_rejected_cleanly(tmp_path):
    """A BED12 row with ``blockCount == 0`` must raise a clear diagnostic ValueError."""
    bed = tmp_path / "empty_blocks.bed"
    bed.write_text("chr1\t100\t200\tp_empty\t0\t+\t100\t200\t0\t0\t,\t,\n")
    with pytest.raises(ValueError, match="BED12 blockCount must be >= 1"):
        CaptureSampler.from_config(
            CaptureConfig(probes=str(bed), probe_format="bed12", gc_half_distance=float("inf")),
            [],
            {"chr1": 1_000},
        )


def test_concurrent_sharded_runs_preserve_seed_and_parent_stream(tmp_path):
    """Independent simulators can write concurrently without sharing handles or RNG state."""
    genome = MutableGenome(10_000, seed=13, name="chr1")
    fasta = write_fasta_sequences(tmp_path / "genome.fa", {"chr1": genome.seq})

    def generate(label, seed):
        sim = WholeGenomeSimulator(
            fasta,
            [_make_transcript("T1", [(1_000, 3_000)], abundance=10.0)],
            SimulationParams(
                sim_seed=seed,
                frag_mean=200,
                frag_std=20,
                frag_min=100,
                frag_max=300,
                read_length=50,
            ),
            GDNASimConfig(frag_mean=200, frag_std=20, frag_min=100, frag_max=300),
            genomic_refs=["chr1"],
        )
        try:
            r1, r2, bam = sim.simulate_and_write(
                tmp_path / label, n_rna=100, n_gdna=100, n_workers=3
            )
            with (
                gzip.open(r1) as first,
                gzip.open(r2) as second,
                pysam.AlignmentFile(bam) as oracle,
            ):
                pairs = (first.read(), second.read())
                records = [record.to_string() for record in oracle]
            assert len(records) == 400
            assert all(fastq.count(b"\n") == 800 for fastq in pairs)
            return pairs, records, sim._rng.random()
        finally:
            sim.close()

    expected = [generate("a", 42), generate("b", 67)]
    assert expected[0] != expected[1]
    with ThreadPoolExecutor(max_workers=2) as pool:
        actual = list(pool.map(generate, ("c", "d"), (42, 67)))
    assert actual == expected


def test_write_sharded_cleans_shards_on_worker_error_and_keeps_parent_fasta_valid(tmp_path):
    """Only the parent accesses FASTA. Each run cleans up its own shards even on error."""
    g = MutableGenome(10_000, seed=13, name="chr1")
    fasta = write_fasta_sequences(tmp_path / "genome.fa", {"chr1": g.seq})
    tx = _make_transcript("T1", [(1_000, 3_000)], abundance=10.0)
    sim = WholeGenomeSimulator(
        fasta,
        [tx],
        SimulationParams(
            sim_seed=21, frag_mean=200, frag_std=20, frag_min=100, frag_max=300, read_length=50
        ),
        GDNASimConfig(frag_mean=200, frag_std=20, frag_min=100, frag_max=300),
        genomic_refs=["chr1"],
    )
    try:
        parent_fasta = sim.fasta
        out_ok = tmp_path / "ok"
        sim.simulate_and_write(out_ok, n_rna=100, n_gdna=100, oracle_bam=True, n_workers=2)
        assert not list(out_ok.glob(".sim_shards*"))
        assert sim.fasta is parent_fasta
        assert sim.fasta is not None and not sim.fasta.closed
        assert sim.fasta.fetch("chr1", 0, 10) == g.seq[:10]

        # Force a worker failure after writing a shard file and verify cleanup + parent FASTA recovery
        out_fail = tmp_path / "fail"
        unrelated = out_fail / ".sim_shards"
        unrelated.mkdir(parents=True)
        (unrelated / "keep").touch()
        orig_write_files = sim._write_files

        def failing_write_files(r1_path, *args, **kwargs):
            r1_path.write_bytes(b"partial")
            raise RuntimeError("injected shard failure")

        sim._write_files = failing_write_files
        try:
            with pytest.raises(RuntimeError, match="injected shard failure"):
                sim.simulate_and_write(out_fail, n_rna=50, n_gdna=50, oracle_bam=False, n_workers=2)
        finally:
            sim._write_files = orig_write_files

        assert (unrelated / "keep").exists()
        assert not list(out_fail.glob(".sim_shards.*"))
        assert sim.fasta is parent_fasta
        assert sim.fasta is not None and not sim.fasta.closed
        assert sim.fasta.fetch("chr1", 0, 10) == g.seq[:10]
    finally:
        sim.close()


def test_unknown_symbol_has_the_same_complement_in_text_and_bytes():
    seq = "AzR?u"
    assert reverse_complement(seq) == "NNYNT"
    codes = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    assert wgs_engine._BYTE_COMPLEMENT[codes[::-1]].tobytes() == b"NNYNT"


def test_unrecognised_reference_bases_agree_across_fastq_and_oracle_bam(tmp_path):
    seq = "ACGT" * 150 + "Z" * 250 + "ACGT" * 150
    fasta = write_fasta_sequences(tmp_path / "genome.fa", {"chr1": seq})
    tx = _make_transcript("T1", [(0, len(seq))], abundance=1)
    simulator = WholeGenomeSimulator(
        fasta,
        [tx],
        SimulationParams(
            sim_seed=4, read_length=50, frag_mean=125, frag_std=10, frag_min=110, frag_max=150
        ),
        GDNASimConfig(frag_mean=125, frag_std=10, frag_min=110, frag_max=150),
        genomic_refs=["chr1"],
    )
    try:
        r1, r2, bam = simulator.simulate_and_write(tmp_path / "out", n_rna=40, n_gdna=40)
    finally:
        simulator.close()
    for mate, file in enumerate((r1, r2), 1):
        with pysam.FastxFile(str(file)) as fq:
            sequences = {read.name.removesuffix(f"/{mate}"): read.sequence for read in fq}
        with pysam.AlignmentFile(bam, "rb") as records:
            matched = 0
            for record in records:
                if record.is_read1 == (mate == 1):
                    read = sequences[record.query_name]
                    assert set(read) <= set("ACGT")
                    assert read == record.get_forward_sequence()
                    matched += 1
            assert matched == len(sequences) == 80


def test_capture_sampler_empty_keys_and_probe_validation(tmp_path):
    fasta_path = write_fasta_sequences(
        tmp_path / "g.fa", {"chr1": "ACGT" * 200 + "-" * 100 + "ACGT" * 100}
    )
    tx = _make_transcript("T1", [(0, 400)], abundance=1.0)
    bed_headered = tmp_path / "headered.bed"
    bed_headered.write_text(
        "chrom\tstart\tend\tname\tscore\tstrand\tthickStart\tthickEnd\trgb\tblockCount\tblockSizes\tblockStarts\n"
        "chr1\t10\t110\tp1\t0\t+\t10\t110\t0\t1\t100\t0\n"
    )
    with pysam.FastaFile(str(fasta_path)) as fa:
        sampler = CaptureSampler.from_config(
            CaptureConfig(probes=bed_headered, probe_format="auto", binding_per_base=1.0),
            [tx],
            {"chr1": 1200},
            fasta=fa,
        )
        # Empty keys must not raise IndexError.
        out = sampler.partition_array("gdna", [], np.array([], dtype=np.int64), 100)
        assert out.shape == (0,)

        # Non-IUPAC probe sequence ("---...") must be refused as wholly unknown.
        bed_unknown = tmp_path / "unknown.bed"
        bed_unknown.write_text("chr1\t800\t880\tp2\t0\t+\t800\t880\t0\t1\t80\t0\n")
        with pytest.raises(ValueError, match="wholly on unknown bases"):
            CaptureSampler.from_config(
                CaptureConfig(probes=bed_unknown, probe_format="bed12", binding_per_base=1.0),
                [tx],
                {"chr1": 1200},
                fasta=fa,
            )

        # Out-of-bounds BED12 probe must be refused cleanly.
        bed_oob = tmp_path / "oob.bed"
        bed_oob.write_text("chr1\t1250\t1350\tp3\t0\t+\t1250\t1350\t0\t1\t100\t0\n")
        with pytest.raises(ValueError, match="outside chr1 length"):
            CaptureSampler.from_config(
                CaptureConfig(probes=bed_oob, probe_format="bed12", binding_per_base=1.0),
                [tx],
                {"chr1": 1300},
                fasta=fa,
            )

        # Truncated transcript-probe row with header must raise ValueError (not IndexError).
        tx_trunc = tmp_path / "trunc.tsv"
        tx_trunc.write_text("transcript_id\tstart\tend\nT1\t10\n")
        with pytest.raises(ValueError, match="expected at least 3 columns"):
            CaptureSampler.from_config(
                CaptureConfig(probes=tx_trunc, probe_format="transcript", binding_per_base=1.0),
                [tx],
                {"chr1": 1200},
                fasta=fa,
            )


def test_sim_config_and_gene_builder_validation():
    from rigel.sim import ReadSimConfig
    from rigel.sim.annotation import GeneBuilder
    from rigel.sim.genome import MutableGenome
    from rigel.sim.reads import check_gdna_level_field

    with pytest.raises(ValueError, match="level_segment"):
        check_gdna_level_field(None, True)
    with pytest.raises(ValueError, match="read_length"):
        ReadSimConfig(read_length=0)
    with pytest.raises(ValueError, match="error_rate"):
        ReadSimConfig(error_rate=float("nan"))
    with pytest.raises(ValueError, match="strand_specificity"):
        ReadSimConfig(strand_specificity=1.5)
    with pytest.raises(ValueError, match="error_rate"):
        SimulationParams(error_rate=-0.1)

    gb = GeneBuilder(MutableGenome(1000))
    with pytest.raises(ValueError, match="at least one exon"):
        gb.add_gene("G1", "+", [{"t_id": "T1", "exons": []}])
    with pytest.raises(ValueError, match="abundance"):
        gb.add_gene("G1", "+", [{"t_id": "T1", "exons": [(10, 50)], "abundance": -1.0}])
    gb.add_gene("G1", "+", [{"t_id": "T1", "exons": [(10, 50)]}])
    with pytest.raises(ValueError, match="Duplicate transcript_id"):
        gb.add_gene("G2", "+", [{"t_id": "T1", "exons": [(100, 150)]}])
