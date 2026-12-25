"""Hybrid-capture simulation — the weight a probe panel puts on a transcript and on gDNA, the
partition that turns those weights into per-fragment opportunity, and the length selection that
opportunity has to produce. The first block gates the weighting and the panel plumbing: probe-to-
transcript projection for split and BED12 probes, overlapping and duplicate probes that must not
stack, the YAML capture config and its sweep, external panels, the paired condition seed, the probe
group key, and the random probe writer. The second gates `CaptureSampler.partition_array` against a
brute-force enumeration over every start position, together with the array entry point and the bound
on what it caches. The third gates that capture moves the fragment length marginal and not merely the
conditional.
"""

from __future__ import annotations

import math
from dataclasses import replace
from pathlib import Path

import numpy as np
import pysam
import pytest

from rigel.sim.annotation import GeneBuilder
from rigel.sim.capture import CaptureConfig, CaptureSampler
from rigel.sim.capture.sampler import ProbeInterval, gc_strength
from rigel.sim.genome import MutableGenome, random_dna_array
from rigel.sim.wgs_config import GDNASimConfig, SimulationParams
from rigel.sim.wgs_engine import WholeGenomeSimulator
from rigel.transcript import Transcript
from rigel.types import Interval, Strand


from _index_builder import write_fasta_sequences
from _sim_config import parse_yaml_config
from _sim_grid import capture_paired_condition_seed, condition_dir_name
from design_scattered_probes import SEEDS, design, on_known_bases
from design_suite_probes import design_capture_probe_intervals, write_random_capture_probes


def _transcript(
    transcript_id: str,
    exons: list[tuple[int, int]],
    *,
    strand: Strand = Strand.POS,
    abundance: float = 100.0,
    gene_id: str | None = None,
) -> Transcript:
    transcript = Transcript(
        ref="chr1",
        strand=strand,
        exons=[Interval(start, end) for start, end in exons],
        t_id=transcript_id,
        g_id=gene_id or f"g_{transcript_id}",
        abundance=abundance,
    )
    transcript.compute_length()
    return transcript


#: The geometry tests below bind every probe at full strength. A genome repeating a 20-base unit that holds
#: ``20 * gc_optimum`` G or C has exactly the optimum's GC in every window a multiple of 20 long, and every probe in
#: them is one, so each weighs ``binding_per_base`` per base of overlap: the best-binding probe's strength.
OPTIMUM_UNIT = 20


@pytest.fixture
def at_optimum(tmp_path):
    """A genome over ``chr1`` and ``chrA`` on which every probe a multiple of 20 long binds at strength 1."""
    n_gc = round(OPTIMUM_UNIT * CaptureConfig.gc_optimum)
    assert math.isclose(n_gc, OPTIMUM_UNIT * CaptureConfig.gc_optimum), (
        "the unit must hold the optimum in whole bases"
    )
    unit = ("GC" * OPTIMUM_UNIT)[:n_gc] + ("AT" * OPTIMUM_UNIT)[: OPTIMUM_UNIT - n_gc]
    lengths = {"chr1": 4_000, "chrA": 20_000}
    path = write_fasta_sequences(
        tmp_path / "genome.fa", {ref: unit * (n // OPTIMUM_UNIT) for ref, n in lengths.items()}
    )
    with pysam.FastaFile(str(path)) as fasta:
        yield fasta


def test_transcript_probe_weights_match_overlap_example(tmp_path, at_optimum):
    probes = tmp_path / "probes.tsv"
    probes.write_text("transcript_id\tstart\tend\nT\t200\t320\nT\t500\t620\nT\t1500\t1620\n")
    transcript = _transcript("T", [(0, 2000)])
    sampler = CaptureSampler.from_config(
        CaptureConfig(
            probes=str(probes),
            binding_per_base=1.0,
            off_target_weight=1.0,
        ),
        [transcript],
        {"chr1": 2000},
        fasta=at_optimum,
    )

    assert sampler.fragment_weight("transcript", 0, 2000, 1000, 200) == pytest.approx(1.0)
    assert sampler.fragment_weight("transcript", 0, 2000, 1310, 200) == pytest.approx(11.0)
    assert sampler.fragment_weight("transcript", 0, 2000, 1480, 200) == pytest.approx(121.0)


def test_a_split_probe_binds_every_template_through_one_contiguous_part(tmp_path, at_optimum):
    """A probe across a splice junction is one contiguous 60-mer only in a transcript that holds the
    junction; everywhere else (gDNA, the nascent entity, which is a single-exon transcript over the span,
    or an isoform that lacks the junction) it is two separate parts, and a fragment hybridises through
    one contiguous stretch, so it binds the better part and never the sum. There is no penalty beyond
    that geometry: the part it does hold binds as it would for any molecule. Here the probe is 20 bases
    in the first exon and 40 in the second."""
    probes = tmp_path / "sj_probe.tsv"
    probes.write_text("transcript_id\tstart\tend\nT\t80\t140\n")
    transcript = _transcript("T", [(100, 200), (400, 500)])
    entity = _transcript("T_nascent", [(100, 500)])
    sampler = CaptureSampler.from_config(
        CaptureConfig(probes=str(probes), binding_per_base=1.0, off_target_weight=1.0),
        [transcript, entity],
        {"chr1": 1000},
        fasta=at_optimum,
    )

    # the spliced transcript holds the whole probe contiguously
    assert sampler.fragment_weight("transcript", 0, 200, 80, 60) == pytest.approx(61.0)
    # gDNA over both parts, across the intron: the better part (40), not their sum
    assert sampler.fragment_weight("gdna", "chr1", 1000, 170, 280) == pytest.approx(41.0)
    # the entity: transcript coordinate 70 of its 400-bp span is genomic 170, the same fragment
    assert sampler.fragment_weight("transcript", 1, 400, 70, 280) == pytest.approx(41.0)
    # there is no per-transcript nascent space: the entity is a transcript row
    with pytest.raises(ValueError):
        sampler.fragment_weight("nascent", 0, 400, 70, 280)


def test_gdna_and_cdna_bind_the_same_half_of_a_split_probe_alike(tmp_path, at_optimum):
    """Hybridisation does not know what a molecule is: a gDNA fragment and a cDNA fragment of an
    isoform that lacks the junction hold the same 20 bases of the probe's first part, and weigh the
    same. Only a molecule holding the junction can bind the probe whole."""
    probes = tmp_path / "sj_probe.tsv"
    probes.write_text("transcript_id\tstart\tend\nT\t80\t140\n")
    with_junction = _transcript("T", [(100, 200), (400, 500)])
    without_junction = _transcript("T2", [(100, 200), (600, 700)])
    sampler = CaptureSampler.from_config(
        CaptureConfig(probes=str(probes), binding_per_base=1.0, off_target_weight=1.0),
        [with_junction, without_junction],
        {"chr1": 1000},
        fasta=at_optimum,
    )

    # T2 coordinates 60..120 are genomic 160..200 then 600..620: they hold genomic 180..200
    cdna_half = sampler.fragment_weight("transcript", 1, 200, 60, 60)
    gdna_half = sampler.fragment_weight("gdna", "chr1", 1000, 150, 60)
    assert cdna_half == pytest.approx(21.0)
    assert gdna_half == pytest.approx(cdna_half)


def test_a_probe_reaches_every_transcript_its_genomic_blocks_overlap(tmp_path, at_optimum):
    """A probe maps to compatible transcripts by genomic overlap: any isoform, any gene, either
    strand, and to gDNA. A sibling isoform sharing the probed exon, a single-exon
    transcript of another gene under the probe on the opposite strand, and a nascent entity spanning it
    all carry the probe; a transcript whose exons miss it does not."""
    probes = tmp_path / "probes.tsv"
    probes.write_text("transcript_id\tstart\tend\nT1\t20\t80\n")  # genomic [120, 180) of T1
    t1 = _transcript("T1", [(100, 200), (400, 500)])
    sibling = _transcript("T2", [(100, 200), (600, 700)])  # shares exon 1, not probed itself
    antisense = _transcript(
        "A", [(150, 300)], strand=Strand.NEG
    )  # another gene, other strand, under the probe
    entity = _transcript("N", [(100, 700)])  # a nascent entity spanning the lot
    far = _transcript("F", [(800, 900)])  # no overlap
    sampler = CaptureSampler.from_config(
        CaptureConfig(probes=str(probes), binding_per_base=1.0, off_target_weight=1.0),
        [t1, sibling, antisense, entity, far],
        {"chr1": 1000},
        fasta=at_optimum,
    )
    # a 60-bp fragment lying exactly under the probe, in each transcript's own coordinates
    assert sampler.fragment_weight("transcript", 0, 200, 20, 60) == pytest.approx(61.0)  # T1
    assert sampler.fragment_weight("transcript", 1, 200, 20, 60) == pytest.approx(61.0)  # sibling
    # antisense transcript A = genomic [150, 300) on −, so its coordinate x is genomic 300 − x and the
    # probe's overlap with it is genomic [150, 180) = A's [120, 150): a 60-bp fragment at A's 90
    # covers genomic [150, 210) and binds the 30 overlapping bases
    assert sampler.fragment_weight("transcript", 2, 150, 90, 60) == pytest.approx(31.0)
    assert sampler.fragment_weight("transcript", 3, 600, 20, 60) == pytest.approx(61.0)  # entity
    assert sampler.fragment_weight("transcript", 4, 100, 20, 60) == pytest.approx(
        1.0
    )  # far: off target
    assert sampler.fragment_weight("gdna", "chr1", 1000, 120, 60) == pytest.approx(61.0)


def test_bed12_probe_projects_to_transcript_and_gdna(tmp_path, at_optimum):
    bed = tmp_path / "probes.bed"
    bed.write_text("chr1\t180\t440\tprobe1\t0\t+\t180\t440\t0\t2\t20,40\t0,220\n")
    transcript = _transcript("T", [(100, 200), (400, 500)])
    sampler = CaptureSampler.from_config(
        CaptureConfig(
            probes=str(bed),
            probe_format="bed12",
            binding_per_base=1.0,
            off_target_weight=1.0,
        ),
        [transcript],
        {"chr1": 1000},
        fasta=at_optimum,
    )

    assert sampler.fragment_weight("transcript", 0, 200, 80, 60) == pytest.approx(61.0)
    # gDNA holds the two blocks apart across the intron and binds the better one (40)
    assert sampler.fragment_weight("gdna", "chr1", 1000, 170, 280) == pytest.approx(41.0)


def test_capture_partition_increases_targeted_transcript_weight(tmp_path, at_optimum):
    probes = tmp_path / "probes.tsv"
    probes.write_text("T1\t400\t520\n")
    transcripts = [
        _transcript("T1", [(0, 1000)]),
        _transcript("T2", [(2000, 3000)]),
    ]
    sampler = CaptureSampler.from_config(
        CaptureConfig(probes=str(probes), binding_per_base=10.0),
        transcripts,
        {"chr1": 3000},
        fasta=at_optimum,
    )

    targeted = sampler.partition("transcript", 0, 1000, 100)
    untargeted = sampler.partition("transcript", 1, 1000, 100)

    assert targeted > untargeted * 20


def test_overlapping_probes_do_not_stack_capture_strength(tmp_path, at_optimum):
    probes = tmp_path / "overlap.tsv"
    probes.write_text("transcript_id\tstart\tend\nT\t100\t220\nT\t140\t260\n")
    transcript = _transcript("T", [(0, 300)])
    sampler = CaptureSampler.from_config(
        CaptureConfig(probes=str(probes), binding_per_base=1.0, off_target_weight=1.0),
        [transcript],
        {"chr1": 300},
        fasta=at_optimum,
    )

    assert sampler.fragment_weight("transcript", 0, 300, 140, 80) == pytest.approx(81.0)

    expected_extra = 0.0
    for start in range(300 - 80 + 1):
        frag_end = start + 80
        first = max(0, min(frag_end, 220) - max(start, 100))
        second = max(0, min(frag_end, 260) - max(start, 140))
        expected_extra += max(first, second)
    assert sampler.partition("transcript", 0, 300, 80) == pytest.approx(221 + expected_extra)


def test_duplicate_isoform_probes_do_not_stack_gdna_strength(tmp_path, at_optimum):
    probes = tmp_path / "duplicate.tsv"
    probes.write_text("transcript_id\tstart\tend\nT1\t20\t140\nT2\t20\t140\n")
    transcripts = [
        _transcript("T1", [(100, 300)]),
        _transcript("T2", [(100, 300)]),
    ]
    sampler = CaptureSampler.from_config(
        CaptureConfig(probes=str(probes), binding_per_base=1.0, off_target_weight=1.0),
        transcripts,
        {"chr1": 500},
        fasta=at_optimum,
    )

    assert sampler.fragment_weight("gdna", "chr1", 500, 120, 120) == pytest.approx(121.0)


def test_parse_yaml_capture_config(tmp_path):
    probes = tmp_path / "probes.tsv"
    probes.write_text("T1\t10\t130\n")
    config = tmp_path / "sim.yaml"
    config.write_text(
        f"genome: genome.fa\n"
        f"gtf: annotation.gtf\n"
        f"capture:\n"
        f"  probes: {probes}\n"
        f"  probe_format: transcript\n"
        f"  off_target_weight: 0.5\n"
        f"  binding_per_base: 7\n"
        f"  min_overlap: 4\n"
    )

    cfg = parse_yaml_config(config)

    assert cfg.capture.probes == str(probes)
    assert cfg.capture.probe_format == "transcript"
    assert cfg.capture.off_target_weight == pytest.approx(0.5)
    assert cfg.capture.binding_per_base == pytest.approx(7.0)
    assert cfg.capture.min_overlap == 4


def test_a_capture_key_the_loader_does_not_know_is_refused(tmp_path):
    """Ignored, an unknown key would read as applied: a config carrying ``gdna_split_penalty``, which
    the loader does not know, would claim a setting the simulation never used."""
    probes = tmp_path / "probes.tsv"
    probes.write_text("T1\t10\t130\n")
    config = tmp_path / "sim.yaml"
    config.write_text(
        f"genome: genome.fa\n"
        f"gtf: annotation.gtf\n"
        f"capture:\n"
        f"  probes: {probes}\n"
        f"  gdna_split_penalty: 0.2\n"
    )
    with pytest.raises(ValueError, match="gdna_split_penalty"):
        parse_yaml_config(config)


@pytest.mark.parametrize(
    ("body", "key"),
    [
        ("capture:\n  probes: {probes}\n  format: transcript\n", "format"),
        ("capture:\n  configs:\n    - name: on\n      probes: {probes}\n", "name"),
        ("capture:\n  scenarios:\n    - label: on\n      probes: {probes}\n", "scenarios"),
    ],
    ids=["format", "name", "scenarios"],
)
def test_a_capture_alias_is_refused_only_the_canonical_key_is_read(tmp_path, body, key):
    """A second spelling of a key lets one config carry both, with only one of them applied, so
    `format` for `probe_format`, `name` for `label` and `scenarios` for `configs` are each an unknown
    key. Perturbation: restoring any of the three aliases fails this gate."""
    probes = tmp_path / "probes.tsv"
    probes.write_text("T1\t10\t130\n")
    config = tmp_path / "sim.yaml"
    config.write_text("genome: genome.fa\ngtf: annotation.gtf\n" + body.format(probes=probes))
    with pytest.raises(ValueError, match=rf"unknown key\(s\) \['{key}'\]"):
        parse_yaml_config(config)


def test_parse_yaml_capture_config_sweep(tmp_path):
    probes = tmp_path / "probes.tsv"
    probes.write_text("T1\t10\t130\n")
    config = tmp_path / "sim.yaml"
    config.write_text(
        f"genome: genome.fa\n"
        f"gtf: annotation.gtf\n"
        f"capture:\n"
        f"  off_target_weight: 0.5\n"
        f"  configs:\n"
        f"    - label: off\n"
        f"      enabled: false\n"
        f"    - label: on\n"
        f"      probes: {probes}\n"
        f"      probe_format: transcript\n"
        f"      binding_per_base: 7\n"
    )

    cfg = parse_yaml_config(config)

    assert [scenario.label for scenario in cfg.capture_configs] == ["off", "on"]
    assert cfg.capture_configs[0].config.probes is None
    assert cfg.capture_configs[1].config.probes == str(probes)
    assert cfg.capture_configs[1].config.probe_format == "transcript"
    assert cfg.capture_configs[1].config.off_target_weight == pytest.approx(0.5)
    assert cfg.capture_configs[1].config.binding_per_base == pytest.approx(7.0)


def test_a_condition_seed_reads_its_axes_not_its_name(monkeypatch):
    """The seed is a function of the base seed, the gDNA label and the strand specificity alone: renaming a label or
    the directory name's format (as the move from ``nrna`` to ``nascent`` did) moves no draw."""
    import _sim_grid

    seed = capture_paired_condition_seed(42, "g05", 0.99)
    monkeypatch.setattr(_sim_grid, "condition_dir_name", lambda *a, **k: "any_other_format")
    assert _sim_grid.capture_paired_condition_seed(42, "g05", 0.99) == seed


def test_capture_sweep_uses_paired_condition_seed():
    seed = capture_paired_condition_seed(42, "none", 0.99)

    assert seed == capture_paired_condition_seed(42, "none", 0.99)
    assert seed != capture_paired_condition_seed(42, "high", 0.99)
    assert condition_dir_name("none", 0.99, "none", "off") != condition_dir_name(
        "none",
        0.99,
        "none",
        "on",
    )


def test_whole_genome_simulator_uses_capture_partition_for_assignment(tmp_path):
    genome = MutableGenome(3000, seed=7, name="chr1")
    builder = GeneBuilder(genome)
    builder.add_gene("g1", "+", [{"t_id": "T1", "exons": [(100, 1100)]}])
    builder.add_gene("g2", "+", [{"t_id": "T2", "exons": [(1500, 2500)]}])
    transcripts = builder.get_transcripts()
    fasta = genome.write_fasta(tmp_path)

    probes = tmp_path / "probes.tsv"
    probes.write_text("T1\t400\t520\n")
    sim = WholeGenomeSimulator(
        fasta,
        transcripts,
        SimulationParams(
            sim_seed=11,
            frag_mean=100,
            frag_std=1,
            frag_min=100,
            frag_max=100,
            read_length=50,
        ),
        GDNASimConfig(),
        genomic_refs=[genome.name],
        capture_config=CaptureConfig(probes=str(probes), binding_per_base=10.0),
    )
    try:
        annotated_counts, _ = sim._accumulate_rna_counts(500)
    finally:
        sim.close()

    t1_count = sum(annotated_counts.get(0, {}).values())
    t2_count = sum(annotated_counts.get(1, {}).values())
    assert t1_count > t2_count * 20


def test_generated_probe_tiling_is_non_overlapping_and_centered():
    exact = design_capture_probe_intervals(1200, probe_length=120, probe_density=1.0)
    assert exact == [(i * 120, (i + 1) * 120) for i in range(10)]

    with_slack = design_capture_probe_intervals(1319, probe_length=120, probe_density=1.0)
    assert len(with_slack) == 10
    assert all(end - start == 120 for start, end in with_slack)
    assert all(left[1] <= right[0] for left, right in zip(with_slack, with_slack[1:]))
    assert abs(with_slack[0][0] - (1319 - with_slack[-1][1])) <= 1

    half_density = design_capture_probe_intervals(1200, probe_length=120, probe_density=0.5)
    assert len(half_density) == 5
    assert all(left[1] <= right[0] for left, right in zip(half_density, half_density[1:]))


def test_random_mini_genome_probe_writer_targets_only_captured_transcripts(tmp_path):
    transcripts = [
        _transcript("T1", [(0, 1200)]),
        _transcript("T2", [(2000, 2500)]),
        _transcript("T3", [(3000, 3080)]),
    ]
    probes = tmp_path / "capture_probes.tsv"

    result = write_random_capture_probes(
        transcripts,
        probes,
        capture_fraction=1.0,
        probe_length=120,
        probe_density=0.5,
        seed=7,
    )

    rows = [line.split("\t") for line in probes.read_text().splitlines()[1:]]
    assert result.n_transcripts == 3
    assert result.n_eligible == 2
    assert result.n_captured == 2
    assert result.n_eligible_genes == 2
    assert result.n_captured_genes == 2
    assert result.n_probes == 7
    assert {row[0] for row in rows} == {"T1", "T2"}

    by_transcript: dict[str, list[tuple[int, int]]] = {}
    for transcript_id, start, end in rows:
        by_transcript.setdefault(transcript_id, []).append((int(start), int(end)))
    for intervals in by_transcript.values():
        assert all(end - start == 120 for start, end in intervals)
        assert all(left[1] <= right[0] for left, right in zip(intervals, intervals[1:]))


def test_random_probe_writer_outputs_bed12_for_sj_spanning_probe(tmp_path):
    transcripts = [_transcript("T", [(100, 200), (400, 500)])]
    probes = tmp_path / "capture_probes.tsv"
    bed = tmp_path / "capture_probes.bed"

    result = write_random_capture_probes(
        transcripts,
        probes,
        capture_fraction=1.0,
        probe_length=120,
        probe_density=1.0,
        seed=7,
    )

    assert result.bed_path == bed
    fields = bed.read_text().strip().split("\t")
    assert fields[:6] == ["chr1", "140", "460", "T:probe_1", "0", "+"]
    assert fields[9] == "2"
    assert fields[10] == "60,60"
    assert fields[11] == "0,260"


def test_random_probe_writer_masks_shared_isoform_sequence_by_abundance(tmp_path, at_optimum):
    transcripts = [
        _transcript("LOW", [(100, 200), (300, 400)], abundance=10.0, gene_id="G"),
        _transcript("HIGH", [(100, 200), (300, 400)], abundance=1000.0, gene_id="G"),
    ]
    probes = tmp_path / "capture_probes.tsv"
    bed = tmp_path / "capture_probes.bed"

    result = write_random_capture_probes(
        transcripts,
        probes,
        capture_fraction=1.0,
        probe_length=100,
        probe_density=1.0,
        seed=7,
    )

    rows = [line.split("\t") for line in probes.read_text().splitlines()[1:]]
    assert result.n_captured == 2
    assert result.n_eligible_genes == 1
    assert result.n_captured_genes == 1
    assert result.n_probes == 2
    assert {row[0] for row in rows} == {"HIGH"}

    sampler = CaptureSampler.from_config(
        CaptureConfig(probes=str(bed), probe_format="bed12", binding_per_base=1.0),
        transcripts,
        {"chr1": 1000},
        fasta=at_optimum,
    )

    assert sampler.fragment_weight("transcript", 0, 200, 0, 100) > 1.0
    assert sampler.fragment_weight("transcript", 1, 200, 0, 100) > 1.0


def test_random_probe_writer_selects_capture_pool_by_gene(tmp_path):
    transcripts = [
        _transcript("GA.1", [(0, 240)], gene_id="GA"),
        _transcript("GA.2", [(500, 740)], gene_id="GA"),
        _transcript("GB.1", [(1000, 1240)], gene_id="GB"),
        _transcript("GB.2", [(1500, 1740)], gene_id="GB"),
    ]
    probes = tmp_path / "capture_probes.tsv"

    result = write_random_capture_probes(
        transcripts,
        probes,
        capture_fraction=0.5,
        probe_length=120,
        probe_density=1.0,
        seed=7,
    )

    rows = [line.split("\t") for line in probes.read_text().splitlines()[1:]]
    row_genes = {row[0].split(".")[0] for row in rows}
    expected_by_gene = {
        "GA": {"GA.1", "GA.2"},
        "GB": {"GB.1", "GB.2"},
    }

    assert result.n_eligible == 4
    assert result.n_captured == 2
    assert result.n_eligible_genes == 2
    assert result.n_captured_genes == 1
    assert len(row_genes) == 1
    assert {row[0] for row in rows} == expected_by_gene[next(iter(row_genes))]


# ── ``CaptureSampler.partition_array`` against brute-force enumeration over every start ──────────
#
# The capture partition path dominates a capture-on simulation and is therefore optimised, and the
# standing rule is that every divisor is unit-tested against brute-force enumeration. So the
# optimisation is gated on equality with a reference that literally loops over start positions and
# takes the max. That oracle is deliberately naive and slow — an explicit Python loop, no numpy, no
# helper shared with the implementation, because a validator that calls the builder's own helper
# validates nothing. The matrix below covers what the real panel deliberately does not, so the
# optimisation cannot silently encode a property of one panel: probes of unequal length (the panel is
# uniformly 120 bp); probes whose start-ranges do and do not interact, both regimes being live across
# the fragment lengths swept; ``min_overlap > 1``, which zeroes part of each trapezoid; a fragment
# longer than, equal to and flush against the template length; a transcript with no probes, and a
# pool where no transcript has probes.


def brute_force_partition(
    intervals: list[ProbeInterval],
    seq_len: int,
    frag_len: int,
    *,
    off_target_weight: float,
    binding_per_base: float,
    min_overlap: int,
) -> float:
    """The definition, spelled out: for every start, the fragment's best strength times overlap with one
    contiguous probe part, summed over starts. A fragment hybridises through one contiguous stretch, so separate
    parts — of different probes, or of one probe split across an intron — never add."""
    total = 0.0
    for start in range(max(0, seq_len - frag_len + 1)):
        total += off_target_weight
        best = 0.0
        for interval in intervals:
            overlap = min(start + frag_len, interval.end) - max(start, interval.start)
            if overlap < min_overlap or overlap <= 0:
                continue
            best = max(best, interval.strength * overlap)
        total += binding_per_base * best
    return total


def make_sampler(intervals_by_key: dict[int, list[ProbeInterval]], **overrides) -> CaptureSampler:
    """A sampler whose annotated RNA intervals are injected directly, bypassing probe-file parsing."""
    config = CaptureConfig(
        probes="unused",
        probe_format="transcript",
        off_target_weight=overrides.get("off_target_weight", 1.0),
        binding_per_base=overrides.get("binding_per_base", 10.0),
        min_overlap=overrides.get("min_overlap", 1),
    )
    # Built through the real `__init__`, never `__new__`: only the probe intervals are then injected,
    # which is the one thing this fixture exists to control. A fixture that bypasses the constructor
    # and hand-sets a few attributes tests its own rebuild: any state `__init__` gains is absent here,
    # and the whole file fails with `AttributeError` while the sampler works in production.
    sampler = CaptureSampler(config, transcripts=(), ref_lengths={}, enabled=True)
    sampler._transcript_intervals = intervals_by_key
    return sampler


def iv(start: int, end: int, strength: float = 1.0) -> ProbeInterval:
    return ProbeInterval(start=start, end=end, strength=strength)


# ── the layouts. Each is a named shape the optimisation could get wrong differently ────────────────
LAYOUTS: dict[str, list[ProbeInterval]] = {
    "single probe, mid-template": [iv(300, 420)],
    "single probe, flush at start": [iv(0, 120)],
    "single probe, flush at end": [iv(880, 1000)],
    "two probes, far apart": [iv(100, 220), iv(700, 820)],
    "two probes, adjacent (gap 2)": [iv(100, 220), iv(222, 342)],
    "two probes, UNEQUAL length": [iv(100, 160), iv(300, 700)],
    "two parts, OVERLAPPING": [iv(100, 220), iv(160, 280)],
    "three probes, dense": [iv(100, 220), iv(240, 360), iv(380, 500)],
    "a split probe's two separate parts": [iv(100, 160), iv(400, 460)],
    # probes bind at their own strengths: a fragment binds the part with the largest strength times overlap
    "two OVERLAPPING parts of UNEQUAL strength": [iv(100, 220, 1.0), iv(160, 280, 0.25)],
    "a weak long probe beside a strong short one": [iv(100, 160, 0.9), iv(160, 560, 0.2)],
    "three probes of three strengths, dense": [
        iv(100, 220, 0.9),
        iv(240, 360, 0.5),
        iv(380, 500, 0.1),
    ],
    "no probes": [],
}

#: The layout the gDNA space is made of: every probe that spans an intron lands in genomic coordinates as
#: separate parts.
SPLIT_LAYOUT = "a split probe's two separate parts"
BATCHABLE_LAYOUTS = list(LAYOUTS)

FRAGMENT_LENGTHS = [1, 2, 50, 119, 120, 121, 200, 500, 999, 1000, 1001, 2000]
SEQ_LEN = 1000


class TestAgainstBruteForce:
    """Every case goes through `partition_array` — the batched path — not the scalar one."""

    @pytest.mark.parametrize("layout_name", BATCHABLE_LAYOUTS)
    @pytest.mark.parametrize("frag_len", FRAGMENT_LENGTHS)
    def test_partition_array_matches_enumeration(self, layout_name: str, frag_len: int) -> None:
        intervals = LAYOUTS[layout_name]
        sampler = make_sampler({0: intervals} if intervals else {})
        expected = brute_force_partition(
            intervals,
            SEQ_LEN,
            frag_len,
            off_target_weight=1.0,
            binding_per_base=10.0,
            min_overlap=1,
        )
        lengths = np.array([SEQ_LEN], dtype=np.int64)
        actual = float(sampler.partition_array("transcript", [0], lengths, frag_len)[0])
        assert actual == pytest.approx(expected, rel=1e-12, abs=1e-9), (
            f"{layout_name} at w={frag_len}: got {actual}, enumeration says {expected}"
        )

    @pytest.mark.parametrize("layout_name", list(LAYOUTS))
    @pytest.mark.parametrize("frag_len", FRAGMENT_LENGTHS)
    def test_the_scalar_path_also_matches_enumeration(
        self, layout_name: str, frag_len: int
    ) -> None:
        """`partition` (one key) is gated against the same enumeration as the batched call."""
        intervals = LAYOUTS[layout_name]
        sampler = make_sampler({0: intervals} if intervals else {})
        expected = brute_force_partition(
            intervals,
            SEQ_LEN,
            frag_len,
            off_target_weight=1.0,
            binding_per_base=10.0,
            min_overlap=1,
        )
        assert sampler.partition("transcript", 0, SEQ_LEN, frag_len) == pytest.approx(
            expected, rel=1e-12, abs=1e-9
        )

    @pytest.mark.parametrize("min_overlap", [1, 5, 60, 121])
    @pytest.mark.parametrize("frag_len", [50, 200, 500])
    def test_min_overlap_gate_matches_enumeration(self, min_overlap: int, frag_len: int) -> None:
        intervals = LAYOUTS["three probes, dense"]
        sampler = make_sampler({0: intervals}, min_overlap=min_overlap)
        expected = brute_force_partition(
            intervals,
            SEQ_LEN,
            frag_len,
            off_target_weight=1.0,
            binding_per_base=10.0,
            min_overlap=min_overlap,
        )
        lengths = np.array([SEQ_LEN], dtype=np.int64)
        actual = float(sampler.partition_array("transcript", [0], lengths, frag_len)[0])
        assert actual == pytest.approx(expected, rel=1e-12, abs=1e-9)

    def test_a_multi_key_pool_matches_enumeration_key_by_key(self) -> None:
        """The batched path shares one buffer across keys. A key writing outside its own slice, or a
        rank colliding between keys, only shows up with several keys of different lengths at once."""
        names = list(BATCHABLE_LAYOUTS)
        intervals_by_key = {i: LAYOUTS[name] for i, name in enumerate(names)}
        sampler = make_sampler(intervals_by_key)
        lengths = np.array([SEQ_LEN + 137 * i for i in range(len(names))], dtype=np.int64)

        for frag_len in (50, 200, 500, 1200):
            actual = sampler.partition_array(
                "transcript", list(range(len(names))), lengths, frag_len
            )
            for key, name in enumerate(names):
                expected = brute_force_partition(
                    LAYOUTS[name],
                    int(lengths[key]),
                    frag_len,
                    off_target_weight=1.0,
                    binding_per_base=10.0,
                    min_overlap=1,
                )
                assert actual[key] == pytest.approx(expected, rel=1e-12, abs=1e-9), (
                    f"key {key} ({name}) at w={frag_len}"
                )

    def test_a_split_probes_parts_are_never_summed(self) -> None:
        """A fragment over both parts of a split probe binds the better part, not their sum. This is
        the case the gDNA space is made of, so the gate reads a fragment long enough to hold both."""
        intervals = LAYOUTS[SPLIT_LAYOUT]
        sampler = make_sampler({0: intervals})
        # a 400-base fragment from 80 holds 60 of each part: its weight is one part's, 1 + 10 * 60
        assert sampler.fragment_weight("transcript", 0, SEQ_LEN, 80, 400) == pytest.approx(601.0)
        sampler = make_sampler({0: intervals})
        lengths = np.array([SEQ_LEN], dtype=np.int64)
        for frag_len in (50, 200, 500):
            expected = brute_force_partition(
                intervals,
                SEQ_LEN,
                frag_len,
                off_target_weight=1.0,
                binding_per_base=10.0,
                min_overlap=1,
            )
            assert float(
                sampler.partition_array("transcript", [0], lengths, frag_len)[0]
            ) == pytest.approx(expected, rel=1e-12, abs=1e-9)


class TestPartitionArray:
    """`partition_array` must agree with `partition` element for element — it is the batched form."""

    @pytest.mark.parametrize("frag_len", [50, 200, 500, 1200])
    def test_array_agrees_with_the_scalar_over_a_mixed_pool(self, frag_len: int) -> None:
        names = list(BATCHABLE_LAYOUTS)
        intervals_by_key = {i: LAYOUTS[name] for i, name in enumerate(names)}
        intervals_by_key[len(names)] = []  # a transcript with no probes, in the middle of the pool
        lengths = np.array([SEQ_LEN + 37 * i for i in range(len(intervals_by_key))], dtype=np.int64)
        sampler = make_sampler(intervals_by_key)

        actual = sampler.partition_array("transcript", range(len(lengths)), lengths, frag_len)
        expected = np.array(
            [
                sampler.partition("transcript", key, int(lengths[key]), frag_len)
                for key in range(len(lengths))
            ]
        )
        np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-9)

    def test_a_key_absent_from_the_call_does_not_leak_into_another(self) -> None:
        """`partition_array` may be called with a subset of keys, as the live-abundance filter does.
        A key left out must not shift the buffer slices of the keys left in."""
        intervals_by_key = {
            0: LAYOUTS["three probes, dense"],
            1: LAYOUTS["two probes, far apart"],
            2: LAYOUTS["single probe, mid-template"],
        }
        sampler = make_sampler(intervals_by_key)
        lengths_all = np.array([SEQ_LEN, SEQ_LEN + 500, SEQ_LEN + 900], dtype=np.int64)
        full = sampler.partition_array("transcript", [0, 1, 2], lengths_all, 200)
        subset = sampler.partition_array("transcript", [0, 2], lengths_all[[0, 2]], 200)
        np.testing.assert_allclose(subset, full[[0, 2]], rtol=1e-12, atol=1e-9)

    def test_a_pool_where_nothing_is_on_panel_is_pure_off_target(self) -> None:
        sampler = make_sampler({})
        lengths = np.array([1000, 500, 250], dtype=np.int64)
        actual = sampler.partition_array("transcript", range(3), lengths, 200)
        np.testing.assert_array_equal(actual, lengths - 200 + 1)

    def test_templates_shorter_than_the_fragment_contribute_nothing(self) -> None:
        sampler = make_sampler({0: LAYOUTS["three probes, dense"]})
        lengths = np.array([150], dtype=np.int64)
        assert sampler.partition_array("transcript", range(1), lengths, 200)[0] == 0.0


class TestNoUnboundedCache:
    """A per-call cache here costs tens of gigabytes and never hits.

    `partition_array` visits each (key, fragment length) pair exactly once, and `sample_starts` is
    driven by a counts dict keyed by exactly that pair, so anything keyed per call is written and
    never read back. This pins that no such state exists.
    """

    def test_no_per_call_state_accumulates_across_fragment_lengths(self) -> None:
        """One dict may hold one entry per width. A cache keyed per call grows without ever being
        read; `_partition_memo` is read back by every later condition sharing the capture panel, and
        it is bounded because a different template population clears it. So every other dict must not
        grow, and the memo must be bounded by the number of distinct widths rather than by the number
        of calls.
        """
        sampler = make_sampler({i: LAYOUTS["three probes, dense"] for i in range(40)})
        lengths = np.full(40, SEQ_LEN, dtype=np.int64)
        sizes_before = {k: len(v) for k, v in vars(sampler).items() if isinstance(v, dict)}
        widths = list(range(50, 350))
        for frag_len in widths:
            sampler.partition_array("transcript", range(40), lengths, frag_len)
        for name, size in sizes_before.items():
            if name == "_partition_memo":
                continue
            grown = len(getattr(sampler, name)) - size
            assert grown <= 1, (
                f"{name} grew by {grown} entries across 300 fragment lengths. Anything that scales "
                f"with fragment length here is the 38 GB coming back."
            )
        assert len(sampler._partition_memo) == len(widths), (
            "the memo holds exactly one entry per width"
        )

        # repeating the same sweep must add nothing: that is what makes it a cache rather than a leak
        for frag_len in widths:
            sampler.partition_array("transcript", range(40), lengths, frag_len)
        assert len(sampler._partition_memo) == len(widths), "a repeat sweep must be pure cache hits"

        # and a different template population must not accumulate beside the first
        other = np.full(40, SEQ_LEN + 1, dtype=np.int64)
        for frag_len in widths:
            sampler.partition_array("transcript", range(40), other, frag_len)
        assert len(sampler._partition_memo) == len(widths), (
            "a second population must CLEAR the memo, not accumulate beside it — that is the 38 GB"
        )

    def test_the_memo_returns_what_recomputation_would(self) -> None:
        """A cache that returns a stale or aliased vector is worse than no cache. Every width is
        compared against a freshly-built sampler's answer, and the returned array must be a copy (a
        caller mutating its result must not poison the memo)."""
        layout = {i: LAYOUTS["three probes, dense"] for i in range(4)}
        cached_sampler = make_sampler(layout)
        lengths = np.full(4, SEQ_LEN, dtype=np.int64)
        for frag_len in (60, 120, 121, 200):
            first = cached_sampler.partition_array("transcript", range(4), lengths, frag_len)
            first[:] = -12345.0  # a caller mutating its result
            again = cached_sampler.partition_array("transcript", range(4), lengths, frag_len)
            fresh = make_sampler(layout).partition_array("transcript", range(4), lengths, frag_len)
            np.testing.assert_allclose(again, fresh, err_msg=f"memo differs at width {frag_len}")

    def test_sample_starts_does_not_accumulate_state_either(self) -> None:
        sampler = make_sampler({0: LAYOUTS["three probes, dense"]})
        rng = np.random.default_rng(0)
        sizes_before = {k: len(v) for k, v in vars(sampler).items() if isinstance(v, dict)}
        for frag_len in range(50, 350):
            sampler.sample_starts("transcript", 0, SEQ_LEN, frag_len, 3, rng)
        for name, size in sizes_before.items():
            grown = len(getattr(sampler, name)) - size
            assert grown <= 1, f"{name} grew by {grown} entries across 300 fragment lengths"


# ── Hybrid capture selects for length, and it has to do so in the marginal ──────────────────────
#
# Hybrid capture works by hybridisation of probes to sequence. A short fragment presents less
# sequence to hybridise, binds less well, and is captured less efficiently, so capture selects for
# longer fragments — gDNA and RNA alike. Two consequences are not optional: the post-capture
# distributions are the true baseline, because the pre-capture ones describe a library that was never
# sequenced; and capture narrows the gDNA-to-RNA length gap whenever gDNA is the shorter component,
# because the short tail it removes is disproportionately gDNA. The failure these gates guard is
# drawing the length marginal first, capture-blind, then computing a capture-aware per-template
# opportunity ``total_eff(w)`` and discarding it by normalising within each length: capture can then
# move only where a fragment lands, never whether its length survives, and the post-capture truth
# summaries come out identical to the pre-capture ones. What must hold instead is
# ``f_post(w) ∝ f_pre(w) · total_eff(w)``. The selection gates are directional and carry no
# threshold, because choosing a magnitude would be inventing the capture efficiency curve, which the
# no-magic-numbers rule forbids — the sign is physics, the magnitude is whatever ``binding_per_base``
# and the probe length imply. The narrowing gate is conditional on gDNA being the shorter, broader
# component, which is what this fixture is; never assume that ordering in general, because for other
# library types it reverses.


GENOMIC_REFS = ["chrA", "chrB"]

#: Fragment-length parameters taken from a real cfRNA library's pools — the count-weighted mean and
#: sd of each, not chosen round numbers.
RNA_LENGTH = dict(frag_mean=206.0, frag_std=98.0, frag_min=50, frag_max=800)
GDNA_LENGTH = dict(frag_mean=157.0, frag_std=125.0, frag_min=40, frag_max=1000)


def _panel_transcript(t_id, ref, exons, abundance) -> Transcript:
    transcript = Transcript(
        ref=ref,
        strand=Strand.POS,
        exons=[Interval(start, end) for start, end in exons],
        t_id=t_id,
        g_id=f"g_{t_id}",
        g_name=f"g_{t_id}",
        abundance=abundance,
    )
    transcript.compute_length()
    return transcript


@pytest.fixture(scope="module")
def panel(tmp_path_factory):
    """Two 200 kb genomic references carrying 24 transcripts, half of them on a probe panel.

    Sized so a probe run is a small neighbourhood inside a large template, the regime in which
    capture's length preference is a real reweighting instead of a boundary effect.
    """
    tmp_path = tmp_path_factory.mktemp("capture_length")
    rng = np.random.default_rng(11)
    lengths = {"chrA": 200_000, "chrB": 200_000}
    sequences = {name: "".join(random_dna_array(n, rng)) for name, n in lengths.items()}
    fasta = write_fasta_sequences(tmp_path / "genome.fa", sequences)

    transcripts = []
    for ref_index, ref in enumerate(GENOMIC_REFS):
        for i in range(12):
            start = 5_000 + i * 15_000
            # Two exons, so the transcript is 4,000 nt of spliced sequence over a 9,000 bp span.
            exons = [(start, start + 2_000), (start + 7_000, start + 9_000)]
            transcripts.append(
                _panel_transcript(f"T{ref_index}_{i}", ref, exons, abundance=100.0 * (i + 1))
            )

    # Probes on every other transcript, one 120 bp probe well inside the spliced sequence.
    probes = tmp_path / "probes.tsv"
    rows = ["transcript_id\tstart\tend"]
    for index, transcript in enumerate(transcripts):
        if index % 2 == 0:
            rows.append(f"{transcript.t_id}\t1500\t1620")
    probes.write_text("\n".join(rows) + "\n")
    return fasta, transcripts, str(probes)


def _simulator(fasta, transcripts, probes, *, seed=23):
    return WholeGenomeSimulator(
        fasta,
        transcripts,
        SimulationParams(sim_seed=seed, read_length=100, **RNA_LENGTH),
        GDNASimConfig(**GDNA_LENGTH),
        genomic_refs=GENOMIC_REFS,
        capture_config=(
            CaptureConfig(probes=probes, probe_format="transcript", binding_per_base=10.0)
            if probes is not None
            else None
        ),
    )


def _mean(length_counts: dict[int, int]) -> float:
    n = sum(length_counts.values())
    return sum(length * count for length, count in length_counts.items()) / n


def _gdna_lengths(simulator, n: int) -> dict[int, int]:
    counts: dict[int, int] = {}
    for (_ref_index, length), count in simulator._accumulate_gdna_counts(n).items():
        counts[length] = counts.get(length, 0) + count
    return counts


def _annotated_lengths(simulator, n: int) -> dict[int, int]:
    counts: dict[int, int] = {}
    annotated, _nascent = simulator._accumulate_rna_counts(n)
    for per_length in annotated.values():
        for length, count in per_length.items():
            counts[length] = counts.get(length, 0) + count
    return counts


@pytest.fixture(scope="module")
def arms(panel):
    """``{"off"|"on": {"gdna": mean, "rna": mean}}``: capture is the only thing varied.

    Each pool gets its own freshly seeded simulator, and that is what makes this an A/B. A
    simulator's first use of its RNG is the pre-capture length draw, so a fresh instance per pool
    means both arms draw the same pre-capture lengths and every difference downstream is
    attributable to capture. Measuring both pools from one instance does not: the gDNA pool consumes
    a different amount of RNG in each arm, so the RNA draw that follows it differs between the arms
    by accident, and with the reweighting removed from the RNA pool the RNA gate would still read a
    rise.
    """
    fasta, transcripts, probes = panel
    n = 20_000
    result = {}
    for label, probe_file in (("off", None), ("on", probes)):
        gdna_sim = _simulator(fasta, transcripts, probe_file)
        try:
            gdna = _gdna_lengths(gdna_sim, n)
        finally:
            gdna_sim.close()
        rna_sim = _simulator(fasta, transcripts, probe_file)
        try:
            rna = _annotated_lengths(rna_sim, n)
        finally:
            rna_sim.close()
        result[label] = {
            "gdna": _mean(gdna),
            "rna": _mean(rna),
            "n_gdna": sum(gdna.values()),
            "n_rna": sum(rna.values()),
        }
    return result


class TestCaptureMovesTheLengthMarginal:
    def test_the_arms_are_the_same_size(self, arms):
        """Every requested fragment is still allocated — the reweighting is not a filter."""
        for label, values in arms.items():
            assert values["n_gdna"] == 20_000, label
            assert values["n_rna"] == 20_000, label

    def test_gdna_mean_length_rises_under_capture(self, arms):
        """Strictly greater. Byte-identical arms are the falsification."""
        off, on = arms["off"]["gdna"], arms["on"]["gdna"]
        assert on > off, f"gDNA mean length {off:.2f} (off) -> {on:.2f} (on)"

    def test_capture_also_lengthens_the_rna_pool(self, arms):
        """The principle applies to gDNA and RNA alike — a probe hybridises to either."""
        off, on = arms["off"]["rna"], arms["on"]["rna"]
        assert on > off, f"RNA mean length {off:.2f} (off) -> {on:.2f} (on)"

    def test_the_gdna_to_rna_length_gap_narrows_under_capture(self, arms):
        """`mu_g - mu_r` is the only thing that would let fragment length identify composition: at
        equal component means it carries exactly zero information at any depth."""
        gap_off = abs(arms["off"]["gdna"] - arms["off"]["rna"])
        gap_on = abs(arms["on"]["gdna"] - arms["on"]["rna"])
        assert gap_on < gap_off, f"|mu_g - mu_r| {gap_off:.2f} (off) -> {gap_on:.2f} (on)"

    def test_the_short_tail_is_what_capture_removes(self, panel):
        """The mechanism, not just its sign: the deficit is concentrated at the short end."""
        fasta, transcripts, probes = panel
        n = 20_000
        histograms = {}
        for label, probe_file in (("off", None), ("on", probes)):
            simulator = _simulator(fasta, transcripts, probe_file)
            try:
                histograms[label] = _gdna_lengths(simulator, n)
            finally:
                simulator.close()

        def share_below(counts, limit):
            total = sum(counts.values())
            return sum(c for length, c in counts.items() if length < limit) / total

        assert share_below(histograms["on"], 100) < share_below(histograms["off"], 100)


class TestTheOnProbeConditional:
    """A guard rather than a falsification.

    "On-target gDNA is longer than off-target" holds even when capture is not length-selective at
    all, because the conditional is right either way: at a fixed width, the probability of landing on
    a probe rises with the width. What a non-selective engine misses is the marginal (it normalises
    ``total_eff(w)`` away, so the length distribution never moves), so the marginal gate above is the
    falsification and this one guards the conditional.

    An on-target population defined by the start's territory cannot be satisfied by any capture model
    of this form, and reads inverted: conditioned on being captured, a fragment whose start is in the
    intron is one long enough to reach the probe, so an intronic start carries weight ~ w^2/2 while an
    exonic start carries ~ p^2/2, flat in w.
    """

    def test_the_on_probe_share_of_capture_mass_rises_with_fragment_length(
        self, tmp_path, at_optimum
    ):
        """Checked against the closed form, not against a recorded number.

        For a probe ``[b, e)`` sitting far enough inside a template that no start is truncated,
        ``sum_s overlap(s, w) = (e - b) * w`` exactly — every probe base is covered by exactly ``w``
        of the admissible starts. So the capture-weighted opportunity is
        ``off_target * (L - w + 1) + binding_per_base * p * w``, whose probe-attributable share is
        strictly increasing in ``w``. That is the whole of "capture selects for length".
        """
        transcript_length, probe_start, probe_length = 20_000, 8_000, 120
        transcript = _panel_transcript("T", "chrA", [(0, transcript_length)], 100.0)
        probes = tmp_path / "probes.tsv"
        probes.write_text(
            f"transcript_id\tstart\tend\nT\t{probe_start}\t{probe_start + probe_length}\n"
        )
        config = CaptureConfig(
            probes=str(probes),
            probe_format="transcript",
            off_target_weight=1.0,
            binding_per_base=10.0,
        )
        sampler = CaptureSampler.from_config(
            config, [transcript], {"chrA": transcript_length}, fasta=at_optimum
        )

        shares = []
        for width in (60, 120, 240, 480, 800):
            total = sampler.partition("transcript", 0, transcript_length, width)
            baseline = config.off_target_weight * (transcript_length - width + 1)
            expected = baseline + config.binding_per_base * probe_length * width
            assert total == pytest.approx(expected), f"width {width}"
            shares.append((total - baseline) / total)

        assert shares == sorted(shares)
        assert shares[0] < shares[-1]


# ── probes on transcripts the index merged ───────────────────────────────────────────────────────


def _many_exon_genes(n_genes: int = 60, n_exons: int = 8) -> list[Transcript]:
    """Genes of ``n_exons`` 400-base exons, 2 kb apart, 40 kb between genes."""
    return [
        Transcript(
            ref="chr1",
            strand=Strand.POS,
            exons=[
                Interval(40_000 * g + 2_000 * e, 40_000 * g + 2_000 * e + 400)
                for e in range(n_exons)
            ],
            t_id=f"t{g}",
            g_id=f"g{g}",
        )
        for g in range(n_genes)
    ]


@pytest.mark.parametrize("name", sorted(SEEDS))
def test_a_scattered_design_probes_part_of_a_gene(name):
    """The panels a capture reader is judged on beside the even one must hold genes with probed and unprobed exons:
    on a panel that probes whole genes, sharing a level across a gene scores well whether or not it is right."""
    genes = _many_exon_genes()
    probes = design(genes, name)
    assert probes == design(genes, name) and len(set(probes)) == len(probes)
    starts = np.array([start for _, start in probes])
    probed = np.array(
        [[((starts < x.end) & (starts + 120 > x.start)).any() for x in g.exons] for g in genes]
    )
    share = probed.mean(axis=1)
    assert ((share > 0) & (share < 1)).mean() > 0.3
    if name == "one-per-gene":
        assert probed.sum(axis=1).max() == 1 and 0.25 < probed.any(axis=1).mean() < 0.75


def test_a_scattered_probe_on_unknown_bases_is_dropped(tmp_path):
    fasta = tmp_path / "genome.fa"
    write_fasta_sequences(fasta, {"chr1": "A" * 300 + "N" * 300 + "C" * 300})
    probes = [("chr1", 100), ("chr1", 181), ("chr1", 300), ("chr1", 480), ("chr1", 481)]
    assert on_known_bases(probes, fasta) == [("chr1", 100), ("chr1", 181), ("chr1", 481)]


def test_a_probe_naming_a_merged_duplicate_binds_its_kept_twin(tmp_path, at_optimum):
    """A panel may be designed on the raw annotation, and the index folds identical transcripts into one
    (`--collapse-duplicate-transcripts`), recording each dropped id as the kept one's alias. A probe naming a dropped
    id binds the kept twin, the same molecule.

    Perturbation: skipping the alias leaves the twin with no probe."""
    probes = tmp_path / "probes.tsv"
    probes.write_text("transcript_id\tstart\tend\nT_dropped\t200\t320\n")
    kept = _transcript("T", [(0, 2000)])
    kept.aliases = ("T_dropped",)
    sampler = CaptureSampler.from_config(
        CaptureConfig(probes=str(probes), binding_per_base=1.0, off_target_weight=1.0),
        [kept],
        {"chr1": 2000},
        fasta=at_optimum,
    )
    assert sampler.fragment_weight("transcript", 0, 2000, 250, 200) == pytest.approx(71.0)


def test_a_probe_naming_no_transcript_is_refused(tmp_path, at_optimum):
    """A probe whose transcript is neither in the index nor an alias of one names a panel built for another
    annotation: refused, never skipped, since a skipped probe is coverage the truth silently lacks."""
    probes = tmp_path / "probes.tsv"
    probes.write_text("transcript_id\tstart\tend\nT_nowhere\t200\t320\n")
    with pytest.raises(ValueError, match="T_nowhere"):
        CaptureSampler.from_config(
            CaptureConfig(probes=str(probes), binding_per_base=1.0),
            [_transcript("T", [(0, 2000)])],
            {"chr1": 2000},
            fasta=at_optimum,
        )


def test_the_simulators_transcripts_carry_the_aliases_the_index_recorded(tmp_path):
    """`load_transcripts_from_index` is the simulator's transcriptome, and the probe loader resolves a dropped
    duplicate through the kept transcript's aliases, so the loader must restore them from the index."""
    from rigel.index import TranscriptIndex
    from rigel.sim.transcriptome import load_transcripts_from_index

    fasta = tmp_path / "genome.fa"
    fasta.write_text(">chr1\n" + "ACGT" * 500 + "\n")
    pysam.faidx(str(fasta))
    gtf = tmp_path / "ann.gtf"
    gtf.write_text(
        'chr1\tsrc\texon\t1\t300\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tsrc\texon\t401\t700\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tsrc\texon\t1\t300\t.\t+\t.\tgene_id "G1"; transcript_id "T1dup";\n'
        'chr1\tsrc\texon\t401\t700\t.\t+\t.\tgene_id "G1"; transcript_id "T1dup";\n'
    )
    TranscriptIndex.build(
        str(fasta),
        str(gtf),
        str(tmp_path / "idx"),
        write_tsv=False,
        collapse_duplicate_transcripts=True,
    )
    transcripts = load_transcripts_from_index(tmp_path / "idx")
    aliases = {t.t_id: t.aliases for t in transcripts if not t.is_synthetic}
    assert sorted(aliases) in (["T1"], ["T1dup"])
    (kept,) = aliases
    assert aliases[kept] == (({"T1", "T1dup"} - {kept}).pop(),)


def test_the_probe_writer_refuses_a_bed_target_before_writing(tmp_path):
    """The panel is written twice, a TSV at the target and a BED12 beside it (``<target>.bed``). A ``.bed`` target is
    its own sibling, so two handles would write one file; the writer refuses it and leaves the file as it was."""
    target = tmp_path / "test_probes.bed"
    target.write_text("rendered\n")
    with pytest.raises(ValueError, match=r"\.bed"):
        write_random_capture_probes(
            [_transcript("T1", [(0, 1200)])], target, capture_fraction=1.0, probe_length=120, seed=7
        )
    assert target.read_text() == "rendered\n"


# ── a probe binds at a strength its own sequence's GC content gives ──────────────────────────────
#
# Capture falls away at both GC extremes, so a probe binds at ``2 ** -((gc − gc_optimum) / gc_half_distance) ** 2``
# times ``binding_per_base``, its GC read from its own sequence: a probe split across a junction is one probe, its
# blocks joined, and its parts share that strength. A fragment binds the one part with the largest strength times
# overlap. Each gate below names the mistake it catches.


def _genome(length: int, placed: dict[int, str]) -> str:
    """``length`` bases of ``ACGT`` filler with each sequence of ``placed`` written at its offset."""
    bases = list(("ACGT" * (length // 4 + 1))[:length])
    for offset, sequence in placed.items():
        bases[offset : offset + len(sequence)] = sequence
    return "".join(bases)


def _composed(n: int, n_gc: int) -> str:
    """``n`` known bases, ``n_gc`` of them G or C."""
    return ("GC" * n)[:n_gc] + ("AT" * n)[: n - n_gc]


@pytest.mark.parametrize(
    "rows, said",
    [
        (
            "chr1\t180\t440\tp\t0\t+\t180\t440\t0\t1\t260\t0\nchr1\tx\t440\tq\t0\t+\t180\t440\t0\t1\t260\t0\n",
            "must be integers",
        ),
        ("chr1\t180\t440\tp\t0\t+\t180\t440\t0\t2\t0,40\t0,220\n", "holds no base"),
    ],
)
def test_a_bed12_probe_the_loader_cannot_read_is_refused_not_dropped(
    tmp_path, at_optimum, rows, said
):
    """A row past the first whose coordinates are not integers, and a block of no bases, are refused as the
    transcript format refuses a bad row, never skipped."""
    bed = tmp_path / "probes.bed"
    bed.write_text(rows)
    with pytest.raises(ValueError, match=said):
        CaptureSampler.from_config(
            CaptureConfig(probes=str(bed), probe_format="bed12", binding_per_base=1.0),
            [_transcript("T", [(100, 200), (400, 500)])],
            {"chr1": 1000},
            fasta=at_optimum,
        )


def _bed12(path: Path, rows: list[tuple[str, list[tuple[int, int]]]]) -> Path:
    """One BED12 line per probe, ``(ref, blocks)`` with absolute genomic blocks."""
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


def _sampler_on(tmp_path, sequence: str, rows, transcripts=(), **config) -> CaptureSampler:
    """A BED12 panel on one ``chr1`` of ``sequence``, its probes weighed by their sequence."""
    fasta_path = write_fasta_sequences(tmp_path / "genome.fa", {"chr1": sequence})
    bed = _bed12(tmp_path / "probes.bed", rows)
    cfg = CaptureConfig(
        probes=str(bed),
        probe_format="bed12",
        off_target_weight=1.0,
        binding_per_base=10.0,
        **config,
    )
    with pysam.FastaFile(str(fasta_path)) as fasta:
        sampler = CaptureSampler.from_config(
            cfg, list(transcripts), {"chr1": len(sequence)}, fasta=fasta
        )
        sampler.mask_unknown_sequence(fasta, ["chr1"])
    return sampler


def test_the_strength_is_one_at_the_optimum_half_at_the_half_distance_and_falls_at_both_extremes():
    """The form: 1 at ``gc_optimum``, ½ at ``gc_optimum ± gc_half_distance``, symmetric, and falling monotonically
    away on both sides, never reaching 0. Perturbation: a one-sided or a linear form fails a side."""
    cfg = CaptureConfig()
    assert gc_strength(cfg.gc_optimum, cfg) == 1.0
    for side in (-1.0, 1.0):
        assert gc_strength(cfg.gc_optimum + side * cfg.gc_half_distance, cfg) == pytest.approx(0.5)
    below = np.linspace(0.0, cfg.gc_optimum, 56)
    above = np.linspace(cfg.gc_optimum, 1.0, 46)
    assert (np.diff(gc_strength(below, cfg)) > 0).all() and (
        np.diff(gc_strength(above, cfg)) < 0
    ).all()
    assert (gc_strength(np.linspace(0.0, 1.0, 101), cfg) > 0).all()
    distance = np.linspace(0.0, 0.4, 9)
    np.testing.assert_allclose(
        gc_strength(cfg.gc_optimum - distance, cfg), gc_strength(cfg.gc_optimum + distance, cfg)
    )


def test_two_probes_of_equal_overlap_yield_in_the_ratio_of_their_strengths(tmp_path):
    """Two 120-mers, one at the optimum (66 G or C) and one at GC 0.35 (42), a half distance of 0.20 below it, so
    at half strength: a fragment lying exactly under each weighs off-target plus ``binding_per_base`` times its
    strength times 120, so the two captured weights stand in the ratio of the strengths, and the one at the optimum
    keeps ``binding_per_base`` as its full strength. The vectorised landscape and the partition say the same.

    Perturbation: a sampler that ignores the strength reads the two alike."""
    sequence = _genome(2000, {200: _composed(120, 66), 1200: _composed(120, 42)})
    sampler = _sampler_on(
        tmp_path,
        sequence,
        [("chr1", [(200, 320)]), ("chr1", [(1200, 1320)])],
        gc_half_distance=0.20,
    )
    cfg = sampler.config
    strong, weak = gc_strength(66 / 120, cfg), gc_strength(42 / 120, cfg)
    assert strong == 1.0 and weak == pytest.approx(0.5)
    np.testing.assert_array_equal(sampler.probe_strengths(), [strong, weak])

    w_strong = sampler.fragment_weight("gdna", "chr1", 2000, 200, 120)
    w_weak = sampler.fragment_weight("gdna", "chr1", 2000, 1200, 120)
    assert w_strong == 1.0 + 10.0 * 120
    assert (w_weak - 1.0) / (w_strong - 1.0) == pytest.approx(weak / strong, rel=1e-12)

    positions, weights = sampler.binding_landscape("gdna", "chr1", 2000, 120)
    landscape = dict(zip(positions.tolist(), weights.tolist()))
    assert landscape[200] == 120.0 and landscape[1200] == pytest.approx(120.0 * weak, rel=1e-12)
    # each probe lies whole inside the template, so its starts sum its length times the width
    expected = (2000 - 120 + 1) + 10.0 * (120 * 120) * (strong + weak)
    assert sampler.partition("gdna", "chr1", 2000, 120) == pytest.approx(expected, rel=1e-12)


def test_a_split_probe_is_one_probe_whose_parts_share_the_strength_of_its_joined_sequence(tmp_path):
    """A probe split across a junction, 60 bases of G or C in the first exon and 60 of A or T in the second: its
    sequence is its blocks joined, GC 0.5, and both parts carry that one strength, in gDNA, where they lie apart,
    and in the transcript holding the junction, where they are one part.

    Perturbation: reading each block's GC alone gives the parts 1.0 and 0.0, two very different strengths."""
    sequence = _genome(1000, {100: "GC" * 30, 400: "AT" * 30})
    transcript = _transcript("T", [(0, 160), (400, 1000)])
    sampler = _sampler_on(
        tmp_path, sequence, [("chr1", [(100, 160), (400, 460)])], transcripts=[transcript]
    )
    s = gc_strength(0.5, sampler.config)
    assert s < 1.0
    assert [p.strength for p in sampler.probe_intervals("gdna", "chr1")] == [s, s]
    assert [(p.start, p.end, p.strength) for p in sampler.probe_intervals("transcript", 0)] == [
        (100, 220, s)
    ]
    # a fragment over either part alone in gDNA binds its 60 bases at the probe's one strength
    assert sampler.fragment_weight("gdna", "chr1", 1000, 100, 60) == pytest.approx(
        1.0 + 10.0 * 60 * s, rel=1e-12
    )
    assert sampler.fragment_weight("gdna", "chr1", 1000, 400, 60) == pytest.approx(
        1.0 + 10.0 * 60 * s, rel=1e-12
    )
    # the transcript holding the junction sees it whole
    assert sampler.fragment_weight("transcript", 0, 760, 100, 120) == pytest.approx(
        1.0 + 10.0 * 120 * s, rel=1e-12
    )


def test_a_fragment_binds_the_part_with_the_largest_strength_times_overlap(tmp_path):
    """A probe at the optimum beside one at GC 0.25: a fragment holding 20 bases of the strong probe and all 120 of
    the weak one binds the weak one, whose strength times overlap is larger, and one holding 40 of the strong binds
    the strong. Never their sum, and never the larger overlap regardless of strength.

    Perturbation: the larger overlap (120 in both) or the sum of the two both fail."""
    sequence = _genome(1000, {200: _composed(120, 66), 320: _composed(120, 30)})
    sampler = _sampler_on(tmp_path, sequence, [("chr1", [(200, 320)]), ("chr1", [(320, 440)])])
    weak = gc_strength(30 / 120, sampler.config)
    assert 20 < 120 * weak < 40
    assert sampler.fragment_weight("gdna", "chr1", 1000, 300, 140) == pytest.approx(
        1.0 + 10.0 * 120 * weak, rel=1e-12
    )
    assert sampler.fragment_weight("gdna", "chr1", 1000, 280, 160) == pytest.approx(
        1.0 + 10.0 * 40, rel=1e-12
    )


def test_a_probe_over_unknown_bases_reads_its_strength_from_the_bases_it_knows(tmp_path):
    """A 120-mer whose last 20 bases the reference does not know (``N``) and whose 100 known bases hold 55 G or C:
    its GC is 0.55 over what is known, the optimum, and the mask still keeps every fragment off the unknown bases.
    A probe that lies wholly on unknown bases has no sequence to bind with and is refused.

    Perturbation: counting the unknown bases as known A or T reads GC 0.458, a weaker probe."""
    sequence = _genome(1000, {200: _composed(100, 55) + "N" * 20})
    sampler = _sampler_on(tmp_path, sequence, [("chr1", [(200, 320)])])
    np.testing.assert_array_equal(sampler.probe_strengths(), [1.0])
    assert sampler.fragment_weight("gdna", "chr1", 1000, 200, 100) == 1.0 + 10.0 * 100
    assert (
        sampler.fragment_weight("gdna", "chr1", 1000, 250, 100) == 0.0
    )  # it covers the unknown bases

    blind = _genome(1000, {600: "N" * 120})
    (tmp_path / "blind").mkdir()
    with pytest.raises(ValueError, match="unknown"):
        _sampler_on(tmp_path / "blind", blind, [("chr1", [(600, 720)])])


def test_a_sampler_that_cannot_read_its_probes_sequence_is_refused(tmp_path):
    """Every probe's strength comes from its own sequence, so a panel loaded without the genome cannot be weighed:
    refused, never read as every probe binding alike."""
    bed = _bed12(tmp_path / "probes.bed", [("chr1", [(200, 320)])])
    with pytest.raises(ValueError, match="genome"):
        CaptureSampler.from_config(
            CaptureConfig(probes=str(bed), probe_format="bed12"), [], {"chr1": 1000}
        )


def test_with_no_gc_effect_every_probe_binds_alike(tmp_path):
    """``gc_half_distance = inf`` is the form's limit: every probe's strength is exactly 1 whatever its sequence, so
    the weights are the overlap geometry alone, bit for bit, with or without the genome. This is the setting the
    no-op proof runs."""
    cfg = CaptureConfig(gc_half_distance=math.inf)
    assert (gc_strength(np.linspace(0.0, 1.0, 101), cfg) == 1.0).all()
    sequence = _genome(2000, {200: _composed(120, 66), 1200: _composed(120, 12)})
    rows = [("chr1", [(200, 320)]), ("chr1", [(1200, 1320)])]
    read = _sampler_on(tmp_path, sequence, rows, gc_half_distance=math.inf)
    np.testing.assert_array_equal(read.probe_strengths(), [1.0, 1.0])
    unread = CaptureSampler.from_config(replace(read.config), [], {"chr1": 2000})
    for start in (150, 200, 260, 1200, 1250):
        assert read.fragment_weight("gdna", "chr1", 2000, start, 120) == unread.fragment_weight(
            "gdna", "chr1", 2000, start, 120
        )
    assert read.fragment_weight("gdna", "chr1", 2000, 1200, 120) == 1.0 + 10.0 * 120


def test_the_probed_bases_are_the_panels_geometry_blind_to_strength(tmp_path):
    """Which of a template's known bases lie under a probe is geometry: a weak probe covers its bases as fully as a
    strong one, and an unknown base under a probe is not counted."""
    sequence = _genome(2000, {200: _composed(120, 66), 1200: _composed(100, 12) + "N" * 20})
    sampler = _sampler_on(tmp_path, sequence, [("chr1", [(200, 320)]), ("chr1", [(1200, 1320)])])
    assert sampler.probe_strengths()[1] < 0.1
    assert sampler.probed_bases("gdna", ["chr1"]).tolist() == [220]


def test_the_simulator_weighs_its_probes_from_its_own_genome(tmp_path):
    """The read engine builds its sampler on the FASTA it draws from, so each probe's strength is its sequence's."""
    genome = MutableGenome(3000, seed=7, name="chr1")
    builder = GeneBuilder(genome)
    builder.add_gene("g1", "+", [{"t_id": "T1", "exons": [(100, 1100)]}])
    transcripts = builder.get_transcripts()
    fasta = genome.write_fasta(tmp_path)
    probes = tmp_path / "probes.tsv"
    probes.write_text("T1\t400\t520\nT1\t700\t820\n")
    sim = WholeGenomeSimulator(
        fasta,
        transcripts,
        SimulationParams(
            sim_seed=11, frag_mean=100, frag_std=1, frag_min=100, frag_max=100, read_length=50
        ),
        GDNASimConfig(),
        genomic_refs=[genome.name],
        capture_config=CaptureConfig(probes=str(probes), binding_per_base=10.0),
    )
    try:
        with pysam.FastaFile(str(fasta)) as fa:
            gc = [
                sum(b in "GC" for b in fa.fetch("chr1", 100 + s, 100 + e).upper()) / (e - s)
                for s, e in ((400, 520), (700, 820))
            ]
        np.testing.assert_allclose(
            sim.capture.probe_strengths(), gc_strength(np.array(gc), sim.capture.config)
        )
    finally:
        sim.close()


def test_parse_yaml_capture_gc_settings(tmp_path):
    """The GC settings are read from a scenario's ``capture:`` block like every other capture key, ``.inf``
    included."""
    probes = tmp_path / "probes.tsv"
    probes.write_text("T1\t10\t130\n")
    config = tmp_path / "sim.yaml"
    config.write_text(
        f"genome: genome.fa\ngtf: annotation.gtf\ncapture:\n  probes: {probes}\n"
        f"  gc_optimum: 0.5\n  gc_half_distance: .inf\n"
    )
    cfg = parse_yaml_config(config)
    assert cfg.capture.gc_optimum == 0.5 and math.isinf(cfg.capture.gc_half_distance)
    default = tmp_path / "default.yaml"
    default.write_text(f"genome: genome.fa\ngtf: annotation.gtf\ncapture:\n  probes: {probes}\n")
    parsed = parse_yaml_config(default).capture
    assert (parsed.gc_optimum, parsed.gc_half_distance) == (
        CaptureConfig.gc_optimum,
        CaptureConfig.gc_half_distance,
    )
