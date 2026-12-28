"""The simulator's two gDNA overdispersion knobs: the strand split's, and the level's along the genome.

`GDNAConfig.strand_overdispersion` must convert to the internal Beta concentration correctly and produce
per-region sense rates with the requested overdispersion, so the suite can generate the
overdispersed-gDNA conditions the Beta-Binomial strand fit is developed against. A knob that
converted wrongly would leave every such condition silently at the default dispersion.

`GDNAConfig.level_size` cuts each genomic reference into segments and gives each a gamma level, so a region's
gDNA count is negative binomial as a real library's is, not Poisson about one exact level. With no size the
simulator draws nothing more and writes the reads it always wrote; with one, the gDNA of each reference is
redistributed along it by the field and nothing else moves.
"""

from __future__ import annotations

import gzip
import hashlib

import numpy as np
import pysam
import pytest
from scipy.stats import chi2

from rigel.sim.genome import random_dna_array
from rigel.sim.read_name import parse_origin
from rigel.sim.reads import GDNAConfig
from rigel.sim.wgs_config import GDNASimConfig, SimulationParams
from rigel.sim.wgs_engine import WholeGenomeSimulator
from rigel.transcript import Transcript
from rigel.types import Interval, Strand


@pytest.mark.parametrize("bad", [-0.1, 1.0, 1.5])
def test_overdispersion_out_of_range_rejected(bad):
    with pytest.raises(ValueError):
        GDNAConfig(strand_overdispersion=bad)


def test_scenario_gdna_config_overdispersion_reaches_the_engine():
    """Scenario's GDNAConfig → engine GDNASimConfig: the overdispersion knob flows through, and an
    unset knob or no gDNA config reaches the engine as 0."""
    from rigel.sim.scenario import to_gdna_sim

    assert to_gdna_sim(
        GDNAConfig(strand_overdispersion=0.2)
    ).strand_overdispersion == pytest.approx(0.2)
    assert to_gdna_sim(GDNAConfig()).strand_overdispersion == 0.0
    assert to_gdna_sim(None).strand_overdispersion == 0.0


@pytest.mark.parametrize("od", [0.05, 0.2])
def test_whole_genome_gdna_strand_regions_overdispersion(od):
    """WholeGenomeSimulator (the suite simulator) builds per-ref strand regions at target od."""
    from rigel.sim.wgs_engine import WholeGenomeSimulator
    from rigel.transcript import Transcript
    from rigel.types import Interval, Strand

    sim = WholeGenomeSimulator.__new__(WholeGenomeSimulator)
    sim._rng = np.random.default_rng(0)
    sim.transcripts = [
        Transcript(
            ref="chr1",
            strand=Strand.POS,
            exons=[Interval(s, s + 500), Interval(s + 1500, s + 2000)],
        )
        for s in range(1000, 1000 + 60 * 5000, 5000)  # 60 genes → >30 exon-derived regions
    ]
    sim.genomic_refs = ("chr1",)
    sim._gdna_ref_lengths = [400_000]
    sim._gdna_strand_regions = {}
    sim._init_gdna_strand_regions(od)

    boundaries, p_plus = sim._gdna_strand_regions["chr1"]
    assert len(p_plus) > 30
    # Beta(a, a) with a = ½(1−od)/od has mean ½ and variance ¼·od (intra-class correlation).
    assert float(np.mean(p_plus)) == pytest.approx(0.5, abs=0.05)
    assert float(np.var(p_plus)) == pytest.approx(0.25 * od, rel=0.30)


def test_whole_genome_gdna_config_default_no_overdispersion():
    """Default GDNASimConfig has overdispersion 0 (no strand regions ⇒ uniform 50/50)."""
    from rigel.sim.wgs_config import GDNASimConfig

    assert GDNASimConfig().strand_overdispersion == 0.0


# ── the gDNA level field ─────────────────────────────────────────────────────────────────────────

#: The level tests' two genomic references and their segment: 40 and 30 segments.
LEVEL_REFS = {"chrA": 400_000, "chrB": 300_000}
LEVEL_SEGMENT = 10_000
LEVEL_SIZE = 1.5
LEVEL_SEED = 11

#: sha256 over every oracle record (name, flag, position, sequence) of `_even_library`, recorded from the simulator
#: as it stood before the level field existed. A simulator with no level field must still write exactly these reads.
EVEN_LIBRARY_DIGEST = "9f689a52621a2c9e5b24eee814bf0cb8d6004b834d4d08beba86dbf8a7c83236"


@pytest.fixture(scope="module")
def level_genome(tmp_path_factory):
    """Two genomic references of random sequence and two transcripts on the first."""
    rng = np.random.default_rng(5)
    path = tmp_path_factory.mktemp("level_genome") / "genome.fa"
    with open(path, "w") as handle:
        for name, length in LEVEL_REFS.items():
            handle.write(f">{name}\n{''.join(random_dna_array(length, rng))}\n")
    pysam.faidx(str(path))
    transcripts = []
    for t_id, exons in (("T1", [(20_000, 21_000), (23_000, 24_000)]), ("T2", [(150_000, 153_000)])):
        t = Transcript(
            ref="chrA",
            strand=Strand.POS,
            exons=[Interval(start, end) for start, end in exons],
            t_id=t_id,
            g_id=f"g_{t_id}",
            g_name=f"g_{t_id}",
            abundance=10.0,
        )
        t.compute_length()
        transcripts.append(t)
    return path, transcripts


def _level_simulator(level_genome, gdna: GDNASimConfig) -> WholeGenomeSimulator:
    fasta, transcripts = level_genome
    return WholeGenomeSimulator(
        fasta,
        transcripts,
        SimulationParams(
            sim_seed=LEVEL_SEED,
            frag_mean=200,
            frag_std=40,
            frag_min=80,
            frag_max=400,
            read_length=75,
        ),
        gdna,
        genomic_refs=list(LEVEL_REFS),
    )


def _gdna_law(**level) -> GDNASimConfig:
    return GDNASimConfig(frag_mean=220, frag_std=50, frag_min=80, frag_max=500, **level)


def _gdna_starts_written(r1_fastq) -> dict[tuple[str, int], np.ndarray]:
    """Every gDNA fragment's start as its read name carries it, by ``(reference, fragment length)``."""
    starts: dict[tuple[str, int], list[int]] = {}
    with gzip.open(r1_fastq, "rt") as handle:
        for line in handle:
            if line.startswith("@"):
                origin = parse_origin(line)
                if origin.kind == "gdna":
                    starts.setdefault((origin.ref, origin.end - origin.start), []).append(
                        origin.start
                    )
    return {key: np.asarray(values, dtype=np.int64) for key, values in starts.items()}


def _even_library(tmp_path, level_genome) -> str:
    """A small library with no level field, RNA and gDNA, as the digest of its oracle records."""
    simulator = _level_simulator(level_genome, _gdna_law())
    try:
        _, _, bam_path = simulator.simulate_and_write(tmp_path / "even", n_rna=400, n_gdna=1_500)
    finally:
        simulator.close()
    digest = hashlib.sha256()
    with pysam.AlignmentFile(str(bam_path), "rb", check_sq=False) as bam:
        for read in bam:
            digest.update(
                f"{read.query_name}\t{read.flag}\t{read.reference_start}\t{read.query_sequence}\n".encode()
            )
    return digest.hexdigest()


def test_with_no_level_field_the_simulator_writes_the_reads_it_always_wrote(tmp_path, level_genome):
    """The field is an option: off, every read of a seeded library is the one the simulator wrote before the option
    existed, RNA and gDNA alike. Perturbation: drawing the field and ignoring it, or thinning against an even field,
    moves the stream and this digest with it."""
    assert _even_library(tmp_path, level_genome) == EVEN_LIBRARY_DIGEST


def test_with_no_level_field_the_simulator_draws_nothing_for_it(level_genome):
    """An even simulator builds no field and its stream is untouched when it is ready; one with a field has drawn it
    from that same stream, each reference's segments in FASTA order, a gamma of the configured shape and mean 1."""
    even = _level_simulator(level_genome, _gdna_law())
    fresh = np.random.default_rng(LEVEL_SEED)
    assert even._gdna_level_field == {}
    assert even._rng.bit_generator.state == fresh.bit_generator.state
    even.close()

    uneven = _level_simulator(
        level_genome, _gdna_law(level_size=LEVEL_SIZE, level_segment=LEVEL_SEGMENT)
    )
    for ref, length in LEVEL_REFS.items():
        levels = fresh.gamma(LEVEL_SIZE, 1.0 / LEVEL_SIZE, size=length // LEVEL_SEGMENT)
        field = uneven._gdna_level_field[ref]
        assert field.segment == LEVEL_SEGMENT
        np.testing.assert_allclose(field.keep, levels / levels.max())
    assert uneven._rng.bit_generator.state == fresh.bit_generator.state
    uneven.close()


@pytest.mark.parametrize("size", [0.9, 1.5, 4.0])
def test_the_level_field_is_a_gamma_law_over_whole_segments(size):
    """A reference is cut into whole segments and one shorter last one, and the levels are Gamma(size, mean 1): their
    squared coefficient of variation is ``1/size``, the over-dispersion a negative binomial of that size carries.
    Over 5,001 draws the sample value's standard error is about 5 % of it at size 0.9, so the band is 20 %."""
    sim = WholeGenomeSimulator.__new__(WholeGenomeSimulator)
    sim._rng = np.random.default_rng(0)
    sim.genomic_refs = ("chr1",)
    sim._gdna_ref_lengths = [5_000 * 1_000 + 1]
    sim._gdna_level_field = {}
    sim._init_gdna_level_field(size, 1_000)

    keep = sim._gdna_level_field["chr1"].keep
    assert len(keep) == 5_001, "the last, shorter segment draws its own level"
    assert keep.max() == 1.0 and keep.min() > 0.0
    assert float(np.var(keep) / np.mean(keep) ** 2) == pytest.approx(1.0 / size, rel=0.20)


def _segment_starts(length: int, frag_len: int, segment: int) -> np.ndarray:
    """How many fragment starts of one length each segment of a reference holds."""
    edges = np.minimum(np.arange(0, length + segment, segment), length - frag_len + 1)
    return np.diff(edges).astype(np.float64)


@pytest.mark.parametrize("n_workers", [1, 2], ids=["serial", "sharded"])
def test_gdna_follows_its_level_field_and_keeps_its_drawn_counts(tmp_path, level_genome, n_workers):
    """Within a reference a start's weight is its segment's level: each segment's gDNA count is its level times the
    starts it holds, summed over the fragment lengths drawn, and every ``(reference, length)`` count is the one
    drawn before any start was placed, so the field moves gDNA along a reference and never between two.

    The band: Pearson's statistic over the 70 segments has 68 degrees of freedom under the field (each reference's
    total is fixed) and must not be rejected at 1e-3; against one even level the same counts must be rejected beyond
    1e-12, or the test could not distinguish a field from none. Perturbation: writing the sampler's starts unthinned fails
    the first; a sharded worker that redrew its own field fails it too."""
    simulator = _level_simulator(
        level_genome, _gdna_law(level_size=LEVEL_SIZE, level_segment=LEVEL_SEGMENT)
    )
    field = dict(simulator._gdna_level_field)
    drawn: dict[tuple[int, int], int] = {}
    accumulate = simulator._accumulate_gdna_counts

    def recording(n_gdna):
        drawn.update(accumulate(n_gdna))
        return drawn

    simulator._accumulate_gdna_counts = recording
    try:
        r1, _, _ = simulator.simulate_and_write(
            tmp_path / "uneven", n_rna=0, n_gdna=70_000, oracle_bam=False, n_workers=n_workers
        )
    finally:
        simulator.close()
    written = _gdna_starts_written(r1)

    refs = list(LEVEL_REFS)
    assert {key: len(starts) for key, starts in written.items()} == {
        (refs[ref_idx], fl): count for (ref_idx, fl), count in drawn.items()
    }
    assert sum(len(starts) for starts in written.values()) == 70_000

    observed = {ref: np.zeros(length // LEVEL_SEGMENT) for ref, length in LEVEL_REFS.items()}
    under_field = {ref: np.zeros_like(counts) for ref, counts in observed.items()}
    under_even = {ref: np.zeros_like(counts) for ref, counts in observed.items()}
    for (ref, fl), starts in written.items():
        observed[ref] += np.bincount(starts // LEVEL_SEGMENT, minlength=len(observed[ref]))
        holds = _segment_starts(LEVEL_REFS[ref], fl, LEVEL_SEGMENT)
        weight = holds * field[ref].keep
        under_field[ref] += len(starts) * weight / weight.sum()
        under_even[ref] += len(starts) * holds / holds.sum()

    def pearson(expected):
        return sum(
            float(((observed[ref] - expected[ref]) ** 2 / expected[ref]).sum()) for ref in refs
        )

    dof = sum(len(counts) for counts in observed.values()) - len(refs)
    assert min(float(e.min()) for e in under_field.values()) >= 5.0, (
        "a cell with too few counts for Pearson's statistic"
    )
    assert chi2.sf(pearson(under_field), dof) > 1e-3
    assert chi2.sf(pearson(under_even), dof) < 1e-12


class _FrontLoaded:
    """A capture sampler's stand-in: three starts in four fall in a reference's first 40 kb, the rest in the 39 kb
    after it, evenly within each."""

    def sample_starts(self, space, key, seq_len, frag_len, count, rng):
        front = rng.random(count) < 0.75
        return np.where(
            front, rng.integers(0, 40_000, size=count), rng.integers(40_000, 79_000, size=count)
        )


def test_the_level_multiplies_whatever_weight_the_capture_sampler_gives():
    """The field is thinned onto the capture sampler's own starts, so a start's weight is the sampler's times its
    segment's level, capture on or off. Against a sampler that front-loads a reference, each segment's count must be
    the sampler's mass there times the level (Pearson, 7 degrees of freedom, not rejected at 1e-3) and must reject
    the level alone and the sampler alone beyond 1e-12."""
    sim = WholeGenomeSimulator.__new__(WholeGenomeSimulator)
    sim._rng = np.random.default_rng(3)
    sim.capture = _FrontLoaded()
    sim.genomic_refs = ("chr1",)
    sim._gdna_ref_lengths = [80_000]
    sim._gdna_level_field = {}
    sim._init_gdna_level_field(LEVEL_SIZE, LEVEL_SEGMENT)

    count = 40_000
    starts = sim._gdna_starts("chr1", 80_000, 200, count)
    assert len(starts) == count
    observed = np.bincount(starts // LEVEL_SEGMENT, minlength=8)
    sampler = np.array([0.75 / 4] * 4 + [0.25 * 10 / 39] * 3 + [0.25 * 9 / 39])
    level = sim._gdna_level_field["chr1"].keep

    def p_value(weight):
        expected = count * weight / weight.sum()
        return chi2.sf(float(((observed - expected) ** 2 / expected).sum()), len(observed) - 1)

    assert p_value(sampler * level) > 1e-3
    assert p_value(level) < 1e-12
    assert p_value(sampler) < 1e-12


@pytest.mark.parametrize("config", [GDNAConfig, GDNASimConfig])
@pytest.mark.parametrize(
    "bad",
    [
        {"level_size": 0.0},
        {"level_size": -1.5},
        {"level_size": float("inf")},
        {"level_size": float("nan")},
        {"level_segment": 0},
        {"level_segment": -10_000},
        {"level_segment": 2.5},
        {"level_size": 1.5, "level_segment": 0},
    ],
)
def test_a_level_field_no_gamma_or_segment_can_hold_is_refused(config, bad):
    """A gamma has a positive, finite shape and a segment a whole positive length; the segment is checked with the
    field off too, so a bad one is not waiting for the day a size is set."""
    with pytest.raises(ValueError, match="level_size|level_segment"):
        config(**bad)


def test_the_level_field_is_off_by_default_and_reaches_the_engine():
    """Scenario's GDNAConfig → engine GDNASimConfig: both level settings flow through, and an unset size or no gDNA
    config reaches the engine as no field."""
    from rigel.config import CONSTANTS
    from rigel.sim.scenario import to_gdna_sim

    assert GDNAConfig().level_size is None and GDNASimConfig().level_size is None
    assert GDNASimConfig().level_segment == CONSTANTS.simulator.gdna_level_segment
    assert to_gdna_sim(None).level_size is None
    assert to_gdna_sim(GDNAConfig()).level_size is None
    engine = to_gdna_sim(GDNAConfig(level_size=1.2, level_segment=25_000))
    assert (engine.level_size, engine.level_segment) == (1.2, 25_000)
