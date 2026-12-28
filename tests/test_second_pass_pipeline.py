"""The second pass is wired in ahead of calibration, and the gDNA length pools do not move.

The drain runs between the scan and calibration, so calibration runs once on the complete tally. The gates check
that calibration sees the drained tally, that the drain's seed is its own rather than the EM's, and that the four
gDNA length pools move by exactly zero: a held fragment's gap contains an annotated intron whose endpoints are region
boundaries, so choosing the empty path makes the molecule a multi-boundary crossing, which gets no pool as a gDNA/RNA
mixture, while choosing a spliced path uses an annotated sj and makes it ``RNA_SPLICED``. The drain does reach real
gDNA fragments whose mate gap spans an annotated intron, which are genuinely ambiguous; a drained fragment just never
lands in a pool that is supposed to be pure.
"""

from __future__ import annotations

import numpy as np
import pytest

from rigel.calibration.region_arrays import RegionArrays
from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.pipeline import drain_side_buffer, scan_and_buffer
from rigel.scan_payload import (
    POOL_DNA_INTERGENIC,
    POOL_DNA_INTERGENIC_EXON,
    POOL_DNA_INTRON_EXON,
    POOL_DNA_INTRONIC,
    POOL_RNA_SPLICED,
)

SEED = 4242

#: The four pools of unspliced fragments. Named from the schema rather than by index, so a reordering of the pool axis
#: cannot silently point this gate at the RNA row.
GDNA_POOLS = (
    POOL_DNA_INTERGENIC,
    POOL_DNA_INTRONIC,
    POOL_DNA_INTRON_EXON,
    POOL_DNA_INTERGENIC_EXON,
)


@pytest.fixture(scope="module")
def scenario():
    """A scenario with gDNA and multi-isoform genes, so fragments are genuinely held."""
    from rigel.sim import GDNAConfig, ReadSimConfig, Scenario

    sc = Scenario("p4", genome_length=20_000, seed=SEED)
    # Two isoforms differing in one internal intron is what makes a mate gap ambiguous, and it is the
    # only geometry that fills the side buffer at all.
    sc.add_gene(
        "gA",
        "+",
        [
            {"t_id": "tA1", "exons": [(1000, 1600), (2000, 2600), (3000, 3400)], "abundance": 80},
            {"t_id": "tA2", "exons": [(1000, 1700), (1900, 2600), (3000, 3400)], "abundance": 60},
        ],
    )
    sc.add_gene(
        "gB",
        "-",
        [
            {"t_id": "tB1", "exons": [(8000, 8600), (9000, 9600)], "abundance": 50},
            {"t_id": "tB2", "exons": [(8000, 8700), (8900, 9600)], "abundance": 40},
        ],
    )
    sim = ReadSimConfig(
        frag_mean=260,
        frag_std=70,
        frag_min=90,
        frag_max=700,
        read_length=100,
        strand_specificity=0.99,
        seed=SEED,
    )
    # Deep enough that many held fragments have hypotheses that both carry weight, so a seed has
    # something to decide; a shallower library holds too few, and two seeds can draw alike.
    result = sc.build_oracle(
        n_rna_fragments=20_000, sim_config=sim, gdna_fraction=0.25, gdna_config=GDNAConfig()
    )
    yield result
    sc.cleanup()


def _config(**overrides) -> PipelineConfig:
    base = dict(
        em=EMConfig(seed=SEED, assignment_mode="fractional", n_threads=1),
        scan=BamScanConfig(sj_strand_tag="auto"),
    )
    base.update(overrides)
    return PipelineConfig(**base)


@pytest.fixture(scope="module")
def scanned(scenario):
    config = _config()
    stats, strand_models, _buffer, payload = scan_and_buffer(
        str(scenario.bam_path), scenario.index, config.scan
    )
    del stats
    return scenario.index, strand_models, payload, config


def test_the_fixture_actually_holds_fragments(scanned):
    """Non-vacuity, first. With an empty side buffer the drain is a documented no-op and every gate
    below would compare a payload with itself."""
    _index, _strand, payload, _cfg = scanned
    assert payload.deferred.n_fragments > 0, (
        "the scenario must produce ambiguous mate gaps or there is nothing for P4 to gate; two isoforms "
        "differing in one internal intron is the geometry that does it"
    )
    assert payload.drain is None, "a freshly scanned payload has not been drained"


def test_the_gdna_length_pools_do_not_move(scanned):
    """The control, and it is exact: the four pools of unspliced fragments are byte-identical after the drain.

    Not a tolerance. A held fragment's gap holds an annotated intron whose endpoints are region
    boundaries, so a chosen empty path crosses two boundaries — a multi-boundary crossing, which
    deliberately gets no pool because it is a gDNA/RNA mixture — and a chosen spliced path used an
    annotated sj, so it is ``RNA_SPLICED``. Either way a drained fragment cannot enter one of the four.

    gDNA's length law is read from the first of them: a drained RNA fragment landing there would fit it partly from RNA,
    and nothing downstream would look wrong. Its two rows by strand, which the law reads, are pass one's.
    """
    index, strand_models, payload, cfg = scanned
    drained = drain_side_buffer(
        payload,
        index,
        strand_models,
        regions=RegionArrays.from_index(index),
        seed=cfg.second_pass_seed,
    )
    before = np.asarray(payload.pool_lengths, dtype=np.int64)
    after = np.asarray(drained.pool_lengths, dtype=np.int64)

    for pool in GDNA_POOLS:
        assert np.array_equal(after[pool], before[pool]), (
            f"pool {pool} holds unspliced fragments and the drain moved it by "
            f"{int(after[pool].sum() - before[pool].sum())} fragments. A drained fragment can only be a "
            f"multi-boundary crossing (no pool) or an annotated splice (RNA_SPLICED)."
        )
    np.testing.assert_array_equal(drained.intergenic_fragments, payload.intergenic_fragments)
    assert drained.intergenic_fragments.shape[0] > 0
    # And the delta is not zero everywhere — otherwise the gate above passes because nothing happened.
    assert after[POOL_RNA_SPLICED].sum() > before[POOL_RNA_SPLICED].sum(), (
        "the drain must have deposited spliced fragments into RNA_SPLICED, or this fixture drained nothing "
        "and the control above is vacuous"
    )


def test_calibration_sees_the_drained_tally(scenario):
    """The structural claim: the drain runs before calibration, so calibration runs once on the whole
    tally. Gated through ``run_pipeline`` rather than by reading the wiring.

    The observable is the fragment-length model, because that is what the drained mass actually
    changes: the held fragments are the long ones, so the anchor an undrained calibration sees is
    biased short.
    """
    from rigel.pipeline import library_fl_models, run_pipeline

    config = _config()
    result = run_pipeline(scenario.bam_path, scenario.index, config=config)

    _stats, strand_models, _buffer, pass_one = scan_and_buffer(
        str(scenario.bam_path), scenario.index, config.scan
    )
    drained = drain_side_buffer(
        pass_one,
        scenario.index,
        strand_models,
        regions=RegionArrays.from_index(scenario.index),
        seed=config.second_pass_seed,
    )
    assert drained.drain is not None and drained.drain.offered > 0

    # The eff lengths the pipeline shipped must match the drained payload's RNA pmf, not pass one's.
    from rigel.frag_length_model import FragmentLengthModel

    exonic = scenario.index.t_df["length"].values.astype(np.int64)
    shipped = np.asarray(result.estimator.effective_lengths, dtype=np.float64)
    for label, payload in (("drained", drained), ("pass one", pass_one)):
        fl = library_fl_models(payload, scenario.index, RegionArrays.from_index(scenario.index))
        expected = FragmentLengthModel.from_pmf(
            fl.rna_pmf, fl.max_size
        ).compute_all_transcript_eff_lens(exonic)
        matches = np.allclose(shipped, expected, rtol=0, atol=0)
        if label == "drained":
            assert matches, (
                "calibration's effective lengths do not come from the DRAINED tally; the drain is either "
                "not wired in or runs after the fragment-length models are built"
            )
        else:
            assert not matches, (
                "pass one's tally and the drained tally give the SAME effective lengths, so this gate "
                "cannot show which one calibration used — the fixture drained too little to be decisive"
            )


def test_the_drain_seed_is_its_own_and_is_not_the_em_seed(scanned):
    """Two independent RNG consumers must not share one field. If the drain read ``em.seed``, an EM
    A/B would silently re-draw every held fragment, so the arms would differ in the tally as well as
    in the estimator and the comparison would mean nothing. And reproducibility at the config level:
    one seed, one result.
    """
    index, strand_models, payload, _cfg = scanned

    def drained(second_pass_seed: int):
        return drain_side_buffer(
            payload,
            index,
            strand_models,
            regions=RegionArrays.from_index(index),
            seed=second_pass_seed,
        )

    first, again, other = drained(1), drained(1), drained(2)
    assert np.array_equal(first.deposited_lengths, again.deposited_lengths), (
        "one drain seed must give one result"
    )
    assert not np.array_equal(first.deposited_lengths, other.deposited_lengths), (
        "a different drain seed must actually change the draw, or the seed is not reaching it"
    )
    # The EM's seed is a different field and cannot reach the drain: PipelineConfig carries both, and
    # only `second_pass_seed` is passed to `drain_side_buffer` in `run_pipeline`.
    assert _config(em=EMConfig(seed=999)).second_pass_seed == PipelineConfig().second_pass_seed, (
        "changing the EM seed must not change the drain's seed"
    )


def test_an_empty_side_buffer_is_a_documented_no_op(scanned):
    """A library with no annotated intron in any mate gap is a real state, not an error. The payload
    must come back untouched and still report ``drain is None``, so "pass one only" has one spelling."""
    import dataclasses

    from rigel.scan_payload import DeferredFragments, GapCensus

    index, strand_models, payload, _cfg = scanned
    empty = dataclasses.replace(
        payload,
        deferred=DeferredFragments.empty(),
        gap_resolution=GapCensus.zeros(),
        qc=dataclasses.replace(payload.qc, deferred_undetermined_gap=0),
    )
    out = drain_side_buffer(
        empty, index, strand_models, regions=RegionArrays.from_index(index), seed=0
    )
    assert out is empty, "with nothing held the drain must return the payload it was given"
    assert out.drain is None
