"""gDNA and RNA each at their own capture, from the BAM to the lengths, the scores, the log and the report.

The capture readings are gDNA's. The exons and the library's own spliced fragments show whether they are capture, and those fragments how the RNA was captured. gDNA is priced at its readings to the chance that the library
was captured, in its lengths and priors. All that prices RNA reads RNA's own efficiencies: the length tables, the
transcripts' lengths, the junctions' cap and a multimapper's places. gDNA's term at a place takes what capture gives it
there over RNA. Three simulated libraries of the same twelve genes show the two ends and the case without capture: RNA
and gDNA captured by the same probes, gDNA captured and mixed into RNA that was not, and neither."""

from __future__ import annotations

import logging
import zlib
from dataclasses import dataclass, replace
from itertools import groupby

import numpy as np
import pandas as pd
import pysam
import pytest

import rigel.calibration.capture_eff_length as CEL
import rigel.calibration.priors as priors
import rigel.pipeline as PL
from rigel import cli
from rigel.calibration.region_arrays import RegionArrays
from rigel.config import BamScanConfig, CalibrationConfig, EMConfig, PipelineConfig
from rigel.index import TranscriptIndex
from rigel.pipeline import run_pipeline
from rigel.report.model import build_view_model
from rigel.report.substrate import load_substrate
from rigel.routing import FragmentRouter
from rigel.sim.annotation import GeneBuilder
from rigel.sim.capture import CaptureConfig
from rigel.sim.genome import MutableGenome
from rigel.sim.read_name import parse_origin
from rigel.sim.wgs_config import GDNASimConfig, SimulationParams
from rigel.sim.wgs_engine import WholeGenomeSimulator

N_GENES, N_SILENT, N_RNA, N_GDNA = 12, 36, 8000, 12_000
CONFIG = PipelineConfig(
    em=EMConfig(assignment_mode="fractional", n_threads=1), scan=BamScanConfig(total_threads=1)
)


@dataclass(frozen=True)
class Libraries:
    """The index, the BAM of each library by its name, and that of the same library without its strands."""

    index: TranscriptIndex
    bam: dict[str, str]
    unstranded: dict[str, str]

    def truth(self, name: str) -> pd.Series:
        """The fragments that were simulated of every transcript, and of gDNA, from the reads' names."""
        with pysam.AlignmentFile(self.bam[name]) as records:
            origins = [parse_origin(q) for q in {read.query_name for read in records}]
        return pd.Series([o.transcript_id or "gdna" for o in origins]).value_counts()

    def lengths(self, result) -> tuple[np.ndarray, np.ndarray]:
        """What the EM's length of each annotated transcript is to its uncorrected one: the probed genes', the
        others'."""
        table = result.estimator.get_counts_df(self.index).set_index("transcript_id")
        ratio = table["em_effective_length"] / table["effective_length"]
        return tuple(
            ratio[[f"t{g}" for g in range(first, N_GENES, 2)]].to_numpy() for first in (0, 1)
        )


@pytest.fixture(scope="module")
def libraries(tmp_path_factory) -> Libraries:
    """Twelve genes of four exons, all as highly expressed, and three times as many without RNA, whose exons can show the
    capture: a few would not. Probes tile the first two exons of every other gene, and raise a fragment they hold in full
    some thirty times. So of a probed gene's three junctions the first lies between two captured exons, the second at the
    end of one, and the third far from any probe."""
    base = tmp_path_factory.mktemp("response")
    n = N_GENES + N_SILENT
    genome, probes = MutableGenome(8000 * n + 4000, seed=1, name="chr1"), []
    genes = GeneBuilder(genome)
    for g in range(n):
        start = 4000 + 8000 * g
        exons = [(start + 1500 * i, start + 1500 * i + 600) for i in range(4)]
        transcript = {"t_id": f"t{g}", "exons": exons, "abundance": float(g < N_GENES)}
        genes.add_gene(f"g{g}", "+-"[g // 2 % 2], [transcript])
        if g % 2 == 0:
            probes += [f"t{g}\t{at}\t{at + 120}\n" for at in range(0, 1200, 120)]
    (base / "probes.tsv").write_text("".join(probes))
    fasta, lengths = genome.write_fasta(base), dict(frag_mean=200, frag_std=30, frag_max=400)
    TranscriptIndex.build(fasta, genes.write_gtf(base), base / "index", write_tsv=False)
    capture = CaptureConfig(probes=str(base / "probes.tsv"), binding_per_base=0.25)

    def simulate(name: str, n_rna: int, n_gdna: int, capture_config) -> str:
        sim = WholeGenomeSimulator(
            fasta,
            genes.get_transcripts(),
            SimulationParams(sim_seed=1, read_length=75, **lengths),
            GDNASimConfig(**lengths),
            genomic_refs=["chr1"],
            capture_config=capture_config,
        )
        try:
            *_, bam = sim.simulate_and_write(base / name, n_rna=n_rna, n_gdna=n_gdna)
        finally:
            sim.close()
        return str(bam)

    def without_strands(bam: str, at: str) -> str:
        """The same library, its first read taken for the second in every other pair."""
        swap = pysam.FREAD1 | pysam.FREAD2
        with pysam.AlignmentFile(bam) as records:
            with pysam.AlignmentFile(at, "wb", header=records.header) as out:
                for name, pair in groupby(records, key=lambda read: read.query_name):
                    turned = zlib.crc32(name.encode()) % 2 == 1
                    for read in pair:
                        read.flag ^= swap if turned else 0
                        out.write(read)
        return at

    parts = [simulate("rna", N_RNA, 0, None), simulate("gdna", 0, N_GDNA, capture)]
    mixed = str(base / "mixed.bam")
    with pysam.AlignmentFile(parts[0]) as first:
        header = first.header
    with pysam.AlignmentFile(mixed, "wb", header=header) as out:
        for part in parts:
            with pysam.AlignmentFile(part) as records:
                for read in records:
                    out.write(read)
    bam = {
        "both captured": simulate("both", N_RNA, N_GDNA, capture),
        "gDNA alone captured": mixed,
        "none captured": simulate("none", N_RNA, N_GDNA, None),
    }
    unstranded = {
        name: without_strands(path, str(base / f"unstranded{i}.bam"))
        for i, (name, path) in enumerate(bam.items())
    }
    return Libraries(TranscriptIndex.load(base / "index"), bam, unstranded)


@pytest.fixture
def handed(monkeypatch) -> dict:
    """What a run hands on: the readings that calibration makes, the scorer's columns of gDNA's weight, one a chunk, and
    the calibration that the priors read, the ones that the length laws and the transcripts' lengths read, and the one
    that prices a multimapper's places."""
    seen = dict(readings=[], columns=[], rows=[], priors=[], lengths=[], places=[])
    geometry = PL.transcript_geometry
    fit, arrays_of, assemble, price = (
        CEL.fit_capture_response,
        FragmentRouter._scoring_arrays,
        priors.assemble_priors,
        CEL.place_efficiencies,
    )

    def fit_capture_response(calibration, *args, **kwargs):
        seen["readings"].append(calibration)
        return seen.get("stated") or fit(calibration, *args, **kwargs)

    def scoring_arrays(router, chunk):
        arrays = arrays_of(router, chunk)
        seen["columns"].append(arrays.get("gdna_log_weight"))
        row = (chunk.t_offsets, chunk.t_indices, chunk.genomic_start, chunk.genomic_footprint)
        seen["rows"].append([np.array(x) for x in row])
        return arrays

    def assemble_priors(calibration, *args, **kwargs):
        seen["priors"].append(calibration)
        return assemble(calibration, *args, **kwargs)

    def transcript_geometry(index, pmf, calibration, *args, **kwargs):
        seen["lengths"].append(calibration)
        return geometry(index, pmf, calibration, *args, **kwargs)

    def place_efficiencies(calibration, *args, **kwargs):
        seen["places"].append(calibration)
        return price(calibration, *args, **kwargs)

    monkeypatch.setattr(CEL, "fit_capture_response", fit_capture_response)
    monkeypatch.setattr(FragmentRouter, "_scoring_arrays", scoring_arrays)
    monkeypatch.setattr(priors, "assemble_priors", assemble_priors)
    monkeypatch.setattr(CEL, "place_efficiencies", place_efficiencies)
    monkeypatch.setattr(PL, "transcript_geometry", transcript_geometry)
    return seen


def test_rna_shows_whether_a_library_was_captured(libraries, handed):
    """Each of every gene's three junctions is compared with the next, and what they show is weighed with the chance
    that the exons are raised. Captured by the same probes, RNA follows gDNA: the library was captured
    for certain, RNA as gDNA was, gDNA's readings are applied as they are, and a probed transcript's length rises many
    times over. Where gDNA alone was captured its readings are as high and RNA does not follow them. That is evidence
    against capture at two to one and no more, for RNA of evenly covered genes looks the same. The exons show the capture,
    so gDNA's readings are applied for the most part, and RNA's lengths stay within a fifth of what they were. Without
    capture the readings are next to 1, there is nothing to follow and RNA shows nothing. What is left are the
    exons, and their ends hold no more than what lies beyond them. No library moves the length of a gene without a
    probe."""
    fit, probed, read, applied = {}, {}, {}, {}
    for name, bam in libraries.bam.items():
        result = run_pipeline(bam, libraries.index, CONFIG)
        fit[name] = result.capture_response
        probed[name], others = libraries.lengths(result)
        np.testing.assert_allclose(others, 1.0, rtol=0.02)
        read[name] = handed["readings"][-1].gdna_capture_saturation
        applied[name] = result.calibration.gdna_capture_saturation
        if handed["readings"][-1].gdna_capture_weight > 0.0:
            shown = fit[name].evidence
            counted = min(shown, result.calibration.readings_trusted * shown)
            raised = result.calibration.exons_raised
            odds = raised / (0.25 * raised + 0.75 * (1.0 - raised)) * 0.5 * (1.0 + np.exp(counted))
            assert fit[name].chance == pytest.approx(odds / (1.0 + odds))
    both, alone, none = (
        fit[name] for name in ("both captured", "gDNA alone captured", "none captured")
    )
    assert both.pairs == alone.pairs == 2 * N_GENES
    assert both.chance > 0.999 and both.alike > 0.8 and both.followed > 0.5
    assert probed["both captured"].min() > 8.0
    assert applied["both captured"] == pytest.approx(read["both captured"], rel=1e-2)
    assert read["both captured"] > 20.0 and read["gDNA alone captured"] > 20.0
    assert 0.5 < alone.chance < 0.7 and alone.evidence < -2.0
    assert abs(none.evidence) < 0.5 and none.chance < 0.3 and read["none captured"] < 1.5
    for name in ("gDNA alone captured", "none captured"):
        np.testing.assert_allclose(probed[name], 1.0, atol=0.2)


@pytest.mark.parametrize(
    ("chance", "alike", "followed"),
    [(1.0, 1.0, 1.0), (1.0, 1.0, 0.0), (0.6, 1.0, 0.5), (1.0, 0.0, 1.0), (0.6, 0.5, 0.5)],
)
def test_gdna_and_rna_are_each_priced_at_their_own_capture(
    libraries, handed, chance, alike, followed
):
    """gDNA's priors read calibration's readings to the chance that they are capture. The length laws, the
    transcripts' lengths and a multimapper's places read RNA's efficiencies, made of those: captured as gDNA was, in part
    or a mean of the two. The scorer is handed what capture gives gDNA over RNA at every row's place, which is nothing
    where RNA was captured as gDNA was and follows it in full."""
    index, part = libraries.index, 0.3
    handed["stated"] = CEL.CaptureResponse(chance, alike, followed, 0.1, part, pairs=24)
    result = run_pipeline(libraries.bam["both captured"], index, CONFIG)
    (reading,), gdna, (rna,) = handed["readings"], result.calibration, handed["places"]
    assert result.capture_response is handed["stated"] and reading.gdna_capture_saturation > 20.0
    assert [read is gdna for read in handed["priors"]] == [True]
    assert (gdna is reading) == (chance == 1.0) and rna is not gdna
    assert [read is rna for read in handed["lengths"]] == [True]
    own = CEL.captured_as_rna(gdna, handed["stated"])
    for name in ("saturation", "efficiency_region", "efficiency_boundary"):
        before, after, theirs, want = (
            getattr(x, f"gdna_capture_{name}") for x in (reading, gdna, rna, own)
        )
        np.testing.assert_allclose(after, before**chance, rtol=1e-12)
        np.testing.assert_array_equal(theirs, want)

    # nearly all of a probed transcript's length is the captured exons', whose reading is the captured level, some 28
    probed, others = libraries.lengths(result)
    np.testing.assert_allclose(others, 1.0, rtol=1e-3)
    whole = 28.0 ** (chance * (alike + (1.0 - alike) * part))
    assert 0.4 * whole <= probed.min() and probed.max() <= whole

    regions = RegionArrays.from_index(index)
    weights = CEL.GdnaPlaceWeights(gdna, rna, regions, index)
    for column, row in zip(handed["columns"], handed["rows"], strict=True):
        np.testing.assert_array_equal(column, weights.log_ratio(*row))
    column = np.concatenate(handed["columns"])
    # a place between uncaptured and captured is pulled up for RNA captured as gDNA was, so gDNA has less there; RNA
    # captured in part has less than gDNA at every captured place
    if alike == followed == 1.0:
        np.testing.assert_allclose(column, 0.0, atol=1e-6)
    elif alike == 1.0:
        assert column.min() < -0.1 * chance * (1.0 - followed)
    else:
        assert column.max() > 0.9 * chance * (1.0 - alike) * (1.0 - part) * np.log(25.0)


def test_a_run_without_capture_weighs_no_place(libraries, handed):
    """Where no capture is read at all there is nothing to raise to a power. RNA and gDNA are priced alike, by the one
    result that calibration made, no place is weighed, and the scorer is handed no column."""
    config = PipelineConfig(
        em=CONFIG.em, scan=CONFIG.scan, calibration=CalibrationConfig(calib_refit_iters=0)
    )
    result = run_pipeline(libraries.bam["none captured"], libraries.index, config)
    assert result.calibration.gdna_capture_weight == 0.0
    assert result.capture_response == CEL.CaptureResponse(chance=0.0)
    for read, times in (("readings", 1), ("priors", 1), ("lengths", 1), ("places", 1)):
        assert [one is result.calibration for one in handed[read]] == [True] * times
    for ratio in libraries.lengths(result):
        np.testing.assert_array_equal(ratio, 1.0)
    assert handed["columns"] and all(column is None for column in handed["columns"])


def test_the_counts_are_nearest_the_truth_where_capture_is_told(libraries, handed):
    """Told that the library was captured, a run counts the fragments that were simulated: gDNA to within one in a
    hundred, and the transcripts far nearer than when it is told that it was not."""
    name = "both captured"
    truth, error = libraries.truth(name), {}
    assert truth["gdna"] == N_GDNA and truth.sum() == N_GDNA + N_RNA
    for chance in (1.0, 0.0):
        handed["stated"] = CEL.CaptureResponse(chance)
        estimator = run_pipeline(libraries.bam[name], libraries.index, CONFIG).estimator
        count = estimator.get_counts_df(libraries.index).set_index("transcript_id")["count"]
        count = count.astype(float).reindex(truth.index.drop("gdna"))
        error[chance] = (count - truth.drop("gdna")).abs().sum()
        gdna = truth.sum() - count.sum() - estimator.synthetic_count
        assert (gdna == pytest.approx(N_GDNA, rel=0.01)) == (chance == 1.0)
    assert error[1.0] < 0.5 * error[0.0]


def test_no_result_changes_where_no_capture_is_read(libraries, handed):
    """There is nothing to raise to a chance nor to follow: whatever the response, a run that reads no capture gives the
    same counts to the bit."""
    config = PipelineConfig(
        em=CONFIG.em, scan=CONFIG.scan, calibration=CalibrationConfig(calib_refit_iters=0)
    )
    bam, tables = libraries.bam["none captured"], []
    for chance, alike, followed in ((0.0, 0.5, 0.5), (0.3, 0.0, 0.0), (1.0, 1.0, 1.0)):
        handed["stated"] = CEL.CaptureResponse(chance, alike, followed)
        result = run_pipeline(bam, libraries.index, config)
        tables.append(
            (result.estimator.get_counts_df(libraries.index), result.estimator.gdna_em_count)
        )
    for counts, gdna in tables[1:]:
        assert counts.equals(tables[0][0]) and gdna == tables[0][1]


@pytest.mark.parametrize("name", ["both captured", "gDNA alone captured"])
def test_the_log_the_summary_and_the_report_state_the_response(libraries, tmp_path, caplog, name):
    """The log states the chance and what shows it, and how the RNA was captured; the summary holds all of the numbers;
    and the report's tile the chance, with the saturated level as it is applied beside it. So it is where the library is
    taken for captured and where it is not."""
    index, bam = libraries.index, libraries.bam[name]
    with caplog.at_level(logging.INFO, logger="rigel.pipeline"):
        result = run_pipeline(bam, index, CONFIG)
    fit, level = result.capture_response, result.calibration.gdna_capture_saturation
    raised = result.calibration.exons_raised
    assert (fit.chance > 0.99) == (name == "both captured") and level > 1.0
    (whether, how) = [m for m in caplog.messages if m.startswith("capture: ")]
    for stated in (
        f"gDNA's enrichment is applied at the power {fit.chance:.4g}, by the library's exons",
        f"(raised at a chance of {raised:.4g})",
        f"at {fit.pairs} pairs of neighbouring junctions",
        f"({fit.evidence:.1f} nats, evidence for capture counting {result.calibration.readings_trusted:.3g}; "
        f"unevenness {fit.unevenness:.3f}, drift {fit.drift:.3f} a kilobase)",
        f"saturated enrichment is {level:.4g}×",
    ):
        assert stated in whether, whether
    for stated in (
        f"as gDNA was at {fit.alike:.4g} of the genes",
        f"following {fit.followed:.3f} ± {fit.error:.3f} of",
        f"otherwise has {fit.part:.3f} of every log efficiency",
    ):
        assert stated in how, how
    argv = ["quant", "--bam", bam, "--index", str(index.index_dir), "-o", str(tmp_path)]
    args = cli.build_parser().parse_args(argv)
    cli.resolve_quant_args(args)
    cli.write_quant_outputs(result, index, tmp_path, args)
    substrate = load_substrate(tmp_path)
    stated = substrate.summary["calibration"]["capture_response"]
    shown = ("chance", "alike", "followed", "error", "part", "unevenness", "drift")
    assert stated == {
        **{number: pytest.approx(getattr(fit, number), abs=1e-5) for number in shown},
        "exons_raised": pytest.approx(raised, abs=1e-5),
        "readings_trusted": pytest.approx(result.calibration.readings_trusted, abs=1e-5),
        "junction_evidence": pytest.approx(fit.evidence, abs=1e-5),
        "junction_pairs": 2 * N_GENES,
    }
    tile = next(tile for tile in build_view_model(substrate)["verdicts"] if tile["k"] == "Capture")
    assert (tile["v"], tile["fmt"]) == ("Seen on the exons", "text")
    assert {"v": pytest.approx(raised, abs=1e-5), "fmt": "pct"} in tile["n"]
    assert {"v": pytest.approx(fit.chance, abs=1e-5), "fmt": "pct"} in tile["n"]
    assert {"v": pytest.approx(level), "fmt": "times"} in tile["n"]


def test_a_captured_library_without_strands_is_warned_about(libraries, tmp_path, caplog):
    """The split between gDNA and RNA is not to be relied on in a captured library without strands. The log and the
    summary say so, once, whether its RNA was captured too or its gDNA alone. A captured library with strands is not
    warned about, nor is one without them that was not captured."""
    warned = {}
    for strands, bams in (("kept", libraries.bam), ("lost", libraries.unstranded)):
        for name, bam in bams.items():
            caplog.clear()
            with caplog.at_level(logging.WARNING, logger="rigel.pipeline"):
                result = run_pipeline(bam, libraries.index, CONFIG)
            told = [m for m in caplog.messages if "looks captured" in m]
            assert len(told) == int(result.capture_response.unstranded), told
            rate = result.calibration.rna_sense_frac
            assert (abs(rate - 0.5) < 0.05) == (strands == "lost")
            if told:
                assert f"only {100.0 * max(rate, 1.0 - rate):.1f} % of its fragments" in told[0]
                argv = ["quant", "--bam", bam, "--index", str(libraries.index.index_dir)]
                args = cli.build_parser().parse_args([*argv, "-o", str(tmp_path)])
                cli.resolve_quant_args(args)
                cli.write_quant_outputs(result, libraries.index, tmp_path, args)
                assert load_substrate(tmp_path).summary["unstranded_capture_warning"] is True
                # a library whose reads lie on the other strand is described by the part that keeps to it
                turned = replace(result.calibration, rna_sense_frac=0.3)
                caplog.clear()
                with caplog.at_level(logging.WARNING, logger="rigel.pipeline"):
                    PL._log_capture_response(turned, result.capture_response)
                assert "only 70.0 % of its fragments" in caplog.text
            warned[strands, name] = bool(told)
    captured = [("lost", "both captured"), ("lost", "gDNA alone captured")]
    assert [at for at, told in warned.items() if told] == captured
