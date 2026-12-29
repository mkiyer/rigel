"""Positive identification, structural exclusion and limits of external RNA controls."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pysam
import pytest
import yaml

from _bam_builder import R1_FWD, R2_REV, SECONDARY, record, write_bam
from _index_builder import write_fasta_sequences
from rigel import cli
from rigel.annotate import AF_ANNOTATED
from rigel.config import PipelineConfig, RNAOnlyError, RNAOnlyManifest
from rigel.index import TranscriptIndex
from rigel.locus import MultiLocus
from rigel.native import PackedLikelihoods
from rigel.rna_controls import RNAOnlyControls
from rigel.scored_fragments import ScoredFragments

DIGEST = "c" * 64


@pytest.mark.parametrize(
    "bad",
    [
        None,
        {},
        {"fasta_sha256": DIGEST, "contigs": ["spike"], "other": 12},
        {"fasta_sha256": None, "contigs": ["spike"]},
        {"fasta_sha256": "z" * 64, "contigs": ["spike"]},
        {"fasta_sha256": DIGEST[:-1], "contigs": ["spike"]},
        *(
            {"fasta_sha256": DIGEST, "contigs": value}
            for value in ("spike", [], [""], ["a b"], [None], [2], ["a", "a"])
        ),
    ],
)
def test_malformed_declaration(bad):
    with pytest.raises(RNAOnlyError):
        RNAOnlyManifest.from_dict(bad)


def test_duplicate_key_and_wrong_config_type(tmp_path):
    path = tmp_path / "controls.json"
    path.write_text('{"contigs": ["a"], "contigs": ["b"], "fasta_sha256":"' + DIGEST + '"}')
    with pytest.raises(RNAOnlyError, match="Duplicate key"):
        RNAOnlyManifest.load(path)
    with pytest.raises(TypeError, match="rna_only_manifest"):
        PipelineConfig(rna_only_manifest=path)


@pytest.fixture(scope="module")
def reference(tmp_path_factory):
    base = tmp_path_factory.mktemp("controls")
    fasta = write_fasta_sequences(
        base / "test.fa",
        {
            "external": "A" * 1200,
            "ERCC-lookalike": "C" * 1200,
            "host": "A" * 1200 + "G" * 2800,
        },
    )
    gtf = base / "test.gtf"
    gtf.write_text(
        "".join(
            f'{ref}\tt\texon\t1\t1200\t.\t+\t.\tgene_id "{ref}"; transcript_id "t{ref}";\n'
            for ref in ("external", "ERCC-lookalike", "host")
        )
    )
    index_dir = base / "index"
    TranscriptIndex.build(fasta, gtf, index_dir)
    index = TranscriptIndex.load(index_dir)
    digest = index.manifest["sources"]["fasta"]["sha256"]
    return index_dir, index, RNAOnlyManifest(digest, ("external",))


def test_index_binding(reference):
    _, index, declaration = reference
    controls = RNAOnlyControls.bind(declaration, index)
    assert list(index.t_df.loc[controls.mask, "ref"]) == ["external"]
    with pytest.raises(RNAOnlyError, match="sha256"):
        RNAOnlyControls.bind(RNAOnlyManifest(DIGEST, ("external",)), index)
    with pytest.raises(RNAOnlyError, match="absent"):
        RNAOnlyControls.bind(
            RNAOnlyManifest(declaration.fasta_sha256, ("external", "unknown")), index
        )
    with pytest.raises(RNAOnlyError, match="full-length"):
        RNAOnlyControls.bind(RNAOnlyManifest(declaration.fasta_sha256, ("host",)), index)


def _bam(path, refs, *, shared=None):
    def pair(name, ref, pos, *, multiple=False, secondary=False, nm=0):
        flags = SECONDARY if secondary else 0
        tags = dict(
            ref=list(refs).index(ref),
            nh=2 if multiple else 1,
            hi=2 if secondary else 1,
            nm=nm,
            mapq=3 if multiple else 60,
        )
        yield record(name, R1_FWD | flags, pos, "75M", pos + 110, **tags)
        yield record(name, R2_REV | flags, pos + 110, "75M", pos, **tags)

    def records():
        for i in range(100):
            yield from pair(f"host{i}", "host", 10 + 7 * i)
            yield from pair(f"other{i}", "ERCC-lookalike", 20 + 6 * i)
            yield from pair(f"intergenic{i}", "host", 2000 + 9 * i)
            yield from pair(f"spike{i}", "external", 10 + 7 * i)
        # These extra spike pairs came from DNA. Identical sequences carry no
        # information that could correct an erroneous sample declaration.
        for i in range(10):
            yield from pair(f"dna{i}", "external", 10 + 7 * i)
        if shared is not None:
            pos, nm = shared
            yield from pair("shared", "external", 60, multiple=True)
            yield from pair("shared", "host", pos, multiple=True, secondary=True, nm=nm)

    return write_bam(path, records(), refs)


def _quant(*args):
    return cli.quant_command(cli.build_parser().parse_args(["quant", *map(str, args)]))


def _inputs(reference, tmp_path, **kwargs):
    index_dir, index, declaration = reference
    manifest = tmp_path / "controls.json"
    manifest.write_text(json.dumps(declaration.to_dict()))
    bam = _bam(tmp_path / "in.bam", index.ref_lengths, **kwargs)
    return ["--index", index_dir, "--bam", bam, "--threads", 2], manifest


@pytest.mark.parametrize("shared", [(60, 0), (2500, 0), (60, 15)])
def test_shared_mapping_fails_before_pruning_and_publication(reference, tmp_path, shared):
    inputs, manifest = _inputs(reference, tmp_path, shared=shared)
    out = tmp_path / "out"
    with pytest.raises(SystemExit, match="shares a fragment"):
        _quant(*inputs, "--rna-only-manifest", manifest, "--pruning-min-posterior", 0.1, "-o", out)
    assert not (out / "summary.json").exists()


@pytest.mark.parametrize("target", ["summary.json", "config.yaml", "annotated.bam"])
def test_declaration_is_protected_input(reference, tmp_path, target):
    inputs, manifest = _inputs(reference, tmp_path)
    out = tmp_path / "out"
    out.mkdir()
    link = out / target
    link.hardlink_to(manifest)
    body = manifest.read_bytes()
    with pytest.raises(SystemExit, match="would replace the input"):
        _quant(
            *inputs,
            "--rna-only-manifest",
            manifest,
            "--annotated-bam",
            out / "annotated.bam",
            "-o",
            out,
        )
    assert manifest.read_bytes() == body


@pytest.mark.parametrize("mode,assignment", [("vbem", "sample"), ("map", "fractional")])
def test_declared_control_replay_and_contamination(reference, tmp_path, mode, assignment):
    inputs, manifest = _inputs(reference, tmp_path)
    out = tmp_path / "out"
    annotated = tmp_path / "reads.bam"
    before = json.loads(manifest.read_text())
    common = [*inputs, "--em-mode", mode, "--assignment-mode", assignment]
    baseline = tmp_path / "before"
    assert _quant(*common, "-o", baseline) == 0
    assert (
        _quant(*common, "--rna-only-manifest", manifest, "--annotated-bam", annotated, "-o", out)
        == 0
    )
    saved = json.loads((out / "summary.json").read_text())
    assert saved["configuration"]["rna_only_manifest"] == before
    command = saved["command"]
    assert command["arguments"]["rna_only_manifest"] == before
    assert command["rna_only_manifest_file"] == str(manifest.resolve())
    assert yaml.safe_load((out / "config.yaml").read_text())["quant"]["rna_only_manifest"] == before
    assert (
        saved["calibration"] == json.loads((baseline / "summary.json").read_text())["calibration"]
    )
    genes = pd.read_feather(out / "gene_quant.feather").set_index("gene_id")
    prior = pd.read_feather(baseline / "gene_quant.feather").set_index("gene_id")
    for gene in ("host", "ERCC-lookalike"):
        assert genes.loc[gene, "count"] == prior.loc[gene, "count"]
    # 100 genuine RNA and 10 misdeclared DNA. Do not infer purity.
    assert genes.loc["external", "count"] == 110
    locus = (
        pd.read_feather(out / "loci.feather")
        .set_index("locus_id")
        .loc[genes.loc["external", "locus_id"]]
    )
    assert not locus.has_gdna
    assert locus.count_gdna == locus.count_gdna_prior == 0
    with pysam.AlignmentFile(annotated, "rb") as bam:
        flags = [r.get_tag("ZF") for r in bam if r.reference_name == "external"]
    assert flags == [AF_ANNOTATED] * 220
    manifest.write_text("{}")
    assert _quant("--config", out / "config.yaml") == 0
    # the rerun read the declaration from config.yaml, and has the same settings
    rerun = json.loads((out / "summary.json").read_text())["command"]
    assert rerun["rna_only_manifest_file"] is None
    assert rerun["arguments"] == command["arguments"]
    pd.testing.assert_frame_equal(
        genes, pd.read_feather(out / "gene_quant.feather").set_index("gene_id"), check_exact=True
    )


@pytest.mark.parametrize("problem", [None, "mixed", "intergenic", "nonfinite", "empty"])
def test_guard_partition(problem):
    controls = RNAOnlyControls(np.array([False, True]))
    tids = np.array([0, 1] if problem == "mixed" else [1])
    loc = MultiLocus(0, tids, np.array([1]), 1, ())
    em_data = ScoredFragments(
        offsets=np.array([0, 1, 1 if problem == "empty" else 2]),
        t_indices=np.array([0, 1]),
        log_liks=PackedLikelihoods(
            np.array([0.0, -np.inf if problem == "nonfinite" else 0.0], np.float32)
        ),
        count_cols=np.array([0, 0]),
        coverage_weights=None,
        gdna_excluded=np.array([False, False]),
        gdna_log_liks=np.array([0.0, 0.0]),
        intergenic_log_liks=np.array([0.0, 0.0 if problem == "intergenic" else -np.inf]),
        frag_ids=None,
        frag_class=None,
        n_units=2,
        n_candidates=2,
    )
    if problem is None:
        controls.exclude_gdna([loc], em_data)
        assert em_data.gdna_excluded.tolist() == [False, True]
        return
    with pytest.raises(RNAOnlyError):
        controls.exclude_gdna([loc], em_data)
    assert not em_data.gdna_excluded.any()
