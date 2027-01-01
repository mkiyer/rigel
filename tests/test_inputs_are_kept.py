"""No output may replace an input, whatever the command. Every option that takes a text is listed here as one that its command
reads from, writes to, or uses for no path, and each it reads is set against each it writes. An option that names a new
input fails here until it is listed, and then until it is protected."""

from __future__ import annotations

import gzip
import json
import os
import shutil
from hashlib import sha256
from importlib import resources
from itertools import product
from pathlib import Path
from unittest.mock import patch

import pysam
import pytest
from _bam_builder import R1_FWD, R2_REV, record, write_bam
from _index_builder import write_fasta

import rigel
from rigel import annotate, cli, outputs
from rigel.index import TranscriptIndex

OPTIONS = {
    "index": {
        "read": ["fasta", "gtf", "alignable_zarr", "ref_groups", "config"],
        "written": ["output_dir"],
        "no path": [],
    },
    "rrna": {"read": ["fasta", "gtf", "units"], "written": ["output"], "no path": []},
    "quant": {
        "read": ["bam_file", "index_dir", "config", "sequence_reference", "rna_only_manifest"],
        "written": ["output_dir", "annotated_bam", "tmpdir"],
        "no path": ["sj_strand_tag"],
    },
    "sim": {"read": ["config"], "written": ["output_dir"], "no path": []},
    "export": {"read": ["output_dir"], "written": ["output"], "no path": []},
    "report": {"read": ["output_dir"], "written": ["output"], "no path": ["title"]},
}
#: The commands that write into a folder, each with one of the files they write there. The others write the file named.
PRODUCT = {"index": "sj.tsv", "quant": "loci.tsv", "sim": "annotations.gtf", "export": "loci.tsv"}

SCENARIO = """genome_length: 5000
n_fragments: 50
genes:
  - {gene_id: g1, strand: "+", transcripts: [{t_id: t1, exons: [[500, 1500]]}]}
"""


def _parsers():
    return next(a for a in cli.build_parser()._actions if a.dest == "command").choices


def test_every_option_that_takes_a_text_is_listed():
    for command, parser in _parsers().items():
        texts = {
            a.dest
            for a in parser._actions
            if a.nargs != 0 and a.type not in (int, float) and not a.choices
        }
        assert texts == {name for names in OPTIONS[command].values() for name in names}, command


@pytest.fixture
def run(caplog):
    """Run a command on the options given by name: its exit, and all it reports."""

    def invoke(command, *flags, **values):
        argv = [command, *flags]
        for action in _parsers()[command]._actions:
            if values.get(action.dest) is not None:
                argv += [*action.option_strings[-1:], str(values[action.dest])]
        args = cli.build_parser().parse_args(argv)
        caplog.clear()
        try:
            code = args.func(args)
        except SystemExit as exc:
            code = exc.code
        return code, f"{code} {caplog.text}"

    return invoke


@pytest.fixture(scope="module")
def given(tmp_path_factory):
    """Each command's inputs, by the option that names them. The run that ``export`` and ``report`` read has read all of
    ``quant``'s."""
    home = tmp_path_factory.mktemp("given")
    refs = {"chr1": 3000, "spike": 1200}
    fasta, gtf = write_fasta(home / "genome.fa", refs), home / "genes.gtf"
    gtf.write_text(
        "".join(
            f'{ref}\tt\texon\t{start}\t{end}\t.\t+\t.\tgene_id "{ref}"; transcript_id "{ref}";\n'
            for ref, start, end in (("chr1", 501, 1700), ("spike", 1, 1200))
        )
    )
    TranscriptIndex.build(fasta, gtf, home / "index", write_tsv=False)
    # as if a store of mappability lay in this folder too: a run may be written there all the same
    manifest = json.loads((home / "index" / "manifest.json").read_text())
    manifest["sources"]["alignable_zarr"] = {"path": str(home)}
    (home / "index" / "manifest.json").write_text(json.dumps(manifest))
    pairs = [
        record(f"q{i}", flag, at + i, "75M", mate + i, nm=0)
        for i in range(20)
        for flag, at, mate in ((R1_FWD, 600, 800), (R2_REV, 800, 600))
    ]
    controls = {"fasta_sha256": sha256(fasta.read_bytes()).hexdigest(), "contigs": ["spike"]}
    texts = {
        "controls.json": json.dumps(controls),
        "index.yaml": "end_tolerance: 20\n",
        "ref_groups.tsv": "chr1\tall\nspike\tall\n",
        "quant.yaml": "quant:\n  threads: 1\n",
        "scenario.yaml": SCENARIO,
        "store/mappability.zarr/zarr.json": "{}",
        "units.fa": (resources.files("rigel") / "data" / "ribosomal_units.fa").read_text(),
    }
    for name, text in texts.items():
        (home / name).parent.mkdir(parents=True, exist_ok=True)
        (home / name).write_text(text)
    inputs = {
        "index": {
            "fasta": fasta,
            "gtf": gtf,
            "alignable_zarr": home / "store",
            "ref_groups": home / "ref_groups.tsv",
            "config": home / "index.yaml",
        },
        "rrna": {"fasta": fasta, "gtf": gtf, "units": home / "units.fa"},
        "quant": {
            "bam_file": Path(write_bam(home / "in.bam", pairs, refs)),
            "index_dir": home / "index",
            "config": home / "quant.yaml",
            "sequence_reference": fasta,
            "rna_only_manifest": home / "controls.json",
        },
        "sim": {"config": home / "scenario.yaml"},
        "export": {"output_dir": home / "run"},
        "report": {"output_dir": home / "run"},
    }
    argv = ["quant", "-o", str(home / "run")]
    for action in _parsers()["quant"]._actions:
        if action.dest in inputs["quant"]:
            argv += [action.option_strings[-1], str(inputs["quant"][action.dest])]
    args = cli.build_parser().parse_args(argv)
    assert args.func(args) == 0
    return inputs


def _bytes(path):
    """What a file holds, or every file of a folder."""
    files = [p for p in path.rglob("*") if p.is_file()] if path.is_dir() else [path]
    return {p: p.read_bytes() for p in files}


def test_the_commands_run_on_these_inputs(given, run, tmp_path):
    """Else a refusal below could have another reason."""
    values = given["index"] | {"alignable_zarr": None, "output_dir": tmp_path / "index"}
    assert run("index", "--no-mappability", **values)[0] == 0
    assert run("rrna", **given["rrna"], output=tmp_path / "genes.gtf")[0] == 0
    # the folder for spilled fragments may be the one that holds the outputs and what is made of them
    own, ann = tmp_path / "run", tmp_path / "run" / "ann.bam"
    written = {"output_dir": own, "annotated_bam": ann, "tmpdir": tmp_path}
    assert run("quant", **given["quant"], **written)[0] == 0
    assert run("export", output_dir=own, output=tmp_path / "tables")[0] == 0
    assert run("report", output_dir=own, output=tmp_path / "report.html")[0] == 0


@pytest.mark.parametrize("relative", [False, True])
@pytest.mark.parametrize(
    "command, source, target",
    [
        (command, *pair)
        for command, names in OPTIONS.items()
        for pair in product(names["read"], names["written"])
    ],
)
def test_no_output_replaces_an_input(
    given, run, tmp_path, monkeypatch, command, source, target, relative
):
    """The output is given the input's own path, or its folder, where the input goes by the name of one of the files that
    the command writes there."""
    values = dict(given[command])
    if command == "quant" and target != "output_dir":
        values["output_dir"] = tmp_path / "run"
    path = given[command][source]
    if path.is_dir():
        values[target] = path if command in PRODUCT else path / "loci.feather"
    elif command in PRODUCT and target in ("output_dir", "output"):
        path = values[source] = tmp_path / PRODUCT[command]
        shutil.copy(given[command][source], path)
        values[target] = tmp_path
    else:
        values[target] = path
    before = _bytes(path)
    if relative:
        monkeypatch.chdir(tmp_path.parent)
        values = {name: os.path.relpath(value) for name, value in values.items()}
    code, report = run(command, **values)
    after = _bytes(path)
    assert {p: after.get(p) for p in before} == before
    # a run's exports go into its folder, and its spilled fragments into any, under names of their own
    if (command, source) != ("export", "output_dir") and (source, target) != (
        "index_dir",
        "tmpdir",
    ):
        assert code and path.name in report


@pytest.mark.parametrize("source", [*OPTIONS["quant"]["read"], "fasta", "gtf"])
def test_nothing_made_from_a_run_replaces_what_the_run_read(given, run, tmp_path, source):
    """Neither a report nor an export, and no more what its index was built from. Here the input goes by the name of an
    exported table."""
    values, path = dict(given["quant"]), tmp_path / "loci.tsv"
    if source == "index_dir":
        path = values[source] / "manifest.json"
    elif source in values:
        values[source] = shutil.copy(values[source], path)
    else:
        built = given["index"] | {source: shutil.copy(given["index"][source], path)}
        values["index_dir"] = tmp_path / "index"
        TranscriptIndex.build(built["fasta"], built["gtf"], values["index_dir"], write_tsv=False)
    assert run("quant", **values, output_dir=tmp_path / "run")[0] == 0
    before = path.read_bytes()
    for command, target in (("report", path), ("export", path.parent)):
        code, report = run(command, output_dir=tmp_path / "run", output=target)
        assert code and str(path.parent) in report
        assert path.read_bytes() == before


@pytest.mark.parametrize("ending", [".fai", ".gzi", ".FAI"])
def test_a_run_keeps_the_index_of_a_genome(given, run, tmp_path, ending):
    """Its own index was built from the genome. The index of a link to it lies beside the link. One may yet be missing, and
    on some disks a name in capital letters is the same file."""
    link = tmp_path / "link.fa"
    link.symlink_to(given["index"]["fasta"])
    values = given["quant"] | {"sequence_reference": None, "output_dir": tmp_path / "run"}
    for genome in (given["index"]["fasta"], link):
        path = Path(f"{genome}{ending}")
        before = path.read_bytes() if path.exists() else None
        code, report = run("quant", **values, annotated_bam=path)
        assert code and path.name in report
        assert (path.read_bytes() if path.exists() else None) == before


#: How Rigel's reports have begun since 0.7.1, and the tag that their data has stood in
BEGINNING = (
    '<!doctype html>\n<html lang="en"><head>\n<meta charset="utf-8">\n<meta name="viewport" '
    'content="width=device-width, initial-scale=1">\n<title>Another</title>\n'
)
DATA = '<script id="rigel-data" type="application/json">{}</script>\n'


@pytest.mark.parametrize(
    "held, kept",
    [("", False), (BEGINNING + DATA, False), (BEGINNING, True), (DATA, True), ("{}", True)],
    ids=["empty", "report", "page that begins alike", "text that quotes one", "text"],
)
def test_a_report_replaces_nothing_but_a_report(given, run, tmp_path, held, kept):
    """What the run's record names does not matter: the files may have moved since, or an earlier run alone read them."""
    path = tmp_path / "there.html"
    path.write_text(held)
    code, report = run("report", **given["report"], output=path)
    assert (bool(code), path.read_text() == held) == (kept, kept)
    assert not kept or path.name in report


def test_a_report_keeps_an_empty_input_and_stays_out_of_the_index(given, run, tmp_path):
    """A configuration that sets nothing is an input too. A folder in the index could take the name of one of its files."""
    settings, results = tmp_path / "settings.yaml", tmp_path / "run"
    settings.touch()
    index = given["quant"]["index_dir"]
    before = _bytes(index)
    assert run("quant", **given["quant"] | {"config": settings}, output_dir=results)[0] == 0
    for path in (settings, index / "transcripts.tsv" / "report.html"):
        code, report = run("report", output_dir=results, output=path)
        assert code and path.name in report
    assert settings.read_bytes() == b""
    assert _bytes(index) == before and not (index / "transcripts.tsv").exists()


@pytest.mark.skipif(
    shutil.which("minimap2") is None or shutil.which("samtools") is None,
    reason="rigel sim aligns with minimap2 and samtools",
)
def test_a_scenario_may_lie_with_what_is_made_of_it(run, tmp_path):
    """Unless it goes by the name of one of the files that are written there."""
    scenario = tmp_path / "scenario.txt"
    scenario.write_text(SCENARIO)
    assert run("sim", config=scenario, output_dir=tmp_path)[0] == 0
    assert scenario.read_text() == SCENARIO
    written = [path for path in tmp_path.iterdir() if path.is_file() and path != scenario]
    assert written
    # on some disks a name in capital letters is the same file
    for path in (*written, *(path.with_name(path.name.upper()) for path in written)):
        path.write_text(SCENARIO)
        assert run("sim", config=path, output_dir=tmp_path)[0]
        assert path.read_text() == SCENARIO


@pytest.mark.parametrize(
    "relpath",
    [
        "index/manifest.json",
        "index/transcripts.feather",
        "index/.rigel.lock",
        "index/scenario.yaml",
        "index",
    ],
)
def test_sim_refuses_a_scenario_in_or_at_its_index_folder(run, tmp_path, relpath):
    """``rigel sim`` builds a TranscriptIndex under ``<output_dir>/index``; a scenario file at or inside that
    subtree must be refused before anything is written."""
    out = tmp_path / "sim_out"
    scenario = out / relpath
    scenario.parent.mkdir(parents=True, exist_ok=True)
    scenario.write_text(SCENARIO)
    before = _bytes(out)
    code, report = run("sim", config=scenario, output_dir=out)
    assert code
    assert scenario.name in report
    assert _bytes(out) == before


@pytest.mark.parametrize("via", ["symlink_child", "target_child", "target_nested"])
def test_sim_refuses_a_scenario_through_symlinked_index_folder(run, tmp_path, via):
    """When ``<output_dir>/index`` is a symlink to another directory, a scenario inside that target (named either
    through the symlink or directly through its target) must still be refused before anything is written."""
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    (elsewhere / ".rigel.lock").touch()
    out = tmp_path / "sim_out"
    out.mkdir()
    (out / "index").symlink_to(elsewhere)
    if via == "symlink_child":
        (elsewhere / "manifest.json").write_text(SCENARIO)
        scenario = out / "index" / "manifest.json"
    elif via == "target_child":
        scenario = elsewhere / "manifest.json"
        scenario.write_text(SCENARIO)
    else:
        scenario = elsewhere / "sub" / "scenario.yaml"
        scenario.parent.mkdir()
        scenario.write_text(SCENARIO)
    before = _bytes(elsewhere)
    code, report = run("sim", config=scenario, output_dir=out)
    assert code
    assert scenario.name in report
    assert _bytes(elsewhere) == before


def test_sim_refuses_a_scenario_hardlinked_to_planned_output(run, tmp_path):
    """A scenario file named ``.yaml`` that is a hard link to a generated artifact is refused before building."""
    out = tmp_path / "sim_out"
    out.mkdir()
    gtf = out / "annotations.gtf"
    gtf.write_text(SCENARIO)
    scenario = tmp_path / "scenario.yaml"
    os.link(gtf, scenario)
    before = _bytes(out)
    code, report = run("sim", config=scenario, output_dir=out)
    assert code
    assert scenario.name in report
    assert _bytes(out) == before


def _write_bam_with_pg(path: Path, src_bam: Path, pg: list[dict]) -> Path:
    with pysam.AlignmentFile(str(src_bam), "rb") as fin:
        header = fin.header.to_dict()
        if pg:
            header["PG"] = pg
        else:
            header.pop("PG", None)
        with pysam.AlignmentFile(str(path), "wb", header=header) as fout:
            for rec in fin.fetch(until_eof=True):
                fout.write(rec)
    return path


@pytest.mark.parametrize(
    "kind, filename, payload",
    [
        ("other_bam", "other.bam", None),
        ("aligner_bam", "aligner.bam", None),
        ("rigel_sim_bam", "simulated.bam", None),
        ("bai", "sample.bam.bai", b"BAI\x01" + b"\x00" * 32),
        ("csi", "sample.bam.csi", gzip.compress(b"CSI\x01" + b"\x00" * 32)),
        ("tbi", "genes.gtf.gz.tbi", gzip.compress(b"TBI\x01" + b"\x00" * 32)),
        ("gzi", "genome.fa.gzi", b"\x01\x00\x00\x00\x00\x00\x00\x00" + b"\x00" * 16),
        (
            "gtf_gz",
            "genes.gtf.gz",
            gzip.compress(b'chr1\tt\texon\t1\t100\t.\t+\t.\tgene_id "g1";\n'),
        ),
        ("text", "notes.txt", b"keep this plain text file\n"),
        ("truncated_bam", "truncated.bam", gzip.compress(b"BAM\x01" + b"\xff" * 8)),
        ("sam_text", "pretend.sam", b"@HD\tVN:1.6\n@PG\tID:rigel\tPN:rigel\tVN:0.9.0\n"),
    ],
    ids=[
        "other_bam",
        "aligner_bam",
        "rigel_sim_bam",
        "bai",
        "csi",
        "tbi",
        "gzi",
        "gtf_gz",
        "text",
        "truncated_bam",
        "sam_text",
    ],
)
def test_an_annotated_bam_replaces_nothing_unowned(given, run, tmp_path, kind, filename, payload):
    """``--annotated-bam`` refuses to overwrite any existing non-empty file not owned by this run, before
    creating the output directory or scanning the BAM, and names both the conflicting path and a safe alternative."""
    target = tmp_path / filename
    if kind == "other_bam":
        _write_bam_with_pg(target, given["quant"]["bam_file"], [])
    elif kind == "aligner_bam":
        _write_bam_with_pg(
            target,
            given["quant"]["bam_file"],
            [{"ID": "minimap2", "PN": "minimap2", "VN": "2.28"}],
        )
    elif kind == "rigel_sim_bam":
        _write_bam_with_pg(
            target,
            given["quant"]["bam_file"],
            [{"ID": "rigel_sim", "PN": "rigel_sim", "VN": rigel.__version__}],
        )
    else:
        target.write_bytes(payload)
    before = target.read_bytes()
    out = tmp_path / "run"
    code, report = run("quant", **given["quant"], output_dir=out, annotated_bam=target)
    assert code
    assert target.name in report
    assert "older Rigel" in report
    assert target.read_bytes() == before
    assert not out.exists()


@pytest.mark.parametrize(
    "case",
    ["other_run", "inherited_header_copy", "downstream_pg_copy", "in_place_edit", "mid_run_tamper"],
)
def test_an_annotated_bam_requires_same_run_unmodified_ownership(given, run, tmp_path, case):
    """A Rigel ``@PG`` header alone does not grant overwrite permission: another run's external BAM, an edited
    derivative retaining the ``@PG`` header (with or without a downstream ``@PG``), an in-place edit of this run's
    own BAM, and an external replacement mid-run are all refused."""
    out_a = tmp_path / "run_a"
    ann_a = tmp_path / "ann_a.bam"
    assert run("quant", **given["quant"], output_dir=out_a, annotated_bam=ann_a)[0] == 0

    def _edit_bam(src: Path, dst: Path, *, append_pg: bool = False) -> None:
        with pysam.AlignmentFile(str(src), "rb") as fin:
            header = fin.header.to_dict()
            if append_pg:
                rigel_id = header["PG"][-1]["ID"]
                header["PG"].append({"ID": "samtools", "PN": "samtools", "PP": rigel_id})
            with pysam.AlignmentFile(str(dst), "wb", header=header) as fout:
                for rec in fin.fetch(until_eof=True):
                    rec.is_duplicate = True
                    fout.write(rec)

    if case == "other_run":
        target, dest_run = ann_a, tmp_path / "run_b"
    elif case == "inherited_header_copy":
        target, dest_run = tmp_path / "marked.bam", tmp_path / "run_b"
        _edit_bam(ann_a, target, append_pg=False)
    elif case == "downstream_pg_copy":
        target, dest_run = tmp_path / "marked_pg.bam", tmp_path / "run_b"
        _edit_bam(ann_a, target, append_pg=True)
    elif case == "in_place_edit":
        edited = tmp_path / "tmp_edited.bam"
        _edit_bam(ann_a, edited, append_pg=False)
        edited.replace(ann_a)
        target, dest_run = ann_a, out_a
    else:
        # Mid-run external edit after preflight/tables, right before publication.
        target, dest_run = ann_a, out_a
        tampered = tmp_path / "tampered.bam"
        _edit_bam(ann_a, tampered, append_pg=False)
        tampered_bytes = tampered.read_bytes()
        real_write = annotate.write_annotated_bam

        def tamper_before_publish(*args, **kwargs):
            tampered.replace(ann_a)
            return real_write(*args, **kwargs)

        with patch.object(annotate, "write_annotated_bam", side_effect=tamper_before_publish):
            code, report = run("quant", **given["quant"], output_dir=dest_run, annotated_bam=target)
        assert code
        assert target.name in report
        assert target.read_bytes() == tampered_bytes
        assert not json.loads((dest_run / outputs.SUMMARY).read_text())["annotated_bam_published"]
        return

    before = target.read_bytes()
    prior_summary = (
        (dest_run / outputs.SUMMARY).read_bytes() if (dest_run / outputs.SUMMARY).exists() else None
    )
    code, report = run("quant", **given["quant"], output_dir=dest_run, annotated_bam=target)
    assert code
    assert target.name in report
    assert target.read_bytes() == before
    if prior_summary is None:
        assert not dest_run.exists()
    else:
        assert (dest_run / outputs.SUMMARY).read_bytes() == prior_summary


def test_an_annotated_bam_names_its_program_and_allows_own_and_moved_reruns(given, run, tmp_path):
    """An empty placeholder or an unmodified BAM owned by this run may be replaced, each write names Rigel in an
    ``@PG`` line, re-annotating a Rigel BAM chains a second distinct ``@PG``, and moving a run tree alongside its
    annotated BAM still allows its own rerun."""
    tree = tmp_path / "before"
    tree.mkdir()
    ann = tree / "annotated.bam"
    ann.touch()
    out = tree / "run"
    assert run("quant", **given["quant"], output_dir=out, annotated_bam=ann)[0] == 0
    assert json.loads((out / outputs.SUMMARY).read_text())["annotated_bam_published"] is True
    assert json.loads((out / outputs.ANNOTATED_BAMS).read_text()) == {
        "lock_ino": (out / outputs.LOCK).lstat().st_ino,
        "annotated_bams": [
            {
                "path": str(ann),
                "output_dir": str(out),
                "size": ann.stat().st_size,
                "sha256": sha256(ann.read_bytes()).hexdigest(),
            }
        ],
        "config_sha256": sha256((out / outputs.CONFIG).read_bytes()).hexdigest(),
    }
    with pysam.AlignmentFile(str(ann), "rb") as bam:
        pg = bam.header.get("PG", [])
    assert any(
        entry.get("ID") == "rigel"
        and entry.get("PN") == "rigel"
        and entry.get("VN") == rigel.__version__
        for entry in pg
    )
    # Rerunning in place over the run's own annotated BAM succeeds.
    assert run("quant", **given["quant"], output_dir=out, annotated_bam=ann)[0] == 0

    # Moving the run tree together with its annotated BAM still verifies ownership for rerun.
    moved = tmp_path / "after"
    shutil.move(str(tree), str(moved))
    moved_out, moved_ann = moved / "run", moved / "annotated.bam"
    assert run("quant", **given["quant"], output_dir=moved_out, annotated_bam=moved_ann)[0] == 0

    # Re-annotating a BAM that already carries @PG ID:rigel chains a second distinct @PG ID with PN:rigel.
    reann = tmp_path / "reannotated.bam"
    assert (
        run(
            "quant",
            **(given["quant"] | {"bam_file": moved_ann}),
            output_dir=tmp_path / "run2",
            annotated_bam=reann,
        )[0]
        == 0
    )
    with pysam.AlignmentFile(str(reann), "rb") as bam:
        rigel_pgs = [entry for entry in bam.header.get("PG", []) if entry.get("PN") == "rigel"]
    assert len(rigel_pgs) == 2
    assert len({entry["ID"] for entry in rigel_pgs}) == 2
    assert (
        run(
            "quant",
            **(given["quant"] | {"bam_file": moved_ann}),
            output_dir=tmp_path / "run2",
            annotated_bam=reann,
        )[0]
        == 0
    )


@pytest.mark.parametrize("fmt, ext", [("tsv", ".tsv"), ("parquet", ".parquet")])
@pytest.mark.parametrize("table", ["quant", "gene_quant", "calibration_track", "loci"])
def test_export_to_another_folder_refuses_nonempty_target(given, run, tmp_path, fmt, ext, table):
    """``rigel export RUN -o OTHER_DIR`` refuses to overwrite any existing non-empty file in ``OTHER_DIR`` before
    writing any table."""
    other = tmp_path / "other"
    other.mkdir()
    existing = other / f"{table}{ext}"
    existing.write_bytes(b"preexisting user data\n")
    code, report = run("export", "-f", fmt, output_dir=given["export"]["output_dir"], output=other)
    assert code
    assert existing.name in report
    assert existing.read_bytes() == b"preexisting user data\n"
    assert list(other.iterdir()) == [existing]


def test_export_to_another_folder_allows_empty_and_refuses_symlink_and_inplace_reruns(
    given, run, tmp_path
):
    """Empty placeholders in ``OTHER_DIR`` are allowed; symlinks are refused atomically before writing any table;
    in-place ``rigel export RUN`` still reruns cleanly."""
    run_copy = tmp_path / "run_copy"
    shutil.copytree(given["export"]["output_dir"], run_copy)
    # In-place rerun works twice in a row.
    assert run("export", output_dir=run_copy)[0] == 0
    assert run("export", output_dir=run_copy)[0] == 0

    # Empty placeholder in OTHER_DIR is allowed.
    empty_dir = tmp_path / "empty_placeholders"
    empty_dir.mkdir()
    (empty_dir / "quant.tsv").touch()
    assert run("export", output_dir=run_copy, output=empty_dir)[0] == 0
    assert (empty_dir / "quant.tsv").stat().st_size > 0

    # Symlink at a later table in OTHER_DIR is refused before writing any earlier table.
    sym_dir = tmp_path / "sym_dest"
    sym_dir.mkdir()
    victim = tmp_path / "victim.tsv"
    victim.write_text("keep")
    (sym_dir / "loci.tsv").symlink_to(victim)
    code, report = run("export", output_dir=run_copy, output=sym_dir)
    assert code
    assert "loci.tsv" in report
    assert victim.read_text() == "keep"
    assert list(sym_dir.iterdir()) == [sym_dir / "loci.tsv"]


def test_export_and_report_keep_inputs_after_the_run_tree_moves(given, run, tmp_path):
    """Moving or renaming a parent folder holding both a run and its inputs must not let ``rigel export`` or
    ``rigel report`` overwrite those inputs — even an empty 0-byte input file."""
    before_tree = tmp_path / "before"
    before_tree.mkdir()
    empty_cfg = before_tree / "quant.tsv"
    empty_cfg.touch()
    controls = before_tree / "loci.tsv"
    shutil.copy(given["quant"]["rna_only_manifest"], controls)
    controls_bytes = controls.read_bytes()

    values = given["quant"] | {"config": empty_cfg, "rna_only_manifest": controls}
    assert run("quant", **values, output_dir=before_tree / "run")[0] == 0

    moved_tree = tmp_path / "after"
    shutil.move(str(before_tree), str(moved_tree))
    moved_run = moved_tree / "run"
    moved_empty_cfg = moved_tree / "quant.tsv"
    moved_controls = moved_tree / "loci.tsv"

    # Export into the moved parent folder must refuse without modifying either moved input or writing other tables.
    code, report = run("export", output_dir=moved_run, output=moved_tree)
    assert code
    assert moved_empty_cfg.name in report
    assert moved_empty_cfg.read_bytes() == b""
    assert moved_controls.read_bytes() == controls_bytes
    assert sorted(p.name for p in moved_tree.iterdir()) == ["loci.tsv", "quant.tsv", "run"]

    # Report targeting the moved 0-byte input must also refuse (rebased input protection beats the empty-file rule).
    code, report = run("report", output_dir=moved_run, output=moved_empty_cfg)
    assert code
    assert moved_empty_cfg.name in report
    assert moved_empty_cfg.read_bytes() == b""


@pytest.mark.parametrize("empty", [False, True], ids=["absent", "empty"])
def test_export_to_another_folder_keeps_a_file_that_appears_meanwhile(
    given, run, tmp_path, monkeypatch, empty
):
    """The tables are looked at before the first is written, and a large run's take minutes. What came to lie at one of
    them since is somebody's, as is the placeholder that somebody has filled."""
    other = tmp_path / "other"
    other.mkdir()
    target = other / "gene_quant.tsv"
    if empty:
        target.touch()
    publish = outputs.publish

    def appears(path, write, **options):
        if Path(path) == target:
            target.write_text("mine\n")
        return publish(path, write, **options)

    monkeypatch.setattr(outputs, "publish", appears)
    code, report = run("export", output_dir=given["export"]["output_dir"], output=other)
    assert code
    assert target.name in report
    assert target.read_text() == "mine\n"


def test_two_exports_into_one_folder_leave_one_runs_tables(given, run, tmp_path, monkeypatch):
    """Both find the folder empty. The one that writes the first table writes them all, and the other fails."""
    second = tmp_path / "second"
    shutil.copytree(given["export"]["output_dir"], second)
    other, publish, codes = tmp_path / "other", outputs.publish, []

    def interleave(path, write, **options):
        monkeypatch.setattr(outputs, "publish", publish)
        codes.append(run("export", output_dir=second, output=other)[0])
        return publish(path, write, **options)

    monkeypatch.setattr(outputs, "publish", interleave)
    codes.append(run("export", output_dir=given["export"]["output_dir"], output=other)[0])
    assert codes == [0, 1]
