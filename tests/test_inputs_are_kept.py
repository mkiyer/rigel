"""No output may replace an input, whatever the command. Every option that takes a text is listed here as one that its command
reads from, writes to, or uses for no path, and each it reads is set against each it writes. An option that names a new
input fails here until it is listed, and then until it is protected."""

from __future__ import annotations

import json
import os
import shutil
from hashlib import sha256
from importlib import resources
from itertools import product
from pathlib import Path

import pytest
from _bam_builder import R1_FWD, R2_REV, record, write_bam
from _index_builder import write_fasta

from rigel import cli
from rigel.index import TranscriptIndex

OPTIONS = {
    "index": {
        "read": ["fasta", "gtf", "alignable_zarr", "config"],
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
