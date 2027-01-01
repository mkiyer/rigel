"""The splice-junction strand tag a library is read with: what the user names is checked, what the tags gave is
counted and logged, and a library whose spliced reads carry no tag is not silently quantified as unstranded.

Auto reads XS and minimap2's ts on every spliced record and accepts a unanimous annotation when the fragment
lacks a usable tag. Explicit tag choices disable inference. An unknown spec is refused.
"""

import logging
import os

import pytest
import yaml

from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.pipeline import run_pipeline
from rigel.sim import ReadSimConfig, Scenario


@pytest.mark.parametrize(
    "spec", ["auto", "none", "XS", "ts", "XS,ts", "ts,XS", ("XS",), ("XS", "ts")]
)
def test_every_documented_tag_spec_is_accepted(spec):
    assert BamScanConfig(sj_strand_tag=spec).sj_strand_tag == spec


@pytest.mark.parametrize("spec", ["XZ", "xs", "XS;ts", ("XS", "XZ"), ("auto", "XS"), ()])
def test_an_unknown_tag_spec_is_refused(spec):
    with pytest.raises(ValueError, match="sj_strand_tag"):
        BamScanConfig(sj_strand_tag=spec)


@pytest.mark.parametrize("spec", ["XZ", "xs", "XS;ts", "ts,ts", ""])
def test_the_native_readers_refuse_a_spec_they_cannot_read(spec):
    """One layer down, the same rule: the scanner and the annotation writer refuse any spec but the ones
    they read, rather than reading it as ``XS,ts``, and an empty one rather than reading it as ``none``."""
    from rigel.native import BamAnnotationWriter, BamScanner, FragmentResolver

    for reader in (BamScanner, BamAnnotationWriter):
        with pytest.raises(ValueError, match="sj_tag_spec must be"):
            reader(FragmentResolver(), spec, True, True, 1000)


@pytest.mark.parametrize("spec", ["auto", "XS", "ts", "XS,ts", "ts,XS", "none"])
def test_the_native_readers_accept_every_spec_they_read(spec):
    from rigel.native import BamAnnotationWriter, BamScanner, FragmentResolver

    for reader in (BamScanner, BamAnnotationWriter):
        reader(FragmentResolver(), spec, True, True, 1000)


@pytest.fixture(scope="module")
def spliced_library(tmp_path_factory):
    sc = Scenario("sjtag", genome_length=4000, seed=7, work_dir=tmp_path_factory.mktemp("sjtag"))
    sc.add_gene(
        "g1",
        "+",
        [
            {"t_id": "t1", "exons": [(200, 400), (600, 800)], "abundance": 80},
            {"t_id": "t2", "exons": [(200, 400), (900, 1100)], "abundance": 20},
        ],
    )
    sim = ReadSimConfig(
        frag_mean=200, frag_std=30, frag_min=80, frag_max=450, read_length=100, seed=7
    )
    result = sc.build_oracle(n_fragments=300, sim_config=sim)
    yield result
    sc.cleanup()


def _run(library, spec):
    config = PipelineConfig(em=EMConfig(seed=7), scan=BamScanConfig(sj_strand_tag=spec))
    return run_pipeline(library.bam_path, library.index, config=config)


def test_auto_is_kept_and_what_the_tags_gave_is_logged(spliced_library, caplog):
    """``auto`` is a mode the scan reads with, so the result keeps it; the log reports what the tags gave, record by
    record, and every spliced record is counted once."""
    with caplog.at_level(logging.INFO, logger="rigel.pipeline"):
        pr = _run(spliced_library, "auto")
    assert pr.pipeline_config.scan.sj_strand_tag == "auto"
    st = pr.stats
    assert st.n_sj_tag_tagged > 0 and st.n_sj_tag_untagged == 0 and st.n_sj_tag_conflicting == 0
    messages = [
        r.getMessage()
        for r in caplog.records
        if "splice-junction strand tag auto" in r.getMessage()
    ]
    assert messages and f"{st.n_sj_tag_tagged} with a strand" in messages[0], messages


def test_spliced_reads_with_no_tag_are_not_silently_quantified_unstranded(spliced_library, caplog):
    """With no tag the strand model cannot train on the junctions, and the library reads as unstranded: a warning
    reports it."""
    with caplog.at_level(logging.WARNING, logger="rigel.pipeline"):
        _run(spliced_library, "none")
    warnings = [r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING]
    assert any("strand tag" in m and "unstranded" in m for m in warnings), warnings


def test_config_yaml_records_the_tag_spec(spliced_library, tmp_path):
    """The config.yaml a run writes names the tag spec the scan read with, so a rerun from it reads the same."""
    from rigel.cli import (
        resolve_quant_args,
        write_config_yaml,
        build_parser,
    )

    pr = _run(spliced_library, "auto")
    args = build_parser().parse_args(["quant", "--bam", "x.bam", "--index", "idx", "-o", "out"])
    resolve_quant_args(args)
    written = tmp_path / "config.yaml"
    write_config_yaml(written, args)
    recorded = yaml.safe_load(written.read_text())["quant"]["sj_strand_tag"]
    assert ",".join(recorded) == pr.pipeline_config.scan.sj_strand_tag


def _strip_tags_from_first_spliced(src, dst, n):
    """``src`` rewritten in its own record order with XS and ts removed from its first ``n`` spliced records."""
    import pysam

    seen = 0
    with (
        pysam.AlignmentFile(str(src), "rb") as inp,
        pysam.AlignmentFile(str(dst), "wb", template=inp) as out,
    ):
        for r in inp:
            if seen < n and any(op == 3 for op, _ in (r.cigartuples or ())):
                seen += 1
                r.set_tag("XS", None)
                r.set_tag("ts", None)
            out.write(r)
    return seen


@pytest.fixture(scope="module")
def late_tagged_library(tmp_path_factory):
    """A stranded library whose first 1,200 spliced records carry no strand tag and whose later ones carry XS."""
    work = tmp_path_factory.mktemp("late_tags")
    sc = Scenario("late_tags", genome_length=20_000, seed=11, work_dir=work)
    sc.add_gene(
        "g1",
        "+",
        [
            {
                "t_id": "t1",
                "exons": [(1000, 1300), (2000, 2300), (3000, 3300), (4000, 4300)],
                "abundance": 100,
            }
        ],
    )
    sim = ReadSimConfig(
        frag_mean=250,
        frag_std=40,
        frag_min=120,
        frag_max=450,
        read_length=100,
        strand_specificity=0.95,
        seed=11,
    )
    result = sc.build_oracle(n_fragments=6000, sim_config=sim)
    late = work / "late_tagged.bam"
    stripped = _strip_tags_from_first_spliced(result.bam_path, late, 1200)
    assert stripped == 1200, stripped
    os.link(result.bam_path, work / "every_record_tagged.bam")
    yield late, result.index
    sc.cleanup()


def test_auto_reads_the_tag_on_every_record_not_from_the_first_spliced_reads(late_tagged_library):
    """``auto`` reads each record's own tag. Choosing one mode from the first spliced reads finds no tag in a library
    whose first 1,200 spliced records lack one, and then reads none of the later, tagged records: a stranded library
    trains no strand observation and is quantified as unstranded."""
    bam, index = late_tagged_library
    pr = run_pipeline(
        str(bam),
        index,
        config=PipelineConfig(em=EMConfig(seed=7), scan=BamScanConfig(sj_strand_tag="auto")),
    )
    sm = pr.strand_models.exonic_spliced
    assert sm.n_observations > 0, (
        "the tagged spliced records after the first 1,200 trained no strand observation"
    )
    assert sm.strand_specificity > 0.75  # three junctions show no more of the protocol


def _scan(bam, index, tag):
    from rigel.pipeline import scan_and_buffer

    stats, models, buffer, _ = scan_and_buffer(
        str(bam), index, BamScanConfig(sj_strand_tag=tag, total_threads=2)
    )
    with buffer:
        return stats, models.sj_table


@pytest.mark.parametrize(
    "tag, untagged",
    [("auto", 0), ("none", 0), ("XS", 1200), (("XS", "ts"), 1200), (("ts", "XS"), 1200)],
)
def test_a_named_tag_that_spliced_records_lack_is_warned_of(
    late_tagged_library, caplog, tag, untagged
):
    """1,200 spliced records carry no tag. ``auto`` reads their strand from the annotation, and ``none`` asks for none. A
    named tag leaves them without a strand, so the run says how many they are and advises ``auto``. Where every record
    carries the tag that is named there is nothing to say."""
    from rigel.pipeline import _log_sj_tags

    def warnings(bam) -> list[str]:
        caplog.clear()
        scan = BamScanConfig(sj_strand_tag=tag, total_threads=2)
        with caplog.at_level(logging.WARNING, logger="rigel.pipeline"):
            _log_sj_tags(_scan(bam, index, tag)[0], scan)
        said = [r.getMessage() for r in caplog.records]
        return [message for message in said if "carry no readable strand" in message]

    bam, index = late_tagged_library
    found = warnings(bam)
    if not untagged:
        assert not found
        return
    assert len(found) == 1
    assert found[0].startswith("1,200 of ") and "XS" in found[0] and "at auto" in found[0]
    assert not warnings(bam.parent / "every_record_tagged.bam")


def test_auto_recovers_the_tagged_table_without_changing_record_counts(tmp_path, caplog):
    from dataclasses import fields

    import numpy as np

    sc = Scenario("untagged", genome_length=6000, seed=9, work_dir=tmp_path)
    for gene, strand, start in (("a", "+", 200), ("b", "-", 2400)):
        exons = [(start, start + 220), (start + 400, start + 620)]
        sc.add_gene(gene, strand, [{"t_id": f"{gene}1", "exons": exons, "abundance": 100}])
    sim = ReadSimConfig(read_length=100, strand_specificity=0.85, seed=9)
    result = sc.build_oracle(n_fragments=900, sim_config=sim)
    bare = tmp_path / "bare.bam"
    n = _strip_tags_from_first_spliced(result.bam_path, bare, 10_000)
    tagged, expected = _scan(result.bam_path, result.index, "auto")
    assert tagged.n_sj_tag_tagged == n > 0
    assert len(set(expected.motif_strand)) == 2
    assert expected.n_sense.sum() and expected.n_antisense.sum()
    with caplog.at_level(logging.INFO, logger="rigel.pipeline"):
        pr = run_pipeline(str(bare), result.index, config=PipelineConfig(em=EMConfig(seed=7)))
    assert pr.stats.n_sj_tag_untagged == n
    assert pr.stats.n_sj_tag_tagged == pr.stats.n_sj_tag_conflicting == 0
    assert pr.stats.n_strand_trained == tagged.n_strand_trained > 0
    for field in fields(expected):
        np.testing.assert_array_equal(
            getattr(pr.strand_models.sj_table, field.name), getattr(expected, field.name)
        )
    assert "from the annotation" in caplog.text
    assert "quantified as unstranded" not in caplog.text
    for spec in ("none", "XS", "ts", "XS,ts"):
        stats, junctions = _scan(bare, result.index, spec)
        assert junctions.n_observations == stats.n_strand_trained == 0
        assert stats.n_with_annotated_sj == tagged.n_with_annotated_sj
    sc.cleanup()


def test_auto_abstains_when_the_untagged_path_has_opposite_strand_holders(tmp_path):
    sc = Scenario("shared", genome_length=4000, seed=43, work_dir=tmp_path)
    for gene, strand, start in (("a", "+", 100), ("b", "-", 150)):
        exons = [(start, 400), (600, 900)]
        sc.add_gene(gene, strand, [{"t_id": f"{gene}1", "exons": exons, "abundance": 100}])
    with pytest.warns(RuntimeWarning, match="strand-coincident splice junction"):
        result = sc.build_oracle(
            n_fragments=500, sim_config=ReadSimConfig(read_length=100, seed=43)
        )
    bare = tmp_path / "bare.bam"
    assert _strip_tags_from_first_spliced(result.bam_path, bare, 10_000) > 0
    stats, table = _scan(bare, result.index, "auto")
    assert stats.n_with_annotated_sj > 0
    assert table.n_observations == stats.n_strand_trained == 0
    sc.cleanup()
