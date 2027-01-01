"""Reference opportunity groups (``rigel index --ref-groups``): which references are calibrated together.

A table puts every reference of the FASTA into one group. It is refused where it does not cover them exactly, and where
a group has no sequence between genes to read a gDNA background from. Each group then has a background of its own, so a
genome that the library does not hold changes nothing, to the bit, even where its genes share sequence with another's.
Every library below is made here, so what each fragment is, is known.
"""

from __future__ import annotations

import json
import logging
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from _bam_builder import R1_FWD, R1_REV, R2_FWD, R2_REV, SECONDARY, record, write_bam
from _index_builder import write_fasta, write_fasta_sequences

from rigel import cli
from rigel.calibration.group_slice import GroupRates, anchored_groups, intergenic_evidence
from rigel.calibration.region_arrays import RegionArrays
from rigel.calibration.signature import RegionType, coarse_type_array
from rigel.config import BamScanConfig
from rigel.estimator import _tpm, _tpm_cond
from rigel.index import (
    INDEX_FORMAT_VERSION,
    MANIFEST_JSON,
    REF_LENGTHS_FEATHER,
    TranscriptIndex,
)

REFS = {"chrH1": 4000, "chrH2": 4000, "chrV": 3000}


def _gene(ref, start, end, name):
    return (
        f'{ref}\tt\texon\t{start + 1}\t{end}\t.\t+\t.\tgene_id "{name}"; transcript_id "{name}";\n'
    )


#: A host with sequence between genes, and a virus whose genes fill it.
HOST = _gene("chrH1", 500, 1500, "GH")
PACKED = _gene("chrV", 0, 1800, "GV1") + _gene("chrV", 1800, 3000, "GV2")
TWO_GROUPS = "chrH1\thost\nchrH2\thost\nchrV\tvirus\n"


def _build(base, groups: str | None, gtf: str = HOST, unknown=None):
    """The index directory `rigel index` writes, through the command line."""
    base.mkdir(parents=True, exist_ok=True)
    fasta = write_fasta(base / "genome.fa", REFS, unknown)
    (base / "genes.gtf").write_text(gtf)
    command = ["index", "--fasta", str(fasta), "--gtf", str(base / "genes.gtf"), "--no-mappability"]
    command += ["--no-tsv", "-o", str(base / "index")]
    if groups is not None:
        (base / "groups.tsv").write_text(groups)
        command += ["--ref-groups", str(base / "groups.tsv")]
    args = cli.build_parser().parse_args(command)
    assert args.func(args) == 0
    return base / "index"


def test_every_reference_has_its_group_and_the_manifest_names_the_table(tmp_path):
    out = _build(tmp_path, f"# which genome\nref\tgroup\n{TWO_GROUPS}\n")
    manifest = json.loads((out / MANIFEST_JSON).read_text())
    assert manifest["format_version"] == INDEX_FORMAT_VERSION == 16
    source = manifest["sources"]["ref_groups"]
    assert source["path"] == str((tmp_path / "groups.tsv").resolve())
    assert len(source["sha256"]) == 64
    table = pd.read_feather(out / REF_LENGTHS_FEATHER)
    assert table["ref"].tolist() == list(REFS)
    assert table["group"].tolist() == ["host", "host", "virus"]
    index = TranscriptIndex.load(out)
    assert index.ref_groups == {"chrH1": "host", "chrH2": "host", "chrV": "virus"}
    assert index.group_names == ("host", "virus")
    assert index.ref_group_ids.tolist() == [0, 0, 1]
    assert index.has_multiple_groups


def test_without_a_table_all_references_are_one_group(tmp_path):
    out = _build(tmp_path, None)
    assert json.loads((out / MANIFEST_JSON).read_text())["sources"]["ref_groups"] is None
    index = TranscriptIndex.load(out)
    assert set(index.ref_groups.values()) == {"default"}
    assert not index.has_multiple_groups


@pytest.mark.parametrize(
    "table, refusal",
    [
        ("chrH1\thost\nchrH2\thost\n", "missing 1 FASTA reference"),
        (TWO_GROUPS + "chrX\thost\n", "not present in the FASTA"),
        (TWO_GROUPS + "chrH1\tvirus\n", "duplicate reference"),
        ("chrH1\thost\textra\nchrH2\thost\nchrV\tvirus\n", "expected 2 tab-separated"),
        ("chrH1\t\nchrH2\thost\nchrV\tvirus\n", "must be non-empty"),
    ],
    ids=["partial", "unknown", "duplicate", "columns", "empty"],
)
def test_a_table_that_does_not_cover_the_references_exactly_is_refused(table, refusal, tmp_path):
    with pytest.raises(SystemExit, match=refusal):
        _build(tmp_path, table)
    assert not (tmp_path / "index" / MANIFEST_JSON).exists()


@pytest.mark.parametrize("unknown", [None, {"chrV": [(1800, 2000)]}], ids=["packed", "only a gap"])
def test_a_group_with_nothing_between_its_genes_is_refused(unknown, tmp_path):
    """Its gDNA background would rest on nothing. A gap is not sequence, so one between two genes does not help."""
    gtf = HOST + PACKED
    if unknown:
        gtf = HOST + _gene("chrV", 0, 1800, "GV1") + _gene("chrV", 2000, 3000, "GV2")
    with pytest.raises(SystemExit, match="virus have no sequence between genes"):
        _build(tmp_path, TWO_GROUPS, gtf, unknown)
    assert not (tmp_path / "index" / MANIFEST_JSON).exists()
    # one group for both, and the same genome is taken
    _build(tmp_path, TWO_GROUPS.replace("virus", "host"), gtf, unknown)


@pytest.mark.parametrize("short", [1, 0], ids=["a base short", "long enough"])
def test_a_group_with_little_between_its_genes_is_warned_of(short, tmp_path, caplog):
    """The longest stretch between genes is held against the longest fragment a scan keeps."""
    stretch = BamScanConfig.max_frag_length - short
    gtf = HOST + _gene("chrV", 0, 3000 - stretch, "GV")
    with caplog.at_level(logging.WARNING, logger="rigel.index"):
        _build(tmp_path, TWO_GROUPS, gtf)
    assert (f"virus ({stretch:,} bases)" in caplog.text) == bool(short)


# ── quantification ────────────────────────────────────────────────────────────────────────────────


#: A genome of 200 kb with twenty genes of three exons each, and one as large for a second group.
SIZE = 200_000
EXONS = ((2000, 2400), (4000, 4400), (6000, 6400))
#: The library's fragment lengths: normal, held to these bounds.
SHORTEST, LONGEST = 80, 260


def _genes(prefix, n=20):
    return [
        (f"{prefix}{g}", "+-"[g % 2], [(a + g * 10_000, b + g * 10_000) for a, b in EXONS])
        for g in range(n)
    ]


class Library:
    """Read pairs of 50 bases, each where its fragment came from, on genomes ``h1`` and ``m1``, without strands.

    *shared* bases from the start of the first exon of the first eight genes are alike in both genomes: a fragment inside
    them is placed on both.
    """

    REFS = ("h1", "m1")

    def __init__(self, seed, shared=0):
        self.rng, self.rows, self.shared, self.n = np.random.default_rng(seed), [], shared, 0

    def _length(self, most):
        while True:
            w = int(round(self.rng.normal((SHORTEST + LONGEST) / 2, (LONGEST - SHORTEST) / 6)))
            if SHORTEST <= w <= min(LONGEST, most):
                return w

    def _mate(self, name, flag, exons, lo, hi, ref, strand, nh):
        blocks, before = [], 0
        for a, b in exons:
            x, y = max(lo, before), min(hi, before + b - a)
            if y > x:
                blocks.append((a + x - before, a + y - before))
            before += b - a
        cigar = "".join(
            (f"{a - blocks[i - 1][1]}N" if i else "") + f"{b - a}M"
            for i, (a, b) in enumerate(blocks)
        )
        xs = strand if len(blocks) > 1 else None
        start = blocks[0][0]
        return start, lambda mate: record(
            name, flag, start, cigar, mate, ref=ref, nh=nh, nm=0, xs=xs
        )

    def _pair(self, name, exons, s, w, ref, strand, forward, other=0, nh=1):
        f1, f2 = (R1_FWD, R2_REV) if forward else (R2_FWD, R1_REV)
        p1, m1 = self._mate(name, f1 | other, exons, s, s + 50, ref, strand, nh)
        p2, m2 = self._mate(name, f2 | other, exons, s + w - 50, s + w, ref, strand, nh)
        self.rows += [m1(p2), m2(p1)]

    def _fragment(self, exons, strand, ref, twin_of):
        size = sum(b - a for a, b in exons)
        w = self._length(size)
        s, forward = int(self.rng.integers(0, size - w + 1)), bool(self.rng.integers(2))
        twin = twin_of(s, w)
        name, self.n = f"f{self.n:06d}", self.n + 1
        nh = 1 if twin is None else 2
        self._pair(name, exons, s, w, ref, strand, forward, nh=nh)
        if twin is not None:
            self._pair(name, *twin, w, 1 - ref, strand, forward, SECONDARY, nh)

    def rna(self, ref, gene, n):
        _, strand, exons = gene
        alike = exons[0][0] // 10_000 < 8
        for _ in range(n):
            self._fragment(
                exons,
                strand,
                ref,
                lambda s, w: (exons, s) if alike and s + w <= self.shared else None,
            )

    def dna(self, ref, n, size=SIZE):
        def twin(s, w):
            start = s // 10_000 * 10_000 + EXONS[0][0]
            inside = s < 80_000 and start <= s and s + w <= start + self.shared
            return ([(0, size)], s) if inside else None

        for _ in range(n):
            self._fragment([(0, size)], "+", ref, twin)

    def bam(self, path, refs):
        """The BAM of the alignments on *refs* alone, as an aligner that knows no other genome writes it."""
        kept = [r for r in self.rows if r.reference_id < len(refs)]
        if len(refs) == 1:
            for r in kept:
                r.set_tag("NH", 1, "i")
        return write_bam(path, kept, refs)


def _index(base, genes, refs, groups=None, shared=0):
    """An index of *genes* (by reference) over random sequence, the same wherever a genome of that name is built."""
    base.mkdir(parents=True)
    sequence = {
        ref: np.random.default_rng(sum(map(ord, ref))).choice(list("ACGT"), n)
        for ref, n in refs.items()
    }
    if shared and "m1" in refs:
        for g in range(8):
            at = slice(g * 10_000 + EXONS[0][0], g * 10_000 + EXONS[0][0] + shared)
            sequence["m1"][at] = sequence["h1"][at]
    fasta = write_fasta_sequences(base / "g.fa", {r: "".join(s) for r, s in sequence.items()})
    lines = [
        f'{ref}\tt\texon\t{a + 1}\t{b}\t.\t{strand}\t.\tgene_id "G{t}"; transcript_id "{t}";\n'
        for ref, members in genes.items()
        for t, strand, exons in members
        for a, b in exons
    ]
    (base / "g.gtf").write_text("".join(lines))
    table = None
    if groups:
        table = base / "groups.tsv"
        table.write_text("".join(f"{r}\t{g}\n" for r, g in groups.items()))
    TranscriptIndex.build(
        fasta, base / "g.gtf", base / "index", write_tsv=False, ref_groups_path=table
    )
    return base / "index"


def _quant(index, bam, out, mode="fractional"):
    command = ["quant", "--index", str(index), "--bam", bam, "-o", str(out), "--threads", "1"]
    args = cli.build_parser().parse_args([*command, "--assignment-mode", mode, "--seed", "42"])
    assert args.func(args) == 0
    tables = {
        name: pd.read_feather(out / f"{name}.feather").set_index(key)
        for name, key in (("quant", "transcript_id"), ("gene_quant", "gene_id"))
    }
    for table in tables.values():
        table.index = table.index.astype(str)
    return tables, json.loads((out / "summary.json").read_text())


POOLS = ("count_gdna", "count_nascent", "count_annotated", "count_intergenic")
GROUPS = {"h1": "human", "m1": "mouse"}
HUMAN, MOUSE = {"h1": _genes("h")}, {"m1": _genes("m")}


@pytest.mark.parametrize("mode", ["fractional", "sample"])
@pytest.mark.parametrize(
    "shared, mouse",
    [(0, MOUSE), (400, MOUSE), (400, {"m1": MOUSE["m1"][8:]})],
    ids=["no shared sequence", "homologs", "copies between its genes"],
)
def test_a_genome_the_library_does_not_hold_changes_nothing(shared, mouse, mode, tmp_path):
    """Human RNA and gDNA, against the human genome alone and beside a mouse genome. With the groups every column of every
    human gene and every pool is the same to the bit. Where a third of eight genes' fragments fit a mouse gene as well, the
    mouse's place holds no gDNA and gives the locus no gDNA length. The mouse genes are candidates there all the same, so
    the EM takes another path to the same answer. Where the mouse's annotation lacks those genes, their places hold nothing
    that the fragments could be. As one group, the empty genome halves the background, and gDNA in introns
    is called RNA."""
    library = Library(5, shared)
    for gene in HUMAN["h1"][::2]:
        library.rna(0, gene, 300)
    library.dna(0, 3000)
    both = {"h1": SIZE, "m1": SIZE}
    bam = library.bam(tmp_path / "both.bam", both)
    grouped, s_grouped = _quant(
        _index(tmp_path / "g", HUMAN | mouse, both, GROUPS, shared), bam, tmp_path / "og", mode
    )
    _, s_one = _quant(
        _index(tmp_path / "u", HUMAN | mouse, both, None, shared), bam, tmp_path / "ou"
    )
    alone, s_alone = _quant(
        _index(tmp_path / "h", HUMAN, {"h1": SIZE}),
        library.bam(tmp_path / "h.bam", {"h1": SIZE}),
        tmp_path / "oh",
        mode,
    )
    nascent = s_alone["quantification"]["count_nascent"]
    assert s_one["quantification"]["count_nascent"] > 800 + nascent
    for pool in POOLS:
        got, want = (s["quantification"][pool] for s in (s_grouped, s_alone))
        assert got == (pytest.approx(want, abs=1e-3) if shared else want), pool
    for name, table in alone.items():
        rows = grouped[name].loc[table.index]
        assert set(rows.columns) - set(table.columns) == {"group", "group_tpm", "group_tpm_cond"}
        assert set(rows["group"]) == {"human"}
        # the mouse's rows count nothing, so a million over all genes is the group's own, and the library's alone
        for column in ("tpm", "tpm_cond"):
            np.testing.assert_array_equal(rows[column], rows[f"group_{column}"])
        # the locus numbers count the mouse's loci; what a homolog shares, it shares with the mouse gene
        apart = {"locus_id", "nascent_id"}
        apart |= {"count_own", "shares_with", "shares_count"} if shared else set()
        # and which of its fragments are drawn for it can differ
        apart |= {"posterior_mean"} if shared and mode == "sample" else set()
        for column in table.columns.difference(list(apart)):
            got, want = rows[column].to_numpy(), table[column].to_numpy()
            if want.dtype.kind != "f":
                assert (got.astype(str) == want.astype(str)).all(), column
            elif shared:
                np.testing.assert_allclose(got, want, rtol=1e-6, atol=1e-6, err_msg=column)
            else:
                np.testing.assert_array_equal(got, want, err_msg=column)
        rest = grouped[name].drop(index=table.index)
        assert (rest["group"] == "mouse").all() and (rest["count"] == 0.0).all()


def test_two_genomes_each_keep_their_own_background(tmp_path):
    """The mouse has a tenth of the human's gDNA and eight genes share sequence across the genomes, so a locus joins
    both. Each fragment is told from RNA by the rate of the genome it lies on: nearly none is called nascent RNA, where
    one background for both calls a third of it that, and no gene of either gains or loses by it."""
    library = Library(5, 400)
    for ref, genes, dna in ((0, HUMAN["h1"], 4000), (1, MOUSE["m1"], 400)):
        for gene in genes[::2]:
            library.rna(ref, gene, 300)
        library.dna(ref, dna)
    both = {"h1": SIZE, "m1": SIZE}
    bam = library.bam(tmp_path / "b.bam", both)
    (tables, summary), (_, one) = (
        _quant(
            _index(tmp_path / f"i{bool(groups)}", HUMAN | MOUSE, both, groups, 400),
            bam,
            tmp_path / f"o{bool(groups)}",
        )
        for groups in (GROUPS, None)
    )
    assert summary["quantification"]["count_nascent"] < 50
    assert one["quantification"]["count_nascent"] > 1000
    counts = tables["quant"].groupby("group")["count"].sum()
    assert counts["human"] == pytest.approx(3000, abs=60)
    assert counts["mouse"] == pytest.approx(3000, abs=60)
    for column in ("group_tpm", "group_tpm_cond"):
        for table in tables.values():
            assert table.groupby("group")[column].sum().tolist() == pytest.approx([1e6, 1e6])

    by_group = summary["calibration"]["by_group"]
    assert list(by_group) == ["human", "mouse"]
    rate = {name: block["background_rate"] for name, block in by_group.items()}
    assert rate["human"] / rate["mouse"] == pytest.approx(10, rel=0.3)
    assert sum(block["fragments"] for block in by_group.values()) == library.n
    assert [block["background_from"] for block in by_group.values()] == [["human"], ["mouse"]]
    # the library's scalars are one group's, all of them
    library_wide = summary["calibration"]
    fields = ("gdna_capture_weight", "gdna_capture_saturation", "capture_response")
    assert any(all(library_wide[f] == block[f] for f in fields) for block in by_group.values())
    assert "by_group" not in one["calibration"]


@pytest.mark.parametrize("ends, own", [(100, False), (1000, True)])
def test_a_group_with_too_little_between_its_genes_borrows_a_background(
    ends, own, tmp_path, caplog
):
    """A virus of 6 kb, its two genes side by side, with RNA alone. On 100 bases at either end half a fragment is a rate
    by which a quarter of its RNA would be gDNA, so its background is the host's, as in one group with it. 1,000 bases
    tell that it has none of its own. The host's own results do not move either way."""
    virus = {"m1": [("va", "+", [(ends, 3000)]), ("vb", "+", [(3000, 6000 - ends)])]}
    library = Library(1)
    for gene in HUMAN["h1"][::2]:
        library.rna(0, gene, 200)
    library.dna(0, 2000)
    for gene in virus["m1"]:
        library.rna(1, gene, 400)
    refs = {"h1": SIZE, "m1": 6000}
    bam = library.bam(tmp_path / "b.bam", refs)
    made = {
        tag: _quant(_index(tmp_path / tag, HUMAN | virus, refs, groups), bam, tmp_path / f"o{tag}")
        for tag, groups in (("one", None), ("two", GROUPS))
    }
    block = made["two"][1]["calibration"]["by_group"]["mouse"]
    assert block["background_from"] == (["mouse"] if own else ["human"])
    assert ("calibrated with the group(s) human" in caplog.text) == (not own)
    counted = {tag: t["quant"].loc[["va", "vb"], "count"].sum() for tag, (t, _) in made.items()}
    assert counted["one"] > 740
    assert (
        counted["two"] == pytest.approx(counted["one"], abs=1.0)
        if not own
        else counted["two"] > 790
    )


def test_a_group_with_rna_and_no_gdna_keeps_the_background_it_reads(tmp_path):
    """Mouse RNA without mouse gDNA, in a library with human gDNA. That nothing lies between the mouse's genes is its
    background, so none of its RNA is taken for the human's gDNA."""
    library = Library(4)
    library.dna(0, 4000)
    for ref, genes in ((0, HUMAN["h1"]), (1, MOUSE["m1"])):
        for gene in genes[::2]:
            library.rna(ref, gene, 100)
    refs = {"h1": SIZE, "m1": SIZE}
    tables, summary = _quant(
        _index(tmp_path / "i", HUMAN | MOUSE, refs, GROUPS),
        library.bam(tmp_path / "b.bam", refs),
        tmp_path / "o",
    )
    assert summary["calibration"]["by_group"]["mouse"]["background_from"] == ["mouse"]
    assert tables["quant"].groupby("group")["count"].sum()["mouse"] == pytest.approx(1000, abs=3)


def test_a_larger_genome_without_dna_lends_nobody_its_background(tmp_path):
    """The mouse's sequence is four times the human's and holds a little RNA. That it has no gDNA says nothing of the
    human's, which has thousands of fragments of its own between its genes."""
    library = Library(5, 400)
    for gene in HUMAN["h1"][::2]:
        library.rna(0, gene, 300)
    library.rna(1, MOUSE["m1"][18], 20)
    library.dna(0, 3000)
    refs = {"h1": SIZE, "m1": 4 * SIZE}
    _, summary = _quant(
        _index(tmp_path / "i", HUMAN | MOUSE, refs, GROUPS, 400),
        library.bam(tmp_path / "b.bam", refs),
        tmp_path / "o",
    )
    blocks = summary["calibration"]["by_group"]
    assert blocks["mouse"]["fragments"] > 0
    assert [blocks[name]["background_from"] for name in blocks] == [["human"], ["mouse"]]
    assert summary["quantification"]["count_nascent"] < 50


@pytest.mark.parametrize("tpm", [_tpm, _tpm_cond])
def test_rows_that_count_nothing_change_no_bit_of_the_others(tpm):
    """A sum in floating point depends on how many terms it has, zeros too. TPM's does not."""
    rng = np.random.default_rng(1)
    counts, lengths = rng.gamma(0.5, 100.0, 5000), rng.uniform(50, 5000, 5000)
    beside = np.r_[np.zeros(3001), counts], np.r_[np.full(3001, 700.0), lengths]
    np.testing.assert_array_equal(tpm(*beside)[3001:], tpm(counts, lengths))


@pytest.mark.parametrize(
    "evidence, anchored",
    [
        # a fifth of a fragment is to be expected on the second's 20 starts
        ([(1000.0, 1e5, 1e5), (0.0, 20.0, 20.0)], [True, False]),
        # five hundred fragments are, and none came: an answer
        ([(1000.0, 1e5, 1e5), (0.0, 1e5, 1e5)], [True, True]),
        # what a genome holds is its own answer, however empty one with more sequence is
        ([(5000.0, 2e7, 2e7), (0.1, 5e7, 5e7)], [True, True]),
        ([(0.0, 1e9, 1e9), (100.0, 3e6, 3e6)], [True, True]),
        # no gDNA at all: the one with more sequence still reads that best
        ([(0.0, 1e5, 1e5), (0.0, 100.0, 100.0)], [True, False]),
        # nothing but short stretches, whatever lies there
        ([(1000.0, 1e5, 1e5), (0.0, 0.0, 20.0)], [True, False]),
        # nobody to borrow from
        ([(0.0, 0.0, 30.0), (0.0, 0.0, 50.0)], [False, True]),
        ([(0.0, 0.0, 0.0)], [True]),
    ],
)
def test_who_reads_a_background_of_its_own(evidence, anchored):
    assert anchored_groups(evidence).tolist() == anchored


def test_a_short_stretch_between_genes_is_no_evidence(tmp_path):
    """RNA that runs past a gene lies within a fragment of it, so what a stretch shorter than the longest fragment holds
    may all be that. It counts among the starts alone."""
    genes = {"v": [("v1", "+", ((400, 20_000),)), ("v2", "+", ((21_500, 40_000),))]}
    index = TranscriptIndex.load(_index(tmp_path / "i", genes, {"v": 40_300}))
    frame = RegionArrays.from_index(index)
    between = coarse_type_array(frame.signature) == RegionType.INTERGENIC
    assert (frame.end - frame.start)[between].tolist() == [400, 1500, 300]
    calibration = SimpleNamespace(
        gdna_region_eff_len=np.where(between, 100.0, 7.0),
        count_gdna_region=np.where(between, [50.0, 0, 3.0, 0, 20.0], 9.0),
    )
    assert intergenic_evidence(calibration, frame, 1000) == (3.0, 100.0, 300.0)
    assert intergenic_evidence(calibration, frame, 1501) == (0.0, 0.0, 300.0)


def test_the_groups_rates_are_weights_against_the_highest():
    rates = GroupRates.of([0, 0, 1, 2], (), [0.5, 2.0, 0.0])
    assert rates.anchor_rate == 2.0
    assert rates.ref_weight.tolist() == [0.25, 0.25, 1.0, 0.0]
    assert rates.log_ref_weight.tolist() == [np.log(0.25), np.log(0.25), 0.0, -np.inf]
    # no group has gDNA: none differs
    assert GroupRates.of([0, 1], (), [0.0, 0.0]).ref_weight.tolist() == [1.0, 1.0]


def test_any_groups_capture_without_strands_is_warned_of(tmp_path, monkeypatch, caplog):
    """The summary's warning is the library's: one group that looks captured and keeps no strands is enough, though the
    library-wide scalars are another's."""
    from rigel.calibration import capture_eff_length

    fit = capture_eff_length.fit_capture_response

    def only_the_mouse(calibration, index, *args, **kw):
        return replace(fit(calibration, index, *args, **kw), unstranded="m1" in index.ref_names)

    monkeypatch.setattr(capture_eff_length, "fit_capture_response", only_the_mouse)
    library = Library(9)
    library.rna(0, HUMAN["h1"][0], 200)
    library.rna(1, MOUSE["m1"][0], 100)
    refs = {"h1": SIZE, "m1": SIZE}
    caplog.set_level(logging.INFO, logger="rigel.pipeline")
    _, summary = _quant(
        _index(tmp_path / "i", HUMAN | MOUSE, refs, GROUPS),
        library.bam(tmp_path / "b.bam", refs),
        tmp_path / "o",
    )
    assert summary["unstranded_capture_warning"] is True
    caps = [r.getMessage() for r in caplog.records if "junction cap" in r.getMessage()]
    assert sorted(line.split(": ")[0] for line in caps) == [
        "reference group human",
        "reference group mouse",
    ]


def test_a_group_without_genes_is_calibrated_and_reported(tmp_path):
    """A decoy sequence holds gDNA and no gene. The run finishes, and the report of a grouped run is built."""
    from rigel.report import build_report

    library = Library(9)
    for gene in HUMAN["h1"][::2]:
        library.rna(0, gene, 100)
    library.dna(1, 200)
    refs = {"h1": SIZE, "m1": SIZE}
    tables, summary = _quant(
        _index(tmp_path / "i", HUMAN, refs, {"h1": "human", "m1": "decoy"}),
        library.bam(tmp_path / "b.bam", refs),
        tmp_path / "o",
    )
    assert summary["quantification"]["count_intergenic"] == pytest.approx(200.0)
    assert set(tables["quant"]["group"]) == {"human"}
    assert "Rigel" in build_report(tmp_path / "o").read_text()
