"""The ribosomal RNA genes: a genome that holds the repeat needs them in its annotation, and `rigel rrna` writes those that
are missing."""

from __future__ import annotations

import gzip
import itertools
import json
import logging
import re
import subprocess
import sys

import numpy as np
import pysam
import pytest

from rigel.index import TranscriptIndex
from rigel.pipeline import warn_of_missing_rrna
from rigel.rrna import (
    CONSERVED,
    OPPOSITE,
    Exons,
    _lined_up,
    annotate,
    find_copies,
    find_sites,
    load_units,
    missing_genes,
    reverse_complement,
)
from rigel.types import Strand

GENE = 'gene_id "g1"; transcript_id "t1"; gene_name "g1"; gene_type "protein_coding";'
ANNOTATION = (
    f"chr1\tsim\texon\t101\t400\t.\t+\t.\t{GENE}\nchr1\tsim\texon\t701\t1000\t.\t+\t.\t{GENE}\n"
)
#: The stretches every copy shares, in their order.
STRETCHES = [stretch for _, stretch in CONSERVED.values()]


def _spacer(rng, n):
    return bytes(rng.choice(np.frombuffer(b"ACGT", np.uint8), n))


def _mutated(rng, sequence, rate):
    """The sequence at the given rate of substitutions, sparing the stretches every copy shares."""
    out = np.frombuffer(sequence, np.uint8).copy()
    change = rng.random(out.size) < rate
    for stretch in STRETCHES:
        at = sequence.find(stretch)
        if at >= 0:
            change[at : at + len(stretch)] = False
    turn = {ord("A"): ord("G"), ord("G"): ord("A"), ord("C"): ord("T"), ord("T"): ord("C")}
    out[change] = [turn[b] for b in out[change]]
    return out.tobytes()


def _write(fasta, chroms):
    with open(fasta, "w") as out:
        for name, sequence in chroms.items():
            text = sequence.decode()
            # soft-masked bases are the same bases
            text = text[:6000].lower() + text[6000:]
            rows = "\n".join(text[i : i + 70] for i in range(0, len(text), 70))
            out.write(f">{name}\n{rows}\n")
    pysam.faidx(str(fasta))
    return fasta


def _annotation(path, text=ANNOTATION):
    path.write_text(text)
    return path


def _build(fasta, gtf, out, **kwargs):
    TranscriptIndex.build(fasta, gtf, out, write_tsv=False, **kwargs)
    return out


def _found(sequence, unit):
    """The copies in a sequence and the pieces of each, as a genome's are read."""
    return dict(_lined_up(sequence, find_copies("u", sequence, unit), load_units()))


def _of(genes, rna):
    """Where the genes of one RNA lie; ``None`` is the opposite strand's."""
    return sorted((g.ref, g.start, g.end) for g in genes if g.rna == rna)


def _part(source, target, keep):
    """The annotation without those of the tool's genes whose name ``keep`` rejects."""
    target.write_text(
        "".join(
            line
            for line in source.read_text().splitlines(True)
            if "\tRigel\t" not in line or keep(re.search(r'gene_name "([^"]+)"', line)[1])
        )
    )
    return target


def _warnings(caplog):
    return [r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING]


@pytest.fixture(scope="module")
def human():
    return next(u for u in load_units() if u.name.startswith("KY962518"))


@pytest.fixture(scope="module")
def genome(tmp_path_factory, human):
    """Two references: chr1 holds a whole copy on the plus strand and one on the minus strand, chr2 a copy that a run of
    unknown bases cuts short and one that its end does. Returns the files and where each copy lies."""
    rng = np.random.default_rng(5)
    unit = human.sequence
    near = _mutated(rng, unit, 0.01)
    copies, chroms = {}, {}
    parts, at = [_spacer(rng, 5000)], 5000
    for name, sequence, strand in (("whole", near, "+"), ("minus", reverse_complement(unit), "-")):
        copies[name] = ("chr1", at, at + len(sequence), strand)
        parts += [sequence, _spacer(rng, 4000)]
        at += len(sequence) + 4000
    chroms["chr1"] = b"".join(parts)
    gapped = unit[:9000] + b"N" * 500
    cut = 3000 + len(gapped) + 2000
    copies["gap"] = ("chr2", 3000, 12000, "+")
    copies["cut"] = ("chr2", cut, cut + 10000, "+")
    chroms["chr2"] = _spacer(rng, 3000) + gapped + _spacer(rng, 2000) + unit[:10000]
    # the two cut short hold 18S, and no stretch of 28S
    assert [unit.find(s) + len(s) <= 9000 for s in STRETCHES] == [True, True, False, False]
    work = tmp_path_factory.mktemp("rrna")
    return _write(work / "genome.fa", chroms), _annotation(work / "genes.gtf"), copies


@pytest.fixture(scope="module")
def filled(genome, tmp_path_factory):
    """That annotation with all the genes the command adds, and the genes."""
    out = tmp_path_factory.mktemp("filled") / "with.gtf"
    return out, annotate(*genome[:2], out)


@pytest.fixture(scope="module")
def two(tmp_path_factory, human):
    """Two whole copies far apart on one reference: the files, the annotation with all their genes, and where they start."""
    rng = np.random.default_rng(3)
    at = 4000, 4000 + len(human.sequence) + 30000
    apart = _spacer(rng, 30000)
    chrom = _spacer(rng, 4000) + human.sequence + apart + human.sequence + _spacer(rng, 4000)
    work = tmp_path_factory.mktemp("two")
    fasta, gtf = _write(work / "genome.fa", {"chr1": chrom}), _annotation(work / "genes.gtf")
    full = work / "full.gtf"
    annotate(fasta, gtf, full)
    return fasta, gtf, full, at


@pytest.fixture(scope="module")
def far(human):
    """A species far from human with a short unit, as yeast, worm and fly are: human's RNAs changed at one base in ten,
    the large one without the pieces only human has, between short spacers of its own. The sequence, and where each RNA
    lies in it."""
    rng = np.random.default_rng(11)
    first, last = human.parts["28S"]
    large = human.sequence[first:last]
    rnas = {
        "18S": human.sequence[slice(*human.parts["18S"])],
        "5.8S": human.sequence[slice(*human.parts["5.8S"])],
        "28S": large[:700] + large[1300:2000] + large[2700:3200] + large[3500:],
    }
    out, parts = _spacer(rng, 700), {}
    for (name, rna), after in zip(rnas.items(), (360, 230, 200)):
        parts[name] = (len(out), len(out) + len(rna))
        out += _mutated(rng, rna, 0.1) + _spacer(rng, after)
    return out, parts


def _own(path, far, form="{}={}-{}", large="28S"):
    """The far species' unit, its header as a user may write it."""
    sequence, parts = far
    names = {"28S": large}
    places = " ".join(form.format(names.get(r, r), a + 1, b) for r, (a, b) in parts.items())
    path.write_text(f">own {places} a species far away\n{sequence.decode()}\n")
    return path


# ---- finding the copies ----


def test_every_unit_carried_holds_each_shared_stretch_once_on_its_sense_strand():
    for unit in load_units():
        sites = find_sites(unit.name, unit.sequence)
        assert [s.name for s in sites] == list(CONSERVED), "the stretches are named in their order"
        for site in sites:
            assert site.strand == Strand.POS
            first, last = unit.parts[site.rna]
            assert first <= site.start and site.end <= last, (
                f"{unit.name}: {site.name} lies outside the RNA it is named for"
            )


def test_the_sites_of_a_strand_mirror_the_other(human):
    forward = find_sites("u", human.sequence)
    backward = find_sites("u", reverse_complement(human.sequence))
    size = len(human.sequence)
    assert {(size - s.end, size - s.start, s.name) for s in backward} == {
        (s.start, s.end, s.name) for s in forward
    }
    assert all(s.strand == Strand.NEG for s in backward)


def test_a_copy_ends_where_a_stretch_is_out_of_turn_at_a_gap_and_out_of_reach(human):
    a, b, c, d = STRETCHES
    for row, copies in (
        ((a, b, c, d), 1),
        ((a, b, c, d, a, b, c, d), 2),
        # the second has lost its first two stretches, or the first its last two
        ((a, b, c, d, c, d), 2),
        ((a, b, a, b, c, d), 2),
        # pieces that hold one stretch each, and the same one
        ((d, d), 2),
        ((a, b, c, d, d), 2),
        ((a, b, b"N" * human.seed, c, d), 2),
        ((a, b, b"A" * human.reach, c, d), 2),
    ):
        sequence = b"T".join(row)
        for s in (sequence, reverse_complement(sequence)):
            found = find_copies("u", s, human)
            assert len(found) == copies
            assert sorted(x for copy in found for x in copy.sites) == find_sites("u", s)


@pytest.mark.parametrize("back", [False, True])
@pytest.mark.parametrize("lost", [False, True])
def test_copies_in_a_row_keep_to_themselves(tmp_path, far, back, lost):
    """Yeast, worm, fly and plants hold their copies in a row, shorter than twice a unit apart. Where the copy next door is
    the closer to the unit, a copy must not be lined up with it, also if that one has lost its first stretch."""
    unit, parts = far
    rng = np.random.default_rng(2)
    row = unit + _spacer(rng, 1500)
    out, starts = _spacer(rng, 3000), []
    for i, rate in enumerate((0.02, 0.0005, 0.01, 0, 0.005)):
        starts.append(len(out))
        copy = _mutated(rng, row, rate)
        if lost and i == 1:
            copy = copy.replace(STRETCHES[0], b"T" + STRETCHES[0][1:])
        out += copy
    out += _spacer(rng, 3000)
    size = len(out)
    fasta = _write(tmp_path / "g.fa", {"chr1": reverse_complement(out) if back else out})
    genes = annotate(
        fasta,
        _annotation(tmp_path / "a.gtf"),
        tmp_path / "b.gtf",
        units=_own(tmp_path / "own.fa", far),
    )
    assert len(genes) == 5 * len(starts)
    for rna, (first, last) in {"45S": (0, len(unit)), None: (0, len(unit)), **parts}.items():
        truth = sorted(
            (size - at - last, size - at - first) if back else (at + first, at + last)
            for at in starts
        )
        found = [(start, end) for _, start, end in _of(genes, rna)]
        # an end is read to the last base that agrees, so a change at the very end leaves it out
        assert np.abs(np.array(found) - np.array(truth)).max() <= 5, rna


def test_copies_are_numbered_in_the_order_of_the_genome_whatever_their_strand(human, tmp_path):
    rng = np.random.default_rng(4)
    ends = _spacer(rng, 1000), _spacer(rng, 4000), _spacer(rng, 1000)
    chrom = ends[0] + reverse_complement(human.sequence) + ends[1] + human.sequence + ends[2]
    fasta = _write(tmp_path / "g.fa", {"chr1": chrom})
    genes = annotate(fasta, _annotation(tmp_path / "a.gtf"), tmp_path / "b.gtf")
    assert [(g.copy, g.strand) for g in genes if g.rna == "18S"] == [
        (1, Strand.NEG),
        (2, Strand.POS),
    ]


@pytest.mark.parametrize("lost", [100, 600])
def test_an_rna_whose_first_bases_are_gone_starts_where_the_rest_of_it_does(human, lost):
    """A copy lacks the last bases of the spacer before 28S and the first ``lost`` bases of 28S. The gene for the rest of
    28S starts at the deletion, and does not reach into the spacer before it."""
    rng = np.random.default_rng(4)
    unit, (first, last) = human.sequence, human.parts["28S"]
    sequence = _spacer(rng, 2000) + unit[: first - 50] + unit[first + lost :] + _spacer(rng, 2000)
    for back, here in ((False, sequence), (True, reverse_complement(sequence))):
        (gene,) = (
            g
            for g in missing_genes(_found(here, human), Exons([]), sense_only=True)
            if g.rna == "28S"
        )
        start = len(here) - gene.end if back else gene.start
        assert abs(start - (2000 + first - 50)) <= 5
        assert abs(gene.end - gene.start - (last - first - lost)) <= 5


def test_a_copy_with_an_insertion_keeps_each_gene_in_order(human):
    """Elements that insert into the 28S gene of many insects lengthen a copy by thousands of bases. Every gene of it
    must start before it ends, and hold only its own part."""
    rng = np.random.default_rng(3)
    unit = human.sequence
    first, last = human.parts["28S"]
    at = (first + last) // 2
    for extra in (300, 1200):
        sequence = (
            _spacer(rng, 2000) + unit[:at] + _spacer(rng, extra) + unit[at:] + _spacer(rng, 2000)
        )
        for here in (sequence, reverse_complement(sequence)):
            found = _found(here, human)
            assert len(found) == 1
            genes = missing_genes(found, Exons([]), sense_only=True)
            sizes = {g.rna: g.end - g.start for g in genes}
            assert sizes == {
                "45S": len(unit) + extra,
                "18S": 1869,
                "5.8S": 157,
                "28S": last - first + extra,
            }


# ---- the genes ----


def test_the_genes_make_the_index_build_and_say_where_each_copy_lies(genome, filled, tmp_path):
    fasta, _, copies = genome
    out, genes = filled
    for rna, strands in (("45S", {"+": "+", "-": "-"}), (None, {"+": "-", "-": "+"})):
        for name, (ref, start, end, strand) in copies.items():
            found = [
                g
                for g in genes
                if (g.rna, g.ref, g.strand.to_str()) == (rna, ref, strands[strand])
                and abs(g.start - start) <= 5
                and abs(g.end - end) <= 5
            ]
            assert len(found) == 1, f"the {name} copy, {ref}:{start}-{end}, has {found}"
    # 18S lies whole in every copy, 28S is cut off in two
    assert [end - start for _, start, end in _of(genes, "18S")] == [1869] * 4
    assert sorted(end - start for _, start, end in _of(genes, "28S"))[2:] == [5051, 5051]
    index = TranscriptIndex.load(_build(fasta, out, tmp_path / "index"))
    assert index.manifest["ribosomal"] == {
        "copies": 4,
        "unmodelled": [],
        "without_own_genes": 0,
        "without_whole_unit": 0,
        "without_other_strand": 0,
    }
    names = set(index.t_df.g_name)
    assert {g.name for g in genes} <= names and "g1" in names
    assert set(index.t_df[index.t_df.g_name.isin([g.name for g in genes])].g_type) == {"rRNA"}


@pytest.mark.parametrize("kind", ["whole", "two pieces", "stray stretch"])
def test_whatever_genes_are_there_no_base_of_a_copy_is_left_without_one(human, kind):
    """Of a copy's genes the annotation may hold any. What it holds is not added again, no two genes are the same exon, which
    an index refuses, and with what is added every base of the copy lies in a gene on both strands. The same holds where two
    pieces are found as one copy, because the first differs in the second stretch of the 18S and the other lacks the first,
    and where a stretch of the 28S lies outside the 28S."""
    rng = np.random.default_rng(6)
    unit, (first, last), large = human.sequence, human.parts["18S"], human.parts["28S"][0]
    differs = unit.replace(STRETCHES[1], STRETCHES[1][::-1])[first : large + 2800]
    piece = unit[unit.find(STRETCHES[1]) - 200 : last]
    stray = unit[first:last] + _spacer(rng, 300) + STRETCHES[3] + _spacer(rng, 800)
    sequence, rnas = {
        "whole": (unit, ["45S", "18S", "5.8S", "28S", None]),
        "two pieces": (differs + _spacer(rng, 500) + piece, ["18S", "5.8S", "28S", None]),
        "stray stretch": (stray + unit[large : large + 3400], ["45S", "18S", "28S", None]),
    }[kind]
    found = _found(_spacer(rng, 2000) + sequence + _spacer(rng, 2000), human)
    everything = missing_genes(found, Exons([]))
    assert [g.rna for g in everything] == rnas
    whole = everything[0].start, everything[0].end
    for n in range(len(everything) + 1):
        for there in itertools.combinations(everything, n):
            exons = Exons((g.ref, g.strand, g.start, g.end) for g in there)
            both = [
                (g.ref, g.strand, g.start, g.end) for g in (*there, *missing_genes(found, exons))
            ]
            assert len(set(both)) == len(both), [g.name for g in there]
            both = Exons(both)
            for strand in (Strand.POS, Strand.NEG):
                assert both.hold("u", strand, *whole), [g.name for g in there]
            assert missing_genes(found, both) == []


def test_an_exon_over_a_part_of_an_rna_is_not_its_gene(human):
    """An RNA has a gene where exons hold the middle of it and each of its conserved stretches. An exon that ends before one
    of these does not count, and one that is a little shorter than the RNA does. The opposite strand has a gene where one
    exon runs from the first stretch to the last and the RNAs and spacers beyond them lie in exons too. The same holds for
    a copy on the minus strand."""
    rng = np.random.default_rng(14)
    unit, size = human.sequence, len(human.sequence)
    (first, last), others = human.parts["28S"], [human.parts["18S"], human.parts["5.8S"]]
    near, far = (unit.find(stretch) for stretch in STRETCHES[2:])
    cut = first + 2800
    found = {}
    for length, strand in itertools.product((size, cut), (Strand.POS, Strand.NEG)):
        sequence = _spacer(rng, 2000) + unit[:length] + _spacer(rng, 2000)
        turned = strand == Strand.NEG
        found[length, strand] = _found(reverse_complement(sequence) if turned else sequence, human)
    for length, own, opposite, missing in (
        (size, [*others, (first + 100, last - 100)], [(0, size)], ["45S"]),
        (size, [*others, (first, far)], [(0, size)], ["45S", "28S"]),
        (size, [*others, (near, last)], [(0, size)], ["45S", "28S"]),
        (size, [(0, size)], [(others[0][0], last)], [None]),
        (size, [(0, size)], [(0, first), (first, size)], [None]),
        (cut, [(0, cut)], [(0, first)], [None]),
        (cut, [(0, cut)], [(0, cut)], []),
    ):
        for strand in (Strand.POS, Strand.NEG):
            exons = Exons(
                ("u", on, 2000 + a, 2000 + b)
                if strand == Strand.POS
                else ("u", on, 2000 + length - b, 2000 + length - a)
                for on, spans in ((strand, own), (OPPOSITE[strand], opposite))
                for a, b in spans
            )
            genes = missing_genes(found[length, strand], exons)
            assert [g.rna for g in genes] == missing, (own, opposite, strand)


def test_a_piece_of_an_rna_whose_stretches_are_gone_gets_its_gene(human):
    """GRCh38 holds a copy that ends inside the 28S, before its first stretch. With its 18S annotated, no stretch of it
    lacks a gene, and the 28S must not be passed over."""
    rng = np.random.default_rng(7)
    first, _ = human.parts["28S"]
    sequence = _spacer(rng, 2000) + human.sequence[: first + 2800] + _spacer(rng, 2000)
    found = _found(sequence, human)
    assert [{site.rna for site in copy.sites} for copy in found] == [{"18S"}]
    a, b = human.parts["18S"]
    there = Exons([("u", Strand.POS, 2000 + a, 2000 + b)])
    added = {g.rna: g.end - g.start for g in missing_genes(found, there)}
    # a base or two past the cut may agree by chance
    assert abs(added["28S"] - 2800) <= 5 and abs(added["45S"] - first - 2800) <= 5
    assert "18S" not in added


def test_what_the_annotation_holds_is_not_added_again(genome, filled, tmp_path):
    again = tmp_path / "again.gtf"
    assert annotate(genome[0], filled[0], again) == []
    assert again.read_text() == filled[0].read_text()


def test_the_rnas_alone_leave_the_spacers_and_the_other_strand(two, tmp_path):
    """RefSeq holds 18S, 5.8S and 28S and no more. Every stretch the copies share has its gene, and half of the RNA has
    none."""
    fasta, _, full, starts = two
    part = _part(full, tmp_path / "part.gtf", lambda n: n[:3] in ("18S", "28S", "5.8"))
    genes = annotate(fasta, part, tmp_path / "with.gtf")
    assert len(genes) == 4
    for rna in ("45S", None):
        assert [start for _, start, _ in _of(genes, rna)] == list(starts)


def test_an_rna_annotated_on_both_sides_of_an_insertion_has_its_gene(human, tmp_path):
    """The fly's annotation holds a 28S with a mobile element in it as two exons, which cover every base of the RNA. The RNA
    has its gene then, whether the element lies in the middle of the 28S or between its conserved stretches, and whether it
    is shorter or longer than the rest of the copy. No exon runs through it, so the gene of the whole unit is added."""
    rng = np.random.default_rng(13)
    unit, (first, last) = human.sequence, human.parts["28S"]
    chroms, lines = {}, []
    for at in ((first + last) // 2, unit.find(STRETCHES[3]) - 100):
        for extra in (300, 6000):
            ref = f"chr{len(chroms) + 1}"
            element = _spacer(rng, extra)
            chroms[ref] = _spacer(rng, 2000) + unit[:at] + element + unit[at:] + _spacer(rng, 2000)
            for rna, *exons in (
                ("18S", human.parts["18S"]),
                ("5.8S", human.parts["5.8S"]),
                ("28S", (first, at), (at + extra, last + extra)),
            ):
                named = f'gene_id "{rna}{ref}"; transcript_id "{rna}{ref}"; gene_type "rRNA";'
                for a, b in exons:
                    lines.append(f"{ref}\tuser\texon\t{a + 2001}\t{b + 2000}\t.\t+\t.\t{named}\n")
    fasta = _write(tmp_path / "g.fa", chroms)
    given = _annotation(tmp_path / "a.gtf", "".join(lines))
    genes = annotate(fasta, given, tmp_path / "with.gtf")
    assert [g.rna for g in genes] == ["45S", None] * 4
    _build(fasta, given, tmp_path / "index")


def test_genes_end_to_end_are_no_gene_of_the_whole_unit(human):
    """Yeast's annotation holds a gene for each RNA and each spacer. No base is without one, yet a fragment across the
    end of any fits none."""
    rng = np.random.default_rng(6)
    found = _found(_spacer(rng, 2000) + human.sequence + _spacer(rng, 2000), human)
    ends = [0, *(x for part in human.parts.values() for x in part), len(human.sequence)]
    there = [("u", Strand.POS, 2000 + a, 2000 + b) for a, b in itertools.pairwise(ends)]
    genes = missing_genes(found, Exons(there))
    assert [g.rna for g in genes] == ["45S", None]


def test_the_gene_on_the_opposite_strand_is_added_only_where_none_is(two, tmp_path):
    fasta, _, full, _ = two
    part = _part(full, tmp_path / "part.gtf", lambda n: n.startswith("18S") or "antisense" in n)
    genes = annotate(fasta, part, tmp_path / "with.gtf")
    assert {g.rna for g in genes} == {"45S", "5.8S", "28S"}


def test_the_sense_strand_alone(genome, tmp_path):
    fasta, gtf, _ = genome
    genes = annotate(fasta, gtf, tmp_path / "sense.gtf", sense_only=True)
    assert genes and None not in {g.rna for g in genes}


# ---- their names ----


@pytest.mark.parametrize("gone", [1, 2, 3, 4])
def test_a_copy_put_back_has_its_own_names_again(genome, filled, tmp_path, gone):
    """A copy's number is its place in the genome, whichever copies the annotation holds. Two copies under one name would
    become one gene with an intron between them."""
    full, genes = filled
    part = _part(full, tmp_path / "part.gtf", lambda n: f"rRNA-{gone}" not in n)
    out = tmp_path / "with.gtf"
    assert {g.copy for g in annotate(genome[0], part, out)} == {gone}
    assert sorted(out.read_text().splitlines()) == sorted(full.read_text().splitlines())
    table = TranscriptIndex.load(_build(genome[0], out, tmp_path / "index")).t_df
    ribosomal = table[table.g_type == "rRNA"]
    assert len(ribosomal) == len(genes) and ribosomal.is_single_exon.all()


def test_a_name_the_annotation_holds_is_never_given_again(two, tmp_path):
    """The annotation's genes of these names lie on the wrong strand: the right ones need names of their own."""
    fasta, _, full, _ = two
    part = _part(full, tmp_path / "part.gtf", lambda n: "antisense" not in n)
    wrong = _annotation(
        tmp_path / "wrong.gtf",
        "".join(
            line.replace("\t+\t", "\t-\t") if "\tRigel\t" in line else line
            for line in part.read_text().splitlines(True)
        ),
    )
    out = tmp_path / "with.gtf"
    assert {g.copy for g in annotate(fasta, wrong, out)} == {3, 4}
    for key in ("gene_id", "gene_name", "transcript_id", "transcript_name"):
        given = re.findall(rf'\ttranscript\t.*\b{key} "([^"]+)"', out.read_text())
        assert len(given) == len(set(given)) == 16, key
    _build(fasta, out, tmp_path / "index")


# ---- the command's messages ----


def _done(caplog):
    return next(r.getMessage() for r in caplog.records if r.getMessage().startswith("[DONE]"))


def test_the_last_line_tells_added_from_nothing_missing_and_from_no_repeat(two, tmp_path, caplog):
    fasta, gtf, full, _ = two
    plain = _write(tmp_path / "plain.fa", {"chr1": _spacer(np.random.default_rng(1), 5000)})
    part = _part(full, tmp_path / "part.gtf", lambda n: "rRNA-2" not in n)
    for i, (given, words) in enumerate(
        (
            ((fasta, gtf), "Added 10 genes at 2 of 2 copies"),
            ((fasta, part), "Added 5 genes at 1 of 2 copies"),
            ((fasta, full), "already has every gene of 2 copies"),
            ((plain, gtf), "No copy of the ribosomal RNA repeat was found"),
        )
    ):
        caplog.clear()
        with caplog.at_level(logging.INFO):
            annotate(*given, tmp_path / f"out_{i}.gtf")
        assert words in _done(caplog)
    # the opposite strand's genes were not asked for, and are not there
    sense = _part(full, tmp_path / "sense.gtf", lambda n: "antisense" not in n)
    caplog.clear()
    with caplog.at_level(logging.INFO):
        assert annotate(fasta, sense, tmp_path / "out_sense.gtf", sense_only=True) == []
    assert "already has every sense gene of 2 copies" in _done(caplog)


def test_whole_copies_give_no_warning_whatever_is_added(two, tmp_path, caplog):
    fasta, _, full, _ = two
    part = _part(full, tmp_path / "part.gtf", lambda n: n.startswith("18S"))
    with caplog.at_level(logging.INFO):
        assert annotate(fasta, part, tmp_path / "with.gtf")
    assert _warnings(caplog) == []


def test_a_genome_of_pieces_is_distinguished_from_a_far_species(human, far, tmp_path, caplog):
    rng = np.random.default_rng(8)
    gtf = _annotation(tmp_path / "a.gtf")
    a, b = _spacer(rng, 3000), _spacer(rng, 3000)
    at = human.sequence.find(STRETCHES[2])
    message = {}
    for name, held in (
        ("pieces", human.sequence[at - 100 : at + 300]),
        ("none", b""),
        ("far", far[0]),
    ):
        fasta = _write(tmp_path / f"{name}.fa", {"chr1": a + held + b})
        caplog.clear()
        with caplog.at_level(logging.WARNING):
            annotate(fasta, gtf, tmp_path / f"out_{name}.gtf")
        (message[name],) = _warnings(caplog)
    assert "only in pieces" in message["pieces"] and "before aligning" in message["pieces"]
    # the units it names are those the package carries
    assert all(unit.name in message["pieces"] for unit in load_units())
    assert "No copy" in message["none"] and "before aligning" in message["none"]
    assert "--units" in message["far"] and "pieces" not in message["far"]
    # the species' own unit settles it, also one that does not give the positions of its RNAs: that is another matter
    unnamed = tmp_path / "unnamed.fa"
    unnamed.write_text(f">own\n{far[0].decode()}\n")
    for idx_u, (units, warned) in enumerate(((unnamed, 1), (_own(tmp_path / "own.fa", far), 0))):
        caplog.clear()
        with caplog.at_level(logging.WARNING):
            genes = annotate(fasta, gtf, tmp_path / f"out_unit_{idx_u}.gtf", units=units)
        assert _of(genes, "45S") == [("chr1", 3000, 3000 + len(far[0]))]
        assert len(_warnings(caplog)) == warned
        assert all("the position of its 18S or its 5.8S or its 28S" in w for w in _warnings(caplog))
    # and an annotation that has the genes needs no unit
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        assert annotate(fasta, tmp_path / "out_unit_1.gtf", tmp_path / "again.gtf") == []
    assert _warnings(caplog) == []


def test_a_unit_added_to_the_genome_as_one_more_sequence_gets_its_genes(human, tmp_path, caplog):
    """What the command advises for a genome that holds only pieces, as the mouse's does."""
    rng = np.random.default_rng(8)
    at = human.sequence.find(STRETCHES[2])
    piece = _spacer(rng, 3000) + human.sequence[at - 100 : at + 300] + _spacer(rng, 3000)
    fasta = _write(tmp_path / "g.fa", {"chr1": piece, "unit": human.sequence})
    out = tmp_path / "with.gtf"
    with caplog.at_level(logging.WARNING):
        genes = annotate(fasta, _annotation(tmp_path / "a.gtf"), out)
    assert ("unit", 0, len(human.sequence)) in _of(genes, "45S")
    assert not any("pieces" in w for w in _warnings(caplog))
    _build(fasta, out, tmp_path / "index")


def test_a_far_species_copy_is_one_copy(far, tmp_path, caplog):
    """Only the RNAs of it agree with the units Rigel carries, yet what lies between them is ribosomal RNA too."""
    rng = np.random.default_rng(9)
    unit, parts = far
    fasta = _write(tmp_path / "g.fa", {"chr1": _spacer(rng, 3000) + unit + _spacer(rng, 3000)})
    with caplog.at_level(logging.INFO):
        genes = annotate(fasta, _annotation(tmp_path / "a.gtf"), tmp_path / "out.gtf")
    ((_, start, end),) = _of(genes, "45S")
    assert start <= 3000 + parts["18S"][0] + 20 and end >= 3000 + parts["28S"][1] - 20
    assert _of(genes, None) == [("chr1", start, end)]
    assert "at 1 of 1 copy" in _done(caplog)


def test_a_gene_on_the_wrong_strand_is_named_and_the_right_one_added(two, tmp_path, caplog):
    fasta, _, full, starts = two
    wrong = 'gene_id "x{0}"; transcript_id "x{0}"; gene_name "x{0}"; gene_type "rRNA";'
    given = _annotation(
        tmp_path / "wrong.gtf",
        ANNOTATION
        + "".join(
            f"chr1\tuser\texon\t{at + 1}\t{at + 13332}\t.\t-\t.\t{wrong.format(at)}\n"
            for at in starts
        ),
    )
    with pytest.raises(
        ValueError, match="At 2 of these it has an exon on the opposite strand only"
    ):
        _build(fasta, given, tmp_path / "index")
    # an exon that covers only a part of the first copy there is not taken for its gene
    part = _annotation(tmp_path / "part.gtf", given.read_text().replace("\t17332\t", "\t9000\t"))
    with pytest.raises(ValueError, match="At 1 of these it has an exon on the opposite strand"):
        _build(fasta, part, tmp_path / "index")
    out = tmp_path / "with.gtf"
    with caplog.at_level(logging.WARNING):
        genes = annotate(fasta, given, out)
    (message,) = _warnings(caplog)
    assert "At 2 copies" in message and "its strand is wrong" in message
    # the user's gene covers the opposite strand: a second one there would be its duplicate, which the index refuses
    assert {g.rna for g in genes} == {"45S", "18S", "5.8S", "28S"}
    _build(fasta, out, tmp_path / "index")
    # the gene the command itself puts there is no wrong one
    caplog.clear()
    part = _part(full, tmp_path / "part.gtf", lambda n: n.startswith("18S") or "antisense" in n)
    with caplog.at_level(logging.WARNING):
        annotate(fasta, part, tmp_path / "with_part.gtf")
    assert _warnings(caplog) == []


# ---- what is refused, and when ----


def test_an_annotation_that_is_not_the_genomes_is_refused(two, tmp_path):
    fasta = two[0]
    out = tmp_path / "out.gtf"
    gff = "chr1\tsim\texon\t101\t400\t.\t+\t.\tID=e1;Parent=transcript:t1;transcript_id=t1\n"
    for name, text, words in (
        ("named otherwise", ANNOTATION.replace("chr1", "1"), "names its sequences 1, the genome"),
        ("empty", "", "empty"),
        ("a genome", fasta.read_text(), "empty, or not a GTF"),
        ("GFF3", f"##gff-version 3\n{gff}", "GFF3"),
    ):
        given = _annotation(tmp_path / f"{name}.gtf", text)
        with pytest.raises(ValueError, match=re.escape(words)):
            annotate(fasta, given, out)
        with pytest.raises(ValueError, match=re.escape(words)):
            _build(fasta, given, tmp_path / "index")
    assert not out.exists()


def test_a_reference_with_the_repeat_and_no_exon_is_named(human, tmp_path, caplog):
    rng = np.random.default_rng(6)
    held = _spacer(rng, 2000) + human.sequence + _spacer(rng, 2000)
    fasta = _write(tmp_path / "g.fa", {"chr1": _spacer(rng, 2000), "scaffold_7": held})
    with caplog.at_level(logging.WARNING):
        annotate(fasta, _annotation(tmp_path / "a.gtf"), tmp_path / "out.gtf")
    (message,) = _warnings(caplog)
    assert "no exon on scaffold_7" in message


def test_what_cannot_be_written_or_read_is_refused_before_the_genome_is_searched(
    two, tmp_path, caplog
):
    gtf = two[1]
    genome = _write(tmp_path / "g.fa", {"chr1": b"ACGT" * 20})
    # its index is written when it is first read
    new = tmp_path / "new.fa"
    new.write_bytes(genome.read_bytes())
    link = tmp_path / "link.gtf"
    link.symlink_to(tmp_path / "elsewhere.gtf")
    packed = tmp_path / "genome.fa.gz"
    packed.write_bytes(gzip.compress(genome.read_bytes()))
    good = tmp_path / "out.gtf"
    for fa, output, words in (
        (genome, tmp_path / "none" / "out.gtf", "folder does not exist"),
        (genome, tmp_path, "is a folder"),
        (genome, link, "is a link"),
        (genome, gtf, "would replace the input"),
        (genome, genome, "would replace the input"),
        (genome, tmp_path / "g.fa.fai", "would replace the input"),
        (new, tmp_path / "new.fa.fai", "would replace the input"),
        (packed, tmp_path / "genome.fa.gz.gzi", "would replace the input"),
        (packed, good, "plain gzip"),
    ):
        with caplog.at_level(logging.INFO), pytest.raises((ValueError, OSError), match=words):
            annotate(fa, gtf, output)
    assert "Looking for" not in caplog.text and not good.exists()
    with pytest.raises(ValueError, match="plain gzip") as refusal:
        _build(packed, gtf, tmp_path / "index")
    # the command it names must not write over the genome it reads
    assert str(refusal.value).split("> ")[-1] != packed.name


def test_a_broken_download_is_named(two, tmp_path):
    """An annotation cut short unpacks up to where it breaks off, and would lack the genes behind that."""
    fasta, _, full, _ = two
    whole = gzip.compress(full.read_bytes())
    given = tmp_path / "cut.gtf.gz"
    given.write_bytes(whole[: len(whole) - 20])
    for run in (
        lambda: annotate(fasta, given, tmp_path / "out.gtf"),
        lambda: _build(fasta, given, tmp_path / "index"),
    ):
        with pytest.raises(ValueError, match="cut.gtf.gz is cut short"):
            run()
    assert not (tmp_path / "out.gtf").exists()


def test_a_genome_without_an_index_in_a_folder_that_cannot_be_written(two, tmp_path, monkeypatch):
    gtf = two[1]
    fasta = tmp_path / "g.fa"
    fasta.write_text(">chr1\nACGT\n")

    def refuse(*args):
        raise OSError("error when opening file")

    monkeypatch.setattr(pysam, "FastaFile", refuse)
    with pytest.raises(ValueError, match="cannot be read as a FASTA"):
        annotate(fasta, gtf, tmp_path / "out.gtf")
    monkeypatch.setattr("rigel.rrna.os.access", lambda path, mode: path != tmp_path or mode != 2)
    with pytest.raises(ValueError, match="has no index, g.fa.fai, and none can be written"):
        annotate(fasta, gtf, tmp_path / "sub.gtf")
    # where the second index of a packed genome alone is missing, the library ends the program: it must not be asked
    packed = tmp_path / "g.fa.gz"
    pysam.tabix_compress(str(fasta), str(packed))
    (tmp_path / "g.fa.gz.fai").write_text("chr1\t4\t6\t4\t5\n")
    monkeypatch.setattr(pysam, "FastaFile", lambda path: pytest.fail("it was asked"))
    with pytest.raises(ValueError, match="has no index, g.fa.gz.gzi, and none can be written"):
        annotate(packed, gtf, tmp_path / "sub.gtf")


@pytest.mark.parametrize("packed", [False, True], ids=["plain", "bgzip"])
def test_an_index_made_before_the_genome_was_changed_is_refused(human, tmp_path, packed):
    """By it a sequence is looked up where another lies, and the ribosomal genes would be put there, though every name and
    length may be right. A new one settles it."""
    rng = np.random.default_rng(5)
    unit, other = human.sequence.decode(), _spacer(rng, len(human.sequence)).decode()
    plain, gtf, out = tmp_path / "g.fa", _annotation(tmp_path / "a.gtf"), tmp_path / "out.gtf"
    genome = tmp_path / "g.fa.gz" if packed else plain

    def write(*records, width=60):
        lines = (
            line
            for name, sequence in records
            for line in (f">{name}", *itertools.batched(sequence, width))
        )
        plain.write_text("".join(f"{''.join(line)}\n" for line in lines))
        if packed:
            pysam.tabix_compress(str(plain), str(genome), force=True)

    first, second = ("chr1", other), ("unit", unit)
    write(first, second)
    pysam.faidx(str(genome))
    for changed, width in (
        ((second, first), 60),
        ((first, second, ("more", unit[:3000])), 60),
        ((("chr1 with a description", other), second), 60),
        ((first, second), 61),
        ((first, ("unit", unit[:-300])), 60),
    ):
        write(*changed, width=width)
        for run in (
            lambda: annotate(genome, gtf, out),
            lambda: _build(genome, gtf, tmp_path / "index", allow_missing_rrna=True),
        ):
            with pytest.raises(ValueError, match="Make it anew with 'samtools faidx"):
                run()
    write(second, first)
    pysam.faidx(str(genome))
    assert {gene.ref for gene in annotate(genome, gtf, out)} == {"unit"}
    _build(genome, out, tmp_path / "index")
    if packed:
        # other bases in the same lines, which take another number of bytes: the first index fits still, and the second,
        # of where the packed blocks begin, does not
        write(("chr1", other * 20), second)
        pysam.faidx(str(genome))
        write(("chr1", "A" * len(other * 20)), second)
        with pytest.raises(ValueError, match="Make it anew with 'samtools faidx"):
            annotate(genome, gtf, tmp_path / "out2.gtf")
    else:
        # nor does samtools make a new one where the lines of a sequence differ in length
        genome.write_text(">chr1\nACG\nACGT\nACG\n")
        with pytest.raises(ValueError, match="cannot be read as a FASTA"):
            annotate(genome, gtf, tmp_path / "out2.gtf")


def test_a_genome_is_read_in_every_form_that_samtools_indexes(two, tmp_path):
    """People add sequences by hand: with a blank after the ``>`` or at a line's end, without a base, under a name that is
    there already, or with the line ends of Windows."""
    fasta, gtf, full, _ = two
    odd, out = tmp_path / "odd.fa", tmp_path / "with.gtf"
    added = "> spike by hand\nACGTACGT \n>none\n>spike\nAC\n>last\nACGT"
    odd.write_text((fasta.read_text() + added).replace("\n", "\r\n"), newline="")
    pysam.faidx(str(odd))
    annotate(odd, gtf, out)
    assert out.read_text() == full.read_text()
    lengths = TranscriptIndex.load(_build(odd, out, tmp_path / "index")).ref_lengths
    assert list(lengths) == ["chr1", "spike", "last"] and lengths["spike"] == 8


# ---- the species' own unit ----


def test_the_header_is_read_as_people_write_it(far, tmp_path):
    for form, large in (
        ("{}={}-{}", "28S"),
        ("{}={}..{}", "25S"),
        ("{}:{}-{}", "26s"),
        ("{}=<{}..>{},", "28S"),
    ):
        own = load_units(_own(tmp_path / "own.fa", far, form, large))[0]
        assert own.name == "own" and own.parts == far[1]


def test_an_rna_the_header_gives_no_place_for_is_told_of(far, tmp_path, caplog):
    """A name the tool does not know, a blank within a place, or no name before the first: that RNA gets no gene, and the
    others' places must not mask it."""
    sequence, parts = far
    at = {rna: f"{a + 1}-{b}" for rna, (a, b) in parts.items()}
    own = tmp_path / "own.fa"
    for header, lost in (
        (f"own 18S={at['18S']} 5.8S={at['5.8S']} 28S={at['28S']}", None),
        (f"own 18S={at['18S']} 5.8S={at['5.8S']} LSU={at['28S']}", "28S"),
        (f"own 18S = {at['18S']} 5.8S={at['5.8S']} 28S={at['28S']}", "18S"),
        (f"18S={at['18S']} 5.8S={at['5.8S']} 28S={at['28S']}", "18S"),
        (f"own 18S={at['18S']} 28S={at['28S']}", "5.8S"),
        (f"own 5.8S={at['5.8S']}", "18S or its 28S"),
    ):
        own.write_text(f">{header}\n{sequence.decode()}\n")
        caplog.clear()
        with caplog.at_level(logging.WARNING):
            load_units(own)
        assert len(_warnings(caplog)) == bool(lost)
        assert all(f"does not give the position of its {lost}" in w for w in _warnings(caplog))
    # an RNA alone needs no place
    own.write_text(f">small\n{sequence[slice(*parts['18S'])].decode()}\n")
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        assert load_units(own)[0].parts == {"18S": (0, parts["18S"][1] - parts["18S"][0])}
    assert _warnings(caplog) == []


def test_a_unit_that_cannot_be_used_is_refused_by_file_and_record(human, far, tmp_path):
    own = tmp_path / "own.fa"
    unit = human.sequence.decode()
    for text, words in (
        (">none\nACGTACGTACGTACGTACGT\n", "record none: it holds none of the four sequences"),
        (f">back\n{reverse_complement(human.sequence).decode()}\n", "and the sense strand"),
        (f">long 18S=1-99999\n{unit}\n", "'18S=1-99999' is no stretch of its 13,332 bases"),
        (f">turned 18S=5526-3658\n{unit}\n", "'18S=5526-3658' is no stretch of its 13,332 bases"),
        (f">twice\n{unit * 2}\n", "it holds more than one unit"),
        (f">letters 18S=a-b\n{unit}\n", "cannot read '18S=a-b'"),
        (f">one 18S=700\n{unit}\n", "cannot read '18S=700'"),
        (f">other 35S=1-6858\n{unit}\n", "cannot read '35S=1-6858'"),
        (
            f">wrong 28S=1-3000\n{unit}\n",
            "'28S=1-3000' cannot be right: bases 11649-11698 are 28S too",
        ),
        (f">\n{unit[:50]}\n", "record without a name"),
        ("no FASTA at all\n", "holds no FASTA record"),
    ):
        own.write_text(text)
        with pytest.raises(ValueError, match=re.escape(words)) as refusal:
            load_units(own)
        assert "own.fa" in str(refusal.value)


def test_a_user_who_gave_the_unit_is_not_told_to_give_it(far, tmp_path, caplog):
    """The one copy of the genome is broken off. The species' own unit is given, and cannot mend that."""
    rng = np.random.default_rng(9)
    unit, parts = far
    held = unit[: parts["28S"][1] - 300]
    fasta = _write(tmp_path / "g.fa", {"chr1": _spacer(rng, 3000) + held})
    gtf, own = _annotation(tmp_path / "a.gtf"), _own(tmp_path / "own.fa", far)
    for i, (units, words) in enumerate(
        ((None, "give this species' own unit"), (own, "is cut short"))
    ):
        caplog.clear()
        with caplog.at_level(logging.WARNING):
            annotate(fasta, gtf, tmp_path / f"out_{i}.gtf", units=units)
        (message,) = _warnings(caplog)
        assert words in message


def test_the_rnas_as_records_of_their_own_make_one_copy(far, tmp_path):
    """Archives hold 18S and 28S apart. Lined up with them, the copy still runs from the one to the other."""
    rng = np.random.default_rng(9)
    unit, parts = far
    fasta = _write(tmp_path / "g.fa", {"chr1": _spacer(rng, 3000) + unit + _spacer(rng, 3000)})
    own = tmp_path / "own.fa"
    own.write_text("".join(f">{r}\n{unit[slice(*parts[r])].decode()}\n" for r in ("18S", "28S")))
    genes = annotate(fasta, _annotation(tmp_path / "a.gtf"), tmp_path / "out.gtf", units=own)
    small, large = [tuple(3000 + x for x in parts[r]) for r in ("18S", "28S")]
    assert _of(genes, "18S") == [("chr1", *small)] and _of(genes, "28S") == [("chr1", *large)]
    assert _of(genes, "45S") == [("chr1", small[0], large[1])]


# ---- the index ----


def test_an_index_of_a_genome_whose_repeat_has_no_gene_is_refused(genome, human, tmp_path):
    fasta, gtf, copies = genome
    with pytest.raises(ValueError, match="rigel rrna --fasta") as refusal:
        _build(fasta, gtf, tmp_path / "index")
    message = str(refusal.value)
    assert "4 copies of the ribosomal RNA repeat" in message and "the RNA of 4 of them" in message
    # from the first base of 18S to the last of 28S, which on the minus strand is the first
    ref, _, end, strand = copies["minus"]
    first, last = human.parts["18S"][0], human.parts["28S"][1]
    assert f"18S, 5.8S and 28S at {ref}:{end - last + 1:,}-{end - first:,} ({strand})" in message
    assert "opposite" not in message
    assert not (tmp_path / "index").exists(), "a refused build must write nothing"


@pytest.mark.parametrize("lost", ["28S-rRNA-3", "28S-rRNA-4", "5.8S-rRNA-1", "18S-rRNA-2"])
def test_an_index_needs_the_gene_of_every_rna_a_copy_holds(genome, filled, tmp_path, lost):
    """The third and the fourth copy are cut off inside the 28S, before the first of the stretches it is found by, and
    5.8S has no such stretch. An index without one of these genes would count that RNA as gDNA, although every stretch in
    the genome has a gene. It requires the genes that the command adds, and the message gives the missing one's place."""
    full, genes = filled
    fasta, number = genome[0], lost[-1]
    # the gene over the whole unit covers each of them
    part = _part(full, tmp_path / "part.gtf", lambda n: n not in (lost, f"45S-rRNA-{number}"))
    gene = next(g for g in genes if g.name == lost)
    where = f"{gene.rna} at {gene.ref}:{gene.start + 1:,}-{gene.end:,} ({gene.strand.to_str()})"
    with pytest.raises(ValueError, match="lacks genes for the RNA of 1 of them") as refusal:
        _build(fasta, part, tmp_path / "index")
    assert f"({where})." in str(refusal.value)
    added = annotate(fasta, part, tmp_path / "with.gtf")
    assert {g.name for g in added} == {lost, f"45S-rRNA-{number}"}
    _build(fasta, tmp_path / "with.gtf", tmp_path / "index")


def test_the_index_looks_before_it_reads_the_whole_annotation(two, tmp_path):
    fasta, _, full, _ = two
    broken = "chr1\tsim\texon\tx\ty\t.\t+\t.\tnothing\n"
    with pytest.raises(ValueError, match="ribosomal RNA repeat"):
        _build(fasta, _annotation(tmp_path / "a.gtf", ANNOTATION + broken), tmp_path / "index")
    with pytest.raises(ValueError, match="Malformed GTF"):
        given = _annotation(tmp_path / "b.gtf", full.read_text() + broken)
        _build(fasta, given, tmp_path / "index")


def test_ribosomal_genes_lost_as_the_annotation_is_read_are_missed(genome, filled, tmp_path):
    """Two copies on two references under one name: a strict build refuses the second's records as malformed, and one that
    skips them must see that its genes are gone, and state what to do, for `rigel rrna` finds nothing missing."""
    fasta = genome[0]
    given = _annotation(tmp_path / "a.gtf", filled[0].read_text().replace("rRNA-3", "rRNA-1"))
    with pytest.raises(ValueError, match="Malformed GTF"):
        _build(fasta, given, tmp_path / "index")
    with pytest.raises(ValueError, match="the RNA of 1 of them") as refusal:
        _build(fasta, given, tmp_path / "index", gtf_parse_mode="warn-skip")
    assert "skipped as malformed" in str(refusal.value)


def test_the_index_and_every_run_say_what_else_the_tool_adds(two, tmp_path, caplog):
    """The genes of the RNAs are enough to build an index. The rest matters to a total RNA library, so its user is
    warned."""
    fasta, _, full, _ = two
    for keep, words in (
        (
            lambda n: n[:3] in ("18S", "28S", "5.8"),
            "2 have no gene over the whole unit, for the precursor with its spacers, and 2 have no gene on the opposite "
            "strand, for the antisense probes",
        ),
        (lambda n: "antisense" not in n, "2 copies of the ribosomal RNA repeat, 2 have no gene on"),
        (lambda n: n != "45S-rRNA-1", "2 copies of the ribosomal RNA repeat, 1 has no gene over"),
        (lambda n: "28S" not in n and "45S" not in n, None),
        (lambda n: True, ""),
    ):
        part = _part(full, tmp_path / "part.gtf", keep)
        if words is None:
            with pytest.raises(ValueError, match="lacks genes for the RNA of 2 of them"):
                _build(fasta, part, tmp_path / "index")
            continue
        for run in (
            lambda: _build(fasta, part, tmp_path / "index"),
            lambda: warn_of_missing_rrna(TranscriptIndex.load(tmp_path / "index")),
        ):
            caplog.clear()
            with caplog.at_level(logging.WARNING):
                run()
            message = _warnings(caplog)
            assert len(message) == bool(words) and all(words in w for w in message)


def test_a_gene_from_18s_to_28s_leaves_the_outer_spacers_without_one(two, human, tmp_path, caplog):
    """It holds every stretch of a copy and runs from the first to the last. The precursor reaches farther on both sides,
    so the command adds the gene of the whole unit, and the index warns that it is missing."""
    fasta, _, full, starts = two
    first, last = human.parts["18S"][0], human.parts["28S"][1]
    given = _part(full, tmp_path / "given.gtf", lambda n: "antisense" in n)
    with open(given, "a") as out:
        for at in starts:
            named = f'gene_id "u{at}"; transcript_id "u{at}"; gene_name "u{at}"; gene_type "rRNA";'
            out.write(f"chr1\tuser\texon\t{at + first + 1}\t{at + last}\t.\t+\t.\t{named}\n")
    with caplog.at_level(logging.WARNING):
        _build(fasta, given, tmp_path / "index")
    (message,) = _warnings(caplog)
    assert "2 have no gene over the whole unit" in message
    assert "no gene on the opposite strand" not in message
    assert "At 2 copies of the ribosomal RNA repeat the annotation has a gene that runs" in message
    assert [g.rna for g in annotate(fasta, given, tmp_path / "with.gtf")] == ["45S", "45S"]


def test_a_gene_that_several_rnas_share_is_told_of_and_left(two, human, tmp_path, caplog):
    """A gene over a whole copy passes for that of each RNA in it, whatever its name. Nothing is missing then and nothing is
    added, but the RNAs are counted for that gene: the command, the index's build and every run on it tell the user. So they
    do where 18S alone has a gene of its own, and where the gene that 18S has ends within 28S."""
    fasta, _, full, (start, _) = two
    given, index = tmp_path / "given.gtf", tmp_path / "index"

    def without(*names):
        return _part(full, given, lambda n: n not in [f"{rna}-rRNA-1" for rna in names]).read_text()

    exon = f"chr1\tuser\texon\t{start + human.parts['18S'][0] + 1}\t{start + human.parts['28S'][1] - 1000}"
    precursor = without("18S", "5.8S", "28S")
    for i, text in enumerate(
        (
            without("5.8S", "28S"),
            without("18S") + f'{exon}\t.\t+\t.\tgene_id "u"; transcript_id "u";\n',
            precursor,
            precursor.replace("45S-rRNA-1", "OTHER"),
        )
    ):
        _annotation(given, text)
        same = tmp_path / f"same_{i}.gtf"
        for run in (
            lambda same=same: annotate(fasta, given, same),
            lambda: _build(fasta, given, index),
            lambda: warn_of_missing_rrna(TranscriptIndex.load(index)),
        ):
            caplog.clear()
            with caplog.at_level(logging.WARNING):
                run()
            (message,) = _warnings(caplog)
            assert "At 1 copy of the ribosomal RNA repeat the annotation has a gene that" in message
        assert same.read_text() == text
    # without that gene, the command gives each RNA its own
    rest = _annotation(
        tmp_path / "rest.gtf", "".join(x for x in text.splitlines(True) if "OTHER" not in x)
    )
    genes = annotate(fasta, rest, tmp_path / "with.gtf")
    assert [g.rna for g in genes] == ["45S", "18S", "5.8S", "28S"]


def test_what_the_command_writes_with_another_species_unit_is_an_index(far, tmp_path, caplog):
    """An index is built without the unit that the command was given. Whatever that was, whole, without the places of its
    RNAs or in pieces, the genes it led to are complete by the units the package carries."""
    rng = np.random.default_rng(9)
    unit, parts = far
    fasta = _write(tmp_path / "g.fa", {"chr1": _spacer(rng, 3000) + unit + _spacer(rng, 3000)})
    gtf = _annotation(tmp_path / "a.gtf")
    records = {
        "whole": _own(tmp_path / "whole.fa", far).read_text(),
        "unnamed": f">own\n{unit.decode()}\n",
        "18S": f">small\n{unit[slice(*parts['18S'])].decode()}\n",
        "28S": f">large\n{unit[slice(*parts['28S'])].decode()}\n",
    }
    for name, text in records.items():
        own = _annotation(tmp_path / f"{name}.fa", text)
        out = tmp_path / f"with_{name}.gtf"
        assert annotate(fasta, gtf, out, units=own)
        caplog.clear()
        with caplog.at_level(logging.WARNING):
            _build(fasta, out, tmp_path / "index")
        # a unit without the places of its RNAs gives them one gene together, which the index tells of
        told = ["a gene that runs from 18S to 28S" in w for w in _warnings(caplog)]
        assert told == ([True] if name == "unnamed" else []), name


def test_one_copy_let_pass_does_not_hide_what_the_others_lack(two, tmp_path, caplog):
    """Yeast's annotation lacks the gene of one small piece. Who lets that pass must still get the warning that the whole
    copies have none on the opposite strand."""
    fasta, _, full, _ = two
    part = _part(full, tmp_path / "part.gtf", lambda n: "rRNA-1" in n and "antisense" not in n)
    for run in (
        lambda: _build(fasta, part, tmp_path / "index", allow_missing_rrna=True),
        lambda: warn_of_missing_rrna(TranscriptIndex.load(tmp_path / "index")),
    ):
        caplog.clear()
        with caplog.at_level(logging.WARNING):
            run()
        lacking, other = _warnings(caplog)
        assert "the RNA of 1" in lacking
        assert "2 copies of the ribosomal RNA repeat, 1 has no gene on the opposite strand" in other


def test_an_index_built_without_them_says_so_in_every_run(genome, tmp_path, caplog):
    fasta, gtf, _ = genome
    with caplog.at_level(logging.WARNING):
        _build(fasta, gtf, tmp_path / "index", allow_missing_rrna=True)
    (message,) = _warnings(caplog)
    assert "--allow-missing-rrna was given" in message
    manifest = json.loads((tmp_path / "index" / "manifest.json").read_text())
    assert manifest["build_flags"]["allow_missing_rrna"] is True
    assert manifest["ribosomal"]["copies"] == len(manifest["ribosomal"]["unmodelled"]) == 4
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        warn_of_missing_rrna(TranscriptIndex.load(tmp_path / "index"))
    (message,) = _warnings(caplog)
    assert "4 copies of the ribosomal repeat" in message and "rigel rrna" in message


def test_a_genome_without_the_repeat_asks_for_nothing(tmp_path):
    rng = np.random.default_rng(1)
    fasta = _write(tmp_path / "plain.fa", {"chr1": _spacer(rng, 5000)})
    gtf = _annotation(tmp_path / "genes.gtf")
    index = TranscriptIndex.load(_build(fasta, gtf, tmp_path / "index"))
    assert (
        index.manifest["ribosomal"]["copies"] == 0 == len(index.manifest["ribosomal"]["unmodelled"])
    )
    assert annotate(fasta, gtf, tmp_path / "same.gtf") == []
    assert (tmp_path / "same.gtf").read_text() == ANNOTATION


# ---- the command ----


def test_the_command_reads_and_writes_gzip_and_never_the_annotation_itself(genome, tmp_path):
    fasta, gtf, _ = genome
    packed = tmp_path / "genes.gtf.gz"
    packed.write_bytes(gzip.compress(gtf.read_bytes()))
    out = tmp_path / "with.gtf.gz"
    run = [sys.executable, "-m", "rigel.cli", "rrna", "--fasta", str(fasta), "--gtf"]
    done = subprocess.run([*run, str(packed), "-o", str(out)], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    text = gzip.decompress(out.read_bytes()).decode()
    assert text.startswith(ANNOTATION) and '18S-rRNA-1"' in text
    itself = subprocess.run([*run, str(packed), "-o", str(packed)], capture_output=True, text=True)
    assert itself.returncode != 0 and "would replace the input" in itself.stderr
    assert "Traceback" not in itself.stderr
    assert gzip.decompress(packed.read_bytes()).decode() == ANNOTATION
