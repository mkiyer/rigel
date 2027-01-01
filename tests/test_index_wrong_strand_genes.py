"""`rigel index` warns of annotated genes whose introns carry opposite-strand splice motifs.

A canonical intron reads GT..AG or GC..AG on its own strand and CT..AC or CT..GC on the opposite
strand. When a gene has more unique introns matching the opposite strand than its annotated strand,
`TranscriptIndex.build` logs a warning naming the gene and records it in `manifest.json`, without
changing the annotation, the splice-junction table, or any quantification count.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

import pandas as pd
import pysam

from rigel.index import (
    INDEX_FORMAT_VERSION,
    MANIFEST_JSON,
    SJ_FEATHER,
    TranscriptIndex,
)


def _write_fasta(path: Path, seq: str, ref: str = "chr1") -> Path:
    path.write_text(f">{ref}\n{seq}\n")
    pysam.faidx(str(path))
    return path


def _splice_seq(length: int, introns: list[tuple[int, int, str, str]]) -> str:
    """Build an 'A'-filled sequence with donor/acceptor dinucleotides placed at 0-based [s, e) introns."""
    buf = ["A"] * length
    for s, e, donor, acceptor in introns:
        assert len(donor) == 2 and len(acceptor) == 2 and e - s >= 4
        buf[s : s + 2] = list(donor)
        buf[e - 2 : e] = list(acceptor)
    return "".join(buf)


def _exon_line(
    ref: str,
    start: int,
    end: int,
    strand: str,
    gene_id: str,
    tx_id: str,
    gene_name: str | None = None,
) -> str:
    name = gene_name or gene_id
    # GTF coordinates are 1-based inclusive.
    return (
        f"{ref}\tsrc\texon\t{start + 1}\t{end}\t.\t{strand}\t.\t"
        f'gene_id "{gene_id}"; gene_name "{name}"; transcript_id "{tx_id}";\n'
    )


def _build(fasta: Path, gtf: Path, out: Path) -> dict:
    TranscriptIndex.build(
        str(fasta),
        str(gtf),
        str(out),
        write_tsv=False,
        allow_missing_rrna=True,
    )
    return json.loads((out / MANIFEST_JSON).read_text())


def test_clean_canonical_single_exon_noncanonical_and_tied_genes_are_not_flagged(
    tmp_path: Path, caplog
) -> None:
    """Canonical +/- genes (GT..AG, GC..AG, CT..AC, CT..GC), single-exon genes, non-canonical AT..AC
    genes, and exact ties (1 annotated vs 1 opposite) produce no warning and an empty manifest list."""
    seq = _splice_seq(
        4000,
        [
            # G_POS (+): 2 canonical introns (GT..AG, GC..AG)
            (100, 200, "GT", "AG"),
            (300, 400, "GC", "AG"),
            # G_NEG (-): 2 canonical introns (CT..AC, CT..GC)
            (600, 700, "CT", "AC"),
            (800, 900, "CT", "GC"),
            # G_NONCANON (+): AT..AC (non-canonical on both strands)
            (1200, 1300, "AT", "AC"),
            # G_TIE (+): 1 GT..AG + 1 CT..AC (tie -> not strictly more opposite)
            (1600, 1700, "GT", "AG"),
            (1800, 1900, "CT", "AC"),
        ],
    )
    fasta = _write_fasta(tmp_path / "genome.fa", seq)
    gtf = tmp_path / "ann.gtf"
    gtf.write_text(
        "".join(
            [
                # G_POS (+)
                _exon_line("chr1", 0, 100, "+", "G_POS", "T_POS"),
                _exon_line("chr1", 200, 300, "+", "G_POS", "T_POS"),
                _exon_line("chr1", 400, 500, "+", "G_POS", "T_POS"),
                # G_NEG (-)
                _exon_line("chr1", 520, 600, "-", "G_NEG", "T_NEG"),
                _exon_line("chr1", 700, 800, "-", "G_NEG", "T_NEG"),
                _exon_line("chr1", 900, 1000, "-", "G_NEG", "T_NEG"),
                # G_NONCANON (+)
                _exon_line("chr1", 1100, 1200, "+", "G_NONCANON", "T_NONCANON"),
                _exon_line("chr1", 1300, 1400, "+", "G_NONCANON", "T_NONCANON"),
                # G_TIE (+)
                _exon_line("chr1", 1500, 1600, "+", "G_TIE", "T_TIE"),
                _exon_line("chr1", 1700, 1800, "+", "G_TIE", "T_TIE"),
                _exon_line("chr1", 1900, 2000, "+", "G_TIE", "T_TIE"),
                # G_SINGLE (+)
                _exon_line("chr1", 2200, 2500, "+", "G_SINGLE", "T_SINGLE"),
            ]
        )
    )

    out = tmp_path / "idx"
    with caplog.at_level(logging.WARNING, logger="rigel.index"):
        manifest = _build(fasta, gtf, out)

    assert manifest["format_version"] == INDEX_FORMAT_VERSION
    assert manifest["wrong_strand_genes"] == {"count": 0, "genes": []}
    assert not [r for r in caplog.records if "opposite strand" in r.getMessage()]

    # sj.feather holds no column of the check and the index loads cleanly.
    sj = pd.read_feather(out / SJ_FEATHER)
    assert list(sj.columns) == [
        "ref",
        "start",
        "end",
        "strand",
        "t_index",
        "microhomology_left",
        "microhomology_right",
        "exon_left",
        "exon_left_known",
        "intron_left",
        "intron_left_known",
        "intron_right",
        "intron_right_known",
        "exon_right",
        "exon_right_known",
    ]
    loaded = TranscriptIndex.load(out)
    assert loaded.manifest["wrong_strand_genes"] == {"count": 0, "genes": []}


def test_reversed_plus_and_minus_genes_are_warned_and_recorded_in_manifest(
    tmp_path: Path, caplog
) -> None:
    """Genes whose introns match the opposite strand (including lowercase FASTA and GC..AG/CT..GC)
    are named in both the build warning log and manifest.json without altering any transcript."""
    seq = _splice_seq(
        3500,
        [
            # G_REV_POS (+, really -): lowercase ct..ac and CT..GC
            (100, 200, "ct", "ac"),
            (300, 400, "CT", "GC"),
            # G_REV_NEG (-, really +): GT..AG, GC..AG, and 1 CT..AC (2 opposite > 1 annotated)
            (700, 800, "GT", "AG"),
            (900, 1000, "GC", "AG"),
            (1100, 1200, "CT", "AC"),
            # G_GOOD (+): GT..AG
            (1600, 1700, "GT", "AG"),
        ],
    )
    fasta = _write_fasta(tmp_path / "genome.fa", seq)
    gtf = tmp_path / "ann.gtf"
    gtf.write_text(
        "".join(
            [
                _exon_line("chr1", 0, 100, "+", "G_REV_POS", "T_RP", "RevPlus"),
                _exon_line("chr1", 200, 300, "+", "G_REV_POS", "T_RP", "RevPlus"),
                _exon_line("chr1", 400, 500, "+", "G_REV_POS", "T_RP", "RevPlus"),
                _exon_line("chr1", 600, 700, "-", "G_REV_NEG", "T_RN", "RevMinus"),
                _exon_line("chr1", 800, 900, "-", "G_REV_NEG", "T_RN", "RevMinus"),
                _exon_line("chr1", 1000, 1100, "-", "G_REV_NEG", "T_RN", "RevMinus"),
                _exon_line("chr1", 1200, 1300, "-", "G_REV_NEG", "T_RN", "RevMinus"),
                _exon_line("chr1", 1500, 1600, "+", "G_GOOD", "T_GOOD", "GoodGene"),
                _exon_line("chr1", 1700, 1800, "+", "G_GOOD", "T_GOOD", "GoodGene"),
            ]
        )
    )

    out = tmp_path / "idx"
    with caplog.at_level(logging.WARNING, logger="rigel.index"):
        manifest = _build(fasta, gtf, out)

    ws = manifest["wrong_strand_genes"]
    assert ws["count"] == 2
    by_id = {g["gene_id"]: g for g in ws["genes"]}
    assert set(by_id) == {"G_REV_POS", "G_REV_NEG"}
    assert by_id["G_REV_POS"] == {
        "gene_id": "G_REV_POS",
        "gene_name": "RevPlus",
        "ref": "chr1",
        "strand": "+",
        "introns_annotated_strand": 0,
        "introns_opposite_strand": 2,
    }
    assert by_id["G_REV_NEG"] == {
        "gene_id": "G_REV_NEG",
        "gene_name": "RevMinus",
        "ref": "chr1",
        "strand": "-",
        "introns_annotated_strand": 1,
        "introns_opposite_strand": 2,
    }

    warnings = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]
    assert any("2 gene(s)" in m and "G_REV_POS" in m and "G_REV_NEG" in m for m in warnings)

    # Nothing is flipped or dropped: original strands stay intact.
    loaded = TranscriptIndex.load(out)
    strands = dict(zip(loaded.t_df["g_id"].astype(str), loaded.t_df["strand"].astype(int)))
    assert strands["G_REV_POS"] == 1
    assert strands["G_REV_NEG"] == 2


def test_shared_introns_across_isoforms_are_deduplicated_per_gene(tmp_path: Path, caplog) -> None:
    """A gene with 3 isoforms sharing one CT..AC intron and 1 isoform carrying one GT..AG intron
    has 1 unique opposite-strand intron vs 1 unique annotated-strand intron (a tie) and must not
    be flagged."""
    seq = _splice_seq(
        1500,
        [
            (100, 200, "CT", "AC"),  # shared by 3 isoforms
            (300, 400, "GT", "AG"),  # present in 1 isoform
        ],
    )
    fasta = _write_fasta(tmp_path / "genome.fa", seq)
    gtf = tmp_path / "ann.gtf"
    gtf.write_text(
        "".join(
            [
                # Isoform 1: intron (100, 200) and (300, 400)
                _exon_line("chr1", 0, 100, "+", "G_ISO", "T1"),
                _exon_line("chr1", 200, 300, "+", "G_ISO", "T1"),
                _exon_line("chr1", 400, 500, "+", "G_ISO", "T1"),
                # Isoform 2: shares intron (100, 200), different UTR ends
                _exon_line("chr1", 10, 100, "+", "G_ISO", "T2"),
                _exon_line("chr1", 200, 280, "+", "G_ISO", "T2"),
                # Isoform 3: shares intron (100, 200), different UTR ends
                _exon_line("chr1", 20, 100, "+", "G_ISO", "T3"),
                _exon_line("chr1", 200, 260, "+", "G_ISO", "T3"),
            ]
        )
    )

    out = tmp_path / "idx"
    with caplog.at_level(logging.WARNING, logger="rigel.index"):
        manifest = _build(fasta, gtf, out)

    assert manifest["wrong_strand_genes"] == {"count": 0, "genes": []}
    assert not [r for r in caplog.records if "opposite strand" in r.getMessage()]
