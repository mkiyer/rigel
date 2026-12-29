"""Whole small libraries in which a few junctions show whether strands are kept: one read pair among thousands moves the
counts next to nothing, one gene on the wrong strand little of the others', and the copies of a few molecules take no RNA from
a library without strands."""

from __future__ import annotations

import numpy as np
import pytest
from _bam_builder import R1_FWD, R1_REV, R2_FWD, R2_REV, record, write_bam
from _index_builder import build_index

from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.pipeline import run_pipeline

#: Genes of two exons of 375 bases and an intron of 400, 120 bases apart, on the + strand.
GENES, EXON, INTRON, STEP = 100, 375, 400, 1270
LENGTH = 300 + GENES * STEP + 180
CONFIG = PipelineConfig(
    scan=BamScanConfig(total_threads=1), em=EMConfig(assignment_mode="fractional", n_threads=1)
)


@pytest.fixture(scope="module")
def index(tmp_path_factory):
    gtf = "".join(
        f'chr1\tt\texon\t{at + 1}\t{at + EXON}\t.\t+\t.\tgene_id "g{i:03}"; transcript_id "t{i:03}";\n'
        for i in range(GENES)
        for at in (300 + i * STEP, 300 + i * STEP + EXON + INTRON)
    )
    return build_index(tmp_path_factory.mktemp("strands"), gtf, {"chr1": LENGTH})


def _library(junctions, sense, seed=1, more=()):
    """The pairs of a library, ``(start, bases before the splice or 0, read 1 on the sense strand)``: gDNA on both strands;
    a gene for each of ``junctions``, ``(sense, reads)`` spliced over its intron; and at every other gene 100 pairs in the
    first exon, the share ``sense`` of them on its strand. ``more`` are spliced pairs of the next gene, by their strand."""
    rng = np.random.default_rng(seed)
    pairs = [
        (at, 0, bool(rng.integers(2))) for at in rng.integers(LENGTH - 140, size=LENGTH * 3 // 100)
    ]
    for i, (own, reads) in enumerate(junctions):
        end = 300 + i * STEP + EXON
        pairs += [
            (end - t, int(t), j < own) for j, t in enumerate(rng.integers(10, 125, size=reads))
        ]
    end = 300 + len(junctions) * STEP + EXON
    pairs += [(end - 73, 73, own) for own in more]
    for i in range(len(junctions) + 1, GENES):
        at = 300 + i * STEP + rng.integers(236, size=100)
        pairs += [(int(a), 0, bool(s)) for a, s in zip(at, rng.random(100) < sense)]
    return pairs


def _counts(index, folder, pairs) -> np.ndarray:
    """Every gene's fragments."""
    records = []
    for i, (at, before, sense) in enumerate(pairs):
        first, second = (R1_FWD, R2_REV) if sense else (R2_FWD, R1_REV)
        cigars = [f"{n}M{INTRON}N{135 - n}M" if before else "135M" for n in (before, before - 5)]
        for flag, pos, cigar, mate in (
            (first, at, cigars[0], at + 5),
            (second, at + 5, cigars[1], at),
        ):
            records.append(record(f"q{i:05}", flag, int(pos), cigar, int(mate), nm=0))
    result = run_pipeline(write_bam(folder / "l.bam", records, {"chr1": LENGTH}), index, CONFIG)
    counts = result.estimator.get_counts_df(index).sort_values("transcript_id")
    return counts["count"].to_numpy()


def test_one_read_pair_among_thousands_moves_the_counts_next_to_nothing(index, tmp_path):
    """13 junctions lie on one side and one on the other, 200 reads at each, and all the reads of the other genes on the other
    side. A single spliced pair more on that side then moved every gene, far more than another draw of the library does."""
    junctions = [(200, 200)] * 13 + [(0, 200)]
    whole = _counts(index, tmp_path, _library(junctions, sense=0.0))
    one_more = _counts(index, tmp_path, _library(junctions, sense=0.0, more=[False]))
    again = _counts(index, tmp_path, _library(junctions, sense=0.0, seed=2))
    assert np.abs(one_more - whole).sum() < 0.1 * np.abs(again - whole).sum()


def test_a_gene_on_the_wrong_strand_leaves_the_counts_of_the_others(index, tmp_path):
    """40 genes have 50 spliced pairs each and the others RNA in one exon, all on their strand. One of the 40 that lies on the
    other strand, as one that is annotated on the wrong strand does, moves the others by less than a tenth of what another
    draw of the library does."""
    right, turned = [(50, 50)] * 40, [(0, 50)] + [(50, 50)] * 39
    whole = _counts(index, tmp_path, _library(right, sense=1.0))[1:]
    beside = _counts(index, tmp_path, _library(turned, sense=1.0))[1:]
    again = _counts(index, tmp_path, _library(right, sense=1.0, seed=2))[1:]
    assert np.abs(beside - whole).sum() < 0.1 * np.abs(again - whole).sum()


def test_copies_of_three_molecules_take_no_rna_from_a_library_without_strands(index, tmp_path):
    """Its few spliced reads are copies of three molecules that lie on one side by chance, which one library in four shows.
    Read as strands that are kept, they make gDNA of every gene."""
    counts = _counts(index, tmp_path, _library([(100, 100)] * 3, sense=0.5))
    assert counts[4:].sum() > 0.75 * 100 * (GENES - 4)
