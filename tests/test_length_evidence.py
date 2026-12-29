"""One or two stretches between genes decide nothing for a library, however many read pairs they hold.

A drawn library whose genes stand 120 bases apart, so that no fragment lies wholly between two of them but before the first
gene and behind the last one, where 300 bases are free. gDNA and RNA are 140 bases long and nothing is unspliced RNA.
Pairs of 270 bases in those two gaps are then all that is seen between genes. Read as gDNA's length, they would make every
other unspliced fragment RNA.
"""

import numpy as np
import pytest

from _bam_builder import write_bam
from _index_builder import write_fasta_sequences
from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.index import TranscriptIndex
from rigel.pipeline import run_pipeline
from test_hit_verdict import _gtf, _pair

N_GENES, READ, EXON, INTRON = 60, 135, 375, 400


@pytest.fixture(scope="module")
def genome(tmp_path_factory):
    work = tmp_path_factory.mktemp("length_evidence")
    starts = 300 + 1270 * np.arange(N_GENES)
    genes = [
        (f"g{i:02}", f"t{i:02}", [(s, s + EXON), (s + EXON + INTRON, s + 1150)])
        for i, s in enumerate(starts.tolist())
    ]
    bases = np.random.default_rng(73).choice(np.array(list("ACGT"), dtype="S1"), starts[-1] + 1450)
    for _, _, ((_, donor), (acceptor, _)) in genes:
        bases[donor : donor + 2], bases[acceptor - 2 : acceptor] = [b"G", b"T"], [b"A", b"G"]
    sequence = bases.tobytes().decode()
    fasta = write_fasta_sequences(work / "g.fa", {"chr1": sequence})
    gtf = work / "g.gtf"
    gtf.write_text(_gtf(genes))
    TranscriptIndex.build(fasta, gtf, work / "index", write_tsv=False)
    return work, TranscriptIndex.load(work / "index"), starts, sequence


def _pools(genome, between_genes):
    """``(gDNA, nascent RNA)`` over the loci, of 2,300 pairs of gDNA and 480 of RNA, with a pair of 270 bases more at each
    ``(start, strand)`` of ``between_genes``."""
    work, index, starts, sequence = genome
    rng = np.random.default_rng(1)

    def laid(start, end, minus):
        return [(start, "135M"), (end - READ, "135M"), minus]

    def spliced(start, offset):
        k = EXON - offset
        cigar = f"{k}M{INTRON}N{READ - k}M" if 0 < k < READ else "135M"
        return start + offset + INTRON * (offset >= EXON), cigar

    pairs = [
        laid(int(s), int(s) + 140, rng.random() < 0.5)
        for s in rng.integers(161, starts[-1] + 1010, 2300)
    ]
    for gene in rng.integers(N_GENES, size=480):
        at, start = int(rng.integers(2 * EXON + 1 - 140)), int(starts[gene])
        pairs.append([spliced(start, at), spliced(start, at + 140 - READ), rng.random() < 0.01])
    pairs += [laid(start, start + 270, minus) for start, minus in between_genes]

    def reads():
        for i, ((a, u), (b, v), minus) in enumerate(pairs):
            for read in _pair(f"q{i:05}", a, u, b, v):
                read.flag ^= 0xC0 * minus
                read.query_sequence = "".join(sequence[x:y] for x, y in read.get_blocks())
                yield read

    bam = write_bam(work / f"{len(pairs)}.bam", reads(), {"chr1": len(sequence)})
    config = PipelineConfig(
        scan=BamScanConfig(total_threads=1),
        em=EMConfig(assignment_mode="fractional", n_threads=1),
    )
    loci = run_pipeline(bam, index, config=config).estimator.get_loci_df(index)
    return loci["count_gdna"].sum(), loci["count_nascent"].sum()


def test_one_pair_between_genes_moves_no_other(genome):
    gdna, nascent = _pools(genome, [])
    assert nascent < 100.0
    for more in ([(0, True)], [(0, True), (10, True)], [(0, True), (10, False)]):
        changed = _pools(genome, more)
        assert changed[0] == pytest.approx(gdna, abs=30.0), more
        assert changed[1] == pytest.approx(nascent, abs=30.0), more


def test_two_stretches_between_genes_move_no_other(genome):
    """24 pairs lie in one gap and five or six in the other, on both strands."""
    end = int(genome[2][-1]) + 1150
    gdna, nascent = _pools(genome, [])
    pairs = [(j, j % 2 == 0) for j in range(24)] + [(end + j, j % 2 == 0) for j in range(6)]
    for between in (pairs[:-1], pairs):
        changed = _pools(genome, between)
        assert changed[0] == pytest.approx(gdna, abs=60.0), len(between)
        assert changed[1] == pytest.approx(nascent, abs=60.0), len(between)
