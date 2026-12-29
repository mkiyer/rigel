"""Genes whose RNA is not spliced, in libraries without strands: where nothing shows that the RNA is RNA, it is not taken for
gDNA for that reason alone."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from rigel.config import EMConfig, PipelineConfig
from rigel.index import TranscriptIndex
from rigel.pipeline import run_pipeline
from rigel.sim import GDNAConfig, ReadSimConfig, Scenario

_LENGTHS = dict(frag_mean=200, frag_std=30, frag_min=120, frag_max=320)


def _quantified(library):
    """The counts of the annotated transcripts, and the gDNA counted under the genes."""
    config = PipelineConfig(em=EMConfig(assignment_mode="fractional"))
    result = run_pipeline(library.bam_path, library.index, config=config)
    estimator, index = result.estimator, library.index
    counts = estimator.get_counts_df(index).set_index("transcript_id")["count"]
    return result, counts, float(estimator.get_loci_df(index)["count_gdna"].sum())


def _transcript(name, exons, abundance=0.0, nascent=0.0):
    return dict(t_id=name, exons=exons, abundance=abundance, nascent_abundance=nascent)


def _library(work_dir, n_genes, n_fragments, seed):
    """``n_genes`` alike of two exons, the first transcribed and never spliced, the others spliced alone."""
    scenario = Scenario("kept", genome_length=1000 + 4000 * n_genes, seed=seed, work_dir=work_dir)
    for i in range(n_genes):
        at = 1000 + 4000 * i
        scenario.add_gene(
            f"g{i}",
            "+",
            [
                dict(
                    t_id=f"t{i}",
                    exons=[(at, at + 1000), (at + 2000, at + 3000)],
                    abundance=float(i > 0),
                    nascent_abundance=float(i == 0),
                )
            ],
        )
    reads = ReadSimConfig(
        frag_mean=100, frag_std=10, frag_min=80, frag_max=120, read_length=70, strand_specificity=0.5, seed=seed
    )  # fmt: skip
    return scenario.build_oracle(n_fragments=n_fragments, sim_config=reads)


@pytest.mark.parametrize("n_genes, n_fragments", [(2, 3000), (12, 18000)])
def test_a_gene_that_is_never_spliced_keeps_its_rna(tmp_path, n_genes, n_fragments):
    """All of the library is RNA and none of it shows a strand. The intergenic regions are empty, so gDNA as dense as the
    gene's RNA has no support in the library, while transcripts that retain an intron are common."""
    library = _library(tmp_path, n_genes, n_fragments, seed=1)
    config = PipelineConfig(em=EMConfig(assignment_mode="fractional"))
    result = run_pipeline(library.bam_path, library.index, config=config)
    loci = result.estimator.get_loci_df(library.index)
    kept = loci.loc[loci["count_nascent"].idxmax()]
    assert kept["count_nascent"] > 1500.0
    assert kept["count_gdna"] < 0.01 * kept["count_nascent"]
    assert loci["count_gdna"].sum() < 0.01 * n_fragments


def test_a_highly_expressed_gene_of_one_exon_keeps_its_rna(tmp_path):
    """Its density is hundreds of times that of the gDNA between the genes, and no other exon is as dense. The exons'
    gDNA law is trained by the few that hold gDNA alone, and leaves any density the chance of one object among all that
    it is read at, not among those few."""
    scenario = Scenario("solo", genome_length=200_000, seed=1, work_dir=tmp_path)
    for i in range(20):
        at = 3000 + 8000 * i
        exons = [(at, at + 1000), (at + 3000, at + 4000)]
        scenario.add_gene(f"g{i}", "+-"[i % 2], [_transcript(f"t{i}", exons, float(i % 5 > 0))])
    scenario.add_gene("solo", "+", [_transcript("solo", [(170_000, 172_000)], 20.0)])
    library = scenario.build_oracle(
        n_rna_fragments=20_000,
        gdna_fraction=0.1,
        sim_config=ReadSimConfig(strand_specificity=0.5, read_length=75, seed=1, **_LENGTHS),
        gdna_config=GDNAConfig(**_LENGTHS),
    )
    _, counts, _ = _quantified(library)
    assert counts["solo"] == pytest.approx(11_132, rel=0.02)


def test_unspliced_rna_across_an_exon_of_the_other_strand_stays_rna(tmp_path):
    """A gene of the minus strand is transcribed and not spliced. Its intron covers the last exon of a plus gene without
    RNA, whose junction holds no spliced fragment. The fragments on that exon are as dense as beside it."""
    scenario = Scenario("across", genome_length=90_000, seed=1, work_dir=tmp_path)
    scenario.add_gene("none", "+", [_transcript("none", [(1000, 1300), (12_000, 13_000)])])
    kept = [(10_500, 11_000), (14_000, 14_500)]
    scenario.add_gene("kept", "-", [_transcript("kept", kept, nascent=1.0)])
    for i in range(10):
        at = 20_000 + 6000 * i
        exons = [(at, at + 1000), (at + 2000, at + 3000)]
        scenario.add_gene(f"g{i}", "+-"[i % 2], [_transcript(f"t{i}", exons, 0.3)])
    reads = ReadSimConfig(strand_specificity=0.5, read_length=75, seed=1, **_LENGTHS)
    result, _, gdna = _quantified(scenario.build_oracle(n_fragments=20_000, sim_config=reads))
    at = np.flatnonzero(
        result.calibration.count_rna_region + result.calibration.count_gdna_region > 0
    )
    assert result.calibration.count_gdna_region[at].sum() < 50.0
    assert gdna < 50.0


def test_a_genome_with_no_intron_or_one_keeps_its_rna(tmp_path):
    """Two hundred genes of one exon a few dozen bases apart, as in a bacterium. Four of them hold most of the RNA. There is
    no junction, so nothing but its density shows a gene's RNA. That no splice certifies it is no evidence against it, and
    the gDNA that the solve leaves on the exons is none for capture. No exon could show capture there, so the chance that
    exons are raised is that of a library that shows nothing, and the RNA does not show it either. The same reads give nearly
    the same counts where the annotation has an intron in one gene without RNA: no exon lies between two introns there
    either."""
    rng = np.random.default_rng(5)
    ends, at = [], 2000
    for _ in range(200):
        end = at + int(rng.integers(300, 2500))
        ends.append((at, end))
        at = end + int(rng.integers(20, 300))
    length = np.array([end - start for start, end in ends])
    abundance = np.exp(rng.normal(0.0, 1.0, length.size))
    top = np.arange(20, 200, 50)
    others = float((abundance * length).sum() - (abundance * length)[top].sum())
    abundance[top] = 4.0 * others / (top.size * length[top])
    given = int(np.argmax(length * (np.arange(200) % 50 == 7)))
    abundance[given] = 0.0
    scenario = Scenario("compact", genome_length=at + 2000, seed=1, work_dir=tmp_path)
    for i, exon in enumerate(ends):
        scenario.add_gene(f"g{i}", "+-"[i % 2], [_transcript(f"t{i}", [exon], float(abundance[i]))])
    library = scenario.build_oracle(
        n_rna_fragments=20_000,
        gdna_fraction=0.25,
        sim_config=ReadSimConfig(strand_specificity=0.99, read_length=75, seed=1, **_LENGTHS),
        gdna_config=GDNAConfig(**_LENGTHS),
    )
    result, counts, gdna = _quantified(library)
    assert 0.0 < result.calibration.exons_raised < 0.02 and result.capture_response.chance < 0.02
    assert result.calibration.gdna_bulk_density > 0.0
    assert np.isfinite(gdna) and counts.sum() == pytest.approx(20_000, rel=0.1)

    start, end = ends[given]
    whole = f"\texon\t{start + 1}\t{end}\t"
    third = (end - start) // 3
    pieces = [(start, start + third), (end - third, end)]
    lines = []
    for line in library.gtf_path.read_text().splitlines():
        if whole in line and f'"t{given}"' in line:
            lines += [line.replace(whole, f"\texon\t{s + 1}\t{e}\t") for s, e in pieces]
        else:
            lines.append(line)
    assert len(lines) == len(library.gtf_path.read_text().splitlines()) + 1
    (tmp_path / "one.gtf").write_text("\n".join(lines) + "\n")
    TranscriptIndex.build(
        library.fasta_path, tmp_path / "one.gtf", tmp_path / "one", write_tsv=False
    )
    one = replace(library, index=TranscriptIndex.load(tmp_path / "one"))
    result, again, _ = _quantified(one)
    assert 0.0 < result.calibration.exons_raised < 0.02 and result.capture_response.chance < 0.02
    assert (again - counts).abs().sum() < 0.05 * 20_000


def test_one_expressed_gene_in_pieces_does_not_make_gdna_of_the_others(tmp_path):
    """Bacteria as they are annotated: genes without introns, whose RNA runs past the annotated ends, so that every gene's
    edges hold more than the background. One expressed gene is then annotated in two pieces, and its RNA crosses the gap.
    Both signs of capture are there, the second in one gene of 150, and the other genes keep their RNA."""
    rng = np.random.default_rng(3)
    scenario = Scenario("ends", genome_length=300_000, seed=1, work_dir=tmp_path)
    exons = [(1000 + 1900 * i, 1000 + 1900 * i + int(rng.integers(900, 1500))) for i in range(150)]
    abundance = np.exp(rng.normal(0.0, 1.0, len(exons)))
    abundance[40] = 5.0
    for i, exon in enumerate(exons):
        scenario.add_gene(f"g{i}", "+-"[i % 2], [_transcript(f"t{i}", [exon], float(abundance[i]))])
    reads = ReadSimConfig(strand_specificity=0.5, read_length=75, seed=1, **_LENGTHS)
    library = scenario.build_oracle(n_fragments=30_000, sim_config=reads)
    kept = []
    for pieces in (1, 2):
        lines = []
        for i, (start, end) in enumerate(exons):
            start, end = start + 40, end - 40  # the annotated part
            third = (end - start) // 3
            parts = [(start, start + third), (end - third, end)]
            for s, e in parts if pieces == 2 and i == 40 else [(start, end)]:
                names = f'gene_id "g{i}"; transcript_id "t{i}";'
                lines.append(f"ends\tsim\texon\t{s + 1}\t{e}\t.\t{'+-'[i % 2]}\t.\t{names}")
        path = tmp_path / f"in{pieces}"
        path.with_suffix(".gtf").write_text("\n".join(lines) + "\n")
        TranscriptIndex.build(library.fasta_path, path.with_suffix(".gtf"), path, write_tsv=False)
        _, counts, _ = _quantified(replace(library, index=TranscriptIndex.load(path)))
        kept.append(counts.drop("t40"))
    assert kept[0].sum() > 0.8 * 30_000 * (1.0 - 5.0 / abundance.sum())
    assert (kept[1] - kept[0]).abs().sum() < 0.05 * kept[0].sum()


@pytest.mark.parametrize("strands", [0.8, 0.7])
def test_weak_strands_do_not_hide_the_gdna_under_genes(tmp_path, strands):
    """A compact genome, nine genes in ten of one exon, half of the library gDNA. Every gene mixes gDNA and RNA. Read at a
    rate between the library's and one half, each looked like RNA alone, and 6 % of the gDNA was counted as RNA. Strands
    that are worth reading are read at the library's rate, others not at all, and either way the genes come out as well
    as they do without strands."""
    rng = np.random.default_rng(6)
    scenario = Scenario("mixed", genome_length=280_000, seed=1, work_dir=tmp_path)
    abundance = np.exp(rng.normal(0.0, 1.0, 200))
    for i in range(200):
        start = 1000 + 1390 * i
        exons = [(start, start + 1000)]
        if i % 10 == 0:
            exons = [(start, start + 400), (start + 600, start + 1000)]
        scenario.add_gene(f"g{i}", "+-"[i % 2], [_transcript(f"t{i}", exons, float(abundance[i]))])
    library = scenario.build_oracle(
        n_rna_fragments=60_000,
        gdna_fraction=1.0,
        sim_config=ReadSimConfig(strand_specificity=strands, read_length=75, seed=1, **_LENGTHS),
        gdna_config=GDNAConfig(**_LENGTHS),
    )
    _, counts, _ = _quantified(library)
    assert counts.sum() == pytest.approx(60_000, rel=0.03)
