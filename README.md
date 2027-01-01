<p align="center">
  <img src="https://raw.githubusercontent.com/mkiyer/rigel/main/docs/images/rigel_banner.png" alt="Rigel" width="100%"/>
</p>

<p align="center">
  <strong>Bayesian RNA-seq quantification of annotated transcripts, nascent RNA and genomic DNA in one model</strong>
</p>

<p align="center"> <a href="https://github.com/mkiyer/rigel/actions"><img
src="https://img.shields.io/github/actions/workflow/status/mkiyer/rigel/ci.yml?branch=main&label=CI" alt="CI"></a> <a
href="https://pypi.org/project/rigel-rnaseq/"><img src="https://img.shields.io/pypi/v/rigel-rnaseq" alt="PyPI"></a> <a
href="https://anaconda.org/bioconda/rigel"><img src="https://img.shields.io/conda/vn/bioconda/rigel" alt="Bioconda"></a>
<a href="https://pypi.org/project/rigel-rnaseq/"><img src="https://img.shields.io/pypi/pyversions/rigel-rnaseq"
alt="Python"></a> <a href="https://github.com/mkiyer/rigel/blob/main/LICENSE"><img
src="https://img.shields.io/badge/license-GPL--3.0-blue" alt="License"></a> </p>

---

## Overview

<p align="center"> <img src="https://raw.githubusercontent.com/mkiyer/rigel/main/docs/images/rigel_overview.png"
alt="Rigel Overview" width="85%"/> </p>

Rigel quantifies RNA-seq alignments while explicitly modeling three sources of
signal in the same library:

- RNA from the annotated transcripts (every reference transcript, single-exon included)
- Nascent RNA: RNA that has not spliced, over the span of a multi-exon gene
- Genomic DNA contamination (gDNA)

A single-pass native BAM scan feeds a calibration stage that separates RNA from gDNA
genome-wide, and a locus-level EM then assigns the RNA to transcripts. Nascent RNA is counted on
synthetic spans that run from a gene's transcription start to its end, introns included. Isoforms that
start and end at about the same places (within `--end-tolerance`) share one span.

### Key features

- Joint quantification of annotated transcripts, nascent RNA and gDNA in one locus-level model
- Single-pass C++ BAM scanner using htslib, with memory-bounded buffering and spill-to-disk support
- Automatic strand-model training from annotated spliced fragments; protocol auto-detection (`R1-sense` / `R1-antisense`)
- gDNA/RNA calibration that solves each genomic region's unspliced mass into sense RNA, antisense RNA and gDNA, with a
  gDNA-density prior fitted from the library itself
- Calibrated per-locus gDNA priors feeding the EM
- Hybrid capture learned from the library's own reads, without a probe file. A captured library without strands is not
  supported, and a panel of few genes can be missed. The manual's
  [Known limitations](https://github.com/mkiyer/rigel/blob/main/docs/MANUAL.md#known-limitations) say what to expect of
  archived tissue, small panels and other libraries
- MAP-EM and variational Bayes EM (VBEM, default) with safeguarded SQUAREM acceleration
- Optional report for identical spliced sequences
- Post-EM assignment: `sample` (default: whole counts, each fragment to one transcript or gDNA) or `fractional`
  (posterior weights)
- Parallel BAM scanning, calibration, and locus EM controlled through one `--threads` setting
- Feather and TSV outputs plus optional annotated BAM output with per-fragment assignment tags

---

## Installation

Package managers install released versions. After an upgrade from 0.8.3 every index has to be built anew. What else
changed is in the manual under
[Upgrade and migration](https://github.com/mkiyer/rigel/blob/main/docs/MANUAL.md#upgrade-and-migration). Check
`rigel --version` and `rigel quant --help` in the environment you use.

### Bioconda

```bash
conda install -c conda-forge -c bioconda rigel
```

### PyPI

```bash
pip install rigel-rnaseq

# with the optional HTML QC report ('rigel report'):
pip install 'rigel-rnaseq[report]'
```

The PyPI package name is `rigel-rnaseq` because `rigel` is already taken on
PyPI. The import name and CLI stay `rigel`.

The `[report]` extra pulls in `vl-convert-python` (on conda:
`conda install -c conda-forge vl-convert-python`); without it `rigel report` still builds a
report, with every chart omitted.

### From source

```bash
git clone https://github.com/mkiyer/rigel.git
cd rigel

mamba env create -f mamba_env.yaml
conda activate rigel

pip install --no-build-isolation -e .
```

### Requirements

- Python 3.12+
- Wheels are published for Linux (x86_64 and aarch64, manylinux_2_28) and macOS 15+ on Apple silicon; anywhere
  else pip builds from source, which needs GCC 9 or later or Clang, CMake ≥ 3.15, pkg-config and htslib
  (`mamba_env.yaml` installs all of them)
- Runtime dependencies (from `pyproject.toml`): `pysam>=0.22`, `numpy>=1.26`, `pandas>=2.1`,
  `pyarrow>=14.0`, `pyyaml>=6.0`, `scipy>=1.12`

On macOS, install Xcode Command Line Tools first:

```bash
xcode-select --install
```

---

## Quick start

### 1. Build an index

```bash
# add the ribosomal RNA genes that the annotation lacks (most annotations, GENCODE among them, lack most of them)
rigel rrna --fasta genome.fa --gtf annotation.gtf -o annotation_with_rrna.gtf

rigel index \
    --fasta genome.fa \
    --gtf annotation_with_rrna.gtf \
    --no-mappability \
    -o index/
```

Ribosomal RNA is most of the RNA in a cell. Without its genes Rigel would count it as gDNA and as nascent RNA, so
`rigel index` stops where the genome holds a copy of the repeat and the annotation lacks a gene there. An annotation
that has them already needs no `rigel rrna`.

`rigel index` requires either `--alignable-zarr PATH` (the store the companion `alignable` tool
builds for the same genome and aligner, whose unobservable regions Rigel reads; recommended for real
genomes) or `--no-mappability` to opt out explicitly, when the reference's gaps (100 N or more) are its
unobservable regions.

### 2. Quantify a BAM

```bash
rigel quant \
    --bam sample.bam \
    --index index/ \
    -o results/ \
    --tsv
```

Input BAM requirements:

- Paired-end (the scan stops at the first unpaired record)
- Name-sorted or collated
- A read pair's multiplicity is its usable alignments; `NH` is read only to find a truncated output
- For stranded libraries, prefer `XS` (HISAT2 or STAR with `--outSAMstrandField intronMotif`) or `ts`
  (minimap2). In the default `auto` mode an untagged fragment can also train the strand model if every
  transcript holding all its observed junctions has the same strand, which minimap2's reads need
- HISAT2 and minimap2 need the annotation's junctions and room for 50 alignments
  ([commands](https://github.com/mkiyer/rigel/blob/main/docs/MANUAL.md#supported-aligners))
- With STAR, align with `--sjdbScore 0 --outFilterMultimapScoreRange 2`, so an unspliced reading competes
  with an annotated splice (the manual's input requirements explain why)

### 3. Inspect outputs

Outputs are Feather files; `--tsv` above also writes `.tsv` mirrors (or convert afterward with
`rigel export results/ --format tsv`).

```bash
head results/quant.tsv
head results/gene_quant.tsv
head results/nascent_quant.tsv
head results/loci.tsv
cat results/summary.json
```

### 4. Build a QC report (optional)

```bash
rigel report results/ -o results/report.html
```

Produces a single self-contained HTML QC file from the files `rigel quant` already wrote, so
reports can be built later and in bulk. Its charts need the `[report]` extra (see
[Installation](#pypi)).

The six subcommands are `rrna` (adds the ribosomal RNA genes an annotation lacks), `index`, `quant`, `sim` (a small
synthetic scenario from a YAML file), `export` (Feather to TSV or Parquet) and `report`. `rigel --version` prints the
version; `rigel -v <subcommand>` (`--verbose`) enables DEBUG-level logging. See
[docs/MANUAL.md](https://github.com/mkiyer/rigel/blob/main/docs/MANUAL.md) for every flag.

---

## Output files

| File | Description |
|------|-------------|
| `quant.feather` / `quant.tsv` | Transcript-level abundance table (one row per annotated transcript; nascent RNA is in `nascent_quant`) with `count`, `count_unambig`, `count_em`, `count_spliced`, `tpm`, `tpm_total_rna`, effective lengths, and per-transcript QC columns |
| `gene_quant.feather` / `gene_quant.tsv` | Gene-level aggregates derived from transcript estimates |
| `nascent_quant.feather` / `nascent_quant.tsv` | Nascent RNA: one row per synthetic span Rigel adds to model the unspliced RNA of multi-exon transcripts (read overlapping spans per gene) |
| `loci.feather` / `loci.tsv` | Per-locus EM summary |
| `summary.json` | Library protocol, strand specificity, per-category fragment-length summary statistics, the calibration scalars, alignment counts, and global quantification totals |
| `fragment_lengths.feather` | Raw per-bin fragment-length histograms, tidy `(category, length, count)` |
| `calibration_track.feather` / `.bedgraph` | Per-region gDNA solution; the bedGraph is a genome-browser track (IGV / UCSC) |
| `config.yaml` | Resolved run configuration (parameters, I/O paths). Rerun with `rigel quant --config config.yaml` |
| `report.html` | Optional self-contained QC report, built by `rigel report` (see step 4) |
| `locus_stats.feather` | Optional per-locus statistics, emitted only with `--emit-locus-stats` |
| `--annotated-bam PATH` | Optional annotated BAM with per-fragment assignment tags (a second BAM pass); the same records as the input, collated |

`tpm` is normalized over annotated transcripts only; `tpm_total_rna` normalizes over all RNA
(annotated and nascent) and is comparable to `nascent_quant`'s `tpm_total_rna`.

---

## How it works

Rigel runs one native BAM pass feeding three stages: **scan**, **calibrate**, and **quantify**.

```
FASTA + GTF ──▶ rigel index ──▶ regions / boundaries partition + transcript tables
BAM ──▶ 1. scan       C++ single pass: resolve fragments, train the strand and fragment-length
                      models, buffer the ambiguous fragments, tally per-region/boundary mass
    ──▶ 2. calibrate  split each region's unspliced mass into sense RNA / antisense RNA / gDNA
                      (strand tilt + neighbour messages + a gDNA-density prior fitted from the
                      library) ──▶ two Dirichlet scalars per locus
    ──▶ 3. quantify   per-locus EM (VBEM or MAP-EM, SQUAREM, C++ thread pool across and within loci) with one
                      component per transcript row plus one gDNA component ──▶ counts, TPM
```

A spliced fragment is certified RNA, so calibration's problem is the unspliced mass. Its
result enters the EM as a prior that a decisive locus likelihood can override. The design and
its rulings are in [docs/DESIGN.md](https://github.com/mkiyer/rigel/blob/main/docs/DESIGN.md); the derivations are in
[docs/EQUATIONS.md](https://github.com/mkiyer/rigel/blob/main/docs/EQUATIONS.md).

---

## Documentation

| Document | Description |
|----------|-------------|
| [docs/MANUAL.md](https://github.com/mkiyer/rigel/blob/main/docs/MANUAL.md) | The user manual: input, commands and options, outputs, what Rigel gets wrong |
| [docs/DESIGN.md](https://github.com/mkiyer/rigel/blob/main/docs/DESIGN.md) | What is built, and the rulings behind it |
| [docs/EQUATIONS.md](https://github.com/mkiyer/rigel/blob/main/docs/EQUATIONS.md) | The derivations the implementation depends on |
| [docs/SUCCESS.md](https://github.com/mkiyer/rigel/blob/main/docs/SUCCESS.md) | How performance is judged, and the instruments that measure it |
| [docs/TESTING.md](https://github.com/mkiyer/rigel/blob/main/docs/TESTING.md) | The benchmark panels, how to build them, and what the test suite can judge |
| [docs/ROADMAP.md](https://github.com/mkiyer/rigel/blob/main/docs/ROADMAP.md) | The current state and ranked view of what is next |
| [Issues](https://github.com/mkiyer/rigel/issues) | Open problems, and what was refused (closed as not planned) |
| [docs/TRAPS.md](https://github.com/mkiyer/rigel/blob/main/docs/TRAPS.md) | Mistakes already made, as named rules |
| [docs/PUBLISHING.md](https://github.com/mkiyer/rigel/blob/main/docs/PUBLISHING.md) | Release workflow for PyPI and Bioconda |

---

## Citing Rigel

If you use Rigel in research, cite the repository for now:

> Iyer MK. Rigel: Bayesian RNA-seq quantification with joint mRNA, nascent RNA,
> and genomic DNA modeling. 2026. https://github.com/mkiyer/rigel

---

## License

Rigel is distributed under the [GNU General Public License v3.0](https://github.com/mkiyer/rigel/blob/main/LICENSE).

---

## Development

```bash
conda activate rigel
pip install --no-build-isolation -e ".[dev]"   # rebuild after any src/rigel/native/ change
python -m pytest tests/ -q
ruff check src/ tests/ scripts/ && ruff format src/ tests/
```

