# Rigel User Manual

This is the user's reference for Rigel: how to install it, what it needs as input, its six commands (`rrna`, `index`,
`quant`, `sim`, `export`, `report`) option by option, every output file and its columns, what calibration produces and
its settings, recipes for common runs, and what Rigel gets wrong ([Known limitations](#known-limitations)). It does not
explain the statistical model or why the design is the way it is: the derivations are in `docs/EQUATIONS.md`, the design
and its rulings in `docs/DESIGN.md`. `rigel <subcommand> --help` is always the authoritative list of options.

Rigel counts RNA-seq fragments per transcript and separates RNA from genomic-DNA contamination (gDNA). It takes a BAM
that is grouped by read name and writes the abundance of every transcript, gene and locus.

Words used throughout:
- a **fragment** is one read pair;
- **nascent RNA** is RNA that is not spliced yet, introns included;
- a library is **captured** if probes pulled its exons out before sequencing, as for an exome or a panel, and it **keeps
  its strands** if its reads show from which strand of the DNA the RNA was copied;
- the **background** is the density of gDNA where nothing was captured;
- **calibration** estimates how much of a library is gDNA, and where. It runs before the **EM** (expectation
  maximisation), which shares out the fragments that fit several transcripts, or gDNA as well, one **locus** (genes that
  overlap or share reads) at a time.

---

## Installation

### Bioconda (recommended)

```bash
conda install -c conda-forge -c bioconda rigel
```

### PyPI

```bash
pip install rigel-rnaseq
```

The PyPI package name is `rigel-rnaseq`. The CLI command, import name,
GitHub repo, and Bioconda package are all `rigel`.

### From source

```bash
git clone https://github.com/mkiyer/rigel.git
cd rigel
mamba env create -f mamba_env.yaml
conda activate rigel
pip install --no-build-isolation -e .
```

The charts in `rigel report` need the optional `[report]` extra (`pip install 'rigel-rnaseq[report]'`,
or `conda install -c conda-forge vl-convert-python`); everything else works without it.

Verify the install, and note the two global flags that go before the subcommand:

```bash
rigel --version          # print the installed version and exit
rigel -v quant ...       # -v / --verbose: DEBUG-level logging for any subcommand
```

---

## Input requirements

### Reference

- **Supported organisms (0.9.0):** Rigel supports **spliced eukaryotes** with mostly non-transcribed intergenic DNA
  (vertebrates, insects, nematodes, plants, and intron-bearing fungi). **Bacteria and other prokaryotes are unsupported
  in 0.9.0** ([issue #172](https://github.com/mkiyer/rigel/issues/172)): intronless operon genomes lack splice junctions
  (preventing strand and RNA fragment-length learning), silent intergenic spaces, and exon–intron boundaries (see
  [Small genomes and references](#small-genomes-and-references))
- Genome FASTA. Rigel writes its `.fai` index beside it if there is none, so that folder must then be writable, and
  refuses an index that does not fit the file (`samtools faidx` makes it anew). Repeats may be in lower case. Do not
  align to a genome that has them written as `N` (Ensembl's `dna_rm`), for reads from a repeat are lost there
- Gene annotation GTF (GENCODE format recommended; `exon` records required). Two exons of a transcript with fewer than
  four bases between them are read as one, those bases included. Annotations write a frameshift so (OAZ1, PEG10), or a
  base that the genome has and the RNA lacks (RefSeq). A gap of four bases or more is an intron, even where every read
  runs straight through it, as reads of worm RNA do through gaps of 11 to 35 bases in Ensembl's annotation. Such reads
  then count for another transcript or as unspliced. Where yours show no splice, join the two exons in the GTF
- The genes of ribosomal RNA in it. Most annotations, GENCODE among them, lack most of them, and `rigel index` then
  refuses. `rigel rrna` adds them ([rigel rrna](#rigel-rrna))
- Every transcript on `+` or `-`: `rigel index` refuses one with strand `.` or `?` (StringTie writes `.` for a
  transcript it could not strand), and `--gtf-parse-mode warn-skip` drops it with a warning
- Every exon with a `gene_id`: `rigel index` refuses one without, and `--gtf-parse-mode warn-skip` drops it with a
  warning
- Both modes accept trailing whitespace after the ninth GTF column. Extra nonempty columns remain invalid.
  In `warn-skip`, an exon with intact `gene_id` and `transcript_id` can survive an empty attribute, a bare
  flag or an unquoted multiword optional value. Broken quotes or damaged identifiers still invalidate the line.
  Rigel logs the first five examples of each problem (ignored attributes, skipped lines or skipped exons)
  and summarizes further occurrences. The limit affects only logging.
- Every gene on one strand per reference. After resolving multiple references, `warn-skip` drops all
  transcripts of any gene still spanning both strands and warns. To quantify both strands, supply distinct
  gene identifiers.
- Every gene on one reference: `rigel index` refuses a `gene_id` whose transcripts sit on more than one (a
  pseudoautosomal gene annotated on X and Y under one id, or a gene repeated on an alternate contig or a patch), since
  the annotation does not state which copy is the gene's own. `--gtf-parse-mode warn-skip` keeps the copy on the longest
  reference, the earlier in the FASTA among equals, and its warning names the first five such genes, the reference kept
  and those dropped. A dropped copy's transcripts are not in the index: where nothing else is annotated, an unspliced
  alignment there can only be gDNA and a spliced one is dropped (a read pair with another alignment keeps it). To
  quantify every copy, give each its own `gene_id`, or use a genome without alternate contigs
- Optional: an **alignable Zarr store** built by the companion `alignable` tool for the
  same genome + aligner, which tells how often a read pair is placed back. The index records it; no result depends on
  it yet (see [Mappability](#mappability))

### BAM

- **Paired-end** — the scan stops at the first unpaired record. Rigel pairs a read pair's alignments itself, for any
  aligner: each alignment of R1 is tried with each alignment of R2, and STAR's `HI` tag is not read. A pairing is used
  only if the two mates can be one molecule:
  - they lie on one reference and on opposite strands, their 5' ends facing each other once each 5' soft clip is walked
    back (a mate may run past the other's 5' end, as when a read was trimmed there);
  - the fragment is 1 to `max_frag_length` bases long, along the genome, or along one annotated transcript that overlaps
    both mates and holds every junction they show;
  - if it is spliced, one annotated transcript that overlaps both mates holds every junction, and neither mate holds a
    base that the other skips.

  One spliced mate is enough. A pair without a junction in either read whose gap could hold an annotated intron
  (`spliced_implicit`) may be spliced RNA, unspliced RNA or gDNA, and Rigel weighs the three. Rigel does not assemble
  transcripts: an alignment with a junction that no transcript has, or with junctions that no one transcript joins, is
  neither RNA it can place nor gDNA. Where too few bases are left to splice, an aligner runs the read on into the
  intron, and Rigel takes those bases for the next exon's only as far as that exon begins with the same ones. That costs
  some spliced RNA ([Known limitations](#known-limitations)). An alignment that fails is dropped. A read pair left with
  none is withheld, counted in `summary.json` and written to the annotated BAM as unresolved
- **Name-sorted or collated** — a BAM whose header says `SO:coordinate` is refused, since its mates are not adjacent.
  One sorted by coordinate whose header does not say so, or one whose mates were removed record by record, shows as read
  pairs lacking a mate their records call mapped (FLAG 0x8 unset): `rigel quant` warns with their count, and reads each
  such pair without its mate. STAR's unsorted output is grouped by read name with one exception: a multimapping read
  pair that STAR writes as chimeric within the BAM (`--chimOutType WithinBAM` with `--chimMultimapNmax`) can have its
  alignments written far apart, and Rigel then reads it as two read pairs. It is rare (one read pair in the 160 million
  of our simulated benchmark), but collate STAR's output first (`samtools collate`)
- **PCR duplicates** — Rigel does not look for duplicates. Where a BAM marks them it leaves out every read pair that
  carries the flag (`--no-keep-duplicates`, the default), and counts them in `summary.json`
  (`read_pairs.excluded_duplicates`). One flagged record leaves out the whole read pair, at every place it aligns to, as
  one that failed quality control (`0x200`) does. So the flag that `samtools markdup` sets on the primary alignment of
  each mate alone is enough. Read pairs without the flag count as separate molecules
- **Aligned to the index's genome** — references are matched by name: a BAM none of whose references is in the
  index, or one holding a reference at another length, is refused; references beyond the index (decoys,
  alternates, spike-ins) are named in a warning, and an alignment there is dropped, since Rigel can place nothing
  outside its index: a read pair with another alignment keeps it, and one with none is withheld, counted in
  `summary.json` (`off_index`) and in no pool
- **Complete** — a truncated or corrupt BAM is refused, never quantified on the records read before the damage. Keep the
  reads that lie between the genes too, because Rigel measures the gDNA there. If they were taken out, as `samtools view
  -L genes.bed` does, most of an unstranded library's gDNA is counted as nascent RNA, and no warning says so (9,092 of
  295,629 gDNA pairs found in a simulated one)
- **Chimeric alignments are not quantified** — a read the aligner writes in pieces (its record carries `SA`, or its
  5′ end is hard-clipped, or it has a supplementary record) is no molecule Rigel can place: such an alignment is
  dropped, a read pair with another alignment keeps it, and one with none is withheld, counted in `summary.json`
  (`chimeric`). STAR with `--chimOutType WithinBAM` writes a chimeric read in place of its linear alignment; with
  `--chimOutType Junctions` the BAM keeps the linear alignment and the chimeric junctions go to their own file. STAR's
  mate merging (`--peOverlapNbasesMin`) merges two mates on a chance 10-base match, and can write an ordinary pair as
  a chimera
- **Short-read limits.** Rigel drops a candidate alignment if the two mates together exceed 65,535 aligned bases after
  merging overlaps, 65,535 edits (summed `NM`), or 65,535 soft-clipped bases. A deletion (`D`) contributes to the
  aligned length. A skipped intron (`N`) does not. Check `fragment_stats.hits_rejected.oversized` in `summary.json`.
  Other usable alignments of that pair still count. The longest fragment is 1,000 bases. Only Python can set it
  (`BamScanConfig.max_frag_length`), and raising it does not raise these limits.
- **Multimappers from the alignments present** — a read pair's multiplicity is its usable alignments, whatever the value
  of its `NH`, and `NH` is read only to find a truncated output: a read pair whose largest `NH` exceeds the records
  reported for a mate was truncated by the aligner, or written in two places in an output that is not collated (counted,
  and warned of: STAR reports every alignment with `--outSAMmultNmax -1`). The reading of capture relies on it, for at
  the ends of the exons it counts only unspliced fragments that fit one place
- **An `NM` tag on every record**, its edit distance (STAR writes it with `--outSAMattributes NH HI AS nM NM`). A
  multimapper's alignments are distinguished by their sequence: each mismatch and each soft-clipped base priced at the
  library's own mismatch rate, which Rigel reads on its unique unspliced alignments (`summary.json`'s
  `fragment_stats.mismatch_rate`). The same rate prices a read that runs into an intron against the transcript that
  splices it out. A record without `NM` has unknown mismatches: its bases are left out of the rate, and on a
  multimapper's alignment it reads as 0 edits, which can favor it over an alignment whose mismatches are known, so
  such records are counted and warned of. A library with no `NM` at all has no rate: no alignment's sequence is
  priced, and each base of a read's run into an intron that the exon across does not share is priced as overhang
  (`--overhang-alpha`). Records of one alignment that disagree on `NM` are read with the largest
- **Splice-junction strand tags** are recommended for stranded libraries. Rigel reads `XS` from HISAT2
  or STAR with `--outSAMstrandField intronMotif` and `ts` from minimap2. In `auto` mode, an untagged fragment
  can also train the strand model when all transcripts holding its observed junctions agree on the strand.

**Recommended STAR settings.** Beside the tags above, align with `--sjdbScore 0` and `--outFilterMultimapScoreRange 2`
(STAR 2.7.11b). STAR's defaults give an annotated junction a bonus (`--sjdbScore 2`) and report only the alignments
within 1 point of the best, so a genomic-DNA read that a junction happens to fit can be written spliced with its
contiguous alternative left out, and Rigel never sees it. With these two settings an unspliced reading competes with an
annotated splice, every alignment within 2 points of the best is reported, and Rigel weighs them: expect more read pairs
to be multimappers. Keep STAR's local alignment, its default. With `--alignEndsType EndToEnd` a read that ends a base or
two behind a junction is written into the intron, mostly as mismatches, and does not count as spliced: 1.6 % of the
spliced pairs of a simulated library, where it is 0.03 % with local alignment.

Name-sort an existing BAM:

```bash
samtools sort -n -@ 8 -o sample.namesorted.bam sample.bam
```

---

## Quick start

```bash
# Step 1: Add the ribosomal RNA genes that the annotation lacks (once per genome + annotation).
rigel rrna --fasta genome.fa --gtf annotation.gtf -o annotation_with_rrna.gtf

# Step 2: Build index (once per genome + annotation).
#   --no-mappability opts out of the alignable Zarr store, which no result
#   depends on yet (see Mappability below).
rigel index \
    --fasta genome.fa \
    --gtf annotation_with_rrna.gtf \
    --no-mappability \
    -o index/

# Step 3: Quantify
rigel quant \
    --bam sample.namesorted.bam \
    --index index/ \
    -o results/sample/ \
    --threads 8 \
    --seed 42

# Step 4: Inspect outputs
rigel export results/sample/ --format tsv    # optional: feather -> TSV
head results/sample/quant.tsv
cat results/sample/summary.json
```

---

## Commands

Rigel has six subcommands: `rrna`, `index`, `quant`, `sim`, `export` and `report`.

### rigel rrna

Adds the ribosomal RNA genes that an annotation lacks. Run it before `rigel index`:

```bash
rigel rrna --fasta genome.fa --gtf annotation.gtf -o annotation_with_rrna.gtf
rigel index --fasta genome.fa --gtf annotation_with_rrna.gtf --no-mappability -o index/
```

Ribosomal RNA is most of the RNA in a cell. Its genes lie in the genome in copies of one repeat, and most annotations
lack them, or hold only some. A fragment of it then has no transcript to belong to, and Rigel counts it as gDNA or as
the nascent RNA of a gene that spans the repeat. Of 2 million read pairs of K562 total RNA (real), whose own gDNA is far
below 1 %, 86,399 are counted as gDNA and 582,998 as nascent RNA with GENCODE alone, and 39,849 and 224,281 with the
genes added. So `rigel index` refuses an annotation to which this command would add a gene for 18S, 5.8S or 28S, and
names the first five places. Both use one test, so an annotation that this command has written is accepted.

**Where the genes come from.** Rigel locates them in your own genome. You name no species and no sequence, and nothing
is downloaded. It searches the genome for four short sequences, two of the 18S and two of the 28S, that are the same
base for base in human, mouse, chicken, frog, fly, worm, yeast and Arabidopsis (`CONSERVED` in `src/rigel/rrna.py`). One
of the four is enough to find a copy. That is how one command serves animals, plants and fungi: each of 46 others looked
up in GenBank has at least one of them unchanged and most have all four, zebrafish, sea urchin, honey bee, rice, maize,
fission yeast and Neurospora among them. Where each RNA begins and ends is then read by lining the copy up with a whole
unit. For this alone the package carries two units, human's and mouse's (GenBank KY962518.1 and BK000964.3, in
`src/rigel/data/ribosomal_units.fa`). For another species you can give its own with `--units` (below).

**If your annotation has the genes already,** you need not run it. `rigel index` finds them and goes on. If you run it
all the same, it reports that every gene is there and writes the annotation unchanged. If it has only some, it gets the
others, and those it has stay as they are. An RNA has its gene where exons cover its middle and those of the four
sequences that lie in it, whatever the gene is called. So one that runs from 18S to 28S, as that of the 45S precursor
does, passes for all three, and none is added beside it. Their fragments are then counted for that gene and, in a
library without strands, for the one on the opposite strand. Both commands and every run warn of it, but not where 5.8S
alone has no gene of its own, nor of a precursor in several exons, such as RDN37-1 in Ensembl's yeast. For counts of
18S, 5.8S and 28S take that gene out of the annotation first.

| Flag | Default | Description |
|------|---------|-------------|
| `--fasta` | required | Genome FASTA, plain or packed with `bgzip`. NCBI and Ensembl ship genomes packed with plain `gzip`: unpack those first |
| `--gtf` | required | Annotation GTF of the same genome, plain or gzipped, with the genome's own sequence names |
| `-o`, `--output` | required | The annotation to write (gzipped if it ends in `.gz`); refuses overwriting an existing non-empty file or a Rigel run/index product |
| `--units FASTA` | human and mouse | The ribosomal unit of another species (below) |
| `--sense-only` | off | Leave out the gene on the strand opposite each copy |

**What it adds.** Each copy gets up to five genes of one exon: `45S-rRNA-N` over the whole unit with its spacers,
`18S-rRNA-N`, `5.8S-rRNA-N`, `28S-rRNA-N`, and `rRNA-N-antisense` over the opposite strand. `N` is the copy's place in
the genome. Where the annotation already uses such a name for another copy, the numbers go on from its last. GRCh38 with
GENCODE gets 32 genes at 8 copies, CHM13 1,109 at 224. It takes about 140 seconds and 1 GB on a human genome.

**The gene on the opposite strand** holds no ribosomal RNA, which is transcribed from one strand only. Kits that deplete
ribosomal RNA use probes antisense to it, and leftover probe is sequenced with the library. In K562 total RNA prepared
with the Ribo-Zero Magnetic Kit (ENCODE ENCLB053ZZZ, SRR3192412), 204,861 of the 264,085 read pairs at the repeats come
from the opposite strand, but only 14 of the 9,244 in the spacers before the 28S, which antisense transcription, DNA or
strand errors would cover as well. Without the gene, leftover probe is counted as gDNA and takes ribosomal RNA with it,
so keep the gene for libraries of total RNA. An index without it is built with a warning, which every run on it repeats.
A library that was not depleted with antisense probes has no such fragments. If you have no other libraries,
`--sense-only` leaves the gene out.

**Other species.** The farther a species is from human and mouse, the less of a copy lines up with their units. In other
vertebrates only the spacers at both ends stay without a gene, though at most copies in chicken and zebrafish the 5.8S
has none of its own. In insects, worms, fungi and plants one gene runs from the 18S to the 28S, up to 330 bases short of
either end, the 28S's own gene holds about a third of it, and the 5.8S has none of its own. The command warns when no
copy lines up from end to end. For whole genes give it the species' own unit with `--units`: a FASTA of the sense
strand, from the start of the precursor to its end, whose header gives the positions of the RNAs, counted from 1:

```
>yeast 18S=701-2500 5.8S=2862-3019 25S=3252-6647
```

GenBank's `701..2500` is read too, and 25S and 26S are read as 28S. Run it on the original annotation, not on the first
result.

**Genomes that hold only pieces of the repeat,** such as mouse GRCm39, give most ribosomal RNA no place to align to. Add
the species' unit to the genome FASTA as one more sequence before aligning (GenBank KY962518.1 bases 1 to 13,332 for
human, BK000964.3 bases 1 to 13,403 for mouse), make its `.fai` index anew, and give the aligner, `rigel rrna` and
`rigel index` that same FASTA.

**What it does not do.** It does not look for 5S, mitochondrial, chloroplast or bacterial ribosomal genes. A copy cut
off before the first of the four sequences is not found (1 of 225 in CHM13). Some single-celled parasites, trypanosomes
and Giardia among them, have none of the four, and their copies are not found.

### rigel index

Builds the reference index from a genome FASTA and GTF. Run once per
genome/annotation combination; the index is shared across all samples.

```bash
rigel index --fasta genome.fa --gtf annotation.gtf --alignable-zarr alignable_output/ -o index/
```

| Flag | Default | Description |
|------|---------|-------------|
| `--fasta` | required (CLI or `--config`) | Genome FASTA (its `.fai` index is made if it is missing) |
| `--gtf` | required (CLI or `--config`) | Annotation GTF (GENCODE recommended; `exon` records required) |
| `-o`, `--output-dir` | required (CLI or `--config`) | Output directory for index files. Give it one of its own: a file there with the name of an index file, such as `transcripts.tsv` or `manifest.json`, is replaced, or removed with `--no-tsv` |
| `--alignable-zarr PATH` | — | Alignable output directory or packaged store built for the same genome and aligner. The index takes from it how often a read pair of each region and boundary is placed back, at each read length of the store (see Mappability below). Required unless `--no-mappability` is set. Rigel checks the store before writing. An unreadable or incomplete store, a reference length mismatch, or no overlap with FASTA reference names stops the build and leaves an existing index in place. |
| `--mappability` / `--no-mappability` | on | `--no-mappability` opts out of the alignable store explicitly (synthetic genomes, stranded-only benchmarks); the index then records no mappable share, and no result differs. Mutually exclusive with `--alignable-zarr`. `--mappability` overrides `no_mappability: true` in `--config`. |
| `--ref-groups TSV` | — | Two columns, `ref<TAB>group`, that put every reference of the FASTA into a group of its own calibration, for an index of several genomes ([Reference groups](#reference-groups)). Default: one group. |
| `--end-tolerance N` | `20` | Multi-exon transcripts whose start and end sites each lie within N bp of another's share one synthetic span, the nascent RNA they model, transitively; no span is made equal to a single-exon transcript within N bp of it (a single-exon transcript is its own nascent RNA) |
| `--config FILE` | — | YAML config: the same keys as these flags, with underscores, at the top level or in an `index:` block. The two switches are `no_tsv` and `no_mappability`. CLI flags override it. See [YAML configuration](#yaml-configuration). |
| `--collapse-duplicate-transcripts` / `--no-collapse-duplicate-transcripts` | off | Collapse transcripts sharing identical exon coordinates (keeps the lexicographically-smallest ID; `transcript_aliases` maps each collapsed ID to the one kept). Default: fail with a report. Useful for GENCODE, which has a few byte-identical annotations. |
| `--allow-missing-rrna` / `--no-allow-missing-rrna` | off | Build even if the annotation has no gene over 18S, 5.8S or 28S at a copy of the ribosomal repeat in the genome. That RNA is then counted as gDNA and as nascent RNA, so use this only for libraries without ribosomal RNA. Every run on such an index warns. Default: refuse after about two minutes on a human genome, naming the first five places and the command that adds the genes ([rigel rrna](#rigel-rrna)). |
| `--gtf-parse-mode {strict,warn-skip}` | `strict` | Both modes accept trailing whitespace and join adjacent exons. `strict` fails on malformed records. `warn-skip` warns and skips unparseable lines, reversed coordinates, exons missing required IDs, inconsistent or overlapping exons, unstranded transcripts and transcripts outside the reference. It can recover damaged optional attributes, keeps the longest reference for a gene on multiple references, then drops any gene still on both strands. See [Reference](#reference) for the exact rules. |
| `--feather-compression {lz4,zstd,uncompressed}` | `lz4` | Feather compression for index files |
| `--tsv` / `--no-tsv` | on | Write TSV mirrors of the index files |

**Index artifacts** (Feather, plus `.tsv` mirrors unless `--no-tsv`):
`transcripts`, `intervals`, `ref_lengths`, `sj`, `transcript_aliases` (`dropped_t_id → kept_t_id` for every
transcript `--collapse-duplicate-transcripts` folded into an identical one; empty otherwise),
`unobservable` (the gaps of the genome) and `mappability` (each region's and boundary's mappable share at every read
length of the store, for both see Mappability below), `manifest.json`, and the two
calibration partitions — `regions.feather` (the genome partition into intergenic / intron / exon
pieces) and `edges` (the contiguous and splice-junction boundaries between those pieces). `sj.feather` holds
each annotated junction's transcripts and, on either side, its microhomology (the bases the exon shares with the
intron's far end) and the 32 bases on each side of both of its ends. `transcripts` holds a SHA-256 of each annotated
transcript's spliced sequence, which identical transcripts share. The on-disk format is version 16;
`rigel quant` refuses an index of any other version, so an index built by 0.9.0 or before is rebuilt with `rigel index`.

Use a fresh versioned directory for each shared reference, outside the alignable store. Do not change the FASTA, its
`.fai`, the GTF or the store during the build. Before it writes, Rigel compares every file of theirs with what it read,
and stops if one changed or if another build finished in the same directory meanwhile. The names of the index files, TSV
mirrors included, are Rigel's own in that directory: a rebuild replaces them, and one with `--no-tsv` removes old
mirrors. It refuses to build into an existing `rigel quant` directory (`summary.json`), to replace an unrelated
non-Rigel `manifest.json`, or to replace a build input, a link or anything else that is no ordinary file.

During the FASTA pass over unique splice junctions, `rigel index` also checks whether any gene has strictly more unique
introns carrying canonical opposite-strand splice motifs (`CT..AC` / `CT..GC` on `+`, `GT..AG` / `GC..AG` on `-`) than
annotated-strand motifs. Flagged genes are warned of and recorded under `wrong_strand_genes` in `manifest.json` without
altering or dropping any transcript.

`manifest.json` is written last, so a directory without it holds no complete index and has to be rebuilt.

### rigel quant

Runs the full single-pass pipeline: BAM scan → calibration → per-locus EM.

```bash
rigel quant \
    --bam sample.namesorted.bam \
    --index index/ \
    -o results/ \
    --threads 8 \
    --seed 42
```

Every flag is also documented by `rigel <subcommand> --help`.

**Input / output**

| Flag | Default | Description |
|------|---------|-------------|
| `--bam PATH` | — | Name-sorted or collated paired-end BAM. STAR (with the [recommended settings](#bam)), HISAT2, and minimap2 are supported ([commands](#supported-aligners)). A read pair's multiplicity is its usable alignments; `NH` is read only to find a truncated output. |
| `--index DIR` | — | Directory of `rigel index` files |
| `-o`, `--output-dir DIR` | — | Output directory for results |
| `--config FILE` | — | YAML config (same keys as CLI options, underscored). CLI flags override it. See [YAML configuration](#yaml-configuration). |
| `--annotated-bam PATH` | — | Write an annotated BAM with per-fragment assignment tags (requires a second BAM pass) |
| `--tsv` / `--no-tsv` | off | Also write `.tsv` mirrors of the quant tables |

**Alignment options**

| Flag | Default | Description |
|------|---------|-------------|
| `--include-multimap` / `--no-include-multimap` | on | Include read pairs with more than one usable alignment; off, each is excluded, counted (`read_pairs.excluded_by_option`) and written to the annotated BAM as dropped (`ZF` 0x80) |
| `--keep-duplicates` / `--no-keep-duplicates` | off | Keep read pairs marked as PCR/optical duplicates. Off, a read pair one of whose records carries the flag is left out whole |
| `--sj-strand-tag TAG [...]` | `auto` | Splice-junction strand tag. `auto` reads `XS` and `ts` on every spliced record. An alignment whose two tags disagree contradicts itself and is dropped. Only `auto` uses unanimous annotation for untagged fragments. Name `XS` (HISAT2, or STAR with `--outSAMstrandField intronMotif`) or `ts` (minimap2) to read only that tag, both to take the first present on each record (`XS ts`, either order), or `none` to read no tag (the library is then quantified as unstranded). Any other value is refused. Keep `auto` unless one of the tags is wrong, above all for minimap2, which leaves many spliced records without `ts`: where a named tag is missing on spliced records, the log warns with their number. |

**Model parameters**

| Flag | Default | Description |
|------|---------|-------------|
| `--seed N` | `0` | Seed of the `sample` assignment's draw; another seed is another draw from the same posterior. |
| `--em-iterations N` | `1000` | Budget of at least one step. The EM runs up to `max(1, N // 3)` accelerated iterations (333 at the default) of two or three EM steps each, more where a proposal is shortened. Most loci converge first. |
| `--sequence-reference FASTA` | off | Report [identical transcript sequences](#identical-transcript-sequences) and bounds for gene counts. |
| `--rna-only-manifest JSON` | off | Experimental post-calibration gDNA exclusion for [external RNA controls](#external-rna-controls). |
| `--em-mode {vbem,map}` | `vbem` | `vbem` is variational Bayes, `map` maximum a posteriori. Both read calibration's priors. |
| `--assignment-mode {sample,fractional}` | `sample` | Post-EM fragment assignment. `sample` gives every fragment to one transcript (or gDNA), count first: each transcript's fractional count is rounded within its EM locus, then each fragment is drawn from its own posterior toward the transcripts still short of their count, so whole counts equal the rounded fractional counts (within one of each where that rounding cannot be reached). `fractional` keeps each fragment's posterior weights. |

**Performance**

| Flag | Default | Description |
|------|---------|-------------|
| `--threads N` | 0 (available CPUs) | Auto uses the Linux CPU affinity mask when available. Set an explicit budget on hosts without CPU binding. The scan shares it with BGZF decompression. Calibration and locus EM reuse it in turn. |
| `--scan-bgzf-threads N` | derived | BGZF decompression threads reserved from `--threads` during scan. The default divides the budget by the measured ratio — one decompression thread keeps about eight scan workers fed — so 4 threads spend none on it, 8 spend one and 16 spend two. `0` disables htslib threaded decompression. |
| `--scan-buffer-size GiB` | `2` | Memory for resident chunks. A new chunk that does not fit spills to disk. Use `0` to hold every chunk in memory. Budget separately for the workers (up to three chunks each), the spill writer (up to two chunks), the index, the second pass, calibration and EM. |
| `--tmpdir DIR` | system temp | Directory for buffer spill files |
| `--scan-fragments-per-chunk N` | `1000000` | Buffered fragments per scan chunk before the native scanner hands off to the Python buffer |
| `--scan-read-name-batch-size N` | `512` | (Advanced) Read-name groups per native scanner input-queue item |

**Advanced options**

| Flag | Default | Description |
|------|---------|-------------|
| `--em-convergence-delta D` | `1e-6` | SQUAREM requires both the change over the iteration and the final plain update into the accepted state to be smaller than `D`. Measured in L1 distance between normalized shares. |
| `--calib-refit-iters N` | `3` | Number of times calibration re-solves after refitting its population gDNA prior. `0` gives the prior-free first solve only, and with it no capture correction: no gDNA landscape is fitted, so every capture efficiency is 1. |
| `--sweep-block-slots N` | `1000` | Calibration's working set: the chain is solved one locus block at a time, the pieces between intergenic regions merged up to this many slots per block. Performance only — the result is the same for every value; smaller blocks use less memory per sweep. A piece longer than `N` is never split, so the longest one bounds the saving. |
| `--intron-departure-prior E` | `0.01` | The intron abundance model's departure prior, strictly between 0 and 1: the probability that a region's gDNA is not at the intergenic background. It caps the weight of the background against an intron's own strand evidence. See [The two settings](#the-two-settings). |
| `--overhang-alpha A` | `0.1` | Per-base overhang penalty in `[0,1]` for a read's bases that no exon of the transcript reads: past its ends, past the exon across a junction, or in an intron the read spans or lies inside. `0` = hard gate, `1` = no penalty. A read that runs into an intron from an exon is priced at the library's own mismatch rate instead, as far as the exon across reaches: each base that exon does not share costs the transcript one mismatch. A library with no mismatch rate (no record carries `NM`, or its `NM` per base is at or past 3/4) prices each such base at this penalty, its gate included. |
| `--pruning-min-posterior P` | `1e-4` | Drops a candidate whose likelihood is below this fraction of the best candidate's at the same alignment, in [0, 1). It is a likelihood ratio, not a posterior, and a limit on time and memory, not a part of the model. A multimapper's alignments are pruned each on its own, so every one stays in the EM. Lower keeps more candidates; `0` keeps all but candidates of practically zero likelihood, and takes up to nearly half as long again. |
| `--emit-locus-stats` / `--no-emit-locus-stats` | off | Write per-locus EM convergence profiling (iteration counts, timing, equivalence-class stats) to `locus_stats.feather` |

#### External RNA controls

Use `rigel quant --rna-only-manifest controls.json` only for dedicated spike-in contigs known to have no DNA in this
sample. Leave it off for controls of unknown purity, DNA controls, endogenous genes and genomic rRNA copies. The policy
is experimental. A mistaken declaration counts contaminating DNA as RNA. Without the option a small part of the controls
is counted as gDNA, 7,624 of 634,457 fragments in one library of archived lung (real; 0.8.3: 24,154), most of it where a
control has fragments of its other strand too.

Copy `sources.fasta.sha256` from the index's `manifest.json` into
`fasta_sha256` and list the exact contig names. This JSON example uses a
placeholder checksum.

```json
{
  "fasta_sha256": "0000000000000000000000000000000000000000000000000000000000000000",
  "contigs": ["ERCC-00002", "ERCC-00003"]
}
```

Each contig must have exactly one annotated single-exon transcript spanning
its full length. A listed control can be absent from the sample. Rigel rejects
a mismatched reference, duplicate names, a retained fragment with multiple
usable placements involving a control, or a control locus without an isolated
finite RNA explanation for every EM unit. Alignments missing from the BAM or
discarded at input cannot be checked. Include alternative alignments and
check sequence uniqueness before using the policy.

The restriction acts after calibration. It removes the gDNA candidate in the
selected EM loci, including in the optional BAM assignments. The upstream
genome-wide calibration track can still report DNA there. Normalized abundances
can change through their shared denominator. Both `summary.json` and
`config.yaml` store the resolved declaration. Replaying the saved configuration
does not depend on the original JSON file.

### rigel sim

Generates a small synthetic scenario for benchmarking and development: a random
genome, a GTF, simulated reads aligned with minimap2 and name-sorted with samtools
(both must be on `PATH`), and a ready-built index. The scenario is defined by a YAML file; the three CLI
numeric options provide defaults that the YAML overrides.

```bash
rigel sim --config scenario.yaml -o sim_out/
```

| Flag | Default | Description |
|------|---------|-------------|
| `--config FILE` | required | YAML scenario definition |
| `-o`, `--output-dir DIR` | required | Output directory for scenario artifacts. A file there with the name of one, such as `chr1.fa` or `annotations.gtf`, is replaced |
| `--genome-length N` | `5000` | Genome length in bases (overridden by YAML) |
| `--seed N` | `42` | Random seed (overridden by YAML) |
| `--num-reads N` | `1000` | Number of fragments to simulate (overridden by YAML) |

The YAML schema is what `sim_command` in `src/rigel/cli.py` reads: optional
top-level `name`, `ref_name` (default `chr1`), `genome_length`, `seed`,
`n_fragments`, the read-model keys `frag_mean`, `frag_std`, `frag_min`,
`frag_max`, `read_length`, `error_rate`, and a `genes` list of at least one gene. Each gene has
`gene_id`, `strand`, optional `gene_name` / `gene_type`, and a `transcripts`
list whose entries carry `t_id`, `exons` (0-based half-open `[start, end]`
pairs), and optional `abundance` (default 100) and `nascent_abundance` (nascent
RNA laid across the gene span, default 0). Any other key, at any level, is an error
reported before anything is written:

```yaml
genome_length: 5000
n_fragments: 1000
genes:
  - gene_id: g1
    strand: "+"
    transcripts:
      - {t_id: t1, exons: [[100, 300], [500, 700]], abundance: 100}
```

### rigel export

Converts a completed run's tables (its `.feather` products) to TSV or Parquet.
Useful as a post-processing step or when Parquet is preferred downstream. A
directory without `summary.json` holds no complete run and is refused, and no
file that `rigel quant` did not write is converted. The next `rigel quant` into
the directory removes these exports with the run's other products, so an export
never outlives the run it was made from.

```bash
rigel export results/sample/ --format tsv
rigel export results/sample/ --format parquet -o exported/sample/
```

| Argument / flag | Default | Description |
|-----------------|---------|-------------|
| `output_dir` (positional) | required | A completed `rigel quant` output directory (may be read-only when `-o` is given) |
| `-f`, `--format {tsv,parquet}` | `tsv` | Output format |
| `-o`, `--output` | `<output_dir>` | Destination directory for exported tables (required when `output_dir` is read-only). In-place reruns replace the run's own exported tables; in another directory, existing non-empty files (and symlinks or recorded inputs, including relocated ones) are refused before any table is written, while empty placeholders are filled. A file that appears at a table's name during the export is kept, and the export stops there |

### rigel report

Builds a single self-contained HTML QC report from a `rigel quant` output
directory. It reads only the files `quant` already wrote (`summary.json` plus the
companion tables — see [Output files](#output-files)), so reports can be built or
rebuilt later, in bulk, without re-quantifying. It reads only an output directory
that a `rigel quant` of the same summary schema wrote: a `summary.json` of another schema, or one
missing a key or a table the report reads, is refused as an error.

```bash
rigel report results/sample/                         # → results/sample/report.html
rigel report results/sample/ -o qc.html --title "Sample 42"
```

| Argument / flag | Default | Description |
|-----------------|---------|-------------|
| `output_dir` (positional) | required | A `rigel quant` output directory (must contain `summary.json`) |
| `-o`, `--output` | `<output_dir>/report.html` | Destination HTML path, not in the index. A file that is there already is replaced only if it is a report, or empty and no input of the run |
| `--title` | `Rigel QC · <sample>` | Document title |

The report covers alignment fates, fragment composition, the strand model, per-category fragment-length distributions,
the split of the fragments into annotated transcripts, nascent RNA, gDNA (EM) and intergenic gDNA (including the share
of annotated TPM and fragments held by transcripts with an effective length ≤ 10 bp), calibration's capture result
(three honest capture labels — `Seen on the exons`, `Seen in the RNA alone`, or `Not seen`, each at Bayes even odds
`0.5` — with `exons_raised` — chance exons are raised — beside how far gDNA's correction is applied, the
enrichment of gDNA and of RNA, and the gDNA bulk density), a genome-wide gDNA-density track, and a searchable
gene-expression table, in one offline file.

Without the `[report]` extra (see Installation) the report still builds, with every chart
omitted.

---

## Reference groups

An index can hold several genomes: human and mouse for a xenograft, or a host and what infects it. Their gDNA need not be
equally dense, and a sample may hold one alone. `rigel index --ref-groups groups.tsv` names which references belong
together, in two columns separated by a tab, the reference and its group:

```
chr1	human
chrM	human
mm_chr1	mouse
```

Every reference of the FASTA has to be there once. Blank lines, lines that start with `#` and a header `ref	group` are
skipped. Without the option all references are one group, and nothing differs.

Each group is then calibrated on its own references: its gDNA background, whether and how it was captured, and the cap on
its junctions. Strands and fragment lengths stay the library's. A locus that joins genes of two groups, by reads that fit
both, weighs gDNA at each place by its group's background. So a genome that the sample does not hold adds no gDNA, and no
count of the other's genes moves.

The transcript and gene tables gain `group`, `group_tpm` and `group_tpm_cond`, which are `tpm` and `tpm_cond` with a
million to each group. `tpm` stays over the whole library. `summary.json` gains `calibration.by_group`.

`rigel index` refuses a group that has no sequence between its genes, for it cannot show its gDNA, and warns where no
stretch between them is 1,000 bases long. Put a compact genome into its host's group, and spike-in controls into the
genome's, naming them to `rigel quant` with `--rna-only-manifest`. At run time, a group that holds fragments is calibrated
together with the others, with a warning, where its stretches of that length between genes hold no gDNA and too few bases for
that to mean anything: less than half a fragment would be expected on them. `background_from` in the summary names whose
background a group has.

## Mappability

Real genomes have places to which no read can be assigned. `rigel index --alignable-zarr` reads where they are from a
store that the companion tool `alignable` built for the *same* genome and aligner. It is not on PyPI or Bioconda yet:
install it from a checkout with `pip install -e /path/to/alignable`. With Alignable 0.4.1, pass its **output
directory**, which holds `mappability.zarr/` and its metadata, or the packaged `.zarr.zip` file, but not the inner
`mappability.zarr/`. Match its aligner index, parameters, read lengths and fragment lengths to the libraries being
quantified.

The index takes two things from the genome, and keeps them apart.

**The gaps.** The unobservable genome is the reference's gaps, its runs of 100 N or more, with a store or without.
Assemblies write 100 N where the length of a gap is not known, so a fragment over one has no known length. Wherever Rigel
divides a count by the number of places that a fragment could have come from, it leaves these bases out, and a read pair
whose molecule would cover one is withheld (`read_pairs.withheld.unobservable` in `summary.json`). One that a spliced
transcript explains, with the gap inside an intron, is kept and counts for the transcripts that skip it alone. A shorter
run is letters missing from sequence of known length. Aligners place read pairs over it, and its bases count as
observable. The human genome has 761 gaps and 333 shorter runs, and no exon of GENCODE 50 holds a gap.

**The mappable shares.** In a repeat of more copies than the aligner reports, a read pair is lost. The store tells, for each
region and for each boundary between two, which share of the pairs simulated there was placed back, at several read
lengths. The index records these shares. No result depends on them yet: corrected by them, the counts of real tissue came
out worse, not better. So an index built with a store and one built with `--no-mappability` give the same tables. A reference
that the store does not hold has no share, with a warning.

---

## YAML configuration

Any `rigel quant` option can be set in a YAML file via `--config`. Keys are the options' names with underscores (hyphens
are also accepted), but `bam_file` and `index_dir` for `--bam` and `--index`. A key that is not a `quant` option is an
error that lists the keys this version knows. Top-level keys override those inside a `quant:` or `index:` block, and an
option on the command line always overrides the YAML. Each run writes its resolved `config.yaml` to the output
directory.

`rigel index --config` reads the same way, its keys the `rigel index` flag names with underscores (`fasta`, `gtf`,
`output_dir`, `end_tolerance`, ...). One file can configure both commands: each reads its own block (`index:` or
`quant:`) and leaves the other's alone.

```yaml
# rigel.yaml
index:
  end_tolerance: 20         # bp; nascent spans whose ends lie this close are one
quant:
  threads: 16
```

```yaml
# rigel_params.yaml

# Library handling
include_multimap: true
keep_duplicates: false
sj_strand_tag: [auto]       # both tags on every record, and the annotation where there is none; keep it for minimap2

# EM algorithm (defaults are suitable for most libraries)
em_iterations: 1000
em_mode: vbem               # vbem | map
assignment_mode: sample     # sample | fractional

# Performance
threads: 16
seed: 42
```

```bash
rigel quant --bam sample.bam --index index/ -o results/ --config rigel_params.yaml --threads 4
rigel quant --config results/config.yaml     # rerun a completed analysis from its emitted config
```

---

## Output files

All outputs are written to `--output-dir`. Feather files (`.feather`) are
readable with `pandas.read_feather()` or `pyarrow.feather.read_feather()`.
Pass `--tsv` to also write `.tsv` mirrors, or convert afterward with
`rigel export`.

`summary.json` marks a complete run. A run first removes the previous run's `summary.json`, then every product and
export the previous run left, writes each file whole (to a hidden temporary name, then moved into place), and writes
`summary.json` last. A directory without it holds no complete run, which `rigel report` and `rigel export` refuse;
nothing of an earlier run survives beside a later one's, but for its annotated BAM, whose name is yours: delete it, or
ask for it again. It takes every file with the name of a product or an export for the previous run's, so keep no
`report.html` or `quant.tsv` of your own there. Only where the hidden file `.rigel.lock` is missing, which every run
leaves, also one that failed, does it not start beside such a file. `--annotated-bam` may not name any file the run
reads or writes (the input BAM, an index file, a genome or its `.fai`, or one of these products), directly or through a
link, nor a product in the directory of another run. An existing non-empty file at `--annotated-bam` is replaced only
when a run in this same directory wrote it there and nobody changed it since: every such BAM is on record, by path, size
and SHA-256 digest, in the hidden file `.rigel-annotated-bams.json`, which no run removes. Any other non-empty file
(including another sample's annotated BAM, an edited BAM, or a pre-0.9.0 annotated BAM) is refused before creating run
products. Remove the old file or choose another path, and give each sample its own output directory. Empty regular
placeholders are accepted. A workflow that removes the whole run directory before a rerun removes the record too, so
keep the BAM inside the directory or declare it as an output beside it.

`rigel quant` writes:

| File | Contents |
|------|----------|
| `quant.feather` | Per-transcript abundance: one row per annotated transcript, single-exon included |
| `gene_quant.feather` | Per-gene abundance, summed over each gene's annotated transcripts |
| `nascent_quant.feather` | Nascent RNA: one row per synthetic span Rigel adds to model a multi-exon transcript's unspliced RNA |
| `loci.feather` | Per-locus EM summary |
| `summary.json` | Run-level QC manifest + calibration scalars (`schema_version` 13) |
| `fragment_lengths.feather` | Raw fragment-length histograms, tidy `(category, length, count)` |
| `calibration_track.feather` | Per-region gDNA solution: `(ref, start, end, count_gdna, count_rna, gdna_density, fraction_gdna, unannotated_excess)` |
| `calibration_track.bedgraph` | Per-region gDNA density as a genome-browser track (IGV / UCSC) |
| `locus_stats.feather` | Per-locus EM convergence profiling — only with `--emit-locus-stats` |
| `config.yaml` | Resolved run configuration (reproducibility) |

Build the HTML report from all of the above with `rigel report`. `config.yaml` records every resolved option and path,
and `rigel quant --config results/config.yaml` repeats the run on the rigel version that wrote it, which its header
names. Another version refuses the file if it holds a key that this version does not know, and names those keys.

**How the outputs name RNA.** Every table, `summary.json` key and report label puts RNA in one of two
categories. **Annotated** RNA is RNA on a transcript of the reference annotation, single-exon transcripts
included: a single-exon transcript does not splice, so it is reported with the annotation. **Nascent** RNA is
RNA on the synthetic spans Rigel adds over the genomic extent of multi-exon transcripts to model their
unspliced RNA, introns included. Beside them, `gdna` is genomic DNA, `rna` all RNA, and `intergenic` a place:
a fragment no transcript or span overlaps. A `count` is fragments and a `fraction` a share.

### quant.feather / quant.tsv

Transcript-level abundance estimates: one row per annotated transcript, single-exon included. The
synthetic nascent spans are rows of `nascent_quant`.

| Column | Description |
|--------|-------------|
| `transcript_id` | Transcript ID |
| `gene_id` | Parent gene ID |
| `gene_name` | Gene name/symbol |
| `gene_type` | Biotype from GTF (e.g. `protein_coding`, `lncRNA`) |
| `ref` | Chromosome/contig |
| `strand` | Strand (`+` or `-`) |
| `start`, `end` | Genomic coordinates (0-based, half-open) |
| `length` | Spliced exonic length (bp) |
| `effective_length` | Length after fragment-length correction; the length `tpm` is normalised by, never contracted by capture |
| `em_effective_length` | Internal EM diagnostic: `effective_length`, with each position weighted by how strongly capture enriched it, on the scale of the library's uncaptured gDNA (`1`). Without capture (or at 0 % gDNA, where capture is not seen in gDNA) the two are nearly equal; when gDNA reveals capture, a captured transcript's value grows with the inferred enrichment and `capture_response.chance` (up to `gdna_capture_saturation` where RNA follows gDNA, capped at `junction_capture_cap` on splice junctions). Because its scale depends on the library's gDNA share and `chance`, do **not** divide `count` by `em_effective_length` to compare samples — use `count` (with library-size scaling such as DESeq2/edgeR) for cross-sample differential expression, or straight `tpm` (normalised by `effective_length`) for within-sample abundance |
| `locus_id` | Locus ID; `-1` if not placed in an EM locus |
| `nascent_id` | The transcript's synthetic nascent span, a row of `nascent_quant`; `"."` when it has none: a single-exon transcript, or a transcript whose span an annotated single-exon transcript covers, which reports that RNA as annotated on its own row |
| `is_basic` | True if the transcript has the GENCODE `basic` tag |
| `is_mane` | True if MANE Select or MANE Plus Clinical |
| `is_single_exon` | True for a single-exon transcript. It does not splice, so its RNA is annotated RNA like any other transcript's |
| `count` | Fragment count assigned to this transcript |
| `count_unambig` | Deterministically assigned fragment count |
| `count_em` | EM-assigned fragment count |
| `count_spliced` | Count assigned from hits with an observed annotated junction. For a multimapper each transcript uses its best hit, breaking ties by genomic start, end, count column and coverage weight in ascending order (§15.1 of EQUATIONS). |
| `count_own` | The part of `count` from fragments that no other annotated transcript could hold ([What `count_own` tells](#what-count_own-tells)). Never more than `count`, and over a gene's transcripts never more than the gene's `count_own` |
| `count_nascent` | Fragment count of the transcript's nascent span (`nascent_id`); `0` when it has none. Every transcript the span models repeats it, so never sum it over isoforms |
| `tpm` | Transcripts per million, over the annotated transcripts. It can depend on a few fragments of short RNAs ([Every library](#every-library)) |
| `tpm_cond` | TPM with each transcript's length taken given that a fragment of the library fits into it: `effective_length`, before its floor of 1, over the share of the library's RNA fragments that are no longer than the transcript (than its longest stretch without an unobservable base). Salmon and kallisto divide by nearly the same length, one base shorter. On transcripts longer than every fragment the two TPMs stand in the same proportions. On short RNAs `tpm_cond` is lower, and a few fragments weigh less. Which is nearer to the truth depends on how the short RNA was made ([Every library](#every-library)). `NaN` (an empty field in the TSV) where no fragment fits; such a transcript is left out of the sum |
| `tpm_total_rna` | TPM over all RNA, annotated transcripts and nascent spans together; comparable to `tpm_total_rna` in `nascent_quant` |
| `posterior_mean` | The EM's mean posterior for the transcript, Σp²/Σp over the fragments the EM weighed it for, p each fragment's posterior there (under `--assignment-mode sample` the fragments drawn to it). `NaN` (an empty field in the TSV) where the EM assigned it nothing: its fragments were all deterministic, it had none, or the EM gave it none |

Rigel uses compensated sums for fractional counts and for both terms of
`posterior_mean`. When checking a deep library, sum the full-precision columns
with `math.fsum` before comparing totals. The summary rounds counts for display.
Compare the sum of per-locus `count_gdna` to `quantification.count_gdna_em`.
The summary’s `count_gdna` also includes the intergenic assignments.

See [identical transcript sequences](#identical-transcript-sequences) for optional sequence groups.

### gene_quant.feather / gene_quant.tsv

Gene-level abundance, summed over each gene's annotated transcripts: a gene's RNA is its annotated
`count`. The nascent spans are gene-neutral (one span can model the transcripts of more than one gene),
so they are reported per span in `nascent_quant` and never attributed to a gene here.

| Column | Description |
|--------|-------------|
| `gene_id` | Gene ID |
| `gene_name` | Gene name/symbol |
| `gene_type` | Biotype from GTF |
| `ref`, `strand`, `start`, `end` | Gene genomic coordinates |
| `n_transcripts` | Number of annotated transcripts |
| `locus_id` | Primary locus assigned to the gene (highest-count transcript's locus, or `-1` if none) |
| `effective_length` | Abundance-weighted effective length, Σc / Σ(c/L) over the gene's transcripts (count c, effective length L); their unweighted mean for a gene with no count |
| `count` | Fragment count, the sum of the gene's annotated transcripts' counts |
| `count_unambig` | Deterministic fragment count |
| `count_em` | EM-assigned fragment count |
| `count_spliced` | Sum of the transcript-level spliced counts for the gene |
| `count_own` | The part of `count` from fragments that no transcript of another annotated gene could hold ([What `count_own` tells](#what-count_own-tells)) |
| `shares_with` | The `gene_id` of the other annotated gene that could hold most of the rest; of two alike the first by name; empty where there is none |
| `shares_count` | How many fragments of this gene's `count` the gene in `shares_with` could hold as well: at most `count - count_own`, and all of it where no third gene takes part |
| `tpm` | Gene-level TPM: the sum of the gene's transcripts' TPMs in `quant` |
| `tpm_cond` | The sum of the gene's transcripts' `tpm_cond` in `quant`, those without one left out; `NaN` (an empty field in the TSV) where none has one |

### nascent_quant.feather / nascent_quant.tsv

Nascent RNA, one row per synthetic span. Rigel merges the multi-exon transcripts whose start and end sites each
lie within `--end-tolerance` and adds one span over each merged extent, which holds the unspliced RNA, introns
included, of the transcripts it models. A single-exon transcript is its own nascent RNA: where an annotated
single-exon transcript lies within the tolerance of the extent, or contains it, Rigel adds no span: that transcript
models it, and its RNA is annotated, a row of `quant.feather`.

| Column | Description |
|--------|-------------|
| `nascent_id` | Span ID: `RIGEL_NASCENT_`, then the span's reference, strand (1 for `+`, 2 for `-`), start and end |
| `effective_length` | Effective length after fragment-length correction (the length TPM divides by) |
| `em_effective_length` | Internal EM diagnostic: capture-weighted effective length read by the EM (scale depends on gDNA share and `capture_response.chance`; do not use for cross-sample abundance — use `count` or `tpm_total_rna`) |
| `locus_id` | Locus containing this span |
| `count` | The span's own fragment count: its nascent RNA |
| `n_annotated` | Number of annotated transcripts the span models |
| `count_annotated` | Sum of those transcripts' fragment counts |
| `tpm_total_rna` | TPM over all RNA, annotated transcripts and nascent spans together; comparable to `tpm_total_rna` in `quant.feather` |

A span's coordinates are its row in the index's `transcripts` table; spans are gene-neutral, so they carry
no gene.

**Overlapping spans.** Rigel makes one span per merged extent, so a gene with several isoform
clusters carries several overlapping same-strand spans. The EM cannot distinguish overlapping spans,
so how their nascent RNA splits among them is arbitrary: read nascent RNA per gene, or per family of
overlapping spans, never per span. `quant.feather`'s `nascent_id` and `count_nascent` point each
transcript at its own span, so a transcript's `count_nascent` can read near 0 while an overlapping
span holds the family's fragments.

### loci.feather / loci.tsv

Per-locus EM summary. One row per connected component of overlapping
transcripts. Each locus is an independent EM subproblem with one component per annotated
transcript and nascent span, plus a gDNA component where `has_gdna`.

| Column | Description |
|--------|-------------|
| `locus_id` | Locus ID |
| `locus_span_bp` | Genomic span of the locus (bp) |
| `n_transcripts` | Number of annotated transcripts |
| `n_nascent` | Number of nascent spans |
| `n_genes` | Number of genes |
| `n_em_fragments` | Ambiguous fragments entering EM |
| `count_unambig` | Deterministic (splice-confirmed) count on the annotated transcripts, which bypassed the EM |
| `count_annotated` | Fragment count on the annotated transcripts, single-exon included: EM-assigned plus `count_unambig` |
| `count_nascent` | Fragment count on the nascent spans |
| `count_gdna` | gDNA fragment count from the locus EM |
| `count` | `count_annotated + count_nascent + count_gdna` |
| `fraction_gdna` | `count_gdna / count` |
| `count_gdna_prior` | Calibrated gDNA pseudocount of the locus EM's Dirichlet prior |
| `count_rna_prior` | Calibrated RNA pseudocount of the locus EM's Dirichlet prior |
| `has_gdna` | True if the locus has a gDNA component: some unspliced fragment in it can be gDNA |
| `gdna_em_effective_length` | Exposure-adjusted EM effective length of the locus gDNA component. The scales of `gdna_reference_scales` (`summary.json`), by which the EM also multiplies it, are left out |

### What `count_own` tells

Reads that fit two near-identical genes, as *SMN1* and *SMN2*, are shared out by the EM, and nothing in `count` shows it.
`count_own` is what stays with the gene however they are shared out. A gene whose `count_own` is far below its `count`
is to be read together with the one in `shares_with`. In `quant.feather` it says the same of a transcript against the
other transcripts, those of its own gene included.

- **It is certain among annotated genes, or transcripts, and no further.** A fragment in it may still be nascent RNA or
  gDNA that was taken for RNA of this gene.
- **A candidate is one that the scorer kept.** An alignment whose likelihood is under `--pruning-min-posterior` (`1e-4`) of
  the best at its place is dropped before the EM, and does not count as a competitor. At another setting `count_own`
  differs. A candidate that the EM gave nothing counts as one: that the EM chose the one gene whole does not make its
  reads certain.
- **Do not test `count_own > 0` under `--assignment-mode fractional`.** A share of a fragment can be as small as `1e-72`
  there. Compare it with `count`, or with a number of fragments that means something to you. Under `sample`, the
  default, it counts whole fragments.

### Identical transcript sequences

Add `--sequence-reference genome.fa` to any `rigel quant` run to compare every
retained annotated transcript, including zero-count copies on other genes or
chromosomes. Use the original genome FASTA. Before scanning reads Rigel checks
its SHA-256 against the index manifest, reads it one contig at a time without
using a FASTA sidecar, joins exons in genomic order and reverse-complements the
entire splice on the minus strand. It compares uppercase DNA with IUPAC ambiguity
letters taken literally. Two Ns match each other. Other characters in exons
cause an error. Synthetic spans and transcripts dropped at indexing are outside
this comparison. Running with the flag adds a genome digest pass and a sequence
pass. It leaves the fit and all ordinary columns unchanged.

The transcript table repeats the same `sequence_id` (the lowercase SHA-256 of
the uppercase oriented bases), `sequence_count` (sum of fitted counts), and
`sequence_n_genes` (number of distinct genes) on every member of a repeated
sequence. Singletons have `.`, 0 and 0. Sum `count` for library totals. The
`sequence_groups` entry in `summary.json` counts repeated sequences, members,
cross-gene sequences and their affected genes, including inactive copies.

The gene table adds `sequence_min_count` and `sequence_max_count`. Each gene
keeps counts from sequences found only on that gene. For a sequence shared
across genes, each participating gene can receive zero to the full group count,
even if it carries several copies. For example, if genes A and B have 8 and 2
private counts and share 30 more, their ranges are 8–38 and 2–32. Both maxima
cannot occur together. The ranges describe sensitivity to relabeling with group
totals fixed. They have no confidence level and do not imply that all assignments
fit the genomic alignments equally well. A near-end match or a numerical tie
alone does not establish identical sequence.

### locus_stats.feather

Optional per-locus EM convergence and timing profile, emitted only with `--emit-locus-stats` (one row per EM locus):

| Column | Description |
|--------|-------------|
| `locus_idx` | Locus index |
| `n_rna_components` | Number of RNA components (annotated transcripts + nascent spans) in the locus |
| `n_em_fragments` | Number of EM fragment units in the locus |
| `n_components` | Total EM components in the locus: the RNA components and gDNA, and one more where the locus has an intergenic term |
| `n_equiv_classes` | Number of deduplicated likelihood equivalence classes |
| `ec_total_elements` | Total candidate entries across all equivalence classes (`Σ n_c · k_c`) |
| `max_ec_width` | Maximum candidate count `k` of any equivalence class in the locus |
| `max_ec_depth` | Most distinct likelihood rows `n` in any equivalence class of the locus |
| `squarem_rejected_count` | Proposals given up after every shortening still lowered the objective; the plain update is kept. |
| `squarem_iterations` | SQUAREM iterations executed (capped at `max(1, em_iterations // 3)`) |
| `estep_threads_used` | Worker threads for the E-step. |
| `is_mega_locus` | True if scheduled on the multi-threaded mega-locus path |
| `squarem_step_scale_mean` | Mean SQUAREM acceleration step length `α` |
| `squarem_step_scale_max` | Maximum SQUAREM acceleration step length `α` |
| `squarem_backtrack_count` | Number of times a proposal was shortened, because it was infeasible or lowered the objective. |
| `squarem_nonfinite_count` | Number of non-finite entries detected during extrapolation and stabilization. |
| `squarem_grouped_stabilization_fail_count` | Number of non-finite entries in the stabilizing updates. |
| `squarem_stop_reason` | `tolerance` or `iteration_limit`. |
| `squarem_final_delta` | L1 change over the last SQUAREM iteration, including the change in the fraction assigned within the locus when intergenic placements compete. |
| `squarem_incoming_residual` | L1 change in the plain update that produced the accepted state. A rejected proposal uses the second plain update. |
| `em_fixed_point_residual` | L1 change of one extra EM update from the returned state. Profiling computes this without changing the fit. |
| `assignment_stranded` | Fragments stranded during initial sampled draw before Dinic repair |
| `assignment_unrepaired` | Stranded fragments remaining after Dinic repair |
| `gdna_em_effective_length` | The length the EM divided the locus's gDNA by: that of `loci.feather`, with each part multiplied by its reference's scale (`gdna_reference_scales` in `summary.json`) |
| `final_data_loglik` | Final data log-likelihood at EM termination |
| `extract_us`, `build_ec_us`, `warm_start_us`, `squarem_us`, `assign_us`, `total_us` | Wall-clock microseconds spent in each EM sub-stage and total |

### fragment_lengths.feather / fragment_lengths.tsv

Raw fragment-length histograms in tidy long form — one row per 1-bp bin from the
first non-empty bin to the last. This is the plotting substrate for the fragment-length distributions;
`summary.json` carries only their summary statistics.

| Column | Description |
|--------|-------------|
| `category` | FL model: `global`, `gdna`, `rna`, or one of the five observed pools (`pool_gdna_intergenic`, `pool_gdna_intronic`, `pool_gdna_intron_exon`, `pool_gdna_intergenic_exon`, `pool_rna_spliced`) |
| `length` | Fragment length (bp); the row at the maximum fragment length the scan models (1000 bp) holds every fragment at least that long |
| `count` | Fragment weight in this bin: whole fragments for `global` and the observed pools, fractional for the fitted `gdna` and `rna` models |

Per category, `count` sums to the matching `summary.json` →
`fragment_length.<category>.n_observations`. The `gdna` / `rna` categories are
the length models scoring and calibration use. They are built from
`pool_gdna_intergenic` and `pool_rna_spliced`; the other three pools are observed
and reported.

### summary.json

Run-level QC manifest. It is a small, human-readable index — the bulky raw
fragment-length histograms live in the `fragment_lengths.feather` companion
(see above), not in the JSON. `schema_version` (integer) identifies the layout;
the current version is **13**. Top-level keys:

| Key | Contents |
|-----|----------|
| `schema_version` | Manifest schema version (currently `13`) |
| `iteration_limit_loci` | Number of loci with an `iteration_limit` stop. A tolerance stop on the last iteration does not count. |
| `unstranded_capture_warning` | True where `chance` (`calibration.capture_response`), times the part of its information that a fragment's strand loses in this library, is above one half. That is where fewer than about 85 % of the fragments keep their strand at a chance of 1, and fewer than 75 % at 0.67. The split between gDNA and RNA can be far off in either direction. |
| `rigel_version`, `timestamp` | Version and run time |
| `command` | Subcommand, resolved arguments (the BAM, index and output paths absolute), and the paths of the config file and of the RNA-only declaration, if given |
| `configuration` | All resolved pipeline parameters |
| `observable_genome` | The observable genome the run read: the genome's gaps, the bases a fragment can and cannot be observed on, over the genome and per reference, and where the index's mappable shares came from (see below) |
| `alignment_stats` | The alignment records: `total_reads`; `mapped_reads`, `unmapped_reads`, `secondary_reads`, `supplementary_reads`, `duplicate_reads`, `qc_fail_reads`, each the records carrying its flag; and `proper_pairs`, the primary records flagged as a proper pair. A `records` sub-block gives each record one status, summing to `total_reads`: `filtered` (unmapped, or of a read pair one of whose records is QC-failed, or a duplicate when duplicates are skipped), `used` (an alignment of a read pair's placement), `unused` (in a placed read pair but in none of its usable alignments: one the pair rule rejected, one that pairs with nothing, a supplementary record) and `unplaced` (in a read pair withheld or excluded by `--no-include-multimap`). An `sj_strand_tag` sub-block counts the spliced records the scan read (secondary and supplementary included) by what their junction-strand tags gave: `tagged` (a strand), `untagged` (none) and `conflicting` (XS and ts disagree, so the alignment is dropped), with `invalid` the tag values that were neither `+` nor `-`, each read as absent. `nm_tag` and `nh_tag` count the records without the tag (`missing`) and with it held as anything but an integer (`invalid`), each read as absent (`NM` unknown: 0 in a multimapper's price and left out of the mismatch rate; `NH` 1); `nm_tag.conflicting` counts the alignments whose records disagree on `NM`, each read with the largest |
| `read_pairs` | One outcome per read pair (a read name's records), summing to `total`, decided in this order: `excluded` (every record filtered, as a pair whose mates are both unmapped, or one marked as a duplicate, is; `excluded_duplicates` of them as duplicates); `withheld`, with no usable alignment, by reason: `off_index` when one of its alignments lies on a reference the index does not hold, else `chimeric` when one of its alignments has a mate aligned in pieces, else `unannotated_splice` when no one annotated transcript explains the splicing of one of its alignments (a junction no transcript has, junctions no one transcript joins, or a mate that holds a base of the intron the other skips), else `unobservable` when one of its alignments covers a base of the unobservable genome and no annotated intron there can skip it, else `unpaired`, which `unpaired_by_reason` splits by the furthest check of the pair rule any of its alignments reached (`missing_mate`, `reference`, `strand`, `outward`, `length`, `oversized`); `excluded_by_option` (`--no-include-multimap`: more than one usable alignment); and `placed`, `unique` (one usable alignment) or `multimapping` (more). The report's read-fate bar shows every read pair by outcome |
| `fragment_stats` | The fragments (the placed read pairs): `total`, `genic` and `intergenic` counts; `with_annotated_sj` (the annotated SJ count); a `splice` sub-block with the splice-type breakdown, one count per fragment, a multimapper as one representative hit, preferring one with a candidate, then ascending index reference, start, end, splice class and strand ambiguity (`unspliced`, `spliced_annotated`, `spliced_implicit`; a spliced fragment's junctions are always annotated, and `spliced_annotated` equals `with_annotated_sj`); `hits_rejected`, the pairings of an R1 alignment with an R2 alignment tried and dropped, by reason (`missing_mate`, `reference`, `strand`, `outward`, `length`: the two mates are not one molecule; `oversized` for a hit that exceeds the short-read limits; `contradictory`: a mate holds a base of the intron the other skips, or their junctions overlap without being equal or name both strands; `novel_junction`, `unsupported`: no one annotated transcript overlapping both mates holds the junctions it observes; `off_index`: both mates on one reference the index does not hold; `chimeric`: a mate aligned in pieces; `unobservable`: every molecule that the pairing can be covers a base of the unobservable genome; a read pair none of whose pairings has both mates on one reference and on opposite strands counts once); `nh_above_reported`, the read pairs whose largest `NH` exceeds the records reported for a mate (a truncated output, whose multiplicity is read from the alignments present); and `mismatch_rate`, the library's mismatch rate read on its unique unspliced alignments (`mismatches`, their summed `NM`; `bases`, the read bases aligned by their records that carry `NM`; `rate`, one more mismatch in two more bases, so never 0, and `null` with no base), at which a multimapper's alignments are priced against each other and a read's run into an intron against the transcript that splices it out |
| `strand_model` | `read1_sense` (read 1 lies on the RNA's own strand; if not, the protocol is R1-antisense, as with dUTP kits), `strand_specificity`, `p_r1_sense`, `n_training_fragments`; `sj`, the splice junctions they come from (`n_sj`, `n_observations` and their depth, `depth_median`, `depth_p90`, `depth_p99`, `depth_max`); `posterior_variance`, `ci_95`; `kappa`, the share of the spliced fragments whose read 1 lies on the RNA's own strand, `pooled` over all of them and `genuine` as the run uses it: a mean over the junctions, none of which counts for more than one, however deep, those on the other side taken for turned round as far as the rest agree, and pulled towards one half as far as the junctions leave open that the library keeps no strands; `strand_live`, whether the strands show anything: that share lies further from one half than one place may differ from it; `strand_scatter`, the standard deviation of one junction's own share about the library's, and `strand_overdispersion` (its `value`), the same with what is unknown of the library's share, which calibration allows for at every place; and `diagnostics`, the strands of all fragments on exons, spliced or not (`exonic_all_specificity`, `exonic_all_p_r1_sense`, `exonic_all_n_fragments`), against those of the spliced ones (`contamination_gap`: above 0 it shows unstranded gDNA on the exons) |
| `calibration` | Library-scalar calibration outputs (see below) |
| `unannotated` | The places with no annotated gene that hold more fragments than the gDNA background explains (see below) |
| `gdna_em_effective_length` | Summary of the loci table's column of that name: its `min`, `median`, `p95`, `max` |
| `gdna_reference_scales` | gDNA's density on each reference over that of the genome at large, as the EM read it (see below) |
| `fragment_length` | Per-category FL **summary statistics only** (`n_observations`, `mean`, `std`, `median`, `mode`, `max_size`, `overflow_count`, `overflow_fraction`) for `global`, `gdna`, `rna` and the five pools. The raw per-bin histograms are in `fragment_lengths.feather` |
| `length_tables` | The EM's two fragment-length tables and the decision behind them (see below) |
| `config_sha256` | The digest of the `config.yaml` that this run wrote. A later run into the same directory replaces that file only if it still has this digest, so one that you wrote or edited is never overwritten |
| `sequence_groups` | Only with `--sequence-reference`: see [Identical transcript sequences](#identical-transcript-sequences) |
| `annotated_bam_published` | Only with `--annotated-bam`: `true` once that file is complete and in its place |
| `retired_modes` | Only where an earlier run had left files that this one did not write again, such as `report.html` or exported tables: their permissions, so that a file which you had made private is private again when it is written anew |
| `quantification` | `n_transcripts` (the annotated transcripts) and `n_nascent` (the nascent spans), `n_genes`, `n_loci`, assignment counts (`n_unambig_assigned`, `n_em_assigned`, and `n_gated_out`: the fragments a hard scoring gate dropped, which no pool holds — `--overhang-alpha 0`), and three pools, each a `count_*` beside its `fraction_*` of the three together: `count_annotated` (the annotated transcripts), `count_nascent` (the nascent spans) and `count_gdna` (gDNA: the EM's genic gDNA plus the intergenic gDNA, which reaches no locus and is unspliced, since a spliced alignment is used only when a transcript holds its junctions: the fragments that reach no transcript, and the EM's share of the multimappers at their intergenic alignments), so `fraction_annotated + fraction_nascent + fraction_gdna = 1`. `count_gdna_em` and `fraction_gdna_em` are the EM's genic gDNA alone, and `count_intergenic` and `fraction_intergenic` the intergenic gDNA, so `count_gdna = count_gdna_em + count_intergenic`; `fragment_stats.intergenic` counts the fragments that reach no transcript, so the multimappers' share is `count_intergenic − fragment_stats.intergenic`. The report's four pools are `count_annotated`, `count_nascent`, `count_gdna_em` and `count_intergenic` |

The **`calibration`** block holds exactly the library-wide calibration
scalars:

```jsonc
{
  "calibration": {
    "gdna_density_global":        <float>,       // library-average gDNA density, per observable base of effective length (QC scalar)
    "gdna_bulk_density":          <float|null>,  // physical intergenic gDNA density (K_ig + 0.5) / E_ig in fragments/bp; null without intergenic gDNA
    "gdna_capture_weight":        <float>,       // the power gDNA's capture readings are raised to: the chance below, 0 where none is read
    "gdna_capture_saturation":    <float>,       // gDNA's saturated enrichment over the uncaptured baseline, as applied (>= 1; 1 when flat)
    "capture_response": {                        // how far gDNA is corrected for capture, what shows the capture, and how RNA was captured
      "chance":                   <float>,       //   how far the readings count as capture, 0 to 1, and the power that they are raised to; not how often such a library was captured
      "exons_raised":             <float>,       //   the chance that the exons hold captured gDNA: that more fragments cross both ends of an exon than the introns of its gene foretell; 0 to 1
      "readings_trusted":         <float>,       //   how far RNA that follows gDNA's readings is evidence for it, 0 to 1
      "junction_evidence":        <float>,       //   the evidence of the RNA at splice junctions for it, in nats (natural logarithms of odds: 2.3 is ten to one); below 0 it is evidence against it
      "alike":                    <float>,       //   the part of the genes whose RNA was captured as gDNA was, 0 to 1
      "followed":                 <float>,       //   there: how much of the differences among captured places RNA follows, 0 to 1
      "error":                    <float>,       //   the standard error of that share
      "part":                     <float>,       //   elsewhere: the share of the log of every enrichment that RNA has, 0 to 1
      "unevenness":               <float>,       //   how much two such junctions differ anyway (a standard deviation of logs)
      "drift":                    <float>,       //   how much coverage rises towards the 3' ends, in logs per kilobase
      "junction_pairs":           <int>          //   the pairs of neighbouring junctions with the same transcripts
    },
    "junction_capture_cap":       <float>,       // the cap on a splice junction's capture over the uncaptured baseline; at least RNA's saturated enrichment, gdna_capture_saturation ^ (alike + (1 - alike) * part)
    "fraction_rna_sense":         <float>,       // the RNA's sense fraction, 0.5 in a library without a spliced fragment
    "n_regions":                  <int>,         // number of calibration regions
    "n_boundaries":               <int>,         // number of contiguous boundaries between adjacent regions
    "n_sj":                       <int>          // number of splice junctions
  }
}
```

With `--ref-groups` the block also holds `by_group`: for each group these same fields on its own references, its
`fragments`, gDNA's `background_rate` between its genes, and the groups that was read from (`background_from`). The capture
fields above are then all those of one group, the one in which capture is likeliest.

Where no capture is read `chance` and `gdna_capture_weight` are 0, every enrichment is 1, and `alike`, `followed` and
`part` stand at 1. Where no junctions can be compared (`junction_pairs` 0) these three stand at 0.33, 0.25 and 0.22,
which is what is assumed beforehand. Neither is a measurement.

**What capture is read from.** A probe pulls down whole fragments, so the gDNA at a probe is raised for as far as a
fragment that holds it reaches. Rigel does not know where the probes are. It compares the gDNA of each place with that
between genes, the uncaptured background, which reads `1`. Each exon, and each of its ends, is read from its own gDNA
together with what lies within a fragment's length of it, and never from the rest of its gene, since a panel may probe
one exon and not the next. A place that is more likely uncaptured than captured reads exactly `1`.
`gdna_capture_saturation` is the median enrichment of the captured exons, each weighted by the RNA that capture added.

**Is it capture?** Such readings can be wrong. Where a library holds little gDNA, a few RNA fragments mistaken for it
look like strong enrichment. Two kinds of evidence decide, and `chance` is what they come to:
- *The exons* (`exons_raised`). Captured gDNA crosses both ends of an exon, into introns that hold only background.
  Spliced RNA does not cross them, and RNA that keeps its introns, gDNA in more copies and amplified molecules fill the
  introns as well. Beside an intron that is hardly longer than a fragment an exon shows little, because hardly any
  fragment fits into such an intron, even where RNA keeps it. A gene is one piece of evidence, however many exons it
  has, and genes with no gap between them are one together. One alone never shows capture. Where strands are kept a
  handful of genes is enough if some ten fragments cross either end of an exon in each, because gDNA lies on both
  strands. Without strands it takes about one gene in a hundred of a whole genome, and four in a hundred of an
  annotation of 1,000 genes, raised about alike. The exons alone count at four to one at most, because in a captured
  library with next to no gDNA they can be raised although the readings were made from RNA.
- *The library's own RNA* (`junction_evidence`). Two neighbouring splice junctions that exactly the same transcripts use
  hold the same molecules. If capture raised one of them more, it holds more spliced fragments. RNA that follows the
  readings so at several genes shows capture. RNA that does not is evidence against it, at two to one and no more, for
  that is also what a panel shows that covers its genes evenly. Without strands the readings were made from the RNA in
  part, so RNA that follows them counts for less (`readings_trusted`).

So `chance` is close to 0 in an uncaptured library, and also in a captured one with too little gDNA to show it. It is 1
where the exons and the RNA both show capture, and also where the RNA shows it clearly by itself. Where the exons are
certain it is 0.67 at least: 0.67 if the RNA follows nothing, as often in archived tissue, and 0.8 if the junctions show
nothing either way. Every enrichment of gDNA is raised to the power `chance`, so a chance in between applies the
corrections in part. The log gives the same numbers and, where no capture is read, the reason.

**How the RNA was captured.** RNA may be enriched less than gDNA. `alike` is the part of the genes whose RNA was
captured as gDNA was, and `followed` how much of the differences among captured places it follows there. Elsewhere RNA
takes the share `part` of the logarithm of every enrichment. Together RNA gets the power `alike + (1 - alike) * part` of
the captured level. That is no measurement of how much of the RNA was captured, and it changes with the depth and the
strands. For one captured library of the cell line VCaP (real) it is 0.93 with 19.5 million read pairs and 0.30 with a
tenth of them, and 0.64 and 0.98 with the strands removed.

gDNA never crosses a splice junction, so the capture of one is read from the gDNA on its two sides together. In
`em_effective_length` it gets no more than `junction_capture_cap` or, where that is higher, the level of the side that
was captured more. The cap starts at RNA's enrichment and rises where the library's spliced fragments support more.
`gdna_bulk_density` is `null` where the reference has no sequence between genes, where less than half a fragment of gDNA
is found there, and with `--calib-refit-iters 0`.

**`gdna_reference_scales`** holds how far gDNA's density differs between the references. A cell holds hundreds or
thousands of mitochondrial genomes, so gDNA lies much more densely on `chrM` than on the chromosomes, and copies of
mitochondrial genes in the nucleus join them into one locus, to which the EM gives one gDNA rate. Each reference
therefore has a scale, 1 at the middle of the genome, which multiplies gDNA's weight and its length there. A scale is not
a number of copies: it is pulled towards 1 as far as a reference holds few fragments, and in a library with little gDNA it
can follow RNA that was taken for gDNA. The log gives the range and the reference with the highest.

```jsonc
{
  "gdna_reference_scales": {
    "dispersion":   <float|null>,  // how alike the references are: the size of a negative binomial, smaller where they differ more; null where chance alone explains the difference, and then every scale is 1
    "references":   <int>,         // the references on which gDNA can be observed
    "by_reference": <obj>          // every scale that is not 1, by reference
  }
}
```

The **`observable_genome`** block is the genome's gaps as the run read them, and the store that the index's mappable shares
came from (see [Mappability](#mappability)).

```jsonc
{
  "observable_genome": {
    "rule":               <str>,       // what is observable: all but the reference's gaps
    "observable_bases":   <int>,       // the genome's bases a fragment can be observed on
    "unobservable_bases": <int>,       // its masked bases
    "store":              <obj|null>,  // the store the mappable shares came from: aligner, aligner_version, read_length_bins, frag_len_mean, frag_len_sd, error_rate, references_not_measured (those it lacks); null without one
    "by_reference":       <obj>        // per reference: observable_bases, unobservable_bases
  }
}
```

**`unannotated`** names the regions without an annotated gene in which the library holds more fragments than its gDNA
background explains. If they are RNA of a gene that the annotation lacks, they are counted as gDNA, and calibration
infers from them gDNA that the library does not hold. Rigel cannot correct this, only report it.

```jsonc
{
  "unannotated": {
    "regions":              <int>,    // how many such regions
    "excess_fragments":     <float>,  // their fragments beyond the gDNA background, summed
    "exceeds_every_gene":   <bool>,   // whether that is more than any annotated gene holds; the run then logs a warning (not in a library without usable strands whose `chance`, above, is above one half)
    "largest":              [ { "ref", "start", "end", "fragments", "excess_fragments" }, ... ]  // the five with the largest excess; start is 0-based
  }
}
```

`calibration_track.feather` holds the same excess for every region, in `unannotated_excess`. Look at the largest in a
genome browser. If they are genes, add them to the annotation and rebuild the index. In a stranded library, fragments
that lie on both strands alike are gDNA and are left out. Without strands captured gDNA between genes, or a segment that
the sample holds in more copies, is listed too and needs no action. Only regions outside every gene are examined: a
missing gene inside another gene's intron is not named.

**`fragment_length`** reports the lengths of RNA and gDNA that calibration reads (`rna`, `gdna`), beside those of all
fragments and of five pools. RNA's are those of the fragments spliced across an annotated junction. gDNA's are those of
the fragments that lie wholly between genes, each counted by the chance that it lies on the strand of its region that
holds fewer, for the RNA of a gene that the annotation lacks lies on one strand and gDNA on both. `n_observations` is
what they come to. A library without strands keeps such RNA in, and gDNA's lengths then lean towards RNA's.

The EM scores the length of an unspliced fragment by two tables, and **`length_tables`** shows how far they differ.
RNA's lengths serve both, as far as chance and capture can explain the difference between the two. By the part that
neither explains, gDNA's table moves towards gDNA's own lengths. No region between genes decides by itself, however many
fragments it holds: with one region or two there is one table for both.

```jsonc
{
  "length_tables": {
    "weight":               <float>,  // 0 = one shared law, 1 = gDNA's own law; continuous between
    "captured":             <float>,  // the captured share that would explain RNA's lengths best, 0 to 1; 0 where RNA is no longer than gDNA
    "contrast":             <float>,  // how far RNA's and gDNA's lengths differ beyond chance; 0 = alike
    "explained":            <float>,  // how far so much capture makes them differ; weight = max(contrast^2 - explained^2, 0) / (contrast^2 + noise)
    "noise":                <float>,  // the squared distance that chance may have made: by sampling, and by any one region between genes or spliced fragment
    "rna_table_mean":       <float>,  // the RNA table's mean, bp
    "gdna_table_mean":      <float>,  // the gDNA table's mean, bp
    "gdna_uncaptured_mean": <float>   // gDNA's off-target law's mean, bp
  }
}
```

Capture only lengthens, so `explained` is 0 where RNA is no longer than gDNA. Where RNA is the longer, the difference is
put down to capture as far as capture can make one, whether or not the library shows any.

### Annotated BAM

`--annotated-bam PATH` writes it in a second pass over the BAM, after the tables.

Rigel writes each input record once, in its original order within each read name. Each loses any tag that has one of the
names below: an earlier run's assignment, or an aligner's own, such as HISAT2's `ZS:i`. Filtered records (unmapped, or
of a read pair that is QC failed or a skipped duplicate) get none in its place and are otherwise unchanged.

The file appears under its name only if the second pass saw the same read pairs and alignments as the first, so do not
change the input BAM while Rigel runs. If the pass fails, an earlier file of that name stays as it was.

| Tag | Type | Description |
|-----|------|-------------|
| `ZT` | string | Assigned transcript ID, or `.` |
| `ZG` | string | Assigned gene ID, or `.` |
| `ZR` | string | Assigned gene name / symbol, or `.` |
| `ZI` | int | Transcript index into rigel reference (`-1` if unassigned) |
| `ZJ` | int | Gene index into rigel reference (`-1` if unassigned) |
| `ZF` | int | Assignment flags bitfield (see below) |
| `ZW` | float | Posterior probability of the assignment |
| `ZC` | string | Input-ambiguity class: `unambig`, `ambig_same_strand`, `ambig_opp_strand`, `multimapper`, or `.` for a fragment the EM never scored; `unused_alignment` on a placed read pair's record that is in none of its usable alignments (one the pair rule rejected, one that pairs with nothing, a supplementary record), with the fragment's other tags; for a read pair withheld with no usable alignment (`ZF` 0), `off_index` when one of its alignments lies on a reference the index does not hold, else `chimeric` when one of its alignments has a mate aligned in pieces, else `unannotated_splice` when no one annotated transcript explains the splicing of one of its alignments, else `unobservable` when one of its alignments covers a base of the unobservable genome, else `unpaired` |
| `ZH` | int | `1` on two records of a read pair, one of each mate, at the placement it is assigned to, and `0` on its others, so the records with `ZH` 1 hold each resolved read pair (`ZF` bit 0) once. Where the assigned transcript, or gDNA, explains several of its alignments, the placement is the likeliest (of equal ones in a gene the first by genomic position, outside genes the first in the file). A read pair with no alignment in a gene is not scored, and is marked at its first usable alignment in the file. The placement may differ from the aligner's primary FLAG |
| `ZN` | int | Number of competing candidate components |
| `ZS` | string | The splice type of the record's own placement: `spliced_annot`, `spliced_implicit` or `unspliced`; `unknown` on a record that is no usable alignment or whose read pair was dropped by `--no-include-multimap` |
| `ZL` | int | Locus ID (`-1` if no locus) |

#### ZF assignment flags

`ZF` is an 8-bit bitfield describing the fate of the fragment in the pipeline. Bits 1, 2 and 4 give the
kind of candidate the fragment was assigned to, named for the category the tables report it under:

| Bit | Mask | Flag | Meaning |
|-----|------|------|---------|
| 0 | 0x01 | `is_resolved` | Fragment was assigned to a pool, by the EM or deterministically |
| 1 | 0x02 | `is_annotated` | Assigned to an annotated transcript: any reference transcript, single-exon included |
| 2 | 0x04 | `is_gdna` | Assigned to gDNA (the EM's gDNA component, or unspliced intergenic) |
| 3 | 0x08 | — | Retired: never set, so no earlier `ZF` value is reused with a new meaning |
| 4 | 0x10 | `is_nascent` | Assigned to a synthetic nascent span |
| 5 | 0x20 | `is_intergenic` | Intergenic gDNA, in no locus: no alignment overlaps an annotated transcript, or a multimapper given to its intergenic alignments; always with `is_gdna` |
| 6 | 0x40 | — | Retired: never set |
| 7 | 0x80 | `is_multimapper_dropped` | A read pair with more than one usable alignment, dropped when `--include-multimap` is off |

Canonical `ZF` values (the only ones produced):

| ZF (hex) | Dec | Meaning |
|----------|-----|---------|
| `0x00` |   0 | Unresolved: a read pair withheld with no usable alignment (`ZC` its reason), or a fragment a hard scoring gate dropped (`ZC` its class) |
| `0x03` |   3 | Annotated: assigned to a reference transcript, single-exon included |
| `0x11` |  17 | Nascent: assigned to a synthetic nascent span |
| `0x05` |   5 | gDNA, assigned by the EM (annotation-overlapping) |
| `0x25` |  37 | Intergenic gDNA: unspliced with no annotation overlap, or a multimapper given to its intergenic alignments |
| `0x80` | 128 | A read pair with more than one usable alignment, dropped by `--no-include-multimap`, not scored |

Pysam usage:

```python
# a filtered record (unmapped, or of a QC-failed or skipped duplicate read pair) carries no tag
zf = read.get_tag("ZF") if read.has_tag("ZF") else 0
is_resolved   = (zf & 0x01) != 0
is_annotated  = (zf & 0x02) != 0
is_gdna       = (zf & 0x04) != 0
is_nascent    = (zf & 0x10) != 0
is_intergenic = (zf & 0x20) != 0
is_mm_dropped = (zf & 0x80) != 0
```

---

## Calibration

Calibration is the middle stage of `rigel quant`. It runs once, between the BAM scan and the EM, on the fragments that
the scan counted at each region of the genome and at each boundary between regions. gDNA is unspliced, lies on both
strands alike and all over the genome, and is raised on probed exons in a captured library. A spliced fragment is
certain to be RNA. So calibration splits the *unspliced* fragments of each region into RNA of either strand and gDNA. It
uses the balance of the counts between the strands, the evidence of neighbouring regions and junctions, and a
library-wide law of gDNA's density that it fits to the data. The theory is in `docs/EQUATIONS.md` and the design in
`docs/DESIGN.md`.

### What calibration produces

- **Library-wide numbers**, in `summary.json` → `calibration` and `strand_model` ([summary.json](#summaryjson)).
- **A prior for each locus**, `count_gdna_prior` and `count_rna_prior` in `loci.feather`, from which its EM starts, and
  the effective length of its gDNA. The EM, not calibration, shares the RNA out among the transcripts. A prior is not a
  result: where the fragments of a locus contradict it clearly, they prevail.
- **A genome-browser track** of the gDNA density, `calibration_track.feather` and `.bedgraph`.

### The two settings

Both are for experiments. The defaults suit ordinary libraries.

- `--calib-refit-iters N` (default `3`): how many times calibration fits its law of gDNA's density to its own result and
  solves again. `0` keeps the first solve, which has no such law and so applies no capture correction. Each refit also
  sharpens the law, so more of them are not nearer to the truth ([Known limitations](#known-limitations)).
- `--intron-departure-prior E` (default `0.01`): the probability that an intron's gDNA is not at the background, as
  where a probe reaches it or the sample holds more copies. Calibration reads every intron's unspliced count against the
  gDNA between genes, and takes the excess for RNA. `E` limits how much that counts against an intron's own strands. A
  stranded library measures its introns' own value, with `E` only as the starting point, so there it hardly moves a
  result. An unstranded one uses `E` itself, and there a value near 1 turns the comparison off. The same probability is
  used for three more places: an intron away from every exon that may hold a probe, one end of an exon that may be
  raised for a reason of its own, and a region between genes that may hold more than the background. So raising `E`
  makes a captured library harder to recognise.

  The log reports the value that a stranded library measured. A value near 1 means that the background describes its
  introns poorly and that their gDNA is read from their strands instead, as in a shallow library, where the background
  predicts less than one fragment for most introns.

The background is not a setting. Its rate, its spread and the share of the regions between genes that RNA reached are
fitted together. RNA there (run-through past genes, enhancer RNA, protocols such as GRO-seq, PRO-seq and TT-seq) raises
the rate little while most regions are clean, and much once it reaches most of them: with RNA in half of 1,000 simulated
regions the rate reads 1.1 to 1.2 times the true one, and with RNA in eight of ten 1.4 to 2.6 times. The log reports the
fitted rate, the rate of all regions pooled and the number of regions at the background. A fitted rate far below the
pooled one, or few regions at the background, shows that there is RNA between the genes.

What else is fixed stands in `rigel.config.CONSTANTS`, each number with its reason, and in the code that reads it.
`docs/ROADMAP.md`, *Chosen numbers that are left*, lists what was chosen by hand and what it moves.

### When to suspect that calibration is wrong

- A high `fraction_gdna` in `summary.json` → `quantification` on a library that should be clean, or an implausible
  `gdna_density_global`, has two usual causes. RNA of genes that the annotation lacks is counted as gDNA: look at
  `unannotated`. Or the library keeps no strands, so that the result rests on densities alone: look at
  `strand_model.strand_specificity`.
- You captured the library, and `calibration.capture_response.chance` is well below 0.67, as with a panel of a few genes
  or next to no gDNA. Then little of the correction was applied, and the isoforms are about as wrong as without one.
  From 0.67 on, beside an `exons_raised` near 1, the capture is certain ([Captured libraries](#captured-libraries)).
- `unstranded_capture_warning` is `true`, or you captured a library that keeps no strands: the split between gDNA and
  RNA can be far off in either direction. A captured library of a genome with few introns, such as yeast, is not warned
  about and is no better.
- `strand_model.sj.n_sj` is small, as in nearly pure DNA or a very small library: whether the library keeps strands is
  then not known, nor is its share of DNA.
- Much nascent RNA in `nascent_quant.feather` for a library of short fragments is usually a limit within that locus,
  where gDNA and nascent RNA look alike, rather than an error of calibration.

---

## Snakemake integration

A typical pipeline aligns the reads, groups the BAM by read name, builds the Rigel index once, and runs `rigel quant`
for each sample. The Snakefile below does the last three.

```python
# Snakefile — config.yaml supplies samples, genome_fasta, genome_gtf (with the ribosomal
# RNA genes: see rigel rrna), rigel_index, and optionally alignable_zarr (else the index is built with --no-mappability)
# and rigel_config (a shared rigel quant YAML, see YAML configuration).

rule all:
    input:
        expand("results/{sample}/quant.feather", sample=config["samples"]),
        expand("results/{sample}/summary.json",  sample=config["samples"]),

rule rigel_index:
    input:  fasta = config["genome_fasta"], gtf = config["genome_gtf"],
    output: directory(config["rigel_index"]),
    params: zarr = config.get("alignable_zarr", ""),
    log:    "logs/rigel_index.log",
    shell:
        """
        rigel index --fasta {input.fasta} --gtf {input.gtf} \
            $([ -n "{params.zarr}" ] && echo "--alignable-zarr {params.zarr}" || echo "--no-mappability") \
            -o {output} > {log} 2>&1
        """

rule namesort_bam:
    input:  bam = "aligned/{sample}.bam",
    output: bam = temp("namesorted/{sample}.bam"),
    threads: 4
    shell:  "samtools sort -n -@ {threads} -o {output.bam} {input.bam}"

rule rigel_quant:
    input:  bam = "namesorted/{sample}.bam", index = config["rigel_index"],
    output:
        quant   = "results/{sample}/quant.feather",
        summary = "results/{sample}/summary.json",
        config  = "results/{sample}/config.yaml",
    params: outdir = "results/{sample}", config = config.get("rigel_config", ""),
    log:    "logs/rigel_{sample}.log",
    threads: 8
    shell:
        """
        rigel quant --bam {input.bam} --index {input.index} -o {params.outdir} \
            --threads {threads} --seed 42 \
            $([ -n "{params.config}" ] && echo "--config {params.config}") > {log} 2>&1
        """
```

Load the per-sample tables into one matrix with pandas:

```python
import pandas as pd
samples = ["sample1", "sample2", "sample3"]
gene_quant = pd.concat(
    [pd.read_feather(f"results/{s}/gene_quant.feather").assign(sample=s) for s in samples],
    ignore_index=True,
)
count_matrix = gene_quant.pivot(index="gene_id", columns="sample", values="count")
tpm_matrix   = gene_quant.pivot(index="gene_id", columns="sample", values="tpm")
```

Compare samples by the counts. TPM can depend on a few fragments of short RNAs ([Every library](#every-library)), and in
a captured library on its gDNA. With 60 % captured gDNA added to a reference RNA (real) the counts of 12 of 381 genes
moved by more than a quarter, but the split between the isoforms, and TPM with it, in 156 (0.8.3: 23 and 180 of 377).

---

## Supported aligners

| Aligner | SJ strand tag | Notes |
|---------|--------------|-------|
| STAR | `XS` | Written only with `--outSAMstrandField intronMotif`; collate its unsorted output first ([Name-sorted or collated](#bam)) |
| HISAT2 | `XS` | `--dta`, the annotation's splice sites, and `-k 50` |
| minimap2 | `ts`, on some spliced reads | `-ax splice:sr` with the annotation in `-j`; keep `--sj-strand-tag auto` |

HISAT2 2.2.3 and minimap2 2.31 were tried with these settings. Both write the mates of a pair together, so their output
needs no sorting:

```bash
hisat2_extract_splice_sites.py genes.gtf > splicesites.txt
hisat2 -x genome --known-splicesite-infile splicesites.txt --dta -k 50 -1 r1.fq.gz -2 r2.fq.gz \
    | samtools view -b -o sample.bam -

paftools.js gff2bed genes.gtf > junctions.bed
minimap2 -ax splice:sr --secondary=yes -N 50 --MD -j junctions.bed genome.fa r1.fq.gz r2.fq.gz \
    | samtools view -b -o sample.bam -
```

- **minimap2: give the annotation as `-j`, not as `--junc-bed`.** Only `-j` lets a short read reach a few bases past a
  known junction. With `--junc-bed` alone 1,520 of 100,000 read pairs of a real library were spliced, for 2,201 with
  `-j`, and the rest ran on into the introns.
- **minimap2: leave `--sj-strand-tag` at `auto`.** A read that `-j` takes across a junction mostly has no `ts`: 806 of 834
  spliced reads that reach at most 10 bases past it, and 519 of 1,069 that reach 11 to 20. `auto` reads their strand from
  the annotation. `--sj-strand-tag ts` does not, and the log then warns with the number of spliced records without one.
- **Both stop at a limit, and STAR does not.** A read that fits more places than `-k` or `-N` allows is reported at so many
  of them, and the rest are missing. STAR leaves such reads out. In archived breast tissue the limit cuts short one
  multimapping read pair in ten with HISAT2 and three in ten with minimap2, whose counts then rise in a few families of
  repeated genes: the ribosomal RNA and five others have 174,721 fragments more than with STAR. The log warns where the
  read pairs pile up at one number of alignments and next to none have more. minimap2 reports one more than `-N`. A
  sequence that the genome holds in exactly so many copies looks the same.

*How they compare with STAR* on four mixtures of captured RNA of archived tissue, breast and lymphoma, with 30 and 60 %
DNA (real; 0.9.0, whole counts). What is RNA counted as DNA is estimated from the strands. Rigel found the capture in all
of them.

| | STAR | HISAT2 | minimap2 |
|---|---:|---:|---:|
| read pairs withheld, most of them for want of a mate | 0.1 to 0.5 % | 3.5 to 8.2 % | 1.2 to 6.2 % |
| added DNA counted as RNA, breast, 30 and 60 % | 13.5, 4.3 % | 12.3, 4.3 % | 10.1, 3.8 % |
| lymphoma | 12.8, 6.0 % | 13.2, 6.1 % | 13.0, 6.4 % |
| RNA counted as DNA, breast | 13.0, 24.4 % | 13.8, 24.6 % | 16.5, 27.4 % |
| lymphoma | 10.4, 17.0 % | 10.3, 16.6 % | 10.2, 15.9 % |
| fragments at other genes than without the DNA, breast | 4.8, 6.4 % | 5.0, 7.2 % | 5.5, 8.3 % |
| lymphoma | 4.0, 6.9 % | 4.1, 6.9 % | 4.0, 7.3 % |

Compare them by these shares and not by fragments. HISAT2 makes fewer errors than STAR in all four, 72,256 for 78,063
fragments in the first, but it also places fewer read pairs: between 3.1 and 9.6 % of them are withheld over all
libraries tried, with and without DNA. Of its added DNA a smaller share is counted as RNA in one mixture of the four, and
of its RNA a smaller share as DNA in two. The genes are further off in all four.

The default `--sj-strand-tag auto` reads both tags on every spliced record. One usable tag or two agreeing tags give the
junction strand. Disagreement is a contradiction and the alignment is withheld. A tag with a value other than `+` or `-`
reads as absent. When several records describe one mate's same alignment, Rigel combines their strand observations. An
absent tag contributes no evidence. Opposite observations contradict each other even when one record is primary. Each
usable alignment still counts once.

If no tag gives the fragment a strand, `auto` uses the transcripts that contain **all** its observed junctions.
They must agree on a definite strand. This check precedes exon filtering and does not use the alignment
orientation. An ambiguous annotation supplies no strand observation. As for tagged reads, a qualified
fragment contributes once, at the first of its junctions in the direction of transcription. Tag counts in the log and in
`summary.json` (`alignment_stats.sj_strand_tag`) still describe the original records.

An explicit tag or ordered list (e.g. `--sj-strand-tag XS ts`) uses the first usable requested tag on each record
and disables annotation inference. Use `--sj-strand-tag none` to disable both sources. The library is quantified
as unstranded when no junction can train the strand model. The selected mode is recorded in `config.yaml`.

---

## Recipes

### STAR-aligned BAM

STAR writes the `XS` tag only when run with `--outSAMstrandField intronMotif`. Its unsorted output is grouped by read
name except for chimeric multimappers written within the BAM, so collate it first:

```bash
samtools collate -@ 8 -o STAR_out/Aligned.collated.bam STAR_out/Aligned.out.bam

rigel quant \
    --bam     STAR_out/Aligned.collated.bam \
    --index   index/ \
    -o        results/ \
    --threads 16 \
    --seed    42
```

### Repeating a run with TSV tables

```bash
rigel quant --bam sample.bam --index index/ -o results/ --threads 1 --tsv
rigel quant --config results/config.yaml      # rerun later from the emitted config
rigel export results/ --format tsv            # or convert existing Feather outputs afterward
```

The same BAM, index, options and seed give the same tables at any number of threads, and in whatever order the read
pairs stand in the BAM. The default seed is fixed. Reads that look alike can change places in the annotated BAM all the
same. A build for another processor can round the last digit of some functions differently, which can move fragments
between near-identical isoforms and hardly between genes. `scripts/design/compare_repeats.py` compares two runs
([TESTING.md](TESTING.md#repeatability-on-a-fixed-library)).

### Inspect read assignments

```bash
rigel quant \
    --bam sample.bam --index index/ -o results/ \
    --annotated-bam results/annotated.bam

# Tally the fragments by ZF value (3 annotated, 17 nascent, 5 gDNA by the EM, 37 intergenic gDNA):
# first mate, primary, non-supplementary — one record per fragment
samtools view -f 64 -F 0x900 results/annotated.bam \
    | awk '{ for(i=12;i<=NF;i++) if($i ~ /^ZF:i:/) n[substr($i,6)]++ } END { for(v in n) print v, n[v] }' \
    | sort -n
```

### Exclude multimappers, profile the EM

```bash
rigel quant --bam sample.bam --index index/ -o results/ --no-include-multimap
rigel quant --bam sample.bam --index index/ -o results/ --emit-locus-stats  # -> locus_stats.feather
```

---

## Upgrade and migration

### From 0.8.3 to 0.9.0

- **Build every index anew.** The index format goes from 14 to 15, and `rigel quant` refuses any other: two exons with
  fewer than four bases between them are now one, and the index records whether the genes of ribosomal RNA are there.
  Use a fresh directory for each.
- **Ribosomal RNA genes are required.** `rigel index` refuses an annotation that lacks one. Run `rigel rrna` on yours
  first, or give `--allow-missing-rrna`.
- **Write into fresh directories.** A run into a directory that 0.8.3 wrote is refused until its `config.yaml` is moved
  aside, and `rigel report` reads only the runs of its own version, so keep a 0.8.3 environment for reports of old ones.
- **An option is gone.** `--intron-overhang-tolerance` has no successor, because the bases themselves decide. A command
  that gives it fails. Every `config.yaml` that 0.8 wrote holds its key, `intron_overhang_tolerance`: delete the line,
  or repeat the run on the version that wrote it.
- **`summary.json` has changed** (schema 12 to 13). `calibration.capture_response` holds how far the corrections for
  capture are applied and what shows the capture, and `gdna_capture_weight` is now the same number. In an uncaptured
  library it is close to 0 and seldom exactly 0, so change a script that takes any value above 0 for capture.
  `unstranded_capture_warning` is new. Gone are `strand_model.junction_classes`, `length_tables.bound` and
  `length_tables.rna_captured_fraction`.
- **Estimates move**, those of near-identical isoforms most, for the EM converges where 0.8.3 stopped at its budget. Do
  not compare samples that different versions counted. [Accuracy against 0.8.3](#accuracy-against-083) shows what got
  better and what got worse. To compare the versions yourself, use `--assignment-mode fractional`.

An index, a `summary.json` or a `config.yaml` of 0.8.2 or before is refused in the same way. A directory that such a
version wrote is refused until all of its files are moved, for it holds no lock file.

### Running concurrent jobs and recovering interruptions

- **Concurrent jobs.** Give each sample, job and array task its own `-o`. The file `.rigel.lock` in a directory keeps
  commands apart that would disturb each other: the second one stops at once with an error. Leave that file in place. On
  a network file system the locks hold only if it supports file locks across its clients.
- **Shared indexes.** Any number of runs can read one index at a time. A rebuild and a run exclude each other. A run
  that may not read the index's lock file is refused, since it could not tell whether the index is being rebuilt:
  `chmod a+r index/.rigel.lock` opens it. The file is hidden, so `chmod a+r index/*` passes over it. Versions before
  0.9.0 do not look at this lock.
- **Interrupted runs.** A directory without `summary.json` holds no complete run. Start the same command again, with the
  same `--annotated-bam` path if there was one. Rigel removes what the interrupted run left: every file with the name of
  a product, and a hidden one where it can tell that it is its own. Other hidden files (`.rigel-stage-*`, `.NAME.*.tmp`)
  are left for you to look at. Do not delete them by wildcard while a run may be active.
- **Your own `config.yaml`.** A run replaces the `config.yaml` in its directory only if Rigel wrote it there and nobody
  changed it since. Move any other aside, or use a fresh directory.
- **Repeating a run elsewhere.** If the saved run wrote an annotated BAM, a repeat into another directory needs a new
  `--annotated-bam` path, so that it does not replace the first one's.

---

## Known limitations

This is what Rigel 0.9.0 gets wrong, as far as it is known: first what concerns every library, then captured libraries,
libraries without strands and special cases.

| Your library | Read |
|---|---|
| any | [Every library](#every-library) |
| had its exons captured, as an exome or a panel; archived tissue comes first there | also [Captured libraries](#captured-libraries) |
| keeps no strands, or keeps them in part | also [Libraries without strands](#libraries-without-strands) |
| holds the RNA of a few captured genes, of single cells, or next to no RNA | also [Special designs](#special-designs) |
| is of yeast, a bacterium or a virus, or is read against a cut-down or a mixed reference | also [Small genomes and references](#small-genomes-and-references) |

[Accuracy against 0.8.3](#accuracy-against-083) has the tables, and what got worse.

A number is *real* if it comes from public reads or a cell line, and *simulated* if it comes from a library whose truth
is known. Genes, or transcripts, are *off by* the sum of `|count - truth|` over all of them, in fragments. The number of
0.8.3 stands in brackets, or before the arrow, where there is one. Both versions read the same alignments with
`--assignment-mode fractional`. Most simulated libraries hold human chromosomes 21 and 22 alone, so 10 million fragments
there are as deep as about 350 million over a whole genome. A number shows how large an effect was in those libraries
and does not predict it for yours. Most entries link to a GitHub issue, where the work continues.

### Every library

**Where there is little gDNA, a counter that ignores it can be nearer to the truth.** Against qPCR of 611 genes in two
reference RNAs (real, heat-degraded, not captured) the fold changes of Salmon were off by a factor of 1.45 at the median
with 100 ng of RNA and of 1.75 with 20 ng, those of Rigel by 1.56 and 1.95 (1.56 and 1.94). The cause is not known. In
captured libraries of the same RNAs the two are alike, and with 60 % captured gDNA added Rigel is nearer, 1.68 for 1.84
(1.71).

**RNA that the annotation lacks is counted as something else** ([issue #12](https://github.com/mkiyer/rigel/issues/12)).
Its unspliced fragments count as gDNA. So does RNA that crosses an annotated exon or intron on the other strand, where
the annotation has transcripts on one strand only. A read pair with a splice that no one transcript holds is withheld
(`unannotated_splice` in `summary.json`), and the neighbouring genes take part of the rest. Most annotations lack the
genes of ribosomal RNA, which is most of the RNA in a cell, so add them ([rigel rrna](#rigel-rrna)). In a simulated
library with strands, of 10 million fragments without gDNA, the most highly expressed genes were taken out of the
annotation:

| genes left out | their RNA, with its nascent part | assigned to gDNA | gene error, the genes left | transcript error, the genes left |
|---|---:|---:|---:|---:|
| none | 0 | +3,354 | 11,114 | 135,740 |
| the most highly expressed | 651,488 | +580,546 | 11,295 | 127,931 |
| the 3 most highly expressed | 1,007,134 | +634,551 | 50,998 | 159,491 |
| the 10 most highly expressed | 1,785,458 | +1,063,242 | 66,430 | 147,358 |

An annotation with gaps does the same. With the 3' end cut from a quarter of the genes and one gene in twenty missing,
461,756 fragments of that library count as gDNA. Captured RNA without added DNA (SEQC2, real), read three times from the
same alignments, 4.0 million fragments, gives 35,678 fragments of gDNA with GENCODE 50 (26,291), 81,148 with GENCODE 44
(34,704) and 221,126 with RefSeq's curated genes (176,729), where 136,153 lie between the genes. It holds so little
gDNA, about 10,000 fragments, that its capture is read from RNA, and each annotation leaves other RNA to show it. In
archived tissue with 30 to 60 % DNA (real, two captured libraries and one that was not) GENCODE 44 shows the capture as
GENCODE 50 does. The genes that both hold then move by 27,282, 46,685 and 33,893 of 1.8 to 3.3 million fragments
(51,785, 48,347 and 45,854). Use the most complete annotation there is, and one index for all samples that you compare.
A run names the regions without a gene that hold the largest excess, in the log and in `summary.json` (`unannotated`),
and warns where together they hold more than any annotated gene.

**What counts as spliced depends on the aligner.** Rigel takes a fragment that is spliced across an annotated junction
for certain RNA. Errors go both ways:
- *Some spliced RNA is not counted as spliced.* A skip of under four bases is a deletion and no splice. Where too few
  bases are left to splice, an aligner runs the read on into the intron, and Rigel takes those bases for the next exon's
  only as far as both begin with the same ones. One other base there, though it may be a sequencing error, rules the
  splice out. The pair then counts as unspliced, or is withheld if it is no molecule without the splice. That concerns
  0.03 to 0.10 % of the spliced pairs in five human libraries, 1.3 % in a mouse library whose fragments are hardly
  longer than its reads, and 0.2 to 1.4 % in seven of archived benign breast tissue (real). It is not the same at every
  gene: in the archived library with the most mismatches, 2.15 in 100 bases, 59 of 1,785 genes with 200 fragments or
  more lose over 3 % of their count. In a simulated library of that kind, two million pairs without capture, the genes
  are off by 16,108 fragments (13,856).
- *Some gDNA is taken for RNA* ([issue #140](https://github.com/mkiyer/rigel/issues/140)). An aligner can splice a read
  of gDNA without reporting that it also fits unspliced. Where the bases beyond the junction are also those of the
  intron, Rigel reads it as unspliced. Where they are not, it counts as RNA and helps to teach the strands, unless its
  mate holds a base of the intron. Of 8.0 million read pairs of DNA of an archived genome 1,274 count as spliced, and of
  7.9 million of an exome 32,984 (real, STAR at the recommended settings).
- *A read that is spliced within such shared bases* counts as unspliced, although it is as likely spliced RNA as gDNA
  ([issue #120](https://github.com/mkiyer/rigel/issues/120)). Calibration's error on simulated libraries with 5 % gDNA
  rises by up to half a per cent of their gDNA (measured before 0.9.0).

**Reads that fit several places** ([issue #10](https://github.com/mkiyer/rigel/issues/10),
[issue #78](https://github.com/mkiyer/rigel/issues/78)). Where the genome repeats itself, gDNA that an aligner reports
at several places is partly called RNA, and RNA is split wrongly between the copies of a gene. In a simulated captured
library of 98 % gDNA 5.3 % of such gDNA was called RNA, against 1.4 % with every read at its true place. Such reads also
join genes into one locus, which held 61 to 78 % of the fragments of the simulated libraries that STAR aligned (both
measured before 0.9.0). The EM works with one gDNA rate per locus, which it scales by the density of gDNA on each
reference (`gdna_reference_scales` in `summary.json`). Within a reference calibration's local estimates enter only
through their sum.

**gDNA of the mitochondrial genome** ([issue #78](https://github.com/mkiyer/rigel/issues/78)). The scale of `chrM` keeps
its gDNA from being counted as RNA of its genes, with two exceptions:
- *Libraries without strands.* Nothing distinguishes RNA from gDNA on a genome that has no introns, so `chrM` gets no scale
  that would correct it. Its genes gain as much from added DNA as with 0.9.0.
- *Fragments that also fit between the genes of `chrM`.* A multimapper's place outside every gene is priced at the gDNA
  rate between the genes of the whole genome, `gdna_bulk_density`, on every reference.

**TPM can depend on a few fragments of short RNAs.** TPM divides a count by the effective length, the number of places
at which a fragment of the library fits into the transcript. RNAs that are shorter than most fragments, as snoRNAs and
mitochondrial tRNAs are, have next to none (`1` at the least). A few fragments there weigh as much as thousands on an
mRNA, and every other TPM falls by what they take. In 86 public human libraries (real) the transcripts with an effective
length of 10 or less hold 0.2 to 54 % of all TPM, 8.5 % at the median and more than a fifth in 26 of them, on 0.4 % of
the RNA's fragments at most. In one library of archived tissue 48 fragments hold 37 %. 0.8.3 is no different. Section 05 of `rigel report` reports
this short-RNA share of annotated TPM directly, and what the same transcripts hold of `tpm_cond`. So the TPM of two
samples can differ at every gene for this alone. Compare samples by `count`, each scaled by the median ratio of its genes,
as DESeq2 does. Within a sample, compare mRNAs by TPM over the protein-coding transcripts alone.

**`tpm` and `tpm_cond` answer different questions about a short RNA**
([issue #182](https://github.com/mkiyer/rigel/issues/182)). `tpm` takes it that short RNA was broken up as the long RNA
was, and that the fragments too long to fit were lost with it. So it multiplies its count by one over the share `F` of
the library's fragments that fit, which is large and uncertain where few do. `tpm_cond` leaves `F` out.
- *Where a short RNA is sequenced whole or nearly so*, as snoRNAs and Y RNAs are, `tpm` is far too high and `tpm_cond`
  nearer. In four libraries of human total RNA (real) the transcripts of up to 150 bases hold 1.81 to 5.50 % of `tpm_cond`,
  1.80 to 5.26 % of Salmon's TPM and 5.81 to 11.14 % of `tpm`. In archived tissue (real) those with an effective length
  of 10 or less hold 51 % of `tpm` in one library and 20 % of `tpm_cond`.
- *Where it was broken up as the rest was*, `tpm_cond` is too low by the factor `F`. In simulated libraries, which are made
  so, with fragments of 213 ± 86 bases, it is 0.35 of the truth at 150 to 200 bases, 0.61 at 200 to 250, 0.75 at 250 to
  300 and 0.99 or more beyond 400.

`F` differs between libraries, so neither column compares short RNAs between samples whose fragments differ in length.

**Transcripts that no fragment can come from** ([issue #177](https://github.com/mkiyer/rigel/issues/177),
[issue #189](https://github.com/mkiyer/rigel/issues/189)). A transcript that is shorter than every fragment of the
library, or whose every place covers a gap of the genome ([Mappability](#mappability)), has an `em_effective_length` of
0 and a count of 0. In human libraries read against GENCODE 50 these are some thirty transcripts of under 24 bases. A
fragment that lies over one of them is then another transcript's or gDNA's. `effective_length`, by which TPM divides,
stays at `1` at the least.

To keep the gDNA of a fragment in one place, a locus also takes in the genes that lie wholly between the two mates of a
pair, or that the pair covers although they cannot hold it. So a few loci are larger than in 0.9.0.

**Near-identical genes and transcripts cannot be told apart** ([issue #34](https://github.com/mkiyer/rigel/issues/34)).
Nearly every read fits each of them, as with *SMN1* and *SMN2* or *C4A* and *C4B*, so only their sum is reliable. The
smallest change can move fragments from one to another. One read pair left out of a real K562 library without strands,
of 2.3 or 2.5 million pairs, moves 1,747 to 16,262 fragments between single genes (46 to 7,381), and 140 to 285 if
near-identical genes count as one (11 to 47). `--sequence-reference` names the transcripts whose sequences are the same
([Identical transcript sequences](#identical-transcript-sequences)).

Isoforms of one gene that differ by little more than their ends are no better: the EM tends to give all of their
fragments to a few of them. Over five simulated libraries of a test genome with clusters of ten such isoforms the
transcripts are off by 385,291 fragments (261,752) and the genes by 37,283 (36,908). When 1 % of gDNA is added to a real
K562 library of 2.5 million pairs, 26,199 fragments move between isoforms (12,558) and, with near-identical genes as
one, 4,464 between genes (2,475). Even the end from which the genome is read matters: four real libraries of 0.7 to 3.6
million fragments differ by 200 to 13,427 of them between genes, most of these between the copies of the ribosomal
repeat. With the copies as one it is 200 to 3,229. `iteration_limit_loci` in `summary.json` counts the loci at which the
EM stopped at its limit before it had settled, and `squarem_stop_reason` in `locus_stats.feather` names them.

**Nascent RNA is known per gene and not per span** ([issue #13](https://github.com/mkiyer/rigel/issues/13)). Spans that
overlap, with ends further apart than `--end-tolerance`, cannot be told apart, so read a family of them together
([nascent_quant](#nascent_quantfeather--nascent_quanttsv)).

**A nascent count is no proof of transcription.** Unspliced RNA and gDNA look alike, and much gDNA is counted as nascent
RNA: nearly all that Rigel takes for RNA in introns, and part of that on exons. Of 12.1 million fragments of captured
gDNA alone (real, two libraries of SEQC2) 3,794,371 are counted as nascent RNA (6,193,647) and 128,541 as annotated RNA
(2,083,743). In real mixtures of archived tissue with 10 to 60 % DNA, all with their strands, 11 to 48 % of the nascent
RNA is the DNA that was added where the library was captured, and 3 to 16 % where it was not. So where a locus holds
much gDNA (`count_gdna` in `loci.feather`), do not take a gene for transcribed on its nascent count alone.

**A library with few junctions shows little of its strands.** Whether a library keeps its strands is learned from its
spliced reads, and the reads of one junction are not independent. So it shows in how many junctions agree and not in how
deep they are. Of 200 pairs on one strand at three junctions the rate is read as 0.83, and the strands count for next to
nothing. At ten junctions they keep nearly eight tenths of what they could show, and at twenty nearly all. A deep
junction whose reads lie on the other strand costs a small panel part of them: beside twenty with 100 pairs each, one of
100 leaves eight tenths and one of 2,000 four tenths. Beside a hundred junctions next to nothing is lost.

Single pairs that lie on either strand at many junctions, as misplaced gDNA would, weaken the strands as well: four for
every junction of 20 take a rate of 0.90 to 0.74. In a small library one of them can decide: in 7 of 20 simulated ones
of 17,000 to 57,000 pairs a single one moved between a quarter and a little over half of the fragments between RNA and
gDNA. In a real library of captured DNA alone, 206,227 fragments, three spliced pairs show the strands. One of them less
moves 1,957 fragments from RNA to gDNA. `strand_model.sj.n_sj` in `summary.json` is the number of junctions.

**Strand errors that differ from place to place cost some accuracy.** In a library with strands a small share of the RNA
is read on the wrong one, and that share is not the same everywhere. `strand_scatter` in `summary.json` is its standard
deviation from junction to junction: 0.0038 about a mean of 0.0008 in K562 total RNA with 81 million read pairs (real).
Rigel allows for that, so much RNA whose own share lies a little above the library's is no evidence of gDNA, but
something is left. In simulated libraries of 10 million fragments, 5 % of them gDNA, with 1 % of the RNA on the wrong
strand, a `strand_scatter` of 0.012 puts the genes off by 13,740 instead of 12,489 fragments without capture (25,978
instead of 12,067) and by 63,309 instead of 52,647 with it (144,546 instead of 63,551). Check libraries with more than a
few reads in a thousand on the wrong strand. Short fragments can lie on the wrong one far more often than long ones. In
12 libraries captured with one exome kit (real) 3.5 to 10.6 % of the spliced pairs of 50 to 59 bases do, and 0.1 to 0.9
% of those of 100 or more. Rigel learns one rate for all lengths, from the spliced pairs, and unspliced fragments are
shorter. So in these libraries about twice as much of the unspliced RNA lies on the wrong strand as Rigel expects, and
some of it is counted as gDNA.

**Where there is little gDNA or none, some RNA is counted as gDNA.** A gDNA share of a few per cent is therefore no
proof that a library holds any. Of the 81 million read pairs of K562 total RNA, whose own gDNA is far below 1 %,
1,439,780 count as gDNA (1,124,908). In uncaptured SEQC2 RNA with 18 % of K562's gDNA, with strands, 293,766 of 4.0
million RNA pairs count as gDNA (253,427) and 109,929 of 0.9 million gDNA pairs as RNA (115,281). Nearly all of the RNA
counted as gDNA is unspliced, and two thirds of it lie in introns or between the genes, so the genes hardly change:
against this version's own reading of the RNA alone, near-identical ones as one, they are off by 11,317 fragments (all
real). Of eight simulated libraries of 10 million fragments without gDNA six have 115 to 6,362 counted as gDNA on `a7eb0bd6`
(6,336 on `ac504f86`; [issue #160](https://github.com/mkiyer/rigel/issues/160)), and the two captured ones without
strands 33,803 and 29,294 (101 to 5,093 in all eight).

### Captured libraries

**Archived tissue.** RNA of archived (FFPE) tissue is broken, and a captured library of it often holds much gDNA, with
only a fragment or two of it on each exon. Of 46 captured libraries (real, most of them of archived tissue) the capture
is recognised in 42 (9). Six of them are mixtures of two others with genomic DNA whose read pairs are known. Of its 4.89
million pairs 394,664 are counted as RNA (927,479 of 4.66 million; 0.8.3 gave 0.23 million more to gDNA without marking
them), and of the 7.18 million other pairs 802,163 as gDNA (505,838), the libraries' own gDNA included.

**The price is RNA that is counted as gDNA.** Where genes lie on one strand only the strands tell how much it is (across
three archived RNA libraries titrated at four DNA levels). Scored by fractional-mode likeliest labels, with 60 % gDNA
added 53,641 of 283,763 unspliced RNA pairs of a breast biopsy are counted as gDNA (15,945), with 30 % 24,771 (15,097),
and with 30 % 69,345 of 946,597 of a lymphoma (35,223). Two thirds of them or more lie over the ends of exons or in
introns. Yet both errors together are smaller than before: 85,751, 59,097 and 149,189 pairs (260,336, 101,149 and
239,188). Scored in the default sampled mode (`--assignment-mode sample`, where read labels add up to the reported
counts; `--seed 42`), both errors are larger on ambiguous pairs for both versions, while 0.9.0 retains a large margin
over 0.8.3: on the breast biopsy with 60 % gDNA, 0.9.0 counts 45,983 DNA pairs as RNA (4.3 %) and 69,355 RNA pairs as
gDNA (24.4 %; 115,338 combined, genes off by 37,002 fragments) against 0.8.3's 263,372 (24.7 %) and 17,932 (6.3 %;
281,304 combined, genes off by 143,943 fragments); at 30 % gDNA, 0.9.0 counts 41,048 (13.5 %) and 37,015 (13.0 %; 78,063
combined, genes off by 27,810 fragments) against 0.8.3's 90,247 (29.7 %) and 21,370 (7.5 %; 111,617 combined, genes off
by 51,807 fragments). In a library
that was not captured 0.2 % of the unspliced RNA is counted as gDNA (0.3 %). The last fragments of weakly expressed
genes go first. With 60 % captured gDNA added to two reference RNAs 36 and 28 more of 611 genes that qPCR finds are left
without a fragment (17 more and 19 fewer), while 160 genes that it does not find in one of them gained 3 fragments
(555).

In the other libraries the truth is not known. But gDNA lies on both strands alike, so it is twice what lies against the
only gene of a place, less the strand errors. That is 2 to 3 % too much here, because the strand errors are those of the
spliced fragments, and unspliced ones are shorter and lie on the wrong strand more often. By this measure the exons of
the 46 hold 1,983,242 unspliced fragments of gDNA. Taken library by library, 120,357 of these are counted as RNA
(452,490) and 7,693 fragments of RNA as gDNA (none). Both numbers are what is left when the two errors of a library are
set against each other. Pair by pair more is wrong in both directions. With the introns and the fragments over the ends
of exons it is 12.99 million, and Rigel counts 12.87 million as gDNA (10.32). Errors in both directions cancel in that
sum: over the ends of exons at least 554,307 are too many (none), and inside exons up to 689,996 too few (1,787,306).
Three libraries read without their strands have 54,064 of 102,508 counted as RNA (73,278).

**The gDNA found in captured archived tissue depends on the depth.** The two halves of 27 such libraries (real), run
apart and added, hold 3 to 20 % less gDNA than the whole library in 25 of them, and 3 % more in the other two. What is
missing is counted as RNA, thinly spread over many genes and introns. It lies where a place holds few fragments, at the
ends of exons above all. In three tumours with much gDNA it is 5 to 14 % (18 to 39 %). Archived tissue that was not
captured does not show this: there the halves of 16 libraries hold between 3 % less and 21 % more. So compare the gDNA
of two captured samples only at a like depth, or bring the deeper one down to the other's first (`samtools view -s`).
Chance alone matters little: leaving out a random tenth of the read pairs, and allowing for it, moves the gDNA of these
libraries by 23,341 fragments at most, where it was up to 337,928.

**A shallow captured library shows only part of its capture** ([issue #23](https://github.com/mkiyer/rigel/issues/23)).
Where most captured exons hold one fragment of gDNA or none, chance gives the same pattern as weak capture. Only more
reads or more gDNA would show it. Five simulated panels at the depth of about 35 million read pairs over a whole genome,
0.8.3 → 0.9.0:

| gDNA | gDNA fragments | gDNA, counted minus true | gene error | transcript error |
|---|---:|---:|---:|---:|
| 1 % | 50,363 | −25,272 → +3,528 | 168,236 → 127,916 | 1,512,945 → 1,319,976 |
| 5 % | 250,975 | −5,982 → +6,695 | 92,124 → 81,693 | 894,731 → 830,778 |
| 50 % | 2,498,874 | +8,783 → +18,044 | 68,690 → 53,960 | 406,788 → 401,337 |

**With little gDNA the capture can hardly be seen** ([issue #89](https://github.com/mkiyer/rigel/issues/89), [issue
#83](https://github.com/mkiyer/rigel/issues/83)). Rigel reads how strongly a place was captured from its gDNA alone. The
library's RNA only helps to decide whether that is applied, and how far to RNA. Without any gDNA the transcripts of a
captured library are as wrong as with no correction, and part of its nascent RNA is counted as annotated RNA. A little
gDNA helps the genes first. Simulated captured libraries with strands, 10 million fragments, 212,000 to 224,000 of them
nascent RNA:

| gDNA | gDNA fragments | `gdna_capture_weight` | gDNA pool | nascent pool | annotated pool | gene error, 0.8.3 → 0.9.0 | transcript error, 0.8.3 → 0.9.0 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 % | 0 | 0.00 | +1,379 | −84,561 | +83,182 | 201,954 → 202,144 | 786,863 → 786,736 |
| 0.1 % | 10,000 | 0.80 | +7,974 | −60,363 | +52,389 | 205,606 → 178,785 | 789,852 → 739,817 |
| 0.3 % | 30,000 | 1.00 | +6,162 | −34,460 | +28,298 | 125,955 → 94,101 | 1,441,972 → 611,314 |
| 0.5 % | 50,000 | 1.00 | +1,453 | −22,026 | +20,573 | 101,865 → 98,434 | 965,097 → 556,535 |
| 1 % | 100,000 | 1.00 | +1,368 | −17,415 | +16,047 | 69,456 → 57,116 | 755,916 → 476,883 |
| 5 % | 500,004 | 1.00 | +13,762 | −32,572 | +18,811 | 58,504 → 53,771 | 501,088 → 401,091 |

Real libraries may need more: of the 46 above four are taken for uncaptured, all of them RNA of cell lines with about 1
% gDNA, and so is a further library, of a frozen tumour with less. In each at most 4,200 more fragments of gDNA are then
counted as RNA. At 0.1 % gDNA a captured exon holds a fragment or two, and the split between isoforms depends on which
exon happens to hold one, so regard the isoforms of such a library as unknown. `chance` is no surer there.
Two of SEQC2's captured RNA libraries without added gDNA (real, 5.7 million pairs each) get a chance between 0.003 and
0.56 when their reads are drawn anew or a tenth of them is left out, and between 45,527 and 102,582 fragments of gDNA.
Leaving out one read pair in a hundred moves that number by 4 % at most. What little is read there was made from RNA
that was mistaken for gDNA. The more junctions such a library has, the surer its RNA seems to follow, and then false
readings are applied.

**A `chance` of 0.67 is no doubt about the capture** where `exons_raised` is near 1. It is the least that a library gets
whose exons show the capture for certain ([summary.json](#summaryjson)), and 31 of the 46 above have it or hardly more
(0.67 to 0.69), because their RNA does not follow the readings. The corrections for gDNA are then applied by two thirds
and those for RNA hardly at all. A library that nobody captured gets a chance near 0: 0.003 at most in 48 real ones of
human tissue and cell lines, K562 total RNA at 81 million read pairs among them, and in 40 runs on yeast and *E. coli*.
Without strands there are exceptions ([Libraries without strands](#libraries-without-strands)).

**Three questions are answered once for the whole library**, and where the reads leave one open a small change can turn
the answer. *Was it captured at all?* With next to no gDNA a single read pair can turn that. In one of the two SEQC2
libraries above, one pair more, put where it tells most, moves 26,239 of 5.7 million fragments from RNA to gDNA (7), and
one gene less 27,950 the other way (real). Two reference RNAs of 1 ng with 1 to 2 % gDNA, each cut in two in three ways,
were taken for uncaptured in one half or in both in five of the six cuts, which hardly moved the genes. *Was the RNA
captured as the gDNA was?* It lies open in 6 of 27 captured libraries of archived tissue (real). In two of them, breast
tumours, one gene moves 7,461 and 9,406 fragments between annotated and nascent RNA. And a little gDNA can open it. An
archived lymphoma answers no by itself and with 20 or 30 % of captured DNA added. With 10 % three draws of the same DNA
give a `chance` from 0.81 to 1.00, and its genes are 55,640 to 93,391 of 1.47 million fragments off its own reading
without added DNA, for 35,701 with 5 % and 46,891 with 20 % (0.8.3: 35,529 with 10 %). An archived breast biopsy
(`SRR26217842`) leaves it open by itself and with 5 or 10 % of captured DNA added, answers yes with 20 %, and no with
30 %. The answer stands in
`junction_evidence`, and near 0 it is open. So do not compare captured libraries of archived tissue whose answers
differ. *Were a few places captured strongly, or nearly all?* In one captured reference RNA with about 1 % gDNA (real)
one sample of 1.6 million fragments gets 25,565 of gDNA and five others 12,402 to 13,325. The strands show 11,000 to
18,000 in each of the six. The answer stands in `gdna_capture_saturation`: 71 in the one and 2,234 to 3,136 in the
others.

**Much RNA masks an exon's gDNA** ([issue #83](https://github.com/mkiyer/rigel/issues/83)). Under thousands of RNA
fragments a few dozen of gDNA cannot be seen, even with strands. Rigel then relies on the ends of the exon and, across
each splice, on the end at the other side. Three errors are left:
- a captured exon with much RNA whose neighbours show no gDNA either reads `1`, and part of its RNA is given to other
  isoforms;
- a long, highly expressed exon of which a probe covers only a part, such as one whose untranslated tail the panel
  leaves out, is read as captured from end to end, and its isoforms' lengths are then wrong;
- an exon without a probe between two that have one is often taken for captured, above all in a shallow library.

**More copies look like capture** ([issue #132](https://github.com/mkiyer/rigel/issues/132)). gDNA is raised where a
probe caught it, and also where the sample holds more copies of a segment, as a tumour may. gDNA alone cannot tell the
two apart. An amplified segment of a captured library is read as captured more strongly than the rest, though by less
than its gDNA is raised, and part of that gDNA is counted as RNA. In real mixtures of captured DNA and RNA of ten cell
lines (SEQC2), half of it DNA, the genes of one such segment of chromosome 17 are off by 14,677 fragments with strands
(17,236) and by 73,745 without (185,127). The ribosomal repeat is such a segment in every library, with hundreds of
copies in a genome and a few in the reference. Where a capture correction is applied its 28S and the precursor 45S can
hardly be told apart, so read the ribosomal genes of a captured library as one group. Without capture an amplified
segment is not taken for capture, because the space between its genes is raised as much as they are.

**Two genes that share captured exons** can take each other's RNA. An error in how strongly the shared exons are read as
captured looks like RNA of the other gene. Read such genes as a group.

**What Rigel assumes of a panel**, and cannot check:
- *The probes bind where the annotation puts them* ([issue #3](https://github.com/mkiyer/rigel/issues/3)). A probe also
  binds exact copies of its target, in an intron, a paralog or between genes. In a simulated panel where every such copy
  was captured as well, the gDNA called RNA rose 2.7-fold (measured before 0.9.0).
- *RNA was captured as gDNA was* ([issue #46](https://github.com/mkiyer/rigel/issues/46)). How far it follows the
  differences among captured places is estimated from its junctions. How much of the whole enrichment it shares no
  library can show from the inside. In SEQC2 RNA was enriched 182-fold where gDNA was 247-fold. A panel whose RNA uses
  up its probes would differ more.
- *A longer fragment is captured better, but only in proportion to its length*
  ([issue #27](https://github.com/mkiyer/rigel/issues/27)). A probe that needs a stretch of overlap before it holds a
  fragment favours long ones more, and some gDNA is then counted as nascent RNA.

**At 5 % gDNA calibration misses its own target** ([issue #91](https://github.com/mkiyer/rigel/issues/91)). In the
simulated captured library with strands, 10 million fragments, its error over exons, introns and their boundaries is
8.64 % of the gDNA beyond what chance explains (`(78,903 − 35,709) / 500,004`), where the target is 5 % (9.70 %). Every
other supported library of that benchmark with 5 % gDNA or more meets it. With 1 % and strands it is 14.6 % without
capture and 17.2 % with it. The captured ones without strands miss it, with 26.7 % at 5 % gDNA and 11.5 % at 50 %. Much
of the error is at the ends of exons, where too much is assigned to gDNA. The totals of the library can look right all
the same, because errors in both directions cancel in them.

### Libraries without strands

**An unstranded captured library is unsupported** ([issue #4](https://github.com/mkiyer/rigel/issues/4)). Use a stranded
protocol for captured libraries. Without strands gDNA on the captured exons is distinguished from RNA only by the
regions around them and by the splices that RNA would have left, and the split can be far off in either direction. Take
captured RNA with captured DNA of the same samples, the strands removed (SEQC2, real, two mixtures at each level). Rigel
finds 213,049 of the 639,291 DNA fragments at 5 % DNA (139,623), 506,273 of 1,348,839 at 10 % (317,913) and 1,258,582 of
3,033,828 at 20 % (749,162). The rest is counted as RNA, and 274,757, 340,205 and 431,735 fragments of the RNA libraries
are counted as gDNA (64,966, 84,787 and 110,022). So at 5 and 10 % more fragments are counted wrongly in all than with
0.8.3, and at 20 % fewer. In the simulated library with 50 % gDNA, 10 million fragments, the genes are off by 203,300
fragments on the simulator's alignments (270,670) and by 233,486 on STAR's (307,935), about four times as many as with
strands.

Strands that are kept in part help by degrees. With 18 % captured DNA the genes of SEQC2's captured RNA (real, 3.7
million fragments), near-identical ones as one, are off by 209,842 without strands and by 84,927 where 85 % of the
fragments keep theirs.

Rigel warns, and sets `unstranded_capture_warning` in `summary.json`, where `capture_response.chance`, times the part of
its information that a fragment's strand loses in this library, is above one half. At a chance of 1 that is where fewer
than about 85 % of the fragments keep their strand, and at 0.67, as often in archived tissue, where fewer than 75 % do.
The warning changes no number. It is not given where the capture itself is missed, as with a panel of 30 genes or fewer
and often with one of 100, with next to no gDNA, or in a genome in which few genes have introns. And a captured library
that keeps more of its strands can lose gDNA without a warning: a mixture of VCaP's RNA and 478,591 pairs of its exome
DNA (real) has a gDNA count of 464,594 as sequenced, 447,802 with the strand kept in 95 % of the pairs and 426,462 in 90
%. As sequenced 412,232 of the DNA pairs are found (332,366).

**An uncaptured library can be taken for captured** if many exons end elsewhere than the annotation has it, as those of
genes that a program predicted do, or, in simulated libraries, if it holds several times more RNA than usual on the
strand opposite its genes. Of 19 real ones read against predicted genes one, RNA of a frozen tumour, gets a `chance` of
0.73, and 452,111 more of its 7.7 million fragments are counted as gDNA than without a correction. Against GENCODE its
chance is near 0. Most such runs warn, and an `exons_raised` well above 0 shows it. Use no predicted genes. gDNA whose
density jumps from one 1,500 bases to the next is taken for capture as well, with strands too (simulated).

**Genes of one exon.** They have no splice junction, so without strands nothing measured on them shows directly that
their fragments are RNA. Rigel compares their density with that of the gDNA elsewhere in the library. Where gDNA is high
and the gene's expression low, its count can be assigned to gDNA whole. A zero at such a gene can mean only that.

**Sparse introns** ([issue #82](https://github.com/mkiyer/rigel/issues/82)). An intron's gDNA is read against the
background between the genes. Where that predicts under one fragment for the intron, every fragment in it looks like an
excess, and some gDNA is counted as nascent RNA. With strands the intron's own correct this.

**RNA that lies near the 3' ends of its genes.** Without strands an exon's unspliced fragments are compared with the
spliced ones at its junctions, because RNA of an exon is spliced to other exons and gDNA is not. After degradation and
poly(A) selection most fragments come from the last few hundred bases of the transcripts. A last exon then holds many
that are too far from its junction to be spliced, and part of them is assigned to gDNA. In twenty simulated libraries of
40 genes, most of whose fragments lie so and a tenth of which are gDNA, the genes are off by 9,521 of 2 million
fragments (54,809).

**RNA of genes that the annotation lacks makes gDNA look long.** gDNA's fragment lengths are measured between the genes.
With strands the one that holds fewer fragments shows them nearly free of RNA. Without, RNA of missing genes is measured
with them, and where there is little gDNA it is most of what lies there. gDNA then looks as long as RNA, and some RNA is
counted as gDNA.

### Special designs

**Panels of few genes.** A captured panel of few genes may not be recognised as captured, because one gene is one piece
of evidence. With strands the capture is recognised (a `chance` above one half) in 39 of 88 simulated libraries with
panels of 1 to 20 genes, 360 of 381 with 50 genes, 147 of 152 with 150 genes or more and all 19 that hold every
expressed gene. With few strands or none it is 33 of 38 with 50 genes. In real reads without strands no panel of 30
genes or fewer was recognised, and one of two with 100 genes. In panels cut out of real captured archived tissue with
strands, with 30 or 60 % captured gDNA added, it is recognised in all 36 with 50 or 150 genes and in 6 of 12 with 20 (in
one of the 48), and in none of 42 without added gDNA. Such a panel leaves more gDNA among its RNA than an exome. With 30
% added 37 % of the gDNA at the targeted genes is counted as RNA with 50 genes and 25 % with 150 (51 and 43 %), where
the same genes in the whole library have 12 % (32 and 29 %). The genes are nearer to the truth than in 0.8.3 with 50 and
150 of them, but not with 20, where one gene can lose half of its annotated count to its nascent RNA. A panel of 121
genes with one short probe in the middle of each exon was missed as well (simulated), because such a probe raises no end
of a long exon. A capture that is missed leaves every length as it is without capture, and part of the gDNA on the exons
is counted as RNA. In 360 of the 640 with strands the RNA does not show the capture by itself: their genes are off by
some 89,000 fragments a library if it is missed and by some 64,000 if it is recognised. So if you captured a library,
look at `capture_response.chance` in `summary.json`. Near 0 the capture was missed, and no option can tell Rigel of it.
In a library of a few genes a single gene can also move that number by more than one half. Where only three of 500 genes
show the capture a single read pair can take it from 0.47 to 0.72, and 3,179 of 94,470 fragments at the other genes with
it, more than a new draw of their reads moves (2,283 to 2,606; simulated).

**Targeted genes that hold next to no RNA.** Part of the gDNA that probes pulled to a gene is counted as its RNA, and
that can be more than the gene's own. In real captured reads with strands, whose targeted genes were thinned to a tenth
and a hundredth of their RNA, it is 1 to 9 % of the gDNA. Before you trust a small count at a targeted gene, look at how
much gDNA its locus holds (`count_gdna` in `loci.feather`).

**A library of which only a part of the RNA was captured**, as when captured and uncaptured RNA are mixed, gets a
correction that grows with that part and is too strong in between. In two graded series of real reads RNA gets 0.50 and
0.57 of the logarithm of gDNA's enrichment where 40 % of it was captured, though by the mixing it has 0.31 in both.
Capture is recognised from some 15 % captured RNA on. Read the isoforms of such a library with care.

**Captured DNA with hardly any RNA, or none**, as a control may be. The strands of a library are learned from its
spliced reads, and that takes some hundred RNA fragments. With twenty RNA fragments among millions of DNA it stays open
whether the library keeps any. In four such simulated libraries with strands 156,099 of 38 million DNA fragments are
counted as RNA (2,013,007), and in six without 1,526,649 of 59 million (1,751,518). With no RNA at all it is 1,905,808
of 102 million over 17 libraries with strands (13,633,775) and 1,628,113 of 63 million over 12 without (9,728,032). Of
real captured gDNA nearly a third is counted as RNA ([above](#every-library)). Regard the DNA share of such a library as
unknown.

**Single cells.** Rigel reads one library a run and no cell barcodes, UMIs or read groups, so split a pooled BAM by cell
first. A protocol whose first read is a barcode leaves single reads of RNA, and Rigel refuses those.

### Small genomes and references

**A reference of a few genes**, such as a virus, a set of plasmids or a cut-down genome, shows little of four things:
- *The lengths of gDNA's fragments.* They are read between the genes, and no region there decides by itself. With one
  region or two that hold read pairs, RNA and gDNA are read with one law of lengths. With three the difference is used
  by a half at most, and with eleven by nine tenths (`length_tables.weight` in `summary.json`). In simulated uncaptured
  libraries of 1 to 20 genes, whose gDNA and RNA differ by 40 to 160 bases, the genes of 201 with strands are off by
  11,882 fragments in sum (4,218) and those of 229 without by 16,034 (6,436). Half of either sum comes from the third
  that hold two such regions or fewer. Where no read aligns between the genes and nothing shows the strands, half to two
  thirds of the gDNA is counted as RNA.
- *The background*, against which the ends of exons are read as well as an unstranded library's introns. If only one
  region between the genes has room for a fragment, the first gDNA fragment there still counts for much. In a simulated
  library of 300 genes it takes the chance of capture from 0.93 to 0.53 and the annotated RNA from 2,209 to 3,002 of
  12,124 pairs, where 3,609 are true (0.9.0: from 0.99 to 0.00, and from 2,129 to 3,924). With more pairs between the
  genes of the same design, the one pair that tells most can still move 131 of 7,836 (147 of 11,435, and 417 of 5,319 in
  0.8.3). Where few regions disagree, by chance, because some are transcribed or because an aligner places no read in
  some, it is uncertain, and some gDNA in the introns is counted as nascent RNA, or the reverse. In a
  simulated library of 72 genes with 9,156 fragments of gDNA, 52 of these are counted as nascent RNA where the four
  regions between the genes hold 60, 60, 200 and 200 fragments, and 957 where they hold 60, 60, 60 and 200. Where five
  regions hold 82, 119, 3, 4 and none it is 4,067. The log gives the background's rate, the number of regions and a
  "negative binomial size", which is the smaller the more the regions differ. Below 1 they can be explained in more than
  one way.
- *The capture*, because one gene, or several with no gap between them, is one piece of evidence. Where three hold all
  of it, one base more at the end of an unused exon, which closes the gap between two of them, moves 5,544 of 94,470
  fragments of other genes (simulated). Capture is recognised in 25 of 110 simulated captured libraries of 1 to 20 genes
  with strands. Their genes are off by 29,274 fragments in sum (12,418), and 40,797 of 205,608 gDNA fragments are
  counted as RNA (7,975). The reverse happens too. Where nobody captured a library with 500 annotated genes and three of
  them hold RNA on both strands at both ends of an exon, `exons_raised` is 0.90 to 0.99, and 0.23 to 0.46 where two do
  (simulated).
- *The side that RNA lies on.* The junctions show it, each for one, so a gene counts by those that it has. If the
  annotation has one of five genes on the wrong strand, the strands keep a quarter of their worth where each has eight
  junctions, and next to nothing where each has three. With one of ten it is two thirds, and with one of twenty nine
  tenths. A gene that holds most of the junctions turns the side for all, and genes without a splice then lose their RNA
  to gDNA (simulated). A strand tag from the aligner prevents that, but then the gene itself has no count: its spliced
  fragments are left out and the others count as gDNA.

**A reference that holds more than one genome** ([issue #170](https://github.com/mkiyer/rigel/issues/170)). The regions of
a second genome that the sample does not hold are empty. In one group with the first they lower the background, and some of
an unstranded library's gDNA is then counted as nascent RNA. In a simulated library with evenly spread gDNA and an empty
genome as large as its own, 1,207 of 3,000 fragments of gDNA were. Name the genomes with `--ref-groups`
([Reference groups](#reference-groups)). What is left then:

- The fragment lengths of gDNA and of RNA are learned from the whole library, so genomes whose fragments differ in length
  are read at their mixture.
- A group needs sequence between its genes to show its gDNA. A compact genome, such as a virus, is better put into its
  host's group. Left on its own it is refused, or borrows the others' background with a warning.

**Little gDNA in a small genome.** How many of the unspliced fragments are gDNA and how many nascent RNA then depends on
how far calibration smooths its law of gDNA's density, and so on the number of its refits. On 57,551 real read pairs of
the fly's fourth chromosome the genes' loci are assigned 1,459 fragments of gDNA with the three refits that Rigel makes,
1,176 with four and 808 with thirty. The annotated genes hardly change, and more refits are not nearer to the truth.
Compare the gDNA of such libraries with each other rather than with another tool's.

**Yeast, bacteria and other compact genomes** ([issue #172](https://github.com/mkiyer/rigel/issues/172)). Rigel 0.9.0
supports **spliced eukaryotes** with mostly non-transcribed intergenic DNA (vertebrates, insects, nematodes, plants, and
intron-bearing fungi); **bacteria and other prokaryotes are unsupported in 0.9.0**. Intronless operon genomes lack
splice junctions (preventing strand and RNA fragment-length learning), silent intergenic spaces, and exon–intron
boundaries. Two things that Rigel relies on are scarce or absent in compact genomes:
- *Spliced fragments.* They show whether a library keeps its strands, and only they are certain to be RNA. Yeast has
  enough. A bacterium has none, so its library is read as unstranded even where it is not, RNA fragment lengths cannot
  be learned from spliced molecules, and a gene expressed at no more than the gDNA's level cannot be quantified.
- *The ends of the transcripts.* The public annotations hold coding sequences alone. Every transcript runs past them,
  and a fragment that crosses an annotated end by more than a few bases is counted as gDNA. An annotation with the
  untranslated ends keeps these fragments.

To eight public uncaptured libraries (real, 2 million read pairs, five of yeast and three of *E. coli*) genomic read
pairs of the same organism were added. With 105,263 of them the count of gDNA rises by 97,490 to 140,796 (−114,562 to
685,774), and with 2,000,000 by 1,835,429 to 2,018,238 (1,447,437 to 1,980,310). For yeast use a stranded protocol.
Bacteria and other prokaryotes are unsupported: in two *E. coli* libraries that keep their strands, which Rigel cannot
see, 103 of 1,677 genes with 50 fragments of RNA or more are given less than a tenth of them (1,462). Do not use Rigel
for a captured library of a genome without introns, nor for one without strands where few genes have introns, as in
yeast. No capture is recognised there, and about four fifths of the captured gDNA are counted as RNA (simulated, 0.5 to
95 % gDNA).

### Accuracy against 0.8.3

Sixteen simulated libraries of 10 million fragments: gDNA at none, 5 %, 50 % and 98 %, with strands or without, captured
or not, aligned by the simulator and by STAR at the recommended settings. Each cell is the absolute error in fragments,
summed over the four levels of gDNA, 0.8.3 → 0.9.0:

| Stratum | gene, STAR's alignments | transcript, STAR's | gene, the simulator's | transcript, the simulator's |
|---|---:|---:|---:|---:|
| Unstranded, no capture | 96,728 → 98,550 | 533,059 → 483,239 | 53,249 → 52,294 | 401,733 → 408,742 |
| Stranded, no capture | 73,531 → 76,330 | 502,415 → 430,743 | 40,059 → 41,214 | 378,903 → 368,835 |
| Stranded, captured | 443,410 → 397,811 | 1,766,784 → 1,556,080 | 326,955 → 314,989 | 1,544,414 → 1,417,286 |
| Unstranded, captured (unsupported) | 1,050,066 → 811,454 | 2,852,773 → 2,049,705 | 849,412 → 690,690 | 2,525,405 → 1,877,445 |

Part of STAR's gene errors lies between near-identical genes. If these count as one, its uncaptured libraries go 69,596
→ 62,030 without strands and 50,177 → 51,628 with them, and the captured ones with strands 381,387 → 347,788. Row by
row, with the gDNA pool, STAR's half of the table is in `docs/ROADMAP.md`.

What got worse:
- **gDNA among the loci of real uncaptured RNA**: K562's RNA with strands and without added DNA gets 34,264 → 50,520
  fragments of it. In seven mixtures of that RNA with its DNA, the strands removed, the gDNA of the loci is off by
  354,799 → 366,497 (with strands it gets better), and in two mixtures of SEQC2's uncaptured RNA with K562's DNA by
  117,540 → 165,546. Whether the genes of the seven are further off depends on the version that reads the RNA alone:
  with strands, near-identical ones as one, it is 39,537 → 49,777 by the reading of 0.8.3 and 55,278 → 51,041 by that of
  0.9.0;
- **gDNA on the exons of some uncaptured archived tissue** (real, by the strands): over 30 public libraries 26,480 →
  33,596 fragments of it are counted as RNA, most of the rise in one library (7,913 → 13,757 of 177,226). In exchange
  the RNA there that is counted as gDNA falls from 16,668 to 710;
- **isoforms of a captured library with strands whose gDNA is longer than its RNA** (simulated, 716,734 → 755,512 of 10
  million fragments). In seven other libraries whose gDNA and RNA differ in length they are nearer to the truth than in
  0.8.3;
- **the gDNA of captured libraries with strands** (simulated): more RNA, nascent RNA above all, is counted as gDNA. In
  libraries of 10 million fragments, on the simulator's alignments, the gDNA is 8,500 → 13,762 fragments too large at 5
  % gDNA and 23,901 → 32,798 at 50 %. Over the 452 small libraries in which it was recorded for both versions it is off
  by 1,542,462 → 4,138,557. In real libraries the strands show it mostly at the ends of exons ([Captured
  libraries](#captured-libraries));
- **isoforms of uncaptured libraries without strands** on the simulator's alignments, and by a little the genes of
  uncaptured libraries with strands (table above);
- **how far one read pair can move fragments between genes** (real, without strands): 46 to 7,381 → 1,747 to 16,262
  between single genes, and 11 to 47 → 140 to 285 with near-identical ones as one (above);
- **genes on some panels of few genes** (simulated, with strands): 116 of 381 libraries with 50 captured genes are
  further off, 8,237,445 → 13,830,246 fragments together, most of the rise between genes that share exons, and 36 of 88
  with 1 to 20 genes, 694,521 → 847,922. Over all libraries of either kind the genes gain;
- **some probe designs** (simulated): isoforms where a gene has one probe or where the probes lie across the splice
  junctions (93,643 → 175,535 at 50 % gDNA), and genes with one probe a gene at 1 % gDNA (420,358 → 453,765) or on a
  panel of ten genes at 5 % (19,215 → 23,451);
- **panels whose probes reach no end of an exon** (simulated), because next to nothing shows their capture. Where one
  probe of 125 bases lies in the middle of every captured exon, two thirds of them 1,000 bases or longer, the genes of
  libraries of 200,000 fragments are off by 2,244 → 55,172 with strands and 12,110 → 155,973 without at 98 % gDNA, and
  by 6,212 → 23,559 with strands at 50 %;
- **genes of captured libraries with strands that are 98 and 99 % gDNA** (simulated, 24,005 → 24,678 and 17,066 → 18,914
  fragments a library);
- **some libraries of captured DNA with a handful of RNA fragments** (simulated). 0.8.3 trusted the strands that a few
  spliced reads seemed to show, which happened to help. With one probe a gene and 10 RNA fragments among 10 million
  3,427 → 263,387 of the DNA are counted as RNA, and with probes that lie anywhere, 20 RNA fragments and no strands
  5,876 → 1,213,922. Rigel warns there. Over the ten libraries with twenty RNA fragments it is less than before
  ([above](#special-designs));
- **captured gDNA alone on a small genome** (simulated): of 12,000 fragments on 32 genes none → 4,155 to 4,351 are
  counted as nascent RNA where the gDNA is raised 60-fold at one exon of every other gene, and 57 at most → 866 to 2,088
  where it is raised 6-fold, there or in every gene;
- **captured RNA with next to no gDNA** (real, SEQC2, with strands): what is counted as gDNA depends more on the
  annotation and on single read pairs. It is 26,291 → 35,678 of 4.0 million fragments with GENCODE 50 and 34,704 →
  81,148 with GENCODE 44, and in two libraries of 5.7 million 58,127 → 51,539 and 55,887 → 78,091. In the last one read
  pair can move 7 → 26,239 ([Captured libraries](#captured-libraries));
- **captured libraries of a genome with few introns or none**: the genes of five simulated yeast libraries are off by
  93,224 → 103,233 fragments with strands and 1,045,515 → 2,522,578 without, and where the annotation has no introns by
  572,357 → 2,665,702 and 577,271 → 2,665,396;
- **the project's test chromosome**, 273 genes of difficult structures (simulated). In libraries of 200,000 fragments
  with strands its isoforms are off by 21,887 → 24,281 a library where it was captured and by 20,227 → 22,854 where it
  was not (21,359 → 24,322 without strands). Its genes go 2,446 → 2,343 a library where it was captured, but 31,038 →
  43,496 in sum over five such libraries of 1.17 million fragments. Captured without strands, which is unsupported, its
  genes are off by 523,362 → 607,834 over 84 small libraries, those with one probe in the middle of every exon (above)
  left out;
- **genes on a reference of a few genes** (simulated), most of all those of captured libraries, and **gDNA on a
  reference that holds a second genome** ([above](#small-genomes-and-references));
- **captured libraries without strands and with 5 or 10 % gDNA** (real, unsupported): in two mixtures of SEQC2 at each
  level 561,244 → 700,528 and 1,107,824 → 1,181,774 fragments are counted wrongly, more RNA as gDNA and less gDNA as RNA
  ([above](#libraries-without-strands));
- **isoforms that differ by little more than their ends** (above), and at 95 % gDNA and more **genes on an amplified
  segment of a captured library with strands** (the table of SEQC2 below).

**Other sets of simulated libraries**, the sum of the errors:

| stratum | libraries | how many | gene error, 0.8.3 → 0.9.0 | transcript error, 0.8.3 → 0.9.0 |
|---|---|---:|---:|---:|
| With strands, not captured | small, 0.2 to 10 million fragments | 38 | 588,403 → 320,841 | 5,181,189 → 2,173,783 |
|  | ten million fragments, 50 to 100 % gDNA | 8 | 65,461 → 68,011 | 351,739 → 338,734 |
|  | strands kept in 90 % of the fragments | 4 | 76,523 → 78,952 | 508,469 → 432,308 |
|  | 0.3 to 20 million fragments, no gDNA or 0.1 % at most | 38 | 864,718 → 475,185 | 7,894,893 → 3,736,253 |
|  | yeast, 0 to 95 % gDNA | 5 | 82,150 → 68,455 | 82,150 → 68,455 |
| Without strands, not captured | small, 0.2 to 10 million fragments | 14 | 100,457 → 97,503 | 853,808 → 823,172 |
|  | ten million fragments, 50 to 100 % gDNA | 7 | 102,757 → 88,226 | 409,512 → 387,467 |
|  | strands kept in 55 to 75 % of the fragments | 12 | 251,585 → 250,628 | 1,565,344 → 1,327,190 |
|  | 0.3 to 20 million fragments, no gDNA or 0.1 % at most | 26 | 577,450 → 402,966 | 2,453,005 → 2,346,237 |
|  | small, made without strands | 20 | 624,250 → 162,185 | 2,156,083 → 1,195,688 |
|  | yeast, 0 to 95 % gDNA | 5 | 247,947 → 142,840 | 247,947 → 142,840 |
| With strands, captured | 13 probe designs, 0 to 50 % gDNA, 40 of ten million fragments and ten of 1.17 million | 50 | 7,387,312 → 6,482,861 | 73,712,136 → 70,762,110 |
|  | small, 0.2 to 10 million fragments, panels of one gene to all | 640 | 37,194,356 → 31,270,402 | 329,143,789 → 234,756,678 |
|  | ten million fragments, 50 to 100 % gDNA | 25 | 740,317 → 882,737 | 2,118,113 → 2,226,856 |
|  | strands kept in 90 % of the fragments | 4 | 573,991 → 516,234 | 2,657,844 → 2,096,912 |
|  | yeast, 0 to 95 % gDNA | 5 | 93,224 → 103,233 | 93,224 → 103,233 |
| Without strands, captured (unsupported) | small, 0.2 to 10 million fragments, panels of 50 to 2,000 genes | 52 | 5,660,708 → 3,729,748 | 24,336,674 → 16,839,900 |
|  | ten million fragments, 50 to 100 % gDNA | 19 | 9,718,321 → 3,794,699 | 12,149,347 → 5,546,304 |
|  | strands kept in 55 to 75 % of the fragments | 12 | 2,517,889 → 2,012,124 | 10,820,586 → 6,834,433 |
|  | small, made without strands | 60 | 7,695,516 → 6,383,320 | 33,152,583 → 29,958,752 |
|  | yeast, 0 to 95 % gDNA | 5 | 1,045,515 → 2,522,578 | 1,045,515 → 2,522,578 |

**Libraries that are nearly all gDNA.** Ten million simulated fragments, absolute error in fragments, the mean of the
libraries in each row, 0.8.3 → 0.9.0:

| Stratum | gDNA | libraries | RNA fragments in each | gDNA error | gene error | transcript error |
|---|---|---:|---:|---:|---:|---:|
| Unstranded, no capture | 90 % | 1 | 1,000,000 | 70,559 → 58,114 | 17,808 → 13,334 | 57,604 → 52,886 |
| Unstranded, no capture | 95 % | 1 | 500,000 | 63,228 → 48,715 | 17,024 → 11,694 | 42,960 → 37,433 |
| Unstranded, no capture | 98 % | 2 | 200,000 | 86,808 → 84,844 | 11,149 → 9,908 | 29,008 → 27,900 |
| Unstranded, no capture | 99 % | 1 | 100,000 | 11,488 → 3,325 | 7,840 → 7,899 | 21,052 → 20,807 |
| Stranded, no capture | 90 % | 1 | 1,000,000 | 42,423 → 42,830 | 8,694 → 8,639 | 42,038 → 41,978 |
| Stranded, no capture | 95 % | 1 | 500,000 | 45,460 → 44,346 | 7,831 → 7,634 | 34,731 → 34,577 |
| Stranded, no capture | 98 % | 2 | 200,000 | 85,664 → 85,225 | 6,815 → 6,765 | 24,543 → 24,693 |
| Stranded, no capture | 99 % | 1 | 100,000 | 13,922 → 12,462 | 6,006 → 5,875 | 17,944 → 17,729 |
| Stranded, no capture | 100 % | 1 | 10 | 665 → 10,166 | 32 → 1,968 | 32 → 1,968 |
| Stranded, captured | 90 % | 5 | 1,000,000 | 8,286 → 8,760 | 47,722 → 40,225 | 153,506 → 150,777 |
| Stranded, captured | 95 % | 5 | 500,000 | 8,550 → 5,265 | 36,934 → 36,647 | 95,590 → 96,146 |
| Stranded, captured | 98 % | 2 | 200,000 | 28,023 → 17,816 | 24,005 → 24,678 | 41,029 → 40,009 |
| Stranded, captured | 99 % | 5 | 100,000 | 14,051 → 4,735 | 17,066 → 18,914 | 33,942 → 34,783 |
| Stranded, captured | 100 % | 3 | 10 | 3,108 → 88,610 | 1,036 → 65,314 | 1,042 → 65,318 |
| Unstranded, captured (unsupported) | 90 % | 5 | 1,000,000 | 1,804,637 → 619,934 | 631,728 → 298,864 | 846,628 → 443,027 |
| Unstranded, captured (unsupported) | 95 % | 5 | 500,000 | 1,917,853 → 601,779 | 597,816 → 218,524 | 717,493 → 294,739 |
| Unstranded, captured (unsupported) | 98 % | 2 | 200,000 | 1,101,123 → 243,247 | 169,298 → 84,773 | 198,605 → 111,803 |
| Unstranded, captured (unsupported) | 99 % | 5 | 100,000 | 1,966,335 → 518,253 | 530,693 → 120,285 | 559,466 → 138,487 |

**The same in real reads.** The SEQC2 onco-panel study (*Scientific Data* 2024, 11:892) captured the DNA and the RNA of
one pool of ten cell lines with the same panel. Two such pairs were mixed read pair by read pair, on four chromosomes,
so the source of each is known. An error is the count in the mixture less the count in the same RNA alone, as 0.8.3
reads it, and for gDNA less the DNA added as well:

| SEQC2 mixtures | DNA | mixtures | RNA read pairs in each | gDNA error | gene error | of it on the amplified segment | transcript error |
|---|---|---:|---:|---:|---:|---:|---:|
| Stranded | 50 % | 2 | 5,733,814 | 536,451 → 14,443 | 334,555 → 188,238 | 17,236 → 14,677 | 5,173,275 → 5,250,457 |
| Stranded | 90 % | 2 | 674,156 | 233,785 → 12,368 | 43,565 → 41,003 | 3,885 → 3,590 | 368,663 → 343,416 |
| Stranded | 95 % | 2 | 319,160 | 204,098 → 24,667 | 27,767 → 24,618 | 2,317 → 2,545 | 195,552 → 177,592 |
| Stranded | 98 % | 2 | 123,836 | 194,178 → 35,303 | 16,541 → 15,957 | 1,442 → 2,375 | 90,291 → 85,936 |
| Stranded | 99 % | 2 | 61,227 | 186,412 → 38,408 | 12,309 → 11,970 | 920 → 1,938 | 54,398 → 50,899 |
| Without strands | 50 % | 1 | 5,726,884 | 3,713,402 → 2,641,466 | 1,220,266 → 523,113 | 185,127 → 73,745 | 3,311,824 → 4,270,489 |
| Without strands | 90 % | 1 | 637,901 | 3,772,473 → 2,511,526 | 1,156,198 → 261,095 | 179,269 → 52,166 | 1,570,925 → 768,983 |
| Without strands | 95 % | 1 | 302,066 | 3,786,503 → 2,358,738 | 1,131,397 → 211,455 | 178,363 → 46,549 | 1,358,644 → 455,704 |
| Without strands | 98 % | 1 | 117,443 | 3,798,622 → 2,189,076 | 1,112,491 → 164,775 | 178,192 → 38,234 | 1,217,698 → 263,360 |
| Without strands | 99 % | 1 | 58,014 | 3,797,983 → 2,018,669 | 1,100,504 → 139,376 | 177,960 → 34,083 | 1,155,252 → 188,841 |
| No RNA added | 100 % | 2 | 0 | 4,143,133 → 1,965,904 | 1,041,871 → 64,266 | 178,747 → 22,529 | 1,041,871 → 64,266 |

With strands 0.2 to 0.7 % of the DNA is counted as RNA at 90 % DNA and above. Without them, which is unsupported, 31 to
44 % of it is. Part of the gene error lies between near-identical genes. If these count as one, the two mixtures with
strands and 50 % DNA go 201,749 → 181,850. Against 0.9.0's reading of the RNA alone they go 184,309 → 134,731, and their
transcripts 3,301,370 → 2,341,937. In the other rows the reference hardly matters.

**A captured library of a cell line.** Real RNA of the prostate cancer line VCaP, which by its genes was captured too,
mixed with exome-captured DNA of the same line, whose read pairs are known by their names. The mixture and a tenth of
it, with their strands and with the strands removed:

| read pairs | strands | of them DNA | counted as gDNA, 0.8.3 → 0.9.0 | as nascent RNA | `gdna_capture_weight` |
|---|---|---:|---:|---:|---:|
| 1,946,405 | with | 478,591 | 366,477 → 464,594 | 226,184 → 127,369 | 0.75 → 1.00 |
|  | without | 478,591 | 136,303 → 264,052 | 354,908 → 272,333 | 0.00 → 1.00 |
| 19,460,017 | with | 4,797,100 | 4,566,847 → 4,907,489 | 1,432,397 → 1,098,101 | 0.96 → 1.00 |
|  | without | 4,797,100 | 1,837,918 → 3,498,568 | 3,105,819 → 2,273,671 | 0.05 → 1.00 |

The gDNA that is not found is counted as RNA, most of it as nascent RNA.

**Probe designs.** Simulated captured libraries of 10 million fragments with strands, absolute error in fragments,
0.8.3 → 0.9.0:

| probe design | gDNA | gene error | transcript error |
|---|---:|---:|---:|
| Every exon tiled | 1 % | 69,453 → 57,116 | 755,944 → 476,883 |
|  | 5 % | 58,499 → 53,771 | 501,072 → 401,091 |
|  | 50 % | 49,977 → 41,991 | 222,998 → 196,524 |
| One probe a gene | 1 % | 420,358 → 453,765 | 2,569,252 → 3,112,188 |
|  | 5 % | 302,569 → 156,863 | 1,531,033 → 1,671,387 |
|  | 50 % | 147,649 → 99,926 | 711,202 → 889,155 |
| Probes placed anywhere | 1 % | 163,894 → 118,306 | 2,184,099 → 1,984,694 |
|  | 5 % | 121,902 → 100,886 | 1,388,717 → 1,437,444 |
|  | 50 % | 106,615 → 83,154 | 757,512 → 701,537 |
| Whole exons drawn at random | 1 % | 74,188 → 45,942 | 1,352,663 → 1,203,693 |
|  | 5 % | 52,171 → 32,215 | 868,414 → 825,364 |
|  | 50 % | 54,174 → 42,582 | 503,546 → 418,865 |

One probe a gene is the hardest for the genes. Most of the gene lies out of the probe's reach, and an exon there with
much RNA cannot show that it is not captured.

**Small panels.** Simulated captured libraries, nearly all of 2 million fragments, nearly all of which keep the strand
of 87 % of their fragments or more, 0.8.3 → 0.9.0:

| panel | libraries | gene error | transcript error |
|---|---:|---:|---:|
| every exon tiled, 200 genes and more | 67 | 3,228,071 → 2,365,037 | 19,238,317 → 13,657,112 |
| every exon tiled, 5 to 50 genes | 119 | 5,187,267 → 4,109,695 | 34,875,895 → 19,050,194 |
| exons of both strands, 50 and 200 genes | 27 | 1,966,478 → 840,192 | 18,307,928 → 9,174,616 |
| one probe a gene | 60 | 6,824,485 → 5,809,490 | 57,190,195 → 47,712,667 |

**Strands kept in part.** Simulated captured libraries of 10 million fragments, aligned with STAR, more and more of
whose strands were scrambled, absolute error in fragments, 0.8.3 → 0.9.0:

| gDNA | strands kept | gDNA error | gene error | transcript error |
|---|---:|---:|---:|---:|
| 5 % | 99 % | 8,249 → 13,579 | 106,297 → 75,160 | 615,686 → 454,966 |
|  | 90 % | 8,567 → 14,500 | 126,607 → 100,438 | 688,142 → 483,973 |
|  | 75 % | 15,274 → 21,360 | 142,439 → 100,879 | 764,357 → 479,373 |
|  | 65 % | 15,402 → 29,123 | 144,278 → 124,635 | 823,860 → 509,547 |
|  | 55 % | 70,352 → 51,099 | 218,444 → 155,512 | 1,010,118 → 544,722 |
|  | 50 % | 154,605 → 39,976 | 213,786 → 153,956 | 1,110,431 → 514,047 |
| 50 % | 99 % | 6,087 → 8,393 | 80,119 → 64,743 | 280,211 → 230,735 |
|  | 90 % | 10,002 → 5,246 | 90,946 → 73,279 | 311,545 → 235,569 |
|  | 75 % | 16,636 → 5,219 | 109,539 → 95,534 | 314,685 → 269,085 |
|  | 65 % | 38,512 → 32,933 | 131,918 → 121,081 | 414,647 → 334,790 |
|  | 55 % | 129,708 → 110,109 | 172,171 → 169,672 | 504,504 → 389,754 |
|  | 50 % | 639,567 → 214,664 | 307,935 → 233,486 | 593,398 → 492,387 |

---

## FAQ

**Why does PyPI use `rigel-rnaseq`?** The name `rigel` is taken there. The command, the import, the GitHub repository
and the Bioconda package are all `rigel`.

**What sort order does the BAM need?** Name-sorted or collated, not coordinate-sorted. Use
`samtools sort -n -o out.bam in.bam` or `samtools collate`, STAR's unsorted `Aligned.out.bam` included ([BAM](#bam)).

**What is the difference between annotated transcripts and nascent RNA?** An annotated transcript's `count` is the RNA
assigned to that transcript of the reference, spliced fragments and unspliced ones alike. A single-exon transcript's RNA
is annotated too, since it does not splice. Nascent RNA is the RNA assigned to the synthetic spans that Rigel adds over
the extent of multi-exon transcripts: RNA that has not spliced, introns included. Total RNA-seq libraries carry both.
Use the annotated counts (`quant`, `gene_quant`) for differential expression, and nascent RNA (`nascent_quant`) for
transcription dynamics, read per gene or per family of overlapping spans, and beside the gDNA of the locus ([Every
library](#every-library)).

**Why is `count_nascent` shared?** One synthetic span models every multi-exon transcript whose start and end sites each
lie within `--end-tolerance` of another's. `nascent_quant` holds its count once. `quant.feather`'s `count_nascent`
repeats it on every transcript the span models, so never sum it over isoforms.

**Why is `strand_specificity` near 0.5?** Rigel learns the strands from annotated spliced fragments only. The reads of
one junction are not independent, so the rate is a mean over the junctions, none of which counts for more than one, and
whether the library keeps strands at all is part of what they must show. With few of them, as in nearly pure DNA,
`strand_specificity` stays between 0.5 and what they read, and its error is wide. One spliced read gives 0.58, three
that agree 0.70 and ten 0.91, each at a junction of its own, and ten at one junction 0.71.

**How does calibration use strand information?** gDNA lies on both strands alike and RNA on one, so the balance of a
region's counts shows how many of its unspliced fragments are gDNA. How much that is worth follows from the count, from
how far the library's rate lies from 50 %, and from how far one place may differ from it
(`strand_model.strand_overdispersion` in `summary.json`). There is no setting for it and no limit at which strands start
to count. Where they show little, the neighbouring regions and the library's law of gDNA's density decide. A library
that keeps 50 to 57 % of its strands is read nearly as one without.

**Do I need the alignable store?** No. The index records from it how often a read is placed, for versions to come, and no
result depends on that yet ([Mappability](#mappability)). Pass `--no-mappability` without one.

**How much memory does Rigel use?** A whole `rigel quant` run on ENCODE K562 total RNA with 8 threads takes 2 minutes
and 5.9 GiB for 2 million read pairs. For 81 million it takes 18.5 minutes and 19.4 GiB on an index without the
ribosomal genes, and about 24 GiB with them. The scanned fragments wait in a buffer of 2 GiB (`--scan-buffer-size`),
which holds about 11 million alignments. A deeper library spills to disk under `--tmpdir`: the 81 million pairs (197
million alignments) write about 38 GB. The option bounds that buffer only. The index, the scan's workers, calibration
and the EM take memory of their own.

**Can I run Rigel on a cluster?** Yes. Each `rigel quant` is independent, so run the samples in parallel through your
scheduler, and use `--threads` within a job.

**When should I use `--annotated-bam`?** To look at single reads and where they were assigned. It needs a second pass
over the BAM, and so more time.

**Does Rigel support single-end reads?** No: `rigel quant` requires paired-end alignments and stops at the first
unpaired record.

**How are whole counts made, and why no per-fragment cutoff?** In `sample` mode every fragment goes to exactly one
transcript, or to gDNA, and the counts come first. Each EM locus rounds its transcripts' fractional counts so that they
still sum to the locus's fragments: every transcript keeps the whole part of its count, and the fragments left over go,
one each, to the largest remainders (of equal ones to the larger count, then to the transcript that is first in the
index). Then each fragment is drawn from its own posterior, with a preference for the transcripts still short of their
count, and one left with every candidate full is moved along a short chain of swaps onto the counts. Where an assignment
can reach the rounded counts, they are the result whatever the seed, which decides only which fragment goes where. Where
none can, every count still ends within one of its fractional count. `--annotated-bam` records the choice read by read.
There is no cutoff on one fragment's posterior, because a minor isoform can hold 0.5 % of every fragment it shares and
still have produced dozens of them, and only its total shows that it is real.

**Can a transcript's EM component fall to zero and never recover?** Yes. A component at the floor (`1e-300` for `vbem`,
zero for `map`) receives nothing of a read that a component above the floor explains, and no share of the prior. It can
still have evidence of its own, such as a read that fits it alone. The two plain EM updates decide which components stay
above the floor, and the extrapolation between them never removes one: it is held at half of what they left it. With
weak evidence the split can still depend on where the EM starts.
