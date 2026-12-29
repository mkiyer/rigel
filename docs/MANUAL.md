# Rigel User Manual

This is the user's reference for Rigel: how to install it, what it needs as input, the six CLI subcommands (`rrna`,
`index`, `quant`, `sim`, `export`, `report`) flag by flag, every output file and its columns, what the calibration stage
produces and its user-facing knobs, and recipes for common runs. It does not explain the statistical model or why the
design is the way it is: the derivations live in `docs/EQUATIONS.md` and the design and its rulings in `docs/DESIGN.md`.
`rigel <subcommand> --help` is always the authoritative flag list.

Rigel quantifies RNA-seq alignments while separating RNA from genomic-DNA contamination (gDNA). It
takes a name-sorted BAM and produces per-transcript, per-gene and per-locus abundance estimates,
with the gDNA fraction of each locus solved by a calibration stage that runs before the EM.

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

- Genome FASTA. Rigel writes its `.fai` index beside it if there is none, so that folder must then be writable
- Gene annotation GTF (GENCODE format recommended; `exon` records required)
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
  same genome + aligner, the source of the unobservable genome (see [Mappability](#mappability))

### BAM

- **Paired-end** — the scan stops at the first unpaired record. Rigel pairs a read pair's alignments itself, for any
  aligner: each alignment of R1 is tried with each alignment of R2, and STAR's `HI` tag is not read. A pairing is used
  only if the two mates can be one molecule: on one reference, on opposite strands, their 5' ends facing each other once
  each 5' soft clip is walked back (a mate may run past the other's 5' end, as when a read was trimmed at its 5' end:
  the molecule spans both mates), with a fragment length from 1 to `max_frag_length` along the genome, or along one
  annotated transcript that overlaps both mates and holds every junction the pair observes; and, if it is spliced, only
  if one annotated transcript overlapping both mates holds every junction it observes and neither mate holds a base that
  the other skips. An aligner runs a read a few bases on into an intron where too few are left to splice. Such a base is
  the next exon's when that exon begins with it too, or as one of the read's mismatches (`NM`; without the tag none is
  known); any other is the intron's. One spliced mate is enough: a pair whose mates lie on two exons, with a junction in
  one read or in neither, counts as spliced where a transcript makes it one molecule. Rigel does not assemble
  transcripts: an alignment with a junction no transcript has, with junctions no one transcript joins, or with a mate in
  the other's junction is neither RNA it can place nor gDNA. An alignment that fails is dropped; a read pair left with
  none is withheld, counted in `summary.json` and written to the annotated BAM as unresolved. If both mates have
  locations but no pair shares a reference on opposite strands, Rigel records one rejection across all combinations.
  Off-index takes precedence, followed by chimeric, same strand on a shared reference, then different references
- **Name-sorted or collated** — a BAM whose header says `SO:coordinate` is refused, since its mates are not
  adjacent. One sorted by coordinate whose header does not say so, or one whose mates were removed record by record,
  shows as read pairs lacking a mate their records call mapped (FLAG 0x8 unset): `rigel quant` warns with their
  count, and reads each such pair without its mate. STAR's unsorted output is grouped by read name with one
  exception: a multimapping read pair that STAR writes as chimeric within the BAM (`--chimOutType WithinBAM` with
  `--chimMultimapNmax`) can have its alignments written far apart, and Rigel then reads it as two read pairs. It is
  rare (one read pair in the 160 million of our simulated benchmark), but collate STAR's output first (`samtools collate`)
- **PCR duplicates marked** — Rigel does not look for duplicates. It leaves out every read pair that carries the
  duplicate flag (`--no-keep-duplicates`, the default), so mark them first (below), then collate. `samtools markdup`
  flags the primary alignment of each mate alone. That is enough: one flagged record leaves out the whole read pair, at
  every place it aligns to, as one that failed quality control (`0x200`) does. `summary.json` counts the pairs left out
  as copies (`read_pairs.excluded_duplicates`). Copies of one molecule left in are counted as separate ones, by every
  estimate and by the capture reading
- **Aligned to the index's genome** — references are matched by name: a BAM none of whose references is in the
  index, or one holding a reference at another length, is refused; references beyond the index (decoys,
  alternates, spike-ins) are named in a warning, and an alignment there is dropped, since Rigel can place nothing
  outside its index: a read pair with another alignment keeps it, and one with none is withheld, counted in
  `summary.json` (`off_index`) and in no pool
- **Complete** — a truncated or corrupt BAM is refused, never quantified on the records read before the damage
- **Chimeric alignments are not quantified** — a read the aligner writes in pieces (its record carries `SA`, or its
  5′ end is hard-clipped, or it has a supplementary record) is no molecule Rigel can place: such an alignment is
  dropped, a read pair with another alignment keeps it, and one with none is withheld, counted in `summary.json`
  (`chimeric`). STAR with `--chimOutType WithinBAM` writes a chimeric read in place of its linear alignment; with
  `--chimOutType Junctions` the BAM keeps the linear alignment and the chimeric junctions go to their own file. STAR's
  mate merging (`--peOverlapNbasesMin`) merges two mates on a chance 10-base match, and can write an ordinary pair as
  a chimera
- **Short-read limits.** Rigel drops a candidate alignment if the two mates together exceed 65,535 aligned bases after
  merging overlaps, 65,535 edits (summed `NM`), or 65,535 soft-clipped bases. A deletion (`D`) contributes to the aligned
  length. A skipped intron (`N`) does not. Check `fragment_stats.hits_rejected.oversized` in `summary.json`. Other usable
  alignments of that pair still count. The longest fragment is 1,000 bases. Only Python can set it
  (`BamScanConfig.max_frag_length`), and raising it does not raise these limits.
- **Multimappers from the alignments present** — a read pair's multiplicity is its usable alignments, whatever the value
  of its `NH`, and `NH` is read only to find a truncated output: a read pair whose largest `NH` exceeds the records
  reported for a mate was truncated by the aligner, or written in two places in an output that is not collated (counted,
  and warned of: STAR reports every alignment with `--outSAMmultNmax -1`). The capture reading relies on it. At the
  boundaries of the exons, and for the captured level, it counts only fragments that fit one place. Its gDNA and the
  spliced fragments at the junctions include those that fit several, at the place that a draw gave them
- **An `NM` tag on every record**, its edit distance (STAR writes it with `--outSAMattributes NH HI AS nM NM`). A
  multimapper's alignments are distinguished by their sequence: each mismatch and each soft-clipped base priced at the
  library's own mismatch rate, which Rigel reads on its unique unspliced alignments (`summary.json`'s
  `fragment_stats.mismatch_rate`). The same rate prices a read that runs into an intron against the transcript that
  splices it out. A record without `NM` has unknown mismatches: its bases are left out of the rate, and on a
  multimapper's alignment it reads as 0 edits, which can favor it over an alignment whose mismatches are known, so
  such records are counted and warned of. A library with no `NM` at all has no rate: no alignment's sequence is
  priced, and each base of a read's run into an intron that the exon across does not share is priced as overhang
  (`--overhang-alpha`). Records of one alignment that
  disagree on `NM` are read with the largest
- **Splice-junction strand tags** are recommended for stranded libraries. Rigel reads `XS` from HISAT2
  or STAR with `--outSAMstrandField intronMotif` and `ts` from minimap2. In `auto` mode, an untagged fragment
  can also train the strand model when all transcripts holding its observed junctions agree on the strand.

**Recommended STAR settings.** Beside the tags above, align with `--sjdbScore 0` and `--outFilterMultimapScoreRange 2`
(STAR 2.7.11b). STAR's defaults give an annotated junction a bonus (`--sjdbScore 2`) and report only the alignments within
1 point of the best, so a genomic-DNA read that a junction happens to fit can be written spliced with its contiguous
alternative left out, and Rigel never sees it. With these two settings an unspliced reading competes with an annotated
splice, every alignment within 2 points of the best is reported, and Rigel weighs them: expect more read pairs to be
multimappers.

Name-sort an existing BAM:

```bash
samtools sort -n -@ 8 -o sample.namesorted.bam sample.bam
```

Mark PCR copies in a BAM that is grouped by read name, as STAR writes it, and group it again:

```bash
samtools fixmate -m -u star.bam - | samtools sort -u -@ 8 - | samtools markdup -@ 8 - marked.bam
samtools collate -@ 8 -o sample.collated.bam marked.bam
```

---

## Quick start

```bash
# Step 1: Add the ribosomal RNA genes that the annotation lacks (once per genome + annotation).
rigel rrna --fasta genome.fa --gtf annotation.gtf -o annotation_with_rrna.gtf

# Step 2: Build index (once per genome + annotation).
#   --no-mappability opts out of the alignable Zarr store; drop it and pass
#   --alignable-zarr for real genomes (see Mappability below).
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

Ribosomal RNA is most of the RNA in a cell. Its genes lie in the genome in copies of one repeat, and most annotations lack
them, or hold only some. A fragment of it then has no transcript to belong to, and Rigel counts it as genomic DNA or as
the nascent RNA of a gene that spans the repeat ([Known limitations](#known-limitations) shows how much that is). So
`rigel index` refuses an annotation to which this command would add a gene for 18S, 5.8S or 28S, and names the first
five places.
Both use one test, so an annotation that this command has written is accepted.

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
others, and those it has stay as they are.

| Flag | Default | Description |
|------|---------|-------------|
| `--fasta` | required | Genome FASTA, plain or packed with `bgzip`. NCBI and Ensembl ship genomes packed with plain `gzip`: unpack those first |
| `--gtf` | required | Annotation GTF of the same genome, plain or gzipped, with the genome's own sequence names |
| `-o`, `--output` | required | The annotation to write (gzipped if it ends in `.gz`) |
| `--units FASTA` | human and mouse | The ribosomal unit of another species (below) |
| `--sense-only` | off | Leave out the gene on the strand opposite each copy |

**What it adds.** Each copy gets up to five genes of one exon: `45S-rRNA-N` over the whole unit with its spacers,
`18S-rRNA-N`, `5.8S-rRNA-N`, `28S-rRNA-N`, and `rRNA-N-antisense` over the opposite strand. `N` is the copy's place in the
genome. Where the annotation already uses such a name for another copy, the numbers go on from its last. GRCh38 with
GENCODE gets 32 genes at 8 copies, CHM13 1,109 at 224. It takes about 100 seconds and 1 GB on a human genome.

**The gene on the opposite strand** holds no ribosomal RNA, which is transcribed from one strand only. Kits that deplete
ribosomal RNA use probes antisense to it, and leftover probe is sequenced with the library. In K562 total RNA prepared
with the Ribo-Zero Magnetic Kit (ENCODE ENCLB053ZZZ, SRR3192412), 204,861 of the 264,085 read pairs at the repeats come
from the opposite strand: 44,792 of the 54,843 in 18S, 126,799 of the 166,270 in 28S and 33,245 of the 33,289 just past
its end, but 3 of the 7,816 in the 5' external spacer and 11 of the 1,428 in the two internal ones. Antisense
transcription, DNA or strand errors would cover these spacers as well. Without the gene, leftover probe is counted as
genomic DNA and takes ribosomal RNA with it, so keep the gene for libraries of total RNA. An index without it is built
with a warning, which every run on it repeats. A library that was not depleted with antisense probes has no such
fragments. If you have no other libraries, `--sense-only` leaves the gene out.

**Other species.** The farther a species is from human and mouse, the less of a copy lines up with their units. In other
vertebrates only the spacers at both ends stay without a gene, though at most copies in chicken and zebrafish the 5.8S has
none of its own. In insects, worms, fungi and plants one gene runs from the 18S to the 28S, up to 330 bases short of
either end, the 28S's own gene holds about a third of it, and the 5.8S has none of its own. The command warns when no copy
lines up from end to end. For whole genes give it the species' own unit with `--units`: a FASTA of the sense strand, from
the start of the precursor to its end, whose header gives the positions of the RNAs, counted from 1:

```
>yeast 18S=701-2500 5.8S=2862-3019 25S=3252-6647
```

GenBank's `701..2500` is read too, and 25S and 26S are read as 28S. Run it on the original annotation, not on the first
result.

**Genomes that hold only pieces of the repeat,** such as mouse GRCm39, give most ribosomal RNA no place to align to. Add
the species' unit to the genome FASTA as one more sequence before aligning (GenBank KY962518.1 bases 1 to 13,332 for
human, BK000964.3 bases 1 to 13,403 for mouse), and give the aligner, `rigel rrna` and `rigel index` that same FASTA.

**What it does not do.** It does not look for 5S, mitochondrial, chloroplast or bacterial ribosomal genes. A copy cut off
before the first of the four sequences is not found (1 of 225 in CHM13). Some single-celled parasites, trypanosomes and
Giardia among them, have none of the four, and their copies are not found.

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
| `-o`, `--output-dir` | required (CLI or `--config`) | Output directory for index files |
| `--alignable-zarr PATH` | — | Alignable output directory or packaged store built for the same genome and aligner. The mask covers bases where no spanning pair was placed back at the longest read length (see Mappability below). Required unless `--no-mappability` is set. Rigel checks the store before writing. An unreadable or incomplete store, a reference length mismatch, or no overlap with FASTA reference names stops the build and leaves an existing index in place. |
| `--mappability` / `--no-mappability` | on | `--no-mappability` opts out of the alignable store explicitly (synthetic genomes, stranded-only benchmarks); the unobservable genome is then the FASTA's N runs. Mutually exclusive with `--alignable-zarr`. `--mappability` overrides `no_mappability: true` in `--config`. |
| `--end-tolerance N` | `20` | Multi-exon transcripts whose start and end sites each lie within N bp of another's share one synthetic span, the nascent RNA they model, transitively; no span is made equal to a single-exon transcript within N bp of it (a single-exon transcript is its own nascent RNA) |
| `--config FILE` | — | YAML config: the same keys as these flags, with underscores, at the top level or in an `index:` block. The two switches are `no_tsv` and `no_mappability`. CLI flags override it. See [YAML configuration](#yaml-configuration). |
| `--collapse-duplicate-transcripts` / `--no-collapse-duplicate-transcripts` | off | Collapse transcripts sharing identical exon coordinates (keeps the lexicographically-smallest ID; `transcript_aliases` maps each collapsed ID to the one kept). Default: fail with a report. Useful for GENCODE, which has a few byte-identical annotations. |
| `--allow-missing-rrna` | off | Build even if the annotation lacks a gene for 18S, 5.8S or 28S at a copy of the ribosomal repeat in the genome. That RNA is then counted as gDNA and as nascent RNA, so use this only for libraries without ribosomal RNA. Every run on such an index warns. Default: refuse after about 90 seconds on a human genome, naming the first five places and the command that adds the genes ([rigel rrna](#rigel-rrna)). |
| `--gtf-parse-mode {strict,warn-skip}` | `strict` | Both modes accept trailing whitespace and join adjacent exons. `strict` fails on malformed records. `warn-skip` warns and skips unparseable lines, reversed coordinates, exons missing required IDs, inconsistent or overlapping exons, unstranded transcripts and transcripts outside the reference. It can recover damaged optional attributes, keeps the longest reference for a gene on multiple references, then drops any gene still on both strands. See [Reference](#reference) for the exact rules. |
| `--feather-compression {lz4,zstd,uncompressed}` | `lz4` | Feather compression for index files |
| `--tsv` / `--no-tsv` | on | Write TSV mirrors of the index files |

**Index artifacts** (Feather, plus `.tsv` mirrors unless `--no-tsv`):
`transcripts`, `intervals`, `ref_lengths`, `sj`, `transcript_aliases` (`dropped_t_id → kept_t_id` for every
transcript `--collapse-duplicate-transcripts` folded into an identical one; empty otherwise),
`unobservable` (the unobservable genome's runs, see Mappability below), `manifest.json`, and the two
calibration partitions — `regions.feather` (the genome partition into intergenic / intron / exon
pieces) and `edges` (the contiguous and splice-junction boundaries between those pieces). `sj.feather` holds
each annotated junction's transcripts and, on either side, its microhomology (the bases the exon shares with the
intron's far end) and which of its first 32 intron bases the exon across shares. The on-disk format is version 14;
`rigel quant` refuses an index of any other version, so an index built before 0.8.3 is rebuilt with `rigel index`.

Use a fresh versioned directory for each shared reference. Keep the FASTA, its sidecars, the
GTF and the alignable store fixed throughout the build. Rigel checks the identities, sizes and
timestamps of those paths before publication. A directory check covers the store root and cannot
detect every change to a nested chunk. The output directory must be outside the store and allow
reading, writing and search. Reserve the index filenames for Rigel, including the optional mirrors.
A rebuild with `--no-tsv` removes old mirrors. Rigel refuses collisions with build inputs and
non-regular destinations, including broken symlinks. If another build publishes a new manifest
while this one reads its inputs, this build stops before replacing the newer index.

An interrupted rebuild can leave individual tables in place. Rigel publishes `manifest.json` last,
so a missing manifest requires a rebuild. On retry, Rigel can remove interrupted temporary files
when the filesystem supports hard links and it can verify ownership under the same writer lock.
It preserves active inputs and unrelated files with similar names.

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
| `--bam PATH` | — | Name-sorted or collated paired-end BAM. STAR (with the [recommended settings](#bam)), HISAT2, and minimap2 are supported. A read pair's multiplicity is its usable alignments; `NH` is read only to find a truncated output. |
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
| `--sj-strand-tag TAG [...]` | `auto` | Splice-junction strand tag. `auto` reads `XS` and `ts` on every spliced record. An alignment whose two tags disagree contradicts itself and is dropped. Only `auto` uses unanimous annotation for untagged fragments. Name `XS` (HISAT2, or STAR with `--outSAMstrandField intronMotif`) or `ts` (minimap2) to read only that tag, both to take the first present on each record (`XS ts`, either order), or `none` to read no tag (the library is then quantified as unstranded). Any other value is refused. |

**Model parameters**

| Flag | Default | Description |
|------|---------|-------------|
| `--seed N` | `0` | Seed of the `sample` assignment's draw; another seed is another draw from the same posterior. |
| `--em-iterations N` | `1000` | Budget of at least one step. The EM runs up to `max(1, N // 3)` accelerated iterations (333 at the default) of two or three EM steps each, more where a proposal is shortened. Most loci converge first. |
| `--sequence-reference FASTA` | off | Report [identical transcript sequences](#identical-transcript-sequences) and bounds for gene counts. |
| `--rna-only-manifest JSON` | off | Experimental post-calibration gDNA exclusion for [external RNA controls](#external-rna-controls). |
| `--em-mode {vbem,map}` | `vbem` | `vbem` uses digamma soft updates. `map` runs grouped MAP-EM. |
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
| `--intron-departure-prior E` | `0.01` | The intron abundance model's departure prior, strictly between 0 and 1: the probability that a region's gDNA is not at the intergenic background. It caps the weight of the background against an intron's own strand evidence. An unstranded library uses `E` as it is, and there raising it toward 1 turns the model off. A stranded library measures its introns' own value, with `E` only as the prior's centre, so there it hardly moves a result. The same probability is the chance that an intron away from every exon is captured, and how often an exon may be raised for reasons of its own before raised exons are evidence for capture. |
| `--overhang-alpha A` | `0.1` | Per-base overhang penalty in `[0,1]` for a read's bases that no exon of the transcript reads: past its ends, past the exon across a junction, or in an intron the read spans or lies inside. `0` = hard gate, `1` = no penalty. A read that runs into an intron from an exon is priced at the library's own mismatch rate instead, as far as the exon across reaches: each base that exon does not share costs the transcript one mismatch. A library with no mismatch rate (no record carries `NM`, or its `NM` per base is at or past 3/4) prices each such base at this penalty, its gate included. |
| `--pruning-min-posterior P` | `1e-4` | Drops a candidate whose likelihood is below this fraction of the best candidate's at the same alignment, in [0, 1). It is a likelihood ratio, not a posterior, and a limit on time and memory, not a part of the model. A multimapper's alignments are pruned each on its own, so every one stays in the EM. Lower keeps more candidates; `0` keeps all but candidates of practically zero likelihood, and takes up to nearly half as long again. |
| `--emit-locus-stats` / `--no-emit-locus-stats` | off | Write per-locus EM convergence profiling (iteration counts, timing, equivalence-class stats) to `locus_stats.feather` |

#### External RNA controls

Use `rigel quant --rna-only-manifest controls.json` only for dedicated spike-in
contigs known to have no DNA in this sample. Leave it off for controls of
unknown purity, DNA controls, endogenous genes and genomic rRNA copies. The
policy is experimental. A mistaken declaration counts contaminating DNA as RNA.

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
| `-o`, `--output-dir DIR` | required | Output directory for scenario artifacts |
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

Whole-genome simulation panels run by `scripts/sim/panel.py` accept `gdna.level_size` and `gdna.level_segment`.
A positive finite size draws a mean-one gamma multiplier for gDNA placement in each genomic segment. Smaller
values give more spatial variation. Segment length defaults to 100,000 bases. Omitting the size uses the even
background. These fields belong to the panel YAML.

### rigel export

Converts a completed run's tables (its `.feather` products) to TSV or Parquet.
Useful as a post-processing step or when Parquet is preferred downstream. A
directory without `summary.json` holds no complete run and is refused; files
`rigel quant` did not write are left alone. The next `rigel quant` into the
directory removes these exports with the run's other products, so an export never
outlives the run it was made from.

```bash
rigel export results/sample/ --format tsv
rigel export results/sample/ --format parquet -o exported/sample/
```

| Argument / flag | Default | Description |
|-----------------|---------|-------------|
| `output_dir` (positional) | required | A completed `rigel quant` output directory (may be read-only when `-o` is given) |
| `-f`, `--format {tsv,parquet}` | `tsv` | Output format |
| `-o`, `--output` | `<output_dir>` | Destination directory for exported tables (required when `output_dir` is read-only) |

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
| `-o`, `--output` | `<output_dir>/report.html` | Destination HTML path |
| `--title` | `Rigel QC · <sample>` | Document title |

The report covers alignment fates, fragment composition, the strand model, per-category fragment-length distributions, the
split of the fragments into annotated transcripts, nascent RNA, gDNA (EM) and intergenic gDNA, calibration's capture
result (the chance that the library was captured, the enrichment applied and the gDNA bulk density), a genome-wide
gDNA-density track, and a searchable gene-expression table, in one offline file.

Without the `[report]` extra (see Installation) the report still builds, with every chart
omitted.

---

## Mappability

Real genomes have regions where reads cannot map uniquely. Rigel can ingest a Zarr store built by
the companion `alignable` tool (not yet on PyPI or Bioconda: install it from a checkout with
`pip install -e /path/to/alignable`) for the *same* genome and aligner, at index time via
`--alignable-zarr`. With Alignable 0.4.1, pass the **output directory** containing
`mappability.zarr/` and its metadata, or the packaged `.zarr.zip` file. Passing the inner
`mappability.zarr/` directory makes the reader look for another copy inside it. Match the aligner
index, parameters, read lengths and fragment length distribution to the libraries being quantified.
From the store the index records the **unobservable genome**. At the longest read length it masks
every base where no spanning pair in the store was placed back. A pair anchored on known sequence
can span a short N gap. Those bases can remain observable, while some known bases in repeats can be
masked. Wherever Rigel divides a count by the number of places a fragment could have come from —
gDNA's opportunity and every transcript's effective length — it counts only the places that avoid
these bases. If these bases were counted too, an N-filled region would look like an empty one and
lower the library's gDNA estimate. `summary.json`'s `observable_genome` block reports the mask each
run read. A reference the store does not hold falls back to its N runs, with a warning. Partial
mappability (bases an aligner places only some of the time) is not read.

For synthetic genomes, stranded-only benchmarks, or any setting where
running `alignable` is unnecessary, pass `--no-mappability` (mutually
exclusive with `--alignable-zarr`); the unobservable genome is then the
reference's N runs.

Every junction the aligner reports is read as it reported it. An aligner can splice
plain genomic DNA; at the recommended STAR settings (input requirements) it reports
that fragment's contiguous reading as well, and both readings reach calibration and
the EM, which weigh them on the whole likelihood.

---

## YAML configuration

Any `rigel quant` flag can be set in a YAML file via `--config`. Keys are the
flag names with underscores (hyphens are also accepted), using `bam_file`,
`index_dir`, `output_dir` and `tsv` for the I/O arguments (rather than `bam` or `index`); a key that is not a
`quant` flag is an error that lists the keys this version knows. Top-level keys override keys inside a `quant:`
or `index:` block if both are present, and explicit CLI flags always override the
YAML. A resolved `config.yaml` is written to the output directory after each
run for reproducibility.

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
sj_strand_tag: [auto]       # both tags on every record; [XS] for STAR, [ts] for minimap2, [XS, ts] first present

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
ask for it again. `--annotated-bam` may not name any file the run reads or writes (the input BAM, an index file, or one
of these products), directly or through a link.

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

Build the HTML report from all of the above with `rigel report`. A `config.yaml` is always written, recording all
resolved parameters and I/O paths; rerun the exact analysis with `rigel quant --config results/config.yaml` on the rigel
version that wrote it (its header names the version). Another version refuses a key it does not have, naming the version
that wrote the file: every `config.yaml` of 0.8 holds one key removed in 0.9.0 (`intron_overhang_tolerance`). Those of
0.7.1 hold it as `splicing_anchor_tolerance`, and five more, removed in 0.8.0 (`assignment_min_posterior`,
`gdna_em_llr_bias`, `gdna_prior_mixture_bridge`, `mismatch_alpha`, `sweep_n_grid_single_strand`).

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
| `em_effective_length` | The length the EM divides by: `effective_length`, with each position weighted by how strongly capture enriched it. Without capture the two are equal. A captured transcript's is larger, by a factor of up to about RNA's saturated enrichment if all of it is captured. That is `gdna_capture_saturation` where RNA was captured as gDNA was, and less where it was captured in part (`capture_response`). The enrichment is read, on the scale of the library's uncaptured gDNA (`1.0`), from the genomic DNA on the transcript's exons and at their boundaries. At a splice junction it is read from the DNA beside the junction, up to `junction_capture_cap`, and a fragment that runs out of an exon across a junction takes the junction's level where that is the higher. `count / em_effective_length` is the capture-corrected abundance, and a zero-count transcript's abundance is below about `3 / em_effective_length` |
| `locus_id` | Locus ID; `-1` if not placed in an EM locus |
| `nascent_id` | The transcript's synthetic nascent span, a row of `nascent_quant`; `"."` when it has none: a single-exon transcript, or a transcript whose span an annotated single-exon transcript covers, which reports that RNA as annotated on its own row |
| `is_basic` | True if the transcript has the GENCODE `basic` tag |
| `is_mane` | True if MANE Select or MANE Plus Clinical |
| `is_single_exon` | True for a single-exon transcript. It does not splice, so its RNA is annotated RNA like any other transcript's |
| `count` | Fragment count assigned to this transcript |
| `count_unambig` | Deterministically assigned fragment count |
| `count_em` | EM-assigned fragment count |
| `count_spliced` | Count assigned from hits with an observed annotated junction. For a multimapper each transcript uses its best hit, breaking ties by genomic start, end, count column and coverage weight in ascending order (§15.1 of EQUATIONS). |
| `count_nascent` | Fragment count of the transcript's nascent span (`nascent_id`); `0` when it has none. Every transcript the span models repeats it, so never sum it over isoforms |
| `tpm` | Transcripts per million, over the annotated transcripts |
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
| `tpm` | Gene-level TPM: the sum of the gene's transcripts' TPMs in `quant` |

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
| `em_effective_length` | The effective length the EM reads (capture-aware) |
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
| `gdna_em_effective_length` | Exposure-adjusted EM effective length of the locus gDNA component |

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
| `gdna_em_effective_length` | Exposure-adjusted EM effective length of the locus gDNA component |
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
| `unstranded_capture_warning` | True where the library is likelier captured than not for the part of its information that a fragment's strand loses: the chance of capture (`calibration.capture_response.chance`) times that part is above one half. A library that is captured for certain is warned about where fewer than about 85 % of its fragments keep their strand. The split between gDNA and RNA can be far off in either direction. New in 0.9.0 (schema 13), and always present. |
| `rigel_version`, `timestamp` | Version and run time |
| `command` | Subcommand, resolved arguments (the BAM, index and output paths absolute), config-file path |
| `configuration` | All resolved pipeline parameters |
| `observable_genome` | The observable genome the run read: what the index's unobservable mask is and where it came from, and the bases a fragment can and cannot be observed on, over the genome and per reference (see below) |
| `alignment_stats` | The alignment records: `total_reads`; `mapped_reads`, `unmapped_reads`, `secondary_reads`, `supplementary_reads`, `duplicate_reads`, `qc_fail_reads`, each the records carrying its flag; and `proper_pairs`, the primary records flagged as a proper pair. A `records` sub-block gives each record one status, summing to `total_reads`: `filtered` (unmapped, or of a read pair one of whose records is QC-failed, or a duplicate when duplicates are skipped), `used` (an alignment of a read pair's placement), `unused` (in a placed read pair but in none of its usable alignments: one the pair rule rejected, one that pairs with nothing, a supplementary record) and `unplaced` (in a read pair withheld or excluded by `--no-include-multimap`). An `sj_strand_tag` sub-block counts the spliced records the scan read (secondary and supplementary included) by what their junction-strand tags gave: `tagged` (a strand), `untagged` (none) and `conflicting` (XS and ts disagree, so the alignment is dropped), with `invalid` the tag values that were neither `+` nor `-`, each read as absent. `nm_tag` and `nh_tag` count the records without the tag (`missing`) and with it held as anything but an integer (`invalid`), each read as absent (`NM` unknown: 0 in a multimapper's price and left out of the mismatch rate; `NH` 1); `nm_tag.conflicting` counts the alignments whose records disagree on `NM`, each read with the largest |
| `read_pairs` | One outcome per read pair (a read name's records), summing to `total`, decided in this order: `excluded` (every record filtered, as a pair whose mates are both unmapped, or one marked as a duplicate, is; `excluded_duplicates` of them as duplicates); `withheld`, with no usable alignment, by reason: `off_index` when one of its alignments lies on a reference the index does not hold, else `chimeric` when one of its alignments has a mate aligned in pieces, else `unannotated_splice` when no one annotated transcript explains the splicing of one of its alignments (a junction no transcript has, junctions no one transcript joins, or a mate that holds a base of the intron the other skips), else `unpaired`, which `unpaired_by_reason` splits by the furthest check of the pair rule any of its alignments reached (`missing_mate`, `reference`, `strand`, `outward`, `length`, `oversized`); `excluded_by_option` (`--no-include-multimap`: more than one usable alignment); and `placed`, `unique` (one usable alignment) or `multimapping` (more). The report's read-fate bar shows every read pair by outcome |
| `fragment_stats` | The fragments (the placed read pairs): `total`, `genic` and `intergenic` counts; `with_annotated_sj` (the annotated SJ count); a `splice` sub-block with the splice-type breakdown, one count per fragment, a multimapper as one representative hit, preferring one with a candidate, then ascending index reference, start, end, splice class and strand ambiguity (`unspliced`, `spliced_annotated`, `spliced_implicit`; a spliced fragment's junctions are always annotated, and `spliced_annotated` equals `with_annotated_sj`); `hits_rejected`, the pairings of an R1 alignment with an R2 alignment tried and dropped, by reason (`missing_mate`, `reference`, `strand`, `outward`, `length`: the two mates are not one molecule; `oversized` for a hit that exceeds the short-read limits; `contradictory`: a mate holds a base of the intron the other skips, or their junctions overlap without being equal or name both strands; `novel_junction`, `unsupported`: no one annotated transcript overlapping both mates holds the junctions it observes; `off_index`: both mates on one reference the index does not hold; `chimeric`: a mate aligned in pieces); `nh_above_reported`, the read pairs whose largest `NH` exceeds the records reported for a mate (a truncated output, whose multiplicity is read from the alignments present); and `mismatch_rate`, the library's mismatch rate read on its unique unspliced alignments (`mismatches`, their summed `NM`; `bases`, the read bases aligned by their records that carry `NM`; `rate`, one more mismatch in two more bases, so never 0, and `null` with no base), at which a multimapper's alignments are priced against each other and a read's run into an intron against the transcript that splices it out |
| `strand_model` | `read1_sense` (read 1 on the RNA's own strand: an R1-sense protocol, else R1-antisense), `strand_specificity`, `p_r1_sense`, `n_training_fragments`, the per-junction strand table's QC (`sj`: `n_sj`, `n_observations` and the junctions' depth, `depth_median`, `depth_p90`, `depth_p99`, `depth_max`), `posterior_variance`, `ci_95`; the junction fit behind κ — `kappa` (the spliced reads' sense fraction, `pooled` over every read, and `genuine` as every stage of the run reads it: each junction counts by what its reads are worth, the few that are like none of the others hardly count, and it is as near one half as the reads leave open that the library keeps no strands), `strand_live` (whether the strands are informative: the library's sense fraction lies further from one half than the rate of one place may differ from it), `strand_overdispersion` (`beta-binomial`: how far one place's strand split may lie from the one that its composition leads to expect, as a standard deviation, for its scatter and for what is unknown of κ, which calibration allows for at every object) and `strand_scatter` (the standard deviation of one junction's own sense fraction about κ; where the reads show none, as much as they cannot exclude); and a `diagnostics` sub-block comparing the all-exonic model (`exonic_all_specificity`, `exonic_all_p_r1_sense`, `exonic_all_n_fragments`) to the spliced-only model (`contamination_gap` — a positive value flags unstranded gDNA contamination) |
| `calibration` | Library-scalar calibration outputs (see below) |
| `unannotated` | The places with no annotated gene that hold more fragments than the gDNA background explains (see below) |
| `gdna_em_effective_length` | Summary of the loci table's column of that name: its `min`, `median`, `p95`, `max` |
| `fragment_length` | Per-category FL **summary statistics only** (`n_observations`, `mean`, `std`, `median`, `mode`, `max_size`, `overflow_count`, `overflow_fraction`) for `global`, `gdna`, `rna` and the five pools. The raw per-bin histograms are in `fragment_lengths.feather` |
| `length_tables` | The EM's two fragment-length tables and the decision behind them (see below) |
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
    "capture_response": {                        // whether the library was captured, and how its RNA was
      "chance":                   <float>,       //   the chance that the library was captured
      "exons_raised":             <float>,       //   the chance that the exons hold captured gDNA: that more fragments cross both ends of an exon than lie in the introns beside it; 0 to 1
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
    "fraction_rna_sense":         <float>,       // sense fraction used by calibration, 0.5 where the strands are not read
    "n_regions":                  <int>,         // number of calibration regions
    "n_boundaries":               <int>,         // number of contiguous boundaries between adjacent regions
    "n_sj":                       <int>          // number of splice junctions
  }
}
```

Where no capture is read `chance` is 0 and `alike`, `followed` and `part` stand at 1. Where no junctions can be compared
(`junction_pairs` 0) they stand at 0.33, 0.25 and 0.22, which is what is assumed beforehand. Neither is a measurement.

`gdna_capture_weight` and `gdna_capture_saturation` are calibration's capture result. A probe captures fragments, so
wherever a probe lies the gDNA is raised for as far as a fragment that holds it reaches. Rigel does not know where the
probes are, and reads capture from that gDNA alone:

1. The uncaptured background is the gDNA between genes, with its spread from place to place. A reference sequence that
   has copies of its own, like the mitochondrial genome, is read against its own intergenic sequence, so that its many
   copies are not taken for capture.
2. Each exon, and each boundary near one, is read from its own gDNA together with the gDNA of whatever lies within a
   fragment's length of it. The weight of those surroundings is estimated from the library, as are the strength of capture
   and the share of places captured: six numbers in all, and none is set by hand. The level at which an exon is captured
   is never read from the rest of its gene, since a panel may probe one exon and not the next.
3. An intron away from any exon is read from its own gDNA alone. However many exons a panel probes, such an intron is
   taken for captured only where its own gDNA leaves the background.
4. Whether an exon is captured at all is inferred jointly with its own edges and, across each splice that RNA is seen to
   cross, with the edge at the other end, because much RNA on an exon masks its gDNA. An exon and its edges count as one
   as far as a fragment reaches. Farther off, and across a splice, how often they are captured alike is estimated from
   the library: in most cases where a panel tiles every exon, and seldom where it puts one probe on a gene.
5. In a stranded library an exon whose RNA can lie on one strand only is read by its strands, because gDNA lies on both.
   RNA of the other strand, which no annotation explains, is allowed for. The exon's surroundings enter too, and the two
   are weighed against each other.
6. A region that is more likely uncaptured than captured reads exactly `1`.

**Is it capture?** gDNA's readings can be wrong. A few RNA fragments are always mistaken for gDNA, and where the library
holds little of it they look like strong enrichment. Rigel uses two kinds of evidence, and adds them up.

*The exons.* A probe pulls down whole fragments. The gDNA it catches covers the probe and reaches beyond it on both
sides, by as much as a fragment is long. On the exon itself RNA may lie, but spliced RNA does not cross the exon's ends.
So Rigel looks there, at every exon between two introns. The question is whether more fragments cross both of its ends
than the gDNA background and the splices at that exon explain, while the introns beside it hold no more than that
background. Beside many splices an exon shows little, because some of the RNA is not spliced yet. A fragment that lies
wholly in the intron cannot have touched a probe on the exon. RNA that keeps its introns and gDNA that the sample holds
in more copies fill the introns too, and so does a single molecule whose cDNA was amplified before it was cut, as in a
single cell. Such an exon shows nothing. No strand is needed, and nothing is asked of a gene's outer exons, because
transcripts start and end there at many places and panels avoid them. In a library of little depth one exon shows next
to nothing. So none is decided on: what each shows is added up over all of them, and set against the share of exons that
may stand out for reasons of their own, one in a hundred on average. A captured library that holds next to no gDNA can
show such exons too, and then its gDNA readings are worth nothing. So the exons are worth odds of four to one at most.
Where no exon of the annotation lies between two introns the exons show nothing, and only the RNA can. A genome without
introns has no such RNA either, and a library is taken for uncaptured there.

*The library's own RNA.* Probes raise gDNA and RNA alike, so if the readings are capture, RNA must follow them. RNA can
only be compared with RNA where the same transcripts lie, for otherwise two places differ because their transcripts do.
Rigel therefore compares pairs of neighbouring splice junctions that exactly the same annotated transcripts use.
Whatever the isoforms' amounts are, every molecule that holds one junction holds the other. If gDNA's readings show one
of the two enriched tenfold over the other and their spliced fragments agree, over many such pairs, RNA does not follow
them. Either they are no capture, or the panel covers its genes evenly and the readings differ by chance. So that is
evidence against capture at two to one and no more, and RNA's own enrichment is then next to none. Pairs of places that
would look the same either way are uninformative. So is what the isoforms' amounts could explain: an isoform that ends
just behind one of the two junctions shows it less often than the others do. Degraded RNA selected by its tail thins out
from the 3' end. That drift is measured on the same pairs and allowed for, so that it is not taken for capture.

*No gene decides for a library.* A reading can be wrong, and a gene can have transcripts that the annotation lacks. So a
part of the genes may be misread, and another part may differ for reasons of their own, which is as often against the
readings as with them. One gene by itself is worth a few to one, six to one at most for capture, however many fragments
and isoforms it has. Capture is seen where the RNA of several genes follows the readings.

From these, some tens of thousands of pairs in a human library, Rigel estimates

- `chance`, the chance that the library was captured. Every enrichment, gDNA's and RNA's, is raised to this power. It is
  close to 0 in an uncaptured library, and every enrichment is then close to 1. It is 1 where RNA follows clearly;
- `alike` and `followed`: at which part of the genes RNA was captured as gDNA was, and how much of the differences among
  captured places it follows there. Readings have errors, and what RNA does not follow is error for the most part. RNA's
  enrichment is then nearer to the library's captured level than gDNA's reading. The contrast between a captured place
  and an uncaptured one stays;
- `part`: elsewhere, as when RNA that met no probe was mixed in, RNA takes this share of the logarithm of every
  enrichment.

Together RNA gets the power `alike + (1 - alike) * part` of the captured level. That number rises with the part of the
RNA that was captured, but it is no measurement of that part. In the one real pair of pools that can be checked it lies
near the truth where little or all of the RNA was captured, and above it between (`docs/EQUATIONS.md` §11). It also
changes with the depth and the strands, because readings of few fragments are more often wrong: the RNA of one captured
library of the cell line VCaP gets 0.93 with 19.5 million read pairs and 0.30 with a tenth of them, and 0.57 and 0.98
with the strands removed. So a low `alike` or `part` does not show that RNA was not captured.

The result is a chance, and a library whose evidence is weak gets one in between and its corrections in part. The exons
are evidence for capture where about one in twenty of those that are read stand out. With strands about three in a
thousand are enough, if they lie in different genes and hold some ten fragments each, for gDNA lies on both strands and
RNA that the annotation lacks on one. With strands the library's own RNA shows capture as well. Without them nothing
else can (*Small panels*, under Known limitations). Read the isoforms of such a library with care.

**A panel of a few genes**, or one that covers its genes evenly, often loses its correction or a part of it. A few genes
cannot make capture certain, and in a gene that is covered evenly every junction is captured alike, so that its RNA
shows no difference. Then the exons are left, worth four to one at most. Over 119 simulated panels of this kind gene
error is 4,183,113 fragments, where 0.8.3 had 5,187,267.

**What a reading rests on.** In a stranded library gDNA is measured under RNA, because it lies on both strands and RNA
on one. A library without strands cannot be measured so. What calibration calls gDNA under RNA is there an estimate that
was made from the RNA, and RNA follows it whether or not the library was captured. So RNA that follows the readings
counts as evidence for capture only as far as they are measurements, `readings_trusted`: near 1 with strands, and
without them the chance that the exons are raised. A library that keeps part of its strands lies
between. RNA that refutes the readings counts in full, up to that bound.

The log reports the same numbers and, where no capture is read, the reason. On a library without usable strands
calibration logs a warning where capture shows (see [Known limitations](#known-limitations)).

Every efficiency and `gdna_capture_saturation` are published relative to the uncaptured background (`baseline = 1.0`).
`gdna_capture_saturation` (`>= 1`) is the median efficiency of the captured exons, each weighted by the RNA that capture
added to it. Like every efficiency it is gDNA's, published as applied: the enrichment read, raised to that chance. A
region without evidence carries `1`. Where no capture is read (`gdna_capture_weight = 0`), saturation, junction cap and
every efficiency equal `1`. `gdna_bulk_density` is the intergenic gDNA density. It is `null` when the reference has no
intergenic opportunity, when fewer than half a deconvolved intergenic gDNA fragment lies there, and when no gDNA landscape
is fitted (`--calib-refit-iters 0`). The report shows the intergenic bulk density and the saturated enrichment
descriptively: no pass/fail verdict.

`summary.json` also records three things about the run itself:
- `config_sha256`, the digest of the `config.yaml` that Rigel wrote. A later run into the same directory replaces that
  file only if it still has this digest, so a `config.yaml` that you wrote or edited is never overwritten.
- `retired_modes`, where there are any, the permissions of files that a later run made obsolete, such as `report.html`
  or exported tables. If you had made one private, it is written again as private. An interrupted run keeps the list in
  `.rigel-pending-modes.json`.
- `annotated_bam_published`, only with `--annotated-bam`: `true` once that file is complete and in its place.

`junction_capture_cap` is the level a splice junction's capture is capped at in `em_effective_length`, in the same
uncaptured-baseline units as `gdna_capture_saturation`. Genomic DNA never crosses a junction, while RNA crosses it: each
junction's spliced fragments are read against the unspliced RNA of the exons beside it, and where the library's
junctions together support a level above RNA's saturated enrichment the cap is raised to it. It equals that enrichment
wherever the spliced counts support no higher level, and `1` where no capture is read.

A captured library with little gDNA, or whose panel covers a few genes evenly, can read no capture: see
[Known limitations](#known-limitations).

The **`observable_genome`** block is the index's unobservable mask as the run read it (see
[Mappability](#mappability)): every count Rigel divides by the places a fragment
could have come from, gDNA's and every transcript's alike, counts only the places that avoid these bases.

```jsonc
{
  "observable_genome": {
    "rule":               <str>,       // what the mask is: the alignable store's zero set, or the reference's N runs
    "read_length":        <int|null>,  // the store's read-length bin the mask reads; null without a store
    "observable_bases":   <int>,       // the genome's bases a fragment can be observed on
    "unobservable_bases": <int>,       // its masked bases
    "store":              <obj|null>,  // the store the mask came from: aligner, aligner_version, read_length_bins, frag_len_mean, frag_len_sd, error_rate, references_from_fasta (references it lacks, masked at their N runs); null without one
    "by_reference":       <obj>        // per reference: observable_bases, unobservable_bases
  }
}
```

**`unannotated`** names the regions without an annotated gene in which the library holds more fragments than its gDNA
background explains. A fragment there has no transcript to belong to, so Rigel counts it as gDNA. If a gene is missing
from the annotation and its RNA is abundant, that is the largest error a run can make: the RNA is counted as gDNA, and
calibration infers from it gDNA that the library does not hold. Rigel cannot correct this, only report it.

```jsonc
{
  "unannotated": {
    "regions":              <int>,    // how many such regions
    "excess_fragments":     <float>,  // their fragments beyond the gDNA background, summed
    "exceeds_every_gene":   <bool>,   // whether that is more than any annotated gene holds; the run then logs a warning (not in a library without usable strands whose chance of capture is above one half)
    "largest":              [ { "ref", "start", "end", "fragments", "excess_fragments" }, ... ]  // the five with the largest excess; start is 0-based
  }
}
```

`calibration_track.feather` holds the same excess for every region, in `unannotated_excess`. Look at the regions with the
largest excess in a genome browser. If they are genes, add them to the annotation and rebuild the index. In a stranded
library, fragments that lie on both strands alike are gDNA and are left out. Without strands captured gDNA between genes,
or an amplified segment, is listed too, and needs no action. A library without usable strands whose chance of capture is
above one half is therefore not warned, and its regions are only listed. Only regions outside every gene are examined: a
missing gene inside another gene's intron is not named.

The RNA and gDNA fragment-length models calibration reads are reported under the top-level **`fragment_length`** key (as
`fragment_length.rna` and `fragment_length.gdna`), alongside the global model and the five pools. RNA's is that of the
fragments spliced across an annotated junction and gDNA's that of the fragments that lie wholly between genes. Each of
these counts by the chance that its strand is the one of its region that holds fewer, so one by itself counts by half,
and `n_observations` is what they come to. That leaves out most of the RNA of genes that the annotation lacks, for the
RNA of a gene lies on one strand and gDNA on both. In a library without strands it stays in, and gDNA's model then leans
towards RNA's. No region decides by itself: gDNA's model is that of the whole library unless the others still show a
difference when any one is left out. So a library with a single region between genes, however deep, is read with one
length law for both. The EM scores both origins with two tables built from them: RNA's law for both, as far as chance
and hybrid capture can explain the difference between the two laws. By the part of it that neither explains, gDNA's
table moves towards gDNA's own law, brought into RNA's captured frame. The **`length_tables`** block shows how far:

```jsonc
{
  "length_tables": {
    "weight":               <float>,  // 0 = one shared law, 1 = gDNA's own law; continuous between
    "captured":             <float>,  // the captured share that would explain RNA's lengths best, 0 to 1; 0 where RNA is no longer than gDNA
    "contrast":             <float>,  // how far RNA's and gDNA's lengths differ beyond chance; 0 = alike
    "explained":            <float>,  // how far so much capture makes them differ; weight = max(contrast^2 - explained^2, 0) / (contrast^2 + noise)
    "noise":                <float>,  // the squared distance that chance may have made: sampling noise, and any one region between genes or spliced fragment
    "rna_table_mean":       <float>,  // the RNA table's mean, bp
    "gdna_table_mean":      <float>,  // the gDNA table's mean, bp
    "gdna_uncaptured_mean": <float>   // gDNA's off-target law's mean, bp
  }
}
```

Capture only lengthens, so `explained` is 0 where RNA is no longer than gDNA. Where RNA is the longer, the
difference is put down to capture as far as capture can make one, whether or not the library shows any. The
`calibration` block above is the complete set of calibration keys.

### Annotated BAM

Produced by `--annotated-bam PATH`. Requires a second pass over the BAM.

Rigel writes each input record once, in its original order within each read name. Filtered records (unmapped, or of a
read pair that is QC failed or a skipped duplicate) pass through unchanged. On eligible records Rigel replaces any
aligner tag of the same name, including HISAT2's `ZS:i`. With a scan budget of at least three threads, the caller checks
and tags the records while one BGZF worker compresses blocks and an output thread writes them. Smaller budgets use
synchronous compression.

The quantification tables are written before this pass begins. Rigel compares the outcome and status
counts and the digest of the read pairs and alignments against the original scan. The digest covers
reference, position, flags, CIGAR, junctions, clips and the tags read. The write uses a temporary
file beside the destination. Rigel publishes it only after a successful close and agreement with
the scan. On failure the previous BAM stays in place. Keep the input BAM unchanged between passes.

| Tag | Type | Description |
|-----|------|-------------|
| `ZT` | string | Assigned transcript ID, or `.` |
| `ZG` | string | Assigned gene ID, or `.` |
| `ZR` | string | Assigned gene name / symbol, or `.` |
| `ZI` | int | Transcript index into rigel reference (`-1` if unassigned) |
| `ZJ` | int | Gene index into rigel reference (`-1` if unassigned) |
| `ZF` | int | Assignment flags bitfield (see below) |
| `ZW` | float | Posterior probability of the assignment |
| `ZC` | string | Input-ambiguity class: `unambig`, `ambig_same_strand`, `ambig_opp_strand`, `multimapper`, or `.` for a fragment the EM never scored; `unused_alignment` on a placed read pair's record that is in none of its usable alignments (one the pair rule rejected, one that pairs with nothing, a supplementary record), with the fragment's other tags; for a read pair withheld with no usable alignment (`ZF` 0), `off_index` when one of its alignments lies on a reference the index does not hold, else `chimeric` when one of its alignments has a mate aligned in pieces, else `unannotated_splice` when no one annotated transcript explains the splicing of one of its alignments, else `unpaired` |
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

Calibration is the middle stage of `rigel quant`: it runs once, in-process, between the BAM scan and the per-locus EM, on
the fragment tallies the scanner deposits during its single pass (no extra read of the BAM). Rigel distinguishes RNA of
either strand, spliced or not, from genomic DNA contamination, which is unspliced, unstranded and genome-wide (and
enriched on probed exons under hybrid capture). A spliced fragment is certified RNA; calibration's job is to split each
genomic region's *unspliced* mass into sense RNA, antisense RNA and gDNA, using the balance of the counts between the
strands, the evidence of neighbouring regions and junctions, and a library-wide prior on gDNA density fitted from the
data. The theory is in `docs/EQUATIONS.md` and the design in `docs/DESIGN.md`.

### What calibration produces

- **Library scalars**, in `summary.json` → `calibration`: `gdna_density_global`, `fraction_rna_sense` (the sense fraction
  used by the solver, 0.5 in a library that is unstranded or whose strands are too weak to be read), the physical
  intergenic gDNA density `gdna_bulk_density` (used as the intergenic background rate for multimappers), how far gDNA's
  capture readings are applied (`gdna_capture_weight`), its saturated enrichment over the uncaptured background
  `gdna_capture_saturation`, whether the library was captured and how its RNA was (`capture_response`), and the cap on a
  splice junction's capture, `junction_capture_cap`. The junction fit behind κ, and how far one junction's strand rate
  scatters about it, are in `strand_model`.
- **A per-locus Dirichlet prior** — `count_gdna_prior` and `count_rna_prior` in `loci.feather`
  — which sets the gDNA-vs-RNA split each locus's EM starts from, plus the gDNA component's
  effective length. RNA is distributed among transcripts by the EM, not by calibration.
- **A genome-browser track** of the solved gDNA density, `calibration_track.feather` /
  `.bedgraph`.

The per-locus priors are priors: a decisive per-locus likelihood overrides them, so where a locus's
own evidence contradicts calibration, that evidence generally prevails.

### The two knobs

Advanced; the defaults suit standard libraries.

- `--calib-refit-iters N` (default `3`) — how many times calibration re-fits its population
  gDNA-density prior on the current solve and re-solves. `0` gives the prior-free first solve, which fits no
  gDNA landscape and so applies no capture correction (every capture efficiency is 1).
- `--intron-departure-prior E` (default `0.01`) — the intron abundance model's departure prior. Calibration reads every
  intron's unspliced count against the gDNA law of the library's own intergenic regions, and an intron's excess over
  that background is RNA. `E` is the probability that a region is not at the background (a probe's reach, a copy-number
  change, a mappability gap). It caps the weight of the background against an intron's own strand evidence, so decisive
  strand evidence prevails. How much of the intergenic sequence is transcribed is estimated from the library, not set
  here. The same probability is used four times more. The capture reading takes it as the chance that an intron away
  from every exon is captured, since a panel's exons carry no information on its introns. And an exon may be raised for
  reasons of its own as often as `E`. So without strands raised exons are evidence for capture only where they are a
  larger share, and with strands a few are enough, though what the strands show at the exons of one gene counts at `1/E`
  to one at most. It is also the chance that a region beside or between the genes, or one listed in `unannotated`, holds
  more than the background for a reason of its own. As far as a library does not keep its strands, that also decides how
  far exons may hold more gDNA than the rest of the genome. Raising `E` makes a captured library harder to recognise.

  A stranded library measures its introns' own value from their strands, with `E` as the prior's centre, so there `E`
  hardly moves a result. The log reports the value, and how strongly the data prefer it to `E` (in nats, the natural
  logarithm of the odds). A value near 1 means that the background describes the library's introns poorly, and that
  their gDNA is read from their strands instead. A shallow library gives a high value for this reason: where the
  background predicts less than one gDNA fragment for most introns, it attributes each fragment there to RNA, and the
  strands show that it is gDNA. An unstranded library uses `E` itself.

  The background does not depend on `E`. Its rate, its spread and the share of intergenic regions that RNA reached are
  fitted together. RNA in intergenic regions (run-through past genes, enhancer RNA, nascent-RNA protocols such as GRO-seq,
  PRO-seq and TT-seq) raises the rate little while most regions are clean, and much once it reaches most of them. In 1,000
  simulated regions whose gDNA is unevenly spread, RNA of 2.5 times the median gDNA count makes the rate 1.6 times the
  true one where it reaches half of the regions and 2.1 times where it reaches seven in ten, and there at ten times the
  count 4.5 times (0.8.3: 1.9, 2.5 and 6.9). No setting corrects that. The log reports the fitted background beside the
  naive pooled rate and the number of regions at the background: a fitted rate far below the pooled one, or few regions at
  the background, indicates that the intergenic regions carry RNA.

`CalibrationConfig.sweep_logodds_step` sets the spacing of the log-odds grid on which neighbouring
regions pass evidence to one another. A region's own posterior is read between the grid's points wherever
the grid would misread it, so its result hardly depends on the spacing. A sharp incoming message can still
be underresolved on the original grid. See [§9 of the equations](EQUATIONS.md#9-priors-on-a-grid).
The step is a Python setting. `--sweep-block-slots` changes the memory a sweep takes, down to what its longest piece
needs, and never the result.

The numerical methods' settings, the QC thresholds and the resource budgets are in `rigel.config.CONSTANTS`, by
component, each documented with why it has its value. Other fixed numbers stand in the code that reads them: the prior
odds of the capture decision, the limit on strandedness, one of the scan, and those of the calibration's solve.
`docs/ROADMAP.md`, *Chosen numbers that are left*, lists what was chosen by hand and what it moves. What is no setting
of a command cannot be configured.

### When to suspect that calibration is wrong

- A high `fraction_gdna` in `summary.json` → `quantification` on a presumed-clean library, or an implausible
  `gdna_density_global`, has two usual causes. RNA of genes the annotation lacks is counted as gDNA: look at
  `unannotated`. Or the strand signal is weak (near-unstranded data), so the result rests mainly on the prior: inspect
  `strand_model.strand_specificity`.
- Heavy nascent RNA in `nascent_quant.feather` for a short-fragment library is usually
  an identifiability limit within that locus rather than a calibration error.
- You captured the library, and `calibration.capture_response.chance` is well below 1, as with a panel of a few genes, one
  that covers its genes evenly, or next to no gDNA. Then little of the correction was applied, and the isoforms are about
  as wrong as without one. Where only a part of the RNA was captured the correction can be too strong. See [Known
  limitations](#known-limitations).
- `unstranded_capture_warning` is `true`, or you captured a library that keeps no strands: the split between gDNA and RNA
  can be far off in either direction. A captured library of a genome with few introns, such as yeast, is not warned about
  and is no better.
- `strand_model.n_training_fragments` is small, as in nearly pure DNA or a very small library: whether the library keeps
  strands is then not known, nor is its share of DNA.

---

## Snakemake integration

A typical pipeline aligns (STAR, HISAT2 or minimap2), name-sorts the BAM, builds the Rigel index
once, and runs `rigel quant` per sample. The Snakefile below does the last three; every flag it
uses is documented in [Commands](#commands).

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

---

## Supported aligners

| Aligner | SJ strand tag | Notes |
|---------|--------------|-------|
| STAR | `XS` | Written only with `--outSAMstrandField intronMotif`; collate its unsorted output first ([Name-sorted or collated](#bam)) |
| HISAT2 | `XS` | Standard RNA-seq workflow |
| minimap2 | `ts` | Short-read splice mode (`-ax splice:sr`) |

The default `--sj-strand-tag auto` reads both tags on every spliced record. One usable tag or two agreeing
tags give the junction strand. Disagreement is a contradiction and the alignment is withheld. A tag with
a value other than `+` or `-` reads as absent. When several records describe one mate's same alignment,
Rigel combines their strand observations. An absent tag contributes no evidence. Opposite observations
contradict each other even when one record is primary. Each usable alignment still counts once.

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
    --sj-strand-tag XS \
    --threads 16 \
    --seed    42
```

### Repeating a run with TSV tables

```bash
rigel quant --bam sample.bam --index index/ -o results/ --threads 1 --tsv
rigel quant --config results/config.yaml      # rerun later from the emitted config
rigel export results/ --format tsv            # or convert existing Feather outputs afterward
```

Fix the seed, index, BAM, build and solver settings for a repeat. The default seed is fixed.
In 0.8.3 use one thread to keep the scanner's addition order stable. From 0.9.0 the scanner sums the
same deposits exactly at any thread count, and the solver orders its inputs before drawing assignments. Test repeatability
with `compare_repeats.py` as described in [TESTING.md](TESTING.md#repeatability-on-a-fixed-library).
Timings and file paths can differ. Reordering indistinguishable reads can change the
assignment of an individual read even when every count table agrees.
A build for another processor can round the last digit of some mathematical functions differently.
That can move fragments between near-identical isoforms, and hardly between genes.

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

- **Preserve completed runs.** Choose a fresh run directory and, when requested, a new annotated BAM
  for each version. Keep the original BAM and seed. For comparisons across versions record the actual
  thread count, assignment mode, solver and iteration budget. See [TESTING.md](TESTING.md) for checks.
- **Ribosomal RNA genes are required.** `rigel index` refuses an annotation that lacks one. Run `rigel rrna` on yours
  first, or give `--allow-missing-rrna`. An index built by 0.8.3 still works, and every run on it warns that the index
  does not record whether it holds them. Rebuild it for libraries of total RNA.
- **Index.** 0.9.0 keeps index format 14. Existing format-14 indexes can be reused with unchanged inputs and options.
  Regenerate scan caches and oracle partitions after a scanner change.
- **Summary schema `12 → 13`:** `summary.json` holds the chance that the library was captured and what shows it
  (`calibration.capture_response`), and `rigel report` shows the chance. `gdna_capture_weight` is now that chance. In an
  uncaptured library it is close to 0 and seldom exactly 0, so change a script that takes any value above 0 for capture.
  Keep a 0.8.3 environment to render reports of 0.8.3's runs. A rerun into a directory that 0.8.3 wrote is refused until
  its `config.yaml` is moved aside. A fresh directory is better.
- **An option is gone.** `--intron-overhang-tolerance` has no successor, because the bases themselves decide. A command
  that gives it fails. Every `config.yaml` that 0.8 wrote holds its key, so 0.9.0 refuses the file: delete the line
  `intron_overhang_tolerance`, or repeat the run on the version that wrote it. `summary.json` no longer holds
  `strand_model.junction_classes`, `length_tables.bound` and `length_tables.rna_captured_fraction`.
- **Numerical compatibility.** Estimates move. The scanner accumulates fractional weights exactly and
  revises splice handling. The solver sorts units within each locus and converges where 0.8.3 stopped at
  the iteration budget, so splits between weakly identified isoforms change most. Compare both transcripts and genes.
- **Defaults.** The CLI keeps `vbem`, 1,000 updates and `sample`. Use `--assignment-mode fractional --emit-locus-stats`
  when comparing estimators. Treat `--rna-only-manifest` as an experiment. Optional group totals repeat on each member
  row. Sum the ordinary `count` column to recover the library total for an annotated target set.

### From 0.8.2 to 0.8.3

- **Index format `13 → 14`:** `sj.feather` now stores junction microhomology metadata
  ([issue #117](https://github.com/mkiyer/rigel/issues/117)). Rebuild every index with `rigel index`. Build new format-14
  indexes into **fresh versioned directories** rather than rebuilding in-place over a shared directory with active readers
  across NFS hosts.
- **Summary schema `11 → 12`:** `summary.json` increments `schema_version` to `12`. Retain an older Rigel environment if
  you need to re-render HTML reports from archived schema-11 runs.
- **Shared and read-only output directories.** `quant`, `report` and `export` coordinate through the persistent regular
  file `.rigel.lock`. On NFS, verify cross-client file locks on the deployment mount. Keep the lock in place. `rigel
  quant` checks existing directories and acquires the lock **before loading the index**. Refused legacy directories remain
  untouched. `rigel report` and `rigel export` support read-only run directories (with or without `.rigel.lock`) when
  writing to a writable external `-o` destination. They refuse symlink and non-regular locks.

### Running concurrent jobs and recovering interruptions

- **Concurrent jobs.** Give each sample, job and array task a distinct `-o`. From 0.9.0 a conflicting command
  exits immediately with an error. If another job creates a new `quant` destination during index loading, the
  run also stops. A later rerun into a completed directory still replaces its results.
- **Shared indices.** From 0.9.0 the index also uses `.rigel.lock`. Multiple jobs can load it together.
  A reader who may not read the lock file is refused, since it could not tell whether the index is being rebuilt:
  `chmod a+r index/.rigel.lock` opens it. The file is hidden, so `chmod a+r index/*` passes over it.
  Finish any build before starting jobs with older Rigel versions.
  A legacy directory without a lock file must stay immutable when readers cannot create the file.
- **Interrupted writes.** On filesystems that support hard links, Rigel links each temporary product to a hidden
  `.rigel-stage-*` entry while `quant` writes it. Both names share one copy. A retry under the same writer lock can
  reclaim a verified pair left by a killed writer. For a separate annotated BAM, request the same `--annotated-bam` path
  on the retry. Unpaired files, older temporary files and files left outside the linked write interval need manual review.
  Keep the lock and both links intact. Avoid deleting by wildcard.
- **Safe retries.** Rigel verifies the generated header and exact bytes of `config.yaml` against the schema-13
  `summary.json` up front before loading the index. If an interruption left no marker, the private
  `.rigel-pending-modes.json` journal can supply the expected digest. The journal also preserves restrictive POSIX
  modes. A cleanup warning after summary publication leaves the completed tables usable. Use a fresh output directory
  when rerunning a job of `0.8.3` or before, or move any unverified `config.yaml` aside.
- **Replay to a different output directory.** If the saved run wrote an annotated BAM, pass a new
  `--annotated-bam` path explicitly. Use a distinct path per run. Rigel checks for collisions with known run
  products and spill directories. Separate runs cannot coordinate arbitrary files outside their directories.
- **Parameter checks.** Use one spelling of each key per YAML mapping. Hyphens and underscores are equivalent.
  Top-level settings retain precedence over command-specific blocks. A scan buffer size must fit in the
  platform's byte count.

---

## Known limitations

Rigel 0.9.0 ships with the accuracy summary and limitations below. Unless stated otherwise, each number was
measured on simulated libraries with known truth. Where two versions are compared, both read the same alignments, with the
same number of threads (eight, or four or one for the small libraries) and fractional assignment (`rigel quant
--assignment-mode fractional`). 0.9.0 gives the same numbers at any number of threads. An entry that gives no 0.9.0 number
was measured on 0.8.3 or earlier. The libraries cover:
- a ladder of gDNA levels from none to 98 %;
- stranded and unstranded;
- with and without hybrid capture;
- aligned both by the simulator and by STAR at the recommended settings ([Input requirements](#input-requirements)).

They hold two chromosomes, 21 and 22, so 10 million fragments there are as deep as about 350 million over a whole genome.
What changes at ordinary depth is under *A shallow captured library shows only part of its capture*, below.

The numbers give the size of an effect on those libraries, and do not predict it for yours. The simulated libraries
without capture draw about a fifth of their RNA from nascent RNA, against about 4 % in a typical library, so an error that
moves nascent RNA is larger there than in most real data. In the captured ones it is 2 %, because probes lie on exons.
Most limitations link to a GitHub issue, where the measurements are recorded and the work continues.

Where an entry counts fragments, a pool's error is its estimate minus its truth (signed), for each of the three pools
(gDNA, nascent RNA, annotated RNA), followed by gene absolute error (`Σ|est − truth|`) and transcript absolute error
(`Σ|est − truth|`). Libraries with and without strands, captured or not, are not summed together.

### Summary against 0.8.3

Sixteen libraries of 10 million fragments: gDNA at none, 5 %, 50 % and 98 %, stranded or not, captured or not. Each cell
is the absolute error in fragments, summed over the four gDNA levels, 0.8.3 → 0.9.0:

| Stratum | gene, STAR's alignments | transcript, STAR's | gene, the simulator's | transcript, the simulator's |
|---|---:|---:|---:|---:|
| Unstranded, no capture | 96,728 → 97,177 | 533,059 → 482,206 | 53,249 → 52,358 | 401,733 → 409,467 |
| Stranded, no capture | 73,531 → 74,981 | 502,415 → 428,946 | 40,059 → 41,243 | 378,903 → 368,955 |
| Stranded, captured | 443,410 → 388,722 | 1,766,784 → 1,538,352 | 326,955 → 314,964 | 1,544,414 → 1,410,651 |
| Unstranded, captured (unsupported) | 1,050,066 → 818,482 | 2,852,773 → 2,073,501 | 849,412 → 690,389 | 2,525,405 → 1,878,820 |

What got worse, and why:
- **gene error without capture, aligned with STAR, at 0 and 5 % gDNA** (62,882 → 66,692 fragments over the two libraries
  without strands, 48,009 → 49,204 over the two with). The EM now converges where 0.8.3 stopped at its budget, which
  helps transcripts and moves reads between genes that share sequence;
- **isoforms of uncaptured libraries without strands on the simulator's own alignments** (401,733 → 409,467 over the
  four levels of gDNA, worse at 0, 5 and 50 %), and the genes of those with strands there (40,059 → 41,243);
- **gDNA among the loci of real uncaptured RNA**: in 8 mixtures of K562 RNA with its DNA 442,542 → 454,965 fragments of
  gDNA are misplaced with strands and 368,568 → 379,242 without;
- **genes on an amplified segment of a captured library with strands**, in the SEQC2 mixtures below;
- **isoforms and genes on some probe designs.** Transcript error rises on 17 of the 50 captured libraries summed below,
  most of all with one probe a gene at 1 % gDNA (2,569,252 → 3,103,506), one probe a gene at 50 % gDNA (711,202 →
  889,299), one probe a gene of very different strength at 50 % gDNA (988,647 → 1,164,474), a panel of ten genes at 5 %
  gDNA (1,653,917 → 1,814,675). Gene error rises on 11, most of all with one probe a gene at 1 % gDNA (420,358 →
  453,804), a panel of ten genes at 5 % gDNA (19,215 → 37,711), uneven gDNA, its level drawn anew for every 1,500 bases,
  at 5 % gDNA (11,537 → 19,373);
- **genes of simulated captured libraries with strands and 98 and 99 % gDNA** (24,005 → 24,609, 17,066 → 18,903
  fragments a library);
- **isoforms in small libraries of few genes, and agreement between repeats of near-identical isoforms** (see
  *Near-identical transcripts*, below). In captured stranded libraries of 50 genes, 200,000 fragments each, isoform
  error goes from 21,887 to 24,219 fragments a library, while gene error falls from 2,446 to 2,343.
  It comes from the EM: with no gDNA, where neither version reads capture, it goes from 23,279 to 30,445;
- **genes of some small captured panels, and of some that cover their genes evenly**, whose capture is applied in part or
  not at all (see *Small panels*, below);
- **captured DNA with a handful of RNA fragments.** 0.8.3 took two to five spliced reads that agree for perfect strands,
  which happened to be right, and 0.9.0 leaves the strands open. In a library with one probe a gene and 10 RNA fragments
  among 10 million 3,427 → 1,578,004 of the DNA are called RNA, and gene error goes 696 → 1,259,021. Rigel warns there.
  With no RNA at all 0.9.0 is better (below);
- **captured libraries of a compact genome**, because few or no introns can show the capture: read against an annotation
  without an intron (gene error 572,357 → 2,665,665 over five yeast libraries with strands, 577,271 → 2,665,365 over
  five without) and with the introns annotated (93,224 → 166,857 and 1,045,515 → 2,523,770). Uncaptured ones got better
  (213,996 → 140,861 and 213,576 → 141,393 without an intron, 82,150 → 69,511 and 247,947 → 142,457 with).

Row by row, with the gDNA pool, STAR's half of the table is in `docs/ROADMAP.md`. Over other sets of simulated libraries
the errors sum to:

| stratum | libraries | how many | gene error, 0.8.3 → 0.9.0 | transcript error, 0.8.3 → 0.9.0 |
|---|---|---:|---:|---:|
| With strands, not captured | small, 0.2 to 10 million fragments | 38 | 588,403 → 320,841 | 5,181,189 → 2,160,895 |
|  | ten million fragments, 50 to 100 % gDNA | 8 | 65,461 → 67,375 | 351,739 → 338,367 |
|  | strands kept in 90 % of the fragments | 4 | 76,523 → 78,434 | 508,469 → 434,924 |
|  | 0.3 to 20 million fragments, no gDNA or 0.1 % at most | 38 | 864,718 → 471,885 | 7,894,893 → 3,704,242 |
|  | yeast, 0 to 95 % gDNA | 5 | 82,150 → 69,511 | 82,150 → 69,511 |
| Without strands, not captured | small, 0.2 to 10 million fragments | 14 | 100,457 → 97,396 | 853,808 → 819,549 |
|  | ten million fragments, 50 to 100 % gDNA | 7 | 102,757 → 87,802 | 409,512 → 387,422 |
|  | strands kept in 55 to 75 % of the fragments | 12 | 251,585 → 248,059 | 1,565,344 → 1,325,749 |
|  | 0.3 to 20 million fragments, no gDNA or 0.1 % at most | 26 | 577,450 → 407,623 | 2,453,005 → 2,324,839 |
|  | small, made without strands | 20 | 624,250 → 165,745 | 2,156,083 → 1,195,244 |
|  | yeast, 0 to 95 % gDNA | 5 | 247,947 → 142,457 | 247,947 → 142,457 |
| With strands, captured | 13 probe designs, 0 to 50 % gDNA, 40 of ten million fragments and ten of 1.17 million | 50 | 7,387,312 → 6,504,253 | 73,712,136 → 70,820,412 |
|  | small, 0.2 to 10 million fragments, panels of five genes to all | 646 | 37,420,079 → 30,951,278 | 337,149,450 → 240,981,648 |
|  | ten million fragments, 50 to 100 % gDNA | 25 | 740,317 → 1,947,842 | 2,118,113 → 3,288,290 |
|  | strands kept in 90 % of the fragments | 4 | 573,991 → 514,675 | 2,657,844 → 2,096,746 |
|  | yeast, 0 to 95 % gDNA | 5 | 93,224 → 166,857 | 93,224 → 166,857 |
| Without strands, captured (unsupported) | small, 0.2 to 10 million fragments, panels of five genes to all | 55 | 5,864,310 → 4,540,717 | 25,910,449 → 20,611,426 |
|  | ten million fragments, 50 to 100 % gDNA | 19 | 9,718,321 → 6,601,906 | 12,149,347 → 8,538,110 |
|  | strands kept in 55 to 75 % of the fragments | 12 | 2,517,889 → 2,009,943 | 10,820,586 → 6,832,517 |
|  | small, made without strands | 60 | 7,695,516 → 6,399,399 | 33,152,583 → 29,131,245 |
|  | yeast, 0 to 95 % gDNA | 5 | 1,045,515 → 2,523,770 | 1,045,515 → 2,523,770 |

**Libraries that are nearly all genomic DNA.** Ten million simulated fragments, absolute error in fragments, the mean of
the libraries in each row, 0.8.3 → 0.9.0:

| Stratum | gDNA | libraries | RNA fragments in each | gDNA error | gene error | transcript error |
|---|---|---:|---:|---:|---:|---:|
| Unstranded, no capture | 90 % | 1 | 1,000,000 | 70,559 → 57,480 | 17,808 → 13,288 | 57,604 → 52,840 |
| Unstranded, no capture | 95 % | 1 | 500,000 | 63,228 → 47,872 | 17,024 → 11,716 | 42,960 → 37,229 |
| Unstranded, no capture | 98 % | 2 | 200,000 | 86,808 → 84,765 | 11,149 → 9,824 | 29,008 → 27,949 |
| Unstranded, no capture | 99 % | 1 | 100,000 | 11,488 → 3,060 | 7,840 → 7,852 | 21,052 → 20,779 |
| Stranded, no capture | 90 % | 1 | 1,000,000 | 42,423 → 42,875 | 8,694 → 8,636 | 42,038 → 41,973 |
| Stranded, no capture | 95 % | 1 | 500,000 | 45,460 → 44,343 | 7,831 → 7,618 | 34,731 → 34,547 |
| Stranded, no capture | 98 % | 2 | 200,000 | 85,664 → 85,350 | 6,815 → 6,745 | 24,543 → 24,671 |
| Stranded, no capture | 99 % | 1 | 100,000 | 13,922 → 12,461 | 6,006 → 5,870 | 17,944 → 17,725 |
| Stranded, no capture | 100 % | 1 | 10 | 665 → 10,417 | 32 → 1,970 | 32 → 1,970 |
| Stranded, captured | 90 % | 5 | 1,000,000 | 8,286 → 8,731 | 47,722 → 40,213 | 153,506 → 150,914 |
| Stranded, captured | 95 % | 5 | 500,000 | 8,550 → 5,217 | 36,934 → 36,923 | 95,590 → 96,599 |
| Stranded, captured | 98 % | 2 | 200,000 | 28,023 → 17,841 | 24,005 → 24,609 | 41,029 → 39,763 |
| Stranded, captured | 99 % | 5 | 100,000 | 14,051 → 4,866 | 17,066 → 18,903 | 33,942 → 34,805 |
| Stranded, captured | 100 % | 3 | 10 | 3,108 → 526,897 | 1,036 → 420,192 | 1,042 → 420,196 |
| Unstranded, captured (unsupported) | 90 % | 5 | 1,000,000 | 1,804,637 → 887,586 | 631,728 → 433,906 | 846,628 → 598,231 |
| Unstranded, captured (unsupported) | 95 % | 5 | 500,000 | 1,917,853 → 951,590 | 597,816 → 417,114 | 717,493 → 507,619 |
| Unstranded, captured (unsupported) | 98 % | 2 | 200,000 | 1,101,123 → 244,403 | 169,298 → 85,121 | 198,605 → 112,480 |
| Unstranded, captured (unsupported) | 99 % | 5 | 100,000 | 1,966,335 → 890,254 | 530,693 → 347,904 | 559,466 → 368,459 |

The same on public data. The SEQC2 onco-panel study (*Scientific Data* 2024, 11:892) captured the DNA and the RNA of one
pool of ten cell lines with the same panel. Two such pairs were mixed read pair by read pair, on four chromosomes, so the
source of each is known. A gene's error is its count in the mixture less its count in the same RNA alone:

| SEQC2 mixtures | DNA | mixtures | RNA read pairs in each | gDNA error | gene error | of it on the amplified segment | transcript error |
|---|---|---:|---:|---:|---:|---:|---:|
| Stranded | 50 % | 2 | 5,733,814 | 536,806 → 13,945 | 317,845 → 176,244 | 21,711 → 29,643 | 4,694,079 → 4,407,784 |
| Stranded | 90 % | 2 | 674,156 | 234,229 → 12,842 | 44,070 → 40,539 | 4,139 → 4,435 | 416,218 → 404,516 |
| Stranded | 95 % | 2 | 319,160 | 204,243 → 25,427 | 27,496 → 25,064 | 2,084 → 2,798 | 205,695 → 190,333 |
| Stranded | 98 % | 2 | 123,836 | 194,234 → 35,992 | 16,506 → 16,040 | 1,405 → 2,400 | 94,100 → 87,822 |
| Stranded | 99 % | 2 | 61,227 | 186,431 → 38,720 | 12,356 → 12,086 | 946 → 1,863 | 54,883 → 49,666 |
| Without strands | 50 % | 1 | 5,726,884 | 3,714,564 → 2,670,337 | 1,220,594 → 530,839 | 186,151 → 72,266 | 3,371,144 → 4,397,999 |
| Without strands | 90 % | 1 | 637,901 | 3,772,425 → 2,516,661 | 1,156,131 → 260,692 | 179,300 → 51,593 | 1,572,188 → 777,209 |
| Without strands | 95 % | 1 | 302,066 | 3,786,495 → 2,365,912 | 1,131,410 → 210,658 | 178,362 → 44,869 | 1,359,419 → 460,283 |
| Without strands | 98 % | 1 | 117,443 | 3,798,615 → 2,196,078 | 1,112,553 → 163,937 | 178,199 → 35,896 | 1,216,502 → 262,963 |
| Without strands | 99 % | 1 | 58,014 | 3,797,985 → 2,007,320 | 1,100,486 → 138,883 | 177,915 → 31,342 | 1,155,606 → 188,554 |
| No RNA added | 100 % | 2 | 0 | 4,143,133 → 1,993,292 | 1,041,871 → 62,437 | 178,747 → 21,712 | 1,041,871 → 62,437 |

With strands, 0.1 to 0.7 % of the DNA is called RNA at 90 % DNA and above, and the genes hold but for those of one
segment of chromosome 17 (57 to 62.5 Mb) that is amplified in the DNA. Without strands a captured library is unsupported
(below). Capture is read there too. Gene error falls (1,220,594 → 530,839 at 50 % DNA, 1,156,131 → 260,692 at 90 %), but
transcript error rises at 50 % (3,371,144 → 4,397,999), and a third to nearly half of the DNA is still called RNA.

**Archived tumours** (2026-12-28). Captured RNA of archived tissue can hold a great deal of gDNA, and only a fragment or
two of it on each exon. Fifteen public libraries of lung and breast cancer (FFPE, Twist's core exome and Agilent's
SureSelect, 2 or 4 million read pairs of each) hold 23 to 71 % gDNA among the unspliced fragments on their exons. The
truth is not known. But gDNA lies on both strands alike, so it is twice what lies against the only gene of a place, less
the strand errors. Some RNA lies there too, which makes this measure about 6 % too high in the library where it was
looked into. Of 1,189,215 such fragments 0.8.3 counts 346,720 as RNA and 0.9.0 101,914, between 2 and 30 % by library.
Summed over the genes that no other gene overlaps, the difference from this measure falls from 440,395 to 319,604, and
an answer without an error would have 275,994. 0.8.3 recognises the capture in 7 of the 15 and 0.9.0 in all. Where such
a library holds less gDNA its capture is missed more often. Of 24 more captured libraries, of tissue and of degraded
RNA, 14 get a chance above one half, and none did in 0.8.3. Of 47 libraries of cell lines and tissues, archived ones
among them, that nobody captured none is taken for captured (0.8.3: 3). What is still lost lies in exons of up to 300
bases for the most part (`docs/ROADMAP.md`). Without strands most of it is still lost.

**Captured DNA with hardly any RNA, or none**, as a control may be. The strandedness of a library is learned from its
spliced reads, and that takes some hundred RNA fragments. Over 12 simulated libraries with 100 or 1,000 of them among
millions of DNA, 119 million in all, 355,316 → 114,980 of the DNA are called RNA. Twenty RNA fragments leave open
whether the library keeps strands at all: over 4 such libraries made with strands 2,013,007 → 254,642 of 38 million DNA
fragments are called RNA, and over 6 made without 1,751,518 → 2,965,389 of 59 million. With none it is 13,633,775 →
4,057,161 of 102 million over 17 made with strands and 9,728,032 → 2,982,775 of 63 million over 12 made without. Panels
of one probe a gene lose most there: in three such libraries of ten million DNA fragments and no RNA 3.2 to 3.5 million
were called RNA, and 1.3 to 1.6 million are now. Over 8 random parts of SEQC2's captured DNA of 172,000 to 639,000
fragments it is 1,840,927 → 1,224,574 of 3 million, most of it called nascent RNA in introns.

### Every library

**Rigel quantifies only the RNA the annotation holds**
([issue #12](https://github.com/mkiyer/rigel/issues/12)). Four things happen to RNA the annotation leaves out:
- an unspliced fragment no annotated transcript can explain is assigned to genomic DNA;
- so is RNA that crosses an annotated exon or intron on the other strand. Its strand shows that it is not DNA, but where
  the annotation has transcripts on one strand only, Rigel considers only gDNA and that strand's RNA;
- a read pair requiring a splice that no single annotated transcript supports is withheld
  (`unannotated_splice` under `read_pairs` in `summary.json`). After 0.8.3, if the junctions are known and
  microhomology permits a valid contiguous molecule, Rigel can count that molecule even when the far mate
  lies beyond the transcript's end.
- the transcripts that remain absorb part of the rest.

With a lncRNA left out of the annotation, more than half of its RNA was assigned to gDNA, and the error on the genes
left in rose 1.4–3.0 times. An annotation that is merely incomplete has the same effect. With the 3' end cut from a
quarter of the genes and one gene in twenty missing, a simulated library of 10 million fragments without gDNA has
462,073 assigned to gDNA, against 3,357 with the whole annotation. A stranded one that holds 500,004 gDNA fragments has
924,007 assigned to gDNA, against 498,635. 0.8.3 does the same. Use the most complete annotation you can.

**Without strands, RNA that the annotation lacks raises gDNA's count.** gDNA's fragment lengths are measured between
genes. In a stranded library the strand that holds fewer fragments shows them nearly free of RNA. In an unstranded one
the RNA of missing genes is measured with them, and where there is little gDNA it is most of what lies there. gDNA then
looks as long as RNA, and some RNA is counted as gDNA. In eight mixtures of uncaptured K562 RNA with up to half gDNA,
without strands, 379,242 fragments of gDNA are missing or in excess, locus by locus, where it was 368,568 in 0.8.3. RNA
without any gDNA shows the same with strands too, because its unspliced fragments are a little shorter than its spliced
ones. In the K562 library of 81 million pairs without added gDNA 1,442,731 fragments are counted as gDNA, where it was
1,124,908.

**Where there is little gDNA and no capture, more RNA is counted as gDNA than in 0.8.3.** In uncaptured public RNA
(SEQC2) with 18 % of K562's gDNA, with strands, 293,883 of 4.0 million RNA pairs are counted as gDNA (0.8.3: 253,427)
and 110,240 of 0.9 million gDNA pairs as RNA (115,281). Locus by locus 125,722 fragments of gDNA are missing or in
excess, where it was 87,615. 0.8.3 took gDNA for longer than it is, so that hardly any short fragment could be gDNA.
That lost short gDNA and spared short RNA. What is counted as gDNA now and was not then is short unspliced RNA, most of
it in introns. The genes do not lose: against the same RNA read alone they are 11,740 fragments off, where it was
15,097. With captured gDNA the right lengths win: in captured RNA with half captured gDNA 526,763 of 5.7 million gDNA
pairs are counted as RNA, where it was 1,032,934, and 582,316 of 5.7 million RNA pairs as gDNA, where it was 455,622.

**A nascent span's own count is not identifiable when spans overlap**
([issue #13](https://github.com/mkiyer/rigel/issues/13)). Spans whose ends lie within `--end-tolerance` are one span.
Spans that overlap with ends further apart stay separate, and the EM cannot distinguish them, so it can put a family's
nascent RNA on any one of them. Read nascent RNA per gene, or per family of overlapping spans (Overlapping spans,
under `nascent_quant`).

**Near-identical transcripts can share nearly all their evidence** ([issue
#34](https://github.com/mkiyer/rigel/issues/34)). Small changes in the evidence or the iteration budget can shift
substantial counts between isoforms. A split can also affect genes when the copies belong to different genes. On one
simulated library (STAR's alignments, stranded, no gDNA, no capture) two non-coding genes whose main transcripts agree
in all 777 bases hold 4,567 of the 27,470 fragments of gene error. In 0.8.3 they held 3,800 of 25,761. For such a pair
only the sum of the two genes is reliable. Compare the group total and the individual estimates. Copies that are
identical in every read are the extreme case. All of their fragments can go to one copy, and a single read pair, even of
another gene, can decide to which. In a public library of fission yeast the fit reaches its limit between two copies of
the 5.8S ribosomal RNA. Whichever of 300,000 read pairs was left out, some 1,500 fragments moved from one copy to the
other, and five at most did where the fit ran to its end. Since 0.9.0 the fit runs until it converges at most loci, and
that is not always better: where many transcripts of a gene differ by little more than their ends, it tends to give all
of their fragments to a few of them. Over five simulated libraries of the project's test chromosome, which has such
clusters of ten, transcript error is 382,294 fragments against 261,752 in 0.8.3, and gene error 37,276 against 36,908.
For the same reason two runs on nearly the same reads agree less about such isoforms. When 1 % of gDNA is added to one
real K562 library of two million pairs, 25,155 fragments move between isoforms, where it was 12,558 in 0.8.3. Between
genes 9,227 move, where it was 6,483.

Check `iteration_limit_loci` in `summary.json`. For individual loci run with `--emit-locus-stats`.
In `locus_stats.feather`, use `squarem_stop_reason` to distinguish `iteration_limit` from `tolerance`.
The last allowed iteration can still meet tolerance.

**A gDNA read the aligner splices counts as RNA** ([issue #140](https://github.com/mkiyer/rigel/issues/140)). A spliced
fragment is certified RNA. An aligner can splice a genomic-DNA read without also reporting its contiguous alignment.
Where the read's bases beyond the junction are also those of the intron (microhomology), Rigel treats the read as
unspliced ([issue #117](https://github.com/mkiyer/rigel/issues/117)). Where they are not, it counts the read as RNA. At
the recommended STAR settings STAR reports both. On the simulated libraries, before issue #117, such reads were under
0.11 % of the gDNA called RNA. Their share of real STAR output has not been measured.

**A read spliced within a junction's microhomology is less informative for calibration**
([issue #120](https://github.com/mkiyer/rigel/issues/120)). Rigel reads such a read unspliced
(issue #117), so calibration counts it as an unspliced read crossing the exon–intron boundary, although it is as likely
spliced RNA as gDNA. Measured against Rigel without issue #117:
- **At 5 % gDNA,** calibration's per-object error above the chance floor rises 0.36–0.47 points of the library's true
  gDNA on the simulator's alignments: stranded without capture 4.33 → 4.80 %, unstranded 4.35 → 4.71 %, stranded
  with capture 9.33 → 9.79 %. On STAR's alignments it rises 0.06–0.40 points.
- **At 50 % gDNA,** the locus prior's gDNA error rises 1,232 to 4,103 fragments on the simulator's alignments and 622
  to 1,966 on STAR's, of the library's 5 million gDNA fragments.

**Duplicated sequence on an aligner's input** ([issue #10](https://github.com/mkiyer/rigel/issues/10)). Where the
reference repeats itself, gDNA the aligner reports at several places is partly called RNA, and RNA is split wrongly
between the copies of a duplicated gene. In a STAR-aligned captured library at 98 % gDNA, 5.3 % of the multimapping
gDNA was called RNA, against 1.4 % when every read sat at its true place.

**One locus can hold most of an aligned library** ([issue #78](https://github.com/mkiyer/rigel/issues/78)). On
STAR's alignments, multimapping reads link loci into one that held 61–78 % of a library's fragments. The EM reads one
gDNA rate per locus, so inside that locus calibration's local gDNA estimates enter only through their sum. That
locus is also the one that most often reaches the iteration cap in these runs. The accuracy cost of
pooling regions with different local gDNA rates remains uncertain.

**In a library with few junctions a few pairs on the wrong strand can spoil the strand rate.** Of 200 good pairs at
three junctions the rate is read as 0.97, and with 5 pairs on the wrong strand at a fourth as 0.76. That lies within one
standard deviation of one half, so the strands are not read. At two junctions a single wrong pair does that. At ten
junctions 5 wrong pairs take it from 0.99 to 0.98.

**The end from which the genome is read still moves a little.** The same genome written from its other end changed the
counts of all genes by 193 to 3,697 fragments in four real libraries of 0.7 to 3.6 million (measured before the last
repairs of 0.9.0), and by 192 to 2,489 if the copies of the ribosomal repeat count as one gene. Near-identical isoforms
exchange more, 3,260 to 19,360, because the EM stopped before it had settled between them. In three small simulated
libraries another draw of the held fragments moved them as much.

**Strand errors that differ from place to place cost some accuracy.** In a stranded library a small share of the RNA is
read on the wrong strand, and gDNA is distinguished from RNA by what exceeds that share. In real libraries the share is
not the same everywhere: the spliced reads show it, and `strand_scatter` in `summary.json` gives its standard deviation
from junction to junction (0.0033 about a mean of 0.0007 in K562 total RNA). Rigel allows for that at every place, so
much RNA whose own share lies a little above the library's is no evidence of gDNA. Something is left. With the scatter
of K562 total RNA laid on simulated stranded libraries of 10 million fragments, 5 % of them gDNA and 1 % of the RNA on
the wrong strand, gene error goes from 12,616 to 13,729 fragments without capture and from 53,222 to 64,180 with it
(0.8.3: 12,067 to 25,978, and 63,551 to 144,546). In simulated libraries of 4 million fragments of RNA alone 10,049 are
assigned to gDNA where the wrong-strand share scatters by 0.06 about a mean of 0.12, and 3,917 at 0.007 about 0.012,
against 1,158 to 1,829 without scatter (0.8.3: 44,548 in the first). Stranded libraries with more than a few reads in a
thousand on the wrong strand are the ones to check.

Most unstranded libraries show a slight excess of one strand. Read as strand information it turned RNA with many
fragments to gDNA. So calibration takes the strands of an object for what they are worth where the share of fragments
that keep theirs differs from place to place, by the library's own junctions. In 16 public libraries with weak strands
that is nothing or next to it, and the density of the fragments decides, for gDNA that nobody captured lies evenly. The
log says how much of its information a fragment's strand keeps. The first 2 million read pairs of public libraries with
weak strands:

| library | strands kept | scatter | information left | counted as gDNA, 0.8.3 | with the strands read | 0.9.0 |
|---|---:|---:|---:|---:|---:|---:|
| fly SRR2891763 | 56.7 % | 0.055 | 0.0006 | 93,621 | 189,309 | 67,632 |
| worm SRR2015492 | 52.6 % | 0.030 | 0 | 226,062 | 222,047 | 221,293 |
| worm SRR3289724 | 50.5 % | 0.030 | 0 | 74,377 | 79,189 | 61,210 |
| yeast SRR18362107 | 51.1 % | 0.006 | 0.0001 | 937,568 | 567,851 | 613,713 |
| mouse SRR3129827 | 50.6 % | 0.007 | 0 | 58,576 | 165,101 | 59,811 |
| mouse SRR868734 | 50.4 % | 0.035 | 0 | 36,528 | 27,797 | 29,252 |
| fly SRR891621 | 50.5 % | 0.013 | 0 | 35,016 | 20,666 | 18,741 |

In a small library of few genes the density shows little (next heading).

**In a library without gDNA a little RNA is still assigned to gDNA**
([issue #131](https://github.com/mkiyer/rigel/issues/131)). Of eight simulated libraries of 10 million fragments without
gDNA, Rigel assigns 114 to 6,412 to gDNA in six (0.8.3: 101 to 5,093 in all eight), and 34,124 and 43,694 in the
captured ones without strands, whose capture it now recognises. In all of the four that keep their strands it is more
than in 0.8.3 (181 → 1,470, 561 → 3,357, 1,184 → 3,827 and 3,689 → 6,412). It is highest where strand errors differ from
place to place (above). Such a library shows no fragment lengths of gDNA either. RNA's then stand in for them, and
length no longer tells the two apart. These fragments are RNA where two genes overlap on opposite strands and, on STAR's
alignments, reads placed on a paralog, a repeat or a pseudogene. What that does to the capture reading is under the next
heading.

Small libraries of few genes keep nearly all of their RNA, whatever part of their strands is kept. Over 60 simulated
ones of 10,000 to 500,000 fragments and 2 to 200 genes, none with gDNA, Rigel assigns 339 of their 7 million fragments
to gDNA (0.8.3: 26,594). Gene error goes 31,074 → 5,169 over the 36 that keep 75 % of their strands or less, and rises,
3,299 → 3,629, over the 24 that keep 90 or 99 %. From 5 to 95 % gDNA it falls in the former (123,259 → 44,095 over 108)
and hardly changes in the latter (27,571 → 27,998 over 72). Where 75 or 90 % of the strands are kept and gDNA is 0.1 %
or less it goes 7,928 → 7,322 over
48. Few spliced fragments mislead the strands less than they did. Of 630 simulated libraries of 3,000 to 100,000
fragments that keep 50 to 97 % of their strands none loses more than 13 % of its RNA to gDNA (4 % at 100,000 fragments),
where 163 lost more than half in 0.8.3. But where a whole library holds only 5 to 14 spliced pairs, each of them can
still change the counts by a fifth of the library, and in one drawn captured library by two fifths. They are all that
shows whether the strands were kept.

**Single cells and a few nanograms of RNA.** Rigel reads one library a run and no cell barcodes, UMIs or read groups.
Split a pooled BAM by cell first, and let a tool that reads the UMIs mark the copies. A protocol whose first read is a
barcode leaves single reads of RNA, and Rigel refuses those. Where RNA was amplified before it was cut, one molecule
leaves many fragments with different ends, which no tool marks as copies. So counts are less certain than they look. Of
13 public libraries of this kind, nine of them single cells, none was taken for captured.

### Libraries without capture

**Ribosomal RNA must have gene models** ([issue #122](https://github.com/mkiyer/rigel/issues/122)). It is most of the
RNA in a cell, and most annotations lack its genes. GRCh38 carries eight copies of the 45S repeat, of which GENCODE has
the 5.8S genes alone. The rest of their RNA is then counted as nascent RNA inside the introns of the genes that span
them, and as gDNA where the annotation holds nothing, or only a gene of the other strand. In a total RNA library that is
the largest error there is. So since 0.9.0 `rigel index` refuses an annotation that lacks them, and `rigel rrna` adds
them (see [rigel rrna](#rigel-rrna)). K562 total RNA, whose own gDNA is far below 1 %, with GENCODE alone and with the
models:

| read pairs | index | annotated | nascent | gDNA | `gdna_capture_weight` |
|---|---|---:|---:|---:|---:|
| 2 million | GENCODE alone | 1,196,303 | 582,481 | 86,846 | 0.00 |
| 2 million | with the models | 1,601,502 | 224,286 | 39,842 | 0.00 |
| 81 million | GENCODE alone | 51,249,031 | 24,841,091 | 3,532,520 | 0.00 |
| 81 million | with the models | 68,414,417 | 9,765,494 | 1,442,731 | 0.00 |

Keep the genes of both strands. This library was depleted of ribosomal RNA, and most of what is left at the repeats is
antisense probe on the opposite strand ([rigel rrna](#rigel-rrna)).

**Any other missing gene does the same, the more so the higher its expression**
([issue #12](https://github.com/mkiyer/rigel/issues/12)). In a simulated stranded library of 10 million fragments without
gDNA, the most highly expressed genes were taken out of the annotation:

| genes left out | their RNA, with its nascent part | assigned to gDNA | gene error, the genes left | transcript error, the genes left |
|---|---:|---:|---:|---:|
| none | 0 | +3,357 | 11,161 | 135,870 |
| the most highly expressed | 651,488 | +580,551 | 11,311 | 125,571 |
| the 3 most highly expressed | 1,007,134 | +634,492 | 51,024 | 159,975 |
| the 10 most highly expressed | 1,785,458 | +1,063,131 | 66,394 | 149,137 |

Most of the missing genes' RNA is assigned to gDNA, and the rest to their neighbours. Otherwise the genes that remain are
little affected in a library without capture. The run names the regions without a gene that hold the largest
excess, in the log and in `summary.json` (`unannotated`), and warns where together they hold more than any annotated
gene.

**Genes of one exon in a library without strands.** A transcript of one exon has no splice junction, so in an unstranded
library nothing measured on it shows directly that its fragments are RNA. Rigel compares their density with the gDNA
densities that the rest of the library shows. Where gDNA is high and the gene's expression is low, its count can fit the
local gDNA level and be assigned to gDNA whole. A zero at such a gene can reflect this detection limit.

A library of few genes, as of a small targeted panel or an amplicon library, shows little of its gDNA densities to
compare with, and 0.8.3 could assign even a highly expressed gene to gDNA whole. In a simulated library of three genes
without gDNA, one of them of a single exon with 8,424 fragments, it assigned all of these to gDNA, and 0.9.0 assigns 1
of them. A stranded protocol is still the better choice for such libraries.

**Yeast, bacteria and other compact genomes.** Rigel was made for genomes whose genes are spliced, and two things it
relies on are scarce here:
- *Spliced fragments.* A library's strandedness is estimated from them, and only they are certain to be RNA. Yeast has
  enough. A bacterium has none, so its library is read as unstranded even where it is not, and only the density of a
  gene's fragments distinguishes its RNA from gDNA. A gene expressed at no more than the gDNA's level cannot be quantified
  there.
- *The ends of the transcripts.* The public annotations of yeast and of bacteria hold coding sequences alone. Every
  transcript runs past them, and a fragment that crosses an annotated end by more than a few bases fits no transcript
  and is counted as gDNA, in every library. An annotation with the untranslated ends keeps these fragments.

The first 2 million read pairs of eight public uncaptured libraries, aligned with STAR against the Ensembl annotation,
with genomic read pairs of the same organism added (0.8.3 → 0.9.0). 0.8.3 reads the strands only from an `XS` tag, which
these alignments lack, so it read all of them as unstranded:

| library | its strands | RNA, no DNA added | gDNA found of 105,263 pairs added | of 500,000 | of 2,000,000 |
|---|---|---:|---:|---:|---:|
| yeast SRR453566 | none | 751,846 → 1,159,580 | 685,774 → 140,773 | 965,818 → 506,485 | 1,955,991 → 1,867,423 |
| yeast SRR453569 | none | 671,206 → 999,011 | 113,079 → 138,842 | 389,046 → 492,034 | 1,625,241 → 1,847,076 |
| yeast SRR18362107 | none | 519,745 → 845,676 | 170,760 → 101,593 | 558,027 → 473,150 | 1,586,676 → 1,833,201 |
| yeast SRR28411571 | kept | 1,032,759 → 1,689,628 | −111,885 → 97,552 | 102,767 → 484,035 | 1,980,310 → 1,892,306 |
| yeast SRR10440983 | kept | 179,221 → 1,220,725 | 90,709 → 104,044 | −192,766 → 492,389 | 1,615,282 → 1,884,041 |
| *E. coli* DRR100428 | none | 364,059 → 1,232,916 | 17,922 → 127,305 | 339,840 → 545,816 | 1,689,413 → 2,019,529 |
| *E. coli* SRR13520040 | kept, not seen | 121,220 → 715,140 | 58,240 → 101,596 | 420,132 → 478,130 | 1,764,159 → 1,896,626 |
| *E. coli* SRR5912835 | kept, not seen | 184,511 → 1,022,482 | −114,562 → 99,746 | 152,508 → 484,071 | 1,447,437 → 1,910,297 |

Two of the *E. coli* libraries are stranded, which Rigel cannot see. By their strands 1,677 genes hold 50
fragments of RNA or more. 1,462 of these genes were given less than a tenth of their RNA by 0.8.3, and
106 are now. The two yeast libraries that are stranded were read once more with their strands removed. Over
their eight mixtures the genes are then 6,021,271 → 1,346,786 fragments off the reading with strands. Rigel remains a
poor choice for bacteria. For yeast use a stranded protocol.

On genomes simulated without introns, whose RNA ends where the annotation does, gene error over 240 uncaptured libraries
with 0 to 50 % gDNA is 809,841 fragments of 77,035,100 (0.8.3: 3,393,605). Over 20 simulated yeast libraries of 0 to
95 % gDNA, five of a kind, it goes 82,150 → 69,511 in the uncaptured ones with strands and 247,947 → 142,457 in those
without, 93,224 → 166,857 in the captured ones with strands and 1,045,515 → 2,523,770 in those without. Over twenty
libraries simulated from the same annotation without its introns it goes, with and without strands, 213,996 → 140,861
and 213,576 → 141,393 in the uncaptured ones, and 572,357 → 2,665,665 and 577,271 → 2,665,365 in the captured. Do not
use Rigel for a captured library on a genome without introns, nor for one without strands where few genes have introns,
as in yeast. No capture is read there, and at every level of gDNA that was simulated, 0.5 to 95 %, about four fifths of
the captured gDNA are counted as RNA.

**RNA that lies near the 3' ends of its genes, without strands.** In a library without usable strands Rigel compares an
exon's unspliced fragments with the spliced ones at its junctions, because the RNA of an exon is spliced to other exons
and gDNA is not. Where most fragments come from the last few hundred bases of the transcripts, as after degradation and
poly(A) selection, a last exon holds many fragments that are too far from its junction to be spliced, and part of them
is assigned to gDNA. In twenty simulated libraries of 40 genes, most of whose fragments lie so and a tenth of which are
gDNA, gene error is 9,560 fragments of 2 million (0.8.3: 54,809). A stranded protocol avoids it.

**The sparse introns of an unstranded library** ([issue #82](https://github.com/mkiyer/rigel/issues/82)). Rigel reads
an intron's gDNA against the library's own intergenic gDNA level. Where that level predicts under one fragment for the
intron, every fragment the intron holds looks like an excess, so some gDNA there is counted as nascent RNA. On a
stranded library the introns' own strands correct this. On an unstranded library nothing does.

**Capture is hardly ever read where there is none.** Of 225 simulated ones the chance of capture lies under 1 in 100 in
187 and above one half in 2, and the enrichment applied exceeds 2 in 10, where it did in 16 in 0.8.3. They hold none to
100 % gDNA in 0.3 to 20 million fragments, and keep their strands whole, in part or not at all. In 16 real mixtures of
uncaptured K562 RNA with whole-genome DNA of the same line, none to 50 % DNA, the chance of capture is 0.002 at most,
and in 67 runs on public libraries of yeast, *E. coli*, fission yeast, fly, worm, mouse and *Arabidopsis* it is 0.006 at
most. Three things can still mislead it:
- a segment of the genome that is present in more copies (below);
- a small library with next to no gDNA, where three or four exons can suggest it. Of 1,068 random simulated ones of 2 to
  80 genes that keep their strands none gets a chance above one half;
- readings that are partly made from RNA, which RNA then follows: in a library with weak strands and much gDNA, or where
  much RNA lies beside the genes and next to no gDNA is there. The highest chance of all, 0.64, goes to a library of 8
  million fragments, 0.1 % of them gDNA, that keeps the strand of 55 % of its fragments and holds RNA of the other
  strand at 4 times what K562 total RNA holds. An enrichment of 82 is applied to it, and the run warns. Its gene error
  is 29,928 fragments (44,322 in 0.8.3) and its transcript error 155,336 (170,959).

**An amplified segment can look like weak capture.** gDNA alone cannot show whether a region is captured or present in
more copies. Two things tell them apart. The space between genes is raised there as much as the genes are, and RNA's
junctions do not follow where the copies differ within a gene. So the SEQC2 mixtures over four chromosomes, one of which
K562 holds in more copies, get a chance under 0.001 where nothing was captured.

### Captured libraries

**At 5 % gDNA calibration misses its own target** ([issue #91](https://github.com/mkiyer/rigel/issues/91)). In the
simulated stranded captured library of 10 million fragments, calibration's error summed over exons, introns and their
boundaries is 8.64 % of the gDNA beyond what chance explains (`(78,908 − 35,709) / 500,004`), where the target
is 5 % and 0.8.3 reached 9.70 %. Every other supported library of that benchmark meets it. The captured ones without
strands miss it, with 26.6 % at 5 % gDNA and 11.5 % at 50 %. Much of the error is at boundaries of
exon and intron, where too much is assigned to gDNA. The library's totals can look right all the same, because errors in
both directions cancel in them.

**Capture is read from gDNA alone** ([issue #89](https://github.com/mkiyer/rigel/issues/89), [issue
#83](https://github.com/mkiyer/rigel/issues/83)). Rigel reads hybrid-capture enrichment from the gDNA that the probes
pulled down. With no gDNA nothing shows it: the transcripts of a captured library are as wrong as with no capture model,
and part of its nascent RNA is counted as annotated RNA. The few readings that such a library has were made from RNA
that was mistaken for gDNA. Captured RNA follows even these a little. The more junctions a library has the surer that
looks, and then false readings are applied. Between two sequencing runs of SEQC2's captured RNA without gDNA, on four
chromosomes, 582,600 fragments change transcripts (3,115,757 in 0.8.3), and 586,970 without any correction. With six
times as many junctions, about as many as a whole genome has, it would be 998,559.

A little gDNA helps the genes first. In the simulated stranded captured libraries of 10 million fragments, 212,000 to
224,000 of them nascent RNA:

| gDNA | gDNA fragments | `gdna_capture_weight` | gDNA pool | nascent pool | annotated pool | gene error, 0.8.3 → 0.9.0 | transcript error, 0.8.3 → 0.9.0 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 % | 0 | 0.01 | +1,470 | −84,252 | +82,782 | 201,954 → 202,223 | 786,863 → 782,924 |
| 0.1 % | 10,000 | 0.78 | +9,012 | −62,895 | +53,883 | 205,606 → 180,189 | 789,852 → 740,697 |
| 0.3 % | 30,000 | 1.00 | +6,310 | −34,567 | +28,257 | 125,955 → 94,617 | 1,441,972 → 612,078 |
| 0.5 % | 50,000 | 1.00 | +1,439 | −22,290 | +20,852 | 101,865 → 98,690 | 965,097 → 556,344 |
| 1 % | 100,000 | 1.00 | +1,440 | −17,649 | +16,209 | 69,456 → 56,036 | 755,916 → 476,515 |
| 5 % | 500,004 | 1.00 | +13,835 | −32,601 | +18,765 | 58,504 → 53,780 | 501,088 → 399,532 |

At 0.1 % gDNA a captured exon holds a fragment or two, and the split between isoforms depends on which exon happens to
hold one. Regard the isoforms of such a library as unknown. The chance of capture can lie anywhere between 0 and 1
there, and few fragments decide where. In SEQC2's captured RNA without added gDNA, 5.7 million read pairs, one more
fragment inside an exon moved the gDNA pool from 45,157 to 52,967 fragments, and leaving out one read pair in a hundred
moved it by up to 20,000.

**What a reading gains depends on the probe design.** Rigel does not know where the probes are. It estimates from each
library how often neighbouring exons are captured alike. Stranded captured libraries of 10 million fragments, absolute
error in fragments, 0.8.3 → 0.9.0:

| probe design | gDNA | gene error | transcript error |
|---|---:|---:|---:|
| Every exon tiled | 1 % | 69,453 → 56,036 | 755,944 → 476,515 |
|  | 5 % | 58,499 → 53,780 | 501,072 → 399,532 |
|  | 50 % | 49,977 → 41,765 | 222,998 → 195,486 |
| One probe a gene | 1 % | 420,358 → 453,804 | 2,569,252 → 3,103,506 |
|  | 5 % | 302,569 → 155,820 | 1,531,033 → 1,675,141 |
|  | 50 % | 147,649 → 99,441 | 711,202 → 889,299 |
| Probes placed anywhere | 1 % | 163,894 → 118,231 | 2,184,099 → 1,951,715 |
|  | 5 % | 121,902 → 99,914 | 1,388,717 → 1,434,590 |
|  | 50 % | 106,615 → 83,192 | 757,512 → 700,766 |
| Whole exons drawn at random | 1 % | 74,188 → 45,851 | 1,352,663 → 1,206,346 |
|  | 5 % | 52,171 → 32,222 | 868,414 → 825,459 |
|  | 50 % | 54,174 → 42,430 | 503,546 → 419,196 |

At this depth isoform error is lowest where a panel tiles every exon, and gene error where it tiles every exon or holds
whole exons drawn at random. One probe a gene is the hardest for the genes: most of the gene lies out of the probe's
reach, and an exon there with much RNA cannot show that it is not captured.

**On a real captured library.** RNA of the prostate cancer line VCaP was mixed with exome-captured DNA of the same line,
whose read pairs are known by their names. By its genes the RNA was captured too: 98.5 % of it is of protein-coding genes,
and `RN7SL1` and `RN7SK`, 5.5 % of K562's total RNA, hold 0.03 %. The mixture and a tenth of it, with their strands and
with the strands removed:

| read pairs | strands | of them DNA | counted as gDNA, 0.8.3 → 0.9.0 | as nascent RNA | `gdna_capture_weight` |
|---|---|---:|---:|---:|---:|
| 1,946,762 | with | 478,591 | 366,477 → 465,132 | 226,184 → 126,861 | 0.75 → 1.00 |
|  | without | 478,591 | 136,303 → 264,159 | 354,908 → 272,272 | 0.00 → 1.00 |
| 19,463,501 | with | 4,797,100 | 4,566,847 → 4,909,131 | 1,432,397 → 1,096,472 | 0.96 → 1.00 |
|  | without | 4,797,100 | 1,837,918 → 3,543,396 | 3,105,819 → 2,200,734 | 0.05 → 1.00 |

The gDNA that is not found is counted as RNA, most of it as nascent RNA. Without strands a captured library is unsupported
(below), and the run warns.

**Small panels.** Over 273 simulated captured libraries, nearly all of 2 million fragments and nearly all keeping
the strand of 87 % of their fragments or more, with panels of five genes to all of them and RNA of the other strand at
none to four times what K562 total RNA holds, the summed errors go, 0.8.3 → 0.9.0:

| panel | libraries | gene error | transcript error |
|---|---:|---:|---:|
| every exon tiled, 200 genes and more | 67 | 3,228,071 → 2,354,516 | 19,238,317 → 13,637,474 |
| every exon tiled, 5 to 50 genes | 119 | 5,187,267 → 4,183,113 | 34,875,895 → 18,857,599 |
| exons of both strands, 50 and 200 genes | 27 | 1,966,478 → 831,688 | 18,307,928 → 9,180,168 |
| one probe a gene | 60 | 6,824,485 → 5,781,933 | 57,190,195 → 47,657,789 |

Panels that cover their genes evenly are the hardest to recognise. RNA shows how it was captured by differences between
neighbouring junctions, and in such genes there are none but errors. A panel of a few genes has too few of them to be
certain. Of 119 drawn panels that cover 5 to 50 genes evenly 70 get a chance of capture above one half: none of 16 with
five genes, 19 of 42 with 20 genes, 51 of 61 with 50 genes. Gene error over all of them is 4,183,113 fragments, for
5,187,267 in 0.8.3. But it rises in 46 of them, together 1,360,698 → 1,978,253, most of all in one with 50 genes (42,002
→ 156,277, at a chance of 0.79). Of 16 libraries of 2 million fragments whose panel covers the exons of every gene all
get a chance above one half, 0.68 to 1.00. Gene error rises in 3 of the 16, most of all 13,089 → 22,040 at a chance of
0.77.

Real reads show where a panel becomes too small. The reads of SEQC2's captured RNA and DNA at 10 to 727 of the probed
genes of four chromosomes were kept, and everywhere else uncaptured reads of the same RNA and of K562's DNA took their
place, at the density that the captured libraries have off their probes or at a tenth of it, as with a tenfold higher
enrichment. The chance is that of capture, which should be 1:

| genes captured | the rest | RNA read pairs at them | elsewhere | chance, with strands | gene error, 0.8.3 → 0.9.0 | chance, without strands |
|---:|---|---:|---:|---:|---:|---:|
| 10 | full | 184,960 | 615,590 | 0.00 | 19,891 → 17,972 | 0.00 |
| 30 | full | 402,403 | 608,200 | 0.01 | 25,892 → 30,778 | 0.00 |
| 100 | full | 976,124 | 592,636 | 0.98 | 58,223 → 48,788 | 0.01 |
| 300 | full | 2,971,847 | 538,711 | 1.00 | 131,187 → 81,717 | 0.41 |
| 727 | full | 5,273,115 | 452,816 | 1.00 | 242,292 → 125,932 | 1.00 |
| 10 | a tenth | 184,960 | 61,683 | 1.00 | 5,235 → 5,555 | 0.00 |
| 30 | a tenth | 402,403 | 60,972 | 1.00 | 14,156 → 11,347 | 0.00 |
| 100 | a tenth | 976,124 | 59,445 | 1.00 | 47,378 → 25,898 | 0.01 |
| 300 | a tenth | 2,971,847 | 54,067 | 1.00 | 88,818 → 55,670 | 1.00 |
| 727 | a tenth | 5,273,115 | 45,517 | 1.00 | 179,418 → 107,150 | 1.00 |

With strands the capture of 100 genes and more is seen, and that of 10 where the rest is a tenth. Gene error is lower
than in 0.8.3 but for 30 genes where the rest is full, whose capture is missed, and 10 where it is a tenth (5,235 →
5,555). Without strands no panel of 100 genes or fewer is recognised, and none of these is warned about:
`unstranded_capture_warning` needs a chance above one half. The errors are counted against the same RNA read without
gDNA, where nothing shows the capture. That is a fair standard for genes and none for isoforms, whose lengths a capture
correction changes.

**Targeted genes that hold next to no RNA even after capture.** A panel may aim at genes that a sample hardly expresses.
gDNA shows its capture as well as any other's, but few spliced fragments are left to confirm it. In the same way as
above the 100 or 300 probed genes were captured that the uncaptured RNA shows least of, or all 727. Their RNA was
thinned to a tenth and a hundredth, and their gDNA left as it was. The strands are kept in 98 to 99.9 % of the
fragments:

| genes captured | the rest | RNA read pairs at them, of all | gDNA read pairs at them | chance of capture | counted as RNA at them, 0.8.3 → 0.9.0 |
|---:|---|---:|---:|---:|---:|
| 100 | full | 201 of 405,168 | 82,487 | 0.99 | 5,390 → 3,803 |
| 100 | full | 14 of 375,865 | 82,487 | 0.68 | 5,225 → 4,201 |
| 100 | a tenth | 200 of 69,149 | 82,487 | 1.00 | 3,379 → 1,046 |
| 100 | a tenth | 17 of 40,547 | 82,487 | 0.97 | 3,824 → 1,594 |
| 300 | full | 655 of 463,221 | 247,402 | 1.00 | 15,327 → 8,769 |
| 300 | full | 40 of 369,882 | 247,402 | 0.68 | 13,964 → 10,280 |
| 300 | a tenth | 657 of 138,851 | 247,402 | 1.00 | 3,391 → 2,759 |
| 300 | a tenth | 45 of 46,258 | 247,402 | 1.00 | 6,960 → 2,797 |
| 727 | full | 493,032 of 768,508 | 1,357,410 | 1.00 | 574,005 → 574,572 |
| 727 | full | 49,053 of 324,081 | 1,357,410 | 0.84 | 270,322 → 172,103 |
| 727 | a tenth | 493,394 of 521,091 | 1,357,410 | 1.00 | 517,814 → 512,320 |
| 727 | a tenth | 49,171 of 76,706 | 1,357,410 | 1.00 | 67,649 → 63,268 |

The strands show the capture in all twelve, at a chance of 0.68 to 1.00, because gDNA on both strands of a few
exons is enough. Of the gDNA that the probes pulled down 1 to 9 % is counted as RNA of the targeted genes, and that is
more than their own RNA where they hold little. It is least where little uncaptured material lies around them. In an
uncaptured library no probe pulls gDNA to a gene without RNA. So before you trust a small count at a targeted gene, look
at how much gDNA its locus holds (`count_gdna` in `loci.feather`).

**A library of which a part of the RNA was captured**, as when captured and uncaptured RNA are mixed, gets a correction
that grows with that part and is too strong in between. In two graded series of real reads RNA gets 0.52 and 0.57 of the
logarithm of gDNA's level where 40 % of it was captured, 0.69 in both at 60 % and 0.86 and 0.88 at 80 %. By the mixing
it has 0.32 and 0.31, 0.40 and 0.39, and 0.52 and 0.50 (`docs/EQUATIONS.md` §11). Read the isoforms of such a library
with care. In real mixtures with 44, 48 and 52 % captured RNA, each drawn eight times, no draw goes another way than the
others: RNA gets 0.5 to 0.8 of the logarithm of gDNA's level. In the median pair of draws the genes differ by 58,000 to
60,000 of 2 million fragments (67,000 to 81,000 in 0.8.3) and the transcripts by 481,000 to 488,000 (703,000 to
792,000). Capture is seen from some 15 % captured RNA on: the chance is 0.00 at a tenth in both series, 0.92 and 0.78 at
15 %, and 0.99 or more from a fifth on.

**Much RNA masks an exon's gDNA** ([issue #83](https://github.com/mkiyer/rigel/issues/83)). Under thousands of RNA
fragments a few dozen of gDNA cannot be seen, even with strands. Rigel then relies on the exon's edges and, across each
splice, on the edge at the other end. That leaves three errors:
- a captured exon with much RNA whose neighbours show no gDNA either reads `1`, and part of its RNA is given to other
  isoforms;
- a long, highly expressed exon of which a probe covers only a part, such as one with an untranslated tail that the panel
  leaves out, is read as captured from end to end, and its isoforms' lengths are then wrong;
- an exon without a probe between two that have one is often taken for captured, above all in a shallow library.

**A shallow captured library shows only part of its capture** ([issue #23](https://github.com/mkiyer/rigel/issues/23)).
What a library can show depends on how many gDNA fragments lie on a captured exon. Where most captured exons hold one or
none, chance gives the same pattern as weak capture, calibration assigns part of the gDNA on them to RNA, and the EM
partly follows it. Five simulated panels, downsampled to the depth of about 35 million read pairs over a whole
genome:

| gDNA | gDNA fragments | of them not found | gene error | transcript error |
|---|---:|---:|---:|---:|
| 1 % | 50,363 | 25,272 → −3,512 | 168,236 → 126,979 | 1,512,945 → 1,321,448 |
| 5 % | 250,975 | 5,982 → −6,647 | 92,124 → 81,726 | 894,731 → 823,332 |
| 50 % | 2,498,874 | −8,783 → −17,952 | 68,690 → 53,998 | 406,788 → 400,349 |

Only more sequencing, more gDNA, or the probes' own coordinates would help such a library, and Rigel does not take the
last.

**Uneven gDNA and copy-number variation** ([issue #132](https://github.com/mkiyer/rigel/issues/132)). A region's gDNA
density is the product of its copy number and its capture efficiency, and gDNA alone cannot separate the two. An
amplified segment of a captured library is read as more strongly captured than its surroundings, though by less than its
gDNA exceeds theirs, and part of that gDNA is assigned to RNA. In the SEQC2 mixtures above, whose DNA comes from a pool
of cell lines, the genes of one such segment of chromosome 17 are quantified worse than in 0.8.3 with strands
(21,711 → 29,643 fragments of error at 50 % DNA) and better without (186,151 → 72,266). Without capture, gDNA
that is uneven everywhere is allowed for, because the background's own spread is estimated from the library. On a tumour
library check `gdna_capture_weight` in `summary.json`.

The ribosomal repeat is such a segment in every library: a genome holds hundreds of copies of it and the reference a few,
so its gDNA looks captured. Where a capture correction is applied, the 28S and its precursor 45S can then hardly be
distinguished, and small changes move reads between them (15,000 of 95,000 in one SEQC2 mixture). Read the ribosomal genes
of a captured library as one group.

**Probes that hold a fragment only by a long overlap are modelled in part**
([issue #27](https://github.com/mkiyer/rigel/issues/27)). The EM distinguishes gDNA from RNA partly by fragment length. It
measures gDNA's lengths where nothing is captured, and allows for capture to favour long fragments, at most in proportion
to their length. A probe that needs a stretch of overlap before it holds a fragment at all favours them more. Some gDNA is
then called nascent RNA.

**The probes must bind where the annotation puts them** ([issue #3](https://github.com/mkiyer/rigel/issues/3)).
Capture is read per region of the annotation. A probe can also bind sequence the annotation does not separate: an
exact copy of its target in an intron, a paralog or intergenic space. That shifts the reading genome-wide. In a
simulated panel where every exact copy of a probe's target was captured as well as the target, the gDNA called RNA
rose 2.7-fold.

**RNA can be assigned to the wrong one of two genes that share captured exons.** Where two genes overlap on exons that
the panel holds, an error in how strongly those exons are read as captured looks like RNA of the other gene, and the EM
assigns some RNA to that gene. Read such genes as a group.

**RNA is taken to share gDNA's contrast between captured and uncaptured places**
([issue #46](https://github.com/mkiyer/rigel/issues/46)). How much it follows of the differences among captured places is
estimated from each library, at neighbouring junctions with the same transcripts. How much of the contrast itself, no
library can show from the inside, because two genes cannot be compared. In SEQC2, where one pool of RNA was sequenced with
the panel and without, RNA was enriched nearly as gDNA was, 182-fold where gDNA was 247-fold. A panel whose RNA uses up
its probes would differ more.

**An unstranded captured library is unsupported** ([issue #4](https://github.com/mkiyer/rigel/issues/4)). Without strand
information gDNA on the captured exons is distinguished from RNA only through the neighbouring regions, the fragment
counts and the splices that RNA would have left, so the split can be far off, in either direction. The simulated
captured library without strands, 10 million fragments:

| gDNA | alignments | `gdna_capture_weight` | gDNA pool | nascent pool | annotated pool | gene error, 0.8.3 → 0.9.0 | transcript error, 0.8.3 → 0.9.0 |
|---|---|---:|---:|---:|---:|---:|---:|
| 0 % | the simulator's | 0.72 | +34,124 | −94,300 | +60,176 | 294,739 → 278,211 | 873,827 → 835,652 |
|  | STAR's | 0.67 | +43,694 | −92,593 | +46,201 | 320,341 → 326,591 | 909,782 → 923,724 |
| 5 % | the simulator's | 1.00 | +47,210 | −79,662 | +32,452 | 153,423 → 141,919 | 952,859 → 497,339 |
|  | STAR's | 1.00 | +37,687 | −66,555 | +25,689 | 213,786 → 154,865 | 1,110,431 → 529,046 |
| 50 % | the simulator's | 1.00 | −159,630 | +80,649 | +78,980 | 270,670 → 202,473 | 540,676 → 449,915 |
|  | STAR's | 1.00 | −214,098 | +116,663 | +89,940 | 307,935 → 234,571 | 593,398 → 491,685 |
| 98 % | the simulator's | 1.00 | −211,604 | +168,265 | +43,339 | 130,579 → 67,787 | 158,043 → 95,914 |
|  | STAR's | 1.00 | −277,202 | +185,395 | +79,948 | 208,004 → 102,455 | 239,162 → 129,046 |

Capture is read there as far as the boundaries of the exons show it and RNA follows (above). In SEQC2's captured RNA
with captured DNA added and the strands removed, two mixtures at each level, Rigel finds 486,211 of 639,291 at 5 %,
838,744 of 1,348,839 at 10 % and 1,660,946 of 3,033,828 at 20 %.

There is a step where the strands end. They are not read at all where a rate of 50 % lies within one standard deviation
of the library's own. SEQC2's captured RNA with 18 % captured DNA, its strands weakened to 50.0 % and to 50.3 %, differs
by 26,296 of 3.6 million gene fragments between the two, where 0.8.3 differs by 10,840 (the copies of the ribosomal
repeat counted as one gene). Just above the step such weak strands still sway the result: from 50.3 to 51.5 % another
89,583 move, and 38,584 in 0.8.3.

Partial strand information reduces the error in part. The same captured libraries, aligned with STAR, with more and more
of their strands scrambled (absolute error in fragments of 10 million, 0.8.3 → 0.9.0):

| gDNA | strands kept | gDNA error | gene error | transcript error |
|---|---:|---:|---:|---:|
| 5 % | 99 % | 8,249 → 13,546 | 106,297 → 66,169 | 615,686 → 443,418 |
|  | 90 % | 8,567 → 14,504 | 126,607 → 100,554 | 688,142 → 482,000 |
|  | 75 % | 15,274 → 22,567 | 142,439 → 100,126 | 764,357 → 474,837 |
|  | 65 % | 15,402 → 30,322 | 144,278 → 130,826 | 823,860 → 513,625 |
|  | 55 % | 70,352 → 47,828 | 218,444 → 154,692 | 1,010,118 → 544,237 |
|  | 50 % | 154,605 → 37,687 | 213,786 → 154,865 | 1,110,431 → 529,046 |
| 50 % | 99 % | 6,087 → 8,474 | 80,119 → 64,372 | 280,211 → 226,082 |
|  | 90 % | 10,002 → 4,803 | 90,946 → 72,683 | 311,545 → 239,962 |
|  | 75 % | 16,636 → 5,131 | 109,539 → 95,190 | 314,685 → 268,220 |
|  | 65 % | 38,512 → 27,704 | 131,918 → 120,508 | 414,647 → 331,991 |
|  | 55 % | 129,708 → 105,073 | 172,171 → 165,109 | 504,504 → 395,886 |
|  | 50 % | 639,567 → 214,098 | 307,935 → 234,571 | 593,398 → 491,685 |

Rigel warns, and sets `unstranded_capture_warning` in `summary.json`, where the chance that the library was captured
(`capture_response.chance`), times the part of its information that a fragment's strand loses in this library, is above
one half. So a library that is captured for certain is warned about where fewer than about 85 % of its fragments keep
their strand. The warning changes no number and does not correct the estimates. It can miss a captured library, above
all one with a small panel or with next to no gDNA, and it misses one of a genome in which few genes have an intron,
such as yeast or a bacterium, for nothing shows the capture there. A captured library that keeps 85 to 95 % of its
strands can lose gDNA without a warning: of the 478,591 DNA pairs in the tenth of VCaP above 465,132 are found as
sequenced, 448,163 with the strand kept in 95 % of the pairs and 426,580 in 90 %. An uncaptured library is seldom warned
about: 2 of 129 simulated ones without strands, or with weak ones, are, no library of yeast or bacteria is, nor any of
20 public libraries of fly, worm, mouse, *Arabidopsis* and fission yeast, read without strands.

Of real captured RNA with captured DNA of the same samples, the strands removed, Rigel finds (0.8.3 → 0.9.0):

| SEQC2 pair, DNA added | DNA pairs in the library | counted as gDNA | as annotated RNA | `gdna_capture_weight` |
|---|---|---:|---:|---:|
| pair 1, 2 % | 117,301 | 51,175 → 170,795 | 5,340,070 → 5,175,913 | 1.00 |
| pair 1, 5 % | 302,922 | 106,737 → 247,136 | 5,382,462 → 5,135,992 | 1.00 |
| pair 1, 10 % | 638,755 | 213,867 → 416,007 | 5,459,316 → 5,139,602 | 1.00 |
| pair 1, 20 % | 1,435,636 | 479,634 → 813,637 | 5,630,798 → 5,200,781 | 1.00 |
| pair 2, 2 % | 130,585 | 48,711 → 150,974 | 5,366,240 → 5,194,034 | 1.00 |
| pair 2, 5 % | 336,369 | 102,022 → 239,074 | 5,417,896 → 5,135,413 | 1.00 |
| pair 2, 10 % | 710,084 | 197,408 → 422,737 | 5,491,094 → 5,149,382 | 1.00 |
| pair 2, 20 % | 1,598,192 | 399,460 → 847,309 | 5,562,844 → 5,197,291 | 1.00 |

Use a stranded protocol for captured libraries.

**A captured library that is nearly all DNA** does not show its strandedness when it holds only a few spliced reads. Its
strands then count for less than they are worth, or for nothing (`strand_specificity` in the FAQ), and it belongs here.
Regard the DNA share of such a library as unknown.

---

## FAQ

**Why does PyPI use `rigel-rnaseq`?**
The name `rigel` is taken on PyPI. The CLI, import, GitHub repo, and Bioconda
package are all `rigel`.

**What sort order does the BAM need?**
Name-sorted or collated — not coordinate-sorted.
Use `samtools sort -n -o out.bam in.bam` or `samtools collate`, STAR's unsorted `Aligned.out.bam` included.

**What is the difference between annotated transcripts and nascent RNA?**
An annotated transcript's `count` is the RNA assigned to that reference transcript, spliced fragments
and unspliced ones alike; a single-exon transcript's RNA is annotated too, since it does not splice.
Nascent RNA is the RNA assigned to the synthetic spans Rigel adds over the extent of multi-exon
transcripts: RNA that has not spliced, introns included. Total RNA-seq libraries carry both. Use the
annotated counts (`quant`, `gene_quant`) for standard differential expression, and nascent RNA
(`nascent_quant`, or `count_nascent` per transcript) for transcription dynamics, read per gene or per
family of overlapping spans (see Overlapping spans under `nascent_quant`).

**Why is `count_nascent` shared?**
One synthetic span models every multi-exon transcript whose start and end sites each lie within
`--end-tolerance` of another's. `nascent_quant` holds its count once; `quant.feather`'s `count_nascent` repeats it on
every transcript the span models, so never sum it over isoforms. Counts are fractional only under
`--assignment-mode fractional`.

**Why is `strand_specificity` near 0.5?** Rigel trains the strand model from annotated spliced fragments only. The reads
of one junction are alike, and some are copies of one molecule, so each junction counts by what its reads are worth. A
junction that is like none of the others, as where the aligner wrote genomic DNA as spliced or the annotation has the
wrong strand, hardly counts. Whether the library keeps strands at all is part of what the reads must show. With few of
them, as in nearly pure DNA, `strand_specificity` stays between 0.5 and what they read, and its error is wide. One
spliced read gives 0.56, three that agree 0.67 and ten 0.91, each at a junction of its own. Ten at one junction give
0.68, for they may be copies. The fit's numerical settings are `rigel.config.CONSTANTS.junction_fit`, each documented
there; they are not exposed on the CLI.

**How does calibration use strand information?** The per-strand counts are calibration's own composition signal: gDNA is
unstranded, RNA is not, so the balance of a region's counts between the strands shows how much of its unspliced mass is
gDNA, and the count sets how precise that reading is, up to how far the strand rate of one place may differ from the
library's (`summary.json`'s `strand_model.strand_overdispersion`). In an unstranded library, or where a region holds few
fragments, the balance is uninformative, and the composition is then set by the neighbouring regions and the
library-wide gDNA-density prior. There is no strand-mode setting. The strands count for what the junctions show they are
worth, down to one limit. Where a rate of 50 % lies within one standard deviation of the library's own, counting its
error and how far places differ, calibration does not read them; the EM still does. In a library that was not captured
this moves next to nothing, and in a captured one much (see *An unstranded captured library*).

**Do I need the alignable Zarr store?** For real genomes it is recommended — it provides the unobservable genome (its
zero-mappability set; partial mappability is not read). For synthetic genomes or stranded-only benchmarks, pass
`--no-mappability` at index time, and the unobservable genome is the reference's N runs.

**How much memory does Rigel use?** The scanned fragments are held for quantification in a buffer of 2 GiB by default
(`--scan-buffer-size`). Incoming chunks that exceed the remaining space spill to disk under `--tmpdir`. Scoring reads
chunks in arrival order, releasing the earliest resident chunks as its candidate arrays grow. The default holds about 11
million alignments. A library of 10 million uniquely aligned read pairs fits, and a deeper one spills: K562 total RNA at
81 million read pairs (197 million alignments) writes about 38 GB to `--tmpdir`. The option bounds that buffer only.
Beside it each scan worker holds up to three chunks of `--scan-fragments-per-chunk` fragments (one it is filling, two
finished in the scanner's queue), and the spill writer up to two until they are written; the index, the fragments the
second pass holds, calibration and the EM take their own memory. Measured on an ENCODE K562 total RNA library at 8
threads, a whole `rigel quant` run at 2 million read pairs takes 2 minutes and peaks at 5.8 GiB. At 81 million it takes
18.7 minutes and peaks at 19.6 GiB on an index without the ribosomal genes, and at about 24 GiB with them. In a library
without strands the fit of the strand rate takes 43 seconds at 200,000 junctions, on one thread.

**Can I run Rigel on a cluster?**
Yes. Each `rigel quant` is independent. Parallelise at the sample level via
your scheduler; use `--threads` for intra-job parallelism.

**When should I use `--annotated-bam`?**
For read-level inspection, debugging, or assignment validation. It requires a
second BAM pass and adds runtime overhead.

**Does Rigel support single-end reads?**
No: `rigel quant` requires paired-end alignments and stops at the first unpaired record.

**How are whole counts made, and why no per-fragment cutoff?**
In `sample` mode every fragment goes to exactly one transcript (or to gDNA), and the counts come
first. Each EM locus rounds its transcripts' fractional counts (the expected number of fragments
each one produced) so that they still sum to the locus's fragments; a transcript whose expected
count is under about half a fragment gets none. Then each fragment is drawn from its own posterior,
favouring the transcripts still short of their count, and a fragment left with every candidate full
is moved along a short chain of swaps onto the counts. Where an assignment can reach the rounded
counts, they are the result whatever the seed, which decides only which fragment goes where. Where
none can, every count still ends within one of its fractional count, and which of them is rounded up
and which down can depend on the seed. `--annotated-bam` records the choice read by read. There is
deliberately no cutoff on one fragment's posterior: a minor isoform can hold 0.5 % of every fragment
it shares and still have produced dozens of them, and only its total shows that it is real.

**Can a transcript's EM component fall to zero and never recover?**

Yes. Under the default evidence-based prior, RNA at the floor receives no responsibility where a component above the
floor explains the read, and no share of the prior. The floor is `1e-300` for VBEM and zero for MAP-EM. A transcript can
still have evidence of its own, for example a uniquely explained read. The two plain EM updates determine which
components stay above the floor. SQUAREM preserves that support when it extrapolates: a component above the floor that
the jump would remove is held at half of what the plain updates left it. With weak evidence the VBEM split can still
depend on its coverage-weighted starting point.
