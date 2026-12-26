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

- Genome FASTA with `.fai` index (`samtools faidx genome.fa`)
- Gene annotation GTF (GENCODE format recommended; `exon` records required)
- The genes of ribosomal RNA in it. Most annotations, GENCODE among them, lack them, and `rigel index` then refuses.
  `rigel rrna` adds them ([rigel rrna](#rigel-rrna))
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
  pseudoautosomal gene annotated on X and Y under one id, or a gene repeated on an alternate contig or a patch),
  since the annotation does not say which copy is the gene's own. `--gtf-parse-mode warn-skip` keeps the copy on the
  longest reference, the earlier in the FASTA among equals, and its warning names each gene, the reference kept and
  those dropped. A dropped copy's transcripts are not in the index: where nothing else is annotated, an unspliced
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
  if one annotated transcript overlapping both mates holds every junction it observes. Rigel does not assemble
  transcripts: an alignment with a junction no transcript has, or with junctions no one transcript joins, is neither RNA
  it can place nor gDNA. An alignment that fails is dropped; a read pair left with none is withheld, counted in
  `summary.json` and written to the annotated BAM as unresolved. If both mates have locations but no pair shares a
  reference on opposite strands, Rigel records one rejection across all combinations. Off-index takes precedence,
  followed by chimeric, same strand on a shared reference, then different references
- **Name-sorted or collated** — a BAM whose header says `SO:coordinate` is refused, since its mates are not
  adjacent. One sorted by coordinate whose header does not say so, or one whose mates were removed record by record,
  shows as read pairs lacking a mate their records call mapped (FLAG 0x8 unset): `rigel quant` warns with their
  count, and reads each such pair without its mate. STAR's unsorted output is grouped by read name with one
  exception: a multimapping read pair that STAR writes as chimeric within the BAM (`--chimOutType WithinBAM` with
  `--chimMultimapNmax`) can have its alignments written far apart, and Rigel then reads it as two read pairs. It is
  rare (one read pair in the 160 million of our simulated benchmark), but collate STAR's output first (`samtools collate`)
- **PCR duplicates marked** — Rigel does not look for duplicates. It skips the reads that carry the duplicate flag
  (`--no-keep-duplicates`, the default), so mark them first, for example with `samtools markdup`, then collate. Copies of
  one molecule left in are counted as separate ones, by every estimate and by the capture reading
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
- **Multimappers from the alignments present** — a read pair's multiplicity is its usable alignments, whatever its `NH`
  says, and `NH` is read only to find a truncated output: a read pair whose largest `NH` exceeds the records reported for
  a mate was truncated by the aligner, or written in two places in an output that is not collated (counted, and warned of:
  STAR reports every alignment with `--outSAMmultNmax -1`). The capture reading relies on it, since it counts only
  fragments that fit one place
- **An `NM` tag on every record**, its edit distance (STAR writes it with `--outSAMattributes NH HI AS nM NM`). A
  multimapper's alignments are told apart by their sequence: each mismatch and each soft-clipped base priced at the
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
`rigel index` looks for the copies too, and refuses an annotation without a gene for the 18S or the 28S of one.

**If your annotation has the genes already,** you need not run it. `rigel index` finds them and goes on. If you run it all
the same, it says that every gene is there and writes the annotation unchanged. If it has only some, it gets the others,
and those it has stay as they are.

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

**Keep the gene on the opposite strand** for libraries of total RNA. In K562 total RNA 73 % of the ribosomal RNA is read
from that strand. Without the gene it is counted as genomic DNA, and takes ribosomal RNA of the genes' own strand with it.
An index without it is built, and it and every run on it say so.

**Other species.** The copies are found in any animal, plant or fungus, by four short sequences of the 18S and 28S that
are the same in all species compared. How far a copy reaches is read by lining it up with a whole unit, and Rigel carries
those of human and mouse. In other vertebrates only the spacers at both ends then stay without a gene. In insects, worms,
fungi and plants one gene runs from the 18S to the 28S, up to 300 bases short of either end, the 28S's own gene holds
about a third of it, and the 5.8S has none of its own. The command says when no copy lines up from end to end. For whole
genes give it the species' own unit with `--units`: a FASTA of the sense strand, from the start of the precursor to its
end, whose header says where the RNAs lie, counted from 1:

```
>yeast 18S=701-2500 5.8S=2862-3019 25S=3252-6647
```

GenBank's `701..2500` is read too, and 25S and 26S are read as 28S. Run it on the original annotation, not on the first
result.

**Genomes that hold only pieces of the repeat,** such as mouse GRCm39, give most ribosomal RNA no place to align to. Add
the species' unit to the genome FASTA as one more sequence before aligning (GenBank KY962518.1 bases 1 to 13,332 for
human, BK000964.3 bases 1 to 13,403 for mouse), and give the aligner, `rigel rrna` and `rigel index` that same FASTA.

**What it does not do.** It does not look for 5S, mitochondrial, chloroplast or bacterial ribosomal genes. A copy cut off
before the first of the four sequences is not found (1 of 225 in CHM13).

### rigel index

Builds the reference index from a genome FASTA and GTF. Run once per
genome/annotation combination; the index is shared across all samples.

```bash
rigel index --fasta genome.fa --gtf annotation.gtf --alignable-zarr alignable_output/ -o index/
```

| Flag | Default | Description |
|------|---------|-------------|
| `--fasta` | required (CLI or `--config`) | Genome FASTA (must have a `.fai` index) |
| `--gtf` | required (CLI or `--config`) | Annotation GTF (GENCODE recommended; `exon` records required) |
| `-o`, `--output-dir` | required (CLI or `--config`) | Output directory for index files |
| `--alignable-zarr PATH` | — | Alignable output directory or packaged store built for the same genome and aligner. The mask covers bases where no spanning pair was placed back at the longest read length (see Mappability below). Required unless `--no-mappability` is set. Rigel checks the store before writing. An unreadable or incomplete store, a reference length mismatch, or no overlap with FASTA reference names stops the build and leaves an existing index in place. |
| `--mappability` / `--no-mappability` | on | `--no-mappability` opts out of the alignable store explicitly (synthetic genomes, stranded-only benchmarks); the unobservable genome is then the FASTA's N runs. Mutually exclusive with `--alignable-zarr`. `--mappability` overrides `no_mappability: true` in `--config`. |
| `--end-tolerance N` | `20` | Multi-exon transcripts whose start and end sites each lie within N bp of another's share one synthetic span, the nascent RNA they model, transitively; no span is made equal to a single-exon transcript within N bp of it (a single-exon transcript is its own nascent RNA) |
| `--config FILE` | — | YAML config: the same keys as these flags, with underscores, at the top level or in an `index:` block. The two switches are `no_tsv` and `no_mappability`. CLI flags override it. See [YAML configuration](#yaml-configuration). |
| `--collapse-duplicate-transcripts` / `--no-collapse-duplicate-transcripts` | off | Collapse transcripts sharing identical exon coordinates (keeps the lexicographically-smallest ID; `transcript_aliases` maps each collapsed ID to the one kept). Default: fail with a report. Useful for GENCODE, which has a few byte-identical annotations. |
| `--allow-missing-rrna` | off | Build even if the annotation has no gene for the ribosomal RNA of a copy of the repeat in the genome. That RNA is then counted as gDNA and as nascent RNA, so use this only for libraries without ribosomal RNA. Every run on such an index warns. Default: refuse after about 90 seconds on a human genome, naming the copies and the command that adds the genes ([rigel rrna](#rigel-rrna)). |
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
| `--keep-duplicates` / `--no-keep-duplicates` | off | Keep reads marked PCR/optical duplicates |
| `--sj-strand-tag TAG [...]` | `auto` | Splice-junction strand tag. `auto` reads `XS` and `ts` on every spliced record, and a record whose two tags disagree reads as ambiguous. Only `auto` uses unanimous annotation for untagged fragments. Name `XS` (HISAT2, or STAR with `--outSAMstrandField intronMotif`) or `ts` (minimap2) to read only that tag, both to take the first present on each record (`XS ts`, either order), or `none` to read no tag (the library is then quantified as unstranded). Any other value is refused. |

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
| `--sweep-block-slots N` | `1000` | Calibration's working set: the chain is solved one locus block at a time, the pieces between intergenic regions merged up to this many slots per block. Performance only — the answer is the same for every value; smaller blocks use less memory per sweep. |
| `--intron-departure-prior E` | `0.01` | The intron abundance model's departure prior, strictly between 0 and 1: the probability that a region's gDNA is not at the intergenic background. It caps how far the background can argue against an intron's own strand evidence. An unstranded library uses `E` as it is, and there raising it toward 1 turns the model off. A stranded library measures its introns' own value, with `E` only as the prior's centre, so there it hardly moves an answer. The same probability is the chance that an intron away from every exon is captured, and decides how far a library's gene edges must depart before it is warned about unstranded capture. |
| `--overhang-alpha A` | `0.1` | Per-base overhang penalty in `[0,1]` for a read's bases that no exon of the transcript reads: past its ends, past the exon across a junction, or in an intron the read spans or lies inside. `0` = hard gate, `1` = no penalty. A read that runs into an intron from an exon is priced at the library's own mismatch rate instead, as far as the exon across reaches: each base that exon does not share costs the transcript one mismatch. A library with no mismatch rate (no record carries `NM`, or its `NM` per base is at or past 3/4) prices each such base at this penalty, its gate included. |
| `--pruning-min-posterior P` | `1e-4` | Drops a candidate whose likelihood is below this fraction of the best candidate's at the same alignment, in [0, 1). It is a likelihood ratio, not a posterior, and a limit on time and memory, not a part of the model. A multimapper's alignments are pruned each on its own, so every one stays in the EM. Lower keeps more candidates; `0` keeps all but the hopeless, and takes up to nearly half as long again. |
| `--intron-overhang-tolerance K` | `3` | Intron-overhang tolerance (bp) at annotated introns: how many bases an aligned read end may lie inside an intron, at the edge of a gap the reads did not sequence or at a fragment's outer end, as when an aligner runs a read a base or two across a splice site. An annotated intron in an unsequenced gap may overlap up to K aligned bases at either end and still count as lying in the gap, and a transcript is contradicted only by an intron holding more than K aligned bases, unless they are a read's run into it from an exon within the junction's microhomology (the bases the exon across shares with the intron, as far as that exon reaches); such a run also lets an intron at a gap's edge count as lying in the gap. Along a witness transcript it decides whether two mates are one molecule; it also shapes the candidates' lengths and the gap hypotheses calibration arbitrates, so it changes calibration's tally. Junctions are matched exactly. |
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
answer (the gDNA bulk density and the saturated level over it), a genome-wide gDNA-density track, and a searchable
gene-expression table, in one offline file.

Without the `[report]` extra (see Installation) the report still builds, with every chart
omitted.

---

## Mappability

Real genomes have regions where reads cannot map uniquely. Rigel can ingest a Zarr store built
by the companion `alignable` tool (not yet on PyPI or Bioconda: install it from a checkout with
`pip install -e /path/to/alignable`) for the *same*
genome and aligner, at index time via `--alignable-zarr`. With Alignable 0.4.1, pass the
**output directory** containing `mappability.zarr/` and its metadata, or the packaged
`.zarr.zip` file. Passing the inner `mappability.zarr/` directory makes the reader look
for another copy inside it. Match the aligner index, parameters, read lengths and fragment
length distribution to the libraries being quantified. From the store the index
records the **unobservable genome**. At the longest read length it masks every base where no
spanning pair in the store was placed back. A pair anchored on known sequence can span a short N gap.
Those bases can remain observable, while some known bases in repeats can be masked. Wherever
Rigel divides a count by the number of
places a fragment could have come from — gDNA's opportunity and every transcript's effective length
— it counts only the places that avoid these bases; read over them, an N-filled region looks like an
empty one and drags the library's gDNA estimate down. `summary.json`'s `observable_genome` block
reports the mask each run read. A reference the store does not hold falls back to its N runs, with a
warning. Partial mappability (bases an aligner places only some of the time) is not read.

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

`summary.json` marks a complete run. A run first removes the previous run's
`summary.json`, then every product and export the previous run left, writes each
file whole (to a hidden temporary name, then moved into place), and writes
`summary.json` last. A directory without it holds no complete run, which `rigel
report` and `rigel export` refuse; nothing of an earlier run survives beside a later
one's. `--annotated-bam` may not name any file the run reads or writes (the input
BAM, an index file, or one of these products), directly or through a link.

`rigel quant` writes:

| File | Contents |
|------|----------|
| `quant.feather` | Per-transcript abundance: one row per annotated transcript, single-exon included |
| `gene_quant.feather` | Per-gene abundance, summed over each gene's annotated transcripts |
| `nascent_quant.feather` | Nascent RNA: one row per synthetic span Rigel adds to model a multi-exon transcript's unspliced RNA |
| `loci.feather` | Per-locus EM summary |
| `summary.json` | Run-level QC manifest + calibration scalars (`schema_version` 12) |
| `fragment_lengths.feather` | Raw fragment-length histograms, tidy `(category, length, count)` |
| `calibration_track.feather` | Per-region gDNA solution: `(ref, start, end, count_gdna, count_rna, gdna_density, fraction_gdna, unannotated_excess)` |
| `calibration_track.bedgraph` | Per-region gDNA density as a genome-browser track (IGV / UCSC) |
| `locus_stats.feather` | Per-locus EM convergence profiling — only with `--emit-locus-stats` |
| `config.yaml` | Resolved run configuration (reproducibility) |

Build the HTML
report from all of the above with `rigel report`.
A `config.yaml` is always written, recording all resolved parameters and I/O
paths; rerun the exact analysis with `rigel quant --config results/config.yaml`
on the rigel version that wrote it (its header names the version). Another
version refuses a key it does not have, naming the version that wrote the file:
every 0.7.1 `config.yaml` carries five keys removed in 0.8.0 (`assignment_min_posterior`,
`gdna_em_llr_bias`, `gdna_prior_mixture_bridge`, `mismatch_alpha`, `sweep_n_grid_single_strand`) and one
renamed (`splicing_anchor_tolerance`, now `intron_overhang_tolerance`).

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
| `em_effective_length` | The yield the EM reads: `effective_length` scaled by the capture efficiency of every stretch the transcript's fragments land on (its exon pieces, the boundaries between them and its splice junctions), each read from the genomic DNA captured there or, for a junction, beside it; a fragment that runs out of an exon across a junction reads that junction's own level, up to `junction_capture_cap`, where it is the higher. Efficiencies are published relative to the library's uncaptured gDNA baseline (`1.0`), so `em_effective_length` equals `effective_length` off the probes and in a library without capture, and rises above it where capture enriched the transcript — to about `gdna_capture_saturation` times for a fully captured one, a junction's own level being capped at `junction_capture_cap`. `count / em_effective_length` is the capture-corrected abundance, and a zero-count transcript's abundance is below about `3 / em_effective_length` |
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
| `nascent_id` | Span ID: `RIGEL_NASCENT_`, then the span's reference, strand, start and end |
| `effective_length` | Effective length after fragment-length correction (the length TPM divides by) |
| `em_effective_length` | The effective length the EM reads (capture-aware) |
| `locus_id` | Locus containing this span |
| `count` | The span's own fragment count: its nascent RNA |
| `n_annotated` | Number of annotated transcripts the span models |
| `count_annotated` | Sum of those transcripts' fragment counts |
| `tpm_total_rna` | TPM over all RNA, annotated transcripts and nascent spans together; comparable to `tpm_total_rna` in `quant.feather` |

A span's coordinates are its row in the index's `transcripts` table; spans are gene-neutral, so they carry
no gene.

**Overlapping spans.** Rigel makes one span per merged extent, so a gene with several isoform clusters
carries several overlapping same-strand spans. The EM cannot tell overlapping spans apart, so how their
nascent RNA splits among them is arbitrary: read nascent RNA per gene, or per family of overlapping spans,
never per span. `quant.feather`'s `nascent_id` and `count_nascent` point each transcript at its own span,
so a transcript's `count_nascent` can read near 0 while an overlapping span holds the family's fragments.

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
totals fixed. They have no confidence level and make no claim that all assignments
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
the length models scoring and calibration use; the five pools are the observed
histograms they are built from.

### summary.json

Run-level QC manifest. It is a small, human-readable index — the bulky raw
fragment-length histograms live in the `fragment_lengths.feather` companion
(see above), not in the JSON. `schema_version` (integer) identifies the layout;
the current version is **12**. Top-level keys:

| Key | Contents |
|-----|----------|
| `schema_version` | Manifest schema version (currently `12`) |
| `iteration_limit_loci` | Number of loci with an `iteration_limit` stop. A tolerance stop on the last iteration does not count. |
| `unstranded_capture_warning` | True in a library that keeps the strand of fewer than 85 % of its fragments, where the genes' outer edges show capture or the capture reader lays at least half of the RNA on the exons to capture. The split between gDNA and RNA can be far off in either direction. Optional in schema 12, added in 0.9.0. |
| `rigel_version`, `timestamp` | Version and run time |
| `command` | Subcommand, resolved arguments (the BAM, index and output paths absolute), config-file path |
| `configuration` | All resolved pipeline parameters |
| `observable_genome` | The observable genome the run read: what the index's unobservable mask is and where it came from, and the bases a fragment can and cannot be observed on, over the genome and per reference (see below) |
| `alignment_stats` | The alignment records: `total_reads`; `mapped_reads`, `unmapped_reads`, `secondary_reads`, `supplementary_reads`, `duplicate_reads`, `qc_fail_reads`, each the records carrying its flag; and `proper_pairs`, the primary records flagged as a proper pair. A `records` sub-block gives each record one status, summing to `total_reads`: `filtered` (unmapped, QC-failed, or a duplicate when duplicates are skipped), `used` (an alignment of a read pair's placement), `unused` (in a placed read pair but in none of its usable alignments: one the pair rule rejected, one that pairs with nothing, a supplementary record) and `unplaced` (in a read pair withheld or excluded by `--no-include-multimap`). An `sj_strand_tag` sub-block counts the spliced records the scan read (secondary and supplementary included) by what their junction-strand tags gave: `tagged` (a strand), `untagged` (none) and `conflicting` (XS and ts disagree, read as ambiguous), with `invalid` the tag values that were neither `+` nor `-`, each read as absent. `nm_tag` and `nh_tag` count the records without the tag (`missing`) and with it held as anything but an integer (`invalid`), each read as absent (`NM` unknown: 0 in a multimapper's price and left out of the mismatch rate; `NH` 1); `nm_tag.conflicting` counts the alignments whose records disagree on `NM`, each read with the largest |
| `read_pairs` | One outcome per read pair (a read name's records), summing to `total`, decided in this order: `excluded` (every record filtered, as a pair whose mates are both unmapped is); `withheld`, with no usable alignment, by reason: `off_index` when one of its alignments lies on a reference the index does not hold, else `chimeric` when one of its alignments has a mate aligned in pieces, else `unannotated_splice` when one of its alignments is a molecule whose junctions no one annotated transcript holds, else `unpaired`, which `unpaired_by_reason` splits by the furthest check of the pair rule any of its alignments reached (`missing_mate`, `reference`, `strand`, `outward`, `length`, `oversized`); `excluded_by_option` (`--no-include-multimap`: more than one usable alignment); and `placed`, `unique` (one usable alignment) or `multimapping` (more). The report's read-fate bar shows every read pair by outcome |
| `fragment_stats` | The fragments (the placed read pairs): `total`, `genic` and `intergenic` counts; `with_annotated_sj` (the annotated SJ count); a `splice` sub-block with the splice-type breakdown, one count per fragment, a multimapper as one representative hit, preferring one with a candidate, then ascending index reference, start, end, splice class and strand ambiguity (`unspliced`, `spliced_annotated`, `spliced_implicit`; a spliced fragment's junctions are always annotated, and `spliced_annotated` equals `with_annotated_sj`); `hits_rejected`, the pairings of an R1 alignment with an R2 alignment tried and dropped, by reason (`missing_mate`, `reference`, `strand`, `outward`, `length`: the two mates are not one molecule; `oversized` for a hit that exceeds the short-read limits; `contradictory`, `novel_junction`, `unsupported`: no one annotated transcript overlapping both mates holds the junctions it observes; `off_index`: both mates on one reference the index does not hold; `chimeric`: a mate aligned in pieces); `nh_above_reported`, the read pairs whose largest `NH` exceeds the records reported for a mate (a truncated output, whose multiplicity is read from the alignments present); and `mismatch_rate`, the library's mismatch rate read on its unique unspliced alignments (`rate`, `null` with none; `mismatches`, their summed `NM`; `bases`, the read bases aligned by their records that carry `NM`), at which a multimapper's alignments are priced against each other and a read's run into an intron against the transcript that splices it out |
| `strand_model` | `read1_sense` (read 1 on the RNA's own strand: an R1-sense protocol, else R1-antisense), `strand_specificity`, `p_r1_sense`, `n_training_fragments`, the per-junction strand table's QC (`sj`: `n_sj`, `n_observations` and the junctions' depth, `depth_median`, `depth_p90`, `depth_p99`, `depth_max`), `posterior_variance`, `ci_95`; the junction fit behind κ — `kappa` (the spliced reads' sense fraction, `pooled` over every junction and `genuine` over the junctions the three-class fit credits to RNA), `junction_classes` (each class's share — `genuine`, `artifact`, `reversed` — `by_junction` and `by_fragment`; shallow splice artifacts are most of the junctions and few of the fragments; `null` where no class is told apart: a dead or weak strand channel, or one read at every junction. `genuine` is then the rate of all junctions together, or 0.5 where the channel is dead), `strand_live` (whether the protocol preserves strand, the decision calibration's strand channel reads) , `strand_overdispersion` (0, `binomial`: the solver's own strand term) and `strand_scatter` (the standard deviation of one junction's own sense fraction about κ: 0 where the junctions show none, `null` where the channel is dead or no junction is read twice; in a weakly stranded library that of all junctions, splice artifacts among them; the capture reader allows for it); and a `diagnostics` sub-block comparing the all-exonic model (`exonic_all_specificity`, `exonic_all_p_r1_sense`, `exonic_all_n_fragments`) to the spliced-only model (`contamination_gap` — a positive value flags unstranded gDNA contamination) |
| `calibration` | Library-scalar calibration outputs (see below) |
| `unannotated` | The places with no annotated gene that hold more fragments than the gDNA background explains (see below). Optional in schema 12, added in 0.9.0. |
| `gdna_em_effective_length` | Summary of the loci table's column of that name: its `min`, `median`, `p95`, `max` |
| `fragment_length` | Per-category FL **summary statistics only** (`n_observations`, `mean`, `std`, `median`, `mode`, `max_size`, `overflow_count`, `overflow_fraction`) for `global`, `gdna`, `rna` and the five pools. The raw per-bin histograms are in `fragment_lengths.feather` |
| `length_tables` | The EM's two fragment-length tables and the decision behind them (see below) |
| `quantification` | `n_transcripts` (the annotated transcripts) and `n_nascent` (the nascent spans), `n_genes`, `n_loci`, assignment counts (`n_unambig_assigned`, `n_em_assigned`, and `n_gated_out`: the fragments a hard scoring gate dropped, which no pool holds — `--overhang-alpha 0`, or, in a library with no mismatch, a read's run into an intron whose next exon disagrees with it), and three pools, each a `count_*` beside its `fraction_*` of the three together: `count_annotated` (the annotated transcripts), `count_nascent` (the nascent spans) and `count_gdna` (gDNA: the EM's genic gDNA plus the intergenic gDNA, which reaches no locus and is unspliced, since a spliced alignment is used only when a transcript holds its junctions: the fragments that reach no transcript, and the EM's share of the multimappers at their intergenic alignments), so `fraction_annotated + fraction_nascent + fraction_gdna = 1`. `count_gdna_em` and `fraction_gdna_em` are the EM's genic gDNA alone, and `count_intergenic` and `fraction_intergenic` the intergenic gDNA, so `count_gdna = count_gdna_em + count_intergenic`; `fragment_stats.intergenic` counts the fragments that reach no transcript, so the multimappers' share is `count_intergenic − fragment_stats.intergenic`. The report's four pools are `count_annotated`, `count_nascent`, `count_gdna_em` and `count_intergenic` |

The **`calibration`** block holds exactly the library-wide calibration
scalars:

```jsonc
{
  "calibration": {
    "gdna_density_global":        <float>,       // library-average gDNA density, per observable base of effective length (QC scalar)
    "gdna_bulk_density":          <float|null>,  // physical intergenic gDNA density (K_ig + 0.5) / E_ig in fragments/bp; null without intergenic gDNA
    "gdna_capture_weight":        <float>,       // 1 where the capture readings stand, 0 where no capture is read
    "gdna_capture_saturation":    <float>,       // saturated gDNA enrichment over the uncaptured baseline (>= 1; 1 when flat)
    "junction_capture_cap":       <float>,       // the cap on a splice junction's capture over the uncaptured baseline; >= saturation
    "fraction_rna_sense":         <float>,       // sense fraction used by calibration, 0.5 when unstranded
    "n_regions":                  <int>,         // number of calibration regions
    "n_boundaries":               <int>,         // number of contiguous boundaries between adjacent regions
    "n_sj":                       <int>          // number of splice junctions
  }
}
```

`gdna_capture_weight` and `gdna_capture_saturation` are calibration's capture answer. A probe captures fragments, so
wherever a probe lies the gDNA is raised for as far as a fragment that holds it reaches. Rigel does not know where the
probes are, and reads capture from that gDNA alone:

1. The uncaptured background is the gDNA between genes, with its spread from place to place. A reference sequence that
   has copies of its own, like the mitochondrial genome, is read against its own intergenic sequence, so that its many
   copies are not taken for capture.
2. Each exon, and each boundary near one, is read from its own gDNA together with the gDNA of whatever lies within a
   fragment's length of it. How far those surroundings are to be believed is learned from the library, as are the strength
   of capture and the share of places captured: six numbers in all, and none is set by hand. How high an exon is captured
   is never read from the rest of its gene, since a panel may probe one exon and not the next.
3. An intron away from any exon is read from its own gDNA alone. However many exons a panel probes, such an intron is
   taken for captured only where its own gDNA leaves the background.
4. Whether an exon is captured at all is decided together with its own edges and, across each splice that RNA is seen to
   cross, with the edge at the other end, because much RNA on an exon hides the gDNA beneath it. An exon and its edges
   count as one as far as a fragment reaches. Farther off, and across a splice, how often they are captured alike is
   learned from the library: nearly always where a panel tiles every exon, and next to never where it puts one probe on a
   gene.
5. In a stranded library an exon whose RNA can lie on one strand only is read by its strands, because gDNA lies on both.
   RNA of the other strand, which no annotation explains, is allowed for. So are its surroundings, and the two are weighed
   against each other.
6. A region that is more likely uncaptured than captured reads exactly `1`.

`gdna_capture_weight` says whether the readings stand. Capture that raised an exon's gDNA raised its RNA alike, so if the
readings are true, much of what lies on exons must lie on those that are read as captured. Let `s` be the share of these
fragments that capture is seen to have added. Where `s` is above a third every reading stands, and the weight is `1`. At a
third or less nothing is read as captured, and the weight is `0`.

- `s` is an estimate, and a low one: a loud captured exon hides its gDNA, so most of the RNA that can tell is uncaptured.
  A panel that holds well over half of the RNA can go unread for it.
- Of the RNA only spliced fragments are asked, because a spliced fragment is certainly RNA, and only those that fit one
  place. Where not two genes of the annotation have an intron, the RNA that calibration books is asked instead. Of the
  gDNA what lies on the exons that are read as captured is asked, as far as it is known. In most libraries that is little
  beside the RNA. In one of nearly gDNA alone it decides.
- They are asked by what the strands of their exon say. In a library with almost no gDNA a few RNA fragments are always
  mistaken for gDNA, and look like capture. The strands show that they are not gDNA. An exon with so much RNA that its
  strands say nothing is taken to be like the others read as it is.
- A library without strands cannot be asked so, nor one whose strands tell less than half as well as they could: one that
  keeps fewer than 85 % of its fragments on their strand. There the gDNA known around an exon must show its capture, and
  all other RNA speaks against it.
- No one gene decides: the loudest counts for no more than all the others together, and what a single gene shows alone is
  not taken for capture. Genes that touch, or that a transcript joins, count as one.

The log reports `s`, and where no capture is read it says why. On a library without usable strands
calibration logs a warning where capture shows (see [Known limitations](#known-limitations)).

Every efficiency and `gdna_capture_saturation` are published relative to the uncaptured background (`baseline = 1.0`).
`gdna_capture_saturation` (`>= 1`) is the median efficiency of the captured exons, each weighed by the RNA that capture
added to it. A region with nothing to read carries `1`. Where no capture is read (`gdna_capture_weight = 0`), saturation,
junction cap and every efficiency equal `1`. `gdna_bulk_density` is the intergenic gDNA density. It is `null` when the
reference has no intergenic opportunity, when fewer than half a deconvolved intergenic gDNA fragment lies there, and when
no gDNA landscape is fitted (`--calib-refit-iters 0`). The report shows the intergenic bulk density and the saturated
enrichment descriptively: no pass/fail verdict.

`summary.json` also records run-integrity metadata: `config_sha256` (digest of the generated `config.yaml`, required to
match before retiring an existing `config.yaml` in place so handwritten, hand-edited, legacy or unverified configs are
never overwritten), `retired_modes` (restrictive POSIX permission ceilings preserved when previously private derivatives
such as `report.html` or exported tables are regenerated, also persisted across interrupted runs in the reserved
`0600` recovery file `.rigel-pending-modes.json` until a new `summary.json` commits), and `annotated_bam_published`
(`false` while tables are published and updated to `true` under the run directory's exclusive lock only after a verified
`--annotated-bam` is atomically published).

`junction_capture_cap` is the level a splice junction's capture is capped at in `em_effective_length`, in the same
uncaptured-baseline units as `gdna_capture_saturation`. Genomic DNA never crosses a junction, while RNA crosses it: each
junction's spliced fragments are read against the unspliced RNA of the exons beside it, and where the library's
junctions together support a level above `gdna_capture_saturation` the cap is raised to it. It equals
`gdna_capture_saturation` wherever the spliced counts ask for no more, and `1` when capture is flat.

A captured library whose gDNA is thin, or whose panel holds a small share of its RNA, can read no capture: see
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

**`unannotated`** names the places where no gene is annotated and the library holds more fragments than its gDNA
background explains. A fragment there has no transcript to belong to, so Rigel counts it as gDNA. If a gene is missing
from the annotation and its RNA is abundant, that is the largest error a run can make: the RNA is booked as gDNA, and
calibration learns from it that the library holds gDNA it does not. Rigel cannot repair this, only show it.

```jsonc
{
  "unannotated": {
    "regions":              <int>,    // how many such places
    "excess_fragments":     <float>,  // their fragments beyond the gDNA background, summed
    "exceeds_loudest_gene": <bool>,   // whether that is more than any annotated gene holds; the run then logs a warning (not where capture is read without strands)
    "loudest":              [ { "ref", "start", "end", "fragments", "excess_fragments" }, ... ]  // the five largest; start is 0-based
  }
}
```

`calibration_track.feather` holds the same excess for every region, in `unannotated_excess`. Look at the loudest places in
a genome browser. If they are genes, add them to the annotation and rebuild the index. In a stranded library what lies on
both strands alike is gDNA and is left out. Without strands captured gDNA between genes, or an amplified segment, is
listed too, and needs nothing. A library without strands in which capture is read is therefore not warned, and its places
are only listed. Only places outside every gene are looked at: a missing gene inside another gene's intron is not named.

The RNA and gDNA fragment-length models calibration reads are
reported under the top-level **`fragment_length`** key (as
`fragment_length.rna` and `fragment_length.gdna`), alongside the global model
and the five pools. The EM scores both origins with two tables built from them:
RNA's law for both, unless the two laws differ by more than hybrid capture can
make, when gDNA keeps its own law brought into RNA's captured frame. The
**`length_tables`** block says which:

```jsonc
{
  "length_tables": {
    "weight":               <float>,  // 0 = one shared law, 1 = gDNA's own law; continuous between
    "rna_captured_fraction": <float>, // RNA's captured fraction, from calibration's capture efficiencies; 0 off capture
    "captured":             <float>,  // the fraction of gDNA's law the capture mixture size-biases, in [0, rna_captured_fraction]
    "contrast":             <float>,  // the two laws' Hellinger distance less their sampling noise
    "bound":                <float>,  // the most hybrid capture at that fraction can make; weight = clip(contrast/bound - 1, 0, 1)
    "noise":                <float>,  // the squared distance sampling noise alone adds
    "rna_table_mean":       <float>,  // the RNA table's mean, bp
    "gdna_table_mean":      <float>,  // the gDNA table's mean, bp
    "gdna_uncaptured_mean": <float>   // gDNA's off-target law's mean, bp
  }
}
```

Off capture `bound` is 0, and any difference the noise does not explain keeps each
origin's own law. The `calibration` block above is the complete set of
calibration keys.

### Annotated BAM

Produced by `--annotated-bam PATH`. Requires a second pass over the BAM.

Rigel writes each input record once, in its original order within each read name. Filtered records
(QC failed, unmapped or a skipped duplicate) pass through unchanged. On eligible records Rigel
replaces any aligner tag of the same name, including HISAT2's `ZS:i`. With a scan budget of at least
three threads, the caller checks and tags the records while one BGZF worker compresses blocks
and an output thread writes them. Smaller budgets use synchronous compression.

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
| `ZC` | string | Input-ambiguity class: `unambig`, `ambig_same_strand`, `ambig_opp_strand`, `multimapper`, or `.` for a fragment the EM never scored; `unused_alignment` on a placed read pair's record that is in none of its usable alignments (one the pair rule rejected, one that pairs with nothing, a supplementary record), with the fragment's other tags; for a read pair withheld with no usable alignment (`ZF` 0), `off_index` when one of its alignments lies on a reference the index does not hold, else `chimeric` when one of its alignments has a mate aligned in pieces, else `unannotated_splice` when one of its alignments is a molecule whose junctions no one annotated transcript holds, else `unpaired` |
| `ZH` | int | Primary-hit flag: `1` on the records of the winning placement, `0` otherwise (reflects rigel's EM assignment, which may differ from the aligner's primary FLAG); a multimapper with an alignment in a gene that is given to gDNA names no placement, so all its records are `0` |
| `ZN` | int | Number of competing candidate components |
| `ZS` | string | The splice type of the record's own placement: `spliced_annot`, `spliced_implicit` or `unspliced`; `unknown` on a record that is no usable alignment |
| `ZL` | int | Locus ID (`-1` if no locus) |

#### ZF assignment flags

`ZF` is an 8-bit bitfield describing the fate of the fragment in the pipeline. Bits 1, 2 and 4 say which
kind of candidate won, named for the category the tables report it under:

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
zf = read.get_tag("ZF")
is_resolved   = (zf & 0x01) != 0
is_annotated  = (zf & 0x02) != 0
is_gdna       = (zf & 0x04) != 0
is_nascent    = (zf & 0x10) != 0
is_intergenic = (zf & 0x20) != 0
is_mm_dropped = (zf & 0x80) != 0
```

---

## Calibration

Calibration is the middle stage of `rigel quant`: it runs once, in-process, between the BAM
scan and the per-locus EM, on the fragment tallies the scanner deposits during its single pass
(no extra read of the BAM). Rigel's model has three fragment origins — spliced RNA, unspliced
RNA (nascent RNA among it), and genomic DNA contamination, which is unspliced,
unstranded and genome-wide (and enriched on probed exons under hybrid capture). A spliced
fragment is certified RNA; calibration's job is to split each genomic region's *unspliced* mass
into sense RNA, antisense RNA and gDNA, using the strand tilt of the counts, what neighbouring
regions and junctions say, and a library-wide prior on gDNA density fitted from the data. The
theory is in `docs/EQUATIONS.md` and the design in `docs/DESIGN.md`.

### What calibration produces

- **Library scalars**, in `summary.json` → `calibration`: `gdna_density_global`, `fraction_rna_sense` (the sense fraction
  used by the solver, 0.5 when the strand channel is off), the physical intergenic gDNA density `gdna_bulk_density` (used
  as the intergenic background rate for multimappers), whether capture was read (`gdna_capture_weight`), the saturated
  enrichment over the uncaptured background `gdna_capture_saturation`, and the cap on a splice junction's capture,
  `junction_capture_cap`. The junction fit behind κ, and how far one junction's strand rate scatters about it, are in
  `strand_model`.
- **A per-locus Dirichlet prior** — `count_gdna_prior` and `count_rna_prior` in `loci.feather`
  — which sets the gDNA-vs-RNA split each locus's EM starts from, plus the gDNA component's
  effective length. RNA is distributed among transcripts by the EM, not by calibration.
- **A genome-browser track** of the solved gDNA density, `calibration_track.feather` /
  `.bedgraph`.

The per-locus priors are priors: a decisive per-locus likelihood overrides them, so a locus that
disagrees with calibration generally wins.

### The two knobs

Advanced; the defaults suit standard libraries.

- `--calib-refit-iters N` (default `3`) — how many times calibration re-fits its population
  gDNA-density prior on the current solve and re-solves. `0` gives the prior-free first solve, which fits no
  gDNA landscape and so applies no capture correction (every capture efficiency is 1).
- `--intron-departure-prior E` (default `0.01`) — the intron abundance model's departure prior. Calibration reads every
  intron's unspliced count against the gDNA law of the library's own intergenic regions, and an intron's excess over that
  background is RNA. `E` is the probability that a region is not at the background (a probe's reach, a copy-number change,
  a mappability gap). It caps how far the background can argue against an intron's own strand evidence, so a decisive
  strand reading wins. How much of the intergenic sequence is transcribed is learned from the library, not set here. The
  same probability is used twice more. The capture reading takes it as the chance that an intron away from every exon is
  captured, since a panel's exons say nothing of its introns. And the warning on unstranded captured libraries needs gene
  edges that leave the background more often than `E` allows. Raising it makes that warning rarer.

  A stranded library measures its introns' own value from their strands, with `E` as the prior's centre, so there `E`
  hardly moves an answer. The log reports the value, with the evidence for it over `E` in nats. A value near 1 says the
  background misreads the library's introns, and their strands decide instead. A sparse library reads high this way: where
  most introns hold less than one fragment of the background's gDNA, the background takes each fragment for RNA, and the
  strands say it is gDNA. An unstranded library uses `E` itself.

  The background does not depend on `E`. Its rate, its spread and the share of intergenic regions that RNA reached are
  fitted together. RNA in intergenic regions (run-through past genes, enhancer RNA, nascent-RNA protocols such as GRO-seq,
  PRO-seq and TT-seq) raises the rate little while most regions are clean, and much once it reaches most of them. In 1,000
  simulated regions whose gDNA is unevenly spread, RNA of 2.5 times the median gDNA count makes the rate 1.6 times the
  true one where it reaches half of the regions and 2.1 times where it reaches seven in ten, and there at ten times the
  count 4.5 times (0.8.3: 1.9, 2.5 and 6.9). No setting repairs that. The log reports the fitted background beside the
  naive pooled rate and the number of regions at the background: a fitted rate far below the pooled one, or few regions at
  the background, says the intergenic regions carry RNA.

`CalibrationConfig.sweep_logodds_step` sets the spacing of the log-odds grid for transferring evidence
and estimating the probability of no RNA. A concentrated posterior can fall between grid points, so
Rigel refines its median and uncertainty on a smaller interval. A sharp incoming message can still
be underresolved on the original grid. See [§9 of the equations](EQUATIONS.md#9-priors-on-a-grid).
The step is a Python setting. `--sweep-block-slots` controls the memory budget without changing the result.

Every fixed number the code reads — the numerical methods' settings, the QC thresholds and the resource
budgets — is in `rigel.config.CONSTANTS`, by component, each documented with why it has its value. They are
not user-configurable.

### When to suspect calibration is misfiring

- A high `fraction_gdna` in `summary.json` → `quantification` on a presumed-clean library, or an implausible
  `gdna_density_global`, has two usual causes. RNA of genes the annotation lacks is booked as gDNA: look at `unannotated`.
  Or the strand signal is weak (near-unstranded data), so the solve is leaning on the prior: inspect
  `strand_model.strand_specificity`.
- Heavy nascent RNA in `nascent_quant.feather` for a short-fragment library is usually
  an identifiability limit within that locus rather than a calibration error.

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
fragment contributes once, at its leftmost junction. Tag counts in the log and in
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
- **Ribosomal RNA genes are required.** `rigel index` refuses an annotation without them. Run `rigel rrna` on yours first,
  or give `--allow-missing-rrna`. An index built by 0.8.3 still works, and every run on it warns that it does not say
  whether it holds them. Rebuild it for libraries of total RNA.
- **Index and summary.** 0.9.0 keeps index format 14 and summary schema 12. Existing format-14 indexes can be reused with
  unchanged inputs and options. Regenerate scan caches and oracle partitions after a scanner change. Read optional fields
  by name. A summary with no iteration-limit field predates that diagnostic.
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
  Give readers access to the lock file. Finish any build before starting jobs with older Rigel versions.
  A legacy directory without a lock file must stay immutable when readers cannot create the file.
- **Interrupted writes.** On filesystems that support hard links, Rigel links each temporary product to a hidden
  `.rigel-stage-*` entry while `quant` writes it. Both names share one copy. A retry under the same writer lock can
  reclaim a verified pair left by a killed writer. For a separate annotated BAM, request the same `--annotated-bam` path
  on the retry. Unpaired files, older temporary files and files left outside the linked write interval need manual review.
  Keep the lock and both links intact. Avoid deleting by wildcard.
- **Safe retries.** Rigel verifies the generated header and exact bytes of `config.yaml` against the schema-12
  `summary.json` up front before loading the index. If an interruption left no marker, the private
  `.rigel-pending-modes.json` journal can supply the expected digest. The journal also preserves restrictive POSIX
  modes. A cleanup warning after summary publication leaves the completed tables usable. Use a fresh output directory
  when rerunning a `0.8.2` / schema-11 job, or move any unverified `config.yaml` aside.
- **Replay to a different output directory.** If the saved run wrote an annotated BAM, pass a new
  `--annotated-bam` path explicitly. Use a distinct path per run. Rigel checks for collisions with known run
  products and spill directories. Separate runs cannot coordinate arbitrary files outside their directories.
- **Parameter checks.** Use one spelling of each key per YAML mapping. Hyphens and underscores are equivalent.
  Top-level settings retain precedence over command-specific blocks. A scan buffer size must fit in the
  platform's byte count.

---

## Known limitations

Rigel 0.9.0 ships with the accuracy summary and limitations below. Unless an entry says otherwise, each number was
measured on simulated libraries with known truth. Where two versions are compared, both read the same alignments, with the
same number of threads (eight, or four or one for the small libraries) and fractional assignment (`rigel quant
--assignment-mode fractional`). 0.9.0 gives the same numbers at any number of threads. An entry that gives no 0.9.0 number
was measured on 0.8.3 or earlier. The libraries cover:
- a ladder of gDNA levels from none to 98 %;
- stranded and unstranded;
- with and without hybrid capture;
- aligned both by the simulator and by STAR at the recommended settings ([Input requirements](#input-requirements)).

They hold two chromosomes, 21 and 22, so 10 million fragments there are as deep as about 350 million over a whole genome.
What changes at ordinary depth is under *A thin captured library shows only part of its capture*, below.

The numbers show the size of an effect on those libraries, not a promise about yours. The simulated libraries draw about a
fifth of their RNA from nascent RNA, against about 4 % in a typical library, so an error that moves nascent RNA is larger
there than in most real data. Most limitations link to a GitHub issue, where the measurements are recorded and the work
continues.

Where an entry counts fragments, a pool's error is its estimate minus its truth (signed), for each of the three pools
(gDNA, nascent RNA, annotated RNA), followed by gene absolute error (`Σ|est − truth|`) and transcript absolute error
(`Σ|est − truth|`). Strata are always reported separately and never pooled.

### Summary against 0.8.3

Sixteen libraries of 10 million fragments: gDNA at none, 5 %, 50 % and 98 %, stranded or not, captured or not. Each cell
is the absolute error in fragments, summed over the four gDNA levels, 0.8.3 → 0.9.0:

| Stratum | gene, STAR's alignments | transcript, STAR's | gene, the simulator's | transcript, the simulator's |
|---|---:|---:|---:|---:|
| Unstranded, no capture | 96,728 → 101,987 | 533,059 → 482,384 | 53,249 → 51,951 | 401,733 → 406,503 |
| Stranded, no capture | 73,531 → 75,214 | 502,415 → 432,157 | 40,059 → 41,442 | 378,903 → 369,503 |
| Stranded, captured | 443,410 → 409,289 | 1,766,784 → 1,624,254 | 326,955 → 304,869 | 1,544,414 → 1,437,728 |
| Unstranded, captured (unsupported) | 1,050,066 → 850,842 | 2,852,773 → 2,152,191 | 849,412 → 701,435 | 2,525,405 → 1,972,861 |

What got worse, and why:
- **gene error without capture, aligned with STAR, at 0 and 5 % gDNA** (110,891 → 118,736 fragments over the four
  libraries). The EM now converges where 0.8.3 stopped at its budget, which helps transcripts and moves reads between
  genes that share sequence;
- **isoforms of a captured library at 0.1 % gDNA**, where 0.8.3 read no capture (see *Captured libraries*, below);
- **genes on an amplified segment of a captured library**, in the SEQC2 mixtures below;
- **isoforms on some probe designs.** Transcript error rises on 15 of the 50 captured libraries summed below, above all
  with sparse probes at 5 % gDNA (205,923 → 249,691), probes across junctions at 50 % (93,643 → 124,110) and one probe a
  gene at 50 % (711,202 → 761,244);
- **genes in captured libraries without strands at 1 % gDNA**, which stay unsupported: over six probe designs of 10
  million fragments gene error goes 3,113,569 → 3,395,787, four of the six are worse, and isoform error falls, 20,353,997
  → 16,162,459;
- **isoforms in small libraries of few genes, and agreement between repeats of near-identical isoforms** (see
  *Near-identical transcripts*, below). In captured stranded libraries of 50 genes, 200,000 fragments each, isoform error
  goes from 21,887 to 30,823 fragments a library, while gene error falls from 2,446 to 1,813. Most of it comes from the
  EM: with no gDNA, where neither version reads capture, it goes from 23,279 to 30,579;
- **libraries read against an annotation without any intron**, where nothing shows a library's strands (gene error
  1,149,628 → 2,364,985 over ten captured yeast libraries, 427,572 → 501,174 over ten uncaptured ones).

Row by row, with the gDNA pool, STAR's half of the table is in `docs/ROADMAP.md`. Over other sets of simulated libraries
the errors sum to:

| libraries | how many | gene error, 0.8.3 → 0.9.0 | transcript error, 0.8.3 → 0.9.0 |
|---|---:|---:|---:|
| Captured, ten million fragments, ten probe designs, 0 to 50 % gDNA | 50 | 7,387,312 → 6,179,409 | 73,712,136 → 66,482,486 |
| Small, 0.2 to 10 million fragments, panels of five genes and more and none, much RNA of the other strand | 753 | 43,973,248 → 29,251,415 | 369,094,896 → 232,579,077 |
| 50 to 100 % gDNA, captured and not, stranded and not | 59 | 10,626,855 → 5,090,844 | 15,028,712 → 8,839,644 |
| Strands kept in 55 to 90 % of fragments | 32 | 3,419,988 → 2,793,028 | 15,552,243 → 10,895,580 |
| No capture, no gDNA or 0.1 % at most, 0.3 to 20 million fragments | 64 | 1,442,168 → 1,110,298 | 10,347,898 → 6,233,865 |
| Small, without strands, captured and not | 80 | 8,319,766 → 6,771,466 | 35,308,666 → 33,052,763 |
| Yeast, captured and not, 0 to 95 % gDNA | 20 | 1,468,836 → 673,022 | 1,468,836 → 673,022 |

**Libraries that are nearly all genomic DNA.** Ten million simulated fragments, absolute error in fragments, the mean of
the libraries in each row, 0.8.3 → 0.9.0:

| Stratum | gDNA | libraries | RNA fragments in each | gDNA error | gene error | transcript error |
|---|---|---:|---:|---:|---:|---:|
| Unstranded, no capture | 90 % | 1 | 1,000,000 | 70,559 → 66,398 | 17,808 → 14,035 | 57,604 → 52,714 |
| Unstranded, no capture | 95 % | 1 | 500,000 | 63,228 → 56,373 | 17,024 → 11,760 | 42,960 → 37,461 |
| Unstranded, no capture | 98 % | 2 | 200,000 | 86,808 → 84,365 | 11,149 → 9,746 | 29,008 → 27,765 |
| Unstranded, no capture | 99 % | 1 | 100,000 | 11,488 → 12,250 | 7,840 → 7,792 | 21,052 → 20,761 |
| Stranded, no capture | 90 % | 1 | 1,000,000 | 42,423 → 44,097 | 8,694 → 8,669 | 42,038 → 41,962 |
| Stranded, no capture | 95 % | 1 | 500,000 | 45,460 → 45,414 | 7,831 → 7,636 | 34,731 → 34,582 |
| Stranded, no capture | 98 % | 2 | 200,000 | 85,664 → 85,747 | 6,815 → 6,793 | 24,543 → 24,666 |
| Stranded, no capture | 99 % | 1 | 100,000 | 13,922 → 13,055 | 6,006 → 5,870 | 17,944 → 17,720 |
| Stranded, no capture | 100 % | 1 | 10 | 665 → 1,579 | 32 → 96 | 32 → 96 |
| Stranded, captured | 90 % | 5 | 1,000,000 | 8,286 → 6,204 | 47,722 → 40,905 | 153,506 → 147,084 |
| Stranded, captured | 95 % | 5 | 500,000 | 8,550 → 4,549 | 36,934 → 35,991 | 95,590 → 93,821 |
| Stranded, captured | 98 % | 2 | 200,000 | 28,023 → 20,973 | 24,005 → 24,999 | 41,029 → 41,213 |
| Stranded, captured | 99 % | 5 | 100,000 | 14,051 → 5,222 | 17,066 → 18,054 | 33,942 → 34,258 |
| Stranded, captured | 100 % | 3 | 10 | 3,108 → 463 | 1,036 → 108 | 1,042 → 112 |
| Unstranded, captured (unsupported) | 90 % | 5 | 1,000,000 | 1,804,637 → 556,193 | 631,728 → 316,851 | 846,628 → 465,267 |
| Unstranded, captured (unsupported) | 95 % | 5 | 500,000 | 1,917,853 → 536,967 | 597,816 → 250,162 | 717,493 → 328,521 |
| Unstranded, captured (unsupported) | 98 % | 2 | 200,000 | 1,101,123 → 305,382 | 169,298 → 103,337 | 198,605 → 130,501 |
| Unstranded, captured (unsupported) | 99 % | 5 | 100,000 | 1,966,335 → 433,255 | 530,693 → 152,127 | 559,466 → 170,927 |

The same on public data. The SEQC2 onco-panel study (*Scientific Data* 2024, 11:892) captured the DNA and the RNA of one
pool of ten cell lines with the same panel. Two such pairs were mixed read pair by read pair, on four chromosomes, so the
source of each is known. A gene's error is its count in the mixture less its count in the same RNA alone:

| SEQC2 mixtures | DNA | mixtures | RNA read pairs in each | gDNA error | gene error | of it on the amplified segment | transcript error |
|---|---|---:|---:|---:|---:|---:|---:|
| Stranded | 50 % | 2 | 5,733,814 | 536,806 → 525,990 | 317,845 → 202,335 | 21,711 → 33,459 | 4,694,079 → 4,493,170 |
| Stranded | 90 % | 2 | 674,156 | 234,229 → 166,469 | 44,070 → 45,777 | 4,139 → 5,450 | 416,218 → 431,875 |
| Stranded | 95 % | 2 | 319,160 | 204,243 → 135,991 | 27,496 → 28,385 | 2,084 → 3,562 | 205,695 → 206,746 |
| Stranded | 98 % | 2 | 123,836 | 194,234 → 123,248 | 16,506 → 18,911 | 1,405 → 2,922 | 94,100 → 95,656 |
| Stranded | 99 % | 2 | 61,227 | 186,431 → 112,293 | 12,356 → 13,924 | 946 → 2,165 | 54,883 → 53,960 |
| Without strands | 50 % | 1 | 5,726,884 | 3,714,564 → 2,597,103 | 1,220,594 → 520,617 | 186,151 → 82,176 | 3,371,144 → 4,637,741 |
| Without strands | 90 % | 1 | 637,901 | 3,772,425 → 2,372,171 | 1,156,131 → 285,285 | 179,300 → 52,951 | 1,572,188 → 820,389 |
| Without strands | 95 % | 1 | 302,066 | 3,786,495 → 2,220,757 | 1,131,410 → 265,433 | 178,362 → 50,485 | 1,359,419 → 530,030 |
| Without strands | 98 % | 1 | 117,443 | 3,798,615 → 1,986,252 | 1,112,553 → 211,907 | 178,199 → 48,501 | 1,216,502 → 318,733 |
| Without strands | 99 % | 1 | 58,014 | 3,797,985 → 1,793,595 | 1,100,486 → 177,842 | 177,915 → 43,226 | 1,155,606 → 232,852 |
| No RNA added | 100 % | 2 | 0 | 4,143,133 → 1,464,779 | 1,041,871 → 87,510 | 178,747 → 26,798 | 1,041,871 → 87,510 |

With strands, 1.1 to 3.9 % of the DNA is called RNA at 90 % DNA and above, and the genes hold but for those of one segment
of chromosome 17 (57 to 62.5 Mb) that is amplified in the DNA. Without strands a captured library is unsupported (below).
Capture is read there too, and gene error falls to a fraction of 0.8.3's, but a third to nearly half of the DNA is still
called RNA.

**Captured DNA with hardly any RNA, or none**, as a control may be. Twenty RNA fragments among millions are enough to
learn the strands from. Over 22 simulated libraries with 20 to 1,000 of them, 216 million DNA fragments in all, 4,119,841
→ 116,728 are called RNA. With none there is nothing to learn the strands from, and more is lost: 23,361,807 → 2,540,978
of 165 million over 29 libraries. Over 8 random parts of SEQC2's captured DNA of 172,000 to 639,000 fragments it is
1,840,927 → 1,162,749 of 3 million, most of it called nascent RNA in introns.

### Every library

**Rigel quantifies only the RNA the annotation holds**
([issue #12](https://github.com/mkiyer/rigel/issues/12)). Four things happen to RNA the annotation leaves out:
- an unspliced fragment no annotated transcript can explain is booked as genomic DNA;
- so is RNA that crosses an annotated exon or intron on the other strand. Its strand shows that it is not DNA, but where
  the annotation admits one strand Rigel asks only for gDNA or that strand's RNA;
- a read pair requiring a splice that no single annotated transcript supports is withheld
  (`unannotated_splice` under `read_pairs` in `summary.json`). After 0.8.3, if the junctions are known and
  microhomology permits a valid contiguous molecule, Rigel can count that molecule even when the far mate
  lies beyond the transcript's end.
- the transcripts that remain absorb part of the rest.

With a lncRNA left out of the annotation, more than half of its RNA was booked as gDNA, and the error on the genes left in
rose 1.4–3.0 times. An annotation that is only worn does it too. With the 3' end cut from a quarter of the genes and one
gene in twenty missing, a simulated library of 10 million fragments without gDNA books 400,303 as gDNA, against 3,221 with
the whole annotation. A stranded one that holds 500,004 gDNA fragments books 914,104, against 498,550. 0.8.3 does the
same. Use the most complete annotation you can.

**A nascent span's own count is not identifiable when spans overlap**
([issue #13](https://github.com/mkiyer/rigel/issues/13)). Spans whose ends lie within `--end-tolerance` are one span.
Spans that overlap with ends further apart stay separate, and the EM cannot tell them apart, so it can put a family's
nascent RNA on any one of them. Read nascent RNA per gene, or per family of overlapping spans (Overlapping spans,
under `nascent_quant`).

**Near-identical transcripts can share nearly all their evidence**
([issue #34](https://github.com/mkiyer/rigel/issues/34)). Small changes in the evidence or the iteration budget can shift
substantial counts between isoforms. A split can also affect genes when the copies belong to different genes. On one
simulated library (STAR's alignments, stranded, no gDNA, no capture) two non-coding genes whose main transcripts agree in
all 777 bases hold 4,556 of the 26,883 fragments of gene error. In 0.8.3 they held 3,799 of 25,761, and in a build shortly
before this one 8,251 of 33,560. No reading of such a pair is better than its sum. Compare the group total and the
individual estimates. Extending the VBEM budget can increase error even when the fixed-point residual decreases.

Check `iteration_limit_loci` in `summary.json`. For individual loci run with `--emit-locus-stats`.
In `locus_stats.feather`, use `squarem_stop_reason` to distinguish `iteration_limit` from `tolerance`.
The last allowed iteration can still meet tolerance.

**A gDNA read the aligner splices counts as RNA** ([issue #140](https://github.com/mkiyer/rigel/issues/140)). A spliced
fragment is certified RNA. An aligner can splice a genomic-DNA read without also reporting its contiguous alignment.
Where the read's bases beyond the junction lie within the junction's microhomology, they are also the intron's, and
Rigel reads the read contiguous itself ([issue #117](https://github.com/mkiyer/rigel/issues/117)); past it, Rigel reads
it as RNA. At the recommended STAR settings STAR reports both. On the simulated libraries, before issue #117, such reads
were under 0.11 % of the gDNA called RNA. Their share of real STAR output has not been measured.

**A read spliced within a junction's microhomology tells calibration less**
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

**Strand errors that differ from place to place are partly read as gDNA.** In a stranded library a small share of the RNA
is read on the wrong strand, and gDNA is told from RNA by what exceeds that share. In real libraries the share is not the
same everywhere: the spliced reads show it, and `strand_scatter` in `summary.json` gives its standard deviation from
junction to junction (0.0037 about a mean of 0.0007 in K562 total RNA). Where a place's own share is above the library's,
some of its RNA is booked as gDNA. The capture reading allows for this. The split between gDNA and RNA does not, and it
costs most under capture. In simulated libraries of 4 million fragments of RNA alone 237,493 are booked as gDNA where the
wrong-strand share scatters by 0.12 about a mean of 0.30, 55,611 at 0.06 about 0.12, and 6,699 at 0.007 about 0.012,
against 1,037 to 3,233 without scatter (0.8.3: 267,770 in the first). Libraries with more than a few reads in a thousand
on the wrong strand are the ones to check.

**A library with no gDNA still books a little** ([issue #131](https://github.com/mkiyer/rigel/issues/131)). On eight
simulated libraries of 10 million fragments without gDNA, Rigel books 110 to 3,409 as gDNA (0.8.3: 101 to 5,093). Weak
strands cost more, 9,268 where 55 % of the fragments keep theirs (0.8.3: 15,983), and strands that differ from place to
place most (above). They are RNA where two genes overlap on opposite strands and, on STAR's alignments, reads placed on a
paralog, a repeat or a pseudogene. What that does to the capture reading is under the next heading.

### Libraries without capture

**Ribosomal RNA must have gene models** ([issue #122](https://github.com/mkiyer/rigel/issues/122)). It is most of the RNA
in a cell, and most annotations have no gene for it. GRCh38 carries eight copies of the 45S repeat, and GENCODE none of
their genes. Their RNA is then booked as nascent RNA inside the introns of the genes that span them, and as gDNA where the
annotation holds nothing, or only a gene of the other strand. In a total RNA library that is the largest error there is.
So since 0.9.0 `rigel index` refuses an annotation that lacks them, and `rigel rrna` adds them (see [rigel
rrna](#rigel-rrna)). K562 total RNA, whose own gDNA is far below 1 %, with GENCODE alone and with the models:

| read pairs | index | annotated | nascent | gDNA | `gdna_capture_weight` |
|---|---|---:|---:|---:|---:|
| 2 million | GENCODE alone | 1,197,690 | 605,634 | 62,240 | 0.00 |
| 2 million | with the models | 1,601,981 | 230,303 | 33,280 | 0.00 |
| 81 million | GENCODE alone | 51,282,559 | 26,238,313 | 2,102,170 | 0.00 |
| 81 million | with the models | 68,421,224 | 10,067,344 | 1,134,474 | 0.00 |

Keep the models of both strands: in this library 73 % of the ribosomal RNA lies on the strand opposite the ribosomal
genes.

**Any other missing gene does the same, as far as it is loud** ([issue #12](https://github.com/mkiyer/rigel/issues/12)).
In a simulated stranded library of 10 million fragments without gDNA, the loudest genes were taken out of the annotation:

| genes left out | their RNA, with its nascent part | booked as gDNA | gene error, the genes left | transcript error, the genes left |
|---|---:|---:|---:|---:|
| none | 0 | +3,221 | 11,289 | 136,338 |
| the loudest | 651,488 | +565,052 | 11,247 | 125,763 |
| the 3 loudest | 1,007,134 | +616,146 | 50,876 | 160,147 |
| the 10 loudest | 1,785,458 | +979,477 | 79,132 | 164,964 |

Most of the missing genes' RNA is booked as gDNA, and the rest goes to their neighbours. The genes that remain are little
harmed otherwise in a library without capture. The run names the loudest places without a gene, in the log
and in `summary.json` (`unannotated`), and warns where together they hold more than any annotated gene.

**Single-exon expression in highly contaminated, unstranded libraries.** A single-exon transcript cannot supply
a splice junction of its own. In an unstranded library, a small amount of genuine RNA at such an exon can fit
the local gDNA level. Rigel can then assign its unspliced count entirely to gDNA. A zero at such a gene can reflect this
detection limit.

**An annotation without introns.** What strands a library keeps is learned from its spliced fragments. An annotation in
which no gene has an intron, as of a bacterium, leaves none, and the library is read as unstranded. Yeast, where few genes
have one, is read well: over 20 simulated libraries of 0 to 95 % gDNA the gene error sums to 673,022 fragments (0.8.3:
1,468,836). Read against an annotation without any intron the same libraries come out worse than by 0.8.3, for nothing
then tells the exons' gDNA from RNA: 1,149,628 → 2,364,985 fragments of gene error over the ten captured ones, and 427,572
→ 501,174 over the ten uncaptured, where 116,000 to 117,000 of a million RNA fragments are booked as gDNA at 50 % gDNA
(0.8.3: 76,000).

**The sparse introns of an unstranded library** ([issue #82](https://github.com/mkiyer/rigel/issues/82)). Rigel reads
an intron's gDNA against the library's own intergenic gDNA level. Where that level predicts under one fragment for the
intron, every fragment the intron holds looks like an excess, so some gDNA there is booked as nascent RNA. On a
stranded library the introns' own strands correct this. On an unstranded library nothing does.

**Capture is not read where there is none.** Of 157 simulated libraries without capture, with none to 100 % gDNA, 0.3 to
20 million fragments and strands kept whole, in part or not at all, none reads a level above 1 anywhere (0.8.3: 33 of them
do). The exception is an annotation without introns: of ten uncaptured yeast libraries read against one, both at 95 % gDNA
read a level of 1.7 and 1.9. All of their RNA is booked as gDNA either way.

### Captured libraries

**Capture is read from gDNA alone** ([issue #89](https://github.com/mkiyer/rigel/issues/89),
[issue #83](https://github.com/mkiyer/rigel/issues/83)). Rigel reads hybrid-capture enrichment from the gDNA that the
probes pulled down. With no gDNA nothing shows it: `gdna_capture_weight` is 0, the transcripts of a captured library are
as wrong as with no capture model, and part of its nascent RNA is booked as annotated RNA. A little gDNA helps the genes
first. In the simulated stranded captured libraries of 10 million fragments, 212,000 to 224,000 of them nascent RNA:

| gDNA | gDNA fragments | `gdna_capture_weight` | gDNA pool | nascent pool | annotated pool | gene error, 0.8.3 → 0.9.0 | transcript error, 0.8.3 → 0.9.0 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 % | 0 | 0.00 | +1,232 | −84,539 | +83,306 | 201,954 → 202,071 | 786,863 → 788,087 |
| 0.1 % | 10,000 | 1.00 | −4,283 | +11,634 | −7,351 | 205,606 → 163,786 | 789,852 → 944,442 |
| 0.3 % | 30,000 | 1.00 | −6,783 | −1,602 | +8,385 | 125,955 → 74,611 | 1,441,972 → 642,007 |
| 0.5 % | 50,000 | 1.00 | −3,890 | −8,688 | +12,577 | 101,865 → 80,164 | 965,097 → 533,022 |
| 1 % | 100,000 | 1.00 | +754 | −9,596 | +8,842 | 69,456 → 56,560 | 755,916 → 475,536 |
| 5 % | 500,004 | 1.00 | +8,016 | −20,139 | +12,123 | 58,504 → 44,102 | 501,088 → 413,284 |

At 0.1 % gDNA a captured exon holds a fragment or two, and which exon happens to hold one decides between isoforms. Take
the isoforms of such a library for unknown.

**What a reading gains depends on the probe design.** Rigel does not know where the probes are. It learns from each
library how alike neighbouring exons are. Stranded captured libraries of 10 million fragments, absolute error in
fragments, 0.8.3 → 0.9.0:

| probe design | gDNA | gene error | transcript error |
|---|---:|---:|---:|
| Every exon tiled | 1 % | 69,453 → 56,560 | 755,944 → 475,536 |
|  | 5 % | 58,499 → 44,102 | 501,072 → 413,284 |
|  | 50 % | 49,977 → 41,098 | 222,998 → 202,557 |
| One probe a gene | 1 % | 420,358 → 360,183 | 2,569,252 → 2,344,484 |
|  | 5 % | 302,569 → 119,806 | 1,531,033 → 1,269,181 |
|  | 50 % | 147,649 → 104,563 | 711,202 → 761,244 |
| Probes placed anywhere | 1 % | 163,894 → 120,702 | 2,184,099 → 1,927,911 |
|  | 5 % | 121,902 → 102,199 | 1,388,717 → 1,416,420 |
|  | 50 % | 106,615 → 85,211 | 757,512 → 701,910 |
| Whole exons drawn at random | 1 % | 74,188 → 46,459 | 1,352,663 → 1,139,571 |
|  | 5 % | 52,171 → 32,258 | 868,414 → 807,788 |
|  | 50 % | 54,174 → 42,791 | 503,546 → 421,482 |

A panel that tiles every exon is read best. One probe a gene is the hardest: most of the gene lies out of the probe's
reach, and a loud exon there cannot show that it is not captured.

**Small panels.** Over 273 simulated captured libraries, nearly all of 2 million fragments and nearly all keeping
the strand of 87 % of their fragments or more, with panels of five genes to all of them and RNA of the other strand at
none to four times what K562 total RNA holds, the summed errors go, 0.8.3 → 0.9.0:

| panel | libraries | gene error | transcript error |
|---|---:|---:|---:|
| every exon tiled, 200 genes and more | 67 | 3,228,071 → 2,232,373 | 19,238,317 → 14,666,561 |
| every exon tiled, 5 to 50 genes | 119 | 5,187,267 → 3,227,278 | 34,875,895 → 23,939,420 |
| exons of both strands, 50 and 200 genes | 27 | 1,966,478 → 1,363,749 | 18,307,928 → 11,285,108 |
| one probe a gene | 60 | 6,824,485 → 5,462,443 | 57,190,195 → 40,913,239 |

A panel is not read where capture is seen to have added a third of the exons' fragments or less, nor one of a single gene.
What is seen runs below the truth, because a loud exon hides its gDNA: of 357 small captured libraries with strands and at
least 0.5 % gDNA, from this and two other sets, 47 were not read, and in 17 of those more than half of the RNA lay on the
panel. They come out about as in 0.8.3.

**A loud exon cannot show its own gDNA** ([issue #83](https://github.com/mkiyer/rigel/issues/83)). Under thousands of RNA
fragments a few dozen of gDNA cannot be seen, even with strands. Rigel then asks the exon's edges and, across each splice,
the edge at the other end. That leaves three things:
- a captured loud exon whose neighbours are silent too reads `1`, and part of its RNA is given to other isoforms;
- a long loud exon of which a probe covers only a part, such as one with an untranslated tail that the panel leaves out,
  is read as captured from end to end, and its isoforms' lengths are then wrong;
- an exon without a probe between two that have one is often taken for captured, above all in a thin library.

**A thin captured library shows only part of its capture** ([issue #23](https://github.com/mkiyer/rigel/issues/23)). What
a library can tell depends on how many gDNA fragments lie on a captured exon. Where most captured exons hold one or none,
chance makes the same picture as weak capture, calibration takes part of the gDNA on them for RNA, and the EM follows it
part of the way. Five simulated panels, thinned to the depth of about 35 million read pairs over a whole genome:

| gDNA | gDNA fragments | of them not found | gene error | transcript error |
|---|---:|---:|---:|---:|
| 1 % | 50,363 | 25,272 → 16,376 | 168,236 → 116,493 | 1,512,945 → 1,322,838 |
| 5 % | 250,975 | 5,982 → 1,828 | 92,124 → 76,545 | 894,731 → 792,688 |
| 50 % | 2,498,874 | −8,783 → −16,503 | 68,690 → 55,071 | 406,788 → 401,303 |

Only more sequencing, more gDNA, or the probes' own coordinates would help such a library, and Rigel does not take the
last.

**Uneven gDNA and copy-number variation** ([issue #132](https://github.com/mkiyer/rigel/issues/132)). A region's gDNA
density is the product of its copy number and its capture efficiency, and gDNA alone cannot separate the two. An amplified
segment of a captured library reads as captured by more than its surroundings, though by less than its gDNA stands above
theirs, and part of that gDNA is taken for RNA. In the SEQC2 mixtures above, whose DNA comes from a pool of cell lines,
the genes of one such segment of chromosome 17 are read worse than in 0.8.3. Without capture, gDNA that is uneven
everywhere is allowed for, because the background's own spread is learned from the library. On a tumour library check
`gdna_capture_weight` in `summary.json`.

**Probes that hold a fragment only by a long overlap are modelled in part**
([issue #27](https://github.com/mkiyer/rigel/issues/27)). The EM tells gDNA from RNA partly by fragment length. It
measures gDNA's lengths where nothing is captured, and allows for capture to favour long fragments, at most in proportion
to their length. A probe that needs a stretch of overlap before it holds a fragment at all favours them more. Some gDNA is
then called nascent RNA.

**The probes must bind where the annotation puts them** ([issue #3](https://github.com/mkiyer/rigel/issues/3)).
Capture is read per region of the annotation. A probe can also bind sequence the annotation does not separate: an
exact copy of its target in an intron, a paralog or intergenic space. That shifts the reading genome-wide. In a
simulated panel where every exact copy of a probe's target was captured as well as the target, the gDNA called RNA
rose 2.7-fold.

**Genes that share captured exons can trade RNA.** Where two genes overlap on exons that the panel holds, an error in how
strongly those exons are read as captured looks like RNA of the other gene, and the EM gives it some. Read such genes as a
group.

**Capture is assumed to deplete RNA as it depletes DNA** ([issue #46](https://github.com/mkiyer/rigel/issues/46)). The
capture-aware length reads the panel from gDNA and applies the same enrichment to RNA, so it assumes that off-target
RNA is depleted as off-target DNA is. Cross-hybridisation could make the depletion milder for RNA. This is untested,
and it matters most for the split between isoforms. One sample sequenced both with the panel and without it would
settle it.

**An unstranded captured library is unsupported** ([issue #4](https://github.com/mkiyer/rigel/issues/4)). Without a strand
channel gDNA on the captured exons is told from RNA only through the neighbouring regions, the fragment counts and the
splices that RNA would have left, so the split can be far off, in either direction. The simulated captured library without
strands, 10 million fragments:

| gDNA | alignments | `gdna_capture_weight` | gDNA pool | nascent pool | annotated pool | gene error, 0.8.3 → 0.9.0 | transcript error, 0.8.3 → 0.9.0 |
|---|---|---:|---:|---:|---:|---:|---:|
| 0 % | the simulator's | 0.00 | +195 | −86,505 | +86,310 | 294,739 → 294,730 | 873,827 → 873,405 |
|  | STAR's | 0.00 | +834 | −86,895 | +83,214 | 320,341 → 320,188 | 909,782 → 907,112 |
| 5 % | the simulator's | 1.00 | +25,407 | −42,944 | +17,537 | 153,423 → 134,686 | 952,859 → 537,629 |
|  | STAR's | 1.00 | +17,281 | −32,354 | +11,751 | 213,786 → 148,546 | 1,110,431 → 543,306 |
| 50 % | the simulator's | 1.00 | −198,907 | +136,495 | +62,412 | 270,670 → 203,878 | 540,676 → 467,004 |
|  | STAR's | 1.00 | −283,888 | +203,260 | +73,030 | 307,935 → 243,574 | 593,398 → 535,595 |
| 98 % | the simulator's | 1.00 | −223,095 | +176,055 | +47,040 | 130,579 → 68,141 | 158,043 → 94,823 |
|  | STAR's | 1.00 | −387,669 | +256,066 | +119,743 | 208,004 → 138,533 | 239,162 → 166,178 |

Capture is read there only where more than a third of what is asked is laid to capture (`gdna_capture_weight`, above), and
only what lies beside gDNA that is known to be there counts for it. All other RNA speaks against it. In the SEQC2 mixtures
without strands that is so at every share tried, from 50 % gDNA up. There 0.9.0 makes a sixth to two fifths of 0.8.3's
gene error, and still calls a third to nearly half of the gDNA RNA.

Strands that are kept only in part repair it in part. The same captured libraries, aligned with STAR, with more and more
of their strands scrambled (absolute error in fragments of 10 million, 0.8.3 → 0.9.0):

| gDNA | strands kept | gDNA error | gene error | transcript error |
|---|---:|---:|---:|---:|
| 5 % | 99 % | 8,249 → 8,840 | 106,297 → 83,256 | 615,686 → 505,506 |
|  | 90 % | 8,567 → 10,538 | 126,607 → 92,364 | 688,142 → 549,934 |
|  | 75 % | 15,274 → 13,472 | 142,439 → 98,128 | 764,357 → 483,396 |
|  | 65 % | 15,402 → 26,943 | 144,278 → 114,131 | 823,860 → 509,863 |
|  | 55 % | 70,352 → 39,723 | 218,444 → 144,700 | 1,010,118 → 569,260 |
|  | 50 % | 154,605 → 17,281 | 213,786 → 148,546 | 1,110,431 → 543,306 |
| 50 % | 99 % | 6,087 → 5,678 | 80,119 → 67,750 | 280,211 → 247,446 |
|  | 90 % | 10,002 → 101 | 90,946 → 77,131 | 311,545 → 276,677 |
|  | 75 % | 16,636 → 20,875 | 109,539 → 90,544 | 314,685 → 270,063 |
|  | 65 % | 38,512 → 39,566 | 131,918 → 113,112 | 414,647 → 343,062 |
|  | 55 % | 129,708 → 80,148 | 172,171 → 158,796 | 504,504 → 399,675 |
|  | 50 % | 639,567 → 283,888 | 307,935 → 243,574 | 593,398 → 535,595 |

In a library that keeps the strand of fewer than 85 % of its fragments, where a fragment tells RNA from gDNA less than
half as well as with perfect strands, calibration looks for two signs of capture. It warns, and sets
`unstranded_capture_warning` in `summary.json`, where it sees either: gDNA piled up at the genes' outer edges, where no
annotated RNA lies, or a capture that is read. The warning changes no
number and does not repair the library, and it can miss one, above all a small panel. RNA that runs past the annotated
gene ends raises the same edges, so an uncaptured library with much of it could be warned about too. Use a stranded
protocol for captured libraries.

**A captured library that is nearly all DNA** cannot teach its strands when it holds only a few spliced reads. It is then
read as unstranded and belongs here. Take the DNA share of such a library for unknown.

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

**Why is `strand_specificity` near 0.5?**
Rigel trains the strand model from annotated spliced fragments only. On a
stranded library it leaves out the junctions that are not genuine RNA: a
splice artifact (genomic DNA the aligner wrote as spliced) reads near 50/50,
and a reversed junction reads the opposite way. A library whose spliced reads do
not prove a strand is read as unstranded at every stage: `strand_specificity`
is then exactly 0.5 and `strand_live` is false. That is so for unstranded
libraries, and for libraries with few spliced reads, such as nearly pure DNA.
Until 0.9.0 the EM still took the lean of the few reads there were. The fit's
numerical settings are `rigel.config.CONSTANTS.junction_fit`, each documented there;
they are not exposed on the CLI.

**How does calibration use strand information?**
The per-strand counts are calibration's own composition signal: gDNA is unstranded, RNA is not, so
a region's strand tilt says how much of its unspliced mass is gDNA, and the count sets how sharp
that reading is. An unstranded or low-count region reads a flat tilt and its composition is then
set by its neighbours and the library-wide gDNA-density prior. There is no strand-mode setting: whether
the protocol preserves strand is decided from the junctions (`summary.json`'s `strand_model.strand_live`).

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
threads, a whole `rigel quant` run at 2 million read pairs takes 2 minutes and peaks at 5.5 GiB. At 81 million it takes 18
minutes and peaks at 24 GiB with the ribosomal genes in the index (17 minutes and 19 GiB without).

**Can I run Rigel on a cluster?**
Yes. Each `rigel quant` is independent. Parallelise at the sample level via
your scheduler; use `--threads` for intra-job parallelism.

**When should I use `--annotated-bam`?**
For read-level inspection, debugging, or assignment validation. It requires a
second BAM pass and adds runtime overhead.

**Does Rigel support single-end reads?**
No: `rigel quant` requires paired-end alignments and stops at the first unpaired record.

**How are whole counts made, and why no per-fragment cutoff?**
In `sample` mode every fragment goes to exactly one transcript (or to gDNA), and the counts come first.
Each EM locus rounds its transcripts' fractional counts (the expected number of fragments each one
produced) so that they still sum to the locus's fragments; a transcript expecting under about half a
fragment gets none. Then each fragment is drawn from its own posterior, favouring the transcripts still
short of their count, and a fragment left with every candidate full is moved along a short chain of
swaps onto the counts. The whole counts therefore equal the fractional counts rounded, whatever the seed
(where no assignment can reach that rounding exactly, every count ends within one of its fractional count);
the seed decides only which fragment goes where, and `--annotated-bam` records that choice read by read.
There is deliberately no cutoff on one fragment's posterior: a minor isoform can hold 0.5 % of every
fragment it shares and still have produced dozens of them, and only its total says it is real.

**Can a transcript's EM component die and never recover?**

Yes. Under the default evidence-based prior, RNA at the floor receives no responsibility where another live component
explains the read, and no share of the prior. The floor is `1e-300` for VBEM and zero for MAP-EM. A transcript can still
have evidence of its own, for example a uniquely explained read. The two plain EM updates determine which components
survive. SQUAREM preserves that support when it extrapolates: a live component the jump would remove is held at half of
what the plain updates left it. With weak evidence the VBEM split can still depend on its coverage-weighted starting
point.
