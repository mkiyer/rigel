# Rigel User Manual

This is the user's reference for Rigel: how to install it, what it needs as input, the five CLI
subcommands (`index`, `quant`, `sim`, `export`, `report`) flag by flag, every output file and its
columns, what the calibration stage produces and its user-facing knobs, and recipes for common
runs. It does not explain the statistical model or why the design is the way it is: the derivations
live in `docs/EQUATIONS.md` and the design and its rulings in `docs/DESIGN.md`. `rigel <subcommand>
--help` is always the authoritative flag list.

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
- **Short-read limits.** Rigel drops a candidate alignment if the two mates together exceed 65,535 aligned
  bases after merging overlaps, 65,535 edits (summed `NM`), or 65,535 soft-clipped bases. A deletion (`D`)
  contributes to the aligned length. A skipped intron (`N`) does not. Check `fragment_stats.hits_rejected.oversized`
  in `summary.json`. Other usable alignments of that pair still count. Raising `max_frag_length` does not
  raise these limits.
- **Multimappers from the alignments present** — a read pair's multiplicity is its usable alignments, whatever its
  `NH` says, and `NH` is read only to find a truncated output: a read pair whose largest `NH` exceeds the records reported for
  a mate was truncated by the aligner, or written in two places in an output that is not collated (counted, and
  warned of: STAR reports every alignment with `--outSAMmultNmax -1`)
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
(STAR 2.7.11b). STAR's defaults give an annotated junction a bonus (`--sjdbScore 2`) and report only the alignments
within 1 point of the best, so a genomic-DNA read that a junction happens to fit can be written spliced with its
contiguous alternative left out, and Rigel never sees it. With these two settings an unspliced reading competes with an annotated splice, every
alignment within 2 points of the best is reported, and Rigel weighs them: expect more read pairs to be multimappers.

Name-sort an existing BAM:

```bash
samtools sort -n -@ 8 -o sample.namesorted.bam sample.bam
```

---

## Quick start

```bash
# Step 1: Build index (once per genome + annotation).
#   --no-mappability opts out of the alignable Zarr store; drop it and pass
#   --alignable-zarr for real genomes (see Mappability below).
rigel index \
    --fasta genome.fa \
    --gtf annotation.gtf \
    --no-mappability \
    -o index/

# Step 2: Quantify
rigel quant \
    --bam sample.namesorted.bam \
    --index index/ \
    -o results/sample/ \
    --threads 8 \
    --seed 42

# Step 3: Inspect outputs
rigel export results/sample/ --format tsv    # optional: feather -> TSV
head results/sample/quant.tsv
cat results/sample/summary.json
```

---

## Commands

Rigel has five subcommands: `index`, `quant`, `sim`, `export`, and `report`.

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
| `--no-mappability` | off | Explicitly opt out of the alignable store (synthetic genomes, stranded-only benchmarks); the unobservable genome is then the FASTA's N runs. Mutually exclusive with `--alignable-zarr`. |
| `--end-tolerance N` | `20` | Multi-exon transcripts whose start and end sites each lie within N bp of another's share one synthetic span, the nascent RNA they model, transitively; no span is made equal to a single-exon transcript within N bp of it (a single-exon transcript is its own nascent RNA) |
| `--config FILE` | — | YAML config: the same keys as these flags, with underscores, at the top level or in an `index:` block. CLI flags override it. See [YAML configuration](#yaml-configuration). |
| `--collapse-duplicate-transcripts` | off | Collapse transcripts sharing identical exon coordinates (keeps the lexicographically-smallest ID; `transcript_aliases` maps each collapsed ID to the one kept). Default: fail with a report. Useful for GENCODE, which has a few byte-identical annotations. |
| `--gtf-parse-mode {strict,warn-skip}` | `strict` | Both modes accept trailing whitespace and join adjacent exons. `strict` fails on malformed records. `warn-skip` warns and skips unparseable lines, reversed coordinates, exons missing required IDs, inconsistent or overlapping exons, unstranded transcripts and transcripts outside the reference. It can recover damaged optional attributes, keeps the longest reference for a gene on multiple references, then drops any gene still on both strands. See [Reference](#reference) for the exact rules. |
| `--feather-compression {lz4,zstd,uncompressed}` | `lz4` | Feather compression for index files |
| `--no-tsv` | off | Skip writing TSV mirrors of index files |

**Index artifacts** (Feather, plus `.tsv` mirrors unless `--no-tsv`):
`transcripts`, `intervals`, `ref_lengths`, `sj`, `transcript_aliases` (`dropped_t_id → kept_t_id` for every
transcript `--collapse-duplicate-transcripts` folded into an identical one; empty otherwise),
`unobservable` (the unobservable genome's runs, see Mappability below), `manifest.json`, and the two
calibration partitions — `regions.feather` (the genome partition into intergenic / intron / exon
pieces) and `edges` (the contiguous and splice-junction boundaries between those pieces). `sj.feather` holds
each annotated junction's transcripts and, on either side, its microhomology (the bases the exon shares with the
intron's far end) and which of its first 32 intron bases the exon across shares. The on-disk format is version 14;
`rigel quant` refuses an index of any other version, so an index built by an earlier rigel is
rebuilt with `rigel index`.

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
| `--em-iterations N` | `1000` | Budget of at least one step. EM runs up to `max(1, N // 3)` accelerated iterations of three updates each. For the Newton modes the budget counts updates per fit. |
| `--sequence-reference FASTA` | off | Report [identical transcript sequences](#identical-transcript-sequences) and bounds for gene counts. |
| `--rna-only-manifest JSON` | off | Experimental post-calibration gDNA exclusion for [external RNA controls](#external-rna-controls). |
| `--em-mode {vbem,map,map-newton,map-sparse}` | `vbem` | `vbem` uses digamma soft updates. `map` runs grouped MAP-EM. Experimental `map-newton` uses nonnegative rates and an objective bound in nats. Experimental `map-sparse` also tests removal of annotated transcripts. |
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
| `--capture-gate {standard,robust}` | `standard` | The experimental `robust` test limits the influence of a single conflicting interval on the capture decision. |
| `--sweep-block-slots N` | `1000` | Calibration's working set: the chain is solved one locus block at a time, the pieces between intergenic regions merged up to this many slots per block. Performance only — the answer is the same for every value; smaller blocks use less memory per sweep. |
| `--intron-departure-prior E` | `0.01` | The intron abundance model's departure prior, strictly between 0 and 1: the probability that a region's gDNA is not at the intergenic background. It caps how far the background can argue against an intron's own strand evidence, and keeps a region the background cannot explain from setting it. A stranded library measures its introns' own value, with `E` as the prior's centre; an unstranded library uses `E`. Raising it toward 1 turns the model off. |
| `--overhang-alpha A` | `0.1` | Per-base overhang penalty in `[0,1]` for a read's bases that no exon of the transcript reads: past its ends, past the exon across a junction, or in an intron the read spans or lies inside. `0` = hard gate, `1` = no penalty. A read that runs into an intron from an exon is priced at the library's own mismatch rate instead, as far as the exon across reaches: each base that exon does not share costs the transcript one mismatch. A library with no mismatch rate (no record carries `NM`, or its `NM` per base is at or past 3/4) prices each such base at this penalty, its gate included. |
| `--pruning-min-posterior P` | `1e-4` | Minimum posterior for candidate pruning, in [0, 1), against the best candidate at the same alignment (a multimapper's alignments are pruned each on its own, so every one stays in the EM). Lower keeps more candidates; `0` disables pruning. |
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
this version of `rigel quant` wrote: a `summary.json` of another schema, or one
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

The report covers alignment fates, fragment composition, the strand model, per-category fragment-length distributions, the split of
the fragments into annotated transcripts, nascent RNA, gDNA (EM) and intergenic
gDNA, calibration's capture answer (the gDNA bulk density and the saturated
level over it), a genome-wide gDNA-density track, and
a searchable gene-expression table, in one offline file.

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
| `calibration_track.feather` | Per-region gDNA solution: `(ref, start, end, count_gdna, count_rna, gdna_density, fraction_gdna)` |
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

The experimental `map-newton` and `map-sparse` modes add `alias_id` and `alias_count` to the annotated transcript
table. They identify numerical ties at this locus in this sample. Each member keeps its own
assigned count, and repeats the first member's transcript ID and the sum for the group.
Ungrouped rows have `.` and zero. Sum `count` for library totals.
For labels without direct evidence, the initial fit shares the starting vote evenly
when the labels always occur together. The fit still uses their separate likelihoods.
For numerically equal effective lengths, a label with a better slope and no weaker
length-adjusted score on any of the other's rows can take its fitted mass before tie
splitting. This transfer alone leaves labels ungrouped. Ties can span genes and
do not imply sequence identity. See [the objective and stopping rule](EQUATIONS.md#15-a-multimappers-places).

A certified fit bounds the loss in the objective across the locus. It cannot bound
the error in a particular transcript's count. For example, reads may distinguish
two starts and two ends without ever linking a start to an end. Different
allocations among the four combinations can explain all the observations equally
well, even when each pair of transcripts is distinguishable. A missing `alias_id`
does not establish that a transcript can be quantified separately.

The Newton modes also report `end_group_id` and `end_group_count`. Two annotated transcripts
are linked if their reference, strand and entire intron chain match and their starts and ends
are each within the index's `--end-tolerance` (20 bp by default). Groups are connected sets
of links. A chain of links can span more than that tolerance. Single-exon transcripts have an
empty chain. Synthetic spans are excluded. Every member repeats the lexicographically smallest
transcript ID and the sum of assigned counts. Singletons get `.` and zero. These sample-independent
labels are computed from the loaded index, with no change to transcript geometry, effective
lengths or gene totals. Similar ends alone cannot prove sequence identity or exchangeability.

With `map-sparse`, Rigel tests whether each eligible annotated transcript can be removed
within a one-nat budget. This is an experimental sensitivity analysis. It can suppress weak
true signal. `evidence_id` and `evidence_count` report the representative and total for a
protected group under joint removal. `removed_by_evidence` marks labels excluded by the
accepted refit. A group can include inactive alternatives and can span genes. A very wide
chain is protected by a work limit. See [§15.5](EQUATIONS.md#15-a-multimappers-places).
Both Newton modes leave `vbem` as the default.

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
| `n_components` | Total EM components in the locus (RNA components plus gDNA if present) |
| `n_equiv_classes` | Number of deduplicated likelihood equivalence classes |
| `ec_total_elements` | Total candidate entries across all equivalence classes (`Σ n_c · k_c`) |
| `max_ec_width` | Maximum candidate count `k` of any equivalence class in the locus |
| `max_ec_depth` | Maximum unit multiplicity `n` of any equivalence class in the locus |
| `map_stop_reason` | In experimental mode, `certified` means the objective bound is at most 0.0001 nats. `iteration_limit`, `stalled` and `stationary` give no such guarantee. `log_space_fallback` delegates to MAP-EM and its SQUAREM stop reason. |
| `map_objective`, `map_gap` | Fitted log objective up to constants and an upper bound on the possible improvement in nats. Unavailable bounds are null. |
| `map_iterations`, `map_backtracks`, `map_us` | Optimizer updates, rejected line-search trials and elapsed microseconds. |
| `map_tied_transcripts`, `map_tie_loss` | Members of numerical tie groups and the net objective loss in nats after dominance transfers and tie splits. A negative loss indicates improvement. |
| `sparse_status` | `removed` accepts a joint refit. `retained`, `inconclusive`, `over_budget`, `work_limit` and `uncertified` keep the full fit. |
| `sparse_seeds`, `sparse_unresolved` | Eligible positive labels and the number of seeds whose individual or joint test stayed unresolved. A locus can also have accepted removals. |
| `sparse_refits`, `sparse_local_tests` | Full restriction attempts and local tests. |
| `sparse_removed`, `sparse_active_removed`, `sparse_grouped` | Excluded labels, initially positive excluded labels and protected group members. |
| `sparse_objective`, `sparse_gap`, `sparse_loss_upper` | Final certified objective, its gap on the selected support and the upper bound on the accepted loss versus the unrestricted optimum, in nats. The first two are null without a certified fit. |
| `sparse_tied_transcripts`, `sparse_tie_loss` | Numerical tie diagnostics for the certified final fit. The `map_` objective, convergence and tie columns describe the unrestricted fit. `map_us` includes all tests. |
| `squarem_rejected_count` | Proposals rejected by the residual safeguard. |
| `squarem_iterations` | SQUAREM iterations executed (capped at `max(1, em_iterations // 3)`) |
| `estep_threads_used` | Worker threads for the E-step. The experimental solver reports the worker budgets for likelihood evaluation and assignment separately in `map_threads_used` and `assignment_threads_used`. |
| `is_mega_locus` | True if scheduled on the multi-threaded mega-locus path |
| `squarem_step_scale_mean` | Mean SQUAREM acceleration step length `α` |
| `squarem_step_scale_max` | Maximum SQUAREM acceleration step length `α` |
| `squarem_backtrack_count` | Number of times the excess step above 1 was halved. |
| `squarem_nonfinite_count` | Number of non-finite entries detected during extrapolation and stabilization. |
| `squarem_grouped_stabilization_fail_count` | Number of non-finite entries in the stabilizing updates. |
| `squarem_stop_reason` | `tolerance`, `iteration_limit` or `not_run` when the experimental solver handled the fit. |
| `squarem_final_delta` | L1 change over the last SQUAREM iteration, including the change in the fraction assigned within the locus when intergenic placements compete. |
| `squarem_incoming_residual` | L1 change in the plain update that produced the accepted state. A rejected proposal uses the second plain update. Null when SQUAREM did not run. |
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
| `iteration_limit_loci` | Number of loci with an `iteration_limit` stop in the selected solver or its EM fallback. A tolerance stop on the last iteration does not count. |
| `map_stops` | With either Newton mode, the number of loci by optimizer stop reason, also available without locus profiles. |
| `sparse_loci`, `sparse_transcripts` | With `map-sparse`, locus status totals and transcript totals for seeds, unresolved seeds, protected members and accepted exclusions. |
| `unstranded_capture_warning` | True when calibration detects capture without usable strand evidence. gDNA can be underestimated. Optional in schema 12, added in 0.8.4. |
| `rigel_version`, `timestamp` | Version and run time |
| `command` | Subcommand, resolved arguments (the BAM, index and output paths absolute), config-file path |
| `configuration` | All resolved pipeline parameters |
| `observable_genome` | The observable genome the run read: what the index's unobservable mask is and where it came from, and the bases a fragment can and cannot be observed on, over the genome and per reference (see below) |
| `alignment_stats` | The alignment records: `total_reads`; `mapped_reads`, `unmapped_reads`, `secondary_reads`, `supplementary_reads`, `duplicate_reads`, `qc_fail_reads`, each the records carrying its flag; and `proper_pairs`, the primary records flagged as a proper pair. A `records` sub-block gives each record one status, summing to `total_reads`: `filtered` (unmapped, QC-failed, or a duplicate when duplicates are skipped), `used` (an alignment of a read pair's placement), `unused` (in a placed read pair but in none of its usable alignments: one the pair rule rejected, one that pairs with nothing, a supplementary record) and `unplaced` (in a read pair withheld or excluded by `--no-include-multimap`). An `sj_strand_tag` sub-block counts the spliced records the scan read (secondary and supplementary included) by what their junction-strand tags gave: `tagged` (a strand), `untagged` (none) and `conflicting` (XS and ts disagree, read as ambiguous), with `invalid` the tag values that were neither `+` nor `-`, each read as absent. `nm_tag` and `nh_tag` count the records without the tag (`missing`) and with it held as anything but an integer (`invalid`), each read as absent (`NM` unknown: 0 in a multimapper's price and left out of the mismatch rate; `NH` 1); `nm_tag.conflicting` counts the alignments whose records disagree on `NM`, each read with the largest |
| `read_pairs` | One outcome per read pair (a read name's records), summing to `total`, decided in this order: `excluded` (every record filtered, as a pair whose mates are both unmapped is); `withheld`, with no usable alignment, by reason: `off_index` when one of its alignments lies on a reference the index does not hold, else `chimeric` when one of its alignments has a mate aligned in pieces, else `unannotated_splice` when one of its alignments is a molecule whose junctions no one annotated transcript holds, else `unpaired`, which `unpaired_by_reason` splits by the furthest check of the pair rule any of its alignments reached (`missing_mate`, `reference`, `strand`, `outward`, `length`, `oversized`); `excluded_by_option` (`--no-include-multimap`: more than one usable alignment); and `placed`, `unique` (one usable alignment) or `multimapping` (more). The report's read-fate bar shows every read pair by outcome |
| `fragment_stats` | The fragments (the placed read pairs): `total`, `genic` and `intergenic` counts; `with_annotated_sj` (the annotated SJ count); a `splice` sub-block with the splice-type breakdown, one count per fragment, a multimapper as one representative hit, preferring one with a candidate, then ascending index reference, start, end, splice class and strand ambiguity (`unspliced`, `spliced_annotated`, `spliced_implicit`; a spliced fragment's junctions are always annotated, and `spliced_annotated` equals `with_annotated_sj`); `hits_rejected`, the pairings of an R1 alignment with an R2 alignment tried and dropped, by reason (`missing_mate`, `reference`, `strand`, `outward`, `length`: the two mates are not one molecule; `oversized` for a hit that exceeds the short-read limits; `contradictory`, `novel_junction`, `unsupported`: no one annotated transcript overlapping both mates holds the junctions it observes; `off_index`: both mates on one reference the index does not hold; `chimeric`: a mate aligned in pieces); `nh_above_reported`, the read pairs whose largest `NH` exceeds the records reported for a mate (a truncated output, whose multiplicity is read from the alignments present); and `mismatch_rate`, the library's mismatch rate read on its unique unspliced alignments (`rate`, `null` with none; `mismatches`, their summed `NM`; `bases`, the read bases aligned by their records that carry `NM`), at which a multimapper's alignments are priced against each other and a read's run into an intron against the transcript that splices it out |
| `strand_model` | `read1_sense` (read 1 on the RNA's own strand: an R1-sense protocol, else R1-antisense), `strand_specificity`, `p_r1_sense`, `n_training_fragments`, the per-junction strand table's QC (`sj`: `n_sj`, `n_observations` and the junctions' depth, `depth_median`, `depth_p90`, `depth_p99`, `depth_max`), `posterior_variance`, `ci_95`; the junction fit behind κ — `kappa` (the spliced reads' sense fraction, `pooled` over every junction and `genuine` over the junctions the three-class fit credits to RNA), `junction_classes` (each class's share — `genuine`, `artifact`, `reversed` — `by_junction` and `by_fragment`; shallow splice artifacts are most of the junctions and few of the fragments; `null` where the strand channel is dead, since the classes are not identified at κ = ½ and `genuine` then equals `pooled`, the κ calibration reads), `strand_live` (whether the protocol preserves strand, the decision calibration's strand channel reads) and `strand_overdispersion` (0, `binomial`, for gDNA and RNA alike); and a `diagnostics` sub-block comparing the all-exonic model (`exonic_all_specificity`, `exonic_all_p_r1_sense`, `exonic_all_n_fragments`) to the spliced-only model (`contamination_gap` — a positive value flags unstranded gDNA contamination) |
| `calibration` | Library-scalar calibration outputs (see below) |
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
    "gdna_capture_weight":        <float>,       // library weight on every capture reading, in [0, 1] (gDNA visibility * RNA-share odds); 0 = no capture read
    "gdna_capture_saturation":    <float>,       // saturated gDNA enrichment over the uncaptured baseline (>= 1; 1 when flat)
    "junction_capture_cap":       <float>,       // the cap on a splice junction's capture over the uncaptured baseline; >= saturation
    "fraction_rna_sense":         <float>,       // sense fraction used by calibration, 0.5 when unstranded
    "n_regions":                  <int>,         // number of calibration regions
    "n_boundaries":               <int>,         // number of contiguous boundaries between adjacent regions
    "n_sj":                       <int>          // number of splice junctions
  }
}
```

`gdna_capture_weight` and `gdna_capture_saturation` are calibration's capture answer, decoupled from the physical
intergenic density `gdna_bulk_density`. Calibration reads capture from the gDNA of the library's genic regions and the
boundaries between them, independent of intergenic sequence:

1. It fits that gDNA by monotone ECM to two negative-binomial regimes: an uncaptured unimodal background
   (`background_size >= 1`) and a captured regime strictly above the background's spread
   (`captured_size <= background_size`).
2. It tests the two regimes against one freely dispersed negative binomial using 3-df Schwarz BIC and dual
   self-normalised Vuong statistics (limiting any single outlier's leverage near `Z ≈ 1`), plus a measurable-background
   guard. If the test fails, no capture is read.
3. Otherwise each region and boundary keeps an efficiency of exactly `1` inside the background's spread and moves
   continuously toward its captured arithmetic posterior mean as evidence grows. No count is a threshold, and no region
   borrows from a neighbour.
4. Every departure from `1` is then raised to the library weight.

`gdna_capture_weight`, in `[0, 1]`, is `D / max(A, T − A)`: the product of the captured-RNA-weighted share of claimed
exons showing at least two gDNA fragments (`D / A`) and the exon RNA-share odds held at 1 (`min(1, A / (T − A))`). A
weight of `1` keeps every reading as it was read, and `0` claims no capture anywhere. The log reports both readings
beside the weight, and where no capture is read it says why. When capture is detected on an unstranded library,
calibration logs a warning because unstranded capture is unsupported (see [Known limitations](#known-limitations)).

Every efficiency and `gdna_capture_saturation` are published relative to the fitted uncaptured background
(`baseline = 1.0`). `gdna_capture_saturation` (`>= 1`) is the saturated fold enrichment over that background: the
captured-RNA-weighted median of `c_r` over claimed exons (50 % breakdown point), raised to the library weight.
Unresolved footprints carry neutral `1`, and where no capture is read (`gdna_capture_weight = 0`), saturation, junction
cap and every efficiency equal `1`. `gdna_bulk_density` is `null` only when the reference has no intergenic opportunity
or fewer than half a deconvolved intergenic gDNA fragment, and does not affect genic capture estimation. The report
shows the intergenic bulk density, capture weight and saturated enrichment descriptively: no pass/fail verdict.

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

A `gdna_capture_saturation` above 1 on a library that was not captured, and a capture reading tempered on a
captured library whose gDNA is thin or whose panel holds a small share of its RNA, are known limitations: see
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

- **Library scalars**, in `summary.json` → `calibration`: `gdna_density_global`,
  `fraction_rna_sense` (the sense fraction used by the solver, 0.5 when the strand channel is off), the physical intergenic gDNA density `gdna_bulk_density`
  (used as the intergenic background rate for multimappers), the library capture weight `gdna_capture_weight`, the
  saturated enrichment over the uncaptured background `gdna_capture_saturation`, and the cap on a splice
  junction's capture, `junction_capture_cap`. The junction fit behind
  κ and the strand overdispersion (0, binomial) are in `strand_model`.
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
- `--capture-gate robust` is an experimental sensitivity analysis for focal amplification.
  A contiguous genic interval can dominate the comparison between one and two count regimes.
  If its negative contributions account for more than half the weighted sum of squared
  log-likelihood differences and it opposes capture overall, the robust test caps their
  contribution to the denominator at the sum of the remaining squares. It keeps the full
  signed likelihood gain, every positive square, and the ordinary BIC and elevation tests.
  The other intervals must independently pass the elevation test. The log records any
  recovered decision. Neither the fitted mixture nor the per-object estimator is refit.
  Use the default `standard` run as a paired control. A recovered decision can improve gene
  totals and worsen isoform estimates. Copy-number changes can still resemble capture.
- `--intron-departure-prior E` (default `0.01`) — the intron abundance model's departure prior. Calibration
  reads every intron's unspliced count against the gDNA law of the library's own intergenic regions, and an
  intron's excess over that background is RNA. `E` is the probability that a region is not at the background
  (a probe's reach, a copy-number change, a mappability gap, unannotated transcription). It caps how far the
  background can argue against an intron's own strand evidence, so a decisive strand reading wins, and it keeps
  an intergenic region the background cannot explain from setting the background.

  A stranded library measures its introns' own value from their strands, with `E` as the prior's centre. The log
  reports it, with the evidence for it over `E` in nats. A value near 1 says the background misreads the library's
  introns, and their strands decide instead. A sparse library reads high this way: where most introns hold less than
  one fragment of the background's gDNA, the background takes each fragment for RNA, and the strands say it is gDNA.
  The intergenic pool always uses `E`. An unstranded library uses `E` for its introns too, and calibration is flat
  across a wide range around the default (within 1 % of its best from `1e-4` to `0.05` on the simulated panels).
  Raising `E` toward 1 flattens the background's evidence and so turns the model off: do that when the library's
  intergenic regions are not a gDNA reference.

  Nascent-RNA protocols (GRO-seq, PRO-seq, TT-seq) need no different value for their intronic RNA, which the
  model reads as RNA either way. Their risk is transcription in the intergenic regions themselves (run-through
  past genes, enhancer RNA). The background's rate is read from the regions' shortfalls, which added RNA cannot
  move, so it holds while some intergenic regions are clean. The log reports the fitted background beside the
  naive pooled rate and the number of regions at the background: a fitted rate far below the pooled one, or few
  regions at the background, says the intergenic regions carry RNA, and if nearly all of them do, raise `E`
  toward 1.

`CalibrationConfig.sweep_logodds_step` sets the spacing of the log-odds grid for transferring evidence
and estimating the probability of no RNA. A concentrated posterior can fall between grid points, so
Rigel refines its median and uncertainty on a smaller interval. A sharp incoming message can still
be underresolved on the original grid. See [§9 of the equations](EQUATIONS.md#9-priors-on-a-grid).
The step is a Python setting. `--sweep-block-slots` controls the memory budget without changing the result.

Every fixed number the code reads — the numerical methods' settings, the QC thresholds and the resource
budgets — is in `rigel.config.CONSTANTS`, by component, each documented with why it has its value. They are
not user-configurable.

### When to suspect calibration is misfiring

- A high `fraction_gdna` in `summary.json` → `quantification` on a presumed-clean library, or an
  implausible `gdna_density_global`, usually means the strand signal is weak (near-unstranded
  data), so the solve is leaning on the prior. Inspect `strand_model.strand_specificity`.
- Heavy nascent RNA in `nascent_quant.feather` for a short-fragment library is usually
  an identifiability limit within that locus rather than a calibration error.

---

## Snakemake integration

A typical pipeline aligns (STAR, HISAT2 or minimap2), name-sorts the BAM, builds the Rigel index
once, and runs `rigel quant` per sample. The Snakefile below does the last three; every flag it
uses is documented in [Commands](#commands).

```python
# Snakefile — config.yaml supplies samples, genome_fasta, genome_gtf, rigel_index,
# and optionally alignable_zarr (else the index is built with --no-mappability)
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
In 0.8.3 use one thread to keep the scanner's addition order stable. The 0.8.4 candidate
preserves the serial order in parallel. The 0.9 development scanner sums the same deposits
exactly, and the solver orders its inputs before drawing assignments. Test repeatability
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

### From 0.8.3 to the development builds

- **Preserve completed runs.** Choose a fresh run directory and, when requested, a new annotated BAM
  for each version. Keep the original BAM and seed. For comparisons across versions record the actual
  thread count, assignment mode, solver and iteration budget. See [TESTING.md](TESTING.md) for checks.
- **Index and summary.** The 0.8.4 candidate and 0.9 development builds retain index format 14
  and summary schema 12. Existing format-14 indexes can be reused with unchanged inputs and options.
  Regenerate scan caches and oracle partitions after a scanner change. Read optional fields by name.
  A summary with no iteration-limit field predates that diagnostic.
- **Numerical compatibility.** At fixed read order the 0.8.4 candidate targets the serial 0.8.3
  estimate. The 0.9 scanner accumulates fractional weights exactly and revises splice handling.
  The 0.9 solver sorts units within each locus and safeguards acceleration. Small floating-point
  changes or a new interpretation of an alignment can change a split between weakly identified
  isoforms. Compare both transcripts and genes.
- **Defaults.** The 0.9 development CLI keeps `vbem`, 1,000 updates, `sample` and the `standard`
  capture test. Use `--assignment-mode fractional --emit-locus-stats` when comparing estimators.
  Treat `map-newton`, `map-sparse`, `--capture-gate robust` and `--rna-only-manifest` as experiments.
  Optional group totals repeat on each member row. Sum the ordinary `count` column to recover
  the library total for an annotated target set.

### From 0.8.2 to 0.8.3

- **Index format `13 → 14`:** `sj.feather` now stores junction microhomology metadata ([issue #117](https://github.com/mkiyer/rigel/issues/117)). Rebuild every index with `rigel index`. Build new format-14 indexes into **fresh versioned directories** rather than rebuilding in-place over a shared directory with active readers across NFS hosts.
- **Summary schema `11 → 12`:** `summary.json` increments `schema_version` to `12`. Retain an older Rigel environment if you need to re-render HTML reports from archived schema-11 runs.
- **Shared and read-only output directories.** `quant`, `report` and `export` coordinate through the persistent regular
  file `.rigel.lock`. On NFS, verify cross-client file locks on the deployment mount. Keep the lock in place. `rigel quant`
  checks existing directories and acquires the lock **before loading the index**. Refused legacy directories
  remain untouched. `rigel report` and `rigel export` support read-only run directories (with or without
  `.rigel.lock`) when writing to a writable external `-o` destination. They refuse symlink and non-regular locks.

### Running concurrent jobs and recovering interruptions

- **Concurrent jobs.** Give each sample, job and array task a distinct `-o`. In 0.8.4 a conflicting command
  exits immediately with an error. If another job creates a new `quant` destination during index loading, the
  run also stops. A later rerun into a completed directory still replaces its results.
- **Shared indices.** From 0.8.4 the index also uses `.rigel.lock`. Multiple jobs can load it together.
  Give readers access to the lock file. Finish any build before starting jobs with older Rigel versions.
  A legacy directory without a lock file must stay immutable when readers cannot create the file.
- **Interrupted writes.** On filesystems that support hard links, Rigel links each temporary product to a hidden `.rigel-stage-*` entry while `quant` writes it. Both names
  share one copy. A retry under the same writer lock can reclaim a verified pair left by a killed
  writer. For a separate annotated BAM, request the same `--annotated-bam` path on the retry.
  Unpaired files, older temporary files and files left outside the linked write interval need manual
  review. Keep the lock and both links intact. Avoid deleting by wildcard.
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

## Opt-in repository utilities

### Building genome-agnostic rRNA gene models (`scripts/build_rrna_gtf.py`)

Standard gene annotations (such as GENCODE) omit 45S ribosomal DNA repeats, so unmodelled rRNA fragments can be booked as genomic DNA ([issue #122](https://github.com/mkiyer/rigel/issues/122)). The repository ships an **opt-in**, genome-agnostic standalone script `scripts/build_rrna_gtf.py` (not installed as a `rigel` CLI subcommand) that maps user-supplied rRNA reference sequences (for example, NCBI GenBank 45S / 18S / 5.8S / 28S rDNA FASTA records) to any reference genome FASTA with `minimap2`, emits a GTF plus provenance `.manifest.json`, and optionally merges it into a base GTF ready for `rigel index --gtf`:

```bash
python scripts/build_rrna_gtf.py \
  --genome genome.fa \
  --rrna-fasta rrna_refs.fa \
  --gtf annotation.gtf \
  --supplement-out rrna_models.gtf \
  --output annotation_with_rrna.gtf
```

- **External dependency:** Requires `minimap2` on `PATH` (or via `--minimap2`).
- **Operational hardening:** Streams the genome FASTA in bounded 64 KiB blocks regardless of line wrapping, validates unique contig identifiers and PAF rows, refuses output path collisions (including against `--minimap2`), and uses hard-link backups with transactional rollback on partial publish failure.
- **Real-data caveats (measured on deep total RNA, 81 M pairs):** Modelling 45S rDNA moves unmodelled rRNA and antisense pileups out of gDNA, and the unperturbed library still stands down (`gdna_capture_weight = 0.0`). However, because 45S rRNA exons hold very large RNA mass, adding de novo 45S models narrows the library test's margin on deep total RNA (`Z_Vuong = 6.36` vs threshold `6.60`), and removing the top 5–15 mitochondrial/pseudogene gDNA outliers flips the library test on (`w ≈ 0.80`) with over half of claimed RNA on a single 45S exon. Treat de novo rRNA models as an opt-in reference decision and inspect `gdna_capture_weight` on uncaptured libraries.

---

## Known limitations

Rigel 0.8.3 ships with the accuracy summary and limitations below. Unless an entry says otherwise, each was measured on simulated libraries with known truth (`82` development conditions combining `74` shared cluster draws and `8` panel/low-gDNA draws, plus `10` repeated-validation draws, paired A/B within every row, one thread with fractional assignment, equivalent to `rigel quant --threads 1 --assignment-mode fractional`):
- a ladder of gDNA levels from none to 98 %;
- stranded and unstranded;
- with and without hybrid capture;
- aligned both by the simulator and by STAR at the recommended settings ([Input requirements](#input-requirements)).

The numbers show the size of an effect on those libraries, not a promise about yours. The simulated libraries draw about a fifth of their RNA from nascent RNA, against about 4 % in a typical library, so an error that moves nascent RNA is larger there than in most real data. Each limitation links to its GitHub issue, where the measurements are recorded and the work continues.

Where an entry counts fragments, a pool's error is its estimate minus its truth (signed), for each of the three pools (gDNA, nascent RNA, annotated RNA), followed by gene absolute error (`Σ|est − truth|`) and transcript absolute error (`Σ|est − truth|`). Strata are always reported separately and never pooled.

### Summary against released `v0.8.2`, `v0.7.1`, and development `main` (`r2`)

Direct same-BAM comparison against released **`v0.8.2`** and **`v0.7.1`** (Bar 5) on the 24 genome-wide core rows (`ladder` + `star` + `flgap`, `gDNA ≥ 5 %`, pinned `rigel quant --threads 1 --assignment-mode fractional`):

| Stratum (`N`) | `Δ` gene vs `v0.8.2` | `Δ` tx vs `v0.8.2` | Wins vs `v0.8.2` (gene / tx) | `Δ` gene vs `v0.7.1` | `Δ` tx vs `v0.7.1` | Bar 5 vs `v0.7.1` |
|---|---:|---:|---:|---:|---:|---:|
| Stranded, no capture (`8`) | −7,695 | −30,009 | 5 / 8 · 5 / 8 | −356,752 | −1,107,618 | 8 / 8 · 8 / 8 |
| Stranded, captured (`8`) | +15,034 | +66,135 | 3 / 8 · 3 / 8 | −917,402 | −3,017,923 | 8 / 8 · 8 / 8 |
| Unstranded, no capture (`8`) | −17,747 | −65,662 | 4 / 8 · 5 / 8 | −752,260 | −3,682,386 | 8 / 8 · 8 / 8 |

- **Versus `v0.7.1` (Bar 5):** `0.8.3` beats `v0.7.1` on **24 / 24** core rows for both genes and transcripts.
- **Versus tagged `v0.8.2` (additional small-reference rows & pre-NPMLE proxy):** On the 8 small-reference stranded capture-ON rows, direct tagged `v0.8.2` comparison moves `+3,553 (+5.6 %) / +146,082 (+10.3 %)` (`−1,691 / −29,476` vs `r2`). Across all 33 stranded capture-ON development rows, the pre-NPMLE development baseline proxy (`pre_npmle → 0.8.3`, not a direct tagged `v0.8.2` run on all 33 rows) moves `−427,806` gene / `−2,038,072` tx (`−374,413` gene / `−1,547,868` tx on the 50-gene panel, driven primarily by `main`'s binomial strand term `8b65f1e7`; omitting both small panels moves `−50,014` gene / `−971,007` tx, and `−632,136` tx vs `r2`).

Development breakdown against interim `main` (`r2`, 82 development libraries, per-stratum fragment sums):

| Stratum (`N`) | gDNA pool (`r2 → 0.8.3`) | nascent pool (`r2 → 0.8.3`) | annotated pool (`r2 → 0.8.3`) | `Δ` gene error | `Δ` transcript error |
|---|---:|---:|---:|---:|---:|
| Stranded, no capture (`19`) | −185,127 → −185,667 | −2,016 → −1,597 | −83,409 → −83,288 | −587 | −6,168 |
| Stranded, captured (`33`) | −14,501 → −35,234 | −231,548 → −252,417 | +220,560 → +262,162 | +3,358 | −1,007,158 |
| Unstranded, no capture (`15`) | −140,534 → −140,998 | −45,978 → −46,950 | −82,962 → −81,526 | −3,247 | −4,009 |
| Unstranded, captured — deferred (`15`) | −3,503,155 → −3,516,165 | +2,740,732 → +2,672,285 | +736,792 → +818,251 | +58,292 | −5,861 |

**Booked gDNA decomposition:** The two-component capture reader runs strictly after calibration's final sweep and leaves booked gDNA `k_r` and `k_b` bit-identical (`92 / 92` exact match, `max |Δ| = 0`). Calibration's booked gDNA changes only from issue #135's blinded cross-capture transfer and 3-state provenance (`0.0` change on all `30 / 30` unstranded libraries; `−2,303` fragments on stranded capture-OFF and `−36,072` on stranded capture-ON), moving per-object calibration error toward truth (`−4,915` fragments across stranded capture-ON Bar 1 rows).

On live calibration-only runs of `16` real libraries grouped by protocol cohort (no ground truth):
- **Uncaptured total RNA (K562, 2 M and 81 M read pairs):** both read `gdna_capture_weight = 0.0000`, `gdna_capture_saturation = 1.0` (`81 M` fell from `0.6118` on `r2`, fixing [issue #121](https://github.com/mkiyer/rigel/issues/121); `2 M` fell from `0.0719`).
- **Captured cfRNA cohort across depth/enrichment quantiles (11 libraries):** the 3 strongly enriched libraries read `gdna_capture_weight = 0.987–1.000` (`saturation = 1,795–12,614`, vs `1.000` and `4,022–14,403` on `r2`); the 8 weakly enriched libraries now stand down to `0.0000` (`0.013–0.115` on `r2`, each failing `Z_elev ≤ 5.6 < 6.55`).
- **Captured-DNA / RNA dilution series (VCaP, 1 %, 10 %, full depth):** 1 % depth stands down to `0.0000` (`0.0056` on `r2`, `dLL = 0.0`); 10 % reads `0.751` (`sat 105`, vs `0.904 / 267` on `r2`); full depth reads `0.963` (`sat 391`, vs `1.000 / 529` on `r2`).

### Every library

**Rigel quantifies only the RNA the annotation holds**
([issue #12](https://github.com/mkiyer/rigel/issues/12)). Three things happen to RNA the annotation leaves out:
- an unspliced fragment no annotated transcript can explain is booked as genomic DNA;
- a read pair requiring a splice that no single annotated transcript supports is withheld
  (`unannotated_splice` under `read_pairs` in `summary.json`). After 0.8.3, if the junctions are known and
  microhomology permits a valid contiguous molecule, Rigel can count that molecule even when the far mate
  lies beyond the transcript's end.
- the transcripts that remain absorb part of the rest.

With a lncRNA left out of the annotation, more than half of its RNA was booked as gDNA, and the error on the genes
left in rose 1.4–3.0 times. Use the most complete annotation you can.

**A nascent span's own count is not identifiable when spans overlap**
([issue #13](https://github.com/mkiyer/rigel/issues/13)). Spans whose ends lie within `--end-tolerance` are one span.
Spans that overlap with ends further apart stay separate, and the EM cannot tell them apart, so it can put a family's
nascent RNA on any one of them. Read nascent RNA per gene, or per family of overlapping spans (Overlapping spans,
under `nascent_quant`).

**Near-identical transcripts can share nearly all their evidence**
([issue #34](https://github.com/mkiyer/rigel/issues/34)). Small changes in the evidence or the iteration
budget can shift substantial counts between isoforms. A split can also affect genes when the copies
belong to different genes. Compare the group total and the individual estimates. Extending the VBEM
budget can increase error even when the fixed-point residual decreases.

Check `iteration_limit_loci` in `summary.json`. For individual loci run with `--emit-locus-stats`.
In `locus_stats.feather`, use `squarem_stop_reason` to distinguish `iteration_limit` from `tolerance`.
The last allowed iteration can still meet tolerance. With either experimental Newton mode, check
`map_stop_reason` first. A certified fit bounds the remaining improvement in its objective. Several
different allocations of the same reads can still attain that objective.

**A gDNA read the aligner splices counts as RNA** ([issue #140](https://github.com/mkiyer/rigel/issues/140)). A spliced
fragment is certified RNA. An aligner can splice a genomic-DNA read without also reporting its contiguous alignment.
Where the read's bases beyond the junction lie within the junction's microhomology, they are also the intron's, and
Rigel reads the read contiguous itself ([issue #117](https://github.com/mkiyer/rigel/issues/117)); past it, Rigel reads
it as RNA. At the recommended STAR settings STAR reports both. On the simulated libraries, before issue #117, such reads
were under 0.11 % of the gDNA called RNA. Their share of real STAR output has not been measured.

One real library aligned by STAR was measured against Rigel without issue #117: a whole-genome mix of exome DNA and RNA
(VCaP, 20 million RNA and 5 million DNA read pairs). On it:
- **the DNA read pairs with an alignment Rigel reads as spliced at an annotated junction** fall from 8,881 to 1,275,
  and those of them called annotated RNA from 1,226 to 747;
- **over all 4.9 million DNA read pairs,** 7,678 more are called RNA (0.16 %): 790 more annotated, 6,888 more nascent;
- **the gDNA estimate falls** 13,310 fragments (0.27 % of the DNA).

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
locus is also the one that most often reaches the iteration cap in these runs. The experimental
Newton modes can propagate information across linked groups in one step when the graph is sparse.
They still fit one gDNA rate. Use `map_stop_reason` to check convergence. The accuracy cost of
pooling regions with different local gDNA rates remains uncertain.

**The capture fit adds to calibration's time** ([issue #118](https://github.com/mkiyer/rigel/issues/118),
[issue #134](https://github.com/mkiyer/rigel/issues/134)).
Calibration fits the two-component capture law by monotone single-start ECM to `1e-8` relative log-likelihood tolerance
(budget `1,024` steps; `1` to `158` steps observed across all `82` simulated and `16` real libraries, replacing the
earlier 64-level grid that took up to `2,853` steps). Sharing one RAII per-fit native thread pool (`CaptureLawPool`,
[issue #133](https://github.com/mkiyer/rigel/issues/133)) makes the reader `1.08×–1.74×` faster at 8 threads on real
whole-genome libraries (`17.8 s` on full-depth VCaP and `73.2 s` on 81 M-pair K562 in back-to-back 8-thread benchmarks;
`299 s` total across all 82 simulated libraries on 1 thread). Calibration's binomial strand term adds `11 %` to `28 %` to
calibration wall time at 12 threads on the simulated libraries.

**Zero-gDNA controls pass capture-reader neutrality but still book residual upstream gDNA**
([issue #131](https://github.com/mkiyer/rigel/issues/131)). Across all `16` simulated `0 %`-gDNA controls (`14`
development + `2` repeated validation), the capture reader is exact neutral (`gdna_capture_weight = 0.0`,
`gdna_capture_saturation = 1.0`, every efficiency `1.0`, and `em_effective_length == effective_length`). Final estimated
gDNA remains non-zero (`19` to `8,822` fragments across the development controls) due to upstream mechanisms independent
of capture: dual-strand overlap regions on the simulator's alignments (`101–561` fragments on the ladder), STAR
paralog/repeat/pseudogene unspliced mis-alignments (`1,184–5,093` fragments), and synthetic test-chromosome shadow loci.

### Libraries without capture

**Single-exon expression in highly contaminated, unstranded libraries.** A single-exon transcript cannot supply
a splice junction of its own. In an unstranded library, a small amount of genuine RNA at such an exon can fit
the local gDNA level. Rigel can then assign its unspliced count entirely to gDNA. In the simulated 98% gDNA
library without capture this increased the sum of absolute gene-count errors from about 9,600 to 11,600
fragments compared with 0.8.0. A zero at such a gene can reflect this detection limit.

**A library without capture can read a little capture it does not have**
([issue #1](https://github.com/mkiyer/rigel/issues/1)). Rigel takes an unspliced fragment for genomic DNA wherever the
annotation has no RNA to give it to:
- past a transcript's annotated end;
- in intergenic space;
- on a gene's other strand;
- at the second copy of a duplicated gene, when the aligner reports the read at both.

On a stranded library, calibration reads the two strands of each such place. Genomic DNA lands on both strands
evenly, so what one strand holds beyond the other is not counted as genomic DNA. What both strands hold is still
counted, and so is all of it on an unstranded library.

Where such fragments are dense, they stand above the background as a level of genomic DNA, which is what capture
looks like. STAR's alignments make such places at exon boundaries: a multimapper's overhang past a transcript's end,
or a spliced read run 1–3 bases into the intron. A few hundred such places look like a small capture panel in every
gDNA count. What tells them from one is the library's RNA: capture enriches RNA where it enriches gDNA, so
`gdna_capture_weight` falls toward 0 where the capture the gDNA claims leaves the library's RNA elsewhere. The weight
holds the false reading down without removing it.

On simulated stranded libraries without capture, of 10 million fragments, aligned by STAR (Armis2's draw), the
two-component reader now stands down completely (`gdna_capture_weight = 0.0000` on every row, closing
[issue #139](https://github.com/mkiyer/rigel/issues/139)):

| gDNA | `gdna_capture_weight` | gDNA pool | nascent pool | annotated pool | gene error | transcript error |
|---|---:|---:|---:|---:|---:|---:|
| 0 % | 0.0000 | +3,689 | −959 | −7,108 | 25,911 | 186,280 |
| 5 % | 0.0000 | −10,786 | +3,077 | −4,883 | 22,241 | 174,957 |
| 50 % | 0.0000 | −79,973 | −2,544 | −4,213 | 18,307 | 116,399 |
| 98 % | 0.0000 | −144,543 | −19,964 | −1,743 | 7,224 | 25,100 |

Every other simulated library without capture (simulator alignments and STAR alignments, stranded and unstranded) also
reads `gdna_capture_weight = 0.0000`, with one exception: the uneven-gDNA / copy-number control at `5 %` gDNA
(`0.1269` development, `0.1516` repeated validation; see Uneven gDNA and copy-number variation below).

**Deep uncaptured total RNA and unmodelled rRNA repeats** ([issue #121](https://github.com/mkiyer/rigel/issues/121),
[issue #122](https://github.com/mkiyer/rigel/issues/122)). With the self-normalised Vuong library test, real uncaptured
total RNA (K562) now stands down at `gdna_capture_weight = 0.0000` at both 2 million and 81 million read pairs (down
from `0.0719` and `0.6118`), and passes all 6 leave-top-`N`-out (`N ∈ {1, 5, 15}`, gDNA and RNA) leverage checks without
rRNA models. Ribosomal RNA still lacks 45S gene models in standard GENCODE annotations, so its fragments remain booked as
gDNA unless you add rRNA models with `scripts/build_rrna_gtf.py` (see
[Opt-in repository utilities](#opt-in-repository-utilities) for the leave-top-5 gDNA leverage caveat when 45S models are
added).

**The sparse introns of an unstranded library** ([issue #82](https://github.com/mkiyer/rigel/issues/82)). Rigel reads
an intron's gDNA against the library's own intergenic gDNA level. Where that level predicts under one fragment for the
intron, every fragment the intron holds looks like an excess, so some gDNA there is booked as nascent RNA. On a
stranded library the introns' own strands correct this. On an unstranded library nothing does.

On a shallow simulated unstranded library (11,700 fragments), 1.2 % of the gDNA moved to nascent RNA, and up to 4 % on
one row. None moved to annotated RNA.

### Captured libraries

**Calibration at modest gDNA contamination** ([issue #91](https://github.com/mkiyer/rigel/issues/91)). On the stranded
5 % gDNA capture simulation, calibration's per-object error above the chance floor is **9.70 %** of the library's true
gDNA (`(84,231 − 35,709) / 500,004`, improved from `10.23 %` on `r2` with the combined reader and transfer changes,
still above the 5 % target). At some intron–exon boundaries with an RNA excess visible in the simulation truth,
calibration assigns too much to gDNA. Aggregate library totals can conceal errors in both directions.

**Capture tighter than the background's regional scatter (`φ_bg ≤ φ_c`).** The two-component capture law constrains
`captured_size ≤ background_size` (`φ_c ≥ φ_bg`), reflecting the physical model where a captured object's gDNA density
is its template level times its capture efficiency. Where capture is tighter than the background's own regional scatter
(for example, saturating baits with little efficiency scatter), the fitted background anchor drops and per-object
efficiencies read high (about `2×` high at a `3×` true fold in synthetic no-scatter tests). On real captured libraries,
`φ_c` sits on its floor on full-depth VCaP (`background_size = captured_size = 1.405`) and within `0.1 %` of it at 10 %
VCaP (`2.925` vs `2.924`), while remaining well above the floor on active cfRNA libraries (`1.15×–35.95×`). A relaxed
dispersion floor (`φ_c ≥ φ_bg · ρ_bg / ρ_c`, which keeps the large-count log-likelihood-ratio slope nonnegative without
enforcing global monotonicity at all opportunities) remains under evaluation.

**Within-gene effective-length dispersion (Bar 3).** On the within-gene measure from `ruler_vs_truth.py --scale`
(`width_step = 1`), both `g00` controls keep exact `em_effective_length == effective_length` and three captured
conditions improve over `r2` (`ladder/g05` `0.0791 → 0.0710`, `ladder/g98` `0.0363 → 0.0357`, `lowg/g003`
`0.3419 → 0.3094`), while four captured conditions show small increases (`ladder/g50` `+0.00212`, `test/g05` `+0.00146`,
`test/g25` `+0.00013`, `test/g50` `+0.00006`).

**Capture is read from gDNA alone** ([issue #89](https://github.com/mkiyer/rigel/issues/89)). Rigel reads hybrid-capture
enrichment from the gDNA the probes pulled down. With no gDNA, or too little to measure where the reads are,
`gdna_capture_weight` falls to 0 and no capture is read. The transcripts of a captured library are then as wrong as
with no capture model, part of its nascent RNA is booked as annotated RNA, and its genes hold. In the simulated
stranded captured libraries of 10 million fragments, 212,000 to 224,000 of them nascent RNA:

| gDNA | gDNA fragments | `gdna_capture_weight` | gDNA pool | nascent pool | annotated pool | gene error | transcript error |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 % | 0 | 0.0000 | +181 | −83,725 | +83,543 | 201,954 | 786,856 |
| 0.1 % | 10,000 | 0.0000 | −7,133 | −79,834 | +86,967 | 205,606 | 789,862 |
| 0.3 % | 30,000 | 0.8368 | −8,804 | +10,507 | −1,703 | 125,951 | 1,441,956 |
| 0.5 % | 50,000 | 0.8989 | −5,167 | −10,246 | +15,413 | 101,867 | 965,151 |
| 1 % | 100,000 | 0.9441 | −304 | −19,741 | +20,045 | 69,456 | 755,868 |
| 5 % | 500,004 | 0.9878 | +8,500 | −25,006 | +16,506 | 58,512 | 501,101 |

At 0.1 % gDNA transcript error is 789,862 fragments with or without capture, and gene error, 205,606,
is above what 0.7.1 reads on this library (176,340 on another draw of it). By 1 % gDNA transcript error (`755,868`) is
now below reading no capture (`815,262`).

On STAR's alignments of the same libraries, issue #117 books more of the nascent RNA as annotated:
- **at 5 % gDNA,** the nascent pool's error goes from −14,035 to −21,206 fragments and the annotated pool's from
  +4,061 to +12,528;
- **at 50 % gDNA,** the nascent pool's goes from −450 to −11,243 and the annotated pool's from −1,325 to +11,262.

Transcript error falls 3,647 and 13,150.

**Uneven gDNA and copy-number variation** ([issue #132](https://github.com/mkiyer/rigel/issues/132)). A region's gDNA
density is the product of its copy number and its capture efficiency, and gDNA alone cannot separate the two without
probe coordinates, which Rigel does not take.

Without capture, the reader asks whether one unevenly spread background explains the library's gDNA, and where it does,
no capture is read. On the simulated uneven-gDNA / copy-number control (`1.17` million fragments), `25 %` gDNA reads
`gdna_capture_weight = 0.0000` on both development and repeated-validation draws, while `5 %` gDNA triggers a false partial
activation on both seeds (`0.0000 → 0.1269` development, `0.1066 → 0.1516` repeated validation; `+19,260` and `+13,042`
transcript fragments on same-build neutral substitution). Oracle-gDNA substitution
confirms the activation comes from upstream gDNA booking under CNV rather than the reader alone. Discrete synthetic
copy-number segments (`0.5×–4×`) and focal amplifications without capture can also read weights of `0.42–1.00`.

Comparisons with disabled capture below hold the solver fixed and set the effective capture factors to one.
Under capture, uneven gDNA is read as part of capture: gene error improves substantially over disabled capture
(`−20,204` at `5 %` and `−78,982` at `25 %` development; `−23,866` and `−97,340` repeated validation), while unequal exon
prices raise transcript error (`+333,491` at `5 %` and `+169,613` at `25 %` development; `+447,675` and `+328,461`
repeated validation):

| gDNA | gDNA pool | nascent pool | annotated pool | gene error | transcript error |
|---|---:|---:|---:|---:|---:|
| 5 %, uneven | +588 | +8,558 | −9,147 | 11,537 | 455,582 |
| 5 %, even | +1,044 | −106 | −939 | 3,967 | 88,528 |
| 25 %, uneven | +2,712 | +21,103 | −23,814 | 29,966 | 360,522 |
| 25 %, even | +784 | +402 | −1,185 | 5,877 | 87,660 |

The even rows are the same reference and probes with evenly spread gDNA (Armis2's draw; the uneven rows are the
laptop's reads).

**Shallow captured libraries lose gDNA to RNA** ([issue #23](https://github.com/mkiyer/rigel/issues/23)). In a
shallow library most genomic DNA sits in regions that hold one or two fragments, and a region that small says almost
nothing about its own composition. Calibration reads those regions against a gDNA density it learns from the library.
In the shallow captured libraries tested, that density collapsed toward no gDNA, so calibration booked much of the
shallow gDNA as RNA. The EM weighs calibration's count as heavily as its own data and follows it part of the way. Most
of the gDNA it loses goes to nascent RNA and some to annotated RNA. On the one real shallow library tested, this
release reads worse than 0.7.1 did.

The real mix combined exome-captured DNA and stranded RNA libraries. About a quarter of its pairs came from the
DNA preparation. A pair's name identifies its source library. These sources can produce identical unspliced
alignments, and the RNA preparation can contain gDNA. On name-based subsamples (fractional EM), counting each read pair
by its source library and annotated-BAM class:

| Depth | Scored pairs | Estimated gDNA fraction (truth ~0.25) | DNA called gDNA | DNA called nascent RNA | DNA called annotated RNA | RNA called gDNA |
|---|---:|---:|---:|---:|---:|---:|
| 1 % | 186,984 | 0.158 | 25,529 (54.6 %) | 14,958 (32.0 %) | 6,015 (12.9 %) | 2,612 (1.9 %) |
| 10 % | 1,870,319 | 0.215 | 360,970 (76.7 %) | 78,824 (16.7 %) | 28,864 (6.1 %) | 34,024 (2.4 %) |
| Full | 18,703,564 | 0.263 | 4,431,936 (94.1 %) | 41,854 (0.9 %) | 212,958 (4.5 %) | 485,429 (3.5 %) |

Simulated stranded captured libraries show the same collapse at 11,700 fragments: 40 % of the gDNA is read at 5 %
gDNA, and 32 % at 1 %. At 117,000 fragments they hold (102 % and 111 %). Simulated libraries without capture hold at
both depths, and no real library without capture has been measured shallow.

**Where gDNA is sparse under capture, the isoform split is noisy**
([issue #83](https://github.com/mkiyer/rigel/issues/83), [issue #119](https://github.com/mkiyer/rigel/issues/119)).
Rigel reads each region's capture from its own gDNA, and from no neighbour's. At 5 % gDNA a typical captured region
holds about three gDNA fragments, so its reading is noisy, and the split between isoforms that share most of their
exons follows that noise. A short exon region that holds no gDNA of its own reads `1` even between captured
neighbours, and the fit of `junction_capture_cap` prices it as uncaptured (issue #119). On the simulated stranded
captured libraries at 5 % gDNA, of 10 million fragments, that raised transcript error by 21,810 fragments on the
simulator's alignments and by 34,805 on STAR's, against a reader that decided capture once for the library; gene error
moved by −5,542 and +2,164. On this release, transcript error there is `501,101` fragments on the simulator's alignments
and `618,452` on STAR's, and gene error `58,512` and `106,385`. Read the isoform results of a captured library at low
gDNA with care: `count_unambig` shows how much of a transcript's count rests on its own fragments.

**Between 0.1 % and 0.5 % gDNA under capture, transcript error can exceed reading no capture**
([issue #83](https://github.com/mkiyer/rigel/issues/83), [issue #135](https://github.com/mkiyer/rigel/issues/135)).
Across the transition between trace gDNA (where capture stands down) and 1 % gDNA (where probed exons hold enough gDNA
to resolve reliably), per-exon efficiencies are read from a fragment or two of gDNA apiece. In the simulated stranded
captured libraries tabulated above, transcript error is `1,441,956` fragments at `0.3 %` gDNA against `798,331` with
capture not read, and `965,151` at `0.5 %` gDNA against `798,188`. By `1 %` gDNA transcript error (`755,868`) is now
below reading no capture (`815,262`), and at `5 %` gDNA it is `501,101` against `865,081`. Gene totals and the
annotated pool gain across the entire band: gene error is `125,951` against `209,961` at `0.3 %`, `101,867` against
`218,646` at `0.5 %`, and `69,456` against `231,696` at `1 %`.

**A splice junction's price follows the gDNA beside it.** An RNA fragment that leaves an exon across a splice junction
is priced at the junction's own capture level, which is read from the gDNA beside it. Where that reading is false or
thin, the isoform split pays. When this pricing was introduced, it raised transcript error by 9.8 % on a STAR-aligned
unstranded library without capture at 5 % gDNA, and by 7.7 % on a stranded captured library at 0.1 % gDNA.

**Two stranded captured libraries at 50 % gDNA over-call annotated RNA**
(residual after [issue #76](https://github.com/mkiyer/rigel/issues/76)). Summed over loci, Rigel calls more DNA or
nascent RNA annotated than 0.7.1 did in two tested libraries, although its total per-locus, gene and transcript errors
on both are lower than 0.7.1's:
- on STAR's alignments, +17,396 over and −3,650 under across loci (net +13,746, L1 21,045) against 0.7.1's +9,564
  over and −19,883 under (net −10,319, L1 29,448), with total gene error 86,306 against 0.7.1's 293,623;
- where the RNA's fragments are longer than the gDNA's, +5,778 over and −4,803 under across loci (net +974, L1 10,581)
  against 0.7.1's +2,567 over and −29,994 under (net −27,427, L1 32,561), with total gene error 25,680 against 0.7.1's
  80,538.

On the other stranded captured libraries tested at 5 % gDNA and above, it over-calls less than 0.7.1.

**The probes must bind where the annotation puts them** ([issue #3](https://github.com/mkiyer/rigel/issues/3)).
Capture is read per region of the annotation. A probe can also bind sequence the annotation does not separate: an
exact copy of its target in an intron, a paralog or intergenic space. That shifts the reading genome-wide. In a
simulated panel where every exact copy of a probe's target was captured as well as the target, the gDNA called RNA
rose 2.7-fold.

**A small panel is read at a reduced weight** ([issue #118](https://github.com/mkiyer/rigel/issues/118),
[issue #2](https://github.com/mkiyer/rigel/issues/2)). `gdna_capture_weight` is one number for the library. It
tempers the panel's reading everywhere, even where the panel itself reads cleanly, and each of its two readings can
fall on a real captured library:

- *The RNA the capture accounts for.* The weight is below 1 when the capture the gDNA claims accounts for under half
  of the RNA on the library's exons. This is what holds a library without capture near flat (issue #1), and a panel
  whose targets hold a small share of the library's RNA pays for it.
- *gDNA visibility.* The weight follows the library's unspliced reads. RNA on regions too thinly covered by genomic
  DNA to show any lowers it for the whole library (issue #2).

On two simulated stranded captured libraries of 10 million fragments at 5 % gDNA, whose panels are 10-gene and
50-gene subsets of the ladder's panel:

| panel | `gdna_capture_weight` | gDNA pool | nascent pool | annotated pool | gene error | transcript error |
|---|---:|---:|---:|---:|---:|---:|
| 10 genes | 0.6559 | −15,789 | +19,237 | −3,448 | 19,216 | 1,653,604 |
| 10 genes, capture not read | 0 | −51,985 | +18,165 | +33,819 | 42,447 | 1,869,719 |
| 50 genes | 0.9995 | −49 | −3,519 | +3,568 | 18,666 | 366,854 |

The capture the 10-gene panel claims accounts for under half of the library's RNA, tempering its weight to `0.66`. Against
reading no capture, it calls `36,196` fewer gDNA fragments RNA, lowers gene error by `23,231` fragments, and lowers
transcript error by `216,115` fragments.

A panel whose baits lie only in introns is read at a low weight for the same reason, since the RNA share is counted on
exons; this has not been measured on this reader. On a real panel whose targets hold under half of the library's RNA,
expect `gdna_capture_weight` below 1.

**Capture is assumed to deplete RNA as it depletes DNA** ([issue #46](https://github.com/mkiyer/rigel/issues/46)). The
capture-aware length reads the panel from gDNA and applies the same enrichment to RNA, so it assumes that off-target
RNA is depleted as off-target DNA is. Cross-hybridisation could make the depletion milder for RNA. This is untested,
and it matters most for the split between isoforms. One sample sequenced both with the panel and without it would
settle it.

**An unstranded captured library is unsupported** ([issue #4](https://github.com/mkiyer/rigel/issues/4)). Without a
strand channel, gDNA on the captured exons is told from RNA only through the neighbouring regions and the fragment
counts. Some of it is read as RNA, most of it as nascent RNA, so the gDNA fraction is underestimated, and Rigel emits a
runtime warning whenever capture is detected on an unstranded library. In simulated unstranded captured libraries, 26 %
of the gDNA was read as RNA at 5 % gDNA, and 9 % at 50 % and 98 %.

The same holds inside a mixed library. In the full-depth mix of an exome-captured DNA library with a stranded RNA
library tabulated above, 254,812 of the DNA library's pairs were called RNA (41,854 as nascent RNA and 212,958 as
annotated RNA). Stranded captured libraries, and unstranded libraries without capture, do not share this.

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
and a reversed junction reads the opposite way. Unstranded libraries, or
libraries with few informative splice reads, stay near 0.5. The fit's
numerical settings are `rigel.config.CONSTANTS.junction_fit`, each documented there;
they are not exposed on the CLI.

**How does calibration use strand information?**
The per-strand counts are calibration's own composition signal: gDNA is unstranded, RNA is not, so
a region's strand tilt says how much of its unspliced mass is gDNA, and the count sets how sharp
that reading is. An unstranded or low-count region reads a flat tilt and its composition is then
set by its neighbours and the library-wide gDNA-density prior. There is no strand-mode setting: whether
the protocol preserves strand is decided from the junctions (`summary.json`'s `strand_model.strand_live`).

**Do I need the alignable Zarr store?**
For real genomes it is recommended — it provides the unobservable genome (its
zero-mappability set; partial mappability is not read). For synthetic genomes or stranded-only benchmarks, pass `--no-mappability`
at index time, and the unobservable genome is the reference's N runs.

**How much memory does Rigel use?**
The scanned fragments are held for quantification in a buffer of 2 GiB by default
(`--scan-buffer-size`). Incoming chunks that exceed the remaining space spill to disk under `--tmpdir`.
Scoring reads chunks in arrival order, releasing the earliest resident chunks as its candidate arrays grow.
Typical paired-end libraries (50–100M read pairs) fit within the default. The
option bounds that buffer only. Beside it each scan worker holds up to three
chunks of `--scan-fragments-per-chunk` fragments (one it is filling, two finished
in the scanner's queue), and the spill writer up to two until they are written;
the index, the fragments the second pass holds, calibration and the EM take their
own memory. Measured on an ENCODE K562 total RNA library at 8 threads, a whole
`rigel quant` run peaks at about 6 GiB at 2 million read pairs, 9.5 GiB at 10
million, 13 GiB at 20 million and 31 GiB at 81 million, and takes about 3, 7, 11
and 34 minutes.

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

Yes. Under the default evidence-based prior, RNA at the floor receives no responsibility where another
live component explains the read, and no share of the prior. The floor is `1e-300` for VBEM and zero
for MAP-EM. A transcript can still have evidence of its own, for example a uniquely explained read.
The two plain EM updates determine which components survive. SQUAREM preserves that support when
it extrapolates and shortens jumps that would remove a live component. With weak evidence the VBEM
split can still depend on its coverage-weighted starting point.
