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
- **Short-read limits.** Rigel drops a candidate alignment if the two mates together exceed 65,535 aligned
  bases after merging overlaps, 65,535 edits (summed `NM`), or 65,535 soft-clipped bases. A deletion (`D`)
  contributes to the aligned length. A skipped intron (`N`) does not. Check `fragment_stats.hits_rejected.oversized`
  in `summary.json`. Other usable alignments of that pair still count. Raising `max_frag_length` does not
  raise these limits.
- **Multimappers from the alignments present** — a read pair's multiplicity is its usable alignments, whatever its `NH`
  says, and `NH` is read only to find a truncated output: a read pair whose largest `NH` exceeds the records reported for
  a mate was truncated by the aligner, or written in two places in an output that is not collated (counted, and warned of:
  STAR reports every alignment with `--outSAMmultNmax -1`). The capture weight relies on it, since it counts only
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
| `--mappability` / `--no-mappability` | on | `--no-mappability` opts out of the alignable store explicitly (synthetic genomes, stranded-only benchmarks); the unobservable genome is then the FASTA's N runs. Mutually exclusive with `--alignable-zarr`. `--mappability` overrides `no_mappability: true` in `--config`. |
| `--end-tolerance N` | `20` | Multi-exon transcripts whose start and end sites each lie within N bp of another's share one synthetic span, the nascent RNA they model, transitively; no span is made equal to a single-exon transcript within N bp of it (a single-exon transcript is its own nascent RNA) |
| `--config FILE` | — | YAML config: the same keys as these flags, with underscores, at the top level or in an `index:` block. CLI flags override it. See [YAML configuration](#yaml-configuration). |
| `--collapse-duplicate-transcripts` / `--no-collapse-duplicate-transcripts` | off | Collapse transcripts sharing identical exon coordinates (keeps the lexicographically-smallest ID; `transcript_aliases` maps each collapsed ID to the one kept). Default: fail with a report. Useful for GENCODE, which has a few byte-identical annotations. |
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
    "gdna_capture_weight":        <float>,       // library weight on every capture reading, in [0, 1]: the odds of the share of the exons' RNA that capture is seen to have added; 0 = no capture read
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
   gene. An exon that only its neighbours show to be captured is read at the level its own fragments leave it.
5. A region that is more likely uncaptured than captured reads exactly `1`.
6. Every reading is then raised to the library weight.

`gdna_capture_weight`, in `[0, 1]`, asks the library's RNA whether the reading is true. Capture that raised an exon's gDNA
raised its RNA alike, so the RNA must lie where capture is read. Every RNA fragment on an exon counts, and each is judged
where it lies: on the exon that holds it whole, on the boundary it crosses, or at the better seen end of the junction it
is spliced across. Only a fragment that fits one place counts, since one drawn from several says nothing about which copy
it came from. Where that place is read at `c`, capture added `1 − 1/c` of its RNA. That counts as far as gDNA is seen
there at all: `1 − e^−N`, with `N` the gDNA fragments known to hold the place's bases. No one gene decides: of the RNA
that capture added, and of the rest, the loudest gene counts for no more than all the others together, and in
`gdna_capture_saturation` for no more than the next loudest. Genes that touch, or that a transcript joins, count as one,
and what a single gene shows alone is not taken for capture. With `s` the share of all exon RNA that capture is so seen to
have added, the weight is its odds, `s / (1 − s)`, and at most 1: it is 1 where `s` is at least a half. In a stranded
library an exon whose strands speak for RNA of the strand opposite its gene, and not for gDNA, counts less, by the odds. A
weight of `1` keeps every reading as it was read, and `0` claims no capture anywhere. An uncaptured library usually reads
a small weight, not exactly 0. The log reports `s` beside the weight and how much of the RNA that looked captured the
strands set aside, and where no capture is read it says why. On a library without usable strands calibration logs a
warning where capture shows (see [Known limitations](#known-limitations)).

Every efficiency and `gdna_capture_saturation` are published relative to the uncaptured background (`baseline = 1.0`).
`gdna_capture_saturation` (`>= 1`) is the median efficiency of the captured exons, each weighed by the RNA that capture
added to it, raised to the library weight. A region with nothing to read carries `1`. Where no capture is read
(`gdna_capture_weight = 0`), saturation, junction cap and every efficiency equal `1`. `gdna_bulk_density` is the
intergenic gDNA density. It is `null` only when the reference has no intergenic opportunity or fewer than half a
deconvolved intergenic gDNA fragment. The report shows the intergenic bulk density, capture weight and saturated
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

- **Library scalars**, in `summary.json` → `calibration`: `gdna_density_global`, `fraction_rna_sense` (the sense fraction
  used by the solver, 0.5 when the strand channel is off), the physical intergenic gDNA density `gdna_bulk_density` (used
  as the intergenic background rate for multimappers), the library capture weight `gdna_capture_weight`, the saturated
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
  edges that leave the background more often than `E` allows. Raising it makes that warning rarer: at `0.1` the VCaP
  library with its strands scrambled (Known limitations) is not warned about.

  A stranded library measures its introns' own value from their strands, with `E` as the prior's centre, so there `E`
  hardly moves an answer. The log reports the value, with the evidence for it over `E` in nats. A value near 1 says the
  background misreads the library's introns, and their strands decide instead. A sparse library reads high this way: where
  most introns hold less than one fragment of the background's gDNA, the background takes each fragment for RNA, and the
  strands say it is gDNA. An unstranded library uses `E` itself, and calibration is flat across a wide range around the
  default (within 1 % of its best from `1e-4` to `0.05` on the simulated panels).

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

## Opt-in repository utilities

### Building genome-agnostic rRNA gene models (`scripts/build_rrna_gtf.py`)

Standard gene annotations (such as GENCODE) omit 45S ribosomal DNA repeats, so unmodelled rRNA fragments can be booked as
genomic DNA ([issue #122](https://github.com/mkiyer/rigel/issues/122)). The repository ships an **opt-in**,
genome-agnostic standalone script `scripts/build_rrna_gtf.py` (not installed as a `rigel` CLI subcommand) that maps
user-supplied rRNA reference sequences (for example, NCBI GenBank 45S / 18S / 5.8S / 28S rDNA FASTA records) to any
reference genome FASTA with `minimap2`, emits a GTF plus provenance `.manifest.json`, and optionally merges it into a base
GTF ready for `rigel index --gtf`:

```bash
python scripts/build_rrna_gtf.py \
  --genome genome.fa \
  --rrna-fasta rrna_refs.fa \
  --gtf annotation.gtf \
  --supplement-out rrna_models.gtf \
  --output annotation_with_rrna.gtf
```

- **External dependency:** Requires `minimap2` on `PATH` (or via `--minimap2`).
- **Operational hardening:** Streams the genome FASTA in bounded 64 KiB blocks regardless of line wrapping, validates
  unique contig identifiers and PAF rows, refuses output path collisions (including against `--minimap2`), and uses
  hard-link backups with transactional rollback on partial publish failure.
- **Real-data caveats (measured on deep total RNA, 81 M pairs):** Models of the 45S repeats, on both strands as the script
  writes them, take unmodelled ribosomal RNA out of the gDNA and out of the nascent RNA of the genes beside them (the
  table under Known limitations, *Ribosomal RNA is counted as nascent RNA and gDNA*). They change which transcripts the
  index holds, so use one reference for all libraries you compare.

---

## Known limitations

Rigel 0.9.0 ships with the accuracy summary and limitations below. Unless an entry says otherwise, each number was
measured on simulated libraries with known truth. Where two versions are compared, both read the same alignments, with one
scan thread and fractional assignment (`rigel quant --threads 1 --assignment-mode fractional`). An entry that gives no
0.9.0 number was measured on 0.8.3 or earlier. The libraries cover:
- a ladder of gDNA levels from none to 98 %;
- stranded and unstranded;
- with and without hybrid capture;
- aligned both by the simulator and by STAR at the recommended settings ([Input requirements](#input-requirements)).

They hold two chromosomes, 21 and 22, so 10 million fragments there are as deep as about 350 million over a whole genome.
What changes at ordinary depth is under *A thin captured library shows only part of its capture*, below.

The numbers show the size of an effect on those libraries, not a promise about yours. The simulated libraries draw about a
fifth of their RNA from nascent RNA, against about 4 % in a typical library, so an error that moves nascent RNA is larger
there than in most real data. Each limitation links to its GitHub issue, where the measurements are recorded and the work
continues.

Where an entry counts fragments, a pool's error is its estimate minus its truth (signed), for each of the three pools
(gDNA, nascent RNA, annotated RNA), followed by gene absolute error (`Σ|est − truth|`) and transcript absolute error
(`Σ|est − truth|`). Strata are always reported separately and never pooled.

### Summary against 0.8.3

Sixteen libraries of 10 million fragments: gDNA at none, 5 %, 50 % and 98 %, stranded or not, captured or not. Each cell
is the absolute error in fragments, summed over the four gDNA levels, 0.8.3 → 0.9.0:

| Stratum | gene, STAR's alignments | transcript, STAR's | gene, the simulator's | transcript, the simulator's |
|---|---:|---:|---:|---:|
| Unstranded, no capture | 96,717 → 103,008 | 533,088 → 488,971 | 53,415 → 54,113 | 401,955 → 409,324 |
| Stranded, no capture | 73,683 → 83,723 | 502,736 → 448,643 | 40,044 → 41,389 | 378,593 → 366,712 |
| Stranded, captured | 443,446 → 412,686 | 1,769,192 → 1,611,294 | 326,934 → 310,983 | 1,545,830 → 1,451,297 |
| Unstranded, captured (unsupported) | 1,049,915 → 883,615 | 2,851,685 → 2,245,943 | 849,401 → 739,716 | 2,526,089 → 2,172,268 |

Three things got worse, each described under its own entry below: gene error without capture, isoforms in small libraries
of few genes, and agreement between repeats of near-identical isoforms. Row by row, with the gDNA pool, the table is in
`docs/ROADMAP.md`.

On real libraries there is no truth, and only the capture reading can be checked:
- **uncaptured total RNA** (K562) reads a `gdna_capture_weight` of at most 0.002 on six mixtures of 2 million read
  pairs with none to 10 % DNA, and 0.02 at 81 million pairs. It should be 0;
- **captured DNA mixed with RNA** (VCaP exome) reads 1.00 at 2 million pairs (0.8.3: 0.75) and
  1.00 at 20 million (0.8.3: 0.96).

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
gene in twenty missing, a simulated library of 10 million fragments without gDNA books 402,546 as gDNA, against 408 with
the whole annotation. A stranded one that holds 500,004 gDNA fragments books 914,056, against 498,535. 0.8.3 does the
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
all 777 bases hold 8,048 of the 33,363 fragments of gene error. In 0.8.3 they held 3,943 of 25,911, and in a build shortly
before this one 392 of 24,390. No reading of such a pair is better than its sum. Compare the group total and the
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
locus is also the one that most often reaches the iteration cap in these runs. The accuracy cost of
pooling regions with different local gDNA rates remains uncertain.

**Strand errors that differ from place to place are partly read as gDNA.** In a stranded library a small share of the RNA
is read on the wrong strand, and gDNA is told from RNA by what exceeds that share. In real libraries the share is not the
same everywhere: the spliced reads show it, and `strand_scatter` in `summary.json` gives its standard deviation from
junction to junction (0.0037 about a mean of 0.0007 in K562 total RNA). Where a place's own share is above the library's,
some of its RNA is booked as gDNA. Since 0.9.0 the capture reading allows for this, in what it takes for gDNA and in what
a loud exon's strands say for its capture. The split between gDNA and RNA does not, and it costs most under capture.
Simulated stranded libraries at 5 % gDNA, 10 million fragments, the wrong-strand share drawn anew every kilobase about its
mean:

| capture | mean share | standard deviation | gene error, 0.8.3 | 0.9.0 | 0.9.0, one share everywhere | transcript error, 0.8.3 | 0.9.0 | 0.9.0, one share everywhere |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| no | 0.5 % | 1.0 % | 17,264 | 13,336 | 12,418 | 327,839 | 149,845 | 121,870 |
| no | 1 % | 1.4 % | 25,989 | 14,677 | 12,645 | 428,197 | 154,780 | 121,786 |
| no | 2 % | 2.0 % | 51,639 | 17,406 | 12,849 | 664,539 | 166,837 | 122,072 |
| yes | 0.5 % | 1.0 % | 106,636 | 91,616 | 55,656 | 1,795,852 | 592,444 | 433,844 |
| yes | 1 % | 1.4 % | 144,531 | 93,339 | 50,181 | 2,090,869 | 601,643 | 412,057 |
| yes | 2 % | 2.0 % | 191,696 | 85,112 | 49,088 | 2,162,016 | 565,224 | 416,188 |

With a mean of 0.2 % and a standard deviation of 0.37 %, nearer to the K562 library, transcript error under capture goes
from 430,353 to 480,195 and gene error from 56,004 to 67,277 (0.8.3: 429,810 to 1,076,986 and 71,544 to 92,218); without
capture, from 121,539 to 125,288 and from 12,083 to 12,202. Libraries with more than a few reads in a thousand on the
wrong strand are the ones to check.

Weak strands make it worse. Simulated libraries of 2 million fragments at 1 and 5 % gDNA, their errors summed. "Kept" is
the share of fragments whose strand is right:

| libraries | gene error, 0.8.3 | 0.9.0 | 0.9.0, capture not read | transcript error, 0.8.3 | 0.9.0 | 0.9.0, capture not read |
|---|---:|---:|---:|---:|---:|---:|
| 30 captured, 80 % kept, the share differing | 3,354,669 | 2,243,867 | 2,959,339 | 17,596,710 | 11,335,720 | 15,209,300 |
| 28 captured, 53 to 70 % kept, the share differing, 50 tiled genes | 4,445,290 | 3,390,614 | 3,547,770 | 7,756,954 | 5,959,921 | 5,665,610 |
| 6 captured, 80 % kept, one share for every transcript | 367,626 | 430,588 | 565,063 | 2,116,190 | 2,379,367 | 3,387,315 |
| 14 not captured, 80 % kept, the share differing | 765,656 | 256,189 | 215,703 | 5,496,071 | 1,453,617 | 937,604 |
| 24 not captured, 53 to 65 % kept, the share differing | 2,600,585 | 367,193 | 359,059 | 9,861,278 | 1,675,251 | 1,629,049 |

Where the share differs, it does so from transcript to transcript, at 80 % with a standard deviation of 8 points. At 80 %
reading capture gains at this depth. At 53 to 70 % it helps some libraries and harms others. Those 28 are all panels of 50
tiled genes at 5 % gDNA: against not reading capture, gene error falls by more than 1,000 fragments in 19 of them and
rises in 6, by up to 207,211. A much deeper library can lose by it. In two libraries of 10 million fragments with 50 tiled
genes, 80 and 70 % kept, gene error is 1,208,344 and 1,983,982 fragments, against 572,023 and 734,124 where capture is not
read (0.8.3: 1,740,534 and 3,050,006). With one probe a gene it gains little at 1 and 5 % gDNA: the gDNA of the loudest
exons is not known, and what is not known to be captured is not read as captured. Where half of the library is gDNA it
gains more: three such libraries hold 1,085,102 fragments of transcript error, against 2,473,355 with capture not read,
though 0.8.3 did better there, with 869,359.

**Probes that hold a fragment only by a long overlap are modelled in part**
([issue #27](https://github.com/mkiyer/rigel/issues/27)). The EM tells gDNA from RNA partly by fragment length. It
measures gDNA's lengths where nothing is captured, and allows for capture to favour long fragments, at most in proportion
to their length. A probe that needs a stretch of overlap before it holds a fragment at all favours them more. In simulated
stranded libraries whose probes need 100 bases of overlap, gDNA of mean length 145 beside RNA of mean length 225, at 95 %
gDNA 1.0 and 1.2 % of it was called RNA (0.8.3: 1.0 and 1.2 %), nearly all of it nascent, against 0.3 % at most with
probes that hold any fragment they touch. At 5 and 50 % gDNA the DNA count held, but 7,188 to 43,462 fragments too many
were called nascent RNA (0.8.3: 8,521 to 50,836).

**Reading capture adds to calibration's time.** The reader fits its six numbers over every object within a fragment of an
exon, so its time follows the annotation more than the depth: 54 to 130 seconds at 8 threads on four real libraries of 2
million read pairs with a whole human annotation, and 5 seconds or less on the simulated ones, which hold two chromosomes.
No thread count moves a result.

**A library with no gDNA still books a little** ([issue #131](https://github.com/mkiyer/rigel/issues/131)). On the
simulated libraries without gDNA, Rigel books 120 to 3,597 fragments of 10 million as gDNA. They are RNA where two genes
overlap on opposite strands and, on STAR's alignments, reads placed on a paralog, a repeat or a pseudogene. What that does
to the capture reading is under the next heading.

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

On simulated stranded libraries without capture, of 10 million fragments, aligned by STAR:

| gDNA | `gdna_capture_weight` | gDNA pool | nascent pool | annotated pool | gene error | transcript error |
|---|---:|---:|---:|---:|---:|---:|
| 0 % | 0.0102 | +3,597 | −572 | −7,403 | 33,561 | 175,722 |
| 5 % | 0.0000 | −9,036 | +1,970 | −5,527 | 22,308 | 139,591 |
| 50 % | 0.2175 | −76,210 | −3,876 | −6,644 | 20,690 | 108,378 |
| 98 % | 0.2186 | −144,197 | −19,329 | −2,723 | 7,163 | 24,952 |

On the other twelve ladder libraries without capture the weight is at most 0.2531. The weight tempers every efficiency as
a power, `c^w`. Where there is almost no gDNA, a few misplaced fragments stand 100,000-fold above a background of nearly
nothing, and even a small power leaves them something. In the 0 % row above, that costs 16,394 fragments of transcript
error and 6,658 of gene error against reading no capture. Five genes hold over half of the first, and two genes with
identical transcripts over half of the second. On the 5 % unstranded library it costs 3,928 fragments of transcript error,
and gene error moves by −32.

**Ribosomal RNA is counted as nascent RNA and gDNA unless the index holds models of it**
([issue #122](https://github.com/mkiyer/rigel/issues/122)). GRCh38 carries eight copies of the 45S ribosomal repeat, and
GENCODE has no gene for them. Their RNA is then booked as nascent RNA inside the introns of the genes that span them, and
as gDNA where the annotation holds nothing, or only a gene of the other strand. In a total RNA library that is the largest
error there is. K562 total RNA, whose own gDNA is far below 1 %, with GENCODE alone and with models of the repeats added:

| read pairs | index | annotated | nascent | gDNA | `gdna_capture_weight` |
|---|---|---:|---:|---:|---:|
| 2 million | GENCODE alone | 1,197,747 | 606,805 | 61,012 | 0.0000 |
| 2 million | with the models | 1,602,051 | 231,979 | 31,533 | 0.0001 |
| 81 million | GENCODE alone | 51,273,842 | 26,183,615 | 2,165,586 | 0.0203 |
| 81 million | with the models | 68,413,736 | 10,073,342 | 1,135,964 | 0.0216 |

0.8.3 books 60,843 and 31,375 fragments as gDNA at 2 million, and 2,094,902 and 1,124,908 at 81 million. At 2 million
pairs 465,391 read pairs align to a repeat. With GENCODE alone 13 % of them are counted as annotated RNA, 87 % as nascent
RNA and 0.2 % as gDNA. With the models 99.7 % are counted as annotated RNA. Make the models once for each genome with
`scripts/build_rrna_gtf.py` (see [Opt-in repository utilities](#opt-in-repository-utilities)). We recommend them for every
index that will read total RNA. Keep the models of both strands: in this library 73 % of the ribosomal RNA lies on the
strand opposite the ribosomal genes.

**What passes for capture in a library without it** ([issue #121](https://github.com/mkiyer/rigel/issues/121)). Without
capture the weight should be 0. On K562 total RNA it is at most 0.002 at 2 million read pairs and 0.02 at 81 million. Two
things could raise it, and each is now told apart:
- *RNA on the strand opposite a gene.* About a ninth of the exon bases of K562 total RNA carry some, and Rigel books it as
  gDNA, because the annotation knows no RNA there. On a deep library that looks like gDNA piled up on those exons. gDNA
  lies on both strands and this RNA on one, so the exons' own strands show that it is not capture. An exon with plenty of
  RNA of its own cannot show it, and a deep library keeps a trace of the false weight. An unstranded library cannot show
  it at all, and may read more.
- *One very loud RNA.* The loudest gene counts for no more than all the others together, and a fragment that fits several
  places does not count. For that the BAM must hold every alignment of a read pair ([Input
  requirements](#input-requirements)). Beside 2 million ribosomal fragments that no model explains, a simulated uncaptured
  library reads a weight of 0.001 from STAR's alignments, which list every place a pair fits, but 0.28 where each pair is
  reported at one place only. A mitochondrial genome is read against its own intergenic sequence. Beside one RNA of 2
  million fragments, 1.5 % of it on the wrong strand, a simulated uncaptured library of 1 million reads no capture. A
  captured one of that size, with probes on whole exons, keeps its reading, where 0.8.3 lost it: the other genes' error
  falls from 33,980 fragments to 6,546. Two genes as loud as each other, each with reads on the wrong strand, could still
  raise the weight.

If a library without capture reads a weight above 0.1, distrust its isoforms first.

**The sparse introns of an unstranded library** ([issue #82](https://github.com/mkiyer/rigel/issues/82)). Rigel reads
an intron's gDNA against the library's own intergenic gDNA level. Where that level predicts under one fragment for the
intron, every fragment the intron holds looks like an excess, so some gDNA there is booked as nascent RNA. On a
stranded library the introns' own strands correct this. On an unstranded library nothing does.

On a shallow simulated unstranded library (11,700 fragments), 1.2 % of the gDNA moved to nascent RNA, and up to 4 % on
one row. None moved to annotated RNA.

### Captured libraries

**Calibration at modest gDNA contamination** ([issue #91](https://github.com/mkiyer/rigel/issues/91)). On the stranded 5 %
gDNA capture simulation, calibration's per-object error above the chance floor is **8.98 %** of the library's true gDNA
(`(80,623 − 35,709) / 500,004`; 0.8.3 read `9.70 %` from `84,231`), above the 5 % target. At some intron–exon boundaries
with an RNA excess visible in the simulation truth, calibration assigns too much to gDNA. Aggregate library totals can
conceal errors in both directions.

**Within-gene effective-length dispersion.** The lengths the EM divides by under capture carry the reader's noise. Against
the simulator's own yields (`ruler_vs_truth.py --scale`), the spread of the log ratio between the isoforms of a gene goes,
0.8.3 → 0.9.0, 0.142 → 0.074 at 1 % gDNA, 0.071 → 0.052 at 5 % gDNA, 0.041 → 0.035 at 50 % gDNA, 0.036 → 0.034 at 98 %
gDNA.

**Isoforms in libraries of few genes, and at shallow loci.** Since 0.9.0 the EM converges at most of the loci where 0.8.3
stopped at its budget. (Some loci of a deep library, the largest among them, still stop there: `iteration_limit_loci` in
`summary.json` counts them.) A converged fit is the better one on a whole genome: on the uncaptured simulated libraries
aligned with STAR, the transcript error falls by 7,600 to 35,400 fragments per 10 million. At 98 % gDNA, where little RNA
is left, it moves by under 200. It is the worse one where a few genes hold all the reads: on 104 simulated uncaptured
libraries of 50 genes (200,000 fragments each) the transcript error rises by about 2,800 fragments a library, and the gene
error by
12. On 52 stranded captured ones it rises by about 4,400, and the gene error falls by about 900.
Between near-identical transcripts the likelihood is flat, and the solver goes on concentrating reads on one of them. Two
repeats of a library also differ more: adding 1 % DNA to a real K562 RNA library moves its transcript table by 15,941
fragments, against 6,514 in 0.8.3, and its gene table by 3,265, against 1,913. The solver alone
accounts for 14,714 and 2,219, the drift when capture is not read. Read near-identical
isoforms, and identical genes, as a group.

**Capture is read from gDNA alone** ([issue #89](https://github.com/mkiyer/rigel/issues/89)). Rigel reads hybrid-capture
enrichment from the gDNA the probes pulled down. With no gDNA, or too little to measure where the reads are,
`gdna_capture_weight` falls to 0, or next to it, and no capture is read. The transcripts of a captured library are then as
wrong as with no capture model, part of its nascent RNA is booked as annotated RNA, and its genes hold. In the simulated
stranded captured libraries of 10 million fragments, 212,000 to 224,000 of them nascent RNA:

| gDNA | gDNA fragments | `gdna_capture_weight` | gDNA pool | nascent pool | annotated pool | gene error | transcript error |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 % | 0 | 0.0000 | +156 | −83,551 | +83,395 | 202,093 | 788,112 |
| 0.1 % | 10,000 | 0.2687 | −6,424 | −55,674 | +62,098 | 194,095 | 734,139 |
| 0.3 % | 30,000 | 1.0000 | −7,425 | −1,099 | +8,524 | 71,814 | 592,429 |
| 0.5 % | 50,000 | 1.0000 | −4,090 | −9,382 | +13,472 | 83,188 | 559,554 |
| 1 % | 100,000 | 1.0000 | +275 | −11,100 | +10,826 | 59,143 | 486,237 |
| 5 % | 500,004 | 1.0000 | +7,477 | −23,958 | +16,480 | 47,785 | 425,378 |

What counts is how many gDNA fragments an exon shows, so the reading also fades with depth. An exome-captured mix of VCaP
DNA and RNA was run whole, at 2 million read pairs, and thinned at random:

| read pairs kept | gDNA pairs among them | booked as gDNA | `gdna_capture_weight` | `gdna_capture_saturation` |
|---|---:|---:|---:|---:|
| all | 493,551 | 365,393 | 1.00 | 714 |
| a half | 246,625 | 168,559 | 0.61 | 44.9 |
| a quarter | 123,239 | 82,929 | 0.27 | 4.11 |
| a tenth | 49,447 | 30,422 | 0.11 | 1.63 |

Do not compare these two fields between captured libraries of very different depth.

At 0.1 % gDNA gene error is above what 0.7.1 read on this library (176,340 on another draw of it).

On STAR's alignments of the same libraries, issue #117 books more of the nascent RNA as annotated:
- **at 5 % gDNA,** the nascent pool's error goes from −14,035 to −21,206 fragments and the annotated pool's from
  +4,061 to +12,528;
- **at 50 % gDNA,** the nascent pool's goes from −450 to −11,243 and the annotated pool's from −1,325 to +11,262.

Transcript error falls 3,647 and 13,150.

**Uneven gDNA and copy-number variation** ([issue #132](https://github.com/mkiyer/rigel/issues/132)). A region's gDNA
density is the product of its copy number and its capture efficiency, and gDNA alone cannot separate the two without
probe coordinates, which Rigel does not take.

Without capture, copy number can be read as weak capture. The background is allowed its own spread, learned from the
library's intergenic regions, so gDNA that is uneven everywhere is not taken for capture. A few amplified segments on an
otherwise even genome can be. On the simulated uneven-gDNA control without capture (`1.17` million fragments) the weight
is 0.0146 at `5 %` gDNA (0.8.3: 0.1269) and 0.0731 at `25 %` (0.8.3: 0.0000), and against reading no capture it adds 750
and −708 fragments of transcript error. On 104 simulated uncaptured libraries of 50 genes, whose gDNA level was redrawn
every 1,000 bases from a very wide law (Gamma, shape `0.25`), the largest weight is 0.28 stranded and 0.21 unstranded. On
40 simulated uncaptured genomes of 1,000 genes, a fifth of them at four to six copies, the capture weight reaches 0.20,
and 0.84 where the RNA rises with the copies. On an uncaptured tumour library, check `gdna_capture_weight` in
`summary.json`.

Comparisons with disabled capture below hold the solver fixed and set the effective capture factors to one.
Under capture, uneven gDNA is read as part of capture. Gene error improves over disabled capture, by 20,311 fragments at
`5 %` and 79,991 at `25 %`, while unequal exon prices raise transcript error by 292,095 and 161,664:

| gDNA | gDNA pool | nascent pool | annotated pool | gene error | transcript error |
|---|---:|---:|---:|---:|---:|
| 5 %, uneven | −2,945 | +11,151 | −8,206 | 11,533 | 444,771 |
| 5 %, even | +1,044 | −106 | −939 | 3,967 | 88,528 |
| 25 %, uneven | −2,703 | +25,387 | −22,685 | 29,234 | 374,472 |
| 25 %, even | +784 | +402 | −1,185 | 5,877 | 87,660 |

The even rows are the same reference and probes with evenly spread gDNA, as 0.8.3 read them.

**A thin captured library shows only part of its capture, and loses gDNA to RNA**
([issue #23](https://github.com/mkiyer/rigel/issues/23), [issue #83](https://github.com/mkiyer/rigel/issues/83)). What
such a library can tell depends on how many gDNA fragments lie on a captured exon. Where most captured exons hold one or
none, chance makes the same picture as weak capture. Calibration then takes part of the gDNA on them for RNA, and the EM
follows it part of the way. A simulated stranded panel with probes on whole exons drawn at random, thinned to ordinary
depth:

| read pairs, as over a whole genome | gDNA | gDNA fragments on a captured exon (median) | gDNA fragments | missed, 0.8.3 | missed, 0.9.0 | transcript error, capture not read | 0.8.3 | 0.9.0 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 17 million | 1 % | 0.4 | 5,078 | 3,076 | 2,942 | 156,361 | 156,528 | 155,393 |
| 35 million | 1 % | 0.8 | 10,110 | 5,838 | 5,210 | 306,274 | 306,752 | 301,922 |
| 70 million | 1 % | 1.7 | 19,796 | 6,935 | 7,113 | 606,864 | 563,335 | 531,532 |
| 140 million | 1 % | 3.3 | 40,064 | 9,703 | 7,526 | 1,200,159 | 693,196 | 421,647 |
| 35 million | 5 % | 4.2 | 50,286 | 2,319 | 1,310 | 298,807 | 138,158 | 108,990 |
| 35 million | 50 % | 42 | 499,531 | −4,898 | −4,879 | 264,473 | 71,051 | 67,396 |

*Missed* is the true gDNA count less the booked one, so a negative number is gDNA booked that is not there. At 1 % gDNA
and 35 million pairs about half of the gDNA is called RNA, in 0.8.3 as now, and most of the capture goes unread. Knowing
the true capture would cut the transcript error of that row to about a quarter. Rigel does not take the probes'
coordinates, so for such a library more sequencing, or more gDNA, is the only remedy.

One real mix was measured this way with 0.8.3, which read it worse than 0.7.1 did.
The real mix combined exome-captured DNA and stranded RNA libraries. About a quarter of its pairs came from the
DNA preparation. A pair's name identifies its source library. These sources can produce identical unspliced
alignments, and the RNA preparation can contain gDNA. On name-based subsamples (fractional EM), counting each read pair
by its source library and annotated-BAM class:

| Depth | Scored pairs | Estimated gDNA fraction (truth ~0.25) | DNA called gDNA | DNA called nascent RNA | DNA called annotated RNA | RNA called gDNA |
|---|---:|---:|---:|---:|---:|---:|
| 1 % | 186,984 | 0.158 | 25,529 (54.6 %) | 14,958 (32.0 %) | 6,015 (12.9 %) | 2,612 (1.9 %) |
| 10 % | 1,870,319 | 0.215 | 360,970 (76.7 %) | 78,824 (16.7 %) | 28,864 (6.1 %) | 34,024 (2.4 %) |
| Full | 18,703,564 | 0.263 | 4,431,936 (94.1 %) | 41,854 (0.9 %) | 212,958 (4.5 %) | 485,429 (3.5 %) |

Simulated libraries without capture hold at such depths, and no real library without capture has been measured shallow.

**Where gDNA is sparse under capture, the isoform split is noisy**
([issue #83](https://github.com/mkiyer/rigel/issues/83), [issue #119](https://github.com/mkiyer/rigel/issues/119)).
Rigel reads each region's capture from its own gDNA. At 5 % gDNA a typical captured region holds about three gDNA
fragments, so its reading is noisy, and the split between isoforms that share most of their exons follows that noise.
Since 0.9.0 an exon is read together with the gDNA within a fragment's length of it, so a short exon beside captured
ones no longer reads `1` for want of its own fragments. With all of 0.9.0's changes, on the simulated stranded captured
library at 5 % gDNA, of 10 million fragments aligned with STAR, transcript error fell from 618,452 to 502,855 fragments
and gene error from 106,385 to 83,572. The noise is smaller, not gone. Three errors remain, all because Rigel does not
know where the probes are:
- an uncaptured exon within a fragment of a captured one reads as captured until its own gDNA shows otherwise;
- in a panel that is otherwise even, an exon captured only in part leans toward the level around it;
- weak capture reads low. A level that chance could have made is not claimed, and the library weight is below 1 while
  capture is seen to have added less than half of the exons' RNA. In a deep library an exon captured `c`-fold reads about
  `c^min(1, p·(c − 1))`, where `p` is the share of the exons' RNA that lies on what the panel holds, counted before
  capture. So capture is read in full from about `c = 1 + 1/p` on, and a thinner library reads lower still.

Read the isoform results of a captured library at low gDNA with care: `count_unambig` shows how much of a transcript's
count rests on its own fragments.

**At low gDNA, the reader's gain depends on the probe design** ([issue #83](https://github.com/mkiyer/rigel/issues/83),
[issue #135](https://github.com/mkiyer/rigel/issues/135)). Below 1 % gDNA an exon's efficiency is read from a fragment or
two. 0.8.3 did worse on transcripts there than reading no capture at all. On the evenly tiled panel tabulated above 0.9.0
does better, at every gDNA level tested. The errors, in fragments, with 0.8.3's and with capture not read:

| gDNA | gene, 0.8.3 | gene, not read | gene, 0.9.0 | transcript, 0.8.3 | transcript, not read | transcript, 0.9.0 |
|---|---:|---:|---:|---:|---:|---:|
| 0.1 % | 205,606 | 205,658 | 194,095 | 789,862 | 789,947 | 734,139 |
| 0.3 % | 125,955 | 210,083 | 71,814 | 1,441,972 | 797,692 | 592,429 |
| 0.5 % | 101,865 | 218,530 | 83,188 | 965,097 | 798,478 | 559,554 |
| 1 % | 69,456 | 231,708 | 59,143 | 755,868 | 813,554 | 486,237 |
| 5 % | 58,512 | 335,015 | 47,785 | 501,101 | 864,001 | 425,378 |

The simulated libraries hold no RNA on the strand opposite a gene, and real ones do. One case is worse than in 0.8.3: a
captured library with about 0.1 % gDNA that holds as much such RNA as K562. That RNA outweighs the gDNA on the captured
exons, and Rigel misjudges how strong capture is. In the simulated library transcript error is then 1,379,424 fragments of
10 million (0.8.3, which reads no capture there: 795,847) and gene error 157,584 (211,239). At 0.3 % gDNA they are
1,689,464 (801,464) and 142,925 (213,717), and at 0.5 % 1,430,832 (800,154) and 108,401 (221,153).

Real panels are not tiled evenly. Three simulated panels put one probe on half of the genes, probes anywhere on the exons,
or probes on whole exons drawn at random. On them the same reading, at 1 % gDNA and at 5 %:

| panel, gDNA | gene, 0.8.3 | gene, not read | gene, 0.9.0 | transcript, 0.8.3 | transcript, not read | transcript, 0.9.0 |
|---|---:|---:|---:|---:|---:|---:|
| one probe a gene, 1 % | 420,358 | 771,828 | 314,171 | 2,569,252 | 5,571,502 | 2,217,760 |
| one probe a gene, 5 % | 302,569 | 816,139 | 126,525 | 1,531,033 | 5,427,946 | 1,369,505 |
| probes anywhere, 1 % | 163,894 | 338,639 | 118,901 | 2,184,099 | 2,912,102 | 1,935,969 |
| probes anywhere, 5 % | 121,902 | 412,925 | 104,324 | 1,388,717 | 2,887,542 | 1,417,936 |
| whole exons, 1 % | 74,188 | 239,297 | 47,324 | 1,352,663 | 2,974,834 | 1,174,378 |
| whole exons, 5 % | 52,171 | 329,752 | 31,817 | 868,414 | 2,951,027 | 834,693 |

With such RNA laid in as K562 holds it and captured like all else, the gene errors of the three panels that are not tiled
evenly, at 1 and 5 % gDNA, sum to 698,443 fragments (0.8.3: 1,225,111) and the transcript errors to 9,124,332 (0.8.3:
10,506,967).

**A splice junction's price follows the gDNA beside it.** An RNA fragment that leaves an exon across a splice junction
is priced at the junction's own capture level, which is read from the gDNA beside it. Where that reading is false or
thin, the isoform split pays. When this pricing was introduced, it raised transcript error by 9.8 % on a STAR-aligned
unstranded library without capture at 5 % gDNA, and by 7.7 % on a stranded captured library at 0.1 % gDNA.

**Under capture, annotated RNA can be booked as nascent RNA.** Two things do it, in 0.8.3 as now. One is few probes: on
the simulated stranded panel of one probe a gene, nascent RNA is over-booked by 88,478, 31,173 and 37,647 of 10 million
fragments at 1 %, 5 % and 50 % gDNA (0.8.3: 85,535, 42,432 and 36,219). The other is RNA that does not cover its
transcript evenly, as real RNA does not. On panels that tile every transcript with probes of unequal strength, making the
coverage uneven as well (a level that varies along it by a factor of about 1.6) moves the nascent pool's error from +416
to +7,422 at 1 % gDNA, from −12,599 to +13,370 at 5 %, and from −11,513 to +33,164 at 50 %.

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
[issue #2](https://github.com/mkiyer/rigel/issues/2)). `gdna_capture_weight` is one number for the library, and it tempers
every reading, even where the panel itself reads cleanly. It is below 1 when the capture that is seen accounts for under
half of the RNA on the library's exons. That is what holds a library without capture near flat (issue #1). A panel whose
targets hold a small share of the library's RNA pays for it. So does a library with so little gDNA that most of its
captured exons show none (issue #2).

On two simulated stranded captured libraries of 10 million fragments at 5 % gDNA, whose panels are 10-gene and
50-gene subsets of the ladder's panel:

| panel | `gdna_capture_weight` | gDNA pool | nascent pool | annotated pool | gene error | transcript error |
|---|---:|---:|---:|---:|---:|---:|
| 10 genes | 1.0000 | −2,615 | +4,845 | −2,231 | 13,722 | 342,858 |
| 10 genes, capture not read | 0 | −51,138 | +17,053 | +34,084 | 42,371 | 1,868,818 |
| 50 genes | 1.0000 | +1,762 | +11,611 | −13,374 | 30,138 | 276,791 |

On the 10-gene panel capture is seen to have added 62 % of the exons' RNA, and at least half gives the full weight. A
smaller panel, or one of scarcer targets, reads at a reduced one, and a panel of one gene is not read at all. A panel
whose RNA lies mostly in one gene is read at a reduced weight, and so is one whose targets nearly all have an identical
copy elsewhere in the genome. Against reading no capture, the 10-gene reading calls `48,523` fewer gDNA fragments RNA,
lowers gene error by `28,649` fragments, and lowers transcript error by `1,525,960` fragments.

A panel whose baits lie only in introns is read at a low weight for the same reason, since the RNA share is counted on
exons; this has not been measured on this reader. On a real panel whose targets hold under half of the library's RNA,
expect `gdna_capture_weight` below 1.

**A loud exon cannot show its own gDNA** ([issue #83](https://github.com/mkiyer/rigel/issues/83)). Under thousands of RNA
fragments a few dozen of gDNA cannot be seen, even with strands. Rigel then asks the exon's edges and, across each splice,
the edge at the other end. That mends most of what small panels lost, and leaves four things:
- a captured loud exon whose neighbours are silent too reads `1`, and part of its RNA is given to other isoforms;
- a long loud exon of which a probe covers only a part, such as one with an untranslated tail that the panel leaves out,
  is read as captured from end to end, and its isoforms' lengths are then wrong;
- an exon without a probe between two that have one is often taken for captured, above all in a thin library, and so is
  one that the panel leaves out of a gene when it tiles most of the others, since how often spliced exons agree is one
  number for the whole library;
- in 119 simulated stranded libraries whose panels tile 5 to 50 genes, gene error sums to 3,503,238 fragments (0.8.3:
  5,187,267; capture not read: 7,861,469) and transcript error to 28,772,559 (34,875,895; 22,844,628), so on such panels
  reading capture still helps the genes at the isoforms' expense.

**Reading capture pays on average, not in every library.** Against not reading it, gene error falls by more than 1,000
fragments in 197 of 273 simulated captured libraries and rises by as much in 23. Transcript error falls by more than 5,000
in 131 and rises in 78, most of them with panels that tile every exon of 5 to 200 genes. Such a loss comes from where the
probes lie in one gene, so it tends to come back when the same panel is used again.

**Genes that share captured exons can trade RNA.** Where two genes overlap on exons that the panel holds, an error in how
strongly those exons are read as captured looks like RNA of the other gene, and the EM gives it some. Reading capture cost
more than 50,000 fragments of gene error, against not reading it, in none of 273 simulated captured libraries of 2 million
fragments (0.8.3: 6). In the worst it cost 39,056, where 0.8.3 lost 106,797. Read such genes as a group.

**Capture is assumed to deplete RNA as it depletes DNA** ([issue #46](https://github.com/mkiyer/rigel/issues/46)). The
capture-aware length reads the panel from gDNA and applies the same enrichment to RNA, so it assumes that off-target
RNA is depleted as off-target DNA is. Cross-hybridisation could make the depletion milder for RNA. This is untested,
and it matters most for the split between isoforms. One sample sequenced both with the panel and without it would
settle it.

**An unstranded captured library is unsupported** ([issue #4](https://github.com/mkiyer/rigel/issues/4)). Without a
strand channel, gDNA on the captured exons is told from RNA only through the neighbouring regions and the fragment
counts, so the split can be far off. Where gDNA is plentiful, much of it is usually booked as RNA. Where it is scarce or
the panel is small, RNA can be booked as gDNA: on simulated 50-gene captured libraries of 200,000 fragments the gDNA
error ran from −4,928 to +14,268 fragments.

Without strands a loud exon says nothing of its gDNA. In two simulated libraries of one captured panel at 5 % gDNA, the
loudest exon of one gene lies beside silent exons of a gene on the other strand and is taken for uncaptured, and more than
half of its gene's fragments go to that other gene: gene error is 562,122 and 905,059 fragments (0.8.3: 234,697 and
351,716).

Strands that are kept only in part do not repair it. An exome-captured mix of VCaP RNA and DNA at 2 million pairs, 478,591
of them DNA, run with more and more of its strands scrambled on purpose:

| fragments that keep their strand | all | 95 % | 90 % | 80 % | 70 % | 60 % | 51 % |
|---|---:|---:|---:|---:|---:|---:|---:|
| booked as gDNA | 365,393 | 288,393 | 232,920 | 176,030 | 149,235 | 140,557 | 139,997 |

Since 0.9.0 calibration looks for two signs of capture in a library that keeps the strand of fewer than 85 % of its
fragments, where a fragment tells RNA from gDNA less than half as well as with perfect strands. It warns, and sets
`unstranded_capture_warning` in `summary.json`, where it sees either: gDNA piled up at the genes' outer edges, where no
annotated RNA lies, or a capture reading that lays at least half of the exons' RNA to capture. The warning changes no
number and does not repair the library, and it can miss one. Nothing is said of a library that keeps between 85 and 95 %
of its strands, although it has begun to lose gDNA, as the table shows. A panel of a few hundred genes or fewer raises too
few edges to be noticed: the simulated 10-gene panel is not. It was raised on all 48 simulated unstranded libraries of 50
tiled genes that hold gDNA, on 4 of 16 where few genes are probed, on none of 8 where capture is weak, and on none of 52
without capture. Uneven strands hide more from it: of 90 simulated captured libraries that keep 50 to 85 % of their
strands, by a share that differs from transcript to transcript, it was raised on 66, and on 35 of the 49 whose gDNA count
was off by more than a quarter. Of 43 without capture it was raised on 6, all of them with RNA laid on the strand opposite
genes. The worst miss is one of 10 million fragments that keeps 70 % of its strands: 2,185,095 fragments are booked as
gDNA where 500,000 are. RNA that runs past the annotated gene ends raises the same edges, so an uncaptured library with
much of it could be warned about too.

At ordinary depth weak strands cost more. Five simulated captured panels at 5 % gDNA, thinned to about 35 million pairs
over a whole genome, hold 250,000 gDNA fragments together. With 10, 20 and 30 % of the reads turned to the wrong strand,
the errors of the booked gDNA sum to 8,564, 15,292 and 41,513 fragments (0.8.3: 20,203, 57,159 and 131,737) and the gene
errors to 59,212, 65,594 and 86,603 (0.8.3: 84,095, 120,697 and 217,261).

**A captured library that is nearly all DNA** cannot teach its strands when it holds only a few spliced reads. It is then
read as unstranded and belongs here. Simulated libraries of 99 % DNA with 0 to 300 spliced reads of random strand were
called 98.9 to 99.6 % DNA where the probes covered whole exons, and 51.7 to 76.8 % where they lay anywhere on the genes.
0.8.3 called 92.7 to 97.9 % and 48.4 to 89.1 %, but it took the strand of a read or two at its word, so its answer moved
with them. `unstranded_capture_warning` is set on every one of the captured ones. Take the DNA share of such a library for
unknown. Without capture they were called 99.8 % or more DNA.

The gDNA count stays wrong, in either direction. Aligned with STAR, the simulated captured library's gDNA error is +56,960
fragments of 500,004 at 5 % gDNA and −273,196 of 5 million at 50 %. An exome-captured mix of VCaP RNA and DNA, 20 million
pairs of which 4.8 million are DNA, was run with its strands deliberately scrambled. It books 2,258,599 fragments as gDNA
(1,837,918 in 0.8.3), where the same reads with their strands intact give 4,555,856. Use a stranded protocol for captured
libraries.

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
chunks in arrival order, releasing the earliest resident chunks as its candidate arrays grow. Typical paired-end libraries
(50–100M read pairs) fit within the default. The option bounds that buffer only. Beside it each scan worker holds up to
three chunks of `--scan-fragments-per-chunk` fragments (one it is filling, two finished in the scanner's queue), and the
spill writer up to two until they are written; the index, the fragments the second pass holds, calibration and the EM take
their own memory. Measured on an ENCODE K562 total RNA library at 8 threads, a whole `rigel quant` run peaks at about
6.1 GiB at 2 million read pairs and 20 GiB at 81 million, and takes about 5 and 23 minutes.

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
