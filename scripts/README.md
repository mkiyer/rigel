# `scripts/` — developer tooling

Developer tooling that is not part of the shipped `rigel` package. `tests/test_scripts_index.py` holds `design/`
against `CLAUDE.md`'s instrument table, and `profiling/` and the `_`-prefixed helper modules of `design/` and `sim/`
against this file, in both directions, and checks that every script imports and has a docstring.

## The four directories

| dir | what it is |
|---|---|
| `design/` | The instruments: the debug loop, the panel harnesses, the truth-scoring instruments. Indexed by question in `CLAUDE.md`'s table; each module docstring is its manual. The `_`-prefixed helper modules answer no question of their own: `design/_shared.py` (paths and a panel's conditions, `--set`, strata and the release scope, sharding), `design/_oracle.py` (the calibration oracle: the production accumulator run on the BAM split by true fragment origin, checked sum-to-full), `design/_oracle_arms.py` (the oracle cache, the certified per-object truth and the per-object scorer), `design/_capture_truth.py` (simulator gDNA capture factors for the paired length diagnostic), `design/_field_uniformity.py` (shared boundary placements and the variance of crossing totals), `design/_calibration_context.py` (per-context oracle scores and the analytic chance floor) and `design/_scan_cache.py` (the scan cache every calibration instrument reads) |
| `sim/` | The whole-genome condition grid over the simulator engine in `src/rigel/sim/`, plus the panel configs in `sim/configs/`. `simulate_reads.py` simulates a panel from its YAML through the helper modules `sim/_sim_config.py` (the YAML and its parser), `sim/_sim_abundance.py` (base abundances and the nascent modes), `sim/_sim_grid.py` (the grid, one condition at a time, and the manifest) and `sim/_sim_truth.py` (the truth tables); `design_suite_probes.py` designs the capture panel, which tiles whole genes, and `design_scattered_probes.py` designs three that do not. `panel.py` drives a panel through build, simulate, cache, align, score, report and status; the reference it builds on is carved by `build_suite_reference.py`, and the test chromosome is rendered from `sim/test_reference/test_chr.yaml` by `build_test_reference.py` (recipe: `docs/TESTING.md` §0a) |
| `profiling/` | Where the time and the memory go; this row is its index. `profiling/profiler.py` runs the whole pipeline on one library as a tree of named stages (the index load, the scan, the second pass, each index-derived geometry build, every calibration stage down to each sweep's builders and passes, every quant stage down to the locus EM), with calls, inclusive and self seconds, and peak and held RSS per stage. `--set SECTION.FIELD=VALUE` overrides any `PipelineConfig` field, `--scan-only` runs the scan alone for tuning its knobs, `--compare A.json B.json` joins two reports stage by stage, and `--self-test` falsifies the probe machinery with no BAM. Whether a change moved any number is `design/rename_identity.py --bam`'s question. Profile real libraries, never a panel condition |
| `publishing/` | The release scripts: `release.sh` cuts the release, `post_release.sh` finishes it once PyPI has the sdist, `conda_publish.sh` uploads a conda package |

## Standalone utilities

- `build_rrna_gtf.py` — Genome-agnostic de novo rRNA supplemental GTF builder (Python stdlib + `minimap2`). Aligns canonical rRNA precursor/subunit sequence(s) against any genome FASTA in streaming tiles, detects full-length and assembly-truncated (contig-end / `N`-gap) copies on either strand, projects nested subunits via exact CIGAR alignments, deduplicates against an existing user GTF, and emits single-exon `rRNA` + `rRNA_antisense` GTF records alongside a companion `.manifest.json`. Gate: `tests/test_build_rrna_gtf.py`.

## Shared storage on Slurm

From a batch script allocated two nodes with one task per node, run the following once.
Use the interpreter with the candidate installed. Both nodes must see the same interpreter,
checkout, working directory and parent directories. Choose a shared working directory
for the batch job and keep logs there.

```bash
python scripts/design/check_shared_storage.py "$shared_scratch" "$second_mount"
```

The script launches one job step per parent. It creates a private temporary directory,
checks shared readers and conflicting writers on both hosts, and checks contention in a
second thread. A child kills itself during publication of an empty file. The second host
must acquire the writer lock, find the interrupted staging link and recover cleanly. A
pass requires distinct hosts, hard links and a conflict response within five seconds.
Only the temporary directory is used. No existing run or index is required. A pass covers
the exercised paths. Recheck real index and scan cache updates on private copies as well.

## Resource comparisons on Slurm

Start a fresh `profiling/measure_command.py` process for each stage. It uses the first
requested logical CPUs from the job's Linux affinity mask. Give the tool the same
thread budget and, where possible, allocate one spare CPU for the observer.
Keep each tool's private work directory on the same filesystem and record the
filesystem, input hashes, versions and hardware. Use a separate path per trial.

```bash
# Run from the checkout with sample paths and a new scratch directory in the job.
mkdir "$trial/work"
python scripts/profiling/measure_command.py --cpus 4 --report "$trial/resources.json" \
    --work-tree "$trial/work" -- rigel quant --threads 4 --bam "$bam" --index "$index" \
    --assignment-mode fractional --tmpdir "$trial/work" -o "$trial/work/quant"
```

The JSON contains the command arguments. Keep credentials out of them. Check both the
wrapper's exit status and the report. The wrapper propagates a command failure and
fails if it observes a task exceeding its CPU set. An empty report marks an incomplete
measurement. The wrapper refuses to overwrite it. Use foreground commands that wait
for their workers. Cancellation stops processes in the command's private process group.

Linux reports wall and CPU seconds, I/O blocks and the highest individual RSS in KiB
among reaped processes. CPU includes child work accounted for at exit. Cached reads
may cause no I/O blocks. The observer samples the process tree and thread affinity
every 200 ms plus collection time. Peaks may be missed. Summed resident memory counts
shared pages once per process. Logical work bytes count regular files by path, including
pre-existing files and hard links. They exclude symlinks and output elsewhere.

Report quantification from a fixed BAM and the complete path from FASTQs separately.
For a sequential path add the stage times and take the maximum of stage peaks. Pair
trials on one node, rotate tool order, keep a warm-up separate and retain failed attempts.
Reconcile processed pairs, assignment totals, strand options and target sets on every
run before comparing times. Use `profiling/profiler.py` for Rigel's internal breakdown.

### Paired timing reports

Use `profiling/summarize_resources.py` to combine sequential stages on one host per
library and CPU budget. Record one row per stage in a tab-separated manifest with
the following columns. An alignment shared by several quantifiers gets one row in
each path, all pointing to the same report. Include a separate method with only the
quantification stage to measure a cached-BAM path.

| Column | Meaning |
|---|---|
| `library` | Fixed input identity, including the reference and strand design |
| `pairs` | Number of input pairs, including DNA |
| `cpus` | Number of pinned logical CPUs |
| `trial` | Optional warm-up 0 or measurement 1 through N |
| `method` | Comparison label such as `STAR+Rigel`, `Rigel-BAM`, or `Salmon` |
| `stage` | Unique name within a path, such as `star`, `collate`, or `quant` |
| `report` | Absolute JSON path or path relative to this manifest |
| `sha256` | SHA-256 of the JSON when the measurement was sealed |

```bash
python scripts/profiling/summarize_resources.py "$run/plan.tsv" --trials > "$run/trials.tsv"
python scripts/profiling/summarize_resources.py "$run/plan.tsv" --baseline STAR+Rigel > "$run/summary.tsv"
```

Each library must have the same methods at every measured budget and trial, with
a consistent set of stages for each method. The tool checks digests, exit codes,
observed affinity and pairing. Verify the input and output identities separately.
The manifest defines which commands make up each sequential path. Do not sum
overlapping pipeline stages. The report adds elapsed time, CPU time and I/O blocks,
takes the maximum of each peak, and leaves work size blank if any stage omitted
that measurement. It summarizes measured trials with median, minimum and maximum.
With `--baseline`, speedup is the reference time divided by the method time within
each trial, then summarized across trials. Keep the per-trial output to audit
variability, including warm-ups.

## The simulation and benchmarking workflow

One command per stage, each resumable; `panel.py status` names the next one.

```bash
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate rigel
export OMP_NUM_THREADS=1

python scripts/sim/panel.py build    --config scripts/sim/configs/gdna_ladder.yaml
python scripts/sim/panel.py simulate --config scripts/sim/configs/gdna_ladder.yaml --jobs 8
python scripts/sim/panel.py cache    --config scripts/sim/configs/gdna_ladder.yaml --jobs 8
python scripts/sim/panel.py score    --config scripts/sim/configs/gdna_ladder.yaml --jobs 2   # ~8.5 GB per condition
python scripts/sim/panel.py report   --config scripts/sim/configs/gdna_ladder.yaml
```

`score --arms base no_capture` reads simulated counts without building caches. For `oracle` and `noop`, run
`cache` first. A failed build or composition check stops the workflow. A [density check](../docs/TESTING.md#interpreting-the-oracle-field-check)
that fails or cannot run on every genomic reference leaves a composition-only table. The scan cache lets you rerun calibration
without rescanning. The oracle cache contains origin-split truth (`gdna` /
`annotated` / `nascent` partitions, checked sum-to-full against the scan cache, with the RNA split again by transcript
strand into `rna_pos` / `rna_neg`).

Rebuild both caches and the slot certificates when moving from 0.8.3 to this development tree.
The key now checks both native scanner and resolver binaries, the indexed reference sequence
digest and the transcript-to-gene mapping. Keep one panel root per build. `panel.py status`
reports file presence. Use `python scripts/design/preflight.py` to check the standard panels'
keys, including the link from every partition to the same parent scan. For Python changes to
fragment selection outside this key, run `panel.py cache` with `--force`.

## Checking two quant runs on the same input

Use completed output directories from the same collated BAM and index. From the checkout, run

```bash
python scripts/design/compare_repeats.py "$first" "$second" --top 10
```

The JSON report compares transcript, gene and nascent counts by ID and records locus prior
changes. Enable `--emit-locus-stats` when running Rigel to include solver stops. Use
`--check-counts` or `--check-priors` for exact regression checks. The command exits with status 1
if a requested comparison differs. Use `--allow-setting-changes` to compare thread budgets and check
the list of changed settings. For a stricter test use `--check-output`. It compares the six non-profile
Feather files byte for byte and checks the scientific sections in `summary.json`, including the splice
census. It excludes run metadata (time, command, configuration, its digest and the software version).
A change in serialization can therefore fail this check even if counts agree. The comparison holds
shared locks on both runs. Record the input and executable hashes separately (see `docs/TESTING.md` §0).

To check solver diagnostics too, collect both profiles with `--emit-locus-stats` and add
`--check-profile` to the comparison. It reports `changed_profile_fields` and exits with status 1
if a column was added, removed or changed at any locus. It aligns rows by locus, compares
values without a tolerance and ignores timers, worker counts and `is_mega_locus`. A run
without fitted loci needs no profiling table.

For a template-order stress test, start with one run per query name in a collated BAM.
Shuffle those runs using a fixed seed. The receipt includes the number of groups that moved.

```bash
python scripts/design/permute_bam.py "$bam" "$new_bam" --seed 10983 > permutation.json
```

Use a new output path. By default every template stays in its original block of up to 32,768
templates with all its alignments in order. Use `--shuffle records` to reorder records within each
template while keeping template order fixed. Use `--shuffle both` to combine the two interventions.
Given the same seed and block size, each permutation is the same on its own and in combination.
The receipt counts records that moved within their own template by position, including exchanges of
identical copies. Keep quantification settings fixed and use `--check-output` to compare each run
to the original. These are repeated measurements of one library.

## Does the solver depend on the unit of length?

For a direct numerical check, run a name-collated BAM through the default scanner
and calibration, then solve **the same scored candidates** five times.

```bash
python scripts/design/length_stability.py --index "$index" --bam "$bam" \
    --mode vbem --iterations 1000 --threads 1 --max-span 1 > "$run/lengths.json"
```

The probe multiplies all annotated, nascent and gDNA EM lengths by the same
factor and divides the intergenic rate by it. Each fixed-state candidate weight
changes by a common factor, which cancels in the posterior. The factors are
1, 1 ± 10⁻¹², ½ and 2. The last two change only the exponent for normal binary
values. Fractional assignment avoids counting a posterior draw as a solver change.

Each fit reports movement from the first fit. Each span is the full range across
all five fits on one label. Read the maximum, the sum of ranges and the number
at least one fragment wide separately for annotated transcripts, genes, nascent
spans, locus gDNA and total intergenic EM mass. A sum of ranges can involve
different endpoints on different labels. Use the stop counts and the number of
loci that changed stop or update count to distinguish a small spread from evidence
of convergence. A stable fit can still miss the true expression split.

The command writes the report before exiting with status 1 if any range exceeds
`--max-span`. Omit that option to measure without a threshold. A run without EM
units cannot establish stability and exits with status 2. Repeat with
`--iterations 10000` or another solver in a separate output file. Allow memory
for retained coverage weights and the extra fit. Use a fresh process per BAM
and record the input and build hashes alongside the JSON.

## How much evidence separates two nearby ends?

`design/end_information.py` checks a proposed simulation before fitting a quantifier.
Give each nested transcript pair a distinct `group`. Use the shorter spliced `length`,
the extension `gap` at **one** end (in bases), and total fragment `depth` (a positive
multiple of ten). For example, a single-row TSV can describe a 3 kb transcript
with a one-base extension at depth 300.

```bash
printf 'group\tlength\tgap\tdepth\npair1\t3000\t1\t300\n' > "$run/design.tsv"
python scripts/design/end_information.py "$run/design.tsv" \
    --insert-mean 240 --insert-sd 32 --min-insert 200 --max-insert 380
```

The model rounds independent normal insert lengths to integers and clips both tails.
Every allowed insert must fit the shorter transcript. The script uses signed 32-bit
counts and enumerates at most one million distinct insert sizes. Fragment starts are
uniform among legal positions. The total number of fragments is known. The five
possible long fractions (0, 10, 50, 90 and 100 percent) have equal prior probability.
Labels are shuffled. Each decision uses a single pair in one library, without names,
ranks, other genes, dose information or repeated measurements.

For short length `S`, extension `d` and insert `f`, a fragment from the longer
transcript has probability `p(f) = d / (S + d - f + 1)` of crossing into the extension.
Call this a mark. The output gives the average probability over inserts
(`mark_probability`) and the chance of no marks in a pure long sample
(`pure_long_no_marks`). For the example above that chance is 89.7%.

**Interpreting the bounds.** Give an oracle every insert length, mark and position,
including positions the sequence alone cannot identify. `oracle_lower_l1` and
`marks_only_l1` bracket its smallest expected sum of absolute errors on the two
counts. The lower bound applies to estimates made from this pair's reads alone under
the same assumptions. The upper value is achievable when the oracle uses only the
number of marks. Neither value guarantees a score for any individual draw. Leave
the original accuracy endpoint unchanged, including in strata where estimation
is difficult.

<details>
<summary>Why the bounds hold</summary>

Let `P` be the insert law and `p` its average mark probability. Conditional on the
long count `K`, the number of marks `M` is binomial with parameters `K, p`. Given
`M`, the marked reads have a common distribution across hypotheses. An unmarked
long read has insert law `Q(f) = P(f) (1 - p(f)) / (1 - p)`. The position given
the insert and a common start is uniform under either origin.

For two hypotheses `K, J` compatible with the marks, use the same random
permutation to choose which unmarked fragments came from the long transcript.
Conditional on this permutation, only `|K - J|` insert laws differ. Their joint
affinity is `h^|K-J|`, where `h = sum_f sqrt(P(f) Q(f))`. By Cauchy–Schwarz the
total variation distance is at most `sqrt(1 - h^(2|K-J|))`. Forgetting the
permutation cannot increase the distance.

For each cut between adjacent hypotheses, sum the joint probabilities with
`M=m` on either side to obtain `a, b`. A posterior median simultaneously minimizes
errors at all cuts. Its two-count loss contribution is twice the gap between
hypotheses times `min(a,b)`. Sum over cuts and marker counts for the upper bound.
Further observations leave at least this contribution times the overlap of
the two conditional mixtures. By convexity, one minus the average pairwise
distance bound, weighted by the conditional probabilities within each side,
is a lower bound on that overlap. A cut with zero mass on one side contributes
zero. With a single insert size the bounds coincide.

</details>

## Comparing tools on simulated FASTQs

Some tools learn adapter sequences or insert lengths from the first reads. Simulated reads can be grouped
by transcript and fragment length. Permute the **pairs** before that first step, then give every tool the
same FASTQs. With the output parent on scratch and enough space for one uncompressed copy in `TMPDIR`, run

```bash
python scripts/sim/shuffle_pairs.py "$truth/sim_R1.fq.gz" "$truth/sim_R2.fq.gz" \
    --seed 17401 --out "$run/pairs"
```

Inputs are four-line records in plain FASTQ or `.gz` with unique template names and paired `/1`, `/2`
suffixes or matching first names. The script sorts by keyed template hash, one scratch bucket at a time
(`--buckets` defaults to 64). If `TMPDIR` is unset, buckets go under the output parent. Only the largest
bucket needs to fit in memory. The new directory contains `R1.fastq.gz`, `R2.fastq.gz` and `manifest.json`.
The script reads both outputs back, checks strictly increasing keys, and verifies the pair count and
order-independent sum of pair hashes. It records ordered SHA-256 digests of the decoded interleaved input
and output. Changing the seed creates another ordering of the same library, never another replicate.

For a blinded comparison, add `--mask-names`. Both mates receive `p` and the same 32 hexadecimal
digits of the ordering key, then `/1` or `/2`. This removes simulator labels, header comments and
names repeated on the `+` line. Preserve the original truth separately. The seed and original
template name reproduce each key, so use this option only for blinding simulated data. The
manifest records the raw and masked input digests. The order-independent check compares the
masked pairs before and after the sort.

Compare unscaled assigned fragments against realized **annotated** counts. Supply one library at
a time, using the index and truth directory that generated it. The last two tools are optional.

```bash
python scripts/design/compare_counts.py --index "$index" --truth "$truth" \
    --rigel "$run/rigel" --salmon "$run/salmon/quant.sf" \
    --kallisto "$run/kallisto/abundance.tsv" --rsem "$run/rsem/sample.isoforms.results" \
    --featurecounts "$run/featurecounts.tsv" > "$run/comparison.tsv"
```

Use RSEM's default versioned IDs without appended names. For featureCounts, pass one sample
counted as fragments over exons grouped by `gene_id`, either the seven-column CLI table or a
two-column TSV with `gene_id` and `count`. Transcript measures are blank for a gene counter.
The `gene_*` columns compare totals after grouping. `excess`, `deficit`, `silent_mass` and
`missed_mass` describe transcripts. `within_gene` is the amount of excess canceled by deficit
inside genes. Transcript L1 equals gene L1 plus twice that amount.

Read `gene_gain_over_zero` and `transcript_gain_over_zero` alongside the ranks. Each subtracts
the corresponding absolute error from the observed number of annotated fragments, the error of
assigning zero to every target. Positive values count how many fragments of error a method saves.
A negative value flags a loss even if the method ranks first. The same calculation applies to a
single gene with `--by-gene`.

Use `--by-gene` for individual rows or `--transcriptome original.fa` for sensitivity scores
that combine exact spliced sequences and genes with matching sets of sequences. The FASTA must
cover the original annotated targets and their aliases, with sequences oriented to transcription.
Collapsed duplicates are scored at the representative gene for every tool. RSEM can report a
different original gene for a dropped alias. Its retained transcript IDs must match the index's
gene assignments. Inspect missing targets, alignment losses and signed pool errors alongside these tables.

Add `--end-groups` for a second transcript score. Each tool uses the same retained index.
Transcripts on the same reference and strand with the same intron chain link when both ends
are within the index's end tolerance. Links are transitive. `end_group_l1` sums absolute
errors after pooling each connected component. Singletons and truth-only IDs keep their own
errors. `end_groups` counts components of two or more annotated transcripts,
`end_group_transcripts` counts their members and `cross_gene_end_groups` counts components
spanning genes. These groups describe annotation geometry. Reads can still distinguish some
members, so report transcript L1 alongside this score. It can be used with `--transcriptome`.
Both sensitivity analyses require summary output and leave individual gene scores unchanged.

To trace a change in transcript error, choose two estimates of the same simulated library.
Check read-set and reference digests before pairing them. Count tables alone cannot establish
that the inputs match. Either side accepts `rigel`, `salmon`, `kallisto` or `rsem` with the
corresponding path above. Two versions of one tool work as well.

```bash
python scripts/design/compare_splits.py --index "$index" --truth "$truth" \
    --before rigel "$run/control" --after rigel "$run/trial" > "$run/splits.tsv"
```

For each gene, `movement` sums absolute count changes over transcripts. The two effects add
to the change in transcript L1 error. A positive effect means more error.

- `split_effect` changes the isoform proportions at a fixed gene total.
- `mass_effect` changes the gene total at fixed proportions. This can differ from the
  change in gene L1 because individual transcript errors can cancel.
- Each effect averages the change when made first and when made last. `interaction`
  is `split_last - split_first`. A large interaction means the order matters.

When just one estimate gives a gene positive mass, both orders use that estimate's proportions.
These arithmetic substitutions can imply infeasible read assignments. Check candidate support
and per-read source probabilities before interpreting a change.

To check how tightly a library constrains two transcript rates, list distinct pairs of retained
annotated IDs in a TSV headed `first` and `second`. Use a name-collated paired-end BAM.

```bash
python scripts/design/split_evidence.py --index "$index" --bam "$bam" \
    --pairs "$run/pairs.tsv" --loss-nats 1 --threads 1 > "$run/evidence.tsv"
```

The script runs a fractional VBEM fit with default calibration.
It checks one pair at a time using the scored candidates, effective lengths and direct counts.
Hold the pair's total rate positive and all other rates fixed. From **any** starting split,
moving to a first-member fraction in `[low, high]` loses at most the requested number of nats
in the full MAP objective. This numerical bound uses the retained rows before any solver
support restriction. It does not give a confidence level, a count range or a VBEM guarantee.

`loss_to_first` and `loss_to_second` bound the loss of moving **all** the rate to the named
member. `inf` means the bound cannot rule out unbounded loss. `first_only` and `second_only`
include direct counts and rows with only one member of the pair, even when other transcripts
compete. `inconclusive` gives no guarantee at this budget. Absent loci, different loci and
missing support have separate statuses and blank bounds.

Pairs can miss an ambiguity that involves both ends of a transcript. For example,
two alternative starts and two alternative ends make four combinations. A read that
identifies just one end may be compatible with two combinations, even if no two
transcripts have the same set of reads.

For a targeted check, supply a TSV headed `group` and `transcript_id`, with one
retained annotated ID per line and at least four distinct IDs in each group.
Keep the groups small. The search compares all pairs within a group and locus.

```bash
python scripts/design/split_evidence.py --index "$index" --bam "$bam" \
    --groups "$run/sets.tsv" --loss-nats 1e-4 --threads 1 > "$run/exchanges.tsv"
```

The eligible transcripts have positive EM effective length, at least one finite
score and no direct observations. Each result compares two mixtures, `first`
with `second` and `third` with `fourth`. All four score columns are distinct.
Within **each** mixture, allocate rate in proportion to the two reported lengths.
The same two scores occur on each affected unit for both mixtures, counting
missing candidates as impossible. Numbering, coverage votes and candidate
ordering do not enter the comparison.

If the length sums are `A` and `B`, the mixtures' contributions per unit of rate
are proportional to `1/A` and `1/B`. Exchanging the same amount of rate between
these mixtures preserves total mass and the pooled prior. With all other
contributions fixed, each affected unit can lose at most `|log(A/B)|` nats.
`loss_upper` uses the conservative bound `units × |A−B| / min(A,B)`. It uses
exact sums of the stored lengths and rounds the bound upward. This is a bound
on the mathematical objective given those inputs, before floating-point
evaluation by the optimizer.

`bounded` covers either direction of a single feasible exchange at the requested
budget. It cannot say how much rate is available to withdraw. Do not add the
exchanges together. `inconclusive` exceeds the budget, `no_pattern` found no
such quartet, and `no_locus` identifies members outside a solved locus. None
of these statuses establishes separate identification.

One shared isoform can affect the gene ranking even when the other isoforms differ. To test this,
use two of the same methods and paths as above. The example assumes `run` is a fresh scratch directory.

```bash
python scripts/design/paired_bounds.py --index "$index" --truth "$truth" \
    --transcriptome "$transcriptome" --first rigel "$run/rigel" \
    --second salmon "$run/salmon/quant.sf" --allocations "$run/witness.tsv" > "$run/bounds.tsv"
```

The first method's absolute error minus the second's is negative when the first has lower error.
`observed` uses the simulated labels. `lower` and `upper` let integer fragment truth move among copies
of each identical full transcript sequence. Both tools are evaluated at **the same assignment**.
The optional new witness file contains both assignments, separately for each endpoint. They can
differ between genes and transcripts. Assignment checks allow 0.00001 counts for solver roundoff.
An interval spanning positive and negative values means the sign can change. Treat near-zero
differences as ties.

For a titration add `--baseline "$clean_truth" "$clean/rigel" "$clean/salmon/quant.sf"`. This subtracts
the baseline difference and uses the same assignment across all four count tables. Check that the
RNA molecules really were held fixed. The program checks the gene map and realized RNA counts.
FeatureCounts provides only a gene endpoint. Unindexed truth is kept separate, and the comparison
uses the same alias policy as `compare_counts.py`. Only use this analysis when swapping labels would
preserve the sequenced molecules. Use replicate libraries to assess sampling uncertainty separately.

If several library pairs share one simulated RNA count draw, repeat
`--additional TRUTH FIRST_PATH SECOND_PATH` for each pair after the first. This reports the
sum of paired errors with a single allocation per draw (`panel_sum`). Independently optimizing
each dose could assign the same molecules to different copies. Use a separate invocation for
each independent draw. The script checks counts and target identity. Use the generation records
to verify the pairing and whether the protocol permits relabelling.

## Verifying a paired Rigel comparison

For real-read mixes, run the source audit **separately** for the mixture and its exact
RNA-only twin. Use an installation that reproduces the original quantification and a scratch
directory with room for an annotated BAM. The recorded BAM and index paths in the saved
configuration must still be valid.

```bash
python scripts/design/source_mass.py --quant "$frozen_run" --scratch "$TMPDIR" --output "$new_audit"
```

The input uses `rna:` and `dna:` query names. Each non-repeated name contributes one row to
`assignment.feather`, including withheld and excluded reads. The four probability columns are
`annotated`, `nascent`, `gdna` (within-locus), and `intergenic`. Total DNA includes the last two.
`locus_id` is −1 outside EM. Check the digest in `closure.json` before using a table, then join
the RNA rows by `key` and require identical key sets. Added WGS assignment and reassignment of
the pre-existing library are separate terms in the net DNA change. Source tags identify the
input libraries. They give no transcript-level ground truth.

With a development build that supports `unit_group`, add `--by-target` to audit the
transcript split. An extra pass reads the source tags and checks the order and eligibility
against the annotated BAM. The fit never sees these tags. The audit groups the final
fractional assignments by source, adds direct assignments, then checks each target total
and each source's annotated and nascent sums. Verify `targets_sha256` in `closure.json`
before using `targets.feather`. Its `dna` and `rna` columns are counts. Join `target_id`
to `transcript_id` in the quant table for rows where `is_synthetic` is false, and to
`nascent_id` in the nascent table for the remaining rows. Use the same reference in
both runs. At each target the net change equals the DNA-library count in the mix plus
the change in RNA-library counts. Compute that identity before taking absolute values.

Use `scripts/design/paired_score.py` when both fits assign source probabilities to the same simulated
templates. Its `--record` step uses fractional assignment and one thread per process. `--jobs` distributes
distinct conditions across processes. Budget memory and temporary space for an annotated BAM per process.
Give each arm its own output directory. Workers use private directories for temporary BAMs and
coordinate writes through a persistent file under `.locks/<condition>/`. Leave these locks in place.
Pairing checks the digest and loads the arrays through one open file. Keep outputs and temporary
files on scratch. A released 0.8.3 installation can still record a comparison arm.

```bash
for arm in base no_capture; do
    python scripts/design/paired_score.py --record --suite "$suite" --index "$index" \
        --conditions "$condition" --bam star_collated.bam --arm "$arm" \
        --out "$run/$arm" --work-dir "$run/work-$arm"
done
python scripts/design/paired_score.py --pair "$run/base" "$run/no_capture" \
    --out "$run/pairs.jsonl" --markdown "$run/pairs.md"
```

Here `suite` contains one directory per condition, `index` is the Rigel index, and `run` is a fresh
scratch directory. Use simulator alignments for a placement control. Check the withheld, excluded and
unassigned totals alongside loss on common forecasts. A lower mean error can coincide with fewer forecasts.

Record both arms again before pairing archived runs that lack input or build hashes. Within one condition
the BAM bytes and source totals must agree. Keep the build and settings of each arm constant across the
panel, even if the same change would apply to both arms. Two builds sharing a version can be compared in
different arms. The digest identifies Rigel's installed Python sources and native extensions. Record the
rest of the environment separately. Historical pair files remain readable with `--report`.

## Lint

```bash
ruff check src/ tests/ scripts/
```

Everything under `scripts/` must pass. Never `ruff format scripts/`: the formatter destroys the instruments'
aligned tables and banner comments.
