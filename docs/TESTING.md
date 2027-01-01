# TESTING — the panels, the gates, and what the suite can judge

The manual for Rigel's test substrates: the panels (§0), the test chromosome (§0a), the length-truth and STAR panels
(§0c, §0d), real libraries of which a part is known (§0e), the simulator (§1), the build commands (§2), the test suite
(§5), and profiling and identity checks (§6). Not here: the scope and its rulings (`DESIGN.md` §0b), how performance is
judged and the instruments' run order (`SUCCESS.md`), the standing pass count (`CLAUDE.md`), lessons (`TRAPS.md`).

Two rules govern the file: when a simulated axis is the axis being judged, gate the simulator on it
(`TRAPS: prove-the-substrate`); and prove a suite resolves the axis being changed before quoting a number from it
(`TRAPS: can-the-benchmark-resolve-it`).

## 0. The panels — one ladder and its side panels

`$RIGEL_RUNS` is the benchmark data root, outside the repository. Everything simulated lives under `$RIGEL_RUNS/suite/`
(the ladder, the fl-gap panels, the carved reference and its index) and `$RIGEL_RUNS/test_reference/` (§0a). No panel
keeps FASTQs: every scorer reads the simulator's BAM, and `panel.py align` rebuilds the reads from it.

**The ladder** (`scripts/sim/configs/gdna_ladder.yaml`) is the only panel the tool is ranked on.

| | |
|---|---|
| conditions | 16: gDNA `g00 / g05 / g50 / g98` × strand specificity `0.50 / 0.99` × capture off / on |
| depth | 10 M fragments per condition, fixed; the gDNA rate decides only the split |
| fragment lengths | identical for both origins (206 ± 98, truncated to [50, 500], reads of 100) — a forcing function, `DESIGN.md` §0b |
| sequence | known bases only (no fragment covers an `N` run); substitution errors at 0.002 per base, each oracle record's NM their count |
| nascent RNA | `mode: sparse`, `on_fraction 0.50` of spans on, level logU(1, 100) independent of the annotated level — a stress level, not real data |

| rung | g00 | g05 | g50 | g98 |
|---|---|---|---|---|
| rate (`f_gdna = rate/(1+rate)`) | 0.0 | 0.052632 | 1.0 | 49.0 |
| f_gdna | 0 | 0.05 | 0.50 | 0.98 |
| n_rna (the total is held) | 10.0 M | 9.50 M | 5.00 M | 0.20 M |

`g00` is the zero control on every stratum, never tuned on; `g05` is the 1–10 % corner real libraries live in. Three
levels is a floor (`TRAPS: a-single-level-panel-cannot-see-a-constant`). Report per stratum, never pooled.

**The depth is not a real library's.** Ten million fragments on chr21 and chr22 are as deep as about 350 million read
pairs over a whole genome, so a tenth of a rung is an ordinary library of 35 million. On the captured 1 % rung of the
low-gDNA panel a captured exon holds nine gDNA fragments at the median, and one at that depth. Judge a change to the
capture reader, or to what trains the density prior, on the captured rungs thinned to a tenth as well, at the panel's
strand specificity and at 0.9 (`TRAPS: a-deep-benchmark-masks-errors-at-ordinary-depth`).
`samtools view -b --subsample 0.1 --subsample-seed 7` keeps read pairs whole. The truth is then counted from the read
names that are left, not from the condition's tables.

**The fl-gap side panels** are never a ladder rung: the ladder equalises lengths, so it is a null for any mechanism
that reads a gDNA-vs-RNA length difference. The two arms have opposite sign (RNA is not reliably longer than gDNA), so
a real repair moves them in opposite directions; they share everything else with the ladder.

| | `suite/flgap_rna_long/` | `suite/flgap_rna_short/` |
|---|---|---|
| config | `scripts/sim/configs/flgap_rna_long.yaml` | `scripts/sim/configs/flgap_rna_short.yaml` |
| gDNA / RNA fl configured | 75 ± 20 / 250 ± 60 | 250 ± 60 / 75 ± 20 |
| conditions | `g50` × ss {0.50, 0.99} × capture {off, on} | the same 4 |

Read the realised gap count-weighted off each condition's `truth_fragment_lengths.tsv`, never the config
(`TRAPS: configured-lengths-are-not-realised`). A calibration mechanism is ranked here only on what stops before the
EM, because a length gap hands the EM part of the answer (`TRAPS: a-length-gap-bypasses-calibration`).

**The low-gDNA side panel** (`scripts/sim/configs/gdna_ladder_lowg.yaml`, `suite/ladder_lowg/`) is the ladder with four
gDNA rates between its `g00` and `g05` rungs, stranded only, everything else the ladder's own. The ladder steps from no
gDNA to 5 %, and a capture reader can fail between them (issue #1) or apply capture only in part, as 0.9.0 does at
0.1 %, where a probed exon holds a gDNA fragment or two and which one holds any decides between the isoforms (issue #83).

| rung | g001 | g003 | g005 | g01 |
|---|---|---|---|---|
| rate | 0.001001 | 0.003009 | 0.005025 | 0.010101 |
| f_gdna | 0.1 % | 0.3 % | 0.5 % | 1 % |
| gDNA fragments of 10 M | 10,000 | 30,000 | 50,000 | 100,000 |

Read each row beside the ladder's `g00` and `g05` rows, and each capture-ON row beside `quant_accuracy.py --arm
no_capture`.

**The high-gDNA side panel** (`scripts/sim/configs/gdna_ladder_highg.yaml`, `suite/ladder_highg/`) is the ladder at 90,
95, 99 and 100 % gDNA, stranded and not, captured and not, everything else the ladder's own (the owner, 2026-12-25: such
libraries are real and must be tested). A small part of the gDNA called RNA outnumbers the RNA there is, so read each row
in fragments beside the RNA it holds.

| rung | g90 | g95 | g99 | g100 |
|---|---|---|---|---|
| rate | 9 | 19 | 99 | 1,000,000 |
| f_gdna | 90 % | 95 % | 99 % | 100 % |
| RNA fragments of 10 M | 1,000,000 | 500,000 | 100,000 | 10 |

A capture reader must also be run on uncaptured libraries without gDNA, at several depths, with RNA of the other strand
and with strands kept in part (`TRAPS: false-capture-appears-without-gdna`). The ladder's `g00` rows cover only a small
part of this.

**The test chromosome's fl arms** (`scripts/sim/configs/test_reference_fl_{rna_long,gdna_long,equal200}.yaml`, the 30
conditions of §0a each) set gDNA / RNA to 100 ± 50 / 250 ± 150, 250 ± 150 / 100 ± 50, and 200 ± 100 for both. The
equal arm is the control: an fl-gap result that also moves there is an artefact.

### Every scenario is cached

Nothing in the loop *change calibration → re-run calibration → score against oracle calibration* re-scans a BAM.
`panel.py cache` builds both caches, and neither is invalidated by a calibration change:

| cache | holds | invalidated by |
|---|---|---|
| scan (`build_scan_cache.py`) | the accumulator payload | accumulator schema and deposit rule, BAM bytes, index graph, reaches, transcript models, resolver inputs and builds, and scan tally settings (including `sj_strand_tag`, excluding thread counts) |
| oracle (`<panel>/oracle_cache/`) | five origin partitions per condition (`gdna`, `annotated`, `nascent`, `rna_pos`, `rna_neg`), checked sum-to-full against the scan cache, and the certified `slot_truth.npz` | the same, and nothing else |

`panel.py status` reports presence. Run `preflight.py` to validate keys. The resolver digest covers
the two deployed native binaries (`_bam_impl` and `_resolve_impl`), the indexed FASTA digest and
the transcript-to-gene assignments. A different binary can invalidate a cache even at the same
Rigel version. Regenerate earlier whole scans, origin partitions and slot certificates together.
Use `--force` for changes to Python fragment selection outside the key.
Keep input files immutable during each build. Builders take the BAM identity before scanning,
check it again before publishing each partition and refuse changed bytes even when the
replacement has the same name, size and modification time. This detects replacement at
those checkpoints. It cannot detect a temporary change undone between two checks.

Each scan cache and each origin partition keeps its own `.rigel.lock`. Readers hold
a shared lock from the manifest check until both array archives are in memory.
A writer holds the exclusive lock while replacing the three files. Leave the lock in
place after a failure. Contention stops the operation immediately. Keep archived
directories without a writable lock immutable, and avoid concurrent updates from
older tools that ignore the lock. Finish all partitions before certifying their sum.
On shared mounts, require cross-host locking and close-to-open consistency. Test
with two clients, including a reader that first observed an absent manifest before
a writer completed a retry. It must immediately see the newly published scan.

Readers compare a panel's current BAM when present. Every partition must match its parent scan
even if the panel has been archived without BAMs. An offline check can verify consistency between
manifests but cannot validate the original bytes. For comparisons across builds, keep separate
versioned panel roots and record the executable and native library digests.

The optional effective-length truth cache is separate. Its key covers the probe configuration and bytes,
genome contents, genomic reference set, transcript models, aliases, reference lengths and fragment law.
Keep the genome FASTA and probe files available even on a truth cache hit. A scan cache uses the digest
in the index instead. Regenerate reads if a generating input changes.
Use `capture.configs` with explicit `off` and `on` labels for release comparisons. Named probe designs and
conditions without an explicit capture suffix are reported apart from the four standard strata.

### Repeatability on a fixed library

Record SHA-256 digests of the collated BAM, index data, wheel and installed native libraries.
Keep assignment mode, seed, EM settings and diagnostic options fixed. Quantify to fresh directories
twice at one thread, then at the target thread count. Run from a clean checkout with that build installed.

```bash
python scripts/design/compare_repeats.py "$first" "$second" --check-priors --check-counts
python scripts/design/compare_repeats.py "$first" "$parallel" --check-priors --check-counts \
    --allow-setting-changes
```

Review the reported settings for the second comparison. Only the intended thread budget should change.
Repeat in both fractional and sampled modes. A byte comparison of all six non-timing tables also checks
calibration, fragment lengths, row order and non-count fields. Run times in solver profiles vary.

Read each absolute count difference sum separately. An isoform swap can cancel within a gene, and
transcript, gene and nascent summaries overlap. Zero movement demonstrates repeatability for this input.
To test accuracy, compare with known truth. To test order sensitivity, use a name-collated BAM
with one group per template. Keep its source digest and move complete groups within blocks.

    python scripts/design/permute_bam.py "$bam" "$new_bam" --seed 10983 > permutation.json

Repeat with `--shuffle records` to test another collation of the same alignments, then with
`--shuffle both` to vary both orders together. Keep a separate BAM and receipt for each. Compare
each quantification with its original using the same settings and binary.

    python scripts/design/compare_repeats.py "$first" "$permuted" --check-output

This checks every byte in all six scientific tables and compares summary measurements, including
the splice census. Counts alone can agree while a tied hit changes an observed junction to
an implied splice. When both runs recorded locus statistics, add `--check-profile` to compare
the diagnostic fields by locus. This catches changes in stopping decisions, residuals and
support even when the six output tables agree. Timings, worker counts and the parallel
schedule can differ. Inspect `settings_changed` when varying the thread budget with
`--allow-setting-changes`.

The scanner adds up the binary64 weights in units of 2⁻⁸⁴ and rounds once per object. This covers every deposit because
a length fits an int32 and at most two objects share a slice. The solver orders units by their numerical inputs. With a
fixed seed, identical units may exchange sampled winners while preserving counts. Keep the inputs, reference, binary and
architecture fixed.

### Candidate validation

Use a fresh build and a separate output root for each revision. Record the commit, dirty
diff if any, package and input digests, command lines and the actual CPU allocation. Use
a clean working tree for the release comparison. Pin numeric library thread counts.
Run the suite with warnings as errors, exercise the installed wheel outside the checkout,
and run `scripts/design/preflight.py --full` against caches rebuilt for the same build.
A green preflight verifies dependencies and cache identity. It does not score the panels.

* **Shared storage.** Exercise shared reads, conflicting writers and
  interrupted publication from separate hosts on the actual storage mounts. A process-local
  lock test alone cannot establish correctness on a shared filesystem. Run the
  [two-node probe](../scripts/README.md#shared-storage-on-slurm) on each mount.
* **Estimates.** First check order sensitivity within a single build as above. Then compare
  versions on fixed inputs using truth. Report gene and transcript error by stratum.
  Compare stopping reasons and a longer iteration budget. Compare the matched controls with and without capture.
  Include a locus with viable transcripts that have no initial count. In MAP with
  no gDNA candidate, varying a pooled RNA prior alone must preserve the fit. Positive
  component weights must still change an ambiguous split.
* **Large loci.** Compare a chain of ambiguous pairs with a known split to one
  without a unique split, and include a pooled RNA prior. For long repeated fractional assignments, verify the class mass,
  individual count columns and posterior means against independently summed
  probabilities. Compare the pool totals with the locus-order reduction at one
  and eight threads. See `test_em_class_mass.py` and
  `test_scan_order_independence.py` under `tests/`.
* **Other tools.** Shuffle paired FASTQs together and mask simulated source labels.
  Reuse these exact reads and the same transcript models for each method. Report the
  alignment and quantification costs separately and together, and keep tool-specific
  defaults and strand settings in the run record. Keep all truth targets when reporting
  total error. Report missing targets and groups with identical spliced sequences separately.
  See the worked examples in [scripts/README.md](../scripts/README.md).

For a held-out comparison, specify the primary endpoint, direction, margin and unit of
resampling before reading results. Freeze the candidate and scoring scripts with the settings.
Keep failed fits in the record. Changes prompted by a held-out result need independent data
for confirmation.

## 0a. The test chromosome — where the message policy is developed

A synthetic chromosome designed one structure at a time in one YAML file, swept over 30 conditions and scored in
seconds, so a policy change is scored on every condition between edits; the ladder makes the shipping judgement.

| axis | values | where it lives |
|---|---|---|
| gDNA fraction | `g00` `g05` `g25` `g50` `g98` | `scripts/sim/configs/test_reference.yaml` |
| strand specificity | `0.50` · `0.70` (the transition) · `0.99` | the config |
| capture | off · on; about half the genes probed, half with no probe | the config, `test_probes.bed` |
| nascent RNA | ten transcripts (the twin block's `nasc`, `capnasc`), hand-authored below, near and above the annotated level | the `nascent_abundance` column |

Depth is 1.17 M fragments per condition. Five more configs differ from `test_reference.yaml` in one thing each: two
adversarial probe panels (`test_reference_probes_{junction,sparse}.yaml`) and the three fl arms (§0); three more are the
gDNA-depth ladder (§0c).

**The uneven-gDNA control** (`scripts/sim/configs/test_reference_cnv.yaml`) uses the same index, transcripts, fragment
laws and standard probes as `test_reference.yaml`, adding a Gamma-distributed gDNA level (shape 0.25) per 1,500 bp
block applied exclusively to gDNA. The four rows cross 5 % and 25 % gDNA with capture OFF and ON at strand specificity
0.99. Simulate with the panel command below using this config, score each row with `base` and `no_capture` on the same
BAM, and compare transcript L1, gene L1 and all three pools against the uniform-background counterparts in
`test_reference.yaml`. On OFF, any excess error measures the cost of mistaking spatial gDNA variation for capture. On
ON, uneven gDNA (both these 1,500 bp blocks and gene-scale copy-number segments) stresses the regime where gene totals
and the three pools improve markedly over `no_capture` while transcript allocation can be worse than `no_capture`.

```bash
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate rigel
T=$RIGEL_RUNS/test_reference
# 1. render the GTFs, abundances and probe BEDs (repo and runs dir) and the FASTA; `--check` only compares
python scripts/sim/build_test_reference.py
rigel index --fasta $T/test_chr.fa --gtf $T/test_chr.gtf --collapse-duplicate-transcripts --no-mappability --no-tsv -o $T/idx
# 2. per panel. ⛔ one panel's `cache` at a time, or a RIGEL_SCRATCH each: the panels share condition names
CFG=scripts/sim/configs/test_reference.yaml
python scripts/sim/panel.py simulate --config $CFG
python scripts/sim/panel.py cache    --config $CFG     # both caches, then certifies slot_truth.npz
# 3. score every policy on every condition — seconds
python scripts/design/policy_benchmark.py --panel test
```

A failed FIELD gate at certification is reported, not fatal: the row is then COMPOSITION-certified. ⛔ **Rebuild after
every edit to the YAML**: the FASTA, index, reads, caches and `slot_truth.npz` all describe the annotation they were
built from, and a benchmark on stale caches still scores the old annotation.

**How to read the benchmark — two halves, two bars.** `silent` is the measured floor. On strand-specific data the solve
of an exon from its own strands is excellent where these are informative, and a message can mostly only disturb it;
message passing exists for unstranded data, where the strands show nothing and the local solution is a default.

| rows | the bar |
|---|---|
| unstranded (`ss 0.50`) | the policy must win — this is what the message layer is for |
| stranded (`ss 0.99`) | the policy must do as little harm as possible — near 1.00× of `silent` is a pass |

`ss 0.70` rows count against neither bar. Never pool the halves, nor conditions within them; confirm on the ladder,
since a toy and the panel have inverted a ranking before (`TRAPS: panel-before-src`).

### The substrate — one hand-edited file, thirteen blocks

`scripts/sim/test_reference/test_chr.yaml` is the `rigel sim` scenario schema
(`genes → {gene_id, strand, transcripts: [{t_id, exons, abundance, nascent_abundance}]}`, exons 0-based half-open) plus
`probed` per gene and a `shadow_genes` list. Its header is the design record of every block.

| block | what it stresses | gene types |
|---|---|---|
| anchored twin | the message layer's five controls on one shape (exon 1 kb · intron 7 kb · exon 1 kb · intron 7 kb · exon 1 kb), each varying one bit — probed, nascent, unexpressed — × five abundance blocks | `clean` `nasc` `cap` `capnasc` `silent` |
| mono | single-exon: no junction, the gene edge the only message source | `mono` `capmono` + two unexpressed controls |
| isoform | a host and a second isoform, replicated across A ≫ B, A ≪ B, A ≈ B | `altstart` `altss` |
| walled | exon pieces with no licensed face | `chain` `tssalt` `tandem` `altlast` |
| terminus-cluster | ten transcript ends 126–147 bp into a shared last exon (after MIR99AHG) | `cluster` `capcluster` |
| both-stranded | a host and its antisense in one locus (after TTC28-AS1, PPM1F-AS1, a convergent pair) — the AMBIG substrate | `asin` `asinrev` `span` `conv` |
| sj+terminus | one boundary carrying a junction and a same-strand terminus (after RUNX1, LARGE1) | `sjterm` `capsjterm` |
| encompassing | a 20 kb single-exon antisense over a whole twin-shape host (after ENSG00000280007 over TUBA8) | `enc` `capenc` |
| in-exon | a 500 bp single-exon antisense inside the host's last exon (after ENSG00000273300 in UFD1's 3' UTR) | `inexon` `capinexon` |
| shared-exon | two spliced genes sharing one exact 10 kb last exon (after SMARCB1 × DERL3): one walled AMBIG exon | `shared` `capshared` |
| in-intron | a 600 bp single-exon gene in the opposite strand's first intron: walled, its only source its own termini | `inintron` `capinintron` |
| head-to-head | `conv` with the strands swapped: two 5' ends overlap (after TRMT2A ⟷ RANBP1) | `div` `capdiv` |
| tiny-exon | exons shorter than a fragment, seen only through their boundaries | `tiny` `captiny` `mixed` `capmixed` |

273 genes on a 7.93 Mb chromosome, equal + / − representation (a sign error is invisible on one strand; the builder
refuses an imbalance), abundances in half-decade molar ladders, annotated up the blocks and nascent down. The
`shadow_genes` on the blank contig `test_blank` are transcription the simulator draws and the index never sees: the
control for anything that trusts the annotation's notion of "pure gDNA". The scan withholds the spliced reads of the
two spliced shadows (U5, U6); their unspliced reads, and the single-exon shadows', are the control.

The GTFs, `test_abundances.tsv` and the probe BEDs are rendered by `build_test_reference.py` and versioned beside the
YAML (`tests/test_test_reference_renders.py` refuses a drifted render): the benign panel tiles each probed gene's exon
union 8 × 125 bp, the sparse panel centres one probe per exon, the junction panel places a two-block probe per
junction. The FASTA is generated from a fixed seed with a GT..AG motif at every declared intron, so the aligner, the
simulator and the annotation agree; the builder reports every problem at once, and `--self-test` perturbs each check.

⚠ κ is fitted from spliced reads, so a transcriptome of only single-exon transcripts calibrates as unstranded, with a
warning in the log (`tests/calibration/test_calibrate.py::test_an_empty_spliced_census_calibrates_as_unstranded`). A
stranded number needs many junctions, each with some ten pairs. With three, five, ten and twenty that agree a fragment's
strand keeps 0.02, 0.21, 0.77 and 0.98 of its information at ten pairs each, hardly more at any depth, and 0.00, 0.01,
0.29 and 0.55 at one (`EQUATIONS.md` §5.4). `rigel index` makes the synthetic nascent spans itself.

## 0c. The length's truth instrument and the gDNA-depth ladder

`scripts/design/ruler_vs_truth.py` scores the EM's capture-contracted length
(`capture_eff_length.transcript_capture_eff_lengths`) against the simulator's own: `CaptureSampler.partition_array` drew
the reads, so the truth is `Σ_w f_pre(w) · partition_t(w)`. Ratios are compared in the log, anchored on the fully
probed transcripts, per probed class and per kind (annotated multi-exon, single-exon, synthetic span).

Use a panel for `CalibrationDiagnostics` and `SweepDiagnostics`. They retain several dense tables across the
entire panel. The limit is 33,554,432 cells (slots × lattice points), or 256 MiB per dense float64 table.
Both regions and boundaries count as slots. The guard checks the initial grid and each instrumented sweep,
including any grid expansion. Reducing the block size does not reduce the final diagnostic record. Ordinary
`rigel quant` runs do not request this record.

```bash
python scripts/design/ruler_vs_truth.py --panel test --condition gdna_g05_ss_0.99_nascent_file_capture_on
python scripts/design/ruler_vs_truth.py --panel ladder                     # one line per capture-ON row
python scripts/design/ruler_vs_truth.py --panel ladder --condition gdna_g50_ss_0.99_nascent_mid_capture_on --scale
python scripts/design/ruler_vs_truth.py --panel test --condition C --module proto.py --out table.tsv
```

`shipped` is the length in `src/`; `oracle_gdna` feeds the same code the certified true gDNA per object, so the gap is
calibration's and the rest the length rule's or the geometry's. `--module` runs prototype rulers beside the shipped one
on the same calibration, and `--set` prices a config value on every arm. Read the classes apart: for the probed class
the formula is exact when its gDNA evidence is, in the unprobed class the bulk matters, and the partial classes carry
the junction price. `--scale` is the one-scale read-out of `SUCCESS.md`.

**The gDNA-depth ladder**: `test_reference_depth_d10.yaml` (117 k fragments) and `test_reference_depth_d100.yaml`
(11.7 k), each at `g00 g001 g01 g05 g25 g50`, and `test_reference_depth_full_lowg.yaml` (1.17 M at `g001 g01`),
stranded only, otherwise `test_reference.yaml`. They locate where the length's reference holds as gDNA fragments per
probed piece fall; `ruler_vs_truth.py --panel-dir` scores each set. Its transcript number is not a calibration result.

### Paired RNA and DNA capture factors on simulated data (#81)

Use `quant_accuracy.py` on a private copy of the panel and its index. Each arm must see
the same simulator alignments, config, seed and assignments. Pin scan, calibration
and EM thread counts. Compare `base`, `oracle_ruler`, `oracle_paired_ruler` and
`oracle_paired_ruler_noop` on the same conditions. The last must reproduce base
scores exactly. For each paired arm inspect `ruler_n_held` (zero), `ruler_truth_delta`
and `ruler_gdna_truth_delta` (maximum absolute candidate changes in bp) beside
`ruler_max_abs_delta` and `ruler_gdna_max_abs_delta` (changes actually applied).

Check the library row's `read_pairs` before interpreting changes in the pools.
The scan can withhold even a simulator alignment, for instance when a fragment
exceeds the length limit or has an unannotated splice. The sum of unique and
multimapping pairs less `n_gated_out` gives `n_counted`. The unrounded
`assignment_residual` is assigned RNA plus all DNA, including intergenic DNA,
minus this independently counted total. Check it against the numerical tolerance
of the experiment in every arm. Keep all simulated pairs in the accuracy score.
On aligned input, the unaligned counts overlap the scan exclusions and must
not be subtracted again.

The original ruler changes RNA lengths only on references that supplied DNA.
The paired arm prices **both** lengths on every reference, including spike-ins and
zero-DNA conditions. It multiplies each fitted uncaptured length by the corresponding
simulator capture factor. For gDNA the calculation precedes projection onto the
observed loci. It weights each admissible fragment start by the generating width
law and splits crossing mass among the touched boundaries, including the two
outer pieces and half of each interior piece on each side. The factor is captured
mass divided by mass at the off-target weight. The calculation respects masks
and the finite reference ends. Regions and boundaries with no generating
support keep factor 1 and are counted under `ruler_gdna_unsupported_*`.

This isolates the length substitution. The run retains the fitted fragment-length
laws, calibration, prior counts, placement scores and intergenic rate. DNA exposure
on references without DNA draws is hypothetical. The test requires positive
off-target weight and a uniform pre-capture DNA field. Read gene error and DNA
leakage alongside transcript error. These results depend on simulator knowledge
and cannot justify a production capture policy on their own.

## 0d. The STAR rung — aligned input, where a scan change is decided

Every ladder condition is also read from `<condition>/rustar_recommended.bam`: its reads aligned by `rustar` (STAR's
Rust port) with the MANUAL's recommended settings (`scripts/sim/configs/star_recommended.params.txt`). `panel.py align`
writes it once; a condition counts as aligned when its `rustar_recommended.align.json` records the aligner, its version
and the parameters, after the BAM was checked to hold every template drawn. `panel.py score --bam rustar_recommended`
scores the base arm against the same truth, adding what the aligner left unplaced by true origin (`unaligned_*`) and
the gDNA fraction's truth over what it placed (`gdna_frac_true_aligned`).

A scan change is decided here, pinned, fractional and per stratum, because these settings report the ambiguity that the
simulator's own alignments do not show; the simulator's alignments stay the regression check, which a scan change that
should not touch them leaves identical. The rung holds one realisation per condition.

Read gene error here with and without the 137 annotated genes on chr21's short arm. Of the read pairs STAR places there
64 % fit more than one place, against 6 % elsewhere, so which copy a pair came from is a guess. On the captured
libraries with strands these genes hold 18,166 of the 75,160 fragments of gene error at 5 % gDNA, and 15,612 of 64,743
at 50 % (the totals are those of `ROADMAP.md`), and on the simulator's own alignments 534 and 713.

## 0e. Real libraries of which a part is known

A simulator transcribes what the annotation holds and spreads its errors evenly, so a change to calibration is also run
on real reads, of kinds that its rule was not made on (`TRAPS: a-genome-we-drew-ends-where-its-annotation-ends`,
`TRAPS: price-it-on-archived-tissue`). A library itself has no truth. These have a part that is known:

| public libraries | what is known |
|---|---|
| yeast SRR453566, SRR453569 and SRR18362107, without strands, SRR28411571 and SRR10440983 with them; *E. coli* DRR100428 without, SRR13520040 and SRR5912835 with strands, which Rigel cannot see where no gene has an intron. The first two million read pairs of each | the gDNA: 105,263, 500,000 or 2,000,000 genomic pairs of the same organism are added to them |
| fly SRR2891763 and SRR891621, worm SRR2015492 and SRR3289724, mouse SRR3129827 and SRR868734, yeast SRR18362107: 50.0 to 57.4 % of their strands are kept | that strands so weak show next to nothing. What a change moves there from RNA to gDNA is most likely false |
| the captured DNA and RNA of one pool of ten cell lines (the SEQC2 onco-panel study, *Scientific Data* 2024, 11:892) | the source of each pair, by its name, in a mixture made pair by pair; and the part of the RNA that was captured, where the pool's uncaptured RNA is added |
| K562 total RNA (SRR3192412, 81 million pairs, and two million of them) | that it was not captured and that its own gDNA is far below 1 % |
| RNA of the line VCaP with its exome-captured DNA | the DNA, by the pairs' names |
| archived tissue that keeps its strands, captured or not | twice what lies against the only gene of a place, less the strand errors, is gDNA |

Count near-identical genes as one beside every number of genes (`SUCCESS.md`). Hold what a change moves against what
another draw of the same library moves (`TRAPS: compare-moves-with-moves`).

## 1. The simulated backbone

`chr21` + `chr22` + the 92 ERCC spike-ins, carved from the GRCh38 + GENCODE v46 sources of the production index. Two
genomic chromosomes and the spike-ins make the reference-id space non-trivial on the RNA and gDNA paths
(`TRAPS: one-reference-hides-refid-bugs`); every config states `gdna.genomic_refs: [chr21, chr22]`, since the engine
infers nothing (`TRAPS: annotated-is-not-genomic`). The lengths, 206 ± 98, are realistic, pre-capture;
capture selects for length (`f_post(w) ∝ f_pre(w) · total_eff(w)`), so ⛔ score against `truth_fragment_lengths.tsv`.

`rigel sim` builds (or is given, `index:`) a rigel index and simulates its transcript list, so what is simulated is
what `rigel quant` reads: the annotated transcripts plus the synthetic spans `index.create_nascent_spans` makes.

| | |
|---|---|
| nascent RNA is a transcript | a span's molecules are its `nascent_abundance`, on its own template, reads tagged `nascent_`. Under `sparse` a span is off with probability `1 − on_fraction`, else log-uniform over `abundance_ranges` |
| one multinomial over every RNA row | `prob ∝ abundance × capture-aware effective length`, annotated and span rows together |
| capture binds by genomic overlap, at the probe's strength | a probe binds at the strength its own sequence's GC content gives, falling at both extremes (`CaptureConfig.gc_optimum`, `gc_half_distance`); a fragment binds through ONE contiguous part of a probe, the one with the largest strength times overlap, never the sum: a transcript holding a probed junction holds the probe whole, while gDNA, a span and an isoform without the junction bind the better part, every part at its probe's one strength; gDNA and nascent RNA enrich alike |
| other physics of capture, each off by default | `CaptureConfig.pull_mode`: `linear_thresh`, a pull that starts at `overlap_threshold_bp` probed bases and is full at `overlap_saturation_bp`, whichever probes hold them, or `mean_probe_bases`, the share of the fragment that is probed. `probe_overhang_bp`: probes that reach out of the exons, over sequence that no annotated exon holds. `probe_layout`: one probe in the middle of a long exon, or on a part of it that is drawn. `strength_distribution`: a strength of its own for each probe, so an exon under `m` probes varies by a variance `V` over `m`. `design_exon_probes` lays such panels. With none of them set every draw is the same to the byte |

Capture depletes nascent RNA, and the post-capture lengths and abundances are the truth (`truth_summary.json`). With
`gdna.level_size` set, each reference has a gamma-distributed placement level per `gdna.level_segment` bases (default
100,000). The size is the gamma shape at unit mean. The field multiplies the existing gDNA placement weight under capture
and off capture. Disabling it preserves the draw stream. The oracle checks the allowed genomic references and zero
controls on every panel. Its within-reference uniformity check applies to even, capture-OFF conditions. Strand
overdispersion is a separate simulator setting.

### Interpreting the oracle field check

A fragment contained in a region contributes one observation. A fragment that spans
several contiguous boundaries contributes one incidence at **each** boundary.
`policy_benchmark.py` reports absolute errors in these incidences. The fragment
ledger in `calibration_vs_oracle.py` reports conserved mass separately.

Use `calibration_vs_oracle.py --by-context` to see two partitions of the
same absolute error. `by_context` groups regions by annotation type and
boundaries by their flanks. `by_origin` groups objects by the realized
oracle counts of gDNA and RNA. In the JSON, each `by_origin` entry also
contains its own `by_context` breakdown. Each table excludes empty objects and
includes spliced RNA at boundaries. Only the unspliced counts contribute
to the chance floor. A DNA-only object can lose DNA and an RNA-only object
can gain it. A mixed object can do either. These labels describe the
observed fragments, so they can change with sequencing depth.

Add `--capture-truth` on a uniform pre-capture simulation to compare fitted
gDNA lengths with the oracle paired ruler in §0c before assigning shares to loci.
The `capture_lengths` table uses the same fitted plain lengths throughout.
It reports summed effective bp and absolute errors summed **before** cancellation,
with factor 1 as the flat control. Boundary lengths use the conserved share of
a start. The table includes objects with no observed reads. A reference with no
DNA draws, including every reference on a zero-DNA rung, contributes only to
the hypothetical rows. Interpret these numbers separately from errors in
fragment counts and boundary incidences. The existing ranking is unchanged.

For the even-field check, link adjacent boundaries when a single unmasked
placement has positive opportunity to cross both. Each contained region and
each connected run of boundaries gets one score. Keep the raw per-slot flag
rate as a diagnostic. For a run with count sum Y, let E be the summed individual
opportunity and J the summed shared opportunity over unordered pairs of cuts.
Under uniform Poisson starts at rate ρ, Y has mean ρE and variance ρ(E + 2J).
Use the same variance calculation within each annotation class. The rate and
length distribution are estimated, so these checks do not supply p-values.

Require a squared mean of at least five times the variance to score a run or
region. Flag absolute standardized deviations above four. A flag rate of
0.001 or greater, an absolute class score above six, or a count at zero
opportunity fails the density check. Never pool references to pass a check.
One measurable region or run in one class fits its own rate and supplies no
test of uniformity.

In a new `slot_truth.npz`, `field_ref` and `field_verdict` record the reference
IDs checked individually and their results (`passed`, `failed` or `untested`).
Both arrays are empty when the field check is inapplicable to the whole panel
condition. `field_tested` requires an applicable test on every genomic reference.
`field_certified` additionally requires every test to pass. A skipped or failed
field check leaves valid composition scores available. Re-certify older tables
before using their density verdict.

The standard panels also omit R1-sense libraries (`ReadSimConfig.r1_sense` exists, gated in
`tests/calibration/test_strand_sense_convention.py`, but `run_condition_grid` in `scripts/sim/_sim_grid.py` does not
expose it); gDNA on the spike-ins, so gDNA's untapered crossing opportunity (`region_geometry`) is untested on a short
reference.

## 2. Building it — `panel.py`, one command per stage

`scripts/sim/panel.py` derives every path from one panel YAML; each stage is resumable and shells out to the
instrument that owns it.

```bash
export OMP_NUM_THREADS=1 RIGEL_SCRATCH=<scratch>   # else the instruments write tens of GB under /tmp
CFG=scripts/sim/configs/gdna_ladder.yaml
python scripts/sim/panel.py status   --config $CFG              # always first
python scripts/sim/panel.py build    --config $CFG              # index + capture probes
python scripts/sim/panel.py simulate --config $CFG --jobs 8
python scripts/sim/panel.py cache    --config $CFG --jobs 8     # BOTH caches — mandatory, §0
python scripts/sim/panel.py align    --config $CFG --aligner <rustar> --aligner-index <its index>
python scripts/sim/panel.py score    --config $CFG --jobs 2 --arms base oracle noop
python scripts/sim/panel.py report   --config $CFG --arms base oracle
```

`build` cannot carve the reference (it needs the source genome and GTF), so it prints the command and stops:
`build_suite_reference.py --fasta $REFS/genome_controls.fasta.bgz --gtf $REFS/genes_controls.sorted.gtf --refs chr21
chr22 --ercc -o $SUITE/reference`. ⛔ **`--force` does not reach `simulate`**: the simulator skips a condition whose
oracle BAM exists, so delete the condition directories before re-simulating. `status` counts an oracle condition
complete only with all five partitions; one row by hand is
`calibration_oracle.py --suite $SUITE/ladder --index $SUITE/rigel_index --build --condition <name>`.

## 5. The test suite

```bash
python -m pytest tests/ -q
python -m pytest tests/ --update-golden        # regenerate tests/golden/ after an intended output change
python -m pytest tests/ --seed-shift 1         # every simulated draw of the suite made anew
```

A test on a simulated draw holds what the method promises, not what one draw happened to show. `--seed-shift N` gives
every seeded generator of the suite another draw, so run a new or changed test under several shifts before trusting it.
A few tests still fail on one draw in twenty or so, where the bound is a statistical one. Tests that compare with one
draw's stored output (`tests/golden/`, the frozen tilt profiles, the simulator's frozen sample) fail under any shift,
and those failures carry no information.

The goldens use fractional assignment, one EM thread and a pinned seed
(`tests/test_golden_output.py`). Regenerate twice and diff after intentional numerical changes.
`tests/scenarios_aligned/test_multimap_counting.py` holds identical paralogs to the total and the shape
(`assert_identical_paralogs`: even, or a vertex, never between) with the EM run to convergence (`CONVERGED_EM`); never
fix it by moving a seed (`TRAPS: identical-paralogs-are-bimodal`).

**The accumulator's identities**, a closed stage kept as a regression check after any accumulator or native change:

| identity | holds | gate |
|---|---|---|
| C++ against the executable specification | byte-identical | `tests/native/test_accumulator_spec.py` |
| one BAM at 1/2/4/8 workers | all tally banks bit-identical, including float64 mass and inverse lengths | `tests/test_scan_order_independence.py` |
| `Σ region_start_count == deposited`; `deposited + deferred + dropped_* == offered` | exact | the same |
| the origin partitions sum to the full payload | exact on counts, within the representation on float64 | `scripts/design/_oracle.py` |

**A multimapping fragment is one fragment with several placements** (`DESIGN.md` §4), the rule stated once in the
specification's `Accumulator.offer` and held three ways: `tests/native/test_multimapper_offer.py` case by case,
`tests/native/test_multimapper_native_parity.py` array by array against `AccumulatorSet::offer`, and
`tests/test_second_pass_placements.py` for the placement term and the draw.

**The capture-contracted length is gated per object against the deposit rule**: every placement of every fragment
width runs through the reference accumulator (`tests/native/_accumulator_reference.py`), holding each piece's contained
share and each boundary's and junction's conserved share to 1e-12 (`test_effective_length.py` and
`test_capture_eff_length.py`, `test_each_share_is_what_the_deposit_rule_gives_the_object` and its gDNA twin) — per
object, never on the total (`TRAPS: conservation-misses-mis-attribution`), on pieces shorter than a fragment.

**The EM's two length tables** are gated on the design's argument (`DESIGN.md` §8.3) in
`tests/calibration/test_shared_length_law.py`: equal chemistry under capture is one table, and under a capture that
saturates next to one; of a real gap the tables keep the part that neither capture nor chance can make; and they move
without a step, no further than the measured laws are supported. `tests/calibration/test_fl.py` holds each law's
variance and its support: no region between the genes and no spliced fragment sets a law by itself.

## 6. Profiling, timing and numeric identity

**Profile on a deep, real, high-complexity library**, never a panel condition or a toy; a sparse library is
a smoke test (`TRAPS: a-profile-share-is-a-ranking`). **Read a timing only from a back-to-back A/B pair**:
untouched stages drift between sittings, so alternate the arms in one sitting and check the untouched stages read
1.00. `scripts/profiling/profiler.py` runs the pipeline as a tree of named stages with per-stage peak and held RSS
(`--set`, `--scan-only`, `--compare`). A native port inside the sweep is held to the transfer gates
(`tests/calibration/_transfer_harness.py`, against `_solve_impl.testing`'s `transfer_prepare` and `transfer_pass`).

**Every rename or refactor is a proven numeric no-op, and every speed-up the same within a tolerance**
(`scripts/design/rename_identity.py`): `--freeze` a reference once from the tree a stage starts on, then `--check` each
step against it, on a ladder condition and on a real library (`--bam`). A speed-up runs `--check --rtol 1e-9`, which
holds the payload, the calibration result and the tables' lengths and priors to the frozen values and reports the EM's
outputs (its counts, and the gene's abundance-weighted length); those are judged against truth on the ladder (`panel.py
score` on both trees, `RIGEL_ARMS` apart, per stratum), since the EM's split of near-tied isoforms moves with any
last-bit change. The default `--reference` does not exist and prints ⛔ rather than failing, so pass it and read the log.
The references of 2026-11-17 (`$RIGEL_RUNS/arms/2026-11-17_identity`) are of a tree before 0.8.0 and fit no later one.
So freeze new ones first, with the full digest (all four output tables, every payload and calibration value): these
commands with `--freeze` in the place of `--check`, and `identity_head_{g00off,g50u_on,g50s_on}.json` for the zero
control and the two capture-ON strata beside them:

    P=<the folder of the new references> S=$RIGEL_RUNS/suite
    python scripts/design/rename_identity.py --check --suite $S/ladder --index $S/rigel_index \
      --condition gdna_g05_ss_0.99_nascent_mid_capture_off --reference $P/identity_head_g05off.json
    python scripts/design/rename_identity.py --check --index $RIGEL_RUNS/refs/rigel_index \
      --bam <the VCaP mixture's STAR alignments, collated> --reference $P/identity_head_vcap.json
