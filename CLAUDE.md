# CLAUDE.md

A session primer: what Rigel is, where it stands, where a change goes, and how work is done here. Git holds the history
and the eight docs below hold the detail; open problems are GitHub issues.

## What Rigel is

Rigel is a Bayesian RNA-seq transcript quantifier that separates RNA from genomic-DNA contamination. The pipeline:
1. A single-pass C++ BAM scanner tallies fragments per genomic region.
2. A **calibration** stage splits each region's unspliced count into gDNA and RNA.
3. A per-locus EM assigns RNA to transcripts.

The PyPI package is `rigel-rnaseq`. The import and CLI are `rigel`. The development build is 0.9.0.dev1
(`pyproject.toml`). The last release is 0.8.3 (2026-12-15). See `CHANGELOG.md` for unreleased changes.

## Axiom 0: RNA is RNA

There are three populations: `gDNA`, `RNA+` and `RNA−`. "Mature" and "nascent" are not populations. The only
distinction is whether a fragment **is spliced** (certified RNA) or **is not**, and the unspliced ones are the whole
deconvolution problem. The population set at a slot follows from the annotation:

```
T(slot) = {gDNA} ∪ {RNA+ if statics.free_pos[slot]} ∪ {RNA− if statics.free_neg[slot]}
```

A population set with more than three members, or "mature/nascent" in a solver question, violates the axiom. An output
reports RNA as **annotated** (reference transcripts) or **nascent** (Rigel's synthetic spans). Nascent RNA is modelled
for robustness, so a number measured at the panel's nascent share is a stress reading, never a design driver
(`docs/DESIGN.md` §0).

## Where things stand

0.8.1 was released on 2026-11-30 with two changes:
- the **no-RNA hypothesis** (`rna_presence`, layer 5). An object no spliced molecule certifies may hold no RNA at all,
  every unspliced fragment gDNA, at a prior fitted per annotation class from the library;
- the simulator's **uneven gDNA background** (`gdna.level_size`).

0.8.2, the same day, fixed the conda build only.

0.8.3 was released on 2026-12-15. It holds **a deep library's memory** (issue #39, 2026-12-01). On an 81 M-pair K562
total RNA library, 0.8.2 peaks at 60 GiB, and its sampled run does not finish. 0.8.3 runs it in 34 min at 31 GiB. No
number moves except which fragments the sampled repair moves.
- The held fragments are moved and drained in slices.
- A locus reads its candidates off the partition.
- The sampled repair searches in phases.
- A deep locus's EM runs on all its threads, its E-step two or four columns at a time.
- The sampled repair holds a bit a candidate.
- Calibration reads its tilt integrals back across its refits.

0.8.3 also holds:
- **a two-component negative-binomial capture reader** (issue #118) behind a test of the whole library. 0.9.0 replaced
  both;
- **cross-capture transfer** (issue #135): an RNA level crosses to a neighbour only where there is evidence for it.
  0.9.0 keeps the intron's Bayes factor and tests the rest where a level is sent (`docs/EQUATIONS.md` §12);
- **calibration's binomial strand term** (`8b65f1e7`, 2026-12-13; `docs/EQUATIONS.md` §5.1): replaces the fixed-variance
  Gaussian strand term, removing the 50-gene panel's 298,453-fragment annotated-to-nascent shift;
- **the short-anchor microhomology rule** (`2528b459`, 2026-12-12; issue #117; `docs/DESIGN.md` §3.1–§3.2,
  `docs/EQUATIONS.md` §16.5): reads microhomology-only splices as unspliced and prices intron runs at the library's `NM`
  mismatch rate (index format 14). Its twin rule keeps the
  other strand's transcript (`f1ac2853`, 2026-12-15). Retrocopies and template switching moved to issue #140;
- **output integrity, NFS locking, early preflight, read-only readers, BAM digest, and EM diagnostics** (`summary.json`
  schema `12`; `docs/DESIGN.md` §9.6, §10): persistent regular-file `.rigel.lock` cross-host NFS locking acquired with
  read-only preflight before `TranscriptIndex.load`, managed-entry `lstat` preflight, fail-closed `config_sha256`
  retirement, reserved `0600` `.rigel-pending-modes.json` permission recovery across failed runs, read-only run-directory
  support for `rigel report` and `rigel export -o`, `retired_modes`, `annotated_bam_published`, pass-2 BAM
  `template_digest` + NM/base check, EM stop diagnostics
  (`squarem_stop_reason`, `squarem_final_delta`, `em_fixed_point_residual`), and a runtime warning when capture is
  detected on an unstranded library (issue #4);
- an opt-in rRNA reference builder (issue #122), which 0.9.0 replaces by `rigel rrna`;
- the crash fix of issue #111 and cleanup of issues #116, #80, #81.

Bar 1's stranded capture-ON 5 % row ships stated at **`9.70 %`** (`(84,231 − 35,709) / 500,004`, issue #91). Bar 5 holds
on **24 / 24** genome-wide core rows against `v0.7.1` on both genes and transcripts. The original comparisons are in
the documents of the tag `v0.8.3`.

**0.9.0 is in release-candidate review** (0.8.4 was never released; its fixes are here). **Its index format is 15**
(rebuild every index in a fresh versioned directory) and **`summary.json` schema is 13**. The measured comparison with
0.8.3 and what got worse are in `docs/MANUAL.md`, *Accuracy against 0.8.3*. These changes move numbers:
- **the EM converges** at most loci 0.8.3 stopped at its budget (`docs/DESIGN.md` §9.6): better isoforms on the
  benchmark's uncaptured libraries aligned with STAR, worse on 50-gene panels and on the test chromosome. The counts are
  the EM's own fixed point, no longer read once more from its shares;
- **the capture reader is new** (`docs/DESIGN.md` §7.2, `docs/EQUATIONS.md` §11b). Capture belongs to probes, so an
  object is read from the gDNA within a fragment's length of it and is never read by its gene (the owner, 2026-12-22).
  The background is the solve's own intergenic law, and everything else it needs is estimated from the library. Much RNA
  masks an exon's gDNA, so whether the exon is captured is inferred jointly with its edges and, across each splice, the
  edge at the other end: an exon and its edge are one as far as a fragment reaches, and beyond that the agreement is
  estimated. The strands distinguish RNA of a strand without a gene from capture. Two kinds of evidence show whether the
  library was captured at all, and they are added up to a chance, with no cutoff (the owner, 2026-12-26, who refused the
  third of the RNA that decided before): the exons beside an intron, by the fragments that cross their ends, as far as
  the intron is empty and long enough to show it, with a gene as one piece of evidence however many exons it has, and
  the library's own RNA, compared only where exactly the same transcripts lie, at neighbouring junctions that the same
  annotated transcripts use. No gene decides for a library: one gene by itself counts at a few to one. As far as strands
  are kept they tell gDNA, which lies on both, from RNA that the annotation lacks, which lies on one. Without them a
  reading is partly made from RNA, and RNA that follows it counts for less. The reader replaces 0.8.3's two regimes and
  library test;
- **the gDNA background is the mean over the likely laws of what lies between the genes** (`docs/EQUATIONS.md` §7.1),
  each with its own share of regions that RNA reached, where 0.8.3 assumed one region in a hundred. A library with
  little gDNA and much unannotated transcription no longer takes that transcription for gDNA;
- **a composition message is read under a law of how often a neighbour differs**, not a width fitted to the pair
  (`docs/EQUATIONS.md` §3.5h);
- **an RNA level crosses as a lower bound alone**, as a gDNA level does, since capture only raises one (`docs/DESIGN.md`
  §6b);
- **an intron's gDNA is read from its total count** by the intergenic law (`docs/EQUATIONS.md` §7.1);
- **the exons have a gDNA density law of their own** (`docs/DESIGN.md` §7.1);
- **the strands are read for what they are worth in every library**, by one law without a switch (`docs/EQUATIONS.md`
  §6, §7.5; confirmed for 0.9.0 in `docs/DESIGN.md` §5.3): the junctions measure how alike the strands of one place's
  fragments are, and how many of them agree, not how deep they are, shows whether the library keeps its strands (§5.4).
  What the strands do not show of a capture the ends of the exons beside an intron do (§7.4). That one chance weighs
  the exons' law, what an object beside the genes counts for above the background, and the no-RNA hypothesis where no
  splice could refute it. All were settled on public reads of eight organisms (2026-12-26);
- **missing splices are evidence against RNA on exons**, never on introns (`docs/EQUATIONS.md` §9h);
- **the split's integral follows the fitted gDNA law at its own knots** (`docs/EQUATIONS.md` §9g), so no peak falls
  between two nodes, and `gk7_integrate` exits early when unsplittable width-floor panels already exceed tolerance
  (`a1559e03`, settling issue #138); the capture place-law optimizer `_climb` uses tolerance `1e-12` with lazy
  rescaling on sparse low-loss libraries (`4803f732`);
- **the bases decide what counts as spliced** (`docs/DESIGN.md` §3): one base that is the intron's and not the next
  exon's rules a splice out, whatever mismatches the read has, and two mates of which one holds such a base in the
  other's junction are no molecule. A gap of under four bases between two exons is no intron;
- **ribosomal RNA genes are part of the reference.** `rigel rrna` adds them for any animal, plant or fungus, and `rigel
  index` refuses an annotation without them (the owner, 2026-12-25);
- **file-safety, index diagnostics, and report clarity** (zero count changes; index format stays 15, schema stays 13):
  same-run `--annotated-bam` ownership bound to `.rigel.lock`'s inode with lasting `config_sha256` in
  `.rigel-annotated-bams.json` (single-pass BAM SHA-256 per rerun, refusing `cp -r` copies while preserving `mv`
  renames and Snakemake `summary.json`-only deletions), strict preflight refusal on external `rigel export`, moved-tree
  rebased input protection, `rigel sim` path-separator and existing-output guards, `rigel rrna -o` and `rigel index -o`
  foreign-target guards (issue #186, issue #148); `rigel index` warns and records `wrong_strand_genes` in
  `manifest.json` when canonical opposite-strand splice motifs outnumber annotated-strand motifs (issue #174); native
  C++ and Python P1 edge-case/NaN guards (issue #80, issue #148); `rigel report` shows three honest capture labels
  (`Seen on the exons`, `Seen in the RNA alone`, `Not seen`) + `exons_raised` beside applied `chance` (issue #183),
  surfaces `TPM on transcripts with an effective length ≤ 10` (issue #182), and documents `em_effective_length` as an
  internal EM diagnostic (issue #157).

A library is warned about where it is likelier captured than not, by that one chance, for the part of its information that
its strands do not show (`docs/EQUATIONS.md` §7.4). The warning changes no number, and an unstranded captured library
stays unsupported (issue #4).

See the issue tracker for open problems and `docs/TESTING.md` for the experimental controls.

An accuracy number is reported in fragments, never as a percent of a previous version: each pool's signed error, then
gene absolute error, then transcript absolute error (the owner, 2026-12-10; `docs/SUCCESS.md`). The assessment and the
order of work are in `docs/ROADMAP.md`, at its top and under Next.

### 0.8.0 history & working pointers

The full 0.8.0 development and validation history is in git (`docs/ROADMAP.md` at the tag `v0.8.3`), and the release
notes are in `CHANGELOG.md`.
- **Every error is read per object** (the owner, 2026-11-21): Σ|estimate − truth| over objects, never a library net
  (`docs/SUCCESS.md`). Bar 5 holds on every in-scope row (0.9.0 against 0.7.1 on 24 of 24 rows); bar 1 holds on
  every row except stranded capture ON at 5 % gDNA (`8.64 %` in 0.9.0, `9.70 %` in 0.8.3; issue #91), which ships
  stated.
- **No session has a pass bar:** each improves the current state, and what is left ships stated in `docs/MANUAL.md`.
  One `src/` writer at a time, in the main checkout.
- The **capture reader** is developed together with the owner. Its working memory is `docs/dev/CAPTURE_IDEAS.md`.
- Everything retired at the 2026-11-03 reset is in `$RIGEL_RUNS/archive/cleanup_2026-11-03/`.

## The 0.8.x scope

The ruling is in `docs/DESIGN.md` §0b.
- **Two primary numbers.** Neither stands in for the other:
  - the transcript table against per-transcript truth (`quant_accuracy.py`);
  - the calibration result against an oracle calibration (`calibration_vs_oracle.py`, `prior_vs_oracle.py`).
- **The pinned A/B.** Run with `--set scan.total_threads=1` and `--set em.assignment_mode=fractional`, so the pair is
  exactly reproducible. Read genes and pools beside the transcript table.
- **Strata.**
  - In scope: unstranded × capture-OFF, stranded × capture-OFF, stranded × capture-ON.
  - unstranded × capture-ON is **deferred**: reported on every benchmark, but not a release requirement.
  - Every score is read per stratum, never pooled.
- **Fragment length.** The EM's two length tables are one shared law unless the data show a difference capture cannot
  make. The ladder gives gDNA and RNA equal lengths on purpose; length mechanisms are judged on the fl-gap panels, in
  both directions.

## The docs

| | |
|---|---|
| `docs/SUCCESS.md` | **Start here.** How performance is judged, and the instruments in run order |
| `docs/ROADMAP.md` | The state, and the ordered next steps |
| `docs/TRAPS.md` | Mistakes already made, as named rules |
| `docs/EQUATIONS.md` | The derivations the code depends on |
| `docs/DESIGN.md` | What is built and the rulings behind it. §0 is the binding vocabulary |
| `docs/TESTING.md` | The panels, the test chromosome (§0a), and the gates |
| `docs/MANUAL.md`, `docs/PUBLISHING.md` | The user's manual and the release procedure |

Every open problem is a GitHub issue (https://github.com/mkiyer/rigel/issues). Open `release-blocker` issues block
the next release; other limits ship stated in `docs/MANUAL.md`.

- **One home per finding.** When a finding settles, move it to its home and delete it where it was: an open problem to
  a GitHub issue, a lesson to TRAPS, a ruling to DESIGN, a derivation to EQUATIONS.
- **Cite an open problem as `issue #N`**, and a TRAPS rule by its name, e.g. `TRAPS: name`. A fix's commit says
  `Fixes #N`; a refusal closes as not planned, with the number that killed it.
- **`docs/dev/` is the sandbox.** Nothing there is authoritative and nothing may cite into it.
- **The source cites no doc and no issue.** `tests/test_docs_boundary.py` gates these rules.

## Where a change goes: the calibration layering

An import may point down a layer or sideways, never up. `src/rigel/calibration/_layers.py` is authoritative and
`tests/calibration/test_layering.py` enforces it.

| if the change is about… | it goes in |
|---|---|
| shared vocabulary, region bitmask, chain, bisection | **0 · vocabulary**: `errors` `signature` `region_chain` `numeric` |
| what a fragment tally means | **1 · payload view**: `splice_graph` `substrate` `region_arrays` |
| how many places a fragment could have sat | **2 · opportunity**: `effective_length` `capture_eff_length` `sj_opportunity` `gdna_opportunity` `gdna_density` `fl` `shared_length_law` |
| one slot's own numbers and ψ | **3 · geometry + the per-slot solve**: `region_geometry` `simplex_logodds` |
| which strand a fragment came from | **4 · strand**: `strand_balance` |
| how dense a component is, and the priors | **5 · density and prior**: `landscape` `capture_efficiency` `intron_departure` `lock_departure` `other_strand` `rna_presence` `splice_evidence` |
| what one neighbour sends another | **6 · the solve**: `sweep` + `diagnostics` + `messages/` |
| turning the solve into a result | **7 · assemble**: `calibrate` `priors` `result` `track` |

The sweep is one native call (`native.solve_blocks`). `message_policy = "transfer"` ships; `"silent"` is the measured
floor.

## Working rules

- **Prototype outside `src/`, A/B against what ships, then land.** Derive first. Prototype outside the main tree (C++
  in a worktree, Python beside it). A/B against what ships on the same conditions. Change one mechanism at a time.
- **No magic numbers.** A fixed number lives in `config.CONSTANTS` with the reason for its value. A run setting lives
  in `PipelineConfig` or `IndexConfig`. `tests/test_constants.py` refuses a bare module constant.
- **A falsification test first**, verified failing. Then break the fixed code and watch each gate fire.
- **Score against truth.** Vary one thing per experiment. Re-record the baseline from the current tree in the same
  session, and score against the oracle BAM's read names, never against the previous run.
- **No legacy, no backwards compatibility, no speculative code.** No version suffixes in file names, and no Greek
  letters in identifiers.
- **Real data is a test input, never a design input, and nothing is settled on simulations alone** (the owner,
  2026-12-26). A rule that is best on simulated libraries is tried on public ones drawn at random before it ships. Read a
  timing only from back-to-back A/B pairs.
- **A speed-up is held to a tolerance, not to the bit** (the owner, 2026-11-22): the payload, the calibration result
  and the tables' lengths and priors within `rename_identity.py --check --rtol 1e-9` of the tree it starts from, and
  the EM's counts unmoved beyond noise against truth on the ladder (`panel.py score`, A/B per stratum): the EM's split of
  near-tied isoforms moves with any last-bit change. Write the clean, fast
  formulation; no contortion to keep the last bit.
- **Renames and refactors:** run `rename_identity.py --check` after each stage.
- **The owner drives commits.** Do not commit unless asked.

## Build, test, lint

Everything runs in the `rigel` conda env, which holds htslib and the compilers.

```bash
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate rigel
export OMP_NUM_THREADS=1                        # always, when benchmarking or comparing runs

pip install --no-build-isolation -e ".[dev]"    # rebuild after ANY src/rigel/native/ change
python -m pytest tests/ -q
python -m pytest tests/ -q 2>&1 | grep '^FAILED' | sed 's/::.*//' | sort | uniq -c   # the failure set
ruff check src/ tests/ scripts/ && ruff format src/ tests/   # never format scripts/
python scripts/design/preflight.py --full       # every instrument's --self-test
```

On Linux x86-64, GCC passed the full checkout suite with `-W error` and no skips: 7,692 tests at `4803f732`, rising
to 7,813 collected with the issue #186 file-safety, review open items, report/TPM, issue #174 wrong-strand warning,
and Python/C++ P1 hardening tests. On
Apple Silicon arm64 at `4803f732`, the suite passed with **7,610 passed, 0 failed, 10 skipped, 7,620 collected** (issue
#138 settled by `a1559e03`). A Mac collects 72 fewer, since the EM's lane kernel has one width on arm64 and two on x86.
It skips the ten checks that read Linux's processes and CPU affinity and, where CMake and Ninja are not on the PATH,
two of `tests/test_build_packaging.py`. The package omits `.git`, `.github` and `CLAUDE.md`. Ten checks that read them
skip in a source distribution. Treat unexpected skips, failures and new warnings as regressions.
- Re-derive the count; never edit it by hand. Only adding or removing a test moves it.
- A golden update (`--update-golden`) is where a regression gets laundered into "intended". Read the diff and check the
  truth-scored instruments first.
- After a deletion, a rename or a default flip, run `preflight.py --full` as well as the suite.

## Tooling under `scripts/`

Each instrument's module docstring and `--help` are its manual. `docs/SUCCESS.md` gives the run order.
`tests/test_scripts_index.py` holds the `design/` rows below against the disk, and `scripts/README.md` indexes
`scripts/profiling/` and the `_`-prefixed helper modules of `scripts/design/` and `scripts/sim/`.

| | the question it answers |
|---|---|
| `design/preflight.py` | Can this session run and regenerate everything? `--full` adds every `--self-test` |
| `design/paired_bounds.py` | Bound a paired difference in gene or transcript error under every assignment of realized counts to identical sequences. `--baseline` compares the changes on the same RNA |
| `design/permute_bam.py` | Permute complete query-name groups in bounded blocks for an input-order test. Record source and output hashes. |
| `design/check_shared_storage.py` | Do readers, writers and interrupted output recovery work across two Slurm nodes on each shared mount? |
| `design/compare_repeats.py` | Check two runs on the same BAM by ID. Report prior shifts, count movement and locus stop changes. |
| `design/end_information.py` | Bound the expected two-count error for nested ends under a proposed uniform-start design. |
| `design/length_stability.py` | Does changing length units alter fractional counts or solver termination on identical evidence? |
| `design/compare_splits.py` | How much of the change in transcript error comes from gene totals and how much from isoform proportions? Score both orders for two fits on one library |
| `design/split_evidence.py` | Bound the MAP objective loss when redistributing a fixed rate between two retained transcripts on one locus. |
| `design/compare_counts.py` | Compare Rigel, Salmon and kallisto with realized counts. `--by-gene` separates within-gene cancellation from gene error. `--transcriptome` scores exact sequence ties and `--end-groups` scores nearby ends |
| `design/quant_accuracy.py` | How accurate is the tool end to end, against truth? Read in a pinned A/B pair. `--arm no_capture` is the line a capture reader must beat; `--report … --markdown` renders the release report; `--bam` runs on an aligner's input (the STAR rung) |
| `design/source_mass.py` | How much WGS mass does a titration recover, and how much does the original RNA library move? Replay a frozen fractional run, compare all four output tables, and reconcile source-tagged read pairs before joining mixtures and twins. |
| `design/paired_score.py` | Does one arm forecast each fragment's source better than another? The Brier score of P(gDNA) and its CORP miscalibration on identical read names, per stratum, closed on `quant_accuracy.py`'s pools. `--record` one arm per process (a second build under its own interpreter; `--arm no_capture` for the line a capture-ON row is read beside), then `--pair` the two records |
| `design/calibration_vs_oracle.py` | Is the calibration result right against an oracle calibration? `--set` prices a config value on both arms. `--by-context` splits errors by region and boundary type with an analytic chance floor. It cannot see the capture-contracted length: read `ruler_vs_truth.py` beside every capture-ON arm |
| `design/ruler_vs_truth.py` | Is the EM's capture-contracted length right against the simulator's own yield? `--scale` puts every class on one scale; `--module` runs prototype rulers |
| `design/prior_vs_oracle.py` | Is the locus prior's gDNA count right? `P − O` is calibration's error, `O − S` the pooled share's |
| `design/policy_benchmark.py` | How does each message policy score per condition? `--by-class` shows where the error sits. Per stratum, never pooled |
| `design/calibration_oracle.py` | What is the certified per-object truth? `--build` makes the oracle caches |
| `design/build_scan_cache.py` | Scan once, calibrate many times. After a change to which fragments are offered, `--force` |
| `design/rename_identity.py` | Is a refactor or speed-up numerically the same? Bit-identical, or within `--rtol`, against frozen references in `$RIGEL_RUNS/arms/` |
| `sim/panel.py` | Build, simulate, cache, align (the STAR rung), score and report a panel from one YAML. `status` names the next stage |
| `sim/shuffle_pairs.py` | Deterministic permutation of intact simulated FASTQ pairs with a read-back check. Reuse the permutation across workflows |
| `sim/build_test_reference.py` | Renders the test chromosome from `test_chr.yaml` (`docs/TESTING.md` §0a) |
| `sim/configs/gdna_ladder.yaml` | The 16-condition panel the tool is ranked on |
| `sim/configs/flgap_rna_long.yaml`, `flgap_rna_short.yaml` | The fl-gap side panels; read both, per stratum, beside the ladder |
| `sim/configs/gdna_ladder_lowg.yaml` | The low-gDNA side panel: 0.1, 0.3, 0.5 and 1 % gDNA, stranded, beside the ladder's `g00` and `g05` |
| `sim/configs/gdna_ladder_highg.yaml` | The high-gDNA side panel: 90, 95, 99 and 100 % gDNA, beside the ladder's `g50` and `g98` |

## CLI

```bash
rigel rrna --fasta genome.fa --gtf annotation.gtf -o annotation_with_rrna.gtf   # the ribosomal genes it lacks
rigel index --fasta genome.fa --gtf annotation_with_rrna.gtf --no-mappability -o index/
rigel quant --bam sample.bam --index index/ -o results/
rigel sim --config scenario.yaml -o out/
rigel export results/ -f tsv
rigel report results/ -o report.html
```

The input BAM must be paired-end and name-sorted or collated. A read pair's multiplicity is its usable alignments. Align
STAR input with `--sjdbScore 0 --outFilterMultimapScoreRange 2` (`docs/MANUAL.md`, input requirements).
