# CLAUDE.md

A session primer: what Rigel is, where it stands, where a change goes, and how work is done here. Git holds the history
and the eight docs below hold the detail; open problems are GitHub issues.

## What Rigel is

Rigel is a Bayesian RNA-seq transcript quantifier that separates RNA from genomic-DNA contamination. The pipeline:
1. A single-pass C++ BAM scanner tallies fragments per genomic region.
2. A **calibration** stage splits each region's unspliced count into gDNA and RNA.
3. A per-locus EM assigns RNA to transcripts.

The PyPI package is `rigel-rnaseq`. The import and CLI are `rigel`. The version on disk is 0.8.2
(`pyproject.toml`), released 2026-11-30 (tag `v0.8.2`). Main holds unreleased changes on top of it.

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

Main holds, unreleased, **a deep library's memory** (issue #39, 2026-12-01). On an 81 M-pair K562 total RNA library,
0.8.2 peaks at 60 GiB, and its sampled run does not finish. Main runs it in 34 min at 31 GiB. No number moves except
which fragments the sampled repair moves.
- The held fragments are moved and drained in slices.
- A locus reads its candidates off the partition.
- The sampled repair searches in phases.
- A deep locus's EM runs on all its threads, its E-step two or four columns at a time.
- The sampled repair holds a bit a candidate.
- Calibration reads its tilt integrals back across its refits.

Main also holds, unreleased (origin/main `ca36f021`, 2026-12-10):
- **the capture reader of issue #118.** Each region and boundary is read from its own gDNA count against a two-regime
  law of the library's genic gDNA: an uncaptured background and captured levels above it. No object borrows from a
  neighbour, and two library weights temper every departure. The Poisson-mixture NPMLE solver, the within-locus
  exon-against-intron gate, the second boundary fit and the intron-median baseline are deleted. The junction rule, the
  junction cap fit and the length tables are unchanged (`docs/DESIGN.md` §7.2, `docs/EQUATIONS.md` §11);
- the crash fix of issue #111, and a cleanup that moved no number (issues #116, #80, #81).

Main also holds, unreleased (`2528b459`, 2026-12-12), **the short-anchor rule of issue #117**:
- A spliced alignment whose blocks past an annotated junction all lie within the junction's microhomology (the bases
  the exon shares with the intron's far end) proves no splice and is read unspliced.
- A read's run into an intron is priced at the library's own mismatch rate, as far as the exon across reaches.
- The index format is 14, so every index must be rebuilt (`docs/DESIGN.md` §3.1–§3.2, `docs/EQUATIONS.md` §16.5).
- Retrocopies and template switching, #117's other two mechanisms, stay open.
- At 5 % gDNA it raises calibration's bar 1 by 0.36–0.47 points on the simulator's alignments, stated in
  `docs/MANUAL.md` (issue #120).

Main also holds, unreleased (2026-12-13, on `21c22df8`):
- **calibration's strand term is the binomial** of a slot's two strand counts (`docs/EQUATIONS.md` §5.1). It was a
  Gaussian with its variance fixed at one composition. On the stranded capture-ON libraries gene error falls 318,000
  fragments, 295,000 of them on the 50-gene panel; transcripts at 0.5 % and 1 % gDNA under capture pay 122,000 and
  188,000;
- **four defects of the capture reader that two outside reviews found** (issues #126, #127, #128, #109): a rejected
  object moves no library weight, the library test's rival is found, the saturated level is computed in logs, and a
  junction is priced no lower than the least object it touches. That junction floor was dropped on 2026-12-11, when it
  cost 138,925 fragments on the 50-gene panel; with the binomial it moves no pool there, and keeping it is the owner's
  call. On the 82 simulated libraries the four move no capture weight by 0.001.

Bar 1's stranded capture-ON 5 % row ships stated, at 10.23 % on the Armis2 ladder: 86,864 fragments of per-object
error, where main without the binomial reads 9.79 % (84,646; 0.8.0: 9.17 % on another draw). The next release is
0.8.3, and it depends on this reader (the owner, 2026-12-10). Before its tag:
- the reader stands down on a deep uncaptured library: K562 at 81 million pairs read a capture weight of 0.62 before
  issue #117 (not yet measured since), and one object carries each of the two library numbers behind it (issue #121;
  `docs/ROADMAP.md`);
- the reader's law, after two outside reviews (2026-12-13; issues #123 to #125), chosen by one measurement under a
  rule fixed beforehand; ribosomal RNA's gene models (issue #122); the solve's lattice at deep objects (issue #129).
  Every finding of the reviews is tracked in issue #137;
- the reader's fit: its row work is native and threaded, and calibration takes 6.0 s at 12 threads on a
  10-million-fragment library under capture (1.7 s with the previous reader) and 75 s on the VCaP mix (47 s); what is
  left is its EM step count, a change that moves the readings. The binomial strand term adds 11 % to 28 % to
  calibration at 12 threads (Armis2, back to back, before #117), which a faster window search can take back (issue
  #134);
- the x86 suite on the release commit. The reader's weights on the VCaP mix by depth and on eleven cfRNA capture
  libraries are measured (`docs/ROADMAP.md`); no real library is scored against truth;
- `docs/MANUAL.md`'s limitations measured again on the release tree, bars 3 and 5 measured (issue #131), and the
  ladder report against 0.8.2.

An accuracy number is reported in fragments, never as a percent of a previous version: each pool's signed error, then
gene absolute error, then transcript absolute error (the owner, 2026-12-10; `docs/SUCCESS.md`). The assessment and the
order of work are in `docs/ROADMAP.md`, at its top and under Next.

### 0.8.0 history & working pointers

The full 0.8.0 development and validation history lives in `docs/ROADMAP.md` (and release notes in `CHANGELOG.md`).
- **Every error is read per object** (the owner, 2026-11-21): Σ|estimate − truth| over objects, never a library net
  (`docs/SUCCESS.md`). Bar 5 holds on every in-scope row; bar 1 holds on every row except stranded capture ON at 5 %
  gDNA (`10.23 %`, issue #91), which ships stated.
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
| how dense a component is, and the priors | **5 · density and prior**: `landscape` `capture_efficiency` `intron_departure` `lock_departure` `rna_presence` |
| what one neighbour tells another | **6 · the solve**: `sweep` + `diagnostics` + `messages/` |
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
- **Real data is a test input, never a design input.** Read a timing only from back-to-back A/B pairs.
- **A speed-up is held to a tolerance, not to the bit** (the owner, 2026-11-22): the payload, the calibration result
  and the tables' lengths and priors within `rename_identity.py --check --rtol 1e-9` of the tree it starts from, and
  the EM's counts unmoved beyond noise against truth on the ladder (`panel.py score`, A/B per stratum): the EM's split of
  near-tied isoforms moves with any last-bit change, main's own scan thread count included. Write the clean, fast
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

**The working-tree baseline is 5,074 passed, 0 failed, 0 skipped, 5,074 collected on x86-64** (full suite,
2026-12-13, on Armis2). **On Apple Silicon it was 4,717 passed, 72 skipped, 4,789 collected** on 2026-12-03, before
213 tests were added; re-derive it on the Mac. The E-step's lane kernel exists only on x86,
so `tests/test_em_lanes.py` runs its width cases there and skips them on arm64. The adaptive quadrature comparisons
emit three SciPy roundoff warnings, and the simulator's sharded tests can add fork DeprecationWarnings when a thread is
alive. Any failure, or any other skip count, is a regression.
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
| `design/quant_accuracy.py` | How accurate is the tool end to end, against truth? Read in a pinned A/B pair. `--arm no_capture` is the line a capture reader must beat; `--report … --markdown` renders the release report; `--bam` runs on an aligner's input (the STAR rung) |
| `design/paired_score.py` | Does one arm forecast each fragment's source better than another? The Brier score of P(gDNA) and its CORP miscalibration on identical read names, per stratum, closed on `quant_accuracy.py`'s pools. `--record` one arm per process (a second build under its own interpreter; `--arm no_capture` for the line a capture-ON row is read beside), then `--pair` the two records |
| `design/calibration_vs_oracle.py` | Is the calibration result right against an oracle calibration? `--set` prices a config value on both arms. It cannot see the capture-contracted length: read `ruler_vs_truth.py` beside every capture-ON arm |
| `design/ruler_vs_truth.py` | Is the EM's capture-contracted length right against the simulator's own yield? `--scale` puts every class on one scale; `--module` runs prototype rulers |
| `design/prior_vs_oracle.py` | Is the locus prior's gDNA count right? `P − O` is calibration's error, `O − S` the pooled share's |
| `design/policy_benchmark.py` | How does each message policy score per condition? `--by-class` shows where the error sits. Per stratum, never pooled |
| `design/calibration_oracle.py` | What is the certified per-object truth? `--build` makes the oracle caches |
| `design/build_scan_cache.py` | Scan once, calibrate many times. After a change to which fragments are offered, `--force` |
| `design/rename_identity.py` | Is a refactor or speed-up numerically the same? Bit-identical, or within `--rtol`, against frozen references in `$RIGEL_RUNS/arms/` |
| `sim/panel.py` | Build, simulate, cache, align (the STAR rung), score and report a panel from one YAML. `status` names the next stage |
| `sim/build_test_reference.py` | Renders the test chromosome from `test_chr.yaml` (`docs/TESTING.md` §0a) |
| `sim/configs/gdna_ladder.yaml` | The 16-condition panel the tool is ranked on |
| `sim/configs/flgap_rna_long.yaml`, `flgap_rna_short.yaml` | The fl-gap side panels; read both, per stratum, beside the ladder |
| `sim/configs/gdna_ladder_lowg.yaml` | The low-gDNA side panel: 0.1 % and 1 % gDNA, stranded, beside the ladder's `g00` and `g05` |

## CLI

```bash
rigel index --fasta genome.fa --gtf annotation.gtf --no-mappability -o index/
rigel quant --bam sample.bam --index index/ -o results/
rigel sim --config scenario.yaml -o out/
rigel export results/ -f tsv
rigel report results/ -o report.html
```

The input BAM must be paired-end and name-sorted or collated. A read pair's multiplicity is its usable alignments. Align
STAR input with `--sjdbScore 0 --outFilterMultimapScoreRange 2` (`docs/MANUAL.md`, input requirements).
