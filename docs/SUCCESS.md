# SUCCESS — how performance is judged

How Rigel's performance is measured: how every number is read, the two primary numbers and the instruments behind them,
the release bars, and the instruments in the order you run them. Not here: the scope and its rulings
(`DESIGN.md` §0b), the panels and gates (`TESTING.md`), where the tool stands now (`ROADMAP.md`; run the instrument for a
current number), and lessons (`TRAPS.md`).

---

## How every number is read

- **Per stratum, never pooled.** Three strata are in scope — unstranded × capture-OFF, stranded × capture-OFF and
  stranded × capture-ON. Unstranded × capture-ON is deferred: it is reported on every table and is never a target,
  and because it carries most of the error, a pooled total mostly reports it (`TRAPS: never-pool-the-strata`).
- **In three pools.** gDNA, annotated RNA (the reference transcripts) and nascent RNA (Rigel's synthetic spans),
  never RNA against DNA. The annotated pool is what a user counts, so DNA called annotated RNA is the severe error and
  the annotated pool is read first; DNA called nascent RNA is reported beside it and is the milder one.
- **Per object, never as a library net.** An error is Σ|estimate − truth| over the objects the number is about
  (calibration's regions and boundaries, transcripts, genes), with the over- and under-calls beside it. A library
  total lets too much in one place cancel too little in another, so it is reported and never judged. Nor is one
  fragment judged: two fragments with one sequence can come from either source, so the question is how many of each
  an object holds, never whether a fragment was called right (owner, 2026-11-21).
- **In fragments, never as a percent of a previous version.** A result is reported as counts of fragments, in this
  order: each pool's signed error (gDNA, nascent RNA, annotated RNA), then gene absolute error, then transcript absolute
  error. The order is the priority: the preferred solution lowers the absolute error of the pools first, then of the
  genes, then of the transcripts. A percent against the last version shows neither how large an error is nor whether the
  tool improved (owner, 2026-12-10). The per-object rule above still defines what a gene's or a transcript's error is.
- **Near-identical genes count as one** (owner, 2026-12-29). Nearly every read fits each gene of such a group, so how
  its fragments are shared among them is no error of the tool. Where most of an error, or of what a change moves, lies
  inside such groups, say so and give the number with each group as one gene. `compare_counts.py --transcriptome` does
  that for identical sequences.
- **Steady as well as right.** One read pair, one gene, one region between the genes or one junction may not move a
  library further than sequencing it again would, in the sum of a pool or at genes that hold none of it. Read that
  beside the error and never in its place (`TRAPS: one-pair-never-decides`, `TRAPS: steady-is-not-right`).
- **Against truth.** Every scorer reads the simulator's per-fragment truth — the oracle BAM's read names, the oracle
  caches split from them, the truth tables beside each condition — never the previous run.
- **In a pinned, fractional pair.** An end-to-end arm runs with `--set scan.total_threads=1` (`OMP_NUM_THREADS=1` does
  not pin the scan) and `--set em.assignment_mode=fractional` (the shipped assignment is a sampled draw), so an A/B
  pair is exactly reproducible; `panel.py score` sets both. Each row records its assignment mode, and the report
  refuses to set two modes side by side. An effect is judged by its size, with genes and pools beside transcripts.
- **Against a fresh baseline.** Both arms of a comparison come from this session's tree, varying one thing
  (`TRAPS: re-record-the-baseline`).
- **Zero controls are controls.** The `g00` rung has no gDNA, so every gDNA fragment it reports is a false positive.
  It is read on every stratum and never tuned on: at truth zero, anything that lowers the estimate "improves" it
  (`TRAPS: zero-target-guards-are-one-sided`).

## Reading a library-origin mixture

For each calibration object `i`, let `P_i` be its estimated gDNA count and `O_i` the count contributed by
the DNA origin in the same tally. Report the sum of positive differences (excess) and the sum of the magnitudes
of negative differences (deficit). Adding the two gives the absolute count error. Subtracting deficit from excess
gives the library net in that tally. The ratio of the two totals, `sum(P) / sum(O)`, measures the level assigned
to gDNA. It can exceed one and cannot measure the fraction of individual DNA molecules correctly identified.
A fragment crossing several boundaries contributes an incidence at each one. Unique-pair results require one
disjoint object assignment per pair.

The calibration release score and its chance floor use **object incidences**. A contained fragment contributes
once, and an unspliced fragment spanning multiple boundaries contributes once at each crossing. For a separate
fragment-mass check, `calibration_vs_oracle.py` reports `boundary_fragments`. Both the estimated and oracle
crossing counts are multiplied by the observed mean mass per crossing at each boundary, then scored against
the DNA partition's own conserved mass. The oracle's remaining error measures the effect of this pooled
conversion. Use the two absolute errors side by side. They need not add, and the incidence chance floor does
not apply to either one.

In a mixture of separately prepared libraries, the read name identifies the source library. On the same scored pairs
in a region, the number of RNA-library pairs called gDNA minus the number of DNA-library pairs called RNA equals the
region's gDNA count error. Opposite assignments within the region cancel for this count objective. Keep the two gross
flows, including annotated and nascent destinations, available alongside the net. Record withheld and off-index pairs
separately. DNA present in the RNA preparation limits the interpretation of source labels as biochemical truth.

## Two primary numbers

| the question | the number | the instruments |
|---|---|---|
| is CALIBRATION right? — what ranks a calibration mechanism | the calibration result against an oracle calibration | `calibration_vs_oracle.py`, `prior_vs_oracle.py` |
| is THE TOOL right? — what the release ships on | the transcript table against per-transcript truth | `quant_accuracy.py`, through `panel.py score` |

Neither stands in for the other. The transcript table is downstream of calibration, the prior assembler, the effective
lengths and the EM, so it cannot show which of them moved, and ranking a calibration mechanism on it is refused; a
calibration figure cannot show whether the user's number improved.

## The calibration metric

| | what is scored | against | instrument |
|---|---|---|---|
| the result | `P`, the `CalibrationResult`'s six deconvolved arrays | `O`, the same result with only those arrays replaced by the origin-split truth | `calibration_vs_oracle.py` |
| the prior | `LocusPriors`: each locus's `gdna_count` and `fragment_count`, whose ratio is the EM's gDNA share | `O`, the same assembler fed the true per-object masses | `prior_vs_oracle.py` |
| one number | the library gDNA fraction | the per-fragment truth | `calibration_vs_oracle.py`, each row's `pools` block |
| the length | the capture-contracted length the EM divides by | the simulator's own capture-aware yield | `ruler_vs_truth.py --scale` |

`P − O` is calibration's own error and nothing else, because `O` is calibration done perfectly with the shipped
assembler. `prior_vs_oracle.py` also reports `O − S`, where `S` converts the crossing term by gDNA's true share
instead of the pooled one: the assembler's part, a different repair in a different file. `--set SECTION.FIELD=VALUE`
applies to both arms, so a config value is priced on the metric itself.

⛔ `O` keeps `P`'s capture efficiencies and the gDNA component's length, so it cannot see the capture-contracted length
or the efficiencies' own errors: read `ruler_vs_truth.py` beside every capture-ON arm. Its `--scale` read-out prints,
with no EM, L / Y for every hypothesis class (the locus gDNA component, the synthetic spans, the annotated
transcripts by probed class) and the within-gene spread of log(L / Y). Read both: the class means must sit on one
scale, because the gDNA-versus-RNA split reads their ratio, and the spread must not grow, because the isoform split
reads the ratios inside a gene (`TRAPS: judge-a-ruler-by-its-within-gene-spread`).

**The message policy** is scored on its own by `policy_benchmark.py`: each policy's whole-library gDNA error against
the certified per-slot truth (`slot_truth.npz`), per condition, with `--by-class` naming the node class where the
error sits. Unstranded rows must beat `silent`, the measured floor; stranded rows must do as little harm as possible
(`TESTING.md` §0a).

## The end-to-end number

`quant_accuracy.py` scores the transcript, gene and pool tables against each condition's realised fragment counts.
Every arm but `base` runs the identical pipeline with one thing substituted, so the difference from `base` is what
that one thing is worth:

| arm | substitutes | read |
|---|---|---|
| `base` | nothing: the shipped pipeline | the deliverable |
| `no_capture` | every capture efficiency read as 1 and the capture weight 0; calibration's bulk kept | what reading capture is worth: a row where `base` is worse is a row where the capture reader cost more than it gave. It substitutes no truth, so it runs under `--bam` too |
| `oracle` | the `LocusPriors` built from the origin-split truth | what a perfect prior is worth; what is left belongs to the EM, the lengths and the annotation |
| `oracle_ruler` | the simulator's capture-aware effective length for every transcript and span on a reference the condition drew gDNA from, anchored on the unprobed transcripts, so the uncaptured bulk reads 1 as the shipped lengths do; elsewhere (the RNA-only spike-ins, every reference at `g00`) the shipped length | what the lengths do to the isoform split; the gDNA component keeps the shipped length, so where no gDNA measured capture the arm prices nothing |
| `oracle_alloc_seed` | the true relative abundances as the EM's per-transcript allocation weights, with the shipped coverage seed | a capability proof, never a headroom claim |
| `noop`, `oracle_ruler_noop` | nothing, through the substitution path | must be byte-identical to `base` |

Every prior arm wraps `assemble_priors`, which runs after the effective lengths are built, so only `oracle_ruler`
reaches the lengths; state which call an arm patches and check it sits downstream of everything you mean to price
(`TRAPS: a-symptom-is-not-a-second-defect`). `--bam` scores an aligner's BAM of the same reads against the same truth:
the ladder's STAR rung (`TESTING.md` §0d).

**The screen a change is read on** is every row there is, per stratum: the ladder's 16 conditions on the simulator's
alignments and on the STAR rung; the low-gDNA, high-gDNA and fl-gap side panels, and uncaptured libraries without gDNA at
several depths (`TESTING.md` §0); and the test chromosome's three probe designs at stranded capture-ON (`test_reference.yaml` and its two probe panels,
`TESTING.md` §0a). Read every capture-ON row beside `no_capture`. Include both capture states of the matched
uneven-gDNA control (`test_reference_cnv.yaml`) at 5 % and 25 % gDNA: verify that capture-OFF stays within noise of
`no_capture`, and on capture-ON record gene/pool gains and transcript-level cost against `no_capture` separately for
each rung.

## Release accuracy bars

Each bar names its quantity, its strata and its truth. The thresholds are the owner's rulings.

1. **`P − O` is small on the three in-scope strata**: on every in-scope row at 5 % gDNA and above, Σ|`P − O`| over
   the regions and boundaries, less its chance floor, is at most 5 % of the library's true gDNA. The chance floor is
   what a calibration that knew every object's true share would still score: among one object's unspliced fragments
   on one strand, which are gDNA is a binomial draw no calibration can see (`calibration_vs_oracle.py`'s ranking). A
   row below 5 % gDNA is read in fragments against the no-capture line. The residual is attributed: to the assembler
   (`prior_vs_oracle.py`'s `O − S`), to the composition, or to a node class (`policy_benchmark.py --by-class`).
2. **The zero controls read zero**: the `g00` rung, on every instrument that reads it. A stratum can look accurate on
   every contaminated row and still report gDNA in a library that holds none.
3. **The capture-contracted length is right because the composition is**, never patched: at `g00`, where no gDNA
   measures capture, it reads 1 to within what a chance of capture near 0 leaves (`em_effective_length` equals
   `effective_length` to within a factor of 1.012 on the simulator's alignments and of 1.005 on STAR's, in the strata in
   scope), and elsewhere it tracks the simulator's yield (`ruler_vs_truth.py --scale`). "Tracks the yield" is held to
   the within-gene spread of log(L / Y), which must not grow; the gap between the class means has no threshold of its
   own and is judged by bar 5. A separate correction of the length is a defect, not a fix: that is a factor applied to
   the built length, such as a class correction or a clamp. The library's capture weight and the junction cap act on the
   capture reading before the length is built, and stand.
4. **The three in-scope strata improve, or at worst hold, on the transcript table**, in a pinned A/B pair decomposed
   by the arms, with the deferred stratum and the rest of the screen (the fl-gap panels, the low-gDNA panel, the
   probe designs) reported beside them.
5. **At 5 % gDNA and above, the annotated pool is no worse than 0.7.1's.** On every in-scope row at 5 % gDNA and
   above, on the ladder on both inputs and on both fl-gap panels, Σ|Δ| over transcripts and over genes is at most
   that of 0.7.1 re-scored on the same reads (`$RIGEL_RUNS/prototypes/2026-11-25_v071_rescore/`), with bar 4 still
   holding.

The accumulator's own correctness (fidelity to the specification, worker-order independence, conservation) is a
closed regression check, gated in the suite (`TESTING.md` §5).

## The instruments, in the order you run them

Steps 0–1 build a panel once; after that a calibration change is re-scored in minutes, because neither cache depends
on `calibration/`. `python scripts/design/preflight.py --full` first, in a new session: it checks every instrument
imports and runs its `--self-test`.

```bash
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate rigel
export OMP_NUM_THREADS=1
SUITE=$RIGEL_RUNS/suite LADDER=$RIGEL_RUNS/suite/ladder INDEX=$RIGEL_RUNS/suite/rigel_index
CFG=scripts/sim/configs/gdna_ladder.yaml

# 0. WHERE AM I?  Names the next stage; every stage is resumable.
python scripts/sim/panel.py status --config $CFG

# 1. BUILD — once. `cache` builds both caches (scan and oracle), the step that makes the rest cheap.
python scripts/sim/panel.py build    --config $CFG
python scripts/sim/panel.py simulate --config $CFG --jobs 8
python scripts/sim/panel.py cache    --config $CFG --jobs 8

# 2. CALIBRATION AGAINST ORACLE CALIBRATION, per stratum — no EM.
python scripts/design/calibration_vs_oracle.py --suite $LADDER --index $INDEX --oracle-cache $LADDER/oracle_cache
python scripts/design/prior_vs_oracle.py --suite $LADDER --index $INDEX --oracle-cache $LADDER/oracle_cache --jobs 6
python scripts/design/ruler_vs_truth.py --panel ladder --condition gdna_g05_ss_0.99_nascent_mid_capture_on --scale
python scripts/design/policy_benchmark.py --panel ladder --policies silent transfer --by-class

# 3. THE TOOL END TO END — fractional, scan pinned; --jobs 2 (a 10 M-fragment condition holds ~8.5 GB).
python scripts/sim/panel.py score  --config $CFG --arms base no_capture oracle oracle_ruler --jobs 2
python scripts/sim/panel.py report --config $CFG --arms base no_capture oracle oracle_ruler
#    ...and on STAR alignments of the same reads (aligned once with `panel.py align`).
python scripts/sim/panel.py score  --config $CFG --arms base no_capture --bam rustar_recommended --jobs 2
#    ...and the rest of the screen: the same two arms on each side panel and probe design.
for C in gdna_ladder_lowg gdna_ladder_highg flgap_rna_long flgap_rna_short test_reference test_reference_probes_junction test_reference_probes_sparse test_reference_cnv; do
  python scripts/sim/panel.py score --config scripts/sim/configs/$C.yaml --arms base no_capture --jobs 2
done

# 4. A RENAME OR REFACTOR must be a numeric no-op against a frozen reference; a SPEED-UP the same within --rtol 1e-9 up
#    to the EM, and its counts unmoved against truth on the ladder (TESTING.md §6).
python scripts/design/rename_identity.py --check --suite $LADDER --index $INDEX \
       --condition gdna_g05_ss_0.99_nascent_mid_capture_off --reference <frozen reference>
```

A scan change is decided on the STAR rung (`TESTING.md` §0d), and once the scan is final every panel is re-cached
(`panel.py cache --force`, which reaches `build_scan_cache.py`) before calibration is read. When dissecting rather than
scoring: run the panel → take the worst **in-scope** scenario → dissect it to the highest-error node class
(`policy_benchmark.py --by-class`) → find the mechanism → fix → re-run the panel. The worst scenario overall is in the
deferred stratum, and picking it is how the ranking gets inverted again without notice.
