# Stress tests and comparative benchmarks after 0.8.3

This proposal separates a release check from discovery experiments and external validation. It uses
[the existing release bars](../SUCCESS.md) and the [issue priorities](DEVELOPMENT_PRIORITIES.md).
The [validation record](VALIDATION.md) identifies the local builds and measured outcomes.
Change one factor per paired comparison.

## Which comparisons have been used

Treat a seed as spent once its outcome has been examined. The experiment sequence below is a
design menu. The following studies have fixed inputs and more specific contracts. A follow-up
must distinguish a replay on the same data from validation on new draws.

| Study | Denominator and controls | Decision it can inform |
|---|---|---|
| Patch equivalence | 64 libraries in sampled mode, the 16 ladder rows in fractional mode, and the 80,996,503-pair K562 run in fractional mode. Compare one-thread 0.8.3 and eight-thread 0.8.4rc1 with fixed order and seed. | Require identical six non-timing tables and matched input totals. Compare diagnostics separately. Library sets overlap. |
| Order and scheduling | Shuffle whole templates and the order of their records independently. Cross sampled and fractional assignment with VBEM, Newton and sparse Newton. | Check scientific outputs and invariance to scheduling. For sampled assignments distinguish a count-table change from an exchange of names among identical observations. |
| Independent accuracy | Polyester 1.38.0 on chromosomes 21 and 22 with 8,750 targets including 92 ERCCs. Seeds 26111–26122, uniform and 3′-biased starts, each with 200,000 RNA pairs and 0, 10,526 or 66,667 added DNA pairs. | Use a single paired primary endpoint. Other comparisons are descriptive. Keep the realized truth separate from the envelope under exact-copy label changes. |
| Engineered challenge | Eight seeds 26421–26428, four per strand setting. Each crosses 39 conditions at 200,000 pairs. Preserve all 914 truth transcripts, including 361 omitted from annotation. | Report clean and dirty controls, broad and focal DNA changes, actual capture and missing probes. Compare known placement and STAR on the same pairs. Hold out the same seeds from all tuning. |
| Real-read E5 pilot | K562 and GM12878 at 250,000 pairs, two strand designs, 0%, 5%, 25% and 50% added WGS. Two draws at 25%. A 0% library is its own control. | Report drift, control counts, the WGS response and the change in the original RNA library separately. Never infer transcript truth from source tags. |
| Computing cost | Development seeds 26101 and 26102. Four fixed inputs at 1, 2, 4 and 8 CPUs with one warm-up and three timed repeats. | Show the BAM and FASTQ starting points separately. Charge the same STAR and name-collation trial to each BAM path. Retain timings of shared stages. |

### Frozen primary comparison

The predeclared candidate was commit `b1a89a95`, fractional `map-newton` with 150 iterations
and the standard capture gate. The control was 0.8.3 at the default 1,000 VBEM iterations.
Both used one thread, seed zero and the same collated STAR file. At uniform starts and
approximately 5% added DNA, compute the change in the sum of absolute gene count errors
for each of the twelve expression draws. Include the ERCCs, silent genes and all omitted
targets. A provisional flag triggers when the one-sided 95% percentile upper bound on
the mean change exceeds 500 fragments per 200,000 RNA pairs. The paired bootstrap uses
100,000 draws from PCG64 with seed 26301. This flag screens for regression. A claim of
superiority needs its own design.

The numerical revision at `66b4a7e6` uses new seeds 27211–27222 with the same
generator, controls, primary estimator and score definition. The bootstrap seed is 27401.
The executable and scoring code were frozen before generation. Verify both mates
against the outer insert coordinates. Check each complete expression vector and each
draw of paired reads for reuse, including the prior development and verification sets. Keep the two sets of twelve
differences separate even if their conclusions agree.

Keep original estimates and truth for the main endpoint. When testing whether an answer
depends on invisible labels, constrain the integer truth allocations to the same full-length
spliced sequence totals. Use one allocation across all six libraries of an expression draw
when interpreting a six-library sum. Treat alternative allocations, the exact bootstrap
enumeration, longer VBEM budgets, removal, comparator sensitivities and leave-one-gene
checks as secondary analyses. A different method chosen after seeing these results needs
fresh validation.

### E5 paired accounting

The isolated pilot has 20 mixtures and 16 distinct RNA controls per arm. Rebuild all indices
for each reference. Run Rigel, Salmon, kallisto and CleanUpRNAseq, and keep any correction of
Salmon counts as a separate output. Require matching digests and counts of the original RNA
pairs after any filtering. A missing or invalid result invalidates its comparison. Store the
actual reference, aligner settings, orientation, tool version, assignment mode and input
identity for each row. Quantification and source audits must agree before interpreting a row.

For original RNA count `R` and injected WGS count `D`, use the following quantities.

- Estimate drift as `1000 × sum(abs(mix - twin)) / R` over the feature universe. Include
  every added gene in the main result and show its contribution separately.
- Report the control and mixture count totals per 1,000 original RNA pairs on the same scale.
  A method returning no counts has zero drift.
- Divide WGS-origin assignments to DNA by `D` for direct recovery. Divide the change in
  RNA-library assignments to DNA by `D` for the displacement. Their sum is net recovery.
  Report gain against a zero predictor as `1 - abs(net recovery - 1)`. With no spike,
  leave these ratios undefined and check the RNA background directly.
- Count the 7SL family separately from canonical 7SL copies and their overlapping
  pseudogenes. A pair with multiple placements contributes to each reported overlap set
  once. Never sum overlapping sets as disjoint counts.
- Average repeated draws within a cell line and condition first. Show both lines.
  A numerical average of the lines does not represent biological uncertainty. Keep
  concentration controls, real-read drift and known-truth simulation separate.

## Questions to answer first

| Question | Primary comparison | Falsifier or next decision |
|---|---|---|
| Does Rigel preserve annotated gene counts as DNA rises? | On equal FASTQs, compare end-to-end absolute count errors with Salmon, kallisto, RSEM and an unambiguous exon counter. Repeat against RNA-only twins with the same RNA molecules. | A clean-input penalty or shrinking RNA recovery must be shown beside any reduction in false expression. |
| Why is stranded capture at 5% difficult? | Attribute excess and deficit above the incidence chance floor to object type, coverage, presence evidence and probe support. Hold the scan fixed while ablating one upstream assumption. | A reader-only change cannot repair counts assigned before the reader. Test it on lengths and end-to-end assignment separately. |
| Are gains due to the reference or the estimator? | Keep the original FASTQs and compare the same annotation, an omission, and its restoration for every tool. Contrast STAR with simulator placements on identical retained pairs. | A gain that disappears with the same reference or retained set belongs to that workflow choice. |
| Are more EM steps useful? | On the same collated BAM and index, compare the release, tenfold iteration budget, and MAP separately. Break down error by locus and gene. | An improved residual with higher count error rules out a budget-only fix. Never drop hard genes from the primary endpoint. |
| Does DNA heterogeneity masquerade as capture? | Cross actual capture off/on with flat, gamma, broad discrete and focal DNA start weights. Contrast the shipped reader and a verified disabled reader. | Require improvement on false activation **and** retention of true local capture without shifting error to clean samples. |
| Does input construction favor a workflow? | Permute intact pairs, isolate adapter inference and compare ID errors with exact sequence errors. | Large changes require a new input preparation or an explicitly limited endpoint before interpretation. |

## Before comparing tools

1. **Freeze the target sets.** Compare the GTF, transcript FASTA, simulator index, quantifier target tables,
   duplicate lists and genome decoys by versioned ID. Reconstruct sequences on the strand of transcription.
   Separate genomic control intervals from RNA spikes. Record any target offered to only some estimators,
   its realized truth and the mass assigned there. An augmented FASTA used only to score those intervals
   does not make the original indices equivalent.
2. **Check input order.** On simulated libraries, inspect the origin and fragment length distributions of
   the first 1,000 and 100,000 pairs alongside the complete library. In particular, test for a long run of
   a single transcript and for sorting by insert size. Uniformly permute whole pairs once with a recorded
   seed before running any workflow. Verify the permutation is bijective and that each output pair matches
   both original records, including qualities. Use [the pair shuffle](../../scripts/README.md#comparing-tools-on-simulated-fastqs)
   and retain its manifest. Reuse the same permutation for every tool. Retain the original
   order as a diagnostic. Compare each tool's estimated fragment length and the actual quantification.
   If order matters, repeat the same seed, then exchange equal-sized blocks at the beginning and later
   in the stream. Verify both mates by block digest. Test a common fixed length distribution if the
   tool supports it. Keep this diagnostic out of the main ranking. Use additional permutation seeds to
   report technical variation. Never select a seed based on accuracy.
3. **Use the simulator's read contract.** The built-in simulator stops a mate at the end of a short insert.
   For simulations without adapters, start with untrimmed reads and verify decoded FASTQ checksums. Compare
   overlap-only trimming, paired-end auto-detection and trimming disabled, with other settings unchanged.
   Map inferred adapters back to the reference and report lost pairs, altered bases and loss by source,
   gene and insert size. Test a separate positive control carrying known adapters before changing the
   processing of experimental libraries.
4. **Check for abundance leakage.** When input weights come from an estimator, intersect that estimator's
   duplicate representatives with every expressed sequence tie. Inspect the effect of assigning all the
   weight to a single representative. Retain the original truth. Simulate additional allocations across
   copies with equal, rotated and independent expression weights. Test whether ordering by ID-based error
   survives. Keep differences in the underlying abundance prior separate from differences in mapping.

## Experiment sequence

1. **Check a clean checkout.** Run the full suite, instrument self-tests and reference checks. Add process and
   two-node locking tests, interrupted publication, strict/warning input parsing, equivalent alignments, numeric
   boundaries and deliberately damaged inputs. Require that each scientific test fails when its protected
   mechanism is disabled. Test the packaged wheel and conda build in addition to the working checkout.
2. **Screen on the test chromosome.** Use 200,000 PE100 pairs per cell and three independent seeds. Use the
   same error model and equal RNA and DNA length distributions to avoid creating an artificial classification
   cue. At each seed run 0/5/25% DNA × unstranded/R1 antisense × capture off/on (12 cells), 1% DNA with R1
   antisense and both capture states (2), 5/25% with uneven DNA and both capture states, R1 antisense (4),
   then RNA-only, no shadows or nascent spans, uncaptured in both strand settings (2). The total is 60
   simulated libraries. The zero-DNA cells with shadow transcription test annotation omission. Keep them
   separate from the fully annotated clean controls.
3. **Run matched mechanistic tests.** Use fixed inputs for solver and reader contrasts, with separate
   capture-disabled arms on oracle and aligned input. Pair discrete and focal DNA fields with a flat field
   at the same seeds, rates, lengths, probe panel and retained depth. Confirm redistribution from true DNA
   starts, constancy of RNA truth and positive exposure to the high-copy segments. Cross every location with
   every seed. Include probe-rich and unprobed segments and vary strength at one fixed location. These simulate
   relative DNA start density. Biological copy-number changes can also affect RNA expression.
4. **Measure on a full human annotation.** Start with uncaptured PE101 and PE150 at 5% DNA, then PE150 at 25%.
   Change the STAR overlapping-mate option alone. Report pairs wholly absent, unmapped, mapped exclusively
   elsewhere, and with at least one origin-consistent mate. Count secondary placements and report strict
   both-mate and primary-only sensitivity separately. Record the origin tolerance in bases. Add versioned
   read-length-specific observability masks before making a claim about a production index.
5. **Confirm against the release instruments.** Use all 16 ladder conditions, the STAR rung, both directions
   of the fragment-length gap, the low-DNA ladder and probe panels. Freeze configurations before inspecting
   unused seeds. A fast screen never substitutes for these rows. Include the RNA-only controls, DNA-rich
   end, PCR duplicates, GC/position bias, alternate strand tags, no strand information and boundary conditions
   of clip length, insert length and annotation compatibility.
6. **Break simulator dependence.** Select expression profiles independently of the tools being scored. Include
   equal, skewed and tissue-derived isoform proportions. Rotate any tool-derived abundance prior and label it.
   Repeat the RNA-only test with an independent simulator such as
   [Polyester](https://pmc.ncbi.nlm.nih.gov/articles/PMC4635655/) or
   [BEERS2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11009461/). Preserve pair-level truth when mixing
   independent DNA reads. Keep the control generated by Rigel distinct from this validation set.
7. **Validate on independent material.** For existing separately prepared RNA and DNA libraries, key each
   source pair before mixing and use matched RNA-only subsets. Cross contamination, depth, orientation and
   donor one at a time. Distinguish input mass fraction, source fraction of sequenced pairs, post-filter fraction
   and mapped fraction. Use paired differences, source confusion and spike recovery. A source-library label
   cannot certify biochemical identity or transcript abundance. For orthogonal validation, evaluate access to
   the predefined contamination series HRA001834 used in the
   [CleanUpRNAseq study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11348166/) and its
   [original experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC9351092/).
   Keep library preparations separate. Where [sequins](https://www.nature.com/articles/nmeth.3958)
   or ERCCs are present, use known concentration ratios and negative controls with dilution and sampling
   uncertainty. Verify that control sequences and lengths occur in all indices.

## Comparison contract

Use one frozen genome, transcript source, annotation, alias table and controls per reference arm. Verify hashes
and strand conventions. Use the identical filtered pair stream across FASTQ workflows. Freeze the aligner for
methods using a genome BAM. Report full workflows separately from shared-alignment diagnostics because
[mapping changes abundance estimates](https://link.springer.com/article/10.1186/s13059-020-02151-8).

| Method | Proposed controlled configuration | Valid comparison |
|---|---|---|
| Rigel | Separate format-14 release and candidate indices, version-specific index for older releases. Single thread and fractional assignment for a pinned A/B. Record `--emit-locus-stats`. | Annotated transcript and gene counts, signed gDNA and nascent errors, within-gene error, assignment calibration. |
| Salmon | Decoy-aware selective alignment. Declare ISR for inward R1 antisense and IU for unstranded libraries. Keep a bias-corrected arm separate. | Use `NumReads` on the same annotated targets. Report decoy and unassigned totals independently. |
| kallisto | Same transcript set, `--rf-stranded` for R1 antisense, omit strand flags for unstranded, `--plaintext -b 0`, one thread for the reproducibility arm. | Use `est_counts`. Run inferential replicates as a separate costed analysis. |
| featureCounts | Same STAR BAM. Count fragments over exons grouped by gene, both ends mapped, exclude multi-mappers and ambiguous overlaps, strand mode 2 or 0. | Gene counts and rejection categories. This is a conservative assignment baseline. |
| CleanUpRNAseq | Apply the preregistered stranded or global correction to the matching Salmon input, with that same input as its own control. | Compare every method on exactly the retained genes. Publish excluded genes and their truth mass separately. A duplicated input column is never a biological replicate. |
| RSEM on matched panels | Build from the identical target set with its supported aligner. Verify paired-end and orientation settings on asymmetric controls. | Transcript and gene expected counts. Report the added alignment cost separately. |

Do not interpret a method's lack of a DNA or nascent output as an estimate of zero. A read-rejection total
and a correction to a count matrix do not measure individual DNA assignments. Keep native recommended workflows
and any controlled ablations in different rows. Record the actual executable and version in each arm.

### Control the strand assumption

A 99% R1-antisense RNA library contains one opposite-orientation pair in a hundred. At fixed RNA
depth, that loss alone can be comparable to the estimated difference between workflows. At each DNA
dose, score an otherwise identical 100% twin made by swapping mates only on those RNA pairs. Verify
every sequence and quality, the original order, the full count truth and unchanged genomic pairs.
On the original FASTQs compare the declared orientation with an unstranded analysis. For Salmon include
automatic detection and a separate ISR arm with a declared incompatibility prior when supported. Inspect
the effective mode and assigned incompatible mass. Record the flag in the command manifest even if the
tool's metadata omits it. A prior informed by the simulator has extra information. Keep its results separate
from defaults. Never select a strand option by inspecting truth error.

### Separate reference omission from an excess of local genomic DNA

Use exactly three references for E5. Begin with unchanged GENCODE 50. Add mature sense 18S
and 28S in the second arm. Include those models and sense 45S in the third. Exclude antisense
45S. Keep pre-existing 5.8S, overlapping lncRNAs, gene identifiers and decoy chromosomes fixed.
Verify copy coordinates, strand, exact spliced sequences of all original targets and every added record.
Rebuild indices for each method and use the full union for scoring, including missing estimates as zero.

For a separate simulation, hold the background fixed. Add known mature RNA, precursor RNA and local DNA
separately and together at two or more doses. Include a severe DNA-only excess across whole units.
Keep the annotation sense-only. Compare the same insert with swapped mates. On unstranded input score
both possible origins for an identical read stream. Track gross flows to annotated, nascent, genomic
and unassigned classes, and displacement of the original molecules. Separate the calibration track
from final counts. Guard recovery of real DNA, off-target movement and the no-addition control.
A good net DNA total can result from opposing errors. Keep any 7SL decision independent.

### Protect the normalization check

Include synthetic RNA spikes on references with no simulated genomic contribution. Track every control
against its own realized truth and its RNA-only twin across doses. Quantify spike deficits by strand,
abundance and reference. If counts drift, compare known alignments, DNA priors and posterior assignments
before using those spikes to normalize expression. Test an explicit list of RNA-only references only as
an ablation. Require that non-spike counts remain unchanged. Include a shared-sequence decoy, a mixed
locus and a deliberately contaminated control to test when exclusion fails. A sequence name cannot
establish molecular origin.

### Stress the capture decision and isoform allocation separately

Use the same shuffled pairs and measure both the known placements and STAR output in the sparse
stranded panel at 0.1%, 0.3%, 0.5%, 1% and 5% DNA. Include matched no-capture controls and leave
zero-DNA libraries in the evaluation. Repeat with reciprocal short-RNA and short-DNA distributions
at 50% DNA. Report actual insert and read lengths, changed truth, missing pairs and orientation. A
difference between these libraries combines altered template geometry and sampling.

1. Record the evidence for each capture criterion and for the later measurable-background check.
   At fixed fitted parameters, measure each connected genic interval’s signed log likelihood contribution
   and share of the sum of weighted squares. Compare the baseline with the single interval containing
   the most weighted effective gDNA excluded from the evidence. Separately omit it from training.
   Amplification, probe enrichment and alignments from another locus can each produce an influential
   interval. Test a negative as well as a positive contribution. The decision to accept capture and any
   subsequent change in weights belong in different columns.
2. In simulation, remove false alternate alignments only where the true location is also present.
   Preserve every pair and prove unchanged records outside the edit. Compare the unchanged program,
   forced acceptance at fixed alignments, the edited alignments, and a swap of only the selected
   training rows between the two inputs. This edit uses truth and is restricted to diagnosis.
3. Hold the geometric mean effective length fixed in each gene. Substitute only the centered log
   ratio of captured to ordinary effective lengths from an independent library. Exclude synthetic and
   zero-length targets from transfer. Test two donor concentrations, ordinary relative lengths,
   mismatched probes and an uncaptured donor. Keep donor measurements separate from standard
   quantifier scores. A high-DNA donor can inform both exposure and mapping. Record both.
4. As a diagnostic, rescale alternate within-gene proportions to preserve the original gene estimates.
   Check feasibility separately. For each observation, retain its original mass for each gene and
   distribute it over that observation’s supported transcripts in proportion to their alternate posterior
   probabilities. If the alternate gene mass is zero, keep the original posterior. Preserve its DNA,
   intergenic and nascent probabilities and all unique counts. Verify both original marginal solutions,
   conservation per observation and per gene, and a no-change control. Report impossible allocations
   from the coarser rescaling, including assigned counts below unambiguous evidence.
5. Cross donor and recipient identities within each design, with at least one fresh donor per seed.
   First verify that the diagonal reproduces the earlier pairs. Count receivers for which changing only
   the donor reverses the effect. Compare averaging the other donors' centered log ratios before fitting
   and averaging the resulting transcript estimates after fitting. Keep the receiver as the unit of
   replication. Repeat with ordinary relative lengths and no extra sample.
6. Freeze the rule before new draws. Apply the redistribution only on a changed capture decision and,
   as a separate diagnostic, on all libraries. Cross uniform DNA, amplification at an active, silent or
   terminal site, and an unprobed interval with capture absent, standard, sparse and junction-focused.
   Include sites without a switch in the denominator. Report the three probed-site effects by seed and
   their within-seed median, the largest penalty and any false activations without capture.
7. Reject a proposed automatic switch if the gene benefit depends on selecting the donor with truth,
   silent mass increases materially, or the change sacrifices the transcript endpoint. Repeat on
   independent expression draws and unseen probe layouts before choosing defaults.

### Repeat an identical BAM before changing the estimator

For a technical repeat keep the seed, binary, input order, CPU allocation and settings fixed.
Use the [repeat comparison](../../scripts/README.md#checking-two-quant-runs-on-the-same-input) on two completed runs of the default assignment.
Then compare both against one scanner at the same total thread count. Keep the solver threaded.
Look for the first changed calibration input, count changes at loci with and without an iteration cap,
and switches in the reported stopping rule. Test the same conditions in fractional mode before
attributing movement to the last rounding step.

Choose libraries before seeing changes. Separate the case that prompted the investigation from
additional inputs. Report the fraction with any transcript count change, changes of at least 10 and
at least 100 fragments on one transcript, and the largest change in each library. Keep all unchanged
cases in the denominator. Score the same arms against realized truth. A bitwise repeatability test
alone cannot choose a better estimator. Do not count technical repeats as new biological samples.

### Distinguish numerical accuracy from identifiability

Build a cycle of two-candidate fragments. Specify nonnegative rates first
and derive the observations and direct counts so that the score equations hold.
The achieved objective supplies a lower bound on the optimum for checking each
reported gap. Use an even cycle with a single direct observation and the same cycle
without that evidence. An alternating shift in the cycle can leave all row sums
unchanged. Check that the group totals agree in that case. Require individual
rates only where the design identifies them.

Cross these controls with a shared DNA component, a pooled RNA prior and a fixed
background. Use chains, stars and wide classes on opposite sides of the block
and work limits. Check the active boundaries and compare the sum of per-unit
assignments to counts and confidence statistics after several million repeats.
Count separately every fit that reaches its iteration limit or cannot support
a numerical certificate.

### Trace a change in transcript accuracy

Use the simulations with empirical truth and the same starting BAM. On each of the 24
core cases record the complete inputs to the native solver from both upstream revisions.
Replay the changes to support, acceleration, ordering and numerical implementation in
sequence. Use both orders of the upstream change, first and last. Require exact
reconstruction of both endpoint tables before interpreting a step. Sum the error
differences in both orders and show the interaction. Keep simulated origin labels and
count truth out of the native input.

For a gene compare the sum of transcript absolute errors with its absolute gene error.
The excess must equal twice the smaller of its total overcount and undercount. To isolate
the effect on transcript error, replace one gene total at a time while preserving the
fitted transcript proportions. Also replace the proportions first and change the total
last. If only one fit assigns a gene any counts, use its proportions at both endpoints.
Report both orders and their average. Check read-level feasibility separately before
using such a hybrid as an estimate.

### Regression cases for support and effective length

Use the ladder and the two fragment-length panels in [TESTING.md](../TESTING.md).
Within each comparison fix the same 10 million pairs, simulated alignments, stranded
setting (`ss_0.99`), seed zero, one thread and fractional assignments. Retain all targets
in the totals. Use the versioned gene IDs below in the output of
[compare_splits.py](../../scripts/design/compare_splits.py) for closer inspection.

| Gene | Gene ID | What to check |
|---|---|---|
| MTMR3 | `ENSG00000100330.16` | Record absolute errors for the dominant `ENST00000333027.7`, the shorter `ENST00000406629.1` and the whole gene. Inspect the overlapping nascent spans. |
| IFNAR2 | `ENSG00000159110.22` | A better gene total can hide a worse isoform split. Retain both errors. |
| IFNAR2-IL10RB | `ENSG00000249624.10` | Keep the readthrough separate even when its locus is shared with IFNAR2. |
| CACNA1I | `ENSG00000100346.18` | Check the length ratio of `ENST00000404898.5` to `ENST00000407673.5` and counts assigned to the silent alternative at 50% DNA with longer RNA. |

**Support.** Start with the small warm-start cases in
[test_em_squarem_feasibility.py](../../tests/test_em_squarem_feasibility.py).
Then run `gdna_g05_ss_0.99_nascent_mid_capture_on` on the ladder. Capture the solver
input at `69a73500`, which uses the 0.8.3 update. Compare the original, the same
update with revival blocked at the second ordinary step's floor, and a version
also omitting such components from step sizing. Hold all other inputs and the
acceleration formula fixed. Include ordinary EM from the same initial state.

At the original budget select every locus with a revived component still live or
at least 0.001 fragment of total absolute RNA count change under the first intervention.
Reproduce each selected locus exactly before extending the budget. Check the residual
after an additional ordinary step and record both the state and the assigned counts.
Hold other loci at the original estimates when computing whole-gene losses.

In the 5% replay, all four variants met the residual bound of 10⁻¹⁰ for all 152
selected loci. Blocking revival alone still raised transcript error by 2,066 fragments
and gene error by 257. MTMR3 contributed increases of 1,890 and 385 respectively.
IFNAR2 gained 20 fragments of gene accuracy and lost 296 of transcript accuracy.
Repeat on the 1.17-million-pair zero-DNA sparse control. On the same six selected loci its
521-fragment transcript penalty at 1,000 iterations fell below 0.001 after convergence.
These differences are diagnostics for this input. A new method need not reproduce them.

**Relative opportunity.** Repeat at 50% DNA on the equal-length ladder and both
fragment-length panels. Compute all start opportunities, including for silent transcripts.
In a diagnostic replay at `66b4a7e6`, give the four genes the simulated yield ratios
within each gene, retaining its sum of fitted lengths. Separately replace only the
estimated DNA counts with the simulated origin counts. Fit the junction cap again,
then repeat with the original cap. Compare each result with the untouched fit, an
identical-input control and ordinary relative lengths. Check all neighbors in each
affected locus. Use matched budgets, priors, placements, DNA lengths and coverage.

At 50% DNA with longer RNA, the fitted CACNA1I ratio was 1.938 and the simulated
yield ratio was 1.702. Supplying the DNA origin counts and recomputing the cap
gave 2.008. Check width effects by enumerating the same RNA transcript under both
generating fragment length distributions. Divide the mass of each placement among
its crossed cuts. Require equal weights at the same genomic coordinates, width
and probe overlap on a contained region. Keep the known probe locations and
origin labels out of the estimator.

### Distinguish a near-end switch from a sequence copy

Select nested same-gene pairs that differ at one end by 1–2, 3–5, 6–10 or 11–20
bases and have unique full-length sequences in the annotation. In each cell defined
by extension size, end, strand and depth (300 or 3,000) use 15 pairs. Rotate each pair
through long-label shares of 0%, 10%, 50%, 90% and 100%. Give three pairs each
starting offset. For a shared molecule use the same ID and insert. On the longer
transcript use the common start unless a uniform draw selects the extension. Verify
the start law, mate sequences, order and identifiers at every visit.

Count which groups allow an offset change without changing any paired read. Since
five is prime, a nonzero rotation preserves the five ordered sets exactly only if they
all agree. Require the original cell balance. Match each exchangeable pair to an
available offset to minimize or maximize the loss difference using one common truth
for the two estimators. Check by enumerating the remaining multiplicities of offsets
and save a witness for each extreme. This sensitivity concerns the chosen rotations.
It has no coverage probability. Show the actual losses by mixture as well as the
aggregate on all targets, including those outside the pairs.

### Check unstable estimates on repeated sequences

When two targets have identical reference sequences, measure their effective lengths, uniquely
assigned counts, sets of candidate observations, and the likelihood, coverage and count columns for
each shared observation. Exchange labels and associated data together. Undo the change before
comparing counts. Repeat at one and multiple threads. Quantify both absolute movement within the
group and any spillover elsewhere, including after numerical convergence.

For a small number of distinguishing observations, remove only the extra candidate, keeping all
other alternatives and every observation. Restore one entry at a time. At fixed pooled mixture
weight and background, profile the likelihood of different splits among the copies. This isolates
evidence for naming one copy from evidence for the group. Report the group beside individual IDs.

Trace these observations through alignment and scan. Where an aligner writes complete paired hit
indices, compare geometric pairing with the subsets also supported by those indices. Retain all labels
associated with an equivalent location, and keep missing or malformed tag cases as controls. The
aligner’s pairing is one interpretation of the reads. Score this sensitivity on simulated data before interpreting changes
in public samples. Avoid changing the release pairing rule in the middle of a reference comparison.

## Counts, calibration and uncertainty

- Record input, retained, aligned, rejected, off-index, withheld, annotated, nascent and DNA masses where
  supported. Reconcile the accounting by source, including secondary records with a single pair key.
  For simulated FASTQs, verify mates and compare per-transcript input counts against realized truth.
  Reconstruct the retained truth from the exact surviving pair IDs. Report both original and retained views,
  with aligned-only diagnostics confined to one aligner. A surviving oracle BAM retains the original alignments
  and controls pair membership only. Trimming can still change the bases seen by a mapper.
- Score counts on the union of truth and estimates. A missing estimate contributes zero. Preserve ID versions.
  Use only predeclared exact alias groups and record cross-gene aliases. Fail on duplicate IDs, unexplained
  targets, mismatched gene IDs, missing runs or nonfinite counts. Compare transcript mass on silent targets,
  missed expression, positive excess, deficit, signed net and absolute error without rescaling to an equal sum.
  Include an all-zero prediction for each annotated count endpoint. Report `gene_gain_over_zero` and
  `transcript_gain_over_zero` in fragments. A negative value signals worse recovery than predicting zero,
  including in a stratum where the method ranks first. This control needs no training and leaves
  unreported DNA and nascent estimates undefined. As a secondary sensitivity check, grant each
  comparator its best single nonnegative multiplier against truth. For L1 this is a weighted median of
  truth divided by the estimate over positive estimates, weighted by those estimates. Targets with
  zero estimates keep their full truth as error. Keep this truth-assisted score separate from the
  unmodified tool rankings.
  Report TPM, abundance-stratified relative errors and rank correlations as secondary diagnostics.
- Report two sensitivity scores beside the ID-based endpoints. For `sequence_l1`, first sum estimates and
  truth over transcripts with the same full oriented sequence. For `gene_set_l1`, do this only for genes
  with identical sets of full transcript sequences. One shared isoform alone cannot join two genes with
  different repertoires. Both scores retain unindexed truth separately. Never pool by gene name, by approximate
  similarity or by reverse complement. True allocation to copies can be unidentifiable from sequence alone.
  Report the number of tied transcripts and genes, the truth in each influential tie and the original errors.
- Evaluate the ranking under alternative integer assignments of the same identical-sequence truth.
  Keep the labels shared across both methods. In a titration, also subtract the zero-dose contrast
  using the same allocation of RNA across all four tables. Record the minimizing and maximizing truth
  per endpoint. Do not combine bounds from two independent optimizations of the tools or doses.
- For each gene write transcript excess `E` and deficit `D`. Its transcript error is `E + D`, its gene error
  is `|E − D|`, and `min(E, D)` is the mass that cancels within that gene. This is an identity on totals.
  Identifying which molecules moved requires source-level assignments. Show top contributors and repeat
  the comparison excluding each as an influence analysis, retaining all genes in the primary score.
- For calibration, keep the original per-object incidence score and its chance correction. Read
  `boundary_fragments` alongside it for error after conversion to conserved fragment mass. Use the oracle
  conversion error to measure how much remains even with correct crossing counts. Also report signed pool
  errors, both gross source-to-destination flows, DNA posterior reliability and Brier score where available.
  Keep the true-zero rows in absolute counts. Never divide by a zero DNA denominator.
- Analyze each depth, DNA level, strand and capture condition separately. Report unstranded capture as
  deferred. For each candidate minus baseline, compute a paired difference within the same library before
  reporting medians, ranges and signs. Three seeds are descriptive. Nested depths, swapped orientations,
  repeated mixture fractions and multiple estimates of one sample are dependent.
- For confirmation freeze a primary endpoint, comparison family and acceptable regressions before the holdout.
  Choose the number of independent libraries from the precision of pilot paired differences and a prespecified
  scientifically meaningful change. Resample independent donors or independent simulation draws as blocks,
  retaining their paired conditions. Report 95% intervals when replication supports them. Keep donor-specific
  results when donors are scarce. Use a multiplicity adjustment for confirmatory secondary contrasts and
  label post hoc subgroup discoveries exploratory. Preserve a fresh held-out sample for the next iteration.

For a single library, the independent count check reads the original simulator outputs. Point `TRUTH` at
the matching truth directory and `INDEX` at the simulator's matching target/alias map. Give each invocation
a fresh output directory on scratch. The same command with `--by-gene` prints the decomposition.

```bash
set -euo pipefail
: "${REPO:?}" "${INDEX:?}" "${TRUTH:?}" "${RIGEL_OUT:?}" "${SALMON_OUT:?}" "${KALLISTO_OUT:?}" "${SCRATCH_ROOT:?}"
out=$(mktemp -d "${SCRATCH_ROOT%/}/rigel-counts.XXXXXXXX")
compare=(python "$REPO/scripts/design/compare_counts.py" --index "$INDEX" --truth "$TRUTH"
         --rigel "$RIGEL_OUT" --salmon "$SALMON_OUT/quant.sf" --kallisto "$KALLISTO_OUT/abundance.tsv")
"${compare[@]}" > "$out/counts.tsv"
"${compare[@]}" --by-gene > "$out/genes.tsv"
"${compare[@]}" --transcriptome "${TRANSCRIPTOME:?}" > "$out/sequence-sensitivity.tsv"
python "$REPO/scripts/design/paired_bounds.py" --index "$INDEX" --truth "$TRUTH" \
    --transcriptome "$TRANSCRIPTOME" --first rigel "$RIGEL_OUT" --second salmon "$SALMON_OUT/quant.sf" \
    --allocations "$out/witness.tsv" > "$out/label-bounds.tsv"
```

`TRANSCRIPTOME` is the complete oriented FASTA before any duplicate removal, including the index's annotated
controls and all declared aliases. Provide a separate scoring copy and record its provenance if necessary.
The check rejects unexpected IDs and missing sequences, and verifies an alias has its representative's sequence.

## Cluster execution and decisions

- Freeze an input manifest with library ID, seed or independent source, scenario, strand, DNA fraction, depth,
  read and insert distributions, capture, reference and aliases, command, build, input checksums, output schema,
  compiler, thread budget and expected output files. Hash the row and input identities, include the scanner
  build and scan flags in cache identity, and verify each partition before reuse. On scanner changes rebuild
  both scan and origin caches under a new directory. On reader changes verify that the replacement ran, that
  all required fields survived and that the disabled arm has weight zero and saturation one.
- Build each immutable reference once in a new versioned destination. Use a bounded Slurm array indexed by
  manifest row, one attempt per directory and successful-job dependencies for scoring. Keep work trees,
  scheduler logs, temporary environments and products on approved scratch, preserve a scheduler-provided
  `TMPDIR`, and avoid modifying shared indices. Verify lock exclusion across two hosts. A successful scheduler
  exit is insufficient without a valid summary, reconciled counts and a complete condition × arm matrix.
- Keep two runtime views. The complete workflow includes trimming, alignment or mapping, collation, counting
  and correction. The incremental view begins at a reusable BAM or prepared index and names that input.
  Report index construction separately, both one-off and amortized over a fixed sample count. Measure wall time,
  CPU time, peak resident memory, scratch high-water mark, I/O, output size, throughput per million input pairs
  and failure/retry rate. Distinguish elapsed runtime from queue time and CPU-hours from allocated core-hours.
- For speed comparisons, use the same node class and thread budget, record affinity and hidden library threads,
  rotate tool order in blocks and perform three measured runs after a warm-up. Report distributions per library
  and explicitly label warm vs first-use reads. Do not flush shared caches. Sweep 1/2/4/8 threads and increase
  depth only after a pilot establishes safe memory and temporary space. Record memory enforcement and the
  largest locus. Treat mixed-thread exploratory timings as resource estimates only.
- Stop a comparison on invalid truth, duplicated pairs, unequal inputs within a contrast, an inactive intervention,
  incomplete output or unexplained loss of count mass. Preserve failures and retry into a fresh location.
  Reproduce a failure on the baseline first. Add a falsifying test, change one mechanism, rerun its smallest
  affected cells, then expand to the full release panels and independent validation. Log unresolved trade-offs
  and retain negative results. Changing a threshold after seeing test data requires a new holdout.
