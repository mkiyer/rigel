# Rigel development priorities after 0.8.3

The [issue tracker](https://github.com/mkiyer/rigel/issues) had 148 issues and 127 issue comments
on 2026-12-20 at 03:48 UTC. The tables below cover all 67 open issues once each. No open issue
had a release-blocker label or an assigned milestone. This ordering reflects risk to counts,
whether the defect can invalidate another experiment, and the strength of the evidence.
The two candidate lines are local. A change here does not close its upstream issue.

## What to act on first

1. **Protect outputs and the validity of comparisons.** Review the 0.8.4 changes to run,
   index and cache locking, interrupted publication and provenance (#141, #145, #81, #148).
   A reproduced NFS failure made a newly recovered manifest look missing to the next reader.
   Include a second host in the interruption test. Exercise the native concurrency changes
   and capture mutation tests (#143) before accepting any count comparison. Keep the patch
   on index format 14, summary schema 12 and the existing model. Linux passed the clean
   checkout tests. Recheck both candidates on Apple Silicon.
2. **Resolve the transcript decision before changing the default estimator.** The 0.9
   development code prevents revival of a lost component (#147), bounds accelerated steps,
   accumulates scan weights exactly and solves canonically (#34). The optional MAP modes
   distinguish the fit from evidence for removal (#86). A small objective gap leaves room
   for a bad split between near-identical transcripts. On the independent uniform-start
   panel at 5% DNA the Newton candidate stayed inside the provisional *gene* regression
   margin. Its transcript error still exceeded the release across the full panel even
   under the most favorable relabeling of identical sequences. Keep VBEM as the default.
   Review end differences independently of exact copies (#87). In a near-end replay,
   the development VBEM fit improved the 50% mixture but worsened the pure short
   case against 10,000 iterations of 0.8.3. A pooled score can conceal either.
3. **Keep reference choice separate from changes to the estimator.** The real-read E5
   pilot (#122, #12) uses the same pairs under frozen GENCODE 50, mature sense 18S and
   28S, and the latter with sense 45S. It excludes antisense 45S. Keep 7SL separate.
   Score the RNA-only twin, the spike and the original RNA molecules independently.
   Report the full gene endpoint first, then the contribution from newly added genes.
   Reference-dependent drift can be large even when the remaining genes barely move.
4. **Test both benefits and harm of capture changes.** Check stranded 5% DNA first
   (#91, #41). The current within-library split does not justify replacing the local
   exposure model. At true placements, the robust decision (#132) lowered gene error
   on all 24 changed libraries but raised transcript error on 21. The neutral refit (#4)
   harmed every changed sparse-panel gene result. Keep the standard gate and the
   unstranded warning. Require real sparse libraries with documented probe coverage
   before considering within-gene shrinkage (#83).
5. **Measure scaling and residual calibration risk on fixed inputs.** Preserve separate
   tests for the large locus (#78, #79), memory (#37, #39), gene-end alignments (#142)
   and concentrated posteriors (#129). Validate the steep integral (#134, #138) on both
   architectures. Use the reference omission, length-gap and zero controls before judging
   a change to weak strand evidence (#22).

## Reading the issue tables

Rows give the failure to guard against and the experiment to repeat during review.
An implemented check stays on this list until the issue is resolved upstream.
Use the 0.8.3 release as the historical control. A changed scanner needs fresh scans,
origin partitions and certificates in a different directory. Keep the same source
pairs and seed. Repeat any new scientific decision on independent draws and obtain
independent mathematical review before changing defaults.

## First changes and evidence required before scaling up

| Issue | Reason for priority | Evidence to accept or next check |
|---|---|---|
| [141](https://github.com/mkiyer/rigel/issues/141) | Contention silently replaces completed samples. | Reject a second writer and conflicting readers before index load. Allow shared readers and deliberate sequential reruns. Include two hosts, a killed writer and a path appearing during index load. |
| [81](https://github.com/mkiyer/rigel/issues/81) | A cache or denominator error changes every conclusion. | Require provenance and per-origin conservation. Keep incidence and fragment-mass ledgers separate. Exercise failed cache generation, truth-free runs and alignment-specific observability. Recheck older subitems on main. |
| [145](https://github.com/mkiyer/rigel/issues/145) | Unwritable retries waste compute and hidden files can accumulate. | Refuse early. For interrupted publication, prove ownership before removing any file. Test foreign files, symlinks, hard links, crash recovery and a live writer. |
| [34](https://github.com/mkiyer/rigel/issues/34) | A small prior change can move whole counts between isoforms in 0.8.3. | Reproduce the shift with [identical inputs](../../scripts/README.md#checking-two-quant-runs-on-the-same-input). Check both count modes, changed priors and stopping reasons. Replay the locus at matched time and extended budgets. Compare sequence groups as well as individual targets. |
| [143](https://github.com/mkiyer/rigel/issues/143) | Missing tests admit scientifically different capture fits. | Kill each of the eight specified mutations independently with a passing control. Exercise both likelihood refusals. |
| [142](https://github.com/mkiyer/rigel/issues/142) | Equivalent alignments at a gene end produce different counts. | Test both ends and both mate orders, the exact length bound, one more base of evidence and paired native builds. Keep existing clipped and spliced alternatives unchanged outside the exact rescue. Rebuild scan caches after adoption. |
| [144](https://github.com/mkiyer/rigel/issues/144) | A bad destination wastes a build. Annotation quirks can change the target set. | Preflight without creating files. Separately test trailing whitespace, damaged optional attributes and genes spanning strands. Preserve strict validation of essential fields and make any tolerant-mode losses explicit. |
| [4](https://github.com/mkiyer/rigel/issues/4) | Extreme unstranded capture can look favorable against other tools and still lose to zero. | Protect clean RNA. Score gene and transcript errors against zero, signed DNA deficit before EM and nascent mass. Verify the RNA control matches before acting on a warning. |
| [122](https://github.com/mkiyer/rigel/issues/122) | Missing 45S models can dominate apparent contamination. | Freeze standard and augmented references, re-align identical pairs, count movement into rRNA, other genes and gDNA. Use the two sense-only additions and exclude antisense 45S. Stress genuine local DNA alone and mixed with RNA. Keep 7SL separate and augmentation opt-in pending review. |
| [12](https://github.com/mkiyer/rigel/issues/12) | Annotation omissions bias even genes that remain. | Compare full, deliberately incomplete and restored references, with truth on the union and on shared targets. |

## First scientific comparisons

| Issue | Question and next decision |
|---|---|
| [91](https://github.com/mkiyer/rigel/issues/91) | Which boundary classes account for the excess above chance at 5%? Compare frozen messages, RNA-presence and grid ablations. Test local density on held-out genes or independent donors. A true-count donor is a ceiling only. |
| [132](https://github.com/mkiyer/rigel/issues/132) | When does uneven DNA suppress real capture or trigger a false call? Cross probe coverage and amplification location. Replay the same conflicting-interval rule on ambiguous placements from another locus. Isolate effects on the decision by replacing one block at fixed model parameters. |
| [83](https://github.com/mkiyer/rigel/issues/83) | Can measured exposure from an independent donor improve isoform estimates? Use matched, mismatched and zero-DNA controls. Hold each template’s gene, DNA and nascent allocations fixed and redistribute only among its observed isoform candidates. Keep the ordinary-length control. |
| [1](https://github.com/mkiyer/rigel/issues/1) | Does false gDNA trigger capture? Separate the zero-DNA, fully annotated control from shadow transcription, and log both gate output and downstream changes. |
| [146](https://github.com/mkiyer/rigel/issues/146) | Is gate evidence concentrated on a few short, high-expression exons? Hold them out of fitting only, keep their truth in scoring and include a true sparse panel. |
| [147](https://github.com/mkiyer/rigel/issues/147) | Hold the solver input fixed. Trace a single component from two ordinary updates through extrapolation and stabilization. Compare strict residuals with a long ordinary solve and perturb one proposal at a time. Include the [MTMR3 and zero-DNA controls](BENCHMARK_PLAN.md#regression-cases-for-support-and-effective-length) to separate persistent changes from budget effects. |
| [86](https://github.com/mkiyer/rigel/issues/86) | Can evidence-based removal reduce unsupported isoform mass? Start with a fixed MAP comparison and test expressed low-abundance and true-zero isoforms separately. |
| [135](https://github.com/mkiyer/rigel/issues/135) | Masking the incoming negative-strand level raised MTMR3 transcript error on the released code. Preserve the opposite-face control. Track CACNA1I separately at 0.3% and 0.5% DNA. Check that an intervention cannot move any fragment outside its gene or its candidate set. |
| [118](https://github.com/mkiyer/rigel/issues/118) | How sparse can probes be before the new reader misses true capture? Sweep panel coverage and gDNA independently with an uncaptured twin. Recheck the residual after the reader replacement. |
| [119](https://github.com/mkiyer/rigel/issues/119) | Do short unobserved exons depress the junction cap? Hold out entire intervals. Check the fitted junction proportion, relative length error and final assignments. A better held-out proportion can coexist with worse lengths. |
| [89](https://github.com/mkiyer/rigel/issues/89) | How much nascent mass reaches annotated genes in low-DNA capture? Track source-resolved assignments and gene inflation. Nascent share remains a stress test. |
| [10](https://github.com/mkiyer/rigel/issues/10) | Does repeat mapping remove the true DNA placement? Compare oracle, STAR with one and many reported loci, and a matched masked reference. Distinguish missing, wrong-only and retained-origin cases. |
| [120](https://github.com/mkiyer/rigel/issues/120) | What does a short anchor tell calibration? Compare equivalent CIGARs on each side of the homology limit and inspect the exon–intron booking. |
| [78](https://github.com/mkiyer/rigel/issues/78) | Does one gDNA rate bias a fused locus? Log errors by component before and after a controlled bridge and a local-rate substitution. |
| [79](https://github.com/mkiyer/rigel/issues/79) | Can the solver handle a locus containing most of a library? Check a sparse chain and an unanchored cycle beside wide fused loci. Sweep bridge multiplicity and record memory, residuals and error at equal compute. |
| [39](https://github.com/mkiyer/rigel/issues/39) | Does the released memory work hold at depth? Measure resident memory, spill, I/O and stage times over nested depths, threads and a constrained memory budget. |
| [37](https://github.com/mkiyer/rigel/issues/37) | Do optional diagnostics defeat the memory bound? Compare disabled, enabled and streaming summaries on the same deep input. |

## Targeted follow-ups

| Issue | Experiment or condition for promotion |
|---|---|
| [129](https://github.com/mkiyer/rigel/issues/129) | Sweep depth and lattice offset against a fine reference. Check variance collapse and density bias independently of aggregate scores. |
| [138](https://github.com/mkiyer/rigel/issues/138) | Bound evaluations and check quadrature error with a high-precision reference at adjacent slopes, on both architectures. |
| [134](https://github.com/mkiyer/rigel/issues/134) | Profile the strand term on representative counts and threads. Require unchanged calibrated values before accepting speedups. |
| [23](https://github.com/mkiyer/rigel/issues/23) | Downsample nested molecules at fixed DNA fractions and identify when the landscape collapses. |
| [82](https://github.com/mkiyer/rigel/issues/82) | At fixed intronic depth, vary available strand evidence and measure DNA assigned to intronic RNA. |
| [42](https://github.com/mkiyer/rigel/issues/42) | Cross RNA absence with both-strand admission in low-count slots. Check false DNA and deep-slot stability together before coupling priors. |
| [21](https://github.com/mkiyer/rigel/issues/21) | Toggle each route by which the same prior reaches the solve and compare against an analytically solvable one-object case. |
| [22](https://github.com/mkiyer/rigel/issues/22) | Require invariance to strand estimates when the strand channel carries no information. |
| [25](https://github.com/mkiyer/rigel/issues/25) | Compare equal-width regions with different available starts and asymmetric boundaries. Record each transfer price independently. |
| [45](https://github.com/mkiyer/rigel/issues/45) | Use one-, two- and three-object chains to compare each message against exact enumeration. |
| [28](https://github.com/mkiyer/rigel/issues/28) | Replace the pooled conversion with an origin-specific oracle. Report both crossing total and conserved DNA mass. |
| [17](https://github.com/mkiyer/rigel/issues/17) | Trace multimappers to the certified RNA tally by true origin before and after the drain. |
| [18](https://github.com/mkiyer/rigel/issues/18) | Compare unique-only traffic with all traffic for the second pass. Verify pooled counts and placement calibration. |
| [29](https://github.com/mkiyer/rigel/issues/29) | Vary one pruning reference at a time on ties and near-threshold candidates. Test invariance to candidate order. |
| [14](https://github.com/mkiyer/rigel/issues/14) | Compare clipped and fully observed mates crossing a junction. Score admissibility, inferred length and candidate cost. |
| [140](https://github.com/mkiyer/rigel/issues/140) | Separate retrocopy and template-switch decoys from true splices and short homologies. Require a measurable prevalence before a model change. |
| [8](https://github.com/mkiyer/rigel/issues/8) | Substitute known RNA for booked mass in the cap fit only and measure induced length error. |
| [33](https://github.com/mkiyer/rigel/issues/33) | Contrast junction-spanning and exon-only baits on the same isoform mixture. Report where gDNA alone cannot identify the effect. |
| [2](https://github.com/mkiyer/rigel/issues/2) | Hold targeted expression constant while adding off-target RNA. Compare the fitted weight and local gene errors. |
| [3](https://github.com/mkiyer/rigel/issues/3) | Compare probes inside and outside the annotation at matched captured depth. Trace movement of the global background. |
| [19](https://github.com/mkiyer/rigel/issues/19) | Reverse the length gap. Compare the same RNA templates under both length distributions, then compare simulated to aligned placements. Check both genes and isoforms. |
| [20](https://github.com/mkiyer/rigel/issues/20) | Trace shrinkage over depth at equal, shorter and longer DNA fragments with a held-out comparison. |
| [27](https://github.com/mkiyer/rigel/issues/27) | Vary only the strand-specific length distribution. Preserve the equal-length control. |
| [13](https://github.com/mkiyer/rigel/issues/13) | Sweep near-coincident synthetic span endpoints and compare counts and ambiguity across the tolerance. |
| [30](https://github.com/mkiyer/rigel/issues/30) | Test pseudocount sensitivity by depth and multiplicity after the solver baseline is stable. |
| [32](https://github.com/mkiyer/rigel/issues/32) | Derive or perturb one scoring penalty at a time. Use out-of-sample placement error and probability calibration. |
| [48](https://github.com/mkiyer/rigel/issues/48) | Trace paired cases immediately below and above each hard cut. Promote discontinuities with large effects under ordinary inputs. |
| [46](https://github.com/mkiyer/rigel/issues/46) | Test transfer from DNA to cDNA on matched independent material with shared baits. Simulations alone cannot validate the premise. |

## Maintenance, decisions and deferred work

| Issue | Disposition |
|---|---|
| [148](https://github.com/mkiyer/rigel/issues/148) | Keep the concurrent log-gamma reproducer, fault tests for unsupported file operations and the equation check separate. Reconcile the remaining audit points against each release line. |
| [80](https://github.com/mkiyer/rigel/issues/80) | Reproduce remaining items after the release fixes. Exercise the feasible-start law on long fragments and missing strand tags on multi-hit pairs. |
| [88](https://github.com/mkiyer/rigel/issues/88) | Audit format cleanup against schema 12 and preserve explicit migration errors. |
| [133](https://github.com/mkiyer/rigel/issues/133) | Reconcile completed reader cleanup against the remaining list. Preserve the one-sided slope test. |
| [116](https://github.com/mkiyer/rigel/issues/116) | Confirm reachability and API use before removing helpers. Separate no-change cleanup from numeric proposals. |
| [40](https://github.com/mkiyer/rigel/issues/40) | Consolidate recomputations only where pinned outputs and diagnostics agree. |
| [87](https://github.com/mkiyer/rigel/issues/87) | Owner decision on near aliases remains open. Separate identical full sequences from genuinely different ends at 1, 5, 20 and 100 bases. Report both ungrouped and exact-sequence scores. Preserve the existing index collapse policy. |
| [16](https://github.com/mkiyer/rigel/issues/16) | Parked until adapter read-through truth and distinguishable chimeric controls are available. |
| [41](https://github.com/mkiyer/rigel/issues/41) | Parked. Reassess the boundary floor with #91 using exposure inferred from the opposite half and a no-change control. |
| [43](https://github.com/mkiyer/rigel/issues/43) | Parked. Require an identifiable unstranded exon control before changing the held row. |
| [44](https://github.com/mkiyer/rigel/issues/44) | Parked. Reproduce propagation of a noisy lower bound with a controlled neighboring chain before redesigning it. |
| [47](https://github.com/mkiyer/rigel/issues/47) | Parked. A length contrast under capture needs a nondegenerate, independently measured positive control. |

## How to use the closed issues

Keep the 81 closed items as historical controls. In particular, preserve origin and input guards, native EM and
scan edge cases, score denominators, cold-cache runs, mutation tests for the reader and zero-DNA controls.
A closed issue is a reason to reproduce an old failure on the current code before counting it as new work.
The [experiment plan](BENCHMARK_PLAN.md) gives the paired comparisons and promotion criteria.
