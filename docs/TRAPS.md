# TRAPS — mistakes this project has already made

Read before designing anything. Each rule is a mistake already made here, stated as what to do and why. A rule is not
a measurement (where the tool stands is `ROADMAP.md`'s), and open problems live in GitHub issues, rulings and
derivations in `DESIGN.md` and `EQUATIONS.md`.

Cite a rule by its name, e.g. `TRAPS: panel-before-src`. A rule starts at column 0 as its bold name and a full stop,
and is one paragraph; no other line here starts with bold, because `tests/test_docs_boundary.py` reads every such line
as a rule. A rule names a defect, never a licence: citing one authorises no mechanism and vetoes none.

## Gates and validation

**self-checking-validator.** Validate a result by re-deriving it with a different algorithm, never through the
builder's helper or its arithmetic: such a gate cannot fail while the code is self-consistent, so it certifies the
defect and fires on the repair.

**perturb-every-gate.** After the falsification test passes, break the fixed code and watch each gate fire. A
perturbation that fires nothing names a missing gate, usually a fixture that cannot see the rule (one reference,
symmetric classes, pieces all longer than a fragment, one side of a clamp untouched): fix it and perturb again.

**could-the-arm-have-fired.** Count the opportunities a change had to fire and print the count beside its result.
Fixtures and controls are arms too: ask whether each could have failed (a structurally pinned object cannot) and holds
the channel that could overturn the claim; an oracle arm must reach every population its truth describes.

**an-ablation-that-never-ran.** Make every arm prove it ran: assert the patched name exists (patch through
`sys.modules`), count firings and raise on zero, and log what it applied rather than its flags. An inert arm reads as
"no effect", and an inert prototype as a refutation.

**two-checksums-are-not-two-draws.** Take independent choices from independent randomness. The CRCs of one read name under
two salts differ by a constant, so a test set that drew "keep this read" and "turn its strand" from two of them turned
reads that were chosen together, and its strands were not what it claimed. A keyed hash, or one generator, has no such
tie.

**fused-arithmetic-splits-twin-paths.** Compile every module so that no product is fused into a sum
(`-ffp-contract=off`): a compiler that may fuse does so in one copy of a formula and not in its twin. On arm64 the EM's
first counts at one thread differed in the last bit from those at two, so near-tied isoforms traded fragments with the
thread count, and a likelihood computed alone differed from the one returned with its gradient. A build for plain x86-64
cannot fuse and does not show this. A Clang build with `-mavx2 -mfma` does.

**zeros-hold-places-in-a-lane-sum.** Add a sum's terms in one order at every lane width and on every processor. A sum
taken lane by lane depends on where each term stands, so taking out the zeros of isoforms without RNA moved the last
bits on arm64, the one processor whose lanes were summed apart.

**a-gate-that-already-passed.** Check which gates would have failed before the fix; one that passes with the defect
present is no falsification.

**right-conditional-wrong-marginal.** When every per-observation conditional is right, only a check on the marginal
sees a wrong marginal.

**a-test-that-redefines.** Give a shared definition one home in production code, imported everywhere; a test that
re-derives it inline cannot see it drift.

**a-gate-that-reconstructs.** Gate a symmetry or invariance the code cannot fake, not a reconstructed value, which is
vacuous wherever the code decides not to use it.

**a-gate-on-the-helper-is-not-a-gate-on-the-caller.** Gate through the public entry point, on a fixture where the
branches differ, and name for every site a change touches the observable that would move and the gate that reads it.

**byte-identity-gate.** Before calling two arms identical, require equal row-key sets, count what the gate still
compares, and re-record the baseline from the current tree: an empty arm scores "identical", a stale baseline or an
expired premise blames whatever is in flight, and a gate comparing almost nothing is disarmed.

**a-clip-hides-a-scale-error.** Perturb both sides of every clip and treat an exact algebraic 2 as a bug: a clip hides
errors on both sides, and a range that "agrees" with a clamp is the clamp. A zero control proves no discrimination.

**a-constant-parked-a-value-off-a-knife-edge.** When removing a constant looks like a regression, bisect it: a finite
jump from an infinitesimal move is a downstream discontinuity the constant hid.

**the-divergence-was-a-barrier.** Before crediting the removal of an infinity, ask what it suppressed: an infinite
variance in a damping term is a structural gate, and a finite one can turn a barrier into a conduit.

**a-green-suite-hid-five-dead-instruments.** After a `src/` deletion, a rename or a shipped-default flip, run the
instruments, not only the suite (`preflight.py --full`): an instrument lives only under the configuration it runs in.
Re-derive a rebuilt quantity by the producer's own expression; one ULP breaks an identity.

**a-repaired-example-is-not-a-repair.** Try a repair on designs drawn at random, and on series in which one read pair
comes after another, and not on the example alone that showed the fault. One rule for the evidence of exons passed both
examples of its reviewer, while in a simulated design drawn at random the pairs of one gene still moved 20,955 fragments
at other genes.

**a-truth-set-without-the-case.** Before a change is judged on a truth set, count the libraries in it that hold the case
the change is for, and add some where there are none. A new law for the space between the genes had passed the truth
sets, none of which held a genome with few regions there, and on drawn ones of that kind the first read pair in an empty
region moved 74 of 753 libraries further than drawing them again.

**a-refusal-needs-a-way-out.** Try a check on many valid forms of its input, and follow its own advice wherever it
refuses. A check of a genome's index refused 1,608 good ones among 6,000 random edits, and what its message advised
helped with none of them.

**the-deliverable-is-not-reproducible-by-default.** Hold two runs that must agree bit for bit
to it at several thread counts. Until 0.9.0 the scan's workers summed float64 banks in finishing order, so above one scan
thread the tally's last bits moved and reached the EM; now they sum exactly. The EM's seed is fixed (`EMConfig.seed = 0`).

**off-grid-message-mode.** Keep every message mode inside its grid's domain: an out-of-range mode pins the boundary, the
most certain message that a channel can carry. Capture every delivered channel in the debug output, and build a message
in the destination's coordinates, since a raw count tilt inverts sign on an antisense protocol.

**uncertainty-metrics-reward-less-information.** Quote a fixed-denominator accuracy (the mass-weighted error over all
objects, and Σ|err|) beside every metric of the solver's stated uncertainty: each improves as the solver loses
information.

**the-intermediate-is-not-the-deliverable.** Report the upstream and the shipped column on every arm and never rank on
the upstream one: a fitted stage downstream can learn the upstream bias and reverse the win.

**an-identity-with-a-qualifier.** Price the complement of every identity that holds "over", "for", "assuming" or
"where" something; the qualifier names a population nobody has sized.

**a-flat-pile-is-not-a-knot.** Before merging modules, ask whether the problem is entanglement or missing order:
naming the layers already present finds the upward imports, and merging a flat pile only makes bigger files.

## Measurement and inference

**score-against-truth.** Score against truth (the per-fragment truth in the oracle BAM's read names), never the
previous run, and raise on a truth label you do not recognise: nested aggregates double-count when summed.

**re-record-the-baseline.** Vary one thing per experiment and re-record its baseline from the current tree in the same
session; a delta against a stored baseline is not attributable.

**measure-the-ceiling-first.** Before building a correction, hand the consumer the exact answer for that channel and see
what perfecting it is worth (`quant_accuracy.py`'s injection arms); a far better input is worth nothing to a consumer
that reads it weakly. An A/B shows whether a change helped; a ceiling shows whether to start.

**a-symptom-is-not-a-second-defect.** Before calling a downstream number a second bug, substitute only its upstream
input and re-run the shipped downstream code; a ceiling prices only what is built after its injection point, so write
that point down. When each input alone moves an error little and all together move it fully, go one stage upstream.

**attribution-must-survive-a-shuffle.** Re-run every truth-fed arm with the truth shuffled; an oracle a scrambled
oracle also beats has not priced the truth.

**price-the-halves-separately.** Price each half of a diagnosis on its own; the fully diagnosed half need not be the
valuable one.

**never-pool-the-strata.** Report every score per stratum with its denominator named: a pooled mean masks unsolvable
objects and a sign flip between strata, and lets the deferred stratum, which carries most of the error, set the number.
A score over a mechanism's own targets is a diagnostic; only one over all live slots is a verdict.

**excluding-a-population-hides-it.** Gate every population excluded from, or admitted to, a scored denominator, report
the solvable fraction beside every accuracy, and never cut on a fitted residue; a class ratio needs objects that can
supply its numerator.

**zero-target-guards-are-one-sided.** Use zero-gDNA rows as false-positive checks only: at truth zero, any change that
lowers the gDNA estimate scores better.

**hard-labels-miss-soft-change.** Report Σ|err| and the directional split beside every net error: an identical
hard-label result is no evidence, and a net only bounds the error from below.

**a-single-level-panel-cannot-see-a-constant.** Check the panel varies what the deliverable estimates, at three levels
at least, and substitute a candidate by its own class mean: if that costs nothing, the candidate is a constant.

**score-the-consumers-own-count.** Write down which line of the consumer reads a number and which fragments it counts,
score against that set, and apply the same selection to the noise floor's draws.

**weight-it-like-the-consumer.** Weight an average as the consumer weights it; a bp-weighted and a fragment-weighted
mean measure different quantities.

**draining-breaks-the-oracle.** Take a per-fragment truth partition only before a step that conditions on the whole
tally: the second pass reads the payload's own densities, so parts drained separately are not the whole drained.

**an-equal-length-panel-defeats-the-lift.** On an equal-length panel run both sides undrained and price the drained
lift's span-tie ambiguity, which equal lengths make the common case.

**a-length-gap-bypasses-calibration.** On a length-gap panel score calibration against oracle calibration beside the
end-to-end number: the EM can assign by length alone, so a good end-to-end number can sit over broken calibration.

**judge-a-ruler-by-its-within-gene-spread.** Judge anything the EM divides by on its class scale and the within-gene
spread of its log error (`ruler_vs_truth.py --scale`), against the yield the reads were drawn with: the EM reads
ratios inside a locus, so a length closer to truth per transcript can still split isoforms worse.

**a-profile-share-is-a-ranking.** Use a profiler's share to choose what to open and an interleaved A/B pair to price
it: cProfile inflates many-call functions, and a toy ranks hotspots backwards, so profile on a deep real library.

**a-locus-cost-shows-at-depth.** Measure the time and memory of anything that works per locus on a deep real library
at two depths or more, never on the panels alone. The largest locus grows with depth in its fragments and in every
per-fragment quantity at once, so a copy per candidate, or a search per stranded fragment, passes every panel and the
2 M-pair run. 0.8.2's sampled repair took 52 s at 2 M pairs and did not finish at 81 M, and the EM's per-locus copy
of its candidates set that library's 60 GiB peak.

**time-it-on-a-genome.** Time every native change on a whole-genome library before its accuracy is read. A pass over all
objects inside a pass over all objects took no time on the test chromosome and a quarter of an hour on a genome of two
million, and every test passed.

**freed-is-not-returned.** glibc keeps freed memory resident. An array below its mmap threshold stays in the heap, and
what a worker thread allocates stays in that thread's arena after it is freed, where no other thread reuses it. So a
change to where or when a structure is allocated is judged by the run's peak RSS, never by the bytes it holds.
Concatenating the transcript frame's blocks kept half the frame's saving resident, and building the EM's equivalence
classes on the locus's threads held 0.77 GiB more at 20 M pairs while its SQUAREM ran 4 % slower.

**a-deep-benchmark-masks-errors-at-ordinary-depth.** Judge a change that reads counts object by object at an ordinary
depth too. The ladder's 10 million fragments lie on two chromosomes and are as deep as about 350 million over a genome,
so a tenth of them is a normal library (`TESTING.md` §0). A captured exon that holds nine gDNA fragments on the ladder's
1 % rung holds one there. A rule for which exons train the density prior moved nothing on the ladder. On five captured
panels thinned that far, with 30 % of the reads turned to the wrong strand, it cost 51,381 fragments of gene error.

**a-second-repair-hides-the-harm-of-the-first.** Run each step alone over the whole design set, against the build it was
made from, before the next is stacked on it. A term dropped from the capture fit on the evidence of a few libraries cost
188,638 fragments of gene error over 58 simulated ones. The symptom was then repaired elsewhere, by publishing an
average in place of a median, and once the term was back that repair cost 181,001 by itself.

**a-diagnostic-needs-a-truth-too.** Hold a number that is reported as a warning against the truth before a user reads
it. How far the last refit moved the gDNA was reported as a sign of how far off it may be, and it had the wrong sign in
11 of 36 simulated libraries and less than half of the size in 11 more.

**panel-before-src.** Run the panel arm before writing a mechanism into `src/`, and name the substrate of every claim:
a toy can invert a ranking, since its objects lack their own evidence and a message is nearly free there.

**prove-the-substrate.** When a simulated axis is the axis being judged, gate the simulator on it, and when an error
concentrates on one simulated mechanism, A/B the simulator's assumption before engineering against it. Read the
sampler's weight for the population under study, since a substrate knob can suppress it.

**can-the-benchmark-resolve-it.** Prove a benchmark resolves the axis being changed: score each requirement against
its degenerate value, which is what a structurally blind suite scores.

**a-broad-population-carries-no-prior.** Before fitting a population prior, measure the pooled width against the
per-object uncertainty; if it is wider, there is no prior to be had.

**a-better-score-from-a-worse-reading.** Hold a changed reading against its own truth before crediting it with the
score. Fitting the exons' density law a refit later lowered the isoform error of a simulated library with 0.1 % gDNA,
because it read a capture of 750 at 124 where the other read 290. It cost every small panel.

**one-draw-cannot-rank-estimators.** Rank estimators on replicate libraries (new abundance draws), choosing on some and
reading on the others. On one draw two estimators trade places: at unstranded capture OFF 5 % gDNA, VBEM minus MAP ran
from +7,616 to −6,318 fragments over four draws (issue #86).

**a-redraw-holds-copies.** Judge how steady a result is on halves of a library, or with one read pair in ten left out,
and not only on the library drawn again from itself. In such a redraw 37 of 100 pairs are copies, and with them the
chance of capture crossed one half in nearly every redraw of five captured libraries that hold little gDNA.

**compare-moves-with-moves.** Hold how far a change moves the counts against how far another draw moves them, and never
against how far the errors of the draws differ. Draws that all miss the same thing have errors alike: a simulated
library that a few pairs moved by 131,288 fragments seemed to move thirty times as far as a redraw did, which moves it
by 138,426.

**steady-is-not-right.** Judge whatever makes a result steadier against the truth as well, for a rule that reads nothing
is the steadiest of all. Copies of one spliced molecule could be kept from RNA's length law by leaving out the length
that shows most, and that took the law away from a real library with 595,022 spliced fragments.

**price-it-on-archived-tissue.** Price a rule about reads on archived tissue, gene by gene, before it is called cheap.
One that costs 0.03 to 0.10 % of the spliced pairs in five human libraries costs 0.2 to 1.4 % in seven of archived
tissue, and in one of these over 5 % at 157 of 3,266 genes (all real).

**a-count-across-one-fragment-is-not-the-mass.** Read false and missed transcript counts beside the error by truth
bin. They count transcripts crossing one fragment, so an estimator that moves thousands of fragments between
near-identical isoforms leaves them nearly unchanged: 4.3 % less error, false calls 1,985 → 1,870 (issue #86).

## Pools, selections and divisors

**a-cancellation-is-conditional-on-its-support.** Write a reciprocal-opportunity expectation with its support factor,
`E[Σ 1/A] = ρ · P(A > 0)`, and gate it with fragments placed outside the support, where nothing deposits.

**a-purity-filter-is-a-length-filter.** Before excluding fragments from a length pool, ask what the criterion
correlates with: barring the partly inferred lengths bars the long fragments. Key a pool on determinacy.

**pure-and-length-censored.** Ask what a pool's selection correlates with, not only what it selects: contained
intergenic or intronic gDNA is composition-pure and, beside a probe, length-censored.

**divide-by-a-probability.** Divide a pool by its opportunity as a probability, `A(w)/T(w)`, never a count:
`count(w)/A(w)` recovers the drawn distribution, and every consumer needs the realised one.

**opposite-tilts-must-not-pool.** Never apply one divisor to summed pools of opposite opportunity tilt; sum the counts
and the matching per-pool opportunities, which is the inverse-variance average of the per-pool estimates.

**a-correction-needs-a-bound.** Before taking a contaminant out of a measurement, work out how wrong the corrected value
can be where the premise fails, and let it fail towards no correction. gDNA's length law was read between genes and
freed of the RNA there, whose share was whatever lay beyond an even background. Real gDNA lies unevenly, above all where
probes capture it between genes, so gDNA was taken for RNA, and the correction divided by the small difference of two
such shares. The law lost its short side, and the EM called up to a tenth of a real library's gDNA RNA. No panel showed
it: simulated gDNA is even, and on most panels as long as RNA. Look for a part of the data that is free of the
contaminant before subtracting it from the whole: gDNA lies on both strands and a gene's RNA on one, so the strand that
holds fewer fragments needs no correction for RNA. Decide which strand that is without the fragment that is read, or a
region with one fragment is never read, and small regions count for too little.

**one-reference-for-all.** Score two versions against one reference, not each against its own reading of the same RNA without the gDNA. A version
that counts more RNA as gDNA in both libraries looks perfect in the difference. The first repair of the length law did: its
total was 3,342 fragments off, and a third more RNA than before was counted as gDNA. Count the gDNA lost and the RNA taken apart, or score each read.

**two-divisors-opposite-sign.** Differentiate two divisors built from one pmf before hunting a bug in either; they can
respond with opposite sign. Read the simulator's sampling code, not its docstring, before pricing a selection.

**a-pooled-rate-cannot-see-a-short-object-factor.** Compute the pooled weight of the objects a factor acts on before
building a panel to exert it: a pooled rate is dominated by the largest objects, and blind when applied per component.

**a-mean-of-ratios-inherits-the-partition.** Use `Σmass / Σopportunity`, never a mean of per-object ratios, and test
invariance to a re-partition that leaves the data unchanged.

**a-zero-count-is-a-measurement.** A zero count measures a density with finite precision: under Jeffreys, `a` events
over exposure `E` give `Gamma(a+½, E)`, so zero over a megabase is far more informative than zero over 200 bp.

**a-ratio-cannot-carry-zero.** Before fixing a source that sends nothing, check that its channel can carry the value: a
multiplicative transport cannot represent zero.

**frame-free-is-not-assumption-free.** When a divisor cancels, examine the nuisance profiled out: a frame-free term can
still be flat in the parameter, and a channel whose benefit tracks the answer, not the evidence, is a prior.

**an-upper-bound-is-not-an-estimate.** Never read a shared bound as evidence about who shares it: a transcript inherits
its path's minimum density from objects it does not own.

**fractional-mass-is-the-problem.** Keep multimapper and ambiguous-path assignment integral: a conserved fractional
mass makes a fragment's deposits depend on region sizes, where its crossing counts depend on nothing.

**conservation-misses-mis-attribution.** Gate a deposit rule per object, on an axis the rejected rules cannot express;
mass conservation holds under every alternative.

**a-fold-grows-a-heuristic.** Give a consumer the axis it lacks rather than folding a quantity onto one it has; the fold
grows a repair heuristic that outlives its reason.

**a-set-chosen-by-what-it-shows.** Where an object is examined because of what it shows, condition each likelihood on
that selection. The exons evaluated for RNA of the other strand are mostly those with a fragment there. Evaluated
without that condition, a third of those in one captured library would hold such RNA, and with it 2 % do.

## Estimation and solver design

**purity-is-a-property-of-the-annotation.** Never assume a structural class is pure gDNA ("intergenic" is whatever the
annotation leaves over), and resolve RNA-vs-gDNA by likelihood, never membership: gDNA is compatible with everything
unspliced. Use the half of a statistic a contaminant cannot reach, and check nothing pushes the other way.

**one-hop-lifted-out-is-still-the-relay.** A value computed at one object and consumed at another is a message: put it
in the policy under `calibration/messages/` and price it there. Reasoning about how an exon gets its gDNA level (a
pooled reference, an imputation, a bound) is re-deriving the message passing that ships as `transfer`.

**a-message-from-the-destinations-belief.** Build a message from the destination's constants and observations, never
its belief, which it would only confirm; transport by the claim's own component measured at both ends, never by a
total or the source's belief.

**recompute-from-the-oracle.** Before correcting a formula, substitute its definitions and recompute it from the
oracle; an impossible-looking ratio may be right.

**variance-fitted-on-the-belief.** Never fit a variance, or any component, on the solver's own unsolved belief, and
never repair a bias with a variance: neighbours that share an error agree on it, and the confidence propagates it.

**two-gaussians-one-latent.** Never hand a solver two Gaussians built from one latent: `log f` and `log(1−f)` are
correlated exactly −1, so their summed Fisher information is over-confident.

**a-variance-fixed-at-one-composition.** Write a count's likelihood as its own law, never as a Gaussian whose variance
is fixed at one reference composition: the precision then belongs to the reference, not to the cell. The strand term
was `−(u₊ − np)²/(2n p_ref(1−p_ref))` with the reference the slot's incoming belief, all gDNA where both strands may
hold RNA. There, at `κ = 0.99`, it charged a cell of split 0.98 against an observed 0.99 a sixteenth of what the
binomial charges, so deep strand counts were held looser than they are. The binomial alone took the 50-gene panel's
gene error from 314,530 fragments to 19,084 (384,830 to 52,096 before issue #117).

**an-imputation-must-cost-something-every-hop.** Charge every hop a variance for its premise that does not shrink with
depth, and split a message layer's error by whether the destination had its own evidence.

**a-licence-with-no-floor.** Size a licence, or a predicate gating a multiplication, by the density behind it, never
by a precision being positive, and zero a refused claim's precision with its value: a confident zero inverts one
rescale on.

**a-cancelling-defect-pair.** Price a fix to one of two cancelling errors in the arm that removes the other too; one
alone is worse than neither.

**no-prior-means-haldane.** Write a prior for every grid term: omitting one lets the grid supply Haldane, `p(x) ∝ 1/x`,
an improper amplifier toward the vertices.

**a-priors-curvature-is-not-the-datas-information.** Add to a Fisher precision only terms that scale with the data; a
prior's curvature belongs in the posterior.

**an-all-zero-factor-is-inert.** Skip a factor that is zero for every candidate; multiplying by it makes the record a
coin toss.

**density-below-one-fragment-length.** An object shorter than a fragment has no measurable density: a component with
no opportunity emits nothing at zero precision, and "no data" is inert, never "100 % gDNA".

**identical-paralogs-are-bimodal.** Assert an identical-paralog split structurally (even, or `min == 0` and
`max == total`) and score only what is identifiable; never move a seed to make it land even.

**a-clamp-at-the-closed-end-escapes-the-window.** Test a prior at the value the code uses: clamped at the closed end of
its support, it can hold almost no mass inside the solve window while the interior looks fine.

**deriving-one-coordinate-propagates-its-error.** Before deriving coordinate B from A, list what B was exact about and
check A is too, and price A against truth per stratum; a derived quantity inherits its source's error, amplified.

**a-peak-between-two-nodes.** Refinement that looks at an integrand's values alone follows a peak that a node stands on
and misses every other. Judge each cell by what could stand between its ends: a factor known in closed form is examined
there, and a concave one lies below the lines of its neighbouring cells. A mode of the fitted law, a fifth of a cell
wide, stood between two nodes and showed at neither, and 25,867 of a gene's 49,578 fragments went to gDNA. Where a deep
slot's strands contradicted its composition row, the narrow peak on which the two agree best was missed the same way.
And judge each cell at its own width: the curvature at a node, taken over its two cells, vanishes if one of them is
narrow, so the wide cell on the other side was never halved, and a tenth of a posterior was misplaced. A smaller
tolerance cures none of these.

**interpolate-on-the-axis-where-the-lattice-is-uniform.** Do quantile arithmetic on the grid's own axis (`λ`), then
map; interpolating on a non-uniform transform (`f_g`) biases toward the middle.

**a-constant-in-exact-arithmetic-is-not-constant-in-float64.** Where a term vanishes in ℝ, return the vanishing value
and gate it bit for bit (`solve(neutral) == solve(None)`); `repr` any number a diagnosis turns on, since a printed
`0.0000` need not be zero.

**a-face-total-is-not-a-total-without-its-flux.** Add a face's junction flux to its contained and crossing abundance
before comparing totals across a boundary; spliced RNA crosses as flux, so a raw total reads structure as enrichment.

**a-mode-count-is-not-a-well-posed-quantity.** Let no consumer read a shape statistic off a fitted density until a
resolution sweep shows it converges, and measure the share of kernels at the floor (`landscape.knn_widths`) before
reading a bandwidth sweep.

**a-linear-likelihood-emits-a-sign.** Summarise a likelihood asymptotically linear in its parameter as a location plus
an information, never a row handed to a normaliser: it has only a direction, which saturates at a grid endpoint.

**exclude-the-evidence-keep-the-reading.** Where something else explains what an object shows, leave that object out of
the evidence and do not change its own reading. Exons whose assigned gDNA is RNA of the other strand carry no
information on capture. When they were read as uncaptured as well, the gDNA assigned to them was spread over their whole
locus, and beside an unannotated ribosomal family gene error went from 17,462 fragments to 38,592. And leave such an
object out on both sides: counted against capture, it makes a captured library look uncaptured.

**one-number-must-not-switch-many-objects.** Where many objects share a fitted number, let no decision about them switch
at a threshold on it. Exons whose own strands are uninformative all take the library's share of exons that hold the
other strand's RNA. When a share of one half or more made them read as uncaptured, all of them switched at once, at full
depth and not at a fifth of it, and the capture weight of a captured library fell from 1 to 0.02. Use the odds, and test
at the depth of a real library.

**a-limit-is-a-coin.** Let no estimate of a library switch anything at a limit, whatever the limit. Weigh by the chance,
and test what switches are left by redrawing a real library that sits on them. The capture correction came on where
capture was estimated to have added more than a third of the exons' fragments. One real mixture, drawn eight times, was
estimated at 0.328 to 0.352: a hard limit corrected three of the draws in full and five not at all (the owner,
2026-12-26).

**even-odds-are-a-limit-too.** Where the likelier of two explanations is taken, one half is a limit like any other, so
let each count for its chance. In a simulated panel a background lower by two parts in 100,000 took the chance of one
exon's edge from 0.5002 to 0.5021, its reading from 60 to 27 and the library's evidence for capture from 7.5 to 3.3
nats.

**bound-evidence-do-not-weigh-it.** Where evidence may be worth less than it looks, set a limit to it and do not
multiply it, for a factor also takes away what counts against the hypothesis. Exons beside introns with little room were
first counted by a factor. What such exons showed against capture then counted for less too, and an uncaptured library
in which RNA raised 60 of 20,000 genes got a chance of capture of 1.00 for 0.0001 (made counts). A limit to what they
can show for capture leaves the rest as it is.

**a-step-moved-is-not-a-step-removed.** When a step has been repaired, look for it one case further on. gDNA's lengths
no longer rested on one region between the genes, and then six read pairs in the second one set them for the whole
library, and where that was repaired a smaller step was left at the third.

**compare-rna-on-the-same-transcripts.** Read a difference between two places' RNA as capture, gDNA or decay only where
exactly the same transcripts lie, and near each other. Elsewhere the isoforms' amounts explain it (the owner,
2026-12-26). In a public *Arabidopsis* library RNA that begins inside a gene's last exon left no splice, was compared with
the junctions before it, and the genes together lost 12,796 fragments to gDNA.

**one-gene-never-decides.** Before evidence is summed over genes, ask what one gene can add, and let the model bound it. One
unevenness for all pairs of junctions let one misread gene of a million fragments outweigh 2,500 other pairs: 4 of 16 panels that
cover every gene were read as uncaptured, and a panel of ten genes as captured by one of them. A share of misread genes
alone does not repair it. Among many genes that the annotation describes badly some agree with false readings by chance, so
RNA that was left alone must be allowed to differ too, as often one way as the other. And look at the scales: a largest value
is one gene's as well. The prior of a slope was as wide as the longest distance between two junctions of the annotation, and
one fragment there was worth 169 nats (2026-12-27).

**one-pair-never-decides.** Add and leave out single read pairs in small and in sparse libraries, and ask how far the
counts move at genes that hold none of them. In a simulated library one pair inside an exon whose ends were full made
that exon evidence, which took the chance of capture from 0.07 to 0.76 and moved 10,836 fragments at genes that it did
not touch.

**a-prior-that-finds-counts-in-the-comparison.** What restrains a nuisance number while it is fitted belongs into every
likelihood that is then compared. A slope was found with one pair counted besides and compared without it, and a library of
3' tags got 23 nats for capture. For the same reason sum two hypotheses over the same nodes: apart, a narrow peak that one
sum missed was worth 13 nats.

**average-on-the-scale-of-the-evidence.** Choose the scale on which likely laws are averaged by trying the regions that
hold nothing and the one that holds far too much. On the logarithm of a rate the laws with next to no gDNA decided, on
the rate itself one region with 100,000 fragments of RNA did, and on its square root neither.

**what-keeps-two-hypotheses-apart-belongs-to-one.** A density that vanishes where two hypotheses expect the same must not
stand on both, for there it cancels. RNA's share of an enrichment had such a density, `2β`, so that RNA captured at next to
no share is not called captured. RNA that was left alone then got a share as well, for its genes of another kind, and with
it the same density. A simulated library of 20 million pairs without gDNA was read as captured at a chance of 0.75. Every
test of a fixed size had passed its bound. Look at how evidence runs with the size of the data: against a false hypothesis
it has to grow, and here it shrank (2026-12-27).

**a-slope-holds-where-it-was-measured.** Do not carry a fitted response over to contrasts that its data did not hold. How
far RNA follows gDNA's capture readings is seen at neighbouring junctions, most of them captured alike, where readings
differ by their errors and RNA rightly ignores much of it. As one power for every contrast it undid the capture of whole
genes: 230,000 fragments of nascent RNA became annotated RNA on the main benchmark's captured libraries.

**no-weight-where-the-hypotheses-expect-the-same.** Work out for every piece of evidence what each hypothesis expects of it, and give it no weight where they expect the same. RNA was tested for whether it follows gDNA's capture readings. On a panel that tiles its genes all places are captured, their readings differ by a few per cent of error, and RNA does not follow errors: so it was counted as evidence for "not captured", the more the deeper the library. The cure was no limit but the hypothesis that had been left out,
that captured places differ by errors alone. It showed only when one such library's pairs were looked at one by one
(2026-12-27).

**the-test-that-falls-with-the-code.** Before a test is deleted together with the code it held, state the failure it stood
for, and show that the simpler code does not have it. The slope of coverage was read without the genes that the annotation
describes badly. A simpler form took all genes, agreed with the old one on 662 saved libraries, and the old test went as
obsolete. Among drawn uncaptured libraries with such genes 66 of 252 then looked captured. A reader found it, not the suite
(2026-12-27).

**ask-what-only-the-cause-can-do.** Look for a place where the cause and nothing else can act before weighing several
signs that each have other causes. Raised boundaries of the exons were to show capture. RNA past the annotated ends
raises the genes' outer edges in every public yeast and *E. coli* library, and RNA that keeps its introns the others in
human total RNA. So both kinds were asked for at once, each against the space between the genes. That rule passed every
test on panels that we had drawn with probes on all exons. Real panels leave the outer ends alone, so the weaker sign
decided and captured libraries were missed. A probe pulls whole fragments, so what it catches crosses both ends of its
exon, and beyond them lies nothing that touched it. One comparison, at each exon with its own surroundings, did what two
kinds and a control had not (the owner's remark, 2026-12-28).

**never-confirm-a-reading-by-its-own-data.** Do not confirm a reading by the data it was taken from. Without
strands gDNA's capture readings are estimates made from the unspliced RNA of the exons, and the spliced RNA of the same
exons follows them. Taking that for evidence in full looked harmless in every simulated set. Two of 67 runs on real
public libraries that nobody captured were then read as captured. What such data show for a reading counts as far as the reading was measured without them. What they show against it counts in full, for nothing in how the reading was made explains that (2026-12-27).

**doubt-is-no-smaller-measurement.** Put a doubt about a measurement into the weight of the evidence, never into the
measurement. gDNA's capture readings were raised to a power below 1 where the strands were weak, and stayed so after RNA
had shown the capture for certain. A captured library that keeps three quarters of its strands was corrected with the
fourth root of its enrichments. No drawn library showed it. Real captured reads with their strand labels exchanged in a
part of the pairs did (2026-12-27).

**state-how-many-rows-a-sum-has.** Print the number of rows beside every sum, and compare two forms on their common rows
alone. Three of ten libraries had crashed under one form, and its error over "the stratum" was two thirds of the
other's. That was reported as a gain before the ratio looked too good (2026-12-27).

**a-scorer-stops-at-what-it-cannot-class.** Let a scorer stop at a library whose kind it does not know. One left ten
simulated uncaptured libraries out because it could not class them, and eight of them were the ones that had been taken
for captured. So "none of the uncaptured" was written down, and was not true.

**follow-the-fragments-with-several-places.** Run every change to what gDNA is expected where on uncaptured RNA that is
rich in fragments with several places. A few places read at 10,000 times the background moved nothing in captured
libraries. In uncaptured K562 RNA they drew such fragments from all over the genome, and 722,946 fragments sat at the
wrong gene where 118,756 had.

**a-truth-the-tool-made-prefers-its-maker.** Where the tool's own run stands in for the truth, ask first what doing
nothing scores. The graded captured libraries were read against their RNA alone, quantified without a correction, and so
every right correction of that RNA counted as an error. Score against molecules, or against the same RNA sequenced
otherwise.

**false-capture-appears-without-gdna.** Run every change to a capture rule on uncaptured libraries without gDNA: at
several depths, with RNA of the other strand, with strands kept in part, on an aligner's reads. Where there is next to
no background, a few misassigned fragments stand a million-fold above it and look like capture. A rule that had passed
every other set made 1.7 million fragments more gene error than the release before it over 38 simulated ones with
strands.

**uninformative-is-not-evidence-against.** Where most objects are uninformative, sort them into groups that are alike,
and take the uninformative objects of a group to be like its informative ones. Much RNA masks an exon's gDNA. Counted as
evidence against capture, highly expressed exons outweighed a true capture, and left out, they let weak evidence for
capture on 2 % of the RNA decide for the library.

**evidence-that-can-go-only-one-way.** Do not count evidence that can go only one way. The strands of an exon that genes
of both strands reach can never show gDNA, so they could count against capture and never for it, and no capture was read
on 15 of 18 panels of such genes. Where evidence for a hypothesis is impossible, its absence is not evidence against it.

**count-panels-not-libraries.** Libraries that share a panel share its genes and their errors, so give a difference the
error of its sum over panels. One gene that held half of a 20-gene panel's RNA made seventeen libraries agree that a
reading was worse.

## Structure, indexes and plumbing

**one-reference-hides-refid-bugs.** Build test indexes with at least two genomic references; one reference hides a
reference-id mismatch, and RNA-only spike-ins do nothing for the gDNA path.

**annotated-is-not-genomic.** Take a classification as an input and write the filter that defines a population,
raising when either is mis-stated: "has an annotation" is not "is genomic", and a file's rows are no definition.

**nrna-does-not-mean-synthetic.** Filter real transcripts with `~is_synthetic` alone: `is_single_exon` (once
`is_nrna`) means single-exon, not manufactured.

**an-sj-is-not-a-gap.** Pass a junction's cut-intron coordinates through and deposit at them; a junction is not a gap
between deposited slices, and a region's boundary can lie kilobases from an unannotated junction.

**splicing-makes-the-graph-cyclic.** Treat the region↔junction graph as cyclic and never break a cycle by dropping a
junction boundary, which re-isolates the exon it exists for.

**credit-exactly-one-sj.** Credit a fragment crossing K junctions to one, the first transcribed (all K shifts the
sense fraction and fakes overdispersion; `1/K` is biased), and key junctions on `(src, kind, dst, strand)`.

**a-transcript-predicate-must-not-silently-drop-a-molecule.** Check genomic compatibility before a transcript-level
predicate judges a fragment, and close the ledger (`n_fragments == deposited + Σ accounted drops`): a rejected
population is never random.

**each-check-alone-passes-an-impossible-pair.** Conditions that are each necessary do not add up to one molecule. The
length less the junction was in range, a transcript held the junction, and it overlapped both mates, so a mate wholly
inside the junction that its partner skips passed as certain RNA. Derive what one molecule implies of both mates
together, and test that.

**an-object-class-does-not-see-a-terminus.** Read a hop type as `object class × {sj, term, sj+term}` from
`RegionStatics.boundary_flags`; a terminus and a splice site carry opposite currencies.

**two-masks-one-name.** Give each predicate its own name and each quantity one described home; two predicates under
one name, or two docstrings of one quantity, diverge silently.

**a-check-and-its-remedy-are-one-rule.** Where one command refuses what another repairs, let the first call the function
by which the second decides what to change. Two tests of one question agree only on the cases they were written for: the
index looked for ribosomal genes at four short stretches and `rigel rrna` along the whole unit, so a copy cut off before a
stretch passed the index without its gene.

**a-hash-that-misses-its-artifact.** Make a cache key cover what it caches: compute hashes on demand, check nothing
excluded from a key reaches the blob, and make an overridable input's derived value a `@property`, not a field.

**a-list-by-hand-forgets-the-next-input.** Take what an output must not replace from the run's own record, and never
from a list that somebody wrote. Two such lists let the output destroy the input in 15 of 37 pairs of the two, a genome
among them.

**integer-channels-reproduce.** Keep counts integral. Apply floating-point deposits in input order across workers, or
sum them exactly. A tiny rounding change can switch which isoform survives inference. Sort deferred records by content
before handoff.

**worktrees-run-the-wrong-code.** Import a prototype build first in every process, shards included (a `sitecustomize.py`
on `PYTHONPATH` reaches them): the editable install beats `PYTHONPATH`. Retire a harness built on the shipped class the
day that class gains what it prototyped, or it delivers the mechanism twice. A folder on `PYTHONPATH` that is not there
is passed over without a word: check `rigel.__file__` before believing an A/B pair or a planted fault.

**a-locus-number-belongs-to-its-run.** Compare two runs locus by locus through their transcripts, never by `locus_id`:
loci are numbered anew by every build and for every library, and a join on the number pairs different genes.

**a-rebuild-can-silently-no-op.** `touch` the sources before a rebuild and check the artifact, not the exit code
(`pip install -e` keys on mtime); restore a perturbation from a copy, since `git checkout` deletes uncommitted work.

## Domain facts that read like defects

**specificity-and-sense-are-complements.** Compare a simulator's `strand_specificity` with
`StrandModel.strand_specificity`, never a fitted sense fraction: on an R1-antisense protocol a κ near 0 is correct.

**strand-measures-the-tilt.** Strand measures the RNA tilt `d`, not the gDNA fraction: in `p = ½ + (κ−½)·d` it
cancels, and reaches strand only through `f_g ≤ 1 − |d|`.

**equal-lengths-carry-no-composition.** At equal component mean lengths the length channel carries no composition
information at any depth, which is why the ladder equalises them: the EM must exercise calibration.

**configured-lengths-are-not-realised.** Gate a length axis, and key an operating point, on the realised truth and
print it, never the config: each pool's lengths are reweighted by its template's opportunity, and capture moves gDNA.

**capture-selects-for-length.** Score against post-capture truth, for lengths as for abundances; the pre-capture
parameters describe a library that was never sequenced.

**capture-is-1000x-on-exons.** Read capture from gDNA, whose uniform baseline shows the probe pattern that RNA's
expression masks; capture also erases the intron signal, so nascent RNA and gDNA are hard to distinguish under it.

**capture-inverts-the-counted-side.** Never fix which side of a transport is the well-counted one; capture inverts it.

**on-target-by-start-is-geometry.** Define on-target by overlap with a probe, not the start's territory: an
intronic-start fragment must be long enough to reach the probe, so it reads longer under any capture model.

**eff-lengths-do-not-cancel-at-an-end.** Near a transcript end an RNA fragment must fit in what remains and gDNA need
not, so effective lengths do not cancel there.

**mature-rna-never-crosses-a-boundary.** RNA spliced at an intron never crosses that intron's exon↔intron boundaries
contiguously, while it crosses exon↔exon ones, and one position can be a donor for one transcript and plain exon for
another.

**copies-are-not-capture.** A gDNA level is copies times capture. Read each reference sequence against its own copy
number: a cell holds thousands of mitochondrial genomes, and read against the nuclear background their genes made an
uncaptured K562 library look captured, at a weight of 0.48. No simulated library held such a genome, so only a real one
could show it.

**a-count-is-not-a-rate.** Never read a library-level fact from an absolute number of objects. A rule that called capture
on six raised gene edges was right on every small panel and wrong on every real genome, whose 63,408 edges always hold
hundreds of raised ones. Compare a share with a control share from the same library, and try the rule on a real
uncaptured library and on an aligner's output before believing a simulator's.

**a-genome-we-drew-ends-where-its-annotation-ends.** A simulator transcribes what the annotation holds, so in every
genome drawn from one RNA stops at the annotated ends. A rule that took what lies across them for gDNA was best on 240
simulated bacterial genomes. Real annotations of yeast and of bacteria hold coding sequences alone, and every expressed
gene has RNA past them: the rule called nearly all of the RNA of two public *E. coli* libraries gDNA. Before a rule
takes for gDNA what an annotation does not hold, run it on real reads of the kind of genome it is for.

**fragments-of-one-molecule-are-one-witness.** Do not add up evidence over fragments that one molecule left. Where cDNA
is amplified before it is cut, one unspliced molecule leaves dozens of fragments that cross both ends of an exon
together. A rule that added them up over all exons was right on 120 public libraries of bulk RNA and called 13 of 14
amplified ones captured, at the cost of a third of a single cell's RNA. Try every library-level rule on amplified RNA,
and look for what one molecule must do besides: here it fills the introns too.

**deciding-each-loses-weak-evidence.** Where many objects each show a little, add up what they show and decide none. A
captured library of archived lung tissue holds a fragment or two of gDNA on an exon. Asked one by one, 91 of 9,079 exons
stood out, as many as in an uncaptured library, and a capture of 3,000-fold was missed. Deep simulated panels never
showed it.

**an-even-panel-favours-sharing.** The ladder's probes tile every exon, so any rule that takes one exon as evidence for
another looks good on it, sharing across a gene included. Judge a capture rule on designs that break the assumption as
well: one probe a gene, probes placed anywhere, whole exons drawn at random (`scripts/sim/design_scattered_probes.py`).

**a-count-without-evidence-is-the-prior.** Under 15,000 fragments of RNA the solve assigns 0.1 gDNA fragments to an
exon, to a log error of 0.8, whether the exon holds none or a dozen. Read as evidence, that count was against capture
by 3 to 6 nats, and the most highly expressed captured exons of small panels read `1`. Before an assigned count is used
as evidence, work out what it would be if the opposite were true. Where it would be the same, it carries no information.

**a-rate-that-scatters-scatters-everywhere.** Where a rate is known to differ from place to place, carry that scatter
into every law that uses the rate. The strands' scatter at first widened only the error of the assigned gDNA counts, and
was left out where the capture reader evaluates an exon's own strands. On one exon of 211,857 fragments a share of
0.0098 lay on the wrong strand, half of the exon's 1,095 fragments of gDNA among them, where the library's rate for RNA
alone is 0.0109. So the exon seemed to hold no gDNA at all. That was evidence of 14 nats against a capture that its
neighbours showed, and 200,000 of its fragments went to the gene beside it.

**an-error-must-not-rest-on-the-split-it-describes.** Do not compute the error of an assigned split from the split
itself. Where a highly expressed exon's own share of fragments on the wrong strand lay near one half, all of its RNA was
assigned to gDNA. An error computed from the fragments still assigned to RNA was zero there, just where the assignment
was most wrong. Computed from every fragment that could be RNA, it brought gene error over 34 weakly stranded captured
libraries from 3,593,500 fragments to 2,828,474. And an error that could not be measured is not zero: while the scatter
of such libraries was taken to be 0, the same sum was 4,766,796.

**a-posterior-mean-is-weighed-already.** Do not shrink an estimate a second time by its own stated error. An assigned
count is the mean of a posterior, and the solve's uncertainty is already in it. Weighted by that uncertainty once more,
where it is evidence on whether an exon is captured, it cost 367,443 fragments of gene error over 58 libraries.

**a-nearer-reading-is-not-a-better-count.** Replay one step against the truth to choose between laws, and judge them by
whole runs. A law that gave the unprobed exons between probed ones better chances of being uncaptured cost 22,723
fragments of gene error over the same 58 libraries. And measure twice how near a reading is, with each exon weighted by
its RNA and with every exon alike: a rule can bring the highly expressed exons nearer and take the ordinary ones farther
off.

**a-difference-takes-both-terms-from-one-build.** A spiked mix minus its RNA-only control is a small difference of two
large totals, and two builds differ by more than it does. Subtracting another build's control turned a loss of 1,432 DNA
pairs of 118,645 into a gain of 2,287.

**nearly-none-is-not-none.** Test the case of none at all beside the case of next to none. The simulated libraries of
gDNA alone held ten RNA fragments in ten million, and the five spliced pairs among them were enough for the capture
reading. Without those five, 3,869,095 fragments of gDNA were called RNA, by a build that had passed every other test.
And check how few can decide. In the next library five stray fragments turned the same reading off, against ten million
that showed it.

## Process

**no-magic-numbers.** Stop and discuss before adding any constant, heuristic or tunable; derive every divisor from the
deposit rule and unit-test it against brute-force enumeration.

**one-number-one-role.** Give every quantity a number of its own, and do not borrow one that is at hand. The greatest
length of a fragment stood in for how many unknown bases make a gap in an assembly, ten times too many. In a simulated
library without strands, on human chromosomes whose repeats are masked, gDNA then came out 164,870 fragments too low,
and with the assemblies' own mark it is 22,069 too high.

**real-data-is-a-test-input.** Use real data as a test input, never a design input: any library is one point
of the spectrum, so sweep the plausible space, report the worst case, and never assume RNA is longer than gDNA. But
settle nothing on simulations alone (the owner, 2026-12-26). Hold a rule against real libraries of several kinds before
it lands, captured and not, of large genomes and of compact ones.

**a-typed-number-outlives-its-build.** Measure every number typed into a document again on the build that ships, or
state which build it is from. The changelog stated that a library of RNA alone now has 93 fragments assigned to gDNA.
The build at hand assigned 13,147, and the search for the reason found that strands with too little information trained
the exons' law.

**read-the-whole-failure-list.** Derive the failure set, never eyeball the tail:
`pytest -q 2>&1 | grep '^FAILED' | sed 's/::.*//' | sort | uniq -c`.

**running-an-arm-is-a-fresh-process.** Never edit `src/` while an arm runs; shard a sweep by condition, never by arm,
since the instruments write their caches; pass shell lists as zsh arrays; and wait on a log marker, not a `pgrep`.

**a-change-here-turns-a-switch-there.** Run every test set after every change, wherever it was made, and again on all
changes put together, for one can bring a library to a switch that lies in another place. A corrected mask of unknown
bases lowered a background by two parts in 100,000, a reading that nobody had touched turned over, and the gene error of
a simulated panel went from 8,400 to 15,763 fragments.

**an-empty-name-deletes-everything.** Let a script refuse an empty argument before it removes anything. A build script
that was called without a name removed the folder of all sources, because the path that it clears ends in the name.
