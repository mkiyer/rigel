# EQUATIONS — the derivations the code depends on

Each section names the module and function that computes its result; where this text and the code disagree, the
code wins, and a gate in `tests/` holds each formula against brute force. Measurements, rulings, open problems,
lessons and history live elsewhere: a number here is a property of the formula. Section numbers are anchors cited
from tests and the other docs, so a deleted section leaves a gap.

---

## 1. The deposit rule

`native/calibration/accumulator.cpp` (the deposits), `calibration/splice_graph.py` (reach, the partition),
`calibration/effective_length.py` (the opportunities). The executable specification,
`tests/native/_accumulator_reference.py`, wins over this text.

**Notation.** A fragment is an interval `[s, s+w)` of molecule length `w`. A reference is cut into **regions** at every
exon endpoint of every non-synthetic transcript; the 0-bp cuts between adjacent regions are **boundaries**. `ℓ` is a
region length.

**1.1 Fragment length** `L` = genomic span minus the introns it spans. A mate gap counts toward `L`; an intron does
not. Whatever counts toward `L` must also count as coverage for crossing.

**1.2 Crossing count.** `[s, s+w)` crosses the inter-base point `p` iff `s ∈ [p−w+1, p−1]`: exactly `w − 1` starts. So
`E[count at p] = ρ · (mean_FL − 1)` for any length law, independent of both flanking regions.

**1.3 Contained opportunity** (`contained_eff_length`). A length-`w` fragment fits in a region at `(ℓ − w + 1)₊` starts:

    E_f[(ℓ − w + 1)₊] = (ℓ+1)·F(ℓ) − S(ℓ),     F the CDF,  S(ℓ) = Σ_{w≤ℓ} w·f(w)

and `ℓ + 1 − mean_FL` beyond the support. The `+1` counts start positions: without it a region one fragment long has
divisor 0.

**1.4 Lying wholly between genes** (`gdna_opportunity.intergenic_probability`). Of the starts a length-`w` fragment has
in the genome, those from which it lies in one intergenic region, of lengths `ℓ_n`, are the part

    π(w) = Σ_n (ℓ_n − w + 1)₊ / Σ_refs (L_ref − w + 1)₊

**1.5 General crossing divisor** (`crossing_eff_length`). With `R_lo`, `R_hi` the molecule's own remaining template
either side, a crossing placement with `x` bases left needs `1 ≤ x ≤ w−1`, `x ≤ R_lo`, `w − x ≤ R_hi`:

    E_J = E_f[ min(w−1, R_lo, R_hi, R_lo + R_hi − w + 1)₊ ]

With the reaches ordered `a ≤ b`, the min is `w−1` to `w = a+1`, `a` to `b+1`, `a+b+1−w` to `a+b+1`, then 0: three
sums off §1.3's cumulative sums. At `UNBOUNDED_REACH` both sides it is `mean − 1` exactly.

**1.6 Reach.** At `p` inside exon `e`: `reach_lo = exonic_bases_before(e) + (p − e.start)`,
`reach_hi = total_exonic − reach_lo`, maximised over transcripts per side and per strand. gDNA's is unbounded; RNA's
stops at the transcript's ends. A reach of 0 is meaningful.

**1.7 Partition.** `region bounds = unique({exon.start, exon.end of non-synthetic transcripts} ∪ {0, ref_length})`,
no merging. Boundaries run `src < dst`, so genomic order is a topological order.

**1.8 The offer** (`AccumulatorSet::offer`). A fragment arrives with one PLACEMENT per resolved alignment, each with
hypotheses `H_p`. One placement deposits unchanged. Otherwise the strand check and the clip exclude a placement alone
(none left: `dropped_strand_undefined` if every exclusion was the strand, else `dropped_empty`); identical placements
are one; one left deposits with all its hypotheses; several keep the union of pairs with `L_{p,h} ≤ max_length` (all,
if none survives); one survivor deposits alone, two or more are held whole as `deferred_multiple_placements`. Ledger:
`deposited + deferred_undetermined_gap + deferred_multiple_placements + dropped_* == offered`, in fragments.

**1.9 The observable genome** (`observable_contained_eff_length`, `observable_crossing_eff_length`,
`observable_cut_shares`, `gdna_opportunity.intergenic_probability`). A start counts only where its fragment
touches no base of the index's unobservable mask (`rigel.observable`): a region's contained support is §1.3 summed
over its observable pieces, and gDNA's template at a boundary ends at the nearest masked base each side — its reach
in §1.5 and §11. With nothing masked each form is its plain one, to the bit.

---

## 2. Reciprocal opportunity, and where it is model-free

`accumulator.cpp`'s `1/(w−1)` banks (`Boundary::unspliced_inv_length_sum`, `SpliceJunction::inv_length_sum`); read by
the second pass's `ρ(h)` (§10). Deposit `1/A(w)`, `A(w)` the population's own opportunity at the object; by linearity

    E[Σ 1/A] = Σ_c ρ_c · P_c(A > 0)

A fragment with `A(w) = 0` deposits nothing, so `P(A > 0)` survives, a functional of the pmf the channel claims
independence from (`TRAPS: a-cancellation-is-conditional-on-its-support`).

**2.1 At a boundary it is model-free.** `A(w) = (w−1)₊`, so `E[Σ 1/(w−1)] = Σ_c ρ_c` whenever every fragment is at least
2 bp, across any mixture of length laws. The sj bank takes the same deposit.

**2.2 At a region it is a shape, not a total.** With `A(w) = (ℓ − w + 1)₊`, `E[Σ 1/A] = ρ · P(w ≤ ℓ)`, per component,
and 0 below `ℓ < frag_min`. No bank deposits it.

**2.4 Superadditivity.** `Σ E(children) < E(whole)` for contained effective lengths under any split, so densities,
effective lengths and variances do not pool across two partitions; only counts pool additively.

---

## 3. The two-component deconvolution

The per-slot solve and the transfer messages: `calibration/region_geometry.py`, `native/transfer_kernel.h`,
`native/transfer_rows.h`, `calibration/messages/transfer.py`.

**3.2 Density is the frame-invariant currency; a fraction is not.** `ρ_c = C_c/E_c` agrees across the contained,
crossing and spliced frames, while the log-odds shifts by `log(E_g^dst/E_g^src) − log(E_r^dst/E_r^src)`. Capture
cancels from that ratio only when it is one common multiplier on both components at each object.

**Observed strand evidence** (`OwnRows::strand_profile`). At expectations `a = ρE_g` and `r` the strand columns have
means `a/2 + q r` and `a/2 + (1−q) r`; conditional on their total the `+` column is `Binomial(M, p)`:

    f = a/(a+r),     p = f/2 + (1−f) q,     log L(f) = u log p + v log(1−p) + const

`q = κ` on a `+`-strand slot, `1 − κ` on a `−`; constant at `q = ½`; no row without a strand model. It is the
likelihood of an expected fraction: an inferred fraction times `M` is no observed Poisson DNA count
(issue #1). Gate: `tests/calibration/test_observed_strand_claims.py`.

**Row arithmetic** (`transfer_rows.h`). A level row is a log-likelihood over `u = log(ρ/ρ_ref)` on a fixed lattice.

- *Coordinates.* A new reference `ρ_ref·e^d` translates every knot by `−d`; resampling at the old numbers would read
  other densities. The RNA lanes' `ρ_ref` (`TransferPolicy.library`) is the unspliced RNA density over single-strand
  exons; where 0 it is the ratio of summed positive count/exposure pairs — `(n, E_r)` per RNA-admitting slot,
  `(C, C/R)` per certified flux — a unit, not an estimate (`tests/calibration/test_message_coordinates.py`).
- *The blur* (`blur_row_at_step`): a discrete Gaussian of variance `v` at spacing `d`, radius `max(⌈4√v/d⌉, 1)`,
  `B_j = log Σ_t w_t exp(ℓ_{j+t})`; below the normal float range, the window-local log-sum-exp
  `m_j + log Σ_t exp(ℓ_{j+t} + log w_t − m_j)` (`m_j` the window's maximum), so tails keep relative likelihood.
- *A known source's footprint* (`flux_level`). A flux `C` at route rate `R` has exposure `A = C/R` and
  `ℓ(u) = C log(ρ_ref A e^u) − ρ_ref A e^u`; it is evaluated on `h` extra cells each side at the original spacing,
  blurred and cut back, so no output cell reads an edge-padded value (`tests/calibration/test_flux_footprint.py`).

**3.2b Component opportunities in a face map** (`face_map_lambda`). A boundary with unspliced count `U`, count fraction
`f`, opportunities `E_g,b`, `E_r,b`, and certified RNA rate `s` on flank `x`:

    g = U f/E_g,b,     u = U(1−f)/E_r,b,     λ_x(f) = log(g E_g,x) − log((u + s) E_r,x)

The rate is the route sum `Σ_J J/A_J`, plus `S/E_r,b` for a contiguous spliced crossing. The forward face pushes the
boundary's profile through this monotone map; the reverse (`splice_out_row`) reads the exon's profile at `λ_x(f)`,
marginalising `s` over its counting width. Profiles, so no Jacobian. With no RNA added it is §3.2's shift. That the
two supplied laws share a capture frame is not established here. Gates: `test_splice_out_opportunities.py`,
`test_transfer_faces.py`; the route rate's width is issue #45.

**3.3 Conservation with unequal effective lengths is `Σ_c ρ_c E_c = M`**, not `Σ_c ρ_c = M/E` (the message densities
`ρ = f·M/E`).

**3.4 The counting term** (`count_logvar`). `Var(log ρ_c) = 1/(f_c n) = Var(log f_c) + 1/n`, so the count must be an
integer count, not a fractional mass. Shipped: `trigamma(n + ½)`, the Jeffreys posterior's exact `Var(log ρ)` —
`≈ 1/n` from `n ≈ 10`, `π²/2` at `n = 0`.

**3.5 A composition crosses only where the population is shared; a gDNA level crosses unscaled** (`splice_faces`,
`terminus_rules`, `gdna_faces`). Rescaling a source by `r = ρ_tot(dst)/ρ_tot(src)` gives `ρ_c^msg(dst) = φ_c(src) ·
ρ_tot(dst)`, exact iff `φ_c(src) = φ_c(dst)`: a gDNA-only source delivers the destination's own total (`TRAPS:
a-message-from-the-destinations-belief`). So a message makes two claims — a composition scaled by `r` under §3.5b's
licence, and a level carried unscaled over `log ρ`, since gDNA is uniform before capture. A node's level is its own
composition profile read through its total. At a gene's outer edge no annotated RNA crosses, so the part of the
boundary's count that is still a lock (§7.3) is gDNA, and its level is that count's Poisson profile at its opportunity.
Capture only raises a density, so every hop of the gDNA lane carries the level's lower side alone, the profile below its
peak and flat above. It assumes that the recipient's gDNA is at least as dense as the sender's (issue #41).

**3.5b The licence** (`face_is_licensed`, `outside_flank`, `boundary_shares_strand`). A composition crosses a step iff
the source supplied both components and both objects measure the same RNA population. A boundary counts what spans it,
so `T(BOUNDARY) = T(left) ∩ T(right)`: `= T(right)` unless a transcript begins there, `= T(left)` unless one ends there.
In genomic terms, never TSS/TES:

    RIGHT flank gains RNA  ⟺  a transcript's genomic LOW  end is there  ⟺  TSS₊ or TES₋
    LEFT  flank gains RNA  ⟺  a transcript's genomic HIGH end is there  ⟺  TES₊ or TSS₋

Termini only: at a donor/acceptor the flux is measured (`sj_count`) and the splice maps route it.

**3.5e The operators, in `{gDNA, RNA+, RNA−}`.** SPLICE OUT (exon → `exon|intron` boundary): rescale the exon by the ratio
of totals with the sj flux in the boundary's total (§3.6c), subtract the sj density at the exon's scale, unscale — exon
`{10, 90, 0}`, boundary `{2, 1, 0}`, `SJ+ = 17`: ×5, `SJ+ = 85`, `{10, 5, 0}`, `{2, 1, 0}`. SPLICE IN (`intron|exon`
boundary → exon): the inverse, the boundary's densities including the spliced-in flux. THE TERMINUS: where a transcript
begins inside the step the rescale is unlicensed and only the level propagates (`gdna_faces`); a terminus at a junction is
still a terminus.

**3.5g A total is not `mass / effective_length`.** `E` depends on a length law the two components do not share, so
`mass/E` is a function of the composition being solved for. Face arithmetic runs on counts and each component's own
opportunity (§3.2b), and a face's total adds its flank's flux (§3.6c;
`TRAPS: a-face-total-is-not-a-total-without-its-flux`).

**3.5h What a hop costs.** The assumption that a neighbour's values apply at the recipient has an error that does not
shrink with depth, so every hop pays for it.

*A level* (`step_price`). Two densities can be compared, and their pair measures the price:

    Var_obs(log r) = premise + counting   ⇒   premise = max(0, (log r)² − (1/n_s + 1/n_x))

`r` the ratio of the two densities; the hop's variance is `count_logvar(n_s) + count_logvar(n_x) + premise`. Floored
at 0 (a pair within Poisson shows no heterogeneity), charged per hop on the pair's own evidence, never pooled.

*A composition* (`Premise`). A recipient's own evidence of its composition can be one read, and a price fitted to one read
is as wide as that read's error: it voids any message the read disagrees with, however strong. So the premise is a law
over how far apart the two sides lie, and it is integrated, not fitted. At even odds they are one. Otherwise they differ
by a normal displacement whose scale `s` may be any from one lattice step to the lattice's span, every octave alike. On
`n = K − 1` steps a displacement of `m` steps to one side has the chance

    ½·(Φ(m) − Φ(m/n)) / (m·ln n),        and of none:  ½ + ½·φ(0)·(1 − 1/n) / ln n

and the message is the sent row's probabilities convolved with it. Its peak stays where it was and nothing is ruled out:
a share half the lattice away costs about 7 nats at `K = 101`. Strong evidence at the recipient outweighs a message it
contradicts, and weak evidence does not.

A recipient without a claim of its own takes the row as sent: one in a library whose strand channel is dead, one that
admits both strands, and one that holds no read, unless it is an intron with an informative abundance row (§7.1).
Everywhere else the law applies: in full where the recipient's own count is evidence of its composition, and for the part
`i` of §7.5 where only its strands are. For the rest the row stands as sent. Pricing the row at every recipient was
refused: it left unstranded exons without the one message they get.

Even odds is a choice. Summed over 24 simulated libraries, the change in `Σ|assigned gDNA − true gDNA|` against no price
at all, in fragments, for a chance that the two sides are one of

| | 0.9 | ½ | 0.25 | 0.1 |
|---|---:|---:|---:|---:|
| stranded, captured | −47,073 | −54,381 | −53,141 | −51,232 |
| stranded, uncaptured | −13,109 | −14,653 | −12,942 | −11,163 |
| unstranded, uncaptured | −197 | +342 | +636 | +1,091 |
| unstranded, captured (deferred) | +1,591 | +5,772 | +7,837 | +9,136 |

The transcripts do not separate 0.9 from ½ either. Stranded and captured, 0.9 takes 16,361 fragments of transcript error
off at 0.1 % gDNA and 11,145 at 1 %, and adds 18,706 at 5 % (20,587 on STAR's alignments). It changes no other in-scope
library by more than 3,664. So the odds stay even.

Gate: `tests/calibration/test_transfer_premise.py`.

**3.6 The two faces of an `intron|exon` boundary** (`splice_faces`). The boundary holds `U` (crossed contiguously,
spliced nowhere: gDNA + unspliced RNA), `J` (jumped from here: certified RNA) and `S` (crossed contiguously, spliced
elsewhere: certified RNA). Spliced RNA cannot cross an exon↔intron boundary contiguously
(`TRAPS: mature-rna-never-crosses-a-boundary`), so with `U = C_g + C_u`:

    ρ_g = C_g/E_g,   ρ_u = C_u/E_r,   ρ_j = J/E_J
    (I)  intron face:  φ_g(BOUNDARY) = ρ_g / (ρ_g + ρ_u)          == φ_g(INTRON)
    (II) exon face:    φ_g(BOUNDARY) = ρ_g / (ρ_g + ρ_u + ρ_j)    == φ_g(EXON)

Given the intron's composition, (I) and `U = ρ_g E_g + ρ_u E_r` fix the boundary's split and (II) maps it to the
exon; the identities do not measure the intron. Under capture the intron is off-probe and nearly empty while the
boundary is counted, so transport inverts and only the share survives.

*The flux scales the map and does not cap the exon.* The map's image ends at the exon share that a boundary of pure gDNA
would give, and above it the row keeps its last value: such a boundary is evidence for at least this much gDNA, never
for at most this much. Nor is the exon's own junction flux read at a face that sent a composition. So where a true but
weak lower limit arrives, the exon's flux is not taken into account: in one simulated unstranded gene, a tenth of whose
transcripts keep the intron, an exon of 63 fragments, 5.8 of them gDNA, is assigned 12.2 of gDNA. Both ways of reading
the flux there were measured and refused, because each assigns more gDNA to RNA: enforcing the end of the image as a
cap, by 90,474 fragments over the libraries in scope, and reading the exon's flux beside every message, by 8,102 (end to
end, 10,851 more fragments of transcript error over six libraries).

**3.6c One total per flank** (`ChainView.sj_count_lo` / `_hi`, `route_rate_lo` / `_hi`). A molecule in `J` has its
body in the exon on one side — LOW at a sj's genomic-low end, HIGH at its high end:

    ρ_lo = ρ_U + Σ_{j : low end here} J_j/E_J,j         ρ_hi = ρ_U + Σ_{j : high end here} J_j/E_J,j

and a hop `(k, k+1)` reads `r = ρ_lo[k+1]/ρ_hi[k]`. One junction-inclusive total per slot errs by `J/E_J` in opposite
directions on a pair's two hops, which cancels in a compounded ratio. `FLAG_DONOR_s` marks the genomic-low end of an
`s`-strand intron on both strands (the biological acceptor on `−`), so a predicate keyed on sj strand flips silently.

---

## 3b. The conserved mass, and why one share for two components is a bias

`accumulator.cpp`'s `Boundary::unspliced_mass`; `CalibrationResult.boundary_mass_per_crossing`, read by
`priors.assemble_priors` (§11). Gates: `tests/native/test_conserved_mass.py`, `tests/calibration/test_prior_units.py`.

**The deposit.** The boundaries a fragment crosses cut it into slices; a slice of length `s` bounded by
`n_cross ∈ {1, 2}` crossed boundaries deposits `s/(w·n_cross)` at each, so a fragment deposits exactly 1 in total.

**The opportunity.** With flanks `a`, `b`, a crossing with `u ∈ [1, w−1]` bases left gives `g_a(u)/w` from its left
slice, `g_a(u) = u` for `u ≤ a`, `a/2` beyond; `Σ_{u=1}^{w−1} g_a(u) = w·min(w−1, a)/2` in both cases, so

    A_mass(w; a, b) = [min(w−1, a) + min(w−1, b)] / 2,     E[mass] = ρ_c · E_{f_c}[A_mass]

**The pooling theorem.** A component's share is `share_c = E_c[A_mass]/E_c[w−1]`; the accumulator measures only the
mixture's, `q = M/C = φ share_g + (1−φ) share_r`. Rescaling both crossing counts by `q` gives

    â_g + â_r = M_g + M_r                          the total, conserved exactly
    (â_g/â_r) / (a_g/a_r) = share_r / share_g      independent of the true mixing ratio

a purely compositional error (`TRAPS: conservation-misses-mis-attribution`), zero iff the two length laws agree. The
EM's prior reads the gDNA half, `â_g/a_g = q/share_g` per boundary (issue #28).

---

## 4. Opportunity corrections for length pools

`calibration/sj_opportunity.py`, `calibration/gdna_opportunity.py`, `calibration/fl.py`. A pool is a length-dependent
selection; `A(w)` is its opportunity and `T(w)` the population's total.

**4.1 The divisor is a probability:** `π(w) = A(w)/T(w)`, `fitted(w) = count(w)/π(w)` (`detilt_pool`, which keeps the
pool's total as its evidence weight). Never `count(w)/A(w)` (`TRAPS: divide-by-a-probability`).

**4.2 The sj pool** (`sj_opportunity`, `crossing_probability_from_index`). A transcript with exons `e_1..e_K`,
`L = Σ e_i`, has `A_j(w) = (L − w + 1)₊ − Σ_i (e_i − w + 1)₊` sj-crossing starts (a window crosses no sj iff it lies
in one exon). The library's `T(w) = Σ_t θ_t (L_t − w + 1)₊`, `A(w) = Σ_t θ_t A_j(w, t)`, `θ` molar (copies, not
fragments: `A_j` already counts starts); production takes `θ` uniform over the non-synthetic transcripts.

**4.3 gDNA's law** (`fl.build_fl_models`) is that of the fragments that lie wholly between genes, at §1.4's chance, by
the rule of §4.5, as far as §4.6 supports it. Each counts by the chance that its strand is the one of its region that
holds fewer, as the region's other fragments show it (`fl._read_share`). Let `a` of them lie on its strand and `b` on
the other one, and let every split be as likely beforehand. Then that chance is

    I_½(a + 1, b + 1) = P(Bin(a + b + 1, ½) ≥ a + 1)

with `I` the regularised incomplete beta function. It is also the chance that of as many fair coins as the region holds
fragments at least as many fall on its side as lie there: ½ for one by itself, and close to ½ where the strands hold
nearly as many. There one fragment more moves it by about `0.4/√(a + b)`.

gDNA lies on either strand at even odds, captured or not and whatever its length, and `I_½(a + 1, b + 1) + I_½(b + 1, a
+ 1) = 1`. So whatever the others are, a fragment of gDNA counts by half on average, in a region of one fragment as in
one of a million. What is read is a fair sample of `g`, and nothing is subtracted. It costs half of the gDNA there. The
RNA of a gene that the annotation lacks lies on one strand, but for the part `1 − κ` that the protocol puts on the other
(§5). In a region that holds `G` fragments of gDNA and `R` of such a gene the strands hold `G/2 + κR` and `G/2 + (1 −
κ)R` on average, and the second is the one that is read, the more surely the larger `R` is beside `√G`. In public
libraries with strands whose fragments' origin is known, RNA is 23 % of the fragments between genes and 6 % of what is
read (uncaptured, 18 % gDNA), 6 and 3 % (uncaptured, 50 %), 20 and 7 % (captured, 5 %).

This takes the fragments of a region for independent. Unmarked PCR copies are not, for they lie on one strand together.
In short gaps they make the law lean towards long fragments again: a true share of 0.50 is read as up to 0.54 at two
copies of a molecule and as up to 0.62 at four.

*Why a fragment is not judged by a count that holds itself.* Then one by itself would lie on the strand that holds more
and never be read, and of two both would be or neither. Regions of a fragment or two would count for less than their
part of `A(w)`. They are short ones, where few long fragments fit, so the law would lean towards long fragments
(`test_gdnas_law_does_not_depend_on_how_many_fragments_a_region_holds`).

The drain adds nothing to them. A fragment that fits several places lies at one of them by a draw, and its strand there
carries no information on what lies there.

**4.4 What RNA is left there costs.** It is left where genes of both strands lie in one region, and in a library without
strands, `κ = ½`. If it is the part `b` of what is read, the law read is `f = (1 − b) g + b r`. A library whose unspliced
fragments are gDNA in the part `p` has the lengths

    p g + (1 − p) r = p/(1 − b) · f + (1 − p/(1 − b)) · r

They fit `p/(1 − b)` of gDNA under `f` exactly as well as `p` under `g`. So the lengths ask for `1/(1 − b)` times the gDNA
that is there. The strands and the densities hold against it, and gDNA is over-counted where RNA makes up much of what is
read: without strands and with little gDNA (the manual's Known limitations). The same holds in part where that RNA has
other lengths than the spliced: in K562 RNA without gDNA it is 9 bases shorter, and the two tables part at a difference
that no gDNA made.

*What it replaces.* Until 2026-12-27 the RNA was taken out by where it lay. What a pool held beyond an even background was
read as its RNA share, `b_p = 1 − min(ρE_p/n_p, 1)` (`ρ` §7), and the introns' pool, the same two shapes at another share,
gave `g = (b_1 f_0 − b_0 f_1)/(b_1 − b_0)`, cut off at zero. Let the true shares be `β_p`. Then the law read is off by

    (r − g) · (b_1 β_0 − b_0 β_1)/(b_1 − b_0)

which is 0 at the true shares. Real gDNA is never even, and least of all where a probe captures it between genes: that
raises `b_0` and no `β`. With `β_0` near 0 the error is `−(r − g) β_1 b_0/(b_1 − b_0)`: away from RNA, and by a factor
without a bound. The counts' noise was multiplied by the same factor. In a public library of captured RNA with as much
captured DNA (SEQC2) 75 % of the fragments between genes were read as RNA, and 1.3 % are. The law lost its short side,
its 5 % quantile 168 bases where the DNA's is 139, and 618,233 gDNA fragments were called RNA. Now the quantile is 138.
Over nine such mixtures with 1 to 98 % DNA the error of total gDNA falls from 2,096,436 fragments to 107,591
(`test_capture_between_genes_does_not_bend_gdnas_law`,
`test_the_rna_of_a_gene_that_the_annotation_lacks_does_not_reach_gdnas_law`).

**4.5 A law from its pool's own counts** (`fl.own_count_law`). The raw count of a pool is

    c(l) ~ Poisson(N π(l) law(l)),     law(l) = m(l) e^{d(l)} / Σ_u m(u) e^{d(u)}

with `π` the chance that the pool holds a length (§4.2 for RNA's, §1.4 for gDNA's), `m` the all-fragment law
(`payload.deposited_lengths`), `d` a random walk over the lengths `m` holds, `d(l+1) − d(l) ~ N(0, q)`. At given `q` the
MAP minimises the convex

    f(d) = Σ_{l: π>0, m>0} [μ(l) − c(l) log μ(l)] + Σ_l (d(l+1) − d(l))²/2q,     μ(l) = N π(l) m(l) e^{d(l)}

(Hessian `H = diag(μ) + K/q`, `K` the path's first-difference precision; Newton with step halving), and `q` maximises
`log p(c | q) ≈ −f(d̂) + ½[log n − (n − 1) log q] − ½ log |H|`, `n` the path length. A length with `π > 0` and no count
is evidence; `π = 0` is not; an empty pool gives `law = m`. The variance is the normalised law's by the delta method,
`J = diag(law) − law lawᵀ`, `H = UᵀU`:

    Var law(l) ≈ [J H⁻¹ Jᵀ]_ll = law(l)² |U⁻ᵀ (e_l − law)|²

`d`'s level cancels (`J 1 = 0`); a one-length law reads `law(l)² [H⁻¹]_ll`. Conditional on `q`. Gate:
`tests/calibration/test_fl.py`.

**4.6 No region decides by itself** (`fl._support`). §4.5 takes every fragment for a draw of its own. Those of one
region between genes need not be. They may be of a gene that the annotation lacks, copies of one molecule, or of the few
lengths that fit there. A fragment that counts by `w` adds to the pool's log likelihood ratio of gDNA's law `g` to RNA's
`r`

    w z,     z = log g(l)/r(l) − log Σ_u π(u) g(u) / Σ_u π(u) r(u)

Leave region `i` out, and let `S_i = Σ w z` be what the others still show. §4.5 reads what counts as a count, so with
nothing to show `S_i` would scatter about 0 with the variance `Σ w z²`. The part of `S_i²` that is a signal is then `1 −
1/k_i`, `k_i = S_i²/Σ w z²`, by the rule of §14.6, and 0 where `S_i ≤ 0` or `k_i ≤ 1`. `k_i` is the number of fragments,
all alike, that would show it as clearly. The least of these parts over the regions is the support `s`, and gDNA's law
is

    normalize(m^{1−s} g^s)

`m`, the all-fragment law, where one region has all the evidence or all but one fragment of it, and `g` where many
regions show it. The same `s` limits the EM's table (§14.7). Two regions that hold a hundred fragments each support what
they agree on nearly in full. A library with one region between genes, however deep, is read with one length law for
gDNA and RNA.

RNA's law is read in the same way (`fl._rna_support`). A spliced fragment adds `log r(l)/m(l) − log Σ_u π(u) r(u) / Σ_u
π(u) m(u)` to the log likelihood ratio of RNA's law to the all-fragment law, over the spliced pool at its own chance,
and each spliced fragment is left out in turn. After one spliced fragment, or two, RNA's law is still the all-fragment
law. Where RNA's own law is that one nothing is there to show, and nothing is lost. The EM's table is limited by the
product of the two supports (§14.7). Until 2026-12-28 RNA's law was its pool's own from the first spliced fragment on.
In a drawn library of 5,500 pairs without strands the second spliced pair then moved 1,601 fragments, and it moves 19
now (`test_no_spliced_fragment_sets_rnas_law_by_itself`).

---

## 5. Strand

**5.1 The strand term** (`transfer_rows.h`'s `strand_term`, `strand_term_slope`; readable form
`tests/calibration/_psi_reference.strand_loglik`). At one cell of the `(f_g, f₊, f₋)` simplex,

    p = ½ f_g + κ f₊ + (1−κ) f₋
    log L = u₊ log p + u₋ log(1−p)

the binomial of the slot's two strand counts at the cell's own split, its coefficient left out because no cell changes
it. Against the cell whose split is the observed `q = u₊/n`, a cell of split `p` lies lower by `n·KL(q ‖ p)`
(`test_strand_likelihood_reference.py`), so the precision is each cell's own, `n/(p(1−p))`: at `κ = 0.99` an RNA-whole
slot holds its split to `±0.1/√n`, where a variance fixed at the gDNA-whole split of ½ would hold it five times
looser (`TRAPS: a-variance-fixed-at-one-composition`). `p` is held `STRAND_PROB_EDGE` inside `(0, 1)`, so a cell
at a vertex under `κ = 1` costs a finite amount a fragment. The message claims are the same conditional binomial
(§3.2). It is the term where the strands of one place's fragments are independent draws. Real places differ, and §6c
gives the term that allows for it, which is this one at a scatter of 0.

**5.2 The information it carries.** With tilt `d = f₊ − f₋`, `p = ½ + (κ−½) d`: gDNA cancels, reached only through
`f_g ≤ 1 − |d|`. At a single-strand slot `dp/df_g = ½ − κ`, so the Fisher information on `λ = logit f_g` is

    I_λ = n (2κ−1)² [f_g(1−f_g)]² / (4 p(1−p))           exactly 0 at κ = ½

**5.2b Whether a library keeps its strands is part of what is unknown of κ** (`junction_fit.one_rate`). Let `n_same` of
`N` spliced reads, each an observation of its own, lie on the R1-same side. Either the library keeps no strand, and each
of them lies there at ½, or it keeps them, at a rate that may be anything from 0 to 1, Beta(1, 1). Beforehand the one is
as likely as the other. The odds of the second are the Bayes factor

    ln BF = N ln 2 + ln B(n_same + 1, N − n_same + 1)  ≈  ½[z² − ln(2N/π)],      z = (κ̂ − ½)/√(¼/N)

and with `P = BF/(1 + BF)` and `κ̂ = (n_same + 1)/(N + 2)` the rate's posterior over both has the mean and the variance

    κ = ½ + P·(κ̂ − ½),        e² = P·[κ̂(1 − κ̂)/(N + 3) + (1 − P)·(κ̂ − ½)²]

There is no constant in it, and no step. Every reader takes this κ, over the junctions as §5.4 reads them: calibration
with its error `e` (§6c), the drain and the EM's scorer the mean, at which no fragment on the other strand is impossible
for RNA (`test_reads_that_teach_no_strand_leave_every_reader_near_one_half`). Before 0.9.0 the strands were read at `κ̂`
where `BF > 1` and not at all elsewhere, so one more read that agreed turned them on at full strength.

**5.3 gDNA's strand term is ½** — double-stranded, no sense direction.

**5.4 κ from the junctions** (`junction_fit.fit_junction_strand`). Junction `j` has `k_j` of its `n_j` reads on the
R1-same side. They are not `n_j` observations of the library's rate. The reads of one junction are alike: its own rate
lies a little off the library's, and some of them are copies of one molecule. And a few junctions are odd, like none of
the others: an aligner spliced reads of gDNA there, or the annotation has the wrong strand. Let a junction be worth `w`
reads at most, and a share `η` of the junctions be odd, their reads in any split alike:

    P_w(k | n, r) = BB(k; n, r, 1/w),          log L_w(r, η) = Σ_j log[(1 − η)·P_w(k_j | n_j, r) + η/(n_j + 1)]

`BB` is the beta-binomial of mean `r` and intra-class correlation `1/w`. Every `w` from one read to all of the library's
is as likely beforehand as another. At each the junctions may lie in three ways:

| | rate | weight beforehand |
|---|---|---|
| the library keeps its strands | any `r` from 0 to 1 | `w` |
| it keeps none | ½ | `w` |
| it keeps none, and each junction lies on either side by chance, `½[P_w(k_j) + P_w(n_j − k_j)]` | any `r` | 1 |

The weights are those on a grid even in `log w`. In the third way a junction is one read to the library, however many it
has, so it stands with `w = 1`. For each row `r` and `η` are climbed together. With `a_j` the chance that junction `j`
is not odd and `t_j = n_j/(1 + (n_j − 1)/w)` what its reads are worth,

    r = (Σ_j a_j t_j k_j/n_j + 1)/(Σ_j a_j t_j + 2),          v = r(1 − r)/(Σ_j a_j t_j + 3)

and `η` takes Newton's step on `log L_w + log(1 − η)`, which is concave in it. The second term is one junction more that
is not odd. So where the reads leave `η` open, as a table of single reads does, it is 0. A library that keeps its
strands is climbed from two rates, the mean over the junctions and the mean over the reads. In a library that is nearly
all gDNA most junctions with a read are odd, and a panel of 20 genes is found from the second alone. A single deep
reversed junction leads the second away, and the first finds the rate.

Each row then counts by its weight and its likelihood, times `√(2πv)` where `r` is free, the integral over `r`. With `s
= r` where the library keeps its strands and ½ elsewhere, the three numbers that are read are means over all rows:

    κ = E[s],        e² = E[v + (s − κ)²],        σ² = E[r(1 − r)/w + (r − s)²]

No row is chosen. So there is no margin at which a library is read in another way, and no junction decides for it.
Summed outright over fine grids of `r`, `w` and `η` instead of climbed, the three come out nearly the same
(`test_they_are_those_of_the_model_summed_outright`).

What it reads. Twenty junctions with 99 of 100 reads on one side and one with none of 2,000 give `κ = 0.989`, for `r`
is the rate of the junctions that agree. In 16 draws with replacement from the reads of a public fly library that keeps
no strands, 2,187 to 2,382 spliced ones at some 190 junctions, κ is 0.50 to 0.54 and what a fragment's strand keeps
(§7.5) 0. Its junctions scatter by 0.02 to 0.08, because reads were drawn twice, and a mixture of kinds of junctions
without a scatter of its own took that for strands (0.88 in one draw). One spliced read left out, of the most telling
ones in each of 112 libraries, moves κ by at most 0.002 where there are more than a hundred, and what the strands keep
by at most 0.01.

---

## 6. The strands of one place's fragments are alike, and the junctions measure how much

With intra-class correlation `od`, `Var(k) = n μ(1−μ)[1 + (n−1) od]`. An object's strand counts cannot measure it.
**6a.** At gDNA's mean ½, exactly, for `n ≤ 3`: `BB(n, ½, ρ) = (1 − ρ) Bin(n, ½) + (ρ/2) δ₀ + (ρ/2) δₙ`, and `δ₀`, `δₙ`
are what pure single-strand RNA reads as κ → 0. So gDNA with a fraction ρ of objects pure RNA has the likelihood of
pure gDNA at `od = ρ`: composition heterogeneity reads as overdispersion unless composition is known from elsewhere.

**6b. RNA's own, from the junctions.** At a splice junction composition is known: it is RNA. So the junctions show how
far the sense fraction of one place lies from the library's. It is the `σ` of §5.4, the mean over every worth of a
junction, and a library whose junctions show no scatter leaves only as much as their reads cannot exclude. Odd junctions
are not counted in it. Real libraries show one, simulated ones, whose strand errors fall at one rate, next to none:

| | κ | σ |
|---|---:|---:|
| K562 total RNA, 81 M pairs | 0.0008 | 0.0033 |
| SEQC2 RNA, not captured | 0.0006 | 0.0016 |
| SEQC2 RNA, captured | 0.0134 | 0.0151 |
| a mouse library of weaker strands (SRR4436085) | 0.8956 | 0.0741 |
| simulated, 5 % gDNA, aligned with STAR | 0.0099 | 0.0001 |

Gate: `tests/test_junction_fit.py::TestScatter`.

**6c. What they are worth to the solve** (`strand_balance.StrandBalance.spread`, `transfer_rows.h`'s `StrandLaw`,
`lock_departure.counts_at_worth`). One place's own rate may lie from κ for its scatter σ and for what is unknown of κ,
`e` (§5.2b). By the law of total variance

    σ_t² = e² + σ²·(1 − e²/(κ(1 − κ)))  <  κ(1 − κ)

A slot whose composition leads to expect the split `p` (§5.1) shows its own at `σ_t` from `p`, taken alike whatever the
slot holds. Were it narrower the more gDNA the slot holds, as the scatter of RNA alone is, an even split would be
evidence for gDNA by its evenness, the more the deeper the slot, at `κ = ½` too, and it would add up over thousands of
objects. So `n` of the slot's fragments show a split `p` with the variance

    p(1 − p)/n + σ_t²·(1 − 1/n)  =  p(1 − p)/n(p),        n(p) = n/(1 + (n − 1)·σ_t²/(p(1 − p)))

as `n(p)` of a place that does not scatter would. Where the slot's RNA is of one strand, each composition is held
against the split observed, `q = u₊/n`, at its own worth,

    log L(p) = −n(p)·KL(q ‖ p)

which is §5.1's binomial at `σ_t = 0`, and costs what the binomial costs. It reads a slot nearly as the beta-binomial of
mean `p` and spread `σ_t` does. Over five laws from `κ = 0.0007` to 0.9, at RNA's own split, at gDNA's and at one
between them, the posterior mean of the gDNA share lies within half of its standard deviation
(`test_it_reads_a_slot_nearly_as_the_beta_binomial_of_that_mean_and_spread_does`). That does not hold at every split.
The two differ most where κ is far smaller than `σ_t`, a few `σ_t` from it. At `κ = 0.0007`, `σ_t = 0.0037` and 222 of
50,000 fragments on the other strand the beta-binomial reads 478 ± 248 fragments of gDNA and this term 302 ± 266, 0.71
of a standard deviation fewer, and 0.72 is the most at any split between RNA's and gDNA's there. Beyond RNA's own split,
where next to no gDNA is left, it can be 1.3, this term reading the more gDNA. A deep slot cannot tell compositions
apart whose splits lie closer than about `σ_t`, and as `κ → ½` its strands are uninformative at any depth.

*Fragments on the other strand count only so far.* RNA that lay more often on the other strand than on its own would be
that of the other strand. So where the slot admits one strand, whose own rate is a Beta of mean `κ' = min(κ, 1 − κ)` on
the other column and size `z = κ(1 − κ)/σ_t² − 1`, the `b` fragments on that column count beside the `a` on its own up
to

    b ≤ a + (1 − 2κ')·z        where the mean of the place's rate, (κ'z + b)/(z + a + b), reaches ½

Without the limit the long tail of a Beta beside 0 takes a slot that lies wholly on the other strand, an unannotated
RNA's, for RNA of the strand it admits: 5,557 fragments of antisense RNA on an exon of one simulated library
(`test_a_slot_wholly_on_the_other_strand_is_not_the_rna_it_admits`). With it such a slot is left to gDNA, as before.

*Three other readers* take the counts at `n(p)` at the split that they show, `p` no nearer 0 or 1 than `κ'` is, and the
binomial from there: a slot open to both strands, whose tilt is integrated under a term concave in `τ` (§9e), the locks,
and what the locks' counts show (§7.3).

*What the forms are worth.* 12 simulated libraries with next to no gDNA, 4 million fragments each, whose transcripts
keep their strands at rates that differ by a standard deviation of 0.7 in the logit; and 8 mixtures of real captured RNA
with 30 to 100 % of real captured DNA, their genes read against the same RNA alone without a capture correction. Two
mixtures of 15 and 20 % are left out. There the chance that the library was captured, by its RNA, differs from form to
form, 0.05 to 0.99, and the genes with it:

| the strand term | false gDNA | gene error | real: misplaced gDNA | real: genes |
|---|---:|---:|---:|---:|
| the binomial at one rate, switched off where strands are weak | 526,882 | 274,117 | 1,044,587 | 434,540 |
| the binomial of the counts at the worth of the split they show | 298,768 | 225,568 | 1,046,112 | 428,941 |
| at one correlation for every composition, with the limit | 213,279 | 213,500 | 1,058,622 | 434,317 |
| the beta-binomial | 239,863 | 226,409 | 1,049,408 | 427,991 |
| the beta-binomial with the limit | 227,413 | 217,921 | 1,049,433 | 428,037 |
| **each composition at its own worth, with the limit** | **206,439** | **214,124** | **1,054,676** | **429,384** |

Every form that allows for scatter misplaces a little more of the real gDNA than the binomial does, the one built 1 %
more, and halves the false gDNA of libraries that scatter. Between it and the beta-binomial with the limit the real
mixtures favour the latter by 0.5 % of the misplaced gDNA and the simulated ones the former by 9 %. It is taken for its
closed form, without log-gammas.

One correlation is the simplest and is as good on scatter. But it takes a mixture of gDNA and RNA to scatter as far more
than its RNA does as `√(p(1 − p))` exceeds `√(κ(1 − κ))`. In a library of κ = 0.0007 and σ = 0.0037, as K562's, an exon
of RNA alone is then known to hold 2.0 ± 2.7 % of gDNA, and here 0.3 ± 0.3 %.

---

## 7. Background rate

`gdna_density.one_sided_rate`. Transcription only adds fragments, so every density `n_i/E_i` over-reads gDNA and the
clean objects are on the low side. Under pure gDNA `n_i ~ Poisson(ρE_i)`, and De Moivre's identity is exact:

    E[(λ − N)₊] = ½ E|N − λ| = λ^{⌊λ⌋+1} e^{−λ}/⌊λ⌋!  =: D(λ),        F(ρ) = Σ_i (ρE_i − n_i)₊ − Σ_i D(ρE_i) = 0

solved by bisection: `F(0) = 0`, `F(0+) < 0` once any object is counted, `F` unbounded above, one positive root. gDNA is
no more than the fragments seen, so the root is sought below the pooled rate, which stands where chance puts it above.
Contamination only lowers `(λ_i − n_i)₊`, so the bias is one-signed, high. The pooled `Σn/ΣE` is reported beside it.
A region resolves a rate only above `~1/E` (Fisher information `ρE`); `ρ ≈ 0` does not prove absence.

**7.1 The intergenic background's law, and an intron's row.** `gdna_density.background_law`; the kernel's `intron_row`.
An intergenic region admits no RNA strand, so the intergenic pool is the library's one structurally pure gDNA pool,
though unannotated transcription, a copy-number change or a probe's reach can still move a region off it. Pool and
introns are each read with a two-part law: an object is at the background, its count a draw from `NegBinom(ρE, s)`, or
it is not. The chance that it is not is fitted for the pool together with the law. For the introns it is ε, the run
setting `calibration.intron_departure_prior`, or what a library's strands measure (§7.2).

*The fit.* With `φ = 1/s` the over-dispersion and `η` the share of regions that RNA reached, the pool's likelihood is

    Π_i [ (1 − η)·NegBinom(n_i; ρE_i, 1/φ) + η/((n_i + 1)·H) ],        H = Σ_{j=0}^{max n} 1/(j + 1)

for RNA can add any count, every order of magnitude alike. `ρ`, `φ` and `η` are fitted together, `ρ` and `η` each with
half an observation more than the pool holds (Jeffreys). Two limits come from what gDNA is. Transcription only adds, so
the likeliest `ρ` is sought up to `Σn/ΣE`. And gDNA lies everywhere, so `φ ≤ 1`: a wider gamma law of its level is
likeliest to be at none.

The likelihood has several peaks. A region with many fragments is the scatter of a wide law or the RNA of a narrow one,
and seen from far above its rate a pool with little gDNA is RNA throughout. So `φ` is walked an octave at a time, from 1
to the rate's own uncertainty `1/Σn`. At each octave `(ρ, η)` is climbed twice, from where the last octave's climb ended
and from the octave of `ρ` that is likeliest at even odds of RNA, and the better end is kept. Then `φ` is searched about
its best octave. Neither start is enough alone: the first ended more than 100 log units short on 122 of 908 simulated
pools, the second 85 short on one of 762. With both, none of 420 pools and 585 saved libraries ended a hundredth short
of an exhaustive search.

*The rate is read once more, from the shortfalls.* RNA too sparse to be distinguished from scatter still raises the
likeliest rate. It raises a rate read from the regions' shortfalls less, so the law's `ρ` is the one-sided root of §7 at
the fitted `φ`, each region counted by its chance `w_i` of holding gDNA alone. Where seven regions in ten hold RNA of
the gDNA's own size, the likeliest rate is 2.0 times the gDNA's and the shortfalls' 1.7. The negative binomial's
expected shortfall takes the place of De Moivre's:

    E[(λ − X)₊] = (λ/s)·(⌊λ⌋ + s)·P(X = ⌊λ⌋)          (De Moivre's at s = ∞)

It telescopes as his does: `(λ − k)p_k = c_k − c_{k−1}` with `c_k = (λ/s)(k + s)p_k`, from `k p_k = (k − 1 + s)· (λ/(λ +
s))·p_{k−1}`. Poisson's shortfall would put a scattered pool's rate well low: at mean 97 and size 8 the shortfall is 14.1,
Poisson's 3.9.

*What it can and cannot do.* 0.8.3 held `η` at ε and searched the rate up to ten times the pooled one. Where half of 1,000
regions held RNA, up to 10,000 fragments each, it read a gDNA of 300 fragments as 230,000 to 345,000. This law reads 383,
the median of 289 such pools, and 522 at the most. In the K562 RNA library of 81 million pairs, which has no added DNA,
the intergenic regions hold 1,724,878 fragments. It takes 19,046 of them for gDNA, and 0.8.3 took 209,318. With 2.5
million pairs and 10 % DNA it expects 68,640, against 68,570 by the reads on the strand no transcript runs on.

*It may lie above `Σn/ΣE`.* Transcription only adds, but an aligner also loses: fragments of repeated sequence align
nowhere or in too many places. A region that lost them holds less than any draw of gDNA would, so `w_i` is low there too,
and `ρ` is the rate of the regions that keep theirs. Exons are seldom repeats, so it is their rate as well. On STAR's
alignments of a simulated library that is half gDNA it is 1.039 times the pooled rate, and by the fragments laid it should
be 1.040. Held to the pooled rate, that library has 59,013 more fragments of gDNA assigned to RNA
(`test_regions_an_aligner_loses_do_not_lower_the_rate`). A pool of a few regions can mislead it: where two of three hold
nothing and the third a million fragments, it reads three times the pooled rate.

It still errs toward too much gDNA where many regions hold RNA. The chance `w_i` is low for a region that holds nothing,
for nothing is also the likeliest single amount of RNA, so the shortfalls get too little weight. With half of
1,000 regions transcribed the rate reads 1.33, 1.22 and 1.14 times the gDNA's at 300, 1,000 and 3,000 gDNA fragments,
and with eight in ten 3.8, 1.9 and 1.4 times. RNA scattered thinly over nearly every region cannot be distinguished from
gDNA by counts at all, and raises the rate by 40 to 80 %.

*The row.* An intron's gDNA is one more draw at its own opportunity `E`, its rate uncertain, so
`1/size = φ + 1/(Σw_i n_i + ½)`. The draw is read through the intron's total count `C`. At gDNA share `f_g = σ(λ)` its
fragments, gDNA and RNA together, are expected at `ρE/f_g`, with the law's spread in both. Over the λ lattice, offset to a
maximum of 0:

    row(λ) = log((1 − ε)·NegBinom(C; ρE/σ(λ), size) + ε/(C + 1))

Its peak is `f_g = ρE/C`. A share far below the peak is unlikely too, because RNA in the amount that it implies would
have been seen. In the same way an intron that holds nothing is evidence that its RNA is low. A deep intron's peak can
be narrower than a cell of the lattice, so its own solve lays a node there (§9g). The row it sends is read at the
lattice's nodes, and where the background hardly scatters its peak can fall between two of them, at no measured cost.
Before 0.9.0 the row priced the gDNA part `g = C·σ(λ)` alone and charged nothing for the RNA `C − g`. On 33 in-scope
libraries the total's form lowers transcript error by 106,830 fragments (the worst library gains 9,565) and gene error
by 72,981.

*The cap.* The row's lowest point below its peak is

    Δ = log[1 + ((1 − ε)/ε)·(C + 1)·NB_max] ≈ log((1 − ε)/ε) + log((C + 1)·NB_max)

the prior odds plus an Occam factor (`NB_max ≈ 1/(√(2π)·sd)`, the law's largest mass at `C`): 5.8 nats at ε = 0.01 for
65 fragments over a background of 2.3. Without ε that intron, 28 times the background, is priced at −154 nats, which
outweighs even ss 0.99 strand evidence. At a fixed departure `d` the uncapped row's evidence against an intron of gDNA
alone grows with depth as strand evidence does, `C·(log d − 1) + μ` while `μ ≪ s`, so it outweighs the strands at every
practical depth once `d > e^{1+D(κ)}`, `D(κ) = ½·log(1/(4κ(1 − κ)))` per fragment between pure gDNA and pure
single-strand RNA: 13.7× at ss 0.99, 3× at 0.70. Capped, strand overtakes it at a fixed count in the local solve, about
10 fragments at ss 0.99 and 60 at ss 0.70 (20 and 100 for an intron at five times the background), never at ½.

Set rather than measured, ε is a robustness setting read as a prior, not a literal posterior probability: the flat
part is defined on the intron's own `0…C`, while the negative binomial's mass there is `P(G ≤ C)`, so an intron well
under its background reads as uninformative rather than as all gDNA. At a fixed setting, calibration against truth is
within 1 % of its best for every in-scope stratum from ε = 10⁻⁴ to 0.05. A row that is not flat is evidence of the
intron's own (§9c).

**7.2 The introns' departure prior, per library.** `intron_departure.fit_departure_prior`, called by
`calibrate._departure`. A single-strand intron's RNA lands on the strand opposite its annotation at `1 − κ`, its gDNA
on either strand evenly. So its antisense count `A`, given its count `C`, reads its gDNA share `f` through the solve's
own strand likelihood, `A ~ Binom(C, p(f))` with `p(f) = f/2 + (1 − f)(1 − κ)`. Under §7.1's two-part law the
intron's strands have the likelihood

    L_i(ε) = (1 − ε)·a_i + ε·b_i
    a_i = E[Binom(A_i; C_i, p(f)) | C_i, at the background]      f weighed by NegBinom(C_i; μ_i/f, s)·r(f)
    b_i = E[Binom(A_i; C_i, p(f)) | C_i, departed]               f weighed by r(f)

`r` is ψ's reference (§9). The weights are the solve's own reading of `f` before the strands are read: the intron's row
(§7.1) at `ε = 0` or `1`, and the reference. The kernel integrates each mean on the solve's mesh, as one integral over
another (`native.departure_evidence`). Both terms are conditioned on `C`, so a count far above the background, as RNA
makes it, is no evidence; at κ = ½, `a_i = b_i` and the likelihood is flat.

The prior is `Beta(2, 1/m0)`, `m0` the run setting: its mode is `m0`, and it holds one departing intron's worth of
evidence at that rate. Each term of the log posterior is the log of an affine function of ε, so the log posterior is
concave. ε̂ is the one root of its derivative, found by bisection:

    Σ_i (b_i − a_i)/L_i(ε) + 1/ε − (1/m0 − 1)/(1 − ε)

The evidence reported beside it is `Σ log L_i(ε̂) − Σ log L_i(m0)`, in nats. It is not negative, because the mode gains
at least what the prior gives up. A library whose strands carry no information returns `m0` with no evidence: a dead
channel, no single-strand intron holding a fragment, or no background.

`a_i` is the background's reading of the intron as the row makes it, so ε̂ is the weight of the row's flat part that the
strands support: how often the background misreads an intron. A departure of the intron's gDNA is one cause. A sparse
intron is the other. Where the background expects `μ < 1` fragments, more than one is an excess, and the row reads an
excess as RNA. At `μ = 0.2` a pure-gDNA intron at its background reads 51 % gDNA from one fragment and 14 % from three
(posterior means over the reference), against 50 % with no row. If those fragments are gDNA the strands show it, and the
library's ε̂ rises until the strands outweigh its rows. ε̂ carries no information on the intergenic pool, whose regions
depart at a rate of their own, fitted with its law (§7.1).

**7.3 The locks' departure, per library.** `lock_departure.fit_lock_departure`, called by `calibrate._lock`. A slot
whose annotation admits no RNA strand is locked as gDNA. gDNA lands on either genome strand evenly; a molecule
transcribed from strand `s` lands on the plus column at `q_s`, with `q₊ = κ` and `q₋ = 1 − κ`. If the slot holds `g`
gDNA fragments and `x₊`, `x₋` transcribed ones, `n = g + x₊ + x₋`, its two columns `u`, `v` have

    E[u − v] = (2κ − 1)·(x₊ − x₋),        so        g ≤ n − |E[u − v]| / |2κ − 1|

The strands identify the difference and nothing else. At a perfect protocol the bound is `2·min(u, v)`, what the two
strands can share; at κ = ½ it is `n`. Transcription on both strands in equal amounts stays inside the shared part.
The bound is not the estimate: under pure gDNA `E|u − v| ≈ √(2n/π)`, so the bare shared part reads binomial noise as
departure. So two groups, §7.2's with the lock in the background's place:

    L_j(ε) = (1 − ε)·a_j + ε·b_j
    a_j = Binom(u_j; n_j, ½)                                                the lock
    b_j = ½·Σ_s ∫₀¹ Binom(u_j; n_j, f/2 + (1 − f)·q_s) df                  departed: a share 1 − f from one strand

with `f` uniform and the strand either one. Each integral is an incomplete beta. With `[x₁, x₂] = sorted(q_s, ½)`, the
ends of `p`'s range,

    ∫₀¹ Binom(u; n, p(f)) df = [I_{x₂} − I_{x₁}](u + 1, n − u + 1) / ((n + 1)(x₂ − x₁))

evaluated in the log domain, because the difference cancels in the tails at deep counts (`numeric.beta_interval_moments`,
below).
ε̂ maximises `Σ_j log L_j(ε)` on `[0, 1]`. The sum is concave, so ε̂ is the one root of `Σ_j (b_j − a_j)/L_j(ε)` or an
end. There is no prior, because ε = 0 is the lock. Under the lock `E[b/a] = 1`, so the slope at 0 has mean zero with a
long right tail, and ε̂ is exactly 0 in most all-gDNA libraries.

A locked object is gDNA until its own strands show otherwise. The posterior `(1 − ε̂)·a/L` would move an object whose
strands carry no information (`b = a`: one fragment) to `1 − ε̂` on the library's rate alone, so the weight the lock
keeps is that posterior over its prior:

    w = min(1, a / L(ε̂)) = 1 / (1 + ε̂·(b/a − 1)₊)

`b ≤ a` gives `w = 1` at any ε̂. Elsewhere ε̂ sets how much the object's strands count for, and `1 − w` is the part of
the posterior they added to the prior, `(P(departed | u) − ε̂)/(1 − ε̂)`, floored at 0. The object's gDNA share is

    φ = w + (1 − w)·f̄,        f̄ = Σ_s b_s·f̄_s / Σ_s b_s,        f̄_s = (E[p | s] − q_s) / (½ − q_s)

the mean of a `Beta(u + 1, n − u + 1)` truncated to `p`'s range. The remainder is transcribed,
`(1 − w)·(b_s/Σb)·(1 − f̄_s)` on strand `s`, so the simplex closes. `Var(log φ)` is the spread of `log f` over the two
groups: 0 with weight `w`, and the departed posterior's `log f` otherwise, combined by the law of total variance
(`within + between`). The integral, `f̄_s` and the conditional moments of `log f` come from one quadrature in the log
domain, `numeric.beta_interval_moments`: 32 + 32 Gauss–Legendre nodes either side of the constrained Beta mode
`p* ∈ [x₁, x₂]`, out to `−55` nats below it, clustered by `t⁴` toward `f = 0` where `f_a < 0.1 f_b`. It is
deduplicated over unique `(u, n)` pairs in `lock_departure`. A one-sided lock shares a
fragment or two, give or take as much: `Var(log f) ≈ 1.6`, above the landscape's location floor.

The gDNA assigned to the lock is `φ·n`. Its belief is `(f₊, f₋, φ)` at `Var(log φ)`, which stands for both widths of
§9g's read-out. It is mostly the wider of the two, so the capture reader gives a departed lock less weight than its
strands support. A locked slot is never solved, so every reader of `f_g × count` follows it, the landscape among them,
and §7.1's law is handed the count at `φ·n`. The two parts of `φ` differ. `w·n` is still a lock, a structurally pure
gDNA count; `(1 − w)·f̄·n` is the departed reading's estimate, with a width, as any single-strand slot's gDNA is. The
sweep reads a locked slot's count as a pure count, in the edge rule's floor on the exon beside it, and no single-strand
slot floors its neighbour, so the sweep is handed `w·n` (`calibrate._lock_belief`, `_locked_at`).

*The count beside the strands.* `lock_departure.excess_is_gdna`, `lock_departure.fit_lock_by_count`, called by
`calibrate._lock_by_count`. What the strands leave of a locked slot as gDNA, `n' = φ·n`, is held against the library's
own background (§7.1). Up to its mean `μ = ρE` the slot is at it. Above, `P₀(n')` is the chance of that, by the odds of
`(1 − ε)·NB(n'; μ, s)` against `ε/(n' + 1)`, `ε` the run's departure prior. What lies above the background is gDNA, put
there by capture or by a sequence that the sample holds in more copies, or it is RNA that the annotation does not hold.
In the one reading the slot's gDNA is all that its strands can share, their own fit `L` above. In the other it is the
background's, a share `f₀ = μ/n`, beside RNA of one strand:

    b₀ = [Bin(u; n, p₊(f₀)) + Bin(u; n, p₋(f₀))]/2,        C_j = π·L_j / (π·L_j + (1 − π)·b₀_j)

π is how often an excess is gDNA in this library. The chance `c` of §7.4 that the exons are raised is what is
expected of it before a strand is read. It counts for one slot, and the slots that hold an excess for the rest,
each at the chance that it does, `h_j = 1 − P₀(n_j)`:

    π̂ = argmax  Σ_j h_j·log(π·L_j + (1 − π)·b₀_j) + c·log π + (1 − c)·log(1 − π)

which is concave. That share is all slots' together, and is known only as far as a fragment's strand tells anything, so
the slots are read at `π = i·π̂ + (1 − i)·c`, `i` of §7.5. Without strands `L = b₀` in every slot and `π = c = C_j`. Where
strands are kept a deep excess that lies on both strands alike is gDNA whatever `c` is, and one that lies on one strand is
not. With `π̂` alone a compact genome read at weak strands could gain or lose up to 200,000 of 1.8 million fragments of
RNA from one strand rate to the next, as many slots with next to no evidence each added up to a share of 0 or 1. Over 168
small captured genomes the weighing costs 1 % (gene error 128,851 and 130,331). Then

    w' = 1 − (1 − P₀)·(1 − C_j),      φ' = w' + (1 − w')·μ/n',      Var(log φ') = (1 − w')·(w'·log²(μ/n') + 1/μ + 1/s)

multiply the strands' `w` and `φ` and add to their variance (`lock_departure.both`), and the rest lies on either strand
alike. `w·n` and `φ·n` are used as above. Until 2026-12-26 weak strands were not read here at all and the count decided
alone, at `c`, and where they were better the strands decided alone. Before that every lock stood in a library without
strands, and RNA past the annotated ends of a yeast or bacterial gene forced as much gDNA onto its exon. *Refused*: one
weight for the whole library, `w = i + (1 − i)·c` (§7.5), in the place of `C_j`. Over 11 simulated captured genomes,
each read at eight strand rates from 0.55 to 0.97, gene error is 54,012 fragments with it and 51,393 so.

**7.4 Are the exons raised?** `calibrate._exons_raised`. A probe pulls down whole fragments. So the gDNA that a probe on
an exon catches reaches out of the exon on both of its sides, by as much as a fragment is long. A fragment that lies
wholly in the intron beside it cannot have touched the probe. The whole probed stretch holds more gDNA. But on the exon
itself RNA may lie, and spliced RNA does not cross its ends. So the ends are read, each against the intron beyond it.

*Which exons.* Those between two introns that hold a fragment. All transcripts that hold the exon have to agree on its
ends, for an end that only some use may lie far from the probe. Nothing is asked of a gene's outer exons: transcripts
start and end there at many places, and panels avoid them. Of the exons that the targets of eight public panels touch 90
to 92 % lie between two introns. Only fragments that fit one place count (`region_geometry.at_one_place`).

*If an exon is not raised*, each end holds what is foretold, or less, or it departs for a reason of its own. Let `n`
fragments cross an end and `m` lie in the intron, `E_e` and `E_m` the room of either for gDNA and `R_e`, `R_m` that for
RNA. `ρ` and `s` are the background's rate and size and `ε` the departure prior (§7.1). If what lies in the intron goes
on across the end, and as many fragments as are spliced there, `k`, run on into the intron, by an aligner's few bases or
because they are not spliced yet, the end is expected to hold

    t = max(E_e/E_m, R_e/R_m),      μ = max(ρ·E_e, (m + ½)·t) + k,      v = (ρ·E_e)²/s + (m + ½)·t² + k²

`t` carries the count over whichever origin's lengths the fragments there have, and `v` is the variance of `μ` beyond
counting: an intron that holds two fragments foretells little, and so do `k` splices. The end then has the likelihood

    A(n) = (1 − ε)·NB(n; min(n, μ), μ²/v) + ε/(n + 1)

Where the end holds less than foretold it is taken at its best, and with a size `μ²/v` of 1 at least, that of `B` below.
So few fragments are no evidence. A transcript that starts, ends or splices where the annotation has none departs at one
end.

*If it is raised*, its ends hold gDNA of a density that is exponential about the library's captured level `λ`:

    B(n) = (λE_e)ⁿ / (1 + λE_e)ⁿ⁺¹,           R(λ) = Π_{both ends} B(n)/A(n)

*As far as its introns are empty.* A probe on the exon leaves both introns as they are. RNA that keeps its introns and
gDNA that the sample holds in more copies fill them as they cross the ends. So does one long molecule, and where RNA was
amplified before it was cut, as from a single cell or a nanogram of RNA, a molecule leaves many fragments, which cross
both ends of an exon together and are no independent evidence. So an exon counts as far as both of its introns hold
what the background gives them, with `b` the chance of §7.1 that an object is at the background. And it counts by the
part of what crosses its ends that no splice accounts for: beside many splices neither few fragments nor many tell the
two apart. Together, over both ends, `w = Π b·(n + ½)/(n + ½ + k)`.

*By the strands.* gDNA lies on both strands evenly and RNA on one. Let `u` of the `n` fragments that cross the ends of
an exon lie on the plus strand, a fragment counting by half at either end, `κ` the library's rate and `ε` the departure
prior. The odds of gDNA against RNA that the annotation lacks are

    S = Bin(u; n, ½) / [ (1 − ε)·½(Bin(u; n, κ) + Bin(u; n, 1 − κ)) + ε·Bin(u; n, ½) ]

(`lock_departure.evenly_split`). As often as anything departs such RNA lies on both strands evenly, so `S` is `1/ε` at
most. The counts are taken at what they are worth where one place's split scatters (§6c). At `κ = ½` `S` is 1 and
nothing changes. Of fragments that fit several places the strand is not known one by one, so an end that holds one shows
no strand, and the exon is read by its other end alone. An exon that is not raised holds the background's gDNA: `S`
multiplies the part of `A(n)·A(n)` in which neither end departs.

*All exons together.* No exon is decided on, for in a library of little depth none could be. In any library a share `t`
of the exons is raised for reasons of their own, by RNA, and in a captured one a share `p` beside them by capture. Let
`n₀` exons that hold a fragment have no intron on either side: genes of one exon, which could not
show their RNA and count as not raised. As many more as one is expected to depart among, `1/ε`, count so before any exon
is read.

    L(t, p, λ) = (1 − t − p)^(n₀ + 1/ε) · Π_i [ 1 + t·w_i·(R_i(λ) − 1) + p·w_i·(S_i·R_i(λ) − 1) ]

In a captured library any share `p` is as likely as another. How many exons are raised for reasons of their own is not
known, and the departure prior is the mean of their share: the least that can be said of a share with a given mean is
`π(t) = Beta(1, 1/ε − 1)`. With every octave of `λ` from the background to the densest end alike,

    c = K/(K + U),      K = Σ_λ ∫∫ L(t, p, λ)·π(t) dp dt,      U = Σ_λ ∫ L(t, 0, λ)·π(t) dt

*No gene decides.* What the strands show at the exons of one gene, or of genes that overlap, is taken together at `1/ε`
to one at most: where the `log S > 0` of its exons add up to more, each is scaled down. An exon counts there as far as
it stands out, by `B` at its best level against `A` without a departure. A product of a PCR on the exons of one gene
that got into a library would otherwise be capture.

*What a share is worth.* Without strands `S` is 1, and only how many exons are raised tells capture from RNA. `c` is
0.05 where 2 % of 1,000 exons are raised, 0.48 at 5 % and 0.94 at 8 %. With 98 % of the strands kept it is 0.03 at one
exon in 1,000, 0.78 at two in two genes and 1.00 at three, if their fragments lie on both strands, and 0.001 to 0.003 at
any share if they lie on one. The strands need fragments: with four at an end 2 % of the exons still show nothing. Where
many exons show that none is raised `c` is below `ε`, 0.003 at 1,000 of them. That is weak evidence, which the RNA of
§11 can outweigh. A library that shows nothing has `c` = 0.01 at most, and one whose annotation holds a few exons
between introns cannot show capture by them without strands: of one raised exon alone `c` is 0.02, of six 0.49 and of
twelve 0.98. Without the `1/ε` a single one gave 0.98, and in a genome of eleven genes the last exon to show a splice
moved 3,672 fragments of a gene it has nothing to do with. Where no exon can be read `c` is what the integrals give
without a factor, 0.01 at most, and the RNA (§11) may still show capture. Until 2026-12-28 it was 0 there and the RNA
was not asked. In a genome of 20 genes, all with RNA, a single fragment on the exon of one more gene then changed the
counts by 235,850 in sum, in a library of 182,216 read pairs. The integrals are Gauss's over the part of the range that
holds `L`. Against a dense sum the log odds of `c` were right to 0.003 in twelve random cases
(`test_the_chance_is_as_the_definition_has_it`).

*What real libraries show* (2026-12-28; public libraries, those of tissue at 2 to 12 million read pairs):

| Libraries | `c` |
|---|---|
| Captured DNA of cell lines, two (SEQC2) | 1.00 |
| Captured RNA of the same cell lines without DNA, two | 0.02, 0.03 |
| 4 million pairs of their RNA, of which 20, 40, 60, 80 and 100 % are captured, beside 0.9 million of DNA | 1.00 |
| 0.9 million pairs of their RNA, of which 20, 40, 60, 80 and 100 % are captured, beside as many of DNA | 1.00 |
| Captured lung cancer and lung tissue, FFPE, twelve (Twist's core exome) | 1.00 |
| Captured breast cancer, FFPE, five with 34 to 71 % DNA on their exons and one with 2 % (SureSelect) | 1.00 |
| Captured lymphoma, FFPE, four with 2 to 3 % DNA on their exons (SureSelect) | 0.03, 0.76, 0.82, 0.90 |
| Captured breast biopsies, FFPE, five (TruSeq RNA Exome) | 0.75, 0.96, 1.00, 1.00, 1.00 |
| Captured RNA of cell lines with 1 % gDNA or less, eight (VCaP, two reference RNAs) | 0.00 to 0.03 in six, 0.59 and 0.95 |
| Not captured: cell lines, FFPE and frozen tissue, 47 | 0.02 at most |
| Not captured, RNA amplified from single cells or a nanogram, 13 | 0.01 to 0.16 |

*Refused.*
- *The exons without a splice alone* (until the evening of 2026-12-28). One spliced fragment took an exon out of the
  evidence, however many others it held, and the genes with RNA showed nothing. Of 513 simulated panels of 50 genes and
  more, with strands, 346 had `c` above one half, for 392 now, and of 40 captured libraries of tissue and degraded RNA
  24, for 32. Exons of which no splice is expected were left out too: genes of one exon within an intron, whose RNA may
  run past its annotated ends and raise both. Without strands that looks like capture: were one in ten of 1,000 such
  genes raised so, `c` would be 0.99. In 86 public libraries that nobody captured `c` is 0.02 at most, in amplified RNA
  0.16, and as much where they are read without their strands. In one of 81 million read pairs it is 0.001.
- *Every exon that a fragment touches* (tried on the evening of 2026-12-28). An exon is read if a fragment lies inside
  it, so a single one can turn a short exon that many fragments cross into evidence. Without that condition all 40
  captured libraries of tissue and degraded RNA had `c` above one half, but so had 64 of the 86 that nobody captured.
  What crosses an empty exon in those was not looked into.
- *As many fragments foretold as are spliced, and every exon at its full weight.* The exons with RNA then count as not
  raised. Of 24 captured libraries the rule that read the exons without a splice alone recognised 11, and this one 6.
- *One level for capture and any for the rest.* Captured gDNA stands at one level, and what raises an exon for another
  reason may stand at any. That tells a few raised exons from RNA without strands: 30 of 35 simulated panels of 50 genes
  had `c` above one half for 19, and captured DNA alone was recognised where each gene has one probe. But the RNA of
  single cells, amplified molecule by molecule, stands at one level too. Three of nine were taken for captured and lost
  1, 3 and 18 % of their annotated RNA.
- *The exons without the strands* (for half a day on 2026-12-28). Only their share told capture from RNA. Of 349
  simulated panels of 50 genes with strands 240 were recognised, for 311 now, and gene error was 23.8 million for 20.4.
- *A gene's whole evidence taken at `1/ε` at most.* Where nearly all exons are raised it left nothing that tells the two
  hypotheses apart without strands: captured DNA of two cell lines had `c` = 0.37 and 0.74.
- *A decision for each exon* (until 2026-12-28): an exon was raised where each of its ends was likelier a departure than
  a draw, and the share of such exons was tested. In a captured FFPE lung library, whose targets hold 3,000 times the
  background, most exons have a fragment or none at either end. 91 of 9,079 were raised, no more than in an uncaptured
  one.
- *The boundaries by their two kinds* (until 2026-12-28). The genes' outer edges were one kind and the boundaries with
  introns the other, each had to be raised more often than the regions between genes by one point more, and the two
  chances were multiplied. That expects a panel to cover the genes' outer ends. In the same lung library the introns'
  boundaries were raised at 238 nats and the genes' edges at none, so it was read as not captured, as by 0.8.3. A
  simulated panel with probes on 11,197 inner exons of 547 genes, read without strands, had gene errors of 272,178,
  751,085 and 1,110,676 fragments at 5, 50 and 90 % gDNA, and has 74,734, 55,677 and 37,938 now.
- *An exon whose introns are not empty at its full weight* (for some hours of 2026-12-28). Of 14 public libraries of
  amplified RNA, nine of them single cells, 13 had `c` above one half, and up to a third of a cell's annotated RNA went
  to gDNA (535,505 → 344,996 fragments). They have 0.01 to 0.16 now, and between 366 and 1,679 fragments move from what
  they are without this section. The price is paid by panels with one probe a gene at 90 % gDNA and more, whose `c`
  falls from 0.6 to 0.98 to 0.1 to 0.4.
- *The less raised end alone.* No single end could then be evidence for an exon, whatever raised it. But of the five
  captured tissue libraries above one is recognised so.
- *The outer exons too.* They add little where panels leave them out, and RNA that runs past a gene's end by less than a
  fragment raises their outer end with nothing beyond.
- *How often single ends are raised, learned from the library too.* With a fragment or none at either end of most exons,
  every end raised by itself at a rate of one in three explains the lung library as well as capture does.

`c` is read in every library. It is the chance that exons are raised, and stands for how far gDNA that capture put on
the exons is allowed for where the strands do not show it. It enters what a locked object above the background counts
for (§7.3), and beside what the strands show (§7.5) the exons' own gDNA law (§9i), the no-RNA hypothesis at an exon from
which no splice is expected (§9g), how far a missing splice counts against RNA (§9h) and how far RNA that follows gDNA's
readings is evidence for capture (§11). What it contributes to the question whether gDNA's readings are capture is
another matter, because the exons of a captured library that holds next to no gDNA may be raised too (§11). The library
is warned about where `(1 − i)·P > ½`, `i` of §7.5 and `P` the chance that it was captured (§11): a warning may have a
limit. Without strands RNA's evidence for capture counts for the part `c` alone, so where the exons show nothing `P` is
next to 0, and what the capture reader reads is no ground for a warning by itself
(`test_a_captured_library_that_loses_its_strands_is_told`). The warning changes no number.

*Refused: how often an exon and its end are captured alike.* RNA ends where its exon does and gDNA runs across, so the
two should agree in a captured library alone. With each place's own evidence, by strands where they are kept, the
agreement is worth thousands of nats in every library, 5,957 in real RNA that holds no DNA and was never captured. RNA
of the other strand covers both.

*What a fragment's strand carries.* With `p = κ + f(½ − κ)` the chance that a fragment of an object of gDNA share `f`
lies on the RNA's strand, its strand carries the information `(κ − ½)²/(p(1 − p))` on `f`. Of what a perfectly stranded
library's carries it keeps

    4(κ − ½)² · (f/2)(1 − f/2) / (p(1 − p))   →   4(κ − ½)²   as f → 1

(`strand_model.strand_information`), in the most favourable case, an unexpressed gene under capture, all gDNA. Half of
it is lost at `κ = 0.854` there, at 0.878 in an object that is half gDNA, and at 0.958 in one a tenth gDNA. So between
about 0.85 and 0.95 a captured library can lose gDNA to RNA without a warning. Of 2 million pairs of captured VCaP RNA
with 478,591 of gDNA, 465,132 are assigned to gDNA as sequenced, 448,163 with the strand kept in 95 % of the pairs,
and 426,580 in 90 %.

**7.5 One number for how much the strands are worth.** `strand_balance.StrandBalance.information`,
`calibrate._SweepInputs.capture_weight`, `known`. The solve, the messages, the locks and the introns' departure read an
object's strands by the term of §6c, whatever they are worth: that term holds how much. Where one number must stand for
the whole library, it is what a fragment's strand keeps of its information (§7.4) at a place whose own rate lies one
`σ_t` (§6c) nearer to ½ than κ,

    i = 4·max(|κ − ½| − σ_t, 0)²,            w = i + (1 − i)·c

and `w` is how far gDNA that capture may have put on the exons is allowed for, `c` of §7.4. `i` moves without a step
with the rate, with its scatter and with the reads that show it. The rate that the readers apply does have one. At `i =
0` ½ lies within one `σ_t` of κ, and every reader takes `κ = ½`; beyond it each takes κ itself. At a scatter of 0.01
that is 0.5 at κ = 0.51000 and 0.51001 at 0.51001. By their scale a slot's strands are worth less than half a nat there,
but no slot is tested for it. What made that step large was no evidence. A composition that a neighbour's strands sent,
and that said nothing, kept the level of its gDNA back, so a rate of ½ + 10⁻⁹ moved 63,344 of 3.6 million gene fragments
of a captured library. A composition that rests on strands alone now lets the level through by `1 − i`, and one that
rests on a count does not (`transfer_kernel.h`, `open_to_level`). Such a rate moves 68. Of 28 public libraries of eight
organisms eight keep their strands, with `i` from 0.96 to 1.00, and one in part, at `κ = 0.896` and `i = 0.41`. Of the
19 others, `κ` 0.43 to 0.53 and a scatter of up to 0.055, `i` is 0 in 16 and 0.0006 at most in three.

`w` weighs the exons' own law (§9i), the no-RNA hypothesis at an exon from which no splice is expected (§9g), how far a
missing splice counts against RNA (§9h), the compositions that neighbours send an exon, each `r` as `log(1 − w + w·eʳ)`
(`transfer_kernel.h`, `fuse`), for what an exon holds beyond the background is RNA unless capture put it there, and how
far RNA that follows gDNA's capture readings is evidence for capture (§11). `i` alone sets how often an excess at a lock
is gDNA (§7.3), and how far the capture fit and its readings rest on strands and not on assigned counts (§11b). It also
weighs three more things: how far a slot whose composition only strands show trains the landscape (§9i), how far the
difference between two neighbours' strands and not that of their counts prices a message (§12, the local strand
difference), and how far a neighbour's message may be doubted by a slot whose composition only its own strands support.

*What it replaces.* Until 2026-12-26 a library was weakly stranded below `κ = 0.854` or it was not. A weakly stranded
one was read by its strands where `c > ½` or `i ≥ ¼`, and not at all otherwise, and six other readings changed with it.
An independent reader redrew libraries that lie on these limits and saw the whole result jump, and so does one library
read at 20 strand rates, the same draw of its fragments at each. Gene error summed over 11 or 12 genomes, and how far
each rate's error lies from the line between its neighbours', summed too:

| one library at 20 strand rates | gene error, before | now | off its neighbours, before | now |
|---|---:|---:|---:|---:|
| 11 captured genomes | 148,880 | 138,584 | 7,515 | 4,565 |
| 12 uncaptured, RNA past the annotated ends | 1,433,460 | 1,425,657 | 3,322 | 1,512 |
| 12 uncaptured, RNA within them | 21,437 | 18,766 | 525 | 533 |

*Why weak strands may be read at every object now.* RNA lies a little off the library's rate from place to place (§6b),
and repeated RNA often on both strands alike. In a public mouse library that keeps 50.55 % of its strands an earlier
build read the RNA of the two 7SL genes as gDNA, some 200,000 fragments on each, and in a fly library that keeps 61 %
with a scatter of 0.12, 45 % of the RNA. Both were left unread for it. Under §6c their strands are uninformative by
themselves, `i = 0`.

*Refused.* To read the library at a rate between `κ` and ½, by the information it keeps. An object that mixes gDNA and
RNA then looks like RNA alone, the surer the more fragments it holds. At 75 % of strands and 50 % gDNA the benchmark
library lost 54,000 more of its 2 million fragments of gDNA to nascent RNA, and on a simulated compact genome of 1.6
million fragments gene error went from 9,055 to 171,600 (`test_weak_strands_do_not_hide_the_gdna_under_genes`).

---

## 9. Priors on a grid

The kernel's `JEFFREYS_REF`. `½ log f_g + ½ log(1−f_g)` on the λ grid is exactly
Beta(½, ½) in `f_g` — strength 1, mean ½ — and the only grid-width-stable choice (`TRAPS: no-prior-means-haldane`).
A fitted landscape's gDNA arm is added on top of both halves (issue #21).

**9a. A vertex is unreachable without evidence.** A prior with a density has its median strictly inside `(0, 1)`, and
with no composition evidence posterior = prior, so the read-out (the median) cannot reach a vertex at any depth. On an
unstranded library §5.2's information is 0, so that shortfall is depth-independent. §9g gives the gDNA vertex a
hypothesis of its own.

---

## 9b. The EM's RNA prior goes to every RNA component, in proportion to its evidence

`native/em_prior.h`'s `apply_grouped_prior_update`; the pseudocounts are §9b.3's.

    rna_count = Σ_{i≠g} raw[i]
    out[g] = raw[g] + gdna_prior,     out[i] = raw[i] · (1 + rna_prior/rna_count)   for every i ≠ g

The RNA pool sums to `rna_count + rna_prior` and every RNA component, annotated or synthetic, takes the same factor:
the prior sets the gDNA:RNA split and nothing within RNA (per M-step, not end to end). Where `rna_count = 0` the prior
is shared by the carried state (VBEM's α), and dropped if that is 0 too.

**A shadow span against gDNA.** A synthetic span holding nothing decays against the transcript it shadows, being
longer. Against gDNA, with `m` fragments whose only RNA candidate is the span, it grows iff `m w_N > Total θ_g w_g`. On
`N` fragments only gDNA and the span explain, split evenly by genome strand, the fixed point in `r = b/a` (span over
gDNA) at strand specificity `ss` is

    r · L_n/L_g = [ ss·r/(ss·r + ½) + (1−ss)·r/((1−ss)·r + ½) ] / [ ½/(ss·r + ½) + ½/((1−ss)·r + ½) ]

with only root `r = 0` at `L_n ≥ L_g`. At `ss = 0.99` the span's share is 0 at `L_g/L_n = 1`, 35.2 % at 2, 52.7 % at
6.2, 82.0 % at 20 — the closed form `tests/test_estimator.py` pins the solver against.

### 9b.1 The prior is an additive per-component pseudocount — the weights are the design

`out[i] = raw[i](1 + P/R) = raw[i] + a_i`, `a_i = P·w_i/Σw` at `w_i = raw[i]`: an allocation in proportion to the
current posterior, hence neutral within RNA. `AggregatePrior::component_rna_prior_weight` generalises `w`; `pipeline.py`
passes none (issue #31). At `w_i = raw[i]`, `out[i] = 0` is absorbing: no prior revives a component with no warm-start
evidence, while a flat `P/n` (`P` a fragment count) would lift every component past VBEM's activation point, reviving
every shadow span.

### 9b.2 Cancellation of the grouped RNA prior under MAP

Under MAP `θ_i ∝ α_i`. When the RNA prior is shared in proportion to the evidence,
`c = 1 + P/R` divides out of every within-RNA ratio. With no locus gDNA candidate
the prior contributes `P log 1 = 0`. Remove it before assigning an initial count to
a viable transcript with zero coverage. Multiplying only the positive counts by
`c` would otherwise change their ratio to this initial count. If the sum of
explicit RNA weights exceeds `EM_LOG_EPSILON`, those weights determine the
allocation of the prior instead.

Under VBEM `θ_i ∝ exp ψ(α_i)`,

    ψ(c α_i) − ψ(α_i) = log c + (1 − 1/c)/(2 α_i) + O(α_i^{−2})

so for components of many fragments the sharing is neutral too, and the more so the deeper the locus. The expansion does
not hold for a component of less than about one fragment: there `ψ(α) ≈ −1/α`, and what is left after `log c` grows as
`(1 − 1/c)/α_i`. It is 7.5 nats at `α_i = 0.1` and `c = 10`. The prior then holds a small component up against the
sparsity that VBEM would give it without.

### 9b.3 The pseudocounts' odds are calibration's gDNA share of the locus

`pipeline.em_pseudocounts`, formed in `run_locus_em_partitioned`; gate `tests/test_em_pseudocounts.py`. The
deterministic fragments (one candidate, an annotated junction) skip the E-step but enter every M-step, so θ_g is
gDNA's share of all `N` fragments — as it must be, since a transcript's length counts its spliced starts. The grouped
update is exact EM for `log L(θ) + P_g log θ_g + P_R log(1 − θ_g)`, which leaves the EM's fixed point in place iff
`P_g : P_R = G : (N − G)`. With `G_c` calibration's gDNA count of the locus (§11), `T_c` its count of every fragment
it deposited on the same objects, and `U` the units with a gDNA candidate:

    P_g = U · G_c/T_c,     P_R = U − P_g,     no prior where T_c = 0

neutral iff `G_c/T_c = G/N`. Both counts are one tally over one projection (`priors.assemble_priors`). With `s` the
locus's share of an object (a region by overlap; a boundary, or an sj, by the stronger of the two regions it joins),
`g, r` a region's contained gDNA and RNA, `g_e, u_e, c_e` a boundary's unspliced gDNA, unspliced RNA and spliced
crossings, `q_e, q'_e` its two banks' mass per crossing (§3b) and `m_j` an sj's conserved mass:

    G_c = Σ_r s_r g_r + Σ_e s_e g_e q_e
    T_c = Σ_r s_r (g_r + r_r) + Σ_e s_e [(g_e + u_e) q_e + c_e q'_e] + Σ_j s_j m_j

`T_c` holds every deposited fragment once (§1), spliced ones included, as θ_g's `N` does. Every term of `G_c` is a part of
a term of `T_c`, summed in the same order, so `G_c ≤ T_c` holds in floating point too and a count above it is an
accounting error, refused, never clipped. A multimapper is deposited once, at its second-pass draw (§10), and so is in
both. Read against the locus's unique fragments instead, the share holds the drawn multimappers in its numerator alone: it
is `T_c / N_unique` times too high, above one wherever gDNA fills a locus that multimappers join, and the clip then hands
RNA a pseudocount of exactly zero. The strength `U` is a bound: calibration read those `U` fragments without their labels,
so its share is worth at most as much as `U` labelled ones (DESIGN §9.3 has what other strengths do).

---

## 9c. ψ's reference and its curvature

The reference is §9's Beta(½, ½); ψ's one reference location is an intron's abundance row (§7.1), the intron's own count
read against a background measured in the same library. **9c.2.** What a slot sends is a row of its own data: its strand
counts' likelihood, an intron's abundance row, or both added (§3.5). The reference is in neither, so a reference's
curvature never travels as evidence (`TRAPS: a-priors-curvature-is-not-the-datas-information`), and a slot whose data
carry no information sends nothing. An empty slot, one on a dead channel and one open to both strands have no strand
row, for the split of the last determines the tilt alone. An intron in any of the three still sends its abundance row
(`transfer_kernel.h`'s `OwnRows::make_claim`).

---

## 9e. ψ's θ quadrature — strand-only window and exact-knot delivered G3-K7

`native/psi_kernel.h`'s `compute_tilt_window`, `strand_tilt_row`, `dc_upper_bound`, `gk7_integrate`;
`simplex_logodds.TILT_NODES`. At an AMBIG slot ψ is read on the θ-marginal `M(λ) = ∫ exp ψ(λ, sin θ) dθ`,
`θ ∈ [−π/2, π/2]`; the tilt's arcsine measure `(1−τ²)^{−½}` is cancelled by `|dτ/dθ| = cos θ`, so θ carries no weight.
With `a(λ) = (1 − f_g)(κ − ½)`, `p = ½ + a τ`, so at fixed λ the strand term is the binomial in τ:

    L(λ, τ) = u₊ log(½ + aτ) + u₋ log(½ − aτ),     dL/dτ = a (u₊/p − u₋/(1−p)),     τ̂ = d/a,   d = u₊/n − ½

concave in τ, with its peak at `τ̂` and curvature `−1/σ_τ²` there, `σ_τ = √(q(1−q)/n)/|a|` at `q = u₊/n`. Its θ-width is
`σ_θ = σ_τ/cos θ̂ ≤ 1/(2√n |κ−½| (1−f_g) cos θ̂)`; a fixed lattice coarser than `σ_θ` reads it as a comb.

**Strand-only rows (`TILT_NODES`).** When no RNA level row is delivered, the window is where the term lies within `T`
nats of its maximum on the domain, at `τ_m = clip(τ̂, −1, 1)`:

    [τ_lo, τ_hi] = {τ ∈ [−1, 1] : L(λ, τ) ≥ L(λ, τ_m) − T}

an interval because `L` is concave. Measure distance `r` from the constrained mode along either side of this
interval. The loss `D(r) = L(λ, τ_m) − L(λ, τ_m ± r)` increases from zero. Keep a domain endpoint if its loss
is at most `T`. Otherwise start at the positive root of `D′(0) r + D″(0) r²/2 = T`, including the linear term
when the mode is constrained. Safeguarded Newton steps solve `D(r) = T` using the binomial itself, with bisection
whenever a proposal leaves the bracket. At `|τ̂| ≥ 1` the inward reach `r` gives the angular span
`2·arcsin(√(r/2))` directly, avoiding cancellation. `K_t` uniform θ nodes over
`[arcsin τ_lo, arcsin τ_hi]` take trapezoid weights, written into ψ as `log h(slot, λ)` plus `log ½` at the ends. In θ
the integrand is smooth and even about `±π/2`, so the trapezoid rule is spectrally accurate at an interior window end
(`e^{−T}` of the peak) and at a domain end (the periodic rule's `½` on the reflected window). `log h` carries the
marginal's own λ-dependence. No strand information (`κ = ½`, `n = 0`) gives the whole domain. With `T = −log ε₆₄ ≈ 36`
nats (`ε₆₄ = 2⁻⁵²`), the integrand outside the window is below `ε₆₄` of its peak. The node count is sized on the
Gaussian the binomial is to leading order in `n`: its window is `2√(2T) σ_θ` wide and the trapezoid rule's error at
spacing `h` is `2 exp(−2π²(σ_θ/h)²)`, below `e^{−T}` once `K_t − 1 ≥ 2T/π`, which gives **`TILT_NODES = K_t = 24`**; the
binomial itself is held to adaptive quadrature at every depth
(`test_vertex_reference.test_the_theta_marginal_matches_adaptive_quadrature_at_every_depth`). `TILT_NODES` governs only
strand-only rows (and the column count of `psi_cube`'s 2-node moment-preserving reduction).

**Delivered RNA level rows (`gk7_integrate`).** A `CubeRows` row holds each strand's piecewise-linear profile over
`u = log(ρ/ρ_ref)`, the slot's total `n`, and RNA opportunity `a_r`; at each cell strand `s`'s share
`f_s = (1 − f_g)(1 ± τ)/2` implies `ρ_s = f_s n/a_r`, read at `log(ρ_s/ρ_ref)`. Because a delivered profile can shift
the joint mode far from `τ̂` and introduces `C⁰` slope kinks at every mapped grid knot, delivered rows are integrated
in singularity-cancelling half-domain coordinates `x = √(1 + τ)` on `[−1, 0]` and `x = √(1 − τ)` on `[0, +1]`, where

    dθ/π = (2/π) dx / √(2 − x²),     x ∈ [0, 1]

is analytic with no endpoint singularity. A linear-time two-pointer merge splits every active knot of `row.pos` and
`row.neg` together with the strand mode `τ̂`, leaving `C^∞` knot-free segments. On each segment, decomposing the
log-integrand into its concave part `C(τ)` (bounded by endpoint tangents) and convex part `V(τ)` (bounded by its chord)
yields a closed-form `O(h²)`-tight Difference-of-Convex upper bound `U_DC(a, b)` (`dc_upper_bound`) that prunes segments
more than `T` nats below `J_lb` and flags any live panel whose upper bound exceeds its sampled nodes by more than
`PEAK_GAP_NATS = 2.0` nats. Surviving panels are integrated with an embedded 3/7-point Gauss–Kronrod rule (`G3-K7`)
refined adaptively until all live peak gaps are resolved and the embedded `|K7 − G3|` error estimate on `(Z, M_+, M_-)`
is within `GK_RTOL = 1e-5`. For slopes large enough to amplify an argument rounding error beyond one eighth of this
budget, the kernel computes profile differences from the higher endpoint with `log1p`. It retains the left and
right Kronrod distances separately. A live peak gap narrower than the minimum panel width prevents convergence.
If the spacing of representable log values at the peak exceeds the requested tolerance, the algorithm stops once
the remaining errors are below that resolution. Both limits and the `GK_MAX_SPLITS` cap return the current
estimate with an explicit nonconvergence diagnosis.

Production `solve_slot` accumulates `(Z, M_+, M_-)` directly from `gk7_integrate` with exact
`(1+τ) + (1−τ) = 2` dead-row pruning, while `psi_cube` reduces the exact same accepted panels into `TILT_NODES/2`
moment-preserving node pairs.

**A property of the exact marginal.** At an interior tilt `M(λ) ∝ σ_τ(λ) ∝ 1/(1 − f_g)` until the band fills the
domain: an Occam factor of order `√n` toward gDNA at a balanced slot with no other evidence.

## 9f. The tilt atom — the AMBIG tilt's hypotheses are {pure +, pure −, mixed}

`native/psi_kernel.h`'s `slot_cube`. A slot whose RNA is all on one strand has its truth at the strand cap, but a
continuum of slightly impure tilts fits the same `p̂` at lower `f_g`, and §9e's volume factor pulls the median below
it. Presence per strand is discrete, so the measure is

    P(τ) = ⅓ δ(τ − 1) + ⅓ δ(τ + 1) + ⅓ (arcsine on (−1, 1)),
    M(λ) = ⅓ [ e^{L(λ, +1)} + e^{L(λ, −1)} + (1/π) ∫ e^{L(λ, sin θ)} dθ ]

In ψ: two more columns, `τ = ±1` at log-weight 0, beside the 24 windowed nodes whose log-weights carry `−log π` (with
no strand information the window's weights sum to π and the three hypotheses carry equal mass —
`test_vertex_reference.test_the_three_tilt_hypotheses_carry_equal_reference_weight`). Every θ-independent term cancels
among the hypotheses; `f_g` is still the θ-marginal's median, `w₊` the RNA-mass-weighted share over every column.

**Both atoms always stand** (issue #42). A held RNA level on strand `s` is a lower limit of the RNA of `s` in the slot.
It enters every column's likelihood, the pure `−s` one's too, where the RNA of `s` is zero: it counts against that
column by as many nats as its own profile gives, and no more. Until 0.9.0 the pure `−s` column was ruled out wherever a
profile on `s` was held. A profile can rest on a few reads, and four stray ones moved 81 of an object's 1,000 gDNA
fragments to RNA (`test_vertex_reference.py`).

## 9g. The no-RNA hypothesis — the gDNA vertex as a hypothesis of its own

`rna_presence`; `native/psi_kernel.h`'s `solve_slot`; `calibrate._solve_with_no_rna`. §9's reference is a prior on how
much of an object is RNA, and by §9a its median cannot be "none". Whether an object holds RNA at all is decided first,
per annotation class `c`: a region's type, at a boundary the unordered pair of types it joins, the slots that admit RNA
on both strands apart.

    no RNA    prior 1 − ε_c    f_g = 1: every unspliced fragment of the object is gDNA
    RNA       prior ε_c        the composition is ψ's, under Beta(½, ½)

**The atom.** Let `M(λ)` be the θ-marginal of ψ. Its reference weight is `r(λ) = √(f_g(1 − f_g))`, and the RNA hypothesis
spreads one unit of prior probability over the lattice's span in proportion to it, so with `R = ∫ r(λ) dλ` over that span
the density of the prior is `r(λ)/R`.

At the endpoint both RNA fractions are zero. The strand term reads `p = ½`: `n log ½` where places do not scatter, and
where they do `−n(½)·KL(q ‖ ½)` of §6c at a slot open to one strand, on the lattice's own scale. The landscape reads
`log(n/E)` and the intron count law reads `n`. A tabulated composition message extends by its last value. A delivered RNA
profile extends by its first value at zero RNA density and uses the same additive normalisation as the rest of its row.
The tilt integral covers its entire domain at this endpoint. Its continuous part has unit mass, and each pure-strand tilt
has unit mass beside it (§9f). On the RNA lattice the integration weights include the local angular step (§9e).

With endpoint log likelihood `ℓ₁` on this scale, the posterior odds are

    log B = ℓ₁ + log R − log ∫ M(λ) dλ
    log O = log((1 − ε_c)/ε_c) + log B
    p_slab = 1/(1 + O)

The kernel computes log odds before exponentiating. A deeply RNA-rich slot can therefore contribute finite evidence
thousands of nats below the best node.

**Where the posterior is read** (`lay_mesh`, `narrow_peaks`, `halve_cells`). On the lattice alone, a posterior narrower
than a cell rounds to a node and reports no error at all (issue #129). So the lattice is only where a mesh starts.
Between two nodes the density is read as the exponential that joins them (`join`), and a cell is halved where that could
misread more than `1/K` of the mass, an even share for one node of the lattice. ψ is evaluated at the new nodes, and
this repeats until no cell is halved. Nothing about it is set by hand.

What a cell of width `w` could misread is the area of a triangle over it, `½·w·h`. Its height `h` is the greatest of
three, with `p` the density:

    w·Δ             the slope of the density changes by Δ at one end of the cell
    p·|e^δ − 1|     the fitted law, at a knot inside the cell, departs by δ from the straight line between its values
                    at the two ends
    p·(e^β − 1)     the rest of the log mass can rise by β above its own straight line

- *The bend* follows any peak that a node stands on, however narrow it is. `Δ` is multiplied by the cell's own width.
  The area misread over the two cells that meet at a node, `½·w·w'·Δ`, vanishes with the width `w'` of a narrow
  neighbour, and a wide cell between two of those would never be halved.
- *The law* is linear between its knots and known at each of them, so a mode, a dip or an edge that lies between two
  nodes is seen there.
- *The rest* is the log mass less the law and the composition row, which is linear between the lattice's nodes. Two
  factors that contradict one another, the strands and a composition row for example, agree best somewhere between their
  own peaks, where no node stands. A peak there needs the rest to be concave, and a concave curve lies below the
  straight lines of the two neighbouring cells, carried on. If its slope is greater by `a` over the cell before and less
  by `b` over the cell after, the two lines meet at the part `t = b/(a + b)` of the cell, and `β = w·a·t`. A node that
  the solve skips as negligible has the upper bound of its log mass here.

Within one cell a factor can rise from a flat floor or fall to one, and the neighbouring cells do not show it. A node is
laid at each such place before the first cell is judged:

- the strand cap, `f_g = 1 − |s|` with `s = (u₊/n − ½)/(κ − ½)`, where RNA of one strand alone gives the observed split;
- the background's share of an intron's count, `f_g = ρE/C` (§7.1);
- the least RNA that agrees with the RNA levels, which are lower limits. Let `a₊` and `a₋` be the least shares of RNA that
  agree with the two strands' levels. RNA of one strand ends at `1 − f_g = a₊` or `a₋`, and RNA of both at `a₊ + a₋`. With
  the observed split the RNA of the two strands differs by `s`, so it ends at `2a₊ − s` or `2a₋ + s`.

*How close it is.* Each cell is read to about `1/K` of the mass, and the errors of several cells can add. The reported
median was compared with direct integration, on nodes a hundredth of a unit of `λ` apart and at every knot, refined
until no cell was misread by a millionth of the mass. At every one of 508,269 slots recorded from 129 libraries, with
`K` from 101 to 269, it lies within `1/K` of the mass: within 0.0025 at 99 % of them, 0.0052 at the farthest. With only
the bend, taken over the two cells at a node, 239 of them lie beyond `1/K`, by up to 0.47, for as many nodes (180 a
slot). Of 460,000 slots drawn over the whole range of depth, strand specificity, laws and messages, most of them so that
their factors contradict one another, 43 lie beyond `1/K`, the farthest at 0.042. With only the bend 25,098 do, and
13,327 lie more than 0.05 of the mass away.

The binomial likelihood, the reference, the fitted arm, the tilt integral and an intron's abundance row are evaluated at
each node. A delivered composition row is linear between the lattice's nodes, and delivered RNA levels keep their own
log-rate axis, so the mesh resolves the message it was sent, not one sharper than the lattice.

**The read-out** (`read_mesh`). For `O > 1` the median is exactly 1. Otherwise it is quantile `0.5/p_slab` of the RNA
hypothesis. The strand split is the ratio of the two RNA strands' means. How surely `log f_g` is known is read off two
central parts of the posterior, because two readers use it for different purposes. With `x(p)` the quantile of `log f_g`
at `p`, and 0 where that quantile falls in the atom,

    var   = [(x(.975) − x(.025)) / (2·Φ⁻¹(.975))]²
    error =  (x(.75)  − x(.25))  / (2·Φ⁻¹(.75))

A posterior normal in `log f_g` reads `var = error²`, and one that is nearly all atom reads 0 for both.

- `error` is set by where the mass lies, as the median is. It decides whether a slot has a location at all, the
  landscape's location floor, and the capture reader (§11) takes from it how much information a count carries. By the
  wider part an object holding two gDNA fragments and little else would be called unknown.
- `var` is set by what cannot be ruled out. The landscape weighs a slot that trains by it, so a slot that may hold no
  gDNA after all counts for little.

*Not the middle half for both.* A share ends at 1, so in a hardly stranded library the middle half is narrow where
chance shifts a region of RNA toward gDNA and wide where it shifts it the other way. Only the first kind trains. At the
weight of its middle half it would train the landscape to expect gDNA on exons. By 95 % it is wide, because its
posterior keeps more than one part in forty at no gDNA, and it counts for next to nothing
(`test_strands_with_little_information_hardly_train_the_landscape_whichever_way_they_lean`).

*Not the 95 % for both.* Where strands are weak, a captured exon keeps a small chance that it holds no gDNA, however much
it holds. Without such exons the landscape loses part of its captured level
(`test_an_exon_of_gdna_trains_though_weak_strands_leave_a_chance_that_it_holds_none`). On five captured designs at 5 %
gDNA and a tenth of the depth, with three reads in ten on the wrong strand, gene error is 155,862 fragments with the rule
above and 207,243 with the 95 % for both.

*Not a moment.* `E[(log f_g)²] − E[log f_g]²` grows with the square of the distance to the least likely of a posterior's
modes. An exon captured a thousandfold holds 7 nats more gDNA than an uncaptured one, so where the strands are dead a
chance of 2 % that it is uncaptured gives it a variance of 1, and it no longer trains. The landscape then holds no
captured level, which raises that chance on the next refit
(`test_an_unlikely_level_does_not_unsettle_a_region_however_far_it_lies`).

*Not one part for both readers.* With 90 % for both, gene error on one captured panel at 50 % gDNA rises from 27,150 to
45,035, because the information that a count carries is then set by the chance that the object holds no gDNA.

The 95 % is the usual part and not a fitted one. The table gives the fragments assigned to gDNA in the worst of ten
uncaptured libraries of RNA alone with hardly any strand bias, and the gene error of a captured library without strands
at 1 % gDNA, every exon tiled. All columns are from earlier builds of 0.9.0. In the first the middle half admits a slot
and the 95 % weighs it, the rule above. In the others one width does both:

| | the rule | variance | 95 % | 90 % | 80 % | 68 % | middle half |
|---|---:|---:|---:|---:|---:|---:|---:|
| fragments assigned to gDNA where there is none | 6,346 | 2,882 | 4,908 | 6,112 | 25,090 | 89,076 | 169,944 |
| gene error under capture | 119,180 | 660,355 | 120,942 | 119,326 | | | 137,244 |

By the same rule the build of 2026-12-25 assigned 11,431 to gDNA on the worst of the ten, and its gene error on the
captured library was 375,616 (0.8.3: 333,298). Later changes moved both, not the width (`DESIGN.md` §7.1, *What training
on the exons costs*).

**The fit.** A sweep that holds every eligible slot's atom at ε = ½ reads back `log B_i`. A class's slots then have the
likelihood `Π_i (ε + (1 − ε)·B_i)`, and with one pseudo-slot on each side, the prior Beta(2, 2), the log posterior

    Σ_i log(ε + (1 − ε)·B_i) + log ε + log(1 − ε)

is concave, each term the log of an affine function of ε. ε̂_c is the one root of its slope,

    Σ_i (1 − B_i)/(ε + (1 − ε)·B_i) + 1/ε − 1/(1 − ε)

by bisection (§7.2's form). A class of `n` slots that all rule out RNA reads `1/(n + 2)`, and one whose slots all show
it `(n + 1)/(n + 2)`: the pseudo-slots keep the atom's odds finite. The final sweep holds each slot's atom at its
class's ε̂. Every eligible slot contributes, including one with decisive evidence for RNA at high depth. The estimated
share is conditional on the observed, uncertified population of this library and on its fitted landscape and messages.

**Certification.** gDNA cannot splice, so a spliced molecule proves RNA where it lay (`rna_presence.certified`). One that
crossed a boundary contiguously and spliced elsewhere certifies the boundary and both regions it joins. A junction's flux
at a boundary did not cross it: it certifies the region its molecules' bodies lie in, the low end's flux the low neighbour
and the high end's the high one. And a strand's RNA crosses its own exon|exon boundaries freely, so an exon that a
molecule of the strand certifies certifies the strand's whole exonic block, its exon regions joined by exon|exon
boundaries and those boundaries, and no exon that only the other strand has. A certified slot has no atom and does not
train ε; a slot is eligible if the sweep solves it and nothing certifies it.

*Where nothing could.* Of some exons, and of the boundary where two of them meet, no splice is expected whatever RNA
they hold: no junction leaves them, or an annotated transcript of one exon covers them. In a library whose strands carry
little information nothing else could certify their RNA, so that nothing does is no evidence against it. What fills such
an exon with gDNA is capture. So the hypothesis is offered to it at `w = i + (1 − i)·c` of §7.5: as far as strands are
kept they would show the RNA, and for the rest it is offered at the chance `c` of §7.4. The prior odds of "no RNA" are
those of the probability `w·(1 − ε)`, the slot enters its class's fit with the Bayes factor `w·B + 1 − w`, and in a
library without strands that nobody captured it has next to no atom. A genome without introns has no splice to read
strands from, so `i = 0`, `c` is 0.01 at most, and there is next to no atom at any such exon. With the hypothesis
offered there in full, `ε̂` fell to 0.01, and the genes that hold most of the RNA were assigned to gDNA whole: over 240
simulated genomes of that kind 8,995,184 fragments of gene error, against 809,841 now and 3,393,605 in 0.8.3.

**What it reads.** "No RNA" predicts `p = ½` at every κ, so the hypothesis can be read without strands: at κ = ½ the
strand term cancels in `B`, and the arm, an intron's row and the delivered rows decide alone. The endpoint arm reads the
object's full-count density, so where the landscape holds little gDNA at that density it weighs against the atom. The
atom enters one last sweep's solve and nothing else: the messages and the landscape are the refits', so against the
refits' solve no slot moves away from gDNA, and a slot with no atom is the same to the bit.

---

## 9h. The splice evidence — how many of an exon's unspliced fragments can be RNA

Code: `splice_evidence.py`, `splice_row` in `native/solve_kernel.cpp`. Gate: `tests/calibration/test_splice_evidence.py`,
`tests/test_unspliced_genes.py`.

An unspliced fragment of RNA and one of gDNA look alike. But the RNA of an exon is spliced to other exons, and gDNA is
not. Take the junctions by which a molecule leaves the exon's block (§9g), at either end. Let `F` (`expected`) be the
spliced fragments expected there if all of the exon's unspliced ones are RNA, and `B` (`seen`) the fragments that support
RNA. Of the RNA whose span covers a junction any share may be spliced there, all shares alike beforehand. So if the
exon's RNA leads to expect `x` spliced fragments, what is seen is one of `x` numbers, and RNA beyond what is seen is less
likely in proportion. The row over the lattice is

    log P = log[ w / max(1, (1 − f_g)·F / (B + 1)) + 1 − w ]

It bounds the RNA from above and is indifferent to RNA short of the bound. It is no composition of its own: no message
reads it. An exon that has no other evidence trains the exons' law by it only where it binds (`F > B + 1`).

*`w` is how far the exons may hold gDNA that the background does not explain* (§11). The comparison needs all of the
exon's RNA to be of transcripts that use those junctions. RNA that begins inside the last exon, or at a first exon that
the annotation lacks, leaves no splice there either, and the same is true of a gene whose annotated intron is not real.
Then the two places hold different transcripts, and their amounts are no evidence on each other. So a missing splice is
evidence for gDNA only as far as gDNA can lie there in that amount. In a library that nobody captured gDNA lies at the
background's density on an exon as anywhere, and what exceeds it is RNA, spliced or not. Until 2026-12-26 the row
counted in full (`w = 1`). In a public *Arabidopsis* library without strands (SRR633729, 2 million pairs) 1,736,774
fragments of RNA were counted then and 1,743,694 are now (0.8.3: 1,721,633).

- *What supports RNA* are the fragments spliced at those junctions, and the introns beyond. RNA left unspliced crosses
  the exon as densely as the introns beside it, so fragments no denser than the less dense of the two sides' introns
  need no splice. An intron too short to hold a fragment is empty whatever crosses it, and the fragments that lie over
  the exon's edge there show how dense that RNA is.
- *The other strand's RNA* is unspliced where that strand is open to RNA and has no exon, as where a gene's intron covers
  an exon of a gene on the other strand: one exonic region in eight of human chromosomes 21 and 22. It is as dense there
  as in the regions that bound the exonic block, the less dense of the two sides again, as far as the strand is open in
  them, and supports RNA to that density. Where it is open on neither side nothing bounds it, and nothing is concluded.
  Until then such RNA was held against the junctions of a strand that need not hold any, and an exon under it was
  assigned to gDNA whole.
- *An intron is not read so*, and neither is an edge between an intron and an exon. What lies there is unspliced whether
  it is RNA or gDNA. That few fragments are spliced across an intron shows that few molecules have lost it. This holds
  for a transcript that keeps the intron, and for RNA not yet spliced, as it does where there is no RNA. An intron is
  read against the library's gDNA background instead (§7.1).
- *Where it is not applied.* An annotated transcript of one exon has no junction, so nothing is concluded in a region
  that one covers, or at a cut that one crosses: the same transcript on both sides, not one that ends where another
  begins.
- Where both strands may hold RNA the slot takes the strand whose RNA is the better supported.

It is the only evidence of gDNA under a gene that needs no strands.

---

## 9i. The exons' own density law

Code: `calibrate._fit_gdna_hyperprior`, `landscape.fit_landscape`, `DensityLandscape.curves`. Gate:
`tests/calibration/test_exon_law.py`.

The landscape is a sum of one kernel a slot, `K_i(ρ) = P(k_i | ρE_i)` at unit mass, each at its weight (`DESIGN.md`
§7.1). In a captured library an exon's gDNA level is drawn from another population than an intron's, since probes are
laid on exons. So two laws are fitted: `P`, from everything but the exons, as before, and `P_x` from the exons, from
kernels that are each placed by the law they start from,

    K_i(ρ) → K_i(ρ)·P_0(ρ) / Σ_ρ K_i(ρ)·P_0(ρ)

with `P_0 = P` at the first refit, and the law by which the last refit read the exons from then on. This is one step of
EM for a mixing density. An exon whose count is small has a wide kernel and lands where `P_0` puts it. An exon whose
gDNA cannot lie under `P_0` keeps its own place, and once enough do, `P_x` has their level. How uncertain a count is
sets its weight and not its width.

*What neither law rules out.* To each law one object of complete ignorance is added, spread evenly over the grid, among
the `N` objects of the library that have room for a fragment. So every density keeps a chance, of about one in `N` for
all together, and the prior can weigh against one by `log N` nats and little more. The one object is counted among all
of these, and not among those that train the law. The exons that train `P_x` can be a handful: with 7.5 of them, by
weight, any density had a chance of one in eight, and in a library without strands a gene with 600 times the
background's density was assigned to gDNA whole.

*How far the exons have a law of their own.* Strands measure the gDNA on a library's exons as far as they keep their
information. Without them the exons that train `P_x` are those with fewer splices than their fragments predict, and in a
library that nobody captured some of these hold RNA that the aligner misplaced: nineteen exons on STAR's alignments of
the 5 % ladder library made a mode of the law, and it gave gDNA to exons with much RNA. Whether exons hold gDNA at a
level of their own is whether the library was captured (§7.4). So the exons are read by the mixture

    P_x  ←  { w·[P_0 + Σ_i w_i·K_i] + (1 − w)·N_x·P_o } / { w·[1 + Σ_i w_i] + (1 − w)·N_x },        w = i + (1 − i)·c, of §7.5

Each of the `N_x` exons with room for a fragment counts for the common law `P_o` as far as nobody captured the library,
whatever is known of it. As far as it was captured, it counts for its own place, `w_i ≤ 1` being how far its gDNA is
known (below). One that shows nothing counts for nothing there: EM brought to its end would have it repeat what the
others come to. `P_0` counts for one exon, so there is a law where none shows anything.

*Why the known exons are weighed against all of them.* Were `P_x` first made a law of its own and then mixed in at `w`,
a few exons that show little would be that law. In a drawn library of 60 expressed genes that keeps 62 % of its strands
(`i = 0.011`, `c = 0.055`) the strands of all exons weigh 0.1 to 0.3 of one exon together. Beside them lay one empty
exon. When that one received a fragment, four fifths of the exons' law were at the densities of RNA, because the first
solve leaves half of an exon's fragments to gDNA where nothing decides, and 5,823 to 7,885 fragments of other genes
moved, over twelve draws. Weighed so, 0.04 to 3.9 move, and another draw of the library moves 723. No number is chosen:
the unit is one exon on both sides. *What it does not do*: where capture is certain, `w = 1`, and no exon's gDNA is
known by a count, the little that weak strands show is still all there is. A chance `c` above 0.97 without such an exon
takes that. Held there by hand, the same library is 17,561 of 27,670 fragments off.

*Refused*: to count every exon once in `P_x`, for `P_0` as far as its gDNA is not known, which is EM stopped at each
refit. It withstands that case too (6,084 fragments off). But in a captured library without strands the exons whose RNA
is certified show nothing, and their many counts for `P_0` hide the captured level: gene error over 80 small panels goes
from 6,156,978 to 6,449,243 fragments, in the ladder's captured libraries without strands from 1,509,695 to 1,532,114,
and the false gDNA of the captured one with 0.1 % of gDNA from 4,836 to 14,006. *Refused*: `P_0` alone, as one exon,
against the known ones, without the common law's `N_x`, which moves up to 2,476.

`P_o` is the law of what holds gDNA in an uncaptured library whatever the genes do: `P`, with the genes' edges trained
beside the regions off the exons. In a compact genome the edges are most of what shows the gDNA's density: over 240
simulated ones they lower gene error from 1,341,899 to 809,841 fragments. Each region and edge trains it at the count
that is gDNA by its lock (§7.3), so RNA past the annotated ends does not enter it.

*What it costs.* The solve before the first fit has no law. Under much RNA it assigns some fragments to gDNA that the
strands cannot rule out, and those counts train `P_x` to expect more gDNA on exons than they hold. Each refit returns
part of them to RNA. So in a stranded library with little gDNA or none some thousand fragments too many are assigned to
gDNA (1,470 to 6,412 of 10 million in the ladder's four stranded libraries without gDNA), without an effect on the
genes.

The law counts as far as the strands keep their information. An uncaptured library of 40 exons holds 4,000 fragments of
gDNA beside some two million of RNA. Where 90, 80, 70 and 60 % of its fragments keep their strand it is assigned 4,140
to 5,097, 4,025 to 4,044, 4,040 to 4,047 and 5,675 to 10,398, over three draws
(`test_strands_kept_in_part_show_the_gdna_of_a_small_library`).

*Refused*: the chance of capture `c` alone in the place of `w` here. It takes that cost away, and false gDNA over 64
simulated libraries with next to none falls from 1,014,037 to 956,778 fragments. But where the boundaries show a capture
less surely than the strands do it reads captured gDNA as RNA. Over 24 mixtures of real captured RNA with real captured
DNA the misplaced gDNA rises from 2,375,712 to 2,442,525 fragments and the error between the genes from 796,416 to
802,162.

*What an exon shows.* Its weight is how far its gDNA is known otherwise than by the law, or the law would confirm what
it has assumed (`calibrate._SweepInputs.known`), times its reliability (`DESIGN.md` §7.1). It is known in full where no
spliced molecule certifies RNA (§9g) and either its fragments predict more splices than are seen (§9h) or a composition
reaches it that rests on some slot's count, such as an intron's against the background (`RegionBelief.counted`); and as
far as the strands keep their information, `i` of §7.5, where they alone are informative, the exon's own if one strand
may hold its RNA, or those that a neighbour's composition rests on. Where no fragment lies on it at all, that is a count
of no gDNA at any composition, and counts in full. The first kind bounds the exon's RNA and does not measure it.

*Refused: no training by strands.* In captured libraries they are what shows the gDNA of an expressed exon. Over the
ladder's ten with strands gene error was 953,475 fragments, for 934,576 with it (this and the next two on an earlier
build of 2026-12-28; the final version has 939,911). *Refused: no law of the exons' own.* Read by the law of everything
else, those ten libraries had a gene error of 1,818,685 fragments, and the eight captured ones without strands
14,261,296, for 1,509,405. One law fitted to the exons and everything else together gives 946,763 and 1,625,070, at
166,525 and 235,084 fragments more of transcript error.

*Where each is read.* An exon reads `P_x`, any slot off the exons `P`, and a boundary where the two meet `(P + P_x)/2`:
a fragment that crosses there lies in both, and either law may be its own.

---

## 10. The second pass's score

`second_pass.py` (`score_held_fragments`, `_combine_joint`, `placement_abundance`, `choose_hypotheses`). It ranks one
held fragment's enumerated candidates; it claims no composition.

    score(p, h) = π(p, h) × f(L_{p,h}) × s(p, h) × e(p)

`ρ(h)` is §2's reciprocal deposit, the bottleneck (minimum) of `sj_inv_length_sum` over a spliced hypothesis's implied
junctions or of `boundary_unspliced_inv_length_sum` over the interior boundaries the genomic hypothesis crosses where
the others jump — one deposit rule, one scale. On a one-placement record, `π(p, h) = ρ(h)` and `e(p) = 1`. `f` is RNA's
law for a hypothesis with an intron or annotated junction, else the all-fragment law; `s` the observed orientation's
probability under the hypothesis. Emissions (`f`, `s`, `e`) are applied in order, each skipped when flat-zero among
survivors (`TRAPS: an-all-zero-factor-is-inert`), then the joint path prior `π(p, h)` is evaluated over surviving
candidates `E_p` and the record is normalised once in logs with its maximum subtracted. One multinomial draw per
fragment in the buffer's canonical order from one RNG stream, evaluated on each record's own local `[0, 1]` prefix with
the last strictly positive candidate as upper-endpoint fallback; never keyed on content, which would draw identical
fragments identically and collapse a 60/40 posterior to 100/0.

**Certified RNA.** A placement whose observed intron resolves to an annotated junction (`Accumulator::sj_edge_id`, the
motif not ambiguous) is counted as spliced, so every path takes the RNA law and RNA's strand term — by the motif if the
aligner wrote one, else by its junctions' transcripts' strand (½ when both). `ρ`'s hard zero is the large-exposure limit
of `P(0 | λ, E) = e^{−λE}`.

**On a multi-placement record (§1.8)**, `e(p)` is the hit's sequence at the EM's prices (§16) at the library's own `ε`,
and `π(p, h)` places every path on one starts-per-base scale:
- **Unspliced path** (no observed annotated junction and no implied intron): `A_p`, the pass-one unique traffic where
  the placement's bare path deposits — the bottleneck of `boundary_unspliced_inv_length_sum` over crossed interior
  boundaries (tightened by any non-empty distinguishing range when the placement also has implied gap hypotheses), else
  `region_contained_count / contained_eff_length(ℓ, global_pmf)` in its one region, else 0 — floored at gDNA's `bulk`
  `ρ̂_b`.
- **Implied-intron path without observed annotated junction**: `ρ(h)` directly (never floored at `bulk`), scaled down
  within each placement whenever surviving paths sharing an implied junction `j` collectively exceed
  `sj_inv_length_sum[j]`, each path taking its tightest incident constraint.
- **Placement with observed annotated junction** (`A_p` = bottleneck of `sj_inv_length_sum` over observed annotated
  junctions, never floored at `bulk`): without implied gap hypotheses, `π(p, ∅) = A_p`; with implied gap hypotheses, a
  retained-gap path adds a conservative lower bound on `Σ 1/(L − 1)` from `boundary_spliced_count` using the longest
  available molecules in `POOL_RNA_SPLICED`, shared implied-junction budgets are applied, and the surviving gap paths
  are collectively capped in logs by `min(1, A_p / Σ_{h' ∈ E_p} ρ̃(p, h'))` (preserving within-placement ratios). If
  `A_p = 0` and no competing candidate carries measured traffic above the imputed `bulk` floor, the measured gap traffic
  remains beside the floor.
- **All-zero traffic fallback**: if every surviving candidate reads zero traffic (after falling back to raw gap traffic
  when all placements were capped to zero), each surviving placement carries equal prior weight split uniformly across
  its surviving hypotheses (`1 / |E_p|`), preventing path-count inflation.

**gDNA's floor** (`pass_one_bulk`). gDNA is one template at a uniform rate before capture and capture only enriches.
Pass one deposits a start only when its fragment is not held, a fraction `u_p`, so `A_p = k_p/S_p` estimates
`λ_p u_p`; over the intergenic regions the same estimator gives the bulk `ρ̂_b = Σk/ΣS ≈ ρ_G ū`. Every placement gDNA
can be at (none counted as spliced) reads `A_p ← max(A_p, ρ̂_b)`, so gDNA-only copies at or below the intergenic
mappability split evenly and an expressed copy keeps its traffic. The exact `k_p/(u_p S_p)` needs mappability.

---

## 11. The conserved frame — every component's shares of its objects at their capture efficiencies

`effective_length.conserved_cut_shares`, `capture_eff_length`, `capture_efficiency.fit_capture_reading`,
`priors.assemble_priors`, `effective_length.observable_cut_shares`. Under capture the EM divides each component — the
locus gDNA, each synthetic span, each transcript — by the sum over the objects its fragments deposit on of its CONSERVED
SHARE of the object times the object's capture efficiency:

    L_T = Σ_pieces S_T(p) · c_p + Σ_cuts M_T(k) · c_k

PIECES are the regions the template covers; between consecutive pieces is a CUT (a boundary or, in a spliced
template's coordinates, a junction). Objects and not bases, because the deposit rule gives a crossing fragment's unit
to the objects it crosses.

**The shares.** `S_T(p) = E_f[(ℓ_p − w + 1)₊]` (§1.3); `M_T(k)` is §3b's deposit summed over placements. With the cut
at 0 between pieces `a` (left) and `b` (right) and reach `near ≥ a`, `far ≥ b`, a placement with `x` bases left is
admissible iff `max(1, w − far) ≤ x ≤ min(w − 1, near)`, `w ≤ near + far`, and gives `[L_a(x) + L_b(w − x)]/w`:

    L_a(x) = x  (x ≤ a: an end slice, bounded by this cut)        L_a(x) = a/2  (x > a: runs through the piece)

**The closed form** (`_side_share`). The left inner sum with no far side is `(w−1)w/2` to `w = a+1`, `a w/2` to
`near+1`, `a(near+1)/2` beyond; the far side removes `(w−far−1)(w−far)/2` to `far+1+a` and `a(w−far)/2` beyond. Over
`f` up to `near + far` each segment is a difference of cumulative sums of `f`, `w f` and `f/w`: O(objects). The right
part is the mirror; a reach excluding its own piece is refused. Unbounded,
`M = ½E_f[min(a, w−1)] + ½E_f[min(b, w−1)]`, §3b's `A_mass` in expectation.

**Conservation and its capture approximation.** A placement crossing no cut gives its unit to its piece; one crossing
cuts gives its whole unit to cuts, so at unit prices (`c_p = c_k = 1`),
`Σ_p S_T(p) + Σ_k M_T(k) = Σ_w f(w)(L_T − w + 1)₊`, the fl-marginal length, exactly. A total never gates the
rule — a `1/K` split conserves the same sum (`TRAPS: conservation-misses-mis-attribution`) — so the gates are per
object against the reference accumulator (`tests/calibration/test_effective_length.py`, `test_capture_eff_length.py`).
Under heterogeneous capture, however, pricing each cut `k` by `M_T(k) c_k` is an **approximation**: capture's
covariance with a placement's deposit share across cuts is not conserved (issue #136). For example, at fixed fragment
length `w = 4` around a 2-bp piece between long flanks, each flanking cut has conserved share `M = 2.5` (two
single-cut starts plus ½ of the one shared start crossing both cuts). If only the shared start is captured `10×` while
the four single-cut starts have weight `1`, the true yield over those five starts is `10 + 4 = 14`, whereas each cut
reads crossing efficiency `(10 + 2) / 3 = 4` and conserved-share pricing returns `2 × 2.5 × 4 = 20`.

**The gDNA component** (`assemble_priors`). Reach `UNBOUNDED_REACH`; a boundary's share `M_e` is
`CalibrationResult.gdna_boundary_conserved_len`. Over the locus's regions and every boundary touching them, at the
count's overlap weights `ω`:

    gdna_eff_len = Σ_r ω_r S_r c_r + Σ_e ω_e M_e c_e,         gdna_count = Σ_r ω_r k_r + Σ_e ω_e k_e q_e

`q` (§3b) turning crossing counts into fragment counts. At every efficiency 1, for a locus owning its regions whole,
`Σ S_r + Σ M_e = L + ½E_f[min(a_L, w−1)] + ½E_f[min(a_R, w−1)]`: the starts whose fragments overlap the locus, each
once. The crossing support `E_f[w−1]` counts a start at every boundary its fragment crosses and would read the density
`ρ q̄`. The share is gDNA's own geometry, never the pooled `q` (`tests/calibration/test_priors.py`).

**Transcripts and synthetic spans** (`transcript_capture_eff_lengths`). Pieces and cuts come
from the annotation and the RNA law; a cut is a junction where its pieces are different exons with a region between.

    eff_em_t = fl_t · (Σ_p S_p c_p + Σ_k M_k c_k) / (Σ_p S_p + Σ_k M_k)

which conservation makes the sum itself wherever `fl_t` is unfloored; a transcript with no share (`den = 0`) keeps
`fl_t` (canonical uncaptured factor `1`).

**The junction, by conservation of bases** (`_junction_prices`). gDNA never deposits on a junction. With `c_lo`, `c_hi`
its low and high boundaries and `c_intron,lo`, `c_intron,hi` the intron pieces beside them, and capture additive over a
fragment's bases: a gDNA crossing of the low boundary holds the junction fragment's low-exon bases plus `w − x` intron
bases, one of the high boundary `x` intron bases plus its high-exon bases; on average each extra is half an intron
fragment. Capture saturates (a fragment binds its best probe part), so

    c_junction = min( max(c_lo + c_hi − ½(c_intron,lo + c_intron,hi), c_least),  max(C, c_exon,lo, c_exon,hi, c_lo, c_hi) )
    c_least    = min(c_exon,lo, c_exon,hi, c_lo, c_hi)

`C` the junction cap. Where each boundary reads its flanks' mean it is `½(c_exon,lo + c_exon,hi)`. An intron piece
too short for a gDNA fragment reads the boundary on its far side, so a one-region intron gives `½(c_lo + c_hi)`.
The sum goes to zero or below where the intron pieces are captured more than the exons' edges. A junction's fragment
lies in its two exons and holds no intron, so the sum is floored at `c_least`, the least-captured of the four objects
the junction touches: the floor scales with the field, and a place whose only cut is the junction keeps a finite
weight (`test_a_junction_is_priced_no_lower_than_the_least_object_it_touches`).

**The best part, where a placement leaves a cut's exons** (`_best_part`). A cut's own price is read from
gDNA's objects: a boundary inside an exon from the gDNA that crosses it, a junction from its two splice sites. Where
gDNA's fragment at such a cut runs out of the exon it runs on into the intron. RNA's runs across the junction into the
next exon, a placement gDNA does not have. Call a cut's HOME the exon it lies in, or the two exons a junction joins,
with `h_lo`, `h_hi` the home's bases either side of the cut and `near`, `far` the template's. A placement's deposit at
the cut depends only on its bases either side of it, so the cut's share `M` splits by where its placements go, each
part a share at other reaches:

    inside = M(h_lo, h_hi)          lo = M(near, h_hi) − inside          hi = M(h_lo, far) − inside
    both = M(near, far) − inside − lo − hi

`lo` holds the placements that leave the home at its low end alone, across the junction that ends it there; `hi` and
`both` likewise. A placement that leaves across a junction is RNA's crossing of that junction, and a fragment binds
its best single probe part. So with `c` the cut's own price and `x_lo`, `x_hi` the two junctions' CROSSING LEVELS,

    c_cut = c + [ lo·(x_lo − c)₊ + hi·(x_hi − c)₊ + both·(max(x_lo, x_hi) − c)₊ ] / M(near, far)

    x_junction = min( max(c_lo + c_hi − ½(c_intron,lo + c_intron,hi), c_least),  C )

A crossing level is the junction's price without its best-object term: conservation's sum up to the cap, what RNA's
crossing captures there as the library's junctions read it. The best object beside a junction is one gDNA object's own
reading, the largest of four, and prices the junction it lies beside; passed on, it would carry that one object's noise
to every cut within a fragment of it. A crossing level is never one already raised, so nothing is passed on twice. The
rule only raises: a template with no junction (the locus gDNA, a synthetic span, a single-exon transcript), a cut whose
placements all stay home, and one level everywhere keep `c` to the bit. The split is taken on the law the efficiencies
are read on (`g`, §14), which the excess is carried from. One placement at a time it is the place weight's rule (§15.2),
and `tests/calibration/test_capture_eff_length.py` gates the two against every placement of a template. What it assumes
without checking: that a placement across a junction captures at that junction's crossing level wherever it started.
Under probes tiled along the transcript every such placement does. Under a probe across the junction alone, a placement
that starts far from the junction holds less of the probe than the level implies, and the cut reads high. It also takes
the junction's level as read: a level the library does not hold (issue #1) is carried to the cuts beside it.

**The junction cap, from RNA's own split** (`fit_junction_cap`). The saturated level (below) is read from gDNA, and gDNA
never deposits on a junction. RNA crosses it. In this fit `S` and every efficiency are RNA's, `r` of *What RNA takes*, so
where RNA was captured in part the cap can lie below gDNA's level. In an exon region `A` RNA and gDNA are the same
placements under the same probes, so a transcript at rate `ρ_t` leaves `ρ_t S_t(A) c_A` contained fragments in `A` and
`ρ_t M_t(J) p_J` on a junction `J` priced `p_J`: the ratio is free of `ρ_t`. Over the transcripts using `J`, with `A`
covered by them alone and each object entering as the ruler enters it (§14.8),

    E[W_J] / E[m_J] = a_J / D_J,   a_J = mean_t [ M_t(J) + M'_t(J) (p_t,J − 1)_+ ],   D_J = Σ_{A beside J, its own} S(A) ĉ_A

over those transcripts `t`, in canonical uncaptured-baseline units (`baseline = 1`): `p_t,J` is the price the ruler
gives `t`'s cut at `J` (entering at `M_t(J) p_t,J` where `p_t,J ≤ 1`), the junction rule with the placements that leave
across the next junction at its crossing level where that is higher (the best part, above), and
`M'_t(J) = M_t(J)·S_J(g)/S_J(T_G)` the carried excess (`a_J = M(J) p_J` where nothing is carried and nothing leaves);
`W_J` is the junction's conserved spliced mass (`sj_conserved_mass`) and `m_J` calibration's unspliced RNA in those
regions (`count_rna_region`). As counts, with `a_J(C)` the term at cap `C`:

    W_J | W_J + m_J  ~  Binomial( q_J(C) ),        q_J(C) = a_J(C) / (a_J(C) + D_J)

    C = argmax_{C ≥ S}  Σ_J [ W_J log q_J(C) + m_J log(1 − q_J(C)) ]

over the junctions with a region of their own, a fragment in their footprint and a term the cap can move: their own
price (conservation's sum above `max(S, the best object beside)`), or the crossing level of a junction their placements
leave across (a sum above `S`). A junction's own price is constant in `C` below its best object and above its sum, and
concave in `log C` between, so the sum is not concave: it is maximised by an event sweep over a geometric grid from `S`
to the largest sum the fit reads (`CONSTANTS.calibration.junction_cap_grid_points`) and the first maximum is taken, so a
cap that the counts cannot distinguish from `S` is `S`. The cap is one-sided (`C ≥ S`), and with no enrichment above the
baseline (`gdna_capture_weight = 0` or `S ≤ 1`) it equals `S`. The shares are the ruler's own, carried to gDNA's table
as an efficiency is (§14), so the fit and the lengths it feeds state one model. *Approximations* (issues #8, #136):
- *Unweighted transcript average.* `a_J` averages the per-transcript junction terms unweighted rather than weighting by
  transcript expression `ρ_t`. For example, two transcripts sharing a common exon term `D_J = 10` with junction terms
  `1` and `9` at expression `9` and `1` give unweighted `q_J = 5 / 15 = 0.333`, whereas the expression-weighted ratio
  is `1.8 / 11.8 = 0.153`.
- *Non-independent junction trials.* A constitutive middle exon enters `D_J` (and `m_J`) for both its flanking
  junctions, so the summed per-junction binomial log-likelihoods share unspliced counts and form a composite
  pseudo-likelihood rather than independent trials.

**The efficiency** (`capture_efficiency.fit_capture_reading`). Before capture, gDNA is one physical template, uniform
along each reference sequence, so an object's gDNA density after capture, over the density of the uncaptured background,
is its capture efficiency. An object `o` is a region (its contained fragments) or a boundary (its crossing fragments),
with calibration's gDNA count `k_o`, gDNA opportunity `S_o`, unspliced fragments `m_o` and squared log error `e_o²` (§9g,
the read-out). §11b derives the reading of one object. Gate: `tests/calibration/test_capture_efficiency.py`.

*Supported counts* (`effective_counts`). An empty observation (`m_o = k_o = 0`) with `S_o > opportunity_floor` measures
zero whatever its error. A positive one needs a finite `e_o²` and `k_o ≤ m_o`, since calibration assigns to gDNA a share
of what it observed. Any other entry maps to `(0, 0)` and takes no part.

*How far gDNA's readings are measurements* (`calibrate._SweepInputs.capture_weight`, published as `readings_trusted`).
The readings are made from the gDNA that the solve assigned to each object. Where strands show the gDNA under RNA, that
count is a measurement. Where they do not, it is the solve's own estimate from the density of everything else. So a
reading is a measurement for the part

    w = i + (1 − i)·c

`i` is the part of its information that a fragment's strand keeps in this library (§7.5), and `c` the chance that the
exons are raised (§7.4). `w` is near 1 where strands are kept, `c` where there are none, and it moves with either
without a step. The same number weighs whatever else rests on gDNA that capture may have put on the exons: their own
gDNA law (§9i), the no-RNA hypothesis at an exon from which no splice is expected (§9g) and how far a missing splice
counts against RNA (§9h). A locked object above the background has a chance of its own, `C_j` of §7.3. The readings
themselves are taken in full. `w` weighs what RNA shows of them (below).

*The saturated level* (`_saturated_level`). `S` is the lower weighted median of the readings that the objects' own
assigned counts give, before the joint decision (§11b), each weighted by the RNA that capture is seen to have added
there, `(1 − 1/c_o)(1 − exp(−N_o))` of all of its RNA that fits one place, `N_o` the gDNA known to hold the object's
target bases, its own and its surroundings'. RNA is counted in fragments, and one gene can hold most of them, so the gene
with the most counts for no more than the next, and none sets the level alone. A gene is here a set of exons that touch or
that an annotated junction joins, with the boundaries at their edges: where one highly expressed RNA may lie. It carries
no information on probes, and no reading is shared across it.

**Was the library captured, and how was its RNA?** (`capture_eff_length.fit_capture_response`, `_weighing`, `_drift`,
`_pulled`, `captured_as_gdna`, `captured_as_rna`). A probe raises gDNA and RNA alike. So gDNA's readings that RNA does not
follow are no capture: they are RNA mistaken for gDNA, or gDNA that is uneven for another reason.

*What can be compared.* Two places show different amounts of RNA because capture differs, or because the transcripts do.
Only where exactly the same transcripts lie does the second reason fall away. Let `T(J)` be the set of annotated
transcripts that use the junction `J`. If `T(J₁) = T(J₂)`, every molecule that holds one holds the other, whatever the
isoforms' amounts `ρ_t` are. With `M_t(J)` the conserved share of `J` under RNA's length law and `r_J` the junction's
price in RNA's efficiencies,

    E[W_J] = Σ_{t∈T(J)} ρ_t M_t(J) r_J      ⟹      E[W_1]/E[W_2] = R·(r_1/r_2)

with `R` a mean of the transcripts' own ratios `M_t(J₁)/M_t(J₂)`, each at the weight `ρ_t M_t(J₂)`. Where these are one
number the amounts have cancelled. They are unless a transcript ends within a fragment of either junction. Of the
118,082 pairs of the whole human annotation, under the length law of a K562 library, 89 % have ratios that lie within a
thousandth of each other, and so have 78 % of the 18,814 pairs that hold a fragment there. For the others see below.

Of the junctions of one set, in their order along the genome, the first is compared with the second, the second with the
third, and so on, and only where the one lies wholly beyond the other: the nearer two places lie the more alike they
are. A junction between two others is in two pairs, whose evidence is not independent. So every junction counts for one
in all: a pair's log likelihood is multiplied by `1/(2 n₁) + 1/(2 n₂)`, with `n₁` and `n₂` the pairs that its two
junctions are in by the annotation, whatever they hold (`test_a_junction_without_a_fragment_is_a_neighbour_like_any`).
Compared two and two instead, a set of an odd number would leave out its last junction, which is another one if the
genome is read from its other end (`test_the_end_from_which_the_genome_is_read_does_not_matter`). Regions and boundaries
can hold the same transcripts too. Their unspliced fragments may be gDNA, and how many are is the question itself.
Spliced fragments at annotated junctions are RNA, but for the few of gDNA that an aligner splices, most of which the
mapper's settings and §16.4 and §16.5 keep out.

*Three hypotheses.* With `p` the junction's price by gDNA's readings (`cut_efficiencies` at the cap `S`) and
`t = log p / log S`, its part of the captured level's logarithm,

    0   left alone                 log r = 0
    1   captured as gDNA was       log r = log S·( t + (1 − β)(1 − t)·min(t, 1) )
    2   captured in part           log r = β·log p

each for one `β` in `[0, 1]`. Under the first of the two that hold capture RNA shares gDNA's contrast between captured
places and uncaptured ones: `t = 0` and `t = 1` keep their values at every `β`. The differences among captured places are
readings' errors for the part `1 − β`, and `r` is pulled towards the level. Below it the pull fades with the reading, so
`r` rises with `p` everywhere and has no step; above it what is beyond the level counts by `β`. The second is the share
of the enrichment that is left where RNA that met no probe was mixed in. It is a description and no law of the physics.

*One pair.* Given the `k = k₁ + k₂` spliced fragments of a pair (conserved masses, `sj_conserved_mass`),

    k₁ | k ~ BetaBinomial(k; p₁, ρ),     logit p₁ = log R + g·(x₁ − x₂) + log(r₁/r₂)

The pair's total carries no information on `β` and is conditioned on, so no small count needs a correction. `ρ`, the
correlation of a pair's fragments, is all else by which two such junctions differ: base composition, alignment and the
error of the readings. A deep pair's split varies by `√(p₁(1 − p₁)·ρ)`, so `√ρ` is its standard deviation as a part of the
largest that it could be. In logs that is `τ = 2√(ρ/(1 − ρ))` where both junctions expect as much, the form in which the
summary states it, and more where they do not. So the pairs whose readings lie furthest apart count as the least even, as
in real libraries, whose readings have errors. The price is a `β` that is understated where unevenness is a factor alike
at every pair: by 0.04 to 0.05 of 1 at `τ = 0.3`, by 0.1 at 0.5.

*Where the transcripts' ratios differ* the amounts do not cancel, and `R` is known only to lie between the least and the
largest of them, `a ≤ log R ≤ b`. Every value between is reached by some amounts. So RNA that was left alone may show
any log ratio from `a` to `b`, and RNA of which a hypothesis expects `x` more any from `a + x` to `b + x`. The two are
compared at the amounts that tell them apart least. There they expect the ends that face each other, which lie `|x| − (b
− a)` apart: `b` and `a + x` where `x` is above 0, `a` and `b + x` where it is below. Where the two ranges meet some
amounts explain both, and the pair is no evidence. The likelihood ratio of two beta-binomial laws of one `ρ` rises or
falls with `k₁` throughout, so these two ends are the least favourable pair (Huber 1965): whatever the amounts are, the
ratio of the wrong hypothesis to the right one is 1 at most in expectation. No amounts make evidence of nothing, for
capture or against it (`test_no_amounts_of_the_transcripts_make_evidence_of_nothing`). How well either explains the pair
is counted from the best that RNA left alone can do, `k₁/k₂` itself where that lies from `a` to `b`.

An example. Every gene has one expressed transcript and an unexpressed one, which ends 20 bases behind the last
junction. The one shows the junction before it and the last at 199 to 109.5 of its starts, the other at 199 to 20, so
`log R` lies between 0.60 and 2.30. The fragments of the expressed one alone, 1.8 to 1, show no capture. With the sum of
the two transcripts' shares for `R`, 398 to 129.5, half of them seem to have come to the last junction by capture.

*The pairs of one gene belong together, and no gene decides for the library.* In a panel that covers every gene evenly
the only contrasts are errors, as where one captured exon holds no gDNA fragment by chance, and a single gene with a
million fragments refutes its error with certainty. And in every library some genes hold RNA that the annotation does
not describe. So a gene `G` is one of three kinds. With `R_G(β, ρ)`, `A_G(ρ)` the likelihood of its pairs under the
hypothesis and as RNA that was left alone, and `R⁻_G` that with every reading turned round (`−log r` for `log r`),

    follows the readings           R_G
    the difference is an error     A_G
    of another kind                O_G = ½·∫₀¹ A_G(ρ′) d√ρ′ + ¼·R_G + ¼·R⁻_G

In the integral `A_G` has no drift: a gene whose unevenness is its own follows no slope of the library. `R_G`, `R⁻_G`
and `A_G` elsewhere have it. A gene is that of the annotation, and genes that share a junction are one. All its sets of
transcripts are of one kind, for one cause can make all of them: where a highly expressed gene's RNA is taken for gDNA
the readings of all its exons are made from it, and RNA follows them at every set. A probe may capture one part of a
gene alone. Then the readings differ between its parts, and RNA follows them there. So the first kind means that a
gene's readings are right, not that all of it was captured.

A gene of another kind has an unevenness of its own, any as likely as another. Or its RNA differs by as much as the
readings do, but as often against them as with them: where a transcript that the annotation lacks begins between two
junctions, their RNA differs for a reason that knows nothing of the readings, and among many such genes some lie as the
readings do. With `m` the share of errors and `e` that of genes of another kind,

    L_0(β, ρ) = max_e Π_G [ (1 − e)·A_G + e·O_G ]
    L_h(β, ρ) = ∫₀¹ 2(1 − m)·max_e Π_G [ (1 − e)·((1 − m)·R_G + m·A_G) + e·O_G ] dm,            h = 1, 2

The density `2(1 − m)` vanishes where every difference is an error, for RNA that ignores all of them was left alone. `e`
is no evidence for either side and is the likeliest one under each. The integral over `m` is compiled
(`mixed_log_likelihood`): at each `m` the best `e` is the root of a concave sum, found by Newton's method within a
bracket.

*What one gene can do.* Both bounds hold at every `β`, `ρ`, `e` and drift, whatever the counts are.

- *Against capture.* Of the genes let `n` be less likely as they were read than as RNA left alone. There the factor of
  `L_h` is at least `m` times that of `L_0` at the same `e`, and elsewhere at least that factor itself. So `L_h ≥
  L_0·∫₀¹ 2(1 − m)·mⁿ dm = 2·L_0/((n + 1)(n + 2))`. At any one `β` one such gene is evidence against capture at three to
  one, ten at 66 to one.
- *For capture.* Take `e′ = 1 − (1 − e)·m` for `e` in `L_0`. Since `O_G ≥ ¼R_G`, every factor is then at least a quarter
  of that of `L_h`. So `L_h ≤ 4ᴺ·L_0` over `N` genes. One gene alone gives `∫₀¹ 2(1 − m)(4 − 3m) dm = 3` at most: at any
  one `β` it is evidence for capture at three to one, as it is against it.

So capture shows only where RNA follows the readings at several genes. Genes of a million fragments each that follow in
full are evidence for it at 2 to 1 where there is one, at 26 to 1 where there are three and at 290 to 1 where there are
five. Genes that refute are evidence against it at 2, 10 and 21 to 1.

*The drift* `g`. `x` is how far along its transcripts a junction lies towards their 3' ends. RNA that breaks at random
and is then selected by its tail survives to a distance `d` from it with probability `exp(−λd)`, so the log of the
coverage is a straight line along every transcript, with one slope for the library, or with none. The slope is the
median of those that the pairs show by themselves,

    ( log((k₁ + ½)/(k₂ + ½)) − log R ) / (x₁ − x₂)

each at what its fragments are worth at the unevenness in question, `k/(1 + (k − 1)ρ)`, and by half at either end where
`log R` is known within a range alone (`_drift`). Both hypotheses are weighed at that slope and at none, and each has
the likelier. So what a drift explains is no evidence for capture, capture is not taken for a drift, and the two bounds
above hold with the drift too.

*Why the median.* Genes of another kind pull at a slope that is fitted to all pairs, and what it then leaves of the
drift RNA and false readings share. One gene whose junctions lie 100,000 bases apart sets a fitted slope by itself, for
a single fragment there makes any steep one all but impossible. Neither moves a median by more than its own share in it.
In 252 drawn uncaptured libraries of 100 to 3,000 genes, of which 5 to 30 % are badly described, coverage rises by 0.5
to 2.5 a kilobase and the readings with it. All but two of them have less than 0.6 nats for capture, and none more than
2.6 (`test_badly_described_genes_do_not_hide_a_drift`, `test_a_gene_whose_junctions_lie_far_apart_does_not_decide`).

Without a drift false readings, which are made from RNA and rise with it, are followed. A real poly-A library without
capture or DNA, thinned as if fragments survived 500, 800, 1,500, 3,000 and 6,000 bases from the tail, has a chance of
capture under 0.001 each time. With no drift allowed for it is 0.54 at 1,500 bases.

*What is known before the pairs.* `√ρ` is unknown under every hypothesis and is integrated out, uniform on `[0, 1]`, so a
handful of pairs is never taken for certain. What `β` may be decides what the pairs can show:

- *Captured as gDNA was.* That captured places differ by the readings' errors alone, `β = 0`, is as likely as not. For the
  rest `β` is uniform. The point is what a density cannot replace: in a panel that covers its genes evenly neighbours'
  readings differ by a few per cent of error, and under a density alone the RNA, which does not follow errors, counts
  against capture, the more the deeper the library.
- *Captured in part.* At `β = 0` the RNA was left alone, so the density has to vanish there: `2β`, the simplest that does.
  Under an even one RNA that ignores the readings altogether would still leave odds of `σ√(π/2)`, `σ` the error of `β`,
  which fall only as the root of the number of pairs, where under `2β` they are `2σ²` and fall as the number itself (a
  prior that is not local to the null, Johnson and Rossell 2010).
- *Left alone.* RNA that was left alone has a `β` only as the size of what its genes of another kind differ by (`O_G`).
  That may as well be next to nothing, so beside the second form its density is even. It matters where the annotation
  describes many genes badly. `L_0` and `L_2` are then both largest near `β = 0`, where they are one, and the odds are
  `2σ√(2/π)`: they still fall, as the root of the number of pairs. With `2β` for both they would not fall at all. RNA
  that ignored every reading, a tenth of its genes described badly, was evidence against capture at 1.8 nats among 100
  genes and at 1.2 among 10,000 so, where it is at 2.0 and 4.4.

With `π_h` what was known of `β` if RNA was captured so, `π₁⁰ = π₁` and `dπ₂⁰ = dβ` the same if it was left alone, and the
two ways of capture as likely as each other,

    E = log [ Σ_h ∫∫ L_h dπ_h(β) d√ρ ] − log [ Σ_h ∫∫ L_0 dπ_h⁰(β) d√ρ ],        h = 1, 2

Each integral is Gauss's over the part of the range that holds the likelihood (`numeric.likelihood_range`). Over `β`
that part is first taken from the binomial's estimate, and laid on the likelihood itself where it cuts that off
(`integrate_near`). Both hypotheses are summed over the same nodes, so what a node misses it misses for both. Against
six times as many nodes the evidence of 480 drawn libraries is right to 0.13 nats wherever it is below 14. A hypothesis
more than 14 nats below the other is cut off where the other is, so evidence beyond that is less exact, by 0.9 nats at
most, where no chance depends on it any more. The two bounds hold at every node. The two densities of the second form
can at most double what shows for capture, so that one gene by itself is evidence for it at six to one at most. What
shows against it they can raise beyond the bound where RNA follows a very small share of the readings, and there is next
to nothing to apply there.

*The chance that the library was captured.* The other evidence is that of the exons. `c` of §7.4 is `K/(K + U)`, with
`K` and `U` how well captured gDNA and other reasons explain them. Where the readings are capture `K` holds. Where they
are not, there are two cases. Nobody captured the library, and `U` holds. Or it was captured and holds next to no gDNA,
so that the readings were made from RNA, as in SEQC2's captured RNA without DNA. There the exons may be raised or not.
How often each is so no library can show, so each case is taken to be as likely as its alternative. The exons then weigh

    K / (¼·K + ¾·U) = c / (¼·c + ¾·(1 − c))

for capture: four to one at most, and against it where few are raised. RNA shows it where RNA follows the readings.
Where RNA does not follow them there are again two cases, as likely as each other. The readings are no capture. Or they
are, and the panel covers its genes evenly, as one of a whole exome does: then the readings differ within a gene by
their errors alone, and RNA is alike on both sides whatever was captured. So

    P/(1 − P) = c/(¼·c + ¾·(1 − c)) · ½·( 1 + exp( min(E, w·E) ) )

*Why RNA's evidence for capture counts for the part `w`, and its evidence against in full.* Without strands the gDNA
that the solve assigns to an exon is what it leaves over from the RNA there. RNA then follows the reading that was made
from it, captured or not, so that it follows shows capture only as far as the reading is a measurement. Where it does
not follow there is no such cause. A public library of fission yeast that was never captured, read without its strands,
has 10.4 nats for capture. At `w` = 0.001 its chance is 0.001.

*Why `w` is no power on the readings.* It was one until 2026-12-27: every efficiency was raised to `w` before the RNA
was looked at, and stayed so when RNA had shown capture for certain. A captured library that keeps a quarter of its
strands' information was corrected with the fourth root of its enrichments. Over eight real captured libraries whose
strands were weakened to a rate of 0.75, gene error was 771,590 fragments and misplaced gDNA 1,866,862. They are 492,899
and 1,222,746 now, and 640,861 and 1,646,744 in 0.8.3. Doubt about a measurement is not a smaller measurement.

*Why RNA refutes capture at two to one and no more.* It could at any odds until 2026-12-28. In a captured library of
FFPE lung tissue (Twist's core exome, 34 % DNA among the unspliced fragments of its exons) most exons hold a fragment of
DNA or none, so the readings differ from exon to exon by chance. RNA does not follow them, at −12 nats, and the whole
capture was refused. The EM then spread the locus's gDNA over its introns, where there is none, and counted 35 % of the
DNA on the exons as RNA. With the bound it is 13 %. What a refused reading does to the isoforms is no reason for more:
RNA's own efficiencies follow the readings only as far as RNA does (below).

*Why raised exons weigh no more than four to one.* That a library was captured does not show that its readings are. At
their own odds, `c/(1 − c)`, raised exons overrule the RNA that refutes the readings. On STAR's alignments of the
benchmark's captured libraries without gDNA the saturated level is then read as 370,000 and 4,000,000 times the
background, and transcript error rises from 822,972 fragments to 888,291 with strands and from 905,995 to 1,173,778
without. With both bounds, and RNA corrected only as far as it shows itself (below), it is 822,035 and 923,724.

*What gDNA takes.* Every reading, and the saturated level, is raised to `P`. Nothing is decided: a chance of a half
applies half of every logarithm.

*What RNA takes.* With `g` gDNA's efficiency at a place after that, `log S` likewise, `t = log g/log S`, `f_h` the mean
of `1 − m` under each hypothesis, the part of the genes that follow, and `β̂_h` the mean of `β` there,

    log r = a·log S·( t + (1 − β̂₁)(1 − t)·min(t, 1) ) + (1 − a)·b·log g,
    a = f₁·B₁/(1 + B₁),        b = f₂·β̂₂·B₂/(1 + B₂)

`B_h` is the odds of either way against RNA that was left alone. RNA was captured as gDNA was at the part of the genes
that follow, and in part for the rest, each as far as it explains them better than having been left alone. Until
2026-12-28 `b` had no such factor, because `P` held it: RNA that refuted the readings refused them for gDNA too. Now
that its refusal is bounded RNA has to answer for itself. Without the factor two sequenced replicates of SEQC2's
captured RNA, which holds next to no gDNA, differed by 752,101 fragments in their transcripts. With it they differ by
582,600, and in 0.8.3 it was 3,115,757. What RNA takes then rises with the part of it that was captured. It still moves
with the draw of the reads, by 0.07 to 0.15 over eight draws each of real mixtures with 44, 48 and 52 % captured RNA.
And it falls where the readings rest on few fragments and are more often wrong: the RNA of one captured library of VCaP
takes 0.93 of the logarithm at 19.5 million read pairs and 0.30 in a tenth of them. How far it is right can be seen
where captured and uncaptured RNA of one pool were mixed. The two, each read alone, give the contrast between covered
and uncovered genes that RNA has in the mixture, as a share of the logarithm of gDNA's: the column *mixed* of the table
below, beside *taken*. The two agree where next to none or all of the RNA was captured. Between, RNA takes more than the
mixing gives.

*Why one chance for both.* gDNA and RNA were in one tube. Where gDNA alone is called captured, unspliced RNA that piles up
on a captured exon looks like it, and is counted as gDNA.

*Why not weigh the two forms against each other?* The pairs measure differences within a gene. On a panel with one probe
for each target a share of 0.92 of every logarithm fits them a few nats better, and it takes the captured level from 766
to 477, which no pair has shown to be false. The level is measured by gDNA, so it stands unless RNA refutes it.

What was tried instead, and what it did, is in `DESIGN.md` §7.2, statement 7.

*Where they go.* The transcripts' lengths, the junction cap below and a multimapper's place weights (§15.2) read `r`.
The locus gDNA length and the locus prior read `g`. An unspliced fragment that both could have left lies at one place
`x` for both, and there capture gives them different weight. The transcripts share theirs, which cancels among them, so
gDNA's term carries the ratio (`GdnaPlaceWeights`):

    log w_G(x) − log w_R(x),     w_G(x) = Σ_o m_o(x) g_o,     w_R(x) = Σ_o m_o(x) r_o

`m_o(x)` the deposit rule's masses (§3b).

*What real libraries show.* SEQC2's captured RNA and DNA in uncaptured RNA of the same pool and K562's DNA, 18 % DNA, by
the part of the RNA that is captured (1.2 to 4 million read pairs on four chromosomes). `c` is the chance that the
exons are raised (§7.4), and the evidence of the RNA is in nats. *Taken* is the part of the logarithm of gDNA's
level that RNA gets, `a + (1 − a)·b`. *Mixed* is what it has by the mixing: the contrast between covered and
uncovered genes that the captured and the uncaptured RNA, each read alone, give together.

| captured RNA | pairs | `c` | RNA | `P` | `a` | `β̂₁` | `f₂·β̂₂` | taken | mixed | gDNA's level after `P` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 % | 6,159 | 0.001 | −4.4 | under 0.001 | – | – | – | – | – | 1.0× |
| 10 % | 6,120 | 0.003 | −2.0 | 0.002 | – | – | – | – | – | 1.0× |
| 20 % | 6,059 | 1 | 8.8 | certain | 0.14 | 0.81 ± 0.11 | 0.16 | 0.28 | 0.23 | 8.5× |
| 30 % | 6,021 | 1 | 19.6 | certain | 0.19 | 0.88 ± 0.08 | 0.21 | 0.36 | 0.28 | 15× |
| 40 % | 5,946 | 1 | 42.1 | certain | 0.29 | 0.86 ± 0.08 | 0.33 | 0.52 | 0.32 | 23× |
| 60 % | 5,683 | 1 | 70.0 | certain | 0.46 | 0.91 ± 0.06 | 0.43 | 0.69 | 0.40 | 50× |
| 80 % | 5,223 | 1 | 108.4 | certain | 0.67 | 0.93 ± 0.05 | 0.59 | 0.86 | 0.52 | 99× |
| 100 % | 3,254 | 1 | 95.7 | certain | 0.88 | 0.89 ± 0.06 | 0.73 | 0.97 | 0.88 | 316× |

*What it cannot do.*
- `a` and `β̂` are one number each for a library. Where RNA uses up its probes the highly expressed genes respond less
  than the others, and where only some genes are covered the others share their number.
- Without two neighbouring junctions of the same transcripts, or without a spliced fragment, RNA is uninformative.
- A panel of a few genes has few sets, and each alone counts at a few to one. It is left near what the exons show, four
  to one at most, or is read as uncaptured (`DESIGN.md` §7.2, statement 7).
- A panel that covers its genes evenly has no contrast within a gene but by error, and RNA, which does not follow the
  errors, refutes the readings at two to one. Its gDNA is then corrected by two thirds of every logarithm where the
  exons show the capture for certain, and its RNA hardly at all. Within a gene that was captured evenly there is nothing
  to correct.
- Captured RNA without gDNA has false readings alone. The more genes a library has the surer its RNA shows that it was
  captured, and then these are applied (`MANUAL.md`, captured libraries).
- Real RNA is higher at the first and last junctions of its transcripts than a straight line gives. False readings with
  the same pattern would be followed. None of the real libraries above shows it.
- The same holds for false readings that rise with the RNA of a junction itself, wherever that RNA is uneven, and the
  more genes there are the surer. Among 30,000 drawn uncaptured genes with `τ = 0.3` and false readings at 2 % of the
  junctions, the likelier the more RNA a junction holds, RNA is evidence for capture at 29.5 and 29.9 nats. No real
  library shows it. The deepest one without capture, 81 million pairs of K562, has evidence against capture, −3.7 nats.

Gates: `tests/calibration/test_capture_response.py`, `tests/test_rna_capture_response.py`.

Every region and boundary publishes gDNA's efficiency in units of the uncaptured background. Where none is above 1 the
weight is published as 0, and `S` as 1.

**The physical intergenic bulk** (`gdna_bulk_density`). Decoupled from capture inference:
`B_ig = (K_ig + ½) / E_ig` (`None` when `E_ig = 0` or `K_ig < ½`), serving strictly as the intergenic background rate
for multimappers (§15.3). Publishing efficiencies, saturation and `junction_capture_cap` on one shared
`1`-off-probes scale preserves exact EM invariance (issue #34).

**Where the rule is exact.** For gDNA under any capture physics; for another component on the objects where its
fragments are gDNA's — contained pieces and cuts away from junctions, exon edges and template ends. Near an edge or end
its fragments splice or stop where gDNA's run on. A splice is read from the junction's crossing level (the best part),
a reading and not a measurement; a template's end is not read, and a probe captures in genomic coordinates on gDNA but
transcript coordinates on cDNA (issue #33).

---

## 11b. An object read with its surroundings

Code: `capture_efficiency.py`, `native/capture_places.h`, `gdna_density.reference_rates`. Gates:
`tests/calibration/test_capture_efficiency.py`, `tests/calibration/test_capture_places.py`,
`tests/calibration/test_exons_decide_together.py`.

A probe captures fragments. Where the probes lie is not known, and a design may probe one exon of a gene of a hundred,
every exon of a small one, or an intron. What is known is reach: a fragment is captured by the target bases it holds, so
two objects whose fragments can hold the same base are captured alike as far as they do. Nothing else is assumed. How
often two exons farther apart are captured alike differs from design to design, and is estimated from the library (*The
exons are decided jointly*, below).

**The uncaptured mean.** `μ_o = ρ_r S_o`, with `ρ_r` the uncaptured gDNA rate on the object's own reference sequence,
read from that sequence alone (`reference_rates`). A cell holds thousands of mitochondrial genomes, and in the K562
libraries that genome's intergenic sequence stands 3,000 to 75,000 times above the nuclear background, as its genes do,
with no probe near. Over the reference's intergenic regions `ρ_r` is §7's one-sided root at the library law's size `1/ψ`
(§7.1), and `½/E_r` where their opportunity `E_r` holds no fragment. How far an uncaptured object lies from its mean is
that law's `ψ` on every reference. A reference with no intergenic sequence is read on its other objects none of whose
fragments can hold a target base. One with neither, a spike-in that is exon from end to end, carries no information on
its uncaptured gDNA: its objects read 1 and take no part in the fit. And a library whose intergenic regions hold no
fragment at all is read as if they held half a fragment together, so the first one that lies there changes little.

*What it leaves.* A rate's error is common to every object of its reference, and the reading counts it as each object's
own. So a sequence whose rate is read from a handful of fragments can be read high as a whole. In simulated uncaptured
libraries of 120 genes beside a small genome of 30 or 300 copies, about one draw in a hundred is read as captured with
strands, at most at 1.1×, and none of 960 without. Giving a sequence its own rate only where it leaves the library's was
worse on an earlier build: that genome's exons reached 165×. Adding to `ψ` what the reference's own `n_r` fragments leave
unknown of its rate, `1/(n_r + ½)`, changed nothing over 596 libraries.

**What a fragment can hold.** A *target* base is an annotated exon base. For object `o`, let `t_o(x)` be the chance that
one of its fragments, with a length drawn from the gDNA law `f`, holds target base `x`. A region's fragments are the
contained ones and a boundary's the crossing ones. Two objects share a base when both can hold it. What the other
objects' fragments show at a base drawn from `o`'s fragments is

    K_o = Σ_x t_o(x) Σ_{j≠o} u_j·k_j·t_j(x) / Σ_x t_o(x)

and `M0_o`, `MT_o` are the same sum for the background's expected count `μ_j` and for `μ_j·T_j`. The conserved share `u`
is 1 for a region and the boundary's own share otherwise (§11). Reach is not a parameter: it ends where `f` does. The
sums are exact in `f`, and cost one pass over the bases.

**How much target a fragment holds.** Capture rises with the number of target bases that a probe can bind, up to a full
bait of `b` bases:

    T_o = E[min(target bases held, b)]/b        efficiency_o = 1 + c·T_o

**What a count is worth.** The solve states `k` with a log error `e`, which has the strands' scatter in it (§6c).
The log of a Poisson count has variance `1/k`, so `k` known to `e` weighs as the `1/(1/k + e²)` fragments that would
leave the same error. Where a place's level is read, `k` and `μ` are therefore both scaled by `1/(1 + k e²)`, and `K`,
`M0` and `MT` by `1/(1 + K E²)`, `E` the mean error of `K`'s fragments. So 100 fragments known to 0.5 weigh as 3.8, and
ten neighbours that share an error are no more certain than one: their errors are not averaged down as independent ones
would be, because the solve carries a level from one object to the next. `N_o`, the gDNA known to hold `o`'s target
bases, is `k` and `K` so scaled, added.

*The six numbers below are not fitted so*, as far as a library keeps its strands. The weight falls with the count itself
and with the RNA beside it: an object without a fragment is known to hold no gDNA, and the gDNA of one that holds some
is known the less precisely the more RNA it holds. So a population of places captured alike looks like one where those
with little RNA are captured and those with much are not. Where strands measure the counts the six numbers are therefore
fitted to them as assigned, `e = 0`. Where none do, a count under RNA is no measurement, and only its error shows that.
Between them they are fitted at `(1 − i)·e²`, `i` of §7.5 (`in_full`;
`test_the_numbers_are_fitted_to_the_assigned_counts_where_the_strands_are_informative`).

*An assigned count is a mean.* `k` is a share of an object's fragments and need not be whole, and no object holds a part
of a fragment. One of 0.4 is one fragment four times in ten and none otherwise. So wherever a law of counts `P` is
evaluated at an assigned `k` with `j ≤ k < j + 1`, it gives `(j + 1 − k)·P(j) + (k − j)·P(j + 1)` (`log_assigned`). A law
of parts of fragments does not exist, and its formula at such counts does not sum to 1: read through it, a few
hundredths of a fragment on every exon were evidence for capture on all of them.

**The likelihood.** A place is captured with probability `π`, at a level `c` that is Gamma with mean `X` and relative
variance `V`. An object shares the capture of what surrounds it with the chance `q`, and then the part `ν` of `V` is
common to them and the rest, `φ = V − ν`, its own. Otherwise it is captured, or not, by itself, as an exon that a probe
covers in part may be, or an intron that holds one. How alike the library's captured places are carries no information
on such an object, so only the mean of its level is taken as known: its law is the exponential of mean `X`, whose
relative variance is 1. The uncaptured mean varies from place to place by the relative variance `ψ` above, and `V` holds
whatever varies under capture. With `NB(m, v)` a count whose Poisson mean varies about `m` by the variance `v`, `L = M0
+ X·MT` and `g = P(captured | K_o)`,

    K_o ~ (1 − π)·NB(M0, ψM0²) + π·NB(L, ψM0² + ν(X·MT)²)

    k_o ~ [q(1 − g) + (1 − q)(1 − π)]·NB(μ, ψμ²)
          + q·g·NB(μ(1 + c̄T), ψμ² + (ν̄ + φ)(c̄T·μ)²)
          + (1 − q)·π·NB(μ(1 + XT), ψμ² + (XT·μ)²)

`c̄` is the level to expect at the object given what surrounds it, and `ν̄` how far off that may still be. They are what
`K` leaves of the common level: the peak in `log c` of the prior and of `K`'s Poisson likelihood of mean `M0 + c·MT`,
counted at the share `κ` of its scatter that is counting, and one over the information there,

    (1 − c̄/X) + νκ(K·s − c̄·MT) = 0,     s = c̄·MT/(M0 + c̄·MT),     κ = L/(L + ψM0²),     ν̄ = ν/(1 + νκK·s²)

With nothing around, `K = M0 = MT = 0` and an object is read by itself, captured with the chance `π`. The three ways are
kept apart because a high count is evidence for a different level where the surroundings hold little gDNA than where
they hold much: an exon probed by itself takes the library's level, not that of a neighbour it does not share. The six
numbers `(X, V, ν/V, q, π, b)` maximise

    Σ_o w_o [ log P(K_o) + log P(k_o | K_o) ]

over the objects with `T_o > 0`, `w_o` the object's conserved share (L-BFGS-B on the analytic gradient; `b` is piecewise
smooth, with a kink at every whole base, and its slope is taken from the right).

*Both terms.* `log P(k_o | K_o)` measures how well its surroundings predict an object, and `log P(K_o)` how likely the
surroundings are themselves. Only the second shows how many of the library's places are captured, since the first
carries no information on that wherever the surroundings are clear. Without it `π` is left to the few objects that
nothing around explains. In simulated genomes where a gene of a hundred exons has one probe it then reads anything from
0 to 0.46 over eight draws, and 0.055 on each of them with it. A panel's thinly covered exons are read by that number:
over 58 simulated stranded captured libraries, leaving the term out costs 188,638 fragments of gene error and 790,047 of
transcript error. Two separate shares, one for the surroundings and one for an object captured by itself, gain nothing:
over 35 libraries of ordinary depth gene error rises by 5,517 fragments and transcript error by 54,122.

The sum is a composite likelihood: an object's fragments also count in its neighbours' surroundings. That leaves the
fitted numbers consistent and makes their curvature too sharp, and no standard error is read from it. It is also rough
where fragments are few, because `K` is a sum of parts of fragments, and the negative binomial's formula at such counts
does not sum to 1.

*Where it starts.* The same excess can be a few places captured much or many captured a little, and each can be a peak.
The excess itself is known: what the objects above their mean hold beyond it, `S` times what the background expects of
all. A level `c` stands at the odds `S/c` of a captured place, which give an excess of `S·c/(S + c)`, nearly the whole
where `c` is high. The fit looks along that line, at levels an octave apart, from the highest that any object's count
implies down to where all places but one are captured, with the bait at one base, where any base of the target catches a
fragment whole. Below `c = S` the line cannot hold the excess, but peaks are found there too. It climbs from every peak
of the line, and the highest end stands (`test_the_fit_ends_at_the_highest_peak`). Neither end of the line is set by
hand.

It can still miss a higher peak. On 4 of 423 saved simulated libraries the fit ends more than one unit of log likelihood
below the best of twelve other searches, 2.5 at the worst, and three of the four are libraries of the small test
chromosome. An earlier form of the search missed more, and the higher ends gave no better reading: on thirteen captured
libraries compared with their truth, the captured exons lay 0.23 doublings from it either way.

*How it climbs.* `b` is climbed as a share of the longest fragment. In its log the slope all but vanishes at one base, and
the fit would stay there in a library of short exons, where a fragment inside an exon holds more of it than one across its
end, and would read such an exon at two thirds of its level
(`test_a_bait_of_one_base_is_left_where_a_longer_one_explains_more`). The slope jumps where `b` passes a whole base, since
how much of a short exon a fragment can hold is a count of bases. A climb that crosses such a jump carries a wrong picture
of the curvature with it and can stop far from the top, and one long step can take it to a lower peak at a long bait. So
the climbs hold `b` where it is and let it go in turn, each from where the last one ended, until letting it go gains
nothing (`test_a_climb_that_stops_early_is_taken_up_again`,
`test_the_other_numbers_are_at_their_best_beside_the_bait_the_fit_ends_at`). With `b` free from the first step 15 of the
423 end more than one unit short, 395 at the worst.

*What a long bait means.* Where exons are longer than a fragment, a longer bait at a higher level gives the same `1 +
c·T`: with every second long exon tiled, a bait of 1 base at a level of 379 and one of 320 at 726 read the objects 0.03
doublings apart, and lie 0.25 and 0.24 from the truth (`test_a_long_bait_and_a_short_one_read_the_same`). Where they are
shorter the two part, and the counts decide. *The shares stop one object short.* `π` and `q` stay at least `1/(n + 1)`
away from 0 and from 1, `n = Σ_o w_o` the library's objects: less than one of them cannot be distinguished from none.
Nearer the end the first object that differs is all but ruled out, its likelihood falls off steeply, and a climb that
steps there stops at the foot of that fall (`test_one_exon_that_contradicts_its_surroundings_does_not_stop_the_climb`).

*The level's spread is at most 1.* The Gamma's density goes as `c^(1/V − 1)` toward zero: past `V = 1` it is infinite
there, the likeliest captured level is none at all, and "captured" would describe the uncaptured. `V = 1` is the
exponential, the law that assumes a level's mean and nothing more.

**Off the target.** A probe may lie where no exon is annotated. An object whose fragments can hold no target base, such
as an intron away from its exons, has nothing around it, and how much of a bait its fragments fill is not known. It is
read by itself, at `T = 1`, and takes no part in the fit. How many of the exons are captured carries no information on
it: its chance of being captured is not `π` but the run setting `calibration.intron_departure_prior`, 0.01. Read at `π`,
a panel that probes every exon would call an intron with one stray fragment captured
(`test_an_intron_is_not_captured_because_the_exons_are`). The `ε` a library's strands measure (§7.2) is not used,
because it also rises where sparse introns are misread, which is no evidence of probes. On the VCaP mixture it is 0.988,
and at that chance 3,363 of the 10,965 objects off the exons of a simulated tiled panel would read captured, against
none at 0.01.

**The reading.** Given that `o` is captured, as what surrounds it is or by itself, its efficiency is the Gamma that the
level's law and its own count leave,

    shape  m²/v + k,     rate  (m/v + 1)·μ,        m, v the mean and the variance of that way's NB above

With `p₁`, `p₂` the posterior probabilities of the two ways, the reading is the median of `(1 − p₁ − p₂)·δ_1 + p₁·Gamma₁ +
p₂·Gamma₂`: exactly 1 where being captured is the less likely, never under 1, and otherwise found by Newton's steps inside
the bracket of the two Gammas' own quantiles. The median is the value that minimises the expected absolute error, which is
the error Rigel is scored on.

**The level from what is certain, the decision from what is assigned.** A place's level and the odds between the two
ways of being captured come from the counts at what they are worth. Whether an object is captured at all is decided on
the counts as assigned, because that is the count the EM's prior holds it to: an exon that is assigned ten gDNA
fragments where the background expects one needs a length that explains ten. So with `p` read from the counts at their
worth and `p°` from the counts as assigned, the two ways are held at

    p_j · (p°₁ + p°₂)/(p₁ + p₂)

Deciding between the two ways on the assigned counts too would leave the exons with the most RNA to their own uncertain
count: in a tiled panel such an exon is assigned a little more or less than the level around it, is taken for captured
by itself, and reads up to twofold off.

**The exons are decided jointly.** That holds for an object that shows its gDNA. In a highly expressed exon the RNA
masks it: the solve presumes most exons to be uncaptured, so where the strands cannot show otherwise it assigns to gDNA
what an uncaptured exon would hold. On the highly expressed captured exons of small tiled panels it assigns 0.1
fragments to gDNA where 4 to 14 of gDNA lie, to a log error of 0.8. Read as evidence, that count is against capture
by 3 to 6 nats, and it reflects nothing but the prior. So for each object that can hold a target base the evidence for
its own capture is, with `m₁ = μ(1 + XT)` and `v₁ = ψμ² + V(XT·μ)²`,

    s = max( log NB(k; m₁, v₁) − log NB(k; μ, ψμ²),
             log Σ_G c(G) NB(G; m₁, v₁) − log Σ_G c(G) NB(G; μ, ψμ²) )

The first is the evidence of the count as assigned. The second is that of the strands: any `G` of the object's `n`
unspliced fragments may be gDNA and the rest RNA, any number of it as likely as another. `c(G)` is the chance of its two
columns. Where the annotation admits RNA of one strand, `a` of the fragments lie on the column that this RNA reaches
only by the channel's error `κ' = min(κ, 1 − κ)`:

    c(G) = Σ_x Bin(x; G, ½) · R(a − x; n − G)

`x` of the gDNA lie there and `a − x` of the RNA. `R` is the binomial at `κ'`. The error is uncertain by `σ`, whose
square is the variance from place to place that the junctions show (§6b) and that of the rate's own posterior. So `R` is
the beta-binomial of the mean `κ'` and that spread, whose Beta has the size `κ'(1 − κ')/σ² − 1`. Where the annotation
admits both strands' RNA or none, and in a library without strands, any number of each strand's RNA is as likely as
another, so `R = 1` and the columns show only that neither holds less than its gDNA. A small count is thus evidence
against capture as far as the strands would have shown a captured place's gDNA, and no further.

*Why the scatter belongs in it.* Under much RNA the strand error alone puts more fragments on that column than all the
gDNA does, and a place's own error is off the library's by more than counting. In one library of 50 tiled genes an exon
of 211,857 fragments holds 1,095 of gDNA. 2,068 of its fragments lie on the other column, where `κ' = 0.0109` puts
2,316. Under one error for every place that is evidence of 14 nats against capture, which outweighs the neighbours that
show it, and the gene beside takes 200,000 of the RNA. At the junctions' own scatter, 0.0061, the exon's evidence is 0.1
nats, which is negligible.

*The sums.* Both go in steps of `√(m/2)`, with `m` the distance in fragments to the nearest count at which one of the
factors begins or ends, since a factor is about `√m` wide there, and the trapezoid takes what lies between. That over
`x` ends where its terms are lost beside the largest. That over `G` ends where both laws of the count alone are lost
beside its largest term, for a count's law has one peak and `c(G)` may have two: a deep object with most of its
fragments on the other column holds a little gDNA beside RNA of a large error, or next to nothing but gDNA, and what
lies between is less likely than either. The evidence lies within 0.05 nats of that by the sum over every count, and
`E[G]` below within 1.5 %. Gates: `test_the_evidence_of_an_objects_own_fragments_is_its_definition`,
`test_strands_with_two_peaks_are_summed_over_both`,
`test_a_strand_error_that_differs_from_place_to_place_rules_out_no_capture`.

The objects are linked along the RNA: an exon's region with the boundary at each of its ends, and the boundary that a
splice leaves with the one that it enters, wherever RNA is seen to cross. The two ends of a link are captured alike with a
chance `a_l`, one draw at `π`, and otherwise each by itself:

    P(z) ∝ Π_o π^z_o (1 − π)^(1−z_o) e^(s_o z_o) · Π_links [ a_l·1{z_a = z_b}/P(z_a) + (1 − a_l) ]

*As far as a fragment reaches.* A probe holds fragments, so an exon and its end are one place to it as far as their
fragments hold the same bases. A fragment that lies whole inside an exon of `D` bases starts `y` bases from the end, and
one that crosses the end holds that base with the chance `r(y) = E[(ℓ − 1 − y)₊]/E[ℓ − 1]`, `ℓ` from the gDNA length law
`f`. So the two share a base with the chance

    t(D) = Σ_ℓ f(ℓ) Σ_{y=0}^{D−ℓ} r(y) / Σ_ℓ f(ℓ)·(D − ℓ + 1)₊

and are one where the exon is too short to hold a fragment whole. At 1, 2, 4 and 8 mean fragments' length `t` is 0.78,
0.50, 0.19 and 0.08. An exon is joined to its end by `a = t + (1 − t)·q₀`: with certainty where they share a base, and as
often as the library shows where they do not. (`q₀`, like `q′` below, is estimated from the links and is not the `q` of
the six numbers.) The two ends of a splice share none, and theirs is `a = q′`. Gates:
`test_a_region_and_its_end_touch_as_often_as_their_fragments_share_a_base`,
`test_an_exon_is_one_as_far_as_a_fragment_reaches_and_no_further`.

The simulator's own capture shows the same reach. Of the exons and pieces of exons with one captured end, this share has
its other end captured too, by length in mean fragments:

| panel | libraries | under ¼ | ¼ to ½ | ½ to 1 | 1 to 2 | 2 to 4 | over 4 |
|---|---:|---:|---:|---:|---:|---:|---:|
| every exon of its genes tiled | 41 | 0.996 | 0.995 | 0.992 | 0.948 | 0.954 | 0.925 |
| coding bases tiled | 32 | 0.995 | 0.993 | 0.989 | 0.937 | 0.807 | 0.716 |
| probes over both ends of every exon | 15 | 0.995 | 0.986 | 0.976 | 0.836 | 0.606 | 0.607 |
| one probe a gene | 24 | 0.983 | 0.974 | 0.946 | 0.763 | 0.656 | 0.654 |

*What is estimated.* `q₀` and `q′` are the likeliest shares of links whose ends are one draw, with one link certain to be
and one certain not to be counted besides, and in `q₀` each link counts as far as its fragments do not reach. Over 250
captured libraries the median of `q₀` is 0.887. The simulator's own capture gives 0.751 by the same law, so `q₀` is
overestimated, in 238 of the 250. The true one in its place reads no better: 0.532 doublings against 0.494, by the measure
below. Where every exon is tiled the two ends of a splice are captured alike in 0.84 of the cases, with one probe a gene
in 0.30, where whole exons are drawn at random in 0.12, at 5 % gDNA.

*What the reach is worth.* With one number for every length, `a = q₀`, a chance falls with the number of cuts passed and
not with the bases: over a region of 4 bases, between two cuts without evidence of their own, it fell from 0.94 to 0.82.
Against that rule the reach brings the readings' error over the 250 libraries, each object weighed by its RNA, from
0.539 to 0.494 doublings, lower in 99 of them and higher in 22. Panels that probe every other exon are the exception,
0.446 to 0.498 over six libraries. The counts it moves little. Over 753 other libraries it takes 2,660,090 ± 1,358,079
fragments off the transcript error of 270,922,025, lower in 182 of them and higher in 85, and 391,641 ± 296,877 off the
gene error of 32,739,408. With 41 more, drawn again from designs picked because an earlier version had lost on them,
neither moves beyond noise. What it gives for certain is a result that does not depend on how the annotation cuts an
exon. A little doubt about the short exons changes nothing, so none is chosen: held to at most 0.9999 the chance gives
the same error, and held to 0.99 one of 0.495.

A link that would close a loop is left out, so that no evidence comes back to the object it came from. The edges come
first and then the splices, the more RNA crosses one the earlier, and of those with as much the one that skips the fewer
bases. On the trees that remain one pass up and one down give
every chance `P_o` exactly (`native.chance_together`).

*A fragment is evidence once.* One that crosses several boundaries is tallied at each of them. If it counted in full at
each, the evidence of an exon would depend on how many transcripts end inside it. So the evidence of a boundary is
`w_o·s_o`, with the conserved share `w_o` of the fit above, by which the boundaries that a fragment crosses divide it. A
region's own fragments lie whole in it, and its evidence is `s_o`. Six gDNA fragments lie across an unexpressed exon of
160 bases, say, whose neighbours are not captured: it is captured with the chance 0.96 where nothing cuts it, 0.76 where
annotated ends cut it into four pieces and 0.72 where they cut it into sixteen. With the fragments counted in full at
each cut the three were 0.99, 0.01 and 0.00 (`test_a_fragment_that_crosses_many_cuts_is_counted_once`).

Together with links between ends, and not between whole exons, this brings the readings' error over the 250 libraries from
0.505 to 0.494 doublings, lower in 82 of them and higher in 29. Over 753 other libraries it takes
4,934,764 ± 1,282,718 fragments off the transcript error of 273,196,699, and gene error does not move beyond noise
(−112,852 ± 306,373 of 32,460,620).

*What such an object is read at.* `P_o` stands in the place of `p°₁ + p°₂` on every object that holds an exon base. An
object whose strands distinguish gDNA from RNA is read by them in two steps, and so is any other that only its
neighbours show to be captured (`native.PlaceEvidence.posterior_by_strands`).

First the surroundings are taken anew. In the captured sum above the strands of each such object leave it `E[G]` fragments
of gDNA, with a standard error `e` of the log. As far as the library keeps its strands, `i` of §7.5, these stand in the
place of its assigned count and that count's error: the count read is `i·E[G] + (1 − i)·k`, and its error the mean of the
two, each at its part of that count. `K`, `M0` and `MT` are summed from them as before: each object at its whole `E[G]`,
and the sum scaled by `1/(1 + K E²)`, `E` the mean error of `K`'s fragments. So a highly expressed exon, whose strands
carry little information, also reduces the weight of its edges that hold little RNA: 500 fragments known to 1 beside 20
known to 0.05 are together worth about one.

Then the object's own strands are weighed against what the surroundings lead to expect. In either way `w` of being
captured, as they are or by itself, its count follows a law of the mean `m_w` and the variance `v_w` of that mean, as
above, and

    p_w ∝ P(w | K)·Σ_G c(G)·NB(G; m_w, v_w),        Gamma_w:  shape m_w²/v_w + E_w[G],  rate (m_w/v_w + 1)·μ

with `c(G)` the chance of its two columns if `G` of its fragments are gDNA, RNA of the other strand allowed for
(`other_strand`, below), and `E_w[G]` the mean of `G` in that sum. The reading is the median at the chance `P_o`. Where
strands are kept in part, the reading by strands enters at the power `i` and the one by the assigned count at the power `1
− i`. An exon whose strands are uninformative reads the level of its surroundings, one with little RNA the gDNA fragments
that its strands show, and one that holds RNA of the other strand does not read the many fragments that the solve assigns
to gDNA there (`test_the_posterior_by_strands_is_its_definition`,
`test_a_captured_library_full_of_the_other_strands_rna_is_read`,
`test_misread_rna_of_a_highly_expressed_exon_is_not_taken_for_an_amplified_segment`). Where the annotation admits RNA of
both strands, and in a library without strands, an object that its own count shows to be captured is read by that count.

*What it cannot detect.* The sums `E[G]` are taken against the range of the library's levels. An exon that holds ten
times the gDNA of a captured place, as on an amplified segment, is likelier to hold RNA of the other strand, by that
range alone, and so is each of its neighbours. Summed they give the library's level, though their edges with little RNA
together rule that level out. Weighing each neighbour's evidence at every level, and not its one number, would take that
into account.

*Where the probe lies in a long exon is not known.* A probe over one end of an exon of a thousand bases leaves most of
it uncaptured, and an untranslated tail is often left out of a panel. Such an exon, if its RNA masks its own gDNA, is
read at the library's level all along, because its captured end is evidence for it at `q`, and so are the exons spliced
to it through their ends. The counts do not show how far this evidence holds. Of the exons longer than a fragment with
one captured end, the captured part over what that end's fragments reach has the median 1.5 where coding bases are
tiled, 3.3 with one probe a gene and 0.1 where probes lie over exon ends. Two remedies were tried on the 250 libraries.
A long exon read at no less than its captured ends' fragments hold of it brought the error from 0.507 to 0.484. But then
the ordinary exon is read worse: with every exon counted alike the error goes from 0.105 to 0.120, and what is read too
high does not fall. Taking an exon's two ends and its inside together, as eight states, gave 0.504 where the error was
0.505. So the limit stands, and only a panel's own coordinates can lift it.

*How accurate the chances are.* They were compared with the simulator's own capture in the 250 libraries. Where two or
more neighbours of an exon or edge are captured, it is captured too in 93.6 % of the cases, and the chances give 95.2 %.
Of the hundredth of a library's exons and edges with the most RNA, which hold 83 % of it, 60.8 % are captured, and the
chances give 56.8 %, though the share `π` of all places is 0.026. They are wrong at two ends. An object whose own
fragments are uninformative, or are evidence against its capture, and that is given 0.98 or more by the others is
captured in 66 % of the cases, where 99.9 % are expected: each neighbour is taken for independent evidence. What is
captured of them holds 99.5 % of their RNA. And of the hundredth with the most RNA, those given a chance between 0.01
and 0.5 are captured in 77 % of the cases, where 18 % are expected, and all of these read 1.

**The other strand's RNA** (`other_strand`). Where the annotation has transcripts on one strand alone, the solve assigns
what lies against that strand to gDNA. Unannotated RNA lies there as well: in 81 million pairs of K562 total RNA it
covers 11 % of the exon bases. An exon that holds it has many times the background's gDNA assigned to it, and RNA of its
own that supports capture. Its own strand distinguishes this RNA from gDNA, because gDNA lies on both strands. Of the
`n` unspliced fragments of an object whose annotation admits one strand, let `a` lie on that strand's column, each with
a chance `p`:

    G   gDNA alone                      p = ½
    O   gDNA, and RNA of its own        p = f/2 + (1 − f)·κ            f of density 2/(2 − f)² on [0, 1]
    X   gDNA, and the other strand's    p = f/2 + (1 − f)·(1 − κ)      f flat
    B   RNA of both strands             p = t·κ + (1 − t)·(1 − κ)      t flat

    N(a) = (G + O)/2        A(a) = (X + B)/2        d = log [A(a)/(1 − A(n))] − log [N(a)/(1 − N(n))],   0 < a + 1 ≤ n

*What is chosen here.* An object holds RNA of its own or none, as likely as not, whatever lies on the other column.
Where it holds some, its share `t` of itself and what the other column holds is flat, under `N` and under `A` alike.
Beside gDNA, of which this column holds as much as the other, the object's gDNA share is then `f = 2(1 − t)/(2 − t)`,
whose density is the one above. Beside the other strand's RNA there is gDNA in some amount (`X`, `f` flat, the locks'
departed law of §7.3) or RNA of the object's own (`B`), as likely as not. A flat `f` in `O` would take the object's own
RNA to be twice as much beside gDNA as beside the other strand's RNA, and every object with plenty of its own would be
evidence for gDNA by `log 2` whatever lies across. Those objects carry most of the RNA. In the deep K562 library the
share found is 0.86 by the law above and 0.65 by a flat `f`, which leaves a weight of 0.10 where this leaves 0.02.

*Given a fragment on the other column.* The other column is where gDNA can be distinguished from an object's own RNA, so
gDNA is assigned to an object mostly because a fragment lies there. Each law is therefore taken given `a < n`, and an
object with a single fragment is uninformative, as it must be. In the captured VCaP library 63 % of the exons and edges
evaluated hold three fragments or fewer. Taken without the condition a third of them would hold the other strand's RNA,
and with it 2 % do (`test_gdna_is_not_the_other_strands_rna`). An object with nothing on the other column is evaluated
too, where what surrounds it looks captured. It is uninformative and takes the set's share.

*The share.* `ε̂` is the share of the exonic objects that hold such RNA. It maximises

    log ε + log(1 − ε) + Σ_o v_o log(1 − ε + ε e^{d_o}),       v_o = (p₁ + p₂)(1 − e^−N_o)

concave in `ε`: an object counts as far as it is read as captured and its gDNA shows at all, and one object certain to
hold the RNA and one certain not to are counted besides (Laplace's rule). Without those two, a set with few informative
objects runs to 0 or to 1 by chance (`test_a_set_with_little_evidence_stands_at_even_odds`).

*What it does.* `ε̂` enters the evidence of every object whose strands distinguish gDNA from RNA. Its two columns are
then as likely, if `G` of its fragments are gDNA, as

    (1 − ε̂)·c(G) + ε̂·c*(G),        c*(G) = Σ_x Bin(x; G, ½) / (n − G + 1)

`c*` is the chance where RNA of both strands lies beside the gDNA, any split of it as likely as another. That RNA is thus
allowed for wherever the evidence is used: for the level at which an exon is read, and for its own capture and that of its
neighbours. The more of the library's exons hold such RNA, the less any exon's other column is evidence for gDNA, and the
more its own column must support it.

Calibration's assignment stays: it assigns that RNA to gDNA, and the EM must accommodate it where it lies. Nothing is
handed back to the solve, and no such object is left out of the fit of the six numbers.

*What it leaves.* An object rich in RNA of its own is uninformative, however much lies across. At 0.1 % gDNA, where this
RNA outweighs the gDNA on the captured exons, it also moves the six numbers.

**What the numbers mean.** `b` is what a fragment must hold for full capture in this model. It is not a probe's length:
stranded libraries simulated with the same 120-base probes fit it anywhere from 1 to 250, because it also absorbs how
probes sit on exons. `q` is what separates designs. It is near 1 where probes tile, and lower where they capture single
exons.

---

## 12. The evidence a flux is priced against — the column count on the protocol's share of the opportunity

`transfer_kernel.h`'s `OwnRows::make_flux`, `lane_receive`. A certified flux at an exon's junction — count `c_J` at
route rate `r_J`, in whole-strand units since `sj_count` and `route_rate` are keyed by the junction's strand — is priced
by `step_price` (§3.5h) against the exon's own evidence: the unspliced count on the column strand `s`'s RNA reads on.
Under read rate `κ_read = max(κ, 1−κ)`,

    E[c_s] = κ_read R_s + (1 − κ_read) R_o + g/2

so on the exon's whole opportunity `a_r` an agreeing pair would read a false disagreement `log(κ_read)²`. The column is
an opportunity of `κ_read · a_r` for strand `s`'s RNA, so the evidence is the pair `(c_s, κ_read · a_r)`: at `κ = ½` the
exon's total `2c_s/a_r`, at `κ → 1` the column's. `κ` is the fitted model's (`κ_read = ½` with none). An exon that holds
no fragment of its own sends its junctions' flux on. The next full node reads that on its own column too, so the flux
travels as `(Σ c_J, Σ c_J/(κ_read · r_J))`.

**Local strand difference** (`split_kept`). Two neighbours whose strand differences disagree by more than their counts
allow pay for it. The column difference's mean is `(2κ − 1)(R₊ − R₋)`; the DNA cancels. Where the level that the
recipient holds came with its sender's strand split, and opposite-strand RNA dominates on neither side (below),
`lane_receive` prices the pair on `n_x = c_s − c_o` at its Poisson variance `v_x = c_s + c_o`. That price counts as far
as the strands keep their information, `i` of §7.5, and for the rest the pair is priced by its counts (`step_price`,
§3.5h). The base price uses the **read columns** `count_logvar(n_sent) + count_logvar(c_s)`, where `n_sent` is the
sender's read count. If both differences are positive, add `max(0, l² − (v_s/n_s² + v_x/n_x²))` with `l =
log((n_x/a_x)/(n_s/a_s))`, where `n_s`, `v_s` are the sender's held RNA count and variance. When only one difference is
positive, use the other read count (½ if zero) as an upper bound and add the excess only for a disagreement beyond that
bound. With neither difference positive only the base price remains.

**Opposite-strand dominance, and which levels cross** (issue #135; `transfer_kernel.h`). On a stranded RNA lane with
opposite-strand column `c_o` alongside the lane's read column `c_s`, the exact `Beta(1, 1)` vs. `p = ½` Binomial Bayes
factor tests whether a column holds more than balanced counts would give it:

    log BF_10(c_hi, c_lo) = log Γ(c_hi + 1) + log Γ(c_lo + 1) − log Γ(c_hi + c_lo + 2) + (c_hi + c_lo) log 2 > 0

*The price.* Whenever `log BF_10(c_o, c_s) > 0` at either sender or receiver, opposite-strand RNA dominates there and
the difference `c_s − c_o` no longer measures the lane's RNA, so `lane_receive` prices the hop on the column counts
themselves via `step_price`. When it dominates on neither side, all four sign quadrants of the differences `(n_s, n_x)`
are priced by observable-interval disagreement, pairs with neither difference positive (`n_s ≤ 0, n_x ≤ 0`) at Poisson
counting variance alone.

*What crosses* (`own_level_crosses`). A level crosses as its non-decreasing `lower_side`. One that rests on a chance
excess of counts dips as a real one does, and at an AMBIG recipient the dip would be evidence against every split with
little of that strand's RNA, pure gDNA first (§9f). So a node sends its own level only where one of its sources is
evidence for RNA of its strand:
- a junction's flux (`flux_index ≥ 0`);
- its strand split, `log BF_10(c_s, c_o) > 0`;
- its intron abundance row, `Uniform(0, 1)` on `f_g` against `f_g = 1` (`intron_bf_favors`, below).

What a node holds was tested in this way where it was measured, so it crosses every later slot as it stands: a noisy
slot on the way neither erases a certified floor nor certifies a chance excess
(`tests/calibration/test_transfer_kernel_cross_capture.py`). The gDNA lane and unstranded libraries have no split to be
misled by and send every level.

`intron_bf_favors` evaluates its Bayes factor on the λ lattice, not in closed form: the row is a step function on cells
whose edges lie midway in `f_g = σ(λ)` between neighbouring lattice points (the first cell starts at `0`, the last ends
at `1`), and the point `f_g = 1` is read at the lattice's top point. With cell widths `w_k`, the test is
`Σ_k w_k exp(r_k) > exp(r_{K−1})`, a quadrature of `∫_0^1 exp(r(f_g)) df_g > exp(r(1))`.

---

## 13. Whole counts are a transportation problem

`em_assign.h`'s `assign_posteriors` (`assignment_mode = "sample"`); gate `tests/test_estimator.py`'s
`TestWholeCounts`. In one locus fragment `u` has candidates `C_u` with posteriors `p_uc > 0`, read at the weights the EM
stopped at; `n_c = Σ_u p_uc`,
`Σ_c n_c = m`. An ASSIGNMENT `z` sends each fragment to one candidate, with counts `N_c`.

For the EM assignments the count table and the confidence statistic use separate
reductions. In fractional mode a transcript receives `Σ p` counts. In sample mode it receives one
count for each assigned fragment. In either mode the posterior mean is `Σ p² / Σ p` over
the contributing fragments, using only the final winners in sample mode. A zero
denominator leaves the mean undefined. Use compensated sums for each fractional
column, both confidence sums and each pool. Combine locus gDNA and intergenic
totals in locus order with separate corrections. This changes no draw or repair.

**13.1 A rounding is always reachable.** In the network source → fragment (exactly 1) → candidate (0 to 1) → component
(`⌊n_c⌋` to `⌈n_c⌉`) → sink the posterior matrix is a feasible flow; every bound is an integer and a network matrix is
totally unimodular, so an integral flow exists: every `N_c ∈ {⌊n_c⌋, ⌈n_c⌉}`, the total exact.

**13.2 One particular rounding need not be.** For targets `q_c` (largest remainder, `Σ q_c = m`) an assignment with
`N = q` exists iff `Σ_{c∈S} q_c ≤ |U(S)|` for every component set `S`, `U(S) = {u : C_u ∩ S ≠ ∅}` (Hall). The
fractional counts satisfy it; rounding several of a small set up can break it (one fragment split ½ : ½ between `B` and
`C` beside four components at ¼ hands `B` and `C` the two largest remainders).

**13.3 The repair is augmenting paths, and it cannot cycle.** From the draw let `e_c = N_c − q_c`. A path
`c_0 → u_1 → c_1 → … → u_r → c_r` from `e_{c_0} > 0` to `e_{c_r} < 0`, each `u_i` on `c_{i−1}` with `c_i` a candidate,
moves every `u_i` one step: `e_{c_0}` falls by one, `e_{c_r}` rises by one, nothing else moves. (1) It terminates: each
path lowers `Σ_c max(e_c, 0)` by one. (2) It succeeds exactly when the targets are reachable: if no under-target
component is reachable from `c_0`, the reachable set `R`'s fragments have all their candidates in `R`, and
`Σ_R N_c > Σ_R q_c` violates 13.2. (3) The paths are found in phases (Dinic): a phase is one breadth-first search
from every over-target component at once, layered to the nearest under-target one, then every path through the layers
in turn, each component reading its fragments' candidates once through an arc. A phase is `O(n)` and moves at least
one fragment, and the repair ends at the first phase that finds no path. A search per stranded fragment instead
costs `O(n)` each, and a deep locus grows in both `n` and its stranded fragments. A component's layer is its distance
from the over-target components, whatever order the search reads a layer's edges in, so the layers can be read on
many threads and the paths, read in component order through the arcs, are the same.

**13.4 The fallback reaches 13.1's rounding.** On unreachable targets each component relaxes to `[⌊n_c⌋, ⌈n_c⌉]`: counts
above their ceiling shed along paths, then counts below their floor fill along paths from counts above theirs. A path
exists: else the fragments on the reachable set `R` would number `Σ_R N_c > Σ_R ⌈n_c⌉ ≥ |{u : C_u ⊆ R}|`; the fill is
the same with `⌊n_c⌋`. Whole counts end within one of every fractional count, total exact, and ARE the
largest-remainder rounding whenever it is reachable.

**13.6 For identical fragments the draw is an urn.** The draw weights `c` by `p_c · owed_c / to_come_c`. Fragments
sharing a candidate set and posterior have `to_come_c = (left) · p_c`, so the weight is `owed_c/(left)`: an urn
without replacement, each fragment going to `c` with probability `q_c/m`, none stranding. Stranding comes only from
different candidate sets (`test_the_first_fragment_and_the_last_are_drawn_with_the_same_odds`).

---

## 14. The EM's two length tables — one shared law unless the data show a difference capture cannot make

`calibration/shared_length_law.py`; `capture_eff_length._carried`; the variances and the support in `fl`.
Gate: `tests/calibration/test_shared_length_law.py`.

**14.1 Capture cancels from the length odds.** With `P(x | X) = f_X(l) · w_X(s, l)/Z_X` and `w_X` the placement's capture
weight for that origin, an unspliced fragment's odds are `θ_R/θ_G · f_R(l)/f_G(l) · (w_R/w_G) · Z_G/Z_t`. Probes bind
sequence, so where RNA was captured as gDNA was the two weights are one and cancel. Where it was not, gDNA's term carries
`w_G/w_R` (§11). Beside that ratio capture enters only the normalisers. Under `f_R = f_G` equal tables are exact.

**14.2 The two measured laws are read in different frames.** `g` (`FLModels.gdna_pmf`) is read between genes (§4.3), where
few probes lie or many; `r` (`rna_pmf`) is the spliced census, captured. A law captured under response `m(l)`
(non-decreasing, `m(l)/l` non-increasing: overlap with probes grows with length and saturates) is

    f_m = f(1 + βm)/Z = (1 − κ') f + κ' f m/⟨m⟩_f,     κ' = β⟨m⟩/(1 + β⟨m⟩)

so on equal chemistry `r = g_m ≠ g`: a false gap.

**14.3 Capture is allowed for whether it is seen or not.** Where calibration misses a capture, RNA's census is captured
all the same, and what capture did to its lengths must not pass for a difference between the origins. So the tables ask
the two laws alone what capture can have done, and not the library's efficiencies or its chance of capture.

**14.4 The capture mixture** (`capture_mixture`). `G_c = (1 − c) g + c g l/μ_g`; `ℓ(c) = Σ_l r(l) log G_c(l)` is concave
with `ℓ'(0) = μ_r/μ_g − 1`, so `c = 0` when RNA's census is no longer than `g`; else `c` maximises `ℓ` on `[0, 1]` by
bisection on the slope.

**14.5 What capture explains** is `B² = H²(g, G_c)`, the squared distance that so much capture makes. Under `m(l) ∝ l`,
`G_c = r` and nothing is left. A response that saturates has no exact `c`. The two tables then differ by at most 0.003
nats a fragment, over responses that rise to 100, 200 or 300 bases or as `1 − e^{−l/100}` or `1 − e^{−l/250}`, laws of
120 to 430 bases on average and up to 95 % of RNA captured (`test_a_saturating_capture_response_is_next_to_one_table`).
Two things lie outside the premise (`test_what_the_premise_costs`). A response that rewards length faster than in
proportion, as a probe that needs a stretch of overlap does, leaves up to 0.26 nats where the stretch is 100 bases. And
in a library that no probe touched, RNA that is longer than its gDNA is put down to capture as far as the size-biased
law reaches.

**14.6 How far gDNA's table moves** (`trust`, `geometric_path`). `H²(a, b) = Σ_l (√a_l − √b_l)²` is a squared L2
distance, so `H` is a metric (the root of the symmetrised KL is not). Of `H²(g, r)` chance makes `N` (§14.7) and capture
`B²`. What is left over is a true difference, and the table moves by the part that it is of the whole:

    w = (H²(g, r) − N − B²)₊ / H²(g, r),       T_G = normalize(r^{1−w} G_c^w),   T_R = r

It is the weight of a signal under noise, `S/(S + N)`. `w` is 0 where chance and capture explain the distance, and it
approaches 1 as the laws are measured better.

*What it replaces.* Until 2026-12-26 `w` was `clip(D/B − 1, 0, 1)` with `D² = (H² − N)₊`. Without capture `B = 0`, so `w`
was 0 where the distance fell short of the *expected* noise and 1 where it exceeded it by anything. Two equal laws do that
in every other library. gDNA's own law, noisy as it was, then scored every unspliced fragment in full. Five public yeast
libraries of RNA, each with 5, 25 and 100 % of real genomic reads added, against the same libraries without:

| RNA library | gDNA added, three mixtures | found amiss, before → now | genes moved, before → now |
|---|---:|---:|---:|
| SRR10440983 | 1,245,843 | 90,961 → 15,790 | 96,997 → 71,192 |
| SRR18362107 | 1,246,595 | 267,348 → 39,017 | 243,508 → 111,524 |
| SRR28411571 | 1,245,928 | 33,347 → 12,031 | 71,003 → 64,408 |
| SRR453566 | 1,245,956 | 126,032 → 48,090 | 145,524 → 128,035 |
| SRR453569 | 1,246,056 | 288,782 → 47,326 | 261,560 → 111,192 |

**14.7 What chance makes** has two parts. The sampling noise (`sampling_noise`) has as its null two noisy estimates of
one law, expanded at `M = (g + r)/2`: `Σ_l (Var ĝ_l + Var r̂_l)/(4 M_l)` — each law's own delta method would divide a
near-empty law's noise by nearly nothing (`test_a_noisy_near_empty_tail_of_one_law_does_not_mask_a_real_gap`). Each
variance is §4.5's. The other part is what one region between genes, or one spliced fragment, may have made by itself,
`(1 − s) H²(g, r)` with `s` the product of the two laws' supports (§4.6), so `w ≤ s`
(`test_the_table_moves_no_further_than_gdnas_law_is_supported`). A law that no fragment measured has no support
(`test_an_rna_law_no_spliced_fragment_measured_shows_no_difference`,
`test_a_law_without_a_fragment_of_its_own_gives_one_table`).

**14.8 RNA's normaliser carries capture's excess to the EM's tables.** In canonical uncaptured-baseline units
(`baseline = 1`), capture adds to the uncaptured yield: a placement's weight is `1 + b`, `b ≥ 0` the probes' excess
(§14.1's `w`), so an object's yield on a length law `f` is `Y_o(f) = S_o(f) + B_o(f)`. §11's efficiencies are read on
`g`, `c_o = Y_o(g)/S_o(g)`, so `B_o(g) = (c_o − 1) S_o(g)`. In RNA's normaliser `Σ_o Y_o(T_R)` the uncaptured part
`Σ_o S_o(T_R) = fl_t` is RNA's own length on its own table and needs no measurement; only the excess above `1` is gDNA's
reading, carried to the scorer's gDNA table as `B_o(g)·S_o(T_R)/S_o(T_G)` (`B_o(g)` itself where `S_o(T_G) = 0`). A
reading at or below `1` has no excess: nothing is carried, and the object enters as read. So each object enters at

    ĉ_o = 1 + (c_o − 1)_+ · S_o(g)/S_o(T_G) − (1 − c_o)_+,        eff_t = fl_t · Σ_o S_o(T_R) ĉ_o / Σ_o S_o(T_R)

- Every `c_o = 1` gives `eff_t = fl_t` to the bit, whatever the tables: no capture read is no capture (the owner's
  ruling, 2026-11-17).
- A transcript with no share on any object (`den = 0`) keeps `eff_t = fl_t` (canonical factor `1`).
- At `T_G = g` the efficiencies are used as read.
- At one table (`T_R = T_G = r`) it is `fl_t + Σ_o (c_o − 1) S_o(g)` where every `c_o ≥ 1`. Under the null (§14.1) the
  normaliser is `Σ_o c_o S_o(g)`: the two differ by `fl_t(r) − fl_t(g)`, about `μ_g − μ_r` per transcript. It is zero
  where nothing biases RNA's census; in a captured library, whose census capture lengthens, it is a share `1/c` of a
  captured transcript's length and the whole of an uncaptured one's departure from the null.
- Carried below `1`, the excess `(c_o − 1)·S_o(g)/S_o(T_G)` would go below `−1`, and `ĉ_o` below 0, wherever
  `S_o(g)/S_o(T_G) > 1/(1 − c_o)`.

---

## 15. A multimapper's places

`scoring.cpp`'s `merge_places`, `flush_mm_group`; `capture_eff_length.place_efficiencies`, `place_log_weights`;
`em_locus.h`'s `IntergenicTerm`, `intergenic_log_weight`; `priors.intergenic_gdna_rate`.

**15.1 One fragment, several places.** The molecule came from one component `c`, at one place, with one length:

    P(u | c) = Σ_{p ∈ S_u(c)} w(p) · f_c(ℓ_{c,p}) · s_c(p) · e(p) / Z_c

`w` the place's capture weight (§15.2), `Z_c = L̃_c` (§11), `S_u(c)` the places `c` can be at: a transcript's candidate
places, the locus gDNA's gDNA-explainable places, the background's intergenic places (§15.3). For a transcript or the
locus gDNA, hits whose extents overlap on one reference are alternatives at one place and take the larger term. Distinct
places add. Each intergenic hit is its own place. Skip terms of `−∞` and add the intergenic terms in ascending log-score
order. On a unique fragment RNA's `w` is common to every transcript and is not applied. gDNA's term carries `w_G/w_R`
there too (§11).

The best hit for each transcript supplies the splice and strand column and the coverage weight for initialization.
Break exact score ties by ascending genomic start, end, count column and coverage weight. The column pairs in
order are unspliced, annotated junction and implied splice, each sense before antisense. This convention selects
one representative without adding another copy of the same placement to the likelihood.

**15.2 The place weight is the deposit rule's mass at the reader's efficiencies.** With `m_o(x)` placement `x`'s
deposit mass at object `o` (`Σ_o m_o = 1`) and `c_o` §11's efficiency,

    w(x) = Σ_o m_o(x) c_o,         Σ_x f(ℓ_x) w(x) = Σ_o c_o Σ_x f(ℓ_x) m_o(x) = Σ_o c_o share_o(f)

so `w` sums over a component's placements to its normaliser on the law the efficiencies are read on (a bottleneck, maximum
or per-base mean would not). A junction takes §11's price (RNA only), and a place across junctions binds its best part:
each boundary it crosses and each junction it uses reads the larger of its own efficiency and the crossing level of the
nearest junction the place uses on each side of it, which is §11's best part one placement at a time, so the sum is still
the template's (`_place_best_part`). An implicit place is weighed on its observed path. On `g`, gDNA's sum is
calibration's supports and a transcript's at one table is §14.8's
(`test_a_templates_place_weights_carry_its_lengths_excess_on_the_uncaptured_law`). Where a unit's hypotheses imply one
length the scorer's table factor cancels; where they differ the ratio is the shared law's per-fragment one.

**15.3 The intergenic background: a fixed rate in absolute units.** An intergenic place lies in no locus, so its gDNA
arrives at a rate `λ` no locus parameter carries. The locus emits a Poisson total `M` with composition `θ` (the grouped
prior is on θ_g and does not depend on `M`). With `q_uc` the per-candidate term (place weights included), `h_G` gDNA's
length table and the deterministic fragments `d`,

    b_u = Σ_{p ∈ IG(u)} h_G(ℓ_p) · ½ · e(p)                    (w = 1 at an intergenic place)
    ℓ(M, θ) = Σ_u log[ Σ_c M θ_c q_uc/L̃_c + λ b_u ] + Σ_d log(M θ_{t_d}) − M + P_g log θ_g + P_R log(1 − θ_g)

E-step `r_uc ∝ M θ_c q_uc/L̃_c`, `r_u,IG ∝ λ b_u`; θ by the grouped update (§9b) on `Σ_u r_uc + n_det,c`; and
`∂ℓ/∂M = 0` gives `M = Σ_u Σ_{c ∈ locus} r_uc + N_det = N − Σ_u r_u,IG`, the locus's own data count. In the locus's
frame the background is one more column of weight `log λ − log M + log b_u`, outside the prior and θ's normalisation,
never pruned; `M` sits in SQUAREM's state at its slot (`M/N` under MAP, `M` under VBEM). `λ = gdna_bulk_density`; with
no landscape, the intergenic regions' gDNA count over their contained support
(`test_the_em_reaches_the_reference_fixed_point`).

## 16. A hit's sequence

`scoring.sequence_log_penalties`, `scoring.cpp`'s `score_mm_alignment` and `candidate_term`; the scan's
`n_unique_unspliced_mismatches` / `_bases`; the resolver's `junction_mismatches`. Gates: `tests/test_hit_sequence.py`,
`tests/test_junction_microhomology.py`.

**16.1 Each base, aligned or clipped.** At mismatch rate `ε` an aligned base reads its reference with probability
`1 − ε` and each other base with `ε/3`; a soft-clipped base is placed nowhere and reads `¼`. Against a hit whose every
base aligns and matches,

    log e(p) = NM · log[ε/(3(1 − ε))] + clip · log[1/(4(1 − ε))]

`NM` its edits and `clip` its soft-clipped bases, both mates'.

**16.2 One hit reads no sequence.** It gives every candidate the same `e(p)`, which cancels from responsibilities and
prunes; `e` is read only between a multimapper's places.

**16.3 ε, read on the library.** `ε = (Σ NM + 1)/(Σ aligned bases + 2)` over the unique unspliced hits' records that
carry `NM`, the mean of the rate under a flat prior (Laplace's rule, as for the strand rate); spliced hits (the
aligner's own cut), multimappers (the question being priced) and records without `NM` (their mismatches unknown) stay
out. Bases that all match do not make a mismatch impossible: the first one a library shows doubles its odds. No such
base gives no price; at `ε ≥ ¾` a mismatch is as likely as a match, and nothing is priced (`NM` counts deleted bases, so
a rate can reach it).

**16.4 A spliced reading beside its contiguous one.** `S` is a spliced reading whose junctions transcript `T` holds,
`C` a contiguous reading of the same fragment, which gDNA, the synthetic span and an intron-retaining isoform read:

    P(gDNA | u) / P(T | u) = [θ_G/L̃_G · f(L_C) · ½ · e(C)] / [θ_T/L̃_T · f(L_S) · s_T(o) · e(S)]

- `C` aligns every base `S` aligns: `e(C)/e(S) = [ε/(3(1 − ε))]^{m_s − m_c}`. At an exact tie the odds are density ×
  strand × length, and the split is the calibrated one.
- `C` clips `Δc` bases `S` aligns: `e(C)/e(S)` gains `[1/(4(1 − ε))]^{Δc}`. A +1/−1 aligner clips a tail only where its
  mismatches `m ≥ Δc/2`, so against the reference the clipped bases' ratio is at most `√(ε/(3(1 − ε)))` per base,
  below `¼` for every `ε < 3/19`: `¼` can only favour `C`.
- More than one junction: gDNA reads only a fully contiguous reading; a partial one is RNA's alone (an intron-retaining
  isoform). The aligner reports whole-fragment readings, so no per-junction rule is needed.

**16.5 A candidate's own bases at its junctions.** At an annotated intron `[s, e)` the junction's microhomology is, on
the right, the longest run `h_R` with `g[s + i] = g[e + i]` and, on the left, the longest `h_L` with
`g[s − 1 − i] = g[e − 1 − i]`: the bases exon 2's start shares with the intron's, and exon 1's end with the intron's
end. The index stores both runs (to 255) and, for the first 32 bases on each side, which of them agree (the
agreement). A block beyond the junction by `k ≤ h` reference bases is, base for base, the block run `k` bases on into
the intron, so it proves no splice; only the part of a run inside its intron counts (`e − s − 1`), since a block
reaching the far exon has read the whole intron (`DESIGN.md` §3.2, how the scan reads such a hit).

A block that enters a candidate's intron by `m` bases from one of its exons reads, under the candidate (spliced
there), the bases of the exon across the junction, as far as that exon's `a` bases reach: past them the candidate's
molecule has ended or spliced again, and those `m − min(m, a)` bases stay its overhang, compared with nothing. Base
`i < min(m, a)` in from exon 1 has template `x_i = g[e + i]` where the genome has `y_i = g[s + i]`; in from exon 2,
`x_i = g[s − 1 − i]` where `y_i = g[e − 1 − i]`. The hit's `NM` is against `y`, so reading its aligned base `r_i` as
the genome's,

    P(r_i | x_i) / P(r_i | y_i) = 1                    where x_i = y_i
                                = ε/(3(1 − ε))         where x_i ≠ y_i

Those entered bases are the candidate's exon, and each the exon across does not share is one mismatch of the read
against it: `log e_T = d_T · log λ`, `λ = ε/(3(1 − ε))`, `d_T` its junction mismatches. It is the candidate's own, so it
is priced on every unit, unique or multimapper. `x_i = y_i` is read off the agreement for `i < 32` and past it off the
run, a base past both counted as not shared (exact while the run outlasts the block). Within the microhomology `d = 0`,
and the price has no step at the microhomology's end.

Whether the candidate can be spliced there at all is a question of logic, and the resolver's. Of the `m` bases that a
block holds inside an intron `m − min(m, a) + d_T` are the intron's own, not the exon's; of a block that spans the
intron, or lies inside it, all are. The read may still hold the exon's base at each, but then each is a mismatch against
the genome, so

    the candidate is contradicted  ⟺  the intron's own bases > NM

`NM` over both mates, and where the intron is the one that a mate's partner skips (`DESIGN.md` §3.2) the mate's alone.
An annotated gap of fewer than four bases is not asked, for it is no intron. A contradicted candidate joins no gap
hypothesis and keeps the intron in its length, its bases still priced as the exon's. The second pass weighs a fragment's
gap hypotheses without junction mismatches, so a run that mismatches alone explain has its spliced hypothesis unpriced
there and priced in the EM.

Reading `r_i = y_i` is exact for a hit whose `NM` is 0. Where the read carries another base it errs toward the reading
that shares the genome's: against a candidate whose exon holds the read's base (a spliced read the aligner wrote
contiguous, `NM` counting that base: `λ²` per base against the candidate), between two spliced candidates whose exons
differ there, and on a multimapper's hit, whose `NM` already counts the base (`(NM + d)·log λ`). Overhang no exon
reads across (past a transcript's ends, past an exon across a junction, an intron a block spans or lies inside) keeps
`overhang_alpha`. With no rate (no unique unspliced base read with `NM`, or `ε ≥ ¾`) each junction mismatch costs
`overhang_alpha`, the price its base paid before it was the exon's, its gate included.
