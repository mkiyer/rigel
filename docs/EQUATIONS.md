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

**1.4 Crossing exactly one boundary** (`gdna_opportunity.crossing_opportunity`). With flanks `a` (left), `b` (right),

    A(w) = (w−1)₊ − (w−1−a)₊ − (w−1−b)₊ + (w−1−a−b)₊

exact: a fragment containing the boundary that reaches any boundary beyond `p−a` also crosses `p−a`. The partition
cuts at `0` and `L_ref`, so an outermost region's length is the distance to the wall.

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
`observable_cut_shares`, `gdna_opportunity.observable_gdna_opportunity`). A start counts only where its fragment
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
composition profile read through its total. At a gene's outer edge no RNA crosses, so the boundary's count is gDNA and its
level that count's Poisson profile at its opportunity. Capture only raises a density, so every hop of the gDNA lane
carries the level's lower side alone, the profile below its peak and flat above. It assumes that the recipient's gDNA is
at least as dense as the sender's (issue #41).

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

**3.5h What a hop costs.** "My neighbour's values apply here" does not shrink with depth, so every hop pays for it.

*A level* (`step_price`). Two densities can be compared, and their pair measures the price:

    Var_obs(log r) = premise + counting   ⇒   premise = max(0, (log r)² − (1/n_s + 1/n_x))

`r` the ratio of the two densities; the hop's variance is `count_logvar(n_s) + count_logvar(n_x) + premise`. Floored
at 0 (a pair within Poisson shows no heterogeneity), charged per hop on the pair's own witness, never pooled.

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
admits both strands, and one that holds no read, unless it is an intron whose abundance row (§7.1) says something.
Everywhere else the law applies in full, however little the recipient's own claim says. Pricing the row at every recipient
was refused: it left unstranded exons without the one message they get.

Even odds is a choice. Summed over 24 simulated libraries, the change in `Σ|booked − true gDNA|` against no price at all,
in fragments, for a chance that the two sides are one of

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
would give, and above it the row keeps its last value: such a boundary says "at least this much gDNA", never "at most".
Nor is the exon's own junction flux read at a face that sent a composition. So where a true but weak lower limit arrives,
the exon's flux goes unheard: in one simulated unstranded gene, a tenth of whose transcripts keep the intron, an exon of
63 fragments, 5.8 of them gDNA, is booked 12.2 gDNA. Both ways of reading the flux there were measured and refused,
because each books more gDNA as RNA: enforcing the end of the image as a cap, by 90,474 fragments over the libraries in
scope, and reading the exon's flux beside every message, by 8,102 (end to end, 10,851 more fragments of transcript error
over six libraries).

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

**4.3 The four gDNA pools** (`GdnaOpportunity.combined_probability`). Two contained (§1.3), two crossing one boundary
(§1.4), `T(w) = Σ_refs (L_ref − w + 1)₊`:

    f(w) ∝ [Σ_p count_p(w)] · T(w) / [Σ_p A_p(w)]

the opportunity-weighted mean `Σ_p A_p f_p / Σ_p A_p` of the de-tilted pools, exactly inverse-variance under Poisson
counts (`Var count_p ∝ A_p`); not one divisor on the pooled histogram (`TRAPS: opposite-tilts-must-not-pool`). It is
gDNA's law where §4.4's contrast declines.

**4.4 The two-pool contrast** (`fl.deconvolved_gdna_counts`). The intergenic and intronic contained pools share one
geometry, so de-tilted by their own opportunities they are two shapes at purities `a_p = min(ρE_p/n_p, 1)` (`ρ` §7):

    f_0 = a_0 g + (1−a_0) r,   f_1 = a_1 g + (1−a_1) r   ⇒   î = [(1−a_1) f_0 − (1−a_0) f_1] / (a_0 − a_1)

`î` is clipped at zero and renormalised, then `g = m + λ(î − m)` with `m = w_0 f_0 + w_1 f_1` (`w_p` the count shares)
and `λ = sep²/(sep² + SE²)`, `sep = a_0 − a_1`, `SE² = a_0²/n_0 + a_1²/n_1`; `g = m` at `sep = 0`. Under capture
`a_0` clips at 1 and `g = f_0` exactly. With no density, an empty pool or nothing after the clip it declines and §4.3
stands in. Both forms assume uniform placement over the template; gDNA under capture is not, a placement residual no
divisor fixes. The law is then shrunk to the all-fragment law, `(counts + ν·global)/(n + ν)`,
`ν = CONSTANTS.fragment_length.pool_prior_ess` (`_smooth_eb`).

**4.5 RNA's law from its own counts** (`fl.own_count_law`). The sj pool's raw count is

    c(l) ~ Poisson(N π(l) law(l)),     law(l) = m(l) e^{d(l)} / Σ_u m(u) e^{d(u)}

with `π` §4.2's, `m` the all-fragment law (`payload.deposited_lengths`), `d` a random walk over the lengths `m` holds,
`d(l+1) − d(l) ~ N(0, q)`. At given `q` the MAP minimises the convex

    f(d) = Σ_{l: π>0, m>0} [μ(l) − c(l) log μ(l)] + Σ_l (d(l+1) − d(l))²/2q,     μ(l) = N π(l) m(l) e^{d(l)}

(Hessian `H = diag(μ) + K/q`, `K` the path's first-difference precision; Newton with step halving), and `q` maximises
`log p(c | q) ≈ −f(d̂) + ½[log n − (n − 1) log q] − ½ log |H|`, `n` the path length. A length with `π > 0` and no count
is evidence; `π = 0` is not; an empty pool gives `law = m`. The variance is the normalised law's by the delta method,
`J = diag(law) − law lawᵀ`, `H = UᵀU`:

    Var law(l) ≈ [J H⁻¹ Jᵀ]_ll = law(l)² |U⁻ᵀ (e_l − law)|²

`d`'s level cancels (`J 1 = 0`); a one-length law reads `law(l)² [H⁻¹]_ll`. Conditional on `q`. Gate:
`tests/calibration/test_fl.py`.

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
(§3.2), and it carries no overdispersion (§6).

**5.2 What it can say.** With tilt `d = f₊ − f₋`, `p = ½ + (κ−½) d`: gDNA cancels, reached only through
`f_g ≤ 1 − |d|`. At a single-strand slot `dp/df_g = ½ − κ`, so the Fisher information on `λ = logit f_g` is

    I_λ = n (2κ−1)² [f_g(1−f_g)]² / (4 p(1−p))           exactly 0 at κ = ½

**5.2b The channel is live iff the protocol preserves strand** (`strand_balance.strand_is_live`): iff `BF₁₀ > 1`. On a
dead channel every reader of the strands takes `κ = ½`. `BF₁₀` compares, on the spliced 2×2 (`n_same` of `N`,
`strand_balance.fit_strand_balance`), κ free under Beta(1, 1) against `κ = ½` exactly:

    ln BF₁₀ = N ln 2 + ln B(a, b),   a = κ̂(N+2) = n_same + 1,   b = (1−κ̂)(N+2)
            ≈ ½[z² − ln(2N/π)],      z = (κ̂ − ½)/√(¼/N)

There is no constant in it: the excursion a fluctuation must clear grows as `√ln N`. With no spliced observation
the marginals are equal and `κ = ½`. gDNA's strand mean is ½ by symmetry and enters nowhere.

**5.3 gDNA's strand term is ½** — double-stranded, no sense direction.

**5.4 κ, the genuine junctions' rate** (`junction_fit.fit_junction_strand`, `junction_fit.genuine_sense_fraction`).
Junction `j` has `k_j` of `n_j` reads on the R1-same side. When every junction has depth 1 the three-class mixture is
not identified, so the fit falls back to a one-class binomial; otherwise it maximises the three-class mixture:

    ℓ(κ, w) = Σ_j log[ w_0 Bin(k_j; n_j, κ) + w_1 Bin(k_j; n_j, ½) + w_2 Bin(k_j; n_j, 1−κ) ]
    m_c = Σ_j r_{cj},   R = Σ_j (r_{0j} + r_{2j}) n_j

For fixed κ ∈ (0, ½) the objective is concave in `w`, so KKT finds the maximum at a vertex, an edge or by a
log-barrier ascent; `max_w ℓ` is scanned in `log(κ/(½ − κ))` and refined by Brent's method (`CONSTANTS.junction_fit`).
The two non-artifact components are oriented by fitted junction support (`m_2 > m_0` flips the minority-side rate
`κ → 1 − κ`, swapping genuine and reversed responsibilities), and the genuine sense rate is the `Beta(1, 1)` posterior
mean `(m + 1)/(R + 2)` over the reads credited to RNA. The channel is declared live (`fit.live`) only when:
1. the mixture beats `Binom(n, ½)` by the Occam penalty `½ log(n_reads) + ½ n_share_params log(m_tot)` (or one binomial
   rate for all reads beats the null by `½ log(n_reads)`);
2. for `m_tot > 1`, it also beats the symmetric mixture (`w_0 = w_2`) by `½ log(m_tot)` and the genuine-vs-reversed
   junction-support split has positive log Bayes factor (`_log_bf_split(m_gen, m_rev) > 0`);
3. `strand_is_live` holds on both the RNA-credited reads `fit.reads` and total `n_reads`.

Where every junction has depth 1 only the third is asked.

Near ½ the three classes merge, and the scatter of genuine junctions that all lean a little also fits many artifacts
beside a few junctions that lean far. In a library of 10 million fragments that leans to 0.498 and has no artifact at all,
that reading called 86 % of the junctions artifacts and put κ at 0.487, and a coin flip then counted for some 50 times
what it was worth. So where the κ found is weakly stranded (`strand_model.weakly_stranded`, §7.4), one rate holds for
every junction and κ is the pooled rate. Artifacts can only make its lean smaller
(`test_a_slight_lean_is_not_read_as_a_few_strong_junctions_among_artifacts`). The price is that a reversed junction is no
longer set aside in such a library. One that holds half of the spliced reads leaves no lean at all, and one that holds
more turns it over (`test_a_deep_reversed_junction_is_set_aside_only_where_the_strands_are_clear`).

Consumers see `n_same' = κ(n_obs + 2) − 1` clipped to `[0, n_obs]` when `fit.live`, and `0.5 · n_obs` when it is not
(`StrandModel.genuine_n_same`): RNA of a library whose strand was not learned lies on either strand alike, for
calibration, the drain and the EM's scorer. The lean of the few reads that failed to teach it is no better. One read is
all sense or all antisense, and scored at that rate no fragment on the other strand could be RNA
(`test_reads_that_teach_no_strand_leave_every_reader_at_one_half`).

---

## 6. The strand term has no overdispersion, and the junctions measure RNA's

The solve's strand term has no overdispersion. With intra-class correlation `od`, `Var(k) = n μ(1−μ)[1 + (n−1) od]`.
An object's strand counts cannot measure it.
**6a.** At gDNA's mean ½, exactly, for `n ≤ 3`: `BB(n, ½, ρ) = (1 − ρ) Bin(n, ½) + (ρ/2) δ₀ + (ρ/2) δₙ`, and `δ₀`, `δₙ`
are what pure single-strand RNA reads as κ → 0. So gDNA with a fraction ρ of objects pure RNA has the likelihood of
pure gDNA at `od = ρ`: composition heterogeneity reads as overdispersion unless composition is known from elsewhere.

**6b. RNA's own, from the junctions** (`junction_fit._strand_scatter`). At a splice junction composition is known: it is
RNA. So the junctions show how far the wrong-strand rate of one place lies from the library's. Let a genuine junction's
rate be Beta with mean κ and intra-class correlation ρ. Beside §5.4's other two classes, at its κ and `w`,

    ℓ(ρ) = Σ_j log[ w_0 BB(k_j; n_j, κ, ρ) + w_1 Bin(k_j; n_j, ½) + w_2 BB(n_j − k_j; n_j, κ, ρ) ],      σ = √(κ(1−κ)ρ)

ρ is taken at its maximum and stands only where it gains more than `½ log m_tot`, the Schwarz price of one number;
otherwise `σ = 0`. Real libraries show a scatter far past that price. Simulated ones, whose strand errors fall at one
rate, do not:

| | κ | σ | gain, nats |
|---|---:|---:|---:|
| K562 total RNA, 81 M pairs | 0.00074 | 0.0037 | 23,000 |
| K562 total RNA, no DNA added | 0.00073 | 0.0033 | 4,781 |
| K562 total RNA, half of the pairs DNA | 0.00075 | 0.0032 | 1,711 |
| simulated, aligned with STAR | 0.0099 | 0 | 0.1 |

*In a weakly stranded library* the classes are not told apart, and one rate holds for every junction (§5.4). Then `w = (1,
0, 0)`, κ is the pooled rate, and σ is all that takes a junction from it. Artifacts at ½ and reversed junctions are in it,
and the strands then count for less than they are worth. How much less hangs on how many of the junctions they are, at any
depth. Beside genuine junctions at κ = 0.2, artifacts that are 1, 5 and 27 % of them read as a σ of 0.02, 0.06 and 0.12,
and reversed ones that are 1 % as 0.05. Where a few junctions hold most of the reads, as under capture, artifacts with few
reads are many junctions. In simulated libraries with one probe a gene, artifacts with 1.4 and 5.5 % of the spliced
fragments were 7 and 9 % of the junctions, by the fit where 87 and 90 % of the strands are kept. At 80 and 84 % they read
as a σ of 0.07 to 0.08 and of 0.10. Real alignments hold too few to show. With 20 or 30 % of the pairs' strands swapped,
12 of the benchmark's STAR-aligned libraries read `σ = 0`.

*What it does to a count of gDNA.* Of an object's `n` fragments let `r` be RNA and `g` gDNA. The strands give `f_g`
through `p = ½ f_g + κ(1 − f_g)`, so a place whose own rate lies δ above κ holds `rδ` more fragments on the wrong strand
and is read as `rδ/(½ − κ)` more gDNA. How many are RNA only the same strands say, and the more they misread, the fewer
they show: RNA whose own rate is ½ is booked as gDNA altogether. Any of the `n` may be RNA, so the stated `log g` has a
further error beside the solve's own `e`,

    e_σ = 2σn / ((1 − 2κ) g),        e ← √(e² + e_σ²)

(`strand_balance.StrandBalance.with_scatter`), and none where the annotation admits no RNA. The booked count, though not
its logarithm, then lies no further from the truth in units of `e_σ g` than the place's rate lies from κ in units of σ:
`|g − g_true| = r|δ|/(½ − κ) ≤ (|δ|/σ) e_σ g`. An exon with 10,000 fragments of RNA in the deep K562 library is off by 75
fragments of gDNA this way, and by 5 through counting. Only the capture reader takes the wider error, and the scatter
itself where it asks what an exon's strands say (§11b). Where the channel is dead nothing changes, for no count comes from
the strands. Gates: `tests/test_junction_fit.py::TestScatter`,
`test_the_scatter_widens_an_error_by_what_the_strands_then_misread`,
`test_rna_that_is_booked_as_gdna_does_not_pass_for_known`,
`test_strand_errors_that_vary_from_place_to_place_are_not_capture`.

*What it is worth where the strands are weak.* 34 simulated captured libraries keep the strand of 60 to 80 % of
their fragments, by a share that differs from transcript to transcript (a standard deviation of 0.5 in its logit, 0.08 in
the share at 80 %):

| σ | `e_σ` | gene error | transcript error |
|---|---|---:|---:|
| of all junctions | of all `n` fragments | 2,828,474 | 12,745,238 |
| of all junctions | of the RNA booked | 3,593,500 | 16,008,983 |
| 0 | 0 | 4,766,796 | 25,703,346 |
| capture not read | | 3,221,126 | 16,184,864 |

Without capture, over 14 such libraries, the first three give 256,189, 269,083 and 306,098 of gene
error and 1,453,617, 1,618,061 and 2,061,118 of transcript error. 14 libraries with one share for every
transcript read `σ = 0` and do not change (`test_a_weakly_stranded_library_reads_the_scatter_of_all_its_junctions`).

---

## 7. Background rate

`gdna_density.one_sided_rate`. Transcription only adds fragments, so every density `n_i/E_i` over-reads gDNA and the
clean objects are on the low side. Under pure gDNA `n_i ~ Poisson(ρE_i)`, and De Moivre's identity is exact:

    E[(λ − N)₊] = ½ E|N − λ| = λ^{⌊λ⌋+1} e^{−λ}/⌊λ⌋!  =: D(λ),        F(ρ) = Σ_i (ρE_i − n_i)₊ − Σ_i D(ρE_i) = 0

solved by bisection: `F(0) = 0`, `F(0+) < 0` once any object is counted, `F` unbounded above, one positive root. gDNA is
no more than the fragments seen, so the root is sought below the pooled rate, which stands where chance puts it above.
Contamination only lowers `(λ_i − n_i)₊`, so the bias is one-signed, high. The pooled `Σn/ΣE` is reported beside it.
A region resolves a rate only above `~1/E` (Fisher information `ρE`); `ρ ≈ 0` does not prove absence.

**7.1 The intergenic background's law, and an intron's row.** `gdna_density.background_law`; the kernel's
`intron_row`. An intergenic region admits no RNA strand, so the intergenic pool is the library's one structurally pure
gDNA pool, though unannotated transcription, a copy-number change or a probe's reach can still move a region off it.
Pool and introns are each read with a two-part law: an object is at the background, its count a draw from
`NegBinom(ρE, s)`, or it is not. How often it is not, the pool's fit learns with the law. For the introns it is ε, the run
setting `calibration.intron_departure_prior`, or what a library's strands measure (§7.2).

*The fit.* With `φ = 1/s` the over-dispersion and `η` the share of regions that RNA reached, the pool's likelihood is

    Π_i [ (1 − η)·NegBinom(n_i; ρE_i, 1/φ) + η/((n_i + 1)·H) ],        H = Σ_{j=0}^{max n} 1/(j + 1)

for RNA can add any count, every order of magnitude alike. `ρ`, `φ` and `η` are fitted together, `ρ` and `η` each with
half an observation more than the pool holds (Jeffreys). Two limits come from what gDNA is. Transcription only adds, so
the likeliest `ρ` is sought up to `Σn/ΣE`. And gDNA lies everywhere, so `φ ≤ 1`: a wider gamma law of its level is
likeliest to be at none.

The likelihood has several peaks. A heavy region is the scatter of a wide law or the RNA of a narrow one, and seen from
far above its rate a pool with little gDNA is RNA throughout. So `φ` is walked an octave at a time, from 1 to the rate's
own uncertainty `1/Σn`. At each octave `(ρ, η)` is climbed twice, from where the last octave's climb ended and from the
octave of `ρ` that is likeliest at even odds of RNA, and the better end is kept. Then `φ` is searched about its best
octave. Neither start is enough alone: the first ended more than 100 log units short on 122 of 908 simulated pools, the
second 85 short on one of 762. With both, none of 420 pools and 585 saved libraries ended a hundredth short of an
exhaustive search.

*The rate is read once more, from the shortfalls.* RNA too thin to be told from scatter still raises the likeliest rate.
It raises what the objects fall short by less, so the law's `ρ` is the one-sided root of §7 at the fitted `φ`, each region
counted by its chance `w_i` of holding gDNA alone. Where seven regions in ten hold RNA of the gDNA's own size, the
likeliest rate is 2.0 times the gDNA's and the shortfalls' 1.7. The negative binomial's expected shortfall takes the place
of De Moivre's:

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
be 1.040. Held to the pooled rate, that library books 59,013 more fragments of gDNA as RNA
(`test_regions_an_aligner_loses_do_not_lower_the_rate`). A pool of a few regions can mislead it: where two of three hold
nothing and the third a million fragments, it reads three times the pooled rate.

It still errs toward too much gDNA where many regions hold RNA. The chance `w_i` is low for a region that holds nothing,
for nothing is also the likeliest single amount of RNA, so the shortfalls count for less than they are. With half of 1,000
regions transcribed the rate reads 1.33, 1.22 and 1.14 times the gDNA's at 300, 1,000 and 3,000 gDNA fragments, and with
eight in ten 3.8, 1.9 and 1.4 times. RNA scattered thinly over nearly every region cannot be told from gDNA by counts at
all, and raises the rate by 40 to 80 %.

*The row.* An intron's gDNA is one more draw at its own opportunity `E`, its rate uncertain, so
`1/size = φ + 1/(Σw_i n_i + ½)`. The draw is read through the intron's total count `C`. At gDNA share `f_g = σ(λ)` its
fragments, gDNA and RNA together, are expected at `ρE/f_g`, with the law's spread in both. Over the λ lattice, offset to a
maximum of 0:

    row(λ) = log((1 − ε)·NegBinom(C; ρE/σ(λ), size) + ε/(C + 1))

Its peak is `f_g = ρE/C`. A share far below the peak is refused too, because RNA in the amount it claims would have been
seen, and an intron holding nothing says the same of its RNA. A deep intron's peak can be narrower than a cell of the
lattice, so its own solve lays a node there (§9g). The row it sends is read at the lattice's nodes, and where the
background hardly scatters its peak can fall between two of them, at no measured cost. Before 0.9.0 the row priced the
gDNA part `g = C·σ(λ)` alone and charged nothing for the RNA `C − g`. On 33 in-scope libraries the total's form lowers
transcript error by 106,830 fragments (the worst library gains 9,565) and gene error by 72,981.

*The cap.* The row's lowest point below its peak is

    Δ = log[1 + ((1 − ε)/ε)·(C + 1)·NB_max] ≈ log((1 − ε)/ε) + log((C + 1)·NB_max)

the prior odds plus an Occam factor (`NB_max ≈ 1/(√(2π)·sd)`, the law's largest mass at `C`): 5.8 nats at ε = 0.01
for 65 fragments over a background of 2.3. Without ε that intron, 28 times the background, is priced at −154 nats,
which outweighs even ss 0.99 strand evidence. At a fixed departure `d` the uncapped row's push-back grows with depth
as strand evidence does, `C·(log d − 1) + μ` while `μ ≪ s`, so it overrules strand at every practical depth once
`d > e^{1+D(κ)}`, `D(κ) = ½·log(1/(4κ(1 − κ)))` per fragment between pure gDNA and pure single-strand RNA: 13.7× at
ss 0.99, 3× at 0.70. Capped, strand overtakes it at a fixed count in the local solve, about 10 fragments at ss 0.99 and 60
at ss 0.70 (20 and 100 for an intron at five times the background), never at ½.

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
at least what the prior gives up. A library whose strands say nothing returns `m0` with no evidence: a dead channel,
no single-strand intron holding a fragment, or no background.

`a_i` is the background's reading of the intron as the row makes it, so ε̂ is the weight of the row's flat part that
the strands support: how often the background misreads an intron. A departure of the intron's gDNA is one cause. A
sparse intron is the other. Where the background expects `μ < 1` fragments, more than one is an excess, and the row
reads an excess as RNA. At `μ = 0.2` a pure-gDNA intron at its background reads 51 % gDNA from one fragment and 14 %
from three (posterior means over the reference), against 50 % with no row. If those fragments are gDNA the strands say
so, and the library's ε̂ rises until its rows step aside for the strands. It says nothing of the intergenic pool, whose
regions depart at a rate of their own, fitted with its law (§7.1).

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

A locked object is gDNA until its own strands say otherwise. The posterior `(1 − ε̂)·a/L` would move an object whose
strands say nothing (`b = a`: one fragment) to `1 − ε̂` on the library's rate alone, so the weight the lock keeps is
that posterior over its prior:

    w = min(1, a / L(ε̂)) = 1 / (1 + ε̂·(b/a − 1)₊)

`b ≤ a` gives `w = 1` at any ε̂. Elsewhere ε̂ tempers how far the object's strands are believed, and `1 − w` is the
part of the posterior they added to the prior, `(P(departed | u) − ε̂)/(1 − ε̂)`, floored at 0. The object's gDNA
share is

    φ = w + (1 − w)·f̄,        f̄ = Σ_s b_s·f̄_s / Σ_s b_s,        f̄_s = (E[p | s] − q_s) / (½ − q_s)

the mean of a `Beta(u + 1, n − u + 1)` truncated to `p`'s range. The remainder is transcribed,
`(1 − w)·(b_s/Σb)·(1 − f̄_s)` on strand `s`, so the simplex closes. `Var(log φ)` is the spread of `log f` over the two
groups: 0 with weight `w`, and the departed posterior's `log f` otherwise, combined by the law of total variance
(`within + between`). The integral, `f̄_s` and the conditional moments of `log f` come from one quadrature in the log
domain, `numeric.beta_interval_moments`: 32 + 32 Gauss–Legendre nodes either side of the constrained Beta mode
`p* ∈ [x₁, x₂]`, out to `−55` nats below it, clustered by `t⁴` toward `f = 0` where `f_a < 0.1 f_b`. It is
deduplicated over unique `(u, n)` pairs in `lock_departure`. A one-sided lock shares a
fragment or two, give or take as much: `Var(log f) ≈ 1.6`, above the landscape's location floor.

The lock's booking is `φ·n`. Its belief is `(f₊, f₋, φ)` at `Var(log φ)`, which stands for both widths of §9g's read-out.
It is mostly the wider of the two, so the capture reader learns less from a departed lock than its strands say. A locked
slot is never solved, so every reader of `f_g × count` follows it, the landscape among them, and §7.1's law is handed the
count at `φ·n`. The two parts of `φ` differ. `w·n` is still a lock, a structurally pure gDNA count; `(1 − w)·f̄·n` is the
departed reading's estimate, with a width, as any single-strand slot's gDNA is. The sweep reads a locked slot's count as a
pure count, in the edge rule's floor on the exon beside it, and no single-strand slot floors its neighbour, so the sweep
is handed `w·n` (`calibrate._lock_belief`, `_locked_at`). A dead strand channel is read as κ = ½: `b = a`, ε̂ = 0, φ ≡ w ≡
1, and the run is the lock's bit for bit.

**7.4 Is an unstranded library's gDNA captured?** `gdna_density.above_background`, `excess_share_gain`, called by
`calibrate._captured_regime`. An `exon|intergenic` boundary where no annotated transcript continues holds gDNA alone, and
capture raises it. So does a copy-number change, an unannotated transcript or a run past an annotated end, in any
library. Each object is read as the solve reads an intron (§7.1, the row), at `ε = departure`:

    raised  ⟺  n > ρ·E  and  ε/(n + 1) > (1 − ε)·NB(n; ρ·E, s)

Let `x₁` of `n₁` gene edges and `x₂` of `n₂` intergenic regions be raised. With no capture an edge is raised for the
reasons an intergenic region is, at an unknown rate `q`, or for one of its own, at `ε`:

    H₀:  x₁ ~ Bin(n₁, q + ε),  x₂ ~ Bin(n₂, q)          H₁:  x₁ ~ Bin(n₁, p),  x₂ ~ Bin(n₂, q)

`G = max_{p,q} ℓ₁ − max_q ℓ₀`, 0 where `x₁/n₁ ≤ x₂/n₂ + ε`, and capture is read at `G > ½·log(n₁ + n₂)`, the Schwarz price
of the one rate `H₁` adds. `q` is fitted under both, so three intergenic regions that hardly measure it support little.
The test is of the two shares, not of how many edges are raised. More objects show the same excess sooner: 6 % of the
edges against 2 % of the regions gain 0.62 at 100 of each, against a price of 2.65, and 6.2 at 1,000, against 3.80. An
excess within the departure rate is never called, at any size.

Probes that miss the gene ends raise no edge, so the reading is a second sign (`calibrate`): the library is warned about
too where capture is seen to have added at least half of its exon RNA (`s ≥ ½`, §11). Neither sign changes a number.

*Which libraries are asked* (`strand_model.weakly_stranded`). Those whose strands have lost more of what they say than
they keep. With `p = κ + f(½ − κ)` the chance that a fragment of an object of gDNA share `f` lies on the RNA's strand, its
strand carries the information `(κ − ½)²/(p(1 − p))` on `f`. Of what a perfectly stranded library's carries it keeps

    4(κ − ½)² · (f/2)(1 − f/2) / (p(1 − p))   →   4(κ − ½)²   as f → 1

and the limit under one half is the rule: a library is asked below `κ = 0.854`. That is the kindest case, a silent gene
under capture, all gDNA. An object that is half gDNA has lost half at 0.878, one a tenth gDNA at 0.958. So between about
0.85 and 0.95 a captured library can lose gDNA to RNA and nothing says so.

On simulated unstranded 50-gene libraries of 200,000
fragments, the edges alone are raised in none of 52 uncaptured libraries and in 48 of 52 captured ones (the four that are
missed hold no gDNA). Where the probes cross junctions, they are raised in none of 8, and the reading warns of all 8.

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

`out[i] = raw[i](1 + P/R) = raw[i] + a_i`, `a_i = P·w_i/Σw` at `w_i = raw[i]`: an allocation echoing the current
posterior, hence neutral within RNA. `AggregatePrior::component_rna_prior_weight` generalises `w`; `pipeline.py` passes
none (issue #31). At `w_i = raw[i]`, `out[i] = 0` is absorbing: no prior revives a component
with no warm-start evidence, while a flat `P/n` (`P` a fragment count) would lift every component past VBEM's
activation point, reviving every shadow span.

### 9b.2 Cancellation of the grouped RNA prior under MAP

Under MAP `θ_i ∝ α_i`. When the RNA prior is shared in proportion to the evidence,
`c = 1 + P/R` divides out of every within-RNA ratio. With no locus gDNA candidate
the prior contributes `P log 1 = 0`. Remove it before assigning a starting vote to
a viable transcript with zero coverage. Multiplying only the positive votes by
`c` would otherwise change their ratio to this starting vote. If the sum of
explicit RNA weights exceeds `EM_LOG_EPSILON`, those weights determine the
allocation of the prior instead.

Under VBEM `θ_i ∝ exp ψ(α_i)`,

    ψ(c α_i) − ψ(α_i) = log c + (1 − 1/c)/(2 α_i) + O(α_i^{−2})

and the residual after `log c` normalises away is bounded by `1/(2α_min)`, vanishing as the locus deepens.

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
curvature never travels as evidence (`TRAPS: a-priors-curvature-is-not-the-datas-information`), and a slot whose data say
nothing sends nothing. An empty slot, one on a dead channel and one open to both strands have no strand row, for the split
of the last places the tilt alone. An intron in any of the three still sends its abundance row (`transfer_kernel.h`'s
`OwnRows::make_claim`).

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

**Both atoms always stand** (issue #42). A held RNA level on strand `s` says the least RNA of `s` the slot holds. It
enters every column's likelihood, the pure `−s` one's too, where the RNA of `s` is zero: it counts against that column by
as many nats as its own profile gives, and no more. Until 0.9.0 the pure `−s` column was ruled out wherever a profile on
`s` was held. A profile can rest on a few reads, and four stray ones moved 81 of an object's 1,000 gDNA fragments to RNA
(`test_vertex_reference.py`).

## 9g. The no-RNA hypothesis — the gDNA vertex as a hypothesis of its own

`rna_presence`; `native/psi_kernel.h`'s `solve_slot`; `calibrate._solve_with_no_rna`. §9's reference answers "how much
of this object is RNA", and by §9a its median cannot answer "none". Whether an object holds RNA at all is asked first,
per annotation class `c`: a region's type, at a boundary the unordered pair of types it joins, the slots that admit RNA
on both strands apart.

    no RNA    prior 1 − ε_c    f_g = 1: every unspliced fragment of the object is gDNA
    RNA       prior ε_c        the composition is ψ's, under Beta(½, ½)

**The atom.** Let `M(λ)` be the θ-marginal of ψ. Its reference weight is `r(λ) = √(f_g(1 − f_g))`, and the RNA hypothesis
spreads one unit of prior probability over the lattice's span in proportion to it, so with `R = ∫ r(λ) dλ` over that span
the density of the prior is `r(λ)/R`.

At the endpoint both RNA fractions are zero. The strand term reads `p = ½`, `n log ½`, on the lattice's own scale.
The landscape reads `log(n/E)` and the intron count law reads `n`. A tabulated composition message extends
by its last value. A delivered RNA profile extends by its first value at zero RNA density and uses the same additive
normalisation as the rest of its row. The tilt integral covers its entire domain at this endpoint. Its continuous
part has unit mass, and each pure-strand tilt has unit mass beside it (§9f). On the RNA lattice
the integration weights include the local angular step (§9e).

With endpoint log likelihood `ℓ₁` on this scale, the posterior odds are

    log B = ℓ₁ + log R − log ∫ M(λ) dλ
    log O = log((1 − ε_c)/ε_c) + log B
    p_slab = 1/(1 + O)

The kernel computes log odds before exponentiating. A deeply RNA-rich slot can therefore contribute finite evidence
thousands of nats below the best node.

**Where the posterior is read** (`lay_mesh`, `halve_cells`). On the lattice alone, a posterior narrower than a cell rounds
to a node and reports no error at all (issue #129). So the lattice is only where a mesh starts. First, nodes are laid
where a peak narrower than a cell can stand: at the strand cap, `f_g = 1 − |(u₊/n − ½)/(κ − ½)|`, and at the share an
intron's background explains, `f_g = ρE/C` (§7.1). Then a node *earns its place* where the straight line between its two
neighbours would misread the posterior by more than an even share of the mass for one node of the lattice, `1/K` (1/101 on
the default lattice, so a reported median lies within a hundredth of the mass of the true one). The cells on both sides of
such a node are halved, ψ is evaluated at their midpoints, and this repeats until no node earns another. The mesh follows
every peak a node stands on, however narrow it becomes, and nothing about it is set by hand. Between two nodes the density
is read as the exponential that joins them (`join`), so the error left in a quantile is a part of `1/K` of the mass. One
peak can still be missed: a both-strand object whose RNA levels come from neighbours far deeper than itself can hold a
spike inside a single cell, with no node on its flanks. With a tenth of that share, on 22 simulated libraries of 70,176
objects, one object moves by 144 fragments (3,383 to 3,239, true 3,004, without strands at 98 % gDNA) and no other by more
than 19. The summed error of a library in scope moves by at most 135.

The binomial likelihood, the reference, the fitted arm, the tilt integral and an intron's abundance row are evaluated at
each node. A delivered composition row is linear between the lattice's nodes, and delivered RNA levels keep their own
log-rate axis, so the mesh resolves the message it was sent, not one sharper than the lattice.

**The read-out** (`read_mesh`). For `O > 1` the median is exactly 1. Otherwise it is quantile `0.5/p_slab` of the RNA
hypothesis. The strand split is the ratio of the two RNA strands' means. How surely `log f_g` is known is read off two
central parts of the posterior, because two readers ask different questions. With `x(p)` the quantile of `log f_g` at `p`,
and 0 where that quantile falls in the atom,

    var   = [(x(.975) − x(.025)) / (2·Φ⁻¹(.975))]²
    error =  (x(.75)  − x(.25))  / (2·Φ⁻¹(.75))

A posterior normal in `log f_g` reads `var = error²`, and one that is nearly all atom reads 0 for both.

- `error` is set by where the mass lies, as the median is. It says whether a slot has a location at all, the landscape's
  location floor, and the capture reader (§11) takes it for what a count can teach. By the wider part an object holding
  two gDNA fragments and little else would be called unknown.
- `var` is set by what cannot be ruled out. The landscape weighs a slot that trains by it, so a slot that may hold no
  gDNA after all counts for little.

*Not the middle half for both.* A share ends at 1, so in a hardly stranded library the middle half is narrow where chance
makes a region of RNA lean toward gDNA and wide where it leans the other way. Only the first kind trains. At the weight of
its middle half it would teach the landscape that exons hold gDNA. By 95 % it is wide, because its posterior keeps more
than one part in forty at no gDNA, and it teaches next to nothing
(`test_strands_that_say_little_teach_next_to_nothing_whichever_way_they_lean`).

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
45,035, because what a count can teach is then set by the chance that it holds nothing.

The 95 % is the usual part and not a fitted one. The table gives the gDNA booked in the worst of ten uncaptured libraries
of RNA alone whose strands hardly lean, and the gene error of a captured library without strands at 1 % gDNA, every exon
tiled. All columns are from earlier builds of 0.9.0. In the first the middle half admits a slot and the 95 % weighs it,
the rule above. In the others one width does both:

| | the rule | variance | 95 % | 90 % | 80 % | 68 % | middle half |
|---|---:|---:|---:|---:|---:|---:|---:|
| gDNA booked where there is none | 6,346 | 2,882 | 4,908 | 6,112 | 25,090 | 89,076 | 169,944 |
| gene error under capture | 119,180 | 660,355 | 120,942 | 119,326 | | | 137,244 |

By the same rule the release books 11,431 on the worst of the ten, and its gene error on the captured library is 375,616
(0.8.3: 333,298). Later changes moved both, not the width (`DESIGN.md` §7.1, *Only the strands teach the first fit*).

**The fit.** A sweep that holds every eligible slot's atom at ε = ½ reads back `log B_i`. A class's slots then have the
likelihood `Π_i (ε + (1 − ε)·B_i)`, and with one pseudo-slot on each side, the prior Beta(2, 2), the log posterior

    Σ_i log(ε + (1 − ε)·B_i) + log ε + log(1 − ε)

is concave, each term the log of an affine function of ε. ε̂_c is the one root of its slope,

    Σ_i (1 − B_i)/(ε + (1 − ε)·B_i) + 1/ε − 1/(1 − ε)

by bisection (§7.2's form). A class of `n` slots that all refuse RNA reads `1/(n + 2)`, and one that all show it
`(n + 1)/(n + 2)`: the pseudo-slots keep the atom's odds finite. The final sweep holds each slot's atom at its class's
ε̂. Every eligible slot contributes, including a decisive vote for RNA at high depth. The estimated share is
conditional on the observed, uncertified population of this library and on its fitted landscape and messages.

**Certification.** gDNA cannot splice, so a spliced molecule proves RNA where it lay (`rna_presence.certified`). One that
crossed a boundary contiguously and spliced elsewhere certifies the boundary and both regions it joins. A junction's flux
at a boundary did not cross it: it certifies the region its molecules' bodies lie in, the low end's flux the low neighbour
and the high end's the high one. And a strand's RNA crosses its own exon|exon boundaries freely, so an exon that a
molecule of the strand certifies certifies the strand's whole exonic block, its exon regions joined by exon|exon
boundaries and those boundaries, and no exon that only the other strand has. A certified slot has no atom and does not
train ε; a slot is eligible if the sweep solves it and nothing certifies it.

**What it reads.** "No RNA" predicts `p = ½` at every κ, so the hypothesis has no strand gate: at κ = ½ the strand term
cancels in `B`, and the arm, an intron's row and the delivered rows decide alone. The endpoint arm reads the object's
full-count density, so where the landscape holds little gDNA at that density it weighs against the atom. The atom enters
one last sweep's solve and nothing else: the messages and the landscape are the refits', so against the refits' solve no
slot moves away from gDNA, and a slot with no atom is the same to the bit.

---

## 9h. The splice witness — what a slot's splices leave room for

Code: `splice_witness.py`, `splice_row` in `native/solve_kernel.cpp`. Gate: `tests/calibration/test_splice_witness.py`.

An unspliced fragment of RNA and one of gDNA look alike. But RNA that lies where a molecule can splice leaves spliced
fragments too, and gDNA leaves none. Let `F` (`foretold`) be the spliced fragments that a slot's unspliced ones foretell
if all of them are RNA, and `B` (`seen`) the fragments that bear RNA out there. Of the RNA whose span covers a junction
any share may be spliced there, all shares alike beforehand. So if the slot's RNA foretells `x` spliced fragments, what is
seen is one of `x` numbers, and RNA beyond what is seen is less likely in proportion. The row over the lattice is

    log P = −log max(1, (1 − f_g)·F / (B + 1))

It bounds the RNA from above and says nothing of RNA short of the bound. It is no composition of its own: no message reads
it, and off the exons no slot trains the landscape by it. An exon that has nothing else does so only where it speaks (`F >
B + 1`).

- *In an exon* the junctions are those by which a molecule leaves its exonic block (§9g), at either end. RNA is borne out
  by the fragments spliced there, and by the introns beyond: RNA left unspliced crosses the exon as densely as the introns
  beside it, so fragments no denser than the thinner of the two sides' introns need no splice. An intron too short to hold
  a fragment is empty whatever crosses it, and the fragments that lie over the exon's edge there say how dense that RNA
  is.
- *Off the exons*, in an intron and where one meets an exon, unspliced RNA is what was left of molecules most of which
  were spliced past the slot. It is borne out by the fragments spliced across it.
- A slot on which an annotated transcript of one exon lies has no witness, for that RNA has no junction. Where both
  strands may hold RNA the slot takes the strand whose RNA is the better borne out.

It is the only evidence of gDNA under a gene that needs no strands. The introns' departure prior does not read it (§7.2):
an intron of unspliced RNA lacks splices as one of gDNA does.

---

## 9i. The exons' own density law

Code: `calibrate._fit_gdna_hyperprior`, `landscape._render`, `DensityLandscape.curves`. Gate:
`tests/calibration/test_exon_law.py`.

The landscape is a sum of one kernel a slot, `K_i(ρ) = P(k_i | ρE_i)` at unit mass, each at its weight (`DESIGN.md` §7.1).
In a captured library an exon's gDNA level is drawn from another population than an intron's, since probes are laid on
exons. So two laws are fitted: `P`, from everything but the exons, as before, and `P_x` from the exons, from kernels that
are each placed by the law they start from,

    K_i(ρ) → K_i(ρ)·P_0(ρ) / Σ_ρ K_i(ρ)·P_0(ρ),        P_0 = P at the first refit, and P_x of the last refit from then on

This is one step of EM for a mixing density. An exon whose count is small has a wide kernel and lands where `P_0` puts it.
An exon whose gDNA cannot lie under `P_0` keeps its own place, and once enough do, `P_x` has their level. How unsure a
count is sets its weight and not its width.

*What it costs.* The solve before the first fit knows no law. Under much RNA it books some gDNA that the strands cannot
rule out, and those counts teach `P_x` that exons hold more than they do. Each refit gives back about a third. So a
stranded library with little gDNA or none is booked a few thousand fragments too many (110 to 3,409 of 10 million on the
ladder), and genes do not feel it.

*Who trains it.* `P_x` must learn from exons whose gDNA is known otherwise than by `P_x` itself, or it would confirm what
it has assumed. That holds where the strands tell the two apart (a live channel, and one strand alone that may hold RNA);
where no spliced molecule vouches for RNA (§9g) and either a neighbour hands the exon a composition or its fragments
foretell more splices than are seen (§9h); and where no fragment lies on it at all, which is a count of no gDNA at any
composition. The second kind bounds the exon's RNA and does not measure it. Before there is a law the solve takes such an
exon for gDNA to about the bound, whatever it holds, so it is asked from the second fit on. Strands that a library keeps
only in part (`4(κ − ½)² < ½`, under 85 %) are such a bound too: RNA that lands six to four on the two strands leaves room
for much gDNA, and they wait like the rest. Without an exon of the first two kinds there is no `P_x`, and exons read `P`:
the empty ones alone would say that no exon holds any.

*Who reads it.* An exon reads `P_x`, any slot off the exons `P`, and a boundary where the two meet `(P + P_x)/2`: a
fragment that crosses there lies in both, and either law may be its own.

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
motif not ambiguous) is booked spliced, so every path takes the RNA law and RNA's strand term — by the motif if the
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
can be at (none booked spliced) reads `A_p ← max(A_p, ρ̂_b)`, so gDNA-only copies at or below the intergenic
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
crossing captures there as the library's junctions read it. The best object beside a junction is one gDNA object's
own reading, the largest of four, and prices the junction it lies beside; passed on, it would carry that one
object's noise to every cut within a fragment of it. A crossing level is never one already raised, so nothing is
passed on twice. The rule only raises: a template with no junction (the locus gDNA, a synthetic span, a single-exon
transcript), a cut whose placements all stay home, and one level everywhere keep `c` to the bit. The split is taken
on the law the efficiencies are read on (`g`, §14), which the excess is carried from. One placement at a time it is
the place weight's rule (§15.2), and `tests/calibration/test_capture_eff_length.py` gates the two against every
placement of a template. What it assumes without checking: that a placement across a junction captures at that
junction's crossing level wherever it started. Under probes tiled along the transcript every such placement does.
Under a probe across the junction alone, a placement that starts far from the junction holds less of the probe than
the level says, and the cut reads high. It also takes the junction's level as read: a level the library does not hold
(issue #1) is carried to the cuts beside it.

**The junction cap, from RNA's own split** (`fit_junction_cap`). The saturation level `S` (below) is gDNA's, and gDNA
never deposits on a junction, so `S` says only what gDNA shows. RNA crosses the junction. In an exon region `A`
RNA and gDNA are the same placements under the same probes, so a transcript at rate `ρ_t` leaves `ρ_t S_t(A) c_A`
contained fragments in `A` and `ρ_t M_t(J) p_J` on a junction `J` priced `p_J`: the ratio is free of `ρ_t`. Over the
transcripts using `J`, with `A` covered by them alone and each object entering as the ruler enters it (§14.8),

    E[W_J] / E[m_J] = a_J / D_J,   a_J = mean_t [ M_t(J) + M'_t(J) (p_t,J − 1)_+ ],   D_J = Σ_{A beside J, its own} S(A) ĉ_A

over those transcripts `t`, in canonical uncaptured-baseline units (`baseline = 1`): `p_t,J` is the price the ruler
gives `t`'s cut at `J` (entering at `M_t(J) p_t,J` where `p_t,J ≤ 1`), the junction rule with the placements that leave
across the next junction at its crossing level where that is higher (the best part, above), and
`M'_t(J) = M_t(J)·S_J(g)/S_J(T_G)` the carried excess (`a_J = M(J) p_J` where nothing is carried and nothing leaves);
`W_J` is the junction's conserved spliced mass (`sj_conserved_mass`) and `m_J` calibration's unspliced RNA in those
regions (`count_rna_region`). As counts, with `a_J(C)` the term at cap `C`:

    W_J | W_J + m_J  ~  Binomial( q_J(C) ),        q_J(C) = a_J(C) / (a_J(C) + D_J)

    C = argmax_{C ≥ S}  Σ_J [ W_J log q_J(C) + m_J log(1 − q_J(C)) ]

over the junctions with a region of their own, a fragment in their footprint and a term the cap can move: their own price
(conservation's sum above `max(S, the best object beside)`), or the crossing level of a junction their placements leave
across (a sum above `S`). A junction's own price is constant in `C` below its best object and above its sum, and concave
in `log C` between, so the sum is not concave: it is maximised by an event sweep over a geometric grid from `S` to the
largest sum the fit reads (`CONSTANTS.calibration.junction_cap_grid_points`) and the first maximum is taken, so a cap the
counts cannot tell from `S` is `S`. The cap is one-sided (`C ≥ S`), and with no enrichment above the baseline
(`gdna_capture_weight = 0` or `S ≤ 1`) it equals `S`. The shares are the ruler's own, carried to gDNA's table as an
efficiency is (§14), so the fit and the lengths it feeds state one model. *Approximations* (issues #8, #136):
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
zero whatever its error. A positive one needs a finite `e_o²` and `k_o ≤ m_o`, since calibration books a share of what it
observed. Any other entry maps to `(0, 0)` and takes no part.

*Whether the library was captured, and the saturated level* (`_added_share`, `_heard`, `_saturated_level`). Capture that
raised an object's gDNA raised its RNA alike, so true readings are borne out by where the exons' fragments lie. Over the
objects that hold an exon base, exons and the boundaries at their edges, with an opportunity and a background to be read
against, let

- `n_o` be the fragments asked on the object. They are its certain RNA, the library's spliced fragments that fit one place
  (a pair whose gap the second pass closes across an intron among them), each at the better seen of the two boundaries
  that its junction joins, the one of the higher `(1 − 1/c_o)(1 − exp(−N_o))`, or half at each where neither is higher;
  and, where it is read as captured, `c_o > 1`, its gDNA as far as it is known, `u_o·1/(1/k_o + e_o²)`, `u_o` the
  conserved share of §11b;
- `c_o` its reading from what the solve is sure of (§11b), so that capture added `a_o = 1 − 1/c_o` of the fragments there,
  and `N_o` the gDNA the solve knows to hold its target bases, its own and its surroundings' (§11b);
- `y_o` and `z_o`, in `[0, 1]`, how far it says yes, it is captured, and no.

      y_o = tanh⁺(d_o/2),  z_o = tanh⁺(−d_o/2)               in a library that keeps its strands
      y_o = 1{c_o > 1}·(1 − exp(−N_o)),  z_o = 1 − y_o        in one that does not

`d_o` is what the object's strands say for its capture, in nats (§11b, *The exons decide together*), and `tanh(d/2)` the
difference between its two chances at even odds: 0 where it could be either, and wherever genes of both strands reach the
object. A library whose strands tell less than half as well as they could (`strand_model.weakly_stranded`) is asked as one
that keeps none. The objects that are read as captured, `c_o > 1`, are one group and the others another. In each group
`g`, of all fragments that say anything, one saying yes and one no to begin with (Laplace's rule),

    r_g = (1 + heard_g(n y)) / (2 + heard_g(n y) + heard_g(n z))

is captured, and what capture added is that part of the group's fragments:

    A = 1 + r_1 heard_1(n a) + r_0 heard_0(n),     s = A / (2 + heard_1(n) + heard_0(n))

    heard(x) = r + min(x_1, r),      x_1 the most that one gene holds of Σ_o x_o,  r = Σ_o x_o − x_1

- *What is decided.* Where `s/(1 − s) > ½`, capture added more than a third of the fragments and every reading stands as
  §11b has it. Elsewhere the reader stops, and every efficiency is 1. The bar is where the odds that capture added a
  fragment of the exons, taken as the worth of a chance of capture, leave not even a sure one above one half. It stands
  where reading begins to pay: 52 small panels with `s` between a third and a half make 3,429,371 fragments of gene error
  read in full and 4,741,371 unread, and of ten panels with less than a third reading helped two. A worth between a half
  and one, by which every chance was once scaled, was worse than reading in full, and often worse than not reading at all.
- *It runs low.* A loud captured exon hides its gDNA, so the RNA that can tell is mostly uncaptured, and `s` stays below
  the truth. On 22 captured libraries it is at most 0.03 above the share by the simulator's yields, heard in the same way,
  and as low as 0.54 where that is 0.99. It is what an uncaptured library must not pass.
- *Only certain RNA.* What is booked as unspliced RNA may be gDNA. In a library of gDNA alone it is all of it, lies on
  every exon, and would outvote the readings. It is asked only where not two genes of the annotation have a junction, so
  that no RNA can be certain. Where one gene holds all of that nothing is read.
- *And the gDNA of what is read as captured.* In most libraries it is little beside the spliced RNA. In one of gDNA alone
  it is all there is. Without it a few stray spliced fragments decide, an aligner's or the second pass's, that lie on
  whatever exon: with five of them, none on a captured one, a captured library of 9.9 million gDNA fragments read no
  capture and lost 3,824,122 of them to RNA. The background on the other exons is no witness. Every library has one, and
  asked as well it outvoted the RNA of small panels: over 22 small captured libraries of 50 % gDNA and more, gene error
  went from 216,000 fragments to 259,669. And the gDNA counts as far as it is known. Booked in full, it counted misread
  RNA as well: three uncaptured libraries of four whose strands are kept in part, and differ from place to place, were
  read as captured.
- *At one rate.* The strands are read at the rate that the junctions show, and unspliced RNA is taken to keep its strand
  as well. Were it to land on the wrong strand twice as often, an uncaptured library without gDNA would be read as
  captured. The deep exons of public libraries land there less often than the junctions do: 0.0001 against 0.0008 of the
  fragments in K562, and 0.006 against 0.017 in SEQC2.
- *The strands and not the booking.* A library with next to no gDNA has a few of a thousand RNA fragments booked as gDNA:
  fragments of the strand channel's error, and RNA of the other strand. They lie on as many exons as hold them, at any
  level, and the fit reads them as places captured hundreds to millions of times. The object's own booking bears that out,
  for it is what was read. Its strands do not, once they allow for both (§11b).
- *Two groups.* Captured RNA is loud, and a loud exon hides its gDNA. In a simulated library with one probe in each of 300
  genes the captured exons that are read so can tell for 30 % of their RNA, and the exons without a probe for 47 %. Asked
  in one group, the second outvotes the first: `s` is 0.28, and in two groups 0.39, where the truth is 0.49.
- *Without strands* no object can tell what is booked on it from RNA. gDNA must be known around one that is read as
  captured for it to say yes, and all else says no. Letting an exon say no only as far as it holds too few fragments for a
  captured place gives odds of 4 to 19 on uncaptured libraries without gDNA.
- *The part `a_o`.* A level of 1.3 on every exon is what uneven alignment leaves, and `1 − 1/1.3` of the RNA is not half.
- *`heard` keeps one gene from deciding.* RNA is counted in fragments, and one gene can hold most of them. It counts for
  no more than all the others together in every sum, so what one gene alone shows is not capture, and a panel of one gene
  is not read. A gene here is a set of exons that touch or that an annotated junction joins, with the boundaries at their
  edges: where one loud RNA may lie. It says nothing about probes, and no reading is shared across it.
- *One place.* The tally keeps what share of each object's fragments fit one place (`scan_payload.OnePlaceShares`), and
  `n_o` counts at that share. A place is the EM's (§15.1). A fragment that fits several lies at one of them by a draw,
  which says nothing about the others.
- The saturated level `S` is the lower weighted median of the readings that the objects' own booked counts give, before
  the exons decide together, each weighed by the RNA that capture is seen to have added there, `(1 − 1/c_o)(1 −
  exp(−N_o))` of all of its RNA. The loudest gene weighs as the next loudest, so that none sets it alone.

Gates: `test_the_library_is_read_by_the_share_of_its_exons_fragments_that_capture_has_added`,
`test_a_gene_is_the_exons_that_touch_or_a_junction_joins`, `test_one_loud_gene_does_not_show_capture`,
`test_a_library_with_no_capture_reads_1`, `test_the_other_strands_rna_is_not_capture`.

Every region and boundary publishes its reading in units of the uncaptured background. Where none is above 1 the weight is
published as 0, and `S` as 1.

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

A probe captures fragments. Nothing says where the probes are, and a design may probe one exon of a gene of a hundred,
every exon of a small one, or an intron. What is known is reach: a fragment is captured by the target bases it holds, so
two objects whose fragments can hold the same base are captured alike as far as they do. Nothing else is assumed. How
often two exons farther apart are captured alike differs from design to design, and is learned (*The exons decide
together*, below).

**The uncaptured mean.** `μ_o = ρ_r S_o`, with `ρ_r` the uncaptured gDNA rate on the object's own reference sequence, read
from that sequence alone (`reference_rates`). A cell holds thousands of mitochondrial genomes, and in the K562 libraries
that genome's intergenic sequence stands 3,000 to 75,000 times above the nuclear background, as its genes do, with no
probe near. Over the reference's intergenic regions `ρ_r` is §7's one-sided root at the library law's size `1/ψ` (§7.1),
and `½/E_r` where their opportunity `E_r` holds no fragment. How far an uncaptured object lies from its mean is that law's
`ψ` on every reference. A reference with no intergenic sequence is read on its other objects none of whose fragments can
hold a target base. One with neither, a spike-in that is exon from end to end, says nothing of its uncaptured gDNA: its
objects read 1 and teach nothing. And a library whose intergenic regions hold no fragment at all shows no uncaptured gDNA,
so it has no unit to read capture in, and none is read.

*What it leaves.* A rate's error is common to every object of its reference, and the reading counts it as each object's
own. So a sequence whose rate is read from a handful of fragments can be read high as a whole. In simulated uncaptured
libraries of 120 genes beside a small genome of 30 or 300 copies, about one draw in a hundred is read as captured with
strands, at most at 1.1×, and none of 960 without. Giving a sequence its own rate only where it leaves the library's was
worse on an earlier build: that genome's exons reached 165×. Adding to `ψ` what the reference's own `n_r` fragments leave
unknown of its rate, `1/(n_r + ½)`, changed nothing over 596 libraries.

**What a fragment can hold.** A *target* base is an annotated exon base. For object `o`, let `t_o(x)` be the chance that
one of its fragments, with a length drawn from the gDNA law `f`, holds target base `x`. A region's fragments are the
contained ones and a boundary's the crossing ones. Two objects share a base when both can hold it. What a base drawn from
`o`'s fragments sees of the other objects is

    K_o = Σ_x t_o(x) Σ_{j≠o} u_j·k_j·t_j(x) / Σ_x t_o(x)

and `M0_o`, `MT_o` are the same sum for the background's expected count `μ_j` and for `μ_j·T_j`. The conserved share `u`
is 1 for a region and the boundary's own share otherwise (§11). Reach is not a parameter: it ends where `f` does. The
sums are exact in `f`, and cost one pass over the bases.

**How much target a fragment holds.** Capture rises with the bases a probe can grip, up to a full grip of `b` bases:

    T_o = E[min(target bases held, b)]/b        efficiency_o = 1 + c·T_o

**What a count is worth.** The solve states `k` with a log error, which with the strands' scatter in it (§6b) is `e`. The
log of a Poisson count has variance `1/k`, so `k` known to `e` weighs as the `1/(1/k + e²)` fragments that would leave the
same error. Where a place's level is read, `k` and `μ` are therefore both scaled by `1/(1 + k e²)`, and `K`, `M0` and `MT`
by `1/(1 + K E²)`, `E` the mean error of `K`'s fragments. So 100 fragments known to 0.5 weigh as 3.8, and ten neighbours
that share an error are no surer than one: their errors are not averaged down as independent ones would be, because the
solve carries a level from one object to the next. `N_o`, what the solve knows to hold `o`'s target bases, is `k` and `K`
so scaled, added.

*The six numbers below are not fitted so*, in a library that keeps its strands. The weight falls with the count itself and
with the RNA beside it: an object without a fragment is known to hold no gDNA, and one that holds some is known the less
the louder its RNA. So a population of places captured alike looks like one where the quiet are captured and the loud are
not. They are fitted to the counts as booked, `e = 0`. In a library without strands a count under RNA is the solve's
guess, and only its error says so: there they are fitted to the counts at their worth
(`test_the_numbers_are_fitted_to_the_booked_counts_where_the_strands_tell`).

*A booked count is a mean.* `k` is a share of an object's fragments and need not be whole, and no object holds a part of a
fragment. One of 0.4 is one fragment four times in ten and none otherwise. So wherever a law of counts `P` is asked for a
booked `k` with `j ≤ k < j + 1`, it gives `(j + 1 − k)·P(j) + (k − j)·P(j + 1)` (`log_booked`). A law of parts of
fragments does not exist, and its formula at such counts does not sum to 1: read through it, a few hundredths of a
fragment on every exon spoke for capture on all of them.

**The likelihood.** A place is captured with probability `π`, at a level `c` that is Gamma with mean `X` and relative
variance `V`. An object shares the capture of what surrounds it with the chance `q`, and then the part `ν` of `V` is
common to them and the rest, `φ = V − ν`, its own. Otherwise it is captured, or not, by itself, as an exon that a probe
covers in part may be, or an intron that holds one. How alike the library's captured places are says nothing of such an
object, so only the mean of its level is taken as known: its law is the exponential of mean `X`, whose relative variance
is 1. The uncaptured mean varies from place to place by the relative variance `ψ` above, and `V` holds whatever varies
under capture. With `NB(m, v)` a count whose Poisson mean varies about `m` by the variance `v`, `L = M0 + X·MT` and `g =
P(captured | K_o)`,

    K_o ~ (1 − π)·NB(M0, ψM0²) + π·NB(L, ψM0² + ν(X·MT)²)

    k_o ~ [q(1 − g) + (1 − q)(1 − π)]·NB(μ, ψμ²)
          + q·g·NB(μ(1 + c̄T), ψμ² + (ν̄ + φ)(c̄T·μ)²)
          + (1 − q)·π·NB(μ(1 + XT), ψμ² + (XT·μ)²)

`c̄` is the level to expect at the object given what surrounds it, and `ν̄` how far off that may still be. They are what
`K` leaves of the common level: the peak in `log c` of the prior and of `K`'s Poisson likelihood of mean `M0 + c·MT`,
counted at the share `κ` of its scatter that is counting, and one over the information there,

    (1 − c̄/X) + νκ(K·s − c̄·MT) = 0,     s = c̄·MT/(M0 + c̄·MT),     κ = L/(L + ψM0²),     ν̄ = ν/(1 + νκK·s²)

With nothing around, `K = M0 = MT = 0` and an object is read by itself, captured with the chance `π`. The three ways are
kept apart because a high count beside dark surroundings and one beside bright surroundings say different things of its
level: an exon probed by itself takes the library's level, not that of a neighbour it does not share. The six numbers `(X,
V, ν/V, q, π, b)` maximise

    Σ_o w_o [ log P(K_o) + log P(k_o | K_o) ]

over the objects with `T_o > 0`, `w_o` the object's conserved share (L-BFGS-B on the analytic gradient; `b` is piecewise
smooth, with a kink at every whole base, and its slope is taken from the right).

*Both terms.* `log P(k_o | K_o)` asks how well its surroundings predict an object, and `log P(K_o)` how likely the
surroundings are themselves. Only the second says how many of the library's places are captured, since the first is
silent wherever the surroundings are clear. Without it `π` is left to the few objects that nothing around explains. In
made-up genomes where a gene of a hundred exons has one probe it then reads anything from 0 to 0.46 over eight draws,
and 0.055 on each of them with it. A panel's thinly covered exons are read by that number: over 58 simulated stranded
captured libraries, leaving the term out costs 188,638 fragments of gene error and 790,047 of transcript error. Two
separate shares, one for the surroundings and one for an object captured by itself, gain nothing: over 35 libraries of
ordinary depth gene error rises by 5,517 fragments and transcript error by 54,122.

The sum is a composite likelihood: an object's fragments also count in its neighbours' surroundings. That leaves the
fitted numbers consistent and makes their curvature too sharp, and no standard error is read from it. It is also rough
where fragments are few, because `K` is a sum of parts of fragments, and the negative binomial's formula at such counts
does not sum to 1.

*Where it starts.* The same excess can be a few places captured much or many captured a little, and each can be a peak.
The excess itself is known: what the objects above their mean hold beyond it, `S` times what the background expects of
all. A level `c` stands at the odds `S/c` of a captured place, which give an excess of `S·c/(S + c)`, nearly the whole
where `c` is high. The fit looks along that line, at levels an octave apart, from the most that any object's raise asks
for down to where all places but one are captured, with the bait at one base, where any base of the target catches a
fragment whole. Below `c = S` the line cannot hold the excess, but peaks are found there too. It climbs from every peak of
the line, and the highest end stands (`test_the_fit_ends_at_the_highest_peak`). Neither end of the line is set by hand.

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
away from 0 and from 1, `n = Σ_o w_o` the library's objects: less than one of them cannot be told from none. Nearer the
end the first object that differs is all but ruled out, its likelihood is a cliff, and a climb that steps there stops at
the foot of it (`test_one_exon_that_contradicts_its_surroundings_does_not_stop_the_climb`).

*The level's spread is at most 1.* The Gamma's density goes as `c^(1/V − 1)` toward zero: past `V = 1` it is infinite
there, the likeliest captured level is none at all, and "captured" would describe the uncaptured. `V = 1` is the
exponential, the law that knows a level's mean and nothing more.

**Off the target.** A probe may lie where no exon is annotated. An object whose fragments can hold no target base, such as
an intron away from its exons, has nothing around it, and how much of a bait its fragments fill is not known. It is read
by itself, at `T = 1`, and takes no part in the fit. How many of the exons are captured says nothing of it: its chance of
being captured is not `π` but the run setting `calibration.intron_departure_prior`, 0.01. Read at `π`, a panel that probes
every exon would call an intron with one stray fragment captured (`test_an_intron_is_not_captured_because_the_exons_are`).
The `ε` a library's strands measure (§7.2) is not used, because it also rises where sparse introns are misread, which says
nothing of probes. At a chance near 1 a third of the objects off the exons of a simulated tiled panel would read captured,
against none at 0.01.

**The reading.** Given that `o` is captured, as what surrounds it is or by itself, its efficiency is the Gamma that the
level's law and its own count leave,

    shape  m²/v + k,     rate  (m/v + 1)·μ,        m, v the mean and the variance of that way's NB above

With `p₁`, `p₂` the posterior probabilities of the two ways, the reading is the median of `(1 − p₁ − p₂)·δ_1 + p₁·Gamma₁ +
p₂·Gamma₂`: exactly 1 where being captured is the less likely, never under 1, and otherwise found by Newton's steps inside
the bracket of the two Gammas' own quantiles. The median is the value that minimises the expected absolute error, which is
the error Rigel is scored on.

**How high from what is sure, whether from what is booked.** A place's level and the odds between the two ways of being
captured come from the counts at what they are worth. Whether an object is captured at all is asked of the counts as
booked, because that is the count the EM's prior holds it to: an exon booked with ten gDNA fragments where the background
expects one needs a length that explains ten. So with `p` read from the counts at their worth and `p°` from the counts as
booked, the two ways are held at

    p_j · (p°₁ + p°₂)/(p₁ + p₂)

Asking which way of the booked counts too would leave the exons loudest with RNA to their own unsure count: in a tiled
panel such an exon is booked a little off the level around it, passes for captured by itself, and reads up to twofold off.

**The exons decide together.** That holds for an object that shows its gDNA. A loud exon hides it: the solve holds most
exons to be uncaptured, so where the strands cannot say otherwise it books what an uncaptured exon would hold. On the loud
captured exons of small tiled panels it books 0.1 fragments where 4 to 14 lie, to a log error of 0.8. Read as evidence,
that count speaks against capture by 3 to 6 nats, and it is nothing but the prior. So every object that can hold a target
base says for its own capture, with `m₁ = μ(1 + XT)` and `v₁ = ψμ² + V(XT·μ)²`,

    s = max( log NB(k; m₁, v₁) − log NB(k; μ, ψμ²),
             log Σ_G c(G) NB(G; m₁, v₁) − log Σ_G c(G) NB(G; μ, ψμ²) )

The first is the count as booked. In the second any `G` of the object's `n` unspliced fragments may be gDNA and the rest
RNA, any number of it as likely as another. `c(G)` is the chance of its two columns. Where the annotation admits RNA of
one strand, `a` of the fragments lie on the column that this RNA reaches only by the channel's error `κ' = min(κ, 1 − κ)`:

    c(G) = Σ_x Bin(x; G, ½) · R(a − x; n − G)

`x` of the gDNA lie there and `a − x` of the RNA. `R` is the binomial at `κ'`. Where the junctions show that the error
scatters from place to place, with the standard deviation `σ` (§6b), it is the beta-binomial of the mean `κ'` and that
scatter, whose Beta has the size `κ'(1 − κ')/σ² − 1`. Where the annotation admits both strands' RNA or none, and in a
library without strands, any number of each strand's RNA is as likely as another, so `R = 1` and the columns say only that
neither holds less than its gDNA. A small count so speaks against capture as far as the strands would have shown a
captured place's gDNA, and no further.

*Why the scatter belongs in it.* Under much RNA the strand error alone puts more fragments on that column than all the
gDNA does, and a place's own error is off the library's by more than counting. In one library of 50 tiled genes an exon
of 211,857 fragments holds 1,095 of gDNA. 2,068 of its fragments lie on the other column, where `κ' = 0.0109` puts 2,316.
Under one error for every place that denies the capture by 14 nats, over neighbours that show it, and the gene beside
takes 200,000 of the RNA. At the junctions' own scatter, 0.0061, the exon says 0.1 nats, which is nothing.

*The sums.* Both go in steps of `√(m/2)`, with `m` the distance in fragments to the nearest count at which one of the
factors begins or ends, since a factor is about `√m` wide there, and the trapezoid takes what lies between. That over `x`
ends where its terms are lost beside the largest. That over `G` ends where both laws of the count alone are lost beside
its largest term, for a count's law has one peak and `c(G)` may have two: a deep object with most of its fragments on the
other column holds a little gDNA beside RNA of a large error, or next to nothing but gDNA, and what lies between is less
likely than either. The word lies within 0.05 nats of the sum over every count, and `E[G]` below within 1.5 %. Gates:
`test_what_an_objects_own_fragments_say_is_its_definition`, `test_strands_with_two_peaks_are_summed_over_both`,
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
0.50, 0.19 and 0.08. An exon is joined to its end by `a = t + (1 − t)·q`: for sure where they share a base, and as often
as the library shows where they do not. The two ends of a splice share none, and theirs is `a = q′`. Gates:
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

*What is learned.* `q` and `q′` are the likeliest shares of links whose ends are one draw, with one link sure to be and
one sure not to be counted besides, and in `q` each link counts as far as its fragments do not reach. Over 250 captured
libraries the median of `q` is 0.887. The simulator's own capture gives 0.751 by the same law, so `q` is learned too high,
in 238 of the 250. The true one in its place reads no better: 0.532 doublings against 0.494, by the measure below. Where
every exon is tiled the two ends of a splice are captured alike in 0.84 of the cases, with one probe a gene in 0.30, where
whole exons are drawn at random in 0.12, at 5 % gDNA.

*What the reach is worth.* With one number for every length, `a = q`, a chance falls with the number of cuts passed and
not with the bases: over a region of 4 bases, between two cuts that nothing speaks at, it fell from 0.94 to 0.82. Against
that rule the reach brings the readings' error over the 250 libraries, each object weighed by its RNA, from 0.539 to
0.494 doublings, lower in 99 of them and higher in 22. Panels that probe every other exon are the exception,
0.446 to 0.498 over six libraries. The counts it moves little. Over 753 other libraries it takes 2,660,090 ± 1,358,079
fragments off the transcript error of 270,922,025, lower in 182 of them and higher in 85, and 391,641 ± 296,877 off the
gene error of 32,739,408. With 41 more, drawn again from designs picked because an earlier version had lost on them,
neither moves beyond noise. What it gives for certain is an answer that does not turn on how the annotation cuts an
exon. A little doubt about the short exons changes nothing, so none is chosen: held to at most
0.9999 the chance gives the same error, and held to 0.99 one of 0.495.

A link that would close a loop is left out, so that no word comes back to the object that spoke it. The edges come first
and then the splices, the more RNA crosses one the earlier. On the trees that remain one pass up and one down give every
chance `P_o` exactly (`native.chance_together`).

*A fragment is heard once.* One that crosses several boundaries is counted at each of them. Were it a witness at each,
what an exon says would turn on how many transcripts end inside it. So a boundary says `w_o·s_o`, with the conserved share
`w_o` of the fit above, by which the boundaries that a fragment crosses divide it. A region's own fragments lie whole in
it, and its word stands as it is. Six gDNA fragments lie across a silent exon of 160 bases, say, whose neighbours are not
captured: it is captured with the chance 0.96 where nothing cuts it, 0.76 where annotated ends cut it into four pieces and
0.72 where they cut it into sixteen. With a witness at each cut the three were 0.99, 0.01 and 0.00
(`test_a_fragment_that_crosses_many_cuts_is_heard_once`).

Together with links between ends, and not between whole exons, this brings the readings' error over the 250 libraries from
0.505 to 0.494 doublings, lower in 82 of them and higher in 29. Over 753 other libraries it takes
4,934,764 ± 1,282,718 fragments off the transcript error of 273,196,699, and gene error does not move beyond noise
(−112,852 ± 306,373 of 32,460,620).

*What such an object is read at.* `P_o` stands in the place of `p°₁ + p°₂` on every object that holds an exon base. An
object whose strands tell gDNA from RNA is read by them in two steps, and so is any other that only its neighbours show to
be captured (`native.PlaceEvidence.posterior_by_strands`).

First the surroundings are taken anew. In the captured sum above the strands of each such object leave it `E[G]` fragments
of gDNA, with a standard error `e` of the log. These stand in the place of its booked count and error, and `K`, `M0` and
`MT` are summed from them as before: each object at its whole `E[G]`, and the sum scaled by `1/(1 + K E²)`, `E` the mean
error of `K`'s fragments. So a loud exon, whose strands say little, also takes from the word of its quiet edges: 500
fragments known to 1 beside 20 known to 0.05 are together worth about one.

Then the object's own strands are weighed against what the surroundings lead to expect. In either way `w` of being
captured, as they are or by itself, its count follows a law of the mean `m_w` and the variance `v_w` of that mean, as
above, and

    p_w ∝ P(w | K)·Σ_G c(G)·NB(G; m_w, v_w),        Gamma_w:  shape m_w²/v_w + E_w[G],  rate (m_w/v_w + 1)·μ

with `c(G)` the chance of its two columns if `G` of its fragments are gDNA, RNA of the other strand allowed for
(`other_strand`, below), and `E_w[G]` the mean of `G` in that sum. The reading is the median at the chance `P_o`. An exon
whose strands say nothing reads the level of its surroundings, one with little RNA the gDNA fragments that its strands
show, and one that holds RNA of the other strand not the many fragments that the solve books for it
(`test_the_posterior_by_strands_is_its_definition`, `test_a_captured_library_full_of_the_other_strands_rna_is_read`,
`test_a_loud_exons_misread_rna_is_not_taken_for_an_amplified_segment`). Where the annotation admits RNA of both strands,
and in a library without strands, an object that its own count shows is read by that count.

*What it cannot see.* The sums `E[G]` are taken against the range of the library's levels. An exon that holds ten times
the gDNA of a captured place, as on an amplified segment, is likelier to hold RNA of the other strand, by that range
alone, and so is each of its neighbours. Summed they say the library's level, though together their quiet edges rule it
out. Weighing each neighbour's word at every level, and not its one number, would hear that.

*Where the probe lies in a long exon is not known.* A probe over one end of an exon of a thousand bases leaves most of it
uncaptured, and an untranslated tail is often left out of a panel. Such an exon, too loud to show its own gDNA, is read at
the library's level all along, because its captured end speaks for it at `q`, and so do the exons spliced to it through
their ends. The counts do not tell how far to believe them. Of the exons longer than a fragment with one captured end, the
captured part over what that end's fragments reach has the median 1.5 where coding bases are tiled, 3.3 with one probe a
gene and 0.1 where probes lie over exon ends. Two remedies were tried on the 250 libraries. A long exon read at no less
than its captured ends' fragments hold of it brought the error from 0.507 to 0.484. But then the ordinary exon is read
worse: with every exon counted alike the error goes from 0.105 to 0.120, and what is read too high does not fall. Taking
an exon's two ends and its inside together, as eight states, gave 0.504 where the error was 0.505. So the limit stands,
and only a panel's own coordinates can lift it.

*How sure it is.* The chances were held against the simulator's own capture in the 250 libraries. Where two or more
neighbours of an exon or edge are captured, 93.6 % are, and the chances say 95.2 %. Of the loudest hundredth of a
library's exons and edges, which hold 83 % of the RNA, 60.8 % are captured, and the chances say 56.8 %, though the share
`π` of all places is 0.026. They are wrong at two ends. An object that says nothing for itself, or speaks against its own
capture, and is given 0.98 or more by the others is captured in 66 % of the cases, where 99.9 % are expected: each
neighbour is taken for a witness of its own. What is captured of them holds 99.5 % of their RNA. And of the loudest
hundredth given a chance between 0.01 and 0.5, 77 % are captured where 18 % are expected, and all of these read 1.

**The other strand's RNA** (`other_strand`). Where the annotation knows transcripts on one strand alone, the solve books
what lies against that strand as gDNA. RNA that nobody annotated lies there as well: in 81 million pairs of K562 total RNA
it covers 11 % of the exon bases. An exon that holds it has many times the background's gDNA booked on it, and RNA of its
own that bears a capture out. Its own strand gives it away, because gDNA lies on both strands. Of the `n` unspliced
fragments of an object whose annotation admits one strand, let `a` lie on that strand's column, each with a chance `p`:

    G   gDNA alone                      p = ½
    O   gDNA, and RNA of its own        p = f/2 + (1 − f)·κ            f of density 2/(2 − f)² on [0, 1]
    X   gDNA, and the other strand's    p = f/2 + (1 − f)·(1 − κ)      f flat
    B   RNA of both strands             p = t·κ + (1 − t)·(1 − κ)      t flat

    N(a) = (G + O)/2        A(a) = (X + B)/2        d = log [A(a)/(1 − A(n))] − log [N(a)/(1 − N(n))],   0 < a + 1 ≤ n

*What is chosen here.* An object holds RNA of its own or none, as likely as not, whatever lies on the other column. Where
it holds some, its share `t` of itself and what the other column holds is flat, under `N` and under `A` alike. Beside
gDNA, of which this column holds as much as the other, the object's gDNA share is then `f = 2(1 − t)/(2 − t)`, whose
density is the one above. Beside the other strand's RNA there is gDNA in some amount (`X`, `f` flat, the locks' departed
law of §5.3) or RNA of the object's own (`B`), as likely as not. A flat `f` in `O` would hold the object's own RNA to be
twice as much beside gDNA as beside the other strand's RNA, and every object with plenty of its own would speak for gDNA
by `log 2` whatever lies across. Those objects carry most of the RNA. In the deep K562 library the share found is 0.86 by
the law above and 0.65 by a flat `f`, which leaves a weight of 0.10 where this leaves 0.02.

*Given that it speaks.* The other column is where gDNA can be told from an object's own RNA, so gDNA is booked on it
mostly because a fragment lies there. Each law is therefore taken given `a < n`, and an object with a single fragment says
nothing, as it must. Many of the exons and edges asked hold three fragments or fewer. Taken without the condition most of
those would hold the other strand's RNA (`test_gdna_is_not_the_other_strands_rna`). An object with nothing on the
other column is asked too, where what surrounds it looks captured. It has nothing to say and takes the set's share.

*The share.* `ε̂` is the share of the exonic objects that hold such RNA. It maximises

    log ε + log(1 − ε) + Σ_o v_o log(1 − ε + ε e^{d_o}),       v_o = (p₁ + p₂)(1 − e^−N_o)

concave in `ε`: an object counts as far as it is read as captured and its gDNA shows at all, and one object sure to hold
the RNA and one sure not to are counted besides (Laplace's rule). Without those two, a set in which few speak runs to 0 or
to 1 by chance (`test_a_set_that_says_little_stands_at_even_odds`).

*What it does.* `ε̂` enters the word of every object whose strands tell gDNA from RNA. Its two columns are then as likely,
if `G` of its fragments are gDNA, as

    (1 − ε̂)·c(G) + ε̂·c*(G),        c*(G) = Σ_x Bin(x; G, ½) / (n − G + 1)

`c*` is the chance where RNA of both strands lies beside the gDNA, any split of it as likely as another. So the word
allows for that RNA in everything it is asked: the level an exon is read at, what it says for its capture to its
neighbours, and whether the library was captured (§11). The more of the library's exons hold such RNA, the less any exon's
other column says for gDNA, and the more its own column must bear it out.

Calibration's booking stays: it books that RNA as gDNA, and the EM must find room for it where it lies. Nothing is handed
back to the solve, and no such object is kept from teaching the six numbers.

*What it leaves.* An object rich in RNA of its own says nothing, however much lies across. At 0.1 % gDNA, where this RNA
outweighs the gDNA on the captured exons, it also moves the six numbers.

**What the numbers mean.** `b` is what a fragment must hold for full capture in this model. It is not a probe's length:
stranded libraries simulated with the same 120-base probes fit it anywhere from 1 to 250, because it also absorbs how
probes sit on exons. `q` is what separates designs. It is near 1 where probes tile, and lower where they capture single
exons.

---

## 12. The flux price's witness — the column count on the protocol's share of the opportunity

`transfer_kernel.h`'s `OwnRows::make_flux`, `lane_receive`. A certified flux at an exon's junction — count `c_J` at route
rate `r_J`, in whole-strand units since `sj_count` and `route_rate` are keyed by the junction's strand — is priced by
`step_price` (§3.5h) against the exon's witness: the unspliced count on the column strand `s`'s RNA reads on. Under read
rate `κ_read = max(κ, 1−κ)`,

    E[c_s] = κ_read R_s + (1 − κ_read) R_o + g/2

so on the exon's whole opportunity `a_r` an agreeing pair would read a false disagreement `log(κ_read)²`. The column is an
opportunity of `κ_read · a_r` for strand `s`'s RNA, so the witness is `(c_s, κ_read · a_r)`: at `κ = ½` the exon's total
`2c_s/a_r`, at `κ → 1` the column's. `κ` is the fitted model's (`κ_read = ½` with none). An exon that holds no fragment of
its own sends its junctions' flux on. The next full node reads that on its own column too, so the flux travels as `(Σ c_J,
Σ c_J/(κ_read · r_J))`.

**Local strand difference** (`split_live`). Two neighbours whose strand differences disagree by more than their counts
allow pay for it. The column difference's mean is `(2κ − 1)(R₊ − R₋)`; the DNA cancels. Where the protocol is live (§5.2b)
and the recipient holds an unblinded witness, `lane_receive` prices the pair on `n_x = c_s − c_o` at its Poisson variance
`v_x = c_s + c_o`. The base price uses the **read columns** `count_logvar(n_sent) + count_logvar(c_s)`, where `n_sent` is
the sender's read count. If both differences are positive, add `max(0, l² − (v_s/n_s² + v_x/n_x²))` with `l =
log((n_x/a_x)/(n_s/a_s))`, where `n_s`, `v_s` are the sender's held RNA count and variance. When only one difference is
positive, use the other read count (½ if zero) as an upper bound and add the excess only for a disagreement beyond that
bound. With neither difference positive only the base price remains.

**Opposite-strand blinding, and which levels cross** (issue #135; `transfer_kernel.h`). On a stranded RNA lane with
opposite-strand column `c_o` alongside the lane's read column `c_s`, the exact `Beta(1, 1)` vs. `p = ½` Binomial Bayes
factor asks whether a column holds more than balanced counts would give it:

    log BF_10(c_hi, c_lo) = log Γ(c_hi + 1) + log Γ(c_lo + 1) − log Γ(c_hi + c_lo + 2) + (c_hi + c_lo) log 2 > 0

*The price.* Whenever `log BF_10(c_o, c_s) > 0` at either sender or receiver, the split witness `c_s − c_o` is blinded by
opposite-strand RNA, and `lane_receive` prices the hop on the unblinded column counts via `step_price`. When neither side
is blinded, all four sign quadrants of the split witnesses `(n_s, n_x)` are priced by observable-interval disagreement,
dark-to-dark pairs `n_s ≤ 0, n_x ≤ 0` at Poisson counting variance alone.

*What crosses* (`own_level_crosses`). A level crosses as its non-decreasing `lower_side`. One that rests on a coin-flip
excess of counts dips as a real one does, and at an AMBIG recipient the dip would speak against every split with little of
that strand's RNA, pure gDNA first (§9f). So a node sends its own level only where one of its sources speaks for RNA of
its strand:
- a junction's flux (`flux_index ≥ 0`);
- its strand split, `log BF_10(c_s, c_o) > 0`;
- its intron abundance row, `Uniform(0, 1)` on `f_g` against `f_g = 1` (`intron_bf_favors`, below).

What a node holds was asked this where it was measured, so it crosses every later slot as it stands: a noisy slot on the
way neither erases a certified floor nor certifies a coin flip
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

`calibration/shared_length_law.py`; `capture_eff_length.rna_captured_fraction`, `_carried`; the variances in `fl`.
Gate: `tests/calibration/test_shared_length_law.py`.

**14.1 Capture cancels from the length odds.** With `P(x | X) = f_X(l) · w(s, l)/Z_X` and `w` the placement's capture
weight (probes bind sequence: one `w` for both origins), an unspliced fragment's odds are
`θ_R/θ_G · f_R(l)/f_G(l) · Z_G/Z_t`. Capture enters only the normalisers; under `f_R = f_G` equal tables are exact.

**14.2 The two measured laws are read in different frames.** `g` (`FLModels.gdna_pmf`) is uncaptured (§4.4); `r`
(`rna_pmf`) is the spliced census, captured. A law captured under response `m(l)` (non-decreasing, `m(l)/l`
non-increasing: overlap with probes grows with length and saturates) is

    f_m = f(1 + βm)/Z = (1 − κ') f + κ' f m/⟨m⟩_f,     κ' = β⟨m⟩/(1 + β⟨m⟩)

so on equal chemistry `r = g_m ≠ g`: a false gap.

**14.3 κ, RNA's captured fraction.** An object at gDNA yield `c` owes `1/c` of its fragments to the background:
`κ = Σ_exons n_RNA (1 − 1/c)₊ / Σ_exons n_RNA`, `κ < 1`, 0 with no landscape.

**14.4 The capture mixture** (`capture_mixture`). `G_c = (1 − c) g + c g l/μ_g`; `ℓ(c) = Σ_l r(l) log G_c(l)` is concave
with `ℓ'(0) = μ_r/μ_g − 1`, so `c = 0` when RNA's census is no longer than `g`; else `c` maximises `ℓ` on `[0, κ]` by
bisection on the slope.

**14.5 The bound is the worst case over every proportional response** (`capture_bound`). With
`ρ_m = dg_m/dg = 1 − κ + κ m(L)/⟨m⟩`, §14.2's premise gives `m(L)/E m(L) ≤_cx L/E L` (Lorenz order,
Jakobsson–Fellman), preserved by the affine map, so `E_g φ(ρ_m) ≤ E_g φ(1 − κ + κL/μ_g)` for convex `φ`: every
f-divergence is at most the size-biased mixture's. For Hellinger, `H(g, g_m) ≤ B`, `B² = H²(g, (1 − κ)g + κ g l/μ_g)`,
non-decreasing in `κ`. A faster-than-proportional response can exceed it
(`test_a_response_rewarding_length_faster_than_proportionally_can_exceed_the_bound`).

**14.6 The decision, on a metric** (`trust`, `geometric_path`). `H²(a, b) = Σ_l (√a_l − √b_l)²` is a squared L2
distance, so `H` is a metric (the root of the symmetrised KL is not). On equal chemistry `H(g, r) ≤ B`; otherwise the
chemistry distance is at least `D − B`. With `D² = (H²(g, r) − N)₊`,

    w = clip(D/B − 1, 0, 1)   (D = 0: w = 0;  B = 0 < D: w = 1),       T_G = normalize(r^{1−w} G_c^w),   T_R = r

**14.7 The noise term** (`sampling_noise`). The null is two noisy estimates of one law, expanded at `M = (g + r)/2`:
`N = Σ_l (Var ĝ_l + Var r̂_l)/(4 M_l)` — each law's own delta method would divide a near-empty law's noise by nearly
nothing (`test_a_noisy_near_empty_tail_of_one_law_does_not_hide_a_real_gap`). RNA's variance is §4.5's, and an RNA law
no spliced fragment measured shows no difference (`test_an_rna_law_no_spliced_fragment_measured_shows_no_difference`).
gDNA's is its raw law's plug-in `law_l²/raw_l` (`_plugin_variance`) at the empirical-Bayes weight squared,
`(n/(n + ν))²`; through §4.4's contrast it is differentiated as built, with coefficients
`c₀ = (1 − λ) w₀ + [î > 0] λ(1 − a₁)/(s Σî⁺)`, `c₁ = (1 − λ) w₁ − [î > 0] λ(1 − a₀)/(s Σî⁺)`, `s = a₀ − a₁`, and
`Var = c₀² Var f₀ + c₁² Var f₁`; a clipped length carries no inverse variance
(`test_the_contrasts_variance_is_its_own_estimators_through_the_clip`).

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
locus gDNA, hits whose extents overlap on one reference are alternatives at one place and take the larger term.
Distinct places add. Each intergenic hit is its own place. Skip terms of `−∞` and add the intergenic terms in
ascending log-score order. On a unique fragment `w` is common to every candidate and is not applied.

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
arrives at a rate `λ` no locus parameter carries. The locus emits a Poisson total `M` with composition `θ` (the
grouped prior on θ_g, silent on `M`). With `q_uc` the per-candidate term (place weights included), `h_G` gDNA's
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

**16.3 ε, read on the library.** `ε = Σ NM / Σ aligned bases` over the unique unspliced hits' records that carry `NM`,
the binomial MLE; spliced hits (the aligner's own cut), multimappers (the question being priced) and records without
`NM` (their mismatches unknown) stay out. No mismatch makes one impossible (`−∞`); no such base gives no price; at
`ε ≥ ¾` a mismatch is as likely as a match, and nothing is priced (`NM` counts deleted bases, so a rate can reach it).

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
and the price has no step at `K` or at the microhomology's end. The resolver's admission keeps its step: a block run
into an intron past both `K` and `min(h, a)` contradicts the candidate, which then joins no gap hypothesis and keeps
the intron in its length, its bases still priced as the exon's. The second pass weighs a fragment's gap hypotheses
without junction mismatches, so a block run between `h` and `K` bases into an intron at a gap's edge has its spliced
hypothesis unpriced there and priced in the EM.

Reading `r_i = y_i` is exact for a hit whose `NM` is 0. Where the read carries another base it errs toward the reading
that shares the genome's: against a candidate whose exon holds the read's base (a spliced read the aligner wrote
contiguous, `NM` counting that base: `λ²` per base against the candidate), between two spliced candidates whose exons
differ there, and on a multimapper's hit, whose `NM` already counts the base (`(NM + d)·log λ`). Overhang no exon
reads across (past a transcript's ends, past an exon across a junction, an intron a block spans or lies inside) keeps
`overhang_alpha`. At `ε = 0` a candidate with a junction mismatch is no candidate, as one with overhang is at
`overhang_alpha = 0`. With no rate (no unique unspliced base read with `NM`, or `ε ≥ ¾`) each junction mismatch costs
`overhang_alpha`, the price its base paid before it was the exon's, its gate included.
