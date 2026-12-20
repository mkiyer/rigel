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

**Observed strand evidence** (`Chain::strand_profile`). At expectations `a = ρE_g` and `r` the strand columns have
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
- *The edge row* (`edge_level_row`). A pure-DNA boundary with count `N_b` and opportunity `E_b` gives
  `Q_b(ρ) = N_b log(min(ρE_b, N_b)/N_b) − min(ρE_b, N_b) + N_b` (Poisson below its mode, flat above), read at
  `ρ = σ(λ)N_e/E_e` on the recipient. It assumes the recipient's DNA density is at least the boundary's
  (issue #41) and is a projection through the observed total, not an intensity.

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
`terminus_rules`, `gdna_lane`). Rescaling a source by `r = ρ_tot(dst)/ρ_tot(src)` gives
`ρ_c^msg(dst) = φ_c(src) · ρ_tot(dst)`, exact iff `φ_c(src) = φ_c(dst)`: a gDNA-only source delivers the destination's
own total (`TRAPS: a-message-from-the-destinations-belief`). So a message makes two claims — a composition scaled by
`r` under §3.5b's licence, and a level carried unscaled over `log ρ`, since gDNA is uniform before capture. Under
capture a boundary's level is a lower bound on the exon inside it, so every gDNA-lane hop is lower-only.

**3.5b The licence** (`face_is_licensed`, `outside_flank`, `boundary_shares_strand`). A composition crosses a step iff
the source supplied both components and both objects measure the same RNA population. A boundary counts what spans it,
so `T(BOUNDARY) = T(left) ∩ T(right)`: `= T(right)` unless a transcript begins there, `= T(left)` unless one ends there.
In genomic terms, never TSS/TES:

    RIGHT flank gains RNA  ⟺  a transcript's genomic LOW  end is there  ⟺  TSS₊ or TES₋
    LEFT  flank gains RNA  ⟺  a transcript's genomic HIGH end is there  ⟺  TES₊ or TSS₋

Termini only: at a donor/acceptor the flux is measured (`sj_count`) and the splice maps route it.

**3.5e The operators, in `{gDNA, RNA+, RNA−}`.** SPLICE OUT (exon → `exon|intron` boundary): rescale the exon by the
ratio of totals with the sj flux in the boundary's total (§3.6c), subtract the sj density at the exon's scale,
unscale — exon `{10, 90, 0}`, boundary `{2, 1, 0}`, `SJ+ = 17`: ×5, `SJ+ = 85`, `{10, 5, 0}`, `{2, 1, 0}`. SPLICE IN
(`intron|exon` boundary → exon): the inverse, the boundary's densities including the spliced-in flux. THE TERMINUS:
where a transcript begins inside the step the rescale is unlicensed and only the level propagates (the level rule);
a terminus at a junction is still a terminus.

**3.5g A total is not `mass / effective_length`.** `E` depends on a length law the two components do not share, so
`mass/E` is a function of the composition being solved for. Face arithmetic runs on counts and each component's own
opportunity (§3.2b), and a face's total adds its flank's flux (§3.6c;
`TRAPS: a-face-total-is-not-a-total-without-its-flux`).

**3.5h The premise variance** (`step_price`; the level rule's pair term; `alternative_splice_site` on two strand-mode
log-odds). "My neighbour's values apply here" does not shrink with depth, and it is estimable from the pair:

    Var_obs(log r) = premise + counting   ⇒   premise = max(0, (log r)² − (1/n_s + 1/n_x))

`r` the ratio of the two densities; the hop's variance is `count_logvar(n_s) + count_logvar(n_x) + premise`. Floored
at 0 (a pair within Poisson shows no heterogeneity), charged per hop on the pair's own witness, never pooled.

**3.6 The two faces of an `intron|exon` boundary** (`splice_faces`). The boundary holds `U` (crossed contiguously,
spliced nowhere: gDNA + unspliced RNA), `J` (jumped from here: certified RNA) and `S` (crossed contiguously, spliced
elsewhere: certified RNA). Spliced RNA cannot cross an exon↔intron boundary contiguously
(`TRAPS: mature-rna-never-crosses-a-boundary`), so with `U = C_g + C_u`:

    ρ_g = C_g/E_g,   ρ_u = C_u/E_r,   ρ_j = J/E_J
    (I)  intron face:  φ_g(BOUNDARY) = ρ_g / (ρ_g + ρ_u)          == φ_g(INTRON)
    (II) exon face:    φ_g(BOUNDARY) = ρ_g / (ρ_g + ρ_u + ρ_j)    == φ_g(EXON)

Given the intron's composition, (I) and `U = ρ_g E_g + ρ_u E_r` fix the boundary's split and (II) maps it to the
exon; the identities do not measure the intron. The transfer carries the flux as the splice-in map's cap. Under
capture the intron is off-probe and nearly empty while the boundary is counted, so transport inverts and only the
share survives.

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

**5.2b The channel is live iff the protocol preserves strand** (`strand_balance.strand_discriminability`; the kernel's
`strand_evidence` is `τ_λ`, read in §9c):

    disc = 4(κ̂−½)² if BF₁₀ > 1 else 0,   τ_λ = N · disc · [f_g(1−f_g)]²/(4p(1−p))

`BF₁₀` compares, on the spliced 2×2 (`n_same` of `N`, `strand_balance.fit_strand_balance`), κ free under Beta(1, 1)
against `κ = ½` exactly:

    ln BF₁₀ = N ln 2 + ln B(a, b),   a = κ̂(N+2) = n_same + 1,   b = (1−κ̂)(N+2)
            ≈ ½[z² − ln(2N/π)],      z = (κ̂ − ½)/√(¼/N)

Live iff `BF₁₀ > 1`, no constant: the excursion a fluctuation must clear grows as `√ln N`. With no spliced observation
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
1. the mixture beats `Binom(n, ½)` by the Occam penalty `½ log(n_reads) + ½ n_share_params log(m_tot)` (or the depth-1
   binomial beats the null by `½ log(n_reads)`);
2. for `m_tot > 1`, it also beats the symmetric mixture (`w_0 = w_2`) by `½ log(m_tot)` and the genuine-vs-reversed
   junction-support split has positive log Bayes factor (`_log_bf_split(m_gen, m_rev) > 0`);
3. `strand_discriminability` is positive on both the RNA-credited reads `fit.reads` and total `n_reads`.

Consumers see `n_same' = κ(n_obs + 2) − 1` clipped to `[0, n_obs]` when `fit.live`. When `not fit.live`,
`StrandModel.genuine_n_same` returns the raw `n_same` if the pooled split already reads dead (`strand_discriminability <= 0`),
and `0.5 · n_obs` otherwise so an unequal-depth tie or outlier cannot read as live.

---

## 6. Overdispersion is 0, and strand counts cannot measure it

The strand term has no overdispersion term. With intra-class correlation `od`, `Var(k) = n μ(1−μ)[1 + (n−1) od]`.
**6a.** At gDNA's mean ½, exactly, for `n ≤ 3`: `BB(n, ½, ρ) = (1 − ρ) Bin(n, ½) + (ρ/2) δ₀ + (ρ/2) δₙ`, and `δ₀`, `δₙ`
are what pure single-strand RNA reads as κ → 0. So gDNA with a fraction ρ of objects pure RNA has the likelihood of
pure gDNA at `od = ρ`: composition heterogeneity reads as overdispersion unless composition is known from elsewhere.

---

## 7. Background rate

`gdna_density.one_sided_rate`. Transcription only adds fragments, so every density `n_i/E_i` over-reads gDNA and the
clean objects are on the low side. Under pure gDNA `n_i ~ Poisson(ρE_i)`, and De Moivre's identity is exact:

    E[(λ − N)₊] = ½ E|N − λ| = λ^{⌊λ⌋+1} e^{−λ}/⌊λ⌋!  =: D(λ),        F(ρ) = Σ_i (ρE_i − n_i)₊ − Σ_i D(ρE_i) = 0

solved by bisection: `F(0) = 0`, `F(0+) < 0` once any object is counted, `F` unbounded above, one positive root.
Contamination only lowers `(λ_i − n_i)₊`, so the bias is one-signed, high. The pooled `Σn/ΣE` is reported beside it.
A region resolves a rate only above `~1/E` (Fisher information `ρE`); `ρ ≈ 0` does not prove absence.

**7.1 The intergenic background's law, and an intron's row.** `gdna_density.background_law`; the kernel's
`intron_row`. An intergenic region admits no RNA strand, so the intergenic pool is the library's one structurally pure
gDNA pool, though unannotated transcription, a copy-number change or a probe's reach can still move a region off it.
Every object is read with one two-part law: with probability `1 − ε` it is at the background, its count a draw from
`NegBinom(ρE, s)`; otherwise any count is as likely. ε is the run setting `calibration.intron_departure_prior` for
the pool, and for the introns of a library whose strands cannot measure their own (§7.2).

*The fit.* With `φ = 1/s` the over-dispersion, the rate at each φ is the one-sided root of §7, with the negative
binomial's own expected shortfall in place of De Moivre's:

    E[(λ − X)₊] = (λ/s)·(⌊λ⌋ + s)·P(X = ⌊λ⌋)          (De Moivre's at s = ∞)

It telescopes as his does: `(λ − k)p_k = c_k − c_{k−1}` with `c_k = (λ/s)(k + s)p_k`, from `k p_k = (k − 1 + s)·
(λ/(λ + s))·p_{k−1}`. Added fragments cannot move the root. φ maximises the pool's two-part likelihood,

    Σ_i log[(1 − ε)·NegBinom(n_i; ρ(φ)E_i, 1/φ) + ε/(n_i + 1)]

by golden section on `[0, φ_mom]`, `φ_mom = (Σ(n_i − λ_i)² − Σλ_i)/Σλ_i²` at the Poisson root, which a departing
object only inflates. Each object's weight `w_i` is its posterior probability of being at the background. Poisson's
shortfall would put a scattered pool's rate well low (at mean 97 and size 8 the shortfall is 14.1, Poisson's 3.9),
and the pooled `Σn/ΣE` with the plain moment estimate lets one departing region set both: on the test chromosome the
unannotated blank chromosome, one region, raised the pooled rate by 23 % and cut the size to 3.5.

*The row.* An intron's gDNA `g` is one more draw at its own opportunity `E`, its rate uncertain, so
`1/size = φ + 1/(Σw_i n_i + ½)`. Over the λ lattice of step `h`, offset to a maximum of 0:

    row(λ) = log((1 − ε)·NegBinom(g_λ; ρE, size) + ε/(C + 1))

with `g_λ = C·σ(λ)` at each node, except that the node whose cell `[C·σ(λ − h/2), C·σ(λ + h/2))` holds the negative
binomial's mode reads the mode. A deep intron's peak is narrower than a cell: read at the nodes alone it can fall
between two, both under the floor, and the row goes flat (30,000 fragments over a background expecting 6,420 read ½
for a truth of 0.214). Reading every cell at its best point would catch the peak too, but it flattens every broad
row's top, and on the test chromosome that cost 1–5 % of the intron error.

*The cap.* The row's lowest point below its peak is

    Δ = log[1 + ((1 − ε)/ε)·(C + 1)·NB_max] ≈ log((1 − ε)/ε) + log((C + 1)·NB_max)

the prior odds plus an Occam factor (`NB_max ≈ 1/(√(2π)·sd)`, the law's largest mass on `0…C`): 7.5 nats at ε = 0.01
for 65 fragments over a background of 2.3. Without ε that intron, 25 times the background, is priced at −156 nats,
which outweighs even ss 0.99 strand evidence. At a fixed departure `d` the uncapped row's push-back grows with depth
as strand evidence does, `C·(log d − 1) + μ` while `μ ≪ s`, so it overrules strand at every practical depth once
`d > e^{1+D(κ)}`, `D(κ) = ½·log(1/(4κ(1 − κ)))` per fragment between pure gDNA and pure single-strand RNA: 13.7× at
ss 0.99, 3× at 0.70. Capped, strand overtakes it at a fixed count, about 16 fragments at ss 0.99 and 100 at ss 0.70
in the local solve, never at ½.

Set rather than measured, ε is a robustness setting read as a prior, not a literal posterior probability: the flat
part is defined on the intron's own `0…C`, while the negative binomial's mass there is `P(G ≤ C)`, so an intron well
under its background reads as uninformative rather than as all gDNA. At a fixed setting, calibration against truth is
within 1 % of its best for every in-scope stratum from ε = 10⁻⁴ to 0.05. The row's precision `1/Var_λ` over the whole
normalised row joins `τ_λ` (§9c).

**7.2 The introns' departure prior, per library.** `intron_departure.fit_departure_prior`, called by
`calibrate._departure`. A single-strand intron's RNA lands on the strand opposite its annotation at `1 − κ`, its gDNA
on either strand evenly. So its antisense count `A`, given its count `C`, reads its gDNA share `f` through the solve's
own strand likelihood, `A ~ Binom(C, p(f))` with `p(f) = f/2 + (1 − f)(1 − κ)`. Under §7.1's two-part law the
intron's strands have the likelihood

    L_i(ε) = (1 − ε)·a_i + ε·b_i
    a_i = E[Binom(A_i; C_i, p(g/C_i)) | g ≤ C_i]                     g from the background, at 64 midpoint quantiles
    b_i = ∫₀¹ Binom(A_i; C_i, p(f)) df = [I_{x₂} − I_{x₁}](A_i + 1, C_i − A_i + 1) / ((C_i + 1)(x₂ − x₁))

`x₁` and `x₂` are the ends of `p`'s range, `1 − κ` and ½, and `I` is the regularised incomplete beta; to prevent
catastrophic cancellation in the tails at deep counts, `log(I_{x₂} − I_{x₁})` is evaluated directly in the log domain
(`numeric.log_beta_span`) by mode-anchored Gauss–Legendre quadrature around the constrained Beta mode `p* ∈ [x₁, x₂]`,
truncated at `beta_quadrature_tail_cutoff = −55` nats via safeguarded Newton–bisection (`departure_quadrature_nodes // 2 = 32`
nodes on each side of `p*`, with a `t⁴` power-cluster map when `f_a < 0.1 f_b`). Both terms are
conditioned on `C`, so a count far above the background, as RNA makes it, is no evidence; at κ = ½, `a_i = b_i` and
the likelihood is flat.

The prior is `Beta(2, 1/m0)`, `m0` the run setting: its mode is `m0`, and it holds one departing intron's worth of
evidence at that rate. Each term of the log posterior is the log of an affine function of ε, so the log posterior is
concave. ε̂ is the one root of its derivative, found by bisection:

    Σ_i (b_i − a_i)/L_i(ε) + 1/ε − (1/m0 − 1)/(1 − ε)

The evidence reported beside it is `Σ log L_i(ε̂) − Σ log L_i(m0)`, in nats. It is not negative, because the mode gains
at least what the prior gives up. A library whose strands say nothing returns `m0` with no evidence: a dead channel,
no single-strand intron holding a fragment, or no background.

`a_i` is the background's reading of the intron as the row makes it, so ε̂ is the weight of the row's flat part that
the strands support: how often the background misreads an intron. A departure of the intron's gDNA is one cause. A
sparse intron is the other. Where the background expects `μ < 1` fragments, every fragment is an excess. The row
prices `g` and charges nothing for the RNA `C − g`, so it reads the excess as RNA. At `μ = 0.2` a pure-gDNA intron at
its background reads 32 % gDNA from one fragment and 11 % from three, against 50 % with no row. If those fragments are
gDNA the strands say so, so a library whose sparse introns hold mostly gDNA reads near 1, and its rows step aside for
the strands. The intergenic pool keeps `m0`, because its regions depart at their own rate, which no strand measures.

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

with `f` uniform, the strand either one, and each integral §7.2's incomplete-beta form on `[x₁, x₂] = sorted(q_s, ½)`.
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
(`within + between`). Both `f̄_s` and the conditional moments of `log f` are evaluated in the log domain by
`numeric.beta_interval_moments` on the same mode-anchored 32+32 Gauss–Legendre grid (`t⁴` clustering when `f_a < 0.1 f_b`,
tail cutoff `−55` nats), deduplicated over unique `(u, n)` pairs in `lock_departure`. A one-sided lock shares a
fragment or two, give or take as much: `Var(log f) ≈ 1.6`, above the landscape's location floor.

The lock's booking is `φ·n`. Its belief is `(f₊, f₋, φ)` at `Var(log φ)`, and a locked slot is never solved, so every
reader of `f_g × count` follows it, the landscape among them, and §7.1's law is handed the count at `φ·n`. The two parts
of `φ` differ. `w·n` is still a lock, a structurally pure gDNA count; `(1 − w)·f̄·n` is the departed reading's estimate,
with a width, as any single-strand slot's gDNA is. The sweep reads a locked slot's count as a pure count, in the edge
rule's floor on the exon beside it, and no single-strand slot floors its neighbour, so the sweep is handed `w·n`
(`calibrate._lock_belief`, `_locked_at`). A dead strand channel is read as κ = ½: `b = a`, ε̂ = 0, φ ≡ w ≡ 1, and the
run is the lock's bit for bit.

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

`T_c` holds every deposited fragment once (§1), spliced ones included, as θ_g's `N` does. Every term of `G_c` is a
part of a term of `T_c`, summed in the same order, so `G_c ≤ T_c` holds in floating point too and a count above it is
an accounting error, refused, never clipped. A multimapper is deposited once, at its second-pass draw (§10), and so is
in both. Read against the locus's unique fragments instead, the share holds the drawn multimappers in its numerator
alone: it is `T_c / N_unique` times too high, above one wherever gDNA fills a locus that multimappers join, and the
clip then hands RNA a pseudocount of exactly zero. The strength `U` is not derived.

---

## 9c. ψ's reference and its curvature

The reference is §9's Beta(½, ½); ψ's one reference location is an intron's abundance row (§7.1), the intron's own
count read against a background measured in the same library, so its curvature is that count's information and joins
`τ_λ`. **9c.2.** `τ_λ` (§5.2b; `solve_kernel.cpp`'s
`strand_evidence`) reads the strand counts alone: the data's Fisher information, which a prior's curvature is not
(`TRAPS: a-priors-curvature-is-not-the-datas-information`). Near a vertex the likelihood is genuinely flat in λ —
moving the mode from `f_g = 0.98576` to `0.99975` lowers `[f_g(1−f_g)]²` by 3,154× — and a reference's curvature fed
in would release the whole count precision at empty slots.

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

**The witness.** A pure column also explains an interior tilt at the cap. A held RNA level delivered on strand `s`
certifies `s` carries RNA, so the pure `−s` column is `−∞` wherever the slot's row holds a profile on `s`; with
nothing delivered both atoms stand (issue #42).

## 9g. The no-RNA hypothesis — the gDNA vertex as a hypothesis of its own

`rna_presence`; `native/psi_kernel.h`'s `solve_slot`; `calibrate._solve_with_no_rna`. §9's reference answers "how much
of this object is RNA", and by §9a its median cannot answer "none". Whether an object holds RNA at all is asked first,
per annotation class `c`: a region's type, at a boundary the unordered pair of types it joins, the slots that admit RNA
on both strands apart.

    no RNA    prior 1 − ε_c    f_g = 1: every unspliced fragment of the object is gDNA
    RNA       prior ε_c        the composition is ψ's, under Beta(½, ½)

**The atom.** Let `M_k` be the θ-marginal of ψ on lattice cell `k`. Its reference weight is
`exp(r_k) = √(f_k (1 − f_k))`. Write `R = Σ_k exp(r_k)`. A cell has prior probability `exp(r_k)/R` conditional on
RNA being present. The full-domain Beta integral gives `π/h` at step `h`, and the finite lattice represents a
fraction `hR/π` of that integral. Including this fraction gives the specified prior odds even on a short lattice.

At the endpoint both RNA fractions are zero. The strand term reads `p = ½`, `n log ½`, on the lattice's own scale.
The landscape reads `log(n/E)` and the intron count law reads `n`. A tabulated composition message extends
by its last value. A delivered RNA profile extends by its first value at zero RNA density and uses the same additive
normalisation as the rest of its row. The tilt integral covers its entire domain at this endpoint. Its continuous
part has unit mass, plus unit mass for each pure-strand tilt admitted by the witness rule (§9f). On the RNA lattice
the integration weights include the local angular step (§9e).

With endpoint log likelihood `ℓ₁` on this scale, the posterior odds and the read-out are

    log B = ℓ₁ + log R − log Σ_k M_k
    log O = log((1 − ε_c)/ε_c) + log B
    p_slab = 1/(1 + O)

For `O > 1` the median is exactly 1. Otherwise read quantile `0.5/p_slab` of the conditional RNA lattice. At a tie the
upper edge of the occupied continuous support is a median. The endpoint's `log f_g` is zero, so the first and second
raw log moments are the corresponding slab moments times `p_slab`. The two RNA strand moments retain their ratio.
The kernel computes log odds before exponentiating. A deeply RNA-rich slot can therefore contribute finite evidence
thousands of nats below the best cell.

**Resolving a narrow λ peak.** A conditional posterior narrower than a grid cell can round the median to that
cell's center and assign it zero log variance. At a step of 0.2 log odds near a share of one half, an offset of
half a cell corresponds to about 2.5 percentage points. There is no universal count-error guarantee.

When one node holds at least 40% of the mass conditional on RNA, `refine_slab` looks for a shorter interval.
It keeps the union of the occupied cells inside one bracket, dropping at most `1e−12` probability from each tail
and retaining one guard node on each side. It requires at least a twofold gain in resolution. Edge modes that
lack a guard node retain their original range. Each pass subdivides each retained interval
into at most 32 parts, preserving all its knots, with a budget of 512 subintervals per slot per pass.

The binomial likelihood, Jeffreys reference, fitted density arm and tilt integral are evaluated at the new nodes.
The intron and transferred composition log rows are interpolated on their original λ axis. Delivered RNA levels
retain their original log-rate axis. The no-RNA odds stay on the full lattice. The refined conditional distribution
supplies the median, log variance and RNA strand ratio. A pass with no mass or with over `1e−10` mass at either
edge is discarded. Iteration stops when the maximum mass is below 10%, when the interval cannot shrink safely,
or after four passes. The refinement resolves the supplied likelihood. Earlier interpolation during transfer can
still distort a sharply peaked incoming message.

**The fit.** A sweep that holds every eligible slot's atom at ε = ½ reads back `log B_i`. A class's slots then have the
likelihood `Π_i (ε + (1 − ε)·B_i)`, and with one pseudo-slot on each side, the prior Beta(2, 2), the log posterior

    Σ_i log(ε + (1 − ε)·B_i) + log ε + log(1 − ε)

is concave, each term the log of an affine function of ε. ε̂_c is the one root of its slope,

    Σ_i (1 − B_i)/(ε + (1 − ε)·B_i) + 1/ε − 1/(1 − ε)

by bisection (§7.2's form). A class of `n` slots that all refuse RNA reads `1/(n + 2)`, and one that all show it
`(n + 1)/(n + 2)`: the pseudo-slots keep the atom's odds finite. The final sweep holds each slot's atom at its class's
ε̂. Every eligible slot contributes, including a decisive vote for RNA at high depth. The estimated share is
conditional on the observed, uncertified population of this library and on its fitted landscape and messages.

**Certification.** gDNA cannot splice, so a spliced molecule proves RNA where it lay (`rna_presence.certified`). One
that crossed a boundary contiguously and spliced elsewhere certifies the boundary and both regions it joins. A
junction's flux at a boundary did not cross it: it certifies the region its molecules' bodies lie in, the low end's
flux the low neighbour and the high end's the high one. And RNA crosses an exon|exon boundary freely, so a certified
exon certifies its exonic block, the exon regions joined by exon|exon boundaries, and those boundaries. A certified
slot has no atom and does not train ε; a slot is eligible if the sweep solves it and nothing certifies it.

**What it reads.** "No RNA" predicts `p = ½` at every κ, so the hypothesis has no strand gate: at κ = ½ the strand
term cancels in `B`, and the arm, an intron's row and the delivered rows decide alone. The endpoint arm reads the
object's full-count density, so where the landscape holds little gDNA at that density it weighs against the atom. The atom
enters one last sweep's final solve and nothing else: the self-solve, the messages and the landscape are the refits',
so against the refits' solve no slot moves away from gDNA, and a slot with no atom is the same to the bit.

---

## 10. The second pass's score

`second_pass.py` (`score_held_fragments`, `combine_factors`, `placement_abundance`, `choose_hypotheses`). It ranks one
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
  within each placement whenever surviving paths sharing an implied junction `j` collectively exceed `sj_inv_length_sum[j]`,
  each path taking its tightest incident constraint.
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

**The best part, where a placement leaves a cut's exons** (`_best_part`, `_homes`). A cut's own price is read from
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

over the junctions with a region of their own, a fragment in their footprint and a term the cap can move: their own
price (conservation's sum above `max(S, the best object beside)`), or the crossing level of a junction their placements
leave across (a sum above `S`). A junction's own price is constant in `C` below its best object and above its sum, and
concave in `log C` between, so the sum is not concave: it is maximised by an event sweep over a geometric grid from `S`
to the largest sum the fit reads (`CONSTANTS.calibration.junction_cap_grid_points`) and the first maximum is taken, so a
cap the counts cannot tell from `S` is `S`. The cap is one-sided (`C ≥ S`), and with no enrichment above the baseline (`gdna_capture_weight = 0` or `S ≤ 1`) it
equals `S`. The shares are the ruler's own, carried to gDNA's table as an efficiency is (§14), so the fit and the
lengths it feeds state one model. *Approximations* (issues #8, #136):
- *Unweighted transcript average.* `a_J` averages the per-transcript junction terms unweighted rather than weighting by
  transcript expression `ρ_t`. For example, two transcripts sharing a common exon term `D_J = 10` with junction terms
  `1` and `9` at expression `9` and `1` give unweighted `q_J = 5 / 15 = 0.333`, whereas the expression-weighted ratio
  is `1.8 / 11.8 = 0.153`.
- *Non-independent junction trials.* A constitutive middle exon enters `D_J` (and `m_J`) for both its flanking
  junctions, so the summed per-junction binomial log-likelihoods share unspliced counts and form a composite
  pseudo-likelihood rather than independent trials.

**The efficiency** (`capture_efficiency.fit_capture_reading`). Before capture, gDNA is one uniform physical template
across the genome, so an object's gDNA density after capture, over the density of the uncaptured background, is its
capture efficiency. An object `o` is a region (its contained fragments) or a boundary (its crossing fragments), with
calibration's gDNA count `k_o`, gDNA opportunity `S_o`, unspliced fragments `m_o` and log-composition variance
`v_o = Var(log f_g)`. The reader fits one two-component law to the library, tests whether the library needs it, reads
each object against it, and tempers every departure by one library weight. Gate:
`tests/calibration/test_capture_efficiency.py`.

*Supported counts and sufficient statistics* (`effective_counts`, `_merge_rows`). The law trains and reads on the raw,
unattenuated `(k_o, S_o)` of every supported object: a genuinely empty observation (`m_o = k_o = 0`) with
`S_o > opportunity_floor` measures zero regardless of `v_o`, and a positive observation (`m_o > 0`, finite) requires
finite non-negative `v_o` and `k_o ≤ m_o` (calibration books a share of what it observed). Any invalid, non-finite,
negative, inconsistent or sub-floor entry maps to `(0, 0)` and stays excluded from both training and readout; `v_o`
decides validity only and no longer attenuates `(k_o, S_o)` (shrunk pairs are not a count likelihood, issue #123). The
law trains on genic regions at weight `ω_o = 1` and on boundaries with a genic flank at
`ω_b = clip(M_b / S_b, 0, 1)`, `M_b` the boundary's conserved gDNA share (`gdna_boundary_conserved_len`, above) and
`S_b` its crossing opportunity. Rows with identical `(k, S)` merge at their summed weight (`_merge_rows`), the exact
sufficient statistic for the likelihood and the linear-weight Vuong statistics below. With fewer than two rows,
`Σ ω k < ½` or `Σ ω S ≤ opportunity_floor`, no capture is read. *Assumptions*: an empty observation (`m_o = 0`)
measures zero gDNA without composition ambiguity, and training only on genic objects decouples the reader from
intergenic sequence (which may hold unannotated RNA or be absent).

*Fractional-count likelihoods* (`native.negbin_rows`, `native.negbin_profile`). Calibration's counts `k ≥ 0` are real
(deconvolved fractions). Write `NB_cont(k; λ, s)` for the continuous gamma continuation of the negative binomial of
mean `λ` and size `s = 1/φ` (Poisson at `s = ∞`, `φ = 0`),

    log NB_cont(k; λ, s) = log Γ(k + s) − log Γ(s) − log Γ(k + 1) − s log(1 + λ/s) + k [log λ − log s − log(1 + λ/s)]

and `NB_int(k; λ, s)` for the Jensen linear interpolation in `k` between the two bracketing integers `⌊k⌋` and `⌊k⌋ + 1`:

    log NB_int(k; λ, s) = (1 − {k}) log NB(⌊k⌋; λ, s) + {k} log NB(⌊k⌋ + 1; λ, s),        {k} = k − ⌊k⌋

Both agree on every integer `k` and share the exact same score in `log λ` (which is linear in `k`). The law fit and
the library test evaluate `NB_int` (`interp_k = True`) so fractional observations enter as convex combinations of
integer-count log-likelihoods. Interpolation preserves the rate score at fixed dispersion. It can change the
dispersion estimate. The object readout evaluates `NB_cont` (`interp_k = False`). The log mass is strictly concave
in `k` for `s > 1`, affine at `s = 1` and convex for `s < 1`. For unequal component sizes the interpolation chords
can change relative evidence at fractional counts. Both native kernels
require `interp_k` explicitly at every call site.

*The two-component negative-binomial law* (`_fit_law`, `_run_ecm`). An object is uncaptured or captured:

    A_o = NB_int(k_o; ρ S_o, 1/φ_bg),           0 ≤ φ_bg ≤ 1
    B_o = NB_int(k_o; ρ_c S_o, 1/φ_c),          ρ_c > e^σ ρ,   φ_bg ≤ φ_c ≤ φ_max
    ℓ   = Σ_o ω_o log[ (1 − π) A_o + π B_o ],   σ = √log(1 + φ_bg)

The background is a unimodal Gamma–Poisson (`s_bg = 1/φ_bg ≥ 1`, no pole at zero, so it cannot absorb empty objects
and call every positive count captured). The captured rate `ρ_c` is held strictly above the background's own log-scale
spread `e^σ ρ`, where `σ = √log(1 + φ_bg) = √log(1 + 1/s_bg)` is the **matched-lognormal** log-standard-deviation
approximation (matching the Gamma's CV `1/√s_bg`; at `s_bg = 1` it gives `σ ≈ 0.833` vs the exact Gamma log-SD
`√ψ_1(1) = π/√6 ≈ 1.283`, issue #136), and its dispersion is bounded by `φ_bg ≤ φ_c ≤ φ_max = exp(capture_background_max_log_dispersion)`.
*Domain assumption*: a captured object's gDNA density is its template level times its capture efficiency, so the
captured component scatters at least as much as the background (`φ_c ≥ φ_bg`, i.e. `captured_size ≤ background_size`).
Where capture is tighter than the background's regional scatter (such as saturating baits), the fitted anchor drops
and efficiencies read high (`MANUAL.md`, Known limitations); a proposed future bound is `φ_c ≥ φ_bg · ρ / ρ_c`.
For the integer-count NB ratio R of captured to background mass at positive opportunity S, the sign of
R(k+1) − R(k) equals the sign of

    (ρ_c − ρ) + ρ_c ρ S (φ_bg − φ_c) + k (ρ_c φ_c − ρ φ_bg).

The proposed bound keeps the coefficient of k nonnegative. Over the newly admitted interval
`φ_bg · ρ / ρ_c ≤ φ_c ≤ φ_bg` the entire expression is nonnegative. Above that interval the constant term may
be negative at large S. The final object reading includes additional guards.

*Single-start initialisation and monotone ECM* (`_fit_law`, `_half_rows`, `_run_ecm`). The law starts from one
deterministic continuous weighted split of the merged rows (replacing the 64-level grid and two-start heuristics):
- Let `ρ_low` be the weighted one-sided Poisson rate of the training rows (`_weighted_one_sided_rate`, §7) and `ρ_pool = Σ ω k / Σ ω S`.
- The lower half of exposure (`_half_rows` on `rate = k / S` weighted by `ω S`) is linearly tapered by
  `(1 − rate / ρ_pool)_+`, applying Jensen's inequality `ρ_bg < ρ_pool < ρ_c` continuously without a hard split. Near
  a crossing rate `r*`, rows within a `√ε` log-rate window share a continuous clipped linear allocation preserving
  exact half-mass so adjacent floating-point inputs do not jump across equal-rate unequal-exposure rows. When the
  tapered lower-half count `k_lo` lies below `half_fragment = CONSTANTS.calibration.background_rate_shape`, its fitted
  `(ρ, φ)` blends linearly with `(ρ_low, 0)` by `k_lo / half_fragment`.
- The upper half of counted mass `ω · min(k / half_fragment, 1)` is tapered by `(1 − e · ρ_0 / rate)_+` (the 1-nat
  start heuristic above the initial background `ρ_0`), blending continuously into positive rows when elevated mass is
  below `half_fragment`.

Each ECM step updates `π`, `(ρ, φ_bg)` and `(ρ_c, φ_c)` in turn, accepting each conditional M-step only when it does
not decrease the exact mixture log-likelihood `ℓ`, and carrying accepted log-likelihoods and responsibilities forward
to the next step:

    1. π ← argmax_{π ∈ [0, 1]}  Σ_o ω_o log[ (1 − π) + π e^{log B_o − log A_o} ]        (`native.captured_share`)
    2. stop if π ≤ mass_floor, or if t ≥ 2 and |ℓ_t − ℓ_{t−1}| ≤ τ · max(|ℓ_t|, 1)
    3. (ρ, φ_bg) ← profile MLE on w_bg = ω (1 − γ),  φ_bg ∈ [0, min(1, φ_c)],  keeping ρ e^{σ(φ_bg)} < ρ_c
    4. (ρ_c, φ_c) ← profile MLE on w_cap = ω γ,      φ_c ∈ [φ_bg, φ_max],      with ρ_c ≥ nextafter(e^σ ρ, ∞)

The profiled values in steps 3 and 4 are proposals. The background update rejects infeasible rates and the
captured update projects the rate onto its feasible range. The likelihood acceptance check prevents a decrease
in `ℓ` without guaranteeing an exact constrained maximum. The stop tolerance is `τ = CONSTANTS.landscape.capture_fit_tolerance = 1e-8` and the step budget is
`capture_fit_max_steps = 1024` (1 to 158 steps observed across 82 simulated and 16 real libraries); reaching the budget
logs a warning and publishes `converged = False`.

*Adaptive profile MLE for `(ρ, φ)`* (`_fit_nb_2nb`, `native.negbin_profile`). At any `φ = 1/s` and weights `w_o`, the
score and curvature in `log ρ` are

    ∂ℓ/∂log ρ = Σ_o w_o [ k_o − (k_o + s) μ_o / (s + μ_o) ],        ∂²ℓ/∂(log ρ)² = −Σ_o w_o (k_o + s) s μ_o / (s + μ_o)²

solved from `ρ_pool` by bracketed Newton steps (`capture_background_newton_steps`, `capture_background_newton_tol`),
flooring only the per-object mean `λ_o = max(ρ S_o, rate_log_floor)`. Over `φ ∈ [φ_lo, φ_hi]`, when `φ_lo = 0` the
search floor adapts to the natural Fisher-information scale at `φ → 0+` (`min(1 / (μ_max √Σ w (μ/μ_max)²), 1 / max(μ_max, 1), φ_hi) · e^{-step}`)
and injects the exact Jensen-adjusted Dean–Lawless moment probe

    φ_mom = ( Σ_o w_o [ (k_o − μ_o)² − k_o + {k_o}(1 − {k_o}) ] / Σ_o w_o μ_o² )₊

before scanning a log grid spaced by `capture_background_scan_step`, stepping left if the optimum sits at the grid's
lower edge above `φ_lo`, and refining the winning bracket on `log φ` by golden section to width
`√background_fit_tolerance · max(u_hi − u_lo, 1)`. This eliminates any blind spot at small dispersion `φ ∈ (0, 10⁻⁴)`
while using zero magic literals.

*The library test and identifiability guard* (`_two_regimes`). The rival to the two regimes is one freely dispersed
negative binomial fitted on the same merged rows (`ℓ_0 = max_{ρ, 0 ≤ φ ≤ φ_max} Σ_o ω_o log NB_int(k_o; ρ S_o, 1/φ)`).
Write `W = Σ_o ω_o`, `δ_{0,o} = ℓ_{1,o} − ℓ_{0,o}`, `δ_{b,o} = ℓ_{1,o} − log A_o`, and restrict positive background-vs-mixture
share evidence to elevated objects (`k_o > e^σ ρ S_o`): `δ_{b,elev,o} = δ_{b,o}` where elevated and `min(δ_{b,o}, 0)`
otherwise. The standard gate accepts two regimes when all three conditions hold.

    Δℓ = Σ_o ω_o δ_{0,o} > 1.5 log max(W, 2)                                          (3-df Schwarz BIC)
    min( Z_Vuong, Z_elev ) > √(3 log max(W, 2)),     Z(δ) = Σ ω δ / √(Σ ω δ²)         (dual self-normalised Vuong)
    Σ_o ω_o (1 − γ_o) k_o ≥ ½   and   fold = ρ_c / ρ < ∞                              (measurable uncaptured background)

At fixed fitted scores, the magnitude of one row's direct contribution to the standardised statistic is bounded
by `√ω`. For a group of objects the bound becomes `√(Σ ω)` over that group. Repeats can span multiple objects,
and refitting can change the scores of other objects. Assess their influence with leave-out checks (issue #121).
`Z_elev` prevents a diffuse improvement over un-elevated counts from passing without sustained support on elevated
objects. Otherwise every efficiency is exact `1`.

**Experimental interval safeguard** (`--capture-gate robust`). The safeguard can act only
after the signed gain and elevation tests pass and the ordinary `Z_Vuong` test fails.
Use the fitted log-likelihood differences above. Before summing coincident likelihood rows,
assign each object to its contiguous genic interval on its reference. A boundary inherits
the interval of its genic flank. Define

    Q   = Σ_o ω_o δ_{0,o}²
    B_i = Σ_{o in i, δ_{0,o} < 0} ω_o δ_{0,o}²
    R_i = Σ_{o outside i or δ_{0,o} ≥ 0} ω_o δ_{0,o}²

Only one interval can have `B_i > Q/2`. Require its signed contribution to `Δℓ` to be
negative. Limit its negative squared contribution to `R_i`. Keep every positive square
and the full signed numerator. The revised statistic is `Δℓ / √(2 R_i)`. Form `R_i`
directly to preserve precision. Reject a vanishing denominator. The revised statistic
and `Z_elev` computed outside the interval must both clear the original library
threshold. The measured-background requirement still applies.

This test is a sensitivity analysis at fixed fitted parameters. Removing an interval and
refitting can also move the other rows. The safeguard preserves each object's count and
efficiency rule. It cannot generally distinguish dispersed copy-number variation from capture.

*The object's reading* (`_read`). On every supported genic region and every supported boundary with a genic flank, an
object inside the background's own spread (`k_o ≤ e^σ ρ S_o`) or with `S_o ≤ opportunity_floor` reads exact `1`.
Otherwise, with `μ_o = ρ S_o`, `a_c = 1/φ_c` (`∞` at `φ_c = 0`) and continuous `NB_cont` (`interp_k = False`):

    log a_o = max( log NB_cont(k_o; μ_o, 1/φ_bg),  log Pois_cont(k_o; e^σ μ_o) )      composite background ceiling
    log b_o = log NB_cont(k_o; ρ_c S_o, a_c)                                          captured component
    g_o     = (log b_o − log a_o)₊
    t_o     = π (1 − e^{−g_o}) / [ (1 − π) e^{−g_o} + π ]                             evidence weight toward capture
    c_cap,o = (a_c + k_o) / (a_c / fold + μ_o)    (fold when a_c = ∞)                 captured arithmetic posterior mean
    c_o     = 1 + t_o · (c_cap,o − 1)₊

- *Composite background.* Taking the better of the fitted background NB and a Poisson at the top of its spread `e^σ μ_o`
  ensures no count inside the background's own scatter departs from `1`.
- *Strict monotonicity and positive-part identity.* Writing `γ_o = π b_o / [(1 − π) a_o + π b_o]` for the component
  posterior, `t_o = max(0, (γ_o − π) / (1 − π))` — the identity `(γ_o − π) / (1 − π)` holds only for the positive part
  (`b_o ≥ a_o`, e.g. at `π = 0.2`, `b_o / a_o = 2`, `γ_o = 1/3` and `t_o = (1/3 − 1/5) / (4/5) = 1/6`; below `b_o = a_o`,
  `(γ_o − π) / (1 − π) < 0` while `t_o = 0`, issue #136). Thus `t_o` rises continuously from `0` (where `g_o = 0`) to `1`
  with no threshold constant; `c_cap,o` is the Gamma–Poisson arithmetic posterior mean `E[x | k_o]` under
  `x ~ Gamma(a_c, mean = fold)`, `k_o | x ~ Poisson(μ_o x)`, giving a strictly non-decreasing reading in `k_o`.

*The library weight and saturated level* (`_library_weights`, `_weighted_median`). On resolved exons (`exon & resolved`)
carrying RNA `n_r = (m_r − k_r)_+`, let

    a_r = n_r (1 − 1 / c_r)₊,      A = Σ_r a_r,      T = Σ_r n_r,      D = Σ_r a_r · clip(k_r − 1, 0, 1)
    w_vis = D / A,                 κ = A / T,        w = D / max(A, T − A) = w_vis · min(1, κ / (1 − κ))

- `w_vis = D / A` is the captured-RNA-weighted share of claimed exons showing at least two gDNA fragments (`k ≥ 2`
  weights `1`, `k ≤ 1` weights `0`, linear between), measuring gDNA visibility strictly where capture is claimed rather
  than across the whole genome (so one extreme repeat intron cannot carry visibility).
- `min(1, κ / (1 − κ))` is the exon RNA-share odds, held at `1`: a library where claimed capture accounts for at least
  half of exon RNA (`κ ≥ ½`) is read in full, while a sparse artefactual claim leaving the library's RNA elsewhere is
  tempered smoothly toward `0`.
- The raw saturated level `S_raw` is the lower `a_r`-weighted median of `c_r` over claimed exons (50 % breakdown
  point, zero tunable parameters). Where rounding could change which prefix first reaches half the weight,
  compare prefix and suffix weights in one signed sum. Temper the result to `S = S_raw^w`.
  Every region and boundary publishes `c_o^w` in canonical
  uncaptured-baseline units (the fitted background is `1`, unsupported footprints are exact `1`, and `w = 0` yields
  `S = 1` and every efficiency exact `1`). `CaptureReading` publishes both `background_size = 1/φ_bg` and
  `captured_size = 1/φ_c`.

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

## 12. The flux price's witness — the column count on the protocol's share of the opportunity

`transfer_kernel.h`'s `rna_lane`, `lane_receive`. A certified flux at an exon's junction — count `c_J` at route rate
`r_J`, in whole-strand units since `sj_count` and `route_rate` are keyed by the junction's strand — is priced by
`step_price` (§3.5h) against the exon's witness: the unspliced count on the column strand `s`'s RNA reads on. Under
read rate `κ_read = max(κ, 1−κ)`,

    E[c_s] = κ_read R_s + (1 − κ_read) R_o + g/2

so on the exon's whole opportunity `a_r` an agreeing pair would read a false disagreement `log(κ_read)²`. The column is
an opportunity of `κ_read · a_r` for strand `s`'s RNA, so the witness is `(c_s, κ_read · a_r)`: at `κ = ½` the exon's
total `2c_s/a_r`, at `κ → 1` the column's. `κ` is the fitted model's (`κ_read = ½` with none).

**Local strand difference** (`split_live`). The column difference's mean is `(2κ − 1)(R₊ − R₋)`; the DNA cancels. Where
the protocol is live (§5.2b) and the recipient holds an unblinded witness, `lane_receive` prices the pair on
`n_x = c_s − c_o` at its Poisson variance `v_x = c_s + c_o`. The base price uses the **read columns**
`count_logvar(n_sent) + count_logvar(c_s)`, where `n_sent` is the sender's read count. If both differences
are positive, add `max(0, l² − (v_s/n_s² + v_x/n_x²))` with `l = log((n_x/a_x)/(n_s/a_s))`, where
`n_s`, `v_s` are the sender's held RNA count and variance. When only one difference is positive, use the
other read count (½ if zero) as an upper bound and add the excess only for a disagreement beyond that
bound. With neither difference positive only the base price remains.

**Blinded cross-capture transfer and 3-state lower-floor provenance** (issue #135; `transfer_kernel.h`, `transfer_rows.h`).
On a stranded RNA lane with opposite-strand column `c_o` alongside the lane's read column `c_s`, `lane_receive` first
tests for opposite-strand blinding on either side of the hop via the exact `Beta(1, 1)` vs. `p = ½` Binomial Bayes
factor:

    log BF_10(c_hi, c_lo) = log Γ(c_hi + 1) + log Γ(c_lo + 1) − log Γ(c_hi + c_lo + 2) + (c_hi + c_lo) log 2 > 0

Whenever `log BF_10(c_o, c_s) > 0` at either sender or receiver, the split witness `c_s − c_o` is blinded by
opposite-strand RNA, so the hop is priced on the unblinded column counts via `step_price` and the profile is reduced to
its non-decreasing `lower_side` (stripping any false upper bound across a capture cliff). When neither side is blinded,
all four sign quadrants of the split witnesses `(n_s, n_x)` are priced by observable-interval disagreement (keeping
dark-to-dark pairs `n_s ≤ 0, n_x ≤ 0` two-sided at Poisson counting variance alone).

To ensure that stripping an upper bound never leaves behind an uncertified coin-flip dip that would exclude `ψ`'s
pure-RNA tilt atom (§9f) — while never erasing genuine upstream evidence across a noisy intermediate slot — `pass_block`
carries a 2-bit per-lane lower-floor provenance state (`unknown`, `weak_only`, `certified`) in a 1-byte/slot scratch
buffer (`floor_prov`) reused across directions:
- A slot's own non-flat lower floor (`−own[0] > FLAT_ROW_SPREAD`) is `certified` if it carries junction flux
  (`flux_index ≥ 0` or empty flux-only source), positive `Uniform(0, 1)`-on-`f_g` vs. `f_g = 1` Bayes-factor support on
  its intron abundance row (`intron_bf_favors`, below), positive strand Bayes-factor support `log BF_10(c_s, c_o) > 0`,
  or a floor deeper than the uncertified binomial plus intron-tail drop; otherwise it is `weak_only`.
- `intron_bf_favors` evaluates the Bayes factor on the λ lattice, not in closed form: the row is a step function on
  cells whose edges lie midway in `f_g = σ(λ)` between neighbouring lattice points (the first cell starts at `0`, the
  last ends at `1`), and the point `f_g = 1` is read at the lattice's top point. With cell widths `w_k`, the test is
  `Σ_k w_k exp(r_k) > exp(r_{K−1})`, a quadrature of `∫_0^1 exp(r(f_g)) df_g > exp(r(1))`.
- Provenance propagates as a monotone join (`certified` dominates `unknown`, which dominates `weak_only`; flat incoming
  lower sides contribute `weak_only`; an own floor contributes only where it is sent). A row carries one label: a weak
  floor intersected with a certified one travels as `certified`.
- On a one-sided face, `lane_emit` sends the lower side of a slot's own row and drops a `weak_only` own claim; on a
  two-sided face it sends the own row whole. On a one-sided or blinded receive at a slot with a split witness
  (`has_witness`), `lane_receive` flattens a `weak_only` lower side (and an `unknown` pre-filled row no deeper than the
  uncertified count floor) to zero, while a `certified` one is kept, and `cube_row` sets `has_pos` / `has_neg` strictly
  via `!is_flat` (`tests/calibration/test_transfer_kernel_cross_capture.py`). The gDNA lane and unstranded libraries
  carry no provenance and are unchanged.

---

## 13. Whole counts are a transportation problem

`em_assign.h`'s `assign_posteriors` (`assignment_mode = "sample"`); gate `tests/test_estimator.py`'s
`TestWholeCounts`. In one locus fragment `u` has candidates `C_u` with posteriors `p_uc > 0`; `n_c = Σ_u p_uc`,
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

so `w` sums over a component's placements to its normaliser on the law the efficiencies are read on (a bottleneck,
maximum or per-base mean would not). A junction takes §11's price (RNA only), and a place across junctions binds its
best part: each boundary it crosses and each junction it uses reads the larger of its own efficiency and the crossing
level of the nearest junction the place uses on each side of it, which is §11's best part one placement at a time, so
the sum is still the template's (`_place_best_part`). An implicit place is weighed on its observed path. On `g`, gDNA's
sum is calibration's supports and a transcript's at one table is §14.8's
(`test_a_templates_place_weights_carry_its_lengths_excess_on_the_uncaptured_law`). Where a unit's hypotheses imply one length
the scorer's table factor cancels; where they differ the ratio is the shared law's per-fragment one.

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

**15.4 Experimental nonnegative MAP fit** (`--em-mode map-newton`, `em_map.h`, `em_newton.h`,
`em_eliminate.h`, `em_gap.h` and `em_alias.h`). Write `x = M θ` and `z_u = a_u·x + b_u`, where `a` includes the inverse effective lengths and
`b` includes the intergenic rate. Use `w_u` for the number of copies of each likelihood row, `d_i` for
deterministic counts, and `R` for the RNA components. On the support with finite evidence the objective is

    L(x) = Σ_u w_u log z_u + Σ_i d_i log x_i + P_g log x_g + P_R log Σ_{i∈R} x_i
    F(x) = L(x) − M − P log M,   M = Σ_i x_i,   P = P_g + P_R.

This omits constants independent of the rates. A positive deterministic count protects its coordinate.
An absent pool gets no prior. With explicit RNA allocation weights, replace the last log term of `L`
by the weighted sum of log rates with the same total weight. At any positive optimum the radial
score gives `M = N − Σ_u w_u b_u/z_u`, with `N = Σ w_u + Σ d_i`. Thus every optimal mass lies between
`H = Σ d_i + Σ_{b_u=0} w_u` and `N`. If `H=0`, competition includes the zero-mass limit, where the
prior selects the limiting shares. At fixed mass the problem is concave. The term `−P log M` can
break joint concavity when the mass varies.

**Global bound.** For any competing rates `y` of mass `m`, apply Jensen's inequality to the log
ratios in `L(y) − L(x)` with weights divided by `T=N+P`. Let `B` be the largest component of
`∇L(x)` on the allowed support and `C=Σ_u w_u b_u/z_u`. Then

    F(y) − F(x) ≤ T log((C + B m)/T) + M − m − P log(m/M).

Maximise the right side at the endpoints and the larger real interior root, if any, of
`m² − (N − C/B)m + PC/B = 0`. With `H=N` only one evaluation is needed. Row scaling keeps
the largest coefficient equal to one. If a smaller coefficient falls below the exponential
cutoff, bound its contribution to the numerator by `(N+1)·10⁻³⁰⁰` per affected row before
multiplying by `w_u/z_u`. The retained likelihood at the current point gives a lower bound.

**Component bounds.** A large slope on a rare label need not apply to all `N` observations.
At an optimum let `r_i` include assigned and deterministic counts, `A_i` count every observation
that could contribute to `r_i`, and `p_i` be a component-specific prior count, including `P_g`
for DNA. For RNA let `W` count observations that cannot use DNA or background. A grouped
RNA prior allocates its count in proportion to the assigned RNA at the optimum. This follows
by multiplying each RNA score equation by its rate and summing over the pool. Thus at an
optimum we have

    y_i (1 + P/m) = r_i + p_i + pooled_i
    U_i = min(N, (A_i + p_i + pooled_max_i)/(1 + P/N)) ≥ y_i.

Use `pooled_max_i = P_R min(1, A_i/W)` for pooled RNA, with the full `P_R` when `W=0`.
All other components use zero. These bounds hold at every feasible restricted optimum.
The zero-mass limit satisfies them as well. For `b=1+P/M`, the original Jensen numerator
at a competing optimum is bounded above by

    C + ∇L(x)·y ≤ C + Σ_i U_i max(0, ∇L(x)_i − b) + b m.

Use the same scalar maximization with this intercept and slope and retain the tighter
of the two upper bounds. No transcript is excluded by this calculation.

For grouped priors, another bound applies Jensen to the data terms alone. Given DNA share `t`,
replace `B` by the convex combination of the maximum RNA data slope and the DNA data slope.
Call this value `v`. The optimal mass for this bound is `max(H, N−C/v)` for positive `v`, else `H`.
The data bound is monotone in `t`. On each interval take its larger endpoint and the maximum
of the exact share prior on the interval, attained at the projected prior mean. Bisect unresolved
intervals. Exhausting the subdivision budget leaves the first bound in force. A stationary point
alone cannot establish the global bound.

**Intervals in total mass.** With intergenic competition,
the fit can also certify subintervals of `[H,N]`. Let `D` contain all data log terms,
including the deterministic counts. At a positive trial point `y`, the tangent bound is

    D(x) ≤ D(y) + ∇D(y)·x + C(y) − N.

Here `y·∇D(y) = N − C(y)` because each direct count contributes its full weight.
For a grouped prior at a given mass and DNA share, assigning all RNA to the
largest data slope gives an upper bound. Add the exact share prior and subtract the mass. Maximising over the DNA
share gives a convex function of mass, since every fixed share gives an affine function.
The larger endpoint therefore bounds the interval. Exchange mass between feasible
coordinates to find tighter tangents and subdivide unresolved intervals. Each tangent
is valid even if the exchange step has yet to converge.

A probe more than `10⁻⁵` nats above the incumbent rules out covering its interval
at the internal fitting target. Keep that probe as a starting point when evaluating
the zero-mass boundary or as a restart within the remaining iterations of a stationary fit.
An unresolved interval leaves any earlier valid bound in force.

**Fixed component priors.** The optional RNA weights specify individual counts `p_i`;
include the DNA count in this vector. The largest share prior occurs at `θ_i = p_i/P`.
First combine this maximum with the Jensen bound on the data alone. This can certify
a whole interval in one step when the data carry little information about the shares.

For a tighter bound at mass `m`, use data slopes `s_i = ∇D(y)_i`, `h = max s_i` on
the allowed support and `δ_i = m(h − s_i)`. For any positive multiplier `u`, add
`u(1 − Σ_i θ_i)` to the linearized data plus the exact share prior, then maximize
each term independently over nonnegative shares. This gives

    m Σ_i (s_i − 1) θ_i + Σ_i p_i log θ_i
        ≤ m(h − 1) + u + Σ_{p_i>0} p_i [log(p_i / (u + δ_i)) − 1].

The derivative of the right side in `u` is `1 − Σ_i p_i/(u + δ_i)`. It is
nondecreasing and nonnegative at `P`. Bisect in `[0,P]` and evaluate at the positive
upper endpoint. This handles a maximizing component with zero prior, where the
minimizing multiplier can approach zero. Every positive multiplier gives a valid
bound. The exact maximum over shares is convex in total mass, so bounding it at
both endpoints again covers the interval. At zero mass the optimal prior alone
determines the limiting shares.

**Conditional mass.** For fixed shares `θ`, the share prior is constant. Set
`t_u = a_u·θ`. The derivative in total mass is

    ∂F(mθ)/∂m = H/m + Σ_{b_u>0, t_u>0} w_u/(m + b_u/t_u) − 1.

This derivative is nonincreasing. When `H=0` or `0<H<P` and background competes,
solve for a positive root by bisection between the forced count and `N`. In this
regime the curvature of the log prior can make a joint step slow along the scale
direction. Treat rows with a zero background coefficient after numerical truncation
as forced for this step. The global certificate retains the original domain and the
allowance for discarded terms. A zero-mass limit still needs a global bound.

**Steps and label ambiguity.** Start supported candidates inside the feasible region.
Construct each local quadratic from the negative Hessian of `L`. The common gradient cost
is `1 + P/M`. Account for its change during cross-block sweeps using the previous sweep's
total step. This keeps the rank-one correction from making the local factorizations indefinite.
Use blocks of up to 64 coordinates, prioritizing neighbors which contribute at least 1/64
of a wide row's RNA coefficient sum. A single block can grow to 256 while regrouping the
largest rate changes and scaled residuals. The partition guides the search only.

Within a block, start by fixing all violated lower bounds until a free solve
gives a feasible displacement `p`. Check the one-sided derivatives at the
bounds. Release the coordinate with the largest improving derivative above
`10⁻¹²`. If the next free minimizer `q` violates a lower bound `b`, move to

    p + α(q − p),   α = min_{j: q_j < b_j} (p_j − b_j)/(p_j − q_j).

This step stays feasible. Fix the first blocking coordinate, keeping the
other directions free to change on the next solve. Fixing every violation
after a release can return to the same face and repeat until the pivot
budget runs out. Allow at most `3k + 1` solves for a block of size `k`
before retrying with more damping. As with any proposed direction, the
acceptance and stopping tests use the full locus.

**Sparse connections between blocks.** A chain of ambiguous pairs can carry the
information from a few direct observations across many blocks. After 16 iterations
a fit with more than one block can propose a joint step. With `n` rate coordinates
and class widths `k`, require `k ≤ 5` and `Σ k(k−1)/2 ≤ 4n` over the classes.
Form the negative Hessian `H` of the data and component terms on the free coordinates.
For pooled RNA with total rate `R`, set `u_i = √P_R / R` for RNA and zero elsewhere.
The extra curvature is `u uᵀ`. Eliminate the rate coordinates before the last variable
in the augmented system

    [ H   u ] [ d ]   [ ∇F ]
    [ uᵀ −1 ] [ t ] = [  0 ].

This gives `t = uᵀd` without forming every RNA pair. Scale the diagonal contributions
by `1 + 8ε` for double-precision machine epsilon `ε`. For the all-ones vector `e`,
the proposal omits the rank-one term `−(P/M²) eeᵀ` in `−∇²F`. These approximations
affect only the direction. At each pivot choose the smallest remaining degree, then
the smallest coordinate index. Limit the sum of squared degrees to `256n` per
solve. Clamp violations to their lower bounds and allow one further solve with
those coordinates fixed. A failed pivot, an exhausted budget or a rejected
direction returns control to the block solver. Neither method partitions the objective
or changes the shared gDNA rate.

Before searching along a proposed step in a wide locus, limit withdrawals on rows that
would lose more than 70% of their likelihood. Reducing a withdrawal can only improve other
rows' likelihoods. Check the slope and the change in the complete objective after this
adjustment. Every allowed column, including those currently at zero, enters the bound.

The reported numerical tolerance is `10⁻⁴` nats for the whole locus in double precision. It
bounds objective loss, and places no bound on individual counts in flat directions.

**Initial shares.** In the unrestricted fit, average the initial coverage votes of
indirect annotated transcripts that occur in exactly the same candidate sets. This
preserves their combined vote. No transcript with a deterministic count or positive
component prior participates. The sets describe co-occurrence only. A likelihood
row can still distinguish any two members. Restricted refits keep their fitted start.

**Numerical ties.** For each positive annotated rate with no direct evidence, take the
row where its coefficient divided by the fitted row intensity is largest. Consider
the `m` annotated columns with a positive coefficient there, no direct evidence and
permission to enter the fit. Require the log effective lengths to differ from the
anchor's by at most `10⁻⁵/N`. A change of `δ` to a single log length changes a row's
log intensity by at most `|δ|`, even when that label explains the whole row. Thus
rounding in either length alone up to this threshold costs at most the inner
optimisation tolerance over all observations. All subsequent calculations use
the original lengths.

If a peer with the highest gradient strictly improves the slope and matches or beats
the current label's length-adjusted score on **every** row where it occurs, propose
transferring the full rate to that peer. Compare the score difference to the log
length difference before exponential truncation. Neither
label has direct observations or a component prior. Total RNA and total locus mass
stay fixed, so all prior terms stay fixed. Each row intensity can only increase or
stay constant. An arbitrarily small difference in the objective could otherwise leave
many counts on a weaker label. A single opposing row disallows this transfer.

Starting from the proposed recipient or the original label, screen pairs `i,j` on
the same row for an equal split, at a transfer size

    d = max(1, (1 − 1/m) max(U_i, U_j)).

Here `U_i` is the rate bound derived above. Moving one of `m` rates in `[0,U]` to their
mean can change it by at most `(1 − 1/m) U`. Using bounds for the pair avoids calling
two alternatives indistinguishable simply because both currently have little mass.
For a pair alone the scale is half the larger bound, with a one-unit minimum.

Charge `d` times the difference between the largest eligible gradient on the row and
the smaller of the pair's gradients. This covers the absolute first-order change in
either direction and discourages chains of small differences far below the best slope.
If the vector of relative row changes has weighted norm `r<1`, the Taylor remainder
summed over rows is at most `r²/(2(1−r))` because every row weight is at least one.
Link the pair if the sum fits the numerical tolerance. This is a screen only. A connected
group may span several rows, have unequal rate bounds, or share the budget with other
groups. Apply the transfers and split linked groups equally only when the measured
joint change still leaves the entire fit within tolerance.
The final assignment uses the original likelihoods. Tests compare the objective to independent
constrained optimisation, exhaustive grids, boundary optima and perturbed alias pairs.

**15.5 Experimental support selection** (`--em-mode map-sparse`, `em_evidence.h`, `em_local.h`).
Start from the certified solution in §15.4. Candidate sets contain annotated transcripts only.
A positive direct count or a component-specific prior makes a label compulsory. Spans, gDNA
and background can absorb mass. Keep the same data, likelihood scaling and prior in every fit.

For a restriction `K`, the price is the difference between the unrestricted and restricted
maxima. Let `d` be the corresponding difference of two feasible objective values and `e`, `e_K`
their global error bounds. With an allowance for rounding, the price lies in

    [d − e_K, d + e].

Use a price of one nat. A lower bound of at least one protects the label. An upper bound
strictly below one and a restricted gap at most `10⁻³` allow the closure test. If both tests
fail, protect that candidate. A restriction leaving a row without any finite explainer is
infeasible. A failed solve alone cannot establish infeasibility.

Start from each replaceable label with positive rate. Follow the largest rate increase on
refitting. A decrease in total fitted mass counts as an increase in background. If the winner
is an annotated transcript interchangeable with a nascent span, end this chain just
as for the span itself. Require the same log effective length, admitted classes and
original scores in every row, with no direct counts or component-specific priors on
either label. Transferring any part of that gain to the span then preserves each row
likelihood, total fitted mass and pooled RNA prior. This rule makes no claim about
their true split. A positive annotation still faces its own removal test.

For any other replaceable annotated winner, add it to the restriction and repeat.
Initially inactive labels cost zero alone but can absorb mass. A joint cost of at least one nat protects
the chain as a group. Chains wider than 40 are also grouped as a conservative work limit.
Coalesce intersecting groups. Protect unresolved chains. Form the union of the remaining
removable chains, excluding protected members. Refit the whole locus with that union excluded.
Accept only a certified refit costing strictly less than one nat per **initially positive**
excluded label. Otherwise keep the original rates. The certificate applies to the stated
restriction. Multiple comparably good supports can exist.

**Local trial fits.** When repeating the full solve would exceed the work allowance, move
only a few RNA coordinates. Cache the original likelihoods and update the objective and the
full data gradient by differences on affected rows. The following bound still considers all
allowed competitors, including changes in DNA and in every untouched transcript.

Use the component bounds `U_i` above. For data slopes `s_i` at the trial and a fixed nonnegative reference
slope `u`, the RNA contribution to the Jensen numerator is at most
`u Σ_R y_i + Σ_R U_i max(0, s_i − u)`. Add that sum of positive residuals to the background
term to form `c`. For DNA share `t`, set `b = (1−t)u + t s_g`. The profiled data bound is

    max_{H ≤ m ≤ N} [N log((c + mb)/N) + M − m].

The maximizer is `max(H, N−c/b)` for positive `b`. On the interior branch the second
derivative in `b` is `(2c−Nb)/b³`, nonpositive when `H≥N/2`. On the boundary the function
is concave and the slopes meet. Its tangent at the trial share plus the exact grouped log
prior therefore bounds every competing share. Use this shortcut only for grouped priors and
`H≥N/2`. A local trial can propose a restriction but never supplies the final counts.

---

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
