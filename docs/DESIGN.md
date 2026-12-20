# DESIGN — what is built, and the rulings that constrain it

**Purpose.** Rigel as the source builds it, in the order a run executes, with the standing rulings that bind each
stage. Everything here is settled and is not re-litigated. §0 is the binding vocabulary, §0b the release scope. A
module's docstring is its manual; this document says what each part is for and which rules bind it. Not here:
derivations (`EQUATIONS.md`), lessons (`TRAPS.md`), open problems and refusals (GitHub issues), the ranked next steps
(`ROADMAP.md`), the panels and gates (`TESTING.md`), and history (git).

---

## 0. Vocabulary

**Axiom 0 — RNA is RNA.** There are three populations and no fourth: gDNA, RNA+ and RNA−. "Mature" and "nascent" are
not populations and not a degree of freedom: RNA inside an intron is RNA that has not spliced at that position. The one
distinction the solver draws is whether a fragment **is spliced** (certified RNA, nothing to deconvolve) or **is not**
(the whole deconvolution problem). The populations at a slot are a function of two bits of the annotation:

```
T(slot) = {gDNA} ∪ {RNA+ if statics.free_pos[slot]} ∪ {RNA− if statics.free_neg[slot]}        |T| ∈ {1, 2, 3}
```

A composition question that names "mature", "nascent" or "a third component" has broken the axiom; re-ask it as "what
is this channel's opportunity for RNA at this object?", a geometry the index supplies.

The table binds prose, comments, docstrings and identifiers alike:

| the term | what it means | not |
|---|---|---|
| **region** | a contiguous genomic interval of the partition, with a length in bp | — |
| **boundary** | a single genomic position between two adjacent regions, 0 bp wide | `line`, `seam`, `crossing` (as an object) |
| **edge** | a graph edge, a boundary or an sj (`edges_df`, `EDGE_KIND_CONTIGUOUS`, `EDGE_KIND_SJ`) | a synonym for boundary |
| **splice junction** (`sj`) | directed `src → dst` in GENOMIC order, `src < dst` always | a synonym for boundary |
| **low / high end** | an sj's two boundaries in genomic order: `_lo` / `_hi`, `boundary_left` / `boundary_right` | `donor`, `acceptor` |
| **slot** · **step** | one entry of the chain (region, boundary, region …) · one move along it | `hop` for a step |
| **G1 object** | a structurally pure-gDNA slot: no RNA strand admissible (an intergenic region, an `intergenic\|exon` boundary); `region_geometry.g1_locked` | `anchor` for an object |
| **density** = **abundance** | counts per base; **counts** are integers | the simulator's molar `abundance=` |
| **crossing fragment** | a fragment that spans a boundary | — |
| **switched off** | an A/B with one code path disabled | `ablated` |
| **annotated** / **nascent** | OUTPUT words only: RNA on a reference transcript, single-exon included / on a synthetic span | `mature`, `mrna`, `nrna` in an output |
| **splice-out** / **splice-in** | a message crossing a boundary in the direction mature RNA departs / arrives through the sj there | `graft` |

A G1 object's certainty is the annotation's — real intergenic space carries unannotated transcription — which is safe
for a pooled level and no licence to treat one slot as ground truth. A stranded library asks each one's own strands
(the locks' departure, §5). `donor` / `acceptor` are strand-dependent 5′/3′
names over structures stored in genomic order, so on a minus-strand sj a "donor" holds the acceptor; they survive only
in the index's flag bits (`FLAG_DONOR_s` marks the genomic-low end of an `s`-strand intron), which every reader reads in
genomic terms. Splice-out and splice-in name a step's semantics, not its arithmetic: a step always uses the low slot's
high-flank total against the high slot's low-flank total, so a predicate on the SIDE is the right shape, never one on
the direction. `deconvolve` is a different verb: gDNA is deconvolved off, RNA is the residual
(`TRAPS: two-masks-one-name`).

---

## 0b. Release scope

The 0.8.4 candidate retains the 0.8.3 model. The 0.9 development line changes the scanner,
the numerical treatment of calibration and the locus solver. See `pyproject.toml` for the build
version. Validation determines supported uses. Report known failures beside gains (issue #1).
Every open `release-blocker` issue is fixed before a release tag, and remaining limits ship stated in `MANUAL.md`
(`ROADMAP.md`, Next).

| the question | the number | the instrument |
|---|---|---|
| is the TOOL right? — what the release ships on | the transcript table against per-transcript truth | `quant_accuracy.py` |
| is CALIBRATION right? — ranks a calibration mechanism | the `CalibrationResult` against an oracle calibration | `calibration_vs_oracle.py`, `prior_vs_oracle.py` |

Neither number stands in for the other: the table is downstream of calibration and the EM, so ranking a calibration
mechanism on it is refused. An end-to-end A/B pair runs with the scan pinned (`--set scan.total_threads=1`) and
`--set em.assignment_mode=fractional`, so it is exactly reproducible; an effect is judged by its size, with genes and
pools read beside transcripts.

Three strata are in scope — unstranded × capture-OFF, stranded × capture-OFF, stranded × capture-ON. Unstranded ×
capture-ON is **deferred**: reported on every benchmark, since a panel blind to the tool's worst cell cannot tell a win
from a re-labelling, open to robustness work, never a release requirement and never tuned to. It is blind by algebra:
at κ = ½ the gDNA fraction cancels from the strand mean. Every score is read per stratum, never pooled.

- **Robustness and generality over aggregate simulated accuracy**, fragment-length distributions especially. Roughly
  5 % DNA/RNA separation, 5 % transcript and under 2 % gene error would be very good — guides, never thresholds or
  constants. A simpler model at roughly the existing accuracy is preferred, and a mechanism that wins only on a
  panel's structure is not a mechanism.
- **Conservative allocation under uncertainty**: where the evidence is ambiguous, overestimating gDNA is preferred to
  underestimating it. It adds no floor or constant, and it is not a confident measurement of capture.
- **Fragment length is in scope.** A length mechanism carries information that vanishes smoothly as the gDNA/RNA gap
  closes, and passes the zero-gDNA controls. The ladder gives both origins equal lengths on purpose: the scorer reads a
  table per origin, so a gap lets the EM split origins on length alone and masks calibration's bugs
  (`TRAPS: a-length-gap-bypasses-calibration`). A length mechanism is judged on the fl-gap side panels, in both
  directions, beside the equal-length control, against the simulator's own truth table.
- **The nascent scope ruling.** Real RNA-seq holds nascent RNA at very low levels; Rigel models it simply (§2.2) so the
  tool is robust to it, and nascent-capture experiments are out of scope. Absence is the default, and it is the
  likelihood's, never the prior's (§9.3). A number at the panel's nascent share is a stress reading, never a design
  driver; state its unit, since a span covers a gene while a mature transcript is spliced. A background pooled over
  intergenic and intron slots is safe on real data, not on the panel.
- **The release holds for the annotated pool.** At 5 % gDNA and above, a release does not ship while an in-scope row's
  annotated error, summed per transcript and per gene, exceeds 0.7.1's on the same reads (`SUCCESS.md`, bar 5). This
  bar has no stated-limitation fallback.
- **Accuracy is reported in fragments** (the owner, 2026-12-10), never as a percent of a previous version: each
  pool's signed error (gDNA, nascent RNA, annotated RNA), then gene absolute error, then transcript absolute error.
  The preferred solution lowers the pools' error first, then the genes', then the transcripts' (`SUCCESS.md`).
- **Sessions have no fixed pass bar** (the owner, 2026-11-20): what is achievable is not known. Each improves the
  tool's current state toward a simple, robust tool that performs well across many kinds of data, and what is left ships
  stated.
- **One message policy.** `transfer` ships on every stratum. A row where it loses to `silent` is a defect in the
  messages, repaired there, never a reason to switch policy by stratum (issue #26, issue #77).
- **The splice blacklist is retired** (issue #49, issue #63, issue #64). The recommended STAR settings report a
  genomic fragment's contiguous reading beside its spliced one, which is the protection the blacklist gave; what they
  do not cover is stated (issue #140). A blacklist brought back later is regenerated at those settings first.
- **A multimapper's candidates are pruned within each place, never across places**, so no place is orphaned and the
  EM decides between places (issue #62; §9.4).

---

## 1. The shape of the tool

Three stages, in `pipeline.run_pipeline`:

1. **Scan** (`scan_and_buffer`): one C++ htslib pass pairs mates (§3), resolves fragments against the index, trains the
   strand model, buffers every resolved fragment for the EM (`FragmentBuffer`) and deposits per-object tallies into the
   accumulator (`AccumulatorPayload`), holding whole a fragment with several surviving explanations.
2. **Second pass, then calibration**: `drain_side_buffer` draws one explanation per held fragment and re-deposits it
   (§4); `calibration.calibrate` deconvolves every region and boundary of the drained tally into gDNA, RNA+ and RNA− by
   message passing over the region chain (§5–§7).
3. **Quantify** (`transcript_geometry`, then `quant_from_buffer`): the length tables are decided (§8) and the
   transcripts' lengths priced under them, the buffer is scored and routed, and a per-locus EM assigns fragments to the
   locus's transcripts and one gDNA component; calibration enters each locus as two scalars, a gDNA count and a gDNA
   effective length, never per transcript (§9).

An optional pass re-reads the BAM and stamps every record (§10). The native modules (`native.py`) are `_bam_impl`
(`native/scan/`, `native/calibration/`), `_resolve_impl` (`native/resolve/`), `_scoring_impl`, `_em_impl` (`em_solver.cpp` with `em_*.h`
and `connected_components.h`) and `_solve_impl` (`solve_kernel.cpp` with `cut_shares.cpp`, `solve_bindings.h`,
`psi_kernel.h`, `transfer_kernel.h`, `transfer_rows.h`, `transfer_store.h`). Each carries a `testing` submodule (`native/testing/`), its seams bound for
the tests. The resolver's overlap index is the vendored `cgranges`, compiled into `_resolve_impl` and `_bam_impl`.

**Where a number lives.** `config` holds what a run may set (`PipelineConfig`; `IndexConfig` for `rigel index`) and
what the code fixes (`CONSTANTS`, each field documented with why it has its value). Code reads a constant by name and
never restates one; an experiment varies one on a copy (`dataclasses.replace`). Outside `config` live only identifiers
and formats, named mathematical definitions, and values the kernels export (`native.transfer_rows.ARM_EPS`, and
to the gates `_solve_impl.testing`'s `JEFFREYS_REF` and `OWN_EVIDENCE_EPS`); `tests/test_constants.py` refuses any other bare module constant.

---

## 2. The index

`rigel index` writes format 14 (`INDEX_FORMAT_VERSION`; a load refuses any other): the splice graph
(`regions.feather`, `edges.feather`; `calibration/splice_graph.py`), the transcript table, the junction table
(`sj.feather`: each annotated junction's transcripts and, on either side, its microhomology and which of its first 32
intron bases the exon across shares; `index.junction_microhomology`, `EQUATIONS.md` §16.5) and the unobservable mask,
with `manifest.json` recording the sources. The build is deterministic.

> The genome is a graph. Regions are intervals; boundaries connect them. A fragment is a path. A region counts the
> fragments contained in it; a boundary counts the fragments crossing it.

- **Regions** tile each reference, cut at every exon endpoint of every annotated transcript, never merged; a 1 bp
  region is legal and common. **Contiguous boundaries** sit between adjacent regions, carry gDNA and RNA, and hold 8
  structural flag bits, TSS / TES / DONOR / ACCEPTOR × {+, −}, not mutually exclusive, which consumers read raw.
  **Junction boundaries** run `src → dst` with an explicit strand and carry spliced RNA only.
- Genomic order is a topological order, so nothing traverses a graph. Every sj closes an undirected loop, so an sj is
  a factor on its two endpoint regions, never a message channel (`TRAPS: splicing-makes-the-graph-cyclic`).
- `validate_graph` asserts invariants I1–I13 (no I10), two of them re-derived by a different algorithm
  (`TRAPS: self-checking-validator`). A region or boundary census belongs to an annotation, never to the tool. `reach`
  is in neither index hash, so a calibration-facing cache keys it (`scan_cache.reach_digest`;
  `TRAPS: a-hash-that-misses-its-artifact`).

### 2.1 The observable genome

> A base on which no fragment can be observed is no opportunity. The index records such bases as a mask
> (`unobservable.feather`, `rigel.observable`): with an `alignable` store, its zero set at the longest read-length bin;
> without one, the FASTA's N runs. Every opportunity is read over the observable genome.

`region_arrays` cuts every region at the mask into observable pieces, and every opportunity form has an observable twin
equal to it to the bit on an empty mask. The geometry, the length laws, the landscape, the capture efficiencies, the
second pass, the published lengths and the priors all read them; a template's fl-marginal length sums its unmasked
runs (`capture_eff_length.observable_fl_eff_lengths`). Counting unobservable bases reads them as the cleanest gDNA there
is and under-calls gDNA. `summary.json`'s `observable_genome` block records the mask.

### 2.2 Nascent spans

On one reference and strand, nascent entities (each multi-exon transcript's extent, and each single-exon transcript)
whose start and end sites each lie within `IndexConfig.end_tolerance` bp are one entity, transitively, and so are
entities whose envelopes are (the owner, 2026-11-23: the anchored clusters this replaces left 1,776 span entities
within the tolerance of another on GRCh38). A span is its multi-exon contributors' envelope
(`index.create_nascent_spans`). A single-exon transcript is its own nascent RNA, so no span is made equal to one:
a span within the tolerance of a single-exon transcript, or contained by one, takes it as its entity; every other is
one synthetic transcript, a gene-neutral row of `index.t_df` flagged `is_synthetic`, named by its contributors'
`span_t_index`. `is_single_exon` is the structural fact (true of every synthetic span), never "manufactured"; the
annotated filter is `~is_synthetic` alone (`TRAPS: nrna-does-not-mean-synthetic`). The tolerance is a user setting
(`rigel index --end-tolerance`, or its `--config` YAML).

---

## 3. The scan

### 3.1 The input

A paired-end BAM, name-sorted or collated, from STAR at the recommended settings (`MANUAL.md`: `--sjdbScore 0
--outFilterMultimapScoreRange 2`, which report a spliced and a contiguous reading where they score alike).

> **Rigel reads what the aligner reported, as far as the genome proves it.** A hit is a reported alignment, checked:
> the scan reads, validates, withholds and counts. A spliced hit the genome shows proves no splice is read
> unspliced, and each reading of a template is kept once (§3.2); between readings that differ, the EM chooses.

Rigel reads no read sequence. Where the bases a block reads beyond a junction are also the intron's own (the
junction's microhomology, which the index holds), the block proves no splice, and the hit is read as the contiguous
molecule it equally is, those bases moved into the intron (issue #117); every other junction the aligner reported
stands. Both readings of a genomic fragment the aligner splices past the microhomology reach calibration and the EM,
which weigh them on the whole likelihood; one whose contiguous reading the aligner does not report is read as spliced
RNA (issue #140). A read pair's multiplicity is its usable hits; NH only flags a truncated output.

### 3.2 A template's hits

The scan pairs mates itself, for any aligner, by geometry alone; STAR's HI is not read (`scan/template_hits.cpp`'s
`template_hits`, `hit_verdict`; `tests/test_hit_verdict.py`).

- **Locations and candidates.** The records of one alignment (mate, reference, strand, leftmost position, CIGAR with
  M/=/X as one operation) are one location; every R1 location with every R2 location on one reference with opposite
  strands is a candidate hit, and a mate with no location leaves one-mate hits.
- A duplicated alignment contributes all of its splice-strand observations. Contradictory
  observations reject the hit. In `auto` mode an untagged pair can train the strand model
  when every compatible annotated path agrees. Explicit tag selection disables this fallback.
- **The pair rule** (`FragmentResolver::validate_pair`). The 5′ ends, soft clips walked back, face each other. The
  molecule spans both mates (a read trimmed at its 5′ end starts inside its molecule), and its length less every skip
  either mate observed lies in 1..`max_frag_length`. Failing that, one annotated transcript overlapping both mates and
  holding every observed junction may witness a shorter path by cutting its introns in the gap (an implicit splice), if
  none holds more than K aligned bases (`intron_overhang_tolerance`) beyond a block's run into it from an exon within
  its microhomology, as far as the exon across reaches; an intron at the gap's edge is cut when it reaches past the gap
  by at most K, or by at most that run from the exon.
- **The annotated-path rule** (`FragmentResolver::pair_holders`). To count a hit as spliced, one annotated transcript
  must hold every observed junction and overlap both mates. The EM prices any overhang. If every junction is known
  but no such transcript spans the pair, try the contiguous reading below before withholding an unannotated splice.
- **A spliced hit that proves no splice** (`read_unspliced_if_unevidenced`). A mate's terminal block whose reference
  span beyond its junction is within the junction's microhomology on that side reads, base for base, as the intron run
  on from the kept block. After the pair rule passes, a hit with known junctions is read unspliced when such a
  reading of each mate makes the pair one contiguous molecule (inward, at most `max_frag_length`) that leaves some
  of each junction's intron unread. Two
  mates meeting across an intron within its microhomology would read the whole intron, and stay spliced. One evidenced
  junction, or a pair only a splice holds together, keeps the hit as written.
- **Each reading once** (`keep_readings_once`). Hits that read alike (each mate's unspliced readings share one, at
  least one hit written spliced, neither proven) are one hit: the aligner's own reading over one Rigel read unspliced,
  then fewer mismatches, fewer clipped bases, a primary. For a hit rescued from the missing spanning transcript
  case, an existing full contiguous alignment covers a mate with a 5′ soft clip if restoring the clip gives the
  exact full interval and both paths are match-only after removing skips. Each mate must agree. A hit that already
  had a supporting transcript keeps the original duplicate rule. A proven splice keeps out its twin, the same reads with a mate
  stopped short of junctions it crosses: when the twin's other mate crosses every one of them and every transcript
  pairing the twin pairs the splice too; otherwise when the twin is no molecule as written and the pair rule, read
  without any microhomology, pairs it only through transcripts that pair the splice: those holding every junction the
  splice crosses, on the strand its records name. A twin that is one molecule as written (two mates meeting across a
  tandem intron included), or that another transcript pairs, is a reading of its own and stays for the EM to weigh; so
  do two proven splices of different junctions. The exactness claimed is the pair rule's own: no transcript that rule
  pairs, other than the splice's own, loses the read (`tests/test_junction_microhomology.py`).
- **Off the index**: a hit on a reference the index does not hold has no partition, transcript or length there.
  **Chimeric**: Rigel does not quantify chimeras; a location that is one piece of an alignment in pieces (SA, a 5′ hard
  clip, an unnamed supplementary record) is unusable (issue #16).
- **Fragment buffer limits.** After resolving contiguous alternatives, count a hit as `oversized` if its total
  `NM`, its total number of soft-clipped bases, or its merged aligned length exceeds 65,535. Compute the sums
  in 64 bits. When the blocks fit even with overlap, their union fits too. Otherwise merge the blocks as for
  resolution and measure the union. A deletion contributes to an aligned block. An intron skipped by the
  alignment contributes no bases. Each candidate's exonic base count and junction mismatches are bounded by
  the aligned union. Both scan and annotation apply this test before collapsing equivalent hits or deciding
  multiplicity.

Drop each failing hit with its reason. Withhold a template with no usable hit.

### 3.3 One outcome per read pair, one status per record

A read pair (records sharing a name, filtered ones included) has one outcome: **excluded** (every record unmapped,
QC-failed or a skipped duplicate); **withheld**, by reason `off_index` > `chimeric` > `unannotated_splice` > `unpaired`
(an unpaired pair also by the furthest pair check reached); **excluded by the multimap option**; or **placed**. Each
record is filtered, used, unused or unplaced. Outcomes sum to the read pairs and statuses to the records by
construction, and the scan stops on a difference (`tests/test_accounting.py`). The annotation pass re-judges every pair
with the scan's code and stops unless its counts and a digest of its pairs equal the scan's.

### 3.4 The accumulator

`tests/native/_accumulator_reference.py` is the executable specification; the C++ is gated on byte-identity to it, and
where it and a document disagree, the reference wins.

> **The deposit rule.** A region owns the fragments CONTAINED in it; a boundary owns the fragments that CROSS it; no
> object's mass is ever moved onto another.

A channel is stored where a named consumer reads it, and nowhere else:

```
region_contained    count[2]
region              start_count[2]                      the ledger: Σ start = deposited
boundary_unspliced  count[2]  inv_length_sum  mass
boundary_spliced    count[2]                  mass      certified RNA: nothing deconvolves it
sj                  count[2]  inv_length_sum  mass[2]   the strand split detects aligner artifacts
```

`count` is `+1` on every object a fragment touches; `inv_length_sum` (`Σ 1/A(w)`) cancels its own opportunity and is an
exact model-free density at a boundary or sj; `mass` is the conserved count, one unit per fragment shared over every
object it crosses, sj included. No spliced fragment is ever contained, and no length-sum bank exists
(`TRAPS: equal-lengths-carry-no-composition`).

- **The deposit weight is 1/opportunity**, never 1/length: model-free unconditionally at a boundary or sj, at a region
  only within `w ≤ ℓ`, so no region bank takes it (`TRAPS: a-cancellation-is-conditional-on-its-support`).
- **Numbers and strands.** Counts accumulate as integers. In 0.8.4 the scanner replays
  floating-point additions in input order to reproduce the serial 0.8.3 sums. In 0.9,
  `ScanSums` combines deposits from any worker in five channels. Each nonzero mass or
  inverse opportunity lies in [2⁻³², 1]. A binary64 in this range is a multiple of 2⁻⁸⁴.
  `ExactWeight` adds these multiples in two 64-bit words with carry, checks for overflow
  at 2⁴⁴ units of mass and rounds once at export. This sums the already computed weights
  exactly. It can change low bits relative to serial double addition. Counts by genome
  strand use + then −. `align_strand` and `sj_strand` are independent.

### 3.5 Fragment length — one definition

`L` is the genomic span less every observed junction and every intron the hypothesis cuts in an unsequenced gap within
K of its ends (or within a block's microhomology run from the exon, §3.2). One function measures it everywhere
(`path_length.h`'s `path_length`): the deposit, the second pass (`Accumulator.length_under`) and every EM candidate on
its own path. A covered intron is not cut, so one molecule has one length on a candidate however its mates lie, and a
contradicted candidate's covered bases are priced: as the exon across's where a block runs into the intron from an
exon, as far as that exon reaches (§9.1), else as overhang. A block run deeper than K and the microhomology leaves its
intron in the candidate's length even where its bases are priced as the exon across's.
Every length histogram comes from the payload, so a mixed-frame length is unrepresentable.

### 3.6 Arbitration and the side buffer

A fragment is offered once, after its last hit (`AccumulatorSet::offer`), with every hypothesis about its unsequenced
gaps — the empty one is the unspliced, genomic explanation — and every resolved hit as a placement, intergenic ones
included, since gDNA sits anywhere. The strand check and the length clip exclude a placement alone. One surviving
(placement, hypothesis) deposits; two or more hold the fragment WHOLE in the side buffer
(`deferred_undetermined_gap`, `deferred_multiple_placements`), and `deposited + deferred_* + dropped_* == offered`
counts fragments. A held record keeps each placement's extent, strands, introns, NM, clipped bases and hypotheses, in
one bank in its canonical order on content. The workers' banks are moved, never copied, and an index over them holds
that order. The scan also reads the library's mismatch rate ε — NM over the read bases its unique unspliced hits align,
of the records that carry NM — onto the payload, so a cached scan drains at its own rate.

---

## 4. The second pass

`pipeline.drain_side_buffer` → `second_pass.score_held_fragments` → `choose_hypotheses` → `drain`.

- **It runs before calibration, and that is the structural decision**: every input of the score is pass one's, so
  calibration runs once, on the complete tally. Fit once, score once, drain once: the confident set is biased short,
  and feeding the drained fit back would prefer shorter, more-spliced paths in a loop that can run away.
- **One tally path**: the drain re-enters `deposit` with the chosen placement and hypothesis alone; `drain` is pure,
  so a cached scan drains at any seed. Afterwards nothing is held; pass one's numbers live in `DrainQC`.
- **The bank drains a slice at a time.** Workers read and score disjoint ranges within one
  slice (`CONSTANTS.resources.held_records_per_slice`). The caller consumes results in
  canonical order. It alone draws and deposits, continuing one random stream across slices.
  Each record has its own local `[0, 1]` prefix (`draw_categorical`). A different worker count
  leaves both the slice memory bound and the order of draws intact
  (`tests/native/test_accumulator_drain.py`).

> **The score**: a held record's candidates are scored by the EM's own emission, with pass one's traffic as a single
> joint whole-path prior, `score(p, h) = π(p, h) · f(L) · s · e(p)`, formed in logs and normalised once within the
> record (`second_pass.combine_factors`; `EQUATIONS.md`, the second pass's score).

- `π(p, h)` is the pass-one traffic prior (in starts per base) for candidate `(p, h)`, evaluated after emissions
  (`f(L)`, `s`, `e(p)`) have excluded impossible candidates:
  - On a one-placement record, `π(p, h) = ρ(h)` — the bottleneck (minimum) of `sj_inv_length_sum` over a spliced path's
    implied junctions, or of `boundary_unspliced_inv_length_sum` over the interior boundaries the genomic path crosses
    where competing paths jump.
  - On a multi-placement record, every candidate competes on the same starts-per-base currency: an unspliced path reads
    its own bare-path traffic (`placement_abundance`, floored at intergenic `bulk` on unspliced placements), an
    implied-intron path reads its implied junctions' bottleneck `sj_inv_length_sum` (never floored at `bulk`), and any
    multi-placement placement with two or more implied paths shares a single budget per implied annotated junction across
    its surviving paths. A placement carrying both an observed annotated junction and implied gap hypotheses additionally
    credits certified spliced crossings (`boundary_spliced_count`) via a conservative lower bound from the deposited
    spliced length histogram on retained-gap paths, and caps its surviving gap paths collectively at its observed-junction
    density `A_p` (preserving within-placement ratios; if `A_p = 0` and no competing candidate has measured traffic
    beyond the imputed `bulk` floor, the measured gap traffic stands beside the floor). If no surviving candidate has a
    positive joint prior, scoring falls back first to positive raw gap traffic `ρ(h)` if any exists, and only when all
    surviving candidates still read zero does each surviving placement receive equal prior mass split uniformly over its
    surviving paths (`1 / |E_p|`).
- `f(L)` is the RNA law on a path the deposit books spliced and the unconditional anchor otherwise. `s` is κ or 1 − κ
  for RNA, ½ for the genomic hypothesis; a placement whose observed intron is an annotated junction is certified RNA
  under every path. On a multimapper's placements only, `e(p)` prices the hit's sequence at the EM's prices (§9.5).
- **gDNA's floor**: a copy whose fragments all multimap reads no pass-one traffic. gDNA is one uniform template before
  capture and capture only enriches, so a placement gDNA can be at reads `max(A_p, bulk)`, the bulk being the unique
  contained fragments per observable start over intergenic regions (`pass_one_bulk`); a spliced placement keeps its own.
- A factor zero for every surviving candidate is dropped as uninformative; one zero for some stays decisive
  (`TRAPS: an-all-zero-factor-is-inert`). The prior is pass one's traffic, not the EM's θ or the capture efficiencies,
  because the draw is calibration's input.

**The draw** is one multinomial per record from one seeded stream, keyed on queue position and never on content (a
content key would collapse a 60/40 posterior over identical fragments to 100/0), landing only on a candidate with mass;
one hypothesis wins the whole fragment (`TRAPS: fractional-mass-is-the-problem`), and the EM's later allocation is not
reconciled with it. What the floor leaves is issue #18; gDNA drawn onto a spliced path is
issue #17. **Instruments read the drained tally**: they drain cached scans at the
production seed (`scan_cache.calibration_inputs`) and lift oracle partitions into that frame by replaying the whole's
drawn choices (the oracle in `scripts/design/_oracle.py`).

---

## 5. Calibration: from the tally to one slot

`calibration.calibrate` owns the order and computes no model of its own:

```
substrate → chain, geometry, statics → strand model (κ; binomial) → the locks' departure → G1/G2/G3 initial belief
  → pass 0: solve_chain with no fitted prior
  → refits (calib_refit_iters): fit the gDNA landscape on the belief, reset the belief, solve_chain again
  → the no-RNA hypothesis: a sweep at even odds, each class's share of objects that hold RNA, the final sweep
  → deconvolved mass per region and boundary → capture efficiencies → CalibrationResult
```

### 5.1 The layers

`calibration/_layers.py` is authoritative: an import points down a layer or sideways, never up, and every module is
placed (`tests/calibration/test_layering.py`).

| layer | modules | a change about … |
|---|---|---|
| 0 · vocabulary | `errors` `signature` `region_chain` `numeric` | the region bitmask, the N E N … chain, numerical helpers |
| 1 · payload view | `splice_graph` `substrate` `region_arrays` | what a fragment tally MEANS |
| 2 · opportunity | `effective_length` `capture_eff_length` `sj_opportunity` `gdna_opportunity` `gdna_density` `fl` `shared_length_law` | how many places a fragment COULD have sat |
| 3 · geometry + per-slot solve | `region_geometry` `simplex_logodds` | one slot's own numbers, and ψ |
| 4 · strand | `strand_balance` | which strand a fragment came from |
| 5 · density and prior | `landscape` `capture_efficiency` `intron_departure` `lock_departure` `rna_presence` | how dense a component is, and the priors |
| 6 · the solve | `diagnostics` `sweep` `messages/` | what one neighbour tells another |
| 7 · assemble | `calibrate` `priors` `result` `track` | turning the solve into a result |

### 5.2 Calibration is message passing

> **An exon's gDNA level cannot be measured. It can only be imputed from its neighbours, and imputation across the
> chain is message passing.**

gDNA is directly measurable only where no mature transcript crosses: intergenic and intron regions and the boundaries
against them. An exon holds gDNA plus RNA; its `intron|exon` flank's gDNA density bounds it from below and the flank's
certified sj flux from above. That is a fact of the annotation and the deposit rule, not of an estimator, so the solver
is a sweep over the chain, not a per-object fit.

- **RNA is the residual and is never predicted**: gDNA is near-uniform and measurable before any solve, RNA spans six
  decades with no genomic autocorrelation. Under capture an exon's roles exchange — its RNA is measured locally by the
  boundary's flux — so the residual is whichever component the data do not measure there.
- **The boundary axis splits on whether mature RNA can cross**, not on whether a junction attaches: an `exon|intron`
  boundary is near-pure gDNA under sparse nascent RNA, an `exon|exon` boundary is crossed freely
  (`TRAPS: mature-rna-never-crosses-a-boundary`).
- **Pass 0 bootstraps the prior**: it must solve enough slots, not all, to train the landscape (§7.1). **An imputation
  is weak by definition**: every step charges an honest width, and a regression on stranded data is a precision defect
  until proven otherwise (`TRAPS: an-imputation-must-cost-something-every-hop`). Strand specificity is a spectrum, so
  nothing switches off at a threshold.

### 5.3 The geometry and the strand model

`region_geometry.build_region_geometry` builds every slot's gDNA and RNA opportunity before any count is read and owns
every divisor below it — contained placements at a region, crossing placements at a boundary, each on its component's
own law — and the published gDNA lengths are projected off it. Precision is per component, never one scalar. A known
bias: an unspliced crossing's RNA half takes an unbounded reach, over-calling gDNA before a polyA site. A TOTAL
abundance is a pre-solve instrument only. The initial belief is the signature class: G1 locked and never solved, at
the gDNA share its own strands leave it; G2 one strand and resolved by it; G3 both strands (AMBIG).

- **κ, the RNA sense fraction, is the genuine junctions' rate.** A stranded library's annotated junction is genuine
  RNA (at the library's minority-strand rate), a splice artifact (misaligned gDNA, ½) or reversed; when junctions exceed
  depth 1 the three-class likelihood over the per-junction strand table is maximised jointly and oriented by fitted
  junction support (`m₂ > m₀`), and κ is the `Beta(1, 1)` posterior mean over the reads its maximum credits to RNA
  (`junction_fit.fit_junction_strand`, `strand_balance`). Every κ consumer reads this one count.
- **The strand overdispersion is 0 for both components — binomial — by policy** (`calibrate._sweep_inputs`): no
  population measures one cleanly, and an od set too high mutes the channel. It returns only when proven needed, first
  as an RNA-only value from the deepest junctions, developed on real data across libraries.
- **The strand channel is live iff the junction fit clears both Occam and symmetry gates** (`junction_fit.fit_junction_strand`,
  `strand_balance.strand_discriminability`): the mixture must beat `Binom(n, ½)` by its Occam penalty, beat the
  symmetric mixture (`w₀ = w₂`) with positive genuine-vs-reversed Bayes factor when `m_tot > 1`, and have positive
  `strand_discriminability` (`ln BF = N·ln 2 + ln B(κ̂(N + 2), (1 − κ̂)(N + 2)) > 0`) on both the RNA-credited and total
  spliced reads. When dead, `StrandModel.genuine_n_same` prevents unequal-depth ties or single outliers from reading as
  live. Calibration uses `channel_kappa = ½` for an inactive channel in the initial beliefs,
  transfers and sweeps. The fit stays available for diagnostics. With no spliced reads
  the protocol is unstranded. The gDNA strand probability is always ½.
- **A locked object reads its strands** (`lock_departure`, EQUATIONS §7.3). A G1 object was booked as gDNA whole, the
  one place the strand likelihood was not read. gDNA lands on either strand evenly, so what one strand of a locked
  object holds beyond the other is not gDNA: a read placed at the wrong copy of a duplicated sequence, hanging over an
  annotated end (issue #18), or a transcript the annotation ends too soon (issue #12). The fit is the introns'
  departure prior's two groups with the lock as the null, and ε̂ the library's own rate of departed locks, with no
  prior and no setting. **A locked object is gDNA until its own strands say otherwise** (the owner, 2026-11-21): the
  lock keeps the posterior over its prior, so a single fragment or a balanced few are all gDNA at any ε̂, and the
  library's rate tempers a lock its strands move and never moves one by itself. The object's gDNA share is its
  booking, so its training of the landscape (a one-sided lock is wider than the location floor and trains nothing),
  and the background's law reads it. **The sweep reads only the part that is still a lock** (the owner, 2026-11-21):
  the edge rule floors the exon beside a lock with a structurally pure count (issue #41), and what a departed lock's
  strands share is an estimate, as a single-strand slot's gDNA is, and floors no neighbour. Against handing the sweep
  the share, it is even at 5 % gDNA and above and better with none. The kernel is unchanged. A dead strand channel, and a library whose every lock is balanced, are the lock bit
  for bit: every row on the simulator's own alignments, and every unstranded row. It cannot help an unstranded
  library, whose transcribed fragments are balanced too (issue #1).

### 5.4 ψ, the per-slot solve

ψ (`simplex_logodds`; natively `psi_kernel.h`'s `solve_slot`) is the posterior over a slot's composition on the
2-simplex, in λ, the gDNA-vs-RNA log-odds, and θ = arcsin τ, the RNA tilt: the strand term, the gDNA arm (the symmetric
Jeffreys reference, plus on the refits the landscape at the density each cell implies), the RNA arm (the reference
alone) and the delivered message rows. It never reads the spliced mass.

- **The strand term is the binomial of the slot's two strand counts**, at each cell's own split (EQUATIONS §5.1;
  measured, 2026-12-12). Three simplifications of the solve were measured one at a time on 82 simulated libraries:
  this one, RNA level lanes read as floors only, and the tilt atoms freed of the witness rule (EQUATIONS §9f). The
  binomial is the one kept. The floors-only lanes lowered the gDNA booked on every library they moved, 73 of them,
  by up to 91,823 fragments. Freeing the atoms lowered it on 31 libraries, by up to 19,974, and raised it on 32, by up
  to 2,464.
- **ψ's one reference location is the intron abundance model, at introns.** An intron's unspliced count `C` is read
  against the gDNA law of this library's own intergenic regions (`gdna_density.background_law`, fitted once per
  calibration): the row `log((1 − ε)·NegBinom(g; ρE, size) + ε/(C + 1))` joins the intron's ψ, its precision joins
  `τ_λ` (an own channel, §7.1), and under the transfer policy it is the intron's own claim (§6b). Where the strand
  channel is silent the row is the intron's whole composition evidence, which is its purpose: an intergenic region
  admits no RNA, so its density is gDNA's, measured. ε (`CalibrationConfig.intron_departure_prior`, a run setting) is
  the prior that a region is not at the background (a probe's reach, a copy-number change, a mappability gap,
  unannotated transcription). It leaves the row's peak alone and caps its tail, so an intron's own decisive strand
  evidence outweighs a background it contradicts, and the same ε keeps a region the law cannot explain from setting
  the law: the rate is read from the pool's shortfalls, the spread from the two-part likelihood (EQUATIONS §7.1).
  **A stranded library measures its introns' own ε** (`intron_departure`, EQUATIONS §7.2). Its single-strand introns'
  strands say how often the background misreads an intron, and the introns' rows read at that rate, the run setting
  the prior's centre. The intergenic pool keeps the setting: its regions depart at a rate no strand measures. The
  strands catch every misreading. One is a departure of the intron's gDNA, such as a probe's reach. The other is a
  sparse intron: where the background expects less than one fragment, the row, which charges nothing for RNA, reads
  each fragment as RNA. On the VCaP mix, whose exome-captured DNA leaves most introns under one fragment's
  expectation, ε̂ is 0.995, and the rows step aside for the strands. On the ladder's stranded capture-OFF rows ε̂ is
  2–4·10⁻⁴. **An unstranded library keeps the setting**, so nothing catches its sparse introns' gDNA being read as RNA:
  at an expectation of 0.2, a pure-gDNA intron reads 32 % gDNA from one fragment and 11 % from three (50 % with no
  row). The row is read at the λ nodes, except that the node whose lattice cell holds the background's mode reads the mode, so a deep
  intron's peak, narrower than a cell, is never lost between two nodes. No other slot carries a location term, and none
  returns as a flag or constant.
- **The shared λ lattice** uses `CalibrationConfig.sweep_logodds_step` over `[−L, L]`, `L` the larger of
  `sweep_logodds_window` and the landscape's derived demand (`DensityLandscape.required_logodds_window`); the step is
  fixed, so a wider bracket never coarsens it. **The θ integral adapts to the integrand**: strand-only rows integrate
  on a peak-following window (`compute_tilt_window`: within `T = −log ε₆₄` nats of the maximum, `⌈2T/π⌉ + 1 = 24`
  trapezoid nodes), while rows with a delivered RNA level profile integrate in half-domain coordinates `x = √(1 ± τ)`
  with an exact-knot two-pointer merge and adaptive 3/7-point Gauss–Kronrod quadrature
  (`EQUATIONS.md` §9e). The strand-only window uses bracketed Newton steps followed by bisection
  when needed. The delivered integral reports unresolved rows at its numerical limits.
- **Concentrated posteriors.** If one node holds at least 40% of the conditional RNA mass,
  a local subdivision can refine the median, log variance and RNA strand ratio. It retains
  the grid knots and leaves incoming profiles and the no-RNA odds on their original axes.
  Edge checks and a four-pass bound limit this work (`EQUATIONS.md` §9g).
- **The tilt atom**: an AMBIG slot's tilt is {pure +, pure −, mixed} at equal reference weight, two columns at τ = ±1
  beside the continuum (`slot_cube`); a held RNA level on a strand rules the other strand's atom out
  (issue #42).
- **The no-RNA hypothesis** (`rna_presence`, EQUATIONS §9g). The reference is a prior on how much of an object is RNA,
  and a prior with a density cannot say "none": an object that holds gDNA alone was booked short of whole at any
  depth, and the EM received the shortfall as RNA. So ψ asks first whether the object holds RNA at all. An
  object of an annotation class holds RNA with probability ε, learned per library per class by marginal likelihood
  with one pseudo-slot on each side; otherwise every unspliced fragment it holds is gDNA, one more cell of the lattice
  at `f_g = 1` (the atom). **A spliced molecule certifies RNA**: the boundary it crossed and both regions that joins,
  the region a junction's body lies in, and the whole exonic block of a certified exon. A certified object has no atom
  and does not train ε. This is "gDNA until proven otherwise" with a spliced molecule as the proof and the library's
  own odds of "otherwise" everywhere else; RNA that only a class proves in aggregate stays gDNA (the owner,
  2026-11-29). The hypothesis predicts an even strand split at every κ, so it has no strand gate: an unstranded
  library reads it through the density terms alone. The sweep under the last fitted landscape measures each eligible slot's
  log Bayes factor at even odds. All eligible slots train the class share, including those with decisive strand
  evidence. One further sweep applies the fitted odds. Both sweeps use the same initial belief, messages and
  landscape. The point mass participates only in the final slot solve. The median reaches exactly 100% gDNA when
  the point has more than half the posterior mass. Under capture, weak nascent signal at intron–exon boundaries
  can consequently be assigned to gDNA.
- **The read-out** (`compose`): `f_g` the median of the mixture, with its continuous part interpolated on λ
  (`TRAPS: interpolate-on-the-axis-where-the-lattice-is-uniform`), with `Var(log f_g)` its moment and the RNA split
  `(1 − f_g)·w_+`, `(1 − f_g)·(1 − w_+)`, so the composition closes identically. The median, because it is closer to
  truth at both vertices, where most error lives. A slot with no counts publishes `(0, 0, 0)`.

---

## 6. Calibration: the solve

### 6.1 The backbone and the policy

| file | role |
|---|---|
| `sweep.py` | THE BACKBONE: the structure, the library, the locus blocks, one native call (`native.solve_blocks`), the assertions; it knows nothing of capture, splices, levels or lanes (`test_sweep_backbone.py`) |
| `diagnostics.py` | `SweepDiagnostics` and `CalibrationDiagnostics`, the instruments' records of a solve; production passes none |
| `messages/__init__.py` | the interface (`Policy`: a name, a strand model, a library) and `ChainView`, with no belief field, and `view_fields`, the per-slot arrays the kernel takes |
| `messages/silent.py` | `SilentPolicy`, which sends nothing: the measured floor (`message_policy = "silent"`) |
| `messages/transfer.py` | `TransferPolicy`, the shipped default; its builders, passes and solve are `native/transfer_kernel.h`'s |

- **A terminal receives nothing.** A region admitting no RNA strand (`is_region & g1_locked`) is fixed before a message
  exists and no step enters it, so the chain breaks into independent loci there and is solved a block at a time
  (`region_chain.locus_blocks`), each block reading the terminal beyond its end.
- **One native call, one path.** `native.solve_blocks` runs each block end to end on its own thread and arena and
  reduces nothing across blocks but integer counts, so the answer is bit-identical at every thread count and block
  size (`sweep_block_slots` and `n_threads` are resources). The gates read the one implementation through bindings
  (`_solve_impl.testing`'s `transfer_prepare`, `transfer_pass`, `transfer_solve`; `tests/calibration/_transfer_harness.py`).
- **Every sweep runs the whole layer**, which reads observations, geometry and the library, never a belief or the
  landscape; a refit's messages equal the last refit's and are recomputed, never cached.
- **The final solve's tilt integrals are kept across the refits** (`native/tilt_cache.h`, one `TiltCache` per
  `calibrate._solve`). A λ row's integral (`gk7_integrate`) reads the slot's counts, κ, the
  lattice and the delivered RNA level row; the gDNA arm, the composition and intron rows and the no-RNA atom join the
  row after it. So the refits on one lattice integrate the same rows again, which was three of the five sweeps'
  integration. The cache keeps each slot's inputs and its rows, and the final solve reads a row back only where the
  slot's inputs are the kept ones bit for bit; a sweep on another lattice or κ empties it. Its storage is mapped per
  worker and unmapped whole when calibration ends (`TRAPS: freed-is-not-returned`). The answer is the same bits with
  or without it (`tests/calibration/test_tilt_cache.py`).
- **The one contract**: a message may use the destination's constants and observations, never its belief
  (`TRAPS: a-message-from-the-destinations-belief`); a recipient may only widen an arriving claim by its own counts. The
  kernel builds each row from the source's claim and what the source holds, so this holds by construction.
- **The assertions** (`sweep.AssertionCounts`): the kernel sees only the two neighbour states, and every delivered row
  is one finite row per slot on the grid. A violated assertion raises; each assertion counts its eligible slots
  (`TRAPS: could-the-arm-have-fired`).

## 6b. The message layer

`messages/transfer.py`'s docstring states the transfer policy in full; these are the rulings that bind it.

**A step carries a LEVEL or a COMPOSITION.** A level (`ρ_g`, gDNA per placement) survives population changes —
termini, strand flips, splicing — since gDNA is genomically continuous, and dies at an enrichment change. A composition
(`f_g`, gDNA's share of the crossing population) survives enrichment, which lifts both components alike, and dies at a
population change. One always survives, so the licence question is the currency question, asked per face kind —
`object class × {splice site, terminus, both}` from the flag bits (`TRAPS: an-object-class-does-not-see-a-terminus`). A
message's population is whatever enters the destination: the splice-in includes the spliced fragments, the splice-out
excludes them. Level and composition transfer are two point hypotheses about one log enrichment; nothing switches.

**The recipient decides, by formal forward-backward.** A sender publishes its claim unchanged; the recipient forwards,
modifies or stops it. `pass_block` runs a forward then a backward pass, each recipient holding its neighbour's claim
composed with what that neighbour holds from its far side, so no node hears its own claim back; silence and no
neighbour are the received table's two states (`ReceivedView`). `solve_block` solves each node once from its evidence,
its two held messages and the gDNA prior. **The completion contract**: no slot is skipped; a message crosses a run of
`exon|exon` boundaries charging each step its own width, and where composition cannot cross the gDNA level still does.

**The composition rules** are a kind and its parameters at `(destination, side)` — FORWARD, TRANSPORT, SPLICE-OUT,
EDGE, LEVEL (`transfer_rows.h`) — at most one per face, optional rows beside a presence mask read first:

- **intron ⇄ its boundary: FORWARD.** An intron's claim is its strand profile and its abundance row (§5.4), which add
  as independent witnesses. One unspliced population, so the density odds are shared and the count log-odds
  shift by `log(Eg_i/Eg_b) − log(Er_i/Er_b)`, adding no width; into the intron only under a shared single strand
  (`boundary_shares_strand`) and a live strand channel.
- **boundary → exon at a licensed face: TRANSPORT, the splice-in map** (`splice_faces`, `face_map_lambda`,
  `transport_row`; licensed is no terminus and one strand set, `face_is_licensed`). The certified flux caps the exon's
  claimable gDNA share, the row widens by `trigamma(n_u + ½) + trigamma(n_s + ½)`, and two faces sum as independent
  witnesses. Registered by geometry, never gated on the strand channel, so it survives where that channel is dead.
- **exon → boundary: SPLICE-OUT, the map read backwards** (`splice_out_row`): the mature share is removed and the
  enrichment cancels. The exon sends only its own strand row where its channel is live, so an unstranded exon says
  nothing; the width is the marginal over the measured ratio's log, at `trigamma(n_s + ½) + trigamma(n_u + ½)`.
- **A terminus** (`terminus_rules`, `outside_flank`): the outside flank is read off the flag (TSS+ / TES− bodies extend
  right, so the outside is the left flank) and licensed by the splice-out law with the spliced crossing's RNA rate. The
  inside region takes LEVEL, the level rule: the boundary's own strand profile through the level-kept map, blurred by
  both totals' counting and the pair's own discrepancies. A level comes from the sender's measurement only.
- **The alternative splice site** (`junction_flanks`): each flank pair holds two witnesses of one quantity, and where
  they disagree beyond counting the pair's messages widen by `max(0, d² − v)` (`blur_row`); nothing is shifted or
  pooled. At an sj+terminus boundary the terminus decides the side and the flux sits on the junction's exon side
  (`junction_exon_side`); a flux is never a crossing.
- **The `intergenic|exon` edge → exon: EDGE, one-sided** (`edge_level`): at least the edge's gDNA density at Poisson
  width and nothing above, since no local witness prices capture's lift of a probed interior; a zero count is vacuous
  (issue #41).

A blur preserves relative likelihood in its tails: small sums use a local log-sum-exp, no floor flattens distinct
tails, and an exactly-zero window stays zero.

**The gDNA level lane: gDNA is always conveyed, as a lower bound** (`gdna_lane`). A level is a profile over
`u = log(ρ/ρ_ref)`, `ρ_ref` the library's structurally pure gDNA density, so it needs no map and crosses a node with no
total. It is the default rule of every face without a composition rule, so a stop by omission is impossible. An empty
node forwards it; a full node emits the INTERSECTION of its own lower side and the held level (never the product, which
ratchets); the recipient prices the step (`step_price`) and takes the level as a lower bound only — darkness under
capture is not absence. A held composition is never re-issued as a level. A two-sided bound needs a witness that the
library's gDNA is enriched, which no message has (issue #43).

**The RNA level lanes** (`rna_lane`). A both-stranded slot's split pins only a line in `(f_g, f_+)`; since
`½ f_g + κ f_+ + (1 − κ) f_− = p_+`, a lower bound on one strand's RNA is an upper bound on the gDNA share, so the three
lower bounds and the node's counts bracket it from both sides.

- One lane per strand (`LevelsView`), one shared RNA origin. Strand `s` crosses a face iff the boundary carries none of
  `s`'s bits and both nodes admit `s`; across `s`'s junction it enters `s`'s intron, not its exon; a terminus of `s`
  stops it. Two-sided only between an intron of `s` and its own boundary.
- Every step pays the pair's price, both column counts' counting plus their disagreement on `count − other`, where gDNA
  cancels. Sources: a single-strand node's own claim (`rna_level_of_profile`) and the certified flux at an exon's
  junctions, lower-sided and one step (`flux_level`), priced on the exon's column count over the protocol's share of
  the opportunity (`read_column`).
- Delivered as one row over ψ's cube at AMBIG nodes (`simplex_logodds.CubeRows`), and as a ceiling at single-strand
  nodes (`rna_row_of_level`) only from a face that sent no composition. The tilt has no lane, and no RNA level is read
  from a belief (`TRAPS: one-hop-lifted-out-is-still-the-relay`).

**The library** (`TransferPolicy.library`): the two coordinate origins and whether the strand split is a live witness,
the only things a message knows outside its block. **Every message idea is judged twice, never pooled**: at pass 0
(`calib_refit_iters = 0`) and through the full pipeline, since the landscape trains on pass 0 and returns its errors
everywhere (issue #23). Unstranded rows must win against `silent` and
stranded rows do minimal harm (issue #26).

---

## 7. Calibration: the landscape, the capture efficiencies and the result

### 7.1 The landscape prior

The landscape (`landscape.fit_landscape`) is `P(log ρ_g)` over the slots, fitted on the previous solve's deconvolved
gDNA and read by ψ's gDNA arm on every refit; nothing else carries between refits. The estimator is
component-agnostic; who trains it is the caller's (`calibrate._fit_gdna_hyperprior`;
`tests/calibration/test_landscape_training_population.py`):

- **Regions train; boundaries and AMBIG regions do not**: a boundary's two-flank mixture fills the valley between the
  modes, and AMBIG is what the prior resolves. A live region with no unspliced mass is a zero-count ANCHOR and trains
  regardless: the strongest depletion evidence there is.
- **A node whose only evidence is a bound does not train**: `RegionBelief.has_composition` (an own channel, structural
  certainty, or a received composition row) selects; levels, ceilings and cube rows are bounds. An intron's abundance
  row is an own channel: its count against the measured background, two-sided wherever the background holds.
- **The location floor**: a slot trains only where `Var(log f_g) ≤ 1 nat²` (`CONSTANTS.landscape.located_var`, the
  one-fragment wall through `Var(log c) = 1/c`); above it precision is a continuous weight (`landscape._reliability`).
- **The grid spans every slot the prior is read at** (`fit_landscape(domain=…)`), so the training cut never moves
  the axis; a location-free kernel is placed by the previous refit's landscape (`landscape.estep_kernels`), a counted
  one keeps its own location.

A provisional allocation is not an observed origin: no first landscape trains on intronic observations as known gDNA.
Weak-strand nascent RNA booked as gDNA can become the bulk (issue #24); the
prior's double entry into ψ is issue #21.

### 7.2 The capture efficiencies

**Capture is a spectrum, decided per object**: a plasma panel enriches scarce transcripts that stay a tiny fraction
of the library, and a panel can hold ten genes, so that an object is captured is decided by that object's own gDNA
count. Every reading belongs to one region or boundary and is continuous in its count, with no threshold constant,
and no enrichment is the limit where every efficiency is 1. **Capture has a local footprint**: a probe binds any
fragment overlapping it, so enrichment is shared with adjacent regions, boundaries and the connected junction,
represented at the object resolution, never by reconstructing probes or by a fixed cutoff.

**Capture inference is probe-free** (owner reaffirmed 2026-11-11): Rigel learns enrichment from the reads and
annotation; it must not depend on a bait-sequence file, probe coordinates or panel-design metadata. Probe designs
used to construct validation truth do not become inputs to the production estimator.

gDNA is one physical template before capture, so an object's gDNA density after capture, over the density of the
uncaptured background, is its capture efficiency. An object is a region (its contained fragments) or a boundary (its
crossing fragments). An uncaptured library still carries copy-number changes, local rate dispersion and sparse-count
noise that a raw density ratio would read as probes, so the capture reader (`capture_efficiency.fit_capture_reading`,
run after calibration's final sweep, on its counts and never back into them) is four statements (`EQUATIONS.md` §11):

1. **The law.** The library's genic regions and boundaries are fitted by monotone ECM to a pure two-component negative
   binomial mixture under Jensen-interpolated fractional-count likelihood (`interp_k = True`): an uncaptured unimodal
   background (`0 ≤ φ_bg ≤ 1`, size `s_bg ≥ 1`) and one captured component strictly above the background's spread
   (`ρ_c > e^σ ρ_bg`, `φ_bg ≤ φ_c ≤ φ_max`).
   - *Why the 64-level shifting grid and attenuated training counts were replaced.* The earlier 64-level grid shifted
     its support as `(ρ, s)` moved, so its EM was not monotone and depended on grid cardinality (issue #124), and an
     object above the grid's top read 1 (issue #125). Training on variance-attenuated counts `(r k, r S)` scaled down
     dispersion without matching any valid count likelihood (issue #123). `effective_counts` now uses `Var(log f_g)`
     strictly as a validity mask and passes raw `(k, S)` to both training and readout.
   - *Who trains.* Genic regions at weight `1` and boundaries with a genic flank at their conserved share of crossing
     opportunity (`clip(M_b / S_b, 0, 1)`). Intergenic sequence never trains, so adding, removing or perturbing
     intergenic regions changes no published capture number. Identical `(k, S)` rows merge at summed weight
     (`_merge_rows`), the exact sufficient statistic for both likelihood and linear-weight Vuong statistics.
   - *Why the background is held unimodal and `φ_bg ≤ φ_c`.* `φ_bg ≤ 1` (`s_bg ≥ 1`) keeps the background Gamma
     unimodal so it cannot pile up at zero and call every positive count captured. The captured floor `φ_bg ≤ φ_c`
     reflects the physical assumption that a captured object's gDNA density is its template level times its capture
     efficiency, so the captured component scatters at least as much as the background. Where capture is tighter than
     the background's regional scatter (such as saturating baits), the fitted anchor drops and readings rise
     (`MANUAL.md`, Known limitations); `CaptureReading.captured_size` is published beside `background_size`, and a
     relaxed dispersion floor (`φ_c ≥ φ_bg · ρ_bg / ρ_c`) remains experimental.
   - *Single-start initialisation, adaptive near-Poisson search and stopping.* One deterministic continuous weighted
     tapered start (with a `√ε` log-rate window around crossing ties and linear blend below half a fragment) removed the
     adjacent-float flips on the tested grids. Mixture fits can still switch under larger perturbations. Each conditional M-step fits `(ρ, φ)` via
     adaptive Fisher-scale + Jensen-adjusted Dean–Lawless moment probing, scanning by `capture_background_scan_step`
     and refining by tolerance-driven golden section (`_fit_nb_2nb`). Stopping uses `capture_fit_tolerance = 1e-8` with
     `capture_fit_max_steps = 1024` (1 to 158 steps across 82 simulated and 16 real libraries; `>6×` headroom), reusing
     accepted E-step arrays across steps and sharing one RAII context-managed `CaptureLawPool(n_threads)` per
     `fit_capture_reading` call across `_fit_law`, `_two_regimes` and `_read` (`1.08×–1.74×` faster at 8 threads on
     whole-genome real libraries, zero global threads, bit-exact across thread counts; issue #133).
2. **The standard library test.** The rival is one freely dispersed negative binomial (`0 ≤ φ_h0 ≤ φ_max`) on the same merged
   rows. Capture is accepted only when 3-df Schwarz BIC (`Δℓ > 1.5 log W`), both linear-weight self-normalised Vuong
   statistics (`min(Z_Vuong, Z_elev) > √(3 log W)`, with `Z_elev` restricting positive share evidence to elevated
   objects `k > e^σ ρ S`), and the zero-background guard (`bg_count ≥ ½`, finite `fold`) all pass. Self-normalisation
   bounds a single row's direct contribution at fixed scores by `√ω`. A repeated locus can cover many rows and
   can also change the fitted parameters. Test repeat influence separately (issue #121). If the gate fails,
   every efficiency is exactly `1`.
   The experimental `--capture-gate robust` limits negative evidence in the denominator
   from one dominant interval under the conditions in `EQUATIONS.md` §11. It retains the full
   signed gain and requires independent evidence of elevation outside that interval.
3. **The object.** Each supported genic region and genic-flanked boundary inside the background's spread
   (`k ≤ e^σ ρ S`) reads exact `1`. Above that spread, `_read` evaluates the continuous negative binomial
   (`interp_k = False`, preventing Jensen chord inflation on sub-1 fractional counts `0 < k < 1`) against the composite
   background ceiling `max(log NB(k; ρ S, 1/φ_bg), log Pois(k; e^σ ρ S))` and moves strictly monotonically toward the
   captured arithmetic posterior mean `(a_c + k) / (a_c / fold + ρ S)` by `moved = π (1 − e^{−g}) / ((1 − π) e^{−g} + π)`.
   - *No threshold constant and no variance cutoff.* The reading rises continuously from `1` past the likelihood
     crossover and takes raw unattenuated `(k, S)` for every valid supported object (removing the old `Var(log f_g) > 9`
     cutoff avoided `+39.9 %`–`+60.9 %` unstranded capture regressions and `+3.3 %` low-gDNA stranded regressions).
4. **The library weight and saturated level.** On resolved exons carrying RNA `n_r = (m_r − k_r)_+`,
   `a_r = n_r (1 − 1 / c_r)_+`, `A = Σ a_r`, `T = Σ n_r`, and `D = Σ a_r · clip(k_r − 1, 0, 1)`. Every departure and
   saturation is raised to the unified weight `w = D / max(A, T − A) = (D / A) · min(1, A / (T − A))` in `[0, 1]`.
   - *Captured-RNA-weighted visibility (`D / A`).* Measures whether claimed exons show at least two gDNA fragments
     strictly where capture is claimed (preventing a single repeat intron from carrying genome-wide visibility, issue
     #121), while shrinking smoothly toward `0` where gDNA is too sparse for reproducible per-exon readings (issue #2).
   - *Exon RNA-share odds (`min(1, A / (T − A))`).* Reads capture in full when claimed capture accounts for at least
     half of exon RNA (`A / T ≥ ½`) and tempers sparse artefactual claims whose RNA sits elsewhere (issue #1), at the
     stated cost of reduced weight on small panels holding under half of the library's RNA.
   - *Weighted-median saturation.* `gdna_capture_saturation` is the lower `a_r`-weighted median of `c_r` over
     claimed exons, raised to `w`. A signed sum resolves ambiguous half-weight crossings (50 % breakdown point,
     zero parameters). This level and every `c_o^w` use the same `1`-off-probes scale (`EQUATIONS.md` §11).

**The rulings the reader is held to.**

- **The decision is per object** (the owner, 2026-12-07): whether capture is read belongs to each exon, transcript
  or gene, never to a locus and never to a global on/off for the library, which misses panels of 10 to 50 genes and
  scarce targets. Capture stays unread until an object's own gDNA proves it. The reader this one replaced decided
  once per library through an exon-against-intron test, and read the simulated 10-gene panel at a weight of 0.
- **The ship bar** (the owner, 2026-12-10): no catastrophic failure on any kind of library. With no gDNA, or very
  little, transcripts under capture may be wrong and genes must hold. The reader does not have to be perfect; it has
  to be simple and robust. Measured on 55 simulated libraries, it is not an accuracy gain: on 53 it agrees with the
  reader it replaced (no gDNA pool total moves by more than 1,000 fragments), and on the 10-gene and 50-gene panels
  gDNA called RNA falls from 145,429 fragments to 24,372 of 1,000,000 (`ROADMAP.md`).
- **Accuracy is reported in fragments** (the owner, 2026-12-10; §0b).
- **No object borrows from its neighbours** (measured, 2026-12-10). A short exon region with no gDNA of its own reads
  exactly 1 even between two captured boundaries. The ruling of 2026-12-09 asked that such a region borrow from its
  immediate boundaries, and four forms of that borrowing were measured on the 55 simulated libraries under a rule
  fixed beforehand: take the simplest form with no catastrophic row, and keep a borrowing only if it removes a cost
  somewhere without adding one. Each was refused. Weighted by the region's size alone, the borrowing read short
  introns between captured exons as captured and under-called gDNA at 50 % gDNA. An exon region that adds its
  boundaries' evidence, weighted by the chance that a captured region of its opportunity is empty, removed error on
  five libraries and
  added it on three, and its weight is the fitted mixture's mass at levels near 1, which depends on where the fit
  stops (0.02 after 151 steps and 0.003 after 1,308 on the ladder at 5 % gDNA, where 171 regions moved by more than
  5 % between the two). The same weighted by the likelihood of the region's own count at its boundaries' density was
  no better. Mixing the region's reading with its boundaries' was catastrophic on the sparse-probe panel, where a
  captured region between uncaptured boundaries lost its own reading. The cost of not borrowing comes through the
  junction cap fit, which prices such a region as uncaptured: 21,810 and 34,805 more fragments of transcript error at
  5 % gDNA under stranded capture, on the simulator's alignments and on STAR's, of 10 million. The cost and where to
  recover it, in the cap fit and not in the reader, are issue #119.

**What it publishes.**

- Every supported region and boundary publishes its efficiency in canonical uncaptured-baseline units (the fitted
  background is `1`), raised to `gdna_capture_weight`. A weight of 0 claims no capture anywhere, and saturation and
  every efficiency are then exactly 1.
- Unsupported regions (`~gdna_capture_resolved_region`) and unsupported boundaries (opportunity at or below
  `opportunity_floor`, or non-finite variance) publish exact canonical neutral `1.0`;
  `gdna_capture_resolved_region` marks supported regions so `rna_captured_fraction` evaluates strictly over resolved
  exons.
- The saturated level (`gdna_capture_saturation >= 1`) is the `a_r`-weighted median of `c_r` over claimed exons, at the
  same weight and on the same scale, keeping `em_effective_length`, `gdna_em_effective_length`, saturation and
  `junction_capture_cap` in one shared unit. `CaptureReading` also publishes `background_size` and `captured_size`.
- Physical intergenic density `gdna_bulk_density = (K_ig + ½) / E_ig` is decoupled from capture inference and
  retained strictly as the intergenic background rate for multimappers (`None` on intergenic-free references).

**Where it stands down.** Each is stated in `MANUAL.md`, in fragments.

- *No gDNA, no capture reading* (ruled, above). With too little genic gDNA to fit a background, or none measurable
  where the reads are, the weight is 0. On all 16 simulated `g00` controls (14 development + 2 repeated validation),
  `gdna_capture_weight = 0.0`, `gdna_capture_saturation = 1.0`, every efficiency is exact `1.0`, and
  `em_effective_length == effective_length`. Across the `0.3 %–1 %` capture band (`w = 0.84` at `0.3 %`, `0.90` at
  `0.5 %`, `0.94` at `1 %`), genes and pools gain while per-isoform transcript splits pay (issue #83).
- *Uncaptured libraries.* Every simulated capture-OFF library reads exact `0.0000` (closing issue #139), except the
  uneven-gDNA / CNV control at `5 %` gDNA (`0.1269` development, `0.1516` repeated validation; upstream issue #132; `0.0000`
  at `25 %`). Uneven gDNA under capture is not separated from capture: an object's gDNA density is the product of its
  copy number and its capture efficiency (ruled 2026-12-07: it ships stated, and genes must hold).
- *Small and unusual panels.* A panel whose targets hold under half of the library's RNA is read at a reduced weight:
  the simulated 10-gene panel reads at `0.66`, and the 50-gene panel at `1.00`. A panel whose baits lie only in introns
  reads low for the same reason, since the RNA share is counted on exons.
- *Unannotated transcription*: RNA the annotation does not explain is booked as gDNA and, where dense, can read as
  capture; on stranded libraries locks read their strands (§5.3) to remove the one-strand part, while balanced or
  unstranded unannotated RNA remains (issue #1). Whether off-target cDNA depletes as gDNA does remains untested
  (issue #46).
- *Real data* (live calibration-only censuses, no truth; `ROADMAP.md`). Uncaptured total-RNA K562 reads exact `0.0000` at both 2 M
  and 81 M pairs (was `0.07` and `0.61` on main; issue #121 fixed). On the captured-DNA VCaP dilution series, 1 % depth
  stands down to `0.0000` (`0.006` on main), 10 % reads `0.75` (`sat 104`), and full depth reads `0.96` (`sat 391`). On
  eleven captured cfRNA libraries across depth/enrichment quantiles, the three strong libraries read `0.987–1.000`
  (`sat 1,795–12,640`) while the eight weak libraries stand down to `0.0000` (`0.013–0.115` on main, each failing
  `Z_elev ≤ 5.6 < 6.55`).
- *Unstranded capture*: deferred (issue #4); `calibrate._log_summary` emits a runtime warning whenever capture is
  detected on an unstranded library (`MANUAL.md`, Known limitations).

### 7.3 The result

`CalibrationResult` publishes per region and boundary the deconvolved gDNA and RNA masses (certified spliced crossings
join RNA whole), the composition, the gDNA lengths, gDNA's conserved share at every boundary
(`gdna_boundary_conserved_len`, unbounded where unmasked, since gDNA's template does not end), the capture efficiencies
in canonical uncaptured-baseline units (`baseline = 1`), resolved-region mask (`gdna_capture_resolved_region`),
saturated level (`gdna_capture_saturation >= 1`), and library weight (`gdna_capture_weight`), the decoupled intergenic
bulk density (`gdna_bulk_density`), κ and the QC density `gdna_density_global`. A zero-gDNA library, an intergenic-free
captured library, and a pure-RNA object are all valid outputs.

---

## 8. The EM's two length tables

### 8.1 The five length pools

Each pool is selected by structure, never by a fit, and a fragment enters when exactly one hypothesis survived —
determinacy, not provenance (`TRAPS: a-purity-filter-is-a-length-filter`):

| pool | rule | component |
|---|---|---|
| `DNA_INTERGENIC` · `DNA_INTRONIC` | contained in one intergenic · intronic region | gDNA, with unannotated · intronic RNA |
| `DNA_INTRON_EXON` · `DNA_INTERGENIC_EXON` | crosses one boundary, flanks {intron · intergenic, exon} | gDNA: mature RNA never crosses there |
| `RNA_SPLICED` | uses an annotated sj on its one surviving path | RNA |

An exonic contained fragment or a multi-boundary crossing is a mixture and has no pool. The contained pair dominates
off capture, the crossing pair under it.

### 8.2 The two measured laws

`fl.build_fl_models`, from one payload in one frame (`pipeline.library_fl_models`):

- **gDNA's law** (`gdna_pmf`, the uniform frame every opportunity reads): each gDNA pool divided by its own opportunity,
  then combined, never pooled raw (`TRAPS: opposite-tilts-must-not-pool`; `TRAPS: divide-by-a-probability`). A two-pool
  CONTRAST divides out the contained pair's contaminant, its purities from `gdna_density`'s one-sided rate
  (transcription only adds, so clean objects sit low); it fades to the pools' own mixture as their separation falls
  into noise. The law is shrunk toward the anchor (`CONSTANTS.fragment_length.pool_prior_ess`;
  issue #20).
- **RNA's law** (`rna_pmf`): the spliced pool's own counts at their sj opportunity (`fl.own_count_law`), Poisson at
  `N·π(l)·law(l)` with the law the anchor times a random-walk deviation at its evidence maximum. The anchor
  (`global_pmf`, every deposited fragment) is only what an empty pool returns, read as no RNA measurement.

Calibration and the priors read both laws refit on the drained tally; the second pass reads pass one's.

### 8.3 One shared law unless the data show a difference capture cannot make

The E-step scores an unspliced fragment's length by `f_R(l)/f_G(l)`; a placement's capture weight is common to both
origins and cancels, so capture enters only the normalisers. But gDNA's law is read off target and RNA's census on
target, so a scorer handed both reads what capture did to RNA's census as chemistry.

> **RNA's law is both origins' table by default, and gDNA's moves away from it only as far as the data show a
> difference capture cannot have made** (`shared_length_law`, decided after calibration in `pipeline.length_tables`;
> `EQUATIONS.md`, the EM's two length tables).

1. **The capture mixture** `G_c = (1 − c)·g + c·g·l/μ_g`, `c` the captured fraction that best explains RNA's census in
   `[0, κ_c]`, `κ_c` RNA's captured fraction under calibration's efficiencies
   (`capture_eff_length.rna_captured_fraction`); capture only lengthens, so `c = 0` where RNA's census is not longer.
2. **The decision** `w = clip(D/B − 1, 0, 1)`: `D` the Hellinger distance between the measured laws less sampling noise,
   `B` the most capture at `κ_c` can make over every response that rewards length at most proportionally; gDNA's table
   is the geometric path from `rna_pmf` (`w = 0`) to `G_c` (`w = 1`). Off capture `B = 0` and a resolved difference
   keeps each origin's law; an RNA law no spliced fragment measured gives one law (`rna_measured`).

A decision, not a blend: a real gap partly shrunk shifts the RNA/gDNA balance as surely as a false gap kept, so the
ramp is whole once `D − B ≥ B`; its form is the design's one choice. It reads no strand
(issue #27). RNA's normaliser carries each efficiency to the tables as
`c·share(g)/share(T_G)`, so at one table it is `Σ_o c_o·share_o(g)`, the null model exactly.

---

## 9. The locus prior and the EM

### 9.1 Loci, components and the scorer

`routing.FragmentRouter` scores every buffered fragment against its compatible transcripts (`scoring.cpp`): a
deterministic unique spliced fragment is assigned directly, every other becomes an EM unit. Loci are connected
components of transcripts linked by shared fragments (`locus.build_multi_loci`), each holding its transcripts,
annotated and synthetic alike, and one gDNA component. A template no hit of which reaches a transcript is intergenic
gDNA. A candidate’s terms are its length table, strand, per-base overhang penalty for the bases no
exon of it reads (past its ends, past an exon across a junction, in an intron a block spans or lies inside;
`FragmentScoringConfig.overhang_alpha`) and its junction mismatches at the library's mismatch price, or at the overhang
price with no rate to price one (a block's run into its intron from an exon reads the exon across, as far as it
reaches; `EQUATIONS.md` §16.5), plus a place weight and sequence on a
multimapper; one under
`pruning_min_posterior` of its place's best is pruned (issue #32; a unique fragment has one place, §9.4).

Coverage weights initialize the locus. With transcript length `L` and clipped fragment
length `f`, coverage as a function of position forms a trapezoid of height `min(f, L − f)`.
The scorer integrates coverage over the fragment, keeping a one-base floor on the mean.
A full-length fragment receives unit weight. Coverage affects the warm start alone
(`scoring.cpp`, `em_estep.h`).

After routing, the locus sorts units by candidate data before building equivalence classes.
Identical likelihood rows share a multiplicity. Initial votes are summed in this order, then
the coverage storage can be released. Assignment visits the same order and writes choices
back to the input records. Equal units can exchange individual draws after a permutation
without changing the count table.

> **gDNA can explain an alignment it can produce: unspliced, and implicit (a pair whose gap could hold an annotated
> intron). A multimapper can be gDNA if any of its alignments can; a sequenced junction cannot. gDNA then COMPETES as
> an RNA candidate does** (`scoring.cpp`'s `gdna_can_explain`, `gdna_competes`).

gDNA's term is the unspliced term at the genomic footprint whatever the label, and a footprint its length law cannot
produce is pruned with no length cut of its own.

### 9.2 The capture-contracted length — one shared rule

> **Every EM component — the locus gDNA, every synthetic span, every annotated transcript — takes its contracted
> length by one rule: the sum over every object its fragments deposit on of its CONSERVED SHARE there times that
> object's CAPTURE EFFICIENCY, `L_T = Σ_pieces S_T(p)·c_p + Σ_cuts M_T(k)·c_k`** (`EQUATIONS.md`, the conserved frame).

Pieces are the regions a template covers and a cut is the boundary or junction between consecutive pieces; the shares
follow the deposit rule's own split (`effective_length.conserved_cut_shares`) and total the fl-marginal length exactly.
Transcripts scale their length by `Σ share·c / Σ share` (`capture_eff_length.transcript_capture_eff_lengths`); the
gDNA component sums its locus's region supports and boundary shares at their efficiencies (`priors.assemble_priors`).
With no landscape every length is its uncontracted span, bit-identically.

- **A junction is priced by conservation of bases**: `c_junction = c_lo + c_hi − ½(c_intron,lo + c_intron,hi)`, within
  `[0, max(the junction cap, the best object it touches)]`, since a fragment binds its best single probe part
  (`capture_eff_length._junction_prices`). **Capture is local**: only objects within a fragment of it enter.
- **The junction cap is RNA's** (`capture_eff_length.fit_junction_cap`, landed 2026-11-13). gDNA never crosses a
  junction, so the reader's saturated level says only what gDNA shows. The cap starts there, at the capture weight
  (§7.2), and is raised as far as the library's junctions support, each read on its own footprint: its conserved spliced
  mass against the unspliced RNA of the exon regions beside it that its transcripts alone cover (`EQUATIONS.md` §11).
  The counts never lower it, and with no level above the uncaptured background (a capture weight of 0, or a saturated
  level of exactly 1) it is not fitted: no capture is read, so there is none for a junction to exceed. The lengths and
  a multimapper's place weights read the one value (`summary.json`'s `junction_capture_cap`).
- **A fragment binds its best part across a junction** (`capture_eff_length._best_part`). Where gDNA's fragment at a
  cut runs out of the exon into the intron, RNA's runs across the junction into the next exon, and gDNA has no such
  placement to read it by. So the part of a cut's share from placements that leave its exons across a junction is priced
  at that junction's crossing level where it is higher: a boundary inside an exon near its end, and a junction beside a
  short exon. The crossing level is conservation's sum up to the cap. The best object beside a junction is not passed
  on: it is one gDNA object's own reading, and passed on it would carry that object's noise to every cut near it. The
  rule only raises, a template with no junction keeps every cut at its boundary, and the cap's fit reads every
  junction's term at the same prices. It reads high where the only probe lies across the junction and the placement
  starts far from it. And it passes on whatever the junction rule reads: where a library reads a capture level it does
  not hold (issue #1), or reads one from almost no gDNA, the cuts beside the junction take that level too, and the
  split between a gene's isoforms pays (issue #83).
- **A junction's price is never pooled**: some are probed by a probe spanning the junction and some are not, so each
  keeps its own two boundaries and intron, no junction's price is evidence for another's, and any gain from pooling
  them is chance another panel reverses. The cap is the rule's one library level, as the saturated level was, and its
  fit reads every junction on its own footprint. **Capture efficiency stays outside the EM**.
- **The yield's two consumers**: the contracted length is a YIELD and enters only the E-step, where only ratios within
  a locus decide, and the locus prior's gDNA length. TPM uses the plain fl-marginal length, since Rigel never knows
  which transcripts a panel probes. The yield has no floor — a component with no start position cannot emit — and its
  uncertainty is not propagated through the EM.

### 9.3 The locus prior

> **The EM's gDNA share is gDNA's share of every fragment in the locus, and both sides of it are one tally**:
> `P_g = U·G_c/T_c`, `P_R = U − P_g` (`pipeline.em_pseudocounts`), with `G_c` calibration's gDNA count of the locus,
> `T_c` its count of every fragment it deposited on the same objects, and `U` the units with a gDNA candidate. A
> fragment is in the numerator only if it is in the denominator (the owner's ruling, 2026-11-14).

The deterministic spliced fragments skip the E-step but enter every M-step, so the prior is neutral iff
`P_g : P_R = G : (N − G)` (`EQUATIONS.md`, the pseudocounts' odds). The strength is one pseudo-fragment per eligible
unit, with no knob and no derivation (issue #30). The RNA pseudocount goes to
every RNA component in proportion to its evidence, so a component with none receives nothing.

**The count** (`priors.assemble_priors`) holds each gDNA candidate fragment of a multi-locus once: the regions it
overlaps and every boundary touching them, the outer two included, since a fragment crossing a locus's boundary is its
candidate; only the crossing term converts, by the boundary's own `mass / count`. The pooled `q` is
issue #28.

**The fragment count** (`LocusPriors.fragment_count`) is every deposit on the same objects by the same shares: each
region's whole contained count, each boundary's two banks at their own conversions, and each sj's conserved mass at
the locus of the exon regions it joins, which the result names (`CalibrationResult.sj_src_region`, `sj_dst_region`).
Until 2026-11-14 the share's divisor was the EM's count of the locus's unique fragments, while the gDNA count held
every multimapper at its drawn placement. On an aligner's input the multimappers join most of the library into one
locus (61–96 % of the located fragments on the STAR rung) and are 4–7 % of it, so the share read that much too high:
1.030 at STAR g98 stranded capture ON, clipped to one, an RNA pseudocount of exactly 0 on 7.66 M fragments. The
simulator's alignments hold no multimapper and could not show it. A gDNA count above the fragment count is now
refused (`EQUATIONS.md`, the pseudocounts' odds).

### 9.4 A multimapper's places, and the intergenic background

> **A fragment's likelihood under a component sums, over its places, each place's term times its capture weight; hits
> overlapping on one reference are one place, read at their best** (`scoring.cpp`'s `merge_places`). **A place's weight
> is the deposit rule's mass at the reader's efficiencies, `w = Σ_o m_o·c_o`, on every candidate there, a place across
> junctions binding its best part as a transcript's length does (§9.2)** (`capture_eff_length.place_log_weights`).
> **A hit with no transcript candidate is an intergenic place: uncaptured, at
> calibration's bulk gDNA rate, a per-unit background no locus carries, never pruned** (`em_locus.h`'s
> `IntergenicTerm`; `EQUATIONS.md`, a multimapper's places). **Pruning runs within each place, never across places:
> a place keeps each pool's candidates within the bound of its own best, and its gDNA term within the bound of its
> own best RNA, or always where it has none** (`scoring.cpp`'s `keep_within_places`).

Every place a fragment was aligned to stays in the EM, so which copy it came from is decided on the whole likelihood
and the components' abundances: a likelihood ratio of 1e-4 between two paralogous copies is overturned by an
abundance ratio of 1e4, ordinary between an expressed gene and a silent copy.

Intergenic is uncaptured (`priors.intergenic_gdna_rate`) because an aligner puts captured genic fragments on
intergenic copies, and their efficiency would turn that artifact into gDNA. The rate is fixed from calibration, never
re-estimated across loci, which would couple every locus to every other. The background's mass is intergenic gDNA in
`summary.json`, never in the loci table; a unit it wins is stamped `ZF 0x25` on every record and `ZH 1` on none.

### 9.5 A hit's sequence

> **At the library's mismatch rate ε, every candidate at a multimapper's hit carries the hit's sequence against a
> matching aligned base, `NM·log[ε/(3(1 − ε))] + clip·log[1/(4(1 − ε))]`. A one-hit fragment reads neither: its
> sequence is common to every candidate** (`scoring.sequence_log_penalties`, `scoring.cpp`'s `score_mm_alignment`;
> `EQUATIONS.md`, a hit's sequence).

No unique unspliced base read with NM means no price (a junction mismatch then costs the overhang price); `ε = 0` makes
a mismatch impossible; `ε ≥ ¾` prices nothing. The draw reads the same prices (§4). The clip price can only favour the
contiguous reading, the one gDNA can explain: a short-anchor contiguous alternative clips what it cannot place, and a
free clip would read it as a false tie (issue #140).

### 9.6 The solver and whole counts

- Accelerated VBEM (`EMConfig.mode`) starts from the coverage-weighted warm start projected through the
  calibration prior. The two plain steps set the support. Extrapolation excludes components that reached the
  floor and keeps them there. A jump that would remove a live component is shortened toward the plain step
  (`backtracked_squarem_step`). The intergenic data count can reach zero without losing its place.
- For two plain steps `x → y → z`, take `r = y − x` and `v = z − y − r` on that support. The S3
  proposal is `x + 2 s r + s² v` with `s = ||r||₂ / ||v||₂` bounded to [1, 256]. Zero curvature
  gives the plain double step. Both vectors use the same units, including the intergenic slot.
  Rescale both by their largest absolute entry before squaring. The cap bounds the quadratic
  multiplier to 65,536 while allowing the large steps measured on slow loci.
- Compare the proposal's L1 residual with `||z − y||₁` in normalized shares, including `M / N`.
  A larger residual rejects the jump and keeps `z`. The stabilizing step measures this residual
  within the three-step budget. `squarem_rejected_count` counts these rejections separately from
  step halvings. A tolerance stop requires small outer displacement and small incoming residual.
  The optional profile measures a fresh residual at the returned state.
- **VBEM remains the default.** The digamma update suppresses small components. The initial votes
  can determine how a locus splits fragments between similar transcripts. The default 1,000-step
  budget allows 333 iterations. In an earlier simulation, extending the run increased transcript
  error by 2.5 % and gene error by 7.9 % at nine times the solve time. A small residual describes
  the iteration. It gives no guarantee of estimation accuracy (issue #34).
- **Experimental alternatives.** `map-newton` fits nonnegative rates, including the intergenic
  alternative when present. It bounds the possible objective improvement on the full support.
  `map-sparse` also tests whether the data support excluding annotated transcripts. Its tests
  charge the accepted set of removals against the full fit, with protected groups and a work limit.
  See `EQUATIONS.md` §§15.4–15.5 for the bounds and `MANUAL.md` for interpreting the statuses.
  A certificate concerns the specified objective. Neither uniqueness nor a low count error follows.
- **Linked transcripts.** Weak links can connect many otherwise small groups. Both
  experimental Newton modes can solve for a joint direction across blocks when each
  class is narrow and the graph is sparse. They bound the work of elimination and
  fall back to block steps when new connections make it expensive. The full locus
  still shares one gDNA rate. Each proposal faces the same likelihood check.
- **Assigned mass.** Sum each fractional count column and both posterior statistics
  with a separate rounding correction for each local transcript. Sum the RNA, gDNA
  and intergenic assignments separately. Combine the gDNA and intergenic totals in
  locus order after the workers finish. The extra storage scales with the number
  of local transcripts. Sampled counts still use integer increments.
- **A locus is solved the same at every thread count and lane width.** A locus holding a thread's fair share of the
  work runs its E-step, its weights, its assignment's posteriors and its repair's layering on every thread, and the
  E-step's lane kernel computes two columns at once, or four where the processor has AVX2. No sum changes order: a
  class's column sums go to its own slot and each component adds its slots in class order; posteriors computed in
  parallel are read in unit order; a layer is a distance; each lane runs the scalar code's operations with no fused
  multiply-add. On a fixed build the tested thread counts and lane widths give identical results
  (`tests/test_em_thread_count.py`, `tests/test_em_lanes.py`).
- **Stop diagnostics.** `summary.json` counts loci that reached the iteration limit without
  meeting the stop criterion. With `--emit-locus-stats`, a SQUAREM `tolerance` stop requires both
  `squarem_final_delta` and `squarem_incoming_residual` below the configured threshold. The incoming
  residual is `||z − y||₁` on rejection. A further plain update measures `em_fixed_point_residual`
  at the returned state without advancing it. `squarem_stop_reason` is `iteration_limit` on budget
  exhaustion and `not_run` when a Newton fit supplied the estimate. Check `map_stop_reason`
  for certification or a fallback to MAP-EM. The summary counters work without profiling.

> **Whole counts are the default (`assignment_mode = "sample"`), fractional an option; there is no argmax mode and no
> cutoff on one fragment's posterior.** `sample` rounds each component's fractional count within its locus by largest
> remainder, draws each fragment from its posterior re-weighted by count still owed over mass still to come, and
> repairs a stranded fragment by moving a chain of fragments onto the counts, or onto counts within one of every
> fractional count where those are unreachable (`em_assign.h`'s `assign_posteriors`; `EQUATIONS.md`, whole counts).

It is feasible, not optimal, and is kept over the exact optimum per read because that optimum gives up calibration:
each component gets a representative sample of the fragments it could have produced. A molecule belongs to one
component, so a whole count shows read by read in the annotated BAM, and whether a transcript is real shows in its
total. The counts are the rounded fractional counts whatever the seed (`EMConfig.seed`, fixed).

---

## 10. Outputs

`rigel quant` writes `quant.feather` (annotated transcripts), `gene_quant.feather`, `nascent_quant.feather` (synthetic
spans), `loci.feather`, `fragment_lengths.feather`, `calibration_track.feather`, `calibration_track.bedgraph`,
`summary.json`, `config.yaml`, and optionally `locus_stats.feather`; `--tsv` mirrors `quant`, `gene_quant`,
`nascent_quant`, `loci`, and `fragment_lengths`.

- **RNA is reported as annotated or nascent**, never as a solver population: annotated is every reference transcript,
  single-exon included (it does not splice, so its nascent and mature sequence are one); nascent is the gene-neutral
  synthetic spans. A transcript names its span (`nascent_id`); `tpm` is over annotated transcripts, `tpm_total_rna`
  over transcripts and spans. TPM's length is the observable fl-marginal `effective_length`, floored at 1 bp; the EM's
  yield is `em_effective_length`.
- `summary.json`'s pools `count_annotated`, `count_nascent` and `count_gdna` sum to one in fraction, `count_gdna` being
  the EM's genic gDNA (`count_gdna_em`) plus intergenic gDNA; it records the read-pair outcomes, the observable genome,
  `fragment_stats.mismatch_rate`, κ pooled and genuine, the length decision, and the bulk and saturation.
- **The annotated BAM** (`--annotated-bam`) re-judges every pair with the scan's code and stamps each record
  (`annotate.py` is the schema): the winner (ZT, ZG, ZR, ZI, ZJ), the outcome bitfield (ZF), the posterior (ZW), the
  ambiguity class or a withheld pair's reason (ZC), the winning placement (ZH), the candidates (ZN), the record's own
  splice type (ZS) and the locus (ZL). The first pass computes a `template_digest` over template coordinates, flags,
  NM tags and aligned base counts (`bam_record.cpp`), and pass 2 refuses an input BAM mutated between passes.
- **Run and index locking** (`_locking.py`, `outputs.py`, `index.py`). Builders and writers take exclusive
  locks. Index loads, exports and reports take shared locks. A persistent, empty, singly linked regular file
  (`.rigel.lock`) supports mounts where directory locks are host-local. Open with `O_NOFOLLOW | O_NONBLOCK`,
  take `flock` with `LOCK_NB` and recheck the directory entry against the descriptor. A process keeps one
  descriptor per device and inode, counts readers and rejects conflicts locally. This also preserves a
  process-scoped server lock when one of several readers leaves. A forked child drops inherited descriptors.
  Cross-host exclusion requires a filesystem that propagates locks. A read-only legacy directory without
  a lock file is safe only if it stays immutable.
- **Output integrity** (`outputs.py`, `cli.py`, `report/build.py`). For a new output path,
  `quant_command` waits until the index has loaded to create and lock it, refusing a path that has appeared in
  the meantime. For an existing directory, it runs read-only `preflight_run` (leaving refused
  legacy `0.8.2` or handwritten directories untouched without creating `.rigel.lock`), acquires `exclusive_lock`, and
  re-verifies `preflight_run` **before `TranscriptIndex.load`**, holding the exclusive lock through publication and
  optional annotation so legacy directories, lock contention, or unreadable/colleague-owned recovery journals exit
  immediately (`rc = 1`, no traceback). Shared readers (`report`, `export`) open an existing `.rigel.lock` read-only
  and succeed cleanly on read-only run directories (with or without `.rigel.lock`, via external `-o`) while still
  refusing symlink/invalid locks and active writers. Under the exclusive lock, `begin_run` inspects every managed entry
  with `lstat` before unlinking anything, refuses symlinks, directories and special files, requires a matching
  `config_sha256` from a schema-12 `summary.json` before retiring an existing generated `config.yaml` and persists
  the verified digest before retiring the marker. Where available, a directory sync separates marker
  retirement from product removal. It records each new digest from the temporary YAML before
  publication. Only if the marker is absent may the journal verify the generated file. A missing digest or a
  changed file stops retirement. The run also persists restrictive POSIX permission ceilings
  through failed runs in a reserved, atomically published `0600` recovery journal (`.rigel-pending-modes.json`,
  validated strictly and merged only toward narrower access until retired after `summary.json` commits), carries
  `retired_modes` in `summary.json`, and updates `annotated_bam_published` in `summary.json` only after a verified
  annotated BAM is atomically published.
- While a `quant` callback writes a temporary sibling, the exclusive writer takes a second hard link
  to that inode where supported. Its name binds the resolved run directory, lock inode, destination,
  random temporary name, file inode and owner. A retry checks the pair under the same lock and only
  for managed products or the currently requested annotated BAM. It checks both entries with `lstat`,
  requires exactly two links to the same regular file owned by this user and protects current input paths.
  The writer syncs the finished file and its permissions, drops the second link, publishes with a
  rename and syncs the parent directory where supported. A crash before linking or after unlinking can
  leave an unverified temporary file. A retry leaves those files alone, including legacy files. This
  mechanism assumes cooperating writers and stable inode numbers across clients.
