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

0.9.0 changes the scanner, the numerical treatment of calibration, the capture reader and the locus solver. See
`pyproject.toml` for the build version. Validation determines supported uses. Report known failures beside gains
(issue #1). Every open `release-blocker` issue is fixed before a release tag, and remaining limits ship stated in
`MANUAL.md` (`ROADMAP.md`, Next).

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
(`native/scan/`, `native/calibration/`), `_resolve_impl` (`native/resolve/`), `_scoring_impl`, `_em_impl` (`em_solver.cpp`
with `em_*.h` and `connected_components.h`) and `_solve_impl` (`solve_kernel.cpp` with `cut_shares.cpp`,
`solve_bindings.h`, `psi_kernel.h`, `tilt_cache.h`, `log_gamma.h`, `transfer_kernel.h`, `transfer_rows.h`,
`transfer_store.h`, and the capture reader's `capture_places.cpp` and `capture_places.h`). Each carries a `testing`
submodule (`native/testing/`), its seams bound for the tests. The resolver's overlap index is the vendored `cgranges`,
compiled into `_resolve_impl` and `_bam_impl`.

**Where a number lives.** `config` holds what a run may set (`PipelineConfig`; `IndexConfig` for `rigel index`) and
what the code fixes (`CONSTANTS`, each field documented with why it has its value). Code reads a constant by name and
never restates one; an experiment varies one on a copy (`dataclasses.replace`). Outside `config` live only identifiers
and formats, named mathematical definitions, and values the kernels export (`native.transfer_rows.ARM_EPS`, and
to the gates `_solve_impl.testing`'s `JEFFREYS_REF`); `tests/test_constants.py` refuses any other bare module constant.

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
- **Each reading once** (`keep_readings_once`). Hits that read alike (each mate's unspliced readings share one, at least
  one hit written spliced, neither proven) are one hit: the aligner's own reading over one Rigel read unspliced, then
  fewer mismatches, fewer clipped bases, a primary. For a hit rescued from the missing spanning transcript case, an
  existing full contiguous alignment covers a mate with a 5′ soft clip if restoring the clip gives the exact full interval
  and both paths are match-only after removing skips. Each mate must agree. A hit that already had a supporting transcript
  keeps the original duplicate rule. A proven splice keeps out its twin, the same reads with a mate stopped short of
  junctions it crosses: when the twin's other mate crosses every one of them and every transcript pairing the twin pairs
  the splice too; otherwise when the twin is no molecule as written and the pair rule, read without any microhomology,
  pairs it only through transcripts that pair the splice: those holding every junction the splice crosses, on the strand
  its records name. A twin that is one molecule as written (two mates meeting across a tandem intron included), or that
  another transcript pairs, is a reading of its own and stays for the EM to weigh; so do two proven splices of different
  junctions. The exactness claimed is the pair rule's own: no transcript that rule pairs, other than the splice's own,
  loses the read (`tests/test_junction_microhomology.py`).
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
- **Numbers and strands.** Counts accumulate as integers.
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
> record (`second_pass._combine_joint`; `EQUATIONS.md`, the second pass's score).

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
substrate → chain, geometry, statics → strand model (κ; binomial) → the locks' departure
  → the intergenic background's law → the introns' departure prior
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
| 5 · density and prior | `landscape` `capture_efficiency` `intron_departure` `lock_departure` `other_strand` `rna_presence` | how dense a component is, and the priors |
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
every divisor below it — contained placements at a region, crossing placements at a boundary, each on its component's own
law — and the published gDNA lengths are projected off it. Precision is per component, never one scalar. A known bias: an
unspliced crossing's RNA half takes an unbounded reach, over-calling gDNA before a polyA site. A TOTAL abundance is a
pre-solve instrument only. The annotation sorts the slots: G1 admits no RNA and is locked, never solved, at the gDNA share
its own strands leave it; G2 admits one strand and is resolved by it; G3 admits both (AMBIG). Nothing more is known of a
slot before a sweep solves it.

- **κ, the RNA sense fraction, is the genuine junctions' rate.** A stranded library's annotated junction is genuine RNA
  (at the library's minority-strand rate), a splice artifact (misaligned gDNA, ½) or reversed; when junctions exceed depth
  1 the three-class likelihood over the per-junction strand table is maximised jointly and oriented by fitted junction
  support (`m₂ > m₀`), and κ is the `Beta(1, 1)` posterior mean over the reads its maximum credits to RNA
  (`junction_fit.fit_junction_strand`, `strand_balance`). Every κ consumer reads this one count. In a weakly stranded
  library, and where every junction holds one read, the classes are not told apart. κ is then the rate of all junctions
  together (EQUATIONS §5.4). A slight lean is so not taken for a few strong junctions among artifacts, at the price that a
  deep reversed junction is no longer set aside there.
- **The solve's strand term has no overdispersion**: it is binomial for gDNA and RNA alike (`calibrate._sweep_inputs`).
  One set too high mutes the channel. What that costs where RNA's strand rate does scatter is stated below.
- **The junctions show how far RNA's own strand rate scatters from place to place** (`junction_fit`, EQUATIONS §6b), and
  the capture reader alone reads it (§7.2): in the error of every gDNA count the strands give, and in what an exon's
  strands say for its capture. Real libraries prove the need. In 81 million pairs of K562 total RNA, exons whose own rate
  lies a little above κ held gDNA that was RNA, and the uncaptured library passed for captured. And a loud exon whose own
  rate lies a little below κ seems to hold no gDNA at all, which passes for proof that it is not captured. The scatter is
  learned from each library's own junctions, and is 0 where they do not prove it. In a weakly stranded library, where
  splice artifacts and reversed junctions are not told apart, it is that of all junctions together. The split itself still
  takes one rate for all places, and that has a price. With a wrong-strand share of 0.2 %, drawn anew every kilobase at
  K562's own standard deviation, a simulated library of 10 million fragments at 5 % gDNA pays 119 fragments of gene error
  and 3,749 of transcript error (0.8.3: 2,640 and 62,029). Under capture it pays 11,273 and 49,842 (0.8.3: 20,674 and
  647,176). With a share of 1 % and a standard deviation of 1.4 % the captured library pays 43,158 and 189,586 (0.8.3:
  80,988 and 1,618,480), and 163,631 and 1,038,373 where one rate for all places is taken when an exon's strands are
  asked.
- **The strand channel is live iff the junction fit clears both Occam and symmetry gates**
  (`junction_fit.fit_junction_strand`, `strand_balance.strand_is_live`): the mixture must beat `Binom(n, ½)` by its Occam
  penalty, beat the symmetric mixture (`w₀ = w₂`) with positive genuine-vs-reversed Bayes factor when `m_tot > 1`, and
  satisfy `strand_is_live` (`ln BF = N·ln 2 + ln B(κ̂(N + 2), (1 − κ̂)(N + 2)) > 0`) on both the RNA-credited and total
  spliced reads. A dead channel is `½` for every reader: calibration (`channel_kappa`), and the drain and the EM's scorer
  (`StrandModel.genuine_n_same`). Until 0.9.0 the last two took the lean of the few spliced reads as they stood, and one
  read made a perfectly stranded library of it. The fit stays available for diagnostics.
  With no spliced reads the protocol is unstranded. The gDNA strand probability is always ½.
- **An object that admits one RNA strand is asked for gDNA or that strand's RNA, and nothing else** (§0's population
  set). RNA of the other strand on an annotated exon or intron, antisense or unannotated, is then booked as gDNA and
  stated as sure: 333 fragments on the other strand and none on its own read 99.9 % gDNA. gDNA falls evenly on the two
  strands, so the strands refute it. In 81 million pairs of K562 total RNA they refute it in 2,223 introns, which hold
  14.5 million fragments, 8.1 million of them more than gDNA could put there. All are booked as gDNA, as in 0.8.3. Six of
  those introns lie on the 45S ribosomal repeats and hold 14.3 million, and rRNA gene models in the index take those out
  (`MANUAL.md`). The 403 exons hold 16,888. Letting the strands overrule the annotation there, as they may at a lock,
  would change §0's population set. It was tried on 2026-12-24 and refused. In that library it moves 1.0 million
  fragments from gDNA to nascent RNA, which is no nearer the truth where the RNA has no gene. Beside loud RNA without a
  gene it raises the other genes' error (12,357 to 19,013 fragments on a tiled captured panel), and where the RNA is
  kept from the genes the booked gDNA stays as it was. The remedy is the missing gene.
- **A locked object reads its strands** (`lock_departure`, EQUATIONS §7.3). A G1 object was booked as gDNA whole,
  whatever its strands said. gDNA lands on either strand evenly, so what one strand of a locked object holds beyond the
  other is not gDNA: a read placed at the wrong copy of a duplicated sequence, hanging over an annotated end (issue
  #18), or a transcript the annotation ends too soon (issue #12). The fit is the introns' departure prior's two groups
  with the lock as the null, and ε̂ the library's own rate of departed locks, with no prior and no setting. **A locked
  object is gDNA until its own strands say otherwise** (the owner, 2026-11-21): the lock keeps the posterior over its
  prior, so a single fragment or a balanced few are all gDNA at any ε̂, and the library's rate tempers a lock its strands
  move and never moves one by itself. The object's gDNA share is its booking, so its training of the landscape (a
  one-sided lock is wider than the location floor and trains nothing), and the background's law reads it. **The sweep
  reads only the part that is still a lock** (the owner, 2026-11-21): a lock tells the exon beside it the least gDNA it
  holds, read from a structurally pure count (issue #41), and what a departed lock's strands share is an estimate, as a
  single-strand slot's gDNA is, and tells no neighbour. Against handing the sweep the share, it is even at 5 % gDNA and
  above and better with none. The kernel is unchanged. A dead strand channel, and a library whose every lock is balanced,
  are the lock bit for bit: every row on the simulator's own alignments, and every unstranded row. It cannot help an
  unstranded library, whose transcribed fragments are balanced too (issue #1). The strands overrule the annotation in one
  other place, and there change nothing that is booked: who may speak for the library's capture (§7.2, statement 7).

### 5.4 ψ, the per-slot solve

ψ (`simplex_logodds`; natively `psi_kernel.h`'s `solve_slot`) is the posterior over a slot's composition on the
2-simplex, in λ, the gDNA-vs-RNA log-odds, and θ = arcsin τ, the RNA tilt: the strand term, the gDNA arm (the symmetric
Jeffreys reference, plus on the refits the landscape at the density each cell implies), the RNA arm (the reference
alone) and the delivered message rows. It never reads the spliced mass.

- **The strand term is the binomial of the slot's two strand counts**, at each cell's own split (EQUATIONS §5.1;
  measured, 2026-12-12).
- **ψ's one reference location is the intron abundance model, at introns.** An intron's unspliced count `C` is read
  against the gDNA law of this library's own intergenic regions (`gdna_density.background_law`, fitted once per
  calibration): the row `log((1 − ε)·NegBinom(C; ρE/f_g, size) + ε/(C + 1))` joins the intron's ψ, counts as evidence of
  its own (§7.1), and under the transfer policy is the intron's own claim (§6b). Where the strand channel is silent the
  row is the intron's whole composition evidence, which is its purpose: an intergenic region admits no RNA, so its density
  is gDNA's, measured. ε (`CalibrationConfig.intron_departure_prior`, a run setting) is the prior that an intron is not at
  the background (a probe's reach, a copy-number change, a mappability gap). It leaves the row's peak alone and caps its
  tail, so an intron's own decisive strand evidence outweighs a background it contradicts. **The law learns how much of
  its pool RNA reached.** Its rate, its spread and the share of regions with RNA are fitted together, and the rate is then
  read from the regions' shortfalls, which RNA raises less (EQUATIONS §7.1). 0.8.3 held the share at ε, so in a library
  with little gDNA whose intergenic space is widely transcribed the RNA set the rate: of the 1,724,878 intergenic
  fragments of the K562 library of 81 million pairs it took 209,318 for gDNA, and this law takes 19,046. **A stranded
  library measures its introns' own ε** (`intron_departure`, EQUATIONS §7.2). Its single-strand introns' strands say how
  often the background misreads an intron, and the introns' rows read at that rate, the run setting the prior's centre.
  The strands catch every misreading. One is a departure of the intron's gDNA, such as a probe's reach. The other is a
  sparse intron: where the background expects less than one fragment, the row reads a second and a third as RNA. On the
  VCaP mix, whose exome-captured DNA leaves most introns under one fragment's expectation, ε̂ is 0.988, and the rows step
  aside for the strands. On the ladder's stranded capture-OFF rows ε̂ is 2–4·10⁻⁴. **An unstranded library keeps the
  setting**, so nothing catches its sparse introns' gDNA being read as RNA: at an expectation of 0.2, a pure-gDNA intron
  reads 51 % gDNA from one fragment and 17 % from three (50 % with no row). A deep intron's peak can be narrower than a
  cell of the λ lattice, so its own solve lays a node there (EQUATIONS §9g). No other slot carries a location term, and
  none returns as a flag or constant.
- **The shared λ lattice** uses `CalibrationConfig.sweep_logodds_step` over `[−L, L]`, `L` the larger of
  `sweep_logodds_window` and the landscape's derived demand (`DensityLandscape.required_logodds_window`); the step is
  fixed, so a wider bracket never coarsens it. **The θ integral adapts to the integrand**: strand-only rows integrate
  on a peak-following window (`compute_tilt_window`: within `T = −log ε₆₄` nats of the maximum, `⌈2T/π⌉ + 1 = 24`
  trapezoid nodes), while rows with a delivered RNA level profile integrate in half-domain coordinates `x = √(1 ± τ)`
  with an exact-knot two-pointer merge and adaptive 3/7-point Gauss–Kronrod quadrature
  (`EQUATIONS.md` §9e). The strand-only window uses bracketed Newton steps followed by bisection
  when needed. The delivered integral reports unresolved rows at its numerical limits.
- **Concentrated posteriors.** The lattice is where a posterior's mesh starts. Every cell beside a node that would be
  misread by more than `1/K` of the mass is halved, wherever it lies, and the no-RNA odds are taken against the mesh's
  integral (`EQUATIONS.md` §9g). The incoming messages stay on the lattice.
- **The tilt atom**: an AMBIG slot's tilt is {pure +, pure −, mixed} at equal reference weight, two columns at τ = ±1
  beside the continuum (`slot_cube`). A held RNA level on a strand counts against the other strand's atom as far as its
  own profile goes, and rules nothing out (EQUATIONS §9f, issue #42).
- **The no-RNA hypothesis** (`rna_presence`, EQUATIONS §9g). The reference is a prior on how much of an object is RNA, and
  a prior with a density cannot say "none": an object that holds gDNA alone was booked short of whole at any depth, and
  the EM received the shortfall as RNA. So ψ asks first whether the object holds RNA at all. An object of an annotation
  class holds RNA with probability ε, learned per library per class by marginal likelihood with one pseudo-slot on each
  side; otherwise every unspliced fragment it holds is gDNA, one more cell of the lattice at `f_g = 1` (the atom). **A
  spliced molecule certifies RNA**: the boundary it crossed and both regions that joins, the region a junction's body lies
  in, and on the molecule's own strand the whole exonic block of a certified exon. One strand's molecule says nothing of
  an exon that only the other strand has. A certified object has no atom and does not train ε. This is "gDNA until proven
  otherwise" with a spliced molecule as the proof and the library's own odds of "otherwise" everywhere else; RNA that only
  a class proves in aggregate stays gDNA (the owner, 2026-11-29). The hypothesis predicts an even strand split at every κ,
  so it has no strand gate: an unstranded library reads it through the density terms alone. The sweep under the last
  fitted landscape measures each eligible slot's log Bayes factor at even odds. All eligible slots train the class share,
  including those with decisive strand evidence. One further sweep applies the fitted odds. Both sweeps use the same
  messages and landscape. The point mass participates only in the final slot solve. The median reaches exactly 100% gDNA
  when the point has more than half the posterior mass. Under capture, weak nascent signal at intron–exon boundaries can
  consequently be assigned to gDNA. *That a certified exon certifies its block is an inference*: between a fifth and three
  fifths of the slots that only the block certifies hold no unspliced RNA. Certifying only where a molecule lay was
  measured and refused. On the ladder's STAR alignments it takes 26,436 fragments of gDNA error off the stranded captured
  libraries and 22,528 off the unstranded uncaptured ones. It adds 19,167 to the latter on the simulator's alignments, and
  gene error on them rises by 5,486 and 5,057. A share of their own for those exons, learned, does the same. Unstranded
  captured libraries would gain most: gDNA error 1,004,498 → 504,883, gene error 756,866 → 678,483.
- **The read-out** (`compose`): `f_g` the median of the mixture, with its continuous part interpolated on λ
  (`TRAPS: interpolate-on-the-axis-where-the-lattice-is-uniform`), and the RNA split
  `(1 − f_g)·w_+`, `(1 − f_g)·(1 − w_+)`, so the composition closes identically. The median, because it is closer to
  truth at both vertices, where most error lives. How surely it is known is published twice (`EQUATIONS.md` §9g). The
  width of the posterior's central 95 % decides what trains the landscape. Its middle half tells the capture reader what a
  count can teach: a small chance of no gDNA does not make a known count unknown. A slot with no counts publishes
  `(0, 0, 0)`.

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
- **One native call, one path.** `native.solve_blocks` runs each block end to end on its own thread and arena and reduces
  nothing across blocks but integer counts, so the answer is bit-identical at every thread count and block size
  (`sweep_block_slots` and `n_threads` are resources). The gates read the one implementation through bindings
  (`_solve_impl.testing`'s `transfer_prepare`, `transfer_pass`, `transfer_solve`;
  `tests/calibration/_transfer_harness.py`).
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

**The composition rules** are a kind and its parameters at `(destination, side)` — FORWARD, TRANSPORT, SPLICE-OUT
(`transfer_rows.h`) — at most one per face, optional rows beside a presence mask read first:

- **intron ⇄ its boundary: FORWARD.** An intron's claim is its strand profile and its abundance row (§5.4), which add
  as independent witnesses. One unspliced population, so the density odds are shared and the count log-odds
  shift by `log(Eg_i/Eg_b) − log(Er_i/Er_b)`. It goes into the intron only under a shared single strand
  (`boundary_shares_strand`) and a live strand channel.
- **boundary → exon at a licensed face: TRANSPORT, the splice-in map** (`splice_faces`, `face_map_lambda`,
  `transport_row`; licensed is no terminus and one strand set, `face_is_licensed`). The certified flux scales the map and
  caps nothing (EQUATIONS §3.6), the row widens by `trigamma(n_u + ½) + trigamma(n_s + ½)`, and two faces sum as
  independent witnesses. Registered by geometry, never gated on the strand channel, so it survives where that channel is
  dead.
- **exon → boundary: SPLICE-OUT, the map read backwards** (`splice_out_row`): the mature share is removed and the
  enrichment cancels. The exon sends only its own strand row where its channel is live, so an unstranded exon says
  nothing; the width is the marginal over the measured ratio's log, at `trigamma(n_s + ½) + trigamma(n_u + ½)`.
- **A terminus** (`terminus_rules`, `outside_flank`): the outside flank is read off the flag (TSS+ / TES− bodies extend
  right, so the outside is the left flank) and licensed by the splice-out law with the spliced crossing's RNA rate. No
  composition crosses to the inside region, which hears the gDNA lane.
- **The alternative splice site** (`junction_flanks`): each flank takes the splice-in and splice-out maps at its own
  certified rate. The two flanks are two witnesses of one quantity, and nothing is shifted or pooled between them. At an
  sj+terminus boundary the terminus decides the side and the flux sits on the junction's exon side
  (`junction_exon_side`); a flux is never a crossing.

**What a composition message costs** (`Premise`, `EQUATIONS.md` §3.5h). Each of these rules supposes that one composition
holds on both sides of the face, and where capture steps between them it does not. The recipient reads the message under
a law of how far apart the two sides may lie: at even odds nowhere, otherwise by any distance, every octave alike. So a
message keeps its peak and rules nothing out. Strong evidence at the recipient outweighs a message it contradicts, and
one stray read does not. The law applies in full wherever the recipient can contradict a message at all: its strand
channel is live, it admits one strand and it holds a read, however little that read says. Elsewhere the message is taken
as sent. So a library that crosses from a dead strand channel to a live one moves by a step: priced everywhere, the
unstranded uncaptured simulated libraries book 43 to 5,494 fewer gDNA fragments, 7,235 on STAR's alignments, at gene
errors within 401. The law replaced a width fitted to each pair, which a single read could make so wide that it voided
the strongest message: with one probe a gene, that booked 673,105 gDNA fragments on an unstranded library's captured
exons that hold 26,734, and the law books 24,433. Pricing the message where the recipient has no claim was refused: it
left an unstranded library's exons without the one message that tells them their gDNA.

A blur preserves relative likelihood in its tails: small sums use a local log-sum-exp, no floor flattens distinct
tails, and an exactly-zero window stays zero.

**The gDNA level lane: gDNA is always conveyed, as a lower bound** (`gdna_lane`). A level is a profile over `u =
log(ρ/ρ_ref)`, `ρ_ref` the library's structurally pure gDNA density, so it needs no map and crosses a node with no total.
It is open at every face that touches no intergenic region, and crosses wherever the face's composition rule had nothing
to give, so a stop by omission is impossible. At a gene's outer edge, where no RNA crosses, the boundary's count is gDNA
and its level is that count's own. An empty node forwards a level; a full node emits the INTERSECTION of its own lower
side and the held level (never the product, which ratchets); the recipient prices the step (`step_price`) and takes the
level as a lower bound only — darkness under capture is not absence. A held composition is never re-issued as a level. A
two-sided bound needs a witness that the library's gDNA is enriched, which no message has (issue #43).

It is the one way a gDNA density travels. Until 0.9.0 two composition rules carried one as well, at a gene's edge and
into the region inside a terminus, and the lane stayed shut behind them and behind every composition rule whose sender
had nothing to say, so an object could sit beside measured gDNA and hear of none. Folding the three into the lane moves
the libraries in scope little (over 17, 3,817 fewer gDNA fragments booked as RNA and 5,085 more RNA as gDNA) and takes
204,230 fragments of calibration error off the four unstranded captured ones, of 2,278,763.

Where a composition crosses, a level its sender heard from further away stops, although the composition does not hold it.
Passing it on was measured and refused: over 20 libraries in scope 19,034 fewer gDNA fragments are booked as RNA and
23,566 more RNA fragments as gDNA, and the total error is worse on 15.

**The RNA level lanes** (`rna_lane`). A both-stranded slot's split pins only a line in `(f_g, f_+)`; since
`½ f_g + κ f_+ + (1 − κ) f_− = p_+`, a lower bound on one strand's RNA is an upper bound on the gDNA share, so the three
lower bounds and the node's counts bracket it from both sides.

- One lane per strand (`LevelsView`), one shared RNA origin. Strand `s` crosses a face iff the boundary carries none of
  `s`'s bits and both nodes admit `s`; across `s`'s junction it enters `s`'s intron, not its exon; a terminus of `s`
  stops it.
- **An RNA level crosses as a lower bound alone, as a gDNA one does.** Capture only raises a density, and by a factor no
  neighbour knows, so a level read where no probe reached says the least a probed object holds, never the most. Until
  0.9.0 an intron and its own boundary exchanged the level whole. An exon probed inside another gene's intron then had its
  RNA held down to that intron's unprobed level, and the rest was booked as gDNA, near certain: with one probe a gene and
  no gDNA, two such exons held 1,615 of the 1,793 fragments its regions booked as gDNA. Now they book 133
  (`tests/calibration/test_transfer_rna_lanes.py`). It costs in two places. In calibration 22,808 more gDNA fragments are
  booked as RNA over 17 libraries in scope, on every one of them, and 20,264 fewer RNA fragments as gDNA: an object open
  to both strands lost the only message that could hold one strand's RNA down. Letting both tilt atoms stand and
  certifying each strand's exons apart (§5.4) take 15,717 off the first number. And unstranded captured libraries, whose
  introns lose their one upper bound on an exon's RNA, gain gene error: summed over the ladder's four, 9,736 fragments on
  the simulator's alignments and 28,329 on STAR's. Sending the strand's ratio of RNA to gDNA instead, which capture leaves
  alone, was refused: it mends the same exons, needs a second kind of message, and moves gene and transcript error by no
  more than chance.
- A level that rests on a coin-flip excess of counts is not sent (`own_level_crosses`, EQUATIONS §12).
- Every step pays the pair's price, both column counts' counting plus their disagreement on `count − other`, where gDNA
  cancels. Sources: a single-strand node's own claim (`level_of_profile`) and the certified flux at an exon's
  junctions, lower-sided and one step (`flux_level`), priced on the exon's column count over the protocol's share of
  the opportunity (`read_column`).
- Delivered as one row over ψ's cube at AMBIG nodes (`simplex_logodds.CubeRows`), and as a ceiling at single-strand
  nodes (`row_of_level`) only from a face that sent no composition. The tilt has no lane, and no RNA level is read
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

- **Regions train; boundaries do not**: a boundary's two-flank mixture fills the valley between the modes. Regions open to
  both strands train as the others do. Leaving them out, as 0.8.3 did, moves no stratum in scope beyond noise. A live
  region with no unspliced mass is a zero-count ANCHOR and trains regardless: the strongest depletion evidence there is.
- **A node that heard only of levels does not train**: `RegionBelief.has_composition` (evidence of its own, structural
  certainty, or a composition row received, a limit or not) selects. Levels, ceilings and cube rows are bounds. An
  intron's abundance row is evidence of its own: its count against the measured background, two-sided wherever the
  background holds.
- **The location floor**: a slot trains only where its `log f_g` is known to within 1 nat, by the middle half of its
  posterior (`CONSTANTS.landscape.located_var`, the one-fragment wall through `Var(log c) = 1/c`). What it then counts for
  is a continuous weight, by the width of the posterior's central 95 % (`landscape._reliability`), so a region that may
  hold no gDNA after all trains, and for little. The variance as a moment, which 0.8.3 used for both, left out the
  captured exons of libraries without strands: a chance of 2 % that such an exon is uncaptured, 7 nats lower, already
  makes it 1. On six captured libraries without strands at 1 % gDNA it costs up to 539,413 fragments of gene error
  (`EQUATIONS.md` §9g). *What the weight costs.* It keeps nearly unstranded libraries of RNA alone from being booked gDNA
  they do not hold, up to 169,944 fragments without it, and in captured libraries at 0.1 to 1 % gDNA it makes the captured
  exons teach less: over sixteen of them 251,769 more fragments of transcript error, and 11,312 of gene error.
- **The grid spans every slot the prior is read at** (`fit_landscape(domain=…)`), so the training cut never moves
  the axis; a location-free kernel is placed by the previous refit's landscape (`landscape.estep_kernels`), a counted
  one keeps its own location.

A provisional allocation is not an observed origin: no first landscape trains on intronic observations as known gDNA.
Weak-strand nascent RNA booked as gDNA can become the bulk (issue #24); the
prior's double entry into ψ is issue #21.

### 7.2 The capture efficiencies

**Capture belongs to probes, not to genes or exons** (the owner, 2026-12-22). A probe set may tile a small gene, put one
probe on a gene of a hundred exons, probe some of a gene's exons and not the others, or reach into introns and across
junctions. Rigel does not see where the probes are. What holds for every design is that a probe captures fragments, and a
fragment has a length: a probe is felt by every fragment that can hold it, and by no other. So capture is read for each
region and boundary, from the gDNA within a fragment of it. No gene is taken to be captured as a whole: how often two of
its exons are captured alike is learned from each library (statement 6). Nor is it ever decided once for a library which
objects are captured. How far all the readings are believed is one number, the library weight
(statement 8). Capture is a spectrum, and no enrichment is the limit where every efficiency is 1.

**Capture inference is probe-free** (owner reaffirmed 2026-11-11): Rigel learns enrichment from the reads and
annotation; it must not depend on a bait-sequence file, probe coordinates or panel-design metadata. Probe designs
used to construct validation truth do not become inputs to the production estimator.

gDNA is one physical template before capture, so an object's gDNA density after capture, over the density of the
uncaptured background, is its capture efficiency. The reader (`capture_efficiency.fit_capture_reading`) runs once after
calibration's final sweep, on its counts and never back into them. It is eight statements (`EQUATIONS.md` §11, §11b):

1. **The background is the solve's own**: the gDNA law of the intergenic regions, with its scatter. It is not fitted a
   second time among the exons. Every reference sequence is read against its own intergenic regions
   (`gdna_density.reference_rates`). A cell holds thousands of mitochondrial genomes, so against the nuclear background
   their genes pass for captured, and in a total RNA library they can hold a quarter of the exon RNA. An uncaptured K562
   library read that way claimed 16× capture at a weight of 0.48.
2. **An object is read with what its fragments can reach.** Its surroundings are the objects whose fragments can hold the
   same exon base as its own, each counted by how much of that base the two share, under the library's own gDNA length
   law. A 40-base exon is read with what lies within a fragment of it. How high it is captured is never read from an exon
   two fragments away, in the same gene or not.
3. **How far the surroundings are believed is learned.** Six numbers are fitted to each library by maximum likelihood over
   its own objects: the level of capture, how far it varies between places, how much of that an object has in common with
   its surroundings, how often an object is captured as its surroundings are, the share of places that are captured, and
   how many exon bases a fragment needs for full capture. None is set by hand. Where a
   design captures single exons, objects are read on their own counts. Where it tiles, small exons are read from what lies
   beside them. Of an object captured by itself, as an exon that a probe covers in part may be, only the library's mean
   level is taken as known. An object whose fragments can hold no exon base, such as an intron away from its exons, is
   always read so, teaches the fit nothing, and is taken to be captured with the chance
   `calibration.intron_departure_prior`, 0.01, however many exons the panel probes.
4. **It learns from what is sure.** A count teaches the fit as much as the solve knows it and no more, by the solve's own
   error (§5, the read-out) and by what the junctions show of RNA's strand scatter (§5.3), so there is no second opinion
   beside the solve on what is measured. How high an object is captured, and whether as its surroundings are or by itself,
   is read the same way. Only whether it is captured at all is asked of the count calibration books on it, because the EM
   holds it to that count.
5. **The reading is the posterior median**, so an object more likely uncaptured than not reads exactly 1.
6. **Whether an exon is captured is decided with the exons beside it** (put to the owner on 2026-12-24). A loud exon hides
   its gDNA. The solve holds most exons to be uncaptured, so under much RNA it books next to no gDNA whatever lies there,
   and that count is its prior and not evidence. On small tiled panels loud captured exons read 1 beside quiet exons of
   the same gene that read hundreds, and the EM moved their RNA to other isoforms and genes. So an exon says for itself
   what its booked count says or, where they say more for capture, what its strands do. The rest is said along the RNA, by
   its own edges and, across every splice that RNA is seen to cross, by the edge at the splice's other end.
   - What a fragment reaches is captured alike. An exon and its edge are one as far as a fragment inside the exon shares
     bases with one that crosses the edge: for sure where the exon is too short to hold a fragment, by half where it is
     twice a fragment's length, and by a twelfth where it is eight times a fragment's length.
   - Beyond that no design is assumed. How often an exon and an edge out of its fragments' reach are captured alike is
     learned from each library, and so, apart, is how often the two edges that a splice joins are. The second is 0.84
     where every exon is tiled, 0.30 with one probe a gene and 0.12 where whole exons are drawn at
     random, at 5 % gDNA. So a probe on one exon of a gene does not speak for the others.
   - A fragment is heard once, as in the fit. One that crosses several edges speaks at each by the share that is that
     edge's, so what an exon says does not turn on how many transcripts end inside it.
   - An exon whose own count shows its capture is read by that count. One that only the others show to be captured is read
     by the gDNA that its strands leave a captured place, not by the count the solve booked: at the library's level where
     they say nothing, near 1 where they show next to none.
   - It moves no count that calibration books, and neither the library's weight nor its level: an exon that only its
     neighbours show to be captured bears no witness for the others. What is read off the exons' readings moves with them:
     the junctions' cap (below), and RNA's captured fraction, by which the EM takes one length law or two (§8.3). Over 101
     simulated captured libraries that fraction came nearer the truth in 78 and went further from it in 2.
   - The strands are asked here beside the solve, as in statement 7. They are not asked how much gDNA an exon holds, only
     whether a small count speaks against capture or says nothing. The share of RNA that lies on the wrong strand differs
     from place to place, by as much as the junctions show (§5.3), so under much RNA the strands say little.
   - *What it does.* In 119 simulated libraries with panels of 5 to 50 tiled genes gene error falls from
     5,369,572 fragments to 3,503,238 (0.8.3: 5,187,267) and transcript error from 41,013,620 to 28,772,559
     (34,875,895). Over the 58 stranded captured libraries below it takes 96,512 fragments off the gene error and
     661,206 off the transcript error, and no uncaptured library moves beyond noise.
   - *What it cannot do.* In an unstranded library a loud exon says nothing at all. In two unstranded libraries of one
     captured panel a gene's loudest exon lies beside silent exons of a gene on the other strand, and is taken for
     uncaptured while the rest of its gene reads hundreds. The EM then gives more than half of its fragments to the other
     gene (gene error 190,815 → 562,122 and 287,855 → 905,059). Nor is an exon of many fragments' length always read as
     one: where its first edge shows capture, the exon beyond its last shows none and nothing between them says anything,
     the chance runs down along it. In one unstranded library with 50 captured genes the first 441 bases of such an exon
     read 42, and the 1,394 bases after them, with 80,431 fragments of RNA, read 1. Gene error is 167,857 fragments there,
     against 67,479 without a reading.
   - It is too sure of an exon that says nothing between captured ones, because it takes each neighbour for a witness of
     its own. Over 250 simulated captured libraries, of the exons and edges that do not speak for their own capture and
     are told so by the others with a chance of 0.98 or more, 66 % are captured, though that part holds 99.5 % of the RNA.
     So an exon without a probe between two that have one is often read as captured, above all in a thin library, where
     its strands have little to say against it (`EQUATIONS.md` §11b).
   - Where in a long exon the probe lies it cannot know. A loud exon probed at one end, or an untranslated tail that the
     panel leaves out, is read at the library's level all along where only its neighbours show the capture. Only a panel's
     own coordinates would tell. With the simulator's true capture in place of every reading, gene error over 66 such
     libraries of 0.3 to 5 % gDNA falls from 4,788,985 to 2,825,724 fragments and transcript error from 36,129,014 to
     20,729,844.
7. **RNA of a strand without a gene is not capture** (`other_strand`; put to the owner on 2026-12-24). The solve books as
   gDNA whatever lies against an object's one annotated strand (§5.3), RNA that nobody annotated among it, and a deep
   library of total RNA holds some on a tenth of its exon bases. Each looks like a captured exon with RNA to bear it out.
   gDNA lies on both strands and that RNA on one. So the reader asks every exon that looks captured whether its own strand
   shows the gDNA too, and fits how many of them do not. Each then speaks for the library's capture by the odds that what
   it shows is gDNA: in full from even odds up, and less in proportion below. What is taken off counts neither way,
   because such an exon may be captured or not.
   - After the locks (§5.3) this is the second place where the strands overrule the annotation, and it reaches the
     library's weight and level alone. What calibration books as gDNA stays so, and each place keeps its own
     reading, because the EM must find room there for what is booked there.
   - On K562 total RNA at 81 million pairs the weight falls from 0.10 to 0.02, and what is booked as gDNA beyond a run
     that reads no capture from 621,536 fragments to 66,192. At 2 million pairs it is 0. On simulated captured libraries
     without such RNA no weight moves by more than 0.007.
   - Four choices stand behind the odds, each an even one for want of knowledge: an object holds RNA of its own or none,
     the other strand's RNA lies beside gDNA or beside the object's own, a share between two of them is flat, and one exon
     of each kind is counted beside the library's own (`EQUATIONS.md` §11b). None is a setting.
8. **The library weight.** Capture that raised an object's gDNA raised its RNA alike, so a true reading is borne out by
   where the RNA lies. Every RNA fragment is judged on the object that it lies on: the exon that holds it whole, the
   boundary it crosses, or the better seen of the two boundaries it is spliced across. On an object read `c`, capture
   added `1 − 1/c` of its RNA, and that is seen with the chance `1 − e^−N` that the `N` gDNA fragments known on its bases,
   its own and its surroundings', show there at all. With `s` the share of all exon RNA so counted, every efficiency is
   raised to the odds `w = min(1, s / (1 − s))`.
   - It is 1 where the RNA that capture is seen to have added is at least the rest, with no gene counted for more than all
     the others together on either side (below). A claim that leaves most of the RNA elsewhere is tempered in proportion,
     whatever made it (issue #1), at the stated cost of a reduced weight on panels whose targets hold under half of the
     RNA. The half is a choice and the only one here. With no weight at all, the unstranded uncaptured library at 5 % gDNA
     pays 537,000 fragments of transcript error on STAR's alignments.
   - Only objects with exon RNA speak for it, so a single repeat intron cannot carry it (issue #121), and it fades to 0
     with the gDNA (issue #2).
   - No one gene decides for the library. RNA is counted in fragments, and in a total RNA library one gene can hold most
     of them. The loudest gene counts for no more than all the others together, among the RNA that capture added and among
     the rest, so it can at most double either. What one gene alone shows is not capture. A gene is here the exons that
     touch or that a junction joins, where one loud RNA may lie, and no reading is shared across it. Neighbours that a
     read-through transcript joins are one gene to it. Small panels pay for it (below).
   - Only fragments that fit one place are counted. A fragment that fits several lies at one of them by a draw, which says
     nothing about the others, and one loud ribosomal RNA would be a witness at every copy. Copies that differ a little
     still place a few percent of its reads, each copy a gene of its own. In a stranded library statement 7 tells those
     reads from capture. *What it costs:* a panel whose targets all have an identical copy in the genome keeps no witness
     and is read at a weight of 0.1. The error of its isoforms, both copies counted as one, doubles from 11,630 to 25,389
     of 190,000 fragments (0.8.3: 32,376). With four targets in five so, the weight is 0.74 and the error lower, 8,293
     against 11,368.
   - `gdna_capture_saturation` is the median efficiency of the RNA so counted, on the same scale, the loudest gene
     weighing as the next loudest.

**The warning on an unstranded captured library** (`calibrate._captured_regime`; `EQUATIONS.md` §7.4). Without strands, a
captured silent exon's gDNA looks like RNA, and nothing in the counts tells the two apart. Rigel does not correct for it.
It warns where either of two signs shows capture, and changes no number:

- the edges between exons and intergenic space, which hold gDNA alone, are raised more often than intergenic regions are.
  The test is of a share, never a count: a count fires on any whole genome, because some edges are always raised (`TRAPS:
  a-count-is-not-a-rate`);
- capture is seen to have added at least half of the exon RNA, as the library weight counts it (§7.2, statement 8).
  Probes that reach no gene end, as on junctions, leave the edges silent. No gene counts for more than all the others
  together here either, so a small panel with one dominant gene can go without the warning.

**The rulings the reader is held to.**

- **The decision is per object** (the owner, 2026-12-07): whether capture is read belongs to each exon, transcript
  or gene, never to a locus and never to a global on/off for the library, which misses panels of 10 to 50 genes and
  scarce targets. Since 2026-12-22 the gDNA within a fragment of an object counts beside its own, and a gene is no longer
  a unit of capture.
- **The ship bar** (the owner, 2026-12-10): no catastrophic failure on any kind of library. With no gDNA, or very
  little, transcripts under capture may be wrong and genes must hold. The reader does not have to be perfect; it has
  to be simple and robust.
- **Accuracy is reported in fragments** (the owner, 2026-12-10; §0b).

**What it buys, and what was refused.** Release 0.8.3 read every object alone, against two regimes fitted to the whole
library behind a library test. Ten million fragments a library, stranded and captured, the whole of 0.9.0 against 0.8.3 on
the same alignments (absolute error in fragments; 120-base probes):

| probe design | gDNA | gene error | transcript error |
|---|---:|---:|---:|
| Every exon tiled | 1 % | 69,453 → 59,143 | 755,944 → 486,237 |
|  | 5 % | 58,499 → 47,785 | 501,072 → 425,378 |
|  | 50 % | 49,977 → 45,319 | 222,998 → 204,852 |
| One probe a gene | 1 % | 420,358 → 314,171 | 2,569,252 → 2,217,760 |
|  | 5 % | 302,569 → 126,525 | 1,531,033 → 1,369,505 |
|  | 50 % | 147,649 → 109,211 | 711,202 → 657,963 |
| Probes placed anywhere | 1 % | 163,894 → 118,901 | 2,184,099 → 1,935,969 |
|  | 5 % | 121,902 → 104,324 | 1,388,717 → 1,417,936 |
|  | 50 % | 106,615 → 88,066 | 757,512 → 721,486 |
| Whole exons drawn at random | 1 % | 74,188 → 47,324 | 1,352,663 → 1,174,378 |
|  | 5 % | 52,171 → 31,817 | 868,414 → 834,693 |
|  | 50 % | 54,174 → 43,680 | 503,546 → 436,926 |

Over 58 stranded captured libraries of fifteen designs, gene error sums to 6,721,405 fragments against 7,759,646 and
transcript error to 82,146,196 against 88,958,459. One design loses transcript accuracy beyond noise: probes that lie only
over junctions, 191,514 → 249,423 at 25 % gDNA and 93,643 → 124,421 at 50 %. The test chromosome's sparse panel loses
8,773 at 50 % and a library with changed copy numbers 13,950 at 25 %, each within two standard errors of nothing. Thinned
to a tenth, the depth of an ordinary library (`TESTING.md` §0), nine libraries at 1 % gDNA sum to 286,710 fragments of
gene error against 330,360, and to 2,775,572 of transcript error against 2,847,676. Most of the capture goes unread there
in either version, and about half of the gDNA is called RNA.

Refused on measurement, each against the reader as it stood when the idea was tried:

- *Sharing a gene's captured level with its small exons.* A design may probe one exon of a gene and not the next.
- *Other forms of statement 6.* Reading an exon that only its neighbours show to be captured at the library's full level,
  whatever its strands show: with one probe a gene at 50 % gDNA gene error rises from 119,792 to 131,772 fragments and
  transcript error from 675,547 to 711,806, where the rule that stands gives 109,211 and 657,963. Reading it at what a
  count of zero leaves, though its strands show a few: 11,854 fragments more of gene error and 159,178 of transcript error
  over the 58 libraries below. Counting each link by the RNA that crosses it, so that loud exons agree more, puts two
  spliced exons alike in 0.79 of the cases where 0.39 are. Learning the share of captured places again from what the exons
  say moves nothing beyond noise. Not asking an exon's strands at all in a weakly stranded library, in place of learning
  their scatter there: over 32 captured ones it leaves 1,812,043 fragments of gene error and 8,822,054 of transcript error
  more than the scatter does. Doubting a booked count for the strands' scatter (`EQUATIONS.md` §6b) where the exons decide
  together too: 218,381 and 591,119 more over 34. Letting it say no more for capture there than the strands set it apart
  from none: 402,963 and 2,011,204 more. One agreement for an exon and its edges whatever its length: 2,660,090 ±
  1,358,079 fragments more of transcript error over 753 simulated libraries, and a chance that falls with the number of
  cuts in an exon (`EQUATIONS.md` §11b). An exon taken as its two ends and its inside changes nothing. A long exon read at
  no less than its captured ends' fragments hold of it brings loud exons nearer the truth and takes ordinary ones farther
  from it. Reading an object between 1 and its captured level by its chance, instead of the median that goes to 1 at one
  half, reads the loud exons worse (0.517 doublings against 0.505). A hidden place behind each exon, which its neighbours
  show and the exon may depart from, gives the unprobed exons between probed ones better chances. No form of it lowered
  the error of full runs: over the same libraries the best of three costs 22,723 fragments of gene error and 12,751 of
  transcript error. Asking the strands with one error for every place: of 32 libraries whose transcripts each have their
  own, gene error sums to 1,101,263 fragments and transcript error to 7,972,830, where the rule that stands gives 686,764
  and 5,138,615 (0.8.3: 1,268,301 and 9,783,150; without a reading 2,231,972 and 9,345,258). Taking the booked count at
  what it is worth, as statement 4 does for the level: 367,443 fragments more of gene error and 710,164 of transcript
  error over the 58 libraries, for it is a posterior's mean, which has the solve's doubt in it already. Doing so only
  where both strands' RNA may lie: 384,746 and 116,297 more. Leaving the count its word on its own exon and lowering only
  what the neighbours hear of it: 14,933 and 218,690 more, or 9,448 and 120,134 where both strands' RNA may lie.
- *Four forms of borrowing from the immediate boundaries* (2026-12-10). Each weighted the neighbours by a rule fixed in
  advance, and the sparse-probe panel broke them.
- *Weighing a count by the variance of its log share, or by the width of its posterior's central 90 %.* A small chance of
  no gDNA sets both, so they called most of a dark library's captured exons unknown. With one probe a gene at 1 % gDNA the
  variance's readings were 4.2 doublings from the truth, and 2.6 by the posterior's middle half. The 90 % added 17,885
  fragments of gene error to one captured panel at 50 % gDNA.
- *Fitting only how well its surroundings predict each object, and not how likely the surroundings are* (`EQUATIONS.md`
  §11b). In thin libraries the exons away from every probe then read nearer 1, but the fit no longer measures how many
  places are captured. Over 58 stranded captured libraries it costs 188,638 fragments of gene error and 790,047 of
  transcript error, nearly all of it at 0.1 to 1 % gDNA. A seventh number, a chance of capture for the surroundings
  alone, gains nothing.
- *Publishing the average of what an object may be instead of the median.* An average is what a sum of lengths asks for,
  and where captured exons hold about one gDNA fragment each it is level with the median. But it raises every exon that
  may be captured a little, and a fragment missing from such an exon then speaks against its isoform. Over the same 58
  libraries it costs 181,001 fragments of gene error and 858,997 of transcript error.
- *Letting the captured level vary more from place to place than an exponential does* (`V > 1`, `EQUATIONS.md` §11b). The
  limit binds on one library in six, most often with one probe a gene or probes over junctions. Without it no design gains
  beyond noise. At 5 % gDNA the junction-probed library's gDNA is short by 1,488 fragments against 1,065, and a captured
  library with changed copy numbers has 6,910 ± 2,878 more fragments of transcript error.
- *Looking further along the bait before the fit ends.* The fit can stop short of the likeliest numbers (`EQUATIONS.md`
  §11b), and a search that halves and doubles the bait from the best end finds most of what it missed. Its readings lie no
  nearer the truth, 0.23 doublings either way on thirteen simulated libraries. On six real ones it found nothing and took
  two to five times as long as the fit.
- *Other remedies for RNA booked as gDNA in a deep library without capture* (81 million pairs of K562 total RNA, then read
  at a weight of 0.24). Reading the uncaptured level off the introns instead of the intergenic law brings the weight to
  between 0.02 and 0.17, but an intron can hold a probe: where probes lie anywhere, gene error rises by up to 56,790
  fragments. A chance in the fit that an object is alone in what it holds left the weight at 0.22, and raised gene error
  on STAR's stranded uncaptured alignments by 19,414 fragments over the four libraries. What stands is the strands'
  scatter (§5.3).
- *Holding an object captured by itself to the spread of the library's other captured places.* Probes over both ends of a
  long exon raise its edges alike and its inside far less. On thin libraries of such a design no capture was read on one
  draw of twelve, and three more read at a weight of 0.3 to 0.8.
- *Asking that the exons' RNA be denser where capture is seen*, against RNA booked as gDNA in the same library. Capture
  raises RNA and gDNA alike, so in one library captured exons should hold more RNA than the others. But each gene is
  expressed at its own level, and thin libraries cannot show the difference. The deep library's weight fell to 0.03, and a
  panel of whole exons at 1 % gDNA and ordinary depth, read at 0.77, fell to 0.18, for 12,900 more fragments of gene error
  and 53,921 of transcript error. The strands (statement 7) do what it was meant to, at no such price.
- *Leaving the loudest gene out of the library weight.* It is as safe against one loud RNA, but small panels pay about
  twice as much for it, because one gene of theirs can hold half of what capture added. Of ten genes and of five, thinned
  to 2 million fragments, it reads 0.22 and 0.06 where the rule that stands reads 0.42 and 0.12. *Counting each fragment
  at the chance that another one lies in another gene* costs less there. But beside one loud gene that shows no capture
  the 10-gene panel falls to 0.56, against 0.81 by the rule that stands.
- *Other ways to use the strands' word* (statement 7). With K562's RNA of this kind laid into a library with one probe a
  gene at 1 % gDNA, the weight is 0.99 and gene error 334,922 fragments, and without the check 1 and 325,940. *Not to hear
  an exon more likely to hold it than not* gives 0.02 and 767,714, and *to count what is taken off against capture* 0.51
  and 638,016. Where *the share of such exons is learned apart by what they show*, the shares run to one end. Where *the
  exons' counts are weighed by it in the fit and in their own readings*, transcripts in a tiled panel at 0.1 % gDNA gain
  272,150 fragments of 2.9 million, and beside a loud unannotated family gene error in two panels rises from 17,462 to
  29,722 and from 19,927 to 33,391.
- *Taking every reading at its word in the library weight*, without the `1 − e^−N` that gDNA shows there. Of 279 simulated
  libraries without capture 26 then read at a weight above 0.2, some of them at 1. With it none did.
- *Asking that of an exon's own fragments alone.* A short exon holds few whole fragments, so captured libraries pay for
  it: with one probe a gene at 1 % gDNA the weight is 0.88, not 1.
- *Laying half of each crossing or spliced fragment on the exon either side and asking the exons alone.* An exon shorter
  than a fragment holds hardly a gDNA fragment whole, so its RNA was judged where its capture does not show. A panel of
  small exons read a weight of 0.71, not 1, for 420,979 more fragments of transcript error and 27,148 of gene error.
- *Asking a boundary of its own gDNA alone, without what surrounds it.* The strong exome mixture of VCaP RNA then falls
  just short of the half (0.49, a weight of 0.96). Libraries at 0.1 % gDNA lose a third of their weight, and one probe a
  gene 95,573 fragments of transcript error.

**What it cannot see**, having no probe positions and no copy numbers:

- An uncaptured exon within a fragment of a captured one reads as captured until its own gDNA shows otherwise. In a design
  that is otherwise even, an exon captured in part leans toward the level around it.
- An object's gDNA density is the product of its copy number and its capture efficiency. A gene amplified on its own
  chromosome reads as captured by as much (ruled 2026-12-07: it ships stated, and genes must hold). Its transcripts'
  lengths keep their proportions, because all of its exons rise together.
- Weak capture reads low, and how strong it must be depends on depth. On made-up genomes of 1,000 genes, half of their
  exons probed, at 0.001 uncaptured gDNA fragments a base, a true 2× and 3× read 1, 5× reads 3 to 4, and 10× reads 9. At
  three times that depth 3× reads 1.4 and 5× reads 4.6. At a third of it 10× reads 1 too.

**What it publishes.**

- Every region and boundary with an opportunity publishes its efficiency in units of the uncaptured background, raised to
  `gdna_capture_weight`. A weight of 0 claims no capture anywhere, and saturation and every efficiency are then exactly 1.
- Unsupported regions (`~gdna_capture_resolved_region`) and unsupported boundaries (opportunity at or below
  `opportunity_floor`, or an unknown count) publish exactly 1; `gdna_capture_resolved_region` marks supported regions so
  `rna_captured_fraction` evaluates strictly over resolved exons.
- `em_effective_length`, `gdna_em_effective_length`, the saturated level and `junction_capture_cap` share that one unit.
- Physical intergenic density `gdna_bulk_density = (K_ig + ½) / E_ig` is decoupled from capture inference and
  retained strictly as the intergenic background rate for multimappers (`None` on intergenic-free references).

**Where it reads little or nothing.** Each is stated in `MANUAL.md`, in fragments.

- *No gDNA, no capture reading* (ruled, above). With no gDNA where the reads are, the weight is 0 or near it (at most
  0.06, on a small chromosome with few probes). It then rises with depth: 0.27 at 0.1 % gDNA, and 1 from 0.3 % up, on the
  simulated panel of 10 million fragments (issue #83).
- *Uncaptured libraries* read a small weight, not 0. On the simulator's alignments of the ladder it is at most 0.02.
  STAR's alignments of the same reads give up to 0.25 at 50 % and 98 % gDNA, where the level it applies to is itself
  within 6 % of 1. K562 total RNA, which holds RNA of the strand without a gene on a tenth of its exon bases, reads 0 at 2
  million pairs and 0.02 at 81 million (statement 7). Small libraries read up to 0.20 where a fifth of the genes hold four
  to six copies, and up to 0.25 where the gDNA's level steps between half and four times its usual one every 50,000 bases.
  A hundredfold false reading becomes 1.1 at a weight of 0.03, 1.8 at 0.13 and 3.2 at 0.25.
- *Small and unusual panels.* A panel is read at a reduced weight where capture added under half of the exons' RNA. The
  simulated 10-gene panel is past that, at 0.62, and the 50-gene panel well past it, at 0.91, so both read at 1.00; a
  smaller panel, or one of scarcer targets, would not. Nor would one whose RNA lies mostly in one gene, however much
  capture added, because a loud RNA read as captured by mistake looks the same (`EQUATIONS.md` §11). Of panels of ten
  genes drawn at random from the simulator's, 0.4 % are read at less than full weight for it, of five 17 %, of two 76 %,
  and none of twenty or more. A panel of ten genes read so, at 0.44, has 11,201 fragments of gene error of 2 million,
  where the full weight leaves 9,646. One of five, at 0.11, has 12,600 against 5,300. A panel of one gene is not read at
  all. A panel whose baits lie only in introns reads low for the same reason, since the RNA share is counted on exons.
  Of the 119 stranded libraries whose panels tile 5 to 50 genes, 18 have over 1,000 fragments more
  gene error than in 0.8.3, and 73 over 1,000 less. On such panels a reading also trades isoforms for genes:
  without one, transcript error sums to 22,844,628 fragments, not 28,772,559, and gene error to 7,861,469, not
  3,503,238.
- *Genes that share captured exons.* Where two genes overlap on exons that the panel holds, an error in those exons'
  readings looks like RNA of the other gene. Over 273 simulated captured libraries of 2 million fragments a reading
  costs more than 50,000 fragments of gene error, against none, in 0 (0.8.3: 6).
- *Captured libraries at about 0.1 % gDNA that also hold much RNA of the strand without a gene.* That RNA outweighs the
  gDNA on the captured exons, and the strands speak on few of them. With as much of it as K562 holds, captured like all
  else, the evenly tiled panel reads at 0.45 and transcript error is 1.4 million fragments of 10 million, against 0.8
  million where no capture is read, as in 0.8.3. Gene error is below that (`EQUATIONS.md` §11b). At 0.3 and 0.5 % gDNA it
  reads at 1.00 and 1.00. Gene error is again below that without a reading (142,925 against 213,809, and 108,401 against
  221,197) and transcript error still above it (1.69 and 1.43 million against 0.80). 0.8.3 reads no capture at any of the
  three. At 1 % it does, with 1,217,312 fragments of transcript error against 945,406 here.
- *Captured libraries whose weak strands err by another share in each transcript.* The scatter leaves the gDNA of their
  loud exons unknown (`EQUATIONS.md` §6b), and RNA beside gDNA that is not known counts as uncaptured in the weight
  (statement 8). With one probe a gene, six libraries of 2 million fragments that keep 80 % of their strands read
  at weights of 0.15 to 0.49. Their transcript error sums to 5,630,789 fragments, against 4,669,256 where the scatter
  is taken for 0 and 5,871,165 where no capture is read. Three of 50 % gDNA, one of which keeps 70 %, sum to
  1,085,102, against 873,046 and 2,473,355 (0.8.3: 869,359). Leaving such exons out of both sides of the share repairs
  this (four libraries: 4,749,302 to 3,567,166), but uncaptured libraries then read capture (four: 305,197 to
  1,245,492). At 53 to 70 % kept, 28 panels of 50 tiled genes sum to 3,390,614 of gene error, against
  3,547,770 with no reading, and to 5,959,921 of transcript error, against 5,665,610. The reading lowers the gene
  error of 19 of them and raises that of 6, by up to 207,211. At 10 million
  fragments and 50 tiled genes it loses: gene error is 1,208,344 at 80 % kept and 1,983,982 at 70 %, against
  572,023 and 734,124.
- *Unannotated transcription*: RNA the annotation does not explain is booked as gDNA and, where dense, can read as
  capture. On stranded libraries the locks read their strands (§5.3), which removes the one-strand part between genes, and
  RNA of the strand without a gene bears no capture out (statement 7), though it stays booked as gDNA. In an unstranded
  library the strands say nothing, so either can still raise the weight, as RNA of both strands can in any (issue #1).
  Whether off-target cDNA depletes as gDNA does remains untested
  (issue #46).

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

The premise has a price where a probe needs a stretch of overlap before it holds a fragment. Captured gDNA is then longer
than any proportional response makes it: on simulated panels whose probes need 100 bases, 11 % of the gDNA is 220 bases or
longer and the table says 9 %. At 95 % gDNA 1.0 % of it is called nascent RNA, and a quarter of that with the true lengths
in the table. At 50 % gDNA the true lengths leave the gDNA count 18,692 fragments too high instead, so the table is not
the only thing the premise bends. Reading gDNA's lengths off the strands, on exons that admit one, would drop the premise
(issue #27).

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
  `[the least object it touches, max(the junction cap, the best one)]`, since a fragment binds its best single probe part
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
`P_g : P_R = G : (N − G)` (`EQUATIONS.md`, the pseudocounts' odds). The RNA pseudocount goes to
every RNA component in proportion to its evidence, so a component with none receives nothing.

**The strength** is one pseudo-fragment per eligible unit, with no knob (issue #30). It is a bound. Calibration read those
same `U` fragments, without their labels, so its share is worth `U` labelled ones at the very most. That there is a prior
matters. How strong it is hardly does, so long as it does not fade out. Signed gDNA error, and the gene and transcript
error, on the ladder, with the prior's strength scaled:

| library | gDNA error at ×0, ×¼, ×1, ×4 | gene error | transcript error |
|---|---|---|---|
| unstranded, uncaptured, 5 % gDNA | +70,581, +1,622, +791, −94 | 28,102, 15,994, 15,572, 15,433 | 162,463, 148,945, 147,637, 140,687 |
| unstranded, uncaptured, 98 % | −148,912, +29,886, +29,939, +28,643 | 8,778, 10,492, 11,315, 11,598 | 27,190, 27,891, 28,758, 29,050 |
| stranded, uncaptured, 50 %, STAR | −82,633, −79,195, −76,210, −74,717 | 21,571, 21,242, 20,690, 19,599 | 106,843, 107,652, 108,378, 107,635 |
| stranded, captured, 50 %, STAR | −50,743, −21,573, −4,357, +5,239 | 79,304, 75,719, 72,729, 71,253 | 248,544, 245,651, 238,926, 240,839 |

A strength derived from calibration's own uncertainty would need that uncertainty per locus, which the result does not
carry.

**The count** (`priors.assemble_priors`) holds each gDNA candidate fragment of a multi-locus once: the regions it
overlaps and every boundary touching them, the outer two included, since a fragment crossing a locus's boundary is its
candidate; only the crossing term converts, by the boundary's own `mass / count`. The pooled `q` is
issue #28.

**The fragment count** (`LocusPriors.fragment_count`) is every deposit on the same objects, by the same shares: each
region's whole contained count, each boundary's two banks at their own conversions, and each sj's conserved mass at the
locus of the exon regions it joins, which the result names (`CalibrationResult.sj_src_region`, `sj_dst_region`). Until
2026-11-14 the share's divisor was the EM's count of the locus's unique fragments, while the gDNA count held every
multimapper at its drawn placement. On an aligner's input the multimappers join most of the library into one locus
(61–96 % of the located fragments on the STAR rung) and are 4–7 % of it, so the share read that much too high: 1.030 at
STAR g98 stranded capture ON, clipped to one, an RNA pseudocount of exactly 0 on 7.66 M fragments. The simulator's
alignments hold no multimapper and could not show it. A gDNA count above the fragment count is now refused
(`EQUATIONS.md`, the pseudocounts' odds).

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

**Pruning is a limit on time and memory, no part of the model.** `pruning_min_posterior` is a likelihood ratio to the best
at the same place, whatever its name says. At 0 only what lies 690 nats below the best goes
(`ScoringConstants.pruning_floor`). On the ladder's eight stranded libraries at 5 % and 50 % gDNA that moves transcript
error by −1,429 to +940 fragments, and the run takes 17 to 49 % longer. A length past the end of a length
law's table is impossible under it, for RNA and gDNA alike, as in the scan, which reads no fragment as longer
(`LengthTable::log_lik`).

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
  floor and keeps them there. A jump that overflows or carries the intergenic count out of range is shortened toward the
  plain step (`propose_squarem_step`). The intergenic data count can reach zero without losing its place.
- For two plain steps `x → y → z`, take `r = y − x` and `v = z − y − r` on that support. The S3 proposal is `x + 2 s r +
  s² v` with `s = max(1, ||r||₂ / ||v||₂)`. Zero curvature gives the plain double step. Both vectors use the same units,
  including the intergenic slot, and both are rescaled by their largest absolute entry before squaring. A live component
  the proposal would remove is held, by itself, at half of what the two plain steps left it, so one dying transcript of a
  large locus does not shorten everyone's step.
- A proposal is kept where the EM's own objective (the evidence bound under VBEM, the penalised likelihood under MAP) is
  no lower than after the first plain step. Where it is lower, one more plain step may recover it; otherwise the step's
  excess over 1 is halved until the jump is accepted or lies within `convergence_delta` of the plain double step, which is
  then kept (`squarem_rejected_count`). An iteration whose first proposal is accepted costs two or three EM steps, and
  each shortening up to two more. The objective charges a component at the VBEM floor a constant, so a jump over
  components that died in the same iteration is compared with too low a value, and is accepted a little more easily than
  the rule says. A tolerance stop requires a small outer displacement and a small incoming residual.
- **VBEM remains the default, run to convergence.** Since 0.9.0 most loci that 0.8.3 stopped at its budget
  (`--em-iterations 1000`) meet the tolerance first: on an 81 M-pair K562 library 155 of 11,641 loci reach the limit,
  against 531. One of the 155 is the largest locus, which alone holds 74 % of the fragments; the rest are of ordinary size
  (issue #79). The fixed point is the one 0.8.3 reaches at a budget of 30,000. It is not the best stopping point
  everywhere. On the ladder's uncaptured libraries aligned with STAR, a budget of 30,000 in 0.8.3 lowers transcript error
  by 5,900 to 33,500 fragments on five of the six below 98 % gDNA, and raises it by 6,500 on the unstranded one at 5 %. In
  libraries of 50 genes it raises it: 28,233 fragments against 23,346 on one, where a budget of 30 would give 19,568.
  Stopping early is not offered as a remedy: on the genome the same stop costs 170,000 to 220,000 fragments. A small
  residual describes the iteration, never the accuracy (issue #34).
- **The assignment reads the weights the EM stopped at** (`EMResult.log_weights`). A fragment's posterior is the one the
  EM's own next step would give it, so under VBEM and MAP alike the fractional counts are the fixed point's. Until 0.9.0
  they were read once more from the reported shares, which under VBEM are means and not the weights its E-step uses, so
  the counts lay a step away from the fit (`tests/test_em_objective.py`).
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
  exhaustion. The summary counters work without profiling.

> **Whole counts are the default (`assignment_mode = "sample"`), fractional an option; there is no argmax mode and no
> cutoff on one fragment's posterior.** `sample` rounds each component's fractional count within its locus by largest
> remainder, draws each fragment from its posterior re-weighted by count still owed over mass still to come, and
> repairs a stranded fragment by moving a chain of fragments onto the counts, or onto counts within one of every
> fractional count where those are unreachable (`em_assign.h`'s `assign_posteriors`; `EQUATIONS.md`, whole counts).

The assignment can also split its mass by a label on each unit (`unit_group`). The pipeline hands it none. It is a seam
for two measuring scripts (`paired_score.py`, `source_mass.py`).

It is feasible, not optimal, and is kept over the exact optimum per read because that optimum gives up calibration:
each component gets a representative sample of the fragments it could have produced. A molecule belongs to one
component, so a whole count shows read by read in the annotated BAM, and whether a transcript is real shows in its
total. The counts are the rounded fractional counts whatever the seed (`EMConfig.seed`, fixed).

### 9.7 Declared RNA-only contigs

`--rna-only-manifest` (off by default, experimental) names spike-in contigs known to hold no DNA, and the EM offers no
gDNA candidate there. It is a fact about the sample that the user states, not an inference: it acts after calibration, and
the calibration track still shows what the reads say. A contig that is exon from end to end shows no gDNA of its own, so
without the declaration its share is the library's. In 40 simulated libraries of 500,000 pairs, 10,000 of them from
controls, the controls' median absolute error is then 1.07 fragments at 0 % gDNA, 10.4 at 5 % and 364 at 50 % unstranded,
and 1.50, 14.6 and 174 stranded. With it every control is counted exactly and no other target moves.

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
  splice type (ZS) and the locus (ZL). The first pass computes a `template_digest` over every read pair: its name, its
  outcome, and each record's place, flags, CIGAR, junctions, clips and tags (`scan/template_hits.cpp`). Pass 2 refuses a
  BAM whose digest, or any of whose counts, is not the scan's (`annotate.SAME_AS_THE_SCAN`).
- **Run and index locking** (`_locking.py`, `outputs.py`, `index.py`). Builders and writers take exclusive locks. Index
  loads, exports and reports take shared locks. A persistent, empty regular file (`.rigel.lock`) supports mounts where
  directory locks are host-local. Open with `O_NOFOLLOW | O_NONBLOCK`, take `flock` with `LOCK_NB` and recheck the
  directory entry against the descriptor. A process keeps one descriptor per device and inode, counts readers and rejects
  conflicts locally. This also preserves a process-scoped server lock when one of several readers leaves. A forked child
  drops inherited descriptors. Cross-host exclusion requires a filesystem that propagates locks. A read-only legacy
  directory without a lock file is safe only if it stays immutable. An index built by 0.8.3 gains the file when 0.9 first
  reads it, and the two versions' index locks do not exclude each other. A rebuild in place holds its lock from the start,
  so for as long as it runs it refuses every reader. It could take the lock at the end only by making a finished build
  wait for whoever is reading. An index belongs in a fresh directory (`MANUAL.md`).
- **Output integrity** (`outputs.py`, `cli.py`, `report/build.py`). For a new output path,
  `quant_command` waits until the index has loaded to create and lock it. A directory that has appeared in the meantime is
  used if it is empty and refused if not. For an existing directory, it runs read-only `preflight_run` (leaving refused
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
- While a `quant` callback writes a temporary sibling, the exclusive writer takes a second hard link to that inode where
  supported. Its name binds the lock's inode, the temporary file's path within the run directory, which holds the
  product's name and a random part, its inode and its owner. So it holds where the directory is moved or mounted
  elsewhere. A retry checks the pair under the same lock and only for managed products or the currently requested
  annotated BAM. It checks both entries with `lstat`, requires exactly two links to the same regular file owned by this
  user and protects current input paths. The writer syncs the finished file and its permissions, publishes with a rename,
  drops the second link and syncs the parent directory where supported. A crash between the rename and the drop leaves the
  second link beside the finished product, and a retry removes it. A crash before linking can leave an unverified
  temporary file, which a retry leaves alone, as it does legacy files. This mechanism assumes cooperating writers and
  stable inode numbers across clients.
