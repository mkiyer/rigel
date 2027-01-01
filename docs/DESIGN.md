# DESIGN — what is built, and the rulings that constrain it

**Purpose.** Rigel as the source builds it, in the order a run executes, with the standing rulings that bind each stage
and, beside each rule, what was refused for it. Everything here is settled and is not re-litigated, but for what is
marked as open for the owner. §0 is the binding vocabulary, §0b the release scope. A module's docstring is its manual;
this document says what each part is for and which rules bind it. Not here: derivations (`EQUATIONS.md`), lessons
(`TRAPS.md`), open problems (GitHub issues), the ranked next steps (`ROADMAP.md`), the panels and gates (`TESTING.md`),
and history (git). Errors are in fragments. A library, panel or genome that a number is given for is simulated, unless
the text calls it real or public or names its cell line, tissue or accession. Those of SEQC2 are real, of cell lines.
Where a refused form is held against the one that stands, both numbers are of the build on which it was tried, if
nothing else is said, and `MANUAL.md` has what this version gives.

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
| **gene edge** | the boundary between an exon and intergenic space: a gene's outer end, as the annotation gives it | — |
| **splice junction** (`sj`) | directed `src → dst` in GENOMIC order, `src < dst` always | a synonym for boundary |
| **low / high end** | an sj's two boundaries in genomic order: `_lo` / `_hi`, `boundary_left` / `boundary_right` | `donor`, `acceptor` |
| **slot** · **step** | one entry of the chain (region, boundary, region …) · one move along it | `hop` for a step |
| **G1 object** | a structurally pure-gDNA slot: no RNA strand admissible (an intergenic region, an `intergenic\|exon` boundary); `region_geometry.g1_locked` | `anchor` for an object |
| **density** = **abundance** | counts per base; **counts** are integers | the simulator's molar `abundance=` |
| **crossing fragment** | a fragment that spans a boundary | — |
| **switched off** | an A/B with one code path disabled | `ablated` |
| **annotated** / **nascent** | OUTPUT words only: RNA on a reference transcript, single-exon included / on a synthetic span | `mature`, `mrna`, `nrna` in an output |
| **splice-out** / **splice-in** | a message crossing a boundary in the direction mature RNA departs / arrives through the sj there | `graft` |
| **highly expressed** gene · exon with **much RNA** | stated as the amount of RNA; the opposites are **weakly expressed** and **with little RNA**, and a gene without RNA is **unexpressed** | `loud`, `quiet`, `silent` (of a gene) |
| **evidence** · **shows** · **supports** · **is counted** | what data are and do: a count is evidence for or against a hypothesis, shows or supports it, and is counted; data that are no evidence are **uninformative** | `says`, `speaks`, `hears`, `vouches`, `votes`, `witness` (of data) |

A G1 object's certainty is the annotation's — real intergenic space carries unannotated transcription — which is safe
for a pooled level and no licence to treat one slot as ground truth. In a stranded library each G1 object is tested by
its own strands (the locks' departure, §5). `donor` / `acceptor` are strand-dependent 5′/3′ names over structures stored
in genomic order, so on a minus-strand sj a "donor" holds the acceptor; they survive only in the index's flag bits
(`FLAG_DONOR_s` marks the genomic-low end of an `s`-strand intron), which every reader reads in genomic terms.
Splice-out and splice-in name a step's semantics, not its arithmetic: a step always uses the low slot's high-flank total
against the high slot's low-flank total, so a predicate on the SIDE is the right shape, never one on the direction.
`deconvolve` is a different verb: gDNA is deconvolved off, RNA is the residual (`TRAPS: two-masks-one-name`).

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
capture-ON is **deferred**: reported on every benchmark, since a panel that leaves out the tool's worst cell cannot
distinguish a win from a re-labelling, open to robustness work, never a release requirement and never tuned to. Its
strands carry no information by algebra: at κ = ½ the gDNA fraction cancels from the strand mean. Every score is read
per stratum, never pooled.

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

An optional pass re-reads the BAM and writes it again with each fragment's assignment (§10). The native modules
(`native.py`) are `_bam_impl` (`native/scan/`, `native/calibration/`), `_resolve_impl` (`native/resolve/`),
`_scoring_impl`, `_em_impl` (`em_solver.cpp` with `em_*.h` and `connected_components.h`) and `_solve_impl`
(`solve_kernel.cpp` with `cut_shares.cpp`, `solve_bindings.h`, `psi_kernel.h`, `tilt_cache.h`, `log_gamma.h`,
`transfer_kernel.h`, `transfer_rows.h`, `transfer_store.h`, and the capture reader's `capture_places.cpp` and
`capture_places.h`). Each of these carries a `testing` submodule (`native/testing/`), its seams bound for the tests.
`_density_impl` (`density.cpp`) fits the gDNA landscape and its background's law, and `_frame_impl`
(`transcript_pieces.cpp`) cuts the transcripts into their observable pieces. The resolver's overlap index is the
vendored `cgranges`, compiled into `_resolve_impl` and `_bam_impl`.

**Where a number lives.** `config` holds what a run may set (`PipelineConfig`; `IndexConfig` for `rigel index`) and what
the code fixes (`CONSTANTS`, each field documented with why it has its value). Code reads a constant by name and never
restates one; an experiment varies one on a copy (`dataclasses.replace`). Outside `config` live only identifiers and
formats, named mathematical definitions, and values the kernels export (`native.transfer_rows.ARM_EPS`, and to the gates
`_solve_impl.testing`'s `JEFFREYS_REF`). `tests/test_constants.py` refuses any other bare module constant. It does not
see a number inside an expression that is 0, ½, 1 or 2, nor any of the C++ code, and there the rule is broken in several
places. `ROADMAP.md`, *Chosen numbers that are left*, names them.

---

## 2. The index

`rigel index` writes format 16 (`INDEX_FORMAT_VERSION`; a load refuses any other): the references with their groups
(§2.4), the splice graph (`regions.feather`, `edges.feather`; `calibration/splice_graph.py`), the transcript table with the
SHA-256 of each spliced sequence, the junction table (`sj.feather`: each annotated junction's transcripts, its microhomology
on either side and the 32 bases beside both of its ends, from which the load takes which intron bases the exon across
shares; `index.junction_sequence`, `index.junction_agreement`, `EQUATIONS.md` §16.5), the unobservable mask and the
mappable shares (§2.1), with `manifest.json` recording the sources. The build is deterministic. Every look-up in the
genome trusts the offsets in its FASTA index, so `rigel index` and `rigel rrna` first have samtools make that index anew
in a private folder, and refuse the one beside the genome where it is not the same (`rrna.open_genome`).

> The genome is a graph. Regions are intervals; boundaries connect them. A fragment is a path. A region counts the
> fragments contained in it; a boundary counts the fragments crossing it.

- **Regions** tile each reference, cut at every exon endpoint of every annotated transcript, never merged; a 1 bp
  region is legal and common. **Contiguous boundaries** sit between adjacent regions, carry gDNA and RNA, and hold 8
  structural flag bits, TSS / TES / DONOR / ACCEPTOR × {+, −}, not mutually exclusive, which consumers read raw.
  **Junction boundaries** run `src → dst` with an explicit strand and carry spliced RNA only.
- Genomic order is a topological order, so nothing traverses a graph. Every sj closes an undirected loop, so an sj is
  a factor on its two endpoint regions, never a message channel (`TRAPS: splicing-makes-the-graph-cyclic`).
- **An intron has at least four bases** (`MIN_INTRON`), two for each splice site. Annotations write a frameshift, whose
  bases the RNA holds, or a base that the genome has and the RNA lacks, as a shorter gap between two exons. Neither is
  an intron. The annotation's reader makes such exons one, the gap's bases with them (`Transcript.read_gtf`), so no
  duplicate check, length, region or junction meets the gap. GENCODE 50 has 54 such gaps in 25 genes, OAZ1, OAZ2, PEG10,
  POLR2A, PTEN and SHANK3 among them, and RefSeq's human annotation 731 in 91. A skip that short in an alignment is a
  deletion (`canonical_cigar`): its bases count in the fragment's length, and it is no splice (`EQUATIONS.md` §16.5). A
  gap of four bases or more is an intron, even where every read runs straight through it (`ROADMAP.md`, *Chosen numbers
  that are left*).
- `validate_graph` asserts invariants I1–I13 (no I10), two of them re-derived by a different algorithm
  (`TRAPS: self-checking-validator`). A region or boundary census belongs to an annotation, never to the tool. `reach`
  is in neither index hash, so a calibration-facing cache keys it (`scan_cache.reach_digest`;
  `TRAPS: a-hash-that-misses-its-artifact`).

### 2.1 The observable genome

> A base on which no fragment can be observed is no opportunity. The index records such bases as a mask
> (`unobservable.feather`, `rigel.observable`): the FASTA's gaps, its runs of 100 N or more. Every opportunity is read over
> the observable genome. How often an aligner places a fragment back is recorded beside it (`mappability.feather`) and
> changes no opportunity.

`region_arrays` cuts every region at the mask into observable pieces, and every opportunity form has an observable twin
equal to it to the bit on an empty mask. The geometry, the length laws, the landscape, the capture efficiencies, the
second pass, the published lengths and the priors all read them; a template's fl-marginal length sums its unmasked
runs (`capture_eff_length.observable_fl_eff_lengths`). Counting unobservable bases reads them as the cleanest gDNA there
is and under-calls gDNA. `summary.json`'s `observable_genome` block records the mask.

**A gap and a repeat are two things.** Over a gap a fragment has no known length, so none is counted and none has a start:
count and length leave out the same ones. In a repeat a fragment has its length, and the aligner loses it where the copies
are more than it reports. That is a share of the starts there, by read length, never a cut. Until format 16 the mask held
the store's zero set at its longest read length as well, which took from a length every fragment that touched such a base,
with both mates outside it or not, and knew nothing of the places that lose a part.

**The mappable shares** (`observable.mappable_shares`) are the pairs an `alignable` store placed back over those it simulated,
for each region on its bases outside the mask and for each boundary on the two bases beside it, at each of the store's read
lengths, in steps of 1/65,535. A pair with several placements counts as placed when one of them is its origin. The load
checks them, and a run reads none.

*Refused*, until a form passes: the shares in the lengths after the second pass, mixed at the library's own read lengths.

- In every region's and boundary's length, they raise the background between genes, where a repeat loses pairs, and the DNA
  that is called RNA in captured tissue with it. In archived tissue with added DNA (real, three libraries at 30 and 60 % DNA)
  the DNA called RNA and the RNA called DNA together rose by 417 to 1,698 read pairs in all six mixtures.
- In the transcripts' lengths as well, they do harm although they are right. Of RNA simulated from 2,277 transcripts that
  lose pairs, an aligner placed back what the store foretold, to 0.07 in the mean. But of near-identical copies the EM
  then takes the one that loses most for the source, for it has the shortest length, and TPM multiplies its few pairs by what
  it lost. In a library with truth, rich in such transcripts (simulated, whole genome), the error of TPM over the genes went
  from 112,062 to 203,646 of a million. Seven pairs on one copy of 5S RNA took 42 % of `tpm_cond` in a real library.

And the second pass must not read them at all. It draws a held fragment's place by the density of the fragments with one
placement, and the store counts those with several too. Dividing by a share also raises a place on which one fragment fell
by chance: on real DNA without RNA it misplaced 10.7 times as many multimappers by the store's lower bound on unique
placement, and 7.6 times by the calibrated one.

Only the gaps are masked (`observable.gaps`, `CONSTANTS.fragment_length.min_gap_bases`). Assemblies write
100 N where the length of a gap is not known: 301 of GRCh38's 1,094 runs of N and 17,038 of the 17,105 gaps of zebrafish
have exactly that many. Few pairs are placed across them, 18 to 24 % of those that would touch one in three public
zebrafish libraries. A shorter run is letters missing from sequence of known length. Aligners place pairs over it and
Rigel counts them, so a template cut there would have fewer starts than its fragments. A store built with STAR on GRCh38
loses no start at a single N, where a cut takes away a fragment's length. The limit also lies where the two answers are
about equally wrong: in simulated libraries aligned by STAR, cutting at runs of 50 or 75 N raises the transcripts' error,
and cutting at runs of 99 lowers it. No exon of GENCODE 50 holds a gap.

> **A read pair is read on the observable genome as its opportunity is.** A hit every molecule of which covers a masked
> base is no hit (`FragmentResolver::hit_is_observable`, `HIT_UNOBSERVABLE`). Where an annotated intron skips the mask,
> the hit is kept for the transcripts that splice it out, and neither gDNA nor nascent RNA can explain it.

Scan and scorer read one mask (`unobservable_mask.h`). A junction's reach on either side, and the chance that a fragment
of a length crosses one, stop at a masked exon base as well (`splice_graph._clip_sj_reaches_for_mask`,
`sj_opportunity.crossing_probability_from_index`), for each isoform by itself before the longest is taken.
`tests/test_start_oracle.py` places all 36,601 fragments of a small genome with gaps one by one: every start that a
length counts is scored, and none beside.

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

### 2.3 The genes a reference must hold

**Ribosomal RNA has genes in every index** (the owner, 2026-12-25; issue #122). A fragment that belongs to no transcript
is assigned to gDNA, and calibration then estimates more gDNA than the library holds. Ribosomal RNA is most of a cell's
RNA and most annotations have no gene for it, so this is the largest error a total RNA library can suffer.

- **One function finds what an annotation lacks** (`rrna.missing_genes`). The copies of the 45S repeat are located in the
  genome by any of four stretches that human, yeast and Arabidopsis share base for base (`rrna.CONSERVED`), and each is
  lined up with a whole unit. A copy lacks a gene where no exon lies over 18S, 5.8S, 28S or a spacer around them, as far
  as the copy holds these. An exon need not cover what is inserted in an RNA, as mobile elements are in the 28S of many
  insects.
- `rigel rrna` writes the annotation with these genes added, one at each place, and never touches a gene that is there.
  A copy is one gene for each RNA, and its fragments are shared among the copies like those of any paralogs. It ships in
  the package and needs no other program. Rigel adds no gene by itself: the file that names them is the user's
  annotation.
- `rigel index` refuses an annotation that lacks one for an RNA, and names the places and that command.
  `--allow-missing-rrna` builds it all the same, and every run on such an index warns. An index that lacks only the gene
  over the whole unit, or that of the opposite strand, is built with a warning, because these matter to total RNA alone.
  So is one where 18S and 28S share a gene and have none each (`rrna.Exons.share`), as where only the precursor is
  annotated: their fragments are still counted as RNA, but not for each of them. Lining the copies up adds a second to
  the build on GRCh38 and 22 on CHM13, which has 224 of them, and no memory.
- The gene on the opposite strand holds no ribosomal RNA, which is transcribed from one strand. It is there for the probes
  of depletion kits, which are antisense to 18S and 28S and are sequenced where they are left over (`MANUAL.md`, rigel
  rrna, gives the measurement).
- Reads are never filtered before Rigel. With the genes they are counted where they belong.

**Any other missing gene has the same effect, in proportion to its RNA.** Rigel cannot know a gene that the annotation
lacks, but it can point to where one may lie: a region that no gene covers, and whose count the gDNA background does not
explain (`gdna_density.above_background`), is listed with its excess (`unannotated` in `summary.json`;
`unannotated_excess` in the calibration track), and a run warns where these excesses together are larger than the count
of any annotated gene. In a library that keeps its strands the part that they show to be gDNA is left out. The report
changes no estimate. Captured gDNA between genes looks the same where no strands distinguish it, so where capture is
read in a library without strands the regions are listed and no warning is given. A missing gene that lies inside
another gene is not found, for there an annotated RNA may lie.

### 2.4 The groups of references

> **Genomes that need not be equally dense are calibrated apart** (`rigel index --ref-groups`; issue #170). Each group has
> its own background, landscape, capture response and junction cap (`pipeline._calibrate_groups`,
> `calibration/group_slice.py`). The strands and the fragment lengths are the library's.

- **A locus that joins groups has one gDNA rate**, in units of the group with the highest background. Each place's gDNA term
  takes the log of its group's rate over that one, in the scorer and after pruning (`gdna_ref_log_weight`), and the locus's
  gDNA length takes the same factor (`local_gdna.with_group_weights`), times the scale of the reference within its group
  (`EQUATIONS.md` §11). A factor common to a locus cancels between the two. A group without gDNA has the factor 0: its copy
  of a human gene then adds neither a place nor a length. *Refused*: the factor before pruning, which would drop the gDNA of
  a genome with little of it, and in the length alone, which misprices a locus that lies in one group.
- **Which groups have a background** (`group_slice.anchored_groups`). Only the regions between genes with a stretch no
  shorter than the longest fragment are evidence: what lies in a shorter one may be RNA that runs past a gene. A group that
  counts half a fragment of gDNA or more there keeps its own background, however little the others hold. So does one that
  counts less where as much is to be expected at the rate of all groups together: it has shown that it holds no gDNA. Any
  other with fragments on its references borrows. A group without a fragment is at 0 and never borrows. *Refused*: what is to
  be expected at the others' rate alone. In a human library, beside three mouse chromosomes that it holds nothing of but
  homologs (real, RNA and added DNA), the human genome then borrowed the mouse's background, a thirtieth of its own.
- The report's library-wide capture scalars are one group's, all of them, the one in which capture is likeliest.

---

## 3. The scan

### 3.1 The input

A paired-end BAM, name-sorted or collated, from STAR at the recommended settings (`MANUAL.md`: `--sjdbScore 0
--outFilterMultimapScoreRange 2`, which report a spliced and a contiguous reading where they score alike).

> **Rigel reads what the aligner reported, as far as the genome proves it.** A hit is a reported alignment, checked:
> the scan reads, validates, withholds and counts. A spliced hit the genome shows proves no splice is read
> unspliced, and each reading of a template is kept once (§3.2); between readings that differ, the EM chooses.

Rigel reads no read sequence. Where the bases a block reads beyond a junction are also the intron's own (the junction's
microhomology, which the index holds), the block proves no splice, and the hit is read as the contiguous molecule it
equally is, those bases moved into the intron (issue #117); every other junction the aligner reported stands, if its
hit passes the checks of §3.2. Both readings of a genomic fragment the aligner splices past the microhomology reach
calibration and the EM, which weigh them on the whole likelihood; one whose contiguous reading the aligner does not
report is read as spliced RNA (issue #140). A read pair's multiplicity is its usable hits; NH only flags a truncated
output.

### 3.2 A template's hits

The scan pairs mates itself, for any aligner, by geometry alone; STAR's HI is not read (`scan/template_hits.cpp`'s
`template_hits`, `hit_verdict`; `tests/test_hit_verdict.py`).

- **Locations and candidates.** The records of one alignment (mate, reference, strand, leftmost position, CIGAR with
  M/=/X as one operation) are one location; every R1 location with every R2 location on one reference with opposite
  strands is a candidate hit, and a mate with no location leaves one-mate hits. A candidate that the locations alone
  reject (off the index, chimeric, facing outward, too far apart for any path) is counted by its reason without being
  formed, so a repetitive template takes memory for its locations and its usable hits, never for the product.
- A read pair with one usable hit that crosses a junction trains the strand model, where its transcripts agree on the
  strand. That is settled here: a gate of the EM (`--overhang-alpha 0`) can still leave the pair out of the counts. A
  duplicated alignment contributes all of its splice-strand observations. Contradictory observations reject the hit. In
  `auto` mode an untagged pair can train the strand model when every compatible annotated path agrees. Explicit tag
  selection disables this fallback.
- **The pair rule** (`FragmentResolver::validate_pair`). The 5′ ends, soft clips walked back, face each other. The
  molecule spans both mates (a read trimmed at its 5′ end starts inside its molecule), and its length less every skip
  either mate observed lies in 1..`max_frag_length`. Failing that, one annotated transcript overlapping both mates and
  holding every observed junction may support a shorter path by cutting its introns in the gap (an implicit splice), if
  neither mate holds a base that belongs to one of its introns (next bullet). A soft clip's bases were read, so none
  lies in a gap.
- **Whose base is it** (`FragmentResolver::reads_intron`). An aligner splices only where enough of a read is left past
  the junction, by default three bases at an annotated junction in STAR and minimap2. Otherwise it runs the read on into
  the intron, or clips it. So the bases that a read holds inside an intron may be the exon's across it, as far from the
  junction on as that exon has the same ones (the index holds how far). The first that differs is the intron's own, and
  a read that holds one was not spliced there. So is every base of an intron that a read runs right through, also where
  it writes the intron as a deletion. The rule reads the genome alone, so it has no length to match to an aligner's
  setting. In four real RNA libraries 0.9 to 1.7 % of the spliced pairs have a mate that runs into the intron its
  partner skips, and 96 to 99 % of those runs are shared to the last base.
- **A mismatch excuses no base of an intron.** A read of spliced RNA with a sequencing error or a variant right behind
  the junction can end inside the intron too, as mismatches. But `NM` counts the mismatches and does not show where they
  are, and STAR and minimap2 write their places (`MD`, `=` and `X`) only on request. If they counted, DNA that a splice
  fits by chance would pass for RNA, and train the strand model, because of a mismatch at its other end or on its mate.
  That they do not count costs spliced pairs: 0.03 to 0.10 % in five real human libraries, 0.2 to 1.4 % in seven from
  archived biopsies of benign breast tissue, 1.3 % in a public mouse library whose fragments are hardly longer than its
  reads, and 1.6 % in a simulated one where STAR aligns every read to its end. In the biopsies 84 to 88 % of the lost
  pairs that could be classified have a mate that the aligner ran a few bases into the intron and clipped there. In the
  two biopsies looked at, 80 and 84 % of the longer clipped ends go on with the next exon. The loss is not the same at
  every gene (`MANUAL.md`, *Known limitations*).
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
- **A mate in its partner's junction** (`holds_what_partner_skips`). One molecule cannot both hold a base and skip it. A
  hit that stays spliced is rejected as contradictory when a mate holds a base of an intron that its partner skips, and
  that base is the intron's own. Everything else about such a pair can be in order, its length less the junction and the
  transcript that holds it, and it would count as certain RNA and train the strand model. Where the bases are shared,
  one read counts alike whether the aligner writes it on into the intron or across it. In the four real libraries 0.015
  to 0.06 % of the spliced pairs are rejected. So is a pair of which one mate writes its partner's intron as a deletion,
  4 of 585,799 pairs aligned by minimap2 and none by STAR or HISAT2. With a skip in both mates the same pair counts. A
  pair whose mates lie on two exons with no junction in either read is not concerned: no mate skips anything, and the
  pair rule makes it one molecule. Nor is DNA that an aligner splices by chance where neither mate holds a base of the
  intron. It still counts as RNA and trains the strand model.
- **Each reading once** (`keep_readings_once`). Hits that read alike (each mate's unspliced readings share one, at least
  one hit written spliced, neither proven) are one hit: the aligner's own reading over one Rigel read unspliced, then
  fewer mismatches, fewer clipped bases, a primary. For a hit rescued from the missing spanning transcript case, an
  existing full contiguous alignment covers a mate with a 5′ soft clip if restoring the clip gives the exact full
  interval and both paths are match-only after removing skips. Each mate must agree. A hit that already had a supporting
  transcript keeps the original duplicate rule. A proven splice keeps out its twin, the same reads with a mate stopped
  short of junctions it crosses: when the twin's other mate crosses every one of them on the same strand, since it then
  observes the same junctions; otherwise when the twin is no molecule as written and the pair rule, read without any
  microhomology, pairs it only through transcripts that pair the splice: those holding every junction the splice
  crosses, on the strand its records name. A twin that is one molecule as written (two mates meeting across a tandem
  intron included), or that another transcript pairs, is a reading of its own and stays for the EM to weigh; so do two
  proven splices of different junctions. The exactness claimed is the pair rule's own: no transcript that rule pairs,
  other than the splice's own, loses the read (`tests/test_junction_microhomology.py`).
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

A read pair (records sharing a name, filtered ones included) has one outcome: **excluded** (every record unmapped, or
one of them QC-failed or a skipped duplicate: a pair is a copy at every place it aligns to, and the tools that mark
copies flag its primary records alone); **withheld**, by reason `off_index` > `chimeric` > `unannotated_splice` >
`unobservable` > `unpaired` (an unpaired pair also by the furthest pair check reached); **excluded by the multimap
option**; or **placed**. Each record is filtered, used, unused or unplaced. Outcomes sum to the read pairs and statuses
to the records by construction, and the scan stops on a difference (`tests/test_accounting.py`). The annotation pass
re-judges every pair with the scan's code and stops unless its counts and a digest of its pairs equal the scan's.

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

`L` is the genomic span less every observed junction and every intron that the hypothesis cuts in an unsequenced gap,
where no block holds one of its own bases (§3.2). One function measures it everywhere (`path_length.h`'s `path_length`):
the deposit, the second pass (`Accumulator.length_under`) and every EM candidate on its own path. A covered intron is
not cut, so one molecule has one length on a candidate however its mates lie, and a contradicted candidate's covered
bases are priced: as the exon across's where a block runs into the intron from an exon, as far as that exon reaches
(§9.1), else as overhang. Every length histogram comes from the payload, so a mixed-frame length is unrepresentable.

### 3.6 Arbitration and the side buffer

A fragment is offered once, after its last hit (`AccumulatorSet::offer`), with every hypothesis about its unsequenced
gaps — the empty one is the unspliced, genomic explanation — and every resolved hit as a placement, intergenic ones
included, since gDNA sits anywhere. The strand check and the length clip exclude a placement alone. One surviving
(placement, hypothesis) deposits; two or more hold the fragment WHOLE in the side buffer (`deferred_undetermined_gap`,
`deferred_multiple_placements`), and `deposited + deferred_* + dropped_* == offered` counts fragments. A held record
keeps each placement's extent, strands, introns, NM, clipped bases and hypotheses, in one bank in its canonical order on
content. The workers' banks are moved, never copied, and an index over them holds that order. The scan also reads the
library's mismatch rate ε — NM over the read bases its unique unspliced hits align, of the records that carry NM
(`EQUATIONS.md` §16.3) — onto the payload, so a cached scan drains at its own rate.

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
- `f(L)` is the RNA law on a path the deposit counts as spliced and the unconditional anchor otherwise. `s` is κ or 1 − κ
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
substrate → chain, geometry, statics → strand model (κ, its error, the scatter from place to place)
  → the locks' departure by their strands → the intergenic background's law
  → the chance that the exons are raised → the locks by their counts → the introns' departure prior
  → pass 0: solve_chain with no fitted prior
  → refits (calib_refit_iters): fit the gDNA landscape on the belief, solve_chain again for what the next fit reads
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
| 5 · density and prior | `landscape` `capture_efficiency` `intron_departure` `lock_departure` `other_strand` `rna_presence` `splice_evidence` | how dense a component is, and the priors |
| 6 · the solve | `diagnostics` `sweep` `messages/` | what one neighbour sends another |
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
  is weak by definition**: every step charges the width of its own error, and a regression on stranded data is a
  precision defect until proven otherwise (`TRAPS: an-imputation-must-cost-something-every-hop`). Strand specificity is
  a spectrum, and every reader follows it by degrees, with no limit anywhere (EQUATIONS §5.4, §6c, §7.5). The solve's
  own strand term holds how much a slot's strands are worth. Where one number must stand for the library, it is the part
  of its information that a fragment's strand keeps, `i`, at a place whose own rate lies one standard deviation nearer
  to one half, and 0 where one half lies no further away than that. For the rest stands the chance `c` that the
  library's exons are raised, as captured gDNA raises them (§7.1). Together, as `i + (1 − i)·c`, they weigh how far the
  exons have a density law of their own, the no-RNA hypothesis at an exon from which no splice is expected, the splice
  evidence, the compositions that neighbours send an exon (§6b), and what RNA that follows gDNA's capture readings is
  worth as evidence for capture (§7.2). By itself `i` weighs whatever rests on strands alone, such as how far an exon
  that only its strands measure trains the landscape, and how a message is priced.

### 5.3 The geometry and the strand model

`region_geometry.build_region_geometry` builds every slot's gDNA and RNA opportunity before any count is read and owns
every divisor below it — contained placements at a region, crossing placements at a boundary, each on its component's own
law — and the published gDNA lengths are projected off it. Precision is per component, never one scalar. A known bias: an
unspliced crossing's RNA half takes an unbounded reach, over-calling gDNA before a polyA site. A TOTAL abundance is a
pre-solve instrument only. The annotation sorts the slots: G1 admits no RNA and is locked, never solved, at the gDNA share
its own strands leave it; G2 admits one strand and is resolved by it; G3 admits both (AMBIG). Nothing more is known of a
slot before a sweep solves it.

- **κ, the RNA sense fraction, and how far one place's own lies from it are read off the annotated junctions**
  (`junction_fit.fit_junction_strand`, `strand_balance`; EQUATIONS §5.4). The reads of one junction are not independent
  observations of the library's rate. So the rate is a weighted mean over the junctions, in which none counts for more
  than one, however deep it is, and how far they lie apart is its error. Whether the library keeps strands at all is
  asked of the junctions as if each were one read. So no deep junction sets the rate, and among thousands of spliced
  reads one seldom moves it by more than 0.02. *The price*: three junctions show next to nothing of the strands, however
  deep they are, and ten most of them. In a library with a handful of spliced pairs each of them still counts for much.
  And a small library can lie between two answers of the solve. There a small change of the rate, by one read, still
  moves a large part of its fragments (EQUATIONS §5.4).
  - *A gene on the wrong strand leaves the others theirs, as long as it holds few of the junctions.* How far one place's
    rate lies from κ is read off each junction whichever way round it lies. And as far as the junctions keep to one
    side, those on the other are taken for turned round, and count as if they lay on the first. No junction is called
    odd, and nothing is decided about one. One that is far deeper than the others still takes part of a small panel's
    strands away. A gene counts by its junctions, so on this question one gene can decide. With a tenth of all that they
    count for it takes a third of the strands' worth, with half of it all. In whole real libraries the heaviest gene
    holds 2.7 % at most, in the reads of one chromosome 8.8 %, and none was found on the wrong strand that holds more
    than 0.03 %. *Refused*: junctions that count for less beside others of their gene (EQUATIONS §5.4).
- **Nothing is switched by what the strands are worth.** Every reader takes the rate and its spread as they are, also
  where one half lies within that spread. As far as strands keep no information the RNA that a junction's splices show
  is compared with both columns of the reads on the exon where it opens. On one column alone, a single read that takes
  an unstranded library's rate across one half would exchange the half of the exon's reads that is looked at (EQUATIONS
  §7.5). The steps further along the chain still read one column there (EQUATIONS §12).
- **Whether a library keeps strands at all is part of what is unknown of κ** (EQUATIONS §5.2b). κ is the mean of the
  rate's posterior over both answers, ½ and the rate that the junctions show, and has its standard deviation. No spliced
  read leaves it at ½, a few junctions that agree take it a little way, and many determine it. Every consumer reads this
  one number: calibration, the drain and the EM's scorer. The gDNA strand probability is always ½.
- **The strands of one place's fragments are alike, and the solve reads them so** (EQUATIONS §6b–§6c). *Confirmed for
  0.9.0; replaces the earlier ruling that the solve reads every place at the library's one rate.*
  RNA's strand rate differs from place to place, and the library's own junctions show how much. With what is unknown of
  κ beside it, that is how far one place's split may lie from the one its composition leads to expect, and the strand
  term of a slot is read at what its fragments are then worth. The evidence of a deep slot is bounded by it. gDNA's
  split is taken to lie as far off as RNA's, or an even split would be evidence by its evenness and add up over a
  genome.
  - *Refused*: one rate for every place. The term's evidence then grows without limit with an object's count, and RNA
    with many fragments that lies on both strands alike, or a little off the library's rate, is read as gDNA: 7SL RNA
    and mitochondrial ribosomal RNA in 3 of 8 public libraries with weak strands, and in 81 million pairs of K562 exons
    whose own rate lies a little above κ. Weak strands would have to be left unread, by a rule of their own.
  - *What it is worth* against that, both on one earlier build. Simulated libraries with next to no gDNA, 38 with
    strands: 890,682 fragments of false gDNA for 1,050,260, and 531,963 of gene error for 553,475. 26 without: 123,355
    for 286,387, and 420,934 for 455,854. 24 mixtures of real captured RNA with 0 to 100 % of real captured DNA, which
    keep their strands, gain nothing: 2,376,482 fragments of misplaced gDNA for 2,367,323.
  - *A slot that lies on the other strand is no RNA of its own.* Its fragments there count only until the place's rate
    would pass one half. A beta-binomial without that limit takes them for its RNA.
  - *Refused*: one correlation for every composition. It is simpler and as good on scatter, but it blurs a mixture of
    gDNA and RNA far more than its RNA scatters, and on real captured mixtures it gains nothing (EQUATIONS §6c).
    *Refused*: a rate between the library's and one half, by the information kept. It makes RNA of every mixture.
- **An error that every place shares is still taken for each place's own.** What is unknown of κ is the same everywhere,
  and the solve allows for it at each slot by itself. So where a few spliced reads mislead, or show too little, every
  slot is misled the same way. Of the 388 of 480 simulated yeast-like libraries that have a spliced read the one that
  loses most by it holds 100,000 fragments and keeps 60 % of their strands. Rigel reads 53 % off its 140 spliced reads
  at five junctions, and its genes lose 58,721 of their 91,613 fragments to gDNA, 7,775 more than with the rate that it
  was made with.
- **An object that admits one RNA strand is solved for gDNA and that strand's RNA, and for nothing else** (§0's
  population set). RNA of the other strand on an annotated exon or intron, antisense or unannotated, is then assigned to
  gDNA with near certainty: 333 fragments on the other strand and none on its own read 99.9 % gDNA. gDNA falls evenly on
  the two strands, so the strand counts contradict this. In 81 million pairs of K562 total RNA they do so in 2,223
  introns, which hold 14.5 million fragments, 8.1 million of them more than gDNA could account for. All are assigned to
  gDNA, as in 0.8.3. Six of those introns lie on the 45S ribosomal repeats and hold 14.3 million, and rRNA gene models
  in the index take those out (`MANUAL.md`). The 403 exons whose strand counts contradict it hold 16,888. Letting the
  strands override the annotation there, as they may at a lock, would change §0's population set. It was tried on
  2026-12-24 and refused. In that library it moves 1.0 million fragments from gDNA to nascent RNA, which is no nearer
  the truth where the RNA has no gene. Beside abundant RNA without a gene it raises the other genes' error (12,357 to
  19,013 fragments on a tiled captured panel), and where that RNA is kept from the genes the assigned gDNA stays as it
  was. The remedy is the missing gene.
- **A locked object reads its strands** (`lock_departure`, EQUATIONS §7.3). gDNA lands on either strand evenly, so what
  one strand of a locked object holds beyond the other is not gDNA: a read placed at the wrong copy of a duplicated
  sequence, hanging over an annotated end (issue #18), or a transcript the annotation ends too soon (issue #12). The fit
  is the introns' departure prior's two groups with the lock as the null, and ε̂ the library's own rate of departed
  locks, with no prior and no setting. **A locked object is gDNA until its own strands show otherwise** (the owner,
  2026-11-21): the lock keeps the posterior over its prior, so a single fragment or a balanced few are all gDNA at any
  ε̂, and the library's rate tempers a lock its strands move and never moves one by itself. The object's gDNA share sets
  the count that is assigned to gDNA, that trains the landscape (a one-sided lock is wider than the location floor and
  trains nothing), and that the background's law reads. **The sweep reads only the part that is still a lock** (the
  owner, 2026-11-21): a lock gives the exon beside it the least gDNA it holds, read from a structurally pure count
  (issue #41), and what a departed lock's strands share is an estimate, as a single-strand slot's gDNA is, and is sent
  to no neighbour. Against handing the sweep the share, it is even at 5 % gDNA and above and better with none. The
  kernel is unchanged. By the strands alone a library whose every lock is balanced keeps every lock bit for bit, as
  every stranded row on the simulator's own alignments does. Its counts, read next, lower the locks above the background
  a little. **The lock reads its count beside its strands** (2026-12-26, EQUATIONS §7.3). It is gDNA up to what the
  library's own background explains. What lies above that is gDNA at the chance that it is, which each lock's own
  strands show as far as they can, from how often it is in this library. Without strands that is the chance that the
  exons are raised (§7.1), and RNA past the end of a yeast or bacterial gene forces no gDNA onto its exon. The strands
  override the annotation in one other place, and there change no assignment: how the capture reader reads an exon
  (§7.2, statement 6).

### 5.4 ψ, the per-slot solve

ψ (`simplex_logodds`; natively `psi_kernel.h`'s `solve_slot`) is the posterior over a slot's composition on the 2-simplex,
in λ, the gDNA-vs-RNA log-odds, and θ = arcsin τ, the RNA tilt: the strand term, the gDNA arm (the symmetric Jeffreys
reference, plus on the refits the landscape at the density each cell implies), the RNA arm (the reference alone), an
intron's row against the background, an exon's row from its missing splices (both below) and the delivered message rows.
Spliced fragments enter through the exon's row alone.

- **The strand term is the binomial of the slot's two strand counts**, at each cell's own split (EQUATIONS §5.1;
  measured, 2026-12-12) and at what the fragments of one place are worth, whose strands are alike (§5.3, EQUATIONS §6c).
- **How much of an exon can be RNA, given its splices** (`splice_evidence`, EQUATIONS §9h). The RNA of an exon is
  spliced to other exons, and gDNA is not. So where an exon's unspliced fragments, if all of them were RNA, would lead
  to expect far more spliced ones than are seen, it holds less RNA than that, and RNA beyond what the splices support is
  less likely in proportion. A missing splice counts as far as capture can have put gDNA there, for the part
  `i + (1 − i)·c` (§5.2): next to nothing in a library without strands that nobody captured, where RNA can lack a splice
  for other reasons (EQUATIONS §9h). The row bounds RNA from above and is no evidence for gDNA beyond that bound. An
  exon is not penalised for RNA left unspliced: fragments no denser than the introns beside it need no splice. Nothing
  is concluded where an annotated transcript of one exon lies. It is the only evidence of gDNA under a gene that needs
  no strands. Without it, in a library without strands that is mostly gDNA, an exon's count is split by the prior alone.
  *Refused*: RNA's density, and how often it is spliced, as laws fitted to the library (issue #21). They repair clean
  libraries of few genes without strands. But they take up the capture that they are to show: in the benchmark's
  captured libraries gene error is 1,007,282 fragments for 931,103 with strands, and 2,062,442 for 1,602,244 without.
  *Refused*: to penalise introns, and the edges beside them, for the splices missing across them. A transcript that
  keeps its intron leaves none either: in a simulated library with no gDNA and no strands, a gene that is never spliced
  then loses 723 of its 1,875 fragments to gDNA. Over 300 small simulated libraries, from one gene to a hundred and none
  to 95 % gDNA, the nascent RNA's error sums to 83,215 fragments without that penalty and to 209,774 with it, and gDNA's
  to 193,387 and 301,099. It helps where nothing else shows gDNA: of the 165 million fragments of simulated captured
  libraries of gDNA alone, without strands, 2,540,978 are called RNA with it and 5,000,445 without (0.8.3: 23,361,807).
- **ψ's one reference location is the intron abundance model, at introns.** An intron's unspliced count `C` is read
  against the gDNA law of this library's own intergenic regions (`gdna_density.background_law`, fitted once per
  calibration): the row `log((1 − ε)·NegBinom(C; ρE/f_g, size) + ε/(C + 1))` joins the intron's ψ, counts as evidence of
  its own (§7.1), and under the transfer policy is the intron's own claim (§6b). Where the strands are uninformative the
  row is the intron's whole composition evidence, which is its purpose: an intergenic region admits no RNA, so its
  density is gDNA's, measured. ε (`CalibrationConfig.intron_departure_prior`, a run setting) is the prior that an intron
  is not at the background (a probe's reach, a copy-number change, a mappability gap). It leaves the row's peak alone
  and caps its tail, so an intron's own decisive strand evidence outweighs a background it contradicts. **The law
  estimates how much of its pool RNA reached.** Its rate, its spread and the share of regions with RNA are fitted
  together, and the rate is then read from the regions' shortfalls, which RNA raises less. No one law is chosen, for a
  few regions can be explained by two as well, and one fragment would tip the choice: the law is the mean of the likely
  ones (EQUATIONS §7.1, which has what a few regions, or many that hold nothing, cannot show). 0.8.3 held the share at
  ε, so in a library with little gDNA whose intergenic space is widely transcribed the RNA set the rate: in the
  intergenic regions of the K562 library of 81 million pairs, which hold 4,009,280 fragments, it expected 162,619 of
  gDNA, and this law expects 19,389. **A library measures its introns' own ε** (`intron_departure`, EQUATIONS §7.2). Its
  single-strand introns' strands show how often the background misreads an intron, and the introns' rows are read at
  that rate, with the run setting as the prior's centre. They detect a misreading whatever its cause. One cause is a
  departure of the intron's gDNA, such as a probe's reach. The other is a sparse intron: where the background expects
  less than one fragment, the row reads a second and a third as RNA. Where most introns are so sparse ε̂ rises toward 1
  (0.988 on the VCaP mixture, whose DNA is exome-captured), and the rows flatten and leave the composition to the
  strands. On the ladder's stranded capture-OFF rows ε̂ is 2–4·10⁻⁴. What the introns show counts as far as strands keep
  their information, so an unstranded library keeps the setting. *Refused*: to read ε off the fragments spliced across
  an intron. An intron full of unspliced RNA has next to no splice across it, as one full of gDNA has, so in a library
  without strands that takes unspliced RNA for gDNA that has left the background: ε̂ rises to 0.2 to 0.96, and of a
  million fragments of unspliced RNA 838,000 are assigned to gDNA. The price is paid by captured libraries without
  strands, whose gDNA in introns is assigned to nascent RNA: of real captured DNA alone (SEQC2, 6,393,652 pairs, read
  without strands) 2,172,024 are called RNA (0.8.3: 4,801,761), where an earlier build with ε read off the splices had
  150,214. A deep intron's peak can be narrower than a cell of the λ lattice, so its own solve lays a node there
  (EQUATIONS §9g). No other slot carries a location term, and none returns as a flag or constant.
- **The shared λ lattice** uses `CalibrationConfig.sweep_logodds_step` over `[−L, L]`, `L` the larger of
  `sweep_logodds_window` and the landscape's derived demand (`DensityLandscape.required_logodds_window`); the step is
  fixed, so a wider bracket never coarsens it. **The θ integral adapts to the integrand**: strand-only rows integrate
  on a peak-following window (`compute_tilt_window`: within `T = −log ε₆₄` nats of the maximum, `⌈2T/π⌉ + 1 = 24`
  trapezoid nodes), while rows with a delivered RNA level profile integrate in half-domain coordinates `x = √(1 ± τ)`
  with an exact-knot two-pointer merge and adaptive 3/7-point Gauss–Kronrod quadrature
  (`EQUATIONS.md` §9e). The strand-only window uses bracketed Newton steps followed by bisection
  when needed. The delivered integral reports unresolved rows at its numerical limits.
- **Concentrated posteriors.** The lattice is where a posterior's mesh starts. A cell that could misread more than `1/K`
  of the mass is halved. What it could misread is read off how far the density bends, how far the fitted law departs at
  its own knots, and how high the rest of the posterior can rise between the two nodes. A node is laid beforehand at the
  strand cap, at the background's share of an intron's count and at the least RNA that the levels leave, where the
  posterior can have a spike or an edge. The no-RNA odds are taken against the mesh's integral (`EQUATIONS.md` §9g). The
  incoming messages stay on the lattice.
- **The tilt atom**: an AMBIG slot's tilt is {pure +, pure −, mixed} at equal reference weight, two columns at τ = ±1
  beside the continuum (`slot_cube`). A held RNA level on a strand counts against the other strand's atom as far as its
  own profile goes, and rules nothing out (EQUATIONS §9f, issue #42).
- **The no-RNA hypothesis** (`rna_presence`, EQUATIONS §9g). The reference is a prior on how much of an object is RNA,
  and a prior with a density cannot represent "none": at any depth an object that holds gDNA alone would be assigned
  less gDNA than it holds, and the EM would receive the shortfall as RNA. So ψ first evaluates whether the object holds
  RNA at all. An object of an annotation class holds RNA with probability ε, estimated per library and class by marginal
  likelihood with one pseudo-slot on each side; otherwise every unspliced fragment it holds is gDNA, one more cell of
  the lattice at `f_g = 1` (the atom). **A spliced molecule certifies RNA**: the boundary it crossed and both regions
  that boundary joins, the region a junction's body lies in, and on the molecule's own strand the whole exonic block of
  a certified exon. One strand's molecule does not certify an exon that only the other strand has. A certified object
  has no atom and does not train ε. This is "gDNA until proven otherwise" with a spliced molecule as the proof and the
  library's own odds of "otherwise" everywhere else; RNA that only a class proves in aggregate stays gDNA (the owner,
  2026-11-29). The hypothesis predicts an even strand split at every κ, so an unstranded library reads it through the
  density terms alone. There nothing could certify the RNA of an exon from which no splice is expected, and it is
  offered the hypothesis as far as strands would show the RNA, and for the rest at the chance that the exons are raised
  (§7.1). The sweep under the last fitted landscape measures each eligible slot's log Bayes factor at even odds. All
  eligible slots train the class share, including those with decisive strand evidence. One further sweep applies the
  fitted odds. Both sweeps use the same messages and landscape. The point mass participates only in the final slot
  solve. The median reaches exactly 100% gDNA when the point has more than half the posterior mass. Under capture, weak
  nascent signal at intron–exon boundaries can consequently be assigned to gDNA. *That a certified exon certifies its
  block is an inference*: between a fifth and three fifths of the slots that only the block certifies hold no unspliced
  RNA. *Refused on measurement*: to certify only where a molecule lay. On the ladder's STAR alignments that takes 26,436
  fragments of gDNA error off the stranded captured libraries and 22,528 off the unstranded uncaptured ones. It adds
  19,167 to the latter on the simulator's alignments, and gene error on them rises by 5,486 and 5,057. Giving those
  exons an estimated share of their own does the same. Unstranded captured libraries would gain most: gDNA error
  1,004,498 → 504,883, gene error 756,866 → 678,483.
- **The read-out** (`compose`): `f_g` the median of the mixture, with its continuous part interpolated on λ (`TRAPS:
  interpolate-on-the-axis-where-the-lattice-is-uniform`), and the RNA split `(1 − f_g)·w_+`, `(1 − f_g)·(1 − w_+)`, so the
  composition closes identically. The median, because it is closer to truth at both vertices, where most error lives. The
  uncertainty of `f_g` is published twice (`EQUATIONS.md` §9g). The width of its posterior's middle half decides whether a
  slot trains the landscape at all, and is the error with which the capture reader reads a count: a small chance of no
  gDNA does not make a known count unknown. The width of its central 95 % decides how much a slot that trains counts for.
  A slot with no counts is not solved. It keeps the composition it starts with, all gDNA, at an unbounded error.

---

## 6. Calibration: the solve

### 6.1 The backbone and the policy

| file | role |
|---|---|
| `sweep.py` | THE BACKBONE: the structure, the library, the locus blocks, one native call (`native.solve_blocks`), the assertions; it knows nothing of capture, levels or lanes, and hands the splice evidence (§5.4) to ψ unread (`test_sweep_backbone.py`) |
| `diagnostics.py` | `SweepDiagnostics` and `CalibrationDiagnostics`, the instruments' records of a solve; production passes none |
| `messages/__init__.py` | the interface (a policy is a name, a strand model and a library) and `ChainView`, with no belief field, and `view_fields`, the per-slot arrays the kernel takes |
| `messages/silent.py` | `SilentPolicy`, which sends nothing: the measured floor (`message_policy = "silent"`) |
| `messages/transfer.py` | `TransferPolicy`, the shipped default; its builders, passes and solve are `native/transfer_kernel.h`'s |

- **A terminal receives nothing.** A region admitting no RNA strand (`is_region & g1_locked`) is fixed before a message
  exists and no step enters it, so the chain breaks into independent loci there and is solved a block at a time
  (`region_chain.locus_blocks`), each block reading the terminal beyond its end.
- **One native call, one path.** `native.solve_blocks` runs each block end to end on its own thread and arena and
  reduces nothing across blocks but integer counts, so the result is bit-identical at every thread count and block size
  (`sweep_block_slots` and `n_threads` are resources). The gates read the one implementation through bindings
  (`_solve_impl.testing`'s `transfer_prepare`, `transfer_pass`, `transfer_solve`;
  `tests/calibration/_transfer_harness.py`).
- **A sweep solves the slots that are requested** (`solve_chain`, `requested`), over one belief: in a refit those that
  the next landscape fit can read (`_SweepInputs.trains`), in the even-odds sweep those with a no-RNA hypothesis, and in
  the last sweep every slot. A message is computed when a solution first reads it, anew in every sweep. The messages
  read observations, geometry and the library, never a belief or the landscape, so a refit's equal the last refit's. No
  slot's solution depends on which others are requested (`test_sweep_backbone.py`, `test_exon_law.py`). The diagnostics
  have both passes made whole.
- **The final solve's tilt integrals are kept across the refits** (`native/tilt_cache.h`, one `TiltCache` per
  `calibrate._solve`). A λ row's integral (`gk7_integrate`) reads the slot's counts, the strand law, the lattice and the
  delivered RNA level row; the gDNA arm, the composition and intron rows and the no-RNA atom join it after. So the refits
  on one lattice integrate the same rows again, which was three of the five sweeps' integration. The cache keeps each
  slot's inputs and its rows, and the final solve reads a row back only where the slot's inputs are the kept ones bit
  for bit; a sweep on another lattice, or under another strand law, empties it. Its storage is mapped per worker and
  unmapped whole when calibration ends (`TRAPS: freed-is-not-returned`). The result is the same bits with or without it
  (`tests/calibration/test_tilt_cache.py`).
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
population change. One always survives, so the licence question is the currency question, decided per face kind —
`object class × {splice site, terminus, both}` from the flag bits (`TRAPS: an-object-class-does-not-see-a-terminus`). A
message's population is whatever enters the destination: the splice-in includes the spliced fragments, the splice-out
excludes them. Level and composition transfer are two point hypotheses about one log enrichment; nothing switches.

**The recipient decides, by formal forward-backward.** A sender publishes its claim unchanged; the recipient forwards,
modifies or stops it. Two passes, one forward and one backward (`Held`), leave each recipient holding its neighbour's
claim composed with what that neighbour holds from its far side, so no node receives its own claim back; no message and
no neighbour are the received table's two states (`ReceivedView`). `solve_block` solves each node once from its
evidence, its two held messages and the gDNA prior. **The completion contract**: no slot is skipped; a message crosses a
run of `exon|exon` boundaries charging each step its own width, and where composition cannot cross the gDNA level still
does.

**The composition rules** are a kind and its parameters at `(destination, side)` — FORWARD, TRANSPORT, SPLICE-OUT
(`transfer_rows.h`) — at most one per face, optional rows beside a presence mask read first:

- **intron ⇄ its boundary: FORWARD.** An intron's claim is its strand profile and its abundance row (§5.4), which add as
  independent evidence. One unspliced population, so the density odds are shared and the count log-odds shift by
  `log(Eg_i/Eg_b) − log(Er_i/Er_b)`. It goes into the intron only under a shared single strand
  (`boundary_shares_strand`), whatever strands are worth in the library.
- **boundary → exon at a licensed face: TRANSPORT, the splice-in map** (`splice_faces`, `face_map_lambda`,
  `transport_row`; licensed is no terminus and one strand set, `face_is_licensed`). The certified flux scales the map
  and caps nothing (EQUATIONS §3.6), the row widens by `trigamma(n_u + ½) + trigamma(n_s + ½)`, and two faces add as
  independent evidence. Registered by geometry alone, so it crosses also where the strands show nothing.
- **exon → boundary: SPLICE-OUT, the map read backwards** (`splice_out_row`): the mature share is removed and the
  enrichment cancels. Of its own the exon sends its strand row alone, which is next to flat where the strands show
  nothing; the width is the marginal over the measured ratio's log, at `trigamma(n_s + ½) + trigamma(n_u + ½)`.
- **A terminus** (`terminus_rules`, `outside_flank`): the outside flank is read off the flag (TSS+ / TES− bodies extend
  right, so the outside is the left flank) and licensed by the splice-out law with the spliced crossing's RNA rate. No
  composition crosses to the inside region, which receives the gDNA lane's level.
- **The alternative splice site** (`junction_flanks`): each flank takes the splice-in and splice-out maps at its own
  certified rate. The two flanks are two pieces of evidence on one quantity, and nothing is shifted or pooled between
  them. At an sj+terminus boundary the terminus decides the side and the flux sits on the junction's exon side
  (`junction_exon_side`); a flux is never a crossing.

**What a composition message costs** (`Premise`, `EQUATIONS.md` §3.5h). Each of these rules supposes that one
composition holds on both sides of the face, and where capture steps between them it does not. The recipient reads the
message under a law of how far apart the two sides may lie: at even odds not at all, otherwise by any distance, every
octave alike. So a message keeps its peak and rules nothing out. Strong evidence at the recipient outweighs a message it
contradicts, and one stray read does not. The law applies in full where the recipient's own count is evidence of its
composition, as an intron's abundance row is (§5.4), and for the part `i` (§5.2) where only its own strands are.
Elsewhere the message is taken as sent. And at an exon the compositions from both sides together count only as far as
capture can have put gDNA there, for the part `i + (1 − i)·c` (§5.2): next to nothing in a library without strands that
nobody captured. What such an exon holds beyond the background is RNA, whatever lies beside it. *Refused*: a width
fitted to each pair. A single read can make it so wide that it voids the strongest message: with one probe a gene it
assigns 673,105 gDNA fragments to an unstranded simulated library's captured exons, which hold 26,734, and the law
24,433. *Refused*: to price the message where the recipient has no claim. The exons of a captured library without
strands are then left without the one message that carries information on their gDNA.

A blur preserves relative likelihood in its tails: small sums use a local log-sum-exp, no floor flattens distinct
tails, and an exactly-zero window stays zero.

**The gDNA level lane: gDNA is always conveyed, as a lower bound** (`gdna_faces`). A level is a profile over
`u = log(ρ/ρ_ref)`, `ρ_ref` the library's structurally pure gDNA density, so it needs no map and crosses a node with no
total. It is open at every face that touches no intergenic region, and crosses wherever the face's composition rule had
nothing to give, so a stop by omission is impossible. Beside a composition that rests on strands alone it counts as far
as these keep no information (EQUATIONS §7.5). At a gene's outer edge, where no annotated RNA crosses, the part of the
boundary's count that is still a lock (§5.3) is gDNA, and its level is that count's own. An empty node forwards a level;
a full node emits the INTERSECTION of its own lower side and the held level (never the product, which ratchets); the
recipient prices the step (`step_price`) and takes the level as a lower bound only, since under capture a low level
beside an object is no evidence that the object holds little. A held composition is never re-issued as a level. A
two-sided bound needs evidence that the library's gDNA is enriched, which no message has (issue #43).

It is the one way a gDNA density travels. *Refused*: composition rules that carry one as well, at a gene's edge and into
the region inside a terminus, with the lane closed behind them and behind every composition rule whose sender has
nothing to send. An object can then lie beside measured gDNA and receive no evidence of it. With the lane alone the
simulated libraries in scope move little (over 17, 3,817 fewer gDNA fragments assigned to RNA and 5,085 more RNA
fragments to gDNA), and 204,230 fragments of calibration error go off the four unstranded captured ones, of 2,278,763.

Where a composition that rests on a count crosses, a level its sender received from further away stops, although the
composition does not hold it. *Refused*: to pass it on. Over 20 simulated libraries in scope 19,034 fewer gDNA fragments
are assigned to RNA and 23,566 more RNA fragments to gDNA, and the total error is worse on 15.

**The RNA level lanes** (`rna_faces`). A both-stranded slot's split pins only a line in `(f_g, f_+)`; since
`½ f_g + κ f_+ + (1 − κ) f_− = p_+`, a lower bound on one strand's RNA is an upper bound on the gDNA share, so the three
lower bounds and the node's counts bracket it from both sides.

- One lane per strand (`LevelsView`), one shared RNA origin. Strand `s` crosses a face iff the boundary carries none of
  `s`'s bits and both nodes admit `s`; across `s`'s junction it enters `s`'s intron, not its exon; a terminus of `s`
  stops it.
- **An RNA level crosses as a lower bound alone, as a gDNA one does.** Capture only raises a density, and by a factor no
  neighbour gives, so a level read where no probe reached is the least a probed object holds, never the most. *Refused*:
  a level that an intron and its own boundary exchange whole. An exon probed inside another gene's intron then has its
  RNA limited to that intron's unprobed level, and the rest is assigned to gDNA with near certainty: in a simulated
  library with one probe a gene and no gDNA, two such exons hold 1,615 of the 1,793 fragments assigned to gDNA in its
  regions, and 133 with the lower bound alone (`tests/calibration/test_transfer_rna_lanes.py`). The bound alone costs in
  two places. In calibration 22,808 more gDNA fragments are assigned to RNA over 17 simulated libraries in scope, on
  every one of them, and 20,264 fewer RNA fragments to gDNA, because an object open to both strands has no message left
  that could bound one strand's RNA from above. Letting both tilt atoms stand and certifying each strand's exons apart
  (§5.4) take 15,717 off the first number. And unstranded captured libraries, whose introns lose their one upper bound
  on an exon's RNA, gain gene error: summed over the ladder's four, 9,736 fragments on the simulator's alignments and
  28,329 on STAR's. *Refused*: to send the strand's ratio of RNA to gDNA, which capture leaves alone. It corrects the
  same exons, needs a second kind of message, and moves gene and transcript error by no more than chance.
- A level that rests on a chance excess of counts is not sent (`own_level_crosses`, EQUATIONS §12).
- Every step pays the pair's price, both column counts' counting plus their disagreement on `count − other`, where gDNA
  cancels. Sources: a single-strand node's own claim (`level_of_profile`) and the certified flux at an exon's junctions,
  lower-sided and one step (`flux_level`). The flux is priced on the exon's column count over the protocol's share of
  the opportunity (`read_column`) as far as strands keep their information, and on both columns for the rest (EQUATIONS
  §12).
- Delivered as one row over ψ's cube at AMBIG nodes (`simplex_logodds.CubeRows`), and as a ceiling at single-strand
  nodes (`row_of_level`): from a face that sent no composition, and beside one that rests on strands alone as far as
  these keep no information. The tilt has no lane, and no RNA level is read from a belief (`TRAPS:
  one-hop-lifted-out-is-still-the-relay`).

**The library** (`TransferPolicy.library`): the two coordinate origins and how far the strand split counts as evidence,
the only information a message holds from outside its block. **Every message idea is judged twice, never pooled**: at
pass 0 (`calib_refit_iters = 0`) and through the full pipeline, since the landscape trains on pass 0 and returns its
errors everywhere (issue #23). Unstranded rows must win against `silent` and stranded rows do minimal harm (issue #26).

---

## 7. Calibration: the landscape, the capture efficiencies and the result

### 7.1 The landscape prior

The landscape (`landscape.fit_landscape`) is `P(log ρ_g)` over the slots, fitted on the previous solve's deconvolved
gDNA and read by ψ's gDNA arm on every refit; nothing else carries between refits. It is fitted however few regions a
reference has, and where none trains it any density is as likely as another, as in the first solve. The estimator is
component-agnostic; who trains it is the caller's (`calibrate._fit_gdna_hyperprior`;
`tests/calibration/test_landscape_training_population.py`):

- **Regions train; boundaries do not**, but for the genes' edges in the law that the exons of an uncaptured library
  without strands are read by (below): a boundary's two-flank mixture fills the valley between the modes. Regions open to
  both strands train as the others do. Leaving them out, as 0.8.3 did, moves no stratum in scope beyond noise. A live
  region with no unspliced mass is a zero-count ANCHOR and trains regardless: the strongest depletion evidence there is.
- **A node that received only levels does not train**: `RegionBelief.has_composition` (evidence of its own, structural
  certainty, or a composition row received, a limit or not) selects. Levels, ceilings and cube rows are bounds. An
  intron's abundance row is evidence of its own: its count against the measured background, two-sided wherever the
  background holds.
- **The exons have a law of their own.** Probes are laid on exons, so in a captured library how much gDNA one holds is
  another matter than how much an intron does, and one curve for both read the captured exons' gDNA as improbable and
  the introns' as captured. The exons' law starts from the law of everything else and leaves it only where the exons'
  own gDNA cannot lie there (`landscape._render`, `every`). An exon trains it as far as something other than the law
  shows how much gDNA it holds (`calibrate._SweepInputs.known`): in full by a count, where no spliced molecule certifies
  RNA in it, its missing splices' or that of a neighbour whose composition it receives; and by strands, its own or a
  neighbour's, as far as they keep their information (§5.2). Without strands the gDNA of an exon whose RNA is certified
  is only what the law itself left there, so the exon would confirm the law and does not train it. An exon without a
  fragment holds no gDNA and trains with them. The exons that train it are weighed against all exons (below), so a few
  that show little do not make a law for all. ψ reads an exon by the exons' law, everything else by the other, and a
  boundary where the two meet by both at even odds, for a fragment that crosses there lies in both
  (`DensityLandscape.curves`).
- **How far the exons have that law** (`EQUATIONS.md` §7.4, §7.5, §9i). Where strands show little few exons' gDNA is
  known, and where nobody captured the library some of those hold RNA that the aligner misplaced: nineteen of them, on
  STAR's alignments of the 5 % ladder library, made a mode of the law, and it gave exons with much RNA to gDNA. Whether
  exons hold gDNA at a level of their own is whether the library was captured. So the exons are read by the mixture of
  two laws, their own, and that of what holds gDNA in any library, the regions off the exons and the genes' edges. The
  first counts at what the strands keep and for the rest at that chance, `c` (`_SweepInputs.capture_weight`), times the
  exons whose gDNA is known, and the second at what is left, times all exons. It moves by degrees and has no number of
  its own. *Its price* is some false gDNA in a library that nobody captured and that keeps its strands in part, up to
  0.3 % of the RNA of a small one. At `c` alone that is gone, and more of the gDNA of real captured libraries is read as
  RNA (EQUATIONS §9i).
- **One chance carries capture through a library without strands.** `c` is the chance that the library's exons are
  raised (`calibrate._exons_raised`). It follows from what a probe does. A probe on an exon pulls whole fragments, so
  what it catches reaches out of the exon on both sides, and a fragment wholly in the intron beside it cannot have
  touched it. What else crosses the end of an exon, RNA that keeps its introns above all, also lies in the introns, so
  an exon counts only as far as what lies on either side of it holds the background alone. An intron that has little
  room is empty whatever RNA keeps it, so an end shows no more for a probe than the emptiness beyond it shows against
  what goes on across the end. And an end that holds less than its introns foretell is no evidence. Beside splices some
  of the RNA runs on into the intron, so an exon counts by the part of what crosses its ends that as many as are spliced
  there do not account for. No splice, seen or missing, takes an exon out. A gene's outer exons count as the others do
  and nothing is asked of them, for panels avoid them (the owner, 2026-12-28), and no strand is needed. No exon is
  decided on, and a gene is one piece of evidence however many exons it has, together with those that no intergenic
  region parts from it: it weighs by how much likelier its counts are if any share of its exons is raised than if none
  is. `c` is the chance that all genes give together. Which exons are read is the annotation's alone, so no fragment
  brings a gene in or takes it out. `c` is the mean over what the fragments between the genes leave unknown of the
  background's rate, at fifteen equally likely values of it, all of them read (EQUATIONS §7.4), so where there are few
  such fragments one more does not decide. Where strands are kept they distinguish the two things that raise an exon: gDNA lies
  on both strands, and RNA that the annotation lacks on one. A few genes are then enough, where it takes one to four in
  a hundred without strands, the fewer the more genes there are. The strands of one gene count at eight to one at most,
  so one gene never shows capture by itself, in a genome or in an annotation of a few genes. And captured gDNA stands at
  one level, RNA at one of its own in each gene, any as likely as another. So the genes that gDNA raises show capture
  together, also where RNA raises more of them and higher. `c` weighs what a locked object above the background counts
  for (§5.3) and, beside what the strands keep, all that §5.2 names. So a library without strands goes from one reading
  to the other by degrees.
  - *Settled on real reads.* Of 40 real captured libraries, most of them of archived tissue, the rule recognises 36. The
    four that it misses are RNA of cell lines with about 1 % gDNA. Seven other rules were refused. The genes' edges held
    against the space between genes do best of all on simulated genomes, whose RNA ends where the annotation ends. But
    the public annotations of yeast and of bacteria hold coding sequences alone, and every expressed gene has RNA past
    them: of three public *E. coli* libraries nearly all of the RNA of two is called gDNA (`TRAPS:
    a-genome-we-drew-ends-where-its-annotation-ends`). To ask that the boundaries with introns be raised as well misses
    every panel that leaves the genes' outer ends alone. To decide on each exon misses every library that holds a
    fragment or two on each, as an exome of archived tissue does. To add up all exons, also those whose introns are
    filled, takes the amplified RNA of single cells for capture (`TRAPS: fragments-of-one-molecule-are-one-witness`).
    Where only exons without a splice are read one spliced pair takes an exon out, and 24 of the 40 are recognised.
    Where only exons that hold a fragment are read, each by itself, one pair brings an exon in, one gene of many exons
    decides for a library, and 32 are. Where every empty intron is evidence, whatever room it has, 39 are. But then
    uncaptured whole-genome DNA of species with short introns, nuclear RNA and tumour RNA read with a sparse annotation
    pass for captured.
  - *A few genes do not stand for a genome.* All genes of the annotation count, however few have an intron (EQUATIONS
    §7.4). So an intron written into one or two expressed genes of the public *E. coli* annotation turns no RNA of the
    others to gDNA. And RNA that is not spliced fills such an intron as it crosses the exon's end, so the exon is not
    raised. The missing splices are still evidence against the RNA of those genes themselves.
  - *Refused on measurement.* To train on the genes' edges in every library: probes raise an edge less than the exon
    beside it, and in the ladder's captured libraries without strands gene error goes from 694,149 to 832,610 fragments,
    on STAR's alignments from 821,636 to 976,668. To read the exons of an uncaptured library by the intergenic
    background's law, with one chance in a hundred of any density, as introns are read: too generous for exons, which
    hold most of the RNA. On STAR's alignments of the uncaptured ladder libraries without strands gene error goes from
    98,035 to 128,620 fragments, and in K562 without added DNA the gDNA from 27,018 to 75,044. To weigh the reader's own
    evidence of capture by `c` too, and not only what RNA shows for capture (statement 7 of §7.2): on small simulated
    captured libraries without strands half of the RNA is then lost in 15 of 445 instead of 6, and on real uncaptured
    ones it moves less than one fragment in a hundred.
- **What the law never rules out.** One object of complete ignorance is added to each law, among all objects of the
  library that have room for a fragment and not among the few that train it (`EQUATIONS.md` §9i). Counted among those
  that train it, a handful of exons could make any density a likely one, and genes with much RNA went to gDNA whole.
- **What training on the exons costs.** Highly expressed exons are assigned a little gDNA that their strands cannot rule
  out, and it trains the law to give exons more gDNA than they hold: a stranded library without gDNA is assigned a few
  thousand fragments of it (`EQUATIONS.md` §9i). Weak strands train every fit as far as they keep their information
  (§5.2), at 51 % next to nothing. Trained on in full they give a simulated captured library of 5 % gDNA that keeps the
  strand of 51 % of its fragments 47,569 fragments of false gDNA, where one that keeps none has 22,928. *Refused on
  measurement*, on simulated libraries. A composition or missing splices trained on from the second fit on alone: over
  nineteen captured libraries without strands at 50 to 100 % gDNA gene error is 4,278,535 fragments with that wait and
  3,911,576 without it, and with strands, over 257 small captured panels, it moves by 3,860 ± 3,140. The strands, too,
  read only from the second fit on: it takes some 2,500 of those few thousand off a library of 10 million, and nothing
  off its genes' error. But over the same 257 panels it costs 1,001,994 ± 379,862 fragments of gene error and 6,783,249
  ± 1,775,105 of transcript error, for captured exons read once by the introns' law are not read as captured again.
  Fitting the law in one step from the likelihood that every exon's own strands and splices give each density: no gain
  with strands, and without them the genes' error on the ladder's captured libraries goes to 2.91 million, for no
  neighbour's evidence enters it. Widening each count by its error: no change.
- **The location floor**: a slot trains only where its `log f_g` is known to within 1 nat, by the middle half of its
  posterior (`CONSTANTS.landscape.located_var`, the one-fragment wall through `Var(log c) = 1/c`). What it then counts
  for is a continuous weight, by the width of the posterior's central 95 % (`landscape._reliability`), so a region that
  may hold no gDNA after all trains, but at little weight. The variance as a moment, which 0.8.3 used for both, left out
  the captured exons of libraries without strands: a chance of 2 % that such an exon is uncaptured, 7 nats lower,
  already makes it 1. On six captured libraries without strands at 1 % gDNA it costs up to 541,175 fragments of gene
  error (`EQUATIONS.md` §9g). *What the weight costs.* It keeps nearly unstranded libraries of RNA alone from being
  assigned gDNA they do not hold, up to 169,944 fragments without it, and in captured libraries at 0.1 to 1 % gDNA it
  gives the captured exons less weight in the training: over sixteen of them 251,769 more fragments of transcript error,
  and 11,312 of gene error.
- **The grid spans every slot the prior is read at** (`fit_landscape(domain=…)`), so the training cut never moves
  the axis; a location-free kernel is placed by the previous refit's landscape (`landscape._render`), a counted
  one keeps its own location.

A provisional allocation is not an observed origin: no first landscape trains on intronic observations as known gDNA.
In a weakly stranded library nascent RNA assigned to gDNA can become the bulk (issue #24); the
prior's double entry into ψ is issue #21.

### 7.2 The capture efficiencies

**Capture belongs to probes, not to genes or exons** (the owner, 2026-12-22). A probe set may tile a small gene, put one
probe on a gene of a hundred exons, probe some of a gene's exons and not the others, or reach into introns and across
junctions. Rigel does not see where the probes are. What holds for every design is that a probe captures fragments, and a
fragment has a length: a probe acts on every fragment that can hold it, and on no other. So capture is read for each
region and boundary, from the gDNA within a fragment of it. Immediate neighbours that one fragment can overlap share the
same capture (the owner, 2026-12-25). Beyond that no gene is taken to be captured as a whole: how often two of its exons
are captured alike is estimated from each library (statement 5). Whether the readings are capture at all, and how its RNA
was captured, the library shows itself (statement 7). Capture is a spectrum, and no enrichment is the limit where every
efficiency is 1.

**Capture inference is probe-free** (owner reaffirmed 2026-11-11): Rigel learns enrichment from the reads and
annotation; it must not depend on a bait-sequence file, probe coordinates or panel-design metadata. Probe designs
used to construct validation truth do not become inputs to the production estimator.

gDNA is one physical template before capture, so an object's gDNA density after capture, over the density of the
uncaptured background, is its capture efficiency. The reader (`capture_efficiency.fit_capture_reading`) runs once after
calibration's final sweep, on its counts and never back into them. It is seven statements (`EQUATIONS.md` §11, §11b):

1. **The background is the solve's own**: the gDNA law of the intergenic regions, with its scatter. It is not fitted a
   second time among the exons. Every reference sequence is read against its own intergenic regions
   (`gdna_density.reference_rates`), because a cell holds thousands of mitochondrial genomes, whose genes would otherwise
   be read as captured.
2. **An object is read with what its fragments can reach.** Its surroundings are the objects whose fragments can hold the
   same exon base as its own, each weighted by how much of that base the two share, under the library's own gDNA length
   law. A 40-base exon is read with what lies within a fragment of it. The level at which it is captured is never read
   from an exon two fragments away, in the same gene or not.
3. **The weight of the surroundings is estimated.** Six numbers are fitted to each library by maximum likelihood over
   its own objects: the level of capture, how far it varies between places, how much of that an object has in common with
   its surroundings, how often an object is captured as its surroundings are, the share of places that are captured, and
   how many exon bases a fragment needs for full capture. None is set by hand. An object whose fragments can hold no exon
   base, such as an intron away from its exons, does not enter the fit. It is read by itself, and is taken to be captured
   with the chance `calibration.intron_departure_prior`, 0.01.
   - *They are fitted to the gDNA as it is assigned, in a library that keeps its strands.* They describe a population of
     places, and the solve's errors are not spread over it alike: an exon without a fragment is known to hold no gDNA,
     while the count of one that holds some is the less certain the more RNA lies on it. Weighed by those errors, a
     library whose exons are all captured alike looked like one where some are and some are not. An assigned count is a
     part of an object's fragments, and where it is no whole number it is one of the two beside it, as often as their
     mean requires.
   - *In a library without strands the errors count.* A count under RNA is a guess there, and only its error shows it.
     Without them a library with no gDNA at all read capture on every exon.
4. **The reading is the posterior median**, so an object more likely uncaptured than not reads exactly 1. An exon whose
   strands distinguish gDNA from RNA is read by them as far as the library keeps them: how likely its two columns are at
   every number of its fragments that may be gDNA, against the level expected from what surrounds it. What surrounds it is
   read by its own strands first, and is weighted by how well they determine its gDNA. The rest, and an exon whose strands
   show nothing, is read by its own count as far as that shows capture by itself, and as far as only its neighbours show
   it at the level that they lead to expect. Each reading is a power by its part. An object off the exons is read by its
   own count and what surrounds it, each at the precision with which the solve knows it.
   - *Why by parts*. *Refused*: an exon or an edge whose strands show nothing, as where genes of both strands lie, read
     at what surrounds it until its own count's chance passes one half, and by that count from there on. On a simulated
     panel of 50 genes with 5 % DNA a background lower by two parts in 100,000 then takes the reading of one such edge
     from 60 to 27, the evidence of the RNA from 7.5 to 3.3 nats and gene error from 8,400 to 15,763 of two million
     fragments. By parts it is 8,499 and 8,463. With twenty read pairs left out, eight times over, the genes move by 123
     fragments at most, by 8,936 with the switch, and by some 40,000 where the library is drawn again. Over 39 other
     panels, with 1 % of their read pairs left out twice, the genes move by 243,557 fragments together, for 285,631 with
     the switch.
   - *One step is left*, the median's own at a chance of one half. It shows where few exons decide. A simulated panel of
     20 genes with one probe each and 0.3 % DNA is at the edge of being recognised, and an exon with 13,622 of its two
     million fragments has a chance of 0.41 to 0.55. With twenty read pairs left out, 32 times over, its genes move by
     4,000 fragments in the median and in four of the 32 by 23,000 to 30,000. Most of that is not this step, which moves
     them by 400 to 9,900, but the library's chance of capture, which goes from 0.05 to 0.35 there. Drawing it again
     moves them by 16,000.
   - *It is kept for what the others cost.* The mean on the scale of the log, the level to the power of the chance `p`,
     has no step. Over 70 simulated panels of ten million fragments it raises gene error from 9,403,862 fragments to
     9,920,523 and transcript error from 122,871,679 to 136,371,951 (both with the first form of statement 7 alone). The
     mean over the middle half of what an object may be, the level to the power `2p − ½` held between 0 and 1, has none
     either. It raises them from 9,314,665 to 9,530,070 and from 123,352,759 to 126,094,290.
   - *Why the surroundings enter there too.* Read by its strands against the range of all the library's levels alone, an
     exon depends on that range. On 50-gene panels one gene of which is captured thirtyfold more than the rest, the
     range grew so wide that on every highly expressed exon stray RNA was read as gDNA.
   - *Why by their strands and not by what is assigned to them.* RNA of the other strand is assigned to gDNA on an exon
     and on its neighbours alike. Read by their assigned counts, the neighbours confirm the error: over 257 small
     captured panels with strands that costs 902,284 ± 172,622 fragments of gene error and 13,974,302 ± 2,226,372 of
     transcript error. By their strands the same rule gains 75,477 of gene and 616,385 of transcript error over 58
     captured libraries of other designs, with strands.
   - *What it cannot do.* On an amplified segment every exon by itself is explained better by RNA of the other strand
     than by ten times the gDNA of a captured place, and so its neighbours count for little. Such a segment is read too
     low.
5. **Whether an exon is captured is inferred jointly with the exons beside it.** Much RNA masks an exon's gDNA. The solve
   presumes most exons to be uncaptured, so under much RNA it assigns next to no gDNA whatever lies there, and that count
   is its prior and not evidence. So an exon's own evidence is that of its assigned count or that of its strands,
   whichever supports capture more. The rest comes along the RNA, from its own edges and, across every splice that RNA is
   seen to cross, from the edge at the splice's other end.
   - What a fragment reaches is captured alike. An exon and its edge are one as far as a fragment inside the exon shares
     bases with one that crosses the edge: for certain where the exon is too short to hold a fragment, by half where it is
     twice a fragment's length, and by a twelfth where it is eight times a fragment's length.
   - Beyond that no design is assumed. How often an exon and an edge out of its fragments' reach are captured alike is
     estimated from each library, and so, separately, is how often the two edges that a splice joins are: nearly always
     where every exon is tiled, seldom with one probe a gene. So a probe on one exon of a gene is no evidence for the
     others.
   - A fragment is counted once, as in the fit. One that crosses several edges counts at each by the share that is that
     edge's, so an exon's evidence does not depend on how many transcripts end inside it.
   - *What it cannot do.* It is too certain of an exon without evidence of its own between captured ones, because it takes
     its neighbours for independent evidence. Where in a long exon the probe lies it cannot know: an untranslated tail
     that the panel leaves out is read at the library's level where only its neighbours show the capture. In an unstranded
     library an exon with much RNA carries no evidence at all.
6. **RNA of a strand without a gene is not gDNA** (`other_strand`). The solve assigns to gDNA whatever lies against an
   object's one annotated strand (§5.3), unannotated RNA included, and a deep library of total RNA holds some on 11 % of
   its exon bases. gDNA lies on both strands and that RNA on one. So the reader fits how many of the exons that look
   captured hold such RNA, and the evidence of an exon's strands for its gDNA allows for it: in the level it is read at,
   and in the evidence for its own capture and for that of its neighbours. What calibration assigns to gDNA stays so. An
   intron away from the exons is not corrected: one that holds such RNA is read by its assigned count, up to 58 times too
   high in one simulated library, which moves the lengths of the nascent spans over it and moved no count.
7. **Two kinds of evidence show whether the library was captured and how its RNA was, and nothing is decided**
   (`EQUATIONS.md` §7.4, §11). The one is that of the exons, the other that of the library's own spliced RNA. The two
   are added up, and the sum is a chance. No limit is set on the chance. No gene shows capture by itself, but near even
   odds one more or less can turn the answer (`EQUATIONS.md` §7.4). For given readings only the slope along the
   transcripts can still move the evidence by a step, by 0.5 nats in one of 48 series of simulated libraries, whose
   libraries have three genes, and by 0.4 in the others. The readings have a step of their own (statement 4), and the
   level, the slope and the unevenness are fitted anew without a gene.
   - *The exons.* Where probes caught gDNA more fragments cross both ends of an exon than the introns of its gene
     foretell (§7.1). But the exons can be raised in a captured library whose gDNA readings are worth nothing, because
     it holds next to no gDNA. So raised exons are evidence for the readings at four to one and no more. That number
     stands on two even odds that no library can show (`EQUATIONS.md` §11), and so do the odds within a gene of another
     kind. `ROADMAP.md`, *Chosen numbers that are left*, holds what they move. Where no exon lies beside an intron the
     exons show nothing, their chance is 0.001 at most, and the RNA alone can show capture.
   - *RNA that follows no reading refutes them at two to one and no more.* A panel of a whole exome covers its genes
     evenly, and in archived tissue most exons hold a fragment of gDNA or none. The readings then differ within a gene
     by chance, and RNA follows no chance. At any odds that refused the capture of every such library.
   - *RNA is compared with RNA only where exactly the same transcripts lie* (the owner, 2026-12-26). Elsewhere two
     amounts differ by the transcripts, whatever capture did. Two junctions that the same annotated transcripts use are
     such places: their spliced counts are RNA, the isoforms' amounts cancel, and what is left is counting, the
     unevenness of the library, which is integrated out, the drift of coverage along the transcripts, which is measured
     and allowed for, and capture. The nearer two places lie the more alike they are, so only neighbours are compared. A
     junction with a neighbour on either side counts by half with each, whatever that holds, so that every junction
     counts for one and neither end of the genome decides which are compared.
   - *What the transcripts' amounts can explain is no evidence.* A transcript that ends within a fragment of a junction
     shows it less often than the others do, and there the amounts do not cancel. In a fifth of the pairs of a real
     library the expected ratio is known only within a range. RNA left alone and RNA that was captured are then compared
     at the amounts that tell them apart least. So an unexpressed isoform is no evidence, for capture or against it, and
     a pair counts only as far as gDNA's readings differ by more than the transcripts do.
   - *What the RNA can show.* It was left alone; or it was captured as gDNA was, but for differences among captured places
     that are the readings' errors; or it was captured in part, as where RNA that met no probe was mixed in. Readings that
     RNA refutes are no capture.
   - *What one gene can show is bounded.* A reading can be wrong, as where a captured exon holds no gDNA by chance, and
     a gene can hold RNA that the annotation does not describe. So the pairs of one gene are weighed together, a share
     of the genes may be misread, and another share may differ for reasons of their own, as often against the readings
     as with them. Both shares are the library's. It follows that one gene by itself is evidence at a few to one, for
     capture at six to one at most, whatever it holds and however many sets of transcripts it has. Beside many genes
     whose readings hold no contrast one that follows counts for more, for 360 to 1 beside 100 (`EQUATIONS.md` §11).
     That is no statement on where the probes lie: a gene of which one part was captured follows its readings too. Were
     each pair weighed by itself, one misread gene with a million fragments would refute the other 2,500 pairs of
     junctions of an exome panel, and one deep gene would decide for a panel of ten.
   - *One chance for gDNA and RNA.* They were in one tube. gDNA's efficiencies are its readings raised to the chance that
     they are capture, and RNA's start from there.
   - *What RNA takes.* At the part of the genes whose RNA follows the readings RNA shares gDNA's contrast between
     captured places and uncaptured ones, and of the differences among captured places it takes the part that it
     follows. That holds as far as it explains the RNA better than having been left alone. For the rest RNA takes one
     share of the logarithm of every efficiency. So what RNA takes rises with the part of it that was captured. It moves
     by degrees with the draw of the reads. And it depends on their number, for readings of few fragments are more often
     wrong (`EQUATIONS.md` §11 has by how much).
   - *How far RNA's evidence for capture counts.* A reading rests on the gDNA that the solve assigned. Strands measure
     that gDNA under RNA. Without them it is what the solve left over from the RNA, and RNA follows a reading that was
     made from it whether or not the library was captured. So RNA's evidence for capture counts for the part of a
     reading that is a measurement, `w = i + (1 − i)·c`: `i` the part of its information that a fragment's strand keeps
     (§5.2), `c` the chance that the exons are raised (§7.1), which needs no strand. RNA's evidence against capture
     counts in full, up to its bound of two to one. The readings are taken in full: the chance is the only power on
     them. On real captured RNA with its strands removed `c` is 1.00 from 2 % of captured DNA on, the least that was
     tried.
   - *Where each goes.* The transcripts' lengths, the junction cap and a multimapper's places read RNA's. The locus gDNA
     length and its prior read gDNA's own. An unspliced fragment lies at one place for both, and there gDNA's term
     carries the ratio of the two.
   - *What it shows on real reads.* In two graded series of real reads, captured RNA in uncaptured RNA of the same pool,
     the chance is next to nothing without captured RNA, and rises between 10 and 20 % of it (below). RNA then gets the
     more of the logarithm of gDNA's level the larger the captured part is, and nearly all where all of it was captured
     (`EQUATIONS.md` §11).
   - *Refused: a share as the limit.* That is, the readings applied to gDNA and RNA alike, whole where capture is
     estimated to explain more than a third of the exons' fragments and not at all below, or rising between one and two
     thirds. The owner called the third an arbitrary number and a cliff (2026-12-26), and it is both. A library near the
     limit changes its course with the draw of its reads, and the estimate itself compares places whose transcripts
     differ.
   - *How steep the chance can be.* It has no limit, but the evidence of the exons has (above). In the two graded series
     it is 0.0002 and 0.002 at 10 % captured RNA, 0.98 and 0.81 at 15 % and 0.99 or more from 20 % on. So two draws of a
     library that lies there can go different ways. That moves the genes less than the draw itself does: over real
     mixtures of which 17 % was captured two such draws lie 51,518 fragments apart at the genes, in the median, the
     copies of the ribosomal repeat counted as one, and sampling alone makes 48,862 of that.
   - *Refused on measurement: how the pairs are weighed.* In this table and the two below, both numbers of a row are of
     one build, that on which the form was tried.

     | Instead | What it did |
     |---|---|
     | one likelihood for all pairs | 4 of 16 panels that cover every gene were read as uncaptured, by one to six misread genes of some 2,500 pairs |
     | misread sets, but none that differ for reasons of their own | uncaptured libraries got 20 to 62 nats for capture |
     | those with an unevenness of their own, but not as often against the readings as with them | simulated uncaptured genomes of 20,000 pairs, a tenth of whose genes the annotation describes badly, got up to 42 nats |
     | the same for RNA that was left alone only | nothing bounds what coincidences can show against capture |
     | the density of RNA's share, which vanishes at 0, for RNA that was left alone as well | at a share of 0 the two expect the same, and it cancelled there. A simulated library of 20 million pairs without gDNA was read as captured at a chance of 0.75. The more genes the annotation describes badly, the less the others could refute |
     | every neighbour a pair at full weight, so that a junction counts for two | beside the RNA of 19 real uncaptured libraries invented readings got up to 5.8 nats for capture, and some in 8 of 425 tries. At half weight, as above, none gets any |
     | the pairs of one set of transcripts weighed together, and not those of one gene | one gene with ten sets showed capture at 12 nats, a chance of 0.9998 |
     | the sum of the transcripts' shares for their ratio, where the ratios differ | twenty genes whose second isoform holds no RNA and ends 20 bases behind the last junction showed capture at 24.8 nats, and 14,954 of 56,040 fragments went to the isoforms without RNA, where 0 to 439 do over the draws |
     | the best amounts of the transcripts for either hypothesis | five draws of the same library got 1.2 to 5.5 nats for capture: where the one expressed isoform lies at an end of the range, the hypothesis that moves the range over it fits it for nothing |
     | only pairs whose ratios are the same in all of the transcripts, to one part in a hundred | a fifth of the pairs goes, and with it the evidence: a real mixture with 30 % captured RNA in half DNA had a chance of 0.03, for 1.00 |
     | a slope of coverage that is fitted by likelihood under either hypothesis | the evidence of 880 libraries is the same to 0.44 nats in 95 of 100 and no chance moves by more than 0.08, but it takes three more rules so that no gene sets the slope, and up to four times the time |
     | no slope of coverage | readings that were made from RNA rise with it towards the tail, and RNA follows them: of 20 uncaptured real libraries thinned so, five get a chance of capture above 0.1 and one of these 0.95 (`EQUATIONS.md` §11 has them with the slope). The first of the two forms by itself does without it |

   - *Refused on measurement: what RNA takes.*

     | Instead | What it did |
     |---|---|
     | nothing, in any library | archived exomes are steadier: with 10 % DNA added in three draws the genes of a lymphoma are off by 39,321 to 39,833 fragments, for 55,640 to 93,391 (real). But the benchmark's captured libraries with strands are off by 237,276 and 320,120 at 5 and 50 % gDNA, for 75,123 and 64,747. And the genes of captured reference RNA, over the lengths that the EM used, lie more than twofold off the uncaptured RNA of the same pool in 35 of 100 cases, for 19 (real) |
     | what gDNA has, in every library | the genes of the same lymphoma are off by 163,414 to 165,795 fragments with 10 % DNA added (real) |
     | as much as the evidence exceeds its own scatter over the genes | the exomes are steady (37,421 to 38,033) and the benchmark is unchanged. But RNA that piles up on an exon then passes for gDNA: one pair more at an exon's end moves 21,273 of 94,470 fragments, for 3,179, and 18 of 39 libraries of the test chromosome get worse |
     | a level of its own, read off the sets that follow | two sequencing runs of one real captured RNA library without DNA, at the size of a genome, differed by 4,040,178 transcript fragments, for 998,559, and by 586,970 without any correction |
     | capture as gDNA's alone, no second form | genes of 34 real mixtures were off by 1,200,888 fragments, for 952,895. With the part `a·(2 − a)` of the logarithm in its place these are level, but captured panels of ten million fragments are recognised less: in two of 29 the chance of capture falls from 1.00 and 0.94 to 0.02 and 0.65, and their gene error rises from 813,376 fragments to 2,642,597 |
     | the same, but only the part of the genes that follow of the level's logarithm | transcript error over 50 simulated libraries of captured probe designs was 75,156,531 fragments, for 70,820,412 |
     | one share of every logarithm alone, no first form | transcript error on the benchmark's stranded captured libraries was 4,268,152 fragments and gene error 1,068,497, for 4,166,215 and 939,911 |
     | the two forms weighed against each other | a few nats for the share lower the captured level, and over 257 small captured panels with strands transcript error rises by 16,172,778 fragments |
     | the gene's own level, and only differences within the gene by the share | where the readings are false so are the levels: over 60 uncaptured libraries with next to no gDNA gene error rose from 879,664 fragments to 3,358,748 |
     | no point at which RNA follows none of the differences among captured places | RNA does not follow errors, and that counted against capture, the more the deeper the library: over 16 panels that cover their genes evenly gene error was 296,237 fragments without the point and 23,823 with it |

   - *Refused on measurement: what shows capture.*

     | Instead | What it did |
     |---|---|
     | gDNA's readings trusted wherever strands are kept | in uncaptured K562 RNA a few places hold RNA that is read as gDNA at up to 10,000 times the background; over 16 mixtures the genes were off by 722,946 fragments, for 130,732 |
     | a chance for gDNA and another for RNA | unspliced RNA that piles up on captured exons goes to gDNA: over 119 small simulated panels gene error was 4,722,486 fragments, for 4,183,113 |
     | raised boundaries of either kind as evidence | transcript error on the benchmark's uncaptured stranded libraries rose from 1,059,766 fragments to 1,223,175 |
     | raised boundaries of both kinds at their own odds | they overrule RNA that refutes capture: 35 of 122 uncaptured simulated libraries were read as captured |
     | RNA's evidence for capture in full without strands | RNA follows readings that were made from it: a public library of fission yeast without its strands and one of *Arabidopsis*, never captured, were read as captured |
     | the trust in a reading as a power on it | a captured library with weak strands keeps small enrichments although RNA has shown capture: gene error over eight such real libraries was 771,590 fragments, for 492,899 |
     | the boundaries by their counts in every library | over 56 simulated panels that cover their genes evenly gene error was 861,540 fragments, for 419,309 by the strands |
     | RNA taken to follow wherever the boundaries alone show capture | RNA of the other strand raises both kinds too: over 26 uncaptured simulated libraries with strands gene error rose by 495,244 fragments |
     | how often an exon and its end are captured alike | it is as sure of RNA without any DNA as of captured DNA |
     | the estimated share of the RNA that capture added, without a band | over 38 uncaptured libraries with strands and next to no gDNA gene error rose from 588,858 fragments to 2,529,945 |
     | regions and boundaries compared too | their unspliced fragments may be gDNA, and how many are is the question |
     | a power of its own for the exons that the same transcripts use, the nearer to 1 the fewer spliced fragments lie there, where strands are kept | a gene of one exon has no splice however much RNA it holds. And the gDNA of a locus is one count: what the readings of some exons draw, its other places lack. Over six real captured mixtures whose DNA is known read by read 418,063 of 4.9 million DNA pairs were counted as RNA, for 398,822, and 774,250 of the libraries' own pairs as gDNA, for 800,977 |
     | at each place the chance of capture given what the place itself holds, with the library's as the prior | a place that holds RNA which the annotation lacks is as certain as one that holds gDNA: uncaptured K562 RNA with 1 % DNA (real) had a gene error of 187,757 fragments, for 4,408, near-identical genes as one. By the strands alone such libraries stay as they are, but one gene of 60 exons moved 7,792 fragments of the others in a simulated library of 500 genes |
     | the exons held to four to one only as far as strands are lost, for RNA does not pass for gDNA on both strands | the chance is 1 for 0.67 in archived tissue. Over the six mixtures 20,334 fewer DNA pairs were counted as annotated RNA and 50,676 more as nascent RNA, and 780,055 of the libraries' own pairs as gDNA, for 800,977 |

   - *What it cannot do.* RNA without two neighbouring junctions of the same transcripts is uninformative. A panel of a
     few genes has few of them, and each by itself counts at a few to one. Of 119 simulated panels that cover 5 to 50
     genes evenly 82 are read as captured and 37 as uncaptured, among them all 16 of five genes. Gene error over all of
     them is 4,109,695 fragments and transcript error 19,050,194, for 5,187,267 and 34,875,895 in 0.8.3. To read each
     gene by itself would need the capture status of a gene, which no gene has: probes have it.
   - `gdna_capture_saturation` is the median efficiency of the RNA that capture is estimated to have added, by gDNA's
     efficiencies, the gene with the most fragments weighing as the next. `summary.json` holds the chance, each kind of
     evidence and the shares (`capture_response`).

**The warning on an unstranded captured library** (`CaptureResponse.unstranded`; `EQUATIONS.md` §7.4). Without strands,
the gDNA of a captured unexpressed exon looks like RNA. Only the splices that are missing beside it (§5.4) and the
density of its gDNA (§7.1) distinguish the two, both in part, so the split can be far off in either direction. Rigel
warns where the chance that gDNA's readings are capture, times the part of its information that a strand loses, is above
one half. Where the exons show nothing it is next to 0 in a library without strands, whatever the reader reads. What
they show without strands is a share, never a count: a count fires on any whole genome, because some boundaries are
always raised (`TRAPS: a-count-is-not-a-rate`). The exons' own chance carries capture through the solve of such a
library (§7.1). The warning changes no number (accepted by the owner, 2026-12-26).

**The rulings the reader is held to.**

- **The decision is per object** (the owner, 2026-12-07): whether capture is read belongs to each exon, transcript or
  gene, never to a locus and never to a global on/off for the library, which misses panels of 10 to 50 genes and scarce
  targets. The gDNA within a fragment of an object counts beside its own, and a gene is no unit of capture (2026-12-22).
- **A detector for the library is acceptable where capture has to be learned from the data alone** (the owner,
  2026-12-26), as long as capture stays on a continuum, with a smooth transition that the evidence drives, judged on
  real data and on panels of very different design. A fixed share of the RNA as its limit was refused by the owner the
  same day: "The arbitrary 33% cutoff … violates the principles upon which Rigel was developed." Statement 7 has no such
  share. It has another limit, in the evidence of the exons, which counts for four to one at most. A mode that is given
  the probe panel is being developed apart from this one.
- **The ship bar** (the owner, 2026-12-10): no catastrophic failure on any kind of library. With no gDNA, or very
  little, transcripts under capture may be wrong and genes must hold. The reader does not have to be perfect; it has
  to be simple and robust.
- **Accuracy is reported in fragments** (the owner, 2026-12-10; §0b).

**What it buys.** Release 0.8.3 read every object alone, against two regimes fitted to the whole library behind a library
test. Ten million fragments a library, stranded and captured, the whole of 0.9.0 against 0.8.3 on the same alignments
(absolute error in fragments; 120-base probes):

| probe design | gDNA | gene error | transcript error |
|---|---:|---:|---:|
| Every exon tiled | 1 % | 69,453 → 57,116 | 755,944 → 476,883 |
|  | 5 % | 58,499 → 53,771 | 501,072 → 401,091 |
|  | 50 % | 49,977 → 41,991 | 222,998 → 196,524 |
| One probe a gene | 1 % | 420,358 → 453,765 | 2,569,252 → 3,112,188 |
|  | 5 % | 302,569 → 156,863 | 1,531,033 → 1,671,387 |
|  | 50 % | 147,649 → 99,926 | 711,202 → 889,155 |
| Probes placed anywhere | 1 % | 163,894 → 118,306 | 2,184,099 → 1,984,694 |
|  | 5 % | 121,902 → 100,886 | 1,388,717 → 1,437,444 |
|  | 50 % | 106,615 → 83,154 | 757,512 → 701,537 |
| Whole exons drawn at random | 1 % | 74,188 → 45,942 | 1,352,663 → 1,203,693 |
|  | 5 % | 52,171 → 32,215 | 868,414 → 825,364 |
|  | 50 % | 54,174 → 42,582 | 503,546 → 418,865 |

The sets that decided between the reader's forms, all simulated, each summed over its libraries within one stratum and
never across strata. Genes are counted one by one, also those that are nearly identical:

| stratum | libraries | how many | gene error, 0.8.3 → 0.9.0 | transcript error, 0.8.3 → 0.9.0 |
|---|---|---:|---:|---:|
| With strands, not captured | small, 0.2 to 10 million fragments | 38 | 588,403 → 320,841 | 5,181,189 → 2,173,783 |
|  | ten million fragments, 50 to 100 % gDNA | 8 | 65,461 → 68,011 | 351,739 → 338,734 |
|  | strands kept in 90 % of the fragments | 4 | 76,523 → 78,952 | 508,469 → 432,308 |
|  | 0.3 to 20 million fragments, no gDNA or 0.1 % at most | 38 | 864,718 → 475,185 | 7,894,893 → 3,736,253 |
|  | simulated yeast, 0 to 95 % gDNA | 5 | 82,150 → 68,455 | 82,150 → 68,455 |
| Without strands, not captured | small, 0.2 to 10 million fragments | 14 | 100,457 → 97,503 | 853,808 → 823,172 |
|  | ten million fragments, 50 to 100 % gDNA | 7 | 102,757 → 88,226 | 409,512 → 387,467 |
|  | strands kept in 55 to 75 % of the fragments | 12 | 251,585 → 250,628 | 1,565,344 → 1,327,190 |
|  | 0.3 to 20 million fragments, no gDNA or 0.1 % at most | 26 | 577,450 → 402,966 | 2,453,005 → 2,346,237 |
|  | small, made without strands | 20 | 624,250 → 162,185 | 2,156,083 → 1,195,688 |
|  | simulated yeast, 0 to 95 % gDNA | 5 | 247,947 → 142,840 | 247,947 → 142,840 |
| With strands, captured | 13 probe designs, 0 to 50 % gDNA, 40 of ten million fragments and ten of 1.17 million | 50 | 7,387,312 → 6,482,861 | 73,712,136 → 70,762,110 |
|  | small, 0.2 to 10 million fragments, panels of one gene to all | 640 | 37,194,356 → 31,270,402 | 329,143,789 → 234,756,678 |
|  | ten million fragments, 50 to 100 % gDNA | 25 | 740,317 → 882,737 | 2,118,113 → 2,226,856 |
|  | strands kept in 90 % of the fragments | 4 | 573,991 → 516,234 | 2,657,844 → 2,096,912 |
|  | simulated yeast, 0 to 95 % gDNA | 5 | 93,224 → 103,233 | 93,224 → 103,233 |
| Without strands, captured (unsupported) | small, 0.2 to 10 million fragments, panels of 50 to 2,000 genes | 52 | 5,660,708 → 3,729,748 | 24,336,674 → 16,839,900 |
|  | ten million fragments, 50 to 100 % gDNA | 19 | 9,718,321 → 3,794,699 | 12,149,347 → 5,546,304 |
|  | strands kept in 55 to 75 % of the fragments | 12 | 2,517,889 → 2,012,124 | 10,820,586 → 6,834,433 |
|  | small, made without strands | 60 | 7,695,516 → 6,383,320 | 33,152,583 → 29,958,752 |
|  | simulated yeast, 0 to 95 % gDNA | 5 | 1,045,515 → 2,522,578 | 1,045,515 → 2,522,578 |

**Refused on measurement**, each against the reader as it stood when the idea was tried:

- *Sharing a gene's captured level with its small exons.* A design may probe one exon of a gene and not the next.
- *Starting the fit of the captured places at levels that all hold the whole excess*, from the one at which every place
  is captured, an octave apart. It finds the better explanation in four of six samples of a captured reference RNA
  (real). In two of them gDNA then rises from 12,930 and 12,402 to 25,312 and 24,632 fragments, where the strands show
  11,000 to 18,000, and in the other two it becomes open whether RNA was captured as gDNA was (chance 0.78 and 0.81). Of
  25 other real fits it ends in 24 where today's does, and in one 3.8 units lower.
- *Six other measures of whether the library was captured.* All RNA counted, assigned and spliced: libraries of 90 to
  100 % gDNA read no capture. The spliced RNA evaluated by the assigned gDNA, and uninformative exons left out: four of
  eighteen stranded and uncaptured libraries without gDNA read capture, and one lost 449,201 of 8 million fragments of
  gene error. Evaluated by the strands without the two groups, or with neighbours pooled: safe, but panels of one probe a
  gene read no capture. How often the strands of the exons read as captured agree, without the share of the RNA they hold:
  a library read 2 % of its RNA as captured, and lost 481,421 fragments of gene error. The likelihood that all the strands
  together give the captured fit: negative on half of the captured panels, because the fit's level is not theirs.
- *Counting an object's fragments for capture only as far as its evidence is strong.* This was for the share of the
  exons' fragments that capture is estimated to have added (refused, statement 7), by which three or four exons can
  decide for a small library with next to no gDNA. With each object's support squared fewer such libraries are read as
  captured, which hardly lowers their gene error. But it costs 1,975,746 ± 319,771 fragments over 257 small captured
  panels with strands, and the ladder's captured library of 0.1 % gDNA is not read.
- *Fitting the six numbers, or an object's level, to its own strand counts.* The fit then finds the simulator's level
  almost exactly, but the exons that it decides jointly are read worse, and panels lose up to 21 million fragments of
  transcript error in 82 million.
- *Five other ways to read an exon's level where its strands are informative.* By its strands alone, against the range
  of the library's levels. Leaving RNA of the other strand out of the level, and not out of the evidence for capture;
  deciding whether an exon holds such RNA by its own strands alone, whatever level that leaves; holding it against the
  level of what surrounds it; and reading the level off what is assigned to the surroundings. The last four read one
  amplified segment of the real SEQC2 mixtures better, where exons stand eleven times above the library's level, and
  lose on nearly every panel that tiles its exons, the last as much as statement 4 says. There the neighbours' assigned
  gDNA is often the same RNA, and confirms itself.
- *Reading an object between 1 and its captured level by its chance*, instead of the median that goes to 1 at one half
  (statement 4); *an exon that only its neighbours show to be captured at the library's full level*; *publishing an average
  instead of the median*; *a level that varies more from place to place than an exponential*; *one agreement for an exon
  and its edges whatever its length*. Each cost fragments on the captured designs.
- *A bound on what one place shows in the fit of the captured places.* A real archived tumour read without strands then
  has one answer whichever read pair is left out. But one with strands has its enrichment read at 2.1, where it was 8.3.
- *A captured level learned from the exons that spliced nothing*, for libraries without strands (issue #4). It needs 12
  numbers set by hand, and is worse on the VCaP library read without strands.
- *Reading the uncaptured level off the introns.* An intron can hold a probe.
- *Requiring that the exons' RNA be denser where capture is seen.* Each gene is expressed at its own level, and shallow
  libraries cannot show the difference.

**What it cannot see**, having no probe positions and no copy numbers:

- An uncaptured exon within a fragment of a captured one reads as captured until its own gDNA shows otherwise.
- An object's gDNA density is the product of its copy number and its capture efficiency. A gene amplified on its own
  chromosome reads as captured by as much (ruled 2026-12-07: it ships stated, and genes must hold). Its transcripts'
  lengths keep their proportions, because all of its exons rise together.
- How far a better reading could go depends on the design. With the simulator's own yields in place of every reading, a
  late build of 0.9.0 made less transcript error on six of nine stranded captured libraries of 0.1 to 5 % gDNA, and more
  on the other three, all at 5 %. The model fits the simulated panels almost exactly when it is given their true gDNA:
  what limits it is the gDNA that the solve assigns under much RNA.

**What it publishes.**

- Every region and boundary with an opportunity publishes gDNA's efficiency in units of the uncaptured background, as it
  is applied: the reading raised to the power of `gdna_capture_weight`, the chance that the readings are capture
  (statement 7). Where that chance is 0 the saturated level and every efficiency are exactly 1. RNA's efficiencies follow
  from these and from `capture_response`, and are not published.
- Unsupported regions (`~gdna_capture_resolved_region`) and unsupported boundaries (opportunity at or below
  `opportunity_floor`, or an unknown count) publish exactly 1; `gdna_capture_resolved_region` marks supported regions.
- `em_effective_length`, `gdna_em_effective_length`, the saturated level and `junction_capture_cap` share that one unit.
- Physical intergenic density `gdna_bulk_density = (K_ig + ½) / E_ig` is decoupled from capture inference and
  retained strictly as the intergenic background rate for multimappers (`None` on intergenic-free references).

**Where it reads little or nothing.** Each is stated in `MANUAL.md`, in fragments.

- *Without gDNA there is next to nothing to read, and with very little of it a capture is often missed.* Of eight real
  captured libraries with some 1 % gDNA, RNA of cell lines and of brain, four are not recognised: too few of their exons
  hold gDNA at both ends (`EQUATIONS.md` §7.4), and their transcripts' lengths are hardly corrected. Without any gDNA
  the few readings are made from RNA that was mistaken for it. The library's RNA refutes most of them. Captured RNA can
  follow them at very many junctions, and then they are applied (`EQUATIONS.md` §11).
- *Uncaptured libraries.* Of 225 simulated ones the chance of capture lies under 1 in 100 in 209 and above one half in
  10, and the enrichment applied exceeds 2 in 15, where it did in 16 in 0.8.3. Three things can still mislead it
  (`EQUATIONS.md` §7.4): gDNA whose level changes from one 1,500 bases to the next, as in two of the ten, so that it can
  lie on an exon and not beside it; where strands are weak, much RNA of the other strand that the annotation lacks, four
  or sixteen times what K562 holds, as in the other eight; and an annotation whose exons end elsewhere than their RNA.
  The genes of none of the ten are further off than in 0.8.3. Of the six between 1 in 100 and one half those of one are,
  17,492 → 32,986 fragments. It holds no gDNA and as much RNA of the other strand as K562, and keeps no strands.
- *Small panels.* The RNA of a few genes cannot make capture certain, and on a panel that covers its genes evenly it has
  nothing to show (statement 7). The gDNA is then corrected and the RNA hardly, and nascent RNA is assigned to gDNA:
  over the 452 small captured libraries with strands and 5 % gDNA or less in which it was recorded for both versions the
  gDNA is off by 4.14 million fragments, nearly all of it too much, for 1.54 million in 0.8.3.
- *Captured libraries without strands* are read as far as the boundaries of their exons show capture, and by what RNA
  then follows. On an annotation without introns, which shows neither the strands nor any certain RNA, neither can show
  it, and the chance of capture stays at 0.001 or so.
- *Captured archived tissue read at less depth.* The two halves of such a library, read apart, show less gDNA together
  than the whole, and what is missing is counted as RNA. The loss lies where a place holds few fragments, at the ends of
  exons above all, and where RNA of both strands may lie. Archived tissue that was not captured does not show it, nor do
  simulated captured libraries.
- *Panels that share captured exons between genes, and libraries of 0.1 % gDNA.* The genes gain and isoforms can lose
  (`MANUAL.md`).
- *Unannotated transcription* is assigned to gDNA. Between genes the locks read their strands (§5.3), and a run lists the
  regions with the largest excess (§10). Whether off-target cDNA depletes as gDNA does remains untested (issue #46).

### 7.3 The result

`CalibrationResult` publishes per region and boundary the deconvolved gDNA and RNA masses (certified spliced crossings
join RNA whole), the composition, the gDNA lengths, gDNA's conserved share at every boundary
(`gdna_boundary_conserved_len`, unbounded where unmasked, since gDNA's template does not end), the capture efficiencies
in canonical uncaptured-baseline units (`baseline = 1`), resolved-region mask (`gdna_capture_resolved_region`),
saturated level (`gdna_capture_saturation >= 1`), the chance that the readings are capture, to which they are
raised (`gdna_capture_weight`), the chance that the exons are raised (`exons_raised`), how far the readings are
measurements (`readings_trusted`), the decoupled intergenic bulk density (`gdna_bulk_density`), κ and the QC density
`gdna_density_global`. A zero-gDNA library, an intergenic-free captured library, and a pure-RNA object are all valid
outputs.

---

## 8. The EM's two length tables

### 8.1 The five length pools

Each pool is selected by structure, never by a fit, and a fragment enters when exactly one hypothesis survived —
determinacy, not provenance (`TRAPS: a-purity-filter-is-a-length-filter`):

| pool | rule | component |
|---|---|---|
| `DNA_INTERGENIC` | contained in one intergenic region | gDNA, with the RNA of genes that the annotation lacks. **gDNA's law**, on the strand that holds fewer |
| `RNA_SPLICED` | uses an annotated sj on its one surviving path | RNA. **RNA's law** |
| `DNA_INTRONIC` | contained in one intronic region | gDNA and unspliced RNA; reported |
| `DNA_INTRON_EXON` · `DNA_INTERGENIC_EXON` | crosses one boundary, flanks {intron · intergenic, exon} | gDNA and unspliced RNA; reported |

An exonic contained fragment or a multi-boundary crossing is a mixture and has no pool.

### 8.2 The two measured laws

`fl.build_fl_models`, from one payload in one frame (`pipeline.library_fl_models`):

- Both laws are read by one rule, each from its own pool's counts at the chance that the pool holds a length
  (`fl.own_count_law`; `TRAPS: divide-by-a-probability`): Poisson at `N·π(l)·law(l)`, with the law the anchor times a
  random-walk deviation at its evidence maximum. The anchor (`global_pmf`) is the law of every deposited fragment. It
  shapes a law from few counts too, for the deviation is taken from it, and where the support of a law is weak (below)
  the law lies nearer to it. An empty pool returns the anchor itself, which is read as no measurement.
- **RNA's law** (`rna_pmf`) is that of the spliced fragments, **gDNA's** (`gdna_pmf`) that of the fragments that lie
  wholly between genes, each by the chance that its strand is the one of its region that holds fewer. Some fragments
  there are RNA that the annotation lacks. How densely a place is covered does not show which: it may be such a gene, or
  gDNA that a probe captured, and a correction that took the one for the other bent the law without a bound (`TRAPS:
  a-correction-needs-a-bound`). The strands show it. gDNA lies on both alike, captured or not, and the RNA of a gene on
  one. So the strand that holds fewer is read, and nothing is subtracted (`EQUATIONS.md`, opportunity corrections for
  length pools). There is no step in it: where the strands hold nearly as many, both are read by half.
- **No region between genes decides by itself.** A region is one observation, however many fragments it holds. The one
  that shows most is left out, and so are the next ones where the rest shows it more clearly without them, and gDNA's
  law keeps what the others still show (`gdna_support`). It is the all-fragment law where that is nothing, as with one
  region or two. RNA's is read so too, without the spliced fragment that shows most (`rna_support`). The support
  measures how steady a law is, not how true. The law is fitted once, with every region, and is not fitted again without
  the one left out, so a region whose lengths are its own still bends it (EQUATIONS §4.6).
- Without strands the RNA stays in. The lengths then ask for more gDNA than there is, the more the larger RNA's part
  between genes. Two ways to take it out were tried on public libraries and refused. Counting each region as far as
  calibration reads it as gDNA gained nothing (the distance of total gDNA from its count under the true law, over 16
  libraries, 835,099 → 818,336 fragments). Subtracting what calibration reads as RNA there gained by that measure
  (569,279) and lost by gene error (74,862 → 85,424).

Calibration and the priors read both laws refit on the drained tally; the second pass reads pass one's.

### 8.3 One shared law unless the data show a difference capture cannot make

The E-step scores an unspliced fragment's length by `f_R(l)/f_G(l)`; what capture gives gDNA over RNA at a place is a term
of its own (§9.4) and no part of that ratio. The rest of capture enters the normalisers alone. But gDNA's law is read
between genes, where few probes lie or many, and RNA's census on target, so a scorer handed both may read what capture did
to RNA's census as chemistry.

> **RNA's law is both origins' table by default, and gDNA's moves away from it only as far as the data show a
> difference capture cannot have made** (`shared_length_law`, decided after calibration in `pipeline.length_tables`;
> `EQUATIONS.md`, the EM's two length tables).

1. **The capture mixture** `G_c = (1 − c)·g + c·g·l/μ_g`, `c` in `[0, 1]` the captured fraction that best explains RNA's
   census. Capture only lengthens, so `c = 0` where RNA's census is not longer.
2. **How far gDNA's table moves**, `w = (H² − N − B²)₊ / H²`: `H²` the squared Hellinger distance between the measured
   laws, `B²` what capture at `c` makes of it, and `N` what chance does: the sampling noise, and what any one region
   between genes, or any one spliced fragment, may have made by itself, which is all but the product of the two laws'
   supports (§8.2). So `w` is the part of the distance that neither can make, and that product at most. gDNA's table is
   the geometric path from `rna_pmf` (`w = 0`) to `G_c` (`w = 1`). A law that no fragment of its own measured gives one
   law.

*Capture is allowed for whether the library shows it or not.* So the tables owe nothing to the capture decision.
*Refused*: to bound the captured fraction by RNA's own under calibration's efficiencies. Where a capture is missed that
bound is 0, and the lengths that capture gave RNA's census then pass for chemistry: a simulated library of 98 % gDNA
with one probe a gene has the weight 0.6 for lengths that were drawn from one law, and 0 without the bound. The price is
paid where no probe touched a library and its RNA is longer than its gDNA. Over 12 such simulated libraries, RNA of 150
bases beside gDNA of 100 to 135, the 8.4 million gDNA fragments are misjudged by 77,542, for 37,056 with the bound, the
genes by 45,993 for 45,384 and the transcripts by 292,796 for 289,454. Where gDNA is the longer, capture explains
nothing, and nothing is subtracted for it: over 12 simulated captured libraries with gDNA of 165 to 200 bases gene error
is 225,743 for 228,536 and transcript error 618,592 for 623,626.

The premise has a price where a probe needs a stretch of overlap before it holds a fragment. Captured gDNA is then
longer than any proportional response makes it: on simulated panels whose probes need 100 bases, 11 % of the gDNA is 220
bases or longer and the table gives 9 %. At 95 % gDNA 1.0 % of it is called nascent RNA, and a quarter of that with the
true lengths in the table. At 50 % gDNA the true lengths leave the gDNA count 18,692 fragments too high instead, so the
table is not the only thing the premise bends. Reading gDNA's lengths off the strands, on exons that admit one, would
drop the premise (issue #27).

*A weight, and no decision.* *Refused*: to move the table whole as soon as the distance exceeds the noise by anything,
for the reason that a real gap partly shrunk shifts the RNA/gDNA balance as surely as a false gap kept. The noise is
known only on average. Two equal laws exceed it in every other library, and gDNA's own law, noisy as it is, then scores
every fragment in full, so redraws of one library flip between the two. In mixtures of public yeast RNA with real
genomic reads the genes are moved by 650,593 fragments so and by 350,751 with the weight, over 9 without strands, and by
168,000 and 135,600 over 6 with. On the two simulated panels whose lengths do differ the weight is 0.99 or more, and
transcript error over their four libraries each is 801,579 so and 621,262 with the weight, and 1,853,905 and 1,894,898.
The decision reads no strand (issue #27). RNA's normaliser carries an efficiency's excess over 1 to the tables,
`1 + (c − 1)·share(g)/share(T_G)`, so where no capture is read every length stands. At one table that is the null model
but for the difference of the template's own length under the two laws (`EQUATIONS.md` §14.8).

---

## 9. The locus prior and the EM

### 9.1 Loci, components and the scorer

`routing.FragmentRouter` scores every buffered fragment against its compatible transcripts (`scoring.cpp`): a
deterministic unique spliced fragment is assigned directly, every other becomes an EM unit. Loci are connected
components of transcripts linked by shared fragments (`locus.build_multi_loci`), each holding its transcripts,
annotated and synthetic alike, and one gDNA component. A template no hit of which reaches a transcript is intergenic
gDNA.

> **Every locus that a gDNA fragment touches is one locus.** Calibration counts a fragment on every object that it
> covers. So where gDNA can explain a fragment, the transcripts it covers that cannot hold it (zero yield, or no exonic
> base under its mates) are candidates at `−∞`: they join the loci and take nothing
> (`NativeFragmentScorer::should_anchor`).

A gene that lies wholly between two mates is attached without exonic bases
(`FragmentResolver::attach_mate_gap_transcripts`), and with a multi-exon transcript its nascent span, whose extent is the
gene's. A multi-exon transcript in whose intron the fragment lies is no anchor where RNA explains the fragment: its
nascent span already holds the place.

A candidate’s terms are its length table, strand, per-base overhang penalty for the bases no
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

After routing, the locus sorts units by candidate data before building equivalence classes. Identical likelihood rows
share a multiplicity. Initial counts are summed in this order, then the coverage storage can be released. Assignment
visits the same order and writes choices back to the input records. Equal units can exchange individual draws after a
permutation without changing the count table.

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
- **The junction cap is RNA's** (`capture_eff_length.fit_junction_cap`, landed 2026-11-13). gDNA never crosses a junction,
  so the reader's saturated level reflects gDNA alone. The cap starts at that level as RNA was captured (§7.2, statement
  7), which lies below gDNA's where RNA was captured in part, and is raised as far as the library's junctions support,
  each read on its own footprint: its conserved spliced mass against the unspliced RNA of the exon regions beside it that
  its transcripts alone cover (`EQUATIONS.md` §11). The counts never lower it, and with no level above the uncaptured
  background (a capture weight of 0, or a saturated level of exactly 1) it is not fitted: no capture is read, so there is
  none for a junction to exceed. The lengths and a multimapper's place weights read the one value (`summary.json`'s
  `junction_capture_cap`).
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
  which transcripts a panel probes. The EM's length has no floor: a transcript with no observable start, shorter than
  every fragment or cut up by the mask, has an `em_effective_length` of 0 and holds no fragment, on the spliced path
  outside the EM either (`NativeFragmentScorer::can_emit`). TPM's length keeps the floor of one base
  (`CONSTANTS.fragment_length.min_effective_length`). Between 0 and 1 a short RNA keeps its yield as it is. A fragment
  that runs past the end of a transcript is still priced by its overhang and not refused (§9.1), although no length
  counts such a start. The yield's uncertainty is not propagated through the EM.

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
error, on the ladder, with the prior's strength scaled (measured 2026-12-24 on an earlier build of 0.9.0):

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
candidate; only the crossing term converts, by the boundary's own `mass / count`. The pooled `q` is issue #28.
*Refused*: the locus's gDNA laid by calibration's own density and not by the reader's efficiencies (issue #27). It gives
short exons too much in five of seven real libraries, and weighed against the reading it costs 30,613 fragments of gene
error on the benchmark's captured libraries with strands.

**The fragment count** (`LocusPriors.fragment_count`) is every deposit on the same objects, by the same shares: each
region's whole contained count, each boundary's two banks at their own conversions, and each sj's conserved mass at the
locus of the exon regions it joins, which the result names (`CalibrationResult.sj_src_region`, `sj_dst_region`). A gDNA
count above the fragment count is an error and refused (`EQUATIONS.md`, the pseudocounts' odds). *Refused*: the EM's
count of the locus's unique fragments for the divisor, while the gDNA count holds every multimapper at its drawn
placement. On an aligner's input the multimappers join most of the library into one locus (61–96 % of the located
fragments on the STAR rung) and are 4–7 % of it, so the share reads that much too high: 1.030 at STAR g98 stranded
capture ON, clipped to one, an RNA pseudocount of exactly 0 on 7.66 M fragments. The simulator's alignments hold no
multimapper and cannot show it.

**The density of gDNA on each reference** (`local_gdna.fit_reference_gdna_scales`; `EQUATIONS.md` §11). A locus has one
gDNA rate, and multimappers join references whose gDNA differs by orders of magnitude: `chrM`, of which a cell holds
hundreds of copies or more, and its copies in the nucleus.

> **gDNA's efficiencies are multiplied by its density on each reference over that of the genome at large, in its place
> weights and in its length alike, and in nothing else.** The scales are read from calibration's own counts as one
> Gamma-Poisson family, with no threshold. RNA's weights, the transcripts' lengths, the locus's two counts and the
> intergenic rate do not read them.

The loci table's `gdna_em_effective_length` leaves them out (`LocusPriors.reported_gdna_eff_len`), so a count over that
length stays a density of gDNA in the uncaptured unit of §7.2. The scales are in the log and in `summary.json`. Two
limits ship stated. Without strands nothing on `chrM`, which has no introns, separates RNA from gDNA, so its count and
with it its scale are read too low. And an intergenic place is priced at the one intergenic rate on every reference.
*Refused*: a scale for each region. With 60 % added DNA in an archived captured breast tumour (real) the genes were then
off by 42,746 fragments, where one rate left 37,002, and in a simulated captured library without gDNA the RNA counted as
gDNA rose from 5,272 fragments to 25,802.

### 9.4 A multimapper's places, and the intergenic background

> **A fragment's likelihood under a component sums, over its places, each place's term times its capture weight; hits
> overlapping on one reference are one place, read at their best** (`scoring.cpp`'s `merge_places`). **A place's weight is
> the deposit rule's mass at RNA's efficiencies, `w = Σ_o m_o·r_o`, for every transcript there, a place across junctions
> binding its best part as a transcript's length does (§9.2)** (`capture_eff_length.place_log_weights`). **gDNA's term has
> its own weight over RNA's beside it at every unspliced place, a unique fragment's too**
> (`capture_eff_length.GdnaPlaceWeights`). **A hit with no transcript candidate is an intergenic place: uncaptured, at
> calibration's bulk gDNA rate, a per-unit background no locus carries, never pruned** (`em_locus.h`'s `IntergenicTerm`;
> `EQUATIONS.md`, a multimapper's places). **Pruning runs within each place, never across places: a place keeps each
> pool's candidates within the bound of its own best, and its gDNA term within the bound of its own best RNA, or always
> where it has none** (`scoring.cpp`'s `keep_within_places`).

Every place a fragment was aligned to stays in the EM, so which copy it came from is decided on the whole likelihood
and the components' abundances: a likelihood ratio of 1e-4 between two paralogous copies is overturned by an
abundance ratio of 1e4, ordinary between an expressed gene and an unexpressed copy.

**Pruning is a limit on time and memory, no part of the model.** `pruning_min_posterior` is a likelihood ratio to the
best at the same place, despite its name. At 0 only what lies 690 nats below the best goes
(`ScoringConstants.pruning_floor`). On the ladder's eight stranded libraries at 5 % and 50 % gDNA that moves transcript
error by −1,429 to +940 fragments, and the run takes 17 to 49 % longer. A length past the end of a length law's table is
impossible under it, for RNA and gDNA alike, as in the scan, which reads no fragment as longer (`LengthTable::log_lik`).

Intergenic is uncaptured (`priors.intergenic_gdna_rate`) because an aligner puts captured genic fragments on
intergenic copies, and their efficiency would turn that artifact into gDNA. The rate is fixed from calibration, never
re-estimated across loci, which would couple every locus to every other. The background's mass is intergenic gDNA in
`summary.json`, never in the loci table; a unit it wins is stamped `ZF 0x25` on every record, and `ZH 1` at the
likeliest of its intergenic places.

### 9.5 A hit's sequence

> **At the library's mismatch rate ε, every candidate at a multimapper's hit carries the hit's sequence against a
> matching aligned base, `NM·log[ε/(3(1 − ε))] + clip·log[1/(4(1 − ε))]`. A one-hit fragment reads neither: its
> sequence is common to every candidate** (`scoring.sequence_log_penalties`, `scoring.cpp`'s `score_mm_alignment`;
> `EQUATIONS.md`, a hit's sequence).

No unique unspliced base read with NM means no price (a junction mismatch then costs the overhang price); `ε ≥ ¾` prices
nothing. ε is never 0: a library that shows no mismatch makes one unlikely, not impossible. The draw reads the same
prices (§4). The clip price can only favour the contiguous reading, the one gDNA can explain: a short-anchor contiguous
alternative clips what it cannot place, and a free clip would read it as a false tie (issue #140).

### 9.6 The solver and whole counts

- Accelerated VBEM (`EMConfig.mode`) starts from the coverage-weighted warm start projected through the
  calibration prior. The two plain steps set the support. Extrapolation excludes components that reached the
  floor and keeps them there. A jump that overflows or carries the intergenic count out of range is shortened toward the
  plain step (`propose_squarem_step`). The intergenic data count can reach zero without losing its place.
- For two plain steps `x → y → z`, take `r = y − x` and `v = z − y − r` on that support. The S3 proposal is `x + 2 s r +
  s² v` with `s = max(1, ||r||₂ / ||v||₂)`. Zero curvature gives the plain double step. Both vectors use the same units,
  including the intergenic slot, and both are rescaled by their largest absolute entry before squaring. A live component
  the proposal would remove is held, by itself, at half of what the two plain steps left it, so one transcript that
  falls to zero in a large locus does not shorten everyone's step.
- A proposal is kept where the EM's own objective (the evidence bound under VBEM, the penalised likelihood under MAP) is
  no lower than after the first plain step. Where it is lower, one more plain step may recover it; otherwise the step's
  excess over 1 is halved until the jump is accepted or lies within `convergence_delta` of the plain double step, which
  is then kept (`squarem_rejected_count`). An iteration whose first proposal is accepted costs two or three EM steps,
  and each shortening up to two more. The objective charges a component at the VBEM floor a constant, so a jump over
  components that died in the same iteration is compared with too low a value, and is accepted a little more easily than
  the rule states. A tolerance stop requires a small outer displacement and a small incoming residual.
- **VBEM remains the default, run to convergence** (accepted by the owner, 2026-12-26). Since 0.9.0 most loci that 0.8.3
  stopped at its budget (`--em-iterations 1000`) meet the tolerance first: on an 81 M-pair K562 library 154 of 11,654
  loci reach the limit, against 542 of 11,613. One of them is the largest locus, which alone holds 74 % of the
  fragments; the rest hold 6,000 in the median (issue #79). The fixed point is the one 0.8.3 reaches at a budget of
  30,000. It is not the best stopping point everywhere. On the ladder's uncaptured libraries aligned with STAR, a budget
  of 30,000 in 0.8.3 lowers transcript error by 5,900 to 33,500 fragments on five of the six below 98 % gDNA, and raises
  it by 6,500 on the unstranded one at 5 %. In libraries of 50 genes it raises it: 28,233 fragments against 23,346 on
  one, where a budget of 30 would give 19,568. Stopping early is not offered as a remedy: on the genome the same stop
  costs 170,000 to 220,000 fragments. *Refused*: ten times the budget in 0.9.0. The few loci at the limit then converge,
  but the benchmark's gene error without capture rises from 137,140 to 159,002 fragments with strands and from 149,535
  to 170,651 without, and five of its STAR libraries take 2.4 to 5.8 times as long. On the test chromosome (`TESTING.md`
  §0a), whose clusters hold ten transcripts that end within 150 bases of each other, transcript error over the five
  stranded libraries without capture goes from 261,752 to 385,291 fragments and over the five captured ones from 347,986
  to 410,776, and convergence is the whole of it: 0.8.3 at a budget of 30,000 makes 403,048 and 469,472. Gene error
  hardly moves without capture (36,908 to 37,283). Over the captured ones it goes from 31,038 to 43,496, most of all at
  50 % gDNA, and convergence does not account for that (31,207 in 0.8.3 at that budget): the chance of capture is 0.77
  to 0.81 there from 5 % gDNA on, so a part of the capture is not applied. A small residual describes the iteration,
  never the accuracy (issue #34).
- **The assignment reads the weights the EM stopped at** (`EMResult.log_weights`). A fragment's posterior is the one the
  EM's own next step would give it, so under VBEM and MAP alike the fractional counts are the fixed point's. The
  reported shares would not do: under VBEM they are means and not the weights its E-step uses, and counts read from them
  lie a step away from the fit (`tests/test_em_objective.py`).
- **Assigned mass.** Sum each fractional count column and both posterior statistics
  with a separate rounding correction for each local transcript. Sum the RNA, gDNA
  and intergenic assignments separately. Combine the gDNA and intergenic totals in
  locus order after the workers finish. The extra storage scales with the number
  of local transcripts. Sampled counts still use integer increments.
- **A locus is solved the same at every thread count and lane width.** A locus holding a thread's fair share of the work
  runs its E-step, its weights, its assignment's posteriors and its repair's layering on every thread, and the E-step
  computes two columns at once, or four where the processor has AVX2. No sum changes order: a class's column sums go to
  its own slot and each component adds its slots in class order; a row's sum adds its columns one at a time at every
  width, so the zeros of an isoform whose abundance has fallen to zero can be left out of it; posteriors computed in
  parallel are read in unit order; a layer is a distance (`tests/test_em_thread_count.py`, `tests/test_em_lanes.py`,
  `tests/test_em_dead_components.py`).
- **The arithmetic is the source's, in every module and on every processor.** The lanes are the compiler's own vector
  type (`lanes.h`), so x86 and arm64 run one kernel, and the build fuses no product into a sum. A compiler that may fuse
  does so in one copy of a formula and not in the next, and the result then depends on which copy ran. A compiler may
  also take the sine and the cosine of one angle from a single library call, which rounds otherwise than two, so no
  formula takes both of one angle. On one platform every compiler therefore gives the same numbers, and the E-step's
  column sums are the same bits on x86 and arm64. Those of a whole run need not be the same across platforms, because
  each platform's mathematical library rounds the last digit in its own way (`tests/test_build_packaging.py`,
  `tests/test_em_lanes.py`).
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
total. Where the rounded fractional counts can be reached they are the counts whatever the seed (`EMConfig.seed`,
fixed). Where they cannot, every count is within one of its fractional count, and which are rounded up can depend on it.

### 9.7 Declared RNA-only contigs

`--rna-only-manifest` (off by default, experimental) names spike-in contigs known to hold no DNA, and the EM offers no
gDNA candidate there. It is a fact about the sample that the user states, not an inference: it acts after calibration,
and the calibration track still shows the estimate from the reads. A contig that is exon from end to end shows no gDNA
of its own, so without the declaration its share is the library's. In 40 simulated libraries of 500,000 pairs, 10,000 of
them from controls, the controls' median absolute error is then 1.07 fragments at 0 % gDNA, 10.4 at 5 % and 364 at 50 %
unstranded, and 1.50, 14.6 and 174 stranded. With it every control is counted exactly and no other target moves.

---

## 10. Outputs

`rigel quant` writes `quant.feather` (annotated transcripts), `gene_quant.feather`, `nascent_quant.feather` (synthetic
spans), `loci.feather`, `fragment_lengths.feather`, `calibration_track.feather`, `calibration_track.bedgraph`,
`summary.json`, `config.yaml`, and optionally `locus_stats.feather`; `--tsv` mirrors `quant`, `gene_quant`,
`nascent_quant`, `loci`, `fragment_lengths` and, where it is written, `locus_stats`.

- **RNA is reported as annotated or nascent**, never as a solver population: annotated is every reference transcript,
  single-exon included (it does not splice, so its nascent and mature sequence are one); nascent is the gene-neutral
  synthetic spans. A transcript names its span (`nascent_id`); `tpm` is over annotated transcripts, `tpm_total_rna`
  over transcripts and spans. TPM's length is the observable fl-marginal `effective_length`, floored at 1 bp; the EM's
  yield is `em_effective_length`.
- **`tpm_cond` stands beside `tpm` and does not replace it** (issue #182). `tpm` prices a short RNA as if it had been broken
  up as the rest was, `tpm_cond` as if what does not fit had never been there: `L_raw / F(r_max)`, the expected number of
  starts given that there is one, `F` the RNA length law's share of fragments no longer than the longest observable
  stretch. Real short RNA is of both kinds, so both ship and the manual says which is off where. It has no floor and is
  `NaN` where nothing fits, exactly where the EM's length is 0. `TranscriptGeometry` requires its length
  (`capture_eff_length.observable_conditional_eff_lengths`). *Refused*: a length law cut off below the shortest spliced
  fragment. The EM prices fragments by that law, and one read would set the cut.
- **What of a count is certain is read from the candidates and not from the posterior** (issues #173 and #156;
  `em_assign.h`'s `SharingTracker`). `count_own` holds the fragments for which no transcript of another annotated gene (in
  `quant`, no other annotated transcript) had a finite likelihood and a finite length. The EM can leave one of two
  identical genes empty, and the posterior then calls the other certain. The accounting reads the assignment and moves no
  count. It says nothing of nascent RNA or gDNA, and a candidate that the scorer pruned is none.
- `summary.json`'s pools `count_annotated`, `count_nascent` and `count_gdna` sum to one in fraction, `count_gdna` being
  the EM's genic gDNA (`count_gdna_em`) plus intergenic gDNA; it records the read-pair outcomes, the observable genome,
  `fragment_stats.mismatch_rate`, κ pooled and genuine, the length decision, and the bulk and saturation, and names the
  regions without a gene that hold the largest excess (`unannotated`, §2.3).
- **The annotated BAM** (`--annotated-bam`) re-judges every pair with the scan's code and stamps each record that the
  scan read. The twelve tags are Rigel's own, so every record loses them as it is read, and one that the scan left out
  keeps nothing of an earlier run's. They are (`annotate.py` is the schema): the winner (ZT, ZG, ZR, ZI, ZJ), the
  outcome bitfield (ZF), the posterior (ZW), the ambiguity class or a withheld pair's reason (ZC), the placement (ZH),
  the candidates (ZN), the record's own splice type (ZS) and the locus (ZL). The EM gives a pair to a component, whose
  likelihood sums over its places, so ZH marks one of them: the hit at which that component scores best, of equal ones
  the first by genomic extent. The scorer keeps its number for each candidate of a multimapper
  (`ScoredFragments.best_hits`), and one record of each mate carries it, so the records with ZH 1 hold each assigned
  pair once. The first pass computes a `template_digest` over every read pair: its name, its outcome, and each record's
  place, flags, CIGAR, junctions, clips and tags (`scan/template_hits.cpp`). Pass 2 refuses a BAM whose digest, or any
  of whose counts, is not the scan's (`annotate.SAME_AS_THE_SCAN`).
- **Run and index locking** (`_locking.py`, `outputs.py`, `index.py`). Builders and writers take exclusive locks. Index
  loads, exports and reports take shared locks. A persistent, empty regular file (`.rigel.lock`) supports mounts where
  directory locks are host-local. Open with `O_NOFOLLOW | O_NONBLOCK`, take `flock` with `LOCK_NB` and recheck the
  directory entry against the descriptor. A process keeps one descriptor per device and inode, counts readers and rejects
  conflicts locally. This also preserves a process-scoped server lock when one of several readers leaves. A forked child
  drops inherited descriptors. Cross-host exclusion requires a filesystem that propagates locks. A reader that cannot
  open an existing lock file is refused and told how to open it, because a writer may hold it. A read-only legacy
  directory without a lock file is safe only if it stays immutable. The index locks of 0.8.3 and of 0.9 do not exclude
  each other. A rebuild in place holds its lock from the start, so for as long as it runs it refuses every reader. It
  could take the lock at the end only by making a finished build wait for whoever is reading. An index belongs in a fresh
  directory (`MANUAL.md`).
- **An output replaces no input** (`outputs.recorded_files`, `outputs.check_inputs`). The run's record in `summary.json`
  names every file that the command was given, and the manifest of its index the files that the index was built from.
  `quant`, `export` and `report` refuse an output that would replace one of these, or would lie in a folder that is one
  of them, and `rrna` does so with what it is given. So an option that names another input protects it as soon as the
  record holds it, and a genome's `.fai` and `.gzi` with it. When a run tree moves or is renamed, `export` and `report`
  rebase recorded input paths (and index manifest sources) relative to the current `output_dir`, protecting relocated
  inputs including 0-byte files. `rigel export -o OTHER_DIR` preflights all target tables before creating the directory
  or writing any file, refusing symlinks, non-regular entries, and any existing non-empty TSV or Parquet file outside
  the run's own directory (in-place reruns and empty placeholders remain allowed). It looks at each once more as the
  table is moved into place, and an absent one is published by `os.link`, so a file that appears meanwhile is kept, and
  of two runs exporting into one folder the one that writes the first table writes them all. `rigel sim` rejects path
  separators or dot-segments in `name` and `ref_name`, refuses a scenario file colliding with planned output artifacts
  (including through hard links or symlinks) or lying at or inside `<output_dir>/index`, and holds every planned
  simulation and `<output_dir>/index` output to `outputs.check_export_target` before creating anything. `rigel rrna -o`
  similarly refuses existing non-empty files and foreign Rigel run/index products, and `rigel index -o` refuses building
  into an existing `rigel quant` directory (`summary.json`) or over an unrelated non-Rigel `manifest.json`. A report
  also replaces only a report, known by its first lines and the tag of its data, or an empty file (`report/build.py`).
  Paths are compared by what lies there as well as by name, because on some disks two names that differ in capital
  letters alone are one file.
- **Same-run `--annotated-bam` ownership and lasting `config_sha256`** (`outputs.py`, `annotate.py`, `cli.py`,
  `_locking.py`, issue #186). The hidden file `.rigel-annotated-bams.json` in the run directory holds the directory's
  lasting ownership record: the inode of its `.rigel.lock` (`lock_ino`), each annotated BAM that its runs wrote
  (`path`, the run's `output_dir` as it was named then, `size > 0` and `sha256`), and the `config_sha256` of the
  `config.yaml` it last wrote. Binding to `.rigel.lock`'s inode preserves ownership across `mv` renames while refusing
  `cp -r` copies (which obtain a new lock inode) from overwriting the original run's external BAM or copied
  `config.yaml`. Keeping `config_sha256` beside the BAM list lets workflows that delete `summary.json` without deleting
  `config.yaml` rerun cleanly while still refusing modified configs. An existing non-empty `--annotated-bam` is replaced
  only if a record names its path (directly, or rebased where the run tree moved) and matches its size and digest,
  checked before creating `output_dir`, again under the exclusive run lock before the old summary is retired, and
  immediately before publication; within one process, an unchanged 5-tuple stat key (`dev`, `ino`, `size`, `mtime_ns`,
  `ctime_ns`) reuses the earlier verification so the old BAM is SHA-256 hashed once instead of three times. Corrupt or
  symlinked ownership journals fail eagerly at preflight before index load. Another run's external BAM, an edited BAM,
  or a legacy pre-0.9.0 BAM is refused without creating run products. The record is a file of its own because the summary
  does not last: every rerun retires it, a run without `--annotated-bam` would drop it, and a workflow deletes the
  outputs that it declares, `summary.json` first among them. Ownership survives SIGKILL at any point: the new BAM goes
  on record just before it is exposed, beside the one it replaces, so whichever of the two a killed run leaves is known. The header proves nothing, since an edited BAM
  keeps it. `BamAnnotationWriter` adds the standard SAM `@PG` line (`ID:rigel`, `PN:rigel`, `VN:<version>`) as
  provenance alone, with nothing that differs from run to run, and leaves a header that HTSlib cannot parse as it was
  read, with a warning. Two independent run directories choosing the same external `--annotated-bam` are guarded without
  polluting external directories with `.rigel.lock`: existing 0-byte placeholders take a nonblocking exclusive `flock`
  (`_locking.empty_file_lock`) before index load, and absent targets publish via kernel-atomic `os.link`
  (`FileExistsError` → refusal, with `st_nlink == 3` crash recovery in `_Writer`).
- **Output integrity** (`outputs.py`, `cli.py`, `report/build.py`). For a new output path, `quant_command` waits until
  the index has loaded to create and lock it. A directory that has appeared in the meantime is used if it is empty and
  refused if not. For an existing directory, it runs read-only `preflight_run` (leaving refused legacy `0.8.2` or
  handwritten directories untouched without creating `.rigel.lock`, and refusing one that holds a product's name but not
  that file, which every run since `0.8.3` leaves), acquires `exclusive_lock`, and re-verifies `preflight_run` **before
  `TranscriptIndex.load`**, holding the exclusive lock through publication and optional annotation so legacy
  directories, lock contention, or unreadable/colleague-owned recovery journals exit immediately (`rc = 1`, no
  traceback). Shared readers (`report`, `export`) open an existing `.rigel.lock` read-only, make none, since no run
  starts beside a summary without one, and succeed cleanly on read-only run directories (with or without `.rigel.lock`,
  via external `-o`) while still refusing symlink/invalid locks and active writers. Under the exclusive lock,
  `begin_run` inspects every managed entry with `lstat` before unlinking anything, refuses symlinks, directories and
  special files, requires a matching `config_sha256` from a schema-13 `summary.json` before retiring an existing
  generated `config.yaml` and persists the verified digest before retiring the marker. Where available, a directory sync
  separates marker retirement from product removal. It records each new digest from the temporary YAML before
  publication. Only if the marker is absent may the journal verify the generated file. A missing digest or a changed
  file stops retirement. The run also persists restrictive POSIX permission ceilings through failed runs in a reserved,
  atomically published `0600` recovery journal (`.rigel-pending-modes.json`, validated strictly and merged only toward
  narrower access until retired after `summary.json` commits), carries `retired_modes` in `summary.json`, and updates
  `annotated_bam_published` in `summary.json` only after a verified annotated BAM is atomically published.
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
