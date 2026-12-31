# ROADMAP — the state and the next steps

Where the tool stands, what is open, in order, and which of its numbers somebody chose. The substance of an open problem
is in its GitHub issue (https://github.com/mkiyer/rigel/issues), how performance is judged in `SUCCESS.md`, what a user
has to know in `MANUAL.md` (*Known limitations*), what was tried and refused in `DESIGN.md` and `EQUATIONS.md`, and what
changed in `CHANGELOG.md`.

## The state

0.8.3 is the last release (2026-12-15). 0.9.0 is in development. `CHANGELOG.md` has what it changes for users, and
`MANUAL.md` (*Accuracy against 0.8.3*) how far either version is from the truth, by kind of library, with what got
worse.

Of the release bars (`SUCCESS.md`), on simulated libraries of 10 million fragments:

| bar | 0.9.0 |
|---|---|
| 1. Calibration is right at 5 % gDNA and above | On every row in scope but one. With strands, captured, 5 % gDNA, on the simulator's alignments, its error beyond what chance explains is 8.64 % of the gDNA, `(78,903 − 35,709) / 500,004`, for a target of 5 % (9.70 % in 0.8.3; issue #91) |
| 2. The controls without gDNA read none | Not met (accepted exception for 0.9.0 annotated counts; issue #160). In the six in scope 115 to 6,362 fragments are counted as gDNA on `a7eb0bd6` (worst case 6,336 on `ac504f86` after the Chebyshev strand integral; to be refreshed on the final single-commit broad comparison). The four with strands are further off than in 0.8.3, 181 to 3,689 → 1,379 to 6,362. `EQUATIONS.md` §9i has the cause, and a cure that was refused |
| 3. The lengths corrected for capture are right | In the controls in scope they differ from the uncorrected ones by a factor of 1.012 at most on the simulator's alignments and of 1.005 on STAR's |
| 4. No stratum in scope gets worse by transcripts | On STAR's alignments none does (below). On the simulator's one does, the uncaptured libraries without strands, 401,733 → 408,742 over four (accepted narrow exception for 0.9.0) |
| 5. At 5 % gDNA and above no worse than 0.7.1 | On 24 of 24 rows by transcripts and on 24 by genes. The closest, 0.7.1 → 0.9.0, are transcripts 223,646 → 147,677 and genes 21,841 → 15,681, both not captured, without strands, 5 % gDNA |

**The sixteen libraries of the ladder as STAR aligned them** (measured on `a7eb0bd6`; `6,362` → `6,336` on `ac504f86`,
to be refreshed on the final single-commit broad comparison), the same reads through both versions,
`--assignment-mode fractional`, 0.8.3 → 0.9.0, in fragments. The error of the gDNA pool has its sign. Those of the genes
and the transcripts are sums of absolute errors. *As one* counts near-identical genes as one gene (`SUCCESS.md`). Up to
half of the gene error of the uncaptured libraries lies between such genes.

| library | gDNA | genes | genes, *as one* | transcripts |
|---|---:|---:|---:|---:|
| without strands, not captured, no gDNA | 5,093 → 174 | 30,586 → 32,650 | 18,652 → 16,239 | 190,276 → 162,507 |
| without strands, not captured, 5 % | −11,351 → −7,857 | 32,296 → 35,054 | 21,173 → 20,167 | 187,022 → 175,849 |
| without strands, not captured, 50 % | −69,106 → −58,078 | 22,989 → 20,862 | 19,292 → 16,128 | 126,612 → 116,450 |
| without strands, not captured, 98 % | −145,567 → −152,132 | 10,857 → 9,984 | 10,479 → 9,496 | 29,149 → 28,433 |
| with strands, not captured, no gDNA | 3,689 → 6,362 | 25,761 → 27,252 | 15,034 → 15,893 | 186,055 → 160,370 |
| with strands, not captured, 5 % | −10,786 → −8,932 | 22,248 → 22,688 | 15,521 → 16,134 | 174,970 → 139,842 |
| with strands, not captured, 50 % | −79,974 → −76,364 | 18,305 → 19,206 | 13,040 → 13,088 | 116,347 → 105,293 |
| with strands, not captured, 98 % | −144,545 → −145,065 | 7,217 → 7,185 | 6,582 → 6,513 | 25,043 → 25,237 |
| with strands, captured, no gDNA | 1,184 → 5,290 | 225,488 → 225,635 | 204,274 → 203,836 | 822,594 → 823,297 |
| with strands, captured, 5 % | 8,249 → 13,579 | 106,297 → 75,160 | 78,356 → 58,779 | 615,686 → 454,966 |
| with strands, captured, 50 % | −6,087 → 8,393 | 80,119 → 64,743 | 67,843 → 53,596 | 280,211 → 230,735 |
| with strands, captured, 98 % | −40,839 → −29,525 | 31,505 → 32,274 | 30,914 → 31,576 | 48,294 → 47,082 |
| *deferred:* without strands, captured, no gDNA | 1,421 → 29,294 | 320,341 → 322,033 | 298,063 → 298,185 | 909,782 → 915,203 |
| *deferred:* without strands, captured, 5 % | −154,605 → 39,976 | 213,786 → 153,956 | 197,048 → 145,109 | 1,110,431 → 514,047 |
| *deferred:* without strands, captured, 50 % | −639,567 → −214,664 | 307,935 → 233,486 | 287,869 → 224,617 | 593,398 → 492,387 |
| *deferred:* without strands, captured, 98 % | −1,307,758 → −276,280 | 208,004 → 101,980 | 207,776 → 101,190 | 239,162 → 128,068 |

## Next

One line each, in order.

**Before the release**

1. Final single-commit validation on GitHub CI (Linux + macOS arm64), wheel/sdist rehearsal (`publish: no`), and one
   final broad comparison + mandatory Bar 5 verification. Issue #138 is settled (`a1559e03`: early exit in
   `gk7_integrate` when unsplittable width-floor panels exceed tolerance), and `_climb` is tightened (`4803f732`:
   `1e-12` tolerance + lazy rescaling on sparse low-loss libraries).
2. Owner rulings on the final single-commit numbers: per-place strand scatter (`DESIGN.md` §5.3) confirmed; mandatory
   Release Bar 5 (`0.7.1`) freshly verified **24 / 24 PASS** on transcripts and **24 / 24 PASS** on genes; Bar 1
   (`issue #91`), Bar 2 (`issue #160`), and Bar 4 (simulator-only unstranded/uncaptured) exceptions subject to final
   owner sign-off; organism scope ruled spliced eukaryotes only (bacteria/prokaryotes unsupported in 0.9.0;
   `issue #172`); supervised panel mode (`issue #191`) deferred post-0.9.0.
3. File-safety guards (`issue #186`: same-run `--annotated-bam` ownership bound to `.rigel.lock` inode with lasting
   `config_sha256` and single-pass hashing, strict external export/sim/rrna/index guards, moved-tree input protection),
   report/TPM clarity (`issue #157`, `issue #183` three honest capture labels, `issue #182` effective-length TPM KPI),
   opposite-strand splice-motif warnings in `rigel index` (`issue #174`), and Python/C++ P1 hardening (`issue #80`,
   `issue #148`) landed on the 0.9.0 release candidate with counts frozen at `4803f732` (Index Format 15, Schema 13);
   unified count/length consistency (`issue #177`, `issue #189`) and `tpm_fitting` (`issue #182`) queued first for
   0.9.1.

**The results**

4. Groups of near-identical genes in the tables, each with its sum (the owner, 2026-12-29; issue #34, issue #87). And
   why a counter that ignores gDNA is nearer to qPCR in uncaptured libraries (`MANUAL.md`, *Every library*).

**What gDNA and capture are measured against**

5. A level of gDNA pooled over all exons as the reference of capture, for few fragments lie between the genes.
6. A background from sequence that occurs once in the genome, for repeats fill the space between the genes.
7. A mappable share for each region, where a base now counts as observable or not (issue #10).
8. A background for each genome of a combined reference, so that one the sample does not hold lowers no other's.

**Captured libraries**

9. Why two halves of a captured library of archived tissue hold less gDNA than the whole (issue #23).
10. The fit of the captured places: two answers far apart, and a search that can miss the better (`EQUATIONS.md` §11b).
11. The ends of captured exons: calibration's error at 5 % gDNA (issue #91), and RNA there that is counted as gDNA.
12. Panels of few genes, and panels whose probes reach no end of an exon: capture missed or read in part (issue #118).
    What lies inside an exon on both strands evenly shows such a panel too. With the right chance for the library
    nothing else is needed: four such simulated libraries, off by 53,653 to 57,574 of 200,000 fragments, are then off by
    2,309 to 2,610. And why a recognised panel leaves two to three times as much of its gDNA among the RNA as an exome
    does at the same genes (real).
13. An exon under much RNA, read by each neighbour's likelihood at every level and not by one number (issue #83).
14. An amplified segment, which needs a background of its own not to be read as captured (issue #132).
15. Probes that need a long overlap: short exons are read too low, and their gDNA passes for RNA (issue #27).
16. The cap on what a junction adds, which is fitted apart from the exons beside it (issue #119).
17. Whether RNA was captured as gDNA was, in archived tissue with some 10 % gDNA, where nearly all places are read as
    captured alike and little is left that RNA could follow (`MANUAL.md`, *Three questions*). Captured RNA with 1 % gDNA
    or less: no exon shows the capture, and the readings rest on RNA (issue #1, issue #89). How much of it is counted as
    gDNA then depends on the annotation, more than in 0.8.3: 35,678 of 4.0 million fragments with GENCODE 50 and 81,148
    with GENCODE 44 (26,291 and 34,704; real, `MANUAL.md`).
18. Copies of a probe's sequence outside the genes: with them more gDNA passes for RNA, there and elsewhere (issue #3).
19. Whether a library was captured, reported apart from how far it is corrected (`issue #183`, `issue #190`): `rigel
    report` now separates three honest capture labels (`Seen on the exons`, `Seen in the RNA alone`, `Not seen`, with
    `exons_raised`) from applied gDNA correction power (`chance`), while calibrating full vs damped correction remains
    post-0.9.0 (`DESIGN.md` §7.2).

**Libraries without strands**

20. gDNA on captured introns: what crosses both ends of an intron bounds the RNA in it (issue #4).
21. How often RNA is spliced and how dense it is, as laws of the library (issue #21). One form lost (`DESIGN.md` §5.4).
22. The small part of the gDNA that a sparse library without capture gives to nascent RNA (issue #82).
23. A warning where the capture of a library without strands may have been missed, as with a small panel (issue #4).
24. Uncaptured ones taken for captured: exon ends that the annotation misses, much antisense RNA (`EQUATIONS.md` §7.4).

**Strands and small libraries**

25. RNA that is lost to gDNA where strands are kept and gDNA is scarce (`EQUATIONS.md` §9i), above all on small panels.
26. A small library with weak strands can have two answers that confirm themselves: the solve trains the law it reads.
27. The strand rate: its error, which all places share (`DESIGN.md` §5.3), and that short fragments err more often.
    Counts averaged over what is not known of the rate cure the five worst small libraries with weak strands (simulated:
    one pair moves 18 to 1,426 fragments, for 11,328 to 22,790), at the price of a calibration for each rate.
28. One prior for no RNA and for RNA of one strand, on exons that genes of both strands reach (issue #42).
29. Fragment lengths counted by junction, so that the fragments of one spliced molecule count once.
30. RNA on the strand opposite a gene, all of which is counted as gDNA (issue #12). Genes that the annotation has on
    the wrong strand are now warned of by `rigel index` when canonical opposite-strand introns (`CT..AC` / `CT..GC` vs
    `GT..AG` / `GC..AG`) outnumber annotated-strand introns (`wrong_strand_genes` in `manifest.json`; issue #174).

**Spliced fragments**

31. The bases beside each junction in the index: a read's own base then shows whose it is, and less spliced RNA is lost.
32. Annotated gaps of four bases and more that every read runs through, and that stay introns.
33. gDNA that an aligner splices, at processed copies above all (issue #140).
34. Reads spliced within a microhomology, for which calibration needs a channel of its own (issue #120).
35. What one splice certifies: a whole exonic block, to the end of the longest isoform.
36. The room of a junction, taken from the longest isoform, expressed or not: too many splices can be expected of it.
37. A pair with an unsequenced middle, whose path its length alone decides: gDNA can be drawn as spliced.
38. A gene model for the light strand of the mitochondrial genome (issue #122).

**The EM**

39. A prior as strong as calibration knows the locus, where it now counts for one fragment a unit (issue #30).
40. One gDNA rate for a locus that joins thousands of genes, and the time that it takes (issue #78, issue #79).
41. Isoforms that differ by little more than their ends (issue #86), and nascent spans that overlap (issue #13).

**Time, memory and checks**

42. Where the peak and the time of a deep library lie now (issue #39), and of repeats at over a hundred places.
43. The genome opened once when an index is built, by a `.fai` of its own, so that none beside it is needed or refused.
44. Real libraries that HISAT2 or minimap2 aligned, and a genome with gaps in its exons: no test set holds one.
45. An alignable store for the ladder's genome, so that its STAR rows run as a user's do.
46. Keep regression gates green on narrow-posterior lattices, two-strand adaptive quadrature, and strand-only solves
    (settled in 0.9.0).

## Chosen numbers that are left

Somebody chose these, and no library shows them. Those with a name are run settings (`config.PipelineConfig`,
`config.IndexConfig`), fields of `config.CONSTANTS`, which give the reason for each value, or constants of
`native/constants.h`.

*What it moves* is the sum by which the counts of the genes change, in fragments, if the number is halved or doubled or
varied as said: the most of seven real libraries of a supported kind, one to six million read pairs each, and after the
semicolon in captured RNA with as much captured DNA and no strands. These are orders of magnitude. They were measured on
a version of 2026-12-28 (`b9f728b6`), before the last changes to the evidence for capture, the strands, the lengths and
the background. Near-identical genes count one by one in them, but for the copies of the ribosomal repeat, so part of it
lies between such genes. Sequencing one of the seven again would move 33,000 to 93,000.

| what is chosen | name | value | in 0.8.3 | what it moves |
|---|---|---:|---|---:|
| How often a place leaves the gDNA background for a reason of its own: an intron, one end of an exon, a place where only gDNA may lie | `calibration.intron_departure_prior` | 0.01 | the same, for introns and the background | 19,000; 54,000 |
| Refits of the law of gDNA's density, settled or not (`EQUATIONS.md` §9i) | `calibration.calib_refit_iters` | 3 | the same | 6,000; 160,000 (two, six) |
| The longest fragment | `scan.max_frag_length` | 1,000 | the same | 12,000; 24,000 (800, 2,000) |
| What a base outside a transcript costs | `scoring.overhang_alpha` | 0.1 | the same | 4,000; 3,000 (0.03, 0.3) |
| The part of the best likelihood below which a candidate is dropped | `scoring.pruning_min_posterior` | 0.0001 | the same | 2,000; 500 (a tenth, ten times) |
| EM steps at most, and the change at which the EM stops | `em.iterations`, `em.convergence_delta` | 1,000, 0.000001 | the same | under 100; 130 (the steps) |
| How many bases apart the ends of two nascent spans may lie that count as one | `IndexConfig.end_tolerance` | 20 | the same | not varied |
| How many genes have exons that RNA raises as captured gDNA would (two in 10,000 in 109 uncaptured libraries, eleven in the deepest public one) | `CONSTANTS.calibration.raised_by_rna` | 0.001 | new | `EQUATIONS.md` §7.4 |
| How many of these may have it on both strands: a bound that no library shows, and the smaller it is the fewer genes decide | `CONSTANTS.calibration.rna_on_both_strands` | 0.125 | new | `EQUATIONS.md` §7.4 |
| What is added to the fragments that the gDNA background is read from, and to either side of the share of its regions that RNA reached | `CONSTANTS.calibration.background_rate_shape` | 0.5 | the same | under 100 |
| Objects with RNA, and without, that count beside those of a class | `CONSTANTS.calibration.presence_pseudo_slots` | 1 | the same | under 100; 120 |
| How well an object's gDNA has to be known for it to train the density law, as a variance of the logarithm (by the middle half of its posterior) | `CONSTANTS.landscape.located_var` | 1 | the same, by the whole posterior | 800; 9,000 |
| The spread, in decades, beyond which such an object counts for less (by the central 95 %) | `CONSTANTS.landscape.reliability_sd_decades` | 0.15 | the same, by the whole posterior | 4,000; 18,000 |
| The width of a kernel of that law, by the distance to its k-th neighbour, and the least k | `CONSTANTS.landscape.knn_scale`, `min_neighbours` | 0.5, 2 | the same | 250; 3,000 (the width) |
| Unknown bases in a row that are a gap of the assembly (`DESIGN.md` §2.1) | `CONSTANTS.fragment_length.min_gap_bases` | 100 | 1 | not varied on these |
| The least room that a transcript's TPM is divided by | `CONSTANTS.fragment_length.min_effective_length` | 1 | the same | not varied |
| Bases between two exons that make an intron | `MIN_INTRON` | 4 | 1 | 1,100; 3,900 (1, 8) † |
| How often two neighbours hold one composition | `PREMISE_HOLDS` | ½ | new | 4,000; 9,000 (¼, ¾) |

† Measured on the rule as it is now, with an index built for each value. All 27 gaps of 11 to 35 bases in Ensembl's worm
annotation that five reads or more of four public libraries cover were read straight through, 1,271 times, and never
skipped. With every gap under 36 bases closed 4,060 fragments at most move between genes in the seven libraries, and in
the worm's 782 between genes and 10,300 between transcripts.

**Even odds.** Where nothing shows which of two explanations is the likelier, each is taken to be as likely as the
other. These stand in the code as ½, about which `tests/test_constants.py` does not ask:

- Where the readings are no capture, the library was captured or it was not, and if it was, its exons are raised or they
  are not. So raised exons count for capture at four to one at most (`capture_eff_length.fit_capture_response`).
- Where RNA follows no reading, the readings are no capture, or they are and the panel covers its genes evenly. So RNA
  counts against capture at two to one at most (the same). This is worth most in archived tissue (`EQUATIONS.md` §11).
- RNA follows none of the differences among captured places or some part of them; it was captured as gDNA was or in
  part; and RNA of a gene that the annotation describes badly is uneven in its own way or differs as the readings do
  (the same).
- A library was captured or not, before anything is read (`calibrate._exons_raised`).
- It keeps its strands or not, and a junction lies as annotated or turned round (`junction_fit`).
- On an object with a gene on one strand alone there is RNA of that gene or none, and beside RNA of the other strand
  there is gDNA or RNA of the gene (`other_strand`).
- A fragment that crosses the end of an exon belongs to the exons' law of density or to the other (`landscape`).

**What counts for one, and what is left out.**

- The EM's prior counts for one fragment for each that may be gDNA (`pipeline.em_pseudocounts`; 21,000; 16,000).
- A gene, with those that no gap parts from it, is one piece of evidence on capture. A junction is one at most on the
  strands, and one of average depth a half. A region between genes is one on gDNA's lengths. The region that shows most
  is left out, and the next ones too where the rest then shows it more clearly. So is the one spliced fragment that
  shows most of RNA's (`calibrate`, `junction_fit`, `fl`).
- One case for and one against stand beside the shares that the capture reader fits (`capture_efficiency._agreement`,
  `other_strand`), and one object of which nothing is known beside each law of gDNA's density (`landscape`).
- The gene with the most RNA counts as the next one does where the level of capture is read (`_saturated_level`).
- An exon trains the exons' law of density in full once one splice more than are seen is missing
  (`calibrate._SweepInputs.known`).

**Which number stands for a law.**

- An object's gDNA share is the median of a mixture that may hold no RNA (the mean: 12,000; 280,000), and its enrichment
  the median of one that may be 1.
- The middle half of a posterior shows whether an object's gDNA is known, and its central 95 % how well (`psi_kernel.h`;
  4,500; 86,000 with 40 and 80 % for the half, and 900; 39,000 with 80 and 98 % for the 95).
- The laws of the background are averaged on the square root of their rates, and gDNA's level varies between the genes
  by no more than its own size, as a captured level does from place to place (`gdna_density`, `capture_efficiency`).
- The strands of a library count one standard deviation nearer to ½ than they are read (`strand_balance`).
- What is unknown of the share of genes that are misread, and of the part of the capture that RNA follows, has a
  straight line for its density (`fit_capture_response`).
- One octave is as likely beforehand as another for the level of the RNA that raises a gene's exons (`_exons_raised`),
  and one number as another for how many independent reads those of a junction are worth (`junction_fit`).

**What still switches at a limit**, each object for itself:

- An enrichment is 1 until the object is likelier captured than not (`DESIGN.md` §7.2, statement 4).
- An object is all gDNA once *no RNA* holds half of its posterior.
- A neighbour's level of RNA crosses only where a junction, the strands or an intron's count make RNA likelier than
  none. How far the two may differ is read off both strands, or off this one alone where the other likelier holds more.
- One annotated transcript of one exon turns the evidence of missing splices off there.
- Where no exon lies beside an intron the exons show nothing of capture.
- Where fewer than two genes show capture its level is the one that was fitted.
- A region without a gene is listed or not, and four warnings are given or not. Two concern libraries without strands:
  the one on capture, given where the chance of it times what the strands do not show exceeds one half, and the one on
  regions without a gene, which gives way to a line in the log where such a library is likelier captured than not. The
  others concern strands that show nothing and fewer than 20 spliced fragments (`CONSTANTS.qc.strand_min_observations`).
  No count switches at any of them.

Not listed: what a method is resolved to (grids, nodes, tolerances, steps), budgets of time and memory, floors against a
division by zero, and what the report shows.
