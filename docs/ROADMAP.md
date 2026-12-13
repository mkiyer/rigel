# ROADMAP — the state and the next steps

The tool's state in one paragraph, the claims that still hold with the instrument that re-derives each, and the ordered
next steps. Every open problem's substance is in its GitHub issue (https://github.com/mkiyer/rigel/issues); how
performance is judged is `SUCCESS.md`; the changelog is git.

## Main, 2026-12-13: toward 0.8.3

Main holds, unreleased on top of 0.8.2: a deep library's memory (issue #39), the fixes of a full code review (issues
#93–#115), the crash fix of issue #111, a cleanup that moved no number (issues #116, #80, #81), the capture reader of
issue #118, the short-anchor rule of issue #117, calibration's binomial strand term, and four defects of the reader
that two outside reviews found (issues #126, #127, #128, #109). Every number below is Armis2's draw on this tree
unless it says otherwise.

The reader (2026-12-10; `DESIGN.md` §7.2, `EQUATIONS.md` §11) replaces the one of issue #92, which decided once for the
whole library and missed small and scarce panels. It fits the library's genic gDNA as two regimes, an uncaptured
background and captured levels above it, and reads each region and boundary from its own gDNA count against them. No
object borrows from a neighbour. Two library weights temper every departure: whether gDNA is measurable where the reads
are, and whether the capture the gDNA claims accounts for the library's RNA. The junction rule, the junction cap fit
and the length tables are unchanged. The reader runs after calibration's last sweep, so calibration's counts did not
move: bar 1's stranded capture-ON 5 % row read 9.29 % on the laptop's draw then. It reads 10.23 % on this tree.

Measured on 55 simulated libraries, pinned and fractional, in fragments, against the reader it replaces:
- On 53 libraries the two agree: no gDNA pool total moves by more than 1,000 fragments.
- On the 10-gene and 50-gene panels, gDNA called RNA falls from 145,429 fragments to 24,372 of 1,000,000. Gene error
  falls 6,000 and transcript error rises 280,000, all of it on the 10-gene panel, which is read at a weight of 0.58.
- Over the 50 in-scope libraries, each pool's absolute error summed: gDNA 558,737 (was 679,811), nascent RNA 1,165,532
  (was 1,132,108), annotated RNA 992,603 (was 896,620). Gene absolute error is 2,527,930 (was 2,547,614) and transcript
  absolute error 18,340,735 (was 17,926,175).
- At 5 % gDNA under stranded capture, transcript error is 21,810 fragments higher on the simulator's alignments and
  34,805 higher on STAR's, of 10 million; gene error is 5,542 lower and 2,164 higher. The cost comes through the
  junction cap fit, which prices a short exon region with no gDNA of its own as uncaptured (issue #119).
- With no capture model the eight stranded capture-ON libraries of 10 million fragments carry 9,642,345 fragments of
  gDNA pool error, 7,768,386 of gene error and 10,809,471 of transcript error. The reader brings those to 125,545,
  462,751 and 2,771,839.

Neither reader touches the largest errors on these libraries: the gDNA pool's deficit on unstranded capture ON, the
deferred stratum (131,000 to 876,000 fragments a library); the gDNA pool's deficit on STAR's alignments without capture
at 50 % and 98 % gDNA (80,000 and 144,000); annotated RNA called nascent on the 50-gene panel (370,000, one gene;
298,000 with issue #117), which the strand term below takes to none; and gene error under capture with no gDNA to read
it by (201,000 to 294,000 a library).

**Calibration's strand term is the binomial (2026-12-13; `DESIGN.md` §5.4, `EQUATIONS.md` §5.1).** It was a Gaussian
whose variance was fixed at the slot's incoming belief, which held a stranded library's deep strand counts looser
than they are where both strands may hold RNA. Measured on 82 simulated libraries, pinned and fractional, beside main
with issue #117 on the same reads:
- stranded capture ON, 33 libraries: gene error 1,552,241 (was 1,870,542), transcript error 14,467,993 (was
  15,431,525), and the gDNA booked rises on 29 and falls on 2, by at most 594 fragments;
- the 50-gene panel's annotated RNA called nascent goes from 298,453 fragments to none (its nascent pool's error is
  −1,882), and its gene error from 314,530 to 19,084;
- stranded capture OFF, 19 libraries: gene error 219,006 (was 218,673), transcript error 1,760,854 (was 1,740,228);
  on the unstranded libraries no gDNA pool moves by more than 22 fragments (the solve is passed the measured sense
  fraction, 0.4999 on one, where the strand channel is ruled dead);
- its costs: transcript error at 1 % and 0.5 % gDNA under stranded capture is 188,382 and 122,435 fragments higher;
  at 5 % gDNA gene error is 6,454 higher and bar 1's row reads 10.23 % where the same reads read 9.79 %; a library
  with no gDNA books up to 665 more fragments of it.

Two other simplifications of the solve were measured beside it and refused (`DESIGN.md` §5.4).

**Four defects of the capture reader, fixed (2026-12-13; issues #126, #127, #128, #109).** Two outside reviews found
them; none changes what the reader is. A rejected object no longer enters the library weights, the library test's
rival background is searched over its whole range, the saturated level is computed in logs, and a junction is priced
no lower than the least object it touches. That junction floor was measured on 2026-12-11 and dropped: it moved
138,925 fragments of annotated RNA to nascent RNA on the 50-gene panel. With the binomial strand term it moves no pool
there, and keeping it is the owner's call. Against the binomial on main, the four move no capture weight by 0.001 and
no gDNA pool by more than 12 fragments; gene error moves by +21 and transcript error by +5,134 over the 82 libraries.

The reader on real libraries, calibration only (Armis2, index format 14, 2026-12-13; issue #121). The VCaP mix reads a
capture weight of 0.006 at 1 % depth, 0.90 at 10 % and 1.00 at full depth. Of eleven cfRNA capture libraries, eight read
0.01 to 0.11 and three 1.00 (one of the three measured on main only). **Deep K562, which is not captured, does not stand
down: its weight was 0.62 at 81 million pairs before issue #117** (the run on this tree was still queued at landing;
0.07 at 2 million). Fifteen regions hold 16.9 million of the 17.5 million fragments calibration books as gDNA there: the
ribosomal DNA repeats and three mitochondrial genes, which stand tens of thousands of times above the background and
read as a captured level (issues #121, #122). What ships stated is in `MANUAL.md`, Known limitations.

Issue #117's short-anchor rule (2026-12-12; `DESIGN.md` §3.1–§3.2, `EQUATIONS.md` §16.5) stops an aligner's splice
from counting as certified RNA where the genome proves no splice:
- A spliced alignment whose blocks past an annotated junction all lie within the junction's microhomology is read
  unspliced.
- A read's run into an intron is priced at the library's own mismatch rate, as far as the exon across reaches.
- The index format is 14.

Measured against main without it on the ladder, every row but the one without gDNA, in fragments (the pools' summed
absolute error, then gene and transcript absolute error):
- **STAR's alignments:** −10,586 / −5,062 / −26,706 unstranded without capture; −13,923 / −7,285 / −29,525 stranded
  without capture; +36,971 / +7,021 / −17,655 stranded under capture, where more nascent RNA is booked as annotated
  (issue #89).
- **The simulator's alignments:** +5,485 / +94 / −410, +899 / +626 / +1,280 and +3,882 / +626 / +3,990.
- **Calibration at 5 % gDNA:** bar 1 rises 0.36–0.47 points on the simulator's alignments and 0.06–0.40 on STAR's.
  The stranded capture-ON row reads 9.33 → 9.79 % on Armis2 (issue #120).
- **VCaP:** 7,678 more of its 4.9 million DNA read pairs are called RNA (0.16 %), and the gDNA estimate falls 13,310
  fragments.

Retrocopies and template switching, #117's other two mechanisms, stay open there.

## 0.8.1 release assessment, 2026-11-30

The no-RNA hypothesis is implemented at exactly 100% gDNA. The full production calibration target remains open.
On the simulator's stranded capture-ON 5% row, absolute error over regions and boundaries is 81,311 against a
chance floor of 34,844.5 and 500,004 true library gDNA fragments. This gives 9.29% against the 5% target.
An additional 21,467 object-count errors must be removed at the same floor to pass. The largest residual is at
exon–exon boundaries (32,963). Adding the no-RNA hypothesis increases error most at intron–exon boundaries
(23,238 to 25,013).

The next capture design needs a local DNA rate with uncertainty on the fragment placements available to each
object. In two controlled substitutions on that row, a separately simulated library with the same capture prep
and known DNA origins brought the score to 4.85% and 4.93%. Estimating the donor counts and both library totals
with Rigel gave 5.42% and 5.89%. Each substitution changes only calibration's final density factor and refits the
RNA-presence probabilities. A routine single-library analysis must learn that information from its own DNA
evidence. The effective-length calculation must integrate the same capture model over each template's placements.

## 0.8.0 development and validation history

`src/`'s numbers are 1f97ff96's, the tree with the junction cap (2026-11-13, `DESIGN.md` §9.2) and the EM's gDNA share
over one tally (2026-11-14, §9.3), with the capture weight landed on 2026-11-15 (§7.2): the capture reading is raised to
the share of the library's reads whose own gDNA would show. That tree is the baseline every change is now read against.
It reproduces the prototype's rows exactly on the 94 rows of its screen: the 56 of `SUCCESS.md`, the test chromosome's
depth panels and the one-probe panel, pinned and fractional. Against 1f97ff96, transcript / gene error:
- At 5 % gDNA and above the weight is 0.98–1.00 under capture and 0.87–1.00 off it, and no in-scope whole-genome row
  rises by more than about 1 %: the largest rise is the simulator's stranded capture ON 5 %, genes +1.0 % (+518). Off
  capture a weight below 1 removes some of the shipped reader's false capture (STAR stranded capture OFF 5 %: genes
  −7.4 %). The deferred stratum's simulator g98 rises +1.0 % / +1.2 %.
- The hole between 0 and 1 % gDNA under capture closes on genes. The low-gDNA panel's stranded capture ON 0.1 % reads
  1,049,271 / 228,305 against the no-capture line's 625,202 / 232,081 (before 4,662,866 / 438,698): transcripts stay
  1.7× the line, which the release ruling reports and does not require. At 1 % the reading stands (weight 0.97).
- STAR's zero-gDNA rows fall: stranded capture OFF, the switch row, 1.90 M / 415 k → 0.78 M / 120 k (the line 0.20 M /
  27 k); stranded capture ON 1.19 M / 386 k → 0.67 M / 250 k; unstranded capture OFF 342 k / 147 k → 256 k / 55 k. The
  switch row stays about four times the line, because calibration's false gDNA counts as visible there
  (issue #1).
- The one-probe panel keeps its probe from 5 % gDNA up: weight 0.96–1.00, genes within 0.2 %.
- The test chromosome's transcripts move by up to 5 % with its genes and pools flat, which is
  issue #34. At 1/100 depth the weight falls even at 5 % gDNA (0.44 under capture),
  and the genes there improve (−38 %).
- On three real captured cfRNA libraries the weight is 0.25, 0.95 and 0.32. On the 93 %-gDNA one it calls some DNA RNA
  (issue #2).

The scan phase landed on 2026-11-18: the splice blacklist is retired (`DESIGN.md` §0b), a leading intron keeps every
later junction's ends, the splice census counts fragments, and a multimapper's candidates are pruned within each
place. Pinned and fractional, against the tree before it:
- On the simulator's alignments nothing moves: the four ladder identity references and the test chromosome's 90 rows
  are bit-identical.
- On the STAR rung only the pruning acts. Pools move by under 100 fragments on every row but stranded capture ON, and
  transcript error by −0.2 % to +1.0 % (it rises on 12 of 16 rows). At stranded capture ON the kept candidates link 19
  to 40 more loci into the one locus that holds most of the row (issue #78), where the EM stops at its cap
  (issue #34). What holds at a tighter stop is gDNA −435 (g05) and −693 (g50) fragments, mostly into nascent RNA.
- On the VCaP mix, whose BAM was aligned at STAR's defaults, the retirement moves 2,398 more DNA fragments into
  annotated RNA (issue #7); the pruning moves under 250 fragments of either library.

The intron abundance model landed on 2026-11-19 (`DESIGN.md` §5.4, `EQUATIONS.md` §7.1–7.2): every intron's count is
read against the gDNA law of the library's own intergenic regions, with a departure prior a stranded library measures
from its introns' strands. Pinned and fractional, against the tree before it:
- On unstranded capture OFF transfer now beats silent on every row. Calibration's Σ|gDNA error| on the ladder falls
  from 618,686 to 337,648, and the simulator's gDNA net from −325,530 to −77,872 fragments. The worst in-scope library
  net goes from −3.03 % to −1.76 % of the library's gDNA.
- The stranded strata hold, transcripts and genes within 0.7 %, and the annotated library net holds and fails on the
  same rows.
- On the VCaP mix the introns' strands read the departure prior as 0.995, so the model steps aside there: every pool
  is within 79 fragments of the tree before it.
- STAR's unstranded capture OFF transcripts rise from 657,739 to 711,513, all of it g05's giant locus at the EM's cap
  (issue #34, issue #78); every other row of that stratum improves.
- Sparse unstranded libraries book about 1 % of their gDNA as nascent RNA (issue #82). The deferred stratum's annotated
  error rises from 430,814 to 520,047 on the simulator's alignments (issue #4).

All five identity references are re-frozen on this tree (`TESTING.md` §6).

The capture reader's first fixes landed the same day. The junction cap counts a transcript once per region where the
mask splits an exon (issue #61). An efficiency of exactly 1 gives RNA's own length, and only capture's excess over 1 is
carried between length tables (issue #65). A landscape trained on anchors alone reads one basin, gated by a test
(issue #6, which no longer reproduced). Off capture the identity references are bit-identical; under capture
transcript error moves by at most 0.35 % and gene error by 0.9 %, and the annotated library net holds and fails on
the same rows. The
capture-ON references and the VCaP mix's are re-frozen on that tree.

The capture reader's clamp went on 2026-11-20 (`DESIGN.md` §7.2), on the owner's go with its cost stated: an object
reads its own level, not its enriched basin's peak. Pinned and fractional, against the tree before it:
- Under stranded capture the annotated library net is below 0.7.1's on every row at 5 % gDNA and above but the
  simulator's g05 (+27,644 → +18,647, against 18,082). The simulator's g50 goes
  from +53,207 to +30,002, its g98 from +25,398 to +18,575 and STAR's g50 from +34,964 to +22,297.
- Transcripts on that stratum rise 4.6 % on the simulator and 9.7 % on STAR, 24 % and 29 % at 5 % gDNA, where
  fragments move between the isoforms of genes with many (issue #83); genes fall 5.0 % on the simulator and
  hold on STAR. Bars 3 and 4 fail against the clamped reader there.
- Off capture the simulator's rows are unchanged to the digit. STAR's rows that read a false capture level rise by
  up to 1.5 % (issue #1); its zero-gDNA switch row reads 2.2 times the no-capture line on transcripts and genes.
- On the VCaP mix, DNA called annotated RNA falls by 4,990 fragments and RNA-library fragments called gDNA rise by
  8,899.

The capture-ON references and the VCaP mix's are re-frozen on that tree.

A locked object reads its strands, landed on 2026-11-21 (`DESIGN.md` §5, `EQUATIONS.md` §7.3; issue #1), after the
simulator's probes came to bind by their own GC and the capture panels were regenerated. Pinned and fractional,
against the tree before it:
- Every unstranded row, STAR at 98 % gDNA and every ladder and fl-gap row on the simulator's own alignments are
  bit-identical.
- On STAR's stranded rows transcript error falls on all six, most at no gDNA (431,143 → 287,469 off capture), and
  gene error rises on one, 5 % under capture, by 421 fragments, in duplicated gene families multimappers join into
  one EM locus.
- On the VCaP mix the DNA-origin share holds: 0.257245 against 0.257226, the truth 0.2518. Its identity reference is
  re-frozen on this tree.

The cuts' prices landed on 2026-11-22 (`EQUATIONS.md` §11, the best part; issue #76). An RNA placement that leaves a
cut's exons across a junction is priced at that junction's crossing level, read from the gDNA at its two splice sites
and capped by the junction cap, where gDNA's own placement there ran into the intron. Calibration does not move.
Pinned and fractional, per object, against the tree before it:
- Stranded capture ON, the annotated over-call per locus: simulator g05 25,142 → 20,972, g50 34,802 → 21,903, g98
  flat; STAR g05 11,104 → 8,849, g50 27,385 → 16,119, g98 29,672 → 25,796. The mass leaves annotated RNA mostly for
  nascent RNA, which holds no junction: simulator g50 annotated −18,577, nascent +15,019, gDNA +3,558.
- On the 24 in-scope rows at 5 % gDNA and above, transcripts fall on 8, rise on 3 and hold within 0.1 % on 13. The
  ruler's gDNA / isoform gap closes (g05 1.138 → 1.104, g50 1.049 → 1.007).
- It costs where the capture reading is false or thin and passes that level on: STAR unstranded capture OFF 5 %
  transcripts +9.8 % (that stratum +4.6 %, bar 4), STAR stranded capture OFF at no gDNA genes +4.7 %, 0.1 % gDNA under
  capture transcripts +7.7 % and genes +2.2 %, and a probe across the junction alone (the junction-probe design)
  transcripts +3.4 %.
- On the VCaP mix the DNA-origin share is 0.257370, and 6.3 % of the transcript mass moves between isoforms (genes
  0.30 %), which no truth there can score.

The index's one rule landed on 2026-11-23 (`DESIGN.md` §2.2): nascent entities whose start and end sites each lie
within `--end-tolerance` are one entity, transitively, and a single-exon transcript is its own nascent RNA. The suite
index's spans fall from 6,919 to 6,788. On the ladder's 16 conditions, on the same reads, pinned and fractional, the
in-scope transcript error moves −4,117 fragments and genes −50, every row within the EM's near-tie noise. The E-step's
row merge, a speed-up held to the tolerance (issue #84), landed beside it. The design phase on fused loci and the
EM's cap then closed for 0.8.0 (the owner, 2026-11-24): VBEM ships (`DESIGN.md` §9.6), MAP with removal by evidence is
issue #86, and annotated aliases are issue #87.

The validation of ec996bba is closed. On the 16-condition ladder, on the simulator's
alignments and on STAR's, HEAD beats the tagged 0.7.1 in the three in-scope strata: Brier 0.23–0.88 of 0.7.1's on
identical reads, and transcript error 0.10–0.47 of 0.7.1's. It also states eight failures, each an open entry
but those marked closed:
- unstranded sparse capture, where most true gDNA is called RNA in every build, and the deferred stratum (unstranded ×
  capture ON) (issue #4);
- capture outside the annotation's partition: with exact probe copies, gDNA called RNA rises ×2.7–2.8 at stranded
  capture ON, mostly away from the copies (issue #3);
- on STAR at g00, the capture tail, whose few uncertain gDNA bookings swing ×2 across draw seeds, and the switch row,
  where under 0.1 % of templates move transcript error ×9.5, worse than 0.7.1
  (issue #1). With the capture weight both beat 0.7.1 on the pinned seed (the
  switch row 0.78 M transcript errors against 1.38 M), and the switch row stays four times the no-capture line;
- two gene regressions against 0.7.1, both closed: STAR g98 κ0.99 OFF with the share over one tally (37,304 → 7,595,
  against 22,898), and the STAR g00 tail with the capture weight (386 k → 250 k against 328 k, one seed);
- VCaP exome DNA called RNA ×1.48 against 0.7.1 on identical reads (issue #5);
- annotation omission: unannotated unspliced RNA booked gDNA, and retained genes damaged ×1.4–3.0
  (issue #12).

Every error is read per object (the owner, 2026-11-21; `SUCCESS.md`). On the panels rebuilt 2026-11-25 from
2ad72b98, against 0.7.1 re-scored on the same reads, at 5 % gDNA and above, on every in-scope row of the ladder on both
inputs and of both fl-gap panels, HEAD's error is below 0.7.1's on transcripts (at most 0.71 of it) and genes (0.64),
so bar 5 holds, and on each pool per locus (annotated 0.69, nascent 0.64, gDNA 0.70). A library net still misses where
0.7.1's cancels: at STAR's stranded capture-ON 50 %, its annotated −10,319 is +9,564 over and −19,883 under across
loci, against HEAD's +13,291 (+16,878, −3,587). Below 5 %, stranded capture ON at 0.1 % gDNA is worse than 0.7.1, with
about 80,000 nascent fragments read as annotated (genes 203,765 against 176,340), on the no-capture line too.

Calibration per object, Σ|P − O| less chance as a share of the library's gDNA: at 5 % gDNA 4.6 % unstranded capture
OFF, 4.6 % stranded capture OFF and 9.2 % stranded capture ON, which fails bar 1; at 50 % and 98 %, and on both fl-gap
panels, at most 2.8 %.

Historical ruling (the owner, 2026-11-04): no preview shipped — 0.8.0 waited for every `release-blocker` issue before
shipping (now released through 0.8.2). The validation's receipts are in `$RIGEL_RUNS/prototypes/2026-11-02_preview_validation/`, the re-score's in
`$RIGEL_RUNS/prototypes/2026-11-25_v071_rescore/`, and the per-object scores in
`$RIGEL_RUNS/prototypes/2026-11-25_objects/` and `$RIGEL_RUNS/reports/ladder_inputs_2026-11-25/`.

## Claims that hold

| claim | re-derived by |
|---|---|
| HEAD beats 0.7.1 on transcripts and genes on the ladder's three in-scope strata, on both inputs | `quant_accuracy.py` per stratum, pinned and fractional, `--bam` for the STAR rung, beside the tag |
| HEAD's source probabilities beat 0.7.1's by the proper score on identical reads, and most of the exchange is compatible with approximately calibrated source uncertainty at the resolution tested | `scripts/design/paired_score.py` per stratum |
| At 1/10 depth every row of the test chromosome's depth panels holds its gDNA, and dense probe panels hold. At 1/100 depth stranded capture ON at 1 % and 5 % gDNA does not (issue #23) | `quant_accuracy.py` on the test chromosome's depth and probe panels |
| Calibration's library gDNA is near truth on the in-scope strata; its per-locus count errs both ways, mostly its own error rather than the pooled share | `calibration_vs_oracle.py`, `prior_vs_oracle.py` |
| Under capture the capture reader carries most of the accuracy, and at STAR g00 most of the error | `quant_accuracy.py --bam` beside `--arm no_capture`, `ruler_vs_truth.py` |
| The transfer policy beats silent on unstranded × capture OFF, unstranded × capture ON, and the contaminated stranded rows | `policy_benchmark.py --panel ladder` |
| A refactor or speed-up is a numeric no-op | `rename_identity.py --check` against the frozen reference |
| Every instrument runs and regenerates | `preflight.py --full` |

## Next

0.8.1, released 2026-11-30 (tag `v0.8.1`), ships the no-RNA hypothesis and the simulator's uneven gDNA background,
with bar 1's stranded capture-ON 5 % row stated as 0.8.0 stated it (the owner, 2026-11-30). The release tree's scores
are the review's: 44 pinned end-to-end rows beside same-build controls without the hypothesis, and calibration on
every ladder and side-panel row (`$RIGEL_RUNS/prototypes/2026-11-30_no_rna_landing/review/`). 0.8.2, the same day,
fixed the conda build only.

0.8.3 is the next release (the owner, 2026-12-07), and it depends on the capture reader of issue #118 (the owner,
2026-12-10), which main holds. The reader's bar is the owner's (`DESIGN.md` §7.2): no catastrophic failure on any kind
of library, genes held where gDNA is absent or scarce, simple and robust. Two outside reviews of the reader
(2026-12-13) are tracked finding by finding in issue #137. Before 0.8.3 is tagged:
- the reader's fit (issue #118). Its row work runs natively on calibration's threads with the same numbers and steps,
  so calibration takes 6.0 s at 12 threads on the ladder's stranded capture-ON 5 % row (the fit in NumPy: 59 s; the
  previous reader: 1.7 s) and 75 s on the VCaP mix (526 s; 47 s). What is left is the step count, up to 2,853 steps to
  the tolerance, as the mixture over the captured levels converges linearly. An accelerated EM, or a direct solve of
  the mixture's weights at each step, would stop at another point within the tolerance, so it moves the readings: it
  is judged on the ladder against truth, and it is the owner's call. Neither is built or measured;
- the strand term's time (issue #134). Calibration alone, back to back on one Armis2 node at 12 threads (2026-12-12,
  before issue #117), takes 30.0 s where it took 26.2 s on the ladder's stranded capture-ON 5 % row, 14.8 s where it
  took 11.5 s without capture and 43.2 s where it took 39.0 s unstranded (one thread: 184 s against 153 s, 120 s against
  85 s, 225 s against 202 s). The binomial costs two logarithms a cell, and a strand-only row finds each end of its
  window by bisection. A closed-form start for the window is a speed-up held to the tolerance, not a change of method;
- the reader stands down on a deep uncaptured library (issue #121). On K562 at 81 million pairs it read a weight of 0.62
  before issue #117 (above), measured with the binomial. One object carries each of its two library numbers: an intron
  inside a ribosomal DNA repeat, with 9.5 million fragments all booked gDNA, supplies 58 % of the visibility's average,
  and one mitochondrial rRNA exon, with 5.5 million RNA fragments and under one fragment booked gDNA, supplies 49 % of
  the RNA share's claim. The library test passes without the fifteen largest regions. The fix is judged on K562 at both
  depths, the VCaP mix by depth and the cfRNA libraries, with the simulated capture-OFF rows held at their weights on
  this tree, 0.000 to 0.075;
- the reader's law, after two outside reviews (2026-12-13). Both hold the release for it and keep the binomial strand
  term. What they found in the law: it trains on shrunk counts, which is no likelihood (issue #123); its fit is not an
  EM (the levels move each step and the score can fall), and the answer moves with the number of levels (issue #124); an
  object above the levels' top reads 1 (issue #125); and a library number can be carried by one object (issue #121). The
  defects that need no design are fixed (issues #126, #127, #128; the changelog). The law itself is chosen by one
  measurement, under a rule fixed beforehand: deep K562 reads no capture at all; no captured library loses its reading;
  no catastrophic row and no fall in the gDNA booked; among the candidates that pass, the least code. The candidates are
  the present law, a minimal patch of it, and two regimes of one negative binomial each. If none passes, the frame is
  reconsidered;
- ribosomal RNA has a home in the reference (issue #122). The 45S units have no gene models, so their reads, 17 million
  fragments on deep K562, are booked as gDNA. The owner rules where the models come from;
- the solve's lattice at deep objects (issue #129): the gDNA share is read on 101 values, so an object of more than
  about 10,000 fragments snaps to one of them, by up to 2.5 % of its count, at zero variance. In every 0.8 release;
- `MANUAL.md`'s known limitations are measured again on the release tree, on one draw, and the changelog's numbers with
  them (#117's were measured on Armis2 on 2026-12-12); bars 3 and 5 are measured, and the gDNA the no-gDNA controls book
  is stated (issue #131);
- the x86 suite on Armis2, `ci.yml` and `publish.yml` (`publish: no`) on the release commit, and the ladder report
  against 0.8.2.

Filed from the reader's work, with no place in the order yet:
- the junction cap fit prices a short exon region with no gDNA of its own as uncaptured, which is the reader's
  transcript cost at sparse gDNA (issue #119). Four forms of borrowing from the region's boundaries were measured and
  refused (`DESIGN.md` §7.2), so the place to recover the cost is the cap fit;
- the reader's tests let five material changes through, and no test bounds what one object can carry of a library
  number (issue #130);
- copy-number change without capture can read as capture: on synthetic counts, discrete copy-number segments and
  focal amplifications read weights of 0.42 to 1.00, under the present reader and both candidates (issue #132);
- at 0.5 % and 1 % gDNA under stranded capture, one gene carries most of the transcript cost of reading capture
  (issue #135);
- `EQUATIONS.md` §11's conserved-share rule is exact at unit prices and an approximation under capture (issue #136);
- the review's cleanups: duplicate negative-binomial code, a per-call thread pool, dead lines (issue #133);
- the second pass does not record its multimapper deposits per object (issue #1). With that record an uncaptured
  STAR library would stop looking captured, and the reader's RNA weight could go. At that weight the simulated
  10-gene panel carries 106,000 more fragments of transcript error than with no capture read, which is how the reader
  this one replaces read it.

Filed from issue #117's work, with no place in the order yet:
- calibration reads a read that ends within a junction's microhomology as crossing into the intron, which is #117's
  5 % gDNA cost (issue #120). The remedy #117's review proposed splits a channel inside the boundary and changes the
  scan payload, and it is the owner's call;
- since #117, three simulated libraries without capture read a capture weight of 0.05 to 0.08 (they read 0.000 to
  0.002 before), not yet traced (issue #139).

Filed from the Apple Silicon suite on the landed tree, with no place in the order yet:
- the θ quadrature runs to its split cap instead of stopping at the width floor on some hostile cliffs, at a slope
  that differs by platform; every such row is flagged unconverged and bounded by the cap (issue #138).

After 0.8.3, in order:

1. **A deep library's memory** (issue #39, the owner's release blocker for what follows 0.8.1). Main holds the fix,
   unreleased (2026-12-01). On an ENCODE K562 total RNA library of 81 M read pairs, 0.8.2 peaks at 59.7 GiB
   fractional, and its sampled run, the CLI's default, does not finish in four hours. Main runs it in 33.0 min at
   30.9 GiB fractional and 34.1 min at 30.9 GiB sampled. Every number is bit-identical except which fragments the
   sampled repair moves. The giant locus is not the rDNA's and 7SL's doing: it survives their removal. The receipts
   are in `/scratch/mkiyer_root/mkiyer0/shared_data/rigel_manuscript/pilots/rigel_memory/` (`next/ASSESSMENT.md`).
   Four changes make the difference:
   - the second pass's held fragments are moved and drained in slices, not copied;
   - a locus reads its candidates off the partition;
   - the sampled repair searches in phases, not once per stranded fragment;
   - the giant locus's solve runs on all its threads (2026-12-01): 440 s instead of 882 at 81 M pairs.

   The exact tilt integral (issue #106, 2026-12-02) made calibration's sweep the run's largest single stage: 510 s of
   main's 38:41 sampled run at 81 M pairs. Its refits integrated each slot's tilt rows again on inputs they do not
   change, and now read them back (2026-12-02, bit-identical): the sweep 282 s, the run 35:02, the kept rows
   896 MiB, unmapped when calibration ends.

   What is left, measured at 8 threads, in order:
   - **The transcript frame itself** (2.5 GB on the K562 index). The junction-cap fit's frame is now built and read a
     block of transcripts at a time (2026-12-01, bit-identical): the run's peak falls 9.6 → 6.1 GiB at 2 M pairs and
     12.9 → 9.3 GiB at 10 M, and at 20 M the locus EM sets it. The geometry stage is still the 2 M peak. Its row
     indices could be int32 and each block's transcripts derived, about 0.8 GB, and glibc keeps the frame's freed heap
     resident after it (about 1.8 GB at 2 M), which the later stages reuse.
   - **The giant locus's class build and its draw.** The locus's E-step, weights, posteriors and repair search now
     run on all its threads, bit-identical (2026-12-01): at 81 M pairs SQUAREM takes 250 s and the assignment 130 s.
     What still runs on one thread is the class build (59 s) and the draw and the repair's paths. A class build on
     the locus's threads must keep its classes out of the workers' glibc arenas (TRAPS: freed-is-not-returned): built
     that way it took 3 s instead of 16 at 20 M, but held 0.77 GiB more and SQUAREM ran 4 % slower.
   - **The partition's scatter.** Reading the scored arrays in place saves its 42 s and its one-column transient,
     which sets the 81 M peak in both modes (30.9 GiB sampled, since the repair holds a bit a candidate).
   - **The coverage column** (5.4 GiB at 81 M). The warm start's shares would be accumulated while scoring. That
     changes their addition order, so it is judged on the ladder, not by bit-identity.
2. **The capture model** (issue #91), developed with the owner. It is a local DNA rate at each object's placements,
   with its uncertainty carried into calibration and into the capture-contracted lengths. Its target is the donor
   substitution's 4.85 % on bar 1's row. Its single-library test is the review's split-half experiment, which every
   reading tried so far fails.
3. **The STAR rung's mappability.** The ladder's index masks only the genome's N runs, while a production index masks
   every base no read can be placed at. STAR loses 3.44 % of the intergenic gDNA on a 50 % row and 0.02 % inside
   genes. Rigel's gDNA still equals the aligned gDNA to within 0.5 %, so this is the instrument's fidelity, not a
   driver. An alignable store for the ladder genome makes the STAR rows run as production does.

After 0.8.2: real data, whole-transcriptome simulations and wide ablations on the cluster; the density reading, which
stays in its prototype, on real uneven gDNA; then the open issues in order.
