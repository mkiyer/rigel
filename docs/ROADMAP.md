# ROADMAP — the state and the next steps

The tool's state in one paragraph, the claims that still hold with the instrument that re-derives each, and the ordered
next steps. Every open problem's substance is in its GitHub issue (https://github.com/mkiyer/rigel/issues); how
performance is judged is `SUCCESS.md`; the changelog is git.

## 0.8.3, released 2026-12-15

0.8.3 (tag `v0.8.3`) holds, on top of 0.8.2: a deep library's memory (issue #39), the fixes of a full code review
(issues #93–#115), the crash fix of issue #111, a cleanup that moved no number (issues #116, #80, #81), the short-anchor
microhomology rule (issue #117; index format 14), calibration's binomial strand term (`8b65f1e7`), the two-component
negative-binomial capture reader (issue #118, closing issues #121, #123–#128, #136, #139 and items 1–2 of #133), the
cross-capture transfer provenance (issue #135), output/NFS/BAM/EM hardening (`summary.json` schema 12), and an opt-in
rRNA reference builder (issue #122; since 0.9.0 it is `rigel rrna`). See the changelog for unreleased changes.

**Two-component negative-binomial capture reader (`DESIGN.md` §7.2, `EQUATIONS.md` §11; issue #118).** Replaces both
0.8.2's whole-library reader (issue #92) and `main`'s earlier 64-level shifting-grid reader (`r2`). It fits genic gDNA
directly on raw assigned counts `k` (masked to finite variance and `k ≤ obs`) as a two-component negative-binomial mixture
— an uncaptured background `(ρ_bg, φ_bg)` and a captured component `(ρ_c, φ_c)` with `φ_bg ≤ φ_c` — via monotone
single-start ECM (`capture_fit_tolerance = 1e-8`, `capture_fit_max_steps = 1,024`, observed `1–158` steps across all 98
simulated and real libraries). A single-regime null is tested with 3-df Schwarz BIC and dual linear-weight
self-normalised Vuong statistics (`min(Z_Vuong, Z_elev) > sqrt(3 log W)`), plus a half-fragment zero-background guard.
Active objects read out their arithmetic posterior mean efficiency with continuous NB (`interp_k = False`), tempered by
`w = D / max(A, T − A)` and summarised by `a_r`-weighted median saturation.

**Cross-capture transfer and 3-state provenance (`EQUATIONS.md` §12; issue #135).** Calibration's transfer kernel
carries a 2-bit 3-state lower-floor provenance (`unknown`, `weak_only`, `certified`, packed at 1 byte/slot) plus a
`Uniform(0, 1)` intron-abundance Bayes factor on the λ lattice (`intron_bf_favors`) so weak count-only dips never
exclude opposite pure-RNA tilt atoms across one-sided hops or hops where opposite-strand RNA dominates, while genuine
upstream certified floors are preserved unconditionally across noisy intermediate slots. On the stranded 5 % gDNA
captured simulation, the combined reader and transfer changes lower calibration excess from `10.23 %` on `r2` to
`9.70 %` (`(84,231 − 35,709) / 500,004`, still above the 5 % target in issue #91).

**Primary diff against `main` (`r2`, 82 development libraries, 74 of Nov-26 and 8 of Dec-11, pinned `nt = 1` fractional,
per-stratum fragment sums; owner order: signed pools → gene `Σ|Δ|` → tx `Σ|Δ|`):**
- **Stranded, capture OFF (19):** gDNA `−185,127 → −185,667`, nascent `−2,016 → −1,597`, annotated `−83,409 → −83,288`
  | gene `−587` (`11` better / `1` flat / `7` worse) | tx `−6,168` (`12 / 1 / 6`). Every STAR capture-OFF row now reads
  `gdna_capture_weight = 0.0000` (closing issue #139).
- **Stranded, capture ON (33):** gDNA `−14,501 → −35,234`, nascent `−231,548 → −252,417`, annotated `+220,560 → +262,162`
  | gene `+3,358` (`20 / 1 / 12`) | tx `−1,007,158` (`17 / 1 / 15`). On the 8 core stranded capture-ON rows vs `r2`:
  `+8,129` gene / `+17,066` tx.
- **Unstranded, capture OFF (15):** gDNA `−140,534 → −140,998`, nascent `−45,978 → −46,950`, annotated `−82,962 → −81,526`
  | gene `−3,247` (`5 / 8 / 2`) | tx `−4,009` (`4 / 8 / 3`).
- **Unstranded, capture ON — deferred (15):** gDNA `−3,503,155 → −3,516,165`, nascent `+2,740,732 → +2,672,285`,
  annotated `+736,792 → +818,251` | gene `+58,292` (`6 / 2 / 7`) | tx `−5,861` (`5 / 2 / 8`). Rigel now emits a runtime
  warning whenever capture is detected on an unstranded library (issue #4).
- **Repeated validation (10 additional draws vs `r2`):** stranded capture ON (6): `−5,662` gene (`5 / 1 / 0`), `−42,751`
  tx (`3 / 1 / 2`); stranded capture OFF (4): `−191` gene, `+6,284` tx (`fresh_cnv/g05_off` reads `w = 0.1516`;
  issue #132).
- **Assigned gDNA, decomposed:** the capture reader leaves `k_r` and `k_b` bit-identical (`92 / 92` exact match,
  `max |Δ| = 0`); issue #135's transfer changes move the assigned gDNA on stranded libraries toward truth (`0.0` on all
  `30 / 30` unstranded rows; `−2,303` stranded OFF, `−36,072` stranded ON; Bar 1 oracle error `−4,915` on stranded
  capture-ON).

**Since `0.8.2` and release bars (Bars 1–3 & Bar 5):**
- **Bar 5 vs `v0.7.1` (24 genome-wide core rows, same BAMs):** wins **24 / 24** on both genes and transcripts
  (`−356,752 / −1,107,618` stranded OFF; `−917,402 / −3,017,923` stranded ON; `−752,260 / −3,682,386` unstranded OFF).
- **Direct tagged `v0.8.2` (24 core rows, same BAMs):** `−7,695 / −30,009` (`5/8 · 5/8`) stranded OFF, `+15,034 / +66,135`
  (`3/8 · 3/8`) stranded ON, `−17,747 / −65,662` (`4/8 · 5/8`) unstranded OFF. On the 8 small-reference stranded
  capture-ON rows: `+3,553 (+5.6 %) / +146,082 (+10.3 %)` vs `v0.8.2` (`−1,691 / −29,476` vs `r2`). Across all 33 stranded
  capture-ON rows, the `pre_npmle` development proxy (`pre_npmle → 0.8.3`) moves `−427,806` gene / `−2,038,072` tx
  (`−374,413` gene / `−1,547,868` tx on the 50-gene panel, driven primarily by `8b65f1e7`; omitting both small panels
  moves `−50,014` gene / `−971,007` tx, and `−632,136` tx vs `r2`).
- **Bar 1 (`9.70 %`, issue #91):** stated in `MANUAL.md` (`(84,231 − 35,709) / 500,004`, total Bar 1 `Δ vs r2 = −4,907`).
- **Bar 2 (16 zero-gDNA controls, issue #131):** `16 / 16` exact capture-reader neutrality (`w = 0.0`, `sat = 1.0`,
  `em_effective_length == effective_length`); residual upstream gDNA remains `19–8,822` fragments across development rows.
- **Bar 3 (within-gene measure from `ruler_vs_truth.py --scale`, `width_step = 1`):** both `g00` rows exact; 3 captured
  rows improve over `r2` (`ladder/g05`, `ladder/g98`, `lowg/g003`) and 4 show small increases (`+0.00006` to `+0.00212`).

**Real libraries, live calibration-only censuses (index format 14):**
- **Uncaptured total RNA (K562, 2 M and 81 M pairs):** both stand down to `gdna_capture_weight = 0.0000`, `sat = 1.0`
  (`81 M` fell from `0.6118` on `r2`, closing issue #121; passes all 6 leave-top-`N`-out leverage checks without rRNA
  models). Adding 45S rRNA models moves ~17 M K562 fragments to annotated RNA, 16 M of
  them from nascent RNA and 1 M from gDNA (issue #122), with its antisense and leave-top-5 gDNA leverage caveat documented
  in `MANUAL.md`.
- **Captured-DNA / RNA dilution series (VCaP, 1 %, 10 %, full depth):** 1 % stands down (`0.0000`, `dLL = 0.0`); 10 %
  reads `0.751` (`sat 105`); full depth reads `0.963` (`sat 391`). Note that `φ_c` sits on its `φ_bg` floor on full-depth
  and 10 % VCaP (`1.405 / 1.405`, `2.925 / 2.924`), under investigation for 0.9.

**Prior `main` landings carried into 0.8.3:**
- **Calibration's binomial strand term (`8b65f1e7`, 2026-12-13; `DESIGN.md` §5.4, `EQUATIONS.md` §5.1):** eliminated the
  50-gene panel's 298,453-fragment annotated-to-nascent shift (`314,530 → 19,084` gene error) while adding 11–28 % to
  calibration wall time at 12 threads (issue #134).
- **Short-anchor microhomology rule (`2528b459`, 2026-12-12; `DESIGN.md` §3.1–§3.2, `EQUATIONS.md` §16.5; issue #117):**
  reads splice alignments inside microhomology as unspliced and prices intron runs at the library's `NM` mismatch rate
  (index format `14`); its twin rule keeps the other strand's transcript (`f1ac2853`, 2026-12-15). Retrocopies and
  template switching moved to issue #140, and the 5 % calibration cost stays open (issue #120).
- **Output, NFS, BAM, and EM hardening (`summary.json` schema 12; `DESIGN.md` §9.6, §10):** persistent regular-file
  `.rigel.lock` NFS locking acquired with read-only preflight before index load, `lstat` managed-entry preflight,
  fail-closed `config_sha256` retirement, reserved `0600` `.rigel-pending-modes.json` permission recovery across failed
  runs, read-only run-directory support for `rigel report` and `rigel export -o`, `retired_modes`,
  `annotated_bam_published`, pass-2 BAM `template_digest` + NM/base check, and `locus_stats.feather` EM stop diagnostics
  (`squarem_stop_reason`, `squarem_final_delta`, `em_fixed_point_residual`).
- **Capture-reader review cleanups & mutation gates (issues #133, #130, #136):** duplicate negative-binomial code and
  dead branches removed, per-call native thread pools replaced by one RAII per-fit `CaptureLawPool` (`1.08×–1.74×`
  faster at 8 threads on real libraries, bit-exact across thread counts), all 5 reader mutations (`#130`) killed by
  ground-truth tests in `tests/calibration/test_capture_efficiency.py`, and all 4 derivation notes (`#136`) documented in
  `EQUATIONS.md` §11.

## 0.8.1 release assessment, 2026-11-30

The no-RNA hypothesis is implemented at exactly 100% gDNA. The full production calibration target remains open.
On the simulator's stranded capture-ON 5% row, absolute error over regions and boundaries is 81,311 against a
chance floor of 34,844.5 and 500,004 true library gDNA fragments. This gives 9.29% against the 5% target.
An additional 21,467 object-count errors must be removed at the same floor to pass. The largest residual is at
exon–exon boundaries (32,963). Adding the no-RNA hypothesis increases error most at intron–exon boundaries
(23,238 to 25,013).

The next capture design needs a local DNA rate with uncertainty on the fragment placements available to each object. In
two controlled substitutions on that row, a separately simulated library with the same capture prep and known DNA
origins brought the score to 4.85% and 4.93%. Estimating the donor counts and both library totals with Rigel gave 5.42%
and 5.89%. Each substitution changes only calibration's final density factor and refits the RNA-presence probabilities.
A routine single-library analysis must estimate that information from its own DNA evidence. The effective-length
calculation must integrate the same capture model over each template's placements.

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
- On unstranded capture OFF `transfer` now beats `silent` on every row. Calibration's Σ|gDNA error| on the ladder falls
  from 618,686 to 337,648, and the simulator's gDNA net from −325,530 to −77,872 fragments. The worst in-scope library
  net goes from −3.03 % to −1.76 % of the library's gDNA.
- The stranded strata hold, transcripts and genes within 0.7 %, and the annotated library net holds and fails on the
  same rows.
- On the VCaP mix the introns' strands read the departure prior as 0.995, so the model steps aside there: every pool
  is within 79 fragments of the tree before it.
- STAR's unstranded capture OFF transcripts rise from 657,739 to 711,513, all of it g05's giant locus at the EM's cap
  (issue #34, issue #78); every other row of that stratum improves.
- In sparse unstranded libraries about 1 % of the gDNA is assigned to nascent RNA (issue #82). The deferred stratum's
  annotated error rises from 430,814 to 520,047 on the simulator's alignments (issue #4).

All five identity references are re-frozen on this tree (`TESTING.md` §6).

The capture reader's first fixes landed the same day. The junction cap counts a transcript once per region where the
mask splits an exon (issue #61). An efficiency of exactly 1 gives RNA's own length, and only capture's excess over 1 is
carried between length tables (issue #65). A landscape trained on anchors alone reads one basin, gated by a test
(issue #6, which no longer reproduced). Off capture the identity references are bit-identical; under capture
transcript error moves by at most 0.35 % and gene error by 0.9 %, and the annotated library net holds and fails on
the same rows. The capture-ON references and the VCaP mix's are re-frozen on that tree.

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
- It costs where the capture reading is false or rests on little gDNA, and passes that level on: STAR unstranded capture
  OFF 5 % transcripts +9.8 % (that stratum +4.6 %, bar 4), STAR stranded capture OFF at no gDNA genes +4.7 %, 0.1 % gDNA
  under capture transcripts +7.7 % and genes +2.2 %, and a probe across the junction alone (the junction-probe design)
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

The validation of ec996bba is closed. On the 16-condition ladder, on the simulator's alignments and on STAR's, the 0.8.0
candidate beats the tagged 0.7.1 in the three in-scope strata: Brier 0.23–0.88 of 0.7.1's on identical reads, and
transcript error 0.10–0.47 of 0.7.1's. It also states eight failures, each an open entry but those marked closed:
- unstranded sparse capture, where most true gDNA is called RNA in every build, and the deferred stratum (unstranded ×
  capture ON) (issue #4);
- capture outside the annotation's partition: with exact probe copies, gDNA called RNA rises ×2.7–2.8 at stranded
  capture ON, mostly away from the copies (issue #3);
- on STAR at g00, the capture tail, whose few uncertain gDNA assignments vary ×2 across draw seeds, and the switch row,
  where under 0.1 % of templates move transcript error ×9.5, worse than 0.7.1 (issue #1). With the capture weight both
  beat 0.7.1 on the pinned seed (the switch row 0.78 M transcript errors against 1.38 M), and the switch row stays four
  times the no-capture line;
- two gene regressions against 0.7.1, both closed: STAR g98 κ0.99 OFF with the share over one tally (37,304 → 7,595,
  against 22,898), and the STAR g00 tail with the capture weight (386 k → 250 k against 328 k, one seed);
- VCaP exome DNA called RNA ×1.48 against 0.7.1 on identical reads (issue #5);
- annotation omission: unannotated unspliced RNA assigned to gDNA, and retained genes damaged ×1.4–3.0 (issue #12).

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
shipping (now released through 0.8.3). The validation's receipts are in
`$RIGEL_RUNS/prototypes/2026-11-02_preview_validation/`, the re-score's in
`$RIGEL_RUNS/prototypes/2026-11-25_v071_rescore/`, and the per-object scores in
`$RIGEL_RUNS/prototypes/2026-11-25_objects/` and `$RIGEL_RUNS/reports/ladder_inputs_2026-11-25/`.

## Historical validation claims

The table summarizes the 0.8.0 evaluation above. Repeat the comparisons for each candidate.
A change in an input, an index or an estimator can change the conclusion.

| claim | re-derived by |
|---|---|
| The evaluated build beats 0.7.1 on transcripts and genes on the ladder's three in-scope strata, on both inputs | `quant_accuracy.py` per stratum, pinned and fractional, `--bam` for the STAR rung, beside the tag |
| The evaluated build's source probabilities beat 0.7.1's by the proper score on identical reads, and most of the exchange is compatible with approximately calibrated source uncertainty at the resolution tested | `scripts/design/paired_score.py` per stratum |
| At 1/10 depth every row of the test chromosome's depth panels holds its gDNA, and dense probe panels hold. At 1/100 depth stranded capture ON at 1 % and 5 % gDNA does not (issue #23) | `quant_accuracy.py` on the test chromosome's depth and probe panels |
| Calibration's library gDNA is near truth on the in-scope strata; its per-locus count errs both ways, mostly its own error rather than the pooled share | `calibration_vs_oracle.py`, `prior_vs_oracle.py` |
| Under capture the capture reader carries most of the accuracy, and at STAR g00 most of the error | `quant_accuracy.py --bam` beside `--arm no_capture`, `ruler_vs_truth.py` |
| The `transfer` policy beats `silent` on unstranded × capture OFF, unstranded × capture ON, and the contaminated stranded rows | `policy_benchmark.py --panel ladder` |
| A refactor or speed-up is a numeric no-op | `rename_identity.py --check` against the frozen reference |
| Every instrument runs and regenerates | `preflight.py --full` |

## Next

0.8.1, released 2026-11-30 (tag `v0.8.1`), ships the no-RNA hypothesis and the simulator's uneven gDNA background,
with bar 1's stranded capture-ON 5 % row stated as 0.8.0 stated it (the owner, 2026-11-30). The release tree's scores
are the review's: 44 pinned end-to-end rows beside same-build controls without the hypothesis, and calibration on
every ladder and side-panel row (`$RIGEL_RUNS/prototypes/2026-11-30_no_rna_landing/review/`). 0.8.2, the same day,
fixed the conda build only.

0.8.3, released 2026-12-15 (tag `v0.8.3`), was checked on Apple Silicon before the tag (receipts in
`$RIGEL_RUNS/reports/release_check_4dad40f5_2026-12-15/` and `$RIGEL_RUNS/reports/twin117_2026-12-15/`). The first
candidate's two blockers are fixed: a run into a 0.8.2 output directory is refused before the index loads, and the
transfer kernel no longer erases a certified floor. The Mac suite and `preflight.py --full` are clean, `ci.yml` and
`publish.yml` (`publish: no`) are green on `f1ac2853`, and the ladder, its STAR rung, both fl-gap panels and the VCaP
mix were read beside 0.8.2's recorded rows. It ships stated, in `docs/MANUAL.md`: bar 1's stranded capture-ON 5 % row at
9.70 % (issue #91), and stranded captured libraries worse than 0.8.2 on genes. Bar 2's controls keep nonzero gDNA
estimates, and four measured bar 3 spreads increased.

### 0.8.4 candidate, not released

Its fixes are part of 0.9.0. The candidate kept the 0.8.3 model, index format 14 and summary schema 12. It addresses
output and index safety, deterministic parallel accumulation, native concurrency, diagnostics and reproducible
benchmarking. Check the six non-timing tables against a one-thread 0.8.3 control at fixed BAM order and seed. See
`TESTING.md` §0. Install each candidate in a separate environment and rebuild its caches.

On Linux, the eight-thread build at `c197c5c6` matched the 0.8.3 control byte
for byte on all 486 file comparisons across 64 sampled runs, 16 fractional
ladder runs and one deep K562 run. The two-host storage tests passed on NFSv3.
Both candidates still need a native Apple Silicon run.

### 0.9.0 development

The development line revises splice detection and long-fragment scoring, sums scan weights exactly, solves each locus in
canonical order and safeguards acceleration. It also changes how calibration handles weak strand information and
concentrated posteriors, and what a message about composition costs (`DESIGN.md` §6b). Its capture reader is new: it
reads every object with the gDNA its fragments can reach, by six numbers estimated from the library (`DESIGN.md` §7.2,
`EQUATIONS.md` §11 and §11b). An unstranded library that looks captured is warned about.

**Against the released 0.8.3**, the same reads through both, fractional, eight threads. Each cell is 0.8.3 → 0.9.0 in
fragments of 10 million pairs: the gDNA pool's signed error, gene absolute error, transcript absolute error. The STAR
rung (reads aligned by STAR, as a user's are):

| Library | gDNA | Gene | Transcript |
|---|---:|---:|---:|
| unstranded, uncaptured, no gDNA | 5,093 → 325 | 30,586 → 32,719 | 190,276 → 162,644 |
| unstranded, uncaptured, 5 % | −11,351 → −7,868 | 32,296 → 33,973 | 187,022 → 174,349 |
| unstranded, uncaptured, 50 % | −69,106 → −58,463 | 22,989 → 20,702 | 126,612 → 116,687 |
| unstranded, uncaptured, 98 % | −145,567 → −152,205 | 10,857 → 9,782 | 29,149 → 28,526 |
| stranded, uncaptured, no gDNA | 3,689 → 6,412 | 25,761 → 27,470 | 186,055 → 159,709 |
| stranded, uncaptured, 5 % | −10,786 → −8,928 | 22,248 → 21,734 | 174,970 → 139,008 |
| stranded, uncaptured, 50 % | −79,974 → −76,365 | 18,305 → 18,626 | 116,347 → 105,029 |
| stranded, uncaptured, 98 % | −144,545 → −145,264 | 7,217 → 7,152 | 25,043 → 25,200 |
| stranded, captured, no gDNA | 1,184 → 3,827 | 225,488 → 226,159 | 822,594 → 822,035 |
| stranded, captured, 5 % | 8,249 → 13,546 | 106,297 → 66,169 | 615,686 → 443,418 |
| stranded, captured, 50 % | −6,087 → 8,474 | 80,119 → 64,372 | 280,211 → 226,082 |
| stranded, captured, 98 % | −40,839 → −29,346 | 31,505 → 32,021 | 48,294 → 46,816 |
| *deferred:* unstranded, captured, no gDNA | 1,421 → 43,694 | 320,341 → 326,591 | 909,782 → 923,724 |
| *deferred:* unstranded, captured, 5 % | −154,605 → 37,687 | 213,786 → 154,865 | 1,110,431 → 529,046 |
| *deferred:* unstranded, captured, 50 % | −639,567 → −214,098 | 307,935 → 234,571 | 593,398 → 491,685 |
| *deferred:* unstranded, captured, 98 % | −1,307,758 → −277,202 | 208,004 → 102,455 | 239,162 → 129,046 |

Over other sets of simulated libraries, each summed within one stratum:

| stratum | libraries | how many | gene error, 0.8.3 → 0.9.0 | transcript error, 0.8.3 → 0.9.0 |
|---|---|---:|---:|---:|
| With strands, not captured | small, 0.2 to 10 million fragments | 38 | 588,403 → 320,841 | 5,181,189 → 2,160,895 |
|  | ten million fragments, 50 to 100 % gDNA | 8 | 65,461 → 67,375 | 351,739 → 338,367 |
|  | strands kept in 90 % of the fragments | 4 | 76,523 → 78,434 | 508,469 → 434,924 |
|  | 0.3 to 20 million fragments, no gDNA or 0.1 % at most | 38 | 864,718 → 471,885 | 7,894,893 → 3,704,242 |
|  | yeast, 0 to 95 % gDNA | 5 | 82,150 → 69,511 | 82,150 → 69,511 |
| Without strands, not captured | small, 0.2 to 10 million fragments | 14 | 100,457 → 97,396 | 853,808 → 819,549 |
|  | ten million fragments, 50 to 100 % gDNA | 7 | 102,757 → 87,802 | 409,512 → 387,422 |
|  | strands kept in 55 to 75 % of the fragments | 12 | 251,585 → 248,059 | 1,565,344 → 1,325,749 |
|  | 0.3 to 20 million fragments, no gDNA or 0.1 % at most | 26 | 577,450 → 407,623 | 2,453,005 → 2,324,839 |
|  | small, made without strands | 20 | 624,250 → 165,745 | 2,156,083 → 1,195,244 |
|  | yeast, 0 to 95 % gDNA | 5 | 247,947 → 142,457 | 247,947 → 142,457 |
| With strands, captured | 13 probe designs, 0 to 50 % gDNA, 40 of ten million fragments and ten of 1.17 million | 50 | 7,387,312 → 6,504,253 | 73,712,136 → 70,820,412 |
|  | small, 0.2 to 10 million fragments, panels of five genes to all | 646 | 37,420,079 → 30,951,278 | 337,149,450 → 240,981,648 |
|  | ten million fragments, 50 to 100 % gDNA | 25 | 740,317 → 1,947,842 | 2,118,113 → 3,288,290 |
|  | strands kept in 90 % of the fragments | 4 | 573,991 → 514,675 | 2,657,844 → 2,096,746 |
|  | yeast, 0 to 95 % gDNA | 5 | 93,224 → 166,857 | 93,224 → 166,857 |
| Without strands, captured (unsupported) | small, 0.2 to 10 million fragments, panels of five genes to all | 55 | 5,864,310 → 4,540,717 | 25,910,449 → 20,611,426 |
|  | ten million fragments, 50 to 100 % gDNA | 19 | 9,718,321 → 6,601,906 | 12,149,347 → 8,538,110 |
|  | strands kept in 55 to 75 % of the fragments | 12 | 2,517,889 → 2,009,943 | 10,820,586 → 6,832,517 |
|  | small, made without strands | 60 | 7,695,516 → 6,399,399 | 33,152,583 → 29,131,245 |
|  | yeast, 0 to 95 % gDNA | 5 | 1,045,515 → 2,523,770 | 1,045,515 → 2,523,770 |

What got worse, shipped stated:
- **gene error on uncaptured libraries of 0 and 5 % gDNA aligned with STAR**, 62,882 → 66,692 over the two without
  strands and 48,009 → 49,204 over the two with. The converged EM accounts for most of it;
- **isoforms of uncaptured libraries without strands on the simulator's own alignments**, 401,733 → 409,467 over the
  four levels of gDNA, worse at 0, 5 and 50 %;
- **genes on an amplified segment under capture**: over the eight SEQC2 mixtures of 90 to 99 % DNA with strands the gene
  error on such a segment of chromosome 17 goes 17,148 → 22,992, and off it 183,711 → 164,465 (`MANUAL.md`,
  Known limitations);
- **isoforms and genes on some probe designs.** Transcript error rises on 17 of the 50 captured libraries summed above,
  most of all with one probe a gene at 1 % gDNA (2,569,252 → 3,103,506), one probe a gene at 50 % gDNA (711,202 →
  889,299), one probe a gene of very different strength at 50 % gDNA (988,647 → 1,164,474), a panel of ten genes at 5 %
  gDNA (1,653,917 → 1,814,675). Gene error rises on 11, most of all with one probe a gene at 1 % gDNA (420,358 →
  453,804), a panel of ten genes at 5 % gDNA (19,215 → 37,711), uneven gDNA, its level drawn anew for every 1,500 bases,
  at 5 % gDNA (11,537 → 19,373);
- **genes of simulated captured libraries with strands and 98 and 99 % gDNA** (24,005 → 24,609, 17,066 → 18,903
  fragments a library);
- **isoforms in simulated libraries of only 50 genes** and 200,000 fragments. In stranded captured ones the error goes
  21,887 → 24,219 a library, while gene error falls, 2,446 → 2,343. The converged EM does it (`DESIGN.md` §9.6): with no
  gDNA, where neither version reads capture, it goes 23,279 → 30,445;
- **small captured panels** in part. The test chromosome's own probe 112 of its 273 genes. With probes across junctions
  at 50 % gDNA gene error goes 8,349 → 12,150. With uneven gDNA, whose level is drawn anew for every 1,500 bases
  (`TESTING.md` §0a), and 25 % gDNA, it falls (29,966 → 19,476);
- **captured DNA with a handful of RNA fragments.** A few spliced reads that agree no longer count as proof of perfect
  strands (`DESIGN.md` §5.3). One simulated library of ten million DNA fragments and ten of RNA, with one probe a gene,
  gives genes 696 → 1,259,021 fragments. With no RNA at all less is called RNA than in 0.8.3: 13,633,775 → 4,057,161 of
  102 million DNA fragments over 17 libraries made with strands, 9,728,032 → 2,982,775 of 63 million over 12 made
  without;
- **captured yeast**, 93,224 → 166,857 fragments of gene error over five libraries with strands and 1,045,515 →
  2,523,770 over five without (unsupported): few of its genes have an intron, so their boundaries cannot show the
  capture;
- **gDNA misplaced among loci in real uncaptured RNA with strands**: 442,542 → 454,965 fragments over 8 K562 mixtures,
  but 87,615 → 125,722 in SEQC2 RNA with 18 % of K562's gDNA and 29,926 → 39,590 with half. Short unspliced RNA, most of
  it in introns, is counted as gDNA there. 0.8.3 read gDNA's lengths too long, so that hardly any short fragment could
  be gDNA. Without strands it is 368,568 → 379,242 over 8. The genes gain in both (141,663 → 69,824 and 128,027 →
  60,909);
- **isoforms on the test chromosome** (`TESTING.md` §0a), which is made of difficult gene structures: over its five
  stranded libraries without capture 261,752 → 382,294 fragments and over the five captured ones 347,986 → 403,020,
  which the converged EM accounts for: 0.8.3 left to converge makes 403,048 and 469,472;
- **genes of the test chromosome under capture**, 31,038 → 43,580 over the same five libraries (without capture 36,908 →
  37,276). The converged EM does not account for that (31,207): the chance of capture is 0.77 to 0.81 from 5 % gDNA on;
- **repeatability between near-identical isoforms**, for the same reason;
- **captured libraries read against an annotation without an intron**, where no splice junction shows their strand
  specificity: 572,357 → 2,665,665 fragments of gene error over five yeast libraries with strands, 577,271 → 2,665,365
  over five without.

**Libraries of 90 to 100 % gDNA** (the owner, 2026-12-25) are tested as sets of their own: 51 simulated ones, captured and
not, stranded and not (the table shows 48; three controls at 99 % enter only the sums above), and 14 mixtures of SEQC2's
captured DNA and RNA. For comparison there are eight simulated ones and three mixtures at 50 %. The tables are in
`MANUAL.md`.

**Two kinds of evidence show whether a library was captured** (2026-12-27): its exons between two introns, by both of
their ends, and its own RNA. Probes raise gDNA and RNA alike, so readings that RNA does not follow are no capture. RNA
is compared with RNA only at neighbouring junctions with exactly the same transcripts, and no gene decides for a
library. The two are added up to a chance, and no share of the RNA is a limit any more (`DESIGN.md` §7.2, statement 7).
Real reads decided the form: SEQC2's captured RNA and DNA, diluted step by step into uncaptured reads of the same RNA
and K562's DNA. The gDNA misplaced among loci, in fragments:

| captured | 18 % DNA: chance of capture | uncorrected | 0.8.3 | 0.9.0 | 50 % DNA: chance of capture | uncorrected | 0.8.3 | 0.9.0 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 % | 0.00 | 90,954 | 87,615 | 125,722 | 0.00 | 28,909 | 29,926 | 39,590 |
| 1 % | 0.00 | 89,307 | 86,154 | 123,460 | 0.00 | 30,800 | 32,070 | 39,133 |
| 2 % | 0.00 | 88,334 | 85,282 | 121,869 | 0.00 | 34,154 | 35,471 | 39,740 |
| 5 % | 0.00 | 90,958 | 88,610 | 120,008 | 0.00 | 45,245 | 46,375 | 44,326 |
| 10 % | 0.00 | 100,251 | 98,146 | 122,271 | 0.00 | 63,469 | 63,920 | 56,307 |
| 15 % | 0.92 | 110,056 | 107,755 | 120,786 | 0.78 | 81,468 | 80,825 | 63,091 |
| 20 % | 1.00 | 123,861 | 120,255 | 125,431 | 0.99 | 98,697 | 96,381 | 72,847 |
| 30 % | 1.00 | 152,505 | 144,084 | 139,026 | 1.00 | 130,253 | 121,443 | 88,997 |
| 40 % | 1.00 | 177,282 | 160,335 | 151,550 | 1.00 | 157,552 | 136,987 | 101,462 |
| 60 % | 1.00 | 215,436 | 170,818 | 156,114 | 1.00 | 197,774 | 148,311 | 101,691 |
| 80 % | 1.00 | 231,178 | 158,443 | 116,784 | 1.00 | 213,391 | 127,585 | 68,853 |
| 100 % | 1.00 | 251,516 | 120,977 | 61,913 | 1.00 | 206,879 | 72,866 | 31,543 |

**Where nothing was captured, capture is hardly ever read.** Of 225 simulated ones the chance of capture lies under 1 in
100 in 187 and above one half in 2, and the enrichment applied exceeds 2 in 10, where it did in 16 in 0.8.3.

**Compact genomes** (2026-12-26) were first judged on simulated genomes, and the rule that did best there called nearly
all of the RNA of two public *E. coli* libraries gDNA (`DESIGN.md` §7.1). They are now judged on eight public libraries,
five of yeast and three of *E. coli*, with real genomic reads of the same organism added. The first two million pairs of
each, 0.8.3 → 0.9.0:

| library | its strands | RNA, no DNA added | gDNA found of 105,263 pairs added | of 500,000 | of 2,000,000 |
|---|---|---:|---:|---:|---:|
| yeast SRR453566 | none | 751,846 → 1,159,580 | 685,774 → 140,773 | 965,818 → 506,485 | 1,955,991 → 1,867,423 |
| yeast SRR453569 | none | 671,206 → 999,011 | 113,079 → 138,842 | 389,046 → 492,034 | 1,625,241 → 1,847,076 |
| yeast SRR18362107 | none | 519,745 → 845,676 | 170,760 → 101,593 | 558,027 → 473,150 | 1,586,676 → 1,833,201 |
| yeast SRR28411571 | kept | 1,032,759 → 1,689,628 | −111,885 → 97,552 | 102,767 → 484,035 | 1,980,310 → 1,892,306 |
| yeast SRR10440983 | kept | 179,221 → 1,220,725 | 90,709 → 104,044 | −192,766 → 492,389 | 1,615,282 → 1,884,041 |
| *E. coli* DRR100428 | none | 364,059 → 1,232,916 | 17,922 → 127,305 | 339,840 → 545,816 | 1,689,413 → 2,019,529 |
| *E. coli* SRR13520040 | kept, not seen | 121,220 → 715,140 | 58,240 → 101,596 | 420,132 → 478,130 | 1,764,159 → 1,896,626 |
| *E. coli* SRR5912835 | kept, not seen | 184,511 → 1,022,482 | −114,562 → 99,746 | 152,508 → 484,071 | 1,447,437 → 1,910,297 |

**A real captured library**: VCaP's RNA, captured too by all that its genes show, with exome-captured DNA of the same
line, and a tenth of it, each with its strands and with them removed. The DNA is known by the read names.

| read pairs | strands | of them DNA | counted as gDNA, 0.8.3 → 0.9.0 | as nascent RNA | `gdna_capture_weight` |
|---|---|---:|---:|---:|---:|
| 1,946,762 | with | 478,591 | 366,477 → 465,132 | 226,184 → 126,861 | 0.75 → 1.00 |
|  | without | 478,591 | 136,303 → 264,159 | 354,908 → 272,272 | 0.00 → 1.00 |
| 19,463,501 | with | 4,797,100 | 4,566,847 → 4,909,131 | 1,432,397 → 1,096,472 | 0.96 → 1.00 |
|  | without | 4,797,100 | 1,837,918 → 3,543,396 | 3,105,819 → 2,200,734 | 0.05 → 1.00 |

**An unstranded captured library is not repaired** (issue #4). A development build learned a captured gDNA level from
exons that spliced nothing. It recovered most of the missing gDNA on the simulated panels, needed 12 hand-set numbers,
and is removed: on the VCaP library without strands it was worse. The deferred rows are not an accuracy claim.

**An external review** (2026-12-26) of the candidate found 17 faults, three of them release blockers: RNA of transcripts
that keep their introns was counted as gDNA, a narrow peak of the posterior could fall between two points of the
integration, and mates that contradict each other were accepted. Each is repaired or stated as a limit in the manual.
`CHANGELOG.md` lists the repairs that change a result. On Apple Silicon the version of that morning (`b9f728b6`) passed
7,333 of 7,344 tests in the third reviewer's hands. Ten were skipped and one failed, as said below. What came after has
not run there.

VBEM remains the default. Check the per-transcript error, group totals, gene error and RNA and DNA pools separately, and
include both assignment modes in the stability checks. See `TESTING.md` §0. The Newton MAP modes, the sparse support
search and the robust capture gate were tried on this line and removed: none beat the default on held-out libraries.

A separate paired-end stress test uses 480 pairs of human transcripts that differ by 1–20
bases at one end. Each pair visits five mixtures on the same underlying draws. For 123 pairs,
every read string was identical across all five mixtures, including both pure cases. The
1,000-iteration VBEM fit at `1f038ab9` improved the aggregate transcript error
over 10,000 iterations of 0.8.3, but worsened it when only the shorter transcript was
expressed. Retain both pure cases as separate checks before claiming an improvement.
The example uses simulated uniform starts and does not measure how often this happens
in human samples.

Score real-read DNA titrations against exact RNA-only
twins. Compare every tool on the same reference within each arm, with identical inputs
and alignment settings wherever shared. Treat the titration as a test of drift. Only
the added DNA has a known origin.

In the 10-million-pair stranded simulation at 0.3% DNA, turning on 0.8.3's capture reader reduced absolute gene error by
84,139 fragments and added 641,967 to transcript error with the VBEM implementation at `b1a89a95`. CACNA1I accounted for
117,585 of the increase. At 1% DNA, total transcript error fell by 60,329 but MTMR3 increased by 67,299. These are paired
comparisons on the same captured reads with the capture adjustment disabled as the control. `MANUAL.md` (Known
limitations) shows what the new reader does from 0 to 5 % DNA.

In the 50% DNA simulation with longer RNA fragments, supplying the true relative yields
within MTMR3, CACNA1I, IFNAR2 and IFNAR2-IL10RB reduced the sum of transcript errors for those
genes by 68,469 fragments. Their gene error increased by 1,427. Both VBEM runs at `66b4a7e6`
converged on all three affected loci within 10,000 iterations. The comparison fixes the
sum of the fitted lengths in each gene and keeps the remaining model inputs unchanged.
It tests sensitivity to relative lengths. A method for estimating them still needs
separate validation.

### Additional calibration experiments

1. **How often RNA is spliced, and how dense it is, estimated from the library (issue #21).** Without strands the solve
   distinguishes RNA from gDNA by density and by missing splices, and both rules are bounds and not laws. Two laws
   estimated from the library, each a histogram over the slots like the gDNA landscape, were tried on 2026-12-26. They
   repaired clean unstranded libraries of few genes and did better at 95 to 99 % gDNA without strands. On the ladder's
   captured libraries they lost: gene error 1,007,282 against 931,103 with strands and 2,062,442 against 1,602,244
   without. What is missing is a way to keep the laws from absorbing the capture they are meant to reveal. This is the
   main next step.
2. **Tilt-atom RNA-presence prior.** Couple the no-RNA hypothesis with calibration's tilt atoms to tighten sparse-object
   calibration without altering deep slots.
3. **Local background for copy-number variation and aneuploidy (issue #132).** Separate regional copy-number segments
   (`0.5×–4×`) and focal amplifications from hybrid capture. The reader gives a whole reference sequence its own
   background, not a segment of one. In the SEQC2 mixtures the introns of an amplified segment stand 2.5 to 3 times
   above the background, and so show the amplification. The ribosomal repeat is such a segment in every library, with
   hundreds of copies in a genome and a few in the reference.
4. **RNA on the strand opposite a gene stays assigned to gDNA.** It is hardly read as capture any more, but where the
   annotation admits one strand the solve has no other component for it. Letting the strands override the annotation in
   the solve too was tried. It moved a million fragments of K562 from gDNA to nascent RNA, and raised gene error where
   an abundant RNA has no gene model (`DESIGN.md` §5.3).
5. **Probes that hold a fragment only by a long overlap (issue #27).** The EM's table of gDNA lengths allows for capture
   in proportion to length and no more (`DESIGN.md` §8.3). Where probes need 100 bases of overlap, at 95 % gDNA 1.0 and
   1.2 % of it was called RNA, and at 5 and 50 % gDNA 7,188 to 43,462 fragments too many were called nascent RNA. The
   same law sets the efficiencies of short exons too low in real libraries (2026-12-28). In a captured lung cancer
   library (FFPE, Twist's core exome), over the genes with spliced RNA, exon regions of up to 300 bases hold 2,263
   fragments of gDNA by their strands and 2,586 by calibration. The EM spreads the locus's gDNA by the reader's
   efficiencies, which leaves 625 there, and gives 1,061. In longer regions the three agree (3,996, 3,861 and 3,875).
   The reader lets capture grow in proportion to the target bases that a fragment holds. In that library no fragment of
   120 to 160 bases was seen that holds fewer than 40. *Refused*: placing the locus's gDNA by calibration's own density.
   It overshoots in five of seven libraries, and weighed against the reading it costs 30,613 fragments of gene error on
   the benchmark's captured libraries with strands.
6. **One error of the strand rate, shared by every place.** The solve reads each place's strands at what its own rate
   may be off by, the scatter that the junctions show and what is unknown of the library's rate (`EQUATIONS.md` §6c).
   *That replaces the ruling that every place is read at the one rate, and the owner is to confirm it* (`DESIGN.md`
   §5.3). The second part is the same for every place, and is still taken for each place's own. So a few spliced reads
   that mislead do so everywhere alike. The strands of the exons themselves could tell: none of a library's RNA lies
   further from one half than its rate.
7. **The level of a captured exon, from each neighbour's likelihood at every level.** An exon is read by its strands
   against surroundings that enter as one number each, and against a Gamma law of the library's levels, which one gene
   captured far more than the rest can widen (`DESIGN.md` §7.2, statement 4). Weighing each neighbour's likelihood level
   by level, and fitting the law of the levels without an assumed shape, reads small panels closer to the simulator's
   yields and some large designs a little farther from them (a prototype, 2026-12-25). It would also reach amplified
   segments, which are now read too low.
8. **Captured introns without strands.** The solve compares an intron with the space between genes and reads what is
   denser as unspliced RNA. In a captured library a probe can have put gDNA there. In public captured DNA without RNA
   (SEQC2), read without strands, 2.1 of 6.4 million fragments are called RNA. Of those that calibration places within
   regions, nine in ten lie in introns, most of them in some 1,500 of 46,000. Unspliced RNA runs across both ends of its
   intron, so what crosses there bounds it. One more term in the intron's law (a prototype, 2026-12-27) takes the 2.1
   million to 1.4, and in four mixtures with captured RNA the gDNA at a wrong locus from 6.8 to 5.4 of 13.9 million
   fragments. It is not finished: on some simulated captured libraries it still breaks an invariant of the sweep.

### Chosen numbers that are left

Four independent readers went through the code of the morning of 2026-12-28 (`b9f728b6`) for every number, limit and
rule that is fixed by hand, and compared each with 0.8.3. What is measured below was measured on that version, before
the repairs of the third review and of the evening, and not again. No setting of 0.8.3 has another value but the stops
of two fits (`capture_fit_tolerance` and `background_fit_tolerance`, `1e-9` each). Two are gone since: how far a read
may run into an intron, because the bases themselves decide, and the minimum of five regions. What can be varied was
varied, one number at a time, on real reads of one to six million pairs. Seven libraries are of a supported kind:
uncaptured SEQC2 RNA with 18 % of K562's DNA, the same with 20 % and with 100 % captured reads, a mixture of half DNA
with 40 % captured, K562 RNA with a quarter of DNA, with strands and without, and yeast RNA with 22 % genomic reads. The
eighth is not: captured SEQC2 RNA with half captured DNA, its strands removed. What moves is the summed change of gene
counts, the most of the seven and that of the eighth. The copies of the ribosomal repeat count as one gene, because they
change places at anything. Sequencing one of the seven again would move 33,000 to 93,000 fragments.

| What is chosen | In 0.8.3 | Varied | Genes moved, supported | Captured, no strands |
|---|---|---|---:|---:|
| The EM's gDNA prior counts for one fragment a unit | same | half, twice | 21,360 | 15,862 |
| One object in a hundred leaves the background for a reason of its own (`intron_departure_prior`) | same value, more uses | half, twice | 18,585 | 53,881 |
| An object's gDNA share is the median of a mixture that may hold no RNA | same | the mean | 11,975 | 284,567 |
| A fragment is 1,000 bases long at most | same, and a longer gDNA fragment is now impossible | 800, 2,000 | 11,595 | 24,179 |
| Where the readings are no capture the library was captured as often as not, and then its exons are raised as often as not, so raised exons weigh four to one at most | new | ¼, ¾ | 6,575 * | 0 * |
| RNA that does not follow the readings refutes them as often as not, so it weighs two to one at most | new | see below | | |
| Three refits of the gDNA density law, settled or not | same | two, six | 6,246 | 162,262 |
| The middle half of a posterior locates an object | new | 40 %, 80 % | 4,525 | 85,938 |
| An object counts for less in the density law beyond a spread of 0.15 decades, a tuned constant | same value, held against another width | half, twice | 4,091 | 17,838 |
| A base outside a transcript costs a factor of ten | same | 3, 33 | 3,980 | 2,582 |
| Two neighbours hold one composition with chance ½ | new | ¼, ¾ | 3,707 | 9,358 |
| In a gene of another kind RNA has an unevenness of its own as often as not | new | ¼, ¾ | 2,643 | 3,934 |
| Candidates below a ten-thousandth of the best are dropped | same | a thousandth, a hundred-thousandth | 2,268 | 497 |
| The two ways of capture are as likely as each other | new | 1 to 3, 3 to 1 | 1,330 | 0 |
| The central 95 % of a posterior weighs it | new | 80 %, 98 % | 897 | 39,218 |
| An object known to less than one nat does not train the law | same value, held against another width | half, twice | 773 | 8,799 |
| Captured places differ by their readings' errors alone as often as not | new | ¼, ¾ | 300 | 0 |
| Kernels of half the distance to the k-th neighbour | same | a quarter, the whole | 253 | 2,870 |
| Half a fragment beside the background | same | ¼, 1 | 85 | 85 |
| 1,000 EM steps at most | same | half, twice | 84 | 134 |
| One object with RNA and one without beside each class | same | half, twice | 81 | 119 |

| Limit of a whole library or read pair | In 0.8.3 | What it does | Measured |
|---|---|---|---|
| Calibration does not read the strands where a rate of 50 % lies within one standard deviation of the library's own | a switch at even odds of a test | Several readings change at once | Between a strand rate of 50.0 and one of 50.3 % in a captured library 58,857 of 3.6 million gene fragments moved, with the copies of the ribosomal repeat as one gene, and 26,296 do now. Most of it was no evidence: a rate a billionth beside one half did the same, because a statement on composition that says nothing kept the level of a neighbour's gDNA back (`EQUATIONS.md` §7.5). Such a statement now closes that way only as far as the strands say something |
| An exon trains the exons' density law in full once more than one expected splice is missing | none | Else as far as its strands show its gDNA | Not varied on the final code |
| No exon lies between two introns | none | The exons show nothing, and capture is read only as far as the RNA shows it; genes of one exon count as not raised | Captured yeast is worse than in 0.8.3 (`MANUAL.md`) |

\* Measured on the rule of 2026-12-27, whose two kinds of exon boundary had the same bound.

The limit of one percentage point at which the boundaries of the exons turned from evidence against capture into
evidence for it is gone since 2026-12-28. All exons are read together, as a chance (`EQUATIONS.md` §7.4). That the
refusal of RNA is bounded at two to one is worth most in archived tissue: at any odds a captured FFPE lung library lost
35 % of the DNA on its exons to RNA, and 13 % so. It costs little in captured RNA without gDNA, whose readings are worth
nothing: on STAR's alignments of the benchmark's library with strands transcript error went 821,878 → 821,989 when the
bound came, and without 907,546 → 921,312. It is 822,035 and 923,724 now.

The numbers of the capture decision were also varied on the pairs of junctions of 488 saved libraries, 127 of them real.
There, and in the row on genes above, the unit was a set of transcripts, and it is a whole gene now. Counted is in how
many the chance of capture crosses one half:

| What is chosen | Varied | Libraries |
|---|---|---:|
| Raised exons weigh four to one at most (measured on the rule of 2026-12-27) | ¼, ¾ | 16, 18 |
| In a gene of another kind RNA has an unevenness of its own as often as not, and otherwise differs as the readings do | ¼, ¾ | 13, 8 |
| Captured places differ by their readings' errors alone as often as not | ¼, ¾ | 2, 1 |
| The two ways of capture are as likely as each other | ¼, ¾ | 3, 1 |
| The larger the share of misread genes the less likely, in a straight line | even, cubic | the chance moves by 0.16 at most in the real ones |

And four places where RNA is still held against what need not be the same RNA:
- a splice that the aligner gave to gDNA certifies RNA in its whole exonic block. In 5.7 million pairs of captured DNA
  without RNA 57 such splices make 490 fragments of annotated RNA;
- a junction's room is the greatest over all isoforms, expressed or not, so too many splices can be expected of one;
- a spliced molecule certifies its whole block, to the end of the longest isoform;
- where nothing shows which of two paths a fragment with an unsequenced middle took, its length alone decides, and gDNA
  can be drawn as spliced.

Single objects switch at even odds in more places, each for itself. A region without a gene is listed or it is not. An
object's enrichment is 1 until it is likelier captured than not, and there an exon passes from its strands' reading to
its count's. An object is all gDNA once *no RNA* holds half of its posterior, as in 0.8.3. The hypothesis *no RNA* is
offered in full unless no splice at all is expected, one annotated transcript of one exon turns the evidence of missing
splices off, and where fewer than two genes show capture its level is the fit's. No count switches at a chance of ½ that
the library was captured: that chance enters as a power. Two warnings do switch there, the one on captured libraries
without strands and the one on regions without a gene.

Rules without a number to vary are left too: a library is as likely captured as not beforehand; a splice junction is as
likely worth one number of reads beforehand as another, from one to all of the library's, which leaves its scatter small
until the reads show one; where no junction shows anything RNA gets gDNA's efficiency to a power that follows from the even
odds above, 0.48 at the captured level, 0.71 at a tenth of its logarithm and 0.36 at twice that; the strands count one standard deviation nearer to ½ than they are read; an exon's boundary is
read half by the exons' density law and half by the other; a level sent by a neighbour is cut at four standard
deviations; the densities of what is unknown in the capture decision are straight lines. In the capture reading one
share stands for a whole library of how much RNA follows, which small panels need by the gene. None of the new numbers
in these tables stands in `config.CONSTANTS`, where the project's own rule puts every fixed number, and
`tests/test_constants.py` does not see them.

The first to take up are the limit at the head of the second table, how strongly exons that are not raised count against
capture, and a warning for unstranded libraries of small panels. Then the strength of the EM's prior, which should come
from how well calibration knows the locus, and the refits, which should run until they settle.

### Found by the second external review

The review of 2026-12-28 has eleven findings, three of which it calls release blockers. The other eight are findings 3,
5, 6, 8, 10, 11 and 12 of the third review (below) and a test that failed on Apple Silicon by the last bit. It holds its
second input fixed now, as the reviewer advised. The three were reproduced and are repaired:

| Finding | Cause | Repair | What it does |
|---|---|---|---|
| The direction of the genome changes counts | Junctions are compared two and two from the genome's low end | Every two neighbours are compared, and a junction with one on either side counts by half with each | The evidence of the two directions lies 0.2 to 2.6 nats apart in four real libraries, where it was 0.6 to 16. In a real mixture whose evidence is balanced the genes change by 8,494 fragments with this repair alone and by 2,816 with all three, where it was 43,053. Over 52 small captured libraries they change by 172 of 8.0 million, where it was 9,074 (0.8.3: 115). What is left lies between near-identical isoforms, as much as another draw of the held fragments moves. In the libraries that were tried it comes from where the EM stops, and is gone with a much later stop. (The project's own measurements, with these three repairs) |
| Mates that contradict each other show the strand rate | Up to half of a mate may lie in the junction that its partner skips | A mate may hold no base there but the next exon's: one that the exon shares, or a mismatch of the read | The drawn library keeps its strand rate and every fragment of the other gene |
| gDNA's lengths lean towards long fragments | A fragment helps to decide on which strand its region is read | It is judged by the region's other fragments alone, by the chance that its strand is the one that holds fewer | 0.50 is read as 0.50 in every genome drawn |

On the main benchmark, summed within each stratum (8 to 10 libraries), the three together took gene error of captured
libraries with strands from 947,247 to 934,455 and transcript error from 4,143,482 to 4,118,492, nearly all of it in one
library (STAR's alignments, 5 % gDNA: 80,350 → 67,487). With all that came after it is 939,911 and 4,166,215. Elsewhere
gene error changed by 1,435 at most, and transcript error by 1,333 without capture. Without strands under capture it
rose by 23,401 of 4.0 million. Of 432 small simulated libraries one is much worse, 5,428 → 27,100 gene fragments off:
98 % gDNA, few probes, and evidence for capture that is balanced (0.30 → 0.19). Without that one the small captured
libraries with strands are as before.

### Found by the third external review

The review of 2026-12-28 read the version with the three repairs above and the one without. It has twelve findings, and
calls the first three release blockers. All of them were reproduced, but for the fifth, which needs a disk that does not
tell capital letters apart. *Before* is the version with the three repairs. The reviewer's own scripts were run again.

| Finding | Cause | Repair | Before → now |
|---|---|---|---|
| 1. One pair between two genes sets gDNA's lengths for the library | A fragment of a rare length made the whole law | The law is believed as far as the other regions still show it when any one is left out | 9,073 false fragments of nascent RNA → 109, and 94 without the pair |
| 2. One spliced pair switches the strand model | A choice between two readings by four conditions | The mean over every explanation; nothing is chosen | 15,358 gene fragments of a fly library → 1 |
| 3. An isoform that is not there gets fragments | Two junctions were compared whose transcripts do not hold the same share of each | They are compared within the range of the transcripts' own ratios | 14,858 to 15,699 fragments → 0 to 439 |
| 4. Contradicting mates train the strand rate | Training came before the pair was refused | The bases in the intron decide first | Ten gDNA pairs took all 300 fragments of another gene → none |
| 5. An annotated BAM can replace a table | Names were compared with their capital letters | Compared without, and again once the tables exist | Not run on such a disk |
| 6. A pair on the last empty exon moves other genes | The exons' density law rested on a tenth of one exon | It is weighed against all exons | 5,823 to 7,638 fragments → 0.1 at most |
| 7. The fifth region switches the density law on | A minimum of five regions | The minimum is gone | One pair moved 1,204 fragments of another gene → none |
| 8. Fragments that fit several places supplied evidence by strand | One share was applied to both strands | The exons' ends are read by their strands where every fragment of an end fits one place, and else by the count of those that do | 738 fragments of gDNA → 0 |
| 9. The first read at a junction changes its neighbour's weight | Empty pairs were dropped before neighbours were counted | Neighbours are counted from the annotation | Ten spliced pairs, one at each of ten genes, moved 1,108 transcript fragments → 23 |
| 10. One gene can show that a library was captured | Every set of transcripts was a witness | A whole gene is one | A chance of 0.9998 at ten sets → 0.02 |
| 11. One spliced placement makes a repeat template slow | Every pair of placements was compared with every other | A placement without a splice is compared with the spliced ones alone | 262 ms at 110 placements → 6 |
| 12. "Within half a standard deviation" is not true of every split | The sentence was too general | It says where it holds (`EQUATIONS.md` §6c), and the case is a test | The program is as it was |

Of what the review proposed to take out the minimum of five regions and the length law of a single region went with
these. The choice between two strand models went too, for a mean over both, as it had proposed to try. That the strands
alone may train the exons' density law stayed (`EQUATIONS.md` §9i, *Refused*). The minimum had a use: where no read
aligns between the genes of a small reference and much gDNA is there, 2,273 to 3,551 of 2,900 to 3,800 gDNA fragments
are called RNA now, and 1,410 to 1,952 were with it. An independent reader then tried to break the new rule on capture,
and found that it took amplified RNA for captured. That is repaired too (`TRAPS:
fragments-of-one-molecule-are-one-witness`).

### Found when every set was compared again

The version with those twelve repairs went to the review branch (`448cd1b9`) after the main benchmark and the real
libraries had been compared, and not every simulated set. Two sets had lost what the version before had gained. The
exons showed capture only by the share of them that is raised, and in a small panel that share is small. The strands now
tell the two things that raise an exon apart (`EQUATIONS.md` §7.4). Gene error, summed over simulated captured libraries
with strands:

| Panel | Libraries | 0.8.3 | Before the twelve repairs | With them | Now |
|---|---:|---:|---:|---:|---:|
| 1 to 20 genes | 88 | 2,008,339 | 1,848,974 | 1,986,130 | 1,812,084 |
| 50 genes | 349 | 24,062,595 | 16,558,177 | 23,777,267 | 20,436,285 |
| 200 genes and more | 144 | 9,780,089 | 7,277,106 | 7,484,444 | 7,401,967 |
| All genes | 65 | 1,569,055 | 1,481,001 | 1,453,500 | 1,300,942 |

A second fault showed in the review's own control for the direction of the genome (`mirror.py`), whose genes all hold
RNA. No exon could be read there, the chance of capture was exactly 0, and the RNA that shows it was not asked. A single
fragment on the exon of a gene without RNA switched the correction on and changed the counts by 235,850 in sum, in a
library of 182,216 read pairs. The chance is now that of a library whose exons show nothing, and the same fragment moves
none. In 60 public libraries of bacteria, yeasts, fly, worm, mouse and *Arabidopsis* annotated RNA changes by 0.21 % at
most.

What is left of the loss at 50 genes is the RNA's: it shows less of its capture since a gene counts as one piece of
evidence, and is corrected less. Captured DNA with next to no RNA is found in part where each gene has a single probe.
Of ten million DNA fragments beside ten of RNA 1.6 million are called RNA, where it was 0.4 million before the twelve
repairs, 4.2 million with them and 3,427 in 0.8.3, which took the few spliced reads for proof of perfect strands.
Fifteen archived tumours, the main benchmark, single cells and uncaptured libraries stay as they were.

### Found by six readers before the release

On the evening of 2026-12-28 six independent readers tried to break the candidate, and others tried to refute what they
found. One drew 270 small libraries of 27 kinds and added or took away single read pairs, 98,000 times. One left single
pairs out of 27 public libraries. Two read the code, one the documents, and one built, installed and used the package.
What was repaired, by what one read pair moved:

| What decided | Before | Now |
|---|---:|---:|
| One spliced pair took an exon out of the evidence for capture (`EQUATIONS.md` §7.4), of 6,300 pairs | 1,825 | 7 |
| The second spliced pair gave RNA a length law of its own (§4.6), of 5,500 | 1,601 | 19 |
| No fragment where no probe reaches, or one: capture was not read, or in full, of 5,500 | 1,113 | 24 |

- *A gap of one to three bases between two annotated exons is no intron.* Annotations write a frameshift so. The RNA
  holds those bases, and every read runs through them. The rule that one base of an intron contradicts a transcript then
  ruled OAZ1, PTEN, POLR2A and some fifteen other genes out for a pair that needs one of their real introns. Of 4,000
  simulated pairs of a made-up gene with such a gap about 600 were withheld, and 6.5 to 7.5 % of those of OAZ1, OAZ2 and
  OAZ3 under RefSeq's annotation (3 % at most under GENCODE's). In 4 million real pairs of K562 none was.
- *A junction at which no transcript has room for a fragment* ended the run without output. It tells nothing now.
- *The distance between two neighbouring junctions* was wrong, even in its sign, where unknown sequence lies between.
- *Genes that fill their contigs* counted as one gene for the strands' evidence.

*Refused, with the reason.*
- The EM's budget at ten times its size. It lets the few loci at the limit converge, such as two copies of the 5.8S
  ribosomal RNA in fission yeast, between which every read pair moves some 1,500 fragments. But the benchmark's gene
  error without capture rises, with strands from 137,140 to 159,002 fragments and without from 149,535 to 170,651,
  transcript error hardly changes, and five of its libraries aligned with STAR took 2.4 to 5.8 times as long.
- A bound on what one place shows in the capture fit. An archived tumour without strands is then read in one way
  whichever pair is left out. But a tumour with strands had its enrichment read at 2.1 where it was 8.3.
- The library's strand rate read as fitted where it lies within one standard deviation of a half. It takes a third to
  two thirds of the step there away, and the solve fails where the rate is a half but for rounding.

*Left.*
- Of a library with 5 to 14 spliced pairs in all, each of them can still move a fifth and more: they show whether the
  library keeps its strands.
- In a captured library with next to no gDNA the chance of capture can lie anywhere, and few fragments decide where. In
  SEQC2's captured RNA without added gDNA, 5.7 million pairs, one more fragment inside an exon moved the gDNA pool from
  45,157 to 52,967. Reading every exon that a fragment touches is no way out (`EQUATIONS.md` §7.4, *Refused*).
- Copies of a gene that are identical in every read can change places with a single pair anywhere (`MANUAL.md`,
  *Near-identical transcripts*).
- A captured library without strands can be read in two ways that fit almost equally well (`MANUAL.md`, *An unstranded
  captured library is unsupported*).
- The junctions' strand fit takes 43 seconds at 200,000 junctions without strands, on one thread.

### Remaining validation and open questions

- **Bar 5 (`SUCCESS.md`), read against 0.7.1**, built from its tag and run on the same reads: over the 24 in-scope rows
  at 5 % gDNA and more, on the ladder with both inputs and on both length panels, 0.9.0's error is no larger on 24 by
  transcripts and on 24 by genes. The closest are, 0.7.1 → 0.9.0, transcripts 223,646 → 148,109 (the ladder at 5 % gDNA,
  not captured, without strands) and genes 21,841 → 15,701 (the ladder at 5 % gDNA, not captured, without strands).
- **Calibration 5 % gDNA target under capture (issue #91):** stranded capture-ON Bar 1 remains above 5 %: 8.64 %
  (`(78,908 − 35,709) / 500,004`), from 9.70 % in 0.8.3.
- **Unstranded capture (issue #4):** unsupported stratum; emits a runtime warning when capture is detected.
- **Capture-reader cleanups (issue #133):** items 1–2 went in 0.8.3, and the code the other items name is gone with the
  law it belonged to. The strand-only first-solve audit stays open.
- The tilt-window search now starts from local curvature and slope (issue #134). Check the
  result against direct integration and measure wall time across depths and thread budgets.
- **Retrocopies and template switching (issue #140):** split from issue #117 at the 0.8.3 release, which ships the
  short-anchor microhomology rule and its twin rule.
- **Microhomology calibration boundary channel (issue #120):** splitting the microhomology channel in calibration would
  recover #117's 0.36–0.47 point 5 % gDNA calibration cost; requires a scan payload change (owner's call).
- **Ribosomal RNA gene models (issue #122).** Settled by the owner on 2026-12-25: the genes are part of the reference,
  `rigel rrna` writes them for the genome of any animal, plant or fungus, and `rigel index` refuses an annotation
  without them. Open: a model of the mitochondrial light strand, which holds 0.12 of the 1.13 million fragments of K562
  still assigned to gDNA.
- The solver refines narrow conditional posteriors (issue #129). The incoming messages still depend on the original
  grid. Check accuracy where they determine the result.
- On sparse capture panels measure within-gene error and confirm target coverage with a probe
  manifest before changing the local capture estimates (issue #83).
- **Short exon regions under sparse capture (issue #119):** a short exon with no gDNA of its own is now read with the gDNA
  its fragments can reach (`DESIGN.md` §7.2). Check the junction beside it: `junction_capture_cap` is still fitted apart.
- Recheck issue #138 on native Apple Silicon. The development kernel anchors steep profiles at their high endpoints
  and records nonconvergence at the panel width or log precision limit. Linux tests cover slopes through 10¹⁸.

### Whole-library measurements

The measurements below describe the original 0.8.3 work and the bottlenecks at that time.
Development now loads compact columns, reuses the splice graph, frees coverage weights
after initialization, and runs the second pass and BAM output in parallel.
Remeasure peak memory and elapsed time at fixed resources on the same libraries. Include
a library with a giant connected locus and report the cost of the solver separately.

1. **A deep library's memory** (issue #39; the initial fix shipped in 0.8.3). On an ENCODE K562 total RNA library of 81 M
   read pairs, 0.8.2 peaks at 59.7 GiB fractional, and its sampled run does not finish in four hours. The 0.8.3
   development build ran it in 33.0 min at 30.9 GiB fractional and 34.1 min at 30.9 GiB sampled. Every number is
   bit-identical except which fragments the sampled repair moves. The giant locus is not caused by the rDNA and 7SL: it
   survives their removal. The receipts are in `$RIGEL_RUNS/pilots/rigel_memory/` (`next/ASSESSMENT.md`). Four changes
   make the difference:
   - the second pass's held fragments are moved and drained in slices, not copied;
   - a locus reads its candidates off the partition;
   - the sampled repair searches in phases, not once per stranded fragment;
   - the giant locus's solve runs on all its threads (2026-12-01): 440 s instead of 882 at 81 M pairs.

   The exact tilt integral (issue #106, 2026-12-02) made calibration's sweep the run's largest single stage: 510 s of
   main's 38:41 sampled run at 81 M pairs. Its refits integrated each slot's tilt rows again on inputs they do not
   change, and now read them back (2026-12-02, bit-identical): the sweep 282 s, the run 35:02, the kept rows
   896 MiB, unmapped when calibration ends.

   The remaining costs then measured at eight threads were as follows.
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

Cluster comparisons should include real reads, whole-transcriptome simulations and
paired ablations. Measure uncertainty across independently generated libraries.
Repeated fits of one library measure reproducibility.
