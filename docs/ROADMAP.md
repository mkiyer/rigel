# ROADMAP — the state and the next steps

The tool's state in one paragraph, the claims that still hold with the instrument that re-derives each, and the ordered
next steps. Every open problem's substance is in its GitHub issue (https://github.com/mkiyer/rigel/issues); how
performance is judged is `SUCCESS.md`; the changelog is git.

## 0.8.3, released 2026-12-15

0.8.3 (tag `v0.8.3`) holds, on top of 0.8.2: a deep library's memory (issue #39), the fixes of a full code review
(issues #93–#115), the crash fix of issue #111, a cleanup that moved no number (issues #116, #80, #81), the short-anchor
microhomology rule (issue #117; index format 14), calibration's binomial strand term (`8b65f1e7`), the two-component
negative-binomial capture reader (issue #118, closing issues #121, #123–#128, #136, #139 and items 1–2 of #133), blinded
cross-capture transfer provenance (issue #135), output/NFS/BAM/EM hardening (`summary.json` schema 12), and the opt-in
rRNA reference builder `scripts/build_rrna_gtf.py` (issue #122). See the changelog for unreleased changes.

**Two-component negative-binomial capture reader (`DESIGN.md` §7.2, `EQUATIONS.md` §11; issue #118).** Replaces both
0.8.2's whole-library reader (issue #92) and `main`'s earlier 64-level shifting-grid reader (`r2`). It fits genic gDNA
directly on raw booked counts `k` (masked to finite variance and `k ≤ obs`) as a two-component negative-binomial mixture
— an uncaptured background `(ρ_bg, φ_bg)` and a captured component `(ρ_c, φ_c)` with `φ_bg ≤ φ_c` — via monotone
single-start ECM (`capture_fit_tolerance = 1e-8`, `capture_fit_max_steps = 1,024`, observed `1–158` steps across all 98
simulated and real libraries). A single-regime null is tested with 3-df Schwarz BIC and dual linear-weight
self-normalised Vuong statistics (`min(Z_Vuong, Z_elev) > sqrt(3 log W)`), plus a half-fragment zero-background guard.
Active objects read out their arithmetic posterior mean efficiency with continuous NB (`interp_k = False`), tempered by
`w = D / max(A, T − A)` and summarised by `a_r`-weighted median saturation.

**Blinded cross-capture transfer and 3-state provenance (`EQUATIONS.md` §12; issue #135).** Calibration's transfer
kernel carries a 2-bit 3-state lower-floor provenance (`unknown`, `weak_only`, `certified`, packed at 1 byte/slot) plus
a `Uniform(0, 1)` intron-abundance Bayes factor on the λ lattice (`intron_bf_favors`) so weak count-only dips never
exclude opposite pure-RNA tilt atoms across blinded or one-sided hops while genuine upstream certified floors are
preserved unconditionally across noisy intermediate slots. On the stranded 5 % gDNA captured simulation, the combined
reader and transfer changes lower calibration excess from `10.23 %` on `r2` to `9.70 %` (`(84,231 − 35,709) / 500,004`,
still above the 5 % target in issue #91).

**Primary diff against `main` (`r2`, 82 development libraries = 74 Armis2 Nov-26 + 8 Dec-11, pinned `nt = 1` fractional,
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
- **Repeated validation (10 additional draws vs `r2`):** stranded capture ON (6): `−5,662` gene (`5 / 1 / 0`), `−42,751` tx
  (`3 / 1 / 2`); stranded capture OFF (4): `−191` gene, `+6,284` tx (`fresh_cnv/g05_off` reads `w = 0.1516`; issue #132).
- **Booked gDNA decomposition:** the capture reader leaves `k_r` and `k_b` bit-identical (`92 / 92` exact match, `max |Δ| = 0`);
  issue #135's transfer changes move booked gDNA on stranded libraries toward truth (`0.0` on all `30 / 30` unstranded
  rows; `−2,303` stranded OFF, `−36,072` stranded ON; Bar 1 oracle error `−4,915` on stranded capture-ON).

**Since `0.8.2` and release bars (Bars 1–3 & Bar 5):**
- **Bar 5 vs `v0.7.1` (24 genome-wide core rows, same BAMs):** wins **24 / 24** on both genes and transcripts
  (`−356,752 / −1,107,618` stranded OFF; `−917,402 / −3,017,923` stranded ON; `−752,260 / −3,682,386` unstranded OFF).
- **Direct tagged `v0.8.2` (24 core rows, same BAMs):** `−7,695 / −30,009` (`5/8 · 5/8`) stranded OFF, `+15,034 / +66,135`
  (`3/8 · 3/8`) stranded ON, `−17,747 / −65,662` (`4/8 · 5/8`) unstranded OFF. On the 8 small-reference stranded
  capture-ON rows: `+3,553 (+5.6 %) / +146,082 (+10.3 %)` vs `v0.8.2` (`−1,691 / −29,476` vs `r2`). Across all 33
  stranded capture-ON rows, the `pre_npmle` development proxy (`pre_npmle → 0.8.3`) moves `−427,806` gene / `−2,038,072` tx
  (`−374,413` gene / `−1,547,868` tx on the 50-gene panel, driven primarily by `8b65f1e7`; omitting both small panels
  moves `−50,014` gene / `−971,007` tx, and `−632,136` tx vs `r2`).
- **Bar 1 (`9.70 %`, issue #91):** stated in `MANUAL.md` (`(84,231 − 35,709) / 500,004`, total Bar 1 `Δ vs r2 = −4,907`).
- **Bar 2 (16 zero-gDNA controls, issue #131):** `16 / 16` exact capture-reader neutrality (`w = 0.0`, `sat = 1.0`,
  `em_effective_length == effective_length`); residual upstream gDNA remains `19–8,822` fragments across development rows.
- **Bar 3 (within-gene measure from `ruler_vs_truth.py --scale`, `width_step = 1`):** both `g00` rows exact; 3 captured
  rows improve over `r2` (`ladder/g05`, `ladder/g98`, `lowg/g003`) and 4 show small increases (`+0.00006` to `+0.00212`).

**Real libraries, live calibration-only censuses (16 libraries by protocol cohort, Armis2, index format 14):**
- **Uncaptured total RNA (K562, 2 M and 81 M pairs):** both stand down to `gdna_capture_weight = 0.0000`, `sat = 1.0`
  (`81 M` fell from `0.6118` on `r2`, closing issue #121; passes all 6 leave-top-`N`-out leverage checks without rRNA
  models). Adding 45S rRNA models via `scripts/build_rrna_gtf.py` removes ~17 M unannotated rDNA gDNA fragments on K562
  (issue #122), with its antisense and leave-top-5 gDNA leverage caveat documented in `MANUAL.md`.
- **Captured cfRNA cohort (11 libraries across enrichment quantiles):** 3 strongly enriched libraries stay active
  (`w = 0.987–1.000`, `sat = 1,795–12,614`); 8 weakly enriched libraries stand down to `0.0000` (`Z_elev ≤ 5.6 < 6.55`).
- **Captured-DNA / RNA dilution series (VCaP, 1 %, 10 %, full depth):** 1 % stands down (`0.0000`, `dLL = 0.0`); 10 % reads
  `0.751` (`sat 105`); full depth reads `0.963` (`sat 391`). Note that `φ_c` sits on its `φ_bg` floor on full-depth and
  10 % VCaP (`1.405 / 1.405`, `2.925 / 2.924`), under investigation for 0.9.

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
alignments and on STAR's, the 0.8.0 candidate beats the tagged 0.7.1 in the three in-scope strata: Brier 0.23–0.88 of 0.7.1's on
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
shipping (now released through 0.8.3). The validation's receipts are in `$RIGEL_RUNS/prototypes/2026-11-02_preview_validation/`, the re-score's in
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
| The transfer policy beats silent on unstranded × capture OFF, unstranded × capture ON, and the contaminated stranded rows | `policy_benchmark.py --panel ladder` |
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

### 0.8.4 candidate

The patch release keeps the 0.8.3 model, index format 14 and summary schema 12. It addresses output
and index safety, deterministic parallel accumulation, native concurrency, diagnostics and reproducible
benchmarking. Check the six non-timing tables against a one-thread 0.8.3 control at fixed BAM order
and seed. See `TESTING.md` §0. Install each candidate in a separate environment and rebuild its caches.

The patch matched all 486 scientific files across the 64 sampled, 16 fractional
and deep K562 comparisons. The two-host storage tests passed on NFSv3. The
[validation record](dev/VALIDATION.md) identifies the builds and checks. Both
candidates still need a native Apple Silicon run. Follow the [issue priorities](dev/DEVELOPMENT_PRIORITIES.md)
and [benchmark plan](dev/BENCHMARK_PLAN.md) for the remaining experiments.

### 0.9.0 development

The development line revises splice detection and long-fragment scoring, sums scan weights
exactly, solves each locus in canonical order and safeguards acceleration. It also changes
how calibration handles weak strand information and concentrated posteriors. Assess the
combined changes against the patch candidate. Use one-change comparisons to attribute effects.

VBEM remains the default. The two experimental MAP modes report per-locus objective
bounds. A certified fit can still give an inaccurate split between nearly identical
transcripts. Check the per-transcript error, group totals, gene error and RNA and DNA
pools separately. Include both assignment modes in the stability checks. See `TESTING.md` §0.

An 8,192-transcript cycle with just one direct observation exposed slow transfer of evidence
between solver blocks. The Newton modes can now take a joint step with bounded sparse
elimination. The solver checks the full objective before accepting each step.
Remove the direct observation and different allocations can attain the same optimum.

A separate paired-end stress test uses 480 pairs of human transcripts that differ by 1–20
bases at one end. Each pair visits five mixtures on the same underlying draws. For 123 pairs,
every read string was identical across all five mixtures, including both pure cases. The
1,000-iteration VBEM fit at `1f038ab9` improved the aggregate transcript error
over 10,000 iterations of 0.8.3, but worsened it when only the shorter transcript was
expressed. Retain both pure cases as separate checks before claiming an improvement.
The example uses simulated uniform starts and does not measure how often this happens
in human samples.

Evaluate the experimental robust capture test on real and simulated focal amplifications,
including uncaptured controls. Score real-read DNA titrations against exact RNA-only
twins. Compare every tool on the same reference within each arm, with identical inputs
and alignment settings wherever shared. Treat the titration as a test of drift. Only
the added DNA has a known origin.

In the 10-million-pair stranded simulation at 0.3% DNA, turning on the capture reader reduced
absolute gene error by 84,139 fragments and added 641,967 to transcript error with
the VBEM implementation at `b1a89a95`. CACNA1I accounted for 117,585 of the increase. At 1% DNA, total transcript error fell
by 60,329 but MTMR3 increased by 67,299. These are paired comparisons on the same captured
reads with the capture adjustment disabled as the control. Recheck the entire dose range and
the allocation within each gene before attributing the effect to one calibration message.

In the 50% DNA simulation with longer RNA fragments, supplying the true relative yields
within MTMR3, CACNA1I, IFNAR2 and IFNAR2-IL10RB reduced the sum of transcript errors for those
genes by 68,469 fragments. Their gene error increased by 1,427. Both VBEM runs at `66b4a7e6`
converged on all three affected loci within 10,000 iterations. The comparison fixes the
sum of the fitted lengths in each gene and keeps the remaining model inputs unchanged.
It tests sensitivity to relative lengths. A method for estimating them still needs
separate validation.

### Additional calibration experiments

1. **Relaxed capture dispersion floor (`φ_c ≥ φ_bg · ρ_bg / ρ_c`).** The 0.8.3 law enforces `φ_c ≥ φ_bg`, which binds on
   full-depth and 10 % VCaP (`1.405 / 1.405`, `2.925 / 2.924`). Relaxing to `φ_c ≥ φ_bg · ρ_bg / ρ_c` keeps the
   large-count log-likelihood-ratio slope nonnegative (without guaranteeing global monotonicity at all opportunities)
   while allowing saturating-bait capture tighter than background scatter.
2. **Tilt-atom RNA-presence prior.** Couple the no-RNA hypothesis with calibration's tilt atoms to tighten sparse-object
   calibration without altering deep slots.
3. **Sub-fragment (`0 < k < 1`) continuous readout refinement.** Refine the continuous negative-binomial readout behaviour
   for fractional posterior gDNA counts below 1 while preserving continuity at `k = 0` and `k ≥ 1`.
4. **Local background for copy-number variation and aneuploidy (issue #132).** Separate regional copy-number segments
   (`0.5×–4×`) and focal amplifications from hybrid capture (`cnv/g05_off` currently reads `w = 0.127–0.152` on both
   seeds, and synthetic discrete CNV segments without capture can read `0.42–1.00`).

### Remaining validation and open questions

- **Calibration 5 % gDNA target under capture (issue #91):** stranded capture-ON Bar 1 remains above 5 %.
- **Unstranded capture (issue #4):** unsupported stratum; emits a runtime warning when capture is detected.
- **Capture-reader cleanups (issue #133):** the duplicate NB code and per-call thread pools (items 1–2) went in 0.8.3.
  The rest stays open, the strand-only first-solve audit among it; the two-component reader replaced some of
  the code the other items name, so each is to be read again against it.
- The tilt-window search now starts from local curvature and slope (issue #134). Check the
  result against direct integration and measure wall time across depths and thread budgets.
- **Retrocopies and template switching (issue #140):** split from issue #117 at the 0.8.3 release, which ships the
  short-anchor microhomology rule and its twin rule.
- **Microhomology calibration boundary channel (issue #120):** splitting the microhomology channel in calibration would
  recover #117's 0.36–0.47 point 5 % gDNA calibration cost; requires a scan payload change (owner's call).
- **Opt-in rRNA reference models (issue #122):** `scripts/build_rrna_gtf.py` ships opt-in; default GENCODE annotations
  still omit 45S rDNA units.
- The development solver refines narrow conditional posteriors (issue #129). The no-RNA odds and
  incoming messages still depend on the original grid. Check accuracy where they drive the answer.
- On sparse capture panels measure within-gene error and confirm target coverage with a probe
  manifest before changing the local capture estimates (issue #83).
- **Short exon regions under sparse capture (issue #119):** `junction_capture_cap` prices a short exon with zero gDNA of
  its own as uncaptured; four borrowing schemes were refused (`DESIGN.md` §7.2), so recovery belongs in the cap fit.
- **Second-pass multimapper deposits per object (issue #1):** recording deposits per object would remove residual
  uncaptured STAR multimapper inflation without relying on the RNA-share weight.
- Recheck issue #138 on native Apple Silicon. The development kernel anchors steep profiles at their high endpoints
  and records nonconvergence at the panel width or log precision limit. Linux tests cover slopes through 10¹⁸.

### Whole-library measurements

The measurements below describe the original 0.8.3 work and the bottlenecks at that time.
Development now loads compact columns, reuses the splice graph, frees coverage weights
after initialization, and parallelizes the partition scatter, second pass and BAM output.
Remeasure peak memory and elapsed time at fixed resources on the same libraries. Include
a library with a giant connected locus and report the cost of the solver separately.

1. **A deep library's memory** (issue #39; the initial fix shipped in 0.8.3). On an ENCODE K562 total RNA library of
   81 M read pairs, 0.8.2 peaks at 59.7 GiB fractional, and its sampled run does not finish in four hours. The 0.8.3 development build ran it
   in 33.0 min at 30.9 GiB fractional and 34.1 min at 30.9 GiB sampled. Every number is bit-identical except which
   fragments the sampled repair moves. The giant locus is not the rDNA's and 7SL's doing: it survives their removal. The
   receipts are in `$RIGEL_RUNS/pilots/rigel_memory/` (`next/ASSESSMENT.md`). Four changes make the difference:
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
