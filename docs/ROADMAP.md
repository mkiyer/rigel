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
- **Repeated validation (10 additional draws vs `r2`):** stranded capture ON (6): `−5,662` gene (`5 / 1 / 0`), `−42,751`
  tx (`3 / 1 / 2`); stranded capture OFF (4): `−191` gene, `+6,284` tx (`fresh_cnv/g05_off` reads `w = 0.1516`;
  issue #132).
- **Booked gDNA decomposition:** the capture reader leaves `k_r` and `k_b` bit-identical (`92 / 92` exact match, `max |Δ|
  = 0`); issue #135's transfer changes move booked gDNA on stranded libraries toward truth (`0.0` on all `30 / 30`
  unstranded rows; `−2,303` stranded OFF, `−36,072` stranded ON; Bar 1 oracle error `−4,915` on stranded capture-ON).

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

**Real libraries, live calibration-only censuses (Armis2, index format 14):**
- **Uncaptured total RNA (K562, 2 M and 81 M pairs):** both stand down to `gdna_capture_weight = 0.0000`, `sat = 1.0`
  (`81 M` fell from `0.6118` on `r2`, closing issue #121; passes all 6 leave-top-`N`-out leverage checks without rRNA
  models). Adding 45S rRNA models via `scripts/build_rrna_gtf.py` moves ~17 M K562 fragments to annotated RNA, 16 M of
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

The validation of ec996bba is closed. On the 16-condition ladder, on the simulator's alignments and on STAR's, the 0.8.0
candidate beats the tagged 0.7.1 in the three in-scope strata: Brier 0.23–0.88 of 0.7.1's on identical reads, and
transcript error 0.10–0.47 of 0.7.1's. It also states eight failures, each an open entry but those marked closed:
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

The development line revises splice detection and long-fragment scoring, sums scan weights
exactly, solves each locus in canonical order and safeguards acceleration. It also changes
how calibration handles weak strand information and concentrated posteriors, and what a message about composition costs
(`DESIGN.md` §6b). Its capture reader is new: it reads every object with the gDNA its fragments can reach, by six numbers
learned from the library (`DESIGN.md` §7.2, `EQUATIONS.md` §11 and §11b). An unstranded library that looks captured is
warned about.

**Against the released 0.8.3**, the same reads through both, fractional, one scan thread. Each cell is 0.8.3 → 0.9.0 in
fragments of 10 million pairs: the gDNA pool's signed error, gene absolute error, transcript absolute error. The STAR
rung (reads aligned by STAR, as a user's are):

| Library | gDNA | Gene | Transcript |
|---|---|---|---|
| unstranded, uncaptured, no gDNA | 5,093 → 1,651 | 30,573 → 32,534 | 190,432 → 161,970 |
| unstranded, uncaptured, 5 % | −11,351 → −3,000 | 32,302 → 35,032 | 186,925 → 179,318 |
| unstranded, uncaptured, 50 % | −69,106 → −42,806 | 22,985 → 24,569 | 126,585 → 118,661 |
| unstranded, uncaptured, 98 % | −145,567 → −136,770 | 10,857 → 10,873 | 29,146 → 29,022 |
| stranded, uncaptured, no gDNA | 3,689 → 3,597 | 25,911 → 33,561 | 186,280 → 175,722 |
| stranded, uncaptured, 5 % | −10,786 → −9,036 | 22,241 → 22,308 | 174,957 → 139,591 |
| stranded, uncaptured, 50 % | −79,973 → −76,210 | 18,307 → 20,690 | 116,399 → 108,378 |
| stranded, uncaptured, 98 % | −144,543 → −144,197 | 7,224 → 7,163 | 25,100 → 24,952 |
| stranded, captured, no gDNA | 1,184 → 1,014 | 225,487 → 225,810 | 822,614 → 822,548 |
| stranded, captured, 5 % | 8,248 → 6,566 | 106,385 → 83,572 | 618,452 → 502,855 |
| stranded, captured, 50 % | −6,086 → −4,357 | 80,071 → 72,729 | 279,899 → 238,926 |
| stranded, captured, 98 % | −40,838 → −48,939 | 31,503 → 30,574 | 48,227 → 46,964 |
| *deferred:* unstranded, captured, no gDNA | 1,421 → 538 | 320,348 → 320,207 | 909,493 → 907,532 |
| *deferred:* unstranded, captured, 5 % | −154,603 → 56,960 | 213,613 → 136,779 | 1,109,387 → 613,257 |
| *deferred:* unstranded, captured, 50 % | −639,567 → −273,196 | 307,943 → 220,391 | 593,638 → 483,867 |
| *deferred:* unstranded, captured, 98 % | −1,307,756 → −1,013,011 | 208,011 → 206,238 | 239,167 → 241,286 |

What got worse, shipped stated:
- **gene error on uncaptured libraries**, most at 5 % unstranded (+2,730). The converged EM accounts for it;
- **isoforms in simulated libraries of only 50 genes** and 200,000 fragments (`DESIGN.md` §9.6): +2,770 transcript
  fragments a library where uncaptured, +4,360 where stranded and captured (gene error −890), +4,244 where unstranded and
  captured (*deferred*). The converged EM accounts for it: the captured libraries with no gDNA, where no capture is read,
  rise as much;
- **isoforms on the test chromosome**, for the same reason: transcript error goes 80,714 → 123,896 with no gDNA, 71,008 →
  98,828 at 5 % gDNA, 46,567 → 68,485 at 50 %, stranded and uncaptured. 0.8.3 rises the same way when it is given 30,000
  iterations;
- **isoforms on unstranded, uncaptured genomes at the simulator's own alignments**: 143,352 → 147,637 at 5 % gDNA,
  103,218 → 104,571 at 50 %, 126,517 → 128,358 with none. Aligned with STAR, the same libraries improve;
- **some uncaptured libraries read a small capture weight** where 0.8.3 read exactly none. It is at most 0.28 on 104
  simulated small panels with very uneven gDNA. Real K562 reads at most 0.002 at 2 million pairs and 0.02 at 81 million.
  On STAR's stranded library with no gDNA a weight of 0.0102 costs 16,394 transcript fragments, over half of them in five
  genes;
- **the locus prior's gDNA** on an unstranded, uncaptured library at 50 % gDNA: per-locus error against the oracle 39,987
  → 41,153 of 5 million (stranded, 26,764 → 26,503). An intron's gDNA is now read from its total count by one law;
- **repeatability between near-identical isoforms.** Adding 1 % DNA to a real K562 library moves its transcript table by
  15,941 fragments, against 6,514, and its gene table by 3,265, against 1,913. With capture
  not read it is 14,714 and 2,219: the converged EM's part.

**One very loud RNA no longer decides for a library.** The loudest gene counts for no more than all the others together in
the capture weight, and only fragments that fit one place count (`DESIGN.md` §7.2). Beside one RNA of 2 million fragments,
1.5 % of it on the wrong strand, a simulated uncaptured library of 1 million reads no capture. A captured one of that
size, with probes on whole exons, keeps its reading, where 0.8.3 lost it: the other genes' error falls from 33,980
fragments to 6,546.

**RNA on the strand opposite a gene hardly passes for capture any more.** The annotation knows no RNA there, so the solve
books it as gDNA, and in uncaptured K562 at 81 million pairs it made thousands of exons look captured. gDNA lies on both
strands and that RNA on one, so an exon now speaks for the library's capture by the odds, from its own strand, that gDNA
is what it shows (`DESIGN.md` §7.2). K562 reads a weight of 0.02. With such RNA laid in as K562 holds it and captured like
all else, the gene errors of the three panels that are not tiled evenly, at 1 and 5 % gDNA, sum to 698,443 fragments
(0.8.3: 1,225,111) and the transcript errors to 9,124,332 (0.8.3: 10,506,967). One case is worse than in 0.8.3: a captured
library with about 0.1 % gDNA that holds as much such RNA as K562. That RNA outweighs the gDNA on the captured exons, and
Rigel misjudges how strong capture is. In the simulated library transcript error is then 1,379,424 fragments of 10 million
(0.8.3, which reads no capture there: 795,847) and gene error 157,584 (211,239). At 0.3 % gDNA they are 1,689,464
(801,464) and 142,925 (213,717), and at 0.5 % 1,430,832 (800,154) and 108,401 (221,153).

**Real DNA added to real K562 RNA is booked more fully**: unstranded, 115,448 → 118,586 of 118,645 added DNA pairs and
112,632 → 116,276 of 119,127 added DNA pairs; stranded, 17,261 → 17,605 of 23,782 added DNA pairs and 210,790 → 211,104 of
238,028 added DNA pairs. With capture not read the stranded ones recover 17,592 and 211,133.

**A loud exon is judged with its neighbours.** The solve books next to no gDNA under much RNA whatever lies there, and the
capture reader took that count for evidence. Whether an exon is captured is now decided with its own edges and, across
each splice, the edge at the other end, at an agreement learned per library (`DESIGN.md` §7.2, statement 6; `EQUATIONS.md`
§11b). In 119 simulated stranded libraries whose panels tile 5 to 50 genes, gene error sums to 3,503,238 fragments (0.8.3:
5,187,267; capture not read: 7,861,469) and transcript error to 28,772,559 (34,875,895; 22,844,628), so on such panels
reading capture still helps the genes at the isoforms' expense.

**Low gDNA under capture improved most.** On the stranded captured ladder at the simulator's alignments, transcript error
goes 1,441,972 → 592,429 at 0.3 % gDNA, 965,097 → 559,554 at 0.5 % and 755,868 → 486,237 at 1 %, and gene error 125,955 →
71,814, 101,865 → 83,188 and 69,456 → 59,143. 0.8.3's transcripts were worse there than with capture not read. 0.9.0's are
better, at every gDNA level. Calibration's per-object error above chance, bar 1, goes 9.70 % → 8.98 % of the gDNA at 5 %,
still over its 5 % target (issue #91). The captured lengths the EM divides by are closer to the simulator's own yields
too: the spread of their log ratio within a gene goes 0.142 → 0.074 at 1 % gDNA, 0.071 → 0.052 at 5 % gDNA, 0.041 → 0.035
at 50 % gDNA, 0.036 → 0.034 at 98 % gDNA.

**Three probe designs beside the even tiling.** The ladder tiles every exon, which no real panel is held to, so the reader
is also judged on one probe on half of the genes, probes placed anywhere, and whole exons drawn at random, stranded, at 1,
5 and 50 % gDNA (`scripts/sim/design_scattered_probes.py`). Gene and transcript error, 0.8.3 → 0.9.0:

| Panel | 1 % gDNA | 5 % | 50 % |
|---|---|---|---|
| one probe a gene | 420,358 → 314,171; 2,569,252 → 2,217,760 | 302,569 → 126,525; 1,531,033 → 1,369,505 | 147,649 → 109,211; 711,202 → 657,963 |
| probes anywhere | 163,894 → 118,901; 2,184,099 → 1,935,969 | 121,902 → 104,324; 1,388,717 → 1,417,936 | 106,615 → 88,066; 757,512 → 721,486 |
| whole exons | 74,188 → 47,324; 1,352,663 → 1,174,378 | 52,171 → 31,817; 868,414 → 834,693 | 54,174 → 43,680; 503,546 → 436,926 |

Each beats reading no capture on both numbers in all nine libraries (`MANUAL.md`, Known limitations).

**Gene sharing was tried and refused.** A development build gave an exon with too little gDNA its gene's captured level. A
real panel may probe some of a gene's exons and not others (the owner, 2026-12-22; `DESIGN.md` §7.2). It read 94,223 gene
fragments on the STAR 5 % row, where the simulated panel tiles whole genes and so makes the assumption true. The reader
that replaced it shares nothing across a gene and reads 83,572 there.

**An unstranded captured library is not repaired** (issue #4). A development build learned a captured gDNA level from
exons that spliced nothing. It recovered most of the missing gDNA on the simulated panels, needed 12 hand-set numbers, and
is removed. A real library reads better without it: a captured VCaP mix with its strands scrambled, 20 million pairs of
which 4,797,100 are DNA, booked 2,055,488 fragments as gDNA with it, and books 2,258,599 now and 1,837,918 in 0.8.3. The
stranded run books 4,555,856. The deferred rows are not an accuracy claim.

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
comparisons on the same captured reads with the capture adjustment disabled as the control. The new reader lowers both
errors at every dose (`MANUAL.md`, Known limitations).

In the 50% DNA simulation with longer RNA fragments, supplying the true relative yields
within MTMR3, CACNA1I, IFNAR2 and IFNAR2-IL10RB reduced the sum of transcript errors for those
genes by 68,469 fragments. Their gene error increased by 1,427. Both VBEM runs at `66b4a7e6`
converged on all three affected loci within 10,000 iterations. The comparison fixes the
sum of the fitted lengths in each gene and keeps the remaining model inputs unchanged.
It tests sensitivity to relative lengths. A method for estimating them still needs
separate validation.

### Additional calibration experiments

1. **Tilt-atom RNA-presence prior.** Couple the no-RNA hypothesis with calibration's tilt atoms to tighten sparse-object
   calibration without altering deep slots.
2. **Local background for copy-number variation and aneuploidy (issue #132).** Separate regional copy-number segments
   (`0.5×–4×`) and focal amplifications from hybrid capture. The reader gives a whole reference sequence its own
   background, not a segment of one. On 40 simulated uncaptured genomes of 1,000 genes, a fifth of them at four to six
   copies, the capture weight reaches 0.20, and 0.84 where the RNA rises with the copies.
3. **RNA on the strand opposite a gene stays booked as gDNA.** It hardly passes for capture any more, but where the
   annotation admits one strand the solve has no other name for it. Letting the strands overrule the annotation in the
   solve too was tried. It moved a million fragments of K562 from gDNA to nascent RNA, and raised gene error where a loud
   RNA has no model (`DESIGN.md` §5.3).
4. **Probes that hold a fragment only by a long overlap (issue #27).** The EM's table of gDNA lengths allows for capture
   in proportion to length and no more (`DESIGN.md` §8.3). Where probes need 100 bases of overlap, at 95 % gDNA 1.0 and
   1.2 % of it was called RNA, and at 5 and 50 % gDNA 7,188 to 43,462 fragments too many were called nascent RNA.
5. **One strand rate for every place.** The solve reads every place at the library's one rate, by ruling, and the
   junctions show that real places scatter about it. A loud exon whose own rate lies near one half is then booked as gDNA
   nearly whole, mostly in weakly stranded libraries. The capture reading no longer takes such gDNA for known
   (`EQUATIONS.md` §6b), but it stays booked. `DESIGN.md` §5.3 gives the price where strands are kept well, and
   `MANUAL.md` (Known limitations) where they are not. Taking the junctions' scatter into the solve's own strand term
   needs the owner's word.

### Remaining validation and open questions

- **Calibration 5 % gDNA target under capture (issue #91):** stranded capture-ON Bar 1 remains above 5 %.
- **Unstranded capture (issue #4):** unsupported stratum; emits a runtime warning when capture is detected.
- **Capture-reader cleanups (issue #133):** items 1–2 went in 0.8.3, and the code the other items name is gone with the
  law it belonged to. The strand-only first-solve audit stays open.
- The tilt-window search now starts from local curvature and slope (issue #134). Check the
  result against direct integration and measure wall time across depths and thread budgets.
- **Retrocopies and template switching (issue #140):** split from issue #117 at the 0.8.3 release, which ships the
  short-anchor microhomology rule and its twin rule.
- **Microhomology calibration boundary channel (issue #120):** splitting the microhomology channel in calibration would
  recover #117's 0.36–0.47 point 5 % gDNA calibration cost; requires a scan payload change (owner's call).
- **Ribosomal RNA gene models (issue #122), to settle for 0.9.0.** GENCODE has no gene for the 45S repeats, and without
  one 17 of the 81 million read pairs of K562 total RNA are booked as nascent RNA or gDNA (`MANUAL.md`, Known
  limitations). Put to the owner on 2026-12-24: one source, `scripts/build_rrna_gtf.py` on GenBank KY962518.1, which gives
  32 models of eight copies on GRCh38, both strands; the human reference that Rigel documents carries them; `rigel index`
  adds no gene by itself; reads are not filtered before Rigel. Open too: whether to add a model of the mitochondrial
  light strand, which takes 0.12 of the 1.14 million fragments still booked as gDNA.
- The development solver refines narrow conditional posteriors (issue #129). The no-RNA odds and
  incoming messages still depend on the original grid. Check accuracy where they drive the answer.
- On sparse capture panels measure within-gene error and confirm target coverage with a probe
  manifest before changing the local capture estimates (issue #83).
- **Short exon regions under sparse capture (issue #119):** a short exon with no gDNA of its own is now read with the gDNA
  its fragments can reach (`DESIGN.md` §7.2). Check the junction beside it: `junction_capture_cap` is still fitted apart.
- **Second-pass multimapper deposits per object (issue #1):** recording deposits per object would remove residual
  uncaptured STAR multimapper inflation without relying on the RNA-share weight.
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
   bit-identical except which fragments the sampled repair moves. The giant locus is not the rDNA's and 7SL's doing: it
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
