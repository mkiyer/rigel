# Changelog

All notable changes to Rigel will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

**Build every index anew.** The index format goes from 15 to 16, and `rigel quant` refuses any other. Build it in a fresh
directory with `rigel index`. All that this version adds to the index is in this one format.

### Added

- **`rigel index --ref-groups`** (issue #170), for an index of several genomes, such as a xenograft's or a host's and its
  virus's. A table names each reference's group, and each group's gDNA background, capture and junction cap are read on
  its own references. A genome that the library does not hold then changes no count of another, to the last bit. Where
  genes of both share sequence the counts agree to one part in a million. The tables gain `group`, `group_tpm` and
  `group_tpm_cond`, and `summary.json` gains `calibration.by_group`. `rigel index` refuses a group without any sequence
  between its genes. At run time a group with too little of it takes its background from the others, with a warning.
- **How often an aligner places a fragment** (issue #150). From an `alignable` store the index takes, for each region and
  each boundary, the share of read pairs that are placed back, at every read length of the store. The store served only as
  a mask before, at its longest read length. No count reads the shares yet.
- **The index holds more of the sequence**: a SHA-256 of each transcript's spliced sequence in `transcripts.feather`
  (issue #173), and the 32 bases on each side of both ends of every junction in `sj.feather` (issue #176). No count reads
  them yet, except that which bases an intron shares with the exon across is now taken from the second.

- **`count_own`, `shares_with` and `shares_count`** in the gene table, and `count_own` in the transcript table (issues #173
  and #156): how much of a count no other annotated gene, or transcript, could hold, and which gene could hold most of the
  rest. A competitor that the EM gave nothing counts as one. No other column moves.
- **`tpm_cond`** in the transcript and gene tables (issue #182): TPM by the length that a transcript has given that a
  fragment fits into it, as Salmon and kallisto reckon it, without a floor. A few fragments on a short RNA then move the
  TPM of every other gene much less. `tpm` and every count are unchanged. Neither is right for every short RNA:
  `docs/MANUAL.md` states where each is off (*Every library*). The report shows both.
- **`gdna_reference_scales` in `summary.json`**: how far gDNA's density differs between the references, as the EM read
  it. The log names the range and the reference with the highest.
- **Two warnings about the alignments** (issue #185). `rigel quant` warns where the read pairs pile up at one number of
  reported alignments and next to none have more, as they do at the limit of HISAT2's `-k` or minimap2's `-N`. The number
  is read from the library. And where `--sj-strand-tag` names a tag, it warns of the spliced records that lack it, whose
  strand only `auto` reads from the annotation.
- **Tested commands for HISAT2 and minimap2** in `docs/MANUAL.md` (*Supported aligners*), with what each does on real
  libraries of archived tissue beside STAR (issue #185). minimap2 needs the annotation in `-j`, not in `--junc-bed`, and
  `--sj-strand-tag auto`.
- **Physical modes of capture in the simulator** (`CaptureConfig`), each off by default and then without any effect on a
  draw: a pull with a threshold and a saturation or by the probed share of a fragment (`pull_mode`), probes that reach out
  of the exons (`probe_overhang_bp`), that lie inside long exons or on a part of them (`probe_layout`), and that bind
  more or less strongly each (`strength_distribution`). `design_exon_probes` and `write_bed12_probes` lay such panels.
- **`unobservable`**, a reason for which a read pair is withheld (`read_pairs.withheld` and `fragment_stats.hits_rejected`
  in `summary.json`, `ZC` in the annotated BAM): every molecule that it can be covers a base of the unobservable genome,
  a gap of 100 N or more.

### Changed

- **Only a gap of the assembly is masked.** With an `alignable` store the index also masked every base that no pair was
  placed back at, so a transcript over one lost every start whose fragment touched it. Such a base is now a share of 0
  among its neighbours', which no count reads, so an index built with a store gives the same tables as one without.
  `summary.json` has schema 14: `observable_genome` loses `read_length`, and its `store` names the references that the
  store lacks as `references_not_measured`.
- **gDNA's density may differ between references** (issue #78). Multimappers join `chrM`, whose gDNA is hundreds of times
  as dense, and the chromosomes that hold copies of its genes into one locus, to which the EM gave one gDNA rate, so that
  gDNA of `chrM` was counted as RNA of its genes. Each reference now has a scale, learned from the library without a
  threshold.
  With 3.4 million pairs of DNA added to 2.3 million of an archived breast tumour that was not captured (real), the count
  of `chrM`'s genes rises by 5.0 %, where it rose by 91.3 %, and the genes are off by 24,635 fragments (29,682). In two
  captured archived tumours with 60 % added DNA (real) they are off by 36,306 (37,002) and 100,341 (101,196). Six simulated
  libraries change little either way. The worst change is at 50 % gDNA, not captured: 105,650 fragments of transcript
  error (105,206).
- **What a length leaves out is no longer counted** (issues #177 and #189). A pair across a gap inside an exon was counted,
  although the transcript's length left its place out. It is now withheld, unless an annotated intron skips the gap. A
  transcript that no fragment of the library can come from has an `em_effective_length` of 0, no longer 1, and a count of
  0. In the human genome that is some thirty transcripts of under 24 bases.
- **A gDNA fragment belongs to one locus.** The genes between its two mates, and those that it covers but that cannot hold
  it, join its locus, as calibration counts it on all of them. So a few loci are larger.
- **Few fragments between the genes no longer decide whether a library was captured** (issue #171). The chance that the
  exons hold captured gDNA was read at the likeliest rate of the gDNA background, as if that were known. It is now the
  mean over what the fragments between the genes leave unknown of the rate. In a simulated library with room for a fragment
  in only one place between its genes, the first one there moves 792 fragments of annotated RNA (1,795). Two whole-genome
  libraries of captured archived tissue (real) keep every table to the bit, and one that was not captured moves 17
  fragments among 7 genes. The step reads fifteen rates for one and takes half a minute more at most on four threads.
- **gDNA's rate between the genes no longer doubles** where a library first holds half a fragment there (issue #148).

## [0.9.0] - 2026-12-31

**Build every index anew, and add the genes of ribosomal RNA to the annotation first** (*To upgrade*, below). Captured
libraries, above all of archived tissue, and uncaptured ones of yeast and bacteria come out nearer to the truth than
with 0.8.3. The kinds that come out worse stand under *What got worse*. `docs/MANUAL.md` has the tables (*Accuracy
against 0.8.3*) and states what is left (*Known limitations*). Nearly every read fits each of several *near-identical
genes*, so how the reads are shared among them is no error of the tool. The errors of the genes are given twice: with
each gene by itself, and with near-identical genes as one.

| | 0.8.3 | 0.9.0 |
|---|---:|---:|
| 46 captured libraries (real): 39 public ones, 27 of them of archived tissue and one at two depths, and six mixtures of two of them with genomic DNA: capture recognised in | 9 | 42 |
| of 1,983,242 fragments of gDNA on their exons, as their strands show it, counted as RNA | 452,490 | 120,357 |
| of the genomic DNA in the six mixtures, known read by read, counted as RNA | 927,479 of 4.66 million pairs (0.8.3 gave 231,043 more multimapping pairs to gDNA without marking `ZH=1`) | 394,664 of 4.89 million pairs |
| of the 7.18 million other pairs of the six, counted as gDNA, their own gDNA included | 505,838 | 802,163 |
| two mixtures of captured RNA with as much captured DNA, with strands (real, SEQC2): genes off by, in fragments, on average, against 0.8.3's reading of the RNA alone | 334,555 | 188,238 |
| with near-identical genes as one | 201,749 | 181,850 |
| three public *E. coli* libraries, 6 million read pairs in all (real): counted as RNA of the genes | 669,790 | 2,972,631 |
| four libraries of 10 million fragments, with strands, captured (simulated, STAR): genes off by | 443,410 | 397,811 |
| with near-identical genes as one | 381,387 | 347,788 |
| their transcripts off by | 1,766,784 | 1,556,080 |
| four with strands, not captured: genes off by | 73,531 | 76,330 |
| with near-identical genes as one | 50,177 | 51,628 |
| their transcripts off by | 502,415 | 430,743 |
| four without strands, not captured: genes off by | 96,728 | 98,550 |
| with near-identical genes as one | 69,596 | 62,030 |
| their transcripts off by | 533,059 | 483,239 |

*Note:* The broad simulated comparison tables here and in `docs/ROADMAP.md` / `docs/MANUAL.md` were measured on
`a7eb0bd6` (where the worst zero-gDNA stranded control was `6,362`, moving to `6,336` on `ac504f86` after the
Chebyshev strand integral; issue #160); all subsequent pre-release commits froze counts.

### To upgrade

- **Index format 15.** Build every index anew with `rigel index`, in a fresh directory. An index of another format is
  refused.
- **`rigel index` refuses an annotation that lacks a gene for 18S, 5.8S or 28S** at a copy of the ribosomal repeat in
  the genome. Run `rigel rrna` on it first, or give `--allow-missing-rrna`.
- **`--intron-overhang-tolerance` is gone.** The bases of a read decide now (*What counts as spliced*, below). A command
  that gives the option fails, and so does a `config.yaml` that holds its key, as every one that 0.8 wrote does: delete
  the line `intron_overhang_tolerance`.
- **`summary.json` has schema 13.** New are `calibration.capture_response`, `unstranded_capture_warning`, `unannotated`,
  `iteration_limit_loci`, `read_pairs.excluded_duplicates`, `strand_model.strand_scatter`, `length_tables.explained`,
  the count `oversized` in `fragment_stats.hits_rejected` and `read_pairs.unpaired_by_reason`, and the option
  `rna_only_manifest`. `calibration.gdna_capture_weight` is now how far gDNA's correction for capture is applied. In a
  library that was not captured it is close to 0 and seldom exactly 0. Gone are `strand_model.junction_classes`,
  `length_tables.bound`, `length_tables.rna_captured_fraction` and the option `intron_overhang_tolerance`.
- **Stricter external overwrite guards (#186).** `rigel export RUN -o OTHER_DIR` now refuses existing non-empty TSV or
  Parquet targets in `OTHER_DIR` before writing any table (in-place reruns and empty placeholders still work).
  `--annotated-bam` refuses any existing non-empty file not verified as an unmodified annotated BAM written by the same
  run directory (including legacy pre-0.9.0 annotated BAMs, another sample's annotated BAM, or a downstream-edited BAM
  retaining Rigel's `@PG` header).
- **Outputs of 0.8.3 stay with 0.8.3.** A run into a directory that it wrote is refused until its `config.yaml` is moved
  aside, and `rigel report` reads only the runs of its own version. Do not compare samples that different versions
  counted: estimates move, those of near-identical isoforms most.

### Added

- **`rigel rrna` adds the genes of ribosomal RNA to an annotation** (#122). Most annotations, GENCODE among them, lack
  the genes of the 45S repeat, whose RNA is most of a cell's. It was counted as gDNA and as nascent RNA of other genes,
  the largest error in a library of total RNA. The command finds the copies in the genome of an animal, a plant or a
  fungus and writes the annotation with the genes that it lacks. Where one exon runs from 18S to 28S, as the precursor's
  does, neither has a count of its own, and Rigel warns. It does not notice where 5.8S alone has none, nor one gene that
  has the three RNAs as its exons. The command replaces `scripts/build_rrna_gtf.py`.
- **A run names the regions that look like a missing gene** (#12): those without an annotated gene that hold the most
  fragments beyond the gDNA background, in the log, in `summary.json` (`unannotated`) and in `calibration_track.feather`
  (`unannotated_excess`). It warns where together they hold more than any annotated gene, but not in a library without
  strands that looks captured, where probes may have pulled down gDNA there.
- `rigel quant --sequence-reference FASTA` names the transcripts whose spliced sequences are the same, and shows how far
  the counts of genes could move among such copies (#87).
- Experimental: `rigel quant --rna-only-manifest FILE` declares external RNA controls that hold no DNA, and the EM
  assigns no gDNA to them.
- `locus_stats.feather` has the columns `squarem_rejected_count` and `squarem_incoming_residual`.
- **`rigel index` warns on genes whose introns favour opposite-strand splice motifs** (#174). During the existing
  single FASTA pass over unique splice junctions, `rigel index` checks canonical dinucleotides (`GT..AG`/`GC..AG` on `+`
  vs `CT..AC`/`CT..GC` on `-`) per gene, warns when opposite-strand motifs strictly outnumber annotated-strand motifs,
  and lists flagged genes under `wrong_strand_genes` in `manifest.json` without altering or dropping any transcript
  (index format stays 15).
- **`rigel report` capture-label and effective-length TPM clarity (#157, #183, #182):** the Capture headline tile now
  uses three honest labels (`Seen on the exons`, `Seen in the RNA alone`, or `Not seen`, each at Bayes even odds `0.5`)
  with `exons_raised` (chance exons are raised) beside the applied gDNA correction power (`chance`) in the tile note and
  Section 06 KPIs; Section 05 (`Quantification`) surfaces `TPM on transcripts with an effective length ≤ 10` (and its
  fragment share); the gene table shows the effective length that each TPM is divided by; the charts draw under a strict
  Content-Security-Policy; and `em_effective_length` is documented as an internal EM diagnostic (pointing abundance
  comparisons to `count` or straight `tpm`).
- For work on Rigel itself: `compare_counts.py`, `compare_repeats.py`, `paired_bounds.py` and `source_mass.py` under
  `scripts/design/`, `scripts/sim/shuffle_pairs.py`, and tools under `scripts/profiling/` that record the CPUs, the time
  and the memory of a command (`scripts/README.md`).

### Changed: captured libraries

- **Capture is read place by place** (#83, #118, #119). A probe acts on the fragments that reach it, and Rigel does not
  know where the probes are. So each exon, each intron and each boundary between two of them is read from the gDNA that
  lies there and within a fragment's reach. Much RNA masks an exon's gDNA, so whether the exon is captured is inferred
  together with its ends and, across every splice that RNA is seen to cross, with the end at the other side. The level
  of capture and how it varies are estimated from the library. This takes the place of the two regimes of 0.8.3.
- **How far capture is corrected for goes by degrees and is no decision** (#1, #46, #121). The exons of a library show
  capture where more fragments cross both ends of an exon than the gDNA background, the introns of its gene and its own
  splices explain, while the introns are as empty as elsewhere and long enough to show it. A gene is one piece of
  evidence, however many exons it has, and what all genes show is added up. So an exome of archived tissue with a
  fragment or two on each exon is recognised, and where strands are kept a few genes can be enough. And the gDNA found
  no longer hangs on a few reads: in 27 captured libraries of archived tissue (real) leaving out a random tenth of the
  read pairs moves it by 23,341 fragments at most, where it was up to 337,928. The library's own RNA shows capture where
  it follows the readings from one splice junction to the next. How far the lengths of the transcripts are corrected
  follows from the same comparison. `capture_response` in `summary.json` holds each part.
- **The many copies of the mitochondrial genome, or of a virus, are no longer taken for capture.** Each reference
  sequence is read against the space between its own genes. RNA on the strand opposite a gene is seldom taken for
  capture any more either. It is counted as gDNA, as before. And one amplified gene no longer masks the capture of a
  library.
- **A captured library without strands stays unsupported** (#4). More of its gDNA is found, but the split between gDNA
  and RNA can still be far off. The warning in the log now stands in `summary.json` too (`unstranded_capture_warning`).

### Changed: gDNA and RNA

- **What counts as spliced** is decided by the bases (#117). Where too few bases are left to splice, an aligner runs a
  read on into the intron. Those are the next exon's bases as far as that exon begins with the same ones. Any other base
  is the intron's, and one is enough to rule the splice out, whatever mismatches the read has, for their number (`NM`)
  does not show where they are. In the same way two mates of which one holds bases that the other skips are no molecule.
  0.8.3 counted such pairs as spliced RNA and learned the strands from them. The price is RNA that no longer counts as
  spliced: 0.03 to 0.10 % of the spliced pairs in five human libraries and 0.2 to 1.4 % in seven of archived benign
  breast tissue (real), more at some genes than at others.
- **A gap of one to three bases between two annotated exons is no intron.** Annotations write a frameshift so, as in
  OAZ1, or a base that the genome has and the RNA lacks. `rigel index` makes such exons one, and a skip that short in an
  alignment is a deletion.
- **Strands count for what they are worth** (#22). Whether a library keeps its strands shows in how many junctions
  agree, not in how many reads lie at them, and how far the junctions lie apart is the error with which every place is
  read. In 0.8.3 a few spliced reads that agreed made a library perfectly stranded, one more could change how all of it
  was read, and a slight excess of one strand turned RNA to gDNA. The price is that few junctions show little: three
  that agree no longer make a library stranded. In a small library one read pair can still move much (*Known
  limitations* in the manual). `strand_specificity` is 0.5 where no spliced pair shows the strands, and comes nearer to
  what they show with every junction that agrees. With `--sj-strand-tag auto`, the default, a spliced pair without a tag
  now shows the strands too, where all transcripts that hold its junctions agree (#80).
- **Libraries without usable strands keep more of their RNA**, above all those of compact genomes. 0.8.3 read most
  uncaptured yeast libraries as captured. Now gDNA beyond the background is allowed for on exons as far as they show
  capture.
- **Exons have a gDNA density law of their own**, since probes are laid on exons, and an exon with fewer splices at its
  junctions than its unspliced fragments predict holds less RNA. Both help most in libraries without strands that are
  nearly all gDNA, and in captured DNA without any RNA. An intron's gDNA is read from its total count.
- **The gDNA background is a mean over the likely explanations** of what lies between the genes: how much gDNA, how
  uneven, and in how many regions RNA that the annotation lacks. In 0.8.3 such RNA could set the background of a library
  with little gDNA: by it 162,619 fragments of gDNA should lie between the genes in K562 total RNA with 81 million pairs
  (real), and by the new one 19,389.
- **gDNA's fragment lengths are read on the strand that holds fewer fragments**, between the genes. gDNA lies on both
  strands alike and the RNA of a gene on one, so little RNA is measured with it. In 0.8.3 uneven gDNA passed for RNA
  there, and short gDNA fragments of captured libraries were then counted as RNA. Without strands that RNA stays in the
  measurement. No region sets the lengths by itself. They differ from RNA's by degrees, as far as neither chance nor
  capture explains the difference.
- **An exon's own reads are weighed against what the places beside it show** (#91). In 0.8.3 one stray read could set
  aside what the neighbours showed. Now only strong evidence does. And how densely gDNA or RNA lies at one place is only
  a lower limit for the next, because a probe can raise the one above the other.
- **Where genes of both strands overlap** a few reads on one strand no longer rule out that an exon holds RNA of the
  other alone, and a spliced pair is proof of RNA on the exons of its own strand only. Each had turned gDNA to RNA
  there.

### Changed: the EM, time and memory

- **The EM converges** at most of the loci where 0.8.3 stopped at its budget (#34). In K562 total RNA with 81 million
  read pairs (real) 154 of 11,654 loci still stop there, the largest among them. A step that lowers the EM's own
  objective is shortened, and a transcript that falls to zero no longer shortens the step of its whole locus. Isoforms
  gain by it in uncaptured libraries that STAR aligned, and lose on the project's test chromosome, 273 genes of
  difficult structures (both simulated).
- **Near-identical genes.** Nearly every read fits each of them, as with *SMN1* and *SMN2*, so only their sum is
  reliable. One read pair left out of a K562 library of 2.3 or 2.5 million without strands (real) moves 1,747 to 16,262
  fragments between single genes (46 to 7,381 in 0.8.3), and 140 to 285 if near-identical genes count as one (11 to 47).
- **Faster, and in less memory.** At 8 threads K562 total RNA with 81 million read pairs takes 18.5 minutes and 19.4
  GiB, where 0.8.3 takes 35.8 minutes and 30.1 GiB, both without the ribosomal genes. With them it takes 20.9 minutes
  and 23.8 GiB. Two million pairs over a whole genome take 132 seconds (199).

### What got worse

More numbers are in `docs/MANUAL.md`.

- Captured archived tissue with much gDNA (real, three RNA libraries at four DNA levels): more RNA is counted as gDNA.
  By fractional-mode likeliest-label scoring, 53,641 of 283,763 unspliced RNA pairs of a breast biopsy with 60 % gDNA
  are counted as gDNA (15,945 in 0.8.3), while both errors together fall from 260,336 to 85,751 pairs. Scored in the
  default sampled mode (`--assignment-mode sample`, where per-read labels add up to reported counts; `--seed 42`), both
  versions show larger per-read exchange on ambiguous fragments: at 60 % gDNA, 0.9.0 counts 45,983 DNA pairs as RNA
  (4.3 %) and 69,355 RNA pairs as gDNA (24.4 %; 115,338 combined, genes off by 37,002 fragments) against 0.8.3's 263,372
  (24.7 %) and 17,932 (6.3 %; 281,304 combined, genes off by 143,943 fragments), and at 30 % gDNA, 41,048 (13.5 %) and
  37,015 (13.0 %; 78,063 combined, genes off by 27,810 fragments) against 0.8.3's 90,247 (29.7 %) and 21,370 (7.5 %;
  111,617 combined, genes off by 51,807 fragments). With 10 % gDNA added the genes of a lymphoma are off by 55,640 to 93,391 of 1.47 million fragments,
  where it was 35,529. In the other eight of nine mixtures of archived tissue they are nearer to the truth than before.
- Uncaptured RNA (real): more of its short unspliced fragments are counted as gDNA. The genes hardly change: in seven
  mixtures of K562's RNA with its gDNA they are a little further off or a little nearer, by which version reads the RNA
  alone.
- What one read pair can move between the genes of K562's RNA (real, *Near-identical genes* above).
- Libraries with strands and no gDNA (simulated, 10 million fragments; issue #160): 1,379 to 6,362 fragments of RNA are
  counted as gDNA on `a7eb0bd6` (6,336 on `ac504f86` after the Chebyshev strand integral), where it was 181 to 3,689. In
  captured libraries with strands more nascent RNA is counted as gDNA. At 5 and 50 %
  gDNA and with probes on every exon the gDNA is up to 32,798 fragments too large, where it was up to 23,901. Over the
  452 small libraries of 0.1 to 5 % gDNA in which it was recorded for both versions, most with a panel of 50 genes or
  fewer, it is off by 4.14 million fragments, where it was 1.54 million.
- Genes of uncaptured libraries with strands, by a little (simulated, the table above), and isoforms of those without
  strands on the simulator's own alignments.
- Captured libraries (simulated): some panels of few genes, because their capture is missed or read in part; panels
  whose probes reach no end of an exon, because it is missed; isoforms where each gene has one probe or the probes lie
  across the splice junctions; and genes where strands are kept and 98 or 99 % is gDNA. Panels of 20 genes cut from real
  tissue are further off too, with 50 and 150 genes they are nearer to the truth.
- The project's test chromosome (simulated): isoforms, and genes where it was captured, but for shallow libraries with
  strands. And isoforms that differ by little more than their ends (simulated).
- Some libraries of captured DNA with a handful of RNA fragments (simulated): 0.8.3 trusted the strands that a few
  spliced reads seemed to show, which happened to help. Over all such libraries less DNA is counted as RNA than before.
  Of captured gDNA alone on a small genome part is counted as nascent RNA, where 0.8.3 counted none.
- Captured RNA with next to no gDNA, with strands (real): what is counted as gDNA depends more on the annotation, 35,678
  of 4.0 million fragments with GENCODE 50 and 81,148 with GENCODE 44, where it was 26,291 and 34,704, and on single
  read pairs. In three libraries of archived tissue the genes depend less on it than before.
- Genes on an amplified segment of a captured library with strands that is 95 % gDNA or more (real).
- Captured libraries without strands and with 5 or 10 % gDNA (real, unsupported): Rigel finds more of the gDNA, but
  counts more RNA as gDNA too, and in all more fragments wrongly.
- Captured libraries of a genome without introns, and without strands also of one with few, such as yeast (simulated):
  nothing shows the capture there. With strands the genes of yeast are a little further off too.
- Genes on a reference of a few genes (simulated): gDNA's own lengths are used in part or not at all, and capture is
  seldom seen. Where no read aligns between the genes and nothing shows the strands, half to two thirds of the gDNA is
  counted as RNA.
- Libraries without strands on a reference that holds a second genome, which the sample does not (simulated): part of
  their gDNA is counted as nascent RNA.

### Fixed

*Counts and lengths*

- **A few unknown bases no longer take a transcript's length.** Without an alignable store every place whose fragment
  lies over an `N` was left out of the lengths, though aligners place such fragments and Rigel counts them. A short
  transcript could lose all of its length to one `N`, and its TPM then took from every other. In K562 total RNA (real)
  the TPM of *MT-RNR2* was 9.6 % too high. Now only a gap of the assembly is left out, 100 `N` or more in a row.
- **A read pair that is flagged as a duplicate is left out whole**, at every place it aligns to, as one that failed
  quality control is. `samtools markdup` flags the primary alignment of each mate alone, and 0.8.3 counted such a pair
  at its other places. `summary.json` counts the pairs that are left out (`read_pairs.excluded_duplicates`).
- A reference with fewer than five regions has a gDNA density law too. On a plasmid or a virus, RNA whose strand nothing
  shows could be lost.
- The library's mismatch rate counts one mismatch and one match beside those observed, so the first mismatch that a
  library shows does not decide which fragments count.
- A pair spliced within a junction's microhomology whose other mate lies beyond the gene's end can be counted as one
  contiguous molecule (#142).
- An alignment beyond the short-read limits is counted as `oversized`, and the other alignments of its pair are kept
  (#148). Repeated records of one alignment contribute all of their splice-strand tags, and tags that disagree reject
  it.
- **In deep libraries the answer for a gene could fall between two steps of the calculation** (#129). The 20 genes of a
  simulated library without strands were off by 51,899 fragments, and by 1,247 with this repair. In the same way the
  integral over a place's two strands is held where it is steep (#134, #138: `gk7_integrate` exits early rather than
  chopping tails once unsplittable width-floor panels already exceed tolerance), the capture place-law optimizer
  `_climb` uses tightened tolerance `1e-12` with lazy rescaling on sparse low-loss libraries, and coverage scoring of a
  long fragment integrates only the starts that it can have (#80).

*Files*

- **Same-run ownership for `--annotated-bam`, lasting `config_sha256`, strict external `export`/`sim`/`rrna`/`index`
  file guards (#186, #148).** A run directory keeps a lasting ownership record in `.rigel-annotated-bams.json`, bound to
  the inode of `.rigel.lock` and holding both the annotated BAMs that its runs wrote (`path`, `output_dir`, `size > 0`,
  `sha256`) and the `config_sha256` of its last generated `config.yaml`. Binding to `.rigel.lock`'s inode preserves
  ownership across `mv` renames while refusing `cp -r` copies from replacing the original run's external BAM or copied
  config. Keeping `config_sha256` in the lasting record allows workflows (such as Snakemake) that remove `summary.json`
  without removing `config.yaml` to rerun cleanly while still refusing modified configs. Within one `rigel quant`
  process, reusing the verified stat key hashes an unmodified owned BAM once rather than three times; corrupt or
  symlinked ownership journals fail eagerly at preflight before index load. The record outlives the summary, so a rerun
  goes through after a run without the BAM, after a workflow removed the declared outputs, and after a kill at any
  point. Concurrent independent runs choosing the same external target are guarded by nonblocking `flock` on empty
  placeholders and atomic `os.link` on absent targets. The annotated BAM has an `@PG` line for Rigel, unless HTSlib
  cannot parse the header of the input, which is then written as it was read. `rigel export -o OTHER_DIR` preflights
  every target table before writing and refuses symlinks and existing non-empty TSV/Parquet files, also one that appears
  during the export; `export` and `report` rebase recorded input paths (including 0-byte inputs) when a run tree moves;
  `rigel sim` rejects path separators or dot-segments in `name`/`ref_name` and refuses overwriting existing non-empty
  artifacts, symlinks, or `<output_dir>/index` files before creating anything; `rigel rrna -o` refuses overwriting
  existing non-empty files or foreign Rigel run/index products; and `rigel index -o` refuses building into an existing
  `rigel quant` directory (`summary.json`) or over an unrelated non-Rigel `manifest.json`.
- **Native C++ and Python P1 edge-case, numerical, and ABI guards (#80, #148).** `Accumulator::sj_edge_id` rejects
  `STRAND_AMBIGUOUS` to match `resolve_annotated_sj`; `capture_places`, `psi_kernel`, `solve_kernel`, `transfer_kernel`,
  `scoring`, `em_prior`, `em_solver`, and `calibration.fl` guard extreme overflows, `0/0` NaNs, disjoint support,
  negative counts, invalid grid/depth parameters, `-inf` mismatch/strand gates on deterministic spliced units, and
  0-locus/0-transcript empty array returns without altering finite normal runs.

- **A report replaces only a report or an empty file, and `rigel quant`, `rigel export` and `rigel report` no input that
  the run's record names, nor the `.fai` or `.gzi` of such a genome.** A report could be written over the genome or the
  annotation that its index was built from. Names in a run's directory are compared without regard to capital letters,
  which some disks do not distinguish.
- **`rigel quant` does not start where a file has the name of one of its products and the lock file is missing that
  every run leaves.** It removed somebody's own `report.html` or `quant.tsv` without a word, as it still does in the
  folder of a run. `rigel report` and `rigel export` no longer make that file.
- **`rigel index` refuses a genome whose `.fai` or `.gzi` does not fit it**, as after a change of the file. Sequence was
  then looked up at wrong places without a warning.
- **`ZH` in the annotated BAM marks one placement of a read pair**, the likeliest, on one record of each mate. It stood
  on every alignment that the assigned transcript could explain, and on none of a multimapper given to gDNA. The tags of
  an earlier run are removed from every record, and filtered records keep their order.
- `quant`, `report` and `export` refuse at once a directory that another process holds, so that no second writer waits
  and replaces what the first wrote (#141). Index builders and readers share a lock too. A path that cannot be written
  is refused before the work begins (#144, #145), and a repeated run recovers interrupted writes.
- `rigel index` accepts blanks after the ninth GTF field. With `warn-skip` it drops a gene whose transcripts lie on both
  strands of one reference, and keeps an exon whose optional attributes are damaged (#144).
- A run that places no read pair says so in a warning with the scan's counts, and `rigel report` no longer prints lines
  marked as errors for a report that is complete.

*The same input, the same counts*

- Parallel scans give the serial scan's sums, and neither the order of the read pairs nor the number of threads changes
  a table (#34). On one platform the compiler that built Rigel does not either. Another kind of processor can still
  round the last bit differently.
- The EM solves a locus in an order that does not depend on the input's, and long sums are compensated, so that rounding
  does not add up over millions of fragments. A component that has fallen to zero is not revived by an extrapolation
  (#147).
- A repetitive read pair takes memory for its locations and not for their combinations: 1.5 MiB at 4,096 locations a
  mate, for 1.1 GiB.
- Threads follow Linux CPU affinity, and settings out of range fail before the scan (#148).

*For work on Rigel itself*

- Scan and oracle caches check the BAM, the index, the genome and the installed native code, and lock against rebuilds
  (#81). Rebuild those of 0.8.3. Dense calibration diagnostics fail before they fill the memory (#37). The scripts read
  the gene and transcript names `NA` and `007` as names.
- The wheel is tested on Python 3.12 and 3.13, conda builds are isolated, and `conda_publish.sh` keeps a package whose
  upload fails.

## [0.8.3] - 2026-12-15

### A read spliced within a junction's microhomology is read as the genome proves it (#117)

An aligner can splice a read at an annotated junction although the read's bases past the junction lie within the
junction's microhomology: the bases the exon shares with the intron's far end. Such a read is, base for base, also the
read run on into the intron, so its splice proves nothing, and a gDNA read spliced there was certified RNA. Rigel now
reads what the genome proves.

- **The index holds each junction's microhomology.** `sj.feather` holds, on each side, the run of bases the exon shares
  with the intron's far end, and which of the first 32 intron bases the exon across shares. The index format is 14:
  rebuild every index.
- **A spliced alignment that proves no splice is read unspliced.** Where every block past a junction lies within its
  microhomology, the alignment is read as its contiguous reading. A read that proves its splice keeps out a second
  reading of it stopped short of the junction only when no transcript would lose the read: every transcript the pair
  rule pairs with the second reading also pairs the splice, on the strand the splice's records name.
- **A read's run into an intron is priced against the transcript that splices the intron out,** as far as the exon
  across reaches. A base the exon shares is free, and a base it does not costs one mismatch at the library's own rate,
  read from `NM`. Past the exon across, the bases stay overhang. A library without `NM` has no rate, so a base the
  exon does not share is priced as overhang (`--overhang-alpha`), and a record without `NM` is left out of the rate.
- **Measured on the 16-condition ladder against main,** every row but the one without gDNA, in fragments: the pools'
  summed absolute error, then gene and transcript absolute error.

  | stratum | STAR's alignments | the simulator's alignments |
  |---|---|---|
  | unstranded, no capture | −10,586 / −5,062 / −26,706 | +5,485 / +94 / −410 |
  | stranded, no capture | −13,923 / −7,285 / −29,525 | +899 / +626 / +1,280 |
  | stranded, captured | +36,971 / +7,021 / −17,655 | +3,882 / +626 / +3,990 |

- **Its costs, stated in `docs/MANUAL.md`:**
  - calibration at 5 % gDNA: bar 1 rises 0.36–0.47 points on the simulator's alignments and 0.06–0.40 on STAR's
    (#120);
  - STAR's stranded captured libraries book more nascent RNA as annotated, while their transcripts improve (#89);
  - on the VCaP mix (STAR, whole genome), 7,678 more of its 4.9 million DNA read pairs are called RNA (0.16 %), and
    the gDNA estimate falls 13,310 fragments (0.27 % of the DNA) (#7).
- **Also measured:**
  - on the 1 % gDNA stranded captured simulation, transcript error rises 38,929: three genes' isoform split adds
    50,516, and the rest falls;
  - a 20-minute VCaP run at 8 threads takes about 15–22 s longer, most of it in the capture fit.
- **Retrocopies and template switching,** #117's other two mechanisms, are not addressed.

### Two-component negative-binomial capture reader (#118, #121, #123–#128, #130, #133, #136, #139)

The capture reader is replaced by a two-component negative-binomial model trained directly on calibration's raw booked
gDNA counts (`k`), replacing both 0.8.2's whole-library reader (#92) and `main`'s interim 64-level shifting-grid
prototype (`r2`). The junction rule, the junction cap fit, and the length tables are unchanged.

- **Model and fit.** Genic regions and boundaries with finite variance and `k ≤ obs` are merged by `(k, S)` and fitted
  as two negative-binomial regimes — an uncaptured background `(ρ_bg, φ_bg)` and a captured component `(ρ_c, φ_c)` with
  `φ_bg ≤ φ_c` — by monotone single-start ECM (`capture_fit_tolerance = 1e-8`, `capture_fit_max_steps = 1,024`, observed
  `1` to `158` steps across all `98` simulated and real libraries, replacing up to `2,853` steps on the 64-level grid).
  The fit uses integer-interpolated NB (`interp_k = True`) and native threaded row evaluation; active readout uses
  continuous NB (`interp_k = False`) for the arithmetic posterior mean efficiency.
- **Library gate and weights.** A single freely dispersed background null (searched over its full dispersion range with
  adaptive Fisher-scale probing and bracketed root finding, #127) is compared against the two-component law by 3-df
  Schwarz BIC and dual linear-weight self-normalised Vuong statistics (`min(Z_Vuong, Z_elev) > sqrt(3 log W)`), plus a
  half-fragment zero-background identifiability guard. Every active departure is tempered by the single library weight
  `w = D / max(A, T − A)` (`gdna_capture_weight` in `summary.json`) and summarised by `a_r`-weighted median saturation
  (`gdna_capture_saturation`, #128). A signed sum resolves close calls at half weight, preserving the lower
  weighted median across exon permutations. Rejected objects never enter either library weight (#126), and
  a junction is priced no lower than the least object it touches (#109).
- **What goes and cleanups (#133, #130, #136).** The Poisson-mixture NPMLE solver, the within-locus exon-against-intron
  gate, the second boundary fit, the intron-median baseline, the interim 64-level grid and attenuated training counts,
  duplicate negative-binomial code, and dead branches are deleted. Per-call native thread pools are replaced by one
  RAII per-fit `CaptureLawPool` (`1.08×–1.74×` faster at 8 threads on real libraries, bit-exact across thread counts;
  the rest of `#133`, the strand-only first-pass audit among it, stays open for `0.8.4`). Ground-truth tests in
  `tests/calibration/test_capture_efficiency.py` kill all 5 reader mutations (`#130`), and all 4 derivation notes
  (`#136`) are documented in `docs/EQUATIONS.md` §11.
- **Blinded cross-capture transfer and 3-state provenance (#135).** Calibration's transfer kernel carries a 2-bit
  3-state lower-floor provenance (`unknown`, `weak_only`, `certified`, 1 byte/slot) plus a `Uniform(0, 1)`
  intron-abundance Bayes factor on the λ lattice (`intron_bf_favors`) so weak count-only dips never exclude opposite
  pure-RNA tilt atoms on blinded or one-sided hops while genuine upstream certified floors are preserved unconditionally
  across noisy intermediate slots. The combined changes lower calibration excess on the stranded 5 % gDNA capture
  simulation from `10.23 %` on `r2` to `9.70 %` (`(84,231 − 35,709) / 500,004`, above the 5 % criterion in issue #91).
- **Primary diff against `main` (`r2`), 82 development libraries** (`74` Armis2 Nov-26 + `8` Dec-11, pinned `nt = 1`
  fractional, per-stratum fragment sums; signed pools → gene `Σ|Δ|` → transcript `Σ|Δ|`):

  | Stratum (`N`) | gDNA pool (`r2 → 0.8.3`) | nascent pool (`r2 → 0.8.3`) | annotated pool (`r2 → 0.8.3`) | `Δ` gene | `Δ` transcript |
  |---|---:|---:|---:|---:|---:|
  | Stranded, no capture (`19`) | −185,127 → −185,667 | −2,016 → −1,597 | −83,409 → −83,288 | −587 | −6,168 |
  | Stranded, captured (`33`) | −14,501 → −35,234 | −231,548 → −252,417 | +220,560 → +262,162 | +3,358 | −1,007,158 |
  | Unstranded, no capture (`15`) | −140,534 → −140,998 | −45,978 → −46,950 | −82,962 → −81,526 | −3,247 | −4,009 |
  | Unstranded, captured — deferred (`15`) | −3,503,155 → −3,516,165 | +2,740,732 → +2,672,285 | +736,792 → +818,251 | +58,292 | −5,861 |

  Every simulated capture-OFF library (simulator and STAR, stranded and unstranded) reads `gdna_capture_weight = 0.0000`
  (closing #139), except the 5 % uneven-gDNA / CNV control (`0.1269` development, `0.1516` repeated validation; #132).
  On 10 repeated-validation libraries vs `r2`: stranded capture ON (`6`) moves `−5,662` gene / `−42,751` tx; stranded
  capture OFF (`4`) moves `−191` gene / `+6,284` tx. The capture reader alone leaves booked gDNA `k_r` and `k_b`
  bit-identical (`92 / 92`, `max |Δ| = 0`), while #135 moves stranded booked gDNA toward truth (`0.0` unstranded,
  `−2,303` stranded OFF, `−36,072` stranded ON; Bar 1 oracle error `−4,915` on stranded capture-ON).
- **Since `0.8.2` and `v0.7.1` (Bar 5, 24 genome-wide core rows on identical BAMs):**
  - *Versus `v0.7.1` (Bar 5):* beats `v0.7.1` on **24 / 24** rows for both genes and transcripts (`−356,752 / −1,107,618`
    stranded OFF; `−917,402 / −3,017,923` stranded ON; `−752,260 / −3,682,386` unstranded OFF).
  - *Versus tagged `v0.8.2`:* on the 24 core rows, gene / transcript error changes by `−7,695 / −30,009` (stranded OFF,
    `5/8 · 5/8` wins), `+15,034 / +66,135` (stranded ON, `3/8 · 3/8` wins), and `−17,747 / −65,662` (unstranded OFF,
    `4/8 · 5/8` wins); on the 8 small-reference stranded capture-ON rows, `+3,553 (+5.6 %) / +146,082 (+10.3 %)` vs
    `v0.8.2` (`−1,691 / −29,476` vs `r2`). Across all 33 stranded capture-ON rows, the `pre_npmle` development proxy
    (`pre_npmle → 0.8.3`) moves `−427,806` gene / `−2,038,072` tx (`−374,413` gene / `−1,547,868` tx on the 50-gene
    panel, driven primarily by `8b65f1e7`), and omitting both small panels still improves `−50,014` gene / `−971,007` tx
    (`−632,136` tx vs `r2`).
- **Real libraries, live calibration-only censuses (Armis2, index format 14):**
  - *Uncaptured total RNA (K562, 2 M and 81 M pairs):* both stand down to `gdna_capture_weight = 0.0000`, `sat = 1.0`
    (`81 M` fell from `0.6118` on `r2`, closing #121; passes all 6 leave-top-`N`-out leverage checks).
  - *Captured-DNA / RNA dilution series (VCaP, 1 %, 10 %, full depth):* 1 % stands down (`0.0000`, `dLL = 0.0`); 10 %
    reads `0.751` (`sat 105`); full depth reads `0.963` (`sat 391`).
- **Reader timing and stated limits (`docs/MANUAL.md`):** With the per-fit `CaptureLawPool`, the capture reader runs
  `1.08×–1.74×` faster at 8 threads on real whole-genome libraries (`17.8 s` on full-depth VCaP and `73.2 s` on
  81 M-pair K562 in back-to-back 8-thread benchmarks; `299 s` total across all 82 simulated libraries on 1 thread).
  Stated limits: no capture is read at 0 % gDNA (Bar 2: `16 / 16` reader neutral; `19–8,822`
  upstream fragments remain, #131); Bar 3 shows 3 improvements and 4 small increases (`+0.00006` to `+0.00212`); small
  panels holding under half of exon RNA read at reduced weight; short exon regions with zero gDNA read `1` (#119);
  `φ_bg ≤ φ_c` binds on VCaP (relaxed floor queued for 0.8.4); and copy-number variation without capture can trigger
  partial activation (#132).

### Calibration's strand term is the binomial (#118)

At each region and boundary, calibration reads the two strand counts through the binomial at each candidate
composition's own split (`8b65f1e7`). It previously read them through a Gaussian whose variance was fixed at the slot's
incoming belief, which held deep strand counts too loose where both strands could hold RNA.

- **What goes.** The reference composition, its path through the kernel's bindings and the tilt cache's key, and the
  variance floor: 187 lines of `src/` out and 177 in. The θ window's ends are found on the binomial itself, by bisection.
- **Measured on landing (`8b65f1e7` vs `21c22df8`, 82 simulated libraries):** eliminated the 50-gene panel's 298,453-fragment
  annotated-to-nascent shift (gene error `314,530 → 19,084`, transcript error `1,530,413 → 420,095`), bringing stranded
  capture-ON gene error from `1,870,542` to `1,552,241`. Its 0.5 % / 1 % gDNA transcript cost (#135) is now largely
  recovered by the two-component reader and blinded cross-capture transfer provenance above, while its 11–28 %
  calibration wall-time overhead at 12 threads remains tracked (#134).

### Output integrity, NFS locking, BAM verification, and EM diagnostics (`summary.json` schema 12)

- **Cross-host NFS output locking, early preflight, read-only `report`/`export`, and permission recovery.**
  `rigel quant` now runs read-only preflight and acquires its persistent regular-file `.rigel.lock` lock (never
  unlinked, preventing inode-replacement races across NFS hosts) **before loading the index**, failing immediately with
  a concise error (leaving refused `0.8.2`/schema-11 directories untouched, with no stray `.rigel.lock`) on legacy
  directories, active lock contention, or unreadable/colleague-owned `.rigel-pending-modes.json`. Managed entries are
  validated with `lstat` (refusing symlinks, FIFOs, and non-regular files); retiring an existing generated `config.yaml`
  requires a matching canonical `config_sha256` from a schema-12 `summary.json` (or, if interrupted with no marker, from
  its `0600` `.rigel-pending-modes.json` recovery journal, which also preserves restrictive POSIX permission modes across
  failed runs until `summary.json` commits). `rigel report` and `rigel export` (now with optional `-o / --output <dir>`)
  support read-only run directories with or without `.rigel.lock`. `summary.json` (schema `12`) records `config_sha256`,
  `retired_modes`, and `annotated_bam_published`. Build format-14 indexes in fresh versioned directories rather than
  rebuilding in-place across NFS hosts with active readers (see `docs/MANUAL.md`, Upgrade and migration).
- **Pass-2 BAM verification.** When `--annotated-bam` is enabled, the second BAM read checks `template_digest` and `NM` /
  base-level record state against the first pass before publishing the annotated BAM.
- **EM stop diagnostics (`locus_stats.feather`).** `--emit-locus-stats` adds `squarem_stop_reason`,
  `squarem_final_delta`, and `em_fixed_point_residual` to distinguish converged loci from iteration-capped loci.
- **Unstranded-capture runtime warning (#4).** Rigel emits an explicit runtime warning whenever capture is detected on an
  unstranded library, matching the unsupported-stratum statement in `docs/MANUAL.md`.

### Opt-in rRNA reference builder (`scripts/build_rrna_gtf.py`, #122)

- Added the standalone, opt-in repository utility `scripts/build_rrna_gtf.py` to align NCBI GenBank rRNA FASTA sequences
  (e.g., 45S rDNA units) to any reference genome with `minimap2`, write an appendable rRNA GTF and `.manifest.json`
  provenance receipt (with 64 KiB streaming I/O and transactional rollback), and feed `rigel index`. Requires external
  `minimap2` on `PATH` and is documented with its K562 45S antisense and leave-top-5 gDNA leverage caveat in
  `docs/MANUAL.md` (Opt-in repository utilities).

### Performance & deep-library memory

A deep library now fits in memory, and the default sampled assignment finishes on it. This work leaves the index format
as it was; #117 (above) changes it. Measured on an ENCODE K562 total RNA library of 81 million read pairs, at 8 threads:

| | 0.8.2 | now |
|---|---|---|
| fractional assignment | 59.7 GiB, 47.7 min | 30.9 GiB, 33.0 min |
| sampled assignment (the default) | 60.4 GiB, unfinished after 4 h | 30.9 GiB, 34.1 min |

- **The held fragments are moved, not copied.** The scan's workers hand over their deferred banks, an index orders them
  in canonical order, and the second pass drains them `2^18` records at a time using record-local `[0, 1]` draws so
  slices are independent. Peak memory at the end of the scan falls 55.7 → 19.1 GiB, and in the second pass
  48.0 → 19.6 GiB.
- **A locus reads its candidates in place.** The EM reads each fragment's candidates directly from the partition and
  frees the equivalence classes before assignment (EM peak 60.2 → 29.5 GiB).
- **A sampled locus recomputes posteriors on demand and stores 1 bit per candidate for repair.** The repair searches in
  phases (Dinic's method) across all over-full transcripts at once (giant locus assignment 4+ h → 319 s at 81 M pairs)
  and reads each candidate's component off the partition instead of holding a 4-byte index per candidate.
- **The transcript frame is built and read a block at a time** (bit-identical; K562 peak 9.6 → 6.1 GiB at 2 M pairs and
  12.9 → 9.3 GiB at 10 M; stage time 35 → 17 s). `observable_fl_eff_lengths` short-circuits on empty masks and
  `transcript_capture_eff_lengths` hoists `region_right_boundary` out of the block loop.
- **A deep locus's EM runs on all its threads** (bit-identical across thread counts; SSE2/AVX2 2/4-wide E-step with
  float32 class log-likelihoods; giant locus solve 882 → 440 s at 81 M pairs).
- **Compact annotation index and scorer/partition trimming:** `AnnotationPass` replaces its per-pair hash map with a
  compact `FragIdIndex`, `LocusPartition` drops dead `splice_type` and skips annotation arrays when `--annotated-bam`
  is off, and `schedule_loci` weights loci by candidate count. The scorer hands its columns to numpy without a copy:
  an exact-size copy of each column, meant to drop growth slack that is never resident, had set the 81 M run's peak at
  the end of scoring (peak 30.63 → 29.85 GiB, now in the partition, at the same run time).
- **Calibration reads its tilt integrals back across its refits** (bit-identical). A λ row's exact tilt integral reads
  only the slot's counts and reference composition, κ, the lattice and the delivered RNA level row, none of which the
  refits change, so one cache per calibration keeps each slot's inputs and its rows and the later sweeps read them
  back where the inputs are the kept ones bit for bit. On K562 at 81 M pairs the sweep takes 282 s instead of 510 and
  the run 35:02 instead of 38:41; at 10 M with the scan on one thread, 150 s instead of 259. The kept rows (896 MiB at
  81 M) are mapped apart from the heap and unmapped when calibration ends; no run's peak moves.

### Fixed

- **Second-pass shared-junction path prior and record-local draw (#93):** Replaced the hardcoded second-pass density
  scaling with a shared-junction path prior and switched `draw_categorical` to record-local `[0, 1]` prefixes.
- **Calibration numerical stability (#94, #98, #99, #106, #107, #108, #109):**
  - Exact-knot 3/7-point adaptive Gauss–Kronrod tilt quadrature (`GK_RTOL = 1e-5`) and endpoint stability for delivered
    RNA profiles (#106).
  - Mode-anchored log-domain Gauss–Legendre Beta quadrature (`log_beta_span`, `beta_interval_moments`) for
    `intron_departure` and `lock_departure` (#94).
  - Log-space splice transfer (`#98`), centered Stirling saddlepoint `log_negbinom` (`#107`), and native calibration
    contract/bounds guards (`#108`).
  - Oriented 3-class junction-strand fit with Occam and symmetry liveness gates (`#99`).
  - Safe `xlogy` binomial log-likelihood in `fit_junction_cap` and bounded Newton/Cholesky loops in `fl.py`.
  - The introns' departure prior reads an intron far below its background in log space instead of reading it as a
    negative gDNA share, and its mode never rounds to 1; an intron row's precision is taken about its mean, which the
    one-pass variance lost up to a few percent of on a narrow row near the lattice's edge; trigamma and digamma return
    instead of looping at `x ≤ 0`; `solve_blocks` refuses non-finite rates and outputs that overlap its inputs; NaN no
    longer reaches the ψ kernel's sort; and the Beta, effective-length and capture-mixture helpers take or refuse
    infinite inputs cleanly (`#109`).
- **EM & scoring correctness (#95, #96, #97, #100):**
  - Widened EM row strides, unit offsets, and global CSR indices to 64-bit (`#97`).
  - Excluded floor-dead components from VBEM grouped priors and fixed uncovered seeding (`#95`).
  - Bounded SQUAREM step scaling and support/rollback guards (`#96`).
  - Hardened zero-posterior winners, dead intergenic slots, `fast_exp` domain/NaN guards, and scoring bounds (`#100`).
- **Scan, index, CLI, report, packaging & simulator hardening (#101–#105, #80, #112):**
  - Physical mate matching and tag hardening in the native scan/annotation writer (`#101`).
  - GTF parsing, atomic locked index rebuilds, manifest validation, and single-exon-only index loading (`#102`).
  - CLI config type validation, empty-path checks (`--alignable-zarr ""`), safe YAML serialization, preflight output
    paths, private publish permissions, and report directory/UTF-8/escaping guards (`#103`).
  - CMake multi-config flags, shared-htslib checks, wheel build, CI `ninja`/`ruff` gates, tag-vs-version verification,
    sdist test compatibility, and `release.sh`/`post_release.sh`/`conda_publish.sh` hardening (`#104`, `#112`).
  - Simulator segment-weighted gDNA sampling, IUPAC/unknown-base handling, probe clipping, empty-`keys` guard, sharded
    cleanup, and atomic scan-cache writes with `ScanCacheKeyError` validation (`#105`, `#80`).

### Changed

- **Which fragments the sampled repair moves.** The draw and per-transcript rounded fractional counts follow the new
  Dinic repair; where exact rounding cannot be reached, two repairs can land one count apart on tied transcripts and
  move different fragments (`count_spliced`, `posterior_mean`, annotated BAM). Fractional assignment does not run the
  repair.
- **A scanner scans once.** A second `scan()` on one `BamScanner` raises an error because its payload takes the held
  fragments whole.

## [0.8.2] - 2026-11-30

A build fix only: no number changes.

### Fixed

- **The conda package builds again.** Six native sources used `std::string` without including `<string>`, and
  relied on another standard header to bring it in. conda-forge's current toolchain (libc++ 23, nanobind 3.1) no
  longer does, so 0.8.1's conda build failed on macOS arm64. Each source now includes what it uses. The PyPI wheels
  were not affected.

## [0.8.1] - 2026-11-30

Calibration now asks whether an object holds RNA at all. Fragments are genomic DNA until the library proves
otherwise: a spliced molecule proves RNA, and so do strands and density that depart from gDNA. Indexes built by 0.8.0
are read unchanged. What this release leaves undone is stated under Known limitations in `docs/MANUAL.md`.

### Changed

- **The no-RNA hypothesis.** Every region and boundary that admits RNA, holds an unspliced fragment and has no
  spliced molecule in its exonic block weighs two answers: it holds RNA, in a composition the solve reads as before,
  or it holds none and every unspliced fragment in it is gDNA, exactly. The second answer's prior is the share of the
  object's annotation class that shows no RNA, fitted from the library itself by marginal likelihood. A spliced
  molecule certifies RNA across its exonic block, and a certified object is solved as before. The hypothesis enters
  calibration's final solve only, so it can move an object toward gDNA and never away from it. Scored per object
  against truth:
  - calibration on the simulator ladder: unstranded capture OFF 340,111 → 276,392 fragments (−18.7 %), stranded
    capture OFF 263,390 → 225,460 (−14.4 %), stranded capture ON 442,014 → 376,534 (−14.8 %);
  - the real VCaP DNA/RNA mix: gDNA count error over regions 507,020 → 444,583 (−12.3 %), and DNA booked as RNA
    216,797 → 135,569 (−37.5 %);
  - the transcript tables barely move (within ±0.2 % per in-scope stratum); genes move −1.9 % to +4.1 %.
- **Its costs.**
  - A single-exon gene in an unstranded library has no splice and no strand to prove its RNA with. At 98 % gDNA
    without capture, gene error rises 9,571 → 11,641 fragments.
  - Bar 1's stranded capture-ON 5 % row moves 9.17 % → 9.29 % of the library's gDNA above chance, against the 5 %
    target.
  - Calibration runs one more sweep. On the VCaP mix (18.7 million read pairs), back to back on one machine, a
    whole `rigel quant` run takes 95 → 102 s (+7 %).
- **The NH warning names both of its causes.** A template whose NH exceeds the records reported for a mate is
  either a truncated aligner output or a read pair whose records sit in two places in a BAM that is not
  collated, which is then counted once in each place. The warning now says so and asks for
  `samtools collate`; it used to name truncation alone.

### Added

- **An uneven gDNA background in the whole-genome simulator.** `gdna.level_size` draws a mean-one gamma level for
  gDNA placement per `gdna.level_segment` bases (default 100,000) of each reference. A smaller size gives a patchier
  field. Without it the background is even, as before, and the draws are unchanged.

## [0.8.0] - 2026-11-26

The calibration stage — how a library's unspliced fragments are separated into genomic DNA and RNA
before the transcript EM sees them — was rebuilt from its foundations. Indexes built by earlier
versions must be rebuilt (`rigel index`; the on-disk format is now version 13). What this release
leaves undone is stated, with its measured size, under Known limitations in `docs/MANUAL.md`.

### Added

- **A splice-graph index and a single-pass accumulator.** Every reference is cut into regions at every
  exon endpoint; the 0-bp cuts between regions are boundaries and the splice junctions are their own
  axis. The scanner tallies each fragment once on that partition under one specified deposit rule,
  with an executable specification the native code is held to byte for byte. Nascent RNA is one
  synthetic single-exon entity per merged span (start and end sites clustered within `--end-tolerance`),
  shared by every transcript in it.
- **Calibration on three populations.** Each region's and boundary's unspliced mass is solved into
  gDNA, sense RNA and antisense RNA on a log-odds grid, against a gDNA-density prior fitted from the
  library itself and refit (`--calib-refit-iters`, default 3), with the strand channel switched on
  only where a Bayes factor says the protocol preserves strand. κ is fitted over the junctions a
  three-class fit credits to genuine RNA, splice artifacts and reversed junctions set apart, and the
  strand channel is binomial (overdispersion 0, by policy). Neighbouring objects inform one another through a
  message layer (a composition transfer with certified-junction flux and gDNA/RNA level lanes), the
  only channel an unstranded library or a both-stranded exon has.
- **A second pass that drains ambiguous fragments.** Fragments whose splice status the scan could
  not decide are held in a side buffer and assigned by one multinomial draw after the tally exists,
  so calibration and the EM read one drained frame.
- **Capture-aware effective lengths.** Under a capture panel a transcript's EM effective length is
  its share of every region and boundary its fragments land on, each at that object's capture
  efficiency: the object's own gDNA density read against the uncaptured (bulk) gDNA level, as a
  posterior under the library's fitted gDNA landscape, each object at its own level. There
  is no capture detector or on/off switch: capture is read object by object, and a library whose gDNA
  sits at one level reads every efficiency as 1. The gDNA component's length follows the same
  conversion as its count.
- **Multimapping fragments in calibration.** A fragment with several alignments is offered once, every
  alignment a placement, held in the side buffer and assigned to one placement by the second pass in
  proportion to the uniquely aligned fragments there. A region whose fragments all multimap no longer
  reads as empty: on a cell-line mix of known composition the gDNA fraction moves from 0.239 to 0.252
  against its truth of 0.252. Libraries without multimappers are unchanged.
- **The EM's priors from calibration.** Two conserved fragment counts per locus, gDNA and unspliced
  RNA, enter the locus EM as pseudocounts; the RNA one is shared over every RNA component, nascent
  entities included, in proportion to the evidence each carries.
- **One definition of fragment length**, a gDNA fragment-length model fitted by a two-pool
  contrast, and an RNA model from the de-tilted spliced pool.
- **The sweep is one native call**, solving the chain a locus block at a time on a pool of threads,
  bit-identical at every thread count (`--sweep-block-slots` sizes the per-thread arena; `--threads`
  drives the scan, the sweep and the locus EM). The scan's thread budget is split by a measured
  ratio, the second pass's lookups run in the kernel, and the fragment-length fits are vectorised.
- **The simulator** (`rigel.sim`, which `scripts/sim/panel.py` drives): sparse nascent RNA, capture with a
  fragment binding through one contiguous part of a probe, each probe at a strength its own sequence's GC content
  gives (falling at both extremes), R1-sense libraries, FASTQ emission, and every
  simulated read's true origin in its name. The `rigel sim` scenario YAML exposes a scenario's genes, read
  model and depth, not capture or R1-sense.
- **Index provenance**: the manifest records the build's sources and flags, and a transcript that
  `--collapse-duplicate-transcripts` folds into an identical one is listed in `transcript_aliases.feather`
  beside the transcript kept for it.
- For development, a scan cache (`scripts/design/build_scan_cache.py`) keyed by the index, the graph, the
  boundary reaches and the scan settings (never a thread count), so a stale cache is refused rather than reused.

- **A multimapper's alignments are told apart by their sequence.** Each mismatch and each soft-clipped base of an
  alignment is priced against a base aligned and matching, at the library's own mismatch rate, which the scan reads on
  its unique unspliced alignments; `summary.json` reports it as `fragment_stats.mismatch_rate` (schema 8). A spliced
  read whose contiguous alternative fits only by clipping the bases it cannot place now stays RNA, and a gDNA read that
  aligns to several copies goes to the copy its sequence matches.
- **Calibration places a multimapper the way the EM scores it.** The second pass's draw prices a multimapping
  fragment's alignments by their sequence at the same rates, reads an alignment through an annotated junction as RNA,
  and holds every copy genomic DNA could come from at no less than the library's background gDNA rate, so a repeat copy
  whose fragments all multimap is no longer left empty. On simulated libraries aligned with STAR, genomic DNA counted
  as RNA falls in every library type (by 14 % in unstranded libraries without capture), and transcript error falls by
  1–8 %; at 98 % genomic DNA without capture the RNA under-count grows.

### Changed

- **Output names (breaking).** RNA is reported as *annotated* (every reference transcript, single-exon included) or
  *nascent* (Rigel's synthetic spans); counts are `count_<what>` and shares `fraction_<what>`.
  - `quant`: `is_single_exon` (was `is_nrna`); `nascent_id` and `count_nascent` (were `nrna_id` and
    `nrna_parent_count`), which name a transcript's synthetic span only, so a transcript whose span is an annotated
    single-exon transcript reads `.` and 0.
  - `gene_quant`: `mature_count` and `nascent_count` are removed; a gene's RNA is its `count`.
  - `nascent_quant.feather` (was `nrna_quant.feather`) holds the synthetic spans only: `nascent_id`, `n_annotated`,
    `count_annotated`, `tpm_total_rna`.
  - `loci`: `count_annotated`, `count_nascent`, `count_gdna`, `count`, `fraction_gdna`, `n_transcripts` (annotated)
    and `n_nascent`, `has_gdna`, `count_gdna_prior`, `count_rna_prior`, `gdna_em_effective_length`.
  - `summary.json`: the `quantification` pools are `count_*` beside `fraction_*`, with `count_gdna` (the EM's gDNA
    plus the unspliced intergenic fragments) and `n_nascent`; `calibration.fraction_rna_sense`;
    `gdna_em_effective_length`; `intergenic_total` and the junction-depth keys are removed.
  - `calibration_track`: `count_gdna`, `count_rna`, `fraction_gdna`. `locus_stats`: `n_em_fragments`,
    `n_rna_components`, `gdna_em_effective_length`.
  - The annotated BAM's `ZF`: bit 0x02 is an annotated winner and 0x10 a nascent one, and 0x08 is retired, so a
    single-exon winner reads 0x03 (was 0x09) and a synthetic span 0x11 (was 0x19).
- **One outcome per read pair, one status per record (`summary.json` schema 5).** A read pair is the run of records
  sharing a name, filtered records included, and the scan gives each exactly one outcome, counted in a new
  `read_pairs` block that sums to its `total`: `excluded` (every record filtered), `withheld` with no usable alignment,
  by reason (`unpaired`, `unannotated_splice`, `off_index`, `chimeric`; an unpaired one also by the furthest check its
  alignments reached, `unpaired_by_reason`), `excluded_by_option`, or `placed`, `unique` or `multimapping`. Each record
  gets one status, counted in `alignment_stats.records` and summing to `total_reads`: `filtered`, `used`, `unused`
  (in a placed read pair but in none of its usable alignments) or `unplaced`. `read_pairs` replaces
  `alignment_stats`' `read_groups`, `unique_reads` and `multimapping_reads` and takes `fragment_stats.withheld`;
  `alignment_stats.proper_pairs` counts the primary records flagged as a proper pair. A scan whose counts do not
  close stops the run. The report's read fate reads the same outcomes.
- **The annotated BAM writes every record's status.** A placed read pair's record that is in none of its usable
  alignments reads `ZC` `unused_alignment`, each placement carries its own splice type in `ZS`, and a read pair
  excluded by `--no-include-multimap` reads `ZF` 0x80. The annotation pass is checked against the scan, read pair by
  read pair: if it saw anything else, the BAM is deleted and the run stops.
- **Renamed options (breaking).** `rigel index --end-tolerance` (was `--nrna-tolerance`) and `rigel quant
  --intron-overhang-tolerance` (was `--splicing-anchor-tolerance`); their `config.yaml` keys follow. The index
  format is version 13, so every index is rebuilt.
- **Index and summary names (breaking).** A synthetic span's id is `RIGEL_NASCENT_…` (was `RIGEL_NRNA_…`), and the
  index's edges table is `edges.feather` with its mirror `edges.tsv` (was `boundaries.tsv`). `summary.json` is
  schema 11: the `input` block and `strand_model.protocol` are gone (`command.arguments` and `read1_sense` hold
  them), and the length tables' captured fraction is `rna_captured_fraction` (was a second `kappa`). `rigel report`
  reads schema 11 only and refuses a summary or a table that lacks what it shows.
- **Gene TPM is additive (breaking).** `gene_quant`'s `tpm` is the sum of its transcripts' TPMs, and its
  `effective_length` the abundance-weighted length Σc / Σ(c/L) the manual promised (it was count-weighted, so a gene
  with isoforms of unequal length read another TPM than its isoforms summed).
- **The simulator's names.** A read name's nascent prefix is `nascent_` (was `nrna_`); the truth tables, the
  scenario YAML (`nascent_abundance`) and the panel configs (`nascent:`) say annotated and nascent, never mrna and
  nrna.
- The package declares `Development Status :: 4 - Beta`.
- Builds from source are portable by default: no `-march=native`, so a build runs on every machine of its
  architecture; `-DRIGEL_PORTABLE=OFF` (for example `CMAKE_ARGS="-DRIGEL_PORTABLE=OFF" pip install ...`) tunes one to
  the machine it is built on. The Linux wheels' HTSlib is built without libcurl, GCS and S3, which nothing used, so the
  wheels no longer bundle OpenSSL and the network libraries; `THIRD_PARTY_NOTICES.txt`, shipped in every wheel and
  sdist, carries the licenses of what they do bundle. The sdist leaves out the development sandbox, the editor and
  agent settings and the images, and the wheel the C and C++ sources.
- `summary.json`'s `strand_model` reports the junction fit behind κ: `kappa` pooled over every junction and over the
  genuine ones, each class's share (genuine, splice artifact, reversed) of the junctions and of their fragments where
  the strand channel is live, `strand_live`, and one `strand_overdispersion` (0, binomial), which replaces the calibration block's two.
- Quantification is reproducible from one seeded stream, which the second pass draws from; output is
  bit-identical run to run with `--threads 1`. With more threads the scan's batch order, which varies run to run,
  changes the order of floating-point sums, which can move fragments between isoforms that share them. The index
  loader refuses an index it did not build (no manifest, or another format version).
- `--assignment-mode sample` (the default) makes whole counts first: each fragment goes to exactly one
  transcript or to gDNA, and the counts equal the fractional counts rounded, whatever the seed.
- An unknown key in a `--config` file is an error that lists the keys this version knows and names the version
  that wrote the file (0.7.1 warned and ignored it).
- The fragment-length categories in `summary.json` and `fragment_lengths.feather` are `global`, `gdna`, `rna`
  and five observed pools (`pool_gdna_intergenic`, `pool_gdna_intronic`, `pool_gdna_intron_exon`,
  `pool_gdna_intergenic_exon`, `pool_rna_spliced`), replacing 0.7.1's per-splice-type categories.
- Writing `loci.feather` no longer scales with loci × transcripts (a deep library's 22,787 loci: 11 s →
  0.15 s), and a spilled fragment buffer holds one chunk less in memory.
- An empty hypothesis set no longer dereferences a null pointer in the accumulator.
- The locus EM hands loci to its threads one at a time, so long loci no longer queue behind one another
  on a single thread. A benchmark library dominated by a few long loci runs in 69 s instead of 156 s;
  the output is unchanged at any given thread count.

### Removed

- Four `loci.feather` columns no code ever filled (`n_regions_touched`, `multi_locus_region_mass`,
  `partial_coverage_region_mass`, `gdna_eff_len_per_bp`, always 0), and `summary.json`'s
  `gdna_eff_len.per_bp`, which summarised them.
- `summary.json`'s `calibration.capture` block and the report's by-count / by-mass density chart, a
  second density census of the gDNA track with its own thresholds. The report's capture tile and panel
  show calibration's own answer instead: `calibration.gdna_bulk_density`, the uncaptured gDNA level the
  capture efficiencies are read against (`null` when no gDNA landscape was fitted), and
  `calibration.gdna_capture_saturation`, the landscape's most massive captured level over it (1 when there is none).
- Three `locus_stats.feather` columns (`--emit-locus-stats`): `gdna_log_eff_len`, `digamma_calls_per_estep`
  and `squarem_extrapolation_clamp_count`.
- Index columns nothing read: `transcripts.feather`'s `abundance`, `nrna_abundance` and `n_exons`, and
  `sj.feather`'s `interval_type`.
- The fragment-length composition channel and the NPMLE gDNA prior: measured and retired.
- `--mappability-read-length` (a no-op), `--gdna-prior-mixture-bridge`, `--sweep-n-grid-single-strand`
  and `--gdna-em-llr-bias` (an underived odds dial), and the `measured_total` background estimator.
- `--assignment-mode map` and `--assignment-min-posterior`: `sample` makes whole counts with no
  per-fragment cutoff.
- `gdna_density_kde.feather` and `gdna_density_regions.feather` (`gdna_density_nodes.feather` in 0.7.1): a
  fitted curve of the total fragment density, gDNA and RNA together, that no calibration number read.
- The resolver's chimera call. 0.7.1 called a fragment chimeric when its blocks' transcripts did not meet, and set it
  aside unquantified; a chimeric alignment is now withheld before resolution and a read pair's alignment is one
  molecule by the pair rule, so a resolved fragment is quantified. `summary.json` no longer reports
  `fragment_stats.chimeric`, `chimeric_trans`, `chimeric_cis_same` or `chimeric_cis_diff`, the annotated BAM no
  longer sets `ZF` bit 0x40 (retired, never set), and the report drops its chimeric breakdown. The scan runs 3 %
  faster.

- `--mismatch-alpha` and its hard gate: the mismatch price is the library's own (see Added).
- The splice blacklist. The index no longer builds `splice_blacklist.feather` from the alignable store, and the scan
  reads every junction the aligner reports. Aligned with the recommended STAR settings (`--sjdbScore 0
  --outFilterMultimapScoreRange 2`), a genomic fragment's contiguous alignment is reported beside its spliced one,
  which is the protection the blacklist gave. `summary.json` no longer reports `sj_blacklist_loaded`.

### Fixed

- **An output directory holds one run.** `summary.json` is the completion marker: `rigel quant` removes it first, then
  every product and derivative a previous run left (`--tsv` mirrors, `rigel export` files, a `locus_stats.feather`
  this run does not collect), writes each file to a temporary sibling and renames it, and writes `summary.json` last.
  `rigel report` and `rigel export` refuse a directory without it. The annotated BAM is written the same way and may
  not be a product, the input BAM or an index file: before, it could overwrite the run's own `summary.json`.
- A setting of the wrong kind is refused with the field named (a quoted `"false"` for a switch, a fractional count),
  as is a non-finite number; an unreadable index or manifest is a named error with its file.
  `--scan-buffer-size 0` disables spilling, as now documented; a negative size, or one that rounds to 0 bytes, is
  refused.
- A hard clip beside a soft clip is read past, so the soft clip's bases are counted; the scan's pair digest covers
  every field a pass reads, and each pass resolves fragments under its own `max_frag_length` and overhang tolerance.
- An index whose synthetic span no transcript names, a strand code that is no strand and a calibration track region
  of no length are refused, not dropped or clipped.
- A read pair's alignment is a fragment only if it places both mates (a record that aligns no base, all clips, places
  nothing) and the two can be one molecule with a valid fragment length: on one reference, on opposite strands, their
  5' ends facing each other once each 5' soft clip is walked back (the molecule spans both mates, so a mate may run
  past the other's 5' end, as when a read was trimmed at its 5' end), and 1 to `max_frag_length` bases long along the
  genome or along one annotated transcript that overlaps both mates and holds every junction the pair observes. 0.7.1
  placed every reported alignment, so a lone mate became a read-length fragment, and mates kilobases apart or facing
  away from each other entered the EM with lengths it could only penalize. Such an alignment is now dropped, and a
  read pair left with none is withheld: counted in `summary.json` (`read_pairs.withheld.unpaired`, by reason in
  `read_pairs.unpaired_by_reason`, and `fragment_stats.hits_rejected`) and written to the annotated BAM as unresolved
  (`ZC` `unpaired`), not counted intergenic. On simulated STAR alignments it drops 0.8–4.7 % of the reported pair
  alignments, rising with the gDNA share, and none whose alignment is correct. A read pair's multiplicity is its valid
  alignments, not the aligner's `NH`, so a pair whose other alignments were dropped is read as unique; `summary.json`
  counts the pairs whose `NH` exceeds the alignments reported for them (`fragment_stats.nh_above_reported`, a
  truncated output).
- Rigel pairs a read pair's alignments itself, for every aligner: each alignment of R1 is tried with each alignment of
  R2 on the same reference and opposite strand, and the pairings that can be one molecule are the read pair's
  alignments. STAR's `HI` tag is no longer read. 0.7.1 took STAR's pairs from `HI`, and for an aligner without it paired
  mates whose transcripts overlapped, so any two alignments in one gene paired, an alignment paired once was never tried
  with another, and a mate's record repeated beside each partner paired again. On simulated STAR alignments the search
  finds the correct pair wherever a read pair's alignments hold one (STAR's `HI` groups miss it in 0.31 % of read pairs
  with several alignments), withholds 1.2–1.3 k fewer read pairs per 10 M, and costs nothing measurable on a real
  library. `fragment_stats.hits_rejected` now counts the pairings tried and dropped, and `nh_above_reported` compares
  `NH` with the records reported for each mate.
- A fragment's length on a candidate transcript, which the EM scores, is the length calibration measures for the path
  that transcript implies: the fragment's span less its observed junctions and less the transcript's introns that lie
  in the unsequenced gap between the mates. 0.7.1 cut every intron of the candidate between the fragment's two ends,
  including one the reads had sequenced through, so one molecule had different lengths on a transcript depending on
  whether its mates overlapped, and a read pair running through an intron gave the transcript it contradicts a
  shortened length. On simulated STAR alignments the transcript table moves by less than 0.06 % in every stratum, and
  the scan takes 1.3 % longer.
- An alignment on a reference the index does not hold (a spike-in, alternate or decoy contig) is dropped, since Rigel
  can place nothing there. 0.7.1 counted its read pair intergenic, which `summary.json` adds to the gDNA pool, so a
  spike-in aligned to a contig the index leaves out was read as genomic DNA, and mates on two such references were
  merged into one fragment by coordinate. A read pair with another alignment keeps it; one with none is withheld,
  counted in `summary.json` (`read_pairs.withheld.off_index`, `fragment_stats.hits_rejected.off_index`) and written to
  the annotated BAM as unresolved (`ZC` `off_index`).
- A read the aligner writes in pieces, a chimeric alignment, is not quantified. 0.7.1 joined a read's supplementary
  records to its alignment, so a read split across two places became one fragment built from every piece, junctions
  and mismatches included: counted chimeric when the pieces lay on two references or far apart, and otherwise placed
  as one molecule. An alignment is now a piece of a chimera when a record of it carries `SA` or its 5' end is
  hard-clipped, or when its read has a supplementary record that no `SA` names. Such an alignment is dropped; a read
  pair with another alignment keeps it, and one with none is withheld, counted in `summary.json`
  (`read_pairs.withheld.chimeric`, `fragment_stats.hits_rejected.chimeric`) and written to the annotated BAM as
  unresolved (`ZC` `chimeric`). STAR with `--chimOutType WithinBAM` writes a chimeric read in place of its linear
  alignment, and its mate merging (`--peOverlapNbasesMin`) can turn an ordinary read pair into one: on simulated STAR
  alignments, where every chimera is such a merge, 0.014–0.024 % of read pairs are chimeric.
- A record's `NM` and `NH` are read only as integers, and `summary.json` counts the records without each and with it
  held as another type (`alignment_stats.nm_tag`, `nh_tag`), each read as absent. A record without `NM` reads as 0
  edits, as in 0.7.1, and the scan now warns of it: it can favor that alignment over one whose mismatches are known.
  Records of one alignment that disagree on `NM` are read with the largest and counted (`nm_tag.conflicting`); 0.7.1
  read the first.
- A read pair with more than 65,535 valid alignments stays a multimapper. 0.7.1 stored the count in 16 bits, so
  65,536 read as 0 and 65,537 as 1, a unique mapper. An `NM` past 65,535 stops the run with a message naming it, as a
  read longer than 65,535 bases already did, instead of wrapping.
- The locus EM gives one answer at any thread count. 0.7.1 split the E-step of its largest loci across the threads
  and added their sums in an order that followed the thread count, so one input gave different tables on machines with
  different core counts (by default `--threads` is the core count); isoforms that share fragments could swap whole
  counts. Each thread now runs whole equivalence classes, whose sums are added in the order one thread adds them,
  at no cost in speed.
- A spliced alignment is used only if one annotated transcript overlaps both mates and holds every junction they
  observe; Rigel does not assemble transcripts. An alignment with a junction no transcript has, with annotated
  junctions no one transcript over both mates joins, or with junctions no one molecule can carry (two overlapping
  without being equal, or motifs naming both strands) is neither RNA Rigel can place nor, spliced, gDNA. 0.7.1 called
  such an alignment an annotated splice once one of its junctions matched and placed it through the union of its
  junctions' transcripts; with none matching, the EM kept it as RNA while calibration counted it unspliced, and
  outside every gene it was counted gDNA. Such an alignment is now dropped and the read pair keeps its others; a read
  pair left with none is withheld, counted in `summary.json` (`read_pairs.withheld.unannotated_splice`, and
  `fragment_stats.hits_rejected` by reason: `contradictory`, `novel_junction`, `unsupported`) and written to the
  annotated BAM as unresolved (`ZC` `unannotated_splice`). No fragment is spliced across an unannotated junction, so
  `summary.json` no longer reports `spliced_unannotated` or `with_unannotated_sj`, and `ZS` has no `spliced_unannot`.
  On simulated STAR alignments it drops 78–91 k alignments per 10 M read pairs, almost all of them alternatives of a
  read pair that keeps another, and withholds 1.6–1.8 k read pairs.
- `--no-include-multimap` excludes a read pair with more than one usable alignment. 0.7.1 excluded every pair the
  aligner called multimapping, by an `NH` above 1 or a secondary record, before any alignment was judged, so it dropped
  pairs with a single usable alignment, which Rigel places uniquely: on simulated STAR alignments 21.7–37.1 k more read
  pairs per 10 M are now kept. `NH` is read only to count a truncated output.
- `--overhang-alpha 0`, documented as a hard gate, gave every candidate without overhang a NaN score, and every
  EM-routed fragment was dropped silently. It is now a hard gate: a candidate with overhang is skipped and the rest
  are scored. At `--overhang-alpha 0` an unambiguous spliced fragment, assigned without scoring, now meets the gate too,
  and `summary.json` counts the fragments a gate drops (`n_gated_out`).
- `--overhang-alpha` outside [0, 1], or NaN, is refused before the index loads; NaN gated
  almost every fragment and wrote NaN into `summary.json`. Its `configuration` block records the alpha, so a hard
  gate no longer writes `-Infinity`.
- GTF: a last attribute without its `;` is read. An exon with no `transcript_id`, on another chromosome, strand or gene
  than its transcript, ending before it starts, or overlapping another exon of its transcript follows
  `--gtf-parse-mode` (`strict` refuses the file, `warn-skip` drops the exon) instead of failing outside it or building
  a wrong transcript; so does a transcript on a reference the FASTA lacks or past its end. Exons with no base between
  them (RefSeq writes them at genome indels) are one exon, not a 0-bp intron, and Ensembl's `gene_biotype` is read as
  the gene type.
- The splice-junction strand tag is read on every spliced record. 0.7.1 chose which tags to read from a library's
  first 1,000 spliced reads, so a library whose first spliced reads carried none lost every junction's strand and was
  quantified as unstranded. Where it found both tags it read `XS` first, so a record whose `XS` and `ts` disagreed
  passed unseen, and an `XS` holding neither `+` nor `-` hid a readable `ts`. `auto` now reads both tags on each
  record: two that disagree read as ambiguous and train no strand, and an unreadable value reads as absent. What the
  tags gave is logged and counted in `summary.json` (`alignment_stats.sj_strand_tag`). An unknown `--sj-strand-tag`
  is refused, and a library whose spliced reads carry no tag warns that it is quantified as unstranded.
- `mamba_env.yaml` installs conda-forge's C and C++ compilers and pkg-config, as the README said it did, so a source
  build no longer depends on the system's compiler.
- The conda package was compiled for its build host's CPU (`-march=native`): on a CPU without that host's
  instructions (AVX2 and FMA for 0.7.1's linux-64 build) it died with an illegal instruction. Conda builds are portable.
- The HTML report escapes sample names, paths, gene names and reference names before they become markup.
- Refusals come before the work and as errors, not tracebacks: an `--annotated-bam` directory that cannot be written,
  an index that cannot be loaded, a config file that is not a mapping, and, at index build, an alignable store that
  cannot be read, is unfinished, or does not match the FASTA's references. The store is read before the first write, so a
  failed rebuild over a working index leaves it loadable. A rerun into an output directory removes the optional files
  it does not write (the TSV mirrors, `locus_stats.feather`).
- A BAM the scan would read wrong is refused before its records are trusted: one sorted by coordinate (each mate was
  read as its own fragment, about doubling every count), one whose references the index does not hold (every fragment
  was intergenic) or holds at another length, and one truncated or corrupt (a read error ended the scan like the end of
  the file). References beyond the index are named in a warning.
- `--annotated-bam`: a gene without a `gene_name` (Ensembl's unnamed genes, NCBI annotations) crashed the pass after
  the whole run, losing every output; it now reads `.`. The quantification tables are written before the pass. A read
  name whose first record is filtered is no longer split around its neighbour, and an aligner's tag of the same name
  as Rigel's (HISAT2's `ZS:i`) is replaced rather than kept.
- `rigel sim` refuses an empty fragment-length window instead of looping forever.
- `rigel sim` draws no fragment over unknown sequence: every template (a genomic reference, a transcript, a nascent
  span) is masked at its own `N` runs, both in how fragments are allotted across templates and in where each lands,
  with capture or without. It drew genomic DNA across the reference's assembly gaps, as all-`N` reads no aligner places.
- `rigel sim`'s sequencing errors substitute one of the three other bases (a quarter of them left the base unchanged),
  and every record of the simulated BAM carries its `NM`.
- `rigel sim` rounds a drawn fragment length to the nearest integer; it truncated, so the simulated lengths sat about
  half a base short of the configured law.
- `rigel sim`'s capture probes: a probe naming a transcript the index folded into an identical one binds the kept
  transcript, and a probe naming no transcript is refused instead of skipped.
- A SQUAREM jump that would carry a still-live EM component below the floor is shortened toward the plain EM
  step instead of being clamped there, so which of several transcripts sharing fragments survives no longer
  depends on where the EM started.

## [0.7.1] - 2026-07-12

### Added

- **`rigel report` — self-contained HTML QC report.** A new subcommand turns a
  `rigel quant` output directory into a single offline `.html` (no CDN, server, or
  Node dependency): alignment fates, fragment composition, strand model, per-category
  fragment-length distributions, the mRNA/nRNA/gDNA quantification split, capture
  on-target enrichment, a genome-wide gDNA-density track, and a searchable
  gene-expression table. Install the optional charting runtime with
  `pip install 'rigel-rnaseq[report]'` (bundles the Vega/Vega-Lite runtime via
  `vl-convert-python`); without it the report still builds with the fragment-length
  charts omitted.
- **Report substrate written by `rigel quant`.** Quant now persists a small set of
  self-describing companion tables so reports can be built later, decoupled from the
  (expensive) quant pass: `fragment_lengths.feather`, `calibration_track.feather`
  + `calibration_track.bedgraph` (per-region gDNA track for IGV/UCSC), and the
  capture diagnostics `gdna_density_kde.feather` / `gdna_density_nodes.feather`.
- **Splice-artifact blacklist provenance.** `summary.json` now records
  `sj_blacklist_size` and `sj_blacklist_loaded` under `fragment_stats.splice`, so a
  `splice_artifact` count of `0` is unambiguous — "detection ran, found none" versus
  "no blacklist in the index (built with `--no-mappability`), so detection was off."
  The report surfaces this as an on/off status note.

### Changed

- **`summary.json` schema 1 → 2 (leaner).** The bulky per-bin fragment-length
  histograms were moved out of `summary.json` into `fragment_lengths.feather`;
  `summary.json` keeps only per-category FL **summary statistics**. This keeps the
  per-sample JSON small enough to aggregate across thousands of samples.

## [0.7.0] - 2026-07-10

### Changed (breaking)

- **Index format version 5 → 7.** Reference indices built with Rigel ≤ 0.6.4 are no longer
  loadable and must be rebuilt with `rigel index`. The calibration solver now reads splice-junction
  geometry directly from a slimmer index schema (vestigial fragment-length model columns were dropped
  at the same time), so `rigel quant` against an old index raises a clear format-version error rather
  than mis-reading it.

### Added

- **Global KDE-mode reference density for capture effective lengths.** The per-region capture
  eff-length contraction now derives its enrichment reference from a single mass-weighted
  kernel-density mode over the library, replacing the old per-transcript `ρ* = G_c / E_c` reference
  that could fire even with no gDNA present (a nascent-RNA over-siphon in capture-enriched loci).
- **Fragment-length reporting.** The pipeline now reports the separate gDNA and RNA empirical
  fragment-length distributions it fits, and drops the vestigial per-category FL models.
- **Validated accumulator-consistent calibration oracle** (`scripts/debug/oracle.py`, CI-checked via
  `tests/calibration/test_oracle.py`) plus a set of diagnostic tools (siphon localization, layer/leak
  tracing, controlled EM experiments) and canonical docs
  (`docs/calibration/oracle_and_benchmarking.md`, `message_precision_roadmap_v2.md`). Developer-facing.

### Changed

- **Unified gDNA / transcript effective-length node model.** gDNA and transcript effective lengths
  now share one per-node contraction path instead of two divergent code paths.
- **Message precision is a single production path** (belief-free Poisson disagreement variance
  `σ²_imp`, fit once before the belief-propagation pass — no per-pass `var~mean` refit and no outer
  fixed-point loop). Exploratory message-precision variants remain available behind the
  default-off `RIGEL_MSG_MODE` env switch for diagnostics.

### Fixed

- **Capture eff-length splice-junction seams** — junction seams are now imputed from their flanking
  exons in the capture eff-length node model, fixing a nascent < mature effective-length inversion in
  capture-enriched loci. Capture-off output is bit-identical to before.

## [0.6.4] - 2026-07-06

### Added

- **Calibration single-strand grid resolution (`--sweep-n-grid-single-strand`, default 256)** — a new
  advanced calibration parameter (`CalibrationConfig.sweep_n_grid_single_strand`, CLI + `--config` YAML).
  After the mixture-bridge fix, the dominant remaining per-node deconvolution error was **grid quantization
  of the single-strand gDNA fraction**: the solve reads `f_g` as the posterior median snapped to the
  log-odds grid, and a deep-count exon's sharp posterior concentrates at the nearest of the (coarse, shared)
  `sweep_n_grid=60` points, quantizing `f_g` to Δ≈0.085 steps — the true off-grid value differs by up to
  ±0.04, and × high exon mass this was ~61% of the residual. Single-strand nodes solve a cheap 1-D grid, so
  a fine grid (256) de-quantizes the readout there; it is **decoupled** from the AMBIG 2-D `(λ,τ)` cube
  (kept at `sweep_n_grid=60`, since a fine grid there is a genome-scale memory risk), with the coarse global
  prior regridded onto the fine grid. Keeps the **median** estimator (transform-invariant, vertex-safe — a
  parabolic sub-grid *mode* was rejected because it under-calls confident pure-gDNA nodes at the f_g→1
  vertex). Target calibration Σ|err| **−45.6%**; full-suite mature-transcript accuracy flat-to-better with no
  regression (abundant-tx Spearman 0.959→0.962, n_FP 413→403). Design:
  `docs/calibration/fix3_single_strand_grid_quantization.md`.

## [0.6.3] - 2026-07-06

### Added

- **Calibration gDNA-prior mixture bridge (`--gdna-prior-mixture-bridge`, default 0.01)** — a new advanced
  calibration parameter (`CalibrationConfig.gdna_prior_mixture_bridge`, exposed on the CLI and in the
  `--config` YAML). The Phase-2 gDNA-density KDE is estimated from clean (unimodal) region nodes, so it
  develops a deep **valley** between the depleted and enriched modes. A node whose current-belief gDNA
  density is a spatial **mixture** of enriched (in-probe) and depleted (off-target) positions — a capture
  boundary, or a sparsely-probed region — lands in that valley by construction and **collapses to `f_g≈0`**,
  emitting a pathologic RNA message that then crushes the gDNA fraction of its AMBIG-exon neighbours. The
  bridge mixes the KDE with a uniform "any-mixture" prior over the observed density support at weight ε,
  which **floors the valley** (no collapse) while leaving the KDE's real Gaussian tails outside the support
  intact (high-density false-positive suppression unchanged). On the capture-on failure conditions this fixes
  the worst per-node deconvolution errors (the #1 error node's gDNA fraction 0.62→0.93 vs a true 0.92) and
  **reduces the false-nascent hallucination ~22%** at the pool level (gDNA recovered from RNA); it is inert
  on capture-off and gDNA-free libraries. `0` disables it (bit-exact legacy KDE). Design + validation:
  `docs/calibration/boundary_kde_valley_collapse_and_simplex_precision.md`.

## [0.6.2] - 2026-07-05

### Fixed

- **Genome-scale calibration out-of-memory (production blocker)**: on a whole-genome (human) index the
  gDNA-density KDE prior evaluated `P(log ρ_g)` at every node × solve-grid point (~90M points for a human
  index) and built a single `(n_eval, n_train)` matrix — a **2.69 TiB** allocation that crashed
  `rigel quant` the first time it ran on real data. The KDE evaluation now (a) **tiles the query axis** so
  the pairwise matrix is bounded at any scale, and (b) for genome-scale queries **tabulates the exact
  kernel on a bandwidth-scaled lattice** spanning the query range and interpolates — the real quadratic
  tails are preserved (the lattice covers the full range, so nothing is clamped). Peak RSS on a
  971k-fragment human library went from an OOM crash to ~10 GB; small/golden inputs keep the exact
  per-point path (bit-identical). Regression tests in `tests/calibration/test_gdna_density_prior.py`.

### Changed

- **Faster, leaner calibration (real-data production prep)** — three optimizations to the per-node
  belief-propagation solve, all verified within the golden tolerance (rtol=1e-6): the calibration stage
  drops from ~110 s to **~66 s (−40%)** and peak RSS from ~10 GB to **~8.6 GB** on a 971k-fragment human
  library, with the gDNA/RNA deconvolution unchanged (16-condition benchmark net flow within run-to-run
  noise):
  - lean numpy log-sum-exp in `simplex_logodds.py` (replacing `scipy.special.logsumexp`; matches it to
    ~1e-15 without the scipy wrapper overhead) — byte-identical on the single-strand float64 path;
  - in-place `psi` accumulation + common-subexpression reuse in the AMBIG (λ,τ) cube — byte-identical;
  - **float32 AMBIG cube with float64 reductions** — the (m,K,Kt) log-posterior is stored/evaluated in
    float32 (≈½ the cube memory, ~1.7× the elementwise exp/log) while every reduction accumulates in
    float64 and the (m,K) marginals stay float64, so medians/means/variances keep precision. Deviation
    vs float64: `f_g` identical, RNA fractions ≤7.7e-7.
- **Deterministic calibration σ²_g (M2)**: replaced the bistable spline gDNA-density estimator with a
  deterministic one, eliminating cross-process nondeterminism in the prior. *(committed since v0.6.1)*

## [0.6.1] - 2026-07-04

### Added

- **`rigel index --collapse-duplicate-transcripts`**: collapse transcripts that
  share identical exon coordinates (same reference, strand, and every exon
  start/end) instead of aborting the index build. Keeps the lexicographically-
  smallest transcript ID in each duplicate group and drops the rest, logging a
  summary of what was collapsed. Such transcripts are mathematically
  unidentifiable in quantification, so collapsing to one representative is
  loss-free. The default is unchanged — a hard `ValueError` reporting the
  offending groups — but the error message now points at this flag. GENCODE
  ships a handful of byte-identical transcript annotations that previously
  required manual GTF pre-processing.

## [0.6.0] - 2026-07-04

### Highlights

Rigel 0.6.0 is a **ground-up rewrite of the calibration stage** — the step that
deconvolves each library into genomic-DNA contamination (gDNA) versus RNA before
the per-locus EM runs. The earlier "Simple Regional Deconvolution" calibrators
(the never-released SRD v1 / v2 iterations) are gone, replaced by a **bipartite
belief-propagation sweep** over a region↔boundary node chain:

- Each node's unspliced fragment mass is deconvolved into a three-way pie —
  **sense-RNA, antisense-RNA, gDNA** — from exactly three sources: a per-strand
  Beta-Binomial strand likelihood, cross-node density imputation between
  neighbouring nodes, and a population gDNA prior. (A fragment *count* carries no
  intrinsic gDNA/RNA information; it enters only as strand-likelihood precision.)
- **Boundaries are first-class nodes**: they own the one-sided, motif-stranded
  spliced RNA and feed the per-locus prior their per-side gDNA/RNA flux.
- gDNA flows genomically; per-strand RNA flows only where a transcript strand is
  structurally continuous. The calibration result enters the per-locus EM as two
  Dirichlet scalars that set the gDNA-vs-RNA split; the EM then distributes RNA
  mass across the compatible transcripts.

The full pipeline (scan → calibrate → quant) runs end-to-end. Theory and design:
`docs/calibration/CALIBRATION_ARCHITECTURE.md` (the count-zero-information
principle) and the docs index in `docs/README.md`.

> **Pre-release.** 0.6.0 is published to a personal channel for validation on
> real datasets. Expect further calibration tuning before a public release.

### Added

- **Joint mRNA / nRNA / gDNA quantification** with an in-place per-region /
  per-boundary fractional accumulator (four channels: unspliced ±, spliced
  sense / antisense) that runs inside the single-pass C++ BAM scan.
- **Fine-grained calibration region partition** built at `rigel index` time — a
  4-bit exon/intron × strand signature per region, persisted in the index and
  shared with the C++ scanner.
- **`--splicing-anchor-tolerance K`** (default 3 bp): minimum bp clearance on
  each side of an exon–intron boundary before a fragment counts as
  boundary-crossing — removes single-bp soft-clip / indel-slippage artefacts
  near GT-AG splice motifs.
- **gDNA EM controls**: `--gdna-em-llr-bias`, `--gdna-splice-penalty-unannot`.

### Changed (Breaking)

- **Index format bumped to `INDEX_FORMAT_VERSION = 5`.** Indexes built by older
  Rigel fail to load with an explicit rebuild message — rebuild with
  `rigel index --fasta … --gtf …`.
- **Calibration API rewritten.** `rigel.calibration.calibrate()` now takes the
  accumulator payload, region arrays, strand model, gDNA/RNA fragment-length
  pmfs, and config, and returns a `CalibrationResult` carrying per-region and
  per-boundary-side deconvolved gDNA/RNA mass. `quant_from_buffer()` and
  `FragmentScorer.from_models()` signatures changed to match.
- **`summary.json` calibration schema replaced.** Any consumer reading the old
  SRD keys (`srd.*`, `pi_pool`, `gdna_fl.*`) must update.
- **Native scored-fragment payloads are float32** (`log_liks`,
  `coverage_weights`, `gdna_log_liks`), promoted back to double inside the locus
  EM — lower peak RSS on large runs.

### Removed (Breaking)

- The entire SRD calibration surface and its `--cal-*` CLI flags, plus the legacy
  per-transcript RNA-prior machinery (`prior_weight_rna`, `build_prior_weight_rna`,
  `nrna_weight`, `rna_prior_count`). The production EM prior is now exactly two
  per-locus Dirichlet scalars (gDNA / RNA).

### Fixed

- **`SPLICED_IMPLICIT` misclassification of unspliced fragments**: true-gDNA
  fragments whose contiguous paired-end alignment merely overlapped an annotated
  intron were promoted to `SPLICED_IMPLICIT`, hard-gated out of the gDNA
  likelihood, and mis-attributed to nRNA. Replaced with a per-intron
  whole-containment test (one-sided slack `K = splicing_anchor_tolerance`).
- **Fast-math-safe multimapper gDNA accumulation**: removed an infinity sentinel
  in the native scorer's gDNA log-sum-exp that could emit `-inf` gDNA likelihoods
  for otherwise-valid unspliced multimappers under `-ffast-math`.
- **Accumulator deposit mis-routing on multi-reference genomes**: per-region /
  per-boundary mass was routed by first-seen reference order rather than the
  index ref-id, silently dropping deposits on multi-contig genomes.

### Internals

- Calibration rebuilt across the region↔boundary node chain (`node_chain`), the
  belief-propagation solver (`bp_solver`), and the per-node 2-simplex solve
  (`simplex_sweep` / `simplex`); see CLAUDE.md for the full module map.
- Full test suite green (1084 tests). `tests/golden/*` regenerated against the
  rewritten calibration output.

## [0.4.1] - 2026-04-27

### Changed (Breaking)

- **Calibration upgraded to Simple Regional Deconvolution (SRD v2)**
  (breaking): the calibration scanner now emits four strand-aware
  collapsed overlap counts per fragment (`exon_bp_pos/neg`,
  `tx_bp_pos/neg`) instead of per-candidate `exon_bp` arrays.
  Categorization is rewritten as pure column arithmetic over a
  `(N_CATEGORIES, 4_strand_sublabels)` matrix. Two new splice types
  are recognized: `SPLICED_IMPLICIT` (paired-end gap collapses an
  annotated intron) and `SPLICE_ARTIFACT` (alignment crosses a
  blacklisted SJ). Zero-candidate (intergenic) fragments now flow
  through the buffer and are categorized as INTERGENIC by the same
  geometric rule rather than via a side-channel accumulator.
  (The SRD v2 design/results notes referenced here have since been
  superseded; see the calibration history under `docs/calibration/archive/`.)

- **Headline gDNA-FL recovery**: the v1 saturation failure mode
  (gDNA-FL mode pinned at bin-0, bin-0 fraction up to 55%) is
  eliminated. v2 recovers gDNA-FL mode 256–336 bp on the VCaP spike
  series with bin-0 / bin-max edge fractions ≈ 0%.

- **Headline gDNA fraction shifts ~20% lower across the board**
  (correction, not regression): v1 was attributing edge-saturated
  RNA mis-routed mass to gDNA. The relative monotonicity across the
  spike series is preserved and tightened.

### Removed (Breaking)

- `FragmentLengthModels.intergenic` member and
  `observe_intergenic_batch()` method (replaced by buffer-routed
  INTERGENIC categorization).
- `StrandModels.intergenic` member (legacy diagnostic; no longer trained).
- `n_frag_length_intergenic` counter on `PipelineStats` and the
  C++ `intergenic_obs/truth/lengths` accumulators on `BamScanStats`,
  `StrandObservations`, and `FragLenObservations`.
- The `frag_length_models.intergenic` and
  `strand_models.diagnostics.intergenic` keys are no longer present
  in JSON summary output.

### Added

- `category_counts` shape widened from `(N_CATEGORIES,)` to
  `(N_CATEGORIES, 4)` with strand sub-labels `(none, pos, neg, ambig)`.
- New diagnostic fields on `CalibrationResult`: `n_spliced`,
  `n_pool_intronic_strand_pos`, `n_pool_intronic_strand_neg`.
- `splice_type` enum gains `SPLICED_IMPLICIT = 3` and
  `SPLICE_ARTIFACT = 4`.
- Buffer schema gains four int32 columns: `exon_bp_pos`,
  `exon_bp_neg`, `tx_bp_pos`, `tx_bp_neg` (16 bytes/fragment).

## [0.5.0] - 2026-04-24

### Changed (Breaking)

- **Calibration replaced with Simple Regional Deconvolution (SRD v1)**
  (breaking): the v5 regional-density calibration is gone. Calibration
  now classifies every uniquely-aligned fragment into one of seven
  geometric categories (SPLICED, UNSPLICED_SENSE_EXONIC,
  UNSPLICED_ANTISENSE_EXONIC, UNSPLICED_EXONIC_AMBIG, EXON_INCOMPATIBLE,
  INTRONIC, INTERGENIC) using only the per-candidate `exon_bp` overlap
  computed by the C++ scanner, then fits a 1-D fragment-length mixture
  `pool ∝ π·gDNA(L) + (1−π)·RNA(L)` over the geometric pool
  `EXON_INCOMPATIBLE ∪ INTRONIC ∪ INTERGENIC` plus the scanner's
  intergenic-FL accumulator. Per-locus Dirichlet priors are derived from
  per-fragment posteriors via `compute_locus_priors_from_partitions`.
  No regional density, no per-region exposure, no SS-threshold magic
  numbers. See `docs/calibration/srd_v1_implementation.md` and
  `docs/calibration/srd_v1_results.md`.

- **`CalibrationResult` schema rewritten** (breaking): v5 fields
  (`lambda_gdna`, `density_*`, region-evidence-derived statistics) are
  removed. New schema includes `gdna_fl_quality`, `pi_pool`,
  `n_pool`, `n_intergenic_unique`, `mixture_converged`,
  `mixture_iterations`, `category_counts`, `exon_fit_tolerance_bp`,
  `fl_prior_ess`. Consumers reading `summary.json` must update.

- **Index format: `regions.feather` removed** (breaking): the offline
  region partition is no longer built or stored. The `--no-mappability`
  flag and `mappable_effective_length` per-region column are removed.
  Existing indexes built with v0.4.x can still be loaded; the missing
  table is tolerated. Re-indexing is **not** required.

- **`TranscriptIndex.region_df` and `region_cr` removed** (breaking):
  any external code that touched `index.region_df`, `index.region_cr`,
  or `rigel.index.build_region_table` must be updated. SRD calibration
  has no dependency on these tables.

- **C++ scanner: `RegionAccumulator` and `region_evidence` output
  removed** (breaking): the `bam_scanner.cpp` no longer emits
  `region_evidence` from `scanner.scan(...)`. Downstream consumers of
  the result dict should not reference this key.

- **`rigel.mappability.uniform_region_exposures` and
  `compute_mappable_effective_length` removed** (breaking): per-region
  mappability machinery is gone. Per-transcript effective length is
  unaffected — it is computed by
  `frag_length_models.rna_model.compute_all_transcript_eff_lens`
  during scoring.

### Added

- **SRD calibration modules**: `src/rigel/calibration/_simple.py`,
  `_categorize.py`, `_fl_mixture.py`, `_fl_empirical_bayes.py`,
  `_result.py`. Total ~400 LOC replacing ~1000 LOC of v5 calibration.

- **Per-locus γ → Dirichlet prior**: `compute_locus_priors_from_partitions`
  in `src/rigel/locus.py` derives per-locus α from per-fragment SRD
  posteriors. Replaces the v5 density-based per-locus prior; restores
  scenario-test pass rates.

- **C++ intergenic fragment-length accumulator**: the BAM scanner
  populates `frag_length_models.intergenic` for unique-mapper unspliced
  fragments that resolve to zero transcript candidates. SRD folds these
  into Pool B for a higher-statistics gDNA-FL signal.

- **Tests**: `tests/test_categorize.py` (15), `tests/test_fl_mixture.py`,
  `tests/test_fl_empirical_bayes.py`, `tests/test_calibration_simple.py`
  (10), `tests/test_locus_priors.py`. All previously-passing tests
  remain green; goldens regenerated.

### Fixed

- **`exon_fit` rule overhang bug**: the original SRD Pass 0 rule used
  `min(intron_bp_per_candidate) ≤ tol`. `intron_bp` excludes read bases
  that overhang transcript edges into intergenic territory, so 100+ bp
  gDNA-splash reads were mis-classified `UNSPLICED_SENSE_EXONIC` and
  Pool A was empty for every gDNA-rich library. New rule:
  `(read_length − max(exon_bp_per_candidate)) ≤ tol`. Regression test
  reproduces the production scenario at chr11:48244998 (192 bp read,
  87 bp exonic, 105 bp overhang).

- **Intergenic FL never folded into Pool B**: the C++ scanner drops
  zero-candidate unspliced fragments before they reach the
  FragmentBuffer (resolve_context.h:1043), so they never reached
  Pass 0. Their FL was being captured in `frag_length_models.intergenic`
  but not consumed. SRD now reads from this accumulator; dna80m gained
  976 k unique gDNA fragments.

- **Mixture EM iteration cap**: mid-π libraries (`gdna_fraction ∈
  [0.2, 0.5]`) genuinely converge slowly (per-step `|Δπ| ≈ 1e-4` near
  iter 200–300). Default `max_iter` raised 200 → 1000; cost <1 s/library.

### Removed

- v5 calibration modules (`_em.py`, `_stats.py`, `_fl_model.py` (old),
  `_calibrate.py` (old), `_annotate.py`).
- Region partition machinery: `build_region_table`,
  `TranscriptIndex.region_df`, `region_cr`, `regions.feather`,
  `mappable_effective_length` per-region column,
  `rigel.mappability.uniform_region_exposures`,
  `compute_mappable_effective_length`.
- C++ `RegionAccumulator`, `build_region_index`, `has_region_index`,
  `region_cr_` field, and the `region_evidence` output channel from
  `bam_scanner.cpp`.
- Tests: `tests/test_regions.py` (entire file), region portions of
  `tests/test_mappability.py` and `tests/test_calibration_integration.py`.

### Validation

VCaP mixture benchmarks (8 libraries, 20 M cell-line RNA-Seq combined
with 0–80 M reads of pure exome-capture DNA) all converge with
`gdna_fl_quality=good`. Recovered gDNA fraction tracks nominal within
±2 pp at intermediate contamination (5–50%). mRNA linear Pearson r ≥
0.97 across the entire ladder. See `docs/calibration/srd_v1_results.md`
for the full report.

---

## [0.4.0] - 2026-04-21

### Changed (Breaking)

- **Annotated BAM `ZF` tag redesigned** (breaking): `ZF` is now an 8-bit
  bitfield with explicit flags for every fragment outcome. New bits:
  `is_resolved` (0x01), `is_mrna` (0x02), `is_gdna` (0x04), `is_nrna` (0x08),
  `is_synthetic` (0x10), `is_intergenic` (0x20), `is_chimeric` (0x40),
  `is_multimapper_dropped` (0x80). Canonical values: `0x03` mRNA, `0x09` nRNA,
  `0x19` synthetic nRNA, `0x05` EM-gDNA, `0x25` intergenic gDNA, `0x40`
  chimeric, `0x80` dropped multimapper. Consumers that decoded the legacy
  bits (`is_resolved=0x1, is_gdna=0x2, is_nrna=0x4, is_synthetic=0x8`) or
  the legacy numeric values `{0, 1, 3, 5, 13}` must update. The old
  `is_resolved` bit did not distinguish mRNA from nRNA; readers should now
  branch on the explicit `is_mrna` / `is_nrna` / `is_gdna` bits.

- **Annotated BAM `ZC` tag narrowed** (breaking): `ZC` now reflects input
  ambiguity only and takes one of `{unambig, ambig_same_strand,
  ambig_opp_strand, multimapper}` on scored records, or `"."` on records
  that were not scored (chimeric, intergenic, dropped multimappers). The
  former `chimeric` and `intergenic` string values have been removed — that
  information is now exclusively carried in `ZF`.



### Added

- **Annotated BAM: gene name tag (`ZR`)**: the annotated BAM now writes a `ZR:Z`
  tag containing the gene name/symbol for the assigned fragment (`"."` for
  intergenic), enabling fast human-readable lookups without a separate index
  query.

- **Annotated BAM: locus ID tag (`ZL`)**: new `ZL:i` integer tag records the
  locus ID (zero-based) for each resolved fragment (`-1` if no locus was
  assigned). Enables grouping and filtering by locus in downstream tools.

- **Annotated BAM: filtered-read passthrough**: reads filtered during BAM
  scanning (QC-fail, unmapped, duplicates, unpaired) are now written through
  to the annotated BAM without annotation tags. Previously these records were
  silently dropped, making the output read count differ from the input. The
  summary JSON gains a corresponding `n_filtered_passthrough` counter.

- **`RigelIndex.nrna_to_transcripts()` / `nrna_to_genes()`**: new lookup
  methods on the index object that, given an nRNA entity ID, return the
  contributing transcript IDs or `(gene_id, gene_name)` pairs, respectively.
  Useful for interpreting nRNA quantification results.

- **VBEM clamp floor (`VBEM_CLAMP_FLOOR = 0.1`)**: VBEM SQUAREM now clamps
  all alpha values to a minimum of 0.1 after each extrapolation step.
  Prevents components from entering the digamma absorbing regime
  (`ψ(α) ≈ −1/α` for small `α`) from which recovery is impossible in
  double precision, eliminating the catastrophic zeroing failure mode that
  caused spurious zero-abundance estimates for lowly expressed transcripts.

- **Per-locus profiling statistics**: `AbundanceEstimator` gains an
  `emit_locus_stats` option that populates `estimator.locus_stats` with
  per-locus timing breakdowns (extract, bias, build_ec, warm_start,
  SQUAREM, assign phases in microseconds) and iteration counts. Useful for
  diagnosing bottlenecks on mega-loci.

- **AVX2 4-wide `fast_exp`**: `fast_exp.h` now provides a 4-wide double-
  precision `fast_exp_avx2()` using Cody-Waite range reduction and a
  degree-11 Horner polynomial with FMA. Paired with the existing AVX-512
  8-wide path, the E-step automatically selects the widest available SIMD
  lane width at compile time.

### Changed

- **Annotated BAM: `ZP` pool tag replaced by `ZF` assignment flags bitfield**
  *(breaking)*: the string pool tag `ZP` (`mRNA`/`nRNA`/`gDNA`/`intergenic`/
  `chimeric`) is replaced by `ZF:i`, a compact integer bitfield:
  - bit 0 (`0x1`) — fragment was scored and assigned by EM (`is_resolved`)
  - bit 1 (`0x2`) — EM gDNA component won (`is_gdna`)
  - bit 2 (`0x4`) — assigned transcript is single-exon (`is_nrna`)
  - bit 3 (`0x8`) — assigned transcript is a rigel-generated nRNA span (`is_synthetic`)

  Common values: `0` = unresolved/intergenic, `1` = multi-exon mRNA, `3` =
  gDNA, `5` = annotated single-exon nRNA, `13` = synthetic nRNA span. The old
  `ZP` string decoding is no longer supported.

- **nRNA transcript classification redesigned** *(breaking)*: the index
  transcript table columns `is_synthetic_nrna` and `is_nascent_equiv` are
  replaced by a cleaner two-column scheme:
  - `is_nrna` — `True` for any single-exon transcript used as an nRNA
    component (both annotated transcripts and generated spans)
  - `is_synthetic` — `True` only for rigel-generated nRNA spans
    (`RIGEL_NRNA_*` IDs); `False` for annotated single-exon transcripts

  Annotated single-exon transcripts now correctly contribute to fragment-
  length model training (only synthetic spans are excluded, as their
  genomic spans do not represent real insert sizes).

- **Partition-native EM dispatch**: the internal `batch_locus_em` C++ entry
  point is replaced by `batch_locus_em_partitioned`, which accepts
  pre-partitioned per-locus CSR arrays (`LocusPartition` objects) produced
  by the new `partition_and_free()` helper. Global CSR arrays are freed
  array-by-array immediately after scatter, substantially reducing peak
  memory usage on large samples without changing quantification results.

- **E-step memory layout**: the heap-allocated `ec.scratch` matrix (one row
  per fragment per candidate) is eliminated. The E-step now uses a
  stack-local row buffer (≤512 candidates) or a small heap vector for wider
  equivalence classes, combined with fused per-column Kahan accumulators that
  accumulate column sums in a single pass. Reduces memory traffic by
  ~50% for typical loci and improves cache utilization.

- **`splice_type` value rename**: the splice-type label `"ambiguous"` is
  renamed to `"unknown"` throughout the annotated BAM and output tables for
  clarity.

### Fixed

- **nRNA summary bug**: fixed an accounting error in the nRNA quantification
  summary that caused synthetic nRNA span counts to be misreported.

## [0.3.3] - 2026-03-25

### Added

- **Fragment length histograms in summary.json**: the `fragment_length` section
  now includes full per-category histograms (trimmed zero bins) alongside the
  existing summary statistics. Each category (global, rna, gdna, intergenic,
  and per-SpliceType) reports `{summary: {...}, histogram: {range, values}}`.
  Enables downstream QC plotting and RNA-vs-gDNA distribution comparison.

- **Annotated BAM: transcript and gene index tags**: new integer tags `ZI`
  (transcript index) and `ZJ` (gene index) encode the zero-based index into
  the rigel reference, enabling compact downstream encodings without string
  lookups. Unassigned fragments get `-1`.

- **config.yaml output**: `rigel quant` writes a `config.yaml` to the output
  directory recording all resolved parameters. Rerun with
  `rigel quant --config results/config.yaml`.

### Changed

- **Removed `--confidence-threshold`**: the high-confidence EM count pathway
  has been fully removed from Python, C++, CLI, and config. The EM now focuses
  on primary assignment outputs only.

- **CLI cleanup**: default-first ordering for `--assignment-mode` and
  `--em-mode` choices; clearer help strings throughout; fixed duplicate
  `--no-*` flags from `BooleanOptionalAction`; quant I/O args can now be
  provided from YAML config.

## [0.3.2] - 2026-03-24

### Added

- **Run-reproducible config export**: `rigel quant` now writes `config.yaml` to
  the output directory with all resolved parameters and I/O paths, so runs can
  be reproduced via `rigel quant --config config.yaml`.

### Changed

- **CLI/config resolution cleanup**: quant I/O options (`--bam`, `--index`,
  `--output-dir`) can now be provided from YAML config when not set on CLI,
  with explicit validation and clearer error messages for missing required
  inputs.

- **EM output simplification**: removed the high-confidence EM count pathway
  (`confidence_threshold` and related accumulators) from Python/C++ EM plumbing,
  keeping transcript EM accounting focused on the primary assignment outputs.

- **Bioconda platform coverage**: recipe now opts into additional builds for
  `linux-aarch64` and `osx-arm64`.

### Fixed

- **Bioconda macOS packaging robustness**: conda recipe build flow was updated
  to use a dedicated `build.sh` that disables scikit-build stripping and forces
  classic macOS linking, addressing `llvm-otool`/Mach-O post-processing
  failures seen in cross-compiled macOS builds.

## [0.3.1] - 2026-03-24

### Fixed

- **Bioconda build failure on macOS x86_64**: `pkg_check_modules(HTSLIB IMPORTED_TARGET htslib)`
  caused CMake to fail when pkg-config could not resolve `bzip2` as a transitive htslib
  dependency inside the conda-build environment. Dropped `IMPORTED_TARGET` (transitive
  resolution is not needed — we link against the shared `libhts` directly). Also extended
  the htslib fallback discovery to check `$PREFIX` (set by conda-build) before
  `$CONDA_PREFIX` (set in an activated dev environment), and made the library-file
  probe loop over `.dylib`, `.so`, and `.a` suffixes.

---

## [0.3.0] - 2026-03-24

### Performance

This release focuses on performance improvements across both the C++ BAM scan
stage and the Python quantification stage, delivering a **2.23× throughput
increase** and **25% wall-time reduction** on a production-scale 1.6M-fragment
real BAM (`v0.2.0`: 22.7 s → `v0.3.0`: 17.0 s; throughput 261 K → 581 K
frags/s; peak RSS −3.2 %).

#### Phase 3a — C++ BAM scan stage

- **Zero-copy fragment buffer transfer**: `ResolveContext` adopts `std::move`
  semantics to transfer internal vectors to heap-allocated storage and expose
  them as numpy arrays without any data copies (`finalize_zero_copy()`).

- **Pre-allocated internal vectors**: Added `ResolveContext::reserve()` to
  pre-allocate all accumulator vectors before scanning each chunk, eliminating
  repeated `push_back` reallocation overhead on large chunks.

- **Configurable BGZF decompression threads**: `BamScanConfig.bgzf_threads`
  (default `4`) controls how many htslib threads decompress the BGZF-compressed
  BAM. Previously hardcoded to 2. Set to `0` to disable multi-threaded
  decompression.

#### Phase 4 — Python quantification stage

- **Vectorized interval merging (Phase 4a)**: Deleted the `_merged_intervals()`
  generator that was called 69 K times (5.3 s cumulative). Replaced with a
  single vectorized numpy merge per locus. Reference chromosome strings are
  factorized to integer codes for fast sort/compare. Merged intervals are now
  computed once in `build_loci()` and cached on `Locus.merged_intervals`.
  `compute_gdna_locus_gammas()` reuses the cached intervals. Combined speedup:
  `build_loci` −80 %, `compute_gdna_locus_gammas` −87 %.

- **Bulk exon CSR construction (Phase 4b)**: Added
  `TranscriptIndex.build_exon_csr()` which converts the per-transcript exon
  dict to four flat numpy CSR arrays in two vectorized passes. Replaces a
  457 K-iteration Python loop that previously fed the C++ fragment scorer.
  The C++ `NativeFragmentScorer` constructor now accepts pre-built numpy arrays
  directly (removing 55 lines of dict-unpacking code). `fragment_scorer`
  speedup: −60 %.

- **Dead code removal and GC hygiene (Phase 4c)**: Deleted the unreachable
  `merge_accumulator_into()` function from `bam_scanner.cpp` (53 lines, never
  called since Phase 3b). Removed a spurious `gc.collect()` call after the
  scoring stage that was consuming 0.69 s; CPython's reference-count GC
  correctly handles the `del` + `release()` pattern without assistance.

### Fixed

- **Annotated BAM `frag_id` desynchronisation with `--no-include-multimap`**:
  When `include_multimap=False`, the write pass was not advancing `frag_id`
  for skipped multimapper groups. This created a deterministic offset between
  the scan-pass `frag_id` assignments and the write-pass lookups, causing
  incorrect per-fragment annotation tags (`ZT`, `ZG`, `ZP`, etc.) for all
  fragments after the first skipped multimapper group. Fixed by incrementing
  `frag_id` in the write pass for every qname group, including skipped ones.

### Changed

- **Lazy-loaded calibration regions**: `TranscriptIndex.region_df` and
  `region_cr` are now `functools.cached_property` attributes instead of
  eagerly loaded in `load()`. The calibration-region index is built on first
  access, reducing startup overhead for tools that access only transcript
  or gene data.

### Platform

- Dropped macOS 13 (x86_64) binary wheels. macOS arm64 wheels now target
  macOS 15.0 (`MACOSX_DEPLOYMENT_TARGET=15.0`).

---

## [0.2.0] - 2026-03-23

### Added

- **gDNA Calibration Framework** (`calibration.py`): New `GDNACalibration`
  class performs aggregate-first region-level EM before per-locus quantification.
  Three convergent signals drive per-region gDNA posterior estimates (γ):
  - *Density*: Gaussian model on log fragment density, fit to expressed vs.
    unexpressed regions.
  - *Strand balance*: Beta-Binomial model with shared overdispersion κ.
    Regions near 0.5 strand balance are consistent with gDNA; those near the
    library strand-specificity are consistent with RNA.  κ is fit from data;
    the LLR vanishes naturally when strand specificity is 0.5.
  - *Fragment length*: Separate RNA and gDNA FL models built iteratively.
  Hard constraint: any region with at least one spliced read has γ forced to 0.
  Per-region posteriors are fragment-count-weighted to the locus level and
  used as gDNA priors in the per-locus EM.

- **Shared-span nRNA Architecture**: nRNA components are defined by unique
  genomic spans `(ref, strand, start, end)` rather than 1:1 transcript
  shadows. Spans are shared across isoforms with the same genomic coordinates,
  reducing EM component count for isoform-rich loci and consolidating intronic
  read evidence.

- **Region-based Evidence Accumulation**: The C++ BAM scanner accumulates
  per-region strand-resolved counts and fragment-length observations in a
  single scan pass. This evidence feeds the calibration EM without a second
  pass over the BAM.

- **Discrete Fragment Assignment Modes**: New `--assignment-mode` parameter
  controls post-EM fragment assignment: `"fractional"` (traditional EM
  weights), `"map"` (assign to highest-posterior component), or `"sample"`
  (stochastic draw). Default: `"sample"`.

- **VBEM Solver Mode**: Variational Bayes EM (VBEM) is now the default solver
  (`--em-mode vbem`). Classic MAP-EM is still available with `--em-mode map`.

- **Posterior Pruning**: `--pruning-min-posterior` removes negligible candidates
  from the CSR data structure before EM, reducing state space and improving
  convergence speed.

- **`nrna_quant.feather`**: New output with nRNA-span-level abundance estimates.
  Complements the per-transcript nRNA values in `quant.feather`.

- **`rigel export` Subcommand**: Converts any `.feather` files in a results
  directory to TSV or Parquet:
  ```bash
  rigel export -o results/ --format tsv
  rigel export -o results/ --format parquet
  ```

- **Category-specific Fragment Length Models**: Separate FL histograms for
  spliced, unspliced, intergenic, and gDNA fragments. Intronic fragment
  lengths use the gDNA FL model from calibration.

- **Exponential Tail Decay**: Fragment lengths beyond `max_frag_length` receive
  exponential log-penalty decay (≈ −0.01/bp) rather than a flat overflow bin.

- **CI/CD Infrastructure**:
  - GitHub Actions workflow for automated testing on Linux and macOS
    (Python 3.12 + 3.13).
  - Automated wheel building and PyPI publishing via OIDC trusted publisher.
  - Binary wheels for Linux (x86_64, aarch64) and macOS (arm64).

- **Bioconda Recipe**: Template recipe at [conda/meta.yaml](conda/meta.yaml).

### Changed

- **Package Naming**: PyPI distribution name is `rigel-rnaseq` (install with
  `pip install rigel-rnaseq`). Import name, CLI command, GitHub repo, and
  Bioconda package remain `rigel`.

- **Default EM Mode**: Changed from `"map"` to `"vbem"`.

- **Default Assignment Mode**: Changed from `"fractional"` to `"sample"`.

- **`priors.py` removed**: Prior logic is now split between `calibration.py`
  (gDNA calibration EM) and `locus.py` (per-locus initialization).

- **Portable Wheel Builds**: `RIGEL_PORTABLE` CMake option omits `-march=native`
  for redistributable wheels. CI builds use this flag automatically.

### Fixed

- **Multimapper gDNA Double-counting**: Fixed a bug where multimapping fragments
  near gDNA-heavy regions were double-counted, inflating gDNA estimates
  particularly with minimap2-aligned BAMs.

- **Splice-junction Gap Fragment Length**: Simplified and corrected the gap
  correction applied to fragment lengths for reads spanning splice junctions.

### Performance

- Competitive with salmon/kallisto in pristine mRNA-only conditions while
  adding joint nRNA and gDNA deconvolution.
- C++ multithreading improvements: reduced synchronisation overhead in the
  BAM scanner and EM solver.
- Link-time optimisation (LTO) enabled across all native extension modules.

---

## [0.1.0] - 2026-03-01

Initial development release.

### Features

- Bayesian transcript quantification with joint mRNA, nascent RNA (nRNA), and genomic DNA (gDNA) deconvolution.
- Linked kinetic model coupling mRNA and nRNA through per-transcript nascent fraction β.
- Hierarchical empirical Bayes priors for nRNA (3-level: global → locus-strand → TSS-group → transcript) and gDNA (2-level: global → chromosome → locus).
- EM algorithm with SQUAREM acceleration and post-EM pruning.
- One Virtual Read (OVR) prior for high-isoform loci.
- C++ native extensions for BAM scanning (htslib), fragment resolution (cgranges), scoring, and EM solver.
- Single-pass pipeline: BAM scan → fragment routing → locus-level EM.
- Outputs: per-transcript, per-gene, and per-locus abundance estimates with mRNA/nRNA/gDNA decomposition.
- Support for stranded and unstranded RNA-seq libraries with auto-detected strand specificity.
- Fragment length models trained separately for RNA and gDNA.
- Coverage weight model for positional bias correction.

[0.3.2]: https://github.com/mkiyer/rigel/compare/v0.3.1...v0.3.2
[0.3.1]: https://github.com/mkiyer/rigel/compare/v0.3.0...v0.3.1
[0.3.0]: https://github.com/mkiyer/rigel/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/mkiyer/rigel/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/mkiyer/rigel/releases/tag/v0.1.0
[0.4.0]: https://github.com/mkiyer/rigel/compare/v0.3.3...v0.4.0
[0.6.0]: https://github.com/mkiyer/rigel/compare/v0.4.0...v0.6.0
[0.6.1]: https://github.com/mkiyer/rigel/compare/v0.6.0...v0.6.1
[0.6.2]: https://github.com/mkiyer/rigel/compare/v0.6.1...v0.6.2
[0.6.3]: https://github.com/mkiyer/rigel/compare/v0.6.2...v0.6.3
[0.6.4]: https://github.com/mkiyer/rigel/compare/v0.6.3...v0.6.4
[0.7.0]: https://github.com/mkiyer/rigel/compare/v0.6.4...v0.7.0
[0.7.1]: https://github.com/mkiyer/rigel/compare/v0.7.0...v0.7.1
[Unreleased]: https://github.com/mkiyer/rigel/compare/v0.8.3...HEAD
[0.8.0]: https://github.com/mkiyer/rigel/compare/v0.7.1...v0.8.0
[0.8.1]: https://github.com/mkiyer/rigel/compare/v0.8.0...v0.8.1
[0.8.2]: https://github.com/mkiyer/rigel/compare/v0.8.1...v0.8.2
[0.8.3]: https://github.com/mkiyer/rigel/compare/v0.8.2...v0.8.3
[0.9.0]: https://github.com/mkiyer/rigel/compare/v0.8.3...v0.9.0
