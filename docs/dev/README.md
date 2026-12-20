# docs/dev — the sandbox

Working notes live here while a piece of work is in progress. Nothing here is settled.

`LOW_GDNA_CAPTURE_AUDIT.md`: the independent 2026-11-12 investigation of the 0.1% and 1% capture-reader failures,
including native EM interventions, individual locus traces, calibration refits and the distinction between inferred
gDNA bookings and observed evidence. Reproduction artifacts are indexed in the note. No replacement reader is accepted.

## The two rules

1. **Nothing outside `docs/dev/` may cite anything inside it**: not the source, a test or a permanent doc. A citation
   turns a note into a dependency. `tests/test_docs_boundary.py` enforces this.
2. **When a finding settles, MOVE it out and delete it here**, in the same edit. Move, never copy:

   | the finding is… | its home |
   |---|---|
   | an open problem | a GitHub issue (https://github.com/mkiyer/rigel/issues) |
   | the current state and the next steps | `docs/ROADMAP.md` |
   | a mistake not to repeat | `docs/TRAPS.md` |
   | a settled decision | `docs/DESIGN.md` |
   | a derivation the code depends on | `docs/EQUATIONS.md` |
   | how performance is judged; panels and gates | `docs/SUCCESS.md`, `docs/TESTING.md` |

## What is here

For development after 0.8.3, start with the [issue priorities](DEVELOPMENT_PRIORITIES.md),
[study designs](BENCHMARK_PLAN.md) and [candidate validation](VALIDATION.md).

For an external review of issue #92, the standalone packet covers the reference failure, proposed estimator and falsification tests. It includes the fixed-frame design, an audit of the reviewer’s claims, the pinned source and runnable blinded positional examples. [External review packet](capture_reference_review/README.md)

The independent v3 review reproduces the submitted benchmarks, measures the proposed VCaP reference exclusions and tests whether an RNA transfer coefficient predicts capture on other genes. [v3 review](capture_v3_review/README.md) · [Implementation handoff](capture_v3_review/IMPLEMENTATION.md)

The v4 review measures interval coverage, traces the VCaP reference difference to its observed strand channels and tests the native scanner against the proposed sidecar. The revision describes one local prediction and scoring path. [v4 review](capture_v4_review/README.md) · [Revised design](capture_v4_review/DESIGN.md)

The v5 review tests the public reference estimator, mixed-probe simulator BAMs, source-aware calibration and production cost. It includes an exact direct-path fit, a continuous reference interval and the remaining assignment gates. [v5 review](capture_v5_review/README.md) · [Implementation design](capture_v5_review/DESIGN.md) · [Runtime and memory](capture_v5_review/PERFORMANCE.md)

The D4 implementation review reproduces the submitted benchmark, tests capture fields on disjoint molecules, and traces the sparse-reference, positional and native-scoring failures. [Implementation review](capture_implementation_review/README.md) · [Reproduction and release comparisons](capture_implementation_review/REPRODUCE.md)

The v7 review checks the all-contig reference, local capture support and native source probabilities, and tests missing RNA-transfer evidence on fresh molecule holdouts. [v7 review](capture_v7_review/README.md) · [Implementation handoff](capture_v7_review/IMPLEMENTATION.md) · [Reproduce the results](capture_v7_review/REPRODUCE.md)

Issue #92 has closed standalone Stage 1. The Stage 2 handoff specifies terminal and partial probe layouts in the existing ranking panel, the measured DNA reference, and how to test local transfer through placement weights and EM. The terminal-probe replay includes positional truth on two human single-exon templates, a mirrored native scan, and an audit of existing panel coverage. [Stage 2 implementation handoff](CAPTURE_STAGE_TWO_DESIGN.md) · [Terminal-probe replay](CAPTURE_PROBE_LOCALITY_REPLAY.md) · [Full capture-field design](CAPTURE_FIELD_DESIGN.md) · [Stage 1 output audit](CAPTURE_STAGE_ONE_REPLAY.md) · [Reference-pool evidence](CAPTURE_REFERENCE_REPLAY.md) · [Readout replay](CAPTURE_READOUT_REPLAY.md) · [Earlier reference proposal](CAPTURE_REFERENCE_DESIGN.md)

`CAPTURE_IDEAS.md`: the working memory for the capture reader, kept at the 2026-11-03 reset. It holds the ideas from
the 2026-10-29 to 2026-11-03 campaigns judged most promising, the measured facts any new reader must respect, the owner's
standing rulings, and a short list of dead ends.

`HONEST_READER_CAMPAIGN.md` and `HONEST_READER_LESSONS.md`: the 2026-11-04 to 2026-11-09 campaign, kept at the
2026-11-09 reset. The first is its history: what was built, why, and the results. The second is its lessons, the facts
it established, the questions it leaves open and recommendations for the next campaign. The campaign's branch is
archived in `$RIGEL_RUNS/archive/reset_2026-11-09/`.

`COUNT_PRIOR_DESIGN.md`: the signed-count proposal, its mathematical limits, the observation-only audit, and the
first end-to-end screen with calibration and capture lengths held fixed.

`COUNT_INTERFACE_PLAN.md`: the count-prior investigation's current disposition, including the closed density-denoising
branch, frozen C1 reference, completed controls, and superseded MAP proposal.

`CAMPAIGN_HANDOFF.md`: the handoff to the campaign that starts after 2026-11-10. It holds the goal, the owner's
principles and rulings, the error map at high gDNA, the history, the C1 patch set, and the owner's current ideas with
the evidence on each. Start there.

`my_notes.md`: the owner's own notes for that campaign.

`JUNCTION_CAPTURE_LIKELIHOOD.md` and `junction_capture_checks.py`: the 2026-11-11 junction-reader review, its
crossing-versus-conserved-yield correction, observed-count likelihood proposal, and executable counterexamples.
No production estimator is implemented or accepted by this note.

`CAPTURE_PAIR_INTEGRATION.md`: the 2026-11-12 plan for bringing the honest reader and the junction cap into the
source: what the campaign produced, the evidence in three pools, where each piece goes and what it deletes, the order,
what has to be true first, and the STAR-against-simulator gap kept as its own problem. Nothing in it is built or ruled
on.

Everything else was retired at the reset. The design documents, reviews and session notes are in
`$RIGEL_RUNS/archive/cleanup_2026-11-03/docs/dev/`; earlier archives sit beside it.
