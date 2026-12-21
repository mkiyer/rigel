// template_hits.h — one template (a read pair's records) judged as both passes judge it: its candidate hits, found by
// geometry; each hit's verdict; the template's outcome, booked on the ledger both passes keep; and a usable hit's
// fragment, resolved.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>

#include "constants.h"
#include "fragment_blocks.h"
#include "resolve/fragment_resolver.h"
#include "scan/bam_record.h"

namespace rigel {

/// One candidate hit: an R1 location and an R2 location, either absent for a one-mate hit. A spliced hit none of whose
/// junctions is evidenced is read unspliced (`judge_template`): each mate's one block then stands for its record's
/// blocks and junctions.
struct Hit {
    ParsedAlignment* r1 = nullptr;
    ParsedAlignment* r2 = nullptr;
    bool unspliced = false;
    bool rescued = false;  // usable only because a hit without a spanning transcript reads unspliced
    std::array<std::pair<int32_t, int32_t>, 2> blocks{};  // R1's, R2's
};

/// A template's candidate hits; and, per record, the record it is written with in the annotated BAM when it carries no
/// hit of its own, an alias of an alignment another record represents (-1 otherwise).
struct TemplateHits {
    std::vector<Hit> hits;
    std::vector<int32_t> alias_of;
    int32_t n_nm_conflicting = 0;  // locations whose records disagree on NM
};

/// The read pairs and their records as a pass judged them, and the digest of the read pairs (`pair_digest`). The scan
/// exports it, and the annotation pass is held to it count by count.
struct PairLedger {
    int64_t n_read_pairs = 0;
    int64_t n_excluded = 0;  // every record filtered
    std::array<int64_t, N_WITHHELD> withheld{};            // by `WITHHELD_*` outcome
    std::array<int64_t, N_HIT_VERDICTS> unpaired_reason{};  // the unpaired ones by `unpaired_reason`
    int64_t n_excluded_by_option = 0;
    int64_t n_placed_unique = 0;
    int64_t n_placed_multimapping = 0;
    // One status per eligible record: used (its alignment is a location of a usable hit), unused (in a placed read
    // pair, in no usable hit), unplaced (in a read pair with any other outcome)
    int64_t n_records_used = 0;
    int64_t n_records_unused = 0;
    int64_t n_records_unplaced = 0;
    int64_t filtered = 0;  // records dropped as unmapped, QC-failed or a skipped duplicate
    uint64_t template_digest = 0;

    void merge_from(const PairLedger& o);
    /// Every count under its stats-export key.
    void export_to(nanobind::dict& out) const;
};

/// A template's judgment: its hits, its outcome (a `WITHHELD_*` reason, `PAIR_EXCLUDED_BY_OPTION` or a
/// `PAIR_PLACED_*`) and its usable hits, its multiplicity.
struct TemplateJudgment {
    TemplateHits hits;
    int32_t outcome = WITHHELD_UNPAIRED;
    int32_t n_usable = 0;

    bool placed() const { return outcome == PAIR_PLACED_UNIQUE || outcome == PAIR_PLACED_MULTIMAPPING; }
};

/// A usable pair's readings as `keep_readings_once` compares them: each mate's ways to be read unspliced, R1's then
/// R2's; whether the hit is written spliced, and proven (written spliced and not read unspliced); and its rank.
struct HitReadings {
    std::array<std::array<std::pair<int32_t, int32_t>, 2>, 2> ways{};
    std::array<int32_t, 2> n_ways{};
    bool spliced = false;
    bool proven = false;
    std::tuple<int32_t, int32_t, int64_t, int64_t, int64_t, int32_t> rank{};
};

/// The working memory of judging one template, beside the resolver's: a hit's junctions while it is judged, each hit's
/// verdict, and which records are used; and `keep_readings_once`'s: each hit's readings, the order they are taken in,
/// the hits kept and dropped, the junctions a twin stopped short of, a spliced hit's junctions, and the transcripts
/// that pair a spliced hit and its twin.
struct JudgeScratch {
    std::vector<IntronBlock> junctions;
    std::vector<int32_t> verdicts;
    std::vector<char> used;
    std::vector<HitReadings> readings;
    std::vector<size_t> order;
    std::vector<size_t> kept;
    std::vector<char> dropped;
    std::vector<IntronBlock> stopped;
    std::vector<IntronBlock> splice;
    std::vector<int32_t> holders;
    std::vector<int32_t> twin_holders;
    // Exact counts of same-reference opposite-strand pairs pruned by the O(M1 + M2) coordinate window.
    int64_t skipped_outward = 0;
    int64_t skipped_length = 0;
};

/// One template in the reader's batch or the annotation pass's own buffer.
/// The record storage must outlive the judgment, whose hits point into it.
struct TemplateRecords {
    ParsedAlignment* const first;
    const std::size_t count;

    TemplateRecords(ParsedAlignment* data, std::size_t n) : first(data), count(n) {
        // Mate counts and the index of a record's representative are signed 32-bit.
        if (n > static_cast<std::size_t>(std::numeric_limits<int32_t>::max()))
            throw std::overflow_error("too many records for one BAM template");
    }

    ParsedAlignment* begin() const { return first; }
    ParsedAlignment* end() const { return first + count; }
    ParsedAlignment& operator[](std::size_t k) const { return first[k]; }
};

/// Judge one template and book it on ``ledger``. Its hits are found by geometry (`template_hits`) and each is judged
/// (`hit_verdict`, into ``js.verdicts``): a hit is usable when its two mates can be one molecule and one annotated
/// transcript holds every observed junction. A hit too large for the fragment buffer is rejected before counting
/// multiplicity. With no usable hit a template is withheld as off the index, chimeric, an unannotated splice or
/// unpaired, in that order. A usable spliced hit that proves no splice is read unspliced
/// (`read_unspliced_if_unevidenced`), and each reading is then kept once (`keep_readings_once`): of hits
/// that read alike one, and of a proven splice and its twin stopped short of it the splice. The multimap option
/// excludes a template with more than one usable hit; any other is placed, its records' statuses into ``js.used``
/// (`records_used`). The ledger takes its outcome, its records and its part of the digest. Both passes judge here, so
/// the annotated BAM says what the scan counted.
TemplateJudgment judge_template(TemplateRecords records, int64_t frag_id, size_t name_hash,
                                bool include_multimap, const FragmentResolver& resolver, ResolverScratch& scratch,
                                JudgeScratch& js, PairLedger& ledger);

/// One hit's mates as one fragment: their aligned blocks merged per reference and strand, R2's strand flipped, so a
/// block carries the fragment's strand; the hit's junctions (sorted and unique); and its sequence summed: NM (a record
/// without it counted 0), the soft-clipped bases, and the aligned bases of the records that carry NM, those the
/// library's mismatch rate is read on.
struct AssembledFragment {
    std::vector<ExonBlock> exons;
    std::vector<IntronBlock> introns;
    int32_t nm = 0;
    int32_t clip = 0;
    int64_t aligned_with_nm = 0;  // M, =, X and I
};

/// One usable hit's fragment and its resolution, as both passes resolve it: the fragment assembled and resolved
/// against the annotation.
void resolve_hit(const Hit& hit, const FragmentResolver& resolver, ResolverScratch& scratch, AssembledFragment& frag,
                 ResolvedFragment& resolved);

}  // namespace rigel
