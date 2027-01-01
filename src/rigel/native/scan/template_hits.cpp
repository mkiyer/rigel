// template_hits.cpp — a template's pairings found by geometry and judged, its usable hits kept, its outcome counted,
// and a usable hit's fragment resolved.
#include "scan/template_hits.h"

#include <algorithm>
#include <limits>
#include <string>
#include <tuple>

#include "scan/labels.h"

namespace nb = nanobind;

namespace rigel {

bool PairLedger::leaves_out(uint16_t flags, bool skip_duplicates, size_t n_eligible) {
    if (!leaves_pair_out(flags, skip_duplicates)) return false;
    filtered += static_cast<int64_t>(n_eligible);
    if (skip_duplicates && (flags & BAM_FDUP)) n_excluded_duplicates++;
    return true;
}

void PairLedger::merge_from(const PairLedger& o) {
    n_read_pairs += o.n_read_pairs;
    n_excluded += o.n_excluded;
    n_excluded_duplicates += o.n_excluded_duplicates;
    for (int32_t w = 0; w < N_WITHHELD; w++) withheld[w] += o.withheld[w];
    for (int32_t v = 0; v < N_HIT_VERDICTS; v++) unpaired_reason[v] += o.unpaired_reason[v];
    n_excluded_by_option += o.n_excluded_by_option;
    n_placed_unique += o.n_placed_unique;
    n_placed_multimapping += o.n_placed_multimapping;
    n_records_used += o.n_records_used;
    n_records_unused += o.n_records_unused;
    n_records_unplaced += o.n_records_unplaced;
    filtered += o.filtered;
    template_digest += o.template_digest;
}

void PairLedger::export_to(nb::dict& out) const {
    out["n_read_pairs"] = n_read_pairs;
    out["n_excluded"] = n_excluded;
    out["n_excluded_duplicates"] = n_excluded_duplicates;
    for (int32_t w = WITHHELD_NONE + 1; w < N_WITHHELD; w++)
        out[("n_withheld_" + std::string(withheld_label(w))).c_str()] = withheld[w];
    for (int32_t v : {HIT_MISSING_MATE, HIT_REFERENCE, HIT_STRAND, HIT_OUTWARD, HIT_LENGTH, HIT_OVERSIZED})
        out[("n_withheld_unpaired_" + std::string(hit_verdict_label(v))).c_str()] = unpaired_reason[v];
    out["n_excluded_by_option"] = n_excluded_by_option;
    out["n_placed_unique"] = n_placed_unique;
    out["n_placed_multimapping"] = n_placed_multimapping;
    out["n_records_used"] = n_records_used;
    out["n_records_unused"] = n_records_unused;
    out["n_records_unplaced"] = n_records_unplaced;
    out["filtered"] = filtered;
    out["template_digest"] = template_digest;
}

namespace {

/// One record's evidence as both passes read it: the index's reference and the BAM's, its leftmost position, its
/// flags, its CIGAR, its junctions with their motif strands, its soft clips and the tags read (NM and NH with their
/// presence/parse states, SA). Two passes over different alignments or tag states disagree here even where every
/// counter agrees.
uint64_t record_digest(const ParsedAlignment& r) {
    size_t h = 0;
    for (const int32_t v : {r.ref_id, r.tid, r.ref_start, static_cast<int32_t>(r.flag), r.nm,
                            static_cast<int32_t>(r.has_nm), static_cast<int32_t>(r.nm_state), r.nh,
                            static_cast<int32_t>(r.nh_state), r.clip_lead, r.clip_trail,
                            static_cast<int32_t>(r.has_sa)})
        hash_combine(h, v);
    for (const uint32_t op : r.cigar) hash_combine(h, static_cast<int32_t>(op));
    for (const SJCigarEntry& sj : r.sjs) {
        hash_combine(h, sj.start);
        hash_combine(h, sj.end);
        hash_combine(h, sj.strand);
    }
    return static_cast<uint64_t>(h);
}

/// One read pair's part of the digest both passes fold their read pairs into: its frag_id, its name (``name_hash``),
/// its records and their evidence, its outcome (with an unpaired pair's reason) and its used records. Summed over the
/// read pairs, and the evidence over the records, so the order in which the workers take them does not matter.
uint64_t pair_digest(int64_t frag_id, size_t name_hash, uint64_t evidence, int64_t n_records, int32_t outcome,
                     int32_t reason, int64_t n_used) {
    size_t h = name_hash;
    hash_combine(h, static_cast<int32_t>(evidence));
    hash_combine(h, static_cast<int32_t>(evidence >> 32));
    hash_combine(h, static_cast<int32_t>(frag_id));
    hash_combine(h, static_cast<int32_t>(frag_id >> 32));
    hash_combine(h, static_cast<int32_t>(n_records));
    hash_combine(h, outcome);
    hash_combine(h, reason);
    hash_combine(h, static_cast<int32_t>(n_used));
    return static_cast<uint64_t>(h);
}

// ================================================================
// A template's hits: every R1 location with every R2 location
// ================================================================

/// What makes two records one alignment: the mate, the BAM reference, the strand, the leftmost aligned position and the
/// CIGAR (`canonical_cigar`). STAR repeats a mate's record in every pair alignment that shares it.
auto alignment_key(const ParsedAlignment& r) {
    return std::tuple<bool, int32_t, bool, int32_t, const std::vector<uint32_t>&>(r.is_read1(), r.tid, r.is_reverse(),
                                                                                  r.ref_start, r.cigar);
}

/// Whether a record's read is hard-clipped at its 5' end: the CIGAR's first operation on a forward record, its last on
/// a reverse one. Those bases are not in the record, so the molecule's end is not either.
bool five_prime_hard_clipped(const ParsedAlignment& r) {
    if (r.cigar.empty()) return false;
    return bam_cigar_op(r.is_reverse() ? r.cigar.back() : r.cigar.front()) == BAM_CHARD_CLIP;
}

/// One alignment of one mate: its records, in record order, and the one that represents it.
struct Location {
    std::vector<int32_t> members;
    int32_t rep = -1;
};

/// One mate's records sorted out: its locations, one per alignment, in the order of `alignment_key`, so by reference and
/// strand; and its supplementary records. A record with no aligned base is neither.
struct MateRecords {
    std::vector<Location> locations;
    std::vector<int32_t> supplementary;
};

std::array<MateRecords, 2> sort_by_mate(TemplateRecords records) {
    std::array<MateRecords, 2> mates;
    std::vector<int32_t> located;
    located.reserve(records.count);
    for (int32_t k = 0; k < static_cast<int32_t>(records.count); ++k) {
        const ParsedAlignment& r = records[k];
        if (r.is_read1() == r.is_read2()) {
            throw RecordError("record has invalid paired mate flags (must set exactly one of READ1 or READ2)");
        }
        if (r.is_supplementary()) mates[r.is_read1() ? 0 : 1].supplementary.push_back(k);
        else if (!r.exons.empty()) located.push_back(k);
    }
    // Sorting brings the records of one alignment together, however many the template has
    std::sort(located.begin(), located.end(), [&](int32_t x, int32_t y) {
        return std::make_pair(alignment_key(records[x]), x) < std::make_pair(alignment_key(records[y]), y);
    });
    for (size_t i = 0; i < located.size(); ++i) {
        const ParsedAlignment& r = records[located[i]];
        std::vector<Location>& locations = mates[r.is_read1() ? 0 : 1].locations;
        if (i > 0 && alignment_key(records[located[i - 1]]) == alignment_key(r))
            locations.back().members.push_back(located[i]);
        else
            locations.push_back({{located[i]}, -1});
    }
    return mates;
}

/// Each location's representative, its primary record or else its first, which the other members alias. Records of
/// one alignment that disagree on NM are an input defect: counted, and the larger NM kept; the alignment's NM is known
/// when any of them carries it. Combine junction strands just as for a junction seen on both mates. Missing tags
/// give no strand and opposite tags contradict. Return the number of NM conflicts.
int32_t choose_representatives(TemplateRecords records, MateRecords& mate,
                               std::vector<int32_t>& alias_of) {
    int32_t n_nm_conflicting = 0;
    for (Location& l : mate.locations) {
        l.rep = l.members.front();
        if (l.members.size() == 1) continue;
        for (int32_t k : l.members) {
            if (!records[k].is_secondary()) {
                l.rep = k;
                break;
            }
        }
        for (int32_t k : l.members)
            if (k != l.rep) alias_of[k] = l.rep;
        bool has_nm = false;
        int32_t lo = 0, hi = 0;
        int32_t motifs = STRAND_NONE;
        for (int32_t k : l.members) {
            // The parser gives every skip of a record the same strand.
            if (!records[k].sjs.empty()) motifs |= records[k].sjs.front().strand;
            if (!records[k].has_nm) continue;
            if (!has_nm) {
                lo = hi = records[k].nm;
                has_nm = true;
            } else {
                lo = std::min(lo, records[k].nm);
                hi = std::max(hi, records[k].nm);
            }
        }
        for (auto& sj : records[l.rep].sjs) sj.strand = motifs;
        records[l.rep].has_nm = has_nm;
        if (has_nm) {
            records[l.rep].nm = hi;
            if (lo != hi) ++n_nm_conflicting;
        }
    }
    return n_nm_conflicting;
}

/// A location is chimeric when a record of it carries SA or is hard-clipped at its 5' end, or when its mate has a
/// supplementary record and none of the mate's records carries SA, since the piece's alignment is then unknown.
void mark_chimeric(TemplateRecords records, const MateRecords& mate) {
    bool sa = false;
    for (int32_t k : mate.supplementary) sa |= records[k].has_sa;
    for (const Location& l : mate.locations)
        for (int32_t k : l.members) sa |= records[k].has_sa;
    const bool unnamed_chain = !mate.supplementary.empty() && !sa;
    for (const Location& l : mate.locations) {
        ParsedAlignment& rep = records[l.rep];
        rep.chimeric = unnamed_chain || five_prime_hard_clipped(rep);
        for (int32_t k : l.members) rep.chimeric |= records[k].has_sa;
    }
}

/// The checks that need only the two locations. Two different references off the index share ref_id -1.
int32_t location_verdict(const ParsedAlignment& a, const ParsedAlignment& b) {
    if (a.ref_id < 0 || b.ref_id < 0) return a.tid != b.tid ? HIT_REFERENCE : HIT_OFF_INDEX;
    if (a.chimeric || b.chimeric) return HIT_CHIMERIC;
    if (a.ref_id != b.ref_id) return HIT_REFERENCE;
    if (a.is_reverse() == b.is_reverse()) return HIT_STRAND;
    return HIT_USABLE;
}

inline int64_t alignment_skips(const ParsedAlignment& r) noexcept {
    int64_t s = 0;
    const auto& ex = r.exons;
    for (size_t i = 1; i < ex.size(); ++i) {
        if (ex[i].first > ex[i - 1].second) s += static_cast<int64_t>(ex[i].first) - ex[i - 1].second;
    }
    return s;
}

int32_t judge_hit(Hit& hit, const FragmentResolver& resolver, ResolverScratch& scratch,
                  std::vector<IntronBlock>& junctions);

/// Why no pairing of a template is a candidate, when no R1 location and R2 location lie on one BAM reference on opposite
/// strands: the first that holds of any pairing, off the index, chimeric, one strand, two references.
int32_t no_candidate_reason(const std::array<std::vector<ParsedAlignment*>, 2>& at) {
    std::array<bool, 2> on_index{}, chimeric{};
    for (int m : {0, 1}) {
        for (const ParsedAlignment* a : at[m]) {
            on_index[m] |= a->ref_id >= 0;
            chimeric[m] |= a->ref_id >= 0 && a->chimeric;
        }
    }
    bool one_reference = false;
    for (const ParsedAlignment* a : at[0]) {
        const auto b = std::lower_bound(at[1].begin(), at[1].end(), a->tid,
                                        [](const ParsedAlignment* x, int32_t tid) { return x->tid < tid; });
        if (b == at[1].end() || (*b)->tid != a->tid) continue;
        if (a->ref_id < 0) return HIT_OFF_INDEX;
        one_reference = true;
    }
    if (on_index[0] && on_index[1] && (chimeric[0] || chimeric[1])) return HIT_CHIMERIC;
    return one_reference ? HIT_STRAND : HIT_REFERENCE;
}

/// A template's usable hits, found by geometry alone (the aligner's own pairing, STAR's HI, is not read). Each R1
/// location pairs with each R2 location on the same BAM reference and opposite strand, and a pairing that is no usable
/// hit is counted by its reason in ``js.rejected``. With one mate unlocated, each location of the other is one mate only
/// (`HIT_MISSING_MATE`); with both mates located but no pairing a candidate, the template has one rejection
/// (`no_candidate_reason`).
///
/// The candidates are the product of two lists, and in a repetitive template most of them are no pair. Those that the
/// locations alone reject are counted without being formed: every one on a reference off the index, every one with a
/// chimeric location, and, from the sorted ends of the reverse mates, the outward ones (`a >= b`) and the surely
/// over-long (`b - r_skips > a + f_skips + max_len` and `r_lo >= max_tx_end(f)`). The rest are judged one at a time, so
/// a template takes memory for its locations and its usable hits, never for the product.
TemplateHits template_hits(TemplateRecords records, const FragmentResolver& resolver, ResolverScratch& scratch,
                           JudgeScratch& js) {
    TemplateHits out;
    js.rejected.fill(0);
    out.alias_of.assign(records.count, -1);
    std::array<MateRecords, 2> mates = sort_by_mate(records);
    for (MateRecords& mate : mates) out.n_nm_conflicting += choose_representatives(records, mate, out.alias_of);
    for (const MateRecords& mate : mates) mark_chimeric(records, mate);

    const auto judge = [&](ParsedAlignment* r1, ParsedAlignment* r2) {
        Hit hit{r1, r2};
        const int32_t verdict = judge_hit(hit, resolver, scratch, js.junctions);
        if (verdict == HIT_USABLE) out.hits.push_back(hit);
        else ++js.rejected[verdict];
    };
    const std::vector<Location>& r1 = mates[0].locations;
    const std::vector<Location>& r2 = mates[1].locations;
    if (r1.empty() || r2.empty()) {
        js.rejected[HIT_MISSING_MATE] = static_cast<int64_t>(r1.size() + r2.size());
        return out;
    }
    if (r1.size() == 1 && r2.size() == 1) {
        judge(&records[r1.front().rep], &records[r2.front().rep]);
        return out;
    }

    // Each mate's locations, by reference and strand, and each location's first record
    std::array<std::vector<ParsedAlignment*>, 2> at;
    std::vector<int32_t> place(records.count);
    for (int m : {0, 1}) {
        for (const Location& l : mates[m].locations) {
            place[l.rep] = l.members.front();
            at[m].push_back(&records[l.rep]);
        }
    }

    const int64_t max_len = scratch.policy.max_fragment_length;
    bool candidates = false;
    using Run = std::pair<std::vector<ParsedAlignment*>::iterator, std::vector<ParsedAlignment*>::iterator>;
    // The forward locations of one mate with the reverse ones of the other, on one reference
    const auto pair_up = [&](Run forward, Run reverse, bool forward_is_r1) {
        const int64_t pairs = static_cast<int64_t>(forward.second - forward.first) * (reverse.second - reverse.first);
        if (pairs == 0) return;
        candidates = true;
        if ((*forward.first)->ref_id < 0) {
            js.rejected[HIT_OFF_INDEX] += pairs;
            return;
        }
        // Whole locations ahead of the chimeric ones, whose every pairing is chimeric
        const auto whole = [](const ParsedAlignment* a) { return !a->chimeric; };
        forward.second = std::partition(forward.first, forward.second, whole);
        reverse.second = std::partition(reverse.first, reverse.second, whole);
        const size_t mr = static_cast<size_t>(reverse.second - reverse.first);
        js.rejected[HIT_CHIMERIC] += pairs - (forward.second - forward.first) * static_cast<int64_t>(mr);
        if (mr == 0) return;

        struct ReverseEnd {
            int64_t b;             // its 5' end, the soft clip walked forward
            int64_t b_minus_skip;  // less its own skips
            int32_t r_lo;
            ParsedAlignment* mate;
        };
        std::vector<ReverseEnd> revs;
        revs.reserve(mr);
        for (auto r = reverse.first; r != reverse.second; ++r) {
            const int64_t b = static_cast<int64_t>((*r)->exons.back().second) + (*r)->clip_trail;
            revs.push_back({b, b - alignment_skips(**r), (*r)->exons.front().first, *r});
        }
        std::sort(revs.begin(), revs.end(), [](const ReverseEnd& x, const ReverseEnd& y) { return x.b < y.b; });
        // The least r_lo and b_minus_skip from each reverse mate on
        std::vector<int32_t> least_lo(mr);
        std::vector<int64_t> least_end(mr);
        for (size_t j = mr; j-- > 0;) {
            const bool last = j + 1 == mr;
            least_lo[j] = last ? revs[j].r_lo : std::min(revs[j].r_lo, least_lo[j + 1]);
            least_end[j] = last ? revs[j].b_minus_skip : std::min(revs[j].b_minus_skip, least_end[j + 1]);
        }

        for (auto f = forward.first; f != forward.second; ++f) {
            const ParsedAlignment& fp = **f;
            const int64_t a = static_cast<int64_t>(fp.exons.front().first) - fp.clip_lead;
            // Every reverse mate that ends at or before a faces away
            const auto inward = std::upper_bound(revs.begin(), revs.end(), a,
                                                 [](int64_t x, const ReverseEnd& r) { return x < r.b; });
            const auto first = inward - revs.begin();
            js.rejected[HIT_OUTWARD] += first;
            if (inward == revs.end()) continue;
            // From some reverse mate on, each is too far even less every skip, and starts past the end of every
            // transcript over the forward mate, so that no transcript has a shorter path between them
            size_t end = mr;
            const int32_t max_tx_end = resolver.max_overlapping_transcript_end(fp.ref_id, fp.exons.front().first,
                                                                               fp.exons.back().second, scratch);
            if (max_tx_end != std::numeric_limits<int32_t>::max()) {
                const auto too_long = std::upper_bound(least_end.begin() + first, least_end.end(),
                                                       a + alignment_skips(fp) + max_len);
                const auto past_end = std::lower_bound(least_lo.begin() + first, least_lo.end(), max_tx_end);
                end = static_cast<size_t>(std::max(too_long - least_end.begin(), past_end - least_lo.begin()));
            }
            js.rejected[HIT_LENGTH] += static_cast<int64_t>(mr - end);
            for (size_t j = static_cast<size_t>(first); j < end; ++j)
                forward_is_r1 ? judge(*f, revs[j].mate) : judge(revs[j].mate, *f);
        }
    };
    for (auto p = at[0].begin(); p != at[0].end();) {
        const int32_t tid = (*p)->tid;
        const auto run = [&](int m, bool reverse) {
            const auto key = std::make_pair(tid, reverse);
            const auto less = [](const ParsedAlignment* x, std::pair<int32_t, bool> k) {
                return std::make_pair(x->tid, x->is_reverse()) < k;
            };
            const auto lo = std::lower_bound(at[m].begin(), at[m].end(), key, less);
            return Run{lo, std::find_if(lo, at[m].end(), [&](const ParsedAlignment* x) {
                           return x->tid != tid || x->is_reverse() != reverse;
                       })};
        };
        const Run r1_forward = run(0, false), r1_reverse = run(0, true);
        p = r1_reverse.second;
        pair_up(r1_forward, run(1, true), true);
        pair_up(run(1, false), r1_reverse, false);
    }
    if (!candidates) {
        ++js.rejected[no_candidate_reason(at)];
        return out;
    }
    std::sort(out.hits.begin(), out.hits.end(), [&](const Hit& x, const Hit& y) {
        const auto order = [&](const Hit& h) {
            return std::make_pair(place[h.r1 - records.first], place[h.r2 - records.first]);
        };
        return order(x) < order(y);
    });
    return out;
}

// ================================================================
// The hit verdict: two mates that can be one molecule, explained by one annotated transcript when spliced
// ================================================================

/// Every junction a hit observes: the kept junctions of both mates' records, sorted and unique, and none once the hit
/// is read unspliced. The pair validator and the fragment the resolver reads take this one set.
void observed_junctions(const Hit& hit, std::vector<IntronBlock>& out) {
    out.clear();
    if (hit.unspliced) return;
    for (const ParsedAlignment* rec : {hit.r1, hit.r2})
        for (const auto& sj : rec->sjs) out.push_back({rec->ref_id, sj.start, sj.end, sj.strand});
    sort_unique_junctions(out);
}

/// `HIT_USABLE` when a hit's two mates can be one molecule (`FragmentResolver::validate_pair`), else why not: a
/// reference outside the index has no partition (`HIT_OFF_INDEX`), and a mate aligned in pieces is chimeric, which Rigel
/// does not quantify (`HIT_CHIMERIC`). References are distinguished by the BAM's ids, since every reference outside the
/// index shares index id -1. ``f`` and ``r`` are set to the forward and reverse mates when the rule judged them.
/// With ``without``, the transcripts holding every one of those junctions are left out.
int32_t pair_verdict(const Hit& hit, const std::vector<IntronBlock>& junctions, const FragmentResolver& resolver,
                     ResolverScratch& scratch, const ParsedAlignment*& f, const ParsedAlignment*& r,
                     const std::vector<IntronBlock>* without = nullptr) {
    f = r = nullptr;
    const ParsedAlignment* m1 = hit.r1;
    const ParsedAlignment* m2 = hit.r2;
    const int32_t location = location_verdict(*m1, *m2);
    if (location != HIT_USABLE) return location;
    f = m1->is_reverse() ? m2 : m1;
    r = m1->is_reverse() ? m1 : m2;
    const PairMate pf{&f->exons, f->clip_lead, f->clip_trail};
    const PairMate pr{&r->exons, r->clip_lead, r->clip_trail};
    return resolver.validate_pair(f->ref_id, pf, pr, junctions, scratch, without);
}

/// Why a hit is not usable, or `HIT_USABLE`: its mates must be able to be one molecule (`pair_verdict`), and a spliced
/// hit needs one annotated transcript holding every junction it observes and overlapping both mates
/// (`FragmentResolver::pair_holders`), the annotated-path rule. The molecule is judged first, so a hit the rule
/// withholds always has a fragment length.
int32_t hit_verdict(const Hit& hit, const FragmentResolver& resolver, ResolverScratch& scratch,
                    std::vector<IntronBlock>& junctions) {
    observed_junctions(hit, junctions);
    const ParsedAlignment* f = nullptr;
    const ParsedAlignment* r = nullptr;
    const int32_t pair = pair_verdict(hit, junctions, resolver, scratch, f, r);
    if (pair != HIT_USABLE || junctions.empty()) return pair;
    return resolver.pair_holders(junctions, f->exons.front().first, f->exons.back().second, r->exons.front().first,
                                 r->exons.back().second, scratch, scratch.pair_candidates);
}

// ================================================================
// A spliced hit that proves no splice, read unspliced
// ================================================================

/// Whether a mate's junctions are the holes between its blocks, one each. A CIGAR that opens, closes or doubles an N
/// leaves the mate as written: it has no other reading.
bool junctions_between_blocks(const ParsedAlignment& m) {
    const size_t n = m.exons.size();
    if (n == 0 || m.sjs.size() != n - 1) return false;
    for (size_t j = 0; j + 1 < n; ++j)
        if (m.sjs[j].start != m.exons[j].second || m.sjs[j].end != m.exons[j + 1].first) return false;
    return true;
}

/// The ways one mate can be read unspliced, into ``out``, the longer kept block first: it keeps one block, and every
/// other is a terminal block whose reference span (a deletion inside it counted) lies within its junction's
/// microhomology on its side, so its bases are also the intron's, read contiguous with the kept block. A mate with no
/// junction has one way, itself; an interior block beside the kept one, or three junctions or more, leave none.
int32_t unspliced_readings(const ParsedAlignment& m, const FragmentResolver& resolver,
                           std::array<std::pair<int32_t, int32_t>, 2>& out) {
    const std::vector<std::pair<int32_t, int32_t>>& b = m.exons;
    const int32_t n = static_cast<int32_t>(b.size());
    if (n > 3 || !junctions_between_blocks(m)) return 0;
    if (n == 1) {
        out[0] = b[0];
        return 1;
    }
    int32_t k = 0;
    for (int32_t c = std::max(0, n - 2); c <= std::min(1, n - 1); ++c) {
        std::pair<int32_t, int32_t> kept = b[c];
        bool within = true;
        if (c == 1) {  // the first block, read as the end of its intron
            const SJCigarEntry& sj = m.sjs[0];
            const int32_t span = b[0].second - b[0].first;
            within = span <= resolver.microhomology(m.ref_id, sj.start, sj.end, sj.strand).first;
            kept.first = sj.end - span;
        }
        if (within && c + 2 == n) {  // the last block, read as the start of its intron
            const SJCigarEntry& sj = m.sjs[c];
            const int32_t span = b[c + 1].second - b[c + 1].first;
            within = span <= resolver.microhomology(m.ref_id, sj.start, sj.end, sj.strand).second;
            kept.second = sj.start + span;
        }
        if (within) out[k++] = kept;
    }
    if (k == 2 && b[1].second - b[1].first > b[0].second - b[0].first) std::swap(out[0], out[1]);
    return k;
}

/// Whether a forward mate read as the one block ``fb`` and a reverse mate read as ``rb`` are one molecule along the
/// genome: the pair rule's first test (`length_as_written`) with no skip, and no transcript to support a shorter
/// path, since a molecule only a splice makes short enough was spliced.
bool contiguous_molecule(const ParsedAlignment& f, std::pair<int32_t, int32_t> fb, const ParsedAlignment& r,
                         std::pair<int32_t, int32_t> rb, int64_t max_len) {
    static const std::vector<std::pair<int32_t, int32_t>> no_skips;
    const int64_t length = length_as_written(static_cast<int64_t>(fb.first) - f.clip_lead, fb.second, rb.first,
                                             static_cast<int64_t>(rb.second) + r.clip_trail, no_skips);
    return length >= 1 && length <= max_len;
}

/// Whether two blocks read the intron [s, e) only through its microhomology (left, right), from both sides: one enters
/// it from exon 1 by at most the right side's run, the other from exon 2 by at most the left side's, and they meet.
/// Every intron base is then read, yet each only as a copy of the exon base across from it: the splice reads the
/// two blocks as well as the intron does, and the hit is left as written. A block reaching past the microhomology
/// reads the intron itself.
bool meet_within_microhomology(std::pair<int32_t, int32_t> x, std::pair<int32_t, int32_t> y, int32_t s, int32_t e,
                               std::pair<int32_t, int32_t> microhomology) {
    if (y.first < x.first) std::swap(x, y);
    const auto [left, right] = microhomology;
    return x.first < s && x.second <= static_cast<int64_t>(s) + right && y.second > e &&
           y.first >= static_cast<int64_t>(e) - left && x.second >= y.first;
}

/// Read a spliced hit unspliced when it proves no splice: some reading of each mate (`unspliced_readings`)
/// makes the pair one contiguous molecule, and no two of its blocks meet across a junction's intron within its
/// microhomology (`meet_within_microhomology`). The forward mate's readings are tried first, so which mate is R1 does
/// not choose. An evidenced junction, or a pair only a splice holds together, keeps it.
void read_unspliced_if_unevidenced(Hit& hit, const FragmentResolver& resolver, int64_t max_len) {
    if (hit.r1->sjs.empty() && hit.r2->sjs.empty()) return;
    const bool r1_forward = !hit.r1->is_reverse();
    const ParsedAlignment& f = r1_forward ? *hit.r1 : *hit.r2;
    const ParsedAlignment& r = r1_forward ? *hit.r2 : *hit.r1;
    std::array<std::pair<int32_t, int32_t>, 2> ways_f, ways_r;
    const int32_t nf = unspliced_readings(f, resolver, ways_f);
    const int32_t nr = unspliced_readings(r, resolver, ways_r);
    const auto meet_across_an_intron = [&](std::pair<int32_t, int32_t> fb, std::pair<int32_t, int32_t> rb) {
        for (const ParsedAlignment* m : {&f, &r})
            for (const SJCigarEntry& sj : m->sjs)
                if (meet_within_microhomology(fb, rb, sj.start, sj.end,
                                              resolver.microhomology(m->ref_id, sj.start, sj.end, sj.strand)))
                    return true;
        return false;
    };
    for (int32_t i = 0; i < nf; ++i) {
        for (int32_t j = 0; j < nr; ++j) {
            if (!contiguous_molecule(f, ways_f[i], r, ways_r[j], max_len)) continue;
            if (meet_across_an_intron(ways_f[i], ways_r[j])) continue;
            hit.unspliced = true;
            hit.blocks[0] = r1_forward ? ways_f[i] : ways_r[j];
            hit.blocks[1] = r1_forward ? ways_r[j] : ways_f[i];
            return;
        }
    }
}

/// Whether a mate holds a base that its partner skips, which one molecule cannot. An aligner runs a read a few bases
/// into the intron where too few are left to splice, so bases inside the partner's junctions that the exon across shares
/// are the exon's. Any other is the intron's own.
bool holds_what_partner_skips(const ParsedAlignment& mate, const ParsedAlignment& partner,
                              const FragmentResolver& resolver) {
    for (const auto& [start, end] : mate.exons)
        for (const SJCigarEntry& sj : partner.sjs)
            if (resolver.reads_intron({partner.ref_id, sj.start, sj.end, sj.strand}, start, end)) return true;
    return false;
}

// ================================================================
// Each reading of a template once
// ================================================================

/// Whether ``b`` is ``a`` stopped short: two alignments of one mate on one reference and strand, block for block the
/// same, but at an end where ``a`` crosses junctions into its end blocks, ``b`` runs on into the first such junction's
/// intron instead, the read's bases past where it stops soft-clipped: an aligner's two readings of one block. The
/// junctions ``a`` crosses there are appended to ``out``. Two alignments with the same blocks qualify with none.
bool stops_short_of(const ParsedAlignment& a, const ParsedAlignment& b, std::vector<IntronBlock>& out) {
    if (a.tid != b.tid || a.is_reverse() != b.is_reverse()) return false;
    if (!junctions_between_blocks(a) || !junctions_between_blocks(b)) return false;
    const std::vector<std::pair<int32_t, int32_t>>& A = a.exons;
    const std::vector<std::pair<int32_t, int32_t>>& B = b.exons;
    if (A == B) return true;
    const size_t na = A.size(), nb = B.size();
    if (na <= nb) return false;
    // ``left`` of a's blocks off its start, the rest off its end
    for (size_t left = 0; left <= na - nb; ++left) {
        const size_t right = na - nb - left;
        bool same = true;
        for (size_t t = 0; t < nb && same; ++t) {
            const std::pair<int32_t, int32_t>& x = A[left + t];
            same = (left && t == 0 ? B[t].first <= x.first : B[t].first == x.first) &&
                   (right && t + 1 == nb ? B[t].second >= x.second : B[t].second == x.second);
        }
        if (!same) continue;
        const auto crossed = [&](size_t k) {
            out.push_back({a.ref_id, a.sjs[k].start, a.sjs[k].end, a.sjs[k].strand});
        };
        for (size_t k = 0; k < left; ++k) crossed(k);
        for (size_t k = left + nb - 1; k + 1 < na; ++k) crossed(k);
        return true;
    }
    return false;
}

/// Whether ``g``, a spliced hit not read unspliced, keeps out ``twin``: the same read pair with a mate, or both,
/// stopped short of junctions ``g`` crosses (`stops_short_of`). The twin claims such a junction when its other mate
/// crosses it on the same strand. It is kept out when it claims every one, since it then observes ``g``'s junctions and
/// has ``g``'s transcripts, or else when no transcript pairs it but those that pair ``g``'s splice, holding every
/// junction of ``g`` on the strand its records name, by the pair rule as it reads without any microhomology
/// (`pair_verdict` without them): the twin is then ``g``'s splice, paired only by ``g``'s transcripts or only through a
/// microhomology, and no transcript loses the read. Setting aside every transcript that holds the junctions the twin
/// does not claim would drop, too, a transcript on the strand ``g``'s records exclude, which pairs the twin through the
/// junction it claims. A twin that is one molecule as written, or that another transcript pairs, is a reading of its
/// own: both hits stay as the aligner wrote them, for the EM to weigh by their sequence and their transcripts. Two mates
/// that meet across an intron within its microhomology are such a molecule: base for base the spliced reads, yet the
/// whole intron's.
bool keeps_twin_out(const Hit& g, const Hit& twin, const FragmentResolver& resolver, ResolverScratch& scratch,
                    JudgeScratch& js) {
    std::vector<IntronBlock>& stopped = js.stopped;
    stopped.clear();
    if (!stops_short_of(*g.r1, *twin.r1, stopped) || !stops_short_of(*g.r2, *twin.r2, stopped) || stopped.empty())
        return false;
    bool claims_every_one = true;
    for (const IntronBlock& j : stopped) {
        bool claimed = false;
        for (const ParsedAlignment* m : {twin.r1, twin.r2})
            for (const SJCigarEntry& sj : m->sjs)
                claimed |= sj.start == j.start && sj.end == j.end && sj.strand == j.strand;
        claims_every_one &= claimed;
    }
    if (claims_every_one) return true;
    observed_junctions(g, js.splice);
    observed_junctions(twin, js.junctions);
    const ParsedAlignment* f = nullptr;
    const ParsedAlignment* r = nullptr;
    return pair_verdict(twin, js.junctions, resolver, scratch, f, r, &js.splice) != HIT_USABLE;
}

/// A full end-to-end alignment already covers a rescued splice read contiguously after a 5' soft clip.
/// Do not extend this test to earlier usable hits. Keep their existing likelihood and multiplicity rules.
/// For a match-only path every remaining query base has the same placement if the aligned 3' ends and
/// the 5' ends walked back as in the pair rule agree. An indel or a hard clip would break that proof.
bool clipped_copy(const ParsedAlignment& full, const ParsedAlignment& clipped, std::pair<int32_t, int32_t> block) {
    if (full.cigar.size() != 1 || bam_cigar_op(full.cigar.front()) != BAM_CMATCH || clipped.sjs.empty()) return false;
    const bool reverse = clipped.is_reverse();
    const int32_t trim = reverse ? clipped.clip_trail : clipped.clip_lead;
    if (!trim) return false;
    const auto [start, end] = full.exons.front();
    if (static_cast<int64_t>(block.first) - (reverse ? 0 : trim) != start ||
        static_cast<int64_t>(block.second) + (reverse ? trim : 0) != end) return false;
    for (size_t k = 0; k < clipped.cigar.size(); ++k) {
        const int op = bam_cigar_op(clipped.cigar[k]);
        if (op == BAM_CSOFT_CLIP && (reverse ? k + 1 == clipped.cigar.size() : k == 0)) continue;
        if (op != BAM_CMATCH && op != BAM_CREF_SKIP) return false;
    }
    return true;
}

// Sum in a wide type before testing the fragment buffer's limits, including two NM tags near INT32_MAX.
int64_t pair_nm(const Hit& h) {
    return static_cast<int64_t>(h.r1->nm) + h.r2->nm;
}

int64_t pair_clip(const Hit& h) {
    return static_cast<int64_t>(h.r1->clip_lead) + h.r1->clip_trail + h.r2->clip_lead + h.r2->clip_trail;
}

/// Keep each reading of a template once. Two usable hits read alike when each mate lies on the same reference and
/// strand in both and some way to read it unspliced (`unspliced_readings`; itself, for a mate with no junction) is the
/// same in both, at least one written spliced and neither proven (a spliced hit not read unspliced). Only for a hit
/// rescued from HIT_UNSUPPORTED, also collapse its match-only 5' clipped copy onto the full reading. A proven hit
/// keeps out its twin, the same reads stopped short of junctions it crosses (`keeps_twin_out`). The hits are taken in
/// order, each dropped when a hit already kept reads like it or keeps it out: proven hits first, more junctions
/// crossed first among them; then the aligner's own readings before those read unspliced; then fewer mismatches,
/// fewer clipped bases, a primary alignment; then the alignments themselves, so the BAM's order chooses nothing. Two
/// proven splices of different junctions are two placements, and both stay, as do two hits written without a splice: a
/// template of a repeat, with a splice among its many placements, compares each of them with that splice alone. No hit
/// after the first ``enough`` kept is looked at.
void keep_readings_once(TemplateHits& th, size_t enough, JudgeScratch& js, const FragmentResolver& resolver,
                        ResolverScratch& scratch) {
    const size_t n = th.hits.size();
    const bool any_spliced = std::any_of(th.hits.begin(), th.hits.end(), [](const Hit& x) {
        return !x.r1->sjs.empty() || !x.r2->sjs.empty();
    });
    if (n < 2 || !any_spliced) return;

    std::vector<HitReadings>& rd = js.readings;
    rd.assign(n, HitReadings{});
    std::vector<size_t>& order = js.order;
    order.clear();
    for (size_t h = 0; h < n; ++h) {
        const Hit& x = th.hits[h];
        HitReadings& y = rd[h];
        for (int m = 0; m < 2; ++m) y.n_ways[m] = unspliced_readings(m ? *x.r2 : *x.r1, resolver, y.ways[m]);
        y.crossings = static_cast<int64_t>(x.r1->sjs.size() + x.r2->sjs.size());
        y.proven = y.crossings > 0 && !x.unspliced;
        y.rank = std::make_tuple(y.proven ? 0 : 1, x.unspliced ? 1 : 0, y.proven ? -y.crossings : 0,
                                 pair_nm(x), pair_clip(x),
                                 (x.r1->is_secondary() || x.r2->is_secondary()) ? 1 : 0);
        order.push_back(h);
    }
    std::sort(order.begin(), order.end(), [&](size_t g, size_t h) {
        if (rd[g].rank != rd[h].rank) return rd[g].rank < rd[h].rank;
        for (int m = 0; m < 2; ++m) {
            const ParsedAlignment& a = m ? *th.hits[g].r2 : *th.hits[g].r1;
            const ParsedAlignment& b = m ? *th.hits[h].r2 : *th.hits[h].r1;
            const auto pa = std::make_tuple(a.tid, a.ref_start, a.is_reverse());
            const auto pb = std::make_tuple(b.tid, b.ref_start, b.is_reverse());
            if (pa != pb) return pa < pb;
            if (a.cigar != b.cigar) return a.cigar < b.cigar;
        }
        return false;
    });
    const auto alike = [&](size_t g, size_t h) {
        for (int m = 0; m < 2; ++m) {
            const ParsedAlignment* a = m ? th.hits[g].r2 : th.hits[g].r1;
            const ParsedAlignment* b = m ? th.hits[h].r2 : th.hits[h].r1;
            if (a->tid != b->tid || a->is_reverse() != b->is_reverse()) return false;
            bool shared = false;
            for (int32_t i = 0; i < rd[g].n_ways[m] && !shared; ++i)
                for (int32_t j = 0; j < rd[h].n_ways[m] && !shared; ++j) shared = rd[g].ways[m][i] == rd[h].ways[m][j];
            if (!shared && !rd[g].crossings && th.hits[h].rescued)
                shared = clipped_copy(*a, *b, th.hits[h].blocks[m]);
            if (!shared) return false;
        }
        return true;
    };
    const auto kept_out = [&](size_t h, const std::vector<size_t>& by) {
        // A twin crosses fewer junctions than its splice, and proven hits come by how many they cross, the most first
        const auto end = !rd[h].proven ? by.end() : std::partition_point(by.begin(), by.end(), [&](size_t g) {
            return rd[g].crossings > rd[h].crossings;
        });
        return std::any_of(by.begin(), end, [&](size_t g) {
            return (!rd[g].proven && !rd[h].proven && alike(g, h)) ||
                   (rd[g].proven && !th.hits[h].unspliced &&
                    keeps_twin_out(th.hits[g], th.hits[h], resolver, scratch, js));
        });
    };
    std::vector<char>& drop = js.dropped;
    drop.assign(n, 0);
    std::vector<size_t>& contiguous = js.kept[0];
    std::vector<size_t>& spliced = js.kept[1];
    contiguous.clear();
    spliced.clear();
    for (const size_t h : order) {
        if (contiguous.size() + spliced.size() == enough || kept_out(h, spliced) ||
            (rd[h].crossings && kept_out(h, contiguous)))
            drop[h] = 1;
        else (rd[h].crossings ? spliced : contiguous).push_back(h);
    }
    size_t n_kept = 0;
    for (size_t h = 0; h < n; ++h)
        if (!drop[h]) th.hits[n_kept++] = th.hits[h];
    th.hits.resize(n_kept);
}

/// Why a template with no usable hit is withheld, from its pairings ``rejected`` by reason, in this order: off the
/// index, chimeric, an unannotated splice, unobservable, else unpaired (as is a template with no pairing).
int32_t withheld_outcome(const std::array<int64_t, N_HIT_VERDICTS>& rejected) {
    if (rejected[HIT_OFF_INDEX]) return WITHHELD_OFF_INDEX;
    if (rejected[HIT_CHIMERIC]) return WITHHELD_CHIMERIC;
    for (int32_t v = 0; v < N_HIT_VERDICTS; ++v)
        if (rejected[v] && is_unannotated_splice(v)) return WITHHELD_UNANNOTATED_SPLICE;
    if (rejected[HIT_UNOBSERVABLE]) return WITHHELD_UNOBSERVABLE;
    return WITHHELD_UNPAIRED;
}

/// Why an unpaired template's mates are not one molecule: the furthest check of the pair rule any of its pairings
/// reached, in the order the rule makes them. A template with no pairing at all has no mate.
int32_t unpaired_reason(const std::array<int64_t, N_HIT_VERDICTS>& rejected) {
    for (int32_t v : {HIT_OVERSIZED, HIT_LENGTH, HIT_OUTWARD, HIT_STRAND, HIT_REFERENCE})
        if (rejected[v]) return v;
    return HIT_MISSING_MATE;
}

/// Which records of a template are used, ``used[k]`` 1: those whose alignment is a location of a usable hit, an alias
/// of the location included. A supplementary record, or one with no aligned base, joins no hit, so it is never used.
void records_used(TemplateRecords records, const TemplateHits& th, std::vector<char>& used) {
    used.assign(records.count, 0);
    for (const Hit& hit : th.hits)
        for (const ParsedAlignment* r : {hit.r1, hit.r2}) used[r - records.first] = 1;
    for (size_t k = 0; k < records.count; ++k)
        if (th.alias_of[k] >= 0) used[k] = used[th.alias_of[k]];
}

/// The read bases a record aligns: its M operations (`canonical_cigar` merges = and X into them) and its insertions.
int64_t aligned_bases(const std::vector<uint32_t>& cigar) {
    int64_t n = 0;
    for (const uint32_t c : cigar) {
        const int op = bam_cigar_op(c);
        if (op == BAM_CMATCH || op == BAM_CINS) n += static_cast<int64_t>(bam_cigar_oplen(c));
    }
    return n;
}

AssembledFragment build_fragment(const Hit& hit) {
    AssembledFragment frag;
    std::vector<ExonBlock> blocks;
    for (const bool r2 : {false, true}) {
        const ParsedAlignment* rec = r2 ? hit.r2 : hit.r1;
        const int32_t strand = (rec->is_reverse() != r2) ? STRAND_NEG : STRAND_POS;
        if (hit.unspliced) {
            blocks.push_back({rec->ref_id, hit.blocks[r2].first, hit.blocks[r2].second, strand});
        } else {
            for (const auto& [start, end] : rec->exons) blocks.push_back({rec->ref_id, start, end, strand});
        }
        if (rec->has_nm) frag.aligned_with_nm += aligned_bases(rec->cigar);
    }
    // Overlapping and abutting blocks merge within each reference and strand
    std::sort(blocks.begin(), blocks.end(), [](const ExonBlock& a, const ExonBlock& b) {
        return std::tie(a.ref_id, a.strand, a.start, a.end) < std::tie(b.ref_id, b.strand, b.start, b.end);
    });
    for (const ExonBlock& b : blocks) {
        ExonBlock* last = frag.exons.empty() ? nullptr : &frag.exons.back();
        if (last && last->ref_id == b.ref_id && last->strand == b.strand && b.start <= last->end)
            last->end = std::max(last->end, b.end);
        else
            frag.exons.push_back(b);
    }
    std::sort(frag.exons.begin(), frag.exons.end(), exon_block_less);
    observed_junctions(hit, frag.introns);
    return frag;
}

// All three compact base counts (aligned, exonic, junction mismatches) are bounded by
// the union of the aligned blocks. D contributes to that union, N does not. Most hits
// fit even counting overlaps twice. Only a borderline hit needs the exact merge here.
bool fits_fragment_buffer(const Hit& hit) {
    constexpr int64_t limit = std::numeric_limits<uint16_t>::max();
    if (pair_nm(hit) > limit || pair_clip(hit) > limit) return false;
    int64_t bases = 0;
    if (hit.unspliced) {
        for (const auto& [start, end] : hit.blocks) bases += end - start;
    } else {
        for (const ParsedAlignment* mate : {hit.r1, hit.r2})
            for (const auto& [start, end] : mate->exons) bases += end - start;
    }
    if (bases <= limit) return true;

    const AssembledFragment merged = build_fragment(hit);
    bases = 0;
    for (const ExonBlock& block : merged.exons) bases += block.end - block.start;
    return bases <= limit;
}

/// `HIT_USABLE` when a hit's mates can be one molecule and one annotated transcript explains its splicing, else why
/// not. A hit that proves no splice is read unspliced first, even where no transcript spans both mates: a contiguous
/// molecule needs none, at the end of a gene, and skips no base. In a hit that stays spliced neither mate may hold what
/// the other skips. Last, a hit must fit the fragment buffer.
int32_t judge_hit(Hit& hit, const FragmentResolver& resolver, ResolverScratch& scratch,
                  std::vector<IntronBlock>& junctions) {
    int32_t verdict = hit_verdict(hit, resolver, scratch, junctions);
    if (verdict == HIT_USABLE || verdict == HIT_UNSUPPORTED) {  // one molecule, its junctions known
        read_unspliced_if_unevidenced(hit, resolver, scratch.policy.max_fragment_length);
        if (hit.unspliced) {
            hit.rescued = verdict == HIT_UNSUPPORTED;
            verdict = HIT_USABLE;
        }
    }
    if (verdict != HIT_USABLE) return verdict;
    if (!hit.unspliced && (holds_what_partner_skips(*hit.r1, *hit.r2, resolver) ||
                           holds_what_partner_skips(*hit.r2, *hit.r1, resolver)))
        return HIT_CONTRADICTORY;
    if (!fits_fragment_buffer(hit)) return HIT_OVERSIZED;
    if (resolver.has_unobservable()) {
        observed_junctions(hit, junctions);
        const bool ok = hit.unspliced
                            ? resolver.hit_is_observable(hit.r1->ref_id, &hit.blocks[0], 1, &hit.blocks[1], 1,
                                                         junctions, scratch)
                            : resolver.hit_is_observable(hit.r1->ref_id, hit.r1->exons.data(), hit.r1->exons.size(),
                                                         hit.r2->exons.data(), hit.r2->exons.size(), junctions,
                                                         scratch);
        if (!ok) return HIT_UNOBSERVABLE;
    }
    return HIT_USABLE;
}

}  // namespace

// ================================================================
// The judgment
// ================================================================

TemplateJudgment judge_template(TemplateRecords records, int64_t frag_id, size_t name_hash,
                                bool include_multimap, const FragmentResolver& resolver, ResolverScratch& scratch,
                                JudgeScratch& js, PairLedger& ledger) {
    TemplateJudgment j;
    uint64_t evidence = 0;
    for (const ParsedAlignment& r : records) evidence += record_digest(r);
    j.hits = template_hits(records, resolver, scratch, js);
    const std::vector<Hit>& hits = j.hits.hits;
    if (hits.size() > static_cast<size_t>(std::numeric_limits<int32_t>::max()))
        throw std::overflow_error("too many usable hits for one BAM template");

    const int64_t n_records = static_cast<int64_t>(records.count);
    if (hits.empty()) {
        j.outcome = withheld_outcome(js.rejected);
        const int32_t reason = j.outcome == WITHHELD_UNPAIRED ? unpaired_reason(js.rejected) : 0;
        ledger.withheld[j.outcome]++;
        if (j.outcome == WITHHELD_UNPAIRED) ledger.unpaired_reason[reason]++;
        ledger.n_records_unplaced += n_records;
        ledger.template_digest += pair_digest(frag_id, name_hash, evidence, n_records, j.outcome, reason, 0);
        return j;
    }
    // Count each reading once before deciding multiplicity. A second placement settles that the multimap option excludes
    // the template
    keep_readings_once(j.hits, include_multimap ? hits.size() : 2, js, resolver, scratch);
    if (!include_multimap && hits.size() > 1) {
        ledger.n_excluded_by_option++;
        ledger.n_records_unplaced += n_records;
        ledger.template_digest += pair_digest(frag_id, name_hash, evidence, n_records, PAIR_EXCLUDED_BY_OPTION, 0, 0);
        j.outcome = PAIR_EXCLUDED_BY_OPTION;
        return j;
    }
    records_used(records, j.hits, js.used);
    const int64_t n_used = std::count(js.used.begin(), js.used.end(), 1);
    j.outcome = hits.size() == 1 ? PAIR_PLACED_UNIQUE : PAIR_PLACED_MULTIMAPPING;
    ++(hits.size() == 1 ? ledger.n_placed_unique : ledger.n_placed_multimapping);
    ledger.n_records_used += n_used;
    ledger.n_records_unused += n_records - n_used;
    ledger.template_digest += pair_digest(frag_id, name_hash, evidence, n_records, j.outcome, 0, n_used);
    return j;
}

void resolve_hit(const Hit& hit, const FragmentResolver& resolver, ResolverScratch& scratch, AssembledFragment& frag,
                 ResolvedFragment& resolved) {
    frag = build_fragment(hit);
    frag.nm = static_cast<int32_t>(pair_nm(hit));
    frag.clip = static_cast<int32_t>(pair_clip(hit));
    resolver.resolve(frag.exons, frag.introns, resolved, scratch);
}

}  // namespace rigel
