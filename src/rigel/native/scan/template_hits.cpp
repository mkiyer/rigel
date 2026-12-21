// template_hits.cpp — a template's hits found by geometry, judged, booked, and a usable hit's fragment resolved.
#include "scan/template_hits.h"

#include <algorithm>
#include <limits>
#include <string>
#include <tuple>

#include "scan/labels.h"

namespace nb = nanobind;

namespace rigel {

void PairLedger::merge_from(const PairLedger& o) {
    n_read_pairs += o.n_read_pairs;
    n_excluded += o.n_excluded;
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

/// Whether two records carry one alignment: one mate, one BAM reference, one strand, one leftmost aligned position and
/// one CIGAR (`canonical_cigar`). STAR repeats a mate's record in every pair alignment that shares it.
bool same_alignment(const ParsedAlignment& x, const ParsedAlignment& y) {
    return x.is_read1() == y.is_read1() && x.tid == y.tid && x.is_reverse() == y.is_reverse() &&
           x.ref_start == y.ref_start && x.cigar == y.cigar;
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

/// One mate's records sorted out: its locations, one per alignment (`same_alignment`); its supplementary records; and
/// its records with no aligned base.
struct MateRecords {
    std::vector<Location> locations;
    std::vector<int32_t> supplementary;
    std::vector<int32_t> no_base;
};

std::array<MateRecords, 2> sort_by_mate(TemplateRecords records) {
    std::array<MateRecords, 2> mates;
    for (int32_t k = 0; k < static_cast<int32_t>(records.count); ++k) {
        const ParsedAlignment& r = records[k];
        if (r.is_read1() == r.is_read2()) {
            throw UnpairedRecordError("record has invalid paired mate flags (must set exactly one of READ1 or READ2)");
        }
        MateRecords& mate = mates[r.is_read1() ? 0 : 1];
        if (r.is_supplementary()) {
            mate.supplementary.push_back(k);
        } else if (r.exons.empty()) {
            mate.no_base.push_back(k);
        } else {
            auto it = std::find_if(mate.locations.begin(), mate.locations.end(),
                                   [&](const Location& l) { return same_alignment(records[l.members.front()], r); });
            if (it == mate.locations.end()) mate.locations.push_back({{k}, -1});
            else it->members.push_back(k);
        }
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
/// supplementary record and none of the mate's records carries SA, since the piece's alignment is then unknown. A
/// supplementary record, or one with no aligned base, is no location: it is written with the mate's primary location,
/// or its first.
void mark_chimeric_and_strays(TemplateRecords records, const MateRecords& mate,
                              std::vector<int32_t>& alias_of) {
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
    if (mate.locations.empty()) return;
    auto primary = std::find_if(mate.locations.begin(), mate.locations.end(),
                                [&](const Location& l) { return !records[l.rep].is_secondary(); });
    const int32_t owner = (primary == mate.locations.end() ? mate.locations.front() : *primary).rep;
    for (int32_t k : mate.supplementary) alias_of[k] = owner;
    for (int32_t k : mate.no_base) alias_of[k] = owner;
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

/// A template's candidate hits, found by geometry alone (the aligner's own pairing, STAR's HI, is not read). Each R1
/// location pairs with each R2 location on the same BAM reference and opposite strand. With one mate unlocated, each
/// location of the other is a one-mate hit (`HIT_MISSING_MATE`). With both mates located but no candidate, keep just
/// one rejected combination. Only its verdict is observable. Follow withheld_outcome and then unpaired_reason.
///
/// For repetitive multimapping templates (`r1.size() * r2.size() > 8`), groups locations by `(tid, strand)` and uses
/// an exact O(M1 + M2) coordinate window on sorted reverse-mate endpoints to count outward (`a >= b`) and guaranteed
/// over-length (`b - r_skips > a + f_skips + max_len` and `r_lo >= max_tx_end(f)`) pairs directly without running
/// `validate_pair` on them. Output hit order, verdicts, and rejected counts are 100% bit-identical to the O(M1*M2)
/// full cross-product.
TemplateHits template_hits(TemplateRecords records, const FragmentResolver& resolver, ResolverScratch& scratch,
                           JudgeScratch& js) {
    TemplateHits out;
    js.skipped_outward = 0;
    js.skipped_length = 0;
    out.alias_of.assign(records.count, -1);
    std::array<MateRecords, 2> mates = sort_by_mate(records);
    for (MateRecords& mate : mates) out.n_nm_conflicting += choose_representatives(records, mate, out.alias_of);
    for (const MateRecords& mate : mates) mark_chimeric_and_strays(records, mate, out.alias_of);

    const std::vector<Location>& r1 = mates[0].locations;
    const std::vector<Location>& r2 = mates[1].locations;
    if (r1.empty() || r2.empty()) {
        for (const Location& l : r1) out.hits.push_back({&records[l.rep], nullptr});
        for (const Location& l : r2) out.hits.push_back({nullptr, &records[l.rep]});
        return out;
    }

    const size_t n1 = r1.size(), n2 = r2.size();
    if (n1 <= 8 && n2 <= 8 && n1 * n2 <= 16) {
        Hit rejected;
        std::tuple<bool, bool, bool> best{};
        for (const Location& l1 : r1) {
            ParsedAlignment& a = records[l1.rep];
            for (const Location& l2 : r2) {
                ParsedAlignment& b = records[l2.rep];
                if (a.tid == b.tid && a.is_reverse() != b.is_reverse()) {
                    out.hits.push_back({&a, &b});
                } else if (out.hits.empty()) {
                    const int32_t v = location_verdict(a, b);
                    const auto rank = std::make_tuple(v == HIT_OFF_INDEX, v == HIT_CHIMERIC, v == HIT_STRAND);
                    if (!rejected.r1 || rank > best) {
                        best = rank;
                        rejected = {&a, &b};
                    }
                }
            }
        }
        if (out.hits.empty()) out.hits.push_back(rejected);
        return out;
    }

    // Group R1 and R2 locations by (tid, is_reverse) so opposite-strand same-tid buckets pair in O(M1 + M2).
    struct LocEntry {
        int32_t tid;
        uint8_t rev;
        size_t orig_idx;
        ParsedAlignment* ptr;
    };
    std::vector<LocEntry> g1(n1), g2(n2);
    for (size_t i = 0; i < n1; ++i) {
        ParsedAlignment* p = &records[r1[i].rep];
        g1[i] = {p->tid, static_cast<uint8_t>(p->is_reverse()), i, p};
    }
    for (size_t j = 0; j < n2; ++j) {
        ParsedAlignment* p = &records[r2[j].rep];
        g2[j] = {p->tid, static_cast<uint8_t>(p->is_reverse()), j, p};
    }
    const auto by_tid_rev = [](const LocEntry& x, const LocEntry& y) noexcept {
        if (x.tid != y.tid) return x.tid < y.tid;
        if (x.rev != y.rev) return x.rev < y.rev;
        return x.orig_idx < y.orig_idx;
    };
    std::sort(g1.begin(), g1.end(), by_tid_rev);
    std::sort(g2.begin(), g2.end(), by_tid_rev);

    struct KeptPair {
        size_t i1, i2;
        ParsedAlignment* r1;
        ParsedAlignment* r2;
    };
    std::vector<KeptPair> kept;
    const int64_t max_len = scratch.policy.max_fragment_length;
    uint64_t total_same_tid_opp_strand = 0;

    auto process_bucket = [&](const LocEntry* f_beg, const LocEntry* f_end, bool f_is_r1,
                              const LocEntry* r_beg, const LocEntry* r_end) {
        const size_t nf = static_cast<size_t>(f_end - f_beg);
        const size_t nr = static_cast<size_t>(r_end - r_beg);
        if (nf == 0 || nr == 0) return;
        total_same_tid_opp_strand += static_cast<uint64_t>(nf) * static_cast<uint64_t>(nr);
        if (total_same_tid_opp_strand > static_cast<uint64_t>(std::numeric_limits<int32_t>::max()))
            throw std::overflow_error("too many candidate hits for one BAM template");

        auto emit_pair = [&](const LocEntry& f, const LocEntry& r) {
            if (f_is_r1) kept.push_back({f.orig_idx, r.orig_idx, f.ptr, r.ptr});
            else kept.push_back({r.orig_idx, f.orig_idx, r.ptr, f.ptr});
        };

        if (nf * nr <= 16) {
            for (size_t i = 0; i < nf; ++i)
                for (size_t j = 0; j < nr; ++j) emit_pair(f_beg[i], r_beg[j]);
            return;
        }

        // Separate any chimeric or off-index locations so location_verdict handles them verbatim.
        std::vector<const LocEntry*> f_ok, f_special, r_ok, r_special;
        f_ok.reserve(nf);
        r_ok.reserve(nr);
        for (size_t i = 0; i < nf; ++i) {
            const ParsedAlignment* p = f_beg[i].ptr;
            if (p->ref_id < 0 || p->chimeric) f_special.push_back(&f_beg[i]);
            else f_ok.push_back(&f_beg[i]);
        }
        for (size_t j = 0; j < nr; ++j) {
            const ParsedAlignment* p = r_beg[j].ptr;
            if (p->ref_id < 0 || p->chimeric) r_special.push_back(&r_beg[j]);
            else r_ok.push_back(&r_beg[j]);
        }
        for (const LocEntry* f : f_special) {
            for (size_t j = 0; j < nr; ++j) emit_pair(*f, r_beg[j]);
        }
        for (const LocEntry* r : r_special) {
            for (const LocEntry* f : f_ok) emit_pair(*f, *r);
        }
        if (f_ok.empty() || r_ok.empty()) return;

        struct RevInfo {
            int64_t b;
            int64_t b_minus_skip;
            int32_t r_lo;
            const LocEntry* entry;
        };
        const size_t mr = r_ok.size();
        std::vector<RevInfo> revs(mr);
        for (size_t j = 0; j < mr; ++j) {
            const ParsedAlignment* p = r_ok[j]->ptr;
            const int64_t b = static_cast<int64_t>(p->exons.back().second) + p->clip_trail;
            const int64_t sk = alignment_skips(*p);
            revs[j] = {b, b - sk, p->exons.front().first, r_ok[j]};
        }
        std::sort(revs.begin(), revs.end(), [](const RevInfo& x, const RevInfo& y) noexcept {
            return x.b < y.b;
        });

        std::vector<int32_t> suf_min_r_lo(mr);
        std::vector<int64_t> suf_min_bms(mr);
        suf_min_r_lo[mr - 1] = revs[mr - 1].r_lo;
        suf_min_bms[mr - 1] = revs[mr - 1].b_minus_skip;
        for (size_t j = mr - 1; j > 0; --j) {
            suf_min_r_lo[j - 1] = std::min(revs[j - 1].r_lo, suf_min_r_lo[j]);
            suf_min_bms[j - 1] = std::min(revs[j - 1].b_minus_skip, suf_min_bms[j]);
        }

        for (const LocEntry* fe : f_ok) {
            const ParsedAlignment* fp = fe->ptr;
            const int64_t a = static_cast<int64_t>(fp->exons.front().first) - fp->clip_lead;
            const int64_t f_skips = alignment_skips(*fp);
            // 1. Exact HIT_OUTWARD: all reverse mates with b <= a.
            const size_t lo_idx = static_cast<size_t>(
                std::upper_bound(revs.begin(), revs.end(), a,
                                 [](int64_t val, const RevInfo& r) noexcept { return val < r.b; }) -
                revs.begin());
            js.skipped_outward += static_cast<int64_t>(lo_idx);
            if (lo_idx == mr) continue;

            // 2. Exact HIT_LENGTH: suffix where every reverse mate has both
            //    b - r_skips > a + f_skips + max_len AND r_lo >= max_tx_end(f).
            const int32_t max_tx_end = resolver.max_overlapping_transcript_end(
                fp->ref_id, fp->exons.front().first, fp->exons.back().second, scratch);
            size_t hi_idx = mr;
            if (max_tx_end != std::numeric_limits<int32_t>::max()) {
                const int64_t len_thresh = a + f_skips + max_len;
                const size_t j1 = static_cast<size_t>(
                    std::upper_bound(suf_min_bms.begin() + static_cast<ptrdiff_t>(lo_idx), suf_min_bms.end(),
                                     len_thresh) -
                    suf_min_bms.begin());
                const size_t j2 = static_cast<size_t>(
                    std::lower_bound(suf_min_r_lo.begin() + static_cast<ptrdiff_t>(lo_idx), suf_min_r_lo.end(),
                                     max_tx_end) -
                    suf_min_r_lo.begin());
                hi_idx = std::max(j1, j2);
            }
            js.skipped_length += static_cast<int64_t>(mr - hi_idx);
            for (size_t j = lo_idx; j < hi_idx; ++j) emit_pair(*fe, *revs[j].entry);
        }
    };

    // Merge-walk g1 and g2 by tid, pairing (tid, 0) with (tid, 1) and (tid, 1) with (tid, 0).
    size_t p1 = 0, p2 = 0;
    while (p1 < n1 && p2 < n2) {
        if (g1[p1].tid < g2[p2].tid) {
            const int32_t t = g1[p1].tid;
            while (p1 < n1 && g1[p1].tid == t) ++p1;
            continue;
        }
        if (g2[p2].tid < g1[p1].tid) {
            const int32_t t = g2[p2].tid;
            while (p2 < n2 && g2[p2].tid == t) ++p2;
            continue;
        }
        const int32_t t = g1[p1].tid;
        const size_t a0 = p1;
        while (p1 < n1 && g1[p1].tid == t && g1[p1].rev == 0) ++p1;
        const size_t a1 = p1;
        while (p1 < n1 && g1[p1].tid == t) ++p1;
        const size_t a2 = p1;

        const size_t b0 = p2;
        while (p2 < n2 && g2[p2].tid == t && g2[p2].rev == 0) ++p2;
        const size_t b1 = p2;
        while (p2 < n2 && g2[p2].tid == t) ++p2;
        const size_t b2 = p2;

        // R1 forward [a0, a1) x R2 reverse [b1, b2)
        process_bucket(g1.data() + a0, g1.data() + a1, true, g2.data() + b1, g2.data() + b2);
        // R2 forward [b0, b1) x R1 reverse [a1, a2)
        process_bucket(g2.data() + b0, g2.data() + b1, false, g1.data() + a1, g1.data() + a2);
    }

    if (total_same_tid_opp_strand == 0) {
        // No same-tid opposite-strand pair exists; keep the single highest-rank rejected pair.
        Hit rejected;
        std::tuple<bool, bool, bool> best{};
        for (const Location& l1 : r1) {
            ParsedAlignment& a = records[l1.rep];
            for (const Location& l2 : r2) {
                ParsedAlignment& b = records[l2.rep];
                const int32_t v = location_verdict(a, b);
                const auto rank = std::make_tuple(v == HIT_OFF_INDEX, v == HIT_CHIMERIC, v == HIT_STRAND);
                if (!rejected.r1 || rank > best) {
                    best = rank;
                    rejected = {&a, &b};
                    if (v == HIT_OFF_INDEX) {
                        out.hits.push_back(rejected);
                        return out;
                    }
                }
            }
        }
        out.hits.push_back(rejected);
        return out;
    }

    // Preserve exact original (r1_idx, r2_idx) hit order.
    std::sort(kept.begin(), kept.end(), [](const KeptPair& x, const KeptPair& y) noexcept {
        return x.i1 != y.i1 ? x.i1 < y.i1 : x.i2 < y.i2;
    });
    out.hits.reserve(kept.size());
    for (const KeptPair& kp : kept) out.hits.push_back({kp.r1, kp.r2});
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
        if (rec)
            for (const auto& sj : rec->sjs) out.push_back({rec->ref_id, sj.start, sj.end, sj.strand});
    sort_unique_junctions(out);
}

/// `HIT_USABLE` when a hit's two mates can be one molecule (`FragmentResolver::validate_pair`), else why not: one mate
/// gives no fragment length (`HIT_MISSING_MATE`), a reference outside the index has no partition (`HIT_OFF_INDEX`), and
/// a mate aligned in pieces is chimeric, which Rigel does not quantify (`HIT_CHIMERIC`). References are told apart by
/// the BAM's ids, since every reference outside the index shares index id -1. ``f`` and ``r`` are set to the forward
/// and reverse mates when the rule judged them. ``without`` asks the rule without the transcripts holding every one
/// of those junctions.
int32_t pair_verdict(const Hit& hit, const std::vector<IntronBlock>& junctions, const FragmentResolver& resolver,
                     ResolverScratch& scratch, const ParsedAlignment*& f, const ParsedAlignment*& r,
                     const std::vector<IntronBlock>* without = nullptr) {
    f = r = nullptr;
    if (!hit.r1 || !hit.r2) return HIT_MISSING_MATE;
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
/// genome: the pair rule's first test (`molecule_as_written`) with no skip, and no transcript to witness a shorter
/// path, since a molecule only a splice makes short enough was spliced.
bool contiguous_molecule(const ParsedAlignment& f, std::pair<int32_t, int32_t> fb, const ParsedAlignment& r,
                         std::pair<int32_t, int32_t> rb, int64_t max_len) {
    static const std::vector<std::pair<int32_t, int32_t>> no_skips;
    const int64_t length = molecule_as_written(static_cast<int64_t>(fb.first) - f.clip_lead, fb.second, rb.first,
                                               static_cast<int64_t>(rb.second) + r.clip_trail, no_skips)
                               .length;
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
    if (!hit.r1 || !hit.r2 || (hit.r1->sjs.empty() && hit.r2->sjs.empty())) return;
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

/// Whether every transcript that pairs ``twin`` also pairs ``g``: holds its junctions, as their motifs match them, and
/// overlaps both its mates (`FragmentResolver::pair_holders`).
bool pairs_within(const Hit& twin, const Hit& g, const FragmentResolver& resolver, ResolverScratch& scratch,
                  JudgeScratch& js) {
    const auto pairing = [&](const Hit& h, std::vector<int32_t>& out) {
        observed_junctions(h, js.junctions);
        resolver.pair_holders(js.junctions, h.r1->exons.front().first, h.r1->exons.back().second,
                              h.r2->exons.front().first, h.r2->exons.back().second, scratch, out);
    };
    pairing(g, js.holders);
    pairing(twin, js.twin_holders);
    return std::includes(js.holders.begin(), js.holders.end(), js.twin_holders.begin(), js.twin_holders.end());
}

/// Whether ``g``, a spliced hit not read unspliced, keeps out ``twin``: the same read pair with a mate, or both,
/// stopped short of junctions ``g`` crosses (`stops_short_of`). The twin claims such a junction when its other mate
/// crosses it. It is kept out when it claims every one and every transcript that pairs it pairs ``g`` too (a motif
/// strand ``g``'s records name and the twin's do not would otherwise lose a transcript on the other strand), or else
/// when no transcript pairs it but those that pair ``g``'s splice, holding every junction of ``g`` on the strand its
/// records name, by the pair rule as it reads without any microhomology (`pair_verdict` without them): the twin is
/// then ``g``'s splice, paired only by ``g``'s transcripts or only through a microhomology, and no transcript loses
/// the read. Setting aside every transcript that holds the junctions the twin does not claim would drop, too, a
/// transcript on the strand ``g``'s records exclude, which pairs the twin through the junction it claims. A twin that
/// is one molecule as written, or that another transcript pairs, is a reading of its own: both hits stay as the
/// aligner wrote them, for the EM to weigh by their sequence and their transcripts. Two mates that meet across an
/// intron within its microhomology are such a molecule: base for base the spliced reads, yet the whole intron's.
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
            for (const SJCigarEntry& sj : m->sjs) claimed |= sj.start == j.start && sj.end == j.end;
        claims_every_one &= claimed;
    }
    if (claims_every_one) return pairs_within(twin, g, resolver, scratch, js);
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

// Called only after the pair rule has found both mates. Sum in a wide type before
// testing the fragment buffer's limits, including two NM tags near INT32_MAX.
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
/// proven splices of different junctions are two placements, and both stay. A template with no spliced hit has
/// nothing to collapse.
void keep_readings_once(TemplateHits& th, JudgeScratch& js, const FragmentResolver& resolver,
                        ResolverScratch& scratch) {
    std::vector<int32_t>& verdicts = js.verdicts;
    const size_t n = th.hits.size();
    const auto paired = [&](size_t h) { return verdicts[h] == HIT_USABLE && th.hits[h].r1 && th.hits[h].r2; };
    size_t n_paired = 0;
    bool any_spliced = false;
    for (size_t h = 0; h < n; ++h) {
        if (!paired(h)) continue;
        ++n_paired;
        any_spliced |= !th.hits[h].r1->sjs.empty() || !th.hits[h].r2->sjs.empty();
    }
    if (n_paired < 2 || !any_spliced) return;

    std::vector<HitReadings>& rd = js.readings;
    rd.assign(n, HitReadings{});
    std::vector<size_t>& order = js.order;
    order.clear();
    for (size_t h = 0; h < n; ++h) {
        if (!paired(h)) continue;
        const Hit& x = th.hits[h];
        HitReadings& y = rd[h];
        for (int m = 0; m < 2; ++m) y.n_ways[m] = unspliced_readings(m ? *x.r2 : *x.r1, resolver, y.ways[m]);
        const int64_t crossings = static_cast<int64_t>(x.r1->sjs.size() + x.r2->sjs.size());
        y.spliced = crossings > 0;
        y.proven = y.spliced && !x.unspliced;
        y.rank = std::make_tuple(y.proven ? 0 : 1, x.unspliced ? 1 : 0, y.proven ? -crossings : 0,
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
        if (!rd[g].spliced && !rd[h].spliced) return false;
        if (rd[g].proven && rd[h].proven) return false;
        for (int m = 0; m < 2; ++m) {
            const ParsedAlignment* a = m ? th.hits[g].r2 : th.hits[g].r1;
            const ParsedAlignment* b = m ? th.hits[h].r2 : th.hits[h].r1;
            if (a->tid != b->tid || a->is_reverse() != b->is_reverse()) return false;
            bool shared = false;
            for (int32_t i = 0; i < rd[g].n_ways[m] && !shared; ++i)
                for (int32_t j = 0; j < rd[h].n_ways[m] && !shared; ++j) shared = rd[g].ways[m][i] == rd[h].ways[m][j];
            if (!shared && !rd[g].spliced && th.hits[h].rescued)
                shared = clipped_copy(*a, *b, th.hits[h].blocks[m]);
            if (!shared) return false;
        }
        return true;
    };
    std::vector<char>& drop = js.dropped;
    drop.assign(n, 0);
    std::vector<size_t>& kept = js.kept;
    kept.clear();
    for (const size_t h : order) {
        bool out = false;
        for (size_t i = 0; i < kept.size() && !out; ++i) {
            const size_t g = kept[i];
            out = (!rd[g].proven && !rd[h].proven && alike(g, h)) ||
                  (rd[g].proven && !th.hits[h].unspliced &&
                   keeps_twin_out(th.hits[g], th.hits[h], resolver, scratch, js));
        }
        if (out) drop[h] = 1;
        else kept.push_back(h);
    }
    size_t n_kept = 0;
    for (size_t h = 0; h < n; ++h) {
        if (drop[h]) continue;
        th.hits[n_kept] = th.hits[h];
        verdicts[n_kept++] = verdicts[h];
    }
    th.hits.resize(n_kept);
    verdicts.resize(n_kept);
}

/// Why a template with no usable hit is withheld, by precedence: off the index, else chimeric, else an unannotated
/// splice, else unpaired (as is a template with no hit); WITHHELD_NONE when one is usable.
int32_t withheld_outcome(const std::vector<int32_t>& verdicts) {
    bool usable = false, off_index = false, chimeric = false, unannotated_splice = false;
    for (int32_t v : verdicts) {
        usable |= v == HIT_USABLE;
        off_index |= v == HIT_OFF_INDEX;
        chimeric |= v == HIT_CHIMERIC;
        unannotated_splice |= is_unannotated_splice(v);
    }
    if (usable) return WITHHELD_NONE;
    if (off_index) return WITHHELD_OFF_INDEX;
    if (chimeric) return WITHHELD_CHIMERIC;
    return unannotated_splice ? WITHHELD_UNANNOTATED_SPLICE : WITHHELD_UNPAIRED;
}

/// Why an unpaired template's mates are not one molecule: the furthest check of the pair rule any of its hits reached,
/// in the order the rule asks them, `HIT_MISSING_MATE` < `HIT_REFERENCE` < `HIT_STRAND` < `HIT_OUTWARD` < `HIT_LENGTH` < `HIT_OVERSIZED`.
/// A template with no hit at all has no mate.
int32_t unpaired_reason(const std::vector<int32_t>& verdicts) {
    static_assert(HIT_REFERENCE < HIT_STRAND && HIT_STRAND < HIT_OUTWARD && HIT_OUTWARD < HIT_LENGTH &&
                      HIT_LENGTH < HIT_OVERSIZED,
                  "the pair rule's checks are numbered in the order it asks them");
    int32_t reason = HIT_MISSING_MATE;
    for (int32_t v : verdicts)
        if (v != HIT_MISSING_MATE && (reason == HIT_MISSING_MATE || v > reason)) reason = v;
    return reason;
}

/// Which records of a template are used, ``used[k]`` 1: those whose alignment is a location of a usable hit, an alias
/// of the location included. A supplementary record, or one with no aligned base, joins no hit, so it is never used.
void records_used(TemplateRecords records, const TemplateHits& th,
                  const std::vector<int32_t>& verdicts, std::vector<char>& used) {
    used.assign(records.count, 0);
    for (size_t h = 0; h < th.hits.size(); ++h) {
        if (verdicts[h] != HIT_USABLE) continue;
        for (const ParsedAlignment* r : {th.hits[h].r1, th.hits[h].r2})
            if (r) used[r - records.first] = 1;
    }
    for (size_t k = 0; k < records.count; ++k)
        if (th.alias_of[k] >= 0)
            used[k] = records[k].is_supplementary() || records[k].exons.empty() ? 0 : used[th.alias_of[k]];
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
        if (!rec) continue;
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
    if (j.hits.hits.size() > static_cast<size_t>(std::numeric_limits<int32_t>::max()))
        throw std::overflow_error("too many candidate hits for one BAM template");
    js.verdicts.clear();
    for (Hit& hit : j.hits.hits) {
        int32_t verdict = hit_verdict(hit, resolver, scratch, js.junctions);
        // Both verdicts passed the pair rule and every observed junction is known. A contiguous
        // molecule needs no transcript spanning the mates, even at the end of a gene. Try it
        // before withholding a template whose only hit failed the annotated-path rule.
        if (verdict == HIT_USABLE || verdict == HIT_UNSUPPORTED) {
            read_unspliced_if_unevidenced(hit, resolver, scratch.policy.max_fragment_length);
            if (hit.unspliced) {
                hit.rescued = verdict == HIT_UNSUPPORTED;
                verdict = HIT_USABLE;
            }
        }
        if (verdict == HIT_USABLE && !fits_fragment_buffer(hit)) verdict = HIT_OVERSIZED;
        js.verdicts.push_back(verdict);
    }

    const int64_t n_records = static_cast<int64_t>(records.count);
    const int32_t withheld = withheld_outcome(js.verdicts);
    if (withheld != WITHHELD_NONE) {
        int32_t reason = withheld == WITHHELD_UNPAIRED ? unpaired_reason(js.verdicts) : 0;
        if (withheld == WITHHELD_UNPAIRED) {
            if (js.skipped_outward > 0 && (reason == HIT_MISSING_MATE || HIT_OUTWARD > reason))
                reason = HIT_OUTWARD;
            if (js.skipped_length > 0 && (reason == HIT_MISSING_MATE || HIT_LENGTH > reason))
                reason = HIT_LENGTH;
        }
        ledger.withheld[withheld]++;
        if (withheld == WITHHELD_UNPAIRED) ledger.unpaired_reason[reason]++;
        ledger.n_records_unplaced += n_records;
        ledger.template_digest += pair_digest(frag_id, name_hash, evidence, n_records, withheld, reason, 0);
        j.outcome = withheld;
        return j;
    }
    // Count each reading once before deciding multiplicity.
    keep_readings_once(j.hits, js, resolver, scratch);
    // The multimap option excludes a template with more than one usable hit, its multiplicity
    j.n_usable = static_cast<int32_t>(std::count(js.verdicts.begin(), js.verdicts.end(), HIT_USABLE));
    if (!include_multimap && j.n_usable > 1) {
        ledger.n_excluded_by_option++;
        ledger.n_records_unplaced += n_records;
        ledger.template_digest += pair_digest(frag_id, name_hash, evidence, n_records, PAIR_EXCLUDED_BY_OPTION, 0, 0);
        j.outcome = PAIR_EXCLUDED_BY_OPTION;
        return j;
    }
    records_used(records, j.hits, js.verdicts, js.used);
    const int64_t n_used = std::count(js.used.begin(), js.used.end(), 1);
    j.outcome = j.n_usable == 1 ? PAIR_PLACED_UNIQUE : PAIR_PLACED_MULTIMAPPING;
    ++(j.n_usable == 1 ? ledger.n_placed_unique : ledger.n_placed_multimapping);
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
