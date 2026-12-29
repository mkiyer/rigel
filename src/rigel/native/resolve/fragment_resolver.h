// fragment_resolver.h — FragmentResolver: the annotation as the scan reads it. Built once from the index; then, per
// hit, the pair rule (are the two mates one molecule?) and the resolution (which transcripts could the fragment be
// from, what are its lengths on them, and what could its unsequenced gaps hold?).
#pragma once

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

extern "C" {
#include "cgranges.h"
}

#include "fragment_blocks.h"
#include "resolve/resolved_fragment.h"
#include "resolve/resolver_scratch.h"

namespace rigel {

/// A pair read as one molecule along the genome, as written: [lo, hi) and its length (`molecule_as_written`).
struct MoleculeAsWritten {
    int64_t lo = 0;
    int64_t hi = 0;
    int64_t length = -1;  // -1 when the mates face outward
};

/// The pair rule's first test (`FragmentResolver::validate_pair`): a forward mate starting at ``a`` (its 5' soft clip
/// walked back) and ending at ``f_end``, and a reverse mate starting at ``r_start`` and ending at ``b`` (its 5' soft
/// clip walked forward), read as one molecule along the genome. The molecule is [lo, hi), from the lower of a and
/// r_start to the higher of b and f_end, and its length is that less the union of ``skips`` (sorted: each mate's
/// holes between consecutive blocks) inside it; when a >= b the mates face outward and are no molecule.
MoleculeAsWritten molecule_as_written(int64_t a, int64_t f_end, int64_t r_start, int64_t b,
                                      const std::vector<std::pair<int32_t, int32_t>>& skips);

/// A borrowed numeric column for a single builder call. The resolver owns
/// its persistent tables, never a pointer into the caller's arrays.
template <class T>
class IndexColumn {
public:
    IndexColumn(const T* data, size_t size) : data_(data), size_(size) {}
    IndexColumn(const std::vector<T>& v) : IndexColumn(v.data(), v.size()) {}

    size_t size() const noexcept { return size_; }
    bool empty() const noexcept { return size_ == 0; }
    T operator[](size_t i) const noexcept { return data_[i]; }
    T back() const noexcept { return data_[size_ - 1]; }
    const T* begin() const noexcept { return data_; }
    const T* end() const noexcept { return empty() ? data_ : data_ + size_; }
    std::vector<T> copy() const {
        if (empty()) return {};
        return std::vector<T>(begin(), end());
    }

private:
    const T* data_;
    size_t size_;
};

class FragmentResolver {
public:
    FragmentResolver() = default;
    ~FragmentResolver() {
        if (cr_) cr_destroy(cr_);
    }
    FragmentResolver(const FragmentResolver&) = delete;
    FragmentResolver& operator=(const FragmentResolver&) = delete;

    // ── the index, built once at load ──────────────────────────────────────────────────────────────────────────

    /// The reference-ID space, in canonical order (index.ref_names), so the resolver's ref ids match
    /// index.ref_name_to_id, the space t_df, region_df, RegionArrays and the calibration accumulator partition use.
    /// Call it first: the builders below name only references it installed, and a BAM reference it did not install
    /// maps to -1, outside the index.
    void set_ref_names(const std::vector<std::string>& ref_names);

    /// The overlap index over the collapsed intervals: each interval's type (`ITYPE_*`) and its transcripts, CSR.
    /// An interval on a reference `set_ref_names` did not install is an index defect, and throws.
    void build_overlap_index(const std::vector<std::string>& refs, IndexColumn<int32_t> starts,
                             IndexColumn<int32_t> ends, IndexColumn<int32_t> iv_types,
                             IndexColumn<int32_t> tset_data, IndexColumn<int32_t> tset_offsets);

    /// The annotated junctions, keyed by (ref, start, end, strand), each with the transcripts holding it, CSR, and its
    /// microhomology and agreement on either side (`rigel.index.junction_microhomology`). A junction on a reference
    /// `set_ref_names` did not install is an index defect, and throws.
    void build_sj_map(const std::vector<std::string>& refs, IndexColumn<int32_t> starts,
                      IndexColumn<int32_t> ends, IndexColumn<int32_t> strands,
                      IndexColumn<int32_t> tset_data, IndexColumn<int32_t> tset_offsets,
                      IndexColumn<int32_t> microhomology_left,
                      IndexColumn<int32_t> microhomology_right,
                      IndexColumn<uint32_t> agreement_left, IndexColumn<uint32_t> agreement_right);

    /// Each transcript's exons, CSR: its introns, for its path through a fragment's gaps and its length.
    void build_exon_index(IndexColumn<int32_t> offsets, IndexColumn<int32_t> starts,
                          IndexColumn<int32_t> ends);

    /// The transcript count, which sizes each scan worker's scratch.
    void set_metadata(int32_t n_transcripts);

    /// Each transcript's strand, looked up directly.
    void set_transcript_strands(IndexColumn<int32_t> t_strand) { t_strand_arr_ = t_strand.copy(); }

    /// Each transcript's synthetic nascent span (-1 = none). The spans stay out of the overlap index: `resolve` adds
    /// each annotated candidate's span to the fragment's candidates.
    void set_nascent_parent_index(IndexColumn<int32_t> nascent_parent);

    // ── what the scan reads ────────────────────────────────────────────────────────────────────────────────────

    /// The index's id of a reference name, or -1 for a reference outside the index.
    int32_t ref_id(const char* name) const;
    int32_t n_transcripts() const { return n_transcripts_; }
    /// Transcript t's strand, STRAND_NONE for an index the strand table does not hold.
    int32_t transcript_strand(int32_t t) const;

    /// An annotated intron's microhomology, (left, right): the bases exon 1's end shares with the intron's end, and the
    /// intron's start with exon 2's start, each held below the intron's length. A block beyond the junction within it
    /// is, base for base, also the block read contiguously, so it proves no splice. A junction with no definite strand
    /// matches either; (0, 0) for one the index does not hold.
    std::pair<int32_t, int32_t> microhomology(int32_t ref_id, int32_t start, int32_t end, int32_t strand) const;

    /// How many bases of an aligned block [start, end) are the annotated ``intron``'s own: those inside it that the exon
    /// across the junction does not share, or all of them for a block that spans the intron or lies inside it.
    int32_t intronic_bases(const IntronBlock& intron, int32_t start, int32_t end) const;

    // ── the pair rule: two mates are one molecule, or why not ─────────────────────────────────────────────────

    /// Whether the forward mate ``f`` and the reverse mate ``r`` on ``ref_id`` can be one molecule: `HIT_USABLE`,
    /// `HIT_OUTWARD` or `HIT_LENGTH` (the caller has checked the reference and the strands).
    ///
    /// Walking the forward mate's 5' soft clip back and the reverse mate's forward gives the 5' ends a and b, which
    /// must face each other (a < b). The molecule is [lo, hi), from the lower of a and the reverse mate's first aligned
    /// base to the higher of b and the forward mate's last (a 5'-trimmed read starts inside its molecule, and its mate
    /// may run past it). Its length, [lo, hi) less every observed skip of either mate, must lie in
    /// [1, max_fragment_length]. Failing that, one annotated transcript that overlaps both mates and holds every
    /// observed junction (`pair_holders`) may support a shorter path: its other introns in the stretches neither mate
    /// aligned are cut, and it supports none when it contradicts the blocks (`transcript_contradicts_blocks`). One
    /// transcript supplies both the observed junctions and the implied introns, so introns from two transcripts never
    /// combine into one path.
    ///
    /// With ``without`` (junctions, sorted and unique), every base inside an intron counts as its own, shared by the
    /// exon across or not, and a transcript that holds every one of those junctions supports no path: whether the mates
    /// can be one molecule that splices them not.
    int32_t validate_pair(int32_t ref_id, const PairMate& f, const PairMate& r,
                          const std::vector<IntronBlock>& junctions, ResolverScratch& scratch,
                          const std::vector<IntronBlock>* without = nullptr) const;

    /// The transcripts that explain a pair, into ``holders``: each holds every junction in ``junctions``
    /// (`junction_holders`) and overlaps both mates' aligned spans, [f_lo, f_hi) and [r_lo, r_hi). `HIT_USABLE` when
    /// there are any; otherwise `junction_holders`' reason, or `HIT_UNSUPPORTED` when every holder misses a mate.
    int32_t pair_holders(const std::vector<IntronBlock>& junctions, int32_t f_lo, int32_t f_hi, int32_t r_lo,
                         int32_t r_hi, ResolverScratch& scratch, std::vector<int32_t>& holders) const;

    /// Maximum genomic end of any annotated transcript overlapping [start, end) on `ref_id`.
    /// Returns INT32_MIN when no transcript overlaps (so no pair with a downstream mate can share a transcript),
    /// or INT32_MAX when no interval index is installed.
    int32_t max_overlapping_transcript_end(int32_t ref_id, int32_t start, int32_t end, ResolverScratch& scratch) const;

    // ── resolution ─────────────────────────────────────────────────────────────────────────────────────────────

    /// Resolve one fragment into ``out``: its candidate transcripts (a candidate need not be compatible with the
    /// alignment: the merge falls back to a union when the per-block sets share no transcript), each one's length and
    /// exonic bases, its splice type and strands, and every explanation of its unsequenced gaps. ``exons`` is
    /// non-empty; ``introns`` are its observed junctions as `sort_unique_junctions` leaves them, every one held by one
    /// annotated transcript (the scan's annotated-path rule); ``nm`` its reads' mismatches. Sets every field of ``out``
    /// but the hit's own (num_hits, nm, clip).
    void resolve(const std::vector<ExonBlock>& exons, const std::vector<IntronBlock>& introns, int32_t nm,
                 ResolvedFragment& out, ResolverScratch& scratch) const;

private:
    /// Transcript t's introns: `n` (start, end) pairs, the gaps between its consecutive exons, and those exons. None
    /// for a transcript the exon index does not hold, or one with a single exon.
    struct TranscriptIntrons {
        const int32_t* starts;  // intron i's start, exon i's end
        const int32_t* ends;    // intron i's end, exon i + 1's start
        int32_t n;
        const int32_t* exon_starts;  // exon i's start, for i <= n
        const int32_t* exon_ends;    // exon i's end

        /// Whether gap i between two exons is an intron. One holds its two splice sites, of two bases each. An
        /// annotation writes a frameshift as a shorter gap, and the RNA holds its bases.
        bool is_intron(int32_t i) const { return ends[i] - starts[i] >= 4; }
        /// The length of the exon before intron i, and of the one after it.
        int32_t exon_before(int32_t i) const { return starts[i] - exon_starts[i]; }
        int32_t exon_after(int32_t i) const { return exon_ends[i + 1] - ends[i]; }
    };

    /// The id `set_ref_names` gave a reference a builder names; throws for one it did not install.
    int32_t installed_ref_id(const std::string& ref, const char* builder) const;
    bool in_exon_index(int32_t t) const { return t >= 0 && static_cast<size_t>(t) + 1 < exon_offsets_.size(); }
    TranscriptIntrons introns_of(int32_t t) const;

    /// How an aligned block enters one of a transcript's introns (`intron_entry`): ``depth``, the bases it reaches in
    /// from one of the transcript's exons, 0 when it reaches in from neither (it spans the intron, or lies inside it);
    /// ``across``, the length of the transcript's exon across the junction; and that side's run of shared bases, as the
    /// index stores it, and its agreement. The transcript's molecule is spliced there, so for it the entered bases are
    /// the exon's across, as far as that exon reaches: past it the molecule has ended, or spliced again, and those
    /// bases are not compared with anything.
    struct IntronEntry {
        int32_t depth = 0;
        int32_t across = 0;
        int32_t run = 0;
        uint32_t agreement = 0;

        /// The entered bases that are the exon across's: as many as it has.
        int32_t exonic() const { return depth < across ? depth : across; }
        /// The exonic entered bases the exon across does not share, each a mismatch of the read against the
        /// transcript: read off the agreement for the bases it holds, and past them each base the run does not reach.
        int32_t mismatches() const;
    };
    /// How block [bs, be) enters ``intron`` (`IntronEntry`), the exon across taken to reach as far as the block does.
    IntronEntry intron_entry(const IntronBlock& intron, int32_t bs, int32_t be) const;
    /// How it enters intron ``i`` of transcript ``t``; ``in`` is `introns_of(t)`.
    IntronEntry intron_entry(int32_t t, int32_t ref_id, const TranscriptIntrons& in, int32_t i, int32_t bs,
                             int32_t be) const;
    /// How many bases of block [bs, be) are the own ones of intron ``i`` of ``t``: those inside it that the exon across
    /// does not share, or does not reach; without ``microhomology``, all inside it.
    int32_t intronic_bases(int32_t t, int32_t ref_id, const TranscriptIntrons& in, int32_t i, int32_t bs, int32_t be,
                           bool microhomology) const;
    /// Does transcript ``t`` contradict the alignment? True when a block holds more of one of its introns' own bases
    /// (`intronic_bases`) than the reads have mismatches, ``nm``: the molecule cannot have spliced them out.
    bool transcript_contradicts_blocks(int32_t t, int32_t ref_id,
                                       const std::vector<std::pair<int32_t, int32_t>>& blocks, int64_t nm,
                                       bool microhomology = true) const;
    /// Append every intron of ``t`` that overlaps ``gap``, in genomic order, with ``strand``, but one of whose own bases
    /// the ``blocks`` hold more than ``nm``.
    void collect_transcript_introns_in_gap(int32_t t, const GapBlock& gap,
                                           const std::vector<std::pair<int32_t, int32_t>>& blocks, int64_t nm,
                                           int32_t strand, std::vector<IntronBlock>& out,
                                           bool microhomology = true) const;
    /// Whether transcript ``t``'s span overlaps both [f_lo, f_hi) and [r_lo, r_hi).
    bool overlaps_both(int32_t t, int32_t f_lo, int32_t f_hi, int32_t r_lo, int32_t r_hi) const;
    void retain_overlapping_both(std::vector<int32_t>& ts, int32_t f_lo, int32_t f_hi, int32_t r_lo,
                                 int32_t r_hi) const;
    /// Every annotated transcript whose span overlaps [start, end) on ``ref_id``, sorted and unique.
    void transcripts_overlapping(int32_t ref_id, int32_t start, int32_t end, ResolverScratch& scratch,
                                 std::vector<int32_t>& out) const;

    /// The transcripts holding one junction, sorted and unique; a junction with no definite strand matches either.
    void sj_lookup_into(int32_t ref_id, int32_t start, int32_t end, int32_t strand, std::vector<int32_t>& out) const;
    int32_t junction_holders(const std::vector<IntronBlock>& junctions, ResolverScratch& scratch,
                             std::vector<int32_t>& holders) const;

    // The steps of `resolve`, in order
    void query_blocks(const std::vector<ExonBlock>& exons, ResolvedFragment& out, ResolverScratch& scratch) const;
    void add_nascent_spans(const std::vector<ExonBlock>& exons, ResolverScratch& scratch) const;
    void read_junctions(const std::vector<IntronBlock>& introns, ResolvedFragment& out,
                        ResolverScratch& scratch) const;
    void choose_candidates(bool spliced, ResolvedFragment& out, ResolverScratch& scratch) const;
    void candidate_exon_bp(const std::vector<ExonBlock>& exons, ResolvedFragment& out,
                           ResolverScratch& scratch) const;
    bool candidates_on_both_strands(const std::vector<int32_t>& candidates) const;
    void enumerate_gap_hypotheses(const std::vector<ExonBlock>& exons, std::pair<int32_t, int32_t> extent,
                                  const std::vector<IntronBlock>& observed_introns, int32_t nm, bool certified_rna,
                                  ResolvedFragment& out, ResolverScratch& scratch) const;
    void unsequenced_gaps(const std::vector<ExonBlock>& exons, const std::vector<IntronBlock>& observed_introns,
                          ResolverScratch& scratch) const;

    // The overlap index: cgranges over the collapsed intervals, each with its type and transcripts (CSR)
    cgranges_t* cr_ = nullptr;
    std::vector<int8_t> iv_type_;
    std::vector<int32_t> t_set_data_;
    std::vector<int32_t> t_set_offsets_;

    // The annotated junctions: each key's slice of sj_map_data_, and its run of shared bases and agreement on either
    // side, as the index stores them
    struct SJEntry {
        int32_t offset;
        int32_t count;
        int32_t run_left;
        int32_t run_right;
        uint32_t agreement_left;
        uint32_t agreement_right;
    };
    const SJEntry* sj_entry(int32_t ref_id, int32_t start, int32_t end, int32_t strand) const;
    /// The junction as `sj_lookup_into` matches it: on its strand, or with no definite strand on either; null when
    /// the index does not hold it.
    const SJEntry* junction(int32_t ref_id, int32_t start, int32_t end, int32_t strand) const;
    std::unordered_map<SJKey, SJEntry, SJKeyHash> sj_map_;
    std::vector<int32_t> sj_map_data_;

    int32_t n_transcripts_ = 0;
    bool metadata_set_ = false;
    std::vector<int32_t> t_strand_arr_;
    std::vector<int32_t> nascent_parent_;

    // Each transcript's exons, CSR: [n_transcripts + 1] offsets into the genomic starts and ends
    std::vector<int32_t> exon_offsets_;
    std::vector<int32_t> exon_starts_;
    std::vector<int32_t> exon_ends_;

    std::unordered_map<std::string, int32_t> ref_to_id_;
    std::vector<std::string> id_to_ref_;
};

}  // namespace rigel
