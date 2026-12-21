// deferred_fragments.h — the bank of fragments held whole for the second pass, as flat CSR arrays in a canonical order.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "calibration/offered_fragment.h"

namespace rigel::accumulator {

/// Fragments held whole for the second pass: more than one surviving explanation of the gap, or of which placement
/// the molecule took. The fragment is stored, not its consequences; the drain replays it through
/// `Accumulator::deposit`, so there is one deposit path.
///
/// Records hold placements, placements hold observed introns and hypotheses, hypotheses hold implied introns: four
/// cumulative offset arrays starting at 0 (an empty queue is `{0}`). The append order depends on the worker count,
/// so the export sorts by content (`canonicalise`). Preserve the widths of OfferedFragment and IntronBlock.
/// Coordinates of the whole fragment and CSR offsets can exceed int32. Only the slice exported to Python
/// widens the remaining columns to the specification's common int64 dtype.
struct DeferredFragments {
    /// Records -> placements. A record is one fragment: a gap-held unique mapper holds one placement, a
    /// multimapping fragment one per admitted alignment, each on its own reference.
    std::vector<std::int64_t> placement_offsets{0};
    std::vector<std::int32_t> ref;                         // which reference: the drain needs the region_bound axis
    std::vector<std::int64_t> start, end;                  // the clipped extent
    std::vector<std::int32_t> align_strand, sj_strand;
    std::vector<std::int64_t> observed_intron_offsets{0};  // in pairs, into observed_introns
    std::vector<std::int32_t> observed_introns;            // flat (start, end)
    std::vector<std::int64_t> hypothesis_offsets{0};       // into the per-hypothesis arrays below
    std::vector<std::int32_t> hypothesis_sj_strand;
    std::vector<std::int64_t> hypothesis_intron_offsets{0};
    std::vector<std::int32_t> hypothesis_introns;
    std::vector<std::int32_t> nm, clip;                    // the hit's sequence, per placement; never deposited

    std::size_t n_records()    const noexcept { return placement_offsets.size() - 1; }
    std::size_t n_placements() const noexcept { return start.size(); }
    std::size_t n_hypotheses(std::size_t p) const noexcept {
        return static_cast<std::size_t>(hypothesis_offsets[p + 1] - hypothesis_offsets[p]);
    }

    /// Append one placement, clipped to `start`/`end`, to the record being built; `close_record` ends it. Every
    /// hypothesis is kept, even one the length filter removed: the second pass re-scores with a length law the
    /// first pass lacked.
    void append_placement(const OfferedFragment& fragment, std::int32_t ref_id, std::int64_t start,
                          std::int64_t end);
    void close_record() { placement_offsets.push_back(static_cast<std::int64_t>(start.size())); }

    /// One fragment held on its gap: one placement, one record.
    void append(const OfferedFragment& fragment, std::int32_t ref_id, std::int64_t clip_start,
                std::int64_t clip_end) {
        append_placement(fragment, ref_id, clip_start, clip_end);
        close_record();
    }

    /// Copy placement `p` of `from` onto the record being built here: every per-placement array, for the canonical
    /// sort and the set's offer.
    void copy_placement(const DeferredFragments& from, std::size_t p);

    /// Rebuild placement `p`'s offered fragment with its hypotheses `[h0, h1)` (indices local to the placement)
    /// into `storage`, which owns every span the result points into.
    const OfferedFragment& offered_of(std::size_t p, std::size_t h0, std::size_t h1,
                                      OfferedStorage& storage) const;

    /// The deposit-content key between two placements of this bank: the specification's
    /// `(ref, start, end, align_strand, sj_strand, observed_introns, hypotheses)`, compared as Python compares
    /// tuples (a prefix sorts first). Returns -1, 0 or 1; placements equal here deposit identically.
    int compare_placements(std::size_t a, std::size_t b) const noexcept;
    /// `compare_placements` across two banks: placement `a` of `A` against placement `b` of `B`.
    static int compare_placements(const DeferredFragments& A, std::size_t a, const DeferredFragments& B,
                                  std::size_t b) noexcept;
    /// The canonical order between record `ra` of `A` and record `rb` of `B`: the sequence of their placements'
    /// `compare_placements` keys, a prefix sorting first, then their (nm, clip). Records that tie on both are
    /// identical, so the order is total.
    static bool record_less(const DeferredFragments& A, std::size_t ra, const DeferredFragments& B,
                            std::size_t rb) noexcept;

    /// Copy record `r` of `from`, every placement, onto this bank as one record.
    void copy_record(const DeferredFragments& from, std::size_t r);

    /// Release every array's spare capacity.
    void shrink_to_fit();

    /// Forget every record, keeping the capacity (the set's per-fragment scratch).
    void clear();

    /// Concatenate `other`, shifting its offsets. The order is not canonical until `canonicalise` runs.
    void merge_from(const DeferredFragments& other);

    /// Reorder the records into the specification's canonical order (`record_less`). Idempotent: the export calls
    /// it on banks already sorted.
    void canonicalise();

private:
    // Visit the same column of one or more banks. Keep column operations
    // such as reserve and append together even with two element widths.
    template <class Fn, class... Banks>
    static void each_value(Fn visit, Banks&... b) {
        visit(b.ref...);
        visit(b.start...);
        visit(b.end...);
        visit(b.align_strand...);
        visit(b.sj_strand...);
        visit(b.observed_introns...);
        visit(b.hypothesis_sj_strand...);
        visit(b.hypothesis_introns...);
        visit(b.nm...);
        visit(b.clip...);
    }
    template <class Bank>
    static auto offset_arrays(Bank& b) noexcept {
        return std::array{&b.placement_offsets, &b.observed_intron_offsets, &b.hypothesis_offsets,
                          &b.hypothesis_intron_offsets};
    }
};

/// The scan's held records as its workers wrote them, read in canonical order without being merged into one bank.
///
/// `parts` are the banks the scan's accumulator sets filled, taken whole; `order` is the canonical sequence of
/// (part, record), so `slice(r0, r1)` copies out exactly the records a merged, `canonicalise`d bank would hold at
/// [r0, r1). A deep library's side buffer is then held once, not once per merge, sort and export, and the second
/// pass reads it a slice at a time.
class DeferredBank {
public:
    DeferredBank() = default;
    /// Take `parts` and order their records canonically using up to `n_threads` threads.
    explicit DeferredBank(std::vector<DeferredFragments> parts, int n_threads = 1);

    std::size_t n_records() const noexcept { return order_.size(); }
    std::size_t n_placements() const noexcept { return n_placements_; }
    std::size_t n_hypotheses() const noexcept { return n_hypotheses_; }
    /// The records held on two or more placements, which `qc.deferred_multiple_placements` counts.
    std::size_t n_multi_placement() const noexcept { return n_multi_placement_; }

    /// Records [r0, r1) of the canonical order as one bank, offsets from 0.
    DeferredFragments slice(std::size_t r0, std::size_t r1) const;

private:
    // A record is (part, index) packed into one word: the part in the high bits, the record in the low ones. A scan
    // hands over a part per worker per reference holding held records, so a genome of thousands of contigs read by
    // tens of workers can pass 2^16 parts; 24 bits address 16.7 M parts, and the 40 left 1.1e12 records in one part,
    // beyond any library. The constructor refuses either overflow.
    static constexpr int kRecordBits = 40;
    std::vector<DeferredFragments> parts_;
    std::vector<std::uint64_t>     order_;
    std::size_t                    n_placements_ = 0;
    std::size_t                    n_hypotheses_ = 0;
    std::size_t                    n_multi_placement_ = 0;
};

}  // namespace rigel::accumulator
