// bam_scanner.cpp — the scan: the partition it deposits onto, the reader, the workers and the per-template work.
#include "scan/bam_scanner.h"

#include "calibration/exact_weight.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

namespace nb = nanobind;

namespace rigel {

using accumulator::AccumulatorSet;

// ================================================================
// The stats and the strand observations
// ================================================================

void BamScanStats::count_flags(uint16_t flag) {
    total++;
    qc_fail += (flag & BAM_FQCFAIL) != 0;
    unmapped += (flag & BAM_FUNMAP) != 0;
    duplicate += (flag & BAM_FDUP) != 0;
    secondary += (flag & BAM_FSECONDARY) != 0;
    supplementary += (flag & BAM_FSUPPLEMENTARY) != 0;
    proper_pair += (flag & (BAM_FPROPER_PAIR | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) == BAM_FPROPER_PAIR;
}

void BamScanStats::merge_from(const BamScanStats& o) {
    total += o.total;
    qc_fail += o.qc_fail;
    unmapped += o.unmapped;
    secondary += o.secondary;
    supplementary += o.supplementary;
    duplicate += o.duplicate;
    proper_pair += o.proper_pair;
    pairs.merge_from(o.pairs);
    records.merge_from(o.records);
    n_fragments += o.n_fragments;
    n_intergenic += o.n_intergenic;
    n_with_exon += o.n_with_exon;
    n_with_annotated_sj += o.n_with_annotated_sj;
    n_same_strand += o.n_same_strand;
    n_ambig_strand += o.n_ambig_strand;
    n_strand_trained += o.n_strand_trained;
    n_strand_skipped_no_sj += o.n_strand_skipped_no_sj;
    n_strand_skipped_ambig_strand += o.n_strand_skipped_ambig_strand;
    n_strand_skipped_ambiguous += o.n_strand_skipped_ambiguous;
    n_multimapper_groups += o.n_multimapper_groups;
    n_multimapper_alignments += o.n_multimapper_alignments;
    n_nm_conflicting += o.n_nm_conflicting;
    n_unique_unspliced_mismatches += o.n_unique_unspliced_mismatches;
    n_unique_unspliced_bases += o.n_unique_unspliced_bases;
    for (int32_t v = 0; v < N_HIT_VERDICTS; v++) hits_rejected[v] += o.hits_rejected[v];
    n_nh_above_reported += o.n_nh_above_reported;
    n_read_pairs_lacking_mate += o.n_read_pairs_lacking_mate;
    for (size_t i = 0; i < splice_census.size(); i++) splice_census[i] += o.splice_census[i];
}

void StrandObservations::merge_from(StrandObservations& o) {
    exonic.merge_from(o.exonic);
    for (const auto& [key, counts] : o.sj_strand_table) {
        auto& into = sj_strand_table[key];
        into.n_sense += counts.n_sense;
        into.n_antisense += counts.n_antisense;
    }
    o.sj_strand_table.clear();
}

// ================================================================
// The partition
// ================================================================

std::unique_ptr<AccumulatorSet> ScanPartition::make_set() const {
    auto set = std::make_unique<AccumulatorSet>(
        region_bounds.data(), region_bounds.size(), ref_region_bound_offsets.data(),
        ref_region_bound_offsets.empty() ? 0 : ref_region_bound_offsets.size() - 1,
        region_types.empty() ? nullptr : region_types.data(), region_types.size(), max_length);
    if (has_sj) {
        set->set_sj(sj_offsets.data(), sj_offsets.size(), sj_boundary_right.data(), sj_strand.data(),
                    sj_boundary_right.size(), ref_region_bound_offsets.data());
    }
    return set;
}

BamScanner::BamScanner(const FragmentResolver& resolver, const std::string& sj_tag_spec, bool skip_duplicates,
                       bool include_multimap, int32_t max_fragment_length, int32_t intron_overhang_tolerance)
    : resolver_(&resolver),
      sj_tag_mode_(parse_sj_tag_spec(sj_tag_spec)),
      skip_duplicates_(skip_duplicates),
      include_multimap_(include_multimap),
      policy_(max_fragment_length, intron_overhang_tolerance, sj_tag_mode_ == SJTagMode::AUTO) {}

void BamScanner::set_regions(Array1<int64_t> region_bounds, Array1<int64_t> ref_region_bound_offsets,
                             int32_t n_refs, Array1<uint8_t> region_types, int max_length) {
    if (n_refs < 0) throw std::invalid_argument("set_regions: n_refs must be non-negative");
    const size_t n_off = ref_region_bound_offsets.shape(0);
    if (n_off != static_cast<size_t>(n_refs) + 1) {
        throw std::invalid_argument("set_regions: ref_region_bound_offsets must have length n_refs + 1");
    }
    if (acc_set_) {
        throw std::runtime_error("set_regions: regions already set on this BamScanner; create a new instance");
    }
    // Validated at the boundary as `BamScanConfig.max_frag_length` is: it gates L and sizes the pool histograms, so
    // at 0 every fragment would drop as too long.
    if (max_length < 1) {
        throw std::invalid_argument(
            "set_regions: max_length must be >= 1, got " + std::to_string(max_length) +
            ". It is the fragment-length limit applied to L as well as the pool-histogram width, so "
            "at 0 every real fragment is dropped as too long and the tally is silently empty.");
    }
    ScanPartition next_partition;
    next_partition.region_bounds.assign(region_bounds.data(), region_bounds.data() + region_bounds.shape(0));
    next_partition.ref_region_bound_offsets.assign(ref_region_bound_offsets.data(),
                                                   ref_region_bound_offsets.data() + n_off);
    next_partition.region_types.assign(region_types.data(), region_types.data() + region_types.shape(0));
    next_partition.max_length = max_length;
    auto next_set = next_partition.make_set();
    partition_ = std::move(next_partition);
    acc_set_ = std::move(next_set);
}

void BamScanner::set_sj(Array1<int64_t> offsets, Array1<int64_t> boundary_right, Array1<int8_t> sj_strand) {
    // Chunk callbacks can run while workers still refer to this partition.
    // scan() is single-use and sets scanned_ before starting any thread.
    if (scanned_) {
        throw std::runtime_error("set_sj: cannot change junctions after scan has started");
    }
    if (!acc_set_) {
        throw std::runtime_error(
            "set_sj: call set_regions first — the sj CSR is keyed by region_bound index, so "
            "there is nothing to key it against until the partition is installed");
    }
    if (boundary_right.shape(0) != sj_strand.shape(0)) {
        throw std::invalid_argument("set_sj: boundary_right has " + std::to_string(boundary_right.shape(0)) +
                                    " entries but sj_strand has " + std::to_string(sj_strand.shape(0)));
    }
    std::vector<int64_t> new_offsets(offsets.data(), offsets.data() + offsets.shape(0));
    std::vector<int64_t> new_boundary_right(boundary_right.data(), boundary_right.data() + boundary_right.shape(0));
    std::vector<int8_t> new_sj_strand(sj_strand.data(), sj_strand.data() + sj_strand.shape(0));
    acc_set_->set_sj(new_offsets.data(), new_offsets.size(), new_boundary_right.data(), new_sj_strand.data(),
                     new_boundary_right.size(), partition_.ref_region_bound_offsets.data());
    partition_.sj_offsets = std::move(new_offsets);
    partition_.sj_boundary_right = std::move(new_boundary_right);
    partition_.sj_strand = std::move(new_sj_strand);
    partition_.has_sj = true;
}

// ================================================================
// The worker: one template at a time
// ================================================================

namespace {

/// A batch keeps all the eligible records in one array. A template occupies
/// [the preceding end, end). No pointer into this array crosses a queue.
struct QnameGroup {
    size_t end;
    int64_t frag_id;
    size_t name_hash;
};

struct QnameBatch {
    std::vector<QnameGroup> groups;
    std::vector<ParsedAlignment> records;
    size_t used = 0;

    bool pending() const { return used != (groups.empty() ? 0 : groups.back().end); }

    ParsedAlignment& append() {
        if (used == records.size()) records.emplace_back();
        return records[used++];
    }

    void reset() {
        // A single repetitive template or long CIGAR must not set the
        // retained size of every batch. Never truncate a live record.
        constexpr size_t kMaxRecords = 8192;
        constexpr size_t kMaxOps = 16;
        if (records.capacity() > kMaxRecords) {
            *this = {};
            return;
        }
        for (size_t i = 0; i < used; ++i) {
            auto& r = records[i];
            if (r.cigar.capacity() > kMaxOps || r.exons.capacity() > kMaxOps || r.sjs.capacity() > kMaxOps)
                r = {};
        }
        groups.clear();
        used = 0;
    }
};

/// Pre-size a worker's chunk: chunk_size fragment rows and 3/2 candidate-transcript rows per fragment. A capacity hint
/// only; the columns grow past it.
void reserve_chunk(FragmentChunk& chunk, int64_t chunk_size) { chunk.reserve(chunk_size, chunk_size + chunk_size / 2); }

/// The introns a hit's reads stated, appended to ``out`` each once: a pair where only one mate carries the strand tag
/// yields the same intron twice under the junctions' (ref, start, end, strand) key, and the accumulator's held records
/// keep each once. They must not be merged by the junctions' key instead, which the resolver shares: a merged junction
/// may be one no transcript holds.
void append_observed_introns(const std::vector<IntronBlock>& introns, std::vector<IntronBlock>& out) {
    const size_t first = out.size();
    for (const auto& intron : introns) {
        if (out.size() > first && out.back().start == intron.start && out.back().end == intron.end) continue;
        out.push_back(intron);
    }
}

}  // namespace

namespace {

/// One exact accumulator per floating-point channel and genomic object,
/// shared by all workers under 64 cache-line-aligned shards (zero memory
/// inflation vs per-worker dense copies, <1% lock contention across workers).
/// ExactWeight addition is exact, commutative, and associative.
class ScanSums {
    using Deposit = accumulator::FloatingDeposit;
    using Bank = Deposit::Bank;
    static constexpr size_t kNumShards = 64;
    static constexpr size_t kBlockShift = 12;  // 4096 objects per shard stripe
    struct Boundary {
        accumulator::ExactWeight inverse, unspliced, spliced;
    };
    struct Junction {
        accumulator::ExactWeight inverse;
        accumulator::ExactWeight mass[accumulator::kNStrandColumns];
    };
    struct Reference {
        std::vector<Boundary> boundaries;
        std::vector<Junction> junctions;
    };
    struct alignas(64) ShardLock {
        std::mutex mutex;
    };
    std::vector<Reference> refs_;
    std::array<ShardLock, kNumShards> shards_;

    static inline size_t shard_of(const Deposit& d) noexcept {
        const uint64_t h = (static_cast<uint64_t>(static_cast<uint32_t>(d.ref)) * 2654435761ull) ^
                           (static_cast<uint64_t>(d.index) >> kBlockShift) ^
                           (static_cast<uint64_t>(d.bank == Bank::SjInv || d.bank == Bank::SjMass) << 5);
        return static_cast<size_t>(h & (kNumShards - 1));
    }

public:
    using WorkerBuckets = std::array<std::vector<Deposit>, kNumShards>;

    explicit ScanSums(const AccumulatorSet& set) : refs_(set.n_refs()) {
        for (std::size_t i = 0; i < refs_.size(); ++i) {
            const auto& ref = set.at(static_cast<int32_t>(i));
            refs_[i].boundaries.resize(ref.n_boundaries());
            refs_[i].junctions.resize(ref.n_sj());
        }
    }

    void submit(std::vector<Deposit>& values, WorkerBuckets& buckets, size_t worker_id) {
        if (!values.empty()) {
            for (const auto& d : values) buckets[shard_of(d)].push_back(d);
            const size_t start = (worker_id * 7) & (kNumShards - 1);
            for (size_t k = 0; k < kNumShards; ++k) {
                const size_t s = (start + k) & (kNumShards - 1);
                auto& b = buckets[s];
                if (b.empty()) continue;
                {
                    const std::lock_guard<std::mutex> guard(shards_[s].mutex);
                    for (const auto& d : b) {
                        auto& ref = refs_.at(static_cast<std::size_t>(d.ref));
                        switch (d.bank) {
                            case Bank::BoundaryInv: ref.boundaries.at(d.index).inverse.add(d.value); break;
                            case Bank::BoundaryUnspliced: ref.boundaries.at(d.index).unspliced.add(d.value); break;
                            case Bank::BoundarySpliced: ref.boundaries.at(d.index).spliced.add(d.value); break;
                            case Bank::SjInv: ref.junctions.at(d.index).inverse.add(d.value); break;
                            case Bank::SjMass:
                                if (d.column >= accumulator::kNStrandColumns)
                                    throw std::logic_error("Invalid strand in a calibration deposit");
                                ref.junctions.at(d.index).mass[d.column].add(d.value);
                                break;
                        }
                    }
                }
                if (b.capacity() > 4096) std::vector<Deposit>().swap(b);
                else b.clear();
            }
        }
        // Reuse ordinary batches without retaining an outlier's allocation.
        if (values.capacity() > 65536) std::vector<Deposit>().swap(values);
        else values.clear();
    }

    /// No workers remain. The ordinary floating-point banks are still
    /// zero, so each value is rounded just once for the Python payload.
    void finish(AccumulatorSet& set) const {
        for (std::size_t r = 0; r < refs_.size(); ++r) {
            const auto id = static_cast<int32_t>(r);
            auto& dest = set.at(id);
            const auto& ref = refs_[r];
            for (std::size_t i = 0; i < ref.boundaries.size(); ++i) {
                const auto& b = ref.boundaries[i];
                dest.apply({id, Bank::BoundaryInv, 0, i, b.inverse.value()});
                dest.apply({id, Bank::BoundaryUnspliced, 0, i, b.unspliced.value()});
                dest.apply({id, Bank::BoundarySpliced, 0, i, b.spliced.value()});
            }
            for (std::size_t i = 0; i < ref.junctions.size(); ++i) {
                const auto& j = ref.junctions[i];
                dest.apply({id, Bank::SjInv, 0, i, j.inverse.value()});
                for (std::uint8_t c = 0; c < accumulator::kNStrandColumns; ++c)
                    dest.apply({id, Bank::SjMass, c, i, j.mass[c].value()});
            }
        }
    }
};

}  // namespace

/// Batches in flight are bounded by the input queue, one per worker and one
/// being filled. A worker hands its storage back after every consumer of the
/// records has finished. Neither side waits for a spare batch.
struct BamScanner::ReadBatches {
    explicit ReadBatches(size_t capacity) : ready(capacity) {}
    BoundedQueue<QnameBatch> ready;

    QnameBatch take() {
        std::lock_guard<std::mutex> lock(mutex);
        if (spares.empty()) return {};
        QnameBatch batch = std::move(spares.back());
        spares.pop_back();
        return batch;
    }

    void recycle(QnameBatch batch) {
        std::lock_guard<std::mutex> lock(mutex);
        spares.push_back(std::move(batch));
    }

private:
    std::mutex mutex;
    std::vector<QnameBatch> spares;
};

/// Workers send just the five floating-point channels to the exact reduction.
/// Integer counters and held fragments stay private until the scan finishes.
class BamScanner::Worker {
public:
    Worker(const FragmentResolver& resolver, ResolverPolicy policy, const ScanPartition& partition,
           bool include_multimap, int64_t chunk_size)
        : resolver_(resolver),
          include_multimap_(include_multimap),
          chunk_size_(chunk_size),
          scratch_(resolver.n_transcripts(), policy),
          acc_set_(partition.make_set()) {
        reserve_chunk(chunk_, chunk_size_);
    }

    /// Take batches until the input closes, pushing each full chunk to ``output``; the last, partial chunk too unless
    /// the output was aborted.
    void run(ReadBatches& input, BoundedQueue<FragmentChunk>& output, ScanSums& sums, size_t worker_id) {
        offer_scratch_.deposit.defer_sums = true;
        ScanSums::WorkerBuckets sum_buckets;
        QnameBatch batch;
        while (input.ready.pop(batch)) {
            size_t begin = 0;
            for (const auto& group : batch.groups) {
                scan_template(group, {batch.records.data() + begin, group.end - begin});
                begin = group.end;
                if (chunk_.size() < chunk_size_) continue;
                if (!output.push(std::move(chunk_))) return;
                chunk_ = FragmentChunk();
                reserve_chunk(chunk_, chunk_size_);
            }
            sums.submit(offer_scratch_.deposit.additions, sum_buckets, worker_id);
            batch.reset();
            input.recycle(std::move(batch));
        }
        if (chunk_.size() > 0) output.push(std::move(chunk_));
    }

    // What the worker found, merged into the scanner's once the BAM is read
    BamScanStats stats;
    StrandObservations strand_obs;
    /// The worker's accumulator set, handed over: the merge takes its held records whole and frees the rest with it.
    std::unique_ptr<AccumulatorSet> take_accumulators() { return std::move(acc_set_); }

private:
    /// One placement waiting for the offer: offsets into the arenas, resolved to pointers once nothing more grows.
    struct PendingPlacement {
        int32_t ref_id;
        int64_t start, end;
        int32_t align_strand, sj_strand;
        size_t obs0, obs1, hyp0, hyp1;
        int32_t nm, clip;  // the hit's sequence: the second pass's draw prices a multimapper's placements by it
    };
    struct PendingHypothesis {
        size_t imp0, imp1;
        int32_t sj_strand;
    };

    void scan_template(const QnameGroup& group, TemplateRecords records);
    void place_template(TemplateJudgment& judgment, int64_t frag_id);
    void train_strand(const ResolvedFragment& r);
    void collect_placement(const AssembledFragment& f, const ResolvedFragment& r);
    void offer_placements();
    void add_place_masses(const AssembledFragment& f, const ResolvedFragment& r);

    const FragmentResolver& resolver_;
    const bool include_multimap_;
    const int64_t chunk_size_;
    ResolverScratch scratch_;
    JudgeScratch judge_;
    FragmentChunk chunk_;
    std::unique_ptr<AccumulatorSet> acc_set_;

    // The deposit path allocates no per-fragment memory (capacity is never released). Each resolved hit is collected
    // as a pending placement, its observed and implied introns copied into the arenas because the resolver's result
    // dies with the hit; after the last hit the whole set is offered at once (`AccumulatorSet::offer`).
    std::vector<PendingPlacement> pending_;
    std::vector<PendingHypothesis> pending_hypotheses_;
    std::vector<IntronBlock> arena_observed_, arena_implied_;
    std::vector<accumulator::GapHypothesis> arena_spans_;
    std::vector<accumulator::Placement> placements_;
    accumulator::OfferScratch offer_scratch_;

    // A multimapper's genic place's deposit masses, for its capture weight (`AccumulatorSet::placement_masses`)
    accumulator::DepositScratch mass_scratch_;
    std::vector<IntronBlock> mass_observed_;
    std::vector<accumulator::PlaceMass> masses_;
};

void BamScanner::Worker::scan_template(const QnameGroup& group, TemplateRecords records) {
    // NH counts a template's pair alignments, and an aligner writes a mate's record in each; a mate reported in fewer
    // records means the aligner truncated its output, or the template's records sit in two places in a BAM that is
    // not collated, each run read as a template (counted). A template none of whose primary or secondary records is
    // eligible reports no alignment to compare NH with.
    // If records disagree, any NH above the number reported warrants the warning.
    int32_t n_r1 = 0, n_r2 = 0, max_nh = 1;
    for (const auto& r : records) {
        max_nh = std::max(max_nh, r.nh);
        if (!r.is_supplementary()) ++(r.is_read1() ? n_r1 : n_r2);
    }
    const int32_t reported = std::max(n_r1, n_r2);
    if (reported > 0 && max_nh > reported) stats.n_nh_above_reported++;

    TemplateJudgment judgment = judge_template(records, group.frag_id, group.name_hash, include_multimap_, resolver_,
                                               scratch_, judge_, stats.pairs);
    stats.n_nm_conflicting += judgment.hits.n_nm_conflicting;
    for (int32_t v : judge_.verdicts)
        if (v != HIT_USABLE) stats.hits_rejected[v]++;
    stats.hits_rejected[HIT_OUTWARD] += judge_.skipped_outward;
    stats.hits_rejected[HIT_LENGTH] += judge_.skipped_length;
    if (judgment.placed()) place_template(judgment, group.frag_id);
}

/// A placed template's usable hits, each resolved into the chunk and collected as a placement, then offered together.
/// Its multiplicity is its usable hits, not the aligner's NH: a hit that is not usable is no place the template could
/// be from.
void BamScanner::Worker::place_template(TemplateJudgment& judgment, int64_t frag_id) {
    std::vector<Hit>& hits = judgment.hits.hits;
    size_t kept = 0;
    for (size_t h = 0; h < hits.size(); ++h)
        if (judge_.verdicts[h] == HIT_USABLE) hits[kept++] = hits[h];
    hits.resize(kept);

    pending_.clear();
    pending_hypotheses_.clear();
    arena_observed_.clear();
    arena_implied_.clear();

    const int32_t num_hits = judgment.n_usable;
    const bool unique_mapper = num_hits == 1;
    stats.n_fragments++;  // one fragment per molecule, not per hit
    // One census observation per template. Prefer a hit with a candidate,
    // then the first by genomic coordinates. Resolve remaining ties on the
    // two reported fields. The buffer and the calibration offer keep every hit.
    struct CensusHit {
        bool intergenic;
        int32_t ref, start, width, splice_type, ambig_strand;

        auto key() const { return std::tie(intergenic, ref, start, width, splice_type, ambig_strand); }
    };
    std::optional<CensusHit> census;
    // A multimapper's intergenic hits wait for the last hit: the EM receives them only beside a hit that resolves (a
    // place its gDNA can be at outside every locus); a template none of whose hits resolves stays certified gDNA and
    // reaches no unit.
    std::vector<ResolvedFragment> held_intergenic;

    for (const Hit& hit : hits) {
        AssembledFragment frag;
        ResolvedFragment r;
        resolve_hit(hit, resolver_, scratch_, frag, r);
        r.num_hits = num_hits;
        r.nm = frag.nm;
        r.clip = frag.clip;
        const CensusHit hit_class{r.t_inds.empty(), frag.exons.front().ref_id, r.genomic_start,
                                  r.genomic_footprint, r.splice_type, r.ambig_strand};
        if (!census || hit_class.key() < census->key()) census = hit_class;
        if (unique_mapper && frag.introns.empty()) {
            stats.n_unique_unspliced_mismatches += frag.nm;
            stats.n_unique_unspliced_bases += frag.aligned_with_nm;
        }
        // Every hit is a placement for calibration, an intergenic one whatever the fragment's other hits: gDNA sits
        // anywhere, and a repeat's gDNA often sits exactly here.
        collect_placement(frag, r);

        // No candidate: an intergenic fragment, unspliced (a spliced hit the scan keeps has a transcript holding its
        // junctions). A unique mapper's is appended, so calibration's geometric categorisation labels it INTERGENIC;
        // the C++ scorer skips a fragment with no candidates, so it does not count as gated either.
        if (r.t_inds.empty()) {
            if (unique_mapper) chunk_.append(r, frag_id);
            else held_intergenic.push_back(std::move(r));
            continue;
        }
        // A multimapper's genic place carries its deposit masses, which its capture weight reads; a unique fragment's
        // would be common to its candidates, and an intergenic place weighs 1.
        if (unique_mapper) train_strand(r);
        else add_place_masses(frag, r);
        chunk_.append(r, frag_id);
    }
    if (!census) throw std::logic_error("a placed template has no usable hit");
    if (!unique_mapper && !census->intergenic) {
        for (const ResolvedFragment& ig : held_intergenic) chunk_.append(ig, frag_id);
        stats.n_multimapper_groups++;
        stats.n_multimapper_alignments += num_hits;
    }
    offer_placements();

    const int32_t type = census->splice_type;
    if (type >= 0 && static_cast<size_t>(type) < stats.splice_census.size()) stats.splice_census[type]++;

    // A mixed template's gDNA goes through the EM. Counting it here as
    // intergenic as well would count the molecule twice.
    if (census->intergenic) {
        stats.n_intergenic++;
    } else {
        stats.n_with_exon++;
        if (type == SPLICE_SPLICED_ANNOT) stats.n_with_annotated_sj++;
        ++(census->ambig_strand ? stats.n_ambig_strand : stats.n_same_strand);
    }
}

void BamScanner::Worker::train_strand(const ResolvedFragment& r) {
    if (r.is_strand_qualified()) {
        // One observation per strand-qualified fragment, keyed by its junction (`sj_strand` is POS or NEG here, so
        // `sj_key_*` is set). Python checks `n_strand_trained` against the table's total depth.
        auto& counts = strand_obs.sj_strand_table[SJKey{r.sj_key_ref, r.sj_key_start, r.sj_key_end, r.sj_strand}];
        ++(r.align_strand == r.sj_strand ? counts.n_sense : counts.n_antisense);
        stats.n_strand_trained++;
    } else if (r.splice_type != SPLICE_SPLICED_ANNOT) {
        stats.n_strand_skipped_no_sj++;
    } else if (!r.is_same_strand()) {
        stats.n_strand_skipped_ambig_strand++;
    } else {
        stats.n_strand_skipped_ambiguous++;
    }
    if (r.is_same_strand() && (r.align_strand == STRAND_POS || r.align_strand == STRAND_NEG)) {
        const int32_t t_strand = resolver_.transcript_strand(r.t_inds.front());
        if (t_strand == STRAND_POS || t_strand == STRAND_NEG) strand_obs.exonic.add(r.align_strand, t_strand);
    }
}

// ── the deposit adapter ──────────────────────────────────────────────────────────────────────────────────────────
//
// One hit becomes one `Placement` of the accumulator's `OfferedFragment`; the accumulator owns the deposit rule. The
// two strands are independent: `align_strand` (every read has one) selects the array column, and `sj_strand` (spliced
// reads only) resolves an intron against the annotation. There is no strand gate here: the deposit rejects and counts
// an undefined `align_strand` itself.

void BamScanner::Worker::collect_placement(const AssembledFragment& f, const ResolvedFragment& r) {
    // The introns the CIGAR stated are cut under every hypothesis, so are no part of the hypothesis set: `deposit`
    // unions them with each hypothesis's implied introns. All lie on the hit's reference, as `Accumulator::deposit`
    // assumes when it normalises by coordinate alone.
    const size_t obs0 = arena_observed_.size();
    append_observed_introns(f.introns, arena_observed_);

    // Every explanation of the unsequenced gaps: the resolver enumerates them and the accumulator arbitrates; this
    // re-presents the flat CSR as the span-of-spans `deposit` takes. There is always at least one, the unspliced
    // hypothesis, so `deposit` never receives an empty set.
    const size_t hyp0 = pending_hypotheses_.size();
    for (int32_t h = 0; h < r.n_gap_hypotheses(); ++h) {
        const int32_t i0 = r.gap_intron_offsets[h], i1 = r.gap_intron_offsets[h + 1];
        const size_t imp0 = arena_implied_.size();
        arena_implied_.insert(arena_implied_.end(), r.gap_introns.begin() + i0, r.gap_introns.begin() + i1);
        pending_hypotheses_.push_back({imp0, arena_implied_.size(), r.gap_sj_strand[h]});
    }

    // The molecule's extent, the mate gap included, because the gap is part of the molecule and counts toward L. The
    // observed motif strand: `deposit` falls back to a hypothesis's implied strand only when nothing was sequenced,
    // since an observed motif is evidence and an implied one an inference. A usable hit lies on a reference the
    // index, and so the accumulator, holds.
    pending_.push_back({f.exons.front().ref_id, r.genomic_start, r.genomic_end(), r.align_strand, r.sj_strand, obs0,
                        arena_observed_.size(), hyp0, pending_hypotheses_.size(), f.nm, f.clip});
}

/// The offer: every placement of the template at once.
void BamScanner::Worker::offer_placements() {
    if (pending_.empty()) return;
    // Offsets to pointers, now that nothing more will grow.
    arena_spans_.clear();
    arena_spans_.reserve(pending_hypotheses_.size());
    for (const auto& h : pending_hypotheses_)
        arena_spans_.push_back({arena_implied_.data() + h.imp0, h.imp1 - h.imp0, h.sj_strand});
    placements_.clear();
    placements_.reserve(pending_.size());
    for (const auto& p : pending_) {
        accumulator::Placement pl;
        pl.ref_id = p.ref_id;
        pl.offered.start = p.start;
        pl.offered.end = p.end;
        pl.offered.observed_introns = arena_observed_.data() + p.obs0;
        pl.offered.n_observed_introns = p.obs1 - p.obs0;
        pl.offered.align_strand = p.align_strand;
        pl.offered.sj_strand = p.sj_strand;
        pl.offered.hypotheses = arena_spans_.data() + p.hyp0;
        pl.offered.n_hypotheses = p.hyp1 - p.hyp0;
        pl.offered.nm = p.nm;
        pl.offered.clip = p.clip;
        placements_.push_back(pl);
    }
    acc_set_->offer(placements_.data(), placements_.size(), offer_scratch_);
}

/// A place's deposit masses, which its capture weight reads: the deposit rule's mass at every object the hit's observed
/// path (the extent `collect_placement` offers, with the CIGAR's introns cut) deposits on, on the flat axes, into the
/// chunk's next row.
void BamScanner::Worker::add_place_masses(const AssembledFragment& f, const ResolvedFragment& r) {
    mass_observed_.clear();
    append_observed_introns(f.introns, mass_observed_);
    const accumulator::OfferedFragment off{r.genomic_start,       r.genomic_end(), mass_observed_.data(),
                                           mass_observed_.size(), r.align_strand,  r.sj_strand, nullptr, 0};
    acc_set_->placement_masses(f.exons.front().ref_id, off, mass_scratch_, masses_);
    for (const auto& m : masses_) chunk_.add_place_mass(m.kind, m.index, m.mass);
}

// ================================================================
// The scan: a reader thread, worker threads, and the main thread draining chunks to Python
// ================================================================

namespace {

/// Whether a read pair holds every mate its records call mapped, read from every record's flag, filtered records
/// included: a record names its own segment (read 1 or read 2) and, unless its mate is flagged unmapped, expects the
/// other one in the run.
class MateCheck {
public:
    void add(uint16_t flag) {
        const uint16_t mate_bits = flag & (BAM_FREAD1 | BAM_FREAD2);
        const uint8_t segment = (mate_bits == BAM_FREAD1) ? kRead1 : (mate_bits == BAM_FREAD2) ? kRead2 : 0;
        seen_ |= segment;
        if (segment != 0 && (flag & BAM_FPAIRED) && !(flag & BAM_FMUNMAP)) expected_ |= segment ^ (kRead1 | kRead2);
    }
    /// Whether the read pair just read lacks a mate one of its records calls mapped; ready for the next one.
    bool close() {
        const bool lacking = (expected_ & ~seen_) != 0;
        seen_ = expected_ = 0;
        return lacking;
    }

private:
    static constexpr uint8_t kRead1 = 1, kRead2 = 2;
    uint8_t seen_ = 0, expected_ = 0;
};

/// The first exception any of several threads throws.
class FirstError {
public:
    void keep(std::exception_ptr e) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!error_) error_ = e;
    }
    std::exception_ptr get() const {
        std::lock_guard<std::mutex> lock(mutex_);
        return error_;
    }

private:
    mutable std::mutex mutex_;
    std::exception_ptr error_;
};

}  // namespace

void BamScanner::read_bam(const std::string& bam_path, int n_decomp_threads, int qname_batch_size,
                          ReadBatches& input) {
    HtsFile fp(hts_open(bam_path.c_str(), "rb"));
    if (!fp) throw std::runtime_error("Failed to open BAM file: " + bam_path);
    if (n_decomp_threads > 0 && hts_set_threads(fp.get(), n_decomp_threads) != 0) {
        throw std::runtime_error("Failed to configure " + std::to_string(n_decomp_threads) +
                                 " decompression threads for BAM file: " + bam_path);
    }
    BamHeader hdr(sam_hdr_read(fp.get()));
    if (!hdr) throw std::runtime_error("Failed to read BAM header: " + bam_path);
    const RecordParser parser(hdr.get(), *resolver_, sj_tag_mode_);
    BamRecord b = new_bam_record();

    const auto batch_size = static_cast<size_t>(qname_batch_size);
    QnameBatch batch;
    batch.groups.reserve(batch_size);
    const auto send_batch = [&]() -> bool {
        if (batch.groups.empty()) return true;
        if (!input.ready.push(std::move(batch))) return false;
        batch = input.take();
        batch.groups.reserve(batch_size);
        return true;
    };

    ReadPairRuns runs;
    MateCheck mates;
    size_t name_hash = 0;
    int64_t frag_id = 0;
    // Close the read pair just read: one with an eligible record is a group, given the next frag_id; one without is
    // excluded. False when the queue was aborted.
    const auto close_pair = [&]() -> bool {
        stats_.n_read_pairs_lacking_mate += mates.close();
        if (!batch.pending()) {
            stats_.pairs.n_excluded++;
            return true;
        }
        batch.groups.push_back({batch.used, frag_id++, name_hash});
        return batch.groups.size() < batch_size || send_batch();
    };

    int read_ret = 0;
    while ((read_ret = sam_read1(fp.get(), hdr.get(), b.get())) >= 0) {
        const uint16_t flag = b->core.flag;
        stats_.count_flags(flag);
        const bool pair_open = runs.open();
        if (runs.opens(b.get())) {
            if (pair_open && !close_pair()) return;
            stats_.pairs.n_read_pairs++;
        }
        mates.add(flag);
        if (is_filtered(flag, skip_duplicates_)) {
            stats_.pairs.filtered++;
            continue;
        }
        require_paired_record(b.get());
        if (!batch.pending()) name_hash = runs.name_hash();
        parser.parse(b.get(), &stats_.records, batch.append());
    }
    if (read_ret < -1) throw read_error(bam_path, read_ret, stats_.total);
    if (runs.open() && !close_pair()) return;
    send_batch();
}

void BamScanner::require_partition() const {
    // Both calls are required, because the failure is otherwise invisible: with no junction table every observed
    // intron reads as unannotated, and the tally still looks well-formed.
    if (!acc_set_) {
        throw std::runtime_error(
            "scan: set_regions was not called. The calibration tally is not optional — install the "
            "index's region partition with set_regions, then its sj with set_sj.");
    }
    if (!partition_.has_sj) {
        throw std::runtime_error(
            "scan: set_regions was called but set_sj was not. The sj table is not "
            "optional — without it every observed intron reads as unannotated, so the splice junctions "
            "and the spliced banks are silently empty. Call set_sj with empty arrays if this "
            "annotation genuinely has no sj.");
    }
}

void BamScanner::merge_workers(std::vector<std::unique_ptr<Worker>>& workers) {
    for (auto& w : workers) {
        stats_.merge_from(w->stats);
        strand_obs_.merge_from(w->strand_obs);
        // Taken, not copied: the worker's held records join the scanner's bank as they are, and its set is freed
        // here rather than when the scan returns.
        acc_set_->merge_from(std::move(*w->take_accumulators()));
    }
}

namespace {

/// The main thread's part: hand each finished chunk to Python, holding the GIL only while calling back. An exception
/// aborts both queues, so the reader and the workers stop, and is returned.
template <class Cancel>
std::exception_ptr hand_chunks_to_python(BoundedQueue<FragmentChunk>& output, const Cancel& cancel,
                                         nb::callable& chunk_callback) {
    try {
        FragmentChunk chunk;
        nb::gil_scoped_release release;
        while (output.pop(chunk)) {
            nb::gil_scoped_acquire acquire;
            chunk_callback(chunk.finalize());
        }
    } catch (...) {
        cancel();
        return std::current_exception();
    }
    return nullptr;
}

}  // namespace

nb::dict BamScanner::scan(const std::string& bam_path, nb::callable chunk_callback, int64_t chunk_size, int n_workers,
                          int n_decomp_threads, int qname_batch_size) {
    if (n_workers < 1 || chunk_size < 1 || qname_batch_size < 1) {
        throw std::invalid_argument("scan: n_workers, chunk_size and qname_batch_size must each be >= 1; got " +
                                    std::to_string(n_workers) + ", " + std::to_string(chunk_size) + " and " +
                                    std::to_string(qname_batch_size));
    }
    if (chunk_size > std::numeric_limits<int32_t>::max()) {
        throw std::invalid_argument("scan: chunk_size must be <= " +
                                    std::to_string(std::numeric_limits<int32_t>::max()) + ", got " +
                                    std::to_string(chunk_size));
    }
    if (n_decomp_threads < 0) {
        throw std::invalid_argument("scan: n_decomp_threads must be >= 0; got " + std::to_string(n_decomp_threads));
    }
    if (scanned_) {
        throw std::runtime_error(
            "scan: this scanner has already scanned. Its payload took the held fragments whole, so a second scan's "
            "tallies and bank would not agree; scan each BAM with a new scanner.");
    }
    require_partition();
    scanned_ = true;
    last_sort_threads_ = std::max(1, n_workers + n_decomp_threads);

    ReadBatches input(static_cast<size_t>(n_workers) * static_cast<size_t>(INPUT_BATCHES_PER_WORKER));
    BoundedQueue<FragmentChunk> output(static_cast<size_t>(n_workers) * static_cast<size_t>(OUTPUT_CHUNKS_PER_WORKER));
    ScanSums sums(*acc_set_);
    const auto cancel = [&] {
        input.ready.abort();
        output.abort();
    };
    std::vector<std::unique_ptr<Worker>> workers;
    for (int i = 0; i < n_workers; i++)
        workers.push_back(std::make_unique<Worker>(*resolver_, policy_, partition_, include_multimap_, chunk_size));

    // Workers take batches and push full chunks; the first worker exception is kept and aborts both queues.
    FirstError worker_error;
    std::vector<std::thread> worker_threads;
    const auto join_workers = [&worker_threads] {
        for (auto& t : worker_threads)
            if (t.joinable()) t.join();
    };
    // A thread that fails to start: the ones already running return from their aborted queues and are joined before
    // the failure propagates, since a joinable thread destroyed in the unwinding would end the process.
    const auto abandon_start = [&] {
        cancel();
        join_workers();
    };
    try {
        for (size_t wid = 0; wid < workers.size(); ++wid) {
            worker_threads.emplace_back([&input, &output, &worker_error, &cancel, &sums, w = workers[wid].get(), wid] {
                try {
                    w->run(input, output, sums, wid);
                } catch (...) {
                    worker_error.keep(std::current_exception());
                    cancel();
                }
            });
        }
    } catch (...) {
        abandon_start();
        throw;
    }

    // The reader reads the BAM, then waits for the workers and merges what they found.
    std::exception_ptr reader_error;
    std::thread reader;
    try {
        reader = std::thread([&] {
            try {
                read_bam(bam_path, n_decomp_threads, qname_batch_size, input);
                input.ready.close();
                join_workers();
                if (!input.ready.is_aborted() && !output.is_aborted()) {
                    merge_workers(workers);
                    sums.finish(*acc_set_);
                    output.close();
                }
            } catch (...) {
                reader_error = std::current_exception();
                cancel();
                join_workers();
            }
        });
    } catch (...) {
        abandon_start();
        throw;
    }
    const std::exception_ptr main_error = hand_chunks_to_python(output, cancel, chunk_callback);
    reader.join();

    // The reader's exception first (an unreadable BAM is the root cause of what followed), then a worker's, then the
    // main thread's. An aborted push or pop returns false rather than throwing, so no stored exception echoes another.
    if (reader_error) std::rethrow_exception(reader_error);
    if (worker_error.get()) std::rethrow_exception(worker_error.get());
    if (main_error) std::rethrow_exception(main_error);
    return build_result();
}

}  // namespace rigel
