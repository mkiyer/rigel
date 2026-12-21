// scoring.cpp — the fragment scorer, the native module `_scoring_impl`.
//
// Python builds one NativeFragmentScorer per run (`rigel.scoring.build_scorer`) and feeds the buffer's chunks to a
// StreamingScorer (`rigel.routing.FragmentRouter`), which scores every fragment's candidates and emits the EM's CSR
// units.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include "constants.h"
#include "em_scatter.h"
#include "ndarray_util.h"
#include "packed_columns.h"
#include "testing/bind_testing.h"
#include "thread_pool.h"

namespace nb = nanobind;

using rigel::LOG_HALF;
using rigel::TAIL_DECAY_LP;
using rigel::STRAND_POS;
using rigel::STRAND_NEG;
using rigel::SPLICE_UNSPLICED;
using rigel::SPLICE_SPLICED_ANNOT;
using rigel::SPLICE_SPLICED_IMPLICIT;
using rigel::vec_to_ndarray;
using rigel::FRAG_UNAMBIG;
using rigel::FRAG_AMBIG_SAME_STRAND;
using rigel::FRAG_MULTIMAPPER;
using rigel::SCORED_STACK_CAPACITY;
using rigel::Array1;

using rigel::NEG_INF;

// An online log-sum-exp: keeps (max, sum) so that logsumexp(x_1..x_n) = max + log(sum); -inf over no terms.
struct LogSumExp {
    double max = 0.0, sum = 0.0;
    bool has = false;

    void add(double x) {
        if (std::isnan(x)) {
            max = x;
            sum = x;
            has = true;
            return;
        }
        if (x == NEG_INF) return;
        if (!has) {
            max = x;
            sum = 1.0;
            has = true;
        } else if (std::isnan(max)) {
            return;
        } else if (x > max) {
            sum = sum * std::exp(max - x) + 1.0;
            max = x;
        } else if (std::isinf(max)) {
            return;
        } else {
            sum += std::exp(x - max);
        }
    }
    double value() const { return has ? max + std::log(sum) : NEG_INF; }
};

using i32_1d  = Array1<int32_t>;
using i8_1d   = Array1<int8_t>;
using f64_1d  = Array1<double>;
using u8_1d   = Array1<uint8_t>;
using f64_2d_out = nb::ndarray<double, nb::ndim<2>, nb::c_contig>;

// A chunk's array view, by name. It must be present and of the exact dtype.
template <typename T>
static Array1<T> chunk_array_view(nb::dict arrays, const char* name) {
    if (!arrays.contains(name))
        throw std::invalid_argument(std::string("StreamingScorer: chunk is missing array ") + name);
    return nb::cast<Array1<T>>(arrays[name], false);
}

// An array's elements, copied.
template <typename T>
static std::vector<T> copy_of(const Array1<T>& a) {
    return std::vector<T>(a.data(), a.data() + a.shape(0));
}

// With uniform starts in [0, L - f], positions x are covered by starts in
// [x - f, x] intersected with that range. Its width has two unit-slope
// ramps and a plateau w = min(f, L - f). A full-length fragment has only
// one possible start and needs no positional correction.
static double compute_fragment_weight(int64_t start, int32_t length, int32_t transcript_length) {
    const int64_t lo = std::max<int64_t>(start, 0);
    const int64_t hi = std::min<int64_t>(start + length, transcript_length);
    const double f = static_cast<double>(hi - lo);
    if (f <= 0 || f == transcript_length) return 1.0;
    const double w = std::min(f, transcript_length - f);

    // Every clipped fragment has f >= w. Subtract the two triangular
    // deficits below the plateau and retain the one-base coverage floor.
    const double left = std::max(0.0, w - lo);
    const double right = std::max(0.0, w - (transcript_length - hi));
    const double area = w * f - 0.5 * (left * left + right * right);
    return w / std::max(1.0, area / f);
}

// A fragment-length log-probability table over lengths 0..max_size, its last entry the overflow bin, then a fixed decay
// per base beyond it from that bin. An absent table reads 0, as does a length of 0 or less.
struct LengthTable {
    std::vector<double> log_prob;
    int32_t max_size = 0;
    double  tail_base = 0.0;
    bool    present = false;

    explicit LengthTable(nb::object table) : present(!table.is_none()) {
        if (!present) return;
        log_prob = copy_of(nb::cast<f64_1d>(table));
        if (log_prob.empty()) throw std::invalid_argument("a fragment-length table holds no length");
        max_size = static_cast<int32_t>(log_prob.size()) - 1;
        tail_base = log_prob.back();
    }

    inline double log_lik(int32_t flen) const {
        if (flen <= 0 || !present) return 0.0;
        if (flen <= max_size)
            return log_prob[static_cast<size_t>(flen)];
        return tail_base + (flen - max_size) * TAIL_DECAY_LP;
    }
};

// The scoring parameters and index arrays, copied once per run, so scoring and pruning make no Python round-trip.
class NativeFragmentScorer {

    double log_p_sense_;
    double log_p_antisense_;
    bool   r1_antisense_;
    // An overhang alpha of 0 is a hard gate. Its log is -inf and 0 * -inf is NaN, so the gate is a flag and the
    // penalty 0: a candidate with any overhang is skipped.
    bool oh_gate_;
    double oh_log_pen_;
    // Log penalties per NM mismatch and per soft-clipped base (`rigel.scoring.sequence_log_penalties`); 0 for both when
    // the library has no rate to price sequence at. A hit's are read only on a multimapper's hits, which they tell
    // apart; a single hit's sequence is common to its candidates and cancels. In a library with no mismatches a
    // mismatch is -inf: the hit drops out of the sum over places.
    double mismatch_log_pen_;
    double clip_log_pen_;
    // A candidate's junction mismatches are its own and priced on every unit: each at the mismatch price, or, with no
    // rate to price one at, at the overhang price its base paid before it was the exon across's. A price of -inf (no
    // mismatch in the library, or the overhang gate with no rate) is a gate, as the overhang's is: a candidate with
    // one is no candidate.
    bool jm_gate_;
    double jm_log_pen_;
    // Fragment-length log-probability tables, RNA's and gDNA's
    LengthTable rna_fl_, gdna_fl_;

    // Per transcript
    std::vector<int8_t>  t_strand_;
    std::vector<int32_t> t_length_;        // spliced exonic length
    std::vector<uint8_t> t_is_synthetic_;  // 1 = a synthetic span, 0 = an annotated transcript
    std::vector<int32_t> t_ref_;           // its reference, which keys gDNA's places

    double max_ll_delta_;             // the pruning bound, -log(pruning_min_posterior)

    // Exons in CSR layout, for mapping a genomic position onto a transcript
    std::vector<int32_t> exon_offsets_;  // [n_transcripts + 1]
    std::vector<int32_t> exon_starts_;
    std::vector<int32_t> exon_ends_;
    std::vector<int32_t> exon_cumsum_;   // exonic bases before each exon

    /// Whether gDNA can have produced an alignment, for a single fragment and every hit of a multimapper alike:
    ///   UNSPLICED      yes.
    ///   IMPLICIT       yes: its mate gap is unobserved, so gDNA reads it unbroken at the footprint and a transcript
    ///                  at its own length, and the fragment length tells them apart.
    ///   SPLICED_ANNOT  no: it carries a sequenced junction.
    /// Whether gDNA then competes is the likelihood's to decide (`gdna_competes`).
    inline bool gdna_can_explain(int stype) const {
        return stype == SPLICE_UNSPLICED || stype == SPLICE_SPLICED_IMPLICIT;
    }

    /// The locus's gDNA candidate is kept when its likelihood is within `max_ll_delta_` of the best RNA candidate at
    /// its place, the bound every RNA candidate meets within its pool there (a unique fragment has one place). A
    /// footprint the gDNA length law cannot produce is pruned here, with no length rule of its own. The intergenic
    /// term is never pruned (`flush_mm_group`).
    inline bool gdna_competes(double gdna_ll, double best_rna_ll) const {
        return std::isfinite(gdna_ll) && best_rna_ll - gdna_ll <= max_ll_delta_;
    }

    /// The fragment's coverage weight on transcript ``t_idx`` (``compute_fragment_weight``), on the interval it
    /// occupies in the transcript's own 5'->3' coordinates, cut to the transcript. Its start projects inside an exon to
    /// the exon's offset, in an intron or before the first exon to that many bases before the next exon's start, and
    /// past the last exon to that many bases past the end. It spans ``flen``, the path length the transcript implies:
    /// ``[fwd, fwd + flen)`` on a plus-strand transcript and the mirror ``[t_len - fwd - flen, t_len - fwd)`` on a
    /// minus-strand one, so a fragment and its mirror image weigh the same.
    inline double coverage_weight(int32_t genomic_start, int32_t flen, int32_t t_idx) const {
        const int32_t begin   = exon_offsets_[t_idx];
        const int32_t n_exons = exon_offsets_[t_idx + 1] - begin;
        const int32_t t_len   = t_length_[t_idx];
        if (n_exons <= 0 || t_len <= 0) return 1.0;

        const int32_t* starts = exon_starts_.data() + begin;
        const int32_t* ends   = exon_ends_.data()   + begin;
        const int32_t* cumsum = exon_cumsum_.data()  + begin;

        // the last exon starting at or before the fragment's start (-1: before the first exon)
        const int ei = static_cast<int>(
            std::upper_bound(starts, starts + n_exons, genomic_start) - starts) - 1;
        const int64_t x = genomic_start;
        int64_t fwd;
        if (ei >= 0 && x < ends[ei]) {
            fwd = cumsum[ei] + (x - starts[ei]);
        } else if (ei + 1 < n_exons) {
            fwd = cumsum[ei + 1] - (starts[ei + 1] - x);
        } else {
            fwd = t_len + (x - ends[ei]);
        }
        // The two ramps are mirror images, so reflection only swaps the
        // two deficits. Compute on the forward interval for both strands.
        return compute_fragment_weight(fwd, flen, t_len);
    }

public:

    // Copies every input into storage the scorer owns.
    NativeFragmentScorer(
        double log_p_sense,
        double log_p_antisense,
        bool   r1_antisense,
        double oh_log_pen,
        double mismatch_log_pen,
        double clip_log_pen,
        nb::object fl_log_prob_obj,
        nb::object gdna_fl_log_prob_obj,
        i8_1d   t_strand_arr,
        i32_1d  t_length_arr,
        i32_1d  exon_offsets_arr,
        i32_1d  exon_starts_arr,
        i32_1d  exon_ends_arr,
        i32_1d  exon_cumsum_arr,
        u8_1d   t_is_synthetic_arr,
        i32_1d  t_ref_arr,
        double  pruning_max_ll_delta)
      : log_p_sense_(log_p_sense),
        log_p_antisense_(log_p_antisense),
        r1_antisense_(r1_antisense),
        oh_gate_(std::isinf(oh_log_pen) && oh_log_pen < 0.0),
        oh_log_pen_(std::isinf(oh_log_pen) && oh_log_pen < 0.0 ? 0.0 : oh_log_pen),
        mismatch_log_pen_(mismatch_log_pen),
        clip_log_pen_(clip_log_pen),
        jm_gate_(mismatch_log_pen == 0.0 ? std::isinf(oh_log_pen) && oh_log_pen < 0.0
                                         : std::isinf(mismatch_log_pen) && mismatch_log_pen < 0.0),
        jm_log_pen_(mismatch_log_pen == 0.0 ? oh_log_pen_ : (std::isinf(mismatch_log_pen) ? 0.0 : mismatch_log_pen)),
        rna_fl_(fl_log_prob_obj),
        gdna_fl_(gdna_fl_log_prob_obj),
        t_strand_(copy_of(t_strand_arr)),
        t_length_(copy_of(t_length_arr)),
        t_is_synthetic_(copy_of(t_is_synthetic_arr)),
        t_ref_(copy_of(t_ref_arr)),
        max_ll_delta_(pruning_max_ll_delta),
        exon_offsets_(copy_of(exon_offsets_arr)),
        exon_starts_(copy_of(exon_starts_arr)),
        exon_ends_(copy_of(exon_ends_arr)),
        exon_cumsum_(copy_of(exon_cumsum_arr))
    {
        // Each price is the log of a probability against a likelier one: at most 0, -inf a gate, never NaN
        for (const auto& [name, price] : {std::pair<const char*, double>{"overhang_log_penalty", oh_log_pen},
                                          {"mismatch_log_penalty", mismatch_log_pen},
                                          {"clip_log_penalty", clip_log_pen}})
            if (!(price <= 0.0))
                throw std::invalid_argument(std::string("NativeFragmentScorer: ") + name +
                                            " must be at most 0 (-inf a gate), got " + std::to_string(price));
        const size_t n_t = t_strand_.size();
        if (t_length_.size() != n_t || t_is_synthetic_.size() != n_t || t_ref_.size() != n_t)
            throw std::invalid_argument("NativeFragmentScorer: per-transcript arrays must have identical length");
        if (exon_offsets_.size() != n_t + 1)
            throw std::invalid_argument("NativeFragmentScorer: exon_offsets must have length n_transcripts + 1");
        if (exon_offsets_[0] != 0)
            throw std::invalid_argument("NativeFragmentScorer: exon_offsets must start at 0");
        for (size_t t = 0; t < n_t; ++t) {
            if (exon_offsets_[t + 1] < exon_offsets_[t])
                throw std::invalid_argument("NativeFragmentScorer: exon_offsets must be non-decreasing");
        }
        const size_t n_exons = static_cast<size_t>(exon_offsets_[n_t]);
        if (exon_starts_.size() != n_exons || exon_ends_.size() != n_exons || exon_cumsum_.size() != n_exons)
            throw std::invalid_argument("NativeFragmentScorer: exon arrays must match exon_offsets[-1]");
        if (std::isnan(max_ll_delta_) || max_ll_delta_ < 0.0)
            throw std::invalid_argument("NativeFragmentScorer: pruning_max_ll_delta must be non-negative");
    }

    friend class StreamingScorer;

private:

    // Raw pointers into one chunk's arrays.
    struct ChunkPtrs {
        const int32_t*  t_off;
        const int32_t*  t_ind;
        const int32_t*  f_len;
        const uint16_t* e_bp;
        const uint16_t* j_mm;
        const uint8_t*  s_type;
        const uint8_t*  e_str;
        const uint8_t*  fc;
        const int64_t*  f_id;
        const uint16_t* r_len;
        const int32_t*  g_fp;
        const int32_t*  g_sta;
        const uint16_t* nm;
        const uint16_t* clip;
        // Each row's log place weight, applied to every multimapper candidate at that place; nullptr reads 0. A unique
        // fragment's is common to its candidates and never applied.
        const float*    lw;
        int N;
    };

    // A component's term at one hit of a multimapper. The key is a transcript (annotated or synthetic span), or for the
    // locus's gDNA the hit's reference; the genomic extent `[start, end)` tells the component's places apart.
    struct PlaceTerm {
        int32_t key, start;
        int64_t end;
        double  log_lik;
        int32_t count_col;
        double  coverage_wt;
    };

    // A candidate's term (a transcript's, or for gDNA a reference's) and what the unit records of it: one hit's, or a
    // multimapper's summed over its places with the count column and weight of its best hit.
    struct Candidate {
        int32_t key;
        double  log_lik;
        int32_t count_col;
        double  coverage_wt;
    };

    // Each key's term is the sum over its places, for RNA and gDNA alike: hits whose extents overlap are alternatives
    // at one place and count once, at the best of them; distinct places add. The unit records the count column and
    // coverage weight of the best hit. Ties use genomic extent, then the two recorded values, so collating
    // the same alignments in another order cannot change the splice count or the coverage warm start.
    static void merge_places(std::vector<PlaceTerm>& terms, std::vector<Candidate>& out) {
        out.clear();
        std::sort(terms.begin(), terms.end(), [](const PlaceTerm& a, const PlaceTerm& b) {
            return std::tie(a.key, a.start, a.end, a.count_col, a.coverage_wt) <
                   std::tie(b.key, b.start, b.end, b.count_col, b.coverage_wt);
        });
        for (size_t i = 0; i < terms.size();) {
            const int32_t key = terms[i].key;
            const PlaceTerm* best = &terms[i];
            LogSumExp places;
            while (i < terms.size() && terms[i].key == key) {
                // one place: the hits chained by overlapping extents, read at the best of them
                double place = terms[i].log_lik;
                int64_t end = terms[i].end;
                if (terms[i].log_lik > best->log_lik) best = &terms[i];
                for (++i; i < terms.size() && terms[i].key == key && terms[i].start < end; ++i) {
                    place = std::max(place, terms[i].log_lik);
                    end = std::max(end, terms[i].end);
                    if (terms[i].log_lik > best->log_lik) best = &terms[i];
                }
                if (place > NEG_INF) places.add(place);
            }
            out.push_back({key, places.value(), best->count_col, best->coverage_wt});
        }
    }

    // gDNA's term: the log of the sum over every place of every key, the keys being references. `per_key` receives
    // each key's own sum.
    static double sum_over_places(std::vector<PlaceTerm>& terms, std::vector<Candidate>& per_key) {
        merge_places(terms, per_key);
        LogSumExp all;
        for (const auto& mc : per_key)
            if (mc.log_lik > NEG_INF) all.add(mc.log_lik);
        return all.value();
    }

    // How the scored fragments were routed.
    struct ScoreStats {
        int64_t deterministic = 0;                       // counted directly into the unambiguous counts
        int64_t em_unambig = 0, em_ambig_same = 0, em_ambig_opp = 0;   // EM units, by fragment class
        int64_t gated = 0;                               // no candidate survived a gate
        int64_t multimapper = 0;                         // multimapper EM units
        int64_t intergenic = 0;                          // multimappers left only intergenic places
    };

    // A multimapper's place: the group's hits whose extents overlap on one reference, chained by extent as
    // `merge_places` chains one key's hits. The best RNA term there in each pool.
    struct PlaceBest {
        double annotated = NEG_INF;
        double synthetic = NEG_INF;
        double rna() const { return std::max(annotated, synthetic); }
    };

    // One term's extent on its reference, for finding the places: `term` indexes the RNA terms, then the gDNA terms.
    struct TermSpan {
        int32_t ref, start;
        int64_t end;
        size_t term;
    };

    // The open multimapper group, which persists across chunks: alignments are scored as they arrive, and
    // flush_mm_group() prunes them within each place, merges them over places and emits.
    struct MultimapperGroup {
        int64_t fid = -1;
        bool    has_hits = false;
        std::vector<PlaceTerm> terms;
        std::vector<Candidate> merged;
        // gDNA's terms at the places it can explain. A place with a transcript candidate adds to the locus's term,
        // merged over places at the flush. Each intergenic hit is its own place.
        std::vector<PlaceTerm> gdna_terms;
        std::vector<Candidate> gdna_merged;
        std::vector<double> intergenic;
        // The flush's scratch: each term's place, each place's best, and the terms kept within their place
        std::vector<TermSpan> spans;
        std::vector<size_t> place_of;
        std::vector<PlaceBest> places;
        std::vector<PlaceTerm> kept, gdna_kept;

        void reset() {
            terms.clear();  // every vector keeps its allocation
            merged.clear();
            gdna_terms.clear();
            gdna_merged.clear();
            fid = -1;
            has_hits = false;
            intergenic.clear();
        }
    };

    // The output of one scoring pass, grown chunk by chunk.
    struct FillState {
        // CSR candidate arrays, and their offsets from {0}
        std::vector<int32_t> ti;
        std::vector<float>   ll;
        std::vector<uint8_t> ct;
        std::vector<float>   cw;
        std::vector<int64_t> offsets{0};
        int64_t cand_cur = 0;
        // Per unit
        std::vector<uint8_t> gdna_excluded;
        std::vector<float>   gdna_ll, ig_ll;
        std::vector<int64_t> fid;
        std::vector<int8_t>  fclass;
        // Deterministic unambiguous assignments (populated only when emit_annotations is true)
        std::vector<int32_t> det_ti;
        std::vector<int64_t> det_fid;
        // The fragments a hard gate dropped, and their classes (populated only when emit_annotations is true)
        std::vector<int64_t> gated_fid;
        std::vector<int8_t>  gated_fclass;
        // Multimappers whose only places left by the gates are intergenic (populated only when emit_annotations is true)
        std::vector<int64_t> intergenic_fid;
        // Unambiguous counts, [n_transcripts, ua_ncols], the caller's array
        double* ua_counts = nullptr;
        int ua_ncols = 0;
        bool emit_annotations = true;
        ScoreStats stats;
        MultimapperGroup mm;

        // Only the caller writes the count matrix. Workers record the cells
        // in input order, including repeated increments of the same cell.
        std::vector<size_t> count_cells;

        void append(const FillState& block) {
            const auto add = [](auto& to, const auto& from) { to.insert(to.end(), from.begin(), from.end()); };
            add(ti, block.ti);
            add(ll, block.ll);
            add(ct, block.ct);
            add(cw, block.cw);
            for (size_t i = 1; i < block.offsets.size(); ++i) offsets.push_back(cand_cur + block.offsets[i]);
            cand_cur += block.cand_cur;
            add(gdna_excluded, block.gdna_excluded);
            add(gdna_ll, block.gdna_ll);
            add(ig_ll, block.ig_ll);
            add(fid, block.fid);
            add(fclass, block.fclass);
            add(det_ti, block.det_ti);
            add(det_fid, block.det_fid);
            add(gated_fid, block.gated_fid);
            add(gated_fclass, block.gated_fclass);
            add(intergenic_fid, block.intergenic_fid);
            for (size_t cell : block.count_cells) ua_counts[cell] += 1.0;
            stats.deterministic += block.stats.deterministic;
            stats.em_unambig += block.stats.em_unambig;
            stats.em_ambig_same += block.stats.em_ambig_same;
            stats.em_ambig_opp += block.stats.em_ambig_opp;
            stats.gated += block.stats.gated;
            stats.multimapper += block.stats.multimapper;
            stats.intergenic += block.stats.intergenic;
        }
    };

    // The count column of a fragment of splice type `stype` and exon strand `exon_str` on transcript `t_idx`: two per
    // splice type, sense then antisense. A fragment is antisense when its read-1 orientation disagrees with the
    // library's, and sense when it has no exon strand.
    inline int32_t count_col(int stype, int exon_str, int32_t t_idx) const {
        const bool stranded = exon_str == STRAND_POS || exon_str == STRAND_NEG;
        const bool antisense = stranded && ((exon_str == t_strand_[t_idx]) == r1_antisense_);
        return stype * 2 + (antisense ? 1 : 0);
    }

    // A hit's bases past candidate entry `k`'s exons: its aligned bases (at least one) less those on the exons.
    static int32_t overhang(const ChunkPtrs& cp, int row, int64_t k) {
        const int rl = cp.r_len[row] > 0 ? static_cast<int>(cp.r_len[row]) : 1;
        return std::max(rl - static_cast<int>(cp.e_bp[k]), 0);
    }

    // Whether a hard gate drops candidate entry `k` of row `row`: overhang under the overhang gate, or a junction
    // mismatch at a price of -inf.
    inline bool gated(const ChunkPtrs& cp, int row, int64_t k) const {
        return (oh_gate_ && overhang(cp, row, k) > 0) || (jm_gate_ && cp.j_mm[k] > 0);
    }

    // The term of row `row`'s candidate entry `k`: strand, the fragment length the transcript implies, the overhang past
    // its exons, and its junction mismatches. A term the whole hit shares is the caller's. False when the entry is no
    // candidate: no exonic base, or a hard gate drops it.
    inline bool candidate_term(const ChunkPtrs& cp, int row, int64_t k, Candidate& c) const {
        const int32_t t_idx = cp.t_ind[k];
        const int32_t ebp = cp.e_bp[k];
        if (ebp <= 0) return false;
        if (gated(cp, row, k)) return false;
        const int32_t oh = overhang(cp, row, k);
        const int32_t jm = cp.j_mm[k];

        const int exon_str = cp.e_str[row];
        double log_strand = LOG_HALF;
        if (exon_str == STRAND_POS || exon_str == STRAND_NEG)
            log_strand = exon_str == t_strand_[t_idx] ? log_p_sense_ : log_p_antisense_;
        const int32_t flen = cp.f_len[k];
        const int32_t genomic_start = cp.g_sta[row];
        c.key = t_idx;
        c.log_lik = log_strand + rna_fl_.log_lik(flen) + oh * oh_log_pen_;
        c.log_lik += jm * jm_log_pen_;
        c.count_col = count_col(cp.s_type[row], exon_str, t_idx);
        c.coverage_wt = (genomic_start >= 0 && flen > 0) ? coverage_weight(genomic_start, flen, t_idx) : 1.0;
        return true;
    }

    // gDNA's term at a hit, before any term the hit shares: the gDNA length law at the genomic footprint, and ½ for a
    // strand it does not prefer.
    inline double gdna_term(int32_t footprint) const {
        return gdna_fl_.log_lik(footprint) + LOG_HALF;
    }

    // Scores one multimapper alignment from the current chunk: appends its candidates to st.mm.terms and updates the
    // group's gDNA terms.
    void score_mm_alignment(
        const ChunkPtrs& cp, int row,
        FillState& st) const
    {
        int64_t start = cp.t_off[row];
        int64_t end   = cp.t_off[row + 1];
        int n_cand    = static_cast<int>(end - start);

        int stype    = cp.s_type[row];
        // The hit's sequence and its place weight apply to every candidate at it, RNA and gDNA alike.
        const int nm = cp.nm[row], clip = cp.clip[row];
        const double log_seq = (nm > 0 ? nm * mismatch_log_pen_ : 0.0) + (clip > 0 ? clip * clip_log_pen_ : 0.0);
        const double log_w = cp.lw ? static_cast<double>(cp.lw[row]) : 0.0;
        // The hit's genomic extent, which tells a component's places apart.
        int32_t gfp_val = cp.g_fp[row];
        const int32_t hit_start = cp.g_sta[row];
        const int64_t hit_end = static_cast<int64_t>(hit_start) + std::max(gfp_val, 1);

        // gDNA's term is summed over every place it can explain, since the molecule came from one of them. A place
        // with a transcript candidate is the locus's, on the candidates' reference; a place with none is intergenic.
        // A -inf term adds nothing and is skipped, so the hits' order cannot matter. The EM applies each component's
        // rate and length.
        if (gdna_can_explain(stype))
        {
            double hit_log_ll = gdna_term(gfp_val) + log_seq + log_w;
            if (std::isfinite(hit_log_ll)) {
                if (n_cand > 0)
                    st.mm.gdna_terms.push_back({t_ref_[cp.t_ind[start]], hit_start, hit_end, hit_log_ll, 0, 0.0});
                else
                    st.mm.intergenic.push_back(hit_log_ll);
            }
        }

        st.mm.has_hits = true;

        Candidate c;
        for (int64_t k = start; k < end; ++k) {
            if (!candidate_term(cp, row, k, c)) continue;
            const double ll = c.log_lik + log_seq + log_w;
            if (std::isfinite(ll))
                st.mm.terms.push_back({c.key, hit_start, hit_end, ll, c.count_col, c.coverage_wt});
        }
    }

    // Writes one candidate to the CSR.
    static void emit(const Candidate& c, FillState& st) {
        st.ti.push_back(c.key);
        st.ll.push_back(static_cast<float>(c.log_lik));
        st.ct.push_back(static_cast<uint8_t>(c.count_col));
        st.cw.push_back(static_cast<float>(c.coverage_wt));
        ++st.cand_cur;
    }

    // Writes a one-place unit's candidates to the CSR, pruned by pool: annotated transcripts and synthetic spans are
    // each kept within `max_ll_delta_` of their own pool's best. Returns the best kept term, -inf when none is kept.
    double emit_pruned(const Candidate* c, int n, FillState& st) const {
        double annotated_best = NEG_INF;
        double synthetic_best = NEG_INF;
        for (int j = 0; j < n; ++j) {
            if (!std::isfinite(c[j].log_lik)) continue;
            double& pool_best = t_is_synthetic_[c[j].key] ? synthetic_best : annotated_best;
            pool_best = std::max(pool_best, c[j].log_lik);
        }
        double best_ll = NEG_INF;
        for (int j = 0; j < n; ++j) {
            if (!std::isfinite(c[j].log_lik)) continue;
            const double pool_best = t_is_synthetic_[c[j].key] ? synthetic_best : annotated_best;
            if (pool_best - c[j].log_lik <= max_ll_delta_) {
                emit(c[j], st);
                best_ll = std::max(best_ll, c[j].log_lik);
            }
        }
        return best_ll;
    }

    // A multimapper's terms pruned within each place, never across places: at a place, each RNA term is kept within
    // `max_ll_delta_` of its pool's best there, and the gDNA term within it of the place's best RNA, or always where
    // the place has no RNA. Every place keeps its best, so none is dropped whole, and which place the molecule came
    // from is the EM's to decide. Fills `mm.kept` and `mm.gdna_kept`.
    void keep_within_places(MultimapperGroup& mm) const {
        const size_t n_rna = mm.terms.size();
        mm.spans.clear();
        for (size_t i = 0; i < n_rna; ++i)
            mm.spans.push_back({t_ref_[mm.terms[i].key], mm.terms[i].start, mm.terms[i].end, i});
        for (size_t i = 0; i < mm.gdna_terms.size(); ++i)
            mm.spans.push_back({mm.gdna_terms[i].key, mm.gdna_terms[i].start, mm.gdna_terms[i].end, n_rna + i});
        std::sort(mm.spans.begin(), mm.spans.end(), [](const TermSpan& a, const TermSpan& b) {
            return a.ref != b.ref ? a.ref < b.ref : a.start < b.start;
        });
        mm.place_of.resize(mm.spans.size());
        mm.places.clear();
        int32_t ref = 0;
        int64_t end = 0;
        for (const TermSpan& s : mm.spans) {
            if (mm.places.empty() || s.ref != ref || s.start >= end) {
                mm.places.emplace_back();
                ref = s.ref;
                end = s.end;
            } else {
                end = std::max(end, s.end);
            }
            mm.place_of[s.term] = mm.places.size() - 1;
        }
        for (size_t i = 0; i < n_rna; ++i) {
            PlaceBest& best = mm.places[mm.place_of[i]];
            double& pool = t_is_synthetic_[mm.terms[i].key] ? best.synthetic : best.annotated;
            pool = std::max(pool, mm.terms[i].log_lik);
        }
        mm.kept.clear();
        for (size_t i = 0; i < n_rna; ++i) {
            const PlaceBest& best = mm.places[mm.place_of[i]];
            const double pool = t_is_synthetic_[mm.terms[i].key] ? best.synthetic : best.annotated;
            if (pool - mm.terms[i].log_lik <= max_ll_delta_) mm.kept.push_back(mm.terms[i]);
        }
        // A place with no RNA term reads -inf, which every gDNA term competes with.
        mm.gdna_kept.clear();
        for (size_t i = 0; i < mm.gdna_terms.size(); ++i)
            if (gdna_competes(mm.gdna_terms[i].log_lik, mm.places[mm.place_of[n_rna + i]].rna()))
                mm.gdna_kept.push_back(mm.gdna_terms[i]);
    }

    // Closes the unit whose candidates were just written: its CSR offset, identity (and class when annotating), and
    // its two gDNA terms, -inf where gDNA is no candidate. A unit gDNA is no candidate of anywhere is excluded from
    // gDNA: a spliced unit, or an unspliced one whose gDNA terms the pruning bound dropped.
    static void close_unit(FillState& st, int64_t fid, int fclass, bool has_gdna, double gdna_ll, double ig_ll) {
        st.offsets.push_back(st.cand_cur);
        st.fid.push_back(fid);
        if (st.emit_annotations) st.fclass.push_back(static_cast<int8_t>(fclass));
        st.gdna_excluded.push_back(static_cast<uint8_t>((has_gdna || ig_ll > NEG_INF) ? 0 : 1));
        st.gdna_ll.push_back(static_cast<float>(has_gdna ? gdna_ll : NEG_INF));
        st.ig_ll.push_back(static_cast<float>(ig_ll));
    }

    // A fragment no pool holds: a hard gate dropped every candidate.
    static void gate(FillState& st, int64_t fid, int fclass) {
        ++st.stats.gated;
        if (st.emit_annotations) {
            st.gated_fid.push_back(fid);
            st.gated_fclass.push_back(static_cast<int8_t>(fclass));
        }
    }

    // Closes the open multimapper group: prunes its terms within each place (`keep_within_places`), merges each
    // transcript's kept terms over its places, decides the group's outcome and resets the accumulators. The outcome is
    //   - an EM unit, when an RNA candidate survives;
    //   - intergenic gDNA, when none does but an intergenic place does: no locus holds it (gDNA at a genic place has
    //     no locus without a candidate);
    //   - gated, when no place survives.
    void flush_mm_group(FillState& st) const {
        MultimapperGroup& mm = st.mm;
        if (!mm.has_hits) return;
        keep_within_places(mm);
        merge_places(mm.kept, mm.merged);
        const int64_t emit_start = st.cand_cur;
        for (const Candidate& c : mm.merged) emit(c, st);
        // The group's two gDNA terms, each summed over its places: the locus's, over the places that kept it, and the
        // intergenic one; -inf where no place of the kind survived.
        const double gdna_ll = sum_over_places(mm.gdna_kept, mm.gdna_merged);
        // Sum the finite terms in a fixed order. Near a log sum of zero,
        // the order can affect even the float32 value sent to the EM.
        std::sort(mm.intergenic.begin(), mm.intergenic.end());
        LogSumExp background;
        for (double ll : mm.intergenic) background.add(ll);
        const double ig_ll = background.value();
        if (st.cand_cur > emit_start) {
            // The intergenic term is kept whenever a place survived: its rate and the locus's rates and lengths are not
            // in these scores, so no difference of scores bounds its posterior.
            close_unit(st, mm.fid, FRAG_MULTIMAPPER, gdna_ll > NEG_INF, gdna_ll, ig_ll);
            ++st.stats.multimapper;
        } else if (ig_ll > NEG_INF) {
            ++st.stats.intergenic;
            if (st.emit_annotations) st.intergenic_fid.push_back(mm.fid);
        } else {
            gate(st, mm.fid, FRAG_MULTIMAPPER);
        }
        mm.reset();
    }

    // A deterministic unambiguous fragment (one spliced annotated candidate), counted directly. The hard gates hold
    // here too, so the fragment is gated exactly as an EM-routed one would be.
    void count_deterministic(const ChunkPtrs& cp, int i, FillState& st) const {
        const int64_t start = cp.t_off[i];
        const int32_t t_idx = cp.t_ind[start];
        if (gated(cp, i, start)) {
            gate(st, cp.f_id[i], cp.fc[i]);
            return;
        }
        const size_t cell = static_cast<size_t>(t_idx) * st.ua_ncols + count_col(cp.s_type[i], cp.e_str[i], t_idx);
        if (st.ua_counts) st.ua_counts[cell] += 1.0;
        else st.count_cells.push_back(cell);
        if (st.emit_annotations) {
            st.det_ti.push_back(t_idx);
            st.det_fid.push_back(cp.f_id[i]);
        }
        ++st.stats.deterministic;
    }

    // An EM-routed fragment: one hit, so no sequence term (it would be common to every candidate). Every candidate is
    // scored, the pruned survivors written as the unit, and its one gDNA term kept when it competes with the unit's
    // best RNA candidate; the EM applies the locus's gDNA effective length.
    void score_em_unit(const ChunkPtrs& cp, int i, FillState& st) const {
        const int64_t start = cp.t_off[i], end = cp.t_off[i + 1];
        const int n_cand = static_cast<int>(end - start);
        Candidate scored_stack[SCORED_STACK_CAPACITY];
        std::vector<Candidate> scored_heap;
        Candidate* scored = scored_stack;
        if (n_cand > SCORED_STACK_CAPACITY) {
            scored_heap.resize(n_cand);
            scored = scored_heap.data();
        }
        int n_scored = 0;
        Candidate c;
        for (int64_t k = start; k < end; ++k)
            if (candidate_term(cp, i, k, c)) scored[n_scored++] = c;
        const int64_t emit_start = st.cand_cur;
        const double best_ll = emit_pruned(scored, n_scored, st);
        const int fclass = cp.fc[i], stype = cp.s_type[i];
        if (st.cand_cur == emit_start) {
            gate(st, cp.f_id[i], fclass);
            return;
        }
        double gdna_ll = 0.0;
        bool has_gdna = false;
        if (gdna_can_explain(stype)) {
            gdna_ll = gdna_term(cp.g_fp[i]);
            has_gdna = gdna_competes(gdna_ll, best_ll);
        }
        // One place: no intergenic reading beside a resolved hit.
        close_unit(st, cp.f_id[i], fclass, has_gdna, gdna_ll, NEG_INF);
        if (fclass == FRAG_UNAMBIG) ++st.stats.em_unambig;
        else if (fclass == FRAG_AMBIG_SAME_STRAND) ++st.stats.em_ambig_same;
        else ++st.stats.em_ambig_opp;
    }

    // Scores one range of fragments into the output. A multimapper's alignments join its open group, which the next
    // fragment of another identity closes; a fragment with no candidate is skipped and not counted as gated.
    void score_range(const ChunkPtrs& cp, int first, int last, FillState& st) const {
        for (int i = first; i < last; ++i) {
            if (cp.fc[i] == FRAG_MULTIMAPPER) {
                if (cp.f_id[i] != st.mm.fid) {
                    flush_mm_group(st);
                    st.mm.fid = cp.f_id[i];
                }
                score_mm_alignment(cp, i, st);
                continue;
            }
            flush_mm_group(st);
            if (cp.t_off[i + 1] - cp.t_off[i] <= 0) continue;
            if (cp.fc[i] == FRAG_UNAMBIG && cp.s_type[i] == SPLICE_SPLICED_ANNOT) count_deterministic(cp, i, st);
            else score_em_unit(cp, i, st);
        }
    }
};

// Fixed-block segmented array: grows in >=32 MiB mmap-backed blocks without 2x doubling reallocations,
// then streams into a single exact-sized NumPy array while immediately releasing each source block
// so physical RSS overhead during finish() stays bounded to one block (~32 MiB).
template <typename T, size_t BlockBytes = (32u << 20)>
class SegmentedVec {
    static constexpr size_t kBlockElems = std::max<size_t>(BlockBytes / sizeof(T), 1024);
    std::vector<std::unique_ptr<T[]>> blocks_;
    size_t size_ = 0;

public:
    size_t size() const noexcept { return size_; }

    void push_back(T v) {
        const size_t idx = size_ % kBlockElems;
        if (idx == 0) blocks_.emplace_back(new T[kBlockElems]);
        blocks_.back()[idx] = v;
        ++size_;
    }

    void append(const T* src, size_t n) {
        size_t copied = 0;
        while (copied < n) {
            const size_t idx = size_ % kBlockElems;
            if (idx == 0) blocks_.emplace_back(new T[kBlockElems]);
            const size_t avail = kBlockElems - idx;
            const size_t take = std::min(avail, n - copied);
            std::memcpy(blocks_.back().get() + idx, src + copied, take * sizeof(T));
            size_ += take;
            copied += take;
        }
    }

    void append(const std::vector<T>& v) {
        if (!v.empty()) append(v.data(), v.size());
    }

    void append_shifted(const std::vector<T>& offsets, T base) {
        const size_t n = offsets.size();
        for (size_t i = 1; i < n; ++i) push_back(base + offsets[i]);
    }

    nb::object to_ndarray(rigel::ThreadPool* pool = nullptr) {
        const size_t total = size_;
        std::unique_ptr<T[]> dst(new T[total]);
        T* raw = dst.get();
        size_t pos = 0;
        const size_t n_blocks = blocks_.size();
        for (size_t b = 0; b < n_blocks; ++b) {
            const size_t take = std::min(kBlockElems, total - pos);
            const T* src = blocks_[b].get();
            if (pool && pool->n_threads() > 1 && take * sizeof(T) >= (4u << 20)) {
                const size_t P = static_cast<size_t>(pool->n_threads());
                pool->run_parallel([&](int tid) {
                    const size_t t = static_cast<size_t>(tid);
                    const size_t lo = (take / P) * t + std::min(t, take % P);
                    const size_t hi = (take / P) * (t + 1) + std::min(t + 1, take % P);
                    if (hi > lo) std::memcpy(raw + pos + lo, src + lo, (hi - lo) * sizeof(T));
                });
            } else if (take > 0) {
                std::memcpy(raw + pos, src, take * sizeof(T));
            }
            blocks_[b].reset();
            pos += take;
        }
        blocks_.clear();
        size_ = 0;
        nb::capsule owner(raw, [](void* p) noexcept { delete[] static_cast<T*>(p); });
        dst.release();
        return nb::ndarray<nb::numpy, T>(raw, {total}, owner).cast();
    }
};

// Scores one chunk per score_chunk() call, so Python can free each chunk's arrays as soon as it returns; a multimapper
// group holds no reference into an earlier chunk. finish() closes the last group and returns the CSR arrays. The
// scorer and the unambiguous counts are kept alive by the binding for as long as this object lives.
class StreamingScorer {
    const NativeFragmentScorer& scorer_;
    NativeFragmentScorer::FillState st_;
    bool finished_ = false;
    int n_threads_;
    std::unique_ptr<rigel::ThreadPool> pool_;
    std::vector<NativeFragmentScorer::FillState> parts_;
    bool pack_coverage_;
    bool pack_likelihoods_;
    rigel::PackedCoverage coverage_;
    rigel::PackedLikelihoods likelihoods_;

    // Segmented global outputs eliminate 4->8 GiB std::vector doubling copies during deep library scoring.
    SegmentedVec<int32_t> ti_;
    SegmentedVec<float> ll_;
    SegmentedVec<uint8_t> ct_;
    SegmentedVec<float> cw_;
    SegmentedVec<int64_t> offsets_;
    int64_t cand_total_ = 0;
    SegmentedVec<uint8_t> gdna_excluded_;
    SegmentedVec<float> gdna_ll_, ig_ll_;
    SegmentedVec<int64_t> fid_;
    SegmentedVec<int8_t> fclass_;
    SegmentedVec<int32_t> det_ti_;
    SegmentedVec<int64_t> det_fid_;
    SegmentedVec<int64_t> gated_fid_;
    SegmentedVec<int8_t> gated_fclass_;
    SegmentedVec<int64_t> intergenic_fid_;

    void drain_state(NativeFragmentScorer::FillState& s) {
        ti_.append(s.ti);
        ct_.append(s.ct);
        if (pack_likelihoods_) likelihoods_.append(s.ll);
        else ll_.append(s.ll);
        if (pack_coverage_) coverage_.append(s.cw);
        else cw_.append(s.cw);
        offsets_.append_shifted(s.offsets, cand_total_);
        cand_total_ += s.cand_cur;
        gdna_excluded_.append(s.gdna_excluded);
        gdna_ll_.append(s.gdna_ll);
        ig_ll_.append(s.ig_ll);
        fid_.append(s.fid);
        fclass_.append(s.fclass);
        det_ti_.append(s.det_ti);
        det_fid_.append(s.det_fid);
        gated_fid_.append(s.gated_fid);
        gated_fclass_.append(s.gated_fclass);
        intergenic_fid_.append(s.intergenic_fid);
        for (size_t cell : s.count_cells) st_.ua_counts[cell] += 1.0;

        s.ti.clear();
        s.ll.clear();
        s.ct.clear();
        s.cw.clear();
        s.offsets.resize(1);
        s.offsets[0] = 0;
        s.cand_cur = 0;
        s.gdna_excluded.clear();
        s.gdna_ll.clear();
        s.ig_ll.clear();
        s.fid.clear();
        s.fclass.clear();
        s.det_ti.clear();
        s.det_fid.clear();
        s.gated_fid.clear();
        s.gated_fclass.clear();
        s.intergenic_fid.clear();
        s.count_cells.clear();
    }

    rigel::ThreadPool* ensure_pool() {
        if (n_threads_ <= 1) return nullptr;
        if (!pool_) pool_ = std::make_unique<rigel::ThreadPool>(n_threads_);
        return pool_.get();
    }

    // Stop between fragments. Bound temporary output by rows and candidates
    // per worker, except that an arbitrarily long multimapper stays whole.
    static int block_end(const NativeFragmentScorer::ChunkPtrs& cp, int start, int rows) {
        constexpr int MAX_CANDIDATES = 1 << 17;
        int stop = start + std::min(rows, cp.N - start);
        if (cp.t_off[stop] - cp.t_off[start] > MAX_CANDIDATES) {
            const auto* next = std::upper_bound(cp.t_off + start + 1, cp.t_off + stop,
                                                cp.t_off[start] + MAX_CANDIDATES);
            stop = std::max(start + 1, static_cast<int>(next - cp.t_off) - 1);
        }
        while (stop < cp.N && cp.fc[stop - 1] == FRAG_MULTIMAPPER && cp.fc[stop] == FRAG_MULTIMAPPER &&
               cp.f_id[stop - 1] == cp.f_id[stop])
            ++stop;
        return stop;
    }

    void score(const NativeFragmentScorer::ChunkPtrs& cp) {
        constexpr int MIN_ROWS = 4096;
        constexpr int MAX_ROWS = 16384;
        const int n = std::min({n_threads_, cp.N / MIN_ROWS, 32});
        if (n < 2) {
            scorer_.score_range(cp, 0, cp.N, st_);
            drain_state(st_);
            return;
        }

        // The first block continues the previous chunk's open group in st_.
        // All other blocks start on a new fragment and use private outputs.
        // Only the very last group can carry over to the next chunk.
        rigel::ThreadPool* pool = ensure_pool();
        const int pool_n = std::min(n, pool->n_threads());
        std::vector<int> split(pool_n + 1);
        for (int first = 0; first < cp.N;) {
            const int rows = std::clamp((cp.N - first) / pool_n, MIN_ROWS, MAX_ROWS);
            split[0] = first;
            int blocks = 0;
            while (blocks < pool_n && split[blocks] < cp.N) {
                split[blocks + 1] = block_end(cp, split[blocks], rows);
                ++blocks;
            }
            const size_t n_parts = static_cast<size_t>(blocks - 1);
            if (parts_.size() < n_parts) parts_.resize(n_parts);
            pool->run_parallel([&](int tid) {
                if (tid >= blocks) return;
                auto& out = tid == 0 ? st_ : parts_[static_cast<size_t>(tid - 1)];
                if (tid != 0) {
                    out.ua_ncols = st_.ua_ncols;
                    out.emit_annotations = st_.emit_annotations;
                    out.stats = {};
                    out.mm.reset();
                }
                scorer_.score_range(cp, split[tid], split[tid + 1], out);
                if (split[tid + 1] < cp.N) scorer_.flush_mm_group(out);
            });
            drain_state(st_);
            for (size_t p = 0; p < n_parts; ++p) {
                auto& part = parts_[p];
                drain_state(part);
                st_.stats.deterministic += part.stats.deterministic;
                st_.stats.em_unambig += part.stats.em_unambig;
                st_.stats.em_ambig_same += part.stats.em_ambig_same;
                st_.stats.em_ambig_opp += part.stats.em_ambig_opp;
                st_.stats.gated += part.stats.gated;
                st_.stats.multimapper += part.stats.multimapper;
                st_.stats.intergenic += part.stats.intergenic;
            }
            first = split[blocks];
            if (first == cp.N && n_parts > 0) st_.mm = std::move(parts_[n_parts - 1].mm);
        }
    }

public:
    // The count matrix is checked here, once: one row per transcript and one column per (splice type, strand), so a
    // deterministic count lands in it unguarded.
    StreamingScorer(NativeFragmentScorer& scorer, f64_2d_out unambig_counts, bool emit_annotations, int n_threads,
                    bool pack_coverage, bool pack_likelihoods)
        : scorer_(scorer), n_threads_(rigel::thread_budget(n_threads)),
          pack_coverage_(pack_coverage), pack_likelihoods_(pack_likelihoods) {
        if (n_threads < 0) throw std::invalid_argument("StreamingScorer: n_threads must be non-negative");
        if (unambig_counts.shape(0) != scorer.t_strand_.size() ||
            unambig_counts.shape(1) != 2 * rigel::NUM_SPLICE_TYPES)
            throw std::invalid_argument("StreamingScorer: unambig_counts is not (n_transcripts, 2 x splice types)");
        st_.ua_counts = unambig_counts.data();
        st_.ua_ncols = static_cast<int>(unambig_counts.shape(1));
        st_.emit_annotations = emit_annotations;
        offsets_.push_back(0);
    }

    // One chunk's arrays, by name (`FinalizedChunk.to_scoring_arrays`); `log_weight`, each row's place weight, is
    // optional and reads 0. Lengths, CSR monotonicity, transcript indices and splice types are validated once here so
    // the scoring loops run unguarded.
    void score_chunk(nb::dict arrays) {
        if (finished_) throw std::runtime_error("StreamingScorer: score_chunk called after finish");
        const auto t_off_arr  = chunk_array_view<int32_t>(arrays, "t_offsets");
        const auto t_ind_arr  = chunk_array_view<int32_t>(arrays, "t_indices");
        const auto f_len_arr  = chunk_array_view<int32_t>(arrays, "frag_lengths");
        const auto e_bp_arr   = chunk_array_view<uint16_t>(arrays, "exon_bp");
        const auto j_mm_arr   = chunk_array_view<uint16_t>(arrays, "junction_mismatches");
        const auto s_type_arr = chunk_array_view<uint8_t>(arrays, "splice_type");
        const auto e_str_arr  = chunk_array_view<uint8_t>(arrays, "align_strand");
        const auto fc_arr     = chunk_array_view<uint8_t>(arrays, "fragment_classes");
        const auto f_id_arr   = chunk_array_view<int64_t>(arrays, "frag_id");
        const auto r_len_arr  = chunk_array_view<uint16_t>(arrays, "read_length");
        const auto g_fp_arr   = chunk_array_view<int32_t>(arrays, "genomic_footprint");
        const auto g_sta_arr  = chunk_array_view<int32_t>(arrays, "genomic_start");
        const auto nm_arr     = chunk_array_view<uint16_t>(arrays, "nm");
        const auto clip_arr   = chunk_array_view<uint16_t>(arrays, "clip");

        const size_t n_rows = s_type_arr.shape(0);
        if (n_rows > static_cast<size_t>(std::numeric_limits<int>::max()))
            throw std::overflow_error("StreamingScorer: chunk row count exceeds int limit");
        if (e_str_arr.shape(0) != n_rows || fc_arr.shape(0) != n_rows || f_id_arr.shape(0) != n_rows ||
            r_len_arr.shape(0) != n_rows || g_fp_arr.shape(0) != n_rows || g_sta_arr.shape(0) != n_rows ||
            nm_arr.shape(0) != n_rows || clip_arr.shape(0) != n_rows)
            throw std::invalid_argument("StreamingScorer: per-row chunk arrays must share length");

        Array1<float> lw_arr;
        const float* lw_ptr = nullptr;
        if (arrays.contains("log_weight") && !arrays["log_weight"].is_none()) {
            lw_arr = chunk_array_view<float>(arrays, "log_weight");
            if (lw_arr.shape(0) != n_rows)
                throw std::invalid_argument("StreamingScorer: log_weight length must equal chunk row count");
            lw_ptr = lw_arr.data();
        }

        if (t_off_arr.shape(0) != n_rows + 1)
            throw std::invalid_argument("StreamingScorer: t_offsets must have length n_rows + 1");
        const int32_t* t_off = t_off_arr.data();
        if (t_off[0] != 0)
            throw std::invalid_argument("StreamingScorer: t_offsets must start at 0");
        const size_t n_cand = static_cast<size_t>(t_off[n_rows]);
        if (t_off[n_rows] < 0)
            throw std::invalid_argument("StreamingScorer: t_offsets must be non-decreasing");
        if (t_ind_arr.shape(0) != n_cand || f_len_arr.shape(0) != n_cand || e_bp_arr.shape(0) != n_cand ||
            j_mm_arr.shape(0) != n_cand)
            throw std::invalid_argument("StreamingScorer: candidate arrays must match t_offsets[-1]");
        const size_t n_t = scorer_.t_strand_.size();
        const int32_t* t_ind = t_ind_arr.data();
        const uint8_t* s_type = s_type_arr.data();

        NativeFragmentScorer::ChunkPtrs cp{};
        cp.t_off  = t_off;
        cp.t_ind  = t_ind;
        cp.f_len  = f_len_arr.data();
        cp.e_bp   = e_bp_arr.data();
        cp.j_mm   = j_mm_arr.data();
        cp.s_type = s_type;
        cp.e_str  = e_str_arr.data();
        cp.fc     = fc_arr.data();
        cp.f_id   = f_id_arr.data();
        cp.r_len  = r_len_arr.data();
        cp.g_fp   = g_fp_arr.data();
        cp.g_sta  = g_sta_arr.data();
        cp.nm     = nm_arr.data();
        cp.clip   = clip_arr.data();
        cp.lw     = lw_ptr;
        cp.N      = static_cast<int>(n_rows);

        int err_kind = 0;  // 1: t_off decreasing, 2: splice_type, 3: t_ind
        {
            nb::gil_scoped_release release;
            rigel::ThreadPool* pool = (n_threads_ > 1 && (n_rows >= 65536 || n_cand >= 262144)) ? ensure_pool() : nullptr;
            if (pool) {
                const size_t P = static_cast<size_t>(pool->n_threads());
                std::vector<int> errs(P, 0);
                pool->run_parallel([&](int tid) {
                    const size_t t = static_cast<size_t>(tid);
                    const size_t r0 = (n_rows / P) * t + std::min(t, n_rows % P);
                    const size_t r1 = (n_rows / P) * (t + 1) + std::min(t + 1, n_rows % P);
                    int e = 0;
                    for (size_t i = r0; i < r1; ++i) {
                        if (t_off[i + 1] < t_off[i]) { e = 1; break; }
                        if (s_type[i] >= rigel::NUM_SPLICE_TYPES) { e = 2; break; }
                    }
                    if (!e) {
                        const size_t c0 = (n_cand / P) * t + std::min(t, n_cand % P);
                        const size_t c1 = (n_cand / P) * (t + 1) + std::min(t + 1, n_cand % P);
                        for (size_t k = c0; k < c1; ++k) {
                            if (t_ind[k] < 0 || static_cast<size_t>(t_ind[k]) >= n_t) { e = 3; break; }
                        }
                    }
                    errs[t] = e;
                });
                for (int e : errs) if (e && (!err_kind || e < err_kind)) err_kind = e;
            } else {
                for (size_t i = 0; i < n_rows; ++i) {
                    if (t_off[i + 1] < t_off[i]) { err_kind = 1; break; }
                    if (s_type[i] >= rigel::NUM_SPLICE_TYPES) { err_kind = 2; break; }
                }
                if (!err_kind) {
                    for (size_t k = 0; k < n_cand; ++k) {
                        if (t_ind[k] < 0 || static_cast<size_t>(t_ind[k]) >= n_t) { err_kind = 3; break; }
                    }
                }
            }
            if (!err_kind) {
                try {
                    score(cp);
                } catch (...) {
                    finished_ = true;  // partial output cannot be resumed or published
                    throw;
                }
            }
        }
        if (err_kind == 1) throw std::invalid_argument("StreamingScorer: t_offsets must be non-decreasing");
        if (err_kind == 2) throw std::invalid_argument("StreamingScorer: splice_type out of range");
        if (err_kind == 3) throw std::invalid_argument("StreamingScorer: candidate transcript index out of range");
    }

    // Everything the pass produced, each by its name (`routing._Routed`'s fields), handed over without a copy.
    nb::dict finish() {
        if (finished_) throw std::runtime_error("StreamingScorer: finish called twice");
        finished_ = true;
        scorer_.flush_mm_group(st_);
        drain_state(st_);  // the last group may have emitted more candidates
        st_.mm = NativeFragmentScorer::MultimapperGroup{};
        std::vector<NativeFragmentScorer::FillState>().swap(parts_);
        rigel::ThreadPool* pool = pool_.get();
        const auto& n = st_.stats;
        nb::dict out;
        // the EM units: their candidates (CSR), then one entry per unit
        out["offsets"] = offsets_.to_ndarray(pool);
        out["t_indices"] = ti_.to_ndarray(pool);
        if (pack_likelihoods_)
            out["log_liks"] = nb::cast(std::move(likelihoods_));
        else
            out["log_liks"] = ll_.to_ndarray(pool);
        out["count_cols"] = ct_.to_ndarray(pool);
        if (pack_coverage_)
            out["coverage_weights"] = nb::cast(std::move(coverage_));
        else
            out["coverage_weights"] = cw_.to_ndarray(pool);
        out["gdna_excluded"] = gdna_excluded_.to_ndarray(pool);
        out["gdna_log_liks"] = gdna_ll_.to_ndarray(pool);
        out["intergenic_log_liks"] = ig_ll_.to_ndarray(pool);
        out["frag_ids"] = fid_.to_ndarray(pool);
        out["frag_classes"] = fclass_.to_ndarray(pool);
        // the fragments routed without the EM: deterministic, gated, and the multimappers left only intergenic places
        out["det_tids"] = det_ti_.to_ndarray(pool);
        out["det_fids"] = det_fid_.to_ndarray(pool);
        out["gated_fids"] = gated_fid_.to_ndarray(pool);
        out["gated_classes"] = gated_fclass_.to_ndarray(pool);
        out["intergenic_fids"] = intergenic_fid_.to_ndarray(pool);
        pool_.reset();
        // the routing counts
        out["n_deterministic"] = n.deterministic;
        out["n_em_unambig"] = n.em_unambig;
        out["n_em_ambig_same_strand"] = n.em_ambig_same;
        out["n_em_ambig_opp_strand"] = n.em_ambig_opp;
        out["n_gated"] = n.gated;
        out["n_em_multimapper"] = n.multimapper;
        out["n_intergenic"] = n.intergenic;
        return out;
    }
};

template <typename Column>
static void bind_column(nb::module_& m, const char* type, const char* scatter, const char* field) {
    nb::class_<Column>(m, type)
        .def("__len__", &Column::size)
        .def("all_finite", &Column::all_finite)
        .def("take", [](const Column& col, Array1<int64_t> indices) {
            // Read only the nominated candidates, even in a very large locus.
            if (indices.shape(0) && reinterpret_cast<uintptr_t>(indices.data()) % alignof(int64_t))
                throw std::invalid_argument("unaligned packed column indices");
            const int64_t size = static_cast<int64_t>(col.size());
            std::vector<float> values;
            values.reserve(indices.shape(0));
            for (size_t i = 0; i < indices.shape(0); ++i) {
                int64_t j = indices.data()[i];
                if (j < 0) j += size;
                if (j < 0 || j >= size) throw nb::index_error("packed column index out of range");
                values.push_back(col[static_cast<size_t>(j)]);
            }
            return vec_to_ndarray(std::move(values));
        }, nb::arg("indices").noconvert())
        .def_prop_ro("nbytes", &Column::nbytes);
    m.def(scatter,
          [](const Column& values, Array1<int64_t> offsets, nb::list units, nb::list destinations,
             int n_loci, int n_threads, bool keep_packed) {
              if (keep_packed)
                  return rigel::scatter_column<float>(
                      values.size(), offsets, units, destinations, n_loci, n_threads,
                      [&](const int64_t* out, size_t n, const auto& start, rigel::ScatterRows& rows) {
                          return nb::cast(values.gather_parallel(
                              out, n, start, [&](size_t work, const auto& fn) { rows.run(work, fn); }));
                      });
              return rigel::scatter_segments<float>(
                  values.size(), offsets, units, destinations, n_loci, n_threads,
                  [&](float* dst, size_t start, size_t n) { values.copy(dst, start, n); });
          },
          nb::arg(field), nb::arg("offsets").noconvert(), nb::arg("units"), nb::arg("destinations"),
          nb::arg("n_loci"), nb::arg("n_threads") = 1, nb::arg("keep_packed") = false);
}

NB_MODULE(_scoring_impl, m) {
    m.doc() = "The fragment scorer: per-fragment candidate likelihoods, streamed chunk by chunk into the EM's units.";

    nb::class_<NativeFragmentScorer>(m, "NativeFragmentScorer")
        .def(nb::init<
                 double, double, bool, double, double, double,
                 nb::object, nb::object,
                 i8_1d, i32_1d,
                 i32_1d, i32_1d, i32_1d, i32_1d,
                 u8_1d, i32_1d, double>(),
             nb::arg("log_p_sense"),
             nb::arg("log_p_antisense"),
             nb::arg("r1_antisense"),
             nb::arg("overhang_log_penalty"),
             nb::arg("mismatch_log_penalty"),
             nb::arg("clip_log_penalty"),
             nb::arg("fl_log_prob").none(),
             nb::arg("gdna_fl_log_prob").none(),
             nb::arg("t_strand_arr"),
             nb::arg("t_length_arr"),
             nb::arg("exon_offsets"),
             nb::arg("exon_starts"),
             nb::arg("exon_ends"),
             nb::arg("exon_cumsum"),
             nb::arg("t_is_synthetic_arr"),
             nb::arg("t_ref_arr"),
             nb::arg("pruning_max_ll_delta"));

    bind_column<rigel::PackedCoverage>(m, "PackedCoverage", "scatter_coverage", "weights");
    bind_column<rigel::PackedLikelihoods>(m, "PackedLikelihoods", "scatter_likelihoods", "log_liks");

    nb::class_<StreamingScorer>(m, "StreamingScorer")
        .def(nb::init<NativeFragmentScorer&, f64_2d_out, bool, int, bool, bool>(),
             nb::arg("scorer"), nb::arg("unambig_counts").noconvert(),
             nb::arg("emit_annotations") = true, nb::arg("n_threads") = 1,
             nb::arg("pack_coverage") = false, nb::arg("pack_likelihoods") = false,
             nb::keep_alive<1, 2>(), nb::keep_alive<1, 3>())
        .def("score_chunk", &StreamingScorer::score_chunk, nb::arg("arrays"))
        .def("finish", &StreamingScorer::finish);

    // The fragment classes this scorer routes on, the one definition rigel.buffer reads
    m.attr("FRAG_UNAMBIG")           = rigel::FRAG_UNAMBIG;
    m.attr("FRAG_AMBIG_SAME_STRAND") = rigel::FRAG_AMBIG_SAME_STRAND;
    m.attr("FRAG_AMBIG_OPP_STRAND")  = rigel::FRAG_AMBIG_OPP_STRAND;
    m.attr("FRAG_MULTIMAPPER")       = rigel::FRAG_MULTIMAPPER;

    rigel::bind_testing(m.def_submodule("testing", "The scorer's constants, bound for the parity tests."));
}
