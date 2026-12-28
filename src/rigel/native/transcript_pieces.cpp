// transcript_pieces.cpp — every transcript's observable pieces and the cuts between them
// (`calibration/capture_eff_length.transcript_pieces`).
//
// A transcript is walked exon by exon and region by region, in its own coordinates, where a masked base counts as any
// other. The transcripts are walked twice: once to count their rows, so that the arrays are made whole and each knows its
// place in them, and once to write. Every number is a count of bases, exact in a double.
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include "ndarray_util.h"
#include "thread_pool.h"

namespace nb = nanobind;

namespace {

using Index = rigel::Array1<int64_t>;
using Runs = nb::ndarray<const int64_t, nb::shape<-1, 3>, nb::c_contig>;

// Transcripts a thread takes at a time: a unit of work, on which no result depends. A few tenths of a millisecond.
constexpr int64_t TRANSCRIPTS_PER_TASK = 256;

// The exons of the transcripts, the regions each covers and the masked runs of the genome.
struct Annotation {
    const int64_t *offsets, *ref, *start, *end, *first_region, *past_region;  // an exon's regions are [first, past)
    const int64_t *region_start, *region_end;
    const int64_t* mask;  // (reference, start, end) a run, ascending
    int64_t n_masked;
};

// A stretch of a transcript inside one exon and one region that holds no masked base: [from, to) of the transcript.
struct Piece {
    int64_t region, exon, from, to;
};

// The rows a transcript fills, or the first of them.
struct Rows {
    int64_t pieces = 0, cuts = 0, runs = 0;
};

// Transcript t's pieces in genomic order, and the bases the mask took from it.
int64_t pieces_of(const Annotation& A, int64_t t, std::vector<Piece>& out) {
    out.clear();
    int64_t at = 0, observed = 0;
    for (int64_t x = A.offsets[t]; x < A.offsets[t + 1]; ++x) {
        if (A.ref[x] < 0 || A.past_region[x] <= A.first_region[x]) continue;
        // the first masked run that ends past the exon's start
        const auto ends_by = [&](int64_t m, int64_t base) {
            return A.mask[3 * m] < A.ref[x] || (A.mask[3 * m] == A.ref[x] && A.mask[3 * m + 2] <= base);
        };
        int64_t run = 0;
        for (int64_t past = A.n_masked; run < past;) {
            const int64_t mid = run + (past - run) / 2;
            if (ends_by(mid, A.start[x])) run = mid + 1;
            else past = mid;
        }
        for (int64_t r = A.first_region[x]; r < A.past_region[x]; ++r) {
            const int64_t from = std::max(A.region_start[r], A.start[x]), to = std::min(A.region_end[r], A.end[x]);
            const auto keep = [&](int64_t a, int64_t b) {
                if (b > a) out.push_back({r, x, at + a - from, at + b - from}), observed += b - a;
            };
            while (run < A.n_masked && ends_by(run, from)) ++run;
            int64_t open = from;
            for (int64_t m = run; m < A.n_masked && A.mask[3 * m] == A.ref[x] && A.mask[3 * m + 1] < to; ++m) {
                keep(open, A.mask[3 * m + 1]);
                open = std::max(open, A.mask[3 * m + 2]);
            }
            keep(open, to);
            at += to - from;
        }
    }
    return at - observed;
}

bool joined(const std::vector<Piece>& p, size_t i) { return i + 1 < p.size() && p[i + 1].from == p[i].to; }

// Whether the cut after piece i is a junction: the next piece lies in another exon, with a region between them.
bool is_junction(const std::vector<Piece>& p, size_t i) {
    return p[i].exon != p[i + 1].exon && p[i + 1].region > p[i].region + 1;
}

// An array the caller's thread makes and any thread may fill: numpy's, once handed over.
template <typename T>
struct Column {
    std::unique_ptr<T[]> data;
    int64_t n;
    explicit Column(int64_t n_) : data(new T[static_cast<size_t>(n_)]), n(n_) {}
    T& operator[](int64_t i) { return data[static_cast<size_t>(i)]; }
    nb::object array() {
        nb::capsule owner(data.get(), [](void* p) noexcept { delete[] static_cast<T*>(p); });
        return nb::ndarray<nb::numpy, T>(data.release(), {static_cast<size_t>(n)}, owner).cast();
    }
};

// The fields of `capture_eff_length.TranscriptPieces`.
struct Columns {
    Column<int64_t> t, piece;  // one a piece: its transcript and its region
    Column<double> length;
    Column<int64_t> cut_row;  // one a cut: the piece below it
    Column<double> through, rest;  // the bases of its run below it and above it
    Column<bool> junction;
    Column<int64_t> run_t;  // one a run
    Column<double> run_length;
    Column<double> masked;  // one a transcript: the bases the mask took from it
    Column<double> home_lo, home_hi;  // one a cut: the bases of its home below it and above it
    Column<int64_t> leave_lo, leave_hi;  // and the junctions, cuts too, that end its home there, or -1

    Columns(const Rows& n, int64_t transcripts)
        : t(n.pieces), piece(n.pieces), length(n.pieces), cut_row(n.cuts), through(n.cuts), rest(n.cuts),
          junction(n.cuts), run_t(n.runs), run_length(n.runs), masked(transcripts), home_lo(n.cuts), home_hi(n.cuts),
          leave_lo(n.cuts), leave_hi(n.cuts) {}

    // Writes one transcript, from its first rows on.
    void write(int64_t transcript, const std::vector<Piece>& p, Rows at) {
        for (size_t i = 0; i < p.size(); ++i) {
            const int64_t row = at.pieces + static_cast<int64_t>(i);
            t[row] = transcript, piece[row] = p[i].region, length[row] = static_cast<double>(p[i].to - p[i].from);
        }
        for (size_t first = 0, last; first < p.size(); first = last + 1) {  // a run: pieces no masked base parts
            for (last = first; joined(p, last);) ++last;
            const int64_t run_from = p[first].from, run_to = p[last].to;
            run_t[at.runs] = transcript, run_length[at.runs++] = static_cast<double>(run_to - run_from);
            int64_t below = -1;  // the junction that ends the exon below, a cut
            for (size_t from = first, to; from <= last; from = to + 1) {  // an exon: pieces contiguous cuts join
                for (to = from; to < last && !is_junction(p, to);) ++to;
                const int64_t exon_from = p[from].from, exon_to = p[to].to;
                const int64_t above = to < last ? at.cuts + static_cast<int64_t>(to - from) : -1;
                if (below >= 0)  // that junction's home ends where this exon does
                    home_hi[below] = static_cast<double>(exon_to - exon_from), leave_hi[below] = above;
                for (size_t i = from; i <= to && i < last; ++i) {
                    const int64_t cut = at.cuts++, here = p[i].to;
                    cut_row[cut] = at.pieces + static_cast<int64_t>(i), junction[cut] = i == to;
                    through[cut] = static_cast<double>(here - run_from), rest[cut] = static_cast<double>(run_to - here);
                    home_lo[cut] = static_cast<double>(here - exon_from), leave_lo[cut] = below;
                    home_hi[cut] = static_cast<double>(exon_to - here), leave_hi[cut] = above;
                }
                below = above;
            }
        }
    }
};

nb::object cut_transcripts(Index offsets, Index ref, Index start, Index end, Index first_region, Index past_region,
                           int64_t first, int64_t past, Index region_start, Index region_end, Runs mask, int n_threads) {
    const size_t exons = ref.shape(0), regions = region_start.shape(0);
    for (const Index* a : {&start, &end, &first_region, &past_region})
        if (a->shape(0) != exons) throw std::invalid_argument("cut_transcripts: one entry an exon in every array");
    if (region_end.shape(0) != regions) throw std::invalid_argument("cut_transcripts: a region has a start and an end");
    if (first < 0 || past < first || static_cast<size_t>(past) >= offsets.shape(0))
        throw std::invalid_argument("cut_transcripts: no such transcripts");
    if (n_threads < 0) throw std::invalid_argument("cut_transcripts: n_threads must be >= 0 (0: every core)");
    const Annotation A{offsets.data(), ref.data(), start.data(), end.data(), first_region.data(), past_region.data(),
                       region_start.data(), region_end.data(), mask.data(), static_cast<int64_t>(mask.shape(0))};
    for (int64_t t = first; t < past; ++t)
        if (A.offsets[t] < 0 || A.offsets[t + 1] < A.offsets[t] || static_cast<size_t>(A.offsets[t + 1]) > exons)
            throw std::invalid_argument("cut_transcripts: the offsets do not address the exons");
    for (int64_t x = A.offsets[first]; x < A.offsets[past]; ++x)
        if (A.past_region[x] > A.first_region[x] &&
            (A.first_region[x] < 0 || static_cast<size_t>(A.past_region[x]) > regions))
            throw std::invalid_argument("cut_transcripts: an exon covers no such region");

    const int64_t n = past - first;
    std::vector<Rows> at(static_cast<size_t>(n) + 1);  // each transcript's first rows, once counted
    std::unique_ptr<Columns> out;
    {
        nb::gil_scoped_release release;
        const int64_t tasks = std::max<int64_t>((n + TRANSCRIPTS_PER_TASK - 1) / TRANSCRIPTS_PER_TASK, 1);
        rigel::ThreadPool pool(static_cast<int>(std::min<int64_t>(tasks, rigel::thread_budget(n_threads))));
        std::vector<int64_t> taken(static_cast<size_t>(n));
        const auto over_transcripts = [&](auto&& body) {
            std::atomic<int64_t> next{0};
            pool.run_parallel([&](int) {
                std::vector<Piece> p;  // the thread's own
                for (int64_t i; (i = next.fetch_add(TRANSCRIPTS_PER_TASK, std::memory_order_relaxed)) < n;)
                    for (int64_t q = i; q < std::min(n, i + TRANSCRIPTS_PER_TASK); ++q) {
                        taken[q] = pieces_of(A, first + q, p);
                        body(q, p);
                    }
            });
        };
        over_transcripts([&](int64_t q, const std::vector<Piece>& p) {
            Rows& held = at[q + 1];
            held.pieces = static_cast<int64_t>(p.size());
            for (size_t i = 0; i < p.size(); ++i) (joined(p, i) ? held.cuts : held.runs) += 1;
        });
        for (int64_t q = 0; q < n; ++q)
            at[q + 1].pieces += at[q].pieces, at[q + 1].cuts += at[q].cuts, at[q + 1].runs += at[q].runs;
        out = std::make_unique<Columns>(at[n], n);
        over_transcripts([&](int64_t q, const std::vector<Piece>& p) {
            out->masked[q] = static_cast<double>(taken[q]);
            out->write(first + q, p, at[q]);
        });
    }
    Columns& c = *out;
    return nb::make_tuple(c.t.array(), c.piece.array(), c.length.array(), c.cut_row.array(), c.through.array(),
                          c.rest.array(), c.junction.array(), c.run_t.array(), c.run_length.array(), c.masked.array(),
                          c.home_lo.array(), c.home_hi.array(), c.leave_lo.array(), c.leave_hi.array());
}

}  // namespace

NB_MODULE(_frame_impl, m) {
    m.doc() = "The transcripts' pieces, on which the capture-aware lengths are read. Bit-identical at every thread count.";
    m.def("cut_transcripts", &cut_transcripts, nb::arg("offsets"), nb::arg("ref"), nb::arg("start"), nb::arg("end"),
          nb::arg("first_region"), nb::arg("past_region"), nb::arg("first"), nb::arg("past"), nb::arg("region_start"),
          nb::arg("region_end"), nb::arg("mask"), nb::arg("n_threads") = 1,
          "The observable pieces of the transcripts [first, past) and the cuts between them, as the fields of "
          "`capture_eff_length.TranscriptPieces` in their order. An exon, a row of ref, start and end, covers the regions "
          "[first_region, past_region); `mask` is the masked runs, (reference, start, end), ascending.");
}
