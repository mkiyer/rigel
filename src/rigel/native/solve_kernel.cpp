// solve_kernel.cpp — the calibration solve's native module, `_solve_impl`. One call runs a whole sweep over the locus
// blocks on a thread pool, with ψ's kernel (`psi_kernel.h`) and the composition transfer's (`transfer_kernel.h`) as its
// pieces. The gates read the same kernels through `_solve_impl.testing` (testing/solve.cpp).
//
//   solve_blocks     the sweep. Per locus block: which slots are requested and which have evidence of their own, the
//                    message layer (builders, solve, and of the two passes what it reads; skipped under the silent
//                    policy), the one ψ solve of each requested slot (with its no-RNA atom, where the call hands one),
//                    the write-back on the owned slots, `has_composition`, and the counts of the backbone's assertions.
//                    An intron's abundance row and a message are made when they are first read. Each block runs on one
//                    pool thread with that thread's arena; the belief is written in place and the diagnostics captured
//                    on request. Bit-identical at every thread count: a block's arithmetic does not depend on its
//                    thread, and only integer counts are reduced across blocks (`sweep.solve_chain`).
//   departure_evidence  the evidence of each intron's own strands on its departure (`intron_departure.py`).
//   side_shares      the cut shares the effective lengths are built from (`cut_shares.cpp`).
//   rows             `read_column`, `ARM_EPS` and `T_NATS`, the kernel's values its Python readers share.

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <memory>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include "constants.h"
#include "ndarray_util.h"
#include "psi_kernel.h"
#include "tilt_cache.h"
#include "solve_bindings.h"
#include "thread_pool.h"
#include "transfer_kernel.h"
#include "transfer_store.h"
#include "testing/bind_testing.h"

namespace nb = nanobind;
using namespace transfer_kernel;
using namespace solve_bindings;
using rigel::bool_ndarray;
using rigel::vec_to_ndarray;

namespace {

// A contiguous array can start at an arbitrary byte offset. Compare byte
// ranges, including across different dtypes, before workers touch the data.
struct Buffer {
    uintptr_t begin = 0, end = 0;

    template <typename... Args>
    Buffer(const nb::ndarray<Args...>& a) {
        if (!a.is_valid() || !a.size()) return;
        using Scalar = typename nb::ndarray<Args...>::Scalar;
        begin = reinterpret_cast<uintptr_t>(aligned_data(a));
        if (a.size() > (std::numeric_limits<uintptr_t>::max() - begin) / sizeof(Scalar))
            throw std::invalid_argument("solver array exceeds addressable memory");
        end = begin + a.size() * sizeof(Scalar);
    }

    bool overlaps(Buffer other) const { return begin < other.end && other.begin < end; }
};

// Inputs may share storage. Every written byte belongs to one output and
// must stay separate from all inputs, including a neighbour's halo.
class OutputBuffers {
    std::vector<Buffer> writes_;

public:
    OutputBuffers(std::initializer_list<Buffer> outputs) {
        writes_.reserve(outputs.size());
        for (Buffer output : outputs) {
            check({output});
            writes_.push_back(output);
        }
    }

    void check(std::initializer_list<Buffer> inputs) const {
        for (Buffer input : inputs)
            for (Buffer output : writes_)
                if (input.overlaps(output))
                    throw std::invalid_argument("solver output overlaps another array");
    }
};

// After check_grid has validated shape and monotonicity, enforce the one step that the messages count, shift and blur in.
// The slot solve needs none: it reads each cell at its own width.
void check_solver_spacing(const Vec& lam, const char* who) {
    const auto n = lam.shape(0);
    const double* p = lam.data();
    const double span = p[n - 1] - p[0];
    const double step = span / static_cast<double>(n - 1);
    if (!std::isfinite(step) || !(step > 0.0) || !std::isfinite(1.0 / step))
        throw std::invalid_argument(std::string(who) + ": invalid log-odds lattice spacing");
    const double tol = psi_kernel::UNIFORM_GRID_RTOL * span;
    for (size_t j = 1; j + 1 < n; ++j) {
        if (std::fabs((p[j] - p[0]) - static_cast<double>(j) * step) > tol)
            throw std::invalid_argument(std::string(who) + ": the log-odds lattice must be evenly spaced");
    }
}

// Each sweep owns its pool. No sleeping workers or stale synchronization
// objects can be inherited by a process forked between calls.
int pool_threads(int n_threads, int64_t n_tasks) {
    return static_cast<int>(std::min<int64_t>(rigel::thread_budget(n_threads), std::max<int64_t>(n_tasks, 1)));
}

// task(q, tid) for every q in [0, n_tasks), pulled one at a time by `threads` threads without the GIL. Pulling single
// tasks, with no chunk size, balances the load on asymmetric cores; `tid` names the thread's own state.
template <class Task>
void run_tasks(int threads, int64_t n_tasks, Task&& task) {
    std::atomic<int64_t> next{0};
    auto worker = [&](int tid) {
        for (int64_t q; (q = next.fetch_add(1, std::memory_order_relaxed)) < n_tasks;) task(q, tid);
    };
    nb::gil_scoped_release release;
    if (threads == 1) {
        worker(0);
        return;
    }
    rigel::ThreadPool pool(threads);
    pool.run_parallel(worker);
}

// ---- the intron abundance model ----
// Each intron's count is read against the intergenic background's law (`psi_kernel.h`'s `IntronLaw`), fitted once per
// calibration (`gdna_density.background_law`). The law joins ψ, and its row over the λ lattice is the intron's own claim
// to the message layer.

struct Background {
    double log_rate;   // the background rate's log, fragments per unit of gDNA opportunity
    double size;       // the negative binomial size an intron's gDNA is drawn with, finite and positive
    double departure;  // ε, the prior probability that the intron's gDNA is not at the background
    P::IntronLaw at(double count, double eff) const {
        return P::IntronLaw{count, std::exp(log_rate) * std::max(eff, P::ARM_EPS), size, departure};
    }
};

// One intron's law at the λ lattice's nodes: as ψ reads it, and as the row the intron sends, offset so its maximum is 0.
void intron_row(const P::IntronLaw& law, const P::Grid& g, double* at_nodes, double* row) {
    law.at_nodes(g.fg, at_nodes);
    const double m = vmax(at_nodes, g.K);
    for (int k = 0; k < g.K; ++k) row[k] = at_nodes[k] - m;
}

// ---- the splice evidence ----
// What the spliced fragments leave room for (`splice_evidence.py`). A slot whose unspliced fragments are all RNA has
// `expected` spliced ones beside them, and `seen` fragments support RNA there. Of the RNA whose span covers a junction
// any share may be spliced, all shares alike beforehand, so RNA beyond what is seen is less likely in proportion. The
// row carries no information on RNA short of that. `weight` is the chance that the exons can hold gDNA beyond the
// background at all: only then is RNA that leaves no splice a sign of gDNA. Adds to `row`.
void splice_row(double seen, double expected, double weight, const P::Grid& g, double* row) {
    const double supported = seen + 1.0;
    for (int k = 0; k < g.K && (1.0 - g.fg[k]) * expected > supported; ++k)
        row[k] += std::log1p(weight * (supported / ((1.0 - g.fg[k]) * expected) - 1.0));
}

// The splice evidence as a call receives it: finite counts, none negative.
void check_splices(const Mat& splices, const char* who) {
    const double* p = aligned_data(splices);
    for (size_t i = 0; i < splices.size(); ++i)
        if (!(std::isfinite(p[i]) && p[i] >= 0.0))
            throw std::invalid_argument(std::string(who) + ": splices must be finite and non-negative");
}

// How much better a departure explains each single-strand intron's strands than the background does, given its count:
// log P(sense, antisense | count, departed) − log P(… | count, at the background). Each is the strand term's mean over
// the gDNA share as the solve weighs it before it reads the strands, by the intron's own row and the reference. At
// κ = ½ the strand term is constant, so a mean is one integral of the solve's over another.
void departure_evidence(Vec sense, Vec antisense, Vec exposure, double log_rate, double size, double kappa, Vec lam,
                        Vec out, int n_threads, double spread) {
    const OutputBuffers buffers{out};
    buffers.check({sense, antisense, exposure, lam});
    check_grid(lam, "departure_evidence");
    check_solver_spacing(lam, "departure_evidence");
    const int64_t n = static_cast<int64_t>(sense.shape(0));
    if (static_cast<int64_t>(antisense.shape(0)) != n || static_cast<int64_t>(exposure.shape(0)) != n ||
        static_cast<int64_t>(out.shape(0)) != n)
        throw std::invalid_argument("departure_evidence: one sense, antisense, exposure and output per intron");
    if (!std::isfinite(log_rate) || !(size > 0.0))
        throw std::invalid_argument("departure_evidence: the background has a finite log_rate and a positive size");
    const int K = static_cast<int>(lam.shape(0));
    constexpr int tilt = 2;  // the fewest a grid takes: a single-strand slot has no tilt to integrate
    const P::StrandLaw split{kappa, spread};
    const P::Grid stranded(lam.data(), K, split, tilt), unstranded(lam.data(), K, P::StrandLaw{}, tilt);
    const int T = pool_threads(n_threads, n);
    std::vector<P::Scratch> scratch(T);
    std::vector<std::vector<double>> rows(T, std::vector<double>(static_cast<size_t>(K)));
    run_tasks(T, n, [&](int64_t i, int tid) {
        P::Scratch& S = scratch[tid];
        const double count = sense.data()[i] + antisense.data()[i];
        P::SlotInputs s = P::as_read(split, {sense.data()[i], antisense.data()[i], true, false, nullptr, 0.0, nullptr, nullptr});
        s.intron_row = rows[tid].data();
        auto strands = [&](double departure) {
            const P::IntronLaw law = Background{log_rate, size, departure}.at(count, exposure.data()[i]);
            law.at_nodes(stranded.fg, rows[tid].data());
            s.intron = &law;
            auto integral = [&](const P::Grid& g) {
                P::lay_mesh(g, s, S, nullptr);
                return P::read_mesh(P::NEG_INF, false, S).log_mass;
            };
            const double num = integral(stranded), den = integral(unstranded);
            return (std::isfinite(num) && std::isfinite(den)) ? (num - den) : P::NEG_INF;
        };
        const double s1 = strands(1.0), s0 = strands(0.0);
        out.data()[i] = (std::isfinite(s1) && std::isfinite(s0)) ? (s1 - s0) : 0.0;
    });
}

// ---- the block pipeline ----

// The backbone's assertions, counted per block on the owned slots as (violations, eligible); the backbone raises.
enum Assertion { LAM_ROWS_FINITE, CUBE_ROWS_FINITE, N_ASSERT };
const char* const ASSERTION_NAMES[N_ASSERT] = {"lam_rows_finite", "cube_rows_finite"};

struct Sweep {  // the whole chain and the call's settings, read-only
    ChainArrays obs;
    const int64_t *left, *right;  // global links
    double kappa;  // ψ's strand model
    const double* lam; int K;
    // the policy, the library's gDNA and RNA lane coordinates, and how far the strand split counts as evidence
    int policy; double rho_gdna, rho_rna, split_kept;
    const P::Grid* grid;
    bool want_capture;
    const Background* background;  // the intergenic background's law, or nullptr: no intron abundance rows
    // the fitted gDNA arm of each class of slots and each slot's class, or nullptr: no arm
    const P::Arm* arms = nullptr; const uint8_t* arm_of = nullptr;
    // (n, 2): the fragments that support RNA at a slot, and the spliced ones its unspliced ones predict; or nullptr
    const double* splices = nullptr;
    double splice_weight = 1.0;  // how far a missing splice counts against RNA, and a neighbour's composition at an exon
    const bool* requested = nullptr;  // the slots whose solution the caller reads, or nullptr: every one
    // The no-RNA atom per slot, its log prior odds (-inf: the slot has none), or nullptr: no slot has one. Only the
    // solve reads it; the messages are the same with and without.
    const double* atom = nullptr;
    double* atom_out = nullptr;  // per solved slot, the atom's log posterior odds against the lattice, or nullptr
    tilt_cache::TiltCache* tilt = nullptr;  // the calibration's kept tilt integrals, or nullptr: none kept

    // Whether `has_composition` covers every slot, solved or not: where the caller names none, and for the diagnostics,
    // whose passes are made whole.
    bool informs_every_slot() const { return requested == nullptr || want_capture; }
};

struct Outputs {  // written in place, the owned slots of each block
    double *fpos, *fneg, *fg, *var, *error; bool *has_comp, *counted;
    // the diagnostics capture, or nullptr
    bool* own_evidence = nullptr;
    double* lam_rows = nullptr;
};

struct BlockResult {
    int64_t counts[N_ASSERT][2] = {};
    int64_t tilt_unconverged = 0;
    bool rows_delivered = false, cube_delivered = false, captured = false;
    // the capture: the cube rows the solve delivered, in the block's local slots, and the two received tables on the
    // owned slots
    CubeStore cube;
    ReceivedStore received[2];
};

// One thread's tables, sized per block; the capacity is kept across blocks.
struct Arena {
    int K = 0;
    ChainSums sums;
    std::vector<int64_t> left, right, seq_f, seq_b;   // the block's links (-1 off the block) and its two pass orders
    RowMatrix rows;
    std::vector<double> out, bound, row;
    std::vector<uint8_t> requested, has_own, held, counted, known[2];
    std::vector<P::IntronLaw> intron_law;     // each intron's law, and that law over the lattice, (n, K):
    RowMatrix intron_at, intron;              // at the nodes, and as the row the intron sends
    std::vector<uint8_t> intron_made;
    BuilderTables builders;
    ReceivedStore received[2];
    CubeStore cube;
    std::unique_ptr<Scratch> S, own;  // transfer_rows' scratch, for the pass and the solve and for a node's own rows
    int tid = 0;  // the worker this arena belongs to
    P::Scratch psi;

    void size(int n, const double* lam, int K_) {
        K = K_;
        for (auto* one : {&S, &own})
            if (!*one) *one = std::make_unique<Scratch>(lam, K);
        for (auto* v : {&left, &right, &seq_f, &seq_b}) grow(*v, n);
        grow(rows, static_cast<size_t>(n) * K);
        for (auto* v : {&requested, &has_own, &held, &counted, &known[0], &known[1], &intron_made}) grow(*v, n);
        grow(intron, static_cast<size_t>(n) * K);
        grow(intron_at, static_cast<size_t>(n) * K);
        grow(intron_law, n);
    }
};

// One block's slice of the sweep: its observations and size.
struct Block {
    ChainArrays obs;
    int64_t start;
    int n, n_owned;
};

// The block's links re-based (a neighbour outside the block is no neighbour), its two pass orders and its sums.
void link_block(const Sweep& W, const Block& b, Arena& A) {
    const int n = b.n;
    for (int i = 0; i < n; ++i) {
        const int64_t l = W.left[b.start + i] - b.start, r = W.right[b.start + i] - b.start;
        A.left[i] = (l >= 0 && l < n) ? l : -1;
        A.right[i] = (r >= 0 && r < n) ? r : -1;
        A.seq_f[i] = i;
        A.seq_b[i] = n - 1 - i;
    }
    A.sums.fill(b.obs, n);
}

// Each intron's abundance row on the grid, made when it is first read: a non-exon region that admits a strand, read
// against the background. No row where the background is off.
class IntronRows final : public AbundanceRows {
    const Sweep& W;
    const Block& b;
    Arena& A;

  public:
    IntronRows(const Sweep& W_, const Block& b_, Arena& A_) : W(W_), b(b_), A(A_) {
        std::fill_n(A.intron_made.begin(), b.n, uint8_t{0});
    }
    const double* row(int64_t i) override {
        if (!W.background || b.obs.is_bnd[i] || b.obs.is_exon[i] || !(b.obs.fp[i] || b.obs.fn[i])) return nullptr;
        double* out = A.intron.data() + static_cast<size_t>(i) * W.K;
        if (!A.intron_made[i]) {
            A.intron_made[i] = 1;
            A.intron_law[i] = W.background->at(A.sums.n_u[i], b.obs.a_g[i]);
            intron_row(A.intron_law[i], *W.grid, A.intron_at.data() + static_cast<size_t>(i) * W.K, out);
        }
        return out;
    }
};

// Slot i's inputs to ψ, with the delivered composition and RNA level rows (or none).
P::SlotInputs slot_inputs(const Sweep& W, const Block& b, const Arena& A, IntronRows& introns, int i,
                          const double* row_prior, const P::Delivered* delivered) {
    const P::Arm* arm = W.arms ? W.arms + W.arm_of[b.start + i] : nullptr;
    const bool intron = introns.row(i) != nullptr;
    return P::SlotInputs{b.obs.cnt[2 * i], b.obs.cnt[2 * i + 1], b.obs.fp[i], b.obs.fn[i], arm,
                         arm ? P::Arm::shift_of(A.sums.n_u[i], b.obs.a_g[i]) : 0.0, row_prior, delivered,
                         intron ? &A.intron_law[i] : nullptr,
                         intron ? A.intron_at.data() + static_cast<size_t>(i) * W.K : nullptr};
}

// Marks the requested slots, those the caller reads of the ones that admit a strand and hold a read, and those whose
// strands are evidence of their composition: a slot that admits one of them and holds a read, unless κ is ½ exactly.
// Where both strands admit RNA they place the tilt alone. Returns whether the block has anything to solve.
bool mark_requested(const Sweep& W, const Block& b, Arena& A) {
    bool any = W.requested == nullptr;
    for (int i = 0; i < b.n; ++i) {
        const bool reads = A.sums.n_u[i] > 0.0, admits = b.obs.fp[i] || b.obs.fn[i];
        A.requested[i] = reads && admits && i < b.n_owned && (W.requested == nullptr || W.requested[b.start + i]);
        A.has_own[i] = W.kappa != 0.5 && reads && b.obs.fp[i] != b.obs.fn[i];
        any |= A.requested[i] != 0;
    }
    return any;
}

// Whether slot i's own count is evidence of its composition: an intron's abundance row that is not flat.
bool count_is_evidence(const Sweep& W, IntronRows& introns, int i) {
    const double* row = introns.row(i);
    return row != nullptr && !is_flat(row, W.K);
}

// Whether slot i has evidence of its own on its composition: its strands or its count.
bool has_own_evidence(const Sweep& W, const Arena& A, IntronRows& introns, int i) {
    return A.has_own[i] || count_is_evidence(W, introns, i);
}

// The message layer: the builders, then the solve into the fused λ rows and the cube delivery at every requested slot,
// which makes of the two received tables (from the low neighbour, and from the high one) what it reads. The diagnostics
// read every slot, so for them both tables are made whole first. Marks the slots that hold a composition from either
// side. Returns (rows live, cube rows delivered).
std::pair<bool, int> message_layer(const Sweep& W, const Block& b, Arena& A, IntronRows& introns) {
    const int n = b.n, K = W.K;
    Chain c = chain_of(b.obs, A.sums, n, A.left.data(), A.right.data(), as_bool(A.has_own), W.lam, K, W.kappa);
    c.abundance = &introns;
    c.spread = W.grid->law.spread;
    c.kept = W.split_kept;
    OwnRows own = A.builders.build(c, W.rho_gdna, W.rho_rna, *A.own);
    // The level lanes as the pass reads them: the gDNA lane where the library has a gDNA coordinate, and each strand's
    // RNA lane on the column its reads land on, with the other column beside it. And as the solve does, on the slot's
    // whole count.
    LaneView lanes[3];
    SolveLane solve[3];
    for (int l = W.rho_gdna > 0.0 ? 0 : 1; l < 3; ++l) {
        const BuilderTables::Lane& L = A.builders.lanes[l];
        const double* a = l == 0 ? b.obs.a_g : b.obs.a_r;
        const int read = l == 0 ? 0 : read_column(l - 1, W.kappa);
        lanes[l] = LaneView{true, as_bool(L.face), as_bool(L.empty), l == 0 ? A.sums.n_u.data() : A.sums.cnt_col[read].data(),
                            a, l > 0 ? A.sums.cnt_col[1 - read].data() : nullptr, W.split_kept};
        solve[l] = SolveLane{true, as_bool(L.empty), A.sums.n_u.data(), a, l == 0 ? W.rho_gdna : W.rho_rna};
    }
    const int64_t* from[2] = {A.left.data(), A.right.data()};
    ReceivedView R[2] = {A.received[0].view(n, K, from[0]), A.received[1].view(n, K, from[1])};
    Held sides[2] = {{W.lam, K, from[0], b.obs.terminal, own, A.builders.faces(), lanes, R[0], A.known[0].data(), *A.S, A.out, W.split_kept},
                     {W.lam, K, from[1], b.obs.terminal, own, A.builders.faces(), lanes, R[1], A.known[1].data(), *A.S, A.out, W.split_kept}};
    for (int s = 0; s < 2; ++s) {
        std::fill_n(A.known[s].begin(), n, W.want_capture ? Held::EVERY_PART : uint8_t{0});
        if (W.want_capture) sides[s].pass((s == 0 ? A.seq_f : A.seq_b).data(), n);
    }
    CubeOut cube = A.cube.out(n, K);
    const auto delivered = solve_block(W.lam, K, n, sides, own, solve, b.obs.fp, b.obs.fn,
                                       W.want_capture ? nullptr : as_bool(A.requested), A.rows.data(), cube, *A.S,
                                       A.bound, A.row, b.obs.is_exon, W.splice_weight);
    for (int i = 0; i < b.n_owned; ++i) {
        const bool read = A.requested[i] || W.informs_every_slot();
        A.held[i] = read && (sides[0].has(0, i) || sides[1].has(0, i));
        A.counted[i] = read && (sides[0].counted(i) || sides[1].counted(i));
    }
    return delivered;
}

// The counts of the backbone's assertions on what was delivered, over the owned slots a row was made for: every λ row
// finite, and every delivered cube row's profiles finite.
void count_assertions(const Block& b, const Arena& A, int K, bool every, bool has_rows, int d, const P::Rows& delivered,
                      BlockResult& res) {
    res.rows_delivered = has_rows;
    for (int i = 0; has_rows && i < b.n_owned; ++i) {
        if (!(every || A.requested[i])) continue;
        const double* r = A.rows.data() + static_cast<size_t>(i) * K;
        bool finite = true;
        for (int k = 0; k < K; ++k) finite = finite && std::isfinite(r[k]);
        res.counts[LAM_ROWS_FINITE][0] += !finite;
        res.counts[LAM_ROWS_FINITE][1] += 1;
    }
    res.cube_delivered = d > 0;
    for (int q = 0; q < d; ++q) {
        if (A.cube.slot[q] >= b.n_owned) continue;
        const P::Delivered& row = delivered.rows[q];
        bool bad = false;
        for (const double* prof : {row.pos, row.neg}) {
            if (prof == nullptr) continue;
            for (int k = 0; k < K; ++k) bad = bad || !std::isfinite(prof[k]);
        }
        res.counts[CUBE_ROWS_FINITE][0] += bad;
        res.counts[CUBE_ROWS_FINITE][1] += 1;
    }
}

// The diagnostics on the owned slots: which have evidence of their own and, where the caller wants them, the fused λ rows
// (zero where none were delivered).
void capture_slots(const Sweep& W, const Block& b, const Arena& A, IntronRows& introns, bool has_rows, Outputs& out) {
    const int K = W.K;
    for (int i = 0; i < b.n_owned; ++i) {
        out.own_evidence[b.start + i] = has_own_evidence(W, A, introns, i);
        if (!out.lam_rows) continue;
        double* dest = out.lam_rows + static_cast<size_t>(b.start + i) * K;
        const double* src = A.rows.data() + static_cast<size_t>(i) * K;
        if (has_rows) std::copy(src, src + K, dest);
        else std::fill(dest, dest + K, 0.0);
    }
}

// The solve of every requested slot, with the fused λ row, its delivered cube row and its no-RNA atom, written back
// clamped; any other keeps the incoming belief. And `has_composition`: structural certainty, and at a requested slot, or
// at every one (`Sweep::informs_every_slot`), evidence of its own or a composition held from either side; and `counted`,
// the same without what rests on strands alone.
void final_solve(const Sweep& W, const Block& b, Arena& A, IntronRows& introns, bool has_rows, const P::Rows& delivered,
                 Outputs& out) {
    for (int i = 0; i < b.n_owned; ++i) {
        const int64_t at = b.start + i;
        const bool locked = !b.obs.fp[i] && !b.obs.fn[i], read = A.requested[i] || W.informs_every_slot();
        out.has_comp[at] = locked || (read && (A.held[i] || has_own_evidence(W, A, introns, i)));
        out.counted[at] = locked || (read && (A.counted[i] || count_is_evidence(W, introns, i)));
        if (!A.requested[i]) continue;
        const P::Delivered* row =
            delivered.index.empty() || delivered.index[i] < 0 ? nullptr : &delivered.rows[delivered.index[i]];
        P::SlotInputs in = slot_inputs(W, b, A, introns, i, has_rows ? A.rows.data() + static_cast<size_t>(i) * W.K : nullptr,
                                       row);
        if (W.atom) in.atom = W.atom[at];
        P::RowStore* kept = W.tilt != nullptr && row != nullptr && in.ap && in.an ? W.tilt->rows_for(at, in, A.tid)
                                                                                 : nullptr;
        const P::Solved f = P::solve_slot(*W.grid, in, A.psi, kept);
        if (W.atom_out) W.atom_out[at] = A.psi.atom_logodds;
        out.fpos[at] = std::clamp(f.f_pos, 0.0, 1.0);
        out.fneg[at] = std::clamp(f.f_neg, 0.0, 1.0);
        out.fg[at] = f.f_g;
        out.var[at] = f.variance;
        out.error[at] = f.error;
    }
}

// One locus block, end to end, on one thread: its slots [start, end), of which [start, stop) are its own.
void solve_one_block(const Sweep& W, int64_t start, int64_t stop, int64_t end, Outputs& out, Arena& A,
                     BlockResult& res) {
    const Block b{W.obs.from(start), start, static_cast<int>(end - start), static_cast<int>(stop - start)};
    const int K = W.K;
    A.size(b.n, W.lam, K);
    link_block(W, b, A);
    const bool any = mark_requested(W, b, A);
    IntronRows introns(W, b, A);
    std::fill_n(A.held.begin(), b.n, uint8_t{0});
    std::fill_n(A.counted.begin(), b.n, uint8_t{0});
    bool has_rows = false;
    int d = 0;
    P::Rows delivered;
    if (W.policy == rigel::POLICY_TRANSFER && (any || W.want_capture)) {
        std::tie(has_rows, d) = message_layer(W, b, A, introns);
        if (d)
            delivered = P::unpack_rows(b.n, K, d, A.cube.slot.data(), A.cube.pos.data(), as_bool(A.cube.has_pos),
                                       A.cube.neg.data(), as_bool(A.cube.has_neg), W.lam, A.cube.total.data(),
                                       A.cube.opportunity.data(), A.cube.rho.data());
        if (W.want_capture) {
            res.captured = true;
            res.cube = A.cube.prefix(d, K);
            for (int s = 0; s < 2; ++s) res.received[s] = A.received[s].prefix(b.n_owned, K);
        }
    }
    if (W.splices && (any || W.want_capture)) {
        for (int i = 0; i < b.n_owned; ++i) {
            if (!A.requested[i] && !W.want_capture) continue;
            double* row = A.rows.data() + static_cast<size_t>(i) * K;
            if (!has_rows) std::fill_n(row, K, 0.0);
            const double* seen = W.splices + static_cast<size_t>(b.start + i) * 2;
            if (A.requested[i]) splice_row(seen[0], seen[1], W.splice_weight, *W.grid, row);
        }
        has_rows = true;
    }
    count_assertions(b, A, K, W.want_capture, has_rows, d, delivered, res);
    if (W.want_capture) capture_slots(W, b, A, introns, has_rows, out);
    const int64_t unconv_before = A.psi.tilt.unconverged_rows;
    final_solve(W, b, A, introns, has_rows, delivered, out);
    res.tilt_unconverged = A.psi.tilt.unconverged_rows - unconv_before;
}

// ---- the sweep's result ----

nb::object matrix_ndarray(const RowMatrix& m, int n, int K) {
    return vec_to_ndarray(std::vector<double>(m.begin(), m.end()), {static_cast<size_t>(n), static_cast<size_t>(K)});
}

nb::dict lane_capture(ReceivedStore::Lane&& ln, int n_owned, int K) {
    nb::dict d;
    d["present"] = bool_ndarray(std::move(ln.present));
    d["profile"] = matrix_ndarray(ln.profile, n_owned, K);
    d["count"] = vec_to_ndarray(std::move(ln.count));
    d["opportunity"] = vec_to_ndarray(std::move(ln.opportunity));
    d["has_evidence"] = bool_ndarray(std::move(ln.has_evidence));
    d["rna_count"] = vec_to_ndarray(std::move(ln.rna_count));
    d["rna_count_var"] = vec_to_ndarray(std::move(ln.rna_count_var));
    return d;
}

// A block's two received tables as dicts, on its owned slots.
nb::list received_capture(ReceivedStore (&received)[2], int n_owned, int K) {
    nb::list sides;
    for (ReceivedStore& rc : received) {
        nb::dict side;
        side["has_neighbour"] = bool_ndarray(std::move(rc.has_neighbour));
        side["has_composition"] = bool_ndarray(std::move(rc.has_composition));
        side["composition"] = matrix_ndarray(rc.composition, n_owned, K);
        side["level_gdna"] = lane_capture(std::move(rc.lanes[0]), n_owned, K);
        side["level_rna_pos"] = lane_capture(std::move(rc.lanes[1]), n_owned, K);
        side["level_rna_neg"] = lane_capture(std::move(rc.lanes[2]), n_owned, K);
        sides.append(side);
    }
    return sides;
}

// A block's delivered cube rows as (slot, pos, has_pos, neg, has_neg, total, opportunity, rho), or None.
nb::object cube_capture(CubeStore&& c, int K) {
    const int d = static_cast<int>(c.slot.size());
    if (!d) return nb::none();
    return nb::make_tuple(vec_to_ndarray(std::move(c.slot)), matrix_ndarray(c.pos, d, K),
                          bool_ndarray(std::move(c.has_pos)), matrix_ndarray(c.neg, d, K),
                          bool_ndarray(std::move(c.has_neg)), vec_to_ndarray(std::move(c.total)),
                          vec_to_ndarray(std::move(c.opportunity)), vec_to_ndarray(std::move(c.rho)));
}

// The counts per block and assertion as (violations, eligible), the delivery bits, and under a capture the cubes and
// received tables.
nb::dict sweep_result(std::vector<BlockResult>& results, const int64_t* blocks, int K) {
    const size_t B = results.size();
    std::vector<int64_t> counts(B * N_ASSERT * 2);
    std::vector<uint8_t> rows_del(B), cube_del(B);
    int64_t tilt_unconverged = 0;
    nb::list cubes, received;
    for (size_t b = 0; b < B; ++b) {
        BlockResult& r = results[b];
        for (int a = 0; a < N_ASSERT; ++a) {
            counts[(b * N_ASSERT + a) * 2] = r.counts[a][0];
            counts[(b * N_ASSERT + a) * 2 + 1] = r.counts[a][1];
        }
        tilt_unconverged += r.tilt_unconverged;
        rows_del[b] = r.rows_delivered;
        cube_del[b] = r.cube_delivered;
        if (!r.captured) {
            cubes.append(nb::none());
            received.append(nb::none());
            continue;
        }
        cubes.append(cube_capture(std::move(r.cube), K));
        received.append(received_capture(r.received, static_cast<int>(blocks[3 * b + 1] - blocks[3 * b]), K));
    }
    nb::dict result;
    result["counts"] = vec_to_ndarray(std::move(counts), {B, static_cast<size_t>(N_ASSERT), 2});
    result["rows_delivered"] = bool_ndarray(std::move(rows_del));
    result["cube_delivered"] = bool_ndarray(std::move(cube_del));
    result["tilt_unconverged"] = tilt_unconverged;
    result["cubes"] = cubes;
    result["received"] = received;
    nb::list names;
    for (int a = 0; a < N_ASSERT; ++a) names.append(nb::str(ASSERTION_NAMES[a]));
    result["assertions"] = names;
    return result;
}

// The sweep. `blocks` is (B, 3) int64: start, stop, end per block. `gdna` is None or (log_rho, logP). The out arrays
// arrive holding the incoming belief and are written in place on the owned slots; `atom` is None or each slot's no-RNA
// atom, and `out_atom` None or the array each solved slot's posterior odds of it are written to; `requested` is None or
// whether each slot's solution is wanted; `diagnostics` is None or a dict of capture arrays to fill. Returns a dict:
// `counts` (B, 2, 2) int64, per assertion (violations, eligible); `assertions`, their names; `rows_delivered` and
// `cube_delivered`, (B,) bool; and under a capture `cubes`, per block None or the delivered cube rows as (slot, pos,
// has_pos, neg, has_neg, total, opportunity, rho) in the block's local slots, and `received`, per block None or the two
// received tables as dicts.
nb::dict solve_blocks(BoolVec is_boundary, BoolVec is_exon, BoolVec free_pos, BoolVec free_neg, BoolVec exon_pos,
                      BoolVec exon_neg, BoolVec terminal, IdxVec left, IdxVec right, FlagVec flags, Mat cnt,
                      Mat spliced, Mat sj_count, Mat sj_count_lo, Mat sj_count_hi, Mat route_rate_lo,
                      Mat route_rate_hi, Vec eff_gdna, Vec eff_rna,
                      nb::ndarray<int64_t, nb::ndim<2>, nb::c_contig, nb::device::cpu> blocks, double kappa,
                      Vec lam, int n_tilt, int policy, double rho_gdna, double rho_rna, double split_kept,
                      nb::object gdna, nb::object background, nb::object splices, double splice_weight, Vec out_fpos, Vec out_fneg, Vec out_fg, Vec out_var,
                      Vec out_error, BoolVec out_has_composition, BoolVec out_counted, nb::object atom,
                      nb::object out_atom, nb::object diagnostics, int n_threads, nb::object kept, nb::object requested,
                      double spread) {
    const int64_t n = static_cast<int64_t>(free_pos.shape(0));
    check_grid(lam, "solve_blocks");
    check_solver_spacing(lam, "solve_blocks");
    const int K = static_cast<int>(lam.shape(0));
    if (blocks.shape(1) != 3)
        throw std::invalid_argument("solve_blocks: blocks must have shape (B, 3)");
    const int64_t B64 = static_cast<int64_t>(blocks.shape(0));
    if (B64 > std::numeric_limits<int>::max())
        throw std::invalid_argument("solve_blocks: block count exceeds int capacity");
    const int B = static_cast<int>(B64);
    if (n_tilt < 2) throw std::invalid_argument("solve_blocks: the tilt needs at least two nodes");
    if (!std::isfinite(kappa)) throw std::invalid_argument("solve_blocks: kappa must be finite");
    if (!(splice_weight >= 0.0 && splice_weight <= 1.0))
        throw std::invalid_argument("solve_blocks: splice_weight must lie in [0, 1]");
    if (!std::isfinite(rho_gdna) || rho_gdna < 0.0 || !std::isfinite(rho_rna) || rho_rna < 0.0)
        throw std::invalid_argument("solve_blocks: rho_gdna and rho_rna must be finite and non-negative");
    if (!(split_kept >= 0.0 && split_kept <= 1.0))
        throw std::invalid_argument("solve_blocks: a fragment's strand keeps a part of its information, in [0, 1]");
    if (policy != rigel::POLICY_SILENT && policy != rigel::POLICY_TRANSFER)
        throw std::invalid_argument("solve_blocks: unknown policy code " + std::to_string(policy));
    auto check_len = [n](size_t got, const char* name) {
        if (static_cast<int64_t>(got) != n)
            throw std::invalid_argument(std::string("solve_blocks: ") + name + " must have length n");
    };
    auto check_n2 = [n](const Mat& a, const char* name) {
        if (static_cast<int64_t>(a.shape(0)) != n || a.shape(1) != 2)
            throw std::invalid_argument(std::string("solve_blocks: ") + name + " must have shape (n, 2)");
    };
    check_len(is_boundary.shape(0), "is_boundary");
    check_len(is_exon.shape(0), "is_exon");
    check_len(free_neg.shape(0), "free_neg");
    check_len(exon_pos.shape(0), "exon_pos");
    check_len(exon_neg.shape(0), "exon_neg");
    check_len(terminal.shape(0), "terminal");
    check_len(left.shape(0), "left");
    check_len(right.shape(0), "right");
    check_len(flags.shape(0), "flags");
    check_len(eff_gdna.shape(0), "eff_gdna");
    check_len(eff_rna.shape(0), "eff_rna");
    check_len(out_fpos.shape(0), "out_fpos");
    check_len(out_fneg.shape(0), "out_fneg");
    check_len(out_fg.shape(0), "out_fg");
    check_len(out_var.shape(0), "out_var");
    check_len(out_error.shape(0), "out_error");
    check_len(out_has_composition.shape(0), "out_has_composition");
    check_len(out_counted.shape(0), "out_counted");
    check_n2(cnt, "cnt");
    {
        const double* cp = aligned_data(cnt);
        for (size_t i = 0; i < cnt.size(); ++i)
            if (!(std::isfinite(cp[i]) && cp[i] >= 0.0))
                throw std::invalid_argument("solve_blocks: cnt must be finite and non-negative");
    }
    check_n2(spliced, "spliced");
    check_n2(sj_count, "sj_count");
    check_n2(sj_count_lo, "sj_count_lo");
    check_n2(sj_count_hi, "sj_count_hi");
    check_n2(route_rate_lo, "route_rate_lo");
    check_n2(route_rate_hi, "route_rate_hi");
    const int64_t* lp = aligned_data(left);
    const int64_t* rp = aligned_data(right);
    for (int64_t i = 0; i < n; ++i) {
        if (lp[i] < -1 || lp[i] >= n || rp[i] < -1 || rp[i] >= n)
            throw std::invalid_argument("solve_blocks: neighbour index outside [-1, n) at slot " + std::to_string(i));
        if (lp[i] == i || rp[i] == i)
            throw std::invalid_argument("solve_blocks: self-loop neighbour at slot " + std::to_string(i));
    }
    const int64_t* bl = aligned_data(blocks);
    std::vector<std::pair<int64_t, int64_t>> owned;
    owned.reserve(static_cast<size_t>(B));
    for (int64_t q = 0; q < B; ++q) {
        const int64_t start = bl[3 * q], stop = bl[3 * q + 1], end = bl[3 * q + 2];
        if (start < 0 || start > stop || stop > end || end > n)
            throw std::invalid_argument("solve_blocks: invalid block bounds [" + std::to_string(start) + ", " +
                                        std::to_string(stop) + ", " + std::to_string(end) + ") for n=" +
                                        std::to_string(n));
        if (end - start > std::numeric_limits<int>::max())
            throw std::invalid_argument("solve_blocks: block length exceeds int capacity");
        if (start < stop) owned.emplace_back(start, stop);
    }
    std::sort(owned.begin(), owned.end());
    for (size_t i = 1; i < owned.size(); ++i) {
        if (owned[i].first < owned[i - 1].second)
            throw std::invalid_argument("solve_blocks: overlapping block write ranges [" +
                                        std::to_string(owned[i - 1].first) + ", " +
                                        std::to_string(owned[i - 1].second) + ") and [" +
                                        std::to_string(owned[i].first) + ", " + std::to_string(owned[i].second) + ")");
    }
    // the fitted gDNA arms, or none: their density grid, one curve a class on it, and each slot's class
    std::vector<P::Arm> arms;
    Vec log_rho;
    Mat curves;
    rigel::Array1<uint8_t> arm_of;
    if (!gdna.is_none()) {
        nb::tuple t = nb::cast<nb::tuple>(gdna);
        if (nb::len(t) != 3)
            throw std::invalid_argument("solve_blocks: the gDNA arm is None or (log_rho, one curve a class, each slot's class)");
        log_rho = exact<Vec>(t[0]);
        curves = exact<Mat>(t[1]);
        arm_of = nb::cast<rigel::Array1<uint8_t>>(t[2]);
        check_len(arm_of.shape(0), "gdna's classes");
        for (size_t c = 0; c < curves.shape(0); ++c) {
            const double* curve = aligned_data(curves) + c * curves.shape(1);
            check_arm_curve(log_rho, curve, curves.shape(1), "solve_blocks");
            arms.push_back(P::Arm{log_rho.data(), curve, static_cast<int>(log_rho.shape(0))});
        }
        for (int64_t i = 0; i < n; ++i)
            if (arm_of.data()[i] >= arms.size())
                throw std::invalid_argument("solve_blocks: slot " + std::to_string(i) + " is of a class without a curve");
    }
    Background bg{};  // the intergenic background's law, or none
    const Background* bg_ptr = nullptr;
    if (!background.is_none()) {
        nb::tuple t = nb::cast<nb::tuple>(background);
        if (nb::len(t) != 3)
            throw std::invalid_argument("solve_blocks: the background is None or (log_rate, size, departure)");
        bg = Background{nb::cast<double>(t[0]), nb::cast<double>(t[1]), nb::cast<double>(t[2])};
        if (!std::isfinite(bg.log_rate))
            throw std::invalid_argument("solve_blocks: the background's log_rate must be finite");
        if (!(bg.departure > 0.0 && bg.departure < 1.0))
            throw std::invalid_argument("solve_blocks: the background's departure prior is in (0, 1)");
        if (!(std::isfinite(bg.size) && bg.size > 0.0))
            throw std::invalid_argument("solve_blocks: the background's size is finite and positive");
        bg_ptr = &bg;
    }
    Outputs out{out_fpos.data(), out_fneg.data(), out_fg.data(), out_var.data(), out_error.data(),
                out_has_composition.data(), out_counted.data()};
    // Keep the array owners alive across GIL release, even if the caller
    // changes the diagnostics dictionary while a sweep is running.
    BoolVec own_evidence;
    Mat lam_rows;
    const bool want_capture = !diagnostics.is_none();
    if (want_capture) {
        const nb::dict cd = nb::cast<nb::dict>(diagnostics);
        own_evidence = exact<BoolVec>(cd["own_evidence"]);
        check_len(own_evidence.shape(0), "diagnostics['own_evidence']");
        out.own_evidence = own_evidence.data();
        if (!cd["lam_rows"].is_none()) {
            lam_rows = exact<Mat>(cd["lam_rows"]);
            if (static_cast<int64_t>(lam_rows.shape(0)) != n || static_cast<int64_t>(lam_rows.shape(1)) != K)
                throw std::invalid_argument("solve_blocks: diagnostics['lam_rows'] must have shape (n, K)");
            out.lam_rows = lam_rows.data();
        }
    }
    auto per_slot = [n](const nb::object& h) -> Vec {
        if (h.is_none()) return {};
        Vec values = exact<Vec>(h);
        if (static_cast<int64_t>(values.shape(0)) != n)
            throw std::invalid_argument("solve_blocks: the no-RNA atom and its posterior odds are one value per slot");
        return values;
    };
    const Vec prior = per_slot(atom), posterior = per_slot(out_atom);
    BoolVec read;
    if (!requested.is_none()) {
        read = exact<BoolVec>(requested);
        check_len(read.shape(0), "requested");
    }
    Mat seen;
    if (!splices.is_none()) {
        seen = exact<Mat>(splices);
        check_n2(seen, "splices");
        check_splices(seen, "solve_blocks");
    }
    const OutputBuffers buffers{out_fpos, out_fneg, out_fg, out_var, out_error, out_has_composition, out_counted,
                                posterior, own_evidence, lam_rows};
    buffers.check({is_boundary, is_exon, free_pos, free_neg, exon_pos, exon_neg, terminal, left, right,
                   flags, cnt, spliced, sj_count, sj_count_lo, sj_count_hi, route_rate_lo, route_rate_hi,
                   eff_gdna, eff_rna, blocks, lam, prior, read});
    if (!arms.empty()) buffers.check({log_rho, curves, arm_of});
    if (seen.is_valid()) buffers.check({seen});
    const P::Grid grid(lam.data(), K, P::StrandLaw{kappa, spread}, n_tilt);
    const Sweep W{ChainArrays{is_boundary.data(), is_exon.data(), free_pos.data(), free_neg.data(), exon_pos.data(),
                              exon_neg.data(), terminal.data(), flags.data(), cnt.data(), spliced.data(),
                              sj_count.data(), sj_count_lo.data(), sj_count_hi.data(), route_rate_lo.data(),
                              route_rate_hi.data(), eff_gdna.data(), eff_rna.data()},
                  left.data(), right.data(), kappa, lam.data(), K, policy, rho_gdna, rho_rna, split_kept, &grid,
                  want_capture, bg_ptr, arms.empty() ? nullptr : arms.data(), arms.empty() ? nullptr : arm_of.data(),
                  seen.is_valid() ? seen.data() : nullptr, splice_weight, read.is_valid() ? read.data() : nullptr,
                  prior.is_valid() ? prior.data() : nullptr, posterior.is_valid() ? posterior.data() : nullptr,
                  kept.is_none() ? nullptr : nb::cast<tilt_cache::TiltCache*>(kept)};
    std::vector<BlockResult> results(B);
    const int T = pool_threads(n_threads, B);
    std::vector<Arena> arenas(T);
    for (int t = 0; t < T; ++t) arenas[t].tid = t;
    // The cache outlives one call. Hold its lease through the GIL-free work.
    const auto lease = W.tilt ? W.tilt->acquire() : std::unique_lock<std::mutex>{};
    if (W.tilt != nullptr) W.tilt->begin(lam.data(), K, grid.law, n, T);
    // the longest blocks first, so that none is left running alone at the end
    std::vector<int64_t> order(static_cast<size_t>(B));
    std::iota(order.begin(), order.end(), int64_t{0});
    std::stable_sort(order.begin(), order.end(),
                     [&](int64_t a, int64_t b) { return bl[3 * a + 1] - bl[3 * a] > bl[3 * b + 1] - bl[3 * b]; });
    run_tasks(T, B, [&](int64_t at, int tid) {
        const int64_t q = order[static_cast<size_t>(at)];
        solve_one_block(W, bl[3 * q], bl[3 * q + 1], bl[3 * q + 2], out, arenas[tid], results[q]);
    });
    return sweep_result(results, bl, K);
}

}  // namespace

void bind_cut_shares(nb::module_& m);   // cut_shares.cpp
void bind_capture_places(nb::module_& m);  // capture_places.cpp

NB_MODULE(_solve_impl, m) {
    m.doc() = "The calibration solve: the block pipeline in one call per sweep, the cut shares of the effective lengths, "
              "and the evidence of the gDNA around an object on its capture.";
    // the policy codes `solve_blocks` switches on; the silent policy runs no message layer
    m.attr("POLICY_SILENT") = rigel::POLICY_SILENT;
    m.attr("POLICY_TRANSFER") = rigel::POLICY_TRANSFER;
    bind_cut_shares(m);
    bind_capture_places(m);
    m.def("solve_blocks", &solve_blocks, nb::arg("is_boundary"), nb::arg("is_exon"), nb::arg("free_pos"), nb::arg("free_neg"),
          nb::arg("exon_pos"), nb::arg("exon_neg"), nb::arg("terminal"), nb::arg("left"), nb::arg("right"), nb::arg("flags"),
          nb::arg("cnt"), nb::arg("spliced"), nb::arg("sj_count"), nb::arg("sj_count_lo"), nb::arg("sj_count_hi"),
          nb::arg("route_rate_lo"), nb::arg("route_rate_hi"), nb::arg("eff_gdna"), nb::arg("eff_rna"), nb::arg("blocks"),
          nb::arg("kappa"), nb::arg("lam"), nb::arg("n_tilt"), nb::arg("policy"), nb::arg("rho_gdna"), nb::arg("rho_rna"),
          nb::arg("split_kept"), nb::arg("gdna").none(), nb::arg("background").none(), nb::arg("splices").none(), nb::arg("splice_weight"), nb::arg("out_fpos").noconvert(),
          nb::arg("out_fneg").noconvert(), nb::arg("out_fg").noconvert(), nb::arg("out_var").noconvert(),
          nb::arg("out_error").noconvert(), nb::arg("out_has_composition").noconvert(), nb::arg("out_counted").noconvert(),
          nb::arg("atom").none(), nb::arg("out_atom").none(), nb::arg("diagnostics").none(), nb::arg("n_threads"),
          nb::arg("tilt_cache").none() = nb::none(), nb::arg("requested").none() = nb::none(), nb::arg("spread") = 0.0,
          "Solve every locus block of the chain — the introns' abundance rows, the own evidence, the message layer, the "
          "solve, the write-back, the assertions' counts — on a pool of threads, one block at a time; the belief and "
          "`has_composition` written in place on the owned slots, and `counted`, whether a slot's composition rests on a "
          "count and not on strands alone; the counts and the capture returned. `kappa` is the library's RNA sense "
          "fraction, `spread` the standard deviation of one place's split about the one its composition leads to expect, "
          "and `split_kept` the part of its information that a fragment's strand keeps. `gdna` is None or (the density grid, one curve a class of slots, "
          "each slot's class). `splices` is None or, for each slot, the fragments that support RNA there and the spliced "
          "ones its unspliced ones predict if all of them are RNA, and `splice_weight`, in [0, 1], how far a missing one "
          "counts against RNA, and a neighbour's composition at an exon. `requested` is None or, for each slot, whether its "
          "solution is read: any other keeps the incoming belief. `atom` is None or each slot's no-RNA atom, the log "
          "prior odds of gDNA whole against the lattice's reference mass (-inf: none); `out_atom` is None or the array "
          "each solved slot's log posterior odds of its atom are written to. `tilt_cache` is None or the calibration's "
          "TiltCache, from which the solve reads back the tilt integrals of a slot whose inputs it has kept. "
          "Bit-identical at every thread count, and with or without the cache.");
    nb::class_<tilt_cache::TiltCache>(m, "TiltCache",
                                      "One calibration's tilt integrals, kept across its sweeps on one lattice: each "
                                      "slot's inputs and the λ rows it has integrated. Emptied by a sweep on another "
                                      "lattice, or under another strand law; its memory returns to the system when it "
                                      "is dropped.")
        .def(nb::init<>())
        .def("clear", &tilt_cache::TiltCache::clear, "Empty the cache and return its memory.")
        .def_prop_ro("rows_reused", &tilt_cache::TiltCache::rows_reused, "The last sweep's rows read back.")
        .def_prop_ro("rows_computed", &tilt_cache::TiltCache::rows_computed,
                     "The last sweep's rows integrated and kept.")
        .def_prop_ro("nbytes", &tilt_cache::TiltCache::bytes, "The memory the cache has mapped.");
    m.def("departure_evidence", &departure_evidence, nb::arg("sense"), nb::arg("antisense"), nb::arg("exposure"),
          nb::arg("log_rate"), nb::arg("size"), nb::arg("kappa"), nb::arg("lam"), nb::arg("out").noconvert(),
          nb::arg("n_threads"), nb::arg("spread") = 0.0,
          "How much better a departure from the background explains each single-strand intron's strands, given its "
          "count, in nats: log P(strands | count, departed) - log P(strands | count, at the background), each the "
          "strand term's mean over the gDNA share as the solve weighs it, by the intron's row and the reference. "
          "Bit-identical at every thread count.");

    nb::module_ rows =
        m.def_submodule("rows", "read_column, ARM_EPS and T_NATS, the kernel's values its Python readers share.");
    rows.def("read_column", [](int64_t col, double kappa) { return read_column(static_cast<int>(col), kappa); },
             nb::arg("col"), nb::arg("kappa"),
             "The genome-strand column strand `col`'s RNA reads on: its own when the library reads sense, else the other.");
    rows.attr("ARM_EPS") = P::ARM_EPS;
    rows.attr("T_NATS") = P::T_NATS;

    rigel::bind_testing(m.def_submodule("testing", "ψ's pieces, the transfer's kernels and its row constructors, bound for "
                                            "the gates."));
}
