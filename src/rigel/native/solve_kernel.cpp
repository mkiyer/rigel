// solve_kernel.cpp — the calibration solve's native module, `_solve_impl`. One call runs a whole sweep over the locus
// blocks on a thread pool, with ψ's kernel (`psi_kernel.h`) and the composition transfer's (`transfer_kernel.h`) as its
// pieces. The gates read the same kernels through `_solve_impl.testing` (testing/solve.cpp).
//
//   solve_blocks     the sweep. Per locus block: the introns' abundance rows, which slots speak for themselves, the
//                    message layer (builders, two passes, solve; skipped under the silent policy), the one ψ solve of
//                    each slot (with its no-RNA atom, where the call hands one), the write-back on the owned slots,
//                    `has_composition`, and the counts of the backbone's assertions. Each block runs on one pool
//                    thread with that thread's arena; the belief is written in place and the diagnostics captured on
//                    request. Bit-identical at every thread count: a block's arithmetic does not depend on its thread,
//                    and only integer counts are reduced across blocks (`sweep.solve_chain`).
//   departure_evidence  what each intron's own strands say of its departure from the background (`intron_departure.py`).
//   side_shares      the cut shares the effective lengths are built from (`cut_shares.cpp`).
//   rows             `read_column`, `ARM_EPS` and `T_NATS`, the kernel's values its Python readers share.

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <memory>
#include <mutex>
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
// calibration (`gdna_density.background_law`). The law joins ψ, and its row over the λ lattice is the intron's own claim to
// the message layer.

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
    for (int k = 0; k < g.K; ++k) at_nodes[k] = law.at(g.fg[k]);
    const double m = vmax(at_nodes, g.K);
    for (int k = 0; k < g.K; ++k) row[k] = at_nodes[k] - m;
}

// How much better a departure explains each single-strand intron's strands than the background does, given its count:
// log P(sense, antisense | count, departed) − log P(… | count, at the background). Each is the strand term's mean over
// the gDNA share as the solve weighs it before it reads the strands, by the intron's own row and the reference. At
// κ = ½ the strand term is constant, so a mean is one integral of the solve's over another.
void departure_evidence(Vec sense, Vec antisense, Vec exposure, double log_rate, double size, double kappa, Vec lam,
                        Vec out, int n_threads) {
    const OutputBuffers buffers{out};
    buffers.check({sense, antisense, exposure, lam});
    check_solver_spacing(lam, "departure_evidence");
    const int64_t n = static_cast<int64_t>(sense.shape(0));
    if (static_cast<int64_t>(antisense.shape(0)) != n || static_cast<int64_t>(exposure.shape(0)) != n ||
        static_cast<int64_t>(out.shape(0)) != n)
        throw std::invalid_argument("departure_evidence: one sense, antisense, exposure and output per intron");
    if (!std::isfinite(log_rate) || !(size > 0.0))
        throw std::invalid_argument("departure_evidence: the background has a finite log_rate and a positive size");
    const int K = static_cast<int>(lam.shape(0));
    constexpr int tilt = 2;  // the fewest a grid takes: a single-strand slot has no tilt to integrate
    const P::Grid seeing(lam.data(), K, kappa, tilt, nullptr), blind(lam.data(), K, 0.5, tilt, nullptr);
    const int T = pool_threads(n_threads, n);
    std::vector<P::Scratch> scratch(T);
    std::vector<std::vector<double>> rows(T, std::vector<double>(static_cast<size_t>(K)));
    run_tasks(T, n, [&](int64_t i, int tid) {
        P::Scratch& S = scratch[tid];
        P::SlotInputs s{sense.data()[i], antisense.data()[i], true, false, false, 0.0, nullptr, nullptr};
        s.intron_row = rows[tid].data();
        auto strands = [&](double departure) {
            const P::IntronLaw law = Background{log_rate, size, departure}.at(s.u_pos + s.u_neg, exposure.data()[i]);
            for (int k = 0; k < K; ++k) rows[tid][k] = law.at(seeing.fg[k]);
            s.intron = &law;
            auto integral = [&](const P::Grid& g) {
                P::lay_mesh(g, s, S, nullptr);
                return P::read_mesh(P::NEG_INF, S).log_mass;
            };
            return integral(seeing) - integral(blind);
        };
        out.data()[i] = strands(1.0) - strands(0.0);
    });
}

// ---- the block pipeline ----

// The backbone's assertions, counted per block on the owned slots as (violations, eligible); the backbone raises.
enum Assertion { LAM_ROWS_FINITE, CUBE_ROWS_FINITE, N_ASSERT };
const char* const ASSERTION_NAMES[N_ASSERT] = {"lam_rows_finite", "cube_rows_finite"};

struct Sweep {  // the whole chain and the call's settings, read-only
    ChainArrays obs;
    const int64_t *left, *right;  // global links
    double kappa;  // ψ's strand model: ½ exactly where the library's strand channel is dead
    const double* lam; int K;
    // the policy, the library's gDNA and RNA lane coordinates, and whether the protocol permits strand witnesses
    int policy; double rho_gdna, rho_rna; bool split_live;
    const P::Grid* grid;
    bool want_capture;
    const Background* background;  // the intergenic background's law, or nullptr: no intron abundance rows
    // The no-RNA atom per slot, its log prior odds (-inf: the slot has none), or nullptr: no slot has one. Only the
    // solve reads it; the messages are the same with and without.
    const double* atom = nullptr;
    double* atom_out = nullptr;  // per solved slot, the atom's log posterior odds against the lattice, or nullptr
    tilt_cache::TiltCache* tilt = nullptr;  // the calibration's kept tilt integrals, or nullptr: none kept
};

struct Outputs {  // written in place, the owned slots of each block
    double *fpos, *fneg, *fg, *var, *error; bool* has_comp;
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
    std::vector<double> rows, out, bound, row;
    std::vector<uint8_t> solvable, has_own, own_ev, held;
    std::vector<const double*> row_ptr;
    std::vector<P::IntronLaw> intron_law;     // each intron's law, and that law over the lattice, (n, K):
    std::vector<double> intron_at, intron;    // at the nodes, and as the row the intron sends
    std::vector<const double*> intron_ptr;    // each slot's row to send, or nullptr
    BuilderTables builders;
    ReceivedStore received[2];
    CubeStore cube;
    std::unique_ptr<Scratch> S;  // transfer_rows' scratch, built for K
    int tid = 0;  // the worker this arena belongs to
    P::Scratch psi;

    void size(int n, int K_) {
        if (K_ != K || !S) S = std::make_unique<Scratch>(K_);
        K = K_;
        for (auto* v : {&left, &right, &seq_f, &seq_b}) grow(*v, n);
        grow(rows, static_cast<size_t>(n) * K);
        for (auto* v : {&solvable, &has_own, &own_ev, &held}) grow(*v, n);
        grow(row_ptr, n);
        grow(intron, static_cast<size_t>(n) * K);
        grow(intron_at, static_cast<size_t>(n) * K);
        grow(intron_ptr, n);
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

// Slot i's inputs to ψ, with the delivered composition and RNA level rows (or none).
P::SlotInputs slot_inputs(const Sweep& W, const Block& b, const Arena& A, int i, const double* row_prior,
                          const P::Delivered* delivered) {
    const P::Arm* arm = W.grid->arm;
    const bool built = arm != nullptr && arm->built(), intron = A.intron_ptr[i] != nullptr;
    return P::SlotInputs{b.obs.cnt[2 * i], b.obs.cnt[2 * i + 1], b.obs.fp[i], b.obs.fn[i], built,
                         built ? P::Arm::shift_of(A.sums.n_u[i], b.obs.a_g[i]) : 0.0, row_prior, delivered,
                         intron ? &A.intron_law[i] : nullptr,
                         intron ? A.intron_at.data() + static_cast<size_t>(i) * W.K : nullptr};
}

// Each intron's abundance row on the grid: a non-exon region that admits a strand, read against the background. No
// row where the background is off.
void intron_rows(const Sweep& W, const Block& b, Arena& A) {
    const int K = W.K;
    for (int i = 0; i < b.n; ++i) {
        A.intron_ptr[i] = nullptr;
        if (!W.background || b.obs.is_bnd[i] || b.obs.is_exon[i] || !(b.obs.fp[i] || b.obs.fn[i])) continue;
        const size_t at = static_cast<size_t>(i) * K;
        A.intron_law[i] = W.background->at(A.sums.n_u[i], b.obs.a_g[i]);
        intron_row(A.intron_law[i], *W.grid, A.intron_at.data() + at, A.intron.data() + at);
        A.intron_ptr[i] = A.intron.data() + at;
    }
}

// Which slots are solved, and which speak for their own composition. The strands of a slot that admits one of them do
// wherever the library's strand channel is live and the slot holds a read: where both strands admit RNA they place the
// tilt alone. An intron's abundance row does unless it is flat. The builders' bit is the strand claim's; the abundance
// row reaches them as the intron's own row (`Chain::intron_row`).
void own_evidence(const Sweep& W, const Block& b, Arena& A) {
    const bool live = W.kappa != 0.5;
    for (int i = 0; i < b.n; ++i) {
        const bool reads = A.sums.n_u[i] > 0.0;
        const bool strands = live && reads && b.obs.fp[i] != b.obs.fn[i];
        as_bool(A.solvable)[i] = reads && (b.obs.fp[i] || b.obs.fn[i]);
        as_bool(A.has_own)[i] = strands;
        as_bool(A.own_ev)[i] = strands || (A.intron_ptr[i] != nullptr && !is_flat(A.intron_ptr[i], W.K));
    }
}

// The level lanes as the pass reads them: the gDNA lane where the library has a gDNA coordinate, and each strand's RNA
// lane on the column its reads land on, the other column its witness where the protocol permits.
std::vector<LaneView> pass_lanes(const Sweep& W, const Block& b, Arena& A) {
    const BuilderTables& T = A.builders;
    std::vector<LaneView> lanes;
    if (W.rho_gdna > 0.0) {
        const BuilderTables::Lane& L = T.lanes[0];
        lanes.push_back(LaneView{0, as_bool(L.face), as_bool(L.empty), L.own_rows.data(),
                                 as_bool(L.own_mask), A.sums.n_u.data(), b.obs.a_g, nullptr, L.witness.data(),
                                 as_bool(L.witness_mask)});
    }
    for (int s = 0; s < 2; ++s) {
        const BuilderTables::Lane& L = T.lanes[1 + s];
        const int col_read = read_column(s, W.kappa);
        lanes.push_back(LaneView{1 + s, as_bool(L.face), as_bool(L.empty), L.own_rows.data(),
                                 as_bool(L.own_mask), A.sums.cnt_col[col_read].data(), b.obs.a_r,
                                 W.split_live ? A.sums.cnt_col[1 - col_read].data() : nullptr, L.witness.data(),
                                 as_bool(L.witness_mask), L.flux_index.data(), A.intron_ptr.data()});
    }
    return lanes;
}

// The lanes as the solve reads them: the gDNA lane (unbuilt without a gDNA coordinate) and the two RNA lanes with
// their own levels and junction flux levels.
void solve_lanes(const Sweep& W, const Block& b, Arena& A, SolveLane& G, SolveLane rna[2]) {
    if (W.rho_gdna > 0.0) {
        G.built = true; G.field = 0; G.empty = as_bool(A.builders.lanes[0].empty); G.total = A.sums.n_u.data();
        G.a = b.obs.a_g;
        G.rho_ref = W.rho_gdna;
    }
    for (int s = 0; s < 2; ++s) {
        const BuilderTables::Lane& L = A.builders.lanes[1 + s];
        rna[s].built = true; rna[s].field = 1 + s; rna[s].empty = as_bool(L.empty); rna[s].total = A.sums.n_u.data();
        rna[s].a = b.obs.a_r; rna[s].rho_ref = W.rho_rna; rna[s].own_rows = L.own_rows.data();
        rna[s].own_mask = as_bool(L.own_mask); rna[s].flux_store = L.flux_store.data();
        rna[s].flux_index = L.flux_index.data();
    }
}

// The message layer: the builders, the two passes into the two received tables (the forward pass reads each node's
// low neighbour, the backward its high one), and the solve into the fused λ rows and the cube delivery. Marks the
// slots that hold a composition from either side. Returns (rows live, cube rows delivered).
std::pair<bool, int> message_layer(const Sweep& W, const Block& b, Arena& A) {
    const int n = b.n, K = W.K;
    Scratch& S = *A.S;
    Chain c = chain_of(b.obs, A.sums, n, A.left.data(), A.right.data(), as_bool(A.has_own), W.lam, K, W.kappa);
    c.intron_row = A.intron_ptr.data();
    A.builders.build(c, W.rho_gdna, W.rho_rna, S);
    const std::vector<LaneView> lanes = pass_lanes(W, b, A);
    const FacesView faces = A.builders.faces();
    ReceivedView R[2];
    for (int s = 0; s < 2; ++s) {
        const int64_t* nbr = s == 0 ? A.left.data() : A.right.data();
        R[s] = A.received[s].view(n, K, nbr);
        pass_block(W.lam, K, (s == 0 ? A.seq_f : A.seq_b).data(), n, nbr, b.obs.terminal, A.builders.own_rows.data(),
                   as_bool(A.builders.own_mask), faces, lanes, R[s], S, A.out);
    }
    SolveLane G, rna[2];
    solve_lanes(W, b, A, G, rna);
    std::fill_n(A.rows.data(), static_cast<size_t>(n) * K, 0.0);
    CubeOut cube = A.cube.out(n, K);
    const auto delivered = solve_block(W.lam, K, n, R, G, rna, b.obs.fp, b.obs.fn, A.rows.data(), cube, S, A.bound,
                                       A.row);
    for (int i = 0; i < n; ++i)
        as_bool(A.held)[i] = R[0].has_composition[i] || R[1].has_composition[i];
    return delivered;
}

// The counts of the backbone's assertions on what was delivered, over the owned slots: every λ row finite, and every
// delivered cube row's profiles finite.
void count_assertions(const Block& b, const Arena& A, int K, bool has_rows, int d, const P::Rows& delivered,
                      BlockResult& res) {
    res.rows_delivered = has_rows;
    if (has_rows) {
        for (int i = 0; i < b.n_owned; ++i) {
            const double* r = A.rows.data() + static_cast<size_t>(i) * K;
            bool finite = true;
            for (int k = 0; k < K; ++k) finite = finite && std::isfinite(r[k]);
            res.counts[LAM_ROWS_FINITE][0] += !finite;
        }
        res.counts[LAM_ROWS_FINITE][1] += b.n_owned;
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

// The diagnostics on the owned slots: which speak for themselves and, where asked, the fused λ rows (zero where none
// were delivered).
void capture_slots(const Block& b, const Arena& A, int K, bool has_rows, Outputs& out) {
    for (int i = 0; i < b.n_owned; ++i) {
        out.own_evidence[b.start + i] = as_bool(A.own_ev)[i];
        if (!out.lam_rows) continue;
        double* dest = out.lam_rows + static_cast<size_t>(b.start + i) * K;
        const double* src = A.rows.data() + static_cast<size_t>(i) * K;
        if (has_rows) std::copy(src, src + K, dest);
        else std::fill(dest, dest + K, 0.0);
    }
}

// The solve of every solvable owned slot, with the fused λ row, its delivered cube row and its no-RNA atom, written back
// clamped; a locked or empty slot keeps the incoming belief. Then `has_composition`: evidence of its own, structural
// certainty, or a composition held from either side.
void final_solve(const Sweep& W, const Block& b, Arena& A, const P::Rows& delivered, Outputs& out) {
    for (int i = 0; i < b.n_owned; ++i) {
        if (!as_bool(A.solvable)[i]) continue;
        const P::Delivered* row =
            delivered.index.empty() || delivered.index[i] < 0 ? nullptr : &delivered.rows[delivered.index[i]];
        const int64_t at = b.start + i;
        P::SlotInputs in = slot_inputs(W, b, A, i, A.row_ptr[i], row);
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
    for (int i = 0; i < b.n_owned; ++i)
        out.has_comp[b.start + i] = as_bool(A.own_ev)[i] || (!b.obs.fp[i] && !b.obs.fn[i]) || as_bool(A.held)[i];
}

// One locus block, end to end, on one thread: its slots [start, end), of which [start, stop) are its own.
void solve_one_block(const Sweep& W, int64_t start, int64_t stop, int64_t end, Outputs& out, Arena& A,
                     BlockResult& res) {
    const Block b{W.obs.from(start), start, static_cast<int>(end - start), static_cast<int>(stop - start)};
    const int K = W.K;
    A.size(b.n, K);
    link_block(W, b, A);
    intron_rows(W, b, A);
    own_evidence(W, b, A);
    bool has_rows = false;
    int d = 0;
    P::Rows delivered;
    std::fill_n(as_bool(A.held), b.n, false);
    if (W.policy == rigel::POLICY_TRANSFER) {
        std::tie(has_rows, d) = message_layer(W, b, A);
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
    for (int i = 0; i < b.n; ++i) A.row_ptr[i] = has_rows ? A.rows.data() + static_cast<size_t>(i) * K : nullptr;
    count_assertions(b, A, K, has_rows, d, delivered, res);
    if (W.want_capture) capture_slots(b, A, K, has_rows, out);
    const int64_t unconv_before = A.psi.tilt.unconverged_rows;
    final_solve(W, b, A, delivered, out);
    res.tilt_unconverged = A.psi.tilt.unconverged_rows - unconv_before;
}

// ---- the sweep's result ----

nb::dict lane_capture(ReceivedStore::Lane&& ln, int n_owned, int K) {
    nb::dict d;
    d["present"] = bool_ndarray(std::move(ln.present));
    d["profile"] = vec_to_ndarray(std::move(ln.profile), {static_cast<size_t>(n_owned), static_cast<size_t>(K)});
    d["count"] = vec_to_ndarray(std::move(ln.count));
    d["opportunity"] = vec_to_ndarray(std::move(ln.opportunity));
    d["has_witness"] = bool_ndarray(std::move(ln.has_witness));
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
        side["composition"] = vec_to_ndarray(std::move(rc.composition), {static_cast<size_t>(n_owned), static_cast<size_t>(K)});
        side["level_gdna"] = lane_capture(std::move(rc.lanes[0]), n_owned, K);
        side["level_rna_pos"] = lane_capture(std::move(rc.lanes[1]), n_owned, K);
        side["level_rna_neg"] = lane_capture(std::move(rc.lanes[2]), n_owned, K);
        sides.append(side);
    }
    return sides;
}

// A block's delivered cube rows as (slot, pos, has_pos, neg, has_neg, total, opportunity, rho), or None.
nb::object cube_capture(CubeStore&& c, int K) {
    const size_t d = c.slot.size(), k = static_cast<size_t>(K);
    if (!d) return nb::none();
    return nb::make_tuple(vec_to_ndarray(std::move(c.slot)), vec_to_ndarray(std::move(c.pos), {d, k}),
                          bool_ndarray(std::move(c.has_pos)), vec_to_ndarray(std::move(c.neg), {d, k}),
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
// arrive as copies of the incoming belief and are written in place on the owned slots; `atom` is None or each slot's
// no-RNA atom, and `out_atom` None or the array each solved slot's posterior odds of it are written to; `diagnostics`
// is None or a dict of capture arrays to fill. Returns a dict: `counts` (B, 2, 2) int64, per assertion (violations,
// eligible); `assertions`, their names; `rows_delivered` and `cube_delivered`, (B,) bool; and under a capture `cubes`,
// per block None or the delivered cube rows as (slot, pos, has_pos, neg, has_neg, total, opportunity, rho) in the
// block's local slots, and `received`, per block None or the two received tables as dicts.
nb::dict solve_blocks(BoolVec is_boundary, BoolVec is_exon, BoolVec free_pos, BoolVec free_neg, BoolVec exon_pos,
                      BoolVec exon_neg, BoolVec terminal, IdxVec left, IdxVec right, FlagVec flags, Mat cnt,
                      Mat spliced, Mat sj_count, Mat sj_count_lo, Mat sj_count_hi, Mat route_rate_lo,
                      Mat route_rate_hi, Vec eff_gdna, Vec eff_rna,
                      nb::ndarray<int64_t, nb::ndim<2>, nb::c_contig, nb::device::cpu> blocks, double kappa,
                      Vec lam, int n_tilt, int policy, double rho_gdna, double rho_rna, bool split_live,
                      nb::object gdna, nb::object background, Vec out_fpos, Vec out_fneg, Vec out_fg, Vec out_var,
                      Vec out_error, BoolVec out_has_composition, nb::object atom, nb::object out_atom,
                      nb::object diagnostics, int n_threads, nb::object kept) {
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
    if (!std::isfinite(rho_gdna) || rho_gdna < 0.0 || !std::isfinite(rho_rna) || rho_rna < 0.0)
        throw std::invalid_argument("solve_blocks: rho_gdna and rho_rna must be finite and non-negative");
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
    check_n2(cnt, "cnt");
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
    P::Arm curve;  // the fitted gDNA arm's curve, or none
    const std::vector<Vec> arm = arm_tuple(gdna, 2, "solve_blocks");
    if (!arm.empty()) {
        curve.log_rho = arm[0].data(); curve.logP = arm[1].data();
        curve.G = static_cast<int>(arm[0].shape(0));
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
                out_has_composition.data()};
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
    const OutputBuffers buffers{out_fpos, out_fneg, out_fg, out_var, out_error, out_has_composition,
                                posterior, own_evidence, lam_rows};
    buffers.check({is_boundary, is_exon, free_pos, free_neg, exon_pos, exon_neg, terminal, left, right,
                   flags, cnt, spliced, sj_count, sj_count_lo, sj_count_hi, route_rate_lo, route_rate_hi,
                   eff_gdna, eff_rna, blocks, lam, prior});
    for (const auto& part : arm) buffers.check({part});
    const P::Grid grid(lam.data(), K, kappa, n_tilt, &curve);
    const Sweep W{ChainArrays{is_boundary.data(), is_exon.data(), free_pos.data(), free_neg.data(), exon_pos.data(),
                              exon_neg.data(), terminal.data(), flags.data(), cnt.data(), spliced.data(),
                              sj_count.data(), sj_count_lo.data(), sj_count_hi.data(), route_rate_lo.data(),
                              route_rate_hi.data(), eff_gdna.data(), eff_rna.data()},
                  left.data(), right.data(), kappa, lam.data(), K, policy, rho_gdna, rho_rna, split_live, &grid,
                  want_capture, bg_ptr, prior.is_valid() ? prior.data() : nullptr, posterior.is_valid() ? posterior.data() : nullptr,
                  kept.is_none() ? nullptr : nb::cast<tilt_cache::TiltCache*>(kept)};
    std::vector<BlockResult> results(B);
    const int T = pool_threads(n_threads, B);
    std::vector<Arena> arenas(T);
    for (int t = 0; t < T; ++t) arenas[t].tid = t;
    // The cache outlives one call. Hold its lease through the GIL-free work.
    const auto lease = W.tilt ? W.tilt->acquire() : std::unique_lock<std::mutex>{};
    if (W.tilt != nullptr) W.tilt->begin(lam.data(), K, kappa, n, T);
    run_tasks(T, B, [&](int64_t q, int tid) {
        solve_one_block(W, bl[3 * q], bl[3 * q + 1], bl[3 * q + 2], out, arenas[tid], results[q]);
    });
    return sweep_result(results, bl, K);
}

}  // namespace

void bind_cut_shares(nb::module_& m);   // cut_shares.cpp
void bind_capture_places(nb::module_& m);  // capture_places.cpp

NB_MODULE(_solve_impl, m) {
    m.doc() = "The calibration solve: the block pipeline in one call per sweep, the cut shares of the effective lengths, "
              "and what the gDNA around an object says of it.";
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
          nb::arg("split_live"), nb::arg("gdna").none(), nb::arg("background").none(), nb::arg("out_fpos").noconvert(),
          nb::arg("out_fneg").noconvert(), nb::arg("out_fg").noconvert(), nb::arg("out_var").noconvert(),
          nb::arg("out_error").noconvert(), nb::arg("out_has_composition").noconvert(), nb::arg("atom").none(),
          nb::arg("out_atom").none(),
          nb::arg("diagnostics").none(), nb::arg("n_threads"), nb::arg("tilt_cache").none() = nb::none(),
          "Solve every locus block of the chain — the introns' abundance rows, the own evidence, the message layer, the "
          "solve, the write-back, the assertions' counts — on a pool of threads, one block at a time; the belief and "
          "`has_composition` written in place on the owned slots; the counts and the capture returned. `kappa` is 1/2 "
          "where the library's strand channel is dead. `atom` is None or each slot's no-RNA atom, the log prior odds of "
          "gDNA whole against the lattice's reference mass (-inf: none); `out_atom` is None or the array each solved "
          "slot's log posterior odds of its atom are written to. `tilt_cache` is None or the calibration's TiltCache, "
          "from which the solve reads back the tilt integrals of a slot whose inputs it has kept. Bit-identical at every "
          "thread count, and with or without the cache.");
    nb::class_<tilt_cache::TiltCache>(m, "TiltCache",
                                      "One calibration's tilt integrals, kept across its sweeps on one lattice: each "
                                      "slot's inputs and the λ rows it has integrated. Emptied by a sweep on another "
                                      "lattice or κ; its memory returns to the system when it is dropped.")
        .def(nb::init<>())
        .def("clear", &tilt_cache::TiltCache::clear, "Empty the cache and return its memory.")
        .def_prop_ro("rows_reused", &tilt_cache::TiltCache::rows_reused, "The last sweep's rows read back.")
        .def_prop_ro("rows_computed", &tilt_cache::TiltCache::rows_computed,
                     "The last sweep's rows integrated and kept.")
        .def_prop_ro("nbytes", &tilt_cache::TiltCache::bytes, "The memory the cache has mapped.");
    m.def("departure_evidence", &departure_evidence, nb::arg("sense"), nb::arg("antisense"), nb::arg("exposure"),
          nb::arg("log_rate"), nb::arg("size"), nb::arg("kappa"), nb::arg("lam"), nb::arg("out").noconvert(),
          nb::arg("n_threads"),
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
