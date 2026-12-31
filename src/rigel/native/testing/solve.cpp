// testing/solve.cpp — `_solve_impl.testing`: the calibration solve's kernels bound for the gates, which production never
// calls. Each runs the production kernel on arrays the call receives or allocates and returns.
//
//   psi_solve        ψ slot by slot, as the sweep solves each (`psi_kernel.h`).
//   psi_cube, psi_marginal, read_posterior, compose, gdna_arm
//                    ψ's pieces.
//   transfer_prepare, transfer_pass, transfer_solve
//                    the transfer policy's three kernels (`transfer_kernel.h`) on tables the call allocates and returns,
//                    or the harness builds by hand (`tests/calibration/_transfer_harness.py`).
//   surroundings     what lies around each object on its own target bases (`capture_places.h`).
//   the row constructors of `transfer_rows.h` and the blur's radius, and the builders' flag predicates, each returning
//   a fresh array; and the constants the gates read (FLAT_ROW_SPREAD, MARGINAL_NODES, JEFFREYS_REF, and RULE_CODES,
//   the composition rules' codes by name).

#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include "capture_places.h"
#include "constants.h"
#include "ndarray_util.h"
#include "psi_kernel.h"
#include "solve_bindings.h"
#include "testing/bind_testing.h"
#include "thread_pool.h"
#include "tilt_cache.h"
#include "transfer_kernel.h"
#include "transfer_store.h"

namespace nb = nanobind;
using namespace transfer_kernel;
using namespace solve_bindings;
using rigel::bool_ndarray;
using rigel::vec_to_ndarray;

namespace {

size_t sz(int x) { return static_cast<size_t>(x); }
int K_of(const Vec& v) { return static_cast<int>(v.shape(0)); }

// The other objects' values, each times the chance that a fragment of theirs holds a base drawn from the target bases
// the object's own fragments hold.
nb::object surroundings(rigel::Array1<int32_t> ref, rigel::Array1<int64_t> start, rigel::Array1<int64_t> end,
                        rigel::Array1<bool> target, Vec fl_pmf, Vec value) {
    const rigel::places::Layout layout(ref.data(), start.data(), end.data(), target.data(),
                                       static_cast<int64_t>(ref.shape(0)));
    const rigel::places::Lengths lengths(fl_pmf.data(), static_cast<int64_t>(fl_pmf.shape(0)));
    rigel::ThreadPool pool(1);
    std::vector<double> out(static_cast<size_t>(layout.n_regions + layout.n_boundaries));
    if (value.shape(0) != out.size()) throw std::invalid_argument("surroundings: one value an object");
    rigel::places::Overlaps(layout, lengths, pool).around(value.data(), 1, out.data(), pool);
    return vec_to_ndarray(std::move(out));
}

// ---- ψ ----

// The fitted gDNA arm's arrays as a call receives them: None, or (log_rho, logP, mass, eff).
struct ArmArrays {
    Vec log_rho, logP, mass, eff;
    P::Arm arm;
    ArmArrays(nb::object gdna, int m) {
        const std::vector<Vec> a = arm_tuple(gdna, 4, "psi");
        if (a.empty()) return;
        log_rho = a[0]; logP = a[1]; mass = a[2]; eff = a[3];
        if (static_cast<int64_t>(mass.shape(0)) != m || static_cast<int64_t>(eff.shape(0)) != m)
            throw std::invalid_argument("psi: the gDNA arm's support is not one (mass, eff) per slot");
        arm = P::Arm{log_rho.data(), logP.data(), static_cast<int>(log_rho.shape(0)), mass.data(), eff.data()};
    }
    ArmArrays(const ArmArrays&) = delete;
};

// The delivered composition rows as a call receives them: None or (m, K).
struct RowPriors {
    bool present;
    Mat rows;
    RowPriors(nb::object row_logprior, int m, int K) : present(!row_logprior.is_none()) {
        if (present) rows = nb::cast<Mat>(row_logprior);
        if (present && (static_cast<int64_t>(rows.shape(0)) != m || static_cast<int64_t>(rows.shape(1)) != K))
            throw std::invalid_argument("psi: row_logprior must have shape (m, K)");
    }
    const double* row(int i) const { return present ? rows.data() + static_cast<size_t>(i) * rows.shape(1) : nullptr; }
};

// The delivered RNA level rows as a call receives them (`simplex_logodds.CubeRows`), unpacked over m slots.
P::Rows unpack_rows(int m, int K, IdxVec& cube_slot, Mat& cube_pos, BoolVec& has_pos, Mat& cube_neg,
                           BoolVec& has_neg, Vec& cube_u, Vec& cube_total, Vec& cube_opportunity, Vec& cube_rho) {
    const int64_t d64 = static_cast<int64_t>(cube_slot.shape(0));
    if (d64 > std::numeric_limits<int>::max())
        throw std::invalid_argument("psi: delivered row count exceeds int capacity");
    const int d = static_cast<int>(d64);
    if (static_cast<int64_t>(cube_pos.shape(0)) != d64 || static_cast<int64_t>(has_pos.shape(0)) != d64 ||
        static_cast<int64_t>(cube_neg.shape(0)) != d64 || static_cast<int64_t>(has_neg.shape(0)) != d64 ||
        static_cast<int64_t>(cube_total.shape(0)) != d64 || static_cast<int64_t>(cube_opportunity.shape(0)) != d64 ||
        static_cast<int64_t>(cube_rho.shape(0)) != d64)
        throw std::invalid_argument("psi: delivered cube arrays disagree on row count");
    if (d) {
        if (static_cast<int64_t>(cube_pos.shape(1)) != K || static_cast<int64_t>(cube_neg.shape(1)) != K ||
            static_cast<int64_t>(cube_u.shape(0)) != K)
            throw std::invalid_argument("psi: a delivered row is not on the solve grid");
        check_grid(cube_u, "psi");
        const int64_t* sp = cube_slot.data();
        for (int r = 0; r < d; ++r) {
            if (sp[r] < 0 || sp[r] >= m)
                throw std::invalid_argument("psi: a delivered row names a slot outside [0, m)");
        }
    }
    return P::unpack_rows(m, K, d, cube_slot.data(), cube_pos.data(), has_pos.data(), cube_neg.data(), has_neg.data(),
                          cube_u.data(), cube_total.data(), cube_opportunity.data(), cube_rho.data());
}

// Validate per-slot array lengths and scalar inputs for PsiInputs before constructing member objects.
bool check_psi_inputs(const Vec& u_pos, const Vec& u_neg, const BoolVec& allow_pos, const BoolVec& allow_neg,
                             double kappa, const Vec& lam, int n_tilt) {
    const int64_t m = static_cast<int64_t>(u_pos.shape(0));
    if (m > std::numeric_limits<int>::max())
        throw std::invalid_argument("psi: slot count exceeds int capacity");
    if (static_cast<int64_t>(u_neg.shape(0)) != m || static_cast<int64_t>(allow_pos.shape(0)) != m ||
        static_cast<int64_t>(allow_neg.shape(0)) != m)
        throw std::invalid_argument("psi: per-slot input arrays must have the same length");
    if (n_tilt < 2)
        throw std::invalid_argument("psi: the tilt needs at least two nodes");
    if (!std::isfinite(kappa))
        throw std::invalid_argument("psi: kappa must be finite");
    const double *up = aligned_data(u_pos), *un = aligned_data(u_neg);
    for (int64_t i = 0; i < m; ++i)
        if (!(std::isfinite(up[i]) && up[i] >= 0.0 && std::isfinite(un[i]) && un[i] >= 0.0))
            throw std::invalid_argument("psi: counts must be finite and non-negative");
    check_grid(lam, "psi");
    return true;
}

// ψ's inputs as the calls below receive them: the per-slot counts and admissibility; the fitted
// gDNA arm; the delivered composition rows and RNA level rows; and the grid they are read on.
struct PsiInputs {
    Vec u_pos, u_neg, lam;
    BoolVec allow_pos, allow_neg;
    // the delivered RNA level rows' arrays, which `delivered` points into
    IdxVec cube_slot; Mat cube_pos, cube_neg; BoolVec cube_has_pos, cube_has_neg; Vec cube_u, cube_total, cube_opp, cube_rho;
    bool validated;
    ArmArrays arm;
    RowPriors priors;
    P::Rows delivered;
    P::Grid grid;

    PsiInputs(Vec u_pos_, Vec u_neg_, BoolVec allow_pos_, BoolVec allow_neg_, const P::StrandLaw& law, Vec lam_,
              nb::object gdna, nb::object row_logprior, IdxVec cube_slot_, Mat cube_pos_, BoolVec cube_has_pos_,
              Mat cube_neg_, BoolVec cube_has_neg_, Vec cube_u_, Vec cube_total_, Vec cube_opportunity_, Vec cube_rho_,
              int n_tilt)
        : u_pos(u_pos_), u_neg(u_neg_), lam(lam_),
          allow_pos(allow_pos_), allow_neg(allow_neg_), cube_slot(cube_slot_), cube_pos(cube_pos_),
          cube_neg(cube_neg_), cube_has_pos(cube_has_pos_), cube_has_neg(cube_has_neg_), cube_u(cube_u_),
          cube_total(cube_total_), cube_opp(cube_opportunity_), cube_rho(cube_rho_),
          validated(check_psi_inputs(u_pos, u_neg, allow_pos, allow_neg, law.kappa, lam, n_tilt)),
          arm(gdna, slots()), priors(row_logprior, slots(), K()),
          delivered(unpack_rows(slots(), K(), cube_slot, cube_pos, cube_has_pos, cube_neg, cube_has_neg, cube_u,
                                cube_total, cube_opp, cube_rho)),
          grid(lam.data(), K(), law, n_tilt) {}
    PsiInputs(const PsiInputs&) = delete;

    int slots() const { return static_cast<int>(u_pos.shape(0)); }
    int K() const { return static_cast<int>(lam.shape(0)); }

    // Slot i's inputs to ψ.
    P::SlotInputs slot(int i) const {
        const bool built = arm.arm.built();
        return P::SlotInputs{u_pos.data()[i], u_neg.data()[i], allow_pos.data()[i], allow_neg.data()[i],
                             built ? &arm.arm : nullptr, built ? arm.arm.shift(i) : 0.0,
                             priors.row(i), delivered.index[i] >= 0 ? &delivered.rows[delivered.index[i]] : nullptr};
    }
};

// ψ as the sweep solves it: each slot's f_g, f_pos, f_neg and the variance and error of log f_g, a row a slot. A slot that
// admits no RNA or holds nothing is not solved, and its row stays as it came. `tilt_cache` is None or a TiltCache.
void psi_solve(Vec u_pos, Vec u_neg, BoolVec allow_pos, BoolVec allow_neg, double kappa, Vec lam, nb::object gdna,
               nb::object row_logprior, IdxVec cube_slot, Mat cube_pos, BoolVec cube_has_pos, Mat cube_neg,
               BoolVec cube_has_neg, Vec cube_u, Vec cube_total, Vec cube_opportunity, Vec cube_rho, int n_tilt,
               Mat out, nb::object tilt_cache, double spread) {
    const PsiInputs in(u_pos, u_neg, allow_pos, allow_neg, P::StrandLaw{kappa, spread}, lam, gdna, row_logprior, cube_slot, cube_pos,
                       cube_has_pos, cube_neg, cube_has_neg, cube_u, cube_total, cube_opportunity, cube_rho, n_tilt);
    if (static_cast<int64_t>(out.shape(0)) != in.slots() || out.shape(1) != 5)
        throw std::invalid_argument("psi_solve: out is not (m, 5)");
    auto* cache = tilt_cache.is_none() ? nullptr : nb::cast<tilt_cache::TiltCache*>(tilt_cache);
    if (cache != nullptr) cache->begin(lam.data(), in.K(), in.grid.law, in.slots(), 1);
    P::Scratch scratch;
    for (int i = 0; i < in.slots(); ++i) {
        const P::SlotInputs s = in.slot(i);
        P::RowStore* kept = cache != nullptr && s.row != nullptr && s.ap && s.an ? cache->rows_for(i, s, 0) : nullptr;
        if (!(s.ap || s.an) || !(s.u_pos + s.u_neg > 0.0)) continue;
        const P::Solved f = P::solve_slot(in.grid, s, scratch, kept);
        const double row[5] = {f.f_g, f.f_pos, f.f_neg, f.variance, f.error};
        std::copy_n(row, 5, out.data() + sz(i) * 5);
    }
}

// ψ itself: the cube (m, K, C) with the two strand-fraction grids and the tilt beside it, for slots of one class
// (ambig: n_tilt + 2 columns; else one).
void psi_cube(Vec u_pos, Vec u_neg, BoolVec allow_pos, BoolVec allow_neg, double kappa, Vec lam, nb::object gdna,
              nb::object row_logprior, IdxVec cube_slot, Mat cube_pos, BoolVec cube_has_pos, Mat cube_neg,
              BoolVec cube_has_neg, Vec cube_u, Vec cube_total, Vec cube_opportunity, Vec cube_rho, int n_tilt,
              bool ambig, Cube out_psi, Cube out_fpos, Cube out_fneg, Cube out_tau) {
    const PsiInputs in(u_pos, u_neg, allow_pos, allow_neg, P::StrandLaw{kappa, 0.0}, lam, gdna, row_logprior, cube_slot, cube_pos,
                       cube_has_pos, cube_neg, cube_has_neg, cube_u, cube_total, cube_opportunity, cube_rho, n_tilt);
    const int m = in.slots(), K = in.K(), C = in.grid.columns(ambig);
    auto check_cube = [m, K, C](const Cube& a, const char* name) {
        if (static_cast<int64_t>(a.shape(0)) != m || static_cast<int64_t>(a.shape(1)) != K ||
            static_cast<int64_t>(a.shape(2)) != C)
            throw std::invalid_argument(std::string("psi_cube: ") + name + " is not (m, K, columns)");
    };
    check_cube(out_psi, "out_psi");
    check_cube(out_fpos, "out_fpos");
    check_cube(out_fneg, "out_fneg");
    check_cube(out_tau, "out_tau");
    P::Scratch scratch;
    for (int i = 0; i < in.slots(); ++i) {
        const size_t off = sz(i) * K * C;
        P::slot_cube(in.grid, in.slot(i), ambig, out_psi.data() + off, out_fpos.data() + off, out_fneg.data() + off,
                     out_tau.data() + off, scratch);
    }
}

// Convergence diagnostics for delivered AMBIG tilt quadrature over all (slot, λ) rows: returns
// (unconverged_rows, max_splits_used) under `max_splits` (defaults to GK_MAX_SPLITS).
nb::tuple psi_tilt_stats(Vec u_pos, Vec u_neg, BoolVec allow_pos, BoolVec allow_neg, double kappa, Vec lam,
                         IdxVec cube_slot, Mat cube_pos, BoolVec cube_has_pos, Mat cube_neg, BoolVec cube_has_neg,
                         Vec cube_u, Vec cube_total, Vec cube_opportunity, Vec cube_rho, int n_tilt, int max_splits,
                         bool details) {
    const PsiInputs in(u_pos, u_neg, allow_pos, allow_neg, P::StrandLaw{kappa, 0.0}, lam, nb::none(), nb::none(), cube_slot, cube_pos,
                       cube_has_pos, cube_neg, cube_has_neg, cube_u, cube_total, cube_opportunity, cube_rho, n_tilt);
    P::JointTiltScratch W;
    nb::list rows;
    const int K = in.K();
    for (int i = 0; i < in.slots(); ++i) {
        const P::SlotInputs s = in.slot(i);
        if (!(s.ap && s.an) || s.row == nullptr || (s.row->pos == nullptr && s.row->neg == nullptr)) continue;
        const double log_sr = P::delivered_log_scale(*s.row);
        if (!std::isfinite(log_sr) || !P::prep_delivered_slot(*s.row, W)) continue;
        const double n = s.u_pos + s.u_neg;
        for (int k = 0; k < K; ++k) {
            const auto r = P::gk7_integrate(in.grid, s, n, k, log_sr, W, max_splits);
            if (details) {
                rows.append(nb::make_tuple(i, k, r.converged, r.splits_used, r.peak, r.mass, r.m_pos, r.m_neg));
            }
        }
    }
    if (details) return nb::make_tuple(W.unconverged_rows, W.max_splits_used, rows);
    return nb::make_tuple(W.unconverged_rows, W.max_splits_used);
}

// The θ-marginal the solve integrates (`marginalize`), at the nodes `lam`: per slot and node its log mass and the RNA's
// mean share on each strand, (m, K, 3). A node the solve skips as negligible holds an upper bound of its log mass, and no
// share.
void psi_marginal(Vec u_pos, Vec u_neg, BoolVec allow_pos, BoolVec allow_neg, double kappa, Vec lam, nb::object gdna,
                  nb::object row_logprior, IdxVec cube_slot, Mat cube_pos, BoolVec cube_has_pos, Mat cube_neg,
                  BoolVec cube_has_neg, Vec cube_u, Vec cube_total, Vec cube_opportunity, Vec cube_rho, int n_tilt,
                  Cube out, double spread) {
    const PsiInputs in(u_pos, u_neg, allow_pos, allow_neg, P::StrandLaw{kappa, spread}, lam, gdna, row_logprior, cube_slot, cube_pos,
                       cube_has_pos, cube_neg, cube_has_neg, cube_u, cube_total, cube_opportunity, cube_rho, n_tilt);
    const int m = in.slots(), K = in.K();
    if (static_cast<int64_t>(out.shape(0)) != m || static_cast<int64_t>(out.shape(1)) != K || out.shape(2) != 3)
        throw std::invalid_argument("psi_marginal: out is not (m, K, 3)");
    P::Scratch scratch;
    for (int i = 0; i < m; ++i) {
        P::marginalize(in.grid, P::as_read(in.grid.law, in.slot(i)), scratch, nullptr, P::NEG_INF);
        for (int k = 0; k < K; ++k) {
            const P::Node& v = scratch.fresh[sz(k)];
            double* at = out.data() + (sz(i) * K + k) * 3;
            at[0] = v.log_mass; at[1] = v.f_pos; at[2] = v.f_neg;
        }
    }
}

// The read-out of posteriors given at λ nodes, one log density per row: each row's median share and the variance and the
// error of its log, with no node added.
void read_posterior(Mat log_density, Vec lam, Vec out_fg, Vec out_var, Vec out_error) {
    const int m = static_cast<int>(log_density.shape(0)), K = K_of(lam);
    P::Scratch scratch;
    for (int i = 0; i < m; ++i) {
        scratch.mesh.assign(sz(K), P::Node{});
        for (int k = 0; k < K; ++k) {
            const double l = lam.data()[k];
            scratch.mesh[sz(k)] = P::Node{l, log_density.data()[sz(i) * K + k], 0.0, 0.0};
        }
        P::weigh(scratch);
        const P::Readout r = P::read_mesh(P::NEG_INF, false, scratch);
        out_fg.data()[i] = r.fg;
        out_var.data()[i] = r.variance;
        out_error.data()[i] = r.error;
    }
}

// The fitted gDNA arm as an (m, K) matrix: the kernel's own construction at every (slot, cell).
void gdna_arm(Vec log_rho, Vec logP, Vec lam, Vec mass, Vec eff, Mat out) {
    const int m = static_cast<int>(mass.shape(0)), K = K_of(lam);
    if (static_cast<int>(out.shape(0)) != m || static_cast<int>(out.shape(1)) != K)
        throw std::invalid_argument("gdna_arm: the output is not (m, K)");
    check_arm_curve(log_rho, aligned_data(logP), logP.shape(0), "gdna_arm");
    if (static_cast<int>(eff.shape(0)) != m)
        throw std::invalid_argument("gdna_arm: the support is not one (mass, eff) per slot");
    const P::Arm arm{log_rho.data(), logP.data(), static_cast<int>(log_rho.shape(0)), mass.data(), eff.data()};
    std::vector<double> log_frac(K);
    for (int k = 0; k < K; ++k) log_frac[k] = P::arm_abscissa(sigmoid(lam.data()[k]));
    for (int i = 0; i < m; ++i) {
        const double sh = arm.shift(i);
        double* o = out.data() + sz(i) * K;
        for (int k = 0; k < K; ++k) o[k] = arm.at(log_frac[k], sh);
    }
}

void compose(Vec f_g, Vec w_pos, BoolVec allow_pos, BoolVec allow_neg, Vec out_fpos, Vec out_fneg) {
    for (size_t i = 0; i < f_g.shape(0); ++i)
        P::compose(f_g.data()[i], w_pos.data()[i], allow_pos.data()[i], allow_neg.data()[i], out_fpos.data()[i],
                   out_fneg.data()[i]);
}

// ---- the transfer kernels, on tables the call allocates and returns ----

const char* const FACE_PARAMS[7] = {"n_u", "n_s", "a_b", "a_x", "a_r_b", "a_r_x", "splice_rate"};
const char* const LANE_NAMES[3] = {"gdna", "pos", "neg"};

// One lane of the builders' tables as the harness reads it.
nb::dict lane_tables(BuilderTables::Lane&& L, int l, int n, int K, int n_flux_rows, const ChainSums& sums,
                     const ChainArrays& obs, nb::object n_u, double rho_ref, double kappa, bool split_live) {
    nb::dict d;
    d["field"] = l;
    d["face"] = bool_ndarray(std::move(L.face), {sz(n), 2});
    const double* a = l == 0 ? obs.a_g : obs.a_r;
    d["empty"] = bool_ndarray(std::move(L.empty));
    d["own_rows"] = vec_to_ndarray(std::vector<double>(L.own_rows.begin(), L.own_rows.end()), {sz(n), sz(K)});
    d["own_mask"] = bool_ndarray(std::move(L.own_mask));
    d["rho_ref"] = rho_ref;
    d["total"] = n_u;
    if (l == 0) {
        d["count"] = n_u;
        d["a"] = vec_to_ndarray(std::vector<double>(a, a + n));
        d["other"] = nb::none();
    } else {
        const int col_read = read_column(l - 1, kappa);
        d["count"] = vec_to_ndarray(std::vector<double>(sums.cnt_col[col_read]));
        d["a"] = vec_to_ndarray(std::vector<double>(a, a + n));
        d["other"] = split_live ? vec_to_ndarray(std::vector<double>(sums.cnt_col[1 - col_read])) : nb::none();
    }
    L.flux_store.resize(sz(n_flux_rows) * K);
    d["flux_rows"] = vec_to_ndarray(std::move(L.flux_store), {sz(n_flux_rows), sz(K)});
    d["flux_index"] = vec_to_ndarray(std::move(L.flux_index), {sz(n), 2});
    d["evidence"] = vec_to_ndarray(std::move(L.evidence), {sz(n), 2});
    d["evidence_mask"] = bool_ndarray(std::move(L.evidence_mask));
    return d;
}

// One block's tables as the gates read them, every row made: a dict of fresh arrays. A face that maps the sender's grid
// into the recipient's has its map in `rows`.
nb::dict transfer_prepare(Vec lam, BoolVec is_boundary, BoolVec is_exon, BoolVec free_pos, BoolVec free_neg,
                          BoolVec exon_pos, BoolVec exon_neg, BoolVec terminal, IdxVec left, IdxVec right,
                          FlagVec flags, Mat cnt, Mat spliced, Mat sj_count, Mat sj_count_lo, Mat sj_count_hi,
                          Mat route_rate_lo, Mat route_rate_hi, Vec eff_gdna, Vec eff_rna,
                          BoolVec has_own_composition, double kappa, double rho_gdna, double rho_rna,
                          bool split_live) {
    const int n = static_cast<int>(free_pos.shape(0)), K = K_of(lam);
    const ChainArrays obs{is_boundary.data(), is_exon.data(), free_pos.data(), free_neg.data(), exon_pos.data(),
                          exon_neg.data(), terminal.data(), flags.data(), cnt.data(), spliced.data(), sj_count.data(),
                          sj_count_lo.data(), sj_count_hi.data(), route_rate_lo.data(), route_rate_hi.data(),
                          eff_gdna.data(), eff_rna.data()};
    ChainSums sums;
    sums.fill(obs, n);
    const Chain c = chain_of(obs, sums, n, left.data(), right.data(), has_own_composition.data(), lam.data(), K, kappa);
    BuilderTables T;
    Scratch S(lam.data(), K);
    OwnRows rows = T.build(c, rho_gdna, rho_rna, S);
    for (int x = 0; x < n; ++x) {
        rows.claim(x);
        for (int l = rho_gdna > 0.0 ? 0 : 1; l < 3; ++l) rows.level(l, x);
    }
    const FacesView F = T.faces();
    std::vector<int32_t> map_of(sz(n) * 2, -1);
    std::vector<double> maps, map(sz(K));
    for (size_t at = 0; at < map_of.size(); ++at) {
        const double shift = F.kind[at] == FORWARD ? F.shift(at) : 0.0;
        if (F.kind[at] == TRANSPORT) F.map(at, S.share.data(), K, map.data());
        else if (shift != 0.0) for (int k = 0; k < K; ++k) map[sz(k)] = lam.data()[k] + shift;
        else continue;
        map_of[at] = static_cast<int32_t>(maps.size() / sz(K));
        maps.insert(maps.end(), map.begin(), map.end());
    }

    nb::dict out;
    out["lam"] = vec_to_ndarray(std::vector<double>(lam.data(), lam.data() + K));
    nb::object n_u = vec_to_ndarray(std::vector<double>(sums.n_u));
    out["n_u"] = n_u;
    nb::dict own;
    own["rows"] = vec_to_ndarray(std::vector<double>(T.own_rows.begin(), T.own_rows.end()), {sz(n), sz(K)});
    own["mask"] = bool_ndarray(std::move(T.own_mask));
    out["own"] = own;
    nb::dict faces;
    faces["kind"] = vec_to_ndarray(std::move(T.f_kind), {sz(n), 2});
    faces["row"] = vec_to_ndarray(std::move(map_of), {sz(n), 2});
    for (int q = 0; q < 7; ++q) faces[FACE_PARAMS[q]] = vec_to_ndarray(std::move(T.f_par[q]), {sz(n), 2});
    const size_t n_maps = maps.size() / sz(K);
    faces["rows"] = vec_to_ndarray(std::move(maps), {n_maps, sz(K)});
    out["faces"] = faces;
    nb::dict lanes;
    for (int l = rho_gdna > 0.0 ? 0 : 1; l < 3; ++l)
        lanes[LANE_NAMES[l]] = lane_tables(std::move(T.lanes[l]), l, n, K, l == 0 ? 0 : rows.flux_rows(l - 1), sums, obs,
                                           n_u, l == 0 ? rho_gdna : rho_rna, kappa, split_live);
    out["lanes"] = lanes;
    return out;
}

// A received table's dict (the harness's `Received.arrays()`), as the pass writes it in place.
struct ReceivedArrays {
    BoolVec has_nbr, has_comp;
    Mat comp;
    struct L { BoolVec present, has_evidence; Mat profile; Vec count, opp, rna, rnav; } lanes[3];
    ReceivedView view;
    explicit ReceivedArrays(nb::dict d) {
        has_nbr = exact<BoolVec>(d["has_neighbour"]);
        has_comp = exact<BoolVec>(d["has_composition"]);
        comp = exact<Mat>(d["composition"]);
        const char* names[3] = {"level_gdna", "level_rna_pos", "level_rna_neg"};
        view.has_neighbour = has_nbr.data(); view.has_composition = has_comp.data(); view.composition = comp.data();
        view.K = static_cast<int>(comp.shape(1));
        for (int l = 0; l < 3; ++l) {
            nb::dict ld = nb::cast<nb::dict>(d[names[l]]);
            L& x = lanes[l];
            x.present = exact<BoolVec>(ld["present"]); x.profile = exact<Mat>(ld["profile"]);
            x.count = exact<Vec>(ld["count"]); x.opp = exact<Vec>(ld["opportunity"]);
            x.has_evidence = exact<BoolVec>(ld["has_evidence"]); x.rna = exact<Vec>(ld["rna_count"]);
            x.rnav = exact<Vec>(ld["rna_count_var"]);
            view.lanes[l] = LevelsView{x.present.data(), x.profile.data(), x.count.data(), x.opp.data(),
                                       x.has_evidence.data(), x.rna.data(), x.rnav.data(), view.K};
        }
    }
};

// The tables dict `transfer_prepare` returns, or the harness builds by hand, as the pass and the solve read it.
struct TablesArrays {
    Vec lam; Mat own_rows; BoolVec own_mask;
    KindMat f_kind; Mat f_par[7];
    struct L {
        bool built = false; BoolMat face; BoolVec empty, own_mask, evidence_mask;
        Mat own_rows, evidence; IdxMat flux_index; Vec count, a, other, total; bool has_other = false;
        std::vector<double> flux_rows;
        double rho_ref = 0.0;
    } lanes[3];
    int n = 0, K = 0;
    explicit TablesArrays(nb::dict t) {
        lam = nb::cast<Vec>(t["lam"]); K = K_of(lam);
        nb::dict o = nb::cast<nb::dict>(t["own"]);
        own_rows = nb::cast<Mat>(o["rows"]); own_mask = nb::cast<BoolVec>(o["mask"]);
        n = static_cast<int>(own_mask.shape(0));
        nb::dict f = nb::cast<nb::dict>(t["faces"]);
        f_kind = nb::cast<KindMat>(f["kind"]);
        for (int q = 0; q < 7; ++q) f_par[q] = nb::cast<Mat>(f[FACE_PARAMS[q]]);
        nb::dict ls = nb::cast<nb::dict>(t["lanes"]);
        for (int l = 0; l < 3; ++l) {
            if (!ls.contains(LANE_NAMES[l])) continue;
            nb::dict d = nb::cast<nb::dict>(ls[LANE_NAMES[l]]);
            L& x = lanes[l];
            x.built = true;
            if (nb::cast<int>(d["field"]) != l) throw std::invalid_argument("a lane's field is its place among the three");
            x.face = nb::cast<BoolMat>(d["face"]); x.empty = nb::cast<BoolVec>(d["empty"]);
            x.own_rows = nb::cast<Mat>(d["own_rows"]); x.own_mask = nb::cast<BoolVec>(d["own_mask"]);
            x.count = nb::cast<Vec>(d["count"]); x.a = nb::cast<Vec>(d["a"]); x.total = nb::cast<Vec>(d["total"]);
            x.has_other = !d["other"].is_none();
            if (x.has_other) x.other = nb::cast<Vec>(d["other"]);
            const Mat flux = nb::cast<Mat>(d["flux_rows"]);
            x.flux_rows.assign(flux.data(), flux.data() + flux.size());
            x.flux_index = nb::cast<IdxMat>(d["flux_index"]);
            x.evidence = nb::cast<Mat>(d["evidence"]); x.evidence_mask = nb::cast<BoolVec>(d["evidence_mask"]);
            x.rho_ref = nb::cast<double>(d["rho_ref"]);
        }
    }
    FacesView faces() const {
        return FacesView{f_kind.data(), f_par[0].data(), f_par[1].data(), f_par[2].data(),
                         f_par[3].data(), f_par[4].data(), f_par[5].data(), f_par[6].data()};
    }
    // Every row as the tables hold it: none is to be made.
    OwnRows own() {
        LaneOut out[3] = {};
        for (int l = 0; l < 3; ++l) {
            L& x = lanes[l];
            if (!x.built) continue;
            out[l] = LaneOut{x.face.data(), x.empty.data(), RowsOut{x.own_rows.data(), x.own_mask.data(), K},
                             RowStore{&x.flux_rows, K}, x.flux_index.data(), x.evidence.data(), x.evidence_mask.data()};
        }
        return OwnRows(nullptr, RowsOut{own_rows.data(), own_mask.data(), K}, out, 0.0, 0.0, nullptr, nullptr);
    }
    std::vector<LaneView> lane_views() const {
        std::vector<LaneView> v(3);
        for (int l = 0; l < 3; ++l) {
            const L& x = lanes[l];
            if (x.built)
                v[sz(l)] = LaneView{true, x.face.data(), x.empty.data(), x.count.data(), x.a.data(),
                                    x.has_other ? x.other.data() : nullptr};
        }
        return v;
    }
    SolveLane solve_lane(int l) const {
        const L& x = lanes[l];
        return x.built ? SolveLane{true, x.empty.data(), x.total.data(), x.a.data(), x.rho_ref} : SolveLane{};
    }
};

// One directional pass on the tables, writing the received table in place: the gates' whole passes and single steps.
void transfer_pass(nb::dict tables, nb::dict received, IdxVec seq, IdxVec nbr, BoolVec terminal) {
    TablesArrays T(tables);
    ReceivedArrays R(received);
    if (R.view.K != T.K)
        throw std::invalid_argument("transfer_pass: the tables and the received table disagree on the grid");
    Scratch S(T.lam.data(), T.K);
    OwnRows own = T.own();
    const std::vector<LaneView> lanes = T.lane_views();
    std::vector<uint8_t> known(nbr.shape(0), Held::EVERY_PART);
    std::vector<double> row;
    Held(T.lam.data(), T.K, nbr.data(), terminal.data(), own, T.faces(), lanes.data(), R.view, known.data(), S, row)
        .pass(seq.data(), static_cast<int>(seq.shape(0)));
}

// The two received tables into ψ's channels: (live, rows (n, K), cube dict or None).
nb::tuple transfer_solve(nb::dict tables, nb::dict from_left, nb::dict from_right, BoolVec free_pos, BoolVec free_neg) {
    TablesArrays T(tables);
    ReceivedArrays Lft(from_left), Rgt(from_right);
    const int n = T.n, K = T.K;
    Scratch S(T.lam.data(), K);
    OwnRows own = T.own();
    const std::vector<LaneView> lanes = T.lane_views();
    std::vector<uint8_t> known(sz(n), Held::EVERY_PART);
    std::vector<double> out;
    Held sides[2] = {{T.lam.data(), K, nullptr, nullptr, own, T.faces(), lanes.data(), Lft.view, known.data(), S, out},
                     {T.lam.data(), K, nullptr, nullptr, own, T.faces(), lanes.data(), Rgt.view, known.data(), S, out}};
    const SolveLane solve[3] = {T.solve_lane(0), T.solve_lane(1), T.solve_lane(2)};
    std::vector<double> rows(sz(n) * K, 0.0), bound, row;
    CubeStore store;
    CubeOut cube = store.out(n, K);
    const auto [live, d] = solve_block(T.lam.data(), K, n, sides, own, solve, free_pos.data(), free_neg.data(), nullptr,
                                       rows.data(), cube, S, bound, row);
    nb::object cube_out = nb::none();
    if (d) {
        CubeStore c = store.prefix(d, K);
        nb::dict cd;
        cd["slot"] = vec_to_ndarray(std::move(c.slot));
        cd["profile_pos"] = vec_to_ndarray(std::vector<double>(c.pos.begin(), c.pos.end()), {sz(d), sz(K)});
        cd["has_pos"] = bool_ndarray(std::move(c.has_pos));
        cd["profile_neg"] = vec_to_ndarray(std::vector<double>(c.neg.begin(), c.neg.end()), {sz(d), sz(K)});
        cd["has_neg"] = bool_ndarray(std::move(c.has_neg));
        cd["u"] = vec_to_ndarray(std::vector<double>(T.lam.data(), T.lam.data() + K));
        cd["total"] = vec_to_ndarray(std::move(c.total));
        cd["opportunity"] = vec_to_ndarray(std::move(c.opportunity));
        cd["rho_ref"] = vec_to_ndarray(std::move(c.rho));
        cube_out = cd;
    }
    return nb::make_tuple(live, vec_to_ndarray(std::move(rows), {sz(n), sz(K)}), cube_out);
}

// ---- the row constructors, flag predicates and strand evidence, each on a fresh array ----

// A row constructor's output on the grid `lam`: a fresh (K,) row, written with its own scratch.
template <class Fill>
nb::object row_of(const Vec& lam, Fill&& fill) {
    const int K = K_of(lam);
    Scratch S(lam.data(), K);
    std::vector<double> out(K);
    fill(S, out.data());
    return vec_to_ndarray(std::move(out));
}

void bind_rows(nb::module_& t) {
    t.def("log_negbinom", &log_negbinom, nb::arg("g"), nb::arg("mu"), nb::arg("size"),
          "log NegBinom(g; mean mu, size) at continuous g >= 0, cancellation-free through the Poisson limit.");
    t.def("total_tail", &total_tail, nb::arg("c"), nb::arg("n"),
          "The Poisson upper tail n * log(c / n) - (c - n) where c >= n, safe for n = 0 and overflowing c.");
    t.def("trigamma", &trigamma, nb::arg("x"), "zeta(2, x), the counting variance's one home.");
    t.def("count_logvar", &count_logvar, nb::arg("n"));
    t.def("step_price", &step_price, nb::arg("n_s"), nb::arg("a_s"), nb::arg("n_x"), nb::arg("a_x"));
    t.def("blur_radius", &blur_radius, nb::arg("v"), nb::arg("step"),
          "The blur kernel's half-width in grid steps at variance v: the footprint blur_row convolves over.");
    t.def("blur_row", [](Vec row, Vec lam, double v) {
        return row_of(lam, [&](Scratch& S, double* out) { blur_row(row.data(), K_of(row), lam.data(), v, out, S.blur); });
    }, nb::arg("row"), nb::arg("lam"), nb::arg("v"));
    t.def("premise_row", [](Vec sent) {
        return row_of(sent, [&](Scratch& S, double* out) { S.premise.read(sent.data(), S.blur, out); });
    }, nb::arg("sent"), "A sent composition row as a recipient with a claim of its own reads it.");
    t.def("lower_side", [](Vec p) {
        return row_of(p, [&](Scratch&, double* out) { lower_side(p.data(), K_of(p), out); });
    }, nb::arg("profile"));
    t.def("face_map_lambda", [](Vec lam, double n_u, double a_g_b, double a_r_b, double e_g_e, double e_r_e, double s) {
        return row_of(lam, [&](Scratch& S, double* out) {
            face_map_lambda(S.share.data(), K_of(lam), n_u, a_g_b, a_r_b, e_g_e, e_r_e, s, out);
        });
    }, nb::arg("lam"), nb::arg("n_u"), nb::arg("a_g_b"), nb::arg("a_r_b"), nb::arg("e_g_e"), nb::arg("e_r_e"), nb::arg("s"));
    t.def("transport_row", [](Vec row, Vec lam, Vec map, double n_u, double n_s) {
        return row_of(lam, [&](Scratch& S, double* out) {
            transport_row(row.data(), lam.data(), K_of(lam), map.data(), n_u, n_s, S, out);
        });
    }, nb::arg("row"), nb::arg("lam"), nb::arg("lam_e_of_u"), nb::arg("n_u"), nb::arg("n_s"));
    t.def("splice_out_row", [](Vec row_e, Vec lam, double n_u, double n_s, double a_g_b, double a_g_e, double a_r_b,
                               double a_r_e, double splice_rate, Vec nodes) {
        return row_of(lam, [&](Scratch& S, double* out) {
            splice_out_row(row_e.data(), lam.data(), K_of(lam), n_u, n_s, a_g_b, a_g_e, a_r_b, a_r_e, splice_rate,
                           nodes.data(), K_of(nodes), S, out);
        });
    }, nb::arg("row_e"), nb::arg("lam"), nb::arg("n_u"), nb::arg("n_s"), nb::arg("a_g_b"), nb::arg("a_g_e"),
       nb::arg("a_r_b"), nb::arg("a_r_e"), nb::arg("splice_rate"), nb::arg("nodes"));
    t.def("poisson_level", [](Vec u, double n, double a, double rho_ref) {
        return row_of(u, [&](Scratch&, double* out) { poisson_level(u.data(), K_of(u), n, a, rho_ref, out); });
    }, nb::arg("u"), nb::arg("n"), nb::arg("a"), nb::arg("rho_ref"));
    t.def("level_of_profile", [](Vec row, Vec lam, Vec u, double n, double a, double rho_ref) {
        return row_of(lam, [&](Scratch& S, double* out) {
            level_of_profile(row.data(), lam.data(), u.data(), K_of(lam), n, a, rho_ref, false, S, out);
        });
    }, nb::arg("row"), nb::arg("lam"), nb::arg("u"), nb::arg("n"), nb::arg("a"), nb::arg("rho_ref"));
    t.def("rna_level_of_profile", [](Vec row, Vec lam, Vec u, double n, double a_r, double rho_ref) {
        return row_of(lam, [&](Scratch& S, double* out) {
            level_of_profile(row.data(), lam.data(), u.data(), K_of(lam), n, a_r, rho_ref, true, S, out);
        });
    }, nb::arg("row"), nb::arg("lam"), nb::arg("u"), nb::arg("n"), nb::arg("a_r"), nb::arg("rho_ref"));
    t.def("row_of_level", [](Vec p, Vec u, Vec lam, double n, double a, double rho_ref) {
        return row_of(lam, [&](Scratch& S, double* out) {
            row_of_level(p.data(), u.data(), K_of(lam), n, a, rho_ref, false, S, out);
        });
    }, nb::arg("profile"), nb::arg("u"), nb::arg("lam"), nb::arg("n"), nb::arg("a"), nb::arg("rho_ref"));
    t.def("rna_row_of_level", [](Vec p, Vec u, Vec lam, double n, double a_r, double rho_ref) {
        return row_of(lam, [&](Scratch& S, double* out) {
            row_of_level(p.data(), u.data(), K_of(lam), n, a_r, rho_ref, true, S, out);
        });
    }, nb::arg("profile"), nb::arg("u"), nb::arg("lam"), nb::arg("n"), nb::arg("a_r"), nb::arg("rho_ref"));
    t.def("flux_level", [](Vec u, double count, double rate, double rho_ref, double v) -> nb::object {
        bool claimed = false;
        nb::object row = row_of(u, [&](Scratch& S, double* out) {
            claimed = flux_level(u.data(), K_of(u), count, rate, rho_ref, v, S, out);
        });
        return claimed ? row : nb::none();
    }, nb::arg("u"), nb::arg("count"), nb::arg("rate"), nb::arg("rho_ref"), nb::arg("v") = 0.0,
       "The certified flux as a lower-sided RNA level, or None for a zero count.");
}

nb::object flank(int64_t x) { return x < 0 ? nb::none() : nb::cast(x); }

// The builders' flag predicates on the boundary flags, the strand evidence, and the constants the gates read.
void bind_predicates(nb::module_& t) {
    t.attr("FLAT_ROW_SPREAD") = FLAT_ROW_SPREAD;
    nb::dict rule_codes;
    rule_codes["none"] = transfer_rows::NONE;
    rule_codes["forward"] = transfer_rows::FORWARD;
    rule_codes["transport"] = transfer_rows::TRANSPORT;
    rule_codes["splice_out"] = transfer_rows::SPLICE_OUT;
    t.attr("RULE_CODES") = rule_codes;
    // the boundary flags the kernel reads, mirrored for the parity gate against calibration.splice_graph
    nb::dict boundary_flags;
    boundary_flags["TSS_POS"] = TSS_POS;
    boundary_flags["TSS_NEG"] = TSS_NEG;
    boundary_flags["TES_POS"] = TES_POS;
    boundary_flags["TES_NEG"] = TES_NEG;
    boundary_flags["DON_POS"] = DON_POS;
    boundary_flags["DON_NEG"] = DON_NEG;
    boundary_flags["ACC_POS"] = ACC_POS;
    boundary_flags["ACC_NEG"] = ACC_NEG;
    t.attr("BOUNDARY_FLAGS") = boundary_flags;
    t.attr("MARGINAL_NODES") = vec_to_ndarray(std::vector<double>(MARGINAL_NODES, MARGINAL_NODES + N_MARGINAL_NODES));
    t.attr("JEFFREYS_REF") = P::JEFFREYS_REF;
    t.def("face_is_licensed", [](int64_t f, bool fp_e, bool fn_e, bool fp_i, bool fn_i) {
        return face_is_licensed(static_cast<int>(f), fp_e, fn_e, fp_i, fn_i);
    }, nb::arg("flags"), nb::arg("fp_e"), nb::arg("fn_e"), nb::arg("fp_i"), nb::arg("fn_i"));
    t.def("boundary_shares_strand", &boundary_shares_strand, nb::arg("fp_b"), nb::arg("fn_b"), nb::arg("fp_i"),
          nb::arg("fn_i"));
    t.def("outside_flank", [](int64_t f, int64_t left, int64_t right) {
        return flank(outside_flank(static_cast<int>(f), left, right));
    }, nb::arg("flags"), nb::arg("left"), nb::arg("right"),
       "The flank outside a terminus boundary's transcript, or None.");
    t.def("junction_exon_side", [](int64_t f, int64_t left, int64_t right) {
        return flank(junction_exon_side(static_cast<int>(f), left, right));
    }, nb::arg("flags"), nb::arg("left"), nb::arg("right"), "The flank on a junction's exon side, or None.");
    t.def("junction_flanks", [](int64_t f, int64_t left, int64_t right) {
        int64_t c, e;
        junction_flanks(static_cast<int>(f), left, right, c, e);
        return nb::make_tuple(flank(c), flank(e));
    }, nb::arg("flags"), nb::arg("left"), nb::arg("right"),
       "(C, E) at an exon|exon junction with no terminus, or (None, None).");
}

}  // namespace

void rigel::bind_testing(nb::module_ t) {
    t.def("psi_solve", &psi_solve, nb::arg("u_pos"), nb::arg("u_neg"), nb::arg("allow_pos"), nb::arg("allow_neg"),
          nb::arg("kappa"), nb::arg("lam"), nb::arg("gdna").none(), nb::arg("row_logprior").none(), nb::arg("cube_slot"),
          nb::arg("cube_pos"), nb::arg("cube_has_pos"), nb::arg("cube_neg"), nb::arg("cube_has_neg"), nb::arg("cube_u"),
          nb::arg("cube_total"), nb::arg("cube_opportunity"), nb::arg("cube_rho"), nb::arg("n_tilt"),
          nb::arg("out").noconvert(), nb::arg("tilt_cache").none() = nb::none(), nb::arg("spread") = 0.0,
          "Solve each slot that admits RNA and holds a fragment as the sweep does, writing its f_g, f_pos, f_neg and the "
          "variance and the error of log f_g. `gdna` is the fitted arm as (log_rho, logP, mass, eff) or None; "
          "`row_logprior` the delivered composition rows or None; `tilt_cache` the TiltCache to read and keep tilt "
          "integrals in, or None; `spread` the standard deviation of a place's split.");
    t.def("psi_cube", &psi_cube, nb::arg("u_pos"), nb::arg("u_neg"), nb::arg("allow_pos"), nb::arg("allow_neg"),
          nb::arg("kappa"), nb::arg("lam"),
          nb::arg("gdna").none(), nb::arg("row_logprior").none(), nb::arg("cube_slot"), nb::arg("cube_pos"),
          nb::arg("cube_has_pos"), nb::arg("cube_neg"), nb::arg("cube_has_neg"), nb::arg("cube_u"),
          nb::arg("cube_total"), nb::arg("cube_opportunity"), nb::arg("cube_rho"), nb::arg("n_tilt"), nb::arg("ambig"),
          nb::arg("out_psi").noconvert(), nb::arg("out_fpos").noconvert(), nb::arg("out_fneg").noconvert(),
          nb::arg("out_tau").noconvert(),
          "ψ over the (m, K, columns) cube for slots of one class, with f_pos, f_neg and the tilt beside it.");
    t.def("psi_tilt_stats", &psi_tilt_stats, nb::arg("u_pos"), nb::arg("u_neg"), nb::arg("allow_pos"),
          nb::arg("allow_neg"), nb::arg("kappa"), nb::arg("lam"), nb::arg("cube_slot"), nb::arg("cube_pos"),
          nb::arg("cube_has_pos"), nb::arg("cube_neg"), nb::arg("cube_has_neg"), nb::arg("cube_u"),
          nb::arg("cube_total"), nb::arg("cube_opportunity"), nb::arg("cube_rho"), nb::arg("n_tilt"),
          nb::arg("max_splits") = P::GK_MAX_SPLITS, nb::arg("details") = false,
          "Return unconverged rows and maximum splits. With details, also return per-row tilt integrals.");
    t.def("dc_upper_bound", &P::dc_upper_bound, nb::arg("left_half"), nb::arg("xa"), nb::arg("xb"), nb::arg("Sa"),
          nb::arg("psa"), nb::arg("pba"), nb::arg("Sb"), nb::arg("psb"), nb::arg("pbb"), nb::arg("ss"), nb::arg("sb"),
          nb::arg("has_strand"), nb::arg("u_pos"), nb::arg("n"), nb::arg("a"),
          "Exact Difference-of-Convex upper bound U_DC(xa, xb) on a knot-free tilt segment.");
    t.def("psi_marginal", &psi_marginal, nb::arg("u_pos"), nb::arg("u_neg"), nb::arg("allow_pos"), nb::arg("allow_neg"),
          nb::arg("kappa"), nb::arg("lam"), nb::arg("gdna").none(), nb::arg("row_logprior").none(), nb::arg("cube_slot"),
          nb::arg("cube_pos"), nb::arg("cube_has_pos"), nb::arg("cube_neg"), nb::arg("cube_has_neg"), nb::arg("cube_u"),
          nb::arg("cube_total"), nb::arg("cube_opportunity"), nb::arg("cube_rho"), nb::arg("n_tilt"),
          nb::arg("out").noconvert(), nb::arg("spread") = 0.0,
          "The θ-marginal the solve integrates, at the nodes `lam`: each node's log mass (-inf where the solve skips it as "
          "dead) and the RNA's mean share on each strand there.");
    t.def("thread_budget", &rigel::thread_budget, nb::arg("n_threads"),
          "The threads a budget stands for; 0 is every core the caller may run on.");
    t.def("read_posterior", &read_posterior, nb::arg("log_density"), nb::arg("lam"), nb::arg("out_fg").noconvert(),
          nb::arg("out_var").noconvert(), nb::arg("out_error").noconvert(),
          "The median of f_g and the variance and the error of its log, of each row's λ posterior given at the nodes "
          "`lam`: the exponential that joins each two of them, integrated.");
    t.def("compose", &compose, nb::arg("f_g"), nb::arg("w_pos"), nb::arg("allow_pos"), nb::arg("allow_neg"),
          nb::arg("out_fpos").noconvert(), nb::arg("out_fneg").noconvert(),
          "The composition as the image of (f_g, w_pos) on the admissible strands.");
    t.def("gdna_arm", &gdna_arm, nb::arg("log_rho"), nb::arg("logP"), nb::arg("lam"), nb::arg("mass"), nb::arg("eff"),
          nb::arg("out").noconvert(),
          "The fitted gDNA arm as (m, K): the landscape's curve at log σ(λ) + log M − log E per slot and cell, numpy's "
          "interpolation with the ends held — the kernel's own construction, written in place.");
    t.def("surroundings", &surroundings, nb::arg("ref_id"), nb::arg("start"), nb::arg("end"), nb::arg("target"),
          nb::arg("fl_pmf"), nb::arg("value"),
          "The other objects' values, each times the chance that a fragment of theirs holds a base drawn from the target "
          "bases the object's own fragments hold.");
    t.def("transfer_prepare", &transfer_prepare, nb::arg("lam"), nb::arg("is_boundary"), nb::arg("is_exon"),
          nb::arg("free_pos"), nb::arg("free_neg"), nb::arg("exon_pos"), nb::arg("exon_neg"), nb::arg("terminal"),
          nb::arg("left"), nb::arg("right"), nb::arg("flags"), nb::arg("cnt"), nb::arg("spliced"), nb::arg("sj_count"),
          nb::arg("sj_count_lo"), nb::arg("sj_count_hi"), nb::arg("route_rate_lo"), nb::arg("route_rate_hi"),
          nb::arg("eff_gdna"), nb::arg("eff_rna"), nb::arg("has_own_composition"), nb::arg("kappa"),
          nb::arg("rho_gdna"), nb::arg("rho_rna"), nb::arg("split_live"),
          "Build one block's own claims, face rules and level lanes into fresh tables, reading the caller's `terminal` "
          "as the intergenic class, and return them as a dict — `own` (rows, mask), `faces` (kind, row, n_u, "
          "n_s, a_b, a_x, rows), `lanes` (gdna where the library has a gDNA coordinate, pos, neg: each its "
          "faces, emptiness, own rows and mask, count, a, other, flux rows and index, evidence), "
          "`lam`, `n_u`.");
    t.def("transfer_pass", &transfer_pass, nb::arg("tables"), nb::arg("received"), nb::arg("seq"), nb::arg("nbr"),
          nb::arg("terminal"),
          "Run one pass in chain order on the tables: for every destination in `seq` with a neighbour `nbr[i] >= 0` that "
          "is not a terminal, apply the face's composition rule and carry each lane's level, writing the received "
          "table's arrays in place.");
    t.def("transfer_solve", &transfer_solve, nb::arg("tables"), nb::arg("from_left"), nb::arg("from_right"),
          nb::arg("free_pos"), nb::arg("free_neg"),
          "The policy's solve for one block: the two received tables into the fused λ rows and the cube delivery at the "
          "AMBIG nodes. Returns (live, rows, cube dict or None).");
    bind_rows(t);
    bind_predicates(t);
}
