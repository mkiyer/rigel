// transfer_kernel.h — the composition transfer policy's three kernels, on plain views of their tables:
//
//   prepare_block   the builders for one block (phase 0): every node's own claim, the recipient's rule per directed
//                   face and the level lanes, written into tables the caller provides;
//   pass_block      one directional pass (phase 1): in chain order each recipient receives what its neighbour
//                   sends (the face's composition rule and each lane's level), written into a received table in place;
//   solve_block     the solve (phase 2, the policy's half): the two received tables into ψ's two channels, the fused
//                   λ rows and the cube delivery at the AMBIG nodes.
//
// Every table is a view of raw pointers with its sizes, so the same kernels run on the block pipeline's arena
// (`solve_kernel.cpp`: one native call per sweep, a thread pool over the blocks) and on numpy arrays passed through
// the gates' bindings (`testing/solve.cpp`); `transfer_store.h` owns the tables' storage. The row constructors are in
// `transfer_rows.h`, shared with ψ's kernel. This is the only implementation of the policy's arithmetic; there is no
// Python twin.
// Gate: tests/calibration/test_transfer_*.py, against independent recomputes.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "constants.h"
#include "transfer_rows.h"

namespace transfer_kernel {

using namespace transfer_rows;

// ═══ The builders (phase 0) ═══════════════════════════════════════════════════════════════════════════

// ---- the boundary flags (calibration/splice_graph.py) ----------------------------------------------

constexpr int TSS_POS = 1 << 0, TSS_NEG = 1 << 1, TES_POS = 1 << 2, TES_NEG = 1 << 3;
constexpr int DON_POS = 1 << 4, DON_NEG = 1 << 5, ACC_POS = 1 << 6, ACC_NEG = 1 << 7;
constexpr int TERMINUS = TSS_POS | TSS_NEG | TES_POS | TES_NEG;
constexpr int SJ_FLAGS = DON_POS | DON_NEG | ACC_POS | ACC_NEG;
// a transcript body that extends genomic-right from its terminus leaves the outside flank on the left
constexpr int BODY_RIGHT = TSS_POS | TES_NEG, BODY_LEFT = TES_POS | TSS_NEG;
// a donor bit marks the intron's low end (the intron lies right), an acceptor bit its high end
constexpr int INTRON_RIGHT = DON_POS | DON_NEG, INTRON_LEFT = ACC_POS | ACC_NEG;
// a strand's four boundary bits and its terminus bits, by strand 0 = +, 1 = −
constexpr int ALL_BITS[2] = {TSS_POS | TES_POS | DON_POS | ACC_POS, TSS_NEG | TES_NEG | DON_NEG | ACC_NEG};
constexpr int TERM_BITS[2] = {TSS_POS | TES_POS, TSS_NEG | TES_NEG};

// The splice-out row's marginal over log rho uses equal-probability nodes of the standard normal,
// Φ⁻¹((t + ½)/9) for t = 0..8: a quadrature resolution like ψ's tilt nodes, not a model constant. The values are
// `scipy.stats.norm.ppf`'s at full double precision, and must stay so: f_g is sensitive to their last digits.
constexpr int N_MARGINAL_NODES = 9;
constexpr double MARGINAL_NODES[N_MARGINAL_NODES] = {
    -1.5932188180230507, -0.9674215661017012, -0.5894557978497783, -0.28221614706250814, 0.0,
    0.28221614706250825, 0.5894557978497783, 0.9674215661017012, 1.59321881802305};

// face_is_licensed: no terminus on the face and both flanks admit the same strand set
inline bool face_is_licensed(int f, bool fp_e, bool fn_e, bool fp_i, bool fn_i) {
    return !(f & TERMINUS) && fp_e == fp_i && fn_e == fn_i;
}
// boundary_shares_strand: the same strand set on both, and that set a single strand
inline bool boundary_shares_strand(bool fp_b, bool fn_b, bool fp_i, bool fn_i) {
    return fp_b == fp_i && fn_b == fn_i && fp_b != fn_b;
}
// outside_flank: (outside, inside) of a terminus boundary, or (-1, -1)
inline void outside_flank(int f, int64_t left, int64_t right, int64_t& o, int64_t& i) {
    o = i = -1;
    if (!(f & TERMINUS)) return;
    const bool to_right = f & BODY_RIGHT, to_left = f & BODY_LEFT;
    if (to_right && !to_left) { o = left; i = right; }
    else if (to_left && !to_right) { o = right; i = left; }
}
// junction_exon_side: the flank on a junction's exon side, or -1
inline int64_t junction_exon_side(int f, int64_t left, int64_t right) {
    const bool don = f & (DON_POS | DON_NEG), acc = f & (ACC_POS | ACC_NEG);
    if (don && !acc) return left;
    if (acc && !don) return right;
    return -1;
}
// junction_flanks: (C, E) at an exon|exon junction with no terminus, or (-1, -1)
inline void junction_flanks(int f, int64_t left, int64_t right, int64_t& c, int64_t& e) {
    c = e = -1;
    if ((f & TERMINUS) || !(f & SJ_FLAGS)) return;
    const bool to_right = f & INTRON_RIGHT, to_left = f & INTRON_LEFT;
    if (to_right && !to_left) { c = right; e = left; }
    else if (to_left && !to_right) { c = left; e = right; }
}
// read_column: the genome-strand column strand `col`'s RNA reads on — its own when the library reads sense
// (kappa >= 1/2), the other under an antisense protocol
inline int read_column(int col, double kappa) { return kappa >= 0.5 ? col : 1 - col; }

// One slot's reference-free strand composition evidence at the message-free fg_loc, `disc` the protocol's
// discriminability (0: the channel is dead):
//   I_strand = N·disc·[f_g(1−f_g)]² / (4 p(1−p)),   p = κ + f_g(½ − κ)
// Only single-strand nodes with precision above OWN_EVIDENCE_EPS send a strand claim.
inline double strand_evidence(double u_pos, double u_neg, double fg_loc, double kappa, double disc) {
    using rigel::OWN_EVIDENCE_EPS;
    const double n_str = u_pos + u_neg;
    const double fgl = std::clamp(fg_loc, OWN_EVIDENCE_EPS, 1.0 - OWN_EVIDENCE_EPS);
    const double pmix = std::clamp(kappa + fgl * (0.5 - kappa), OWN_EVIDENCE_EPS, 1.0 - OWN_EVIDENCE_EPS);
    const double sq = fgl * (1.0 - fgl);
    return n_str * disc * (sq * sq) / (4.0 * pmix * (1.0 - pmix));
}

// ---- the chain as the builders read it ------------------------------------------------------------

struct Chain {
    int n, K;
    const double* lam;
    const bool *is_bnd, *is_exon, *fp, *fn, *exon_pos, *exon_neg, *has_own;
    const int64_t *left, *right;  // block-local, -1 off the block
    const uint16_t* flags;
    const double *n_u, *n_s, *a_g, *a_r, *cnt;
    const double *route_lo, *route_hi, *sj_lo, *sj_hi;  // (n, 2) by transcript strand
    const double* flux;                                 // the sj count over both strands
    const bool* terminal;  // the caller's terminals (`ChainView.terminal`): the regions that admit no RNA strand
    double kappa;
    // each slot's abundance row against the intergenic background (the intron abundance model), or nullptr: an
    // intron with a row claims it
    const double* const* intron_row = nullptr;

    // the two structural classes of a non-exon region: an intron admits a strand; an intergenic region admits none
    // and is a terminal. Terminals come from the caller and are never re-derived here, so the sweep's cut, the
    // library's gDNA coordinate and these builders read one predicate.
    bool intron(int i) const { return !is_bnd[i] && !is_exon[i] && (fp[i] || fn[i]); }
    bool intergenic(int i) const { return terminal[i]; }
    int64_t other_flank(int64_t b, int64_t e) const { return right[b] == e ? left[b] : right[b]; }
    // (exon, intron) across boundary b, or (-1, -1)
    void intron_exon_pair(int64_t b, int64_t& e, int64_t& i) const {
        e = i = -1;
        const int64_t lo = left[b], hi = right[b];
        if (lo < 0 || hi < 0) return;
        if (is_exon[lo] && intron(hi)) { e = lo; i = hi; }
        else if (is_exon[hi] && intron(lo)) { e = hi; i = lo; }
    }
    // Conditional on the observed total, two independent Poisson strand columns
    // have a binomial split. Its likelihood depends on observations, not a belief.
    void strand_profile(int64_t x, double* out) const {
        const double u = cnt[2 * x], v = cnt[2 * x + 1];
        const double q = fp[x] ? kappa : 1.0 - kappa;
        for (int j = 0; j < K; ++j) {
            const double f = sigmoid(lam[j]);
            const double p = 0.5 * f + (1.0 - f) * q;
            out[j] = (u > 0.0 ? u * std::log(p) : 0.0) + (v > 0.0 ? v * std::log1p(-p) : 0.0);
        }
        norm_inplace(out, K);
    }
    // a node's own strand mode and its log-odds variance; false at a vertex mode
    bool strand_mode(int64_t y, double& f, double& v) const {
        const double c0 = cnt[2 * y], nn = c0 + cnt[2 * y + 1];
        const double p = c0 / nn;
        const double ks = fp[y] ? kappa : 1.0 - kappa;
        f = (p - ks) / (0.5 - ks);
        if (!(0.0 < f && f < 1.0)) return false;
        const double v_log = p * (1.0 - p) / nn / ((p - ks) * (p - ks));
        v = v_log / ((1.0 - f) * (1.0 - f));
        return true;
    }
};

// ---- the tables the builders write ----------------------------------------------------------------

struct RowsOut {  // optional rows over the nodes: a matrix (n, K), unfilled, and a presence mask (n,)
    double* rows; bool* mask; int K;
    void set(int64_t i, const double* row) { std::copy(row, row + K, rows + i * K); mask[i] = true; }
    void set_zero(int64_t i) { std::fill(rows + i * K, rows + (i + 1) * K, 0.0); mask[i] = true; }
    const double* get(int64_t i) const { return mask[i] ? rows + i * K : nullptr; }
};

struct RowStore {  // a store of (K,) rows written in order — the face maps, the flux levels — read by index
    std::vector<double>* buf; int K; int n_rows = 0;
    int keep(const double* r) {
        if (r == nullptr) return -1;
        const size_t need = static_cast<size_t>(n_rows + 1) * K;
        if (buf->size() < need) buf->resize(std::max(need, buf->size() * 2));
        std::copy(r, r + K, buf->data() + static_cast<size_t>(n_rows) * K);
        return n_rows++;
    }
};

struct FacesOut {  // the composition rules as typed tables over (destination, side)
    const Chain* c;
    int8_t* kind; int32_t* row; int32_t* row2;
    double *n_u, *n_s, *a_b, *a_x, *width, *var, *a_r_b, *a_r_x, *splice_rate;
    RowStore store;

    void set(int64_t s, int64_t i, int k, const double* r = nullptr, const double* r2 = nullptr, double nu = 0.0,
             double ns = 0.0, double ab = 0.0, double ax = 0.0, double w = 0.0, double v = 0.0,
             double arb = 0.0, double arx = 0.0, double sr = 0.0) {
        const int side = s < i ? 0 : 1;
        const int64_t nbr = side == 0 ? c->left[i] : c->right[i];
        if (nbr != s)
            throw std::runtime_error("transfer_prepare: no face into " + std::to_string(i) + " from " +
                                     std::to_string(s));
        const size_t at = static_cast<size_t>(i) * 2 + side;
        if (kind[at] != NONE)
            throw std::runtime_error("transfer_prepare: the face into " + std::to_string(i) + " from " +
                                     std::to_string(s) + " already carries a rule");
        kind[at] = static_cast<int8_t>(k);
        row[at] = store.keep(r);
        row2[at] = store.keep(r2);
        n_u[at] = nu; n_s[at] = ns; a_b[at] = ab; a_x[at] = ax; width[at] = w; var[at] = v;
        a_r_b[at] = arb; a_r_x[at] = arx; splice_rate[at] = sr;
    }

    void shared_density(int64_t s, int64_t i, Scratch& S, double w = 0.0) {
        // The same density mixture has different count odds on different component opportunities, so the
        // source profile is pulled back at lambda_src(lambda_dst); equal ratios leave it unchanged.
        if (!(c->a_g[s] > 0.0 && c->a_r[s] > 0.0 && c->a_g[i] > 0.0 && c->a_r[i] > 0.0)) return;
        const double shift = std::log(c->a_g[s] / c->a_r[s]) - std::log(c->a_g[i] / c->a_r[i]);
        if (shift == 0.0) { set(s, i, FORWARD, nullptr, nullptr, 0.0, 0.0, 0.0, 0.0, w); return; }
        for (int j = 0; j < c->K; ++j) S.a[j] = c->lam[j] + shift;
        set(s, i, FORWARD, S.a.data(), nullptr, 0.0, 0.0, 0.0, 0.0, w);
    }
};

struct LaneOut {  // a level lane's tables: faces, two-sided faces, own levels, junction flux levels, witnesses
    bool* face; bool* two_sided; RowsOut own_level;
    RowStore flux; int32_t* flux_index;      // the flux level per (exon, side): a row of the store, or -1
    double* witness; bool* witness_mask;     // (n, 2), (n,)
};

// ---- the builders, one per message ------------------------------------------------------------------

// The pointwise minimum of bounds on one density, max-normalised: bounds intersect, they do not multiply. The first
// part is copied, the rest folded.
struct Intersection {
    double* acc; int K; int n = 0;
    void add(const double* p) {
        if (n++ == 0) std::copy(p, p + K, acc); else fold_min(p, K, acc);
    }
    bool any() const { return n > 0; }
    void finish() { norm_inplace(acc, K); }
};

// A node's own claim: its strand profile where it has a strand claim, and an intron's abundance row; where an intron
// has both they are two independent witnesses of one composition and add.
inline void claims(const Chain& c, RowsOut& own, Scratch& S) {
    for (int x = 0; x < c.n; ++x) {
        const bool single = c.fp[x] != c.fn[x];
        const double* r = (c.intron_row != nullptr && c.intron(x)) ? c.intron_row[x] : nullptr;
        const bool abundance = r != nullptr && !is_flat(r, c.K);
        const bool strand = single && c.has_own[x];
        if (!(strand || abundance)) continue;
        if (strand) {
            c.strand_profile(x, S.a.data());
            if (abundance) {
                for (int j = 0; j < c.K; ++j) S.a[j] += r[j];
                norm_inplace(S.a.data(), c.K);
            }
        } else {
            std::copy(r, r + c.K, S.a.begin());
        }
        own.set(x, S.a.data());
    }
}

inline void splice_faces(const Chain& c, FacesOut& F, Scratch& S) {
    for (int64_t b = 0; b < c.n; ++b) {
        if (!c.is_bnd[b]) continue;
        int64_t e, i;
        c.intron_exon_pair(b, e, i);
        if (e < 0) continue;
        // Density-step variance between intron i and boundary b: zero when densities agree within
        // Poisson counting noise; blurs cross-capture steps when capture lifts b above uncaptured i.
        // Exception for i -> b only: when intron i has no own strand claim and its background-law
        // intron_row places its mode at f_g = 1 (zero nascent RNA in i) while d_b >= d_i, capture
        // cancels identically in f_g(b) = rho_g / (rho_g + rho_nasc) = 1 so i -> b stays unblurred.
        double v_ib = 0.0;
        double v_ib_fwd = 0.0;
        if (c.n_u[i] > 0.0 && c.n_u[b] > 0.0 && c.a_g[i] > 0.0 && c.a_g[b] > 0.0) {
            const double lr = (std::log(c.n_u[b]) - std::log(c.a_g[b]))
                            - (std::log(c.n_u[i]) - std::log(c.a_g[i]));
            v_ib = std::max(0.0, lr * lr - (1.0 / c.n_u[b] + 1.0 / c.n_u[i]));
            const double* ir = c.intron_row != nullptr ? c.intron_row[i] : nullptr;
            // Pure-gDNA intron: no own strand claim, informative intron_row, and f_g = 1 within 2 nats of peak
            // (allows normal k_i > mu_bg Poisson fluctuation without triggering cross-capture blur on pure-gDNA introns).
            const bool pure_gdna_intron =
                !c.has_own[i] && ir != nullptr && !is_flat(ir, c.K) && ir[c.K - 1] >= -2.0;
            v_ib_fwd = pure_gdna_intron ? 0.0 : v_ib;
        }
        F.shared_density(i, b, S, v_ib_fwd);
        if (boundary_shares_strand(c.fp[b], c.fn[b], c.fp[i], c.fn[i])) F.shared_density(b, i, S);
        const int hi = c.left[e] == b ? 1 : 0;
        if (!face_is_licensed(c.flags[b], c.fp[e], c.fn[e], c.fp[i], c.fn[i])) continue;
        if (!(c.n_u[b] > 0 && c.a_g[b] > 0 && c.a_r[b] > 0 && c.a_g[e] > 0 && c.a_r[e] > 0)) continue;
        const double* rr = hi ? c.route_hi : c.route_lo;
        const double* sc = hi ? c.sj_hi : c.sj_lo;
        const double rate = rr[2 * b] + rr[2 * b + 1], s = sc[2 * b] + sc[2 * b + 1];
        face_map_lambda(c.lam, c.K, c.n_u[b], c.a_g[b], c.a_r[b], c.a_g[e], c.a_r[e], rate, S.a.data());
        F.set(b, e, TRANSPORT, S.a.data(), nullptr, c.n_u[b], s);
        F.set(e, b, SPLICE_OUT, nullptr, nullptr, c.n_u[b], s, c.a_g[b], c.a_g[e], 0.0, 0.0,
              c.a_r[b], c.a_r[e], rate);
    }
}

inline void edge_level(const Chain& c, RowsOut& own, FacesOut& F, Scratch& S) {
    for (int64_t e = 0; e < c.n; ++e) {
        if (!c.is_exon[e]) continue;
        for (const int64_t b : {c.left[e], c.right[e]}) {
            if (b < 0 || !c.is_bnd[b]) continue;
            const int64_t o = c.other_flank(b, e);
            if (!(o >= 0 && c.intergenic(o) && c.a_g[b] > 0 && c.a_g[e] > 0 && c.n_u[e] > 0)) continue;
            own.set_zero(b);  // the level claim (the rule reads the count, not the row)
            edge_level_row(c.lam, c.K, c.n_u[b], c.n_u[e], c.a_g[b], c.a_g[e], S.a.data());
            F.set(b, e, EDGE, S.a.data());
        }
    }
}

inline void terminus_rules(const Chain& c, FacesOut& F, Scratch& S) {
    for (int64_t b = 0; b < c.n; ++b) {
        if (!(c.is_bnd[b] && c.left[b] >= 0 && c.right[b] >= 0)) continue;
        const int64_t lo = c.left[b], hi = c.right[b];
        int64_t o, i;
        outside_flank(c.flags[b], lo, hi, o, i);
        if (o < 0) continue;
        const int64_t ex_side = (c.flags[b] & SJ_FLAGS) ? junction_exon_side(c.flags[b], lo, hi) : -1;
        const double flux_b = ex_side >= 0 ? c.flux[b] : 0.0;
        if (c.is_exon[lo] && c.is_exon[hi] && boundary_shares_strand(c.fp[b], c.fn[b], c.fp[o], c.fn[o]) &&
            c.n_u[b] > 0 && c.a_g[b] > 0 && c.a_g[o] > 0 && c.a_r[b] > 0 && c.a_r[o] > 0) {
            const double s_out = c.n_s[b] + (ex_side == o ? flux_b : 0.0);
            const double* rr = o == lo ? c.route_lo : c.route_hi;
            const double rate = c.n_s[b] / c.a_r[b] + (ex_side == o ? rr[2 * b] + rr[2 * b + 1] : 0.0);
            face_map_lambda(c.lam, c.K, c.n_u[b], c.a_g[b], c.a_r[b], c.a_g[o], c.a_r[o], rate,
                            S.a.data());
            F.set(o, b, SPLICE_OUT, nullptr, nullptr, c.n_u[b], s_out, c.a_g[b], c.a_g[o], 0.0, 0.0,
                  c.a_r[b], c.a_r[o], rate);
            F.set(b, o, TRANSPORT, S.a.data(), nullptr, c.n_u[b], s_out);
        }
        // the level rule: the boundary's gDNA level into the inside region
        if (!(c.is_exon[i] && (c.is_exon[o] || c.intron(o)))) continue;
        if (!(c.n_u[b] > 0 && c.n_u[i] > 0 && c.a_g[b] > 0 && c.a_g[i] > 0)) continue;
        if (!boundary_shares_strand(c.fp[b], c.fn[b], c.fp[i], c.fn[i])) continue;
        const double density_b = c.n_u[b] / c.a_g[b];
        const double total_b = c.n_u[b] + c.n_s[b];
        const double total_i = total_b + (ex_side == i ? flux_b : 0.0);
        const double log_dens_i = std::log(c.n_u[i]) - std::log(c.a_g[i]);
        const double lr = log_dens_i - (std::log(total_i) - std::log(c.a_g[b]));
        double v_pair = std::max(0.0, lr * lr - (1.0 / c.n_u[i] + 1.0 / total_i));
        const double log_r_mode = log_dens_i - (std::log(total_b) - std::log(c.a_g[b]));
        if (c.has_own[b] && c.has_own[i]) {
            double f_b, v_b, f_i, v_i;
            if (c.strand_mode(b, f_b, v_b) && c.strand_mode(i, f_i, v_i)) {
                const double f_pred = std::clamp(f_b * std::exp(-log_r_mode), FRACTION_EDGE, 1.0 - FRACTION_EDGE);
                const double d = std::log(f_i / (1.0 - f_i)) - std::log(f_pred / (1.0 - f_pred));
                v_pair += std::max(0.0, d * d - (v_b + v_i + 1.0 / c.n_u[i] + 1.0 / total_b));
            }
        }
        const double v_level = (count_logvar(c.n_u[b]) + count_logvar(c.n_u[i])) + v_pair;
        level_map_lambda(c.lam, c.K, density_b, c.a_g[i], c.n_u[i], S.a.data());
        level_bound_row(c.lam, c.K, density_b, c.a_g[i], c.n_u[i], v_level, S.b.data());
        F.set(b, i, LEVEL, S.a.data(), S.b.data(), 0.0, 0.0, 0.0, 0.0, 0.0, v_level);
    }
}

inline void alternative_splice_site(const Chain& c, FacesOut& F, Scratch& S) {
    for (int64_t b = 0; b < c.n; ++b) {
        if (!(c.is_bnd[b] && c.left[b] >= 0 && c.right[b] >= 0)) continue;
        const int64_t lo = c.left[b], hi = c.right[b];
        if (!(c.is_exon[lo] && c.is_exon[hi])) continue;
        int64_t c_side, e_side;
        junction_flanks(c.flags[b], lo, hi, c_side, e_side);
        if (c_side < 0 || !(c.n_u[b] > 0 && c.a_g[b] > 0 && c.a_r[b] > 0)) continue;
        const int64_t flank[2] = {e_side, c_side};
        const double leaving[2] = {c.n_s[b] + c.flux[b], c.n_s[b]};
        const double* rr = e_side == lo ? c.route_lo : c.route_hi;
        const double leaving_rate[2] = {c.n_s[b] / c.a_r[b] + rr[2 * b] + rr[2 * b + 1],
                                         c.n_s[b] / c.a_r[b]};
        for (int t = 0; t < 2; ++t) {
            const int64_t x = flank[t];
            const double s_out = leaving[t];
            const double rate = leaving_rate[t];
            if (!(boundary_shares_strand(c.fp[b], c.fn[b], c.fp[x], c.fn[x]) && c.a_g[x] > 0 && c.a_r[x] > 0)) continue;
            double width = 0.0;
            if (c.has_own[b] && c.has_own[x]) {
                double f_b, v_b, f_x, v_x;
                if (c.strand_mode(b, f_b, v_b) && c.strand_mode(x, f_x, v_x)) {
                    const double predicted = std::log(c.n_u[b] * f_b / c.a_g[b] * c.a_g[x])
                        - std::log((c.n_u[b] * (1.0 - f_b) / c.a_r[b] + rate) * c.a_r[x]);
                    const double lo_x = std::log(f_x / (1.0 - f_x));
                    const double v_ratio = s_out > 0 ? s_out / (c.n_u[b] * (c.n_u[b] + s_out)) : 0.0;
                    const double d = predicted - lo_x;
                    width = std::max(0.0, d * d - (v_b + v_x + v_ratio));
                }
            }
            face_map_lambda(c.lam, c.K, c.n_u[b], c.a_g[b], c.a_r[b], c.a_g[x], c.a_r[x], rate,
                            S.a.data());
            F.set(x, b, SPLICE_OUT, nullptr, nullptr, c.n_u[b], s_out, c.a_g[b], c.a_g[x], width, 0.0,
                  c.a_r[b], c.a_r[x], rate);
            F.set(b, x, TRANSPORT, S.a.data(), nullptr, c.n_u[b], s_out, 0.0, 0.0, width);
        }
    }
}

// the gDNA lane: the lane's faces and every full node's own level
inline void gdna_lane(const Chain& c, const RowsOut& own, const FacesOut& F, double rho_ref, LaneOut& L, Scratch& S) {
    const double* u = c.lam;
    for (int64_t x = 0; x < c.n; ++x) {
        const bool empty = empty_node(c.n_u[x], c.a_g[x]);
        if (empty || c.intergenic(x)) continue;
        bool gene_edge = false;
        if (c.is_bnd[x]) {
            const int64_t lo = c.left[x], hi = c.right[x];
            gene_edge = (lo >= 0 && c.intergenic(lo)) || (hi >= 0 && c.intergenic(hi));
        }
        if (gene_edge) {
            poisson_level(u, c.K, c.n_u[x], c.a_g[x], rho_ref, S.a.data());
            L.own_level.set(x, S.a.data());
        } else if (const double* o = own.get(x); o != nullptr && !is_flat(o, c.K)) {
            level_of_profile(o, c.lam, u, c.K, c.n_u[x], c.a_g[x], rho_ref, false, S, S.c.data());
            L.own_level.set(x, S.c.data());
        }
    }
    for (int64_t i = 0; i < c.n; ++i) {
        for (int side = 0; side < 2; ++side) {
            const int64_t s = side == 0 ? c.left[i] : c.right[i];
            L.face[i * 2 + side] = s >= 0 && !c.intergenic(i) && !c.intergenic(s) &&
                                   F.kind[static_cast<size_t>(i) * 2 + side] == NONE;
        }
    }
}

// One strand's RNA lane faces, from the flag bits: a face crosses a boundary carrying none of the strand's bits, or
// enters the strand's own intron through a boundary with no terminus of it; it is two-sided where the region beyond is
// that intron.
inline void rna_faces(const Chain& c, int strand, LaneOut& L) {
    const bool* free = strand == 0 ? c.fp : c.fn;
    const bool* exon_s = strand == 0 ? c.exon_pos : c.exon_neg;
    const int all_bits = ALL_BITS[strand], term_bits = TERM_BITS[strand];
    auto intron_s = [&](int64_t r) { return !c.is_bnd[r] && free[r] && !exon_s[r]; };
    for (int64_t i = 0; i < c.n; ++i) {
        for (int side = 0; side < 2; ++side) {
            const int64_t nbr = side == 0 ? c.left[i] : c.right[i];
            bool face = false, two = false;
            if (nbr >= 0 && !c.intergenic(i) && free[nbr] && free[i]) {
                const int64_t b = c.is_bnd[nbr] ? nbr : i, reg = c.is_bnd[nbr] ? i : nbr;
                const int f = c.flags[b];
                const bool crossing = (f & all_bits) == 0;
                const bool into_own_intron = !crossing && (f & term_bits) == 0 && intron_s(reg);
                face = crossing || into_own_intron;
                two = (crossing && intron_s(reg)) || into_own_intron;
            }
            L.face[i * 2 + side] = face;
            L.two_sided[i * 2 + side] = two;
        }
    }
}

// One strand's RNA sources: at every node the strand admits, its own level (a single-strand profile read as an RNA
// level) intersected with the certified flux level of each junction at its exon edges; an empty node's flux is its
// witness.
inline void rna_sources(const Chain& c, const RowsOut& own, int strand, double rho_ref, LaneOut& L, Scratch& S) {
    const bool* free = strand == 0 ? c.fp : c.fn;
    const int col = strand;
    const int col_read = read_column(col, c.kappa);
    const double kappa_read = std::max(c.kappa, 1.0 - c.kappa);
    for (int64_t x = 0; x < c.n; ++x) {
        if (!free[x]) continue;
        const bool empty = empty_node(c.n_u[x], c.a_r[x]);
        const bool single = !(c.fp[x] && c.fn[x]);
        Intersection inter{S.d.data(), c.K};
        if (const double* o = own.get(x); !empty && single && o != nullptr && !is_flat(o, c.K)) {
            level_of_profile(o, c.lam, c.lam, c.K, c.n_u[x], c.a_r[x], rho_ref, true, S, S.c.data());
            inter.add(S.c.data());
        }
        double c_sum = 0.0, a_sum = 0.0;
        if (c.is_exon[x]) {
            for (const int64_t b : {c.left[x], c.right[x]}) {
                if (b < 0 || !c.is_bnd[b]) continue;
                const int hi = c.left[x] == b ? 1 : 0;
                const double c_j = (hi ? c.sj_hi : c.sj_lo)[2 * b + col];
                const double r_j = (hi ? c.route_hi : c.route_lo)[2 * b + col];
                if (!(c_j > 0.0 && r_j > 0.0)) continue;
                const double v = step_price(c_j, c_j / r_j, c.cnt[2 * x + col_read], kappa_read * c.a_r[x]);
                // an exon with reads but no RNA opportunity prices the step infinitely wide: no claim, the
                // limit of a vanishing opportunity
                if (!std::isfinite(v)) continue;
                double* fl = S.e.data();
                flux_level(c.lam, c.K, c_j, r_j, rho_ref, v, S, fl);
                inter.add(fl);
                const int side = b < x ? 0 : 1;
                L.flux_index[x * 2 + side] = L.flux.keep(fl);
                c_sum += c_j;
                a_sum += c_j / r_j;
            }
        }
        if (!inter.any()) continue;
        inter.finish();
        L.own_level.set(x, inter.acc);
        if (empty) {
            L.witness[2 * x] = c_sum;
            L.witness[2 * x + 1] = a_sum;
            L.witness_mask[x] = true;
        }
    }
}

// One strand's RNA lane: its faces, and where the library has an RNA coordinate its sources and flux levels.
inline void rna_lane(const Chain& c, const RowsOut& own, int strand, double rho_ref, LaneOut& L, Scratch& S) {
    rna_faces(c, strand, L);
    if (rho_ref > 0.0) rna_sources(c, own, strand, rho_ref, L, S);
}

// The builders in one call: every node's own claim, the face rules and the lanes. The gDNA lane is built only where
// the library has a gDNA coordinate (`gdna` is nullptr otherwise); a gDNA-free library still has its RNA lanes.
inline void prepare_block(const Chain& c, RowsOut& own, FacesOut& F, LaneOut* gdna, LaneOut& pos, LaneOut& neg,
                          double rho_gdna, double rho_rna, Scratch& S) {
    claims(c, own, S);
    splice_faces(c, F, S);
    edge_level(c, own, F, S);
    terminus_rules(c, F, S);
    alternative_splice_site(c, F, S);
    if (gdna != nullptr) gdna_lane(c, own, F, rho_gdna, *gdna, S);
    rna_lane(c, own, 0, rho_rna, pos, S);
    rna_lane(c, own, 1, rho_rna, neg, S);
}


// ═══ The pass (phase 1) ═══════════════════════════════════════════════════════════════════════════════

// ---- the tables as the pass reads them ------------------------------------------------------------

struct FacesView {
    const int8_t* kind; const int32_t* row; const int32_t* row2;
    const double *n_u, *n_s, *a_b, *a_x, *width, *var, *a_r_b, *a_r_x, *splice_rate;
    const double* rows; int K;
    const double* map(int r) const { return rows + static_cast<size_t>(r) * K; }
};

struct LevelsView {  // one lane's received table, written in place
    bool* present; double* profile; double* count; double* opportunity; bool* has_witness; double* rna_count;
    double* rna_count_var; int K;
    double* row(int i) { return profile + static_cast<size_t>(i) * K; }
    const double* row(int i) const { return profile + static_cast<size_t>(i) * K; }
};

struct ReceivedView {  // what every node holds from one side: the backbone's neighbour bit, the composition, three lanes
    bool* has_neighbour; bool* has_composition; double* composition; LevelsView lanes[3]; int K;
    bool* has_true_composition = nullptr;  // excludes one-sided EDGE/LEVEL bounds (landscape training gate)
    double* comp(int i) { return composition + static_cast<size_t>(i) * K; }
    const double* comp(int i) const { return composition + static_cast<size_t>(i) * K; }
};

struct LaneView {  // a level lane as the pass reads it
    int field;  // 0 gdna, 1 rna_pos, 2 rna_neg — which received lane it writes
    const bool* face; const bool* two_sided; const bool* empty;
    const double* own_level; const bool* own_mask;
    const double* count; const double* a;
    const double* other;                   // the other column, or nullptr
    const double* witness; const bool* witness_mask;  // (n, 2): count, opportunity
    const int32_t* flux_index = nullptr;
    const double* const* intron_row = nullptr;
};

inline bool at2(const bool* m, int i, int side) { return m[static_cast<size_t>(i) * 2 + side]; }

inline void levels_write(LevelsView& L, int i, const double* profile, double count, double opportunity, bool witness,
                         double rna_count, double rna_var) {
    L.present[i] = true;
    double* dest = L.row(i);
    if (dest != profile) std::copy(profile, profile + L.K, dest);
    L.count[i] = count;
    L.opportunity[i] = opportunity;
    L.has_witness[i] = witness;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    L.rna_count[i] = witness ? rna_count : nan;
    L.rna_count_var[i] = witness ? rna_var : nan;
}

// Row x of a lane's received table, read at node `at`'s own count and opportunity; with the other strand column, where
// the protocol permits, the split witness (the columns' difference, and their sum as its variance).
inline void levels_write_at(const LaneView& ln, LevelsView& L, int x, const double* profile, int at) {
    const double count = ln.count[at];
    if (ln.other == nullptr) {
        levels_write(L, x, profile, count, ln.a[at], false, 0.0, 0.0);
        return;
    }
    const double c_o = ln.other[at];
    levels_write(L, x, profile, count, ln.a[at], true, count - c_o, count + c_o);
}

inline void levels_forward(LevelsView& L, int s, int i) {
    L.present[i] = L.present[s];
    std::copy(L.row(s), L.row(s) + L.K, L.row(i));
    L.count[i] = L.count[s];
    L.opportunity[i] = L.opportunity[s];
    L.has_witness[i] = L.has_witness[s];
    L.rna_count[i] = L.rna_count[s];
    L.rna_count_var[i] = L.rna_count_var[s];
}

// Exact Beta(1, 1) vs p = 1/2 Binomial Bayes factor: true iff c_hi carries positive evidence
// over c_lo against balanced 50/50 gDNA (log BF_10 > 0).
inline bool strand_bf_favors(double c_hi, double c_lo) {
    if (!(c_hi > c_lo) || !(c_lo >= 0.0)) return false;
    const double tot = c_hi + c_lo;
    if (!(tot > 0.0)) return false;
    constexpr double LOG2 = 0.69314718055994530942;
    return log_gamma(c_hi + 1.0) + log_gamma(c_lo + 1.0) - log_gamma(tot + 2.0) + tot * LOG2 > 0.0;
}

// Uniform(0, 1) on f_g vs point-null f_g = 1 Bayes factor for an intron abundance row, as a
// step-function quadrature on the lambda lattice: true iff the row carries positive evidence for RNA (log BF_10 > 0).
inline bool intron_bf_favors(const double* r, const double* lam, int K) {
    if (r == nullptr || K < 2 || !(r[K - 1] < -FLAT_ROW_SPREAD)) return false;
    double num = 0.0, den = 0.0;
    for (int k = 0; k < K; ++k) {
        const double f_lo = (k == 0) ? 0.0 : 0.5 * (sigmoid(lam[k - 1]) + sigmoid(lam[k]));
        const double f_hi = (k == K - 1) ? 1.0 : 0.5 * (sigmoid(lam[k]) + sigmoid(lam[k + 1]));
        const double w = f_hi - f_lo;
        den += w;
        num += w * std::exp(r[k]);
    }
    return num > den * std::exp(r[K - 1]);
}

// True when a one-sided floor (lower_row[0] <= 0) is no stronger than an uncertified
// count-borne strand dip (plus any uncertified intron abundance ripple extra_drop >= 0),
// preserving stronger floors from certified junction flux or upstream certified RNA.
inline bool is_uncertified_count_floor(const double* lower_row, double cs, double co, double extra_drop = 0.0) {
    if (strand_bf_favors(cs, co)) return false;
    const double tot = cs + co;
    double max_strand_drop = 0.0;
    if (cs > co && tot > 0.0) {
        max_strand_drop = cs * std::log(2.0 * cs / tot) +
                          (co > 0.0 ? co * std::log(2.0 * co / tot) : 0.0);
    }
    return -lower_row[0] <= max_strand_drop + extra_drop + FLAT_ROW_SPREAD;
}

// Pass-local lower-floor provenance packed at 2 bits per lane in Scratch::floor_prov:
//   PROV_UNKNOWN   (0): pre-filled table not emitted in this pass (single-hop fallback)
//   PROV_WEAK_ONLY (1): every contributing non-flat lower floor is uncertified
//   PROV_CERTIFIED (2): at least one contributing non-flat lower floor is certified
constexpr std::uint8_t PROV_UNKNOWN = 0;
constexpr std::uint8_t PROV_WEAK_ONLY = 1;
constexpr std::uint8_t PROV_CERTIFIED = 2;

inline std::uint8_t prov_get(std::uint8_t packed, int field) {
    return static_cast<std::uint8_t>((packed >> (2 * field)) & 0x3u);
}

inline void prov_set(std::uint8_t& packed, int field, std::uint8_t state) {
    const int shift = 2 * field;
    packed = static_cast<std::uint8_t>((packed & ~(0x3u << shift)) | ((state & 0x3u) << shift));
}

// what s sends toward x on a lane, written into row x; whether anything was sent
inline bool lane_emit(const LaneView& ln, LevelsView& L, int K, const double* lam, int s, int x, int side, Scratch& S) {
    const double* own = ln.own_mask[s] ? ln.own_level + static_cast<size_t>(s) * K : nullptr;
    const bool far = L.present[s];
    // Pricing uses the immediate sender's counts, which cannot determine whether an
    // accumulated lower floor originated from a certified source or uncertified count noise.
    // Track 3-state provenance so certified floors are never erased by a noisy middle slot
    // and weak-only count chains cannot gain certification by changing their price witness.
    const double* ir = ln.intron_row ? ln.intron_row[s] : nullptr;
    const bool has_flux = ln.flux_index &&
        (ln.flux_index[static_cast<size_t>(s) * 2] >= 0 || ln.flux_index[static_cast<size_t>(s) * 2 + 1] >= 0);
    const bool certified_intron = intron_bf_favors(ir, lam, K);
    const double uncertified_intron_drop = (ir != nullptr && !certified_intron && ir[K - 1] < 0.0) ? -ir[K - 1] : 0.0;
    const bool own_has_lower = own != nullptr && -own[0] > FLAT_ROW_SPREAD;
    const bool own_certified = own_has_lower &&
        (has_flux || certified_intron || ln.empty[s] || ln.other == nullptr ||
         !is_uncertified_count_floor(own, ln.count[s], ln.other[s], uncertified_intron_drop));
    const bool own_weak_count = own != nullptr && ln.other != nullptr && !own_certified;
    if (ln.empty[s] && own == nullptr) {
        if (far) {
            levels_forward(L, s, x);
            if (ln.other != nullptr) {
                const std::uint8_t far_prov = (-L.row(s)[0] > FLAT_ROW_SPREAD)
                    ? prov_get(S.floor_prov[s], ln.field)
                    : PROV_WEAK_ONLY;
                prov_set(S.floor_prov[x], ln.field, far_prov);
            }
        }
        return far;
    }
    const double* own_used = own;
    if (own != nullptr && !at2(ln.two_sided, x, side)) {
        lower_side(own, K, S.a.data());
        own_used = S.a.data();
        if (own_weak_count) own_used = nullptr;
    }
    Intersection sent{S.b.data(), K};
    if (own_used != nullptr) sent.add(own_used);
    if (far) sent.add(L.row(s));
    if (!sent.any()) return false;
    sent.finish();
    if (ln.other != nullptr) {
        const std::uint8_t far_prov = (far && -L.row(s)[0] > FLAT_ROW_SPREAD)
            ? prov_get(S.floor_prov[s], ln.field)
            : PROV_WEAK_ONLY;
        const bool used_certified = (own_used != nullptr) && own_certified;
        const std::uint8_t next_prov =
            (used_certified || far_prov == PROV_CERTIFIED) ? PROV_CERTIFIED
            : (far_prov == PROV_UNKNOWN)                   ? PROV_UNKNOWN
                                                           : PROV_WEAK_ONLY;
        prov_set(S.floor_prov[x], ln.field, next_prov);
    }
    if (ln.empty[s]) {
        if (!ln.witness_mask[s]) throw std::runtime_error("an empty node with an own level has no flux witness");
        const double* w = ln.witness + static_cast<size_t>(s) * 2;
        levels_write(L, x, S.b.data(), w[0], w[1], false, 0.0, 0.0);
        return true;
    }
    levels_write_at(ln, L, x, S.b.data(), s);
    return true;
}

// a full recipient re-prices row x in place
inline void lane_receive(const LaneView& ln, LevelsView& L, int K, const double* lam, int x, int side, Scratch& S) {
    const double n_sent = L.count[x], a_sent = L.opportunity[x];
    const double cnt = ln.count[x], a_x = ln.a[x];
    double v;
    bool blinded = false;
    double other_sent = 0.0;
    if (ln.other == nullptr || !L.has_witness[x]) {
        v = step_price(n_sent, a_sent, cnt, a_x);
    } else {
        const double n_s = L.rna_count[x], v_s = L.rna_count_var[x];
        const double n_x = cnt - ln.other[x], v_x = cnt + ln.other[x];
        other_sent = n_sent - n_s;
        // When opposite-strand RNA decisively exceeds this strand's read column on either side,
        // the column difference c_s - c_o is blinded by opposite-strand RNA: price on the
        // unblinded column counts and never carry an upper bound across the blinded transition.
        blinded = strand_bf_favors(other_sent, n_sent) || strand_bf_favors(ln.other[x], cnt);
        if (blinded) {
            v = step_price(n_sent, a_sent, cnt, a_x);
        } else {
            v = count_logvar(n_sent) + count_logvar(cnt);
            if (n_s > 0.0 && n_x > 0.0) {
                const double l = std::log((n_x / a_x) / (n_s / a_sent));
                v += std::max(0.0, l * l - (v_s / (n_s * n_s) + v_x / (n_x * n_x)));
            } else if (n_s <= 0.0 && n_x > 0.0 && a_sent > 0.0 && a_x > 0.0) {
                const double m_s = n_sent > 0.0 ? n_sent : 0.5;
                const double l = (std::log(n_x) - std::log(a_x)) - (std::log(m_s) - std::log(a_sent));
                if (l > 0.0) v += std::max(0.0, l * l - (count_logvar(n_sent) + v_x / (n_x * n_x)));
            } else if (n_s > 0.0 && n_x <= 0.0 && a_sent > 0.0 && a_x > 0.0) {
                const double m_x = cnt > 0.0 ? cnt : 0.5;
                const double l = (std::log(m_x) - std::log(a_x)) - (std::log(n_s) - std::log(a_sent));
                if (l < 0.0) v += std::max(0.0, l * l - (v_s / (n_s * n_s) + count_logvar(cnt)));
            }
        }
    }
    const double* held = L.row(x);
    const double* p = held;
    if (!at2(ln.two_sided, x, side) || blinded) {
        lower_side(held, K, S.a.data());
        p = S.a.data();
        if (ln.other != nullptr && L.has_witness[x]) {
            const std::uint8_t prov = prov_get(S.floor_prov[x], ln.field);
            if (prov == PROV_WEAK_ONLY ||
                (prov == PROV_UNKNOWN && is_uncertified_count_floor(S.a.data(), n_sent, other_sent))) {
                std::fill(S.a.begin(), S.a.end(), 0.0);
            }
        }
    }
    if (v > 0.0) {
        blur_row(p, K, lam, v, S.b.data(), S.blur);
        p = S.b.data();
    }
    levels_write_at(ln, L, x, p, x);
}

// the composition rule at the face into i from side, on what the sender sends (its own claim, what it holds):
// the row for i in out, or nullptr for no claim
inline const double* faces_apply(const FacesView& F, int i, int side, const double* own, const double* held,
                                 const double* lam, int K, Scratch& S, double* out) {
    const size_t at = static_cast<size_t>(i) * 2 + side;
    const int k = F.kind[at];
    if (k == FORWARD) {
        if (own == nullptr && held == nullptr) return nullptr;
        for (int j = 0; j < K; ++j) out[j] = (own ? own[j] : 0.0) + (held ? held[j] : 0.0);
        const int r = F.row[at];
        if (r >= 0) {
            interp(F.map(r), K, lam, out, K, out[0], out[K - 1], S.a.data());
            std::copy(S.a.begin(), S.a.end(), out);
        }
        norm_inplace(out, K);
        const double w = F.width[at];
        if (w > 0.0) {
            std::copy(out, out + K, S.f.data());
            blur_row(S.f.data(), K, lam, w, out, S.blur);
        }
        return out;
    }
    if (k == EDGE) {
        const int r = F.row[at];
        if (r < 0) return nullptr;
        const double* row = F.map(r);
        if (is_flat(row, K)) return nullptr;
        std::copy(row, row + K, out);
        return out;
    }
    if (k == LEVEL) {
        if (own == nullptr) {
            const int r2 = F.row2[at];
            if (r2 < 0) return nullptr;
            std::copy(F.map(r2), F.map(r2) + K, out);
            return out;
        }
        level_row(own, lam, K, F.map(F.row[at]), F.var[at], S, out);
        return out;
    }
    if (k != TRANSPORT && k != SPLICE_OUT) return nullptr;
    if (own == nullptr && held == nullptr) return nullptr;
    double* sending = S.e.data();
    for (int j = 0; j < K; ++j) sending[j] = (own ? own[j] : 0.0) + (held ? held[j] : 0.0);
    norm_inplace(sending, K);
    const double n_u = F.n_u[at], n_s = F.n_s[at];
    double* tmp = S.f.data();
    if (k == TRANSPORT) {
        transport_row(sending, lam, K, F.map(F.row[at]), n_u, n_s, S, tmp);
    } else {
        splice_out_row(sending, lam, K, n_u, n_s, F.a_b[at], F.a_x[at], F.a_r_b[at], F.a_r_x[at],
                       F.splice_rate[at], MARGINAL_NODES, N_MARGINAL_NODES, S, tmp);
    }
    const double w = F.width[at];
    if (w > 0.0) {
        blur_row(tmp, K, lam, w, out, S.blur);
    } else {
        std::copy(tmp, tmp + K, out);
    }
    return out;
}

// One directional pass: for every destination in `seq` (chain order) with a neighbour `nbr[i] >= 0` that is not a
// terminal, the face's composition rule and each lane's level, written into the received table in place. The
// backbone's `has_neighbour` bit is the caller's to set.
inline void pass_block(const double* lam, int K, const int64_t* seq, int n, int slots, const int64_t* nbr,
                       const bool* term,
                       const double* own, const bool* own_mask, const FacesView& F, const std::vector<LaneView>& lanes,
                       ReceivedView& R, Scratch& S, std::vector<double>& out) {
    out.resize(K);
    for (const auto& ln : lanes) {
        if (ln.other == nullptr) continue;
        S.floor_prov.assign(slots, 0);
        break;
    }
    for (int idx = 0; idx < n; ++idx) {
        const int i = static_cast<int>(seq[idx]);
        const int s = static_cast<int>(nbr[i]);
        if (s < 0 || term[i]) continue;
        const int side = s < i ? 0 : 1;
        const int k = F.kind[static_cast<size_t>(i) * 2 + side];
        if (k != NONE) {
            const double* own_s = own_mask[s] ? own + static_cast<size_t>(s) * K : nullptr;
            const double* held = R.has_composition[s] ? R.comp(s) : nullptr;
            const double* r = faces_apply(F, i, side, own_s, held, lam, K, S, out.data());
            if (r != nullptr && !is_flat(r, K)) {
                double* dest = R.comp(i);
                std::copy(r, r + K, dest);
                norm_inplace(dest, K);
                R.has_composition[i] = true;
                if (R.has_true_composition != nullptr) {
                    const bool own_true = (own_s != nullptr && !is_flat(own_s, K));
                    bool true_comp = false;
                    if (k == EDGE) {
                        true_comp = false;
                    } else if (k == LEVEL) {
                        true_comp = own_true;
                    } else {
                        true_comp = own_true || R.has_true_composition[s];
                    }
                    R.has_true_composition[i] = true_comp;
                }
            }
        }
        for (const LaneView& ln : lanes) {
            if (!at2(ln.face, i, side)) continue;
            LevelsView& T = R.lanes[ln.field];
            if (lane_emit(ln, T, K, lam, s, i, side, S) && !ln.empty[i]) lane_receive(ln, T, K, lam, i, side, S);
        }
    }
}


// ═══ The solve (phase 2) ══════════════════════════════════════════════════════════════════════════════
//
// At every node the two held compositions add (independent witnesses about one slot). A held gDNA level on either
// side is read as the node's composition row through its own total (two bounds on one density intersect) and joins
// them, and the fused row is re-normalised.
// Ceilings at single-strand nodes: an RNA level of the node's live strand, read only from a face that sent no
// composition (a licensed face's map already carries the flux, and a composition already carries its sender's
// witnesses), is intersected with the node's own junction flux at that face; it says "at most this much gDNA" and
// joins the row.
// The cube at AMBIG nodes: per strand, the held levels intersected with the node's own level's lower side, delivered
// with the node's total, RNA opportunity and the lanes' reference density; ψ evaluates them at its own θ nodes
// (`psi_kernel.h`).

struct SolveLane {  // a level lane as the solve reads it
    bool built = false; int field = 0;
    const bool* empty = nullptr; const double* total = nullptr; const double* a = nullptr; double rho_ref = 0.0;
    const double* own_rows = nullptr; const bool* own_mask = nullptr;   // the node's own level (an RNA lane's sources)
    const double* flux_store = nullptr; const int32_t* flux_index = nullptr;  // the junction flux levels per (node, side)
};

struct CubeOut {  // the cube delivery, one row per delivered AMBIG node, written in order
    int64_t* slot; double* pos; bool* has_pos; double* neg; bool* has_neg; double* total; double* opportunity;
    double* rho; int capacity;
};

// One block's solve: the two received tables and the lanes, read node by node into ψ's two channels.
struct BlockSolve {
    const double* lam; int K;  // a level's coordinate is the solve grid
    const ReceivedView* sides; const SolveLane& G; const SolveLane* rna;
    Scratch& S; double* bound; double* row;  // (K,) each

    // The held compositions at node i add, and a held gDNA level on either side, read through the node's own total,
    // joins as one more witness; written into r, unnormalised. Whether anything fused.
    bool fuse(int i, double* r) const {
        bool fused = false;
        for (int side = 0; side < 2; ++side) {
            const ReceivedView& h = sides[side];
            if (!h.has_composition[i]) continue;
            const double* c = h.comp(i);
            if (!fused) std::copy(c, c + K, r); else for (int j = 0; j < K; ++j) r[j] += c[j];
            fused = true;
        }
        if (!G.built || G.empty[i]) return fused;
        Intersection inter{bound, K};
        for (int side = 0; side < 2; ++side) {
            const LevelsView& L = sides[side].lanes[G.field];
            if (!L.present[i]) continue;
            row_of_level(L.row(i), lam, lam, K, G.total[i], G.a[i], G.rho_ref, false, S, row);
            inter.add(row);
        }
        if (!inter.any()) return fused;
        inter.finish();
        if (fused) for (int j = 0; j < K; ++j) r[j] += bound[j]; else std::copy(bound, bound + K, r);
        return true;
    }

    // The ceiling a single-strand node's live strand s puts on its row: the RNA levels of the faces that sent no
    // composition, intersected with the node's own junction flux at them, read as "at most this much gDNA". Whether it
    // joined the row.
    bool ceiling(int i, int s, double* r) const {
        const SolveLane& L = rna[s];
        Intersection inter{bound, K};
        for (int side = 0; side < 2; ++side) {
            const ReceivedView& h = sides[side];
            if (!h.has_neighbour[i] || h.has_composition[i]) continue;
            const LevelsView& lv = h.lanes[L.field];
            if (lv.present[i]) inter.add(lv.row(i));
            const int32_t fr = L.flux_index[static_cast<size_t>(i) * 2 + side];
            if (fr >= 0) inter.add(L.flux_store + static_cast<size_t>(fr) * K);
        }
        if (!inter.any()) return false;
        inter.finish();
        row_of_level(bound, lam, lam, K, L.total[i], L.a[i], L.rho_ref, true, S, row);
        if (is_flat(row, K)) return false;
        if (!is_flat(r, K)) { for (int j = 0; j < K; ++j) r[j] += row[j]; norm_inplace(r, K); }
        else std::copy(row, row + K, r);
        return true;
    }

    // The cube row of an AMBIG node, at row d: per strand, the held levels and the own level's lower side intersected.
    // Whether either strand holds a profile, and so the row is delivered.
    bool cube_row(int i, int d, CubeOut& cube) const {
        if (d >= cube.capacity) throw std::runtime_error("transfer_solve: the cube table is full");
        bool any_profile = false;
        for (int s = 0; s < 2; ++s) {
            const SolveLane& L = rna[s];
            double* dest = (s == 0 ? cube.pos : cube.neg) + static_cast<size_t>(d) * K;
            Intersection inter{dest, K};
            for (int side = 0; side < 2; ++side) {
                const LevelsView& lv = sides[side].lanes[L.field];
                if (lv.present[i]) inter.add(lv.row(i));
            }
            if (L.own_mask[i]) {
                lower_side(L.own_rows + static_cast<size_t>(i) * K, K, row);
                inter.add(row);
            }
            bool has = false;
            if (inter.any()) {
                inter.finish();
                has = !is_flat(dest, K);
            }
            (s == 0 ? cube.has_pos : cube.has_neg)[d] = has;
            any_profile |= has;
        }
        if (!any_profile) return false;
        cube.slot[d] = i;
        cube.total[d] = rna[0].total[i];
        cube.opportunity[d] = rna[0].a[i];
        cube.rho[d] = rna[0].rho_ref;
        return true;
    }
};

// the two received tables into ψ's channels: the fused λ rows (written in place, zero where nothing fused) and the
// cube delivery. Returns (live, the number of cube rows delivered).
inline std::pair<bool, int> solve_block(const double* lam, int K, int n, const ReceivedView sides[2], const SolveLane& G,
                                        const SolveLane rna[2], const bool* free_pos, const bool* free_neg,
                                        double* out_rows, CubeOut& cube, Scratch& S, std::vector<double>& bound,
                                        std::vector<double>& row) {
    const bool* free_of[2] = {free_pos, free_neg};
    bound.resize(K); row.resize(K);
    const BlockSolve solve{lam, K, sides, G, rna, S, bound.data(), row.data()};
    bool live = false;
    int d = 0;
    for (int i = 0; i < n; ++i) {
        double* r = out_rows + static_cast<size_t>(i) * K;
        if (solve.fuse(i, r)) { norm_inplace(r, K); live = true; }
        if (!(free_pos[i] && free_neg[i])) {
            for (int s = 0; s < 2; ++s) {
                if (!rna[s].built || !free_of[s][i] || rna[s].empty[i]) continue;
                if (solve.ceiling(i, s, r)) live = true;
            }
        } else if (rna[0].built && rna[1].built && !rna[0].empty[i] && solve.cube_row(i, d, cube)) {
            ++d;
        }
    }
    return {live, d};
}

}  // namespace transfer_kernel
