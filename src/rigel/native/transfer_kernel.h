// transfer_kernel.h — the composition transfer policy's kernels, on plain views of their tables:
//
//   prepare_block   the builders for one block (phase 0): the recipient's rule per directed face and the level lanes'
//                   faces, written into tables the caller provides;
//   OwnRows         every node's own evidence: its own claim, its own level on each lane;
//   Held            one directional pass (phase 1): what each recipient receives of what its neighbour sends (the face's
//                   composition rule and each lane's level), written into a received table in place;
//   solve_block     the solve (phase 2, the policy's half): the two received tables into ψ's two channels, the fused
//                   λ rows and the cube delivery at the AMBIG nodes.
//
// Most nodes hold no fragment, and nothing reads most of what they would send or receive. So a row is made when it is
// first read, from the solve back: a slot reads what it holds, that reads what its neighbour sent, and so on as far as
// the faces are open. `Held::pass` makes a whole pass in chain order, for the gates and the diagnostics.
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
// outside_flank: the flank outside a terminus boundary's transcript, or -1
inline int64_t outside_flank(int f, int64_t left, int64_t right) {
    const bool to_right = f & BODY_RIGHT, to_left = f & BODY_LEFT;
    if (!(f & TERMINUS) || to_right == to_left) return -1;
    return to_right ? left : right;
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

// ---- the chain as the builders read it ------------------------------------------------------------

// Each slot's abundance row against the intergenic background (the intron abundance model), or nullptr where it has none.
// An intron with a row claims it.
struct AbundanceRows {
    virtual const double* row(int64_t x) = 0;

  protected:
    ~AbundanceRows() = default;
};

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
    double kappa, spread = 0.0;  // the strand law's (`StrandLaw`)
    double kept = 1.0;           // the part of its information that a fragment's strand keeps
    AbundanceRows* abundance = nullptr;  // or nullptr: no slot has one

    // the two structural classes of a non-exon region: an intron admits a strand; an intergenic region admits none
    // and is a terminal. Terminals come from the caller and are never re-derived here, so the sweep's cut, the
    // library's gDNA coordinate and these builders read one predicate.
    bool intron(int64_t i) const { return !is_bnd[i] && !is_exon[i] && (fp[i] || fn[i]); }
    bool intergenic(int64_t i) const { return terminal[i]; }
    // (exon, intron) across boundary b, or (-1, -1)
    void intron_exon_pair(int64_t b, int64_t& e, int64_t& i) const {
        e = i = -1;
        const int64_t lo = left[b], hi = right[b];
        if (lo < 0 || hi < 0) return;
        if (is_exon[lo] && intron(hi)) { e = lo; i = hi; }
        else if (is_exon[hi] && intron(lo)) { e = hi; i = lo; }
    }
};

// ---- the tables the builders write ----------------------------------------------------------------

struct RowsOut {  // optional rows over the nodes: a matrix (n, K), unfilled, and a presence mask (n,)
    double* rows; bool* mask; int K;
    bool* counted = nullptr;  // (n,) or nullptr: whether a row rests on a count too, and not on strands alone
    double* at(int64_t i) { return rows + i * K; }
    const double* get(int64_t i) const { return mask[i] ? rows + i * K : nullptr; }
};

struct RowStore {  // a store of (K,) rows written in order — the flux levels — read by index
    std::vector<double>* buf; int K; int n_rows = 0;
    int keep(const double* r) {
        const size_t need = static_cast<size_t>(n_rows + 1) * K;
        if (buf->size() < need) buf->resize(std::max(need, buf->size() * 2));
        std::copy(r, r + K, buf->data() + static_cast<size_t>(n_rows) * K);
        return n_rows++;
    }
    const double* get(int r) const { return r < 0 ? nullptr : buf->data() + static_cast<size_t>(r) * K; }
};

struct FacesOut {  // the composition rules as typed tables over (destination, side)
    const Chain* c;
    int8_t* kind;
    double *n_u, *n_s, *a_b, *a_x, *a_r_b, *a_r_x, *splice_rate;

    void set(int64_t s, int64_t i, int k, double nu, double ns, double ab, double ax, double arb, double arx, double sr) {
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
        n_u[at] = nu; n_s[at] = ns; a_b[at] = ab; a_x[at] = ax;
        a_r_b[at] = arb; a_r_x[at] = arx; splice_rate[at] = sr;
    }

    void shared_density(int64_t s, int64_t i) {
        // The same density mixture has different count odds on different component opportunities, so the
        // source profile is pulled back at lambda_src(lambda_dst) (`FacesView::shift`).
        if (!(c->a_g[s] > 0.0 && c->a_r[s] > 0.0 && c->a_g[i] > 0.0 && c->a_r[i] > 0.0)) return;
        set(s, i, FORWARD, 0.0, 0.0, c->a_g[s], c->a_g[i], c->a_r[s], c->a_r[i], 0.0);
    }

    // Boundary b and its flank x send each other their composition through one map: `spliced` fragments, at `rate` per
    // unit of opportunity, join what the boundary sends into the flank and leave what the flank sends back.
    void spliced_between(int64_t b, int64_t x, double spliced, double rate) {
        set(b, x, TRANSPORT, c->n_u[b], spliced, c->a_g[b], c->a_g[x], c->a_r[b], c->a_r[x], rate);
        set(x, b, SPLICE_OUT, c->n_u[b], spliced, c->a_g[b], c->a_g[x], c->a_r[b], c->a_r[x], rate);
    }
};

struct LaneOut {  // a level lane's tables: faces, empty nodes, own levels, junction flux levels, empty nodes' evidence
    bool *face, *empty; RowsOut own_level;
    RowStore flux; int32_t* flux_index;      // the flux level per (exon, side): a row of the store, or -1
    double* evidence; bool* evidence_mask;   // (n, 2), (n,)
};

// ---- the builders of the faces ----------------------------------------------------------------------

inline void splice_faces(const Chain& c, FacesOut& F) {
    for (int64_t b = 0; b < c.n; ++b) {
        if (!c.is_bnd[b]) continue;
        int64_t e, i;
        c.intron_exon_pair(b, e, i);
        if (e < 0) continue;
        F.shared_density(i, b);
        if (boundary_shares_strand(c.fp[b], c.fn[b], c.fp[i], c.fn[i])) F.shared_density(b, i);
        const int hi = c.left[e] == b ? 1 : 0;
        if (!face_is_licensed(c.flags[b], c.fp[e], c.fn[e], c.fp[i], c.fn[i])) continue;
        if (!(c.n_u[b] > 0 && c.a_g[b] > 0 && c.a_r[b] > 0 && c.a_g[e] > 0 && c.a_r[e] > 0)) continue;
        const double* rr = hi ? c.route_hi : c.route_lo;
        const double* sc = hi ? c.sj_hi : c.sj_lo;
        F.spliced_between(b, e, sc[2 * b] + sc[2 * b + 1], rr[2 * b] + rr[2 * b + 1]);
    }
}

inline void terminus_rules(const Chain& c, FacesOut& F) {
    for (int64_t b = 0; b < c.n; ++b) {
        if (!(c.is_bnd[b] && c.left[b] >= 0 && c.right[b] >= 0)) continue;
        const int64_t lo = c.left[b], hi = c.right[b];
        const int64_t o = outside_flank(c.flags[b], lo, hi);
        if (o < 0) continue;
        const int64_t ex_side = (c.flags[b] & SJ_FLAGS) ? junction_exon_side(c.flags[b], lo, hi) : -1;
        const double flux_b = ex_side >= 0 ? c.flux[b] : 0.0;
        if (c.is_exon[lo] && c.is_exon[hi] && boundary_shares_strand(c.fp[b], c.fn[b], c.fp[o], c.fn[o]) &&
            c.n_u[b] > 0 && c.a_g[b] > 0 && c.a_g[o] > 0 && c.a_r[b] > 0 && c.a_r[o] > 0) {
            const double s_out = c.n_s[b] + (ex_side == o ? flux_b : 0.0);
            const double* rr = o == lo ? c.route_lo : c.route_hi;
            const double rate = c.n_s[b] / c.a_r[b] + (ex_side == o ? rr[2 * b] + rr[2 * b + 1] : 0.0);
            F.spliced_between(b, o, s_out, rate);
        }
    }
}

inline void alternative_splice_site(const Chain& c, FacesOut& F) {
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
            if (!(boundary_shares_strand(c.fp[b], c.fn[b], c.fp[x], c.fn[x]) && c.a_g[x] > 0 && c.a_r[x] > 0)) continue;
            F.spliced_between(b, x, leaving[t], leaving_rate[t]);
        }
    }
}

// A node with no unspliced count, or no room for the lane's molecule, holds no level of its own there.
inline void mark_empty(const Chain& c, const double* a, LaneOut& L) {
    for (int64_t x = 0; x < c.n; ++x) L.empty[x] = !(c.n_u[x] > 0.0) || !(a[x] > 0.0);
}

// The gDNA lane's faces: every one that touches no intergenic region.
inline void gdna_faces(const Chain& c, LaneOut& L) {
    for (int64_t i = 0; i < c.n; ++i) {
        for (int side = 0; side < 2; ++side) {
            const int64_t s = side == 0 ? c.left[i] : c.right[i];
            L.face[i * 2 + side] = s >= 0 && !c.intergenic(i) && !c.intergenic(s);
        }
    }
}

// One strand's RNA lane faces, from the flag bits: a face crosses a boundary carrying none of the strand's bits, or
// enters the strand's own intron through a boundary with no terminus of it.
inline void rna_faces(const Chain& c, int strand, LaneOut& L) {
    const bool* free = strand == 0 ? c.fp : c.fn;
    const bool* exon_s = strand == 0 ? c.exon_pos : c.exon_neg;
    const int all_bits = ALL_BITS[strand], term_bits = TERM_BITS[strand];
    auto intron_s = [&](int64_t r) { return !c.is_bnd[r] && free[r] && !exon_s[r]; };
    for (int64_t i = 0; i < c.n; ++i) {
        for (int side = 0; side < 2; ++side) {
            const int64_t nbr = side == 0 ? c.left[i] : c.right[i];
            bool face = false;
            if (nbr >= 0 && !c.intergenic(i) && free[nbr] && free[i]) {
                const int64_t b = c.is_bnd[nbr] ? nbr : i, reg = c.is_bnd[nbr] ? i : nbr;
                const int f = c.flags[b];
                face = (f & all_bits) == 0 || ((f & term_bits) == 0 && intron_s(reg));
            }
            L.face[i * 2 + side] = face;
        }
    }
}

// The builders in one call: the face rules and the lanes' faces. The gDNA lane is built only where the library has a gDNA
// coordinate (`gdna` is nullptr otherwise); a gDNA-free library still has its RNA lanes.
inline void prepare_block(const Chain& c, FacesOut& F, LaneOut* gdna, LaneOut& pos, LaneOut& neg) {
    splice_faces(c, F);
    terminus_rules(c, F);
    alternative_splice_site(c, F);
    if (gdna != nullptr) {
        gdna_faces(c, *gdna);
        mark_empty(c, c.a_g, *gdna);
    }
    for (int strand = 0; strand < 2; ++strand) {
        LaneOut& L = strand == 0 ? pos : neg;
        rna_faces(c, strand, L);
        mark_empty(c, c.a_r, L);
    }
}

// ---- every node's own evidence ----------------------------------------------------------------------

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

// Uniform(0, 1) on f_g vs point-null f_g = 1 Bayes factor for an intron abundance row, as a
// step-function quadrature on the lambda lattice: true iff the row carries positive evidence for RNA (log BF_10 > 0).
// `share` is f_g at each node.
inline bool intron_bf_favors(const double* r, const double* share, int K) {
    if (r == nullptr || K < 2 || !(r[K - 1] < -FLAT_ROW_SPREAD)) return false;
    double num = 0.0, den = 0.0;
    for (int k = 0; k < K; ++k) {
        const double f_lo = (k == 0) ? 0.0 : 0.5 * (share[k - 1] + share[k]);
        const double f_hi = (k == K - 1) ? 1.0 : 0.5 * (share[k] + share[k + 1]);
        const double w = f_hi - f_lo;
        den += w;
        num += w * std::exp(r[k]);
    }
    return num > den * std::exp(r[K - 1]);
}

// A node's own claim, its own level on each lane (0 gDNA, 1 RNA+, 2 RNA−) and an exon's junction flux levels, in tables
// the caller provides. Each is made when it is first read, its bit in `made` set, or was there before (`c` is nullptr).
class OwnRows {
    const Chain* c;
    RowsOut claims;
    LaneOut lanes[3];
    double rho_gdna, rho_rna;
    uint8_t* made;  // bit 0 the claim, bits 1-3 the levels, bits 4-7 the flux levels by strand and side
    Scratch* S;
    // the strand claim's logs over the grid, and how alike a slot's strands are there, a strand after the other
    std::vector<double> log_p, log_q, alike;

    // Whether part `bit` of node x's rows is yet to be made; it is, from here on.
    bool first_read(int64_t x, int bit) {
        if (c == nullptr || (made[x] >> bit & 1)) return false;
        made[x] |= static_cast<uint8_t>(1 << bit);
        return true;
    }

    // Conditional on the observed total, two independent Poisson strand columns
    // have a binomial split. Its likelihood depends on observations, not a belief.
    void strand_profile(int64_t x, double* out) const {
        double u = c->cnt[2 * x], v = c->cnt[2 * x + 1];
        const size_t at = c->fp[x] ? 0 : static_cast<size_t>(c->K);
        const StrandLaw law{c->kappa, c->spread};
        if (law.scatters()) {
            law.cap(c->fp[x], u, v);
            const StrandLaw::Seen seen(u, v);
            for (int j = 0; j < c->K; ++j) out[j] = seen.at(alike[at + j], log_p[at + j], log_q[at + j]);
        } else {
            for (int j = 0; j < c->K; ++j)
                out[j] = (u > 0.0 ? u * log_p[at + j] : 0.0) + (v > 0.0 ? v * log_q[at + j] : 0.0);
        }
        norm_inplace(out, c->K);
    }

    // A node's own claim: its strand profile where it has a strand claim, and an intron's abundance row; where an intron
    // has both they are independent evidence on one composition and add.
    void make_claim(int64_t x) {
        const int K = c->K;
        const double* r = c->abundance != nullptr && c->intron(x) ? c->abundance->row(x) : nullptr;
        const bool abundance = r != nullptr && !is_flat(r, K);
        const bool strand = c->fp[x] != c->fn[x] && c->has_own[x];
        if (!(strand || abundance)) return;
        double* out = claims.at(x);
        if (strand) {
            strand_profile(x, out);
            if (abundance) {
                for (int j = 0; j < K; ++j) out[j] += r[j];
                norm_inplace(out, K);
            }
        } else {
            std::copy(r, r + K, out);
        }
        claims.mask[x] = true;
        if (claims.counted != nullptr) claims.counted[x] = abundance;
    }

    // Every full node's own gDNA level.
    void make_gdna_level(int64_t x) {
        LaneOut& L = lanes[0];
        if (L.empty[x] || c->intergenic(x)) return;
        if (!c->fp[x] && !c->fn[x]) {  // it admits no RNA, so its whole count is gDNA
            poisson_level(c->lam, c->K, c->n_u[x], c->a_g[x], rho_gdna, L.own_level.at(x));
        } else {
            const double* o = claim(x);
            if (o == nullptr || is_flat(o, c->K)) return;
            level_of_profile(o, c->lam, c->lam, c->K, c->n_u[x], c->a_g[x], rho_gdna, false, *S, L.own_level.at(x));
        }
        L.own_level.mask[x] = true;
    }

    // The junction that opens at exon x's `side` on one strand, or a boundary of -1: its flux and its certified rate.
    struct Junction { int64_t b; double count, rate; };
    Junction junction(int strand, int64_t x, int side) const {
        const int64_t b = side == 0 ? c->left[x] : c->right[x];
        if (!c->is_exon[x] || b < 0 || !c->is_bnd[b]) return {-1, 0.0, 0.0};
        return {b, (side == 0 ? c->sj_hi : c->sj_lo)[2 * b + strand], (side == 0 ? c->route_hi : c->route_lo)[2 * b + strand]};
    }

    void make_flux(int strand, int64_t x, int side) {
        const Junction j = junction(strand, x, side);
        if (!(rho_rna > 0.0) || !(strand == 0 ? c->fp : c->fn)[x] || !(j.count > 0.0 && j.rate > 0.0)) return;
        const double seen = c->cnt[2 * x + read_column(strand, c->kappa)];
        const double v = c->kept * step_price(j.count, j.count / j.rate, seen, kappa_read() * c->a_r[x]) +
                         (1.0 - c->kept) * step_price(j.count, j.count / j.rate, c->n_u[x], c->a_r[x]);
        // an exon with reads but no RNA opportunity prices the step infinitely wide: no claim, the
        // limit of a vanishing opportunity
        if (!std::isfinite(v)) return;
        flux_level(c->lam, c->K, j.count, j.rate, rho_rna, v, *S, S->e.data());
        LaneOut& L = lanes[1 + strand];
        L.flux_index[2 * x + side] = L.flux.keep(S->e.data());
    }

    // One strand's RNA source: at every node the strand admits, its own level (a single-strand profile read as an RNA
    // level) intersected with the certified flux level of each junction at its exon edges; an empty node's flux is its
    // evidence, at the opportunity that the read column would have needed to hold as many.
    void make_rna_level(int strand, int64_t x) {
        LaneOut& L = lanes[1 + strand];
        if (!(rho_rna > 0.0) || !(strand == 0 ? c->fp : c->fn)[x]) return;
        const bool empty = L.empty[x], single = !(c->fp[x] && c->fn[x]);
        Intersection inter{L.own_level.at(x), c->K};
        if (!empty && single) {
            if (const double* o = claim(x); o != nullptr && !is_flat(o, c->K)) {
                level_of_profile(o, c->lam, c->lam, c->K, c->n_u[x], c->a_r[x], rho_rna, true, *S, S->c.data());
                inter.add(S->c.data());
            }
        }
        double c_sum = 0.0, a_sum = 0.0;
        for (int side = 0; side < 2; ++side) {
            const double* level = flux(strand, x, side);
            if (level == nullptr) continue;
            inter.add(level);
            const Junction j = junction(strand, x, side);
            c_sum += j.count;
            a_sum += j.count / (kappa_read() * j.rate);
        }
        if (!inter.any()) return;
        inter.finish();
        L.own_level.mask[x] = true;
        if (empty) {
            L.evidence[2 * x] = c_sum;
            L.evidence[2 * x + 1] = a_sum;
            L.evidence_mask[x] = true;
        }
    }

    double kappa_read() const { return std::max(c->kappa, 1.0 - c->kappa); }

  public:
    // Rows to be made on `chain`, with `made_` its n bytes, or with no chain the rows the tables hold.
    OwnRows(const Chain* chain, RowsOut claims_, const LaneOut (&lanes_)[3], double rho_gdna_, double rho_rna_,
            uint8_t* made_, Scratch* S_)
        : c(chain), claims(claims_), lanes{lanes_[0], lanes_[1], lanes_[2]}, rho_gdna(rho_gdna_), rho_rna(rho_rna_),
          made(made_), S(S_) {
        if (c == nullptr) return;
        std::fill_n(made, c->n, uint8_t{0});
        for (const double q : {c->kappa, 1.0 - c->kappa}) {
            for (const double f : S->share) {
                const double p = transfer_rows::strand_prob(0.5 * f + (1.0 - f) * q);
                log_p.push_back(std::log(p));
                log_q.push_back(std::log1p(-p));
                alike.push_back(StrandLaw{c->kappa, c->spread}.alike(p));
            }
        }
    }

    const double* claim(int64_t x) {
        if (first_read(x, 0)) make_claim(x);
        return claims.get(x);
    }
    // Whether node x's claim, made before, rests on its count.
    bool counted(int64_t x) const { return claims.counted != nullptr && claims.mask[x] && claims.counted[x]; }
    const double* level(int l, int64_t x) {
        if (first_read(x, 1 + l)) l == 0 ? make_gdna_level(x) : make_rna_level(l - 1, x);
        return lanes[l].own_level.get(x);
    }
    const double* flux(int strand, int64_t x, int side) {
        if (first_read(x, 4 + 2 * strand + side)) make_flux(strand, x, side);
        return lanes[1 + strand].flux.get(lanes[1 + strand].flux_index[2 * x + side]);
    }
    const double* abundance(int64_t x) { return c != nullptr && c->abundance != nullptr ? c->abundance->row(x) : nullptr; }
    // the count and opportunity an empty node's own RNA level stands on, or nullptr
    const double* evidence(int l, int64_t x) const {
        return lanes[l].evidence_mask[x] ? lanes[l].evidence + 2 * x : nullptr;
    }
    int flux_rows(int strand) const { return lanes[1 + strand].flux.n_rows; }
};


// ═══ The pass (phase 1) ═══════════════════════════════════════════════════════════════════════════════

// ---- the tables as the pass reads them ------------------------------------------------------------

struct FacesView {
    const int8_t* kind;
    const double *n_u, *n_s, *a_b, *a_x, *a_r_b, *a_r_x, *splice_rate;

    // How far a FORWARD face shifts the sender's log odds into the recipient's: 0 where their opportunities stand in one
    // ratio.
    double shift(size_t at) const { return std::log(a_b[at] / a_r_b[at]) - std::log(a_x[at] / a_r_x[at]); }
    // The face map of a TRANSPORT face: where each node of the grid in the sender lies in the recipient.
    void map(size_t at, const double* share, int K, double* out) const {
        face_map_lambda(share, K, n_u[at], a_b[at], a_r_b[at], a_x[at], a_r_x[at], splice_rate[at], out);
    }
};

struct LevelsView {  // one lane's received table, written in place
    bool* present; double* profile; double* count; double* opportunity; bool* has_evidence; double* rna_count;
    double* rna_count_var; int K;
    double* row(int i) { return profile + static_cast<size_t>(i) * K; }
    const double* row(int i) const { return profile + static_cast<size_t>(i) * K; }
};

struct ReceivedView {  // what every node holds from one side: the backbone's neighbour bit, the composition, three lanes
    bool* has_neighbour; bool* has_composition; double* composition; LevelsView lanes[3]; int K;
    bool* counted = nullptr;  // or nullptr: whether the composition rests on some node's count, and not on strands alone
    double* comp(int i) { return composition + static_cast<size_t>(i) * K; }
    const double* comp(int i) const { return composition + static_cast<size_t>(i) * K; }
};

struct LaneView {  // a level lane as the pass reads it
    bool built = false;
    const bool* face = nullptr; const bool* empty = nullptr;
    const double* count = nullptr; const double* a = nullptr;
    const double* other = nullptr;  // an RNA lane's other column
    double kept = 1.0;              // the part of its information that a fragment's strand keeps
};

inline bool at2(const bool* m, int i, int side) { return m[static_cast<size_t>(i) * 2 + side]; }

inline void levels_write(LevelsView& L, int i, const double* profile, double count, double opportunity, bool evidence,
                         double rna_count, double rna_var) {
    L.present[i] = true;
    double* dest = L.row(i);
    if (dest != profile) std::copy(profile, profile + L.K, dest);
    L.count[i] = count;
    L.opportunity[i] = opportunity;
    L.has_evidence[i] = evidence;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    L.rna_count[i] = evidence ? rna_count : nan;
    L.rna_count_var[i] = evidence ? rna_var : nan;
}

// Row x of a lane's received table, read at node `at`'s own count and opportunity; on an RNA lane with the evidence of
// the split (the columns' difference, and their sum as its variance).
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
    L.has_evidence[i] = L.has_evidence[s];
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

// Whether node s's own level may cross as a lower limit. On an RNA lane a level can rest on the strand split alone, and a
// chance excess of counts lowers the row at small levels as a real one does: at a recipient open to both strands it would
// count against every split with little of this strand's RNA, pure gDNA first. So the level crosses only where a junction's
// flux, the strand split (`strand_bf_favors`) or the intron's own abundance (`intron_bf_favors`) is evidence for RNA.
inline bool own_level_crosses(const LaneView& ln, int l, OwnRows& own, int K, const Scratch& S, int s) {
    if (ln.other == nullptr) return true;
    return own.flux(l - 1, s, 0) != nullptr || own.flux(l - 1, s, 1) != nullptr ||
           strand_bf_favors(ln.count[s], ln.other[s]) || intron_bf_favors(own.abundance(s), S.share.data(), K);
}

// What s sends toward x on lane l, written into row x; whether anything was sent. A level crosses as a lower limit
// alone. Capture only raises a density, and by a factor no neighbour gives: a level read where no probe reached is the
// least a probed object holds, and read as the most it would make the rest of that object's RNA gDNA.
inline bool lane_emit(const LaneView& ln, int l, OwnRows& rows, LevelsView& L, int K, int s, int x, Scratch& S) {
    const double* own = rows.level(l, s);
    const bool far = L.present[s];
    if (ln.empty[s] && own == nullptr) {
        if (far) levels_forward(L, s, x);
        return far;
    }
    Intersection sent{S.b.data(), K};
    if (own != nullptr && own_level_crosses(ln, l, rows, K, S, s)) {
        lower_side(own, K, S.a.data());
        sent.add(S.a.data());
    }
    if (far) sent.add(L.row(s));
    if (!sent.any()) return false;
    sent.finish();
    if (ln.empty[s]) {
        const double* w = rows.evidence(l, s);
        if (w == nullptr) throw std::runtime_error("an empty node with an own level has no flux evidence");
        levels_write(L, x, S.b.data(), w[0], w[1], false, 0.0, 0.0);
        return true;
    }
    levels_write_at(ln, L, x, S.b.data(), s);
    return true;
}

// A full recipient re-prices row x, a lower limit, in place. How far the RNA of the two nodes differs beyond counting is
// read off their strands as far as a fragment's strand keeps its information, and for the rest off their counts.
inline void lane_receive(const LaneView& ln, LevelsView& L, int K, const double* lam, int x, Scratch& S) {
    const double n_sent = L.count[x], a_sent = L.opportunity[x];
    const double cnt = ln.count[x], a_x = ln.a[x];
    double v;
    if (ln.other == nullptr || !L.has_evidence[x]) {
        v = step_price(n_sent, a_sent, cnt, a_x);
    } else {
        const double n_s = L.rna_count[x], v_s = L.rna_count_var[x];
        const double n_x = cnt - ln.other[x], v_x = cnt + ln.other[x];
        // When opposite-strand RNA decisively exceeds this strand's read column on either side,
        // the column difference c_s - c_o no longer measures this strand's RNA: price on the
        // column counts themselves.
        if (strand_bf_favors(n_sent - n_s, n_sent) || strand_bf_favors(ln.other[x], cnt)) {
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
            if (ln.kept < 1.0) v = ln.kept * v + (1.0 - ln.kept) * step_price(n_sent, a_sent, cnt, a_x);
        }
    }
    const double* p = L.row(x);
    if (v > 0.0) {
        blur_row(p, K, lam, v, S.b.data(), S.blur);
        p = S.b.data();
    }
    levels_write_at(ln, L, x, p, x);
}

// The composition rule at the face into i from side, on what the sender sends (its own claim, what it holds, one of them
// at least): the row for i in out.
inline void faces_apply(const FacesView& F, int i, int side, const double* own, const double* held, const double* lam,
                        int K, Scratch& S, double* out) {
    const size_t at = static_cast<size_t>(i) * 2 + side;
    double* sending = F.kind[at] == FORWARD ? out : S.e.data();
    for (int j = 0; j < K; ++j) sending[j] = (own ? own[j] : 0.0) + (held ? held[j] : 0.0);
    if (F.kind[at] == FORWARD) {
        if (const double shift = F.shift(at); shift != 0.0) {
            for (int j = 0; j < K; ++j) S.b[j] = lam[j] + shift;
            interp(S.b.data(), K, lam, out, K, out[0], out[K - 1], S.a.data());
            std::copy(S.a.begin(), S.a.end(), out);
        }
        norm_inplace(out, K);
        return;
    }
    norm_inplace(sending, K);
    if (F.kind[at] == TRANSPORT) {
        F.map(at, S.share.data(), K, S.d.data());
        transport_row(sending, lam, K, S.d.data(), F.n_u[at], F.n_s[at], S, out);
    } else {
        splice_out_row(sending, lam, K, F.n_u[at], F.n_s[at], F.a_b[at], F.a_x[at], F.a_r_b[at], F.a_r_x[at],
                       F.splice_rate[at], MARGINAL_NODES, N_MARGINAL_NODES, S, out);
    }
}

// What every node holds from one side: the received table `R`, each part of it made when it is first read. Part 0 is the
// composition and part 1 + l lane l's level. A part reads the sender's, so the nodes between go first, from the nearest
// whose part is made or past which nothing crosses.
class Held {
    const double* lam;
    int K;
    const int64_t* from;  // each node's sender, or -1
    const bool* term;
    OwnRows& own;
    FacesView F;
    const LaneView* lanes;
    ReceivedView& R;
    uint8_t* made;  // a bit a part
    Scratch& S;
    std::vector<double>& row;
    double kept;  // the part of its information that a fragment's strand keeps
    std::vector<int> path[2];  // the nodes whose composition, or whose level, is to be made

    int side(int i) const { return from[i] < i ? 0 : 1; }

    // Whether node i's part reads its sender's. A terminal receives nothing.
    bool open(int part, int i) const {
        if (from[i] < 0 || term[i]) return false;
        return part == 0 ? F.kind[2 * static_cast<size_t>(i) + side(i)] != NONE : at2(lanes[part - 1].face, i, side(i));
    }

    // The composition node i receives: the face's rule on what the sender sends, read under the premise that one
    // composition holds on both sides (`Premise`). A recipient with no claim of its own, which could not contradict a
    // wrong message, takes the row as sent; and one whose claim is its strands' alone, as far as they keep no information.
    void make_composition(int i) {
        const int s = static_cast<int>(from[i]);
        const double* own_s = own.claim(s);
        const double* held = R.has_composition[s] ? R.comp(s) : nullptr;
        if (own_s == nullptr && held == nullptr) return;
        row.resize(K);
        faces_apply(F, i, side(i), own_s, held, lam, K, S, row.data());
        if (is_flat(row.data(), K)) return;
        norm_inplace(row.data(), K);
        if (own.claim(i) != nullptr) S.premise.read(row.data(), S.blur, R.comp(i), own.counted(i) ? 1.0 : kept);
        else std::copy(row.begin(), row.begin() + K, R.comp(i));
        R.has_composition[i] = true;
        if (R.counted != nullptr) R.counted[i] = own.counted(s) || (held != nullptr && R.counted[s]);
    }

    // Lane l's level. A composition that rests on a count holds all that the gDNA level would give, so that level crosses
    // only where the face's rule had none to give, or one that rests on strands alone; the rule is evaluated only where
    // the sender has a level to send.
    void make_level(int l, int i) {
        const LaneView& ln = lanes[l];
        LevelsView& L = R.lanes[l];
        const int s = static_cast<int>(from[i]);
        if (l == 0 && ((ln.empty[s] && !L.present[s] && own.level(0, s) == nullptr) || open_to_level(i) == 0.0)) return;
        if (lane_emit(ln, l, own, L, K, s, i, S) && !ln.empty[i]) lane_receive(ln, L, K, lam, i, S);
    }

    void make(int part, int i) { part == 0 ? make_composition(i) : make_level(part - 1, i); }

  public:
    static constexpr uint8_t EVERY_PART = 15;

    // `made_` holds n bytes: 0 for a table to be made as it is read, EVERY_PART for one that is there.
    Held(const double* lam_, int K_, const int64_t* from_, const bool* term_, OwnRows& own_, const FacesView& F_,
         const LaneView* lanes_, ReceivedView& R_, uint8_t* made_, Scratch& S_, std::vector<double>& row_,
         double kept_ = 1.0)
        : lam(lam_), K(K_), from(from_), term(term_), own(own_), F(F_), lanes(lanes_), R(R_), made(made_), S(S_),
          row(row_), kept(kept_) {}

    // Whether node i holds the part from this side.
    bool has(int part, int i) {
        std::vector<int>& back = path[part > 0];
        for (int x = i; !(made[x] >> part & 1); x = static_cast<int>(from[x])) {
            made[x] |= static_cast<uint8_t>(1 << part);
            if (!open(part, x)) break;
            back.push_back(x);
        }
        for (; !back.empty(); back.pop_back()) make(part, back.back());
        return part == 0 ? R.has_composition[i] : R.lanes[part - 1].present[i];
    }
    const double* composition(int i) { return has(0, i) ? R.comp(i) : nullptr; }
    // Whether the composition that node i holds rests on some node's count, and not on strands alone.
    bool counted(int i) { return has(0, i) && R.counted != nullptr && R.counted[i]; }
    const double* level(int l, int i) { return has(1 + l, i) ? R.lanes[l].row(i) : nullptr; }
    // How far node i takes the level of its neighbour beside the composition that it sent: in full where it sent none, and
    // where that rests on strands alone, as far as they keep no information.
    double open_to_level(int i) { return !has(0, i) ? 1.0 : counted(i) ? 0.0 : 1.0 - kept; }
    bool has_neighbour(int i) const { return R.has_neighbour[i]; }

    // A whole pass: every part of each destination in `seq`, in that order, from what the table holds of its sender. The
    // backbone's `has_neighbour` bit is the caller's to set.
    void pass(const int64_t* seq, int n) {
        for (int q = 0; q < n; ++q) {
            const int i = static_cast<int>(seq[q]);
            if (from[i] >= 0 && !term[i]) R.has_composition[i] = false;
            for (int part = 0; part < 4; ++part)
                if ((part == 0 || lanes[part - 1].built) && open(part, i)) make(part, i);
        }
    }
};


// ═══ The solve (phase 2) ══════════════════════════════════════════════════════════════════════════════
//
// At every node the two held compositions add (independent evidence on one slot). A held gDNA level on either
// side is read as the node's composition row through its own total (two bounds on one density intersect) and joins
// them, and the fused row is re-normalised.
// Ceilings at single-strand nodes: an RNA level of the node's live strand, as far as the face is open to it beside the
// composition that it sent, if any (`Held::open_to_level`), is intersected with the node's own junction flux at that
// face; it means "at most this much gDNA" and joins the row. A composition has used the flux already, to scale what was
// sent, as far as it counts.
// The cube at AMBIG nodes: per strand, the held levels intersected with the node's own level's lower side, delivered
// with the node's total, RNA opportunity and the lanes' reference density; ψ evaluates them at its own θ nodes
// (`psi_kernel.h`).

struct SolveLane {  // a level lane as the solve reads it
    bool built = false;
    const bool* empty = nullptr; const double* total = nullptr; const double* a = nullptr; double rho_ref = 0.0;
};

struct CubeOut {  // the cube delivery, one row per delivered AMBIG node, written in order
    int64_t* slot; double* pos; bool* has_pos; double* neg; bool* has_neg; double* total; double* opportunity;
    double* rho; int capacity;
};

// One block's solve: the two received tables and the lanes, read node by node into ψ's two channels.
struct BlockSolve {
    const double* lam; int K;  // a level's coordinate is the solve grid
    Held* sides; OwnRows& own; const SolveLane* lanes;
    Scratch& S; double* bound; double* row;  // (K,) each
    const bool* exon; double captured;  // the exons, and how far they can hold gDNA beyond the background at all

    // The held compositions at node i add, and a held gDNA level on either side, read through the node's own total,
    // joins as one more term; written into r, unnormalised. Whether anything fused. At an exon the compositions count as
    // far as capture can have put gDNA there: what else it holds beyond the background is RNA, whatever lies beside it.
    bool fuse(int i, double* r) const {
        bool fused = false;
        for (int side = 0; side < 2; ++side) {
            const double* c = sides[side].composition(i);
            if (c == nullptr) continue;
            if (!fused) std::copy(c, c + K, r); else for (int j = 0; j < K; ++j) r[j] += c[j];
            fused = true;
        }
        if (fused && exon != nullptr && exon[i] && captured < 1.0) {
            norm_inplace(r, K);
            for (int j = 0; j < K; ++j) r[j] = std::log1p(captured * std::expm1(r[j]));
        }
        const SolveLane& G = lanes[0];
        if (!G.built || G.empty[i]) return fused;
        Intersection inter{bound, K};
        for (int side = 0; side < 2; ++side) {
            const double* level = sides[side].level(0, i);
            if (level == nullptr) continue;
            row_of_level(level, lam, K, G.total[i], G.a[i], G.rho_ref, false, S, row);
            if (const double open = sides[side].open_to_level(i); open < 1.0)
                for (int j = 0; j < K; ++j) row[j] *= open;
            inter.add(row);
        }
        if (!inter.any()) return fused;
        inter.finish();
        if (fused) for (int j = 0; j < K; ++j) r[j] += bound[j]; else std::copy(bound, bound + K, r);
        return true;
    }

    // The ceiling a single-strand node's live strand s puts on its row: the RNA levels, each as far as its face is open to
    // it, intersected with the node's own junction flux there, read as "at most this much gDNA". Whether it joined the
    // row.
    bool ceiling(int i, int s, double* r) const {
        const SolveLane& L = lanes[1 + s];
        Intersection inter{bound, K};
        for (int side = 0; side < 2; ++side) {
            const double open = sides[side].has_neighbour(i) ? sides[side].open_to_level(i) : 0.0;
            if (open == 0.0) continue;
            for (const double* level : {sides[side].level(1 + s, i), own.flux(s, i, side)}) {
                if (level == nullptr) continue;
                for (int j = 0; j < K; ++j) row[j] = open * level[j];
                inter.add(row);
            }
        }
        if (!inter.any()) return false;
        inter.finish();
        row_of_level(bound, lam, K, L.total[i], L.a[i], L.rho_ref, true, S, row);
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
            double* dest = (s == 0 ? cube.pos : cube.neg) + static_cast<size_t>(d) * K;
            Intersection inter{dest, K};
            for (int side = 0; side < 2; ++side)
                if (const double* level = sides[side].level(1 + s, i)) inter.add(level);
            if (const double* level = own.level(1 + s, i)) {
                lower_side(level, K, row);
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
        cube.total[d] = lanes[1].total[i];
        cube.opportunity[d] = lanes[1].a[i];
        cube.rho[d] = lanes[1].rho_ref;
        return true;
    }
};

// The two received tables into ψ's channels at every requested node (`requested`; nullptr: every node): the fused λ rows
// (written in place, zero where nothing fused) and the cube delivery. Returns (live, the number of cube rows delivered).
inline std::pair<bool, int> solve_block(const double* lam, int K, int n, Held sides[2], OwnRows& own, const SolveLane lanes[3],
                                        const bool* free_pos, const bool* free_neg, const bool* requested,
                                        double* out_rows, CubeOut& cube, Scratch& S, std::vector<double>& bound,
                                        std::vector<double>& row, const bool* exon = nullptr, double captured = 1.0) {
    const bool* free_of[2] = {free_pos, free_neg};
    bound.resize(K); row.resize(K);
    const BlockSolve solve{lam, K, sides, own, lanes, S, bound.data(), row.data(), exon, captured};
    bool live = false;
    int d = 0;
    for (int i = 0; i < n; ++i) {
        if (requested != nullptr && !requested[i]) continue;
        double* r = out_rows + static_cast<size_t>(i) * K;
        std::fill_n(r, K, 0.0);
        if (solve.fuse(i, r)) { norm_inplace(r, K); live = true; }
        if (!(free_pos[i] && free_neg[i])) {
            for (int s = 0; s < 2; ++s) {
                if (!lanes[1 + s].built || !free_of[s][i] || lanes[1 + s].empty[i]) continue;
                if (solve.ceiling(i, s, r)) live = true;
            }
        } else if (lanes[1].built && lanes[2].built && !lanes[1].empty[i] && solve.cube_row(i, d, cube)) {
            ++d;
        }
    }
    return {live, d};
}

}  // namespace transfer_kernel
