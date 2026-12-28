// transfer_store.h — the transfer kernels' tables over storage they own.
//
// The kernels (`transfer_kernel.h`) read and write views of raw pointers. These structs own the arrays behind the
// views for one block: the chain's per-node sums, the builders' tables, a received table and the cube delivery. Each
// is sized per block and keeps its capacity, so the block pipeline's arena reuses it across blocks and the gates'
// bindings (`testing/solve.cpp`) build it fresh. Storage the kernels read before writing is cleared here.
#pragma once

#include <sys/mman.h>

#include <algorithm>
#include <cstdint>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>

#include "transfer_kernel.h"

namespace transfer_kernel {

static_assert(sizeof(bool) == 1, "the bit tables are byte arrays");

inline bool* as_bool(std::vector<uint8_t>& v) { return reinterpret_cast<bool*>(v.data()); }
inline const bool* as_bool(const std::vector<uint8_t>& v) { return reinterpret_cast<const bool*>(v.data()); }

// A table of rows, one a node, mapped and left at the zeros it is mapped with: most nodes' rows are never written, and a
// page none is written in takes no memory. It goes back to the system whole (a worker's heap keeps what it frees).
template <class T>
struct Mapped {
    using value_type = T;
    Mapped() = default;
    template <class U>
    Mapped(const Mapped<U>&) {}
    T* allocate(size_t n) {
        void* p = mmap(nullptr, n * sizeof(T), PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (p == MAP_FAILED) throw std::bad_alloc();
        return static_cast<T*>(p);
    }
    void deallocate(T* p, size_t n) { munmap(p, n * sizeof(T)); }
    void construct(T*) {}  // left as it stands
    template <class... Args>
    void construct(T* p, Args&&... args) { ::new (static_cast<void*>(p)) T(std::forward<Args>(args)...); }
    bool operator==(const Mapped&) const { return true; }
    bool operator!=(const Mapped&) const { return false; }
};
using RowMatrix = std::vector<double, Mapped<double>>;

// Room for m elements, whatever they hold.
template <class V>
void grow(V& v, size_t m) {
    if (v.size() < m) {
        V().swap(v);
        v.resize(m);
    }
}

// The chain's observation arrays as a call receives them, per node: (n,), or (n, 2) by strand column for the counts and
// the rates.
struct ChainArrays {
    const bool *is_bnd, *is_exon, *fp, *fn, *exon_pos, *exon_neg, *terminal;
    const uint16_t* flags;
    const double *cnt, *spl, *sj, *sj_lo, *sj_hi, *route_lo, *route_hi;  // (n, 2)
    const double *a_g, *a_r;

    // The same arrays from node `start` on.
    ChainArrays from(int64_t start) const {
        return ChainArrays{is_bnd + start,      is_exon + start,      fp + start,           fn + start,
                           exon_pos + start,    exon_neg + start,     terminal + start,     flags + start,
                           cnt + 2 * start,     spl + 2 * start,      sj + 2 * start,       sj_lo + 2 * start,
                           sj_hi + 2 * start,   route_lo + 2 * start, route_hi + 2 * start, a_g + start,
                           a_r + start};
    }
};

// The per-node sums the builders and the solve read: the unspliced and spliced totals and the junction flux over both
// strand columns, and the two unspliced columns apart.
struct ChainSums {
    std::vector<double> n_u, n_s, flux, cnt_col[2];

    void fill(const ChainArrays& c, int n) {
        for (auto* v : {&n_u, &n_s, &flux, &cnt_col[0], &cnt_col[1]}) grow(*v, n);
        for (int i = 0; i < n; ++i) {
            n_u[i] = c.cnt[2 * i] + c.cnt[2 * i + 1];
            n_s[i] = c.spl[2 * i] + c.spl[2 * i + 1];
            flux[i] = c.sj[2 * i] + c.sj[2 * i + 1];
            cnt_col[0][i] = c.cnt[2 * i];
            cnt_col[1][i] = c.cnt[2 * i + 1];
        }
    }
};

// The chain as the builders read it: the observations, their sums, the block-local links (-1 off the block) and each
// node's own-evidence bit.
inline Chain chain_of(const ChainArrays& a, const ChainSums& s, int n, const int64_t* left, const int64_t* right,
                      const bool* has_own, const double* lam, int K, double kappa) {
    Chain c;
    c.n = n; c.K = K; c.lam = lam;
    c.is_bnd = a.is_bnd; c.is_exon = a.is_exon; c.fp = a.fp; c.fn = a.fn; c.exon_pos = a.exon_pos;
    c.exon_neg = a.exon_neg; c.has_own = has_own; c.left = left; c.right = right; c.flags = a.flags;
    c.n_u = s.n_u.data(); c.n_s = s.n_s.data(); c.a_g = a.a_g; c.a_r = a.a_r; c.cnt = a.cnt;
    c.route_lo = a.route_lo; c.route_hi = a.route_hi; c.sj_lo = a.sj_lo; c.sj_hi = a.sj_hi; c.flux = s.flux.data();
    c.terminal = a.terminal;
    c.kappa = kappa;
    return c;
}

// The builders' tables for one block: every node's own claim, the face rules over (destination, side), and the three
// level lanes (0 gDNA, 1 RNA+, 2 RNA−).
struct BuilderTables {
    struct Lane {
        std::vector<uint8_t> face, empty, own_mask, evidence_mask;       // (n, 2), (n,) the rest
        RowMatrix own_rows;                                             // (n, K)
        std::vector<double> evidence, flux_store;                       // (n, 2), the flux level rows
        std::vector<int32_t> flux_index;                                // (n, 2): a row of flux_store, or -1
    };
    int K = 0;
    RowMatrix own_rows;                       // (n, K)
    std::vector<double> f_par[7];             // (n, 2) each
    std::vector<uint8_t> own_mask, counted, made;  // (n,) each: which claims there are, which rest on a count, and which
                                                   // rows are made
    std::vector<int8_t> f_kind;
    Lane lanes[3];

    // The builders on chain c into the tables, and its nodes' own rows, to be made in them as they are read. The gDNA
    // lane is built only where the library has a gDNA coordinate.
    OwnRows build(const Chain& c, double rho_gdna, double rho_rna, Scratch& S) {
        size(c.n, c.K);
        FacesOut F{&c, f_kind.data(), f_par[0].data(), f_par[1].data(), f_par[2].data(),
                   f_par[3].data(), f_par[4].data(), f_par[5].data(), f_par[6].data()};
        LaneOut out[3];
        for (int l = 0; l < 3; ++l) {
            Lane& L = lanes[l];
            out[l] = LaneOut{as_bool(L.face), as_bool(L.empty), RowsOut{L.own_rows.data(), as_bool(L.own_mask), K},
                             RowStore{&L.flux_store, K}, L.flux_index.data(), L.evidence.data(), as_bool(L.evidence_mask)};
        }
        prepare_block(c, F, rho_gdna > 0.0 ? &out[0] : nullptr, out[1], out[2]);
        return OwnRows(&c, RowsOut{own_rows.data(), as_bool(own_mask), K, as_bool(counted)}, out, rho_gdna, rho_rna,
                       made.data(), &S);
    }

    FacesView faces() const {
        return FacesView{f_kind.data(), f_par[0].data(), f_par[1].data(), f_par[2].data(),
                         f_par[3].data(), f_par[4].data(), f_par[5].data(), f_par[6].data()};
    }

private:
    // Sized for n nodes, and cleared where the builders read before they write: the presence masks, the rule kinds
    // and the flux index.
    void size(int n, int K_) {
        K = K_;
        const size_t nk = static_cast<size_t>(n) * K;
        grow(own_rows, nk);
        grow(own_mask, n); grow(counted, n); grow(made, n);
        for (auto& v : f_par) grow(v, 2 * n);
        grow(f_kind, 2 * n);
        std::fill_n(own_mask.begin(), n, 0);
        std::fill_n(f_kind.begin(), 2 * n, static_cast<int8_t>(NONE));
        for (Lane& L : lanes) {
            grow(L.face, 2 * n); grow(L.empty, n); grow(L.own_mask, n); grow(L.evidence_mask, n);
            grow(L.own_rows, nk); grow(L.evidence, 2 * n); grow(L.flux_index, 2 * n);
            std::fill_n(L.own_mask.begin(), n, 0);
            std::fill_n(L.evidence_mask.begin(), n, 0);
            std::fill_n(L.flux_index.begin(), 2 * n, -1);
        }
    }
};

// One side's received table (`ReceivedView`'s arrays): the neighbour and composition bits, the composition, and the
// three level lanes.
struct ReceivedStore {
    struct Lane {
        std::vector<uint8_t> present, has_evidence;
        RowMatrix profile;
        std::vector<double> count, opportunity, rna_count, rna_count_var;
    };
    std::vector<uint8_t> has_neighbour, has_composition, counted;
    RowMatrix composition;
    Lane lanes[3];

    // The table's view over n nodes, its presence bits cleared and its neighbour bits read from nbr (-1: none).
    ReceivedView view(int n, int K, const int64_t* nbr) {
        const size_t nk = static_cast<size_t>(n) * K;
        grow(has_neighbour, n); grow(has_composition, n); grow(counted, n); grow(composition, nk);
        std::fill_n(has_composition.begin(), n, 0);
        ReceivedView R;
        R.has_neighbour = as_bool(has_neighbour);
        R.has_composition = as_bool(has_composition);
        R.counted = as_bool(counted);
        R.composition = composition.data();
        R.K = K;
        for (int l = 0; l < 3; ++l) {
            Lane& L = lanes[l];
            grow(L.present, n); grow(L.has_evidence, n); grow(L.profile, nk);
            for (auto* v : {&L.count, &L.opportunity, &L.rna_count, &L.rna_count_var}) grow(*v, n);
            std::fill_n(L.present.begin(), n, 0);
            R.lanes[l] = LevelsView{as_bool(L.present), L.profile.data(), L.count.data(), L.opportunity.data(),
                                    as_bool(L.has_evidence), L.rna_count.data(), L.rna_count_var.data(), K};
        }
        for (int i = 0; i < n; ++i) R.has_neighbour[i] = nbr[i] >= 0;
        return R;
    }

    // The table's first n nodes, as the diagnostics capture keeps them. Absent slots are initialised to canonical
    // values so reused per-thread arenas never leak prior-block floats into diagnostics.
    ReceivedStore prefix(int n, int K) const {
        const size_t sn = static_cast<size_t>(n);
        const size_t sk = static_cast<size_t>(K);
        const size_t nk = sn * sk;
        const double nan = std::numeric_limits<double>::quiet_NaN();
        ReceivedStore out;
        out.has_neighbour.assign(has_neighbour.begin(), has_neighbour.begin() + sn);
        out.has_composition.assign(has_composition.begin(), has_composition.begin() + sn);
        out.composition.assign(nk, 0.0);
        for (size_t i = 0; i < sn; ++i) {
            if (out.has_composition[i]) {
                std::copy_n(composition.data() + i * sk, sk, out.composition.data() + i * sk);
            }
        }
        for (int l = 0; l < 3; ++l) {
            const Lane& L = lanes[l];
            Lane& D = out.lanes[l];
            D.present.assign(L.present.begin(), L.present.begin() + sn);
            D.has_evidence.assign(sn, 0);
            D.profile.assign(nk, 0.0);
            D.count.assign(sn, 0.0);
            D.opportunity.assign(sn, 0.0);
            D.rna_count.assign(sn, nan);
            D.rna_count_var.assign(sn, nan);
            for (size_t i = 0; i < sn; ++i) {
                if (!D.present[i]) continue;
                std::copy_n(L.profile.data() + i * sk, sk, D.profile.data() + i * sk);
                D.count[i] = L.count[i];
                D.opportunity[i] = L.opportunity[i];
                D.has_evidence[i] = L.has_evidence[i];
                if (D.has_evidence[i]) {
                    D.rna_count[i] = L.rna_count[i];
                    D.rna_count_var[i] = L.rna_count_var[i];
                }
            }
        }
        return out;
    }
};

// The cube delivery (`CubeOut`'s arrays): one row per delivered AMBIG node, at most one per node.
struct CubeStore {
    std::vector<int64_t> slot;
    RowMatrix pos, neg;                                      // the two profiles, (d, K)
    std::vector<double> total, opportunity, rho;             // (d,)
    std::vector<uint8_t> has_pos, has_neg;

    CubeOut out(int n, int K) {
        const size_t nk = static_cast<size_t>(n) * K;
        grow(slot, n); grow(pos, nk); grow(neg, nk); grow(has_pos, n); grow(has_neg, n);
        for (auto* v : {&total, &opportunity, &rho}) grow(*v, n);
        return CubeOut{slot.data(), pos.data(), as_bool(has_pos), neg.data(), as_bool(has_neg), total.data(),
                       opportunity.data(), rho.data(), n};
    }

    // The first d rows, with absent strand profiles zeroed so reused per-thread arenas stay deterministic.
    CubeStore prefix(int d, int K) const {
        const size_t sd = static_cast<size_t>(d);
        const size_t sk = static_cast<size_t>(K);
        const size_t dk = sd * sk;
        CubeStore out;
        out.slot.assign(slot.begin(), slot.begin() + sd);
        out.total.assign(total.begin(), total.begin() + sd);
        out.opportunity.assign(opportunity.begin(), opportunity.begin() + sd);
        out.rho.assign(rho.begin(), rho.begin() + sd);
        out.has_pos.assign(has_pos.begin(), has_pos.begin() + sd);
        out.has_neg.assign(has_neg.begin(), has_neg.begin() + sd);
        out.pos.assign(dk, 0.0);
        out.neg.assign(dk, 0.0);
        for (size_t r = 0; r < sd; ++r) {
            if (out.has_pos[r]) std::copy_n(pos.data() + r * sk, sk, out.pos.data() + r * sk);
            if (out.has_neg[r]) std::copy_n(neg.data() + r * sk, sk, out.neg.data() + r * sk);
        }
        return out;
    }
};

}  // namespace transfer_kernel
