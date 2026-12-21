// tilt_cache.h — one calibration's tilt integrals, kept across its sweeps.
//
// A λ row's tilt integral at a slot (`psi_kernel::gk7_integrate`) reads the slot's counts, κ, the lattice and the
// slot's delivered RNA level row, and nothing else: the fitted gDNA arm, the delivered composition
// row, an intron's abundance row and the no-RNA atom are added to the row after it. Calibration's refits on one
// lattice deliver each slot the same row, so they integrate the same rows again. The cache keeps each slot's inputs
// and the rows it has integrated; a later sweep reads a row back only where the slot's inputs equal the kept ones bit
// for bit, and integrates and keeps it otherwise. A sweep on another lattice, or another κ, empties it.
//
// Its storage is mapped in chunks per worker thread and unmapped whole when the cache is emptied or dropped, so the
// memory returns to the system (a worker's heap keeps what it frees).
#pragma once

#include <sys/mman.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <mutex>
#include <new>
#include <stdexcept>
#include <utility>
#include <vector>

#include "psi_kernel.h"

namespace tilt_cache {

namespace P = psi_kernel;

// A worker's chunk: at K ≈ 240 a slot's entry is about 13 KB, so a chunk holds about 1,200 slots and a sweep maps a few
// hundred at most, while a worker's last, partly used chunk costs at most this much.
constexpr size_t CHUNK_BYTES = size_t{16} << 20;

// A worker's mapped chunks: allocation bumps through the current chunk; nothing is freed until `release`.
class ChunkArena {
  public:
    ChunkArena() = default;
    ChunkArena(const ChunkArena&) = delete;
    ChunkArena& operator=(const ChunkArena&) = delete;
    ChunkArena(ChunkArena&& o) noexcept
        : chunks_(std::move(o.chunks_)), cur_(std::exchange(o.cur_, nullptr)), left_(std::exchange(o.left_, 0)),
          held_(std::exchange(o.held_, 0)) {}
    ~ChunkArena() { release(); }

    void* take(size_t bytes) {
        constexpr size_t ALIGN = alignof(std::max_align_t);
        bytes = (bytes + ALIGN - 1) / ALIGN * ALIGN;
        if (bytes > left_) {
            const size_t size = std::max(bytes, CHUNK_BYTES);
            // Grow the ownership table first. It can throw, and a mapping
            // without a table entry would be lost on allocation failure.
            chunks_.emplace_back(nullptr, size);
            void* p = mmap(nullptr, size, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            if (p == MAP_FAILED) {
                chunks_.pop_back();
                throw std::bad_alloc();
            }
            chunks_.back().first = p;
            cur_ = static_cast<char*>(p);
            left_ = size;
            held_ += size;
        }
        void* out = cur_;
        cur_ += bytes;
        left_ -= bytes;
        return out;
    }
    void release() {
        for (const auto& [p, size] : chunks_) munmap(p, size);
        chunks_.clear();
        cur_ = nullptr;
        left_ = 0;
        held_ = 0;
    }
    size_t held() const { return held_; }

  private:
    std::vector<std::pair<void*, size_t>> chunks_;
    char* cur_ = nullptr;
    size_t left_ = 0, held_ = 0;
};

// The scalar inputs a slot's tilt integrals read, kept beside its rows.
constexpr int N_SCALARS = 5;

// One slot's kept inputs and rows, laid out in one allocation: the header, then the profiles, then the rows.
struct Entry {
    double scalars[N_SCALARS];  // u_pos, u_neg, the row's total, opportunity and ρ_ref
    bool ap, an, has_pos, has_neg;
    double* pos;  // (K,) or nullptr
    double* neg;  // (K,) or nullptr
    P::RowStore rows;
};

inline void scalars_of(const P::SlotInputs& s, double out[N_SCALARS]) {
    const P::Delivered& r = *s.row;
    const double v[N_SCALARS] = {s.u_pos, s.u_neg, r.total, r.opportunity, r.rho_ref};
    std::memcpy(out, v, sizeof v);
}

// The same bits, NaN included (a NaN is kept as it came, so a bitwise comparison reads it as itself).
inline bool same_bits(const double* a, const double* b, int n) { return std::memcmp(a, b, sizeof(double) * n) == 0; }

class TiltCache {
  public:
    TiltCache() = default;
    TiltCache(const TiltCache&) = delete;
    TiltCache& operator=(const TiltCache&) = delete;

    // A second Python caller must not inspect or recycle live arenas while
    // the first is running without the GIL. Blocking here would risk deadlock
    // when that caller returns to Python.
    std::unique_lock<std::mutex> acquire() const {
        std::unique_lock<std::mutex> lock(mutex_, std::try_to_lock);
        if (!lock) throw std::runtime_error("TiltCache is in use by another sweep");
        return lock;
    }

    // Ready the cache for a sweep of n slots on `lam` (K points) and κ on T workers: a different lattice, κ or slot
    // count empties it first.
    void begin(const double* lam, int K, double kappa, int64_t n, int T) {
        const bool same_grid = K == K_ && std::memcmp(&kappa, &kappa_, sizeof kappa) == 0 &&
                               static_cast<int64_t>(by_slot_.size()) == n && same_bits(lam, lam_.data(), K);
        if (!same_grid) {
            reset();
            lam_.assign(lam, lam + K);
            K_ = K;
            kappa_ = kappa;
            by_slot_.assign(static_cast<size_t>(n), nullptr);
        }
        lam_ptr_ = lam;
        if (static_cast<int>(arenas_.size()) < T) arenas_.resize(static_cast<size_t>(T));
        reused_.assign(static_cast<size_t>(T), 0);
        computed_.assign(static_cast<size_t>(T), 0);
    }

    // Slot `at`'s rows for its inputs `s` on the sweep's lattice, read by the worker `tid` that owns the slot: the kept
    // rows if the inputs are the kept ones bit for bit, fresh rows otherwise. Each slot is owned by one block, so no
    // two workers touch one entry.
    P::RowStore* rows_for(int64_t at, const P::SlotInputs& s, int tid) {
        const P::Delivered& r = *s.row;
        const int K = K_;
        const bool grid_match = (r.u == lam_ptr_) || same_bits(r.u, lam_.data(), K);
        if (!grid_match) return nullptr;  // a row on another grid than the lattice: not kept
        double sc[N_SCALARS];
        scalars_of(s, sc);
        const bool hp = r.pos != nullptr, hn = r.neg != nullptr;
        Entry* e = by_slot_[static_cast<size_t>(at)];
        if (e != nullptr && same_bits(sc, e->scalars, N_SCALARS) && e->ap == s.ap && e->an == s.an &&
            e->has_pos == hp && e->has_neg == hn && (!hp || same_bits(r.pos, e->pos, K)) &&
            (!hn || same_bits(r.neg, e->neg, K))) {
            e->rows.tally = &reused_[static_cast<size_t>(tid)];
            e->rows.fresh = &computed_[static_cast<size_t>(tid)];
            return &e->rows;
        }
        if (e == nullptr || e->has_pos != hp || e->has_neg != hn) {
            // One aligned double array after the header, then two byte arrays.
            static_assert(alignof(Entry) >= alignof(double));
            const size_t n = static_cast<size_t>(K);
            const size_t values = (4u + hp + hn) * n;
            const size_t bytes = sizeof(Entry) + sizeof(double) * values + 2 * n;
            e = new (arenas_[static_cast<size_t>(tid)].take(bytes)) Entry{};
            auto* data = new (e + 1) double[values];
            e->pos = hp ? data : nullptr;
            e->neg = hn ? data + (hp ? n : 0) : nullptr;
            e->rows.val = data + values - 4 * n;
            e->rows.state = new (data + values) uint8_t[2 * n];
            e->rows.splits = e->rows.state + n;
            by_slot_[static_cast<size_t>(at)] = e;
        }
        std::memcpy(e->scalars, sc, sizeof sc);
        e->ap = s.ap;
        e->an = s.an;
        e->has_pos = hp;
        e->has_neg = hn;
        if (hp) std::memcpy(e->pos, r.pos, sizeof(double) * K);
        if (hn) std::memcpy(e->neg, r.neg, sizeof(double) * K);
        std::memset(e->rows.state, 0, static_cast<size_t>(K));
        e->rows.tally = &reused_[static_cast<size_t>(tid)];
        e->rows.fresh = &computed_[static_cast<size_t>(tid)];
        return &e->rows;
    }

    void clear() {
        const auto lock = acquire();
        reset();
    }

    int64_t rows_reused() const {
        const auto lock = acquire();
        return sum(reused_);
    }

    int64_t rows_computed() const {
        const auto lock = acquire();
        return sum(computed_);
    }

    size_t bytes() const {
        const auto lock = acquire();
        size_t b = 0;
        for (const auto& a : arenas_) b += a.held();
        return b;
    }

  private:
    mutable std::mutex mutex_;

    void reset() {
        for (auto& a : arenas_) a.release();
        std::fill(by_slot_.begin(), by_slot_.end(), nullptr);
        lam_.clear();
        lam_ptr_ = nullptr;
        K_ = 0;
        kappa_ = std::numeric_limits<double>::quiet_NaN();
    }

    static int64_t sum(const std::vector<int64_t>& v) {
        int64_t s = 0;
        for (int64_t x : v) s += x;
        return s;
    }
    std::vector<double> lam_;
    const double* lam_ptr_ = nullptr;
    int K_ = 0;
    double kappa_ = std::numeric_limits<double>::quiet_NaN();
    std::vector<Entry*> by_slot_;
    std::vector<ChunkArena> arenas_;
    std::vector<int64_t> reused_, computed_;  // per worker, this sweep's rows read back and integrated
};

}  // namespace tilt_cache
