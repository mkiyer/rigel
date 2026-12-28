"""The per-slot composition solve ψ on the ``(λ, θ)`` grid, one solve for every slot class; layer 3.

The magnitude coordinate is the gDNA-vs-RNA log-odds ``λ = logit(f_g) = log ρ_g − log ρ_rna``, gridded on a fixed
``[−L, L]`` window and read out as ``f_g = σ(λ)``: log-odds spans the decades of ρ_g and resolves both vertices,
which a linear lattice cannot. The integrand is ``strand + gDNA arm + RNA arm + the λ-factor rows``. Each arm carries
the Jeffreys reference ``+½·log f`` on its own fraction (the kernel's ``JEFFREYS_REF``), and the gDNA arm adds the
fitted landscape's log-rate prior when there is one. The reference is derived two ways: Jeffreys for a Poisson rate
(``I(ρ) ∝ 1/ρ`` ⇒ ``p(ρ) ∝ ρ^(−½)``, which is ``+½·log f`` as a log-rate density), and the Berger–Bernardo reference
with ``f_g`` of interest, whose marginal is Beta(½,½). It must always be written: a bare uniform-λ grid is Beta(0,0),
improper at both vertices. On an unstranded library the strand term is flat and the posterior is this reference.

The facts that shape the solve:

1. The composition is a two-group split, gDNA against total RNA, with the per-strand tilt ``τ`` a nuisance. Each
   ``logP`` is a density in log-rate, so its conversion ``−log ρ`` cancels ``log σ'(λ)`` exactly; no Jacobian is
   written.
2. The tilt is gridded as ``θ = arcsin(τ)``. The reference's tilt conditional is ``(1−τ²)^{−½}`` (``f_g`` and ``τ``
   are information-orthogonal), and ``|dτ/dθ| = cos θ`` cancels it, so the reference is
   ``½·log f_g + ½·log(1−f_g)`` for every slot class, with no endpoint singularity.
3. At fixed λ the strand term is the binomial in τ, a θ peak narrowing as ``n^{−½}``. When no RNA level row is
   delivered, ψ places ``TILT_NODES`` uniform θ nodes across each ``(slot, λ)``'s own strand window and weights them
   by the trapezoid rule (``compute_tilt_window`` / ``strand_tilt_row`` in ``psi_kernel.h``). When a :class:`CubeRows`
   delivered RNA level row is present, ψ integrates the joint strand + delivered integrand in singularity-cancelling
   half-domain coordinates ``x = √(1 ± τ)`` via an exact-knot two-pointer merge, an exact Difference-of-Convex upper
   bound (``dc_upper_bound``), and adaptive embedded 3/7-point Gauss–Kronrod quadrature (``gk7_integrate``);
   ``TILT_NODES`` then governs only the column count of ``psi_cube``'s moment-preserving reduction.
4. A both-strand slot's tilt hypotheses are {pure +, pure −, mixed} at equal reference weight (the tilt atom): ψ
   carries two columns at ``τ = ±1`` beside the continuum, whose weights carry ``−log π``. A held RNA level on one
   strand (a :class:`CubeRows` profile) counts against the other strand's atom as far as the profile goes.

ψ never reads the spliced mass: RNA that splices at a sj jumps it rather than crossing it, so the unspliced mass is
gDNA plus RNA unspliced there, disjoint from the spliced channel. The solver is native (``native/psi_kernel.h``,
within ``native.solve_blocks``), one slot at a time on its own cube: a single-strand slot is the one-column case, and a
both-strand slot marginalises the tilt over its θ nodes and the two atoms. Structurally RNA-free slots never reach
it. The read-out lays a mesh that starts at the λ lattice and is halved wherever it would misread the posterior, and takes
the no-RNA odds from that mesh's integral. Transferred evidence keeps the lattice.

Gate: ``tests/calibration/test_vertex_reference.py``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.special import expit

from ..config import CONSTANTS
from ..native import transfer_rows

# The solve's public surface, read by sweep and diagnostics; landscape also reads the tile helper ``block_rows``.
__all__ = [
    "CubeRows",
    "logodds_grid",
]


def block_rows(cells_per_row: int, itemsize: int) -> int:
    return max(
        1, CONSTANTS.resources.solve_block_bytes // max(1, int(cells_per_row) * int(itemsize))
    )


# The window L bounds f_g to [σ(−L), σ(L)], [4.5e-5, 1−4.5e-5] at L = 10: the widest f_g the grid can represent.
# Without a fitted prior ψ is proper (both arms carry JEFFREYS_REF) and the result does not depend on L; an improper ψ
# would let L set the prior strength. With a fitted landscape the low end can bind: ψ reads the curve at
# log rho = log f_c + log M − log E, and on a gDNA-poor library σ(−L) can sit above the density the prior points at.
# `landscape.required_logodds_window` derives the window that demand needs.
def logodds_grid(n_grid: int, L: float):
    """The fixed log-odds lattice: ``λ`` uniform on ``[−L, L]`` (``K = n_grid`` points, ascending) and
    the matching ``f_g = σ(λ)`` (also ascending). Returns ``(lam, fg)``, each length ``K``."""
    lam = np.linspace(-float(L), float(L), int(n_grid))
    return lam, expit(lam)


@dataclass(frozen=True)
class CubeRows:
    """The RNA level lanes' delivery at a block's both-strand slots, one row per delivered slot.

    Each row holds, per strand, the held level profile over ``u = log(ρ/ρ_ref)`` on the solve grid with its presence
    bit, plus the slot's total, its RNA opportunity and the lanes' reference density (shared by both strands); ``u``
    is the one grid every row is on. ψ reads a row at its own θ nodes: at each ``(λ, θ)`` the strand share
    ``f_s = (1 − f_g)(1 ± τ)/2`` implies the density ``f_s·n/a_r``, at which the profile is read, so nothing is
    interpolated in θ. The map is monotone in each share, so a one-sided profile arrives as a wall in the cube. Built
    by the policy's solve (``native/transfer_kernel.h``), read by the ψ solve it hands them to, and recorded for the
    diagnostics.
    """

    slot: np.ndarray  # (d,) int64 — the block's slot each row belongs to
    profile_pos: np.ndarray  # (d, K)
    has_pos: np.ndarray  # (d,) bool
    profile_neg: np.ndarray  # (d, K)
    has_neg: np.ndarray  # (d,) bool
    u: np.ndarray  # (K,)
    total: np.ndarray  # (d,)
    opportunity: np.ndarray  # (d,)
    rho_ref: np.ndarray  # (d,)

    #: the per-row arrays, in field order
    PER_ROW = (
        "slot",
        "profile_pos",
        "has_pos",
        "profile_neg",
        "has_neg",
        "total",
        "opportunity",
        "rho_ref",
    )

    @classmethod
    def concat(cls, parts: list) -> CubeRows:
        return cls(
            **{f: np.concatenate([getattr(q, f) for q in parts]) for f in cls.PER_ROW}, u=parts[0].u
        )


# The θ window's truncation, in nats: outside the window the strand term lies more than ``T`` below its peak, a factor
# below ``ε₆₄`` at ``T = −log ε₆₄``: the kernel's own constant (``psi_kernel.h``).
_T_NATS = float(transfer_rows.T_NATS)

# The node count that resolves the strand-only peak inside its window. For a Gaussian peak of width ``σ_θ`` the window
# is ``2√(2T)·σ_θ`` wide and the trapezoid rule's error at spacing ``h`` is ``2·e^{−2π²(σ_θ/h)²}``, below ``e^{−T}``
# once ``h ≤ σ_θ·π√2/√T``, so ``K_t − 1 ≥ 2T/π``. The binomial strand term is that Gaussian to leading order in the
# count, and its window is found on the term itself. Governs strand-only rows (and ``psi_cube``'s column count);
# delivered rows use exact-knot adaptive G3-K7 quadrature (`gk7_integrate` in `psi_kernel.h`).
TILT_NODES = int(np.ceil(2.0 * _T_NATS / np.pi)) + 1
