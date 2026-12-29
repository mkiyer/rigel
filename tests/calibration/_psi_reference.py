"""Readable statements of ψ's pieces that the tests recompute with: the oracles, not a second solver.

ψ is native (`native/psi_kernel.h`); the readers at the end of this module call it through its test bindings:
`psi_solve`, which solves a slot as the sweep does, with every option the kernel takes, and its pieces `psi_cube`,
`psi_marginal`, `gdna_arm`, `read_posterior` and `compose`. The tests that hold it to its derivations need those
derivations written once in numpy: the three-component binomial strand term and its two-component special case (the
collapse `test_strand_likelihood_reference.py` checks), the two Jeffreys arms, the delivered row's map onto the cube, a
log-sum-exp, and the delivery table stated by hand. Nothing here asserts and nothing in `src/` reads it.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy.special import log_expit, logsumexp, ndtri, xlogy

from rigel.calibration.simplex_logodds import (
    TILT_NODES,
    CubeRows,
    logodds_grid,
)
from rigel._solve_impl.testing import compose as psi_compose
from rigel._solve_impl.testing import gdna_arm as psi_gdna_arm
from rigel._solve_impl.testing import psi_cube as psi_cube_native
from rigel._solve_impl.testing import psi_marginal as psi_marginal_native
from rigel._solve_impl.testing import psi_solve as psi_solve_native
from rigel._solve_impl.testing import read_posterior as psi_read_posterior

#: the kernel's `STRAND_PROB_EDGE`: a strand probability is held this far inside (0, 1) before its log
STRAND_PROB_EDGE = 1.0e-15


def strand_loglik_mixture(u_pos, n, f_g, f_pos, f_neg, kappa):
    """The three-component gDNA / RNA₊ / RNA₋ strand log-likelihood of the + column count ``u_pos`` among ``n``: the
    binomial at ``p = ½·f_g + κ·f₊ + (1−κ)·f₋``, its coefficient left out (it does not depend on the composition).
    Broadcasts."""
    p = np.clip(
        0.5 * f_g + kappa * f_pos + (1.0 - kappa) * f_neg, STRAND_PROB_EDGE, 1.0 - STRAND_PROB_EDGE
    )
    return xlogy(u_pos, p) + xlogy(n - u_pos, 1.0 - p)


def strand_loglik(
    gdna_frac: np.ndarray, sense: float, antisense: float, rna_sense_frac: float
) -> np.ndarray:
    """The two-component gDNA/RNA strand log-likelihood of one region over a ``gdna_frac`` grid: the special case ψ's
    three-component term (`strand_loglik_mixture`, the kernel's `strand_term`) collapses onto when one RNA strand is
    dead; `test_strand_likelihood_reference.py` checks the collapse.

    Of ``N = sense + antisense`` unspliced fragments, a fraction ``gdna_frac`` are gDNA (oriented-sense rate ½) and ``1
    − gdna_frac`` RNA (oriented-sense rate ``rna_sense_frac``). The binomial, its coefficient left out::

        p = ½·gdna_frac + rna_sense_frac·(1 − gdna_frac)
        loglik(gdna_frac) = sense·log p + antisense·log(1 − p)
    """
    # Fully elementwise in (sense, antisense, gdna_frac), so it broadcasts: scalar (sense, antisense)
    # with a 1-D grid returns one region's curve; column (sense, antisense) of shape (K, 1) with a row
    # grid of shape (1, n_grid) returns the whole (K, n_grid) batch at once.
    p = np.clip(
        0.5 * gdna_frac + rna_sense_frac * (1.0 - gdna_frac),
        STRAND_PROB_EDGE,
        1.0 - STRAND_PROB_EDGE,
    )
    return xlogy(sense, p) + xlogy(antisense, 1.0 - p)


def jeffreys_arms(lam, c_g: float = 0.5, c_r: float = 0.5):
    """The two reference arms over the λ grid, ``c_g·log f_g + c_r·log(1 − f_g)``. ``½`` and ``½`` is ψ's
    `JEFFREYS_REF`; other exponents are the tests' ablations, delivered to ψ as the difference from the reference on the
    λ-row channel (the arms are additive, so an exponent change is a row)."""
    lam = np.asarray(lam, np.float64)
    return c_g * log_expit(lam) + c_r * log_expit(-lam)


def row_at(row, fg, tau):
    """One delivered row (a record with ``profile_pos``, ``profile_neg``, ``u``, ``total``, ``opportunity``,
    ``rho_ref``) evaluated over ψ's cells: at each ``(λ, θ)`` the strand's share ``f_s = (1 − f_g)(1 ± τ)/2`` implies
    the density ``f_s·n/a_r``, and the held profile is read at ``log(ρ_s/ρ_ref)``; the strands' rows add (the kernel's
    map). ``fg`` is ``(K,)``; ``tau`` ``(K_t,)`` or ``(K, K_t)``."""
    fg = np.asarray(fg, np.float64)
    tau = np.asarray(tau, np.float64)
    if tau.ndim == 1:
        tau = tau[None, :]
    f_act = (1.0 - fg)[:, None]
    out = np.zeros(np.broadcast_shapes(f_act.shape, tau.shape))
    scale = float(row.total) / float(row.opportunity)
    for prof, sign in ((row.profile_pos, 1.0), (row.profile_neg, -1.0)):
        if prof is None:
            continue
        prof = np.asarray(prof, np.float64)
        with np.errstate(divide="ignore"):
            u_s = np.log(f_act * (1.0 + sign * tau) / 2.0 * scale) - np.log(float(row.rho_ref))
        out += np.interp(u_s, np.asarray(row.u, np.float64), prof, left=prof[0], right=prof[-1])
    return out


def lse(a, axis, keepdims=False):
    """log Σ exp along ``axis``; an all-``−∞`` slice gives ``−∞``."""
    return logsumexp(np.asarray(a, np.float64), axis=axis, keepdims=keepdims)


def blank_rows(d: int, u) -> CubeRows:
    """``d`` rows on the grid ``u`` with nothing delivered."""
    u = np.ascontiguousarray(u, np.float64)
    profile, held, number = np.zeros((d, u.size)), np.zeros(d, bool), np.zeros(d)
    return CubeRows(
        slot=np.zeros(d, np.int64), profile_pos=profile, has_pos=held, profile_neg=profile.copy(),
        has_neg=held.copy(), u=u, total=number, opportunity=number.copy(), rho_ref=number.copy(),
    )  # fmt: skip


def kernel_args(rows: CubeRows) -> dict:
    """The table as ψ's kernel takes it, by argument name."""
    return dict(
        cube_slot=rows.slot, cube_pos=rows.profile_pos, cube_has_pos=rows.has_pos, cube_neg=rows.profile_neg,
        cube_has_neg=rows.has_neg, cube_u=rows.u, cube_total=rows.total, cube_opportunity=rows.opportunity,
        cube_rho=rows.rho_ref,
    )  # fmt: skip


def cube_rows_of(rows: dict, u) -> CubeRows:
    """A `CubeRows` table from ``{slot: (profile_pos | None, profile_neg | None, total, opportunity, rho_ref)}`` on the
    grid ``u``: how a test states a delivery by hand."""
    u = np.asarray(u, np.float64)
    slots = sorted(rows)
    t = blank_rows(len(slots), u)
    for r, k in enumerate(slots):
        pos, neg, total, opportunity, rho_ref = rows[k]
        t.slot[r] = k
        if pos is not None:
            t.profile_pos[r] = pos
            t.has_pos[r] = True
        if neg is not None:
            t.profile_neg[r] = neg
            t.has_neg[r] = True
        t.total[r], t.opportunity[r], t.rho_ref[r] = total, opportunity, rho_ref
    return t


class Row:
    """One delivered row as a record, for `row_at`: what a test reads out of a `CubeRows` table."""

    def __init__(self, table: CubeRows, r: int):
        self.profile_pos = table.profile_pos[r] if table.has_pos[r] else None
        self.profile_neg = table.profile_neg[r] if table.has_neg[r] else None
        self.u = table.u
        self.total, self.opportunity, self.rho_ref = (
            table.total[r],
            table.opportunity[r],
            table.rho_ref[r],
        )


def row_record(profile_pos, profile_neg, u, total, opportunity, rho_ref) -> Row:
    """One delivered row stated by hand, for `row_at`."""
    return Row(cube_rows_of({0: (profile_pos, profile_neg, total, opportunity, rho_ref)}, u), 0)


# ── the kernel's own ψ, with every option it takes ──────────────────────────────────────────────


def _cube_args(cube_rows, u) -> dict:
    """The delivered rows as ψ's kernel takes them — the table's arrays, or an empty table's on this grid."""
    if cube_rows is None:
        return kernel_args(blank_rows(0, u))
    if cube_rows.u.shape != u.shape or not np.array_equal(cube_rows.u, u):
        raise ValueError("the delivered rows are not on the solve grid")
    return kernel_args(cube_rows)


def _prior(rows, K: int):
    """A per-slot ``(m, K)`` log-prior row array on the solve grid as the kernel reads it, or ``None``."""
    if rows is None:
        return None
    rows = np.ascontiguousarray(rows, np.float64)
    if rows.ndim != 2 or rows.shape[1] != K:
        raise ValueError(
            f"a ψ prior must be (m, K) on the solve grid; got {rows.shape} for K = {K}"
        )
    return rows


def _arm(gdna_prior, gdna_support, m: int):
    """The fitted gDNA arm as the kernel takes it, ``(log_rho, logP, mass, eff)``, or ``None`` for the reference alone.

    ``(log_rho, logP)`` is the landscape's curve, a density in log-rate, and ``(mass, eff)`` the per-slot support it
    is read on; ψ evaluates it at each cell's ``log ρ_c = log f_g + log M − log E``, ends held constant.
    """
    if gdna_prior is None:
        if gdna_support is not None:
            raise ValueError(
                "a gDNA support without a curve: the arm is the curve read on the support"
            )
        return None
    if gdna_support is None:
        raise ValueError("the fitted gDNA arm needs its per-slot support (mass, eff) to be read on")
    log_rho, logP = (np.ascontiguousarray(a, np.float64) for a in gdna_prior)
    mass, eff = (np.ascontiguousarray(a, np.float64) for a in gdna_support)
    if log_rho.ndim != 1 or log_rho.shape != logP.shape or log_rho.shape[0] < 1:
        raise ValueError("the gDNA arm's curve must be two (G,) arrays")
    if mass.shape != (m,) or eff.shape != (m,):
        raise ValueError(
            f"the gDNA arm's support must be (mass, eff) of shape ({m},); got {mass.shape} and {eff.shape}"
        )
    return log_rho, logP, mass, eff


class Solved(NamedTuple):
    """What ψ makes of each slot: the composition of its unspliced fragments, and the variance and the error of
    ``log f_g``. All five are 0 at a slot that admits no RNA or holds nothing, which is not solved."""

    gdna_frac: np.ndarray
    rna_pos_frac: np.ndarray
    rna_neg_frac: np.ndarray
    gdna_frac_var: np.ndarray
    gdna_frac_error: np.ndarray


def psi_solve(
    u_pos,
    u_neg,
    allow_pos,
    allow_neg,
    *,
    kappa,
    n_grid,
    L: float,
    gdna_prior=None,
    gdna_support=None,
    row_logprior=None,
    cube_rows=None,
    n_tilt: int | None = None,
    tilt_cache=None,
    spread: float = 0.0,
) -> Solved:
    """Each slot solved on its own, on ψ's reference and whatever is handed to it.

    ``gdna_prior`` is the landscape's curve ``(log_rho, logP)`` and ``gdna_support`` the per-slot ``(mass, eff)`` it is
    read on (`_arm`). ``row_logprior`` is the policy's delivered composition rows, ``(m, K)`` on the λ grid;
    ``cube_rows`` is the RNA level lanes' delivery (`CubeRows`). ``n_tilt`` defaults to ``TILT_NODES``. ``tilt_cache`` is
    the ``TiltCache`` to read tilt integrals from and keep them in, and ``spread`` the standard deviation of a place's
    split.
    """
    u_pos = np.ascontiguousarray(u_pos, np.float64)
    m = u_pos.shape[0]
    lam, _fg = logodds_grid(int(n_grid), L)
    out = np.zeros((m, 5))
    psi_solve_native(
        u_pos=u_pos,
        u_neg=np.ascontiguousarray(u_neg, np.float64),
        allow_pos=np.ascontiguousarray(allow_pos, bool),
        allow_neg=np.ascontiguousarray(allow_neg, bool),
        kappa=float(kappa),
        lam=lam,
        gdna=_arm(gdna_prior, gdna_support, m),
        row_logprior=_prior(row_logprior, lam.shape[0]),
        **_cube_args(cube_rows, lam),
        n_tilt=int(TILT_NODES if n_tilt is None else n_tilt),
        out=out,
        tilt_cache=tilt_cache,
        spread=float(spread),
    )
    return Solved(*out.T)


# ── the kernel's own ψ pieces, read through its test bindings (`native/testing/solve.cpp`) ────────


def gdna_arm(log_rho, logP, lam, mass, eff):
    """The fitted gDNA arm as an ``(m, K)`` matrix, the kernel's own construction (`gdna_arm`): the curve ``(log_rho,
    logP)`` read at ``log σ(λ) + log M − log E`` for every slot and cell."""
    lam = np.ascontiguousarray(lam, np.float64)
    mass = np.ascontiguousarray(mass, np.float64)
    out = np.zeros((mass.shape[0], lam.shape[0]))
    psi_gdna_arm(
        np.ascontiguousarray(log_rho, np.float64),
        np.ascontiguousarray(logP, np.float64),
        lam,
        mass,
        np.ascontiguousarray(eff, np.float64),
        out,
    )
    return out


def psi_cube(
    u_pos,
    u_neg,
    allow_pos,
    allow_neg,
    *,
    kappa,
    lam,
    ambig: bool,
    gdna_prior=None,
    gdna_support=None,
    row_logprior=None,
    cube_rows=None,
    n_tilt: int | None = None,
):
    """ψ itself over the ``(λ, θ)`` cube for ``m`` slots of one class: the strand term, the two Jeffreys arms
    (``JEFFREYS_REF``), the fitted gDNA arm (the curve ``gdna_prior`` read on ``gdna_support`` at each cell's density),
    the delivered composition rows added per cell, the delivered cube rows, and the θ quadrature's log-weights, as ``(m,
    K, C)`` in float64, with the two strand-fraction grids it was evaluated on, ``(f_pos, f_neg)``, and the tilt ``tau``
    they were built from.

    A single-strand call (``ambig=False``) has one column, the tilt of each slot's live strand (``τ = ±1``) and no
    weight. An AMBIG call places ``n_tilt`` θ nodes (``TILT_NODES`` by derivation) across each slot's strand term for
    the mixed hypothesis and appends the two pure hypotheses as the columns ``τ = +1, −1`` (the three at equal reference
    weight, a delivered level on a strand ruling the other strand's atom out). The solve reaches the same marginal without
    laying the cube out (`psi_marginal`); `test_psi_tilt.py` holds the two to one another.
    """
    lam = np.ascontiguousarray(lam, np.float64)
    K = lam.shape[0]
    u_pos = np.ascontiguousarray(u_pos, np.float64)
    u_neg = np.ascontiguousarray(u_neg, np.float64)
    ap, an = np.ascontiguousarray(allow_pos, bool), np.ascontiguousarray(allow_neg, bool)
    n_tilt = int(TILT_NODES if n_tilt is None else n_tilt)
    m, C = u_pos.shape[0], (n_tilt + 2 if ambig else 1)
    psi, f_pos, f_neg, tau = (np.zeros((m, K, C)) for _ in range(4))
    psi_cube_native(
        u_pos=u_pos,
        u_neg=u_neg,
        allow_pos=ap,
        allow_neg=an,
        kappa=float(kappa),
        lam=lam,
        gdna=_arm(gdna_prior, gdna_support, m),
        row_logprior=_prior(row_logprior, K),
        **_cube_args(cube_rows, lam),
        n_tilt=n_tilt,
        ambig=bool(ambig),
        out_psi=psi,
        out_fpos=f_pos,
        out_fneg=f_neg,
        out_tau=tau,
    )
    return psi, f_pos, f_neg, tau


def psi_marginal(
    u_pos,
    u_neg,
    allow_pos,
    allow_neg,
    *,
    kappa,
    lam,
    gdna_prior=None,
    gdna_support=None,
    row_logprior=None,
    cube_rows=None,
    n_tilt: int | None = None,
):
    """The θ-marginal the solve integrates, at the nodes ``lam`` (the kernel's ``marginalize``): ``(log_mass, f_pos,
    f_neg)``, each ``(m, K)``, the log of the marginal and the RNA's mean share on each strand given λ. Where the solve
    skips the node as negligible, ``log_mass`` is an upper bound and both shares are 0."""
    lam = np.ascontiguousarray(lam, np.float64)
    u_pos = np.ascontiguousarray(u_pos, np.float64)
    m, K = u_pos.shape[0], lam.shape[0]
    out = np.zeros((m, K, 3))
    psi_marginal_native(
        u_pos=u_pos,
        u_neg=np.ascontiguousarray(u_neg, np.float64),
        allow_pos=np.ascontiguousarray(allow_pos, bool),
        allow_neg=np.ascontiguousarray(allow_neg, bool),
        kappa=float(kappa),
        lam=lam,
        gdna=_arm(gdna_prior, gdna_support, m),
        row_logprior=_prior(row_logprior, K),
        **_cube_args(cube_rows, lam),
        n_tilt=int(TILT_NODES if n_tilt is None else n_tilt),
        out=out,
    )
    return out[..., 0], out[..., 1], out[..., 2]


#: The central parts of a posterior that say how surely ``log f_g`` is known: the first gives its variance, the second its
#: error.
CENTRAL_95, MIDDLE_HALF = 0.95, 0.5


def ends(part):
    """The two quantiles between which a central ``part`` lies."""
    return np.array([0.5 - 0.5 * part, 0.5 + 0.5 * part])


def central_spread(lower, upper, part):
    """The standard deviation of the normal whose central ``part`` ends at these."""
    return (upper - lower) / (2.0 * ndtri(0.5 + 0.5 * part))


def read_posterior(log_density, lam):
    """The kernel's read-out of posteriors given at the λ nodes ``lam``, ``(m, K)`` log densities: per row the median of
    ``f_g`` (the median is equivariant, which is why ``f_g`` is a median and not a mean), and the variance and the
    error (:func:`central_spread`) of its log. Between two nodes a posterior is the exponential that joins them. No node
    is added."""
    log_density = np.ascontiguousarray(log_density, np.float64)
    fg, var, error = np.zeros((3, log_density.shape[0]))
    psi_read_posterior(log_density, np.ascontiguousarray(lam, np.float64), fg, var, error)
    return fg, var, error


def compose(f_g, w_pos, allow_pos, allow_neg):
    """ψ's composition as the map from its two parameters, ``f_g`` (the level, a median) and ``w_pos`` (the + strand's
    share of the RNA), onto the simplex: ``f_pos = (1 − f_g)·w``, ``f_neg = (1 − f_g)·(1 − w)``, so closure is
    structural. The share is clamped to ``[0, 1]`` and restricted to the admissible strands (a single-strand slot's
    whole RNA sits on its live strand whatever the share says; a slot with neither strand has no RNA to place). Returns
    ``(f_pos, f_neg)``."""
    f_g = np.ascontiguousarray(f_g, np.float64)
    ap, an = np.ascontiguousarray(allow_pos, bool), np.ascontiguousarray(allow_neg, bool)
    f_pos, f_neg = np.zeros(f_g.shape[0]), np.zeros(f_g.shape[0])
    psi_compose(f_g, np.ascontiguousarray(w_pos, np.float64), ap, an, f_pos, f_neg)
    return f_pos, f_neg
