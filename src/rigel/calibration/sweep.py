"""The backbone of the calibration solve: two directional passes, one ψ solve and one write-back.

Each slot's unspliced fragment mass is deconvolved into ``(f_pos, f_neg, f_g)`` (sense RNA, antisense RNA, gDNA) over
the ``N E N E … N`` chain (``region_chain``). Every node states its own claim; a forward then a backward pass lets
each recipient receive what its neighbour sends; and each node is solved once from its own evidence, the two held
messages and the prior. The chain is a forest of linear paths, so this is exact belief propagation, not an iteration.

The sweep is one native call (``native.solve_blocks``, ``native/solve_kernel.cpp``). This module cuts the chain into
locus blocks, reduces the policy's library over the whole chain, hands the kernel the chain's arrays, the blocks and
the landscape's curve, and reads back the belief, ``has_composition`` and the assertions' counts. The kernel solves
the blocks on a thread pool and reduces only integer counts across them, so the result is bit-identical at every
thread count.

The content of a message belongs to a :mod:`~.messages` policy, built in the kernel; this module must not name what a
message is about. It owns the shape of the solve and two invariants no policy may break:

- every delivered row is one finite row per slot, which catches a NaN reaching ψ (counted per block by the kernel and
  judged in :class:`AssertionCounts`);
- the kernel sees only the two neighbour states: each destination's row is built from the source's claim and what the
  source holds. The destination's own claim may set how far the row is doubted, and its belief is never read (enforced
  by construction).

A terminal, a region that admits no RNA strand and so is structurally pure gDNA, receives nothing. Nothing crosses a
terminal, so the chain splits into independent loci there (``region_chain.locus_blocks``).

The solve gate (``solvable``): a slot is solved iff its signature admits at least one RNA strand and it has unspliced
mass. A slot with no admissible RNA strand is a locked object that keeps its initial belief: signature-binary
(all gDNA), or the share that a departed lock keeps. The emission gate, which messages a slot sends, is the
policy's.

Gate: ``tests/calibration/test_sweep_backbone.py``.
"""

from __future__ import annotations

from dataclasses import dataclass
import logging

import numpy as np

from ..native import POLICY_SILENT, POLICY_TRANSFER, solve_blocks
from .diagnostics import SweepDiagnostics, check_diagnostic_size
from .messages import ChainView, view_fields
from .region_geometry import (
    RegionBelief,
    RegionGeometry,
    RegionStatics,
    region_gdna_geometry,
    slot_signature,
)
from .strand_balance import StrandBalance
from .signature import BIT_EXON_NEG, BIT_EXON_POS, RegionType, coarse_type_array
from .simplex_logodds import TILT_NODES, CubeRows, logodds_grid
from .region_chain import (
    BOUNDARY,
    REGION,
    RegionChain,
    locus_blocks,
    on_object_axis,
)

logger = logging.getLogger(__name__)

__all__ = [
    "AssertionCounts",
    "PreparedChain",
    "chain_boundary_deconv",
    "chain_region_deconv",
    "prepare_chain",
    "solve_chain",
]


#: the kernel's code for each policy name (`native/solve_kernel.cpp`): the silent policy runs no layer
POLICY_KERNEL = {"silent": POLICY_SILENT, "transfer": POLICY_TRANSFER}

#: the two assertions that run only where a channel was delivered — the kernel reports per block whether it was
_DELIVERED = {"lam_rows_finite": "rows_delivered", "cube_rows_finite": "cube_delivered"}


class AssertionCounts(dict):
    """How many slots violated each backbone assertion, published into the diagnostics capture.

    Each count carries the number of eligible slots beside it, because zero violations where the predicate can never
    fire is not evidence.
    """

    def note(self, name: str, violations: int, eligible: int) -> None:
        n_v, n_e = int(violations), int(eligible)
        self._add(name, n_v, n_e)
        if n_v:
            raise AssertionError(
                f"backbone assertion {name!r} violated at {n_v:,} of {n_e:,} eligible slots. "
                f"The policy may not do this — see rigel.calibration.sweep's module docstring for what "
                f"each assertion catches; never widen the predicate."
            )

    def _add(self, name: str, n_v: int, n_e: int) -> None:
        cur = self.get(name, {"violations": 0, "eligible": 0})
        self[name] = {"violations": cur["violations"] + n_v, "eligible": cur["eligible"] + n_e}

    @classmethod
    def of_blocks(cls, names, counts, delivered: dict, n_owned) -> "AssertionCounts":
        """The kernel's per-block ``(violations, eligible)`` summed over the chain, each assertion noted once (so a
        violation raises).

        An assertion runs only where its channel was delivered and is absent when no block delivered it. For the λ-row
        check, a block that delivered no rows counts its owned slots as eligible (zero rows are finite rows), so the
        published count does not depend on how the chain was cut.
        """
        out = cls()
        counts = np.asarray(counts, np.int64)
        n_owned = np.asarray(n_owned, np.int64)
        for a, name in enumerate(names):
            flag = _DELIVERED[name]
            if not delivered[flag].any():
                continue
            v, e = int(counts[:, a, 0].sum()), int(counts[:, a, 1].sum())
            if name == "lam_rows_finite":
                e += int(n_owned[~delivered[flag]].sum())
            out.note(name, v, e)
        return out


@dataclass(frozen=True, slots=True)
class PreparedChain:
    """What the sweeps of one calibration hand the kernel alike (:func:`prepare_chain`): the view a policy reads, the
    policy's library, the locus blocks as ``(start, stop, end)`` rows, the chain's arrays under the kernel's argument
    names, and which of a landscape's curves each slot is read by."""

    view: ChainView
    library: object
    blocks: np.ndarray
    arrays: dict
    curve: np.ndarray


def prepare_chain(
    chain: RegionChain,
    statics: RegionStatics,
    geometry: RegionGeometry,
    region_arrays,
    *,
    strand: StrandBalance,
    policy,
    block_slots: int | None,
) -> PreparedChain:
    """The chain as every sweep under one policy and one strand model reads it. No belief and no landscape is in it."""
    view = ChainView(
        **view_fields(chain, statics, geometry, slot_structure(chain, region_arrays)),
        strand_kept=strand.information,
    )
    terminal = view.terminal
    return PreparedChain(
        view=view,
        # the policy's reductions over the whole chain, from observations and geometry alone; the only information a
        # message may carry across a locus boundary
        library=policy.library(view),
        blocks=np.array(locus_blocks(chain, terminal, block_slots), np.int64).reshape(-1, 3),
        arrays=_chain_arrays(view, terminal),
        curve=_curve_of(view),
    )


def solve_chain(
    chain: RegionChain,
    statics: RegionStatics,
    geometry: RegionGeometry,
    belief: RegionBelief,
    region_arrays,
    *,
    strand: StrandBalance,
    n_grid: int,
    logodds_window: float,
    gdna_prior=None,
    background=None,
    splices=None,
    splice_weight: float = 1.0,
    policy,
    block_slots: int | None = None,
    n_threads: int = 1,
    diagnostics: SweepDiagnostics | None = None,
    requested: np.ndarray | None = None,
    atom: np.ndarray | None = None,
    atom_out: np.ndarray | None = None,
    tilt_cache=None,
    prepared: PreparedChain | None = None,
    overwrite_belief: bool = False,
) -> RegionBelief:
    """One forward-backward sweep over the chain; returns the resolved :class:`RegionBelief`.

    The chain breaks into loci at every terminal, and ``region_chain.locus_blocks`` merges consecutive loci into blocks
    of up to ``block_slots`` slots (``None``: the whole chain as one block). Each block is solved on its own slice of
    every input, reading one slot past its range where that slot is the terminal its last node receives from. Only the
    policy's library (``policy.library``, reduced once over the whole chain) crosses a block boundary, and ψ's read-out
    is chunk-exact (``simplex_logodds``), so the result is the same for every ``block_slots``; the block size trades
    working set against per-block overhead.

    ``policy`` is the message policy (:mod:`~.messages`): a name the kernel switches on, a strand model and a library
    reduction. It has no default; ``calibrate`` installs the one the config names,
    :class:`~.messages.transfer.TransferPolicy` or :class:`~.messages.silent.SilentPolicy`.

    ``n_threads`` is the thread budget (``CalibrationConfig.n_threads``; 0 is every core).

    ``gdna_prior`` is the fitted landscape (``landscape.DensityLandscape``), or ``None`` for a prior-free solve in which
    ψ carries the Jeffreys reference measure alone on both arms. The prior-free pass only trains the population gDNA
    hyperprior, so it need not give a composition for objects it cannot solve. The kernel reads the curve at every cell
    on each slot's own gDNA support (``region_geometry.region_gdna_geometry``), the exons by their own law
    (``DensityLandscape.curves``).

    ``background`` is the intergenic regions' gDNA law (``gdna_density.BackgroundLaw``), or ``None``. When it is
    informative, every intron (a non-exon region that admits a strand) reads its own unspliced count against it, the
    intron abundance model: the row ``log((1 − ε)·NegBinom(C; rate·E/f_g, size) + ε/(C + 1))`` on the λ grid, ε the
    law's departure prior, joins ψ, and under the transfer policy it is the intron's own claim, beside its strand claim
    where it has one.

    ``splices`` is the splice evidence (:func:`~.splice_evidence.splice_evidence`), or ``None``: per slot, the fragments
    that support RNA and the spliced ones that its unspliced ones predict. Its row joins ψ beside the delivered ones, and
    no message reads it. It bounds the slot's RNA and is no composition of its own (``has_composition``).
    ``splice_weight``, in ``[0, 1]``, is how far a missing splice counts against RNA, and how far the compositions that
    neighbours send an exon count there.

    ``strand`` is the library's strand law (:class:`~.strand_balance.StrandBalance`): κ, and how far one place's rate may
    lie from it.

    ``diagnostics``, a record instruments and tests pass, makes the kernel return its diagnostic arrays and is filled
    with them (:class:`~.diagnostics.SweepDiagnostics`); production passes none.

    ``requested`` marks the slots whose solution the caller reads, or is ``None``: every one. Of those the sweep solves
    the ones that admit a strand and hold a fragment, and of the messages it makes those that reach them. Any other slot
    keeps its ``belief``, and with ``requested`` given its ``has_composition`` records only that a locked slot has one,
    except under ``diagnostics``, which cover every slot. No slot's solution depends on which others are requested.

    ``atom`` is each slot's no-RNA atom, or ``None`` for a sweep with none: the log prior odds that the slot holds gDNA
    and nothing else, against the lattice's reference mass (``rna_presence.atom_log_odds``), ``−inf`` at a slot with no
    such hypothesis. Only ψ reads it, as one more cell at ``f_g = 1``; the messages are the same with and without, so
    an atom can only move a slot toward gDNA. ``atom_out``, a ``float64[n_slots]``
    array of the caller's, is written at every solved slot with the atom's log posterior odds against the lattice
    (``−inf`` where the slot has none): the prior odds times the slot's Bayes factor for "no RNA". A slot the sweep
    does not solve is left as it was.

    ``tilt_cache`` is the calibration's :class:`~rigel.native.TiltCache`, or ``None``. A λ row's tilt integral reads the
    slot's counts, the strand law, the lattice and its delivered RNA level row, and none of what the refits change, so a
    slot whose inputs a previous sweep on this lattice kept bit for bit reads its rows back instead of integrating them
    again. The result is the same bits with or without it.

    ``prepared`` is :func:`prepare_chain` of the same chain, strand model, policy and block size, which a caller of
    several sweeps works out once, or ``None``. ``overwrite_belief`` writes the result over ``belief``, for a caller with
    no more use for it; no sweep reads a belief, it only hands on the slots it does not solve.
    """
    if diagnostics is not None:
        check_diagnostic_size(chain.n_slots, n_grid)
    kappa = strand.rna_sense_frac
    if prepared is None:
        prepared = prepare_chain(
            chain,
            statics,
            geometry,
            region_arrays,
            strand=strand,
            policy=policy,
            block_slots=block_slots,
        )
    lam, _ = logodds_grid(int(n_grid), float(logodds_window))
    blocks = prepared.blocks
    out = {
        k: np.ascontiguousarray(getattr(belief, k), dtype=np.float64)
        for k in ("f_pos", "f_neg", "f_g", "var_gdna", "error_gdna")
    }
    if not overwrite_belief:
        out = {k: v.copy() for k, v in out.items()}
    has_composition, counted = (np.zeros(int(chain.n_slots), dtype=bool) for _ in range(2))
    buffers = None if diagnostics is None else _diagnostic_buffers(chain.n_slots, lam.shape[0])
    res = solve_blocks(
        **prepared.arrays,
        blocks=blocks,
        kappa=kappa,
        lam=lam,
        n_tilt=int(TILT_NODES),
        policy=POLICY_KERNEL[policy.name],
        **_library_args(prepared.library),
        # the landscape: its grid, its curves and which of them each slot is read by; none for the prior-free solve
        gdna=None
        if gdna_prior is None
        else (
            np.ascontiguousarray(gdna_prior.log_rho, np.float64),
            np.ascontiguousarray(gdna_prior.curves(), np.float64),
            prepared.curve,
        ),
        background=None
        if background is None or not background.informative
        else (float(background.log_rate), float(background.size), float(background.departure)),
        splices=None if splices is None else np.ascontiguousarray(splices, np.float64),
        splice_weight=float(splice_weight),
        out_fpos=out["f_pos"],
        out_fneg=out["f_neg"],
        out_fg=out["f_g"],
        out_var=out["var_gdna"],
        out_error=out["error_gdna"],
        out_has_composition=has_composition,
        out_counted=counted,
        atom=None if atom is None else np.ascontiguousarray(atom, np.float64),
        out_atom=atom_out,
        diagnostics=buffers,
        tilt_cache=tilt_cache,
        requested=None if requested is None else np.ascontiguousarray(requested, bool),
        spread=strand.spread,
        n_threads=int(n_threads),
    )
    if tilt_cache is not None:
        logger.debug(
            "calibration sweep: %d tilt rows read back, %d integrated and kept (%.0f MiB)",
            tilt_cache.rows_reused,
            tilt_cache.rows_computed,
            tilt_cache.nbytes / 2**20,
        )
    n_owned = blocks[:, 1] - blocks[:, 0]
    n_unconv = int(res["tilt_unconverged"])
    if n_unconv > 0:
        logger.warning(
            "calibration sweep: %d tilt quadrature row(s) stopped before converging (split cap or panel width floor)",
            n_unconv,
        )
    delivered = {k: np.asarray(res[k], bool) for k in ("rows_delivered", "cube_delivered")}
    counts = AssertionCounts.of_blocks(res["assertions"], res["counts"], delivered, n_owned)
    if diagnostics is not None:
        _record_sweep(diagnostics, prepared.view, out, buffers, res, blocks, geometry, lam)
        diagnostics.backbone_assertions = counts
        diagnostics.policy_name = str(policy.name)
    return RegionBelief(**out, has_composition=has_composition, counted=counted)


def _library_args(library) -> dict:
    """The policy's library as the kernel takes it; the silent policy has none."""
    if library is None:
        return dict(rho_gdna=0.0, rho_rna=0.0, split_kept=0.0)
    return dict(
        rho_gdna=float(library.rho_gdna),
        rho_rna=float(library.rho_rna),
        split_kept=float(library.split_kept),
    )


def _curve_of(view: ChainView) -> np.ndarray:
    """``uint8[n_slots]``: which of a landscape's curves (``DensityLandscape.curves``) each slot is read by."""
    exon = np.asarray(view.is_exon_region, bool)
    boundary = np.flatnonzero(np.asarray(view.is_boundary, bool))
    beside = [exon[np.asarray(side, np.int64)[boundary]] for side in (view.left, view.right)]
    curve = exon.astype(np.uint8)
    curve[boundary] = np.where(beside[0] & beside[1], 1, np.where(beside[0] | beside[1], 2, 0))
    return curve


def _chain_arrays(view: ChainView, terminal) -> dict:
    """The chain's arrays under the kernel's argument names, each C-contiguous in the kernel's dtype: the view's
    observations and geometry, and the terminal bits."""

    def f64(a):
        return np.ascontiguousarray(a, np.float64)

    def bits(a):
        return np.ascontiguousarray(a, bool)

    return dict(
        is_boundary=bits(view.is_boundary),
        is_exon=bits(view.is_exon_region),
        free_pos=bits(view.free_pos),
        free_neg=bits(view.free_neg),
        exon_pos=bits(view.exon_pos),
        exon_neg=bits(view.exon_neg),
        terminal=bits(terminal),
        left=np.ascontiguousarray(view.left, np.int64),
        right=np.ascontiguousarray(view.right, np.int64),
        flags=np.ascontiguousarray(view.boundary_flags, np.uint16),
        cnt=f64(view.unspliced_count),
        spliced=f64(view.spliced_count),
        sj_count=f64(view.sj_count),
        sj_count_lo=f64(view.sj_count_lo),
        sj_count_hi=f64(view.sj_count_hi),
        route_rate_lo=f64(view.route_rate_lo),
        route_rate_hi=f64(view.route_rate_hi),
        eff_gdna=f64(view.eff_gdna),
        eff_rna=f64(view.eff_rna),
    )


@dataclass(frozen=True, slots=True)
class SlotStructure:
    """The per-slot structural classes, from the signature: the exon region (the splice-in message's destination
    class, a policy input rather than a gate) and the signature's two exon bits, which distinguish a strand's intron from
    its exon inside an overlapping locus. The terminal is the view's own predicate (``ChainView.terminal``)."""

    is_exon_region: np.ndarray
    exon_pos: np.ndarray
    exon_neg: np.ndarray


def slot_structure(chain, region_arrays) -> SlotStructure:
    """The structural classes from each slot's signature; a boundary slot's signature is 0, so it is none of them."""
    sig = slot_signature(chain, region_arrays.signature)
    return SlotStructure(
        is_exon_region=coarse_type_array(sig) == RegionType.EXON,
        exon_pos=(sig & BIT_EXON_POS) > 0,
        exon_neg=(sig & BIT_EXON_NEG) > 0,
    )


def _diagnostic_buffers(n: int, n_grid: int) -> dict:
    """The per-slot arrays the kernel's diagnostics mode fills."""
    return {
        "own_evidence": np.zeros(n, dtype=bool),
        "lam_rows": np.zeros((n, n_grid)),
    }


def _record_sweep(diagnostics: SweepDiagnostics, view, out, buffers, res, blocks, geometry, lam):
    """Fill the sweep's diagnostics record from the kernel's per-slot arrays and its per-block cube rows and received
    tables."""
    d = diagnostics
    d.own_evidence = buffers["own_evidence"]
    d.f_g = out["f_g"].copy()
    d.free_pos = np.asarray(view.free_pos, bool)
    d.free_neg = np.asarray(view.free_neg, bool)
    d.solvable = (d.free_pos | d.free_neg) & (view.n_u > 0.0)
    d.count = np.asarray(view.unspliced_count, np.float64)
    d.mass_global, _ = region_gdna_geometry(geometry)
    d.lam_rows = buffers["lam_rows"] if np.asarray(res["rows_delivered"], bool).any() else None
    cubes = [
        _owned_cube_rows(cube, int(start), int(stop), lam)
        for (start, stop, _), cube in zip(blocks, res["cubes"])
        if cube is not None
    ]
    d.cube_rows = CubeRows.concat(cubes) if cubes else None
    received = [r for r in res["received"] if r is not None]
    d.from_left = _concat_received([r[0] for r in received]) if received else None
    d.from_right = _concat_received([r[1] for r in received]) if received else None


def _owned_cube_rows(cube, start: int, stop: int, lam) -> CubeRows:
    """One block's cube rows at its own slots (not its read-ahead terminal), keyed to the chain."""
    slot, pos, has_pos, neg, has_neg, total, opportunity, rho = cube
    keep = np.asarray(slot) < stop - start
    return CubeRows(
        slot=np.asarray(slot)[keep] + start,
        profile_pos=np.asarray(pos)[keep],
        has_pos=np.asarray(has_pos)[keep],
        profile_neg=np.asarray(neg)[keep],
        has_neg=np.asarray(has_neg)[keep],
        u=lam,
        total=np.asarray(total)[keep],
        opportunity=np.asarray(opportunity)[keep],
        rho_ref=np.asarray(rho)[keep],
    )


def _concat_received(parts: list) -> dict:
    """The blocks' received tables as the chain's: each array concatenated over the blocks' owned slots in block order
    (a dict of arrays, its lanes dicts of arrays)."""
    out = {}
    for name, first in parts[0].items():
        if isinstance(first, dict):
            out[name] = _concat_received([p[name] for p in parts])
        else:
            out[name] = np.concatenate([np.asarray(p[name]) for p in parts], axis=0)
    return out


# ──────────────────────────────────────────────────────────────────────────────────────────────────────
# The output contract: the chain belief projected back onto the two payload axes for ``CalibrationResult``,
# ``priors`` and ``derive``. Not part of the solve.
# ──────────────────────────────────────────────────────────────────────────────────────────────────────


@dataclass(frozen=True, slots=True)
class RegionDeconv:
    """What the solve made of each object on one axis: the composition ``(f_pos, f_neg, f_g)`` of its unspliced count,
    which sums to 1, and the fragments that makes of each kind."""

    gdna_frac: np.ndarray
    rna_pos_frac: np.ndarray
    rna_neg_frac: np.ndarray
    gdna_mass: np.ndarray
    rna_mass: np.ndarray  # the spliced fragments counted in


def chain_region_deconv(chain: RegionChain, belief: RegionBelief, substrate) -> RegionDeconv:
    """Project the chain belief's region slots onto the region axis as a :class:`RegionDeconv`.

    The RNA mass has no spliced term: the accumulator credits ``region_contained`` only when the fragment used no sj,
    so a contained fragment is unspliced by construction.
    """
    count = substrate.region_contained.total_count.astype(np.float64)
    f_g, f_pos, f_neg = (
        on_object_axis(chain, f, REGION, count.shape[0])
        for f in (belief.f_g, belief.f_pos, belief.f_neg)
    )
    return RegionDeconv(
        gdna_mass=f_g * count,
        rna_mass=(1.0 - f_g) * count,
        gdna_frac=f_g,
        rna_pos_frac=f_pos,
        rna_neg_frac=f_neg,
    )


def chain_boundary_deconv(chain: RegionChain, belief: RegionBelief, substrate) -> RegionDeconv:
    """Project the chain belief's boundary slots onto the contiguous-boundary axis as a :class:`RegionDeconv`.

    One result per boundary, not a ``(left, right)`` pair of per-region halves: splitting a boundary's flux onto its
    flanks only for ``priors`` to pool them again is a no-op that invites a lost factor of 2.

    The RNA mass includes the boundary's spliced crossings (``boundary_spliced``), which are RNA whatever the unspliced
    mixture resolves to, since gDNA cannot be spliced. ψ solves the full simplex at every slot (the population set
    depends on the ``free_*`` bits, never on the slot's kind), so a boundary carries a per-strand RNA split like a
    region.
    """
    unspliced = substrate.boundary_unspliced.total_count.astype(np.float64)
    spliced = substrate.boundary_spliced.total_count.astype(np.float64)
    f_g, f_pos, f_neg = (
        on_object_axis(chain, f, BOUNDARY, unspliced.shape[0])
        for f in (belief.f_g, belief.f_pos, belief.f_neg)
    )
    return RegionDeconv(
        gdna_mass=f_g * unspliced,
        rna_mass=(1.0 - f_g) * unspliced + spliced,
        gdna_frac=f_g,
        rna_pos_frac=f_pos,
        rna_neg_frac=f_neg,
    )
