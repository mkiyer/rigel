"""The backbone of the calibration solve: the self-solve, two directional passes, one ψ solve and one write-back.

Each slot's unspliced fragment mass is deconvolved into ``(f_pos, f_neg, f_g)`` (sense RNA, antisense RNA, gDNA) over
the ``N E N E … N`` chain (``region_chain``). Every node states its own claim; a forward then a backward pass lets
each recipient receive what its neighbour sends; and each node is solved once from its own evidence, the two held
messages and the prior. The chain is a forest of linear paths, so this is exact belief propagation, not an iteration.

The sweep is one native call (``native.solve_blocks``, ``native/solve_kernel.cpp``). This module cuts the chain into
locus blocks, reduces the policy's library over the whole chain, hands the kernel the chain's arrays, the blocks and
the landscape's curve, and reads back the belief, ``has_composition`` and the assertions' counts. The kernel solves
the blocks on a thread pool and reduces only integer counts across them, so the answer is bit-identical at every
thread count.

What a message says belongs to a :mod:`~.messages` policy, built in the kernel; this module must not name what a
message is about. It owns the shape of the solve and two invariants no policy may break:

- every delivered row is one finite row per slot, which catches a NaN reaching ψ (counted per block by the kernel and
  judged in :class:`AssertionCounts`);
- the kernel sees only the two neighbour states: each destination's row is built from the source's claim and what the
  source holds, never from the destination's own belief (enforced by construction).

A terminal, a region that admits no RNA strand and so is structurally pure gDNA, receives nothing. Nothing crosses a
terminal, so the chain splits into independent loci there (``region_chain.locus_blocks``).

The solve gate (``solvable``): a slot is solved iff its signature admits at least one RNA strand and it has unspliced
mass. A slot with no admissible RNA strand is a locked object that keeps its initial belief: signature-binary
(all gDNA), or its strands' share at a departed lock. The emission gate, which messages a slot sends, is the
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
from .strand_balance import StrandBalance, strand_discriminability
from .signature import BIT_EXON_NEG, BIT_EXON_POS, RegionType, coarse_type_array
from .simplex_logodds import TILT_NODES, CubeRows, logodds_grid
from .region_chain import (
    BOUNDARY,
    REGION,
    RegionChain,
    RegionDeconv,
    locus_blocks,
    on_object_axis,
)

logger = logging.getLogger(__name__)

__all__ = [
    "AssertionCounts",
    "chain_boundary_deconv",
    "chain_region_deconv",
    "solve_chain",
]


#: the kernel's code for each policy name (`native/solve_kernel.cpp`): the silent policy runs no layer
POLICY_KERNEL = {"silent": POLICY_SILENT, "transfer": POLICY_TRANSFER}

#: the two assertions that run only where a channel was delivered — the kernel says per block whether it was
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
    policy,
    block_slots: int | None = None,
    n_threads: int = 1,
    diagnostics: SweepDiagnostics | None = None,
    atom: np.ndarray | None = None,
    atom_out: np.ndarray | None = None,
    tilt_cache=None,
    sj_flux: np.ndarray | None = None,
    base_belief: RegionBelief | None = None,
    changed_slots: np.ndarray | None = None,
) -> RegionBelief:
    """One forward-backward sweep over the chain; returns the resolved :class:`RegionBelief`.

    The chain breaks into loci at every terminal, and ``region_chain.locus_blocks`` merges consecutive loci into blocks
    of up to ``block_slots`` slots (``None``: the whole chain as one block). Each block is solved on its own slice of
    every input, reading one slot past its range where that slot is the terminal its last node receives from. Only the
    policy's library (``policy.library``, reduced once over the whole chain) crosses a block boundary, and ψ's read-out
    is chunk-exact (``simplex_logodds``), so the answer is the same for every ``block_slots``; the block size trades
    working set against per-block overhead.

    ``policy`` is the message policy (:mod:`~.messages`): a name the kernel switches on, a strand model and a library
    reduction. It has no default; ``calibrate`` installs the one the config names,
    :class:`~.messages.transfer.TransferPolicy` or :class:`~.messages.silent.SilentPolicy`.

    ``n_threads`` is the thread budget (``CalibrationConfig.n_threads``; 0 is every core).

    ``gdna_prior`` is the fitted landscape (``landscape.DensityLandscape``), or ``None`` for a prior-free solve in which
    ψ carries the Jeffreys reference measure alone on both arms. The prior-free pass only trains the population gDNA
    hyperprior, so it need not answer objects it cannot solve. The kernel reads the curve at every cell on each slot's
    own gDNA support (``region_geometry.region_gdna_geometry``).

    ``background`` is the intergenic regions' gDNA law (``gdna_density.BackgroundLaw``), or ``None``. When it is
    informative, every intron (a non-exon region that admits a strand) reads its own unspliced count against it, the
    intron abundance model: the row ``log((1 − ε)·NegBinom(f_g·C; rate·E, size) + ε/(C + 1))`` on the λ grid, ε the
    law's departure prior, joins ψ, its precision joins the intron's own composition evidence, and under the transfer
    policy it is the intron's own claim, beside its strand claim where it has one.

    ``strand`` is the library's strand balance (:class:`~.strand_balance.StrandBalance`): κ, and the spliced
    observations behind it, whose Bayes factor decides whether the strand channel is live.

    ``diagnostics``, a record instruments and tests pass, asks the kernel for its diagnostic arrays and is filled with
    them (:class:`~.diagnostics.SweepDiagnostics`); production passes none.

    ``atom`` is each slot's no-RNA atom, or ``None`` for a sweep with none: the log prior odds that the slot holds gDNA
    and nothing else, against the lattice's reference mass (``rna_presence.atom_log_odds``), ``−inf`` at a slot with no
    such hypothesis. Only the final solve reads it, as one more cell at ``f_g = 1``; the self-solve and the messages
    are the same with and without, so an atom can only move a slot toward gDNA. ``atom_out``, a ``float64[n_slots]``
    array of the caller's, is written at every solved slot with the atom's log posterior odds against the lattice
    (``−inf`` where the slot has none): the prior odds times the slot's Bayes factor for "no RNA". A slot the sweep
    does not solve is left as it was.

    ``tilt_cache`` is the calibration's :class:`~rigel.native.TiltCache`, or ``None``. A λ row's tilt integral reads the
    slot's counts, κ, the lattice and its delivered RNA level row, and none of what the refits change, so a slot whose
    inputs a previous sweep on this lattice kept bit for bit reads its rows back instead of integrating them again. The
    answer is the same bits with or without it.
    """
    if diagnostics is not None:
        check_diagnostic_size(chain.n_slots, n_grid)
    # A dead channel has constant likelihood, including at depth where even a small
    # sampling fluctuation in the fitted fraction would otherwise dominate the posterior.
    kappa = strand.channel_kappa
    disc = strand_discriminability(kappa, strand.n_observations)
    # the library: the policy's reductions over the whole chain, from observations and geometry alone; the only
    # information a message may carry across a locus boundary
    view = ChainView(
        **view_fields(chain, statics, geometry, slot_structure(chain, region_arrays)),
        strand_live=disc > 0.0,
    )
    library = policy.library(view)
    lam, _ = logodds_grid(int(n_grid), float(logodds_window))
    terminal = view.terminal
    use_partial = (
        base_belief is not None
        and changed_slots is not None
        and diagnostics is None
        and atom_out is None
    )
    if use_partial:
        changed_idx = np.flatnonzero(changed_slots)
        if changed_idx.size == 0:
            return base_belief
        n_slots = int(chain.n_slots)
        left_arr = np.asarray(chain.left, dtype=np.int64)
        cut = np.asarray(terminal, dtype=bool) | (left_arr < 0)
        cut[0] = True
        cuts = np.flatnonzero(cut)
        locus_ids = np.unique(np.searchsorted(cuts, changed_idx, side="right") - 1)
        starts = cuts[locus_ids]
        stops = np.where(locus_ids + 1 < cuts.size, cuts[np.minimum(locus_ids + 1, cuts.size - 1)], n_slots)
        changed_slot_total = int((stops - starts).sum())
        if changed_slot_total < int(0.75 * n_slots):
            ends = np.where((stops < n_slots) & (left_arr[np.minimum(stops, n_slots - 1)] >= 0), stops + 1, stops)
            blocks_arr = np.column_stack((starts, stops, ends)).astype(np.int64, copy=False)
            out = {
                k: np.ascontiguousarray(getattr(base_belief, k), dtype=np.float64).copy()
                for k in ("f_pos", "f_neg", "f_g", "var_gdna")
            }
            has_composition = np.ascontiguousarray(base_belief.has_composition, dtype=bool).copy()
            # Only pass tilt_cache if at least one changed locus has a both-strand slot, so
            # tilt_cache.rows_reused from the preceding full sweep isn't overwritten with 0.
            ambig = np.asarray(view.free_pos, dtype=bool) & np.asarray(view.free_neg, dtype=bool)
            ambig_prefix = np.zeros(n_slots + 1, dtype=np.int64)
            np.cumsum(ambig, out=ambig_prefix[1:])
            has_ambig = bool(np.any(ambig_prefix[stops] > ambig_prefix[starts]))
            res = solve_blocks(
                **_chain_arrays(view, terminal),
                belief_fpos=np.ascontiguousarray(belief.f_pos, np.float64),
                belief_fneg=np.ascontiguousarray(belief.f_neg, np.float64),
                belief_fg=np.ascontiguousarray(belief.f_g, np.float64),
                blocks=blocks_arr,
                kappa=kappa,
                disc=float(disc),
                lam=lam,
                n_tilt=int(TILT_NODES),
                policy=POLICY_KERNEL[policy.name],
                **_library_args(library),
                gdna=_landscape_curve(gdna_prior),
                background=None
                if background is None or not background.informative
                else (float(background.log_rate), float(background.size), float(background.departure)),
                out_fpos=out["f_pos"],
                out_fneg=out["f_neg"],
                out_fg=out["f_g"],
                out_var=out["var_gdna"],
                out_has_composition=has_composition,
                atom=None if atom is None else np.ascontiguousarray(atom, np.float64),
                out_atom=None,
                diagnostics=None,
                tilt_cache=tilt_cache if has_ambig else None,
                gdna_exon=_landscape_curve(getattr(gdna_prior, "exon_arm", None)),
                sj_flux=None if sj_flux is None else np.ascontiguousarray(sj_flux, np.float64),
                n_threads=int(n_threads),
            )
            n_owned = stops - starts
            delivered = {k: np.asarray(res[k], bool) for k in ("rows_delivered", "cube_delivered")}
            AssertionCounts.of_blocks(res["assertions"], res["counts"], delivered, n_owned)
            return RegionBelief(**out, has_composition=has_composition)
    blocks = locus_blocks(chain, terminal, block_slots)
    out = {
        k: np.ascontiguousarray(getattr(belief, k), dtype=np.float64).copy()
        for k in ("f_pos", "f_neg", "f_g", "var_gdna")
    }
    has_composition = np.zeros(int(chain.n_slots), dtype=bool)
    buffers = None if diagnostics is None else _diagnostic_buffers(chain.n_slots, lam.shape[0])
    res = solve_blocks(
        **_chain_arrays(view, terminal),
        belief_fpos=np.ascontiguousarray(belief.f_pos, np.float64),
        belief_fneg=np.ascontiguousarray(belief.f_neg, np.float64),
        belief_fg=np.ascontiguousarray(belief.f_g, np.float64),
        blocks=np.array([(b.start, b.stop, b.end) for b in blocks], np.int64).reshape(-1, 3),
        kappa=kappa,
        disc=float(disc),
        lam=lam,
        n_tilt=int(TILT_NODES),
        policy=POLICY_KERNEL[policy.name],
        **_library_args(library),
        gdna=_landscape_curve(gdna_prior),
        background=None
        if background is None or not background.informative
        else (float(background.log_rate), float(background.size), float(background.departure)),
        out_fpos=out["f_pos"],
        out_fneg=out["f_neg"],
        out_fg=out["f_g"],
        out_var=out["var_gdna"],
        out_has_composition=has_composition,
        atom=None if atom is None else np.ascontiguousarray(atom, np.float64),
        out_atom=atom_out,
        diagnostics=buffers,
        tilt_cache=tilt_cache,
        gdna_exon=_landscape_curve(getattr(gdna_prior, "exon_arm", None)),
        sj_flux=None if sj_flux is None else np.ascontiguousarray(sj_flux, np.float64),
        n_threads=int(n_threads),
    )
    if tilt_cache is not None:
        logger.debug(
            "calibration sweep: %d tilt rows read back, %d integrated and kept (%.0f MiB)",
            tilt_cache.rows_reused,
            tilt_cache.rows_computed,
            tilt_cache.nbytes / 2**20,
        )
    n_owned = np.array([b.stop - b.start for b in blocks], np.int64)
    n_unconv = int(res["tilt_unconverged"])
    if n_unconv > 0:
        logger.warning(
            "calibration sweep: %d tilt quadrature row(s) stopped before converging (split cap or panel width floor)",
            n_unconv,
        )
    delivered = {k: np.asarray(res[k], bool) for k in ("rows_delivered", "cube_delivered")}
    counts = AssertionCounts.of_blocks(res["assertions"], res["counts"], delivered, n_owned)
    if diagnostics is not None:
        _record_sweep(diagnostics, view, out, buffers, res, blocks, geometry, lam)
        diagnostics.backbone_assertions = counts
        diagnostics.policy_name = str(policy.name)
    return RegionBelief(**out, has_composition=has_composition)


def _library_args(library) -> dict:
    """The policy's library as the kernel takes it; the silent policy has none."""
    if library is None:
        return dict(rho_gdna=0.0, rho_rna=0.0, split_live=False)
    return dict(
        rho_gdna=float(library.rho_gdna),
        rho_rna=float(library.rho_rna),
        split_live=bool(library.split_live),
    )


def _landscape_curve(gdna_prior):
    """The landscape's curve ``(log_rho, logP)`` as the kernel takes it, or ``None`` for the prior-free solve."""
    if gdna_prior is None:
        return None
    return (
        np.ascontiguousarray(gdna_prior.log_rho, np.float64),
        np.ascontiguousarray(gdna_prior.logP, np.float64),
    )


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
    class, a policy input rather than a gate) and the signature's two exon bits, which tell a strand's intron from its
    exon inside an overlapping locus. The terminal is the view's own predicate (``ChainView.terminal``)."""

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
        "fg_loc": np.zeros(n),
        "tau_lam": np.zeros(n),
        "lam_rows": np.zeros((n, n_grid)),
    }


def _record_sweep(diagnostics: SweepDiagnostics, view, out, buffers, res, blocks, geometry, lam):
    """Fill the sweep's diagnostics record from the kernel's per-slot arrays and its per-block cube rows and received
    tables."""
    d = diagnostics
    d.fg_loc = buffers["fg_loc"]
    d.tau_lam = buffers["tau_lam"]
    d.f_g = out["f_g"].copy()
    d.free_pos = np.asarray(view.free_pos, bool)
    d.free_neg = np.asarray(view.free_neg, bool)
    d.solvable = (d.free_pos | d.free_neg) & (view.n_u > 0.0)
    d.count = np.asarray(view.unspliced_count, np.float64)
    d.mass_global, _ = region_gdna_geometry(geometry)
    d.lam_rows = buffers["lam_rows"] if np.asarray(res["rows_delivered"], bool).any() else None
    cubes = [
        _owned_cube_rows(cube, b, lam) for b, cube in zip(blocks, res["cubes"]) if cube is not None
    ]
    d.cube_rows = CubeRows.concat(cubes) if cubes else None
    received = [r for r in res["received"] if r is not None]
    d.from_left = _concat_received([r[0] for r in received]) if received else None
    d.from_right = _concat_received([r[1] for r in received]) if received else None


def _owned_cube_rows(cube, block, lam) -> CubeRows:
    """One block's cube rows at its own slots (not its read-ahead terminal), keyed to the chain."""
    slot, pos, has_pos, neg, has_neg, total, opportunity, rho = cube
    keep = np.asarray(slot) < (block.stop - block.start)
    return CubeRows(
        slot=np.asarray(slot)[keep] + block.start,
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
