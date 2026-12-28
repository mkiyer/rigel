"""The backbone's two assertions, and the contract that keeps the shipped policy the shipped policy.

The two: every node ends the two passes holding one message from each neighbour it has; and every delivered row is one
row per slot on the solve grid and finite. The kernel counts them per block (`native/solve_kernel.cpp`) and the backbone
judges (`sweep.AssertionCounts`). Each assertion has a matching test that hands the backbone exactly that defect and
asserts it refuses. The pass's order and sides, the two states a node can hold from a side and the terminal rule are
read off the kernel's received tables on hand-built chains through the test harness (`_transfer_harness`). Byte-identity
against the shipped solver per condition needs a real chain and a BAM, so it is ``scripts/design/rename_identity.py``'s
job, not this module's.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from rigel._solve_impl import testing as R
from rigel.calibration import sweep as SW
from rigel.calibration.diagnostics import SweepDiagnostics
from rigel.calibration.messages import ChainView
from _transfer_harness import (
    FORWARD,
    Faces,
    LevelLane,
    Prepared,
    Received,
    RowTable,
    _lane_prepared,
    _native_passes,
    norm,
)


N = 8
K = 60


def _ctx(*, free_pos=None, free_neg=None) -> ChainView:
    """A minimal chain view: a chain of N slots, ``N E N E …``, every side linked. Only the fields the
    assertions and the passes read need to be real."""
    ones = np.ones(N)
    fp = np.ones(N, bool) if free_pos is None else np.asarray(free_pos, bool)
    fn = np.zeros(N, bool) if free_neg is None else np.asarray(free_neg, bool)
    return ChainView(
        eff_gdna=ones * 200.0,
        eff_rna=ones * 200.0,
        sj_count=np.zeros((N, 2)),
        sj_count_lo=np.zeros((N, 2)),
        sj_count_hi=np.zeros((N, 2)),
        route_rate_lo=np.zeros((N, 2)),
        route_rate_hi=np.zeros((N, 2)),
        unspliced_count=np.ones((N, 2)) * 5.0,
        spliced_count=np.zeros((N, 2)),
        left=np.arange(-1, N - 1),
        right=np.append(np.arange(1, N), -1),
        is_boundary=np.arange(N) % 2 == 1,
        is_exon_region=np.zeros(N, bool),
        free_pos=fp,
        free_neg=fn,
        exon_pos=np.zeros(N, bool),
        exon_neg=np.zeros(N, bool),
        boundary_flags=np.zeros(N, np.uint16),
    )


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# Assertion 1, the two phases: every node holds a message from each neighbour it has; a real hop must arrive; a missing
# neighbour is not a missing message; the passes run in chain order and read one side each.
# ══════════════════════════════════════════════════════════════════════════════════════════════════════


def _echo_lane(u):
    """A gDNA lane on a chain of empty nodes, each holding its own lower-sided level with flux evidence naming itself.
    An empty node forwards what it holds and emits the intersection of its own level and the held one with its own
    evidence, and an empty recipient does not re-price, so after a pass the count a node holds names the node it received
    from, making the pass's order and sides observable."""
    own = RowTable(N, u.shape[0])
    evidence = RowTable(N, 2)
    for i in range(N):
        own[i] = np.where(u < -5.0 + 0.5 * i, -50.0, 0.0)
        evidence[i] = np.array([float(i), 1.0])
    return LevelLane(
        "gdna",
        u,
        u,
        0.5,
        np.zeros(N),
        np.ones(N),
        np.ones(N, bool),
        own,
        np.ones((N, 2), bool),
        flux_evidence=evidence,
    )


def _echo(ctx, terminal=None):
    """The two passes of the echo lane on the chain view's links; ``terminal`` marks the nodes that receive
    nothing. Returns ``(from_left, from_right)``."""
    u = np.linspace(-10.0, 10.0, K)
    prepared = _lane_prepared(_echo_lane(u), ctx.left, ctx.right)
    order = np.arange(N, dtype=np.int64)
    term = np.zeros(N, bool) if terminal is None else np.asarray(terminal, bool)
    tables = []
    for nbr, seq, backward in ((ctx.left, order, False), (ctx.right, order[::-1], True)):
        nbr = np.asarray(nbr, np.int64)
        received = Received.empty(N, K)
        received.has_neighbour[seq] = nbr[seq] >= 0
        prepared.run_pass(received, seq, nbr, term, backward=backward)
        tables.append(received)
    return tuple(tables)


def test_an_empty_table_is_the_two_states_and_nothing_received():
    """`Received.empty`: no neighbour anywhere, nothing present, nothing received. The two states the table expresses, no
    neighbour and no message, partition the nodes that received nothing, and a written level is present with or without
    the strand split's evidence but is never a composition."""
    t = Received.empty(N, 7)
    assert t.composition.shape == (N, 7) and t.level_gdna.profile.shape == (N, 7)
    assert not t.has_neighbour.any() and not t.has_composition.any() and not t.has_message.any()
    assert np.array_equal(t.no_neighbour, ~t.has_neighbour) and not t.no_message.any()
    t.has_neighbour[1:] = True
    assert (
        np.array_equal(t.no_message, t.has_neighbour) and not (t.no_message & t.no_neighbour).any()
    )
    t.level_rna_pos.write(3, np.zeros(7), 5.0, 100.0)
    t.level_gdna.write(4, np.zeros(7), 6.0, 200.0, 2.0, 8.0)
    assert t.level_rna_pos.present[3] and not t.level_rna_pos.has_evidence[3]
    assert t.level_gdna.present[4] and t.level_gdna.has_evidence[4]
    assert (t.level_gdna.count[4], t.level_gdna.opportunity[4]) == (6.0, 200.0)
    assert (
        t.has_message[3]
        and t.has_message[4]
        and not t.no_message[3]
        and not t.has_composition.any()
    )
    assert np.array_equal(t.has_level, t.has_message)
    for lane in Received.LANES:
        one = Received.empty(2, 3)
        getattr(one, lane).write(1, np.zeros(3), 1.0, 1.0)
        assert one.has_message[1] and not one.has_message[0], (
            f"a table with only {lane} read as nothing received"
        )


def test_every_node_holds_what_each_neighbour_sent_and_an_open_side_is_no_neighbour():
    """After the two passes every interior node holds one level naming its low neighbour and one naming its high.
    ``has_neighbour`` is exactly the chain's links, so the chain's two end nodes read no neighbour on the open side
    (which is not a missing message), and a level that arrived is not a composition."""
    ctx = _ctx()
    left, right = np.asarray(ctx.left), np.asarray(ctx.right)
    fl, br = _echo(ctx)
    assert np.array_equal(fl.has_neighbour, left >= 0) and np.array_equal(
        br.has_neighbour, right >= 0
    )
    assert np.array_equal(fl.level_gdna.present, left >= 0)
    assert np.array_equal(br.level_gdna.present, right >= 0)
    assert np.array_equal(fl.level_gdna.count[left >= 0], left[left >= 0].astype(float))
    assert np.array_equal(br.level_gdna.count[right >= 0], right[right >= 0].astype(float))
    assert fl.no_neighbour.sum() == 1 and br.no_neighbour.sum() == 1, "one open side each"
    assert not fl.no_message.any() and not br.no_message.any(), "every real hop carried a level"
    assert not fl.has_composition.any() and not br.has_composition.any(), (
        "a level is not a composition"
    )


def test_the_passes_run_in_chain_order_and_read_one_side_each():
    """The forward pass visits low→high reading each node's low neighbour, and the backward pass the mirror, so what a
    source holds from its far side is written before it sends. On a chain of forward faces with a distinct
    own claim at every node, the composition a node holds from the left is its low neighbour's claim fused with what
    that neighbour held (the recursion down the chain), read under the premise of one hop, and from the right the mirror.
    A pass out of order, or reading the wrong side, would fail the recursion at the first interior node.
    """
    ctx = _ctx()
    lam = np.linspace(-10.0, 10.0, K)
    left, right = np.asarray(ctx.left, np.int64), np.asarray(ctx.right, np.int64)
    own = RowTable(N, K)
    for i in range(N):
        own[i] = norm(-0.5 * ((lam - (-6.0 + 1.6 * i)) / 0.4) ** 2)
    faces = Faces(lam, left, right)
    faces.kind[left >= 0, 0] = FORWARD
    faces.kind[right >= 0, 1] = FORWARD
    prepared = Prepared.hand_built(own, faces, {}, np.ones(N, bool), np.zeros(N, bool))
    fl, br = _native_passes(prepared, ctx)
    want_l, want_r = [None] * N, [None] * N
    for i in range(1, N):
        s = i - 1
        want_l[i] = R.premise_row(norm(own[s] if want_l[s] is None else own[s] + want_l[s]))
    for i in range(N - 2, -1, -1):
        s = i + 1
        want_r[i] = R.premise_row(norm(own[s] if want_r[s] is None else own[s] + want_r[s]))
    for i in range(N):
        assert fl.has_composition[i] == (want_l[i] is not None)
        assert br.has_composition[i] == (want_r[i] is not None)
        if want_l[i] is not None:
            np.testing.assert_allclose(fl.composition[i], want_l[i], atol=1e-12)
        if want_r[i] is not None:
            np.testing.assert_allclose(br.composition[i], want_r[i], atol=1e-12)
    assert not fl.has_level.any() and not br.has_level.any(), "a FORWARD face carries no level"


def test_a_policy_that_sends_nothing_leaves_every_node_with_a_neighbour_without_a_message():
    """A pass through tables carrying no rule and no lane writes nothing, so every node holds no message from that side (a
    neighbour and nothing present), distinguishable from the open side of the chain."""
    ctx = _ctx()
    lam = np.linspace(-10.0, 10.0, K)
    no_delivery = Prepared.hand_built(
        RowTable(N, K), Faces(lam, ctx.left, ctx.right), {}, np.ones(N, bool), np.zeros(N, bool)
    )
    for t in _native_passes(no_delivery, ctx):
        assert np.array_equal(t.no_message, t.has_neighbour) and t.no_message.sum() == N - 1
        assert np.array_equal(t.no_neighbour, ~t.has_neighbour) and t.no_neighbour.sum() == 1
        assert not t.has_message.any()


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# Assertion 2: every delivered row is finite (one row per slot on the solve grid is structural: the kernel's rows are
# the grid's), counted per block by the kernel and judged by the backbone.
# ══════════════════════════════════════════════════════════════════════════════════════════════════════

_NAMES = ("lam_rows_finite", "cube_rows_finite")


def _counts(per_block, rows_delivered, cube_delivered, n_owned):
    """`AssertionCounts.of_blocks` on hand-written per-block counts ``{name: [(violations, eligible), …]}``."""
    B = len(n_owned)
    arr = np.zeros((B, len(_NAMES), 2), np.int64)
    for a, name in enumerate(_NAMES):
        for b, pair in enumerate(per_block.get(name, [(0, 0)] * B)):
            arr[b, a] = pair
    delivered = {
        "rows_delivered": np.asarray(rows_delivered, bool),
        "cube_delivered": np.asarray(cube_delivered, bool),
    }
    return SW.AssertionCounts.of_blocks(list(_NAMES), arr, delivered, np.asarray(n_owned))


def test_a_non_finite_delivered_row_is_counted_and_refused():
    """The λ-row channel: finite rows are counted eligible; a non-finite row is counted and raises; and the check is
    absent from the report when no block delivered rows."""
    ok = _counts({"lam_rows_finite": [(0, 5), (0, 3)]}, [True, True], [False, False], [5, 3])
    assert ok["lam_rows_finite"] == {"violations": 0, "eligible": 8}
    assert "cube_rows_finite" not in ok
    with pytest.raises(AssertionError, match="lam_rows_finite"):
        _counts({"lam_rows_finite": [(0, 5), (1, 3)]}, [True, True], [False, False], [5, 3])
    no_delivery = _counts({}, [False, False], [False, False], [5, 3])
    assert "lam_rows_finite" not in no_delivery and "cube_rows_finite" not in no_delivery


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# The contract: what keeps the shipped policy the shipped policy.
# ══════════════════════════════════════════════════════════════════════════════════════════════════════


def test_the_message_policy_is_a_config_decision_and_defaults_to_transfer():
    """The message policy is the tool's largest behaviour switch, so it must be an explicit decision, never a function
    default an edit could change: the config names it (``message_policy``, ``"transfer"``), ``calibrate`` reads it, and
    both the shipped policy and the silent floor (``"silent"``) are reachable from the one call site."""
    import importlib
    import inspect

    from rigel.config import CalibrationConfig  # noqa: PLC0415

    # the package re-exports the function under the module's name, so ``import … as`` would bind the function and this
    # test would read one function's body; the module is what reads the switch
    _c = importlib.import_module("rigel.calibration.calibrate")
    assert CalibrationConfig().message_policy == "transfer"
    src = inspect.getsource(_c)
    assert "config.message_policy" in src, (
        "calibrate no longer reads the switch — whichever policy it now hard-codes, setting the config option "
        "has no effect."
    )
    assert "TransferPolicy(" in src and "SilentPolicy()" in src, (
        "both arms must be reachable from the one call site; a switch with one arm is not a switch."
    )


def test_full_diagnostics_refused_before_building_a_genome():
    from types import SimpleNamespace

    from rigel.calibration.calibrate import calibrate
    from rigel.calibration.diagnostics import CalibrationDiagnostics
    from rigel.config import CalibrationConfig

    # No actual genome arrays. The diagnostic budget must be checked first.
    genome = SimpleNamespace(n_regions=2_000_000, n_boundaries=1_999_999)
    with pytest.raises(ValueError, match="3,999,999 slots.*smaller reference panel"):
        calibrate(
            None,
            genome,
            None,
            None,
            None,
            CalibrationConfig(),
            sj=None,
            boundary_flags=None,
            diagnostics=CalibrationDiagnostics(),
        )


def test_diagnostics_bound_the_actual_sweep_grid(sweep_inputs, monkeypatch):
    from _constants import replaced

    import rigel.calibration.diagnostics as diag
    from rigel.calibration.messages.silent import SilentPolicy

    cells = 16
    monkeypatch.setattr(
        diag, "CONSTANTS", replaced(diag.CONSTANTS, "resources.diagnostic_max_cells", cells)
    )
    diag.check_diagnostic_size(4, 4)
    with pytest.raises(ValueError, match="limit 16 cells"):
        diag.check_diagnostic_size(4, 5)
    args = sweep_inputs["args"]
    kw = dict(sweep_inputs["kw"], policy=SilentPolicy())
    with pytest.raises(ValueError, match="omit diagnostics"):
        SW.solve_chain(*args, **kw, diagnostics=SweepDiagnostics())
    # The solve itself never requests the dense record.
    SW.solve_chain(*args, **kw)


def test_solve_chain_takes_its_policy_by_name_and_the_silent_policy_sends_nothing(sweep_inputs):
    """``solve_chain`` has no policy default: the silent policy is chosen by name, like the shipped transfer policy, and
    ``SilentPolicy`` is the floor every policy is judged against (win on unstranded data, minimal harm on stranded data,
    never pooled). The kernel runs no layer for it: the capture of a sweep under it names the silent policy and holds no
    received table and no delivered row."""
    import inspect

    from rigel.calibration.messages.silent import SilentPolicy

    assert inspect.signature(SW.solve_chain).parameters["policy"].default is inspect.Parameter.empty
    assert SW.POLICY_KERNEL["silent"] == 0
    cap = SweepDiagnostics()
    kw = dict(
        sweep_inputs["kw"], splices=None
    )  # their row is no message, and is recorded with those delivered
    out = SW.solve_chain(*sweep_inputs["args"], **kw, policy=SilentPolicy(), diagnostics=cap)
    assert cap.policy_name == "silent" and cap.from_left is None and cap.lam_rows is None
    assert out.has_composition is not None and "lam_rows_finite" not in cap.backbone_assertions


def test_the_kernel_refuses_a_policy_code_it_does_not_know(sweep_inputs, monkeypatch):
    """The kernel switches on the policy code, so a code it does not know is refused rather than run as one it does."""
    from rigel.calibration.messages.silent import SilentPolicy

    monkeypatch.setitem(SW.POLICY_KERNEL, "silent", max(SW.POLICY_KERNEL.values()) + 1)
    with pytest.raises(ValueError, match="unknown policy code"):
        SW.solve_chain(*sweep_inputs["args"], **sweep_inputs["kw"], policy=SilentPolicy())


#: The message-composition concepts that belong to a policy, never to the backbone, spelled as an identifier would carry
#: them: identifiers are read lower-cased, so a word with a capital or a space could never match one.
_POLICY_CONCEPTS = (
    "splice_in",
    "reframe",
    "pin",
    "enrichment",
    "splice_out",
    "flank",
    "damp",
    "mismatch",
    "level",
    "lane",
)


def _identifiers(source: str) -> set[str]:
    """Every name, argument and attribute a module's source spells, lower-cased: its identifiers from the AST, not its
    text, since a text search would match a docstring naming a word to state that it is absent."""
    import ast

    ident: set[str] = set()
    for region in ast.walk(ast.parse(source)):
        for attr in ("id", "name", "arg", "attr"):
            v = getattr(region, attr, None)
            if isinstance(v, str):
                ident.add(v.lower())
    return ident


def _leaked(source: str) -> dict[str, list[str]]:
    """The policy concepts, and hybrid capture, that *source*'s identifiers carry."""
    ident = _identifiers(source)
    leaked = {w: sorted(i for i in ident if w in i) for w in (*_POLICY_CONCEPTS, "capture")}
    return {w: hits for w, hits in leaked.items() if hits}


def test_the_backbone_does_not_know_what_a_message_is_about():
    """The backbone owns the shape of the solve and the two assertions; every message-composition choice belongs to a
    policy. If one of these concepts appeared in ``sweep.py``, an operator would have leaked into the backbone.

    Hybrid capture appears nowhere either: the instruments' record is named ``diagnostics``, never ``capture``.
    """
    import inspect

    leaked = _leaked(inspect.getsource(SW))
    assert not leaked, (
        f"policy concepts or hybrid capture leaked into the backbone's identifiers: {leaked}"
    )


@pytest.mark.parametrize("word", _POLICY_CONCEPTS + ("capture",))
def test_every_banned_concept_is_seen_where_it_is_planted(word):
    """Each banned word must be able to match an identifier; a word spelled as no identifier can be (a capital, a
    space) passes every source, the backbone's included."""
    planted = f"def {word}_rate(x):\n    return x\n"
    assert word in _leaked(planted), planted


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# The cube channel (the both-stranded locus): a row per delivered AMBIG slot, final solve only
# ══════════════════════════════════════════════════════════════════════════════════════════════════════


def test_the_cube_channel_is_counted_where_a_cube_was_delivered():
    """The cube rows' finiteness is counted over the delivered rows at a block's owned slots: absent from the report
    when no block delivered a cube, a non-finite profile refused. The kernel's solve writes a cube row only at an AMBIG
    node (`transfer_kernel.h`), so a cube at a single-strand slot cannot be built."""
    ok = _counts({"cube_rows_finite": [(0, 2), (0, 0)]}, [True, True], [True, False], [5, 3])
    assert ok["cube_rows_finite"] == {"violations": 0, "eligible": 2}
    with pytest.raises(AssertionError, match="cube_rows_finite"):
        _counts({"cube_rows_finite": [(1, 2), (0, 0)]}, [True, True], [True, False], [5, 3])


def test_the_solvers_cube_is_inert_when_absent_and_walls_the_tilt_when_present():
    """`psi_solve(cube_rows=...)`: an empty table moves nothing; a wall against low ``f_+`` at one AMBIG slot raises
    that slot's ``f_pos`` and leaves every other slot byte-identical."""
    from _psi_reference import blank_rows, cube_rows_of, psi_solve

    m, K_ = 4, 40
    u_pos = np.array([50.0, 50.0, 50.0, 50.0])
    u_neg = np.array([50.0, 50.0, 50.0, 50.0])
    ap = np.ones(m, bool)
    an = np.array([True, True, False, True])
    kw = dict(kappa=0.99, n_grid=K_, L=10.0)
    base = psi_solve(u_pos, u_neg, ap, an, **kw)
    u = np.linspace(-10.0, 10.0, K_)
    again = psi_solve(u_pos, u_neg, ap, an, cube_rows=blank_rows(0, u), **kw)
    assert np.array_equal(again.gdna_frac, base.gdna_frac)
    assert np.array_equal(again.rna_pos_frac, base.rna_pos_frac)
    # "at least 30 % RNA+": a wall below the density that share implies, n = 100, a_r = 100, ρ_ref = 1
    floor = np.where(u < np.log(0.3), -50.0, 0.0)
    wall = cube_rows_of({1: (floor, None, 100.0, 100.0, 1.0)}, u)
    walled = psi_solve(u_pos, u_neg, ap, an, cube_rows=wall, **kw)
    assert walled.rna_pos_frac[1] > base.rna_pos_frac[1] + 0.05
    for i in (0, 2, 3):
        assert (
            walled.gdna_frac[i] == base.gdna_frac[i]
            and walled.rna_pos_frac[i] == base.rna_pos_frac[i]
        )


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# The structural rule: a terminal receives nothing, so the chain breaks at it.
# ══════════════════════════════════════════════════════════════════════════════════════════════════════


def test_a_terminal_receives_nothing_and_the_kernel_never_prices_the_hop_into_it():
    """A node marked terminal holds no message from a side it has a neighbour on, and the kernel never makes the hop into
    it, so nothing a policy would deliver there can exist. The same pass with no terminal marked delivers its level,
    which shows the mask does the work. What the terminal sends is untouched: its neighbour still receives from it.
    """
    ctx = _ctx()
    terminal = np.zeros(N, bool)
    terminal[4] = True
    held, _br = _echo(ctx, terminal=terminal)
    assert held.has_neighbour[4] and held.no_message[4], (
        "a terminal holds NO MESSAGE: a neighbour, nothing present"
    )
    assert held.level_gdna.count[5] == 4.0, (
        "the terminal's own sending was blocked; only receiving is"
    )
    assert held.no_neighbour[0], "a terminal rule must not turn an open side into a missing message"
    unmasked, _br = _echo(ctx)
    assert unmasked.level_gdna.present[4] and unmasked.level_gdna.count[4] == 3.0


def test_the_terminal_predicate_is_the_solve_gates_lock_on_a_region():
    """The slots the backbone never delivers into are exactly the regions `g1_locked` locks (no admissible RNA strand),
    defined once on the view (`ChainView.terminal`). The backbone cuts the chain at them and passes them to the kernel,
    whose builders read the array as their intergenic class, and the transfer library reads its structurally pure gDNA
    off the same property. On a hand-built view a boundary that admits no strand is not a terminal: only a region is.
    """
    import inspect
    import re

    from rigel.calibration.messages import transfer as TR

    prop = inspect.getsource(ChainView.terminal.fget)
    assert re.search(r"~np\.asarray\(self\.is_boundary, bool\) & g1_locked\(", prop), (
        "the predicate moved"
    )
    src = inspect.getsource(SW)
    assert re.search(r"terminal = view\.terminal", src), "the backbone re-derives the terminals"
    assert re.search(r"terminal=bits\(terminal\)", src), (
        "the kernel no longer receives the terminals"
    )
    assert "view.terminal" in inspect.getsource(TR.TransferPolicy.library), (
        "the library re-derives the terminals"
    )
    fp = np.ones(N, bool)
    fp[[2, 3]] = False  # slot 2 is a region, slot 3 a boundary, neither admitting a strand
    assert np.flatnonzero(_ctx(free_pos=fp).terminal).tolist() == [2]


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# The locus blocks: the sweep solved a block at a time is the sweep, for every block size and every thread count.
# ══════════════════════════════════════════════════════════════════════════════════════════════════════


def _six(belief):
    return {
        f: np.asarray(getattr(belief, f))
        for f in ("f_g", "f_pos", "f_neg", "var_gdna", "error_gdna", "has_composition")
    }


def test_the_block_solve_is_the_chain_solve_for_every_block_size(sweep_inputs):
    """On the real toy chain through the shipped policy, ``solve_chain`` with the chain as one block, one locus per
    block, and every block size between gives the same belief to the bit and the same ``has_composition`` predicate, and
    the diagnostic capture gathers to the same per-slot arrays. The toy has several terminals, so ``block_slots=1``
    makes more than one block.
    """
    from _transfer_harness import _full_policy
    from rigel.calibration.region_chain import REGION, locus_blocks
    from rigel.calibration.region_geometry import g1_locked

    chain, statics = sweep_inputs["args"][0], sweep_inputs["args"][1]
    terminal = (np.asarray(chain.kind) == REGION) & g1_locked(statics.free_pos, statics.free_neg)
    assert len(locus_blocks(chain, terminal, 1)) > 2, "the toy has fewer than three loci"
    policy = _full_policy(sweep_inputs)[0]
    caps = {}

    kw = dict(sweep_inputs["kw"])
    kw.pop("block_slots", None)  # the capture carries calibrate's; this gate sets its own

    def run(block_slots):
        cap = SweepDiagnostics()
        out = SW.solve_chain(
            *sweep_inputs["args"], **kw, policy=policy, block_slots=block_slots, diagnostics=cap
        )
        caps[block_slots] = cap
        return _six(out)

    whole = run(None)
    for bs in (1, 2, 5, 17, 10_000):
        got = run(bs)
        for f in whole:
            assert np.array_equal(got[f], whole[f]), f"block_slots={bs}: {f} differs"
        for key in ("f_g", "own_evidence", "solvable", "mass_global", "count"):
            assert np.array_equal(getattr(caps[bs], key), getattr(caps[None], key)), (
                f"block_slots={bs}: capture {key} differs"
            )
        a, b = caps[bs].lam_rows, caps[None].lam_rows
        assert (a is None) == (b is None) and (a is None or np.array_equal(a, b))
        assert caps[bs].backbone_assertions == caps[None].backbone_assertions
        # what each node received is the same; at a block's first slot (a terminal, which receives nothing by the
        # structural rule) an open side and a missing message are the same
        for side in ("from_left", "from_right"):
            has_message = [
                Received.from_kernel(getattr(caps[k], side)).has_message for k in (bs, None)
            ]
            assert np.array_equal(has_message[0], has_message[1]), (
                f"block_slots={bs}: {side} differs in what was received"
            )
            for i in np.flatnonzero(terminal):
                assert not any(h[i] for h in has_message)


def test_the_block_solve_is_thread_exact_so_the_thread_count_moves_no_number(sweep_inputs):
    """The blocks are pulled one at a time by a pool of threads, each solved by the same arithmetic on its own arena and
    written to its own slots, so the sweep is bit-identical at every thread count (1, 2, 3 and every core, on the toy
    cut into many blocks); the budget is a resource, not a tunable of the result.
    """
    from _transfer_harness import _full_policy

    policy = _full_policy(sweep_inputs)[0]
    kw = dict(sweep_inputs["kw"])
    kw.pop("block_slots", None)
    kw.pop("n_threads", None)
    serial = _six(
        SW.solve_chain(*sweep_inputs["args"], **kw, policy=policy, block_slots=2, n_threads=1)
    )
    for n_threads in (2, 3, 0):
        got = _six(
            SW.solve_chain(
                *sweep_inputs["args"], **kw, policy=policy, block_slots=2, n_threads=n_threads
            )
        )
        for f in serial:
            assert np.array_equal(got[f], serial[f]), f"{n_threads} threads: {f} moved"


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# What is requested of a sweep: the kernel solves the slots its caller reads and makes the messages that reach them.
# ══════════════════════════════════════════════════════════════════════════════════════════════════════

_BELIEF = ("f_g", "f_pos", "f_neg", "var_gdna", "error_gdna")


def _solved(captured):
    """The slots a sweep can solve: they admit a strand and hold a fragment."""
    _chain, statics, geometry = captured["args"][:3]
    count = np.asarray(geometry.unspliced_count, float).sum(axis=1)
    return (np.asarray(statics.free_pos) | np.asarray(statics.free_neg)) & (count > 0.0)


def _sweep_of(captured, requested, **over):
    """One sweep of the captured inputs for the ``requested`` slots (``None``: every slot), a no-RNA atom at every
    slot."""
    from _transfer_harness import _full_policy

    kw = {k: v for k, v in captured["kw"].items() if k not in ("atom", "atom_out")}
    n = int(captured["args"][0].n_slots)
    odds = np.full(n, np.nan)
    out = SW.solve_chain(
        *captured["args"],
        **{**kw, **over},
        policy=_full_policy(captured)[0],
        requested=requested,
        atom=np.zeros(n),
        atom_out=odds,
    )
    return {**_six(out), "odds": odds}


def test_a_slots_solution_does_not_depend_on_which_others_are_requested(antisense):
    """Each solvable slot requested alone, random halves of the chain and none at all: at the requested slots, the belief,
    `has_composition` and the atom's posterior odds are the whole sweep's to the bit, and any other slot keeps the
    belief it came with."""
    solved, belief = _solved(antisense), antisense["args"][3]
    statics = antisense["args"][1]
    both = np.asarray(statics.free_pos) & np.asarray(statics.free_neg)
    assert (solved & both).any() and (solved & ~both).any()
    whole = _sweep_of(antisense, None)
    n, rng = solved.size, np.random.default_rng(3)
    requests = [np.arange(n) == i for i in np.flatnonzero(solved)]
    requests += [rng.random(n) < 0.5 for _ in range(20)] + [np.zeros(n, bool)]
    for requested in requests:
        got, at = _sweep_of(antisense, requested), requested & solved
        for f in whole:
            assert np.array_equal(got[f][at], whole[f][at]), f"{f} at {np.flatnonzero(at)}"
        for f in _BELIEF:
            assert np.array_equal(got[f][~at], np.asarray(getattr(belief, f))[~at]), f
        assert np.isnan(got["odds"][~at]).all()


@pytest.mark.parametrize("toy", ["sweep_inputs", "antisense"])
def test_a_spliced_crossing_counts_alike_whichever_strand_its_read_aligned_to(toy, request):
    """A spliced fragment that crosses a boundary is RNA in whichever column its read aligned, and the solve takes the sum
    of the two. So the beliefs are the same with the columns exchanged, and others without these fragments."""
    captured = request.getfixturevalue(toy)
    chain, statics, geometry, *others = captured["args"]
    spliced = np.asarray(geometry.spliced_count)

    def solved(count):
        args = chain, statics, replace(geometry, spliced_count=count), *others
        return _sweep_of({**captured, "args": args}, None)

    whole, exchanged, without = solved(spliced), solved(spliced[:, ::-1]), solved(0.0 * spliced)
    for f in whole:
        assert np.array_equal(whole[f], exchanged[f], equal_nan=True), f
    assert not np.array_equal(whole["f_g"], without["f_g"], equal_nan=True)


@pytest.mark.parametrize("toy", ["sweep_inputs", "antisense"])
def test_messages_made_as_they_are_read_are_the_whole_passes(toy, request):
    """The diagnostics have both passes made whole and in chain order. Without them a message is made when the solve first
    reads it. The two sweeps give the same result at every slot, to the bit. And under the diagnostics every slot that
    holds a composition is marked, whatever is requested."""
    captured = request.getfixturevalue(toy)
    lazy = _sweep_of(captured, None)
    whole = _sweep_of(captured, None, diagnostics=SweepDiagnostics())
    for f in lazy:
        assert np.array_equal(lazy[f], whole[f], equal_nan=True), f
    solved = _solved(captured)
    assert (lazy["f_g"][solved] < 1.0).any()
    marked = _sweep_of(captured, solved, diagnostics=SweepDiagnostics())["has_composition"]
    assert np.array_equal(marked, whole["has_composition"])


def test_the_checks_count_only_the_owned_slots():
    """The λ-row check's eligible set reads as the chain's: where any block delivered rows, a block that delivered none
    holds zero rows, so the published count does not depend on how the chain was cut."""
    two = _counts({"lam_rows_finite": [(0, 5), (0, 0)]}, [True, False], [False, False], [5, 3])
    assert two["lam_rows_finite"] == {"violations": 0, "eligible": 8}
    merged = SW.AssertionCounts()
    merged.note("lam_rows_finite", 0, 7)
    merged.note("lam_rows_finite", 0, 7)
    assert merged["lam_rows_finite"] == {"violations": 0, "eligible": 14}
