"""The RNA level lanes (the kernel's `rna_faces` builder in `native/transfer_kernel.h`, one lane per strand, read through
the `transfer_prepare` binding into `_transfer_harness.LevelLane`) and the cube delivery: the machinery the
both-stranded locus needs.

The hops are single hops of the native pass (`_transfer_harness._hop`) and the row constructors the native ones
(`_solve_impl.testing`). The tests cover the faces derived from the flag bits per strand, the level coordinate and its
round trip, the hop priced on the strand's own counts, the flux level, which nodes are sources, the no-echo law, the
level that crosses as a lower limit at the pair's price, the split evidence that reads a node's estimate of one strand's
RNA from its column asymmetry, an exon under a probe inside the other strand's intron, a one-sided profile surviving
the map onto the cube, the bracket theorem (three lower bounds plus the strand equation give a two-sided gDNA share),
and the cube row as the intersected held levels plus the node's own flux.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest
from scipy.special import polygamma

from rigel._solve_impl import testing as R
from rigel.native import transfer_rows
from _transfer_harness import (
    BlockContext,
    Faces,
    LevelLane,
    Prepared,
    Received,
    RowTable,
    _bits,
    _held_rna,
    _hop,
    _lane_prepared,
    _native_passes,
    _pairs,
    _prepared,
    _rna,
    _rna_lanes_of,
    _strand_intron,
    intersect,
)


def test_the_rna_faces_come_from_the_flag_bits_per_strand(sweep_inputs):
    """A strand's level crosses a face iff the boundary carries none of that strand's four bits and both nodes admit the
    strand. Across the strand's own junction it enters the strand's intron (the crossing is the intron's unspliced
    population) and not its exon. The toy has no exon|intron boundary with a terminus bit, so a terminus stopping the
    level is not covered here. With the junction bits masked out of the flags, the exon face would open at every
    junction.
    """
    from rigel.calibration.splice_graph import (
        FLAG_ACCEPTOR_NEG,
        FLAG_ACCEPTOR_POS,
        FLAG_DONOR_NEG,
        FLAG_DONOR_POS,
        FLAG_TES_NEG,
        FLAG_TES_POS,
        FLAG_TSS_NEG,
        FLAG_TSS_POS,
    )

    # a strand's four boundary bits, its junction bits and its terminus bits, by strand
    strand_bits = {
        "pos": (
            FLAG_TSS_POS | FLAG_TES_POS | FLAG_DONOR_POS | FLAG_ACCEPTOR_POS,
            FLAG_DONOR_POS | FLAG_ACCEPTOR_POS,
            FLAG_TSS_POS | FLAG_TES_POS,
        ),
        "neg": (
            FLAG_TSS_NEG | FLAG_TES_NEG | FLAG_DONOR_NEG | FLAG_ACCEPTOR_NEG,
            FLAG_DONOR_NEG | FLAG_ACCEPTOR_NEG,
            FLAG_TSS_NEG | FLAG_TES_NEG,
        ),
    }
    ctx, prepared = _rna_lanes_of(sweep_inputs)
    is_bnd = np.asarray(ctx.is_boundary, bool)
    is_exon = np.asarray(ctx.is_exon_region, bool)
    left, right = np.asarray(ctx.left, np.int64), np.asarray(ctx.right, np.int64)
    flags = np.asarray(ctx.boundary_flags, np.uint16)
    checked = 0
    for name, lane in _rna(prepared).items():
        all_bits, sj_bits, term_bits = strand_bits[name]
        free = np.asarray(ctx.free_pos if name == "pos" else ctx.free_neg, bool)
        intron_s = _strand_intron(ctx, name)
        for x, y in _pairs(lane.face, ctx):
            assert free[x] and free[y], (name, x, y)
        for b in np.flatnonzero(is_bnd):
            lo, hi = left[b], right[b]
            if lo < 0 or hi < 0:
                continue
            f = int(flags[b])
            for e, i in ((lo, hi), (hi, lo)):
                if not (is_exon[e] and intron_s[i]):
                    continue
                if (f & sj_bits) and not (f & term_bits):
                    checked += 1
                    assert not lane.serves(b, e) and not lane.serves(e, b)
                    assert lane.serves(i, b) and lane.serves(b, i)
    assert checked > 0, "no junction face on the toy — this gate would prove nothing"
    # junction bits masked: the exon faces at junctions open
    import dataclasses

    masked = np.asarray(
        flags & ~np.uint16(strand_bits["pos"][1] | strand_bits["neg"][1]), np.uint16
    )
    _c2, p2 = _rna_lanes_of(sweep_inputs, dataclasses.replace(ctx, boundary_flags=masked))
    opened = sum(
        1
        for name, lane in _rna(p2).items()
        for b in np.flatnonzero(is_bnd)
        for e in (left[b], right[b])
        if e >= 0
        and is_exon[e]
        and (int(flags[b]) & strand_bits[name][1])
        and not (int(flags[b]) & strand_bits[name][2])
        and lane.serves(b, e)
    )
    assert opened > 0


def test_the_rna_coordinate_round_trips_where_it_resolves():
    """`rna_level_of_profile` then its inverse reproduces the profile wherever one λ cell moves the level by at least
    half a grid cell (near ``f_r → 1`` the level saturates at the total and several λ cells share one u cell, as the
    gDNA level does at ``f_g → 1``). The gDNA map in its place would not round-trip.
    """

    K = 60
    lam = np.linspace(-10.0, 10.0, K)
    u = lam
    row = -0.5 * ((lam - 1.5) / 0.7) ** 2
    n, a_r, rho = 500.0, 100.0, 0.02
    f_r = 1.0 / (1.0 + np.exp(lam))
    u_of_lam = np.log(f_r * n / (a_r * rho))
    du = np.abs(np.gradient(u_of_lam))
    inside = (u_of_lam > u[0]) & (u_of_lam < u[-1]) & (du >= 0.5 * (u[1] - u[0]))
    assert inside.sum() >= K // 3
    tol = 0.15 + 0.02 * np.abs(row[inside])  # two linear interpolations, deeper in the tail

    def back(level):
        b = np.interp(u_of_lam, u, level)
        return b - b.max()

    good = back(R.rna_level_of_profile(row, lam, u, n, a_r, rho))
    assert np.all(np.abs(good[inside] - row[inside]) <= tol)
    wrong = back(R.level_of_profile(row, lam, u, n, a_r, rho))
    assert not np.all(np.abs(wrong[inside] - row[inside]) <= tol)


def test_the_rna_hop_is_priced_by_the_strands_own_counts():
    """`step_price` on an RNA lane's own counts: two nodes with equal totals but strand counts 30 and 3
    pay the strand counts' price, not the totals'; a zero count on either side pays counting alone and
    stays finite."""

    v_strand = R.step_price(30.0, 100.0, 3.0, 100.0)
    v_total = R.step_price(3000.0, 100.0, 3000.0, 100.0)
    assert v_strand > 10.0 * v_total
    v0 = R.step_price(30.0, 100.0, 0.0, 100.0)
    assert np.isfinite(v0) and abs(v0 - float(polygamma(1, 30.5) + polygamma(1, 0.5))) < 1e-12


def test_the_flux_level_is_a_lower_bound_priced_by_the_node_pair():
    """`flux_level`: non-decreasing in u; unpriced, below the rate it is the spliced count's Poisson likelihood on the
    rate's own opportunity; priced by the junction-to-exon disagreement it stays a lower bound and is wider (the truth
    pays less when the pair disagrees); a zero count claims nothing. `read_column`: the exon count a junction is priced
    against is the strand's own column when the library reads sense and the other column under an antisense protocol;
    the wrong column would read a 90 % transcript as 10 % and price the floor away.
    """

    def read_column(
        col, kappa
    ):  # the kernel's: the strand's own column under a sense protocol, else the other
        return int(transfer_rows.read_column(col, kappa))

    u = np.linspace(-10.0, 10.0, 60)
    rho = 0.02
    fl = R.flux_level(u, 40.0, 40.0 / 2000.0, rho)
    assert np.all(np.diff(fl) >= -1e-12)
    pl = R.poisson_level(u, 40.0, 2000.0, rho)
    below = u <= u[np.argmax(pl)]
    np.testing.assert_allclose(fl[below], pl[below] - pl.max())
    assert R.flux_level(u, 0.0, 0.0, rho) is None
    # a probed junction beside an unprobed exon: the exon's strand count per opportunity sits far below
    # the junction's rate, the pair disagrees, the floor widens and stays a floor
    v_match = R.step_price(300.0, 200.0, 1500.0, 1000.0)  # 1.5/bp against 1.5/bp
    v_cliff = R.step_price(300.0, 200.0, 150.0, 1000.0)  # 1.5/bp against 0.15/bp
    assert v_cliff > 10.0 * v_match
    wide = R.flux_level(u, 300.0, 1.5, rho, v_cliff)
    tight = R.flux_level(u, 300.0, 1.5, rho, v_match)
    assert np.all(np.diff(wide) >= -1e-12)
    at_half = np.argmin(np.abs(u - (np.log(1.5 / rho) - np.log(2.0))))  # half the rate
    assert wide[at_half] > tight[at_half] + 1.0
    # the column follows the protocol
    assert read_column(0, 0.99) == 0 and read_column(1, 0.99) == 1
    assert read_column(0, 0.01) == 1 and read_column(1, 0.01) == 0
    # at kappa = 0.01 a 90 % − transcript's reads sit on the + column; pricing its junction against the − column (10 %)
    # would disagree 9x and price the floor away
    v_right = R.step_price(180.0, 215.0, 1345.0, 1785.0)
    v_wrong = R.step_price(180.0, 215.0, 173.0, 1785.0)
    assert v_wrong > 4.0 and v_right < 0.5


def test_the_rna_sources_are_single_strand_claims_and_the_flux_at_the_exon_only(sweep_inputs):
    """On the live toy: an RNA level exists only at a node that admits the strand and is not empty; a single-strand node
    with a live own claim has one; and some exon with flux carries the flux level (its lower side a floor at the route
    rate). The toy has no junction boundary with flux and no own claim, so "such a boundary holds no level" is not
    covered here.
    """
    ctx, prepared = _rna_lanes_of(sweep_inputs)
    is_exon = np.asarray(ctx.is_exon_region, bool)
    sc = np.asarray(ctx.sj_count_lo) + np.asarray(ctx.sj_count_hi)
    n_src = 0
    for name, lane in _rna(prepared).items():
        free = np.asarray(ctx.free_pos if name == "pos" else ctx.free_neg, bool)
        for x in range(int(ctx.n_slots)):
            lv = lane.own_level[x]
            if lv is not None:
                n_src += 1
                assert free[x]
                # an empty source is an exon piece beside a junction with flux, its level the flux's alone, travelling
                # with the flux's evidence
                if lane.empty[x]:
                    assert is_exon[x] and (lane.flux_index[x] >= 0).any()
                    assert lane.flux_evidence[x] is not None
                    assert lane.flux_evidence[x][0] > 0.0
    assert n_src > 0
    fluxed = [e for e in np.flatnonzero(is_exon) if sc[[ctx.left[e], ctx.right[e]]].sum() > 0]
    assert fluxed and any(
        prepared.lanes[k].own_level[e] is not None for e in fluxed for k in ("pos", "neg")
    )


def test_a_node_is_empty_on_a_lane_without_room_for_its_molecules(sweep_inputs):
    """A level is a density, so a node that holds no fragment, or has no room for one, has none. A place too short for
    gDNA's fragments may hold RNA's, and the other way about: each lane counts its own room."""
    ctx, _ = _rna_lanes_of(sweep_inputs)
    eff_gdna, eff_rna = np.array(ctx.eff_gdna), np.array(ctx.eff_rna)
    holds = np.asarray(ctx.unspliced_count).sum(axis=1) > 0.0
    first, *_, last = np.flatnonzero(holds & (eff_gdna > 0.0) & (eff_rna > 0.0))
    eff_gdna[first] = eff_rna[last] = 0.0
    _, prepared = _rna_lanes_of(sweep_inputs, replace(ctx, eff_gdna=eff_gdna, eff_rna=eff_rna))
    assert set(prepared.lanes) == {"gdna", "pos", "neg"}
    for name, lane in prepared.lanes.items():
        room = eff_gdna if name == "gdna" else eff_rna
        np.testing.assert_array_equal(lane.empty, ~(holds & (room > 0.0)))


def test_perturbation_an_rna_level_never_returns_to_its_source(sweep_inputs):
    """The no-echo law on the RNA lanes: sharpen one node's own RNA level to a hard false floor; what that node holds
    from either side must not move, while some neighbouring slot's held level must."""
    ctx, prepared = _rna_lanes_of(sweep_inputs)

    def passes(prep):
        return _native_passes(prep, ctx)

    lane = prepared.lanes["pos"]
    before = passes(prepared)
    cands = [
        x
        for x in range(int(ctx.n_slots))
        if lane.own_level[x] is not None
        and any(_held_rna(h, x, "level_rna_pos") is not None for h in before)
    ]
    assert cands, "no + node both sourcing and holding an RNA level on the toy"
    x0 = cands[len(cands) // 2]
    was = [_held_rna(h, x0, "level_rna_pos") for h in before]
    _c2, p2 = _rna_lanes_of(sweep_inputs)
    p2.lanes["pos"].own_level[x0] = np.where(lane.u > 3.0, 0.0, -50.0)
    after = passes(p2)
    now = [_held_rna(h, x0, "level_rna_pos") for h in after]
    for a, b in zip(was, now):
        assert (a is None and b is None) or (
            a is not None and b is not None and np.array_equal(a, b)
        )
    moved = 0
    for y in range(max(0, x0 - 4), min(int(ctx.n_slots), x0 + 5)):
        if y == x0:
            continue
        for h1, h2 in zip(before, after):
            a, b = _held_rna(h1, y, "level_rna_pos"), _held_rna(h2, y, "level_rna_pos")
            if (a is None) != (b is None) or (a is not None and not np.array_equal(a, b)):
                moved += 1
    assert moved > 0, (
        "the sharpened claim reached nobody — the lane is dead and this gate proves nothing"
    )


def test_a_level_crosses_as_a_lower_limit_at_the_pairs_price():
    """The RNA lane's hop into a full recipient: a sender's level arrives without its upper side, and pays the pair's
    price (`step_price`: both counts' counting plus the disagreement of the strand's two count densities beyond it).
    Where the pair agrees the price is counting alone; a cliff between them blurs the limit as far as they disagree."""
    u = np.linspace(-10.0, 10.0, 60)
    claim = -0.5 * ((u - 0.0) / 0.4) ** 2

    def received(count, opportunity):
        """Row 1 after the hop 0 → 1 between two full nodes of these counts and opportunities, the first claiming."""
        own = RowTable(2, u.shape[0])
        own[0] = claim
        full, face = np.zeros(2, bool), _bits(2, [(0, 1)])
        lane = LevelLane("pos", u, u, 0.5, np.array(count), np.array(opportunity), full, own, face)
        return _hop(_lane_prepared(lane, [-1, 0], [1, -1]), 0, 1).level_rna_pos.profile[1].copy()

    limit = R.lower_side(claim)
    assert limit[-1] == limit.max() == 0.0 and claim[-1] < -100.0
    # the pair agrees, one density on both sides
    counting = float(polygamma(1, 30.5) + polygamma(1, 300.5))
    assert abs(R.step_price(30.0, 300.0, 300.0, 3000.0) - counting) < 1e-12
    agree = received([30.0, 300.0], [300.0, 3000.0])
    np.testing.assert_allclose(agree, R.blur_row(limit, u, counting), atol=1e-9)
    # the pair disagrees by a cliff, the strand's density 800x higher at the recipient
    price = R.step_price(3.0, 2200.0, 229.0, 200.0)
    counting = float(polygamma(1, 3.5) + polygamma(1, 229.5))
    assert price > counting + 10.0  # log(800)^2 ~ 45 nats^2 beyond counting
    cliff = received([3.0, 229.0], [2200.0, 200.0])
    np.testing.assert_allclose(cliff, R.blur_row(limit, u, price), atol=1e-9)
    assert not np.allclose(cliff, R.blur_row(limit, u, counting), atol=1e-3), (
        "the hop charged counting alone across a cliff"
    )
    for row in (agree, cliff):
        assert np.all(np.diff(row) >= -1e-9), "a level crossed with its upper side"


def _solved(parts, background=None):
    """One sweep of a hand-built chain at a strand specificity of 0.99, with no landscape: the belief and its record."""
    from rigel.calibration.diagnostics import SweepDiagnostics
    from rigel.calibration.messages.transfer import TransferPolicy
    from rigel.calibration.region_geometry import init_beliefs
    from rigel.calibration.strand_balance import StrandBalance
    from rigel.calibration.sweep import solve_chain

    grid = dict(n_grid=101, logodds_window=10.0)
    seen = SweepDiagnostics()
    belief = solve_chain(
        parts.chain,
        parts.statics,
        parts.geometry,
        init_beliefs(parts.statics),
        parts.region_arrays,
        strand=StrandBalance(0.99, 100_000, True),
        policy=TransferPolicy(0.99),
        background=background,
        diagnostics=seen,
        **grid,
    )
    return belief, seen


@pytest.mark.parametrize("strand", ["pos", "neg"])
@pytest.mark.parametrize("raised", [3, 8])
def test_an_exon_probed_inside_the_other_strands_intron_is_not_sure_to_be_gdna(strand, raised):
    """A library without gDNA: one strand's exon lies in the other strand's intron, and its probe raises both strands'
    RNA. The two strands' counts come out nearly equal there, as gDNA's are, and only the intron's RNA away from the
    probe can distinguish them. It holds a third or an eighth of what the exon does: as the least the exon may hold it
    leaves the split open, and as the most it would make the rest gDNA, near certain."""
    from _synthetic import delta_pmf, make_chain_parts
    from rigel.calibration.signature import (
        BIT_EXON_NEG,
        BIT_EXON_POS,
        BIT_INTRON_NEG,
        BIT_INTRON_POS,
    )

    mirrored = strand == "neg"
    intron, exon = (BIT_INTRON_NEG, BIT_EXON_POS) if mirrored else (BIT_INTRON_POS, BIT_EXON_NEG)

    def columns(own, other):  # genome-strand counts of the intron's strand and of the exon's
        return (other, own) if mirrored else (own, other)

    regions = [columns(231, 2), columns(118 * raised, 130 * raised), columns(231, 2)]
    boundaries = [columns(187, 2)] * 2
    parts = make_chain_parts(
        [intron, intron | exon, intron],
        region_size_bp=np.array([21_713.0, 378.0, 21_713.0]),
        region_pos=[p for p, _ in regions],
        region_neg=[n for _, n in regions],
        boundary_pos=[p for p, _ in boundaries],
        boundary_neg=[n for _, n in boundaries],
        gdna_fl=delta_pmf(230),
        rna_fl=delta_pmf(230),
    )
    belief, seen = _solved(parts)
    at = int(np.flatnonzero(seen.cube_rows.slot == 2)[0])
    level = getattr(seen.cube_rows, "profile_" + strand)[at]
    assert getattr(seen.cube_rows, "has_" + strand)[at] and level[0] < -1.0, "no level arrived"
    assert np.all(np.diff(level) >= -1e-9), "the intron's level is the most the exon may hold"
    error = float(belief.error_gdna[2])
    assert error > 0.5, f"{belief.f_g[2]:.2f} of the exon is gDNA, give or take {error:.3f}"


def test_two_reads_beside_it_do_not_rule_an_object_of_both_strands_not_pure_gdna():
    """1,000 fragments split evenly between the strands, on a region where two genes of opposite strands overlap, beside
    pieces of each gene that hold two reads of its strand: chance explains them, and they are no sign of RNA. Each piece
    indicates that its strand holds at least a little RNA here too, which costs the hypotheses without it a nat or so.
    Read as a certainty it would leave the overlap no solution in which one strand alone holds RNA, and assign a twelfth
    of the gDNA to RNA."""
    from _synthetic import delta_pmf, make_chain_parts
    from rigel.calibration.signature import BIT_EXON_NEG, BIT_EXON_POS

    def share(beside_pos, beside_neg):
        parts = make_chain_parts(
            [0, BIT_EXON_POS, BIT_EXON_POS | BIT_EXON_NEG, BIT_EXON_NEG, 0],
            region_size_bp=[5000.0, 400.0, 2000.0, 400.0, 5000.0],
            region_pos=[50.0, beside_pos, 500.0, 0.0, 50.0],
            region_neg=[50.0, 0.0, 500.0, beside_neg, 50.0],
            gdna_fl=delta_pmf(200),
            rna_fl=delta_pmf(200),
        )
        return float(_solved(parts)[0].f_g[4])

    alone, beside = share(0.0, 0.0), share(2.0, 2.0)
    assert alone > 0.95
    assert alone - beside < 0.04, f"four reads moved {1000 * (alone - beside):.0f} fragments"


def test_the_gdna_level_reaches_an_object_whose_neighbour_has_no_composition_to_give():
    """A + gene's exon, a piece of which lies in the intron of a - gene. The exon beside the piece holds gDNA alone, and
    its level gives the least that the crossing at the piece's other end holds. On the way it passes a face of the
    exon's composition rule whose sender, the piece, is open to both strands and has no composition to give: with the
    level stopped there, the crossing's gDNA is assigned to RNA."""
    from _synthetic import delta_pmf, make_chain_parts
    from rigel.calibration.gdna_density import BackgroundLaw
    from rigel.calibration.signature import (
        BIT_EXON_POS,
        BIT_INTRON_NEG,
        BIT_INTRON_POS,
    )
    from rigel.calibration.splice_graph import (
        FLAG_ACCEPTOR_POS,
        FLAG_DONOR_POS,
        FLAG_TES_NEG,
        FLAG_TES_POS,
        FLAG_TSS_NEG,
        FLAG_TSS_POS,
    )

    flags = [
        FLAG_TSS_POS | FLAG_TES_NEG,
        FLAG_ACCEPTOR_POS,
        FLAG_TSS_NEG,
        FLAG_DONOR_POS,
        FLAG_TES_POS,
    ]
    parts = make_chain_parts(
        [
            0,
            BIT_INTRON_POS | BIT_INTRON_NEG,
            BIT_EXON_POS | BIT_INTRON_NEG,
            BIT_EXON_POS,
            BIT_INTRON_POS,
            0,
        ],
        region_size_bp=[20_000.0, 6000.0, 1200.0, 6000.0, 6000.0, 20_000.0],
        region_pos=[198.0, 1782.0, 10.0, 58.0, 1781.0, 198.0],
        region_neg=[198.0, 190.0, 30.0, 58.0, 75.0, 198.0],
        boundary_pos=[2.0, 2.0, 2.0, 2.0, 2.0],
        boundary_neg=[2.0, 6.0, 2.0, 2.0, 2.0],
        boundary_flags=np.array(flags, np.uint16),
        gdna_fl=delta_pmf(200),
        rna_fl=delta_pmf(200),
    )
    background = BackgroundLaw(
        log_rate=float(np.log(0.02)),
        size=50.0,
        n_objects=100_000,
        total_exposure=1e9,
        departure=0.01,
        pooled_rate=0.02,
        kept=1e5,
    )
    belief, seen = _solved(parts, background)
    crossing = 3
    assert seen.from_right["level_gdna"]["present"][crossing]
    assert belief.f_g[crossing] > 0.3, "half of the crossing's fragments are gDNA"


# The RNA lane's hop with the other column given (the library's strand channel live): the price's disagreement term reads
# each node's estimate of this strand's RNA from its column split's asymmetry, not from the column count.

_HOP_U = np.linspace(-10.0, 10.0, 60)
_HOP_PROF = R.lower_side(-0.5 * (_HOP_U / 0.4) ** 2)


def _two_node_lane(count, a, other=None) -> LevelLane:
    """A + lane over two nodes, the sender empty, joined by one face; *other* the other strand's column."""
    face = _bits(2, [(0, 1)])
    extra = {} if other is None else {"other": np.asarray(other)}
    return LevelLane(
        "pos",
        _HOP_U,
        _HOP_U,
        0.5,
        np.asarray(count),
        np.asarray(a),
        np.array([True, False]),
        RowTable(2, _HOP_U.shape[0]),
        face,
        **extra,
    )


def _priced(lane, *evidence):
    """Row 1 after the hop 0 → 1 from the empty sender holding the profile with ``evidence``."""
    held = Received.empty(2, _HOP_U.shape[0])
    held.level_rna_pos.write(0, _HOP_PROF, *evidence)
    _hop(_lane_prepared(lane, [-1, 0], [1, -1]), 0, 1, held)
    assert held.level_rna_pos.present[1]
    return held.level_rna_pos


def _asymmetry_price() -> float:
    """The price between two nodes with strand asymmetry: their counting plus the squared log ratio of their asymmetries
    per opportunity, beyond the asymmetries' own counting."""
    n_s, v_s, n_x, v_x = 69.0, 69.0, 188.0, 208.0
    r = (n_x / 227.0) / (n_s / 14054.0)
    counting = float(polygamma(1, 69.5) + polygamma(1, 198.5))
    return counting + max(0.0, np.log(r) ** 2 - (v_s / n_s**2 + v_x / n_x**2))


def test_two_strand_balanced_nodes_cross_a_column_cliff_at_counting_alone():
    """Two strand-balanced nodes (no asymmetry) agree whatever their column densities do, so a level crosses at counting
    alone, where the column counts as evidence would blur it by a 100-fold cliff."""
    # this strand's read column, and the other column: no asymmetry on either node
    lane = _two_node_lane([5.0, 367.0], [277.0, 223.0], other=[8.0, 400.0])
    held = _priced(lane, 5.0, 277.0, 5.0 - 8.0, 13.0)
    got = held.profile[1]
    v_counting = float(polygamma(1, 5.5) + polygamma(1, 367.5))
    np.testing.assert_allclose(got, R.blur_row(_HOP_PROF, _HOP_U, v_counting), atol=1e-9)
    v_column = R.step_price(5.0, 277.0, 367.0, 223.0)
    assert v_column > v_counting + 5.0
    assert not np.allclose(got, R.blur_row(_HOP_PROF, _HOP_U, v_column), atol=1e-3), (
        "the column count is the evidence again: two strand-balanced nodes were charged a cliff"
    )
    assert (
        held.has_evidence[1]
        and held.rna_count[1] == 367.0 - 400.0
        and held.rna_count_var[1] == 767.0
    )


def test_two_strand_asymmetric_nodes_at_a_cliff_disagree_by_their_asymmetries_ratio():
    """Two strand-asymmetric nodes at a cliff disagree by the ratio of their asymmetries per opportunity, beyond the
    asymmetries' own Poisson counting."""
    with_rna = _two_node_lane([69.0, 198.0], [14054.0, 227.0], other=[0.0, 10.0])
    got = _priced(with_rna, 69.0, 14054.0, 69.0, 69.0).profile[1]
    v_asymmetry = _asymmetry_price()
    assert v_asymmetry > 20.0  # log(170)^2 ~ 26 nats^2
    np.testing.assert_allclose(got, R.blur_row(_HOP_PROF, _HOP_U, v_asymmetry), atol=1e-9)
    counting = float(polygamma(1, 69.5) + polygamma(1, 198.5))
    assert not np.allclose(got, R.blur_row(_HOP_PROF, _HOP_U, counting), atol=1e-3), (
        "the exemption is back: a strand-asymmetric claim crossed a cliff at counting alone"
    )


def test_the_evidence_is_carried_across_an_empty_node_to_the_next_full_one():
    """The full source emits, the empty node forwards the level with the source's evidence, and the next full node
    prices against the source."""
    source = RowTable(3, _HOP_U.shape[0])
    source[0] = _HOP_PROF
    chain = _lane_prepared(
        LevelLane(
            "pos",
            _HOP_U,
            _HOP_U,
            0.5,
            np.array([69.0, 0.0, 198.0]),
            np.array([14054.0, 50.0, 227.0]),
            np.array([False, True, False]),
            source,
            _bits(3, [(0, 1), (1, 2)]),
            other=np.array([0.0, 0.0, 10.0]),
        ),
        [-1, 0, 1],
        [1, 2, -1],
    )
    held = Received.empty(3, _HOP_U.shape[0])
    _hop(chain, 0, 1, held)
    lv = held.level_rna_pos
    assert lv.present[1] and lv.rna_count[1] == 69.0 and lv.rna_count_var[1] == 69.0
    assert (lv.count[1], lv.opportunity[1]) == (69.0, 14054.0)
    _hop(chain, 1, 2, held)
    want = R.blur_row(R.lower_side(_HOP_PROF), _HOP_U, _asymmetry_price())
    np.testing.assert_allclose(lv.profile[2], want, atol=1e-9)


def test_with_no_other_column_the_column_count_is_the_evidence():
    """`step_price` on the two column counts."""
    held = _priced(_two_node_lane([69.0, 198.0], [14054.0, 227.0]), 69.0, 14054.0)
    want = R.blur_row(_HOP_PROF, _HOP_U, R.step_price(69.0, 14054.0, 198.0, 227.0))
    np.testing.assert_allclose(held.profile[1], want, atol=1e-9)
    assert not held.has_evidence[1]


def test_a_lower_only_profile_stays_one_sided_on_the_cube():
    """The delivered row's map (`_psi_reference.row_at`, the kernel's): a lower-only RNA+ profile on the ``(λ, θ)`` cube
    is non-decreasing in θ (the + share rises with τ) and non-increasing in λ (it falls with the gDNA share), so it
    stays one-sided through the map with no parametric summary. A two-sided profile would not be monotone.
    """
    from _psi_reference import row_at, row_record

    lam = np.linspace(-10.0, 10.0, 60)
    tau = np.sin(np.linspace(-0.5 * np.pi, 0.5 * np.pi, 60))
    fg = 1.0 / (1.0 + np.exp(-lam))
    u = lam
    floor = -0.5 * np.maximum(0.0, (0.0 - u) / 0.3) ** 2
    row = row_at(row_record(floor, None, u, 400.0, 100.0, 0.5), fg, tau)
    assert np.all(np.diff(row, axis=1) >= -1e-9) and np.all(np.diff(row, axis=0) <= 1e-9)
    two = row_at(row_record(-0.5 * (u / 0.3) ** 2, None, u, 400.0, 100.0, 0.5), fg, tau)
    assert not (np.all(np.diff(two, axis=1) >= -1e-9) and np.all(np.diff(two, axis=0) <= 1e-9))


def test_the_bracket_theorem_three_lower_bounds_and_the_strand_equation_bracket_fg():
    """On a hand-built AMBIG node (truth ``f_g`` 0.5, ``f_+`` 0.3, ``f_−`` 0.2, n = 400), three lower bounds (the gDNA
    level and both RNA levels, each a floor at its truth) plus the node's own strand counts give a two-sided gDNA share:
    a 90 % interval narrower than 0.15 that contains the truth, on stranded (κ = 0.99) and unstranded (κ = 0.5) data
    alike. Removing the gDNA bound opens the lower side, and removing either RNA bound the upper side.
    """
    from _psi_reference import jeffreys_arms, row_at, row_record, strand_loglik_mixture

    K = 60
    lam = np.linspace(-10.0, 10.0, K)
    u = lam
    theta = np.linspace(-0.5 * np.pi, 0.5 * np.pi, K)
    fg = 1.0 / (1.0 + np.exp(-lam))
    n, a_g, a_r = 400.0, 100.0, 100.0
    rho = {"g": 0.5, "pos": 0.5, "neg": 0.5}
    truth = dict(g=0.5, pos=0.3, neg=0.2)

    def floor(u_b, w=0.1):
        return -0.5 * np.maximum(0.0, (u_b - u) / w) ** 2

    def interval(kappa, drop=()):
        p_plus = 0.5 * truth["g"] + kappa * truth["pos"] + (1 - kappa) * truth["neg"]
        u_pos = round(p_plus * n)
        F = np.float32
        tau = np.sin(theta)
        fpk = ((1 - fg)[:, None] * (1 + tau)[None, :] / 2).astype(F)
        fnk = ((1 - fg)[:, None] * (1 - tau)[None, :] / 2).astype(F)
        psi = strand_loglik_mixture(
            np.asarray([u_pos], F)[:, None, None],
            np.asarray([n], F)[:, None, None],
            fg.astype(F)[None, :, None],
            fpk[None],
            fnk[None],
            kappa,
        )[0].astype(np.float64)
        psi += jeffreys_arms(lam)[:, None]
        profiles = {
            s: floor(np.log(truth[s] * n / a_r / rho[s])) for s in ("pos", "neg") if s not in drop
        }
        if profiles:
            psi += row_at(
                row_record(profiles.get("pos"), profiles.get("neg"), u, n, a_r, rho["pos"]), fg, tau
            )
        if "g" not in drop:
            lvl = floor(np.log(truth["g"] * n / a_g / rho["g"]))
            psi += R.row_of_level(lvl, u, lam, n, a_g, rho["g"])[:, None]
        post = np.exp(psi - psi.max()).sum(axis=1)
        cdf = np.cumsum(post / post.sum())
        return float(fg[np.searchsorted(cdf, 0.05)]), float(
            fg[min(np.searchsorted(cdf, 0.95), K - 1)]
        )

    for kappa in (0.99, 0.5):
        lo, hi = interval(kappa)
        assert hi - lo < 0.15 and lo <= 0.5 <= hi + 0.05, (kappa, lo, hi)
        lo_g, _hi_g = interval(kappa, drop=("g",))
        assert lo - lo_g >= 0.05, (kappa, lo, lo_g)
        for s in ("pos", "neg"):
            _lo_s, hi_s = interval(kappa, drop=(s,))
            assert hi_s - hi >= 0.05, (kappa, s, hi, hi_s)


def test_the_cube_delivery_is_the_intersected_held_levels_and_the_own_flux(sweep_inputs):
    """The policy's solve on a hand-built AMBIG node: the delivered row carries, per strand, the
    intersection of the two held levels and the node's own (flux) level's lower side, with the node's total
    and RNA opportunity and the lanes' reference densities; a non-AMBIG node, an empty node and a node
    holding nothing deliver no row."""
    from _psi_reference import Row

    K = 41
    lam = np.linspace(-6.0, 6.0, K)
    u = lam
    n_u = np.array([50.0, 400.0, 0.0, 300.0])
    a_r = np.array([100.0, 100.0, 100.0, 100.0])
    empty = ~(n_u > 0)
    own_pos = RowTable(4, K)
    own_pos[1] = -0.5 * np.maximum(0.0, (1.0 - u) / 0.3) ** 2 - 0.5 * (u / 5.0) ** 2
    none = _bits(4, [])
    no_levels = RowTable(4, K)
    pos = LevelLane("pos", u, lam, 0.5, n_u / 2, a_r, empty, own_pos, none, total=n_u)
    neg = LevelLane("neg", u, lam, 0.4, n_u / 2, a_r, empty, no_levels, none, total=n_u)
    gd = LevelLane("gdna", u, lam, 0.5, n_u, a_r, empty, no_levels, none)
    ambig = np.array([False, True, True, True])
    left, right = np.array([-1, 0, 1, 2]), np.array([1, 2, 3, -1])
    prep = Prepared.hand_built(
        RowTable(4, K),
        Faces(lam, left, right),
        {"gdna": gd, "pos": pos, "neg": neg},
        np.ones(4, bool),
        ambig,
    )
    lv_l = -0.5 * np.maximum(0.0, (0.5 - u) / 0.2) ** 2
    lv_r = -0.5 * np.maximum(0.0, (0.0 - u) / 0.2) ** 2
    lv_n = -0.5 * np.maximum(0.0, (-1.0 - u) / 0.2) ** 2
    from_left, from_right = Received.empty(4, K), Received.empty(4, K)
    from_left.has_neighbour[1] = from_right.has_neighbour[1] = True
    from_left.level_rna_pos.write(1, lv_l, 25.0, 100.0)
    from_right.level_rna_pos.write(1, lv_r, 25.0, 100.0)
    from_right.level_rna_neg.write(1, lv_n, 25.0, 100.0)
    cube = prep.solve(from_left, from_right).cube_rows
    assert list(cube.slot) == [1]
    got = Row(cube, 0)
    np.testing.assert_allclose(
        got.profile_pos, intersect([lv_l, lv_r, R.lower_side(own_pos[1])]), atol=1e-12
    )
    np.testing.assert_allclose(got.profile_neg, intersect([lv_n]), atol=1e-12)
    assert np.array_equal(got.u, u)
    assert (got.total, got.opportunity, got.rho_ref) == (400.0, 100.0, 0.5)


def _empty_piece_ctx(flux: float = 40.0, rate: float = 0.02, sense: float = 0.9):
    """A five-slot chain, hand-built: an intron of ``+`` | its acceptor carrying ``flux`` spliced crossings at route
    rate ``rate`` | an empty exon piece of ``+`` (no unspliced fragment and no RNA opportunity, a piece shorter than a
    fragment) | a plain contiguity boundary (no bits, so a face for every lane; empty, so it forwards) | a full
    single-strand ``+`` exon of 400 fragments on 800 bp. ``sense`` of every slot's fragments lie on the + column, and the
    strand channel is live unless that is a half."""

    from rigel.calibration.splice_graph import FLAG_ACCEPTOR_POS

    n = 5
    fp = np.array([True, True, True, True, True])
    fn = np.zeros(n, bool)
    flags = np.zeros(n, np.uint16)
    flags[1] = FLAG_ACCEPTOR_POS
    n_slot = np.array([300.0, 25.0, 0.0, 0.0, 400.0])
    cnt = np.stack([n_slot * sense, n_slot * (1.0 - sense)], axis=1)
    a_g = np.array([3000.0, 200.0, 40.0, 200.0, 800.0])
    a_r = np.array([3000.0, 200.0, 0.0, 200.0, 800.0])
    sj_hi = np.zeros((n, 2))
    rr_hi = np.zeros((n, 2))
    sj_hi[1, 0], rr_hi[1, 0] = flux, rate
    return BlockContext(
        eff_gdna=a_g,
        eff_rna=a_r,
        sj_count=sj_hi.copy(),
        sj_count_lo=np.zeros((n, 2)),
        sj_count_hi=sj_hi,
        route_rate_lo=np.zeros((n, 2)),
        route_rate_hi=rr_hi,
        unspliced_count=cnt,
        spliced_count=np.zeros((n, 2)),
        left=np.array([-1, 0, 1, 2, 3]),
        right=np.array([1, 2, 3, 4, -1]),
        is_boundary=np.array([False, True, False, True, False]),
        is_exon_region=np.array([False, False, True, False, True]),
        free_pos=fp,
        free_neg=fn,
        exon_pos=np.array([False, False, True, False, True]),
        exon_neg=np.zeros(n, bool),
        boundary_flags=flags,
        has_own_composition=np.array([False, False, False, False, True]),
        n_grid=41,
        logodds_window=10.0,
        # where the protocol preserves strand, the full exon's split is evidence
        strand_kept=float(sense != 0.5),
    )


def test_an_empty_exon_piece_beside_a_junction_with_flux_is_a_flux_source():
    """The junction's flux measures the exon's RNA whether or not the exon piece holds a fragment of its own. At an
    empty piece the flux level is built (lower-sided), priced by `step_price` on the piece's zero count (counting alone,
    the rule every hop pays), and emitted from the piece with the flux's own evidence (the spliced count on the route
    rate's opportunity, as one strand column sees it), so the next full node prices the hop as `flux_level` is priced at a
    full exon: the junction's rate against its own strand column. A junction without flux builds nothing and the piece
    forwards as usual.
    """
    from rigel.calibration.messages.transfer import TransferPolicy

    ctx = _empty_piece_ctx()
    pol = TransferPolicy(kappa=0.99)
    room = 40.0 / (0.99 * 0.02)
    prepared = _prepared(pol, ctx)
    lane = prepared.lanes["pos"]
    assert lane.empty[2], "the piece must be EMPTY for this gate to test anything"
    assert lane.serves(2, 3) and lane.serves(3, 4)
    own = lane.own_level[2]
    assert own is not None, "no flux level at the empty piece: the source was skipped"
    assert np.all(np.diff(own) >= -1e-12), "the flux level is lower-sided"
    assert lane.flux_at(2, 0) is not None  # its junction, slot 1, is on its left
    # the price is `step_price` on the piece's own (zero) count: counting alone, both counts
    v = R.step_price(40.0, 40.0 / 0.02, 0.0, 0.0)
    np.testing.assert_allclose(own, R.flux_level(lane.u, 40.0, 0.02, lane.rho_ref, v), atol=1e-12)
    # the piece emits its level with the flux's evidence (the empty boundary beyond it does not price)
    sent = _hop(prepared, 2, 3).level_rna_pos
    assert sent.present[3]
    assert sent.count[3] == 40.0 and not sent.has_evidence[3]
    assert sent.opportunity[3] == pytest.approx(room, rel=1e-12)
    np.testing.assert_allclose(sent.profile[3], R.lower_side(own), atol=1e-12)
    # then through the empty boundary unchanged, and priced at the full exon by the junction's rate against the exon's
    # own column
    table = Received.empty(5, int(ctx.n_grid))
    _hop(prepared, 2, 3, table)
    assert table.level_rna_pos.present[3] and table.level_rna_pos.count[3] == 40.0
    _hop(prepared, 3, 4, table)
    assert table.level_rna_pos.present[4]
    got = table.level_rna_pos.profile[4]
    v4 = R.step_price(40.0, room, float(lane.count[4]), float(lane.a[4]))
    np.testing.assert_allclose(got, R.blur_row(R.lower_side(own), lane.u, v4), atol=1e-9)
    # a junction without flux builds no source, and the empty piece forwards nothing
    no_flux = _prepared(TransferPolicy(kappa=0.99), _empty_piece_ctx(flux=0.0, rate=0.0))
    assert no_flux.lanes["pos"].own_level[2] is None
    assert not _hop(no_flux, 2, 3).level_rna_pos.present[3]


@pytest.mark.parametrize("kappa", [0.99, 0.7, 0.5])
def test_a_level_past_an_empty_piece_has_no_disagreement_when_the_pair_agrees_in_strand_units(
    kappa,
):
    """The junction's flux is RNA of a known strand, whole. The next full exon is read on one strand column, which holds
    the protocol's share of that strand's RNA. Where the exon's density is the junction's rate the two agree, so the level
    that crosses the empty piece between them pays the two counts' own noise and nothing more, whatever that share
    is."""
    from rigel.calibration.messages.transfer import TransferPolicy

    ctx = _empty_piece_ctx(flux=40.0, rate=400.0 / 800.0, sense=kappa)
    prepared = _prepared(TransferPolicy(kappa=kappa), ctx)
    lane = prepared.lanes["pos"]
    table = Received.empty(5, int(ctx.n_grid))
    _hop(prepared, 2, 3, table)
    _hop(prepared, 3, 4, table)
    counting = float(R.count_logvar(40.0) + R.count_logvar(400.0 * kappa))
    expected = R.blur_row(R.lower_side(lane.own_level[2]), lane.u, counting)
    np.testing.assert_allclose(table.level_rna_pos.profile[4], expected, atol=1e-9)


# ══════════════════════════════════════════════════════════════════════════════════════════════════════
# The RNA lanes exist whenever their own coordinate exists, independent of anything else
# ══════════════════════════════════════════════════════════════════════════════════════════════════════
#
# A single-exon TB− over a two-exon TA+ must still deliver its RNA level, and three unrelated conditions could each
# disable the lanes: the intron factory having no rows (no coarse intron in the chain), the gDNA lane having no
# coordinate (a gDNA-free library), and the + strand having no coordinate (TA+'s exons are both AMBIG, so no
# single-strand + exon anywhere). A whole chromosome never shows any of the three, so only a small chain like this
# exercises them.


def _neg_only_ctx():
    """The empty-piece chain mirrored onto the − strand at slots 0..4 with a both-stranded exon appended: TB− has a
    single-strand exon (slot 4) whose own claim is a − level, and the + strand has no single-strand exon anywhere, so
    the library's + coordinate is zero."""

    from rigel.calibration.splice_graph import FLAG_ACCEPTOR_POS

    n = 7
    fn = np.array([True, True, True, True, True, True, True])
    flags = np.zeros(n, np.uint16)
    flags[1] = FLAG_ACCEPTOR_POS
    n_slot = np.array([300.0, 25.0, 0.0, 0.0, 400.0, 30.0, 500.0])
    cnt = np.stack([n_slot * 0.1, n_slot * 0.9], axis=1)  # the RNA reads on the − column
    a_g = np.array([3000.0, 200.0, 40.0, 200.0, 800.0, 200.0, 900.0])
    a_r = np.array([3000.0, 200.0, 0.0, 200.0, 800.0, 200.0, 900.0])
    return BlockContext(
        eff_gdna=a_g,
        eff_rna=a_r,
        sj_count=np.zeros((n, 2)),
        sj_count_lo=np.zeros((n, 2)),
        sj_count_hi=np.zeros((n, 2)),
        route_rate_lo=np.zeros((n, 2)),
        route_rate_hi=np.zeros((n, 2)),
        unspliced_count=cnt,
        spliced_count=np.zeros((n, 2)),
        left=np.array([-1, 0, 1, 2, 3, 4, 5]),
        right=np.array([1, 2, 3, 4, 5, 6, -1]),
        is_boundary=np.array([False, True, False, True, False, True, False]),
        is_exon_region=np.array([False, False, True, False, True, False, True]),
        free_pos=np.array([False, False, False, False, False, True, True]),
        free_neg=fn,
        exon_pos=np.array([False, False, False, False, False, False, True]),
        exon_neg=np.array([False, False, True, False, True, False, True]),
        boundary_flags=flags,
        has_own_composition=np.array([False, False, False, False, True, False, False]),
        n_grid=41,
        logodds_window=10.0,
        strand_kept=1.0,
    )


def test_the_rna_lanes_are_built_without_a_gdna_lane():
    """A gDNA-free library has no gDNA level coordinate and so no gDNA lane; its RNA lanes have their own coordinates
    and must exist. With a positive gDNA density the gDNA lane joins them."""
    from rigel.calibration.messages.transfer import TransferPolicy, Library

    pol = TransferPolicy(kappa=0.99)
    ctx = _neg_only_ctx()
    lib = pol.library(ctx)
    assert lib.rho_rna > 0.0, "the gate's premise: the RNA coordinate exists"
    gdna_free = Library(0.0, lib.rho_rna, lib.split_kept)
    prepared = _prepared(pol, ctx, gdna_free)
    assert "gdna" not in prepared.lanes
    assert "neg" in prepared.lanes, "the − lane died with the gDNA lane"
    assert "gdna" in _prepared(pol, ctx, lib).lanes


def test_a_strands_level_reaches_the_cube_when_the_other_strand_has_no_coordinate():
    """TB−'s level must reach the both-stranded exon (slot 6) although the + strand has no single-strand exon anywhere,
    so no coordinate and no source: the delivery reads whichever RNA lane holds something."""
    from rigel.calibration.messages.transfer import TransferPolicy

    pol = TransferPolicy(kappa=0.99)
    ctx = _neg_only_ctx()
    prepared = _prepared(pol, ctx)
    assert prepared.lanes["pos"].rho_ref > 0.0, "one coordinate serves both strands"
    K = int(ctx.n_grid)
    from_left, from_right = Received.empty(7, K), Received.empty(7, K)
    from_left.has_neighbour[6] = True
    u = prepared.lanes["neg"].u
    from_left.level_rna_neg.write(6, -0.5 * np.maximum(0.0, (0.0 - u) / 0.3) ** 2, 400.0, 800.0)
    cube = prepared.solve(from_left, from_right).cube_rows
    assert cube is not None and 6 in cube.slot, (
        "the − level held at the both-stranded exon was not delivered"
    )
    r = list(cube.slot).index(6)
    assert cube.has_neg[r] and not cube.has_pos[r]


def test_a_junctions_flux_is_a_source_when_the_strand_has_no_single_strand_exon():
    """TA+'s exons are both both-stranded, so + has no single-strand exon. A level is absolute and the coordinate only
    an origin, so one RNA coordinate serves both strands: the + junction's certified flux is built at the exon and
    delivered into its cube. The same context with no spliced fragments at the junction builds no + level.
    """
    import dataclasses

    from rigel.calibration.messages.transfer import TransferPolicy
    from rigel.calibration.splice_graph import FLAG_ACCEPTOR_POS

    pol = TransferPolicy(kappa=0.99)
    base = _neg_only_ctx()
    flags = base.boundary_flags.copy()
    flags[5] = FLAG_ACCEPTOR_POS  # the + junction's acceptor, its exon (slot 6) to the right
    sj_hi, rr_hi = np.zeros((7, 2)), np.zeros((7, 2))
    sj_hi[5, 0], rr_hi[5, 0] = 40.0, 0.02
    with_rna = dataclasses.replace(
        base, boundary_flags=flags, sj_count=sj_hi.copy(), sj_count_hi=sj_hi, route_rate_hi=rr_hi
    )
    prepared = _prepared(pol, with_rna)
    lane = prepared.lanes["pos"]
    assert lane.own_level[6] is not None, "the + junction's flux built no level at its exon"
    K = int(with_rna.n_grid)
    cube = prepared.solve(Received.empty(7, K), Received.empty(7, K)).cube_rows
    assert cube is not None and 6 in cube.slot, "the + flux level was not delivered"
    assert cube.has_pos[list(cube.slot).index(6)]
    without_rna = _prepared(pol, base)
    assert without_rna.lanes["pos"].own_level[6] is None


def _flux_pair_ctx(kappa: float):
    """Three slots, hand-built: an intron of ``+`` | its acceptor carrying 40 spliced crossings at a route rate of
    0.1/bp | a full single-strand ``+`` exon holding 200 unspliced fragments on 2,000 bp of RNA opportunity (0.1/bp, so
    the pair agrees in whole-strand units), and no gDNA anywhere. The exon's reads sit on the two genome-strand columns
    by the protocol's ``kappa``, and nothing else in the chain depends on it."""
    from rigel.calibration.splice_graph import FLAG_ACCEPTOR_POS

    n = 3
    flags = np.zeros(n, np.uint16)
    flags[1] = FLAG_ACCEPTOR_POS
    n_slot = np.array([300.0, 25.0, 200.0])
    cnt = np.stack([n_slot * kappa, n_slot * (1.0 - kappa)], axis=1)
    a_g = np.array([3000.0, 200.0, 2000.0])
    a_r = np.array([3000.0, 200.0, 2000.0])
    sj_hi = np.zeros((n, 2))
    rr_hi = np.zeros((n, 2))
    sj_hi[1, 0], rr_hi[1, 0] = 40.0, 0.1
    return BlockContext(
        eff_gdna=a_g,
        eff_rna=a_r,
        sj_count=sj_hi.copy(),
        sj_count_lo=np.zeros((n, 2)),
        sj_count_hi=sj_hi,
        route_rate_lo=np.zeros((n, 2)),
        route_rate_hi=rr_hi,
        unspliced_count=cnt,
        spliced_count=np.zeros((n, 2)),
        left=np.array([-1, 0, 1]),
        right=np.array([1, 2, -1]),
        is_boundary=np.array([False, True, False]),
        is_exon_region=np.array([False, False, True]),
        free_pos=np.ones(n, bool),
        free_neg=np.zeros(n, bool),
        exon_pos=np.array([False, False, True]),
        exon_neg=np.zeros(n, bool),
        boundary_flags=flags,
        has_own_composition=np.zeros(n, bool),
        n_grid=41,
        logodds_window=10.0,
        strand_kept=float(kappa > 0.5),
    )


def test_the_flux_price_has_no_disagreement_when_the_pair_agrees_in_strand_units():
    """A junction's flux is whole-strand RNA of a known strand, and its route rate a whole-strand density; the exon's
    reads land on the two genome-strand columns by the protocol's kappa. When the exon's strand-s RNA density equals the
    junction's rate the pair agrees, so the hop's price is the counting of the two counts and nothing more, at every
    kappa. A column count read on the exon's whole opportunity would be priced against the whole-strand rate as a
    log(kappa)² disagreement that is not there.
    """
    from rigel.calibration.messages.transfer import TransferPolicy

    for kappa in (0.99, 0.7, 0.5):
        ctx = _flux_pair_ctx(kappa)
        lane = _prepared(TransferPolicy(kappa=kappa), ctx).lanes["pos"]
        got = lane.flux_at(2, 0)
        assert got is not None, "no flux level at the exon"
        # the price the agreement owes: the junction's counting and the exon's column count's counting
        v = float(R.count_logvar(40.0) + R.count_logvar(ctx.unspliced_count[2, 0]))
        expected = R.flux_level(lane.u, 40.0, 0.1, lane.rho_ref, v)
        np.testing.assert_allclose(got, expected, atol=1e-9, err_msg=f"kappa = {kappa}")
