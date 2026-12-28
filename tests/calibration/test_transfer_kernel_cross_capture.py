"""Regression tests for cross-capture RNA level transfer (Issue #135). A level crosses as a lower limit alone
(``test_transfer_rna_lanes.py``); these tests are of its price and of which limits may cross.

Covers:
- Strand-symmetric opposite-strand dominance on both ``+`` and ``-`` lanes:
  when opposite-strand RNA decisively dominates either side (Beta(1, 1) vs
  p = 1/2 Binomial Bayes factor > 1), ``lane_receive`` prices the hop on the
  column counts themselves (``step_price``).
- Observable-interval disagreement pricing across all four quadrants of the
  strand splits ``(n_s, n_x)`` when neither side is dominated, two strand-balanced
  nodes (``n_s <= 0, n_x <= 0``) at counting alone.
- Weak vs strong capture transitions across an opposite-strand terminus.
- Exact Binomial Bayes factor floor certification, at even odds: uncertified coin-flip
  strand dips (``log BF_10 <= 0``) are never sent (preventing false
  ``cube.has_{pos,neg}`` exclusion of ``psi``'s tilt atom, as in ``d1/sub50``
  ``TTC28-AS1``), while certified RNA floors and certified junction-flux
  floors are preserved.
- ``cube_row`` flat-row guard (``!is_flat(dest, K)``).
- End-to-end multi-slot chain symmetry on ``+`` and ``-`` orientations.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.special import betaln, expit, gammaln, polygamma

from _transfer_harness import (
    BlockContext,
    Faces,
    LevelLane,
    Prepared,
    Received,
    RowTable,
    _bits,
    _hop,
    _lane_prepared,
    _native_passes,
    _prepared,
)
from _synthetic import make_chain_parts
from rigel._solve_impl import testing as R
from rigel.calibration.diagnostics import SweepDiagnostics
from rigel.calibration.effective_length import contained_eff_length
from rigel.calibration.gdna_density import BackgroundLaw
from rigel.calibration.messages.transfer import TransferPolicy
from rigel.calibration.region_geometry import init_beliefs
from rigel.calibration.signature import (
    BIT_EXON_NEG,
    BIT_EXON_POS,
    BIT_INTRON_NEG,
    BIT_INTRON_POS,
)
from rigel.calibration.splice_graph import FLAG_TES_NEG, FLAG_TSS_POS
from rigel.calibration.strand_balance import StrandBalance
from rigel.calibration.sweep import solve_chain

_U = np.linspace(-8.0, 8.0, 61)
#: A level as a node holds it: a lower limit.
_LEVEL = R.lower_side(-0.5 * ((_U + 2.0) / 0.35) ** 2)


def _two_node_lane(name: str, count, a, other=None, own_0=None, empty_0=True):
    """Build a 2-node RNA lane for testing single-hop emit/receive on either strand."""
    own = RowTable(2, _U.shape[0])
    if own_0 is not None:
        own[0] = own_0
    return LevelLane(
        name,
        _U,
        _U,
        0.5,
        np.asarray(count, np.float64),
        np.asarray(a, np.float64),
        np.array([empty_0, False]),
        own,
        _bits(2, [(0, 1)]),
        other=None if other is None else np.asarray(other, np.float64),
    )


def _run_receive_hop(name: str, count, a, other, prof=_LEVEL):
    """Run hop 0 -> 1 where node 0 holds ``prof`` with ``(count[0], a[0], other[0])`` as its evidence."""
    lane = _two_node_lane(name, count, a, other=other, empty_0=True)
    held = Received.empty(2, _U.shape[0])
    lv = held.level_rna_pos if name == "pos" else held.level_rna_neg
    if other is None:
        lv.write(0, prof, float(count[0]), float(a[0]))
    else:
        c0, o0 = float(count[0]), float(other[0])
        lv.write(0, prof, c0, float(a[0]), c0 - o0, c0 + o0)
    _hop(_lane_prepared(lane, [-1, 0], [1, -1]), 0, 1, held)
    assert lv.present[1]
    return lv.profile[1]


def _run_emit_and_receive_hop(name: str, count, a, other, own_0):
    """Run full emit+receive hop 0 -> 1 from a non-empty source node 0 carrying ``own_0``."""
    lane = _two_node_lane(name, count, a, other=other, own_0=own_0, empty_0=False)
    held = Received.empty(2, _U.shape[0])
    _hop(_lane_prepared(lane, [-1, 0], [1, -1]), 0, 1, held)
    lv = held.level_rna_pos if name == "pos" else held.level_rna_neg
    return lv.present[1], (lv.profile[1] if lv.present[1] else None)


@pytest.mark.parametrize("strand", ["pos", "neg"])
@pytest.mark.parametrize(
    "case,count,a,other",
    [
        # Uncaptured strand-balanced intron -> captured opposite-strand exon (HPS4 / MTMR3 motif):
        # receiver is dominated by opposite-strand RNA.
        ("receiver_dominated", [10.0, 20.0], [2000.0, 200.0], [12.0, 5000.0]),
        # Captured opposite-strand exon -> uncaptured strand-balanced intron (reverse direction):
        # sender is dominated by opposite-strand RNA.
        ("sender_dominated", [20.0, 10.0], [200.0, 2000.0], [5000.0, 12.0]),
    ],
)
def test_opposite_strand_dominance_prices_on_the_columns(strand, case, count, a, other):
    """When opposite-strand RNA decisively dominates either side of a hop, the strand split no longer measures
    this strand's RNA: the hop prices by ``step_price`` on the column counts, identically on both ``+`` and
    ``-`` lanes."""
    got = _run_receive_hop(strand, count, a, other)
    want = R.blur_row(_LEVEL, _U, R.step_price(count[0], a[0], count[1], a[1]))
    np.testing.assert_allclose(got, want, atol=1e-11, err_msg=case)


def test_opposite_strand_dominance_is_exactly_strand_symmetric():
    """Exact mirror symmetry between ``+`` and ``-`` lanes on identical (count, other) inputs."""
    pos_got = _run_receive_hop("pos", [10.0, 25.0], [2000.0, 200.0], [11.0, 4000.0])
    neg_got = _run_receive_hop("neg", [10.0, 25.0], [2000.0, 200.0], [11.0, 4000.0])
    np.testing.assert_array_equal(pos_got, neg_got)


def test_weak_vs_strong_capture_step_under_opposite_strand_dominance():
    """Of a weak (2x) and a strong (500x) capture cliff into a slot that opposite-strand RNA dominates, the stronger
    pays a strictly larger step price."""
    weak = _run_receive_hop("neg", [60.0, 12.0], [1000.0, 100.0], [15.0, 2000.0])
    strong = _run_receive_hop("neg", [60.0, 300.0], [1000.0, 10.0], [15.0, 50000.0])
    v_weak = R.step_price(60.0, 1000.0, 12.0, 100.0)
    v_strong = R.step_price(60.0, 1000.0, 300.0, 10.0)
    assert v_strong > v_weak + 5.0
    np.testing.assert_allclose(weak, R.blur_row(_LEVEL, _U, v_weak), atol=1e-11)
    np.testing.assert_allclose(strong, R.blur_row(_LEVEL, _U, v_strong), atol=1e-11)
    assert weak[-1] == pytest.approx(0.0, abs=1e-12)
    assert strong[-1] == pytest.approx(0.0, abs=1e-12)
    assert strong[0] > weak[0] + 1.0


@pytest.mark.parametrize("strand", ["pos", "neg"])
def test_four_quadrants_without_dominance_price_interval_disagreement(strand):
    """When opposite-strand RNA dominates neither side:
    - Q4 (balanced -> balanced, same-strand intron): priced at counting alone.
    - Q2 (balanced -> asymmetric with n_x/a_x > m_s/a_s): pays interval-disagreement cliff price.
    - Q2 compatible (balanced -> asymmetric with n_x/a_x <= m_s/a_s): pays counting alone.
    - Q3 (asymmetric -> balanced with m_x/a_x < n_s/a_s): pays interval-disagreement cliff price.
    """
    q4 = _run_receive_hop(strand, [5.0, 367.0], [277.0, 223.0], [8.0, 400.0])
    v_q4 = float(polygamma(1, 5.5) + polygamma(1, 367.5))
    np.testing.assert_allclose(q4, R.blur_row(_LEVEL, _U, v_q4), atol=1e-10)

    q2_cliff = _run_receive_hop(strand, [2.0, 200.0], [2000.0, 200.0], [3.0, 10.0])
    l_q2 = (np.log(190.0) - np.log(200.0)) - (np.log(2.0) - np.log(2000.0))
    v_q2_count = float(polygamma(1, 2.5) + polygamma(1, 200.5))
    v_q2 = v_q2_count + max(0.0, l_q2**2 - (float(polygamma(1, 2.5)) + 210.0 / 190.0**2))
    assert v_q2 > v_q2_count + 40.0
    np.testing.assert_allclose(q2_cliff, R.blur_row(_LEVEL, _U, v_q2), atol=1e-10)

    q2_ok = _run_receive_hop(strand, [100.0, 50.0], [100.0, 1000.0], [102.0, 10.0])
    v_q2_ok = float(polygamma(1, 100.5) + polygamma(1, 50.5))
    np.testing.assert_allclose(q2_ok, R.blur_row(_LEVEL, _U, v_q2_ok), atol=1e-10)

    q3_cliff = _run_receive_hop(strand, [200.0, 2.0], [200.0, 2000.0], [10.0, 3.0])
    l_q3 = (np.log(2.0) - np.log(2000.0)) - (np.log(190.0) - np.log(200.0))
    v_q3_count = float(polygamma(1, 200.5) + polygamma(1, 2.5))
    v_q3 = v_q3_count + max(0.0, l_q3**2 - (210.0 / 190.0**2 + float(polygamma(1, 2.5))))
    assert v_q3 > v_q3_count + 40.0
    np.testing.assert_allclose(q3_cliff, R.blur_row(_LEVEL, _U, v_q3), atol=1e-10)

    q3_ok = _run_receive_hop(strand, [100.0, 50.0], [1000.0, 100.0], [40.0, 52.0])
    v_q3_ok = float(polygamma(1, 100.5) + polygamma(1, 50.5))
    np.testing.assert_allclose(q3_ok, R.blur_row(_LEVEL, _U, v_q3_ok), atol=1e-10)


@pytest.mark.parametrize("strand", ["pos", "neg"])
def test_a_strand_split_is_evidence_for_rna_at_even_odds(strand):
    """A level that rests on the strand split alone crosses where the split is likelier under any RNA share alike than as
    a fair coin's, and nowhere else."""
    dip = np.where(_U <= 0.0, -6.0 * (_U / 8.0) ** 2, -5.0 * _U**2)
    sent, odds = [], []
    for more in range(4, 40):
        for less in range(0, more, 3):
            crossed, _ = _run_emit_and_receive_hop(
                strand, [more, 500.0], [200.0, 200.0], [less, 500.0], dip
            )
            sent.append(crossed)
            odds.append(betaln(more + 1, less + 1) + (more + less) * np.log(2.0))
    odds = np.array(odds)
    np.testing.assert_array_equal(sent, odds > 0.0)
    assert min(np.sum((odds > 0.0) & (odds < 1.0)), np.sum((odds < 0.0) & (odds > -1.0))) > 10


@pytest.mark.parametrize("strand", ["pos", "neg"])
def test_an_uncertified_coin_flip_floor_is_not_sent_and_a_certified_one_is(
    strand,
):
    """Exact Beta(1, 1) Binomial Bayes factor guard on what a slot may send:
    - Uncertified coin-flip count dip ``(117, 95)`` (``log BF_10 = -1.32 < 0``, ``TTC28-AS1``
      ``B=21221`` motif) is suppressed.
    - Certified strand excess ``(50, 20)`` (``log BF_10 > 0``) keeps its floor.
    """
    coin_prof = np.where(_U <= 0.0, -1.10 * ((0.0 - _U) / 8.0) ** 2, -5.0 * (_U**2))
    present, _prof = _run_emit_and_receive_hop(
        strand,
        [117.0, 500.0],
        [200.0, 200.0],
        [95.0, 500.0],
        coin_prof,
    )
    assert not present, "uncertified coin-flip floor must not be emitted"

    cert_prof = np.where(_U <= 0.0, -6.0 * ((0.0 - _U) / 8.0) ** 2, -5.0 * (_U**2))
    present_c, prof_c = _run_emit_and_receive_hop(
        strand,
        [50.0, 500.0],
        [200.0, 200.0],
        [20.0, 500.0],
        cert_prof,
    )
    assert present_c and prof_c is not None
    assert prof_c[0] < -1.0 and prof_c[-1] == pytest.approx(0.0, abs=1e-12)

    dominated_cert = _run_receive_hop(
        strand,
        [50.0, 20.0],
        [200.0, 200.0],
        [20.0, 5000.0],
        prof=R.lower_side(cert_prof),
    )
    assert dominated_cert[0] < -1.0 and dominated_cert[-1] == pytest.approx(0.0, abs=1e-12)


def test_cube_row_ignores_flat_held_profiles():
    """``cube_row`` must not set ``has_pos``/``has_neg`` when the intersected profile is flat,
    preventing zero-information rows from falsely excluding ``psi``'s boundary tilt atom."""
    K = 41
    lam = np.linspace(-6.0, 6.0, K)
    n_u = np.array([50.0, 400.0])
    a_r = np.array([100.0, 100.0])
    empty = np.zeros(2, bool)
    none = _bits(2, [])
    no_levels = RowTable(2, K)
    pos = LevelLane("pos", lam, lam, 0.5, n_u / 2, a_r, empty, no_levels, none, total=n_u)
    neg = LevelLane("neg", lam, lam, 0.5, n_u / 2, a_r, empty, no_levels, none, total=n_u)
    gd = LevelLane("gdna", lam, lam, 0.5, n_u, a_r, empty, no_levels, none)
    prep = Prepared.hand_built(
        RowTable(2, K),
        Faces(lam, np.array([-1, 0]), np.array([1, -1])),
        {"gdna": gd, "pos": pos, "neg": neg},
        np.ones(2, bool),
        np.array([False, True]),
    )
    from_left, from_right = Received.empty(2, K), Received.empty(2, K)
    from_left.has_neighbour[1] = True
    from_left.level_rna_neg.write(1, np.zeros(K), 25.0, 100.0)
    from_left.level_rna_pos.write(1, -0.5 * np.maximum(0.0, (0.5 - lam) / 0.2) ** 2, 25.0, 100.0)
    cube = prep.solve(from_left, from_right).cube_rows
    assert cube is not None and list(cube.slot) == [1]
    assert bool(cube.has_pos[0]) is True
    assert bool(cube.has_neg[0]) is False

    from_left2 = Received.empty(2, K)
    from_left2.has_neighbour[1] = True
    from_left2.level_rna_pos.write(1, np.zeros(K), 25.0, 100.0)
    from_left2.level_rna_neg.write(1, np.zeros(K), 25.0, 100.0)
    cube2 = prep.solve(from_left2, from_right).cube_rows
    assert cube2 is None or len(cube2.slot) == 0


def _cross_capture_chain(
    active_strand: str,
    neighbor_counts: tuple[float, float],
    ambig_counts: tuple[float, float],
):
    """Build a 3-slot chain: single-strand intron | opposite-strand TSS/TES | captured AMBIG exon.

    ``active_strand`` is the intron's strand (``"neg"`` reproduces the HPS4/MTMR3/TTC28-AS1
    orientation, ``"pos"`` is its exact strand mirror). Counts are given as
    ``(own_strand_count, opposite_strand_count)`` and mapped onto ``(+, -)`` columns accordingly.
    """
    is_neg = active_strand == "neg"

    def col(own_c: float, opp_c: float) -> list[float]:
        return [opp_c, own_c] if is_neg else [own_c, opp_c]

    cnt = np.array(
        [
            col(*neighbor_counts),
            col(
                max(1.0, 0.05 * neighbor_counts[0]),
                max(1.0, 0.05 * neighbor_counts[1]),
            ),
            col(*ambig_counts),
        ],
        dtype=np.float64,
    )
    pair = np.zeros((3, 2), dtype=np.float64)
    return BlockContext(
        eff_gdna=np.array([3000.0, 200.0, 250.0]),
        eff_rna=np.array([3000.0, 200.0, 250.0]),
        unspliced_count=cnt,
        spliced_count=pair.copy(),
        sj_count=pair.copy(),
        sj_count_lo=pair.copy(),
        sj_count_hi=pair.copy(),
        route_rate_lo=pair.copy(),
        route_rate_hi=pair.copy(),
        left=np.array([-1, 0, 1]),
        right=np.array([1, 2, -1]),
        is_boundary=np.array([False, True, False]),
        is_exon_region=np.array([False, False, True]),
        free_pos=np.array([not is_neg, not is_neg, True]),
        free_neg=np.array([is_neg, is_neg, True]),
        exon_pos=np.array([False, False, is_neg]),
        exon_neg=np.array([False, False, not is_neg]),
        boundary_flags=np.array([0, FLAG_TSS_POS if is_neg else FLAG_TES_NEG, 0], np.uint16),
        strand_kept=1.0,
        has_own_composition=np.array([True, True, False]),
        n_grid=101,
        logodds_window=10.0,
    )


@pytest.mark.parametrize("strand", ["neg", "pos"])
def test_end_to_end_chain_uncaptured_intron_never_caps_captured_opposite_exon(strand):
    """End-to-end ``TransferPolicy`` + ``_native_passes`` + ``solve`` on the HPS4/MTMR3 motif and
    its exact ``+``-strand mirror: an uncaptured strand-balanced intron beside a captured opposite-strand
    exon must never deliver an upper bound on the intron's lane at the AMBIG exon."""
    ctx = _cross_capture_chain(strand, neighbor_counts=(5.0, 6.0), ambig_counts=(50.0, 10000.0))
    policy = TransferPolicy(0.99)
    lib = policy.library(ctx)
    prep = _prepared(policy, ctx, lib)
    received = _native_passes(prep, ctx)
    delivered = prep.solve(*received)

    lv_left = received[0].level_rna_neg if strand == "neg" else received[0].level_rna_pos
    if lv_left.present[2]:
        assert lv_left.profile[2][-1] == pytest.approx(0.0, abs=1e-12)
        assert np.all(np.diff(lv_left.profile[2]) >= -1e-12)
    cube = delivered.cube_rows
    if cube is not None and len(cube.slot) > 0:
        has_own = cube.has_neg if strand == "neg" else cube.has_pos
        assert not bool(has_own[0])


@pytest.mark.parametrize("strand", ["neg", "pos"])
def test_end_to_end_chain_ttc28_coin_flip_neighbor_does_not_exclude_tilt_atom(strand):
    """End-to-end regression for ``d1/sub50`` ``TTC28-AS1`` (``B=21221`` ``(117, 95)`` neighbor
    into ``(2085, 171321)`` captured AMBIG exon) and its ``+``-strand mirror: the 1.5σ coin-flip
    excess must not deliver a non-flat own-strand profile that hard-excludes ``psi``'s tilt atom."""
    ctx = _cross_capture_chain(
        strand, neighbor_counts=(117.0, 95.0), ambig_counts=(2085.0, 171321.0)
    )
    policy = TransferPolicy(0.99)
    lib = policy.library(ctx)
    prep = _prepared(policy, ctx, lib)
    received = _native_passes(prep, ctx)
    delivered = prep.solve(*received)

    cube = delivered.cube_rows
    if cube is not None and len(cube.slot) > 0:
        has_own = cube.has_neg if strand == "neg" else cube.has_pos
        assert not bool(has_own[0]), "coin-flip neighbor must not deliver a false cube floor"


@pytest.mark.parametrize("strand", ["neg", "pos"])
def test_end_to_end_chain_certified_intron_rna_delivers_one_sided_floor_without_ceiling(
    strand,
):
    """When the intron genuinely carries certified RNA (``(200, 10)``), crossing into a captured
    opposite-strand AMBIG exon (``(150, 10000)``) must preserve the one-sided lower floor while
    stripping the upper bound."""
    ctx = _cross_capture_chain(strand, neighbor_counts=(200.0, 10.0), ambig_counts=(150.0, 10000.0))
    policy = TransferPolicy(0.99)
    lib = policy.library(ctx)
    prep = _prepared(policy, ctx, lib)
    received = _native_passes(prep, ctx)
    delivered = prep.solve(*received)

    cube = delivered.cube_rows
    assert cube is not None and list(cube.slot) == [2]
    has_own = cube.has_neg if strand == "neg" else cube.has_pos
    prof_own = cube.profile_neg[0] if strand == "neg" else cube.profile_pos[0]
    assert bool(has_own[0]) is True
    assert prof_own[-1] == pytest.approx(0.0, abs=1e-12), "upper bound must be stripped"
    assert prof_own[0] < -0.5, "certified RNA floor must survive"
    assert np.all(np.diff(prof_own) >= -1e-12)


def test_unstranded_lane_without_other_column_prices_on_the_counts():
    """Without a live strand split (``other=None``), ``lane_receive`` uses ``step_price`` directly."""
    got = _run_receive_hop("pos", [10.0, 200.0], [2000.0, 200.0], other=None)
    want = R.blur_row(_LEVEL, _U, R.step_price(10.0, 2000.0, 200.0, 200.0))
    np.testing.assert_allclose(got, want, atol=1e-12)


@pytest.mark.parametrize("strand", ["neg", "pos"])
@pytest.mark.parametrize("kappa", [0.01, 0.99])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize(
    "neighbor,expected", [((106, 106), False), ((117, 95), False), ((160, 52), True)]
)
def test_two_hop_count_floor_keeps_its_origin(strand, kappa, reverse, neighbor, expected):
    """A coin-flip excess two slots away makes no floor, whatever the slot between them holds; a certified one does."""
    from dataclasses import fields
    from rigel.calibration.splice_graph import FLAG_TES_POS, FLAG_TSS_NEG

    ctx = _cross_capture_chain(strand, neighbor, (150, 10000))
    ctx.unspliced_count[1] = (6, 5) if strand == "pos" else (5, 6)
    if kappa < 0.5:
        ctx.unspliced_count[:] = ctx.unspliced_count[:, ::-1].copy()
    if reverse:
        for f in fields(ctx):
            row = getattr(ctx, f.name)
            if isinstance(row, np.ndarray) and f.name not in ("left", "right"):
                row[:] = row[::-1].copy()
        ctx.boundary_flags[1] = FLAG_TES_POS if strand == "neg" else FLAG_TSS_NEG
    policy = TransferPolicy(kappa)
    prep = _prepared(policy, ctx, policy.library(ctx))
    received = _native_passes(prep, ctx)
    cube = prep.solve(*received).cube_rows
    slot = 0 if reverse else 2
    has_floor = cube is not None and bool(getattr(cube, "has_" + strand)[cube.slot == slot].any())
    assert has_floor is expected


_CERT_2P5 = -2.5 * np.maximum(0.0, (-2.0 - _U) / 6.0) ** 2


def _run_three_node_certified(
    strand: str, mid_cs: float, mid_co: float, *, claims: bool, reverse: bool
):
    """Run a 3-node pass carrying a 2.5-nat certified floor from node 0 through a noisy middle slot, which
    ``claims`` its own strand dip or states nothing, into an exon that opposite-strand RNA dominates."""
    import math

    own = RowTable(3, _U.shape[0])
    i0, i1, i2 = (2, 1, 0) if reverse else (0, 1, 2)
    own[i0] = _CERT_2P5
    if claims:
        tot = mid_cs + mid_co
        drop = (
            mid_cs * math.log(2.0 * mid_cs / tot)
            + (mid_co * math.log(2.0 * mid_co / tot) if mid_co > 0.0 else 0.0)
            if mid_cs > mid_co
            else 0.0
        )
        own[i1] = np.where(_U <= 0.0, -drop * ((0.0 - _U) / 8.0) ** 2, -5.0 * (_U**2))
    cnt = np.zeros(3)
    oth = np.zeros(3)
    cnt[i0], oth[i0] = 60.0, 15.0
    cnt[i1], oth[i1] = float(mid_cs), float(mid_co)
    cnt[i2], oth[i2] = 150.0, 10000.0
    lane = LevelLane(
        strand,
        _U,
        _U,
        0.5,
        cnt,
        np.full(3, 200.0),
        np.zeros(3, bool),
        own,
        _bits(3, [(i0, i1), (i1, i2)]),
        other=oth,
    )
    prep = _lane_prepared(lane, [-1, 0, 1], [1, 2, -1])
    held = Received.empty(3, _U.shape[0])
    seq = np.array([2, 1, 0] if reverse else [0, 1, 2], np.int64)
    nbr = np.array([1, 2, -1] if reverse else [-1, 0, 1], np.int64)
    held.has_neighbour[seq[1:]] = True
    prep.run_pass(held, seq, nbr, np.zeros(3, bool), backward=reverse)
    lv = held.level_rna_pos if strand == "pos" else held.level_rna_neg
    assert lv.present[i2]
    return lv.profile[i2]


@pytest.mark.parametrize("strand", ["neg", "pos"])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("claims", [False, True])
def test_certified_floor_survives_noisy_middle_slot_across_count_scales(strand, reverse, claims):
    """A certified 2.5-nat floor from node 0 must never be erased by an intermediate slot whose
    uncertified strand dip exceeds 2.5 nats (e.g. ``(25260, 24740)`` with ``max_strand_drop``
    around 2.70 nats), across both strands, both traversal directions, and counts from 10 to 100k."""
    import math

    for cs, co in ((1300.0, 1200.0), (25260.0, 24740.0), (25400.0, 24600.0)):
        prof = _run_three_node_certified(strand, cs, co, claims=claims, reverse=reverse)
        assert prof[0] < -0.5, f"certified floor erased at ({cs}, {co}): {prof[0]}"
        assert prof[-1] == pytest.approx(0.0, abs=1e-12)
        assert np.all(np.diff(prof) >= -1e-12)

    for n in (10, 200, 2500, 50000, 100000):
        depths = []
        for z in (0.0, 1.5, 2.33, 2.7, 3.5):
            d = min(n // 2, int(round(0.5 * z * math.sqrt(n))))
            prof = _run_three_node_certified(
                strand, float(n // 2 + d), float(n - (n // 2 + d)), claims=claims, reverse=reverse
            )
            assert prof[0] < -0.3 and prof[-1] == pytest.approx(0.0, abs=1e-12)
            depths.append(float(prof[0]))
        if n == 50000 and not claims:
            assert float(np.abs(np.diff(depths[1:])).max()) < 0.15


@pytest.mark.parametrize("strand", ["neg", "pos"])
def test_certified_flux_floor_on_noisy_slot_survives_the_hop(strand):
    """A slot carrying a 2.5-nat certified junction-flux floor (``flux_index >= 0``) with noisy
    ``(25260, 24740)`` counts (``max_strand_drop`` > 2.5) must keep its floor across a face."""
    own = RowTable(2, _U.shape[0])
    own[0] = _CERT_2P5
    lane = LevelLane(
        strand,
        _U,
        _U,
        0.5,
        np.array([25260.0, 150.0]),
        np.array([200.0, 200.0]),
        np.array([False, False]),
        own,
        _bits(2, [(0, 1)]),
        other=np.array([24740.0, 10000.0]),
        flux_rows=np.array([_CERT_2P5], dtype=np.float64),
        flux_index=np.array([[0, -1], [-1, -1]], dtype=np.int32),
    )
    prep = _lane_prepared(lane, [-1, 0], [1, -1])
    held = Received.empty(2, _U.shape[0])
    held.has_neighbour[1] = True
    prep.run_pass(
        held,
        np.array([0, 1], np.int64),
        np.array([-1, 0], np.int64),
        np.zeros(2, bool),
        backward=False,
    )
    lv = held.level_rna_pos if strand == "pos" else held.level_rna_neg
    assert (
        lv.present[1]
        and lv.profile[1][0] < -0.5
        and lv.profile[1][-1] == pytest.approx(0.0, abs=1e-12)
    )


#: A 2,000-base region's gDNA fragments, all of 200 bases, and its RNA's, all of 150.
_GDNA_FL, _RNA_FL = np.eye(201)[200], np.eye(151)[150]


def _beside_an_intron(strand, regions, boundaries, expected):
    """Which slots' RNA of ``strand`` a level from their surroundings reaches, and those levels, on a chain of an intron
    of that strand and two exons open to both. Every count is (the intron's strand, the other); ``expected`` is the gDNA
    the background's law expects in the intron, or None where there is no such law."""
    flip = slice(None, None, -1 if strand == "neg" else 1)
    sig = BIT_INTRON_NEG if strand == "neg" else BIT_INTRON_POS
    region_pos, region_neg = np.array(regions, np.float64).T[flip]
    boundary_pos, boundary_neg = np.array(boundaries, np.float64).T[flip]
    parts = make_chain_parts(
        [sig, BIT_EXON_POS | BIT_EXON_NEG, BIT_EXON_POS | BIT_EXON_NEG],
        region_size_bp=2000.0,
        region_pos=region_pos,
        region_neg=region_neg,
        boundary_pos=boundary_pos,
        boundary_neg=boundary_neg,
        gdna_fl=_GDNA_FL,
        rna_fl=_RNA_FL,
    )
    law = None
    if expected is not None:
        S = float(contained_eff_length(np.array([2000.0]), _GDNA_FL)[0])
        law = BackgroundLaw(
            np.log(expected / S), _SIZE, 500, 500.0 * S, _DEPARTURE, expected / S, 500.0
        )
    seen, grid = SweepDiagnostics(), dict(n_grid=101, logodds_window=10.0)
    solve_chain(
        parts.chain,
        parts.statics,
        parts.geometry,
        init_beliefs(parts.statics),
        parts.region_arrays,
        strand=StrandBalance(0.99, 100_000, False),
        policy=TransferPolicy(0.99),
        background=law,
        diagnostics=seen,
        **grid,
    )
    rows = seen.cube_rows
    if rows is None:
        return {}
    has, level = (getattr(rows, name + strand) for name in ("has_", "profile_"))
    return {int(slot): level[i] for i, slot in enumerate(rows.slot) if has[i]}


#: The background law of these chains: hardly scattered, and one object in a thousand departs from it.
_SIZE, _DEPARTURE = 1000.0, 1e-3


@pytest.mark.parametrize("strand", ["neg", "pos"])
def test_an_intron_at_the_background_certifies_nothing_and_an_elevated_one_its_floor(strand):
    """An intron at or below the background, its strand counts a coin flip, sends no floor through a weak boundary to an
    exon that the other strand's RNA dominates. An elevated one, that its strands alone do not certify, sends its floor
    through a noisy exon to the dominated one, as a lower limit; without a background to stand above it sends none."""
    dominated = (150.0, 10000.0)
    assert 2 not in _beside_an_intron(
        strand, [(9.0, 4.0), dominated, dominated], [(117.0, 95.0), dominated], 14.0
    )
    elevated, noisy = (15.0, 10.0), (25260.0, 24740.0)
    regions, boundaries = [elevated, noisy, dominated], [elevated, noisy]
    floor = _beside_an_intron(strand, regions, boundaries, 8.0)[4]
    assert floor[-1] == pytest.approx(0.0, abs=1e-12) and floor[0] < -0.05
    assert 4 not in _beside_an_intron(strand, regions, boundaries, None)


@pytest.mark.parametrize("strand", ["neg", "pos"])
def test_an_introns_abundance_is_evidence_for_rna_at_even_odds(strand):
    """Its strands a coin flip, an intron sends its floor on where its count is likelier under any gDNA share alike than
    with no RNA at all, and nowhere else. The background expects 8 fragments of gDNA there."""
    lam = np.linspace(-10.0, 10.0, 101)
    share = expit(lam)
    cell = np.diff(np.r_[0.0, 0.5 * (share[1:] + share[:-1]), 1.0])
    noisy, dominated = (25260.0, 24740.0), (150.0, 10000.0)
    sent, odds = [], []
    for more in range(4, 16):
        count, mean = 2.0 * more - 1.0, 8.0 / share
        seen = (
            gammaln(count + _SIZE) - gammaln(_SIZE) - gammaln(count + 1.0)
            + _SIZE * np.log(_SIZE / (_SIZE + mean)) + count * np.log(mean / (_SIZE + mean))
        )  # fmt: skip
        seen = np.logaddexp(np.log1p(-_DEPARTURE) + seen, np.log(_DEPARTURE / (count + 1.0)))
        odds.append(np.log(cell @ np.exp(seen)) - seen[-1])
        intron = (float(more), more - 1.0)
        sent.append(
            4 in _beside_an_intron(strand, [intron, noisy, dominated], [intron, noisy], 8.0)
        )
    odds = np.array(odds)
    np.testing.assert_array_equal(sent, odds > 0.0)
    assert np.any((odds > 0.0) & (odds < 1.0)) and np.any((odds < 0.0) & (odds > -1.0))
