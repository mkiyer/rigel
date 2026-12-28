"""Tests for the transfer policy's per-face message builders, every row recomputed on the live toy by a second
implementation so a policy bug cannot go unseen. The row constructors and flag predicates are the native ones
(`_solve_impl.testing`), and a rule is applied to a claim by driving one hop of the native pass
(`_transfer_harness._rule`).

The intron|exon face: the licence refuses unmeasured population changes; the splice-in face map is monotone and capped
by a measured flux, with its width exactly the face's counting variance; the splice-out row is the count form
marginalised over the ratio's counting; the boundary-to-intron licence needs one shared strand; and every row lands at
exactly the licensed slots. The edge and the terminus: the edge's level as a lower limit, and nothing from an edge
nothing crossed; the orientation read from the flag alone; and the junction's flux counted at a terminus where its exon
is outside. The alternative splice site: the flanks from the flag kind, and both flanks' rules. The premise a composition
message is read under is `test_transfer_premise.py`'s.
"""

from __future__ import annotations

import numpy as np
import pytest

from rigel._solve_impl import testing as R
from _transfer_harness import (
    FORWARD,
    SPLICE_OUT,
    TRANSPORT,
    _ctx_of,
    _expected_pairs,
    _full_policy,
    _hop,
    _intron_mask,
    _prepared,
    _rule,
    _kappa_of,
    _strand_row_of,
    _with_alt_splice_sites,
)

#: the nine equal-probability nodes the splice-out marginal is taken on, the kernel's
MARGINAL_NODES = np.asarray(R.MARGINAL_NODES)


# ── the intron|exon face: the licence, the splice-in map and the splice-out row ──────────────────


def _expected_exon_rows(si, ctx, src, lam, strand_of_si=None):
    """The splice-in exon rows recomputed independently of the policy: for every licensed intron|exon face of every
    exon, the intron row pushed through the face map and widened by the face's counting variance."""
    from scipy.special import polygamma

    from rigel.calibration.splice_graph import (
        FLAG_TES_NEG,
        FLAG_TES_POS,
        FLAG_TSS_NEG,
        FLAG_TSS_POS,
    )

    term = FLAG_TSS_POS | FLAG_TSS_NEG | FLAG_TES_POS | FLAG_TES_NEG
    is_bnd = np.asarray(ctx.is_boundary, bool)
    is_exon = np.asarray(ctx.is_exon_region, bool)
    fp, fn = np.asarray(ctx.free_pos, bool), np.asarray(ctx.free_neg, bool)
    is_intron = ~is_bnd & ~is_exon & (fp | fn)
    left = np.asarray(ctx.left, np.int64)
    right = np.asarray(ctx.right, np.int64)
    flags = np.asarray(ctx.boundary_flags, np.uint16)
    n_u = np.asarray(ctx.n_u, np.float64)
    A_g = np.asarray(ctx.eff_gdna, np.float64)
    A_r = np.asarray(ctx.eff_rna, np.float64)
    rr_lo = np.asarray(ctx.route_rate_lo, np.float64).sum(axis=1)
    rr_hi = np.asarray(ctx.route_rate_hi, np.float64).sum(axis=1)
    sc_lo = np.asarray(ctx.sj_count_lo, np.float64).sum(axis=1)
    sc_hi = np.asarray(ctx.sj_count_hi, np.float64).sum(axis=1)
    sig = 1.0 / (1.0 + np.exp(-lam))
    dlam = float(lam[1] - lam[0])
    out = {}
    for e in np.flatnonzero(is_exon):
        add = np.zeros(lam.shape[0])
        live = False
        for b, hi in ((left[e], True), (right[e], False)):
            if b < 0 or not is_bnd[b]:
                continue
            i = left[b] if right[b] == e else right[b]
            if i < 0 or not is_intron[i] or (flags[b] & term):
                continue
            if fp[e] != fp[i] or fn[e] != fn[i]:
                continue
            row_i = src[i]
            if np.ptp(row_i) <= 1e-9 or not (
                n_u[b] > 0 and A_g[b] > 0 and A_r[b] > 0 and A_g[e] > 0 and A_r[e] > 0
            ):
                continue
            # First express the intron's density mixture on the boundary's count frame.
            shift = np.log(A_g[i] / A_r[i]) - np.log(A_g[b] / A_r[b])
            row_b = np.interp(lam + shift, lam, row_i)
            s = float((rr_hi if hi else rr_lo)[b])
            n_s = float((sc_hi if hi else sc_lo)[b])
            le = np.log(n_u[b] * sig / A_g[b] * A_g[e]) - np.log(
                (n_u[b] * (1.0 - sig) / A_r[b] + s) * A_r[e]
            )
            r = np.interp(
                np.interp(lam, le, lam, left=lam[0], right=lam[-1]), lam, row_b - row_b.max()
            )
            v = float(polygamma(1, n_u[b] + 0.5) + polygamma(1, n_s + 0.5))
            half = R.blur_radius(v, dlam)
            x = np.arange(-half, half + 1) * dlam
            kern = np.exp(-0.5 * x * x / v)
            kern /= kern.sum()
            pr = np.convolve(np.pad(np.exp(r - r.max()), half, mode="edge"), kern, mode="valid")
            r = np.log(np.maximum(pr, 1e-300))
            add += r - r.max()
            live = True
        if live:
            out[int(e)] = add - add.max()
    return out


def test_the_face_licence_refuses_unmeasured_population_changes():
    """The licence predicate, tested directly: no terminus-flagged intron|exon face exists on this toy, so the
    integration test cannot falsify the terminus branch and the pure function carries it."""
    from rigel.calibration.splice_graph import (
        FLAG_TES_NEG,
        FLAG_TES_POS,
        FLAG_TSS_NEG,
        FLAG_TSS_POS,
    )

    assert R.face_is_licensed(0, True, False, True, False)
    for flag in (FLAG_TSS_POS, FLAG_TSS_NEG, FLAG_TES_POS, FLAG_TES_NEG):
        assert not R.face_is_licensed(flag, True, False, True, False), (
            f"terminus {flag} must refuse"
        )
    assert not R.face_is_licensed(0, True, False, True, True), "a strand-set change must refuse"
    assert not R.face_is_licensed(0, True, True, False, True), "a strand-set change must refuse"
    assert R.face_is_licensed(0, True, True, True, True), "matching AMBIG sides are licensed"


def test_the_face_map_is_monotone_and_flux_capped():
    """The map lam_e(lam_u) is monotone nondecreasing; a measured spliced density caps the exon's claimable f_g at the
    closed-form ceiling; s = 0 degenerates to a pure shift by the opportunity ratio."""

    lam = np.linspace(-10, 10, 401)
    n_u, A_g_b, A_r_b, A_g_e, A_r_e, s = 40.0, 200.0, 210.0, 800.0, 790.0, 3.0
    le = R.face_map_lambda(lam, n_u, A_g_b, A_r_b, A_g_e, A_r_e, s)
    assert np.all(np.diff(le) >= -1e-12), "the map must be monotone nondecreasing"
    ceiling = np.log(n_u / A_g_b * A_g_e) - np.log(s * A_r_e)
    # the ceiling is a supremum: the grid's last point sits sigma(+L) short of it (~5e-5 nats at L = 10), so approach is
    # asserted at that scale and the cap is asserted hard.
    assert le[-1] == pytest.approx(ceiling, abs=1e-3)
    assert le.max() <= ceiling + 1e-9, "certified flux must CAP the claimable f_g"
    le0 = R.face_map_lambda(lam, n_u, A_g_b, A_r_b, A_g_e, A_r_e, 0.0)
    shift = np.log((A_g_e / A_g_b) / (A_r_e / A_r_b))
    np.testing.assert_allclose(le0, lam + shift, rtol=0, atol=1e-9)


def _lambda_variance(row, lam) -> float:
    """The variance in λ of the profile *row* (log weights on the lattice *lam*)."""
    w = np.exp(row - row.max())
    w /= w.sum()
    m = w @ lam
    return float(w @ (lam * lam) - m * m)


def test_the_ingredient_width_adds_the_counting_variance():
    """A Gaussian factor transported through an identity-shaped map must widen by exactly the face's counting variance
    trigamma(n_u+1/2) + trigamma(n_s+1/2), the delta-method width, which an inverted or mis-scaled kernel cannot fake.
    """
    from scipy.special import polygamma

    lam = np.linspace(-10, 10, 401)
    row = -0.5 * (lam - 0.8) ** 2  # unit-variance Gaussian factor
    n_u, n_s = 9.0, 3.0
    v = float(polygamma(1, n_u + 0.5) + polygamma(1, n_s + 0.5))
    out = R.transport_row(row, lam, lam.copy(), n_u, n_s)  # identity map isolates the width

    assert _lambda_variance(row, lam) == pytest.approx(1.0, rel=0.02)
    assert _lambda_variance(out, lam) == pytest.approx(1.0 + v, rel=0.02), (
        "the width must add exactly the variance"
    )
    assert abs(float(out.max())) < 1e-12


def _expected_splice_out_rows(si, ctx, kappa, lam):
    """The splice-out boundary rows recomputed independently of the policy: for every licensed intron|exon face of every
    exon whose strand channel is live, the exon's conditional-binomial strand row read at the component-specific
    splice-in map, with the measured route rate marginalised over its log-rate counting uncertainty on nine
    equal-probability nodes."""
    from scipy.special import polygamma
    from scipy.stats import norm

    from rigel.calibration.splice_graph import (
        FLAG_TES_NEG,
        FLAG_TES_POS,
        FLAG_TSS_NEG,
        FLAG_TSS_POS,
    )

    term = FLAG_TSS_POS | FLAG_TSS_NEG | FLAG_TES_POS | FLAG_TES_NEG
    is_bnd = np.asarray(ctx.is_boundary, bool)
    is_exon = np.asarray(ctx.is_exon_region, bool)
    fp, fn = np.asarray(ctx.free_pos, bool), np.asarray(ctx.free_neg, bool)
    is_intron = ~is_bnd & ~is_exon & (fp | fn)
    left, right = np.asarray(ctx.left, np.int64), np.asarray(ctx.right, np.int64)
    flags = np.asarray(ctx.boundary_flags, np.uint16)
    n_u = np.asarray(ctx.n_u, np.float64)
    A_g = np.asarray(ctx.eff_gdna, np.float64)
    A_r = np.asarray(ctx.eff_rna, np.float64)
    rr_lo = np.asarray(ctx.route_rate_lo, np.float64).sum(axis=1)
    rr_hi = np.asarray(ctx.route_rate_hi, np.float64).sum(axis=1)
    sc_lo = np.asarray(ctx.sj_count_lo, np.float64).sum(axis=1)
    sc_hi = np.asarray(ctx.sj_count_hi, np.float64).sum(axis=1)
    live = np.asarray(ctx.has_own_composition, bool)
    fg = 1.0 / (1.0 + np.exp(-lam))
    nodes = norm.ppf((np.arange(9) + 0.5) / 9.0)
    out = {}
    for e in np.flatnonzero(is_exon):
        if fp[e] == fn[e] or not live[e]:
            continue
        row_e = _strand_row_of(ctx, kappa, lam, e)
        if np.ptp(row_e) <= 1e-9:
            continue
        for b, hi in ((left[e], True), (right[e], False)):
            if b < 0 or not is_bnd[b]:
                continue
            i = left[b] if right[b] == e else right[b]
            if i < 0 or not is_intron[i] or (flags[b] & term) or fp[e] != fp[i] or fn[e] != fn[i]:
                continue
            n_s = float((sc_hi if hi else sc_lo)[b])
            if not (n_u[b] > 0 and A_g[b] > 0 and A_g[e] > 0 and A_r[b] > 0 and A_r[e] > 0):
                continue
            v = float(polygamma(1, n_s + 0.5) + polygamma(1, n_u[b] + 0.5))
            acc = np.zeros(lam.shape[0])
            for z in nodes:
                s = float((rr_hi if hi else rr_lo)[b]) * np.exp(z * np.sqrt(v))
                m = np.log(n_u[b] * fg / A_g[b] * A_g[e]) - np.log(
                    (n_u[b] * (1 - fg) / A_r[b] + s) * A_r[e]
                )
                acc += np.exp(np.interp(m, lam, row_e, left=row_e[0], right=row_e[-1]))
            r = np.log(np.maximum(acc / nodes.size, 1e-300))
            r -= r.max()
            if np.ptp(r) <= 1e-9:
                continue
            out.setdefault(int(b), np.zeros(lam.shape[0]))
            out[int(b)] += r
    return out


def test_the_splice_out_row_is_the_count_form_widened_by_the_marginal():
    """The splice-out row's three analytic properties: (i) with equal face and region geometry its mode sits at f_b =
    f_E (U+S)/U, the enrichment ratio cancelling; (ii) more gDNA at the boundary than in the exon whenever S > 0, which
    a reversed subtraction cannot give; (iii) the marginal over log rho is wider at a shallow face than at a deep one."""

    lam = np.linspace(-8, 8, 801)
    sig = 1 / (1 + np.exp(-lam))
    f_e = 0.20
    row_e = -0.5 * ((lam - np.log(f_e / (1 - f_e))) / 0.05) ** 2  # a sharp exon belief at f_E

    def _mode_f(r):
        return float(sig[np.argmax(r)])

    deep = R.splice_out_row(
        row_e,
        lam,
        n_u=2000.0,
        n_s=3000.0,
        a_g_b=210.0,
        a_g_e=210.0,
        a_r_b=210.0,
        a_r_e=210.0,
        splice_rate=3000.0 / 210.0,
        nodes=MARGINAL_NODES,
    )
    assert _mode_f(deep) == pytest.approx(f_e * (2000 + 3000) / 2000, abs=0.01)
    assert _mode_f(deep) > f_e
    shallow = R.splice_out_row(
        row_e,
        lam,
        n_u=6.0,
        n_s=9.0,
        a_g_b=210.0,
        a_g_e=210.0,
        a_r_b=210.0,
        a_r_e=210.0,
        splice_rate=9.0 / 210.0,
        nodes=MARGINAL_NODES,
    )
    assert _lambda_variance(shallow, lam) > 3 * _lambda_variance(deep, lam), (
        "a shallow face must deliver a much wider claim"
    )
    assert abs(float(deep.max())) < 1e-12 and abs(float(shallow.max())) < 1e-12
    assert not R.splice_out_row(
        row_e,
        lam,
        n_u=0.0,
        n_s=9.0,
        a_g_b=210.0,
        a_g_e=210.0,
        a_r_b=210.0,
        a_r_e=210.0,
        splice_rate=9.0 / 210.0,
        nodes=MARGINAL_NODES,
    ).any()


def _expected_boundary_rows(si, ctx, kappa, lam):
    """The boundary→intron rows recomputed independently of the policy: for every intron|exon pair whose boundary admits
    the intron's single strand set and whose strands the solver takes as evidence (``own_evidence`` at the boundary, which
    has no abundance row), the boundary's conditional-binomial strand row on the intron's count frame, summed at the
    intron."""
    pairs, _n = _expected_pairs(si)
    fp, fn = np.asarray(ctx.free_pos, bool), np.asarray(ctx.free_neg, bool)
    live = np.asarray(ctx.has_own_composition, bool)
    A_g, A_r = np.asarray(ctx.eff_gdna), np.asarray(ctx.eff_rna)
    out = {}
    for b, i in pairs:
        if fp[b] != fp[i] or fn[b] != fn[i] or fp[b] == fn[b] or not live[b]:
            continue
        row = _strand_row_of(ctx, kappa, lam, b)
        shift = np.log(A_g[b] / A_r[b]) - np.log(A_g[i] / A_r[i])
        row = np.interp(lam + shift, lam, row)
        row -= row.max()
        if np.ptp(row) <= 1e-9:
            continue
        out.setdefault(int(i), np.zeros(lam.shape[0]))
        out[int(i)] += row
    return out


def test_the_boundary_strand_licence_requires_one_shared_strand():
    """The pair predicate, tested directly, since every pair on the integration toy shares one strand: one strand shared
    by both flanks is licensed; an AMBIG pair (whose strand split constrains the tilt, never f_g), a strand-set change
    and an empty boundary refuse."""

    assert R.boundary_shares_strand(True, False, True, False)
    assert R.boundary_shares_strand(False, True, False, True)
    assert not R.boundary_shares_strand(True, True, True, True), "an AMBIG pair must refuse"
    assert not R.boundary_shares_strand(True, False, True, True), "a strand-set change must refuse"
    assert not R.boundary_shares_strand(False, False, True, False), "an empty boundary must refuse"


def test_the_intron_face_carries_the_density_mixture_and_the_face_map(sweep_inputs):
    """The intron's face, as claims and rules: its own claim is its observed strand profile and its rule into each
    boundary preserves density odds (forward); the rule from a licensed face into the exon, applied to the intron's
    claim, equals the independently recomputed splice-in row of that exon; an unlicensed face has no rule into the
    exon."""
    from dataclasses import replace

    from rigel.calibration.messages.transfer import TransferPolicy
    from rigel.calibration.simplex_logodds import logodds_grid

    n_grid = int(sweep_inputs["kw"]["n_grid"])
    window = float(sweep_inputs["kw"]["logodds_window"])
    pairs, _n = _expected_pairs(sweep_inputs)
    assert pairs, "the toy must carry at least one intron|exon pair or this gate proves nothing"
    ctx = _ctx_of(sweep_inputs)
    # Isolate intron-originating claims; other face families have their own integration tests.
    ctx = replace(ctx, has_own_composition=ctx.has_own_composition & _intron_mask(ctx))
    kappa = _kappa_of(sweep_inputs)
    prepared = _prepared(TransferPolicy(kappa=kappa), ctx)
    lam, _ = logodds_grid(n_grid, window)
    src = np.zeros((ctx.n_slots, len(lam)))
    n_claims = 0
    for b, j in pairs:
        assert prepared.faces.kind_at(j, b) == FORWARD, f"pair ({j}, {b}) is not FORWARD"
        if not ctx.has_own_composition[j] or ctx.free_pos[j] == ctx.free_neg[j]:
            assert prepared.own[j] is None
            continue
        src[j] = _strand_row_of(ctx, kappa, lam, j)
        n_claims += 1
        np.testing.assert_allclose(prepared.own[j], src[j], rtol=1e-12, atol=1e-12)
    assert n_claims, "The observed intron claim must actually be exercised"
    exon_rows = _expected_exon_rows(sweep_inputs, ctx, src, lam)
    assert exon_rows, "the toy must license at least one exon face or this gate proves nothing"
    is_exon = np.asarray(ctx.is_exon_region, bool)
    left, right = np.asarray(ctx.left, np.int64), np.asarray(ctx.right, np.int64)
    intron = _intron_mask(ctx)
    for e in np.flatnonzero(is_exon):
        acc = None
        for b in (left[e], right[e]):
            if b < 0 or not prepared.faces.has(b, e):
                continue
            i = left[b] if right[b] == e else right[b]
            claim = _rule(prepared, i, b) if (i >= 0 and intron[i]) else prepared.own[b]
            if claim is None:
                continue
            r = _rule(prepared, b, e, own=claim)
            if r is not None and np.ptp(r) > 1e-9:
                acc = (r - r.max()) if acc is None else acc + (r - r.max())
        if int(e) in exon_rows:
            assert acc is not None, f"exon {e} has no rule where the recompute expects rows"
            np.testing.assert_allclose(
                acc - acc.max(), exon_rows[int(e)], rtol=0, atol=1e-12, err_msg=f"exon {e}"
            )
        else:
            assert acc is None, f"exon {e} received a rule it is not licensed for"


def test_the_exon_and_boundary_own_claims_are_the_strand_rows_and_the_rules_the_maps(
    sweep_inputs,
):
    """The two rules that carry strand claims, as claims and rules: at every licensed face of a strand-live exon the rule
    exon → boundary applied to the exon's claim, summed per boundary as sent, equals the independently
    recomputed splice-out rows; at every intron|exon pair sharing one strand with a live boundary,
    the rule boundary → intron preserves density odds and the boundary's claim, summed per intron, equals
    the independently recomputed strand rows."""
    from rigel.calibration.simplex_logodds import logodds_grid

    pol, n_grid, window = _full_policy(sweep_inputs)
    ctx = _ctx_of(sweep_inputs)
    kappa = _kappa_of(sweep_inputs)
    lam, _ = logodds_grid(n_grid, window)
    prepared = _prepared(pol, ctx)
    is_exon = np.asarray(ctx.is_exon_region, bool)
    left, right = np.asarray(ctx.left, np.int64), np.asarray(ctx.right, np.int64)
    expected = _expected_splice_out_rows(sweep_inputs, ctx, kappa, lam)
    assert expected, (
        "the toy must carry a strand-live exon with a licensed face or this gate proves nothing"
    )
    intron = _intron_mask(ctx)
    got = {}
    for e in np.flatnonzero(is_exon):
        if prepared.own[e] is None:
            continue
        for b in (left[e], right[e]):
            if b < 0 or not prepared.faces.has(e, b):
                continue
            other = left[b] if right[b] == e else right[b]
            if other < 0 or not intron[other]:
                continue  # the terminus and alternative-splice rules leave by exon|exon faces and have their own tests
            r = _rule(prepared, e, b, claim=None)
            if r is not None and np.ptp(r) > 1e-9:
                got[int(b)] = got.get(int(b), 0.0) + (r - r.max())
    assert set(got) == set(expected), set(got) ^ set(expected)
    for b in expected:
        np.testing.assert_allclose(
            got[b] - got[b].max(), expected[b] - expected[b].max(), rtol=0, atol=1e-10
        )
    expected_i = _expected_boundary_rows(sweep_inputs, ctx, kappa, lam)
    assert expected_i, (
        "the toy must carry a strand-live intron|exon pair or this gate proves nothing"
    )
    pairs, _n = _expected_pairs(sweep_inputs)
    got_i = {}
    for b, i in pairs:
        if not prepared.faces.has(b, i) or prepared.own[b] is None:
            continue
        assert prepared.faces.kind_at(b, i) == FORWARD, (
            f"the boundary → intron rule at ({b}, {i}) is not FORWARD"
        )
        got_i[int(i)] = got_i.get(int(i), 0.0) + _rule(prepared, b, i, claim=None)
    assert set(got_i) == set(expected_i), set(got_i) ^ set(expected_i)
    for i in expected_i:
        np.testing.assert_allclose(
            got_i[i] - got_i[i].max(), expected_i[i] - expected_i[i].max(), rtol=0, atol=1e-10
        )


# ── the gene's edge and the terminus rules ────────────────────────────────────────────────────────


def _item5_slots(ctx):
    """The terminus rules' delivery sites (every exon|exon boundary carrying one terminus direction and no sj whose
    outside flank shares its single strand, and that outside exon), derived from the flags alone, so the earlier tests
    can hand these slots to the terminus test."""

    is_bnd = np.asarray(ctx.is_boundary, bool)
    is_exon = np.asarray(ctx.is_exon_region, bool)
    fp, fn = np.asarray(ctx.free_pos, bool), np.asarray(ctx.free_neg, bool)
    left, right = np.asarray(ctx.left, np.int64), np.asarray(ctx.right, np.int64)
    flags = np.asarray(ctx.boundary_flags, np.uint16)
    out = set()
    for b in np.flatnonzero(is_bnd):
        lo, hi = left[b], right[b]
        if lo < 0 or hi < 0 or not (is_exon[lo] and is_exon[hi]):
            continue
        o = R.outside_flank(int(flags[b]), int(lo), int(hi))
        if o is not None and R.boundary_shares_strand(
            bool(fp[b]), bool(fn[b]), bool(fp[o]), bool(fn[o])
        ):
            out |= {int(b), int(o)}
    return out


def _terminus_flags_cleared(ctx):
    """The context with every exon|exon boundary's terminus bits cleared: the terminus rules see none, and every other
    message is unchanged (they read flags at intron|exon faces only)."""
    import dataclasses as _dc

    from rigel.calibration.splice_graph import FLAG_TERMINUS

    is_bnd = np.asarray(ctx.is_boundary, bool)
    is_exon = np.asarray(ctx.is_exon_region, bool)
    left, right = np.asarray(ctx.left, np.int64), np.asarray(ctx.right, np.int64)
    flags = np.asarray(ctx.boundary_flags, np.uint16).copy()
    for b in np.flatnonzero(is_bnd):
        if left[b] >= 0 and right[b] >= 0 and is_exon[left[b]] and is_exon[right[b]]:
            flags[b] &= ~FLAG_TERMINUS
    return _dc.replace(ctx, boundary_flags=flags)


def test_the_terminus_orientation_reads_the_flag_alone():
    """The orientation table, tested directly: a + start or a − end extends genomic-right, so the outside flank is the
    left one; a + end or a − start extends left, so it is the right one; termini pointing both ways or no terminus give
    no side. A splice junction sharing the boundary does not change the side (the sj+terminus case: the four families
    resolve as their terminus does), and a junction with no terminus gives no side.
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

    assert R.outside_flank(FLAG_TSS_POS, 7, 9) == 7
    assert R.outside_flank(FLAG_TES_NEG, 7, 9) == 7
    assert R.outside_flank(FLAG_TES_POS, 7, 9) == 9
    assert R.outside_flank(FLAG_TSS_NEG, 7, 9) == 9
    assert R.outside_flank(FLAG_TSS_POS | FLAG_TES_POS, 7, 9) is None, "both ways: no side"
    assert R.outside_flank(0, 7, 9) is None, "no terminus: no side"
    # the sj+terminus families: the terminus decides, the junction sets where its flux belongs
    assert (
        R.outside_flank(FLAG_TSS_POS | FLAG_ACCEPTOR_POS, 7, 9) == 7
    )  # a start at an exon's low edge
    assert (
        R.outside_flank(FLAG_TES_POS | FLAG_DONOR_POS, 7, 9) == 9
    )  # an end at an exon's high edge
    assert (
        R.outside_flank(FLAG_TSS_NEG | FLAG_DONOR_NEG, 7, 9) == 9
    )  # a − start at an exon's high edge
    assert (
        R.outside_flank(FLAG_TES_NEG | FLAG_ACCEPTOR_NEG, 7, 9) == 7
    )  # a − end at an exon's low edge
    assert (
        R.junction_exon_side(FLAG_TSS_POS | FLAG_ACCEPTOR_POS, 7, 9) == 9
    )  # ACC: the intron is left
    assert (
        R.junction_exon_side(FLAG_TES_POS | FLAG_DONOR_POS, 7, 9) == 7
    )  # DON: the intron is right
    assert R.junction_exon_side(FLAG_TSS_POS, 7, 9) is None
    assert R.junction_exon_side(FLAG_DONOR_POS | FLAG_ACCEPTOR_POS, 7, 9) is None, (
        "junctions both ways"
    )
    # a junction alone gives no side; termini both ways with a junction give none
    assert R.outside_flank(FLAG_DONOR_POS, 7, 9) is None
    assert R.outside_flank(FLAG_ACCEPTOR_NEG | FLAG_DONOR_NEG, 7, 9) is None
    assert R.outside_flank(FLAG_TSS_POS | FLAG_TES_POS | FLAG_ACCEPTOR_POS, 7, 9) is None


def test_a_junctions_flux_is_counted_at_the_terminus_where_its_exon_is_outside(sweep_inputs):
    """The toy with a terminus added to each of its boundaries that carry a junction alone. The junction rules leave the
    face, and the terminus rule serves the outside pair: with the crossing's own spliced fragments, and with the
    junction's flux too where the junction's exon is the outside. Into the inside no composition crosses, and the gDNA
    level does."""
    import dataclasses

    from rigel.calibration.splice_graph import (
        FLAG_JUNCTION,
        FLAG_TERMINUS,
        FLAG_TES_POS,
        FLAG_TSS_POS,
    )

    pol, _g, _w = _full_policy(sweep_inputs)
    ctx = _with_alt_splice_sites(_ctx_of(sweep_inputs))
    is_bnd, is_exon = np.asarray(ctx.is_boundary, bool), np.asarray(ctx.is_exon_region, bool)
    fp, fn = np.asarray(ctx.free_pos, bool), np.asarray(ctx.free_neg, bool)
    left, right = np.asarray(ctx.left, np.int64), np.asarray(ctx.right, np.int64)
    before = np.asarray(ctx.boundary_flags, np.uint16)
    crossing = np.asarray(ctx.spliced_count, np.float64).sum(axis=1)
    flux = np.asarray(ctx.sj_count, np.float64).sum(axis=1)
    seen = {True: 0, False: 0}
    for b in np.flatnonzero(is_bnd):
        lo, hi = int(left[b]), int(right[b])
        if lo < 0 or hi < 0 or not (is_exon[lo] and is_exon[hi]):
            continue
        if not (before[b] & FLAG_JUNCTION) or before[b] & FLAG_TERMINUS or not flux[b] > 0:
            continue
        for terminus in (FLAG_TSS_POS, FLAG_TES_POS):
            flags = before.copy()
            flags[b] |= terminus
            prepared = _prepared(pol, dataclasses.replace(ctx, boundary_flags=flags))
            o = R.outside_flank(int(flags[b]), lo, hi)
            i = lo + hi - o
            assert not prepared.faces.has(b, i) and not prepared.faces.has(i, b)
            assert prepared.lanes["gdna"].serves(b, i) and prepared.lanes["gdna"].serves(i, b)
            if not R.boundary_shares_strand(*map(bool, (fp[b], fn[b], fp[o], fn[o]))):
                continue
            exon_is_outside = R.junction_exon_side(int(flags[b]), lo, hi) == o
            want = crossing[b] + (flux[b] if exon_is_outside else 0.0)
            for rule in (prepared.faces.at(b, o), prepared.faces.at(o, b)):
                assert rule.kind in (TRANSPORT, SPLICE_OUT) and rule.n_s == want
            seen[exon_is_outside] += 1
    assert min(seen.values()) > 0, seen


def test_a_genes_edge_gives_its_exon_the_least_gdna_it_holds(sweep_inputs):
    """No RNA crosses out of a gene, so what crosses its edge is gDNA. The edge's level is its count's Poisson at its own
    opportunity, it reaches the exon through the gDNA lane as a lower limit at the pair's price (capture may lift the
    exon's inside over its edge), and no composition crosses beside it. An edge nothing crossed is uninformative: under
    capture, no fragments does not mean no gDNA."""
    import dataclasses

    pol, _g, _w = _full_policy(sweep_inputs)
    ctx = _ctx_of(sweep_inputs)
    is_exon, terminal = np.asarray(ctx.is_exon_region, bool), np.asarray(ctx.terminal, bool)
    left, right = np.asarray(ctx.left, np.int64), np.asarray(ctx.right, np.int64)
    edges = [
        (int(b), int(e))
        for b in np.flatnonzero(np.asarray(ctx.is_boundary, bool))
        for e, o in ((left[b], right[b]), (right[b], left[b]))
        if e >= 0 and o >= 0 and is_exon[e] and terminal[o]
    ]
    count = np.asarray(ctx.unspliced_count, np.float64).copy()
    for b, _e in edges:
        count[b] = 25.0, 15.0
    prepared = _prepared(pol, dataclasses.replace(ctx, unspliced_count=count))
    lane = prepared.lanes["gdna"]
    served = [(b, e) for b, e in edges if not (lane.empty[b] or lane.empty[e])]
    assert len(served) >= 2
    for b, e in served:
        level = R.poisson_level(lane.u, 40.0, lane.a[b], lane.rho_ref)
        np.testing.assert_allclose(lane.own_level[b], level, rtol=0, atol=1e-12)
        held = _hop(prepared, b, e)
        assert not held.has_composition[e] and held.level_gdna.present[e]
        want = R.lower_side(level)
        price = R.step_price(lane.count[b], lane.a[b], lane.count[e], lane.a[e])
        want = R.blur_row(want, lane.u, price) if price > 0.0 else want
        np.testing.assert_allclose(held.level_gdna.profile[e], want, rtol=0, atol=1e-9)
    for b, _e in edges:
        count[b] = 0.0
    uncrossed = _prepared(pol, dataclasses.replace(ctx, unspliced_count=count))
    for b, e in served:
        assert uncrossed.own[b] is None and uncrossed.lanes["gdna"].own_level[b] is None
        assert not _hop(uncrossed, b, e).level_gdna.present[e]


def test_the_terminus_rules_land_at_the_outside_pair_and_nowhere_once_flags_clear(sweep_inputs):
    """The terminus rules, as claims and rules: at every exon|exon terminus boundary the rule outside exon → boundary
    applied to the exon's claim is the independently recomputed splice-out row with the spliced crossing, and the rule
    boundary → outside exon applied to the boundary's claim is the recomputed face-map row; the rules exist exactly at
    the outside pairs and vanish when the terminus bits are cleared."""
    from rigel.calibration.simplex_logodds import logodds_grid

    pol, n_grid, window = _full_policy(sweep_inputs)
    ctx = _ctx_of(sweep_inputs)
    kappa = _kappa_of(sweep_inputs)
    lam, _ = logodds_grid(n_grid, window)
    prepared = _prepared(pol, ctx)
    is_bnd = np.asarray(ctx.is_boundary, bool)
    is_exon = np.asarray(ctx.is_exon_region, bool)
    left, right = np.asarray(ctx.left, np.int64), np.asarray(ctx.right, np.int64)
    n_u = np.asarray(ctx.n_u, np.float64)
    n_s = np.asarray(ctx.spliced_count, np.float64).sum(axis=1)
    A_g = np.asarray(ctx.eff_gdna, np.float64)
    A_r = np.asarray(ctx.eff_rna, np.float64)
    flags = np.asarray(ctx.boundary_flags)
    flux = np.asarray(ctx.sj_count).sum(axis=1)
    rr_lo = np.asarray(ctx.route_rate_lo).sum(axis=1)
    rr_hi = np.asarray(ctx.route_rate_hi).sum(axis=1)
    live = np.asarray(ctx.has_own_composition, bool)
    sites = _item5_slots(ctx)
    served = 0
    for b in np.flatnonzero(is_bnd & (left >= 0) & (right >= 0)):
        if not (is_exon[left[b]] and is_exon[right[b]]):
            continue
        outs = [
            (s, i)
            for (s, i) in prepared.faces.pairs()
            if (s == b and is_exon[i]) or (i == b and is_exon[s])
        ]
        # every exon|exon boundary on the toy is a served terminus; that no rule exists without a terminus is the
        # cleared-flags check below
        assert int(b) in sites, b
        served += 1
        (o,) = (
            {s if s != b else i for (s, i) in outs} & {int(left[b]), int(right[b])}
            if outs
            else (None,)
        )
        assert o is not None
        _, ex_side = R.junction_flanks(int(flags[b]), int(left[b]), int(right[b]))
        s_out = n_s[b] + (flux[b] if ex_side == o else 0.0)
        rate = n_s[b] / A_r[b]
        if ex_side == o:
            rate += (rr_lo if o == left[b] else rr_hi)[b]
        want = R.splice_out_row(
            _strand_row_of(ctx, kappa, lam, o),
            lam,
            n_u[b],
            s_out,
            A_g[b],
            A_g[o],
            A_r[b],
            A_r[o],
            rate,
            MARGINAL_NODES,
        )
        if live[o] and prepared.own[o] is not None:
            got = _rule(prepared, o, b, claim=None)
            np.testing.assert_allclose(got - got.max(), want - want.max(), rtol=0, atol=1e-10)
        if live[b]:
            le = R.face_map_lambda(lam, n_u[b], A_g[b], A_r[b], A_g[o], A_r[o], rate)
            want_o = R.transport_row(_strand_row_of(ctx, kappa, lam, b), lam, le, n_u[b], s_out)
            got_o = _rule(prepared, b, o, claim=None)
            np.testing.assert_allclose(
                got_o - got_o.max(), want_o - want_o.max(), rtol=0, atol=1e-10
            )
    assert served >= 2, (
        "the toy must carry two served terminus boundaries or this gate proves nothing"
    )
    cleared = _prepared(pol, _terminus_flags_cleared(ctx))
    for b in np.flatnonzero(is_bnd & (left >= 0) & (right >= 0)):
        if is_exon[left[b]] and is_exon[right[b]]:
            assert not any(s == b or i == b for (s, i) in cleared.faces.pairs()), (
                f"rules survive at {b} with no terminus"
            )


# ── the alternative splice site: both flanks ─────────────────────────────────────────────────────


def test_the_junction_flanks_read_the_flag_kind_alone():
    """The flank predicate, tested directly: a DONOR bit puts the intron to the right on either strand (the flags are in
    genomic order), an ACCEPTOR bit to the left; a terminus on the boundary, no junction, or junctions both ways give no
    flanks."""
    from rigel.calibration.splice_graph import (
        FLAG_ACCEPTOR_NEG,
        FLAG_ACCEPTOR_POS,
        FLAG_DONOR_NEG,
        FLAG_DONOR_POS,
        FLAG_TSS_POS,
    )

    assert R.junction_flanks(FLAG_DONOR_POS, 7, 9) == (9, 7)
    assert R.junction_flanks(FLAG_DONOR_NEG, 7, 9) == (9, 7)
    assert R.junction_flanks(FLAG_ACCEPTOR_POS, 7, 9) == (7, 9)
    assert R.junction_flanks(FLAG_ACCEPTOR_NEG, 7, 9) == (7, 9)
    assert R.junction_flanks(FLAG_DONOR_POS | FLAG_TSS_POS, 7, 9) == (None, None), (
        "sj+terminus: its own item"
    )
    assert R.junction_flanks(0, 7, 9) == (None, None)
    assert R.junction_flanks(FLAG_DONOR_POS | FLAG_ACCEPTOR_NEG, 7, 9) == (None, None), (
        "junctions both ways"
    )


def _expected_alt_splice_rows(si, ctx, kappa, lam):
    """The alternative-splice rows recomputed independently of the policy on the patched context: at each junction
    boundary the two flanks' own strand rows through the splice-out map (E with S_b + F, C with S_b) into the boundary,
    and the boundary's own row through the face map into each flank. Keyed by slot; the served ``(boundary, flank)``
    pairs are returned beside."""

    is_bnd = np.asarray(ctx.is_boundary, bool)
    is_exon = np.asarray(ctx.is_exon_region, bool)
    fp, fn = np.asarray(ctx.free_pos, bool), np.asarray(ctx.free_neg, bool)
    left, right = np.asarray(ctx.left, np.int64), np.asarray(ctx.right, np.int64)
    flags = np.asarray(ctx.boundary_flags, np.uint16)
    n_u = np.asarray(ctx.n_u, np.float64)
    n_s = np.asarray(ctx.spliced_count, np.float64).sum(axis=1)
    flux = np.asarray(ctx.sj_count, np.float64).sum(axis=1)
    A_g = np.asarray(ctx.eff_gdna, np.float64)
    A_r = np.asarray(ctx.eff_rna, np.float64)
    rr_lo = np.asarray(ctx.route_rate_lo).sum(axis=1)
    rr_hi = np.asarray(ctx.route_rate_hi).sum(axis=1)
    live = np.asarray(ctx.has_own_composition, bool)

    def strand_row(x):
        return _strand_row_of(ctx, kappa, lam, x)

    served = []
    for b in np.flatnonzero(is_bnd):
        lo, hi = left[b], right[b]
        if lo < 0 or hi < 0 or not (is_exon[lo] and is_exon[hi]):
            continue
        c_side, e_side = R.junction_flanks(int(flags[b]), int(lo), int(hi))
        if c_side is None or not (n_u[b] > 0 and A_g[b] > 0 and A_r[b] > 0):
            continue
        for x, s_out, kind in ((e_side, n_s[b] + flux[b], "E"), (c_side, n_s[b], "C")):
            if (
                R.boundary_shares_strand(bool(fp[b]), bool(fn[b]), bool(fp[x]), bool(fn[x]))
                and A_g[x] > 0
                and A_r[x] > 0
            ):
                rate = n_s[b] / A_r[b]
                if kind == "E":
                    rate += (rr_lo if e_side == lo else rr_hi)[b]
                served.append((int(b), int(x), float(s_out), float(rate)))
    out = {}
    for b, x, s_out, rate in served:
        if live[x] and fp[x] != fn[x]:
            row = R.splice_out_row(
                strand_row(x),
                lam,
                n_u[b],
                s_out,
                A_g[b],
                A_g[x],
                A_r[b],
                A_r[x],
                rate,
                MARGINAL_NODES,
            )
            if np.ptp(row) > 1e-9:
                out.setdefault(b, np.zeros(lam.shape[0]))
                out[b] += row
        if live[b]:
            le = R.face_map_lambda(lam, n_u[b], A_g[b], A_r[b], A_g[x], A_r[x], rate)
            row = R.transport_row(strand_row(b), lam, le, n_u[b], s_out)
            if np.ptp(row) > 1e-9:
                out.setdefault(x, np.zeros(lam.shape[0]))
                out[x] += row
    return out, [(b, x) for b, x, _s, _r in served]


def test_the_alt_splice_rules_carry_both_flanks(sweep_inputs):
    """The alternative splice site, as claims and rules on the patched toy: the rule flank → junction boundary applied to
    the flank's claim, summed over the two flanks as sent, equals the independently recomputed rows at the boundary; the
    rule boundary → flank applied to the boundary's claim equals the recomputed row at each flank."""
    from rigel.calibration.simplex_logodds import logodds_grid

    pol, n_grid, window = _full_policy(sweep_inputs)
    ctx = _with_alt_splice_sites(_ctx_of(sweep_inputs))
    kappa = _kappa_of(sweep_inputs)
    lam, _ = logodds_grid(n_grid, window)
    prepared = _prepared(pol, ctx)
    expected, served = _expected_alt_splice_rows(sweep_inputs, ctx, kappa, lam)
    junctions = {b for b, _x in served}
    assert expected and len(served) > len(junctions), (
        "the patched toy must carry a junction served from both flanks or this gate proves nothing"
    )
    got = {}
    for s, d in prepared.faces.pairs():
        if not junctions & {s, d} or prepared.own[s] is None:
            continue
        r = _rule(prepared, s, d, claim=None)
        if r is not None and np.ptp(r) > 1e-9:
            got[int(d)] = got.get(int(d), 0.0) + (r - r.max())
    for slot, want in expected.items():
        assert slot in got, f"slot {slot} has no live alternative-splice rule"
        np.testing.assert_allclose(
            got[slot] - got[slot].max(), want - want.max(), rtol=0, atol=1e-10
        )
