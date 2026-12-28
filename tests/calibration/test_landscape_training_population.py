"""The gDNA landscape prior's training population: which slots may train it.

A slot that holds no composition (no own composition channel, no composition row received from a neighbour, not
structurally locked) is not in the training population. A level, a ceiling (a lane's, or the node's own flux's) and a
cube row are all bounds: the value the solve settles on inside the admitted half-line is the prior's own, so training on
it would train the prior on its own output. `sweep.solve_chain` publishes the predicate as `RegionBelief.has_composition`,
read off the held messages, and `calibrate._fit_gdna_hyperprior` selects on it and on whether the solve locates the
slot: a posterior whose middle half is wider than one nat² in ``log f_g`` (``CONSTANTS.landscape.located_var``, the
estimator's one-fragment wall through ``Var(log c) = 1/c``) has no location whatever its evidence (a strand term at a
pure-RNA vertex, an empty intron's factory row, a one-sided delivered row), and its median is the reference's under its
bound. How much a slot that trains counts is the width of its central 95 %. The zero-count anchor trains regardless,
being structural. "Any non-flat λ-row" is not the predicate: the delivered rows fuse compositions and bounds, so that
reading would keep the bound-only slots this rule excludes.
"""

from __future__ import annotations

import sys
from types import SimpleNamespace

import numpy as np
import pytest

import rigel.calibration.sweep as SW
from _constants import replaced
from rigel.config import CONSTANTS
from rigel.calibration.diagnostics import SweepDiagnostics
from rigel.calibration.landscape import _reliability
from rigel.calibration.messages.silent import SilentPolicy
from rigel.calibration.region_chain import REGION
from rigel.calibration.region_geometry import g1_locked
from rigel.calibration.signature import RegionType
from _psi_reference import psi_solve
from _transfer_harness import _ctx_of, _full_policy, _intron_mask, _native_passes, _prepared

CAL = sys.modules["rigel.calibration.calibrate"]


def own_evidence(sweep_inputs, capture) -> np.ndarray:
    """Which slots have evidence of their own on their composition, from the observations alone: the strands of a slot
    that holds a read and admits one of them, on a live channel, and an intron read against an informative
    background."""
    fp, fn = np.asarray(capture.free_pos, bool), np.asarray(capture.free_neg, bool)
    out = sweep_inputs["kw"]["strand"].live & (fp != fn) & (capture.count.sum(axis=1) > 0.0)
    background = sweep_inputs["kw"].get("background")
    if background is not None and background.informative:
        ctx = _ctx_of(sweep_inputs)
        out |= _intron_mask(ctx) & (np.asarray(ctx.eff_gdna, float) > 0.0)
    return out


def _expected_has_composition(sweep_inputs, policy, capture):
    """The predicate re-derived independently of the solve: the two passes driven here on the same prepared policy; a
    slot has a composition iff either held message carries a composition, or its own channel is live, or it is
    structurally certain. A level, a ceiling or a cube row does not count."""
    ctx = _ctx_of(sweep_inputs)
    prepared = _prepared(policy, ctx)
    from_left, from_right = _native_passes(prepared, ctx)
    comp = from_left.has_composition | from_right.has_composition
    own = own_evidence(sweep_inputs, capture)
    np.testing.assert_array_equal(capture.own_evidence, own)
    return own | g1_locked(capture.free_pos, capture.free_neg) | comp


def test_the_solve_publishes_the_informed_predicate_as_the_solve_used_it(sweep_inputs):
    policy, *_ = _full_policy(sweep_inputs)
    capture = SweepDiagnostics()
    out = SW.solve_chain(
        *sweep_inputs["args"], **sweep_inputs["kw"], policy=policy, diagnostics=capture
    )
    has_composition = np.asarray(out.has_composition, bool)
    assert has_composition.shape == (int(sweep_inputs["args"][0].n_slots),)
    assert np.array_equal(has_composition, _expected_has_composition(sweep_inputs, policy, capture))
    # the toy has both kinds
    assert has_composition.any() and (~has_composition).any()


def test_the_silent_policy_shrinks_the_informed_set_to_own_evidence_and_certainty(sweep_inputs):
    """With no messages the delivered rows vanish and the ``has_composition`` set must shrink to the own channel plus
    structural certainty, and at least one slot must change, or the message layer's contribution to the predicate is not
    being read."""
    policy, *_ = _full_policy(sweep_inputs)
    live = np.asarray(
        SW.solve_chain(*sweep_inputs["args"], **sweep_inputs["kw"], policy=policy).has_composition,
        bool,
    )
    cap = SweepDiagnostics()
    silent = SW.solve_chain(
        *sweep_inputs["args"],
        **sweep_inputs["kw"],
        policy=SilentPolicy(),
        diagnostics=cap,
    )
    silent_has_composition = np.asarray(silent.has_composition, bool)
    own = own_evidence(sweep_inputs, cap) | g1_locked(cap.free_pos, cap.free_neg)
    assert np.array_equal(silent_has_composition, own)
    assert (live & ~silent_has_composition).any(), "no slot was has_composition by a message alone"
    assert not (silent_has_composition & ~live).any()


def _synthetic_population():
    """Seven chain slots: R0 empty non-exon (the anchor), B1, R2 expressed single-strand exon, B3,
    R4 expressed locked (intergenic), B5, R6 expressed single-strand intron."""
    kind = np.array([REGION, 1, REGION, 1, REGION, 1, REGION], np.int8)
    obj = np.array([0, 0, 1, 1, 2, 2, 3], np.int64)
    slot = np.arange(7)
    chain = SimpleNamespace(
        kind=kind,
        obj_idx=obj,
        n_slots=7,
        left=slot - 1,
        right=np.where(slot < 6, slot + 1, -1),
    )
    fp = np.array([0, 0, 1, 1, 0, 0, 1], bool)
    fn = np.array([0, 0, 0, 0, 0, 0, 0], bool)
    statics = SimpleNamespace(free_pos=fp, free_neg=fn)
    from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_POS, coarse_type_array

    # coarse types (intergenic, exon, intergenic, intron) — the exon is the one the anchor excludes
    sig = np.array([0, BIT_EXON_POS, 0, BIT_INTRON_POS], np.int64)
    assert coarse_type_array(sig).tolist() == [
        RegionType.INTERGENIC,
        RegionType.EXON,
        RegionType.INTERGENIC,
        RegionType.INTRON,
    ]
    from rigel.calibration.region_geometry import slot_signature

    statics.region_type = coarse_type_array(slot_signature(chain, sig))
    mass = np.array([0.0, 5.0, 100.0, 5.0, 80.0, 5.0, 60.0])
    eff = np.full(7, 1000.0)
    belief = SimpleNamespace(
        f_g=np.array([0.0, 0.5, 0.3, 0.5, 1.0, 0.5, 0.9]),
        var_gdna=np.array([np.inf, 1.0, 0.8, 1.0, 0.0, 1.0, 0.5]),
        error_gdna=np.array([np.inf, 1.0, 0.7, 1.0, 0.0, 1.0, 0.5]),
        has_composition=np.array([False, True, True, True, True, True, True]),
    )
    return chain, belief, statics, mass, eff


def _training_counts(monkeypatch, belief, parts, known=None):
    chain, _, statics, mass, eff = parts
    seen = {}

    def spy(
        count,
        mass_,
        eff_,
        var,
        *,
        anchor,
        weight,
        domain=None,
        prev=None,
        every=False,
        n_threads=1,
    ):
        seen["count"] = np.asarray(count, np.float64)
        seen["weight"] = np.asarray(weight, np.float64)
        seen["var"] = np.asarray(var, np.float64)
        seen["anchor"] = np.asarray(anchor, bool)
        seen["domain_mass"] = None if domain is None else np.asarray(domain[0], np.float64)
        return None

    monkeypatch.setattr(CAL, "fit_landscape", spy)
    monkeypatch.setattr(
        CAL, "CONSTANTS", replaced(CONSTANTS, "calibration.min_training_regions", 1)
    )
    CAL._fit_gdna_hyperprior(
        chain,
        belief,
        statics,
        mass,
        eff,
        known=np.asarray(belief.has_composition if known is None else known, np.float64),
    )
    return seen


def test_a_flat_likelihood_slot_is_not_in_the_training_population(monkeypatch):
    parts = _synthetic_population()
    chain, belief, *_ = parts
    full = _training_counts(monkeypatch, belief, parts)
    # all three expressed regions plus the anchor train when every slot has a composition
    assert full["count"].shape == (4,) and full["anchor"].sum() == 1
    # the exon's likelihood is flat, so it leaves the population; nothing else moves
    flat_exon = SimpleNamespace(
        f_g=belief.f_g,
        var_gdna=belief.var_gdna,
        error_gdna=belief.error_gdna,
        has_composition=belief.has_composition & ~(np.arange(7) == 2),
    )
    part = _training_counts(monkeypatch, flat_exon, parts)
    assert part["count"].shape == (3,)
    assert np.array_equal(part["count"], np.array([0.0, 80.0, 54.0]))
    assert part["anchor"].sum() == 1
    # The grid is the consumers' domain: every slot with opportunity, boundaries included, reaches the estimator as
    # ``domain``; the exon that left the training set is still on the axis the prior is read at, and so is every
    # boundary
    assert np.array_equal(part["domain_mass"], np.array([0.0, 5.0, 100.0, 5.0, 80.0, 5.0, 60.0]))


def test_a_slot_counts_as_far_as_its_gdna_is_known(monkeypatch):
    """The exon's gDNA is known by strands that keep a fifth of their information, and the intron's by a count. The exon
    is handed to the estimator at a fifth, and leaves the population only where nothing is known. The anchor counts in
    full whatever is known of it."""
    parts = _synthetic_population()
    _, belief, *_ = parts
    known = np.array([0.0, 0.0, 0.2, 0.0, 1.0, 0.0, 1.0])
    seen = _training_counts(monkeypatch, belief, parts, known)
    assert seen["count"].shape == (4,)
    assert seen["weight"].tolist() == [1.0, 0.2, 1.0, 1.0] and seen["anchor"].tolist()[0]
    known[2] = 0.0
    seen = _training_counts(monkeypatch, belief, parts, known)
    assert seen["weight"].tolist() == [1.0, 1.0, 1.0]


def test_a_region_of_both_strands_trains_as_one_of_a_single_strand(monkeypatch):
    parts = _synthetic_population()
    _, belief, statics, *_ = parts
    single = _training_counts(monkeypatch, belief, parts)["count"]
    statics.free_neg[2] = True
    assert np.array_equal(_training_counts(monkeypatch, belief, parts)["count"], single)


def test_a_slot_wider_than_one_nat_does_not_train_whatever_its_evidence(monkeypatch):
    """With a composition and a solve narrower than a nat² the exon trains; with the same composition and a wider solve
    (a pure-RNA vertex read at its resolution, which would train false gDNA) it leaves the population; at exactly one
    nat² it stays, the floor being the count rule's inclusive wall. A slot with a narrow solve but no composition still
    does not train: a slot must hold a composition and pass the floor, since a bound-only slot sharpened by the prior
    alone is the prior's own output. The intron (0.5) and the locked region (0) are untouched throughout.
    """
    parts = _synthetic_population()
    chain, belief, *_ = parts
    full = _training_counts(monkeypatch, belief, parts)
    assert full["count"].shape == (4,), "the exon at an error of 0.7 trains"

    def with_error(e, has=None):
        error = belief.error_gdna.copy()
        error[2] = e
        return SimpleNamespace(
            f_g=belief.f_g,
            var_gdna=belief.var_gdna,
            error_gdna=error,
            has_composition=belief.has_composition if has is None else has,
        )

    wide = _training_counts(monkeypatch, with_error(1.5), parts)
    assert wide["count"].shape == (3,) and np.array_equal(
        wide["count"], np.array([0.0, 80.0, 54.0])
    )
    edge = _training_counts(monkeypatch, with_error(1.0), parts)
    assert edge["count"].shape == (4,), "the floor is inclusive: one nat² is the wall itself"
    bound_only = _training_counts(
        monkeypatch,
        with_error(0.3, belief.has_composition & ~(np.arange(7) == 2)),
        parts,
    )
    assert bound_only["count"].shape == (3,), (
        "a bound-only slot does not train however narrow its solve"
    )


@pytest.mark.parametrize("kappa,n", [(0.2, 6), (0.3, 10), (0.4, 40)])
def test_an_exon_of_gdna_trains_though_weak_strands_leave_a_chance_that_it_holds_none(
    monkeypatch, kappa, n
):
    """An exon whose fragments are all gDNA, half on each strand, in a weakly stranded library. Chance could still have
    laid RNA so, and the posterior's central 95 % reaches down to where the exon holds next to no gDNA. Its middle half
    lies within a nat, so the exon trains: were all of its kind left out, the landscape would not know that exons are
    captured. The central 95 % sets how much it counts."""
    one = np.ones(1, bool)
    half = np.array([n / 2.0])
    read = psi_solve(half, half, one, ~one, kappa=kappa, n_grid=101, L=10.0)
    assert read.gdna_frac_error[0] < 1.0 < read.gdna_frac_var[0]
    parts = _synthetic_population()
    _, belief, *_ = parts
    belief.f_g[2] = read.gdna_frac[0]
    belief.var_gdna[2], belief.error_gdna[2] = read.gdna_frac_var[0], read.gdna_frac_error[0]
    trained = _training_counts(monkeypatch, belief, parts)
    assert trained["count"].tolist() == [0.0, 100.0 * read.gdna_frac[0], 80.0, 54.0]
    assert trained["var"][1] == read.gdna_frac_var[0]


@pytest.mark.parametrize("kappa,n", [(0.505, 3_000), (0.52, 300), (0.55, 100), (0.6, 30)])
def test_strands_with_little_information_hardly_train_the_landscape_whichever_way_they_lean(
    kappa, n
):
    """Two regions of RNA alone in a library that is hardly stranded, chance having left one two standard deviations
    short of the RNA's own split and the other as far over it. The first reads as mostly gDNA, and the middle half of its
    posterior is narrow, because a share ends at 1. The other's is wide. So the first kind trains and the second does
    not, and weighed by that width the first would train the landscape to hold gDNA on exons in a library that has none.
    The central 95 % reaches down to where it holds none, and by that it counts for an eighth of a region at most."""
    by = 2.0 * np.sqrt(kappa * (1.0 - kappa) / n)
    plus = n * np.array([kappa - by, kappa + by])
    one = np.ones(2, bool)
    read = psi_solve(plus, n - plus, one, ~one, kappa=kappa, n_grid=101, L=10.0)
    assert read.gdna_frac[0] > 0.5 > read.gdna_frac[1]
    assert read.gdna_frac_error[0] < 1.0 < read.gdna_frac_error[1]
    count, never = read.gdna_frac * n, np.zeros(2, bool)
    assert _reliability(count, read.gdna_frac_var, never)[0] < 0.125
    assert _reliability(count, np.square(read.gdna_frac_error), never)[0] > 0.15


def test_the_substrate_guard_measures_the_domain_not_the_cut(monkeypatch):
    """With the cut leaving only the anchor, the prior still fits as long as the domain has enough substrate; otherwise
    a gDNA-free toy would lose its refit and invent gDNA in its place."""
    parts = _synthetic_population()
    _, belief, *_ = parts
    # the domain (4) passes, the cut population (1) would not
    monkeypatch.setattr(
        CAL, "CONSTANTS", replaced(CONSTANTS, "calibration.min_training_regions", 4)
    )
    none = SimpleNamespace(
        f_g=belief.f_g,
        var_gdna=belief.var_gdna,
        error_gdna=belief.error_gdna,
        has_composition=np.zeros(7, bool),
    )
    chain, _, statics, mass, eff = parts
    calls = []
    monkeypatch.setattr(CAL, "fit_landscape", lambda *a, **k: calls.append(1))
    CAL._fit_gdna_hyperprior(
        chain, none, statics, mass, eff, known=none.has_composition.astype(np.float64)
    )
    assert calls, "the refit was refused although the domain has enough substrate"


def test_the_anchor_trains_whatever_the_value_of_the_predicate(monkeypatch):
    parts = _synthetic_population()
    _, belief, *_ = parts
    none = SimpleNamespace(
        f_g=belief.f_g,
        var_gdna=belief.var_gdna,
        error_gdna=belief.error_gdna,
        has_composition=np.zeros(7, bool),
    )
    seen = _training_counts(monkeypatch, none, parts)
    assert seen["count"].shape == (1,) and seen["anchor"].all() and seen["count"][0] == 0.0


# ── the E-step on the kernels that have no location ──────────────────────────────────────────────────
#
# A region trained at less than one fragment has no location of its own: the estimator centres it at its resolution wall
# (``max(count, 1)``), and its Poisson kernel is flat below that wall. Summed at unit mass, such a kernel would spread
# uniformly under the wall, so short empty regions would deposit prior mass at exon densities. The refit loop holds the
# previous fit, and the deconvolution's E-step places a location-free kernel where the population is: kernel × previous
# landscape, renormalised. Counted kernels keep their own location, so an enriched minority cannot be competed away.


def _prev_at_floor(grid_log10):
    """A previous landscape concentrated at the grid's floor."""
    from rigel.calibration.landscape import DensityLandscape

    p = np.exp(-0.5 * ((grid_log10 - grid_log10[0]) / 0.1) ** 2) + 1e-12
    lp = np.log(p / p.sum())
    return DensityLandscape(log_rho=grid_log10 * np.log(10.0), logP=lp, n_train=1, logP_free=lp)


def test_the_estep_moves_a_location_free_kernel_and_a_counted_one_only_where_every_one_is_placed():
    from rigel.calibration import landscape as LS
    from test_landscape import kernels

    count = np.array([0.0, 0.4, 30.0, 0.0])
    mass = np.array([0.0, 2.0, 100.0, 0.0])
    eff = np.array([50.0, 50.0, 1000.0, 20000.0])
    grid = LS.log_rate_grid(mass, eff)
    base = kernels(count, eff, grid)
    # as a fitted law it leaves every node some room
    prior = np.exp(_prev_at_floor(grid).logP) + 1e-6
    out = kernels(count, eff, grid, prior)

    def mean(k):
        return float((k * grid).sum() / k.sum())

    # the two location-free kernels (0 and 0.4 fragments) move down toward the floor
    assert mean(out[0]) < mean(base[0]) - 0.5
    assert mean(out[1]) < mean(base[1]) - 0.5
    # the counted kernel is bit-identical
    assert np.array_equal(out[2], base[2])
    # every kernel still has unit mass
    assert np.allclose(out.sum(1), 1.0)
    # where every kernel is placed, the counted one is too, by the same rule, and the others stay as they were
    every = kernels(count, eff, grid, prior, every=True)
    placed = base * prior
    np.testing.assert_allclose(every, placed / placed.sum(1, keepdims=True), rtol=1e-12)
    assert np.array_equal(every[count < 1.0], out[count < 1.0])


def test_fit_landscape_without_a_previous_fit_is_the_shipped_fit():
    from rigel.calibration import landscape as LS

    rng = np.random.default_rng(3)
    n = 40
    eff = np.exp(rng.uniform(np.log(50), np.log(20000), n))
    count = np.where(rng.random(n) < 0.5, 0.0, 1.0 + rng.poisson(3.0, n).astype(float))
    mass = np.where(count > 0, count + rng.poisson(5.0, n), 0.0)  # the zero-count rows are anchors
    var = np.where(count > 0, 0.5, np.inf)
    anchor = mass <= 0.0
    assert anchor.sum() >= 10 and (~anchor).sum() >= 10
    a = LS.fit_landscape(count, mass, eff, var, anchor=anchor)
    b = LS.fit_landscape(count, mass, eff, var, anchor=anchor, prev=None)
    assert np.array_equal(a.logP, b.logP)
    assert np.array_equal(a.logP_free, b.logP_free)
    # with a previous fit at the floor the mass above the floor's neighbourhood falls
    c = LS.fit_landscape(
        count,
        mass,
        eff,
        var,
        anchor=anchor,
        prev=_prev_at_floor(a.log_rho / np.log(10.0)),
    )
    g = a.log_rho / np.log(10.0)
    above = g > g[0] + 1.0
    assert np.exp(c.logP)[above].sum() < np.exp(a.logP)[above].sum()


def test_the_refit_loop_hands_each_fit_the_previous_landscape(sweep_inputs, monkeypatch):
    """The first round sees no previous landscape; every later one sees the round before's. A round fits everything but
    the exons, the same with the genes' outer edges, by which the exons are read as far as nobody captured the library,
    and then the exons: they start from the exons' own previous law and, in the first round, from the first."""
    from rigel.config import CalibrationConfig

    seen, fitted = [], []
    orig = CAL.fit_landscape

    def spy(*a, **k):
        seen.append(k.get("prev"))
        fitted.append(orig(*a, **k))
        return fitted[-1]

    monkeypatch.setattr(CAL, "fit_landscape", spy)
    CAL.calibrate(
        payload=sweep_inputs["payload"],
        config=CalibrationConfig(calib_refit_iters=3),
        **sweep_inputs["calibrate_kw"],
    )
    assert len(seen) == 9
    rest, beside, exons = seen[::3], seen[1::3], seen[2::3]
    assert rest[0] is None and rest[1] is not None and rest[2] is not rest[1]
    assert all(one is other for one, other in zip(rest, beside))
    np.testing.assert_array_equal(exons[0].logP, fitted[0].logP)
    for before, start in zip(rest[1:], exons[1:]):
        np.testing.assert_array_equal(start.logP, before.exons)
        assert not np.array_equal(before.exons, before.logP)


def test_a_failed_later_refit_keeps_the_landscape_the_final_solve_ran_under(
    sweep_inputs, monkeypatch
):
    """When a later refit fits no landscape, the final belief was still solved under the previous one, so the result
    carries that landscape: the capture reader runs and the result publishes its bulk. Overwriting it with the
    failed fit's ``None`` would skip the reader and publish every efficiency 1 and no bulk for a belief solved under a
    landscape, silently losing the capture correction.
    """
    from rigel.calibration.diagnostics import CalibrationDiagnostics
    from rigel.config import CalibrationConfig

    fits, reads = [], []
    orig_fit, orig_read = CAL._fit_gdna_hyperprior, CAL.fit_capture_reading

    def first_fit_then_none(*a, **k):
        out = orig_fit(*a, **k) if not fits else None
        fits.append(out)
        return out

    def read_spy(*a, **k):
        reading = orig_read(*a, **k)
        reads.append(reading)
        return reading

    monkeypatch.setattr(CAL, "_fit_gdna_hyperprior", first_fit_then_none)
    monkeypatch.setattr(CAL, "fit_capture_reading", read_spy)
    diagnostics = CalibrationDiagnostics()
    res = CAL.calibrate(
        payload=sweep_inputs["payload"],
        config=CalibrationConfig(calib_refit_iters=3),
        diagnostics=diagnostics,
        **sweep_inputs["calibrate_kw"],
    )
    assert len(fits) == 2 and fits[0] is not None and fits[1] is None, (
        "the second refit failed and the loop stopped"
    )
    assert diagnostics.landscape is fits[0], (
        "the final solve kept the previous refit's landscape instead of overwriting with None"
    )
    assert len(reads) == 1 and diagnostics.capture_reading is reads[0], (
        "the capture reader ran because the final solve's landscape survived"
    )
    assert res.gdna_bulk_density is not None


def test_the_capture_reader_weighs_a_count_by_the_error_and_not_the_variance(
    sweep_inputs, monkeypatch
):
    """The solve gives two widths of what it knows of a slot's gDNA share. The capture reader takes ``error_gdna``, the one
    the posterior's middle half sets. No junction's strands scatter here, so nothing is added to it."""
    from rigel.calibration.diagnostics import CalibrationDiagnostics
    from rigel.calibration.region_chain import BOUNDARY
    from rigel.config import CalibrationConfig

    given = []
    orig_read = CAL.fit_capture_reading

    def read_spy(*a, **k):
        given.append((a[4], a[8]))
        return orig_read(*a, **k)

    monkeypatch.setattr(CAL, "fit_capture_reading", read_spy)
    diagnostics = CalibrationDiagnostics()
    CAL.calibrate(
        payload=sweep_inputs["payload"],
        config=CalibrationConfig(calib_refit_iters=1),
        diagnostics=diagnostics,
        **sweep_inputs["calibrate_kw"],
    )
    ((region, boundary),) = given
    belief = diagnostics.belief
    assert np.any(np.square(belief.error_gdna) != belief.var_gdna), "the two must differ here"
    for kind, got in ((REGION, region), (BOUNDARY, boundary)):
        known = CAL.on_object_axis(
            diagnostics.chain, belief.error_gdna, kind, got.size, fill=np.inf
        )
        np.testing.assert_array_equal(got, known)


def test_the_result_publishes_the_capture_reading_decoupled_from_intergenic_bulk(
    sweep_inputs, monkeypatch
):
    """The capture fields on ``CalibrationResult`` come directly from ``fit_capture_reading`` on the post-solve
    genic counts, decoupled from the physical intergenic bulk density ``(K_ig + ½) / E_ig``. With no refit
    (``calib_refit_iters == 0``), capture is flat 1 with weight 0 and ``gdna_bulk_density is None``. With a forced
    ``CaptureReading``, every field propagates verbatim into the result."""
    import pytest

    from rigel.calibration.capture_efficiency import CaptureReading
    from rigel.calibration.diagnostics import CalibrationDiagnostics
    from rigel.calibration.signature import RegionType, coarse_type_array
    from rigel.config import CalibrationConfig

    res0 = CAL.calibrate(
        payload=sweep_inputs["payload"],
        config=CalibrationConfig(calib_refit_iters=0),
        **sweep_inputs["calibrate_kw"],
    )
    assert res0.gdna_bulk_density is None
    assert res0.gdna_capture_weight == 0.0
    assert res0.gdna_capture_saturation == 1.0
    np.testing.assert_array_equal(res0.gdna_capture_efficiency_region, 1.0)
    np.testing.assert_array_equal(res0.gdna_capture_efficiency_boundary, 1.0)

    reads = []
    orig_read = CAL.fit_capture_reading

    def read_spy(*a, **k):
        out = orig_read(*a, **k)
        reads.append(out)
        return out

    monkeypatch.setattr(CAL, "fit_capture_reading", read_spy)
    diagnostics = CalibrationDiagnostics()
    res = CAL.calibrate(
        payload=sweep_inputs["payload"],
        config=CalibrationConfig(calib_refit_iters=2),
        diagnostics=diagnostics,
        **sweep_inputs["calibrate_kw"],
    )
    assert len(reads) == 1, "the reader runs once"
    reading = reads[0]
    assert diagnostics.capture_reading is reading
    ra = sweep_inputs["calibrate_kw"]["region_arrays"]
    ig = (coarse_type_array(ra.signature) == int(RegionType.INTERGENIC)) & (
        res.gdna_region_eff_len > 0.0
    )
    expected_bulk = float(
        (res.count_gdna_region[ig].sum() + 0.5) / res.gdna_region_eff_len[ig].sum()
    )
    assert res.gdna_bulk_density == pytest.approx(expected_bulk, rel=1e-12)
    assert res.gdna_capture_weight == reading.weight
    assert res.gdna_capture_saturation == reading.saturation
    np.testing.assert_array_equal(res.gdna_capture_efficiency_region, reading.efficiency_region)
    np.testing.assert_array_equal(res.gdna_capture_efficiency_boundary, reading.efficiency_boundary)
    np.testing.assert_array_equal(res.gdna_capture_resolved_region, reading.resolved_region)

    forced = CaptureReading(
        efficiency_region=np.full(res0.n_regions, 4.0),
        efficiency_boundary=np.full(res0.n_boundaries, 9.0),
        resolved_region=np.ones(res0.n_regions, dtype=bool),
        saturation=16.0,
        weight=0.5,
        background_rate=1e-3,
        background_spread=0.5,
        places=None,
        reason="",
    )
    monkeypatch.setattr(CAL, "fit_capture_reading", lambda *a, **k: forced)
    res2 = CAL.calibrate(
        payload=sweep_inputs["payload"],
        config=CalibrationConfig(calib_refit_iters=1),
        **sweep_inputs["calibrate_kw"],
    )
    assert res2.gdna_capture_weight == 0.5
    assert res2.gdna_capture_saturation == 16.0
    np.testing.assert_array_equal(res2.gdna_capture_efficiency_region, 4.0)
    np.testing.assert_array_equal(res2.gdna_capture_efficiency_boundary, 9.0)
    np.testing.assert_array_equal(res2.gdna_capture_resolved_region, True)


def test_calibrate_decouples_intergenic_absence_from_capture_and_logs_the_flat_reason(
    sweep_inputs, monkeypatch, caplog
):
    """Without intergenic sequence ``gdna_bulk_density`` is ``None`` while the genic capture reader still runs;
    when the reader returns weight 0, ``calibrate`` publishes flat 1 fields and logs the reader's own reason."""
    import dataclasses
    import logging

    from rigel.calibration.capture_efficiency import CaptureReading
    from rigel.calibration.signature import BIT_INTRON_POS
    from rigel.config import CalibrationConfig

    kw_no_ig = dict(sweep_inputs["calibrate_kw"])
    ra_orig = kw_no_ig["region_arrays"]
    kw_no_ig["region_arrays"] = dataclasses.replace(
        ra_orig,
        signature=np.where(ra_orig.signature == 0, BIT_INTRON_POS, ra_orig.signature),
    )
    reads = []
    orig_read = CAL.fit_capture_reading

    def spy_read(*a, **k):
        out = orig_read(*a, **k)
        reads.append(out)
        return out

    monkeypatch.setattr(CAL, "fit_capture_reading", spy_read)
    monkeypatch.setattr(CAL, "_boundaries_raised", lambda *_: 1.0)
    caplog.clear()
    with caplog.at_level(logging.INFO, logger="rigel.calibration.calibrate"):
        res_no_ig = CAL.calibrate(
            payload=sweep_inputs["payload"],
            config=CalibrationConfig(calib_refit_iters=1),
            **kw_no_ig,
        )
    assert res_no_ig.gdna_bulk_density is None
    assert len(reads) == 1, "genic capture reader still runs with no intergenic sequence"

    flat = CaptureReading(
        efficiency_region=np.ones(ra_orig.n_regions, dtype=np.float64),
        efficiency_boundary=np.ones(res_no_ig.n_boundaries, dtype=np.float64),
        resolved_region=np.zeros(ra_orig.n_regions, dtype=bool),
        saturation=1.0,
        weight=0.0,
        background_rate=0.0,
        background_spread=0.0,
        places=None,
        reason="a reason only this reading gives",
    )
    monkeypatch.setattr(CAL, "fit_capture_reading", lambda *a, **k: flat)
    caplog.clear()
    with caplog.at_level(logging.INFO, logger="rigel.calibration.calibrate"):
        res_flat = CAL.calibrate(
            payload=sweep_inputs["payload"],
            config=CalibrationConfig(calib_refit_iters=1),
            **sweep_inputs["calibrate_kw"],
        )
    assert res_flat.gdna_capture_weight == 0.0
    assert res_flat.gdna_capture_saturation == 1.0
    np.testing.assert_array_equal(res_flat.gdna_capture_efficiency_region, 1.0)
    assert "no capture reading (a reason only this reading gives)" in caplog.text


def test_intergenic_bulk_density_threshold_is_decoupled_from_exonic_gdna(sweep_inputs, monkeypatch):
    """``gdna_bulk_density`` is strictly the physical intergenic rate ``(K_ig + 0.5) / E_ig``: ``None`` when
    ``K_ig < 0.5`` regardless of the gDNA assigned to exons, and active at ``K_ig >= 0.5``."""
    import dataclasses

    from rigel.calibration.signature import RegionType, coarse_type_array
    from rigel.config import CalibrationConfig

    ra = sweep_inputs["calibrate_kw"]["region_arrays"]
    is_ig = coarse_type_array(ra.signature) == int(RegionType.INTERGENIC)
    assert is_ig.any()

    orig_deconv = CAL.chain_region_deconv

    def ig_deconv_at(total_ig: float):
        def _fn(*a, **k):
            d = orig_deconv(*a, **k)
            ig_idx = np.flatnonzero(is_ig)
            gdna = np.where(is_ig, 0.0, np.maximum(d.gdna_mass, 50.0))
            gdna[ig_idx[0]] = total_ig
            return dataclasses.replace(d, gdna_mass=gdna)

        return _fn

    for total_ig in (0.0, 0.49):
        monkeypatch.setattr(CAL, "chain_region_deconv", ig_deconv_at(total_ig))
        res = CAL.calibrate(
            payload=sweep_inputs["payload"],
            config=CalibrationConfig(calib_refit_iters=1),
            **sweep_inputs["calibrate_kw"],
        )
        assert res.gdna_bulk_density is None

    # At exactly 0.50 intergenic fragments, the physical intergenic bulk density activates.
    monkeypatch.setattr(CAL, "chain_region_deconv", ig_deconv_at(0.50))
    res_on = CAL.calibrate(
        payload=sweep_inputs["payload"],
        config=CalibrationConfig(calib_refit_iters=1),
        **sweep_inputs["calibrate_kw"],
    )
    assert res_on.gdna_bulk_density is not None and res_on.gdna_bulk_density > 0.0
