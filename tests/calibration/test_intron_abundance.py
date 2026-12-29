"""The intron abundance model: an intron's unspliced count read against the intergenic background.

An intergenic region admits no RNA strand, so the intergenic regions are the library's one structurally pure gDNA pool,
and `gdna_density.background_law` reads their rate and spread. An intron's gDNA is one more draw from that law at the
intron's own gDNA opportunity, so on an unstranded library, where the strand channel is dead, the background is the
intron's only composition evidence: its count's excess over the background's expectation is RNA. With prior
probability ε (the run setting ``calibration.intron_departure_prior``) an intron is not at the background (a probe's
reach, a copy-number change, a mappability gap), so the row's tail is capped and an intron's own decisive strand
evidence outweighs a background it contradicts. Under the transfer policy the row is the intron's own claim.
"""

from __future__ import annotations

import dataclasses
import sys

import numpy as np
import pytest
from scipy.special import expit
from scipy.stats import nbinom

from _synthetic import make_chain_parts
from _transfer_harness import Received
from rigel.calibration.diagnostics import SweepDiagnostics
from rigel.calibration.effective_length import contained_eff_length
from rigel.calibration.gdna_density import background_law
from rigel.calibration.messages.silent import SilentPolicy
from rigel.calibration.messages.transfer import TransferPolicy
from rigel.calibration.region_geometry import init_beliefs
from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_NEG, BIT_INTRON_POS
from rigel.calibration.simplex_logodds import logodds_grid
from rigel.calibration.strand_balance import StrandBalance
from rigel.calibration.sweep import solve_chain
from rigel.config import CalibrationConfig

CAL = sys.modules["rigel.calibration.calibrate"]
EPS = CalibrationConfig().intron_departure_prior

L = 2000.0  # every region's length
N_INTERGENIC = 6  # intergenic regions on each side of the gene
# the chain: intergenic × 6 | exon+ | intron+ | exon+ | intergenic × 6
SIGNATURES = [0] * N_INTERGENIC + [BIT_EXON_POS, BIT_INTRON_POS, BIT_EXON_POS] + [0] * N_INTERGENIC
INTRON = N_INTERGENIC + 1  # the intron's region index; its chain slot is twice that
INTRON_SLOT = 2 * INTRON


def _delta_pmf(length):
    p = np.zeros(length + 1)
    p[length] = 1.0
    return p


def _gene(*, rho_g, intron_gdna, intron_rna, kappa, boundary_rna=0.0):
    """The chain with every intergenic region exactly at gDNA density ``rho_g`` and the intron holding
    ``intron_gdna + intron_rna`` fragments: gDNA split evenly between the strands, RNA on its sense strand at ``kappa``
    (the + strand's sense share; ½ is unstranded). The exons hold background gDNA and ten times that in RNA."""
    gdna_fl, rna_fl = _delta_pmf(200), _delta_pmf(150)
    eg = float(contained_eff_length(np.full(1, L), gdna_fl)[0])
    g = rho_g * eg
    pos = np.full(len(SIGNATURES), g / 2.0)
    neg = np.full(len(SIGNATURES), g / 2.0)
    for e in (INTRON - 1, INTRON + 1):
        pos[e] += 10.0 * g * kappa
        neg[e] += 10.0 * g * (1.0 - kappa)
    pos[INTRON] = intron_gdna / 2.0 + intron_rna * kappa
    neg[INTRON] = intron_gdna / 2.0 + intron_rna * (1.0 - kappa)
    parts = make_chain_parts(
        SIGNATURES,
        region_size_bp=L,
        region_pos=pos,
        region_neg=neg,
        boundary_pos=1.0 + boundary_rna * kappa,
        boundary_neg=1.0 + boundary_rna * (1.0 - kappa),
        gdna_fl=gdna_fl,
        rna_fl=rna_fl,
    )
    return parts, eg


def _solve(parts, *, kappa, background, policy=None):
    belief = init_beliefs(parts.statics)
    cap = SweepDiagnostics()
    out = solve_chain(
        parts.chain,
        parts.statics,
        parts.geometry,
        belief,
        parts.region_arrays,
        strand=StrandBalance(kappa, 10_000, False),
        n_grid=101,
        logodds_window=10.0,
        background=background,
        policy=SilentPolicy() if policy is None else policy,
        diagnostics=cap,
    )
    return out, cap


def _law(parts, departure=EPS):
    return CAL._background(parts.chain, parts.statics, parts.geometry, departure)


def _scattered_pool(rng, *, n, exposure, rate, alpha):
    """``n`` regions of one exposure whose gDNA rate scatters as ``Gamma(α, rate/α)``: a negative binomial pool."""
    lam = rng.gamma(alpha, rate * exposure / alpha, size=n)
    return rng.poisson(lam).astype(float), np.full(n, exposure)


def test_a_clean_pool_gives_its_rate_and_its_spread():
    """A Poisson pool reads its rate and next to no spread beyond the rate's own posterior width; an over-dispersed
    pool's spread joins it; a pool with no opportunity is not informative."""
    rng = np.random.default_rng(7)
    e = np.full(400, 1800.0)
    poisson = background_law(rng.poisson(90.0, size=400).astype(float), e, EPS)
    assert np.exp(poisson.log_rate) == pytest.approx(0.05, rel=0.02)
    # the least spread that 400 counts of 90 resolve: sqrt(2 / 400) / 90, and four times that
    assert 1.0 / poisson.size < 0.0032, poisson.size
    counts, e = _scattered_pool(rng, n=400, exposure=1800.0, rate=0.05, alpha=20.0)
    spread = background_law(counts, e, EPS)
    assert np.exp(spread.log_rate) == pytest.approx(0.05, rel=0.05)
    assert 10.0 < spread.size < 40.0, spread.size  # α = 20 recovered
    assert not background_law(np.zeros(3), np.zeros(3), EPS).informative


def test_one_region_that_departs_does_not_set_the_background():
    """220 regions at the background and one long region that also holds unannotated transcription: its RNA nearly
    doubles its count. Pooled, it would raise the rate by two thirds. The background is the clean regions' own law, and
    the long region is known to be transcribed."""
    rng = np.random.default_rng(11)
    rate = 0.006
    e = np.full(220, 2000.0)
    n = rng.poisson(rate * e).astype(float)
    clean = background_law(n, e, EPS)
    big = 1.5e6
    n = np.append(n, rng.poisson(rate * big) + 8000.0)
    e = np.append(e, big)
    law = background_law(n, e, EPS)
    assert law.log_rate == pytest.approx(clean.log_rate, abs=0.01)  # 220 counts of 12 show 0.02
    # the least spread that 220 counts of 12 resolve: sqrt(2 / 220) / 12
    assert 1.0 / law.size == pytest.approx(1.0 / clean.size, abs=0.008)
    assert law.pooled_rate > 1.5 * rate  # what the region would have set, reported beside it
    # the clean regions keep nearly all their weight, the long one none
    assert law.kept == pytest.approx(clean.kept, abs=3.0) and law.kept > 210.0


def test_an_unstranded_intron_reads_its_gdna_against_the_background():
    """Unstranded, the intron's strand channel is dead; its count is the background's gDNA plus four times as much RNA,
    so it is one-fifth gDNA. The count shows it when read against the background, and the reading is its own evidence;
    without the background it has none and stays at the reference."""
    parts, eg = _gene(
        rho_g=0.05, intron_gdna=0.05 * 1801.0, intron_rna=4 * 0.05 * 1801.0, kappa=0.5
    )
    law = _law(parts)
    assert law.informative and law.n_objects == 2 * N_INTERGENIC
    with_model, cap = _solve(parts, kappa=0.5, background=law)
    without, bare = _solve(parts, kappa=0.5, background=None)
    fg = float(with_model.f_g[INTRON_SLOT])
    assert fg == pytest.approx(0.2, abs=0.03), fg
    assert cap.own_evidence[INTRON_SLOT] and not bare.own_evidence[INTRON_SLOT]
    assert abs(float(without.f_g[INTRON_SLOT]) - 0.5) < 0.1, without.f_g[INTRON_SLOT]


@pytest.mark.parametrize("kappa", [0.05, 0.5, 0.95])
def test_diagnostics_do_not_change_the_sweep(kappa):
    # Single-strand, overlapping and empty introns all receive the same background.
    both = BIT_INTRON_POS | BIT_INTRON_NEG
    sigs = [0] * N_INTERGENIC + [BIT_INTRON_POS, both, BIT_INTRON_NEG] + [0] * N_INTERGENIC
    pos = np.full(len(sigs), 10.0)
    neg = pos.copy()
    pos[INTRON - 1 : INTRON + 2] = [90, 250, 0]
    neg[INTRON - 1 : INTRON + 2] = [10, 150, 0]
    parts = make_chain_parts(
        sigs,
        region_size_bp=L,
        region_pos=pos,
        region_neg=neg,
        boundary_pos=7.0,
        boundary_neg=1.0,
    )
    law = _law(parts)
    assert law.informative
    belief = init_beliefs(parts.statics)

    def sweep(diagnostics):
        odds = np.full(parts.chain.n_slots, np.nan)
        out = solve_chain(
            parts.chain,
            parts.statics,
            parts.geometry,
            belief,
            parts.region_arrays,
            strand=StrandBalance(kappa, 10_000, False),
            n_grid=51,
            logodds_window=8.0,
            background=law,
            policy=TransferPolicy(kappa=kappa),
            atom=np.zeros_like(odds),
            atom_out=odds,
            diagnostics=diagnostics,
        )
        return out, odds

    cap = SweepDiagnostics()
    reference, expected = sweep(cap)
    actual, odds = sweep(None)
    # An intron both strands' RNA may cross has its abundance alone as evidence, an empty one too, and only the first
    # is solved.
    empty = INTRON_SLOT + 2
    assert cap.own_evidence[INTRON_SLOT] and cap.own_evidence[empty]
    assert np.isnan(expected[empty])
    assert np.isfinite(expected[INTRON_SLOT])
    np.testing.assert_array_equal(odds, expected)
    for name in ("f_pos", "f_neg", "f_g", "var_gdna", "error_gdna", "has_composition"):
        np.testing.assert_array_equal(getattr(actual, name), getattr(reference, name))


@pytest.mark.parametrize(("rho_g", "claims"), [(5e-4, True), (1e-12, False), (0.05, False)])
def test_an_empty_intron_is_evidence_that_its_rna_is_low(rho_g, claims):
    """RNA in any amount would have been seen, so an empty intron where the background expects a fragment claims gDNA,
    and the boundary beside it receives that claim. It claims nothing where next to nothing was expected, nor where
    ninety fragments were: that intron is not at the background."""
    parts, _ = _gene(rho_g=rho_g, intron_gdna=0, intron_rna=0, kappa=0.95, boundary_rna=8)
    policy = TransferPolicy(kappa=0.95)
    # a pool of a dozen empty regions is read at half a fragment in all: the law is handed the density itself
    law = dataclasses.replace(_law(parts), log_rate=np.log(rho_g))
    actual, _ = _solve(parts, kappa=0.95, background=law, policy=policy)
    without, _ = _solve(parts, kappa=0.95, background=None, policy=policy)
    lift = actual.f_g[INTRON_SLOT + 1] - without.f_g[INTRON_SLOT + 1]
    if claims:
        assert lift > 0.05
    else:
        assert lift == pytest.approx(0.0, abs=1e-3)


def test_a_peak_between_lattice_nodes_is_kept():
    """A deep unstranded intron, 30,000 fragments over a background expecting 6,420, so 0.214 gDNA. The background's
    peak is narrower than a lattice cell and falls between two nodes, both far enough down its flanks to sit under the
    departure floor; read at the nodes alone, the row would be flat and the intron would read ½. The solve lays a node
    of its own at the share that explains the intron's count, and reads within a cell of the truth."""
    mu, count = 6420.0, 30000.0
    eg = float(contained_eff_length(np.full(1, L), _delta_pmf(200))[0])
    parts, _ = _gene(rho_g=mu / eg, intron_gdna=mu, intron_rna=count - mu, kappa=0.5)
    out, _ = _solve(parts, kappa=0.5, background=_law(parts))
    step = 20.0 / 100  # the lattice of `_solve`: 101 nodes over ±10
    truth = np.log(mu / (count - mu))
    lo, hi = 1.0 / (1.0 + np.exp(-(truth - step))), 1.0 / (1.0 + np.exp(-(truth + step)))
    assert lo <= float(out.f_g[INTRON_SLOT]) <= hi, (out.f_g[INTRON_SLOT], lo, hi)


def test_decisive_strand_evidence_outweighs_a_background_it_contradicts():
    """A stranded intron holding 25 times the background's gDNA and no RNA (its strands balanced): the background alone
    calls most of it RNA, but the intron's own strand evidence is decisive, and the departure prior caps how far the
    background can argue against it. With no room for departure the background's Poisson tail would win."""
    rho_g = 2.3 / 1801.0
    parts, _ = _gene(rho_g=rho_g, intron_gdna=25 * 2.3, intron_rna=0.0, kappa=0.99)
    out, _ = _solve(parts, kappa=0.99, background=_law(parts))
    assert float(out.f_g[INTRON_SLOT]) > 0.9, out.f_g[INTRON_SLOT]


def test_no_departure_room_lets_the_background_tail_win():
    """The departure prior is what lets the strand evidence decide: with it near zero, the same intron is read mostly
    RNA. A guard on the test above, so the cap cannot pass by accident."""
    rho_g = 2.3 / 1801.0
    parts, _ = _gene(rho_g=rho_g, intron_gdna=25 * 2.3, intron_rna=0.0, kappa=0.99)
    law = dataclasses.replace(_law(parts), departure=1e-300)
    out, _ = _solve(parts, kappa=0.99, background=law)
    assert float(out.f_g[INTRON_SLOT]) < 0.5, out.f_g[INTRON_SLOT]


def test_the_solve_refuses_a_background_with_no_finite_size():
    """An informative law's size is finite (``background_law`` joins the rate's own posterior width to its
    over-dispersion), so the solve reads no Poisson limit: an infinite size is refused, never read as one."""
    parts, _ = _gene(rho_g=0.05, intron_gdna=0.05 * 1801.0, intron_rna=0.0, kappa=0.5)
    law = dataclasses.replace(_law(parts), size=np.inf)
    with pytest.raises(ValueError, match="size is finite"):
        _solve(parts, kappa=0.5, background=law)


def test_the_intron_claims_its_row_under_the_transfer_policy():
    """Under the transfer policy the intron's row is its own claim, so its exon|intron boundaries, which share its
    densities and carry nothing of their own on an unstranded library, read the intron's composition."""
    parts, _ = _gene(
        rho_g=0.05,
        intron_gdna=0.05 * 1801.0,
        intron_rna=4 * 0.05 * 1801.0,
        kappa=0.5,
        boundary_rna=0.0,
    )
    law = _law(parts)
    policy = TransferPolicy(kappa=0.5)
    with_model, _ = _solve(parts, kappa=0.5, background=law, policy=policy)
    without, _ = _solve(parts, kappa=0.5, background=None, policy=policy)
    flanks = [INTRON_SLOT - 1, INTRON_SLOT + 1]
    moved = np.abs(np.asarray(with_model.f_g)[flanks] - np.asarray(without.f_g)[flanks])
    assert np.all(moved > 0.05), (with_model.f_g[flanks], without.f_g[flanks])


@pytest.mark.parametrize(("around", "count"), [(1, 0), (2, 9), (90, 400), (90, 30000)])
def test_the_row_an_intron_sends_is_its_law_at_every_node(around, count):
    """An intron of an unstranded library hands its boundary its abundance row and nothing else, and with gDNA and RNA of
    one length the boundary takes it as sent: the log likelihood of the count over the lattice, its highest value 0. The
    kernel stops reading the background where the departure outweighs it, and there too the row is the law's."""
    same = _delta_pmf(200)
    size = len(SIGNATURES)
    held = np.full(size, around / 2.0)
    held[INTRON] = count / 2.0
    parts = make_chain_parts(
        SIGNATURES, region_size_bp=L, region_pos=held, region_neg=held, gdna_fl=same, rna_fl=same
    )
    law = _law(parts)
    _, cap = _solve(parts, kappa=0.5, background=law, policy=TransferPolicy(kappa=0.5))
    received = Received.from_kernel(cap.from_left)
    assert received.has_composition[INTRON_SLOT + 1]
    share = expit(logodds_grid(101, 10.0)[0])
    mean = np.exp(law.log_rate) * float(np.asarray(parts.geometry.eff_gdna)[INTRON_SLOT]) / share
    kept = np.log1p(-law.departure) + nbinom.logpmf(count, law.size, law.size / (law.size + mean))
    row = np.logaddexp(kept, np.log(law.departure) - np.log(count + 1.0))
    np.testing.assert_allclose(received.composition[INTRON_SLOT + 1], row - row.max(), atol=1e-7)
    assert np.ptp(row) > 1.0


def test_the_departure_prior_is_a_run_setting():
    """``calibration.intron_departure_prior`` is the law's departure prior, and only a probability strictly between 0
    and 1 is accepted: at 0 the tail is gone, at 1 the background carries no information."""
    parts, _ = _gene(rho_g=0.05, intron_gdna=90.0, intron_rna=0.0, kappa=0.5)
    assert _law(parts, 0.25).departure == 0.25
    for bad in (0.0, 1.0, -0.1, 1.5):
        with pytest.raises(ValueError, match="intron_departure_prior"):
            CalibrationConfig(intron_departure_prior=bad)
