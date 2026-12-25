"""The EM's objective (``em_squarem.h``), by which SQUAREM keeps or shortens a jump: its value against its definition, and
the plain step's promise never to lower it."""

import numpy as np
import pytest
from scipy.special import digamma, gammaln, logsumexp

from _em_harness import _make_locus_em_data, _run_and_assign
from rigel._em_impl.testing import em_step
from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator

#: gDNA's and RNA's pseudo-fragments: none, gDNA's alone, both.
_PRIORS = [(0.0, 0.0), (3.0, 0.0), (3.0, 7.0)]


class _Locus:
    """Units that may each come from any of four transcripts, the locus's gDNA and, where it has one, the intergenic term,
    beside fragments that certainly are a transcript's."""

    def __init__(self, seed: int, prior: tuple[float, float], intergenic: bool):
        rng = np.random.default_rng(seed)
        self.intergenic = int(intergenic)
        self.score = rng.normal(-3.0, 2.0, (60, 5 + self.intergenic)).astype(np.float32)
        self.length = np.r_[rng.uniform(200.0, 3000.0, 5), np.ones(self.intergenic)]
        self.certain = np.r_[rng.integers(0, 6, 4), np.zeros(1 + self.intergenic)] * 1.0
        self.gdna_prior, self.rna_prior = prior
        self.rate = 0.004
        self.n_all = 60.0 + self.certain.sum()

    def start(self, vbem: bool, seed: int = 0) -> np.ndarray:
        """A state away from any optimum: shares (MAP) or counts (VBEM), then the locus's data count in their unit."""
        rng = np.random.default_rng(seed)
        share = rng.dirichlet(np.ones(5))
        held = rng.uniform(0.3, 0.9)
        state = np.r_[share, [held] * self.intergenic]
        return state * self.n_all if vbem else state

    def step(self, state: np.ndarray, vbem: bool) -> tuple[float, np.ndarray]:
        return em_step(
            self.score, state, np.log(self.length), self.certain, self.gdna_prior, self.rna_prior,
            vbem, np.log(self.rate), self.n_all if self.intergenic else 0.0,
        )  # fmt: skip

    def objective(self, state: np.ndarray, vbem: bool) -> float:
        """The definition. MAP: the log posterior at the shares ``theta``. VBEM: the evidence's lower bound at the counts
        ``alpha``, where RNA's pseudo-fragments are shared as the evidence is, so the divergence within RNA counts by the
        part of RNA's count that is not theirs."""
        a, certain = state[:5], self.certain[:5]
        data = state[5] * (1.0 if vbem else self.n_all) if self.intergenic else None
        if vbem:
            each, rna, gdna = digamma(a), a[:4].sum(), a[4]
            log_share, log_rna = each - digamma(a.sum()), digamma(rna) - digamma(a.sum())
            between = (
                gammaln(rna)
                - rna * log_rna
                + gammaln(gdna)
                - gdna * log_share[4]
                - gammaln(a.sum())
            )
            within = np.sum(gammaln(a[:4]) - a[:4] * (each[:4] - digamma(rna))) - gammaln(rna)
            total = between + (rna - self.rna_prior) / rna * within
        else:
            log_share, log_rna, total = np.log(a), np.log(a[:4].sum()), 0.0
        seen = self.score[:, :5] + log_share - np.log(self.length[:5])
        if self.intergenic:
            seen = np.c_[seen, self.score[:, 5] + np.log(self.rate) - np.log(data)]
            total += self.n_all * np.log(data) - data
        total += logsumexp(seen, axis=1).sum() + certain @ log_share
        return total + self.gdna_prior * log_share[4] + self.rna_prior * log_rna


@pytest.mark.parametrize("intergenic", [False, True])
@pytest.mark.parametrize("prior", _PRIORS)
@pytest.mark.parametrize("vbem", [False, True])
def test_the_objective_is_its_definition(vbem, prior, intergenic):
    for seed in range(5):
        locus = _Locus(seed, prior, intergenic)
        state = locus.start(vbem, seed)
        got, _ = locus.step(state, vbem)
        assert got == pytest.approx(locus.objective(state, vbem), rel=1e-12)


@pytest.mark.parametrize("intergenic", [False, True])
@pytest.mark.parametrize(
    ("vbem", "prior"), [(False, p) for p in _PRIORS] + [(True, p) for p in _PRIORS[:2]]
)
def test_a_plain_step_never_lowers_the_objective(vbem, prior, intergenic):
    """The promise the safeguard rests on: a refused jump falls back to plain steps, and those climb. VBEM's holds where RNA
    has no pseudo-fragments; shared anew at every step, they change the objective itself."""
    for seed in range(5):
        locus = _Locus(seed, prior, intergenic)
        state, climbed = locus.start(vbem, seed), []
        for _ in range(60):
            climbed.append(locus.objective(state, vbem))
            _, state = locus.step(state, vbem)
        rounding = 1e-12 * abs(climbed[-1])
        assert np.diff(climbed).min() > -rounding and climbed[-1] - climbed[0] > 1.0


@pytest.mark.parametrize("private", [1, 3, 10])
@pytest.mark.parametrize("mode, weight", [("vbem", digamma), ("map", np.log)])
def test_the_counts_are_the_fixed_points_own(mode, weight, private):
    """A thousand fragments of either of two transcripts, 300 of the first alone and a few of the second alone. Shared by
    the weights the counts themselves give, they come back as counted. Read by the shares' logs where the EM weighs by
    digamma, the weak transcript would be counted higher than the EM left it."""
    est = AbundanceEstimator(2, em_config=EMConfig(mode=mode, assignment_mode="fractional"))
    units = [[0, 1]] * 1000 + [[0]] * 300 + [[1]] * private
    _run_and_assign(est, _make_locus_em_data(units, num_transcripts=2), em_iterations=30_000)
    count = est.em_counts.sum(axis=1)
    log_share = weight(count) - logsumexp(weight(count))
    again = 1000.0 * np.exp(log_share) + [300.0, private]
    assert again == pytest.approx(count, rel=1e-5)
