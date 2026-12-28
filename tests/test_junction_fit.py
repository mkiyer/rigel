"""``rigel.junction_fit`` — the library's strand rate and its junctions' scatter, as the mean over every explanation of them.

The rate is right at every strength from no strands to perfect ones, beside junctions of misaligned gDNA and reversed ones,
and no explanation is chosen: no junction, however deep, and no single read moves the reading by more than it tells. A library
without strands whose junctions scatter, because its reads are copies of fewer molecules, is not read as a stranded one.
``strand_fit_summary`` and ``fit_strand_balance`` carry what the fit reads.
"""

from __future__ import annotations

import numpy as np
import pytest
from _constants import replaced
from scipy.special import betaln, logsumexp

from rigel import junction_fit
from rigel.calibration.strand_balance import StrandBalance, fit_strand_balance
from rigel.config import CONSTANTS
from rigel.junction_fit import fit_junction_strand
from rigel.quant_writer import strand_fit_summary
from rigel.strand_model import SJStrandTable, StrandModel, StrandModels


def _table(sense, depth) -> SJStrandTable:
    """A table of forward junctions, one a kilobase, with ``sense`` of each one's ``depth`` reads on its strand."""
    sense, depth = np.asarray(sense, np.int64), np.asarray(depth, np.int64)
    at = np.arange(depth.size, dtype=np.int64) * 1000
    return SJStrandTable(
        ref_id=np.zeros(depth.size, dtype=np.int32),
        start=at,
        end=at + 100,
        motif_strand=np.ones(depth.size, dtype=np.int8),
        n_sense=sense,
        n_antisense=depth - sense,
    )


def _balance(sense, depth) -> StrandBalance:
    model = StrandModel.from_sj_table(_table(sense, depth))
    return fit_strand_balance(StrandModels(exonic_spliced=model))


def _junctions(*kinds):
    """``(sense, depth)`` of the junctions of each kind ``(how many, sense reads, reads)``."""
    many, sense, depth = np.array(kinds).T
    return np.repeat(sense, many), np.repeat(depth, many)


def _depth(rng, n=2_000):
    return np.minimum(rng.lognormal(4.0, 1.8, n).astype(int) + 1, 50_000)


#: The spliced reads that 12 million pairs of captured gDNA without any RNA left at annotated junctions, by junction.
GDNA_JUNCTIONS = np.array([12, 8, 6, 6, 5, 4, 4, 4] + [2] * 7 + [1] * 19)


class TestTheRate:
    @pytest.mark.parametrize("sense", [0.001, 0.02, 0.3, 0.6, 0.9, 0.99])
    def test_it_lies_as_near_the_truth_as_its_error_says(self, sense):
        rng = np.random.default_rng(7)
        depth = _depth(rng, 300)
        fits = [fit_junction_strand(rng.binomial(depth, sense), depth) for _ in range(10)]
        off = np.array([(fit.kappa - sense) / fit.error for fit in fits])
        assert 0.3 < off.std() < 1.7 and abs(off.mean()) < 1.0

    @pytest.mark.parametrize("sense", [0.498, 0.5, 0.505])
    def test_a_slight_lean_is_not_read_as_a_few_strong_junctions_among_artifacts(self, sense):
        """Their scatter also fits many junctions at one half beside a few with a large excess of one strand."""
        rng = np.random.default_rng(7)
        depth = _depth(rng, 300)
        for _ in range(10):
            fit = fit_junction_strand(rng.binomial(depth, sense), depth)
            assert abs(fit.kappa - 0.5) < abs(sense - 0.5) + 4.0 * 0.5 / np.sqrt(depth.sum())

    def test_the_reads_beside_other_junctions_leave_it_where_it_is(self):
        """Real spliced reads of misaligned gDNA, and a few reversed junctions, beside a stranded library's own."""
        rng = np.random.default_rng(3)
        depth = np.minimum(rng.lognormal(0.3, 1.0, 2_000).astype(int) + 1, 200)
        sense = rng.binomial(depth, 0.999)
        clean = _balance(sense, depth)
        gdna = rng.binomial(GDNA_JUNCTIONS, 0.5)
        for more, reads in (
            (gdna, GDNA_JUNCTIONS),
            ([0, 1, 0], [40, 7, 300]),
            (np.r_[gdna, 0, 1, 0], np.r_[GDNA_JUNCTIONS, 40, 7, 300]),
        ):
            beside = _balance(np.r_[sense, more], np.r_[depth, reads])
            assert beside.rna_sense_frac == pytest.approx(clean.rna_sense_frac, abs=0.004)
            assert clean.information > beside.information > clean.information - 0.08

    @pytest.mark.parametrize("junctions", [20, 100])
    def test_a_small_panel_keeps_its_strands_beside_the_reads_of_gdna(self, junctions):
        """Genes with some 1,000 spliced reads at each junction, and as many or more junctions of misaligned gDNA."""
        for draw in range(10):
            rng = np.random.default_rng([junctions, draw])
            depth = np.r_[
                rng.poisson(1_000 * rng.lognormal(-0.5, 1.0, junctions)) + 1, GDNA_JUNCTIONS
            ]
            rate = np.r_[rng.beta(0.6, 299.4, junctions), np.full(GDNA_JUNCTIONS.size, 0.5)]
            law = _balance(rng.binomial(depth, rate), depth)
            assert law.rna_sense_frac < 0.05 and law.information > 0.75

    @pytest.mark.parametrize("sense", [0.55, 0.6, 0.7, 0.8])
    def test_a_few_reads_of_weak_strands_are_not_read_as_strong_ones(self, sense):
        """Libraries of 100 and 300 spliced reads on nearly as many junctions, as a small one of real RNA has them. What they
        read of the strands' information is no more than the rate that they were drawn at gives, and a little for chance."""
        rng = np.random.default_rng(11)
        rate = rng.beta(sense * 60.0, (1.0 - sense) * 60.0, 20_000)
        weight = rng.lognormal(0.0, 1.8, rate.size)
        for reads in (100, 300):
            for _ in range(40):
                depth = rng.multinomial(reads, weight / weight.sum())
                read = _balance(rng.binomial(depth, rate), depth)
                assert read.information < 4.0 * (sense - 0.5) ** 2 + 0.2

    def test_reads_that_agree_lead_away_from_one_half_by_degrees(self):
        """No read leaves κ at ½. Every one that agrees, at a junction of its own, takes κ further, by less than a tenth at a
        time, and three are far from a protocol."""
        kappa = np.array([fit_junction_strand(np.ones(n), np.ones(n)).kappa for n in range(60)])
        assert kappa[0] == 0.5 and 0.5 < kappa[1] < 0.6 and kappa[3] < 0.7 and kappa[10] > 0.9
        assert np.all(np.diff(kappa) > 0.0) and np.diff(kappa).max() < 0.1 and kappa[-1] > 0.98

    @pytest.mark.parametrize("reads, balanced", [(500, 0.59), (2_000, 0.55), (500, 0.5)])
    def test_single_reads_give_their_share(self, reads, balanced):
        """Where no junction holds two reads, nothing shows an odd one, and none is assumed."""
        sense = np.arange(reads) < round(reads * balanced)
        fit = fit_junction_strand(sense, np.ones(reads))
        assert fit.kappa == pytest.approx(balanced, abs=0.002)
        assert fit.error == pytest.approx(0.5 / np.sqrt(reads), rel=0.1) or balanced == 0.5

    @pytest.mark.parametrize(
        "sense, depth",
        [
            _junctions((10_000, 9, 10), (1, 20_000, 200_000)),
            _junctions((295, 1, 1), (205, 0, 1), (5, 1, 2)),
            _junctions((40, 3, 7), (12, 0, 2), (3, 50, 60)),
        ],
    )
    def test_either_protocol_is_read_alike(self, sense, depth):
        one, other = (fit_junction_strand(s, depth) for s in (sense, depth - sense))
        assert one.kappa == pytest.approx(1.0 - other.kappa, abs=1e-9)
        assert (one.error, one.scatter) == pytest.approx((other.error, other.scatter), abs=1e-9)

    def test_a_table_without_a_read_is_none(self):
        assert (
            fit_junction_strand([], [])
            == fit_junction_strand([0, 0], [0, 0])
            == junction_fit.one_rate(0, 0)
        )


class TestNoJunctionDecides:
    @pytest.mark.parametrize("sense", [0.9, 0.75, 0.1])
    @pytest.mark.parametrize("deep", [100, 100_000, 10_000_000])
    def test_a_deep_reversed_junction_sets_no_rate(self, sense, deep):
        """It may hold most of the spliced reads. 5,000 others agree, and it is not one of them."""
        rng = np.random.default_rng(7)
        depth = np.append(np.full(5_000, 20), deep)
        n_sense = rng.binomial(depth, np.append(np.full(5_000, sense), 1.0 - sense))
        fit = fit_junction_strand(n_sense, depth)
        assert fit.kappa == pytest.approx(sense, abs=0.005) and fit.scatter < 0.01

    @pytest.mark.parametrize("others, most", [(20, 0.005), (8, 0.02)])
    def test_the_reads_of_one_that_disagrees_come_in_by_degrees(self, others, most):
        """Each of the others has 99 of 100 reads on one side, and one junction has none of its own. With 2,000 reads or with
        three it shows that one junction is not like the others, and no read of it changes the reading of the library."""
        kept = []
        for depth in [*range(40), 60, 100, 300, 1_000, 2_000, 100_000]:
            law = _balance(*_junctions((others, 99, 100), (1, 0, depth)))
            kept.append(law.information)
            assert law.rna_sense_frac == pytest.approx(0.99, abs=0.005)
        assert np.abs(np.diff(kept[:40])).max() < most  # a read at a time
        assert min(kept) > (0.9 if others == 20 else 0.75)

    @pytest.mark.parametrize("many", [10, 1_000])
    @pytest.mark.parametrize("other", [(1, 10), (100, 1_000)])
    def test_as_many_on_either_side_are_no_protocol(self, many, other):
        """However deep one half of them is, and however well each junction's own reads agree."""
        law = _balance(*_junctions((many, 9, 10), (many, *other)))
        assert law.rna_sense_frac == pytest.approx(0.5, abs=0.001)
        assert law.information == 0.0 and not law.live


class TestNoReadDecides:
    @staticmethod
    def _drawn_again(rng):
        """The junctions of a library that keeps no strand, its reads drawn again with replacement, as a sequencer reads the
        copies of a few molecules: ``(sense, depth)``."""
        depth = np.minimum(rng.lognormal(1.6, 1.3, 200).astype(int) + 1, 150)
        junction = np.repeat(np.arange(depth.size), depth)
        side = rng.random(junction.size) < 0.5
        again = rng.integers(0, junction.size, junction.size)
        return (
            np.bincount(junction[again], weights=side[again], minlength=depth.size),
            np.bincount(junction[again], minlength=depth.size).astype(float),
        )

    def test_copies_of_its_molecules_give_a_library_no_strands(self):
        """The copies make its junctions scatter, and in some draws a mixture of kinds of junctions, most of them at ½ and a few
        with nearly all of their reads on one side, explains that as well as their scatter does."""
        rng = np.random.default_rng(421)
        for _ in range(40):
            law = _balance(*self._drawn_again(rng))
            assert law.information < 0.002 and abs(law.rna_sense_frac - 0.5) < 0.05

    @pytest.mark.parametrize("draw", range(4))
    def test_a_read_less_changes_nothing(self, draw):
        sense, depth = self._drawn_again(np.random.default_rng([5, draw]))
        whole = _balance(sense, depth)
        for i in np.unique(np.stack([sense, depth]), axis=1, return_index=True)[1][::4]:
            for side in (1.0, 0.0):
                if side > sense[i] or 1.0 - side > depth[i] - sense[i]:
                    continue
                less, reads = sense.copy(), depth.copy()
                less[i], reads[i] = less[i] - side, reads[i] - 1.0
                law = _balance(less, reads)
                assert abs(law.rna_sense_frac - whole.rna_sense_frac) < 0.01
                assert abs(law.information - whole.information) < 0.002


class TestScatter:
    """How far one junction's own strand rate lies from the library's."""

    @pytest.mark.parametrize("size", [50.0, 400.0])
    @pytest.mark.parametrize("sense_first", [True, False])
    def test_rates_that_vary_are_read_at_their_own_spread(self, size, sense_first):
        """Junctions whose wrong-strand rate is drawn from a Beta law read that law's standard deviation, the same for
        either protocol, and nearly so beside artifacts and reversed junctions, whose like the law has none of."""
        rng = np.random.default_rng(3)
        depth, error = _depth(rng, 8_000), 2e-3
        wrong = rng.binomial(depth, rng.beta(error * size, (1.0 - error) * size, depth.size))
        truth = np.sqrt(error * (1.0 - error) / (size + 1.0))
        for beside, off in ((False, 0.15), (True, 0.3)):
            if beside:
                wrong[:400] = rng.binomial(depth[:400], 0.5)
                wrong[400:420] = depth[400:420] - wrong[400:420]
            fit = fit_junction_strand(depth - wrong if sense_first else wrong, depth)
            assert fit.scatter == pytest.approx(truth, rel=off)

    @pytest.mark.parametrize("error", [1e-4, 2e-3, 0.05])
    def test_junctions_at_one_rate_have_next_to_no_scatter(self, error):
        """Chance alone hardly reads as scatter: on six draws at one rate, artifacts among them, it is less than what the
        counts of a junction of a thousand reads leave open of its rate."""
        rng = np.random.default_rng(5)
        depth = _depth(rng)
        for _ in range(6):
            wrong = rng.binomial(depth, error)
            wrong[:100] = rng.binomial(depth[:100], 0.5)
            scatter = fit_junction_strand(depth - wrong, depth).scatter
            assert 0.0 < scatter < np.sqrt(error * (1.0 - error) / 1_000.0)

    @pytest.mark.parametrize("sense", [0.55, 0.3, 0.8, 0.5])
    def test_it_is_read_at_any_strength_of_the_strands(self, sense):
        rng = np.random.default_rng(7)
        depth, size = _depth(rng), 50.0
        spread = np.sqrt(sense * (1.0 - sense) / (size + 1.0))
        varied = rng.beta(size * sense, size * (1.0 - sense), depth.size)
        one, many = (
            fit_junction_strand(rng.binomial(depth, rate), depth) for rate in (sense, varied)
        )
        assert one.scatter < 0.05 * spread and many.scatter == pytest.approx(spread, rel=0.1)
        assert many.kappa == pytest.approx(sense, abs=5.0 * spread / np.sqrt(depth.size))

    def test_the_summary_and_the_balance_carry_it(self):
        rng = np.random.default_rng(3)
        depth = _depth(rng)
        wrong = rng.binomial(depth, rng.beta(0.1, 49.9, depth.size))
        models = StrandModels(
            exonic_spliced=StrandModel.from_sj_table(_table(depth - wrong, depth))
        )
        fit = fit_junction_strand(depth - wrong, depth)
        law, summary = fit_strand_balance(models), strand_fit_summary(models)
        assert fit.scatter > 0.0
        assert (law.rna_sense_frac, law.rate_error, law.scatter) == (
            fit.kappa,
            fit.error,
            fit.scatter,
        )
        assert summary["strand_scatter"] == fit.scatter and summary["strand_live"] is True
        assert summary["kappa"]["genuine"] == pytest.approx(fit.kappa, abs=1e-6)


class TestTheMeans:
    """The fit against the same model summed over a fine grid of everything that it holds: the rate, the worth of a junction
    and the share of the odd ones, each explanation with a grid of its own."""

    @staticmethod
    def _summed(sense, depth):
        kinds, count = np.unique(np.stack([sense, depth]).astype(float), axis=1, return_counts=True)
        k, n = kinds[:, :, None, None, None]
        rate = (np.arange(160)[:, None, None] + 0.5) / 160
        most = np.geomspace(1.0, depth.sum() + 1.0, 25)[1:][:, None]
        # the share of the odd ones, by a prior that one junction more, not an odd one, leaves of an even one
        odd = 1.0 - np.sqrt(1.0 - (np.arange(24) + 0.5) / 24)
        any_split = betaln(k + 1.0, n - k + 1.0)

        def loglik(rates, sides=(0,)):
            like = []
            for side in sides:
                j = n - k if side else k
                a, b = rates * (most - 1.0), (1.0 - rates) * (most - 1.0)
                like.append(betaln(j + a, n - j + b) - betaln(a, b) - np.log(len(sides)))
            mixed = np.logaddexp(np.log1p(-odd) + logsumexp(like, axis=0), np.log(odd) + any_split)
            return np.tensordot(count, mixed, axes=1)

        prior = np.log(most)
        weights = [
            loglik(rate) + prior - np.log(rate.size),
            loglik(np.array([[[0.5]]])) + prior,
            loglik(rate, (0, 1)) - np.log(rate.size),
        ]
        total = logsumexp([logsumexp(w) for w in weights])
        kept, half, either = (np.exp(w - total) for w in weights)
        kappa = 0.5 + float((kept * (rate - 0.5)).sum())
        error = (kept * (rate - kappa) ** 2).sum() + (half.sum() + either.sum()) * (
            0.5 - kappa
        ) ** 2
        own = rate * (1.0 - rate) / most
        scatter = (
            (kept * own).sum()
            + (half * 0.25 / most).sum()
            + (either * (own + (rate - 0.5) ** 2)).sum()
        )
        return kappa, float(np.sqrt(error)), float(np.sqrt(scatter))

    def test_they_are_those_of_the_model_summed_outright(self):
        """Libraries of 25 junctions at four strengths, a third of them with two that are reversed. The rate lies within its
        error of the outright sum's, and mostly far closer, and so do the error, the scatter and what the strands are worth."""
        off, known, wide, worth = [], [], [], []
        for draw in range(24):
            rng = np.random.default_rng([17, draw])
            depth = np.minimum(rng.lognormal(1.2, 1.2, 25).astype(int) + 1, 80)
            sense = [0.5, 0.62, 0.8, 0.95][draw % 4]
            rate = rng.beta(sense * 30.0, (1.0 - sense) * 30.0, depth.size)
            if draw % 3 == 0:
                rate[:2] = 1.0 - rate[:2]
            n_sense = rng.binomial(depth, rate)
            kappa, error, scatter = self._summed(n_sense, depth)
            fit = fit_junction_strand(n_sense, depth)
            off.append(abs(fit.kappa - kappa) / error)
            known.append(fit.error / error)
            wide.append(fit.scatter / scatter)
            laws = (
                StrandBalance(k, 1, False, s, e)
                for k, e, s in ((fit.kappa, fit.error, fit.scatter), (kappa, error, scatter))
            )
            worth.append(np.subtract(*(law.information for law in laws)))
        assert max(off) < 0.8 and np.median(off) < 0.15
        assert 0.35 < min(known) and max(known) < 1.4 and abs(np.median(known) - 1.0) < 0.15
        assert 0.7 < min(wide) and max(wide) < 1.5 and abs(np.median(wide) - 1.0) < 0.1
        assert np.abs(worth).max() < 0.16 and abs(np.mean(worth)) < 0.02

    def test_more_worths_and_more_turns_change_next_to_nothing(self, monkeypatch):
        rng = np.random.default_rng(23)
        depth = _depth(rng, 300)
        tables = [
            (rng.binomial(depth, rng.beta(sense * size, (1.0 - sense) * size, depth.size)), depth)
            for sense in (0.99, 0.7, 0.5)
            for size in (60.0, 3_000.0)
        ]
        shipped = [fit_junction_strand(*t) for t in tables]
        finer = replaced(replaced(CONSTANTS, "junction_fit.worths", 160), "junction_fit.turns", 60)
        monkeypatch.setattr(junction_fit, "CONSTANTS", finer)
        for ours, theirs in zip(shipped, (fit_junction_strand(*t) for t in tables)):
            assert abs(ours.kappa - theirs.kappa) < 0.05 * theirs.error
            assert ours.scatter == pytest.approx(theirs.scatter, rel=0.05)
