"""``rigel.junction_fit`` — orientation, channel liveness, and simplex-barrier robustness.

Independent junctions carry the protocol orientation: one deep reversed junction must neither switch off the
strand channel nor invert the library protocol, whether the table is clean or diluted by shallow artifacts.
Outlier-driven hijacks, unresolved ties at any depth ratio, and genuinely unstranded tables — including sparse
tables whose depth-1 stratum fluctuates by chance — keep the strand channel dead, ``strand_fit_summary`` stays
consistent with ``fit_strand_balance``, and the interior log-barrier solver stays finite and non-singular up to
the simplex boundary.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.stats import betabinom, binom

from rigel.calibration.strand_balance import fit_strand_balance, strand_is_live
from rigel.config import CONSTANTS
from rigel.junction_fit import (
    _class_shares,
    _interior_maximum,
    fit_junction_strand,
    genuine_mixture,
    genuine_sense_fraction,
)
from rigel.quant_writer import strand_fit_summary
from rigel.strand_model import SJStrandTable, StrandModel, StrandModels
from rigel.types import Strand


def _table(rows) -> SJStrandTable:
    """Build an ``SJStrandTable`` from ``[(motif_strand, n_sense, n_antisense), ...]``."""
    return SJStrandTable(
        ref_id=np.zeros(len(rows), dtype=np.int32),
        start=np.arange(len(rows), dtype=np.int64) * 1000,
        end=np.arange(len(rows), dtype=np.int64) * 1000 + 100,
        motif_strand=np.asarray([int(m) for m, _, _ in rows], dtype=np.int8),
        n_sense=np.asarray([s for _, s, _ in rows], dtype=np.int64),
        n_antisense=np.asarray([a for _, _, a in rows], dtype=np.int64),
    )


class TestOneDeepReversedJunction:
    """One deep reversed junction cannot disable the channel or invert the library protocol."""

    @pytest.mark.parametrize(
        "sense,anti,rev_sense,rev_anti,expect",
        [
            # R1-sense: baseline, pooled-cancelling (0.50), pooled-inverting (0.37)
            (9, 1, None, None, 0.90),
            (9, 1, 10_000, 90_000, 0.90),
            (9, 1, 20_000, 180_000, 0.90),
            # R1-antisense mirror: baseline, pooled-cancelling (0.50), pooled-inverting (0.63)
            (1, 9, None, None, 0.10),
            (1, 9, 90_000, 10_000, 0.10),
            (1, 9, 180_000, 20_000, 0.10),
        ],
    )
    def test_strand_model_and_balance_resist_one_deep_reversed_junction(
        self, sense, anti, rev_sense, rev_anti, expect
    ):
        rows = [(Strand.POS, sense, anti)] * 10_000
        if rev_sense is not None:
            rows.append((Strand.POS, rev_sense, rev_anti))
        table = _table(rows)
        model = StrandModel.from_sj_table(table)
        models = StrandModels(exonic_spliced=model)
        balance = fit_strand_balance(models)

        assert model.p_r1_sense == pytest.approx(expect, abs=1e-3)
        assert balance.live is True
        assert balance.rna_sense_frac == pytest.approx(expect, abs=1e-3)
        assert strand_is_live(balance.rna_sense_frac, balance.n_observations)
        assert genuine_sense_fraction(table.n_sense, table.depth) == pytest.approx(expect, abs=1e-3)

        classes = fit_junction_strand(table.n_sense, table.depth)
        assert classes.kappa == pytest.approx(expect, abs=1e-3)
        assert classes.by_junction is not None
        assert classes.by_fragment is not None
        if rev_sense is None:
            assert classes.by_junction == pytest.approx((1.0, 0.0, 0.0), abs=1e-4)
            assert classes.by_fragment == pytest.approx((1.0, 0.0, 0.0), abs=1e-4)
        else:
            rev_depth = rev_sense + rev_anti
            total_depth = 10_000 * (sense + anti) + rev_depth
            assert classes.by_junction == pytest.approx(
                (10_000 / 10_001, 0.0, 1 / 10_001), abs=1e-4
            )
            assert classes.by_fragment == pytest.approx(
                ((total_depth - rev_depth) / total_depth, 0.0, rev_depth / total_depth), abs=1e-4
            )

        summary = strand_fit_summary(models)
        assert summary["strand_live"] is True
        assert summary["kappa"]["genuine"] == pytest.approx(expect, abs=1e-3)
        assert summary["junction_classes"]["by_junction"]["genuine"] > 0.99


class TestMostlyUninformativeAndShallowJunctions:
    """Shallow/balanced artifacts and pure depth-1 stranded tables are oriented consistently with the mixture."""

    @pytest.mark.parametrize(
        "n_art,gen_s,gen_a,rev_s,rev_a,expect",
        [
            (1_000, 9, 1, 20_000, 180_000, 0.90),
            (1_000, 1, 9, 180_000, 20_000, 0.10),
            (10_000, 18, 2, 20_000, 180_000, 0.90),
            (10_000, 2, 18, 180_000, 20_000, 0.10),
        ],
    )
    def test_balanced_artifacts_plus_genuine_and_deep_reversed(
        self, n_art, gen_s, gen_a, rev_s, rev_a, expect
    ):
        rows = (
            [(Strand.POS, 1, 1)] * n_art
            + [(Strand.POS, gen_s, gen_a)] * 100
            + [(Strand.POS, rev_s, rev_a)]
        )
        table = _table(rows)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert model.p_r1_sense == pytest.approx(expect, abs=0.01)
        assert balance.live is True
        assert balance.rna_sense_frac == pytest.approx(expect, abs=0.01)
        assert genuine_sense_fraction(table.n_sense, table.depth) == pytest.approx(expect, abs=0.01)

        classes = fit_junction_strand(table.n_sense, table.depth)
        assert classes.by_junction is not None
        assert classes.by_fragment is not None
        assert classes.by_junction[0] > classes.by_junction[2] > 0.0
        assert classes.by_fragment[2] > classes.by_fragment[0] > 0.0

    def test_single_reversed_junction_cannot_hijack_table_when_genuine_share_collapses(self):
        """When 10,000 balanced artifacts bury 100 shallow (9/10) junctions below KKT support, the single deep
        reversed junction must not hijack the library to 0.10."""
        table = _table(
            [(Strand.POS, 1, 1)] * 10_000
            + [(Strand.POS, 9, 1)] * 100
            + [(Strand.POS, 20_000, 180_000)]
        )
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert fit.live is False
        assert (
            model.genuine_n_same == 0.5 * model.n_observations
        )  # what the scorer and the drain read, to the bit
        assert model.p_r1_sense == 0.5
        assert balance.live is False

    def test_single_outlier_junction_cannot_hijack_weak_table(self):
        """100 weakly-biased junctions plus 1 extreme opposite junction cannot produce live=True with 0 genuine."""
        table = _table([(Strand.POS, 6, 4)] * 100 + [(Strand.POS, 0, 100)])
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert fit.live is False
        assert fit.by_junction is None
        assert balance.live is False
        assert model.p_r1_sense == pytest.approx(0.5, abs=0.02)

    @pytest.mark.parametrize("sense", [0.498, 0.505, 0.6])
    def test_a_slight_lean_is_not_read_as_a_few_strong_junctions_among_artifacts(self, sense):
        """Every junction is genuine and leans alike. Their scatter also fits many artifacts at one half beside a few
        junctions that lean far, and that reading overstated a lean of two in a thousand up to eight times."""
        rng = np.random.default_rng(7)
        depth = np.minimum(rng.lognormal(4.0, 1.8, 8_000).astype(int) + 1, 50_000)
        for _ in range(20):
            n_sense = rng.binomial(depth, sense)
            fit = fit_junction_strand(n_sense, depth)
            pooled = (n_sense.sum() + 1.0) / (depth.sum() + 2.0)
            assert fit.kappa == (pytest.approx(pooled, rel=1e-12) if fit.live else 0.5)
            assert fit.by_junction is None and fit.by_fragment is None  # no class was told apart

    @pytest.mark.parametrize("sense, set_aside", [(0.90, True), (0.75, False)])
    def test_a_deep_reversed_junction_is_set_aside_only_where_the_strands_are_clear(
        self, sense, set_aside
    ):
        """The price of one rate for every junction of a weakly stranded library: a reversed junction that holds half of
        its spliced reads halves the lean, where a clearly stranded library sets it aside."""
        rng = np.random.default_rng(7)
        depth = np.append(np.full(5_000, 20), 100_000)
        n_sense = rng.binomial(depth, np.append(np.full(5_000, sense), 1.0 - sense))
        fit = fit_junction_strand(n_sense, depth)
        if set_aside:
            assert fit.live and fit.kappa == pytest.approx(sense, abs=2e-3)
            assert fit.by_fragment[2] == pytest.approx(0.5, abs=0.01)
        else:
            assert (fit.by_junction, fit.by_fragment) == (None, None)
            assert fit.kappa == pytest.approx(0.5, abs=2e-3)

    def test_fitted_shares_always_satisfy_genuine_ge_reversed(self):
        """Orientation comes from the fitted mixture itself, so by_junction[0] >= by_junction[2] always holds."""
        table = _table([(Strand.POS, 0, 1)] * 1_000 + [(Strand.POS, 9, 1)] * 100)
        fit = fit_junction_strand(table.n_sense, table.depth)
        assert fit.live is True
        assert fit.by_junction is not None
        assert fit.by_junction[0] >= fit.by_junction[2]

    @pytest.mark.parametrize(
        "n_sense_junc,n_anti_junc",
        [
            (295, 205),  # 500 depth-1 junctions at 59% sense
            (285, 215),  # 500 depth-1 junctions at 57% sense (z = 3.13, ln BF = +2.02)
            (1_100, 900),  # 2,000 depth-1 junctions at 55% sense
        ],
    )
    def test_moderately_stranded_depth_one_library_stays_live(self, n_sense_junc, n_anti_junc):
        table = _table([(Strand.POS, 1, 0)] * n_sense_junc + [(Strand.POS, 0, 1)] * n_anti_junc)
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))
        expected = n_sense_junc / (n_sense_junc + n_anti_junc)

        assert fit.live is True
        assert fit.kappa == pytest.approx(expected, abs=0.01)
        assert fit.by_junction is None
        assert balance.live is True
        assert balance.rna_sense_frac == pytest.approx(expected, abs=0.01)
        assert model.p_r1_sense == pytest.approx(expected, abs=0.01)

    def test_balanced_depth_one_library_stays_dead(self):
        table = _table([(Strand.POS, 1, 0)] * 250 + [(Strand.POS, 0, 1)] * 250)
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert fit.live is False
        assert fit.kappa == 0.5
        assert balance.live is False
        assert model.p_r1_sense == 0.5

    def test_abundant_shallow_artifacts_do_not_kill_stranded_table(self):
        """~90,000 Poisson(0.2) unstranded gDNA artifacts (>90% depth-1, plus natural depth>=2) cannot
        suppress 1,000 genuine (18, 2) junctions."""
        rng = np.random.default_rng(7)
        dep_art = rng.poisson(0.2, size=500_000)
        dep_art = dep_art[dep_art > 0]
        s_art = rng.binomial(dep_art, 0.5)
        n_sense = np.concatenate([np.full(1000, 18, dtype=np.int64), s_art.astype(np.int64)])
        depth = np.concatenate([np.full(1000, 20, dtype=np.int64), dep_art.astype(np.int64)])
        table = SJStrandTable(
            ref_id=np.zeros(depth.size, dtype=np.int32),
            start=np.arange(depth.size, dtype=np.int64) * 1000,
            end=np.arange(depth.size, dtype=np.int64) * 1000 + 100,
            motif_strand=np.ones(depth.size, dtype=np.int8),
            n_sense=n_sense,
            n_antisense=depth - n_sense,
        )
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert fit.live is True
        assert 0.85 <= fit.kappa <= 0.92
        assert fit.by_junction is not None
        assert fit.by_junction[0] > fit.by_junction[2]
        assert balance.live is True
        assert 0.85 <= model.p_r1_sense <= 0.92

    @pytest.mark.parametrize("outlier_depth", [100, 1_000])
    def test_single_deep_outlier_cannot_hijack_unstranded_depth_one_library(self, outlier_depth):
        """1,000×(1,0) + 1,000×(0,1) + 1×(0,D) must stay dead (not bypass the multi-junction gate)."""
        table = _table(
            [(Strand.POS, 1, 0)] * 1_000
            + [(Strand.POS, 0, 1)] * 1_000
            + [(Strand.POS, 0, outlier_depth)]
        )
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert fit.live is False
        assert fit.kappa == 0.5
        assert balance.live is False
        assert not strand_is_live(balance.rna_sense_frac, balance.n_observations)
        if outlier_depth >= 1_000:
            assert model.p_r1_sense == 0.5

    def test_all_junction_fit_preserves_mixed_depth_stranded_mle_and_observation_count(self):
        """A realistic stranded library containing both deep genuine junctions and shallow depth-1 junctions
        matches the full-table three-class MLE exactly and preserves ``n_observations``."""
        rows = (
            [(Strand.POS, 0, 10)] * 500
            + [(Strand.POS, 1, 9)] * 20
            + [(Strand.POS, 0, 1)] * 3_000
            + [(Strand.POS, 1, 0)] * 250
            + [(Strand.POS, 1, 1)] * 100
        )
        table = _table(rows)
        s = table.n_sense.astype(np.float64)
        n = table.depth.astype(np.float64)
        kn, cnt = np.unique(np.stack([s, n], axis=1), axis=0, return_counts=True)
        raw = genuine_mixture(kn[:, 0], kn[:, 1], cnt.astype(np.float64))
        expect_kappa = (raw.minority + 1.0) / (raw.reads + 2.0)

        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert fit.live is True
        assert fit.kappa == expect_kappa
        assert balance.live is True
        assert balance.n_observations == model.n_observations == int(n.sum())
        assert balance.rna_sense_frac == pytest.approx(expect_kappa, abs=1e-12)

    @pytest.mark.parametrize(
        "s,n",
        [
            (
                np.array([9] * 10_000 + [20_000], dtype=np.int64),
                np.array([10] * 10_000 + [200_000], dtype=np.int64),
            ),
            (
                np.array([9] * 10_000 + [10_000], dtype=np.int64),
                np.array([10] * 10_000 + [100_000], dtype=np.int64),
            ),
            (
                np.array([1] * 295 + [0] * 205, dtype=np.int64),
                np.array([1] * 500, dtype=np.int64),
            ),
            (
                np.array([1] * 295 + [0] * 205 + [1] * 5, dtype=np.int64),
                np.array([1] * 500 + [2] * 5, dtype=np.int64),
            ),
        ],
    )
    def test_exact_mirror_symmetry_between_protocol_directions(self, s, n):
        fwd = fit_junction_strand(s, n)
        rev = fit_junction_strand(n - s, n)
        assert fwd.kappa == pytest.approx(1.0 - rev.kappa, abs=1e-11)
        assert fwd.by_junction == pytest.approx(rev.by_junction, abs=1e-11)
        assert fwd.by_fragment == pytest.approx(rev.by_fragment, abs=1e-11)


def _oriented_table(depth: np.ndarray, sense: np.ndarray) -> SJStrandTable:
    """A table of forward junctions, one a kilobase, with ``sense`` of each one's ``depth`` reads on its strand."""
    at = np.arange(depth.size, dtype=np.int64) * 1000
    return SJStrandTable(
        ref_id=np.zeros(depth.size, dtype=np.int32),
        start=at,
        end=at + 100,
        motif_strand=np.ones(depth.size, dtype=np.int8),
        n_sense=sense,
        n_antisense=depth - sense,
    )


class TestScatter:
    """How far one genuine junction's own strand rate lies from the library's."""

    @staticmethod
    def _depth(rng, n=8_000):
        return np.minimum(rng.lognormal(4.0, 1.8, n).astype(int) + 1, 50_000)

    @pytest.mark.parametrize("size", [50.0, 400.0])
    @pytest.mark.parametrize("sense_first", [True, False])
    def test_rates_that_vary_are_read_at_their_own_spread(self, size, sense_first):
        """Junctions whose wrong-strand rate is drawn from a Beta law read that law's standard deviation, the same for
        either protocol, and beside artifacts and reversed junctions."""
        rng = np.random.default_rng(3)
        depth, error = self._depth(rng), 2e-3
        wrong = rng.binomial(depth, rng.beta(error * size, (1.0 - error) * size, depth.size))
        wrong[:400] = rng.binomial(depth[:400], 0.5)
        wrong[400:420] = depth[400:420] - wrong[400:420]
        fit = fit_junction_strand(depth - wrong if sense_first else wrong, depth)
        truth = np.sqrt(error * (1.0 - error) / (size + 1.0))
        assert fit.scatter == pytest.approx(truth, rel=0.15)

    @pytest.mark.parametrize("error", [1e-4, 2e-3, 0.05])
    def test_junctions_at_one_rate_have_no_scatter(self, error):
        """Chance alone never reads as scatter: 0 exactly on 20 draws at one rate, artifacts among them."""
        rng = np.random.default_rng(5)
        depth = self._depth(rng)
        for _ in range(20):
            wrong = rng.binomial(depth, error)
            wrong[:400] = rng.binomial(depth[:400], 0.5)
            assert fit_junction_strand(depth - wrong, depth).scatter == 0.0

    @pytest.mark.parametrize("sense", [0.55, 0.3, 0.8])
    def test_a_weakly_stranded_library_reads_the_scatter_of_all_its_junctions(self, sense):
        """Its classes are not told apart, so whatever takes a junction from the one rate is the scatter: nothing where
        all share it, the spread of the rates where they vary, and something where one junction in a hundred is an
        artifact at ½, unless the rate is close to ½ itself. The capture reader and the summary carry what the fit
        reads."""
        rng = np.random.default_rng(7)
        depth, size = self._depth(rng), 50.0
        one, mixed = np.full(depth.size, sense), np.full(depth.size, sense)
        mixed[:80] = 0.5
        varied = rng.beta(size * sense, size * (1.0 - sense), depth.size)
        spread = np.sqrt(sense * (1.0 - sense) / (size + 1.0))
        read = []
        for rate in (one, varied, mixed):
            table = _oriented_table(depth, rng.binomial(depth, rate))
            models = StrandModels(exonic_spliced=StrandModel.from_sj_table(table))
            fit = models.exonic_spliced.junction_fit
            assert fit.live and fit.by_junction is None
            assert fit_strand_balance(models).scatter == fit.scatter
            assert strand_fit_summary(models)["strand_scatter"] == fit.scatter
            read.append(fit.scatter)
        assert read[0] == 0.0
        assert read[1] == pytest.approx(spread, rel=0.15)
        assert (read[2] > 0.0) == (abs(sense - 0.5) > spread) and read[2] < spread

    @pytest.mark.parametrize("size, stands", [(13_000.0, True), (20_000.0, False)])
    def test_a_scatter_is_priced_by_the_junctions(self, size, stands):
        """One number costs half the log of the junctions, not of their reads. A scatter that gains more than the first
        and less than the second stands, and one that gains less than the first does not."""
        rng = np.random.default_rng(17)
        depth = self._depth(rng)
        wrong = rng.binomial(depth, rng.beta(0.2 * size, 0.8 * size, depth.size))
        rate, sizes = wrong.sum() / depth.sum(), np.geomspace(1e3, 1e6, 40)[:, None]
        gain = betabinom.logpmf(wrong, depth, rate * sizes, (1.0 - rate) * sizes).sum(axis=1).max()
        gain -= binom.logpmf(wrong, depth, rate).sum()
        by_junctions, by_reads = 0.5 * np.log(depth.size), 0.5 * np.log(depth.sum())
        assert (by_junctions < gain < by_reads) if stands else (0.0 < gain < by_junctions)
        assert (fit_junction_strand(depth - wrong, depth).scatter > 0.0) == stands

    def test_nothing_shows_a_scatter_where_no_strand_is_read_or_no_junction_is_read_twice(self):
        """A dead channel has no rate to scatter about. One read a junction gives the same likelihood at any scatter."""
        rng = np.random.default_rng(7)
        depth = self._depth(rng)
        dead = fit_junction_strand(rng.binomial(depth, rng.beta(25.0, 25.0, depth.size)), depth)
        single = fit_junction_strand(rng.binomial(1, 0.7, 4_000), np.ones(4_000, dtype=int))
        assert not dead.live and dead.scatter is None
        assert single.live and single.scatter is None

    def test_the_summary_and_the_balance_carry_it(self):
        rng = np.random.default_rng(3)
        depth = self._depth(rng)
        wrong = rng.binomial(depth, rng.beta(0.1, 49.9, depth.size))
        table = _oriented_table(depth, depth - wrong)
        models = StrandModels(exonic_spliced=StrandModel.from_sj_table(table))
        scatter = fit_junction_strand(table.n_sense, table.depth).scatter
        assert scatter > 0.0
        assert fit_strand_balance(models).scatter == scatter
        assert strand_fit_summary(models)["strand_scatter"] == scatter


class TestUnstrandedAndTies:
    """Genuinely unstranded libraries and unresolved orientation ties keep the strand channel dead."""

    def test_sparse_unstranded_library_with_lucky_depth_one_stratum_stays_dead(self):
        """Regression guard for sparse gDNA-heavy unstranded libraries (e.g. cfRNA / test-chr g98):
        a random 3-sigma fluctuation in the depth-1 stratum (78/123 sense) beside balanced n >= 2
        junctions (1,204/2,448 sense) must NOT call the unstranded library stranded."""
        rows = (
            [(Strand.POS, 1, 0)] * 78
            + [(Strand.POS, 0, 1)] * 45
            + [(Strand.POS, 5, 5)] * 160  # 800 / 1600
            + [(Strand.POS, 4, 4)] * 100  # 400 / 800
            + [(Strand.POS, 1, 11)] * 4  # 4 / 48 -> total deep: 1204 / 2448
        )
        table = _table(rows)
        assert table.depth.sum() == 2_571
        assert table.n_sense.sum() == 1_282

        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        models = StrandModels(exonic_spliced=model)
        balance = fit_strand_balance(models)
        summary = strand_fit_summary(models)

        assert fit.live is False
        assert fit.kappa == 0.5
        assert fit.by_junction is None
        assert balance.live is False
        assert model.p_r1_sense == 0.5
        assert summary["strand_live"] is False
        assert summary["junction_classes"] == {"by_junction": None, "by_fragment": None}

    @pytest.mark.parametrize("seed", [1, 2, 3, 5, 42])
    def test_genuinely_unstranded_library_stays_dead(self, seed):
        rng = np.random.default_rng(seed)
        depth = rng.integers(10, 50, size=1000)
        sense = rng.binomial(depth, 0.5)
        table = SJStrandTable(
            ref_id=np.zeros(depth.size, dtype=np.int32),
            start=np.arange(depth.size, dtype=np.int64) * 1000,
            end=np.arange(depth.size, dtype=np.int64) * 1000 + 100,
            motif_strand=np.ones(depth.size, dtype=np.int8),
            n_sense=sense.astype(np.int64),
            n_antisense=(depth - sense).astype(np.int64),
        )
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert model.p_r1_sense == pytest.approx(0.5, abs=0.02)
        assert balance.live is False
        assert not strand_is_live(balance.rna_sense_frac, balance.n_observations)

    @pytest.mark.parametrize("seed", [0, 1, 2, 7, 42])
    def test_unstranded_library_with_one_outlier_junction_stays_dead(self, seed):
        rng = np.random.default_rng(seed)
        depth = np.concatenate(
            [np.full(10_000, 10, dtype=np.int64), np.array([1000], dtype=np.int64)]
        )
        sense = np.concatenate(
            [
                rng.binomial(10, 0.5, size=10_000).astype(np.int64),
                np.array([100], dtype=np.int64),
            ]
        )
        table = SJStrandTable(
            ref_id=np.zeros(depth.size, dtype=np.int32),
            start=np.arange(depth.size, dtype=np.int64) * 1000,
            end=np.arange(depth.size, dtype=np.int64) * 1000 + 100,
            motif_strand=np.ones(depth.size, dtype=np.int8),
            n_sense=sense,
            n_antisense=depth - sense,
        )
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert balance.live is False
        assert not strand_is_live(balance.rna_sense_frac, balance.n_observations)

    def test_exact_symmetric_tie_is_unresolved(self):
        table = _table([(Strand.POS, 9, 1)] * 500 + [(Strand.POS, 1, 9)] * 500)
        model = StrandModel.from_sj_table(table)
        models = StrandModels(exonic_spliced=model)
        balance = fit_strand_balance(models)

        assert genuine_sense_fraction(table.n_sense, table.depth) == 0.5
        assert fit_junction_strand(table.n_sense, table.depth) == (
            fit_junction_strand(np.empty(0), np.empty(0))
        )
        assert model.p_r1_sense == 0.5
        assert balance.live is False
        summary = strand_fit_summary(models)
        assert summary["strand_live"] is False
        assert summary["kappa"]["genuine"] == 0.5
        assert summary["junction_classes"] == {"by_junction": None, "by_fragment": None}

    @pytest.mark.parametrize("n_each", [10, 1_000])
    def test_unequal_depth_tie_is_unresolved_and_summary_agrees(self, n_each):
        """Equal counts of genuine and reversed junctions remain unresolved at any scale even when one side is
        100x deeper, and summary.json reports genuine kappa == 0.5 (not the poisoned pooled rate)."""
        table = _table([(Strand.POS, 9, 1)] * n_each + [(Strand.POS, 100, 900)] * n_each)
        model = StrandModel.from_sj_table(table)
        models = StrandModels(exonic_spliced=model)
        balance = fit_strand_balance(models)
        summary = strand_fit_summary(models)

        assert genuine_sense_fraction(table.n_sense, table.depth) == 0.5
        assert model.p_r1_sense == 0.5
        assert balance.live is False
        assert balance.rna_sense_frac == 0.5
        assert not strand_is_live(balance.rna_sense_frac, balance.n_observations)
        assert summary["strand_live"] is False
        assert summary["kappa"]["genuine"] == 0.5
        assert summary["kappa"]["pooled"] < 0.15
        assert summary["junction_classes"] == {"by_junction": None, "by_fragment": None}


class TestBarrierHessianRobustness:
    """The log-barrier interior solver must not overflow, raise LinAlgError, or return NaN at extreme boundaries."""

    @pytest.mark.parametrize(
        "f,c",
        [
            # Huge counts pushing w[2] -> 0 (1 / w[2]^2 overflows float64 without a guard)
            (np.array([[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]]), np.array([1e160, 1e160])),
            # Huge counts pushing w[0] -> 0
            (np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]), np.array([1e160, 1e160])),
            # Extreme class likelihood ratios pushing w[2] -> 0
            (np.array([[1.0, 1e-300], [1e-300, 1.0], [0.0, 0.0]]), np.array([1e155, 1e155])),
            # Zero column where every class has zero likelihood (would corrupt w with NaN)
            (np.array([[1.0, 0.0], [0.5, 0.0], [0.1, 0.0]]), np.array([10.0, 1.0])),
        ],
    )
    def test_interior_maximum_returns_finite_simplex_point(self, f, c):
        def value(w):
            return float(c @ np.log(w @ f))

        with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
            w = _interior_maximum(f, c, value, CONSTANTS.junction_fit)

        assert np.all(np.isfinite(w))
        assert np.all(w >= 0.0)
        assert float(w.sum()) == pytest.approx(1.0, abs=1e-9)

    def test_class_shares_converges_cleanly_to_edge_under_extreme_weights(self):
        f = np.array([[1.0, 1e-300], [1e-300, 1.0], [0.0, 0.0]])
        c = np.array([1e155, 1e155])
        val, w = _class_shares(f, c)
        assert np.isfinite(val)
        assert np.all(np.isfinite(w))
        assert w == pytest.approx(np.array([0.5, 0.5, 0.0]), abs=1e-6)
