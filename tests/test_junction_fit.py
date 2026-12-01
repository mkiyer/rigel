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

from rigel.calibration.strand_balance import fit_strand_balance, strand_discriminability
from rigel.config import CONSTANTS
from rigel.junction_fit import (
    _class_shares,
    _interior_maximum,
    fit_junction_strand,
    genuine_mixture,
    genuine_sense_fraction,
    junction_classes,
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
        assert strand_discriminability(balance.rna_sense_frac, balance.n_observations) > 0.0
        assert genuine_sense_fraction(table.n_sense, table.depth) == pytest.approx(expect, abs=1e-3)

        classes = junction_classes(table.n_sense, table.depth)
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

        classes = junction_classes(table.n_sense, table.depth)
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
        assert fit.by_junction == (1.0, 0.0, 0.0)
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
        suppress 300 genuine (18, 2) junctions."""
        rng = np.random.default_rng(7)
        dep_art = rng.poisson(0.2, size=500_000)
        dep_art = dep_art[dep_art > 0]
        s_art = rng.binomial(dep_art, 0.5)
        n_sense = np.concatenate([np.full(300, 18, dtype=np.int64), s_art.astype(np.int64)])
        depth = np.concatenate([np.full(300, 20, dtype=np.int64), dep_art.astype(np.int64)])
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
        assert strand_discriminability(balance.rna_sense_frac, balance.n_observations) == 0.0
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
        fwd = junction_classes(s, n)
        rev = junction_classes(n - s, n)
        assert fwd.kappa == pytest.approx(1.0 - rev.kappa, abs=1e-11)
        assert fwd.by_junction == pytest.approx(rev.by_junction, abs=1e-11)
        assert fwd.by_fragment == pytest.approx(rev.by_fragment, abs=1e-11)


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
        assert model.p_r1_sense == pytest.approx(1_282 / 2_571, abs=1e-12)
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
        assert strand_discriminability(balance.rna_sense_frac, balance.n_observations) == 0.0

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
        assert strand_discriminability(balance.rna_sense_frac, balance.n_observations) == 0.0

    def test_exact_symmetric_tie_is_unresolved(self):
        table = _table([(Strand.POS, 9, 1)] * 500 + [(Strand.POS, 1, 9)] * 500)
        model = StrandModel.from_sj_table(table)
        models = StrandModels(exonic_spliced=model)
        balance = fit_strand_balance(models)

        assert genuine_sense_fraction(table.n_sense, table.depth) == 0.5
        assert junction_classes(table.n_sense, table.depth) == (
            junction_classes(np.empty(0), np.empty(0))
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
        assert strand_discriminability(balance.rna_sense_frac, balance.n_observations) == 0.0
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
